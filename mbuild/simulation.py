"""Simulation methods that operate on mBuild compounds and paths."""

import copy
import logging
import numbers
import os

import gmso
import numpy as np
from gmso.parameterization import apply

from mbuild import Box, Compound
from mbuild.utils.io import import_
from mbuild.utils.periodic import wrap

hoomd = import_("hoomd")

logger = logging.getLogger(__name__)

# Stands in for forcefield=None in the sim data cache key.
_DEFAULT_FF = "default"


class HoomdSimulation(hoomd.simulation.Simulation):
    """A custom class for hoomd-based simulation methods.

    Accepts either an mb.Compound or an mbuild.path.Path as input.

    Parameters
    ----------
    system : mb.Compound or mbuild.path.build.Path
        The system to simulate. If a Path is given, it is converted
        to a Compound internally and positions are synced back after runs.
    forcefield : foyer/gmso Forcefield or None
        The forcefield to apply. If None, default LJ + harmonic bond/angle
        parameters are used.
    r_cut : float (nm)
        The cutoff distance used in the non-bonded pair neighborlist.
    run_on_gpu : bool or None, default None
        If None, auto-select a device. If True use the GPU, if False the CPU.
    seed : int, default 1
        Seed for the HOOMD random number generator.
    box_buffer : float, default 10
        Padding (nm) added around the compound when a bounding box is generated.
        Used only when neither box nor compound.box is set.
    box : mb.Box or sequence of float or None, default None
        Explicit orthorhombic box as [Lx, Ly, Lz] (or an mb.Box). Overrides
        compound.box and the bounding-box fallback. Pass a constraint's
        box_lengths so a packed Path keeps one fixed periodic cell across
        repeated MC/MD rounds.
    integrate_compounds : list of mb.Compound or list of int, default None
        Compounds to integrate while all others are held fixed. Mutually
        exclusive with fixed_compounds.
        If a list of integers are passed, particles are chosen by matching indices.
    fixed_compounds : list of mb.Compound or list of int, default None
        Compounds held fixed while all others are integrated. Mutually
        exclusive with integrate_compounds.
        If a list of integers are passed, particles are chosen by matching indices.
    kick : bool, default True
        Nudge coordinates before simulating. This can be critical to remove
        flat dihedrals.
    speedup_by_moltag : bool, default False
        Passed to ``gmso.parameterization.apply`` when a foyer/gmso forcefield
        is given. Atom-types only the first molecule of each name and copies
        its types to the others, assuming same-named molecules have the same
        atoms in the same order. Name molecules accordingly before setting it,
        e.g. chains of different length need different names.
    """

    def __init__(
        self,
        system,
        forcefield=None,
        r_cut=1.0,
        run_on_gpu=None,
        seed=1,
        box_buffer=10,
        box=None,
        integrate_compounds=None,
        fixed_compounds=None,
        kick=True,
        speedup_by_moltag=False,
    ):

        if isinstance(integrate_compounds, Compound):
            integrate_compounds = [integrate_compounds]
        elif integrate_compounds is not None:
            integrate_compounds = list(integrate_compounds)
        if isinstance(fixed_compounds, Compound):
            fixed_compounds = [fixed_compounds]
        elif fixed_compounds is not None:
            fixed_compounds = list(fixed_compounds)

        if integrate_compounds and fixed_compounds:
            raise RuntimeError(
                "You can specify only one of integrate_compounds and fixed_compounds."
            )

        # Resolve input type
        compound, self._is_path, self._original_system, self.original_coords = (
            _resolve_input(system)
        )

        if kick:
            compound._kick(seed=seed)

        if run_on_gpu is None:
            device = hoomd.device.auto_select()
        elif run_on_gpu:
            try:
                device = hoomd.device.GPU()
                logger.info(f"GPU found, running on device {device.device}")
            except RuntimeError:
                logger.warning(
                    "Unable to find compatible GPU device, running on CPU. "
                    "Set `run_on_gpu = False` or see HOOMD documentation."
                )
                device = hoomd.device.CPU()
        else:
            device = hoomd.device.CPU()

        self.compound = compound
        self.forcefield = forcefield
        self.r_cut = r_cut
        self.integrate_compounds = integrate_compounds
        self.fixed_compounds = fixed_compounds
        self.box_buffer = box_buffer
        self.box = box
        self.speedup_by_moltag = speedup_by_moltag
        self.energies = []
        box_has_origin = self._resolve_compound_box()
        box_lengths = np.asarray(self.compound.box.lengths, dtype=float)

        self.compound.xyz, self._centered, self._origin = _normalize_to_box_convention(
            self.compound.xyz, box_lengths, has_origin=box_has_origin
        )
        self._frame_offset = self._frame_offset_for(box_lengths)
        self._get_integrate_group()

        # The cached snapshot supplies topology and forces only; its particle
        # positions are always overwritten from the compound's current xyz.
        self._topology_key = _topology_key(self.compound)
        last_snapshot, last_forces, last_params = compound._get_sim_data()
        reuse = (
            last_snapshot is not None
            and _same_build(self._build_params(), last_params)
            and "orig_force_params" in last_params
            and np.allclose(last_snapshot.configuration.box[:3], box_lengths)
        )

        # Cached forces may still carry a previous run's scaling, so their
        # unscaled params are recorded once, when built, and cached with them.
        if reuse:
            snapshot = last_snapshot
            _set_snapshot_positions(snapshot, self.compound.xyz - self._frame_offset)
            self.forces = last_forces
            self._orig_force_params = last_params["orig_force_params"]
        else:
            snapshot, self.forces = self._to_hoomd_snap_forces()
            self._orig_force_params = self._snapshot_force_params()
            compound._add_sim_data(
                state=snapshot,
                forces=self.forces,
                build_params={
                    **self._build_params(),
                    "orig_force_params": self._orig_force_params,
                },
            )

        self.active_forces = []
        super().__init__(device=device, seed=seed)
        self.create_state_from_snapshot(snapshot)

    def nvt(
        self,
        n_steps,
        kT,
        dt,
        tau,
        forces_handler=None,
        thermostat=hoomd.md.methods.thermostats.Berendsen,
    ):
        """Run an NVT simulation on an mBuild Compound or Path.

        Parameters
        ----------
        n_steps : int
            Number of timesteps to run.
        kT : float or list of float
            Thermal energy. A list of two values ramps between them (kT_start, kT_finish).
        dt : float
            Timestep size.
        tau : float
            Thermostat coupling time constant.
        forces_handler : ForcesHandler or None, default None
            Scales forces for this run only, relative to their original
            params; see ForcesHandler. If None, all forces are active at
            their original strength, whatever earlier runs used.
        thermostat : hoomd thermostat class
            Thermostat used by the integration method.
        """
        self.original_coords = np.copy(self.compound.xyz)
        self._set_active_forces(forces_handler)

        kT, thermal_kT = _kT_variant(kT, self.timestep, n_steps)

        nvt_method = hoomd.md.methods.ConstantVolume(
            filter=self._get_integrate_group(),
            thermostat=thermostat(kT=kT, tau=tau),
        )
        self.set_integrator(method=nvt_method, dt=dt)
        self.state.thermalize_particle_momenta(filter=hoomd.filter.All(), kT=thermal_kT)

        if self.energies == []:
            self.run(0)
            self._store_current_energies()

        self.run(n_steps)
        self._store_current_energies()
        self.operations.integrator = None
        self._update_positions()
        self._update_snapshot()

    def box_update(
        self,
        n_steps,
        kT,
        dt,
        tau,
        target_box,
        update_period,
        forces_handler=None,
        thermostat=hoomd.md.methods.thermostats.Berendsen,
    ):
        """Run an NVT simulation while updating the simulation volume,
        and optionally annealing between an initial and final temperature.

        Parameters
        ----------
        n_steps : int
            Number of timesteps to run.
        kT : float or list of float
            Thermal energy. A list of two values ramps between them.
        dt : float
            Timestep size.
        tau : float
            Thermostat coupling time constant.
        target_box : hoomd.Box
            Box to interpolate the simulation volume toward.
        update_period : int
            Number of timesteps between box resize updates.
        forces_handler : ForcesHandler or None, default None
            Scales forces for this run only, relative to their original
            params; see ForcesHandler. If None, all forces are active at
            their original strength, whatever earlier runs used.
        thermostat : hoomd thermostat class
            Thermostat used by the integration method.
        """
        self.original_coords = np.copy(self.compound.xyz)
        self._set_active_forces(forces_handler)

        kT, thermal_kT = _kT_variant(kT, self.timestep, n_steps)

        nvt_method = hoomd.md.methods.ConstantVolume(
            filter=self._get_integrate_group(),
            thermostat=thermostat(kT=kT, tau=tau),
        )
        self.set_integrator(method=nvt_method, dt=dt)
        self.state.thermalize_particle_momenta(filter=hoomd.filter.All(), kT=thermal_kT)

        # Set box updater here
        resize_trigger = hoomd.trigger.Periodic(update_period)
        box_ramp = hoomd.variant.Ramp(
            A=0, B=1, t_start=self.timestep, t_ramp=int(n_steps)
        )
        box_variant = hoomd.variant.box.Interpolate(
            initial_box=self.state.box, final_box=target_box, variant=box_ramp
        )
        box_resizer = hoomd.update.BoxResize(
            box=box_variant,
            trigger=resize_trigger,
        )
        self.operations.updaters.append(box_resizer)

        if self.energies == []:
            self.run(0)
            self._store_current_energies()

        self.run(n_steps)
        self.operations.updaters.remove(box_resizer)
        # HOOMD resizes about the origin, so the offset must be re-derived.
        self._frame_offset = self._frame_offset_for(np.asarray(self.state.box.L))
        self._store_current_energies()
        self.operations.integrator = None
        self._update_positions()
        self._update_snapshot()
        # A resized bounding box still has no origin, so keep it marked.
        if "bbox_lengths" in self.compound._hoomd_data:
            self.compound._hoomd_data["bbox_lengths"] = np.asarray(
                self.compound.box.lengths, dtype=float
            )

    def cap_displacement(
        self,
        n_steps,
        dt,
        forces_handler=None,
        max_displacement=1e-3,
    ):
        """Run a capped-displacement simulation.

        Parameters
        ----------
        n_steps : int
            Number of timesteps to run.
        dt : float
            Timestep size.
        forces_handler : ForcesHandler or None, default None
            Scales forces for this run only, relative to their original
            params; see ForcesHandler. If None, all forces are active at
            their original strength, whatever earlier runs used.
        max_displacement : float (nm), default 1e-3
            Maximum distance a particle may move in a single timestep.

        Notes
        -----
        A larger dt is often more stable here: it lets max_displacement
        dominate the position update, so the step behaves like a steepest
        descent minimizer capped at max_displacement. Too small a dt keeps the
        cap from engaging and reverts to plain NVE dynamics, which can build up
        velocity and run away on stiff potentials.
        """
        self.original_coords = np.copy(self.compound.xyz)
        self._set_active_forces(forces_handler)

        displacement_capped = hoomd.md.methods.DisplacementCapped(
            filter=self._get_integrate_group(),
            maximum_displacement=max_displacement,
        )
        self.set_integrator(method=displacement_capped, dt=dt)

        if self.energies == []:
            self.run(0)
            self._store_current_energies()

        self.run(n_steps)
        self._store_current_energies()
        self.operations.integrator = None
        self._update_positions()
        self._update_snapshot()

    def fire(
        self,
        n_steps,
        forces_handler=None,
        n_iterations=1,
        dt=1e-5,
        min_steps_adapt=5,
        min_steps_conv=100,
        finc_dt=1.1,
        fdec_dt=0.5,
        alpha_start=0.1,
        fdec_alpha=0.95,
        force_tol=1e-2,
        angmom_tol=1e-2,
        energy_tol=1e-6,
    ):
        """Run FIRE energy minimization.

        Parameters
        ----------
        n_steps : int
            Number of timesteps per minimization iteration.
        forces_handler : ForcesHandler or None, default None
            Scales forces for this run only, relative to their original
            params; see ForcesHandler. If None, all forces are active at
            their original strength, whatever earlier runs used.
        n_iterations : int, default 1
            Number of minimization iterations, resetting the integrator between
            each.
        dt : float, default 1e-5
            Timestep size.
        min_steps_adapt : int, default 5
            Number of steps energy must decrease before adapting the timestep.
        min_steps_conv : int, default 100
            Number of consecutive steps meeting the tolerances before the run is
            considered converged.
        finc_dt : float, default 1.1
            Factor by which the timestep is increased.
        fdec_dt : float, default 0.5
            Factor by which the timestep is decreased.
        alpha_start : float, default 0.1
            Initial value of the velocity mixing parameter.
        fdec_alpha : float, default 0.95
            Factor by which the mixing parameter is decreased.
        force_tol : float, default 1e-2
            Force convergence tolerance.
        angmom_tol : float, default 1e-2
            Angular momentum convergence tolerance.
        energy_tol : float, default 1e-6
            Energy convergence tolerance.
        """
        self.original_coords = np.copy(self.compound.xyz)
        self._set_active_forces(forces_handler)

        nvt_method = hoomd.md.methods.ConstantVolume(filter=self._get_integrate_group())
        self._set_fire_integrator(
            dt=dt,
            force_tol=force_tol,
            angmom_tol=angmom_tol,
            energy_tol=energy_tol,
            finc_dt=finc_dt,
            fdec_dt=fdec_dt,
            alpha_start=alpha_start,
            fdec_alpha=fdec_alpha,
            min_steps_adapt=min_steps_adapt,
            min_steps_conv=min_steps_conv,
            methods=[nvt_method],
        )

        if self.energies == []:
            self.run(0)
            self._store_current_energies()

        for _ in range(n_iterations):
            self.run(n_steps)
            self.operations.integrator.reset()

        self._store_current_energies()
        self.operations.integrator = None
        self._update_positions()
        self._update_snapshot()

    def get_energy(self):
        """Return energies by force type across all stored frames.

        Frames where a force was not active are NaN.

        Notes:
        ------
        Energies are calcualted from the last snapshot of the simulation,
        and use the forces and integrator from the last simulation call.
        Therefore, the values from multiple simulation calls may not be
        directly comparable when changing the underlying forces or
        integration method (e.g., using ForcesHandler).
        """
        if not self.energies:
            logger.info(f"No energies currently stored in {self}")
            return None
        returnDict = {}
        n_frames = len(self.energies)
        for frame, energyDict in enumerate(self.energies):
            for ffkey in energyDict:
                if ffkey not in returnDict:
                    returnDict[ffkey] = np.full(n_frames, np.nan)
                returnDict[ffkey][frame] = energyDict[ffkey]
        return returnDict

    def recover(self):
        """Reset the system coordinates as they were before the last run.

        Rewinds the HOOMD state and the cached snapshot as well, so a later run
        or a new Simulation built from this compound starts from the restored
        coordinates. Energies stored by that run are dropped.
        """
        _recover(self._original_system, self.original_coords)
        self.compound.xyz = self.original_coords
        with self.state.cpu_local_snapshot as snap:
            particles = snap.particles.rtag[:]
            snap.particles.position[particles] = (
                self.original_coords - self._frame_offset
            )
        self._update_snapshot()
        if self.energies:
            self.energies.pop()

    def _build_params(self):
        """Inputs the cached snapshot and forces are built from."""
        if self.box is not None:
            lengths = self.box.lengths if isinstance(self.box, Box) else self.box
        elif self.compound.box:
            lengths = self.compound.box.lengths
        else:
            lengths = None
        return {
            "forcefield": self.forcefield
            if self.forcefield is not None
            else _DEFAULT_FF,
            "box": tuple(float(i) for i in lengths) if lengths is not None else None,
            "r_cut": self.r_cut,
            "topology": self._topology_key,
        }

    def _resolve_compound_box(self):
        """Settle self.compound.box from the explicit box, or a bounding box.

        Returns False when the box was made from the bounding box, which has
        lengths but no origin to place the coordinates against. That box is
        stored on the compound, so its lengths are remembered and a later
        simulation of the same compound treats it the same way.
        """
        sim_data = self.compound._hoomd_data
        if self.box is not None:
            # Explicit box (e.g. a constraint's orthorhombic box_lengths) wins,
            # so the periodic cell is stable across repeated MC/MD rounds.
            self.compound.box = (
                self.box if isinstance(self.box, Box) else Box(lengths=list(self.box))
            )
        elif not self.compound.box:
            self.compound.box = self.compound.get_boundingbox(pad_box=self.box_buffer)
            sim_data["bbox_lengths"] = np.asarray(
                self.compound.box.lengths, dtype=float
            )
            return False
        else:
            bbox_lengths = sim_data.get("bbox_lengths")
            if bbox_lengths is not None and np.allclose(
                self.compound.box.lengths, bbox_lengths
            ):
                return False
        # Any other box is a periodic cell with an origin.
        sim_data.pop("bbox_lengths", None)
        return True

    def _frame_offset_for(self, box_lengths):
        """Translation from HOOMD's frame back to the compound's, for a box."""
        return self._origin + np.where(
            self._centered, 0.0, np.asarray(box_lengths, dtype=float) / 2.0
        )

    def _to_hoomd_snap_forces(self):
        """Convert compound to HOOMD snapshot and forces."""
        assert self.compound.box is not None, (
            "box must be resolved before building the snapshot"
        )

        from mbuild.utils.simulation.path_forces import (
            PathForcefield,
            generate_ff_from_path,
        )

        top = self.compound.to_gmso()
        top.identify_connections()

        if isinstance(self.forcefield, PathForcefield) or (
            self._is_path and self.forcefield is None
        ):
            # No atomistic information available, use a KG-based CG forcefield.
            pff = (
                self.forcefield
                if isinstance(self.forcefield, PathForcefield)
                else PathForcefield()
            )
            snap, _ = gmso.external.to_gsd_snapshot(top=top, shift_coords=False)
            forces = generate_ff_from_path(
                snap,
                radius=pff.radius,
                bond_length=pff.bond_length,
                btype=pff.btype,
                angles_sampler=pff.angles,
                dihedrals_sampler=pff.dihedrals,
                epsilon=pff.epsilon,
                r_cut=pff.r_cut,
            )
        elif self.forcefield is not None:
            apply(
                top,
                forcefields=self.forcefield,
                ignore_params=["dihedral", "improper"],
                speedup_by_moltag=self.speedup_by_moltag,
            )
            forces, _ = gmso.external.to_hoomd_forcefield(top, r_cut=self.r_cut)
            snap, _ = gmso.external.to_gsd_snapshot(top=top, shift_coords=False)
            forces = list(set().union(*forces.values()))
        else:  # No GMSO/Foyer FF given, use the UFF-generated parameters
            from mbuild.utils.simulation.uff import assign_uff_types, uff_forces

            _, order_map = assign_uff_types(top, self.compound)
            snap, _ = gmso.external.to_gsd_snapshot(top=top, shift_coords=False)
            forces = uff_forces(top, snap, order_map, r_cut=self.r_cut)

        # gmso is told not to shift, so apply the translation into HOOMD's
        # frame here, where the offset is known rather than inferred.
        _set_snapshot_positions(
            snap, np.asarray(snap.particles.position) - self._frame_offset
        )
        return snap, forces

    def _snapshot_force_params(self):
        """Snapshot current force params for later restoration."""
        orig = {}
        for force in self.forces:
            if not hasattr(force, "params"):
                continue
            # Deep copy so table arrays are not shared with the live force.
            orig[id(force)] = {
                param: copy.deepcopy(dict(force.params[param]))
                for param in force.params
            }
        return orig

    def _restore_force_params(self):
        """Reset every force to its unscaled params, undoing any ForcesHandler."""
        for force in self.forces:
            for param, values in self._orig_force_params.get(id(force), {}).items():
                force.params[param] = copy.deepcopy(values)

    def _set_active_forces(self, forces_handler):
        """Activate forces for a run, scaled by forces_handler if given."""
        if forces_handler is not None:
            forces_handler.scale_sim(self)
        else:
            self._restore_force_params()
            self.active_forces = list(self.forces)

    def _particle_tags(self, compounds, name):
        """Resolve Compounds or particle indices into a list of HOOMD tags."""
        if all(isinstance(i, Compound) for i in compounds):
            indices = []
            for comp in compounds:
                indices.extend(self.compound.get_child_indices(comp))
        elif all(isinstance(i, numbers.Integral) for i in compounds):
            indices = compounds
        else:
            got = sorted({type(i).__name__ for i in compounds})
            raise TypeError(
                f"{name} must be all mb.Compound or all integers, got {got}."
            )
        return [int(i) for i in indices]

    def _get_integrate_group(self):
        """Return the HOOMD filter for the integration group."""
        if self.integrate_compounds and not self.fixed_compounds:
            tags = self._particle_tags(self.integrate_compounds, "integrate_compounds")
            return hoomd.filter.Tags(tags)
        elif self.fixed_compounds and not self.integrate_compounds:
            tags = self._particle_tags(self.fixed_compounds, "fixed_compounds")
            return hoomd.filter.SetDifference(
                hoomd.filter.All(), hoomd.filter.Tags(tags)
            )
        else:
            return hoomd.filter.All()

    def _get_force(self, instance, active_only=False):
        """Return a force of type instance, searching only active_forces if active_only.

        Raises ValueError if there is none.
        """
        if active_only:
            iterForcesSet = set(self.active_forces)
        else:
            iterForcesSet = set(self.forces)
        for force in iterForcesSet:
            if isinstance(force, instance):
                return force
        raise ValueError(f"No force of {instance} was found.")

    def _get_dpd_from_lj(self, A):
        """Make a best-guess DPD force from types and parameters of an LJ force."""
        lj_force = self._get_force(hoomd.md.pair.LJ)
        dpd = hoomd.md.pair.DPDConservative(nlist=lj_force.nlist)
        for param in lj_force.params:
            dpd.params[param] = {"A": A}
            dpd.r_cut[param] = lj_force.params[param]["sigma"]
        return dpd

    def _set_fire_integrator(
        self,
        dt,
        force_tol,
        angmom_tol,
        energy_tol,
        methods,
        finc_dt,
        fdec_dt,
        alpha_start,
        fdec_alpha,
        min_steps_adapt,
        min_steps_conv,
    ):
        """Set a FIRE minimizer with the active forces as the integrator.

        The arguments are passed to ``hoomd.md.minimize.FIRE``. See ``fire``.
        """
        fire = hoomd.md.minimize.FIRE(
            dt=dt,
            force_tol=force_tol,
            angmom_tol=angmom_tol,
            energy_tol=energy_tol,
            finc_dt=finc_dt,
            fdec_dt=fdec_dt,
            alpha_start=alpha_start,
            fdec_alpha=fdec_alpha,
            min_steps_adapt=min_steps_adapt,
            min_steps_conv=min_steps_conv,
            methods=methods,
        )
        fire.forces = self.active_forces
        self.operations.integrator = fire

    def set_integrator(self, dt, method):
        """Set up an integrator with the currently active forces.

        ``nvt``, ``box_update``, ``cap_displacement``, and ``fire`` call this
        or build their own integrator, and clear it when they finish. Call it
        directly only to set up your own method before calling ``run``.

        Parameters
        ----------
        dt : float
            Integration timestep.
        method : hoomd.md.methods.Method
            The integration method, for example
            ``hoomd.md.methods.ConstantVolume``.
        """
        integrator = hoomd.md.Integrator(dt=dt)
        integrator.forces = self.active_forces
        integrator.methods = [method]
        self.operations.integrator = integrator

    def _update_snapshot(self):
        """Update the last snapshot and the compound's box stored in memory."""
        snapshot = self.state.get_snapshot()
        self.compound._add_sim_data(state=snapshot)
        Lx, Ly, Lz, xy, xz, yz = snapshot.configuration.box
        self.compound.box = Box.from_lengths_tilt_factors(
            lengths=(Lx, Ly, Lz), tilt_factors=(xy, xz, yz)
        )

    def _update_positions(self):
        """Update compound positions from snapshot and sync back to Path if needed."""
        with self.state.cpu_local_snapshot as snap:
            particles = snap.particles.rtag[:]
            pos = snap.particles.position[particles]
            # Undo the box-centering translation applied when building the
            # snapshot so coordinates return to the compound's original frame.
            self.compound.xyz = np.copy(pos) + self._frame_offset
        _sync_back(self.compound, self._is_path, self._original_system)

    def _store_current_energies(self):
        """Store energy from active forces."""
        new_energy = {}
        current_total_energy = 0
        for force in self.active_forces:
            ffname = force.__class__.__module__ + "." + force.__class__.__name__
            new_energy[ffname] = force.energy
            current_total_energy += force.energy
        new_energy["potential_energy"] = current_total_energy
        if new_energy:
            self.energies.append(new_energy)


class OpenMMSimulation:
    """A wrapper around OpenMM for running simulations on mBuild Compounds or Paths.

    Accepts either an mb.Compound or an mbuild.path.Path as input.

    Parameters
    ----------
    system : mb.Compound or mbuild.path.build.Path
        The system to simulate.
    forcefield : str or None
        A foyer-compatible forcefield name or XML path.
        If None, default LJ + harmonic bond/angle parameters are applied.
    box : mb.Box or sequence of float or None, default None
        Explicit orthorhombic box as [Lx, Ly, Lz] (or an mb.Box). Overrides
        compound.box, mirroring HoomdSimulation. Pass a constraint's box_lengths
        so a packed system keeps one fixed periodic cell across repeated rounds.
        If None and the compound has no box, the system is treated as
        non-periodic (OpenMM NoCutoff).
    constraints : str or None, default is None
        Bond constraints: None, "HBonds", "AllBonds", "HAngles".
    platform : str
        OpenMM platform: "CPU", "CUDA", "OpenCL", "Reference".
    nthreads : int
        Number of CPU threads (only relevant for CPU platform).
    r_cut : float, default 1.0
        Nonbonded cutoff distance (nm). Applied to any force that uses a
        cutoff, regardless of forcefield. Forces set to NoCutoff (for example
        non-periodic compounds) are unaffected.
    seed : int, default 1
        Seed for the coordinate kick, so kicks are reproducible.
    kick : bool, default True
        Nudge coordinates before simulating. This can be critical to remove
        flat dihedrals.
    """

    def __init__(
        self,
        system,
        forcefield=None,
        box=None,
        constraints=None,
        platform="CPU",
        nthreads=1,
        r_cut=1.0,
        seed=1,
        kick=True,
    ):
        from openmm import Platform
        from openmm.app import AllBonds, HAngles, HBonds

        # Resolve input type
        compound, self._is_path, self._original_system, self.original_coords = (
            _resolve_input(system)
        )

        self.compound = compound
        self.forcefield_name = forcefield
        self.r_cut = r_cut
        self.energies = []
        self.box = box

        # Explicit box overrides compound.box (parity with HoomdSimulation).
        if self.box is not None:
            compound.box = (
                self.box if isinstance(self.box, Box) else Box(lengths=list(self.box))
            )

        if kick:
            compound._kick(seed=seed)

        # Set up platform
        self._platform = Platform.getPlatformByName(platform)
        if platform == "CPU":
            self._platform.setPropertyDefaultValue("Threads", str(nthreads))

        # Parse constraints
        constraint_map = {
            None: None,
            "AllBonds": AllBonds,
            "HBonds": HBonds,
            "HAngles": HAngles,
        }
        if constraints not in constraint_map:
            raise ValueError(
                f"Invalid constraints: {constraints}. "
                f"Options: {list(constraint_map.keys())}"
            )
        self._constraints = constraint_map[constraints]

        # Build system
        from mbuild.utils.simulation.path_forces import PathForcefield

        if isinstance(forcefield, PathForcefield):
            # Path relaxation is HOOMD-only by design; there is no OpenMM
            # backend for the coarse Kremer-Grest path forcefield.
            raise NotImplementedError(
                "OpenMMSimulation does not yet support PathForcefield. Use "
                "HoomdSimulation for coarse Kremer-Grest path relaxation."
            )
        if forcefield is not None:
            self._build_from_forcefield(compound, forcefield)
        else:
            self._build_uff_system(compound, r_cut=self.r_cut)

        # Apply the requested nonbonded cutoff to whichever forces use one,
        # independent of how the system was parameterized.
        self._apply_cutoff()

    def minimize(self, n_steps=1000, tolerance=10.0):
        """Energy minimize the system.

        Parameters
        ----------
        n_steps : int
        tolerance : float
            Tolerance in kJ/mol/nm.
        """
        import openmm.unit as u
        from openmm.openmm import LangevinIntegrator

        integrator = LangevinIntegrator(
            298 * u.kelvin, 1.0 / u.picosecond, 0.002 * u.picoseconds
        )
        self._create_simulation(integrator)
        self.simulation.minimizeEnergy(
            maxIterations=n_steps,
            tolerance=tolerance * u.kilojoules_per_mole / u.nanometer,
        )
        self._record_energies()
        self._update_compound_positions()

    def nvt(self, n_steps, T=300, dt=0.002, friction=1.0, report_interval=None):
        """Run an NVT (Langevin) simulation.

        Parameters
        ----------
        n_steps : int
        T : float
            Temperature in Kelvin.
        dt : float
            Timestep in picoseconds.
        friction : float
            Friction coefficient in 1/ps.
        report_interval : int or None
            If given, record energies every this many steps.
        """
        import openmm.unit as u
        from openmm.openmm import LangevinIntegrator

        integrator = LangevinIntegrator(
            T * u.kelvin, friction / u.picosecond, dt * u.picoseconds
        )
        self._create_simulation(integrator)

        if report_interval:
            for i in range(0, n_steps, report_interval):
                chunk = min(report_interval, n_steps - i)
                self.simulation.step(chunk)
                self._record_energies()
        else:
            self.simulation.step(n_steps)
            self._record_energies()

        self._update_compound_positions()

    def recover(self):
        """Reset the coordinates to what they were when this Simulation was made.

        Rewinds the positions the next run starts from, and clears stored
        energies along with them.
        """
        import openmm.unit as u

        _recover(self._original_system, self.original_coords)
        self.compound.xyz = self.original_coords
        self.positions = self.original_coords * u.nanometer
        self.energies = []

    def get_energy(self):
        """Return recorded energies as dict of arrays."""
        if not self.energies:
            return None
        keys = self.energies[0].keys()
        return {k: np.array([e.get(k) for e in self.energies]) for k in keys}

    def _build_from_forcefield(self, compound, forcefield):
        """Build OpenMM system using foyer."""
        import openmm

        foyer = import_("foyer")

        to_parmed = compound.to_parmed()
        extension = os.path.splitext(forcefield)[-1]
        if extension == ".xml":
            ff = foyer.Forcefield(forcefield_files=forcefield)
        else:
            ff = foyer.Forcefield(name=forcefield)
        self._parmed = ff.apply(to_parmed)

        if self._constraints is not None:
            self.system = self._parmed.createSystem(constraints=self._constraints)
        else:
            self.system = self._parmed.createSystem()

        # For non-periodic compounds, ensure NonbondedForce uses NoCutoff
        if not compound.box:
            for i in range(self.system.getNumForces()):
                force = self.system.getForce(i)
                if isinstance(force, openmm.NonbondedForce):
                    force.setNonbondedMethod(openmm.NonbondedForce.NoCutoff)

        self.topology = self._parmed.topology
        self.positions = self._parmed.positions

    def _build_uff_system(self, compound, r_cut=1.0):
        """Build an OpenMM system parameterized with UFF.

        Used when no explicit forcefield is given. Parameters are computed from
        elements and bond orders and emitted as openmm.Force objects.

        Parameters
        ----------
        compound : mb.Compound
        r_cut : float, default 1.0
            Nonbonded cutoff (nm), used only for periodic compounds.
        """
        import openmm
        import openmm.unit as u
        from openmm.app import Element, Topology

        from mbuild.utils.simulation.uff import assign_uff_types, uff_forces

        top = compound.to_gmso()
        top.identify_connections()
        # to_gmso always fills top.box with a bounding box; only treat the
        # system as periodic when the compound itself defines a box.
        if not compound.box:
            top.box = None
        _, order_map = assign_uff_types(top, compound)

        particles_list = list(compound.particles())
        self.system = openmm.System()
        for p in particles_list:
            self.system.addParticle(float(p.element.mass) * u.amu)

        if compound.box:
            Lx, Ly, Lz = compound.box.lengths
            self.system.setDefaultPeriodicBoxVectors(
                openmm.Vec3(Lx, 0, 0) * u.nanometer,
                openmm.Vec3(0, Ly, 0) * u.nanometer,
                openmm.Vec3(0, 0, Lz) * u.nanometer,
            )

        for force in uff_forces(top, None, order_map, r_cut=r_cut, backend="openmm"):
            self.system.addForce(force)

        # Build an OpenMM topology with real elements and bonds.
        sites_list = list(top.sites)
        site_idx = {s: i for i, s in enumerate(sites_list)}
        topology = Topology()
        chain = topology.addChain()
        for p in particles_list:
            residue = topology.addResidue(p.name, chain)
            topology.addAtom(p.name, Element.getBySymbol(p.element.symbol), residue)
        atoms_list = list(topology.atoms())
        for bond in top.bonds:
            m0, m1 = bond.connection_members
            topology.addBond(atoms_list[site_idx[m0]], atoms_list[site_idx[m1]])

        self.topology = topology
        self.positions = compound.xyz * u.nanometer

    def _apply_cutoff(self):
        """Set the nonbonded cutoff distance on every force that uses one.

        In OpenMM the cutoff lives on each nonbonded force object, not on the
        simulation. This sets self.r_cut on any NonbondedForce or
        CustomNonbondedForce whose method uses a cutoff, leaving NoCutoff forces
        untouched.
        """
        import openmm

        for i in range(self.system.getNumForces()):
            force = self.system.getForce(i)
            if isinstance(force, openmm.NonbondedForce):
                if force.getNonbondedMethod() != openmm.NonbondedForce.NoCutoff:
                    force.setCutoffDistance(self.r_cut)
            elif isinstance(force, openmm.CustomNonbondedForce):
                no_cutoff = openmm.CustomNonbondedForce.NoCutoff
                if force.getNonbondedMethod() != no_cutoff:
                    force.setCutoffDistance(self.r_cut)

    def _create_simulation(self, integrator):
        """Create an OpenMM Simulation object."""
        from openmm.app.simulation import Simulation

        self.simulation = Simulation(
            self.topology, self.system, integrator, self._platform
        )
        self.simulation.context.setPositions(self.positions)

    def _update_compound_positions(self):
        """Write positions back to compound and sync to Path if needed."""
        state = self.simulation.context.getState(getPositions=True)
        pos = state.getPositions(asNumpy=True)
        pos_array = np.array(pos)  # nm
        if not np.any(np.isnan(pos_array)):
            self.compound.xyz = pos_array
            # Store updated positions so next _create_simulation uses them
            self.positions = pos
        else:
            logger.warning("NaN positions detected; compound not updated.")
            return
        _sync_back(self.compound, self._is_path, self._original_system)

    def _record_energies(self):
        """Record current potential energy."""
        import openmm.unit as u

        state = self.simulation.context.getState(getEnergy=True)
        pe = state.getPotentialEnergy().value_in_unit(u.kilojoules_per_mole)
        self.energies.append({"potential_energy": pe})


class ForcesHandler:
    """Provides a quick method for tuning HOOMD forces.

    Each ``scale_*`` value multiplies a force's original parameters, the ones
    it was built with, for the run the handler is passed to. A value of 1 uses
    the original force and 0 leaves the force out of the run.

    Parameters
    ----------
    dpd : float, default 0.0
        If > 0, replaces LJ with DPDConservative.
    scale_bond : float, default 1.0
    scale_angle : float, default 1.0
    scale_lj : float, default 1.0
    scale_periodic : float, default 0.0
    scale_opls : float, default 0.0
    scale_improper : float, default 0.0
    scale_charge : float, default 0.0

    Notes
    -----
    Scaling is never cumulative. Every run starts from the original
    parameters, so a scale applies only to the run it is passed to:

    - To return to full strength, run without a handler, or pass a scale of 1.
      Do not pass the inverse of an earlier scale: after ``scale_bond=0.25``,
      ``scale_bond=4`` gives bonds 4 times their original strength, not 1.
    - Repeating a run, or creating a new ``HoomdSimulation`` of the same
      compound, applies the same scale again rather than compounding it.

    ``ForcesHandler()`` is not the same as no handler. The dihedral, improper
    and charge scales default to 0, so a default handler turns those forces
    off. Pass 1 explicitly to keep them.

    Each scale applies to every force of these HOOMD types:

    - ``scale_lj``: ``pair.LJ`` and the 1-4 ``special_pair.LJ``. With
      ``dpd > 0``, DPD replaces both.
    - ``scale_charge``: the 1-4 ``special_pair.Coulomb``, plus the
      ``pair.Ewald`` and ``pppm.Coulomb`` halves of long-range electrostatics.
      Those two have no per-type strength to scale, so any non-zero value
      runs them at full strength, with a warning unless it is 1.
    - ``scale_bond``: ``bond.Harmonic`` and ``bond.FENEWCA``. FENE ``k`` and
      ``epsilon`` are both scaled; ``r0`` is not, so bonds still cannot
      stretch past it.
    - ``scale_angle``: ``angle.Harmonic`` and tabulated ``angle.Table``.
    - ``scale_periodic``: ``dihedral.Periodic`` and tabulated
      ``dihedral.Table``. Because it defaults to 0, the default handler turns
      off the dihedral table of a path forcefield.
    - ``scale_opls``: ``dihedral.OPLS``.
    - ``scale_improper``: ``improper.Periodic``.

    Forces of any other type are left out of runs that use a handler.

    A path forcefield leaves angle and dihedral partners out of the LJ when a
    table covers them, so the table is the only force keeping those beads
    apart. Scaling it down or turning it off lets them overlap, which can be
    useful during a soft push-off.
    """

    def __init__(
        self,
        dpd=0.0,
        scale_angle=1,
        scale_bond=1,
        scale_lj=1,
        scale_periodic=0,
        scale_opls=0,
        scale_improper=0,
        scale_charge=0,
    ):
        self.dpd = dpd
        self.scale_forces = {
            "lj": scale_lj,
            "charge": scale_charge,
            "bond": scale_bond,
            "angle": scale_angle,
            "opls": scale_opls,
            "periodic": scale_periodic,
            "improper": scale_improper,
        }
        self.forcesDict = {}

    def scale_sim(self, sim):
        """Reset sim's forces to their original params, then apply the scaling factors.

        Sets ``sim.active_forces`` to the forces this handler keeps.
        """
        # Start from unscaled params, including forces this handler turns off,
        # so every scale below multiplies the original values.
        sim._restore_force_params()
        sim.active_forces = []
        for key, scalar in self.scale_forces.items():
            if not scalar:
                continue
            if key == "lj" and self.dpd:
                dpd = sim._get_dpd_from_lj(A=self.dpd)
                sim.active_forces.append(dpd)
                self.forcesDict["lj"] = sim._get_force(hoomd.md.pair.LJ)
                self.forcesDict["dpd"] = dpd
                # DPD stands in for every LJ, including the 1-4 special pairs.
                continue

            for instance, terms in _SCALED_FORCES[key]:
                for force in sim.forces:
                    if not isinstance(force, instance):
                        continue
                    if terms is None:
                        if scalar != 1:
                            logger.warning(
                                f"scale_{key}={scalar} cannot scale "
                                f"{type(force).__name__}, which has no "
                                "per-type strength; it runs at full strength."
                            )
                    else:
                        for param in force.params:
                            values = dict(force.params[param])
                            for term in terms:
                                values[term] = np.multiply(values[term], scalar)
                            force.params[param] = values
                    sim.active_forces.append(force)
                    self.forcesDict.setdefault(key, force)


# Force classes each ForcesHandler scale applies to, with the params it
# multiplies. None marks forces with no per-type strength to scale, such as
# the two halves of PPPM electrostatics, which are only turned on or off.
_SCALED_FORCES = {
    "lj": (
        (hoomd.md.pair.LJ, ("epsilon",)),
        (hoomd.md.special_pair.LJ, ("epsilon",)),
    ),
    "charge": (
        (hoomd.md.special_pair.Coulomb, ("alpha",)),
        (hoomd.md.pair.Ewald, None),
        (hoomd.md.long_range.pppm.Coulomb, None),
    ),
    "bond": (
        (hoomd.md.bond.Harmonic, ("k",)),
        # Scaling k and epsilon scales the whole bond; r0 still caps its length.
        (hoomd.md.bond.FENEWCA, ("k", "epsilon")),
    ),
    "angle": (
        (hoomd.md.angle.Harmonic, ("k",)),
        (hoomd.md.angle.Table, ("U", "tau")),
    ),
    "opls": ((hoomd.md.dihedral.OPLS, ("k1", "k2", "k3", "k4")),),
    "periodic": (
        (hoomd.md.dihedral.Periodic, ("k",)),
        (hoomd.md.dihedral.Table, ("U", "tau")),
    ),
    "improper": ((hoomd.md.improper.Periodic, ("k",)),),
}


def _resolve_input(system):
    """Convert a Path or Compound input into an mBuild Compound.

    Parameters
    ----------
    system : mb.Compound or mbuild.path.build.Path
        The input system.

    Returns
    -------
    compound : mb.Compound
    is_path : bool
        Whether the original input was a Path.
    original : the original input object
    """
    import mbuild.path.build

    if isinstance(system, mbuild.path.build.Path):
        return system.to_compound(), True, system, np.copy(system.coordinates)
    elif isinstance(system, Compound):
        return system, False, system, np.copy(system.xyz)
    else:
        raise TypeError(
            f"Expected an mb.Compound or mbuild.path.Path, got {type(system)}."
        )


def _same_build(new, cached):
    """Compare two sets of build params, matching forcefields by identity."""
    if cached is None:
        return False
    return (
        new["forcefield"] is cached["forcefield"]
        and new["box"] == cached["box"]
        and new["r_cut"] == cached["r_cut"]
        and new["topology"] == cached.get("topology")
    )


def _topology_key(compound):
    """Hash of the particles and bonds that a snapshot and its forces are built from."""
    index = {particle: i for i, particle in enumerate(compound.particles())}
    particles = tuple(
        (p.name, p.element.symbol if p.element else None, p.charge) for p in index
    )
    bonds = tuple(
        sorted(
            (*sorted((index[a], index[b])), str(data.get("bond_order")))
            for a, b, data in compound.bonds(return_bond_order=True)
        )
    )
    return hash((particles, bonds))


def _set_snapshot_positions(snap, positions):
    """Write positions into a snapshot, wrapped into the half-open box [-L/2, L/2).

    HOOMD rejects a particle on or past a face, e.g. one nudged there by _kick
    against a tight box. Image flags are reset since the positions no longer
    follow the previous run.
    """
    L = np.asarray(snap.configuration.box[:3], dtype=float)
    pos = wrap(np.asarray(positions, dtype=np.float32), L, mins=-L / 2.0)
    if isinstance(snap.particles.position, np.ndarray):
        snap.particles.position[:] = pos
    else:
        snap.particles.position = pos
    if isinstance(snap.particles.image, np.ndarray):
        snap.particles.image[:] = 0


def _kT_variant(kT, t_start, n_steps):
    """Return (thermostat kT, initial kT), ramping if kT is [start, finish]."""
    if not isinstance(kT, (list, tuple, np.ndarray)):
        return kT, kT
    if len(kT) != 2:
        raise ValueError(
            f"kT should be a single value or [kT_start, kT_finish], got {kT}."
        )
    ramp = hoomd.variant.Ramp(A=kT[0], B=kT[1], t_start=t_start, t_ramp=int(n_steps))
    return ramp, kT[0]


def _normalize_to_box_convention(xyz, box_lengths, has_origin=True):
    """Wrap coordinates into whichever box convention the compound already uses.

    Coordinates are written either centered on the origin, spanning
    ``[-L/2, L/2)``, or from a corner, spanning ``[0, L)``. ``gmso``'s
    ``coord_shift`` translates a system by ``L/2`` if any single coordinate
    falls outside the centered range, so it must be handed coordinates that
    satisfy one convention exactly.

    Parameters
    ----------
    xyz : np.ndarray, shape (N, 3)
        Compound coordinates.
    box_lengths : array-like, shape (3,)
        Box edge lengths.
    has_origin : bool, default True
        False when the box only carries lengths (e.g. a bounding box), so
        no convention applies and every axis is shifted rather than wrapped.

    Returns
    -------
    xyz : np.ndarray, shape (N, 3)
        Coordinates wrapped into the compound's own convention.
    centered : np.ndarray of bool, shape (3,)
        True on axes written about the origin, False on axes written from 0.
    origin : np.ndarray, shape (3,)
        Rigid shift into HOOMD's centered frame on axes that follow neither
        convention, zero elsewhere.
    """
    xyz = np.array(xyz, dtype=float, copy=True)
    L = np.asarray(box_lengths, dtype=float)
    outside_centered = ((xyz < -L / 2.0) | (xyz >= L / 2.0)).sum(axis=0)
    outside_corner = ((xyz < 0.0) | (xyz >= L)).sum(axis=0)
    centered = outside_centered <= outside_corner
    # Coordinates mostly outside both ranges (e.g. a molecule away from the
    # origin) follow neither convention. Wrapping them atom by atom would
    # move and split molecules, so center them rigidly instead.
    unplaced = np.minimum(outside_centered, outside_corner) > len(xyz) / 2.0
    if not has_origin:
        unplaced[:] = True
    origin = np.where(unplaced, (xyz.max(axis=0) + xyz.min(axis=0)) / 2.0, 0.0)
    centered = centered | unplaced
    mins = np.where(centered, -L / 2.0, 0.0)
    # A span wider than the box has no valid periodic image.
    span = xyz.max(axis=0) - xyz.min(axis=0)
    wrappable = (L > 0) & (span <= L) & ~unplaced
    xyz = wrap(xyz, L, mins=mins, pbc=wrappable)
    return xyz, centered, origin


def _sync_back(compound, is_path, original):
    """If the original was a Path, copy positions back."""
    if is_path:
        original.coordinates = compound.xyz


def _recover(system, original_coordinates):
    """Restore a Compound or Path's original coordinates"""
    import mbuild.path.build

    if isinstance(system, Compound):
        system.xyz = original_coordinates
    elif isinstance(system, mbuild.path.build.Path):
        system.coordinates = original_coordinates
