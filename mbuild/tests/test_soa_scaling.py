"""Tests for in-place Compound particle caching, SoA array export/import, and scaling."""

import copy
import logging

import numpy as np
import pytest

import mbuild as mb


def _reference_dfs_particles(comp, include_ports=False):
    """Independent recursive DFS reference for particle order verification."""
    if not comp.children:
        return [comp]
    out = []

    def _walk(node):
        for child in node.children:
            if child.children:
                _walk(child)
            elif include_ports or not child.port_particle:
                out.append(child)

    _walk(comp)
    return out


def _build_dendrimer(generations, branching=3):
    """Build a Cayley-tree dendrimer Compound with `generations` shells."""
    root = mb.Compound(name=f"dendrimer_G{generations}")
    core = mb.Compound(name="_G0", pos=[0.0, 0.0, 0.0], mass=50.0, element=None)
    root.add(core)
    frontier = [core]
    rng = np.random.default_rng(12345 + generations)

    for gen in range(1, generations + 1):
        shell = mb.Compound(name=f"shell_{gen}")
        next_frontier = []
        n_children = branching if gen == 1 else branching - 1
        for parent_bead in frontier:
            for _ in range(n_children):
                offset = rng.uniform(-0.5, 0.5, size=3)
                bead = mb.Compound(
                    name=f"_G{gen}",
                    pos=parent_bead.pos + offset,
                    mass=20.0 + float(gen),
                    charge=0.05 * gen if gen == generations else 0.0,
                    element=None,
                )
                shell.add(bead)
                next_frontier.append((parent_bead, bead))
        root.add(shell)
        for p_bead, c_bead in next_frontier:
            root.add_bond((p_bead, c_bead), bond_order=1.0)
        frontier = [c_bead for _, c_bead in next_frontier]
    return root


class TestParticleCacheInvalidation:
    """Verify cached leaf-particle index stays consistent across all mutations."""

    def test_add_nested_invalidates_root_cache(self):
        root = mb.Compound(name="root")
        branch = mb.Compound(name="branch")
        leaf0 = mb.Compound(name="C", pos=[0.0, 0.0, 0.0], element="C")
        branch.add(leaf0)
        root.add(branch)

        # Populate caches at both levels.
        assert root.n_particles == 1
        assert list(root.particles()) == [leaf0]
        assert root[0] is leaf0
        assert branch.n_particles == 1

        # Mutate nested branch directly; root cache must invalidate.
        leaf1 = mb.Compound(name="O", pos=[0.15, 0.0, 0.0], element="O")
        branch.add(leaf1)
        assert branch.n_particles == 2
        assert root.n_particles == 2
        assert list(root.particles()) == _reference_dfs_particles(root)
        assert root[1] is leaf1

        # Batch add to nested branch.
        extra = [
            mb.Compound(name="H", pos=[0.2 + 0.1 * i, 0.0, 0.0], element="H")
            for i in range(4)
        ]
        branch.add(extra)
        assert root.n_particles == 6
        assert list(root.particles()) == _reference_dfs_particles(root)
        assert np.allclose(root.xyz[0], [0.0, 0.0, 0.0])
        assert np.allclose(root.xyz[-1], [0.5, 0.0, 0.0])

    def test_remove_and_ghost_port_pruning_invalidate_cache(self):
        root = mb.Compound(name="root")
        sub = mb.Compound(name="sub")
        c1 = mb.Compound(name="C", pos=[0.0, 0.0, 0.0], element="C")
        c2 = mb.Compound(name="C", pos=[0.15, 0.0, 0.0], element="C")
        sub.add([c1, c2])
        sub.add_bond((c1, c2))
        port = mb.Port(anchor=c2, orientation=[1, 0, 0], separation=0.07)
        sub.add(port, label="up")
        root.add(sub)

        assert root.n_particles == 2
        assert len(list(root.particles(include_ports=True))) == 10

        # Removing c2 breaks the c1-c2 bond (adding a port on c1) and prunes
        # the ghost port anchored on c2.
        root.remove(c2)
        assert root.n_particles == 1
        assert list(root.particles()) == [c1]
        assert port not in root.all_ports()
        assert len(list(root.particles(include_ports=True))) == 9
        assert list(root.particles(include_ports=True)) == _reference_dfs_particles(
            root, include_ports=True
        )
        assert root.xyz.shape == (1, 3)

        # Removing the remaining port on c1 leaves only c1 in both caches.
        root.remove(root.all_ports())
        assert list(root.particles(include_ports=True)) == [c1]

    def test_flatten_and_condense_invalidate_cache(self):
        root = mb.Compound(name="root")
        for m in range(3):
            mol = mb.Compound(name="mol")
            a = mb.Compound(name="C", pos=[float(m), 0.0, 0.0], element="C")
            b = mb.Compound(name="O", pos=[float(m), 0.15, 0.0], element="O")
            mol.add([a, b])
            mol.add_bond((a, b), bond_order=2.0)
            root.add(mol)

        # Warm caches before flatten.
        orig_xyz = root.xyz.copy()
        assert root.n_particles == 6
        assert root.n_bonds == 3

        # Condense multi-level hierarchy before flattening.
        condensed = root.condense(inplace=False)
        assert condensed.n_particles == 6
        assert condensed.n_bonds == 3
        assert np.allclose(condensed.xyz, orig_xyz)

        flat_copy = root.flatten(inplace=False)
        assert flat_copy.n_particles == 6
        assert flat_copy.n_bonds == 3
        assert np.allclose(flat_copy.xyz, orig_xyz)

        root.flatten(inplace=True)
        assert root.n_particles == 6
        assert root.n_bonds == 3
        assert len(root.children) == 6
        assert list(root.particles()) == _reference_dfs_particles(root)
        assert np.allclose(root.xyz, orig_xyz)

    def test_clone_and_xyz_mutation_independence(self):
        mol = mb.load("CCC", smiles=True)
        # Warm cache on source before cloning.
        src_xyz = mol.xyz.copy()
        assert mol.n_particles == 11

        cloned = mb.clone(mol)
        assert cloned.n_particles == 11
        assert cloned.n_bonds == mol.n_bonds
        assert np.allclose(cloned.xyz, src_xyz)

        # Mutate clone coordinates via xyz setter; source must be unchanged.
        shifted = src_xyz + np.array([1.0, 2.0, 3.0])
        cloned.xyz = shifted
        assert np.allclose(cloned.xyz, shifted)
        assert np.allclose(mol.xyz, src_xyz)

        # Mutating caller's array after xyz setter must not corrupt clone.
        shifted[0, 0] = -999.0
        assert not np.isclose(cloned.xyz[0, 0], -999.0)

        # Structural mutation on clone must not affect source cache.
        cloned.remove(cloned[0])
        assert cloned.n_particles == 10
        assert mol.n_particles == 11

    def test_lazy_bond_graph_semantics_and_deepcopy(self):
        p = mb.Compound(name="C", pos=[0.0, 0.0, 0.0], element="C")
        # Before accessing p.bond_graph, lazy sentinel is active.
        assert p._bond_graph is False
        assert p.n_direct_bonds == 0

        # Deepcopy preserves lazy sentinel cleanly.
        p_copy = copy.deepcopy(p)
        assert p_copy._bond_graph is False
        assert p_copy.bond_graph.number_of_nodes() == 1
        assert p.bond_graph.number_of_nodes() == 1

    def test_incremental_box_size_check_on_repeated_adds(self, caplog):
        comp = mb.Compound(name="boxed")
        comp.box = mb.Box([5.0, 5.0, 5.0])

        with caplog.at_level(logging.WARNING, logger="mbuild.compound"):
            for i in range(50):
                p = mb.Compound(name="A", pos=[0.05 * i, 0.0, 0.0])
                comp.add(p)
        assert "exceed the dimensions" not in caplog.text

        with caplog.at_level(logging.WARNING, logger="mbuild.compound"):
            far = mb.Compound(name="A", pos=[10.0, 0.0, 0.0])
            comp.add(far)
        assert "exceed the dimensions" in caplog.text


class TestSoAArrayExportAndImport:
    """Verify Compound.to_arrays() and Compound.from_arrays() on arbitrary topologies."""

    def test_linear_random_copolymer_custom_cg_masses(self):
        rng = np.random.default_rng(7)
        seq = list("ABCAABCBACBA")
        mass_map = {"A": 45.0, "B": 72.5, "C": 104.1}
        charge_map = {"A": 0.0, "B": 0.5, "C": -0.5}

        comp = mb.Compound(name="random_copolymer")
        prev = None
        for idx, mon in enumerate(seq):
            bead = mb.Compound(
                name=f"_{mon}",
                pos=[float(idx) * 0.4, rng.uniform(-0.1, 0.1), 0.0],
                mass=mass_map[mon],
                charge=charge_map[mon],
                element=None,
            )
            comp.add(bead)
            if prev is not None:
                comp.add_bond((prev, bead), bond_order=1.0)
            prev = bead

        arrays = comp.to_arrays()
        assert arrays["positions"].shape == (len(seq), 3)
        assert arrays["bonds"].shape == (len(seq) - 1, 2)
        assert np.all(arrays["elements"] == 0)
        expected_masses = np.array([mass_map[m] for m in seq], dtype=np.float32)
        expected_charges = np.array([charge_map[m] for m in seq], dtype=np.float32)
        assert np.allclose(arrays["masses"], expected_masses)
        assert np.allclose(arrays["charges"], expected_charges)
        assert np.allclose(arrays["bond_orders"], 1.0)

        rebuilt = mb.Compound.from_arrays(arrays, name="rebuilt_copolymer")
        assert rebuilt.n_particles == comp.n_particles
        assert rebuilt.n_bonds == comp.n_bonds
        assert np.allclose(rebuilt.xyz, comp.xyz)
        assert np.isclose(rebuilt.mass, comp.mass)
        rebuilt_arrays = rebuilt.to_arrays()
        assert np.allclose(rebuilt_arrays["masses"], arrays["masses"])
        assert np.allclose(rebuilt_arrays["charges"], arrays["charges"])
        assert rebuilt_arrays["bonds"].shape == arrays["bonds"].shape

    def test_branched_comb_polymer(self):
        comp = mb.Compound(name="comb")
        backbone = []
        for i in range(6):
            bb = mb.Compound(name="_BB", pos=[float(i), 0.0, 0.0], mass=30.0)
            comp.add(bb)
            if backbone:
                comp.add_bond((backbone[-1], bb), bond_order=1.0)
            backbone.append(bb)
            # Attach a 3-bead side chain at every even backbone node.
            if i % 2 == 0:
                prev = bb
                for j in range(1, 4):
                    sc = mb.Compound(
                        name="_SC", pos=[float(i), float(j), 0.0], mass=15.0
                    )
                    comp.add(sc)
                    comp.add_bond((prev, sc), bond_order=1.0)
                    prev = sc

        arrays = comp.to_arrays()
        # 6 backbone + 3 grafts * 3 beads = 15 beads, 14 bonds.
        assert arrays["positions"].shape == (15, 3)
        assert arrays["bonds"].shape == (14, 2)
        degrees = np.bincount(arrays["bonds"].ravel(), minlength=15)
        assert np.count_nonzero(degrees == 3) == 2  # internal branch points (i=2, 4)
        assert degrees[0] == 2  # end branch point (i=0)

        rebuilt = mb.Compound.from_arrays(arrays, name="comb_rebuilt")
        assert rebuilt.n_particles == 15
        assert rebuilt.n_bonds == 14
        assert np.allclose(rebuilt.xyz, comp.xyz)

    @pytest.mark.parametrize("generations,expected_nodes", [(3, 22), (6, 190)])
    def test_dendrimer_g3_and_g6(self, generations, expected_nodes):
        dend = _build_dendrimer(generations=generations, branching=3)
        assert dend.n_particles == expected_nodes
        assert dend.n_bonds == expected_nodes - 1

        arrays = dend.to_arrays()
        assert arrays["positions"].shape == (expected_nodes, 3)
        assert arrays["bonds"].shape == (expected_nodes - 1, 2)
        assert np.all(np.isfinite(arrays["masses"]))
        assert arrays["names"][0] == "_G0"
        assert len(arrays["names"]) == generations + 1

        rebuilt = mb.Compound.from_arrays(arrays, name=f"dend_G{generations}")
        assert rebuilt.n_particles == expected_nodes
        assert rebuilt.n_bonds == expected_nodes - 1
        assert np.allclose(rebuilt.xyz, dend.xyz)

    def test_cyclic_ring_and_all_atom_bond_orders_formal_charges(self):
        # Zwitterionic-like fragment with double/triple bonds and formal charges.
        comp = mb.Compound(name="zwitterion_ring")
        n_plus = mb.Compound(
            name="N", pos=[0.0, 0.0, 0.0], element="N", formal_charge=1
        )
        c1 = mb.Compound(name="C", pos=[0.14, 0.0, 0.0], element="C", formal_charge=0)
        c2 = mb.Compound(
            name="C", pos=[0.21, 0.12, 0.0], element="C", formal_charge=0
        )
        o_minus = mb.Compound(
            name="O", pos=[0.07, 0.12, 0.0], element="O", formal_charge=-1
        )
        comp.add([n_plus, c1, c2, o_minus])
        comp.add_bond((n_plus, c1), bond_order=1.0)
        comp.add_bond((c1, c2), bond_order=2.0)
        comp.add_bond((c2, o_minus), bond_order=1.5)
        comp.add_bond((o_minus, n_plus), bond_order=1.0)
        comp.box = mb.Box([3.0, 3.0, 3.0])

        arrays = comp.to_arrays()
        assert arrays["elements"].tolist() == [7, 6, 6, 8]
        assert arrays["formal_charges"].dtype == np.int8
        assert arrays["formal_charges"].tolist() == [1, 0, 0, -1]
        assert sorted(arrays["bond_orders"].tolist()) == [1.0, 1.0, 1.5, 2.0]
        assert arrays["bonds"].shape == (4, 2)
        assert arrays["box"] is comp.box

        rebuilt = mb.Compound.from_arrays(arrays, name="rebuilt_ring")
        assert rebuilt.n_particles == 4
        assert rebuilt.n_bonds == 4
        assert rebuilt.formal_charge == 0
        assert rebuilt[0].formal_charge == 1
        assert rebuilt[3].formal_charge == -1
        rebuilt_arrays = rebuilt.to_arrays()
        assert rebuilt_arrays["formal_charges"].tolist() == [1, 0, 0, -1]
        assert sorted(rebuilt_arrays["bond_orders"].tolist()) == [1.0, 1.0, 1.5, 2.0]

    def test_subcompound_to_arrays_excludes_external_bonds(self):
        root = mb.Compound(name="pair")
        m1 = mb.Compound(name="m1")
        m2 = mb.Compound(name="m2")
        a1 = mb.Compound(name="C", pos=[0.0, 0.0, 0.0], element="C")
        a2 = mb.Compound(name="C", pos=[0.15, 0.0, 0.0], element="C")
        b1 = mb.Compound(name="O", pos=[0.30, 0.0, 0.0], element="O")
        m1.add([a1, a2])
        m2.add(b1)
        root.add([m1, m2])
        root.add_bond((a1, a2), bond_order=1.0)
        root.add_bond((a2, b1), bond_order=1.0)  # external bond between m1 and m2

        sub_arrays = m1.to_arrays()
        assert sub_arrays["positions"].shape == (2, 3)
        assert sub_arrays["bonds"].shape == (1, 2)
        assert root.to_arrays()["bonds"].shape == (2, 2)

    def test_to_arrays_include_ports(self):
        comp = mb.Compound(name="with_port")
        c = mb.Compound(name="C", pos=[0.0, 0.0, 0.0], element="C")
        comp.add(c)
        comp.add(mb.Port(anchor=c, orientation=[0, 1, 0], separation=0.07), "up")

        arr_no_ports = comp.to_arrays(include_ports=False)
        arr_with_ports = comp.to_arrays(include_ports=True)
        assert arr_no_ports["positions"].shape == (1, 3)
        assert arr_with_ports["positions"].shape == (9, 3)


class TestLargeSystemScaling:
    """Limit test verifying fast O(N) scaling on a 50,000-particle Compound."""

    def test_50k_particle_compound_operations(self):
        n = 50_000
        rng = np.random.default_rng(42)
        positions = rng.uniform(0.0, 50.0, size=(n, 3))
        name_ids = np.arange(n, dtype=np.int32) % 3
        elements = np.where(name_ids == 0, 6, np.where(name_ids == 1, 1, 8)).astype(
            np.uint8
        )
        bonds = np.column_stack(
            [np.arange(n - 1, dtype=np.int32), np.arange(1, n, dtype=np.int32)]
        )
        bond_orders = np.ones(n - 1, dtype=np.float32)

        arrays = {
            "positions": positions,
            "names": ["C", "H", "O"],
            "name_ids": name_ids,
            "elements": elements,
            "bonds": bonds,
            "bond_orders": bond_orders,
            "box": mb.Box([50.0, 50.0, 50.0]),
        }

        comp = mb.Compound.from_arrays(arrays, name="chain_50k", assign_labels=False)
        assert comp.n_particles == n
        assert comp.n_bonds == n - 1
        assert comp[0].name == "C"
        assert comp[n - 1].name == "H"

        # Vectorized xyz read and write.
        xyz = comp.xyz
        assert xyz.shape == (n, 3)
        assert np.allclose(xyz, positions)

        shifted = positions + 1.0
        comp.xyz = shifted
        assert np.allclose(comp.xyz, shifted)

        # Round-trip export.
        exported = comp.to_arrays()
        assert exported["positions"].shape == (n, 3)
        assert exported["bonds"].shape == (n - 1, 2)
        assert np.allclose(exported["positions"], shifted)

        # Clone.
        cloned = mb.clone(comp)
        assert cloned.n_particles == n
        assert cloned.n_bonds == n - 1
        assert np.allclose(cloned.xyz, shifted)
