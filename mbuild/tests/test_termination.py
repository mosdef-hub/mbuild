import time

import numpy as np
import pytest

from mbuild.path.bias import (
    TargetCoordinate,
)
from mbuild.path.build import Path, hard_sphere_random_walk
from mbuild.path.constraints import (
    CuboidConstraint,
)
from mbuild.path.termination import (
    ContourLength,
    EndToEndDistance,
    NumAttempts,
    NumSites,
    RadiusOfGyration,
    Termination,
    Terminator,
    WallTime,
    WithinCoordinate,
)
from mbuild.tests.base_test import BaseTest, radius_of_gyration


class TestTermination(BaseTest):
    def test_no_termination(self):
        with pytest.raises(ValueError):
            hard_sphere_random_walk(
                termination=None,
                bond_length=0.25,
                radius=0.22,
                seed=14,
                chunk_size=50,
            )

    def test_terminator_base_class(self):
        with pytest.raises(NotImplementedError):
            termination = Termination(Terminator(is_target=True))
            termination.is_met(coordinates=None, names=None)

    def test_single_terminator(self):
        num_sites = NumSites(5000)
        termination = Termination(num_sites)
        assert isinstance(termination.terminators, list)
        assert termination.terminators[0] is num_sites

    def test_contour_length_termination(self):
        rw = hard_sphere_random_walk(
            radius=0.20,
            bond_length=0.22,
            termination=Termination([ContourLength(22), NumAttempts(1e4)]),
            initial_point=(0, 0, 0),
        )
        # 100 bonds of 0.22 nm
        assert len(rw.coordinates) == 101

    def test_contour_length_between_steps(self):
        """A target that falls between two steps still terminates the walk."""
        rw = hard_sphere_random_walk(
            radius=0.1,
            bond_length=0.15,
            termination=Termination([ContourLength(1.0), NumAttempts(1e4)]),
            seed=1,
        )
        # 7 bonds of 0.15 nm is the first contour length past 0.99 nm
        assert len(rw.coordinates) == 8

    def test_appended_walk_measures_only_itself(self):
        """Re and Rg terminators ignore sites from earlier walks on the path."""
        first = hard_sphere_random_walk(
            radius=0.22,
            bond_length=0.25,
            termination=30,
            initial_point=(0, 0, 0),
            seed=3,
        )
        n_first = len(first)
        path = hard_sphere_random_walk(
            path=first,
            radius=0.22,
            bond_length=0.25,
            termination=Termination([EndToEndDistance(1.5), NumAttempts(1e5)]),
            seed=4,
        )
        walk = path.coordinates[n_first:]
        dist = np.linalg.norm(walk[-1] - walk[0])
        assert 1.5 - 0.01 <= dist < 1.5 + 0.25

        path = hard_sphere_random_walk(
            path=path,
            radius=0.22,
            bond_length=0.25,
            termination=Termination([RadiusOfGyration(0.5), NumAttempts(1e5)]),
            seed=5,
        )
        walk = path.coordinates[n_first + len(walk) :]
        assert radius_of_gyration(walk) >= 0.5 - 0.01

    def test_end_to_end_distance_periodic(self):
        """Re is measured on unwrapped coordinates in a periodic box."""
        box = CuboidConstraint(2, 2, 2, pbc=(True, True, True))
        rw = hard_sphere_random_walk(
            radius=0.22,
            bond_length=0.25,
            volume_constraint=box,
            termination=Termination([EndToEndDistance(3.0), NumAttempts(1e5)]),
            seed=2,
        )
        bonds = np.diff(rw.coordinates.astype(float), axis=0)
        bonds -= np.round(bonds / 2.0) * 2.0
        dist = np.linalg.norm(bonds.sum(axis=0))
        # 3 nm is longer than any wrapped separation in a 2 nm box
        assert 3.0 - 0.01 <= dist < 3.0 + 0.25

    def test_wall_time_termination(self):
        cube = CuboidConstraint(Lx=1, Ly=1, Lz=1)
        start = time.time()
        rw = hard_sphere_random_walk(
            radius=0.20,
            bond_length=0.22,
            volume_constraint=cube,
            termination=Termination([NumSites(5000), WallTime(5)]),
            initial_point=(0, 0, 0),
            seed=14,
        )
        # Allow some buffer
        assert time.time() - start <= 6
        assert len(rw.coordinates) == 0

    def test_num_attempts_termination(self):
        rw_path = hard_sphere_random_walk(
            termination=Termination([NumSites(500), NumAttempts(100)]),
            bond_length=0.25,
            radius=0.22,
            seed=14,
        )
        assert len(rw_path.coordinates) == 0

    @pytest.mark.parametrize("bias", [None, TargetCoordinate((5, 5, 5), weight=0.5)])
    @pytest.mark.parametrize("n_existing", [0, 5])
    @pytest.mark.parametrize(
        "safeguard",
        [
            WallTime(0),  # met at the first site
            NumAttempts(0),
            NumSites(2, is_target=False),  # met at the second site
            NumAttempts(20),  # met in the main loop, after adding coordinate chunks
        ],
        ids=["wall-time", "attempts", "second-site", "main-loop"],
    )
    def test_safeguard_stops_walk(self, safeguard, n_existing, bias):
        """A safeguard ends the walk and restores the path, whichever step it is met on."""
        path = Path()
        if n_existing:
            hard_sphere_random_walk(
                path, termination=n_existing, bond_length=0.25, radius=0.1
            )
        coordinates = path.coordinates.reshape(-1, 3).copy()
        edges = set(path.bond_graph.edges)
        termination = Termination([NumSites(30), safeguard])
        hard_sphere_random_walk(
            path,
            termination=termination,
            bond_length=0.25,
            radius=0.1,
            bias=bias,
            chunk_size=4,
        )
        assert not termination.success
        assert safeguard._is_met
        assert np.array_equal(path.coordinates.reshape(-1, 3), coordinates)
        assert len(path.beads) == len(path.bond_graph) == n_existing
        assert set(path.bond_graph.edges) == edges
        # Nothing from the walk stays attached
        assert all(i.state is None for i in termination.terminators)
        assert bias is None or bias.state is None

    @pytest.mark.parametrize("num_sites", [1, 2, 3])
    def test_target_met_on_first_steps(self, num_sites):
        termination = Termination([NumSites(num_sites), NumAttempts(100)])
        path = hard_sphere_random_walk(
            termination=termination, bond_length=0.25, radius=0.1
        )
        assert termination.success
        assert len(path) == len(path.beads) == num_sites
        assert path.bond_graph.number_of_edges() == num_sites - 1

    def test_rg_termination(self):
        num_sites = NumSites(20)
        rg = RadiusOfGyration(2)
        max_attempts = NumAttempts(5e4)
        termination = Termination([num_sites, rg, max_attempts])
        rw = hard_sphere_random_walk(
            termination=termination,
            initial_point=(0, 0, 0),
            bond_length=0.24,
            radius=0.22,
            seed=10,
        )
        assert len(rw.coordinates) >= 20
        assert np.allclose(radius_of_gyration(rw.coordinates), 2, atol=1e-1)

    def test_re_termination(self):
        num_sites = NumSites(20)
        re = EndToEndDistance(2, tolerance=0.1)
        max_attempts = NumAttempts(2e4)
        termination = Termination([num_sites, re, max_attempts])
        rw = hard_sphere_random_walk(
            termination=termination,
            bond_length=0.25,
            radius=0.22,
            seed=11,
        )
        dist = np.linalg.norm(rw.coordinates[-1] - rw.coordinates[0])
        assert np.allclose(dist, 2, atol=0.1)
        assert len(rw.coordinates) >= 20

    def test_within_coord_termination(self):
        bias = TargetCoordinate(target_coordinate=(2, 2, 2), weight=0.8)
        termination = Termination(
            [
                WithinCoordinate(target_coordinate=(2, 2, 2), distance=0.22),
                NumAttempts(1e3),
            ]
        )
        rw = hard_sphere_random_walk(
            termination=termination,
            bias=bias,
            initial_point=(0, 0, 0),
            bond_length=0.25,
            radius=0.22,
            trial_batch_size=100,
            seed=14,
        )
        dist = np.linalg.norm(rw.coordinates[-1] - np.array([2, 2, 2]))
        assert dist <= 0.22

        termination = Termination(
            [
                WithinCoordinate(
                    target_coordinate=(3, 3, 3), distance=0.0, tolerance=1e-1
                ),
                NumAttempts(100),
            ]
        )
        bias = TargetCoordinate(target_coordinate=(3, 3, 3), weight=1.0)
        rw = hard_sphere_random_walk(
            termination=termination,
            bias=bias,
            initial_point=(0, 0, 0),
            bond_length=0.25,
            radius=0.22,
            trial_batch_size=200,
            seed=14,
        )
        dist = np.linalg.norm(rw.coordinates[-1] - np.array([3, 3, 3]))
        assert np.allclose(dist, 0, atol=1e-1)

    def test_walk_termination_cuts_off_path(self):
        aPath = Path()
        num_sites = NumSites(10)
        attempts = NumAttempts(10)
        conditions = Termination((num_sites, attempts))
        volume = CuboidConstraint(3, 3, 3)
        for _ in range(10):
            starting_length = len(aPath)
            hard_sphere_random_walk(
                path=aPath,
                radius=0.1,
                bond_length=0.2,
                termination=conditions,
                volume_constraint=volume,
                rw_angles=(3.14, 3.14),  # straight line paths
                seed=42,
            )
            current_length = len(aPath)
            assert current_length % 10 == 0, current_length
            if current_length > starting_length:
                assert conditions.success, current_length
                assert conditions.terminators[0]._is_met  # reached number of sites
                assert not conditions.terminators[1]._is_met
            else:
                assert not conditions.terminators[0]._is_met
                assert conditions.terminators[1]._is_met  # reached number of attempts
                assert not conditions.success, current_length

    @pytest.mark.parametrize(
        "terminators",
        [
            [],
            NumAttempts(100),
            [NumAttempts(100), WallTime(5)],
        ],
        ids=["empty", "single-safeguard", "multiple-safeguards"],
    )
    def test_termination_requires_target(self, terminators):
        with pytest.raises(ValueError, match="target terminator"):
            Termination(terminators)

    def test_non_monotonic_terminators_reset_is_met(self):
        """Non-monotonic terminators clear _is_met when a later step leaves the target."""
        within = WithinCoordinate(target_coordinate=(0.0, 0.0, 0.0), distance=0.5)
        assert within.is_met(np.array([[0.0, 0.0, 0.0]]), None)
        assert within._is_met
        assert not within.is_met(np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]]), None)
        assert not within._is_met

        re = EndToEndDistance(distance=1.5)
        extended = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]])
        bent_back = np.vstack([extended, [[0.5, 0.0, 0.0]]])
        assert re.is_met(extended, None)
        assert re._is_met
        assert not re.is_met(bent_back, None)
        assert not re._is_met

        rg = RadiusOfGyration(radius_of_gyration=0.8)
        wide = np.array([[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
        collapsed = np.vstack([wide, np.zeros((6, 3))])
        assert rg.is_met(wide, None)
        assert rg._is_met
        assert not rg.is_met(collapsed, None)
        assert not rg._is_met

    def test_termination_updates_all_targets_for_summarize(self):
        """Later target terminators are still evaluated when an earlier target is unmet."""
        sites = NumSites(10)
        within = WithinCoordinate(target_coordinate=(0.0, 0.0, 0.0), distance=0.5)
        termination = Termination([sites, within])

        near = np.array([[1.0, 0.0, 0.0], [0.1, 0.0, 0.0]])
        assert not termination.is_met(near, None)
        assert not sites._is_met
        assert within._is_met
        assert "[✓] WithinCoordinate (required)" in termination.summarize()

        far = np.vstack([near, [[3.0, 0.0, 0.0]]])
        assert not termination.is_met(far, None)
        assert not sites._is_met
        assert not within._is_met
        assert "[✗] WithinCoordinate (required)" in termination.summarize()
