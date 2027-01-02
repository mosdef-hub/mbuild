"""Modular and composable rules for termination an mbuild.path.hard_sphere_random_walk."""

import time

import numpy as np

from mbuild.path.path_utils import target_sq_distances
from mbuild.utils.periodic import minimum_image


class Termination:
    """A modular and composable container for individual Terminator instances.
    This class should be passed to mbuild.path.hard_sphere_random_walk to provide
    instructions on when to end a random walk.

    Parameters
    ----------
    terminators : list, required
        A list-like object of mbuild.path.Terminator subclasses.
        Each are checked after each step of a random walk.

    Methods
    -------
    is_met(): Called internally in hard_sphere_random_walk.
        Returns `True` in two cases:

        1) Every `Terminator` instance with `is_target=True` is met.
        2) Any `Terminator` instance with `is_target=False` is met.

    summarize(): Prints a summary of all `Terminator` instances and their status

    """

    def __init__(self, terminators):
        if isinstance(terminators, Terminator):
            self.terminators = [terminators]
        else:
            self.terminators = list(terminators)
        # These must all be True to trigger termination
        self.is_target = [i for i in self.terminators if i.is_target]
        if not self.is_target:
            raise ValueError(
                "Termination requires at least one target terminator (is_target=True)."
            )
        # Don't need to be True, but are used as safe-guards (WallTime, NumAttempts)
        self.not_is_target = [i for i in self.terminators if not i.is_target]
        self.triggered = []
        self.success = False

    def _attach_path(self, path, state):
        """This is automatically called within hard_sphere_random_walk."""
        for i in self.terminators:
            i._attach_path(path, state)
            i._is_met = False
        self.success = False  # reset success params

    def _clean(self):
        """This is automatically called within hard_sphere_random_walk."""
        for i in self.terminators:
            i.path = None
            i.state = None

    def is_met(self, coordinates, names):
        """Check whether the walk should stop.

        This is called automatically after each step of
        ``hard_sphere_random_walk``. Returns True if every target terminator is met, or if any safeguard
        terminator is met. ``self.success`` is set to True only in the first
        case.

        Parameters
        ----------
        coordinates : np.ndarray (N,3)
            Coordinates of every accepted site in the path, including sites
            from earlier walks.
        names : np.ndarray (N,)
            Names of the sites in ``coordinates``.

        Returns
        -------
        bool
            True if the walk should stop.
        """
        # Evaluate every target terminator so _is_met stays current for summarize()
        target_results = [i.is_met(coordinates, names) for i in self.is_target]
        if target_results and all(target_results):
            self.success = True
            return True
        safeguard_results = [i.is_met(coordinates, names) for i in self.not_is_target]
        return any(safeguard_results)

    def summarize(self):
        """Print a quick summary of termination status."""
        lines = []
        status = "SUCCESS" if self.success else "ABORTED"
        lines.append(f"Termination status: {status}")
        lines.append("")

        for term in self.terminators:
            name = term.__class__.__name__
            role = "required" if term.is_target else "safeguard"
            flag = "✓" if term._is_met else "✗"
            lines.append(f"[{flag}] {name} ({role})")
        return "\n".join(lines)


class Terminator:
    """Defines a single condition that can trigger a termination of a hard_sphere_random_walk.

    Parameters
    ----------
    is_target : bool, required
        If `True`, this terminator represents a target condition that the walk
        is attempting to reach. Triggering a target condition indicates
        successful completion of the walk. If `False`, the terminator represents
        a safeguard that limits execution (e.g., maximum attempts or wall time);
        triggering a safeguard causes the walk to stop without being considered
        successful.

    Notes
    -----
    Multiple instances of `Terminator` can be passed to `Termination`. Target
    terminators define completion goals (e.g., placing a fixed number of sites),
    while non-target terminators act as safety limits when convergence is
    unlikely (e.g., maximum attempts or total wall time).

    """

    def __init__(self, is_target):
        self.is_target = is_target
        self._is_met = False
        self.path = None
        self.state = None

    def _attach_path(self, path, state):
        """Attach both the path and state objects for access in is_met()."""
        self.path = path
        self.state = state

    def is_met(self, coordinates, names):
        """Check whether this condition has been reached.

        This is called automatically by ``Termination.is_met`` after each
        step of ``hard_sphere_random_walk``, so there is usually no need to
        call it directly. Subclasses must implement it and should update
        ``self._is_met`` on every call, since ``Termination.summarize`` reports it.

        Parameters
        ----------
        coordinates : np.ndarray (N,3)
            Coordinates of every accepted site in the path, including sites
            from earlier walks.
        names : np.ndarray (N,)
            Names of the sites in ``coordinates``.

        Returns
        -------
        bool
            True if the condition has been reached.
        """
        raise NotImplementedError

    def _walk_coordinates(self, coordinates):
        """Return the sites placed by the current walk, unwrapped across periodic axes.

        ``coordinates`` holds every site of the path, including sites from earlier
        walks. Consecutive sites are assumed bonded, so each bond is taken at its
        minimum image.
        """
        if self.state is None:
            return coordinates
        walk = coordinates[self.state.init_count :]
        pbc = self.state.pbc
        if len(walk) < 2 or not np.any(pbc):
            return walk
        bonds = minimum_image(
            np.diff(walk.astype(np.float64), axis=0), self.state.box_lengths, pbc
        )
        return np.concatenate((walk[:1], walk[0] + np.cumsum(bonds, axis=0)))


class NumSites(Terminator):
    """A terminator that triggers after a certain number of successful steps.

    Parameters
    ----------
    num_sites : int, required
        The number of successful sites before triggering.
    is_target : bool, default True
        If `True`, this terminator represents a target condition that the walk
        is attempting to reach. Triggering a target condition indicates
        successful completion of the walk. If `False`, the terminator represents
        a safeguard that limits execution (e.g., maximum attempts or wall time);
        triggering a safeguard causes the walk to stop without being considered
        successful.

    """

    def __init__(self, num_sites, is_target=True):
        self.num_sites = num_sites
        super().__init__(is_target)

    def is_met(self, coordinates, names):
        if self.state is None:
            is_met = len(coordinates) == self.num_sites
        else:
            is_met = self.state.count - self.state.init_count >= self.num_sites
        self._is_met = bool(is_met)
        return self._is_met


class NumAttempts(Terminator):
    """A terminator that triggers after a certain number of total attempts.

    Parameters
    ----------
    max_attempts : int, required
        The number of attempts (successful or not) before triggering.
    is_target : bool, default False
        If `True`, this terminator represents a target condition that the walk
        is attempting to reach. Triggering a target condition indicates
        successful completion of the walk. If `False`, the terminator represents
        a safeguard that limits execution (e.g., maximum attempts or wall time);
        triggering a safeguard causes the walk to stop without being considered
        successful.

    """

    def __init__(self, max_attempts, is_target=False):
        self.max_attempts = int(max_attempts)
        super().__init__(is_target)

    def is_met(self, coordinates, names):
        if self.state is None:
            self._is_met = False
            return False
        self._is_met = bool(self.state.attempts >= self.max_attempts)
        return self._is_met


class WallTime(Terminator):
    """A terminator that triggers after a certain total time (seconds) has elapsed.

    Parameters
    ----------
    max_time : int, required
        The total amount of time (seconds) allowed to elapse before triggering.
    is_target : bool, default False
        If `True`, this terminator represents a target condition that the walk
        is attempting to reach. Triggering a target condition indicates
        successful completion of the walk. If `False`, the terminator represents
        a safeguard that limits execution (e.g., maximum attempts or wall time);
        triggering a safeguard causes the walk to stop without being considered
        successful.

    """

    def __init__(self, max_time, is_target=False):
        self.max_time = max_time
        super().__init__(is_target)

    def is_met(self, coordinates, names):
        if self.state is None or self.state.start_time is None:
            self._is_met = False
            return False
        current_time = time.time()
        total_time = current_time - self.state.start_time
        self._is_met = bool(total_time >= self.max_time)
        return self._is_met


class WithinCoordinate(Terminator):
    """A terminator that triggers after a successful step is within a cutoff distance to a target coordinate.

    Parameters
    ----------
    target_coordinate : array-like (n,3), required
        The target coordinate in units of nm.
    distance : float, required
        A cutoff distance (nm) from the target coordinate.
    tolerance : float, default 1e-3
        Additional tolerance for the distance check.
    is_target : bool, default True
        If `True`, this terminator represents a target condition that the walk
        is attempting to reach. Triggering a target condition indicates
        successful completion of the walk. If `False`, the terminator represents
        a safeguard that limits execution (e.g., maximum attempts or wall time);
        triggering a safeguard causes the walk to stop without being considered
        successful.

    """

    def __init__(self, target_coordinate, distance, tolerance=1e-3, is_target=True):
        self.distance = float(distance)
        self.target_coordinate = np.asarray(target_coordinate)
        self.tolerance = tolerance
        super().__init__(is_target)

    def is_met(self, coordinates, names):
        last_site = coordinates[-1]
        if self.state is None:
            current_distance = np.linalg.norm(self.target_coordinate - last_site)
        else:
            sq_distance = target_sq_distances(
                self.target_coordinate,
                last_site.reshape(1, 3),
                self.state.pbc,
                self.state.box_lengths,
            )
            current_distance = np.sqrt(sq_distance[0])
        self._is_met = bool(current_distance <= self.distance + self.tolerance)
        return self._is_met


class RadiusOfGyration(Terminator):
    """A terminator that triggers after reaching a maximum target square radius of gyration.

    Parameters
    ----------
    radius_of_gyration : float, required
        The target square radius of gyration (Rg^2) in units of nm^2.
    tolerance : float, default 0.01
        The allowable tolerance relative to the target. In units of nm^2.
    is_target : bool, default True
        If `True`, this terminator represents a target condition that the walk
        is attempting to reach. Triggering a target condition indicates
        successful completion of the walk. If `False`, the terminator represents
        a safeguard that limits execution (e.g., maximum attempts or wall time);
        triggering a safeguard causes the walk to stop without being considered
        successful.

    Notes
    -----
    This termination event will trigger once the walk's Rg^2 is >= Rg^2 target.
    It is possible that the final squared radius of gyration is larger than the
    target. Only sites placed by the current walk are included, unwrapped across
    periodic boundaries.

    """

    def __init__(self, radius_of_gyration, tolerance=0.01, is_target=True):
        self.rg = float(radius_of_gyration)
        self.tolerance = tolerance
        super().__init__(is_target)

    def is_met(self, coordinates, names):
        walk = self._walk_coordinates(coordinates)
        if len(walk) < 2:
            self._is_met = False
            return False
        center = walk.mean(axis=0)
        diffs = walk - center
        rg2 = np.mean(np.sum(diffs * diffs, axis=1))
        self._is_met = bool(rg2 >= self.rg - self.tolerance)
        return self._is_met


class ContourLength(Terminator):
    """A terminator that triggers once the walk's contour length reaches a target.

    Parameters
    ----------
    length : float, required
        The target contour length in units of nm.
    tolerance : float, default 0.01
        Triggers once the contour length is at least ``length - tolerance``.
        In units of nm.
    is_target : bool, default True
        If `True`, this terminator represents a target condition that the walk
        is attempting to reach. Triggering a target condition indicates
        successful completion of the walk. If `False`, the terminator represents
        a safeguard that limits execution (e.g., maximum attempts or wall time);
        triggering a safeguard causes the walk to stop without being considered
        successful.

    """

    def __init__(self, length, tolerance=0.01, is_target=True):
        self.length = float(length)
        self.tolerance = tolerance
        super().__init__(is_target)

    def is_met(self, coordinates, names):
        if self.state is None:
            self._is_met = False
            return False
        n_bonds = self.state.count - self.state.init_count - 1
        if self.state.attaches_to_path and self.state.attach_index >= 0:
            n_bonds += 1  # bond from the attach site to the walk's first site
        self._is_met = bool(
            n_bonds * self.state.bond_length >= self.length - self.tolerance
        )
        return self._is_met


class EndToEndDistance(Terminator):
    """A terminator that triggers after reaching a target end-to-end distance (Re).

    Parameters
    ----------
    distance : float, required
        The target end-to-end distance in units of nm.
    tolerance : float, default 0.01
        The allowable tolerance relative to the target. In units of nm.
    is_target : bool, default True
        If `True`, this terminator represents a target condition that the walk
        is attempting to reach. Triggering a target condition indicates
        successful completion of the walk. If `False`, the terminator represents
        a safeguard that limits execution (e.g., maximum attempts or wall time);
        triggering a safeguard causes the walk to stop without being considered
        successful.

    Notes
    -----
    This termination event will trigger once the walk's Re is >= target Re.
    It is possible that the final end-to-end distance is larger than the
    target. Re is measured between the first and last sites of the current walk,
    unwrapped across periodic boundaries.

    """

    def __init__(self, distance, tolerance=0.01, is_target=True):
        self.distance = float(distance)
        self.tolerance = tolerance
        super().__init__(is_target)

    def is_met(self, coordinates, names):
        walk = self._walk_coordinates(coordinates)
        if len(walk) < 2:
            self._is_met = False
            return False
        self._is_met = bool(
            np.linalg.norm(walk[-1] - walk[0]) >= self.distance - self.tolerance
        )
        return self._is_met
