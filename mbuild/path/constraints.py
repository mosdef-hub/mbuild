import numpy as np
from numba import njit
from scipy.spatial import cKDTree

from mbuild.utils.periodic import wrap


class Constraint:
    """
    Defines a volume that acts as a constraint in mbuild.path.HardSphereRandomWalk.
    This is the base class from which all constraints inherit from.

    Notes
    -----
    Design and implement your own volume constraint by inheriting from this class
    and implementing the constraint check in an `is_inside` method.

    `is_inside` is expected to return a mask of booleans.

    The existing contraints of CuboidConstraint, SphereConstraint, and CylinderConstraint
    call numba methods from their respectice `is_inside` method, but that is not a required
    implementation to design your own constraint.
    """

    def __init__(self):
        pass

    def is_inside(self, points, buffer):
        """Check which points are inside the volume.

        Subclasses must implement this.

        Parameters
        ----------
        points : np.ndarray (N, 3)
            The points to check.
        buffer : float
            Distance (nm) points must stay from the boundary. The random walk
            passes the site radius so whole sites fit inside the volume.

        Returns
        -------
        np.ndarray of bool, shape (N,)
            True for each point inside the volume.
        """
        raise NotImplementedError("Must be implemented in subclasses")

    def sample_candidates(self, points, n_candidates, buffer, k=10, rng=None):
        """Generate candidate points uniformly distributed inside the volume,
        optionally ranked by lowest local density around existing points.

        Parameters
        ----------
        points : ndarray, shape (N, 3) or None
            Existing points inside the volume. If provided, the candidate
            points will be sorted so that points in regions of lowest local
            density appear first. Non-finite points are ignored.
            If None or empty, candidates are returned in random order.
        n_candidates : int
            Number of candidate points to sample uniformly inside the volume.
        buffer : float
            Distance to keep sampled points away from the volume boundary.
        k : int, optional, default 10
            Number of neighbors to use for local density. Capped at the number
            of existing points.
        rng : numpy.random.Generator, optional
            Random number generator. A new default generator is used if None.

        Returns
        -------
        candidates : ndarray, shape (n_candidates, 3)
            Candidate points inside the volume. If `points` is given,
            the array is sorted so that points with the greatest distance to
            their k-th nearest neighbor (lowest local density) appear first.
        """
        if rng is None:
            rng = np.random.default_rng()
        candidates = self._sample_uniform(n_candidates, buffer, rng)
        if points is None or len(points) == 0:
            return candidates
        points = np.asarray(points)
        points = points[np.isfinite(points).all(axis=1)]
        if len(points) == 0:
            return candidates
        tree = cKDTree(points)
        dists, _ = tree.query(candidates, k=min(k, len(points)))
        if dists.ndim == 1:
            density_metric = dists
        else:
            density_metric = dists[:, -1]
        sorted_order = np.argsort(-density_metric)  # negative = biggest first
        return candidates[sorted_order]

    def _sample_uniform(self, n_candidates, buffer, rng):
        """Return ``n_candidates`` points sampled uniformly inside the volume,
        at least ``buffer`` away from the boundary.
        """
        raise NotImplementedError("Must be implemented in subclasses")

    def find_low_density_points(self, points, n_candidates, buffer, k=10, rng=None):
        """Return candidate points inside the volume, lowest local density first.

        Same as ``sample_candidates``. See that method for the parameters
        and return value.
        """
        low_density_points = self.sample_candidates(
            points=points, n_candidates=n_candidates, buffer=buffer, k=k, rng=rng
        )
        return low_density_points


class CuboidConstraint(Constraint):
    """Creates a cuboid constraint.

    Parameters
    ----------
    Lx : float, required
        The length of the volume along the x-axis.
    Ly : float, required
        The length of the volume along the y-axis.
    Lz : float, required
        The length of the volume along the z-axis.
    center : array-like (1,3), default = (0, 0, 0)
        Defines the center of the volume.
    pbc : array-like of bool, shape (3,), optional
        Periodic boundary flags for each spatial dimension ``(x, y, z)``.
        A value of ``True`` indicates that the corresponding boundary is
        treated as periodic. When periodicity is enabled along a given axis,
        points are considered automatically inside the constraint along that
        dimension, regardless of their coordinate. The default is
        ``(False, False, False)``, meaning no periodic boundaries.
    """

    def __init__(
        self, Lx, Ly=None, Lz=None, center=(0, 0, 0), pbc=(False, False, False)
    ):
        self.center = np.asarray(center)
        if Ly is None and Lz is None and Lx:
            Ly = Lz = Lx
        self.mins = self.center - np.array([Lx / 2, Ly / 2, Lz / 2])
        self.maxs = self.center + np.array([Lx / 2, Ly / 2, Lz / 2])
        self.box_lengths = np.array([Lx, Ly, Lz]).astype(np.float32)
        self.pbc = np.asarray(pbc, dtype=np.bool_)

    @classmethod
    def from_array(cls, box, center=(0, 0, 0), pbc=(False, False, False)):
        """Create a CuboidConstraint from an array of box lengths.

        Parameters
        ----------
        box : array-like of float, shape (3,)
            Lengths of the box along x, y, and z.
        center : array-like (3,), default (0, 0, 0)
            Center of the box.
        pbc : array-like of bool, shape (3,), default (False, False, False)
            Periodic boundary flags for x, y, and z.

        Returns
        -------
        CuboidConstraint
        """
        return cls(box[0], box[1], box[2], center=center, pbc=pbc)

    def is_inside(self, points, buffer):
        """Check a set of coordinates against the volume constraint.

        Parameters
        ----------
        points : ndarray (N, 3), required
            The set of points to check against the volume constraint.
        buffer : float, required
            Distance (nm) points must stay from the boundary. The random walk
            passes the site radius so whole sites fit inside the volume.

        Returns
        -------
        Mask of booleans of length N corresponding to each point.
        """
        return is_inside_cuboid(
            mins=self.mins,
            maxs=self.maxs,
            points=points,
            buffer=buffer,
            pbc=self.pbc,
        )

    def _sample_uniform(self, n_candidates, buffer, rng):
        # Create random candidates inside the box to test and sample from
        candidates = rng.uniform(
            self.mins + buffer, self.maxs - buffer, size=(n_candidates, 3)
        )
        return candidates

    def wrap(self, points):
        """Wrap an array of points into the box using periodic boundary conditions.

        Parameters
        ----------
        points : array-like, shape (..., 3)
            The points to wrap.

        Returns
        -------
        np.ndarray, same shape as ``points``
            The wrapped points.
        """
        points = np.asarray(points, dtype=np.float64)
        return wrap(points, self.box_lengths, mins=self.mins, pbc=self.pbc)


class SphereConstraint(Constraint):
    """Creates a spherical constraint.

    Parameters
    ----------
    radius : float, required
        The radius of the sphere
    center : array-like (1,3), default = (0, 0, 0)
        Defines the center point of the sphere.
    excluded_inner_radius : float, default 0.0
        Radius of an inner region excluded from the volume, e.g. to make a shell.
    """

    def __init__(self, center, radius, excluded_inner_radius=0.0):
        if not 0 <= excluded_inner_radius < radius:
            raise ValueError("excluded_inner_radius must be >= 0 and < radius.")
        self.center = np.array(center)
        self.radius = radius
        self.excluded_inner_radius = excluded_inner_radius
        self.mins = self.center - self.radius
        self.maxs = self.center + self.radius
        # Orthorhombic bounding lengths (diameter on each axis), e.g. for
        # HoomdSimulation(..., box=constraint.box_lengths).
        self.box_lengths = np.array([2 * radius] * 3, dtype=np.float32)

    def is_inside(self, points, buffer):
        """Check a set of coordinates against the volume constraint.

        Parameters
        ----------
        points : ndarray (N, 3), required
            The set of points to check against the volume constraint.
        buffer : float, required
            Distance (nm) points must stay from the boundary. The random walk
            passes the site radius so whole sites fit inside the volume.

        Returns
        -------
        Mask of booleans of length N corresponding to each point.
        """
        return is_inside_sphere(
            points=points,
            center=self.center,
            sphere_radius=self.radius,
            inner_radius=self.excluded_inner_radius,
            buffer=buffer,
        )

    def _sample_uniform(self, n_candidates, buffer, rng):
        effective_radius = self.radius - buffer
        eff_inner = (
            min(self.excluded_inner_radius + buffer, effective_radius)
            if self.excluded_inner_radius > 0
            else 0.0
        )
        dirs = rng.normal(size=(n_candidates, 3))
        dirs /= np.linalg.norm(dirs, axis=1)[:, None]
        u = rng.random(size=n_candidates)
        radii = (u * (effective_radius**3 - eff_inner**3) + eff_inner**3) ** (1 / 3)
        candidates = self.center + dirs * radii[:, None]
        return candidates


class CylinderConstraint(Constraint):
    """Creates a cylindrical constraint.

    Parameters
    ----------
    radius : float, required
        The radius of the cylinder
    height : float, required
        The height  of the cylinder
    center : array-like (1,3), default = (0, 0, 0)
        Defines the center point of the sphere.
    periodic_height : bool, default False
        If True, then treat the bounding along the Z-axis (height)
        as periodic.
    excluded_inner_radius : float, default 0.0
        Radius of an inner region excluded from the volume, e.g. to make a pipe.
    """

    def __init__(
        self,
        radius,
        height,
        center=(0, 0, 0),
        periodic_height=False,
        excluded_inner_radius=0.0,
    ):
        if not 0 <= excluded_inner_radius < radius:
            raise ValueError("excluded_inner_radius must be >= 0 and < radius.")
        self.center = np.array(center)
        self.height = height
        self.radius = radius
        self.excluded_inner_radius = excluded_inner_radius
        self.periodic_height = periodic_height
        self.mins = np.array(
            [
                self.center[0] - self.radius,
                self.center[1] - self.radius,
                self.center[2] - self.height / 2,
            ]
        )
        self.maxs = np.array(
            [
                self.center[0] + self.radius,
                self.center[1] + self.radius,
                self.center[2] + self.height / 2,
            ]
        )
        # Orthorhombic bounding lengths (radial diameter, radial diameter,
        # height), e.g. for HoomdSimulation(..., box=constraint.box_lengths).
        self.box_lengths = np.array([2 * radius, 2 * radius, height], dtype=np.float32)

    def is_inside(self, points, buffer):
        """Check a set of coordinates against the volume constraint.

        Parameters
        ----------
        points : ndarray (N, 3), required
            The set of points to check against the volume constraint.
        buffer : float, required
            Distance (nm) points must stay from the boundary. The random walk
            passes the site radius so whole sites fit inside the volume.

        Returns
        -------
        Mask of booleans of length N corresponding to each point.
        """
        return is_inside_cylinder(
            points=points,
            center=self.center,
            cylinder_radius=self.radius,
            inner_radius=self.excluded_inner_radius,
            height=self.height,
            buffer=buffer,
            periodic=self.periodic_height,
        )

    def wrap(self, points):
        """Wrap points along the cylinder axis when ``periodic_height`` is True.

        Parameters
        ----------
        points : array-like, shape (..., 3)
            The points to wrap.

        Returns
        -------
        np.ndarray, same shape as ``points``
            The wrapped points. The radial coordinates are unchanged.
        """
        points = np.asarray(points, dtype=np.float64)
        pbc = (False, False, self.periodic_height)
        return wrap(points, self.box_lengths, mins=self.mins, pbc=pbc)

    def _sample_uniform(self, n_candidates, buffer, rng):
        eff_radius = max(self.radius - buffer, 0.0)
        eff_inner = (
            min(self.excluded_inner_radius + buffer, eff_radius)
            if self.excluded_inner_radius > 0
            else 0.0
        )
        eff_half_height = max(self.height * 0.5 - buffer, 0.0)
        z = self.center[2] + rng.uniform(
            -eff_half_height, eff_half_height, size=n_candidates
        )
        r = np.sqrt(
            rng.random(size=n_candidates) * (eff_radius**2 - eff_inner**2)
            + eff_inner**2
        )
        theta = 2 * np.pi * rng.random(size=n_candidates)
        x = self.center[0] + r * np.cos(theta)
        y = self.center[1] + r * np.sin(theta)
        candidates = np.column_stack((x, y, z))
        return candidates


@njit(cache=True, fastmath=True)
def is_inside_cylinder(
    points, center, cylinder_radius, inner_radius, height, buffer, periodic
):
    """Return a mask of points inside a cylinder aligned with the z-axis.

    A point is inside if its radial distance is between
    ``inner_radius + buffer`` and ``cylinder_radius - buffer``, and its z
    distance from ``center`` is at most ``height / 2 - buffer``. If
    ``inner_radius`` is 0 there is no inner limit. The z check is skipped
    when ``periodic`` is True.
    """
    n_points = points.shape[0]
    results = np.empty(n_points, dtype=np.bool_)
    max_r = cylinder_radius - buffer
    max_r_sq = max_r * max_r
    min_r = inner_radius + buffer if inner_radius > 0 else 0.0
    min_r_sq = min_r * min_r
    half_height = height / 2.0
    max_z = half_height - buffer
    for i in range(n_points):
        dx = points[i, 0] - center[0]
        dy = points[i, 1] - center[1]
        dz = points[i, 2] - center[2]
        r_sq = dx * dx + dy * dy
        inside_radial = min_r_sq <= r_sq <= max_r_sq
        if periodic:
            inside_z = True
        else:
            inside_z = abs(dz) <= max_z
        results[i] = inside_radial and inside_z
    return results


@njit(cache=True, fastmath=True)
def is_inside_sphere(center, sphere_radius, inner_radius, points, buffer):
    """Return a mask of points inside a sphere or spherical shell.

    A point is inside if its distance from ``center`` is at least
    ``inner_radius + buffer`` and less than ``sphere_radius - buffer``. If
    ``inner_radius`` is 0 there is no inner limit.
    """
    n_points = points.shape[0]
    results = np.empty(n_points, dtype=np.bool_)
    max_distance = sphere_radius - buffer
    max_distance_sq = max_distance * max_distance
    min_distance = inner_radius + buffer if inner_radius > 0 else 0.0
    min_distance_sq = min_distance * min_distance
    for i in range(n_points):
        dist_from_center_sq = 0.0
        for j in range(3):
            d = points[i, j] - center[j]
            dist_from_center_sq += d * d
        results[i] = min_distance_sq <= dist_from_center_sq < max_distance_sq
    return results


@njit(cache=True, fastmath=True)
def is_inside_cuboid(mins, maxs, points, buffer, pbc):
    """Return a mask of points inside an axis-aligned box.

    A point is inside if it is at least ``buffer`` from every face. Axes
    where ``pbc`` is True are not checked.
    """
    n_points = points.shape[0]
    results = np.empty(n_points, dtype=np.bool_)
    for i in range(n_points):
        inside = True
        for j in range(3):
            if not pbc[j] and (
                points[i, j] - buffer < mins[j] or points[i, j] + buffer > maxs[j]
            ):
                inside = False
                break
        results[i] = inside
    return results
