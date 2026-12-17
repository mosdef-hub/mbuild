"""Periodic boundary helpers for orthorhombic boxes."""

import numpy as np


def periodic_axes(box_lengths, pbc=None):
    """Return a boolean mask of the axes that are periodic.

    An axis is periodic when its ``pbc`` flag is set and its box length is
    finite and positive.

    Parameters
    ----------
    box_lengths : array-like of float, shape (3,)
        Box lengths along x, y and z.
    pbc : array-like of bool, shape (3,), optional
        Periodic flags. If None, every axis is flagged as periodic.

    Returns
    -------
    np.ndarray of bool, shape (3,)
    """
    lengths = np.asarray(box_lengths, dtype=np.float64)
    mask = np.isfinite(lengths) & (lengths > 0)
    if pbc is not None:
        mask &= np.asarray(pbc, dtype=np.bool_)
    return mask


def minimum_image(delta, box_lengths, pbc=None):
    """Apply the minimum-image convention to displacement vectors.

    Parameters
    ----------
    delta : array-like, shape (..., 3)
        Displacement vector(s), e.g. ``point - reference``.
    box_lengths : array-like of float, shape (3,), or None
        Box lengths. If None, ``delta`` is returned unchanged.
    pbc : array-like of bool, shape (3,), optional
        Periodic flags, see `periodic_axes`.

    Returns
    -------
    np.ndarray, same shape as ``delta``
        A new array in the input's floating-point precision (at least float32).
    """
    delta = _float_copy(delta)
    if box_lengths is None:
        return delta
    mask = periodic_axes(box_lengths, pbc)
    if mask.any():
        lengths = np.asarray(box_lengths)[mask].astype(delta.dtype)
        delta[..., mask] -= np.round(delta[..., mask] / lengths) * lengths
    return delta


def nearest_image(reference, point, box_lengths, pbc=None):
    """Return the periodic image of ``point`` closest to ``reference``.

    ``point`` is returned as an array, unchanged, when no axis is periodic.
    """
    reference = np.asarray(reference)
    point = np.asarray(point)
    if box_lengths is None or not periodic_axes(box_lengths, pbc).any():
        return point
    return reference + minimum_image(point - reference, box_lengths, pbc)


def wrap(xyz, box_lengths, mins=0.0, pbc=None):
    """Wrap coordinates into ``[mins, mins + box_lengths)`` on periodic axes.

    Parameters
    ----------
    xyz : array-like, shape (..., 3)
        Coordinates to wrap.
    box_lengths : array-like of float, shape (3,)
        Box lengths.
    mins : float or array-like of float, shape (3,), default 0.0
        Lower corner of the box.
    pbc : array-like of bool, shape (3,), optional
        Periodic flags, see `periodic_axes`.

    Returns
    -------
    np.ndarray, same shape as ``xyz``
        A new array in the input's floating-point precision (at least float32).
    """
    xyz = _float_copy(xyz)
    mask = periodic_axes(box_lengths, pbc)
    if mask.any():
        lengths = np.asarray(box_lengths)[mask].astype(xyz.dtype)
        lo = np.broadcast_to(np.asarray(mins), (3,))[mask].astype(xyz.dtype)
        wrapped = lo + np.mod(xyz[..., mask] - lo, lengths)
        # Rounding can land a point exactly on the upper face.
        wrapped = np.where(wrapped >= lo + lengths, lo, wrapped)
        xyz[..., mask] = wrapped
    return xyz


def _float_copy(array):
    array = np.asarray(array)
    return array.astype(np.result_type(array.dtype, np.float32), copy=True)
