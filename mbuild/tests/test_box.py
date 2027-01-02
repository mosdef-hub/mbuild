import logging

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

import mbuild as mb
from mbuild.exceptions import MBuildError
from mbuild.tests.base_test import BaseTest


class TestBox(BaseTest):
    @pytest.mark.parametrize(
        "vectors",
        [
            [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            [[0.5, np.sqrt(3) / 2, 0.0], [0.5, -np.sqrt(3) / 2, 0], [0, 0, 1]],
        ],
    )
    def test_from_vectors(self, vectors):
        mb.Box.from_vectors(vectors)

    @pytest.mark.parametrize(
        "vectors, angles",
        [
            # hexagonal cell, as written in many POSCAR files
            (
                [[0.5, -np.sqrt(3) / 2, 0], [0.5, np.sqrt(3) / 2, 0], [0, 0, 2]],
                [90, 90, 120],
            ),
            # primitive fcc and bcc cells
            ([[0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]], [60, 60, 60]),
            (
                [[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]],
                [109.471221, 109.471221, 109.471221],
            ),
        ],
    )
    def test_from_vectors_angles(self, vectors, angles):
        box = mb.Box.from_vectors(vectors)
        assert np.allclose(box.lengths, np.linalg.norm(vectors, axis=1))
        assert np.allclose(box.angles, angles)

    def test_from_vectors_rotated(self):
        expected = mb.Box(lengths=[2, 3, 4], angles=[80, 100, 70])
        rotations = Rotation.random(50, random_state=1).as_matrix()
        for rotation in rotations:
            box = mb.Box.from_vectors(expected.vectors @ rotation.T)
            assert np.allclose(box.vectors, expected.vectors, atol=1e-5)
            assert np.allclose(box.angles, expected.angles, atol=1e-4)

    def test_from_vectors_left_handed_rotated(self):
        vectors = np.array([[2, 0, 0], [1, 3, 0], [1, 1, -4]])
        expected = mb.Box.from_vectors(vectors)
        assert np.allclose(expected.vectors, [[2, 0, 0], [1, 3, 0], [-1, -1, 4]])
        rotations = Rotation.random(50, random_state=1).as_matrix()
        for rotation in rotations:
            box = mb.Box.from_vectors(vectors @ rotation.T)
            assert np.allclose(box.vectors, expected.vectors, atol=1e-5)

    @pytest.mark.parametrize(
        "lengths, angles",
        [
            ([1, 1, 1], [90, 90, 90]),
            ([1, 5, 7], [90, 90, 90]),
            ([3, 4, 5], [90, 90, 120]),
        ],
    )
    def test_from_lengths_angles(self, lengths, angles):
        mb.Box(lengths=lengths, angles=angles)
        mb.Box.from_lengths_angles(lengths=lengths, angles=angles)

    @pytest.mark.parametrize(
        "lh_matrix",
        [
            [[1, 2, 3], [3, 2, 1], [2, 1, 3]],
            [[1, 0, 0], [0, 1, 0], [0, -1, -1]],
            [
                [0.5, np.sqrt(3) / 2, 0.0],
                [0.5, 0.0, -np.sqrt(3) / 2],
                [0, 0, 1],
            ],
        ],
    )
    def test_left_handed_matrix(self, lh_matrix, caplog):
        with caplog.at_level(logging.WARNING, logger="mbuild"):
            mb.Box.from_vectors(vectors=lh_matrix)
        assert "provided for a left-handed basis" in caplog.text

    @pytest.mark.parametrize(
        "vecs",
        [
            [[1, 0, 0], [1, 1, 0], [1, 1, 0]],
            [[1, 0, 0], [5, 0, 0], [0, 0, 1]],
            [[1, 0, 0], [-5, 0, 0], [0, 0, 1]],
        ],
    )
    def test_colinear_vectors(self, vecs):
        with pytest.raises(mb.exceptions.MBuildError, match=r"co\-linear"):
            mb.Box.from_vectors(vectors=vecs)

    @pytest.mark.parametrize(
        "vecs",
        [
            [[1.5, 0, 0], [0, 1, 0], [0, 0, 1]],
            [[0.5, np.sqrt(3) / 2, 0.0], [0.5, -np.sqrt(3) / 2, 0], [0, 0, 8]],
        ],
    )
    def test_non_unit_vectors(self, vecs):
        lengths = [2, 2, 2]
        with pytest.raises(MBuildError, match=r"are not close to 1\.0"):
            mb.Box.from_uvec_lengths(uvec=vecs, lengths=lengths)

    @pytest.mark.parametrize(
        "uvec, lengths, expected_angles",
        [
            ([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [3, 3, 3], [90, 90, 90]),
            (
                [
                    [np.sqrt(3) / 2, -0.5, 0],
                    [np.sqrt(3) / 2, 0.5, 0],
                    [0, 0, 1],
                ],
                [3, 3, 3],
                [90, 90, 60],
            ),
        ],
    )
    def test_uvec_lengths(self, uvec, lengths, expected_angles):
        box = mb.Box.from_uvec_lengths(uvec, lengths)
        assert np.all(np.isclose(box.lengths, lengths))
        assert np.all(np.isclose(box.angles, expected_angles))

    @pytest.mark.parametrize(
        "lengths, tilt_factors, angles",
        [
            ([1, 1, 1], [0.0, 0.0, 0.0], [90, 90, 90]),
            ([1.0, 1.0, 1.0], [-0.57735, 0.0, 0.0], [90.0, 90.0, 120.0]),
            ([3.0, 3.0, 1.0], [-0.57735, 0.0, 0.0], [90.0, 90.0, 120.0]),
            ([3.0, 3.0, 1.0], [0.0, 0.0, -0.57735], [120.0, 90.0, 90.0]),
        ],
    )
    def test_lengths_tilt_factors(self, lengths, tilt_factors, angles):
        box = mb.Box.from_lengths_tilt_factors(
            lengths,
            tilt_factors,
        )
        assert np.all(np.isclose(box.lengths, lengths))
        assert np.all(np.isclose(box.tilt_factors, tilt_factors))
        assert np.all(np.isclose(box.box_parameters, lengths + tilt_factors))
        assert np.all(np.isclose(box.angles, angles))

    @pytest.mark.parametrize(
        "lo, hi, tilt_factors, angles",
        [
            ([0, 0, 0], [1.0, 1.0, 1.0], [0.0, 0.0, 0.0], [90, 90, 90]),
            (
                [0.0, 0.0, 0.0],
                [1.0, 1.0, 1.0],
                [-0.57735, 0.0, 0.0],
                [90.0, 90.0, 120.0],
            ),
            (
                [1.0, 2.0, -1.0],
                [2.0, 4.0, 3.0],
                [-0.57735, 0.0, 0.0],
                [90.0, 90.0, 120.0],
            ),
        ],
    )
    def test_lo_hi_tilt_factors(self, lo, hi, tilt_factors, angles):
        (xlo, ylo, zlo) = lo
        (xhi, yhi, zhi) = hi
        (xy, _xz, _yz) = tilt_factors

        lengths = [xhi - (xlo + xy), yhi - ylo, zhi - zlo]
        box = mb.Box.from_lo_hi_tilt_factors(lo=lo, hi=hi, tilt_factors=tilt_factors)
        assert np.all(np.isclose(box.lengths, lengths))
        assert np.all(np.isclose(box.tilt_factors, tilt_factors))
        assert np.all(np.isclose(box.angles, angles))

    @pytest.mark.parametrize(
        "a, b, c, alpha, beta, gamma",
        [(1, 1, 1, 90, 90, 90), (1, 1, 1, 90, 90, 120), (3, 6, 7, 97, 99, 120)],
    )
    def test_bravais_parameters(self, a, b, c, alpha, beta, gamma):
        box = mb.Box(lengths=[a, b, c], angles=[alpha, beta, gamma])
        assert np.all(
            np.isclose(list(box.bravais_parameters), [a, b, c, alpha, beta, gamma])
        )

    @pytest.mark.parametrize(
        "box",
        [
            mb.Box([2.0, 3.0, 4.0]),
            mb.Box(lengths=[3.0, 6.0, 7.0], angles=[97.0, 99.0, 120.0]),
        ],
    )
    def test_copy(self, box):
        copied = box.copy()
        assert copied is not box
        assert copied.vectors is not box.vectors
        assert np.allclose(copied.vectors, box.vectors)
        assert np.allclose(copied.lengths, box.lengths)
        assert np.allclose(copied.angles, box.angles)
        assert np.allclose(copied.tilt_factors, box.tilt_factors)

        orig_vectors = box.vectors.copy()
        copied.vectors[0, 0] += 1.0
        assert np.allclose(box.vectors, orig_vectors)
        copied.precision = 2
        assert box.precision == 6
