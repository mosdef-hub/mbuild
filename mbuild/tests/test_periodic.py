import numpy as np
import pytest

from mbuild.tests.base_test import BaseTest
from mbuild.utils.periodic import (
    minimum_image,
    nearest_image,
    periodic_axes,
    wrap,
)


class TestPeriodic(BaseTest):
    @pytest.mark.parametrize(
        "box_lengths, pbc, expected",
        [
            ([2.0, 2.0, 2.0], None, [True, True, True]),
            ([2.0, 2.0, 2.0], [True, False, True], [True, False, True]),
            ([2.0, np.inf, 0.0], None, [True, False, False]),
            ([2.0, np.inf, 0.0], [True, True, True], [True, False, False]),
        ],
    )
    def test_periodic_axes(self, box_lengths, pbc, expected):
        assert np.array_equal(periodic_axes(box_lengths, pbc), expected)

    def test_minimum_image(self):
        delta = np.array([[1.6, -1.6, 0.4], [3.0, 0.0, -2.6]])
        out = minimum_image(delta, [2.0, 2.0, 2.0])
        assert np.allclose(out, [[-0.4, 0.4, 0.4], [-1.0, 0.0, -0.6]])
        assert np.allclose(delta, [[1.6, -1.6, 0.4], [3.0, 0.0, -2.6]])

    def test_minimum_image_respects_pbc(self):
        out = minimum_image([1.6, 1.6, 1.6], [2.0, 2.0, 2.0], pbc=[True, False, True])
        assert np.allclose(out, [-0.4, 1.6, -0.4])

    def test_minimum_image_skips_nonfinite_lengths(self):
        out = minimum_image([1.6, 1.6, 1.6], [2.0, np.inf, 0.0], pbc=[True, True, True])
        assert np.allclose(out, [-0.4, 1.6, 1.6])
        assert np.isfinite(out).all()

    def test_minimum_image_no_box(self):
        assert np.allclose(minimum_image([5.0, 0.0, 0.0], None), [5.0, 0.0, 0.0])

    def test_minimum_image_keeps_float32(self):
        delta = np.array([1.6, 0.0, 0.0], dtype=np.float32)
        assert minimum_image(delta, [2.0, 2.0, 2.0]).dtype == np.float32

    def test_nearest_image(self):
        out = nearest_image([0.9, 0.0, 0.0], [-0.9, 0.0, 0.0], [2.0, 2.0, 2.0])
        assert np.allclose(out, [1.1, 0.0, 0.0])

    def test_nearest_image_aperiodic_returns_point(self):
        point = np.array([-0.9, 0.0, 0.0])
        out = nearest_image([0.9, 0.0, 0.0], point, [2.0, 2.0, 2.0], [False] * 3)
        assert out is point

    def test_wrap(self):
        xyz = np.array([[2.5, -0.5, 1.0], [-1.0, 0.0, 4.0]])
        out = wrap(xyz, [2.0, 2.0, 2.0], mins=[-1.0, -1.0, 0.0])
        assert np.allclose(out, [[0.5, -0.5, 1.0], [-1.0, 0.0, 0.0]])

    def test_wrap_respects_pbc(self):
        out = wrap([[2.5, 2.5, 2.5]], [2.0, 2.0, 2.0], pbc=[True, False, False])
        assert np.allclose(out, [[0.5, 2.5, 2.5]])

    def test_wrap_half_open(self):
        out = wrap([[-1e-20, 0.0, 0.0]], [2.0, 2.0, 2.0])
        assert (out >= 0.0).all() and (out < 2.0).all()
