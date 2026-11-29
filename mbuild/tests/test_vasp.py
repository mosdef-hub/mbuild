import logging

import numpy as np
import pytest

import mbuild as mb
from mbuild.formats.vasp import read_poscar, write_poscar
from mbuild.tests.base_test import BaseTest


class TestVasp(BaseTest):
    """Unit tests for Vasp POSCAR writer"""

    @pytest.fixture(autouse=True)
    def initdir(self, tmpdir):
        tmpdir.chdir()

    def test_read_write(self, gilmerite):
        write_poscar(gilmerite, "test.poscar")
        new_gilmerite = read_poscar("test.poscar")
        assert np.allclose(gilmerite.box.lengths, new_gilmerite.box.lengths)
        assert np.allclose(gilmerite.box.angles, new_gilmerite.box.angles)
        assert np.allclose(gilmerite.xyz, new_gilmerite.xyz)

    def test_read_write_direct(self, gilmerite):
        write_poscar(gilmerite, "test.poscar", coord_style="direct")
        new_gilmerite = read_poscar("test.poscar")
        assert np.allclose(gilmerite.box.lengths, new_gilmerite.box.lengths)
        assert np.allclose(gilmerite.box.angles, new_gilmerite.box.angles)
        assert np.allclose(gilmerite.xyz, new_gilmerite.xyz)

    def test_lattice_constant(self, copper_cell):
        write_poscar(copper_cell, "test.poscar", lattice_constant=0.4123)
        with open("test.poscar", "r") as f:
            for i, line in enumerate(f):
                if i == 1:
                    lattice_constant = np.genfromtxt(line.splitlines(True))

        assert lattice_constant == 0.4123

    def test_bravais(self, copper_cell):
        """Test that compound with no box has a lattice that is diagonal."""
        write_poscar(copper_cell, "test.poscar")
        with open("test.poscar", "r") as f:
            lines = f.readlines()

        bravais = np.stack([np.fromstring(line, sep=" ") for line in lines[2:5]])

        # zero the diagonal
        for i in range(3):
            bravais[i, i] = 0
        assert np.array_equal(bravais, np.zeros((3, 3)))

    def test_num_elements(self, cscl_crystal):
        write_poscar(cscl_crystal, "test.poscar")
        with open("test.poscar", "r") as f:
            for i, line in enumerate(f):
                if i == 5:
                    elements = line.split()

        assert len(elements) == 2

    def test_num_atoms(self, copper_cell):
        write_poscar(copper_cell, "test.poscar")
        with open("test.poscar", "r") as f:
            for i, line in enumerate(f):
                pass
        assert i + 1 == 44

    @pytest.mark.parametrize("coord_type", ["direct", "cartesian"])
    def test_coordinate_header(self, gilmerite, coord_type):
        write_poscar(gilmerite, "test.poscar", coord_style=coord_type)
        with open("test.poscar", "r") as f:
            for i, line in enumerate(f):
                if i == 7:
                    coord = line.strip()

        assert coord == coord_type

    def test_warning_raised(self, copper_cell, caplog):
        copper_cell.box = None
        with caplog.at_level(logging.INFO, logger="mbuild"):
            write_poscar(copper_cell, "test.poscar", coord_style="direct")
        assert "'direct' coord_style specified, but compound has no box" in caplog.text

    def test_error_raised(self, copper_cell):
        with pytest.raises(ValueError):
            write_poscar(copper_cell, "test.poscar", coord_style="heck")

    @pytest.mark.parametrize(
        "coord_style,expected_coord",
        [
            ("cartesian", [2.5, 2.5, 2.5]),
            ("direct", [0.5, 0.5, 0.5]),
        ],
    )
    def test_write_poscar_units_and_scale(self, coord_style, expected_coord):
        comp = mb.Compound(box=mb.Box([1.0, 1.0, 1.0]))
        comp.add(mb.Particle(name="Cu", pos=[0.0, 0.0, 0.0]))
        comp.add(mb.Particle(name="Cu", pos=[0.5, 0.5, 0.5]))

        write_poscar(comp, "test.poscar", lattice_constant=2.0, coord_style=coord_style)
        with open("test.poscar", "r") as f:
            lines = f.readlines()

        scale = float(lines[1].strip())
        lattice = np.stack([np.fromstring(line, sep=" ") for line in lines[2:5]])
        coords = np.stack([np.fromstring(line, sep=" ") for line in lines[8:10]])

        assert np.isclose(scale, 2.0)
        assert np.allclose(lattice, np.eye(3) * 5.0)
        assert np.allclose(coords[0], [0.0, 0.0, 0.0])
        assert np.allclose(coords[1], expected_coord)

    def test_read_poscar_units_and_scale(self):
        with open("fcc_cu.poscar", "w") as f:
            f.write(
                "Cu FCC\n"
                "  3.615\n"
                "  1.0 0.0 0.0\n"
                "  0.0 1.0 0.0\n"
                "  0.0 0.0 1.0\n"
                "Cu\n"
                "  4\n"
                "Direct\n"
                "  0.0 0.0 0.0\n"
                "  0.5 0.5 0.0\n"
                "  0.5 0.0 0.5\n"
                "  0.0 0.5 0.5\n"
            )

        cu = read_poscar("fcc_cu.poscar")
        assert np.allclose(cu.box.lengths, [0.3615, 0.3615, 0.3615])
        assert np.allclose(cu.xyz[1], [0.18075, 0.18075, 0.0])

    @pytest.mark.parametrize("coord_style", ["cartesian", "direct"])
    def test_roundtrip_non_unit_lattice_constant(self, gilmerite, coord_style):
        write_poscar(
            gilmerite,
            "test.poscar",
            lattice_constant=2.5,
            coord_style=coord_style,
        )
        new_gilmerite = read_poscar("test.poscar")
        assert np.allclose(gilmerite.box.lengths, new_gilmerite.box.lengths)
        assert np.allclose(gilmerite.box.angles, new_gilmerite.box.angles)
        assert np.allclose(gilmerite.xyz, new_gilmerite.xyz)
