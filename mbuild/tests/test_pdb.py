import numpy as np
import pytest

import mbuild as mb
from mbuild.exceptions import MBuildError
from mbuild.formats.pdb import (
    _decode_index,
    _encode_index,
    _parse_charge,
    pdb_residues,
)
from mbuild.path import straight_line
from mbuild.tests.base_test import BaseTest
from mbuild.utils.io import get_fn, has_rdkit


def _records(filename, kind):
    with open(filename) as f:
        return [line for line in f if line.startswith(kind)]


def _residue(name, number, atom_names, x):
    residue = mb.Compound(name=name)
    for i, atom_name in enumerate(atom_names):
        residue.add(
            mb.Particle(name=atom_name, element=atom_name[0], pos=[x, 0.1 * i, 0])
        )
    residue.residue_number = number
    return residue


class TestPDB(BaseTest):
    def test_save_writes_bonds(self, ethane):
        ethane.save("ethane.pdb")
        assert len(_records("ethane.pdb", "HETATM")) == 8
        assert len(_records("ethane.pdb", "CONECT")) == 8
        assert mb.load("ethane.pdb").n_bonds == 7

    def test_default_residue(self, ethane):
        ethane.save("ethane.pdb")
        assert {line[17:21] for line in _records("ethane.pdb", "HETATM")} == {"RES "}

    def test_residues_by_name(self, ethane, h2o):
        system = mb.Compound([ethane, h2o])
        system.save("system.pdb", residues=["Ethane", "H2O"])
        atoms = _records("system.pdb", "HETATM")
        assert [line[17:21] for line in atoms] == ["Etha"] * 8 + ["H2O "] * 3
        assert [int(line[22:26]) for line in atoms] == [1] * 8 + [2] * 3

    def test_residue_and_chain_fields(self):
        residue = _residue("LIG", 52, ["C1"], 0.0)
        residue.insertion_code = "A"
        chain = mb.Compound(subcompounds=residue)
        chain.chain_id = "B"
        chain.save("chain.pdb")
        atom = _records("chain.pdb", "HETATM")[0]
        assert atom[17:21] == "LIG "
        assert atom[21] == "B"
        assert atom[22:27] == "  52A"
        ter = _records("chain.pdb", "TER")[0]
        assert ter[21:27] == "B  52A"

    def test_conect_lists_every_bond(self):
        ala = _residue("ALA", 1, ["N", "CA", "C"], 0.0)
        gly = _residue("GLY", 2, ["N", "CA", "C"], 0.4)
        cys = _residue("CYS", 3, ["N", "CA", "SG"], 0.8)
        chain = mb.Compound([ala, gly, cys])
        chain.chain_id = "A"
        for res in (ala, gly, cys):
            chain.add_bond((res[0], res[1]))
        chain.add_bond((ala[2], gly[0]))
        chain.add_bond((ala[1], cys[2]))
        chain.save("peptide.pdb")
        assert len(_records("peptide.pdb", "ATOM")) == 9
        pairs = set()
        for line in _records("peptide.pdb", "CONECT"):
            serial, *partners = (int(field) for field in line.split()[1:])
            pairs.update(tuple(sorted((serial, p))) for p in partners)
        assert pairs == {(1, 2), (4, 5), (7, 8), (3, 4), (2, 9)}

    def test_residue_named_like_a_nucleotide_keeps_bonds(self):
        monomer = _residue("A", 1, ["C1", "C2", "O1"], 0.0)
        monomer.add_bond((monomer[0], monomer[1]))
        monomer.add_bond((monomer[1], monomer[2]))
        monomer.save("named_a.pdb")
        assert len(_records("named_a.pdb", "CONECT")) == 3

    def test_pdb_residues_match_the_file(self, ethane):
        ethane.name = "ETHANE"
        ethane.residue_number = 7
        ethane.save("ethane.pdb")
        (residue,) = pdb_residues(ethane)
        atoms = _records("ethane.pdb", "HETATM")
        assert residue.name == atoms[0][17:21].strip() == "ETHA"
        assert residue.original_name == "ETHANE"
        assert residue.number == int(atoms[0][22:26]) == 7
        assert residue.insertion_code == residue.chain_id == ""
        assert [residue.atom_names[p] for p in residue.particles] == [
            line[12:16].strip() for line in atoms
        ]

    def test_formal_charge_column(self):
        sodium = mb.Particle(name="NA", element="Na", formal_charge=1)
        chloride = mb.Particle(
            name="CL", element="Cl", pos=[0.3, 0, 0], formal_charge=-1
        )
        mb.Compound([sodium, chloride]).save("ions.pdb")
        atoms = _records("ions.pdb", "HETATM")
        assert [line[76:80] for line in atoms] == ["NA1+", "CL1-"]
        # two-letter element symbols start the atom name in column 13
        assert [line[12:16] for line in atoms] == ["NA  ", "CL  "]

    def test_bond_order_in_conect(self):
        carbonyl = mb.Compound(name="FOR")
        carbon = mb.Particle(name="C", element="C")
        oxygen = mb.Particle(name="O", element="O", pos=[0.12, 0, 0])
        carbonyl.add([carbon, oxygen])
        carbonyl.add_bond((carbon, oxygen), bond_order=2.0)
        carbonyl.save("carbonyl.pdb")
        assert [line.split() for line in _records("carbonyl.pdb", "CONECT")] == [
            ["CONECT", "1", "2", "2"],
            ["CONECT", "2", "1", "1"],
        ]

    def test_box(self, ethane):
        ethane.box = mb.Box([2.0, 3.0, 4.0])
        ethane.save("box.pdb")
        cryst1 = _records("box.pdb", "CRYST1")[0]
        assert np.allclose([float(v) for v in cryst1.split()[1:4]], [20, 30, 40])

    def test_include_ports(self, ch2):
        ch2.save("ports.pdb", include_ports=True)
        names = [line[17:20] for line in _records("ports.pdb", "HETATM")]
        n_port_particles = len(list(ch2.particles(include_ports=True))) - (
            ch2.n_particles
        )
        assert names.count("PRT") == n_port_particles > 0

    def test_long_chain_id(self, ethane):
        ethane.chain_id = "AB"
        with pytest.raises(MBuildError):
            ethane.save("long.pdb")

    def test_unknown_keyword(self, ethane):
        with pytest.raises(TypeError):
            ethane.save("ethane.pdb", renumber=False)

    def test_auto_numbers_skip_explicit_numbers(self):
        ala = mb.Compound(name="ALA")
        ala.residue_number = 2
        lig = mb.Compound(name="LIG")
        lig.add(mb.Particle(name="C1", element="C", pos=[0.3, 0, 0]))
        chain = mb.Compound([ala, lig])
        chain.chain_id = "A"
        chain.save("numbers.pdb", residues=["LIG"])
        atoms = _records("numbers.pdb", "ATOM") + _records("numbers.pdb", "HETATM")
        assert [(line[17:20], int(line[22:26])) for line in atoms] == [
            ("ALA", 2),
            ("LIG", 3),
        ]

    def test_auto_numbers_restart_in_each_chain(self):
        chains = []
        for chain_id in "AB":
            chain = mb.Compound([_residue("LIG", None, ["C1"], 0.0)])
            chain.chain_id = chain_id
            chains.append(chain)
        mb.Compound(chains).save("chains.pdb", residues=["LIG"])
        atoms = _records("chains.pdb", "HETATM")
        assert [(line[21], int(line[22:26])) for line in atoms] == [
            ("A", 1),
            ("B", 1),
        ]

    def test_repeated_explicit_numbers_warn(self, caplog):
        chain = mb.Compound(
            [_residue("LIG", 5, ["C1"], 0.0), _residue("LIG", 5, ["C1"], 0.5)]
        )
        chain.save("repeated.pdb")
        assert "share residue numbers [5]" in caplog.text

    def test_chains_with_the_same_id_stay_separate(self):
        chains = []
        for x in (0.0, 0.5):
            chain = mb.Compound([_residue("LIG", 1, ["C1"], x)])
            chain.chain_id = "A"
            chains.append(chain)
        mb.Compound(chains).save("same_id.pdb")
        assert len(_records("same_id.pdb", "TER")) == 2

    def test_repeated_atom_names_are_numbered(self, ethane, caplog):
        ethane.save("ethane.pdb")
        names = [line[12:16].strip() for line in _records("ethane.pdb", "HETATM")]
        assert names == ["C1", "H1", "H2", "H3", "C2", "H4", "H5", "H6"]
        assert {p.name for p in ethane.particles()} == {"C", "H"}
        assert "numbered in the file" in caplog.text

    def test_long_residue_name_is_cut_with_warning(self, caplog):
        residue = _residue("LIGAND", 1, ["C1"], 0.0)
        residue.save("long.pdb")
        assert _records("long.pdb", "HETATM")[0][17:21] == "LIGA"
        assert "longer than three characters" in caplog.text

    def test_long_atom_names_are_cut_with_warning(self, caplog):
        residue = _residue("LIG", 1, ["C1234", "O5678"], 0.0)
        residue.save("long.pdb")
        names = [line[12:16].strip() for line in _records("long.pdb", "HETATM")]
        assert names == ["C123", "O567"]
        assert "cut to four" in caplog.text

    def test_too_many_repeated_names_raise(self):
        residue = _residue("RES", 1, ["CA"] * 99, 0.0)
        names = set(pdb_residues(residue)[0].atom_names.values())
        assert len(names) == 99 and "CA99" in names
        residue.add(mb.Particle(name="CA", element="C"))
        with pytest.raises(MBuildError, match="residue_number"):
            residue.save("too_many.pdb")

    def test_values_too_wide_raise(self):
        far = mb.Particle(name="C", element="C", pos=[1000.0, 0, 0])
        with pytest.raises(MBuildError, match="do not fit"):
            far.save("far.pdb")
        charged = mb.Particle(name="C", element="C", formal_charge=10)
        with pytest.raises(MBuildError, match="charge columns"):
            charged.save("charged.pdb")

    def test_no_cryst1_without_box(self, ethane):
        ethane.save("ethane.pdb")
        assert _records("ethane.pdb", "CRYST1") == []

    def test_large_residue_numbers_warn(self, caplog):
        _residue("LIG", 10000, ["C1"], 0.0).save("big.pdb")
        assert _records("big.pdb", "HETATM")[0][22:26] == "A000"
        assert "hexadecimal" in caplog.text

    def test_atom_name_starting_with_digit(self):
        residue = _residue("LIG", 1, ["C"], 0.0)
        residue.add(mb.Particle(name="1HB", element="H", pos=[0.1, 0, 0]))
        residue.save("digit.pdb")
        names = [line[12:16] for line in _records("digit.pdb", "HETATM")]
        assert names == [" C  ", "1HB "]

    def test_large_serials(self):
        assert _encode_index(99999, 5) == "99999"
        assert _encode_index(100000, 5) == "A0000"
        with pytest.raises(MBuildError):
            _encode_index(10**5 + 6 * 16**4, 5)

    @pytest.mark.skipif(not has_rdkit, reason="RDKit is not installed")
    def test_aromatic_bonds_written_in_kekule_form(self):
        benzene = mb.load("c1ccccc1", smiles=True, backend="rdkit")
        benzene.save("benzene.pdb")
        loaded = mb.load("benzene.pdb", backend="internal")
        orders = [b[2]["bond_order"] for b in loaded.bonds(return_bond_order=True)]
        assert (orders.count(2.0), orders.count(1.0)) == (3, 9)
        source = [b[2]["bond_order"] for b in benzene.bonds(return_bond_order=True)]
        assert source.count(1.5) == 6

    def test_aromatic_bonds_without_elements_warn(self, caplog):
        ring = mb.Compound(
            [mb.Particle(name="_A", pos=[0.1 * i, 0, 0]) for i in range(3)]
        )
        ring.add_bond((ring[0], ring[1]), bond_order=1.5)
        ring.save("ring.pdb")
        assert "written as single bonds" in caplog.text
        assert len(_records("ring.pdb", "CONECT")) == 2


class TestReadPDB(BaseTest):
    def test_round_trip(self, ethane):
        ethane.save("ethane.pdb")
        loaded = mb.load("ethane.pdb", backend="internal")
        assert loaded.n_particles == 8
        assert loaded.n_bonds == 7
        assert np.allclose(loaded.xyz, ethane.xyz, atol=1e-4)
        assert [p.element.symbol for p in loaded.particles()] == [
            p.element.symbol for p in ethane.particles()
        ]

    def test_bond_orders_and_charges(self):
        carbonyl = mb.Compound(name="FOR")
        carbon = mb.Particle(name="C", element="C")
        oxygen = mb.Particle(name="O", element="O", pos=[0.12, 0, 0], formal_charge=-1)
        carbonyl.add([carbon, oxygen])
        carbonyl.add_bond((carbon, oxygen), bond_order=2.0)
        carbonyl.save("carbonyl.pdb")
        loaded = mb.load("carbonyl.pdb", backend="internal")
        assert [b[2]["bond_order"] for b in loaded.bonds(return_bond_order=True)] == [
            2.0
        ]
        assert [p.formal_charge for p in loaded.particles()] == [None, -1]

    def test_residues_and_chains(self):
        chains = []
        for chain_id, x in (("A", 0.0), ("B", 1.0)):
            residue = _residue("LIG", 52, ["C1", "C2"], x)
            residue.insertion_code = "A"
            chain = mb.Compound(subcompounds=residue)
            chain.chain_id = chain_id
            chains.append(chain)
        mb.Compound(chains).save("chains.pdb")
        loaded = mb.load("chains.pdb", backend="internal")
        assert list(loaded.labels) == ["all-chains", "chain[0]", "chain[1]"]
        assert [chain.chain_id for chain in loaded.children] == ["A", "B"]
        residue = loaded.children[1].children[0]
        assert (residue.name, residue.residue_number, residue.insertion_code) == (
            "LIG",
            52,
            "A",
        )
        assert [p.name for p in residue.particles()] == ["C1", "C2"]

    def test_protein(self):
        protein = mb.load(get_fn("6m03.pdb"), backend="internal")
        reference = mb.load(get_fn("6m03.pdb"))
        assert protein.n_particles == reference.n_particles
        assert [c.chain_id for c in protein.children] == ["A", "A"]
        residues = protein.children[0].children
        assert (residues[0].name, residues[0].residue_number) == ("SER", 1)
        assert [r.name for r in residues] == [
            r.name for r in reference.children[0].children
        ]

    def test_alternate_locations(self, caplog):
        with open("altloc.pdb", "w") as f:
            f.write(
                "ATOM      1  CA ASER A   1       0.000   0.000   0.000  0.60  0.00           C\n"
                "ATOM      2  CA BSER A   1       1.000   0.000   0.000  0.40  0.00           C\n"
                "ATOM      3  CB ASER A   1       0.000   1.000   0.000  0.60  0.00           C\n"
                "ATOM      4  CB BSER A   1       1.000   1.000   0.000  0.40  0.00           C\n"
                "END\n"
            )
        loaded = mb.load("altloc.pdb", backend="internal")
        assert loaded.n_particles == 2
        assert np.allclose(loaded.xyz[:, 0], 0.0)
        assert "first alternate location" in caplog.text

    def test_infer_hierarchy_false(self, ethane):
        ethane.save("ethane.pdb")
        loaded = mb.load("ethane.pdb", backend="internal", infer_hierarchy=False)
        assert len(loaded.children) == loaded.n_particles == 8

    def test_coords_only(self, ethane):
        moved = mb.clone(ethane)
        moved.translate([1.0, 0, 0])
        moved.save("moved.pdb")
        mb.load("moved.pdb", compound=ethane, coords_only=True, backend="internal")
        assert np.allclose(ethane.xyz, moved.xyz, atol=1e-4)

    def test_large_serials(self):
        assert _decode_index("A0000", width=5) == 100000
        assert _decode_index(_encode_index(123456, 5), width=5) == 123456
        assert _decode_index("  42", width=4) == 42

    @pytest.mark.skipif(not has_rdkit, reason="RDKit is not installed")
    @pytest.mark.parametrize(
        "smiles",
        [
            "CCO",
            "c1ccccc1",
            "CC(=O)[O-]",
            "C[N+](C)(C)C",
            "FC(Cl)(Br)I",
            "CS(=O)(=O)O",
            "OP(=O)(O)O",
            "CC#N",
        ],
    )
    def test_round_trip_box_of_molecules(self, smiles):
        from rdkit import Chem

        def fragment_smiles(compound):
            mol = compound.to_rdkit()
            Chem.SanitizeMol(mol)
            fragments = Chem.GetMolFrags(mol, asMols=True)
            return sorted(Chem.MolToSmiles(Chem.RemoveHs(f)) for f in fragments)

        molecule = mb.load(smiles, smiles=True, backend="rdkit", seed=1)
        box = mb.Compound()
        for i in range(3):
            copy = mb.clone(molecule)
            copy.translate([1.0 * i, 0, 0])
            box.add(copy)
        box.save("first.pdb")
        loaded = mb.load("first.pdb", backend="internal")
        loaded.save("second.pdb")

        with open("first.pdb") as first, open("second.pdb") as second:
            assert first.read() == second.read()
        assert (loaded.n_particles, loaded.n_bonds) == (box.n_particles, box.n_bonds)
        assert [p.element for p in loaded.particles()] == [
            p.element for p in box.particles()
        ]
        assert [p.formal_charge or 0 for p in loaded.particles()] == [
            p.formal_charge or 0 for p in box.particles()
        ]
        assert np.allclose(loaded.xyz, box.xyz, atol=1e-4)
        expected = Chem.MolToSmiles(Chem.MolFromSmiles(smiles))
        assert fragment_smiles(loaded) == fragment_smiles(box) == [expected] * 3

    def test_round_trip_with_ports(self, ch2):
        ch2.save("ports.pdb", include_ports=True)
        port_lines = [
            line for line in _records("ports.pdb", "HETATM") if line[17:20] == "PRT"
        ]
        assert {line[76:78] for line in port_lines} == {"EP"}

        loaded = mb.load("ports.pdb", backend="internal")
        written = list(ch2.particles(include_ports=True))
        assert loaded.n_particles == len(written)
        assert np.allclose(loaded.xyz, [p.pos for p in written], atol=1e-4)
        ports = [p for p in loaded.particles() if p.name.startswith("VS")]
        assert len(ports) == len(port_lines)
        assert all(p.element is None for p in ports)

        loaded.save("ports_again.pdb")
        with open("ports.pdb") as first, open("ports_again.pdb") as second:
            assert first.read() == second.read()

    def test_round_trip_bead_chain(self):
        # a coarse-grained chain, one residue per bead, longer than the
        # 99 beads one residue can name uniquely
        chain = straight_line(spacing=0.1, N=120).to_compound()
        chain.save("chain.pdb", residues=["_A"])
        atoms = _records("chain.pdb", "HETATM")
        assert {line[76:78] for line in atoms} == {"EP"}
        assert [int(line[22:26]) for line in atoms] == list(range(1, 121))

        loaded = mb.load("chain.pdb", backend="internal")
        assert loaded.n_particles == 120 and loaded.n_bonds == 119
        assert all(p.element is None for p in loaded.particles())

        loaded.save("chain_again.pdb", residues=["_A"])
        with open("chain.pdb") as first, open("chain_again.pdb") as second:
            assert first.read() == second.read()

    def test_placeholder_cryst1_is_no_box(self, ethane):
        # the CRYST1 record of structures not determined by crystallography
        ethane.save("ethane.pdb")
        with open("ethane.pdb") as f:
            lines = f.readlines()
        cryst1 = (
            "CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1           1\n"
        )
        with open("em.pdb", "w") as f:
            f.writelines([cryst1, *lines])
        assert mb.load("em.pdb", backend="internal").box is None

    def test_conect_after_models(self, ethane):
        ethane.save("ethane.pdb")
        atoms = _records("ethane.pdb", "HETATM")
        conect = _records("ethane.pdb", "CONECT")
        model = ["MODEL        1\n", *atoms, "ENDMDL\n"]
        second_model = ["MODEL        2\n", *atoms, "ENDMDL\n"]
        for name, models in (("one.pdb", model), ("two.pdb", model + second_model)):
            with open(name, "w") as f:
                f.writelines(models + conect + ["END\n"])
            loaded = mb.load(name, backend="internal")
            assert (loaded.n_particles, loaded.n_bonds) == (8, 7)

    @pytest.mark.parametrize(
        "text, charge",
        [("1-", -1), ("2+", 2), ("+1", 1), ("-1", -1), ("0", 0), ("  ", None)],
    )
    def test_charge_column(self, text, charge):
        assert _parse_charge(text) == charge

    def test_unreadable_charge_warns(self, caplog):
        assert _parse_charge("1") is None
        assert "is not read" in caplog.text

    def test_blank_element_is_not_guessed(self):
        with open("bead.pdb", "w") as f:
            f.write(
                "HETATM    1  VS1 PRT     1       0.000   0.000   0.000"
                "  1.00  0.00\nEND\n"
            )
        (particle,) = mb.load("bead.pdb", backend="internal").particles()
        assert particle.element is None
