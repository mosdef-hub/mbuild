import itertools
import string

import numpy as np
import pytest

import mbuild as mb
from mbuild.exceptions import MBuildError
from mbuild.formats.mmcif import read_mmcif, write_mmcif
from mbuild.path import straight_line
from mbuild.tests.base_test import BaseTest
from mbuild.utils.io import get_fn, has_openmm, has_rdkit

ATOM_SITE_ITEMS = [
    "group_PDB",
    "id",
    "type_symbol",
    "label_atom_id",
    "label_alt_id",
    "label_comp_id",
    "label_asym_id",
    "label_seq_id",
    "pdbx_PDB_ins_code",
    "Cartn_x",
    "Cartn_y",
    "Cartn_z",
    "pdbx_formal_charge",
    "auth_seq_id",
    "auth_asym_id",
    "pdbx_PDB_model_num",
]


def _write_mmcif(filename, atoms, extra=""):
    """Write a PDBx/mmCIF file with one _atom_site row per tuple in atoms.

    Each tuple holds the items of ATOM_SITE_ITEMS after group_PDB and id.
    """
    lines = ["data_test", "loop_"]
    lines += [f"_atom_site.{item}" for item in ATOM_SITE_ITEMS]
    for serial, atom in enumerate(atoms, start=1):
        lines.append(" ".join(["HETATM", str(serial), *map(str, atom)]))
    with open(filename, "w") as f:
        f.write("\n".join(lines) + "\n" + extra)


# Acetate, residue ACT 52 (label_seq_id 1) in chain B, with a charged oxygen
ACETATE = [
    ("C", "C1", ".", "ACT", "A", 1, "?", 0.0, 0.0, 0.0, "?", 52, "B", 1),
    ("C", "C2", ".", "ACT", "A", 1, "?", 1.5, 0.0, 0.0, "?", 52, "B", 1),
    ("O", "O1", ".", "ACT", "A", 1, "?", 2.2, 1.0, 0.0, 0, 52, "B", 1),
    ("O", "O2", ".", "ACT", "A", 1, "?", 2.2, -1.0, 0.0, -1, 52, "B", 1),
]


def _rewrite(compound, name="first.cif", **kwargs):
    """Write, read and write again; return the loaded Compound."""
    compound.save(name, **kwargs)
    loaded = mb.load(name, backend="internal")
    loaded.save("second.cif", **kwargs)
    with open(name) as first, open("second.cif") as second:
        assert first.read() == second.read()
    return loaded


def _chain(residues, chain_id=None):
    chain = mb.Compound(residues)
    chain.chain_id = chain_id
    return chain


def _monomer(name, x, y=0.0):
    monomer = mb.Compound(
        [mb.Particle(name="C", element="C", pos=[x, y, 0])], name=name
    )
    return monomer


def _polymer(n, y):
    monomers = [_monomer("EO", 0.15 * i, y) for i in range(n)]
    polymer = mb.Compound(monomers, name="PEG")
    for a, b in itertools.pairwise(monomers):
        polymer.add_bond((a[0], b[0]), bond_order=1.0)
    return polymer


def _bond_orders(compound):
    return {
        tuple(sorted((a.name, b.name))): data["bond_order"]
        for a, b, data in compound.bonds(return_bond_order=True)
    }


class TestMMCIF(BaseTest):
    def test_atoms_and_residue(self):
        _write_mmcif("acetate.cif", ACETATE)
        acetate = mb.load("acetate.cif", backend="internal")
        (residue,) = acetate.children
        assert residue.name == "ACT"
        # auth_seq_id and auth_asym_id, as in a PDB file, not label_seq_id
        assert residue.residue_number == 52
        assert acetate.chain_id == "B"
        assert residue.insertion_code is None
        assert [p.name for p in residue.particles()] == ["C1", "C2", "O1", "O2"]
        assert [p.element.symbol for p in residue.particles()] == ["C", "C", "O", "O"]
        assert [p.formal_charge for p in residue.particles()] == [None, None, 0, -1]
        assert np.allclose(residue[1].pos, [0.15, 0, 0])
        assert acetate.box is None

    @pytest.mark.parametrize("extension", [".mmcif", ".pdbx"])
    def test_extensions_read_by_default(self, extension):
        _write_mmcif(f"acetate{extension}", ACETATE)
        acetate = mb.load(f"acetate{extension}")
        assert acetate.children[0].residue_number == 52

    def test_label_ids_when_auth_ids_are_missing(self):
        atoms = [atom[:-3] + ("?", "?", 1) for atom in ACETATE]
        _write_mmcif("label.cif", atoms)
        acetate = read_mmcif("label.cif")
        assert acetate.chain_id == "A"
        assert acetate.children[0].residue_number == 1

    def test_one_atom(self):
        # a category with one row is written without a loop
        with open("argon.cif", "w") as f:
            f.write(
                "data_argon\n_atom_site.id 1\n_atom_site.type_symbol AR\n"
                "_atom_site.label_atom_id AR\n_atom_site.label_comp_id AR\n"
                "_atom_site.auth_seq_id 1\n_atom_site.auth_asym_id A\n"
                "_atom_site.Cartn_x 1.0\n_atom_site.Cartn_y 2.0\n"
                "_atom_site.Cartn_z 3.0\n"
            )
        (argon,) = read_mmcif("argon.cif").particles()
        assert argon.element.symbol == "Ar"
        assert np.allclose(argon.pos, [0.1, 0.2, 0.3])

    def test_unknown_element_and_charge(self, caplog):
        atoms = [("?", "X1", ".", "UNK", "A", 1, "?", 0, 0, 0, "1+", 1, "A", 1)]
        _write_mmcif("unknown.cif", atoms)
        (particle,) = read_mmcif("unknown.cif").particles()
        assert particle.element is None
        assert particle.formal_charge is None
        assert "is not read" in caplog.text

    def test_chains_and_insertion_codes(self):
        atoms = [
            ("C", "C1", ".", "LIG", "A", 1, "?", 0, 0, 0, "?", 7, "AB", 1),
            ("C", "C1", ".", "LIG", "A", 2, "A", 1, 0, 0, "?", 7, "AB", 1),
            ("O", "O", ".", "HOH", "B", ".", "?", 2, 0, 0, "?", 101, "AB", 1),
            ("C", "C1", ".", "LIG", "C", 1, "?", 3, 0, 0, "?", 7, "CD", 1),
        ]
        _write_mmcif("chains.cif", atoms)
        compound = read_mmcif("chains.cif")
        # a new chain where auth_asym_id or label_asym_id changes, as in OpenMM
        assert [chain.chain_id for chain in compound.children] == ["AB", "AB", "CD"]
        residues = [r for chain in compound.children for r in chain.children]
        assert [(r.residue_number, r.insertion_code) for r in residues] == [
            (7, None),
            (7, "A"),
            (101, None),
            (7, None),
        ]

    def test_first_model_only(self):
        second_model = [atom[:-1] + (2,) for atom in ACETATE]
        _write_mmcif("models.cif", ACETATE + second_model)
        assert read_mmcif("models.cif").n_particles == 4

    def test_first_alt_loc(self, caplog):
        atoms = [
            ("C", "C1", "A", "LIG", "A", 1, "?", 0, 0, 0, "?", 1, "A", 1),
            ("C", "C1", "B", "LIG", "A", 1, "?", 1, 0, 0, "?", 1, "A", 1),
        ]
        _write_mmcif("alt.cif", atoms)
        (particle,) = read_mmcif("alt.cif").particles()
        assert np.allclose(particle.pos, 0)
        assert "first alternate location" in caplog.text

    def test_box_from_cell(self):
        cell = (
            "_cell.length_a 113.964\n_cell.length_b 53.450\n"
            "_cell.length_c 45.029(3)\n_cell.angle_alpha 90.000\n"
            "_cell.angle_beta 101.830\n_cell.angle_gamma ?\n"
        )
        _write_mmcif("cell.cif", ACETATE, extra=cell)
        box = read_mmcif("cell.cif").box
        assert np.allclose(box.lengths, [11.3964, 5.345, 4.5029])
        assert np.allclose(box.angles, [90, 101.83, 90])

    def test_placeholder_cell_is_no_box(self):
        # the cell given to structures not determined by crystallography
        cell = (
            "_cell.length_a 1.000\n_cell.length_b 1.000\n_cell.length_c 1.000\n"
            "_cell.angle_alpha 90.00\n_cell.angle_beta 90.00\n"
            "_cell.angle_gamma 90.00\n"
        )
        _write_mmcif("em.cif", ACETATE, extra=cell)
        assert read_mmcif("em.cif").box is None

    def test_bonds_from_chem_comp_bond(self):
        bonds = (
            "loop_\n_chem_comp_bond.comp_id\n_chem_comp_bond.atom_id_1\n"
            "_chem_comp_bond.atom_id_2\n_chem_comp_bond.value_order\n"
            "ACT C1 C2 SING\nACT C2 O1 DOUB\nACT C2 O2 ?\n"
            "ACT C2 OXT SING\n"
        )
        two_acetates = ACETATE + [atom[:-3] + (53, "B", 1) for atom in ACETATE]
        _write_mmcif("acetate.cif", two_acetates, extra=bonds)
        acetates = read_mmcif("acetate.cif")
        # the bonds of ACT are added to both residues; OXT is not in the file
        for residue in acetates.children:
            assert _bond_orders(residue) == {
                ("C1", "C2"): 1.0,
                ("C2", "O1"): 2.0,
                ("C2", "O2"): 1.0,
            }
        assert acetates.n_bonds == 6

    def test_chem_comp_bond_matched_by_label_names(self):
        # author names (auth_*) that differ from the names _chem_comp_bond uses
        with open("author_names.cif", "w") as f:
            f.write(
                "data_test\nloop_\n_atom_site.id\n_atom_site.type_symbol\n"
                "_atom_site.label_atom_id\n_atom_site.label_comp_id\n"
                "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
                "_atom_site.auth_seq_id\n_atom_site.auth_asym_id\n"
                "_atom_site.auth_comp_id\n_atom_site.auth_atom_id\n"
                "1 C C1 ACT 0.0 0.0 0.0 52 B ACE CA\n"
                "2 C C2 ACT 1.5 0.0 0.0 52 B ACE CB\n"
                "3 O O1 ACT 2.2 1.0 0.0 52 B ACE OA\n"
                "4 O O2 ACT 2.2 -1.0 0.0 52 B ACE OB\n"
                "loop_\n_chem_comp_bond.comp_id\n_chem_comp_bond.atom_id_1\n"
                "_chem_comp_bond.atom_id_2\n_chem_comp_bond.value_order\n"
                "ACT C1 C2 SING\nACT C2 O1 DOUB\nACT C2 O2 SING\n"
            )
        acetate = read_mmcif("author_names.cif")
        # particles keep the author names, as in OpenMM and gemmi
        assert acetate.children[0].name == "ACE"
        assert [p.name for p in acetate.particles()] == ["CA", "CB", "OA", "OB"]
        assert _bond_orders(acetate) == {
            ("CA", "CB"): 1.0,
            ("CB", "OA"): 2.0,
            ("CB", "OB"): 1.0,
        }

    def test_bonds_from_struct_conn(self, caplog):
        atoms = [
            ("S", "SG", ".", "CYS", "A", 1, "?", 0, 0, 0, "?", 22, "A", 1),
            ("S", "SG", ".", "CYS", "A", 2, "?", 2, 0, 0, "?", 96, "A", 1),
            ("C", "C1", ".", "LIG", "B", ".", "?", 4, 0, 0, "?", 301, "A", 1),
            ("C", "C2", ".", "LIG", "B", ".", "?", 5, 0, 0, "?", 301, "A", 1),
            ("O", "O", ".", "HOH", "C", ".", "?", 6, 0, 0, "?", 401, "A", 1),
        ]
        connections = (
            "loop_\n_struct_conn.id\n_struct_conn.conn_type_id\n"
            "_struct_conn.ptnr1_label_asym_id\n_struct_conn.ptnr1_label_comp_id\n"
            "_struct_conn.ptnr1_label_seq_id\n_struct_conn.ptnr1_label_atom_id\n"
            "_struct_conn.ptnr1_auth_asym_id\n_struct_conn.ptnr1_auth_seq_id\n"
            "_struct_conn.ptnr2_label_asym_id\n_struct_conn.ptnr2_label_comp_id\n"
            "_struct_conn.ptnr2_label_seq_id\n_struct_conn.ptnr2_label_atom_id\n"
            "_struct_conn.ptnr2_auth_asym_id\n_struct_conn.ptnr2_auth_seq_id\n"
            "_struct_conn.pdbx_value_order\n"
            "disulf1 disulf A CYS 1 SG A 22 A CYS 2 SG A 96 ?\n"
            "covale1 covale B LIG . C1 A 301 B LIG . C2 A 301 doub\n"
            "hydrog1 hydrog B LIG . C1 A 301 C HOH . O A 401 ?\n"
            "covale2 covale A CYS 1 SG A 22 A CYS 3 SG A 97 ?\n"
        )
        _write_mmcif("conn.cif", atoms, extra=connections)
        compound = read_mmcif("conn.cif")
        assert _bond_orders(compound) == {("SG", "SG"): 1.0, ("C1", "C2"): 2.0}
        assert "'covale2' in _struct_conn is not read" in caplog.text

    def test_struct_conn_with_label_ids_only(self):
        # OpenMM writes _struct_conn with label IDs only
        atoms = [
            ("C", "C1", ".", "LIG", "A", 1, "?", 0, 0, 0, "?", 52, "B", 1),
            ("C", "C1", ".", "LIG", "A", 2, "?", 1, 0, 0, "?", 53, "B", 1),
        ]
        connections = (
            "loop_\n_struct_conn.id\n_struct_conn.conn_type_id\n"
            "_struct_conn.ptnr1_label_asym_id\n_struct_conn.ptnr1_label_comp_id\n"
            "_struct_conn.ptnr1_label_seq_id\n_struct_conn.ptnr1_label_atom_id\n"
            "_struct_conn.ptnr2_label_asym_id\n_struct_conn.ptnr2_label_comp_id\n"
            "_struct_conn.ptnr2_label_seq_id\n_struct_conn.ptnr2_label_atom_id\n"
            "bond1 covale A LIG 1 C1 A LIG 2 C1\n"
        )
        _write_mmcif("label_conn.cif", atoms, extra=connections)
        assert read_mmcif("label_conn.cif").n_bonds == 1

    def test_crystal_cif_raises(self):
        with pytest.raises(MBuildError, match="load_cif"):
            read_mmcif(get_fn("LaCl3.cif"))

    def test_coords_only(self):
        _write_mmcif("acetate.cif", ACETATE)
        acetate = read_mmcif("acetate.cif")
        shifted = [atom[:7] + (atom[7] + 1.0,) + atom[8:] for atom in ACETATE]
        _write_mmcif("shifted.cif", shifted)
        mb.load("shifted.cif", compound=acetate, coords_only=True, backend="internal")
        assert np.allclose(acetate[0].pos, [0.1, 0, 0])

    def test_same_structure_as_pdb(self):
        from_pdb = mb.load(get_fn("6m03.pdb"), backend="internal")
        from_cif = mb.load(get_fn("6m03.cif"), backend="internal")
        assert [chain.chain_id for chain in from_cif.children] == [
            chain.chain_id for chain in from_pdb.children
        ]

        def atoms(compound):
            return [
                (
                    p.name,
                    p.element,
                    p.parent.name,
                    p.parent.residue_number,
                    p.parent.insertion_code,
                )
                for p in compound.particles()
            ]

        assert atoms(from_cif) == atoms(from_pdb)
        assert np.allclose(from_cif.xyz, from_pdb.xyz)
        assert np.allclose(from_cif.box.lengths, from_pdb.box.lengths)
        assert np.allclose(from_cif.box.angles, from_pdb.box.angles)
        # the bonds within each residue, from _chem_comp_bond
        assert from_cif.n_bonds > 2000
        assert all(a.parent is b.parent for a, b in from_cif.bonds())

    def test_more_residues_and_chains_than_pdb_allows(self):
        # 70 chains with two-letter IDs and 10,080 residues: PDB files have
        # one-letter chain IDs and four-digit residue numbers
        chain_ids = [a + b for a in string.ascii_uppercase for b in "ABC"][:70]
        atoms = []
        for x, chain_id in enumerate(chain_ids):
            for y in range(144):
                number = len(atoms) + 1
                atoms.append(
                    ("C", "C1", ".", "LIG", chain_id, ".", "?", x, y, 0)
                    + ("?", number, chain_id, 1)
                )
        _write_mmcif("big.cif", atoms)
        compound = read_mmcif("big.cif")
        assert len(chain_ids) == 70
        assert [chain.chain_id for chain in compound.children] == chain_ids
        numbers = [r.residue_number for c in compound.children for r in c.children]
        assert numbers == list(range(1, 10081))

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
        box.box = mb.Box([3.0, 2.0, 2.0])
        loaded = _rewrite(box)
        assert (loaded.n_particles, loaded.n_bonds) == (box.n_particles, box.n_bonds)
        assert [p.element for p in loaded.particles()] == [
            p.element for p in box.particles()
        ]
        assert [p.formal_charge or 0 for p in loaded.particles()] == [
            p.formal_charge or 0 for p in box.particles()
        ]
        assert np.allclose(loaded.xyz, box.xyz, atol=1e-4)
        assert np.allclose(loaded.box.lengths, [3.0, 2.0, 2.0])
        expected = Chem.MolToSmiles(Chem.MolFromSmiles(smiles))
        assert fragment_smiles(loaded) == fragment_smiles(box) == [expected] * 3

    def test_round_trip_protein(self):
        protein = mb.load(get_fn("6m03.cif"), backend="internal")
        loaded = _rewrite(protein)
        assert [c.chain_id for c in loaded.children] == ["A", "A"]
        assert _bond_orders(loaded) == _bond_orders(protein)
        assert np.allclose(loaded.xyz, protein.xyz)

    def test_round_trip_with_ports(self, ch2):
        # bonds with no order are written as "?" and read back as single
        for *_, data in ch2.bonds(return_bond_order=True):
            data["bond_order"] = 1.0
        loaded = _rewrite(ch2, include_ports=True)
        ports = [p for p in loaded.particles() if p.name.startswith("VS")]
        assert len(ports) == len(list(ch2.particles(include_ports=True))) - 3
        assert all(p.element is None for p in ports)

    def test_round_trip_bead_chain(self):
        # _A must be quoted, since CIF values starting with _ are item names
        chain = straight_line(spacing=0.1, N=120).to_compound()
        loaded = _rewrite(chain, residues=["_A"])
        assert {p.name for p in loaded.particles()} == {"_A"}
        assert all(p.element is None for p in loaded.particles())
        assert loaded.n_bonds == 119

    def test_names_that_need_quotes(self):
        names = ["_A", "O5'", "N A"]
        residue = mb.Compound(
            [
                mb.Particle(name=name, element="C", pos=[0.2 * i, 0, 0])
                for i, name in enumerate(names)
            ],
            name="data_X",
        )
        residue.residue_number = 1
        loaded = _rewrite(_chain([residue], "A"))
        assert loaded.children[0].name == "data_X"
        assert [p.name for p in loaded.particles()] == names

    def test_generated_chains(self, caplog):
        protein = _chain([_monomer("ALA", 0.0), _monomer("GLY", 0.15)], "A")
        waters = [_monomer("HOH", 0.3 * i, 1.0) for i in range(3)]
        ions = [_monomer("NA", 0.3 * i, 2.0) for i in range(2)]
        system = mb.Compound(
            [protein, _polymer(5, 3.0), *waters[:2], _polymer(4, 4.0), waters[2]] + ions
        )
        loaded = _rewrite(system, residues=["ALA", "GLY", "EO", "HOH", "NA"])
        # each polymer its own chain, then one chain per residue name
        chains = [(c.chain_id, [r.name for r in c.children]) for c in loaded.children]
        assert chains == [
            ("A", ["ALA", "GLY"]),
            ("B", ["EO"] * 5),
            ("C", ["HOH"] * 3),
            ("D", ["EO"] * 4),
            ("E", ["NA"] * 2),
        ]
        assert "were given new chains ['B', 'C', 'D', 'E']" in caplog.text

    def test_chains_with_the_same_id_stay_separate(self):
        # label_asym_id must differ, or readers merge the two chains
        system = mb.Compound(
            [
                _chain([_monomer("ALA", 0.0)], "A"),
                _chain([_monomer("HOH", 0.5)], "A"),
            ]
        )
        loaded = _rewrite(system, residues=["ALA", "HOH"])
        assert [c.chain_id for c in loaded.children] == ["A", "A"]

    def test_bonds_written_once(self):
        # same bonds in every EO residue: _chem_comp_bond; the bonds between
        # residues: _struct_conn
        monomers = []
        for i in range(3):
            monomer = mb.Compound(name="EO")
            carbon = mb.Particle(name="C", element="C", pos=[0.3 * i, 0, 0])
            oxygen = mb.Particle(name="O", element="O", pos=[0.3 * i + 0.14, 0, 0])
            monomer.add([carbon, oxygen])
            monomer.add_bond((carbon, oxygen), bond_order=2.0)
            monomers.append(monomer)
        polymer = _chain(monomers, "A")
        for a, b in itertools.pairwise(monomers):
            polymer.add_bond((a[1], b[0]), bond_order=1.0)
        write_mmcif(polymer, "bonds.cif", residues=["EO"])
        with open("bonds.cif") as f:
            text = f.read()
        assert "EO C O doub" in text
        assert text.count(" covale ") == 2
        orders = [
            data["bond_order"]
            for *_, data in read_mmcif("bonds.cif").bonds(return_bond_order=True)
        ]
        assert sorted(orders) == [1.0, 1.0, 2.0, 2.0, 2.0]

    def test_write_more_residues_and_chains_than_pdb_allows(self):
        chain_ids = [a + b for a in string.ascii_uppercase for b in "ABC"][:70]
        chains = []
        for x, chain_id in enumerate(chain_ids):
            residues = []
            for y in range(144):
                residue = _monomer("LIG", 0.5 * x, 0.5 * y)
                residue.residue_number = x * 144 + y + 1
                residues.append(residue)
            chains.append(_chain(residues, chain_id))
        loaded = _rewrite(mb.Compound(chains), name="big.cif")
        assert [c.chain_id for c in loaded.children] == chain_ids
        numbers = [r.residue_number for c in loaded.children for r in c.children]
        assert numbers == list(range(1, 10081))

    @pytest.mark.parametrize("extension", [".cif", ".mmcif", ".pdbx"])
    def test_save_extensions(self, extension):
        _rewrite(_chain([_monomer("LIG", 0.0)], "A"), name=f"lig{extension}")

    @pytest.mark.skipif(not has_openmm, reason="OpenMM is not installed")
    def test_openmm_reads_every_bond(self):
        from openmm.app import PDBxFile

        system = mb.Compound(
            [_polymer(5, 0.0), _polymer(3, 1.0), _monomer("NA", 0, 2.0)]
        )
        system.save("system.cif", residues=["EO", "NA"])
        topology = PDBxFile("system.cif").topology
        assert topology.getNumAtoms() == system.n_particles
        assert topology.getNumBonds() == system.n_bonds
