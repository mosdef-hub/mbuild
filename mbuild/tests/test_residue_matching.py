import pytest

import mbuild as mb
from mbuild.exceptions import MBuildError
from mbuild.formats.ccd import (
    AtomTemplate,
    BondTemplate,
    CCDLibrary,
    ResidueTemplate,
)
from mbuild.formats.mmcif import read_mmcif
from mbuild.formats.pdb import read_pdb
from mbuild.tests.base_test import BaseTest
from mbuild.utils.io import has_pycifrw, has_rdkit


def _pdb_line(
    serial,
    name,
    resname,
    chain,
    resnum,
    x,
    y,
    z,
    element="",
    icode=" ",
    record="ATOM",
):
    name_field = f"{name:<4s}" if len(name) == 4 else f" {name:<3s}"
    return (
        f"{record:<6s}{serial:5d} {name_field} {resname:>3s} {chain:1s}"
        f"{resnum:4d}{icode:1s}   {x:8.3f}{y:8.3f}{z:8.3f}"
        f"  1.00  0.00          {element:>2s}  \n"
    )


# Zwitterionic protonated ALA (1) - GLY (2) dipeptide in chain A (Angstroms)
ALA_GLY_ATOMS = [
    # ALA 1 (N-terminal NH3+, missing OXT/HXT -> peptide bond to GLY 2)
    (1, "N", "ALA", "A", 1, 0.000, 0.000, 0.000, "N"),
    (2, "H", "ALA", "A", 1, -0.500, 0.800, 0.000, "H"),
    (3, "H2", "ALA", "A", 1, -0.500, -0.400, 0.700, "H"),
    (4, "H3", "ALA", "A", 1, -0.500, -0.400, -0.700, "H"),
    (5, "CA", "ALA", "A", 1, 1.460, 0.000, 0.000, "C"),
    (6, "HA", "ALA", "A", 1, 1.820, -0.510, 0.890, "H"),
    (7, "CB", "ALA", "A", 1, 2.000, 1.420, 0.000, "C"),
    (8, "HB1", "ALA", "A", 1, 1.650, 1.950, 0.880, "H"),
    (9, "HB2", "ALA", "A", 1, 1.650, 1.950, -0.880, "H"),
    (10, "HB3", "ALA", "A", 1, 3.090, 1.420, 0.000, "H"),
    (11, "C", "ALA", "A", 1, 2.000, -0.770, -1.200, "C"),
    (12, "O", "ALA", "A", 1, 1.400, -1.780, -1.550, "O"),
    # GLY 2 (C-terminal COO-, missing H2 -> peptide bond from ALA 1)
    (13, "N", "GLY", "A", 2, 3.130, -0.320, -1.750, "N"),
    (14, "H", "GLY", "A", 2, 3.550, 0.480, -1.300, "H"),
    (15, "CA", "GLY", "A", 2, 3.760, -0.950, -2.900, "C"),
    (16, "HA2", "GLY", "A", 2, 3.300, -1.920, -3.100, "H"),
    (17, "HA3", "GLY", "A", 2, 3.600, -0.300, -3.760, "H"),
    (18, "C", "GLY", "A", 2, 5.250, -1.100, -2.680, "C"),
    (19, "O", "GLY", "A", 2, 5.750, -2.230, -2.600, "O"),
    (20, "OXT", "GLY", "A", 2, 5.900, -0.050, -2.550, "O"),
]


def _write_ala_gly_pdb(path, atoms=ALA_GLY_ATOMS, extra_lines=()):
    with open(path, "w") as f:
        f.writelines(_pdb_line(*row) for row in atoms)
        f.writelines(extra_lines)
        f.write("END\n")


def _bond_map(compound):
    return {
        tuple(sorted((f"{a.parent.name}:{a.name}", f"{b.parent.name}:{b.name}"))): data[
            "bond_order"
        ]
        for a, b, data in compound.bonds(return_bond_order=True)
    }


@pytest.mark.skipif(not has_pycifrw, reason="pycifrw is not installed")
class TestResiduePerception(BaseTest):
    def test_pdb_dipeptide_bonds_and_charges(self, tmp_path):
        pdb = tmp_path / "ala_gly.pdb"
        _write_ala_gly_pdb(pdb)

        unperceived = mb.load(str(pdb), backend="internal", perceive_residues=False)
        assert unperceived.n_bonds == 0
        assert all(p.formal_charge is None for p in unperceived.particles())

        perceived = mb.load(str(pdb), backend="internal", strict=True)
        assert perceived.n_particles == 20
        # 11 bonds in ALA + 7 bonds in GLY + 1 peptide bond = 19
        assert perceived.n_bonds == 19
        bonds = _bond_map(perceived)
        assert bonds[("ALA:C", "GLY:N")] == 1.0
        assert bonds[("ALA:C", "ALA:O")] == 2.0
        assert bonds[("GLY:C", "GLY:O")] == 2.0
        assert bonds[("GLY:C", "GLY:OXT")] == 1.0

        charges = {
            f"{p.parent.name}:{p.name}": p.formal_charge for p in perceived.particles()
        }
        assert charges["ALA:N"] == 1
        assert charges["GLY:OXT"] == -1
        assert sum(charges.values()) == 0

    def test_mmcif_dipeptide_without_chem_comp_bond(self, tmp_path):
        cif = tmp_path / "ala_gly.cif"
        lines = [
            "data_test",
            "loop_",
            "_atom_site.group_PDB",
            "_atom_site.id",
            "_atom_site.type_symbol",
            "_atom_site.label_atom_id",
            "_atom_site.label_alt_id",
            "_atom_site.label_comp_id",
            "_atom_site.label_asym_id",
            "_atom_site.label_seq_id",
            "_atom_site.pdbx_PDB_ins_code",
            "_atom_site.Cartn_x",
            "_atom_site.Cartn_y",
            "_atom_site.Cartn_z",
            "_atom_site.pdbx_formal_charge",
            "_atom_site.auth_seq_id",
            "_atom_site.auth_asym_id",
            "_atom_site.pdbx_PDB_model_num",
        ]
        for serial, name, resname, chain, resnum, x, y, z, elem in ALA_GLY_ATOMS:
            lines.append(
                f"ATOM {serial} {elem} {name} . {resname} {chain} {resnum} ? "
                f"{x:.3f} {y:.3f} {z:.3f} ? {resnum} {chain} 1"
            )
        cif.write_text("\n".join(lines) + "\n")

        perceived = read_mmcif(str(cif), strict=True)
        assert perceived.n_particles == 20
        assert perceived.n_bonds == 19
        bonds = _bond_map(perceived)
        assert bonds[("ALA:C", "GLY:N")] == 1.0
        assert bonds[("ALA:C", "ALA:O")] == 2.0
        assert sum(p.formal_charge or 0 for p in perceived.particles()) == 0

    def test_pdb_v2_glycine_synonym_collision(self, tmp_path):
        # PDB v2 names HA1 and HA2 on GLY collide on HA2 in first-pass lookup
        v2_atoms = [
            (
                s,
                "HA1"
                if (res == "GLY" and name == "HA2")
                else ("HA2" if (res == "GLY" and name == "HA3") else name),
                res,
                ch,
                num,
                x,
                y,
                z,
                el,
            )
            for s, name, res, ch, num, x, y, z, el in ALA_GLY_ATOMS
        ]
        pdb = tmp_path / "gly_v2.pdb"
        _write_ala_gly_pdb(pdb, atoms=v2_atoms)

        perceived = read_pdb(str(pdb), strict=True)
        assert perceived.n_bonds == 19
        assert _bond_map(perceived)[("ALA:C", "GLY:N")] == 1.0

    def test_generic_hydrogen_names_placed_by_geometry(self, tmp_path, caplog):
        # Rename GLY's HA2/HA3 to PyMOL-style H01/H02
        pymol_atoms = [
            (
                s,
                "H01"
                if (res == "GLY" and name == "HA2")
                else ("H02" if (res == "GLY" and name == "HA3") else name),
                res,
                ch,
                num,
                x,
                y,
                z,
                el,
            )
            for s, name, res, ch, num, x, y, z, el in ALA_GLY_ATOMS
        ]
        pdb = tmp_path / "pymol_h.pdb"
        _write_ala_gly_pdb(pdb, atoms=pymol_atoms)

        perceived = read_pdb(str(pdb), strict=True)
        assert perceived.n_bonds == 19
        gly_names = {p.name for p in perceived.children[1].particles()}
        assert {"HA2", "HA3"} <= gly_names
        assert "generically named hydrogen" in caplog.text

    def test_advisory_ter_keeps_peptide_bond(self, tmp_path):
        pdb = tmp_path / "advisory_ter.pdb"
        with open(pdb, "w") as f:
            f.writelines(_pdb_line(*row) for row in ALA_GLY_ATOMS[:12])
            f.write("TER      13      ALA A   1\n")
            f.writelines(_pdb_line(*row) for row in ALA_GLY_ATOMS[12:])
            f.write("END\n")

        perceived = read_pdb(str(pdb), strict=True)
        assert perceived.n_bonds == 19
        assert _bond_map(perceived)[("ALA:C", "GLY:N")] == 1.0

    def test_disulfide_bridge_via_conect(self, tmp_path):
        # Two free-standing CYS residues missing HG, joined by SG-SG CONECT
        cys_template = CCDLibrary()["CYS"][0]
        cys_atoms = [a for a in cys_template.atoms if a.name != "HG"]
        pdb = tmp_path / "disulfide.pdb"
        serial = 1
        sg_serials = []
        with open(pdb, "w") as f:
            for chain_idx, chain_id in enumerate(("A", "B")):
                for idx, atom in enumerate(cys_atoms):
                    if atom.name == "SG":
                        sg_serials.append(serial)
                    f.write(
                        _pdb_line(
                            serial,
                            atom.name,
                            "CYS",
                            chain_id,
                            1,
                            float(idx) * 0.5,
                            float(chain_idx) * 3.0,
                            0.0,
                            atom.element,
                        )
                    )
                    serial += 1
                f.write("TER\n")
            f.write(f"CONECT{sg_serials[0]:5d}{sg_serials[1]:5d}\n")
            f.write("END\n")

        perceived = read_pdb(str(pdb), strict=True)
        charges = [p.formal_charge for p in perceived.particles()]
        # Both bridged cysteines are neutral (SG charge 0, not thiolate -1)
        assert all(q == 0 for q in charges)
        sg_bonds = [
            (a, b, data["bond_order"])
            for a, b, data in perceived.bonds(return_bond_order=True)
            if a.name == "SG" and b.name == "SG"
        ]
        assert len(sg_bonds) == 1
        assert sg_bonds[0][2] == 1.0

    def test_unprotonated_residue_nonstrict_vs_strict(self, tmp_path):
        # Heavy-atom-only ALA (no hydrogens)
        heavy_ala = [row for row in ALA_GLY_ATOMS[:12] if row[8] != "H"]
        pdb = tmp_path / "heavy_ala.pdb"
        _write_ala_gly_pdb(pdb, atoms=heavy_ala)

        # Default non-strict mode leaves unprotonated residue untouched
        loaded = read_pdb(str(pdb))
        assert loaded.n_particles == len(heavy_ala)
        assert loaded.n_bonds == 0

        # Strict mode raises a helpful diagnostic
        with pytest.raises(MBuildError, match="Could not match residue A:ALA1"):
            read_pdb(str(pdb), strict=True)

    def test_unknown_residue_nonstrict_vs_strict(self, tmp_path):
        pdb = tmp_path / "lig.pdb"
        with open(pdb, "w") as f:
            f.write(
                _pdb_line(1, "C1", "LIG", "A", 1, 0.0, 0.0, 0.0, "C", record="HETATM")
            )
            f.write("END\n")

        loaded = read_pdb(str(pdb))
        assert loaded.n_particles == 1

        with pytest.raises(MBuildError, match="No CCD template found"):
            read_pdb(str(pdb), strict=True)

    @pytest.mark.skipif(not has_rdkit, reason="RDKit is not installed")
    def test_perceived_dipeptide_sanitizes_in_rdkit(self, tmp_path):
        from rdkit import Chem

        pdb = tmp_path / "ala_gly.pdb"
        _write_ala_gly_pdb(pdb)
        perceived = read_pdb(str(pdb), strict=True)
        mol = perceived.to_rdkit()
        for atom in mol.GetAtoms():
            atom.SetNoImplicit(True)
        Chem.SanitizeMol(mol)
        assert mol.GetNumAtoms() == 20
        assert mol.GetNumBonds() == 19
        assert Chem.GetFormalCharge(mol) == 0

    def test_mmcif_protein_followed_by_unnumbered_water(self, tmp_path):
        # HOH shares auth_asym_id="A" with protein but has a different
        # label_asym_id="B" and missing auth_seq_id/label_seq_id (resnum=None).
        cif = tmp_path / "protein_water.cif"
        lines = [
            "data_test",
            "loop_",
            "_atom_site.group_PDB",
            "_atom_site.id",
            "_atom_site.type_symbol",
            "_atom_site.label_atom_id",
            "_atom_site.label_alt_id",
            "_atom_site.label_comp_id",
            "_atom_site.label_asym_id",
            "_atom_site.label_seq_id",
            "_atom_site.pdbx_PDB_ins_code",
            "_atom_site.Cartn_x",
            "_atom_site.Cartn_y",
            "_atom_site.Cartn_z",
            "_atom_site.pdbx_formal_charge",
            "_atom_site.auth_seq_id",
            "_atom_site.auth_asym_id",
            "_atom_site.pdbx_PDB_model_num",
        ]
        for serial, name, resname, chain, resnum, x, y, z, elem in ALA_GLY_ATOMS:
            lines.append(
                f"ATOM {serial} {elem} {name} . {resname} {chain} {resnum} ? "
                f"{x:.3f} {y:.3f} {z:.3f} ? {resnum} {chain} 1"
            )
        lines.extend(
            [
                "HETATM 21 O O . HOH B . ? 10.000 0.000 0.000 ? ? A 1",
                "HETATM 22 H H1 . HOH B . ? 10.950 0.000 0.000 ? ? A 1",
                "HETATM 23 H H2 . HOH B . ? 9.750 0.920 0.000 ? ? A 1",
            ]
        )
        cif.write_text("\n".join(lines) + "\n")

        perceived = read_mmcif(str(cif), strict=True)
        # 19 peptide bonds + 2 O-H water bonds = 21
        assert perceived.n_particles == 23
        assert perceived.n_bonds == 21

    def test_missing_loop_gap_does_not_form_long_peptide_bond(self, tmp_path):
        # Shift GLY 2 by 15 A so C-N is far too long for a peptide bond
        gapped = [
            (s, name, res, ch, num, x + (15.0 if res == "GLY" else 0.0), y, z, el)
            for s, name, res, ch, num, x, y, z, el in ALA_GLY_ATOMS
        ]
        pdb = tmp_path / "gap.pdb"
        _write_ala_gly_pdb(pdb, atoms=gapped)

        # In non-strict mode, no bogus 15 A peptide bond is added
        loaded = read_pdb(str(pdb))
        assert ("ALA:C", "GLY:N") not in _bond_map(loaded)

    def test_blank_chain_id_not_merged_across_ter(self, tmp_path):
        pdb = tmp_path / "blank_ter.pdb"
        with open(pdb, "w") as f:
            f.writelines(
                _pdb_line(row[0], row[1], row[2], " ", *row[4:])
                for row in ALA_GLY_ATOMS[:12]
            )
            f.write("TER\n")
            f.writelines(
                _pdb_line(row[0], row[1], row[2], " ", *row[4:])
                for row in ALA_GLY_ATOMS[12:]
            )
            f.write("END\n")

        loaded = read_pdb(str(pdb))
        assert ("ALA:C", "GLY:N") not in _bond_map(loaded)

    def test_nucleic_acid_phosphodiester_linking(self, tmp_path):
        cif_dir = tmp_path / "ccd"
        cif_dir.mkdir()
        (cif_dir / "NUC.cif").write_text(
            "data_NUC\n"
            "_chem_comp.id NUC\n"
            "_chem_comp.name 'MINIMAL NUCLEOTIDE'\n"
            "_chem_comp.type 'RNA LINKING'\n"
            "loop_\n"
            "_chem_comp_atom.atom_id\n"
            "_chem_comp_atom.alt_atom_id\n"
            "_chem_comp_atom.type_symbol\n"
            "_chem_comp_atom.charge\n"
            "_chem_comp_atom.pdbx_leaving_atom_flag\n"
            "_chem_comp_atom.pdbx_aromatic_flag\n"
            "P P P 0 N N\n"
            "OP3 OP3 O 0 Y N\n"
            "HOP3 HOP3 H 0 Y N\n"
            "O5' O5' O 0 N N\n"
            "C3' C3' C 0 N N\n"
            "O3' O3' O 0 N N\n"
            "HO3' HO3' H 0 Y N\n"
            "loop_\n"
            "_chem_comp_bond.atom_id_1\n"
            "_chem_comp_bond.atom_id_2\n"
            "_chem_comp_bond.value_order\n"
            "P OP3 SING\n"
            "OP3 HOP3 SING\n"
            "P O5' SING\n"
            "O5' C3' SING\n"
            "C3' O3' SING\n"
            "O3' HO3' SING\n"
        )
        # Residue 1 keeps 5' OP3/HOP3 and loses 3' HO3'; residue 2 loses
        # 5' OP3/HOP3 and keeps 3' HO3'. O3'(1) to P(2) is 1.61 A.
        pdb = tmp_path / "dinucleotide.pdb"
        rows = [
            (1, "P", "NUC", "A", 1, 0.000, 0.000, 0.000, "P"),
            (2, "OP3", "NUC", "A", 1, -1.500, 0.000, 0.000, "O"),
            (3, "HOP3", "NUC", "A", 1, -2.400, 0.000, 0.000, "H"),
            (4, "O5'", "NUC", "A", 1, 1.500, 0.000, 0.000, "O"),
            (5, "C3'", "NUC", "A", 1, 2.900, 0.000, 0.000, "C"),
            (6, "O3'", "NUC", "A", 1, 4.300, 0.000, 0.000, "O"),
            (7, "P", "NUC", "A", 2, 5.910, 0.000, 0.000, "P"),
            (8, "O5'", "NUC", "A", 2, 7.410, 0.000, 0.000, "O"),
            (9, "C3'", "NUC", "A", 2, 8.810, 0.000, 0.000, "C"),
            (10, "O3'", "NUC", "A", 2, 10.210, 0.000, 0.000, "O"),
            (11, "HO3'", "NUC", "A", 2, 11.170, 0.000, 0.000, "H"),
        ]
        with open(pdb, "w") as f:
            f.writelines(_pdb_line(*row) for row in rows)
            f.write("END\n")

        library = CCDLibrary(paths=[cif_dir])
        loaded = read_pdb(str(pdb), ccd_library=library, strict=True)
        # Expect 5 intra-residue bonds in res 1 + 4 in res 2 + 1 O3'-P link.
        assert loaded.n_bonds == 10
        assert ("NUC:O3'", "NUC:P") in _bond_map(loaded)

    def test_different_polymer_classes_do_not_link(self, tmp_path):
        cif_dir = tmp_path / "ccd"
        cif_dir.mkdir()
        (cif_dir / "NUC.cif").write_text(
            "data_NUC\n"
            "_chem_comp.id NUC\n"
            "_chem_comp.name 'MINIMAL NUCLEOTIDE'\n"
            "_chem_comp.type 'RNA LINKING'\n"
            "loop_\n"
            "_chem_comp_atom.atom_id\n"
            "_chem_comp_atom.alt_atom_id\n"
            "_chem_comp_atom.type_symbol\n"
            "_chem_comp_atom.charge\n"
            "_chem_comp_atom.pdbx_leaving_atom_flag\n"
            "_chem_comp_atom.pdbx_aromatic_flag\n"
            "P P P 0 N N\n"
            "OP3 OP3 O 0 Y N\n"
            "HOP3 HOP3 H 0 Y N\n"
            "O3' O3' O 0 N N\n"
            "HO3' HO3' H 0 Y N\n"
            "loop_\n"
            "_chem_comp_bond.atom_id_1\n"
            "_chem_comp_bond.atom_id_2\n"
            "_chem_comp_bond.value_order\n"
            "P OP3 SING\n"
            "OP3 HOP3 SING\n"
            "P O3' SING\n"
            "O3' HO3' SING\n"
        )
        # Put a complete free ALA right next to a complete free NUC in chain A,
        # with ALA:C and NUC:P only 1.5 A apart. They must not link.
        pdb = tmp_path / "mixed.pdb"
        ala_rows = [
            *ALA_GLY_ATOMS[:12],
            (13, "OXT", "ALA", "A", 1, 3.600, 0.200, 0.000, "O"),
        ]
        nuc_rows = [
            (14, "P", "NUC", "A", 2, 3.800, 1.500, 0.000, "P"),
            (15, "OP3", "NUC", "A", 2, 5.300, 1.500, 0.000, "O"),
            (16, "HOP3", "NUC", "A", 2, 6.200, 1.500, 0.000, "H"),
            (17, "O3'", "NUC", "A", 2, 3.800, 3.000, 0.000, "O"),
            (18, "HO3'", "NUC", "A", 2, 3.800, 3.960, 0.000, "H"),
        ]
        with open(pdb, "w") as f:
            f.writelines(_pdb_line(*row) for row in ala_rows + nuc_rows)
            f.write("END\n")

        library = CCDLibrary(paths=[cif_dir])
        loaded = read_pdb(str(pdb), ccd_library=library, strict=True)
        assert ("ALA:C", "NUC:P") not in _bond_map(loaded)

    def test_cyclic_peptide_head_to_tail(self, tmp_path):
        # cyclo-(ALA-GLY-ALA): every residue loses both H2 and OXT/HXT, and
        # ALA(3):C sits 1.33 A from ALA(1):N with no CONECT lines.
        rows = [
            # ALA 1 (internal: N, H, CA, HA, CB, HB1-3, C, O)
            (1, "N", "ALA", "A", 1, 0.000, 0.000, 0.000, "N"),
            (2, "H", "ALA", "A", 1, -0.500, -0.870, 0.000, "H"),
            (3, "CA", "ALA", "A", 1, 1.460, 0.000, 0.000, "C"),
            (4, "HA", "ALA", "A", 1, 1.820, -0.500, 0.900, "H"),
            (5, "CB", "ALA", "A", 1, 2.000, -0.800, -1.200, "C"),
            (6, "HB1", "ALA", "A", 1, 1.600, -1.800, -1.200, "H"),
            (7, "HB2", "ALA", "A", 1, 3.090, -0.850, -1.150, "H"),
            (8, "HB3", "ALA", "A", 1, 1.700, -0.300, -2.120, "H"),
            (9, "C", "ALA", "A", 1, 2.000, 1.420, 0.000, "C"),
            (10, "O", "ALA", "A", 1, 3.220, 1.580, 0.000, "O"),
            # GLY 2 (internal: N, H, CA, HA2, HA3, C, O)
            (11, "N", "GLY", "A", 2, 1.150, 2.450, 0.000, "N"),
            (12, "H", "GLY", "A", 2, 0.150, 2.300, 0.000, "H"),
            (13, "CA", "GLY", "A", 2, 1.550, 3.850, 0.000, "C"),
            (14, "HA2", "GLY", "A", 2, 2.150, 4.100, 0.880, "H"),
            (15, "HA3", "GLY", "A", 2, 2.150, 4.100, -0.880, "H"),
            (16, "C", "GLY", "A", 2, 0.300, 4.700, 0.000, "C"),
            (17, "O", "GLY", "A", 2, 0.450, 5.920, 0.000, "O"),
            # ALA 3 (internal, C placed 1.33 A from ALA 1 N to close ring)
            (18, "N", "ALA", "A", 3, -0.900, 4.120, 0.000, "N"),
            (19, "H", "ALA", "A", 3, -0.950, 3.120, 0.000, "H"),
            (20, "CA", "ALA", "A", 3, -2.100, 2.500, 0.000, "C"),
            (21, "HA", "ALA", "A", 3, -2.500, 2.500, 1.000, "H"),
            (22, "CB", "ALA", "A", 3, -3.100, 2.800, -1.100, "C"),
            (23, "HB1", "ALA", "A", 3, -3.900, 2.100, -1.100, "H"),
            (24, "HB2", "ALA", "A", 3, -3.500, 3.800, -1.000, "H"),
            (25, "HB3", "ALA", "A", 3, -2.600, 2.700, -2.050, "H"),
            (26, "C", "ALA", "A", 3, -0.940, 0.940, 0.000, "C"),
            (27, "O", "ALA", "A", 3, -2.150, 0.700, 0.000, "O"),
        ]
        pdb = tmp_path / "cyclic_tripeptide.pdb"
        with open(pdb, "w") as f:
            f.writelines(_pdb_line(*row) for row in rows)
            f.write("END\n")

        loaded = read_pdb(str(pdb), strict=True)
        # 27 atoms in a single ring -> 27 bonds (3 peptide bonds + 24 intra).
        assert loaded.n_bonds == 27
        assert sum(p.formal_charge for p in loaded.particles()) == 0
        if has_rdkit:
            from rdkit import Chem

            mol = loaded.to_rdkit()
            for atom in mol.GetAtoms():
                atom.SetNoImplicit(True)
            Chem.SanitizeMol(mol)

    def test_custom_registered_peg_trimer(self, tmp_path):
        peg = ResidueTemplate(
            name="PEG",
            description="ETHYLENE GLYCOL REPEAT",
            atoms=(
                AtomTemplate("O1", "O"),
                AtomTemplate("HO1", "H", leaving=True),
                AtomTemplate("C1", "C"),
                AtomTemplate("H11", "H"),
                AtomTemplate("H12", "H"),
                AtomTemplate("C2", "C"),
                AtomTemplate("H21", "H"),
                AtomTemplate("H22", "H"),
                AtomTemplate("OH", "O", leaving=True),
                AtomTemplate("HO2", "H", leaving=True),
            ),
            bonds=(
                BondTemplate("O1", "HO1"),
                BondTemplate("O1", "C1"),
                BondTemplate("C1", "H11"),
                BondTemplate("C1", "H12"),
                BondTemplate("C1", "C2"),
                BondTemplate("C2", "H21"),
                BondTemplate("C2", "H22"),
                BondTemplate("C2", "OH"),
                BondTemplate("OH", "HO2"),
            ),
            linking="ether",
            head_link_atom="O1",
            tail_link_atom="C2",
        )
        lib = CCDLibrary()
        lib.register("PEG", peg)

        # Trimer HO-(CH2-CH2-O)3-H with C2-O1 bonds at 1.43 A, 0 CONECT.
        rows = [
            # PEG 1 (head terminal: keeps HO1, loses OH/HO2)
            (1, "HO1", "PEG", "A", 1, -0.960, 0.000, 0.000, "H"),
            (2, "O1", "PEG", "A", 1, 0.000, 0.000, 0.000, "O"),
            (3, "C1", "PEG", "A", 1, 1.430, 0.000, 0.000, "C"),
            (4, "H11", "PEG", "A", 1, 1.800, 0.900, 0.500, "H"),
            (5, "H12", "PEG", "A", 1, 1.800, -0.900, 0.500, "H"),
            (6, "C2", "PEG", "A", 1, 2.970, 0.000, 0.000, "C"),
            (7, "H21", "PEG", "A", 1, 3.300, 0.900, -0.500, "H"),
            (8, "H22", "PEG", "A", 1, 3.300, -0.900, -0.500, "H"),
            # PEG 2 (internal: loses HO1 and OH/HO2)
            (9, "O1", "PEG", "A", 2, 4.400, 0.000, 0.000, "O"),
            (10, "C1", "PEG", "A", 2, 5.830, 0.000, 0.000, "C"),
            (11, "H11", "PEG", "A", 2, 6.200, 0.900, 0.500, "H"),
            (12, "H12", "PEG", "A", 2, 6.200, -0.900, 0.500, "H"),
            (13, "C2", "PEG", "A", 2, 7.370, 0.000, 0.000, "C"),
            (14, "H21", "PEG", "A", 2, 7.700, 0.900, -0.500, "H"),
            (15, "H22", "PEG", "A", 2, 7.700, -0.900, -0.500, "H"),
            # PEG 3 (tail terminal: loses HO1, keeps OH/HO2)
            (16, "O1", "PEG", "A", 3, 8.800, 0.000, 0.000, "O"),
            (17, "C1", "PEG", "A", 3, 10.230, 0.000, 0.000, "C"),
            (18, "H11", "PEG", "A", 3, 10.600, 0.900, 0.500, "H"),
            (19, "H12", "PEG", "A", 3, 10.600, -0.900, 0.500, "H"),
            (20, "C2", "PEG", "A", 3, 11.770, 0.000, 0.000, "C"),
            (21, "H21", "PEG", "A", 3, 12.100, 0.900, -0.500, "H"),
            (22, "H22", "PEG", "A", 3, 12.100, -0.900, -0.500, "H"),
            (23, "OH", "PEG", "A", 3, 13.200, 0.000, 0.000, "O"),
            (24, "HO2", "PEG", "A", 3, 14.160, 0.000, 0.000, "H"),
        ]
        pdb = tmp_path / "peg3.pdb"
        with open(pdb, "w") as f:
            f.writelines(_pdb_line(*row) for row in rows)
            f.write("END\n")

        loaded = mb.load(str(pdb), backend="internal", ccd_library=lib, strict=True)
        # 24 atoms in a linear tree -> 23 bonds (21 intra + 2 C2-O1 links).
        assert loaded.n_bonds == 23
        assert ("PEG:C2", "PEG:O1") in _bond_map(loaded)
        if has_rdkit:
            from rdkit import Chem

            mol = loaded.to_rdkit()
            for atom in mol.GetAtoms():
                atom.SetNoImplicit(True)
            Chem.SanitizeMol(mol)

    def test_branched_three_arm_dendrimer_core(self, tmp_path):
        # 1,3,5-benzenetricarbonyl core (BTC) with 3 amide branch ports
        # (C7, C8, C9, each with leaving OH/HO) bonded via CONECT to 3
        # methylamine arms (ARM, leaving H2 on N).
        btc = ResidueTemplate(
            name="BTC",
            description="1,3,5-BENZENETRICARBONYL CORE",
            atoms=(
                AtomTemplate("C1", "C", aromatic=True),
                AtomTemplate("C2", "C", aromatic=True),
                AtomTemplate("H2", "H"),
                AtomTemplate("C3", "C", aromatic=True),
                AtomTemplate("C4", "C", aromatic=True),
                AtomTemplate("H4", "H"),
                AtomTemplate("C5", "C", aromatic=True),
                AtomTemplate("C6", "C", aromatic=True),
                AtomTemplate("H6", "H"),
                AtomTemplate("C7", "C"),
                AtomTemplate("O7", "O"),
                AtomTemplate("OX7", "O", leaving=True),
                AtomTemplate("C8", "C"),
                AtomTemplate("O8", "O"),
                AtomTemplate("OX8", "O", leaving=True),
                AtomTemplate("C9", "C"),
                AtomTemplate("O9", "O"),
                AtomTemplate("OX9", "O", leaving=True),
            ),
            bonds=(
                BondTemplate("C1", "C2", 2),
                BondTemplate("C2", "C3", 1),
                BondTemplate("C3", "C4", 2),
                BondTemplate("C4", "C5", 1),
                BondTemplate("C5", "C6", 2),
                BondTemplate("C6", "C1", 1),
                BondTemplate("C2", "H2", 1),
                BondTemplate("C4", "H4", 1),
                BondTemplate("C6", "H6", 1),
                BondTemplate("C1", "C7", 1),
                BondTemplate("C7", "O7", 2),
                BondTemplate("C7", "OX7", 1),
                BondTemplate("C3", "C8", 1),
                BondTemplate("C8", "O8", 2),
                BondTemplate("C8", "OX8", 1),
                BondTemplate("C5", "C9", 1),
                BondTemplate("C9", "O9", 2),
                BondTemplate("C9", "OX9", 1),
            ),
        )
        arm = ResidueTemplate(
            name="ARM",
            description="METHYLAMINE ARM",
            atoms=(
                AtomTemplate("N", "N"),
                AtomTemplate("H1", "H"),
                AtomTemplate("H2", "H", leaving=True),
                AtomTemplate("C", "C"),
                AtomTemplate("HC1", "H"),
                AtomTemplate("HC2", "H"),
                AtomTemplate("HC3", "H"),
            ),
            bonds=(
                BondTemplate("N", "H1", 1),
                BondTemplate("N", "H2", 1),
                BondTemplate("N", "C", 1),
                BondTemplate("C", "HC1", 1),
                BondTemplate("C", "HC2", 1),
                BondTemplate("C", "HC3", 1),
            ),
        )
        lib = CCDLibrary()
        lib.register("BTC", btc)
        lib.register("ARM", arm)

        # BTC 1 (15 atoms: OX7, OX8, OX9 left to bond to ARM 2, 3, 4)
        rows = [
            (1, "C1", "BTC", "A", 1, 1.40, 0.00, 0.00, "C"),
            (2, "C2", "BTC", "A", 1, 0.70, 1.21, 0.00, "C"),
            (3, "H2", "BTC", "A", 1, 1.20, 2.10, 0.00, "H"),
            (4, "C3", "BTC", "A", 1, -0.70, 1.21, 0.00, "C"),
            (5, "C4", "BTC", "A", 1, -1.40, 0.00, 0.00, "C"),
            (6, "H4", "BTC", "A", 1, -2.40, 0.00, 0.00, "H"),
            (7, "C5", "BTC", "A", 1, -0.70, -1.21, 0.00, "C"),
            (8, "C6", "BTC", "A", 1, 0.70, -1.21, 0.00, "C"),
            (9, "H6", "BTC", "A", 1, 1.20, -2.10, 0.00, "H"),
            (10, "C7", "BTC", "A", 1, 2.90, 0.00, 0.00, "C"),
            (11, "O7", "BTC", "A", 1, 3.50, 1.05, 0.00, "O"),
            (12, "C8", "BTC", "A", 1, -1.45, 2.51, 0.00, "C"),
            (13, "O8", "BTC", "A", 1, -2.65, 2.51, 0.00, "O"),
            (14, "C9", "BTC", "A", 1, -1.45, -2.51, 0.00, "C"),
            (15, "O9", "BTC", "A", 1, -0.85, -3.56, 0.00, "O"),
        ]
        # Three methylamine arms (each missing H2)
        arm_offsets = [(4.20, -0.50), (-0.80, 3.80), (-2.80, -2.50)]
        serial = 16
        arm_n_serials = []
        for idx, (ox, oy) in enumerate(arm_offsets, start=2):
            arm_n_serials.append(serial)
            rows.extend(
                [
                    (serial, "N", "ARM", "A", idx, ox, oy, 0.00, "N"),
                    (serial + 1, "H1", "ARM", "A", idx, ox, oy + 1.0, 0.00, "H"),
                    (serial + 2, "C", "ARM", "A", idx, ox + 1.4, oy, 0.00, "C"),
                    (serial + 3, "HC1", "ARM", "A", idx, ox + 2.0, oy + 0.8, 0.0, "H"),
                    (serial + 4, "HC2", "ARM", "A", idx, ox + 2.0, oy - 0.8, 0.0, "H"),
                    (serial + 5, "HC3", "ARM", "A", idx, ox + 1.4, oy, 1.0, "H"),
                ]
            )
            serial += 6

        pdb = tmp_path / "dendrimer.pdb"
        with open(pdb, "w") as f:
            f.writelines(_pdb_line(*row) for row in rows)
            f.write(f"CONECT{10:5d}{arm_n_serials[0]:5d}\n")
            f.write(f"CONECT{12:5d}{arm_n_serials[1]:5d}\n")
            f.write(f"CONECT{14:5d}{arm_n_serials[2]:5d}\n")
            f.write("END\n")

        loaded = read_pdb(str(pdb), ccd_library=lib, strict=True)
        # 15 core bonds + 3 * 5 arm bonds + 3 CONECT branch bonds = 33 bonds.
        assert loaded.n_bonds == 33
        bond_orders = [b[2]["bond_order"] for b in loaded.bonds(return_bond_order=True)]
        # 3 aromatic C=C + 3 carbonyl C=O = 6 double bonds.
        assert bond_orders.count(2.0) == 6
        if has_rdkit:
            from rdkit import Chem

            mol = loaded.to_rdkit()
            for atom in mol.GetAtoms():
                atom.SetNoImplicit(True)
            Chem.SanitizeMol(mol)

    def test_branched_glycan_1_4_and_1_6(self, tmp_path):
        # Minimal sugar monomer with three link sites: C1 (anomeric, leaving O1),
        # O4 (leaving HO4), and O6 (leaving HO6). Residue 1 branches at BOTH
        # O4 -> res 2 C1 and O6 -> res 3 C1 via CONECT records.
        sugar = ResidueTemplate(
            name="GLC",
            description="MINIMAL BRANCHING GLUCOSE",
            atoms=(
                AtomTemplate("C1", "C"),
                AtomTemplate("O1", "O", leaving=True),
                AtomTemplate("C4", "C"),
                AtomTemplate("O4", "O"),
                AtomTemplate("HO4", "H", leaving=True),
                AtomTemplate("C6", "C"),
                AtomTemplate("O6", "O"),
                AtomTemplate("HO6", "H", leaving=True),
            ),
            bonds=(
                BondTemplate("C1", "O1"),
                BondTemplate("C1", "C4"),
                BondTemplate("C4", "O4"),
                BondTemplate("O4", "HO4"),
                BondTemplate("C4", "C6"),
                BondTemplate("C6", "O6"),
                BondTemplate("O6", "HO6"),
            ),
        )
        lib = CCDLibrary()
        lib.register("GLC", sugar)

        # GLC 1 keeps O1, loses HO4 and HO6 (branched at both O4 and O6).
        # GLC 2 and GLC 3 lose O1, keep HO4 and HO6.
        rows = [
            (1, "C1", "GLC", "A", 1, 0.0, 0.0, 0.0, "C"),
            (2, "O1", "GLC", "A", 1, -1.4, 0.0, 0.0, "O"),
            (3, "C4", "GLC", "A", 1, 1.5, 0.0, 0.0, "C"),
            (4, "O4", "GLC", "A", 1, 2.9, 0.0, 0.0, "O"),
            (5, "C6", "GLC", "A", 1, 1.5, 1.5, 0.0, "C"),
            (6, "O6", "GLC", "A", 1, 1.5, 2.9, 0.0, "O"),
            # Branch 1 (1->4)
            (7, "C1", "GLC", "A", 2, 4.3, 0.0, 0.0, "C"),
            (8, "C4", "GLC", "A", 2, 5.8, 0.0, 0.0, "C"),
            (9, "O4", "GLC", "A", 2, 7.2, 0.0, 0.0, "O"),
            (10, "HO4", "GLC", "A", 2, 8.1, 0.0, 0.0, "H"),
            (11, "C6", "GLC", "A", 2, 5.8, 1.5, 0.0, "C"),
            (12, "O6", "GLC", "A", 2, 5.8, 2.9, 0.0, "O"),
            (13, "HO6", "GLC", "A", 2, 5.8, 3.8, 0.0, "H"),
            # Branch 2 (1->6)
            (14, "C1", "GLC", "A", 3, 1.5, 4.3, 0.0, "C"),
            (15, "C4", "GLC", "A", 3, 1.5, 5.8, 0.0, "C"),
            (16, "O4", "GLC", "A", 3, 2.9, 5.8, 0.0, "O"),
            (17, "HO4", "GLC", "A", 3, 3.8, 5.8, 0.0, "H"),
            (18, "C6", "GLC", "A", 3, 0.0, 5.8, 0.0, "C"),
            (19, "O6", "GLC", "A", 3, 0.0, 7.2, 0.0, "O"),
            (20, "HO6", "GLC", "A", 3, 0.0, 8.1, 0.0, "H"),
        ]
        pdb = tmp_path / "branched_glycan.pdb"
        with open(pdb, "w") as f:
            f.writelines(_pdb_line(*row) for row in rows)
            f.write("CONECT    4    7\n")
            f.write("CONECT    6   14\n")
            f.write("END\n")

        loaded = read_pdb(str(pdb), ccd_library=lib, strict=True)
        # 5 intra in GLC 1 + 6 in GLC 2 + 6 in GLC 3 + 2 glycosidic = 19.
        assert loaded.n_bonds == 19
        bonds = _bond_map(loaded)
        assert ("GLC:C1", "GLC:O4") in bonds
        assert ("GLC:C1", "GLC:O6") in bonds

    def test_ccd_kwargs_require_internal_backend(self, tmp_path):
        pdb = tmp_path / "dipep.pdb"
        _write_ala_gly_pdb(pdb)
        with pytest.raises(MBuildError, match="backend='internal'"):
            mb.load(str(pdb), ccd_library=CCDLibrary())

    def test_registered_template_mismatch_warns_in_nonstrict(self, tmp_path, caplog):
        custom = ResidueTemplate(
            name="CUS",
            description="CUSTOM MONOMER",
            atoms=(AtomTemplate("C1", "C"), AtomTemplate("C2", "C")),
            bonds=(BondTemplate("C1", "C2"),),
        )
        lib = CCDLibrary()
        lib.register("CUS", custom)
        pdb = tmp_path / "bad_cus.pdb"
        with open(pdb, "w") as f:
            f.write(_pdb_line(1, "C1", "CUS", "A", 1, 0.0, 0.0, 0.0, "C"))
            f.write("END\n")
        with caplog.at_level("WARNING"):
            read_pdb(str(pdb), ccd_library=lib, strict=False)
        assert "Registered CCD template for A:CUS1 did not match" in caplog.text
