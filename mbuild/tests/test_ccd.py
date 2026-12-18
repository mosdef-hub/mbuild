import urllib.request

import pytest

from mbuild.exceptions import MBuildError
from mbuild.formats import ccd
from mbuild.formats.ccd import CCDLibrary
from mbuild.tests.base_test import BaseTest
from mbuild.utils.io import has_pycifrw

ATOM_LOOP = """loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.alt_atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
"""

BOND_LOOP = """loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
"""


@pytest.mark.skipif(not has_pycifrw, reason="pycifrw is not installed")
class TestCCDLibrary(BaseTest):
    @pytest.fixture(autouse=True)
    def user_cache(self, tmp_path, monkeypatch):
        monkeypatch.setattr(ccd, "USER_CCD_CACHE_DIR", tmp_path)
        return tmp_path

    @pytest.mark.parametrize(
        "path", sorted(ccd.CCD_CACHE_DIR.glob("*.cif")), ids=lambda p: p.stem
    )
    def test_bundled_templates_parse(self, path):
        variants = CCDLibrary()[path.stem]
        base = variants[0]
        assert base.name == path.stem
        assert base.atoms
        for bond in base.bonds:
            assert {bond.atom1, bond.atom2} <= base.atom_names
            assert bond.order in (1, 2, 3)

    def test_base_template(self):
        base = CCDLibrary()["ALA"][0]
        assert base.linking == "peptide"
        assert base.description == "ALANINE"
        names = "N CA C O CB OXT H H2 HA HB1 HB2 HB3 HXT"
        assert base.atom_names == set(names.split())
        assert base.head_link_atom == "N"
        assert base.tail_link_atom == "C"
        assert base.head_fragment == {"H2"}
        assert base.tail_fragment == {"OXT", "HXT"}
        assert base.formal_charge == 0
        orders = {frozenset((b.atom1, b.atom2)): b.order for b in base.bonds}
        assert orders[frozenset(("C", "O"))] == 2
        assert orders[frozenset(("C", "OXT"))] == 1
        assert base.name_to_atom["H1"].name == "H"
        assert base.name_to_atom["1HB"].name == "HB1"

    def test_aromatic_flag(self):
        phe = CCDLibrary()["PHE"][0]
        aromatic = {atom.name for atom in phe.atoms if atom.aromatic}
        assert aromatic == {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"}

    def test_atoms_named(self):
        gly = CCDLibrary()["GLY"][0]
        assert [atom.name for atom in gly.atoms_named("HA2")] == ["HA2", "HA3"]
        leu = CCDLibrary()["LEU"][0]
        assert [atom.name for atom in leu.atoms_named("2HB")] == ["HB3", "HB2"]
        assert leu.atoms_named("XX") == []

    def test_terminal_variants(self):
        variants = CCDLibrary()["ALA"]
        nterm = [v for v in variants if "H3" in v.atom_names]
        assert nterm and nterm[0].name_to_atom["N"].formal_charge == 1
        cterm = [
            v for v in variants if "OXT" in v.atom_names and "HXT" not in v.atom_names
        ]
        assert cterm and cterm[0].name_to_atom["OXT"].formal_charge == -1

    @pytest.mark.parametrize(
        "resname, proton, heavy, charge",
        [
            ("LYS", "HZ3", "NZ", 1),
            ("ASP", "HD2", "OD2", 0),
            ("GLU", "HE2", "OE2", 0),
            ("CYS", "HG", "SG", 0),
        ],
    )
    def test_side_chain_variants(self, resname, proton, heavy, charge):
        # charge is that of the heavy atom while it carries the proton.
        variants = CCDLibrary()[resname]
        present = {proton in v.atom_names for v in variants}
        assert present == {True, False}
        for variant in variants:
            expected = charge if proton in variant.atom_names else charge - 1
            assert variant.name_to_atom[heavy].formal_charge == expected

    def test_histidine_tautomers(self):
        side_chains = {}
        for variant in CCDLibrary()["HIS"]:
            names = variant.atom_names
            if {"H2", "HXT"} <= names and "H3" not in names:
                side_chains["HD1" in names, "HE2" in names] = variant
        assert side_chains[True, True].formal_charge == 1
        for key, double in (((True, False), "NE2"), ((False, True), "ND1")):
            variant = side_chains[key]
            assert variant.formal_charge == 0
            assert variant.name_to_atom["ND1"].formal_charge == 0
            assert variant.name_to_atom["NE2"].formal_charge == 0
            orders = {frozenset((b.atom1, b.atom2)): b.order for b in variant.bonds}
            assert orders[frozenset(("CE1", double))] == 2
        assert (False, False) not in side_chains

    def test_arginine_keeps_one_guanidinium_proton(self):
        for variant in CCDLibrary()["ARG"]:
            assert {"HH12", "HH22"} & variant.atom_names

    def test_disulfide(self):
        cys = CCDLibrary()["CYS"][0]
        assert cys.crosslink == ("SG", "SG")
        assert cys.leaving_fragment_of("SG") == {"HG"}

    def test_caps_link_as_peptides(self):
        library = CCDLibrary()
        ace = library["ACE"][0]
        assert ace.linking == "peptide"
        assert ace.head_link_atom is None
        assert ace.tail_link_atom == "C"
        assert ace.tail_fragment == {"H"}
        assert [a.name for a in ace.atoms if a.leaving] == ["H"]
        nme = library["NME"][0]
        assert nme.linking == "peptide"
        assert nme.head_link_atom == "N"
        assert nme.tail_link_atom is None
        assert nme.head_fragment == {"HN1"}
        assert nme.name_to_atom["CH3"].name == "C"

    def test_nucleic_linking_from_cif(self, tmp_path):
        cif_text = (
            "data_A\n"
            "_chem_comp.id A\n"
            "_chem_comp.name ADENOSINE-5'-MONOPHOSPHATE\n"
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
        cif_path = tmp_path / "A.cif"
        cif_path.write_text(cif_text)
        template = ccd.parse_ccd_cif(cif_path)
        assert template.linking == "nucleic"
        assert template.head_link_atom == "P"
        assert template.tail_link_atom == "O3'"
        assert template.head_fragment == {"OP3", "HOP3"}
        assert template.tail_fragment == {"HO3'"}

    def test_custom_polymer_template_link_atoms(self):
        template = ccd.ResidueTemplate(
            name="MON",
            description="CUSTOM MONOMER",
            atoms=(
                ccd.AtomTemplate("C1", "C"),
                ccd.AtomTemplate("H1", "H", leaving=True),
                ccd.AtomTemplate("C2", "C"),
                ccd.AtomTemplate("H2", "H", leaving=True),
            ),
            bonds=(
                ccd.BondTemplate("C1", "H1"),
                ccd.BondTemplate("C1", "C2"),
                ccd.BondTemplate("C2", "H2"),
            ),
            linking="vinyl",
            head_link_atom="C1",
            tail_link_atom="C2",
        )
        assert template.head_fragment == {"H1"}
        assert template.tail_fragment == {"H2"}
        assert template.link_sites == {"C1": {"H1"}, "C2": {"H2"}}

    def test_register_custom_template_and_link_sites(self):
        core = ccd.ResidueTemplate(
            name="COR",
            description="THREE-ARM BRANCH CORE",
            atoms=(
                ccd.AtomTemplate("C0", "C"),
                ccd.AtomTemplate("C1", "C"),
                ccd.AtomTemplate("H1", "H", leaving=True),
                ccd.AtomTemplate("C2", "C"),
                ccd.AtomTemplate("H2", "H", leaving=True),
                ccd.AtomTemplate("C3", "C"),
                ccd.AtomTemplate("H3", "H", leaving=True),
            ),
            bonds=(
                ccd.BondTemplate("C0", "C1"),
                ccd.BondTemplate("C1", "H1"),
                ccd.BondTemplate("C0", "C2"),
                ccd.BondTemplate("C2", "H2"),
                ccd.BondTemplate("C0", "C3"),
                ccd.BondTemplate("C3", "H3"),
            ),
        )
        assert core.link_sites == {"C1": {"H1"}, "C2": {"H2"}, "C3": {"H3"}}
        lib = CCDLibrary()
        lib.register("cor", core)
        assert "COR" in lib
        assert lib["COR"] == [core]
        with pytest.raises(MBuildError):
            lib.register("BAD", [])

    def test_custom_linking_specs_from_cif(self, tmp_path):
        cif_path = tmp_path / "PEG.cif"
        cif_path.write_text(
            "data_PEG\n"
            "_chem_comp.id PEG\n"
            "_chem_comp.name 'ETHYLENE GLYCOL'\n"
            "_chem_comp.type 'ETHER LINKING'\n"
            "loop_\n"
            "_chem_comp_atom.atom_id\n"
            "_chem_comp_atom.alt_atom_id\n"
            "_chem_comp_atom.type_symbol\n"
            "_chem_comp_atom.charge\n"
            "_chem_comp_atom.pdbx_leaving_atom_flag\n"
            "_chem_comp_atom.pdbx_aromatic_flag\n"
            "O1 O1 O 0 N N\n"
            "HO1 HO1 H 0 Y N\n"
            "C1 C1 C 0 N N\n"
            "C2 C2 C 0 N N\n"
            "OH OH O 0 Y N\n"
            "loop_\n"
            "_chem_comp_bond.atom_id_1\n"
            "_chem_comp_bond.atom_id_2\n"
            "_chem_comp_bond.value_order\n"
            "O1 HO1 SING\n"
            "O1 C1 SING\n"
            "C1 C2 SING\n"
            "C2 OH SING\n"
        )
        default_lib = CCDLibrary(paths=[tmp_path])
        assert default_lib["PEG"][0].linking is None
        custom_lib = CCDLibrary(
            paths=[tmp_path],
            linking_specs={"ETHER LINKING": ("ether", "O1", "C2")},
        )
        peg = custom_lib["PEG"][0]
        assert peg.linking == "ether"
        assert peg.head_link_atom == "O1"
        assert peg.tail_link_atom == "C2"
        assert peg.head_fragment == {"HO1"}
        assert peg.tail_fragment == {"OH"}

        # Passing the .cif file path directly also works.
        direct_lib = CCDLibrary(
            paths=[cif_path],
            linking_specs={"ether linking": ("ether", "O1", "C2")},
        )
        assert direct_lib["PEG"][0].linking == "ether"

        # Passing a non-.cif file path raises MBuildError immediately.
        bad_file = tmp_path / "not_a_cif.txt"
        bad_file.write_text("hello")
        with pytest.raises(MBuildError, match="not a .cif file or directory"):
            CCDLibrary(paths=[bad_file])

    def test_template_validation_and_formats_reexport(self):
        from mbuild.formats import (
            AtomTemplate,
            BondTemplate,
            ResidueTemplate,
        )
        from mbuild.formats import (
            CCDLibrary as FormatsCCDLibrary,
        )

        assert FormatsCCDLibrary is CCDLibrary
        with pytest.raises(MBuildError, match="not in atoms"):
            ResidueTemplate(
                name="BAD",
                description="BAD BOND",
                atoms=(AtomTemplate("C1", "C"),),
                bonds=(BondTemplate("C1", "C2"),),
            )
        with pytest.raises(MBuildError, match="head_link_atom"):
            ResidueTemplate(
                name="BAD",
                description="BAD HEAD",
                atoms=(AtomTemplate("C1", "C"),),
                bonds=(),
                linking="custom",
                head_link_atom="MISSING",
            )
        with pytest.raises(MBuildError, match="tail_link_atom"):
            ResidueTemplate(
                name="BAD",
                description="BAD TAIL",
                atoms=(AtomTemplate("C1", "C"),),
                bonds=(),
                linking="custom",
                tail_link_atom="MISSING",
            )

    def test_from_compound_with_tags_and_validation(self):
        import mbuild as mb

        monomer = mb.Compound(name="peg")
        o1 = mb.Particle(name="O1", element="O")
        o1.particle_tag = "head"
        ho1 = mb.Particle(name="HO1", element="H")
        c1 = mb.Particle(name="C1", element="C")
        c2 = mb.Particle(name="C2", element="C")
        c2.particle_tag = "tail"
        o2 = mb.Particle(name="O2", element="O")
        oh = mb.Particle(name="OH", element="O", formal_charge=-1)
        monomer.add([o1, ho1, c1, c2, o2, oh])
        monomer.add_bond((o1, ho1))
        monomer.add_bond((o1, c1))
        monomer.add_bond((c1, c2))
        monomer.add_bond((c2, o2), bond_order=2)
        monomer.add_bond((c2, oh))

        tmpl = ccd.ResidueTemplate.from_compound(
            monomer,
            leaving_atoms=("HO1", "OH"),
            linking="ester",
        )
        assert tmpl.name == "PEG"
        assert tmpl.head_link_atom == "O1"
        assert tmpl.tail_link_atom == "C2"
        assert tmpl.head_fragment == {"HO1"}
        assert tmpl.tail_fragment == {"OH"}
        assert tmpl.name_to_atom["OH"].formal_charge == -1
        orders = {frozenset((b.atom1, b.atom2)): b.order for b in tmpl.bonds}
        assert orders[frozenset(("C2", "O2"))] == 2

        # Duplicate particle names (e.g. from SMILES) raise MBuildError.
        dup = mb.Compound(name="dup")
        dup.add(
            [mb.Particle(name="C", element="C"), mb.Particle(name="C", element="C")]
        )
        with pytest.raises(MBuildError, match="unique particle names"):
            ccd.ResidueTemplate.from_compound(dup)

        # Unknown leaving atom raises MBuildError.
        with pytest.raises(MBuildError, match="leaving_atoms"):
            ccd.ResidueTemplate.from_compound(monomer, leaving_atoms=("NOPE",))

    def test_ion(self):
        na = CCDLibrary()["NA"]
        assert len(na) == 1
        assert na[0].atoms[0].element == "Na"
        assert na[0].formal_charge == 1
        assert CCDLibrary()["I"][0].formal_charge == -1

    def test_unknown_residue(self, user_cache):
        library = CCDLibrary()
        assert "XXX" not in library
        with pytest.raises(KeyError, match="XXX"):
            library["XXX"]

    def test_user_paths(self, tmp_path, user_cache):
        text = (ccd.CCD_CACHE_DIR / "ALA.cif").read_text()
        local = tmp_path / "local"
        local.mkdir()
        (local / "ZZZ.cif").write_text(text.replace("ALA", "ZZZ"))
        assert CCDLibrary(paths=[local])["zzz"][0].name == "ZZZ"
        assert "ZZZ" not in CCDLibrary()

    def test_bundled_before_download_cache(self, user_cache):
        (user_cache / "ALA.cif").write_text("data_ALA\n")
        templates = CCDLibrary()["ALA"]
        assert "CB" in templates[0].atom_names

    def test_download(self, user_cache, monkeypatch):
        payload = (ccd.CCD_CACHE_DIR / "ALA.cif").read_bytes().replace(b"ALA", b"ZZZ")

        class Response:
            def __enter__(self):
                return self

            def __exit__(self, *args):
                return False

            def read(self):
                return payload

        monkeypatch.setattr(urllib.request, "urlopen", lambda url: Response())
        assert CCDLibrary(download=True)["ZZZ"][0].name == "ZZZ"
        assert (user_cache / "ZZZ.cif").read_bytes() == payload
        assert CCDLibrary()["ZZZ"][0].name == "ZZZ"

    def test_download_error(self, user_cache, monkeypatch):
        def urlopen(url):
            raise OSError("offline")

        monkeypatch.setattr(urllib.request, "urlopen", urlopen)
        with pytest.raises(KeyError, match="offline"):
            CCDLibrary(download=True)["ZZZ"]

    def test_parse_cache_is_shared(self):
        assert CCDLibrary()["ALA"] is CCDLibrary()["ALA"]

    def test_cif_quoting_and_null_values(self, tmp_path):
        path = tmp_path / "ZZZ.cif"
        path.write_text(
            "data_ZZZ\n_chem_comp.id ZZZ\n_chem_comp.name\n;\nA LONG\nNAME\n;\n"
            + ATOM_LOOP
            + "ZZZ \"C1'\" ? C ?\nZZZ C2 . C .\nZZZ 'O5\"' O5X O -1\n"
            + BOND_LOOP
            + "ZZZ \"C1'\" C2 SING\nZZZ C2 'O5\"' DOUB\n"
        )
        template = ccd.parse_ccd_cif(path)
        assert template.description == "A LONG NAME"
        assert template.linking is None
        assert [a.name for a in template.atoms] == ["C1'", "C2", 'O5"']
        assert [a.formal_charge for a in template.atoms] == [0, 0, -1]
        assert [a.synonyms for a in template.atoms] == [(), (), ("O5X",)]
        assert [(b.atom1, b.atom2, b.order) for b in template.bonds] == [
            ("C1'", "C2", 1),
            ("C2", 'O5"', 2),
        ]

    def test_negative_nitrogen_in_definition_is_kept(self, user_cache):
        (user_cache / "ZZZ.cif").write_text(
            "data_ZZZ\n_chem_comp.id ZZZ\n"
            + ATOM_LOOP
            + "ZZZ NA NA N -1\nZZZ C1 C1 C 0\n"
            + BOND_LOOP
            + "ZZZ NA C1 SING\n"
        )
        variants = CCDLibrary()["ZZZ"]
        assert variants[0].name_to_atom["NA"].formal_charge == -1
