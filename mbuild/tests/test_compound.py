import logging
import os

import networkx as nx
import numpy as np
import parmed as pmd
import pytest
from networkx.algorithms import isomorphism

import mbuild as mb
from mbuild import Box, Compound, Particle, Port
from mbuild.exceptions import MBuildError
from mbuild.tests.base_test import BaseTest
from mbuild.utils.io import (
    get_fn,
    has_coxeter,
    has_foyer,
    has_hoomd,
    has_mdtraj,
    has_networkx,
    has_openbabel,
    has_py3Dmol,
    has_rdkit,
    import_,
)

try:
    import nglview

    has_nglview = True
    del nglview
except ImportError:
    has_nglview = False


class TestCompound(BaseTest):
    def test_load_and_create(self):
        mb.load(get_fn("methyl.pdb"))

    def test_load_conversion(self, ethane, h2o):
        compound = Compound([ethane, h2o])
        parm = compound.to_parmed()
        traj = compound.to_trajectory()
        if has_openbabel:
            belmol = compound.to_pybel()
        else:
            belmol = None

        for topo in [compound, parm, traj, belmol]:
            if topo is None:
                continue
            topo_converted = mb.load(topo)
            assert isinstance(topo_converted, Compound)
            assert topo_converted.n_particles == 11
            assert len([at for at in topo_converted.particles() if at.name == "C"]) == 2
            assert len([at for at in topo_converted.particles() if at.name == "H"]) == 8
            assert len([at for at in topo_converted.particles() if at.name == "O"]) == 1

        for topo in [parm, traj]:
            new_topo = mb.load(compound)
            new_topo.xyz = np.random.random(topo_converted.xyz.shape)
            new_topo = mb.load(topo, compound=new_topo, coords_only=True)
            assert np.allclose(mb.load(topo).xyz, new_topo.xyz)

        # Extra test
        test = pmd.load_file(get_fn("styrene.mol2"), structure=True)
        assert isinstance(test, pmd.Structure)
        test_converted1 = mb.load(test)
        test_converted2 = Compound()
        test_converted2.from_parmed(test)

        assert isinstance(test_converted1, Compound)
        assert test_converted1.n_particles == len(test.atoms)
        assert test_converted2.n_particles == test_converted1.n_particles
        assert test_converted1.n_bonds == len(test.bonds)
        assert test_converted2.n_bonds == test_converted2.n_bonds

        test_converted1.xyz = np.random.random(test_converted1.xyz.shape)
        test_converted1 = mb.load(test, compound=test_converted1, coords_only=True)
        test_converted2.xyz = np.random.random(test_converted2.xyz.shape)
        test_converted2.from_parmed(test, coords_only=True)
        assert np.allclose(test_converted1.xyz, test_converted2.xyz)

    def test_save_ports(self):
        # ensure that setting include_ports=True works
        mol = mb.Compound()

        carbon = mb.Particle(pos=[0, 0, 0], name="C")
        mol.add(carbon)
        port1 = mb.Port(anchor=carbon, orientation=[1, 0, 0], separation=0.1)
        mol.add(port1)

        mol.save("test_ports.mol2", overwrite=True, include_ports=True)
        mol_in = mb.load("test_ports.mol2")

        assert mol_in.n_particles == 9

    def test_get_child_indices(self):
        methane = mb.load("C", smiles=True)
        methane2 = mb.clone(methane)
        ethane = mb.load("CC", smiles=True)
        comp = Compound(subcompounds=[methane, ethane, methane2])
        assert comp.get_child_indices(child=methane) == [0, 1, 2, 3, 4]
        assert comp.get_child_indices(child=ethane) == [5, 6, 7, 8, 9, 10, 11, 12]
        assert comp.get_child_indices(child=methane2) == [13, 14, 15, 16, 17]
        assert methane.get_child_indices(child=methane.children[0]) == [0]
        assert ethane.get_child_indices(child=ethane.children[0]) == [0]

        with pytest.raises(ValueError):
            ethane.get_child_indices(child=methane.children[0])

    def test_load_xyz(self):
        myethane = mb.load(get_fn("ethane.xyz"))
        assert myethane.n_particles == 8
        assert myethane.n_bonds == 0
        assert len(myethane.children) == 1
        assert {p.name for p in myethane.particles()} == {"C", "H"}

    def test_update_from_file(self, ch3):
        ch3.update_coordinates(get_fn("methyl.pdb"))

    def test_n_bonds_particle(self):
        comp = mb.Compound(name="A", pos=[0, 0, 0])
        with pytest.raises(MBuildError):
            _ = comp.n_bonds

    def test_direct_bonds_parent(self, methane):
        with pytest.raises(MBuildError):
            [i for i in methane.direct_bonds()]

    def test_direct_bonds_no_bonds(self):
        compound = mb.Compound(name="A")
        assert compound.direct_bonds() is None

    def test_direct_bonds_depth(self, ethane):
        bonded_particles = ethane[0].direct_bonds(graph_depth=1)
        assert len(bonded_particles) == 4
        bonded_particles = ethane[0].direct_bonds(graph_depth=2)
        assert len(bonded_particles) == ethane.n_particles - 1

    def test_direct_bonds(self, methane):
        bond_particles = methane[0].direct_bonds()
        for H in methane.particles_by_name("H"):
            assert H in bond_particles

    def test_direct_bonds_bad_inputs(self, methane):
        with pytest.raises(ValueError):
            methane[0].direct_bonds(graph_depth=0)
        with pytest.raises(ValueError):
            methane[0].direct_bonds(graph_depth=-2)
        with pytest.raises(ValueError):
            methane[0].direct_bonds(graph_depth=2.4)

    def test_bond_order(self, methane):
        # test the default behavior
        bonds = [bond for bond in methane.bonds(return_bond_order=True)]
        assert bonds[0][2]["bond_order"] == 1.0

        # test setting bond order when adding a bond
        carbon = mb.Compound(pos=[0, 0, 0], name="C")
        carbon_clone = mb.clone(carbon)
        C2 = mb.Compound([carbon, carbon_clone])
        C2.add_bond([carbon, carbon_clone], bond_order=2.0)
        bonds = [bond for bond in C2.bonds(return_bond_order=True)]

        assert bonds[0][2]["bond_order"] == 2

        # ensure we propagate bond order information when we clone a compound
        C2_clone = mb.clone(C2)
        bonds = [bond for bond in C2_clone.bonds(return_bond_order=True)]

        assert bonds[0][2]["bond_order"] == 2

    @pytest.mark.parametrize("bond_order", [1, 2, 3, 1.5])
    def test_add_bond_order(self, bond_order):
        A_bead = mb.Compound(name="A", pos=[0, 0, 0])
        B_bead = mb.Compound(name="B", pos=[0.5, 0.5, 0])
        comp = mb.Compound([A_bead, B_bead])
        comp.add_bond([A_bead, B_bead], bond_order=bond_order)
        for bond in comp.bonds(return_bond_order=True):
            assert bond[2]["bond_order"] == bond_order

    def test_add_bad_bond_order(self):
        A_bead = mb.Compound(name="A", pos=[0, 0, 0])
        B_bead = mb.Compound(name="B", pos=[0.5, 0.5, 0])
        comp = mb.Compound([A_bead, B_bead])
        with pytest.raises(ValueError):
            comp.add_bond([A_bead, B_bead], bond_order=4)

    @pytest.mark.skipif(not has_rdkit, reason="RDKit is not installed")
    def test_to_rdkit(self, methane):
        # check basic conversion
        rdkit = import_("rdkit")
        rdmol = methane.to_rdkit()
        assert isinstance(rdmol, rdkit.Chem.rdchem.RWMol)

        from rdkit import Chem

        atoms = [atom for atom in rdmol.GetAtoms()]
        bonds = [bond for bond in rdmol.GetBonds()]

        bond_order_dict = {
            Chem.BondType.SINGLE: 1.0,
            Chem.BondType.DOUBLE: 2.0,
            Chem.BondType.TRIPLE: 3.0,
            Chem.BondType.AROMATIC: 1.5,
            Chem.BondType.UNSPECIFIED: 0.0,
        }
        assert len(atoms) == 5
        assert len(bonds) == 4

        assert bond_order_dict[bonds[0].GetBondType()] == 1.0
        assert bond_order_dict[bonds[1].GetBondType()] == 1.0
        assert bond_order_dict[bonds[2].GetBondType()] == 1.0
        assert bond_order_dict[bonds[3].GetBondType()] == 1.0

    @pytest.mark.skipif(not has_rdkit, reason="RDKit is not installed")
    def test_rdkit_keeps_formal_charge(self):
        from rdkit import Chem

        acrylate = mb.load("C=CC(=O)[O-]", smiles=True, backend="rdkit")
        assert acrylate.formal_charge == -1

        rdmol = acrylate.to_rdkit()
        Chem.SanitizeMol(rdmol)
        assert Chem.MolToSmiles(Chem.RemoveHs(rdmol)) == "C=CC(=O)[O-]"

    @pytest.mark.skipif(not has_rdkit, reason="RDKit is not installed")
    def test_to_rdkit_keeps_positions(self, methane):
        rdmol = methane.to_rdkit()
        positions = rdmol.GetConformer().GetPositions()
        assert np.allclose(positions, methane.xyz * 10)

    @pytest.mark.skipif(not has_rdkit, reason="RDKit is not installed")
    def test_to_rdkit_no_elements(self):
        comp = mb.Compound(name="_A")
        with pytest.raises(MBuildError):
            comp.to_rdkit()

    @pytest.mark.skipif(not has_rdkit, reason="RDKit is not installed")
    def test_to_rdkit_unlabeled_has_no_residue_info(self, methane):
        rdmol = methane.to_rdkit()
        assert all(atom.GetPDBResidueInfo() is None for atom in rdmol.GetAtoms())

    @pytest.mark.skipif(not has_rdkit, reason="RDKit is not installed")
    def test_to_rdkit_pdb_residue_info_multichain_and_insertion_code(self):
        system = mb.Compound(name="protein")

        chain_a = mb.Compound(name="chain_A")
        chain_a.chain_id = "A"

        ala_a = mb.Compound(name="ALA")
        ala_a.residue_number = 5
        ala_a.add(mb.Compound(name="N", element="N", pos=[0.0, 0.0, 0.0]))
        ala_a.add(mb.Compound(name="CA", element="C", pos=[0.145, 0.0, 0.0]))
        chain_a.add(ala_a)

        gly_a = mb.Compound(name="GLY")
        gly_a.residue_number = 5
        gly_a.insertion_code = "A"
        gly_a.add(mb.Compound(name="N", element="N", pos=[0.3, 0.0, 0.0]))
        chain_a.add(gly_a)

        water_a = mb.Compound(name="HOH")
        water_a.residue_number = 101
        water_a.add(mb.Compound(name="O", element="O", pos=[0.6, 0.0, 0.0]))
        chain_a.add(water_a)

        chain_b = mb.Compound(name="chain_B")
        chain_b.chain_id = "B"

        ala_b = mb.Compound(name="ALA")
        ala_b.residue_number = 5
        ala_b.add(mb.Compound(name="CA", element="C", pos=[0.0, 0.5, 0.0]))
        chain_b.add(ala_b)

        system.add([chain_a, chain_b])

        rdmol = system.to_rdkit()
        records = []
        for atom in rdmol.GetAtoms():
            info = atom.GetPDBResidueInfo()
            assert info is not None
            records.append(
                (
                    info.GetSerialNumber(),
                    info.GetName(),
                    info.GetResidueName(),
                    info.GetResidueNumber(),
                    info.GetChainId(),
                    info.GetInsertionCode(),
                    info.GetIsHeteroAtom(),
                )
            )

        assert records == [
            (1, "N", "ALA", 5, "A", "", False),
            (2, "CA", "ALA", 5, "A", "", False),
            (3, "N", "GLY", 5, "A", "A", False),
            (4, "O", "HOH", 101, "A", "", True),
            (5, "CA", "ALA", 5, "B", "", False),
        ]

    @pytest.mark.skipif(not has_rdkit, reason="RDKit is not installed")
    def test_to_rdkit_pdb_residue_info_no_chain_and_particle_owner(self):
        res = mb.Compound(name="LIG")
        res.residue_number = 42
        res.add(mb.Compound(name="C1", element="C", pos=[0.0, 0.0, 0.0]))

        ion = mb.Compound(name="ZN", element="Zn", pos=[0.5, 0.0, 0.0])
        ion.residue_number = 200
        ion.chain_id = "C"

        system = mb.Compound(name="complex")
        system.add([res, ion])

        rdmol = system.to_rdkit()
        lig_info = rdmol.GetAtomWithIdx(0).GetPDBResidueInfo()
        assert lig_info.GetName() == "C1"
        assert lig_info.GetResidueName() == "LIG"
        assert lig_info.GetResidueNumber() == 42
        assert lig_info.GetChainId() == ""
        assert lig_info.GetInsertionCode() == ""
        assert lig_info.GetIsHeteroAtom() is True

        ion_info = rdmol.GetAtomWithIdx(1).GetPDBResidueInfo()
        assert ion_info.GetName() == "ZN"
        assert ion_info.GetResidueName() == "ZN"
        assert ion_info.GetResidueNumber() == 200
        assert ion_info.GetChainId() == "C"
        assert ion_info.GetInsertionCode() == ""
        assert ion_info.GetIsHeteroAtom() is True

    @pytest.mark.skipif(not has_rdkit, reason="RDKit is not installed")
    @pytest.mark.parametrize(
        "resname,smiles,expected_charge",
        [
            ("ALA", "C[C@@H]([NH3+])C(=O)[O-]", 0),
            ("LYS", "N[C@@H](CCCC[NH3+])C(=O)O", 1),
            ("ASP", "N[C@@H](CC(=O)[O-])C(=O)O", -1),
        ],
    )
    def test_to_rdkit_charged_residue_sanitizes_without_implicit_hs(
        self, resname, smiles, expected_charge
    ):
        from rdkit import Chem

        residue = mb.load(smiles, smiles=True, backend="rdkit")
        residue.name = resname
        residue.residue_number = 7
        chain = mb.Compound(name="chain_A")
        chain.chain_id = "A"
        chain.add(residue)

        rdmol = chain.to_rdkit()
        Chem.SanitizeMol(rdmol)

        assert all(atom.GetNumImplicitHs() == 0 for atom in rdmol.GetAtoms())
        assert (
            sum(atom.GetFormalCharge() for atom in rdmol.GetAtoms()) == expected_charge
        )
        for atom in rdmol.GetAtoms():
            info = atom.GetPDBResidueInfo()
            assert info is not None
            assert info.GetResidueName() == resname
            assert info.GetResidueNumber() == 7
            assert info.GetChainId() == "A"
            assert info.GetIsHeteroAtom() is False

    def test_n_direct_bonds_parent(self, ethane):
        with pytest.raises(MBuildError):
            _ = ethane.n_direct_bonds

    def test_n_direct_bonds(self, ethane):
        assert ethane[0].n_direct_bonds == 4
        assert ethane[-1].n_direct_bonds == 1
        hydrogens = [p for p in ethane.particles_by_name("H")]
        for p in hydrogens:
            ethane.remove(p)
        assert ethane[0].n_direct_bonds == 1
        ethane.remove(ethane[-1])
        assert ethane[0].n_direct_bonds == 0

    def test_n_direct_bonds_no_graph(self):
        comp = mb.Compound(name="A", pos=[0, 0, 0])
        assert comp.n_direct_bonds == 0

    def test_direct_bonds_cloning(self, ethane):
        ethane_clone = mb.clone(ethane)
        for p1, p2 in zip(ethane.particles(), ethane_clone.particles()):
            assert p1.n_direct_bonds == p2.n_direct_bonds

    def test_hierarchy(self, ethane):
        # first check the hierarchy returned where we don't print duplicates
        ethane_hierarchy = ethane._get_hierarchy_nodup()
        eh = [t for t in ethane_hierarchy]
        assert len(eh) == 3
        assert eh[0]["level"] == 0
        assert eh[0]["parent_id"] == id(ethane)
        assert eh[0]["comp_id"] == id(ethane.children[0])
        assert eh[0]["comp"] == ethane.children[0]

        assert eh[0]["n_dup"] == 2
        assert eh[1]["level"] == 1
        assert eh[1]["parent_id"] == id(ethane.children[0])
        assert eh[1]["comp_id"] == id(ethane.children[0].children[0])
        assert eh[1]["comp"] == ethane.children[0].children[0]
        assert eh[1]["n_dup"] == 1

        assert eh[2]["level"] == 1
        assert eh[2]["parent_id"] == id(ethane.children[0])
        assert eh[2]["comp_id"] == id(ethane.children[0].children[1])
        assert eh[2]["comp"] == ethane.children[0].children[1]
        assert eh[2]["n_dup"] == 3

        # now check the hierarchy returned with duplicates
        ethane_hierarchy_full = ethane._get_hierarchy()
        ehf = [t for t in ethane_hierarchy_full]
        assert ehf[0]["level"] == 0
        assert ehf[1]["level"] == 1
        assert ehf[2]["level"] == 1
        assert ehf[3]["level"] == 1
        assert ehf[4]["level"] == 1
        assert ehf[5]["level"] == 0
        assert ehf[6]["level"] == 1
        assert ehf[7]["level"] == 1
        assert ehf[8]["level"] == 1
        assert ehf[9]["level"] == 1

        assert len(ehf) == 10
        assert ehf[0]["parent_id"] == id(ethane)
        assert ehf[0]["comp_id"] == id(ethane.children[0])
        assert ehf[0]["comp"] == ethane.children[0]
        assert ehf[1]["parent_id"] == id(ethane.children[0])
        assert ehf[1]["comp_id"] == id(ethane.children[0].children[0])
        assert ehf[1]["comp"] == ethane.children[0].children[0]
        assert ehf[2]["parent_id"] == id(ethane.children[0])
        assert ehf[2]["comp_id"] == id(ethane.children[0].children[1])
        assert ehf[2]["comp"] == ethane.children[0].children[1]
        assert ehf[3]["parent_id"] == id(ethane.children[0])
        assert ehf[3]["comp_id"] == id(ethane.children[0].children[2])
        assert ehf[3]["comp"] == ethane.children[0].children[2]
        assert ehf[4]["parent_id"] == id(ethane.children[0])
        assert ehf[4]["comp_id"] == id(ethane.children[0].children[3])
        assert ehf[4]["comp"] == ethane.children[0].children[3]
        assert ehf[5]["parent_id"] == id(ethane)
        assert ehf[5]["comp_id"] == id(ethane.children[1])
        assert ehf[5]["comp"] == ethane.children[1]
        assert ehf[6]["parent_id"] == id(ethane.children[1])
        assert ehf[6]["comp_id"] == id(ethane.children[1].children[0])
        assert ehf[6]["comp"] == ethane.children[1].children[0]
        assert ehf[7]["parent_id"] == id(ethane.children[1])
        assert ehf[7]["comp_id"] == id(ethane.children[1].children[1])
        assert ehf[7]["comp"] == ethane.children[1].children[1]
        assert ehf[8]["parent_id"] == id(ethane.children[1])
        assert ehf[8]["comp_id"] == id(ethane.children[1].children[2])
        assert ehf[8]["comp"] == ethane.children[1].children[2]
        assert ehf[9]["parent_id"] == id(ethane.children[1])
        assert ehf[9]["comp_id"] == id(ethane.children[1].children[3])
        assert ehf[9]["comp"] == ethane.children[1].children[3]

        # examine the tree output from print_hierarchy
        ethane_tree = ethane.print_hierarchy()
        assert ethane_tree.depth() == 2
        tree_json = ethane_tree.to_json(with_data=False)
        assert (
            tree_json
            == '{"Ethane, 8 particles, 7 bonds, 2 children": {"children": [{"[CH3 x 2], 4 particles, 3 bonds, 4 children": {"children": ["[C x 1], 1 particles, 4 bonds, 0 children", "[H x 3], 1 particles, 1 bonds, 0 children"]}}]}}'
        )

        ethane_tree_full = ethane.print_hierarchy(print_full=True)
        assert ethane_tree_full.depth() == 2
        tree_json_full = ethane_tree_full.to_json(with_data=False)
        assert (
            tree_json_full
            == '{"Ethane, 8 particles, 7 bonds, 2 children": {"children": [{"[CH3]: 4 particles, 3 bonds, 4 children": {"children": ["[C]: 1 particles, 4 bonds, 0 children", "[H]: 1 particles, 1 bonds, 0 children", "[H]: 1 particles, 1 bonds, 0 children", "[H]: 1 particles, 1 bonds, 0 children"]}}, {"[CH3]: 4 particles, 3 bonds, 4 children": {"children": ["[C]: 1 particles, 4 bonds, 0 children", "[H]: 1 particles, 1 bonds, 0 children", "[H]: 1 particles, 1 bonds, 0 children", "[H]: 1 particles, 1 bonds, 0 children"]}}]}}'
        )

        ethane_tree_full_index = ethane.print_hierarchy(print_full=True, index=0)
        assert ethane_tree_full_index.depth() == 2
        tree_json_full_index = ethane_tree_full_index.to_json(with_data=False)
        assert (
            tree_json_full_index
            == '{"Ethane, 8 particles, 7 bonds, 2 children": {"children": [{"[CH3]: 4 particles, 3 bonds, 4 children": {"children": ["[C]: 1 particles, 4 bonds, 0 children", "[H]: 1 particles, 1 bonds, 0 children", "[H]: 1 particles, 1 bonds, 0 children", "[H]: 1 particles, 1 bonds, 0 children"]}}]}}'
        )

        system = mb.Compound()
        system.add(mb.clone(ethane))
        system.add(mb.clone(ethane))

        system_hierarchy = system._get_hierarchy_nodup()

        sh_array = [t for t in system_hierarchy]
        assert len(sh_array) == 4

        # let us change the name to ensure that it doens't see it as a duplicate
        system.children[0].name = "Ethane_new_name"
        system_hierarchy = system._get_hierarchy_nodup()

        sh_array = [t for t in system_hierarchy]
        assert len(sh_array) == 8

        # make sure we throw an error if we try to index out of range
        with pytest.raises(MBuildError):
            system.print_hierarchy(print_full=True, index=10)
        temp_particle = mb.Compound(name="C", element="C")
        temp_tree = temp_particle.print_hierarchy()
        assert temp_tree.depth() == 0

    def test_show_hierarchy(self, capsys):
        # test that the output written to the screen is correct
        temp_particle = mb.Compound(name="C", element="C")
        temp_particle.print_hierarchy()

        captured = capsys.readouterr()
        assert "C, 1 particles, 0 bonds, 0 children" in captured.out.strip()

        temp_particle.print_hierarchy(show_tree=False)
        captured = capsys.readouterr()
        assert captured.out.strip() == ""

    def test_load_protein(self):
        # Testing the loading function with complicated protein,
        # The protein file is taken from RCSB protein data bank
        # https://www.rcsb.org/structure/6M03
        protein = mb.load(get_fn("6m03.pdb"))

        # Asserting the protein having correct number of chains
        if has_mdtraj:
            # Loading using mdtraj
            assert len(protein.children) == 2

            chain1 = protein.children[0]
            chain2 = protein.children[1]  # Guess what this is: CG Water

            # Asserting the main chains having the correct number of residues
            # as well number of atoms and bonds
            # Main protein chain
            assert len(chain1.children) == 306
            assert chain1.n_particles == 2367
            assert chain1.n_bonds == 2420

            # CG Water
            assert len(chain2.children) == 87
            assert chain2.n_particles == 87
            assert chain2.n_bonds == 0
        else:
            # Loading using parmed
            # Chains info is lossed
            assert len(protein.children) == 393

    @pytest.mark.parametrize(
        "extension",
        [
            ".xyz",
            ".pdb",
            ".mol2",
            ".gro",
            ".gsd",
            ".json",
            ".sdf",
        ],
    )
    def test_save_simple(self, ch3, extension):
        # Can't save gsd files with Windows
        if (
            extension == ".gsd"
            and not has_hoomd
            or extension == ".sdf"
            and not has_openbabel
        ):
            return True
        outfile = "methyl_out" + extension
        ch3.save(filename=outfile)
        assert os.path.exists(outfile)

    @pytest.mark.parametrize(
        "extension",
        [".xyz", ".pdb", ".mol2", ".json"],
    )
    def test_save_load_simple(self, ch3, extension):
        outfile = "methyl_out" + extension
        ch3.save(filename=outfile)
        ch3_new = mb.load(outfile)
        assert ch3_new.n_particles == ch3.n_particles
        assert np.allclose(ch3_new.xyz, ch3.xyz)
        ch3_names = [p.name for p in ch3.particles()]
        if extension == ".pdb":
            # PDB readers keep one atom per name, so repeated names are numbered
            ch3_names = ["C", "H1", "H2", "H3"]
        ch3_new_names = [p.name for p in ch3_new.particles()]
        assert set(ch3_names) == set(ch3_new_names)

    def test_save_json_loop(self, ethane):
        ethane.save("ethane.json", show_ports=True)
        ethane_copy = mb.load("ethane.json")
        assert ethane.n_particles == ethane_copy.n_particles
        assert ethane.n_bonds == ethane_copy.n_bonds
        assert len(ethane.children) == len(ethane_copy.children)

    def test_save_box(self, ch3):
        extensions = [".mol2", ".pdb", ".gro", ".sdf"]
        box_attributes = ["lengths"]
        custom_box = Box(lengths=[0.8, 0.8, 0.8], angles=[90, 90, 90])
        for ext in extensions:
            if ext == ".sdf" and not has_openbabel:
                continue
            outfile_padded = "padded_methyl" + ext
            outfile_custom = "custom_methyl" + ext
            ch3.save(filename=outfile_padded, box=None, overwrite=True)
            ch3.save(filename=outfile_custom, box=custom_box, overwrite=True)
            padded_ch3 = mb.load(outfile_padded)
            custom_ch3 = mb.load(outfile_custom)
            for attr in box_attributes:
                pad_attr = getattr(padded_ch3.get_boundingbox(), attr)
                custom_attr = getattr(custom_ch3.get_boundingbox(), attr)
                assert np.array_equal(pad_attr, custom_attr)

    def test_save_overwrite(self, ch3):
        extensions = [".mol2", ".xyz", ".gro"]
        for ext in extensions:
            outfile = "lyhtem" + ext
            ch3.save(filename=outfile)
            ch3.save(filename=outfile, overwrite=True)
            with pytest.raises(IOError):
                ch3.save(filename=outfile, overwrite=False)

    def test_save_resnames(self, ch3, h2o):
        system = Compound([ch3, h2o])
        system.save("resnames.gro", residues=["CH3", "H2O"])
        struct = pmd.load_file("resnames.gro")

        assert struct.residues[0].name == "CH3"
        assert struct.residues[1].name == "H2O"

    def test_save_resnames_single(self, c3, n4):
        system = Compound([c3, n4])
        system.save("resnames_single.gro", residues=["C3", "N4"])
        struct = pmd.load_file("resnames_single.gro")
        assert struct.residues[0].number == 1
        assert struct.residues[1].number == 2

    def test_check_for_overlap(self, ethane):
        ethane.box = mb.box.Box(lengths=[5, 5, 5])
        assert not ethane.check_for_overlap(excluded_bond_depth=0)
        overlap = ethane.check_for_overlap(excluded_bond_depth=0, minimum_distance=0.5)
        assert len(overlap) == ethane.n_particles * (ethane.n_particles - 1) / 2
        assert not ethane.check_for_overlap(
            excluded_bond_depth=0, minimum_distance=0.001
        )
        compound = mb.Compound([ethane, mb.clone(ethane)])
        overlap = compound.check_for_overlap(
            excluded_bond_depth=0, minimum_distance=0.5
        )
        assert len(overlap) == compound.n_particles * (compound.n_particles - 1) / 2

    def test_check_for_overlap_box_lengths(self, ethane):
        comp = mb.Compound([mb.clone(ethane), mb.clone(ethane)])
        comp.box = mb.box.Box(lengths=[2, 2, 2])
        with pytest.raises(ValueError):
            comp.check_for_overlap(excluded_bond_depth=1, minimum_distance=2.1)
        with pytest.raises(ValueError):
            comp.check_for_overlap(excluded_bond_depth=1, minimum_distance=1.0)

    def test_check_overlap_bond_depth(self):
        methane = mb.load("C", smiles=True)
        methane.box = mb.box.Box(lengths=[5, 5, 5])
        overlap = methane.check_for_overlap(
            excluded_bond_depth=0, minimum_distance=0.13
        )
        assert len(overlap) == 4
        assert not methane.check_for_overlap(
            excluded_bond_depth=1, minimum_distance=0.13
        )
        methane2 = mb.clone(methane)
        methane2.translate(np.array([5, 0, 0]))
        compound = mb.Compound([methane, methane2])
        compound.box = mb.box.Box(lengths=[5, 5, 5])
        assert not compound.check_for_overlap(
            excluded_bond_depth=2, minimum_distance=0.5
        )

    def test_check_overlap_chain(self):
        positions = [
            [0.10, 0.0, 0.0],
            [0.20, 0.0, 0.0],
            [0.30, 0.0, 0.0],
            [0.30, 0.10, 0.0],
            [0.20, 0.10, 0.0],
            [0.10, 0.10, 0.0],
        ]
        comp = mb.Compound()
        comp.box = mb.box.Box(lengths=[10, 10, 10])
        last_bead = None
        for pos in positions:
            bead = mb.Compound(pos=pos, name="A")
            comp.add(bead)
            if last_bead:
                comp.add_bond([bead, last_bead])
            last_bead = bead

        overlap = comp.check_for_overlap(excluded_bond_depth=4, minimum_distance=0.11)
        assert len(overlap) == 1
        assert overlap[0] == (0, 5)
        assert not comp.check_for_overlap(excluded_bond_depth=5, minimum_distance=0.11)

    def test_check_for_overlap_bad_inputs(self, ethane):
        with pytest.raises(ValueError):
            ethane.check_for_overlap(excluded_bond_depth=-2, minimum_distance=0.5)
        with pytest.raises(ValueError):
            ethane.check_for_overlap(excluded_bond_depth=2.4, minimum_distance=0.5)

    def test_clone_with_box(self, ethane):
        ethane.box = ethane.get_boundingbox()
        ethane.periodicity = (True, True, False)
        ethane_clone = mb.clone(ethane)
        assert np.all(ethane.xyz == ethane_clone.xyz)
        assert np.all(
            [p.name for p in ethane.particles()]
            == [p.name for p in ethane_clone.particles()]
        )
        assert len(ethane.children) == len(ethane_clone.children)
        assert ethane_clone.mass == ethane.mass
        assert ethane.periodicity == ethane_clone.periodicity

    def test_batch_add(self, ethane, h2o):
        compound = Compound()
        compound.add([ethane, h2o])
        assert compound.n_particles == 8 + 3
        assert compound.n_bonds == 7 + 2

    def test_init_with_subcompounds1(self, ethane):
        compound = Compound(ethane)
        assert compound.n_particles == 8
        assert compound.n_bonds == 7

    def test_init_with_subcompounds2(self, ethane, h2o):
        compound = Compound([ethane, h2o])
        assert compound.n_particles == 8 + 3
        assert compound.n_bonds == 7 + 2

    def test_init_with_subcompounds3(self, ethane, h2o):
        compound = Compound([ethane, [h2o, mb.clone(h2o)]])
        assert compound.n_particles == 8 + 2 * 3
        assert compound.n_bonds == 7 + 2 * 2

    def test_init_mass(self):
        element = mb.Compound(name="carbon", element="C")
        assert np.allclose(12.011, element.mass, atol=1e-5)

        bead = mb.Compound(name="A", mass=1.0)
        assert bead.mass == 1.0

        bead_overwrite = mb.Compound(name="A", element="C", mass=1.0)
        assert bead_overwrite.mass == 1.0

        bead_no_mass = mb.Compound(name="A")
        assert bead_no_mass.mass is None

    def test_init_with_bad_mass(self):
        with pytest.raises(MBuildError):
            a = mb.Compound(name="A")
            b = mb.Compound(name="B")
            mb.Compound(subcompounds=[a, b], mass=2.0)

        with pytest.raises(ValueError):
            mb.Compound(name="A", mass=-1.0)

    def test_init_with_bad_name(self):
        with pytest.raises(ValueError):
            Compound(name=1)

    def test_add_wrong_input(self, ethane):
        with pytest.raises(TypeError):
            ethane.add("water")

    def test_mass_property(self, h2o):
        methane = mb.load("C", smiles=True)
        assert np.allclose(methane.mass, 16.043, atol=1e-5)

        assert np.allclose(h2o.mass, 18.015, atol=1e-5)

        system = mb.fill_box(
            compound=h2o, n_compounds=5, box=[0.5, 0.5, 0.5], overlap=0.01
        )
        assert np.allclose(system.mass, 5 * h2o.mass, atol=1e-5)

    def test_mass_setter(self, ethane):
        comp = mb.Compound(name="A", mass=1.0)
        comp.mass = 2.0
        assert comp.mass == 2.0

        carbon = mb.Compound(name="carbon", element="C")
        carbon.mass = 1.0
        assert carbon.mass == 1.0

        carbon.mass = np.array(12.011)
        assert carbon.mass == 12.011

        carbon.mass = "1.0"
        assert carbon.mass == 1.0

        for p in ethane.particles():
            p.mass = 1.0
        assert ethane.mass == 8.0

    def test_mass_setter_wrong_input(self, methane):
        with pytest.raises(MBuildError):
            methane.mass = 1.0

        with pytest.raises(ValueError):
            methane[0].mass = -1.0

    def test_reset_parent_mass(self, methane):
        A = mb.Compound()
        A.mass = 1.0
        A.add(methane)
        assert A._mass == 0.0
        assert A.mass == methane.mass

    def test_mass_add_port(self):
        A = mb.Compound(mass=2.0)
        A.add(mb.Port())
        assert A.mass == 2.0

    def test_none_mass(self, caplog):
        A = mb.Compound()
        assert A.mass is None

        container = mb.Compound(subcompounds=[A])
        with caplog.at_level(logging.INFO, logger="mbuild"):
            container_mass = container.mass
            assert container_mass is None
        assert "Some particle of <Compound 1 particles, 0 bonds" in caplog.text

        A.mass = 1
        B = mb.Compound()
        container.add(B)
        with caplog.at_level(logging.WARNING, logger="mbuild"):
            container_mass = container.mass
            assert container_mass == A.mass == 1
        assert "Some particle of <Compound 1 particles, 0 bonds" in caplog.text

    def test_add_existing_parent(self, ethane, h2o):
        water_in_water = mb.clone(h2o)
        h2o.add(water_in_water)
        with pytest.raises(MBuildError):
            ethane.add(water_in_water)

    def test_add_label_exists(self, ethane, h2o):
        ethane.add(h2o, label="water")
        with pytest.raises(MBuildError):
            ethane.add(mb.clone(h2o), label="water")

    def test_list_flatten(self, h2o):
        from mbuild.compound import _flatten_list

        out = [a for a in _flatten_list(["one", "two", ["three", "four"]])]
        assert out == ["one", "two", "three", "four"]

        one = mb.clone(h2o)
        one.name = "one"
        two = mb.clone(h2o)
        two.name = "two"
        three = mb.clone(h2o)
        three.name = "three"
        four = mb.clone(h2o)
        four.name = "four"
        out = [a.name for a in _flatten_list([one, two, [three, four]])]

        assert out == ["one", "two", "three", "four"]

    def test_add_by_list(self, h2o):
        temp_comp = mb.Compound()
        comp_list = []
        label_list = []
        for j in range(5):
            comp_list.append(mb.clone(h2o))
            label_list.append("water[$]")
        temp_comp.add(comp_list, label=label_list)
        a = [k for k, v in temp_comp.labels.items()]
        assert a == [
            "all-waters",
            "water[0]",
            "water[1]",
            "water[2]",
            "water[3]",
            "water[4]",
        ]

        temp_comp = mb.Compound()
        comp_list = []
        label_list = ["water"]
        for j in range(5):
            comp_list.append(mb.clone(h2o))

        with pytest.raises(ValueError):
            temp_comp.add(comp_list, label=label_list)

    def test_set_pos(self, ethane):
        with pytest.raises(MBuildError):
            ethane.pos = [0, 0, 0]

    def test_xyz(self, ch3):
        xyz = ch3.xyz
        assert xyz.shape == (4, 3)

        xyz = ch3.xyz_with_ports
        assert xyz.shape == (12, 3)

    def test_xyz_setter_bad_shape(self):
        single_compound = Compound()
        with pytest.raises(ValueError):
            single_compound.xyz = np.zeros(shape=(4, 10))
        with pytest.raises(ValueError):
            single_compound.xyz_with_ports = np.zeros(shape=(4, 10))

    def test_particles_by_name(self, ethane):
        assert sum(1 for _ in ethane.particles()) == 8

        only_H = ethane.particles_by_name("H")
        assert sum(1 for _ in only_H) == 6

        only_C = ethane.particles_by_name("C")
        assert sum(1 for _ in only_C) == 2

    def test_particles_in_range(self, ethane):
        group = ethane.particles_in_range(ethane[0], 0.141)
        assert sum([1 for x in group if x.name == "H"]) == 3
        assert sum([1 for x in group if x.name == "C"]) == 2

        group = ethane.particles_in_range(ethane[0], 0.141, max_particles=4)
        assert sum([1 for x in group if x.name == "H"]) == 3
        assert sum([1 for x in group if x.name == "C"]) == 1

    def test_particles_in_range_sorted_uncapped(self):
        system = mb.Compound()
        for x in np.linspace(0.0, 0.29, 30):
            system.add(mb.Compound(name="A", pos=[x, 0.0, 0.0]))
        group = system.particles_in_range(system[0], 0.3)
        assert len(group) == 30
        assert list(group) == list(system.particles())
        assert system.box is None

    def test_particles_in_range_periodic(self):
        system = mb.Compound()
        system.add(mb.Compound(name="A", pos=[0.05, 0.5, 0.5]))
        system.add(mb.Compound(name="A", pos=[0.95, 0.5, 0.5]))
        system.box = mb.Box([1, 1, 1])
        system.periodicity = (True, True, True)
        assert len(system.particles_in_range(system[0], 0.15)) == 2
        system.periodicity = (False, False, False)
        assert len(system.particles_in_range(system[0], 0.15)) == 1

    def test_generate_bonds(self, ch3):
        ch3.generate_bonds("H", "H", dmin=0.01, dmax=2.0)
        assert ch3.n_bonds == 3 + 3

    def test_generate_bonds_no_box_unchanged(self, ch3):
        assert ch3.box is None
        ch3.generate_bonds("H", "H", dmin=0.01, dmax=0.2)
        assert ch3.n_bonds == 3 + 3
        assert ch3.box is None

    def test_generate_bonds_periodicity(self, ch3):
        bounding_box = ch3.get_boundingbox()

        ch3_clone = mb.clone(ch3)
        ch3_clone.box = mb.Box(lengths=[max(bounding_box.lengths) + 1] * 3)
        ch3_clone.periodicity = (True, True, True)
        ch3_clone.generate_bonds("H", "H", dmin=0.01, dmax=0.2)
        assert ch3_clone.n_bonds == 3 + 3

        ch3_clone2 = mb.clone(ch3)
        ch3_clone2.box = mb.Box(lengths=[max(bounding_box.lengths) + 1] * 3)
        ch3_clone2.periodicity = (True, True, False)
        ch3_clone2.generate_bonds("H", "H", dmin=0.01, dmax=0.2)
        assert ch3_clone2.n_bonds == 3 + 3

    def test_generate_bonds_across_boundary(self):
        system = mb.Compound()
        system.add(mb.Compound(name="C", element="C", pos=[0.05, 0.5, 0.5]))
        system.add(mb.Compound(name="C", element="C", pos=[0.95, 0.5, 0.5]))
        system.box = mb.Box([1, 1, 1])
        system.periodicity = (True, True, True)
        system.generate_bonds("C", "C", dmin=0.0, dmax=0.15)
        assert system.n_bonds == 1

        system.periodicity = (False, False, False)
        system.remove_bond(next(iter(system.bonds())))
        system.generate_bonds("C", "C", dmin=0.0, dmax=0.15)
        assert system.n_bonds == 0

    def test_generate_bonds_more_than_20_neighbors(self):
        center = mb.Compound(name="A", element="C", pos=[0.0, 0.0, 0.0])
        system = mb.Compound([center])
        for x, y, z in np.random.default_rng(0).uniform(-0.1, 0.1, (30, 3)):
            system.add(mb.Compound(name="B", element="H", pos=[x, y, z]))
        system.generate_bonds("A", "B", dmin=0.0, dmax=0.2)
        assert system.n_bonds == 30

    def test_generate_bonds_triclinic(self, ch3):
        ch3.box = mb.Box(lengths=[2.0, 2.0, 2.0], angles=[90.0, 90.0, 120.0])
        ch3.periodicity = (True, True, True)
        ch3.generate_bonds("H", "H", dmin=0.01, dmax=0.2)
        assert ch3.n_bonds == 3 + 3

    def test_generate_bonds_expected(self, ch3):
        bounding_box = ch3.get_boundingbox()
        ch3.box = mb.Box(lengths=[max(bounding_box.lengths) + 1] * 3)
        ch3.generate_bonds("H", "H", dmin=0.01, dmax=0.1)
        assert ch3.n_bonds == 3

    def test_generate_bonds_missing_name(self, ch3):
        ch3.generate_bonds("H", "N", dmin=0.0, dmax=1.0)
        assert ch3.n_bonds == 3

    def test_generate_bonds_mixed(self):
        carbon_atom = mb.Compound(name="C", element="C")

        grid_pattern = mb.Grid3DPattern(2, 2, 2)

        grid_pattern.scale([0.25, 0.25, 0.25])
        carbon_list = grid_pattern.apply(carbon_atom)
        co_system = mb.Compound(carbon_list)
        co_system.box = mb.Box([1, 1, 1])
        for i, child in enumerate(co_system.children):
            if i % 2 == 0:
                child.name = "O"
                child.element = "O"

        co_system.generate_bonds(name_a="C", name_b="O", dmin=0.0, dmax=0.16)
        assert co_system.n_bonds == 4

    def test_remove_from_box(self, ethane):
        n_ethanes = 5
        box = mb.fill_box(ethane, n_ethanes, [3, 3, 3])
        box.remove(box.children[3])

        n_ethanes -= 1
        assert box.n_particles == n_ethanes * ethane.n_particles
        assert len(box.children) == n_ethanes
        assert box.n_bonds == n_ethanes * ethane.n_bonds
        assert (
            len(
                [
                    meth.referenced_ports()
                    for eth in box.children
                    for meth in eth.children
                ]
            )
            == 2 * n_ethanes
        )

    def test_remove(self, ethane):
        # create and remove a subcompound

        ethane1 = mb.clone(ethane)
        hydrogens = ethane1.particles_by_name("H")
        ethane1.remove(hydrogens)

        assert ethane1.n_particles == 2
        assert ethane1.n_bonds == 1
        for part in ethane1.children:
            assert part.n_bonds == 0
            assert part.n_particles == 1
            assert len(part.children) == 4
        assert len(ethane1.children) == 2

        carbons = ethane1.particles_by_name("C")
        ethane1.remove(carbons)
        assert ethane1.n_particles == 1  # left with the highest Compound
        assert ethane1.n_direct_bonds == 0
        assert len(ethane1.children) == 0  # left with highest Compound

        # Test remove all particles belong to a single child of an Ethane
        ethane2 = mb.clone(ethane)
        CH3_particles = list(ethane2.children[0].particles())
        ethane2.remove(CH3_particles)
        assert len(ethane2.children) == 1
        assert len(ethane2.children[0].children) == 5  # 4 particles + 1 port

        # Test remove a subcompound
        ethane3 = mb.clone(ethane)
        ethane3.remove(ethane3.children[0])
        assert len(ethane3.children) == 1
        assert len(ethane3.children[0].children) == 5  # 4 particles + 1 port

        # Test remove an entire compound
        ethane4 = mb.clone(ethane)
        ethane4.remove(ethane4)
        assert ethane4.n_particles == 1  # left with the highest Compound
        assert ethane4.n_direct_bonds == 0
        assert len(ethane4.children) == 0  # left with highest Compound

        # Test remove one subcompound and part of another
        ethane5 = mb.clone(ethane)
        ethane5.remove(
            [particle for particle in ethane5.children[0].particles()]
            + [ethane5.children[1].children[0]]
        )
        assert ethane5.n_particles == 3  # three hydrogens
        assert ethane5.n_bonds == 0
        assert len(ethane5.children[0].children) == 6  # 3 hydrogens + 3 ports
        assert len(ethane5.children) == 1

        # Test to reset labels after hydrogens
        ethane6 = mb.clone(ethane)
        hydrogens = ethane6.particles_by_name("H")
        ethane6.remove(hydrogens, reset_labels=True)
        assert list(ethane6.labels.keys()) == [
            "methyl1",
            "methyl2",
        ]
        assert ethane6.available_ports() == []
        assert len(ethane6.all_ports()) == 6

    def test_remove_many(self, ethane):
        ethane.remove([ethane.children[0], ethane.children[1]])

        assert ethane.n_particles == 1
        assert ethane._n_particles() == 0
        assert ethane.n_direct_bonds == 0
        for part in ethane.children:
            assert isinstance(part, Port)

    @pytest.mark.parametrize("as_list", [True, False])
    def test_add_merges_bond_graphs(self, as_list):
        def carbonyl(y):
            comp = mb.Compound(name="CO")
            carbon = mb.Particle(name="C", element="C", pos=[0, y, 0])
            oxygen = mb.Particle(name="O", element="O", pos=[0.12, y, 0])
            comp.add([carbon, oxygen])
            comp.add_bond((carbon, oxygen), bond_order=2.0)
            return comp

        host = carbonyl(0.0)
        guests = [carbonyl(0.3), carbonyl(0.6)]
        if as_list:
            host.add(guests)
        else:
            for guest in guests:
                host.add(guest)

        assert host.n_bonds == 3
        assert set(host.bond_graph.nodes) == set(host.particles())
        for _, _, data in host.bonds(return_bond_order=True):
            assert data["bond_order"] == 2.0

    def test_remove_one_bonded_particle(self, ethane):
        hydrogen = next(iter(ethane.particles_by_name("H")))
        ethane.remove(hydrogen)

        assert ethane.n_bonds == 6
        assert hydrogen not in ethane.bond_graph
        assert all(hydrogen not in bond for bond in ethane.bonds())

    def test_remove_subcompound(self, ethane):
        methyl = ethane.children[0]
        ethane.remove(methyl)

        assert ethane.n_particles == 4
        assert ethane.n_bonds == 3
        assert len(ethane.children) == 1
        # Still contains a port
        assert len(ethane.children[0].children) == 5

        methyl = ethane.children[0]
        ethane.remove(methyl)

        assert ethane.n_particles == 1
        assert ethane._n_particles() == 0
        assert ethane.n_direct_bonds == 0
        assert len(ethane.children) == 0

    def test_set_bond_graph(self):
        compound = Compound()
        for i in range(5):
            compound.add(Compound(pos=[0.2 * i, 0, 0]))
        assert compound.n_bonds == 0
        compound.set_bond_graph(new_graph=nx.path_graph(5))
        assert compound.bond_graph.number_of_nodes() == 5
        assert compound.n_bonds == compound.bond_graph.number_of_edges() == 4
        for bond in compound.bonds(return_bond_order=True):
            assert bond[2]["bond_order"] == "unspecified"

    def test_set_bond_graph_mismatch(self):
        compound = Compound()
        for i in range(5):
            compound.add(Compound(pos=[0.2 * i, 0, 0]))
        with pytest.raises(ValueError):
            compound.set_bond_graph(new_graph=nx.path_graph(6))
        with pytest.raises(ValueError):
            compound.set_bond_graph(new_graph=nx.path_graph(4))

    def test_remove_no_bond_graph(self):
        compound = Compound()
        particle = Compound(name="C", pos=[0, 0, 0])
        compound.add(particle, "test-particle")
        compound.remove(particle)
        assert particle not in compound.particles()

    def test_remove_bond(self, ch3, caplog):
        ch_bond = next(iter(ch3.bonds()))
        ch3.remove_bond(ch_bond)
        assert ch3.n_bonds == 2
        with pytest.raises(MBuildError):
            ch3.remove_bond(ch_bond)

    def test_port_does_not_exist(self, ethane):
        with pytest.raises(MBuildError):
            ethane["not_port"]

    def test_center(self, methane):
        assert np.array_equal(methane.center, np.array([0, 0, 0]))
        for orientation in np.identity(3):
            separation = 0.2
            port = Port(anchor=methane[0], orientation=orientation)
            assert np.allclose(port.center, np.array([0.0, 0.0, 0.0]), atol=1e-15)
            port = Port(
                anchor=methane[0],
                orientation=orientation,
                separation=separation,
            )
            assert np.allclose(port.center, separation * orientation, atol=1e-15)
        np.random.seed(0)
        for orientation in np.random.rand(5, 3):
            port = Port(anchor=methane[0], orientation=orientation)
            assert np.allclose(port.center, np.array([0.0, 0.0, 0.0]), atol=1e-15)
            port = Port(
                anchor=methane[0],
                orientation=orientation,
                separation=separation,
            )
            assert np.allclose(
                port.center,
                separation * orientation / np.linalg.norm(orientation),
                atol=1e-15,
            )

    def test_single_particle(self):
        part = Particle(name="A")
        assert part.n_particles == 1
        assert len(list(part.particles())) == 1
        assert part.xyz.shape == (1, 3)
        assert part.root == part
        assert len(list(part.ancestors())) == 0
        assert next(part.particles_by_name("A")) == part

    def test_name(self):
        with pytest.raises(ValueError):
            Compound(name=1)

    def test_particle_in_particle(self):
        part = Particle(name="A")
        parent = Compound(part)

        assert part.n_particles == 1
        assert len(list(part.particles())) == 1
        assert part.xyz.shape == (1, 3)
        assert part.root == parent
        assert len(list(part.ancestors())) == 1
        assert next(part.particles_by_name("A")) == part

        assert parent.n_particles == 1
        assert len(list(parent.particles())) == 1
        assert parent.xyz.shape == (1, 3)
        assert parent.root == parent
        assert len(list(parent.ancestors())) == 0
        assert next(parent.particles_by_name("A")) == part

    def test_condense(self, ethane):
        ethanes = mb.Compound()
        ethanes.add(mb.clone(ethane))
        ethanes.add(mb.clone(ethane))
        system = mb.Compound()
        system.add(ethanes)
        system_hierarchy = system.print_hierarchy(show_tree=False)

        # Before we condese
        assert len(system.children) == 1
        assert len(ethanes.children) == 2
        assert system.n_bonds == 14
        assert system.n_particles == 16
        assert system_hierarchy.depth() == 4

        # Condense the Compound, returning a copy
        condensed = system.condense(inplace=False)
        condensed_hierarchy = condensed.print_hierarchy(show_tree=False)

        assert len(condensed.children) == 2
        assert condensed.n_bonds == 14
        assert condensed.n_particles == 16

        assert condensed_hierarchy.depth() == 3
        assert (
            condensed_hierarchy.to_json(with_data=False)
            == '{"Compound, 16 particles, 14 bonds, 2 children": {"children": [{"[Ethane x 2], 8 particles, 7 bonds, 2 children": {"children": [{"[CH3 x 2], 4 particles, 3 bonds, 4 children": {"children": ["[C x 1], 1 particles, 4 bonds, 0 children", "[H x 3], 1 particles, 1 bonds, 0 children"]}}]}}]}}'
        )

        # Condense the Compound in place
        system_copy = mb.clone(system)
        system_copy.condense(inplace=True)
        condensed_hierarchy2 = system_copy.print_hierarchy(show_tree=False)

        assert len(system_copy.children) == 2
        assert system_copy.n_bonds == 14
        assert system_copy.n_particles == 16
        assert condensed_hierarchy2.depth() == 3
        assert (
            condensed_hierarchy2.to_json(with_data=False)
            == '{"Compound, 16 particles, 14 bonds, 2 children": {"children": [{"[Ethane x 2], 8 particles, 7 bonds, 2 children": {"children": [{"[CH3 x 2], 4 particles, 3 bonds, 4 children": {"children": ["[C x 1], 1 particles, 4 bonds, 0 children", "[H x 3], 1 particles, 1 bonds, 0 children"]}}]}}]}}'
        )

        # add two particles that aren't bonded
        system.add(mb.Compound(name="C"))
        system.add(mb.Compound(name="C"))
        system_hierarchy = system.print_hierarchy(show_tree=False)

        assert len(system.children) == 3
        assert len(ethanes.children) == 2
        assert system.n_bonds == 14
        assert system.n_particles == 18
        assert system_hierarchy.depth() == 4

        # condense the system
        condensed = system.condense(inplace=False)
        condensed_hierarchy = condensed.print_hierarchy(show_tree=False)

        assert len(condensed.children) == 4
        assert condensed.n_bonds == 14
        assert condensed.n_particles == 18

        assert condensed_hierarchy.depth() == 3
        assert (
            condensed_hierarchy.to_json(with_data=False)
            == '{"Compound, 18 particles, 14 bonds, 4 children": {"children": ["[C x 2], 1 particles, 0 bonds, 0 children", {"[Ethane x 2], 8 particles, 7 bonds, 2 children": {"children": [{"[CH3 x 2], 4 particles, 3 bonds, 4 children": {"children": ["[C x 1], 1 particles, 4 bonds, 0 children", "[H x 3], 1 particles, 1 bonds, 0 children"]}}]}}]}}'
        )

    def test_condense_tip4p(self):
        # tip4p has a virtual site that doesn't have an explicit bond with other particles
        # this test is to ensure that this site doesn't get added twice when condense is called
        import mbuild.lib.molecules.water as water_models

        water = water_models.WaterTIP4P()
        water_list = []
        waters = mb.Compound()
        system = mb.Compound()
        for i in range(3):
            water_list.append(mb.clone(water))

        waters.add(water_list)
        system.add(waters)

        condensed = waters.condense(inplace=False)

        assert (
            condensed.print_hierarchy().to_json(with_data=False)
            == '{"Compound, 12 particles, 6 bonds, 3 children": {"children": [{"[WaterTIP4P x 3], 4 particles, 2 bonds, 4 children": {"children": ["[HW1 x 1], 1 particles, 1 bonds, 0 children", "[HW2 x 1], 1 particles, 1 bonds, 0 children", "[MW x 1], 1 particles, 0 bonds, 0 children", "[OW x 1], 1 particles, 2 bonds, 0 children"]}}]}}'
        )

    def test_flatten_eth(self, ethane):
        # Before flattening
        assert len(ethane.children) == 2
        assert ethane.n_particles == 8
        assert ethane.n_bonds == 7

        # Flatten with inplace = False
        copy = ethane.flatten(inplace=False)
        assert ethane.n_particles == copy.n_particles == len(copy.children)
        assert ethane.n_bonds == copy.n_bonds

        # After flattening
        ethane.flatten()
        assert len(ethane.children) == ethane.n_particles == 8
        assert ethane.n_bonds == 7

    def test_flatten_box_of_eth(self, ethane):
        box_of_eth = mb.fill_box(compound=ethane, n_compounds=2, box=[1, 1, 1])
        # Before flattening
        assert len(box_of_eth.children) == 2
        assert box_of_eth.n_bonds == 7 * 2
        assert box_of_eth.n_particles == 8 * 2

        # After flattening
        box_of_eth.flatten()
        assert len(box_of_eth.children) == box_of_eth.n_particles == 8 * 2
        assert box_of_eth.n_bonds == 7 * 2
        assert list(box_of_eth.labels.keys()) == [
            "all-Cs",
            "C[0]",
            "all-Hs",
            "H[0]",
            "H[1]",
            "H[2]",
            "C[1]",
            "H[3]",
            "H[4]",
            "H[5]",
            "C[2]",
            "H[6]",
            "H[7]",
            "H[8]",
            "C[3]",
            "H[9]",
            "H[10]",
            "H[11]",
        ]

    def test_flatten_then_fill_box(self, benzene):
        benzene.flatten(inplace=True)
        benzene_box = mb.packing.fill_box(compound=benzene, n_compounds=2, density=0.3)
        assert next(iter(benzene_box.particles())).root.bond_graph

    def test_flatten_with_port(self, ethane):
        ethane.remove(ethane[2])
        original_ports = ethane.all_ports()
        ethane.flatten()
        assert len(ethane.all_ports()) == len(original_ports)
        assert ethane.all_ports()[0] == original_ports[0]

    @pytest.mark.parametrize("inplace", [True, False])
    def test_flatten_keeps_bond_order(self, inplace):
        carbonyl = mb.Compound(name="CO")
        carbon = mb.Particle(name="C", element="C")
        oxygen = mb.Particle(name="O", element="O", pos=[0.12, 0, 0])
        carbonyl.add([carbon, oxygen])
        carbonyl.add_bond((carbon, oxygen), bond_order=2.0)
        other = mb.clone(carbonyl)
        other.translate([0, 0.3, 0])
        dimer = mb.Compound([carbonyl, other])
        first, second = dimer.children
        dimer.add_bond((first[0], second[0]), bond_order=1.0)

        flat = dimer.flatten(inplace=inplace)
        if inplace:
            flat = dimer
        orders = sorted(
            bond[2]["bond_order"] for bond in flat.bonds(return_bond_order=True)
        )
        assert flat.n_particles == len(flat.children) == 4
        assert orders == [1.0, 2.0, 2.0]

    @pytest.mark.skipif(not has_openbabel, reason="Open Babel not installed")
    def test_reload(self):
        # Create a compound and write it to file.
        p3ht1 = mb.load("CCCCCCC1=C(SC(=C1)C)C", smiles=True, backend="pybel")
        p3ht1.save("p3ht1.pdb")

        # Create another compound, rotate it and write it to file.
        p3ht2 = mb.load("CCCCCCC1=C(SC(=C1)C)C", smiles=True, backend="pybel")
        p3ht2.rotate(np.pi / 2, [0, 0, 1])
        p3ht2.save("p3ht2.pdb")

        # Load p3ht2.pdb into p3ht1, modifying the atom positions of p3ht1.
        p3ht1.update_coordinates("p3ht2.pdb")
        p3ht1.save("modified_p3ht1.pdb")

        assert p3ht1.n_particles == 33
        assert p3ht1.n_bonds == 33

    def test_to_smiles(self, ethane, benzene):
        # Test predefined molecule
        eth_smiles = "CC"
        benzene_smiles = "c1ccccc1"

        assert ethane.to_smiles() == eth_smiles
        assert benzene.to_smiles() == benzene_smiles

        # Test molecules loaded in with smiles string
        for smiles in ["CCO", "CC(O)O", "Cc1ccccc1"]:
            compound = mb.load(smiles, smiles=True)
            assert compound.to_smiles() == smiles

        aspirin = "CC(=O)Oc1ccccc1C(=O)O"
        assert mb.load(aspirin, smiles=True).to_smiles() == aspirin

    def test_to_smiles_charged(self):
        acetate = mb.load("CC(=O)[O-]", smiles=True)
        for bond in acetate.bonds():
            acetate.bond_graph.edges[bond]["bond_order"] = 0.0
        assert acetate.to_smiles() == "CC(=O)[O-]"

    def test_to_smiles_invalid_backend(self, ethane):
        with pytest.raises(NotImplementedError):
            ethane.to_smiles(backend="foo")

    @pytest.mark.parametrize("extension", [(".xyz"), (".pdb"), (".mol2"), (".gro")])
    def test_update_coordinates(self, ethane, extension):
        ethane_clone = mb.clone(ethane)
        ethane_clone.xyz += [1, 1, 1]

        fn = "ethane_clone" + extension
        ethane_clone.save(fn)
        ethane.update_coordinates(fn)

        new_file = mb.load(fn)
        assert np.allclose(ethane.xyz, ethane_clone.xyz, atol=1e-3)
        assert np.allclose(ethane.xyz, new_file.xyz)

    def test_update_coordinates_no_hierarchy(self):
        mycomp = Compound()
        myclone = mb.clone(mycomp)
        myclone.xyz += 1

        myclone.save("myclone.pdb", overwrite=True)

        assert np.allclose(mycomp.xyz, np.array([0, 0, 0]))
        mycomp.update_coordinates("myclone.pdb")
        assert np.allclose(mycomp.xyz, np.array([1, 1, 1]))
        ref = mb.load("myclone.pdb")
        assert np.allclose(mycomp.xyz, ref.xyz)

    @pytest.mark.skipif(not has_mdtraj, reason="MDTraj not installed")
    def test_to_trajectory(self, ethane, c3, n4):
        traj = ethane.to_trajectory()
        assert traj.n_atoms == 8
        assert traj.top.n_bonds == 7
        assert traj.n_chains == 1
        assert traj.n_residues == 1

        traj = ethane.to_trajectory(residues="CH3")
        assert traj.n_atoms == 8
        assert traj.top.n_bonds == 7
        assert traj.n_chains == 1
        assert traj.n_residues == 2
        assert "CH3" in [res.name for res in traj.top.residues]
        assert all(res.n_atoms == 4 for res in traj.top.residues)

        traj = ethane.to_trajectory(chains="CH3")
        assert traj.n_atoms == 8
        assert traj.top.n_bonds == 7
        assert traj.n_chains == 2
        assert traj.n_residues == 2
        assert all(chain.n_atoms == 4 for chain in traj.top.chains)
        assert all(chain.n_residues == 1 for chain in traj.top.chains)

        system = Compound([c3, n4])
        traj = system.to_trajectory(residues=["C", "N"])
        assert traj.n_atoms == 2
        assert traj.top.n_bonds == 0
        assert traj.n_chains == 1
        assert traj.n_residues == 2

        traj = system.to_trajectory(chains=["C", "N"])
        assert traj.n_atoms == 2
        assert traj.top.n_bonds == 0
        assert traj.n_chains == 2
        assert traj.n_residues == 2

        methyl = next(iter(ethane.children))
        traj = methyl.to_trajectory()
        assert traj.n_atoms == 4
        assert traj.top.n_bonds == 3
        assert traj.n_chains == 1
        assert traj.n_residues == 1

    @pytest.mark.skipif(not has_mdtraj, reason="MDTraj not installed")
    def test_box_mdtraj(self, ethane):
        box = Box(lengths=[4.0, 5.0, 6.0], angles=[90, 90, 90])
        assert ethane.box is None
        # (1) Specify box
        traj = ethane.to_trajectory(box=box)
        assert np.allclose(traj.unitcell_lengths, [4.0, 5.0, 6.0])
        # (2) Extract from bounding box
        assert ethane.box is None
        traj = ethane.to_trajectory()
        assert np.allclose(
            # Comparison in nm
            traj.unitcell_lengths,
            np.array(ethane.get_boundingbox().lengths) + 0.5,
        )
        # (3) Box as part of compound
        ethane.box = Box.from_mins_maxs_angles(
            mins=np.zeros(3), maxs=8.0 * np.ones(3), angles=[90.0, 90.0, 90.0]
        )
        traj = ethane.to_trajectory()
        assert np.allclose(traj.unitcell_lengths, np.asarray([8, 8, 8]))

    @pytest.mark.skipif(not has_mdtraj, reason="MDTraj not installed")
    def test_resnames_mdtraj(self, h2o, ethane):
        system = Compound([h2o, mb.clone(h2o), ethane])
        traj = system.to_trajectory(residues=["Ethane", "H2O"])
        residues = list(traj.top.residues)
        assert traj.n_residues == 3
        assert residues[0].name == "H2O"
        assert residues[1].name == "H2O"
        assert residues[2].name == "Ethane"

        traj = system.to_trajectory(residues="Ethane")
        residues = list(traj.top.residues)
        assert traj.n_residues == 2
        assert residues[0].name == "RES"
        assert residues[1].name == "Ethane"

        traj = system.to_trajectory(residues=["Ethane"])
        residues = list(traj.top.residues)
        assert traj.n_residues == 2
        assert residues[0].name == "RES"
        assert residues[1].name == "Ethane"

        traj = system.to_trajectory()
        residues = list(traj.top.residues)
        assert traj.n_residues == 1
        assert residues[0].name == "RES"

    @pytest.mark.skipif(not has_mdtraj, reason="MDTraj not installed")
    def test_chainnames_mdtraj(self, h2o, ethane):
        system = Compound([h2o, mb.clone(h2o), ethane])
        traj = system.to_trajectory(chains=["Ethane", "H2O"])
        assert traj.n_chains == 3

        traj = system.to_trajectory(chains="Ethane")
        assert traj.n_chains == 2

        traj = system.to_trajectory(chains=["Ethane"])
        assert traj.n_chains == 2

        traj = system.to_trajectory()
        assert traj.n_chains == 1

    @pytest.mark.skipif(not has_mdtraj, reason="MDTraj not installed")
    def test_mdtraj_box(self, h2o):
        compound = Compound()
        compound.add(h2o)
        tilted_box = Box(lengths=[2.0, 2.0, 2.0], angles=[60.0, 80.0, 100.0])
        trajectory = compound.to_trajectory(box=tilted_box)
        assert np.all(np.isclose(trajectory.unitcell_lengths, [2.0, 2.0, 2.0]))
        assert np.all(np.isclose(trajectory.unitcell_angles, [60.0, 80.0, 100.0]))

    @pytest.mark.skipif(not has_coxeter, reason="coxeter is not installed")
    def test_coxeter_conversion(self):
        from coxeter.families import PlatonicFamily

        from mbuild.conversion import from_coxeter

        shape = PlatonicFamily.get_shape("Cube")
        cube = from_coxeter(shape=shape, ref_length=0.5)

        assert cube.n_particles == len(shape.vertices)
        assert cube.n_bonds == len(shape.edges)

        indices = {id(p): i for i, p in enumerate(cube.particles())}
        bonds = {
            frozenset((indices[id(p1)], indices[id(p2)])) for p1, p2 in cube.bonds()
        }
        assert bonds == {frozenset(edge) for edge in shape.edges}

        bond_lengths = [np.linalg.norm(p1.pos - p2.pos) for p1, p2 in cube.bonds()]
        assert np.allclose(max(bond_lengths), 0.5)

    @pytest.mark.skipif(not has_coxeter, reason="coxeter is not installed")
    def test_coxeter_conversion_names(self):
        from coxeter.families import PlatonicFamily

        from mbuild.conversion import from_coxeter

        shape = PlatonicFamily.get_shape("Tetrahedron")

        tet = from_coxeter(shape=shape)
        assert all(p.element is None for p in tet.particles())

        tet = from_coxeter(shape=shape, element="C")
        assert all(p.name == "C" for p in tet.particles())
        assert all(p.element.symbol == "C" for p in tet.particles())

        tet = from_coxeter(shape=shape, element="C", name="_A")
        assert all(p.name == "_A" for p in tet.particles())
        assert all(p.element.symbol == "C" for p in tet.particles())

        tet = from_coxeter(shape=shape, name="_A")
        assert all(p.name == "_A" for p in tet.particles())
        assert all(p.element is None for p in tet.particles())

    def test_parmed_conversion(self, ethane, h2o):
        compound = Compound([ethane, h2o])

        structure = compound.to_parmed()
        assert structure.title == "Compound"

        structure = compound.to_parmed(title="eth_h2o")
        assert structure.title == "eth_h2o"

        assert len(structure.atoms) == 11
        assert len([at for at in structure.atoms if at.element == 6]) == 2
        assert len([at for at in structure.atoms if at.element == 1]) == 8
        assert len([at for at in structure.atoms if at.element == 8]) == 1

        assert len(structure.bonds) == 9

        assert sum(len(res.atoms) for res in structure.residues) == len(structure.atoms)

        compound2 = Compound()
        compound2.from_parmed(structure)

        assert compound2.n_particles == 11
        assert len([at for at in compound2.particles() if at.name == "C"]) == 2
        assert len([at for at in compound2.particles() if at.name == "H"]) == 8
        assert len([at for at in compound2.particles() if at.name == "O"]) == 1

        assert compound2.n_bonds == 9

        compound3 = mb.clone(compound2)
        compound3.xyz = np.random.random(compound3.xyz.shape)
        compound3.from_parmed(structure, coords_only=True)

        assert np.allclose(compound2.xyz, compound3.xyz)

    def test_box_parmed(self, ethane):
        box = Box(lengths=[4.0, 5.0, 6.0], angles=[90, 90, 90])
        assert ethane.box is None
        # (1) Specify box
        pmd = ethane.to_parmed(box=box)
        assert np.allclose(
            # Comparison in nm
            0.1 * pmd.box[0:3],
            box.lengths,
        )

        # (2) Extract from bounding box
        assert ethane.box is None
        pmd = ethane.to_parmed()
        assert np.allclose(
            # Comparison in nm
            0.1 * pmd.box[0:3],
            np.array(ethane.get_boundingbox().lengths) + 0.5,
        )

        # (3) Extract from self.box
        ethane.box = box
        pmd = ethane.to_parmed()
        assert ethane.box is not None
        assert np.allclose(
            # Comparison in nm
            0.1 * pmd.box[0:3],
            ethane.box.lengths,
        )

    def test_fillbox_then_parmed(self):
        # This test would fail with the old to_parmed code (pre PR #699)

        bead = Compound(name="Bead")
        box = Box.from_mins_maxs_angles(
            mins=(2, 2, 2), maxs=(3, 3, 3), angles=(90.0, 90.0, 90.0)
        )
        bead_box = mb.fill_box(bead, 100, box=[2, 2, 2, 3, 3, 3], overlap=0.01)
        bead_box_in_pmd = bead_box.to_parmed(box=box)

        assert isinstance(bead_box_in_pmd, pmd.Structure)
        assert len(bead_box_in_pmd.atoms) == 100
        assert (
            bead_box_in_pmd.box == np.array([10.0, 10.0, 10.0, 90.0, 90.0, 90.0])
        ).all()

    def test_resnames_parmed(self, h2o, ethane):
        system = Compound([h2o, mb.clone(h2o), ethane])
        struct = system.to_parmed(
            residues=["Ethane", "H2O"],
            infer_residues=True,
        )
        assert len(struct.residues) == 3
        assert struct.residues[0].name == "H2O"
        assert struct.residues[1].name == "H2O"
        assert struct.residues[2].name == "Ethane"
        assert sum(len(res.atoms) for res in struct.residues) == len(struct.atoms)

        struct = system.to_parmed(residues="Ethane", infer_residues=True)
        assert len(struct.residues) == 2
        assert struct.residues[0].name == "RES"
        assert struct.residues[1].name == "Ethane"
        assert sum(len(res.atoms) for res in struct.residues) == len(struct.atoms)

        struct = system.to_parmed(
            infer_residues=False,
        )
        assert len(struct.residues) == 1
        assert struct.residues[0].name == "RES"
        assert sum(len(res.atoms) for res in struct.residues) == len(struct.atoms)

        struct = system.to_parmed(infer_residues=True)
        assert len(struct.residues) == 3
        assert struct.residues[0].name == "H2O"
        assert struct.residues[1].name == "H2O"
        assert struct.residues[2].name == "Ethane"
        assert sum(len(res.atoms) for res in struct.residues) == len(struct.atoms)

        struct = system.to_parmed(
            infer_residues=True,
            infer_residues_kwargs={"segment_level": 1},
        )
        assert len(struct.residues) == 4
        assert struct.residues[0].name == "H2O"
        assert struct.residues[1].name == "H2O"
        assert struct.residues[2].name == "CH3"
        assert struct.residues[3].name == "CH3"
        assert sum(len(res.atoms) for res in struct.residues) == len(struct.atoms)

        errmsg = "`segment_level` must be greater than zero."
        with pytest.raises(ValueError, match=errmsg):
            system.to_parmed(
                infer_residues=True,
                infer_residues_kwargs={"segment_level": -1},
            )

        struct = system.to_parmed(
            infer_residues=True,
            infer_residues_kwargs={
                "segment_level": 1,
                "include_base_level": True,
            },
        )
        assert len(struct.residues) == 8
        assert struct.residues[0].name == "O"
        assert struct.residues[1].name == "H"
        assert struct.residues[2].name == "H"
        assert struct.residues[3].name == "O"
        assert struct.residues[4].name == "H"
        assert struct.residues[5].name == "H"
        assert struct.residues[6].name == "CH3"
        assert struct.residues[7].name == "CH3"
        assert sum(len(res.atoms) for res in struct.residues) == len(struct.atoms)

    def test_resnames_parmed_cg(self, benzene_from_SMILES, hexane):
        # a simple CG hexane: two bonded "Alkane" beads under a "Hexane" parent
        cg = mb.Compound(name="Hexane")
        beads = [mb.Compound(name="Alkane"), mb.Compound(name="Alkane")]
        cg.add(beads)
        cg.add_bond((beads[0], beads[1]))

        # test single cg molecule
        struct = cg.to_parmed()
        assert len(struct.residues) == 1

        # test multiple cg molecules
        system = mb.Compound([mb.clone(cg), mb.clone(cg)])
        struct = system.to_parmed(infer_residues=True)
        assert len(struct.residues) == 2

        # test hierarchical cg molecules to depth 1
        two_beads = mb.Compound([mb.clone(cg), mb.clone(cg)])
        two_beads.add_bond((two_beads.children[0][0], two_beads.children[1][0]))
        bonded_beads = two_beads
        two_bonded_beads = mb.Compound([mb.clone(bonded_beads), mb.clone(bonded_beads)])
        struct = two_bonded_beads.to_parmed(
            infer_residues=True,
            infer_residues_kwargs={"segment_level": 1},
        )
        assert len(struct.residues) == 4
        assert struct.residues[0].name == "Hexane"

        # test cg molecules to depth 2
        struct = two_bonded_beads.to_parmed(
            infer_residues=True,
            infer_residues_kwargs={"segment_level": 2},
        )
        assert len(struct.residues) == 4

        # test cg molecules to depth 2 with base_level
        struct = two_bonded_beads.to_parmed(
            infer_residues=True,
            infer_residues_kwargs={
                "segment_level": 2,
                "include_base_level": True,
            },
        )
        assert len(struct.residues) == 8
        assert struct.residues[0].name == "Alkane"

        # test cg molecules with no infer residues
        box_beads = mb.Compound([mb.clone(cg), mb.clone(cg)])
        struct = box_beads.to_parmed(
            infer_residues=False,
        )
        assert len(struct.residues) == 1
        assert struct.residues[0].name == "RES"

        # test mixed cg atomistic systems
        mixed_molecules_box = mb.Compound(
            [
                mb.clone(bonded_beads),
                mb.clone(bonded_beads),
                benzene_from_SMILES,
            ]
        )
        struct = mixed_molecules_box.to_parmed(
            infer_residues=True,
            infer_residues_kwargs={"segment_level": 1},
        )
        assert len(struct.residues) == 5

        # test uneven hierarchies
        uneven_box = mb.Compound(
            [
                mb.clone(two_bonded_beads),
                mb.clone(two_bonded_beads),
                mb.clone(benzene_from_SMILES),
                mb.clone(benzene_from_SMILES),
                mb.fill_box(hexane, 2, box=mb.Box([5, 5, 5])),
            ]
        )
        struct = uneven_box.to_parmed(
            infer_residues=True,
        )
        assert len(struct.residues) == 5
        struct = uneven_box.to_parmed(
            infer_residues=True,
            infer_residues_kwargs={"segment_level": 1},
        )
        assert len(struct.residues) == 14
        struct = uneven_box.to_parmed(
            infer_residues=True,
            infer_residues_kwargs={"segment_level": 2},
        )
        assert len(struct.residues) == 14
        struct = uneven_box.to_parmed(
            infer_residues=True,
            infer_residues_kwargs={
                "segment_level": 2,
                "include_base_level": True,
            },
        )
        # two_bonded beads should generate 8 residues (gets down to particle level) (16 total)
        # benzene gets down to particle levels (24 total)
        # hexane is goes from polymer down to monomer level. Made from two propyl groups which gives two monomers (4 total)
        assert (
            len(struct.residues)
            == 2 * two_bonded_beads.n_particles
            + 2 * benzene_from_SMILES.n_particles
            + 2 * len(hexane.children)
        )

    def test_parmed_element_guess(self, caplog):
        compound = Particle(name="foobar")
        with caplog.at_level(logging.WARNING, logger="mbuild"):
            _ = compound.to_parmed()
        assert (
            "No element attribute associated with '<foobar pos=([0. 0. 0.]), 0 bonds"
            in caplog.text
        )

        compound = Particle(name="XXXXXX")
        with caplog.at_level(logging.WARNING, logger="mbuild"):
            _ = compound.to_parmed()
        assert (
            "No element attribute associated with '<foobar pos=([0. 0. 0.]), 0 bonds"
            in caplog.text
        )

    def test_parmed_box(self, h2o):
        compound = Compound()
        compound.add(h2o)
        tilted_box = Box(lengths=[2.0, 2.0, 2.0], angles=[90.0, 90.0, 120.0])
        structure = compound.to_parmed(box=tilted_box)
        assert np.all(np.isclose(structure.box, [20, 20, 20, 90.0, 90.0, 120.0]))

    def test_parmed_box_with_periodicity(self, h2o):
        compound = Compound()
        compound.add(h2o)
        compound.box = Box(lengths=[2.0, 2.0, 2.0], angles=[90.0, 90.0, 120.0])
        structure = compound.to_parmed()
        assert np.all(np.isclose(structure.box, [20, 20, 20, 90.0, 90.0, 120.0]))

    def test_min_periodic_dist(self, ethane):
        compound = Compound(ethane)
        C_pos = np.array([atom.pos for atom in list(compound.particles_by_name("C"))])
        assert round(compound.min_periodic_distance(C_pos[0], C_pos[1]), 2) == 0.14
        compound.box = Box(lengths=[0.2, 0.2, 0.2], angles=[90, 90, 90])
        assert round(compound.min_periodic_distance(C_pos[0], C_pos[1]), 2) == 0.06

    def test_min_periodic_dist_multiple_box_lengths(self):
        compound = Compound()
        compound.box = Box(lengths=[2.0, 2.0, 2.0], angles=[90, 90, 90])
        dist = compound.min_periodic_distance(
            np.array([0.0, 0.0, 0.0]), np.array([4.5, 0.0, 0.0])
        )
        assert np.isclose(dist, 0.5)
        dists = compound.min_periodic_distance(
            np.array([0.0, 0.0, 0.0]), np.array([[1.5, 0.0, 0.0], [0.0, 3.8, 0.0]])
        )
        assert np.allclose(dists, [0.5, 0.2])

    def test_bond_graph(self, ch3):
        compound = Compound()
        compound.add(ch3)
        assert compound.n_bonds == 3
        assert all(
            compound.bond_graph.has_node(particle) for particle in ch3.particles()
        )

        ch3_nobonds = mb.clone(ch3)
        bonds_list = list(ch3_nobonds.bonds())
        for bond in bonds_list:
            ch3_nobonds.remove_bond(bond)
        compound.add(ch3_nobonds)
        assert compound.n_bonds == 3
        assert all(
            compound.bond_graph.has_node(particle)
            for particle in ch3_nobonds.particles()
        )
        assert not any(
            compound.bond_graph.has_edge(bond[0], bond[1]) for bond in bonds_list
        )
        assert compound.bond_graph.has_edge

        carbons = list(compound.particles_by_name("C"))
        compound.add_bond((carbons[0], carbons[1]))
        assert compound.n_bonds == 4
        assert all(compound.bond_graph.has_node(particle) for particle in carbons)
        assert any(
            compound.bond_graph.has_node(particle)
            for particle in ch3_nobonds.particles()
        )

        compound.remove_bond((carbons[0], carbons[1]))
        assert all(
            compound.bond_graph.has_node(particle)
            for particle in ch3_nobonds.particles()
        )

    def test_is_independent(self):
        from mbuild.lib.molecules import WaterSPC

        # Test the normal case
        box_of_water = mb.fill_box(WaterSPC(), n_compounds=100, box=[3, 3, 3])
        assert box_of_water.is_independent()

        for particle in box_of_water.particles():
            assert not particle.is_independent()

        for child in box_of_water.children:
            assert child.is_independent()

        # Test the case where there is no bond
        top_comp = mb.Compound(name="top")
        mid_comp = mb.Compound(name="mid")
        bot_comp = mb.Compound(name="bot")

        top_comp.add(mid_comp)
        mid_comp.add(bot_comp)

        assert top_comp.is_independent()
        assert mid_comp.is_independent()
        assert bot_comp.is_independent()

    def test_is_independent_progression(self):
        from mbuild.lib.moieties import CH3

        ch3_1 = CH3()
        ch3_2 = CH3()
        assert ch3_1.is_independent()
        assert ch3_2.is_independent()

        eth = mb.Compound()
        eth.add(ch3_1, "methyl1")
        eth.add(ch3_2, "methyl2")
        assert ch3_1.is_independent()
        assert ch3_2.is_independent()

        mb.force_overlap(eth["methyl1"], eth["methyl1"]["up"], eth["methyl2"]["up"])
        assert not ch3_1.is_independent()
        assert not ch3_2.is_independent()

        eth.remove_bond(list(eth.particles_by_name("C")))
        assert ch3_1.is_independent()
        assert ch3_2.is_independent()

    def test_update_coords_update_ports(self, ch2):
        distances = np.round(
            [
                ch2.min_periodic_distance(port.pos, ch2[0].pos)
                for port in ch2.referenced_ports()
            ],
            5,
        )
        orientations = np.round(
            [port.pos - port.anchor.pos for port in ch2.referenced_ports()], 5
        )

        ch2_clone = mb.clone(ch2)
        ch2_clone[0].pos += [1, 1, 1]
        ch2_clone.save("ch2-shift.pdb")

        ch2.update_coordinates("ch2-shift.pdb")
        updated_distances = np.round(
            [
                ch2.min_periodic_distance(port.pos, ch2[0].pos)
                for port in ch2.referenced_ports()
            ],
            5,
        )
        updated_orientations = np.round(
            [port.pos - port.anchor.pos for port in ch2.referenced_ports()], 5
        )

        assert np.array_equal(distances, updated_distances)
        assert np.array_equal(orientations, updated_orientations)

    def test_charge(self, ch2, ch3):
        compound = Compound(charge=2.0)
        assert compound.charge == 2.0
        compound2 = Compound()
        assert compound2.charge is None

        ch2[0].charge = 0.5
        ch2[1].charge = -0.25
        ch3[0].charge = 1.0
        compound.add([ch2, ch3])
        assert compound.charge == 1.25
        assert ch2.charge == 0.25
        assert compound[0].charge == 0.5

        with pytest.raises(AttributeError):
            compound.charge = 2.0

    def test_charge_subcompounds(self, ch2, ch3):
        ch2[0].charge = 0.5
        ch2[1].charge = -0.25
        compound = Compound(subcompounds=ch2)
        assert compound.charge == 0.25

        with pytest.raises(MBuildError):
            Compound(subcompounds=ch3, charge=1.0)

    def test_formal_charge(self, ch2, ch3):
        assert Compound(formal_charge=-1).formal_charge == -1
        assert Compound().formal_charge is None

        ch2[0].formal_charge = 1
        ch3[0].formal_charge = -1
        ch3[1].formal_charge = -1
        compound = Compound([ch2, ch3])
        assert compound.formal_charge == -1
        assert ch2.formal_charge == 1
        assert compound[0].formal_charge == 1

        with pytest.raises(AttributeError):
            compound.formal_charge = 0
        with pytest.raises(MBuildError):
            Compound(subcompounds=mb.clone(ch2), formal_charge=1)

    @pytest.mark.parametrize("value", [0.5, "1", True])
    def test_formal_charge_not_whole_number(self, value):
        with pytest.raises(ValueError):
            Compound(formal_charge=value)

    def test_formal_charge_numpy_integer(self):
        particle = Compound()
        particle.formal_charge = np.int64(2)
        assert particle.formal_charge == 2
        assert isinstance(particle.formal_charge, int)

    def test_residue_attributes(self, ch3):
        assert ch3.residue_number is None
        assert ch3.insertion_code is None
        assert ch3.chain_id is None
        ch3.residue_number = np.int64(48)
        ch3.insertion_code = "A"
        ch3.chain_id = "B"
        copy = mb.clone(ch3)
        assert (copy.residue_number, copy.insertion_code, copy.chain_id) == (
            48,
            "A",
            "B",
        )

    @pytest.mark.parametrize(
        "attribute, value",
        [
            ("residue_number", 1.5),
            ("residue_number", True),
            ("insertion_code", "AB"),
            ("insertion_code", 1),
            ("chain_id", ""),
        ],
    )
    def test_residue_attributes_invalid(self, attribute, value):
        with pytest.raises(ValueError):
            setattr(Compound(), attribute, value)

    def test_clone_keeps_formal_charge(self, ch3):
        ch3[0].formal_charge = 1
        copy = mb.clone(ch3)
        assert copy[0].formal_charge == 1
        assert copy.formal_charge == 1

    def test_charge_neutrality_warn(self, benzene, caplog):
        benzene[0].charge = 0.25
        with caplog.at_level(logging.INFO, logger="mbuild"):
            benzene.save("charge-test.mol2")
        assert "System is not charge neutral. Total charge is 0.3118." in caplog.text

    def test_none_charge(self, caplog):
        A = mb.Compound()
        assert A.charge is None

        A.charge = 1
        B = mb.Compound()
        container = mb.Compound(subcompounds=[A, B])
        assert A.charge == 1
        assert B.charge is None
        with caplog.at_level(logging.INFO, logger="mbuild"):
            container_charge = container.charge
            assert container_charge == 1
        assert (
            "does not have a charge. They will not be accounted for during this calculation"
            in caplog.text
        )

    def test_clone_outside_containment(self, ch2, ch3):
        compound = Compound()
        compound.add(ch2)
        mb.force_overlap(ch3, ch3["up"], ch2["up"])
        with pytest.raises(MBuildError):
            mb.clone(ch3)

    def test_load_nonelement_mol2(self):
        mb.load(get_fn("benzene-nonelement.mol2"), backend="mdtraj")
        mb.load(get_fn("benzene-nonelement.mol2"), backend="parmed")

    def test_load_nonatom_mdtraj_mol2(self):
        # First atom name and element are incorrect
        # Loading with MDTraj should raise an error
        with pytest.raises(KeyError):
            mb.load(get_fn("benzene-nonatom-nonelement.mol2"), backend="mdtraj")

    def test_siliane_bond_number(self, silane):
        assert silane.n_bonds == 4

    def test_add_bond_remove_ports(self, hydrogen):
        h_clone = mb.clone(hydrogen)
        h2 = Compound(subcompounds=(hydrogen, h_clone))
        assert len(h2.all_ports()) == 2
        assert len(hydrogen.all_ports()) == 1
        assert len(h_clone.all_ports()) == 1

        mb.force_overlap(h_clone, h_clone["up"], hydrogen["up"])
        assert len(h2.all_ports()) == 0
        assert len(hydrogen.all_ports()) == 0
        assert len(h_clone.all_ports()) == 0

    def test_pruning_ghost_ports(self, ethane):
        eth1 = ethane
        h1 = eth1.particles_by_name("H")
        eth1.remove(h1)
        assert len(eth1.all_ports()) == 6
        for port in eth1.all_ports():
            assert port.anchor in list(eth1.particles())

        eth2 = mb.load("CC", smiles=True)
        h2 = eth2[-1]
        eth2.remove(h2)
        assert len(eth2.all_ports()) == len(eth2.available_ports()) == 1
        assert eth2.all_ports()[0] is eth2.available_ports()[0]

    def test_remove_bond_add_ports(self, hydrogen):
        h_clone = mb.clone(hydrogen)
        h2 = Compound(subcompounds=(hydrogen, h_clone))
        mb.force_overlap(h_clone, h_clone["up"], hydrogen["up"])
        h2.remove_bond((h2[0], h2[1]))
        assert len(h2.all_ports()) == 2
        assert len(hydrogen.all_ports()) == 1
        assert len(h_clone.all_ports()) == 1

    def test_reconnect_keeps_structure_x(self, chf, connect_and_reconnect):
        bond_vector = np.array([1, 0, 0])
        angle1, angle2 = connect_and_reconnect(chf, bond_vector)
        assert np.isclose(angle1, angle2, atol=1e-6)

    def test_reconnect_keeps_structure_y(self, chf, connect_and_reconnect):
        chf.spin(np.pi / 2, [1, 0, 0])
        bond_vector = np.array([0, 1, 0])
        angle1, angle2 = connect_and_reconnect(chf, bond_vector)
        assert np.isclose(angle1, angle2, atol=1e-6)

    def test_reconnect_keeps_structure_z(self, chf, connect_and_reconnect):
        bond_vector = np.array([0, 0, 1])
        angle1, angle2 = connect_and_reconnect(chf, bond_vector)
        assert np.isclose(angle1, angle2, atol=1e-6)

    def test_reconnect_keeps_structure_random(self, chf, connect_and_reconnect):
        np.random.seed(92)
        for _ in range(5):
            bond_vector = np.random.random(3) - 0.5
            angle1, angle2 = connect_and_reconnect(chf, bond_vector)
            assert np.isclose(angle1, angle2, atol=1e-6)

    @pytest.mark.skipif(not has_openbabel, reason="Open Babel not installed")
    def test_smarts_from_string(self):
        p3ht = mb.load("CCCCCCC1=C(SC(=C1)C)C", smiles=True, backend="pybel")
        assert p3ht.n_bonds == 33
        assert p3ht.n_particles == 33

    @pytest.mark.skipif(not has_openbabel, reason="Open Babel not installed")
    def test_smarts_from_file(self):
        p3ht = mb.load(get_fn("p3ht.smi"), smiles=True, backend="pybel")
        assert p3ht.n_bonds == 33
        assert p3ht.n_particles == 33

    @pytest.mark.skipif(not has_networkx, reason="NetworkX is not installed")
    def test_to_networkx(self):
        comp = Compound()
        comp.name = "Parent"

        for n in range(2):
            child = Compound()
            child.name = f"c_{n}"
            comp.add(child)
            for m in range(3):
                child_child = Compound()
                child_child.name = f"c_{m}_{n}"
                child.add(child_child)

        graph = comp.to_networkx()

        assert graph.number_of_edges() == 8
        assert graph.number_of_nodes() == 9

        assert all(isinstance(n, Compound) for n in graph.nodes())

    @pytest.mark.skipif(not has_networkx, reason="NetworkX is not installed")
    def test_to_networkx_no_hierarchy(self):
        comp = Compound()
        comp.name = "Parent"

        graph = comp.to_networkx()

        assert graph.number_of_edges() == 0
        assert graph.number_of_nodes() == 1

        assert all(isinstance(n, Compound) for n in graph.nodes())

    @pytest.mark.skipif(not has_networkx, reason="NetworkX is not installed")
    def test_to_networkx_names_only(self):
        comp = Compound()
        comp.name = "Parent"

        for n in range(2):
            child = Compound()
            child.name = f"c_{n}"
            comp.add(child)
            for m in range(3):
                child_child = Compound()
                child_child.name = f"c_{m}_{n}"
                child.add(child_child)

        graph = comp.to_networkx(names_only=True)

        assert graph.number_of_edges() == 8
        assert graph.number_of_nodes() == 9

        assert all(isinstance(n, str) for n in graph.nodes())

    @pytest.mark.skipif(not has_mdtraj, reason="MDTraj not installed")
    def test_from_trajectory(self):
        if has_mdtraj:
            mdtraj = import_("mdtraj")
        comp = Compound()
        traj = mdtraj.load(get_fn("spc.pdb"))
        comp.from_trajectory(traj)
        assert comp.children[0].name == "SPC"

    def test_from_parmed(self):
        comp = Compound()
        struc = pmd.load_file(get_fn("spc.pdb"))
        comp.from_parmed(struc)
        assert comp.children[0].name == "SPC"
        comp.save("test.pdb", residues=["SPC"])
        struc2 = pmd.load_file("test.pdb")
        assert struc2.residues[0].name == struc.residues[0].name

    @pytest.mark.skipif(not has_mdtraj, reason="MDTraj not installed")
    def test_complex_from_trajectory(self):
        if has_mdtraj:
            mdtraj = import_("mdtraj")
        comp = Compound()
        traj = mdtraj.load(get_fn("pro_but.pdb"))
        comp.from_trajectory(traj)
        assert comp.children[0].children[0].name == "pro"
        assert comp.children[1].children[0].name == "but"

    def test_complex_from_parmed(self):
        comp = Compound()
        struc = pmd.load_file(get_fn("pro_but.pdb"))
        comp.from_parmed(struc)
        assert comp.children[0].name == "pro"
        assert comp.children[1].name == "but"

    def test_multichain_from_parmed(self):
        struc = pmd.Structure()
        for chain, resnames in (("A", ["ALA", "GLY"]), ("B", ["SER"])):
            for resnum, resname in enumerate(resnames, start=1):
                atom = pmd.Atom(name="CA", atomic_number=6)
                atom.xx, atom.xy, atom.xz = len(struc.atoms), 0.0, 0.0
                struc.add_atom(atom, resname, resnum, chain=chain)
        struc.bonds.append(pmd.Bond(struc.atoms[1], struc.atoms[2], order=1.0))

        comp = Compound()
        comp.from_parmed(struc)
        assert list(comp.labels) == ["all-chains", "chain[0]", "chain[1]"]
        assert [res.name for res in comp["chain[0]"].children] == ["ALA", "GLY"]
        assert [res.name for res in comp["chain[1]"].children] == ["SER"]
        assert comp.n_bonds == 1

    @pytest.mark.parametrize("chain_ids", [("BB", "A"), ("A", "BB")])
    def test_multichain_from_parmed_long_chain_ids(self, chain_ids):
        struc = pmd.Structure()
        for chain, resnames in zip(chain_ids, (["ALA", "GLY"], ["SER"])):
            for resnum, resname in enumerate(resnames, start=1):
                atom = pmd.Atom(name="CA", atomic_number=6)
                atom.xx, atom.xy, atom.xz = len(struc.atoms), 0.0, 0.0
                struc.add_atom(atom, resname, resnum, chain=chain)

        comp = Compound()
        comp.from_parmed(struc)
        assert comp.n_particles == 3
        assert list(comp.labels) == ["all-chains", "chain[0]", "chain[1]"]

    @pytest.mark.skipif(not has_networkx, reason="NetworkX is not installed")
    def test_to_networkx_names_only_with_same_names(self):
        comp = Compound()
        comp.name = "compound"

        for n in range(2):
            child = Compound()
            child.name = "sub_compound"
            comp.add(child)
            for m in range(3):
                child_child = Compound()
                child_child.name = "sub_sub_compound"
                child.add(child_child)

        graph = comp.to_networkx(names_only=True)

        assert graph.number_of_edges() == 8
        assert graph.number_of_nodes() == 9

        assert all(isinstance(n, str) for n in graph.nodes())

    @pytest.mark.skipif(not has_openbabel, reason="Pybel is not installed")
    def test_to_pybel(self, ethane):
        pybel_mol = ethane.to_pybel(box=None)
        assert pybel_mol.OBMol.NumAtoms() == 8
        assert pybel_mol.OBMol.NumBonds() == 7
        assert np.allclose(
            [
                pybel_mol.unitcell.GetA(),
                pybel_mol.unitcell.GetB(),
                pybel_mol.unitcell.GetC(),
            ],
            [2.139999, 2.9380001, 1.646],
        )

    @pytest.mark.skipif(not has_openbabel, reason="Pybel is not installed")
    def test_from_pybel(self):
        pybel = import_("pybel")
        benzene = next(iter(pybel.readfile("mol2", get_fn("benzene.mol2"))))
        cmpd = Compound()
        cmpd.from_pybel(benzene)
        assert benzene.OBMol.NumAtoms() == cmpd.n_particles
        assert benzene.OBMol.NumBonds() == cmpd.n_bonds

    @pytest.mark.skipif(not has_openbabel, reason="Pybel is not installed")
    def test_to_pybel_residues(self, ethane):
        pybel_mol = ethane.to_pybel(box=None, residues="Ethane")
        assert "Ethane" in pybel_mol.residues[0].name

    @pytest.mark.skipif(not has_openbabel, reason="Pybel is not installed")
    def test_to_more_pybel_residues(self, methane, ethane):
        box = mb.fill_box(
            [methane, ethane],
            n_compounds=[3, 3],
            box=Box(lengths=[10, 10, 10], angles=[90.0, 90.0, 90.0]),
        )
        pybel_mol = box.to_pybel(box=None, residues=["Ethane", "Methane"])
        pybel_mol_resnames = {a.name for a in pybel_mol.residues}
        assert "Ethane" in pybel_mol_resnames
        assert "Methane" in pybel_mol_resnames

    @pytest.mark.skipif(not has_openbabel, reason="Pybel is not installed")
    def test_from_pybel_residues(self):
        pybel = import_("pybel")
        pybel_mol = next(iter(pybel.readfile("mol2", get_fn("methyl.mol2"))))
        cmpd = Compound()
        cmpd.from_pybel(pybel_mol)
        assert "LIG1" in cmpd.children[0].name

    @pytest.mark.parametrize("extension", ["pdb", "sdf"])
    @pytest.mark.skipif(not has_openbabel, reason="Pybel is not installed")
    def test_from_pybel_molecule(self, extension):
        pybel = import_("pybel")
        chol = next(iter(pybel.readfile(extension, get_fn(f"cholesterol.{extension}"))))
        cmpd = mb.Compound()
        cmpd.from_pybel(chol)
        assert chol.OBMol.NumAtoms() == cmpd.n_particles
        assert chol.OBMol.NumBonds() == cmpd.n_bonds
        first_atom = chol.OBMol.GetAtom(1)
        assert np.allclose(
            cmpd[0].pos,
            [
                first_atom.GetX() / 10,
                first_atom.GetY() / 10,
                first_atom.GetZ() / 10,
            ],
        )

    @pytest.mark.parametrize(
        "test_smiles", ["CCO", "CCCCCCCC", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O"]
    )
    @pytest.mark.skipif(not has_rdkit, reason="RDKit is not installed")
    def test_from_rdkit_smiles(self, test_smiles):
        pos = []
        for _ in range(3):
            cmpd = mb.load(test_smiles, smiles=True, backend="rdkit", seed=29)
            pos.append(cmpd.xyz)
        assert (np.diff(np.vstack(pos).reshape(len(pos), -1), axis=0) == 0).all()

    @pytest.mark.skipif(not has_openbabel, reason="Pybel is not installed")
    def test_to_smiles_pybel(self):
        test_strings = ["CCO", "CCCCCCCC", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O"]
        for test_string in test_strings:
            my_cmp = mb.load(test_string, smiles=True, backend="pybel")
            smiles = my_cmp.to_smiles(backend="pybel")
            if test_string == "CC(=O)Oc1ccccc1C(=O)O":
                assert smiles in (test_string, "CC(=O)OC1=C([CH][CH][CH][CH]1)C(=O)O")
            else:
                assert smiles == test_string

    @pytest.mark.skipif(not has_openbabel, reason="Pybel is not installed")
    def test_sdf(self, methane):
        methane.save("methane.sdf")
        sdf_string = mb.load("methane.sdf")
        assert np.allclose(methane.xyz, sdf_string.xyz, atol=1e-5)

    @pytest.mark.skipif(not has_openbabel, reason="Pybel is not installed")
    def test_load_multiple_sdf(self, methane):
        filled = mb.fill_box(methane, n_compounds=10, box=Box([4, 4, 4]))
        filled.save("methane.sdf")
        mb.load("methane.sdf")

    @pytest.mark.skipif(not has_openbabel, reason="Pybel is not installed")
    def test_save_multiple_sdf(self, methane):
        filled = mb.fill_box(methane, n_compounds=10, box=[0, 0, 0, 4, 4, 4])
        filled.save("methane.sdf")
        sdf_string = mb.load("methane.sdf")
        assert np.allclose(filled.xyz, sdf_string.xyz, atol=1e-5)

    def test_box(self, caplog):
        angles = [90.0, 90.0, 90.0]
        lengths = [3.0, 3.0, 3.0]
        compound = Compound()
        assert compound.box is None
        compound.box = Box([3.0, 3.0, 3.0])
        assert np.allclose(compound.box.lengths, lengths)
        assert np.allclose(compound.box.angles, angles)
        with pytest.raises(TypeError, match=r"specified as an mbuild.Box"):
            compound.box = "Hello, world"
        with pytest.raises(TypeError, match=r"specified as an mbuild.Box"):
            compound.box = [3.0, 3.0, 3.0]
        port = Port()
        assert port.box is None
        with pytest.raises(ValueError, match=r"cannot have"):
            port.box = Box(lengths=lengths, angles=angles)

        compound = Compound()
        subcomp = Compound(box=Box(lengths=lengths, angles=angles))
        compound.add(subcomp)
        assert np.allclose(compound.box.lengths, lengths)
        assert np.allclose(compound.box.angles, angles)
        compound = Compound(box=Box([3.0, 3.0, 3.0]))
        subcomp = Compound(box=Box([6.0, 6.0, 6.0], angles=[90.0, 90.0, 120.0]))
        with caplog.at_level(logging.INFO, logger="mbuild"):
            compound.add(subcomp)
        assert (
            "The Compound you are adding has a box. The box of the parent"
            in caplog.text
        )
        assert np.allclose(compound.box.lengths, [3.0, 3.0, 3.0])
        assert np.allclose(compound.box.angles, [90.0, 90.0, 90.0])
        compound = Compound(box=Box(lengths=lengths, angles=angles))
        subcomp = Compound(box=Box(lengths=[6.0, 6.0, 6.0], angles=[90.0, 90.0, 120.0]))
        compound.add(subcomp, inherit_box=True)
        assert np.allclose(compound.box.lengths, [6.0, 6.0, 6.0])
        assert np.allclose(compound.box.angles, [90.0, 90.0, 120.0])
        compound = Compound(box=Box(lengths=lengths, angles=angles))
        subcomp = Compound()
        with caplog.at_level(logging.INFO, logger="mbuild"):
            compound.add(subcomp, inherit_box=True)
        assert (
            "The Compound you are adding has a box. The box of the parent compound"
            in caplog.text
        )
        assert np.allclose(compound.box.lengths, [3.0, 3.0, 3.0])
        assert np.allclose(compound.box.angles, [90.0, 90.0, 90.0])
        compound = Compound()
        carbon = Compound(name="C")
        compound.add(carbon)
        compound.box = Box(lengths=lengths, angles=angles)
        nitrogen = Compound(name="N", pos=[4, 3, 3])
        with caplog.at_level(logging.INFO, logger="mbuild"):
            compound.add(nitrogen)
        assert (
            "The Compound you are adding has a box. The box of the parent compound"
            in caplog.text
        )
        compound.box = Box(lengths=[5.0, 4.0, 4.0], angles=angles)
        with caplog.at_level(logging.INFO, logger="mbuild"):
            compound.box = Box(lengths=[1.0, 1.0, 1.0], angles=angles)
        assert (
            "The Compound you are adding has a box. The box of the parent compound"
            in caplog.text
        )

    def test_box_size_warning_orthogonal(self, caplog, ethane):
        compound = Compound()
        compound.add(Compound(name="A", pos=[0.0, 0.0, 0.0]))
        compound.add(Compound(name="B", pos=[1.0, 2.0, 0.5]))

        # Fits cleanly in all dimensions -> no warning
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="mbuild"):
            compound.box = Box(lengths=[2.0, 3.0, 1.0])
        assert not caplog.records

        # Smaller in y only (Lx > dx, Ly < dy) -> must warn (regression for
        # tuple lexicographic comparison in box.setter)
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="mbuild"):
            compound.box = Box(lengths=[5.0, 1.0, 5.0])
        assert any(
            "outside of the defined simulation box" in r.message for r in caplog.records
        )

        # Adding a particle that exceeds box -> must warn unless disabled
        compound.box = Box(lengths=[2.0, 3.0, 1.0])
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="mbuild"):
            compound.add(Compound(name="C", pos=[0.0, 5.0, 0.0]), check_box_size=False)
        assert not caplog.records

        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="mbuild"):
            compound.add(Compound(name="D", pos=[0.0, 6.0, 0.0]))
        assert any(
            "outside of the defined simulation box" in r.message for r in caplog.records
        )

        # Exact bounding box should not trigger a false warning
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="mbuild"):
            ethane.box = ethane.get_boundingbox()
        assert not caplog.records

    @pytest.mark.parametrize(
        "angles,frac_pos",
        [
            ([90.0, 90.0, 60.0], [0.9, 0.9, 0.0]),
            ([90.0, 90.0, 120.0], [0.9, 0.0, 0.0]),
            ([70.0, 80.0, 60.0], [0.85, 0.85, 0.85]),
        ],
    )
    def test_box_size_warning_non_orthogonal_inside(self, caplog, angles, frac_pos):
        box = Box(lengths=[1.0, 1.0, 1.0], angles=angles)
        pos_a = np.zeros(3)
        if angles[2] == 120.0:
            # Two points near opposite corners of the obtuse cell: Cartesian
            # x-span is 1.35 > Lx=1.0, yet fractional span is (0.9, 0.9, 0.0)
            pos_a = 0.9 * box.vectors[1]
        pos_b = np.asarray(frac_pos) @ box.vectors

        # Verify box.setter does not emit a false positive warning
        compound = Compound()
        compound.add(Compound(name="A", pos=pos_a))
        compound.add(Compound(name="B", pos=pos_b))
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="mbuild"):
            compound.box = box
        assert not caplog.records

        # Verify Compound.add does not emit a false positive warning
        compound2 = Compound(box=box)
        compound2.add(Compound(name="A", pos=pos_a))
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="mbuild"):
            compound2.add(Compound(name="B", pos=pos_b))
        assert not caplog.records

    @pytest.mark.parametrize(
        "angles,outside_pos",
        [
            # gamma=60 -> perpendicular height is sin(60)=0.866 < 0.95 < Ly=1.0
            ([90.0, 90.0, 60.0], [0.0, 0.95, 0.0]),
            # gamma=120 -> slanted face crossed even though dx=0.6, dy=0.7 < 1.0
            ([90.0, 90.0, 120.0], [0.6, 0.7, 0.0]),
            # alpha=beta=60, gamma=90 -> v3_z = sqrt(0.5) = 0.707 < 0.9 < Lz=1.0
            ([60.0, 60.0, 90.0], [0.0, 0.0, 0.9]),
        ],
    )
    def test_box_size_warning_non_orthogonal_outside(self, caplog, angles, outside_pos):
        box = Box(lengths=[1.0, 1.0, 1.0], angles=angles)

        # Verify box.setter emits a warning
        compound = Compound()
        compound.add(Compound(name="A", pos=[0.0, 0.0, 0.0]))
        compound.add(Compound(name="B", pos=outside_pos))
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="mbuild"):
            compound.box = box
        assert any(
            "outside of the defined simulation box" in r.message for r in caplog.records
        )

        # Verify Compound.add emits a warning
        compound2 = Compound(box=box)
        compound2.add(Compound(name="A", pos=[0.0, 0.0, 0.0]))
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="mbuild"):
            compound2.add(Compound(name="B", pos=outside_pos))
        assert any(
            "outside of the defined simulation box" in r.message for r in caplog.records
        )

    def test_get_boundingbox_extrema(self):
        h1 = mb.Compound()
        h2 = mb.Compound()
        h1.pos = [-0.07590747, 0.00182889, 0.00211742]
        h2.pos = [0.07590747, -0.00182889, -0.00211742]
        container = mb.Compound([h1, h2])
        distances = container.maxs - container.mins
        # Behavior changed due to new co-linear tolerance define in Compound.get_boundingbox()
        assert container.get_boundingbox()

        distance_list = [val for val in distances]
        for i in range(len(distance_list)):
            if np.isclose(distance_list[i], 0, atol=1e-2):
                distance_list[i] = 0.1
        distance_list = [val + 1 for val in distance_list]
        np.testing.assert_almost_equal(
            container.get_boundingbox(pad_box=1.0).lengths,
            distance_list,
            decimal=6,
        )

        distance_list = [val for val in distances]
        for i in range(len(distance_list)):
            if np.isclose(distance_list[i], 0, atol=1e-2):
                distance_list[i] = 0.1
        distance_list[0] = distance_list[0] + 1.0
        distance_list[1] = distance_list[1] + 2.0
        distance_list[2] = distance_list[2] + 3.0
        np.testing.assert_almost_equal(
            container.get_boundingbox(pad_box=[1.0, 2.0, 3.0]).lengths,
            distance_list,
            decimal=6,
        )

    @pytest.mark.parametrize("bad_value", [[1.0, 2.0], {1, 2, 3}, {"x": 1.0}])
    def test_get_boundingbox_error(self, bad_value):
        with pytest.raises(TypeError):
            meth = mb.load(get_fn("methyl.pdb"))
            meth.get_boundingbox(pad_box=bad_value)

    @pytest.mark.skipif(not has_py3Dmol, reason="Py3Dmol is not installed")
    def test_visualize_py3dmol(self, ethane):
        py3Dmol = import_("py3Dmol")
        from mbuild.utils.visualize import _visualize_py3dmol

        vis_object = _visualize_py3dmol(ethane)
        assert isinstance(vis_object, py3Dmol.view)

    @pytest.mark.skipif(not has_py3Dmol, reason="Py3Dmol is not installed")
    def test_visualize_periodic_bonds_py3dmol(self):
        py3Dmol = import_("py3Dmol")
        from mbuild.utils.visualize import _visualize_py3dmol

        # create a periodic structure to test
        cpd = mb.load("CCCCCCCCCCCC", smiles=True)
        # position at left x wall
        Ls = cpd.get_boundingbox()
        cpd.box = mb.Box([Ls.Lx, Ls.Ly, Ls.Lz])
        cpd.rotate(np.pi / 8, around=[0, 0, 1])
        cpd.translate([Ls.Lx / 2.5, 0, 0])
        for particle in cpd.particles():
            if particle.xyz[0][0] > cpd.box.Lz:
                particle.translate([-1 * cpd.box.Lx, 0, 0])
        vis_object = _visualize_py3dmol(cpd, periodic_bond_opacity=0.2)
        assert isinstance(vis_object, py3Dmol.view)

    @pytest.mark.skipif(not has_nglview, reason="NGLView is not installed")
    def test_visualize_nglview(self, ethane):
        nglview = import_("nglview")
        from mbuild.utils.visualize import _visualize_nglview

        vis_object = _visualize_nglview(ethane)
        assert isinstance(vis_object.component_0, nglview.component.ComponentViewer)

    def test_element(self):
        from ele import Elements

        na_compound = Compound(element="Na")
        assert na_compound.element == Elements.Na
        na_compound = Compound(element="NA")
        assert na_compound.element == Elements.Na
        na_compound = Compound(element="na")
        assert na_compound.element == Elements.Na
        co_compound = Compound(element="Co")
        assert co_compound.element != Elements.Na

        na_compound_clone = mb.clone(na_compound)
        assert na_compound_clone.element == Elements.Na
        container = Compound()
        container.add(na_compound)
        container.add(na_compound_clone)
        for child in container.children:
            assert child.element == Elements.Na

        na_compound = Compound()
        na_compound.element = "Na"
        assert na_compound.element == Elements.Na

    def test_invalid_element(self):
        from ele.exceptions import ElementError

        with pytest.raises(ElementError, match=r"No element with symbol"):
            Compound(element="sodium")
        with pytest.raises(ElementError, match=r"No element with symbol"):
            Compound(element="")

    def test_get_by_element(self):
        from ele import Elements
        from ele.exceptions import ElementError

        container = Compound()
        na = Compound(element="Na")
        na2 = Compound(element="Na")
        co = Compound(element="Co")
        container.add([na, na2, co])
        element_list = [c.element for c in container.particles_by_element("Na")]
        assert len(element_list) == 2
        for item in element_list:
            assert item == Elements.Na

        with pytest.raises(ElementError, match=r"No element with symbol"):
            element_list = [c.element for c in container.particles_by_element("sod")]

    @pytest.mark.parametrize("backend", ["pybel", "rdkit"])
    def test_elements_from_smiles(self, backend):
        if backend == "pybel" and not has_openbabel:
            return True
        mol = mb.load("COC", smiles=True, backend=backend)
        for particle in mol.particles():
            assert particle.element is not None

    def test_mins_maxs(self, ethane):
        assert np.allclose(ethane.mins, [-0.10699999, -0.21690001, -0.0993])
        assert np.allclose(ethane.maxs, [0.10699999, 0.07690001, 0.0653])

    def test_periodicity_raises(self):
        with pytest.raises(ValueError):
            Compound(periodicity=[True, True])
        with pytest.raises(TypeError):
            Compound(periodicity=[1, 2, 3])

    @pytest.mark.skipif(not has_foyer, reason="Foyer is not installed")
    def test_xyz_setter(self):
        # Test taken from issue 829
        import foyer

        # Build a CG hexane with mBuild
        ethane = mb.Compound()
        C1 = mb.Compound(name="_CH3")
        C2 = mb.Compound(name="_CH3")

        ethane.add([C1, C2])
        ethane.add_bond([C1, C2])

        # This causes a failure on the ff.apply line
        ethane.xyz = [[0.1, 0, 0], [0.2, 0, 0]]
        ff = foyer.forcefields.load_TRAPPE_UA()
        # This fails prior to applying PR # 892
        ff.apply(ethane)

    def test_ordered_bonds(self):
        ethane = mb.load("CC", smiles=True)
        ethane2 = mb.load("CC", smiles=True)
        for bond2, bond in zip(ethane2.bonds(), ethane.bonds()):
            assert bond2[0].name == bond[0].name
            assert all(bond2[0].pos == bond[0].pos)

    def test_residues_from_hierarchy(self, benzene, h2o):
        from mbuild.conversion import pull_residues

        # ring structure single molecule
        assert len(pull_residues(benzene, bond_graph=benzene.bond_graph)) == 1

        compound = mb.Compound([mb.clone(benzene), mb.clone(benzene)])
        assert len(pull_residues(compound, bond_graph=compound.bond_graph)) == 2
        compound.add_bond([compound.children[0][0], compound.children[1][0]])
        assert len(pull_residues(compound, bond_graph=compound.bond_graph)) == 1

        propane = mb.load("CCC", smiles=True)
        assert len(pull_residues(propane, bond_graph=propane.bond_graph)) == 1

        compound = mb.Compound([mb.clone(propane), mb.clone(propane)])
        assert len(pull_residues(compound, bond_graph=compound.bond_graph)) == 2
        compound.add_bond([compound.children[0][0], compound.children[1][0]])
        assert len(pull_residues(compound, bond_graph=compound.bond_graph)) == 1

        n_waters = 4  # box of multiple waters
        compound = mb.fill_box(h2o, n_waters, mb.Box([10, 10, 10]))
        assert len(pull_residues(compound, bond_graph=compound.bond_graph)) == n_waters

    def test_catalog_bondgraph_types(self, benzene):
        from mbuild.conversion import catalog_bondgraph_type

        # single molecule
        assert catalog_bondgraph_type(benzene) == "one_graph"

        # two molecules
        compound = mb.Compound([mb.clone(benzene), mb.clone(benzene)])
        assert catalog_bondgraph_type(compound) == "multiple_graphs"
        # child of the parent
        assert (
            catalog_bondgraph_type(compound.children[1], compound.bond_graph)
            == "one_graph"
        )
        # particle of a compound
        assert (
            catalog_bondgraph_type(compound.children[1][0], compound.bond_graph)
            == "particle_graph"
        )

    def test_load_large_smiles(self):
        cpd = mb.load(
            (
                "CC1C(=O)NC(C(=O)NC(CSC(C2=C(C3=CC4=C(C(SCC(C(=O)N1)"
                "NC(=O)C(CCCCN)NC(=O)C(CCC(=O)N)NC(=O)C(C(C)C)N)C)C(=C("
                "[N-]4)C=C5C(=C(C(=N5)C=C6C(=C(C(=CC2=N3)[N-]6)C)CCC(=O"
                ")[O-])CCC(=O)[O-])C)C)C)C)C(=O)NC(CC7=CNC=N7)C(=O)NC(C"
                "(C)O)C(=O)NC(C(C)C)C(=O)NC(CCC(=O)[O-])C(=O)[O-])CCC(="
                "O)N.[Na+].[Na+].[Na+].[Na+].[Fe+2]"
            ),
            smiles=True,
        )
        assert cpd.n_particles == 244

    def test_reset_labels(self):
        ethane = mb.load("CC", smiles=True)
        Hs = ethane.particles_by_name("H")
        ethane.remove(Hs, reset_labels=True)
        ports = {f"port[{i}]" for i in range(6)}
        assert ports.issubset(set(ethane.labels.keys()))

    def test_load_molfile(self):
        with open("ethane.smi", "w") as f:
            f.writelines("CC ethane\nCCC propane\nCCCC butane")  # write a test file

        cpd = mb.load("ethane.smi", smiles=True, backend="rdkit")
        assert cpd.n_particles == 33

    def test_load_list_of_smiles(self):
        cpd = mb.load(["C", "O"], smiles=True)
        assert len(cpd.children) == 8

    def test_to_freud(self, methane):
        methane.box = mb.box.Box(lengths=[2, 2, 2])
        shifted_pos, freud_box = methane.to_freud()
        assert np.array_equal(methane.xyz - 1, shifted_pos)
        # methane isn't perioidc, box should be box L * 4 + 2
        assert freud_box.Lx == freud_box.Ly == freud_box.Lz == 10.0
        methane.periodicity = (True, True, True)
        shifted_pos, freud_box = methane.to_freud()
        assert freud_box.Lx == freud_box.Ly == freud_box.Lz == 2.0

    tagged_smiles_groups = (
        ("C", "C{tag}"),
        ("CCCC", "C{tag}CCC"),
        ("c1ccccc1", "c{tag}1ccccc1"),
        ("c1ccncc1", "c{tag}1ccncc1"),
        ("c1ccccc1O", "c{tag}1ccccc1O"),
        ("Cl", "Cl{tag}"),
        ("Br", "Br{tag}"),
        ("CCl", "C{tag}Cl"),
        ("CBr", "C{tag}Br"),
        ("CCBr", "C{tag}CBr"),
        ("[Fe+2]", "[Fe+2]{tag}"),
        ("[Mg+2]", "[Mg+2]{tag}"),
        ("[Na+]", "[Na+]{tag}"),
        ("[K+]", "[K+]{tag}"),
        ("[CH3]", "[CH3]{tag}"),
        ("[OH]", "[OH]{tag}"),
        ("[NH2]", "[NH2]{tag}"),
        ("[O-]", "[O-]{tag}"),
        ("[CH3]C(=O)O", "[CH3]{tag}C(=O)O"),
        ("C1CCCCC1", "C{tag}1CCCCC1"),
        ("C1=CC=CC=C1", "C{tag}1=CC=CC=C1"),
        ("c1ccccc1O", "c{tag}1ccccc1O"),
        ("C1CC2CCC1C2", "C{tag}1CC2CCC1C2"),
        ("CC(C)C", "C{tag}C(C)C"),
        ("CC(C)(C)C", "C{tag}C(C)(C)C"),
        ("C=C", "C{tag}=C"),
        ("C#N", "C{tag}#N"),
        ("CC#CC", "C{tag}C#CC"),
        ("[NH4+]", "[NH4+]{tag}"),
        ("[O-]", "[O-]{tag}"),
        ("[Fe+3]", "[Fe+3]{tag}"),
        ("[Na+]", "[Na+]{tag}"),
        ("[Cl-]", "[Cl-]{tag}"),
        ("[K+]", "[K+]{tag}"),
        ("c1cnc[nH]1", "c{tag}1cnc[nH]1"),
        ("c1ccncc1O", "c{tag}1ccncc1O"),
        ("c1ccncc1C(=O)O", "c{tag}1ccncc1C(=O)O"),
    )

    @pytest.mark.parametrize("smiles_group", tagged_smiles_groups)
    def test_load_tagged_smiles(self, smiles_group):
        untagged = mb.load(smiles_group[0], smiles=True)
        tagged = mb.load(smiles_group[1], smiles=True)
        GM = isomorphism.GraphMatcher(untagged.bond_graph, tagged.bond_graph)
        assert GM.is_isomorphic()

        assert untagged.n_particles == tagged.n_particles
        for p1, p2 in zip(
            [p for p in untagged.particles()], [p for p in tagged.particles()]
        ):
            assert p1.element == p2.element
            assert p1.name == p2.name
        for idx, p in enumerate(tagged.particles()):
            if idx == 0:
                assert p.particle_tag == "tag"
            else:
                assert p.particle_tag is None

    @pytest.mark.parametrize(
        "smiles, tagged_index",
        [
            ("Cc1ccccc1{tag}", 6),
            ("Cn1cccc1{tag}", 5),
            ("COc1ccccc1{tag}", 7),
            ("CSc1ccccc1{tag}", 7),
            ("ClCC{tag}", 2),
            ("BrCCC{tag}", 3),
            ("[NH4+].CC{tag}", 2),
            ("CC(Cl)C{tag}", 3),
        ],
    )
    def test_load_tagged_smiles_index(self, smiles, tagged_index):
        tagged = mb.load(smiles, smiles=True)
        tags = [i for i, p in enumerate(tagged.particles()) if p.particle_tag]
        assert tags == [tagged_index]

    def test_load_tagged_smiles_multiple_tags(self):
        tagged = mb.load("C{a}c1ccc(O{b})cc1C{c}", smiles=True)
        tags = {
            p.particle_tag: i
            for i, p in enumerate(tagged.particles())
            if p.particle_tag
        }
        assert tags == {"a": 0, "b": 5, "c": 8}

    def test_load_tagged_smiles_seed(self):
        tagged = mb.load("C{a}C", smiles=True, seed=3)
        assert next(tagged.particles()).particle_tag == "a"

    def test_load_tagged_smiles_explicit_hydrogen(self):
        with pytest.raises(ValueError, match="explicit"):
            mb.load("[H]C{a}C", smiles=True)

    def test_tag_hydrogens(self):
        comp = mb.load("C{head}CC", smiles=True, tag_hydrogens=True)
        assert comp[0].particle_tag == "head"
        for p in comp[0].direct_bonds():
            if p.name == "H":
                assert p.particle_tag == "head"
            else:
                assert p.particle_tag is None

    def test_tags_in_clone(self):
        comp = mb.load("C{head}CC{tail}", smiles=True, tag_hydrogens=True)
        comp2 = mb.clone(comp)
        for p1, p2 in zip(comp.particles(), comp2.particles()):
            assert p1.particle_tag == p2.particle_tag

    def test_clone_referrers_do_not_mutate_template(self, ethane):
        template_referrers = {child: set(child.referrers) for child in ethane.children}
        cloned = mb.clone(ethane)
        for child, expected in template_referrers.items():
            assert child.referrers == expected
        for target in cloned.labels.values():
            if isinstance(target, list):
                for subpart in target:
                    assert cloned in subpart.referrers
                    assert ethane not in subpart.referrers
            else:
                assert cloned in target.referrers
                assert ethane not in target.referrers

    def test_remove_cleans_list_labels_and_cloned_ports(self):
        comp = mb.load("CC", smiles=True)
        c0 = comp["C[0]"]
        port = mb.Port(anchor=c0, orientation=[0, 1, 0], separation=0.07)
        comp.add(port, label="up")
        cloned = mb.clone(comp)
        cloned_port = cloned["up"]
        cloned.remove(cloned_port)
        assert "up" not in cloned.labels
        assert cloned_port not in cloned.children

        h0 = cloned["H[0]"]
        cloned.remove(h0)
        assert "H[0]" not in cloned.labels
        assert h0 not in cloned.labels["all-Hs"]
        # Ghost port from removing H[0] is pruned from all-ports too.
        assert all(p.parent is cloned for p in cloned.labels.get("all-ports", []))
        # Adding another auto-numbered port after removal does not collide.
        extra = mb.Port(anchor=cloned["C[0]"], orientation=[0, 0, 1], separation=0.07)
        cloned.add(extra, label="port[$]")
        assert extra in cloned.labels["all-ports"]

    def test_n_direct_bonds_matches_direct_bonds(self):
        for smiles in ("C", "CC", "c1ccccc1", "CC(=O)O", "CC(c1ccccc1)"):
            mol = mb.load(smiles, smiles=True)
            for particle in mol.particles():
                expected = len(particle.direct_bonds(graph_depth=1))
                assert particle.n_direct_bonds == expected
        solo = mb.Compound(name="Ar")
        assert solo.n_direct_bonds == 0
        container = mb.Compound()
        container.add(mb.Compound(name="A"))
        container.add(mb.Compound(name="B"))
        assert container[0].n_direct_bonds == 0

    def test_batch_add_merges_bond_graphs(self):
        c1 = mb.load("C=C", smiles=True)
        c2 = mb.load("CC", smiles=True)
        parent = mb.Compound(name="parent")
        parent.bond_graph.add_node(parent)
        parent.add([c1, c2])

        assert not parent.bond_graph.has_node(parent)
        assert c1.bond_graph is None
        assert c2.bond_graph is None
        assert parent.n_bonds == 12
        bond_orders = [
            data.get("bond_order") for _, _, data in parent.bond_graph.edges(data=True)
        ]
        assert 2.0 in bond_orders
        assert 1.0 in bond_orders

    def test_get_child_indices_multiple_children(self, ethane):
        container = mb.Compound(name="pair")
        c1 = mb.clone(ethane)
        c2 = mb.clone(ethane)
        container.add([c1, c2])
        assert container.get_child_indices(c1) == list(range(c1.n_particles))
        assert container.get_child_indices(c2) == list(
            range(c1.n_particles, c1.n_particles + c2.n_particles)
        )
        with pytest.raises(ValueError):
            container.get_child_indices(ethane)

    def test_batch_remove_and_flatten_preserve_topology(self):
        chain = mb.Compound(name="chain")
        units = [mb.load("CC", smiles=True) for _ in range(10)]
        chain.add(units)
        for i in range(9):
            chain.add_bond((units[i]["C[1]"], units[i + 1]["C[0]"]))

        # Batch remove half the units and verify labels and parents are cleaned up.
        to_drop = units[:5]
        chain.remove(to_drop)
        assert chain.n_particles == 5 * 8
        assert len(chain.children) == 5
        for unit in to_drop:
            assert unit.parent is None
            assert unit not in chain.labels.get("all-Compounds", [])

        # Flatten remaining hierarchy and verify particles and bonds are preserved.
        n_particles_before = chain.n_particles
        n_bonds_before = chain.n_bonds
        chain.flatten(inplace=True)
        assert chain.n_particles == n_particles_before
        assert chain.n_bonds == n_bonds_before
        assert all(
            isinstance(child, mb.Port) or not child.children for child in chain.children
        )

    def test_remove_clears_labels_on_removed_compound(self, ethane):
        system = mb.Compound(name="system")
        a, b = mb.clone(ethane), mb.clone(ethane)
        system.add([a, b])
        b_particles = list(b.particles())
        system.remove(b)
        assert not b.labels
        for particle in b_particles:
            assert b not in particle.referrers

    def test_remove_ignores_port_only_children(self, ethane):
        system = mb.Compound(name="system")
        a, b = mb.clone(ethane), mb.clone(ethane)
        system.add([a, b])
        holder = mb.Compound(name="holder")
        holder.add(mb.Port(anchor=next(b.particles())))
        b.add(holder)
        system.remove(list(b.particles()))
        assert b not in system.children
        assert system.n_particles == a.n_particles

    def test_clone_fields_do_not_alias(self, ethane):
        ethane.box = mb.Box([2.0, 3.0, 4.0])
        ethane[0]._tag = {"group": [1, 2]}
        ethane[0].index = [0, 1]
        ethane[1].pos = (1.0, 2.0, 3.0)
        cloned = mb.clone(ethane)

        assert cloned.box is not ethane.box
        assert cloned.box.vectors is not ethane.box.vectors
        assert np.allclose(cloned.box.vectors, ethane.box.vectors)
        cloned.box.precision = 2
        assert ethane.box.precision == 6

        for orig_p, clone_p in zip(ethane.particles(), cloned.particles()):
            if isinstance(orig_p._pos, np.ndarray):
                assert clone_p._pos is not orig_p._pos
            assert np.allclose(clone_p._pos, orig_p._pos)
            assert clone_p.element == orig_p.element

        cloned[0]._tag["group"].append(3)
        assert ethane[0]._tag == {"group": [1, 2]}
        cloned[0].index.append(2)
        assert ethane[0].index == [0, 1]
        assert cloned[1]._pos == (1.0, 2.0, 3.0)

        orig_pos0 = ethane[0].pos.copy()
        cloned[0].pos[0] += 5.0
        assert np.allclose(ethane[0].pos, orig_pos0)

    def test_to_arrays_all_atom(self, ethane):
        ethane.box = mb.Box([2.0, 3.0, 4.0])
        arrays = ethane.to_arrays()
        assert arrays["positions"].shape == (ethane.n_particles, 3)
        assert arrays["positions"].dtype == np.float64
        assert np.allclose(arrays["positions"], ethane.xyz)
        assert arrays["bonds"].shape == (ethane.n_bonds, 2)
        assert arrays["bonds"].dtype == np.int32
        assert arrays["elements"].dtype == np.uint8
        assert set(arrays["elements"].tolist()) == {1, 6}
        assert np.all(np.isfinite(arrays["masses"]))
        assert arrays["box"] is ethane.box

    def test_to_arrays_branched_cg(self):
        # Generation-1 star / dendrimer-like CG graph: central _C bonded to 3 _A arms.
        comp = mb.Compound(name="cg_star")
        center = mb.Compound(name="_C", pos=[0.0, 0.0, 0.0], element=None)
        comp.add(center)
        for arm_idx in range(3):
            prev = center
            for step in range(1, 3):
                bead = mb.Compound(
                    name="_A",
                    pos=[float(arm_idx), float(step), 0.0],
                    element=None,
                    charge=0.25 if step == 2 else 0.0,
                )
                comp.add(bead)
                comp.add_bond((prev, bead))
                prev = bead

        arrays = comp.to_arrays()
        assert arrays["positions"].shape == (7, 3)
        assert arrays["names"] == ["_C", "_A"]
        assert arrays["name_ids"].tolist() == [0, 1, 1, 1, 1, 1, 1]
        assert np.all(arrays["elements"] == 0)
        assert np.all(np.isnan(arrays["masses"]))
        assert np.isclose(arrays["charges"].sum(), 0.75)
        assert arrays["bonds"].shape == (6, 2)

    def test_to_arrays_empty(self):
        comp = mb.Compound()
        arrays = comp.to_arrays()
        assert arrays["positions"].shape == (1, 3)
        assert arrays["bonds"].shape == (0, 2)
        assert arrays["bond_orders"].shape == (0,)
