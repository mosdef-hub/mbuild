import os
from collections import Counter

import numpy as np
import pytest

import mbuild as mb
from mbuild import Polymer
from mbuild.path import hard_sphere_random_walk
from mbuild.path.termination import NumAttempts, NumSites, Termination
from mbuild.tests.base_test import BaseTest


class TestPolymer(BaseTest):
    def test_build_from_path(self, ethane_chain):
        path = hard_sphere_random_walk(
            termination=Termination([NumSites(20), NumAttempts(1e4)]),
            bond_length=0.25,
            radius=0.22,
            seed=14,
        )
        ethane_chain.build_from_path(path=path, energy_minimize=False)
        monomer_centers = [child.center for child in ethane_chain.children]
        assert len(ethane_chain.children) == 20
        for pos1, pos2 in zip(monomer_centers, path.coordinates):
            assert np.allclose(pos1, pos2, atol=0.1)

    def test_build_from_path_with_end_groups(self, ethane_chain):
        path = hard_sphere_random_walk(
            termination=Termination([NumSites(20), NumAttempts(1e4)]),
            bond_length=0.25,
            radius=0.22,
            seed=14,
        )
        acid = mb.load("C{*}(=O)O", smiles=True)
        ethane_chain.add_end_groups(acid, bond_tag="*", separation=0.15)
        ethane_chain.build_from_path(
            path=path, add_hydrogens=False, energy_minimize=False
        )
        monomer_centers = [child.center for child in ethane_chain.children]
        assert len(ethane_chain.children) == 20
        for pos1, pos2 in zip(monomer_centers, path.coordinates):
            assert np.allclose(pos1, pos2, atol=0.1)

    def test_polymer_from_smiles(self, ethane_monomer):
        chain = Polymer()
        chain.add_monomer(ethane_monomer, head_tag=">", tail_tag="<", separation=0.145)
        chain.build(n=5, add_hydrogens=True)
        assert len([p for p in chain.particles() if p.name == "C"]) == 10
        assert len([p for p in chain.particles() if p.name == "H"]) == 22
        assert len(chain.available_ports()) == 0
        assert len(chain.children) == 5

    def test_add_end_groups(self, ch2, ester):
        n = 6
        c6 = Polymer(monomers=[ch2])
        acid = mb.load("C{*}(=O)O", smiles=True)
        c6.add_end_groups(acid, bond_tag="*", separation=0.15)
        c6.build(n=n, add_hydrogens=False)
        assert len([p for p in c6.particles() if p.name == "O"]) == 4

    def test_pass_end_groups(self, ch2, ester):
        ester_2 = mb.clone(ester)
        c6 = Polymer(monomers=[ch2], end_groups=[ester, ester_2])
        c6.build(n=6)
        assert c6.children[0].name == "Ester"
        assert c6.children[-1].name == "Ester"

    def test_errors(self, ch2, ester):
        with pytest.raises(ValueError):  # Not enough end groups
            Polymer(monomers=[ch2], end_groups=[ester])

        with pytest.raises(ValueError):  # Bad sequence
            chain = Polymer(monomers=[ch2])
            chain.build(n=5, sequence="AB")

        with pytest.raises(ValueError):  # Bad n value
            chain = Polymer(monomers=[ch2])
            chain.build(n=0, sequence="A")

        with pytest.raises(ValueError):  # Bad end group label
            chain = Polymer(monomers=[ch2])
            acid = mb.load("C{*}(=O)O", smiles=True)
            chain.add_end_groups(
                acid, bond_tag="*", separation=0.15, duplicate=False, label="front"
            )

    def test_tags_not_found(self, ethane_monomer):
        chain = mb.Polymer()
        with pytest.raises(RuntimeError):
            chain.add_monomer(
                ethane_monomer, head_tag=")", tail_tag="<", separation=0.145
            )
        with pytest.raises(RuntimeError):
            chain.add_monomer(
                ethane_monomer, head_tag=">", tail_tag="(", separation=0.145
            )

        acid = mb.load("C{*}(=O)O", smiles=True)
        with pytest.raises(RuntimeError):
            chain.add_end_groups(
                acid, bond_tag=">", separation=0.15, duplicate=False, label="front"
            )

    def test_multiple_tags_found(self):
        chain = mb.Polymer()
        monomer = mb.load("C{*}C{*}", smiles=True)
        chain.add_monomer(monomer, head_tag="*", tail_tag="*", separation=0.145)
        acid = mb.load("C{*}(=O)O{*}", smiles=True)
        with pytest.raises(RuntimeError):
            chain.add_end_groups(
                acid, bond_tag="*", separation=0.15, duplicate=False, label="front"
            )

    def test_no_end_groups(self, ethane_chain):
        ethane_chain.build(n=5, add_hydrogens=False)
        assert len([p for p in ethane_chain.particles() if p.name == "H"]) == 20
        assert len(ethane_chain.available_ports()) == 2

    def test_dont_remove_hydrogens(self):
        n = 6
        ch2 = mb.load(os.path.join(mb.__path__[0], "lib/moieties/ch2.pdb"))
        for p in ch2.particles():
            p.particle_tag = p.name
        chain = Polymer()
        chain.add_monomer(
            ch2,
            head_tag="C",
            tail_tag="C",
            head_orientation=[0, 1, 0],
            tail_orientation=[0, -1, 0],
            separation=0.15,
            remove_hydrogens=False,
        )
        chain.build(n=n, add_hydrogens=False)
        assert chain.n_particles == n * 3
        assert chain.n_bonds == n * 2 + (n - 1)

    def test_polymer_from_moieties(self, ch2):
        n = 6
        c6 = Polymer(monomers=[ch2])
        c6.build(n=n, add_hydrogens=False)
        assert c6.n_particles == n * 3
        assert c6.n_bonds == n * 2 + (n - 1)

    def test_block_copolymer(self, ch2, ester):
        n = 2
        sequence = "ABBA"
        abba = Polymer(monomers=[ch2, ester])
        abba.build(n=n, sequence=sequence, add_hydrogens=False)

        assert abba.n_particles == n * 3 * len(sequence)
        assert len(abba.children) == len(sequence) * n
        assert abba.children[0].name == "CH2"
        assert abba.children[1].name == "Ester"
        assert abba.children[2].name == "Ester"
        assert abba.children[3].name == "CH2"
        assert abba.children[4].name == "CH2"
        assert abba.children[5].name == "Ester"
        assert abba.children[6].name == "Ester"
        assert abba.children[7].name == "CH2"
        n_elements = Counter(p.name for p in abba.particles())
        assert n_elements["C"] == n * len(sequence)
        assert n_elements["H"] == n * len(sequence)
        assert n_elements["O"] == n * len(sequence)
        assert abba.n_bonds == n * 2 * len(sequence) + (n * len(sequence) - 1)

    def test_build_sets_bond_orders(self, ethane_monomer):
        chain = Polymer()
        chain.add_monomer(ethane_monomer, head_tag=">", tail_tag="<", separation=0.145)
        chain.build(n=4, add_hydrogens=True)
        orders = [
            data["bond_order"] for *_, data in chain.bonds(return_bond_order=True)
        ]
        assert all(order == 1.0 for order in orders)

    def test_build_sets_double_bond_orders(self, ethane_monomer):
        chain = Polymer()
        chain.add_monomer(
            ethane_monomer,
            head_tag=">",
            tail_tag="<",
            separation=0.134,
            bond_order=2,
        )
        chain.build(n=3, add_hydrogens=False)
        orders = Counter(
            data["bond_order"] for *_, data in chain.bonds(return_bond_order=True)
        )
        assert orders[2.0] == 2
        assert 0.0 not in orders

    def test_end_group_bond_orders(self, ethane_monomer):
        chain = Polymer()
        chain.add_monomer(ethane_monomer, head_tag=">", tail_tag="<", separation=0.145)
        end = mb.load("C{*}(=O)O", smiles=True)
        chain.add_end_groups(end, bond_tag="*", separation=0.15, bond_order=1)
        chain.build(n=3, add_hydrogens=False)
        orders = [
            data["bond_order"] for *_, data in chain.bonds(return_bond_order=True)
        ]
        assert 0.0 not in orders
        assert orders.count(2.0) == 2

    def test_head_tail_and_periodic_bond_orders(self, ethane_monomer):
        ring = Polymer()
        ring.add_monomer(ethane_monomer, head_tag=">", tail_tag="<", separation=0.145)
        ring.build(n=4, add_hydrogens=False, bond_head_tail=True)
        assert all(
            data["bond_order"] == 1.0 for *_, data in ring.bonds(return_bond_order=True)
        )

        periodic = Polymer()
        periodic.add_monomer(
            ethane_monomer, head_tag=">", tail_tag="<", separation=0.145
        )
        periodic.build(n=4, add_hydrogens=False)
        periodic.create_periodic_bond(axis="z")
        assert all(
            data["bond_order"] == 1.0
            for *_, data in periodic.bonds(return_bond_order=True)
        )

    def test_build_does_not_retain_removed_ports(self, ethane_monomer):
        import gc
        import weakref

        from mbuild.port import Port

        chain = Polymer()
        chain.add_monomer(ethane_monomer, head_tag=">", tail_tag="<", separation=0.145)
        template_monomer = chain._monomers[0]
        template_port_refs = {p: set(p.referrers) for p in template_monomer.all_ports()}
        chain.build(n=5, add_hydrogens=True)
        assert chain.all_ports() == []
        for monomer in chain.children:
            for val in monomer.labels.values():
                if isinstance(val, list):
                    assert not any(isinstance(item, Port) for item in val)
                else:
                    assert not isinstance(val, Port)
        for port, expected in template_port_refs.items():
            assert port.referrers == expected

        cloned = mb.clone(chain)
        assert cloned.all_ports() == []

        # Verify a pre-ported monomer with leftover remove_bond ports is also pruned.
        monomer = mb.load("CC", smiles=True)
        particles = list(monomer.particles())
        h_atoms = [p for p in particles if p.name == "H"]
        c_atoms = [p for p in particles if p.name == "C"]
        monomer.add(
            mb.Port(anchor=c_atoms[0], orientation=[1, 0, 0], separation=0.07), "up"
        )
        monomer.add(
            mb.Port(anchor=c_atoms[1], orientation=[-1, 0, 0], separation=0.07), "down"
        )
        monomer.remove([h_atoms[0], h_atoms[-1]])
        preported = Polymer(monomers=[monomer])
        preported.build(n=5, add_hydrogens=True)
        assert preported.all_ports() == []
        extra_port = mb.Port(anchor=c_atoms[0], orientation=[0, 1, 0], separation=0.07)
        preported.add(extra_port, label="temp_port")
        port_ref = weakref.ref(extra_port)
        preported.remove(extra_port)
        del extra_port
        gc.collect()
        assert port_ref() is None

    def test_build_coordinates_aligns_monomers(self, ethane_monomer):
        rng = np.random.default_rng(0)
        steps = rng.normal(size=(8, 3))
        steps /= np.linalg.norm(steps, axis=1)[:, None]
        coordinates = np.cumsum(0.3 * steps, axis=0)
        chain = Polymer()
        chain.add_monomer(ethane_monomer, head_tag="<", tail_tag=">", separation=0.15)
        chain.build(n=8, coordinates=coordinates, add_hydrogens=False)
        for i, monomer in enumerate(chain.children):
            tagged = {p.particle_tag: p.pos for p in monomer.particles()}
            head_to_tail = tagged[">"] - tagged["<"]
            tangent = coordinates[min(i + 1, 7)] - coordinates[max(i - 1, 0)]
            cos = head_to_tail.dot(tangent) / (
                np.linalg.norm(head_to_tail) * np.linalg.norm(tangent)
            )
            assert np.isclose(cos, 1.0)
            assert np.allclose(monomer.center, coordinates[i])

    def test_build_coordinates_aligns_end_groups(self, ethane_monomer):
        rng = np.random.default_rng(1)
        steps = rng.normal(size=(6, 3))
        steps /= np.linalg.norm(steps, axis=1)[:, None]
        coordinates = np.cumsum(0.3 * steps, axis=0)
        chain = Polymer()
        chain.add_monomer(ethane_monomer, head_tag="<", tail_tag=">", separation=0.15)
        chain.add_end_groups(
            mb.load("C{*}(=O)O", smiles=True), bond_tag="*", separation=0.15
        )
        chain.build(n=4, coordinates=coordinates, add_hydrogens=False)
        for group, position, neighbor in zip(
            chain.end_groups,
            (coordinates[0], coordinates[-1]),
            (coordinates[1], coordinates[-2]),
        ):
            anchor = next(p for p in group.particles() if p.particle_tag == "*")
            to_anchor = anchor.pos - group.center
            to_neighbor = neighbor - position
            cos = to_anchor.dot(to_neighbor) / (
                np.linalg.norm(to_anchor) * np.linalg.norm(to_neighbor)
            )
            assert np.isclose(cos, 1.0)
            assert np.allclose(group.center, position)

    def test_build_too_few_coordinates(self, ethane_monomer):
        chain = Polymer()
        chain.add_monomer(ethane_monomer, head_tag="<", tail_tag=">", separation=0.15)
        with pytest.raises(ValueError, match="coordinates has 3 sites"):
            chain.build(n=5, coordinates=np.zeros((3, 3)))

    def test_default_separation(self, ethane_monomer):
        chain = Polymer()
        chain.add_monomer(ethane_monomer, head_tag="<", tail_tag=">")
        chain.add_end_groups(mb.load("C{*}O", smiles=True), bond_tag="*")
        chain.build(n=3)
        assert len(chain.children) == 5
        assert chain.available_ports() == []

    def test_default_separation_without_hydrogens(self):
        chain = Polymer()
        monomer = mb.load("Cl{<}CCCl{>}", smiles=True)
        with pytest.raises(ValueError, match="Pass `separation` explicitly"):
            chain.add_monomer(monomer, head_tag="<", tail_tag=">")

    def test_big_smiles_head_tail_order(self):
        chain = Polymer.from_big_smiles("{[<]CC[>],[>]CC(C)[<]}")
        chain.build(n=2, sequence="AB")
        linked_tags = {
            frozenset((a.particle_tag, b.particle_tag))
            for a, b in chain.bonds()
            if a.parent is not b.parent and a.particle_tag and b.particle_tag
        }
        assert linked_tags == {frozenset(("[<]", "[>]"))}

    def test_big_smiles_end_groups(self):
        chain = Polymer.from_big_smiles("{[<]CC[>];[<]CCl,[>]CO}")
        head_group, tail_group = chain.end_groups
        assert "O" in [p.name for p in head_group.particles()]
        assert "Cl" in [p.name for p in tail_group.particles()]
        chain.build(n=3)
        assert len(chain.children) == 5

    def test_big_smiles_undirected_end_groups(self):
        chain = Polymer.from_big_smiles("{$CC$;$CO,$CCl}")
        head_group, tail_group = chain.end_groups
        assert "O" in [p.name for p in head_group.particles()]
        assert "Cl" in [p.name for p in tail_group.particles()]
