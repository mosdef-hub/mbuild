"""Residue templates from the wwPDB Chemical Component Dictionary (CCD).

A ``ResidueTemplate`` holds the atoms, bonds and formal charges of one
protonation or termination variant of a CCD component. ``CCDLibrary``
reads CCD component ``.cif`` files and returns every variant of a residue,
so that the residues of a PDB file can be matched by atom name.

Each atom carries the CCD leaving-atom flag. Leaving atoms are absent from
a PDB file when the residue bonds to a neighbor (peptide bond or
crosslink). Removing an acidic proton lowers the formal charge of its heavy
atom by one; adding a proton to a basic atom raises it by one.

The bundled files in ``mbuild/lib/biomolecules/ccd_cache`` are unmodified
CCD component files (public domain), except ``I.cif``. The CCD uses the
code ``I`` for a nucleotide, but OpenMM and PACKMOL write ``I`` for an
iodide ion, so the bundled ``I.cif`` describes iodide.

The ``_ACIDIC_PROTONS``, ``_BASIC_ATOMS`` and ``_ATOM_NAME_SYNONYMS``
tables and the cap, disulfide and histidine patches are derived from the
Open Force Field Initiative's PDB loading code, developed in openff-pablo
and being merged into the OpenFF Toolkit
(https://github.com/openforcefield/openff-toolkit, MIT license).
"""

# Portions of this module are derived from the Open Force Field
# Initiative's PDB loading code, which is being merged into the OpenFF
# Toolkit (https://github.com/openforcefield/openff-toolkit), and are used
# under this license:
#
# MIT License
#
# Copyright (c) 2025 Open Force Field Initiative
#
# Permission is hereby granted, free of charge, to any person obtaining
# a copy of this software and associated documentation files (the
# "Software"), to deal in the Software without restriction, including
# without limitation the rights to use, copy, modify, merge, publish,
# distribute, sublicense, and/or sell copies of the Software, and to
# permit persons to whom the Software is furnished to do so, subject to
# the following conditions:
#
# The above copyright notice and this permission notice shall be
# included in all copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
# EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
# MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
# NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
# BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
# ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
# CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

import functools
import itertools
import logging
import re
import urllib.request
from dataclasses import dataclass, replace
from pathlib import Path
from typing import ClassVar

from mbuild.exceptions import MBuildError
from mbuild.formats.mmcif import _cif_rows
from mbuild.utils.io import import_

logger = logging.getLogger(__name__)

__all__ = ["AtomTemplate", "BondTemplate", "CCDLibrary", "ResidueTemplate"]

CCD_CACHE_DIR = Path(__file__).parent.parent / "lib" / "biomolecules" / "ccd_cache"
USER_CCD_CACHE_DIR = Path.home() / ".mbuild" / "ccd_cache"
RCSB_CCD_URL = "https://files.rcsb.org/ligands/download/{}.cif"

# Map wwPDB _chem_comp.type to (linking_class, head_atom, tail_atom).
# In sequence order, residue i's tail_link_atom bonds to residue i+1's
# head_link_atom (for example, C to N in peptides, O3' to P in nucleic acids).
_LINKING_SPECS = {
    "L-PEPTIDE LINKING": ("peptide", "N", "C"),
    "PEPTIDE LINKING": ("peptide", "N", "C"),
    "D-PEPTIDE LINKING": ("peptide", "N", "C"),
    "DNA LINKING": ("nucleic", "P", "O3'"),
    "RNA LINKING": ("nucleic", "P", "O3'"),
    "L-DNA LINKING": ("nucleic", "P", "O3'"),
    "L-RNA LINKING": ("nucleic", "P", "O3'"),
}

_CIF_BOND_ORDERS = {"SING": 1, "DOUB": 2, "TRIP": 3}

# CIF marks an unknown value with "?" and an inapplicable value with ".".
_CIF_NULLS = ("?", ".")

# Protons that may be absent from a residue in a PDB file.
_ACIDIC_PROTONS = {
    "ALA": ["HXT", "H2"],
    "ARG": ["HXT", "H2", "HH12", "HH22"],
    "ASN": ["HXT", "H2"],
    "ASP": ["HXT", "H2", "HD2"],
    "CYS": ["HXT", "H2", "HG"],
    "GLN": ["HXT", "H2"],
    "GLU": ["HXT", "H2", "HE2"],
    "GLY": ["HXT", "H2"],
    "HIS": ["HXT", "H2", "HD1", "HE2"],
    "ILE": ["HXT", "H2"],
    "LEU": ["HXT", "H2"],
    "LYS": ["HXT", "H2", "HZ3"],
    "MET": ["HXT", "H2"],
    "PHE": ["HXT", "H2"],
    "PRO": ["HXT"],
    "SER": ["HXT", "H2", "HG"],
    "THR": ["HXT", "H2", "HG1"],
    "TRP": ["HXT", "H2", "HE1"],
    "TYR": ["HXT", "H2", "HH"],
    "VAL": ["HXT", "H2"],
}

# Basic sites as (heavy atom, name of the added proton).
_BASIC_ATOMS = {
    "PRO": [("N", "H2")],
    **{
        resname: [("N", "H3")]
        for resname in (
            [
                "ALA",
                "ARG",
                "ASN",
                "ASP",
                "CYS",
                "GLN",
                "GLU",
                "GLY",
                "HIS",
                "ILE",
                "LEU",
                "LYS",
                "MET",
                "PHE",
                "SER",
                "THR",
                "TRP",
                "TYR",
                "VAL",
            ]
        )
    },
}

# Atom names written by common PDB writers that the CCD does not list.
_ATOM_NAME_SYNONYMS = {
    "NME": {
        "HN2": ["H"],
        "C": ["CH3"],
        "H1": ["1HH3"],
        "H2": ["2HH3"],
        "H3": ["3HH3"],
    },
    "ACE": {"H1": ["1HH3"], "H2": ["2HH3"], "H3": ["3HH3"]},
    "NA": {"NA": ["Na"]},
    "CL": {"CL": ["Cl"]},
    "CYS": {"H": ["H1"], "HB2": ["3HB"]},
    "SER": {"H": ["H1"], "HB2": ["3HB"]},
    **{
        resname: {"H": ["H1"]}
        for resname in (
            [
                "ALA",
                "ARG",
                "ASN",
                "ASP",
                "GLN",
                "GLU",
                "GLY",
                "HIS",
                "ILE",
                "LEU",
                "LYS",
                "MET",
                "PHE",
                "THR",
                "TRP",
                "TYR",
                "VAL",
            ]
        )
    },
}

_DIGIT_FIRST_NAME = re.compile(r"^(\d+)([A-Za-z]\w*)$")


@dataclass(frozen=True)
class AtomTemplate:
    """One atom of a residue template.

    Parameters
    ----------
    name : str
        CCD atom name.
    element : str
        Element symbol.
    formal_charge : int, optional, default=0
        Formal charge of the atom in this variant.
    leaving : bool, optional, default=False
        True if the atom is absent when the residue bonds to a neighbor.
        For multi-atom leaving groups (such as ``OXT`` and ``HXT``), every
        atom in the leaving group must set ``leaving=True`` and connect to
        the link atom through leaving atoms.
    aromatic : bool, optional, default=False
        The CCD aromatic flag of the atom.
    synonyms : tuple of str, optional, default=()
        Other names accepted for the atom.
    """

    name: str
    element: str
    formal_charge: int = 0
    leaving: bool = False
    aromatic: bool = False
    synonyms: tuple = ()


@dataclass(frozen=True)
class BondTemplate:
    """One bond of a residue template, between two atom names."""

    atom1: str
    atom2: str
    order: int = 1


@dataclass(frozen=True)
class ResidueTemplate:
    """One protonation or termination variant of a CCD component.

    Parameters
    ----------
    name : str
        CCD component code, e.g. ``"ALA"``.
    description : str
        Component name, followed by the protons added or removed.
    atoms : tuple of AtomTemplate
    bonds : tuple of BondTemplate
    linking : str, optional, default=None
        Polymer linkage class, e.g. ``"peptide"``, ``"nucleic"``, or any
        custom string such as ``"ether"`` or ``"amide"``. Adjacent residues
        link automatically only when they share the same non-None class.
        For non-linear or multi-port branched residues (dendrimers,
        glycans, crosslinks), leave ``linking``, ``head_link_atom``, and
        ``tail_link_atom`` as ``None``, mark every atom in each leaving
        group with ``leaving=True``, and supply inter-residue bonds via
        PDB ``CONECT`` or mmCIF ``_struct_conn`` records.
    head_link_atom : str, optional, default=None
        Atom bonded to the preceding residue in sequence order (e.g.
        ``"N"`` for peptides, ``"P"`` for nucleic acids).
    tail_link_atom : str, optional, default=None
        Atom bonded to the following residue in sequence order (e.g.
        ``"C"`` for peptides, ``"O3'"`` for nucleic acids).
    crosslink : tuple of str, optional, default=None
        Atom names of a crosslink, e.g. ``("SG", "SG")`` for a disulfide.
    """

    name: str
    description: str
    atoms: tuple
    bonds: tuple
    linking: str = None
    head_link_atom: str = None
    tail_link_atom: str = None
    crosslink: tuple = None

    def __post_init__(self):
        names = {atom.name for atom in self.atoms}
        for bond in self.bonds:
            if bond.atom1 not in names or bond.atom2 not in names:
                raise MBuildError(
                    f"Template {self.name!r} bond ({bond.atom1!r}, "
                    f"{bond.atom2!r}) references an atom not in atoms."
                )
        if self.head_link_atom is not None and self.head_link_atom not in names:
            raise MBuildError(
                f"Template {self.name!r} head_link_atom "
                f"{self.head_link_atom!r} is not in atoms."
            )
        if self.tail_link_atom is not None and self.tail_link_atom not in names:
            raise MBuildError(
                f"Template {self.name!r} tail_link_atom "
                f"{self.tail_link_atom!r} is not in atoms."
            )
        if self.linking is None and (
            self.head_link_atom is not None or self.tail_link_atom is not None
        ):
            logger.warning(
                f"Template {self.name!r} sets head_link_atom/tail_link_atom "
                "with linking=None; set a non-empty linking string (such as "
                "'ether' or 'amide') to enable sequence-adjacent linking."
            )

    @classmethod
    def from_compound(
        cls,
        compound,
        name=None,
        description=None,
        leaving_atoms=(),
        linking=None,
        head_link_atom=None,
        tail_link_atom=None,
        crosslink=None,
        head_tag="head",
        tail_tag="tail",
    ):
        """Build a ``ResidueTemplate`` from an ``mbuild.Compound``.

        Every particle in ``compound`` must have a unique ``name`` matching
        the atom names used in the target PDB or mmCIF file. Elements,
        formal charges, and bond orders are read directly from ``compound``.
        When ``head_link_atom`` or ``tail_link_atom`` is omitted and a
        particle carries ``particle_tag == head_tag`` (or ``tail_tag``),
        that particle is used automatically, matching
        ``mbuild.polymer.Polymer.add_monomer``.

        Parameters
        ----------
        compound : mbuild.Compound
            Monomer compound with unique particle names and assigned elements.
        name : str, optional, default=None
            Residue name (stored uppercase). Defaults to ``compound.name``.
        description : str, optional, default=None
            Human-readable template description. Defaults to ``name``.
        leaving_atoms : iterable of str, optional, default=()
            Particle names that leave when the residue bonds to a neighbor.
        linking : str, optional, default=None
            Polymer linkage class (for example ``"ether"`` or ``"amide"``).
            Leave ``None`` for non-linear or multi-port branched residues.
        head_link_atom : str, optional, default=None
            Atom bonded to the preceding residue in sequence order.
        tail_link_atom : str, optional, default=None
            Atom bonded to the following residue in sequence order.
        crosslink : tuple of str, optional, default=None
            Atom names of a crosslink, e.g. ``("SG", "SG")``.
        head_tag : str, optional, default="head"
            Particle tag checked when ``head_link_atom`` is None.
        tail_tag : str, optional, default="tail"
            Particle tag checked when ``tail_link_atom`` is None.

        Returns
        -------
        ResidueTemplate
        """
        particles = list(compound.particles())
        if not particles:
            raise MBuildError(
                "ResidueTemplate.from_compound requires a non-empty Compound."
            )
        seen = set()
        for particle in particles:
            if particle.name in seen:
                raise MBuildError(
                    "ResidueTemplate.from_compound requires unique particle "
                    f"names within a residue (found duplicate "
                    f"{particle.name!r}). Assign unique atom names matching "
                    "your PDB/mmCIF file, or load a named monomer from a "
                    ".mol2 or .pdb file."
                )
            seen.add(particle.name)

        leaving_set = set(leaving_atoms)
        unknown_leaving = sorted(leaving_set - seen)
        if unknown_leaving:
            raise MBuildError(
                f"leaving_atoms {unknown_leaving} are not in compound particles."
            )

        if head_link_atom is None and head_tag:
            head_match = next(
                (
                    p.name
                    for p in particles
                    if getattr(p, "particle_tag", None) == head_tag
                ),
                None,
            )
            if head_match is not None:
                head_link_atom = head_match
        if tail_link_atom is None and tail_tag:
            tail_match = next(
                (
                    p.name
                    for p in particles
                    if getattr(p, "particle_tag", None) == tail_tag
                ),
                None,
            )
            if tail_match is not None:
                tail_link_atom = tail_match

        atoms = []
        for particle in particles:
            if particle.element is None:
                raise MBuildError(
                    f"Particle {particle.name!r} has no element assigned."
                )
            charge = (
                int(particle.formal_charge) if particle.formal_charge is not None else 0
            )
            atoms.append(
                AtomTemplate(
                    name=particle.name,
                    element=particle.element.symbol,
                    formal_charge=charge,
                    leaving=particle.name in leaving_set,
                )
            )

        bonds = []
        for p1, p2, data in compound.bonds(return_bond_order=True):
            raw_order = data.get("bond_order") if isinstance(data, dict) else 1
            order = round(raw_order) if raw_order else 1
            bonds.append(BondTemplate(p1.name, p2.name, order))

        resname = (name or compound.name or "RES").upper()
        return cls(
            name=resname,
            description=description or resname,
            atoms=tuple(atoms),
            bonds=tuple(bonds),
            linking=linking,
            head_link_atom=head_link_atom,
            tail_link_atom=tail_link_atom,
            crosslink=crosslink,
        )

    # Templates are frozen, so the lookup tables below are computed once.
    # The returned sets and dicts are shared and must not be modified.
    @functools.cached_property
    def atom_names(self):
        """Return the set of CCD atom names."""
        return {atom.name for atom in self.atoms}

    @functools.cached_property
    def name_to_atom(self):
        """Return a dict mapping CCD names and synonyms to atoms.

        A synonym that is the CCD name of another atom is skipped.
        """
        mapping = {atom.name: atom for atom in self.atoms}
        for atom in self.atoms:
            for synonym in atom.synonyms:
                mapping.setdefault(synonym, atom)
        return mapping

    @functools.cached_property
    def _neighbors(self):
        neighbors = {atom.name: set() for atom in self.atoms}
        for bond in self.bonds:
            neighbors.setdefault(bond.atom1, set()).add(bond.atom2)
            neighbors.setdefault(bond.atom2, set()).add(bond.atom1)
        return neighbors

    @functools.cached_property
    def _atoms_by_any_name(self):
        mapping = {}
        for atom in self.atoms:
            mapping.setdefault(atom.name, []).append(atom)
        for atom in self.atoms:
            for synonym in atom.synonyms:
                candidates = mapping.setdefault(synonym, [])
                if atom not in candidates:
                    candidates.append(atom)
        return {name: tuple(atoms) for name, atoms in mapping.items()}

    @property
    def formal_charge(self):
        """Return the net formal charge of this variant."""
        return sum(atom.formal_charge for atom in self.atoms)

    def atoms_named(self, name):
        """Return every atom that a PDB atom name can refer to.

        Unlike ``name_to_atom``, a name can give more than one atom. For
        example, the CCD names the glycine hydrogens ``HA2``/``HA3`` with
        alternative names ``HA1``/``HA2``. A digit-first PDB v2 name such
        as ``2HB`` also matches its digit-last form ``HB2``.

        Parameters
        ----------
        name : str
            A PDB atom name.

        Returns
        -------
        list of AtomTemplate
            Atoms with that CCD name, then atoms with that synonym, then
            the same for the digit-last form of the name.
        """
        candidates = list(self._atoms_by_any_name.get(name, ()))
        match = _DIGIT_FIRST_NAME.match(name)
        if match is not None:
            rotated = match.group(2) + match.group(1)
            candidates.extend(
                atom
                for atom in self._atoms_by_any_name.get(rotated, ())
                if atom not in candidates
            )
        return candidates

    def bonded_names(self, name):
        """Return the set of atom names bonded to the named atom."""
        return self._neighbors.get(name, set())

    def leaving_fragment_of(self, name):
        """Return the leaving atoms reached from an atom through leaving atoms.

        These are the atoms that are absent from a PDB file when the named
        atom bonds to another residue.

        Parameters
        ----------
        name : str
            CCD name of a non-leaving atom.

        Returns
        -------
        set of str
        """
        fragment = set()
        stack = list(self.bonded_names(name))
        while stack:
            current = stack.pop()
            if current in fragment or not self.name_to_atom[current].leaving:
                continue
            fragment.add(current)
            stack.extend(self.bonded_names(current))
        return fragment

    @functools.cached_property
    def head_fragment(self):
        """Return the leaving atoms lost on bonding to a preceding residue."""
        if self.head_link_atom is None:
            return set()
        return self.leaving_fragment_of(self.head_link_atom)

    @functools.cached_property
    def tail_fragment(self):
        """Return the leaving atoms lost on bonding to a following residue."""
        if self.tail_link_atom is None:
            return set()
        return self.leaving_fragment_of(self.tail_link_atom)

    @functools.cached_property
    def link_sites(self):
        """Return mapping of non-leaving atom names to their leaving fragments.

        Every non-leaving atom bonded to at least one leaving atom is a
        potential inter-residue bond site (backbone head or tail, disulfide
        crosslink, glycan linkage, or dendrimer branch point).
        """
        sites = {}
        for atom in self.atoms:
            if atom.leaving:
                continue
            fragment = self.leaving_fragment_of(atom.name)
            if fragment:
                sites[atom.name] = fragment
        return sites


def parse_ccd_cif(filename, linking_specs=None):
    """Parse a CCD component ``.cif`` file into a ResidueTemplate.

    The template is the CCD species as written, e.g. the free amino acid
    with its leaving atoms ``H2``, ``OXT`` and ``HXT``.

    Parameters
    ----------
    filename : str or pathlib.Path
        Path to the ``.cif`` file. Minimal required CIF entries are
        ``_chem_comp.id``, ``_chem_comp_atom`` (``atom_id``,
        ``type_symbol``, and optional ``charge``, ``alt_atom_id``,
        ``pdbx_leaving_atom_flag``, ``pdbx_aromatic_flag``), and
        ``_chem_comp_bond`` (``atom_id_1``, ``atom_id_2``,
        ``value_order`` using ``SING``/``DOUB``/``TRIP``). Include
        ``_chem_comp.type`` for automatic polymer backbone linking.
    linking_specs : dict, optional, default=None
        Optional mapping from ``_chem_comp.type`` strings (case-insensitive)
        to ``(linking_class, head_atom, tail_atom)`` tuples, where
        ``head_atom`` bonds to the preceding residue and ``tail_atom``
        bonds to the following residue. Merged on top of the built-in
        peptide and nucleic-acid linking table.

    Returns
    -------
    ResidueTemplate
    """
    CifFile = import_("CifFile")
    block = CifFile.ReadCif(str(filename)).first_block()
    resname = block.get("_chem_comp.id")
    if resname is None:
        raise MBuildError(f"{filename} has no _chem_comp.id entry.")
    comp_type = block.get("_chem_comp.type", "NON-POLYMER").upper()
    description = block.get("_chem_comp.name", resname)

    atoms = []
    for row in _cif_rows(block, "_chem_comp_atom"):
        name = row["atom_id"]
        alt = row.get("alt_atom_id", name)
        charge = row.get("charge", "0")
        atoms.append(
            AtomTemplate(
                name=name,
                element=row["type_symbol"].capitalize(),
                formal_charge=0 if charge in _CIF_NULLS else int(charge),
                leaving=row.get("pdbx_leaving_atom_flag") == "Y",
                aromatic=row.get("pdbx_aromatic_flag") == "Y",
                synonyms=() if alt in (name, *_CIF_NULLS) else (alt,),
            )
        )
    bonds = tuple(
        BondTemplate(
            row["atom_id_1"],
            row["atom_id_2"],
            _CIF_BOND_ORDERS.get(row.get("value_order"), 1),
        )
        for row in _cif_rows(block, "_chem_comp_bond")
    )
    atom_names = {atom.name for atom in atoms}
    specs = _LINKING_SPECS
    if linking_specs:
        specs = {**_LINKING_SPECS, **{k.upper(): v for k, v in linking_specs.items()}}
    spec = specs.get(comp_type)
    if spec is not None:
        linking, head_atom, tail_atom = spec
        head_link_atom = head_atom if head_atom in atom_names else None
        tail_link_atom = tail_atom if tail_atom in atom_names else None
    else:
        linking = None
        head_link_atom = None
        tail_link_atom = None
    return ResidueTemplate(
        name=resname,
        description=" ".join(description.split()),
        atoms=tuple(atoms),
        bonds=bonds,
        linking=linking,
        head_link_atom=head_link_atom,
        tail_link_atom=tail_link_atom,
    )


class CCDLibrary:
    """A library of CCD residue templates, keyed by residue name.

    ``library[resname]`` returns the list of ``ResidueTemplate`` variants
    of a residue; the first is the CCD species as written. Templates are
    read on first use from ``{RESNAME}.cif`` files in ``paths``, then the
    files bundled with mBuild, then the user download cache
    (``~/.mbuild/ccd_cache``).

    Parameters
    ----------
    paths : list of str or pathlib.Path, optional, default=None
        Directories searched first for ``{RESNAME}.cif`` files, or direct
        paths to individual ``.cif`` files.
    download : bool, optional, default=False
        Download residues found in no directory from files.rcsb.org into
        the user download cache.
    linking_specs : dict, optional, default=None
        Optional mapping from ``_chem_comp.type`` strings (case-insensitive)
        to ``(linking_class, head_atom, tail_atom)`` tuples for custom
        polymer ``.cif`` libraries, where ``head_atom`` bonds to the
        preceding residue and ``tail_atom`` bonds to the following residue.

    Examples
    --------
    Build a custom polyethylene glycol (PEG) template from a named monomer
    ``Compound`` (for example, loaded from ``.mol2`` or ``.pdb``) and pass
    the library to ``mb.load``::

        import mbuild as mb
        from mbuild.formats import CCDLibrary, ResidueTemplate

        monomer = mb.load("peg_monomer.mol2")
        peg = ResidueTemplate.from_compound(
            monomer,
            name="PEG",
            leaving_atoms=("HO1", "OH", "HO2"),
            linking="ether",
            head_link_atom="O1",
            tail_link_atom="C2",
        )
        lib = CCDLibrary()
        lib.register("PEG", peg)
        polymer = mb.load(
            "peg.pdb", backend="internal", ccd_library=lib, strict=True
        )
    """

    # Parsed variants shared by all instances, keyed by file path,
    # modification time, and any custom linking specs.
    _parse_cache: ClassVar[dict] = {}

    def __init__(self, paths=None, download=False, linking_specs=None):
        self._paths = []
        self._explicit_files = {}
        for entry in paths or []:
            path = Path(entry)
            if path.is_file():
                if path.suffix.lower() != ".cif":
                    raise MBuildError(
                        f"CCDLibrary paths entry {path} is a file, not a "
                        ".cif file or directory."
                    )
                self._explicit_files.setdefault(path.stem.upper(), path)
            else:
                self._paths.append(path)
        self._paths += [CCD_CACHE_DIR, USER_CCD_CACHE_DIR]
        self._download = download
        self._linking_specs = {k.upper(): v for k, v in (linking_specs or {}).items()}
        self._templates = {}
        self._registered = set()

    def register(self, resname, templates):
        """Register custom template variant(s) for a residue name.

        Registered templates take precedence over ``.cif`` files on disk
        and let users model custom linear, cyclic, or branched monomers
        without editing bundled CCD files. For multi-port branched
        residues, leave ``linking``, ``head_link_atom``, and
        ``tail_link_atom`` as ``None``, mark every atom of each leaving
        group with ``leaving=True``, and provide inter-residue bonds via
        PDB ``CONECT`` or mmCIF ``_struct_conn`` records.

        Parameters
        ----------
        resname : str
            Residue name (case-insensitive, stored uppercase).
        templates : ResidueTemplate or iterable of ResidueTemplate
            One template or a non-empty sequence of template variants.
        """
        if isinstance(templates, ResidueTemplate):
            variant_list = [templates]
        else:
            variant_list = list(templates)
        if not variant_list or not all(
            isinstance(t, ResidueTemplate) for t in variant_list
        ):
            raise MBuildError(
                "register() requires a ResidueTemplate or a non-empty "
                "sequence of ResidueTemplate objects."
            )
        key = resname.upper()
        self._templates[key] = variant_list
        self._registered.add(key)

    def __contains__(self, resname):
        try:
            self[resname]
        except KeyError:
            return False
        return True

    def __getitem__(self, resname):
        resname = resname.upper()
        if resname not in self._templates:
            self._templates[resname] = self._load(resname)
        return self._templates[resname]

    def _load(self, resname):
        """Find, parse and expand the templates of one residue."""
        if resname in self._explicit_files:
            path = self._explicit_files[resname]
        else:
            for directory in self._paths:
                path = directory / f"{resname}.cif"
                if path.exists():
                    break
            else:
                if not self._download:
                    raise KeyError(
                        f"Residue {resname!r} is not in the CCD template library. "
                        "Pass download=True to fetch it from RCSB, or add its "
                        ".cif file to one of the library paths."
                    )
                path = self._download_cif(resname)
        path = path.resolve()
        spec_key = tuple(sorted(self._linking_specs.items()))
        key = (str(path), path.stat().st_mtime_ns, spec_key)
        if key not in CCDLibrary._parse_cache:
            template = _patch(parse_ccd_cif(path, linking_specs=self._linking_specs))
            CCDLibrary._parse_cache[key] = _protonation_variants(template)
        return CCDLibrary._parse_cache[key]

    @staticmethod
    def _download_cif(resname):
        """Download one CCD ``.cif`` file into the user download cache."""
        url = RCSB_CCD_URL.format(resname)
        logger.info(f"Downloading CCD definition of {resname} from {url}")
        try:
            with urllib.request.urlopen(url) as response:
                text = response.read()
        except Exception as error:
            raise KeyError(
                f"Could not download the CCD definition of {resname!r}: {error}"
            ) from error
        USER_CCD_CACHE_DIR.mkdir(parents=True, exist_ok=True)
        path = USER_CCD_CACHE_DIR / f"{resname}.cif"
        path.write_bytes(text)
        return path


def _with_leaving(template, name):
    """Return a copy of the template with the named atom marked leaving."""
    return replace(
        template,
        atoms=tuple(
            replace(atom, leaving=True) if atom.name == name else atom
            for atom in template.atoms
        ),
    )


def _patch(template):
    """Apply the cap and disulfide patches and the extra atom synonyms.

    The CCD stores the ACE and NME caps as small molecules; as caps they
    link through a peptide bond and lose ``H``. The ``HG`` of cysteine
    leaves when ``SG`` forms a disulfide.
    """
    if template.name == "ACE":
        template = replace(
            _with_leaving(template, "H"),
            linking="peptide",
            tail_link_atom="C",
        )
    elif template.name == "NME":
        template = replace(
            _with_leaving(template, "H"),
            linking="peptide",
            head_link_atom="N",
        )
    elif template.name == "CYS":
        template = replace(_with_leaving(template, "HG"), crosslink=("SG", "SG"))
    extra = _ATOM_NAME_SYNONYMS.get(template.name, {})
    return replace(
        template,
        atoms=tuple(
            replace(
                atom,
                synonyms=tuple(
                    dict.fromkeys((*atom.synonyms, *extra.get(atom.name, ())))
                ),
            )
            for atom in template.atoms
        ),
    )


def _deprotonate(template, name):
    """Remove a proton and lower the charge of its heavy atom by one."""
    (heavy,) = template.bonded_names(name)
    return replace(
        template,
        atoms=tuple(
            replace(atom, formal_charge=atom.formal_charge - 1)
            if atom.name == heavy
            else atom
            for atom in template.atoms
            if atom.name != name
        ),
        bonds=tuple(
            bond for bond in template.bonds if name not in (bond.atom1, bond.atom2)
        ),
        description=f"{template.description} -{name}",
    )


def _protonate(template, heavy, name):
    """Add a proton to a heavy atom and raise its charge by one."""
    leaving = template.name_to_atom[heavy].leaving
    return replace(
        template,
        atoms=(
            *(
                replace(atom, formal_charge=atom.formal_charge + 1)
                if atom.name == heavy
                else atom
                for atom in template.atoms
            ),
            AtomTemplate(name=name, element="H", leaving=leaving),
        ),
        bonds=(*template.bonds, BondTemplate(heavy, name)),
        description=f"{template.description} +{name}",
    )


def _fix_his_zwitterion(template):
    """Rewrite histidine without HE2 as the neutral HD1 tautomer.

    Removing HE2 from the CCD histidine cation leaves ND1 at +1 and NE2 at
    -1. The ring double bond moves from ND1-CE1 to NE2-CE1 and both
    charges become zero.
    """
    charges = {atom.name: atom.formal_charge for atom in template.atoms}
    if charges.get("ND1") != 1 or charges.get("NE2") != -1:
        return template
    orders = {frozenset(("ND1", "CE1")): 1, frozenset(("NE2", "CE1")): 2}
    return replace(
        template,
        atoms=tuple(
            replace(atom, formal_charge=0) if atom.name in ("ND1", "NE2") else atom
            for atom in template.atoms
        ),
        bonds=tuple(
            replace(
                bond, order=orders.get(frozenset((bond.atom1, bond.atom2)), bond.order)
            )
            for bond in template.bonds
        ),
    )


def _protonation_variants(template):
    """Return every protonation variant of a template.

    Every combination of removed acidic protons, each with and without
    the added basic proton, is generated. Arginine without both HH12 and
    HH22 is dropped, as is any variant that leaves a nitrogen negative
    that is not negative in the CCD definition (e.g. a histidine ring).
    """
    acidic = [
        proton
        for proton in _ACIDIC_PROTONS.get(template.name, [])
        if proton in template.atom_names
    ]
    basic = [
        site
        for site in _BASIC_ATOMS.get(template.name, [])
        if site[0] in template.atom_names
    ]
    negative = {
        atom.name
        for atom in template.atoms
        if atom.element == "N" and atom.formal_charge < 0
    }
    variants = []
    for n_removed in range(len(acidic) + 1):
        for removed in itertools.combinations(acidic, n_removed):
            if {"HH12", "HH22"} <= set(removed):
                continue
            variant = template
            for proton in removed:
                variant = _deprotonate(variant, proton)
            variants.append(variant)
            variants.extend(_protonate(variant, *site) for site in basic)
    variants = [_fix_his_zwitterion(variant) for variant in variants]
    return [
        variant
        for variant in variants
        if not any(
            atom.element == "N" and atom.formal_charge < 0 and atom.name not in negative
            for atom in variant.atoms
        )
    ]
