"""Perceive residue bonds and formal charges from wwPDB CCD templates.

Given parsed chains of ``_AtomRecord`` objects and existing bond orders
from ``read_pdb`` or ``read_mmcif``, this module matches each residue
against the protonation and termination variants of its wwPDB Chemical
Component Dictionary (CCD) template. Matched residues receive template
bond orders, atom formal charges, polymer backbone links (such as peptide
or phosphodiester bonds), and crosslinks (such as disulfide bridges).

In default (non-strict) mode, residues that do not match a CCD template
(such as small molecules, coarse-grained beads, or unprotonated crystal
structures) are left untouched. In strict mode, unmatched or ambiguous
residues raise ``MBuildError`` with per-variant diagnostics.
"""

# Portions of this module (crosslink filtering and leaving-fragment rules)
# follow the Open Force Field Initiative's PDB loading code, developed in
# openff-pablo and being merged into the OpenFF Toolkit
# (https://github.com/openforcefield/openff-toolkit), used under the MIT
# license:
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

import logging
from dataclasses import dataclass
from itertools import groupby
from operator import attrgetter

import numpy as np
from ele import element_from_symbol
from ele.exceptions import ElementError

from mbuild.exceptions import MBuildError
from mbuild.formats.ccd import CCDLibrary
from mbuild.utils.io import has_pycifrw

logger = logging.getLogger(__name__)

# Single-bond covalent radii in nm (Cordero et al., Dalton Trans. 2008).
# Used to compute the maximum backbone link distance between two residues
# as _LINK_DISTANCE_SCALE * (r_tail + r_head).
_COVALENT_RADII_NM = {
    "H": 0.031,
    "B": 0.084,
    "C": 0.076,
    "N": 0.071,
    "O": 0.066,
    "F": 0.057,
    "SI": 0.111,
    "P": 0.107,
    "S": 0.105,
    "CL": 0.102,
    "SE": 0.120,
    "BR": 0.120,
    "I": 0.139,
}
_DEFAULT_COVALENT_RADIUS_NM = 0.08
_LINK_DISTANCE_SCALE = 1.4

# Longest X-H bond (nm) accepted when placing generically named hydrogens
# (such as PyMOL's H01, H02) on their nearest heavy atom.
_MAX_XH_BOND = 0.15

# Elements checked for unsupported inter-residue S/Se bridges in strict mode.
_BRIDGING_ELEMENTS = frozenset(("S", "SE"))

_DEFAULT_LIBRARY = None


def _default_library():
    """Return a lazily initialized shared ``CCDLibrary`` instance."""
    global _DEFAULT_LIBRARY
    if _DEFAULT_LIBRARY is None:
        _DEFAULT_LIBRARY = CCDLibrary()
    return _DEFAULT_LIBRARY


@dataclass
class _ResidueGroup:
    """One contiguous residue of ``_AtomRecord`` objects in a chain."""

    chain_index: int
    chain_id: str
    resnum: int
    icode: str
    resname: str
    records: list

    @property
    def label(self):
        prefix = f"{self.chain_id}:" if self.chain_id else ""
        return f"{prefix}{self.resname}{self.resnum}{self.icode}"


@dataclass
class _Match:
    """One template variant match for a parsed residue."""

    variant: object
    record_atoms: dict
    missing: set
    expects_head: bool
    expects_tail: bool
    expected_links: frozenset
    renamed_hydrogens: dict


def perceive_residues(
    chains,
    bond_orders,
    library=None,
    strict=False,
    allow_advisory_ter=True,
):
    """Populate residue bonds and formal charges from CCD templates.

    Parameters
    ----------
    chains : list of list of _AtomRecord
        Chains of parsed atom records from ``read_pdb`` or ``read_mmcif``.
    bond_orders : dict
        Existing bond orders keyed by ``(serial1, serial2)`` pairs (from
        CONECT, ``_chem_comp_bond``, or ``_struct_conn``).
    library : CCDLibrary, optional, default=None
        Template library to query. Uses a shared default ``CCDLibrary``
        when None.
    strict : bool, optional, default=False
        If True, raise ``MBuildError`` when any residue is unknown,
        unmatched, or ambiguous. If False, leave unmatched residues
        unchanged.
    allow_advisory_ter : bool, optional, default=True
        If True (for PDB files), allow backbone links across a ``TER``
        boundary between same-chain residues of the same polymer class
        when numbering increases and the link-atom distance fits a bond.
        Set False for mmCIF files, where chain splits represent distinct
        entities.

    Returns
    -------
    chains : list of list of _AtomRecord
        The input chains, updated in place with perceived formal charges,
        missing elements, and canonicalized generic hydrogen names.
    bond_orders : dict
        Copy of ``bond_orders`` updated with perceived intra-residue,
        backbone, and crosslink bond orders.
    """
    if not chains:
        return chains, dict(bond_orders)
    if not has_pycifrw:
        if strict:
            raise MBuildError(
                "pycifrw is required for CCD residue template perception."
            )
        logger.debug(
            "pycifrw is not installed; skipping CCD residue template perception."
        )
        return chains, dict(bond_orders)

    if library is None:
        library = _default_library()

    groups = _group_residues(chains)
    if not groups:
        return chains, dict(bond_orders)

    # Look up template variants for each residue name once.
    variants_by_name = {}
    for group in groups:
        if group.resname not in variants_by_name:
            try:
                variants_by_name[group.resname] = library[group.resname]
            except KeyError:
                variants_by_name[group.resname] = []

    partners_of = _conect_partners(bond_orders)

    # Decide which residue pairs can form a polymer backbone link (linear
    # sequence-adjacent pairs plus head-to-tail cyclic chain closures).
    adjacent_pairs = _find_adjacent_pairs(
        groups,
        variants_by_name,
        partners_of=partners_of,
        allow_advisory_ter=allow_advisory_ter,
    )
    has_head = {later_idx for _, later_idx in adjacent_pairs}
    has_tail = {earlier_idx for earlier_idx, _ in adjacent_pairs}

    all_candidates = []
    for index, group in enumerate(groups):
        variants = variants_by_name[group.resname]
        if not variants:
            if strict:
                raise MBuildError(f"No CCD template found for residue {group.label}.")
            all_candidates.append([])
            continue
        try:
            candidates = _match_residue(
                group,
                variants,
                head_possible=index in has_head,
                tail_possible=index in has_tail,
            )
        except MBuildError:
            if not strict:
                all_candidates.append([])
                continue
            bridge_msg = _bridge_scope_conflict(
                group, groups, partners_of, variants_by_name
            )
            if bridge_msg is not None:
                raise MBuildError(bridge_msg) from None
            raise
        all_candidates.append(candidates)

    filtered = _filter_explicit_link_candidates(
        groups, all_candidates, variants_by_name, partners_of, strict=strict
    )

    registered_names = getattr(library, "_registered", frozenset())
    resolved = []
    for group, candidates in zip(groups, filtered):
        if not candidates:
            if not strict and group.resname.upper() in registered_names:
                logger.warning(
                    f"Registered CCD template for {group.label} did not "
                    "match in non-strict mode; pass strict=True for "
                    "per-variant diagnostics."
                )
            resolved.append(None)
            continue
        try:
            resolved.append(_matches_agree(candidates, group))
        except MBuildError:
            if strict:
                raise
            if group.resname.upper() in registered_names:
                logger.warning(
                    f"Registered CCD template for {group.label} matched "
                    "ambiguous variants in non-strict mode; pass strict=True "
                    "for diagnostics."
                )
            resolved.append(None)

    updated_bonds = dict(bond_orders)
    renamed_examples = []

    # Apply intra-residue chemistry (formal charges, elements, bonds).
    serial_by_name = []
    for group, match in zip(groups, resolved):
        name_to_serial = {}
        if match is None:
            serial_by_name.append(name_to_serial)
            continue
        for record in group.records:
            atom = match.record_atoms[id(record)]
            name_to_serial[atom.name] = record.serial
            record.formal_charge = atom.formal_charge
            if record.element is None:
                record.element = _parse_template_element(atom.element)
            if id(record) in match.renamed_hydrogens:
                old_name = record.name
                record.name = atom.name
                renamed_examples.append(f"{group.label} {old_name} -> {atom.name}")
        for bond in match.variant.bonds:
            s1 = name_to_serial.get(bond.atom1)
            s2 = name_to_serial.get(bond.atom2)
            if s1 is not None and s2 is not None:
                pair = (min(s1, s2), max(s1, s2))
                updated_bonds[pair] = float(bond.order)
        serial_by_name.append(name_to_serial)

    if renamed_examples:
        logger.warning(
            f"Renamed {len(renamed_examples)} generically named hydrogen(s) "
            f"to CCD names by geometry (e.g. {renamed_examples[0]})."
        )

    # Apply inter-residue polymer backbone links.
    for earlier_idx, later_idx in adjacent_pairs:
        earlier_match = resolved[earlier_idx]
        later_match = resolved[later_idx]
        if earlier_match is None or later_match is None:
            continue
        if earlier_match.expects_tail and later_match.expects_head:
            tail_name = earlier_match.variant.tail_link_atom
            head_name = later_match.variant.head_link_atom
            tail_serial = serial_by_name[earlier_idx].get(tail_name)
            head_serial = serial_by_name[later_idx].get(head_name)
            if tail_serial is not None and head_serial is not None:
                pair = (min(tail_serial, head_serial), max(tail_serial, head_serial))
                updated_bonds[pair] = 1.0
        elif strict and (earlier_match.expects_tail or later_match.expects_head):
            raise MBuildError(
                f"Inconsistent {earlier_match.variant.linking} link between "
                f"{groups[earlier_idx].label} and {groups[later_idx].label}."
            )

    return chains, updated_bonds


def _parse_template_element(symbol):
    """Convert a CCD element symbol to an ``ele`` Element, or None."""
    try:
        return element_from_symbol(symbol.capitalize())
    except ElementError:
        return None


def _element_symbol(record):
    """Return the uppercase element symbol of an ``_AtomRecord``, or ''."""
    if record.element is None:
        return ""
    return record.element.symbol.upper()


def _group_residues(chains):
    """Split chains of ``_AtomRecord`` objects into ``_ResidueGroup`` items."""
    groups = []
    for chain_index, chain in enumerate(chains):
        for _, atom_iter in groupby(chain, key=attrgetter("residue_key")):
            records = list(atom_iter)
            first = records[0]
            groups.append(
                _ResidueGroup(
                    chain_index=chain_index,
                    chain_id=first.chain_id,
                    resnum=first.residue_number,
                    icode=first.insertion_code,
                    resname=first.residue_name,
                    records=records,
                )
            )
    return groups


def _max_link_distance(earlier_variant, later_variant):
    """Return the maximum distance (nm) allowed for a backbone link."""
    tail_atom = earlier_variant.name_to_atom.get(earlier_variant.tail_link_atom)
    head_atom = later_variant.name_to_atom.get(later_variant.head_link_atom)
    r_tail = (
        _COVALENT_RADII_NM.get(tail_atom.element.upper(), _DEFAULT_COVALENT_RADIUS_NM)
        if tail_atom is not None
        else _DEFAULT_COVALENT_RADIUS_NM
    )
    r_head = (
        _COVALENT_RADII_NM.get(head_atom.element.upper(), _DEFAULT_COVALENT_RADIUS_NM)
        if head_atom is not None
        else _DEFAULT_COVALENT_RADIUS_NM
    )
    return _LINK_DISTANCE_SCALE * (r_tail + r_head)


def _find_adjacent_pairs(
    groups, variants_by_name, partners_of=None, allow_advisory_ter=True
):
    """Return ``(earlier_idx, later_idx)`` pairs that can share a backbone link.

    Includes sequence-adjacent pairs within each chain (and across advisory
    ``TER`` records in PDB files) as well as head-to-tail ring closures
    ``(end_idx, start_idx)`` for cyclic chains.
    """
    partners_of = partners_of or {}
    pairs = []
    for idx in range(len(groups) - 1):
        earlier = groups[idx]
        later = groups[idx + 1]
        earlier_variants = variants_by_name.get(earlier.resname)
        later_variants = variants_by_name.get(later.resname)
        if not earlier_variants or not later_variants:
            continue
        earlier_base = earlier_variants[0]
        later_base = later_variants[0]
        if not earlier_base.linking or earlier_base.linking != later_base.linking:
            continue
        if not earlier_base.tail_link_atom or not later_base.head_link_atom:
            continue
        if earlier.chain_index == later.chain_index:
            tail_pos = _record_pos(earlier, earlier_base.tail_link_atom)
            head_pos = _record_pos(later, later_base.head_link_atom)
            max_distance = _max_link_distance(earlier_base, later_base)
            if (
                tail_pos is not None
                and head_pos is not None
                and float(np.linalg.norm(tail_pos - head_pos)) > max_distance
            ):
                logger.debug(
                    f"Skipping {earlier_base.linking} link between "
                    f"{earlier.label} and {later.label}: "
                    f"{earlier_base.tail_link_atom}-{later_base.head_link_atom} "
                    f"distance exceeds {max_distance * 10:.1f} A (likely a "
                    "chain break or missing loop)."
                )
                continue
            pairs.append((idx, idx + 1))
            continue
        if not allow_advisory_ter:
            continue
        if not earlier.chain_id or earlier.chain_id != later.chain_id:
            continue
        reason = _ter_break_reason(earlier, later, earlier_base, later_base)
        if reason is None:
            logger.debug(
                f"Treating TER between {earlier.label} and {later.label} as "
                "advisory because numbering increases and the "
                f"{earlier_base.tail_link_atom}-{later_base.head_link_atom} "
                f"distance fits a {earlier_base.linking} link."
            )
            pairs.append((idx, idx + 1))

    # Check each maximal linear run for head-to-tail cyclization.
    linked_forward = {earlier_idx for earlier_idx, _ in pairs}
    run_start = 0
    while run_start < len(groups):
        run_end = run_start
        while run_end in linked_forward:
            run_end += 1
        if run_end > run_start and _can_close_cycle(
            groups[run_end], groups[run_start], variants_by_name, partners_of
        ):
            pairs.append((run_end, run_start))
        run_start = run_end + 1
    return pairs


def _record_by_name(group, atom_name):
    """Return the first ``_AtomRecord`` matching ``atom_name``, or None."""
    return next(
        (record for record in group.records if record.name == atom_name),
        None,
    )


def _can_close_cycle(tail_group, head_group, variants_by_name, partners_of):
    """Return True if ``tail_group`` and ``head_group`` form a cyclic backbone link."""
    tail_variants = variants_by_name.get(tail_group.resname)
    head_variants = variants_by_name.get(head_group.resname)
    if not tail_variants or not head_variants:
        return False
    tail_base = tail_variants[0]
    head_base = head_variants[0]
    if not tail_base.linking or tail_base.linking != head_base.linking:
        return False
    if not tail_base.tail_link_atom or not head_base.head_link_atom:
        return False
    tail_rec = _record_by_name(tail_group, tail_base.tail_link_atom)
    head_rec = _record_by_name(head_group, head_base.head_link_atom)
    if tail_rec is None or head_rec is None:
        return False
    if head_rec.serial in partners_of.get(tail_rec.serial, ()):
        return True
    distance = float(np.linalg.norm(tail_rec.position - head_rec.position))
    return distance <= _max_link_distance(tail_base, head_base)


def _record_pos(group, atom_name):
    """Return the position (nm) of a named record in a residue, or None."""
    return next(
        (record.position for record in group.records if record.name == atom_name),
        None,
    )


def _ter_break_reason(earlier, later, earlier_variant, later_variant):
    """Return why a TER between two same-chain residues breaks the chain, or None."""
    if not earlier_variant.linking or earlier_variant.linking != later_variant.linking:
        return "the residues do not share a polymer linkage class"
    tail_name = earlier_variant.tail_link_atom
    head_name = later_variant.head_link_atom
    if not tail_name or not head_name:
        return "one of the residues has no polymer link atom"
    if earlier.resnum is None or later.resnum is None:
        return "one of the residues has no residue number"
    if (later.resnum, later.icode) <= (earlier.resnum, earlier.icode):
        return (
            "the residue numbering does not increase across it "
            f"({earlier.resnum}{earlier.icode} then "
            f"{later.resnum}{later.icode})"
        )
    tail_pos = _record_pos(earlier, tail_name)
    head_pos = _record_pos(later, head_name)
    if tail_pos is None or head_pos is None:
        return (
            f"{earlier.label} or {later.label} carries no {tail_name} or "
            f"{head_name} record, so the {earlier_variant.linking} link "
            "cannot be measured"
        )
    distance = float(np.linalg.norm(tail_pos - head_pos))
    max_distance = _max_link_distance(earlier_variant, later_variant)
    if distance > max_distance:
        return (
            f"the {tail_name} atom of {earlier.label} and the {head_name} "
            f"atom of {later.label} are {distance * 10:.2f} A apart, which "
            f"is too far for a {earlier_variant.linking} link (limit "
            f"{max_distance * 10:.1f} A)"
        )
    return None


def _is_hydrogen_record(record):
    """Return True when an ``_AtomRecord`` represents a hydrogen."""
    symbol = _element_symbol(record)
    if symbol:
        return symbol == "H"
    return record.name.lstrip("0123456789").upper().startswith("H")


def _hydrogen_candidates_by_geometry(group, record, variant):
    """Return template hydrogens bonded to the heavy atom nearest to ``record``."""
    heavy = [r for r in group.records if not _is_hydrogen_record(r)]
    if not heavy:
        return []
    distances = [np.linalg.norm(r.position - record.position) for r in heavy]
    min_index = int(np.argmin(distances))
    if distances[min_index] > _MAX_XH_BOND:
        return []
    nearest = heavy[min_index]
    atom_by_name = variant.name_to_atom
    candidates = []
    for heavy_atom in variant.atoms_named(nearest.name):
        for name in variant.bonded_names(heavy_atom.name):
            atom = atom_by_name[name]
            if atom.element.upper() == "H" and atom not in candidates:
                candidates.append(atom)
    order = {atom.name: i for i, atom in enumerate(variant.atoms)}
    return sorted(candidates, key=lambda atom: order[atom.name])


def _assign_records(group, variant, known_names=None):
    """Assign each record of a residue to a template atom.

    Tries direct name lookup first; falls back to bipartite matching for
    PDB v2 synonym collisions and generically named hydrogens.
    """
    name_to_atom = variant.name_to_atom
    record_atoms = {}
    used = set()
    reason = None
    names_disagree = False
    for record in group.records:
        atom = name_to_atom.get(record.name)
        if atom is None:
            reason = f"atom name {record.name!r} is not in the template"
            names_disagree = True
            break
        if atom.name in used:
            reason = f"two records match template atom {atom.name!r}"
            names_disagree = True
            break
        symbol = _element_symbol(record)
        if symbol and symbol != atom.element.upper():
            reason = (
                f"element {symbol!r} of atom {record.name!r} "
                f"conflicts with template element {atom.element!r}"
            )
            break
        used.add(atom.name)
        record_atoms[id(record)] = atom
    if not names_disagree:
        return record_atoms, reason, {}
    return _assign_records_bipartite(group, variant, reason, known_names)


def _assign_records_bipartite(group, variant, reason, known_names=None):
    """Pair records with template atoms using Kuhn augmenting-path matching."""
    if known_names is None:
        known_names = set(variant.name_to_atom)
    candidates = []
    geometric_indices = set()
    for index, record in enumerate(group.records):
        symbol = _element_symbol(record)
        atoms = [
            atom
            for atom in variant.atoms_named(record.name)
            if not symbol or symbol == atom.element.upper()
        ]
        if not atoms and record.name not in known_names and _is_hydrogen_record(record):
            atoms = _hydrogen_candidates_by_geometry(group, record, variant)
            if atoms:
                geometric_indices.add(index)
        if not atoms:
            return {}, reason, {}
        candidates.append(atoms)

    holder = {}

    def augment(index, visited):
        for atom in candidates[index]:
            if atom.name in visited:
                continue
            visited.add(atom.name)
            held_by = holder.get(atom.name)
            if held_by is None or augment(held_by, visited):
                holder[atom.name] = index
                return True
        return False

    for index in range(len(candidates)):
        if not augment(index, set()):
            return {}, reason, {}

    atom_of = {index: name for name, index in holder.items()}
    name_to_atom = variant.name_to_atom
    record_atoms = {
        id(record): name_to_atom[atom_of[index]]
        for index, record in enumerate(group.records)
    }
    renamed_hydrogens = {
        id(group.records[index]): name_to_atom[atom_of[index]].name
        for index in geometric_indices
    }
    return record_atoms, None, renamed_hydrogens


def _leaving_expectations(variant, missing, head_possible, tail_possible):
    """Return expected backbone flags, explicit link sites, and explained atoms."""
    head_atom = variant.head_link_atom
    tail_atom = variant.tail_link_atom
    head_frag = variant.head_fragment
    tail_frag = variant.tail_fragment

    expects_head = head_possible and bool(head_frag) and head_frag <= missing
    expects_tail = tail_possible and bool(tail_frag) and tail_frag <= missing

    explained = (head_frag if expects_head else set()) | (
        tail_frag if expects_tail else set()
    )
    expected_links = set()
    for site_atom, fragment in variant.link_sites.items():
        if site_atom == head_atom and expects_head:
            continue
        if site_atom == tail_atom and expects_tail:
            continue
        if fragment <= missing:
            expected_links.add(site_atom)
            explained |= fragment
    return expects_head, expects_tail, frozenset(expected_links), explained


def _no_match_message(group, variants, reasons):
    """Build a diagnostic error message when no template variant fits."""
    details = "\n  ".join(reasons)
    accepted = sorted({name for variant in variants for name in variant.name_to_atom})
    return (
        f"Could not match residue {group.label} against any "
        f"template variant:\n  {details}\n"
        f"The {group.resname} template accepts these {len(accepted)} "
        f"atom names: {', '.join(accepted)}.\n"
        "Check that the file is fully protonated (e.g. run pdbfixer "
        "or reduce) and uses standard PDB atom names."
    )


def _match_residue(group, variants, head_possible, tail_possible):
    """Match one residue against its CCD template variants."""
    matches = []
    reasons = []
    known_names = set().union(*(variant.name_to_atom for variant in variants))
    for variant in variants:
        record_atoms, reason, renamed = _assign_records(group, variant, known_names)
        if reason is not None:
            reasons.append(f"{variant.description}: {reason}")
            continue
        used = {atom.name for atom in record_atoms.values()}
        missing = variant.atom_names - used
        expects_head, expects_tail, expected_links, explained = _leaving_expectations(
            variant, missing, head_possible, tail_possible
        )
        if missing != explained:
            reasons.append(
                f"{variant.description}: atoms {sorted(missing - explained)} "
                "are missing but not part of a leaving fragment"
            )
            continue
        matches.append(
            _Match(
                variant=variant,
                record_atoms=record_atoms,
                missing=missing,
                expects_head=expects_head,
                expects_tail=expects_tail,
                expected_links=expected_links,
                renamed_hydrogens=renamed,
            )
        )
    if not matches:
        raise MBuildError(_no_match_message(group, variants, reasons))
    return matches


def _conect_partners(bond_orders):
    """Map each atom serial to the set of serials bonded to it."""
    partners_of = {}
    for serial1, serial2 in bond_orders:
        if serial1 == serial2:
            continue
        partners_of.setdefault(serial1, set()).add(serial2)
        partners_of.setdefault(serial2, set()).add(serial1)
    return partners_of


def _bridge_scope_conflict(group, groups, partners_of, variants_by_name):
    """Report when an unsupported S/Se bridge caused a match failure, or None."""
    variants = variants_by_name.get(group.resname)
    if not variants:
        return None
    record_by_serial = {
        record.serial: (other, record) for other in groups for record in other.records
    }

    def bridging_atom(other, record):
        other_variants = variants_by_name.get(other.resname)
        if not other_variants:
            return None
        atom = other_variants[0].name_to_atom.get(record.name)
        if atom is None or atom.element.upper() not in _BRIDGING_ELEMENTS:
            return None
        return atom

    template = variants[0]
    present = {}
    for record in group.records:
        atom = template.name_to_atom.get(record.name)
        if atom is not None:
            present[atom.name] = record
    for name, record in present.items():
        atom = bridging_atom(group, record)
        if atom is None:
            continue
        hydrogens = [
            other
            for other in template.bonded_names(name)
            if template.name_to_atom[other].element == "H"
        ]
        if not hydrogens or all(other in present for other in hydrogens):
            continue
        for serial in partners_of.get(record.serial, ()):
            partner = record_by_serial.get(serial)
            if partner is None:
                continue
            partner_group, partner_record = partner
            partner_atom = bridging_atom(partner_group, partner_record)
            if partner_atom is None:
                continue
            if (
                group.resname.upper() == "CYS"
                and partner_group.resname.upper() == "CYS"
            ):
                continue
            missing = [other for other in hydrogens if other not in present]
            noun = "hydrogen" if len(missing) == 1 else "hydrogens"
            names = " and ".join(missing)
            return (
                f"CONECT record between {group.label} {name} and "
                f"{partner_group.label} {partner_atom.name} joins two sulfur "
                "or selenium atoms, but mBuild forms disulfide bridges between "
                "CYS residues only. To load without the bridge, remove that "
                f"CONECT record and add the {noun} {names} to {group.label}."
            )
    return None


def _explicit_link_message(group, rejected):
    """Build an error message when explicit CONECT/_struct_conn links conflict."""
    match, site_atom, linked = rejected[0]
    for candidate in rejected:
        if candidate[2] and candidate[1] not in candidate[0].expected_links:
            match, site_atom, linked = candidate
            break
    leaving = sorted(match.variant.leaving_fragment_of(site_atom))
    if linked:
        return (
            f"Residue {group.label}: an inter-residue bond joins its "
            f"{site_atom} atom to another residue, but its leaving atoms "
            f"{leaving} are still present."
        )
    return (
        f"Residue {group.label} is missing its {leaving} atoms on {site_atom}, "
        "signaling an inter-residue link, but no adjacent backbone neighbor "
        "or CONECT/_struct_conn bond connects it to a partner."
    )


def _filter_explicit_link_candidates(
    groups, all_candidates, variants_by_name, partners_of, strict=False
):
    """Filter candidate matches using explicit CONECT/_struct_conn inter-residue links.

    Handles disulfides, branched glycans, dendrimers, stapled or lactam-bridged
    peptides, and any custom residue with multiple leaving-atom link sites.
    """

    def atom_serials(group, match):
        serials = {}
        for record in group.records:
            atom = match.record_atoms.get(id(record))
            if atom is not None:
                serials[atom.name] = record.serial
        return serials

    serial_owner = {}
    for index, (group, candidates) in enumerate(zip(groups, all_candidates)):
        for match in candidates:
            if not match.expected_links:
                continue
            serials = atom_serials(group, match)
            for site_atom in match.expected_links:
                serial = serials.get(site_atom)
                if serial is not None:
                    serial_owner[serial] = index

    link_sites_by_name = {
        resname: set().union(*(v.link_sites for v in variants)) if variants else set()
        for resname, variants in variants_by_name.items()
    }

    filtered = []
    for index, (group, candidates) in enumerate(zip(groups, all_candidates)):
        if not candidates:
            filtered.append([])
            continue
        res_link_sites = link_sites_by_name.get(group.resname, set())
        kept = []
        rejected = []
        for match in candidates:
            if not res_link_sites:
                kept.append(match)
                continue
            serials = atom_serials(group, match)
            backbone_sites = set()
            if match.expects_head and match.variant.head_link_atom:
                backbone_sites.add(match.variant.head_link_atom)
            if match.expects_tail and match.variant.tail_link_atom:
                backbone_sites.add(match.variant.tail_link_atom)

            conflict = None
            for site_atom in sorted(res_link_sites - backbone_sites):
                serial = serials.get(site_atom)
                if serial is None:
                    continue
                linked = any(
                    serial_owner.get(other, index) != index
                    for other in partners_of.get(serial, ())
                )
                expects = site_atom in match.expected_links
                if expects != linked:
                    conflict = (match, site_atom, linked)
                    break
            if conflict is None:
                kept.append(match)
            else:
                rejected.append(conflict)
        if not kept and strict:
            raise MBuildError(_explicit_link_message(group, rejected))
        filtered.append(kept)
    return filtered


def _matches_agree(matches, group):
    """Verify all surviving matches assign identical chemistry and return the first."""
    reference = matches[0]

    def fingerprint(match):
        present = {atom.name for atom in match.record_atoms.values()}
        charges = tuple(
            sorted(
                (atom.name, atom.formal_charge) for atom in match.record_atoms.values()
            )
        )
        bonds = tuple(
            sorted(
                (*sorted((bond.atom1, bond.atom2)), bond.order)
                for bond in match.variant.bonds
                if bond.atom1 in present and bond.atom2 in present
            )
        )
        return (
            charges,
            bonds,
            match.expects_head,
            match.expects_tail,
            match.expected_links,
        )

    reference_fingerprint = fingerprint(reference)
    for match in matches[1:]:
        if fingerprint(match) != reference_fingerprint:
            raise MBuildError(
                f"Residue {group.label} matches multiple template variants "
                "that disagree on chemistry. This usually means the "
                "protonation state is incomplete or inconsistent."
            )
    return reference
