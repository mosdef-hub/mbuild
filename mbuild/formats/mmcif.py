"""Read and write mBuild Compounds as PDBx/mmCIF files."""

import logging
import re
import string
from dataclasses import dataclass, field
from itertools import count, groupby, product
from operator import attrgetter

import numpy as np

from mbuild.exceptions import MBuildError
from mbuild.formats.pdb import (
    STANDARD_RESIDUES,
    _AtomRecord,
    _box_from_cell,
    _build_compound,
    _group_particles,
    _insertion_code,
    _keep_first_alt_locs,
    _kekule_bond_orders,
    _parse_element,
    _residue_numbers,
    _unique_atom_names,
)
from mbuild.utils.io import import_

__all__ = ["read_mmcif", "write_mmcif"]

logger = logging.getLogger(__name__)

# Values that mark a missing item: "?" for unknown, "." for not applicable
_CIF_NULLS = frozenset("?.")

# Bond orders of value_order (_chem_comp_bond) and pdbx_value_order (_struct_conn)
_BOND_ORDERS = {"sing": 1.0, "doub": 2.0, "trip": 3.0, "quad": 4.0, "arom": 1.5}

# The _struct_conn types that are covalent bonds, as read by OpenMM. The
# others, such as hydrog (hydrogen bonds) and metalc (metal coordination), are
# not bonds in the topology.
_COVALENT_CONNECTIONS = ("covale", "disulf", "modres")

# value_order / pdbx_value_order written for each bond order, as spelled in the
# PDBx/mmCIF dictionary
_ORDER_NAMES = {1.0: "sing", 2.0: "doub", 3.0: "trip", 4.0: "quad"}

# Written as "." (not applicable); None is written as "?" (unknown)
_NOT_APPLICABLE = object()


def read_mmcif(
    filename,
    compound=None,
    coords_only=False,
    infer_hierarchy=True,
    perceive_residues=True,
    ccd_library=None,
    strict=False,
):
    """Read a PDBx/mmCIF file into a Compound.

    Parameters
    ----------
    filename : str
        Path of the PDBx/mmCIF file (``.cif``, ``.mmcif`` or ``.pdbx``).
    compound : mb.Compound, optional, default=None
        Compound to add the structure to. A new Compound is made if None.
    coords_only : bool, optional, default=False
        Only set the positions of the particles of ``compound``, in file order.
    infer_hierarchy : bool, optional, default=True
        If True, each residue becomes a Compound. If False, atoms are added
        directly to their chain.
    perceive_residues : bool, optional, default=True
        If True, match residues against wwPDB CCD templates to populate
        intra-residue bond orders, atom formal charges, peptide bonds, and
        disulfides. Residues that do not match a template are left unchanged
        unless ``strict`` is True.
    ccd_library : mbuild.formats.ccd.CCDLibrary, optional, default=None
        Template library used when ``perceive_residues`` is True. Uses the
        shared bundled library when None.
    strict : bool, optional, default=False
        If True (with ``perceive_residues=True``), raise ``MBuildError`` if
        any residue cannot be matched unambiguously to a CCD template.

    Returns
    -------
    compound : mb.Compound

    Notes
    -----
    The hierarchy is the same as for ``read_pdb``: one Compound per chain,
    labeled ``chain[$]``, when the file has more than one chain, and one
    Compound per residue, named after the residue. As in OpenMM, a chain ends
    where ``auth_asym_id`` or ``label_asym_id`` changes, so a protein and the
    waters listed after it are separate chains, as with a TER record. Chain
    IDs, residue numbers and names, and atom names are read from the
    ``auth_*`` items of ``_atom_site``, the ones a PDB file holds and papers
    cite, or from the ``label_*`` items when those are missing. Residue
    numbers, insertion codes and chain IDs are stored in ``residue_number``,
    ``insertion_code`` and ``chain_id``, and chain IDs can be longer than one
    character.

    Elements are read from ``type_symbol``, and particles with no element
    there get none; formal charges are read from ``pdbx_formal_charge``. The
    box is read from ``_cell``, except for the placeholder cell of
    a = b = c = 1 Angstrom given to structures not determined by
    crystallography (NMR, cryo-EM): no molecule fits in it, so the Compound
    gets no box. Only the atoms of the first model are read,
    and only the first alternate location of each residue is kept.

    Bonds are read from ``_struct_conn`` (bonds between particular atoms) and
    ``_chem_comp_bond`` (the bonds of each residue, applied to every residue
    with that name, matched by the ``label_*`` names it uses), with orders
    from ``pdbx_value_order`` and ``value_order``. A bond with no order given
    is read as a single bond. When ``perceive_residues`` is True, standard
    protonated residues matched against CCD templates also receive template
    bond orders, formal charges, peptide bonds, and disulfides.
    """
    CifFile = import_("CifFile")
    block = CifFile.ReadCif(str(filename)).first_block()
    rows = _cif_rows(block, "_atom_site")
    if not rows or "cartn_x" not in rows[0]:
        raise MBuildError(
            f"{filename} has no _atom_site.Cartn_x items, so it is not a "
            "PDBx/mmCIF file. Crystal structures in small-molecule CIF files "
            "can be loaded with mbuild.lattice.load_cif."
        )
    rows = _first_model(rows)
    atoms = [_atom_record(serial, row) for serial, row in enumerate(rows)]
    # As in OpenMM, a chain ends where auth_asym_id or label_asym_id changes,
    # e.g. between a protein and the waters that share its chain ID
    chain_keys = [
        (atom.chain_id, _item(row, "label_asym_id")) for atom, row in zip(atoms, rows)
    ]
    chains = [
        [atoms[i] for i, _ in run]
        for _, run in groupby(enumerate(chain_keys), key=lambda item: item[1])
    ]
    chains = _keep_first_alt_locs(chains)

    bond_orders = _chem_comp_bond_orders(block, chains, rows)
    bond_orders.update(_struct_conn_orders(block, rows))
    if perceive_residues and not coords_only:
        from mbuild.formats.residue_matching import (
            perceive_residues as _perceive_residues,
        )

        chains, bond_orders = _perceive_residues(
            chains,
            bond_orders,
            library=ccd_library,
            strict=strict,
            allow_advisory_ter=False,
        )
    return _build_compound(
        filename,
        chains,
        bond_orders,
        _parse_cell(block),
        compound,
        coords_only,
        infer_hierarchy,
    )


def write_mmcif(compound, filename, residues=None, box=None, include_ports=False):
    """Write a Compound to a PDBx/mmCIF file.

    Parameters
    ----------
    compound : mb.Compound
        The Compound to write.
    filename : str
        Path of the file to write (``.cif``, ``.mmcif`` or ``.pdbx``).
    residues : str or list of str, optional, default=None
        Names of the Compounds to write as residues, used for particles with
        no ``residue_number`` set on them or their ancestors.
    box : mb.Box, optional, default=None
        Box written to ``_cell``. If None, ``compound.box`` is used, and if
        that is None too, no ``_cell`` is written.
    include_ports : bool, optional, default=False
        Write the particles of ports, as atoms named ``VS`` in a residue
        named ``PRT``.

    Notes
    -----
    Residues and residue numbers are chosen as in ``write_pdb`` (see
    ``pdb_residues``), but names are not cut, since mmCIF has no column
    widths. Atom names repeated within a residue are numbered (``H`` becomes
    ``H1``, ``H2``, ...), because readers such as OpenMM keep only one atom
    per name. There are no limits on the number of atoms, residues or chains,
    and chain IDs can be longer than one character.

    Every residue is written in a chain. Each Compound with a ``chain_id`` is
    a chain. Residues with no ``chain_id`` are given new chains, with a
    warning: each molecule with more than one residue, such as a polymer, is
    its own chain, and molecules of one residue, such as water, ions or a
    co-solvent, share one chain per residue name. The chain ID is written as
    ``auth_asym_id`` and, unless an earlier chain used the same ID, as
    ``label_asym_id``, which must be unique to each chain; the residue number
    is written as ``auth_seq_id`` and ``label_seq_id``.

    Bonds are written once each: in ``_chem_comp_bond`` for residue names
    whose residues all have the same bonds, which is where OpenMM reads bond
    orders, and in ``_struct_conn`` for every other bond, such as those
    between residues. Aromatic bonds are written in Kekule form, as in
    ``write_pdb``; the Compound is not changed. Bonds with no order
    ("unspecified") are written with order ``?``, which ``read_mmcif`` reads
    as a single bond. Particles with no element get
    ``?`` as ``type_symbol``, and formal charges are written as
    ``pdbx_formal_charge``.
    """
    if box is None:
        box = compound.box
    written = _mmcif_residues(compound, residues, include_ports)
    residue_of = {p: residue for residue in written for p in residue.particles}
    bonds = _written_bonds(compound, residue_of)
    template_bonds = _template_bonds(written, bonds, residue_of)

    lines = ["data_mbuild", "#"]
    if box is not None:
        lines += _cell_lines(box)
    lines += _loop("_atom_site", _ATOM_SITE_ITEMS, _atom_site_rows(written))
    lines += _loop(
        "_chem_comp", ["id"], [[r] for r in dict.fromkeys(r.name for r in written)]
    )
    lines += _loop(
        "_chem_comp_bond",
        ["comp_id", "atom_id_1", "atom_id_2", "value_order"],
        [
            [residue_name, name1, name2, _order_name(order)]
            for residue_name, residue_bonds in template_bonds.items()
            for name1, name2, order in residue_bonds
        ],
    )
    covered = set(template_bonds)
    connections = [
        bond
        for bond in bonds
        if residue_of[bond[0]].name not in covered
        or residue_of[bond[0]] is not residue_of[bond[1]]
    ]
    lines += _loop(
        "_struct_conn",
        _STRUCT_CONN_ITEMS,
        [
            [f"bond{i}", "covale"]
            + _partner_ids(particle1, residue_of)
            + _partner_ids(particle2, residue_of)
            + [_order_name(order)]
            for i, (particle1, particle2, order) in enumerate(connections, start=1)
        ],
    )
    with open(filename, "w") as f:
        f.write("\n".join(lines) + "\n")


def _cif_rows(block, category):
    """Return the rows of a CIF category as dicts keyed by item name.

    pycifrw gives item names in lower case. A category with a single row is
    written as key-value pairs rather than a ``loop_``, and pycifrw then
    returns strings instead of lists.
    """
    prefix = category.lower() + "."
    columns = {}
    for key in block.keys():  # noqa: SIM118 (StarBlock has no __iter__)
        if key.lower().startswith(prefix):
            value = block[key]
            columns[key[len(prefix) :].lower()] = (
                [value] if isinstance(value, str) else value
            )
    return [dict(zip(columns, values)) for values in zip(*columns.values())]


def _item(row, *names):
    """Return the first of the items ``names`` that ``row`` holds, or ""."""
    for name in names:
        value = row.get(name)
        if value is not None and value not in _CIF_NULLS:
            return value
    return ""


def _first_model(rows):
    """Return the rows of ``_atom_site`` that belong to the first model."""
    first = _item(rows[0], "pdbx_pdb_model_num")
    return [row for row in rows if _item(row, "pdbx_pdb_model_num") == first]


def _atom_record(serial, row):
    """Return an ``_AtomRecord`` for a row of ``_atom_site``.

    Atoms are numbered by their position in the file, since ``_atom_site.id``
    need not be a number.
    """
    residue_number = _item(row, "auth_seq_id", "label_seq_id")
    return _AtomRecord(
        serial=serial,
        name=_item(row, "auth_atom_id", "label_atom_id"),
        alt_loc=_item(row, "label_alt_id"),
        residue_name=_item(row, "auth_comp_id", "label_comp_id"),
        chain_id=_item(row, "auth_asym_id", "label_asym_id"),
        residue_number=int(residue_number) if residue_number else None,
        insertion_code=_item(row, "pdbx_pdb_ins_code"),
        position=np.array(
            [float(row["cartn_x"]), float(row["cartn_y"]), float(row["cartn_z"])]
        )
        / 10,
        element=_parse_element(_item(row, "type_symbol")),
        formal_charge=_parse_formal_charge(_item(row, "pdbx_formal_charge")),
    )


def _parse_formal_charge(text):
    """Return the formal charge given by ``pdbx_formal_charge``, or None."""
    if not text:
        return None
    try:
        return int(text)
    except ValueError:
        logger.warning(f"Formal charge {text!r} in pdbx_formal_charge is not read.")
        return None


def _parse_cell(block):
    """Return the box given by ``_cell``, or None if there is none."""
    (cell,) = _cif_rows(block, "_cell") or [{}]
    lengths = [_item(cell, f"length_{axis}") for axis in "abc"]
    angles = [_item(cell, f"angle_{angle}") for angle in ("alpha", "beta", "gamma")]
    if not all(lengths):
        return None
    # A standard uncertainty may follow a value in parentheses, e.g. 45.029(3)
    lengths = [float(length.split("(")[0]) for length in lengths]
    angles = [float(angle.split("(")[0]) if angle else 90.0 for angle in angles]
    return _box_from_cell(lengths, angles)


def _chem_comp_bond_orders(block, chains, rows):
    """Return {(serial1, serial2): bond order} from ``_chem_comp_bond``.

    Each row defines a bond between two atom names of a residue type, which
    is added to every residue of that name that has both atoms. Residues and
    atoms are matched by their ``label_*`` names, which are the names
    ``_chem_comp_bond`` uses, since the ``auth_*`` names a particle is given
    can differ.
    """
    bonds_of = {}  # residue name -> [(atom name 1, atom name 2, bond order)]
    for row in _cif_rows(block, "_chem_comp_bond"):
        bonds_of.setdefault(row["comp_id"], []).append(
            (row["atom_id_1"], row["atom_id_2"], _bond_order(row, "value_order"))
        )
    bond_orders = {}
    if not bonds_of:
        return bond_orders
    for chain in chains:
        for _, residue_atoms in groupby(chain, attrgetter("residue_key")):
            residue_rows = [(atom.serial, rows[atom.serial]) for atom in residue_atoms]
            residue_name = _item(residue_rows[0][1], "label_comp_id", "auth_comp_id")
            if residue_name not in bonds_of:
                continue
            serial_of = {
                _item(row, "label_atom_id", "auth_atom_id"): serial
                for serial, row in residue_rows
            }
            for name1, name2, bond_order in bonds_of[residue_name]:
                if name1 in serial_of and name2 in serial_of:
                    pair = sorted((serial_of[name1], serial_of[name2]))
                    bond_orders[tuple(pair)] = bond_order
    return bond_orders


def _struct_conn_orders(block, rows):
    """Return {(serial1, serial2): bond order} from ``_struct_conn``.

    Each partner is found by its ``auth_*`` IDs when the row has them, and by
    its ``label_*`` IDs otherwise, as files written by OpenMM have only those.
    """
    connections = [
        row
        for row in _cif_rows(block, "_struct_conn")
        if _item(row, "conn_type_id").lower().startswith(_COVALENT_CONNECTIONS)
    ]
    if not connections:
        return {}
    serial_of = {}  # (ID kind, IDs of the atom) -> serial of its first atom
    for serial, row in enumerate(rows):
        for kind in ("auth", "label"):
            serial_of.setdefault((kind, *_atom_site_ids(row, kind)), serial)

    bond_orders = {}
    for row in connections:
        serials = []
        for partner in ("1", "2"):
            kind = "auth" if _item(row, f"ptnr{partner}_auth_asym_id") else "label"
            serials.append(serial_of.get((kind, *_struct_conn_ids(row, partner, kind))))
        if None in serials:
            logger.warning(
                f"Bond {_item(row, 'id')!r} in _struct_conn is not read, since "
                "one of its atoms is not in _atom_site."
            )
            continue
        bond_orders[tuple(sorted(serials))] = _bond_order(row, "pdbx_value_order")
    return bond_orders


def _atom_site_ids(row, kind):
    """Return the chain, residue and atom IDs of a row of ``_atom_site``."""
    ins_code = _item(row, "pdbx_pdb_ins_code") if kind == "auth" else ""
    return (
        _item(row, f"{kind}_asym_id"),
        _item(row, f"{kind}_seq_id"),
        ins_code,
        _item(row, f"{kind}_comp_id", "label_comp_id"),
        _item(row, "label_atom_id", "auth_atom_id"),
    )


def _struct_conn_ids(row, partner, kind):
    """Return the IDs of partner "1" or "2" of a row of ``_struct_conn``."""
    prefix = f"ptnr{partner}_{kind}"
    ins_code = _item(row, f"pdbx_ptnr{partner}_pdb_ins_code") if kind == "auth" else ""
    return (
        _item(row, f"{prefix}_asym_id"),
        _item(row, f"{prefix}_seq_id"),
        ins_code,
        _item(row, f"{prefix}_comp_id", f"ptnr{partner}_label_comp_id"),
        _item(row, f"ptnr{partner}_label_atom_id", f"ptnr{partner}_auth_atom_id"),
    )


def _bond_order(row, item):
    """Return the bond order in ``item`` of ``row``, or 1.0 if none is given."""
    return _BOND_ORDERS.get(_item(row, item).lower(), 1.0)


@dataclass
class _MMCIFResidue:
    """A residue as ``write_mmcif`` writes it."""

    name: str
    number: int
    insertion_code: str
    chain_id: str  # written as auth_asym_id
    asym_id: str  # written as label_asym_id, unique to the chain
    particles: list = field(default_factory=list)
    atom_names: dict = field(init=False)

    def __post_init__(self):
        self.atom_names = _unique_atom_names(self.particles, self.name, max_length=None)


_ATOM_SITE_ITEMS = [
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
    "occupancy",
    "B_iso_or_equiv",
    "pdbx_formal_charge",
    "auth_seq_id",
    "auth_comp_id",
    "auth_asym_id",
    "auth_atom_id",
    "pdbx_PDB_model_num",
]

_STRUCT_CONN_ITEMS = (
    ["id", "conn_type_id"]
    + [
        f"{prefix}{partner}_{item}"
        for partner in ("1", "2")
        for prefix, item in (
            ("ptnr", "label_asym_id"),
            ("ptnr", "label_comp_id"),
            ("ptnr", "label_seq_id"),
            ("ptnr", "label_atom_id"),
            ("ptnr", "auth_asym_id"),
            ("ptnr", "auth_seq_id"),
            ("pdbx_ptnr", "PDB_ins_code"),
        )
    ]
    + ["pdbx_value_order"]
)


def _mmcif_residues(compound, residues, include_ports):
    """Return the residues of a Compound, in chains, as ``write_mmcif`` writes them."""
    grouped = _group_particles(compound, residues, include_ports)
    taken = {chain.chain_id for chain in grouped if chain is not None}
    new_ids = _new_chain_ids(taken)
    chains = []  # (chain ID, {residue: particles})
    generated = []
    for chain, owners in grouped.items():
        if chain is not None:
            chains.append((chain.chain_id, owners))
            continue
        for molecule_owners in _unlabeled_chains(compound, owners):
            chain_id = next(new_ids)
            generated.append(chain_id)
            chains.append((chain_id, molecule_owners))
    if generated:
        logger.warning(
            f"Residues with no chain_id were given new chains {generated[:5]}"
            f"{'...' if len(generated) > 5 else ''}: one per molecule of more "
            "than one residue (such as a polymer), and one per residue name for "
            "molecules of one residue (such as water or ions). Set chain_id on "
            "the Compounds to choose the chains."
        )

    written = []
    used_asym_ids = set()
    for chain_id, owners in chains:
        asym_id = chain_id if chain_id not in used_asym_ids else next(new_ids)
        used_asym_ids.add(asym_id)
        numbers = _residue_numbers(list(owners), chain_id)
        for (owner, particles), number in zip(owners.items(), numbers):
            written.append(
                _MMCIFResidue(
                    name=owner if isinstance(owner, str) else owner.name,
                    number=number,
                    insertion_code=_insertion_code(owner),
                    chain_id=chain_id,
                    asym_id=asym_id,
                    particles=particles,
                )
            )
    return written


def _unlabeled_chains(compound, owners):
    """Split residues with no chain into the chains ``write_mmcif`` gives them.

    ``owners`` maps each residue to its particles. Residues joined by bonds
    form a molecule; a molecule of several residues is one chain, and
    molecules of one residue are put in one chain per residue name. Chains
    are returned in the order their first residue appears.
    """
    owner_of = {p: owner for owner, particles in owners.items() for p in particles}
    parent = {owner: owner for owner in owners}

    def root(owner):
        while parent[owner] is not owner:
            parent[owner] = parent[parent[owner]]
            owner = parent[owner]
        return owner

    for particle1, particle2 in compound.bonds():
        if particle1 in owner_of and particle2 in owner_of:
            root1, root2 = root(owner_of[particle1]), root(owner_of[particle2])
            if root1 is not root2:
                parent[root2] = root1

    molecules = {}  # root residue -> residues of the molecule
    for owner in owners:
        molecules.setdefault(root(owner), []).append(owner)
    chains = {}  # molecule root, or a residue name -> {residue: particles}
    for molecule in molecules.values():
        if len(molecule) > 1:
            key = molecule[0]
        else:
            key = _residue_name(molecule[0])
        chain = chains.setdefault(key, {})
        for owner in molecule:
            chain[owner] = owners[owner]
    return list(chains.values())


def _residue_name(owner):
    """Return the name of a residue, a Compound or a default name."""
    return owner if isinstance(owner, str) else owner.name


def _new_chain_ids(taken):
    """Yield chain IDs A, ..., Z, AA, AB, ... not in ``taken``, adding each."""
    for length in count(1):
        for letters in product(string.ascii_uppercase, repeat=length):
            chain_id = "".join(letters)
            if chain_id not in taken:
                taken.add(chain_id)
                yield chain_id


def _written_bonds(compound, residue_of):
    """Return (particle1, particle2, bond order) of every written bond.

    Aromatic bonds are given their Kekule orders.
    """
    bonds = [
        (p1, p2, data["bond_order"])
        for p1, p2, data in compound.bonds(return_bond_order=True)
        if p1 in residue_of and p2 in residue_of
    ]
    if any(order == 1.5 for *_, order in bonds):
        kekule = _kekule_bond_orders(compound)
        bonds = [
            (p1, p2, kekule.get(frozenset((p1, p2)), order)) for p1, p2, order in bonds
        ]
    return bonds


def _template_bonds(written, bonds, residue_of):
    """Return {residue name: bonds} for residue names written in ``_chem_comp_bond``.

    A residue name is included if all its residues have the same bonds within
    them, given as (atom name 1, atom name 2, bond order).
    """
    within = {id(residue): set() for residue in written}
    for particle1, particle2, order in bonds:
        residue = residue_of[particle1]
        if residue is residue_of[particle2]:
            names = sorted(
                (residue.atom_names[particle1], residue.atom_names[particle2])
            )
            within[id(residue)].add((*names, order))
    bonds_of = {}  # residue name -> bond sets of its residues
    for residue in written:
        bonds_of.setdefault(residue.name, []).append(frozenset(within[id(residue)]))
    return {
        name: sorted(sets[0])
        for name, sets in bonds_of.items()
        if sets[0] and all(bond_set == sets[0] for bond_set in sets)
    }


def _atom_site_rows(written):
    """Return the rows of ``_atom_site``, one per particle."""
    rows = []
    for residue in written:
        group = "ATOM" if residue.name in STANDARD_RESIDUES else "HETATM"
        for particle in residue.particles:
            atom_name = residue.atom_names[particle]
            x, y, z = particle.pos * 10
            charge = None if particle.port_particle else particle.formal_charge
            rows.append(
                [
                    group,
                    len(rows) + 1,
                    particle.element.symbol if particle.element else None,
                    atom_name,
                    _NOT_APPLICABLE,
                    residue.name,
                    residue.asym_id,
                    residue.number,
                    residue.insertion_code or None,
                    f"{x:.3f}",
                    f"{y:.3f}",
                    f"{z:.3f}",
                    "1.00",
                    "0.00",
                    charge,
                    residue.number,
                    residue.name,
                    residue.chain_id,
                    atom_name,
                    1,
                ]
            )
    return rows


def _partner_ids(particle, residue_of):
    """Return the items of one partner of a ``_struct_conn`` row."""
    residue = residue_of[particle]
    return [
        residue.asym_id,
        residue.name,
        residue.number,
        residue.atom_names[particle],
        residue.chain_id,
        residue.number,
        residue.insertion_code or None,
    ]


def _order_name(order):
    """Return the value_order of a bond order, or None if it has none."""
    return _ORDER_NAMES.get(float(order))


def _cell_lines(box):
    """Return the ``_cell`` items of a box, with lengths in Angstroms."""
    lengths = [length * 10 for length in box.lengths]
    return [
        *(f"_cell.length_{axis} {length:.4f}" for axis, length in zip("abc", lengths)),
        *(
            f"_cell.angle_{name} {angle:.4f}"
            for name, angle in zip(("alpha", "beta", "gamma"), box.angles)
        ),
        "#",
    ]


def _loop(category, items, rows):
    """Return the lines of a CIF loop, with columns aligned, or [] if no rows."""
    if not rows:
        return []
    rows = [[_cif_value(value) for value in row] for row in rows]
    widths = [max(len(row[i]) for row in rows) for i in range(len(items))]
    lines = ["loop_", *(f"{category}.{item}" for item in items)]
    lines += [
        " ".join(value.ljust(width) for value, width in zip(row, widths)).rstrip()
        for row in rows
    ]
    return [*lines, "#"]


def _cif_value(value):
    """Return a value as written in a CIF file, quoted if it needs to be.

    None is written as ``?`` (unknown) and ``_NOT_APPLICABLE`` as ``.``. A
    value is quoted if it is empty, contains whitespace or quotes, starts
    with a character CIF reserves (such as ``_`` for item names, as in the
    bead name ``_A``), or would read as the null values ``.`` or ``?``.
    """
    if value is None:
        return "?"
    if value is _NOT_APPLICABLE:
        return "."
    text = str(value)
    needs_quotes = (
        text in ("", "?", ".")
        or text[0] in "_#$'\";[]"
        or re.search(r"[\s'\"]", text)
        or re.match(r"(data|loop|save|global|stop)_", text, re.IGNORECASE)
    )
    if not needs_quotes:
        return text
    if re.search(r"[\r\n]", text) or ('"' in text and "'" in text):
        raise MBuildError(f"Cannot write {text!r} as a CIF value.")
    return f"'{text}'" if '"' in text else f'"{text}"'
