"""Read PDBx/mmCIF files into mBuild Compounds."""

import logging
from itertools import groupby
from operator import attrgetter

import numpy as np

from mbuild.exceptions import MBuildError
from mbuild.formats.pdb import (
    _AtomRecord,
    _box_from_cell,
    _build_compound,
    _keep_first_alt_locs,
    _parse_element,
)
from mbuild.utils.io import import_

__all__ = ["read_mmcif"]

logger = logging.getLogger(__name__)

# Values that mark a missing item: "?" for unknown, "." for not applicable
_CIF_NULLS = frozenset("?.")

# Bond orders of value_order (_chem_comp_bond) and pdbx_value_order (_struct_conn)
_BOND_ORDERS = {"sing": 1.0, "doub": 2.0, "trip": 3.0, "quad": 4.0, "arom": 1.5}

# The _struct_conn types that are covalent bonds, as read by OpenMM. The
# others, such as hydrog (hydrogen bonds) and metalc (metal coordination), are
# not bonds in the topology.
_COVALENT_CONNECTIONS = ("covale", "disulf", "modres")


def read_mmcif(filename, compound=None, coords_only=False, infer_hierarchy=True):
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
    is read as a single bond. Bonds that are not listed, such as the peptide
    bonds between standard residues in files from the PDB, are not added.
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
    return _build_compound(
        filename,
        chains,
        bond_orders,
        _parse_cell(block),
        compound,
        coords_only,
        infer_hierarchy,
    )


def _cif_rows(block, category):
    """Return the rows of a CIF category as dicts keyed by item name.

    pycifrw gives item names in lower case. A category with a single row is
    written as key-value pairs rather than a ``loop_``, and pycifrw then
    returns strings instead of lists.
    """
    prefix = category.lower() + "."
    columns = {}
    for key in block.keys():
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
