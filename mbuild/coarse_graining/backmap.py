"""Backmap coarse-grained systems to atomistic Compounds using CGsmiles.

The CG system can be an ``mbuild.path.Path`` or an ``mbuild.Compound``
whose leaf particles are the beads. It is handed to CGsmiles as the
lowest-resolution graph and resolved to molecular detail:

This process utilizes the CGSmiles python package.
If you use this feature please cite:

CGsmiles: A Versatile Line Notation for Molecular Representations
across Multiple Resolutions. Fabian Grünewald, Leif Seute, Riccardo
Alessandri, Melanie König, and Peter C. Kroon. Journal of Chemical
Information and Modeling 2025 65 (7), 3405-3419.
DOI: 10.1021/acs.jcim.5c00064
"""

from itertools import combinations

import networkx as nx
import numpy as np

from mbuild.compound import Compound
from mbuild.utils.periodic import minimum_image

from .convert import _sorted_components, to_cgsmiles_graph
from .fragments import compound_to_fragment_graph
from .placement import generate_positions

__all__ = ["backmap", "resolve"]


def resolve(
    system,
    fragments=None,
    fragname_map=None,
    legacy=True,
    check_bonding=True,
    templates=None,
    all_atom=None,
):
    """Resolve a coarse-grained system to a molecular graph using CGsmiles.

    The system's bond graph is handed to CGsmiles as the lowest
    resolution graph and resolved through each fragment string down to
    the highest resolution (by default, all-atom).

    Parameters
    ----------
    system : mbuild.path.Path or mbuild.Compound, required
        The coarse-grained system to resolve. For a ``Compound``, each
        leaf particle is treated as one CG bead (see
        ``to_cgsmiles_graph``).
    fragments : str or list of str, optional
        CGsmiles fragment string(s) defining each resolution, e.g.
        ``"{#A=[>]CC[<],#B=[>]CC(C)[<]}"``. Fragment names must match
        the bead names (after applying ``fragname_map``), and the
        bonding descriptors (``[<]``, ``[>]``, ``[$]``) must provide
        enough connection points for the maximum degree of the beads.
        Multiple strings resolve through intermediate resolutions in
        order, with the last string interpreted as all-atom SMILES.
        May be omitted when ``templates`` defines every fragment.

        Descriptor labelling decides where bonds land, not just how
        many there are. CGsmiles satisfies each CG bond with the first
        compatible descriptor pair in atom order, so a fragment whose
        descriptors are all self-matching and identically labelled
        attaches every inter-fragment bond to its first matching atom.
        On a branching bead, ``"{#A=[$]C([$])C[$]}"`` therefore yields
        a comb rather than a branched chain, and ``check_bonding`` cannot
        detect it because every CG bond was in fact realized. Give
        each bond type its own directed pair instead::

            {#A=[>bb]C([<br])C[<bb],#B=[>br]CC[<br]}
    fragname_map : dict[str, str], optional
        Mapping of bead names to CGsmiles fragment names.
        See ``to_cgsmiles_graph``.
    templates : dict[str, mbuild.Compound], optional
        Template mBuild Compounds keyed by fragment name. A template
        does two things for the beads that use it:

        1. Defines the fragment's structure, when its name is not in
           the ``fragments`` string. The compound's particles and bonds
           become the fragment's atoms and bonds, and particle tags
           mark the connection atoms: ``mb.load("C{$}C{$}",
           smiles=True)`` is equivalent to the fragment SMILES
           ``[$]CC[$]``, or set ``particle.particle_tag = "$"`` on a
           hand-built compound.
        2. Supplies the bead's local geometry. The template's
           coordinates (including hydrogen positions) are used in
           place of an RDKit embedding.
    legacy : bool, default True
        Bonding descriptor matching convention passed through to
        ``cgsmiles.MoleculeResolver`` (legacy=BigSmiles convention).
    check_bonding : bool, default True
        If ``True``, verify that every bond in the CG bond graph was
        realized as an atomistic bond between the corresponding
        fragments. CGsmiles silently skips CG bonds when a fragment runs
        out of bonding descriptors, which would otherwise produce a
        disconnected molecule with hydrogen-capped stumps.
    all_atom : bool, optional
        Whether the final resolution is atomistic. Leave as ``None`` to
        infer it: the endpoint is treated as coarse-grained only when
        every fragment definition is coarse-grained (fragment strings
        using ``[#name]`` sub-bead syntax and templates whose particles
        are beads without a chemical element). Pass ``False`` to resolve
        one coarse-grained level to a finer coarse-grained level, or
        ``True`` to force atomistic resolution.

    Returns
    -------
    meta_graph : networkx.Graph
        The second to last resolution graph with each node annotated
        with its fragment ``graph``.
    molecule : networkx.Graph
        The fully resolved (atomistic) molecule graph. Nodes carry
        pysmiles-style attributes (``element``, ``charge``, ...) and
        edges carry bond ``order``.
    node_to_beads : dict[int, list[int]]
        Maps each atom (node in ``molecule``) to the sorted list of
        CG bead indices it descends from. Atoms claimed by multiple
        beads (via the squash operator) map to multiple indices.
    """
    if all_atom is None:
        all_atom = _infer_all_atom(fragments, templates)
    cg_graph = to_cgsmiles_graph(system, fragname_map=fragname_map)
    return _resolve_graph(
        cg_graph,
        fragments,
        legacy=legacy,
        check_bonding=check_bonding,
        templates=templates,
        all_atom=all_atom,
    )


def _resolve_graph(
    cg_graph, fragments, legacy, check_bonding, templates, all_atom=True
):
    """Resolve a prebuilt CG meta graph. See ``resolve``."""
    import re

    from cgsmiles.resolve import MoleculeResolver

    if fragments is None and not templates:
        raise ValueError(
            "Provide a CGsmiles fragment string, fragment-defining templates, or both."
        )
    if isinstance(fragments, str):
        fragments = [fragments]

    if fragments:
        elements = re.findall(r"\{[^\}]+\}", ".".join(fragments))
        # A block without '=' is a meta-graph (e.g. "{[#SMA]|100}"), not a
        # fragment definition. The system (Path or Compound) already is the
        # meta graph, so pass only the resolution blocks that follow it.
        meta_blocks = [block for block in elements if "=" not in block]
        if meta_blocks:
            raise ValueError(
                f"Fragment string block {meta_blocks[0]!r} defines no fragments "
                "(it has no '='); it looks like a meta-graph block. The system "
                "you passed already provides the coarse-grained meta graph, so "
                "give only the resolution blocks, e.g. "
                '"{#SMA=[>][#PS][#MAH][<]}.{#PS=...,#MAH=...}".'
            )
        fragment_dicts = MoleculeResolver.read_fragment_strings(
            elements, last_all_atom=all_atom
        )
    else:
        fragment_dicts = [{}]

    if templates:
        _validate_template_names(cg_graph, fragments, fragment_dicts, templates)

    # compounds define any fragments the strings left undefined at the
    # final resolution
    if templates:
        final_dict = fragment_dicts[-1]
        for fragname, compound in templates.items():
            if fragname not in final_dict:
                final_dict[fragname] = compound_to_fragment_graph(
                    compound, fragname, all_atom=all_atom
                )

    resolver = MoleculeResolver(
        molecule_graph=cg_graph,
        fragment_dicts=fragment_dicts,
        last_all_atom=all_atom,
        legacy=legacy,
    )

    # Track which original CG bead(s) each node descends from across
    # resolutions; each resolution's `fragid` refers to nodes of the
    # previous resolution graph.
    node_to_beads = None
    for meta_graph, molecule in resolver.resolve_iter():
        new_map = {}
        for node, data in molecule.nodes(data=True):
            fragids = data.get("fragid", [])
            if node_to_beads is None:
                beads = set(fragids)
            else:
                beads = set()
                for fragid in fragids:
                    beads.update(node_to_beads[fragid])
            new_map[node] = sorted(beads)
        node_to_beads = new_map

    if check_bonding:
        _validate_connectivity(cg_graph, molecule, node_to_beads)

    return meta_graph, molecule, node_to_beads


def backmap(
    system,
    fragments=None,
    fragname_map=None,
    templates=None,
    seed=42,
    check_bonding=True,
    all_atom=None,
    box=None,
):
    """Backmap a coarse-grained system to an atomistic mbuild Compound.

    Resolves the system's bond graph to a higher resolution structure via
    CGsmiles (see ``resolve``) and builds a Compound whose hierarchy
    mirrors the CG structure: one child Compound per CG bead, named
    after the bead, containing the atoms that bead resolved to. Atoms
    are positioned based on the CG bead coordinates so the compound
    retains the CG conformation.

    Parameters
    ----------
    system : mbuild.path.Path or mbuild.Compound, required
        The coarse-grained system to backmap. For a ``Compound``, each
        leaf particle is treated as one CG bead: particle names become
        fragment names, particle positions become bead positions, and
        the compound's bonds become the CG bond graph (see
        ``to_cgsmiles_graph``).
    fragments : str or list of str, optional
        CGsmiles fragment string(s) defining each resolution, e.g.
        ``"{#A=[>]CC[<],#B=[>]CC(C)[<]}"``. Fragment names must match
        the bead names in the Compound or Path, and the
        bonding descriptors (``[<]``, ``[>]``, ``[$]``) must provide
        enough connection points for the maximum degree of the CG beads.
        Multiple strings resolve through intermediate resolutions in
        order, with the last string interpreted as the highest resolution.
        May be omitted when ``templates`` defines every fragment.

        Descriptor labelling decides where bonds land, not just how
        many there are. CGsmiles satisfies each CG bond with the first
        compatible descriptor pair in atom order, so a fragment whose
        descriptors are all self-matching and identically labelled
        attaches every inter-fragment bond to its first matching atom.
        On a branching bead, ``"{#A=[$]C([$])C[$]}"`` therefore yields
        a comb rather than a branched chain, and ``check_bonding`` cannot
        detect it because every CG bond was in fact realized. Give
        each bond type its own directed pair instead::

            {#A=[>bb]C([<br])C[<bb],#B=[>br]CC[<br]}
    fragname_map : dict[str, str], optional
        Mapping of bead names to CGsmiles fragment names.
        See ``to_cgsmiles_graph``.
    templates : dict[str, mbuild.Compound], optional
        Template mBuild Compounds keyed by fragment name. A template
        does two things for the beads that use it:

        1. Defines the fragment's structure, when its name is not in
           the ``fragments`` string. The compound's particles and bonds
           become the fragment's atoms and bonds, and particle tags
           mark the connection atoms: ``mb.load("C{$}C{$}",
           smiles=True)`` is equivalent to the fragment SMILES
           ``[$]CC[$]``, or set ``particle.particle_tag = "$"`` on a
           hand-built compound.
        2. Supplies the bead's local geometry. The template's
           coordinates (including hydrogen positions) are used in
           place of an RDKit embedding.

        Fragments with no template are embedded with RDKit: each unique
        fragment is embedded once and reused, so cost scales with the
        number of unique fragments rather than molecule size. An
        embedding that fails raises; provide a template for that
        fragment instead. Templated and embedded fragments are both
        rotated so their junction atoms point toward the neighboring
        beads. Keys must name a bead or a fragment of the ``fragments``
        string.
    seed : int, default 42
        Random seed used for RDKit embedding.
    check_bonding : bool, default True
        Verify that every CG bond was realized as an atomistic bond.
        See ``resolve``.
    all_atom : bool, optional
        Whether the final resolution is atomistic. Leave as ``None`` to
        infer it (see ``resolve``). Pass ``False`` to backmap one
        coarse-grained level to a finer coarse-grained level: each leaf
        of the returned Compound is then a finer bead rather than an
        atom. Every fragment then needs a template to supply its local
        geometry, since there is no atomistic detail to embed.
    box : mbuild.Box or array-like of shape (3,), optional
        Periodic box of the CG system (orthorhombic). Defaults to
        ``system.box`` for a ``Compound``; a ``Path`` has no box, so
        pass one. Fragments stay centered on their (wrapped) beads and
        are oriented toward bonded beads using the minimum image, so
        bonds may cross the periodic boundary.

    Returns
    -------
    mbuild.Compound
        The atomistic compound. Bonds between atoms follow the resolved
        molecular graph, including the bonds between fragments dictated
        by the CG bond graph. If the system holds several disconnected
        molecules (e.g. a box of chains), the hierarchy gains an
        intermediate level: root -> one ``Molecule`` compound per
        connected component -> bead compounds; a single-molecule system
        keeps its bead compounds directly under the root.

    Notes
    -----
    Initial configurations produced by this method may have distorted bonds
    at the fragment-fragment connections; an energy minimization is
    required before using them in a simulation.

    See mbuild.simulation for minimization methods.

    Examples
    --------
    1. CGsmiles string only: The string defines everything and RDKit
       generates the geometry::

           path = straight_line(spacing=0.35, N=8, bead_name="PEO")
           compound = path.backmap("{#PEO=[>]COC[<]}")

    2. mBuild compound template only: The compound defines the atoms,
       bonds, and geometry, with descriptor tags marking the connection
       atoms::

           path = straight_line(spacing=0.35, N=8, bead_name="PEO")
           monomer = mb.load("C{>}OC{<}", smiles=True)
           compound = path.backmap(templates={"PEO": monomer})

    3. Both: the string owns the bonding rules and the template donates
       only its coordinates (in place of an RDKit embedding); note the
       template needs no tags here. Useful for pairing a relaxed mBuild
       compound for internal geometry with CGsmiles syntax for bonding::

           path = straight_line(spacing=0.35, N=8, bead_name="PEO")
           donor = mb.load("COC", smiles=True)  # e.g. a pre-relaxed conformer
           compound = path.backmap("{#PEO=[>]COC[<]}", templates={"PEO": donor})
    """
    if all_atom is None:
        all_atom = _infer_all_atom(fragments, templates)
    cg_graph = to_cgsmiles_graph(system, fragname_map=fragname_map)
    _, molecule, node_to_beads = _resolve_graph(
        cg_graph,
        fragments,
        legacy=True,
        check_bonding=check_bonding,
        templates=templates,
        all_atom=all_atom,
    )

    bead_positions = nx.get_node_attributes(cg_graph, "position")
    if box is None and isinstance(system, Compound):
        box = system.box
    box_lengths = None
    if box is not None:
        if hasattr(box, "angles") and not np.allclose(box.angles, 90.0):
            raise ValueError("backmap only supports orthorhombic boxes.")
        box_lengths = np.asarray(getattr(box, "lengths", box), dtype=float)

    # Anchor of each atom: mean position of the bead it descends from
    anchors = {}
    for node in molecule.nodes:
        beads = node_to_beads[node]
        if not beads:
            raise ValueError(
                f"Atom {node} does not trace back to any CG bead; "
                "cannot assign a position."
            )
        first = np.asarray(bead_positions[beads[0]], dtype=float)
        offsets = [minimum_image(bead_positions[b] - first, box_lengths) for b in beads]
        anchors[node] = first + np.mean(offsets, axis=0)

    positions = generate_positions(
        molecule=molecule,
        node_to_beads=node_to_beads,
        anchors=anchors,
        bead_fragnames=nx.get_node_attributes(cg_graph, "fragname"),
        templates=templates,
        seed=seed,
        all_atom=all_atom,
        box_lengths=box_lengths,
    )

    return _molecule_to_compound(cg_graph, molecule, node_to_beads, positions)


def _molecule_to_compound(cg_graph, molecule, node_to_beads, positions):
    """Build an mbuild Compound from a resolved molecule graph.

    The hierarchy is one child Compound per CG bead (named after the
    bead) containing that bead's atoms. Atoms descending from several
    beads are placed in the compound of the lowest bead index. If the
    CG bond graph holds multiple disconnected molecules, an
    intermediate ``Molecule`` compound groups each molecule's beads.
    """
    from ele import element_from_symbol
    from ele.exceptions import ElementError

    root = Compound(name="Backmapped")
    bead_compounds = {}
    for node in sorted(cg_graph.nodes):
        bead_compounds[node] = Compound(name=cg_graph.nodes[node]["beadname"])

    # Collect children per parent and add each list in one call; adding one
    # at a time recomposes the parent's bond graph on every call.
    particles = {}
    bead_particles = {node: [] for node in bead_compounds}
    for node, data in molecule.nodes(data=True):
        symbol = data.get("element")
        try:
            element = element_from_symbol(symbol)
        except (ElementError, TypeError):
            element = None
        # atomistic nodes are named for their element
        # nodes have no element and are named for their sub-bead
        name = symbol if symbol is not None else data.get("atomname")
        particle = Compound(
            name=name,
            pos=positions[node],
            element=element,
            formal_charge=data.get("charge", 0) or None,
        )
        particles[node] = particle
        bead_particles[node_to_beads[node][0]].append(particle)

    for bead_index, children in bead_particles.items():
        if children:
            bead_compounds[bead_index].add(children)

    components = _sorted_components(cg_graph)
    if len(components) == 1:
        root.add(
            [
                bead_compounds[bead_index]
                for bead_index in sorted(bead_compounds)
                if bead_particles[bead_index]
            ]
        )
    else:
        molecules = []
        for component in components:
            molecule_compound = Compound(name="Molecule")
            molecule_compound.add(
                [
                    bead_compounds[bead_index]
                    for bead_index in component
                    if bead_particles[bead_index]
                ]
            )
            molecules.append(molecule_compound)
        root.add(molecules, label=["Molecule[$]"] * len(molecules))

    for u, v, data in molecule.edges(data=True):
        root.add_bond((particles[u], particles[v]), bond_order=float(data["order"]))
    return root


def _validate_connectivity(cg_graph, molecule, node_to_beads):
    """Check that every CG bond was realized as an atomistic bond."""
    realized = set()
    for u, v in molecule.edges:
        for bead_u in node_to_beads[u]:
            for bead_v in node_to_beads[v]:
                if bead_u != bead_v:
                    realized.add((min(bead_u, bead_v), max(bead_u, bead_v)))
    # atoms shared by several beads (squash operator) also realize bonds
    for beads in node_to_beads.values():
        for bead_u, bead_v in combinations(beads, 2):
            realized.add((min(bead_u, bead_v), max(bead_u, bead_v)))

    expected = {(min(u, v), max(u, v)) for u, v in cg_graph.edges}
    missing = sorted(expected - realized)
    if missing:
        names = nx.get_node_attributes(cg_graph, "beadname")
        details = ", ".join(
            f"({u} '{names[u]}' - {v} '{names[v]}')" for u, v in missing[:10]
        )
        if len(missing) > 10:
            details += ", ..."
        raise ValueError(
            f"{len(missing)} CG bond(s) were not realized as "
            f"atomistic bonds: {details}. This usually means a fragment ran "
            "out of bonding descriptors; each fragment needs at least as many "
            "descriptors as the highest degree of the beads that use it, and "
            "a compatible label for each bond it must form ('<x' bonds '>x', "
            "'$x' bonds '$x'). Note that this check only verifies that each "
            "CG bond was realized, not which atom it attached to; see the "
            "`fragments` docs on descriptor labelling. "
            "Pass check_bonding=False to skip this check."
        )


def _validate_template_names(cg_graph, fragments, fragment_dicts, templates):
    """Check that every ``templates`` key names a fragment of this system.

    Valid keys are the fragment names of the system's beads and any
    fragment named in the fragment string, whether defined there
    (``#PEO=``) or referenced as a sub-bead (``[#PEO]``). Raises
    ``ValueError`` for any other key.
    """
    import re

    known = set(nx.get_node_attributes(cg_graph, "fragname").values())
    # defined names come from the parsed fragments; '#' is also the SMILES
    # triple bond, so the string itself cannot be scanned for them
    for fragment_dict in fragment_dicts:
        known.update(fragment_dict)
    if fragments:
        known.update(re.findall(r"\[#([^\]]+)\]", ".".join(fragments)))

    unknown = sorted(name for name in templates if name not in known)
    if unknown:
        raise ValueError(
            f"templates contains {len(unknown)} name(s) that no bead or "
            f"fragment uses: {unknown}. Templates are keyed by fragment "
            "name, which is the bead name unless `fragname_map` remaps it. "
            f"This system uses {sorted(known)}."
        )


def _looks_atomistic(compound):
    """Whether every particle of a template compound reads as an atom.

    A particle counts as atomistic if it carries a chemical element or
    its name is a recognized element symbol.
    """
    from ele import element_from_symbol
    from ele.exceptions import ElementError

    for particle in compound.particles():
        if particle.element is not None:
            continue
        try:
            element_from_symbol(particle.name)
        except (ElementError, TypeError):
            return False
    return True


def _infer_all_atom(fragments, templates):
    """Guess whether the final resolution is atomistic.

    A fragment string decides on its own: its last block is
    coarse-grained when it enumerates sub-beads as ``[#name]``, which is
    not valid SMILES and so cannot appear in an atomistic fragment.
    Templates are consulted only when no fragment string is given, and
    the endpoint is then coarse-grained only if every template is (see
    ``_looks_atomistic``). With neither, returns ``True``.

    A template of coarse-grained beads all named for elements (e.g.
    ``B``, ``C``) is indistinguishable from an atomistic fragment; pass
    ``all_atom`` explicitly for those.
    """
    import re

    if fragments:
        strings = [fragments] if isinstance(fragments, str) else list(fragments)
        # the final resolution is the last {...} block, whether the caller
        # passed one dotted string or a list of per-resolution strings
        blocks = re.findall(r"\{[^\}]+\}", ".".join(strings))
        if blocks:
            return "[#" not in blocks[-1]
    if templates:
        return any(_looks_atomistic(compound) for compound in templates.values())
    return True
