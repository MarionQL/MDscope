"""Topology-derived molecular census of the configured populations (#406).

A population is a molecular species named in ``populations`` with a selection
of one anchor atom per molecule. Its census on one topology is the number of
bonded molecules its anchors identify and the signature of that molecule
type. Counts come from topology binding only, never from trajectory frames or
from declared values; a declared ``composition`` is an independent assertion
checked against them.

What a census refuses, rather than interpreting as absence:

- a selection MDAnalysis cannot evaluate (a failed selector);
- an atom selected as the anchor of two species (ambiguous ownership);
- a topology without bonds (molecules cannot be identified);
- two anchors in one bonded molecule (duplicate anchors);
- anchors on molecules of different types (heterogeneous species);
- a molecule of the anchored type that carries no anchor (incomplete coverage).

A selection that binds no atom yields a count of zero. Whether that zero is
an established absence or a selector that misses its molecules cannot be told
from the topology alone, so callers accept it only where the configuration
asserts it explicitly (``composition: {species: 0}``).

Every replica of one system binds the same molecule type for every
population, and the same count unless the system declares the population
``replica_specific`` (``composition: {SOL: replica_specific}``): solvent or
ions that legitimately differ between independently prepared replicas. Such
a population must be present, with one molecule type, in every replica; its
count is then the replica's own (``check_system_censuses``,
``system_census``). Nothing is inferred from residue names.

The molecular signature is the compatibility identity of a molecule type,
kept apart from the exact topology-byte identity of the file. It is a digest
of the molecule's canonical labelled graph: every atom's name, residue name
and the type, element, mass and charge attributes the topology provides, its
internal bonds and its anchor, in a canonical atom order that does not depend
on the order atoms, residues or bonds are written in (``canonical_form``).
Two molecules share a signature exactly when their labelled graphs, anchors
included, are isomorphic. The canonical order comes from an exact
individualization-refinement search with automorphism pruning, bounded per
molecule type (``CANONICAL_NODES``); a molecule whose equivalence cannot be
established within that bound is refused rather than given an
order-dependent signature. The signature
compares molecules across replicas and topologies; it does not prove that two
topologies share a force field or a simulation protocol.
"""
from __future__ import annotations

from hashlib import sha256
import json

import numpy as np

# Per-atom attributes a signature records when the topology provides them.
SIGNATURE_ATTRIBUTES = ("names", "resnames", "types", "elements", "masses", "charges")
# A composition value declaring a population whose count may differ between a system's replicas.
REPLICA_SPECIFIC = "replica_specific"
# The signature scheme a census records; a saved census of another scheme is recomputed or refused.
SCHEME = "canonical-molecular-graph/2"
# Bound of one molecule type's canonical-order search (``canonical_form``). Each refined node
# costs time in proportion to the molecule's atoms, and each searched leaf or automorphism keeps
# one atom order, so nodes × atoms bounds time and memory (2**22: at most 32 MiB per store of
# int64 orders). Molecules the bonded graph orders completely need one node: every molecule type
# of the pinned membrane topologies, a 4,722-atom protein included. Each independent symmetric
# group adds about one path per tied atom.
CANONICAL_NODES = 4096
CANONICAL_WORK = 2 ** 22
CANONICAL_DEPTH = 256
_MASK = np.uint64(2 ** 64 - 1)


def _mix(values, salt):
    """A fixed 64-bit mixing of integer colors (splitmix64), for order-free neighbour multisets."""
    with np.errstate(over="ignore"):
        z = values.astype(np.uint64) + np.uint64(0x9E3779B97F4A7C15) * np.uint64(salt + 1)
        z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        return z ^ (z >> np.uint64(31))


def _refine(colors, bonds):
    """Equitable refinement: split atoms by the multiset of their neighbours' colors until stable."""
    count = len(np.unique(colors))
    for round_ in range(len(colors)):
        signal = np.zeros(len(colors), dtype=np.uint64)
        if len(bonds):
            with np.errstate(over="ignore"):
                np.add.at(signal, bonds[:, 0], _mix(colors[bonds[:, 1]], round_))
                np.add.at(signal, bonds[:, 1], _mix(colors[bonds[:, 0]], round_))
        _, colors = np.unique(np.stack([colors.astype(np.uint64), signal], axis=1), axis=0, return_inverse=True)
        colors = colors.reshape(-1).astype(np.int64)
        refined = int(colors.max()) + 1
        if refined == count:
            return colors
        count = refined
    return colors


def _individualize(colors, members, chosen, bonds):
    """Refined colors after ``chosen`` is split from its cell ``members``; the other cells keep their order."""
    cell = int(colors[chosen])
    colors = 2 * colors
    colors[members] = 2 * cell + 1
    colors[chosen] = 2 * cell
    return _refine(np.unique(colors, return_inverse=True)[1].reshape(-1), bonds)


def _form(order, labels, bonds, anchor):
    """``(key, form)`` of the labelled graph written in ``order``; equal keys mean an automorphism."""
    position = np.empty_like(order)
    position[order] = np.arange(len(order))
    form = {"atoms": [list(labels[i]) for i in order],
            "bonds": sorted(sorted(pair) for pair in position[bonds].tolist()),
            "anchor": None if anchor is None else int(position[anchor])}
    return json.dumps(form, separators=(",", ":")), form


def _root(parent, x):
    """Union-find root of ``x``, halving the path."""
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x


def _same_orbit(generators, size, path, a, b):
    """Whether ``a`` and ``b`` share an orbit of the verified automorphisms that fix ``path``."""
    stabilizer = [gamma for gamma in generators if not path or np.array_equal(gamma[path], path)]
    if not stabilizer:
        return False
    parent = np.arange(size)
    for gamma in stabilizer:
        for x, y in enumerate(gamma.tolist()):
            rx, ry = _root(parent, x), _root(parent, y)
            if rx != ry:
                parent[max(rx, ry)] = min(rx, ry)
    return _root(parent, a) == _root(parent, b)


def _canonical_search(colors, labels, bonds, anchor):
    """The least leaf form of the individualization-refinement search tree, with automorphism pruning.

    Refinement and individualization are equivariant, so the set of leaf forms
    depends only on the labelled graph and its least element is canonical.
    Two leaves with equal forms give an automorphism, verified to map the
    first leaf's individualized atoms onto the second's; its subtree is then
    an image of one already searched, and atoms one verified automorphism
    fixing a node's individualized atoms maps onto each other give equivalent
    children. Only searched leaves, never assumed symmetries, prune. More than
    ``CANONICAL_NODES`` refined nodes, ``CANONICAL_WORK`` refined node-atoms or
    ``CANONICAL_DEPTH`` individualized atoms refuse the molecule.
    """
    found, generators, best = {}, [], [None, None]
    nodes = [0]

    def leaf(colors, path):
        """Record a discrete leaf; the depth to return to, shallower when it proves an automorphism."""
        order = np.argsort(colors, kind="stable")
        key, form = _form(order, labels, bonds, anchor)
        if key not in found:
            found[key] = (path, order)
            if best[0] is None or key < best[0]:
                best[:] = [key, form]
            return len(path)
        other_path, other_order = found[key]
        gamma = np.empty_like(order)
        gamma[other_order] = order
        common = next((i for i, (a, b) in enumerate(zip(other_path, path)) if a != b), len(path))
        generators.append(gamma)
        if common < len(path) and np.array_equal(gamma[other_path[:common + 1]], path[:common + 1]):
            return common  # This subtree is the image of one searched under gamma.
        return len(path)

    def search(colors, path):
        nodes[0] += 1
        if (nodes[0] > CANONICAL_NODES or nodes[0] * len(colors) > CANONICAL_WORK
                or len(path) > CANONICAL_DEPTH):
            raise ValueError(f"its canonical order was not established within {CANONICAL_NODES} search nodes, "
                             f"{CANONICAL_WORK} node-atoms and {CANONICAL_DEPTH} individualized atoms; a molecule "
                             "whose equivalence cannot be proven within that bound is refused")
        sizes = np.bincount(colors)
        tied = np.flatnonzero(sizes > 1)
        if not tied.size:
            return leaf(colors, path)
        members = np.flatnonzero(colors == int(tied[0]))
        depth, searched = len(path), []
        for chosen in members.tolist():
            if any(_same_orbit(generators, len(colors), path, chosen, other) for other in searched):
                continue
            target = search(_individualize(colors, members, chosen, bonds), path + [chosen])
            searched.append(chosen)
            if target < depth:
                return target
        return depth

    search(_refine(colors, bonds), [])
    return best[1]


def canonical_form(labels, bonds, anchor=None):
    """The canonical labelled graph of one molecule: ``{"atoms", "bonds", "anchor"}`` in canonical atom order.

    ``labels`` are per-atom label tuples, ``bonds`` local index pairs and
    ``anchor`` the local index of the anchor (or ``None``). Equal forms mean
    isomorphic labelled graphs: the form is the least leaf of an exact,
    bounded individualization-refinement search (``_canonical_search``), so it
    does not depend on the order atoms or bonds are given in. A molecule
    whose search exceeds its bound is refused, never given an
    order-dependent form.
    """
    keys = [json.dumps([list(label), index == anchor]) for index, label in enumerate(labels)]
    _, colors = np.unique(np.asarray(keys), return_inverse=True)
    bonds = np.asarray(bonds, dtype=np.int64).reshape(-1, 2)
    return _canonical_search(colors.reshape(-1).astype(np.int64), labels, bonds, anchor)


def resolve_anchors(universe, populations, where=""):
    """Anchor atom indices of each configured population; a selection that cannot be evaluated is refused."""
    anchors = {}
    for species, expression in (populations or {}).items():
        try:
            anchors[species] = np.unique(universe.select_atoms(expression).indices).astype(np.int64)
        except Exception as exc:  # MDAnalysis raises several types for a malformed selection
            raise ValueError(f"{where}populations.{species} ({expression!r}) cannot be evaluated on this topology: "
                             f"{exc}. A failed selection is not an absent population") from exc
    return anchors


def _attributes(atoms):
    from MDAnalysis.exceptions import NoDataError

    available = {}
    for name in SIGNATURE_ATTRIBUTES:
        try:
            values = getattr(atoms, name)
        except (AttributeError, NoDataError):
            continue
        available[name] = [repr(float(value)) for value in values] if name in ("masses", "charges") else [
            str(value) for value in values]
    return available


def _fragments(universe):
    """Fragment index of every atom and the atoms of each fragment in topology order."""
    from MDAnalysis.exceptions import NoDataError

    try:
        fragment = np.asarray(universe.atoms.fragindices, dtype=np.int64)
        bonds = np.asarray(universe.bonds.indices, dtype=np.int64).reshape(-1, 2)
    except (AttributeError, NoDataError) as exc:
        raise ValueError("Population census requires topology bonds to identify molecules") from exc
    order = np.argsort(fragment, kind="stable")
    sizes = np.bincount(fragment, minlength=int(fragment.max()) + 1 if fragment.size else 0)
    starts = np.concatenate(([0], np.cumsum(sizes)))
    rank = np.empty_like(order)
    rank[order] = np.arange(order.size) - starts[fragment[order]]
    return fragment, order, starts, sizes, rank, bonds


def population_census(universe, anchors, where=""):
    """``{"attributes": [...], "species": {name: {"count": n, "signature": hex | None}}}`` of one topology.

    ``anchors`` maps each configured species to its anchor atom indices (see
    ``resolve_anchors``). Every refusal names the population and the reason.
    """
    owner = {}
    for species, indices in sorted(anchors.items()):
        for index in map(int, indices):
            if index in owner:
                raise ValueError(f"{where}atom {index} is the anchor of populations {owner[index]} and {species}; "
                                 "an anchor identifies one species")
            owner[index] = species
    attributes = _attributes(universe.atoms)
    census = {"scheme": SCHEME, "attributes": sorted(attributes), "species": {}}
    if not owner:
        census["species"] = {species: {"count": 0, "signature": None} for species in sorted(anchors)}
        return census
    fragment, order, starts, sizes, rank, bonds = _fragments(universe)
    bond_fragment = fragment[bonds[:, 0]] if bonds.size else np.empty(0, dtype=np.int64)
    bond_order = np.argsort(bond_fragment, kind="stable")
    bond_starts = np.searchsorted(bond_fragment[bond_order], np.arange(sizes.size + 1))

    names = sorted(attributes)
    signatures = {}

    def signature(index, anchor=None):
        atoms = order[starts[index]:starts[index + 1]]
        local = rank[bonds[bond_order[bond_starts[index]:bond_starts[index + 1]]]]
        labels = [tuple(attributes[name][i] for name in names) for i in atoms]
        anchor = None if anchor is None else int(rank[anchor])
        # Identical molecules written in one atom order share their canonical form.
        raw = sha256(json.dumps([labels, sorted(map(sorted, local.tolist())), anchor]).encode()).hexdigest()
        if raw not in signatures:
            try:
                form = canonical_form(labels, local, anchor)
            except ValueError as exc:
                raise ValueError(f"{where}bonded molecule of atom {int(atoms[0])}: {exc}") from None
            signatures[raw] = sha256(json.dumps({"attributes": names, **form}, sort_keys=True).encode()).hexdigest()
        return signatures[raw]

    anchored = {}
    for index, species in sorted(owner.items()):
        molecule = int(fragment[index])
        if molecule in anchored:
            other, _ = anchored[molecule]
            raise ValueError(f"{where}populations.{species} and populations.{other} anchor one bonded molecule "
                             "twice; each molecule needs exactly one anchor" if other != species else
                             f"{where}populations.{species} selects more than one anchor in one bonded molecule; "
                             "select exactly one atom per molecule")
        anchored[molecule] = (species, index)
    types = {}
    for molecule, (species, anchor) in anchored.items():
        types.setdefault(species, {}).setdefault(signature(molecule), []).append((molecule, anchor))
    for species in sorted(anchors):
        found = types.get(species, {})
        if len(found) > 1:
            raise ValueError(f"{where}populations.{species} anchors {len(found)} different molecule types "
                             f"({', '.join(str(len(v)) for v in found.values())} molecules); a population is one "
                             "molecular species: split it or narrow its anchor selection")
        if not found:
            census["species"][species] = {"count": 0, "signature": None}
            continue
        (_, members), = found.items()
        # Anchor-position-free type signature, to find molecules of this type that carry no anchor.
        molecule, anchor = members[0]
        anchored_type = signature(molecule)
        size = sizes[molecule]
        candidates = [int(i) for i in np.flatnonzero(sizes == size) if int(i) not in anchored]
        missing = sum(signature(i) == anchored_type for i in candidates)
        if missing:
            raise ValueError(f"{where}populations.{species} anchors {len(members)} of the {len(members) + missing} "
                             "bonded molecules of its type; select exactly one anchor in every molecule of the "
                             "species")
        anchored_signatures = {signature(m, a) for m, a in members}
        if len(anchored_signatures) > 1:
            raise ValueError(f"{where}populations.{species} selects different anchor atoms in molecules of one type; "
                             "select the same atom in every molecule")
        census["species"][species] = {"count": len(members), "signature": anchored_signatures.pop()}
    return census


def census_counts(census):
    """``{species: count}`` of a census."""
    return {species: entry["count"] for species, entry in census["species"].items()}


def replica_specific(expected):
    """The populations a system's ``composition`` declares replica-specific."""
    return frozenset(species for species, count in (expected or {}).items() if count == REPLICA_SPECIFIC)


def check_census(census, expected, system, where):
    """Hold a census to the configuration's explicit expectations.

    ``expected`` is ``systems.<name>.composition`` (or empty). A declared count
    must equal the bound count; a population that binds nothing is accepted
    only where the composition declares it zero. A replica-specific
    population asserts no count but must be present.
    """
    counts = census_counts(census)
    for species, count in sorted((expected or {}).items()):
        if count == REPLICA_SPECIFIC:
            if not counts.get(species):
                raise ValueError(f"{where}: populations.{species} binds no anchor, but systems.{system}.composition "
                                 f"declares it {REPLICA_SPECIFIC}: a replica-specific population must be present in "
                                 "every replica of its system")
        elif counts.get(species) != count:
            raise ValueError(f"{where}: populations.{species} binds {counts.get(species, 0)} molecules, but "
                             f"systems.{system}.composition expects {count}")
    for species, count in sorted(counts.items()):
        if count == 0 and (expected or {}).get(species) != 0:
            raise ValueError(f"{where}: populations.{species} binds no anchor. A selection that matches nothing is "
                             "not taken as an absent population: correct the selection, or declare the absence "
                             f"with systems.{system}.composition: {{{species}: 0}}")


def system_census(census, variable=frozenset()):
    """The system-level census of one replica: ``variable`` (replica-specific) populations keep no count."""
    return {**census, "species": {species: {**entry, "count": None} if species in variable else entry
                                  for species, entry in census["species"].items()}}


def describe_census(census):
    """One line: species=count for every configured population."""
    return ", ".join(f"{species}={entry['count']}" for species, entry in census["species"].items()) or "none"
