"""Molecular-fragment actions of the graph grammar.

``add_fragment``      place a new fragment on surface sites (1..N anchors, see :mod:`gg.transform.multianchor`)
``remove_fragment``   delete matched fragment instance(s); ``select: one | all``; overlap handling is explicit
``move_fragment``     relocate an existing fragment to another site assignment (same molecule, same atom ids)
``reanchor_fragment`` change which anchors bind (adsorption-mode change, anchor exchange) keeping retained anchors

The rule's ``pattern`` selects *instances* of the fragment (``pattern: {fragment: {species: HCOO}}``); the
pattern labels are the fragment's atom labels. All four actions only reposition, add or delete atoms: they
propose structures, they do not assert a mechanism or a transition state.

Specification (all keys optional unless stated)::

    add_fragment:
      species: HCOO | {atoms: ..} | {symbols: .., positions: .., anchors: [[..]], labels: [..]}   # required
      as: F                          # extra label prefix: F.O1, F.O2 ...
      denticity: 2 | [1, 2]          # which declared anchor sets may bind (default: all)
      anchors: [{atom: O1, site: {coordination: [1, 2], surface: <selection>}}, ...]   # explicit anchors
      site: {coordination: [1, 2, 3], surface: <selection>, height: 1.9, bond_scale: 1.0}   # common site spec
      placement: {geometry: rigid, orientation: up | sampled | random, n_orient: 6, cone: 60,
                  pair_tolerance: 0.5, max_residual: null, sampling: uniform | dfs,
                  budget: {max_nodes: 200000, max_seconds: null}}
      tag: -1

    remove_fragment: {select: one | all, overlap: error | exclusive, kind: adsorbate | vacancy}
    move_fragment:   {<denticity/anchors/site/placement as above>}
    reanchor_fragment: {denticity: 1, retain: [O1], <site/placement as above>}
"""

from typing import Optional
import numpy as np
from ase import Atoms
from gg.selection import ensure_ids, index_of_ids
from gg.transform.engine import (PlacementsExhausted, TransformationError, _State, register_action)
from gg.transform.fragments import Fragment, FragmentError
from gg.transform.multianchor import (FragmentPlacer, PlacementError, SearchBudget, append_fragment)

_PLACEMENT_KEYS = {"geometry", "orientation", "n_orient", "cone", "pair_tolerance", "max_residual",
                   "sampling", "budget", "allow_inward", "pair_metric", "flex"}


def _placer(state: _State, fragment: Fragment, arg: dict, ignore=(), exclude_keys=()) -> FragmentPlacer:
    place = dict(arg.get("placement", {}))
    bad = set(place) - _PLACEMENT_KEYS
    if bad:
        raise ValueError(f"Unknown placement keys {sorted(bad)}; known: {sorted(_PLACEMENT_KEYS)}")
    budget = SearchBudget(**place.pop("budget", {}))
    rule = state.rule
    if not hasattr(rule, "fragment_cache"):
        rule.fragment_cache = {}
    try:
        return FragmentPlacer(
            state.atoms, fragment, anchors=arg.get("anchors"), denticity=arg.get("denticity"),
            site=arg.get("site"), named=rule.named, ignore=ignore, contact_error=rule.contact_error,
            max_bond_ratio=rule.max_bond_ratio, max_bond=rule.max_bond, budget=budget,
            cache=rule.fragment_cache, exclude_keys=exclude_keys, **place)
    except (PlacementError, FragmentError) as exc:
        raise TransformationError(str(exc)) from exc


def _choose(state: _State, placer: FragmentPlacer, rng):
    """The placement to build: a random draw, or (``state.variant`` set by enumeration) the k-th unique one."""
    if state.variant is None:
        return placer.sample_one(rng)
    cache = getattr(state.rule, "enum_cache", None)
    if cache is None:
        cache = state.rule.enum_cache = {}
    key = (state.atoms.positions.tobytes(), tuple(sorted(state.labels.items())))
    if key not in cache:
        cache[key] = placer.enumerate(unique=True)
    if state.variant >= len(cache[key]):
        raise PlacementsExhausted("all placements enumerated")
    return cache[key][state.variant]


def _pids(atoms: Atoms, indices) -> list:
    ids = ensure_ids(atoms)
    return [int(ids[i]) for i in indices]


def _register_labels(state: _State, fragment: Fragment, ids: list, prefix: Optional[str]):
    for lab, aid in zip(fragment.labels, ids):
        if prefix:
            state.labels[f"{prefix}.{lab}"] = aid
        else:
            state.labels.setdefault(lab, aid)


# ----------------------------------------------------------------------------- add
@register_action("add_fragment")
def _add_fragment(state: _State, arg, rng):
    fragment = Fragment.coerce(arg["species"])
    placer = _placer(state, fragment, arg)
    placement = _choose(state, placer, rng)
    if placement is None:
        raise TransformationError(
            f"no valid placement for {fragment.name} (assignments {placer.stats['assignments']}, residual "
            f"rejects {placer.stats['rejected_residual']}, contact rejects {placer.stats['rejected_contact']}"
            f"{', search truncated' if placer.stats['truncated'] else ''})")
    ids_before = ensure_ids(state.atoms)
    rec = placement.record(fragment, ids_before, state.atoms.get_chemical_symbols())
    new = append_fragment(state.atoms, fragment, placement.positions, tag=int(arg.get("tag", -1)))
    new_ids = _pids(state.atoms, new)
    state.added.update(new_ids)
    state.changed.update(new_ids)
    _register_labels(state, fragment, new_ids, arg.get("as"))
    rec.update(action="add_fragment", atom_ids=new_ids, labels=list(fragment.labels),
               composition=fragment.composition, proposal=placer._sampling(placement.denticity),
               search={k: placer.stats[k] for k in ("nodes", "pruned_pair", "assignments", "truncated")})
    state.records.append(rec)
    state.invalidate()


# ----------------------------------------------------------------------------- instances
def _instance(state: _State, label_map: Optional[dict] = None):
    """``(Fragment of the matched instance, atom indices in fragment-label order)``."""
    pat = state.rule.pattern
    if pat.fragment is None:
        raise TransformationError("fragment actions need a rule pattern with a 'fragment' entry")
    frag = pat.fragment
    idx = [state.index(lab) for lab in frag.labels]
    inst = Fragment.from_instance(state.atoms, idx, labels=frag.labels,
                                  anchors=[tuple(frag.labels[i] for i in a) for a in frag.anchor_sets],
                                  name=frag.name, max_bond_ratio=frag.max_bond_ratio, max_bond=frag.max_bond)
    inst._orientation = frag._orientation
    return inst, idx


def _bound_anchors(state: _State, inst: Fragment, idx: list) -> dict:
    """``{fragment atom index: [host atom indices]}`` for anchor atoms bonded to atoms outside the fragment."""
    g = state.ctx().graph
    inside = set(idx)
    out = {}
    for a in {a for s in inst.anchor_sets for a in s}:
        hosts = sorted(n for n in g.neighbors(idx[a]) if n not in inside)
        if hosts:
            out[a] = hosts
    return out


def _current_key(state: _State, placer: FragmentPlacer, inst: Fragment, idx: list, atoms: Atoms):
    """Assignment keys of the current binding, one per variant that is fully bound (to exclude them)."""
    keys = []
    for vi, variant in enumerate(placer.variants):
        a_idx = [r.atom for r in variant]
        bound = _bound_anchors(state, inst, idx)
        if set(a_idx) != set(bound):  # only the complete current binding is 'the same state'
            continue
        pos = np.array([atoms.positions[idx[a]] for a in a_idx])
        key = placer.key_of_positions(variant, pos, [bound[a] for a in a_idx])
        if key is not None:
            keys.append(key)
    return keys


def _relocate(state: _State, arg: dict, rng, mode: str):
    inst, idx = _instance(state)
    atoms = state.atoms
    arg = dict(arg)
    retain = [inst.index(r) for r in arg.pop("retain", [])]
    if mode == "move" and "denticity" not in arg and arg.get("anchors") is None:
        bound = _bound_anchors(state, inst, idx)
        if bound:  # keep the current denticity unless told otherwise
            arg["denticity"] = len(bound)
    placer = _placer(state, inst, arg, ignore=idx)
    fixed = {a: atoms.positions[idx[a]] for a in retain}
    bound_now = _bound_anchors(state, inst, idx)
    placer.fixed_atoms = {a: (p, bound_now.get(a)) for a, p in fixed.items()}
    placer.exclude_keys = set(_current_key(state, placer, inst, idx, atoms))
    old_ids = ensure_ids(atoms)
    old = {"anchors": [{"atom": inst.labels[a], "host_ids": [int(old_ids[h]) for h in hosts]}
                       for a, hosts in sorted(_bound_anchors(state, inst, idx).items())]}
    placement = _choose(state, placer, rng)
    if placement is None:
        raise TransformationError(
            f"no alternative placement for {inst.name} (assignments {placer.stats['assignments']}, "
            f"truncated={placer.stats['truncated']})")
    rec = placement.record(inst, old_ids, atoms.get_chemical_symbols())
    pos = atoms.positions
    pos[idx] = placement.positions
    atoms.positions = pos
    state.mark(idx)
    rec.update(action="move_fragment" if mode == "move" else "reanchor_fragment", atom_ids=_pids(atoms, idx),
               labels=list(inst.labels), previous=old, retained=[inst.labels[a] for a in retain],
               proposal=placer._sampling(placement.denticity),
               search={k: placer.stats[k] for k in ("nodes", "pruned_pair", "assignments", "truncated")})
    state.records.append(rec)
    state.invalidate()


@register_action("move_fragment")
def _move_fragment(state: _State, arg, rng):
    """Relocate the matched fragment to a different site assignment (rigid; atom ids preserved)."""
    _relocate(state, arg or {}, rng, "move")


@register_action("reanchor_fragment")
def _reanchor_fragment(state: _State, arg, rng):
    """Change the binding of the matched fragment (denticity change / anchor exchange); ``retain``
    keeps those anchor atoms on their current site."""
    _relocate(state, arg or {}, rng, "reanchor")


# ----------------------------------------------------------------------------- remove
def select_disjoint(matches: list, overlap: str = "error"):
    """Choose a set of mutually disjoint matches.

    ``overlap='error'``: raise if any two matches share an atom (nothing is combined silently).
    ``overlap='exclusive'``: keep matches greedily in the given order, skipping any that overlaps one already
    kept. Returns ``(selected, skipped)``.
    """
    chosen, skipped, used = [], [], set()
    for m in matches:
        atoms = set(m.values())
        if atoms & used:
            if overlap == "error":
                raise TransformationError("overlapping fragment matches; refusing to combine them "
                                          "(use overlap: exclusive to keep a disjoint subset)")
            skipped.append(m)
            continue
        chosen.append(m)
        used |= atoms
    return chosen, skipped


@register_action("remove_fragment")
def _remove_fragment(state: _State, arg, rng):
    arg = arg or {}
    select = arg.get("select", "one")
    kind = arg.get("kind", "adsorbate")
    overlap = arg.get("overlap", "error")
    if select not in ("one", "all") or kind not in ("adsorbate", "vacancy"):
        raise ValueError("remove_fragment: select must be one|all, kind adsorbate|vacancy")
    pat = state.rule.pattern
    if pat.fragment is None:
        raise TransformationError("remove_fragment needs a rule pattern with a 'fragment' entry")
    ids0 = ensure_ids(state.atoms)
    if select == "one":
        groups = [[state.index(lab) for lab in pat.fragment.labels]]
    else:
        matches = list(pat.iter_matches(state.ctx(), max_steps=state.rule.max_search))
        if not matches:
            raise TransformationError("no fragment instance to remove")
        sel, skipped = select_disjoint(matches, overlap)
        groups = [[m[lab] for lab in pat.fragment.labels] for m in sel]
        state.skipped_overlaps = len(skipped)
    if kind == "adsorbate" and "substrate" in state.rule.named:
        sub = set(int(i) for i in state.ctx().indices("substrate"))
        for grp in groups:
            if sub & set(grp):
                raise TransformationError("fragment contains substrate atoms; use kind: vacancy to create a "
                                          "substrate vacancy deliberately")
    flat = sorted({i for grp in groups for i in grp})
    removed_ids = [int(ids0[i]) for i in flat]
    for grp in groups:
        state.records.append({"action": "remove_fragment", "fragment": pat.fragment.name, "kind": kind,
                              "atom_ids": [int(ids0[i]) for i in grp], "select": select,
                              "composition": pat.fragment.composition})
    state.removed.update(removed_ids)
    del state.atoms[flat]
    state.invalidate()


def remove_all_fragments(atoms: Atoms, fragment, external: Optional[dict] = None, protected=None,
                         max_bond_ratio: float = 1.2, max_bond: float = 0.0, overlap: str = "exclusive"):
    """Delete every instance of ``fragment`` from ``atoms`` in place (GCBH gas-species cleanup).

    Instances are induced-subgraph matches whose external neighbours satisfy ``external``
    (``allow``/``forbid``/``max``); atoms in ``protected`` (indices; default: constrained atoms) are never
    removed. Matches that share atoms are never merged: with ``overlap='exclusive'`` a disjoint subset is
    removed and the rest reported; ``'error'`` raises.

    Returns ``{"removed_ids": [...], "instances": n, "skipped_overlap": n}``.
    """
    from gg.selection import Context  # pylint: disable=import-outside-toplevel
    from gg.transform.patterns import Pattern  # pylint: disable=import-outside-toplevel
    frag = Fragment.coerce(fragment)
    ctx = Context(atoms, max_bond_ratio=max_bond_ratio, max_bond=max_bond)
    pat = Pattern(frag.to_pattern(external))
    if protected is None:
        protected = set(int(i) for i in ctx.indices({"constrained": True}))
    protected = set(protected)
    matches = [m for m in pat.iter_matches(ctx) if not (set(m.values()) & protected)]
    chosen, skipped = select_disjoint(matches, overlap)
    ids = ensure_ids(atoms)
    flat = sorted({i for m in chosen for i in m.values()})
    removed = [int(ids[i]) for i in flat]
    if flat:
        del atoms[flat]
    return {"removed_ids": removed, "instances": len(chosen), "skipped_overlap": len(skipped)}


__all__ = ["select_disjoint", "remove_all_fragments", "index_of_ids"]


def adsorb(species, denticity=None, coordination=(1, 2, 3), surface=None, weight: float = 1.0, seed=None,
           named=None, **kw):
    """:class:`~gg.transform.engine.TransformModifier` that adds ``species`` (the replacement of the legacy
    ``Add`` / ``AddBi``); ``surface`` is a selection (e.g. ``{"element": "Cu", "depth": 1}``)."""
    from gg.config import PRESETS  # pylint: disable=import-outside-toplevel
    from gg.transform.engine import TransformModifier  # pylint: disable=import-outside-toplevel
    rule = PRESETS["add_fragment"](species, denticity, coordination, surface, **{
        k: kw.pop(k) for k in ("anchors", "tag", "placement", "height", "extra") if k in kw})
    return TransformModifier(rule, named=named, weight=weight, seed=seed, **kw)


def desorb(species, external=None, region=None, select="one", overlap="error", weight: float = 1.0, seed=None,
           named=None, **kw):
    """:class:`~gg.transform.engine.TransformModifier` that removes an instance of ``species`` (the
    replacement of the legacy ``Remove``)."""
    from gg.config import PRESETS  # pylint: disable=import-outside-toplevel
    from gg.transform.engine import TransformModifier  # pylint: disable=import-outside-toplevel
    rule = PRESETS["remove_fragment"](species, external, region, select, overlap)
    return TransformModifier(rule, named=named, weight=weight, seed=seed, **kw)
