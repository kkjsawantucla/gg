"""Remaining move families of the former ``gg.modifiers`` package, as grammar actions and modifier factories.

Actions (see :mod:`gg.transform.engine` for ``remove``/``replace``/``swap``/``displace``/``rattle``)::

    replace_fragment:  {species: NO, tag: inherit}     # pattern: {fragment: ...}; the new fragment is centred on the old one
    cluster_translate: {select: <sel>, max_displace: 5, allowed_direction: [true, true, false], tolerance: 0.2}
    cluster_rotate:    {select: <sel>, max_angle: 180, rotate_vector: null, tolerance: 0.2}
    swap: {...., accommodate: true}                    # engine action; the larger atom is moved along its free normal

``cluster_*`` keep the collision-adjusting helpers of :mod:`gg.utils_cluster` (the cluster re-seats on its support).

Factories return :class:`~gg.transform.engine.TransformModifier` objects: :func:`replace`, :func:`swap`,
:func:`rattle`, :func:`translate`, :func:`cluster_translate`, :func:`cluster_rotate`. ``select`` is a selection
(:mod:`gg.selection`); the default ``{"not": {"constrained": True}}`` is "every free atom".
"""

from itertools import combinations
from typing import Optional
import numpy as np
from ase import Atoms
from gg.selection import ensure_ids
from gg.transform.engine import (TransformationError, TransformModifier, _State, _unwrapped, register_action)
from gg.transform.fragments import Fragment
from gg.utils_cluster import fit_plane, rotate_and_adjust_dynamically, translate_and_adjust

FREE = {"not": {"constrained": True}}


# ----------------------------------------------------------------------------- actions
@register_action("replace_fragment")
def _replace_fragment(state: _State, arg, rng):
    """Replace the matched fragment instance by another fragment centred on its centroid (tags inherited)."""
    pat = state.rule.pattern
    if pat.fragment is None:
        raise TransformationError("replace_fragment needs a rule pattern with a 'fragment' entry")
    idx = [state.index(lab) for lab in pat.fragment.labels]
    atoms = state.atoms
    ids = ensure_ids(atoms)
    centre = _unwrapped(atoms, idx).mean(axis=0)
    tag = int(atoms.get_tags()[idx[0]]) if arg.get("tag", "inherit") == "inherit" else int(arg["tag"])
    new = Fragment.coerce(arg["species"])
    removed = [int(ids[i]) for i in idx]
    state.removed.update(removed)
    del atoms[idx]
    n0 = len(atoms)
    atoms.extend(Atoms(new.atoms.numbers, positions=new.atoms.positions + centre, tags=[tag] * len(new)))
    new_ids = [int(i) for i in ensure_ids(atoms)[n0:]]
    state.added.update(new_ids)
    state.changed.update(new_ids)
    for lab, aid in zip(new.labels, new_ids):
        state.labels.setdefault(lab, aid)
    state.records.append({"action": "replace_fragment", "fragment": pat.fragment.name, "replacement": new.name,
                          "removed_ids": removed, "atom_ids": new_ids, "composition": new.composition})
    state.invalidate()


def _cluster_indices(state: _State, arg) -> list:
    idx = state.targets({"select": arg["select"]})
    if not idx:
        raise TransformationError("no cluster atoms selected")
    return idx


@register_action("cluster_translate")
def _cluster_translate(state: _State, arg, rng):
    idx = _cluster_indices(state, arg)
    m = float(arg.get("max_displace", 5.0))
    flags = arg.get("allowed_direction", (True, True, False))
    vec = tuple(v if f else 0.0 for v, f in zip(rng.uniform(-m, m, 3), flags))
    work = state.atoms.copy()
    work = translate_and_adjust(work, idx, vec, tolerance=float(arg.get("tolerance", 0.2)))
    state.atoms.positions = work.positions
    state.mark(idx)
    state.invalidate()


@register_action("cluster_rotate")
def _cluster_rotate(state: _State, arg, rng):
    idx = _cluster_indices(state, arg)
    m = float(arg.get("max_angle", 180.0))
    angle = float(rng.uniform(-m, m))
    work = state.atoms.copy()
    if arg.get("rotate_vector") is not None:
        normal = np.asarray(arg["rotate_vector"], float)
    else:  # normal of the plane through the support atoms bonded to the cluster
        g, inside = state.ctx().graph, set(idx)
        touch = sorted({n for i in idx for n in g.neighbors(i)} - inside)
        if len(touch) < 3:
            raise TransformationError("cluster has fewer than three contacts with its support: give rotate_vector")
        normal = fit_plane(work, touch)
    if angle < 0:  # the helper only rotates by positive angles
        normal, angle = -normal, -angle
    work = rotate_and_adjust_dynamically(work, idx, normal, angle, tolerance=float(arg.get("tolerance", 0.2)))
    state.atoms.positions = work.positions
    state.mark(idx)
    state.invalidate()


# ----------------------------------------------------------------------------- factories
def _mod(rules, named, seed, weight, kw):
    return TransformModifier(rules, named=named, weight=weight, seed=seed, **kw)


def replace(to_del, with_replace, select=None, weight: float = 1.0, seed=None, named=None, **kw):
    """Replace every instance of ``to_del`` (name / Atoms / Fragment) by ``with_replace`` (the former ``Replace``).
    One-atom to one-atom replacement keeps the persistent atom id (an element change in place)."""
    from gg.transform.presets import _species  # pylint: disable=import-outside-toplevel
    a, b = Fragment.coerce(to_del), Fragment.coerce(with_replace)
    region = FREE if select is None else select
    if len(a) == 1 and len(b) == 1:
        el_a, el_b = a.atoms.get_chemical_symbols()[0], b.atoms.get_chemical_symbols()[0]
        rule = {"name": f"replace {el_a}->{el_b}", "pattern": {"atoms": {"X": {"element": el_a, "select": region}}},
                "actions": [{"replace": {"X": el_b}}]}
    else:
        rule = {"name": f"replace {a.name}->{b.name}", "pattern": {"fragment": {"species": _species(to_del), "region": region}},
                "actions": [{"replace_fragment": {"species": _species(with_replace)}}]}
    return _mod(rule, named, seed, weight, kw)


def swap(symbols=None, indices=None, select=None, accommodate: bool = True, weight: float = 1.0, seed=None,
         named=None, **kw):
    """Exchange two atoms of different elements (the former ``Swap``): one rule per pair of ``symbols`` (a pair is chosen
    at random per proposal), or the two atoms ``indices``. ``accommodate`` moves the larger atom along its free normal."""
    region = FREE if select is None else select
    rules = []
    if indices is not None:
        if len(indices) != 2:
            raise ValueError("swap needs exactly two indices")
        rules.append({"name": "swap indices", "pattern": {"atoms": {"A": {"index": [int(indices[0])]},
                                                                    "B": {"index": [int(indices[1])]}}},
                      "actions": [{"swap": {"atoms": ["A", "B"], "accommodate": accommodate}}]})
    else:
        syms = list(dict.fromkeys(symbols or []))
        if len(syms) < 2:
            raise ValueError("swap needs two different symbols")
        for a, b in combinations(syms, 2):
            rules.append({"name": f"swap {a}<->{b}",
                          "pattern": {"atoms": {"A": {"element": a, "select": region}, "B": {"element": b, "select": region}}},
                          "actions": [{"swap": {"atoms": ["A", "B"], "accommodate": accommodate}}]})
    return _mod(rules, named, seed, weight, kw)


def rattle(stdev: float = 0.01, select=None, weight: float = 1.0, seed=None, named=None, **kw):
    """Gaussian displacement of every selected free atom (the former ``Rattle``)."""
    rule = {"name": "rattle", "pattern": {"atoms": {}},
            "actions": [{"rattle": {"select": FREE if select is None else select, "stdev": stdev}}]}
    return _mod(rule, named, seed, weight, kw)


def translate(translate_axes=(True, True, True), max_translate=(0.2, 0.2, 0.2), element=None, pick_random: bool = False,
              select=None, weight: float = 1.0, seed=None, named=None, **kw):
    """Rigid translation of the selected atoms, or of one random atom (the former ``Translate``); displacement
    uniform in ``[-max, max]`` along the allowed axes."""
    vec = {"random": [float(m) if f else 0.0 for f, m in zip(translate_axes, max_translate)]}
    sel = FREE if select is None else select
    if element is not None:
        sel = {"and": [sel, {"element": element}]}
    if pick_random:
        rule = {"name": "translate atom", "pattern": {"atoms": {"X": sel}}, "actions": [{"displace": {"atoms": ["X"], "vector": vec}}]}
    else:
        rule = {"name": "translate", "pattern": {"atoms": {}}, "actions": [{"translate": {"select": sel, "vector": vec}}]}
    return _mod(rule, named, seed, weight, kw)


def cluster_translate(select, max_displace: float = 5.0, allowed_direction=(True, True, False), nmovie: int = 1,
                      contact_error: float = 0.2, weight: float = 1.0, seed=None, named=None, **kw):
    """Translate a cluster in the cell, re-seating it on its support (the former ``ClusterTranslate``)."""
    rule = {"name": "cluster translate", "pattern": {"atoms": {}}, "contact_error": contact_error, "samples": nmovie,
            "actions": [{"cluster_translate": {"select": select, "max_displace": max_displace,
                                               "allowed_direction": list(allowed_direction)}}]}
    return _mod(rule, named, seed, weight, kw)


def cluster_rotate(select, max_angle: float = 180.0, rotate_vector=None, nmovie: int = 1, contact_error: float = 0.2,
                   weight: float = 1.0, seed=None, named=None, **kw):
    """Rotate a cluster about its support normal (or ``rotate_vector``) (the former ``ClusterRotate``)."""
    rule = {"name": "cluster rotate", "pattern": {"atoms": {}}, "contact_error": contact_error, "samples": nmovie,
            "actions": [{"cluster_rotate": {"select": select, "max_angle": max_angle,
                                            "rotate_vector": None if rotate_vector is None else list(rotate_vector)}}]}
    return _mod(rule, named, seed, weight, kw)
