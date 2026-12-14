"""Named rule templates (YAML ``preset:``). Each preset only *generates a rule specification* for
the common engine; nothing here has its own candidate-generation logic. Inspect what a preset
produces with ``PRESETS[name](**params)``.

Common parameters:

* ``select``: selection that the targeted atom(s) must also satisfy (region, layer, coordination ...);
* ``extra``: a dict merged into the generated rule (``composition``, ``protect``, ``expect``,
  ``contact_error``, ``repeat``, ``max_attempts`` ...).

Grand-canonical presets change the composition (check it against your reservoirs);
composition-conserving presets set ``composition: {conserve: true}``.
"""

from typing import Optional
from gg.config import register_preset


def _atom(element=None, select=None):
    spec = {}
    if element is not None:
        spec["element"] = element
    if select is not None:
        spec = {"and": [spec, select]} if spec else select
    return spec or "all"


def _rule(name, pattern, actions, extra=None, **kw):
    rule = {"name": name, "pattern": pattern, "actions": actions, **kw}
    rule.update(extra or {})
    return rule


def _site(site_type, **opts):
    return {"type": site_type, **{k: v for k, v in opts.items() if v is not None}}


# ----------------------------------------------------------------------------- defects (PR 3)
@register_preset("vacancy")
def vacancy(element, select=None, extra=None):
    """Remove one ``element`` atom (vacancy creation, interstitial removal): grand canonical."""
    return _rule(f"{element} vacancy", {"atoms": {"X": _atom(element, select)}},
                 [{"remove": ["X"]}], extra)


@register_preset("fill_vacancy")
def fill_vacancy(element, host=None, within=None, like=None, exposed=None, extra=None):
    """Add ``element`` at an empty lattice site (``type: vacancy`` site): grand canonical."""
    return _rule(f"fill {element} vacancy", {"atoms": {}},
                 [{"add": {"element": element, "label": "X",
                           "to": _site("vacancy", host=host, within=within, like=like, exposed=exposed)}}],
                 extra)


@register_preset("interstitial")
def interstitial(element, kind="any", host=None, within=None, exposed=False, coordination=None, extra=None):
    """Insert ``element`` into an interstitial void (``exposed: false`` = below the surface)."""
    return _rule(f"{element} interstitial", {"atoms": {}},
                 [{"add": {"element": element, "label": "X",
                           "to": _site("void", kind=kind, host=host, within=within, exposed=exposed,
                                       coordination=coordination)}}],
                 extra)


@register_preset("substitution")
def substitution(element, new_element, select=None, extra=None):
    """Replace one ``element`` atom by ``new_element`` (substitutional defect / dopant): grand canonical."""
    return _rule(f"{element} -> {new_element}", {"atoms": {"X": _atom(element, select)}},
                 [{"replace": {"X": new_element}}], extra)


@register_preset("antisite")
def antisite(element_a, element_b, select=None, bonded=True, max_distance=None, extra=None):
    """Exchange an ``element_a`` and an ``element_b`` atom (antisite pair / alloy swap)."""
    pattern = {"atoms": {"A": _atom(element_a, select), "B": _atom(element_b, select)}}
    if bonded:
        pattern["bonds"] = [["A", "B"]]
    if max_distance is not None:
        pattern["distances"] = [["A", "B", None, max_distance]]
    return _rule(f"{element_a}<->{element_b}", pattern, [{"swap": ["A", "B"]}], extra,
                 composition={"conserve": True})


@register_preset("vacancy_migration")
def vacancy_migration(element, select=None, max_distance=3.6, host=None, extra=None):
    """Move an ``element`` atom into a nearby empty lattice site of the same kind (the vacancy hops)."""
    to = _site("vacancy", host=host, like=element, near={"atom": "X", "max": max_distance},
               far={"atom": "X", "max": 1.0})
    return _rule(f"{element} vacancy migration", {"atoms": {"X": _atom(element, select)}},
                 [{"move": {"atom": "X", "to": to}}], extra, composition={"conserve": True})


@register_preset("interstitial_migration")
def interstitial_migration(element, select=None, kind="any", max_distance=3.6, host=None, within=None,
                           exposed=None, extra=None):
    """Move an ``element`` atom to a nearby interstitial void (interstitial diffusion,
    surface -> subsurface with ``exposed: false``)."""
    to = _site("void", kind=kind, host=host, within=within, exposed=exposed,
               near={"atom": "X", "max": max_distance}, far={"atom": "X", "max": 1.0})
    return _rule(f"{element} to void", {"atoms": {"X": _atom(element, select)}},
                 [{"move": {"atom": "X", "to": to}}], extra, composition={"conserve": True})


@register_preset("frenkel")
def frenkel(element, select=None, kind="any", max_distance=None, host=None, exposed=None, extra=None):
    """Frenkel pair: a lattice ``element`` atom leaves its site for an interstitial void."""
    near = {"atom": "X", "max": max_distance} if max_distance else None
    to = _site("void", kind=kind, host=host, exposed=exposed, near=near, far={"atom": "X", "max": 1.5})
    return _rule(f"{element} Frenkel pair", {"atoms": {"X": _atom(element, select)}},
                 [{"move": {"atom": "X", "to": to}}], extra, composition={"conserve": True})


@register_preset("schottky")
def schottky(cation, anion, n_anions=2, n_cations=1, select=None, bonded=True, max_distance=4.0, extra=None):
    """Schottky defect: remove ``n_cations`` cations and ``n_anions`` neighbouring anions
    (stoichiometric unit; the reservoir accounting is left to ``Gcbh``)."""
    atoms = {f"M{i}": _atom(cation, select) for i in range(n_cations)}
    atoms.update({f"A{j}": _atom(anion, select) for j in range(n_anions)})
    pairs = [[f"M0", f"A{j}"] for j in range(n_anions)] + [[f"M0", f"M{i}"] for i in range(1, n_cations)]
    pattern = {"atoms": atoms, "unique": True}
    if bonded:
        pattern["bonds"] = [p for p in pairs if p[1].startswith("A")]
    pattern["distances"] = [[a, b, None, max_distance] for a, b in pairs]
    return _rule(f"{cation}{n_cations}{anion}{n_anions} Schottky", pattern,
                 [{"remove": list(atoms)}], extra)
