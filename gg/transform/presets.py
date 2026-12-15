"""Named rule templates (YAML ``preset:``). Each preset only *generates a rule specification* for
the common engine; nothing here has its own candidate-generation logic. Inspect what a preset
produces with ``PRESETS[name](**params)``.

Common parameters:

* ``select``: selection that the targeted atom(s) must also satisfy (region, layer, coordination ...);
* element arguments accept an element symbol, a list of symbols or the name of a named selection;
* ``extra``: a dict merged into the generated rule (``composition``, ``protect``, ``expect``,
  ``contact_error``, ``repeat``, ``max_attempts`` ...).

Grand-canonical presets change the composition (check it against your reservoirs);
composition-conserving presets set ``composition: {conserve: true}``.
"""

from ase.data import chemical_symbols
from gg.config import register_preset


def _atom(element=None, select=None):
    """Atom specification: ``element`` is a symbol, a list of symbols, or (anything else) a selection,
    e.g. the name of a named selection such as ``water_O``."""
    spec = {}
    if isinstance(element, str) and element not in chemical_symbols:
        spec = element if select is None else {"and": [element, select]}
        return spec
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
    pairs = [["M0", f"A{j}"] for j in range(n_anions)] + [["M0", f"M{i}"] for i in range(1, n_cations)]
    pattern = {"atoms": atoms, "unique": True}
    if bonded:
        pattern["bonds"] = [p for p in pairs if p[1].startswith("A")]
    pattern["distances"] = [[a, b, None, max_distance] for a, b in pairs]
    return _rule(f"{cation}{n_cations}{anion}{n_anions} Schottky", pattern,
                 [{"remove": list(atoms)}], extra)


# ----------------------------------------------------------------------------- molecules (PR 4)
def _adsorption_near(label, max_distance, min_distance=None, surface=None):
    near = {"atom": label, "max": max_distance}
    if min_distance:
        near["min"] = min_distance
    return _site("adsorption", near=near, surface=surface)


@register_preset("dissociate")
def dissociate(bond, select=None, select_moving=None, max_distance=4.0, min_distance=None, surface=None,
               fragment=True, extra=None):
    """Break the bond ``bond = [A, B]``: the fragment containing B moves to an adsorption site within
    ``max_distance`` of A (H2O -> OH + H: ``[O, H]``; O2 -> 2O: ``[O, O]``; CO2 -> CO + O: ``[C, O]``;
    dehydrogenation: ``[C, H]``). Composition conserved; checks that A-B is broken."""
    a, b = bond
    pattern = {"atoms": {"A": _atom(a, select), "B": _atom(b, select_moving or select)},
               "bonds": [["A", "B"]]}
    move = {"atom": "B", "to": _adsorption_near("A", max_distance, min_distance, surface), "fragment": fragment}
    return _rule(f"dissociate {a}-{b}", pattern, [{"move": move}], extra,
                 expect={"not_bonded": [["A", "B"]]}, composition={"conserve": True})


@register_preset("associate")
def associate(pair, select=None, select_moving=None, max_distance=4.0, fragment=True, direction="free",
              extra=None):
    """Form a bond between non-bonded neighbours ``pair = [A, B]``: B (with its fragment) is placed at
    bonding distance from A (OH + H -> H2O: ``[O, H]``; 2O -> O2; CO + O -> CO2: ``[C, O]``;
    hydrogenation: ``[C, H]``). Composition conserved; checks that A-B is formed."""
    a, b = pair
    pattern = {"atoms": {"A": _atom(a, select), "B": _atom(b, select_moving or select)},
               "not_bonded": [["A", "B"]], "distances": [["A", "B", None, max_distance]]}
    act = {"atom": "B", "to": "A", "fragment": fragment, "direction": direction}
    return _rule(f"associate {a}-{b}", pattern, [{"bond": act}], extra,
                 expect={"bonded": [["A", "B"]]}, composition={"conserve": True})


@register_preset("hydrogenate")
def hydrogenate(acceptor, hydrogen="H", select=None, select_hydrogen=None, max_distance=4.0, extra=None):
    """Move a nearby H (default: any H that is not part of the acceptor's molecule) onto ``acceptor``."""
    return associate([acceptor, hydrogen], select=select, select_moving=select_hydrogen,
                     max_distance=max_distance, fragment=False, extra=extra)


@register_preset("dehydrogenate")
def dehydrogenate(donor, hydrogen="H", select=None, max_distance=4.0, extra=None):
    """Move an H bonded to ``donor`` to a nearby adsorption site."""
    return dissociate([donor, hydrogen], select=select, max_distance=max_distance, fragment=False, extra=extra)


@register_preset("transfer")
def transfer(element, donor, acceptor, select=None, max_distance=3.5, direction="toward:@D", extra=None):
    """Move an ``element`` atom bonded to a ``donor`` atom onto a nearby, non-bonded ``acceptor``
    (proton transfer for ``element: H``; also group transfer between adsorbates). ``max_distance``
    is the donor-acceptor distance; by default the moved atom points back toward the donor."""
    pattern = {"atoms": {"D": _atom(donor, select), "X": _atom(element), "A": _atom(acceptor, select)},
               "bonds": [["D", "X"]], "not_bonded": [["A", "X"], ["A", "D"]],
               "distances": [["D", "A", None, max_distance]]}
    return _rule(f"{element} transfer {donor}->{acceptor}", pattern,
                 [{"bond": {"atom": "X", "to": "A", "direction": direction, "cone": 60.0}}], extra,
                 expect={"bonded": [["A", "X"]], "not_bonded": [["D", "X"]]}, composition={"conserve": True})


@register_preset("proton_transfer")
def proton_transfer(donor="O", acceptor="O", select=None, max_distance=3.2, extra=None):
    """H transfer between a donor (e.g. a hydroxyl O) and an acceptor within ``max_distance``."""
    return transfer("H", donor, acceptor, select=select, max_distance=max_distance, extra=extra)


# ----------------------------------------------------------------------------- alloys, subsurface (PR 5)
def _region(select, region):
    if region is None:
        return select
    return {"and": [select, region]} if select is not None else region


@register_preset("exchange")
def exchange(element_a, element_b, region_a=None, region_b=None, select=None, bonded=False,
             max_distance=None, min_distance=None, pairs=1, both_directions=True, extra=None):
    """Exchange an ``element_a`` atom in ``region_a`` with an ``element_b`` atom in ``region_b``
    (surface-subsurface and surface-bulk segregation, local (``bonded``/``max_distance``) or nonlocal
    swaps). ``pairs > 1`` repeats the exchange (multi-atom exchange). With ``both_directions`` the
    reverse exchange (``element_a`` in ``region_b``) is a second rule. Composition conserved."""

    def one(ra, rb, tag):
        pattern = {"atoms": {"A": _atom(element_a, _region(select, ra)), "B": _atom(element_b, _region(select, rb))}}
        if bonded:
            pattern["bonds"] = [["A", "B"]]
        if max_distance is not None or min_distance is not None:
            pattern["distances"] = [["A", "B", min_distance, max_distance]]
        return _rule(f"exchange {element_a}<->{element_b}{tag}", pattern, [{"swap": ["A", "B"]}], extra,
                     composition={"conserve": True}, **({"repeat": pairs} if pairs != 1 else {}))

    rules = [one(region_a, region_b, "")]
    if both_directions and (region_a is not None or region_b is not None) and region_a != region_b:
        rules.append(one(region_b, region_a, " (reverse)"))
    return rules


@register_preset("segregation")
def segregation(element, host, within="substrate", depth=(1, 2), select=None, bonded=False, extra=None):
    """Move ``element`` between exposure depths of ``within`` by exchanging it with a ``host`` atom:
    ``depth: [1, 2]`` = surface <-> subsurface, ``[1, {min: 3}]`` = surface <-> bulk. Both directions."""
    ra = {"depth": {"value": depth[0], "within": within}}
    rb = {"depth": {"value": depth[1], "within": within}}
    return exchange(element, host, ra, rb, select=select, bonded=bonded, extra=extra)


@register_preset("chemical_ordering")
def chemical_ordering(elements, select=None, bonded=True, max_distance=None, extra=None):
    """Swaps between every pair of different ``elements`` inside ``select`` (ordering / disordering
    moves of an alloy or a bimetallic particle). Composition conserved."""
    rules = []
    for i, a in enumerate(elements):
        for b in elements[i + 1:]:
            rules += exchange(a, b, select=select, bonded=bonded, max_distance=max_distance,
                              both_directions=False, extra=extra)
    return rules


@register_preset("dopant_redistribution")
def dopant_redistribution(dopant, host, select=None, min_distance=None, max_distance=None, extra=None):
    """Nonlocal dopant hop: exchange a ``dopant`` with a ``host`` atom at a distance window."""
    return exchange(dopant, host, select=select, bonded=False, max_distance=max_distance,
                    min_distance=min_distance, both_directions=False, extra=extra)


@register_preset("composition_change")
def composition_change(elements, select=None, extra=None):
    """Grand-canonical alloy moves: transmute one atom of each element of ``elements`` into each
    other one (one rule per ordered pair)."""
    return [substitution(a, b, select=select, extra=extra) for a in elements for b in elements if a != b]


@register_preset("surface_to_subsurface")
def surface_to_subsurface(element, select=None, kind="any", host=None, max_distance=4.0,
                          within=None, extra=None):
    """Move an exposed ``element`` atom (adsorbate) into a nearby void under the surface."""
    return interstitial_migration(element, select=select, kind=kind, max_distance=max_distance, host=host,
                                  within=within, exposed=False, extra=extra)


@register_preset("subsurface_to_surface")
def subsurface_to_surface(element, select=None, max_distance=4.0, surface=None, extra=None):
    """Move an ``element`` atom (e.g. subsurface O) to a nearby adsorption site on the surface."""
    to = _site("adsorption", near={"atom": "X", "max": max_distance}, surface=surface)
    return _rule(f"{element} to surface", {"atoms": {"X": _atom(element, select)}},
                 [{"move": {"atom": "X", "to": to}}], extra, composition={"conserve": True})


# ----------------------------------------------------------------------------- collective (PR 6)
def _group(select, include_attached):
    g = {"select": select}
    if include_attached:
        g["include_attached"] = include_attached
    return g


@register_preset("group_translate")
def group_translate(select, vector=None, max_shift=1.0, include_attached=None, extra=None):
    """Rigid translation of a selected region (surface layer, overlayer, supported cluster, island).
    ``vector`` is a vector specification (default: random in-plane shift up to ``max_shift``);
    ``include_attached`` adds atoms of that selection bonded to the group (e.g. ``adsorbate``)."""
    vec = vector if vector is not None else {"in_plane": max_shift}
    return _rule("group translate", {"atoms": {}}, [{"translate": {**_group(select, include_attached), "vector": vec}}],
                 extra, composition={"conserve": True})


@register_preset("group_rotate")
def group_rotate(select, axis="z", angle=30.0, center="centroid", include_attached=None, extra=None):
    """Rigid rotation of a selected region about ``axis`` (``normal`` = its outward direction)."""
    act = {**_group(select, include_attached), "axis": axis, "angle": angle, "center": center}
    return _rule("group rotate", {"atoms": {}}, [{"rotate": act}], extra, composition={"conserve": True})


@register_preset("fragment_move")
def fragment_move(select, translate=1.0, angle=30.0, axis="z", extra=None):
    """Pick one connected fragment (cluster, island, molecule) of ``select`` and translate it in plane
    by up to ``translate`` and rotate it by up to ``angle`` degrees about ``axis`` through its centre."""
    frag = {"fragment": {"of": "@X", "within": select}}
    return _rule("fragment move", {"atoms": {"X": select}},
                 [{"translate": {"select": frag, "vector": {"in_plane": translate}}},
                  {"rotate": {"select": frag, "axis": axis, "angle": angle}}],
                 extra, composition={"conserve": True})


@register_preset("region_rattle")
def region_rattle(select, stdev=0.15, axes=(1, 1, 1), extra=None):
    """Collective rattling of a selected region (protected atoms are skipped)."""
    return _rule("region rattle", {"atoms": {}}, [{"rattle": {"select": select, "stdev": stdev, "axes": list(axes)}}],
                 extra)


@register_preset("row_shift")
def row_shift(select, direction="a", width=0.8, length=(0.5, 1.5), include_attached=None, extra=None):
    """Shift one atomic row of ``select`` (the row through a random atom X along ``direction``) along
    the row by a length drawn from ``length`` (row displacement / missing-row type reconstructions)."""
    row = {"and": [select, {"line": {"through": "@X", "direction": direction, "width": width}}]}
    return _rule("row shift", {"atoms": {"X": select}},
                 [{"translate": {**_group(row, include_attached),
                                 "vector": {"along": direction, "length": list(length)}}}],
                 extra, composition={"conserve": True})


@register_preset("atom_hop")
def atom_hop(element=None, select=None, coordination=(1, 2, 3), max_distance=4.0, surface=None, extra=None):
    """Move one atom to an adsorption site nearby (adatom extraction from the substrate with a surface
    ``select``; step-edge / island restructuring with a low-coordination ``select``; coordination
    changes through the site ``coordination``). The atom's own former site is excluded."""
    to = _site("adsorption", coordination=list(coordination), surface=surface,
               near={"atom": "X", "max": max_distance}, far={"atom": "X", "max": 1.0})
    return _rule("atom hop", {"atoms": {"X": _atom(element, select)}}, [{"move": {"atom": "X", "to": to}}],
                 extra, composition={"conserve": True})


@register_preset("adatom_extraction")
def adatom_extraction(element=None, within="substrate", max_distance=4.0, extra=None):
    """Lift an exposed substrate atom onto a neighbouring adsorption site (creates adatom + vacancy)."""
    return atom_hop(element, select={"surface": within}, max_distance=max_distance, extra=extra)


@register_preset("adatom_incorporation")
def adatom_incorporation(element, select=None, host=None, max_distance=6.0, extra=None):
    """Move an adatom into a nearby empty lattice site of the same element (fills a surface vacancy)."""
    to = _site("vacancy", host=host, like=element, near={"atom": "X", "max": max_distance},
               far={"atom": "X", "max": 1.0})
    return _rule(f"{element} incorporation", {"atoms": {"X": _atom(element, select)}},
                 [{"move": {"atom": "X", "to": to}}], extra, composition={"conserve": True})


@register_preset("island_growth")
def island_growth(element, select=None, max_distance=3.2, hop_distance=8.0, extra=None):
    """Move an atom of ``select`` next to another one (adsorption site within ``max_distance`` of Y,
    within ``hop_distance`` of X): island formation / coarsening without energetic assumptions."""
    to = _site("adsorption", near=[{"atom": "Y", "max": max_distance}, {"atom": "X", "max": hop_distance}],
               far={"atom": "X", "max": 1.0})
    return _rule(f"{element} island growth", {"atoms": {"X": _atom(element, select), "Y": _atom(element, select)}},
                 [{"move": {"atom": "X", "to": to}}], extra, composition={"conserve": True})


# ----------------------------------------------------------------------------- molecular fragments (0.9)
def _species(species):
    """Plain definition of a fragment given as Fragment / Atoms (names and mappings pass through)."""
    from ase import Atoms  # pylint: disable=import-outside-toplevel
    from gg.transform.fragments import Fragment  # pylint: disable=import-outside-toplevel
    return Fragment.coerce(species).to_spec() if isinstance(species, (Fragment, Atoms)) else species


@register_preset("add_fragment")
def add_fragment_preset(species, denticity=None, coordination=(1, 2, 3), surface=None, anchors=None, tag=-1,
                        placement=None, height=None, extra=None):
    """Place a molecular fragment (any element is a one-atom fragment) through ``denticity`` anchors on sites of
    ``coordination`` of the ``surface`` selection (default: exposed atoms). Grand canonical."""
    arg = {"species": _species(species), "tag": tag, "site": {"coordination": list(coordination)}}
    if surface is not None:
        arg["site"]["surface"] = surface
    if height is not None:
        arg["site"]["height"] = height
    if denticity is not None:
        arg["denticity"] = denticity
    if anchors is not None:
        arg["anchors"] = anchors
    if placement:
        arg["placement"] = placement
    name = species if isinstance(species, str) else "fragment"
    return _rule(f"add {name}", {"atoms": {}}, [{"add_fragment": arg}], extra)


@register_preset("remove_fragment")
def remove_fragment_preset(species, external=None, region=None, select="one", overlap="error", extra=None):
    """Remove an instance of a fragment (``select: one`` | ``all``); ``external``: ``{allow, forbid, max}``
    restrictions on bonded atoms outside the fragment (the former ``allow_external_symbols`` /
    ``max_external_neighbors``). Grand canonical."""
    frag = {"species": _species(species)}
    if external:
        frag["external"] = external
    if region is not None:
        frag["region"] = region
    name = species if isinstance(species, str) else "fragment"
    return _rule(f"remove {name}", {"fragment": frag},
                 [{"remove_fragment": {"select": select, "overlap": overlap}}], extra)


# ----------------------------------------------------------------------------- former gg.modifiers (0.9)
def _specs(modifier):
    return [r.spec for r in modifier.rules]


@register_preset("replace")
def replace_preset(to_del, with_replace, select=None):
    """Replace instances of one species by another (element change in place for single atoms)."""
    from gg.transform import moves  # pylint: disable=import-outside-toplevel
    return _specs(moves.replace(to_del, with_replace, select))


@register_preset("swap")
def swap_preset(symbols=None, indices=None, select=None, accommodate=True):
    """Exchange two atoms of different elements (a random pair of ``symbols``) or the two ``indices``."""
    from gg.transform import moves  # pylint: disable=import-outside-toplevel
    return _specs(moves.swap(symbols, indices, select, accommodate))


@register_preset("rattle")
def rattle_preset(stdev=0.01, select=None):
    """Gaussian displacement of the selected free atoms."""
    from gg.transform import moves  # pylint: disable=import-outside-toplevel
    return _specs(moves.rattle(stdev, select))


@register_preset("translate")
def translate_preset(translate_axes=(True, True, True), max_translate=(0.2, 0.2, 0.2), element=None, pick_random=False,
                     select=None):
    """Rigid translation of the selected atoms (or one random atom)."""
    from gg.transform import moves  # pylint: disable=import-outside-toplevel
    return _specs(moves.translate(translate_axes, max_translate, element, pick_random, select))


@register_preset("cluster_translate")
def cluster_translate_preset(select, max_displace=5.0, allowed_direction=(True, True, False), nmovie=1, contact_error=0.2):
    """Translate a cluster and re-seat it on its support."""
    from gg.transform import moves  # pylint: disable=import-outside-toplevel
    return _specs(moves.cluster_translate(select, max_displace, allowed_direction, nmovie, contact_error))


@register_preset("cluster_rotate")
def cluster_rotate_preset(select, max_angle=180.0, rotate_vector=None, nmovie=1, contact_error=0.2):
    """Rotate a cluster about its support normal (or ``rotate_vector``)."""
    from gg.transform import moves  # pylint: disable=import-outside-toplevel
    return _specs(moves.cluster_rotate(select, max_angle, rotate_vector, nmovie, contact_error))
