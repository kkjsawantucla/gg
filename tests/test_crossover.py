"""Crossover validity: substrate, constraints, contacts, representable composition, molecules stay whole."""
import numpy as np
import pytest
from ase import Atoms
from ase.build import fcc111, add_adsorbate
from ase.constraints import FixAtoms
from gg.crossover import CutSplice, cut_splice, fragments, split_substrate
from gg.reference import get_ref_coeff
from gg.utils import NoReasonableStructureFound, check_contact

MU = {"O": -4.5, "H": -3.0}


def base():
    s = fcc111("Cu", (4, 4, 2), vacuum=6.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag == 2]))
    return s


def decorate(rng, n_o, n_oh=0):
    s = base()
    top = s.positions[:, 2].max()
    sites = [(x, y) for x in np.arange(0, 4) for y in np.arange(0, 4)]
    cell = s.cell
    picks = rng.permutation(len(sites))[: n_o + n_oh]
    for k, p in enumerate(picks):
        x, y = sites[p]
        xy = (x + 0.33) * cell[0][:2] / 4 + (y + 0.33) * cell[1][:2] / 4
        if k < n_o:
            s += Atoms("O", positions=[[*xy, top + 1.1]])
        else:
            s += Atoms("OH", positions=[[*xy, top + 1.2], [*xy, top + 2.2]])
    return s


def test_offspring_are_valid_over_many_draws():
    rng = np.random.default_rng(0)
    made = 0
    for trial in range(60):
        a, b = decorate(rng, 4, 2), decorate(rng, 3, 3)
        sub_a, _ = split_substrate(a, ["Cu"])
        try:
            child, info = cut_splice(a, b, ["Cu"], rng)
        except NoReasonableStructureFound:
            continue
        made += 1
        # substrate unchanged (positions, species) and constraints identical
        sub_c, ads_c = split_substrate(child, ["Cu"])
        assert sub_c == sub_a
        assert np.array_equal(child.positions[sub_c], a.positions[sub_a])
        assert [sorted(c.get_indices()) for c in child.constraints] == [sorted(c.get_indices()) for c in a.constraints]
        assert np.array_equal(child.cell, a.cell) and np.array_equal(child.pbc, a.pbc)
        assert not check_contact(child, error=0.3)
        # every H is bonded to an O (molecules were not cut): fragments of OH have size 2
        for idx, _ in fragments(child, ads_c):
            assert sorted(child.symbols[idx]) in (["O"], ["H", "O"])
        get_ref_coeff(MU, child.get_chemical_formula(), fixed_elements=["Cu"])  # representable
    assert made >= 50


def test_modifier_returns_valid_offspring_and_counts():
    rng = np.random.default_rng(1)
    a = decorate(rng, 5)
    partners = [(decorate(rng, k), -1.0 * k) for k in (2, 4, 6)]
    mod = CutSplice(lambda: partners, ["Cu"], chemical_potential={"O": -4.5}, seed=3)
    n = 0
    for _ in range(25):
        try:
            child = mod.get_modified_atoms(a)
        except NoReasonableStructureFound:
            continue
        n += 1
        assert not np.array_equal(np.sort(child.positions, axis=0), np.sort(a.positions, axis=0)) or len(child) != len(a)
        assert not check_contact(child, error=0.3)
    assert n > 10 and mod.counts["offspring"] == n


def test_unrepresentable_composition_is_rejected():
    rng = np.random.default_rng(2)
    a, b = decorate(rng, 2, 2), decorate(rng, 3, 2)
    mod = CutSplice(lambda: [(b, 0.0)], ["Cu"], chemical_potential={"O": -4.5}, seed=0)  # no H reservoir
    for _ in range(10):
        try:
            child = mod.get_modified_atoms(a)
        except NoReasonableStructureFound:
            continue
        assert "H" not in child.get_chemical_symbols()


def test_different_substrates_and_constrained_adsorbates():
    rng = np.random.default_rng(3)
    a, b = decorate(rng, 3), decorate(rng, 3)
    b.positions[: len(fcc111("Cu", (4, 4, 2)))] += rng.normal(0, 1.5, (32, 3))  # not the same substrate
    with pytest.raises(NoReasonableStructureFound):
        cut_splice(a, b, ["Cu"], rng)
    a2 = decorate(rng, 3)
    a2.set_constraint(FixAtoms([len(a2) - 1]))
    with pytest.raises(ValueError):
        cut_splice(a2, decorate(rng, 3), ["Cu"], rng)


def test_translated_parent_is_aligned():
    """B equal to A shifted by a lattice translation must still be recombinable (substrate matching)."""
    rng = np.random.default_rng(4)
    a = decorate(rng, 5)
    b = a.copy()
    b.positions += a.cell[0] / 4  # one lattice vector (the 4x4 cell has 4 translations along a)
    b.wrap()
    child, info = cut_splice(a, b, ["Cu"], rng)
    assert info["shift"] is not None and len(child) >= len(a) - 5


def test_crossover_inside_a_population(tmp_path):
    import yaml
    from ase.calculators.emt import EMT
    from gg.modifiers import Add, Remove, Rattle
    from gg.population import Population, PopulationConfig, PopulationWalker
    from gg.predefined_sites import FlexibleSites

    def factory(ctx):
        s = fcc111("Cu", (3, 3, 2), vacuum=5.0)
        s.set_constraint(FixAtoms([a.index for a in s if a.tag == 2]))
        s.calc = EMT()
        with open("input.yaml", "w") as f:
            yaml.safe_dump({"temp": 800, "fmax": 0.1, "stop_opt": 60, "stop_steps": 10**9, "max_bond_ratio": 1.2,
                            "substrate_elements": ["Cu"], "chemical_potential": {"O": -4.5}, "seed": ctx.seed}, f)
        bh = PopulationWalker(s, logfile=None, config_file="input.yaml", **ctx.walker_kwargs())
        sites = FlexibleSites(constraints=True)
        bh.add_modifier(Add(sites, "O", surf_coord=[1, 2, 3], surf_sym=["Cu"], ads_id=["O"]), "add")
        bh.add_modifier(Remove(sites, "O"), "remove")
        bh.add_modifier(Rattle(sites, stdev=0.05), "rattle")
        bh.add_modifier(CutSplice(ctx.elite_file, ["Cu"], {"O": -4.5}, weight=2.0), "crossover")
        return bh

    pool = Population(factory, str(tmp_path / "p"), PopulationConfig(n_walkers=2, epoch_evals=40, seed=4, elite_size=6))
    pool.run(500)
    mods = [e["modifier"] for e in pool.events()]
    assert "crossover" in mods


def test_split_substrate_accepts_a_selection_when_elements_are_shared():
    """A Cu adatom (tag 0) is mobile although the substrate is Cu as well."""
    from ase.build import add_adsorbate, fcc111  # pylint: disable=import-outside-toplevel
    from gg.crossover import split_substrate  # pylint: disable=import-outside-toplevel
    s = fcc111("Cu", (2, 2, 2), vacuum=6.0)
    add_adsorbate(s, "Cu", 2.0, "fcc")
    add_adsorbate(s, "O", 1.2, "hcp")
    assert split_substrate(s, ["Cu"]) == (list(range(9)), [9])
    assert split_substrate(s, {"tag": {"min": 1}}) == (list(range(8)), [8, 9])
