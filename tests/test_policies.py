"""Modifier-selection policies: interface, bandit behaviour on synthetic arms, checkpoints."""
import numpy as np
import pytest
from gg.policies import Outcome, make_policy, reward, POLICIES
from tests.test_gcbh_search import CONFIG, make, fingerprint


def no_time(state):
    """Wall time is measured, not reproducible; everything else must be."""
    state = dict(state)
    state["stats"] = {k: {a: b for a, b in v.items() if a != "time"} for k, v in state["stats"].items()}
    return state


def pull(policy, probs, n, rng, names=None):
    names = names or [f"m{i}" for i in range(len(probs))]
    w = [1.0] * len(names)
    picks = []
    for _ in range(n):
        k = policy.select(names, w, rng)
        picks.append(k)
        hit = rng.random() < probs[names.index(k)]
        policy.update(k, Outcome("converged", -1.0 if hit else 1.0, hit, hit, False, 1, 0.0),)
    return picks


def test_heuristic_select_is_the_historical_sampling():
    names, w = ["a", "b", "c"], [1.0, 2.0, 3.0]
    p = np.array(w) / sum(w)
    r1, r2 = np.random.default_rng(5), np.random.default_rng(5)
    pol = make_policy("heuristic")
    assert [pol.select(names, w, r1) for _ in range(50)] == [str(r2.choice(names, p=p)) for _ in range(50)]


@pytest.mark.parametrize("name", ["ucb", "thompson", "exp3"])
def test_bandits_concentrate_on_the_best_arm(name):
    rng = np.random.default_rng(0)
    # reward of an arm: 0.25 (downhill only) with prob p, so means are 0.05, 0.125, 0.2
    pol = make_policy(name, {"reward_weights": {"downhill": 1.0}})
    probs = [0.2, 0.5, 0.8]
    picks = pull(pol, probs, 1500, rng)
    assert picks[-500:].count("m2") > 350
    assert all(pol.stats[f"m{i}"]["n"] > 0 for i in range(3))  # still explored every arm


def test_discounting_tracks_a_switch_in_the_best_arm():
    rng = np.random.default_rng(1)
    names = ["a", "b"]
    for gamma, expect_adapt in ((0.97, True), (1.0, False)):
        pol = make_policy("thompson", {"gamma": gamma, "reward_weights": {"downhill": 1.0}})
        for t in range(2300):
            best = "a" if t < 2000 else "b"
            k = pol.select(names, [1, 1], rng)
            hit = rng.random() < (0.9 if k == best else 0.1)
            pol.update(k, Outcome("converged", -1.0 if hit else 1.0))
        tail = [pol.select(names, [1, 1], rng) for _ in range(200)]
        assert (tail.count("b") > 150) == expect_adapt


def test_zero_weight_modifiers_are_never_selected():
    rng = np.random.default_rng(2)
    for name in ("uniform", "ucb", "thompson", "static", "heuristic"):
        pol = make_policy(name)
        for _ in range(200):
            k = pol.select(["a", "off", "b"], [1, 0, 1], rng)
            assert k != "off"
            pol.update(k, Outcome("converged", -1.0, True, True, False))


def test_state_roundtrip_is_exact():
    rng = np.random.default_rng(3)
    for name in POLICIES:
        a = make_policy(name, {"gamma": 0.99} if name in ("ucb", "thompson") else {})
        pull(a, [0.3, 0.6], 40, rng, ["x", "y"])
        b = make_policy(name, {"gamma": 0.99} if name in ("ucb", "thompson") else {})
        b.load_state_dict(a.state_dict())
        r1, r2 = np.random.default_rng(9), np.random.default_rng(9)
        assert [a.select(["x", "y"], [1, 1], r1) for _ in range(30)] == [b.select(["x", "y"], [1, 1], r2) for _ in range(30)]
        with pytest.raises(ValueError):
            make_policy("uniform" if name != "uniform" else "ucb").load_state_dict(a.state_dict())


def test_reward_is_not_downhill_only():
    down = Outcome("converged", -1.0, True, False, False)
    new = Outcome("converged", 1.0, False, True, False)
    assert reward(Outcome("failed")) == 0.0 and reward(Outcome("converged", 1.0)) == 0.0
    assert reward(down) == pytest.approx(0.25) and reward(new) == pytest.approx(0.5)
    assert reward(Outcome("converged", -1.0, True, True, True)) == pytest.approx(1.0)


def test_cost_aware_reward_prefers_cheap_moves():
    pol = make_policy("ucb", {"cost_aware": True})
    pol.update("warm", Outcome("converged", -1.0, True, True, True, n_evals=10))  # mean cost = 10
    cheap = pol.update("c", Outcome("converged", -1.0, True, True, False, n_evals=5))
    dear = pol.update("d", Outcome("converged", -1.0, True, True, False, n_evals=40))
    assert cheap > dear


def test_unknown_policy_is_rejected():
    with pytest.raises(ValueError, match="unknown modifier_policy"):
        make_policy("nope")


MODS = ("add", "remove", "rattle")


@pytest.mark.parametrize("name", ["ucb", "thompson", "exp3", "novelty_eps"])
def test_gcbh_with_bandit_policy_restarts_bit_for_bit(workdir, name):  # noqa: F811
    # a geometric move (rattle) keeps the search supplied with structures: with only adsorb/desorb on a bare 3x3 slab
    # the handful of graph-distinct adsorbate sites is exhausted after a few rejected steps
    cfg = CONFIG + f"modifier_policy: {name}\n"
    full = make(cfg, modifiers=MODS)
    full.run(steps=6)
    ref = fingerprint(full), no_time(full.policy.state_dict())
    for f in workdir.iterdir():
        if f.is_dir():
            import shutil
            shutil.rmtree(f)
        else:
            f.unlink()
    part = make(cfg, modifiers=MODS)
    part.run(steps=3)
    again = make(cfg, restart=True, modifiers=MODS)
    assert again.policy.state_dict()["n_updates"] == 3
    again.run(steps=3)
    assert (fingerprint(again), no_time(again.policy.state_dict())) == ref
    assert again.c["n_evals"] >= again.c["n_relax"] > 0


def test_contextual_policy_learns_context_dependent_best_arm():
    rng = np.random.default_rng(4)
    pol = make_policy("ctx_thompson", {"reward_weights": {"downhill": 1.0}})
    best = {"low": "a", "high": "b"}  # which modifier pays off depends on the context
    for t in range(1500):
        ctx = "low" if t % 2 else "high"
        k = pol.select(["a", "b"], [1, 1], rng, ctx)
        hit = rng.random() < (0.85 if k == best[ctx] else 0.1)
        pol.update(k, Outcome("converged", -1.0 if hit else 1.0), ctx)
    for ctx in ("low", "high"):
        picks = [pol.select(["a", "b"], [1, 1], rng, ctx) for _ in range(200)]
        assert picks.count(best[ctx]) > 160


def test_unseen_context_falls_back_to_global_statistics():
    rng = np.random.default_rng(5)
    pol = make_policy("ctx_thompson", {"reward_weights": {"downhill": 1.0}})
    for _ in range(300):
        k = pol.select(["a", "b"], [1, 1], rng, "seen")
        hit = rng.random() < (0.9 if k == "a" else 0.1)
        pol.update(k, Outcome("converged", -1.0 if hit else 1.0), "seen")
    picks = [pol.select(["a", "b"], [1, 1], rng, "never seen") for _ in range(200)]
    assert picks.count("a") > 150


def test_gcbh_runs_with_contextual_policy_and_restarts(workdir):  # noqa: F811
    cfg = CONFIG + "modifier_policy: ctx_thompson\n"
    full = make(cfg)
    full.run(steps=6)
    ref = fingerprint(full)
    import shutil
    for f in workdir.iterdir():
        shutil.rmtree(f) if f.is_dir() else f.unlink()
    part = make(cfg)
    part.run(steps=3)
    again = make(cfg, restart=True)
    again.run(steps=3)
    assert fingerprint(again) == ref
    assert any("|" in k for k in again.policy.cn)  # contexts were recorded


def test_novelty_component_of_the_reward():
    o = Outcome("converged", 1.0, False, False, False, novelty=1.0)
    assert reward(o) == 0.0  # default weights ignore novelty
    assert reward(o, {"new_minimum": 0.0, "novelty": 1.0}) == pytest.approx(1.0)
    assert reward(Outcome("failed", novelty=1.0), {"novelty": 1.0}) == 0.0


def test_exp3_probabilities_are_a_distribution_and_state_roundtrips():
    pol = make_policy("exp3", {"gamma": 0.2})
    rng = np.random.default_rng(1)
    pull(pol, [0.1, 0.9, 0.5], 200, rng)
    names = ["m0", "m1", "m2"]
    p = pol._probs(names, [0, 1, 2])
    assert p.sum() == pytest.approx(1.0) and (p >= 0.2 / 3 - 1e-12).all()  # exploration floor gamma/K
    assert p[1] == p.max()
    new = make_policy("exp3", {"gamma": 0.2})
    new.load_state_dict(pol.state_dict())
    assert new.logw == pol.logw
    assert max(pol.logw.values()) == 0.0  # re-centred, cannot overflow


def test_novelty_policy_follows_the_most_novel_modifier():
    pol = make_policy("novelty_eps", {"eps": 0.0})
    rng = np.random.default_rng(0)
    names = ["a", "b"]
    for k, nov in (("a", 0.1), ("b", 0.9), ("a", 0.1), ("b", 0.9)):
        pol.update(k, Outcome("converged", 1.0, False, True, False, 1, 0.0, novelty=nov))
    assert {pol.select(names, [1, 1], rng) for _ in range(20)} == {"b"}
    # a failed relaxation counts as zero novelty
    for _ in range(40):
        pol.update("b", Outcome("failed"))
    assert {pol.select(names, [1, 1], rng) for _ in range(20)} == {"a"}
