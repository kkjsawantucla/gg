"""Interchangeable modifier-selection policies for :class:`gg.gcbh.Gcbh`.

A policy answers one question: *which modifier proposes the next structure?* It sees only the
modifier names, their user-given weights and the outcome of earlier proposals, so the same graph
modifiers work with every policy and with any search strategy that asks the same question.

    policy.select(names, weights, rng) -> name
    policy.update(name, outcome)                 # outcome: see :class:`Outcome`
    policy.state_dict() / load_state_dict(d)     # JSON/pickle-able, stored in the checkpoint

Policies (config key ``modifier_policy``, parameters in ``modifier_policy_params``):

``heuristic`` (default)
    The historical rule: sample proportionally to the modifier weights, which ``Gcbh`` multiplies
    by 1.05 after a downhill move and divides by 1.05 otherwise (clipped to [w0/2, 2 w0]).
    ``select`` here is exactly the historical sampling, so default runs are bit-identical.
``static``      sample proportionally to the *initial* weights; nothing is learned.
``uniform``     sample uniformly over the modifiers with positive weight.
``ucb``         UCB1 (Auer et al. 2002) on rewards in [0, 1], optionally discounted
                (``gamma < 1``: D-UCB, Garivier & Moulines 2011) for non-stationary rewards.
``thompson``    Beta-Bernoulli Thompson sampling (Thompson 1933; Chapelle & Li 2011) with
                fractional rewards (alpha += r, beta += 1 - r) and optional discount ``gamma``.

``exp3``        EXP3 (Auer et al. 2002, "The nonstochastic multi-armed bandit problem"): exponential
                weights on importance-weighted rewards, valid for adversarial / non-stationary rewards.
``novelty_eps`` epsilon-greedy on the mean *novelty* of the structures a modifier produced (needs
                ``geometry``; with probability ``eps`` a uniformly random modifier), i.e. a selector driven
                by novelty alone, not by a reward that merely contains a novelty term.

``ucb``, ``thompson``, ``ctx_thompson``, ``exp3`` and ``novelty_eps`` are EXPERIMENTAL. They are not the default because, in the benchmarks in
``benchmarks/results``, they have to earn it (see ROADMAP.md / docs/research/).

What is learned is the *mean reward of a modifier in this run*; the reward is defined by
:func:`reward` and deliberately does not consist only of downhill moves (those reward
exploitation and shrink the search to one funnel): finding a *new minimum* and a new *best* are
rewarded too. A relaxation that fails or reproduces a known minimum earns 0. With
``cost_aware: true`` the reward is divided by the number of force evaluations the relaxation
needed relative to the running mean over all modifiers (a cheap move that yields as much is
better).
"""

from dataclasses import dataclass
from typing import Optional, Sequence
import numpy as np

__all__ = ["Outcome", "reward", "make_policy", "POLICIES", "ModifierPolicy"]


@dataclass
class Outcome:
    """What happened to one proposal that was sent to the calculator."""

    status: str = "converged"  # converged | failed | not_converged | invalid
    delta_omega: Optional[float] = None  # omega(new) - omega(current), eV; None on failure
    accepted: bool = False  # Metropolis decision
    new_minimum: bool = False  # the relaxed structure was not in the archive (geometry-aware)
    improved_best: bool = False  # new lowest grand potential of the run
    n_evals: int = 1  # force evaluations used by the relaxation
    wall_time: float = 0.0  # seconds
    novelty: float = 0.0  # in [0, 1]: distance to the nearest stored minimum (needs ``geometry``)


DEFAULT_REWARD = {"new_minimum": 0.5, "downhill": 0.25, "best": 0.25}  # optional extra key: "novelty"


def reward(outcome: Outcome, weights: Optional[dict] = None) -> float:
    """Reward in [0, 1] for one proposal: a weighted sum (weights sum to 1 by default) of
    discovering a new minimum, going downhill relative to the current structure, and setting a new
    best. Failed relaxations earn 0. Downhill alone gives at most 0.25 so that a modifier that
    only re-finds known minima cannot dominate."""
    w = DEFAULT_REWARD if weights is None else weights
    if outcome.status != "converged":
        return 0.0
    r = (
        w.get("new_minimum", 0.0) * float(outcome.new_minimum)
        + w.get("downhill", 0.0) * float(outcome.delta_omega is not None and outcome.delta_omega < 0)
        + w.get("best", 0.0) * float(outcome.improved_best)
        + w.get("novelty", 0.0) * float(outcome.novelty)
    )
    total = sum(w.values())
    return r / total if total > 0 else 0.0


class ModifierPolicy:
    """Base class; see the module docstring."""

    name = "base"
    learns_weights = False  # True: Gcbh applies the historical x1.05 weight update (heuristic only)
    excludes_unavailable = False  # True: Gcbh hides modifiers that found no structure in this step
    uses_context = False  # True: Gcbh passes ``context`` (a short string, see Gcbh._context) to select/update

    def __init__(self, reward_weights: Optional[dict] = None, cost_aware: bool = False, **_unused):
        self.reward_weights = dict(reward_weights) if reward_weights else dict(DEFAULT_REWARD)
        self.cost_aware = bool(cost_aware)
        self.n_calls = 0  # total force evaluations seen (for cost-aware normalisation)
        self.n_updates = 0
        self.stats = {}  # name -> {"n", "reward", "calls", "time", "new_minimum", "accepted"}

    # -- interface
    def select(self, names: Sequence[str], weights: Sequence[float], rng: np.random.Generator, context: Optional[str] = None) -> str:
        raise NotImplementedError

    def update(self, name: str, outcome: Outcome, context: Optional[str] = None) -> float:
        """Record an outcome; returns the (possibly cost-normalised) reward used for learning."""
        r = reward(outcome, self.reward_weights)
        if self.cost_aware and self.n_updates > 0:
            mean_calls = max(self.n_calls / self.n_updates, 1.0)
            r = min(1.0, r * mean_calls / max(outcome.n_evals, 1))
        self._outcome = outcome  # for subclasses that learn from more than the scalar reward
        self.n_calls += outcome.n_evals
        self.n_updates += 1
        s = self.stats.setdefault(name, {"n": 0, "reward": 0.0, "calls": 0, "time": 0.0, "new_minimum": 0, "accepted": 0, "failed": 0})
        s["n"] += 1
        s["reward"] += r
        s["calls"] += outcome.n_evals
        s["time"] += outcome.wall_time
        s["new_minimum"] += int(outcome.new_minimum)
        s["accepted"] += int(outcome.accepted)
        s["failed"] += int(outcome.status != "converged")
        self._learn(name, r, context)
        return r

    def _learn(self, name: str, r: float, context: Optional[str] = None):  # pragma: no cover - overridden
        pass

    # -- checkpoint
    def state_dict(self) -> dict:
        return {"name": self.name, "n_calls": self.n_calls, "n_updates": self.n_updates, "stats": self.stats}

    def load_state_dict(self, d: dict):
        if d.get("name") != self.name:
            raise ValueError(f"checkpoint holds the state of policy '{d.get('name')}', not '{self.name}'")
        self.n_calls, self.n_updates, self.stats = d["n_calls"], d["n_updates"], d["stats"]

    @staticmethod
    def _positive(names, weights):
        w = np.asarray(weights, dtype=float)
        return np.flatnonzero(w > 0), w


class HeuristicPolicy(ModifierPolicy):
    """The historical rule (weights are adapted by ``Gcbh.update_modifier_weights``)."""

    name = "heuristic"
    learns_weights = True

    def select(self, names, weights, rng, context=None):
        w = np.asarray(weights, dtype=float)
        return str(rng.choice(list(names), p=w / w.sum()))


class StaticPolicy(HeuristicPolicy):
    """Weighted selection with the *initial* weights, never adapted."""

    name = "static"
    learns_weights = False


class UniformPolicy(ModifierPolicy):
    name = "uniform"

    def select(self, names, weights, rng, context=None):
        idx, _ = self._positive(names, weights)
        return str(names[int(idx[rng.integers(len(idx))])])


class _BanditPolicy(ModifierPolicy):
    """Shared discounted-statistics bookkeeping; modifiers with weight 0 are never chosen."""

    excludes_unavailable = True

    def __init__(self, gamma: float = 1.0, **kw):
        super().__init__(**kw)
        if not 0 < gamma <= 1:
            raise ValueError("gamma must be in (0, 1]")
        self.gamma = float(gamma)
        self.n = {}  # discounted pull counts
        self.s = {}  # discounted reward sums

    def _learn(self, name, r, context=None):
        if self.gamma < 1:  # discount every arm's history, then add the new observation
            for k in self.n:
                self.n[k] *= self.gamma
                self.s[k] *= self.gamma
        self.n[name] = self.n.get(name, 0.0) + 1.0
        self.s[name] = self.s.get(name, 0.0) + r

    def state_dict(self):
        d = super().state_dict()
        d.update({"gamma": self.gamma, "n": self.n, "s": self.s})
        return d

    def load_state_dict(self, d):
        super().load_state_dict(d)
        self.n, self.s = dict(d["n"]), dict(d["s"])


class UCBPolicy(_BanditPolicy):
    """UCB1: argmax_k  mean_k + c * sqrt(ln(N) / n_k); ties (and the first pull of every arm)
    are broken at random with the run's generator."""

    name = "ucb"

    def __init__(self, c: float = 0.5, **kw):
        super().__init__(**kw)
        self.c = float(c)  # reward is in [0, 1]; c = sqrt(2) is the textbook value (more exploring)

    def select(self, names, weights, rng, context=None):
        idx, _ = self._positive(names, weights)
        untried = [int(i) for i in idx if self.n.get(names[i], 0.0) <= 0]
        if untried:
            return str(names[untried[int(rng.integers(len(untried)))]])
        total = sum(self.n[names[i]] for i in idx)
        score = np.array([
            self.s[names[i]] / self.n[names[i]] + self.c * np.sqrt(np.log(max(total, 2.0)) / self.n[names[i]])
            for i in idx
        ])
        best = np.flatnonzero(score >= score.max() - 1e-12)
        return str(names[int(idx[best[int(rng.integers(len(best)))]])])

    def state_dict(self):
        d = super().state_dict()
        d["c"] = self.c
        return d


class ThompsonPolicy(_BanditPolicy):
    """Thompson sampling: draw theta_k ~ Beta(a0 + S_k, b0 + N_k - S_k), pick the largest."""

    name = "thompson"

    def __init__(self, prior: float = 1.0, **kw):
        super().__init__(**kw)
        self.prior = float(prior)  # Beta(prior, prior): 1 is uniform

    def select(self, names, weights, rng, context=None):
        idx, _ = self._positive(names, weights)
        draws = []
        for i in idx:
            n, s = self.n.get(names[i], 0.0), self.s.get(names[i], 0.0)
            draws.append(rng.beta(self.prior + s, self.prior + max(n - s, 0.0)))
        return str(names[int(idx[int(np.argmax(draws))])])

    def state_dict(self):
        d = super().state_dict()
        d["prior"] = self.prior
        return d


class ContextualThompsonPolicy(ThompsonPolicy):
    """Thompson sampling with a *discrete context* (EXPERIMENTAL, Phase B).

    The context is a short string built by ``Gcbh._context`` from interpretable features of the
    current structure (coverage bucket, stagnation). For every (context, modifier) pair a Beta
    posterior is kept; it is shrunk towards the modifier's context-free statistics with
    ``shrink`` pseudo-observations, so an unseen context starts from the global mean instead of
    from ignorance:  theta ~ Beta(a0 + S_c + shrink*m, b0 + (N_c - S_c) + shrink*(1 - m)),
    m = global mean reward of the modifier (0.5 if untried). With ``shrink=0`` the contexts are
    independent; with a single context it reduces to plain Thompson sampling.
    """

    name = "ctx_thompson"
    uses_context = True

    def __init__(self, shrink: float = 3.0, **kw):
        super().__init__(**kw)
        self.shrink = float(shrink)
        self.cn = {}  # "context|modifier" -> discounted pulls
        self.cs = {}  # "context|modifier" -> discounted reward sum

    def _learn(self, name, r, context=None):
        super()._learn(name, r)
        if self.gamma < 1:
            for k in self.cn:
                self.cn[k] *= self.gamma
                self.cs[k] *= self.gamma
        key = f"{context}|{name}"
        self.cn[key] = self.cn.get(key, 0.0) + 1.0
        self.cs[key] = self.cs.get(key, 0.0) + r

    def select(self, names, weights, rng, context=None):
        idx, _ = self._positive(names, weights)
        draws = []
        for i in idx:
            nm = names[i]
            n_g = self.n.get(nm, 0.0)
            m = self.s.get(nm, 0.0) / n_g if n_g > 0 else 0.5
            key = f"{context}|{nm}"
            n_c, s_c = self.cn.get(key, 0.0), self.cs.get(key, 0.0)
            a = self.prior + s_c + self.shrink * m
            b = self.prior + max(n_c - s_c, 0.0) + self.shrink * (1 - m)
            draws.append(rng.beta(a, b))
        return str(names[int(idx[int(np.argmax(draws))])])

    def state_dict(self):
        d = super().state_dict()
        d.update({"shrink": self.shrink, "cn": self.cn, "cs": self.cs})
        return d

    def load_state_dict(self, d):
        super().load_state_dict(d)
        self.cn, self.cs = dict(d["cn"]), dict(d["cs"])


class Exp3Policy(ModifierPolicy):
    """EXP3 (Auer, Cesa-Bianchi, Freund, Schapire 2002). With K available modifiers,
    p_k = (1 - g) w_k / sum(w) + g / K; after pulling k with reward r (in [0, 1]) the log-weight is
    increased by g * (r / p_k) / K (importance-weighted, unbiased for any reward sequence).
    ``gamma`` is the exploration rate (default 0.1). Log-weights are re-centred, so they cannot overflow.
    A modifier that is unavailable in a step is simply left out of that step's distribution."""

    name = "exp3"
    excludes_unavailable = True

    def __init__(self, gamma: float = 0.1, **kw):
        super().__init__(**kw)
        if not 0 < gamma <= 1:
            raise ValueError("gamma must be in (0, 1]")
        self.gamma = float(gamma)
        self.logw = {}
        self._p = {}  # probability each modifier had in the last draw

    def _probs(self, names, idx):
        lw = np.array([self.logw.get(names[i], 0.0) for i in idx])
        w = np.exp(lw - lw.max())
        return (1 - self.gamma) * w / w.sum() + self.gamma / len(idx)

    def select(self, names, weights, rng, context=None):
        idx, _ = self._positive(names, weights)
        p = self._probs(names, idx)
        k = int(rng.choice(len(idx), p=p))
        self._p = {names[i]: float(q) for i, q in zip(idx, p)}
        return str(names[int(idx[k])])

    def _learn(self, name, r, context=None):
        p = self._p.get(name)
        if not p:
            return
        K = len(self._p)
        self.logw[name] = self.logw.get(name, 0.0) + self.gamma * (r / p) / K
        m = max(self.logw.values())
        self.logw = {k: v - m for k, v in self.logw.items()}

    def state_dict(self):
        d = super().state_dict()
        d.update({"gamma": self.gamma, "logw": self.logw})
        return d

    def load_state_dict(self, d):
        super().load_state_dict(d)
        self.logw = dict(d["logw"])


class NoveltyEpsilonPolicy(ModifierPolicy):
    """Epsilon-greedy toward the modifier whose proposals have the highest mean novelty.

    Novelty (``Outcome.novelty`` in [0, 1]) is the descriptor distance of a relaxed minimum to the
    nearest stored minimum, saturated at 1 A (needs the ``geometry`` config; without it the value is 0
    and the policy degenerates to a random choice among ties). The mean is taken over the last
    observations with an exponential discount ``gamma`` (default 0.95); modifiers that were never
    tried are tried first. ``eps`` is the probability of a uniformly random pull."""

    name = "novelty_eps"
    excludes_unavailable = True

    def __init__(self, eps: float = 0.2, gamma: float = 0.95, **kw):
        super().__init__(**kw)
        self.eps, self.gamma = float(eps), float(gamma)
        self.n, self.s = {}, {}

    def select(self, names, weights, rng, context=None):
        idx, _ = self._positive(names, weights)
        untried = [int(i) for i in idx if self.n.get(names[i], 0.0) <= 0]
        if untried:
            return str(names[untried[int(rng.integers(len(untried)))]])
        if rng.random() < self.eps:
            return str(names[int(idx[rng.integers(len(idx))])])
        mean = np.array([self.s[names[i]] / self.n[names[i]] for i in idx])
        best = np.flatnonzero(mean >= mean.max() - 1e-12)
        return str(names[int(idx[best[int(rng.integers(len(best)))]])])

    def _learn(self, name, r, context=None):
        nov = float(getattr(self, "_outcome", Outcome()).novelty) if self._outcome.status == "converged" else 0.0
        self.n[name] = self.gamma * self.n.get(name, 0.0) + 1.0
        self.s[name] = self.gamma * self.s.get(name, 0.0) + nov

    def state_dict(self):
        d = super().state_dict()
        d.update({"eps": self.eps, "gamma": self.gamma, "n": self.n, "s": self.s})
        return d

    def load_state_dict(self, d):
        super().load_state_dict(d)
        self.n, self.s = dict(d["n"]), dict(d["s"])


POLICIES = {
    "heuristic": HeuristicPolicy,
    "static": StaticPolicy,
    "uniform": UniformPolicy,
    "ucb": UCBPolicy,
    "thompson": ThompsonPolicy,
    "ctx_thompson": ContextualThompsonPolicy,
    "exp3": Exp3Policy,
    "novelty_eps": NoveltyEpsilonPolicy,
}
EXPERIMENTAL = {"ucb", "thompson", "ctx_thompson", "exp3", "novelty_eps"}


def make_policy(name: str = "heuristic", params: Optional[dict] = None) -> ModifierPolicy:
    """Instantiate a policy by name (``params`` are its keyword arguments)."""
    if name not in POLICIES:
        raise ValueError(f"unknown modifier_policy '{name}'; choose from {sorted(POLICIES)}")
    return POLICIES[name](**(params or {}))
