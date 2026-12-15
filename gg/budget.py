"""Shared computational budgets for search and exploration (anytime operation).

A :class:`Budget` counts what a search spends and says when it must stop:

========================  =================================================================
``calculator_calls``      actual calculator executions (single points and relaxations)
``force_evaluations``     energy/force evaluations (optimizer steps; 1 for a single point)
``candidates``            candidate-generation attempts (successful or not)
``relaxations``           relaxations started
``cache_hits``            evaluations answered from stored results (not charged)
``cost``                  optional calculator-specific cost units (e.g. estimated core-hours)
``walltime``              seconds since the budget started
========================  =================================================================

Limits are optional (``None``: unlimited). Several searches (GCBH walkers, the exploration
engine) can share one budget object. :meth:`Budget.exhausted` returns the name of the first
limit reached, so callers can report *why* a search was truncated. Stopping at any time leaves
all results in the network (anytime optimization: query the best states found so far).

The :class:`Evaluator` protocol is the interface future multi-fidelity / ensemble / DFT
refinement strategies plug into: it relaxes or evaluates a structure, charges the budget and
reports ``fidelity`` and an optional ``uncertainty``.
"""

from dataclasses import dataclass, field
import time
from typing import Optional, Protocol

__all__ = ["Budget", "BudgetExhausted", "Evaluation", "Evaluator", "ASEEvaluator"]

_LIMITS = ("calculator_calls", "force_evaluations", "candidates", "relaxations", "cost", "walltime",
           "states", "events")


class BudgetExhausted(RuntimeError):
    """Raised by :meth:`Budget.charge` with ``strict=True`` when a limit is exceeded."""


@dataclass
class Budget:
    """Counters and optional limits (module docstring)."""

    max_calculator_calls: Optional[int] = None
    max_force_evaluations: Optional[int] = None
    max_candidates: Optional[int] = None
    max_relaxations: Optional[int] = None
    max_cost: Optional[float] = None
    max_walltime: Optional[float] = None
    max_states: Optional[int] = None
    max_events: Optional[int] = None
    used: dict = field(default_factory=lambda: {k: 0 for k in _LIMITS if k != "walltime"} | {"cache_hits": 0})
    start: float = field(default_factory=time.monotonic)
    elapsed_before: float = 0.0  # walltime spent in earlier sessions (resume)

    @classmethod
    def from_config(cls, spec: Optional[dict]) -> "Budget":
        spec = dict(spec or {})
        unknown = set(spec) - {f"max_{k}" for k in _LIMITS}
        if unknown:
            raise ValueError(f"unknown budget keys {sorted(unknown)}; known: {sorted(f'max_{k}' for k in _LIMITS)}")
        return cls(**spec)

    def walltime(self) -> float:
        return self.elapsed_before + time.monotonic() - self.start

    def charge(self, strict: bool = False, **amounts):
        """Add ``amounts`` (e.g. ``force_evaluations=12, calculator_calls=1``)."""
        for k, v in amounts.items():
            if k not in self.used:
                raise KeyError(f"unknown budget counter {k!r}")
            self.used[k] += v
        if strict:
            why = self.exhausted()
            if why:
                raise BudgetExhausted(why)

    def exhausted(self) -> Optional[str]:
        """Name of the first limit reached, or ``None``."""
        for k in _LIMITS:
            lim = getattr(self, f"max_{k}")
            if lim is None:
                continue
            val = self.walltime() if k == "walltime" else self.used[k]
            if val >= lim:
                return k
        return None

    def remaining(self, counter: str) -> float:
        lim = getattr(self, f"max_{counter}")
        if lim is None:
            return float("inf")
        val = self.walltime() if counter == "walltime" else self.used[counter]
        return max(lim - val, 0)

    def snapshot(self) -> dict:
        return {"used": dict(self.used), "walltime": self.walltime(),
                "limits": {k: getattr(self, f"max_{k}") for k in _LIMITS if getattr(self, f"max_{k}") is not None},
                "exhausted": self.exhausted()}

    def restore(self, snap: Optional[dict]):
        """Continue counting from a :meth:`snapshot` (resumed exploration)."""
        if snap:
            self.used.update(snap.get("used", {}))
            self.elapsed_before = float(snap.get("walltime", 0.0))
            self.start = time.monotonic()


@dataclass
class Evaluation:
    atoms: object  # relaxed (or evaluated) structure, identity-preserving; None on failure
    energy: Optional[float]
    status: str  # converged | unconverged | failed
    force_evaluations: int = 0
    calculator: str = "unknown"
    fidelity: str = "default"
    uncertainty: Optional[float] = None
    cost: float = 0.0
    message: str = ""


class Evaluator(Protocol):
    """Relaxes/evaluates structures and charges a budget (future: ensembles, multi-fidelity)."""

    name: str

    def relax(self, atoms, budget: Optional[Budget] = None) -> Evaluation: ...


class ASEEvaluator:
    """Relax with an ASE calculator factory and optimizer (in-process, atom order preserved).

    Args:
        calculator: ASE calculator instance or zero-argument factory.
        name: identifier stored with every evaluation (energies from different names are never
            compared by :mod:`gg.thermo`).
        fmax, steps: optimizer convergence and step limit; ``steps=0`` gives single points.
    """

    def __init__(self, calculator, name: Optional[str] = None, fmax: float = 0.05, steps: int = 200,
                 optimizer=None, fidelity: str = "default"):
        self._calc = calculator
        self.name = name or f"ase:{type(self._calculator()).__name__}"
        self.fmax, self.steps, self.fidelity = fmax, steps, fidelity
        self.optimizer = optimizer

    def _calculator(self):
        is_instance = not isinstance(self._calc, type) and hasattr(self._calc, "get_potential_energy")
        return self._calc if is_instance else self._calc()

    def relax(self, atoms, budget: Optional[Budget] = None) -> Evaluation:
        from ase.optimize import BFGS  # pylint: disable=import-outside-toplevel

        work = atoms.copy()
        work.calc = self._calculator()
        n = 1
        try:
            if self.steps > 0:
                opt = (self.optimizer or BFGS)(work, logfile=None)
                converged = bool(opt.run(fmax=self.fmax, steps=self.steps))
                n = opt.nsteps + 1
            else:
                converged = True
            energy = float(work.get_potential_energy())
        except Exception as exc:  # pylint: disable=broad-except
            if budget is not None:
                budget.charge(calculator_calls=1, force_evaluations=n, relaxations=1)
            return Evaluation(None, None, "failed", n, self.name, self.fidelity, message=str(exc))
        if budget is not None:
            budget.charge(calculator_calls=1, force_evaluations=n, relaxations=int(self.steps > 0))
        work.calc = None
        return Evaluation(work, energy, "converged" if converged else "unconverged", n, self.name, self.fidelity)
