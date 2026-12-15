"""Population-based exploration: independent walkers, a shared archive, an elite set, restarts.

This module is a *heuristic optimization* layer on top of :class:`gg.gcbh.Gcbh`. It does not sample
the grand-canonical ensemble: walkers are Metropolis optimizers with adapted temperatures,
candidates are filtered by novelty, and restarts/crossover are non-equilibrium population moves.

Design (everything is explicit, seeded, checkpointed):

* **Walkers** (:class:`PopulationWalker`, a :class:`~gg.gcbh.Gcbh` subclass that behaves
  bit-identically to ``Gcbh`` unless a shared archive / reseed is used) live in their own working
  directories (``<pool_dir>/walker_<i>``) with their own seed. ``Gcbh`` works with relative paths and
  ``os.chdir`` while relaxing, so a walker is only ever driven by a function that enters its directory
  (:func:`working_directory`); two walkers are never active in the same process at the same time.
* **Synchronous epochs.** Each epoch every walker is rebuilt from its checkpoint
  (restart is exact for seeded runs), runs until it has spent ``epoch_evals`` force evaluations,
  and is closed. Walkers only *read* a frozen snapshot of the shared archive and of the elite set during an
  epoch; the pool merges what they found at the barrier. The result therefore does not depend on whether the
  walkers run one after the other in this process or concurrently in worker processes
  (``processes > 1``): the two modes give identical numbers (tested).
* **Shared archive** (``<pool_dir>/shared``, a :class:`~gg.archive.MinimaArchive`): every relaxed minimum
  and relaxed proposal of every walker. With ``share_visited`` a walker's pre-relaxation filter
  also rejects proposals already visited by *another* walker (saves force evaluations).
* **Elite set** (:class:`EliteSet`): the lowest-Omega relaxed minima subject to a geometric diversity
  constraint (sorted-pair-distance descriptor, :mod:`gg.descriptors`).
* **Restarts**: a walker without a new own best for ``stagnation_steps`` steps jumps to an elite
  structure that no walker currently occupies.
* **Crossover** is a modifier (:class:`gg.crossover.CutSplice`) that a walker uses like any other move,
  with elite structures as partners; see that module.

Force-evaluation accounting counts *everything*: the initial relaxation of every walker and all
relaxations of all walkers (``Gcbh.c["n_evals"]``).
"""

import json
import multiprocessing
import os
import shutil
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from dataclasses import dataclass, asdict
from typing import Callable, Optional

import numpy as np
from ase import Atoms
from ase.io import read
from ase.io.trajectory import Trajectory

from gg.archive import MinimaArchive
from gg.descriptors import sorted_distance_descriptor, sorted_distance_metric
from gg.gcbh import Gcbh
from gg.utils_graph import atoms_to_graph

WALKER_META = "walker_meta.json"
RESEED_JSON, RESEED_TRAJ = "reseed.json", "reseed.traj"


@contextmanager
def working_directory(path: str):
    """``os.chdir(path)`` for the duration of the block, restored on exit (also on error)."""
    previous = os.getcwd()
    os.makedirs(path, exist_ok=True)
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(previous)


def make_graph_fn(params: dict) -> Callable[[Atoms], object]:
    """``atoms -> bond graph`` with the bond definition stored in an archive header (same as
    ``Gcbh._make_graph``)."""
    def make_graph(atoms: Atoms):
        return atoms_to_graph(atoms, max_bond=params["max_bond"], max_bond_ratio=params["max_bond_ratio"])
    return make_graph


# ---------------------------------------------------------------------------------------------- walker
class PopulationWalker(Gcbh):
    """A :class:`Gcbh` that can consult a frozen shared archive and be re-seeded from an elite structure.

    Args:
        shared_path (str, optional): base name (no extension) of the shared archive. A proposal
            already present there (graph and, if configured, geometry criterion) is discarded before
            relaxation exactly like a proposal visited by this walker itself. ``None``: no sharing
            (then the walker is bit-identical to ``Gcbh``).
        All other arguments: as :class:`Gcbh`.
    """

    def __init__(self, atoms, *args, shared_path: Optional[str] = None, network: Optional[dict] = None, **kwargs):
        self._shared_path = shared_path
        self._shared = None
        self._network_spec = network
        self.init_evals = 0
        super().__init__(atoms, *args, **kwargs)
        if os.path.exists(WALKER_META):
            with open(WALKER_META, encoding="utf-8") as f:
                self.init_evals = json.load(f).get("init_evals", 0)
        self._write_meta()

    def initialize(self):
        """As :meth:`Gcbh.initialize`, additionally measuring the force evaluations it costs."""
        cost, original = [], self._relax

        def counted(atoms):
            result = original(atoms)
            cost.append(1 + (result.nsteps or 0))
            return result

        self._relax = counted
        try:
            super().initialize()
        finally:
            del self._relax
        self.init_evals = int(sum(cost))

    def _open_network(self, spec):
        """The pool's network (``PopulationConfig.network``) takes precedence over ``input.yaml``."""
        return super()._open_network(self._network_spec or spec)

    def _write_meta(self):
        meta = {"init_evals": self.init_evals, "graph": dict(self.archive.params), "geometry": self.c["geometry"]}
        with open(WALKER_META, "w", encoding="utf-8") as f:
            json.dump(meta, f)

    def _is_new(self, graph, unique_method=None, atoms=None) -> bool:
        if not super()._is_new(graph, unique_method, atoms):
            return False
        shared = self._shared_archive()
        if shared is None or len(shared) == 0:
            return True
        return shared.is_new(graph, unique_method or self.c["graph_method"], self.c["graph_depth"], atoms=atoms)

    def _shared_archive(self):
        if self._shared is None and self._shared_path and os.path.exists(self._shared_path + ".jsonl"):
            self._shared = MinimaArchive.open_readonly(
                self._shared_path, self._make_graph, self.archive.params, self.c["geometry"])
        return self._shared

    def reseed(self, atoms: Atoms, energy: float, omega: float):
        """Continue from the relaxed structure ``atoms`` (energy ``energy``, grand potential ``omega``):
        resets the walker's best, stagnation counter and acceptance history, keeps its
        temperature, weights and random stream."""
        atoms = atoms.copy()
        atoms.calc = self.calc
        self.atoms = atoms
        self.c["energy"], self.c["fe"], self.c["fe_min"] = float(energy), float(omega), float(omega)
        self.c["no_impr_step"] = 0
        self.c["acc_hist"] = []
        self.logtxt(f"Reseeded from an elite structure {atoms.get_chemical_formula()} with F={omega:.4f}")
        self.dump(self.status_file)

    def advance(self, eval_allowance: int) -> bool:
        """Run basin-hopping steps until ``eval_allowance`` more force evaluations are spent
        (the last step may overshoot by one relaxation). Returns False if the walker cannot
        produce a structure any more (all proposals visited / failed)."""
        target = self.c["n_evals"] + eval_allowance
        while self.c["n_evals"] < target:
            before = self.c["nsteps"]
            try:
                self.run(steps=1)
            except RuntimeError as exc:  # no new structure after maximum_trial attempts
                self.logtxt(f"Walker stopped: {exc}")
                return False
            if self.c["nsteps"] == before:  # stop_steps reached: no progress possible
                return False
        return True

    def close(self):
        """Flush and close every file the walker holds."""
        for traj in (self.traj, self.lm_trajectory):
            traj.close()
        self.archive.close()
        if self.network is not None:
            self.network.close()


# ---------------------------------------------------------------------------------------------- elite
class EliteSet:
    """The lowest-Omega relaxed minima that are *geometrically distinct*.

    A structure is a duplicate of an elite member of the same composition if the sorted-distance
    descriptor distance (A, :func:`gg.descriptors.sorted_distance_metric`) is <= ``tol``. A duplicate
    replaces the member only if its Omega is lower. When more than ``size`` entries exist the highest
    Omega is dropped; ``per_formula`` additionally limits the entries of one composition.

    The diversity constraint is *geometric within a composition*; structures of different compositions
    are always distinct, so an elite set of size K can hold K different compositions.
    """

    def __init__(self, size: int = 10, tol: float = 0.3, rcut: float = 4.0, per_formula: Optional[int] = None):
        self.size, self.tol, self.rcut, self.per_formula = size, tol, rcut, per_formula
        self.entries = []  # dicts: atoms, omega, energy, formula, desc, meta; sorted by omega

    def __len__(self):
        return len(self.entries)

    def describe(self, atoms: Atoms):
        return sorted_distance_descriptor(atoms, self.rcut)

    def distance(self, d1, d2) -> float:
        return sorted_distance_metric(d1, d2, self.rcut)

    def add(self, atoms: Atoms, omega: float, energy: Optional[float] = None, meta: Optional[dict] = None) -> str:
        """Offer a structure. Returns ``"added"``, ``"replaced"`` (a higher-Omega similar member was
        displaced), ``"duplicate"`` (a similar member is at least as good) or ``"worse"`` (the set is full of
        better structures)."""
        formula, desc = atoms.get_chemical_formula(), self.describe(atoms)
        similar = [e for e in self.entries if e["formula"] == formula and self.distance(e["desc"], desc) <= self.tol]
        status = "added"
        if similar:
            if omega >= min(e["omega"] for e in similar) - 1e-9:
                return "duplicate"
            self.entries = [e for e in self.entries if not any(e is s for s in similar)]
            status = "replaced"
        entry = {"atoms": atoms.copy(), "omega": float(omega), "energy": None if energy is None else float(energy),
                 "formula": formula, "desc": desc, "meta": dict(meta or {})}
        entry["atoms"].calc = None
        self.entries.append(entry)
        self.entries.sort(key=lambda e: e["omega"])
        if self.per_formula:
            same = [e for e in self.entries if e["formula"] == formula]
            for extra in same[self.per_formula:]:
                self.entries = [e for e in self.entries if e is not extra]
        while len(self.entries) > self.size:
            self.entries.pop()
        return status if any(e is entry for e in self.entries) else "worse"

    def candidates(self, occupied_descs=(), exclude_formulas=()) -> list:
        """Members not within ``tol`` of any descriptor in ``occupied_descs`` (the structures the walkers
        currently sit on)."""
        return [e for e in self.entries
                if not any(self.distance(e["desc"], d) <= self.tol for d in occupied_descs)
                and e["formula"] not in exclude_formulas]

    def best(self):
        return self.entries[0] if self.entries else None

    def save(self, path: str):
        """``path`` (a ``.traj``) and ``path + '.json'`` (Omega, energy, meta), each replaced atomically."""
        tmp = path + ".tmp"
        with Trajectory(tmp, "w") as traj:
            for e in self.entries:
                traj.write(e["atoms"])
        os.replace(tmp, path)
        info = [{"omega": e["omega"], "energy": e["energy"], "meta": e["meta"]} for e in self.entries]
        with open(path + ".json.tmp", "w", encoding="utf-8") as f:
            json.dump(info, f)
        os.replace(path + ".json.tmp", path + ".json")

    @classmethod
    def load(cls, path: str, **kwargs):
        elite = cls(**kwargs)
        if os.path.exists(path) and os.path.exists(path + ".json"):
            with open(path + ".json", encoding="utf-8") as f:
                info = json.load(f)
            with Trajectory(path) as traj:
                structures = [traj[i] for i in range(len(traj))]
            if len(structures) == len(info):
                for atoms, item in zip(structures, info):
                    elite.add(atoms, item["omega"], item["energy"], item["meta"])
        return elite


def read_elite(path: str):
    """``[(atoms, omega)]`` of an elite file written by :meth:`EliteSet.save` (empty if absent)."""
    if not (os.path.exists(path) and os.path.exists(path + ".json")):
        return []
    with open(path + ".json", encoding="utf-8") as f:
        info = json.load(f)
    with Trajectory(path) as traj:
        if len(traj) != len(info):
            return []
        return [(traj[i], info[i]["omega"]) for i in range(len(traj))]


# ---------------------------------------------------------------------------------------------- pool
@dataclass
class WalkerContext:
    """What a walker factory is told. The factory runs with the walker's directory as the working
    directory, so it may write ``input.yaml`` and create files freely."""

    index: int
    seed: int
    restart: bool
    shared_path: Optional[str]
    elite_file: Optional[str]
    workdir: str
    network: Optional[dict] = None

    def walker_kwargs(self) -> dict:
        """Keyword arguments to pass to :class:`PopulationWalker`: ``restart``, ``shared_path`` and
        ``network`` (every walker records into the same configuration-space network)."""
        return {"restart": self.restart, "shared_path": self.shared_path, "network": self.network}


@dataclass
class PopulationConfig:
    """Settings of a :class:`Population` (all stored in ``pool_state.json`` for provenance)."""

    n_walkers: int = 4
    epoch_evals: int = 100  # force evaluations per walker per epoch (the synchronization interval)
    seed: int = 0
    share_visited: bool = False  # walkers' pre-relaxation filter also consults the shared archive
    elite_size: int = 0  # 0: no elite set (and no restarts, no crossover partners)
    elite_tol: float = 0.3  # descriptor distance (A) below which two minima are "the same"
    elite_rcut: float = 4.0
    elite_per_formula: Optional[int] = None
    stagnation_steps: int = 0  # steps without a new own best before a restart from the elite; 0: never
    processes: int = 1  # >1: walkers of an epoch run in worker processes
    mp_start: str = "spawn"
    # shared configuration-space network (gg.network) every walker records into; a database path
    # (absolute, or relative to pool_dir). Recording never changes walker decisions.
    network: Optional[str] = None


def _epoch_job(factory, ctx: WalkerContext, allowance: int) -> dict:
    """Run one walker for one epoch. Module level so that it can be sent to a worker process."""
    with working_directory(ctx.workdir):
        walker = factory(ctx)
        evals_start = walker.c["n_evals"]
        if os.path.exists(RESEED_JSON):
            with open(RESEED_JSON, encoding="utf-8") as f:
                info = json.load(f)
            walker.reseed(read(RESEED_TRAJ), info["energy"], info["omega"])
            os.remove(RESEED_JSON)
            os.remove(RESEED_TRAJ)
        alive = walker.advance(allowance)
        summary = {
            "index": ctx.index, "alive": alive, "evals_start": evals_start, "n_evals": walker.c["n_evals"],
            "init_evals": walker.init_evals, "n_relax": walker.c["n_relax"], "n_failed": walker.c["n_failed"],
            "n_prefiltered": walker.c["n_prefiltered"], "nsteps": walker.c["nsteps"],
            "no_impr_step": walker.c["no_impr_step"], "fe": walker.c["fe"], "fe_min": walker.c["fe_min"],
            "formula": walker.atoms.get_chemical_formula(), "temp": walker.c["temp"],
            "desc": sorted_distance_descriptor(walker.atoms, 4.0),
        }
        walker.close()
    return summary


class Population:
    """N seeded walkers + shared archive + elite set + restarts (+ crossover through the walker's modifiers).

    Args:
        factory (callable): ``factory(ctx: WalkerContext) -> PopulationWalker``; builds the walker (initial
            structure with calculator, ``input.yaml`` with ``seed: ctx.seed``, modifiers; pass
            ``**ctx.walker_kwargs()`` to the constructor). It must be a module-level function if
            ``processes > 1``. Every walker must use the same graph and geometry settings.
        pool_dir (str): directory holding ``walker_<i>/``, ``shared.*``, ``elite.traj``,
            ``pool_events.jsonl``, ``pool_state.json``. An existing ``pool_state.json`` is resumed.
        config (PopulationConfig).

    ``events`` (``pool_events.jsonl``): one line per relaxed minimum with ``g``, the pool's cumulative force
    evaluations when it was found (exact at epoch boundaries; inside an epoch the walkers are assumed to advance
    at equal rates), its Omega, walker, composition, modifier and flags.
    """

    def __init__(self, factory: Callable, pool_dir: str, config: Optional[PopulationConfig] = None):
        self.factory, self.pool_dir = factory, os.path.abspath(pool_dir)
        self.cfg = config or PopulationConfig()
        os.makedirs(self.pool_dir, exist_ok=True)
        self.state_path = os.path.join(self.pool_dir, "pool_state.json")
        self.elite_path = os.path.join(self.pool_dir, "elite.traj")
        self.shared_base = os.path.join(self.pool_dir, "shared")
        self.events_path = os.path.join(self.pool_dir, "pool_events.jsonl")
        self.elite = EliteSet(self.cfg.elite_size, self.cfg.elite_tol, self.cfg.elite_rcut, self.cfg.elite_per_formula)
        self.rng = np.random.default_rng(np.random.SeedSequence([self.cfg.seed, 7919]))
        self.epoch, self.merged = 0, [0] * self.cfg.n_walkers
        self.n_events, self.shared_counts = 0, None
        self.last = [None] * self.cfg.n_walkers  # latest per-walker summaries
        self.stats = {"restarts": 0, "elite_added": 0, "elite_replaced": 0}
        self.shared = None
        if os.path.exists(self.state_path):
            self._resume()
        else:
            open(self.events_path, "w", encoding="utf-8").close()

    # ------------------------------------------------------------------ state
    def _walker_dir(self, i: int) -> str:
        return os.path.join(self.pool_dir, f"walker_{i}")

    def _seed(self, i: int) -> int:
        return int(np.random.SeedSequence([self.cfg.seed, i]).generate_state(1)[0] % (2**31 - 1))

    def _ctx(self, i: int) -> WalkerContext:
        has_shared = self.cfg.share_visited and os.path.exists(self.shared_base + ".jsonl")
        return WalkerContext(
            index=i, seed=self._seed(i), restart=os.path.exists(os.path.join(self._walker_dir(i), "current_status.pkl")),
            shared_path=self.shared_base if has_shared else None,
            elite_file=self.elite_path if self.cfg.elite_size else None, workdir=self._walker_dir(i),
            network=None if not self.cfg.network else {
                "database": os.path.abspath(os.path.join(self.pool_dir, self.cfg.network)),
                "run": f"population-{self.cfg.seed}", "walker": str(i)})

    def _save_state(self):
        state = {"config": asdict(self.cfg), "epoch": self.epoch, "merged": self.merged, "n_events": self.n_events,
                 "shared_counts": self.shared_counts, "stats": self.stats, "last": [
                     None if s is None else {k: v for k, v in s.items() if k != "desc"} for s in self.last],
                 "rng": self.rng.bit_generator.state}
        tmp = self.state_path + ".tmp"
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(state, f)
        os.replace(tmp, self.state_path)

    def _resume(self):
        with open(self.state_path, encoding="utf-8") as f:
            state = json.load(f)
        self.epoch, self.merged, self.n_events = state["epoch"], state["merged"], state["n_events"]
        self.shared_counts, self.stats = state["shared_counts"], state["stats"]
        self.rng.bit_generator.state = state["rng"]
        self.last = state["last"]
        self.elite = EliteSet.load(self.elite_path, size=self.cfg.elite_size, tol=self.cfg.elite_tol,
                                   rcut=self.cfg.elite_rcut, per_formula=self.cfg.elite_per_formula)
        with open(self.events_path, encoding="utf-8") as f:  # drop events of an epoch that was not checkpointed
            lines = f.read().splitlines()[: self.n_events]
        with open(self.events_path, "w", encoding="utf-8") as f:
            f.write("".join(line + "\n" for line in lines))

    # ------------------------------------------------------------------ accounting
    def total_evals(self) -> int:
        """Force evaluations of every walker so far, initial relaxations included."""
        return int(sum(s["n_evals"] + s["init_evals"] for s in self.last if s is not None))

    def events(self) -> list:
        with open(self.events_path, encoding="utf-8") as f:
            return [json.loads(line) for line in f if line.strip()]

    # ------------------------------------------------------------------ one epoch
    def _run_walkers(self, allowance: int) -> list:
        jobs = [(self.factory, self._ctx(i), allowance) for i in range(self.cfg.n_walkers)]
        if self.cfg.processes > 1:
            ctx = multiprocessing.get_context(self.cfg.mp_start)
            with ProcessPoolExecutor(self.cfg.processes, mp_context=ctx) as ex:
                return [f.result() for f in [ex.submit(_epoch_job, *j) for j in jobs]]
        return [_epoch_job(*j) for j in jobs]

    def _merge(self, summaries: list, prev_total: int):
        """Collect the new minima of every walker into the shared archive, the elite set and the event log."""
        start_clock = [(0 if p is None else p["n_evals"] + p["init_evals"]) for p in self.last]
        init = [s["init_evals"] for s in summaries]
        span = [s["n_evals"] - s["evals_start"] for s in summaries]
        base = [init[k] + summaries[k]["evals_start"] for k in range(len(summaries))]
        events = []
        for i, summ in enumerate(summaries):
            archive = MinimaArchive.open_readonly(os.path.join(self._walker_dir(i), "minima"))
            for rec in archive.records[self.merged[i]:]:
                if rec.get("omega") is None:
                    continue
                x = rec.get("evals", 0)
                frac = 0.0 if span[i] == 0 else min(max((x - summ["evals_start"]) / span[i], 0.0), 1.0)
                if rec["kind"] == "initial":
                    g = float(sum(init)) if self.epoch == 0 else float(prev_total)
                else:
                    g = float(sum(base[k] + frac * span[k] for k in range(len(summaries))))
                struct = archive.read_structure(rec["structure"])
                events.append((g, i, rec, struct, archive))
            self.merged[i] = len(archive.records)
        events.sort(key=lambda e: (e[0], e[1], e[2]["id"]))
        del start_clock
        shared = self._open_shared_writer(summaries)
        lines = []
        for g, i, rec, struct, archive in events:
            proposal = archive.read_structure(rec["proposal"]) if rec.get("proposal") is not None else None
            if shared is not None:
                shared.add(struct, kind=rec["kind"], proposal=proposal, omega=rec["omega"], energy=rec.get("energy"),
                           walker=i, accepted=rec.get("accepted"), modifier=rec.get("modifier"))
            status = None
            if self.cfg.elite_size:
                status = self.elite.add(struct, rec["omega"], rec.get("energy"), {"walker": i, "id": rec["id"]})
                if status in ("added", "replaced"):
                    self.stats["elite_" + status] += 1
            lines.append(json.dumps({
                "g": g, "walker": i, "id": rec["id"], "omega": rec["omega"], "formula": rec["formula"],
                "modifier": rec.get("modifier"), "accepted": rec.get("accepted"), "kind": rec["kind"],
                "new_minimum": rec.get("new_minimum", True), "elite": status}))
        with open(self.events_path, "a", encoding="utf-8") as f:
            f.write("".join(line + "\n" for line in lines))
        self.n_events += len(lines)
        if shared is not None:
            self.shared_counts = [len(shared), shared.n_structures]
            shared.close()
        if self.cfg.elite_size:
            self.elite.save(self.elite_path)

    def _open_shared_writer(self, summaries):
        if not self.cfg.share_visited:
            return None
        with open(os.path.join(self._walker_dir(0), WALKER_META), encoding="utf-8") as f:
            meta = json.load(f)
        counts = self.shared_counts if os.path.exists(self.shared_base + ".jsonl") else None
        return MinimaArchive(self.shared_base, make_graph_fn(meta["graph"]), meta["graph"], geometry=meta["geometry"],
                             n_records=None if counts is None else counts[0],
                             n_structures=None if counts is None else counts[1])

    def _restarts(self, summaries: list):
        """Reseed stagnated walkers from elite structures that no walker occupies."""
        if not (self.cfg.elite_size and self.cfg.stagnation_steps and len(self.elite)):
            return
        occupied = [s["desc"] for s in summaries]
        for i, s in enumerate(summaries):
            if s["no_impr_step"] < self.cfg.stagnation_steps:
                continue
            options = self.elite.candidates(occupied)
            if not options:
                continue
            pick = options[int(self.rng.integers(len(options)))]
            wdir = self._walker_dir(i)
            pick["atoms"].write(os.path.join(wdir, RESEED_TRAJ))
            with open(os.path.join(wdir, RESEED_JSON), "w", encoding="utf-8") as f:
                json.dump({"omega": pick["omega"], "energy": pick["energy"]}, f)
            occupied[i] = pick["desc"]
            self.stats["restarts"] += 1

    def step(self, allowance: Optional[int] = None) -> int:
        """One synchronous epoch; returns the force evaluations spent in it."""
        prev_total = self.total_evals()
        summaries = self._run_walkers(allowance or self.cfg.epoch_evals)
        self._merge(summaries, prev_total)
        self.last = summaries
        self._restarts(summaries)
        self.epoch += 1
        self._save_state()
        return self.total_evals() - prev_total

    def run(self, budget_evals: int):
        """Run epochs until the walkers together have spent ``budget_evals`` force evaluations (at most one
        relaxation per walker more, the unit of accounting). Resumable."""
        while self.total_evals() < budget_evals:
            remaining = budget_evals - self.total_evals()
            allowance = max(1, min(self.cfg.epoch_evals, -(-remaining // self.cfg.n_walkers)))
            if self.epoch == 0:  # the initial relaxations are charged to the budget too
                remaining -= 0
            spent = self.step(allowance)
            if spent == 0 and self.epoch > 1:
                break  # no walker can make progress

    def summary(self) -> dict:
        """Counters of the whole population."""
        keys = ("n_evals", "init_evals", "n_relax", "n_failed", "n_prefiltered", "nsteps")
        out = {k: int(sum(s[k] for s in self.last)) for k in keys}
        out.update(total_evals=self.total_evals(), epochs=self.epoch, stats=dict(self.stats))
        return out

    def best(self):
        """``(omega, walker, id)`` of the lowest relaxed minimum seen by any walker."""
        ev = [e for e in self.events() if e["omega"] is not None]
        return min(((e["omega"], e["walker"], e["id"]) for e in ev), default=None)

    def cleanup(self):
        shutil.rmtree(self.pool_dir, ignore_errors=True)
