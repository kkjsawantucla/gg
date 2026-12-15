""" Main grand canonical basin hopping class

Scientific conventions (see docs "Scientific notes"):

* ``F`` / ``fe`` is the TOTAL grand potential ``Omega = E - sum_s n_s mu_s (+ vibrational correction)``
  in eV. The Metropolis criterion always uses the total difference ``Omega_new - Omega_old``;
  ``area: true`` only changes how values are *reported* (eV / A^2).
* ``temp`` is an *optimization* temperature of the Metropolis walker (K, adapted to keep the
  acceptance ratio reasonable). It is not the physical temperature of the reservoir; the latter
  enters only through the user-supplied chemical potentials (``physical_temperature`` is metadata).
* A relaxation has an explicit outcome (:class:`OptResult`). Only ``converged`` results with a
  finite energy and a valid geometry can enter the search, the minimum archive or a phase diagram.
"""

import os
import json
import copy
import hashlib
import pickle
import shutil
import subprocess
import traceback
from dataclasses import dataclass
from time import strftime, localtime, perf_counter
from typing import Optional
import numpy as np
import yaml
from ase import Atoms
from ase import units
from ase.io import read
from ase.io.trajectory import Trajectory
from ase.calculators.singlepoint import SinglePointCalculator
from ase.optimize.optimize import Dynamics
from ase.optimize import BFGS
from gg.reference import ReferenceError, get_ref_coeff  # pylint: disable=redefined-builtin
from gg.utils import (
    NoReasonableStructureFound,
    check_contact,
    get_area,
    sort_atoms,
    extract_final_energy_from_oszicar,
    extract_final_energy_from_outlog,
)
from gg.validate import validate_run_config
from gg.identity import IdentityError, pack, restore_from_sidecar, transfer, write_sidecar
from gg.utils_graph import atoms_to_graph
from gg.archive import MinimaArchive
from gg.policies import Outcome, make_policy, EXPERIMENTAL
from gg import __version__
from gg.logo import logo
from gg.predefined_sites import FlexibleSites
from gg.modifiers import Remove


__author__ = "Kaustubh Sawant, Geng Sun"

STATUS_FILE_NAME = "gg_status.json"  # written in every opt_folder/opt_N
CHECKPOINT_VERSION = 2
# Everything below is run *state*; everything else in ``Gcbh.c`` is configuration that is
# re-read from the input file on restart.
STATE_KEYS = (
    "energy", "fe", "fe_min", "no_impr_step", "nsteps", "mod_weights", "acc_hist",
    "temp", "opt_on", "n_failed", "failures", "n_traj", "n_lm", "seed", "n_archive", "n_struct",
    "n_evals", "n_relax", "n_prefiltered", "policy_state", "n_restarts", "last_restart", "n_perturbed", "n_boosted", "net_state",
)


def get_current_time():
    """
    Returns:
        str: Current time
    """
    time_label = strftime("%d-%b-%Y %H:%M:%S", localtime())
    return time_label


def metropolis_probability(delta_omega: float, temperature: float) -> float:
    """Acceptance probability for a change ``delta_omega`` (eV, TOTAL grand potential difference)
    at optimization temperature ``temperature`` (K)."""
    if delta_omega <= 0:
        return 1.0
    return float(np.exp(-delta_omega / (units.kB * temperature)))


@dataclass
class OptResult:
    """Outcome of one structure relaxation.

    ``status`` is one of ``"converged"``, ``"not_converged"``, ``"invalid"`` (non-finite energy,
    broken geometry, touching atoms) or ``"failed"`` (the optimizer / external job raised or
    exited abnormally). ``energy`` is ``None`` unless ``status == "converged"``.
    Iterating yields ``(atoms, energy)`` so legacy ``atoms, en = gcbh.optimize(a)`` still works.
    """

    atoms: Atoms
    energy: Optional[float]
    status: str
    message: str = ""
    nsteps: Optional[int] = None
    fmax: Optional[float] = None
    raw_energy: Optional[float] = None

    @property
    def ok(self) -> bool:
        """True only for a converged, finite, valid relaxation."""
        return self.status == "converged" and self.energy is not None and np.isfinite(self.energy)

    def __iter__(self):
        yield self.atoms
        yield self.energy


#: Default run configuration (keys accepted in the GCBH input YAML; see gg.validate).
DEFAULT_CONFIG = {
    "temp": 1500,  # optimization (Metropolis) temperature in K, adapted unless adapt_temp is false
    "adapt_temp": True,
    "physical_temperature": None,  # metadata only, never enters the acceptance rule
    "max_temp": None,
    "min_temp": None,
    "seed": None,  # integer seed of the single random stream (None: drawn and logged)
    "stop_steps": 40,
    "stop_opt": 500,
    "vasp_opt": False,
    "opt_timeout": None,  # seconds, external optimizer (GcbhFlexOpt) only
    "chemical_potential": None,
    "substrate_elements": None,  # elements that are never exchanged (checked if given)
    "max_history": 25,
    "max_bond": 2,
    "max_bond_ratio": 0,
    "check_graphs": True,
    "area": False,
    "fmax": 0.05,
    "opt_traj": False,
    "vib_correction": False,
    "initialize": True,
    "detect_gas": None,
    "delete_gas": None,
    "graph_method": "fullgraph",
    "graph_depth": 3,
    "check_contact_error": 0.5,
    # modifier selection (see gg.policies): "heuristic" (default, historical), "static",
    # "uniform", or the experimental "ucb" / "thompson"
    "modifier_policy": "heuristic",
    "modifier_policy_params": {},
    # geometry-aware uniqueness (see gg.archive / gg.descriptors); None: graph only (historical)
    "geometry": None,
    # stagnation handling (heuristic, opt-in): after ``steps`` steps without a new best,
    # restart the walker from a low-Omega archived minimum that differs from the current
    # structure (``pool`` lowest minima, descriptor distance > ``min_distance`` A);
    # ``temp_boost`` multiplies the optimization temperature at each restart (capped by
    # ``max_temp``; it is NOT reset by an improvement, only by the adaptive temperature).
    # ``restart: false`` disables the restart itself (to test the two options below alone).
    # ``rattle_scale`` multiplies ``stdev`` of every modifier that has one (Rattle) while
    # ``no_impr_step >= steps`` (opt-in, Phase B; the factor is a pure function of the
    # checkpointed ``no_impr_step``, so no extra state is needed to restart).
    "stagnation": None,  # e.g. {steps: 15, pool: 8, min_distance: 0.3, temp_boost: 1.0, rattle_scale: 1.0}
    # shared configuration-space network (gg.network): None, a database path, or
    # {database, run, walker, equivalence}. Recording never changes acceptance decisions.
    "network": None,
    # declarative modifiers (see gg.config): a YAML file name or a mapping name -> spec;
    # ``selections`` are named atom selections usable by them (gg.selection)
    "modifiers": None,
    "selections": None,
    # used by the ``gg`` command line only (Gcbh itself is given atoms with a calculator):
    # the initial structure file and the calculator specification (see gg.calculators)
    "structure": None,
    "calculator": None,
}


def _input_hash(atoms: Atoms) -> str:
    """Hash of the structure handed to an optimizer (identifies the calculation's input)."""
    h = hashlib.sha256()
    h.update(np.asarray(atoms.numbers).tobytes())
    h.update(np.round(atoms.get_positions(), 8).tobytes())
    h.update(np.round(np.asarray(atoms.cell), 8).tobytes())
    return h.hexdigest()


def _truncate_traj(path: str, n_keep: int):
    """Drop images beyond ``n_keep`` (left over from an interrupted step)."""
    with Trajectory(path) as traj:
        images = [traj[i] for i in range(min(len(traj), n_keep))] if len(traj) > n_keep else None
    if images is not None:
        with Trajectory(path, "w") as traj:
            for im in images:
                traj.write(im)


class Gcbh(Dynamics):
    """Basin hopping algorithm.

    After Wales and Doye, J. Phys. Chem. A, vol 101 (1997) 5111-5116

    and

    David J. Wales and Harold A. Scheraga, Science, Vol. 285, 1368 (1999)

    This is a global *optimizer* of the grand potential. It does not sample the grand canonical
    ensemble: moves are not microscopically reversible, candidates are filtered by graph
    novelty, and the temperature is adapted. Use it to find low-Omega structures, then build
    phase diagrams from the minima with :mod:`gg.phase_diag`.
    """

    def __init__(
        self,
        atoms: Atoms,
        logfile: str = "gcbh.log",
        trajectory: str = "gcbh.traj",
        config_file: str = None,
        restart: bool = False,
        optimizer=BFGS,
    ):
        """

        Args:
            atoms (ase.Atoms): The Atoms object to operate on.

            logfile (str, optional): If *logfile* is a string, a file will be opened.
            Defaults to "gcbh.log".

            trajectory (str, optional): Pickle file used to store the trajectory of atomic movement.
            Defaults to "gcbh.traj".

            config_file (str[.yaml file], optional): Input file to gcbh. Defaults to None.
            restart (bool, optional): Continue from ``current_status.pkl`` (bit-for-bit
            identical to an uninterrupted run when ``seed`` is set).

            optimizer: ase optimizer for geometric relaxation.
            Defaults to ase.optimize.BFGS
        """
        if not isinstance(atoms, Atoms):
            raise RuntimeError("The input atoms is not as Atoms object")

        if atoms.calc is None:
            raise RuntimeError("The atoms instance has no calculator")
        else:
            self.calc = atoms.calc

        # Intitalize by setting up the parent Dynamics Class
        super().__init__(atoms=atoms, logfile=logfile, trajectory=None)
        self.logfile.write(logo())
        self.logfile.flush()
        self.atoms.center()

        # Read Config File if it exists
        self.c = copy.deepcopy(DEFAULT_CONFIG)
        self.optimizer = optimizer
        if config_file:
            self.set_config(config_file)
        self._state_defaults()

        self.logtxt(f'Current Temp : {self.c["temp"]}')
        # Setup Temperature
        if self.c["max_temp"] is None:
            self.c["max_temp"] = 1.0 / ((1.0 / self.c["temp"]) / 1.5)
        else:
            self.c["max_temp"] = max([self.c["max_temp"], self.c["temp"]])
        self.logtxt(f'Setting Max Temp to {self.c["max_temp"]}')

        if self.c["min_temp"] is None:
            self.c["min_temp"] = 1.0 / ((1.0 / self.c["temp"]) * 1.5)
        else:
            self.c["min_temp"] = min([self.c["min_temp"], self.c["temp"]])
        self.logtxt(f'Setting Min Temp to {self.c["min_temp"]}')

        # Some file names and folders are hardcoded
        self.status_file = "current_status.pkl"
        self.opt_folder = "opt_folder"

        # One seeded random stream for the whole search (shared with all modifiers)
        seed_seq = np.random.SeedSequence(self.c["seed"])
        self.c["seed"] = seed_seq.entropy
        self.rng = np.random.default_rng(seed_seq)
        self._mod_rng_states = {}
        self.logtxt(f'Random seed: {self.c["seed"]}')

        self.policy = make_policy(self.c["modifier_policy"], self.c["modifier_policy_params"])
        if self.c["modifier_policy"] in EXPERIMENTAL:
            self.logtxt(f'Warning: modifier_policy "{self.c["modifier_policy"]}" is experimental')
        self.structure_modifiers = {}  # Setup empty class to add structure modifiers
        self.vib_correction = {}  # Setup empty class to add specific corrections
        self.remove_gas_inst = []

        # Print the chemical potential for different elements
        if self.c["chemical_potential"]:
            self.mu = self.c["chemical_potential"]
            for k, v in self.mu.items():
                self.logtxt(f"Chemical potential of {k} is {v}")
        else:
            raise RuntimeError("No chemical potential was provided")

        loaded = False
        if restart:
            if os.path.exists(self.status_file):
                loaded = self._load_checkpoint(self.status_file)
            else:
                self.logtxt("Cannot restart since current_status.pkl file is missing !")

        if loaded and self.c.get("policy_state"):
            if self.c["policy_state"].get("name") == self.policy.name:
                self.policy.load_state_dict(self.c["policy_state"])
            else:
                self.logtxt(
                    f'Checkpoint holds modifier policy "{self.c["policy_state"].get("name")}", '
                    f'starting "{self.policy.name}" without history'
                )
        n_traj = self.c["n_traj"] if loaded else None  # None: never truncate
        n_lm = self.c["n_lm"] if loaded else None
        self.lm_trajectory = self._open_traj("local_minima.traj", atoms, n_lm)
        self.traj = self._open_traj(trajectory, atoms, n_traj)
        # Archive of relaxed minima + indexed graph fingerprints (visited-structure filter)
        self.archive = MinimaArchive(
            "minima",
            self._make_graph,
            {
                "max_bond": self.c["max_bond"],
                "max_bond_ratio": self.c["max_bond_ratio"],
                "method": self.c["graph_method"],
                "depth": self.c["graph_depth"],
                "check_graphs": self.c["check_graphs"],
            },
            geometry=self.c["geometry"],
            n_records=self.c["n_archive"] if loaded else None,
            n_structures=self.c["n_struct"] if loaded else None,
        )
        self._sync_archive_counts()
        self.network = self._open_network(self.c["network"])

        if loaded:
            self.logtxt(f'Starting a clean restart from {self.c["nsteps"]+1}')
            self.logtxt(f'Best F: {self.c["fe_min"]:.2f}')
            self.logtxt(f"Current best structure is {self.atoms}")
        else:
            self.initialize()
        if self.c["modifiers"]:
            self.add_modifiers_from_config(self.c["modifiers"], self.c["selections"])

    def add_modifiers_from_config(self, config, selections=None):
        """Add every modifier of a configuration (YAML file name or dict, see :mod:`gg.config`).

        ``config`` is either a full configuration (with a ``modifiers:`` mapping and optional
        ``selections:`` / ``graph:``) or directly the mapping ``name -> modifier spec``.
        """
        from gg.config import build_modifiers, load_config  # pylint: disable=import-outside-toplevel

        if isinstance(config, str) and not os.path.isabs(config) and not os.path.exists(config):
            config = os.path.join(getattr(self, "_config_dir", os.getcwd()), config)  # next to input.yaml
        base_dir = os.path.dirname(os.path.abspath(config)) if isinstance(config, str) else \
            getattr(self, "_config_dir", None)
        cfg = load_config(config)
        if "modifiers" not in cfg:
            cfg = {"modifiers": cfg}
        for name, instance in build_modifiers(cfg, named=selections, base_dir=base_dir).items():
            self.add_modifier(instance, name)
            self.logtxt(f"Added modifier '{name}' ({type(instance).__name__}) from configuration")

    # ------------------------------------------------------------------ state / restart
    def _state_defaults(self):
        self.c.update(
            {
                "acc_hist": [],  # 0/1 history of Metropolis decisions (temperature control)
                "energy": None,
                "fe": None,  # total grand potential of the current structure (eV)
                "fe_min": None,
                "no_impr_step": 0,
                "nsteps": 0,
                "mod_weights": {},
                "opt_on": -1,  # >=0 while a relaxation is running
                "n_archive": None,  # records / structures of minima.jsonl|traj at the checkpoint
                "n_struct": None,
                "n_failed": 0,
                "failures": [],  # last diagnostics of failed/unconverged relaxations
                "n_traj": 0,
                "n_lm": 0,
                "n_evals": 0,  # force evaluations spent in relaxations (steps + 1 each)
                "n_relax": 0,  # relaxations sent to the calculator (failed ones included)
                "n_prefiltered": 0,  # proposals discarded before relaxation by the visited filter
                "policy_state": None,  # modifier policy statistics / bandit state
                "n_restarts": 0,  # stagnation restarts performed
                "last_restart": 0,  # nsteps of the last restart
                "n_boosted": 0,  # temperature boosts applied by the stagnation trigger
                "n_perturbed": 0,  # steps run with stagnation-scaled rattle (stagnation.rattle_scale)
                "net_state": None,  # network state id of the walker's current structure
            }
        )

    # ------------------------------------------------------------------ network recording
    def _open_network(self, spec):
        """Open the shared :class:`gg.network.Network` (``network`` config), or None."""
        if not spec:
            return None
        from gg.graph import ConnectivityPolicy  # pylint: disable=import-outside-toplevel
        from gg.network import Network  # pylint: disable=import-outside-toplevel

        spec = {"database": spec} if isinstance(spec, str) else dict(spec)
        self._net_run = str(spec.get("run", f"gcbh-{self.c['seed']}"))
        self._net_walker = str(spec.get("walker", "0"))
        policy = ConnectivityPolicy(self.c["max_bond_ratio"], self.c["max_bond"])
        net = Network(spec["database"], policy=policy, equivalence=spec.get("equivalence"))
        net.run_record(self._net_run, "gcbh", config={k: self.c[k] for k in ("seed", "max_bond", "max_bond_ratio",
                                                                              "chemical_potential")})
        return net

    def _net_key(self, what) -> str:
        return f"{self._net_run}:{self._net_walker}:{self.c['nsteps']}:{what}"

    def _net_parent(self):
        if self.c.get("net_state") is None:
            self.c["net_state"], _, _ = self.network.add_structure(self.atoms, "minimum", self._net_run, self._net_walker)
        return self.c["net_state"]

    def _net_provenance(self, modifier_name) -> dict:
        prov = getattr(self.structure_modifiers.get(modifier_name), "last_proposal", None) or {}
        return {"rule": modifier_name, "rule_hash": prov.get("rule_hash"), "match": prov.get("match"),
                "trace": prov.get("trace")}

    def _net_initial(self, atoms, energy):
        if self.network is None:
            return
        sid, _, _ = self.network.add_structure(atoms, "minimum" if energy is not None else "initial",
                                               self._net_run, self._net_walker)
        key = self._net_key("initial")
        if energy is not None and not self.network.has_event(key):
            self.network.add_evaluation(sid, energy, type(self.calc).__name__, run=self._net_run)
        self.network.add_event("discovery", key=key, product=sid, energy=energy, run=self._net_run,
                               walker=self._net_walker, step=self.c["nsteps"], message="initial structure")
        self.c["net_state"] = sid

    def _net_proposal(self, modifier_name, candidate, product=None, energy=None, omega=None, accepted=None,
                      status=None, message=None, what="step", n_force_calls=None):
        """Record one proposal outcome; returns the record (or None without a network)."""
        if self.network is None:
            return None
        parent = self._net_parent()
        rec = self.network.record_transformation(
            parent, candidate, product, energy=energy, calculator=type(self.calc).__name__, relax_status=status,
            accepted=accepted, omega=omega, run=self._net_run, walker=self._net_walker, step=self.c["nsteps"],
            key=self._net_key(what), message=message, n_force_calls=n_force_calls,
            cost={"force_evaluations": n_force_calls}, **self._net_provenance(modifier_name))
        if accepted and rec.get("product") is not None:
            self.c["net_state"] = rec["product"]
        return rec

    def _sync_archive_counts(self):
        self.c["n_archive"], self.c["n_struct"] = len(self.archive), self.archive.n_structures

    def _archive_add(self, atoms, kind="minimum", **meta):
        record = self.archive.add(
            atoms, kind=kind, step=self.c["nsteps"], seed=self.c["seed"],
            calculator=type(self.calc).__name__, gg=__version__, evals=self.c["n_evals"], **meta,
        )
        self._sync_archive_counts()
        return record

    def _open_traj(self, path, atoms, n_keep):
        if os.path.exists(path):
            if n_keep is not None:
                _truncate_traj(path, n_keep)
            return Trajectory(path, "a", atoms)
        return Trajectory(path, "w", atoms)

    def set_config(self, config_file: str):
        """
        Args:
            config_file (str): yaml file of key inputs
        """
        self._config_dir = os.path.dirname(os.path.abspath(config_file))
        with open(config_file, "r", encoding="utf-8") as f:
            input_config = yaml.safe_load(f) or {}
        for key in set(input_config) & set(STATE_KEYS) - {"temp", "seed"}:
            raise RuntimeError(f"'{key}' is run state, not a configuration option")
        # whole-configuration check before anything is generated or relaxed (gg.validate)
        report = validate_run_config(input_config, base_dir=self._config_dir)
        for issue in report.warnings:
            self.logtxt(f"Warning: {config_file}: {issue.path}: {issue.message}")
        report.raise_for_errors(config_file)
        self.c.update(input_config)

    def todict(self) -> dict:
        description = {
            "type": "optimization",
            "optimizer": self.__class__.__name__,
        }
        return description

    def dump(self, filename: str = None):
        """Atomically write the complete restart state (counters, archive, RNG, weights, atoms)."""
        filename = filename or self.status_file
        for key, value in self.structure_modifiers.items():
            self.c["mod_weights"][key] = value.weight
        self.c["policy_state"] = self.policy.state_dict()
        payload = {
            "version": CHECKPOINT_VERSION,
            "state": {k: self.c[k] for k in STATE_KEYS},
            "rng": self.rng.bit_generator.state,
            "mod_rng": {
                k: m.rng.bit_generator.state
                for k, m in self.structure_modifiers.items()
                if getattr(m, "seed", None) is not None
            },
            "atoms": self.atoms.copy(),
        }
        tmp = f"{filename}.tmp"
        with open(tmp, "wb") as file:
            pickle.dump(payload, file, protocol=pickle.HIGHEST_PROTOCOL)
            file.flush()
            os.fsync(file.fileno())
        os.replace(tmp, filename)  # readers see the old or the new checkpoint, never half of one

    def _load_checkpoint(self, filename: str) -> bool:
        """Restore state from ``filename``; False if the checkpoint predates initialization.

        Only checkpoints written by gg 0.3 or later (versioned, with the minima archive) can be
        restored; older ones raise ``RuntimeError``."""
        with open(filename, "rb") as file:
            payload = pickle.load(file)
        if "version" not in payload or payload.get("state", {}).get("n_archive") is None:
            raise RuntimeError(
                f"{filename} was written by gg < 0.3 (before the minima archive); restarting such "
                "runs is no longer supported. Start a new run, or finish this one with gg 0.5."
            )
        state = {k: v for k, v in payload["state"].items() if k in STATE_KEYS}
        self.atoms = payload["atoms"]
        self.atoms.calc = self.calc
        self.rng.bit_generator.state = payload["rng"]
        self._mod_rng_states = payload.get("mod_rng", {})
        state = {k: v for k, v in state.items() if v is not None or k in ("energy", "fe", "fe_min")}
        if state.get("seed") is None:
            state.pop("seed", None)
        self.c.update(state)
        self.c["temp"] = min(max(self.c["temp"], self.c["min_temp"]), self.c["max_temp"])
        if any(self.c[k] is None for k in ("energy", "fe", "fe_min")):
            return False
        for key, value in self.c["mod_weights"].items():
            self.logtxt(f"{key} weight = {value:.2f}")
        return True

    def logtxt(
        self,
        msg="",
    ):
        """Dump txt into logfile
        Args:
            msg (str, optional): The message to dump. Defaults to "".
        """
        real_message = f"{msg.strip()} \n"
        self.logfile.write(real_message)
        self.logfile.flush()
        return

    def add_modifier(self, instance, name: str):
        """
        Args:
            instance (Modifier): Instance of a ParentModifier or a child
            name (str): Name for the instance/modifier
        """
        if name in self.structure_modifiers:
            raise RuntimeError(f"Structure modifier {name} exists already!\n")
        self.structure_modifiers[name] = instance
        if hasattr(instance, "set_rng"):
            instance.set_rng(self.rng)
        if name in self._mod_rng_states:
            instance.rng.bit_generator.state = self._mod_rng_states[name]
        if name in self.c["mod_weights"]:
            self.structure_modifiers[name].weight = self.c["mod_weights"][name]
        return

    def select_modifier(self, exclude=()) -> str:
        """
        Args:
            exclude: modifiers that already failed to propose a structure in this step. Only
            learning policies (``policy.excludes_unavailable``) honour it: a deterministic
            selector would otherwise ask the same unavailable modifier (e.g. ``Remove`` on a
            clean surface) forever. The historical policies ignore it, which keeps their
            random stream unchanged.
        Returns:
            str: modifier name chosen by the modifier policy
        """
        modifier_names = list(self.structure_modifiers.keys())
        if not modifier_names:
            raise RuntimeError("No structure modifiers were added")
        modifier_weights = [self.structure_modifiers[key].weight for key in modifier_names]
        if exclude and self.policy.excludes_unavailable:
            keep = [i for i, k in enumerate(modifier_names) if k not in exclude]
            if keep:  # everything failed once: start over
                modifier_names = [modifier_names[i] for i in keep]
                modifier_weights = [modifier_weights[i] for i in keep]
        if self.policy.uses_context:
            self._sel_context = self._context()  # the context the choice was made in
            return self.policy.select(modifier_names, modifier_weights, self.rng, self._sel_context)
        return self.policy.select(modifier_names, modifier_weights, self.rng)

    def _context(self) -> str:
        """Interpretable context of the current structure for contextual policies: number of
        adsorbate/reservoir atoms (bucketed by 2, capped) and whether the search has stagnated
        (>= 5 steps without a new best)."""
        subs = self.c["substrate_elements"]
        n_ads = sum(
            1 for sym in self.atoms.get_chemical_symbols()
            if (sym not in subs if subs else sym in self.mu)
        )
        return f"n{min(n_ads // 2, 4)}|{'stuck' if self.c['no_impr_step'] >= 5 else 'ok'}"

    def add_vib_correction(self, instance, name: str):
        """
        Args:
            instance (Modifier): Instance of a ParentModifier or a child
            name (str): Name for the instance/modifier
        """
        if name in self.vib_correction:
            raise RuntimeError(f"Correction: {name} exists already!\n")

        previous_correction = 0
        if self.c["vib_correction"]:
            previous_correction = self.get_vib_correction(self.atoms)
        self.vib_correction[name] = instance

        # Update fe (total grand potential)
        if self.c["vib_correction"]:
            self.logtxt(f"Updating F according to {name}")
            total_correction = self.get_vib_correction(self.atoms)
            self.c["fe"] += total_correction - previous_correction
            self.logtxt(f'Updated F after {name}: {self.c["fe"]:.6f}')
            self.c["fe_min"] = self.c["fe"]
        return

    def update_modifier_weights(self, name: str, action: str):
        """
        Args:
            name (str): _description_
            action (str): _description_
        """
        if name not in self.structure_modifiers:
            raise RuntimeError(f"operator name {name} not recognized")
        action = action.split()[0][0]

        if action not in ["i", "d", "r"]:
            raise RuntimeError("action must be 'increase', 'decrease' or 'rest'")

        elif action == "r":
            og_weight = self.structure_modifiers[name].og_weight
            self.structure_modifiers[name].weight = og_weight
            self.logtxt(
                f"Modifier {name} weight is reset to original weight : {og_weight:.2f}"
            )

        elif action == "i":
            og_weight = self.structure_modifiers[name].og_weight
            self.structure_modifiers[name].weight = min(
                [
                    og_weight * 2,
                    self.structure_modifiers[name].weight * 1.05,
                ]
            )

        elif action == "d":
            og_weight = self.structure_modifiers[name].og_weight
            self.structure_modifiers[name].weight = max(
                [
                    og_weight / 2.0,
                    self.structure_modifiers[name].weight / 1.05,
                ]
            )

        for key, value in self.structure_modifiers.items():
            self.logtxt(f"{key} weight = {value.weight:.2f}")
        return

    def get_ref_potential(self, atoms: Atoms):
        """
        Args:
            atoms (ase.Atoms):
        Returns:
            float: ``sum_s n_s mu_s``, the reservoir term subtracted from the energy
        Raises:
            gg.reference.ReferenceError: if the composition is not representable by the reservoirs
        """
        if self.mu:
            formula = atoms.get_chemical_formula()
            ref_coeff = get_ref_coeff(
                self.mu, formula, fixed_elements=self.c["substrate_elements"]
            )
            ref_sum = sum(ref_coeff[key] * value for key, value in self.mu.items())
            self.logtxt(f"{formula} =" + "".join(f" {v:+.2f} {k} " for k, v in ref_coeff.items()))
            return ref_sum
        else:
            return 0

    def grand_potential(self, atoms: Atoms, energy: float) -> float:
        """Total grand potential ``E - sum n mu (+ vib. correction)`` in eV."""
        fn = energy - self.get_ref_potential(atoms)
        if self.c["vib_correction"]:
            fn += self.get_vib_correction(atoms)
        return float(fn)

    def get_vib_correction(self, atoms: Atoms):
        """
        Args:
            atoms (ase.Atoms):
        Returns:
            float: total correction to add
        """
        if self.c["vib_correction"]:
            if len(self.vib_correction) > 0:
                corr_sum = 0
                a = atoms.copy()
                correction_terms = []
                for key, value in self.vib_correction.items():
                    try:
                        ind_to_remove = value.get_ind_to_remove_list(a)
                    except NoReasonableStructureFound:
                        continue
                    else:
                        flattened_list = set(
                            [item for sublist in ind_to_remove for item in sublist]
                        )
                        n = len(ind_to_remove)
                        corr_value = value.weight
                        corr_sum += n * corr_value
                        self.logtxt(f"Adding correction {key}:{n}*{corr_value}")
                        correction_terms.append(f"{key}:{n}*{corr_value:.6f}")
                        del a[[int(i) for i in flattened_list]]
                if correction_terms:
                    self.logtxt(
                        f'Vibration correction results: {"; ".join(correction_terms)} => total {corr_sum:.6f} eV'
                    )
                else:
                    self.logtxt("Vibration correction results: no correction terms found")
                return corr_sum
            else:
                self.logtxt("Vibration correction results: no correction modifiers added")
                return 0
        else:
            return 0

    def adjust_temp(self, int_accept: int):
        """Start adjusting the optimization temperature beyond max_history
        Args:
            int_accept (int): 0 or 1
        """
        self.c["acc_hist"].append(int_accept)
        if len(self.c["acc_hist"]) > self.c["max_history"]:
            self.c["acc_hist"].pop(0)
            if self.c["adapt_temp"]:
                _balance = sum(self.c["acc_hist"]) / float(self.c["max_history"])
                if _balance > 2.0 * (1 - _balance):
                    self.c["temp"] = self.c["temp"] / 1.03
                elif _balance < 0.5 * (1 - _balance):
                    self.c["temp"] = self.c["temp"] * 1.03

        if self.c["temp"] < self.c["min_temp"]:
            self.c["temp"] = self.c["min_temp"]
        elif self.c["temp"] > self.c["max_temp"]:
            self.c["temp"] = self.c["max_temp"]
        self.logtxt(f'Current Temp: {self.c["temp"]}')
        return

    def move(self, name: str) -> Atoms:
        """Move atoms by a random modifier."""
        atoms = self.atoms
        atoms.wrap()
        self.logtxt(f"Modifier '{name}' formula {atoms.get_chemical_formula()}")
        atoms = self.structure_modifiers[name].get_modified_atoms(atoms)
        atoms.wrap()
        atoms.center()
        atoms = sort_atoms(atoms)
        return atoms

    def _write_minimum(self, atoms: Atoms, energy: float, accepted: bool):
        """Append to gcbh.traj (every relaxed minimum) and local_minima.traj (accepted ones)."""
        self.traj.write(atoms, energy=energy)
        self.c["n_traj"] += 1
        if accepted:
            self.lm_trajectory.write(atoms, energy=energy, accept=1)
            self.c["n_lm"] += 1

    def initialize(self):
        """Initialize Atoms"""
        if not self.c["initialize"]:
            self.logtxt(
                "Warning!!! Skipping initialization, I hope you know what you are doing"
            )
            self.c["fe"] = float("inf")
            self.c["fe_min"] = self.c["fe"]
            self.c["energy"] = 0
            self.c["nsteps"] += 1
            self._archive_add(self.atoms, kind="initial", energy=None, omega=None, accepted=True)
            self._net_initial(self.atoms, None)
            self.traj.write(self.atoms, energy=0)
            self.lm_trajectory.write(self.atoms, energy=0, accept=1)
            self.c["n_traj"] += 1
            self.c["n_lm"] += 1
            self.dump(self.status_file)
            return

        self.get_ref_potential(self.atoms)  # fail early on an inconsistent reservoir definition
        self.c["opt_on"] = 0
        result = self._relax(self.atoms)
        if not result.ok:
            raise RuntimeError(
                f"The initial optimization failed ({result.status}): {result.message}; check logs"
            )
        self.atoms, en = result.atoms, result.energy
        self.c["energy"] = en
        self.c["fe"] = self.grand_potential(self.atoms, en)
        self.c["fe_min"] = self.c["fe"]
        self.c["opt_on"] = -1
        self.c["nsteps"] += 1
        formula = self.atoms.get_chemical_formula()
        self._archive_add(
            self.atoms, kind="initial", energy=en, omega=self.c["fe"], accepted=True,
            folder=os.path.join(self.opt_folder, "opt_0"),
        )
        self._net_initial(self.atoms, en)
        self.traj.write(self.atoms, energy=en)
        self.lm_trajectory.write(self.atoms, energy=en, accept=1)
        self.c["n_traj"] += 1
        self.c["n_lm"] += 1
        self.dump(self.status_file)
        self.logtxt(
            f'Atoms: {formula} E(initial): {en:.2f} F(initial) {self._fmt_f(self.c["fe"], self.atoms)}'
        )

    def _normalize_by_area(self, value: float, atoms: Atoms) -> float:
        """Normalize thermodynamic quantity by area (reporting only)."""
        if self.c["area"]:
            return value / get_area(atoms)
        return value

    def _fmt_f(self, value: float, atoms: Atoms) -> str:
        """Total grand potential for the log; with ``area: true`` also per area."""
        if self.c["area"]:
            return f"{value:.4f} eV ({self._normalize_by_area(value, atoms):.5f} eV/A^2)"
        return f"{value:.2f}"

    def run(self, steps: int = 4000, maximum_trial: int = 30):
        """
        Args:
            steps (int): Number of steps to run
            Defaults to 4000

            maximum_trial (int): Number of failed modification steps before terminating.
            Defaults to 30
        """
        self.logtxt("Intitial Weights:")
        for key, value in self.structure_modifiers.items():
            self.logtxt(f"{key} weight = {value.weight:.2f}")

        for step in range(steps):
            if self.c["no_impr_step"] >= self.c["stop_steps"]:
                self.logtxt(
                    f'The best solution has not improved after {self.c["no_impr_step"]} steps'
                )
                break
            self._maybe_restart()
            self._scale_perturbation()
            self.logtxt(
                f"{step}-------------------------------------------------------"
            )

            self.logtxt(
                f'{get_current_time()}:  Starting Basin-Hopping Step {self.c["nsteps"]}'
            )

            unavailable = set()
            for trials in range(maximum_trial):
                modifier_name = self.select_modifier(unavailable)
                try:
                    newatoms = self.move(modifier_name)
                except (
                    NoReasonableStructureFound
                ) as emsg:  # emsg stands for error message
                    self.logtxt(
                        f"{modifier_name} did not find a good structure because {emsg} {type(emsg)}"
                    )
                    self._net_proposal(modifier_name, None, message=str(emsg)[:500], what=f"fail{trials}")
                    unavailable.add(modifier_name)
                    continue

                try:
                    self.get_ref_potential(newatoms)
                except ReferenceError as emsg:
                    self.logtxt(f"{modifier_name} proposed an unrepresentable composition: {emsg}")
                    self._net_proposal(modifier_name, None, message=f"unrepresentable composition: {emsg}"[:500],
                                       what=f"fail{trials}")
                    unavailable.add(modifier_name)
                    continue

                # Proposal filter: skip candidates whose graph equals a previously RELAXED one.
                # Geometric moves (Rattle, Translate) keep the graph and opt out via graph_filter.
                proposal_graph = proposal = None
                if self.c["check_graphs"]:
                    proposal_graph, proposal = self._make_graph(newatoms), newatoms.copy()
                    if getattr(
                        self.structure_modifiers[modifier_name], "graph_filter", True
                    ) and not self._is_new(proposal_graph, atoms=newatoms):
                        self.logtxt("Atoms object visited previously")
                        self._net_proposal(modifier_name, newatoms, status="skipped_visited", what=f"visited{trials}")
                        self.c["n_prefiltered"] += 1
                        unavailable.add(modifier_name)
                        continue

                self.logtxt(f"One structure found with modifier {modifier_name}")
                candidate = newatoms.copy() if self.network is not None else None
                self._net_candidate = candidate
                self.c["opt_on"] = self.c["nsteps"]
                t_relax = perf_counter()
                result = self._relax(newatoms)
                self._last_relax = (1 + (result.nsteps or 0), perf_counter() - t_relax)
                self.c["n_evals"] += self._last_relax[0]
                self.c["n_relax"] += 1
                if not result.ok:
                    self._record_failure(modifier_name, result)
                    self._net_proposal(modifier_name, candidate, status=result.status, message=result.message,
                                       n_force_calls=self._last_relax[0])
                    self.policy.update(
                        modifier_name,
                        Outcome(status=result.status, n_evals=self._last_relax[0], wall_time=self._last_relax[1]),
                        context=getattr(self, "_sel_context", None),
                    )
                    self.c["opt_on"] = -1
                    self.c["nsteps"] += 1
                    self.dump(self.status_file)
                    continue

                self.logtxt(f"Optimization Done with E = {result.energy:.2f}")
                self.accepting_new_structures(
                    result.atoms, modifier_name, result.energy, proposal=proposal, proposal_graph=proposal_graph
                )
                self.c["opt_on"] = -1  # switch off the optimization status
                self.c["nsteps"] += 1
                self.dump(self.status_file)  # one atomic checkpoint per completed step
                break
            else:
                self.logtxt(
                    f"Program does not find a good structure after {trials+1} tests"
                )
                raise RuntimeError(
                    f"Program does not find a good structure after {trials+1} tests"
                )

    def _maybe_restart(self):
        """Stagnation handling (``stagnation`` config): jump to a different low-Omega minimum.

        This is a heuristic search move, not a sampling move: it breaks detailed balance on
        purpose. Candidates are the ``pool`` lowest-Omega relaxed minima of the archive whose
        sorted-distance descriptor differs from the current structure by more than
        ``min_distance`` (a different composition always qualifies); one is drawn uniformly."""
        cfg = self.c["stagnation"]
        if not cfg or self.c["no_impr_step"] < cfg.get("steps", 15):
            return
        if self.c["nsteps"] - self.c["last_restart"] < cfg.get("steps", 15):
            return
        if not cfg.get("restart", True):  # trigger only: temperature boost without changing the structure
            self.c["last_restart"] = self.c["nsteps"]
            if cfg.get("temp_boost", 1.0) != 1.0:
                self.c["temp"] = min(self.c["temp"] * cfg["temp_boost"], self.c["max_temp"])
                self.c["n_boosted"] += 1
            return
        from gg.descriptors import sorted_distance_descriptor, sorted_distance_metric

        here = sorted_distance_descriptor(self.atoms, 4.0)
        recs = [r for r in self.archive.records if r.get("omega") is not None and r.get("kind") != "candidate"]
        recs.sort(key=lambda r: r["omega"])
        far = []
        for r in recs[: cfg.get("pool", 8)]:
            other = self.archive.read_structure(r["structure"])
            if sorted_distance_metric(here, sorted_distance_descriptor(other, 4.0)) > cfg.get("min_distance", 0.3):
                far.append(r)
        self.c["last_restart"] = self.c["nsteps"]
        if not far:
            return
        r = far[int(self.rng.integers(len(far)))]
        new = self.archive.read_structure(r["structure"])
        new.calc = self.calc
        self.atoms = new
        self.c["net_state"] = None  # resolved lazily in the network
        self.c["fe"], self.c["energy"] = r["omega"], r["energy"]
        self.c["n_restarts"] += 1
        self.logtxt(f'Stagnation restart {self.c["n_restarts"]}: Omega {r["omega"]:.4f} ({r["formula"]})')
        if cfg.get("temp_boost", 1.0) != 1.0:
            self.c["temp"] = min(self.c["temp"] * cfg["temp_boost"], self.c["max_temp"])
            self.c["n_boosted"] += 1

    def _scale_perturbation(self):
        """``stagnation.rattle_scale``: stronger rattling while the search is stagnating."""
        cfg = self.c["stagnation"]
        if not cfg or float(cfg.get("rattle_scale", 1.0)) == 1.0:
            return
        stagnating = self.c["no_impr_step"] >= cfg.get("steps", 15)
        for mod in self.structure_modifiers.values():
            if hasattr(mod, "stdev"):
                if not hasattr(mod, "_stdev0"):
                    mod._stdev0 = mod.stdev
                mod.stdev = mod._stdev0 * (float(cfg["rattle_scale"]) if stagnating else 1.0)
        self.c["n_perturbed"] += int(stagnating)

    def _record_failure(self, modifier_name: str, result: OptResult):
        """Keep diagnostics of a rejected relaxation; it never touches the archives or graphs."""
        self.c["n_failed"] += 1
        self.c["failures"] = (
            self.c["failures"]
            + [
                {
                    "step": self.c["nsteps"],
                    "modifier": modifier_name,
                    "status": result.status,
                    "message": result.message,
                    "formula": result.atoms.get_chemical_formula(),
                }
            ]
        )[-100:]
        self.logtxt(
            f'Relaxation {result.status} at step {self.c["nsteps"]} ({modifier_name}): {result.message}'
        )

    def accepting_new_structures(
        self, newatoms: Atoms, modifier_name: str, en, proposal: Atoms = None, proposal_graph=None
    ):
        """Metropolis step on the TOTAL grand potential of a successfully relaxed structure.

        The minimum (and the proposal it came from) is archived whatever the decision, so the
        visited-structure filter knows it; only successful relaxations ever get here."""
        assert newatoms is not None and en is not None
        fn = self.grand_potential(newatoms, en)  # Free_energy_new (eV, total)
        delta = fn - self.c["fe"]

        if delta < 0:
            accept = True
            modifier_weight_action = "increase"
        # Check Probability for acceptance
        elif self.rng.uniform() < metropolis_probability(delta, self.c["temp"]):
            accept = True
            modifier_weight_action = "decrease"
        else:
            accept = False
            modifier_weight_action = "decrease"

        relaxed = newatoms
        n = len(newatoms)
        if self.remove_gas_inst:
            newatoms = self.identify_and_delete_gas(newatoms.copy())
            if n > len(newatoms):
                accept = False
                modifier_weight_action = "decrease"

        if self.policy.learns_weights:
            self.update_modifier_weights(name=modifier_name, action=modifier_weight_action)

        old = self._fmt_f(self.c["fe"], self.atoms)
        if accept:
            int_accept = 1
            self.logtxt(
                f'Accepted, F(old)={old} F(new)={self._fmt_f(fn, newatoms)} dF={delta:.4f} eV at step {self.c["nsteps"]}'
            )
            self.atoms = newatoms
            self.c["energy"] = en
            self.c["fe"] = fn
        else:
            int_accept = 0
            self.logtxt(
                f'Rejected, F(old)={old} F(new)={self._fmt_f(fn, newatoms)} dF={delta:.4f} eV at step {self.c["nsteps"]}'
            )
        record = self._archive_add(
            relaxed, energy=en, omega=fn, accepted=accept, modifier=modifier_name, proposal=proposal,
            proposal_graph=proposal_graph, folder=os.path.join(self.opt_folder, f'opt_{self.c["nsteps"]}'),
        )
        self._write_minimum(relaxed, en, accept)
        if self.network is not None:
            cand = getattr(self, "_net_candidate", None)
            self._net_proposal(modifier_name, cand if cand is not None else proposal, relaxed, energy=en, omega=fn,
                               accepted=accept, status="converged",
                               n_force_calls=getattr(self, "_last_relax", (None,))[0])
            if accept and self.atoms is not relaxed:  # gas removed: the walker continues elsewhere
                self.c["net_state"] = None

        self.adjust_temp(int_accept)

        # update the best result for this basin-hopping
        improved_best = self.c["fe"] < self.c["fe_min"]
        if improved_best:
            self.c["fe_min"] = self.c["fe"]
            self.c["no_impr_step"] = 0
        else:
            self.c["no_impr_step"] += 1

        n_evals, wall = getattr(self, "_last_relax", (1, 0.0))
        self.policy.update(
            modifier_name,
            Outcome(
                "converged", delta, accept, bool(record.get("new_minimum", True)), improved_best, n_evals, wall,
                novelty=float(record.get("novelty", 0.0)),
            ),
            context=getattr(self, "_sel_context", None),
        )

        self.logtxt("-------------------------------------------------------")

    # ------------------------------------------------------------------ relaxation
    def _reject_touching_atoms(self, atoms: Atoms) -> bool:
        """Return True if atoms are touching and log the rejection."""

        if check_contact(atoms, error=self.c["check_contact_error"]):
            self.logtxt(
                f'{get_current_time()}: Atoms touching after optimization at step {self.c["nsteps"]}. Rejecting structure.'
            )
            return True
        return False

    def _relax(self, atoms: Atoms) -> OptResult:
        """Run ``self.optimize`` and return a validated :class:`OptResult`.

        Accepts the legacy ``(atoms, energy)`` return of user subclasses (sentinel energies
        such as +-1e6 are treated as failures).
        """
        try:
            ret = self.optimize(atoms)
        except Exception as exc:  # pylint: disable=broad-except
            ret = OptResult(atoms, None, "failed", f"{type(exc).__name__}: {exc}")
        if not isinstance(ret, OptResult):
            out, en = ret
            bad = en is None or not np.isfinite(en) or abs(en) >= 1e5
            ret = OptResult(out, None if bad else float(en), "failed" if bad else "converged",
                            "legacy optimize() returned a sentinel/invalid energy" if bad else "")
        if ret.status == "converged" and not ret.ok:
            ret.status, ret.message = "invalid", ret.message or "non-finite energy"
        return ret

    def _begin_opt_dir(self) -> str:
        """Fresh calculation directory ``opt_folder/opt_<step>``. A directory left by an
        earlier (interrupted) attempt is moved aside as ``opt_<step>.prev<k>``, never reused
        or overwritten, so stale files cannot be mistaken for results of this step."""
        subdir = os.path.join(os.getcwd(), self.opt_folder, f'opt_{self.c["nsteps"]}')
        if os.path.isdir(subdir) and os.listdir(subdir):
            k = 1
            while os.path.exists(f"{subdir}.prev{k}"):
                k += 1
            os.rename(subdir, f"{subdir}.prev{k}")
        os.makedirs(subdir, exist_ok=True)
        return subdir

    def _write_vasp(self, atoms: Atoms, path: str):
        """VASP-format copy of a structure; needs a cell, so it is best effort (the lossless
        copy is final.traj)."""
        try:
            atoms.write(path, format="vasp")
        except Exception as exc:  # pylint: disable=broad-except
            self.logtxt(f"Could not write {path}: {exc}")

    def _finalize(
        self, subdir: str, atoms: Atoms, energy, converged, message="", nsteps=None, fmax=None, in_hash=None
    ) -> OptResult:
        """Validate a finished calculation, write ``gg_status.json`` (+ CONTCAR/final.traj only
        for valid, converged results) and return the outcome."""
        status = "converged"
        if not converged:
            status = "not_converged"
        elif energy is None or not np.isfinite(energy):
            status, message = "invalid", f"non-finite energy {energy}"
        elif not np.all(np.isfinite(atoms.get_positions())):
            status, message = "invalid", "non-finite positions"
        elif self._reject_touching_atoms(atoms):
            status, message = "invalid", "atoms touching after optimization"
        result = OptResult(
            atoms, float(energy) if status == "converged" else None, status, message, nsteps, fmax,
            None if energy is None else float(energy),
        )
        record = {
            "status": status, "message": message, "energy": result.energy, "last_energy": result.raw_energy,
            "fmax": fmax, "nsteps": nsteps, "step": self.c["nsteps"], "input_hash": in_hash,
            "time": get_current_time(),
        }
        if status == "converged":
            self._write_vasp(atoms, os.path.join(subdir, "CONTCAR"))
            final = pack(atoms.copy())  # ids and custom arrays survive the .traj file
            final.calc = SinglePointCalculator(final, energy=result.energy)
            final.write(os.path.join(subdir, "final.traj"))
        else:  # diagnostics only, deliberately not named CONTCAR
            self._write_vasp(atoms, os.path.join(subdir, "CONTCAR_failed"))
        with open(os.path.join(subdir, STATUS_FILE_NAME), "w", encoding="utf-8") as f:
            json.dump(record, f, indent=2)
        return result

    def optimize(self, atoms: Atoms) -> OptResult:
        """Relax ``atoms`` and report an explicit outcome (see :class:`OptResult`)."""
        if atoms.calc is None:
            atoms.calc = self.calc

        self.logtxt(
            f'{get_current_time()}: Begin structure optimization routine at step {self.c["nsteps"]}'
        )
        subdir = self._begin_opt_dir()
        in_hash = _input_hash(atoms)
        topdir = os.getcwd()
        os.chdir(subdir)
        try:
            if self.c["vasp_opt"]:
                # the calculator relaxes internally; its own convergence handling applies
                en = atoms.get_potential_energy()
                result = self._finalize(subdir, atoms, en, True, "relaxation delegated to calculator", None, None, in_hash)
            else:
                self._write_vasp(atoms, "POSCAR")
                dyn = self.optimizer(atoms, logfile="opt.log")
                if self.c["opt_traj"]:
                    traj = Trajectory("opt.traj", "w", atoms)
                    dyn.attach(traj.write, interval=self.c["opt_traj"])

                ret = dyn.run(fmax=self.c["fmax"], steps=self.c["stop_opt"])
                fmax_final = None
                try:
                    fmax_final = float(np.sqrt((atoms.get_forces() ** 2).sum(axis=1)).max())
                except Exception:  # pylint: disable=broad-except
                    pass
                if isinstance(ret, (bool, np.bool_)):  # the optimizer's own verdict
                    converged = bool(ret)
                else:
                    converged = fmax_final is not None and fmax_final <= self.c["fmax"]
                msg = "" if converged else f'not converged in {self.c["stop_opt"]} steps (fmax={fmax_final})'
                en = atoms.get_potential_energy()
                result = self._finalize(
                    subdir, atoms, en, converged, msg, getattr(dyn, "nsteps", None), fmax_final, in_hash
                )
        except Exception as exc:  # pylint: disable=broad-except
            tb = traceback.format_exc()
            with open(os.path.join(subdir, STATUS_FILE_NAME), "w", encoding="utf-8") as f:
                json.dump({"status": "failed", "message": str(exc), "traceback": tb,
                           "step": self.c["nsteps"], "input_hash": in_hash}, f, indent=2)
            result = OptResult(atoms, None, "failed", f"{type(exc).__name__}: {exc}")
        finally:
            os.chdir(topdir)
        if result.ok:
            self.logtxt(
                f'{get_current_time()}: Structure optimization completed for {self.c["nsteps"]}'
            )
        return result

    # ------------------------------------------------------------------ graph archive
    def _make_graph(self, atoms: Atoms):
        return atoms_to_graph(atoms, max_bond=self.c["max_bond"], max_bond_ratio=self.c["max_bond_ratio"])

    def _is_new(self, graph, unique_method=None, atoms=None) -> bool:
        """True if no archived structure (relaxed minimum or proposal that was relaxed) has an
        equivalent graph (and, with ``geometry.tol_pre`` set and ``atoms`` given, a similar
        geometry). Indexed by fingerprint; see :class:`gg.archive.MinimaArchive`."""
        return self.archive.is_new(
            graph, unique_method or self.c["graph_method"], self.c["graph_depth"], atoms=atoms
        )

    def append_graph(self, atoms, unique_method="fullgraph"):
        """Register ``atoms`` as a visited candidate (no energy). Returns True if it was new
        (always True when ``check_graphs`` is off)."""
        if not self.c["check_graphs"]:
            return True
        if not self._is_new(self._make_graph(atoms), unique_method):
            return False
        self._archive_add(atoms, kind="candidate")
        return True

    def add_delete_gas(self, gas_species=None, max_bond=2):
        """
        Args:
            gas_species (list, optional): List of gas species or dict configs to remove.
            Defaults to None.

            Dict config supports:
                - species/formula: gas identifier string (e.g. "CO2")
                - allow_external_symbols: list of symbols allowed to bond to the gas
                  subgraph (e.g. ["Pt"] to only allow surface bonds)
                - max_external_neighbors: maximum number of external neighbors allowed

            Example:
                gcbh.add_delete_gas([
                    {"species": "CO2", "allow_external_symbols": ["Pt"], "max_external_neighbors": 2},
                    "CO",
                ])
        """
        if not gas_species:
            gas_species = self.c["delete_gas"]
        ss = FlexibleSites(constraints=True, max_bond=max_bond)
        for gas in gas_species:
            gas_config = {}
            if isinstance(gas, dict):
                gas_config = gas
                gas = gas_config.get("species") or gas_config.get("formula")
            allow_external_symbols = gas_config.get("allow_external_symbols")
            max_external_neighbors = gas_config.get("max_external_neighbors")
            r = Remove(
                ss,
                to_del=gas,
                max_bond=self.c["max_bond"],
                max_bond_ratio=self.c["max_bond_ratio"],
                allow_external_symbols=allow_external_symbols,
                max_external_neighbors=max_external_neighbors,
            )
            self.remove_gas_inst.append(r)
        return

    def identify_and_delete_gas(self, atoms):
        """
        Args:
            atoms: identify gas species and delete them
        """
        for inst in self.remove_gas_inst:
            try:
                ind_to_remove = inst.get_ind_to_remove_list(atoms)
            except NoReasonableStructureFound:
                continue
            else:
                flattened_list = set(
                    [item for sublist in ind_to_remove for item in sublist]
                )
                if flattened_list:
                    self.logtxt(f"Found {inst.to_del} at {flattened_list}")
                    del atoms[[int(i) for i in flattened_list]]
        return atoms




class GcbhFlexOpt(Gcbh):
    """
    optimizer_file (str): Path to file that will run in opt_n folder
    copied_files (str): Files to move into opt_n folder to help in optimization
    """

    def __init__(
        self,
        atoms: Atoms,
        logfile: str = "gcbh.log",
        trajectory: str = "gcbh.traj",
        config_file: str = None,
        restart: bool = False,
        optimizer_file: str = "optimize.sh",
        copied_files: list = None,
    ):
        """

        Args:
            atoms (ase.Atoms): The Atoms object to operate on.

            logfile (str, optional): If *logfile* is a string, a file will be opened.
            Defaults to "gcbh.log".

            trajectory (str, optional): Pickle file used to store the trajectory of atomic movement.
            Defaults to "gcbh.traj".

            config_file (str[.yaml file], optional): Input file to gcbh. Defaults to None.
            restart (bool, optional):

            optimizer_file (str): script run (``bash``) in every opt_n folder. It must read
            ``input.traj`` and write the relaxed structure with energy (and forces) to ``opt.traj``;
            a nonzero exit code marks the calculation as failed.
        """

        self.opt_file = optimizer_file
        self.copied_files = list(copied_files) if copied_files is not None else ["opt.py"]
        super().__init__(atoms, logfile, trajectory, config_file, restart)

    def _reuse_completed(self, atoms: Atoms) -> Optional[OptResult]:
        """A converged calculation for exactly this input that already sits in this step's
        folder (restart after a crash between job end and checkpoint) is reused, not repeated."""
        subdir = os.path.join(os.getcwd(), self.opt_folder, f'opt_{self.c["nsteps"]}')
        status_path = os.path.join(subdir, STATUS_FILE_NAME)
        final_path = os.path.join(subdir, "final.traj")
        if not (os.path.isfile(status_path) and os.path.isfile(final_path)):
            return None
        with open(status_path, "r", encoding="utf-8") as f:
            record = json.load(f)
        if record.get("status") != "converged" or record.get("input_hash") != _input_hash(atoms):
            return None
        out = transfer(read(final_path), atoms, strict=False)
        out.calc = SinglePointCalculator(out, energy=record["energy"])
        self.logtxt(f"Reusing completed calculation in {subdir}")
        return OptResult(out, float(record["energy"]), "converged", "reused", record.get("nsteps"), record.get("fmax"))

    def optimize(self, atoms: Atoms) -> OptResult:
        """Run the external optimizer script in a fresh ``opt_<step>`` folder."""

        self.logtxt(
            f'{get_current_time()}: Begin structure optimization routine at step {self.c["nsteps"]}'
        )
        reused = self._reuse_completed(atoms)
        if reused is not None:
            return reused
        topdir = os.getcwd()
        subdir = self._begin_opt_dir()
        in_hash = _input_hash(atoms)

        copied_files = self.copied_files
        if self.opt_file not in copied_files:
            copied_files.append(self.opt_file)
        for file in copied_files:
            if not os.path.isfile(file):
                raise FileNotFoundError(f"Required optimization file {file} is missing")
            shutil.copy(os.path.join(topdir, file), os.path.join(subdir, file))
        pack(atoms.copy()).write(os.path.join(subdir, "input.traj"))
        write_sidecar(atoms, subdir)

        try:
            proc = subprocess.run(
                ["bash", self.opt_file], cwd=subdir, check=False, timeout=self.c["opt_timeout"]
            )
        except subprocess.TimeoutExpired:
            return self._external_failure(subdir, atoms, f"timeout after {self.c['opt_timeout']} s", in_hash)
        if proc.returncode != 0:  # any nonzero code (positive or negative) is a failure
            return self._external_failure(subdir, atoms, f"exit code {proc.returncode}", in_hash)
        out_path = os.path.join(subdir, "opt.traj")
        if not os.path.isfile(out_path):
            return self._external_failure(subdir, atoms, "opt.traj was not written", in_hash)
        try:
            out = read(out_path)
            en = out.get_potential_energy()
        except Exception as exc:  # pylint: disable=broad-except
            return self._external_failure(subdir, atoms, f"cannot read result: {exc}", in_hash)
        try:  # identities, tags, constraints, magmoms ... by explicit correspondence only
            transfer(out, atoms, sort_file=os.path.join(subdir, "ase-sort.dat"))
        except IdentityError as exc:
            return self._external_failure(subdir, atoms, f"atom identities lost: {exc}", in_hash)
        fmax_final, converged, msg = None, True, ""
        try:
            fmax_final = float(np.sqrt((out.get_forces() ** 2).sum(axis=1)).max())
            converged = fmax_final <= self.c["fmax"]
            msg = "" if converged else f"fmax={fmax_final:.4f} > {self.c['fmax']}"
        except Exception:  # pylint: disable=broad-except
            msg = "opt.traj has no forces: convergence could not be verified"
            self.logtxt(msg)
        result = self._finalize(subdir, out, en, converged, msg, None, fmax_final, in_hash)
        if result.ok:
            self.logtxt(
                f'{get_current_time()}: Structure optimization completed for {self.c["nsteps"]}'
            )
        return result

    def _external_failure(self, subdir, atoms, message, in_hash) -> OptResult:
        with open(os.path.join(subdir, STATUS_FILE_NAME), "w", encoding="utf-8") as f:
            json.dump({"status": "failed", "message": message, "step": self.c["nsteps"],
                       "input_hash": in_hash, "time": get_current_time()}, f, indent=2)
        return OptResult(atoms, None, "failed", message)

    def generate_all(self, traj=None):
        """
        Generate all possible structures for all modifiers by looping over each
        modifier, generating modified atoms, filtering unique structures, and
        saving each unique structure as a POSCAR in a new subfolder with the
        required files copied.
        """
        self.logtxt(
            "Starting GcbhAll run: generating all unique structures for all modifiers."
        )
        if not traj:
            traj = [self.atoms]
        if not isinstance(traj, list):
            traj = [traj]
        index = 0
        for a in traj:
            for mod_name, mod_instance in self.structure_modifiers.items():
                atoms = a.copy()
                self.logtxt(f"Processing modifier: {mod_name}")
                saved = (getattr(mod_instance, "unique", None), getattr(mod_instance, "print_movie", None))
                try:
                    # Generate modified structures.
                    mod_instance.unique = True
                    mod_instance.print_movie = True
                    mod_structures = mod_instance.get_modified_atoms(atoms)
                    self.logtxt(f"Found {len(mod_structures)} structures")
                except (
                    NoReasonableStructureFound
                ) as emsg:  # emsg stands for error message
                    self.logtxt(
                        f"{mod_name} did not find a good structure because {emsg} {type(emsg)}"
                    )
                    continue
                finally:
                    mod_instance.unique, mod_instance.print_movie = saved

                if not isinstance(mod_structures, list):
                    mod_structures = [mod_structures]

                # Process each generated structure.
                for struct in mod_structures:
                    # append_graph returns True if the structure is unique.
                    is_unique = self.append_graph(
                        struct, unique_method=getattr(mod_instance, "unique_method", self.c["graph_method"])
                    )

                    if is_unique:
                        # Increment the step counter to generate a unique folder name.
                        subfolder = os.path.join(
                            os.getcwd(),
                            self.opt_folder,
                            f"opt_{self.c['nsteps']}",
                            f"opt_{index}",
                        )

                        if not os.path.isdir(subfolder):
                            os.makedirs(subfolder)

                        # Write the POSCAR file in VASP format.
                        poscar_file = os.path.join(subfolder, "POSCAR")
                        struct.write(poscar_file, format="vasp")
                        write_sidecar(struct, subfolder)  # restored by update_lowest_energy

                        # Copy any additional required files into the new subfolder.
                        for file in self.copied_files:
                            if os.path.isfile(file):
                                shutil.copy(file, subfolder)
                            else:
                                self.logtxt(f"File {file} not found for copying.")

                        self.logtxt(
                            f"Unique structure from modifier '{mod_name}' saved in {subfolder}"
                        )
                    else:
                        self.logtxt(
                            f"Duplicate structure from modifier '{mod_name}' encountered; skipping."
                        )
                    index += 1
        self.c["nsteps"] += 1

    def update_lowest_energy(
        self, folder=None, unique_method="fullgraph", file_type=("OSZICAR", "CONTCAR")
    ):
        """
        Loops over all subdirectories in self.opt_folder and keeps the lowest total grand
        potential. Calculations that ``gg_status.json`` marks as not converged are skipped, and
        the energy is the FINAL one (it belongs to the stored CONTCAR geometry).
        """

        best_fe = self.c["fe"]
        best_atoms = self.atoms
        if not folder:
            folder = self.opt_folder
        opt_folder_path = os.path.join(os.getcwd(), folder)
        if not os.path.isdir(opt_folder_path):
            self.logtxt(f"Optimization folder '{folder}' does not exist.")
            return

        # Walk through all directories recursively
        for root, _, files in os.walk(opt_folder_path):
            if file_type[0] in files and file_type[1] in files:
                if STATUS_FILE_NAME in files:
                    with open(os.path.join(root, STATUS_FILE_NAME), encoding="utf-8") as f:
                        if json.load(f).get("status") != "converged":
                            continue
                contcar_path = os.path.join(root, file_type[1])
                en_path = os.path.join(root, file_type[0])
                if file_type[0] == "OSZICAR":
                    en = extract_final_energy_from_oszicar(en_path)
                elif file_type[0].endswith(".log"):
                    en = extract_final_energy_from_outlog(en_path)
                else:
                    raise RuntimeError(
                        "The energy should be output in out.log or OSZICAR"
                    )
                if en is not None:
                    atoms = restore_from_sidecar(read(contcar_path, format="vasp"), root)
                    fn = self.grand_potential(atoms, en)

                    if fn < best_fe:
                        best_fe = fn
                        best_atoms = atoms
                        self.logtxt(f"Accepted; F(new)={fn:.2f} at {root}")

                    self.append_graph(atoms, unique_method=unique_method)

        self.atoms = best_atoms
        self.c["net_state"] = None
        self.c["fe"] = best_fe
