"""Persistent atom identities and per-atom metadata across files and calculators.

In memory, ASE carries per-atom arrays (``gg_id``, tags, initial magnetic moments and charges,
custom arrays) and constraints through copies, slicing, deletion and sorting. They are lost when
a structure goes through a file format that does not store them (ASE ``.traj`` drops custom
arrays, VASP drops everything but positions and selective dynamics) or through a calculator that
reorders atoms (ASE's VASP calculator sorts by element and records the order in
``ase-sort.dat``).

This module restores them **only through an explicit correspondence**:

1. an explicit ``mapping`` (result atom ``k`` is reference atom ``mapping[k]``);
2. ``gg_id`` arrays present in both structures;
3. a ``ase-sort.dat`` file written next to a sorted VASP structure;
4. identical length and element order (calculators that keep the atom order, which includes
   every ASE optimizer, ``ase.io`` round trips and VASP itself).

Positions are never used to guess correspondence: atoms can migrate, exchange or cross periodic
boundaries during relaxation. If no rule applies, :class:`IdentityError` is raised (or, with
``strict=False``, a warning is issued, fresh identifiers are assigned and
``atoms.info["gg_identity"] = "unmapped"`` records that the identities are new).
"""

import json
import os
import warnings
from typing import Optional, Sequence
import numpy as np
from ase import Atoms
from ase.constraints import dict2constraint

from gg.selection import ID_ARRAY, ensure_ids

#: ``atoms.info`` key under which :func:`pack` stores the metadata (JSON-serialisable).
META_KEY = "gg_atom_metadata"
#: Sidecar file written next to structures handed to external programs.
SIDECAR = "gg_atoms.json"
#: Arrays that ASE always manages itself (never copied).
_CORE = {"numbers", "positions", "momenta", "masses"}
#: Standard ASE arrays copied from the reference when present there.
_STANDARD = ("tags", "initial_magmoms", "initial_charges")

__all__ = [
    "IdentityError", "capture", "pack", "unpack", "transfer", "read_sort_file",
    "write_sidecar", "restore_from_sidecar", "META_KEY", "SIDECAR",
]


class IdentityError(RuntimeError):
    """The atoms of two structures cannot be put in reliable correspondence."""


# ----------------------------------------------------------------------------- serialisation
def capture(atoms: Atoms) -> dict:
    """JSON-serialisable snapshot of every per-atom array (except positions etc.) and of the
    constraints of ``atoms``. ``gg_id`` is created first if missing."""
    ensure_ids(atoms)
    arrays = {k: np.asarray(v).tolist() for k, v in atoms.arrays.items() if k not in _CORE}
    return {
        "n": len(atoms),
        "numbers": atoms.numbers.tolist(),
        "arrays": arrays,
        "dtypes": {k: str(atoms.arrays[k].dtype) for k in arrays},
        "constraints": [c.todict() for c in atoms.constraints],
    }


def _apply(atoms: Atoms, meta: dict, mapping: Sequence[int]):
    """Copy ``meta`` (of the reference) onto ``atoms`` with ``atoms[k] <- reference[mapping[k]]``."""
    mapping = np.asarray(mapping, int)
    ref_numbers = np.asarray(meta["numbers"])
    if len(mapping) != len(atoms):
        raise IdentityError(f"mapping has {len(mapping)} entries for {len(atoms)} atoms")
    if len(mapping) and (mapping.min() < 0 or mapping.max() >= meta["n"]):
        raise IdentityError("mapping refers to atoms that are not in the reference structure")
    if not np.array_equal(ref_numbers[mapping], atoms.numbers):
        raise IdentityError("mapped atoms have different elements in the reference structure")
    for name, values in meta["arrays"].items():
        if name in _CORE:
            continue
        arr = np.asarray(values, dtype=meta.get("dtypes", {}).get(name))[mapping]
        if name in atoms.arrays:
            atoms.arrays[name] = arr
        else:
            atoms.new_array(name, arr)
    constraints = []
    if meta["constraints"]:
        ref = Atoms(numbers=ref_numbers)
        for c in meta["constraints"]:
            c = dict2constraint(c)
            if not np.array_equal(mapping, np.arange(meta["n"])):
                try:
                    c.index_shuffle(ref, list(mapping))
                except (IndexError, NotImplementedError) as exc:
                    raise IdentityError(f"cannot remap constraint {type(c).__name__}: {exc}") from exc
            constraints.append(c)
    atoms.set_constraint(constraints)
    atoms.info.pop("gg_identity", None)
    return atoms


def pack(atoms: Atoms) -> Atoms:
    """Store :func:`capture` in ``atoms.info`` (survives ``.traj`` and extended XYZ). In place."""
    atoms.info[META_KEY] = json.loads(json.dumps(capture(atoms)))
    return atoms


def unpack(atoms: Atoms) -> Atoms:
    """Restore metadata stored by :func:`pack` (same atom order assumed; checked). In place."""
    meta = atoms.info.pop(META_KEY, None)
    if meta is None:
        return atoms
    if isinstance(meta, str):
        meta = json.loads(meta)
    if meta["n"] != len(atoms):
        raise IdentityError(f"stored metadata describes {meta['n']} atoms, structure has {len(atoms)}")
    return _apply(atoms, meta, np.arange(len(atoms)))


# ----------------------------------------------------------------------------- correspondence
def read_sort_file(path: str) -> np.ndarray:
    """Mapping from an ASE ``ase-sort.dat``: sorted atom ``k`` is original atom ``mapping[k]``."""
    data = np.loadtxt(path, dtype=int, ndmin=2)
    return data[:, 0]


def _find_mapping(result: Atoms, ref_numbers, ref_ids, sort_file: Optional[str]):
    if ref_ids is not None and ID_ARRAY in result.arrays:
        lookup = {int(v): i for i, v in enumerate(ref_ids)}
        ids = result.arrays[ID_ARRAY]
        if len(set(ids.tolist())) == len(ids) and all(int(v) in lookup for v in ids):
            return np.array([lookup[int(v)] for v in ids]), "gg_id"
    if sort_file and os.path.isfile(sort_file):
        mapping = read_sort_file(sort_file)
        if len(mapping) == len(result):
            return mapping, "ase-sort.dat"
    if len(result) == len(ref_numbers) and np.array_equal(result.numbers, ref_numbers):
        return np.arange(len(result)), "order"
    return None, None


def transfer(
    result: Atoms,
    reference,
    mapping: Optional[Sequence[int]] = None,
    sort_file: Optional[str] = None,
    strict: bool = True,
) -> Atoms:
    """Give ``result`` (e.g. a relaxed structure read from a file) the identities and per-atom
    metadata of ``reference`` (an :class:`~ase.Atoms` or a :func:`capture` dict). In place.

    The correspondence rule used is stored in ``result.info["gg_identity"]`` only when it fails
    (``"unmapped"``); see the module docstring for the rules and their order.
    """
    meta = reference if isinstance(reference, dict) else capture(reference)
    if META_KEY in result.info:  # the result carries its own packed metadata (e.g. opt.traj
        try:  # written from input.traj); it only applies if the atom order was kept
            unpack(result)
        except IdentityError:
            result.info.pop(META_KEY, None)
    if mapping is not None:
        how = "explicit"
    else:
        ref_ids = meta["arrays"].get(ID_ARRAY)
        mapping, how = _find_mapping(result, np.asarray(meta["numbers"]), ref_ids, sort_file)
    if mapping is None:
        msg = (f"cannot establish atom correspondence ({len(result)} atoms, reference "
               f"{meta['n']}): no gg_id, no ase-sort.dat and a different element order")
        if strict:
            raise IdentityError(msg)
        warnings.warn(msg + "; fresh gg_id values assigned", RuntimeWarning, stacklevel=2)
        result.arrays.pop(ID_ARRAY, None)
        ensure_ids(result)
        result.info["gg_identity"] = "unmapped"
        return result
    try:
        return _apply(result, meta, mapping)
    except IdentityError as exc:
        if strict:
            raise IdentityError(f"{exc} (correspondence by {how})") from exc
        warnings.warn(f"{exc}; fresh gg_id values assigned", RuntimeWarning, stacklevel=2)
        result.arrays.pop(ID_ARRAY, None)
        ensure_ids(result)
        result.info["gg_identity"] = "unmapped"
        return result


# ----------------------------------------------------------------------------- sidecar files
def write_sidecar(atoms: Atoms, directory: str) -> str:
    """Write ``gg_atoms.json`` (:func:`capture`) into ``directory``; returns its path."""
    path = os.path.join(directory, SIDECAR)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(capture(atoms), f)
    return path


def restore_from_sidecar(atoms: Atoms, directory: str, strict: bool = False) -> Atoms:
    """Restore metadata from ``directory/gg_atoms.json`` if present, using ``ase-sort.dat`` from
    the same directory when the structure was written sorted. No sidecar: unchanged."""
    path = os.path.join(directory, SIDECAR)
    if not os.path.isfile(path):
        return atoms
    with open(path, encoding="utf-8") as f:
        meta = json.load(f)
    return transfer(atoms, meta, sort_file=os.path.join(directory, "ase-sort.dat"), strict=strict)
