"""Persistent atom identities and per-atom metadata across files and calculators.

In memory, ASE carries per-atom arrays (``gg_id``, tags, initial magnetic moments and charges,
custom arrays) and constraints through copies, slicing, deletion and sorting. They are lost when
a structure goes through a file format that does not store them (ASE ``.traj`` drops custom
arrays, VASP drops everything but positions and selective dynamics) or through a calculator that
reorders atoms (ASE's VASP calculator sorts by element and records the order in
``ase-sort.dat``).

This module restores them **only through an explicit correspondence**, and records how reliable
that correspondence is in ``atoms.info["gg_identity"]`` (one of :data:`LEVELS`, strongest first):

``verified``            an explicit ``mapping`` supplied by the caller and checked for
                        bijectivity and element consistency;
``persistent_id``       ``gg_id`` arrays present in both structures (same identity namespace);
``calculator_order``    a sort file (``ase-sort.dat``) or a calculator declared order-preserving
                        (``order="guaranteed"``: ASE optimizers, ``ase.io`` round trips);
``assumed_order``       only identical length and element order. This is *not* proof of
                        identity for arbitrary external optimizers and is recorded as such;
``unknown``             no correspondence (``strict=False``): fresh identifiers were assigned.

Positions are never used to guess correspondence: atoms can migrate, exchange or cross periodic
boundaries during relaxation. If no rule applies, :class:`IdentityError` is raised.

Identity namespaces
-------------------
``gg_id`` values are only meaningful inside one namespace (``atoms.info["gg_namespace"]``,
created with the first identifiers, inherited by copies and by :func:`transfer`). Two structures
from different namespaces (independent inputs, other runs) are never put in correspondence by
identifier. Atoms inserted later receive hashed identifiers (:func:`gg.selection.ensure_ids`)
so independent insertions in sibling structures (proposals, walkers) do not collide.
Identity metadata never enters structural equivalence (:mod:`gg.periodic`).
"""

import json
import os
import warnings
from typing import Optional, Sequence
import numpy as np
from ase import Atoms
from ase.constraints import dict2constraint

from gg.selection import ID_ARRAY, NAMESPACE_KEY, ensure_ids

#: ``atoms.info`` key under which :func:`pack` stores the metadata (JSON-serialisable).
META_KEY = "gg_atom_metadata"
#: Sidecar file written next to structures handed to external programs.
SIDECAR = "gg_atoms.json"
#: Arrays that ASE always manages itself (never copied).
_CORE = {"numbers", "positions", "momenta", "masses"}
#: Standard ASE arrays copied from the reference when present there.
_STANDARD = ("tags", "initial_magmoms", "initial_charges")

#: Correspondence reliability levels, strongest first (module docstring).
LEVELS = ("verified", "persistent_id", "calculator_order", "assumed_order", "unknown")
#: ``atoms.info`` key recording the level of the last :func:`transfer`.
LEVEL_KEY = "gg_identity"

__all__ = [
    "LEVELS", "LEVEL_KEY", "validate_mapping", "correspondence", "weakest",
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
        "namespace": atoms.info.get(NAMESPACE_KEY),
        "numbers": atoms.numbers.tolist(),
        "arrays": arrays,
        "dtypes": {k: str(atoms.arrays[k].dtype) for k in arrays},
        "constraints": [c.todict() for c in atoms.constraints],
    }


def validate_mapping(mapping, ref_numbers, numbers, partial: bool = False, elements: bool = True) -> np.ndarray:
    """Check that ``mapping`` (atom ``k`` -> reference atom ``mapping[k]``) is injective, in range
    and element-preserving; with ``partial`` entries ``-1`` mark atoms without a partner (added
    atoms). Returns the mapping as an int array; raises :class:`IdentityError`."""
    mapping = np.asarray(mapping, int)
    ref_numbers, numbers = np.asarray(ref_numbers), np.asarray(numbers)
    if len(mapping) != len(numbers):
        raise IdentityError(f"mapping has {len(mapping)} entries for {len(numbers)} atoms")
    used = mapping[mapping >= 0] if partial else mapping
    if not partial and (mapping < 0).any():
        raise IdentityError("mapping has unmapped (-1) entries")
    if len(used) and (used.min() < 0 or used.max() >= len(ref_numbers)):
        raise IdentityError("mapping refers to atoms that are not in the reference structure")
    if len(set(used.tolist())) != len(used):
        raise IdentityError("mapping is not one-to-one")
    sel = mapping >= 0
    if elements and not np.array_equal(ref_numbers[mapping[sel]], numbers[sel]):
        raise IdentityError("mapped atoms have different elements in the reference structure")
    return mapping


def weakest(*levels) -> str:
    """The least reliable of several correspondence levels (composition of mappings)."""
    return max(levels, key=LEVELS.index)


def correspondence(result: Atoms, reference: Atoms, substitutions: bool = False):
    """``(mapping, level)`` between two in-memory structures using persistent identifiers.

    ``mapping[k]`` is the reference atom of ``result`` atom ``k`` or ``-1`` (atom absent from the
    reference, e.g. inserted). ``substitutions`` allows an identifier to change element (the
    ``replace`` action keeps the identifier). Requires both structures to carry ``gg_id`` in the same namespace;
    otherwise ``(None, "unknown")``. Identifier collisions (same id, different element) raise.
    """
    if ID_ARRAY not in result.arrays or ID_ARRAY not in reference.arrays:
        return None, "unknown"
    ns1, ns2 = result.info.get(NAMESPACE_KEY), reference.info.get(NAMESPACE_KEY)
    if ns1 is None or ns1 != ns2:
        return None, "unknown"
    lookup = {int(v): i for i, v in enumerate(reference.arrays[ID_ARRAY])}
    mapping = np.array([lookup.get(int(v), -1) for v in result.arrays[ID_ARRAY]], int)
    return (validate_mapping(mapping, reference.numbers, result.numbers, partial=True, elements=not substitutions),
            "persistent_id")


def _apply(atoms: Atoms, meta: dict, mapping: Sequence[int]):
    """Copy ``meta`` (of the reference) onto ``atoms`` with ``atoms[k] <- reference[mapping[k]]``."""
    ref_numbers = np.asarray(meta["numbers"])
    mapping = validate_mapping(mapping, ref_numbers, atoms.numbers)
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
    if meta.get("namespace"):
        atoms.info[NAMESPACE_KEY] = meta["namespace"]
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
    _apply(atoms, meta, np.arange(len(atoms)))
    atoms.info[LEVEL_KEY] = "persistent_id"  # stored with the structure itself
    return atoms


# ----------------------------------------------------------------------------- correspondence
def read_sort_file(path: str) -> np.ndarray:
    """Mapping from an ASE ``ase-sort.dat``: sorted atom ``k`` is original atom ``mapping[k]``."""
    data = np.loadtxt(path, dtype=int, ndmin=2)
    return data[:, 0]


def _find_mapping(result: Atoms, ref_numbers, ref_ids, sort_file: Optional[str], order: str = "assumed",
                  same_namespace: bool = True):
    if ref_ids is not None and ID_ARRAY in result.arrays and same_namespace:
        lookup = {int(v): i for i, v in enumerate(ref_ids)}
        ids = result.arrays[ID_ARRAY]
        if len(set(ids.tolist())) == len(ids) and all(int(v) in lookup for v in ids):
            return np.array([lookup[int(v)] for v in ids]), "persistent_id"
    if sort_file and os.path.isfile(sort_file):
        mapping = read_sort_file(sort_file)
        if len(mapping) == len(result):
            return mapping, "calculator_order"
    if order != "never" and len(result) == len(ref_numbers) and np.array_equal(result.numbers, ref_numbers):
        return np.arange(len(result)), "calculator_order" if order == "guaranteed" else "assumed_order"
    return None, None


def transfer(
    result: Atoms,
    reference,
    mapping: Optional[Sequence[int]] = None,
    sort_file: Optional[str] = None,
    strict: bool = True,
    order: str = "assumed",
) -> Atoms:
    """Give ``result`` (e.g. a relaxed structure read from a file) the identities and per-atom
    metadata of ``reference`` (an :class:`~ase.Atoms` or a :func:`capture` dict). In place.

    ``order``: what identical element order means for the program that produced ``result``:
    ``"guaranteed"`` (it never reorders atoms), ``"assumed"`` (default; accepted but recorded as
    unverified) or ``"never"`` (do not use the order at all). The level of the correspondence
    used is stored in ``result.info["gg_identity"]`` (module docstring).
    """
    meta = reference if isinstance(reference, dict) else capture(reference)
    if order not in ("guaranteed", "assumed", "never"):
        raise ValueError(f"order must be guaranteed | assumed | never, got {order!r}")
    if META_KEY in result.info:  # the result carries its own packed metadata (e.g. opt.traj
        try:  # written from input.traj); it only applies if the atom order was kept
            unpack(result)
        except IdentityError:
            result.info.pop(META_KEY, None)
    if mapping is not None:
        how = "verified"
    else:
        ref_ids = meta["arrays"].get(ID_ARRAY)
        same_ns = meta.get("namespace") is None or result.info.get(NAMESPACE_KEY) in (None, meta.get("namespace"))
        mapping, how = _find_mapping(result, np.asarray(meta["numbers"]), ref_ids, sort_file, order, same_ns)
    if mapping is None:
        msg = (f"cannot establish atom correspondence ({len(result)} atoms, reference "
               f"{meta['n']}): no gg_id, no ase-sort.dat and a different element order")
        if strict:
            raise IdentityError(msg)
        warnings.warn(msg + "; fresh gg_id values assigned", RuntimeWarning, stacklevel=2)
        result.arrays.pop(ID_ARRAY, None)
        result.info.pop(NAMESPACE_KEY, None)
        ensure_ids(result)
        result.info[LEVEL_KEY] = "unknown"
        return result
    try:
        _apply(result, meta, mapping)
        result.info[LEVEL_KEY] = how
        return result
    except IdentityError as exc:
        if strict:
            raise IdentityError(f"{exc} (correspondence by {how})") from exc
        warnings.warn(f"{exc}; fresh gg_id values assigned", RuntimeWarning, stacklevel=2)
        result.arrays.pop(ID_ARRAY, None)
        result.info.pop(NAMESPACE_KEY, None)
        ensure_ids(result)
        result.info[LEVEL_KEY] = "unknown"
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
