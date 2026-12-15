"""Persistent atom identities and metadata across files, calculators and reordering."""

import numpy as np
import pytest
from ase.build import fcc111, add_adsorbate
from ase.constraints import FixAtoms
from ase.io import read, write

from gg.identity import (
    IdentityError, pack, restore_from_sidecar, transfer, unpack, write_sidecar,
)
from gg.selection import ensure_ids


@pytest.fixture
def slab():
    a = fcc111("Pt", (2, 2, 3), vacuum=6.0)
    add_adsorbate(a, "O", 1.2, "fcc")
    add_adsorbate(a, "H", 2.0, "ontop")
    ensure_ids(a)
    a.arrays["gg_id"] += 100  # non-trivial ids
    a.set_tags(np.arange(len(a)) % 3)
    a.set_initial_magnetic_moments(np.linspace(0, 1, len(a)))
    a.set_initial_charges(np.linspace(-1, 1, len(a)))
    a.new_array("region", np.array(["bulk"] * 8 + ["surf"] * 4 + ["ads"] * 2))
    a.set_constraint(FixAtoms(indices=[0, 1, 2, 3]))
    return a


def _same_metadata(a, b):
    for key in ("gg_id", "tags", "initial_magmoms", "initial_charges", "region"):
        np.testing.assert_array_equal(a.arrays[key], b.arrays[key])
    assert a.constraints[0].index.tolist() == b.constraints[0].index.tolist()


@pytest.mark.parametrize("fmt", ["traj", "extxyz"])
def test_pack_round_trip(slab, tmp_path, fmt):
    path = tmp_path / f"s.{fmt}"
    write(path, pack(slab.copy()))
    _same_metadata(slab, unpack(read(path)))


def test_vasp_round_trip_with_sidecar(slab, tmp_path):
    write(tmp_path / "CONTCAR", slab, format="vasp")
    write_sidecar(slab, str(tmp_path))
    back = restore_from_sidecar(read(tmp_path / "CONTCAR", format="vasp"), str(tmp_path), strict=True)
    _same_metadata(slab, back)


def test_sorted_vasp_output_uses_ase_sort_file(slab, tmp_path):
    # emulate ase.calculators.vasp: atoms written sorted by element, order kept in ase-sort.dat
    sort = np.argsort(slab.numbers, kind="stable")
    resort = np.argsort(sort)
    np.savetxt(tmp_path / "ase-sort.dat", np.c_[sort, resort], fmt="%5i")
    sorted_atoms = slab[sort]
    sorted_atoms.set_constraint()
    write(tmp_path / "CONTCAR", sorted_atoms, format="vasp")
    out = read(tmp_path / "CONTCAR", format="vasp")
    transfer(out, slab, sort_file=str(tmp_path / "ase-sort.dat"))
    np.testing.assert_array_equal(out.arrays["gg_id"], slab.arrays["gg_id"][sort])
    assert set(out.constraints[0].index) == {int(resort[i]) for i in range(4)}
    np.testing.assert_array_equal(out.arrays["region"], slab.arrays["region"][sort])


def test_migration_across_boundary_keeps_identity(slab):
    out = slab.copy()
    out.arrays.pop("gg_id")
    out.positions[-1] += slab.cell[0] * 0.98  # H migrates across the periodic boundary
    out.wrap()
    transfer(out, slab)  # same order and elements: identity by order, not by position
    assert out.arrays["gg_id"][-1] == slab.arrays["gg_id"][-1]


def test_reordered_result_with_ids(slab):
    perm = np.random.default_rng(1).permutation(len(slab))
    out = slab[perm]
    out.set_tags(0)
    out.set_constraint()
    transfer(out, slab)
    np.testing.assert_array_equal(out.get_tags(), slab.get_tags()[perm])
    assert sorted(out.constraints[0].index) == sorted(np.flatnonzero(np.isin(perm, [0, 1, 2, 3])))


def test_ambiguous_correspondence_is_reported(slab):
    out = slab[np.argsort(slab.numbers)]  # reordered and ids removed: no rule applies
    out.arrays.pop("gg_id")
    with pytest.raises(IdentityError):
        transfer(out, slab)
    with pytest.warns(RuntimeWarning):
        transfer(out, slab, strict=False)
    assert out.info["gg_identity"] == "unknown"


def test_insertion_and_deletion_keep_ids(slab):
    a = slab.copy()
    del a[[12]]
    a += slab[[13]]  # duplicate id -> fresh id, others untouched
    ids = ensure_ids(a)
    assert len(set(ids.tolist())) == len(a)
    assert ids[:12].tolist() == slab.arrays["gg_id"][:12].tolist()


def test_archive_preserves_ids(slab, tmp_path):
    from gg.archive import MinimaArchive

    arch = MinimaArchive(str(tmp_path / "m"), lambda x: None, {"check_graphs": False})
    arch.add(slab, step=0)
    back = arch.read_structure(0)
    arch.close()
    _same_metadata(slab, back)


# ----------------------------------------------------------------------------- 0.8: levels, namespaces
from gg.identity import LEVEL_KEY, correspondence, validate_mapping, weakest  # noqa: E402
from gg.identity import IdentityError as _IE  # noqa: E402


def test_order_is_recorded_as_assumed_unless_guaranteed():
    from ase.build import fcc111 as _f
    ref = _f("Cu", (2, 2, 2), vacuum=5)
    out = ref.copy()
    out.arrays.pop("gg_id", None)
    transfer(out, ref)
    assert out.info[LEVEL_KEY] == "assumed_order"
    out2 = ref.copy()
    out2.arrays.pop("gg_id", None)
    transfer(out2, ref, order="guaranteed")
    assert out2.info[LEVEL_KEY] == "calculator_order"
    out3 = ref.copy()
    out3.arrays.pop("gg_id", None)
    with pytest.raises(_IE):
        transfer(out3, ref, order="never")


def test_mapping_validation():
    nums = [29, 29, 8]
    assert validate_mapping([2, 0, 1], nums, [8, 29, 29]).tolist() == [2, 0, 1]
    with pytest.raises(_IE):
        validate_mapping([0, 0, 2], nums, [29, 29, 8])  # not one-to-one
    with pytest.raises(_IE):
        validate_mapping([2, 1, 0], nums, [29, 29, 8])  # element mismatch
    assert validate_mapping([-1, 0], nums, [1, 29], partial=True).tolist() == [-1, 0]
    assert weakest("verified", "assumed_order", "persistent_id") == "assumed_order"


def test_namespaces_prevent_cross_structure_identity():
    from ase.build import fcc111 as _f
    from gg.selection import ensure_ids
    a, b = _f("Cu", (2, 2, 2), vacuum=5), _f("Cu", (2, 2, 2), vacuum=5)
    ensure_ids(a)
    ensure_ids(b)  # same ids 1..n, but independent structures
    assert correspondence(b, a) == (None, "unknown")
    child = a.copy()
    del child[0]
    m, level = correspondence(child, a)
    assert level == "persistent_id" and m.tolist() == list(range(1, len(a)))


def test_independent_insertions_do_not_collide():
    from ase import Atoms as _A
    from ase.build import fcc111 as _f
    from gg.selection import ensure_ids
    parent = _f("Cu", (2, 2, 2), vacuum=5)
    ensure_ids(parent)
    kids = []
    for x in (0.0, 1.3):
        k = parent.copy()
        k.extend(_A("O", positions=[[x, 0, 12]]))
        ensure_ids(k)
        kids.append(int(k.arrays["gg_id"][-1]))
    assert kids[0] != kids[1] and min(kids) > len(parent)
