"""Persistent minima archive: lookup equivalence, restart cost, consistency, phase-diagram parity."""
import json
import os
import pickle
import numpy as np
import pytest
from ase.build import fcc111, add_adsorbate
from ase.neighborlist import NeighborList, natural_cutoffs
from gg.archive import MinimaArchive
from gg.phase_diag import get_entries_from_archive, get_entries_from_folders
from gg.utils_graph import atoms_to_graph, is_unique_graph
from tests.test_gcbh_search import CONFIG, make, workdir  # noqa: F401  (fixture reuse)

PARAMS = {"max_bond": 0, "max_bond_ratio": 1.2, "method": "fullgraph", "depth": 3, "check_graphs": True}


def graph_of(atoms):
    nl = NeighborList(natural_cutoffs(atoms), self_interaction=False, bothways=True)
    nl.update(atoms)
    return atoms_to_graph(atoms, nl, max_bond_ratio=1.2)


@pytest.fixture(scope="module")
def structures():
    """60 random O/H decorations of Pt(111) 3x3 (many symmetry-equivalent repeats)."""
    base = fcc111("Pt", (3, 3, 2), vacuum=5.0)
    top = base.positions[[a.index for a in base if a.tag == 1]][:, :2]
    rng = np.random.default_rng(0)
    out = []
    for _ in range(60):
        a = base.copy()
        for p in top[rng.choice(len(top), int(rng.integers(1, 4)), replace=False)]:
            add_adsorbate(a, str(rng.choice(["O", "H"])), 1.5, position=tuple(p))
        out.append(a)
    return out


@pytest.mark.parametrize("method", ["fullgraph", ["O"]])
def test_indexed_lookup_agrees_with_the_linear_scan(tmp_path, structures, method):
    params = dict(PARAMS, method=method, depth=1)
    arch = MinimaArchive(str(tmp_path / "a"), graph_of, params, n_records=None)
    visited = []
    for a in structures:
        g = graph_of(a)
        expected = is_unique_graph(g, visited, comp_type=method, depth=1)
        assert arch.is_new(g, method, 1) == expected
        if expected:
            visited.append(g)
            arch.add(a, energy=0.0, omega=0.0)
    assert 1 < len(visited) < len(structures)  # the test is not vacuous


def test_reopening_reads_records_but_builds_no_graphs(tmp_path, structures):
    arch = MinimaArchive(str(tmp_path / "a"), graph_of, PARAMS)
    for a in structures[:20]:
        if arch.is_new(graph_of(a)):
            arch.add(a, energy=-1.0, omega=-1.0)
    n, n_struct = len(arch), arch.n_structures
    arch.close()
    calls = []
    again = MinimaArchive(str(tmp_path / "a"), lambda a: calls.append(1) or graph_of(a), PARAMS, n, n_struct)
    assert len(again) == n and calls == []  # nothing rebuilt on load
    probe = structures[0]
    assert not again.is_new(graph_of(probe))
    assert 0 < len(calls) <= 3  # only the structures sharing the probe's fingerprint


def test_reopening_is_cut_back_to_the_checkpoint_counts_and_survives_a_torn_line(tmp_path, structures):
    arch = MinimaArchive(str(tmp_path / "a"), graph_of, PARAMS)
    for a in structures[:6]:
        arch.add(a, energy=0.0, omega=0.0, proposal=a)
    keep, keep_struct = 3, 6  # 3 records x (structure + proposal)
    arch.close()
    with open(tmp_path / "a.jsonl", "a") as f:
        f.write('{"id": 99, "kind": "mini')  # crash while writing
    again = MinimaArchive(str(tmp_path / "a"), graph_of, PARAMS, keep, keep_struct)
    assert len(again) == 3 and again.n_structures == 6
    again.add(structures[10], energy=0.0, omega=0.0)
    assert [r["id"] for r in again.records] == [0, 1, 2, 3]
    assert len([json.loads(l) for l in open(tmp_path / "a.jsonl")]) == 1 + 4  # header + records


def test_changed_graph_definition_recomputes_fingerprints(tmp_path, structures):
    arch = MinimaArchive(str(tmp_path / "a"), graph_of, PARAMS)
    arch.add(structures[0], energy=0.0, omega=0.0)
    arch.close()
    other = MinimaArchive(str(tmp_path / "a"), graph_of, dict(PARAMS, max_bond_ratio=1.1), 1, 1)
    assert not other.is_new(graph_of(structures[0]))  # still found, via recomputed fingerprints


def test_fresh_run_never_mixes_with_an_old_archive(workdir):  # noqa: F811
    make().run(steps=2)
    n_old = len(open("minima.jsonl").read().splitlines())
    fresh = make()  # restart=False
    assert len(fresh.archive) == 1 and os.path.exists("minima.jsonl.prev1")
    assert len(open("minima.jsonl.prev1").read().splitlines()) == n_old


def test_checkpoint_no_longer_grows_with_the_visited_set(workdir):  # noqa: F811
    bh = make()
    bh.run(steps=1)
    small = os.path.getsize("current_status.pkl")
    bh.run(steps=6)
    assert os.path.getsize("current_status.pkl") < 1.3 * small
    assert pickle.load(open("current_status.pkl", "rb"))["state"]["graphs"] == []
    assert len(bh.archive) == 1 + 7 and bh.c["n_archive"] == len(bh.archive)


def test_archive_records_are_complete_and_failures_are_absent(workdir):  # noqa: F811
    bh = make()
    bh.run(steps=3)
    recs = bh.archive.records
    assert recs[0]["kind"] == "initial" and all(r["kind"] == "minimum" for r in recs[1:])
    for r in recs:
        assert np.isfinite(r["energy"]) and np.isfinite(r["omega"]) and r["seed"] == 11 and r["calculator"] == "EMT"
    assert [r["accepted"] for r in recs][0] is True
    assert len(bh.archive.read_structure(recs[1]["structure"])) == len(bh.archive.structure(recs[1]))
    assert bh.archive.structure(recs[1], "proposal") is not None


def test_phase_diagram_entries_from_archive_equal_folder_walk(workdir):  # noqa: F811
    bh = make()
    bh.run(steps=6)
    (workdir / "mu.yaml").write_text(open("input.yaml").read())
    kw = dict(mu_path="mu.yaml", normalize_by="atoms")
    from_folders = get_entries_from_folders("O", "H", base_folders=["opt_folder"],
                                            file_type=("opt.log", "CONTCAR"), **kw)
    from_archive = get_entries_from_archive("O", "H", archive_path="minima", **kw)
    key = lambda e: e.stoich
    assert len(from_folders) == len(from_archive) > 1
    for a, b in zip(sorted(from_folders, key=key), sorted(from_archive, key=key)):
        assert (a.stoich, a.n1, a.n2) == (b.stoich, b.n1, b.n2)
        assert a.energy == pytest.approx(b.energy, abs=1e-6)
