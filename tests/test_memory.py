"""Search memory (gg.memory): the walker's view of the network replaces the old minima archive."""
import os
import pickle
import numpy as np
import pytest
from ase.build import fcc111, add_adsorbate
from gg.memory import SearchMemory
from gg.network import Network
from gg.phase_diag import get_entries_from_folders, get_entries_from_network
from gg.utils_graph import atoms_to_graph, is_unique_graph
from tests.test_gcbh_search import make

PARAMS = {"method": "fullgraph", "depth": 3, "check_graphs": True}


def graph_of(atoms):
    return atoms_to_graph(atoms, max_bond_ratio=1.2)


def memory(path, params=PARAMS, geometry=None, **kw):
    return SearchMemory(Network(str(path)), graph_of, params, geometry, run="r", walker="0", **kw)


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
    mem = memory(tmp_path / "n.sqlite", dict(PARAMS, method=method, depth=1))
    visited = []
    for a in structures:
        g = graph_of(a)
        expected = is_unique_graph(g, visited, comp_type=method, depth=1)
        assert mem.is_new(g, method, 1) == expected
        if expected:
            visited.append(g)
            mem.add(a, "candidate")
    assert 1 < len(visited) < len(structures)  # the test is not vacuous


def test_reopening_reads_records_but_builds_no_graphs(tmp_path, structures):
    mem = memory(tmp_path / "n.sqlite")
    for a in structures[:20]:
        if mem.is_new(graph_of(a)):
            mem.add(a, "candidate")
    calls = []
    again = SearchMemory(Network(str(tmp_path / "n.sqlite")), lambda a: calls.append(1) or graph_of(a), PARAMS,
                         run="r", walker="0")
    assert len(again) == len(mem) and calls == []  # nothing rebuilt on load
    assert not again.is_new(graph_of(structures[0]))


def test_checkpoint_count_hides_replayed_records_and_replay_is_idempotent(tmp_path, structures):
    mem = memory(tmp_path / "n.sqlite")
    for a in structures[:3]:
        mem.add(a, "candidate")
    n_events = mem.net.n_events()
    again = memory(tmp_path / "n.sqlite", n_records=2)  # checkpoint written before the 3rd record
    assert len(again) == 2 and [r["id"] for r in again.records] == [r["id"] for r in mem.records[:2]]
    rec = again.add(structures[2], "candidate")  # the replayed step writes the same key: no new event
    assert mem.net.n_events() == n_events and rec["structure"] == mem.records[2]["structure"]


def test_memories_are_separated_by_run_and_walker(tmp_path, structures):
    path = tmp_path / "n.sqlite"
    a = memory(path)
    a.add(structures[0], "candidate")
    b = SearchMemory(Network(str(path)), graph_of, PARAMS, run="r", walker="1")
    assert len(b) == 0 and b.is_new(graph_of(structures[0]))
    everyone = SearchMemory(Network(str(path)))
    assert len(everyone) == 1


def test_fresh_run_gets_its_own_run_id(workdir):
    first = make()
    first.run(steps=2)
    fresh = make()  # restart=False in the same directory and database
    assert fresh._net_run != first._net_run and len(fresh.memory) == 1


def test_checkpoint_stores_counts_not_structures(workdir):
    bh = make()
    bh.run(steps=1)
    small = os.path.getsize("current_status.pkl")
    bh.run(steps=6)
    assert os.path.getsize("current_status.pkl") < 1.3 * small
    state = pickle.load(open("current_status.pkl", "rb"))["state"]
    assert state["n_memory"] == len(bh.memory) == 1 + 7 and state["net_run"] == bh._net_run


def test_records_are_complete_and_failures_are_absent(workdir):
    bh = make()
    bh.run(steps=3)
    recs = bh.memory.records
    assert recs[0]["kind"] == "initial" and all(r["kind"] == "minimum" for r in recs[1:])
    for r in recs:
        assert np.isfinite(r["energy"]) and np.isfinite(r["omega"]) and r["seed"] == 11 and r["calculator"] == "EMT"
    assert recs[0]["accepted"] is True
    assert len(bh.memory.structure(recs[1])) == len(bh.memory.structure(recs[1], "proposal"))
    ev = bh.network.event(recs[1]["id"])
    assert ev["kind"] == "transformation" and ev["rule"] == recs[1]["modifier"] and ev["diff_product"] is not None


def test_phase_diagram_entries_from_network_equal_folder_walk(workdir):
    bh = make()
    bh.run(steps=6)
    (workdir / "mu.yaml").write_text(open("input.yaml").read())
    kw = dict(mu_path="mu.yaml", normalize_by="atoms")
    from_folders = get_entries_from_folders("O", "H", base_folders=["opt_folder"],
                                            file_type=("opt.log", "CONTCAR"), **kw)
    from_network = get_entries_from_network("O", "H", network_path="network.sqlite", **kw)
    key = lambda e: e.stoich
    assert len(from_folders) == len(from_network) > 1
    for a, b in zip(sorted(from_folders, key=key), sorted(from_network, key=key)):
        assert (a.stoich, a.n1, a.n2) == (b.stoich, b.n1, b.n2)
        assert a.energy == pytest.approx(b.energy, abs=1e-6)
