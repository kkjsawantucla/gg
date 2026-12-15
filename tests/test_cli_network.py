"""gg grammar / explore / network commands (JSON output, exports, errors)."""
import json
import os
import pytest
import yaml
from ase.build import fcc111
from gg.cli import main

EXPLORE = {
    "structure": "slab.extxyz", "calculator": "emt", "fmax": 0.2, "stop_opt": 30,
    "graph": {"max_bond_ratio": 1.2},
    "grammar": {"libraries": ["bundled:defects"],
                "rules": {"top_Au": {"preset": "substitution", "element": "Cu", "new_element": "Au",
                                     "select": {"layer": 1}}}},
    "network": {"database": "configurations.sqlite"},
    "exploration": {"strategy": "bfs", "rules": ["top_Au"], "max_depth": 2, "run": "demo"},
    "compute": {"max_force_evaluations": 5000},
}


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    s = fcc111("Cu", (2, 2, 2), vacuum=6.0)
    s.set_tags([1] * len(s))
    s.write("slab.extxyz")
    with open("explore.yaml", "w") as f:
        yaml.safe_dump(EXPLORE, f)
    return tmp_path


def _json(capsys, *argv):
    capsys.readouterr()
    code = main([str(a) for a in argv] + ["--json"])
    return code, json.loads(capsys.readouterr().out)


def test_grammar_commands(workdir, capsys):
    code, data = _json(capsys, "grammar", "validate", "explore.yaml")
    assert code == 0 and data["ok"] and data["rules"] == 7
    code, rows = _json(capsys, "grammar", "list", "explore.yaml")
    assert {r["name"] for r in rows} >= {"top_Au", "vacancy_formation"}
    code, info = _json(capsys, "grammar", "inspect", "explore.yaml", "--name", "top_Au")
    assert info[0]["deterministic"] is True
    code, prev = _json(capsys, "grammar", "preview", "explore.yaml", "--structure", "slab.extxyz", "--name", "top_Au",
                       "--count", "2", "-o", "cand.extxyz")
    assert code == 0 and all(r["status"] == "valid" for r in prev) and os.path.isfile("cand.extxyz")
    with open("bad.yaml", "w") as f:
        yaml.safe_dump({"composites": {"x": ["y"], "y": ["x"]}}, f)
    code, bad = _json(capsys, "grammar", "validate", "bad.yaml")
    assert code == 1 and "recursive" in bad["errors"][0]


def test_explore_resume_and_network_commands(workdir, capsys):
    code, rep = _json(capsys, "explore", "explore.yaml", "--max-expansions", "1")
    assert code == 0 and rep["stopped"] == "max_expansions"
    assert main(["explore", "explore.yaml"]) == 1  # run exists: must resume explicitly
    code, rep = _json(capsys, "explore", "resume", "explore.yaml")
    assert code == 0 and rep["states"] >= 3 and rep["open_frontier"] == 0
    code, info = _json(capsys, "network", "info", "configurations.sqlite")
    assert info["runs"] == ["demo"] and info["rules"][0]["rule"] == "top_Au"
    code, states = _json(capsys, "network", "states", "configurations.sqlite", "--lowest", "2", "--mu", "{Au: -1, Cu: 0}")
    assert len(states) == 2 and states[0]["omega"] <= states[1]["omega"]
    sid = states[-1]["id"]
    code, chain = _json(capsys, "network", "trace", "configurations.sqlite", "--state", sid)
    assert chain and chain[-1]["product"] == sid
    code, hits = _json(capsys, "network", "query", "configurations.sqlite", "--motif", "{atoms: {A: {element: Au}}}")
    assert hits and all(h["matches"] >= 1 for h in hits)
    code, chk = _json(capsys, "network", "check", "configurations.sqlite")
    assert code == 0 and chk["ok"]
    for out in ("s.extxyz", "s.csv", "n.graphml", "r.html", "s.json"):
        assert main(["network", "export", "configurations.sqlite", "-o", out]) == 0 and os.path.getsize(out) > 0
    assert main(["network", "export", "configurations.sqlite", "--what", "transitions", "-o", "t.csv"]) == 0
    assert main(["network", "info", "missing.sqlite"]) == 1
