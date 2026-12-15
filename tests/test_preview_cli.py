"""Candidate preview, pattern-search limits, vacancy methods and the ``gg`` command line."""

import json
import os
import numpy as np
import pytest
import yaml
from ase.build import bulk
from ase.io import read

from gg import prepare
from gg.cli import main
from gg.preview import diff_structures, preview, write_candidates
from gg.selection import Context
from gg.transform.patterns import Pattern
from gg.transform.voids import vacancy_sites

CONFIG = {
    "graph": {"max_bond_ratio": 1.2},
    "selections": {"substrate": {"tag": {"min": 1}}, "adsorbate": {"not": "substrate"}, "top": {"surface": "substrate"}},
    "modifiers": {
        "add_O": {"rule": {"actions": [{"add": {"element": "O", "to": {"type": "adsorption", "surface": "top"}}}]}},
        "remove_O": {"preset": "vacancy", "element": "O", "select": "adsorbate"},
    },
}


@pytest.fixture(scope="module")
def slab():
    return prepare.make_slab(bulk("Cu", "fcc", a=3.61), (1, 1, 1), layers=3, vacuum=7, size=(2, 2), fix=1)


def test_preview_reports_changes_duplicates_and_rejections(slab):
    cands = preview(CONFIG, slab, count=6, seed=3)
    adds = [c for c in cands if c.modifier == "add_O"]
    assert {c.status for c in adds} <= {"valid", "duplicate"} and any(c.status == "duplicate" for c in adds)
    v = next(c for c in adds if c.status == "valid")
    assert v.composition == {"O": 1} and len(v.added) == 1 and v.bonds_formed and not v.bonds_broken
    rem = [c for c in cands if c.modifier == "remove_O"]
    assert all(c.status == "rejected" and "pattern not found" in c.reason for c in rem)
    # deterministic
    again = preview(CONFIG, slab, count=6, seed=3)
    assert [c.summary() for c in again] == [c.summary() for c in cands]


def test_preview_match_provenance_and_export(slab, tmp_path):
    with_o = preview(CONFIG, slab, modifiers=["add_O"], count=1, seed=0)[0].atoms
    cand = preview(CONFIG, with_o, modifiers=["remove_O"], count=1, seed=0)[0]
    assert cand.status == "valid" and cand.rule == "O vacancy" and list(cand.match) == ["X"]
    assert cand.removed == [cand.match["X"]]
    n = write_candidates([cand], str(tmp_path / "c.extxyz"))
    back = read(str(tmp_path / "c.extxyz"))
    assert n == 1 and back.info["gg_modifier"] == "remove_O" and back.info["gg_composition"] == "O-1"


def test_diff_detects_replacement_and_motion(slab):
    after = slab.copy()
    after.symbols[0] = "Au"
    after.positions[1] += [0.3, 0, 0]
    d = diff_structures(slab, after)
    assert d["replaced"] == [f"{slab.arrays['gg_id'][0]}:Cu->Au"] and d["moved"] == [int(slab.arrays["gg_id"][1])]


def test_pattern_search_limit_is_reported():
    atoms = bulk("Cu", "fcc", a=3.61).repeat(3)
    ctx = Context(atoms)
    pat = Pattern({"atoms": {"A": "Cu", "B": "Cu", "C": "Cu"}})  # disconnected labels: 27*26*25 matches
    matches = list(pat.iter_matches(ctx, max_steps=500))
    assert pat.stats["truncated"] and len(matches) < 27 * 26 * 25
    # distance windows prune candidates before testing
    pat = Pattern({"atoms": {"A": "Cu", "B": "Cu"}, "distances": [["A", "B", None, 2.7]]})
    n = sum(1 for _ in pat.iter_matches(ctx))
    assert n == 27 * 12 and not pat.stats["truncated"] and pat.stats["steps"] <= 27 + 27 * 13


def test_vacancy_methods_reference_and_lattice():
    ref = bulk("Cu", "fcc", a=3.61, cubic=True).repeat(2)
    ref.rattle(0.15, seed=2)  # distorted
    cur = ref.copy()
    del cur[[3, 10]]
    ctx = Context(cur)
    sites = vacancy_sites(ctx, {"method": "reference", "reference": ref}, "Cu")
    assert len(sites) == 2
    frac = ref.get_scaled_positions()[[3]]
    assert len(vacancy_sites(ctx, {"method": "lattice", "positions": frac.tolist(), "fractional": True}, "Cu")) == 1
    with pytest.raises(ValueError, match="vacancy method"):
        vacancy_sites(ctx, {"method": "magic"}, "Cu")


# ----------------------------------------------------------------------------- CLI
def _gg(*args):
    return main([str(a) for a in args])


def test_cli_workflow(tmp_path, capsys, monkeypatch):
    monkeypatch.chdir(tmp_path)
    bulk("Cu", "fcc", a=3.61).write("Cu.cif")
    assert _gg("generate", "slab", "Cu.cif", "--size", 2, 2, "--layers", 3, "--fix", 1, "-o", "slab.extxyz") == 0
    assert _gg("init", ".") == 0
    assert _gg("init", ".") == 1  # refuses to overwrite
    assert _gg("validate", "input.yaml", "transformations.yaml") == 0
    capsys.readouterr()
    assert _gg("sites", "slab.extxyz", "--unique", "--json", "-o", "sites.extxyz") == 0
    data = json.loads(capsys.readouterr().out)
    assert data["n_sites"] == 4 and os.path.isfile("sites.extxyz")  # 2x2 cell: ontop, bridge, fcc, hcp
    assert _gg("preview", "transformations.yaml", "--structure", "slab.extxyz", "--count", 2, "--seed", 1,
               "-o", "cand.extxyz", "--html", "cand.html", "--no-images") == 0
    assert os.path.isfile("cand.extxyz") and "<table>" in open("cand.html").read()
    assert _gg("preview", "transformations.yaml", "--structure", "slab.extxyz", "--selection", "top", "--json") == 0
    assert _gg("inspect", "slab.extxyz", "--json") == 0
    capsys.readouterr()
    cfg = yaml.safe_load(open("input.yaml"))
    cfg.update(stop_opt=20, fmax=0.2)
    yaml.safe_dump(cfg, open("input.yaml", "w"))
    assert _gg("run", "input.yaml", "--steps", 2) == 0
    capsys.readouterr()
    assert _gg("status", "--json") == 0
    status = json.loads(capsys.readouterr().out)
    assert status["nsteps"] >= 2 and status["archive"]["records"] >= 2
    assert _gg("export", "-o", "minima.extxyz", "--lowest", 2) == 0
    assert len(read("minima.extxyz", ":")) == 2
    assert _gg("report", "-o", "report.md") == 0 and "Lowest minima" in open("report.md").read()


def test_cli_errors_and_exit_codes(tmp_path, capsys, monkeypatch):
    monkeypatch.chdir(tmp_path)
    yaml.safe_dump({"temp": -5, "calculator": "nonexistent"}, open("bad.yaml", "w"))
    assert _gg("validate", "bad.yaml") == 1
    out = capsys.readouterr().out
    assert "temp" in out and "calculator" in out
    yaml.safe_dump({"temp": 500, "fmaxx": 1}, open("warn.yaml", "w"))
    assert _gg("validate", "warn.yaml") == 0 and _gg("validate", "--strict", "warn.yaml") == 1
    assert _gg("inspect", "missing.xyz") == 1
    assert _gg("status") == 1
    assert _gg("run", "bad.yaml") == 1
    with pytest.raises(SystemExit) as exc:
        _gg("generate", "nonsense", "x")
    assert exc.value.code == 2
    assert _gg() == 2
