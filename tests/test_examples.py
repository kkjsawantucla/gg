"""Smoke test: every declarative-transformation example generates valid candidates (no calculator)."""
import glob
import os
import subprocess
import sys
import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..", "examples", "transformations")
EXAMPLES = sorted(glob.glob(os.path.join(ROOT, "0*", "run.py")))


@pytest.mark.parametrize("script", EXAMPLES, ids=[os.path.basename(os.path.dirname(e)) for e in EXAMPLES])
def test_example_generates_candidates(script, tmp_path):
    out = subprocess.run([sys.executable, script, "-n", "1", "--no-write"], cwd=tmp_path,
                         capture_output=True, text=True, timeout=300, check=True).stdout
    rows = [line.split() for line in out.splitlines() if line and not line.startswith(("modifier", "intact", "slab"))]
    valid = [int(r[1]) for r in rows if len(r) > 1 and r[1].isdigit()]
    assert valid and sum(valid) >= len(valid) // 2  # most modifiers find something to do


def test_example_gcbh_run_with_emt(tmp_path):
    script = os.path.join(ROOT, "01_Cu111_OH", "run.py")
    out = subprocess.run([sys.executable, script, "-n", "1", "--no-write", "--steps", "2"], cwd=tmp_path,
                         capture_output=True, text=True, timeout=300, check=True).stdout
    assert "GCBH: 3 steps" in out


NETWORK = os.path.join(os.path.dirname(__file__), "..", "examples", "networks")
NETWORK_EXAMPLES = sorted(glob.glob(os.path.join(NETWORK, "0*.py")))


@pytest.mark.parametrize("script", NETWORK_EXAMPLES, ids=[os.path.basename(e) for e in NETWORK_EXAMPLES])
def test_network_example_runs(script, tmp_path):
    evals = {"00": "6", "01": "150", "02": "100000", "03": "30", "04": "15"}[os.path.basename(script)[:2]]
    out = subprocess.run([sys.executable, script, "--evals", evals], cwd=tmp_path, capture_output=True, text=True,
                         timeout=300, check=True).stdout
    assert "integrity: OK" in out or "OK: exact enumeration" in out


MOLECULAR = os.path.join(os.path.dirname(__file__), "..", "examples", "molecular")
MOLECULAR_EXAMPLES = sorted(glob.glob(os.path.join(MOLECULAR, "0*.py")))
MARKERS = {"01": "HCOO  denticity 2", "02": "4-anchor", "03": "net change none", "04": "atom ids preserved: True",
           "05": "GCBH:", "06": "integrity: OK"}


@pytest.mark.parametrize("script", MOLECULAR_EXAMPLES, ids=[os.path.basename(e) for e in MOLECULAR_EXAMPLES])
def test_molecular_example_runs(script, tmp_path):
    out = subprocess.run([sys.executable, script], cwd=os.path.dirname(script), capture_output=True, text=True,
                         timeout=600, check=True).stdout
    assert MARKERS[os.path.basename(script)[:2]] in out
