"""Deprecated entry point kept for PR #67 commands. Planning only; it can never start paid work.

Use :mod:`benchmarks.cloud.orchestrate` (and the GitHub Actions workflows in ``.github/workflows/bench-*.yml``)::

    python -m benchmarks.cloud.orchestrate plan --campaign pilot --stage calibration --budget-usd 0.5

The Modal application itself is ``benchmarks/cloud/modal_app.py``; paid execution happens only through the protected
``bench-execute.yml`` workflow after durable ledger admission.
"""
from __future__ import annotations

import argparse
import sys

from benchmarks.cloud import orchestrate


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--campaign", default="pilot")
    ap.add_argument("--stage", default="calibration")
    ap.add_argument("--max-budget-usd", type=float, default=0.0)
    ap.add_argument("--gpu", default="L4")
    ap.add_argument("--out", default="bench-plan")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--execute", action="store_true")
    a, _ = ap.parse_known_args(argv)
    if a.execute:
        print("refused: paid execution runs only through the protected GitHub workflow (bench-execute.yml)")
        return 2
    return orchestrate.main(["plan", "--campaign", a.campaign, "--stage", a.stage, "--budget-usd",
                             str(a.max_budget_usd), "--gpu", a.gpu, "--out", a.out, "--summary", ""])


if __name__ == "__main__":
    sys.exit(main())
