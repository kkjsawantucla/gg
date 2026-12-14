#!/usr/bin/env python3

import os
import argparse
import pandas as pd
from rich.progress import Progress, BarColumn, TextColumn, TimeElapsedColumn

from gg.phase_diag import plot_phase_diagram_from_run

from gg.phase_diag import (
    read_chemical_potential,
    read_substrate_elements,
    read_finished_calculation,
    get_vib_correction,
    SkipCalculation,
)
from gg.reference import get_ref_energy, ReferenceError
from gg.utils import get_area


def collect_energies(
    base_folders,
    mu_path: str = "./input.yaml",
    energy_file: str = "out.log",      # or "out.log"
    structure_file: str = "CONTCAR",   # or "CONTCAR_mlp", etc.
    vib_corrections: dict | None = None,
):
    """
    Walk through base_folders, read energy + stoichiometry, compute formation energy per area (fe).
    Returns a pandas DataFrame with: path, energy, fe, stoichiometry
    """
    mu = read_chemical_potential(mu_path)
    fixed = read_substrate_elements(mu_path)
    rows = []
    candidates = []

    for base in base_folders:
        for root, _, files in os.walk(base):
            if energy_file in files and structure_file in files:
                candidates.append(root)

    with Progress(
        TextColumn("{task.description}"),
        BarColumn(),
        TextColumn("{task.completed}/{task.total}"),
        TimeElapsedColumn(),
    ) as progress:
        task = progress.add_task("Processing structures", total=len(candidates))
        for root in candidates:
            progress.advance(task)
            try:  # final energy of converged calculations only
                atoms, energy = read_finished_calculation(root, (energy_file, structure_file))
                ref_sum = get_ref_energy(mu, atoms.get_chemical_formula(), fixed)
            except (SkipCalculation, ReferenceError) as exc:
                print(f"skipping {root}: {exc}")
                continue
            vib_corr = get_vib_correction(atoms, vib_corrections)
            # grand potential per surface area, consistent with the phase diagram workflow
            fe = (energy - ref_sum + vib_corr) / get_area(atoms)
            rows.append({"path": root, "energy": energy, "fe": fe, "stoichiometry": atoms.get_chemical_formula()})

    df = pd.DataFrame(rows).sort_values(["fe"]).reset_index(drop=True)
    return df


def main():
    p = argparse.ArgumentParser(description="Collect energies to CSV: path, energy, fe, stoichiometry")
    p.add_argument("--folders", nargs="+", default=["./"], help="Base folders to search")
    p.add_argument("--mu", default="./input.yaml", help="YAML with chemical_potential")
    p.add_argument("--energy-file", default="opt.log", help="Energy file name: OSZICAR or out.log")
    p.add_argument("--structure-file", default="CONTCAR", help="Structure file name (e.g., CONTCAR)")
    p.add_argument("--csv", default="energies.csv", help="Output CSV path")
    args = p.parse_args()

    df = collect_energies(
        base_folders=args.folders,
        mu_path=args.mu,
        energy_file=args.energy_file,
        structure_file=args.structure_file,
        vib_corrections=None,  # plug your dict if you use it
    )
    df.to_csv(args.csv, index=False)


if __name__ == "__main__":
    main()
