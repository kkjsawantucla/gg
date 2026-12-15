#!/usr/bin/env bash
# Beginner workflow: bulk -> slab -> sites -> transformations -> validate -> preview -> GCBH -> export.
# Runs offline in about a minute with ASE's EMT calculator (energies are only illustrative).
set -euo pipefail
cd "$(dirname "$0")"
rm -rf work && mkdir work && cd work

# 1. import a bulk crystal (any ASE format: CIF, POSCAR, extended XYZ, ...)
python -c "from ase.build import bulk; bulk('Cu', 'fcc', a=3.61).write('Cu.cif')"
gg inspect Cu.cif

# 2. generate a surface slab: Cu(111), 4 layers, 3x3, bottom 2 layers fixed, 10 A vacuum
#    (Miller indices refer to the cell in the file, as in ase.build.surface)
gg generate slab Cu.cif --miller 1 1 1 --list-terminations
gg generate slab Cu.cif --miller 1 1 1 --layers 4 --size 3 3 --fix 2 --vacuum 10 -o slab.extxyz

# 3. identify adsorption and subsurface sites (view: ase gui sites.extxyz)
gg sites slab.extxyz --unique --subsurface -o sites.extxyz

# 4. configure chemical transformations (templates to edit)
gg init . --structure slab.extxyz --force
cp ../transformations.yaml ../input.yaml .

# 5. validate the configuration (exit code 1 on errors)
gg validate input.yaml

# 6. preview candidate structures without any calculation
gg preview transformations.yaml --structure slab.extxyz --count 4 --seed 42 \
   --output candidates.extxyz --html candidates.html --no-images

# 7. run a short GCBH optimization
gg run input.yaml --steps 8

# 8. inspect and export the resulting minima
gg status
gg export -o minima.extxyz --lowest 5
gg report -o report.md
