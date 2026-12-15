import os
import argparse
from ase.io import read
from ase import Atoms

from gg.modifiers import ModifierAdder
from gg.transform import adsorb
from gg.utils_graph import get_unique_atoms


parser = argparse.ArgumentParser(description="Command line utilities")
parser.add_argument(
    "--surface",
    "-surface",
    "-s",
    type=str,
    nargs="+",
    help="Path to surface atoms objects to adsorb",
)

parser.add_argument(
    "--dir",
    "-dir",
    "-d",
    type=str,
    default="above",
    help="Direction of the surface",
)

args = parser.parse_args()


# Exposed Al/Si atoms receive OH, exposed O atoms receive H (fragment placement, gg >= 0.9);
# --dir selects the side of the surface that counts as exposed.
direction = {"above": "z"}.get(args.dir, args.dir)
top = {"depth": {"value": 1, "direction": direction}}
addH = adsorb("H", 1, [1], {"and": [{"element": "O"}, top]}, print_movie=True, unique=False)
addOH = adsorb("OH", 1, [1], {"and": [{"element": ["Al", "Si"]}, top]}, print_movie=True, unique=False)
addH2O = ModifierAdder([addOH, addH], print_movie=True, unique=True, max_bond=2, max_bond_ratio=0.0, unique_method="H")

print("Starting Loop")
traj = []
for surface_name in args.surface:
    atoms = read(surface_name)
    print(f"read atoms at {surface_name}")

    # AddH2O
    add_atoms = addH2O.get_modified_atoms(atoms)
    print(f"Found {len(add_atoms)} atoms")
    traj = traj + add_atoms

print("Generating Unique Sites")
add_atoms = get_unique_atoms(traj, max_bond=2, max_bond_ratio=0, unique_method="H")
print(f"Found {len(add_atoms)} unique atoms")

i = 1
for atoms in add_atoms:
    os.makedirs(f"w_{i}")
    atoms.write(f"w_{i}/POSCAR", format="vasp")
    i += 1
