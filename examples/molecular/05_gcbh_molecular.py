"""GCBH with declarative molecular transformations (EMT, a few steps, CPU only).

    python 05_gcbh_molecular.py [--steps 4]
"""
import argparse
import os
import tempfile
from ase.build import fcc111
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms
from ase.optimize import BFGS
from gg.gcbh import Gcbh
from gg.molecular_network import molecular_events, transformation_success_rates
from gg.transform import TransformModifier

ap = argparse.ArgumentParser()
ap.add_argument("--steps", type=int, default=4)
steps = ap.parse_args().steps
os.chdir(tempfile.mkdtemp())
with open("input.yaml", "w", encoding="utf-8") as f:
    f.write("temp: 800\nseed: 5\nfmax: 0.2\nstop_opt: 25\nstop_steps: 1000\nmax_bond_ratio: 1.2\n"
            "substrate_elements: [Cu]\nchemical_potential:\n  O: -4.5\n  H: -3.0\n")
s = fcc111("Cu", (3, 3, 2), vacuum=5.0)
s.set_constraint(FixAtoms([x.index for x in s if x.tag == 2]))
s.calc = EMT()
bh = Gcbh(s, config_file="input.yaml", restart=False, optimizer=BFGS)
site = {"coordination": [1, 2, 3], "surface": {"element": "Cu", "depth": 1}}
bh.add_modifier(TransformModifier({"actions": [{"add_fragment": {"species": "OH", "denticity": 1, "site": site}}]}, seed=1), "add OH")
bh.add_modifier(TransformModifier({"pattern": {"fragment": {"species": "OH", "external": {"allow": ["Cu"]}}},
                                   "actions": [{"remove_fragment": {"select": "one"}}]}, seed=2), "remove OH")
bh.add_delete_gas(["H2"])
bh.run(steps=steps)
print(f"GCBH: {bh.c['nsteps']} steps, minima {len(bh.memory)}")
for rule, r in transformation_success_rates(bh.network).items():
    print(f"  {rule:10s} proposed {r['proposed']} relaxed {r['relaxed']} accepted {r['accepted']} failures {r['failures']}")
print("molecular records:", sum(len(e["records"]) for e in molecular_events(bh.network)))
