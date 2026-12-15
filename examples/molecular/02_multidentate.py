"""Tridentate carbonate and a four-anchor cluster on a buckled surface (Kabsch alignment, residual limits).

    python 02_multidentate.py
"""
import numpy as np
from ase import Atoms
from common import cu111, describe
from gg.transform import Fragment, FragmentPlacer, SearchBudget

a = cu111()
co3 = Fragment.from_name("CO3")
pl = FragmentPlacer(a, co3, denticity=3, site={"coordination": [1], "surface": {"element": "Cu", "depth": 1}},
                    pair_tolerance=0.3, max_residual=1.0)
res = pl.enumerate(unique=True)
print(f"carbonate, 3 anchors: {len(res)} unique placements; assignments examined {pl.stats['nodes']}, "
      f"pruned by pairwise distances {pl.stats['pruned_pair']}")
print("best   :", describe(min(res, key=lambda p: p.residual_rms), co3))

rng = np.random.default_rng(3)
b = cu111(4)
pos = b.positions.copy()
pos[b.get_tags() == 1] += rng.normal(0, 0.15, (16, 3))
b.positions = pos
quad = Fragment(Atoms("Si4", positions=[[1, 1, 0], [-1, 1, 0], [-1, -1, 0], [1, -1, 0]]), anchors=[[0, 1, 2, 3]], name="Si4")
pl = FragmentPlacer(b, quad, denticity=4, site={"coordination": [1], "surface": {"element": "Cu", "depth": 1}},
                    pair_tolerance=0.4, max_residual=1.2, contact_error=0.5, budget=SearchBudget(max_nodes=50000))
for p in pl.batch(3):
    print("4-anchor:", describe(p, quad))
print("budget used:", pl.stats["nodes"], "of 50000 nodes; truncated =", pl.stats["truncated"])
