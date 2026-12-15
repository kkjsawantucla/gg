"""Monodentate and bidentate adsorption: enumerate, sample lazily, take a bounded batch.

    python 01_mono_and_bidentate.py
"""
import numpy as np
from common import cu111, describe, SITE
from gg.transform import Fragment, FragmentPlacer

a = cu111()
for name, d in (("OH", 1), ("H2O", 1), ("CO", 1), ("HCOO", 2)):
    pl = FragmentPlacer(a, name, denticity=d, site=SITE)
    allp = pl.enumerate(unique=True)
    print(f"{name:5s} denticity {d}: {len(allp)} unique placements; nodes {pl.stats['nodes']}, "
          f"pruned {pl.stats['pruned_pair']}, contact-rejected {pl.stats['rejected_contact']}")

f = Fragment.from_name("HCOO")
pl = FragmentPlacer(a, f, denticity=2, site=SITE, orientation="sampled", n_orient=6)
rng = np.random.default_rng(0)
print("one sample :", describe(pl.sample_one(rng), f))
print("batch of 3 :")
for p in pl.batch(3, rng):
    print("   ", describe(p, f))
