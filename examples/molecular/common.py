"""Shared helpers of the molecular-fragment examples (Cu(111) slab, printing)."""
from ase.build import fcc111
from ase.constraints import FixAtoms

SITE = {"coordination": [1, 2], "surface": {"element": "Cu", "depth": 1}}


def cu111(n=3, layers=3):
    a = fcc111("Cu", (n, n, layers), vacuum=8, a=3.61)
    a.set_constraint(FixAtoms([i for i, t in enumerate(a.get_tags()) if t > 2]))
    return a


def describe(placement, fragment):
    anchors = ", ".join(f"{fragment.labels[a]}->{'/'.join(map(str, m))}(image {sh})"
                        for a, m, sh in zip(placement.anchor_atoms, placement.site_members, placement.shifts))
    return f"denticity {placement.denticity} {placement.method:6s} rms {placement.residual_rms:.2f}  {anchors}"
