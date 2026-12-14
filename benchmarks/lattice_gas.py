"""Analytic O/Cu(100) lattice-gas calculator with an exactly enumerable ground state.

Energy (eV) of the adsorbates on a *frozen* Cu substrate (Cu atoms feel no force, Cu-Cu is not evaluated):

    E = sum_{O,Cu} Morse(r) + sum_{O<O'} phi(r),   phi(r) = A exp(-r/rho) - B exp(-((r - r2)/w)^2)

phi is repulsive at nearest-neighbour distances and weakly attractive at the second-neighbour distance of the
hollow-site square lattice (distance 3.61 A: the c(2x2) separation), so coverage orders compete: a frustrated, rugged landscape.
It is a *toy*: it is not a model of O on Cu. Because every term is pairwise, the energy of O atoms held at
lattice sites is exactly h_i + W_ij, which gives the whole rigid-lattice spectrum by enumeration
(``enumerate_rigid``); relaxing the lowest rigid configurations gives the reference minimum.
"""
import numpy as np
from ase.build import fcc100
from ase.calculators.calculator import Calculator, all_changes
from ase.constraints import FixAtoms
from ase.neighborlist import neighbor_list

PARAMS = dict(D=0.5, a=1.5, r0=1.95, A=8.4, rho=0.6, r2=3.61, B=0.05, w=0.4, r3=5.1, C=0.08, rc=7.0)


class LatticeGas(Calculator):
    implemented_properties = ["energy", "forces"]

    def __init__(self, **kw):
        super().__init__()
        self.p = {**PARAMS, **kw}

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        p, n = self.p, len(atoms)
        sym = np.array(atoms.get_chemical_symbols())
        i, j, d, D = neighbor_list("ijdD", atoms, p["rc"])
        e, f = 0.0, np.zeros((n, 3))
        oc = (sym[i] == "O") & (sym[j] == "Cu")  # O (i) - Cu (j): each pair appears once with i = O
        x = np.exp(-p["a"] * (d[oc] - p["r0"]))
        e += float(np.sum(p["D"] * ((1 - x) ** 2 - 1)))
        dv = 2 * p["D"] * p["a"] * x * (1 - x)  # dV/dr
        fv = (-dv / d[oc])[:, None] * D[oc]  # force on atom j? D = r_j - r_i ; F_i = +dV/dr * rhat_ij
        np.add.at(f, i[oc], -fv)
        oo = (sym[i] == "O") & (sym[j] == "O") & (i < j)
        r = d[oo]
        g = np.exp(-(((r - p["r2"]) / p["w"]) ** 2))
        g3 = np.exp(-(((r - p["r3"]) / p["w"]) ** 2))
        e += float(np.sum(p["A"] * np.exp(-r / p["rho"]) - p["B"] * g + p["C"] * g3))
        dphi = (-p["A"] / p["rho"] * np.exp(-r / p["rho"]) + p["B"] * g * 2 * (r - p["r2"]) / p["w"] ** 2
                - p["C"] * g3 * 2 * (r - p["r3"]) / p["w"] ** 2)
        fo = (-dphi / r)[:, None] * D[oo]
        np.add.at(f, i[oo], -fo)
        np.add.at(f, j[oo], fo)
        f[sym == "Cu"] = 0.0  # frozen substrate
        self.results = {"energy": e, "forces": f}


def slab(n=4, calc=True):
    s = fcc100("Cu", (n, n, 2), vacuum=5.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag == 2]))
    if calc:
        s.calc = LatticeGas()
    return s


def hollow_sites(n=4, height=0.75):
    """The n*n fourfold hollows of Cu(100) (the only hollow type), as ``[(position, "hollow")]``."""
    s = slab(n, False)
    top = np.array([a.position for a in s if a.tag == 1])
    half = s.cell[0][:2] / n / 2 + s.cell[1][:2] / n / 2
    return [([*(t[:2] + half), t[2] + height], "hollow") for t in top]


def enumerate_rigid(n=4, height=0.75):
    """``(h, W, kinds, positions)``: single-site energies and pair energies of O at the hollow sites
    (rigid lattice; exact for this pairwise calculator)."""
    s0, hs = slab(n), hollow_sites(n, height)
    pos = np.array([p for p, _ in hs]); kinds = [k for _, k in hs]
    from ase import Atoms

    def energy(idx):
        a = s0.copy()
        a += Atoms("O" * len(idx), positions=pos[list(idx)])
        a.calc = LatticeGas()
        return a.get_potential_energy()

    e0, m = energy([]), len(pos)
    h = np.array([energy([i]) - e0 for i in range(m)])
    W = np.zeros((m, m))
    for i in range(m):
        for j in range(i + 1, m):
            W[i, j] = W[j, i] = energy([i, j]) - e0 - h[i] - h[j]
    return h, W, kinds, pos


def rigid_spectrum(h, W, mu, top=300):
    """Omega = E - n mu of all 2^m occupations, returns the ``top`` lowest as (omega, bitmask) arrays."""
    m = len(h)
    states = np.arange(2**m, dtype=np.int64)
    bits = ((states[:, None] >> np.arange(m)) & 1).astype(np.float32)
    e = bits @ h.astype(np.float32) + 0.5 * np.einsum("si,ij,sj->s", bits, W.astype(np.float32), bits)
    omega = e - bits.sum(1) * mu
    order = np.argsort(omega)[:top]
    return omega[order], states[order], bits[order]
