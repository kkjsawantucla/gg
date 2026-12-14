"""Analytic O/Cu(111) lattice-gas calculator with an exactly enumerable ground state.

Energy (eV) of the adsorbates on a *frozen* Cu substrate (Cu atoms feel no force, Cu-Cu is not evaluated):

    E = sum_{O,Cu} Morse(r) + sum_{O<O'} phi(r),   phi(r) = A exp(-r/rho) - B exp(-((r - r2)/w)^2)

phi is repulsive at nearest-neighbour distances and weakly attractive at the second-neighbour distance of the
hollow-site square lattice (distance 3.61 A: the c(2x2) separation), so coverage orders compete: a frustrated, rugged landscape.
It is a *toy*: it is not a model of O on Cu. Because every term is pairwise, the energy of O atoms held at
lattice sites is exactly h_i + W_ij, which gives the whole rigid-lattice spectrum by enumeration
(``enumerate_rigid``); relaxing the lowest rigid configurations gives the reference minimum.
"""
import numpy as np
from ase.build import fcc111
from ase.calculators.calculator import Calculator, all_changes
from ase.constraints import FixAtoms
from ase.geometry import find_mic
from ase.neighborlist import neighbor_list

PARAMS = dict(D=0.5, a=3.0, r0=2.0, A=8.4, rho=0.6, r2=4.42, B=0.08, w=0.4, r3=5.1, C=0.0, rc=7.0, K=5.0, kCu=50.0, rm=3.2)


class LatticeGas(Calculator):
    implemented_properties = ["energy", "forces"]

    def __init__(self, ref=None, **kw):
        """``ref``: ideal Cu positions (in atom order) for the restoring force; ``slab()`` supplies them."""
        super().__init__()
        self.p = {**PARAMS, **kw}
        self._ref = None if ref is None else np.asarray(ref, float).copy()

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        p, n = self.p, len(atoms)
        sym = np.array(atoms.get_chemical_symbols())
        i, j, d, D = neighbor_list("ijdD", atoms, p["rc"])
        e, f = 0.0, np.zeros((n, 3))
        oc = (sym[i] == "O") & (sym[j] == "Cu") & (d < p["rm"])  # O (i) - Cu (j), shifted-force Morse cut at rm
        x = np.exp(-p["a"] * (d[oc] - p["r0"]))
        xm = np.exp(-p["a"] * (p["rm"] - p["r0"]))
        v_cut, dv_cut = p["D"] * ((1 - xm) ** 2 - 1), 2 * p["D"] * p["a"] * xm * (1 - xm)
        e += float(np.sum(p["D"] * ((1 - x) ** 2 - 1) - v_cut - dv_cut * (d[oc] - p["rm"])))
        dv = 2 * p["D"] * p["a"] * x * (1 - x) - dv_cut  # dV/dr
        fv = (-dv / d[oc])[:, None] * D[oc]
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
        # wall: O stays above the slab mid-plane (no adsorption on the lower face; the lattice is the upper face only)
        zmid = atoms.positions[sym == "Cu", 2].mean()
        iO = np.flatnonzero(sym == "O")
        pen = np.clip(zmid - atoms.positions[iO, 2], 0.0, None)
        e += float(p["K"] * np.sum(pen**2))
        f[iO, 2] += 2 * p["K"] * pen
        # substrate: harmonic restoring force to the ideal lattice (first structure seen), modulo a rigid translation,
        # so that Rattle cannot permanently damage the surface; zero for the undisturbed slab
        icu = np.flatnonzero(sym == "Cu")
        if getattr(self, "_ref", None) is None or len(self._ref) != len(icu):
            self._ref = atoms.positions[icu].copy()
        du = find_mic(atoms.positions[icu] - self._ref, atoms.cell, atoms.pbc)[0]
        du = find_mic(du - du.mean(0), atoms.cell, atoms.pbc)[0]
        e += float(0.5 * p["kCu"] * np.sum(du**2))
        f[:] = f
        f[icu] = -p["kCu"] * du
        self.results = {"energy": e, "forces": f}


def slab(n=3, calc=True):
    s = fcc111("Cu", (n, n, 2), vacuum=5.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag == 2]))
    if calc:
        s.calc = LatticeGas(ref=s.positions[[a.symbol == "Cu" for a in s]])
    return s


def hollow_sites(n=3, height=1.366):
    """The 2 n^2 threefold hollows (fcc and hcp types; degenerate here because the O-Cu interaction does not
    reach the second layer), as ``[(position, "hollow")]``. Add finds exactly these with ``surf_coord=[3]``."""
    s = slab(n, False)
    top = np.array([a.position for a in s if a.tag == 1])
    a1, a2 = s.cell[0] / n, s.cell[1] / n
    out = []
    for k in (1, 2):
        shift = k * (a1 + a2) / 3
        out += [([*(t[:2] + shift[:2]), t[2] + height], "hollow") for t in top]
    return out


def enumerate_rigid(n=3, height=1.366):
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
