"""Phase diagram: analytic boundaries, robustness, and which calculations may enter."""
import json
import numpy as np
import pytest
import yaml
from ase import Atoms
from gg.phase_diag import PhaseEntry, get_entries_from_folders, get_phase_domains
from gg.reference import ReferenceError


def area(v):
    x, y = v[:, 0], v[:, 1]
    return 0.5 * (np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))  # >0 for CCW order


def three_phases(shift=(0.0, 0.0)):
    """A clean, B = +1 species 1 (formation -1 eV), C = +1 species 2 (formation -1.5 eV).
    Omega_A=0, Omega_B=-1-mu1, Omega_C=-1.5-mu2; boundaries: mu1=-1, mu2=-1.5, mu2=mu1-0.5,
    triple point (-1,-1.5). `shift` is a pure change of origin of mu."""
    sx, sy = shift
    return [PhaseEntry("A", 0 + 0 * sx, 0, 0), PhaseEntry("B", -1 + sx, 1, 0), PhaseEntry("C", -1.5 + sy, 0, 1)]


@pytest.mark.parametrize("shift", [(0.0, 0.0), (-22.0, -8.0), (40.0, 35.0)])
def test_analytic_domains(shift):
    sx, sy = shift
    limits = [[-3 + sx, 1 + sx], [-2 + sy, 2 + sy]]
    d = {e.enid: v for e, v in get_phase_domains(three_phases(shift), limits).items()}
    assert {k: round(area(v), 6) for k, v in d.items()} == {"A": 1.0, "B": 3.0, "C": 12.0}  # CCW + exact
    triple = np.array([-1 + sx, -1.5 + sy])
    for v in d.values():  # the triple point is a vertex of all three domains
        assert np.min(np.linalg.norm(v - triple, axis=1)) < 1e-8


def test_domains_match_brute_force_argmin_for_random_entries():
    rng = np.random.default_rng(5)
    for _ in range(5):
        entries = [PhaseEntry(f"e{i}", rng.uniform(-3, 0), rng.integers(0, 4) / 10, rng.integers(0, 4) / 10)
                   for i in range(8)] + [PhaseEntry("ref", 0.0, 0.0, 0.0)]
        limits = [[-4, 0], [-3, 1]]
        xs, ys = np.meshgrid(np.linspace(*limits[0], 801), np.linspace(*limits[1], 801))
        omega = np.array([e.energy - e.n1 * xs - e.n2 * ys for e in entries])
        winner = omega.argmin(axis=0)
        domains = get_phase_domains(entries, limits)
        total = 0.0
        for e, v in domains.items():
            a = area(v)
            assert a > 0
            total += a
            frac = (winner == [x.enid for x in entries].index(e.enid)).mean()
            assert a / 16.0 == pytest.approx(frac, abs=4e-3)
        assert total == pytest.approx(16.0, rel=1e-9)  # domains tile the box exactly


def test_identical_slopes_keep_only_the_lowest_energy():
    entries = three_phases() + [PhaseEntry("B_worse", -0.5, 1, 0)]
    assert "B_worse" not in {e.enid for e in get_phase_domains(entries, [[-3, 1], [-2, 2]])}


# ---------------------------------------------------------------- which calculations enter
def write_calc(folder, energies, atoms, status=None):
    folder.mkdir(parents=True)
    atoms.write(folder / "CONTCAR", format="vasp")
    (folder / "OSZICAR").write_text("".join(f"   {i+1} F= x E0= {e:.8f}  d E =0\n" for i, e in enumerate(energies)))
    if status:
        (folder / "gg_status.json").write_text(json.dumps({"status": status}))


@pytest.fixture
def runs(tmp_path):
    (tmp_path / "input.yaml").write_text(yaml.safe_dump({"chemical_potential": {"H": -3.0, "O": -5.0}, "substrate_elements": ["Pt"]}))
    cell = [10, 10, 10]  # area 100 A^2
    slab = Atoms("Pt2", positions=[[0, 0, 0], [2.5, 0, 0]], cell=cell, pbc=True)
    with_h = slab + Atoms("H", positions=[[0, 0, 1.5]])
    write_calc(tmp_path / "clean", [-10.0], slab)
    # final energy (-9.0) differs from the lowest (-9.5): only the final one belongs to CONTCAR
    write_calc(tmp_path / "h_ok", [-8.0, -9.5, -9.0], with_h, status="converged")
    write_calc(tmp_path / "h_failed", [-50.0], with_h + Atoms("H", positions=[[0, 0, 3.0]]), status="not_converged")
    write_calc(tmp_path / "h_nan", [float("nan")], with_h + Atoms("O", positions=[[3, 3, 3]]))
    return tmp_path


def entries(runs, **kw):
    return get_entries_from_folders("H", "O", base_folders=[str(runs)], mu_path=str(runs / "input.yaml"), **kw)


def test_only_converged_final_energies_with_correct_normalization_enter(runs):
    by_stoich = {e.stoich: e for e in entries(runs)}
    assert set(by_stoich) == {"Pt2", "HPt2"}                # failed / non-finite calculations are absent
    h = by_stoich["HPt2"]
    assert h.energy == pytest.approx(-9.0 / 100.0)           # final E0, no reference for Pt (substrate)
    assert h.n1 == pytest.approx(1.0 / 100.0) and h.n2 == 0   # one H, per unit area
    assert by_stoich["Pt2"].n1 == 0 and by_stoich["Pt2"].energy == pytest.approx(-0.1)


def test_zero_valued_reference_is_kept(runs):
    assert [e.enid for e in entries(runs, reference=0.0) if e.enid == "Reference"] == ["Reference"]
    assert not [e for e in entries(runs) if e.enid == "Reference"]


def test_dependent_axes_and_unrepresentable_structures_are_not_silently_used(runs):
    cfg = yaml.safe_load((runs / "input.yaml").read_text())
    cfg["chemical_potential"]["H2"] = -6.0  # H and H2 are linearly dependent: slopes ambiguous
    (runs / "input.yaml").write_text(yaml.safe_dump(cfg))
    with pytest.raises(ReferenceError, match="linearly dependent"):
        entries(runs)
