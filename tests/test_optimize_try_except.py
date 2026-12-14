import os
from gg.gcbh import Gcbh
from ase import Atoms
from ase.calculators.emt import EMT


def test_optimize_handles_exception(tmp_path):
    class BoomOptimizer:
        def __init__(self, atoms, logfile=None):
            self.nsteps = 0
        def run(self, fmax=None, steps=None):  # pragma: no cover - raises intentionally
            raise RuntimeError("boom")

    atoms = Atoms("H", positions=[[0, 0, 0]], cell=[6, 6, 6])
    atoms.calc = EMT()

    config = tmp_path / "config.yaml"
    config.write_text("chemical_potential:\n  H: 0\ninitialize: false\n")

    oldcwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        bh = Gcbh(atoms, config_file=str(config), optimizer=BoomOptimizer)
        result = bh.optimize(atoms)
    finally:
        os.chdir(oldcwd)

    # an explicit outcome, not a sentinel energy
    assert not result.ok and result.status == "failed" and result.energy is None
    assert "boom" in result.message
    assert (tmp_path / "opt_folder" / "opt_1" / "gg_status.json").exists()
    assert not (tmp_path / "opt_folder" / "opt_1" / "CONTCAR").exists()
