## MACE CPU compatibility: `mace-mp-0-small`

**Result: PASS**

| check | ok | details |
|---|---|---|
| model_identifier | yes | mace_name=small, upstream_url=https://github.com/ACEsuit/mace-mp/releases/download/mace_mp_0/2023-12-10-mace-128-L0_energy_epoch-249.model, registry_url=https://github.com/ACEsuit/mace-mp/releases/download/mace_mp_0/2023 |
| checkpoint_and_load | yes | sha256=2ddb079cee0e131eaaf6912ba581b394551ead283e95c99cfe78c605d10b5736, bytes=32581838, license=MIT |
| heads | yes | selected=Default |
| oh-cu111:energy_forces | yes | energy=-112.78162556405638, fmax=0.7779700623376777, n_atoms=29, model_calls=1 |
| oh-cu111:force_consistency | yes | finite_difference=0.15610598972415346, model=0.15618114785164605, step=0.001 |
| oh-cu111:determinism | yes (info) | energy_repeat=-112.78162556405638, delta=0.0 |
| oh-cu111:relaxation | yes | status=converged, energy=-112.94823612928076, fmax=0.04724072657812055, n_steps=9, n_force_evals=9, model_calls=9, seconds=2.234338729000001, molecular_connectivity_preserved=True, energy_drop=-0.16661056522437434 |
| oh-cu111:descriptors | yes |  |
| formate-cu111:energy_forces | yes | energy=-128.36880155143845, fmax=5.19184066822554, n_atoms=31, model_calls=1 |
| formate-cu111:force_consistency | yes | finite_difference=1.0208079601596864, model=1.0208075980270044, step=0.001 |
| formate-cu111:determinism | yes (info) | energy_repeat=-128.36880155143845, delta=0.0 |
| formate-cu111:relaxation | yes | status=converged, energy=-129.0014375366971, fmax=0.03904028607708479, n_steps=44, n_force_evals=44, model_calls=44, seconds=11.772214426999994, molecular_connectivity_preserved=True, energy_drop=-0.632635985258645 |
| formate-cu111:descriptors | yes |  |

Domain note: MPtrj: PBE/PBE+U relaxation trajectories of bulk crystals. Surfaces and molecular adsorbates are out of the training distribution; adsorption energies are known to be systematically underbound/softened. Adequate for pipeline and throughput calibration, not for quantitative formate binding energies.

Versions: python 3.13.18, platform Linux-6.18.44-fc-v1782-x86_64-with-glibc2.39, machine x86_64, processor x86_64, torch 2.9.1+cu128, mace 0.3.17, ase 3.30.0, numpy 2.5.5, scipy 1.18.1, e3nn 0.4.4, mace-torch 0.3.17, torch_threads 4, cuda_available False
