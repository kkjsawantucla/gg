## MACE CPU compatibility: `mace-omat-0-small`

**Result: PASS**

| check | ok | details |
|---|---|---|
| model_identifier | yes | mace_name=small-omat-0, upstream_url=https://github.com/ACEsuit/mace-mp/releases/download/mace_omat_0/mace-omat-0-small.model, registry_url=https://github.com/ACEsuit/mace-mp/releases/download/mace_omat_0/mace-omat-0-sma |
| checkpoint_and_load | yes | sha256=0abfde07862cf1e93b8b4d03cb702f29ce9c344ff2fc4de2ec0d7166d6c113a5, bytes=67630500, license=ASL (Academic Software License) |
| heads | yes | selected=omat_pbe |
| oh-cu111:energy_forces | yes | energy=-104.03367357797273, fmax=0.8278591056625274, n_atoms=29, model_calls=1 |
| oh-cu111:force_consistency | yes | finite_difference=0.5418453704493231, model=0.5419049852990836, step=0.001 |
| oh-cu111:determinism | yes (info) | energy_repeat=-104.03367357797273, delta=0.0 |
| oh-cu111:relaxation | yes | status=converged, energy=-104.15428952690178, fmax=0.04862194134534492, n_steps=11, n_force_evals=11, model_calls=11, seconds=2.8466040710000016, molecular_connectivity_preserved=True, energy_drop=-0.12061594892904282 |
| oh-cu111:descriptors | yes |  |
| formate-cu111:energy_forces | yes | energy=-118.67356503469219, fmax=4.929829155425026, n_atoms=31, model_calls=1 |
| formate-cu111:force_consistency | yes | finite_difference=1.4125387740904216, model=1.4125437733071178, step=0.001 |
| formate-cu111:determinism | yes (info) | energy_repeat=-118.67356503469219, delta=0.0 |
| formate-cu111:relaxation | yes | status=converged, energy=-119.39057821342993, fmax=0.04427797739300215, n_steps=56, n_force_evals=56, model_calls=56, seconds=14.04632059800008, molecular_connectivity_preserved=True, energy_drop=-0.7170131787377443 |
| formate-cu111:descriptors | yes |  |

Domain note: OMat24: non-equilibrium bulk PBE/PBE+U. Same caveat for surfaces/adsorbates; ASL license (academic, no redistribution).

Versions: python 3.13.18, platform Linux-6.18.44-fc-v1782-x86_64-with-glibc2.39, machine x86_64, processor x86_64, torch 2.9.1+cu128, mace 0.3.17, ase 3.30.0, numpy 2.5.5, scipy 1.18.1, e3nn 0.4.4, mace-torch 0.3.17, torch_threads 4, cuda_available False
