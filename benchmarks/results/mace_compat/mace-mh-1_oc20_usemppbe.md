## MACE CPU compatibility: `mace-mh-1` head `oc20_usemppbe`

**Result: PASS**

| check | ok | details |
|---|---|---|
| model_identifier | yes | mace_name=mh-1, upstream_url=https://github.com/ACEsuit/mace-foundations/releases/download/mace_mh_1/mace-mh-1.model, registry_url=https://github.com/ACEsuit/mace-foundations/releases/download/mace_mh_1/mace-mh-1.model |
| checkpoint_and_load | yes | sha256=a522eb7f59c7879963d41586528f4980baf33e086c94aa92e3eafdeccad3be47, bytes=59208139, license=see https://github.com/ACEsuit/mace-foundations |
| heads | yes | selected=oc20_usemppbe |
| oh-cu111:energy_forces | yes | energy=-90.88368014986642, fmax=1.0693974990969255, n_atoms=29, model_calls=1 |
| oh-cu111:force_consistency | yes | finite_difference=1.0693383153395075, model=1.0693974990969255, step=0.001 |
| oh-cu111:determinism | yes (info) | energy_repeat=-90.88368014986642, delta=0.0 |
| oh-cu111:relaxation | yes | status=converged, energy=-91.08651982178993, fmax=0.04659753982613423, n_steps=14, n_force_evals=14, model_calls=14, seconds=10.946780465000074, molecular_connectivity_preserved=True, energy_drop=-0.20283967192351327 |
| oh-cu111:descriptors | yes |  |
| formate-cu111:energy_forces | yes | energy=-105.39956274551717, fmax=4.795883880834764, n_atoms=31, model_calls=1 |
| formate-cu111:force_consistency | yes | finite_difference=2.094346671427161, model=2.0943513690526085, step=0.001 |
| formate-cu111:determinism | yes (info) | energy_repeat=-105.39956274551717, delta=0.0 |
| formate-cu111:relaxation | yes | status=unconverged, energy=-106.38147348826622, fmax=0.10681732776835434, n_steps=60, n_force_evals=60, model_calls=60, seconds=59.594125950000034, molecular_connectivity_preserved=True, energy_drop=-0.9819107427490508 |
| formate-cu111:descriptors | yes |  |

Domain note: Multi-head foundation model; one head is trained on surface/catalysis data. The head must be chosen explicitly and its training set checked against the intended chemistry before quantitative use.

Versions: python 3.13.18, platform Linux-6.18.44-fc-v1782-x86_64-with-glibc2.39, machine x86_64, processor x86_64, torch 2.9.1+cu128, mace 0.3.17, ase 3.30.0, numpy 2.5.5, scipy 1.18.1, e3nn 0.4.4, mace-torch 0.3.17, torch_threads 4, cuda_available False
