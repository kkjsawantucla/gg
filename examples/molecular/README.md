# Molecular fragment examples (GG 0.9)

Runnable, CPU-only (ASE EMT / no calculator); see `docs/source/molecular_placement.rst`.

| script | shows |
|--|--|
| `01_mono_and_bidentate.py` | enumeration, lazy sampling, bounded batches for OH, H2O, CO, formate |
| `02_multidentate.py` | tridentate carbonate (Kabsch), four anchors on a buckled surface, budgets |
| `03_adsorption_desorption_cycle.py` | bundled `fragments` library, exact composition accounting, provenance |
| `04_anchor_exchange_and_diffusion.py` | mode changes, anchor exchange, diffusion with preserved atom ids |
| `05_gcbh_molecular.py` | GCBH with declarative fragment add/remove rules and gas deletion |
| `06_network_adsorption_modes.py` | configuration-space network of adsorption modes and its analysis |
