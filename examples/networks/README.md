# Configuration-space network examples (GG 0.8)

| Script | Demonstrates | Energies |
|---|---|---|
| `00_synthetic_ring.py` | exact enumeration of a finite space (9 necklace states), duplicate handling, interrupt/resume, budget truncation | none |
| `01_Cu111_OH.py` | composed adsorption (`hydroxyl` = O + bound H + relax), dissociation, subsurface migration, Omega-ordered search, re-ranking at new mu | ASE EMT (toy for O/H) |
| `02_CeO2_vacancies.py` | vacancy network with correlated divacancies; exact enumeration down to Ce4O6 | synthetic bond model |
| `03_CuZnO_interface.py` | Zn segregation, oxidation composite, variable composition, phase diagram from discovered states | synthetic bond model |
| `04_silica_alumina.py` | proton transfer and Al/Si exchange on a noncrystalline periodic graph, motif queries | synthetic bond model |

Run any script from a scratch directory (it writes a `*.sqlite` network there), e.g.

    python 01_Cu111_OH.py --evals 500
    gg network info cu111_oh.sqlite
    gg network export cu111_oh.sqlite -o report.html

`toy.py` holds `BondModelEvaluator`, a deliberately synthetic bond-counting energy used where EMT has
no parameters. None of these numbers are physically validated catalytic predictions; the examples
show the workflow (grammar → exploration → network → thermodynamic re-ranking).
