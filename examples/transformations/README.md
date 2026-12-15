# Declarative transformation examples

Each directory holds a `transformations.yaml` (selections + modifiers), an `input.yaml` for
`Gcbh` (which loads the transformations through `modifiers: transformations.yaml`) and a `run.py`.

```bash
cd 01_Cu111_OH
python run.py              # draw 4 candidates per modifier, write candidates_<name>.traj
python run.py --steps 10   # also run a short seeded Graph-GCBH search
```

| Example | System | Shows | Calculator for `--steps` |
|---|---|---|---|
| `01_Cu111_OH` | Cu(111) + H2O + O | adsorption (`add_fragment` preset via YAML), H2O/OH dissociation and association (rule with reverse, presets), surface <-> subsurface O, O insertion between layers 1 and 2 | EMT |
| `02_CuZn_alloy` | Cu-Zn(111) slab | surface-subsurface and surface-bulk segregation, local/nonlocal swaps, multi-pair exchange, grand-canonical Cu <-> Zn | bookkeeping |
| `03_CeO2_defects` | CeO2(111) | O vacancy (surface, subsurface), refilling, vacancy migration, O interstitial, Frenkel, Schottky, substitution | bookkeeping |
| `04_silica_alumina` | hydroxylated silica on alumina | proton transfer, longer H hops, hydroxyl reorientation, water dissociation, dehydroxylation | bookkeeping |
| `05_ZnO_Cu_interface` | ZnO cluster on Cu | overlayer translation/rotation, island moves, Zn/O site hops, Zn alloying into Cu, Cu adatoms, row shifts, interface rattling, `ClusterRotate` on a selection | bookkeeping |
| `06_supported_PtAu` | Pt-Au particle on Cu(111) | chemical ordering, core/shell exchange, grand-canonical Pt <-> Au, particle translation/rotation and restructuring, `ClusterTranslate` | EMT |

The *bookkeeping* calculator (per-element constant energies, zero forces) only exercises the
workflow (proposals, validation, archive, Omega accounting) where EMT has no parameters; neither it
nor EMT makes the results chemically meaningful. Replace it by your MLIP or DFT calculator for
real searches. A modifier that reports `pattern not found` or `no valid site` has nothing to act on
in that structure (e.g. no subsurface O yet): this is the normal "invalid candidate" outcome, and
`Gcbh` simply picks another modifier.
