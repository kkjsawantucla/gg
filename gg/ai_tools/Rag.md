# gg (graph-gcbh) RAG Reference

Use this file as retrieval context when prompting an LLM to work with the **gg** package. It summarizes what the library does, its key APIs, and where to look for examples.

## What gg is
- **gg** builds graph-based *grand canonical basin hopping* (GCBH) simulations for surface/cluster chemistry using **ASE** `Atoms` objects.
- The main simulation driver is `gg.gcbh.Gcbh`, which manages basin hopping, logging, and optimization steps.
- Structure modifications (adsorption, removal, swap, replace, cluster moves) are handled by **modifiers** in `gg/modifiers/`.
- Surface site identification is handled by **sites** classes in `gg/predefined_sites.py` and `gg/sites.py`.

## Installation (quick)
```bash
git clone https://github.com/kkjsawantucla/gg.git
cd gg
pip install .
```

## Core entry points
### Simulation driver
- **`gg.gcbh.Gcbh`**: main basin hopping engine.
  - Requires an `ase.Atoms` with a calculator attached.
  - Reads YAML config via `config_file=...`.
  - Use `add_modifier(...)` to register structure modifications.
  - Run with `G.run(steps=...)`.
- **`gg.gcbh.GcbhFlexOpt`**: variant with flexible optimization (see `docs/source/GCBH.rst`).

### Sites (surface selection)
Common choices for identifying surface sites:
- **`gg.predefined_sites.FlexibleSites`**
  - Flexible selection (constraints, tags, COM fraction).
- **`gg.predefined_sites.SurfaceSites`**
  - Uses coordination numbers with `max_coord`.
- **`gg.sites.RuleSites`**
  - Combine multiple rules (see `docs/source/examples.rst`).

#### Defining surface sites by rule type
Use these patterns to tailor site selection to a new system:
- **Center-of-mass (COM) filters**: `FlexibleSites` supports COM fraction filtering to
  focus on atoms near the slab/cluster surface.
- **Atom-type filters**: pass element symbols (e.g., `{"element": ["Cu", "Zn"], "depth": 1}`) to
  modifiers and site classes to target specific surface species.
- **Coordination-based filters**: `SurfaceSites` selects atoms below a coordination
  threshold (via `max_coord`) to capture undercoordinated surface atoms.
- **Rule composition**: `RuleSites` can combine multiple rules (element, coordination,
  distance, tags) in a single selector; see `docs/source/examples.rst` for patterns.

### Modifiers (structure changes)
Modifiers operate on `ase.Atoms` and return a list of modified structures:
- `gg.transform.adsorb(species, denticity, coordination, surface)` (mono-/bi-/N-dentate adsorption; replaces the retired `Add`/`AddBi`)
- `gg.transform.desorb(species, external=...)` (fragment removal; replaces the retired `Remove`)
- `gg.transform.replace`, `swap`, `rattle`, `translate` (element changes, exchanges, displacements)
- `gg.transform.cluster_rotate`, `cluster_translate` (rigid cluster moves)
- `gg.transform.compose` (apply modifiers in sequence)

Each modifier exposes `get_modified_atoms(atoms)`.

### Fragments and anchors
`adsorb` takes a `species` (name such as `"OH"`, `"HCOO"`, `"CO3"`, an `ase.Atoms`, or a `gg.transform.Fragment`),
a `denticity` (number of binding atoms; `None` = any declared anchor set), site `coordination` (1 top, 2 bridge,
3 hollow, 4 four-fold) and a `surface` selection such as `{"element": ["Cu", "Zn"], "depth": 1}`.
Pick the binding atoms explicitly with `anchors=[{"atom": "O"}, {"atom": "O"}]` (labels, indices or elements).

### `gg/data.py` reference (predefined adsorbates + coordination defaults)
`gg/data.py` contains shared data for common adsorbates and coordination limits:
- **`adsorbates`**: dict mapping keys like `"H2"`, `"O2"`, `"OH"`, `"CO"` to
  `ase.Atoms` objects with approximate geometries.
- **`adsorbate_names`**: human-friendly aliases (e.g., `"water"`, `"hydroxyl"`)
  that map to entries in `adsorbates`.
- **`max_coord_arr`**: per-element default max coordination numbers used in
  site-selection heuristics; `MISS` marks undefined values.

If you want to reuse these geometries, import them directly:
```python
from gg.data import adsorbates, adsorbate_names

oh = adsorbates["OH"]
water = adsorbate_names["water"]
```

## Typical workflow (Python)
```python
from ase.io import read
from gg.gcbh import Gcbh
from gg.transform import adsorb, desorb

atoms = read("POSCAR")
atoms.calc = ...  # attach ASE calculator

add_O = adsorb("O", 1, [2, 3], {"element": ["Cu", "Zn"], "depth": 1})
rem_O = desorb("O")

G = Gcbh(atoms, config_file="input.yaml")
G.add_modifier(add_O, "Add O")
G.add_modifier(rem_O, "Remove O")
G.run(steps=1000)
```

## Minimal `run.py` scaffold (from scratch)
Use this as a complete starting point for a new system. Replace the calculator
block and any system-specific settings (surface symbols, adsorbate IDs, etc.).
```python
from ase.io import read
from gg.gcbh import Gcbh
from gg.transform import adsorb, desorb

# 1) Load structure
atoms = read("POSCAR")  # or .xyz/.traj

# 2) Attach calculator (must be set before Gcbh)
# Example placeholder; replace with your calculator of choice
# from ase.calculators.emt import EMT
# atoms.calc = EMT()
atoms.calc = ...  # REQUIRED

# 3-4) Define modifiers (examples); the surface is a selection
add_ads = adsorb("O", 1, [2, 3], {"element": "Cu", "depth": 1})   # adsorbate, denticity, coordination, surface
remove_ads = desorb("O")

# 5) Create driver from YAML config and register modifiers
gcbh = Gcbh(atoms, config_file="input.yaml")
gcbh.add_modifier(add_ads, "Add O")
gcbh.add_modifier(remove_ads, "Remove O")

# 6) Run
gcbh.run(steps=1000)
```

**Required files and inputs**
- `input.yaml` must include `chemical_potential` and GCBH parameters.
- Structure file (`POSCAR`, `.xyz`, `.traj`) must match the calculator.
- Ensure `max_bond_ratio` and site selection parameters reflect your system.

**Common extensions**
- Use `gg.predefined_sites.SurfaceSites` for coordination-based selection.
- Use `adsorb(species, denticity=2, ...)` for bidentate and `denticity=3` for tridentate adsorbates.
- Use `gg.gcbh.GcbhFlexOpt` for flexible optimization workflows.

## Calculator examples (MACE, FAIR-Chem, NequIP)
Attach any ASE-compatible calculator to `atoms.calc` before creating `Gcbh`.

**MACE**
```python
from mace.calculators import mace_mp

# MACE-MP default (downloads model weights if not present)
atoms.calc = mace_mp(model="large", dispersion=True, device="cuda")
```

**FAIR-Chem (Open Catalyst Project models)**
```python
from fairchem.core.models.model_registry import model_name_to_pretrained
from fairchem.core.models.ocp import OCPCalculator

model = model_name_to_pretrained["oc20"]
atoms.calc = OCPCalculator(checkpoint_path=model, cpu=False)
```

**NequIP**
```python
from nequip.ase import NequIPCalculator

atoms.calc = NequIPCalculator.from_deployed_model(
    "path/to/deployed_model.pth",
    device="cuda"
)
```

Notes:
- Exact import paths and model names can vary by release; consult each package’s docs.
- Ensure the calculator supports the elements in your system and any required device/cutoff settings.

## Typical workflow (CLI)
The `bin/` scripts wrap `gg.transform.adsorb`:
- **`add_mono`**: monodentate adsorbate
- **`add_bi`**: bidentate adsorbate

Example:
```bash
add_mono -s POSCAR_Pt -a OH -sc 1 2 3 -aa O
```

## Configuration (YAML)
`Gcbh` reads a YAML config with fields like:
- `temp`, `stop_steps`, `stop_opt`
- `chemical_potential` (required)
- `check_graphs`, `max_bond_ratio`, `initialize`

Example in `docs/source/examples.rst` and `examples/`.

## Output files from a run
Typical outputs for `G.run(...)`:
- `local_minima.traj` (accepted structures)
- `gcbh.log` (run log)
- `gcbh.traj` (all structures)
- `current_status.pkl` (restart state)
- `opt_folder/opt_*` (optimization subfolders)

## Where to find examples
- `docs/source/examples.rst`
- `examples/`

## Updating this RAG on GitHub
- The RAG file lives at `gg/ai_tools/Rag.md`.
- To edit via GitHub’s web UI, open the file in the repository and use the
  “Edit” (pencil) icon, then commit the change in a branch/PR.
- Direct URL pattern: `https://github.com/<org>/<repo>/blob/<branch>/gg/ai_tools/Rag.md`
  (replace org/repo/branch). For this repository, use the main branch.

## Pointers for LLMs
- **Use ASE `Atoms`** as the core object passed through gg APIs.
- **Always attach a calculator** before creating `Gcbh`.
- **Use `FlexibleSites` or `SurfaceSites`** to generate surface atoms rather than hardcoding indices.
- **Modifiers return lists** of candidate structures; gg runs accept/reject via basin hopping.
- For uniqueness and graph-based filtering, see `gg/utils_graph.py` and modifier options like `unique_method`.
