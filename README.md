
# g(raph) - g(cbh)

gg is an open-source code for building graph-based grand canonical basin hopping calculator

[![Documentation Status](https://readthedocs.org/projects/graph-gcbh/badge/?version=latest)](https://graph-gcbh.readthedocs.io/en/latest/?badge=latest)
[![License: LGPL v2.1+](https://img.shields.io/badge/License-LGPL_v2.1+-blue.svg)](https://www.gnu.org/licenses/old-licenses/lgpl-2.1.html)
[![CI](https://github.com/kkjsawantucla/gg/actions/workflows/ci.yml/badge.svg)](https://github.com/kkjsawantucla/gg/actions/workflows/ci.yml)

**PLEASE NOTE:** The code is currently under active development and is still in beta versions 0.x.x.
See [ROADMAP.md](ROADMAP.md) for planned work and the *Scientific notes* in the documentation
for what GCBH does and does not guarantee (global optimization vs. equilibrium sampling).

## Requirements
- [python](https://www.python.org/) 3.13 or later
- [numpy](https://numpy.org/doc/stable/reference/), [scipy](https://scipy.org/), [pandas](https://pandas.pydata.org/), [matplotlib](https://matplotlib.org/)
- [ase](https://wiki.fysik.dtu.dk/ase/) (>= 3.22)
- [networkx](https://networkx.org/)
- [PyYAML](https://pyyaml.org/), [rich](https://rich.readthedocs.io/)

The core package works fully offline. The optional natural-language code-generation helpers
in `gg.ai_tools` need `pip install ".[ai]"` (OpenAI client and `OPENAI_API_KEY`).

## Installation
Clone Directory
~~~bash
git clone https://github.com/kkjsawantucla/gg.git
~~~

Install using pip
~~~bash
cd gg/
pip install .
~~~

Install using uv
~~~bash
cd gg/
uv pip install .
~~~

Development install with the test dependencies, and run the tests (a few minutes)
~~~bash
pip install -e ".[test]"
pytest
~~~

## Quick start (no Python needed)
~~~bash
gg generate slab Cu.cif --miller 1 1 1 --layers 4 --size 3 3 --fix 2 -o slab.extxyz
gg sites slab.extxyz --unique --subsurface -o sites.extxyz      # view with: ase gui sites.extxyz
gg init . --structure slab.extxyz                                # template input.yaml + transformations.yaml
gg validate input.yaml                                           # path-specific errors before any calculation
gg preview transformations.yaml --structure slab.extxyz --count 5 --seed 42 -o candidates.extxyz
gg run input.yaml --steps 50                                     # calculator: emt / module:factory / script
gg status && gg export -o minima.extxyz --lowest 10 && gg report -o report.html
~~~
A complete, runnable version is in `examples/tutorial/`. Everything works offline.

## What is new in 0.9: multi-anchor molecular fragments

`Fragment` (any molecule, radical, inorganic unit or cluster with labelled atoms and one or more anchor sets) and
`FragmentPlacer` generalise the original mono- and bidentate `Add`/`AddBi` algorithms to **N anchors on periodic
structures**: pairwise-pruned, image-consistent compatibility search, Kabsch alignment for three or more anchors,
lazy / exhaustive / unique / bounded-batch modes with explicit budgets, and an optional strain-bounded flexible refinement (`geometry: flexible`). The grammar gains `add_fragment`,
`remove_fragment`, `move_fragment` and `reanchor_fragment` (adsorption-mode changes, anchor exchange, molecular
diffusion), `pattern: {fragment: ...}` with external-neighbour restrictions, the `bundled:fragments` rule library,
molecular provenance in the configuration-space network (`gg.molecular_network`) and fragment-based gas deletion in
`Gcbh`. See `docs/source/molecular_placement.rst`, `examples/molecular/` and `benchmarks/molecular_placement.py`.
The `gg.modifiers` package is retired: `Add`/`AddBi`/`Remove` are `gg.transform.adsorb` / `desorb`, and `Replace`, `Swap`, `Rattle`, `Translate`, `ClusterRotate`, `ClusterTranslate`, `ModifierAdder` are `replace`, `swap`, `rattle`, `translate`, `cluster_rotate`, `cluster_translate`, `compose`; the audit found defects in them
(oblique-cell minimum image, spurious hollow sites, bridge reference point) that are documented there.

## What is new in 0.8: periodic graph grammar and configuration-space networks

* **One connectivity policy** (`gg.graph.ConnectivityPolicy`) for selections, sites, patterns, validation,
  fingerprints, differences and networks; the historical uniqueness-only bond ceiling is gone.
* **Periodic graph equivalence** (`gg.periodic`): lattice-labelled quotient graphs `(i, j, n)`, gauge-invariant
  fingerprints, and three explicit levels (quotient isomorphism, periodic-graph equivalence, geometric equivalence).
* **Atom identity levels and namespaces** (`gg.identity`): explicit, persistent-id, calculator-order, *assumed* order,
  unknown; element order alone is no longer treated as proof of identity.
* **Composable grammar** (`gg.transform.grammar`): sequence, choice, if, parallel (conflict detection), bounded repeat,
  inverse, relax boundaries, hierarchical reuse; versioned, hashed, parameterised rules and bundled rule libraries.
* **Persistent network** (`gg.network`, SQLite): states, physical energies, transformation events with full provenance,
  layered deduplication, idempotent multi-process writes; shared by GCBH, population walkers and exploration.
  It replaces the minima archive: each walker's search memory (`gg.memory`, visited filter, novelty, records) is
  a view of the network (`network.sqlite` in the run directory by default).
* **Graph differences** (`gg.diff`), **bounded exploration** (`gg.explore`: BFS/DFS/best-first/grand-potential, exact
  enumeration reporting, resume), **thermodynamic re-ranking** (`gg.thermo`), **budgets** (`gg.budget`), **analysis**
  (`gg.analysis`) and the CLI commands `gg grammar`, `gg explore`, `gg network`.
* Examples in `examples/networks/`; documentation pages *Periodic graphs*, *Transformation grammar*,
  *Configuration-space networks*, *Related work*. Breaking changes: `docs/source/migration.rst`.

## What is new in 0.7: consolidation and usability
* **One graph implementation** (`gg.graph`) for uniqueness, archive fingerprints, sites, selections and
  transformations; exact periodic connectivity for small, triclinic and partially periodic cells
  (multi-image and self-image bonds), identical edges to 0.6 on previously supported structures,
  versioned fingerprints (old archives are re-fingerprinted, never misread).
* **Persistent atom identities** (`gg.identity`): ids, tags, constraints, magnetic moments, charges and
  custom arrays survive the archive, `.traj`/extended XYZ, external optimizer scripts and VASP output
  (sidecar + `ase-sort.dat`); correspondence is never guessed from positions.
* **Configuration validation** (`gg.validate`, `gg validate`): every key, selection, label, action,
  preset, modifier argument, chemical potential, calculator and referenced file, with configuration
  paths and spelling suggestions; `Gcbh` refuses invalid inputs before generating anything.
* **`gg` command line**: init, validate, run, resume, status, inspect, sites, preview, generate,
  export, phase-diagram, report.
* **Structure preparation** (`gg.prepare`): slabs for any Miller index, terminations, symmetric slabs,
  layers, constraints, ontop/bridge/hollow/fourfold sites (image-aware, grouped by environment),
  subsurface/interstitial/vacancy sites, vacancies, dopants, coverages, supported particles, overlayers.
* **Candidate preview** (`gg.preview`, `gg preview`): matched patterns, added/removed/replaced/moved
  atoms, composition and bond changes, duplicates and rejection reasons, extended XYZ / HTML output.
* Pattern search bounds (`max_search`) and vacancy detection by reference structure or user lattice.
* See *Migration and compatibility notes* in the documentation for behaviour changes.

## What is new in 0.6: declarative chemical transformations
* **Atom selection language** (`gg.selection`): elements, tags, persistent ids, layers, exposure depth
  (surface / subsurface / bulk, also for particles), coordination, graph neighbourhoods, distances,
  coordinate ranges and Boolean combinations; regions are recomputed after reconstructions, and the
  same element may occur in the substrate and in mobile species. Every existing modifier can use it
  through `SelectionSites`.
* **Declarative transformation engine** (`gg.transform`): graph patterns + actions (remove, replace,
  swap, add, move, bond, translate, rotate, rattle) + validators (overlap, protected atoms, composition,
  reservoirs, expected connectivity), forward/reverse rules, YAML configuration (`gg.config`,
  `modifiers:` key of the `Gcbh` input).
* **Sites beyond the surface**: adsorption sites from graph cliques, Delaunay interstitial voids
  (tetrahedral, octahedral, general; subsurface filters) and vacancy sites without a reference lattice.
* **Presets** for defects (vacancies, interstitials, Frenkel, Schottky, migration), molecules
  (dissociation, association, proton transfer), alloys (segregation, ordering, exchanges) and
  collective reconstructions (layer/overlayer/cluster moves, rows, adatoms, islands).
* **Breaking:** restarting from checkpoints written by gg < 0.3 (before the minima archive) is no
  longer supported; finish such runs with gg 0.5 or start a new run.
* Six runnable examples in `examples/transformations` (Cu(111)+O/H, Cu-Zn, CeO2, silica-alumina,
  ZnO/Cu, supported Pt-Au). See *Declarative transformations* in the documentation.

## What is new in 0.5
* Interchangeable modifier-selection policies (`modifier_policy`; default unchanged, UCB/Thompson/contextual are experimental).
* Optional geometry-aware structure uniqueness (`geometry`), calibrated on a labelled benchmark.
* Evaluation counters, and a reproducible benchmark suite in `benchmarks/` (results and caveats in `docs/research/`).
  Cloud MLIP benchmarks run from one GitHub Actions workflow, *gg — Run Benchmark* (dry-run / run / resume),
  with a durable expenditure ledger; see `benchmarks/cloud/OPERATIONS.md`.

## Usage
Command line: `gg --help`. Python API and documentation: https://graph-gcbh.readthedocs.io/en/latest/index.html

## Cite
K. J. Sawant, P. Sautet, 2025, DOI 10.26434/chemrxiv-2025-t71bx (see also `CITATION.cff`)
