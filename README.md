
# g(raph) - g(cbh)

gg is an open-source Python package for finding low-energy structures of surfaces, clusters and adsorbate
layers with **grand canonical basin hopping (GCBH)**. It represents each structure as a graph of its atoms
and bonds, so it can tell structures apart, propose chemically meaningful changes (add, remove, replace,
move or rearrange atoms and molecular fragments) and keep a persistent record of every structure it visits.
It builds on [ASE](https://wiki.fysik.dtu.dk/ase/), so any ASE calculator can be used, and works for periodic
and non-periodic systems.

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

## What you can do with it
* Prepare structures: slabs, adsorption sites, vacancies, dopants, supported particles.
* Define moves declaratively in YAML (graph patterns + actions), including multi-anchor molecular fragments.
* Preview candidate structures, then run GCBH searches with chemical potentials for open-system conditions.
* Explore and analyse the resulting network of structures, export minima and build reports or phase diagrams.

## Usage
Command line: `gg --help`. Python API and documentation: https://graph-gcbh.readthedocs.io/en/latest/index.html

## Cite
K. J. Sawant, P. Sautet, 2025, DOI 10.26434/chemrxiv-2025-t71bx (see also `CITATION.cff`)
