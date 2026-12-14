
# g(raph) - g(cbh)

gg is an open-source code for building graph-based grand canonical basin hopping calculator

[![Documentation Status](https://readthedocs.org/projects/graph-gcbh/badge/?version=latest)](https://graph-gcbh.readthedocs.io/en/latest/?badge=latest)
[![License: LGPL v2.1+](https://img.shields.io/badge/License-LGPL_v2.1+-blue.svg)](https://www.gnu.org/licenses/old-licenses/lgpl-2.1.html)
[![CI](https://github.com/kkjsawantucla/gg/actions/workflows/ci.yml/badge.svg)](https://github.com/kkjsawantucla/gg/actions/workflows/ci.yml)

**PLEASE NOTE:** The code is currently under active development and is still in beta versions 0.x.x.
See [ROADMAP.md](ROADMAP.md) for planned work and the *Scientific notes* in the documentation
for what GCBH does and does not guarantee (global optimization vs. equilibrium sampling).

## Requirements
- [python](https://www.python.org/) 3.10 or later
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

Development install with the test dependencies, and run the tests (about 10 s)
~~~bash
pip install -e ".[test]"
pytest
~~~

## What is new in 0.5
* Interchangeable modifier-selection policies (`modifier_policy`; default unchanged, UCB/Thompson/contextual are experimental).
* Optional geometry-aware structure uniqueness (`geometry`), calibrated on a labelled benchmark.
* Evaluation counters, and a reproducible benchmark suite in `benchmarks/` (results and caveats in `docs/research/`).

## Usage
For usage check https://graph-gcbh.readthedocs.io/en/latest/index.html

## Cite
K. J. Sawant, P. Sautet, 2025, DOI 10.26434/chemrxiv-2025-t71bx (see also `CITATION.cff`)
