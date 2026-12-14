Scientific notes
================

.. contents::
    :local:

Grand potential and reservoirs
------------------------------

Everywhere (``Gcbh``, ``gg.phase_diag``) the quantity that is minimized is

.. math::

    \Omega = E - \sum_s n_s \mu_s \;(+\, E_\mathrm{vib}),

with ``chemical_potential`` mapping a reservoir species :math:`s` (element or formula) to the energy of one
formula unit and :math:`n_s` the number of formula units of :math:`s` the structure contains. :math:`n_s` is the exact
solution of the stoichiometry equations (:mod:`gg.reference`):

* A structure that cannot be written exactly with the reservoir species (an ``H`` atom with only ``H2O``)
  is an error. Earlier versions returned a least-squares projection without warning.
* Linearly dependent reservoirs (``H2``, ``O2``, ``H2O``) require consistent potentials
  (:math:`\mu_{H_2O} = \mu_{H_2} + \tfrac12 \mu_{O_2}`), otherwise :math:`\Omega` would depend on an arbitrary decomposition.
  Phase diagram axes additionally need independent species.
* Elements in no reservoir are the **fixed substrate**; they shift :math:`\Omega` by a constant. Declare them with
  ``substrate_elements`` to turn a forgotten chemical potential into an error.

``Gcbh`` stores and compares the **total** :math:`\Omega`. ``area: true`` only adds the per-area value to the log.
The phase diagram normalizes energies *and* slopes by area (or atom count) consistently.

Optimization temperature vs. physical temperature
-------------------------------------------------

``temp`` is the temperature of the Metropolis walker, an algorithmic parameter that is adapted (``adapt_temp``) to
keep a useful acceptance ratio. The physical temperature and pressure only enter through the chemical potentials
:math:`\mu(T,p)` you supply (e.g. from thermochemistry); ``physical_temperature`` is recorded as metadata only.

Global optimization, not equilibrium sampling
---------------------------------------------

Graph-GCBH finds low-:math:`\Omega` structures. It is **not** a grand-canonical Monte Carlo sampler: moves are not
microscopically reversible, proposals are filtered by graph novelty, the temperature is adapted and every state is a relaxed minimum,
so visit frequencies do not follow :math:`\exp(-\Omega/k_BT)`. Use the minima it finds as candidates for phase
diagrams (:mod:`gg.phase_diag`) or free-energy corrections, not as a thermodynamic ensemble.

Graph filter and the minimum archive
------------------------------------

A proposal whose graph is isomorphic (``graph_method``) to a graph in the archive is not relaxed again. The archive holds
graphs of **successfully relaxed** structures (proposal and relaxed graph); failed or unconverged relaxations are only
logged, so a structural class is never excluded because one relaxation failed. Geometric moves (``Rattle``, ``Translate``) keep
the bond graph and therefore bypass the filter (``graph_filter = False``); their result is still compared by its energy.

The full-graph criterion compares Weisfeiler-Lehman fingerprints and then confirms with exact isomorphism; the
local-subgraph criterion uses the same fingerprint idea on rooted subgraphs of radius ``depth`` around the chosen atoms.

Known limitations
-----------------

* ``NeighborList(natural_cutoffs)`` limits the search radius to roughly the sum of covalent radii plus 0.3 Å, so a large
  ``max_bond_ratio`` does not create bonds beyond that radius.
* Graphs are purely topological: sites that differ only geometrically (for example fcc vs. hcp on thick slabs
  once bonding beyond the first shell is ignored) can collapse to one graph.
* With ``print_movie=False`` modifiers sample uniformly over *all* symmetry-equivalent placements; ``unique`` only
  applies when ``print_movie=True``.
* ``ClusterTranslate``/``ClusterRotate`` collision handling assumes an orthogonal cell.
* For ``vasp_opt`` and external optimizers without forces, convergence is that of the calculator/script.

Changes of scientific behaviour in 0.2.0
----------------------------------------

See the pull request description; in short: Metropolis uses total :math:`\Omega` (matters for ``area: true``);
unrepresentable compositions are errors; ``Rattle``/``Translate`` work with ``check_graphs: true``; ``ClusterRotate``
honours ``rotate_vector`` and both rotation senses; ``ClusterTranslate`` is symmetric; the local-subgraph criterion is
applied consistently; phase diagrams use final energies of converged calculations.
