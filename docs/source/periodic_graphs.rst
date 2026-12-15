Periodic graphs, equivalence and atom identity
==============================================

This page defines the mathematical objects GG 0.8 uses to compare structures. Implementation:
:mod:`gg.graph` (connectivity), :mod:`gg.periodic` (periodic graphs and equivalence),
:mod:`gg.identity` (atom correspondence), :mod:`gg.diff` (graph differences).

Connectivity policy
-------------------

Atoms ``i`` and ``j`` (any periodic image) are bonded when

.. math::

   d_{ij} \le \max\bigl(d_\text{max},\ \lambda\,(r_i + r_j)\bigr)

with covalent radii :math:`r`, ``max_bond`` :math:`d_\text{max}` and ``max_bond_ratio``
:math:`\lambda`. The pair forms a :class:`~gg.graph.ConnectivityPolicy`; one policy is shared by
atom selection, site generation, pattern matching, rule validation, fingerprints, graph
differences and the configuration-space network. Its ``key`` (a hash of the parameters and the
graph-definition version) is stored with every fingerprint, and a network refuses to be reopened
with another policy. A deliberately different policy (for example cation–anion connectivity only,
see ``examples/networks/02_CeO2_vacancies.py``) is declared with ``purpose:``, which is part of the key.

Lattice-labelled quotient graph
-------------------------------

With the cell matrix :math:`\mathbf H` (rows are lattice vectors, ASE convention) and positions
:math:`\mathbf r_i`, the periodic edge set is

.. math::

   E = \{(i, j, \mathbf n) : \mathbf n \in \mathbb Z^3,\ \mathbf d_{ij}(\mathbf n) \text{ bonded}\},
   \qquad \mathbf d_{ij}(\mathbf n) = \mathbf r_j - \mathbf r_i + \mathbf n\mathbf H .

:math:`(i, j, \mathbf n)` and :math:`(j, i, -\mathbf n)` are the same undirected edge. Several edges
between one pair (different :math:`\mathbf n`) and self-image edges :math:`(i, i, \mathbf n \ne 0)`
are kept. Components of :math:`\mathbf n` along non-periodic axes are zero (partial periodicity).
This is the *labelled quotient graph* (voltage graph) of crystal-net theory; the infinite
periodic structure graph is its derived cover [CHK84]_, [DFO03]_, [Sun13]_.

Gauge freedom
~~~~~~~~~~~~~

Representing atom :math:`i` by another periodic copy, :math:`\mathbf r_i \to \mathbf r_i + \mathbf t_i\mathbf H`
(coordinate wrapping), leaves every bond vector unchanged only if the labels change as

.. math::

   (i, j, \mathbf n) \;\to\; (i, j, \mathbf n + \mathbf t_i - \mathbf t_j).

A global translation changes no label. A change of lattice basis :math:`\mathbf H = \mathbf M\mathbf H'`
with :math:`\mathbf M \in GL(3,\mathbb Z)` maps :math:`\mathbf n \to \mathbf n\mathbf M`.

Three levels of equivalence
---------------------------

1. **Quotient isomorphism** (:func:`~gg.periodic.quotient_isomorphic`): an element-preserving
   isomorphism of the finite multigraphs with lattice labels ignored. Necessary but not
   sufficient. Example: a chain along :math:`\mathbf a` and a chain along :math:`\mathbf b` in the
   same cell have identical element labels and edge multiplicities but are different structures.
2. **Periodic graph equivalence** (:func:`~gg.periodic.periodic_equivalence`): a permutation
   :math:`\pi`, shifts :math:`\mathbf t` and a unimodular :math:`\mathbf M` such that

   .. math::

      \{(\pi i, \pi j, \mathbf n\mathbf M + \mathbf t_i - \mathbf t_j)\} = E' \quad\text{(multisets)},

   i.e. an isomorphism of the derived (infinite) graphs that commutes with the translation group.
   The shifts are solved by propagation along a spanning forest with backtracking over parallel
   edges. :math:`\mathbf M` is derived from the two cells (``cell1 = M cell2``); supercell relations
   (:math:`|\det\mathbf M| > 1`) are **excluded**: a structure and its supercell are different
   configurations in GG. Lattice automorphisms (point-group operations) are not searched.
3. **Geometric equivalence** (:func:`~gg.periodic.geometric_equivalence`): the positions agree within
   a tolerance after :math:`\pi`, a global translation and lattice wrapping. Rotations are not
   searched. :func:`~gg.periodic.structural_equivalence` (network default) requires levels 2 *and*
   3 under the **same** correspondence; this keeps graph-identical but geometrically different
   isomers (fcc vs. hcp hollow, tilted vs. upright adsorbates) apart, and also keeps apart
   geometrically similar structures whose labelled connectivity differs.

Fingerprints
~~~~~~~~~~~~

:func:`~gg.periodic.fingerprint` (version ``pg-1``) hashes invariants of all gauge freedoms:
composition, periodic axes, edge count, the Weisfeiler–Lehman hash of the element-labelled quotient
multigraph and, per connected component, the Smith normal form of the lattice spanned by the
component's cycle voltages (computed with tree potentials, hence shift-invariant; Smith invariants
are :math:`GL(\mathbb Z)`-invariant). The rank is the component's periodic dimensionality (0D
molecule, 1D chain, 2D sheet, 3D framework); the invariant factors distinguish e.g. interpenetrated
from single nets. Equal fingerprints are necessary for periodic equivalence and are used only as an
index.

.. list-table:: Established results vs. GG-specific choices
   :header-rows: 1

   * - Concept
     - Status
   * - Quotient (voltage) graphs, derived covers, gauge transformation of labels
     - established crystal-net theory [CHK84]_, [DFO03]_, [Sun13]_
   * - Cycle-voltage lattice rank = periodic dimensionality; Smith invariants
     - established (net topology, integer lattice theory)
   * - Combining a WL hash with voltage-lattice invariants as an index; three-level equivalence with
       a shared correspondence; exclusion of supercells; tolerance choices
     - GG design choices (no novelty claim)

Atom identity
-------------

Atom correspondence between structures is never inferred from positions. :mod:`gg.identity`
records how reliable a correspondence is (``atoms.info["gg_identity"]``):

``verified``
   an explicit mapping, checked for bijectivity and element consistency;
``persistent_id``
   ``gg_id`` identifiers in the same *identity namespace*;
``calculator_order``
   an ``ase-sort.dat`` file, or a calculator declared order-preserving (``order="guaranteed"``);
``assumed_order``
   identical length and element order only — **not** treated as proof for external optimizers;
``unknown``
   no correspondence; fresh identifiers are assigned.

Namespaces (``atoms.info["gg_namespace"]``) are created with the first identifiers and inherited by
copies; identifiers from different namespaces are never matched. Atoms inserted later receive
hashed identifiers (namespace, element, position), so independent insertions in sibling proposals,
walkers or runs do not collide while identical inputs stay reproducible. Identity metadata never
affects structural equivalence; when the network merges a structure into an existing state, the
mapping onto the stored atoms is kept with the discovery event.

Graph differences
-----------------

:func:`gg.diff.graph_diff` compares two structures under a correspondence ``m`` (from identifiers
by default). With :math:`\mathbf w_k = \operatorname{round}(\mathbf f^B_k - \mathbf f^A_{m(k)})` on
periodic axes, an edge :math:`(k, l, \mathbf n)` of B is the edge
:math:`(m(k), m(l), \mathbf n + \mathbf w_l - \mathbf w_k)` of A's frame, so pure re-wrapping gives
an empty difference. The result lists added / removed / substituted atoms, formed and broken
edges, *image changes* (a pair bonded in both structures through different periodic images),
coordination and region changes, displacements (translation separated), collective
rearrangements (connected groups of moved atoms) and the net composition change. The JSON form
(version ``gd-1``) is stored for every network event and is designed as input for future rule
discovery from trajectories (not implemented). The minimum-image convention is used for the
displacement of each atom: a displacement of more than half a cell vector is ambiguous without a
trajectory and is reported as the shorter one.

.. [CHK84] S. J. Chung, Th. Hahn, W. E. Klee, "Nomenclature and generation of three-periodic nets:
   the vector method", *Acta Cryst.* A40 (1984) 42–50.
.. [DFO03] O. Delgado-Friedrichs, M. O'Keeffe, "Identification of and symmetry computation for
   crystal nets", *Acta Cryst.* A59 (2003) 351–360.
.. [Sun13] T. Sunada, *Topological Crystallography*, Springer (2013).
