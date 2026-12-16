Context-dependent proposals
===========================

The experimental functions in gg.context operate on caller-matched local
motifs. Keep observations separate for independent searches. No files are
loaded or written. Assign persistent IDs before copying structures.

.. code-block:: python

   from ase import Atoms
   from gg.context import observe, propose, project_contacts
   from gg.graph import ConnectivityPolicy
   from gg.selection import ensure_ids

   a = Atoms("HCCN", positions=[[0.5, 0.6, 0], [0, 0, 0],
                               [1, 0, 0], [2, 0, 0]])
   ensure_ids(a)
   settings = dict(mobile=[0], supports=[1, 2, 3], normal=[0, 0, 1],
                   policy=ConnectivityPolicy(max_bond=1.1, max_bond_ratio=0))
   history = []
   for name, dx in [("first", 1.0), ("second", 0.9)]:
       b = a.copy()
       b.positions[0, 0] += dx
       history.append(observe(a, b, source=name, context=[0.6], **settings))

   move = propose(a, samples=history, context=[0.6], **settings)
   assert move is not None and move.formed == ((0, 3),)
   trial = project_contacts(move.atoms, [[0]], [(0, 3, 0.7, 0.8)])

Matching and ranking
--------------------

The example uses artificial geometry. In a search use converged observations,
remove drift and retain a unique source string for each independent event.
Use the same string for symmetry-related views. Provide consistent ordered
mobile and support roles. The frame uses the normal and projected direction
from the first support to the second. Rotate the normal with the structure.
The matcher checks elements, policy and induced connectivity. External edges
are ignored. Use compact motifs with unique minimum images, fixed cells,
unchanged support topology and displacements shorter than half a cell.

For each final graph, ``gg.context.propose`` ranks observations by
Euclidean context distance, keeping one view per source. It minimizes mean
distance over the nearest *count* sources (default two) and averages their
local displacement vectors. Distances and scores are rounded to twelve
decimals before tie breaking by source ID, displacement or graph order.
A count of one retrieves a single example. Insufficient evidence returns
None. Edges are targets in parent indices. Check actual connectivity and
physical validity before and after relaxation. No kinetic pathway is implied.

``gg.context.support_context`` concatenates substrate coordination,
height relative to the highest substrate atom and sorted distances to
selected neighbors per ordered anchor. Use a nonperiodic surface normal
and consistent selections. Supply normalized vectors for custom weighting.

Rigid placement
---------------

``gg.context.project_contacts`` takes disjoint compact fragments and
unique external distance intervals in angstroms. Optional clearance sets a
minimum distance in angstroms to all atoms outside each fragment. A local
constrained solve minimizes total squared motion with one rotation and
translation per fragment. Only fixed-atom constraints outside the fragments
are supported. No new restraints remain. Invalid inputs or a failed solve
raise ValueError. Failure does not establish infeasibility.

Single-atom hops
----------------

``gg.supported_edits.infer_hop`` handles one axial displacement with
stationary surroundings. Lost, retained and gained shells must each contain
one to three atoms. Matching compares role-preserving topology without
element labels. ``gg.supported_edits.apply_hop`` takes an unconstrained
parent, hop, mobile index, shared indices and keyword species. Pass the same
connectivity policy throughout. The result includes a copy, a feature vector
and an element-labelled signature for optional chemical filtering.

For the chosen species the features measure gained minus lost counts, their
interaction with the retained count, the change in same-species connections
to retained sites and the change in outside neighbors of that species.
``gg.supported_edits.fit`` takes (features, gain, group ID) triples
from at least two groups. It compares all subsets by leave-one-group-out
mean absolute error, fits without an intercept and returns the sparsest
model within the absolute tolerance of the best error plus all fits.
Keep related observations together and evaluate on separate data.
