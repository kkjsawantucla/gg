Modifiers
=========

.. contents::
    :local:

The modifiers form the building block of the code. They determine how the atoms are modified during each basin hopping step. 
The code provides basic modifiers as building blocks for more complex modifiers.

Many modifiers support ``unique_method`` and ``unique_depth`` for controlling how duplicate structures are filtered.

New chemical moves do not need a new class: describe them as declarative rules (:doc:`transformations`,
:doc:`transformation_presets`). Every modifier on this page can also be created from YAML
(``type: Rattle`` ..., or ``preset: add_fragment``) and can take its sites from the selection language through
:class:`gg.selection.SelectionSites` (:doc:`selection`). The ``TransformModifier`` produced by a rule
is an ordinary modifier: it works with ``compose``, the modifier policies, population walkers,
checkpoints and the visited-structure filter.

Faster proposals: ``lazy=True``
-------------------------------

``Swap`` with ``lazy=True`` draws one raw candidate uniformly, builds only that one and, if it is rejected, draws
again (uniform over the valid candidates; a different random stream than the default; ignored for
``print_movie=True``). Fragment adsorption does not need the flag: the engine draws lazily by construction
(see :doc:`molecular_placement`, *Proposal distributions*).

Adsorption and removal (fragment engine)
----------------------------------------

The 0.8 modifiers ``Add``, ``AddBi`` and ``Remove`` were retired in 0.9. Mono-, bi- and N-dentate adsorption and
fragment removal are provided by the fragment engine (:doc:`molecular_placement`); ``adsorb`` and ``desorb`` return
ordinary modifiers (``TransformModifier``).

.. code-block:: python

  from gg.transform import adsorb, desorb

  surface = {"element": "Pt", "depth": 1}                     # a selection (gg.selection)
  add_OH = adsorb("OH", denticity=1, coordination=[1, 2, 3], surface=surface, print_movie=True, unique=True)
  add_formate = adsorb("HCOO", denticity=2, coordination=[1, 2, 3], surface=surface, print_movie=True, unique=True)
  remove_OH = desorb("OH", external={"allow": ["Pt"]}, print_movie=True)

====================================================  =========================================================
0.8 argument                                          0.9 equivalent
====================================================  =========================================================
``ads`` / ``to_del``                                  ``species`` (name, ``ase.Atoms``, ``Fragment``)
``ads_id``                                            ``denticity`` or ``anchors=[{"atom": "O"}, ...]``
``surf_coord``                                        ``coordination``
``surf_sym`` + ``Sites``                              ``surface`` selection
``add_ads_error``                                     ``placement={"pair_tolerance": ...}``
``allow_external_symbols`` / ``max_external_neighbors``  ``external={"allow": [...], "max": n}``
``lazy``                                              not needed (``sampling: uniform`` is lazy)
====================================================  =========================================================

In a configuration file use ``preset: add_fragment`` / ``preset: remove_fragment`` (see
:func:`gg.transform.presets.add_fragment_preset`).

Replace, swap, rattle, translate, clusters, composition
-------------------------------------------------------

The remaining 0.8 classes (``Replace``, ``Swap``, ``Rattle``, ``Translate``, ``ClusterRotate``, ``ClusterTranslate``,
``ModifierAdder``) were migrated in 0.9; ``gg.modifiers`` no longer exists. Each is a factory in :mod:`gg.transform`
returning a ``TransformModifier`` (or :class:`~gg.transform.proposal.Compose`); ``select`` is a selection
(:doc:`selection`), the default is every free (unconstrained) atom.

.. code-block:: python

  from gg.transform import replace, swap, rattle, translate, cluster_rotate, cluster_translate, compose

  replace_CO_NO = replace("CO", "NO", print_movie=True, unique=True)    # one-atom -> one-atom keeps the atom id
  swap_PtAu = swap(["Pt", "Au"], select={"depth": 1}, print_movie=True)  # random pair of symbols, or indices=[i, j]
  shake = rattle(0.05, select={"element": "Cu"})
  hop = translate(translate_axes=(True, True, False), max_translate=(1.5, 1.5, 0.0), element=["O"], pick_random=True)
  rotate = cluster_rotate({"tag": -1}, contact_error=0.2, rotate_vector=(0, 0, 1), nmovie=2)
  slide = cluster_translate({"tag": -1}, max_displace=1.0)
  add_H2O = compose([adsorb("OH", 1, [1], surface), adsorb("H", 1, [1], surface)], print_movie=True, unique=True)

====================================  =================================================================
0.8                                   0.9
====================================  =================================================================
``Replace(sites, to_del, with)``      ``replace(to_del, with, select=...)`` (action ``replace_fragment`` / ``replace``)
``Swap(sites, swap_sym, swap_ind)``   ``swap(symbols, indices, select, accommodate)`` (action ``swap``)
``Rattle(sites, stdev)``              ``rattle(stdev, select)`` (action ``rattle``)
``Translate(sites, ...)``             ``translate(translate_axes, max_translate, element, pick_random, select)``
``ClusterRotate(sites, ...)``         ``cluster_rotate(select, max_angle, rotate_vector, nmovie, contact_error)``
``ClusterTranslate(sites, ...)``      ``cluster_translate(select, max_displace, allowed_direction, nmovie, contact_error)``
``ModifierAdder([...])``              ``compose([...])`` / YAML ``compose: [names]``
``lazy`` (``Swap``)                   not needed: a random match is drawn and only that candidate is built
====================================  =================================================================

In YAML use the presets of the same names (``preset: swap`` ...) and ``compose:``. Cluster moves keep the
collision-adjusting helpers of the old classes (:mod:`gg.utils_cluster`); the rotation normal defaults to the plane
through the support atoms bonded to the cluster.

Creating New Modifiers with ParentModifier
------------------------------------------

You can implement custom modifiers by inheriting from ``ParentModifier`` and defining
``get_modified_atoms``.

Use this pattern:

.. code-block:: python

  from ase import Atoms
  from gg.transform.proposal import ParentModifier
  from gg.utils import NoReasonableStructureFound

  class RaiseTopLayer(ParentModifier):
      """Example custom modifier that shifts selected atoms in +z."""

      def __init__(self, z_shift: float = 0.1, weight: float = 1.0):
          super().__init__(weight)
          self.z_shift = z_shift

      def get_modified_atoms(self, atoms: Atoms) -> Atoms:
          # Always set self.atoms first so string/Atoms inputs are normalized
          self.atoms = atoms

          # Modify a copied Atoms object via self.atoms
          top_z = max(a.position[2] for a in self.atoms)
          for atom in self.atoms:
              if atom.position[2] > top_z - 0.5:
                  atom.position[2] += self.z_shift

          # Raise NoReasonableStructureFound when the move is invalid
          # raise NoReasonableStructureFound("No valid perturbation found")

          return self.atoms

Key points when implementing a new modifier:

- Call ``super().__init__(weight)`` in your custom ``__init__``.
- Set ``self.atoms = atoms`` at the top of ``get_modified_atoms``.
  ``ParentModifier`` handles both file paths and ``ase.Atoms`` inputs.
- Return an ``ase.Atoms`` object (or a list of them only for movie-like workflows).
- Raise ``NoReasonableStructureFound`` when your attempted move cannot produce a valid structure.

For modifiers that can return many candidates (``print_movie=True`` workflows), implement uniqueness filtering the same way as built-in modifiers:

.. code-block:: python

  from gg.utils_graph import get_unique_atoms

  if self.unique:
      return get_unique_atoms(
          movie,
          max_bond=self.max_bond,
          max_bond_ratio=self.max_bond_ratio,
          unique_method=self.unique_method,
          depth=self.unique_depth,
      )
  else:
      return movie

This pattern ensures your custom modifier honors ``unique_method`` and ``unique_depth`` consistently.

.. autoclass:: gg.transform.proposal.ParentModifier
  :members: get_modified_atoms, atoms
  :undoc-members:
  :show-inheritance:

