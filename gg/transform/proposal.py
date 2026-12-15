"""Shared proposal interface of GG: the base class of every modifier and the sequential composite.

Every structure proposal (``TransformModifier``, ``GrammarModifier``, crossover operators, :class:`Compose`) derives
from :class:`ParentModifier`; ``Gcbh``, the explorer and the CLI only rely on this interface
(``get_modified_atoms``, ``weight``, ``set_rng``, ``graph_filter``, optionally ``last_proposal``).
"""

from typing import Optional
import numpy as np
from ase import Atoms
from ase.io import read as read_atoms
from gg.utils import custom_copy, NoReasonableStructureFound
from gg.utils_graph import get_unique_atoms

__all__ = ["ParentModifier", "Compose", "compose"]


class ParentModifier:
    """Parent bare bones modifier which serves as the basis for other modifiers
    Args:
        weight (float): Modifier Weight
        seed (int, optional): Give this modifier its own private random stream. If ``None``
        the modifier draws from ``self.rng`` which ``Gcbh.add_modifier`` replaces by the
        search-wide generator (one seeded stream => reproducible and restartable runs).

    Class attribute ``graph_filter``: whether ``Gcbh`` may discard a proposal *before relaxation*
    because its graph was already visited. Purely geometric moves (``Rattle``, ``Translate``)
    keep the bond graph by construction, so for them the filter would reject every proposal.
    """

    graph_filter = True

    def __init__(self, weight: float, seed: Optional[int] = None):
        self.og_weight = weight
        self.weight = weight
        self.seed = seed
        self.rng = np.random.default_rng(seed)

    def set_rng(self, rng: np.random.Generator):
        """Use ``rng`` unless this modifier was given its own ``seed``."""
        if self.seed is None:
            self.rng = rng

    def _choice(self, items):
        """Uniformly pick one element of a non-empty sequence using ``self.rng``."""
        return items[int(self.rng.integers(len(items)))]

    @property
    def atoms(self):
        """
        Returns:
            ase.Atoms
        """
        return self._atoms

    @atoms.setter
    def atoms(self, atoms: Atoms):
        """Accept only string or ase.Atoms object"""
        if isinstance(atoms, str):
            self._atoms = read_atoms(atoms)
        elif isinstance(atoms, Atoms):
            self._atoms = custom_copy(atoms)
        else:
            raise RuntimeError("Cannot Set Atoms")

    @atoms.deleter
    def atoms(self):
        """Deletes the atoms object and resets it to None."""
        self._atoms = None

    def get_modified_atoms(self, atoms) -> Atoms:
        """
        Returns:
            ase.Atoms:
        """
        raise NotImplementedError


class Compose(ParentModifier):
    """Apply several modifiers one after the other (the former ``ModifierAdder``): with ``print_movie=True`` every
    candidate of one stage is the input of the next. The parts may be any proposal objects."""

    def __init__(
        self,
        modifier_instances: list[ParentModifier],
        max_bond_ratio: float = 1.2,
        max_bond: float = 0,
        print_movie: bool = False,
        unique: bool = True,
        unique_method: str = "fullgraph",
        unique_depth: int = 3,
        weight: float = 1,
        seed: Optional[int] = None,
    ):
        """
        Args:
            modifier_instance ([gg.ParentModifier]): List of Modifier instances that need to be added
            Required input

            max_bond_ratio (float, optional): Max bond ratio to make graph of atoms to delete.
            Defaults to 1.2.

            max_bond (int, optional): Max bond ratio to make graph of atoms to delete.
            Defaults to 0.

            print_movie (bool, optional): Return a movie of all sites or one random site.
            Defaults to False.

            unique (bool, optional): Return only unique sites.
            
            unique_method (str): Determines how uniqueness is calculated. User can specify atom symbols/mol
            to construct subgraphs e.g: unique_method = ["C"]
            Defaults to "fullgraph"
            
            unique_depth (int): Determines the depth of subgraphs created to calculate uniqueness.
            Defaults to 3. If unique_method is "fullgraph" the value is ignored

            weight (float): weight for gcbh.
            Defaults to 1.
        """
        super().__init__(weight, seed)
        if isinstance(modifier_instances, list):
            self.modifier_instances = modifier_instances
        else:
            raise RuntimeError("modifier_instances isn't a list. Please provide a list")
        self.max_bond_ratio = max_bond_ratio
        self.max_bond = max_bond
        self.print_movie = print_movie
        self.unique = unique
        self.unique_method = unique_method
        self.unique_depth = unique_depth
        if seed is not None:  # a private stream is shared by the parts
            self.set_rng(self.rng)

    @property
    def graph_filter(self):
        """A composite changes topology if any of its parts can."""
        return any(getattr(m, "graph_filter", True) for m in self.modifier_instances)

    def set_rng(self, rng: np.random.Generator):
        super().set_rng(rng)
        for instance in self.modifier_instances:
            instance.set_rng(self.rng)

    def get_modified_atoms(self, atoms: Atoms) -> Atoms:
        """
        Returns:
            ase.Atoms:
        """
        self.atoms = atoms
        if self.print_movie:
            movie = [self.atoms]
            for instance in self.modifier_instances:
                new_movie = []
                for atoms in movie:
                    new_atoms = instance.get_modified_atoms(atoms)
                    if isinstance(new_atoms, Atoms):
                        new_movie.append(new_atoms)
                    elif isinstance(new_atoms, list):
                        new_movie = new_movie + new_atoms
                    else:
                        continue
                movie = new_movie
            if not movie:
                raise NoReasonableStructureFound("Movie was empty")
            if self.unique:
                return get_unique_atoms(
                    movie,
                    max_bond=self.max_bond,
                    max_bond_ratio=self.max_bond_ratio,
                    unique_method=self.unique_method,
                    depth=self.unique_depth
                )
            else:
                return movie
        else:
            atoms = self.atoms
            for instance in self.modifier_instances:
                atoms = instance.get_modified_atoms(atoms)
                if isinstance(atoms, list):
                    raise NoReasonableStructureFound(
                        f"Switch off Print Movie for instance {instance}"
                    )
            return atoms


def compose(modifiers, **kw) -> "Compose":
    """Sequential composite of ``modifiers`` (see :class:`Compose`)."""
    return Compose(list(modifiers), **kw)
