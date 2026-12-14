"""Import Modules for basic functioning"""

from typing import Iterable, Optional, Union
from itertools import product
import numpy as np
from ase.io import read as read_atoms
from ase import Atoms
from ase.data import covalent_radii
from networkx.algorithms import isomorphism
from gg.utils import (
    check_contact,
    replace,
    custom_copy,
    formula_to_graph,
    move_along_normal,
    NoReasonableStructureFound,
)
from gg.utils_graph import get_unique_atoms
from gg.utils_add import draw_one
from gg.sites import Sites

__author__ = "Kaustubh Sawant"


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


class ModifierAdder(ParentModifier):
    """Add modifiers together to create a new modifier"""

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
        super().__init__(weight)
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


class Rattle(ParentModifier):
    """Modifier that rattles the atoms with some stdev (Angstrom).

    Only the atoms selected by ``surface_sites`` move and atom constraints are respected.
    """

    graph_filter = False

    def __init__(
        self,
        surface_sites: Sites,
        stdev: float = 0.01,
        weight: float = 1,
        seed: int = None,
    ):
        self.ss = surface_sites
        self.stdev = stdev
        super().__init__(weight, seed)

    def get_modified_atoms(self, atoms: Atoms) -> Atoms:
        """
        Returns:
            ase.Atoms:
        """
        self.atoms = atoms
        df_ind = list(self.ss.get_sites(self.atoms))
        if not df_ind:
            raise NoReasonableStructureFound("No sites to rattle")

        positions = self.atoms.get_positions()
        positions[df_ind] += self.rng.normal(0, self.stdev, (len(df_ind), 3))
        self.atoms.set_positions(positions)  # applies constraints (e.g. FixAtoms)

        if check_contact(self.atoms, error=self.ss.contact_error):
            raise NoReasonableStructureFound("Atoms Touching")
        return self.atoms


class Translate(ParentModifier):
    """Modifier that rigidly translates the selected atoms (or one random atom of them)."""

    graph_filter = False

    def __init__(
        self,
        surface_sites: Sites,
        translate: tuple = (True, True, True),
        max_translate: tuple = (0.2, 0.2, 0.2),
        surf_sym: list = None,
        pick_random: bool = False,
        seed: int = None,
        weight: float = 1,
    ):
        """
        Args:
            surface_sites (gg.Sites): Class that figures out surface sites.
            translate (tuple[bool]): Directions (x, y, z) in which atoms may move.
            max_translate (tuple[float]): Maximum displacement (Angstrom) per direction;
            the displacement is drawn uniformly from [-max, max].
            surf_sym (list[str], optional): Only move atoms with these symbols.
            pick_random (bool): Move a single random atom instead of all selected atoms.
            seed (int, optional): Private random stream (see ``ParentModifier``).
            weight (float): weight for gcbh.
        """
        super().__init__(weight, seed)
        self.ss = surface_sites
        self.translate = translate
        self.max_translate = max_translate
        self.surf_sym = surf_sym
        self.ran = pick_random

    def get_modified_atoms(self, atoms: Atoms) -> Atoms:
        self.atoms = atoms
        index = list(self.ss.get_sites(self.atoms))
        if self.surf_sym:
            index = [i for i in index if self.atoms[i].symbol in self.surf_sym]
        if not index:
            raise NoReasonableStructureFound("No atoms to translate")
        if self.ran:
            index = [self._choice(index)]

        disp = np.array(
            [
                self.rng.uniform(-max_val, max_val) if truth else 0.0
                for truth, max_val in zip(self.translate, self.max_translate)
            ]
        )
        positions = self.atoms.get_positions()
        positions[index] += disp
        self.atoms.set_positions(positions)  # applies constraints (e.g. FixAtoms)

        if check_contact(self.atoms, error=self.ss.contact_error):
            raise NoReasonableStructureFound("Atoms Touching")
        return self.atoms


class Remove(
    ParentModifier,
):
    """Modifier that randomly removes an atom or molecule"""

    def __init__(
        self,
        surface_sites: Sites,
        to_del: Union[Atoms, str],
        max_bond_ratio: float = 1.2,
        max_bond: float = 0,
        allow_external_symbols: Optional[Iterable[str]] = None,
        max_external_neighbors: Optional[int] = None,
        print_movie: bool = False,
        unique: bool = False,
        unique_method: str = "fullgraph",
        unique_depth: int = 3,
        weight: float = 1,
    ):
        """
        Args:
            surface_sites (gg.Sites): Class that figures out surface sites

            to_del (str) or (ase.Atoms): Atoms to delete. If a string is provided,
            it tries to make a molecule out of it.

            max_bond_ratio (float, optional): Max bond ratio to make graph of atoms to delete.
            Defaults to 1.2.

            max_bond (int, optional): Max bond ratio to make graph of atoms to delete.
            Defaults to 0.

            allow_external_symbols (Iterable[str], optional): Symbols allowed to be bonded
            to the target subgraph but not part of it. Defaults to None.

            max_external_neighbors (int, optional): Maximum number of external neighbors
            allowed for the target subgraph. Defaults to None.

            print_movie (bool, optional): Return a movie of all sites or one random site.
            Defaults to False.

            unique (bool, optional): Return only unique sites.

            weight (float): weight for gcbh.
            Defaults to 1.
        """
        super().__init__(weight)

        self.to_del = to_del

        # Make graph for the adsorbate
        self.ads_g = formula_to_graph(
            self.to_del, max_bond_ratio=max_bond_ratio, max_bond=max_bond
        )
        self.ss = surface_sites
        self.allow_external_symbols = (
            set(allow_external_symbols) if allow_external_symbols is not None else None
        )
        self.max_external_neighbors = max_external_neighbors
        self.print_movie = print_movie
        self.unique = unique
        self.unique_method = unique_method
        self.unique_depth = unique_depth

    def node_match(self, n1: str, n2: str):
        """node matching criteria
        Args:
            n1 (str):
            n2 (str):
        Returns:
            Boolean:
        """
        return n1["symbol"] == n2["symbol"]

    def get_ind_to_remove_list(self, atoms: Atoms) -> list:
        """
        Returns:
            ase.Atoms:
        """
        self.atoms = atoms
        df_ind = self.ss.get_sites(self.atoms)
        atoms_g = self.ss.get_graph(self.atoms)

        # Check if the adsorbate graph exists in atoms graph
        graph_match = isomorphism.GraphMatcher(
            atoms_g, self.ads_g, node_match=self.node_match
        )
        all_isomorphisms = list(graph_match.subgraph_isomorphisms_iter())
        if not all_isomorphisms:
            raise NoReasonableStructureFound(
                "No adsorbate in the atoms to remove in Remove Modifier"
            )

        # Figure out the indices of the atoms to remove
        ind_to_remove_list = []
        for mapping in all_isomorphisms:
            matched_nodes = list(mapping.keys())
            ind_to_remove = [atoms_g.nodes[node]["index"] for node in matched_nodes]
            if self.allow_external_symbols is not None or self.max_external_neighbors is not None:
                external_neighbors = set()
                for node in matched_nodes:
                    for neighbor in atoms_g.neighbors(node):
                        if neighbor not in matched_nodes:
                            external_neighbors.add(neighbor)
                if self.allow_external_symbols is not None:
                    if any(
                        atoms_g.nodes[node]["symbol"] not in self.allow_external_symbols
                        for node in external_neighbors
                    ):
                        continue
                if (
                    self.max_external_neighbors is not None
                    and len(external_neighbors) > self.max_external_neighbors
                ):
                    continue
            if all(element in df_ind for element in ind_to_remove):
                ind_to_remove_list.append(ind_to_remove)
            else:
                continue
        # Check its not empty
        if not ind_to_remove_list:
            raise NoReasonableStructureFound(
                "Index of the atoms to be removed isnt in Site Class"
            )
        return ind_to_remove_list

    def get_modified_atoms(self, atoms: Atoms) -> Atoms:
        """
        Args:
            atoms (ase.Atoms): The atoms object on which the adsorbate will be added
        Returns:
            ase.Atoms if print_movie = True
            list[ase.Atoms] if print_movie = False
        """
        ind_to_remove_list = self.get_ind_to_remove_list(atoms)

        if self.print_movie:
            movie = []
            for ind_to_remove in ind_to_remove_list:
                a = custom_copy(self.atoms)
                del a[ind_to_remove]
                movie.append(a)
            if self.unique:
                return get_unique_atoms(
                    movie,
                    max_bond=self.ss.max_bond,
                    max_bond_ratio=self.ss.max_bond_ratio,
                    unique_method=self.unique_method,
                    depth=self.unique_depth
                )
            else:
                return movie
        else:
            random_remove = self._choice(ind_to_remove_list)
            del self.atoms[random_remove]
            return self.atoms

    def get_n(self, atoms: Atoms) -> int:
        """
        Args:
            atoms (Atoms):

        Returns:
            int: Instances a particular subgraph is seen
        """
        ind_to_remove_list = self.get_ind_to_remove_list(atoms)
        return len(ind_to_remove_list)


class Swap(
    ParentModifier,
):
    """Modifier that swaps two atoms"""

    def __init__(
        self,
        surface_sites: Sites,
        swap_sym: list,
        swap_ind: list = None,
        print_movie: bool = False,
        unique: bool = True,
        unique_method: str = "fullgraph",
        unique_depth: int = 3,
        weight: float = 1,
        lazy: bool = False,
    ):
        """
        Args:
            surface_sites (gg.Sites): Class which figures out surface sites

            swap_sym (list): List of atom symbols that are allowed to swap

            swap_ind (list): List of indices to swap.
            Default to None.

            print_movie (bool, optional): Return a movie of all sites or one random site.
            Defaults to False.

            unique (bool, optional): Return only unique sites.
            Defaults to True
            
            unique_method (str): Determines how uniqueness is calculated. User can specify atom symbols/mol
            to construct subgraphs e.g: unique_method = ["C"]
            Defaults to "fullgraph"

            unique_depth (int): Determines the depth of subgraphs created to calculate uniqueness.
            Defaults to 3. If unique_method is "fullgraph" the value is ignored

            weight (float): weight for gcbh.
            Defaults to 1.

            lazy (bool): With ``print_movie=False`` draw one atom pair and build only that
            candidate (redrawing if atoms touch). Same distribution over valid swaps, different
            random stream; ignored for ``print_movie=True``. Defaults to False.
        """
        super().__init__(weight)
        self.lazy = lazy
        self.swap_sym = swap_sym
        self.swap_ind = swap_ind
        self.ss = surface_sites
        self.print_movie = print_movie
        self.unique = unique
        self.unique_method = unique_method
        self.unique_depth = unique_depth

    def _swap_candidate(self, swap_1: int, swap_2: int, random_elem: list):
        """``self.atoms`` with the elements of atoms ``swap_1``/``swap_2`` exchanged and the one
        with the larger covalent radius moved along its free normal; ``None`` if atoms touch."""
        atoms = custom_copy(self.atoms)
        symbols = atoms.get_chemical_symbols()
        symbols[swap_1] = random_elem[1]
        symbols[swap_2] = random_elem[0]
        atoms.set_chemical_symbols(symbols)
        if covalent_radii[atoms[swap_1].number] >= covalent_radii[atoms[swap_2].number]:
            index = swap_1
        else:
            index = swap_2
        g = self.ss.get_graph(atoms)

        # Move atoms if there is significant diff in covalent radii
        atoms = move_along_normal(index, atoms, g)
        return None if check_contact(atoms, error=self.ss.contact_error) else atoms

    def get_modified_atoms(self, atoms: Atoms) -> Atoms:
        """
        Args:
            atoms (ase.Atoms): The atoms object on which the adsorbate will be added
        Returns:
            ase.Atoms if print_movie = True
            list[ase.Atoms] if print_movie = False
        """
        self.atoms = atoms

        if self.swap_ind:
            if len(self.swap_ind) == 2:
                ind_1 = [self.swap_ind[0]]
                ind_2 = [self.swap_ind[1]]
                random_elem = [self.atoms[ind_1[0]].symbol, self.atoms[ind_2[0]].symbol]
            else:
                raise RuntimeError("Multiple indices given to Swap Modifier")
        else:
            df_ind = self.ss.get_sites(self.atoms)

            # Randomly select two elements to swap
            symbols = list(dict.fromkeys(self.swap_sym))
            if len(symbols) < 2:
                raise NoReasonableStructureFound("Swap needs two different symbols")
            first, second = self.rng.choice(len(symbols), 2, replace=False)
            random_elem = [symbols[first], symbols[second]]

            ind_1 = []
            ind_2 = []
            for atom in self.atoms:
                if atom.index in df_ind:
                    if atom.symbol == random_elem[0]:
                        ind_1.append(atom.index)
                    elif atom.symbol == random_elem[1]:
                        ind_2.append(atom.index)
                    else:
                        continue
        if random_elem[0] == random_elem[1]:
            raise NoReasonableStructureFound("Swapping identical elements changes nothing")
        movie = []

        # select comination of indices for the two elements
        if self.lazy and not self.print_movie:
            atoms = draw_one(
                list(product(ind_1, ind_2)),
                lambda comb: self._swap_candidate(comb[0], comb[1], random_elem),
                self.rng,
            )
            if atoms is None:
                raise NoReasonableStructureFound("Movie was empty")
            return atoms

        for swap_1, swap_2 in product(ind_1, ind_2):
            atoms = self._swap_candidate(swap_1, swap_2, random_elem)
            if atoms is not None:
                movie.append(atoms)
        if not movie:
            raise NoReasonableStructureFound("Movie was empty")
        if self.print_movie:
            if self.unique:
                return get_unique_atoms(
                    movie,
                    max_bond=self.ss.max_bond,
                    max_bond_ratio=self.ss.max_bond_ratio,
                    unique_method=self.unique_method,
                    depth=self.unique_depth
                )
            else:
                return movie
        else:
            return self._choice(movie)


class Replace(
    Remove,
):
    """Modifier that replaces one atoms object with another"""

    def __init__(
        self,
        surface_sites: Sites,
        to_del: Union[Atoms, str],
        with_replace: Union[Atoms, str],
        max_bond_ratio: float = 1.2,
        max_bond: float = 0,
        print_movie: bool = False,
        unique: bool = True,
        unique_method: str = "fullgraph",
        unique_depth: int = 3,
        weight: float = 1,
    ):
        """
        Args:
            surface_sites (gg.Sites): Class that figures out surface sites

            to_del (str) or (ase.Atoms): Atoms to delete. If a string is provided,
            it tries to make a molecule out of it.

            with_replace (str) or (ase.Atoms): Atoms to replace with. If a string is provided,
            it tries to make a molecule out of it.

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
        super().__init__(
            surface_sites=surface_sites,
            to_del=to_del,
            max_bond_ratio=max_bond_ratio,
            max_bond=max_bond,
            print_movie=print_movie,
            unique=unique,
            weight=weight,
            unique_method=unique_method,
            unique_depth = unique_depth,
        )

        self.with_rep = with_replace

    def get_modified_atoms(self, atoms: Atoms) -> Atoms:
        """
        Args:
            atoms (ase.Atoms): The atoms object on which the adsorbate will be added
        Returns:
            ase.Atoms if print_movie = True
            list[ase.Atoms] if print_movie = False
        """
        ind_to_remove_list = self.get_ind_to_remove_list(atoms)

        if self.print_movie:
            movie = [self._replace_one(ind) for ind in ind_to_remove_list]
            if self.unique:
                return get_unique_atoms(
                    movie,
                    max_bond=self.ss.max_bond,
                    max_bond_ratio=self.ss.max_bond_ratio,
                    unique_method=self.unique_method,
                    depth=self.unique_depth
                )
            else:
                return movie
        else:
            return self._replace_one(self._choice(ind_to_remove_list))

    def _replace_one(self, ind_to_remove: list) -> Atoms:
        """Replace the atoms ``ind_to_remove`` of ``self.atoms``; the new atoms inherit the tag of
        the first removed atom so tag-based ``Sites`` (e.g. tagged clusters) keep working."""
        a = custom_copy(self.atoms)
        offset = np.mean(a.get_positions()[ind_to_remove], axis=0)
        tag = a.get_tags()[ind_to_remove[0]]
        n_before = len(a) - len(ind_to_remove)
        del a[ind_to_remove]
        a = replace(a, self.with_rep, offset)
        tags = a.get_tags()
        tags[n_before:] = tag
        a.set_tags(tags)
        return a
