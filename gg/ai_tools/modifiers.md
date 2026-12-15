# Modifiers

The modifiers form the building block of the code. They determine how the atoms are modified during each basin hopping step. The code provides basic modifiers as building blocks for more complex modifiers.

## Adsorption and removal (fragment engine)

`Add`, `AddBi` and `Remove` were retired in gg 0.9. Use `gg.transform.adsorb` / `desorb` (both return a `TransformModifier`).

```python
from gg.transform import adsorb, desorb

surface = {"element": "Pt", "depth": 1}
add_OH = adsorb("OH", denticity=1, coordination=[1, 2, 3], surface=surface, print_movie=True, unique=True)
add_formate = adsorb("HCOO", denticity=2, coordination=[1, 2, 3], surface=surface, print_movie=True, unique=True)
remove_OH = desorb("OH", external={"allow": ["Pt"]}, print_movie=True)
```

`adsorb(species, denticity=None, coordination=(1, 2, 3), surface=None, anchors=None, placement=None, ...)`:
`species` name / `ase.Atoms` / `Fragment`; `anchors=[{"atom": "O"}, ...]` binding atoms; `placement` keys
`orientation`, `n_orient`, `pair_tolerance`, `max_residual`, `sampling`, `budget`.
`desorb(species, external=None, region=None, select="one"|"all", overlap="error"|"exclusive")`.

## Replace, swap, rattle, translate, cluster moves, composition

The classes `Replace`, `Swap`, `Rattle`, `Translate`, `ClusterRotate`, `ClusterTranslate` and `ModifierAdder`
(package `gg.modifiers`) no longer exist; use the factories of `gg.transform` (all return modifiers with
`get_modified_atoms`, `print_movie=`, `unique=`, `weight=`, `seed=`; `select` is a selection, default every free atom).

```python
from gg.transform import replace, swap, rattle, translate, cluster_rotate, cluster_translate, compose, adsorb

replace("OH", "NO", print_movie=True)                          # replace a molecule / element by another
swap(["Pt", "Au"], select={"depth": 1}, print_movie=True)      # exchange two elements (or indices=[i, j])
rattle(0.05)                                                   # Gaussian displacement of free atoms
translate(translate_axes=(True, True, False), max_translate=(1, 1, 0), element=["O"], pick_random=True)
cluster_rotate({"tag": -1}, rotate_vector=(0, 0, 1), contact_error=0.2)
cluster_translate({"tag": -1}, max_displace=1.0, contact_error=0.2)
compose([adsorb("OH", 1, [1], {"element": "Pt", "depth": 1}), adsorb("H", 1, [1], {"element": "O", "depth": 1})],
        print_movie=True, unique=True)                         # apply in sequence (dissociative H2O adsorption)
```

## Available Modifiers for Adsorbates

### String → `ase.Atoms` conversion logic

```python
if isinstance(ads, str):
    if ads in adsorbates:
        _ads = adsorbates[ads]
    elif ads in ase.collections.g2.names:
        _ads = ase.build.molecule(ads)
    elif ads in chemical_symbols:
        _ads = ase.Atoms(ads, positions=[(0, 0, 0)])
    else:
        raise RuntimeError(f"Cannot convert string to Formula {ads}")
```

### Supported adsorbate names (`adsorbate_names`)

```python
adsorbate_names = {
    "hydrogen": adsorbates["H2"],
    "oxygen": adsorbates["O2"],
    "water": adsorbates["H2O"],
    "hydroxyl": adsorbates["OH"],
    "hydroperoxyl": adsorbates["OOH"],
    "carbon monoxide": adsorbates["CO"],
    "carbon dioxide": adsorbates["CO2"],
    "nitric oxide": adsorbates["NO"],
    "ammonia": adsorbates["NH3"],
    "amino": adsorbates["NH2"],
    "imidogen": adsorbates["NH2"],
    "methyl": adsorbates["CH3"],
    "methylene": adsorbates["CH2"],
    "methylidyne": adsorbates["CH"],
    "formate": adsorbates["HCOO"],
}
```
