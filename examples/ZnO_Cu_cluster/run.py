from gg.gcbh import Gcbh
from gg.predefined_sites import FlexibleSites
from ase.io import read
from mace.calculators import mace_mp

calc = mace_mp(model="medium-mpa-0",default_dtype="float64",device='cuda')
atoms = read('POSCAR')
atoms.calc = calc

for a in atoms:
    if a.symbol in ['Zn','O','H']:
        a.tag=-1

FS = FlexibleSites(tag=-1)
FS2 = FlexibleSites(constraints=True,com=0.75)

# Build Modifiers for the system (fragment placement / removal through the unified transformation engine)
from gg.modifiers import ClusterRotate, ClusterTranslate, ModifierAdder, Replace
from gg.transform import adsorb, desorb
from ase.io import read as read_atoms

def on(*elements):
    """Exposed atoms of the given elements (free atoms; constrained ones are never touched)."""
    return {"element": list(elements), "depth": 1}

#Add,Remove,Swap O
addO = adsorb("O", 1, [2, 3], on("Cu", "Zn"))
remO = desorb("O")
swapO = ModifierAdder([addO, remO], unique_method="O")

#Add,Remove,Swap H
addH = adsorb("H", 1, [1, 2, 3], on("Cu", "O"))
remH = desorb("H")
swapH = ModifierAdder([addH, remH], unique_method="H")

#Rotate, Translate Clusters
clstr_rot = ClusterRotate(FS,contact_error=0.25,rotate_vector=(0,0,1),nmovie=2)
clstr_trans = ClusterTranslate(FS,contact_error=0.2,nmovie=2)

#Add ZnOH, anchored through Zn
adsZnOH = read_atoms('POSCAR_ZnOH')
addZnOH = adsorb(adsZnOH, 1, [2, 3], on("Cu"), anchors=[{"atom": "Zn"}])

#Add, Remove OH
addOH = adsorb("OH", 1, [2, 3], on("Cu", "Zn"))
remOH = desorb("OH")

#Remove H2O
remH2O = desorb("H2O")

#Add, Remove, Swap Formate (bidentate through both O)
addHCOO = adsorb("HCOO", 2, [1, 2, 3], on("Cu", "Zn"))
remHCOO = desorb("HCOO")
swapHCOO = ModifierAdder([addHCOO, remHCOO], unique_method="C")

#Move, Remove Zn
repl_Cu = Replace(FS2,to_del="Cu",with_replace="Zn", unique_method = "Zn")
remZn = desorb("Zn")
repl_Zn = Replace(FS2,to_del="Zn",with_replace="Cu", unique_method = "Zn")

G = Gcbh(atoms,config_file='input.yaml',restart=True)
G.add_modifier(addO,'Add O')
G.add_modifier(remO,'Remove O')
G.add_modifier(swapO,'Swap O')
G.add_modifier(addH,'Add H')
G.add_modifier(remH,'Remove H')
G.add_modifier(swapH,'Swap H')
G.add_modifier(clstr_trans,'Cluster Translate')
G.add_modifier(clstr_rot,'Cluster Rotate')
G.add_modifier(repl_Cu,'Replace Cu with Zn')
G.add_modifier(repl_Zn,'Replace Zn with Cu')
G.add_modifier(remZn,"Remove Zn")
G.add_modifier(remOH,"Remove OH")
G.add_modifier(addZnOH,"Add ZnOH")
G.add_modifier(addOH,"Add OH")
G.add_modifier(remH2O,"Rem H2O")
G.add_delete_gas(gas_species=["H2"])
G.add_modifier(addHCOO,'Add HCOO')
G.add_modifier(remHCOO,'Remove HCOO')
G.add_modifier(swapHCOO,'Swap HCOO')

G.run(steps = 1000)
