"""Adsorption / desorption cycle with exact composition accounting through the bundled fragment library.

    python 03_adsorption_desorption_cycle.py
"""
from common import cu111
from gg.transform.grammar import Grammar

cfg = {"libraries": ["bundled:fragments"],
       "composites": {"cycle": {"sequence": [
           {"use": "bidentate_adsorption", "params": {"species": "HCOO", "surface": {"element": "Cu", "depth": 1}}},
           {"use": "fragment_desorption", "params": {"species": "HCOO"}}], "conserve": ["C", "H", "O", "Cu"]},
           "adsorb": {"sequence": [{"use": "bidentate_adsorption",
                                    "params": {"species": "HCOO", "surface": {"element": "Cu", "depth": 1}}}],
                      "composition_change": {"C": 1, "H": 1, "O": 2}}}}
g = Grammar(cfg)
a = cu111()
ads = g.apply("adsorb", a, 1)
print("adsorption :", a.get_chemical_formula(), "->", ads.atoms.get_chemical_formula(), ads.composition_change)
print("   rule", ads.trace[0]["rule"], "v" + ads.trace[0]["version"], "hash", ads.trace[0]["hash"])
print("   anchors", [(x["atom"], x["site_atoms"]) for x in ads.trace[0]["molecular"][0]["anchors"]])
back = g.apply("cycle", a, 1)
print("cycle      :", back.atoms.get_chemical_formula(), "net change", back.composition_change or "none",
      "| formal inverse:", g.definitions["bidentate_adsorption"].inverse)
