"""Configuration validation (gg.validate): actionable errors with configuration paths."""

import glob
import os
import pytest
import yaml

from gg.validate import ConfigError, validate_file, validate_run_config, validate_transform_config

ROOT = os.path.dirname(os.path.dirname(__file__))


@pytest.mark.parametrize("path", sorted(glob.glob(os.path.join(ROOT, "examples", "**", "*.yaml"), recursive=True)))
def test_bundled_examples_are_valid(path):
    report = validate_file(path)
    errors = report.errors
    if "tutorial" in path:  # the tutorial script generates slab.extxyz before using input.yaml
        errors = [i for i in errors if i.path != "structure"]
    assert not errors, str(report)


_RULE = {"pattern": {"atoms": {"O": "O", "H": "H"}, "bonds": [["O", "H"]]}, "actions": [{"remove": ["H"]}]}


@pytest.mark.parametrize("cfg, path, fragment", [
    ({"selections": {"a": {"not": "substrat"}, "substrate": {"tag": 1}}, "modifiers": {"m": {"rule": _RULE}}},
     "selections.a.not", "did you mean 'substrate'"),
    ({"modifiers": {"m": {"rule": {**_RULE, "pattern": {"atoms": {"O": "O"}, "bonds": [["O", "X"]]}}}}},
     "modifiers.m.rule.pattern.bonds[0]", "undefined label 'X'"),
    ({"modifiers": {"m": {"rule": {**_RULE, "actions": [{"mvoe": {"atom": "H"}}]}}}},
     "modifiers.m.rule.actions[0].mvoe", "did you mean 'move'"),
    ({"modifiers": {"m": {"rule": {**_RULE, "actions": [{"bond": {"atom": "Q", "to": "O"}}]}}}},
     "modifiers.m.rule.actions[0].bond", "undefined label 'Q'"),
    ({"modifiers": {"m": {"rule": {**_RULE, "composition": {"min": {"O": 3}, "max": {"O": 1}}}}}},
     "modifiers.m.rule.composition", "exceeds max"),
    ({"modifiers": {"m": {"preset": "dissociat"}}}, "modifiers.m.dissociat", "did you mean 'dissociate'"),
    ({"modifiers": {"m": {"preset": "dissociate"}}}, "modifiers.m", "requires 'bond'"),
    ({"modifiers": {"m": {"preset": "add_fragment", "species": "O", "coordinaton": [3]}}}, "modifiers.m.coordinaton", "coordination"),
    ({"modifiers": {"m": {"type": "ModifierAdder", "modifiers": ["z"]}}}, "modifiers.m.modifiers[0]", "defined above"),
    ({"modifiers": {"m": {"type": "NoSuchClass"}}}, "modifiers.m.type", "Unknown modifier type"),
    ({"modifiers": {"m": {"rule": _RULE, "preset": "dissociate"}}}, "modifiers.m", "cannot be combined"),
    ({"grph": {}, "modifiers": {"m": {"rule": _RULE}}}, "grph", "did you mean 'graph'"),
    ({"modifiers": {"m": {"rule": {**_RULE, "pattern": {"atoms": {"O": {"element": "Xx"}}}}}}},
     "modifiers.m.rule.pattern.atoms.O.element", "not a chemical element"),
])
def test_transform_errors_have_paths(cfg, path, fragment):
    report = validate_transform_config(cfg)
    assert not report.ok
    assert any(i.path == path and fragment in i.message for i in report.errors), str(report)


def test_run_config_errors(tmp_path):
    cfg = {"temp": -1, "fmaxx": 0.1, "modifier_policy": "ucbb", "chemical_potential": {"O": "x"},
           "modifiers": "missing.yaml", "stagnation": {"step": 3}, "n_memory": 3}
    report = validate_run_config(cfg, base_dir=str(tmp_path))
    paths = {i.path for i in report.errors}
    assert {"temp", "modifier_policy.ucbb", "chemical_potential.O", "modifiers", "stagnation.step",
            "n_memory"} <= paths
    assert [i.path for i in report.warnings] == ["fmaxx"]  # unknown options: ignored by Gcbh, warned
    with pytest.raises(ConfigError, match="temp"):
        report.raise_for_errors()


def test_errors_in_referenced_transform_file_are_reported(tmp_path):
    (tmp_path / "t.yaml").write_text(yaml.safe_dump({"modifiers": {"m": {"preset": "nope"}}}))
    (tmp_path / "input.yaml").write_text(yaml.safe_dump({"temp": 500, "modifiers": "t.yaml"}))
    report = validate_file(str(tmp_path / "input.yaml"))
    assert any(i.path.startswith("modifiers<t.yaml>.modifiers.m") for i in report.errors), str(report)


def test_gcbh_rejects_invalid_config_before_running(tmp_path, monkeypatch):
    from ase.build import fcc111
    from ase.calculators.emt import EMT
    from gg.gcbh import Gcbh

    monkeypatch.chdir(tmp_path)
    (tmp_path / "input.yaml").write_text(yaml.safe_dump({"temp": 500, "fmax": -0.1}))
    with pytest.raises(ConfigError, match="fmax"):
        slab = fcc111("Cu", (2, 2, 2), vacuum=5)
        slab.calc = EMT()
        Gcbh(slab, config_file="input.yaml")
