"""FIND-1: the table of properties (``finder``) and ``quantabench-cli find``: every command, column, link and action is real."""

import re
import shlex

import pytest

from quantabench import cli, finder
from quantabench import user_guide as ug

SMI = "OCCC(F)(F)C(F)(F)F"


def test_every_command_is_one_the_command_line_takes():
    parser = cli.build_parser()
    for p in finder.PROPERTIES:
        for r in p.routes:
            argv = shlex.split(finder.command(r, SMI))
            assert argv[0] == "quantabench-cli", p.key
            args = parser.parse_args(argv[1:])                                  # SystemExit on an unknown option
            if args.command == "measured":
                from quantabench.chem import thermoml as T

                assert set(args.property) <= set(T.PROPERTIES), p.key
            if args.command == "md" and hasattr(args, "template"):
                from quantabench.md import templates

                assert templates.get(args.template).ready, p.key


def test_every_recipe_and_action_exists():
    chapter = ug.get(finder.RECIPES)
    anchors = {s.anchor for s in chapter.sections}
    from quantabench.md import simulate as SIM

    for p in finder.PROPERTIES:
        assert p.section in anchors, p.key
        assert p.routes and all(r.good and r.time and r.gives for r in p.routes)
        for r in p.routes:
            what, _, arg = r.action.partition(":")
            assert (what, arg) in {("pipeline", ""), ("pipeline", "freq"), ("pipeline", "qm"), ("dialog", "monolayer"),
                                   ("dialog", "measured"), ("dialog", "partition"), ("dialog", "bonds"),
                                   ("dialog", "isotherm"), ("dialog", "binding"), ("dialog", "pka"), ("dialog", "sheet"), ("dock", "surfaces"), ("dock", "table")} \
                or (what == "md" and arg in SIM.KINDS), (p.key, r.action)
    assert len({p.key for p in finder.PROPERTIES}) == len(finder.PROPERTIES)


def test_every_named_column_is_one_a_build_writes(tmp_path):
    out = tmp_path / "r"
    assert cli.main(["build", f"{SMI} ftoh", "--method", "mmff", "--max-confs", "2", "--run-dir", str(out)]) == 0
    have = set((out / "descriptors.csv").read_text(encoding="utf-8").splitlines()[0].split(",")) \
        | set((out / "summary.csv").read_text(encoding="utf-8").splitlines()[0].split(","))
    for p in finder.PROPERTIES:
        for r in p.routes:
            missing = [c for c in r.columns if c not in have and not c.startswith("dipole_debye_")]          # MMFF has no dipole
            assert not missing, (p.key, missing)


@pytest.mark.parametrize("words, key", [
    ("log p", "kow"), ("Henry's law constant", "kaw"), ("heat of vaporization", "dhvap"), ("viscosity", "viscosity"),
    ("surface tension", "surface-tension"), ("surfactant", "surface-pressure"), ("isotherm", "surface-pressure"),
    ("how strongly does it adsorb", "adsorption"), ("homo lumo", "gap"), ("vapor pressure", "vapour-pressure"),
    ("density", "density"), ("ftir", "ir"), ("hildebrand", "solubility-parameter"), ("footprint", "projected-area"),
    ("force field", "force-field"), ("reweight", "force-field"), ("methods section", "write-up"), ("bibtex", "write-up"),
    ("measured column", "descriptors"), ("pka", "pka"), ("molecule sheet", "sheet"), ("k_ia", "surface-activity"),
    ("bond strength", "bond-strength"), ("binding", "binding"), ("cmc", "surface-excess")])
def test_search_finds_it_by_any_name(words, key):
    assert finder.search(words)[0][0].key == key


def test_what_is_missing_is_said_with_the_nearest_thing(capsys):
    assert finder.search("nmr")[1][0].name == "NMR shifts" and finder.search("cmc")[1][0].name.startswith("Critical micelle")
    assert finder.search("cmc")[0][0].key == "surface-excess"
    assert finder.search("zzz qqq") == ([], []) and len(finder.search("")[0]) == len(finder.PROPERTIES)
    assert cli.main(["find", "nmr"]) == 0
    assert "not in QuantaBench" in capsys.readouterr().out
    # a pKa is computed (PKA-1) and the interfacial tension against water is simulated (`md water-slab --oil`): neither is "missing"
    assert not finder.search("pKa")[1] and finder.search("pKa")[0][0].key == "pka"
    assert finder.search("interfacial tension")[0][0].key == "interfacial-tension"
    assert cli.main(["find", "pKa"]) == 0
    assert "not in QuantaBench" not in capsys.readouterr().out
    assert cli.main(["find", "zzz"]) == 1


def test_find_prints_routes_and_commands(capsys):
    assert cli.main(["find", "surface", "tension", "--smiles", SMI]) == 0
    text = capsys.readouterr().out
    assert "Measured:" in text and "Molecular dynamics:" in text and f'--smiles "{SMI}"' in text and "How good:" in text
    assert cli.main(["find"]) == 0
    text = capsys.readouterr().out
    assert all(p.name in text for p in finder.PROPERTIES) and "Not here: NMR shifts" in text and "Not here: pKa" not in text
    assert not re.search(r"\{smiles\}", text)
