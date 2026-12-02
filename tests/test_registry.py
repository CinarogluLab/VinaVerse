import pytest

from vinaverse import registry
from vinaverse.cli import entry_problems, main

REG = registry()


@pytest.mark.parametrize("name", REG["methods"])
def test_method(name):
    assert entry_problems(name, REG["methods"][name], method=True) == []


def test_rules_catch_problems():
    bad = {"url": "u", "commit": "", "license": "MIT", "doi": [], "status": "oracle", "kind": "dock"}
    assert len(entry_problems("x", bad, method=True)) == 2


def test_vv_registry_check(capsys):
    assert main(["registry", "check"]) == 0 and "OK" in capsys.readouterr().out
