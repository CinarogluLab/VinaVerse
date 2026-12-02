import pytest

from vinaverse import registry
from vinaverse.cli import entry_problems, main

REG = registry()


@pytest.mark.parametrize("name", REG["methods"])
def test_method(name):
    assert entry_problems(name, REG["methods"][name], method=True) == []


@pytest.mark.parametrize("name", REG.get("gpu_engines", {}))
def test_gpu_engine(name):
    assert entry_problems(name, REG["gpu_engines"][name], method=False) == []


def test_rules_catch_problems():
    bad = {"url": "u", "commit": "", "license": "MIT", "doi": [], "status": "oracle", "kind": "dock", "gpu_route": "x"}
    assert len(entry_problems("x", bad, method=True)) == 3


def test_vz_registry_check(capsys):
    assert main(["registry", "check"]) == 0 and "OK" in capsys.readouterr().out
