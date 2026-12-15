import subprocess
import sys

from mr_gen.cli import COMMANDS, main


def test_help(capsys):
    assert main([]) == 0
    out = capsys.readouterr().out
    assert all(k in out for k in COMMANDS)


def test_every_command_imports():
    import importlib
    for mod, _ in COMMANDS.values():
        assert hasattr(importlib.import_module(mod), "main"), mod


def test_python_m(tmp_path):
    r = subprocess.run([sys.executable, "-m", "mr_gen", "bridge", "--list-bridges"],
                       capture_output=True, text=True, check=True)
    assert "spiroF" in r.stdout
