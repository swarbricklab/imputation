"""Paths and helpers shared by the unit tests.

workflow/ is not a package, so the tests import a script from
workflow/scripts/ by its path. A script that Snakemake's script directive
runs imports its sibling scripts by name, as the directive lets it, so that
folder is also put on the module search path. data/ holds small made-up
inputs.
"""

import importlib.util
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "workflow" / "scripts"
DATA = Path(__file__).resolve().parent / "data"

sys.path.insert(0, str(SCRIPTS))


def load_script(name):
    """Import workflow/scripts/<name>.py as a module."""
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module
