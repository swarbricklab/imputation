import os
from pathlib import Path
import subprocess

from conftest import SCRIPTS


def test_legacy_minimac_help_banner(tmp_path):
    binary = tmp_path / "minimac4"
    binary.write_text("#!/bin/sh\n[ \"$*\" = '--noPhoneHome --help' ] || exit 1\nprintf ' Version: 1.0.2;\\n'\n")
    binary.chmod(0o755)
    env = dict(os.environ, PATH=f"{tmp_path}:{os.environ['PATH']}")
    probe = subprocess.run(["bash", str(SCRIPTS / "tool_versions.sh"), "minimac4"],
                           env=env, capture_output=True, text=True, check=True)
    assert probe.stdout == "minimac4\t1.0.2\n"
