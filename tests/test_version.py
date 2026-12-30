"""The version is set once, in nextflow.config. Everything else must read it from there."""

import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
CONFIG = (ROOT / "nextflow.config").read_text()
VERSION = re.search(r"^params\.pipeline_version = '([^']+)'", CONFIG, re.M).group(1)


def test_manifest_and_image_follow_the_version():
    assert re.search(r"^\s+version\s+= params\.pipeline_version$", CONFIG, re.M)
    params = (ROOT / "conf/params/pf_cnv.config").read_text()
    assert 'container_pf_cnv = "plasmowgscnv:${params.pipeline_version}"' in params


def test_docs_do_not_hardcode_the_version():
    docs = [ROOT / "README.md", ROOT / "docker/README.md", ROOT / "assets/results_README.md"]
    docs += (ROOT / "docs").glob("*.md")
    pattern = re.compile(r"plasmowgscnv[:_ ]v?\d+\.\d+")
    assert [d.name for d in docs if pattern.search(d.read_text())] == []


def test_python_package_takes_the_version():
    pytest.importorskip("setuptools")
    out = subprocess.run([sys.executable, "setup.py", "--version"], cwd=ROOT,
                         capture_output=True, text=True, check=True)
    assert out.stdout.strip().splitlines()[-1] == VERSION
