"""Project metadata is in pyproject.toml. This only supplies the version, from nextflow.config."""

import re
from pathlib import Path

from setuptools import setup

config = (Path(__file__).parent / "nextflow.config").read_text()
setup(version=re.search(r"^params\.pipeline_version = '([^']+)'", config, re.M).group(1))
