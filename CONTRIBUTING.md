# Working on plasmowgscnv

## Run the tests

```bash
PYTHONPATH=src python -m pytest tests
```

## Preview the documentation site

```bash
pip install -r website/requirements.txt
```

```bash
python website/build.py --serve
```

The site is built from the same Markdown files you read on GitHub. To add a page, list it in
[website/build.py](website/build.py) and in the `nav` of [website/zensical.toml](website/zensical.toml).

## Release a version

1. Change `params.pipeline_version` at the top of [nextflow.config](nextflow.config). Nothing else needs
   editing: the image tag, Python package, site and results README all read it.
2. Commit, then create and push a matching tag, such as `v0.1.0`. This builds the site and publishes it to
   the `gh-pages` branch. If the tag and `pipeline_version` differ, the build stops.
3. Rebuild the image on each machine with `bash docker/build.sh`. The image name includes the version, so
   `-resume` repeats the tasks that use it.
