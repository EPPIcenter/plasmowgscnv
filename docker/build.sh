#!/usr/bin/env bash
# Build the plasmowgscnv image, tagged with the version in nextflow.config and with `latest`.
# Extra arguments go to `docker build`, e.g.  bash docker/build.sh --platform linux/amd64
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/.."
version=$(sed -n "s/^params\.pipeline_version = '\([^']*\)'.*/\1/p" nextflow.config)
[ -n "$version" ] || { echo "no params.pipeline_version in nextflow.config" >&2; exit 1; }

docker build -f docker/pf_cnv.Dockerfile -t "plasmowgscnv:${version}" -t plasmowgscnv:latest "$@" .
echo "built plasmowgscnv:${version}"
