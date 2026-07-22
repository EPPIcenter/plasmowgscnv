"""Merge per-(region-shard x bam-group) AD tiles into one cohort AD table for pf_cnv.fws.

Why this exists
---------------
FWS normally runs ONE bcftools mpileup over the whole cohort per region shard, so every emitted
row already carries all samples in a fixed column order and the shard tables just concatenate
(see modules/local/fws/main.nf: FWS_MPILEUP -> FWS_COMPUTE). For very large cohorts that joint open
(fws_shards * n_bams file handles at once) storms an NFS filer and yields transient BGZF/CRC read
errors (see fws-nfs memory). Splitting the BAM list into groups cuts the per-task handle count, but
then each group's mpileup discovers ALT alleles only from its own BAMs, so the group tables no
longer share a row/column shape and can no longer be concatenated -- they must be OUTER-JOINED on
(CHROM, POS, REF, ALT). This module is that join.

Faithfulness (merged table == the un-split full-cohort table, so every Fws is unchanged)
----------------------------------------------------------------------------------------
* A sample's (ref, alt) counts at a site depend only on that sample's own reads, never on cohort
  composition, so wherever a cell is sourced it equals the full-cohort cell.
* full-cohort mpileup lists an ALT iff >= 1 read supports it anywhere; in the split it is listed by
  exactly the group(s) whose BAMs hold those reads. So the UNION of real (CHROM,POS,REF,ALT) keys
  across group tiles equals the full-cohort key set.
* For a key a group did NOT discover, none of that group's samples carry the ALT (0 alt reads), so
  the correct cell is (that sample's ref depth, 0). That ref depth is carried by the group's <*>
  row -- bcftools' symbolic non-ref allele, retained in split mode -- whose per-sample first field
  is the ref-allele count. Fill (ref_from_star, 0). If the group had NO coverage at the site there
  is no <*> row -> fill (0,0) (true zero depth; dropped downstream by --min-depth). Both match the
  full-cohort cell exactly.

The <*> rows are consumed here (as the ref-depth source for fills) and dropped from the output;
pf_cnv.parse_ad_table ignores <*>/non-SNP rows anyway, so the merged table feeds Fws unchanged.

Tile format (written by FWS_MPILEUP_TILE)
-----------------------------------------
Line 1 is a self-describing header naming the tile's columns, in column order:
    #samples<TAB>sid0<TAB>sid1<TAB>...
Remaining lines are bcftools query output:
    CHROM<TAB>POS<TAB>REF<TAB>ALT<TAB>AD0<TAB>AD1<TAB>...   (AD = "ref,alt"; ALT may be <*>)
The header makes the join robust to group membership without a side-channel manifest; it is
stripped from the output. Tiles are grouped by region shard (the "<shard>.gNNN.ad.tsv" name), and
each shard is merged independently so peak memory stays ~one region shard, not the whole genome.
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Iterable, Iterator

# "<shard>.gNNN.ad.tsv" (optionally .gz) -> capture <shard> so all groups of one region shard
# are merged together. Anything not matching is treated as its own single-group shard.
_TILE_RE = re.compile(r"^(?P<shard>.+)\.g\d+\.ad\.tsv(?:\.gz)?$")


def shard_of(path: str) -> str:
    m = _TILE_RE.match(os.path.basename(path))
    return m.group("shard") if m else os.path.basename(path)


def _read_tile_header(fh) -> list[str]:
    """First line must be '#samples<TAB>sid...'; return the sample ids (column order)."""
    first = fh.readline()
    if not first.startswith("#samples"):
        raise ValueError(
            f"AD tile is missing its '#samples' header line (got {first[:60]!r}); "
            "FWS_MPILEUP_TILE must prepend it so the merge knows each tile's columns."
        )
    return first.rstrip("\n").split("\t")[1:]


def merge_shard(tile_paths: Iterable[str], global_samples: list[str]) -> Iterator[list[str]]:
    """Outer-join one region shard's group tiles into full-cohort rows.

    Yields [chrom, pos, ref, alt, ad0, ad1, ...] with one AD per sample in global_samples order,
    <*> rows dropped. Absent samples are filled (ref_from_<*>, 0), or (0,0) when the group had no
    coverage at the site.
    """
    real: dict[tuple, dict[str, str]] = defaultdict(dict)  # (chrom,pos,ref,alt) -> {sid: "ref,alt"}
    star_ref: dict[tuple, dict[str, str]] = defaultdict(dict)  # (chrom,pos) -> {sid: ref field}

    for tp in tile_paths:
        with open(tp) as fh:
            sids = _read_tile_header(fh)
            for line in fh:
                if not line or line[0] == "#" or line == "\n":
                    continue
                f = line.rstrip("\n").split("\t")
                chrom, pos, ref, alt = f[0], f[1], f[2], f[3]
                ads = f[4:]
                if len(ads) != len(sids):
                    raise ValueError(
                        f"{os.path.basename(tp)}: {len(ads)} AD columns but header names "
                        f"{len(sids)} samples at {chrom}:{pos} -- tile columns and #samples header "
                        "are misaligned."
                    )
                if alt == "<*>":
                    d = star_ref[(chrom, pos)]
                    for sid, ad in zip(sids, ads):
                        d[sid] = ad.split(",", 1)[0]  # ref-allele count
                else:
                    d = real[(chrom, pos, ref, alt)]
                    for sid, ad in zip(sids, ads):
                        d[sid] = ad

    # deterministic genomic order (fws is order-agnostic, but a stable order eases diffing/tests)
    def _order(key):
        chrom, pos, ref, alt = key
        try:
            return (chrom, int(pos), ref, alt)
        except ValueError:
            return (chrom, pos, ref, alt)

    for key in sorted(real, key=_order):
        chrom, pos, ref, alt = key
        cells = real[key]
        sr = star_ref.get((chrom, pos), {})
        row = [chrom, pos, ref, alt]
        for sid in global_samples:
            ad = cells.get(sid)
            if ad is None:
                r = sr.get(sid)
                ad = f"{r},0" if r is not None else "0,0"
            row.append(ad)
        yield row


def merge_tiles(tile_paths: Iterable[str], global_samples: list[str]) -> Iterator[list[str]]:
    """Group tiles by region shard and merge each shard (positions are disjoint across shards)."""
    by_shard: dict[str, list[str]] = defaultdict(list)
    for tp in tile_paths:
        by_shard[shard_of(tp)].append(tp)
    for shard in sorted(by_shard):
        yield from merge_shard(by_shard[shard], global_samples)


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--samples", required=True,
                   help="global sample order, one id per line (== FWS_COMPUTE samples.txt)")
    p.add_argument("--out", required=True, help="merged AD table (headerless, fws-ready)")
    p.add_argument("tiles", nargs="+", help="per-(shard x group) AD tiles with #samples headers")
    args = p.parse_args(argv)

    global_samples = [x.strip() for x in Path(args.samples).read_text().splitlines() if x.strip()]
    if not global_samples:
        raise SystemExit("--samples is empty")

    n_rows = 0
    with open(args.out, "w") as out:
        for row in merge_tiles(args.tiles, global_samples):
            out.write("\t".join(row) + "\n")
            n_rows += 1

    n_shards = len({shard_of(t) for t in args.tiles})
    print(f"fws_merge: {len(global_samples)} samples, {len(args.tiles)} tiles over {n_shards} "
          f"region shards -> {n_rows} rows", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
