"""``mpn-recalibrate``: add an adjusted combined score to a STRING 12.5 links file.

    mpn-recalibrate --links 9606.protein.links.full.v12.5.txt.gz \\
                    --pubcounts 9606.focused_counts.tsv \\
                    --params fix_params.json --out adjusted.tsv

The input is a ``protein.links.full`` or ``protein.physical.links.full`` file
for human (9606) or yeast (4932). Each pair's study group is the group of its
less-studied protein, from the focused publication counts; pairs with a protein
missing from that table keep their recomputed score. The output has the input's
columns plus ``adjusted_combined_score``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from mpn.fix import adjusted_scores
from mpn.scores import FUNCTIONAL_GROUPS, PHYSICAL_GROUPS, recombine
from mpn.study import assign_groups, group_codes, pair_group

ORGANISMS = ("9606", "4932")
LABELS = np.array(["none", "little", "typical", "well"], dtype=object)


class UsageError(Exception):
    pass


def _network(columns) -> tuple[str, tuple]:
    cols = set(columns)
    for name, groups in (("functional", FUNCTIONAL_GROUPS), ("physical", PHYSICAL_GROUPS)):
        needed = {c for g in groups for c in g} | {"protein1", "protein2"}
        if needed <= cols and (name == "functional" or "neighborhood" not in cols):
            return name, groups
    raise UsageError(
        "expected a STRING protein.links.full (or protein.physical.links.full) file with one column per "
        "channel; this file has columns: " + " ".join(columns)
    )


def _organism(df: pd.DataFrame) -> str:
    prefixes = set(pd.concat([df.protein1, df.protein2]).str.split(".", n=1).str[0].unique())
    if len(prefixes) != 1 or not prefixes <= set(ORGANISMS):
        raise UsageError(f"only 9606 and 4932 are supported (human and yeast); found {', '.join(sorted(prefixes))}")
    return prefixes.pop()


def _params(path: Path, organism: str, network: str) -> dict:
    raw = json.loads(Path(path).read_text()).get(organism, {}).get(network, {})
    return {target: {g: tuple(v) for g, v in groups.items()} for target, groups in raw.items()}


def recalibrate(df: pd.DataFrame, pubcounts: pd.DataFrame, params_path: Path) -> tuple[pd.DataFrame, int, int]:
    network, groups = _network(df.columns)
    organism = _organism(df)
    params = _params(params_path, organism, network)
    if not params:
        print(f"no correction shipped for {organism} {network}; the adjusted score equals the recomputed score",
              file=sys.stderr)
    counts = pubcounts.set_index("string_protein_id")["focused_count"]
    study = assign_groups(counts)
    proteins = pd.unique(pd.concat([df.protein1, df.protein2]))
    code = pd.Index(proteins)
    codes = group_codes(proteins, study)
    labels = LABELS[pair_group(codes, code.get_indexer(df.protein1), code.get_indexer(df.protein2)).astype(int) + 1]
    base = recombine(df, groups)
    adjusted = adjusted_scores(df, params, labels, groups) if params else base
    out = df.copy()
    out["adjusted_combined_score"] = adjusted
    return out, int(np.count_nonzero(adjusted != base)), int(np.count_nonzero(codes < 0))


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="mpn-recalibrate", description=__doc__.splitlines()[0])
    ap.add_argument("--links", required=True, type=Path, help="STRING 12.5 protein.links.full file (gzip or plain)")
    ap.add_argument("--pubcounts", required=True, type=Path, help="TSV: string_protein_id, focused_count")
    ap.add_argument("--params", required=True, type=Path, help="fix_params.json")
    ap.add_argument("--out", required=True, type=Path, help="output TSV (gzip if it ends in .gz)")
    args = ap.parse_args(argv)
    try:
        df = pd.read_csv(args.links, sep=" ")
        out, n_adjusted, n_missing = recalibrate(df, pd.read_csv(args.pubcounts, sep="\t"), args.params)
    except UsageError as err:
        print(f"mpn-recalibrate: error: {err}", file=sys.stderr)
        return 2
    out.to_csv(args.out, sep="\t", index=False)
    print(f"adjusted {n_adjusted} pairs; {n_missing} proteins without publication count left unadjusted",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
