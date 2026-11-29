"""Cut small, self-consistent sample files from data/raw into tests/data.

A fixed random set of proteins is drawn per organism; every STRING row whose
two proteins are both in the set is kept, together with their info, alias and
gene2pubmed rows. For each sampled paper, up to ``max_genes + 1`` rows of other
genes are kept so that "focused" papers stay distinguishable from large ones.
No KEGG data is ever written here.

    uv run python scripts/make_samples.py --raw data/raw --out tests/data
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path

import numpy as np
import pandas as pd

TAXA = {9606: 9606, 4932: 559292}  # STRING taxon -> gene2pubmed taxon
SEED = 20261201
N_PROTEINS = 300
MAX_GENES = 100
GENEID_SOURCES = {"UniProt_DR_GeneID", "KEGG_GENEID", "Ensembl_HGNC_entrez_id", "Ensembl_EntrezGene"}


def _write_gz(df: pd.DataFrame, path: Path, sep: str) -> None:
    with gzip.open(path, "wt") as fh:
        df.to_csv(fh, sep=sep, index=False)


def sample_organism(raw: Path, out: Path, taxid: int, rng: np.random.Generator) -> set[int]:
    info = pd.read_csv(raw / f"{taxid}.protein.info.v12.5.txt.gz", sep="\t")
    ids = info["#string_protein_id"].to_numpy()
    keep = set(rng.choice(ids, size=N_PROTEINS, replace=False))
    _write_gz(info[info["#string_protein_id"].isin(keep)], out / f"{taxid}.protein.info.v12.5.txt.gz", "\t")

    for kind in ("links.full", "physical.links.full"):
        name = f"{taxid}.protein.{kind}.v12.5.txt.gz"
        parts = []
        for chunk in pd.read_csv(raw / name, sep=" ", chunksize=2_000_000):
            parts.append(chunk[chunk.protein1.isin(keep) & chunk.protein2.isin(keep)])
        _write_gz(pd.concat(parts), out / name, " ")

    al = pd.read_csv(raw / f"{taxid}.protein.aliases.v12.5.txt.gz", sep="\t", dtype=str)
    al = al[al["#string_protein_id"].isin(keep)]
    _write_gz(al, out / f"{taxid}.protein.aliases.v12.5.txt.gz", "\t")

    gid = al[al.source.str.split(" ").map(lambda s: bool(GENEID_SOURCES & set(s)))]
    return {int(a) for a in gid.alias if a.isdigit()}


def sample_g2p(raw: Path, out: Path, genes: dict[int, set[int]]) -> None:
    g2p = pd.read_csv(raw / "gene2pubmed.gz", sep="\t")
    g2p = g2p[g2p["#tax_id"].isin(list(genes))]
    rows = []
    for tax, gs in genes.items():
        t = g2p[g2p["#tax_id"] == tax]
        mine = t[t.GeneID.isin(gs)]
        papers = t[t.PubMed_ID.isin(mine.PubMed_ID.unique())]
        filler = papers[~papers.GeneID.isin(gs)].groupby("PubMed_ID").head(MAX_GENES + 1)
        rows += [mine, filler]
    _write_gz(pd.concat(rows).sort_values(["#tax_id", "PubMed_ID", "GeneID"]), out / "gene2pubmed.gz", "\t")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--raw", type=Path, default=Path("data/raw"))
    ap.add_argument("--out", type=Path, default=Path("tests/data"))
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    genes = {TAXA[t]: sample_organism(args.raw, args.out, t, rng) for t in TAXA}
    sample_g2p(args.raw, args.out, genes)


if __name__ == "__main__":
    main()
