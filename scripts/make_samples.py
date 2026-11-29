"""Cut small, self-consistent sample files from data/raw into tests/data.

A fixed random set of proteins is drawn per organism (for human, 600 of the
1,000 from CORUM members, so the physical headline has true pairs); every STRING row whose
two proteins are both in the set is kept, together with their info, alias and
gene2pubmed rows. For each sampled paper, up to ``max_genes + 1`` rows of other
genes are kept so that "focused" papers stay distinguishable from large ones.

Reference files are cut to rows that touch a sampled protein, and the GO
ontology to the terms those rows need. KEGG data is never copied: the KEGG
files written here are synthetic (made-up maps numbered 9xxxx over sampled
genes, plus one overview map to exercise its exclusion).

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
N_PROTEINS = 1000
N_PREFERRED = 600  # human proteins drawn from CORUM members
MAX_GENES = 100
GENEID_SOURCES = {"UniProt_DR_GeneID", "KEGG_GENEID", "Ensembl_HGNC_entrez_id", "Ensembl_EntrezGene"}


def _write_gz(df: pd.DataFrame, path: Path, sep: str) -> None:
    with gzip.open(path, "wt") as fh:
        df.to_csv(fh, sep=sep, index=False)


def _corum_proteins(raw: Path) -> np.ndarray:
    """Human STRING proteins that belong to a CORUM complex (so the small sample keeps physical true pairs)."""
    al = pd.read_csv(raw / "9606.protein.aliases.v12.5.txt.gz", sep="\t", dtype=str)
    corum = pd.read_csv(raw / "corum_humanComplexes.txt", sep="\t", dtype=str)
    accs = {a.split("-")[0] for m in corum.subunits_uniprot_id.dropna() for a in m.split(";")}
    hit = al[_has_source(al, {"UniProt_AC"}) & al.alias.isin(accs)]
    return np.array(sorted(hit["#string_protein_id"].unique()))


def sample_organism(raw: Path, out: Path, taxid: int, rng: np.random.Generator,
                    preferred: np.ndarray | None = None) -> pd.DataFrame:
    info = pd.read_csv(raw / f"{taxid}.protein.info.v12.5.txt.gz", sep="\t")
    ids = info["#string_protein_id"].to_numpy()
    if preferred is None:
        keep = set(rng.choice(ids, size=N_PROTEINS, replace=False))
    else:
        keep = set(rng.choice(preferred, size=N_PREFERRED, replace=False))
        rest = np.array(sorted(set(ids) - keep))
        keep |= set(rng.choice(rest, size=N_PROTEINS - N_PREFERRED, replace=False))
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

    return al


def _has_source(al: pd.DataFrame, sources: set[str]) -> pd.Series:
    return al.source.str.split(" ").map(lambda s: bool(sources & set(s)))


def _geneids(al: pd.DataFrame) -> set[int]:
    return {int(a) for a in al[_has_source(al, GENEID_SOURCES)].alias if a.isdigit()}


def _accessions(al: pd.DataFrame) -> set[str]:
    return set(al[_has_source(al, {"UniProt_AC"})].alias)


def sample_references(raw: Path, out: Path, human: pd.DataFrame, yeast: pd.DataFrame, rng: np.random.Generator) -> None:
    acc_h, acc_y = _accessions(human), _accessions(yeast)
    sgd_y = set(yeast[_has_source(yeast, {"SGD_ID"})].alias)

    rea = pd.read_csv(raw / "UniProt2Reactome.txt", sep="\t", header=None, dtype=str)
    rea[rea[0].str.split("-").str[0].isin(acc_h)].to_csv(out / "UniProt2Reactome.txt", sep="\t", header=False, index=False)

    corum = pd.read_csv(raw / "corum_humanComplexes.txt", sep="\t", dtype=str)
    hit = corum.subunits_uniprot_id.fillna("").str.split(";").map(lambda m: bool(acc_h & {a.split("-")[0] for a in m}))
    corum_cols = ["complex_id", "complex_name", "organism", "subunits_uniprot_id", "purification_methods"]
    corum.loc[hit, corum_cols].to_csv(out / "corum_humanComplexes.txt", sep="\t", index=False)

    for tax, accs in (("9606", acc_h), ("559292", acc_y)):
        cp = pd.read_csv(raw / f"complexportal_{tax}.tsv", sep="\t", dtype=str)
        members = cp["Expanded participant list"].fillna("").str.split("|")
        hit = members.map(lambda m: bool(accs & {t.split("(")[0].split("-")[0] for t in m}))
        cp_cols = ["#Complex ac", "Recommended name", "Taxonomy identifier", "Evidence Code", "Expanded participant list"]
        cp.loc[hit, cp_cols].to_csv(out / f"complexportal_{tax}.tsv", sep="\t", index=False)

    terms = {"GO:0032991"}
    for name, keep in (("sgd.gaf.gz", sgd_y), ("goa_human.gaf.gz", acc_h)):
        with gzip.open(raw / name, "rt") as src, gzip.open(out / name, "wt") as dst:
            for line in src:
                if line.startswith("!"):
                    dst.write(line) if line.startswith("!gaf-version") else None
                    continue
                cols = line.split("\t")
                if cols[1] in keep:
                    dst.write(line)
                    terms.add(cols[4])
    _write_obo_subset(raw / "go-basic.obo", out / "go-basic.obo", terms)

    _synthetic_kegg(out / "kegg_hsa_pathway.tsv", "hsa", sorted(_geneids(human)), rng)
    _synthetic_kegg(out / "kegg_sce_pathway.tsv", "sce",
                    sorted(p.split(".", 1)[1] for p in yeast["#string_protein_id"].unique()), rng)


def _write_obo_subset(src: Path, dst: Path, seeds: set[str]) -> None:
    blocks, current = {}, None
    with open(src) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("["):
                current = [] if line == "[Term]" else None
                continue
            if current is None:
                continue
            if line.startswith("id: "):
                blocks[line[4:]] = current
            if line.startswith(("id: ", "name: ", "namespace: ", "is_a: ", "relationship: part_of ", "is_obsolete: ")):
                current.append(line)
    parents = {t: [l.split()[1] if l.startswith("is_a") else l.split()[2] for l in b
                   if l.startswith(("is_a: ", "relationship: part_of "))] for t, b in blocks.items()}
    need, stack = set(), list(seeds)
    while stack:
        t = stack.pop()
        if t in need or t not in blocks:
            continue
        need.add(t)
        stack.extend(parents[t])
    complex_kids = {t for t, b in blocks.items() if "is_a: GO:0032991 ! protein-containing complex" in b}
    for t in complex_kids & seeds:
        need.add(t)
    with open(dst, "w") as fh:
        fh.write("format-version: 1.2\n")
        for t in sorted(need):
            fh.write("\n[Term]\n" + "\n".join(blocks[t]) + "\n")


def _synthetic_kegg(path: Path, org: str, genes: list, rng: np.random.Generator, n_maps: int = 40) -> None:
    lines = [f"path:{org}01100\t{org}:{g}" for g in rng.choice(genes, 5, replace=False)]
    for m in range(n_maps):
        size = int(rng.integers(3, 60))
        lines += [f"path:{org}9{m:04d}\t{org}:{g}" for g in rng.choice(genes, size, replace=False)]
    path.write_text("\n".join(lines) + "\n")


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
    aliases = {9606: sample_organism(args.raw, args.out, 9606, rng, preferred=_corum_proteins(args.raw)),
               4932: sample_organism(args.raw, args.out, 4932, rng)}
    sample_g2p(args.raw, args.out, {TAXA[t]: _geneids(al) for t, al in aliases.items()})
    sample_references(args.raw, args.out, aliases[9606], aliases[4932], rng)


if __name__ == "__main__":
    main()
