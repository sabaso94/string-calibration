"""Map reference identifiers to STRING 12.5 protein IDs through the alias file.

Alias ``source`` fields can hold several space-separated source names; a row
counts for a source only when that exact name is among them. When one
identifier points to several STRING proteins, the first one listed in the
alias file wins and the identifier is recorded as ambiguous.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass

import pandas as pd

GENEID_SOURCES = ("UniProt_DR_GeneID", "KEGG_GENEID", "Ensembl_HGNC_entrez_id", "Ensembl_EntrezGene")


@dataclass(frozen=True)
class MappingReport:
    mapped: int
    ambiguous: int
    absent: int


class IdTable(dict):
    """identifier -> STRING ID, remembering which identifiers were ambiguous."""

    def __init__(self, mapping=(), ambiguous: Iterable[str] = ()):
        super().__init__(mapping)
        self.ambiguous = frozenset(ambiguous)


def _rows_from(aliases: pd.DataFrame, sources: Iterable[str]) -> pd.DataFrame:
    wanted = set(sources)
    al = aliases.iloc[:, :3].copy()
    al.columns = ["protein", "alias", "source"]
    hit = al["source"].astype(str).str.split(" ").map(lambda s: not wanted.isdisjoint(s))
    return al[hit]


def _first_listed(rows: pd.DataFrame) -> IdTable:
    per_alias = rows.groupby("alias", sort=False)["protein"]
    counts = per_alias.nunique()
    first = per_alias.first()
    return IdTable(first.to_dict(), counts.index[counts > 1])


def uniprot_to_string(aliases: pd.DataFrame, sources: Iterable[str] = ("UniProt_AC",)) -> IdTable:
    return _first_listed(_rows_from(aliases, sources))


def entrez_to_string(aliases: pd.DataFrame, sources: Iterable[str] = GENEID_SOURCES) -> IdTable:
    rows = _rows_from(aliases, sources)
    return _first_listed(rows[rows.alias.astype(str).str.fullmatch(r"\d+")])


def ensg_to_string(aliases: pd.DataFrame, sources: Iterable[str] = ("Ensembl_gene",)) -> IdTable:
    """Ensembl gene IDs (ENSG...) -> STRING ID."""
    rows = _rows_from(aliases, sources)
    return _first_listed(rows[rows.alias.astype(str).str.fullmatch(r"ENSG\d+")])


def sgd_to_string(aliases: pd.DataFrame) -> IdTable:
    """Yeast: systematic names (the STRING ID without ``4932.``) and SGD IDs."""
    proteins = pd.unique(aliases.iloc[:, 0])
    table = IdTable({p.split(".", 1)[1]: p for p in proteins})
    by_sgd = _first_listed(_rows_from(aliases, ["SGD_ID"]))
    for key, protein in by_sgd.items():
        table.setdefault(key, protein)
    table.ambiguous = by_sgd.ambiguous
    return table


def geneids(aliases: pd.DataFrame, sources: Iterable[str] = GENEID_SOURCES) -> dict[str, list[int]]:
    """STRING ID -> its numeric NCBI Gene IDs."""
    rows = _rows_from(aliases, sources)
    rows = rows[rows.alias.astype(str).str.fullmatch(r"\d+")]
    out: dict[str, list[int]] = {}
    for protein, alias in zip(rows.protein, rows.alias):
        ids = out.setdefault(protein, [])
        gid = int(alias)
        if gid not in ids:
            ids.append(gid)
    return out


def map_ids(
    ids: Iterable[str], table: dict, ambiguous: Iterable[str] | None = None
) -> tuple[dict[str, str], MappingReport]:
    """Map ``ids`` through ``table``; identifiers absent from STRING are dropped."""
    amb = frozenset(getattr(table, "ambiguous", ()) if ambiguous is None else ambiguous)
    unique = list(dict.fromkeys(ids))
    mapped = {i: table[i] for i in unique if i in table}
    report = MappingReport(
        mapped=len(mapped),
        ambiguous=sum(1 for i in mapped if i in amb),
        absent=len(unique) - len(mapped),
    )
    return mapped, report
