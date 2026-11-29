import gzip

import pytest

from mpn.ids import IdTable
from mpn.references import (
    complex_pairs,
    filter_sizes,
    load_complex_portal,
    load_corum,
    load_go_bp,
    load_go_complexes,
    load_kegg,
    load_reactome,
)

# Identity-like mapping table: reference ID "Pn" -> STRING "9606.Pn".
HUMAN = IdTable({f"P{n}": f"9606.P{n}" for n in range(1, 200)})


def _proteins(n, start=1):
    return [f"P{k}" for k in range(start, start + n)]


def test_size_window():
    sets = {name: frozenset(_proteins(n)) for name, n in {"s2": 2, "s3": 3, "s100": 100, "s101": 101}.items()}
    kept, dropped = filter_sizes(sets, lo=3, hi=100)
    assert set(kept) == {"s3", "s100"}
    assert dropped == 2


def _reactome(tmp_path, rows):
    p = tmp_path / "UniProt2Reactome.txt"
    p.write_text("".join("\t".join(r) + "\n" for r in rows))
    return p


def test_reactome_tas_human_only(tmp_path):
    rows = [(a, "R-HSA-1", "url", "Path one", "TAS", "Homo sapiens") for a in _proteins(3)]
    rows += [("P9", "R-HSA-1", "url", "Path one", "IEA", "Homo sapiens")]
    rows += [(a, "R-MMU-1", "url", "Path one", "TAS", "Mus musculus") for a in _proteins(3)]
    rows += [("P1-2", "R-HSA-2", "url", "Two", "TAS", "Homo sapiens"), ("P2", "R-HSA-2", "url", "Two", "TAS", "Homo sapiens"),
             ("P3", "R-HSA-2", "url", "Two", "TAS", "Homo sapiens")]
    ref = load_reactome(_reactome(tmp_path, rows), HUMAN)
    assert ref.label == "held-out" and ref.network == "functional" and ref.organism == 9606
    assert ref.sets == {"R-HSA-1": frozenset({"9606.P1", "9606.P2", "9606.P3"}),
                        "R-HSA-2": frozenset({"9606.P1", "9606.P2", "9606.P3"})}


def test_mapping_collapses_to_self(tmp_path):
    # Three reference IDs, but two of them are aliases of one STRING protein.
    table = IdTable({"P1": "9606.P1", "P2": "9606.P1", "P3": "9606.P3", "P4": "9606.P4", "P5": "9606.P5", "P6": "9606.P6"})
    rows = [(a, "R-HSA-1", "u", "n", "TAS", "Homo sapiens") for a in ("P1", "P2", "P3")]
    rows += [(a, "R-HSA-2", "u", "n", "TAS", "Homo sapiens") for a in ("P4", "P5", "P6")]
    ref = load_reactome(_reactome(tmp_path, rows), table)
    assert set(ref.sets) == {"R-HSA-2"}
    assert ref.excluded["too_small_after_mapping"] == 1


OBO = """format-version: 1.2

[Term]
id: GO:0000001
name: parent process
namespace: biological_process

[Term]
id: GO:0000002
name: child process
namespace: biological_process
is_a: GO:0000001 ! parent process

[Term]
id: GO:0000003
name: part process
namespace: biological_process
relationship: part_of GO:0000001 ! parent process

[Term]
id: GO:0032991
name: protein-containing complex
namespace: cellular_component

[Term]
id: GO:0000010
name: some complex
namespace: cellular_component
is_a: GO:0032991 ! protein-containing complex

[Term]
id: GO:0000011
name: not a complex
namespace: cellular_component
"""


def _gaf(tmp_path, name, rows):
    p = tmp_path / name
    with gzip.open(p, "wt") as fh:
        fh.write("!gaf-version: 2.2\n")
        for db_id, qualifier, go, evidence, aspect, synonyms in rows:
            cols = ["SGD", db_id, "SYM", qualifier, go, "PMID:1", evidence, "", aspect, "name", synonyms,
                    "protein", "taxon:559292", "20260101", "SGD", "", ""]
            fh.write("\t".join(cols) + "\n")
    return p


def test_go_propagation(tmp_path):
    obo = tmp_path / "go.obo"
    obo.write_text(OBO)
    yeast = IdTable({f"S{n}": f"4932.Y{n}" for n in range(1, 10)})
    rows = [
        ("S1", "involved_in", "GO:0000002", "IMP", "P", ""),
        ("S2", "involved_in", "GO:0000002", "IDA", "P", ""),
        ("S3", "involved_in", "GO:0000003", "IGI", "P", ""),
        ("S4", "involved_in", "GO:0000002", "IEA", "P", ""),  # IEA ignored
        ("S5", "involved_in", "GO:0000002", "ND", "P", ""),  # ND ignored
        ("S6", "NOT|involved_in", "GO:0000002", "IMP", "P", ""),  # NOT ignored
        ("S7", "located_in", "GO:0000010", "IDA", "C", ""),  # other aspect
    ]
    ref = load_go_bp(_gaf(tmp_path, "sgd.gaf.gz", rows), obo, yeast, lo=2, hi=100)
    assert ref.label == "independent" and ref.organism == 4932
    assert ref.sets["GO:0000001"] == frozenset({"4932.Y1", "4932.Y2", "4932.Y3"})
    assert ref.sets["GO:0000002"] == frozenset({"4932.Y1", "4932.Y2"})


def test_go_complexes_only_complex_descendants(tmp_path):
    obo = tmp_path / "go.obo"
    obo.write_text(OBO)
    rows = [
        ("P1", "part_of", "GO:0000010", "IDA", "C", ""),
        ("P2", "part_of", "GO:0000010", "IEA", "C", ""),
        ("P3", "located_in", "GO:0000011", "IDA", "C", ""),
        ("P4", "part_of", "GO:0000011", "IDA", "C", ""),
    ]
    ref = load_go_complexes(_gaf(tmp_path, "goa.gaf.gz", rows), obo, HUMAN)
    assert ref.sets == {"GO:0000010": frozenset({"9606.P1", "9606.P2"})}
    assert complex_pairs(ref) == {frozenset({"9606.P1", "9606.P2"})}


CP_HEADER = ["#Complex ac", "Recommended name", "Aliases for complex", "Taxonomy identifier",
             "Identifiers (and stoichiometry) of molecules in complex", "Evidence Code", "Experimental evidence",
             "Go Annotations", "Cross references", "Description", "Complex properties", "Complex assembly",
             "Ligand", "Disease", "Agonist", "Antagonist", "Comment", "Source", "Expanded participant list"]


def _cp(tmp_path, complexes):
    p = tmp_path / "cp.tsv"
    lines = ["\t".join(CP_HEADER)]
    for ac, eco, members in complexes:
        cols = [ac, "name", "-", "9606", members, eco] + ["-"] * 12 + [members]
        lines.append("\t".join(cols))
    p.write_text("\n".join(lines) + "\n")
    return p


def test_cp_orthology_excluded(tmp_path):
    path = _cp(tmp_path, [
        ("CPX-1", "ECO:0000353(physical interaction evidence used in manual assertion)", "P1(1)|P2(1)|CHEBI:1(0)"),
        ("CPX-2", "ECO:0005544(biological system reconstruction evidence based on orthology evidence used in manual assertion)", "P3(1)|P4(1)"),
        ("CPX-3", "ECO:0005610(biological system reconstruction evidence based on homology evidence used in manual assertion)", "P5(1)|P6(1)"),
        ("CPX-4", "ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion)", "P7(1)|P8(1)"),
        ("CPX-5", "ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion)", "P9-PRO_0000000001(2)|P10-2(1)"),
    ])
    ref = load_complex_portal(path, 9606, HUMAN)
    assert ref.label == "held-out" and ref.network == "physical"
    assert ref.excluded["inferred_by_homology"] == 3
    assert ref.sets == {"CPX-1": frozenset({"9606.P1", "9606.P2"}), "CPX-5": frozenset({"9606.P9", "9606.P10"})}
    assert load_complex_portal(path, 4932, IdTable({f"P{n}": f"4932.Y{n}" for n in range(1, 11)})).label == "in-sample"


def _corum(tmp_path, complexes):
    p = tmp_path / "corum.txt"
    lines = ["complex_id\tcomplex_name\torganism\tsubunits_uniprot_id"]
    lines += [f"{cid}\tname\tHuman\t{';'.join(members)}" for cid, members in complexes]
    p.write_text("\n".join(lines) + "\n")
    return p


def test_corum_strict_records_pairs(tmp_path):
    path = _corum(tmp_path, [("1", ["P1", "P2", "P3"]), ("2", ["P4", "P5"]), ("3", ["P6"])])
    # P1-P2 shares a CORUM complex; P1-P4 does not (unsupported in CORUM) but shares a
    # Complex Portal complex; P50-P51 are not CORUM proteins at all.
    exclude = {frozenset({"9606.P1", "9606.P2"}), frozenset({"9606.P1", "9606.P4"}),
               frozenset({"9606.P50", "9606.P51"})}
    full = load_corum(path, HUMAN)
    strict = load_corum(path, HUMAN, strict_exclude=exclude)
    assert full.excluded_pairs == frozenset()
    assert strict.sets == full.sets == {"1": frozenset({"9606.P1", "9606.P2", "9606.P3"}),
                                        "2": frozenset({"9606.P4", "9606.P5"})}
    # Spec section 6: every eligible pair sharing a Complex Portal or GO complex is removed from grading.
    assert strict.excluded_pairs == frozenset({frozenset({"9606.P1", "9606.P2"}), frozenset({"9606.P1", "9606.P4"})})
    assert strict.label == full.label == "independent"
    assert strict.name == "corum_strict" and full.name == "corum_full"


def test_kegg_overview_dropped(tmp_path):
    lines = [f"path:hsa01100\thsa:{g}" for g in range(1, 6)]
    lines += [f"path:hsa01230\thsa:{g}" for g in range(1, 6)]
    lines += [f"path:hsa04740\thsa:{g}" for g in range(1, 6)]
    lines += [f"path:hsa00010\thsa:{g}" for g in range(1, 6)]
    p = tmp_path / "kegg.tsv"
    p.write_text("\n".join(lines) + "\n")
    table = IdTable({str(g): f"9606.P{g}" for g in range(1, 6)})
    ref = load_kegg(p, 9606, table, overview_prefixes=("011", "012"), excluded_maps=("04740",))
    assert set(ref.sets) == {"hsa00010"}
    assert ref.label == "in-sample"
    assert ref.excluded["overview_or_family_map"] == 3


def test_kegg_yeast_systematic_names(tmp_path):
    p = tmp_path / "kegg.tsv"
    p.write_text("path:sce00010\tsce:YAL001C\npath:sce00010\tsce:YAL002W\npath:sce00010\tsce:YAL003W\n")
    table = IdTable({n: f"4932.{n}" for n in ("YAL001C", "YAL002W", "YAL003W")})
    ref = load_kegg(p, 4932, table)
    assert ref.sets == {"sce00010": frozenset({"4932.YAL001C", "4932.YAL002W", "4932.YAL003W"})}


@pytest.mark.parametrize("n,kept", [(1, False), (2, True)])
def test_complex_min_two(tmp_path, n, kept):
    ref = load_corum(_corum(tmp_path, [("1", _proteins(n))]), HUMAN)
    assert ("1" in ref.sets) is kept
