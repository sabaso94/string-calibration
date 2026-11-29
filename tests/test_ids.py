import pandas as pd

from mpn.ids import MappingReport, entrez_to_string, geneids, map_ids, sgd_to_string, uniprot_to_string


def _aliases(rows):
    return pd.DataFrame(rows, columns=["#string_protein_id", "alias", "source"])


def test_first_listed_wins_on_ambiguity():
    al = _aliases([
        ("9606.ENSP2", "P12345", "UniProt_AC"),
        ("9606.ENSP1", "P12345", "Ensembl_UniProt UniProt_AC"),
        ("9606.ENSP1", "Q99999", "UniProt_AC"),
        ("9606.ENSP3", "P00001", "UniProt_AC_isoform"),  # not the UniProt_AC source
    ])
    table = uniprot_to_string(al)
    assert table == {"P12345": "9606.ENSP2", "Q99999": "9606.ENSP1"}


def test_geneids_numeric_only():
    al = _aliases([
        ("9606.ENSP00000000233", "381", "Ensembl_HGNC_entrez_id UniProt_DR_GeneID"),
        ("9606.ENSP00000000233", "ARF5", "Ensembl_EntrezGene"),
        ("9606.ENSP00000000233", "999", "Ensembl_EntrezGene_trans_name"),
    ])
    assert geneids(al) == {"9606.ENSP00000000233": [381]}


def test_entrez_to_string_first_listed():
    al = _aliases([
        ("9606.B", "381", "UniProt_DR_GeneID"),
        ("9606.A", "381", "KEGG_GENEID"),
        ("9606.A", "382", "KEGG_GENEID"),
    ])
    assert entrez_to_string(al) == {"381": "9606.B", "382": "9606.A"}


def test_sgd_systematic_name_and_sgd_id():
    al = _aliases([
        ("4932.YAL001C", "S000000001", "SGD_ID UniProt_DR_SGD"),
        ("4932.YAL001C", "TFC3", "SGD_NAME"),
        ("4932.Q0010", "S000007257", "SGD_ID"),
    ])
    table = sgd_to_string(al)
    assert table["YAL001C"] == "4932.YAL001C"
    assert table["S000000001"] == "4932.YAL001C"
    assert table["Q0010"] == "4932.Q0010"
    assert "TFC3" not in table


def test_report_counts_absent():
    table = {"P1": "9606.A", "P2": "9606.A", "P3": "9606.B"}
    mapped, report = map_ids(["P1", "P2", "P3", "P4", "P4"], table)
    assert mapped == {"P1": "9606.A", "P2": "9606.A", "P3": "9606.B"}
    assert report == MappingReport(mapped=3, ambiguous=0, absent=1)


def test_report_counts_ambiguous():
    al = _aliases([("9606.A", "P1", "UniProt_AC"), ("9606.B", "P1", "UniProt_AC")])
    table = uniprot_to_string(al)
    _, report = map_ids(["P1"], table, ambiguous=table.ambiguous)
    assert report.ambiguous == 1 and report.mapped == 1
