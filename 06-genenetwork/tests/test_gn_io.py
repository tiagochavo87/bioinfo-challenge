import gzip

import pytest

from genenetwork.io import (Resolver, detect_format, load_network, read_biogrid, read_edgelist, read_gene_list,
                            read_gene_table, read_string_aliases, read_string_info, read_string_links, tidy_edges)

from gn_helpers import karate_string, write


def test_tidy_edges_undirected_loops_and_duplicates():
    t = tidy_edges(["A", "B", "A", "C", "D"], ["B", "A", "A", "D", "C"], [0.5, 0.9, 1.0, 0.2, 0.3])
    assert t.values.tolist() == [["A", "B", 0.9], ["C", "D", 0.3]]


def test_string_links_both_directions_cutoff_and_names(tmp_path):
    links, info = karate_string(tmp_path)
    full, names = read_string_links(links)
    assert len(full) == 78 and full.weight.between(0.4, 1.0).all()
    hi, _ = read_string_links(links, min_score=700, info=read_string_info(info))
    assert 0 < len(hi) < 78 and hi.weight.min() >= 0.7
    assert set(hi.a).union(hi.b) <= {f"G{i}" for i in range(34)}


def test_string_duplicate_names_keep_proteins_apart(tmp_path):
    p = write(tmp_path, "l.txt", "protein1 protein2 combined_score\nX.1 X.2 900\nX.2 X.3 900\n")
    info = write(tmp_path, "i.txt", "#id\tname\nX.1\tTP53\nX.2\tMDM2\nX.3\tTP53\n")
    e, names = read_string_links(p, info=read_string_info(info))
    assert sorted(set(e.a) | set(e.b)) == ["MDM2", "TP53", "X.3"]


def test_string_rejects_other_files(tmp_path):
    with pytest.raises(ValueError):
        read_string_links(write(tmp_path, "x.txt", "gene\tother\nA\tB\n"))


def test_biogrid_tab3_physical_organism_and_publications(tmp_path):
    head = ("#BioGRID Interaction ID\tOfficial Symbol Interactor A\tOfficial Symbol Interactor B\t"
            "Experimental System Type\tPublication Source\tOrganism ID Interactor A\tOrganism ID Interactor B\n")
    rows = ["1\tTP53\tMDM2\tphysical\tPUBMED:1\t9606\t9606", "2\tMDM2\tTP53\tphysical\tPUBMED:2\t9606\t9606",
            "3\tTP53\tMDM2\tphysical\tPUBMED:2\t9606\t9606", "4\tTP53\tATM\tgenetic\tPUBMED:3\t9606\t9606",
            "5\tTP53\tE6\tphysical\tPUBMED:4\t9606\t10566", "6\tTP53\tTP53\tphysical\tPUBMED:5\t9606\t9606"]
    p = write(tmp_path, "BIOGRID-ORGANISM-x.tab3.txt", head + "\n".join(rows) + "\n")
    assert detect_format(p) == "biogrid"
    e = read_biogrid(p, organism=9606)
    assert e.values.tolist() == [["MDM2", "TP53", 2.0]]
    assert len(read_biogrid(p, physical_only=False)) == 3


@pytest.mark.parametrize("name,text,n,w", [
    ("e.tsv", "A\tB\t0.5\nB\tC\t2\n", 2, [0.5, 2.0]),
    ("e.csv", "source,target,score\nA,B,1\nB,C,3\n", 2, [1.0, 3.0]),
    ("e.txt", "gene1 gene2\nA B\nB C\nC A\n", 3, [1.0, 1.0, 1.0]),
    ("e.sif", "A pp B C\nC pp D\n", 3, [1.0, 1.0, 1.0]),
])
def test_edge_lists(tmp_path, name, text, n, w):
    e = read_edgelist(write(tmp_path, name, text))
    assert len(e) == n and sorted(e.weight.tolist()) == sorted(w)


def test_edge_list_named_weight_column(tmp_path):
    p = write(tmp_path, "e.tsv", "a\tb\tpvalue\tr\nA\tB\t0.01\t0.8\nB\tC\t0.2\t0.3\n")
    assert read_edgelist(p, weight_column="r").weight.tolist() == [0.8, 0.3]
    with pytest.raises(ValueError):
        read_edgelist(p, weight_column="nope")


def test_gene_lists(tmp_path):
    assert read_gene_list("TP53, MDM2,ATM") == ["TP53", "MDM2", "ATM"]
    p = write(tmp_path, "g.txt", "GENE\tHGNC_ID\nTP53\tHGNC:11998\nMDM2\tHGNC:6973\nTP53\tHGNC:11998\n")
    assert read_gene_list(p) == ["TP53", "MDM2"]
    genes, ids = read_gene_table(p)
    assert genes[:2] == ["TP53", "MDM2"] and ids[1] == "HGNC:6973"


def test_resolver_names_case_aliases_and_ambiguity(tmp_path):
    al = write(tmp_path, "a.txt", "#string_protein_id\talias\tsource\nX.1\tHGNC:1\tEnsembl_HGNC_hgnc_id\n"
                                  "X.1\tOLD1\tEnsembl_HGNC_prev_symbol\nX.2\tSHARED\tEnsembl_HGNC_alias_symbol\n"
                                  "X.3\tSHARED\tEnsembl_HGNC_alias_symbol\n")
    r = Resolver(nodes={"AARS1", "B", "C"}, id_to_node={"X.1": "AARS1", "X.2": "B", "X.3": "C"},
                 aliases=read_string_aliases(al))
    assert r.resolve("AARS1") == ("AARS1", "name")
    assert r.resolve("aars1")[0] == "AARS1"
    assert r.resolve("OLD1") == ("AARS1", "alias:prev_symbol")
    assert r.resolve("SHARED") == (None, "ambiguous")
    mapped, table = r.map_genes(["AARS", "B", "ZZZ"], hgnc_ids=["HGNC:1", "", ""])
    assert mapped == ["AARS1", "B"] and table.how.tolist()[-1] == "not found"


def test_load_network_autodetects_string(tmp_path):
    links, info = karate_string(tmp_path, gz=False)
    ld = load_network(links, info=info, min_score=500)
    assert ld.fmt == "string" and ld.graph.number_of_nodes() > 20
    assert any("500" in n for n in ld.notes)
    with pytest.raises(ValueError):
        load_network(links, min_score=1001)


def test_gzip_detected_by_content(tmp_path):
    p = tmp_path / "noext"
    with gzip.open(p, "wt", encoding="utf-8") as f:
        f.write("A\tB\nB\tC\n")
    assert len(read_edgelist(p)) == 2


def test_tsv_output_has_unix_line_endings(tmp_path):
    import pandas as pd

    from genenetwork.io import write_tsv
    p = tmp_path / "t.tsv"
    write_tsv(pd.DataFrame({"gene": ["A", "B"], "x": [1.0, 2.5]}), p)
    raw = p.read_bytes()
    assert b"\r" not in raw and raw.count(b"\n") == 3 and b"\n\n" not in raw
