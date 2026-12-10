"""Independently read back serialized website exports and compare to their sources."""
import os
from datetime import datetime
import hashlib
import json
import math
from pathlib import Path
import re

import numpy as np
import pandas as pd

ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
OUT = ROOT / "data/website_exports/2026-09-23_v1"
FINAL = ROOT / "rerun/09_aging_ncRNA/results/final_ncRNA_candidate_summary"


def read(path, **kwargs):
    return pd.read_csv(path, dtype=str, keep_default_na=False, encoding="utf-8-sig", **kwargs)


def sha(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def audit(message):
    with (ROOT / "change.log").open("a", encoding="utf-8") as stream:
        stream.write(f"\n[{datetime.now().astimezone().isoformat(timespec='seconds')}] data-validation: {message}\n")


def main():
    audit("Independent read-back validation started; no source, database or webpage changes.")
    cell = read(OUT / "tables/single_cell_data.csv")
    expected_columns = ["cell_id", "cell_type", "sample_source", "sample_id", "personid", "gender", "age", "nfeature_rna", "ncount_rna", "percent_mt", "log10_genes_per_umi", "seurat_cluster", "age_group", "umap_1", "umap_2"]
    assert list(cell) == expected_columns and len(cell) == 607079 and cell.cell_id.is_unique
    md = read(ROOT / "data/raw/pbmc_67donor/pbmc_metadata.csv").rename(columns={"Unnamed: 0": "cell_id"}).set_index("cell_id")
    assert set(cell.cell_id) == set(md.index)
    md = md.loc[cell.cell_id]
    expected_types = md.Sub_cell_type.where(~md.Sub_cell_type.isin(["", "NA"]), md.Cell_Type_L1)
    assert cell.cell_type.tolist() == expected_types.tolist()
    for dest, source in [("sample_id", "sample_names"), ("personid", "personid"), ("age", "age")]:
        assert cell[dest].tolist() == md[source].tolist()
    assert cell.gender.tolist() == md.gender.replace("None", "Unknown").tolist()
    for dest, source in [("nfeature_rna", "nFeature_RNA"), ("ncount_rna", "nCount_RNA"), ("percent_mt", "percent.mt")]:
        np.testing.assert_allclose(pd.to_numeric(cell[dest]), pd.to_numeric(md[source]), rtol=0, atol=1e-12)
    ratio = np.log10(pd.to_numeric(md.nFeature_RNA).to_numpy() / pd.to_numeric(md.nCount_RNA).to_numpy())
    np.testing.assert_allclose(pd.to_numeric(cell.log10_genes_per_umi), ratio, rtol=0, atol=1e-14)
    coords = read(ROOT / "rerun/02_clisi_theta_select/results/umap_theta0_with_meta.csv").set_index("barcode").loc[cell.cell_id]
    for target, original in [("umap_1", "UMAP1"), ("umap_2", "UMAP2")]:
        np.testing.assert_allclose(pd.to_numeric(cell[target]), pd.to_numeric(coords[original]), rtol=0, atol=1e-12)
    coarse = read(OUT / "source_metadata/final_object_metadata.csv").set_index("cell_id").loc[cell.cell_id]
    assert cell.seurat_cluster.tolist() == coarse.coarse_cluster_res005.tolist()
    cuts = [10, 20, 30, 40, 50, 60, 66, 70, 76, 80]
    expected_age = [str(1 + sum(float(a) >= bound for bound in cuts)) for a in md.age]
    assert cell.age_group.tolist() == expected_age
    source_map = read(OUT / "mappings/sample_sources.csv").set_index("exp_names").sample_source.to_dict()
    assert cell.sample_source.tolist() == md.exp_names.map(source_map).tolist()
    legacy_text = (ROOT / "Rscript/\u5bfc\u51fa\u6570\u636e\u5230\u6570\u636e\u5e93.R").read_text(encoding="utf-8-sig")
    legacy_map = dict(re.findall(r'"(\d+)"\s*=\s*"(PRJ[A-Z]+\d+|10x_Genomics)"', legacy_text))
    assert len(legacy_map) == 19 and all(source_map[key] == value for key, value in legacy_map.items())
    for code, run in [("105", "SRR29319770"), ("109", "SRR21728294")]:
        ena = read(OUT / f"source_metadata/ena/{run}.tsv", sep="\t")
        assert source_map[code] == ena.iloc[0].study_accession
    schema = json.loads((OUT / "schema.json").read_text(encoding="utf-8"))
    for column, limit in schema["single_cell_char_max_lengths"].items():
        assert cell[column].str.len().between(1, limit).all()
    preview = read(OUT / "preview/single_cell_data_preview.csv")
    assert len(preview) == 2621 and set(preview.cell_id) <= set(cell.cell_id)
    assert set(preview.personid) == set(cell.personid) and set(preview.cell_type) == set(cell.cell_type)
    side = read(OUT / "annotations/cell_annotations.csv").set_index("cell_id").loc[cell.cell_id]
    assert side.Cell_Type_L1.tolist() == md.Cell_Type_L1.tolist()
    assert side.Sub_cell_type.tolist() == md.Sub_cell_type.replace("NA", "").tolist()
    assert side.subtype_missing.isin(["0", "1"]).all()
    assert int(side.subtype_missing.astype(int).sum()) == 5029
    prediction = read(ROOT / "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv").rename(columns={"Unnamed: 0": "cell_id"}).set_index("cell_id").loc[cell.cell_id]
    for column in [c for c in prediction if c.startswith("celltypist_")]:
        assert side[column + "_raw"].tolist() == prediction[column].tolist()
    fine = read(ROOT / "rerun/08_reassembly/results/per_cell_reassign_table_v2.csv").set_index("barcode")
    covered = side.index.intersection(fine.index)
    assert len(covered) == 602050
    assert side.loc[covered, "fine_origin_bucket"].tolist() == fine.loc[covered, "bucket"].tolist()
    assert side.loc[covered, "fine_origin_cluster_number"].tolist() == fine.loc[covered, "cluster"].tolist()
    assert side.loc[side.index.difference(fine.index), "fine_origin_cluster"].eq("").all()
    audit("Cell read-back passed: all607079 barcodes, copied fields, global UMAP, QC formula, age bins, final labels, raw predictions and historical fine origins agree with sources.")
    cand = read(OUT / "tables/aging_ncrna_candidates.csv")
    original_cand = read(FINAL / "FDR0.05_ncRNA\u57fa\u56e0\u6e05\u5355.csv").set_index(["\u7ec6\u80de\u7c7b\u578b", "ncRNA\u57fa\u56e0"])
    assert len(cand) == 19 and cand.id.is_unique and cand.candidate_key.is_unique and cand.gene.nunique() == 16
    assert set(cand.analysis_unit) <= set(cell.cell_type) | {"Whole_PBMC"}
    for row in cand.itertuples():
        origin = original_cand.loc[(row.analysis_unit, row.gene)]
        assert math.isclose(float(row.fdr_ncrna_subset), float(origin["FDR"]), rel_tol=1e-14)
        assert float(row.logfc_per_year) == float(origin["logFC_per\u5c81"])
        assert (row.direction == "up") == (float(row.logfc_per_year) > 0)
        assert row.confidence_tier == "high_confidence" and 0 <= float(row.fdr_ncrna_subset) < 0.05
    parents = cand.set_index("id")
    partners = read(OUT / "tables/ncrna_partner_genes.csv")
    original_partners = read(FINAL / "FDR0.05_ncRNA\u76f8\u5173mRNA\u57fa\u56e0\u660e\u7ec6.csv").set_index(["\u7ec6\u80de\u7c7b\u578b", "ncRNA\u57fa\u56e0", "\u76f8\u5173mRNA\u57fa\u56e0"])
    assert len(partners) == 3800 and partners.id.is_unique and set(partners.candidate_id) == set(cand.id)
    for cid, group in partners.groupby("candidate_id"):
        assert sorted(group["rank"].astype(int)) == list(range(1, 201))
        assert group.mrna_gene.is_unique
        parent = parents.loc[cid]
        for row in group.itertuples():
            origin = original_partners.loc[(parent.analysis_unit, parent.gene, row.mrna_gene)]
            assert float(row.spearman_r) == float(origin["Spearman\u76f8\u5173\u7cfb\u6570"])
            assert row.rank == origin["\u76f8\u5173\u6027\u6392\u540d(1-200)"]
    terms = read(OUT / "tables/ncrna_enrichment_terms.csv")
    assert len(terms) == 53006 and terms.id.is_unique
    assert set(terms.candidate_id) <= set(cand.id)
    assert not terms.duplicated(["candidate_id", "database", "term_id"]).any()
    assert terms.significant_fdr025.astype(int).eq(pd.to_numeric(terms.p_adjust).lt(0.25).astype(int)).all()
    summary = read(FINAL / "FDR0.05_GO_KEGG_enrichment/FDR0.05_GO_KEGG_enrichment_summary.csv").set_index(["analysis_unit", "ncRNA_gene"])
    for parent in cand.itertuples():
        tag = re.sub(r"[^A-Za-z0-9]+", "_", parent.analysis_unit) + "_" + re.sub(r"[^A-Za-z0-9.-]+", "_", parent.gene)
        for database in ["GO_BP", "KEGG"]:
            original = read(FINAL / "FDR0.05_GO_KEGG_enrichment" / f"{tag}_{database}_full.csv").set_index("ID")
            selected = terms[(terms.candidate_id == parent.id) & (terms.database == database)].set_index("term_id")
            assert set(selected.index) == set(original.index)
            if len(selected):
                original = original.loc[selected.index]
                for new, old in [("p_value", "pvalue"), ("p_adjust", "p.adjust"), ("gene_count", "Count")]:
                    np.testing.assert_allclose(pd.to_numeric(selected[new]), pd.to_numeric(original[old]), rtol=0, atol=0)
                for new, old in [("q_value", "qvalue"), ("rich_factor", "RichFactor"), ("fold_enrichment", "FoldEnrichment"), ("z_score", "zScore")]:
                    if old in original:
                        a = pd.to_numeric(selected[new].replace({"": np.nan, "NA": np.nan, "NaN": np.nan}))
                        b = pd.to_numeric(original[old].replace({"": np.nan, "NA": np.nan, "NaN": np.nan}))
                        np.testing.assert_allclose(a, b, rtol=0, atol=0, equal_nan=True)
                for new, old in [("description", "Description"), ("gene_ids", "geneID"), ("gene_ratio", "GeneRatio"), ("background_ratio", "BgRatio")]:
                    assert selected[new].tolist() == original[old].tolist()
            n_sig = int(selected.significant_fdr025.astype(int).sum())
            expected = summary.loc[(parent.analysis_unit, parent.gene), "n_GO_BP_sig_fdr025" if database == "GO_BP" else "n_KEGG_sig_fdr025"]
            assert n_sig == int(expected)
    images = read(OUT / "mappings/candidate_images.csv")
    assert len(images) == 38 and not images.duplicated(["candidate_id", "kind"]).any()
    for row in images.itertuples():
        assert sha(ROOT / row.source_path) == sha(OUT / "assets" / row.static_path) == row.sha256
        parent = parents.loc[row.candidate_id]
        column = "age_trend_image" if row.kind == "age_trend" else "correlation_histogram_image"
        assert parent[column] == row.static_path
    manifest = json.loads((OUT / "manifest.json").read_text(encoding="utf-8"))
    for entry in manifest["output_files"]:
        assert sha(OUT / entry["path"]) == entry["sha256"], entry["path"]
    for entry in manifest["source_files"]:
        assert sha(ROOT / entry["path"]) == entry["sha256"], entry["path"]
    report = {"status": "PASS", "cell_rows": len(cell), "donors": cell.personid.nunique(), "display_groups": cell.cell_type.nunique(), "preview_rows": len(preview), "candidate_rows": len(cand), "unique_candidate_genes": cand.gene.nunique(), "partner_rows": len(partners), "enrichment_rows": len(terms), "significant_enrichment_rows_fdr025": int(terms.significant_fdr025.astype(int).sum()), "images": len(images), "source_hashes_verified": len(manifest["source_files"]), "output_hashes_verified": len(manifest["output_files"]), "marker_status": "legacy data excluded; final-group exports still required", "database_imported": False}
    (OUT / "validation_report.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    audit("Independent validation PASS: " + json.dumps(report, ensure_ascii=False))
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        audit(f"Independent validation FAILED ({type(exc).__name__}): {exc}")
        raise
