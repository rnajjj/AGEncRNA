"""Prepare versioned website CSVs from existing final analyses; no database writes."""
import os
from datetime import datetime
import hashlib
import json
from pathlib import Path
import re
import shutil
import struct

import numpy as np
import pandas as pd

from data_contracts import AGE_STARTS, age_group, candidate_key, display_cell_type, join_unique_cells, plot_tag

ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
RELEASE = "2026-09-23_v1"
OUT = ROOT / "data/website_exports" / RELEASE
FINAL = ROOT / "rerun/09_aging_ncRNA/results/final_ncRNA_candidate_summary"
ENRICHMENT = FINAL / "FDR0.05_GO_KEGG_enrichment"
SOURCES = set()
TABLES = {}
CHECKS = {}
SOURCE_MAPPING = {
    "2": "PRJNA708200", "21": "PRJNA1099287", "23": "PRJNA1133168",
    "24": "PRJNA1088429", "26": "PRJNA978083", "27": "PRJNA1053388",
    "28": "PRJNA1020551", "34": "PRJNA1023679", "35": "PRJNA999595",
    "36": "PRJNA940788", "42": "PRJNA975614", "48": "PRJNA903873",
    "53": "PRJNA891322", "60": "10x_Genomics", "62": "PRJNA849954",
    "78": "PRJNA1144917", "85": "PRJEB51235", "99": "PRJNA751391",
    "105": "PRJNA1121237", "109": "PRJNA884704", "110": "PRJNA940789",
}
CELL_COLUMNS = ["cell_id", "cell_type", "sample_source", "sample_id", "personid", "gender", "age", "nfeature_rna", "ncount_rna", "percent_mt", "log10_genes_per_umi", "seurat_cluster", "age_group", "umap_1", "umap_2"]
CELL_LIMITS = {"cell_id": 255, "cell_type": 50, "sample_source": 50, "sample_id": 50, "personid": 50, "gender": 10, "age": 10, "seurat_cluster": 20, "age_group": 20}


def audit(message):
    with (ROOT / "change.log").open("a", encoding="utf-8") as stream:
        stream.write(f"\n[{datetime.now().astimezone().isoformat(timespec='seconds')}] website-data: {message}\n")


def read(path, **kwargs):
    path = Path(path)
    if not path.is_absolute():
        path = ROOT / path
    SOURCES.add(path)
    return pd.read_csv(path, dtype=str, keep_default_na=False, encoding="utf-8-sig", **kwargs)


def write_table(name, frame, role):
    path = OUT / name
    if path.exists():
        raise FileExistsError(f"Refusing to replace existing export: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding="utf-8", lineterminator="\n", float_format="%.17g")
    TABLES[name] = {"rows": len(frame), "columns": list(frame), "role": role}
    audit(f"Wrote {name}: {len(frame)} rows; {role}.")


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def cells():
    md = read("data/raw/pbmc_67donor/pbmc_metadata.csv").rename(columns={"Unnamed: 0": "cell_id"})
    assert len(md) == 607079 and md.cell_id.nunique() == len(md)
    assert md.personid.str.split("_").str[0].eq(md.exp_names).all()
    assert md.groupby("personid").exp_names.nunique().eq(1).all()
    assert md.groupby("personid").age.nunique().eq(1).all()
    assert md.groupby("personid").gender.nunique().eq(1).all()
    assert not md.Cell_Type_L1.eq("Unclassified_technical").any()
    rds = read(OUT / "source_metadata/final_object_metadata.csv")
    matched = join_unique_cells(md[["cell_id"]], rds)
    for column in ["Cell_Type_L1", "Sub_cell_type", "personid", "age", "gender", "exp_names"]:
        assert matched[column].tolist() == md[column].replace("NA", "").tolist(), column
    umap = read("rerun/02_clisi_theta_select/results/umap_theta0_with_meta.csv").rename(columns={"barcode": "cell_id"})
    points = join_unique_cells(md[["cell_id"]], umap)
    assert points.Cell_Type_L1.tolist() == md.Cell_Type_L1.tolist()
    for column in ["UMAP1", "UMAP2"]:
        assert np.isfinite(pd.to_numeric(points[column])).all()
    assert set(md.exp_names) == set(SOURCE_MAPPING)
    for run, expected in [("SRR29319770", "PRJNA1121237"), ("SRR21728294", "PRJNA884704")]:
        ena = read(OUT / f"source_metadata/ena/{run}.tsv", sep="\t")
        assert len(ena) == 1 and ena.iloc[0].run_accession == run and ena.iloc[0].study_accession == expected
    displayed = [display_cell_type(l1, sub) for l1, sub in zip(md.Cell_Type_L1, md.Sub_cell_type)]
    result = pd.DataFrame({
        "cell_id": md.cell_id, "cell_type": displayed,
        "sample_source": md.exp_names.map(SOURCE_MAPPING), "sample_id": md.sample_names,
        "personid": md.personid, "gender": md.gender.replace({"None": "Unknown"}), "age": md.age,
        "nfeature_rna": pd.to_numeric(md.nFeature_RNA), "ncount_rna": pd.to_numeric(md.nCount_RNA),
        "percent_mt": pd.to_numeric(md["percent.mt"]),
        "seurat_cluster": matched.coarse_cluster_res005,
        "age_group": [age_group(value) for value in md.age],
        "umap_1": pd.to_numeric(points.UMAP1), "umap_2": pd.to_numeric(points.UMAP2),
    })
    assert result.nfeature_rna.gt(0).all() and result.ncount_rna.gt(0).all()
    assert result.nfeature_rna.le(result.ncount_rna).all()
    assert result.percent_mt.between(0, 100).all()
    result["log10_genes_per_umi"] = np.log10(result.nfeature_rna / result.ncount_rna)
    result = result[CELL_COLUMNS].sort_values("cell_id", kind="stable")
    for column, maximum in CELL_LIMITS.items():
        assert result[column].astype(str).str.len().max() <= maximum, column
        assert not result[column].eq("").any(), column
    write_table("tables/single_cell_data.csv", result, "direct alignment with existing SingleCellData fields")
    preview = result.groupby(["cell_type", "personid"], sort=False).head(3)
    assert set(preview.personid) == set(result.personid) and set(preview.cell_type) == set(result.cell_type)
    write_table("preview/single_cell_data_preview.csv", preview, "up to three cells per donor/display group; deterministic preview, not the full cohort")

    raw = read("rerun/celltypist_test/results/celltypist_predictions_per_cell.csv").rename(columns={"Unnamed: 0": "cell_id"})
    prediction_columns = [c for c in raw if c.startswith("celltypist_")]
    raw = raw[["cell_id", *prediction_columns]].rename(columns={c: c + "_raw" for c in prediction_columns})
    side = join_unique_cells(md[["cell_id", "Cell_Type_L1", "Sub_cell_type", "exp_names", "batch", "gender"]], raw)
    fine = read("rerun/08_reassembly/results/per_cell_reassign_table_v2.csv").rename(columns={"barcode": "cell_id"})
    assert fine.cell_id.is_unique
    side = side.merge(fine[["cell_id", "bucket", "cluster"]], on="cell_id", how="left", validate="one_to_one", sort=False)
    side["fine_origin_cluster"] = (side.bucket.fillna("") + ":" + side.cluster.fillna("")).where(side.bucket.notna(), "")
    side["coarse_cluster_res005"] = matched.coarse_cluster_res005
    side["cell_type_display"] = displayed
    side["subtype_missing"] = md.Sub_cell_type.isin(["", "NA"]).astype(int)
    side["Sub_cell_type"] = side.Sub_cell_type.replace("NA", "")
    side = side.rename(columns={"batch": "batch_original_unreliable", "gender": "gender_original", "bucket": "fine_origin_bucket", "cluster": "fine_origin_cluster_number"}).fillna("")
    confidence = read("rerun/08_reassembly/results/FINAL_annotation_table_with_confidence.csv")
    confidence["Sub_cell_type"] = confidence.Sub_cell_type.replace("NA", "")
    confidence = confidence[confidence.Cell_Type_L1 != "Unclassified_technical"]
    side = side.merge(confidence[["Cell_Type_L1", "Sub_cell_type", "annotation_confidence"]], on=["Cell_Type_L1", "Sub_cell_type"], how="left", validate="many_to_one", sort=False)
    assert side.annotation_confidence.notna().all()
    write_table("annotations/cell_annotations.csv", side.sort_values("cell_id", kind="stable"), "final annotations plus separately named raw predictions and historical fine-cluster origins; not direct legacy-schema import")
    counts = side.groupby(["Cell_Type_L1", "Sub_cell_type", "cell_type_display", "subtype_missing"], dropna=False).agg(n_cells=("cell_id", "size")).reset_index()
    for row in confidence.itertuples():
        observed = counts[(counts.Cell_Type_L1 == row.Cell_Type_L1) & (counts.Sub_cell_type == row.Sub_cell_type)]
        assert len(observed) == 1 and int(observed.iloc[0].n_cells) == int(row.n_cells)
    write_table("summaries/cell_type_counts.csv", counts, "final annotation group counts with explicit subtype fallback")
    donors = result.groupby("personid").agg(age=("age", "first"), gender=("gender", "first"), sample_source=("sample_source", "first"), n_cells=("cell_id", "size")).reset_index()
    old_donors = read("data/raw/pbmc_67donor/cohort_donor_level.csv")
    assert set(donors.personid) == set(old_donors.personid)
    actual_donors = donors.set_index("personid")
    assert all(int(actual_donors.loc[row.personid, "n_cells"]) == int(row.n_cells_total) for row in old_donors.itertuples())
    write_table("summaries/donors.csv", donors, "donor-level counts; cross-checked against curated donor summary")
    mapping = []
    for code, project in SOURCE_MAPPING.items():
        subset = md[md.exp_names == code]
        mapping.append({"exp_names": code, "sample_source": project, "n_cells": len(subset), "n_donors": subset.personid.nunique(), "provenance": "ENA_public_run_record" if code in ("105", "109") else "existing_website_export_script"})
    write_table("mappings/sample_sources.csv", pd.DataFrame(mapping).sort_values("exp_names"), "21 source IDs; two formerly missing mappings supplemented from ENA")
    bins = [{"age_group": str(i + 1), "lower_inclusive": start, "upper_exclusive": AGE_STARTS[i + 1] if i + 1 < len(AGE_STARTS) else "", "n_cells": int(result.age_group.eq(str(i + 1)).sum())} for i, start in enumerate(AGE_STARTS)]
    write_table("mappings/age_groups.csv", pd.DataFrame(bins), "legacy 11 age groups used for display only; age model remains continuous")
    CHECKS["cells"] = {"rows": len(result), "donors": len(donors), "display_groups": len(counts), "l1_groups": md.Cell_Type_L1.nunique(), "coarse_clusters_retained": result.seurat_cluster.nunique(), "subtype_fallback_cells": int(side.subtype_missing.sum()), "unknown_gender_cells": int(result.gender.eq("Unknown").sum()), "fine_origin_missing_cells": int(side.fine_origin_cluster.eq("").sum()), "preview_rows": len(preview), "max_lengths": {c: int(result[c].astype(str).str.len().max()) for c in CELL_LIMITS}}


def candidates():
    source = read(FINAL / "FDR0.05_ncRNA\u57fa\u56e0\u6e05\u5355.csv")
    assert len(source) == 19
    source = source.rename(columns={"\u7ec6\u80de\u7c7b\u578b": "analysis_unit", "ncRNA\u57fa\u56e0": "gene", "\u6863\u4f4d(high_confidence=FDR\u5c0f\u4e8e0.05, exploratory=FDR\u5c0f\u4e8e0.25)": "confidence_tier", "FDR": "fdr_ncrna_subset", "logFC_per\u5c81": "logfc_per_year", "\u5e74\u9f84\u53d8\u5316\u8d8b\u52bf": "source_age_trend"})
    source = source.sort_values(["analysis_unit", "gene"], kind="stable").reset_index(drop=True)
    assert not source.duplicated(["analysis_unit", "gene"]).any()
    assert source.confidence_tier.eq("high_confidence").all()
    assert pd.to_numeric(source.fdr_ncrna_subset).between(0, 0.05, inclusive="left").all()
    source["id"] = np.arange(1, 20)
    source["candidate_key"] = [candidate_key(u, g) for u, g in zip(source.analysis_unit, source.gene)]
    assert source.candidate_key.is_unique and source.gene.nunique() == 16
    summary = read(ENRICHMENT / "FDR0.05_GO_KEGG_enrichment_summary.csv").rename(columns={"ncRNA_gene": "gene"})
    source = source.merge(summary, on=["analysis_unit", "gene"], validate="one_to_one", how="left")
    assert source.ncRNA_biotype.notna().all()
    assert np.allclose(pd.to_numeric(source.fdr_ncrna_subset), pd.to_numeric(source.FDR_ncRNA_subset), rtol=1e-12, atol=0)
    source["direction"] = np.where(pd.to_numeric(source.logfc_per_year) > 0, "up", "down")
    assert pd.to_numeric(source.logfc_per_year).ne(0).all()
    assert source.source_age_trend.str.startswith("\u4e0a\u8c03").eq(source.direction.eq("up")).all()
    assets = []
    source["age_trend_image"] = ""
    source["correlation_histogram_image"] = ""
    for i, row in source.iterrows():
        tag = plot_tag(row.analysis_unit, row.gene)
        for kind, folder, suffix, field in [("age_trend", "FDR0.05_age_trend_plots", "_age_trend.png", "age_trend_image"), ("correlation_histogram", "FDR0.05_correlation_histograms", "_corr_histogram.png", "correlation_histogram_image")]:
            original = FINAL / folder / (tag + suffix)
            SOURCES.add(original)
            body = original.read_bytes()
            assert body[:8] == b"\x89PNG\r\n\x1a\n" and body[12:16] == b"IHDR"
            width, height = struct.unpack(">II", body[16:24])
            relative = f"aging_ncrna/{RELEASE}/{row.candidate_key}_{kind}.png"
            target = OUT / "assets" / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            assert not target.exists()
            shutil.copyfile(original, target)
            assert digest(original) == digest(target)
            source.at[i, field] = relative
            assets.append({"candidate_id": row.id, "candidate_key": row.candidate_key, "kind": kind, "source_path": original.relative_to(ROOT).as_posix(), "static_path": relative, "sha256": digest(target), "width": width, "height": height})
    candidate_columns = ["id", "candidate_key", "analysis_unit", "gene", "ncRNA_biotype", "fdr_ncrna_subset", "logfc_per_year", "direction", "confidence_tier", "age_trend_image", "correlation_histogram_image"]
    write_table("tables/aging_ncrna_candidates.csv", source[candidate_columns], "19 proposed candidate rows; id is release-local, candidate_key is stable business identity")
    write_table("mappings/candidate_images.csv", pd.DataFrame(assets), "38 byte-identical PNGs; static paths to be deployed later")
    diagnostic_columns = ["id", "candidate_key", "Top200\u76f8\u5173\u7cfb\u6570\u622a\u65ad\u503c(\u89c2\u6d4b)", "\u7f6e\u6362\u68c0\u9a8c\u96f6\u5206\u5e03\u4e2d\u4f4d\u6570\u622a\u65ad\u503c", "\u7f6e\u6362\u68c0\u9a8c\u7ecf\u9a8cp\u503c"]
    diagnostics = source[diagnostic_columns].rename(columns={"id": "candidate_id", "Top200\u76f8\u5173\u7cfb\u6570\u622a\u65ad\u503c(\u89c2\u6d4b)": "observed_top200_cutoff", "\u7f6e\u6362\u68c0\u9a8c\u96f6\u5206\u5e03\u4e2d\u4f4d\u6570\u622a\u65ad\u503c": "permutation_null_median_cutoff", "\u7f6e\u6362\u68c0\u9a8c\u7ecf\u9a8cp\u503c": "permutation_p_raw"})
    write_table("internal/candidate_diagnostics.csv", diagnostics, "source diagnostics preserved for internal traceability; not a proposed public page section")
    partners = read(FINAL / "FDR0.05_ncRNA\u76f8\u5173mRNA\u57fa\u56e0\u660e\u7ec6.csv").rename(columns={"\u7ec6\u80de\u7c7b\u578b": "analysis_unit", "ncRNA\u57fa\u56e0": "gene", "\u76f8\u5173mRNA\u57fa\u56e0": "mrna_gene", "Spearman\u76f8\u5173\u7cfb\u6570": "spearman_r", "\u76f8\u5173\u6027\u6392\u540d(1-200)": "rank"})
    partners = partners.merge(source[["id", "analysis_unit", "gene"]].rename(columns={"id": "candidate_id"}), on=["analysis_unit", "gene"], validate="many_to_one", how="left")
    assert partners.candidate_id.notna().all() and len(partners) == 3800
    assert pd.to_numeric(partners.spearman_r).between(-1, 1).all()
    partners["rank"] = pd.to_numeric(partners["rank"])
    partners = partners.sort_values(["candidate_id", "rank"], kind="stable")
    assert not partners.duplicated(["candidate_id", "mrna_gene"]).any()
    for _, group in partners.groupby("candidate_id"):
        assert group["rank"].tolist() == list(range(1, 201))
        assert np.all(np.diff(np.abs(pd.to_numeric(group.spearman_r))) <= 1e-12)
    partners["id"] = np.arange(1, len(partners) + 1)
    write_table("tables/ncrna_partner_genes.csv", partners[["id", "candidate_id", "mrna_gene", "spearman_r", "rank"]], "signed source correlations; source top200 rank retained without reranking")
    terms = []
    term_summary = []
    for row in source.itertuples():
        for database in ["GO_BP", "KEGG"]:
            path = ENRICHMENT / (plot_tag(row.analysis_unit, row.gene) + f"_{database}_full.csv")
            data = read(path)
            n_sig = 0
            if len(data):
                assert data.ID.is_unique and data.ncRNA_biotype.eq(row.ncRNA_biotype).all()
                adjusted = pd.to_numeric(data["p.adjust"])
                assert adjusted.between(0, 1).all()
                n_sig = int(adjusted.lt(0.25).sum())
                for term in data.to_dict("records"):
                    terms.append({"candidate_id": row.id, "database": database, "term_id": term["ID"], "description": term["Description"], "gene_ratio": term["GeneRatio"], "background_ratio": term["BgRatio"], "p_value": term["pvalue"], "p_adjust": term["p.adjust"], "q_value": "" if term["qvalue"] in ("", "NA", "NaN") else term["qvalue"], "gene_ids": term["geneID"], "gene_count": int(term["Count"]), "rich_factor": term.get("RichFactor", ""), "fold_enrichment": term.get("FoldEnrichment", ""), "z_score": term.get("zScore", ""), "significant_fdr025": float(term["p.adjust"]) < 0.25})
            expected = int(getattr(row, "n_GO_BP_sig_fdr025" if database == "GO_BP" else "n_KEGG_sig_fdr025"))
            assert n_sig == expected, (row.analysis_unit, row.gene, database, n_sig, expected)
            term_summary.append({"candidate_id": row.id, "database": database, "n_terms_all": len(data), "n_significant_fdr025": n_sig, "source_file": path.relative_to(ROOT).as_posix()})
    term_frame = pd.DataFrame(terms).sort_values(["candidate_id", "database", "term_id"], kind="stable")
    term_frame["significant_fdr025"] = term_frame.significant_fdr025.astype(int)
    term_frame.insert(0, "id", np.arange(1, len(term_frame) + 1))
    assert not term_frame.duplicated(["candidate_id", "database", "term_id"]).any()
    write_table("tables/ncrna_enrichment_terms.csv", term_frame, "full GO_BP/KEGG terms; adjusted-p threshold0.25 is distinct from candidate FDR0.05")
    write_table("summaries/candidate_enrichment_counts.csv", pd.DataFrame(term_summary), "38 candidate/database rows, including zero-significance results")
    CHECKS["candidates"] = {"candidate_rows": len(source), "unique_genes": source.gene.nunique(), "analysis_units": source.analysis_unit.nunique(), "partner_rows": len(partners), "enrichment_rows": len(term_frame), "enrichment_files": len(term_summary), "image_files": len(assets), "significant_terms_fdr025": int(term_frame.significant_fdr025.sum())}


def metadata():
    schema = {"release": RELEASE, "encoding": "UTF-8 without BOM", "line_ending": "LF", "null_policy": "empty CSV fields mean missing; do not convert unknown sex to M/F or absent subtype to a fabricated label", "single_cell_data_columns": CELL_COLUMNS, "single_cell_char_max_lengths": CELL_LIMITS, "candidate_identity": {"id": "integer unique within this release; child candidate_id references it", "candidate_key": "stable digest of exact analysis_unit and gene; use to reconcile future releases", "unique_together": ["analysis_unit", "gene"]}, "new_tables_required": ["AgingNcRNACandidate", "NcRNAPartnerGene", "NcRNAEnrichmentTerm"], "tables": TABLES}
    (OUT / "schema.json").write_text(json.dumps(schema, ensure_ascii=False, indent=2), encoding="utf-8")
    (OUT / "build_checks.json").write_text(json.dumps(CHECKS, ensure_ascii=False, indent=2), encoding="utf-8")
    source_paths = [ROOT / "rerun/08_reassembly/results/final_annotated_obj.rds", Path(__file__).resolve().parents[2] / "analysis/legacy/export/export_to_database.R", Path(__file__).resolve().parents[2] / "analysis/legacy/preprocessing_integration/log_transform_annotate_genes.R", Path(__file__).resolve().parents[2] / "analysis/legacy/coexpression_network/select_ncrna_coexpressed_genes.R", ROOT / "rerun/09_aging_ncRNA/scripts/08_pseudobulk_aggregation.R", ROOT / "rerun/09_aging_ncRNA/scripts/35_fdr005_go_kegg_enrichment.R", ROOT / "ncRNAdatabase/app02/models.py", Path(__file__), Path(__file__).with_name("data_contracts.py"), Path(__file__).with_name("extract_final_metadata.R")]
    SOURCES.update(source_paths)
    audit("Computing source/output SHA-256 manifest; includes the original final RDS without modifying it.")
    sources = [{"path": p.relative_to(ROOT).as_posix(), "bytes": p.stat().st_size, "sha256": digest(p)} for p in sorted(SOURCES)]
    outputs = [{"path": p.relative_to(OUT).as_posix(), "bytes": p.stat().st_size, "sha256": digest(p)} for p in sorted(OUT.rglob("*")) if p.is_file() and p.name != "manifest.json"]
    manifest = {"release": RELEASE, "created_at": datetime.now().astimezone().isoformat(), "state": "prepared_not_imported", "source_files": sources, "output_files": outputs, "component_status": {"cells": "prepared_existing_schema", "annotations": "sidecar_requires_future_schema_or_download_handling", "candidates_partners_enrichment": "prepared_new_tables_required", "images": "copied_not_deployed", "markers": "requires_final_group_exports; historical statistics excluded", "expression_matrix": "out_of_scope_not_exported"}}
    (OUT / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(CHECKS, ensure_ascii=False, indent=2))


def main():
    if (OUT / "manifest.json").exists():
        raise FileExistsError("Completed release already exists; use a new release directory")
    audit(f"Building website data release {RELEASE}; no database or webpage writes.")
    cells()
    candidates()
    metadata()
    audit("Website data files built. Independent serialized-output validation and marker audit documentation follow before completion is claimed.")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        audit(f"Data preparation stopped: {type(exc).__name__}: {exc}. Existing source data and database untouched.")
        raise
