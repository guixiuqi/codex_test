from __future__ import annotations

from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from scipy import sparse
from sqlalchemy import text

from src.db import get_engine, init_db


def _to_dense_row(matrix, row_idx: int) -> np.ndarray:
    row = matrix[row_idx]
    if sparse.issparse(row):
        return row.toarray().ravel()
    return np.asarray(row).ravel()


def ingest_anndata(
    adata_path: str | Path,
    sample_id: str,
    data_type: str,
    clinical_grade_col: str,
    clinical_label_col: str,
    cell_type_col: str,
    malignant_col: str,
    cluster_col: str,
    db_path: str | Path = "data/colorectal_sc_spatial.db",
    gene_whitelist: Iterable[str] | None = None,
) -> None:
    import anndata as ad

    adata = ad.read_h5ad(adata_path)
    engine = get_engine(db_path)
    init_db(engine)

    obs = adata.obs.copy()
    obs = obs.assign(
        cell_id=obs.index.astype(str),
        sample_id=sample_id,
        data_type=data_type,
        clinical_grade=obs.get(clinical_grade_col, pd.Series(index=obs.index, dtype=str)).astype(str),
        clinical_label=obs.get(clinical_label_col, pd.Series(index=obs.index, dtype=str)).astype(str),
        cell_type=obs.get(cell_type_col, pd.Series(index=obs.index, dtype=str)).astype(str),
        malignant=obs.get(malignant_col, pd.Series(0, index=obs.index)).astype(int),
        cluster=obs.get(cluster_col, pd.Series(index=obs.index, dtype=str)).astype(str),
    )

    umap_1 = umap_2 = np.nan
    if "X_umap" in adata.obsm:
        umap_1 = adata.obsm["X_umap"][:, 0]
        umap_2 = adata.obsm["X_umap"][:, 1]

    spatial_x = spatial_y = np.nan
    if "spatial" in adata.obsm:
        spatial_x = adata.obsm["spatial"][:, 0]
        spatial_y = adata.obsm["spatial"][:, 1]

    cell_df = pd.DataFrame(
        {
            "cell_id": obs["cell_id"].values,
            "sample_id": obs["sample_id"].values,
            "data_type": obs["data_type"].values,
            "clinical_grade": obs["clinical_grade"].values,
            "clinical_label": obs["clinical_label"].values,
            "cell_type": obs["cell_type"].values,
            "malignant": obs["malignant"].values,
            "cluster": obs["cluster"].values,
            "umap_1": umap_1,
            "umap_2": umap_2,
            "spatial_x": spatial_x,
            "spatial_y": spatial_y,
        }
    )

    genes = adata.var_names.astype(str)
    if gene_whitelist:
        gene_set = set(gene_whitelist)
        keep = [i for i, g in enumerate(genes) if g in gene_set]
        genes = genes[keep]
    else:
        keep = list(range(len(genes)))

    rows = []
    for i, cell_id in enumerate(cell_df["cell_id"].values):
        expr = _to_dense_row(adata.X[:, keep], i)
        nz = np.where(expr > 0)[0]
        for j in nz:
            rows.append((cell_id, genes[j], float(expr[j])))

    expr_df = pd.DataFrame(rows, columns=["cell_id", "gene", "expression"])

    with engine.begin() as conn:
        conn.execute(
            text("DELETE FROM gene_expression WHERE cell_id IN (SELECT cell_id FROM cells WHERE sample_id = :sample_id)"),
            {"sample_id": sample_id},
        )
        conn.execute(text("DELETE FROM cells WHERE sample_id = :sample_id"), {"sample_id": sample_id})

    cell_df.to_sql("cells", engine, if_exists="append", index=False)
    if not expr_df.empty:
        expr_df.to_sql("gene_expression", engine, if_exists="append", index=False)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Ingest single-cell/spatial AnnData into SQLite")
    parser.add_argument("--adata", required=True, help="Path to .h5ad file")
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--data-type", choices=["scRNA", "spatial"], required=True)
    parser.add_argument("--clinical-grade-col", default="clinical_grade")
    parser.add_argument("--clinical-label-col", default="clinical_label")
    parser.add_argument("--cell-type-col", default="cell_type")
    parser.add_argument("--malignant-col", default="malignant")
    parser.add_argument("--cluster-col", default="leiden")
    parser.add_argument("--db-path", default="data/colorectal_sc_spatial.db")
    parser.add_argument("--genes", nargs="*", help="Optional list of genes to persist")

    args = parser.parse_args()

    ingest_anndata(
        adata_path=args.adata,
        sample_id=args.sample_id,
        data_type=args.data_type,
        clinical_grade_col=args.clinical_grade_col,
        clinical_label_col=args.clinical_label_col,
        cell_type_col=args.cell_type_col,
        malignant_col=args.malignant_col,
        cluster_col=args.cluster_col,
        db_path=args.db_path,
        gene_whitelist=args.genes,
    )
