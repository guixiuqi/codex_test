from __future__ import annotations

import pandas as pd
import plotly.express as px
import streamlit as st
from sqlalchemy import text

from src.db import get_engine, init_db


st.set_page_config(page_title="结直肠癌单细胞+空间数据库", layout="wide")
st.title("结直肠癌单细胞与空间转录组可视化数据库")

engine = get_engine()
init_db(engine)


@st.cache_data
def load_cells(sample_ids: list[str] | None = None) -> pd.DataFrame:
    with engine.connect() as conn:
        df = pd.read_sql(text("SELECT * FROM cells"), conn)
    if sample_ids:
        df = df[df["sample_id"].isin(sample_ids)]
    return df


@st.cache_data
def load_gene_expression(gene: str, malignant_only: bool = False) -> pd.DataFrame:
    q = """
    SELECT c.sample_id, c.clinical_grade, c.clinical_label, c.cell_type, c.malignant,
           g.gene, g.expression
    FROM gene_expression g
    JOIN cells c ON g.cell_id = c.cell_id
    WHERE g.gene = :gene
    """
    if malignant_only:
        q += " AND c.malignant = 1"
    with engine.connect() as conn:
        return pd.read_sql(text(q), conn, params={"gene": gene})


with engine.connect() as conn:
    sample_list = pd.read_sql(text("SELECT DISTINCT sample_id FROM cells ORDER BY sample_id"), conn)[
        "sample_id"
    ].tolist()

selected_samples = st.sidebar.multiselect("选择样本", sample_list, default=sample_list)
cells = load_cells(selected_samples)

if cells.empty:
    st.warning("数据库没有数据，请先运行 ingest 脚本导入 .h5ad 数据。")
    st.stop()

st.subheader("1) 聚类与细胞注释可视化")
color_by = st.selectbox("按什么上色", ["cluster", "cell_type", "clinical_grade", "clinical_label"])

if cells[["umap_1", "umap_2"]].notna().any().all():
    fig = px.scatter(
        cells,
        x="umap_1",
        y="umap_2",
        color=color_by,
        hover_data=["sample_id", "cell_type", "clinical_grade", "clinical_label"],
        opacity=0.7,
        title="UMAP 聚类图",
    )
    st.plotly_chart(fig, use_container_width=True)
else:
    st.info("未检测到 UMAP 坐标。")

if cells[["spatial_x", "spatial_y"]].notna().any().any():
    spatial_data = cells.dropna(subset=["spatial_x", "spatial_y"])
    fig_spatial = px.scatter(
        spatial_data,
        x="spatial_x",
        y="spatial_y",
        color=color_by,
        hover_data=["sample_id", "cell_type"],
        title="空间点位图",
    )
    fig_spatial.update_yaxes(autorange="reversed")
    st.plotly_chart(fig_spatial, use_container_width=True)

st.subheader("2) 不同临床分级的细胞类型占比")
grade_summary = (
    cells.groupby(["clinical_grade", "cell_type"], dropna=False)
    .size()
    .reset_index(name="n")
)
grade_summary["fraction"] = grade_summary["n"] / grade_summary.groupby("clinical_grade")["n"].transform("sum")
fig_grade = px.bar(
    grade_summary,
    x="clinical_grade",
    y="fraction",
    color="cell_type",
    title="Clinical Grade 内细胞类型占比",
)
st.plotly_chart(fig_grade, use_container_width=True)

st.subheader("3) 单基因在不同细胞类型的表达")
selected_gene = st.text_input("输入基因名", value="EPCAM").strip()
if selected_gene:
    gene_df = load_gene_expression(selected_gene, malignant_only=False)
    if gene_df.empty:
        st.warning(f"未找到基因 {selected_gene}。")
    else:
        fig_gene_celltype = px.violin(
            gene_df,
            x="cell_type",
            y="expression",
            color="cell_type",
            box=True,
            points=False,
            title=f"{selected_gene} 在不同细胞类型的表达",
        )
        st.plotly_chart(fig_gene_celltype, use_container_width=True)

st.subheader("4) 恶性肿瘤细胞中，某基因在不同临床标签样本中的表达")
if selected_gene:
    mal_df = load_gene_expression(selected_gene, malignant_only=True)
    if mal_df.empty:
        st.warning("未找到恶性细胞表达数据（malignant=1）。")
    else:
        fig_mal = px.box(
            mal_df,
            x="clinical_label",
            y="expression",
            color="clinical_label",
            points="outliers",
            title=f"恶性细胞中 {selected_gene} 在不同临床标签的表达",
        )
        st.plotly_chart(fig_mal, use_container_width=True)
