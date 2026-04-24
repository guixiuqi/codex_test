# 结直肠癌单细胞 + 空间转录组数据库（可视化）

这个项目提供一个轻量数据库与可视化页面，用于你提出的核心需求：

1. 聚类可视化（UMAP / 空间坐标）
2. 细胞类型注释可视化
3. 不同临床分级的细胞类型占比
4. 单个基因在不同细胞类型上的表达
5. 某基因在不同临床标签样本中的恶性细胞表达

## 1) 安装依赖

```bash
pip install -r requirements.txt
```

## 2) 导入数据（`.h5ad`）

确保 `adata.obs` 中至少包含（可通过参数映射）：

- 临床分级：如 `clinical_grade`
- 临床标签：如 `clinical_label`
- 细胞类型：如 `cell_type`
- 恶性标记：如 `malignant`（0/1）
- 聚类：如 `leiden`

示例（scRNA）：

```bash
python -m src.data_loader \
  --adata /path/to/sc_data.h5ad \
  --sample-id CRC_001 \
  --data-type scRNA \
  --clinical-grade-col clinical_grade \
  --clinical-label-col clinical_label \
  --cell-type-col cell_type \
  --malignant-col malignant \
  --cluster-col leiden
```

示例（Spatial）：

```bash
python -m src.data_loader \
  --adata /path/to/spatial_data.h5ad \
  --sample-id CRC_001_SP \
  --data-type spatial
```

> 如果 `obsm['X_umap']` 存在会显示 UMAP；如果 `obsm['spatial']` 存在会显示空间分布。

## 3) 启动可视化数据库

```bash
streamlit run app.py
```

## 4) 数据库结构（SQLite）

数据库默认路径：`data/colorectal_sc_spatial.db`

- `cells`：细胞/spot 元信息（样本、分级、标签、细胞类型、恶性、聚类、UMAP/空间坐标）
- `gene_expression`：长表表达矩阵（cell_id, gene, expression）

## 5) 你后续可扩展的方向

- 加入差异表达（DEG）模块（按 cell type/grade/label 比较）
- 增加生存信息与 Cox / KM 关联
- 空间邻域与细胞互作（CellChat/NicheNet）
- 用户登录与多课题权限管理（PostgreSQL + FastAPI）
