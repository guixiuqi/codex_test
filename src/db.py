from __future__ import annotations

from pathlib import Path
from sqlalchemy import create_engine, text


def get_engine(db_path: str | Path = "data/colorectal_sc_spatial.db"):
    Path(db_path).parent.mkdir(parents=True, exist_ok=True)
    return create_engine(f"sqlite:///{db_path}", future=True)


def init_db(engine) -> None:
    ddl = """
    CREATE TABLE IF NOT EXISTS cells (
        cell_id TEXT PRIMARY KEY,
        sample_id TEXT NOT NULL,
        data_type TEXT NOT NULL CHECK(data_type IN ('scRNA', 'spatial')),
        clinical_grade TEXT,
        clinical_label TEXT,
        cell_type TEXT,
        malignant INTEGER DEFAULT 0,
        cluster TEXT,
        umap_1 REAL,
        umap_2 REAL,
        spatial_x REAL,
        spatial_y REAL
    );

    CREATE TABLE IF NOT EXISTS gene_expression (
        id INTEGER PRIMARY KEY AUTOINCREMENT,
        cell_id TEXT NOT NULL,
        gene TEXT NOT NULL,
        expression REAL NOT NULL,
        FOREIGN KEY(cell_id) REFERENCES cells(cell_id)
    );

    CREATE INDEX IF NOT EXISTS idx_cells_sample ON cells(sample_id);
    CREATE INDEX IF NOT EXISTS idx_cells_celltype ON cells(cell_type);
    CREATE INDEX IF NOT EXISTS idx_cells_grade ON cells(clinical_grade);
    CREATE INDEX IF NOT EXISTS idx_cells_label ON cells(clinical_label);
    CREATE INDEX IF NOT EXISTS idx_expr_gene ON gene_expression(gene);
    CREATE INDEX IF NOT EXISTS idx_expr_cell_gene ON gene_expression(cell_id, gene);
    """
    with engine.begin() as conn:
        for statement in ddl.split(";"):
            stmt = statement.strip()
            if stmt:
                conn.execute(text(stmt))
