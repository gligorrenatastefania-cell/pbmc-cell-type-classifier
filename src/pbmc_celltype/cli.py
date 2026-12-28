"""Command line: pbmc-celltype predict INPUT [-o OUTPUT.csv] [--sample-column COL] [--model NAME]

INPUT is a 10x Genomics .h5 file, a folder with matrix.mtx/genes.tsv/barcodes.tsv,
or an AnnData .h5ad file, holding raw counts with human gene symbols.

The default model corrects each sample separately, so it should be given whole blood
samples (not sorted cells). If an .h5ad file holds several samples, name the column
that tells them apart with --sample-column.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import anndata as ad
import scanpy as sc

from .predictor import DEFAULT_MODEL, Predictor


def read_counts(path: Path) -> ad.AnnData:
    if path.is_dir():
        adata = sc.read_10x_mtx(path, var_names="gene_symbols")
    elif path.suffix == ".h5":
        adata = sc.read_10x_h5(path)
    elif path.suffix == ".h5ad":
        adata = ad.read_h5ad(path)
    else:
        raise SystemExit(f"Unsupported input {path}: use a 10x .h5 file, a 10x folder or a .h5ad file")
    adata.var_names_make_unique()
    return adata


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="pbmc-celltype",
                                     description="Name the immune cell type of every cell in a PBMC sample.")
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("predict", help="predict a cell type for every cell")
    p.add_argument("input", type=Path)
    p.add_argument("-o", "--output", type=Path, default=Path("cell_types.csv"))
    p.add_argument("--sample-column", default=None,
                   help="column of an .h5ad file's cell table that names each cell's sample")
    p.add_argument("--model", default=DEFAULT_MODEL, choices=["part4", "part2"],
                   help="part4 (default) corrects each sample separately; part2 does not")
    args = parser.parse_args(argv)

    adata = read_counts(args.input)
    samples = None
    if args.sample_column:
        if args.sample_column not in adata.obs:
            raise SystemExit(f"column {args.sample_column!r} not found in the cell table")
        samples = adata.obs[args.sample_column].astype(str).values
    model = Predictor.load(args.model)
    result = model.predict(adata, samples=samples)
    found = int(result["genes_in_model_found"].iloc[0])
    result.drop(columns="genes_in_model_found").to_csv(args.output)
    print(f"{adata.n_obs} cells, {found}/{len(model.genes)} model genes found -> {args.output}")
    print(result["call"].value_counts().to_string())
    if found < 0.5 * len(model.genes):
        print("warning: fewer than half of the model's genes were found; check gene symbols and raw counts",
              file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
