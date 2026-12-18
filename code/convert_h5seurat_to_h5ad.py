"""Convert the Hao 2021 PBMC CITE-seq reference (.h5seurat) to AnnData (.h5ad).

An .h5seurat is plain HDF5, so no R or SeuratDisk is needed: this reads the
groups directly and rebuilds them as AnnData. Two layout facts make it cheap.

1. **The transpose is free.** Seurat stores a matrix as CSC with
   ``dims = (features, cells)``, so its ``indptr`` has one entry per cell and
   its ``indices`` hold feature positions. Those are exactly the arrays a CSR
   matrix of shape ``(cells, features)`` needs. Reading the same three arrays
   as CSR therefore yields the cells-by-genes orientation AnnData wants,
   without transposing anything.

2. **SCT ``data`` is log1p of SCT ``counts``.** Verified on this file: the
   minimum of ``data`` is 0.6931 (= log(2), i.e. log1p of a count of 1). Both
   are kept anyway, because a model that needs counts should not have to
   invert the transform.

What goes where:

- ``X``            SCT log-normalised expression (20,729 genes)
- ``layers['counts']``  SCT corrected counts -- NOT raw UMI; the RNA assay with
  raw UMI is absent from this file and must come from GSE164378 separately
- ``obsm['protein_expression']``  ADT, CLR-normalised across proteins
  (``margin = 2``), 228 features -- the panel as stained, isotype controls and
  duplicate clones included
- ``obsm['protein_counts']``      ADT raw counts, densified
- ``obsm['X_pca' | 'X_apca' | 'X_spca' | 'X_umap' | 'X_aumap' | 'X_wnn_umap']``
  the reference's own embeddings

Values are cast to float32. Nothing is filtered: doublets, isotype controls and
all 161,764 cells are carried over as they are, so the file stays a faithful
copy of the reference and filtering remains a downstream decision.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

#: Seurat reduction name -> AnnData obsm key.
REDUCTIONS = {
    "pca": "X_pca",
    "apca": "X_apca",
    "spca": "X_spca",
    "umap": "X_umap",
    "aumap": "X_aumap",
    "wnn.umap": "X_wnn_umap",
}


def strings(dataset: h5py.Dataset) -> list[str]:
    """Read a fixed- or variable-length string dataset as Python strings."""
    return [v.decode() if isinstance(v, bytes) else str(v) for v in dataset[:]]


def read_as_csr(group: h5py.Group, dtype=np.float32) -> csr_matrix:
    """Read Seurat's CSC (features x cells) as CSR (cells x features).

    See the module docstring: the stored arrays already describe the transpose,
    so this is a reinterpretation rather than a conversion.
    """
    n_features, n_cells = (int(x) for x in group.attrs["dims"])
    return csr_matrix(
        (
            group["data"][:].astype(dtype, copy=False),
            group["indices"][:],
            group["indptr"][:],
        ),
        shape=(n_cells, n_features),
    )


def read_meta(group: h5py.Group, index: list[str]) -> pd.DataFrame:
    """Rebuild meta.data, decoding strings and expanding Seurat factors."""
    columns: dict[str, object] = {}
    for name in group:
        if name == "_index":
            continue
        node = group[name]
        if isinstance(node, h5py.Dataset):
            values = node[:]
            if values.dtype == object or values.dtype.kind in "SU":
                columns[name] = pd.Categorical(strings(node))
            else:
                columns[name] = values
        else:
            # A Seurat factor: 1-based codes into a level table.
            levels = strings(node["levels"])
            codes = node["values"][:].astype(np.int64) - 1
            columns[name] = pd.Categorical.from_codes(codes, categories=levels)
    return pd.DataFrame(columns, index=pd.Index(index, name="cell"))


def convert(source: Path, destination: Path) -> ad.AnnData:
    with h5py.File(source, "r") as handle:
        cells = strings(handle["cell.names"])
        genes = strings(handle["assays/SCT/features"])
        proteins = strings(handle["assays/ADT/features"])
        print(f"cells={len(cells):,}  genes={len(genes):,}  proteins={len(proteins)}")

        print("SCT data -> X ...")
        expression = read_as_csr(handle["assays/SCT/data"])
        print("SCT counts -> layers['counts'] ...")
        counts = read_as_csr(handle["assays/SCT/counts"])

        print("ADT ...")
        protein_clr = handle["assays/ADT/data"][:].astype(np.float32)
        protein_counts = np.asarray(
            read_as_csr(handle["assays/ADT/counts"]).todense(), dtype=np.float32
        )

        observations = read_meta(handle["meta.data"], cells)

        variables = pd.DataFrame(index=pd.Index(genes, name="gene"))
        variables["highly_variable"] = variables.index.isin(
            strings(handle["assays/SCT/variable.features"])
        )

        embeddings = {}
        for name, key in REDUCTIONS.items():
            node = handle[f"reductions/{name}/cell.embeddings"]
            # Stored (dims x cells); AnnData wants (cells x dims).
            embeddings[key] = node[:].T.astype(np.float32)

        unstructured = {
            "source_file": source.name,
            "source_accession": "GSE164378",
            "source_reference": "Hao et al., Cell 2021 (Seurat v4 / Azimuth PBMC)",
            "seurat_version": str(handle.attrs["version"][0]),
            "protein_names": np.array(proteins, dtype=object),
            "protein_highly_variable": np.array(
                strings(handle["assays/ADT/variable.features"]), dtype=object
            ),
            "rna_normalization": "SCTransform; X = log1p(layers['counts'])",
            "rna_counts_note": (
                "SCT corrected counts, not raw UMI. The raw RNA assay is absent "
                "from the h5seurat; get GSM5008737_RNA_3P from GSE164378 for it."
            ),
            "protein_normalization": "CLR across proteins (Seurat NormalizeData margin=2)",
        }

    adata = ad.AnnData(
        X=expression,
        obs=observations,
        var=variables,
        layers={"counts": counts},
        obsm={
            "protein_expression": pd.DataFrame(
                protein_clr, index=observations.index, columns=proteins
            ),
            "protein_counts": pd.DataFrame(
                protein_counts, index=observations.index, columns=proteins
            ),
            **embeddings,
        },
        uns=unstructured,
    )

    print(f"writing {destination} ...")
    adata.write_h5ad(destination, compression="gzip")
    return adata


def main() -> int:
    here = Path(__file__).resolve().parent.parent / "data"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=here / "pbmc_multimodal.h5seurat")
    parser.add_argument("--destination", type=Path, default=here / "pbmc_multimodal.h5ad")
    args = parser.parse_args()

    adata = convert(args.source, args.destination)
    print()
    print(adata)
    size = args.destination.stat().st_size / 1024**3
    print(f"\n{args.destination}  {size:.2f} GiB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
