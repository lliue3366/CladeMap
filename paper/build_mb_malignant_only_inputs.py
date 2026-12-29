#!/usr/bin/env python3
"""Build canonical malignant-only MB projection and within-clade inputs.

This script does not alter the projection coordinates, transferred lineage labels,
or the established CladeMap boundaries. It first restricts the current MB projection
object to ``coarse_cell_type == 'malignant'`` and then intersects that set with the
finalized within-clade cell export.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import anndata as ad
import pandas as pd


SOURCE_H5AD = Path("/home4/lx/tumor_projection/mb_adata.h5ad")
SOURCE_WITHIN_CLADE = Path(
    "/home4/lx/pbt_development_origin/MB_origin/part1_mb_projection_landscape/"
    "a_mb_projection_clademap_bold/data/mb_projection_plotted_cells.csv"
)
DEFAULT_OUTPUT = Path(
    "/home4/lx/pbt_development_origin/MB_origin/malignant_only_reanalysis/inputs"
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fingerprint(path: Path) -> dict[str, object]:
    stat = path.stat()
    record: dict[str, object] = {
        "path": str(path),
        "size_bytes": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }
    if stat.st_size < 100_000_000:
        record["sha256"] = sha256(path)
    return record


def main() -> None:
    out = DEFAULT_OUTPUT
    out.mkdir(parents=True, exist_ok=True)

    source = ad.read_h5ad(SOURCE_H5AD)
    source.obs_names = source.obs_names.astype(str)
    if not source.obs_names.is_unique:
        raise ValueError("MB projection cell IDs are not unique")
    if "coarse_cell_type" not in source.obs:
        raise KeyError("MB projection lacks obs['coarse_cell_type']")

    malignant_mask = source.obs["coarse_cell_type"].astype(str).eq("malignant")
    malignant_ids = pd.Index(source.obs_names[malignant_mask], name="cell_id")
    if len(source) != 34_767 or len(malignant_ids) != 34_232:
        raise ValueError(
            f"Unexpected source counts: all={len(source):,}, malignant={len(malignant_ids):,}"
        )

    current = pd.read_csv(SOURCE_WITHIN_CLADE)
    required = {
        "query_row", "cell_id", "UMAP_1", "UMAP_2", "Clade_Label", "celltype", "subgroup"
    }
    missing = required.difference(current.columns)
    if missing:
        raise KeyError(f"Within-clade export lacks columns: {sorted(missing)}")
    current["cell_id"] = current["cell_id"].astype(str)
    if len(current) != 25_629 or current["cell_id"].duplicated().any():
        raise ValueError("Expected 25,629 unique current within-clade MB cells")
    if not current["cell_id"].isin(source.obs_names).all():
        raise ValueError("Some within-clade IDs are absent from mb_adata.h5ad")

    current_meta = source.obs.loc[current["cell_id"]]
    current["coarse_cell_type"] = current_meta["coarse_cell_type"].astype(str).to_numpy()
    malignant_within = current.loc[current["cell_id"].isin(malignant_ids)].copy()
    if len(malignant_within) != 25_181:
        raise ValueError(f"Expected 25,181 malignant within-clade cells, got {len(malignant_within):,}")
    if not malignant_within["coarse_cell_type"].eq("malignant").all():
        raise AssertionError("Non-malignant cell survived the final filter")

    excluded_all = source.obs.loc[~malignant_mask].copy()
    excluded_all.index.name = "cell_id"
    excluded_within = current.loc[~current["cell_id"].isin(malignant_ids)].copy()

    malignant = source[malignant_ids].copy()
    malignant.uns["malignant_only_selection"] = {
        "source": str(SOURCE_H5AD),
        "field": "coarse_cell_type",
        "retained_value": "malignant",
        "source_cells": int(len(source)),
        "retained_cells": int(len(malignant)),
    }
    malignant.write_h5ad(out / "mb_malignant_only_projected.h5ad", compression="gzip")

    within_ids = pd.Index(malignant_within["cell_id"], name="cell_id")
    malignant_within_obj = malignant[within_ids].copy()
    malignant_within_obj.obs["query_row"] = malignant_within.set_index("cell_id").loc[within_ids, "query_row"].to_numpy()
    malignant_within_obj.obs["Clade_Label"] = malignant_within.set_index("cell_id").loc[within_ids, "Clade_Label"].to_numpy()
    malignant_within_obj.uns["within_clade_selection"] = {
        "source": str(SOURCE_WITHIN_CLADE),
        "current_within_clade_cells": int(len(current)),
        "malignant_within_clade_cells": int(len(malignant_within_obj)),
    }
    malignant_within_obj.write_h5ad(out / "mb_malignant_within_clade.h5ad", compression="gzip")

    malignant.obs.reset_index(names="cell_id").to_csv(
        out / "mb_malignant_only_projected_metadata.tsv.gz", sep="\t", index=False
    )
    malignant_within.to_csv(out / "mb_malignant_within_clade_cells.csv", index=False)
    excluded_all.reset_index().to_csv(out / "mb_excluded_nonmalignant_projected_cells.tsv", sep="\t", index=False)
    excluded_within.to_csv(out / "mb_excluded_nonmalignant_within_clade_cells.tsv", sep="\t", index=False)

    summaries = []
    for scope, frame, type_col in [
        ("current_projected", source.obs.reset_index(), "coarse_cell_type"),
        ("current_within_clade", current, "coarse_cell_type"),
        ("malignant_only_projected", malignant.obs.reset_index(), "coarse_cell_type"),
        ("malignant_only_within_clade", malignant_within, "coarse_cell_type"),
    ]:
        counts = frame[type_col].astype(str).value_counts(dropna=False)
        for label, count in counts.items():
            summaries.append({"scope": scope, "coarse_cell_type": label, "cell_count": int(count)})
    pd.DataFrame(summaries).to_csv(out / "mb_malignant_filter_summary.tsv", sep="\t", index=False)

    for columns, filename in [
        (["subgroup", "coarse_cell_type"], "excluded_within_clade_by_subgroup.tsv"),
        (["celltype", "coarse_cell_type"], "excluded_within_clade_by_projected_lineage.tsv"),
    ]:
        excluded_within.groupby(columns, observed=True).size().rename("cell_count").reset_index().to_csv(
            out / filename, sep="\t", index=False
        )

    malignant_within.groupby(["subgroup", "celltype"], observed=True).size().rename("cell_count").reset_index().to_csv(
        out / "malignant_within_clade_counts_by_subgroup_lineage.tsv", sep="\t", index=False
    )

    audit = {
        "status": "complete",
        "selection_order": [
            "current MB projected object",
            "coarse_cell_type == malignant",
            "membership in finalized within-clade export",
        ],
        "counts": {
            "current_projected": int(len(source)),
            "malignant_projected": int(len(malignant)),
            "excluded_nonmalignant_projected": int(len(excluded_all)),
            "current_within_clade": int(len(current)),
            "malignant_within_clade": int(len(malignant_within)),
            "excluded_nonmalignant_within_clade": int(len(excluded_within)),
        },
        "inputs": [fingerprint(SOURCE_H5AD), fingerprint(SOURCE_WITHIN_CLADE)],
        "clade_policy": "Reuse established CladeMap boundaries and cell coordinates; no boundary recomputation.",
    }
    (out / "analysis_manifest.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit["counts"], indent=2))


if __name__ == "__main__":
    main()
