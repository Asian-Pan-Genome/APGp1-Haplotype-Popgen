#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd

from locityper_core import CATEGORY_ORDER

SUBCLASS_ORDER = ("Panel-size effect", "Ancestry effect", "Both", "Unresolved")


def infer_status(path: str | None) -> str:
    if not path:
        return "provisional"
    meta = json.loads(Path(path).read_text())
    return "final" if bool(meta.get("complete_expected_replicates")) else "provisional"


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Combine revised Locityper classes with controlled-panel driver attribution."
    )
    ap.add_argument("--classification", required=True,
                    help="full260_default_classification.tsv from step 02")
    ap.add_argument("--driver-attribution", required=True,
                    help="Output from 05_reviewer6_controlled_panels.py")
    ap.add_argument("--analysis-metadata",
                    help="analysis_metadata.json from 05; used to label final vs provisional status")
    ap.add_argument("--availability-effects",
                    help="Optional availability_locus_effects.tsv from 06_reviewer6_availability_mechanism.py")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    status = infer_status(args.analysis_metadata)
    base = pd.read_csv(args.classification, sep="\t", usecols=["locus", "category"])
    if base["locus"].isna().any() or base["locus"].duplicated().any():
        raise ValueError("Classification must have one row per locus")
    if not base["category"].isin(CATEGORY_ORDER).all():
        raise ValueError("Classification contains an unexpected locus category")
    universe = set(base["locus"])

    driver = pd.read_csv(args.driver_attribution, sep="\t")
    required = {"locus", "driver", "size_supported", "ancestry_supported",
                "size_qv_effect", "size_qv_ci_low", "size_qv_ci_high",
                "ancestry_qv_effect", "ancestry_qv_ci_low", "ancestry_qv_ci_high"}
    missing = required - set(driver.columns)
    if missing:
        raise ValueError(f"driver attribution missing columns: {sorted(missing)}")
    if set(driver["locus"]) != universe:
        raise ValueError("Driver-attribution locus universe does not match locus order")

    base.insert(0, "locus_order", range(1, len(base) + 1))
    out = base.merge(driver, on="locus", how="left", validate="one_to_one")
    responsive = out["category"].eq("Panel-responsive")
    out["panel_responsive_subclass"] = np.where(
        responsive, out["driver"], ""
    )
    bad = set(out.loc[responsive, "panel_responsive_subclass"]) - set(SUBCLASS_ORDER)
    if bad:
        raise ValueError(f"Unexpected Panel-responsive subclass(es): {sorted(bad)}")

    out["detailed_class"] = np.where(
        responsive,
        out["panel_responsive_subclass"],
        out["category"],
    )
    out["analysis_status"] = status

    if args.availability_effects:
        av = pd.read_csv(args.availability_effects, sep="\t")
        out = out.merge(av, on="locus", how="left", validate="one_to_one")

    output = Path(args.outdir)
    output.mkdir(parents=True, exist_ok=True)
    out.to_csv(output / "locus_hierarchy.tsv", sep="\t", index=False)

    responsive_out = out[out["category"].eq("Panel-responsive")]
    counts = (responsive_out["panel_responsive_subclass"].value_counts()
              .reindex(SUBCLASS_ORDER, fill_value=0)
              .rename_axis("panel_responsive_subclass")
              .reset_index(name="n_loci"))
    counts["fraction_of_panel_responsive"] = counts["n_loci"] / len(responsive_out)
    counts["analysis_status"] = status
    counts.to_csv(output / "panel_responsive_driver_counts.tsv", sep="\t", index=False)

    categories = (out["category"].value_counts()
                  .reindex(CATEGORY_ORDER, fill_value=0)
                  .rename_axis("category").reset_index(name="n_loci"))
    categories.to_csv(output / "locus_category_counts.tsv", sep="\t", index=False)

    for subclass, filename in (
        ("Panel-size effect", "panel_size_effect_loci.txt"),
        ("Ancestry effect", "ancestry_effect_loci.txt"),
        ("Both", "both_loci.txt"),
        ("Unresolved", "unresolved_loci.txt"),
    ):
        loci = responsive_out.loc[responsive_out["panel_responsive_subclass"].eq(subclass), "locus"]
        (output / filename).write_text("\n".join(loci) + ("\n" if len(loci) else ""))


if __name__ == "__main__":
    main()
