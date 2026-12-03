#!/usr/bin/env python3
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Sequence
import re
import warnings

import numpy as np
import pandas as pd

PANELS = ("BAL40", "BAL100", "BAL160", "EAS20", "EAS80")
DEFAULT_QV_CAP = 45.0


class ControlledPanelError(ValueError):
    pass


@dataclass(frozen=True)
class EvalRun:
    panel: str
    replicate: int
    path: Path


def discover_eval_runs(eval_dir: str | Path) -> list[EvalRun]:
    eval_dir = Path(eval_dir)
    pattern = re.compile(r"^(BAL40|BAL100|BAL160|EAS20|EAS80)\.rep(\d+)\.eval\.csv$")
    runs: list[EvalRun] = []
    for path in sorted(eval_dir.glob("*.eval.csv")):
        match = pattern.match(path.name)
        if match:
            runs.append(EvalRun(match.group(1), int(match.group(2)), path))
    if not runs:
        raise ControlledPanelError(f"No controlled-panel eval files found in {eval_dir}")
    seen = {(run.panel, run.replicate) for run in runs}
    replicates = sorted({run.replicate for run in runs})
    missing = [(panel, rep) for rep in replicates for panel in PANELS if (panel, rep) not in seen]
    if missing:
        raise ControlledPanelError(f"Incomplete five-panel replicate(s): {missing}")
    return runs


def _read_ragged_tsv(path: str | Path) -> pd.DataFrame:
    """Read a Locityper eval table while preserving short genotype='*' rows."""
    path = Path(path)
    with path.open("rt", encoding="utf-8") as handle:
        content = [line.rstrip("\n") for line in handle if not line.startswith("#")]
    if not content:
        raise ControlledPanelError(f"No table content in {path}")
    header = content[0].split("\t")
    rows: list[list[str]] = []
    for line in content[1:]:
        fields = line.split("\t")
        if len(fields) < len(header):
            fields.extend([""] * (len(header) - len(fields)))
        elif len(fields) > len(header):
            raise ControlledPanelError(
                f"{path}: encountered {len(fields)} fields but header has {len(header)}"
            )
        rows.append(fields)
    return pd.DataFrame(rows, columns=header)


def read_eval_run(
    run: EvalRun,
    ancestry_map: dict[str, str],
    qv_cap: float,
) -> tuple[pd.DataFrame, dict[str, object]]:
    raw = _read_ragged_tsv(run.path)
    required = {"sample", "locus", "genotype", "query_type", "qv", "div"}
    missing = required - set(raw.columns)
    if missing:
        raise ControlledPanelError(f"{run.path}: missing columns {sorted(missing)}")

    qc: dict[str, object] = {
        "panel": run.panel,
        "replicate": run.replicate,
        "raw_rows": len(raw),
        "raw_samples": raw["sample"].nunique(),
        "raw_loci": raw["locus"].nunique(),
        "genotype_star_rows": int((raw["genotype"] == "*").sum()),
        "genotype_star_sample_loci": int(
            raw.loc[raw["genotype"] == "*", ["sample", "locus"]]
            .drop_duplicates()
            .shape[0]
        ),
    }

    # Historical working-script semantics: exclude genotype='*' and genotype-level
    # rows first. Missing qv among retained haplotype rows is the historical
    # analysis "No call".
    df = raw.loc[(raw["genotype"] != "*") & (raw["query_type"] != "gt")].copy()
    if df.empty:
        raise ControlledPanelError(f"{run.path}: no haplotype rows remain after filtering")

    unknown = sorted(set(df["sample"]) - set(ancestry_map))
    if unknown:
        raise ControlledPanelError(f"{run.path}: held-out ancestry missing for {unknown[:10]}")
    df["ancestry"] = df["sample"].map(ancestry_map)
    df["qv"] = pd.to_numeric(df["qv"], errors="coerce")
    df["div"] = pd.to_numeric(df["div"], errors="coerce")
    df["is_no_call"] = df["qv"].isna()

    capped = df["qv"].to_numpy(dtype=float, copy=True)
    capped[np.isposinf(capped)] = qv_cap
    capped = np.minimum(capped, qv_cap)
    capped[np.isnan(capped)] = 0.0
    df["qv_capped"] = capped
    df["panel"] = run.panel
    df["replicate"] = run.replicate
    df["hap_index"] = df.groupby(["sample", "locus"], sort=False).cumcount()

    counts = df.groupby(["sample", "locus"], sort=False).size()
    bad = counts[counts != 2]
    if not bad.empty:
        raise ControlledPanelError(
            f"{run.path}: retained sample-locus pairs must have exactly two hap rows; "
            f"examples={bad.head(10).to_dict()}"
        )

    qc.update(
        {
            "retained_haplotype_rows": len(df),
            "retained_sample_loci": int(
                df[["sample", "locus"]].drop_duplicates().shape[0]
            ),
            "historical_no_call_haplotypes": int(df["is_no_call"].sum()),
            "historical_no_call_fraction": float(df["is_no_call"].mean()),
        }
    )
    keep = [
        "panel", "replicate", "sample", "ancestry", "locus", "hap_index",
        "qv", "qv_capped", "div", "is_no_call",
    ]
    return df[keep].reset_index(drop=True), qc


def read_heldout_metadata(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str)
    if "sample" not in df.columns:
        raise ControlledPanelError("held-out metadata requires a 'sample' column")
    ancestry_col = next(
        (c for c in ("ancestry", "pop", "population", "superpopulation") if c in df.columns),
        None,
    )
    if ancestry_col is None:
        raise ControlledPanelError(
            "held-out metadata requires ancestry/pop/population/superpopulation"
        )
    out = df[["sample", ancestry_col]].rename(columns={ancestry_col: "ancestry"}).copy()
    out["ancestry"] = np.where(
        out["ancestry"].str.upper() == "EAS", "EAS", "Non-EAS"
    )
    if out["sample"].duplicated().any():
        raise ControlledPanelError("duplicated held-out sample IDs")
    return out


def make_pair_effect(
    long_df: pd.DataFrame,
    panel_from: str,
    panel_to: str,
    *,
    reverse_non_eas: bool = False,
) -> tuple[pd.DataFrame, dict[str, object]]:
    key = ["replicate", "sample", "ancestry", "locus", "hap_index"]
    left = long_df.loc[
        long_df["panel"] == panel_from, key + ["qv_capped", "div"]
    ].copy()
    right = long_df.loc[
        long_df["panel"] == panel_to, key + ["qv_capped", "div"]
    ].copy()
    paired = left.merge(
        right,
        on=key,
        how="inner",
        suffixes=("_from", "_to"),
        validate="one_to_one",
    )
    paired["qv_effect"] = paired["qv_capped_to"] - paired["qv_capped_from"]
    paired["div_effect"] = paired["div_from"] - paired["div_to"]
    paired.loc[~np.isfinite(paired["div_effect"]), "div_effect"] = np.nan

    if reverse_non_eas:
        mask = paired["ancestry"] == "Non-EAS"
        paired.loc[mask, "qv_effect"] *= -1.0
        paired.loc[mask, "div_effect"] *= -1.0

    # Individual is the resampling unit. Collapse its two truth haplotypes first.
    per_individual = (
        paired.groupby(
            ["replicate", "sample", "ancestry", "locus"], observed=True
        )
        .agg(
            qv_effect=("qv_effect", "median"),
            div_effect=("div_effect", "median"),
            n_paired_haplotypes=("hap_index", "size"),
        )
        .reset_index()
    )
    audit = {
        "comparison": f"{panel_from}->{panel_to}",
        "paired_haplotype_rows": len(paired),
        "paired_individual_loci": len(per_individual),
        "reverse_non_eas": reverse_non_eas,
    }
    return per_individual, audit


def _group_effect(per_individual: pd.DataFrame, metric: str) -> pd.DataFrame:
    grp = (
        per_individual.groupby(["locus", "ancestry"], observed=True)[metric]
        .median()
        .unstack("ancestry")
    )
    for col in ("EAS", "Non-EAS"):
        if col not in grp.columns:
            grp[col] = np.nan
    grp[f"combined_{metric}"] = (grp["EAS"] + grp["Non-EAS"]) / 2.0
    return grp.reset_index()


def point_effect_summary(
    size_total: pd.DataFrame,
    ancestry_total: pd.DataFrame,
) -> pd.DataFrame:
    size_qv = _group_effect(size_total, "qv_effect").rename(
        columns={
            "EAS": "size_qv_eas",
            "Non-EAS": "size_qv_non_eas",
            "combined_qv_effect": "size_qv_effect",
        }
    )
    size_div = _group_effect(size_total, "div_effect").rename(
        columns={
            "EAS": "size_div_eas",
            "Non-EAS": "size_div_non_eas",
            "combined_div_effect": "size_div_effect",
        }
    )
    anc_qv = _group_effect(ancestry_total, "qv_effect").rename(
        columns={
            "EAS": "ancestry_qv_eas",
            "Non-EAS": "ancestry_qv_non_eas",
            "combined_qv_effect": "ancestry_qv_effect",
        }
    )
    anc_div = _group_effect(ancestry_total, "div_effect").rename(
        columns={
            "EAS": "ancestry_div_eas",
            "Non-EAS": "ancestry_div_non_eas",
            "combined_div_effect": "ancestry_div_effect",
        }
    )
    out = (
        size_qv.merge(size_div, on="locus", how="outer")
        .merge(anc_qv, on="locus", how="outer")
        .merge(anc_div, on="locus", how="outer")
    )
    return out.sort_values("locus").reset_index(drop=True)


def _effect_cube(
    per_individual: pd.DataFrame,
    metric: str,
    samples: Sequence[str],
    replicates: Sequence[int],
    loci: Sequence[str],
) -> np.ndarray:
    idx = pd.MultiIndex.from_product(
        [replicates, samples, loci], names=["replicate", "sample", "locus"]
    )
    s = (
        per_individual.set_index(["replicate", "sample", "locus"])[metric]
        .reindex(idx)
    )
    return s.to_numpy(dtype=float).reshape(
        len(replicates), len(samples), len(loci)
    )


def bootstrap_effects(
    size_total: pd.DataFrame,
    ancestry_total: pd.DataFrame,
    n_bootstrap: int = 1000,
    seed: int = 42,
) -> pd.DataFrame:
    loci = sorted(set(size_total["locus"]) | set(ancestry_total["locus"]))
    reps = sorted(set(size_total["replicate"]) & set(ancestry_total["replicate"]))
    eas = sorted(
        set(size_total.loc[size_total["ancestry"] == "EAS", "sample"])
        & set(ancestry_total.loc[ancestry_total["ancestry"] == "EAS", "sample"])
    )
    non = sorted(
        set(size_total.loc[size_total["ancestry"] == "Non-EAS", "sample"])
        & set(ancestry_total.loc[ancestry_total["ancestry"] == "Non-EAS", "sample"])
    )
    if not reps or not eas or not non:
        raise ControlledPanelError("Cannot bootstrap: missing replicate or ancestry stratum")

    arrays: dict[tuple[str, str, str], np.ndarray] = {}
    for name, df in (("size", size_total), ("ancestry", ancestry_total)):
        for metric in ("qv_effect", "div_effect"):
            arrays[(name, metric, "EAS")] = _effect_cube(
                df[df["ancestry"] == "EAS"], metric, eas, reps, loci
            )
            arrays[(name, metric, "Non-EAS")] = _effect_cube(
                df[df["ancestry"] == "Non-EAS"], metric, non, reps, loci
            )

    rng = np.random.default_rng(seed)
    boot: dict[str, list[np.ndarray]] = {
        "size_qv": [],
        "ancestry_qv": [],
        "size_div": [],
        "ancestry_div": [],
    }
    for _ in range(n_bootstrap):
        r_idx = rng.integers(0, len(reps), size=len(reps))
        e_idx = rng.integers(0, len(eas), size=len(eas))
        n_idx = rng.integers(0, len(non), size=len(non))
        for effect_name in ("size", "ancestry"):
            for metric, short in (("qv_effect", "qv"), ("div_effect", "div")):
                a_e = arrays[(effect_name, metric, "EAS")][r_idx][:, e_idx, :]
                a_n = arrays[(effect_name, metric, "Non-EAS")][r_idx][:, n_idx, :]
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", category=RuntimeWarning)
                    med_e = np.nanmedian(a_e, axis=(0, 1))
                    med_n = np.nanmedian(a_n, axis=(0, 1))
                boot[f"{effect_name}_{short}"].append((med_e + med_n) / 2.0)

    out = pd.DataFrame({"locus": loci})
    for key, values in boot.items():
        arr = np.asarray(values, dtype=float)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            out[f"{key}_ci_low"] = np.nanpercentile(arr, 2.5, axis=0)
            out[f"{key}_ci_high"] = np.nanpercentile(arr, 97.5, axis=0)
            out[f"{key}_bootstrap_median"] = np.nanmedian(arr, axis=0)
        out[f"{key}_positive_fraction"] = np.nanmean(arr > 0, axis=0)
    return out


def assign_driver(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    size_supported = out["size_qv_ci_low"] > 0
    ancestry_supported = out["ancestry_qv_ci_low"] > 0
    category = np.full(len(out), "Unresolved", dtype=object)
    category[size_supported & ~ancestry_supported] = "Panel-size effect"
    category[~size_supported & ancestry_supported] = "Ancestry effect"
    category[size_supported & ancestry_supported] = "Both"
    out["driver"] = category
    out["size_supported"] = size_supported
    out["ancestry_supported"] = ancestry_supported
    return out


def panel_summary(long_df: pd.DataFrame) -> pd.DataFrame:
    def finite_raw_median(series: pd.Series) -> float:
        a = series.to_numpy(dtype=float)
        a = a[np.isfinite(a)]
        return float(np.median(a)) if len(a) else np.nan

    rows: list[dict[str, object]] = []
    for (panel, rep, ancestry), g in long_df.groupby(
        ["panel", "replicate", "ancestry"], observed=True
    ):
        rows.append(
            {
                "panel": panel,
                "replicate": rep,
                "ancestry": ancestry,
                "n_samples": g["sample"].nunique(),
                "n_loci": g["locus"].nunique(),
                "n_haplotype_rows": len(g),
                "historical_no_call_fraction": float(g["is_no_call"].mean()),
                "median_qv_capped_including_no_call": float(g["qv_capped"].median()),
                "median_qv_raw_finite": finite_raw_median(g["qv"]),
                "median_divergence": float(g["div"].median(skipna=True)),
                "qv_ge45_fraction_among_retained": float((g["qv"] >= 45).mean()),
            }
        )
    return (
        pd.DataFrame(rows)
        .sort_values(["replicate", "panel", "ancestry"])
        .reset_index(drop=True)
    )


def comparison_summary(per_individual: pd.DataFrame, name: str) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for (rep, ancestry), g in per_individual.groupby(
        ["replicate", "ancestry"], observed=True
    ):
        rows.append(
            {
                "comparison": name,
                "replicate": rep,
                "ancestry": ancestry,
                "n_samples": g["sample"].nunique(),
                "n_loci": g["locus"].nunique(),
                "median_individual_locus_qv_effect": float(g["qv_effect"].median()),
                "mean_individual_locus_qv_effect": float(g["qv_effect"].mean()),
                "positive_qv_effect_fraction": float((g["qv_effect"] > 0).mean()),
                "median_divergence_improvement": float(g["div_effect"].median(skipna=True)),
            }
        )
    return pd.DataFrame(rows)


def read_locus_list(path: str | Path | None) -> set[str] | None:
    if path is None:
        return None
    values: list[str] = []
    with Path(path).open() as handle:
        for line in handle:
            x = line.strip().split()[0] if line.strip() else ""
            if x and not x.startswith("#"):
                values.append(x)
    if not values:
        raise ControlledPanelError(f"No loci found in {path}")
    return set(values)
