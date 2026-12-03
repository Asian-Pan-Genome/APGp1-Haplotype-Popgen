#!/usr/bin/env python3
"""Test enrichment of significant cis-eVariants among candidate SVs in 1KCP.

The nominal SV-gene summary defines which SVs have an expression association
(P < 0.05 for at least one gene). The tensorQTL eVariant table identifies
significant pairs using both eGene q < 0.05 and the gene-specific nominal
P-value threshold. Enrichment compares candidate and non-candidate SVs within
the nominally associated set, using unique 1KCP variant IDs as the unit.

Edit the three input paths below and run: python 04.sv_enrichment.py
"""

import pandas as pd
import numpy as np
from scipy.stats import fisher_exact, hypergeom

# Input files and sampling settings. Paths are relative to the working directory.
summary_file = "1kcp.eqtl.autosome.summary.true.SV.tsv"
evariant_file = "1kcp.assembly_v6.eqtl.SV.txt"
candidate_file = "256.candidate.id.txt"

nominal_p_cutoff = 0.05
n_perm = 10000
seed = 12345

# First 14 columns of the headerless 1KCP nominal summary, in release order.
# The released SNP column is read as variant_id.
summary_colnames = [
    "variant_id", "SNP_Chr", "BP", "A1", "A2", "Freq",
    "Probe", "Probe_Chr", "Probe_bp", "Gene", "Orientation",
    "b", "se", "p"
]

# 1. Read matched candidate IDs in the 1KCP variant namespace.
# The input is headerless; duplicate IDs count once.
candidate_df = pd.read_csv(
    candidate_file,
    sep="\t",
    header=None,
    usecols=[0],
    dtype=str
)

candidate_ids = set(candidate_df.iloc[:, 0].str.strip())

print("======================================")
print("Candidate IDs")
print("======================================")
print("Candidate 1KCP variant IDs in file:", len(candidate_ids))

# 2. Read all tested autosomal SV-gene pairs, including non-candidate SVs.
summary = pd.read_csv(
    summary_file,
    sep="\t",
    header=None,
    usecols=list(range(14)),
    names=summary_colnames,
    dtype=str,
    low_memory=False
)

summary["variant_id"] = summary["variant_id"].astype(str).str.strip()
summary["b"] = pd.to_numeric(summary["b"])
summary["p"] = pd.to_numeric(summary["p"])

all_tested_svs = set(summary["variant_id"].unique())

print()
print("======================================")
print("FULL 1KCP SV-gene nominal summary")
print("======================================")
print("SV-gene association records:", len(summary))
print("Unique tested SV IDs:", len(all_tested_svs))

# 3. A nominally associated SV has at least one pair with P < 0.05.
# No effect-size threshold is applied.
mask_nominal = summary["p"] < nominal_p_cutoff

pairs_nominal = summary.loc[mask_nominal].copy()
svs_nominal = set(pairs_nominal["variant_id"].unique())

candidate_tested = candidate_ids & all_tested_svs
candidate_nominal = candidate_ids & svs_nominal

print()
print("======================================")
print("Candidate nominal associations")
print("======================================")
print("Candidate IDs in input file:", len(candidate_ids))
print("Candidate IDs represented/tested in full summary:", len(candidate_tested))
print(
    "Candidate unique SV IDs with >=1 nominal P<0.05 pair:",
    len(candidate_nominal)
)
print(
    "Candidate nominal P<0.05 SV-gene pair records (NOT unique SVs):",
    len(pairs_nominal.loc[pairs_nominal["variant_id"].isin(candidate_ids)])
)
print(
    "Nominal-association proportion among tested candidate IDs:",
    len(candidate_nominal) / len(candidate_tested)
)

# 4. Identify significant pairs using the eGene FDR and its pair-level threshold.
# qval is the eGene q value; pval_nominal_threshold is gene-specific.
ev = pd.read_csv(
    evariant_file,
    sep="\t",
    dtype=str,
    low_memory=False
)

ev["variant_id"] = ev["variant_id"].astype(str).str.strip()
for col in ["pval_nominal", "pval_nominal_threshold", "qval"]:
    ev[col] = pd.to_numeric(ev[col])

corrected_pair_mask = (
    (ev["qval"] < 0.05)
    & (ev["pval_nominal"] < ev["pval_nominal_threshold"])
)
corrected_pairs = ev.loc[corrected_pair_mask].copy()
corrected_evariant_ids = set(corrected_pairs["variant_id"].unique())

print()
print("======================================")
print("Corrected significant eVariants")
print("======================================")
print("Rows in eVariant file:", len(ev))
print("Rows passing qval<0.05 AND pval_nominal<threshold:", len(corrected_pairs))
print("Unique corrected significant eVariant IDs:", len(corrected_evariant_ids))
print("Unique significant eGenes represented:", corrected_pairs["phenotype_id"].nunique())

# 5. Count significant eVariants within the nominally associated candidate set.
# Keep all qualifying SV-gene pairs for downstream summaries and plots.
candidate_corrected_within_nominal = candidate_nominal & corrected_evariant_ids

candidate_nominal_pairs = pairs_nominal.loc[
    pairs_nominal["variant_id"].isin(candidate_ids)
].copy()

candidate_corrected_pairs = corrected_pairs.loc[
    corrected_pairs["variant_id"].isin(candidate_nominal)
].copy()

print()
print("======================================")
print("Candidate corrected status within nominal set")
print("======================================")
print("Candidate nominally associated unique SV IDs:", len(candidate_nominal))
print(
    "Candidate nominally associated SV IDs that are corrected eVariants:",
    len(candidate_corrected_within_nominal)
)
print(
    "Candidate corrected-eVariant proportion within nominal set:",
    len(candidate_corrected_within_nominal) / len(candidate_nominal)
)
print(
    "Candidate corrected SV-gene pair records within nominal-SV set:",
    len(candidate_corrected_pairs)
)

# 6. Use non-candidate SVs meeting the same nominal-association criterion
# as the background. Each flag records whether an SV is a significant eVariant.
background_nominal_svs = sorted(svs_nominal - candidate_ids)
background_flag = np.array(
    [1 if sv in corrected_evariant_ids else 0 for sv in background_nominal_svs],
    dtype=int
)

observed_n = len(candidate_nominal)
observed_hits = len(candidate_corrected_within_nominal)
observed_non_hits = observed_n - observed_hits

N = len(background_nominal_svs)
K = int(background_flag.sum())
background_non_hits = N - K

observed_prop = observed_hits / observed_n
background_prop = K / N

print()
print("======================================")
print("Conditional observed versus background")
print("======================================")
print(
    "Significant eVariant proportion among nominally associated SVs"
)
print()
print("Candidate nominally associated SVs (observed N):", observed_n)
print("Candidate corrected eVariants within nominal set:", observed_hits)
print("Candidate non-corrected within nominal set:", observed_non_hits)
print("Candidate corrected proportion within nominal set:", observed_prop)
print()
print("Background nominally associated non-candidate SVs (N):", N)
print("Background corrected eVariants within nominal set:", K)
print("Background non-corrected within nominal set:", background_non_hits)
print("Background corrected proportion within nominal set:", background_prop)
print(
    "Risk/proportion ratio (candidate/background):",
    observed_prop / background_prop if background_prop > 0 else np.inf
)

# 7. Test whether significant eVariants are more frequent in candidates
# than in the nominally associated background (one-sided Fisher exact test).
contingency = np.array([
    [observed_hits, observed_non_hits],
    [K, background_non_hits]
])

odds_ratio, fisher_p = fisher_exact(contingency, alternative="greater")

print()
print("======================================")
print("One-sided Fisher exact test")
print("======================================")
print("Contingency table:")
print(contingency)
print("Odds ratio:", odds_ratio)
print("One-sided Fisher P-value:", fisher_p)

# 8. Compare the candidate hit count with size-matched background samples.
# Sample without replacement within each of 10,000 random sets. The
# hypergeometric tail gives the corresponding exact background probability;
# the empirical P value includes the standard +1 correction.
hypergeom_p = hypergeom.sf(observed_hits - 1, N, K, observed_n)

rng = np.random.default_rng(seed)
perm_hits = np.empty(n_perm, dtype=int)
for i in range(n_perm):
    sampled = rng.choice(background_flag, size=observed_n, replace=False)
    perm_hits[i] = sampled.sum()

perm_props = perm_hits / observed_n
k_extreme = int(np.sum(perm_hits >= observed_hits))
empirical_p = (k_extreme + 1) / (n_perm + 1)

print()
print("======================================")
print("Hypergeometric/randomization")
print("======================================")
print("One-sided hypergeometric P-value:", hypergeom_p)
print("Number of random sets:", n_perm)
print("Random-set size:", observed_n)
print("Random mean corrected eVariant hits:", perm_hits.mean())
print("Random mean corrected proportion:", perm_props.mean())
print("Observed corrected proportion:", observed_prop)
print("Random sets >= observed:", k_extreme)
print("Empirical P-value:", empirical_p)

# 9. Write variant-level status, all qualifying candidate pairs, random-set
# results, and the enrichment summary. Keep the existing output filenames.
candidate_status = pd.DataFrame({"variant_id": sorted(candidate_ids)})
candidate_status["represented_in_full_summary"] = candidate_status["variant_id"].isin(all_tested_svs).astype(int)
candidate_status["nominal_p_lt_0.05"] = candidate_status["variant_id"].isin(svs_nominal).astype(int)
candidate_status["corrected_significant_evariant"] = candidate_status["variant_id"].isin(corrected_evariant_ids).astype(int)
candidate_status["corrected_within_nominal_set"] = (
    candidate_status["variant_id"].isin(candidate_corrected_within_nominal).astype(int)
)
candidate_status.to_csv(
    "1kcp_candidate_evariant_status.V5_p005_only.tsv",
    sep="\t", index=False
)

background_status = pd.DataFrame({
    "variant_id": background_nominal_svs,
    "corrected_significant_evariant": background_flag
})
background_status.to_csv(
    "1kcp_background_nominal_evariant_status.V5_p005_only.tsv",
    sep="\t", index=False
)

candidate_nominal_pairs.to_csv(
    "1kcp_candidate_nominal_pairs.V5_p005_only.tsv",
    sep="\t", index=False
)

candidate_corrected_pairs.to_csv(
    "1kcp_candidate_corrected_pairs.V5_p005_only.tsv",
    sep="\t", index=False
)

pd.DataFrame({
    "replicate": np.arange(1, n_perm + 1),
    "random_corrected_evariant_hits": perm_hits,
    "random_corrected_evariant_prop": perm_props
}).to_csv(
    "1kcp_evariant_randomization.V5_p005_only.tsv",
    sep="\t", index=False
)

pd.DataFrame({
    "candidate_1kcp_IDs_input": [len(candidate_ids)],
    "candidate_1kcp_IDs_tested": [len(candidate_tested)],
    "candidate_nominal_P_lt_0.05_unique_SVs": [observed_n],
    "candidate_corrected_evariant_within_nominal_unique_SVs": [observed_hits],
    "candidate_corrected_prop_within_nominal": [observed_prop],
    "background_nominal_unique_SVs": [N],
    "background_corrected_evariant_within_nominal_unique_SVs": [K],
    "background_corrected_prop_within_nominal": [background_prop],
    "candidate_background_prop_ratio": [observed_prop / background_prop if background_prop > 0 else np.inf],
    "fisher_odds_ratio": [odds_ratio],
    "fisher_one_sided_P": [fisher_p],
    "hypergeom_background_P": [hypergeom_p],
    "n_random_sets": [n_perm],
    "random_mean_hits": [perm_hits.mean()],
    "random_mean_prop": [perm_props.mean()],
    "random_sets_ge_observed": [k_extreme],
    "empirical_P": [empirical_p]
}).to_csv(
    "1kcp_evariant_enrichment.summary.V5_p005_only.tsv",
    sep="\t", index=False
)

print()
print("======================================")
print("Finished")
print("======================================")
print("Summary: 1kcp_evariant_enrichment.summary.V5_p005_only.tsv")
print("Candidate status: 1kcp_candidate_evariant_status.V5_p005_only.tsv")
print("Candidate nominal pairs: 1kcp_candidate_nominal_pairs.V5_p005_only.tsv")
print("Candidate corrected pairs: 1kcp_candidate_corrected_pairs.V5_p005_only.tsv")
print("Background status: 1kcp_background_nominal_evariant_status.V5_p005_only.tsv")
print("Randomization: 1kcp_evariant_randomization.V5_p005_only.tsv")
