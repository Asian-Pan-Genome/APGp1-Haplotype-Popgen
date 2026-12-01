#!/usr/bin/env python3
from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping, Sequence
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import accuracy_score, cohen_kappa_score, confusion_matrix, precision_recall_fscore_support
CATEGORY_ORDER = ('Locityper-refractory', 'Panel-saturated', 'Panel-responsive')
CATEGORY_TO_CODE = {label: idx for idx, label in enumerate(CATEGORY_ORDER)}
CODE_TO_CATEGORY = {idx: label for label, idx in CATEGORY_TO_CODE.items()}
DEFAULT_QV_CAP = 45.0
DEFAULT_NO_CALL_THRESHOLD = 0.10
DEFAULT_DELTA_QV_THRESHOLD = 1.0
NO_CALL_THRESHOLDS = (0.025, 0.05, 0.1)
DELTA_QV_THRESHOLDS = (0.5, 1.0, 2.0)
QV_CAPS = (DEFAULT_QV_CAP,)
DIRECT_CALL_PREFIXES = ('C', 'K')

class InputError(ValueError):
    pass

@dataclass(frozen=True)
class CohortDefinition:
    name: str
    samples: tuple[str, ...]
    eas_samples: tuple[str, ...]
    non_eas_samples: tuple[str, ...]

@dataclass
class BootstrapResult:
    locus_summary: pd.DataFrame
    default_category_frequencies: pd.DataFrame
    joint_category_frequencies: pd.DataFrame

def require_columns(df: pd.DataFrame, columns: Sequence[str], source: str) -> None:
    missing = [column for column in columns if column not in df.columns]
    if missing:
        raise InputError(f"{source} is missing required column(s): {', '.join(missing)}")

def read_sample_population(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep='\t', header=None, names=['sample', 'population'], usecols=[0, 1])
    df['sample'] = df['sample'].astype(str)
    df['population'] = df['population'].astype(str)
    duplicated = df.loc[df['sample'].duplicated(), 'sample'].unique().tolist()
    if duplicated:
        raise InputError(f'Duplicated sample IDs in {path}: {duplicated[:10]}')
    return df

def _starts_with_any(series: pd.Series, prefixes: Sequence[str]) -> pd.Series:
    return series.astype(str).str.startswith(tuple(prefixes))

def read_and_prepare_eval(path: str | Path, panel_name: str, use_direct_call_prefixes: Sequence[str]=()) -> pd.DataFrame:
    path = Path(path)
    df = pd.read_csv(path, sep='\t', comment='#', header=0, low_memory=False)
    require_columns(df, ['sample', 'locus', 'genotype', 'query_type', 'qv', 'div', 'avail_qv', 'avail_div'], str(path))
    df = df[(df['query_type'] != 'gt') & (df['genotype'] != '*')].copy()
    if df.empty:
        raise InputError(f'No haplotype rows remain after filtering {path}')
    unexpected = sorted(set(df['query_type'].dropna().astype(str)) - {'hap'})
    if unexpected:
        raise InputError(f'Unexpected query_type values after filtering {path}: {unexpected[:10]}')
    df['sample'] = df['sample'].astype(str)
    df['locus'] = df['locus'].astype(str)
    df['hap_index'] = df.groupby(['sample', 'locus'], sort=False).cumcount()
    counts = df.groupby(['sample', 'locus'], sort=False).size()
    bad_counts = counts[counts != 2]
    if not bad_counts.empty:
        examples = [f'{sample}/{locus}:{count}' for (sample, locus), count in bad_counts.head(10).items()]
        raise InputError('Expected exactly two haplotype rows per retained sample-locus pair; examples: ' + ', '.join(examples))
    selected_qv = df['avail_qv'].copy()
    selected_div = df['avail_div'].copy()
    metric_source = pd.Series('availability', index=df.index, dtype='object')
    if use_direct_call_prefixes:
        direct = _starts_with_any(df['sample'], use_direct_call_prefixes)
        selected_qv.loc[direct] = df.loc[direct, 'qv']
        selected_div.loc[direct] = df.loc[direct, 'div']
        metric_source.loc[direct] = 'direct_call'
    out = df[['sample', 'locus', 'hap_index']].copy()
    out['panel'] = panel_name
    out['metric_source'] = metric_source
    out['selected_qv'] = pd.to_numeric(selected_qv, errors='coerce')
    out['selected_div'] = pd.to_numeric(selected_div, errors='coerce')
    out['is_no_call'] = out['selected_qv'].isna()
    return out

def merge_panel_haplotypes(panel_plus: pd.DataFrame, panel_minus: pd.DataFrame, sample_population: pd.DataFrame) -> pd.DataFrame:
    key = ['sample', 'locus', 'hap_index']
    plus = panel_plus.drop(columns=['panel']).copy()
    minus = panel_minus.drop(columns=['panel']).copy()
    merged = plus.merge(minus, on=key, how='inner', suffixes=('_plus', '_minus'), validate='one_to_one')
    if merged.empty:
        raise InputError('No paired haplotype rows were found between panel tables')
    merged = merged.merge(sample_population, on='sample', how='left', validate='many_to_one')
    missing_population = merged.loc[merged['population'].isna(), 'sample'].drop_duplicates().tolist()
    if missing_population:
        raise InputError(f'Missing population labels for samples: {missing_population[:10]}')
    return merged

def cap_qv(values: pd.Series | np.ndarray, cap: float, fill_missing: bool=True) -> np.ndarray:
    array = np.asarray(values, dtype=float).copy()
    array[np.isposinf(array)] = cap
    array = np.minimum(array, cap)
    if fill_missing:
        array[np.isnan(array)] = 0.0
    return array

def capped_divergence(values: pd.Series | np.ndarray, qv_cap: float) -> np.ndarray:
    array = np.asarray(values, dtype=float).copy()
    lower = 10.0 ** (-qv_cap / 10.0)
    valid = ~np.isnan(array)
    array[valid] = np.maximum(array[valid], lower)
    return array

def _all_loci(panel_plus: pd.DataFrame, panel_minus: pd.DataFrame) -> list[str]:
    return sorted(set(panel_plus['locus']).union(panel_minus['locus']))

def _cohort_panel_summary(panel: pd.DataFrame, samples: set[str], loci: Sequence[str], prefix: str) -> pd.DataFrame:
    subset = panel[panel['sample'].isin(samples)]
    grouped = subset.groupby('locus', observed=True).agg(**{f'n_haplotypes_{prefix}': ('is_no_call', 'size'), f'n_samples_{prefix}': ('sample', 'nunique'), f'no_call_fraction_{prefix}': ('is_no_call', 'mean')})
    return grouped.reindex(loci)

def classify_cohort(panel_plus: pd.DataFrame, panel_minus: pd.DataFrame, paired: pd.DataFrame, cohort: CohortDefinition, qv_cap: float=DEFAULT_QV_CAP, no_call_threshold: float=DEFAULT_NO_CALL_THRESHOLD, delta_qv_threshold: float=DEFAULT_DELTA_QV_THRESHOLD) -> pd.DataFrame:
    loci = _all_loci(panel_plus, panel_minus)
    cohort_set = set(cohort.samples)
    eas_set = set(cohort.eas_samples)
    plus_summary = _cohort_panel_summary(panel_plus, cohort_set, loci, 'plus')
    minus_summary = _cohort_panel_summary(panel_minus, cohort_set, loci, 'minus')
    out = plus_summary.join(minus_summary, how='outer')
    eas = paired[paired['sample'].isin(eas_set)].copy()
    if eas.empty:
        raise InputError(f'Cohort {cohort.name} contains no paired EAS haplotypes')
    plus_qv = cap_qv(eas['selected_qv_plus'], qv_cap, fill_missing=True)
    minus_qv = cap_qv(eas['selected_qv_minus'], qv_cap, fill_missing=True)
    eas['qv_plus_capped'] = plus_qv
    eas['qv_minus_capped'] = minus_qv
    eas['delta_qv'] = plus_qv - minus_qv
    plus_div = capped_divergence(eas['selected_div_plus'], qv_cap)
    minus_div = capped_divergence(eas['selected_div_minus'], qv_cap)
    eas['fold_error_reduction'] = minus_div / plus_div
    eas.loc[~np.isfinite(eas['fold_error_reduction']), 'fold_error_reduction'] = np.nan
    locus_metrics = eas.groupby('locus', observed=True).agg(n_eas_haplotypes_paired=('delta_qv', 'size'), n_eas_samples_paired=('sample', 'nunique'), median_qv_plus_eas=('qv_plus_capped', 'median'), median_qv_minus_eas=('qv_minus_capped', 'median'), median_delta_qv_eas=('delta_qv', 'median'), median_div_plus_eas=('selected_div_plus', 'median'), median_div_minus_eas=('selected_div_minus', 'median'), median_fer_eas=('fold_error_reduction', 'median')).reindex(loci)
    out = out.join(locus_metrics, how='outer')
    refractory = (out['no_call_fraction_plus'] >= no_call_threshold) & (out['no_call_fraction_minus'] >= no_call_threshold)
    category = np.full(len(out), 'Panel-responsive', dtype=object)
    category[refractory.fillna(False).to_numpy()] = 'Locityper-refractory'
    stable = ~refractory.fillna(False) & (out['median_delta_qv_eas'] <= delta_qv_threshold)
    category[stable.fillna(False).to_numpy()] = 'Panel-saturated'
    out['category'] = category
    out['cohort'] = cohort.name
    out['qv_cap'] = qv_cap
    out['no_call_threshold'] = no_call_threshold
    out['delta_qv_threshold'] = delta_qv_threshold
    out = out.reset_index(names='locus')
    return out

def build_threshold_grid(panel_plus: pd.DataFrame, panel_minus: pd.DataFrame, paired: pd.DataFrame, cohort: CohortDefinition, no_call_thresholds: Sequence[float]=NO_CALL_THRESHOLDS, delta_qv_thresholds: Sequence[float]=DELTA_QV_THRESHOLDS, qv_caps: Sequence[float]=QV_CAPS) -> pd.DataFrame:
    frames: list[pd.DataFrame] = []
    for qv_cap in qv_caps:
        for no_call_threshold in no_call_thresholds:
            for delta_qv_threshold in delta_qv_thresholds:
                frame = classify_cohort(panel_plus, panel_minus, paired, cohort, qv_cap=qv_cap, no_call_threshold=no_call_threshold, delta_qv_threshold=delta_qv_threshold)
                frames.append(frame[['locus', 'cohort', 'qv_cap', 'no_call_threshold', 'delta_qv_threshold', 'no_call_fraction_plus', 'no_call_fraction_minus', 'median_delta_qv_eas', 'category']])
    grid = pd.concat(frames, ignore_index=True)
    expected = len(_all_loci(panel_plus, panel_minus)) * len(qv_caps) * len(no_call_thresholds) * len(delta_qv_thresholds)
    if len(grid) != expected:
        raise RuntimeError(f'Threshold grid has {len(grid)} rows; expected {expected}')
    return grid

def threshold_stability(grid: pd.DataFrame, default_labels: pd.DataFrame) -> pd.DataFrame:
    reference = default_labels[['locus', 'category']].rename(columns={'category': 'default_category'})
    merged = grid.merge(reference, on='locus', how='left', validate='many_to_one')
    merged['matches_default'] = merged['category'] == merged['default_category']
    stability = merged.groupby('locus', observed=True).agg(threshold_stability=('matches_default', 'mean'), n_threshold_combinations=('matches_default', 'size'))
    frequencies = merged.groupby(['locus', 'category'], observed=True).size().unstack(fill_value=0).reindex(columns=CATEGORY_ORDER, fill_value=0)
    frequencies.columns = [f'threshold_count_{column}' for column in frequencies.columns]
    out = stability.join(frequencies).reset_index()
    return out

def make_cohort_assignments(sample_population: pd.DataFrame, evaluation_samples: Iterable[str], validation_eas: Sequence[str], validation_non_eas: Sequence[str], development_eas_n: int=72, seed: int=42, direct_prefixes: Sequence[str]=DIRECT_CALL_PREFIXES, eas_label: str='EAS') -> tuple[pd.DataFrame, CohortDefinition, CohortDefinition]:
    evaluation_samples = set(map(str, evaluation_samples))
    meta = sample_population[sample_population['sample'].isin(evaluation_samples)].copy()
    if set(meta['sample']) != evaluation_samples:
        missing = sorted(evaluation_samples - set(meta['sample']))
        raise InputError(f'Population metadata missing evaluation samples: {missing[:10]}')
    validation_eas = tuple(map(str, validation_eas))
    validation_non_eas = tuple(map(str, validation_non_eas))
    validation_all = set(validation_eas) | set(validation_non_eas)
    missing_validation = validation_all - evaluation_samples
    if missing_validation:
        raise InputError(f'Validation samples absent from evaluation tables: {sorted(missing_validation)}')
    population_map = meta.set_index('sample')['population'].to_dict()
    wrong_eas = [sample for sample in validation_eas if population_map.get(sample) != eas_label]
    wrong_non = [sample for sample in validation_non_eas if population_map.get(sample) == eas_label]
    if wrong_eas or wrong_non:
        raise InputError(f'Validation ancestry mismatch; EAS={wrong_eas}, non-EAS={wrong_non}')
    apgp1_eas = sorted((sample for sample in evaluation_samples if sample.startswith(tuple(direct_prefixes)) and population_map[sample] == eas_label))
    if len(apgp1_eas) < development_eas_n:
        raise InputError(f'Only {len(apgp1_eas)} APGp1 EAS samples are available')
    rng = np.random.default_rng(seed)
    development_eas = sorted(rng.choice(apgp1_eas, size=development_eas_n, replace=False).tolist())
    development_non_eas = sorted((sample for sample in evaluation_samples if population_map[sample] != eas_label and sample not in set(validation_non_eas)))
    if len(development_non_eas) != development_eas_n:
        raise InputError(f'Expected {development_eas_n} development non-EAS samples after holding out validation; found {len(development_non_eas)}')
    development = CohortDefinition(name='development', samples=tuple(development_eas + development_non_eas), eas_samples=tuple(development_eas), non_eas_samples=tuple(development_non_eas))
    validation = CohortDefinition(name='validation', samples=tuple(validation_eas + validation_non_eas), eas_samples=tuple(validation_eas), non_eas_samples=tuple(validation_non_eas))
    assignment = meta[['sample', 'population']].copy()
    assignment['source_group'] = np.where(assignment['sample'].str.startswith(tuple(direct_prefixes)), 'APGp1', 'public')
    assignment['reviewer7_group'] = 'not_used'
    assignment.loc[assignment['sample'].isin(development.eas_samples), 'reviewer7_group'] = 'development_EAS'
    assignment.loc[assignment['sample'].isin(development.non_eas_samples), 'reviewer7_group'] = 'development_non_EAS'
    assignment.loc[assignment['sample'].isin(validation.eas_samples), 'reviewer7_group'] = 'validation_EAS'
    assignment.loc[assignment['sample'].isin(validation.non_eas_samples), 'reviewer7_group'] = 'validation_non_EAS'
    secondary = set(apgp1_eas) - set(development.eas_samples)
    assignment.loc[assignment['sample'].isin(secondary), 'reviewer7_group'] = 'secondary_APGp1_EAS_not_analyzed'
    assignment = assignment.sort_values(['reviewer7_group', 'population', 'sample']).reset_index(drop=True)
    return (assignment, development, validation)

def _sample_locus_matrices(panel: pd.DataFrame, sample_order: Sequence[str], loci: Sequence[str]) -> tuple[np.ndarray, np.ndarray]:
    subset = panel[panel['sample'].isin(sample_order)]
    missing = subset.groupby(['sample', 'locus'], observed=True)['is_no_call'].sum().unstack(fill_value=0).reindex(index=sample_order, columns=loci, fill_value=0)
    total = subset.groupby(['sample', 'locus'], observed=True)['is_no_call'].size().unstack(fill_value=0).reindex(index=sample_order, columns=loci, fill_value=0)
    return (missing.to_numpy(dtype=float), total.to_numpy(dtype=float))

def _bootstrap_weighted_median_by_locus(values: np.ndarray, sample_index: np.ndarray, locus_index: np.ndarray, bootstrap_counts: np.ndarray, n_loci: int) -> np.ndarray:
    n_boot = bootstrap_counts.shape[0]
    output = np.full((n_boot, n_loci), np.nan, dtype=float)
    for locus_ix in range(n_loci):
        mask = locus_index == locus_ix
        if not np.any(mask):
            continue
        locus_values = values[mask]
        locus_samples = sample_index[mask]
        valid = ~np.isnan(locus_values)
        locus_values = locus_values[valid]
        locus_samples = locus_samples[valid]
        if locus_values.size == 0:
            continue
        order = np.argsort(locus_values, kind='mergesort')
        sorted_values = locus_values[order]
        sorted_samples = locus_samples[order]
        weights = bootstrap_counts[:, sorted_samples]
        totals = weights.sum(axis=1).astype(np.int64)
        cumulative = np.cumsum(weights, axis=1)
        lower_rank = np.maximum((totals - 1) // 2, 0)
        upper_rank = np.maximum(totals // 2, 0)
        lower_idx = (cumulative > lower_rank[:, None]).argmax(axis=1)
        upper_idx = (cumulative > upper_rank[:, None]).argmax(axis=1)
        medians = (sorted_values[lower_idx] + sorted_values[upper_idx]) / 2.0
        medians[totals == 0] = np.nan
        output[:, locus_ix] = medians
    return output

def _encode_categories(no_call_plus: np.ndarray, no_call_minus: np.ndarray, median_delta: np.ndarray, no_call_threshold: float, delta_qv_threshold: float) -> np.ndarray:
    categories = np.full(median_delta.shape, CATEGORY_TO_CODE['Panel-responsive'], dtype=np.int8)
    refractory = (no_call_plus >= no_call_threshold) & (no_call_minus >= no_call_threshold)
    categories[refractory] = CATEGORY_TO_CODE['Locityper-refractory']
    stable = ~refractory & (median_delta <= delta_qv_threshold)
    categories[stable] = CATEGORY_TO_CODE['Panel-saturated']
    return categories

def bootstrap_cohort(panel_plus: pd.DataFrame, panel_minus: pd.DataFrame, paired: pd.DataFrame, cohort: CohortDefinition, observed_default: pd.DataFrame, n_bootstrap: int=1000, seed: int=42, no_call_thresholds: Sequence[float]=NO_CALL_THRESHOLDS, delta_qv_thresholds: Sequence[float]=DELTA_QV_THRESHOLDS, qv_caps: Sequence[float]=QV_CAPS) -> BootstrapResult:
    loci = _all_loci(panel_plus, panel_minus)
    locus_to_index = {locus: idx for idx, locus in enumerate(loci)}
    eas_samples = list(cohort.eas_samples)
    non_eas_samples = list(cohort.non_eas_samples)
    sample_order = eas_samples + non_eas_samples
    sample_to_index = {sample: idx for idx, sample in enumerate(sample_order)}
    rng = np.random.default_rng(seed)
    eas_counts = rng.multinomial(len(eas_samples), np.repeat(1.0 / len(eas_samples), len(eas_samples)), size=n_bootstrap)
    non_counts = rng.multinomial(len(non_eas_samples), np.repeat(1.0 / len(non_eas_samples), len(non_eas_samples)), size=n_bootstrap)
    all_counts = np.concatenate([eas_counts, non_counts], axis=1)
    plus_missing, plus_total = _sample_locus_matrices(panel_plus, sample_order, loci)
    minus_missing, minus_total = _sample_locus_matrices(panel_minus, sample_order, loci)
    plus_den = all_counts @ plus_total
    minus_den = all_counts @ minus_total
    with np.errstate(divide='ignore', invalid='ignore'):
        no_call_plus = all_counts @ plus_missing / plus_den
        no_call_minus = all_counts @ minus_missing / minus_den
    no_call_plus[plus_den == 0] = np.nan
    no_call_minus[minus_den == 0] = np.nan
    eas_rows = paired[paired['sample'].isin(eas_samples)].copy()
    row_sample_index = eas_rows['sample'].map({sample: idx for idx, sample in enumerate(eas_samples)}).to_numpy(dtype=int)
    row_locus_index = eas_rows['locus'].map(locus_to_index).to_numpy(dtype=int)
    delta_by_cap: dict[float, np.ndarray] = {}
    plus_qv_default = minus_qv_default = fer_default = None
    for cap in qv_caps:
        plus_qv = cap_qv(eas_rows['selected_qv_plus'], cap, fill_missing=True)
        minus_qv = cap_qv(eas_rows['selected_qv_minus'], cap, fill_missing=True)
        delta = plus_qv - minus_qv
        delta_by_cap[float(cap)] = _bootstrap_weighted_median_by_locus(delta, row_sample_index, row_locus_index, eas_counts, len(loci))
        if float(cap) == DEFAULT_QV_CAP:
            plus_qv_default = _bootstrap_weighted_median_by_locus(plus_qv, row_sample_index, row_locus_index, eas_counts, len(loci))
            minus_qv_default = _bootstrap_weighted_median_by_locus(minus_qv, row_sample_index, row_locus_index, eas_counts, len(loci))
            plus_div = capped_divergence(eas_rows['selected_div_plus'], cap)
            minus_div = capped_divergence(eas_rows['selected_div_minus'], cap)
            fer = minus_div / plus_div
            fer[~np.isfinite(fer)] = np.nan
            fer_default = _bootstrap_weighted_median_by_locus(fer, row_sample_index, row_locus_index, eas_counts, len(loci))
    if plus_qv_default is None or minus_qv_default is None or fer_default is None:
        raise RuntimeError(f'QV cap grid must contain the default cap {DEFAULT_QV_CAP}')
    default_delta = delta_by_cap[DEFAULT_QV_CAP]
    default_codes = _encode_categories(no_call_plus, no_call_minus, default_delta, DEFAULT_NO_CALL_THRESHOLD, DEFAULT_DELTA_QV_THRESHOLD)
    observed_codes = observed_default.set_index('locus').reindex(loci)['category'].map(CATEGORY_TO_CODE).to_numpy(dtype=int)
    sampling_matches = default_codes == observed_codes[None, :]
    joint_match_count = np.zeros(len(loci), dtype=np.int64)
    joint_category_count = np.zeros((len(CATEGORY_ORDER), len(loci)), dtype=np.int64)
    n_joint = 0
    for cap in qv_caps:
        delta = delta_by_cap[float(cap)]
        for no_call_threshold in no_call_thresholds:
            for delta_qv_threshold in delta_qv_thresholds:
                codes = _encode_categories(no_call_plus, no_call_minus, delta, no_call_threshold, delta_qv_threshold)
                joint_match_count += (codes == observed_codes[None, :]).sum(axis=0)
                for category_code in range(len(CATEGORY_ORDER)):
                    joint_category_count[category_code] += (codes == category_code).sum(axis=0)
                n_joint += n_bootstrap

    def quantiles(matrix: np.ndarray, prefix: str) -> dict[str, np.ndarray]:
        median = np.full(matrix.shape[1], np.nan, dtype=float)
        lower = np.full(matrix.shape[1], np.nan, dtype=float)
        upper = np.full(matrix.shape[1], np.nan, dtype=float)
        for column_ix in range(matrix.shape[1]):
            values = matrix[:, column_ix]
            values = values[np.isfinite(values)]
            if values.size:
                median[column_ix] = np.median(values)
                lower[column_ix] = np.quantile(values, 0.025)
                upper[column_ix] = np.quantile(values, 0.975)
        return {f'{prefix}_bootstrap_median': median, f'{prefix}_ci025': lower, f'{prefix}_ci975': upper}
    summary_data: dict[str, np.ndarray | list[str]] = {'locus': loci, 'sampling_stability': sampling_matches.mean(axis=0), 'joint_stability': joint_match_count / float(n_joint), 'n_bootstrap': np.repeat(n_bootstrap, len(loci)), 'n_joint_classifications': np.repeat(n_joint, len(loci))}
    summary_data.update(quantiles(no_call_plus, 'no_call_plus'))
    summary_data.update(quantiles(no_call_minus, 'no_call_minus'))
    summary_data.update(quantiles(default_delta, 'median_delta_qv_eas'))
    summary_data.update(quantiles(plus_qv_default, 'median_qv_plus_eas'))
    summary_data.update(quantiles(minus_qv_default, 'median_qv_minus_eas'))
    summary_data.update(quantiles(fer_default, 'median_fer_eas'))
    locus_summary = pd.DataFrame(summary_data)
    default_frequency = pd.DataFrame({'locus': loci})
    for code, category in CODE_TO_CATEGORY.items():
        default_frequency[f'bootstrap_frequency_{category}'] = (default_codes == code).mean(axis=0)
    joint_frequency = pd.DataFrame({'locus': loci})
    for code, category in CODE_TO_CATEGORY.items():
        joint_frequency[f'joint_frequency_{category}'] = joint_category_count[code] / float(n_joint)
    return BootstrapResult(locus_summary=locus_summary, default_category_frequencies=default_frequency, joint_category_frequencies=joint_frequency)

def classification_agreement(development: pd.DataFrame, validation: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    merged = development[['locus', 'category']].merge(validation[['locus', 'category']], on='locus', suffixes=('_development', '_validation'), validate='one_to_one')
    y_true = merged['category_development']
    y_pred = merged['category_validation']
    matrix = confusion_matrix(y_true, y_pred, labels=CATEGORY_ORDER)
    confusion = pd.DataFrame(matrix, index=CATEGORY_ORDER, columns=CATEGORY_ORDER)
    confusion.index.name = 'development_category'
    confusion.columns.name = 'validation_category'
    confusion = confusion.reset_index()
    precision, recall, f1, support = precision_recall_fscore_support(y_true, y_pred, labels=CATEGORY_ORDER, zero_division=0)
    per_class = pd.DataFrame({'category': CATEGORY_ORDER, 'precision': precision, 'recall': recall, 'f1': f1, 'support_development': support})
    global_metrics = pd.DataFrame([{'n_loci': len(merged), 'overall_agreement': accuracy_score(y_true, y_pred), 'cohen_kappa': cohen_kappa_score(y_true, y_pred, labels=CATEGORY_ORDER), 'macro_f1': float(np.mean(f1))}])
    return (confusion, global_metrics, per_class)

def continuous_validation_metrics(development: pd.DataFrame, validation: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    columns = ['locus', 'category', 'no_call_fraction_plus', 'no_call_fraction_minus', 'median_qv_plus_eas', 'median_qv_minus_eas', 'median_delta_qv_eas', 'median_fer_eas']
    merged = development[columns].merge(validation[columns], on='locus', suffixes=('_development', '_validation'), validate='one_to_one')
    metrics = ['no_call_fraction_plus', 'no_call_fraction_minus', 'median_qv_plus_eas', 'median_qv_minus_eas', 'median_delta_qv_eas', 'median_fer_eas']
    correlations = []
    for metric in metrics:
        x = merged[f'{metric}_development'].to_numpy(dtype=float)
        y = merged[f'{metric}_validation'].to_numpy(dtype=float)
        valid = np.isfinite(x) & np.isfinite(y)
        if valid.sum() >= 3 and np.unique(x[valid]).size > 1 and (np.unique(y[valid]).size > 1):
            rho, p_value = spearmanr(x[valid], y[valid])
        else:
            rho, p_value = (np.nan, np.nan)
        correlations.append({'metric': metric, 'n_loci': int(valid.sum()), 'spearman_rho': rho, 'p_value': p_value})
    return (merged, pd.DataFrame(correlations))

def threshold_grid_agreement(development_grid: pd.DataFrame, validation_grid: pd.DataFrame) -> pd.DataFrame:
    keys = ['locus', 'qv_cap', 'no_call_threshold', 'delta_qv_threshold']
    merged = development_grid[keys + ['category']].merge(validation_grid[keys + ['category']], on=keys, suffixes=('_development', '_validation'), validate='one_to_one')
    rows = []
    for params, group in merged.groupby(keys[1:], observed=True, sort=True):
        y_true = group['category_development']
        y_pred = group['category_validation']
        _, _, f1, _ = precision_recall_fscore_support(y_true, y_pred, labels=CATEGORY_ORDER, zero_division=0)
        rows.append({'qv_cap': params[0], 'no_call_threshold': params[1], 'delta_qv_threshold': params[2], 'n_loci': len(group), 'overall_agreement': accuracy_score(y_true, y_pred), 'cohen_kappa': cohen_kappa_score(y_true, y_pred, labels=CATEGORY_ORDER), 'macro_f1': float(np.mean(f1))})
    return pd.DataFrame(rows)

def category_counts(classification: pd.DataFrame) -> pd.DataFrame:
    counts = classification['category'].value_counts().reindex(CATEGORY_ORDER, fill_value=0)
    return counts.rename_axis('category').reset_index(name='n_loci')

def read_prepared_table(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep='\t', na_values=['NA'], keep_default_na=True)
    for column in [name for name in df.columns if name.startswith('is_no_call')]:
        if df[column].dtype != bool:
            mapped = df[column].astype(str).map({'True': True, 'False': False})
            if mapped.isna().any():
                bad = df.loc[mapped.isna(), column].drop_duplicates().tolist()[:10]
                raise InputError(f'Cannot parse boolean column {column} in {path}: {bad}')
            df[column] = mapped
    return df

def write_tsv(df: pd.DataFrame, path: str | Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep='\t', index=False, na_rep='NA')
