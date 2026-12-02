#!/usr/bin/env bash
# Merge autosomal summaries by sample and variant category.
# Usage: bash merge_autosome_concordance_v3_2.sh [RESULT_ROOT] [OUTPUT_TSV]
# Default output: concordance_v3_2/autosome/cohort.summary.tsv
# Requires only bash and Python 3 (standard library).
set -euo pipefail

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
    echo "Usage: bash $0 [RESULT_ROOT] [OUTPUT_TSV]"
    echo "RESULT_ROOT defaults to concordance_v3_2."
    echo "Input: RESULT_ROOT/chr{1..22}/cohort.summary.tsv"
    echo "Output defaults to RESULT_ROOT/autosome/cohort.summary.tsv."
    echo "Counts are summed within each sample/category; rates are recalculated."
    exit 0
fi
if (( $# > 2 )); then
    echo "ERROR: expected at most two arguments; use --help." >&2
    exit 2
fi

result_root="${1:-concordance_v3_2}"
output_tsv="${2:-${result_root}/autosome/cohort.summary.tsv}"

python3 - "$result_root" "$output_tsv" <<'PY'
import csv
import json
import math
import sys
from pathlib import Path

KEYS = ['sample', 'metric', 'target_scope', 'stratum', 'level', 'variant_class']
COUNTS = [
    'n_target_records', 'n_duplicate_conflict', 'n_reference_duplicate_conflict',
    'n_reference_missing', 'n_reference_hom', 'n_reference_other_gt',
    'n_reference_het', 'n_preorientation_eligible', 'n_concordant',
    'n_discordant', 'n_evaluated', 'n_excluded',
]
RATES = ['concordance', 'discordance', 'evaluation_fraction']
FIELDS = ['sample', 'chrom', 'metric', 'target_scope', 'stratum', 'level',
          'variant_class'] + COUNTS + RATES

def require(condition, message):
    if not condition:
        raise ValueError(message)

def check_counts(n, where):
    require(all(x >= 0 for x in n.values()), where + ': negative count')
    require(n['n_concordant'] + n['n_discordant'] == n['n_evaluated'],
            where + ': concordant + discordant != evaluated')
    require(n['n_evaluated'] + n['n_excluded'] == n['n_reference_het'],
            where + ': evaluated + excluded != reference heterozygotes')
    partition = ['n_reference_duplicate_conflict', 'n_reference_missing',
                 'n_reference_hom', 'n_reference_other_gt', 'n_reference_het']
    require(sum(n[x] for x in partition) == n['n_target_records'],
            where + ': reference categories do not sum to target records')
    require(n['n_reference_duplicate_conflict'] <= n['n_duplicate_conflict']
            <= n['n_target_records'], where + ': inconsistent duplicate counts')
    require(n['n_evaluated'] <= n['n_preorientation_eligible']
            <= n['n_reference_het'], where + ': inconsistent eligible counts')

def rates(n):
    evaluated = n['n_evaluated']
    het = n['n_reference_het']
    return {
        'concordance': n['n_concordant'] / evaluated if evaluated else 'NA',
        'discordance': n['n_discordant'] / evaluated if evaluated else 'NA',
        'evaluation_fraction': evaluated / het if het else 'NA',
    }

def main():
    root = Path(sys.argv[1]).expanduser().resolve()
    output = Path(sys.argv[2]).expanduser().resolve()
    paths = [root / ('chr' + str(i)) / 'cohort.summary.tsv' for i in range(1, 23)]

    totals = {}
    expected_samples = None
    expected_identity = None
    metadata_policy = None
    missing_metadata = 0
    source_rows = 0

    for chrom_number, path in enumerate(paths, 1):
        chrom = 'chr' + str(chrom_number)
        seen = set()
        samples = set()
        identities = set()
        overall = set()
        unique_targets = {}
        with path.open(newline='', encoding='utf-8-sig') as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            require(reader.fieldnames is not None and
                    len(reader.fieldnames) == len(FIELDS) and
                    set(reader.fieldnames) == set(FIELDS),
                    str(path) + ': header differs from the V3.2 summary schema')
            for line_number, row in enumerate(reader, 2):
                where = str(path) + ':' + str(line_number)
                require(None not in row and all(row.get(k) not in (None, '') for k in FIELDS),
                        where + ': malformed or incomplete TSV row')
                require(row['chrom'] == chrom, where + ': unexpected chromosome ' + row['chrom'])
                key = tuple(row[k] for k in KEYS)
                require(key not in seen, where + ': duplicate sample/category row')
                seen.add(key)
                n = {k: int(row[k]) for k in COUNTS}
                check_counts(n, where)
                for field, expected in rates(n).items():
                    actual = row[field]
                    if expected == 'NA':
                        require(actual.upper() in ('NA', 'NAN'),
                                where + ': ' + field + ' must be NA for a zero denominator')
                    else:
                        require(math.isclose(float(actual), expected, rel_tol=1e-8, abs_tol=1e-10),
                                where + ': ' + field + ' disagrees with its counts')
                if key not in totals:
                    totals[key] = {k: 0 for k in COUNTS}
                for field in COUNTS:
                    totals[key][field] += n[field]
                samples.add(row['sample'])
                identities.add((row['metric'], row['target_scope']))
                if row['level'] == 'overall' and row['variant_class'] == 'ALL':
                    overall.add((row['sample'], row['stratum']))
                category = tuple(row[k] for k in ('stratum', 'level', 'variant_class'))
                previous = unique_targets.setdefault(category, n['n_target_records'])
                require(previous == n['n_target_records'],
                        where + ': target record counts differ between samples')
                source_rows += 1

        require(samples, str(path) + ': no data rows')
        require(len(identities) == 1, str(path) + ': mixed metrics or target scopes')
        identity = next(iter(identities))
        if expected_samples is None:
            expected_samples, expected_identity = samples, identity
        require(samples == expected_samples,
                str(path) + ': sample set differs from chr1; missing=' +
                ','.join(sorted(expected_samples - samples)) + '; extra=' +
                ','.join(sorted(samples - expected_samples)))
        require(identity == expected_identity, str(path) + ': metric/target scope differs from chr1')
        strata = {category[0] for category in unique_targets}
        require(overall == {(s, st) for s in samples for st in strata},
                str(path) + ': missing overall/ALL rows for some sample/stratum')

        # Metadata is checked when present; the tabular merger also accepts TSV-only copies.
        meta_path = path.with_name('cohort.metadata.json')
        if meta_path.is_file():
            with meta_path.open(encoding='utf-8') as handle:
                meta = json.load(handle)
            require(meta.get('qc_status') == 'PASS', str(meta_path) + ': QC status is not PASS')
            args = meta['arguments']
            require(args['chrom'] == chrom and meta['metric'] == identity[0] and
                    args['target_scope'] == identity[1] and set(meta['samples']) == samples,
                    str(meta_path) + ': metadata does not match the summary')
            policy = (meta['version'], meta['metric'], args['target_scope'],
                      args.get('missing_ps'), args.get('min_anchors'), args.get('duplicate_policy'),
                      bool(args.get('panel_sites')), bool(args.get('targets')),
                      bool(args.get('input_genotypes')), bool(args.get('annotation_tsv')))
            if metadata_policy is None:
                metadata_policy = policy
            require(policy == metadata_policy, str(meta_path) + ': evaluator versions/policies differ')
        else:
            missing_metadata += 1

    # Chromosome/block orientations were already determined upstream. Do not realign
    # haplotypes or average chromosome-specific percentages during aggregation.
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for key, n in totals.items():
            check_counts(n, 'Aggregated ' + repr(key))
            row = dict(zip(KEYS, key))
            row.update(chrom='autosome', **n, **rates(n))
            writer.writerow(row)

    print('Merged 22 autosomes, {} samples, {} input rows -> {} output rows.'.format(
        len(expected_samples), source_rows, len(totals)), file=sys.stderr)
    print('Output: ' + str(output), file=sys.stderr)
    if missing_metadata:
        print('NOTE: {} chromosome(s) lacked metadata; their upstream QC/policies '
              'could not be verified. TSV accounting checks passed.'.format(missing_metadata), file=sys.stderr)

try:
    main()
except (OSError, ValueError, KeyError, TypeError, csv.Error) as error:
    print('ERROR: ' + str(error), file=sys.stderr)
    sys.exit(2)
PY
