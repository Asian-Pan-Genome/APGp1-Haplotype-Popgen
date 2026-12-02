import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd
import yaml

SCRIPT = Path(__file__).resolve().parents[1] / 'calibrate_scores.py'
spec = importlib.util.spec_from_file_location('calibrate_scores', SCRIPT)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)


def make_fixture(root, n_windows=100, n_snp=20):
    """Full raw-marker fixture, including SNPs and SVs, not cached decisions."""
    raw = root / 'raw'
    cal = root / 'cal' / 'demographic' / 'assembly'
    raw.mkdir()
    for stat in m.STATS[1:]:
        directory = raw / 'assembly' / 'observed' / stat
        directory.mkdir(parents=True)
        rows = []
        for w in range(n_windows):
            start = w * 100000 + 1
            for j in range(n_snp):
                high = j < (n_snp // 2 if w == 0 else n_snp // 2 - 1 if w == 1 else 0)
                rows.append(dict(CHROM='chr1', POS=start + j + 10, ID=f'snp{w}_{j}',
                    is_SV=0, is_SNP=1, focal_MAF=.2, ref_MAF=.2, norm_score=3.0 if high else .1))
            value = 10.0 if w == 0 else 9.0 if w == 1 else (-12.0 if w == 2 else .01 * w)
            rows.append(dict(CHROM='chr1', POS=start + 500, ID=f'sv{w}',
                is_SV=1, is_SNP=0, focal_MAF=.2, ref_MAF=.2, norm_score=value))
        d = pd.DataFrame(rows)
        d.to_csv(directory / (stat + '.all_sites.tsv.gz'), sep='\t', index=False)
        # Independent leave-one-out calculation from full marker groups.
        d['T_site'] = np.abs(d.norm_score) if stat == 'nsl' else d.norm_score
        qrows = []
        for _, group in d.groupby((d.POS - 1) // 100000):
            for idx, query in group[group.is_SV == 1].iterrows():
                neighbors = group.loc[group.index != idx, 'T_site']
                qrows.append(dict(CHROM=query.CHROM, POS=query.POS, T_site=query.T_site,
                    T_region_frac=float((neighbors >= 2).mean()), region_n=len(neighbors),
                    focal_MAF=.2, ref_MAF=.2))
        target = cal / stat
        target.mkdir(parents=True)
        pd.DataFrame(qrows).to_csv(target / 'observed.sv_pairs.tsv.gz', sep='\t', index=False)
        ref = pd.DataFrame(dict(T_site=np.linspace(0, 1, 400), T_region_frac=np.linspace(0, .1, 400),
                        region_n=20, focal_MAF=.2, ref_MAF=.2))
        ref.to_csv(target / 'null.sv_pairs.tsv.gz', sep='\t', index=False)
    pbs = pd.DataFrame(dict(CHROM=['chr1'] * n_windows,
        POS=np.arange(n_windows) * 100000 + 501,
        PBS_obs=[10., 9.] + [.01 * w for w in range(2, n_windows)],
        global_MAF=.2, maf_bin=0, r_bin=0))
    pbs.to_csv(root / 'pbs.raw.tsv', sep='\t', index=False)
    windows = pd.DataFrame(dict(Chromo=['chr1'] * n_windows,
        Start=np.arange(n_windows) * 100000 + 1,
        Middle=np.arange(n_windows) * 100000 + 501,
        End=np.arange(n_windows) * 100000 + 99999, Length=99999,
        PBS1=[.9, .8] + [.001 * (n_windows - w) for w in range(2, n_windows)], PBS2=0., PBS3=0.))
    windows.to_csv(root / 'chr1.w100s50.pbs', sep='\t', index=False)
    target = cal / 'pbs'
    target.mkdir()
    pairs = pbs.copy()
    pairs['T_site'] = pairs.PBS_obs
    pairs['T_region_frac'] = windows.PBS1
    pairs.to_csv(target / 'observed.sv_pairs.tsv.gz', sep='\t', index=False)
    pd.DataFrame(dict(T_site=np.linspace(0, 1, 400), T_region_frac=np.linspace(0, .1, 400),
                        maf_bin=0, r_bin=0)).to_csv(target / 'null.paired.tsv.gz', sep='\t', index=False)
    cp = dict(test_sv_maf_min=.05, selscan=dict(region_n_bins_v2=3, min_null_cell_v2=300),
              pbs=dict(min_null_cell=200000, assembly_window_glob=str(root / '*.pbs')))
    (root / 'calibration.yaml').write_text(yaml.safe_dump(cp))
    base = dict(output=str(root / 'old_output'), calibration=str(root / 'cal'),
                selscan_work=str(raw), calibration_parameters=str(root / 'calibration.yaml'),
                pbs_observed=str(root / 'pbs.raw.tsv'))
    (root / 'base.yaml').write_text(yaml.safe_dump(base))
    settings = yaml.safe_load((SCRIPT.parent / 'observed.example.yaml').read_text())
    settings.update(base_config=str(root / 'base.yaml'), result_dir=str(root / 'results'), required_chromosomes=1)
    path = root / 'settings.yaml'
    path.write_text(yaml.safe_dump(settings))
    return path


class RankTests(unittest.TestCase):
    def test_boundary_ties_do_not_inflate_top5(self):
        p, _, n = m.inclusive_rank([100, 99, 98], [100, 99, 99] + list(range(37)))
        self.assertEqual(n, 40)
        np.testing.assert_allclose(p, [1/40, 3/40, 3/40])
        self.assertTrue(p[0] <= .05)
        self.assertFalse(p[1] <= .05)

    def test_zero_fraction_gives_demographic_P_one(self):
        p, _, _ = m.inclusive_rank([0], [0, 0, .1], 12, add_one=True)
        self.assertEqual(p[0], 1.)

    def test_fraction_float_ties_inclusive(self):
        query = 1/19
        ref = [np.nextafter(query, -np.inf)] * 19
        p, _, _ = m.inclusive_rank([query], ref, 12, add_one=True)
        self.assertEqual(p[0], 1.)
        # Continuous site/PBS scores are not rounded as a side effect.
        p2, _, _ = m.inclusive_rank([query], ref, None, add_one=True)
        self.assertEqual(p2[0], 1/20)

    def test_missing_is_not_zero(self):
        p, _, _ = m.inclusive_rank([np.nan], [0, 1], add_one=True)
        self.assertTrue(np.isnan(p[0]))

    def test_boolean_false_string(self):
        self.assertEqual(m.boolean(pd.Series(['True', 'False', None])).tolist(), [True, False, False])

    def test_duplicate_SVs_refused(self):
        with self.assertRaisesRegex(ValueError, 'allele-resolved'):
            m.unique_queries(pd.DataFrame(dict(CHROM=['chr1']*2, POS=[10,10])), 'fixture')

    def test_demographic_alpha_boundary_is_strict(self):
        q = pd.DataFrame(dict(T_site=[3.], T_region_frac=[.4], region_n=[20], focal_MAF=[.2]))
        r = pd.DataFrame(dict(T_site=np.zeros(19), T_region_frac=np.zeros(19), region_n=20, focal_MAF=.2))
        got = m.calibrate_marginals(q, r, q, 'nsl', dict(selscan={}))
        self.assertEqual(got.demographic_site_P.iloc[0], .05)
        self.assertFalse((got.demographic_site_P < .05).iloc[0])

    def test_conditional_pools_and_reference_MAF_fallback(self):
        q = pd.DataFrame(dict(T_site=[3.,3.], T_region_frac=[.4,.4], region_n=[10,100],
                              focal_MAF=[.2,.2], ref_MAF=[.02,.4]))
        r = pd.DataFrame(dict(T_site=[0.,1.,0.,1.,0.,1.], T_region_frac=[0.,.1,0.,.1,0.,.1],
                    region_n=[10,10,10,100,100,100], focal_MAF=[.2]*6,
                    ref_MAF=[.02,.02,.02,.2,.2,.2]))
        got = m.calibrate_marginals(q, r, q, 'xpehh', dict(selscan=dict(min_null_cell_v2=2)))
        self.assertEqual(got.demographic_site_Nnull.tolist(), [3,6])
        self.assertEqual(got.demographic_window_Nnull.tolist(), [3,3])
        self.assertEqual(got.demographic_site_match.tolist(), ['_maf+_ref','_maf'])

    def test_PBS_closed_endpoints_and_best_window(self):
        q = pd.DataFrame(dict(CHROM=['chr1']*4, POS=[10, 20, 30, 31]))
        w = pd.DataFrame(dict(CHROM=['chr1']*2, start=[10,15], end=[20,30], score=[1.,2.]))
        got = m.attach_pbs_windows(q, w)
        np.testing.assert_allclose(got.T_region_frac, [1.,2.,2.,np.nan], equal_nan=True)
        self.assertEqual(got.window_overlaps.tolist(), [1,2,1,0])


class CompletePipelineTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.settings = make_fixture(self.root)
        self.c = m.load_settings(self.settings)

    def tearDown(self):
        self.temp.cleanup()

    def test_chunked_window_scores_equal_independent_leave_one_out(self):
        self.c['chunksize'] = 137  # Windows cross arbitrary chunk boundaries.
        for stat in m.STATS[1:]:
            q, windows, _ = m.build_haplotype(self.c, stat)
            expected = m.read(m.paths_for(self.c, stat)['observed_pairs'])
            joined = q.merge(expected, on=m.KEYS, suffixes=('_new','_expected'))
            np.testing.assert_allclose(joined.T_region_frac_new, joined.T_region_frac_expected)
            self.assertEqual(len(windows), 100)
            self.assertTrue((q.observed_window_rank_N == 100).all())
            self.assertEqual(q.iloc[0].region_n, 20)

    def test_XP_positive_tail_nsl_absolute(self):
        xp, _, _ = m.build_haplotype(self.c, 'xpehh')
        nsl, _, _ = m.build_haplotype(self.c, 'nsl')
        self.assertEqual(xp.iloc[2].T_site, -12)
        self.assertEqual(nsl.iloc[2].T_site, 12)

    def test_window_background_is_not_weighted_by_SV_count(self):
        p = m.paths_for(self.c, 'nsl')['observed']
        d = m.read(p)
        d = d[~((d.POS == 300501) & (d.is_SV == 1))].copy()
        extra = d[(d.POS == 400501) & (d.is_SV == 1)].copy()
        copies = []
        for j in range(10):
            x = extra.copy()
            x['POS'] = 400801 + j
            x['ID'] = f'extra{j}'
            copies.append(x)
        pd.concat([d, *copies], ignore_index=True).to_csv(p, sep='\t', index=False)
        q, windows, _ = m.build_haplotype(self.c, 'nsl')
        self.assertEqual(len(q), 109)
        self.assertEqual(len(windows), 100)
        self.assertTrue((q.observed_window_rank_N == 100).all())

    def test_insufficient_neighbors_do_not_pass_as_unranked(self):
        p = m.paths_for(self.c, 'nsl')['observed']
        d = m.read(p)
        d = d[~((d.POS <= 21) & (d.is_SV == 0))].copy()
        d.to_csv(p, sep='\t', index=False)
        q, _, _ = m.build_haplotype(self.c, 'nsl')
        target = q[q.POS == 501].iloc[0]
        self.assertEqual(target.region_n, 9)
        self.assertTrue(np.isnan(target.T_region_frac))
        self.assertTrue(np.isnan(target.observed_window_rank_P))

    def test_not_restricted_to_old_master_or_511(self):
        old = self.root / '511.txt'
        old.write_text('chr1\t9500501\n')
        self.c['_base']['original'] = str(old)
        for s in m.STATS:
            m.run_stat(self.c, s)
        m.merge_results(self.c)
        selected = m.read(self.root / 'results' / '01_observed_top5.tsv')
        self.assertEqual(set(selected.POS), {501,100501})
        self.assertTrue((~selected.in_historical_511_list).all())
        self.assertEqual(len(m.read(self.root / 'results' / 'all_observed_SVs.wide.tsv.gz')), 100)

    def test_real_CLI_all_tasks_and_two_files(self):
        result = subprocess.run([sys.executable, str(SCRIPT), '--config', str(self.settings), '--task', 'all'],
                                text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        a = m.read(self.root / 'results' / '01_observed_top5.tsv')
        b = m.read(self.root / 'results' / '02_observed_top5_demographic_P05.tsv')
        self.assertEqual(set(a.POS), {501,100501})
        self.assertEqual(set(b.POS), set(a.POS))
        self.assertEqual(set(b.top5_demographic_n_statistics), {5})
        self.assertTrue((b.pbs_demographic_site_P < .05).all())
        np.testing.assert_allclose(b.pbs_demographic_site_P, 1/401)
        self.assertEqual(len(m.read(self.root / 'results' / '01_observed_top5.ge2.tsv')), 2)

    def test_same_statistic_required_for_stage2(self):
        # Real candidate has XP-EHH site support but no XP-EHH window P support;
        # XP-nSL has the converse. Evidence cannot be combined across statistics.
        for stat in m.STATS[1:]:
            p = m.paths_for(self.c, stat)['null_pairs']
            d = m.read(p)
            if stat == 'xpehh':
                d['T_region_frac'] = 1.
            elif stat == 'xpnsl':
                d['T_site'] = 20.
            else:
                d['T_site'] = 20.
            d.to_csv(p, sep='\t', index=False)
        p = m.paths_for(self.c, 'pbs')['null_pairs']
        d = m.read(p)
        d['T_site'] = 20.
        d.to_csv(p, sep='\t', index=False)
        for stat in m.STATS:
            m.run_stat(self.c, stat)
        m.merge_results(self.c)
        a = m.read(self.root / 'results' / '01_observed_top5.tsv')
        b = m.read(self.root / 'results' / '02_observed_top5_demographic_P05.tsv')
        self.assertEqual(len(a), 2)
        self.assertEqual(len(b), 0)

    def test_incomplete_background_is_detected(self):
        self.c['required_chromosomes'] = 22
        with self.assertRaisesRegex(ValueError, 'incomplete genome'):
            m.build_haplotype(self.c, 'nsl')

    def test_score_definition_mismatch_is_detected(self):
        p = m.paths_for(self.c, 'nsl')['observed_pairs']
        d = m.read(p)
        d.loc[0, 'T_region_frac'] = .123
        d.to_csv(p, sep='\t', index=False)
        with self.assertRaisesRegex(ValueError, 'rebuilt scores differ'):
            m.run_stat(self.c, 'nsl')

    def test_stale_stat_results_cannot_be_merged(self):
        for stat in m.STATS:
            m.run_stat(self.c, stat)
        p = m.paths_for(self.c, 'nsl')['observed']
        p.touch()
        with self.assertRaisesRegex(ValueError, 'stale or changed'):
            m.merge_results(self.c)


if __name__ == '__main__':
    unittest.main()
