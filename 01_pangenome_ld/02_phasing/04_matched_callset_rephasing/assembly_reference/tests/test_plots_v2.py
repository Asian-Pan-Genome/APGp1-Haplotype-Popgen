#!/usr/bin/env python3
"""Integration checks of scope selection, estimands and figure layout; synthetic data only."""
import csv
import hashlib
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1]/"04.plot_results.py"
SCOPES = ("ALL_NON_SCAFFOLD", "OUT_OF_PANEL", "IN_PANEL_NON_SCAFFOLD")

def write(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

def fixture(directory, scopes):
    directory.mkdir()
    ser, flip_by_scope = [], {}
    for scope in scopes:
        flip = []
        for i, (n, p, s, f, h) in enumerate(((100, 90, 4, 3, 9), (200, 180, 8, 5, 20), (100, 90, 4, 3, 9)), 1):
            meta = dict(sample="S"+str(i), method="statistical", reference_mode="assembly",
                n_chromosomes=21 if i == 3 else 22, n_expected_chromosomes=22,
                chromosome_coverage="PARTIAL" if i == 3 else "COMPLETE", chromosomes="chr1,...,chr22")
            ser.append(dict(meta, scope=scope, N_variants=n, P_pairs=p, S_switches=s+2*f,
                nonflip_switches=s, F_flips=f, H_hamming=h, SER=(s+2*f)/p, nonflip_SER=s/p,
                FER_per_variant=f/n, switchflip_event_rate=(s+f)/p, Hamming_rate=h/n))
            sizes = [70, 20, 10] if i != 2 else [150, 20, 30]
            for category, size, isolated in zip(("SNP", "INDEL", "SV"), sizes, (1, 0, 1)):
                flip.append(dict(meta, track=scope, level="broad", variant_class=category,
                    N_variants=size, F_isolated=isolated, isolated_FER=isolated/size))
            for category, size, isolated in (("INS", sizes[2]//2, 1), ("DEL", sizes[2]//2, 0), ("OTHER", 0, 0)):
                flip.append(dict(meta, track=scope, level="sv_class", variant_class=category,
                    N_variants=size, F_isolated=isolated, isolated_FER=isolated/size if size else "NA"))
            for category, size, isolated in (("INS", sizes[2]//2, 1), ("DEL", sizes[2]//2-1, 0), ("DUP", 1, 0)):
                flip.append(dict(meta, track=scope, level="sv_type", variant_class=category,
                    N_variants=size, F_isolated=isolated, isolated_FER=isolated/size))
        flip_by_scope[scope] = flip
    write(directory/"ser_fer.individual.assembly.tsv", ser)
    for scope, rows in flip_by_scope.items():
        write(directory/(scope+".individual.flip.tsv"), rows)

def run(directory, output, *args, success=True):
    result = subprocess.run([sys.executable, str(SCRIPT), "--summary-dir", str(directory), "-o", str(output), *args],
                            text=True, capture_output=True)
    if (result.returncode == 0) != success:
        raise AssertionError(result.stdout+result.stderr)
    return result

def close(a, b):
    assert math.isclose(float(a), b, abs_tol=1e-9), (a, b)

def main():
    with tempfile.TemporaryDirectory(prefix="assembly_plots_v2_") as temporary:
        root = Path(temporary)
        source = root/"out-only"
        fixture(source, ["OUT_OF_PANEL"])
        original_hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in source.iterdir()}
        output = root/"default"
        run(source, output, "--scope", "OUT_OF_PANEL")
        manifest = json.loads((output/"plot_manifest.json").read_text())
        assert manifest["scopes"] == ["OUT_OF_PANEL"]
        assert manifest["color"] == "#DDA85C"
        assert manifest["metrics"] == ["SER", "nonflip_SER", "FER_per_variant", "switchflip_event_rate", "Hamming_rate"]
        assert len(manifest["figures"]) == 2
        first, second = manifest["figures"]
        assert first["n_axes"] == 1 and len(first["x_labels"][0]) == 5
        assert second["n_axes"] == 2
        assert [s.split("\n")[0] for s in second["x_labels"][0]] == ["SNP", "Indel", "SV"]
        assert [s.split("\n")[0] for s in second["x_labels"][1]] == ["INS", "DEL", "OTHER"]
        assert "n=0" in second["x_labels"][1][-1]
        summary = read(output/"plot_summary.tsv")
        ser = next(r for r in summary if r["metric"] == "SER")
        assert ser["n_samples"] == "2"
        close(ser["mean_pct"], (10/90+18/180)/2*100)
        close(ser["pooled_fraction"], 28/270)
        assert not math.isclose(float(ser["mean_pct"])/100, float(ser["pooled_fraction"]))
        sv = next(r for r in summary if r["level"] == "broad" and r["variant_class"] == "SV")
        close(sv["mean_pct"], (1/10+1/30)/2*100)
        close(sv["sd_pct"], abs(10-100/30)/math.sqrt(2))
        close(sv["pooled_fraction"], 2/40)
        assert all(r["sample"] != "S3" for r in read(output/"ser_fer.individuals_used.tsv"))
        assert all(r["reason"] == "PARTIAL" for r in read(output/"plot_excluded_coverage.tsv"))
        assert any(r["reason"] == "ZERO_DENOMINATOR" for r in read(output/"plot_audit.tsv"))
        assert len(list(output.glob("*.pdf"))) == 2
        assert "#dda85c" in (output/(first["stem"]+".svg")).read_text().lower()
        assert original_hashes == {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in source.iterdir()}
        print("PASS: selected scope only, immutable inputs, five rates on one axis, top/bottom class order, study color palette, mean vs pooled, SD, coverage and NA")

        only_ser = root/"ser-only"
        only_ser.mkdir()
        (only_ser/"ser_fer.individual.assembly.tsv").write_bytes((source/"ser_fer.individual.assembly.tsv").read_bytes())
        run(only_ser, root/"ser-select", "--panel", "out-of-panel", "--plots", "serfer", "--metrics", "nonflip_SER", "FER_per_variant", "--include-partial")
        subset = json.loads((root/"ser-select"/"plot_manifest.json").read_text())
        assert len(subset["figures"]) == 1 and subset["figures"][0]["n_axes"] == 1
        assert len(subset["figures"][0]["x_labels"][0]) == 2
        assert all(r["n_samples"] == "3" for r in read(root/"ser-select"/"plot_summary.tsv"))
        print("PASS: panel alias, selected metrics, ser-only input without flip files, explicit partial inclusion")

        all_source = root/"all"
        fixture(all_source, SCOPES)
        run(all_source, root/"all-flip", "--plots", "isolated", "--flip-share-y", "--sv-level", "sv_type", "--sv-classes", "INS", "DEL", "DUP")
        all_manifest = json.loads((root/"all-flip"/"plot_manifest.json").read_text())
        assert all_manifest["scopes"] == list(SCOPES) and len(all_manifest["figures"]) == 3
        for figure in all_manifest["figures"]:
            assert figure["n_axes"] == 2 and figure["y_limits_pct"][0] == figure["y_limits_pct"][1]
            assert [s.split("\n")[0] for s in figure["x_labels"][1]] == ["INS", "DEL", "DUP"]
        print("PASS: auto-selected scopes, isolated-only figures, shared row limits, one fine SV classification level")

        bad_rows = read(only_ser/"ser_fer.individual.assembly.tsv")
        bad_rows[0]["SER"] = "0.99"
        write(only_ser/"ser_fer.individual.assembly.tsv", bad_rows)
        failure = run(only_ser, root/"bad-rate", "--plots", "serfer", success=False)
        assert "Rate/count mismatch" in failure.stderr
        failure = run(source, root/"missing", "--scope", "IN_PANEL_NON_SCAFFOLD", success=False)
        assert "unavailable" in failure.stderr
        failure = run(source, root/"bad-axis", "--plots", "serfer", "--ser-ymax", "0.0001", success=False)
        assert "would hide" in failure.stderr
        print("PASS: inconsistent rates, missing requested scopes and hidden error bars rejected")

        try:
            from scipy.stats import t
        except ImportError:
            print("SKIP: optional CI95 check needs scipy")
        else:
            run(source, root/"ci95", "--plots", "serfer", "--metrics", "FER_per_variant", "--errorbar", "ci95")
            ci = read(root/"ci95"/"plot_summary.tsv")[0]
            mean = (3+2.5)/2
            half = float(t.ppf(.975, 1))*(.5/math.sqrt(2))/math.sqrt(2)
            close(ci["interval_low_raw_pct"], mean-half)
            close(ci["interval_high_raw_pct"], mean+half)
            close(ci["interval_low_plot_pct"], max(0, mean-half))
            print("PASS: t-based CI95 and recorded raw versus clipped endpoints")
    print("All plotting integration checks passed (synthetic data only).")

if __name__ == "__main__":
    main()
