#!/usr/bin/env python3
"""Verify targeted RT-qPCR and immunoblot measurements, generate Supplementary Data S10,
and run linear- versus log2-scale Dunnett sensitivity checks on Fig. 5C inhibitor RT-qPCR.

Usage:
  1. From GraphPad Prism project files (Figure_2.prism and Figure_3.prism):
       python audit_panels.py --prism-dir /path/to/prism --si-dir ../../03_Supplementary_Information --out-s10 /path/to/Supplementary_Data_S10.csv

  2. From Supplementary Data CSV files only (no Prism binaries required):
       python audit_panels.py --from-csv --si-dir ../../03_Supplementary_Information
"""
import argparse
import csv
import io
import json
import math
import zipfile
from pathlib import Path
from statistics import geometric_mean, mean, stdev

import numpy as np
from scipy.stats import dunnett, f_oneway, ttest_ind


FIG2C_TUBULIN_TABLES = {"WB-KLK4", "WB-MMP20"}


def read_csv(path: Path):
    with path.open(encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def reference_for(panel: str, source_table: str) -> str:
    if panel == "2A":
        return "Gapdh"
    if panel == "2C" and source_table in FIG2C_TUBULIN_TABLES:
        return "α-tubulin"
    return "GAPDH"


def inference_status_for(signal: str) -> str:
    if signal == "p-SMAD2/3":
        return "Excluded from quantitative inference (unresolved band identity; uncropped scan preserved in Supplementary Fig. S8B)"
    if signal == "anti-KLK4 band":
        return "Antibody-reactive signal; molecular identity unconfirmed"
    return "Retained"


def run_log2_sensitivity(si_dir: Path):
    """Compare linear-scale versus log2-scale one-way ANOVA / two-sided Dunnett tests for Fig. 5C RT-qPCR."""
    s1 = read_csv(si_dir / "Supplementary_Data_S1.csv")
    s2 = read_csv(si_dir / "Supplementary_Data_S2.csv")
    qpcr_tables = list(dict.fromkeys(r["source_table"] for r in s1 if r["assay"] == "qPCR"))
    crossings = []
    u0126_summary = []
    for tbl in qpcr_tables:
        subset = [r for r in s1 if r["source_table"] == tbl]
        groups = list(dict.fromkeys(r["source_group"] for r in subset))
        assert len(groups) == 5 and groups[0] == "DMSO vehicle"
        vals_lin = [[float(r["normalized_value"]) for r in subset if r["source_group"] == g] for g in groups]
        vals_log = [[math.log2(v) for v in g] for g in vals_lin]
        rng_lin = np.random.default_rng(20261218)
        rng_log = np.random.default_rng(20261218)
        res_lin = dunnett(*vals_lin[1:], control=vals_lin[0], alternative="two-sided", random_state=rng_lin)
        res_log = dunnett(*vals_log[1:], control=vals_log[0], alternative="two-sided", random_state=rng_log)
        for idx, trt in enumerate(groups[1:]):
            rec_s2, = [r for r in s2 if r["source_table"] == tbl and r["treatment"] == trt]
            p_lin = float(res_lin.pvalue[idx])
            p_log = float(res_log.pvalue[idx])
            # Cross-check linear Dunnett against tabulated Supplementary Data S2 (within QMC tolerance)
            assert math.isclose(p_lin, float(rec_s2["dunnett_adjusted_P"]), rel_tol=5e-2, abs_tol=5e-4), (tbl, trt, p_lin, rec_s2["dunnett_adjusted_P"])
            if (p_lin < 0.05) != (p_log < 0.05):
                crossings.append((tbl.replace("qPCR-", ""), trt, p_lin, p_log))
            if "U0126" in trt:
                u0126_summary.append((tbl.replace("qPCR-", ""), mean(vals_lin[idx + 1]) / mean(vals_lin[0]), p_lin, p_log))
    print(f"Fig. 5C RT-qPCR linear vs log2 Dunnett sensitivity ({len(qpcr_tables)*4} comparisons):")
    print(f"  Threshold crossings at P = 0.05 ({len(crossings)}):")
    for gene, trt, pl, plog in crossings:
        print(f"    {gene:6s} | {trt:36s} | linear P={pl:.4g} | log2 P={plog:.4g}")
    print("  U0126 summary (all 8 transcripts):")
    for gene, ratio, pl, plog in u0126_summary:
        print(f"    {gene:6s} | ratio={ratio:.3f}x | linear P={pl:.4g} | log2 P={plog:.4g}")
    return crossings


def verify_from_csv(si_dir: Path):
    s10 = read_csv(si_dir / "Supplementary_Data_S10.csv")
    s1 = read_csv(si_dir / "Supplementary_Data_S1.csv")
    s2 = read_csv(si_dir / "Supplementary_Data_S2.csv")
    assert len(s10) == 15, f"Expected 15 genotype rows in Data S10, found {len(s10)}"
    for r in s10:
        a = [float(r[f"CON_{j}"]) for j in (1, 2, 3)]
        b = [float(r[f"dcKO_{j}"]) for j in (1, 2, 3)]
        t = ttest_ind(b, a, equal_var=True)
        assert math.isclose(float(r["mean_ratio"]), mean(b) / mean(a), rel_tol=1e-9)
        assert math.isclose(float(r["two_sided_P"]), t.pvalue, rel_tol=1e-9)
        exp_ref = reference_for(r["panel"], r["source_table"])
        assert r["reference"] == exp_ref, (r["panel"], r["source_table"], r["reference"], exp_ref)
    assert len(s1) == 195 and len(s2) == 52
    for tbl in dict.fromkeys(r["source_table"] for r in s1):
        subset = [r for r in s1 if r["source_table"] == tbl]
        groups = list(dict.fromkeys(r["source_group"] for r in subset))
        vals = [[float(r["normalized_value"]) for r in subset if r["source_group"] == g] for g in groups]
        f_stat, p_val = f_oneway(*vals)
        for j, g in enumerate(groups[1:], start=1):
            rec, = [r for r in s2 if r["source_table"] == tbl and r["treatment"] == g]
            assert math.isclose(float(rec["anova_F"]), f_stat, rel_tol=1e-9)
            assert math.isclose(float(rec["anova_P"]), p_val, rel_tol=1e-9)
            assert math.isclose(float(rec["mean_ratio"]), mean(vals[j]) / mean(vals[0]), rel_tol=1e-9)
    print("CSV verification passed: 15 genotype comparisons (90 values) + 52 inhibitor contrasts (195 values) = 285 values.")
    run_log2_sensitivity(si_dir)


def export_from_prism(prism_dir: Path, si_dir: Path, out_s10: Path):
    data = {}
    files = {}
    for index in (2, 3):
        p = prism_dir / f"Figure_{index}.prism"
        with zipfile.ZipFile(p) as zf:
            for s in zf.namelist():
                if "data/sheets/" not in s or not s.endswith("sheet.json"):
                    continue
                x = json.loads(zf.read(s))
                k = x["title"]
                if ":" in k:
                    continue
                t = zf.read("data/tables/" + x["table"]["uid"] + "/data.csv").decode()
                vals = [list(map(float, r)) for r in csv.reader(io.StringIO(t)) if r]
                assert len(vals) == 3
                data[index, k] = list(map(list, zip(*vals)))
                files[index, k] = p.name

    rows = []
    specs = [
        ("2A", 2, ["qPCR-" + g for g in "Smad4 Amelx Ambn Amtn Enam Mmp20 Klk4 Tuft1".split()]),
        ("2C", 2, ["WB-" + g for g in "AMBN KLK4 AMELX MMP20".split()]),
        ("5B", 3, ["p-p38", "p-SMAD2/3", "p-SMAD1/5/9"]),
    ]
    for pn, idx, keys in specs:
        for k in keys:
            a, b = data[idx, k]
            t = ttest_ind(b, a, equal_var=True)
            sig = k.replace("qPCR-", "").replace("WB-", "").replace("KLK4", "anti-KLK4 band")
            row = {
                "panel": pn,
                "source_file": files[idx, k],
                "source_table": k,
                "signal": sig,
                "reference": reference_for(pn, k),
                "inference_status": inference_status_for(sig),
            }
            for label, v in [("CON", a), ("dcKO", b)]:
                for j, c in enumerate(v):
                    row[f"{label}_{j + 1}"] = c
                row[f"{label}_mean"] = mean(v)
                row[f"{label}_sd"] = stdev(v)
                row[f"{label}_geometric_mean"] = geometric_mean(v)
            row.update(
                mean_ratio=mean(b) / mean(a),
                t_statistic=t.statistic,
                df=4,
                two_sided_P=t.pvalue,
            )
            rows.append(row)
            print(pn, k, row["reference"], *[format(v, ".6g") for v in (geometric_mean(a), mean(b) / mean(a), t.pvalue)])

    s1 = read_csv(si_dir / "Supplementary_Data_S1.csv")
    s2 = read_csv(si_dir / "Supplementary_Data_S2.csv")
    count = 0
    tests = 0
    for (idx, k), a in data.items():
        if len(a) == 2:
            continue
        subset = [r for r in s1 if r["source_table"] == k]
        groups = list(dict.fromkeys(r["source_group"] for r in subset))
        assert len(a) == len(groups) == 5 and groups[0] == "DMSO vehicle"
        for j, g in enumerate(groups):
            rec = [float(r["normalized_value"]) for r in subset if r["source_group"] == g]
            assert a[j] == rec, (k, j, a[j], rec)
            count += len(rec)
            if j:
                rec_s2, = [r for r in s2 if r["source_table"] == k and r["treatment"] == g]
                f_stat, p_val = f_oneway(*a)
                for key, val in [
                    ("anova_F", f_stat),
                    ("anova_P", p_val),
                    ("mean_ratio", mean(a[j]) / mean(a[0])),
                    ("sd_treatment", stdev(a[j])),
                    ("mean_control", mean(a[0])),
                ]:
                    assert math.isclose(float(rec_s2[key]), val, rel_tol=1e-9), (k, key, rec_s2[key], val)
                tests += 1
    assert (count, tests, len(rows)) == (195, 52, 15)
    with out_s10.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote verified {len(rows)}-row {out_s10.name} and reconciled 195 inhibitor values / 52 tests.")
    run_log2_sensitivity(si_dir)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--from-csv", action="store_true", help="Verify directly from Supplementary Data S1, S2 and S10 CSV files")
    ap.add_argument("--prism-dir", type=Path, help="Directory containing Figure_2.prism and Figure_3.prism")
    ap.add_argument("--si-dir", type=Path, required=True, help="Directory containing Supplementary Data CSV files")
    ap.add_argument("--out-s10", type=Path, help="Output path for Supplementary_Data_S10.csv (Prism mode)")
    args = ap.parse_args()
    if args.from_csv:
        verify_from_csv(args.si_dir)
    else:
        if not args.prism_dir or not args.out_s10:
            ap.error("--prism-dir and --out-s10 are required unless --from-csv is set")
        export_from_prism(args.prism_dir, args.si_dir, args.out_s10)
