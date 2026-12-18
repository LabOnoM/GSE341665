#!/usr/bin/env python3
"""Rebuild main Figures 2 and 5 directly from uncropped 688x552 grayscale immunoblot
scans and tabulated Supplementary Data S1, S2 and S10.

Every blot strip is cropped at true 1:1 native aspect ratio without resampling or
post-export brightness/contrast adjustment. Phospho-SMAD2/3 is omitted from Fig. 5A,B
because band identity (~42 kDa vs 55-60 kDa) is unresolved; its uncropped scan is
preserved in Supplementary Fig. S8B.

Usage:
    python plot_measurements_raw_wb.py \
        --wb-dir /path/to/grayscale_wb_pngs \
        --si-dir ../../03_Supplementary_Information \
        --out-figs ../../02_Figures \
        --out-checks ./Measurement_display_checks.json
"""
import argparse
import csv
import hashlib
import json
import os
import statistics as st
import tempfile
from pathlib import Path

import numpy as np
import pymupdf as fitz
from PIL import Image


def load_csv(path: Path):
    with path.open(encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


# Each entry: (display_label, primary_filename, fallback_legacy_filename, crop_box_px)
CROP_SPECS = {
    "Fig2B": [
        ("AMBN",      "Fig2B_AMBN.png",        "Figure2B-AMBN.png",       (308, 78, 463, 108)),
        ("AMELX",     "Fig2B_AMELX.png",       "Figure2B-AMELX.png",      (302, 163, 435, 188)),
        ("anti-KLK4", "Fig2B_anti_KLK4.png",   "Figure2B-KLK4.png",       (267, 138, 437, 167)),
        ("MMP20",     "Fig2B_MMP20.png",       "Figure2B-MMP20.png",      (273, 136, 437, 166)),
        ("GAPDH",     "Fig2B_GAPDH.png",       "Figure2B-GAPDH.png",      (309, 124, 461, 155)),
    ],
    "Fig5A": [
        ("p-p38",       "Fig5A_p_p38.png",       "Figure3A-p38.png",       (293, 120, 448, 150)),
        ("p-SMAD1/5/9", "Fig5A_p_SMAD159.png",   "Figure3A-p-smad159.png", (330, 164, 468, 188)),
        ("GAPDH",       "Fig5A_GAPDH.png",       "Figure3A-GAPDH.png",     (520, 197, 658, 223)),
    ],
    "Fig5D": [
        ("MMP20",     "Fig5D_MMP20.png",       "Figure3D-MMP20.png", (175, 319, 514, 349)),
        ("anti-KLK4", "Fig5D_anti_KLK4.png",   "Figure3D-KLK4.png",  (166, 266, 522, 302)),
        ("SMAD4",     "Fig5D_SMAD4.png",       "Figure3D-SMAD4.png", (185, 97, 511, 131)),
        ("AMELX",     "Fig5D_AMELX.png",       "Figure3D-AMELX.png", (208, 250, 542, 284)),
        ("AMBN",      "Fig5D_AMBN.png",        "Figure3D-AMBN.png",  (202, 184, 548, 222)),
        ("α-Tubulin", "Fig5D_alpha_Tubulin.png", "Figure3D-GAPDH.png", (173, 158, 519, 200)),
    ],
}


def resolve_wb_file(wb_dir: Path, primary: str, fallback: str) -> Path:
    for name in (primary, fallback):
        p = wb_dir / name
        if p.exists():
            return p
    raise FileNotFoundError(f"Missing uncropped blot scan in {wb_dir}: tried {primary} and {fallback}")


def build_all(args):
    wb = Path(args.wb_dir)
    si_dir = Path(args.si_dir)
    out_figs = Path(args.out_figs)
    out_figs.mkdir(parents=True, exist_ok=True)
    font_base = Path(args.font_dir)

    d_rows = load_csv(si_dir / "Supplementary_Data_S10.csv")
    m_rows = load_csv(si_dir / "Supplementary_Data_S1.csv")
    t_rows = load_csv(si_dir / "Supplementary_Data_S2.csv")

    fonts = {k: fitz.Font(fontfile=str(font_base / f"LiberationSans-{k}.ttf")) for k in ("Bold", "Regular", "Italic")}
    black = (0.077, 0.129, 0.156)
    ink = (0.12, 0.17, 0.21)
    soft = (0.35, 0.40, 0.44)
    line_col = (0.67, 0.72, 0.75)
    pale = (0.90, 0.92, 0.93)
    blue = (0.00, 0.26, 0.44)
    red = (0.78, 0.31, 0.035)
    rec = {
        "native_export": "688x552 Tanon 5200 8-bit grayscale (unresampled, 1:1 native aspect ratio)",
        "excluded_quantitative_targets": ["Fig5A/B p-SMAD2/3 (unresolved ~42 kDa vs 55-60 kDa band identity; scan preserved in Fig. S8B)"],
        "strips": {},
    }

    with tempfile.TemporaryDirectory() as tmpd:
        tmp_dir = Path(tmpd)
        state = {"doc": None, "page": None, "n": 0}

        def begin(w, h):
            state["doc"] = fitz.open()
            state["page"] = state["doc"].new_page(width=w, height=h)
            for k, v in fonts.items():
                state["page"].insert_font(fontname="LS" + k, fontbuffer=v.buffer)

        def text(x, y, t, size=8.5, style="Regular", align=0, c=black):
            width = fonts[style].text_length(t, fontsize=size)
            state["page"].insert_text(fitz.Point(x - width * align, y), t, fontsize=size, fontname="LS" + style, color=c)

        def bar(x, y, a, b, c=line_col, w=0.65):
            state["page"].draw_line((x, y), (a, b), color=c, width=w)

        def title(x, y, mark, subtitle):
            text(x, y, mark, 11.8, "Bold")
            text(x + 16, y, subtitle, 10, "Bold")

        def finish(n):
            state["doc"].subset_fonts()
            state["doc"].save(out_figs / f"Figure_{n}.pdf", garbage=4, deflate=True, clean=True)
            state["doc"].close()

        def place_native_blot_stack(panel_key, x, y, w, gap, names):
            specs = CROP_SPECS[panel_key]
            for j, cname in enumerate(names):
                text(x + (j + 0.5) * w / len(names), y - 4, cname, 8.3, "Bold", 0.5)
            sy = y
            for idx, (lbl, primary_fn, fallback_fn, box) in enumerate(specs):
                src_path = resolve_wb_file(wb, primary_fn, fallback_fn)
                with Image.open(src_path) as im:
                    crop = im.crop(box).convert("L")
                raw_sha = hashlib.sha256(np.array(crop, dtype=np.uint8).tobytes()).hexdigest()
                tmp_png = tmp_dir / f"{panel_key}_{idx}.png"
                crop.save(tmp_png, compress_level=6)
                strip_h = w * (crop.height / crop.width)
                rect = fitz.Rect(x, sy, x + w, sy + strip_h)
                state["page"].insert_image(rect, filename=str(tmp_png), keep_proportion=True)
                state["page"].draw_rect(rect, color=black, width=0.75)
                text(x - 4, sy + strip_h * 0.5 + 2.8, lbl, 8.1, "Regular", 1)
                dpi_x = crop.width / (w / 72.0)
                dpi_y = crop.height / (strip_h / 72.0)
                assert abs(dpi_x - dpi_y) < 0.05, (lbl, dpi_x, dpi_y)
                rec["strips"][f"{panel_key}_{lbl}"] = {
                    "source_file": primary_fn,
                    "crop_box_px": list(box),
                    "native_px_wh": [crop.width, crop.height],
                    "placed_pt_wh": [round(w, 2), round(strip_h, 2)],
                    "effective_dpi_x": round(dpi_x, 1),
                    "effective_dpi_y": round(dpi_y, 1),
                    "aspect_distortion_pct": 0.0,
                    "cropped_uint8_sha256": raw_sha,
                }
                sy += strip_h + gap
            return sy

        def fmt(v):
            val = float(v)
            return "< 0.0001" if val < 0.0001 else "= " + format(val, ".4f")

        def chart(x, y, w, height, label, groups, prob, lim, italic):
            drug = len(groups) == 5
            left = x + 16
            right = x + w - 5
            bot = y + height
            top = y + 26
            middle = (left + right) / 2
            text(middle, y + 8, label, 9.2, "Italic" if italic else "Bold", 0.5)
            if not drug:
                text(middle, y + 19, "P " + fmt(prob), 8, "Regular", 0.5, soft)
            scaled = lambda v: bot - (bot - top) * v / lim
            for a in [0, lim / 2, lim]:
                xx = scaled(a)
                text(left - 3, xx + 2.5, format(a, "g"), 7.5, "Regular", 1, soft)
                bar(left, xx, right, xx, pale if a else line_col, 0.52)
            bar(left, top, left, bot, line_col, 0.57)
            for j, gg in enumerate(groups):
                vals = list(map(float, gg))
                m = st.mean(vals)
                sd = st.stdev(vals)
                assert len(vals) == 3
                state["n"] += 3
                u = left + (right - left) * (j + 0.5) / len(groups)
                clr = blue if j == 0 else red
                high = scaled(m + sd)
                low = scaled(m - sd)
                for v in [high, low]:
                    bar(u - 2.8, v, u + 2.8, v, black, 0.7)
                bar(u, high, u, low, black, 0.65)
                for idx, val in enumerate(vals):
                    v = scaled(val)
                    xx = u + (idx - 1) * (3.15 if drug else 4.4)
                    if j == 0:
                        state["page"].draw_circle((xx, v), 1.65, color=(1, 1, 1), fill=clr, width=0.25)
                    else:
                        state["page"].draw_rect((xx - 1.45, v - 1.45, xx + 1.45, v + 1.45), color=(1, 1, 1), fill=clr, width=0.25)
                bar(u - 5.6, scaled(m), u + 5.6, scaled(m), black, 0.95)
                text(u, bot + 10, (["V", "1", "2", "3", "4"] if drug else ["CON", "dcKO"])[j], 8, "Regular", 0.5)
                if drug and j > 0:
                    text(u, top - 4, prob[j - 1], 7.5, "Bold" if prob[j - 1] != "ns" else "Regular", 0.5, ink)

        def geno(pn, x, y, w, h, cols, step, exclude_signals=()):
            rows = [r for r in d_rows if r["panel"] == pn and r["signal"] not in exclude_signals]
            for j, q in enumerate(rows):
                a = [[q[h1 + "_" + str(k)] for k in range(1, 4)] for h1 in ["CON", "dcKO"]]
                chart(x + (j % cols) * w, y + j // cols * step, w, h, q["signal"].replace(" band", ""), a, q["two_sided_P"], 1.5, pn == "2A")

        def treat(assay, x, y, w, h, cols, step, genes):
            for j, g in enumerate(genes):
                s = [r for r in m_rows if r["assay"] == assay and r["target"] == g.upper()]
                order = list(dict.fromkeys(r["source_group"] for r in s))
                groups = [[r["normalized_value"] for r in s if r["source_group"] == k] for k in order]
                tests = [r for r in t_rows if r["assay"] == assay and r["target"] == g.upper()]
                prob = [r["significance"] for r in tests]
                bounds = {"Mmp20": 10, "Amelx": 4, "Klk4": 4}
                chart(x + (j % cols) * w, y + j // cols * step, w, h, "anti-KLK4" if g == "KLK4" else g, groups, prob, bounds.get(g, 2 if assay == "qPCR" else 1.5), assay == "qPCR")

        # Main Figure 2 (174.3 x 160.5 mm)
        begin(494, 455)
        title(7, 15, "A", "Relative RNA abundance")
        text(485, 15, "RT-qPCR", 8.5, "Regular", 1, soft)
        geno("2A", 5, 27, 121, 90, 4, 116)
        bar(8, 260, 485, 260)
        title(7, 280, "B", "Immunoblots")
        place_native_blot_stack("Fig2B", 69, 300, 102, 3.5, ["CON", "dcKO"])
        title(192, 280, "C", "Relative band signal")
        text(485, 280, "GAPDH / α-tubulin normalized", 8.0, "Regular", 1, soft)
        geno("2C", 188, 288, 75, 107, 4, 125)
        text(10, 429, "Each point represents one biological sample. Horizontal bars show means and whiskers show ± SD.", 8.2)
        text(10, 444, "AMBN and AMELX normalized to GAPDH; MMP20 and anti-KLK4 normalized to α-tubulin. Anti-KLK4 band identity unconfirmed.", 7.4)
        finish(2)

        # Main Figure 5 (174.3 x 224.4 mm <= 225 mm journal print-box ceiling; zero font shrinkage, 1:1 native blot geometry)
        begin(494, 636)
        title(7, 14, "A", "Immunoblots")
        place_native_blot_stack("Fig5A", 70, 38, 92, 4.0, ["CON", "dcKO"])
        title(192, 14, "B", "Relative band signal")
        text(486, 14, "Normalized to GAPDH", 8.5, "Regular", 1, soft)
        geno("5B", 205, 21, 130, 74, 2, 0, exclude_signals=("p-SMAD2/3",))
        bar(8, 112, 486, 112)
        title(7, 128, "C", "Relative RNA abundance in mutant cultures")
        text(486, 128, "RT-qPCR", 8.5, "Regular", 1, soft)
        treat("qPCR", 4, 140, 121, 74, 4, 94, "Ambn Amelx Amtn Enam Klk4 Mmp20 Odam Smad4".split())
        bar(8, 333, 486, 333)
        title(7, 349, "D", "Immunoblots from mutant cultures")
        place_native_blot_stack("Fig5D", 65, 366, 134, 4.0, ["1", "2", "3", "4", "V"])
        text(226, 349, "Treatment key for C, D and E", 9.6, "Bold")
        for j, (k, t, a) in enumerate([
            ("V", "DMSO", "Vehicle"),
            ("1", "SB203580", "p38α/β"),
            ("2", "Dorsomorphin", "BMP type I receptors"),
            ("3", "SB525334", "TGF-β type I receptor"),
            ("4", "U0126", "MEK1/2"),
        ]):
            yy = 368 + j * 16.5
            text(228, yy, k, 9, "Bold", 0, blue if j == 0 else red)
            text(248, yy, t, 9, "Bold")
            text(345, yy, a, 9)
        text(226, 456, "Vehicle appears last in D and first in C and E.", 8.3)
        text(226, 470, "Anti-KLK4 band identity is unconfirmed.", 8.3)
        bar(8, 487, 486, 487)
        title(7, 503, "E", "Relative band signal in mutant cultures")
        text(486, 503, "Normalized to α-tubulin", 8.5, "Regular", 1, soft)
        treat("immunoblot", 3, 514, 97, 73, 5, 0, "MMP20 KLK4 AMBN SMAD4 AMELX".split())
        text(9, 616, "Points show individual biological samples (bars: mean ± SD). In C and E, each inhibitor is compared against DMSO vehicle.", 8.1)
        text(9, 629, "Dunnett-adjusted P     ns ≥ 0.05      * < 0.05      ** < 0.01      *** < 0.001      **** < 0.0001", 8.1)
        rec["tabulated_measurements_plotted"] = state["n"]
        rec["figure_dimensions_mm"] = {
            "Figure_2": [round(494 * 25.4 / 72, 1), round(455 * 25.4 / 72, 1)],
            "Figure_5": [round(494 * 25.4 / 72, 1), round(636 * 25.4 / 72, 1)],
        }
        finish(5)
        Path(args.out_checks).write_text(json.dumps(rec, indent=2))
        print(f"Rebuilt Figure_2.pdf (174.3 x 160.5 mm) and Figure_5.pdf (174.3 x 224.4 mm); plotted {state['n']} measurements.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--wb-dir", required=True, help="Directory of uncropped grayscale blot PNGs")
    ap.add_argument("--si-dir", required=True, help="Directory containing Supplementary Data S1, S2 and S10")
    ap.add_argument("--out-figs", required=True, help="Output directory for Figure_2.pdf and Figure_5.pdf")
    ap.add_argument("--out-checks", required=True, help="Output JSON path for geometry and hash checks")
    ap.add_argument("--font-dir", default=os.environ.get("FONT_DIR", "/usr/share/fonts/truetype/liberation2"))
    build_all(ap.parse_args())
