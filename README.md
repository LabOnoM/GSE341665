# Analysis Code — Epithelial *Smad4* Deficiency in Murine Dental Epithelium

**Manuscript:** *Epithelial Smad4 deficiency is associated with enamel defects and reduced expression of genes involved in ameloblast differentiation*  
**Code repository:** <https://github.com/LabOnoM/GSE341665> (release `v2.0.0`)  
**Archival deposit (data objects and versioned code):** <https://doi.org/10.5281/zenodo.21637766>  
**Sequencing data:** NCBI GEO [GSE341665](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE341665)  
**Interactive analysis report:** <http://smad4kotooth.bs-gou.com/>

---

## Repository Layout

- `Primary_analysis/` — Downstream RNA-seq gene-program tests (ROAST via `limma-voom`), single-cell deconvolution against GSE146855, PanelApp amelogenesis imperfecta (AI) enrichment, *Smad4* locus-level exon-inclusion checks, and genome-wide sensitivity models omitting the unwanted-variation factor (*W*₁).
- `External_comparisons/` — Pre-specified public-dataset cross-checks across six GEO cohorts and two postnatal molar atlases (reproducing Supplementary Note S1, Table S5, and Data S9).
- `audit_panels.py` — Independent verification of all 90 genotype measurements (15 two-sided unpaired *t*-tests; Supplementary Data S10), all 195 inhibitor measurements (52 one-way ANOVA / two-sided Dunnett tests; Supplementary Data S1 and S2), and linear- versus log₂-scale sensitivity checks on Fig. 5C RT-qPCR.
- `plot_measurements_raw_wb.py` — Rebuilds main Figures 2 and 5 from uncropped 688 × 552 grayscale immunoblot scans (cropped at 1:1 native aspect ratio without resampling or post-export intensity adjustment) and Supplementary Data S1, S2, and S10.
- `export_displays.py` — Rebuilds main computational display PDFs with colorblind-safe high-contrast palettes and embedded vector fonts.

---

## 1. Primary Transcriptomic Analyses (`Primary_analysis/`)

Primary downstream analyses begin from the archived gene-level DESeq2 objects, count matrices, and TPM tables distributed in the Zenodo archive (`10.5281/zenodo.21637766`). They do not rerun raw FASTQ alignment or refit the original DESeq2 model.

Use the R and Python environments specified in `Primary_analysis/ENVIRONMENT.md` and `Primary_analysis/environment/program-packages.tsv`, then run:

```bash
python Primary_analysis/reproduce.py \
  --mode manuscript \
  --data-root /path/to/extracted_inputs \
  --work-dir /path/to/empty_work_dir \
  --destination /path/to/empty_output_dir
```

### Genome-Wide Genotype-Only Sensitivity & Non-Overlapping AI-Panel Check

Requires R ≥ 4.3 with `DESeq2`, `edgeR`, `limma`, and `readxl`:

```bash
Rscript --vanilla Primary_analysis/run_w1_and_ai_sensitivity.R \
  /path/to/DESeq2_Processing.Rdata \
  /path/to/Supplementary_Data_S3.xlsx \
  /path/to/Supplementary_Data_S4.csv \
  /path/to/Supplementary_Data_S11_W1_sensitivity.csv
```

This script reproduces all 12 columns of `Supplementary_Data_S11_W1_sensitivity.csv` (15,803 genes), verifying:
- Genome-wide log₂ fold-change correlations between the primary RUVSeq *W*₁-adjusted DESeq2 model and genotype-only refits omitting *W*₁ (`edgeR`: *r* = 0.9839; `limma-voom`: *r* = 0.9732);
- 100% directional agreement across all 563 genes meeting both primary thresholds (`adjusted P < 0.05` and `|log₂ fold change| > 1`; 559/563 in `edgeR` and 530/563 in `limma-voom` retaining `FDR < 0.05`);
- Directional downregulation enrichment in the 23 PanelApp human AI genes that do not overlap the curated ameloblast differentiation set (`DESeq2`: 10 down, 2 up, OR = 5.11, one-sided *P* = 0.0177; `edgeR`: OR = 3.85, *P* = 0.0211; `limma-voom`: OR = 3.59, *P* = 0.0317).

---

## 2. Targeted RT-qPCR & Immunoblot Verification (`audit_panels.py`)

Requires Python ≥ 3.10 with `scipy` and `numpy`.

**Directly from Supplementary Data CSVs (no proprietary software required):**

```bash
python audit_panels.py --from-csv --si-dir /path/to/Supplementary_Information
```

**Directly from GraphPad Prism source projects (`Figure_2.prism` and `Figure_3.prism`):**

```bash
python audit_panels.py \
  --prism-dir /path/to/prism_files \
  --si-dir /path/to/Supplementary_Information \
  --out-s10 /path/to/Supplementary_Data_S10.csv
```

Both modes verify all 285 normalized measurements, confirm panel-specific loading controls (`AMBN` and `AMELX` normalized to `GAPDH`; `MMP20` and `anti-KLK4` in Fig. 2C and all five targets in Fig. 5E normalized to `α-tubulin`; `phospho-p38` and `phospho-SMAD1/5/9` normalized to `GAPDH`), and run linear- versus log₂-scale Dunnett sensitivity tests across all 32 Fig. 5C inhibitor RT-qPCR comparisons.

---

## 3. Public-Dataset Cross-Checks (`External_comparisons/`)

Requires R ≥ 4.3 with `limma`, `edgeR`, `statmod`, and `jsonlite`, plus Python ≥ 3.10:

```bash
cd External_comparisons
Rscript --vanilla derive_ifn_set.R
python rerun.py
Rscript --vanilla check_classifications.R /path/to/Supplementary_Table_S5.csv
```

This verifies all 35 external gene-set comparisons (5 supports, 5 contradicts, 25 inconclusive) under both the primary and symmetric decision rules and checks all 92 reference gene-set rows.

---

## 4. Figure Assembly (`plot_measurements_raw_wb.py`)

Requires Python ≥ 3.10 with `PyMuPDF`, `Pillow`, `numpy`, and Liberation Sans fonts:

```bash
python plot_measurements_raw_wb.py \
  --wb-dir /path/to/grayscale_wb_pngs \
  --si-dir /path/to/Supplementary_Information \
  --out-figs /path/to/output_figures \
  --out-checks /path/to/Measurement_display_checks.json
```

Phospho-SMAD2/3 is omitted from main Fig. 5A,B due to unresolved band identity (~42 kDa vs 55–60 kDa); the uncropped blot scan is retained in Supplementary Fig. S8B.

---

## License

Code is distributed under the MIT License (`Primary_analysis/LICENSE`).
