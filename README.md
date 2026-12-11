Markdown# Spatial-Temporal Documentation and Verification Priorities for *Aniba perutilis*

Reproducible R workflow for screening, deduplicating, scoring, and mapping GBIF occurrence records of *Aniba perutilis* across western South America (Colombia, Ecuador, Peru, and Bolivia).

---

## Repository Structure

```text
.
├── R/
│   ├── common.R      # Core shared functions (projections, grid indexing, scoring, metrics)
│   ├── analysis.R    # Main data screening, consolidation, sensitivity tests, and exports
│   ├── check.R       # Automated validation and assertion suite for generated outputs
│   ├── example.R     # Standalone synthetic teaching example for the scoring index
│   └── figures.R     # Publication-grade 600 DPI TIFF figure and map generation
├── data/             # Generated public summary tables (created automatically)
└── figures/          # Generated high-resolution TIFF figures (created automatically)
RequirementsR (tested on R $\ge$ 4.3; core pipeline relies strictly on Base R).Optional R packages (required only for plotting in R/figures.R):ragg (600 DPI LZW-compressed .TIFF export)sf (vector coastline handling)rnaturalearthdata (country boundary polygons)Install optional plotting dependencies via:Rinstall.packages(c("ragg", "sf", "rnaturalearthdata"))
Input DataThe main script expects the unmodified GBIF SIMPLE_CSV (tab-separated) occurrence download for Aniba perutilis (July 2026 snapshot: 1,570 raw records across 74 datasets).UsageRun all commands from the archive root directory.1. Run the Main Analysis & Generate FiguresSupply the path to the raw GBIF TSV file as the first command-line argument. Optionally, pass a second directory path to export private crosswalks and masked expert-review tables (which are excluded from public outputs by default):Bash# Standard public run (outputs to data/ and figures/)
Rscript R/analysis.R path/to/gbif_aniba_perutilis.tsv

# Include private crosswalks and review tables in a separate folder
Rscript R/analysis.R path/to/gbif_aniba_perutilis.tsv private_outputs/
To run the data processing without generating figures, set ANIBA_PLOT=no:BashANIBA_PLOT=no Rscript R/analysis.R path/to/gbif_aniba_perutilis.tsv
2. Run Automated Integrity ChecksVerify aggregate counts, score replay consistency, sensitivity overlap metrics, and country-level omissions against data/:BashRscript R/check.R
3. Run the Synthetic Example or Figures StandaloneBash# Demonstrate the grid scoring index on synthetic records (no real localities used)
Rscript R/example.R

# Regenerate non-map figures from existing CSVs in data/
Rscript R/figures.R
Methodology OverviewSpatial & Quality Screening (analysis.R): Filters 1,570 raw GBIF records down to 1,447 eligible records by removing occurrences lacking valid coordinates ($n = 99$) or exceeding 10 km coordinate uncertainty ($n = 24$).Event Consolidation (analysis.R, common.R): Deduplicates rows sharing rounded coordinates (5 decimal places), event date, collector (recordedBy), and collection number (recordNumber), yielding 946 operational representative records.Equal-Area Gridding & Anonymization: Projects coordinates using a Lambert azimuthal equal-area projection centered at $4^\circ\text{N}, 74^\circ\text{W}$ and assigns records to 50 km $\times$ 50 km cells (59 occupied cells; 58 dated). Grid coordinates are replaced by fixed, shuffled opaque identifiers (AP001–AP059) using a locked PRNG seed (39121) so raw locality coordinates are never written to public CSV files.Verification Priority Index (score() in common.R): Evaluates each dated cell across five normalized $[0, 1]$ dimensions—recency ($R$), sample size ($S$), institutional diversity ($N$), metadata completeness ($M$), and temporal span ($T$)—classifying cells into priority tiers A through E (plus U for undated cells).Sensitivity & Robustness Audits: Evaluates alternative deduplication rules, weighting schemes, cutoff years (2000–2020), shifted/finer grids (25 km and 10 km), and leave-one-country-out omissions (CO, EC, PE, BO).Generated Outputsdata/ (Public CSVs): cells.csv, index_tests.csv, correlations.csv, flow.csv, coverage.csv, annual.csv, periods.csv, grids.csv, grid_periods.csv, processing.csv, cell_scenarios.csv, country_checks.csv, group_audit.csv, diagnostics.csv, metadata.csv, institutions.csv, flags.csv, and related summary tables.figures/ (600 DPI .TIFF):Figure_1_Record_selection.TIFF — Record filtering and unit consolidation flowchart.Figure_2_Documented_cells.TIFF — 50 km grid distribution across western South America and northern detail.Figure_3_Temporal_coverage.TIFF — Cumulative documentation (1927–2025) and pre-/post-2010 cell turnover.Figure_4_Metadata_and_institutions.TIFF — Field completeness by record type and top institutional contributors.Figure_5_Verification_priorities.TIFF — Spatial verification priority scores and top-10 review list stability.Figure_S1_Grouping_and_quality.TIFF & Figure_S2_Grid_sensitivity.TIFF — Supplementary grouping and grid-shift diagnostics.
