# Reproducibility verification

## Publication and data record

Article: *Wind energy potential at five sites in Bangladesh: Reanalysis comparison and effects of daily averaging*, Next Research 16 (2027), 102824. DOI [10.1016/j.nexres.2026.102824](https://doi.org/10.1016/j.nexres.2026.102824). Available online 25 December 2026.

The paper contains nine numbered main tables, five appendix tables and eleven numbered figures, one of which is a cartographic map. Study period: 2014–2023; five locations; two hourly reanalyses; 87,648 hourly records per location per reanalysis. The independently sourced BMD normals are climatological station normals, not a contemporaneous 2014–2023 station series.

## Tested on 29 December 2026

A clean copy of this minimal release was executed offline with the matching original BMD PDF supplied privately from the authors' research ZIP. The original Python program had previously been independently executed on the same private archive, providing a baseline for comparison.

| Check | Result |
|---|---|
| Archived JSON inputs | 60/60 included files, exact original SHA-256 hashes |
| Full original inputs (with local BMD PDF) | 61/61 exact original sizes and SHA-256 hashes |
| Full pipeline | Successful, exit status 0 |
| Data completeness | 10 product/site series, each 87,648 hours; zero missing and duplicate hours |
| Analytical data | 16/16 original processed files reproduced byte-for-byte |
| Original numerical outputs | 10/10 CSV files and key-numbers JSON byte-identical to baseline |
| Original table outputs | 14/14 LaTeX tables and number-macro file byte-identical to baseline |
| Original statistical figures | 10/10 PNG outputs byte-identical to baseline; corresponding 10 PDFs generated |
| Additional Section 2.7 check | Reproduced reported rounded ranges; separate CSV generated |
| Raw-data/manifest preservation | Archived files are read-only inputs; script does not rewrite them |

Tested environment: Python 3.12.16, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, Matplotlib 3.10.8 and pypdf 6.21.4. The paper describes Python 3.11; this release pins the successful independent test environment.

The equality comparisons concern the original archive and its baseline outputs, and are not claims of identical typesetting to the publisher PDF or independent validation of every scientific interpretation.

## Main published numerical results (rounded)

| Site | ERA5 100 m mean (m/s) | ERA5 power density (W/m²) | ERA5 indicative CF (%) | MERRA-2 100 m scaled indicative CF (%) |
|---|---:|---:|---:|---:|
| Rajshahi | 3.91 | 65 | 6.3 | 13.6 |
| Rangamati | 3.08 | 36 | 3.2 | 11.8 |
| Sirajganj | 3.79 | 62 | 6.0 | 12.1 |
| Sylhet | 1.89 | 9 | 0.5 | 8.6 |
| Kuakata | 4.84 | 129 | 13.5 | 13.0 |

Results agree at the reported precision with Tables 6–8. All sites are wind power class 1. The original generic turbine power-curve assumptions and site-specific shear exponents remain unchanged.

## Table mapping

| Published table | Generated file in `Tables/` |
|---|---|
| 1 | table_01_study_sites.tex |
| 2 | table_02_monthly_climatology.tex |
| 3 | table_03_monthly_weibull_shape.tex |
| 4 | table_04_seasonal.tex |
| 5 | table_05_annual.tex |
| 6 | table_06_hub_height.tex |
| 7 | table_07_capacity_factor.tex |
| 8 | table_08_source_comparison.tex |
| 9 | table_09_goodness_of_fit.tex |
| A.1 | table_A01_data_validation.tex |
| A.2 | table_A02_annual_by_year.tex |
| A.3 | table_A03_sensitivity.tex |
| A.4 | table_A04_monthly_100m.tex |
| A.5 | table_A05_bmd_normals.tex |

The generated table source may retain pre-production captions or notes; the publisher PDF is authoritative for final typesetting and captions.

## Figure mapping

| Published figure | Generated file stem in `Figures/` |
|---|---|
| 1 | Not in the supplied computational archive (study area map) |
| 2 | figure_01_monthly_climatology |
| 3 | figure_02_heatmaps |
| 4 | figure_03_shape_parameters |
| 5 | figure_05_seasonal_pdfs |
| 6 | figure_04_annual_distributions |
| 7 | figure_06_monthly_power_density |
| 8 | figure_07_interannual |
| 9 | figure_08_hub_height_capacity_factor |
| 10 | figure_09_reanalysis_monthly |
| 11 | figure_10_source_comparison |

The source numbering is intentionally preserved to avoid confusion with historical files; the table above maps it to the printed figure numbering. Each generated figure has a PDF and PNG.

Figure 1 requires the original map-generation script, BBS/OCHA [Bangladesh administrative boundary data v01 (2025)](https://data.humdata.org/dataset/cod-ab-bgd) (paper reference 41), and observed station coordinates sourced from Rashid et al., MET Report 04/2024 (paper reference 42). These cartographic source files and the map script were absent from the original archive and have not been recreated or verified here. Numerical results do not depend on the cartographic assets.

## Section 2.7: additional temporal-averaging sensitivity calculation

The supplied original pipeline did not export this computation. The release adds a separately identified calculation, reconstructed directly from the published method: average consecutive hourly ERA5 values, omit the unmatched last endpoint, refit the 10 m Weibull shape, recompute empirical power density at both heights and the 100 m generic turbine capacity factor, and compare 10 m correlations with the MERRA-2 series using both possible timestamp alignments for the hourly average and plus/minus one-hour shifts.

Output: `Results/temporal_averaging_sensitivity.csv`.

| Sensitivity metric | Reproduced rounded range or bound |
|---|---:|
| Increase in 10 m Weibull shape | 0.02–0.08 |
| Reduction in 10 m power density | 0.7–3.9% |
| Reduction in 100 m power density | 0.5–2.9% |
| Maximum absolute 100 m capacity-factor change | 0.10 percentage points |
| Maximum absolute hourly correlation change | 0.016 |

Averaging reduces the sample by one endpoint per site; the 10 m means change by less than 0.00002 m/s. These results match the published reported precision. This is a new, independently checked implementation of a reported calculation, not a claim that the absent original implementation was recovered.

## Release preparation and limitations

The supplied source program was adapted to use a read-only, checksum-verified offline archive rather than permitting accidental replacement of original inputs. No existing numerical analysis formulas, parameters or plotting routines were changed; a comparison against the original outputs was performed as described above. The duplicated notebook and notebook-builder, obsolete manuscript-builder, previously derived CSVs and generated results are not shipped, since the single program regenerates the analytical outputs. Original archived research files remain unmodified.

The separately sourced BMD PDF is required to generate all station-normal outputs. The permission status for republishing it and its extracted table remains unconfirmed, so neither is included. External redownload of the BMD PDF has not been tested. Co-authors should approve the release and code licensing; see the data rights notice. The explicit code provenance note reflects reported AI assistance; model details must be confirmed with the authors.
