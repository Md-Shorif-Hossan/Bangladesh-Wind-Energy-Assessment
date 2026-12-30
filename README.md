# Wind energy potential at five sites in Bangladesh

Replication materials accompanying the published research article:

Md. Ahsan Habib, Md. Shorif Hossan, Md Mashiur Rahman, and Md. Asadujjaman Miah (2027). **Wind energy potential at five sites in Bangladesh: Reanalysis comparison and effects of daily averaging.** *Next Research*, 16, 102824.

Article DOI: [10.1016/j.nexres.2026.102824](https://doi.org/10.1016/j.nexres.2026.102824). Available online 25 December 2026.

## Data and analysis

The study compares hourly ERA5 and MERRA-2 winds at five sites (Rajshahi, Rangamati, Sirajganj, Sylhet, and Kuakata) from 1 January 2014 through 31 December 2023, with BMD published climatological normals as the observational reference. It assesses wind climatology, Weibull and Rayleigh distributions, the bias of daily averaging, wind power densities, hub-height extrapolation, turbine capacity factors and robustness across products. The main results are screening-level resource estimates rather than observations of actual turbine output.

The repository includes the original 5 September 2026 reanalysis and geocoding data snapshot, the original retrieval manifest, and a single Python program for processing, analysis and numerical exports. The original archive's redundant notebook, manuscript-packaging utilities and regenerable data/results are not needed to run this program.

## Repository contents

- `Code/Run_Wind_Energy_Analysis.py`: one program for verified data reading, preprocessing, numerical analysis, sensitivity analysis, tables and statistical figures.
- `Data/Raw/`: 5 ERA5 JSONs, 50 MERRA-2 JSONs, 5 geocoding JSONs and the original download manifest (which also records the separately sourced BMD PDF).
- `Data/Data_Dictionary.md`: field definitions and units of the generated analytical data.
- `requirements.txt`: numerical dependencies pinned to the successfully tested environment.
- `REPRODUCIBILITY.md`: verification results, output-to-paper mapping and known scope limitations.
- `DATA_LICENSE.md`: upstream data acknowledgments and rights.
- `CITATION.cff`: article citation information.

## Run the analysis

1. Clone or download the repository, open the extracted root directory, and create a Python environment (tested with Python 3.12.16). Install these packages:

   ```bash
   python -m pip install -r requirements.txt
   ```

2. Check the included data against the original SHA-256 manifest:

   ```bash
   python Code/Run_Wind_Energy_Analysis.py --verify-only
   ```

   This verifies the 60 included original JSONs. The expected BMD PDF is allowed to be absent in verify-only mode.

3. Obtain the original BMD [Normal Wind Speed (m/s)](https://live6.bmd.gov.bd/p/Normal-Wind-Speed) PDF and save it locally as `Data/Raw/bmd_normal_wind_speed.pdf`. The original direct download URL, file size and SHA-256 are recorded in `Data/Raw/download_manifest.json`. The source PDF and its extracted CSV are not redistributed because permission to republish these has not been established. If you already have the original September 2026 PDF, use that file. If the source has changed, obtain the matching archived version from the authors rather than silently using new data.

4. Run the analysis:

   ```bash
   python Code/Run_Wind_Energy_Analysis.py
   ```

   The program verifies all 61 archived inputs before analysis and makes no network requests. The original files and manifest are not altered. It creates:

   | Directory | Generated content |
   |---|---|
   | `Data/Processed/` | Ten hourly data files, daily and monthly summaries, validation data, site metadata and the locally extracted BMD table |
   | `Results/` | Annual, seasonal, comparative and other numerical results, including the Section 2.7 temporal-averaging check |
   | `Tables/` | LaTeX tables corresponding to the nine main and five appendix tables, plus manuscript-number macros |
   | `Figures/` | Ten statistical figures (corresponding to published Figures 2–11), in PDF and PNG |

   The original study-area map (published Figure 1) is not produced by this pipeline; its original cartographic source files and script were absent from the archive. The map's cited boundary and station-coordinate sources are identified in the paper and [REPRODUCIBILITY.md](REPRODUCIBILITY.md). This limitation does not affect the numerical wind-resource results.

## Code provenance and validation

AI assistance was used during code development, as reported by a corresponding author; the original published AI declaration describes language editing. The specific tool/model versions used for original coding assistance were not recorded in the supplied archive. This release retains the original numerical procedures, adds input-integrity verification, and explicitly identifies the separately reconstructed Section 2.7 sensitivity calculation. Consult the verification notes for the computational testing performed. The authors should confirm the details of AI assistance and disclosure with the journal before public release.

## Citation and rights

Please cite the associated article using the metadata in `CITATION.cff` and acknowledge all relevant data providers as specified in [DATA_LICENSE.md](DATA_LICENSE.md). Any open-source license for original code requires approval by the rights holders. Published article files are not included.
