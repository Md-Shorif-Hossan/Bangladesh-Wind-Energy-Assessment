# Data-source licensing and attribution

Data are not covered by any prospective license for the authors' original code. Respect each provider's conditions. The archived retrieval date is 5 September 2026; individual requests, sizes and SHA-256 hashes appear in `Data/Raw/download_manifest.json`.

## ERA5 and Open-Meteo

Source: ECMWF / Copernicus Climate Change Service (C3S), *ERA5 hourly data on single levels from 1940 to present*, [dataset DOI 10.24381/cds.adbb2d47](https://doi.org/10.24381/cds.adbb2d47). Retrieved using the [Open-Meteo historical weather API](https://open-meteo.com/en/docs/historical-weather-api), with `models=era5`.

Open-Meteo API data are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); see [Open-Meteo licence and upstream acknowledgments](https://open-meteo.com/en/license). Follow applicable Copernicus data terms; see [ERA5 data documentation and citation instructions](https://confluence.ecmwf.int/display/CKB/ERA5%3A+data+documentation).

Generated using Copernicus Climate Change Service information (2026). Analytical data and results contain modified Copernicus Climate Change Service information (2026). Neither the European Commission nor ECMWF accepts responsibility for use of the information or data.

Raw JSON responses are preserved unchanged; processed files are parsed, renamed, checked, rounded upon CSV export, aggregated and augmented with computed variables and statistics as documented in the data dictionary.

## MERRA-2 / NASA POWER

Data were obtained from NASA Langley Research Center's Prediction Of Worldwide Energy Resources (POWER) project, supported by NASA's Earth Science Division, via the POWER Hourly API v2.10.0, accessed 5 September 2026. The meteorological fields originate from MERRA-2.

- [NASA POWER](https://power.larc.nasa.gov/)
- [POWER hourly point API](https://power.larc.nasa.gov/docs/services/api/temporal/hourly/)
- [POWER referencing guide](https://power.larc.nasa.gov/docs/referencing/)
- [NASA POWER open-data registry](https://registry.opendata.aws/nasa-power/)

Raw JSON is unchanged. Processed files convert pressure from kPa to hPa and compute dry-air density and analytical summaries.

NASA POWER requests citation and notification of published work and redistribution. The authors should notify the POWER project at larc-power-project@mail.nasa.gov when publicly releasing the repository; this preparation has not sent the notification.

## Geocoding

Raw site-name checks are from the [Open-Meteo Geocoding API](https://open-meteo.com/en/docs/geocoding-api), using GeoNames place data ([GeoNames](https://www.geonames.org/), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). Included responses are unchanged; selected metadata and distances to study coordinates are derived in the analysis script.

## Bangladesh Meteorological Department

The source table is BMD's [Normal Wind Speed (m/s)](https://live6.bmd.gov.bd/p/Normal-Wind-Speed). Public access does not necessarily entail permission to redistribute; see also the [BMD climate data portal](https://dataportal.bmd.gov.bd/web/). The permission status of this particular PDF and its transcribed table has not been confirmed.

For this reason, the original BMD PDF and CSV are excluded from the proposed public repository. They must be obtained or generated locally, not committed unless redistribution permission is established. The manifest retains the source URL and original SHA-256 for reproducibility.

## Article and code

The article is available through its [DOI](https://doi.org/10.1016/j.nexres.2026.102824). The publisher's PDF, manuscript source and publisher-formatted illustrations are not included. No new license for the research code is granted by these notes.
