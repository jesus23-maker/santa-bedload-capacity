# Bedload capacity of the Santa River (Peru), 1998–2025

Code and data for:

> Jesús Aranda, D.R., Mejía Marcacuzco, J.A. (submitted). Where slope rules and where it does not: bedload capacity, braided storage reaches and supply limitation in a deglaciating, mined Andean river (Santa River, Peru). *Geomorphology*.

The analysis computes daily bedload transport capacity along 145 km of the Santa River (Recuay–La Balsa) for 1998–2025 from observed discharge. It constrains reach slope with Copernicus GLO-30, active-channel width with Sentinel-2 and surface grain size with published field samples, uses three transport-formula families (Wong–Parker, Rickenmann, Recking) and attributes uncertainty with Sobol indices in a braided and a single-thread reach.

## Structure

| Folder | Content |
|---|---|
| `scripts/` | Python scripts, in the order listed below |
| `data/` | Input data: river profile traced on GLO-90 (`perfil.npz`); observed daily discharge at Condorcerro (`condorcerro_daily_ANA.csv`, ANA-SNIRH station 211402); daily discharge at La Balsa transferred from Condorcerro (`Q_LaBalsa_from_Condorcerro_obs.csv`, and `Q_daily_obsbased.csv` in the format read by the scripts); corrected GloFAS reanalysis (`Q_bias_corrected_daily.csv`, alternative series); suspended-load hindcast of the companion study with observed (`res_b1_hindcast.json`) and reanalysis discharge (`res_b1_hindcast_reanalysis.json`); measured annual suspended loads at Santa station (`morera2010_annual_suspended_loads.csv`) |
| `results/` | Outputs (JSON) used in the manuscript, with observed discharge, and the GLO-30 profile (`z30_profile.npy`) |
| `results_reanalysis/`, `figures_reanalysis/` | The same outputs with the corrected reanalysis (version 1.0, alternative series) |
| `figures/` | Manuscript and supplementary figures (PDF vector and PNG) |

## Reproducing the results

Requirements: Python ≥ 3.10, the packages in `requirements.txt` and GDAL command-line tools (`gdal_translate`) for the Sentinel-2 clips. Run from the repository root.

```bash
bash scripts/get_dem.sh                                    # Copernicus GLO-30 tiles (AWS open data)
python scripts/s2_clip.py 2024-06-01 18                    # Sentinel-2 L2A clips (earth-search, AWS)
python scripts/s2_clip.py 2024-06-06 17
python scripts/s2_clip.py 2024-07-16 18
python scripts/s2_clip.py 2024-07-11 17
python scripts/s2_widths_local.py 2024-06-01,2024-06-06 results/res_s2_widths.json
python scripts/s2_widths_local.py 2024-07-16,2024-07-11 results/res_s2_widths_july.json
python scripts/field_sites.py      # field sites (Díaz-Salas et al., 2020), GLO-30 profile, resistance check
python scripts/q1_capacity.py      # daily capacity 1998–2025, interannual analysis, Sobol (6 inputs, 2 formulas) at T4 and T1
python scripts/q1_robust.py        # main Sobol (7 inputs, 3 formula families), flow-dependent width, Wilcock–Crowe in T1
python scripts/q1_armour.py        # armour test at T4
python scripts/q1_rouse.py         # transport mode by grain size
python scripts/r1_review.py        # validation of the reanalysis at Condorcerro, reach results with both series, 4-formula Sobol
python scripts/r1_review_c.py      # alternative Sobol rankings (2 formulas, D50 ranges), block-bootstrap correlations
python scripts/q1_figures.py && python scripts/q1_figs_extra.py && python scripts/r1_fig_workflow.py
```

The discharge series is selected with the environment variable `QFILE` (default `data/Q_daily_obsbased.csv`; `data/Q_bias_corrected_daily.csv` reproduces the reanalysis results). `q1_figures.py` needs the GLO-30 tiles in `data/dem/`.

The Sobol analyses take a few minutes each on a laptop.

## Data sources

- Copernicus DEM GLO-30 and GLO-90, © DLR e.V. 2010–2014 and © Airbus Defence and Space GmbH 2014–2018, provided under COPERNICUS by the European Union and ESA. https://doi.org/10.5270/ESA-c5d3d65
- Sentinel-2 L2A, Copernicus Sentinel data 2024, accessed through the Earth Search STAC catalogue (Element 84, AWS Open Data).
- Observed daily discharge at Condorcerro, station 211402: Autoridad Nacional del Agua, SNIRH (https://snirh.ana.gob.pe); operator Proyecto Especial Chavimochic.
- GloFAS v4 reanalysis (Harrigan et al., 2020), bias-corrected as described in the manuscript; used for monthly transfer ratios, gap filling and as an alternative series.
- Suspended-load hindcast: companion study (Jesús Aranda and Mejía Marcacuzco, submitted), code at https://github.com/jesus23-maker/usable-water-santa.
- Suspended-load rating curve at La Balsa: Morera (2014); measured loads at Santa station: Morera (2010).
- Field hydraulics and grain size: Díaz-Salas et al. (2020), https://doi.org/10.54139/revinguc.v27i3.292

## Version history

- 1.1.0 (December 2026): observed discharge as the main forcing; Recking (2013) as a third formula family; alternative Sobol rankings; block-bootstrap correlations; workflow figure. First public release.
- 1.0.0 (November 2026): reanalysis-driven version (internal), kept in `results_reanalysis/` and `figures_reanalysis/`.

## License

Code: MIT License (see `LICENSE`). Data and results produced here: CC BY 4.0. Third-party data keep their original licences.

## Citation

See `CITATION.cff`. Please cite the article and the Zenodo DOI of this repository.
