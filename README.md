# Closed-form bistability thresholds in a planar vegetation-water model

Code, data, LaTeX sources and figures for:

> Pang, Y. & Shen, J. (2026). *Closed-form bistability thresholds in a planar
> vegetation-water model.* Manuscript prepared for *Applied Mathematics and
> Computation*.

This is the clean AMC release. It supersedes the earlier exploratory release;
no Ecological Modelling files or legacy scripts are included.

## Model

The planar model is

```text
dP/dt = rho P (P - A(T,R)) (K - P)
dT/dt = sigma0 - a P/(1 + gamma T) + eta P - mu T
```

The general results require only that `A(T,R)` be smooth with `A_T > 0` and
`A_R < 0`. The affine specialization used in the application is

```text
A(T,R) = A0 + A1 T - A2 R.
```

For the baseline parameters, the transcritical thresholds are
`R_deg = 36.0` and `R_rec = 55.0 mm yr^-1`, and the width of the bistable
window is `19.0 mm yr^-1`.

## Directory layout

```text
manuscript/
  01_Manuscript.pdf
  02_Supplementary_Material.pdf
  03_Highlights.docx
  04_Cover_Letter.docx
  06_Crossref_verification.tsv
  latex/                 LaTeX sources, BibTeX and figure PDFs
code/
  model.py               equilibrium, stability and threshold calculations
  make_amc_figures.py    parameter-plane criterion and sensitivity figures
data/
  parameters.json        baseline parameters used in Table 1
  tarim_annual_final_2000_2023.csv
  tarim_annual_ndvi_lst_2000_2023_series.csv
  tarim_points_corridor_2000_2023.csv
  tarim_points_region_2000_2023.csv
  table_observable_thresholds.csv
gee/
  tarim_gee_v6_run.js    Google Earth Engine extraction script
```

## Reproduce the main calculations

Install the Python dependencies:

```bash
python -m pip install -r requirements.txt
```

Print the thresholds, equilibrium states and (A4) verification range:

```bash
python code/model.py
```

Regenerate the parameter-plane bistability figure and the sensitivity tornado:

```bash
python code/make_amc_figures.py
```

The LaTeX sources are in `manuscript/latex/`. They can be compiled from that
directory with:

```bash
pdflatex Manuscript.tex
bibtex Manuscript
pdflatex Manuscript.tex
pdflatex Manuscript.tex
```

## Data sources

- MOD13Q1 v061 (NDVI, 250 m, 16-day) and MOD11A2 v061 (LST, 1 km, 8-day)
  are distributed by the NASA LP DAAC:
  <https://doi.org/10.5067/MODIS/MOD13Q1.061> and
  <https://doi.org/10.5067/MODIS/MOD11A2.061>.
- The river corridor follows OpenStreetMap data (© OpenStreetMap
  contributors, ODbL 1.0): <https://www.openstreetmap.org/copyright>.
- The annual water-transfer table was compiled from public announcements of
  the Tarim River Basin Authority.
- Raw MODIS images are not redistributed. The repository contains the Earth
  Engine extraction script and the derived tables used in the analysis.

## Archive

Zenodo record: <https://doi.org/10.5281/zenodo.24191944>
