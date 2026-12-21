# Data files

- `parameters.json` contains the baseline parameter values used in Table 1 of
  the manuscript.
- `tarim_annual_final_2000_2023.csv` is the annual growing-season series used
  for Figure 1 and Figure 5.
- `tarim_annual_ndvi_lst_2000_2023_series.csv` is the annual Google Earth
  Engine export of corridor NDVI, LST and TVDI.
- `tarim_points_corridor_2000_2023.csv` and
  `tarim_points_region_2000_2023.csv` are the point-level exports used to fit
  the TVDI dry and wet edges.
- `table_observable_thresholds.csv` gives the interior-branch state at selected
  effective water inputs.

The Google Earth Engine script that generates the exports is in
`gee/tarim_gee_v6_run.js`.
