# Land-use planning for aquifer recharge in the San Joaquin Valley

This repository contains the spatial optimization code for *Strategic land repurposing for aquifer recharge bolsters groundwater and agriculture sustainability*. We compare eight land-use options to assess how coordinating aquifer recharge, farming, and habitat restoration changes the amount of agricultural land that must be retired to meet groundwater and habitat targets in California’s San Joaquin Valley.

The optimization builds on the [land-use framework of Bryant et al. (2020)](https://osf.io/gjtuw/). [Explore the study’s interactive maps](https://prep-next.github.io/California-MAR/).

## Model and scenarios

- [Spatial optimization](model/optimize.R) allocates floodwater across eligible sites, calculates costs and benefits, and solves the land-use problem.
- [Scenario settings](config/scenarios.csv) specify 162 combinations of floodwater supply, groundwater and habitat targets, recharge costs, and infiltration rates.
- [Portfolio metrics](model/portfolio_metrics.py) summarize selected recharge area, recharge volume, permanent land retirement, and annual cost from model outputs.

## Run the model

The study used R 3.6.3, raster 3.5-29, rgdal 1.5-32, and prioritizr 7.2.2 with Gurobi 9.5. The R workflow also uses dplyr and tibble and requires a licensed Gurobi R installation. The optional Python summary functions use NumPy.

With the study inputs available, run the two default scenarios from the repository root:

```sh
Rscript run_model.R /path/to/inputs results/defaults
```

The input directory should contain the prepared spatial layers in `inputs_preprocessed/` and the baseline land-use, retirement, and agricultural revenue and water-use layers in `outputs/`. The model reads these baseline layers before solving the recharge scenarios.

## Plot the results

The [plotting script](plotting/plot_results.py) reads the same inputs and output directory as the R model and writes standalone PDFs. Install NumPy, pandas (1.5 or later), Matplotlib (3.5 or later), and Rasterio. Run the command that matches your model run:

```sh
python plotting/plot_results.py /path/to/inputs results/defaults figures/defaults
python plotting/plot_results.py /path/to/inputs results/all figures/all --all
```

| Model run | Panels produced |
| --- | --- |
| Two defaults | Regional retirement and groundwater contributions (Figs. 2D–E and 4C–D), retirement classes (Fig. 3A), selected actions (Fig. S4C–D), and selected recharge cell counts (Fig. S13B) |
| All 162 scenarios | Also plots retirement frequency (Fig. 3B), modal action shares, maps, and breakeven scores (Fig. 5), action areas and frequencies (Figs. S6–S7), and transition maps and area-range Sankey diagrams for floodwater, habitat targets, groundwater targets, recharge cost, and infiltration rate (Figs. 6 and S8–S11) |

The PDFs show the quantities used in the paper on the native model grid or as regional charts. The manuscript layouts, schematic diagrams, and comparisons with external datasets were assembled separately.
