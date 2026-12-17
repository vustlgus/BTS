# Bayesian Triangulation Splines: Spatial Adaptation on Irregular Domains

This repository contains code for Bayesian triangulation splines (BTS), used in the simulation study in Section 6 and the Sea of Azov application in Section 7 of the [paper](https://arxiv.org/abs/2606.12296).

- Fitting script for the simulated data in `codes/ABTDemo.R`
- Fitting script for the Sea of Azov data in `codes/ABTDemo_azov.R`
- Evaluation script in `codes/summary.R`
- BTS sampler (`fitABT`, and `fitABT_multi` for multiple chains) in `codes/R_functions`, with C++ routines in `codes/C_functions`

In the code, BTS is referred to as `ABT`, and its output files are prefixed with `PS`.

## Requirements

R with a C++17 compiler and the following packages:

```r
install.packages(c("Rcpp", "RcppArmadillo", "Matrix", "RTriangle", "sp", "GIGrvg",
                   "ggplot2", "viridisLite", "posterior"))
```

All scripts should be run from the root of the repository.

## Data

The simulated data are not included in this repository. The scripts read one file per replication:

```
data/n{n}/dat_{type}{noise}_rplc{1-25}.RData      # e.g. data/n5000/dat_exlow_rplc1.RData
```

Each file contains a list `Simulation` with:
- `traindata`, used for fitting: coordinates in the first two columns and the response in the last column
- `testdata`, used for prediction and evaluation: `s1`, `s2` and the true function value `z`
- `domain` and `segments`: vertices of the domain polygon and the pairs of vertices that form its edges

The settings are:
- `type`: `ft` (globally smooth function) or `ex` (function with spatially varying complexity)
- `noise`: `low` (σ = 0.1) or `high` (σ = 0.5)
- `n`: `5000` or `20000`

## Fitting

`ABTDemo.R` takes the function type, the noise level and the sample size, and fits BTS to the 25 replicated datasets.

ex)
```
Rscript codes/ABTDemo.R ex low 5000         # spatially varying complexity, sigma=0.1, n=5000
Rscript codes/ABTDemo.R ft high 20000       # globally smooth, sigma=0.5, n=20000
```

## Evaluation

Set `n_set`, `type_set` and `noise_set` at the top of `summary.R`, then run:

```
Rscript codes/summary.R                     # log(MSE) and posterior means, saved in RDS/
```

## Real data

The Sea of Azov data in Section 7 are fitted with multiple chains by `ABTDemo_azov.R`. It takes the number of chains, the number of cores, the number of MCMC iterations and the burn-in length:

```
Rscript codes/ABTDemo_azov.R                     # default: 4 chains, 4 cores, 20000 iterations, 15000 burn-in
Rscript codes/ABTDemo_azov.R 2 2 13000 10000     # 2 chains, 2 cores, 13000 iterations, 10000 burn-in
```

The chlorophyll-a data are available from [NASA Ocean Color](https://oceancolor.gsfc.nasa.gov/resources/docs/tutorials/notebooks/modis-explore-l3/).

<table>
  <tr>
    <td width="50%"><img src="figures/azov_map.png" width="100%" alt="Map of the Sea of Azov and surrounding regions"></td>
    <td width="50%"><img src="figures/azov_bts.png" width="100%" alt="Pointwise posterior mean estimate of chlorophyll-a concentration using BTS"></td>
  </tr>
  <tr>
    <td align="center"><b>Figure 6.</b> Map of the Sea of Azov and surrounding regions.</td>
    <td align="center"><b>Figure 7(b).</b> Pointwise posterior mean estimate of the chlorophyll-a concentration using BTS.</td>
  </tr>
</table>

## Citation

```bibtex
@article{pyeon2026bayesian,
  title   = {Bayesian Triangulation Splines: Spatial Adaptation on Irregular Domains},
  author  = {Pyeon, Sihyeon and Lim, Sunwoo and Jeong, Seonghyun},
  journal = {arXiv preprint arXiv:2606.12296},
  year    = {2026}
}
```
