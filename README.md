# PastMoments

R package and code accompanying the manuscript:

**Phylogenetic reconstruction of trait summary statistics and disparity dynamics**  
Gilles Didier

This repository contains the R package and script used to perform and illustrate
the analyses presented in the manuscript. The package reconstructs empirical
summary statistics of continuous traits among the lineages present at earlier
times in a phylogeny, conditionally on observed trait values and under a
Brownian model of trait evolution.

## Overview

The package provides tools for:

- reconstructing the conditional empirical mean, empirical variance, and
  expected empirical standard deviation of a continuous trait through
  phylogenetic time;
- performing reconstructions for a whole tree or for several specified clades;
- estimating the Brownian variance parameter by REML or using a supplied value;
- computing analytic moments and optional quantiles of the reconstructed
  empirical mean and variance;
- comparing reconstructed empirical variance with its unconditional Brownian
  distribution through a probability-of-superiority measure of disparity;
- plotting phylogenies, terminal trait values, reconstructed moments, disparity
  trajectories, and optional geological time scales;
- reproducing the figures presented in the manuscript.

The code is intended primarily as research code accompanying the paper. It is
not currently available on CRAN.

## Installation

The package can be installed directly from GitHub:

```r
install.packages("remotes")
remotes::install_github(
  "gilles-didier/PastMoments",
  subdir = "PastMoments"
)
```

Then load it with:

```r
library(PastMoments)
```

## Main contents

The repository contains:

- the R package implementing the reconstruction and plotting methods;
- its manual, `PastMoments.pdf`;
- the R script used to generate the figures of the manuscript,
  `scriptFigures.R`.

## Citation

If you use this code, please cite the associated manuscript:

```bibtex
@unpublished{didier2026phylogeneticreconstruction,
  title  = {Phylogenetic reconstruction of trait summary statistics and disparity dynamics},
  author = {Didier, Gilles},
  year   = {2026},
  note   = {Manuscript submitted for publication}
}
```

## License

The package is licensed under GPL (>= 3), as specified in
`PastMoments/DESCRIPTION`.

## Author

Gilles Didier  
Institut Montpelliérain Alexander Grothendieck  
Université de Montpellier  
Montpellier, France
