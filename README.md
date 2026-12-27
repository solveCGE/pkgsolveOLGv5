# Rcpp package for solveOLG_closed_Rcpp_v5
An Rcpp package (v5) containing routines to solve a simple AK-OLG-model for closed economy

## About
This package is a prerequisite for running <https://github.com/solveCGE/solveOLG_closed_Rcpp_v5>. The package provides the same routines as in <https://github.com/solveCGE/solveOLG_closed_R> but rewritten in C++ using the linear algebra library Eigen (`RcppEigen`). Solving the household problem is parallalized with OpenMP. In comparison to the pure R-implementation this results in a significant speed increase. Many initialization header files can be automatically generated using the included R function `gencppcode()`. In contrast to <https://github.com/solveCGE/pkgsolveOLG> this implementation uses further optimizations (column-major zero-allocation `coh2per` and `per2coh`, skips unnecessary recomputations, deactivated bounds checks, improved OpenMP scheduling) and uses Eigen instead of Armadillo.

A model description can be found here: <https://github.com/solveCGE/solveOLG_doc>.

## How to install

- simply run `devtools::install_github("solveCGE/pkgsolveOLGv5")` or
- clone the repository, then open the R-project file in Rstudio and click Build -> Install.

## Author
Philip Schuster
