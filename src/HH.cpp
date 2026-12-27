#include <RcppEigen.h>
// [[Rcpp::depends(RcppEigen)]]

#include <omp.h>
// [[Rcpp::plugins(openmp)]]

#include "support.h"
#include "HH.h"

void HHall(int starttime, bool calibinit, double scaleA, int nthrds, DataOLG& dataOLG) {
#include "auto/dataOLG_unpack.h"

#pragma omp parallel for num_threads(nthrds) schedule(dynamic, 16)
  for (int z0 = starttime; z0 <= ncoh; ++z0) {
    if (z0 <= nag - fag + starttime - 1) {
      if (calibinit) {
        Az.col(z0 - 1) = Av0;
      }
      Az(nag - 1 - (z0 - starttime), z0 - 1) *= scaleA;
      HH(nag - (z0 - starttime), z0, 30, 1e-10, 0.1, dataOLG);
    } else {
      HH(fag, z0, 30, 1e-10, 0.1, dataOLG);
    }
  }
}

// Compute post-convergence labor disutility once after solveOLG converges
void HHfinalize(int starttime, int nthrds, DataOLG& dataOLG) {
#include "auto/dataOLG_unpack.h"

#pragma omp parallel for num_threads(nthrds) schedule(static)
  for (int z0 = starttime; z0 <= ncoh; ++z0) {
    const int z    = z0 - 1;
    const int sage = (z0 <= nag - fag + starttime - 1) ? (nag - (z0 - starttime) - 1) : (fag - 1);
    const auto s   = Eigen::seq(sage, nag - 1);

#include "auto/dataOLG_unpack_coh.h"

    // ell^((1 + sigL) / sigL) = ell * ell^(1 / sigL) = ell * (w * (1 - tauW) * theta * lambda / parlv0)
    dis_totz(s) = (sigL / (1.0 + sigL)) * (ellz(s) * wz(s) * (1.0 - tauWz(s)) * thetaz(s) * lambdaz(s)) - parlv1(s);
  }
}

void HH(int sage0, int z0, int maxiter, double stol, double atol, DataOLG& dataOLG) {
#include "auto/dataOLG_unpack.h"

  double err            = std::numeric_limits<double>::infinity();
  int iter              = 0;
  int trys              = 0;
  const double stepsize = 1e-6;  // for numerical gradient

  static constexpr double lambdatrys[7] = {1.0, 0.5, 1.5, 0.25, 1.25, 0.1, 1.0};
  static constexpr int maxtrys          = 7;
  bool while_continue                   = true;

  double lambdazsave, lambdaz0 = 0.0, lambdaz1 = 0.0, lambdaz2 = 0.0, f0 = 0.0, f1 = 0.0, f2 = 0.0;
  bool breakwhile;
  int iterpertry;

  while (while_continue) {
    while_continue = false;
    lambdazsave    = lambdaz(sage0 - 1, z0 - 1);

    while (((err > stol) || (std::abs(Savz(nag - 1, z0 - 1)) > atol)) && (trys < maxtrys)) {
      trys++;
      iterpertry = 0;
      lambdaz1   = lambdazsave * lambdatrys[trys - 1];

      breakwhile = false;
      while ((err > stol) && (iterpertry < maxiter) && (!breakwhile)) {
        if (iterpertry == 0) {  // Newton step for first iteration
          f2 = HH_root(lambdaz1 + stepsize, sage0, z0, dataOLG);
          iter++;

          if (!std::isfinite(f2)) {
            breakwhile = true;
            break;
          }
          f1 = HH_root(lambdaz1, sage0, z0, dataOLG);
          iter++;

          if (!std::isfinite(f1)) {
            breakwhile = true;
            break;
          }
          lambdaz2 = lambdaz1 - f1 * stepsize / (f2 - f1);
          if (!std::isfinite(lambdaz2) || (lambdaz2 < 0)) {
            breakwhile = true;
            break;
          }
        } else {  // Secant method
          f1 = HH_root(lambdaz1, sage0, z0, dataOLG);
          iter++;

          if (!std::isfinite(f1)) {
            breakwhile = true;
            break;
          }
          lambdaz2 = lambdaz1 - f1 * (lambdaz1 - lambdaz0) / (f1 - f0);
          if (!std::isfinite(lambdaz2) || (lambdaz2 < 0)) {
            breakwhile = true;
            break;
          }
        }
        err      = std::abs(lambdaz2 - lambdaz1);
        lambdaz0 = lambdaz1;
        lambdaz1 = lambdaz2;
        f0       = f1;
        iterpertry++;
      }
    }
  }

  if (std::abs(Savz(nag - 1, z0 - 1)) > atol) {
    HH_nonconvz(nag - 1, z0 - 1) = 1;  // counter
  }
}

double HH_root(double lambdain, int sage0, int z0, DataOLG& dataOLG) {
  const int sage = sage0 - 1;
  const int z    = z0 - 1;

#include "auto/dataOLG_unpack_coh.h"

  const auto s      = Eigen::seq(sage, nag - 1);
  const double beta = 1.0 / (1.0 + rho);

  // EULER EQUATION: solve forward in age
  lambdaz(sage) = lambdain;
  for (int a = sage; a < nag - 1; ++a) {
    lambdaz(a + 1) = lambdaz(a) / (beta * gamz(a) * (1.0 + rz(a)));
  }

  // CONSUMPTION & HOURS SUPPLY (using Consz^(-1/sigma) / pcz == lambdaz)
  pcz(s)   = 1.0 + tauCz(s);
  Consz(s) = fast_pow(pcz(s) * lambdaz(s), -sigma);
  ellz(s)  = fast_pow((wz(s) * (1.0 - tauWz(s)) * thetaz(s) * lambdaz(s)) / parlv0(s), sigL);

  // NET LABOR AND PENSION INCOME
  yz(s) = notretz(s) * (wz(s) * (1.0 - tauWz(s)) * ellz(s) * thetaz(s)) +
          (1.0 - notretz(s)) * (1.0 - tauWz(s)) * pz(s) - taulz(s);

  // ASSETS & SAVINGS: solve forward in age
  Az(0) = 0.0;
  for (int a = sage; a < nag - 1; ++a) {
    Savz(a)   = Az(a) + yz(a) + ivz(a) + abz(a) - pcz(a) * Consz(a);
    Az(a + 1) = (1.0 + rz(a)) * Savz(a);
  }
  Savz(nag - 1) = Az(nag - 1) + yz(nag - 1) + ivz(nag - 1) + abz(nag - 1) - pcz(nag - 1) * Consz(nag - 1);

  return Savz(nag - 1);
}
