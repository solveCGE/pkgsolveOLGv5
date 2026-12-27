#include <RcppEigen.h>
// [[Rcpp::depends(RcppEigen)]]

#include "support.h"
#include "FIRM.h"

// production function and marginal products
RowArrayXd fY(const Eigen::Ref<const RowArrayXd>& K, const Eigen::Ref<const RowArrayXd>& L, const Eigen::Ref<const RowArrayXd>& TFP, double alpha) {
  return TFP * fast_pow(K, alpha) * fast_pow(L, 1.0 - alpha);
}
RowArrayXd MPK(const Eigen::Ref<const RowArrayXd>& K, const Eigen::Ref<const RowArrayXd>& L, const Eigen::Ref<const RowArrayXd>& TFP, double alpha) {
  return alpha * TFP * fast_pow(K / L, alpha - 1.0);
}
RowArrayXd MPKinv(const Eigen::Ref<const RowArrayXd>& MPKin, const Eigen::Ref<const RowArrayXd>& L, const Eigen::Ref<const RowArrayXd>& TFP, double alpha) {
  return L * fast_pow(MPKin / (TFP * alpha), 1.0 / (alpha - 1.0));
}
RowArrayXd MPL(const Eigen::Ref<const RowArrayXd>& K, const Eigen::Ref<const RowArrayXd>& L, const Eigen::Ref<const RowArrayXd>& TFP, double alpha) {
  return (1.0 - alpha) * TFP * fast_pow(K / L, alpha);
}

// invert the firm problem: finds r for given V (and LS, TFP and taxes)
RowArrayXd rdemand(const Eigen::Ref<const RowArrayXd>& assetsupply, DataOLG& dataOLG, int maxiter, double tol, bool verbose) {
#include "auto/dataOLG_unpack.h"

  using PerArr = Eigen::Array<double, 1, ___TEND___>;
  PerArr qTob2    = qTob;
  PerArr qTob_old;
  PerArr mpk_base = (1.0 - tauprof) * (alpha * TFP) * fast_pow(assetsupply / LD, alpha - 1.0);
  PerArr q_const  = tauprof * delta + (1.0 - delta);

  double error = std::numeric_limits<double>::infinity();
  int iter     = 0;

  while (true) {
    iter++;
    const double error_old = error;
    qTob_old               = qTob2;
    qTob2                  = mpk_base * fast_pow(qTob_old, 1.0 - alpha) + q_const;
    error                  = (qTob2 - qTob_old).abs().sum();

    if (verbose) Rcout << "Iteration:\t" << iter << "\t\tError:\t" << error << "\n";

    if (iter > maxiter) {
      if (verbose) Rcout << "No convergence!!\n";
      break;
    }
    if (error < tol) {
      if (verbose) Rcout << "Convergence!!\n";
      break;
    }
    if (error > error_old) {
      if (verbose) Rcout << "Increasing error: stop at previous step!\n";
      qTob2 = qTob_old;
      break;
    }
  }

  RowArrayXd r2(tend);
  r2.head(tend - 1) = qTob2.tail(tend - 1) - 1.0;
  r2(tend - 1)      = r2(tend - 2);

  return r2;
}
