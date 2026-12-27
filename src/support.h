#pragma once

using namespace Rcpp;
using namespace std;

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <limits>
#include <memory>

using RowArrayXd = Eigen::Array<double, 1, Eigen::Dynamic>;

#include "auto/dataOLG_init.h"

List export2R(const DataOLG& dataOLG);

// some debugging macros
#define OK Rcout << "\n>> [" << __FILE__ << "] line " << __LINE__ << ": OK" << endl;
#define PRINT(X) Rcout << (#X) << " = " << (X) << endl;

// Fast SIMD vectorized power for strictly positive bases (uses Eigen AVX2/AVX-512 log + exp)
template <typename Derived>
inline auto fast_pow(const Eigen::ArrayBase<Derived>& x, double e) {
  return (x.log() * e).exp();
}

// Zero-allocation expression-template cohort-to-period aggregation (column-major SIMD)
template <typename Derived>
inline RowArrayXd aggcoh2per(const Eigen::ArrayBase<Derived>& expr) {
  const int maxage = static_cast<int>(expr.rows());
  const int numcoh = static_cast<int>(expr.cols());
  const int numper = numcoh - (maxage - 1);
  if (numper <= 0) stop("aggcoh2per: insufficient number of columns in input matrix");

  RowArrayXd out   = RowArrayXd::Zero(numper);
  const int offset = maxage - 1;

  for (int z = 0; z < numcoh; ++z) {
    const int a_start = (offset > z) ? (offset - z) : 0;
    const int a_end   = std::min(maxage, numper + offset - z);
    const int len     = a_end - a_start;
    if (len > 0) {
      out.segment(z - offset + a_start, len) += expr.col(z).segment(a_start, len).transpose();
    }
  }
  return out;
}

void coh2per_into(const Eigen::Ref<const Eigen::ArrayXXd>& inmat, Eigen::Ref<Eigen::ArrayXXd> outmat);
void per2coh_into(const Eigen::Ref<const Eigen::ArrayXXd>& inmat, Eigen::Ref<Eigen::ArrayXXd> outmat);
void pervec2coh_into(const Eigen::Ref<const RowArrayXd>& invec, Eigen::Ref<Eigen::ArrayXXd> outmat);

Eigen::ArrayXXd coh2per(const Eigen::Map<Eigen::ArrayXXd>& inmat);
Eigen::Array<double, 1, Eigen::Dynamic> aggcoh2per(const Eigen::Map<Eigen::ArrayXXd>& inmat);
Eigen::ArrayXXd per2coh(const Eigen::Map<Eigen::ArrayXXd>& inmat);

Eigen::VectorXi fixeddim();
