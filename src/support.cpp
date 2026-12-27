#include <RcppEigen.h>
// [[Rcpp::depends(RcppEigen)]]

#include "support.h"
#include "auto/dataOLG_import.h"
#include "auto/dataOLG_export.h"

// in-place column-major conversion from cohort-view to period-view
void coh2per_into(const Eigen::Ref<const Eigen::ArrayXXd>& inmat, Eigen::Ref<Eigen::ArrayXXd> outmat) {
  const int maxage = static_cast<int>(inmat.rows());
  const int numcoh = static_cast<int>(inmat.cols());
  const int numper = numcoh - (maxage - 1);

  if (numper <= 0) stop("coh2per: insufficient number of columns in input matrix");
  if (outmat.rows() != maxage || outmat.cols() != numper) {
    stop("coh2per_into: incompatible output matrix dimensions");
  }

  const double* inptr = inmat.data();
  const int offset    = maxage - 1;
  const int diag_step = 1 - maxage;  // +1 row and -1 col in column-major layout

  for (int t = 0; t < numper; ++t) {
    double* outcol      = outmat.col(t).data();
    const double* inpos = inptr + static_cast<std::size_t>(t + offset) * maxage;
    for (int a = 0; a < maxage; ++a) {
      outcol[a] = *inpos;
      inpos += diag_step;
    }
  }
}

// [[Rcpp::export]]
Eigen::ArrayXXd coh2per(const Eigen::Map<Eigen::ArrayXXd>& inmat) {
  const int maxage = static_cast<int>(inmat.rows());
  const int numcoh = static_cast<int>(inmat.cols());
  const int numper = numcoh - (maxage - 1);
  if (numper <= 0) stop("coh2per: insufficient number of columns in input matrix");

  Eigen::ArrayXXd outmat(maxage, numper);
  coh2per_into(inmat, outmat);
  return outmat;
}

// [[Rcpp::export]]
Eigen::Array<double, 1, Eigen::Dynamic> aggcoh2per(const Eigen::Map<Eigen::ArrayXXd>& inmat) {
  return aggcoh2per(static_cast<const Eigen::ArrayBase<Eigen::Map<Eigen::ArrayXXd>>&>(inmat));
}

// in-place column-major conversion from period-view to cohort-view
void per2coh_into(const Eigen::Ref<const Eigen::ArrayXXd>& inmat, Eigen::Ref<Eigen::ArrayXXd> outmat) {
  const int maxage = static_cast<int>(inmat.rows());
  const int numper = static_cast<int>(inmat.cols());
  const int numcoh = numper + (maxage - 1);

  if (outmat.rows() != maxage || outmat.cols() != numcoh) {
    stop("per2coh_into: incompatible output matrix dimensions");
  }

  const double* firstcol = inmat.col(0).data();
  const double* lastcol  = inmat.col(numper - 1).data();
  const double* inptr    = inmat.data();
  const int offset       = maxage - 1;
  const int diag_step    = maxage + 1;  // +1 row and +1 col in column-major layout

  for (int z = 0; z < numcoh; ++z) {
    double* outcol    = outmat.col(z).data();
    const int a_start = (offset > z) ? (offset - z) : 0;
    const int a_end   = std::min(maxage, numper + offset - z);
    const int t_base  = z - offset;

    if (a_start > 0) {
      std::memcpy(outcol, firstcol, static_cast<std::size_t>(a_start) * sizeof(double));
    }

    const double* inpos = inptr + static_cast<std::size_t>(t_base + a_start) * maxage + a_start;
    for (int a = a_start; a < a_end; ++a) {
      outcol[a] = *inpos;
      inpos += diag_step;
    }

    if (a_end < maxage) {
      std::memcpy(outcol + a_end, lastcol + a_end, static_cast<std::size_t>(maxage - a_end) * sizeof(double));
    }
  }
}

// broadcast a 1 x numper period row array directly into a maxage x numcoh cohort matrix
void pervec2coh_into(const Eigen::Ref<const RowArrayXd>& invec, Eigen::Ref<Eigen::ArrayXXd> outmat) {
  const int maxage = static_cast<int>(outmat.rows());
  const int numper = static_cast<int>(invec.size());
  const int numcoh = numper + (maxage - 1);

  if (outmat.cols() != numcoh) {
    stop("pervec2coh_into: incompatible output matrix dimensions");
  }

  const double* inptr = invec.data();
  const double firstv = inptr[0];
  const double lastv  = inptr[numper - 1];
  const int offset    = maxage - 1;

  for (int z = 0; z < numcoh; ++z) {
    double* outcol    = outmat.col(z).data();
    const int a_start = (offset > z) ? (offset - z) : 0;
    const int a_end   = std::min(maxage, numper + offset - z);
    const int t_base  = z - offset;

    for (int a = 0; a < a_start; ++a) {
      outcol[a] = firstv;
    }
    if (a_end > a_start) {
      std::memcpy(outcol + a_start, inptr + (t_base + a_start), static_cast<std::size_t>(a_end - a_start) * sizeof(double));
    }
    for (int a = a_end; a < maxage; ++a) {
      outcol[a] = lastv;
    }
  }
}

// [[Rcpp::export]]
Eigen::ArrayXXd per2coh(const Eigen::Map<Eigen::ArrayXXd>& inmat) {
  const int maxage = static_cast<int>(inmat.rows());
  const int numper = static_cast<int>(inmat.cols());
  const int numcoh = numper + (maxage - 1);

  Eigen::ArrayXXd outmat(maxage, numcoh);
  per2coh_into(inmat, outmat);
  return outmat;
}

// [[Rcpp::export]]
Eigen::VectorXi fixeddim() {
  Eigen::VectorXi out(2);
  out << ___TEND___, ___NAG___;
  return out;
}
