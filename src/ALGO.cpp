#include <RcppEigen.h>
// [[Rcpp::depends(RcppEigen)]]

#include <omp.h>
// [[Rcpp::plugins(openmp)]]

#include <iomanip>
#include "support.h"
#include "ALGO.h"
#include "FIRM.h"
#include "HH.h"

// computes demographic transition (and updates intervivo transfers accordingly)
void compdemo(DataOLG& dataOLG) {
#include "auto/dataOLG_unpack.h"

  // compute demography transition
  for (int t = 1; t < tend; ++t) {
    Nv(0, t) = NB(t);
    for (int i = 1; i < nag; ++i) {
      Nv(i, t) = Nv(i - 1, t - 1) * gamv(i - 1, t - 1);
    }
  }

  per2coh_into(Nv, Nz);
  N  = Nv.colwise().sum();
  Nc = Nv.topRows(fag - 1).colwise().sum();

  // Compute neutral intervivo-transfers by rescaling received transfers
  for (int t = 0; t < tend; ++t) {
    auto ivcol        = ivv.col(t);
    auto Ncol         = Nv.col(t);
    double ivgiven    = -(ivcol < 0.0).select(Ncol * ivcol, 0.0).sum();
    double ivreceived = (ivcol > 0.0).select(Ncol * ivcol, 0.0).sum();
    ivcol             = (ivcol > 0.0).select(ivcol * (ivgiven / ivreceived), ivcol);

    if (std::abs((ivcol * Ncol).sum()) > 1e-10) {
      stop("ERROR IN UPDATEDEMO: Unbalanced intervivo transfers!");
    }
  }

  per2coh_into(ivv, ivz);
}

// computes the further life expectancy
// [[Rcpp::export]]
Eigen::ArrayXd lifeexpect(const Eigen::Map<Eigen::ArrayXd>& gamv) {
  const int nag = static_cast<int>(gamv.size());

  Eigen::ArrayXd lifeexpectageN = Eigen::ArrayXd::Zero(nag);
  for (int a = nag - 2; a >= 0; a--) {
    lifeexpectageN(a) = (lifeexpectageN(a + 1) + 1.0) * gamv(a) + gamv(a + 1) * (1.0 - gamv(a));
  }

  return lifeexpectageN;
}

// [[Rcpp::export]]
List solveOLG_(int starttime, int maxiter, double tol, double damping_budget, double damping_assets, double damping_ab, double damping_r, double damping_new_assets, int nthrds, List dataOLGin) {
  // Heap-allocate fixed-size DataOLG with automatic RAII cleanup
  auto dataOLG_ptr = std::make_unique<DataOLG>(dataOLGin);
  DataOLG& dataOLG = *dataOLG_ptr;
#include "auto/dataOLG_unpack.h"

  double scaleA      = 1.0;
  RowArrayXd scaleab = RowArrayXd::Ones(tend);

  std::ios_base::fmtflags myRcoutflags(Rcout.flags());
  std::chrono::high_resolution_clock::time_point tstart_algo, tend_algo, tstart_loop, tend_loop;
  long long time_algo, time_loop;

  //===== demography ======//
  compdemo(dataOLG);

  tstart_algo = std::chrono::high_resolution_clock::now();

  // Precompute static cohort weights and time-invariant aggregates once before tatonnement loop
  Eigen::ArrayXXd notret_theta_N = notretz * thetaz * Nz;
  Eigen::ArrayXXd dead_N         = (1.0 - gamz) * Nz;
  Eigen::ArrayXXd ret_p_N        = (1.0 - notretz) * pz * Nz;

  iv              = aggcoh2per(ivz * Nz);  // should be 0 by construction
  Nw              = aggcoh2per(notretz * Nz);
  Nr              = aggcoh2per((1.0 - notretz) * Nz);
  P               = aggcoh2per(ret_p_N);
  RowArrayXd TaxP = aggcoh2per(ret_p_N * tauWz);
  RowArrayXd Taxl = aggcoh2per(taulz * Nz);
  CG              = (cGv * Nv).colwise().sum();
  Exp             = CG + P;

  const auto fut   = Eigen::seq(starttime, tend - 1);
  const auto prev  = Eigen::seq(starttime - 1, tend - 2);
  const auto evals = Eigen::seq(starttime - 1, tend - 1);

  bool updated_prices = false;

  for (int iter = 1; iter <= maxiter; ++iter) {
    tstart_loop = std::chrono::high_resolution_clock::now();

    //===== solve the firm problem for given labor demand ======//
    uck(fut)      = (r(prev) + delta * (1.0 - tauprof(fut))) / (1.0 - tauprof(fut));
    K(fut)        = MPKinv(uck(fut), LD(fut), TFP(fut), alpha);
    Inv(prev)     = K(fut) - (1.0 - delta) * K(prev);
    Inv(tend - 1) = delta * K(tend - 1);

    RowArrayXd mpk      = uck;
    mpk.head(starttime) = MPK(K.head(starttime), LD.head(starttime), TFP.head(starttime), alpha);
    qTob                = (1.0 - tauprof) * mpk + tauprof * delta + (1.0 - delta);

    Y = K * mpk / alpha;
    w = (1.0 - alpha) * Y / (LD * (1.0 + tauF));
    pervec2coh_into(w, wz);
    V    = qTob * K;
    TaxF = tauprof * (Y - (1.0 + tauF) * w * LD - delta * K);
    Div  = Y - (1.0 + tauF) * w * LD - Inv - TaxF;

    //===== solve the households' problem for given prices and tax rates ======//
    HHall(starttime, (iter == 1), scaleA, nthrds, dataOLG);

    //===== aggregation (zero-allocation expression-template aggcoh2per) ======//
    Cons = aggcoh2per(Consz * Nz);
    LS   = aggcoh2per(notret_theta_N * ellz);
    A    = aggcoh2per(Az * Nz);
    ab   = aggcoh2per(abz * Nz);

    // government budget
    tauW = aggcoh2per(tauWz * notret_theta_N * ellz) / LS;
    if (budget_bal == 1) TaxP = aggcoh2per(ret_p_N * tauWz);
    if (budget_bal == 4) Taxl = aggcoh2per(taulz * Nz);
    Rev = TaxF + (tauF * LD + tauW * LS) * w + Taxl + tauC * Cons + TaxP;

    // follow given debt-path
    PB(prev)     = DG(prev) - DG(fut) / (1.0 + r(prev));
    PB(tend - 1) = r(tend - 1) * DG(tend - 1) / (1.0 + r(tend - 1));

    //===== excess demands ======//
    RowArrayXd beq = aggcoh2per(dead_N * Savz);
    edy            = Inv + Cons + CG - Y;
    edg            = Rev - Exp - PB;
    edl            = LD - LS;
    eda            = DG + V - A;
    ediv           = -iv;
    edab           = beq - ab;

    RowArrayXd eda_lag     = eda;
    eda_lag.head(tend - 1) = eda.tail(tend - 1);
    edw                    = edy + w * edl + ediv + edab + edg + eda - eda_lag / (1.0 + r);  // Walras' Law

    // check Walras' Law: this always has to hold (even out of equilibrium)!
    if (edw(prev).abs().maxCoeff() > 1e-10) stop("Error: Walras Law does not hold!");

    tend_loop = std::chrono::high_resolution_clock::now();
    time_loop = chrono::duration_cast<chrono::nanoseconds>(tend_loop - tstart_loop).count();

    //===== checking error and breaking loop ======//
    double err  = edy(evals).abs().sum() + edg(evals).abs().sum() + edl(evals).abs().sum() + eda(evals).abs().sum() + ediv(evals).abs().sum() + edab(evals).abs().sum();
    double err2 = std::log(err / tol);

    Rcout << "Iteration:  " << std::fixed << std::setw(3) << std::setprecision(0) << std::setfill(' ') << iter;
    Rcout << "  scaleA: " << std::fixed << std::setw(7) << std::setprecision(6) << std::setfill(' ') << scaleA;
    Rcout << "  scaleab: " << std::fixed << std::setw(7) << std::setprecision(6) << std::setfill(' ') << scaleab.mean();
    Rcout << "  non-conv.HH: " << std::fixed << std::setw(4) << std::setprecision(0) << std::setfill(' ') << HH_nonconvz.sum();
    Rcout << "  Time: " << std::fixed << std::setw(7) << std::setprecision(2) << std::setfill(' ') << double(time_loop) / 1000000 << " ms";
    Rcout << "  log of err/tol: " << std::fixed << std::setw(11) << std::setprecision(8) << std::setfill(' ') << err2 << "\n";

    if (err2 < 0.0) {
      Rcout << "                                                                                                            Convergence!\n\n";
      break;
    }
    if (iter == maxiter) {
      Rcout << "                                                                                                            No Convergence!\n\n";
      break;
    }

    //======= updating for next iteration =======//
    updated_prices            = true;
    RowArrayXd budget_surplus = edg * damping_budget;

    if (budget_bal == 1) {
      tauWv.rowwise() -= (budget_surplus / (w * LS)).eval();
      per2coh_into(tauWv, tauWz);
    }
    if (budget_bal == 2) {
      tauF -= budget_surplus / (w * LD);
    }
    if (budget_bal == 3) {
      tauC -= budget_surplus / Cons;
      pervec2coh_into(tauC, tauCz);
    }
    if (budget_bal == 4) {
      taul -= budget_surplus / (N - Nc);
      taulv.bottomRows(nag - fag + 1).rowwise() = taul;
      per2coh_into(taulv, taulz);
    }
    if (budget_bal == 5) {
      tauprof -= budget_surplus / (Y - (1.0 + tauF) * w * LD - delta * K);
    }
    if (budget_bal == 6) {
      cGv.rowwise() += (budget_surplus / N).eval();
      CG  = (cGv * Nv).colwise().sum();
      Exp = CG + P;
    }

    // price updating
    RowArrayXd newassets = damping_new_assets * (A - DG) + (1.0 - damping_new_assets) * V;
    RowArrayXd r_new     = rdemand(newassets, dataOLG);
    r                    = damping_r * r_new + (1.0 - damping_r) * r;
    pervec2coh_into(r, rz);

    scaleab = 1.0 + (beq / ab - 1.0) * damping_ab;
    abv.rowwise() *= scaleab;
    per2coh_into(abv, abz);
    LD     = LS;
    scaleA = 1.0 + ((DG(starttime - 1) + V(starttime - 1)) / A(starttime - 1) - 1.0) * damping_assets;
  }

  tend_algo = std::chrono::high_resolution_clock::now();
  time_algo = chrono::duration_cast<chrono::nanoseconds>(tend_algo - tstart_algo).count();

  Rcout << "Computation time:     " << std::fixed << std::setw(8) << std::setprecision(4) << std::setfill(' ') << double(time_algo) / 1000000000 << " sec" << endl;

  // finalize post-convergence labor disutility once
  HHfinalize(starttime, nthrds, dataOLG);

  // populate period-view broadcast matrices once for export
  wv.rowwise() = w;
  if (updated_prices) {
    rv.rowwise() = r;
    if (budget_bal == 3) {
      tauCv.rowwise() = tauC;
    }
  }

  // convert cohort-view variables back to period-view variables
  coh2per_into(Az, Av);
  coh2per_into(Consz, Consv);
  coh2per_into(lambdaz, lambdav);
  coh2per_into(Savz, Savv);
  coh2per_into(dis_totz, dis_totv);
  coh2per_into(ellz, ellv);
  coh2per_into(pcz, pcv);
  coh2per_into(yz, yv);

  return export2R(dataOLG);
}
