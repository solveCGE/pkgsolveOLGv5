#pragma once

Eigen::ArrayXd lifeexpect(const Eigen::Map<Eigen::ArrayXd>& gamv);
void compdemo(DataOLG& dataOLG);
List solveOLG_(int starttime, int maxiter, double tol, double damping_budget, double damping_assets, double damping_ab, double damping_r, double damping_new_assets, int nthrds, List dataOLGin);
