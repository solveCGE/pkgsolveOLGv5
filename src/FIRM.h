#pragma once

RowArrayXd fY(const Eigen::Ref<const RowArrayXd>& K, const Eigen::Ref<const RowArrayXd>& L, const Eigen::Ref<const RowArrayXd>& TFP, double alpha);
RowArrayXd MPK(const Eigen::Ref<const RowArrayXd>& K, const Eigen::Ref<const RowArrayXd>& L, const Eigen::Ref<const RowArrayXd>& TFP, double alpha);
RowArrayXd MPKinv(const Eigen::Ref<const RowArrayXd>& MPKin, const Eigen::Ref<const RowArrayXd>& L, const Eigen::Ref<const RowArrayXd>& TFP, double alpha);
RowArrayXd MPL(const Eigen::Ref<const RowArrayXd>& K, const Eigen::Ref<const RowArrayXd>& L, const Eigen::Ref<const RowArrayXd>& TFP, double alpha);

RowArrayXd rdemand(const Eigen::Ref<const RowArrayXd>& assetsupply, DataOLG& dataOLG, int maxiter = 20, double tol = 1e-6, bool verbose = false);
