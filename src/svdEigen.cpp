#include <RcppEigen.h>

namespace {

template <typename SvdType>
Rcpp::List extractSVDResult(const SvdType &svd, bool uFlag, bool vFlag) {
  Rcpp::List result;

  result["d"] = svd.singularValues();

  if (uFlag) {
    result["u"] = svd.matrixU();
  }
  if (vFlag) {
    result["v"] = svd.matrixV();
  }

  return result;
}

#if EIGEN_VERSION_AT_LEAST(5, 0, 0)
template <int Options>
Rcpp::List runBDCSVD(const Eigen::MatrixXd &A, bool uFlag, bool vFlag) {
  Eigen::BDCSVD<Eigen::MatrixXd, Options> svd(A);
  return extractSVDResult(svd, uFlag, vFlag);
}
#endif

} // namespace

// [[Rcpp::depends(RcppEigen)]]
// [[Rcpp::export]]
Rcpp::List svdEigen(const Eigen::MatrixXd &A, bool uFlag = true, bool vFlag = true) {
#if EIGEN_VERSION_AT_LEAST(5, 0, 0)
  if (uFlag && vFlag) {
    return runBDCSVD<Eigen::ComputeThinU | Eigen::ComputeThinV>(A, true, true);
  } else if (uFlag) {
    return runBDCSVD<Eigen::ComputeThinU>(A, true, false);
  } else if (vFlag) {
    return runBDCSVD<Eigen::ComputeThinV>(A, false, true);
  } else {
    return runBDCSVD<0>(A, false, false);
  }
#else
  int computeOptions = 0;

  if (uFlag) {
    computeOptions |= Eigen::ComputeThinU;
  }
  if (vFlag) {
    computeOptions |= Eigen::ComputeThinV;
  }

  Eigen::BDCSVD<Eigen::MatrixXd> svd(A, computeOptions);
  return extractSVDResult(svd, uFlag, vFlag);
#endif
}
