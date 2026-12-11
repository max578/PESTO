// Thin SVD, both factors. From version 5, Eigen takes the options as a template
// argument and deprecates the constructor argument that earlier versions need.
#ifndef PESTO_THIN_SVD_H
#define PESTO_THIN_SVD_H

#include <RcppEigen.h>

#if EIGEN_MAJOR_VERSION >= 5
typedef Eigen::BDCSVD<Eigen::MatrixXd, Eigen::ComputeThinU | Eigen::ComputeThinV> ThinSVD;
inline ThinSVD thin_svd(const Eigen::MatrixXd& x) { return ThinSVD(x); }
#else
typedef Eigen::BDCSVD<Eigen::MatrixXd> ThinSVD;
inline ThinSVD thin_svd(const Eigen::MatrixXd& x) {
    return ThinSVD(x, Eigen::ComputeThinU | Eigen::ComputeThinV);
}
#endif

#endif
