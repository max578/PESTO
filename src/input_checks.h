// Shape, size and finiteness checks for the exported kernels. Eigen does not
// check these itself in a release build: a mismatch reads outside the input.
#ifndef PESTO_INPUT_CHECKS_H
#define PESTO_INPUT_CHECKS_H

#include <RcppEigen.h>

namespace pesto {

typedef Eigen::Ref<const Eigen::MatrixXd, 0, Eigen::OuterStride<> > MatRef;

inline void check_min_dim(const MatRef& x, const char* name, int min_rows,
                          int min_cols) {
    if (x.rows() < min_rows) {
        Rcpp::stop("`%s` must have at least %d %s; it has %d.", name, min_rows,
                   min_rows == 1 ? "row" : "rows", (int) x.rows());
    }
    if (x.cols() < min_cols) {
        Rcpp::stop("`%s` must have at least %d %s; it has %d.", name, min_cols,
                   min_cols == 1 ? "column" : "columns", (int) x.cols());
    }
}

inline void check_dim(const MatRef& x, const char* name, Eigen::Index rows,
                      Eigen::Index cols) {
    if (x.rows() != rows || x.cols() != cols) {
        Rcpp::stop("`%s` must be a %d x %d matrix to match the other inputs; "
                   "it is %d x %d.", name, (int) rows, (int) cols,
                   (int) x.rows(), (int) x.cols());
    }
}

inline void check_length(const Eigen::VectorXd& x, const char* name,
                         Eigen::Index n) {
    if (x.size() != n) {
        Rcpp::stop("`%s` must have length %d to match the other inputs; "
                   "it has length %d.", name, (int) n, (int) x.size());
    }
}

inline void check_finite(const MatRef& x, const char* name) {
    if (!x.allFinite()) {
        Rcpp::stop("`%s` must hold only finite numbers.", name);
    }
}

inline void check_finite(double x, const char* name) {
    if (!std::isfinite(x)) {
        Rcpp::stop("`%s` must be a finite number.", name);
    }
}

// Damping `cur_lam + 1` must be positive for the update to be defined.
inline void check_damping(double cur_lam) {
    check_finite(cur_lam, "cur_lam");
    if (cur_lam <= -1.0) Rcpp::stop("`cur_lam` must be greater than -1.");
}

// A fraction of the largest singular value: 1 or more would drop them all.
inline void check_eigthresh(double eigthresh) {
    if (!(eigthresh >= 0.0 && eigthresh < 1.0)) {
        Rcpp::stop("`eigthresh` must be at least 0 and less than 1.");
    }
}

inline void warn_prior_scaling() {
    Rcpp::warning("`use_prior_scaling` is deprecated and changes nothing. It "
                  "used to return a wrong update.");
}

inline void check_anomalies(const Eigen::MatrixXd& par_diff,
                            const Eigen::MatrixXd& obs_diff) {
    check_min_dim(par_diff, "par_diff", 1, 2);
    check_min_dim(obs_diff, "obs_diff", 1, 2);
    check_dim(obs_diff, "obs_diff", obs_diff.rows(), par_diff.cols());
    check_finite(par_diff, "par_diff");
    check_finite(obs_diff, "obs_diff");
}

// Inputs shared by every ensemble update: anomalies and residuals.
inline void check_ensemble(const Eigen::MatrixXd& par_diff,
                           const Eigen::MatrixXd& obs_diff,
                           const Eigen::MatrixXd& obs_resid) {
    check_anomalies(par_diff, obs_diff);
    check_dim(obs_resid, "obs_resid", obs_diff.rows(), par_diff.cols());
    check_finite(obs_resid, "obs_resid");
}

// Inputs of the Gauss-Levenberg-Marquardt kernels. `Am` is read only when the
// null-space correction runs.
inline void check_glm(const Eigen::MatrixXd& par_diff,
                      const Eigen::MatrixXd& obs_diff,
                      const Eigen::MatrixXd& obs_resid,
                      const Eigen::MatrixXd& par_resid,
                      const Eigen::VectorXd& weights,
                      const Eigen::VectorXd& parcov_inv,
                      const Eigen::MatrixXd& Am, double cur_lam,
                      double eigthresh, bool use_approx, int iter) {
    check_ensemble(par_diff, obs_diff, obs_resid);
    check_dim(par_resid, "par_resid", par_diff.rows(), par_diff.cols());
    check_length(weights, "weights", obs_diff.rows());
    check_length(parcov_inv, "parcov_inv", par_diff.rows());
    check_finite(par_resid, "par_resid");
    check_finite(weights, "weights");
    check_finite(parcov_inv, "parcov_inv");
    check_damping(cur_lam);
    check_eigthresh(eigthresh);
    if (!use_approx && iter > 1 && Am.rows() > 0 && Am.cols() > 0) {
        check_dim(Am, "Am", par_diff.rows(), Am.cols());
        check_finite(Am, "Am");
    }
}

// Training data of the surrogates. Two points are needed to estimate a length
// scale or a variance from the data.
inline void check_training(const Eigen::MatrixXd& X, const Eigen::MatrixXd& Y,
                           bool estimates) {
    check_min_dim(X, "X_train", 1, 1);
    check_min_dim(Y, "Y_train", 1, 1);
    check_dim(Y, "Y_train", X.rows(), Y.cols());
    if (estimates && X.rows() < 2) {
        Rcpp::stop("`X_train` must have at least 2 rows when the "
                   "hyperparameters are estimated from the data.");
    }
    check_finite(X, "X_train");
    check_finite(Y, "Y_train");
}

}  // namespace pesto

#endif
