// PESTO: Scalable Tools for Estimation of Parameters
// Core ensemble solution kernel (ported from PEST++ EnsembleMethodUtils.cpp,
// which is public domain under CC0 1.0)
// Copyright (c) 2026 Max Moldovan. MIT licence, see LICENSE.

#include <Rcpp.h>
#include <RcppEigen.h>
#include "thin_svd.h"
#include "input_checks.h"

// [[Rcpp::depends(RcppEigen)]]

using namespace Rcpp;
using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::DiagonalMatrix;

// The GLM step, on checked inputs. `obs_resid` and `par_resid` have one column per
// member to update; these need not be the members the anomalies come from.
static MatrixXd glm_step(
    MatrixXd par_diff, MatrixXd obs_diff, MatrixXd obs_resid,
    const MatrixXd& par_resid, const VectorXd& weights, const MatrixXd& Am,
    double cur_lam, double eigthresh, bool use_approx, int iter,
    double reg_factor)
{
    int num_reals = par_diff.cols();
    double scale = 1.0 / std::sqrt(static_cast<double>(num_reals - 1));

    // Create diagonal matrices
    DiagonalMatrix<double, Eigen::Dynamic> W = weights.asDiagonal();

    // Scale residuals by weights
    obs_resid = W * obs_resid;

    // Scale differences
    obs_diff = scale * (W * obs_diff);
    par_diff = scale * par_diff;

    // SVD of scaled observation difference matrix
    // Using Eigen's BDCSVD for better performance on large matrices
    ThinSVD svd = thin_svd(obs_diff);
    VectorXd s = svd.singularValues();
    MatrixXd U = svd.matrixU();
    MatrixXd V = svd.matrixV();

    // Apply eigenvalue threshold
    int maxsing = s.size();
    if (eigthresh > 0) {
        double thresh = eigthresh * s(0);
        for (int i = 0; i < s.size(); ++i) {
            if (s(i) < thresh) {
                maxsing = i;
                break;
            }
        }
        if (maxsing < s.size()) {
            s.conservativeResize(maxsing);
            U.conservativeResize(Eigen::NoChange, maxsing);
            V.conservativeResize(Eigen::NoChange, maxsing);
        }
    }

    // Compute inverse term: (s^2 + (lambda+1)*I)^{-1}
    VectorXd s2 = s.cwiseProduct(s);
    VectorXd ivec = (VectorXd::Ones(s2.size()) * (cur_lam + 1.0) + s2).cwiseInverse();

    // Upgrade 1: standard GLM update
    MatrixXd X1 = U.transpose() * obs_resid;
    MatrixXd X2 = ivec.asDiagonal() * X1;
    MatrixXd X3 = V * s.asDiagonal() * X2;
    MatrixXd upgrade_1 = -1.0 * par_diff * X3;
    upgrade_1.transposeInPlace();

    // Upgrade 2: null-space correction (if not using approximation and iter > 1)
    if (!use_approx && iter > 1 && Am.rows() > 0 && Am.cols() > 0) {
        MatrixXd x4 = Am.transpose() * par_resid;
        MatrixXd x5 = Am * x4;
        MatrixXd x6 = par_diff.transpose() * x5;
        MatrixXd x7 = V * ivec.asDiagonal() * V.transpose() * x6;
        MatrixXd upgrade_2 = -1.0 * (par_diff * x7);
        if (reg_factor >= 0) {
            upgrade_1 = upgrade_1 + (reg_factor * upgrade_2.transpose());
        } else {
            upgrade_1 = upgrade_1 + upgrade_2.transpose();
        }
    }

    return upgrade_1;
}


//' Ensemble Solution Kernel (GLM form)
//'
//' Implements the core IES ensemble update equation using the
//' Gauss-Levenberg-Marquardt (GLM) formulation from Chen & Oliver (2013).
//' This is the computational hotspot of the iterative ensemble smoother.
//'
//' The update equation solves:
//' \deqn{\Delta\theta = -\Delta\theta' V s (s^2 + \lambda I)^{-1} U^T r}
//' where the SVD is performed on the scaled observation difference matrix.
//'
//' @param par_diff Matrix (npar x nreal). Parameter anomalies (deviations from mean).
//' @param obs_diff Matrix (nobs x nreal). Observation anomalies.
//' @param obs_resid Matrix (nobs x nreal). Observation residuals, simulated
//'   minus observed (`sim - obs`).
//' @param par_resid Matrix (npar x nreal). Parameter residuals (par - prior mean).
//' @param weights Numeric vector (nobs). Observation weights (1/sqrt(variance)).
//' @param parcov_inv Numeric vector (npar). Diagonal of inverse parameter covariance.
//' @param Am Matrix (npar x nreal-1). Random Am matrix for upgrade_2 (optional).
//' @param cur_lam Numeric. Current Marquardt lambda.
//' @param eigthresh Numeric. Eigenvalue truncation threshold (0-1).
//' @param use_approx Logical. If TRUE, skip upgrade_2 (prior-scaling correction).
//' @param use_prior_scaling Logical. Deprecated: `TRUE` gives a warning and
//'   changes nothing.
//' @param iter Integer. Current iteration number.
//' @param reg_factor Numeric. Regularisation factor for upgrade_2 blending.
//' @return Matrix (nreal x npar). Parameter upgrade vectors, one row per
//'   realisation. Add them to the ensemble: `par_new = par_old + upgrade`.
//'   With residuals of the opposite sign (`obs - sim`), subtract them instead.
//' @examples
//' set.seed(1L)
//' npar  <- 4L
//' nreal <- 20L
//' nobs  <- 30L
//' par_diff  <- matrix(rnorm(npar * nreal), npar, nreal)
//' obs_diff  <- matrix(rnorm(nobs * nreal), nobs, nreal)
//' obs_resid <- matrix(rnorm(nobs * nreal, sd = 0.5), nobs, nreal)
//' par_resid <- matrix(rnorm(npar * nreal, sd = 0.1), npar, nreal)
//' weights    <- rep(1, nobs)
//' parcov_inv <- rep(1, npar)
//' Am         <- matrix(0, 0, 0)
//' upgrade <- ensemble_solution(
//'   par_diff   = par_diff,
//'   obs_diff   = obs_diff,
//'   obs_resid  = obs_resid,
//'   par_resid  = par_resid,
//'   weights    = weights,
//'   parcov_inv = parcov_inv,
//'   Am         = Am,
//'   cur_lam    = 1.0
//' )
//' dim(upgrade)
//' @export
// [[Rcpp::export]]
Eigen::MatrixXd ensemble_solution(
    Eigen::MatrixXd par_diff,
    Eigen::MatrixXd obs_diff,
    Eigen::MatrixXd obs_resid,
    Eigen::MatrixXd par_resid,
    Eigen::VectorXd weights,
    Eigen::VectorXd parcov_inv,
    Eigen::MatrixXd Am,
    double cur_lam,
    double eigthresh = 1e-6,
    bool use_approx = true,
    bool use_prior_scaling = false,
    int iter = 1,
    double reg_factor = -1.0)
{
    pesto::check_glm(par_diff, obs_diff, obs_resid, par_resid, weights,
                     parcov_inv, Am, cur_lam, eigthresh, use_approx, iter);
    if (use_prior_scaling) pesto::warn_prior_scaling();

    return glm_step(par_diff, obs_diff, obs_resid, par_resid, weights, Am,
                    cur_lam, eigthresh, use_approx, iter, reg_factor);
}

// The same step for members that did not supply the anomalies: the cross-fitted
// update calls it once for each fold.
// [[Rcpp::export(.ensemble_solution_held_out)]]
Eigen::MatrixXd ensemble_solution_held_out(
    Eigen::MatrixXd par_diff,
    Eigen::MatrixXd obs_diff,
    Eigen::MatrixXd obs_resid,
    Eigen::VectorXd weights,
    double cur_lam,
    double eigthresh)
{
    pesto::check_anomalies(par_diff, obs_diff);
    pesto::check_min_dim(obs_resid, "obs_resid", 1, 1);
    pesto::check_dim(obs_resid, "obs_resid", obs_diff.rows(), obs_resid.cols());
    pesto::check_finite(obs_resid, "obs_resid");
    pesto::check_length(weights, "weights", obs_diff.rows());
    pesto::check_finite(weights, "weights");
    pesto::check_damping(cur_lam);
    pesto::check_eigthresh(eigthresh);
    return glm_step(par_diff, obs_diff, obs_resid, MatrixXd(), weights,
                    MatrixXd(), cur_lam, eigthresh, true, 1, -1.0);
}


//' Ensemble Solution Kernel (MDA / Evensen form)
//'
//' Implements the Multiple Data Assimilation (MDA) update from
//' Evensen (2018), Section 14.3.2. Uses low-rank representation
//' of the error covariance.
//'
//' @param par_diff Matrix (npar x nreal). Parameter anomalies.
//' @param obs_diff Matrix (nobs x nreal). Observation anomalies.
//' @param obs_resid Matrix (nobs x nreal). Observation residuals, simulated
//'   minus observed (`sim - obs`).
//' @param obs_err Matrix (nobs x nreal). Observation error realisations.
//' @param cur_lam Numeric. Inflation factor.
//' @param eigthresh Numeric. Eigenvalue truncation threshold.
//' @return Matrix (nreal x npar). Parameter upgrade vectors. Add them to the
//'   ensemble: `par_new = par_old + upgrade`.
//' @examples
//' set.seed(1L)
//' npar  <- 4L
//' nreal <- 20L
//' nobs  <- 30L
//' par_diff  <- matrix(rnorm(npar * nreal), npar, nreal)
//' obs_diff  <- matrix(rnorm(nobs * nreal), nobs, nreal)
//' obs_resid <- matrix(rnorm(nobs * nreal, sd = 0.5), nobs, nreal)
//' obs_err   <- matrix(rnorm(nobs * nreal, sd = 0.5), nobs, nreal)
//' upgrade <- ensemble_solution_mda(
//'   par_diff  = par_diff,
//'   obs_diff  = obs_diff,
//'   obs_resid = obs_resid,
//'   obs_err   = obs_err,
//'   cur_lam   = 1.0
//' )
//' dim(upgrade)
//' @export
// [[Rcpp::export]]
Eigen::MatrixXd ensemble_solution_mda(
    Eigen::MatrixXd par_diff,
    Eigen::MatrixXd obs_diff,
    Eigen::MatrixXd obs_resid,
    Eigen::MatrixXd obs_err,
    double cur_lam = 1.0,
    double eigthresh = 1e-6)
{
    pesto::check_ensemble(par_diff, obs_diff, obs_resid);
    pesto::check_dim(obs_err, "obs_err", obs_diff.rows(), obs_diff.cols());
    pesto::check_finite(obs_err, "obs_err");
    pesto::check_finite(cur_lam, "cur_lam");
    if (cur_lam < 0) Rcpp::stop("`cur_lam` must not be negative.");
    pesto::check_eigthresh(eigthresh);

    // Low rank Cee - Section 14.3.2 Evensen Book
    obs_err = obs_err.colwise() - obs_err.rowwise().mean();
    obs_err = std::sqrt(cur_lam) * obs_err;

    // First SVD on obs_diff
    ThinSVD svd0 = thin_svd(obs_diff);
    VectorXd s0 = svd0.singularValues();
    MatrixXd U0 = svd0.matrixU();
    if (s0(0) <= 0.0) {
        // The outputs do not vary, so they say nothing about the parameters.
        return MatrixXd::Zero(par_diff.cols(), par_diff.rows());
    }

    // Apply threshold
    int maxsing = s0.size();
    if (eigthresh > 0) {
        double thresh = eigthresh * s0(0);
        for (int i = 0; i < s0.size(); ++i) {
            if (s0(i) < thresh) { maxsing = i; break; }
        }
        s0.conservativeResize(maxsing);
        U0.conservativeResize(Eigen::NoChange, maxsing);
    }

    MatrixXd s0_i = s0.cwiseInverse().asDiagonal();
    MatrixXd X0 = s0_i * U0.transpose() * obs_err;

    // Second SVD
    ThinSVD svd1 = thin_svd(X0);
    VectorXd s1 = svd1.singularValues();
    MatrixXd U1 = svd1.matrixU();

    VectorXd s1_2 = s1.cwiseProduct(s1);
    VectorXd s1_2i = (VectorXd::Ones(s1_2.size()) + s1_2).cwiseInverse();

    MatrixXd X1 = U0 * s0_i * U1;
    MatrixXd X4 = s1_2i.asDiagonal() * X1.transpose();
    MatrixXd X2 = X4 * obs_resid;
    MatrixXd X3 = X1 * X2;
    X3 = obs_diff.transpose() * X3;

    MatrixXd upgrade = -1.0 * par_diff * X3;
    upgrade.transposeInPlace();

    return upgrade;
}


//' Compute Phi (Objective Function) for Ensemble
//'
//' Calculates the weighted sum of squared residuals for each
//' realisation in the ensemble.
//'
//' @param residuals Matrix (nobs x nreal). Observation residuals.
//' @param weights Numeric vector (nobs). Observation weights.
//' @return Numeric vector (nreal). Phi value per realisation.
//' @examples
//' set.seed(1L)
//' residuals <- matrix(rnorm(5 * 4), 5, 4)
//' weights   <- rep(1, 5)
//' phi <- compute_phi(residuals, weights)
//' length(phi)
//' phi
//' @export
// [[Rcpp::export]]
Eigen::VectorXd compute_phi(
    const Eigen::MatrixXd& residuals,
    const Eigen::VectorXd& weights)
{
    pesto::check_length(weights, "weights", residuals.rows());

    int nreal = residuals.cols();
    VectorXd phi(nreal);

    VectorXd w2 = weights.cwiseProduct(weights);

    for (int i = 0; i < nreal; ++i) {
        VectorXd r = residuals.col(i);
        phi(i) = r.cwiseProduct(w2).dot(r);
    }

    return phi;
}
