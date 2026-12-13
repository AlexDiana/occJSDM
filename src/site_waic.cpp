#include <RcppArmadillo.h>
#include <cmath>
#include <limits>
#include <vector>
#include "count.h"

namespace {
double log_add(double a, double b) {
  if (a == -std::numeric_limits<double>::infinity()) return b;
  if (b == -std::numeric_limits<double>::infinity()) return a;
  return std::max(a, b) + std::log1p(std::exp(-std::abs(a - b)));
}

double log_sigmoid(double x) {
  return -std::max(-x, 0.0) - std::log1p(std::exp(-std::abs(x)));
}
}

// Integrate one complete site's community likelihood, not specieswise
// marginals. The R caller has already summed occupancy/collection states
// into log_g0/log_g1 and supplies standard-normal tensor quadrature.
// [[Rcpp::export]]
arma::vec site_loglik_cpp(const arma::mat& eta,
                         const arma::mat& log_g0,
                         const arma::mat& log_g1,
                         const arma::mat& loadings,
                         const arma::mat& nodes,
                         const arma::vec& log_weights) {
  if (eta.n_rows != log_g0.n_rows || eta.n_cols != log_g0.n_cols ||
      eta.n_rows != log_g1.n_rows || eta.n_cols != log_g1.n_cols ||
      loadings.n_cols != eta.n_cols || nodes.n_cols != loadings.n_rows ||
      nodes.n_rows != log_weights.n_elem || nodes.n_rows == 0) {
    Rcpp::stop("Incompatible site likelihood dimensions.");
  }
  const arma::mat shifts = nodes * loadings;
  arma::vec result(eta.n_rows);
  for (arma::uword i = 0; i < eta.n_rows; ++i) {
    Rcpp::checkUserInterrupt();
    double total = -std::numeric_limits<double>::infinity();
    for (arma::uword k = 0; k < nodes.n_rows; ++k) {
      double conditional = log_weights(k);
      for (arma::uword j = 0; j < eta.n_cols; ++j) {
        const double predictor = eta(i, j) + shifts(k, j);
        conditional += log_add(log_sigmoid(-predictor) + log_g0(i, j),
                               log_sigmoid(predictor) + log_g1(i, j));
      }
      total = log_add(total, conditional);
    }
    result(i) = total;
  }
  return result;
}

// The same integral for a count fit. A site's sample rows share its predictor
// and its factor scores, so the factor is integrated once over the product of
// the negative-binomial probabilities of all the site's rows and species. Row
// r belongs to site row_site(r) (1-based row of eta) and has log mean
// eta + shift + log_effort(r); size holds one size per species. A missing
// count (NA) gives a factor of 1, so a site with none observed scores 0.
// [[Rcpp::export]]
arma::vec site_loglik_count_cpp(const arma::mat& eta,
                               const arma::mat& y,
                               const Rcpp::IntegerVector& row_site,
                               const arma::vec& log_effort,
                               const arma::vec& size,
                               const arma::mat& loadings,
                               const arma::mat& nodes,
                               const arma::vec& log_weights) {
  if (y.n_cols != eta.n_cols || size.n_elem != eta.n_cols ||
      static_cast<arma::uword>(row_site.size()) != y.n_rows ||
      log_effort.n_elem != y.n_rows ||
      loadings.n_cols != eta.n_cols || nodes.n_cols != loadings.n_rows ||
      nodes.n_rows != log_weights.n_elem || nodes.n_rows == 0) {
    Rcpp::stop("Incompatible count site likelihood dimensions.");
  }
  std::vector<std::vector<arma::uword> > rows(eta.n_rows);
  for (arma::uword r = 0; r < y.n_rows; ++r) {
    const int site = row_site[r];
    if (site == NA_INTEGER || site < 1 || static_cast<arma::uword>(site) > eta.n_rows) {
      Rcpp::stop("Count rows must name a site of eta.");
    }
    rows[site - 1].push_back(r);
  }
  const arma::mat shifts = nodes * loadings;
  arma::vec result(eta.n_rows);
  for (arma::uword i = 0; i < eta.n_rows; ++i) {
    Rcpp::checkUserInterrupt();
    double total = -std::numeric_limits<double>::infinity();
    for (arma::uword k = 0; k < nodes.n_rows; ++k) {
      double conditional = log_weights(k);
      for (arma::uword j = 0; j < eta.n_cols; ++j) {
        const double predictor = eta(i, j) + shifts(k, j);
        for (arma::uword r : rows[i]) {
          if (ISNAN(y(r, j))) continue;
          conditional += nb_logpmf(y(r, j), predictor + log_effort(r), size(j));
        }
      }
      total = log_add(total, conditional);
    }
    result(i) = total;
  }
  return result;
}

// The same integral for a shared-predictor count fit
// (countModel$occupancy = TRUE). At each quadrature node the predictor of
// species j at site i, pred = eta + shift, is the logit of occupancy, and the
// log mean of row r where present is tau0(j) + tau(j) * pred + log_effort(r).
// Each species contributes psi * prod(NB of the site's observed counts) +
// (1 - psi) * (no observed count is positive), on the log scale. With absence
// (countModel$zeros = "absence"), the counts of a present site are
// conditioned on at least one being positive: the first term is divided by
// 1 - P0, P0 the probability that every observed count is zero, and is 0
// when every observed count is zero. A species with no observed count at the
// site contributes a factor of 1.
// [[Rcpp::export]]
arma::vec site_loglik_count_occupancy_cpp(const arma::mat& eta,
                                         const arma::mat& y,
                                         const Rcpp::IntegerVector& row_site,
                                         const arma::vec& log_effort,
                                         const arma::vec& size,
                                         const arma::vec& tau0,
                                         const arma::vec& tau,
                                         const arma::mat& loadings,
                                         const arma::mat& nodes,
                                         const arma::vec& log_weights,
                                         bool absence = false) {
  if (y.n_cols != eta.n_cols || size.n_elem != eta.n_cols ||
      tau0.n_elem != eta.n_cols || tau.n_elem != eta.n_cols ||
      static_cast<arma::uword>(row_site.size()) != y.n_rows ||
      log_effort.n_elem != y.n_rows ||
      loadings.n_cols != eta.n_cols || nodes.n_cols != loadings.n_rows ||
      nodes.n_rows != log_weights.n_elem || nodes.n_rows == 0) {
    Rcpp::stop("Incompatible count site likelihood dimensions.");
  }
  std::vector<std::vector<arma::uword> > rows(eta.n_rows);
  for (arma::uword r = 0; r < y.n_rows; ++r) {
    const int site = row_site[r];
    if (site == NA_INTEGER || site < 1 || static_cast<arma::uword>(site) > eta.n_rows) {
      Rcpp::stop("Count rows must name a site of eta.");
    }
    rows[site - 1].push_back(r);
  }
  const double minus_inf = -std::numeric_limits<double>::infinity();
  const arma::mat shifts = nodes * loadings;
  arma::vec result(eta.n_rows);
  for (arma::uword i = 0; i < eta.n_rows; ++i) {
    Rcpp::checkUserInterrupt();
    double total = minus_inf;
    for (arma::uword k = 0; k < nodes.n_rows; ++k) {
      double conditional = log_weights(k);
      for (arma::uword j = 0; j < eta.n_cols; ++j) {
        const double predictor = eta(i, j) + shifts(k, j);
        const double abundance = tau0(j) + tau(j) * predictor;
        double l1 = 0.0, log_p0 = 0.0;
        bool positive = false, seen = false;
        for (arma::uword r : rows[i]) {
          if (ISNAN(y(r, j))) continue;
          seen = true;
          l1 += nb_logpmf(y(r, j), abundance + log_effort(r), size(j));
          if (y(r, j) > 0) positive = true;
          if (absence) log_p0 += nb_logpmf(0.0, abundance + log_effort(r), size(j));
        }
        if (!seen) continue;
        if (absence) {
          l1 = positive ? l1 - std::log(-std::expm1(log_p0)) : minus_inf;
        }
        const double l0 = positive ? minus_inf : 0.0;
        conditional += log_add(log_sigmoid(predictor) + l1, log_sigmoid(-predictor) + l0);
      }
      total = log_add(total, conditional);
    }
    result(i) = total;
  }
  return result;
}
