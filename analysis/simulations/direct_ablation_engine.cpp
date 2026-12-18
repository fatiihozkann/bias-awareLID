#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
using namespace Rcpp;

// Exact complete-data two-group implementation of Equation 5 (Q3_weighted_z)
// across all p*(p - 1)/2 upper-triangular item pairs and B permutation columns.
// Column ix[, 0] contains 1-based row indices for Group 1; columns 1..B contain
// permuted Group 1 index sets of identical size n1.
// [[Rcpp::export]]
NumericMatrix direct_het_two_group(NumericMatrix x, IntegerMatrix ix) {
  const int n = x.nrow();
  const int p = x.ncol();
  const int n1 = ix.nrow();
  const int n2 = n - n1;
  const int n_cols = ix.ncol();
  if (n1 < 2 || n2 < 2) stop("Both groups must have at least 2 observations.");
  const int m_pairs = p * (p - 1) / 2;
  const int k_stats = p + p * (p + 1) / 2;

  // Store column-major per-row sufficient vectors [x_j, x_j * x_l (l <= j)]
  std::vector<double> obs_vec(static_cast<size_t>(k_stats) * n);
  std::vector<double> tot(k_stats, 0.0);
  std::vector<double> s1(k_stats), s2(k_stats);

  for (int i = 0; i < n; ++i) {
    int t = 0;
    double* row_ptr = &obs_vec[static_cast<size_t>(i) * k_stats];
    for (int j = 0; j < p; ++j) {
      double vj = x(i, j);
      row_ptr[t] = vj;
      tot[t] += vj;
      ++t;
    }
    for (int j = 0; j < p; ++j) {
      double vj = x(i, j);
      for (int l = 0; l <= j; ++l) {
        double prod = vj * x(i, l);
        row_ptr[t] = prod;
        tot[t] += prod;
        ++t;
      }
    }
  }

  const double w1 = std::max(1, n1 - 3);
  const double w2 = std::max(1, n2 - 3);
  const double W = w1 + w2;
  const double invW = 1.0 / W;
  const double sd1 = std::sqrt(std::max(1e-8, 1.0 / w1 - invW));
  const double sd2 = std::sqrt(std::max(1e-8, 1.0 / w2 - invW));

  NumericMatrix out(m_pairs, n_cols);
  for (int c = 0; c < n_cols; ++c) {
    std::fill(s1.begin(), s1.end(), 0.0);
    for (int r = 0; r < n1; ++r) {
      int row = ix(r, c) - 1;
      if (row < 0 || row >= n) stop("Row index out of bounds.");
      const double* row_ptr = &obs_vec[static_cast<size_t>(row) * k_stats];
      for (int h = 0; h < k_stats; ++h) s1[h] += row_ptr[h];
    }
    for (int h = 0; h < k_stats; ++h) s2[h] = tot[h] - s1[h];

    auto group_z = [&](const std::vector<double>& u, double m, int j, int l) -> double {
      int jj_off = p + j * (j + 1) / 2;
      int ll_off = p + l * (l + 1) / 2;
      double var_j = u[jj_off + j] - u[j] * u[j] / m;
      double var_l = u[ll_off + l] - u[l] * u[l] / m;
      double denom = std::sqrt(var_j * var_l);
      if (!(denom > 0.0)) return NA_REAL;
      double r = (u[jj_off + l] - u[j] * u[l] / m) / denom;
      r = std::max(-0.9999, std::min(0.9999, r));
      return std::atanh(r);
    };

    int pair_idx = 0;
    for (int j = 1; j < p; ++j) {
      for (int l = 0; l < j; ++l) {
        double z1 = group_z(s1, static_cast<double>(n1), j, l);
        double z2 = group_z(s2, static_cast<double>(n2), j, l);
        if (NumericVector::is_na(z1) || NumericVector::is_na(z2)) {
          out(pair_idx, c) = NA_REAL;
        } else {
          double zbar = (w1 * z1 + w2 * z2) * invW;
          double h1 = std::abs(z1 - zbar) / sd1;
          double h2 = std::abs(z2 - zbar) / sd2;
          out(pair_idx, c) = std::max(h1, h2);
        }
        ++pair_idx;
      }
    }
  }
  return out;
}
