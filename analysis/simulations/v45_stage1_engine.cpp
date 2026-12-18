#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

using namespace Rcpp;

// Pure-C++ centered_W on row-subset (or full matrix) stored column-major:
// M is (n_tot x p) column-major, rows_0 is vector of 0-based row indices.
static void compute_centered_W_rows(const double* M_col,
                                    const int n_tot,
                                    const int p,
                                    const std::vector<int>& rows_0,
                                    const double* baseline_col, // nullptr => sample-mean off-diag centering
                                    std::vector<double>& C_out,
                                    std::vector<double>& Q_out,
                                    std::vector<double>& A_out,
                                    std::vector<double>& W_out,
                                    std::vector<double>& means_buf,
                                    std::vector<double>& inv_sd_buf,
                                    std::vector<double>& k_buf) {
  const int nr = static_cast<int>(rows_0.size());
  const int pp = p * p;
  C_out.assign(pp, 0.0);
  Q_out.assign(pp, 0.0);
  A_out.assign(pp, 0.0);
  W_out.assign(pp, 0.0);
  means_buf.assign(p, 0.0);
  inv_sd_buf.assign(p, 0.0);
  k_buf.assign(p, 0.0);

  for (int j = 0; j < p; ++j) {
    const double* col_j = M_col + static_cast<size_t>(j) * n_tot;
    double s = 0.0;
    for (int r = 0; r < nr; ++r) s += col_j[rows_0[r]];
    means_buf[j] = s / static_cast<double>(nr);
  }

  for (int j = 0; j < p; ++j) {
    const double* col_j = M_col + static_cast<size_t>(j) * n_tot;
    const double mj = means_buf[j];
    double sxx = 0.0;
    for (int r = 0; r < nr; ++r) {
      double d = col_j[rows_0[r]] - mj;
      sxx += d * d;
    }
    inv_sd_buf[j] = (sxx > 0.0) ? (1.0 / std::sqrt(sxx)) : 0.0;
    C_out[j + j * p] = (sxx > 0.0) ? 1.0 : NA_REAL;
  }

  double sum_ut = 0.0;
  int cnt_ut = 0;
  for (int j = 0; j < p; ++j) {
    const double* col_j = M_col + static_cast<size_t>(j) * n_tot;
    const double mj = means_buf[j];
    const double isj = inv_sd_buf[j];
    for (int l = j + 1; l < p; ++l) {
      const double* col_l = M_col + static_cast<size_t>(l) * n_tot;
      const double ml = means_buf[l];
      const double isl = inv_sd_buf[l];
      double rval = NA_REAL;
      if (isj > 0.0 && isl > 0.0) {
        double sxy = 0.0;
        for (int r = 0; r < nr; ++r) {
          int idx = rows_0[r];
          sxy += (col_j[idx] - mj) * (col_l[idx] - ml);
        }
        rval = sxy * isj * isl;
        if (rval > 1.0) rval = 1.0;
        if (rval < -1.0) rval = -1.0;
        sum_ut += rval;
        ++cnt_ut;
      }
      C_out[j + l * p] = rval;
      C_out[l + j * p] = rval;
    }
  }

  const double cb = (baseline_col == nullptr && cnt_ut > 0) ? (sum_ut / cnt_ut) : 0.0;
  for (int j = 0; j < p; ++j) {
    for (int l = j + 1; l < p; ++l) {
      double cij = C_out[j + l * p];
      double qij = (baseline_col == nullptr) ? (cij - cb) : (cij - baseline_col[j + l * p]);
      double aij = std::abs(qij);
      Q_out[j + l * p] = qij;
      Q_out[l + j * p] = qij;
      A_out[j + l * p] = aij;
      A_out[l + j * p] = aij;
      k_buf[j] += aij;
      k_buf[l] += aij;
    }
  }

  for (int j = 0; j < p; ++j) {
    for (int l = j + 1; l < p; ++l) {
      double lij = 0.0;
      const double* aj = A_out.data() + j * p;
      const double* al = A_out.data() + l * p;
      for (int u = 0; u < p; ++u) lij += aj[u] * al[u];
      double kmin = (k_buf[j] < k_buf[l]) ? k_buf[j] : k_buf[l];
      double aij = A_out[j + l * p];
      double wij = (lij + aij) / (kmin + 1.0 - aij);
      W_out[j + l * p] = wij;
      W_out[l + j * p] = wij;
    }
  }
}

// Orthonormalize columns of D (n x k) via modified Gram-Schmidt (2 passes)
// and residualize X (n x p) in place: E = X - Q (Q' X)
static void ols_residualize_inplace(std::vector<double>& D, int n, int k,
                                    std::vector<double>& X, int p) {
  std::vector<int> active_cols;
  active_cols.reserve(k);
  for (int c = 0; c < k; ++c) {
    double* dc = D.data() + static_cast<size_t>(c) * n;
    for (int pass = 0; pass < 2; ++pass) {
      for (int ac : active_cols) {
        const double* qa = D.data() + static_cast<size_t>(ac) * n;
        double dot = 0.0;
        for (int i = 0; i < n; ++i) dot += qa[i] * dc[i];
        for (int i = 0; i < n; ++i) dc[i] -= dot * qa[i];
      }
    }
    double norm2 = 0.0;
    for (int i = 0; i < n; ++i) norm2 += dc[i] * dc[i];
    if (norm2 > 1e-24) {
      double inv_norm = 1.0 / std::sqrt(norm2);
      for (int i = 0; i < n; ++i) dc[i] *= inv_norm;
      active_cols.push_back(c);
    }
  }

  for (int j = 0; j < p; ++j) {
    double* xj = X.data() + static_cast<size_t>(j) * n;
    for (int ac : active_cols) {
      const double* qa = D.data() + static_cast<size_t>(ac) * n;
      double dot = 0.0;
      for (int i = 0; i < n; ++i) dot += qa[i] * xj[i];
      for (int i = 0; i < n; ++i) xj[i] -= dot * qa[i];
    }
  }
}

static NumericMatrix vec_to_nummat(const std::vector<double>& v, int nr, int nc) {
  NumericMatrix out(nr, nc);
  std::copy(v.begin(), v.end(), out.begin());
  return out;
}

// Parity helper: compute centered_W on a matrix in C++
// [[Rcpp::export]]
List cpp_centered_W_parity(NumericMatrix M,
                           Nullable<NumericMatrix> baseline = R_NilValue) {
  const int n = M.nrow();
  const int p = M.ncol();
  std::vector<int> all_rows(n);
  for (int i = 0; i < n; ++i) all_rows[i] = i;

  std::vector<double> bl_buf;
  const double* bl_ptr = nullptr;
  if (baseline.isNotNull()) {
    NumericMatrix bm(baseline);
    bl_buf.assign(bm.begin(), bm.end());
    bl_ptr = bl_buf.data();
  }

  std::vector<double> C, Q, A, W, mb, isb, kb;
  compute_centered_W_rows(M.begin(), n, p, all_rows, bl_ptr, C, Q, A, W, mb, isb, kb);
  return List::create(
    Named("W") = vec_to_nummat(W, p, p),
    Named("A") = vec_to_nummat(A, p, p),
    Named("Q") = vec_to_nummat(Q, p, p),
    Named("C") = vec_to_nummat(C, p, p)
  );
}

// Parity helper: evaluate one permuted residual matrix Xp (both pooled and hybrid)
// [[Rcpp::export]]
List cpp_perm_one_draw_parity(NumericMatrix Xp, List gidx_list) {
  const int n = Xp.nrow();
  const int p = Xp.ncol();
  std::vector<int> all_rows(n);
  for (int i = 0; i < n; ++i) all_rows[i] = i;
  std::vector<double> C, Q, A, W, Cg, Qg, Ag, Wg, mb, isb, kb;
  compute_centered_W_rows(Xp.begin(), n, p, all_rows, nullptr, C, Q, A, W, mb, isb, kb);
  std::vector<double> hw = W, ha = A;
  const int G = gidx_list.size();
  for (int g = 0; g < G; ++g) {
    IntegerVector gr = gidx_list[g];
    std::vector<int> rows0(gr.size());
    for (int i = 0; i < gr.size(); ++i) rows0[i] = gr[i] - 1;
    compute_centered_W_rows(Xp.begin(), n, p, rows0, nullptr, Cg, Qg, Ag, Wg, mb, isb, kb);
    for (int idx = 0; idx < p * p; ++idx) {
      if (Wg[idx] > hw[idx]) hw[idx] = Wg[idx];
      if (Ag[idx] > ha[idx]) ha[idx] = Ag[idx];
    }
  }
  return List::create(
    Named("pooled_W") = vec_to_nummat(W, p, p),
    Named("pooled_A") = vec_to_nummat(A, p, p),
    Named("hybrid_W") = vec_to_nummat(hw, p, p),
    Named("hybrid_A") = vec_to_nummat(ha, p, p)
  );
}

// Parity helper: evaluate one parametric draw (eta, err) exactly as .parametric_pvalues()
// [[Rcpp::export]]
List cpp_param_one_draw_parity(NumericMatrix eta,
                               NumericMatrix err,
                               NumericMatrix tL,
                               NumericMatrix tWb,
                               NumericVector nu,
                               NumericMatrix baseline,
                               List gidx_list) {
  const int n = eta.nrow();
  const int m = eta.ncol();
  const int p = tL.ncol();
  std::vector<double> X(static_cast<size_t>(n) * p, 0.0);
  for (int j = 0; j < p; ++j) {
    double nuj = nu[j];
    for (int i = 0; i < n; ++i) {
      double val = err(i, j) + nuj;
      for (int f = 0; f < m; ++f) val += eta(i, f) * tL(f, j);
      X[i + static_cast<size_t>(j) * n] = val;
    }
  }
  std::vector<double> D(static_cast<size_t>(n) * (m + 1), 1.0);
  for (int f = 0; f < m; ++f) {
    for (int i = 0; i < n; ++i) {
      double fs_val = 0.0;
      for (int j = 0; j < p; ++j) fs_val += X[i + static_cast<size_t>(j) * n] * tWb(j, f);
      D[i + static_cast<size_t>(f + 1) * n] = fs_val;
    }
  }
  ols_residualize_inplace(D, n, m + 1, X, p);

  std::vector<int> all_rows(n);
  for (int i = 0; i < n; ++i) all_rows[i] = i;
  std::vector<double> C, Q, A, W, mb, isb, kb;
  compute_centered_W_rows(X.data(), n, p, all_rows, baseline.begin(), C, Q, A, W, mb, isb, kb);
  std::vector<double> hw = W, ha = A;

  const int G = gidx_list.size();
  std::vector<double> Cg, Qg, Ag, Wg;
  for (int g = 0; g < G; ++g) {
    IntegerVector gr = gidx_list[g];
    std::vector<int> rows0(gr.size());
    for (int i = 0; i < gr.size(); ++i) rows0[i] = gr[i] - 1;
    compute_centered_W_rows(X.data(), n, p, rows0, baseline.begin(), Cg, Qg, Ag, Wg, mb, isb, kb);
    for (int idx = 0; idx < p * p; ++idx) {
      if (Wg[idx] > hw[idx]) hw[idx] = Wg[idx];
      if (Ag[idx] > ha[idx]) ha[idx] = Ag[idx];
    }
  }
  return List::create(
    Named("pooled_W") = vec_to_nummat(W, p, p),
    Named("pooled_A") = vec_to_nummat(A, p, p),
    Named("hybrid_W") = vec_to_nummat(hw, p, p),
    Named("hybrid_A") = vec_to_nummat(ha, p, p)
  );
}

// Stage-1 shuffled-column permutation p-values for all 4 arms simultaneously.
// [[Rcpp::export]]
List cpp_stage1_perm_batch(NumericMatrix Xres,
                           List gidx_list,
                           NumericMatrix obs_pooled_W,
                           NumericMatrix obs_pooled_A,
                           NumericMatrix obs_hybrid_W,
                           NumericMatrix obs_hybrid_A,
                           int B,
                           int B_ckpt,
                           double seed_dbl) {
  const uint64_t seed = static_cast<uint64_t>(seed_dbl);
  const int n = Xres.nrow();
  const int p = Xres.ncol();
  const int pp = p * p;
  const int G = gidx_list.size();
  std::vector<std::vector<int>> g_rows(G);
  for (int g = 0; g < G; ++g) {
    IntegerVector gr = gidx_list[g];
    g_rows[g].resize(gr.size());
    for (int i = 0; i < gr.size(); ++i) g_rows[g][i] = gr[i] - 1;
  }
  std::vector<int> all_rows(n);
  for (int i = 0; i < n; ++i) all_rows[i] = i;

  std::vector<int> cnt_pw(pp, 0), cnt_pq(pp, 0), cnt_hw(pp, 0), cnt_hq(pp, 0);
  std::vector<int> ck_pw, ck_pq, ck_hw, ck_hq;
  bool has_ckpt = (B_ckpt > 0 && B_ckpt < B);

  std::mt19937_64 rng(seed);
  std::vector<double> Xp(static_cast<size_t>(n) * p);
  std::vector<int> perm_buf;
  std::vector<double> C, Q, A, W, Cg, Qg, Ag, Wg, mb, isb, kb;
  std::vector<double> hw(pp), ha(pp);

  for (int b = 1; b <= B; ++b) {
    for (int g = 0; g < G; ++g) {
      const std::vector<int>& rows = g_rows[g];
      const int ng = static_cast<int>(rows.size());
      perm_buf.resize(ng);
      for (int j = 0; j < p; ++j) {
        const double* src = Xres.begin() + static_cast<size_t>(j) * n;
        double* dst = Xp.data() + static_cast<size_t>(j) * n;
        for (int i = 0; i < ng; ++i) perm_buf[i] = rows[i];
        for (int i = ng - 1; i > 0; --i) {
          std::uniform_int_distribution<int> dist(0, i);
          int k = dist(rng);
          std::swap(perm_buf[i], perm_buf[k]);
        }
        for (int i = 0; i < ng; ++i) dst[rows[i]] = src[perm_buf[i]];
      }
    }

    compute_centered_W_rows(Xp.data(), n, p, all_rows, nullptr, C, Q, A, W, mb, isb, kb);
    hw = W;
    ha = A;
    for (int g = 0; g < G; ++g) {
      compute_centered_W_rows(Xp.data(), n, p, g_rows[g], nullptr, Cg, Qg, Ag, Wg, mb, isb, kb);
      for (int idx = 0; idx < pp; ++idx) {
        if (Wg[idx] > hw[idx]) hw[idx] = Wg[idx];
        if (Ag[idx] > ha[idx]) ha[idx] = Ag[idx];
      }
    }

    for (int j = 0; j < p; ++j) {
      for (int l = j + 1; l < p; ++l) {
        int idx = j + l * p;
        if (W[idx]  >= obs_pooled_W[idx]) cnt_pw[idx] += 1;
        if (A[idx]  >= obs_pooled_A[idx]) cnt_pq[idx] += 1;
        if (hw[idx] >= obs_hybrid_W[idx]) cnt_hw[idx] += 1;
        if (ha[idx] >= obs_hybrid_A[idx]) cnt_hq[idx] += 1;
      }
    }
    if (has_ckpt && b == B_ckpt) {
      ck_pw = cnt_pw; ck_pq = cnt_pq; ck_hw = cnt_hw; ck_hq = cnt_hq;
    }
  }

  auto to_pv = [p](const std::vector<int>& cnt, int Bval) {
    NumericMatrix pv(p, p);
    std::fill(pv.begin(), pv.end(), 1.0);
    double denom = static_cast<double>(Bval + 1);
    for (int j = 0; j < p; ++j) {
      for (int l = j + 1; l < p; ++l) {
        double v = (1.0 + static_cast<double>(cnt[j + l * p])) / denom;
        pv(j, l) = v;
        pv(l, j) = v;
      }
    }
    return pv;
  };

  List out = List::create(
    Named("pv_pooled_wTO") = to_pv(cnt_pw, B),
    Named("pv_pooled_Q3")  = to_pv(cnt_pq, B),
    Named("pv_hybrid_wTO") = to_pv(cnt_hw, B),
    Named("pv_hybrid_Q3")  = to_pv(cnt_hq, B)
  );
  if (has_ckpt) {
    out["ckpt_pv_pooled_wTO"] = to_pv(ck_pw, B_ckpt);
    out["ckpt_pv_pooled_Q3"]  = to_pv(ck_pq, B_ckpt);
    out["ckpt_pv_hybrid_wTO"] = to_pv(ck_hw, B_ckpt);
    out["ckpt_pv_hybrid_Q3"]  = to_pv(ck_hq, B_ckpt);
  }
  return out;
}

// Stage-1 parametric (refit = FALSE) p-values for all 4 arms simultaneously.
// Supports diagonal OR correlated Theta via Th_half (p x p symmetric square root).
// [[Rcpp::export]]
List cpp_stage1_param_batch(int n,
                            NumericMatrix tPhalf,
                            NumericMatrix tL,
                            NumericMatrix Th_half,
                            NumericMatrix tWb,
                            NumericVector nu,
                            NumericMatrix baseline,
                            List gidx_list,
                            NumericMatrix obs_pooled_W,
                            NumericMatrix obs_pooled_A,
                            NumericMatrix obs_hybrid_W,
                            NumericMatrix obs_hybrid_A,
                            bool compute_hybrid,
                            int B,
                            int B_ckpt,
                            double seed_dbl) {
  const uint64_t seed = static_cast<uint64_t>(seed_dbl);
  const int m = tPhalf.nrow();
  const int p = tL.ncol();
  const int pp = p * p;
  const int G = gidx_list.size();
  std::vector<std::vector<int>> g_rows(G);
  for (int g = 0; g < G; ++g) {
    IntegerVector gr = gidx_list[g];
    g_rows[g].resize(gr.size());
    for (int i = 0; i < gr.size(); ++i) g_rows[g][i] = gr[i] - 1;
  }
  std::vector<int> all_rows(n);
  for (int i = 0; i < n; ++i) all_rows[i] = i;

  std::vector<double> tPtL(m * p, 0.0);
  for (int f = 0; f < m; ++f) {
    for (int j = 0; j < p; ++j) {
      double s = 0.0;
      for (int q = 0; q < m; ++q) s += tPhalf(f, q) * tL(q, j);
      tPtL[f + j * m] = s;
    }
  }

  std::vector<int> cnt_pw(pp, 0), cnt_pq(pp, 0), cnt_hw(pp, 0), cnt_hq(pp, 0);
  std::vector<int> ck_pw, ck_pq, ck_hw, ck_hq;
  bool has_ckpt = (B_ckpt > 0 && B_ckpt < B);

  std::mt19937_64 rng(seed);
  std::normal_distribution<double> z_dist(0.0, 1.0);

  std::vector<double> Z_eta(static_cast<size_t>(n) * m);
  std::vector<double> Z_err(static_cast<size_t>(n) * p);
  std::vector<double> X(static_cast<size_t>(n) * p);
  std::vector<double> D(static_cast<size_t>(n) * (m + 1));
  std::vector<double> C, Q, A, W, Cg, Qg, Ag, Wg, mb, isb, kb;
  std::vector<double> hw(pp), ha(pp);

  for (int b = 1; b <= B; ++b) {
    for (int f = 0; f < m; ++f) {
      for (int i = 0; i < n; ++i) Z_eta[i + static_cast<size_t>(f) * n] = z_dist(rng);
    }
    for (int j = 0; j < p; ++j) {
      for (int i = 0; i < n; ++i) Z_err[i + static_cast<size_t>(j) * n] = z_dist(rng);
    }

    for (int j = 0; j < p; ++j) {
      double nuj = nu[j];
      double* xj = X.data() + static_cast<size_t>(j) * n;
      for (int i = 0; i < n; ++i) xj[i] = nuj;
      for (int f = 0; f < m; ++f) {
        double c = tPtL[f + j * m];
        if (c != 0.0) {
          const double* zef = Z_eta.data() + static_cast<size_t>(f) * n;
          for (int i = 0; i < n; ++i) xj[i] += zef[i] * c;
        }
      }
      for (int q = 0; q < p; ++q) {
        double c = Th_half(q, j);
        if (c != 0.0) {
          const double* zeq = Z_err.data() + static_cast<size_t>(q) * n;
          for (int i = 0; i < n; ++i) xj[i] += zeq[i] * c;
        }
      }
    }

    std::fill(D.begin(), D.begin() + n, 1.0);
    for (int f = 0; f < m; ++f) {
      double* df = D.data() + static_cast<size_t>(f + 1) * n;
      std::fill(df, df + n, 0.0);
      for (int j = 0; j < p; ++j) {
        double wjf = tWb(j, f);
        if (wjf != 0.0) {
          const double* xj = X.data() + static_cast<size_t>(j) * n;
          for (int i = 0; i < n; ++i) df[i] += xj[i] * wjf;
        }
      }
    }

    ols_residualize_inplace(D, n, m + 1, X, p);
    compute_centered_W_rows(X.data(), n, p, all_rows, baseline.begin(), C, Q, A, W, mb, isb, kb);

    if (compute_hybrid) {
      hw = W;
      ha = A;
      for (int g = 0; g < G; ++g) {
        compute_centered_W_rows(X.data(), n, p, g_rows[g], baseline.begin(), Cg, Qg, Ag, Wg, mb, isb, kb);
        for (int idx = 0; idx < pp; ++idx) {
          if (Wg[idx] > hw[idx]) hw[idx] = Wg[idx];
          if (Ag[idx] > ha[idx]) ha[idx] = Ag[idx];
        }
      }
    }

    for (int j = 0; j < p; ++j) {
      for (int l = j + 1; l < p; ++l) {
        int idx = j + l * p;
        if (W[idx] >= obs_pooled_W[idx]) cnt_pw[idx] += 1;
        if (A[idx] >= obs_pooled_A[idx]) cnt_pq[idx] += 1;
        if (compute_hybrid) {
          if (hw[idx] >= obs_hybrid_W[idx]) cnt_hw[idx] += 1;
          if (ha[idx] >= obs_hybrid_A[idx]) cnt_hq[idx] += 1;
        }
      }
    }
    if (has_ckpt && b == B_ckpt) {
      ck_pw = cnt_pw; ck_pq = cnt_pq; ck_hw = cnt_hw; ck_hq = cnt_hq;
    }
  }

  auto to_pv = [p](const std::vector<int>& cnt, int Bval) {
    NumericMatrix pv(p, p);
    std::fill(pv.begin(), pv.end(), 1.0);
    double denom = static_cast<double>(Bval + 1);
    for (int j = 0; j < p; ++j) {
      for (int l = j + 1; l < p; ++l) {
        double v = (1.0 + static_cast<double>(cnt[j + l * p])) / denom;
        pv(j, l) = v;
        pv(l, j) = v;
      }
    }
    return pv;
  };

  List out = List::create(
    Named("pv_pooled_wTO") = to_pv(cnt_pw, B),
    Named("pv_pooled_Q3")  = to_pv(cnt_pq, B)
  );
  if (compute_hybrid) {
    out["pv_hybrid_wTO"] = to_pv(cnt_hw, B);
    out["pv_hybrid_Q3"]  = to_pv(cnt_hq, B);
  }
  if (has_ckpt) {
    out["ckpt_pv_pooled_wTO"] = to_pv(ck_pw, B_ckpt);
    out["ckpt_pv_pooled_Q3"]  = to_pv(ck_pq, B_ckpt);
    if (compute_hybrid) {
      out["ckpt_pv_hybrid_wTO"] = to_pv(ck_hw, B_ckpt);
      out["ckpt_pv_hybrid_Q3"]  = to_pv(ck_hq, B_ckpt);
    }
  }
  return out;
}
