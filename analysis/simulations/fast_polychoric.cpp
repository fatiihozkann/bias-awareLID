#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

// 10-point Gauss-Legendre bivariate normal CDF Phi2(h, k, r)
static double bvn_cdf(double h, double k, double r) {
  double p_h = R::pnorm(h, 0.0, 1.0, 1, 0);
  double p_k = R::pnorm(k, 0.0, 1.0, 1, 0);
  if (r == 0.0) return p_h * p_k;
  if (r > 0.999999) return std::min(p_h, p_k);
  if (r < -0.999999) {
    double s = p_h + p_k - 1.0;
    return s > 0.0 ? s : 0.0;
  }
  static const double w[5] = {
    0.0666713443086881, 0.1494513491505806, 0.2190863625159820,
    0.2692667193099963, 0.2955242247147529
  };
  static const double x[5] = {
    -0.9739065285171717, -0.8650633666889845, -0.6794095682990244,
    -0.4333953941292472, -0.1488743389816312
  };
  double hk = h * k;
  double hs = 0.5 * (h * h + k * k);
  double asr = std::asin(r);
  double sum = 0.0;
  for (int i = 0; i < 5; i++) {
    for (int sgn = -1; sgn <= 1; sgn += 2) {
      double sn = std::sin(asr * (0.5 + 0.5 * sgn * x[i]));
      double denom = 1.0 - sn * sn;
      if (denom > 1e-15) {
        sum += w[i] * std::exp((sn * hk - hs) / denom);
      }
    }
  }
  double val = sum * (0.5 * asr / (2.0 * M_PI)) + p_h * p_k;
  if (val < 0.0) val = 0.0;
  if (val > 1.0) val = 1.0;
  return val;
}

static inline double bvn_pdf(double x, double y, double r) {
  double d = 1.0 - r * r;
  return std::exp(-(x * x - 2.0 * r * x * y + y * y) / (2.0 * d)) /
         (2.0 * M_PI * std::sqrt(d));
}

// Fast 2-step polychoric/tetrachoric correlation matrix for 1..K integer matrix X
// [[Rcpp::export]]
NumericMatrix fast_polychoric(IntegerMatrix X, int K) {
  int n = X.nrow();
  int p = X.ncol();

  std::vector< std::vector<double> > thr(p, std::vector<double>(K + 1));
  std::vector< std::vector<double> > mcdf(p, std::vector<double>(K + 1));
  for (int j = 0; j < p; j++) {
    std::vector<int> cnt(K, 0);
    for (int i = 0; i < n; i++) {
      int v = X(i, j) - 1;
      if (v >= 0 && v < K) cnt[v]++;
    }
    thr[j][0] = -1e9;
    mcdf[j][0] = 0.0;
    int cum = 0;
    for (int c = 0; c < K - 1; c++) {
      cum += cnt[c];
      double pr = (double)cum / (double)n;
      if (pr < 1e-12) pr = 1e-12;
      if (pr > 1.0 - 1e-12) pr = 1.0 - 1e-12;
      mcdf[j][c + 1] = pr;
      thr[j][c + 1] = R::qnorm(pr, 0.0, 1.0, 1, 0);
    }
    thr[j][K] = 1e9;
    mcdf[j][K] = 1.0;
  }

  NumericMatrix Rmat(p, p);
  for (int j = 0; j < p; j++) Rmat(j, j) = 1.0;

  std::vector<int> tab(K * K);
  std::vector<double> cdf((K + 1) * (K + 1), 0.0);
  std::vector<double> pdf((K + 1) * (K + 1), 0.0);

  for (int a = 0; a < p - 1; a++) {
    for (int b = a + 1; b < p; b++) {
      std::fill(tab.begin(), tab.end(), 0);
      double ma = 0.0, mb = 0.0;
      for (int i = 0; i < n; i++) {
        int va = X(i, a);
        int vb = X(i, b);
        ma += va; mb += vb;
        tab[(va - 1) * K + (vb - 1)]++;
      }
      ma /= n; mb /= n;
      double sxx = 0.0, syy = 0.0, sxy = 0.0;
      for (int i = 0; i < n; i++) {
        double da = X(i, a) - ma, db = X(i, b) - mb;
        sxx += da * da; syy += db * db; sxy += da * db;
      }
      double r = (sxx > 0.0 && syy > 0.0) ? sxy / std::sqrt(sxx * syy) : 0.0;
      if (r > 0.92) r = 0.92;
      if (r < -0.92) r = -0.92;

      double lo = -0.999, hi = 0.999;
      for (int it = 0; it < 20; it++) {
        for (int u = 0; u <= K; u++) {
          for (int v = 0; v <= K; v++) {
            if (u == 0 || v == 0) {
              cdf[u * (K + 1) + v] = 0.0;
              pdf[u * (K + 1) + v] = 0.0;
            } else if (u == K) {
              cdf[u * (K + 1) + v] = mcdf[b][v];
              pdf[u * (K + 1) + v] = 0.0;
            } else if (v == K) {
              cdf[u * (K + 1) + v] = mcdf[a][u];
              pdf[u * (K + 1) + v] = 0.0;
            } else {
              cdf[u * (K + 1) + v] = bvn_cdf(thr[a][u], thr[b][v], r);
              pdf[u * (K + 1) + v] = bvn_pdf(thr[a][u], thr[b][v], r);
            }
          }
        }
        double grad = 0.0, info = 0.0;
        for (int u = 0; u < K; u++) {
          for (int v = 0; v < K; v++) {
            double pij = cdf[(u + 1) * (K + 1) + (v + 1)] - cdf[u * (K + 1) + (v + 1)] -
                         cdf[(u + 1) * (K + 1) + v] + cdf[u * (K + 1) + v];
            if (pij < 1e-12) pij = 1e-12;
            double dpij = pdf[(u + 1) * (K + 1) + (v + 1)] - pdf[u * (K + 1) + (v + 1)] -
                          pdf[(u + 1) * (K + 1) + v] + pdf[u * (K + 1) + v];
            int nij = tab[u * K + v];
            if (nij > 0) grad += nij * dpij / pij;
            info += n * (dpij * dpij) / pij;
          }
        }
        if (grad > 0.0) lo = r; else hi = r;
        double step = (info > 1e-10) ? (grad / info) : 0.0;
        double r_new = r + step;
        if (r_new <= lo || r_new >= hi) r_new = 0.5 * (lo + hi);
        if (std::abs(r_new - r) < 1e-6) { r = r_new; break; }
        r = r_new;
      }
      Rmat(a, b) = r;
      Rmat(b, a) = r;
    }
  }
  return Rmat;
}
