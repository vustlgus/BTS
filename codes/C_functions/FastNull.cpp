// RcppArmadillo links LAPACK/BLAS (required on Linux)
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <R_ext/Lapack.h>
#include <algorithm>
#include <cmath>
using namespace Rcpp;

// ----- Null space by pivoted QR (dense) -----
// [[Rcpp::export]]
NumericMatrix abt_null_lapack_cpp(const NumericMatrix& H, double tol) {
  int m = H.ncol(), n = H.nrow(), k = std::min(m, n), info = 0, query = -1;
  if (!std::isfinite(tol) || tol <= 0 || tol >= 1) stop("Invalid QR rank tolerance");
  if (n == 0) {
    NumericMatrix Q(m, m);
    for (int j = 0; j < m; ++j)
      Q(j, j) = 1;
    return Q;
  }
  if (m == 0) return NumericMatrix(0, 0);
  NumericMatrix A(m, n);
  for (int j = 0; j < n; ++j) {
    double scale = 0, sum = 0;
    for (int i = 0; i < m; ++i) {
      double x = H(j, i);
      if (!std::isfinite(x)) stop("Non-finite constraint");
      scale = std::max(scale, std::abs(x));
    }
    if (scale > 0) {
      for (int i = 0; i < m; ++i) {
        double x = H(j, i) / scale;
        A(i, j) = x;
        sum += x * x;
      }
      double norm = std::sqrt(sum);
      for (int i = 0; i < m; ++i)
        A(i, j) /= norm;
    }
  }
  IntegerVector pivot(n);
  NumericVector tau(k);
  double optimal;
  F77_CALL(dgeqp3)(&m, &n, A.begin(), &m, pivot.begin(), tau.begin(), &optimal, &query, &info);
  if (info) stop("QR workspace query failed");
  int lwork = std::max(3 * n + 1, static_cast<int>(optimal));
  NumericVector work(lwork);
  F77_CALL(dgeqp3)(&m, &n, A.begin(), &m, pivot.begin(), tau.begin(), work.begin(), &lwork, &info);
  if (info) stop("Pivoted QR failed");
  double scale = 0;
  for (int i = 0; i < k; ++i)
    scale = std::max(scale, std::abs(A(i, i)));
  int rank = 0;
  for (int i = 0; i < k; ++i)
    if (std::abs(A(i, i)) > tol * scale) rank = i + 1;
  int dimension = m - rank;
  NumericMatrix Q(m, dimension);
  for (int j = 0; j < dimension; ++j)
    Q(rank + j, j) = 1;
  if (rank && dimension) {
    F77_CALL(dormqr)("L", "N", &m, &dimension, &rank, A.begin(), &m, tau.begin(), Q.begin(), &m,
                     &optimal, &query, &info FCONE FCONE);
    if (info) stop("Null-space workspace query failed");
    lwork = std::max(dimension, static_cast<int>(optimal));
    work = NumericVector(lwork);
    F77_CALL(dormqr)("L", "N", &m, &dimension, &rank, A.begin(), &m, tau.begin(), Q.begin(), &m,
                     work.begin(), &lwork, &info FCONE FCONE);
    if (info) stop("Null-space transformation failed");
  }
  return Q;
}

// ----- Null space with exact equality reduction -----
// [[Rcpp::export]]
List abt_null_factor_cpp(const S4& H, double tol) {
  IntegerVector dims = H.slot("Dim"), rows = H.slot("i"), ptr = H.slot("p");
  NumericVector values = H.slot("x");
  int n = dims[0], m = dims[1];
  std::vector<int> count(n, 0), first(n, -1), second(n, -1), parent(m), sizes(m, 1);
  std::vector<double> v1(n), v2(n);
  for (int c = 0; c < m; ++c) {
    parent[c] = c;
    for (int p = ptr[c]; p < ptr[c + 1]; ++p) {
      if (values[p] == 0) continue;
      int r = rows[p];
      if (count[r] == 0) {
        first[r] = c;
        v1[r] = values[p];
      }
      if (count[r] == 1) {
        second[r] = c;
        v2[r] = values[p];
      }
      ++count[r];
    }
  }
  auto root = [&parent](int a) {
    while (parent[a] != a) {
      parent[a] = parent[parent[a]];
      a = parent[a];
    }
    return a;
  };
  std::vector<bool> equality(n, false);
  for (int r = 0; r < n; ++r)
    if (count[r] == 2 && v1[r] == -v2[r]) {
      equality[r] = true;
      int a = root(first[r]), b = root(second[r]);
      if (a != b) {
        if (sizes[a] < sizes[b]) std::swap(a, b);
        parent[b] = a;
        sizes[a] += sizes[b];
      }
    }
  std::vector<int> group(m), labels(m, -1), keep(n, -1);
  int ng = 0, nr = 0;
  for (int c = 0; c < m; ++c) {
    int a = root(c);
    if (labels[a] < 0) labels[a] = ng++;
    group[c] = labels[a];
  }
  for (int r = 0; r < n; ++r)
    if (!equality[r] && count[r]) keep[r] = nr++;
  NumericVector scale(m);
  for (int c = 0; c < m; ++c)
    scale[c] = 1 / std::sqrt(static_cast<double>(sizes[root(c)]));
  NumericMatrix reduced(nr, ng);
  for (int c = 0; c < m; ++c)
    for (int p = ptr[c]; p < ptr[c + 1]; ++p)
      if (keep[rows[p]] >= 0) reduced(keep[rows[p]], group[c]) += values[p] * scale[c];
  NumericMatrix Z = abt_null_lapack_cpp(reduced, tol), Q(m, Z.ncol());
  for (int j = 0; j < Z.ncol(); ++j)
    for (int c = 0; c < m; ++c)
      Q(c, j) = scale[c] * Z(group[c], j);
  return List::create(_["Q"] = Q, _["Z"] = Z, _["group"] = group, _["scale"] = scale);
}

// ----- Default entry point (FastEngine.R: abt_null) -----
// [[Rcpp::export]]
NumericMatrix abt_null_sparse_cpp(const S4& H, double tol) {
  return as<NumericMatrix>(abt_null_factor_cpp(H, tol)["Q"]);
}
