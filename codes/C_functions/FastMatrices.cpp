// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
#include <RcppArmadillo.h>
#include <map>
#include <array>
#include <algorithm>
using namespace Rcpp;
using arma::mat;
using arma::vec;

// ----- Direct prediction (FastPrediction.R) -----
// [[Rcpp::export]]
vec abt_predict_blocks_cpp(const mat& Q, const vec& beta, const List& blocks, int n, int m) {
  if (n < 0 || m < 1 || beta.n_elem != Q.n_cols + 1 || Q.n_rows != blocks.size() * static_cast<unsigned>(m))
    stop("Invalid prediction dimensions");
  vec out(n);
  out.fill(beta[0]);
  if (!n) return out;
  vec coef(Q.n_rows, arma::fill::zeros);
  if (Q.n_cols) coef = Q * beta.tail(Q.n_cols);
  for (int t = 0; t < blocks.size(); ++t) {
    List block = blocks[t];
    IntegerVector ids = block["ids"];
    NumericMatrix values = block["B"];
    if (values.nrow() != ids.size() || values.ncol() != m) stop("Invalid prediction block");
    if (!ids.size()) continue;
    const mat B(values.begin(), values.nrow(), values.ncol(), false, true);
    vec local = B * coef.subvec(t * m, (t + 1) * m - 1);
    for (int j = 0; j < ids.size(); ++j) {
      if (ids[j] < 1 || ids[j] > n) stop("Invalid prediction index");
      out[ids[j] - 1] += local[j];
    }
  }
  return out;
}

// ----- Null space check -----
// [[Rcpp::export]]
NumericVector abt_space_check_cpp(const arma::sp_mat& H, const mat& Q, bool orthogonal = false) {
  mat residual = H * Q;
  double error = residual.n_elem ? arma::abs(residual).max() : 0, orth = 0;
  if (orthogonal && Q.n_cols) {
    mat g = Q.t() * Q;
    g.diag() -= 1;
    orth = arma::abs(g).max();
  }
  return NumericVector::create(error, orth);
}

// ----- Local QR assembly (control$local_qr = TRUE) -----
// [[Rcpp::export]]
mat abt_local_assemble_cpp(const mat& qs, const mat& z, const IntegerVector& common,
                           const IntegerVector& changed, int dimension) {
  unsigned ns = qs.n_cols;
  mat Q(dimension, z.n_cols, arma::fill::zeros);
  mat shared = qs * z.rows(0, ns - 1);
  for (int i = 0; i < common.size(); ++i)
    Q.row(common[i] - 1) = shared.row(i);
  for (int i = 0; i < changed.size(); ++i)
    Q.row(changed[i] - 1) = z.row(ns + i);
  return Q;
}

// ----- Helpers -----
std::vector<std::array<int, 3>> abt_indices(int d) {
  std::vector<std::array<int, 3>> out;
  for (int s = d; s >= 0; --s)
    for (int j = 0; j <= s; ++j)
      out.push_back({s - j, j, d - s});
  return out;
}
double abt_multi(const std::array<int, 3>& a) {
  return std::exp(std::lgamma(a[0] + a[1] + a[2] + 1.0) - std::lgamma(a[0] + 1.0) - std::lgamma(a[1] + 1.0) -
                  std::lgamma(a[2] + 1.0));
}

// ----- Energy (thin-plate) matrix K_t of one triangle -----
// [[Rcpp::export]]
List abt_triangle_energy_cpp(const mat& v, int d, bool need_factor = true) {
  if (d < 2 || v.n_rows != 3 || v.n_cols != 2 || !v.is_finite()) stop("Invalid penalty triangle");
  static int degree = -1;
  static mat mass;
  static arma::imat columns;
  if (degree != d) {
    auto ix = abt_indices(d), low = abt_indices(d - 2);
    int l = low.size();
    std::map<std::array<int, 3>, int> index;
    for (int i = 0; i < (int)ix.size(); ++i)
      index[ix[i]] = i;
    columns.set_size(l, 9);
    mass.set_size(l, l);
    for (int i = 0; i < l; ++i) {
      for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) {
          auto alpha = low[i];
          ++alpha[a];
          ++alpha[b];
          columns(i, a * 3 + b) = index.at(alpha);
        }
      for (int j = 0; j < l; ++j) {
        double value = std::log(2.0) + 2 * std::lgamma(d - 1.0) - std::lgamma(2 * d - 1.0);
        for (int a = 0; a < 3; ++a)
          value += std::lgamma(low[i][a] + low[j][a] + 1.0) - std::lgamma(low[i][a] + 1.0) -
                   std::lgamma(low[j][a] + 1.0);
        mass(i, j) = std::exp(value);
      }
    }
    degree = d;
  }
  double ax = v(0, 0) - v(2, 0), ay = v(0, 1) - v(2, 1), bx = v(1, 0) - v(2, 0), by = v(1, 1) - v(2, 1),
         det = ax * by - ay * bx;
  if (!std::isfinite(det) || det == 0) stop("Degenerate penalty triangle");
  double gx[3] = {by / det, -ay / det, (ay - by) / det}, gy[3] = {-bx / det, ax / det, (bx - ax) / det};
  int m = (d + 1) * (d + 2) / 2;
  mat xx(mass.n_rows, m, arma::fill::zeros), xy = xx, yy = xx;
  double factor = static_cast<double>(d) * (d - 1);
  for (unsigned i = 0; i < mass.n_rows; ++i)
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b) {
        int c = columns(i, a * 3 + b);
        xx(i, c) += factor * gx[a] * gx[b];
        xy(i, c) += factor * gx[a] * gy[b];
        yy(i, c) += factor * gy[a] * gy[b];
      }
  mat penalty = (std::abs(det) / 2) * (xx.t() * mass * xx + 2 * xy.t() * mass * xy + yy.t() * mass * yy);
  List out = List::create(_["penalty"] = arma::symmatu(penalty));
  if (need_factor) {
    mat C;
    if (!arma::chol(C, mass)) stop("Bernstein mass matrix is not positive definite");
    double area = std::abs(det) / 2;
    mat F = arma::join_cols(std::sqrt(area) * (C * xx), std::sqrt(2 * area) * (C * xy),
                            std::sqrt(area) * (C * yy));
    mat q, rr;
    if (!arma::qr_econ(q, rr, F)) stop("Penalty factor QR failed");
    out["factor"] = rr;
  }
  return out;
}

arma::rowvec abt_bary(const mat& v, double x, double y) {
  double ax = v(0, 0) - v(2, 0), ay = v(0, 1) - v(2, 1);
  double bx = v(1, 0) - v(2, 0), by = v(1, 1) - v(2, 1), det = ax * by - ay * bx;
  if (!std::isfinite(det) || det == 0) stop("Degenerate triangle");
  double u = ((x - v(2, 0)) * by - (y - v(2, 1)) * bx) / det;
  double w = (ax * (y - v(2, 1)) - ay * (x - v(2, 0))) / det;
  return arma::rowvec({u, w, 1 - u - w});
}

// ----- Smoothness constraint matrix H -----
// [[Rcpp::export]]
List abt_constraints_cpp(const mat& V, const arma::imat& Tr, int d, int r) {
  if (d < 0 || r < 0 || r > d || Tr.n_cols != 3 || V.n_cols != 2 || !V.is_finite())
    stop("Invalid spline mesh");
  auto ix = abt_indices(d);
  int m = ix.size(), nt = Tr.n_rows;
  std::map<std::array<int, 3>, int> lookup;
  for (int k = 0; k < m; ++k)
    lookup[ix[k]] = k;
  std::map<std::pair<int, int>, std::vector<int>> incidence;
  for (int t = 0; t < nt; ++t) {
    for (int j = 0; j < 3; ++j)
      if (Tr(t, j) < 1 || Tr(t, j) > (int)V.n_rows) stop("Invalid vertex index");
    mat v(3, 2);
    for (int j = 0; j < 3; ++j)
      v.row(j) = V.row(Tr(t, j) - 1);
    abt_bary(v, v(0, 0), v(0, 1));
    for (int j = 0; j < 3; ++j) {
      int a = Tr(t, j), b = Tr(t, (j + 1) % 3);
      if (a > b) std::swap(a, b);
      incidence[{a, b}].push_back(t);
    }
  }
  std::vector<int> rows, cols, pa, pb, pbegin, pend;
  std::vector<double> values;
  int nr = 0;
  for (auto const& edge : incidence) {
    if (edge.second.size() > 2) stop("Non-manifold edge");
    if (edge.second.size() != 2) continue;
    int t1 = edge.second[0], t2 = edge.second[1], a = edge.first.first, b = edge.first.second;
    int ia = -1, ib = -1, ic = -1, ja = -1, jb = -1, jc = -1;
    mat v(3, 2);
    for (int j = 0; j < 3; ++j) {
      int u = Tr(t1, j), w = Tr(t2, j);
      v.row(j) = V.row(u - 1);
      if (u == a)
        ia = j;
      else if (u == b)
        ib = j;
      else
        ic = j;
      if (w == a)
        ja = j;
      else if (w == b)
        jb = j;
      else
        jc = j;
    }
    if (ic < 0 || jc < 0) stop("Duplicate or degenerate triangle");
    auto lam = abt_bary(v, V(Tr(t2, jc) - 1, 0), V(Tr(t2, jc) - 1, 1));
    pa.push_back(t1 + 1);
    pb.push_back(t2 + 1);
    pbegin.push_back(nr + 1);
    for (int k = 0; k <= r; ++k) {
      auto small = abt_indices(k);
      for (int j = 0; j <= d - k; ++j) {
        for (auto const& z : small) {
          std::array<int, 3> alpha = {0, 0, 0};
          alpha[ia] = d - k - j + z[0];
          alpha[ib] = j + z[1];
          alpha[ic] = z[2];
          double c =
              abt_multi(z) * std::pow(lam[ia], z[0]) * std::pow(lam[ib], z[1]) * std::pow(lam[ic], z[2]);
          if (c != 0) {
            rows.push_back(nr + 1);
            cols.push_back(t1 * m + lookup.at(alpha) + 1);
            values.push_back(c);
          }
        }
        std::array<int, 3> beta = {0, 0, 0};
        beta[ja] = d - k - j;
        beta[jb] = j;
        beta[jc] = k;
        rows.push_back(nr + 1);
        cols.push_back(t2 * m + lookup.at(beta) + 1);
        values.push_back(-1);
        ++nr;
      }
    }
    pend.push_back(nr);
  }
  return List::create(
      _["i"] = rows, _["j"] = cols, _["x"] = values, _["nrow"] = nr, _["ncol"] = nt * m,
      _["parts"] = DataFrame::create(_["begin"] = pbegin, _["end"] = pend, _["a"] = pa, _["b"] = pb));
}

// ----- Bernstein basis block B_t of one triangle -----
// [[Rcpp::export]]
List abt_triangle_basis_cpp(const mat& v, const mat& X, int d, const IntegerVector& candidates,
                            double tol = 1e-12) {
  auto ix = abt_indices(d);
  std::vector<int> ids;
  std::vector<std::array<double, 3>> bary;
  double ax = v(0, 0) - v(2, 0), ay = v(0, 1) - v(2, 1), bx = v(1, 0) - v(2, 0), by = v(1, 1) - v(2, 1),
         det = ax * by - ay * bx;
  if (!std::isfinite(det) || det == 0) stop("Degenerate triangle");
  for (int k : candidates) {
    if (k < 1 || k > (int)X.n_rows) stop("Invalid observation index");
    double u = ((X(k - 1, 0) - v(2, 0)) * by - (X(k - 1, 1) - v(2, 1)) * bx) / det;
    double w = (ax * (X(k - 1, 1) - v(2, 1)) - ay * (X(k - 1, 0) - v(2, 0))) / det;
    std::array<double, 3> b = {u, w, 1 - u - w};
    if (*std::min_element(b.begin(), b.end()) >= -tol && *std::max_element(b.begin(), b.end()) <= 1 + tol) {
      ids.push_back(k);
      bary.push_back(b);
    }
  }
  mat powers(ids.size(), 3 * (d + 1));
  for (int a = 0; a < 3; ++a)
    for (int exponent = 0; exponent <= d; ++exponent)
      for (unsigned k = 0; k < ids.size(); ++k)
        powers(k, a * (d + 1) + exponent) = std::pow(bary[k][a], exponent);
  mat B(ids.size(), ix.size());
  for (unsigned j = 0; j < ix.size(); ++j) {
    auto a = ix[j];
    double c = abt_multi(a);
    for (unsigned k = 0; k < ids.size(); ++k)
      B(k, j) = c * powers(k, a[0]) * powers(k, d + 1 + a[1]) * powers(k, 2 * (d + 1) + a[2]);
  }
  return List::create(_["ids"] = ids, _["B"] = B);
}

// ----- Data compression of one triangle -----
// [[Rcpp::export]]
mat abt_compress_cpp(const mat& B, const vec& y) {
  if (B.n_rows != y.n_elem) stop("Response size mismatch");
  if (!y.n_elem) return mat(0, B.n_cols + 1);
  mat A = arma::join_rows(B, y);
  arma::blas_int m = A.n_rows, n = A.n_cols, k = std::min(m, n), info = 0, lwork = -1;
  vec tau(k);
  double optimal = 0;
  arma::lapack::geqrf(&m, &n, A.memptr(), &m, tau.memptr(), &optimal, &lwork, &info);
  if (info) stop("Observation QR workspace query failed");
  lwork = std::max(arma::blas_int(n), static_cast<arma::blas_int>(optimal));
  vec work(lwork);
  arma::lapack::geqrf(&m, &n, A.memptr(), &m, tau.memptr(), work.memptr(), &lwork, &info);
  if (info) stop("Observation QR failed");
  mat R(k, n, arma::fill::zeros);
  for (arma::blas_int c = 0; c < n; ++c)
    for (arma::blas_int r = 0; r < std::min(k, c + 1); ++r)
      R(r, c) = A(r, c);
  return R;
}

// ----- Projection onto Q (control$penalty_factor = FALSE) -----
// [[Rcpp::export]]
List abt_project_cpp(const List& rr, const List& penalty, const mat& Q, int m) {
  int nt = rr.size(), nr = 0;
  for (int t = 0; t < nt; ++t) {
    mat b = as<mat>(rr[t]);
    nr += b.n_rows;
  }
  mat W(nr, Q.n_cols + 1, arma::fill::zeros), KQ(Q.n_rows, Q.n_cols);
  vec y(nr);
  int offset = 0;
  for (int t = 0; t < nt; ++t) {
    mat qt = Q.rows(t * m, (t + 1) * m - 1), b = as<mat>(rr[t]), p = as<mat>(penalty[t]);
    KQ.rows(t * m, (t + 1) * m - 1) = p * qt;
    if (b.n_rows) {
      mat rb = b.cols(0, m - 1);
      int last = offset + b.n_rows - 1;
      W.submat(offset, 0, last, 0) = arma::sum(rb, 1);
      W.submat(offset, 1, last, Q.n_cols) = rb * qt;
      y.subvec(offset, last) = b.col(m);
      offset = last + 1;
    }
  }
  mat rough = Q.t() * KQ;
  rough = arma::symmatu(rough);
  return List::create(_["W"] = W, _["y"] = y, _["gram"] = W.t() * W, _["rhs"] = W.t() * y,
                      _["roughness"] = rough);
}

// ----- Projection with reduced null space (control$reduced_projection) -----
// [[Rcpp::export]]
List abt_project_reduced_cpp(const List& rr, const List& penalty, const mat& Z, const IntegerVector& group,
                             const vec& scale, int m) {
  int nt = rr.size(), nr = 0;
  for (int t = 0; t < nt; ++t) {
    NumericMatrix b = rr[t];
    nr += b.nrow();
  }
  int j = Z.n_cols, offset = 0;
  mat W(nr, j + 1, arma::fill::zeros), KZ(Z.n_rows, j, arma::fill::zeros);
  vec y(nr);
  for (int t = 0; t < nt; ++t) {
    mat qt(m, j);
    for (int c = 0; c < j; ++c)
      for (int i = 0; i < m; ++i) {
        int k = t * m + i;
        qt(i, c) = scale[k] * Z(group[k], c);
      }
    mat b = as<mat>(rr[t]), p = as<mat>(penalty[t]), kqt = p * qt;
    for (int c = 0; c < j; ++c)
      for (int i = 0; i < m; ++i) {
        int k = t * m + i;
        KZ(group[k], c) += scale[k] * kqt(i, c);
      }
    if (b.n_rows) {
      mat rb = b.cols(0, m - 1);
      int last = offset + b.n_rows - 1;
      W.submat(offset, 0, last, 0) = arma::sum(rb, 1);
      W.submat(offset, 1, last, j) = rb * qt;
      y.subvec(offset, last) = b.col(m);
      offset = last + 1;
    }
  }
  mat rough = Z.t() * KZ;
  rough = arma::symmatu(rough);
  return List::create(_["W"] = W, _["y"] = y, _["gram"] = W.t() * W, _["rhs"] = W.t() * y,
                      _["roughness"] = rough);
}

// ----- Projection onto Q (default) -----
// [[Rcpp::export]]
List abt_project_factor_cpp(const List& rr, const List& factors, const mat& Q, int m) {
  int nt = rr.size(), nr = 0, nk = 0;
  for (int t = 0; t < nt; ++t) {
    NumericMatrix b = rr[t], f = factors[t];
    nr += b.nrow();
    nk += f.nrow();
  }
  int j = Q.n_cols, offset = 0, koffset = 0;
  mat W(nr, j + 1, arma::fill::zeros), U(nk, j);
  vec y(nr);
  for (int t = 0; t < nt; ++t) {
    mat qt = Q.rows(t * m, (t + 1) * m - 1), b = as<mat>(rr[t]), f = as<mat>(factors[t]);
    mat rb = b.cols(0, m - 1), left = arma::join_cols(rb, f), projected = left * qt;
    if (b.n_rows) {
      int last = offset + b.n_rows - 1;
      W.submat(offset, 0, last, 0) = arma::sum(rb, 1);
      W.submat(offset, 1, last, j) = projected.rows(0, b.n_rows - 1);
      y.subvec(offset, last) = b.col(m);
      offset = last + 1;
    }
    U.rows(koffset, koffset + f.n_rows - 1) = projected.rows(b.n_rows, projected.n_rows - 1);
    koffset += f.n_rows;
  }
  return List::create(_["W"] = W, _["y"] = y, _["gram"] = W.t() * W, _["rhs"] = W.t() * y,
                      _["roughness"] = U.t() * U);
}

// ----- log det of D_tau = tau/V * Q'KQ + (1 - tau) I by Cholesky -----
double abt_prior_logdet(const mat& rough, int vertices, double tau) {
  mat D = (tau / vertices) * rough;
  D.diag() += 1 - tau;
  mat L;
  if (!arma::chol(L, arma::symmatu(D), "lower")) stop("Prior Cholesky failed");
  return 2 * arma::sum(arma::log(L.diag()));
}

// ----- Collapsed Gaussian posterior -----
// [[Rcpp::export]]
List abt_posterior_cpp(const mat& gram, const vec& rhs, const mat& W, const vec& y, const mat& rough,
                       const vec& eigenvalues, int n, int vertices, double a, double b, double delta,
                       double g, double tau) {
  int j = rough.n_rows;
  if (g <= 0 || tau < 0 || tau >= 1 || delta <= 0 || a <= 0 || b <= 0)
    stop("Invalid prior or hyperparameters");
  mat P(j + 1, j + 1, arma::fill::zeros);
  P(0, 0) = 1 / (delta * delta);
  if (j) {
    P.submat(1, 1, j, j) = tau / (g * vertices) * rough;
    P.submat(1, 1, j, j).diag() += (1 - tau) / g;
  }
  mat L;
  if (!arma::chol(L, arma::symmatu(gram + P), "lower")) stop("Posterior precision is not positive definite");
  vec mn = arma::solve(arma::trimatu(L.t()), arma::solve(arma::trimatl(L), rhs));
  vec residual = y - W * mn;
  double ssr = arma::dot(residual, residual) + arma::dot(mn, P * mn);
  double ld = -2 * std::log(delta) - j * std::log(g) +
              (eigenvalues.n_elem ? arma::sum(arma::log((1 - tau) + tau * eigenvalues / vertices))
                                  : abt_prior_logdet(rough, vertices, tau));
  double logdet = ld - 2 * arma::sum(arma::log(L.diag()));
  double logevi = .5 * logdet - (a + n / 2.0) * std::log(b + .5 * ssr);
  if (!std::isfinite(logevi) || !mn.is_finite() || ssr < 0) stop("Invalid Gaussian posterior");
  return List::create(_["mn"] = mn, _["L"] = L, _["SSR"] = ssr, _["logevi"] = logevi, _["logdet"] = logdet);
}

// ----- Draw (eta, theta) ~ N(mn, sigma2 * (L L')^{-1}) -----
// [[Rcpp::export]]
vec abt_draw_cpp(const vec& mean, const mat& L, double sigma2) {
  vec z(mean.n_elem);
  for (unsigned i = 0; i < z.n_elem; ++i)
    z[i] = R::rnorm(0, 1);
  return mean + std::sqrt(sigma2) * arma::solve(arma::trimatu(L.t()), z);
}

// ----- Eigenvalues of Q'KQ (tiny negative round-off set to 0) -----
// [[Rcpp::export]]
vec abt_eigen_cpp(const mat& K) {
  vec x;
  if (!arma::eig_sym(x, arma::symmatu(K))) stop("Penalty eigenvalue decomposition failed");
  double scale = std::max(1.0, arma::abs(x).max());
  if (x.min() < -1e-9 * scale) stop("Penalty is not positive semidefinite");
  x.transform([](double y) { return std::max(y, 0.0); });
  return x;
}

// ----- Full basis matrix B, n x (m * N) (control$compress = FALSE) -----
// [[Rcpp::export]]
List abt_basis_full_cpp(const mat& V, const arma::imat& Tr, int d, const mat& X) {
  int m = (d + 1) * (d + 2) / 2;
  mat B(X.n_rows, Tr.n_rows * m, arma::fill::zeros);
  IntegerVector owner(X.n_rows);
  IntegerVector all = seq_len(X.n_rows);
  List lst(Tr.n_rows);
  for (unsigned t = 0; t < Tr.n_rows; ++t) {
    mat v(3, 2);
    for (int j = 0; j < 3; ++j)
      v.row(j) = V.row(Tr(t, j) - 1);
    List block = abt_triangle_basis_cpp(v, X, d, all);
    IntegerVector ids = block["ids"];
    mat b = as<mat>(block["B"]);
    std::vector<int> owned;
    for (int k = 0; k < ids.size(); ++k) {
      int i = ids[k] - 1;
      if (!owner[i]) {
        owner[i] = t + 1;
        B.submat(i, t * m, i, (t + 1) * m - 1) = b.row(k);
        owned.push_back(i + 1);
      }
    }
    lst[t] = owned;
  }
  for (int o : owner)
    if (!o) stop("Location outside triangulated domain");
  return List::create(_["B"] = B, _["owner"] = owner, _["lst"] = lst, _["Ind"] = all);
}
