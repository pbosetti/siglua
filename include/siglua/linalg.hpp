#pragma once
// State estimation and regression on Eigen (built with SIGLUA_WITH_EIGEN):
// linear Kalman filter, recursive least squares, polynomial fit.

#ifndef SIGLUA_HAS_EIGEN
#error "siglua/linalg.hpp needs Eigen: configure with SIGLUA_WITH_EIGEN=ON"
#endif

#include <Eigen/Dense>

#include <cstddef>
#include <vector>

namespace siglua {

using Mat = Eigen::MatrixXd;
using Vec = Eigen::VectorXd;

/// Linear Kalman filter: x_k = F x_{k-1} + B u_k + w (cov Q), z_k = H x_k + v
/// (cov R). n states, m measurements, p controls. x0, P0: the state before
/// the first step (default 0 and the identity). No allocation per step.
class Kalman {
public:
  Kalman(Mat F, Mat H, Mat Q, Mat R, Vec x0 = {}, Mat P0 = {}, Mat B = {});
  /// Time update; u: p controls (nullptr: none, or no B).
  void predict(const double *u = nullptr);
  /// Measurement update with z (m values), Joseph form. Throws
  /// std::runtime_error if H P H' + R is not positive definite.
  void update(const double *z);
  const Vec &state() const { return _x; }
  const Mat &cov() const { return _P; }
  const Vec &innovation() const { return _y; } ///< z - H x of the last update
  double nis() const { return _nis; } ///< y' S^-1 y of the last update (chi2, m dof)
  bool updated() const { return _updated; }
  int n() const { return int(_x.size()); }
  int m() const { return int(_y.size()); }
  int p() const { return int(_B.cols()); }
  /// Replace a model matrix (e.g. F and Q for a new time step); same sizes.
  void set_F(const Mat &F) { check(F, n(), n(), "F"), _F = F; }
  void set_H(const Mat &H) { check(H, m(), n(), "H"), _H = H; }
  void set_Q(const Mat &Q) { check(Q, n(), n(), "Q"), _Q = Q; }
  void set_R(const Mat &R) { check(R, m(), m(), "R"), _R = R; }
  void set_B(const Mat &B) { check(B, n(), p(), "B"), _B = B; }
  void reset();

private:
  static void check(const Mat &M, int r, int c, const char *name);
  Mat _F, _H, _Q, _R, _B, _P, _P0;
  Vec _x, _x0, _y, _ym, _tn;
  Mat _S, _HP, _Kt, _IKH, _Tnn, _Tnm; // _Kt: gain transposed (m x n)
  Eigen::LDLT<Mat> _ldlt;
  double _nis = NAN;
  bool _updated = false;
};

/// Recursive least squares with forgetting factor lambda: y ~ w . phi.
/// P starts at delta I (large delta: fast initial convergence).
class Rls {
public:
  Rls(std::size_t n, double lambda = 0.99, double delta = 100);
  /// A-priori prediction w . phi (phi: n values), then the update.
  double push(const double *phi, double y);
  const Vec &weights() const { return _w; }
  const Mat &cov() const { return _P; } ///< P (inverse correlation, scaled)
  double error() const { return _e; }   ///< a-priori error of the last push
  void reset();

private:
  double _lambda, _delta, _e = NAN;
  Vec _w, _Pphi;
  Mat _P;
};

/// Least-squares polynomial of degree deg through (x, y), n > deg points:
/// coefficients c_0..c_deg of c_0 + c_1 x + ... (ascending powers).
std::vector<double> polyfit(const double *x, const double *y, std::size_t n, int deg);

} // namespace siglua
