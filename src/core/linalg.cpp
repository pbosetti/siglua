#include "siglua/linalg.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace siglua {

void Kalman::check(const Mat &M, int r, int c, const char *name) {
  if (M.rows() != r || M.cols() != c)
    throw std::invalid_argument("kalman: " + std::string(name) + " must be " +
                                std::to_string(r) + " x " + std::to_string(c));
  if (!M.allFinite())
    throw std::invalid_argument("kalman: " + std::string(name) + " has NaN or inf");
}

Kalman::Kalman(Mat F, Mat H, Mat Q, Mat R, Vec x0, Mat P0, Mat B)
    : _F(std::move(F)), _H(std::move(H)), _Q(std::move(Q)), _R(std::move(R)),
      _B(std::move(B)), _P0(std::move(P0)), _x0(std::move(x0)) {
  const int n = int(_F.rows()), m = int(_H.rows());
  if (n < 1) throw std::invalid_argument("kalman: F must be n x n, n >= 1");
  if (m < 1) throw std::invalid_argument("kalman: H must be m x n, m >= 1");
  check(_F, n, n, "F");
  check(_H, m, n, "H");
  check(_Q, n, n, "Q");
  check(_R, m, m, "R");
  if (_x0.size() == 0) _x0 = Vec::Zero(n);
  if (_P0.size() == 0) _P0 = Mat::Identity(n, n);
  if (_B.size() == 0) _B.resize(n, 0);
  if (_x0.size() != n) throw std::invalid_argument("kalman: x0 must have n values");
  check(_P0, n, n, "P0");
  check(_B, n, int(_B.cols()), "B");
  _y.resize(m);
  _ym.resize(m);
  _tn.resize(n);
  _S.resize(m, m);
  _HP.resize(m, n);
  _Kt.resize(m, n);
  _IKH.resize(n, n);
  _Tnn.resize(n, n);
  _Tnm.resize(n, m);
  _ldlt = Eigen::LDLT<Mat>(m);
  reset();
}

void Kalman::reset() {
  _x = _x0;
  _P = _P0;
  _y.setZero();
  _nis = NAN;
  _updated = false;
}

void Kalman::predict(const double *u) {
  _tn.noalias() = _F * _x;
  if (u && p() > 0) _tn.noalias() += _B * Eigen::Map<const Vec>(u, p());
  _x = _tn;
  _Tnn.noalias() = _F * _P;
  _P.noalias() = _Tnn * _F.transpose();
  _P += _Q;
}

void Kalman::update(const double *z) {
  _y = Eigen::Map<const Vec>(z, m());
  _y.noalias() -= _H * _x;
  _HP.noalias() = _H * _P;
  _S.noalias() = _HP * _H.transpose();
  _S += _R;
  _ldlt.compute(_S);
  if (_ldlt.info() != Eigen::Success || !(_ldlt.vectorD().minCoeff() > 0))
    throw std::runtime_error("kalman: H P H' + R is not positive definite");
  _Kt = _ldlt.solve(_HP); // K' = S^-1 H P (S, P symmetric)
  _ym = _ldlt.solve(_y);
  _nis = _y.dot(_ym);
  _x.noalias() += _Kt.transpose() * _y;
  // Joseph form: P = (I - K H) P (I - K H)' + K R K', keeps P symmetric PSD
  _IKH.setIdentity();
  _IKH.noalias() -= _Kt.transpose() * _H;
  _Tnn.noalias() = _IKH * _P;
  _P.noalias() = _Tnn * _IKH.transpose();
  _Tnm.noalias() = _Kt.transpose() * _R;
  _P.noalias() += _Tnm * _Kt;
  _updated = true;
}

Rls::Rls(std::size_t n, double lambda, double delta)
    : _lambda(lambda), _delta(delta), _w(Vec::Zero(Eigen::Index(n))),
      _Pphi(Eigen::Index(n)), _P(Eigen::Index(n), Eigen::Index(n)) {
  if (n == 0) throw std::invalid_argument("rls: n must be >= 1");
  if (!(lambda > 0 && lambda <= 1)) throw std::invalid_argument("rls: need 0 < lambda <= 1");
  if (!(delta > 0)) throw std::invalid_argument("rls: delta must be > 0");
  reset();
}

void Rls::reset() {
  _w.setZero();
  _P.setIdentity();
  _P *= _delta;
  _e = NAN;
}

double Rls::push(const double *phi, double y) {
  const Eigen::Map<const Vec> f(phi, _w.size());
  const double yh = _w.dot(f);
  _e = y - yh;
  _Pphi.noalias() = _P * f;
  const double den = _lambda + f.dot(_Pphi);
  _w += (_e / den) * _Pphi;
  _P.noalias() -= (1 / den) * _Pphi * _Pphi.transpose();
  // Rounding (e.g. fused multiply-adds) leaves P slightly asymmetric, and
  // the antisymmetric part grows by 1/lambda per step: re-symmetrise in place.
  const double s = 0.5 / _lambda;
  for (Eigen::Index j = 0; j < _P.cols(); ++j) {
    _P(j, j) /= _lambda;
    for (Eigen::Index i = 0; i < j; ++i) _P(i, j) = _P(j, i) = s * (_P(i, j) + _P(j, i));
  }
  return yh;
}

std::vector<double> polyfit(const double *x, const double *y, std::size_t n, int deg) {
  if (deg < 0) throw std::invalid_argument("polyfit: degree must be >= 0");
  if (n <= std::size_t(deg)) throw std::invalid_argument("polyfit: need more points than the degree");
  Mat V(Eigen::Index(n), deg + 1);
  for (std::size_t i = 0; i < n; ++i) {
    double p = 1;
    for (int j = 0; j <= deg; ++j) V(Eigen::Index(i), j) = p, p *= x[i];
  }
  const Vec c = V.colPivHouseholderQr().solve(Eigen::Map<const Vec>(y, Eigen::Index(n)));
  return {c.data(), c.data() + c.size()};
}

} // namespace siglua
