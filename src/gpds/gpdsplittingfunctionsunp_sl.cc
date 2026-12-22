//
// APFEL++ 2017
//
// Author: Valerio Bertone: valerio.bertone@cern.ch
//

#include "apfel/gpdsplittingfunctionsunp_sl.h"
#include "apfel/constants.h"
#include "apfel/specialfunctions.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace apfel
{
  namespace
  {
    // kappa = xi / x = 1 (x equal to xi, e.g. xi a grid node): there
    // the kernels are taken in their kappa -> 1 limit as
    // distributions in y. The corner y = kappa = 1 gives a
    // +-distribution and a delta(1 - y) term (HDR Sec. 13.3.3;
    // derived and checked in LightConeGPDs, src/LCCorner.wl): P(y,
    // kappa -> 1) = [(a ln(1 - y) + b) / (1 - y)]_+ + Q(y) + D
    // delta(1 - y), with support y < 1. The limit is used for |kappa
    // - 1| < 1e-7 (error O(1e-7 ln^2(1e-7))): closer to 1 than that,
    // the kernels at kappa != 1 lose accuracy.
    bool KappaOne(double const& kappa)
    {
      return std::abs(kappa - 1) < 1e-7;
    }
  }

  //_________________________________________________________________________________
  Pgpd0ns::Pgpd0ns(double const& xi):
    Expression(1 / xi)
  {
  }
  double Pgpd0ns::Regular(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    // kappa = 1: the whole kernel is 2 CF [1/(1 - y)]_+ (Singular)
    if (KappaOne(kappa))
      return 0;
    const double ky2   = pow(kappa * y, 2);
    return (y <= 1 ? - 2 * CF * ( 1 + y ) / ( 1 - ky2 ) : 0)
           + (kappa > 1 ? 2 * CF * ( 1 + ( 1 + kappa ) * y + ( 1 + kappa - pow(kappa, 2) ) * pow(y, 2) ) / ( 1 + y ) / ( 1 - ky2 ) : 0);
  }
  double Pgpd0ns::Singular(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return (y <= 1 ? 2 * CF / ( 1 - y ) : 0);
    return 2 * CF * ( (y <= 1 ? 2 : 0) - (kappa > 1 ? 1 : 0) ) / ( 1 - y );
  }
  double Pgpd0ns::Local(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return 2 * CF * ( log(1 - y) + 3. / 2. - log(2.) );
    return 2 * CF * ( 2 * log(1 - y) + 3. / 2. - log(std::abs(1 - pow(kappa, 2))) );
  }
  double Pgpd0ns::LocalPP(double const& c, double const& d) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return 0;
    return 2 * CF * ( - (kappa > 1 ? log(1 - c) - (d > 1 ? log(d - 1) : 0) : 0) );
  }

  //_________________________________________________________________________________
  Pgpd0qq::Pgpd0qq(double const& xi):
    Expression(1 / xi)
  {
  }
  double Pgpd0qq::Regular(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    // kappa = 1: the whole kernel is 2 CF [1/(1 - y)]_+ (Singular)
    if (KappaOne(kappa))
      return 0;
    const double ky2   = pow(kappa * y, 2);
    return (y <= 1 ? - 2 * CF * ( 1 + y ) / ( 1 - ky2 ) : 0)
           + (kappa > 1 ? 2 * CF * ( 1 + y + kappa * y + pow(kappa, 3) * pow(y, 2) ) / kappa / ( 1 + y ) / ( 1 - ky2 ) : 0);
  }
  double Pgpd0qq::Singular(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return (y <= 1 ? 2 * CF / ( 1 - y ) : 0);
    return 2 * CF * ( (y <= 1 ? 2 : 0) - (kappa > 1 ? 1 : 0) ) / ( 1 - y );
  }
  double Pgpd0qq::Local(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return 2 * CF * ( log(1 - y) + 3. / 2. - log(2.) );
    return 2 * CF * ( 2 * log(1 - y) + 3. / 2. - log(std::abs(1 - pow(kappa, 2))) );
  }
  double Pgpd0qq::LocalPP(double const& c, double const& d) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return 0;
    return 2 * CF * ( - (kappa > 1 ? log(1 - c) - (d > 1 ? log(d - 1) : 0) : 0) );
  }

  //_________________________________________________________________________________
  Pgpd0qg::Pgpd0qg(int const& nf, double const& xi):
    Expression(1 / xi),
    _nf(nf)
  {
  }
  double Pgpd0qg::Regular(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return (y <= 1 ? 4 * _nf * TR / pow(1 + y, 2) : 0);
    const double ky2   = pow(kappa * y, 2);
    return (y <= 1 ? 4 * _nf * TR * ( pow(y, 2) + pow(1 - y, 2) - ky2 ) / pow(1 - ky2, 2) : 0)
           + (kappa > 1 ? 4 * _nf * TR * ( 1 - kappa ) * ( 1 - kappa * ( kappa + 2 ) * pow(y, 2) ) / kappa / pow(1 - ky2, 2) : 0);
  }
  double Pgpd0qg::Local(double const&) const
  {
    // kappa = 1: the term (1 - kappa^2) y^2 / (1 - kappa^2 y^2)^2 of
    // Regular tends to delta(1 - y) / 2
    const double kappa = 1 / _eta / _extvar;
    return (KappaOne(kappa) ? 2 * _nf * TR : 0);
  }

  //_________________________________________________________________________________
  Pgpd0gq::Pgpd0gq(double const& xi):
    Expression(1 / xi)
  {
  }
  double Pgpd0gq::Regular(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return (y <= 1 ? 4 * CF / y / ( 1 + y ) : 0);
    const double ky2   = pow(kappa * y, 2);
    return (y <= 1 ? 2 * CF * ( 1 + pow(1 - y, 2) - ky2 ) / y / ( 1 - ky2 ) : 0)
           + (kappa > 1 ? - 2 * CF * pow(1 - kappa, 2) / kappa / ( 1 - ky2 ) : 0);
  }

  //_________________________________________________________________________________
  Pgpd0gg::Pgpd0gg(int const& nf, double const& xi):
    Expression(1 / xi),
    _nf(nf)
  {
  }
  double Pgpd0gg::Regular(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    // kappa = 1: kernel minus 2 CA / (1 - y)
    if (KappaOne(kappa))
      return (y <= 1 ? 2 * CA * ( 2 + y + y * y ) / y / pow(1 + y, 2) : 0);
    const double ky2   = pow(kappa * y, 2);
    const double k2    = kappa * kappa;
    return 4 * CA * (y <= 1 ? - ( 1 + k2 * y ) / ( 1 - ky2 ) + ( ( 1 - y ) / y + y * ( 1 - y ) ) / pow(1 - ky2, 2) : 0)
           + 2 * CA * (kappa > 1 ? 2 * ( 1 - kappa ) * ( 1 + pow(y, 2) ) / pow(1 - ky2, 2) + k2 * ( 1 + y ) / ( 1 - ky2 )
                       + ( 1 - k2 ) * ( 2 - 1 / kappa - 1 / ( 1 + y ) ) / ( 1 - ky2 ) : 0);
  }
  double Pgpd0gg::Singular(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return (y <= 1 ? 2 * CA / ( 1 - y ) : 0);
    return 2 * CA * ( (y <= 1 ? 2 : 0) - (kappa > 1 ? 1 : 0) ) / ( 1 - y );
  }
  double Pgpd0gg::Local(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return 2 * CA * log(1 - y) + ( 11 * CA - 4 * _nf * TR ) / 3 - 2 * CA * ( log(2.) + 1 );
    return 4 * CA * log(1 - y) + ( 11 * CA - 4 * _nf * TR ) / 3 - 2 * CA * log(std::abs(1 - pow(kappa, 2)));
  }
  double Pgpd0gg::LocalPP(double const& c, double const& d) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return 0;
    return 2 * CA * ( - (kappa > 1 ? log(1 - c) - (d > 1 ? log(d - 1) : 0) : 0) );
  }

  //_________________________________________________________________________________
  // NLO non-singlet kernels. Agpd1ns: coefficient A of the 1/(1-y)
  // singularity (cusp, kappa-independent). Cgpd1ns: constant c0 of
  // the delta(1-y) term, c(kappa) = c0 - (A/2) ln|1 - kappa^2|, fixed
  // by the vector sum rule.
  namespace
  {
    double Agpd1ns(int const& nf)
    {
      return CF * CA * 4 * ( 67 - 3 * Pi2 ) / 9 - CF * TR * nf * 80. / 9;
    }
    double Cgpd1ns(int const& nf)
    {
      return CF * CF * ( 3. / 2 - 2 * Pi2 + 24 * zeta3 )
             + CF * CA * ( 17. / 6 + 22 * Pi2 / 9 - 12 * zeta3 )
             - CF * TR * nf * ( 2. / 3 + 8 * Pi2 / 9 );
    }
  }

  namespace
  {
    // Two-loop (O(as^2), as = alpha_s/(4 pi)) unpolarised GPD kernels
    // P^[1](x, kappa) = theta(1 - x) P1(x, kappa) + theta(kappa - 1)
    // P2(x, kappa) at x > 0, x != 1, with kappa = xi / x. These are the
    // compact expressions of App. B of the LightConeGPDs paper
    // (paper/paper1), transcribed from its ancillary file
    // anc/kernels.m, whose notation is followed. The poles A / (1 - x)
    // in P1 and -A / 2 / (1 - x) in P2 of the diagonal kernels are
    // included here. The closed forms lose accuracy for kappa -> 0 and
    // for kappa x -> 1 (see the _small functions and
    // AcrossKappaYOne()).
    class TwoLoopKernels
    {
    public:
      TwoLoopKernels(double const& x, double const& k):
        _x(x), _k(k),
        _lnx(log(x)),
        _ln1mx(log(std::abs(1 - x))),
        _ln1px(log1p(x)),
        _ln1mk(k < 1 ? log1p(- k) : log(k - 1)),
        _ln1pk(log1p(k)),
        _ln2k(log(2 * k)),
        _1mkx(- std::fma(k, x, - 1.)),
        _1pkx(1 + k * x),
        _d2(_1mkx * _1pkx),
        _ln1mkx(log(std::abs(_1mkx))),
        _ln1pkx(log1p(k * x)),
        _phik(x < 1 ? Phi(k, 1 - k) : 0),
        _phikx(Phi(k * x, _1mkx))
      {
      }
      // Kernels: q -> q, q -> qbar, non-singlet plus and minus (qq +-
      // qqb), pure singlet (one flavour), quark-gluon (one flavour),
      // gluon-quark and gluon-gluon.
      double qq(int const& nf) const
      {
        return ( _x < 1 ? P1qq(_x, _k, nf) : 0 ) + ( _k > 1 ? P2qq(_x, _k, nf) : 0 );
      }
      double qqb(int const& nf) const
      {
        return ( _x < 1 ? P1qqb(_x, _k) : 0 ) + ( _k > 1 ? P2qq(- _x, _k, nf) : 0 );
      }
      double nsp(int const& nf) const
      {
        return qq(nf) + qqb(nf);
      }
      double nsm(int const& nf) const
      {
        return qq(nf) - qqb(nf);
      }
      double ps(int const&) const
      {
        return ( _x < 1 ? P1ps(_x, _k) : 0 ) + ( _k > 1 ? P2ps(_x, _k) : 0 );
      }
      double qg(int const&) const
      {
        return ( _x < 1 ? P1qg(_x, _k) : 0 ) + ( _k > 1 ? P2qg(_x, _k) : 0 );
      }
      double gq(int const& nf) const
      {
        return ( _x < 1 ? P1gq(_x, _k, nf) : 0 ) + ( _k > 1 ? P2gq(_x, _k, nf) : 0 );
      }
      double gg(int const& nf) const
      {
        return ( _x < 1 ? P1gg(_x, _k, nf) : 0 ) + ( _k > 1 ? P2gg(_x, _k, nf) : 0 );
      }

    private:
      double const _x, _k, _lnx, _ln1mx, _ln1px, _ln1mk, _ln1pk, _ln2k, _1mkx, _1pkx, _d2, _ln1mkx, _ln1pkx, _phik, _phikx;

      static double sq(double const& a)
      {
        return a * a;
      }
      static double cb(double const& a)
      {
        return a * a * a;
      }

      // Symmetrisations in kappa and x
      template<typename F> static double evenk(F const& f, double const& x, double const& k)
      {
        return f(x, k) + f(x, - k);
      }
      template<typename F> static double oddk(F const& f, double const& x, double const& k)
      {
        return f(x, k) - f(x, - k);
      }
      template<typename F> static double evenx(F const& f, double const& x, double const& k)
      {
        return f(x, k) + f(- x, k);
      }

      // Functions of x and k. Their arguments can only be +-_x and
      // +-_k: denominators and logarithms are computed in the
      // constructor. 1 - k x is computed there without rounding k x and
      // used everywhere, which is essential for the cancellations at
      // k x -> 1. d(x, k) = 1 + k x and _d2 = 1 - k^2 x^2.
      double d(double const& x, double const& k) const
      {
        return ( x > 0 ) == ( k > 0 ) ? _1pkx : _1mkx;
      }
      double ln1pkx(double const& x, double const& k) const
      {
        return ( x > 0 ) == ( k > 0 ) ? _ln1pkx : _ln1mkx;
      }
      double la(double const& k) const
      {
        return ( k > 0 ? _ln1pk : _ln1mk ) - _ln2k;
      }
      double La(double const& x, double const& k) const
      {
        return _lnx + ( k > 0 ? _ln1pk : _ln1mk ) - ln1pkx(x, k);
      }
      double L(double const& x, double const& k) const
      {
        return ln1pkx(x, k) - ( x > 0 ? _ln1mx : _ln1px );
      }
      double Om(double const& x, double const& k) const
      {
        const double om = ( _ln1pkx - _ln1mkx ) * ( La(x, k) + La(x, - k) ) / 2 - _phikx;
        return x > 0 ? om : - om;
      }
      static double Phi(double const& z, double const& omz)
      {
        return ( dilog(2 * z / ( 1 + z )) - dilog(- 2 * z / omz) ) / 2;
      }
      static double cL(double const& z)
      {
        return dilog(z) + ( z == 0 ? 0 : log(std::abs(z)) * log(std::abs(1 - z)) / 2 );
      }
      static double h(double const& l, double const& k)
      {
        return ( 1 + k ) * ( ( 4 - k ) * l - k * l * l );
      }
      double Chi(double const& x, double const& k) const
      {
        return La(x, k) * L(x, k) + La(x, - k) * L(x, - k) + sq(La(x, k) - La(x, - k)) / 2;
      }
      double Psi(double const& x, double const& k) const
      {
        return La(x, k) * La(x, - k) - Pi2 / 3
               + evenk([&] (double const& X, double const& K)
        {
          return La(X, K) * L(- X, K) + 2 * cL(( 1 + K ) * X / ( 1 + X ));
        }, x, k);
      }
      double Theta(double const& x, double const& k) const
      {
        return L(x, - k) * ( La(x, k) + La(x, - k) ) + sq(La(x, - k)) / 2
               + ( x > 0 ? 2 * cL(( 1 - x ) / d(x, k)) : 2 * cL(- ( 1 + k ) * x / ( 1 - x )) - 2 * Pi2 / 3 );
      }

      // Rational functions
      double pqq(double const& x, double const& k) const
      {
        return (1 + k) * (1 - x + 2 * k * x) / (k * d(x, k) * (1 - x));
      }
      double pqg(double const& x, double const& k) const
      {
        return (1 + k) * (1 - 2 * x + k * x) / (k * d(x, k) * _d2);
      }
      double pgq(double const& x, double const& k) const
      {
        return (1 + k) * (2 - x + k * x) / (k * x * d(x, k));
      }
      double pgg(double const& x, double const& k) const
      {
        return (1 + k) / (k * x * _d2) * (2 * (1 + sq(x)) / d(x, k) + 2 * k * (1 - k) * sq(x) / (1 - x) - (1 - k) * x);
      }
      double rqq(double const& x, double const& k) const
      {
        return (1 + k) / (k * d(x, k));
      }
      double rqg(double const& x, double const& k) const
      {
        return 2 * (1 + k) * x / (k * sq(d(x, k)) * d(x, -k));
      }
      double rgq(double const& x, double const& k) const
      {
        return -(1 - sq(k)) / (k * d(x, k));
      }
      double rgg(double const& x, double const& k) const
      {
        return 2 * (1 + k) / sq(d(x, k)) - sq(1 + k) / (k * _d2);
      }
      double pbqq(double const& x, double const& k) const
      {
        return ( pqq(x, k) + pqq(x, - k) ) / 2;
      }
      double pbqg(double const& x, double const& k) const
      {
        return ( pqg(x, k) + pqg(x, - k) ) / 2;
      }
      double pbgq(double const& x, double const& k) const
      {
        return ( pgq(x, k) + pgq(x, - k) ) / 2;
      }
      double pbgg(double const& x, double const& k) const
      {
        return ( pgg(x, k) + pgg(x, - k) ) / 2;
      }
      double rbqg(double const& x, double const& k) const
      {
        return ( rqg(x, k) + rqg(x, - k) ) / 2;
      }
      double rbgq(double const& x, double const& k) const
      {
        return ( rgq(x, k) + rgq(x, - k) ) / 2;
      }

      // Non-singlet kernels
      double Pnf(double const& x, double const& k) const
      {
        return -4. / 3 * (pqq(x, k) * (5. / 3 + La(x, k)) + rqq(x, k));
      }

      double P1qq(double const& x, double const& k, int const& nf) const
      {
        return sq(CF) * (4 * pbqq(x, k) * Chi(x, k) - 8 * (1 + sq(k) * x) / (k * _d2) * (_phik + Om(x, k))
                         + evenk([&] (double const& X, double const& K)
        {
          return 2 * rqq(X, K) - 3 * pqq(X, K) * La(X, K) - rqq(-X, K) * (La(X, K) + sq(La(X, K)));
        }, x, k)) +
        CF * CA * (pbqq(x, k) * (2 * La(x, k) * La(x, -k) - 2 * Pi2 / 3) + 4 * (1 + sq(k) * x) / (k * _d2) * (_phik + Om(x, k))
                   + evenk([&] (double const& X, double const& K)
        {
          return pqq(X, K) * (67. / 9 + 11. / 3 * La(X, K)) + 17. / 3 * rqq(X, K)
                 + (1 + sq(K) * X) / (K * _d2) * sq(La(X, K));
        }, x, k)) +
        CF * TR * nf * evenk([&] (double const& X, double const& K)
        {
          return Pnf(X, K);
        }, x, k);
      }

      double P2qq(double const& x, double const& k, int const& nf) const
      {
        return sq(CF) * (-4 * pbqq(x, k) * Theta(x, k)
                         + 2 * (1 + sq(k) * x) / (k * _d2) * (4 * Om(x, k) + sq(La(-x, -k)) - 2 * la(k) * la(-k) - Pi2 / 3)
                         - 2 * rqq(x, -k) + 3 * pqq(x, -k) * La(x, -k) + rqq(-x, -k) * (La(x, -k) + sq(La(x, -k)))
                         + oddk([&] (double const& X, double const& K)
        {
          return rqq(-X, K) * (la(K) + sq(la(K)));
        }, x, k)) +
        CF * CA * (pbqq(x, k) * (2 * Theta(x, k) - 2 * L(x, -k) * La(x, -k) + Pi2 / 3)
                   - (1 + sq(k) * x) / (k * _d2) * (4 * Om(x, k) + sq(La(-x, -k)))
                   - pqq(x, -k) * (67. / 9 + 11. / 3 * La(x, -k) + sq(La(x, -k))) - 17. / 3 * rqq(x, -k)) -
        CF * TR * nf * Pnf(x, -k);
      }

      double P1qqb(double const& x, double const& k) const
      {
        return CF * (CF - CA / 2) * (4 * pbqq(-x, k) * Psi(x, k)
                                     + 2 * (1 - sq(k) * x) / (k * _d2) * (4 * _phik + 4 * Om(x, k) + sq(La(x, k)) - sq(La(x, -k))));
      }

      // Singlet kernels
      double P1ps(double const& x, double const& k) const
      {
        return CF * TR * (4 * (1 - x) * (4 - sq(k) * x) / (sq(k) * x * _d2) + 2 / sq(k) * (h(La(x, k), k) / d(x, -k) + h(La(x, -k), -k) / d(x, k))
                          - 8 * (1 - sq(k)) / (cb(k) * x) * (_phik + Om(x, k)));
      }

      double P2ps(double const& x, double const& k) const
      {
        return CF * TR * (4 * (1 - k) * (4 - k) / (sq(k) * _d2) - 2 / sq(k) * (h(La(x, -k), -k) / d(x, k) + h(La(-x, -k), -k) / d(x, -k))
                          - 4 * (h(la(k), k) - h(la(-k), -k)) / (sq(k) * _d2) + 8 * (1 - sq(k)) / (cb(k) * x) * Om(x, k));
      }

      double P1gq(double const& x, double const& k, int const& nf) const
      {
        return sq(CF) * (pbgq(x, k) * (6 * (L(x, k) + L(x, -k)) - 2 * (sq(L(x, k)) + sq(L(x, -k)))) + 4 * rbgq(x, k) * (L(x, k) + L(x, -k))
                         - 12 * (1 + x - 2 * sq(k) * x) / _d2
                         + evenk([&] (double const& X, double const& K)
        {
          return 2 * rgq(X, K) * La(X, K)
                 + sq(1 + K) / K * (3 * La(X, K) / d(X, -K) - sq(La(X, K)) / d(X, K));
        }, x, k)) +
        CF * CA * (pbgq(x, k) * (4 * Chi(x, k) + 2 * La(x, k) * La(x, -k) + 2 * (sq(L(x, k)) + sq(L(x, -k)))
                                 - 22. / 3 * (L(x, k) + L(x, -k)) - 2 * Pi2 / 3)
                   + 2 * pbgq(-x, k) * Psi(x, k) - 4 * rbgq(x, k) * (L(x, k) + L(x, -k))
                   + 8 * ((1 - 3 * sq(k)) / (cb(k) * x) - 2 * k * x / _d2) * (_phik + Om(x, k))
                   - 4 * (18 - 89 * sq(k) - (18 - 62 * sq(k)) * x - (82 - 109 * sq(k)) * sq(k * x)) / (9 * sq(k) * x * _d2)
                   + evenk([&] (double const& X, double const& K)
        {
          return -2 * rgq(X, K) * La(X, K)
                 - 4 * (1 + K) * (1 - K + (1 + 2 * sq(K)) * K * X) / (cb(K) * X * d(X, -K)) * La(X, K)
                 + (2 * sq(1 + K) / (K * d(X, -K)) + 4 / _d2) * sq(La(X, K));
        }, x, k)) +
        CF * TR * nf * (pbgq(x, k) * (8. / 3 * (L(x, k) + L(x, -k)) - 80. / 9) - 16. / 3 * rbgq(x, k));
      }

      double P2gq(double const& x, double const& k, int const& nf) const
      {
        return sq(CF) * (12 * (1 - k) * (1 + 2 * k) / (k * _d2)
                         + oddk([&] (double const&, double const& K)
        {
          return 2 * (1 + K) / (K * _d2) * (2 * (1 - K) * la(K) + (1 + K) * sq(la(K)));
        }, x, k)
        + evenx([&] (double const& X, double const& K)
        {
          return pbgq(X, K) * (2 * sq(L(X, -K)) - 6 * L(X, -K)) - 4 * rbgq(X, K) * L(X, -K)
                 - 2 * rgq(X, -K) * La(X, -K)
                 + sq(1 - K) / K * (3 * La(X, -K) / d(X, K) - sq(La(X, -K)) / d(X, -K));
        }, x, k)) +
        CF * CA * (-8 * ((1 - 3 * sq(k)) / (cb(k) * x) - 2 * k * x / _d2) * Om(x, k)
                   - 8 * (1 - k) * (9 + 41 * k + 10 * sq(k)) / (9 * sq(k) * _d2)
                   + 4 / (k * _d2) * (Pi2 / 3 * (1 - k + sq(k)) + 2 * (1 + sq(k)) * la(k) * la(-k))
                   + oddk([&] (double const&, double const& K)
        {
          return 2 * (1 + K) / (K * _d2) * ((24 - 29 * K + 19 * sq(K)) / (3 * K) * la(K) - 4 * (1 + K) * sq(la(K)));
        }, x, k)
        + evenx([&] (double const& X, double const& K)
        {
          return -pbgq(X, K) * (2 * Theta(X, K) + 2 * L(X, -K) * La(X, -K) + sq(La(X, -K)) + 2 * sq(L(X, -K))
                                - 22. / 3 * L(X, -K))
                 + 4 * rbgq(X, K) * L(X, -K) + 2 * rgq(X, -K) * La(X, -K)
                 - 4 * (1 - K) * (1 + K - (1 + 2 * sq(K)) * K * X) / (cb(K) * X * d(X, K)) * La(X, -K)
                 + (2 * sq(1 - K) / (K * d(X, K)) - 4 / _d2) * sq(La(X, -K));
        }, x, k)) +
        CF * TR * nf * (32 * (1 - k) * (4 - k) / (9 * k * _d2)
                        + oddk([&] (double const&, double const& K)
        {
          return 8 * sq(1 + K) / (3 * K * _d2) * la(K);
        }, x, k)
        - 8. / 3 * evenx([&] (double const& X, double const& K)
        {
          return pbgq(X, K) * L(X, -K);
        }, x, k));
      }

      double P1qg(double const& x, double const& k) const
      {
        return TR * CF * (pbqg(x, k) * (4 * Chi(x, k) + 4 * La(x, k) * La(x, -k) + 2 * (sq(L(x, k)) + sq(L(x, -k))) - 4 * Pi2 / 3)
                          - 4 * rbqg(x, k) * (L(x, k) + L(x, -k))
                          + 2 * (13 - 28 * x + 20 * sq(x) - 5 * sq(k * x)) / sq(_d2)
                          + evenk([&] (double const& X, double const& K)
        {
          return (1 + K) * (1 - 2 * K * X + 8 * K * sq(X) - 3 * sq(K * X)) / (K * sq(_d2)) * La(X, K)
                 + (1 - K) / (K * sq(d(X, -K))) * sq(La(X, K));
        }, x, k)) +
        TR * CA * (-2 * pbqg(x, k) * (La(x, k) * La(x, -k) + sq(L(x, k)) + sq(L(x, -k)) - Pi2 / 3) + 2 * pbqg(-x, k) * Psi(x, k)
                   + 4 * rbqg(x, k) * (L(x, k) + L(x, -k))
                   - 8 * (1 - sq(k) - (3 - sq(k)) * sq(k * x)) / (cb(k) * x * sq(_d2)) * (_phik + Om(x, k))
                   + 4 * (4 - (4 + sq(k)) * x + 4 * sq(k * x) - (2 + sq(k)) * sq(k) * cb(x)) / (sq(k) * x * sq(_d2))
                   + evenk([&] (double const& X, double const& K)
        {
          return -2 * pqg(X, K) * La(X, K)
                 + 4 * (1 + K) * (2 + 3 * (1 - K) * K * X) / (sq(K) * d(X, -K) * _d2) * La(X, K)
                 - (2 * (1 + K) / (K * sq(d(X, -K))) + 4 * X / sq(_d2)) * sq(La(X, K));
        }, x, k));
      }

      double P2qg(double const& x, double const& k) const
      {
        return TR * CF * (2 * (1 - k) / (k * sq(_d2)) * (13 - 20 * k * sq(x) - 5 * sq(k * x) - 2 * Pi2 / 3 * (1 - 2 * k * sq(x) - sq(k * x)))
                          - 8 * (1 + sq(k * x)) / (k * sq(_d2)) * la(k) * la(-k)
                          + oddk([&] (double const& X, double const& K)
        {
          return 2 * (1 + K) / (K * sq(_d2)) * ((1 + sq(K * X)) * sq(la(K))
                                                - (1 + 8 * K * sq(X) - 3 * sq(K * X)) * la(K));
        }, x, k)
        + evenx([&] (double const& X, double const& K)
        {
          return -2 * pbqg(X, K) * (2 * L(X, -K) * La(X, -K) + sq(L(X, -K)) + sq(La(X, -K)))
                 + 4 * rbqg(X, K) * L(X, -K)
                 + (1 - K) * (1 + 2 * K * X - 8 * K * sq(X) - 3 * sq(K * X)) / (K * sq(_d2)) * La(X, -K)
                 + (1 + K) / (K * sq(d(X, K))) * sq(La(X, -K));
        }, x, k)) +
        TR * CA * (8 * (1 - sq(k) - (3 - sq(k)) * sq(k * x)) / (cb(k) * x * sq(_d2)) * Om(x, k)
                   - 2 * Pi2 * (1 + 2 * sq(x) - sq(k * x)) / (3 * sq(_d2))
                   + 4 * (1 - k) * (4 - k + (2 - k) * sq(k * x)) / (sq(k) * sq(_d2))
                   + oddk([&] (double const& X, double const& K)
        {
          return 4 * (1 + K) / (K * sq(_d2)) * ((1 + sq(K * X)) * sq(la(K))
                                                - (4 - K + (4 - 5 * K) * sq(K * X)) / K * la(K));
        }, x, k)
        + evenx([&] (double const& X, double const& K)
        {
          return pbqg(X, K) * (-2 * Theta(X, K) + 2 * L(X, -K) * La(X, -K) + sq(La(X, -K)) + 2 * sq(L(X, -K)))
                 - 4 * rbqg(X, K) * L(X, -K) + 2 * pqg(X, -K) * La(X, -K)
                 - 4 * (1 - K) * (2 - 3 * (1 + K) * K * X) / (sq(K) * d(X, K) * _d2) * La(X, -K)
                 - (2 * (1 - K) / (K * sq(d(X, K))) - 4 * X / sq(_d2)) * sq(La(X, -K));
        }, x, k));
      }

      double P1gg(double const& x, double const& k, int const& nf) const
      {
        return sq(CA) * (pbgg(x, k) * (4 * Chi(x, k) + 2 * La(x, k) * La(x, -k) + 134. / 9 - 2 * Pi2 / 3) + 2 * pbgg(-x, k) * Psi(x, k)
                         + 8 * (1 - 3 * sq(k) - (3 - sq(k)) * sq(k * x)) / (cb(k) * x * sq(_d2)) * (_phik + Om(x, k))
                         - 4 * (1 - x) * (18 - 13 * sq(k) - 37 * sq(k) * x - (85 - 87 * sq(k)) * sq(k * x)) / (9 * sq(k) * x * sq(_d2))
                         + evenk([&] (double const& X, double const& K)
        {
          return -(1 + K) * (12 * (1 - K) + (12 - 17 * K + 19 * sq(K)) * K * X + (24 - 53 * K - 5 * sq(K)) * sq(K * X)) /
                 (3 * cb(K) * X * d(X, -K) * _d2) * La(X, K)
                 + (4 * sq(1 + K) / (K * sq(d(X, -K)))
                    - 2 * (1 + sq(K)) * (1 + sq(K * X)) / (K * sq(_d2))) * sq(La(X, K));
        }, x, k)) +
        CA * TR * nf * (-40. / 9 * pbgg(x, k) - 8 * (1 - x) * (13 + x + 13 * sq(x) - 15 * sq(k * x)) / (9 * x * sq(_d2))
                        - evenk([&] (double const& X, double const& K)
        {
          return 4 * sq(1 + K) / (3 * K * sq(d(X, -K))) * La(X, K);
        }, x, k)) +
        CF * TR * nf * (16 * (1 - x) * (1 - 8 * x - 5 * sq(x)) / (3 * x * sq(_d2))
                        - evenk([&] (double const& X, double const& K)
        {
          return 8 * (1 + K) * (1 + (2 + K) * K * X) / (K * d(X, -K) * _d2) * La(X, K)
                 + 2 * sq(1 + K) / (K * sq(d(X, -K))) * sq(La(X, K));
        }, x, k));
      }

      double P2gg(double const& x, double const& k, int const& nf) const
      {
        return sq(CA) * (-8 * (1 - 3 * sq(k) - (3 - sq(k)) * sq(k * x)) / (cb(k) * x * sq(_d2)) * Om(x, k)
                         + 4 * (1 + sq(k)) * (1 + sq(k * x)) / (k * sq(_d2)) * (Pi2 / 3 + 2 * la(k) * la(-k))
                         - 4 * (18 + 5 * k + 24 * sq(k) + 20 * cb(k) - (85 - 92 * k - 87 * sq(k) + 27 * cb(k)) * sq(k * x)) / (9 * sq(k) * sq(_d2))
                         + oddk([&] (double const& X, double const& K)
        {
          return 2 * (1 + K) * (24 - 29 * K + 19 * sq(K) + (24 - 53 * K - 5 * sq(K)) * sq(K * X)) / (3 * sq(K) * sq(_d2)) * la(K)
                 - 8 * sq(1 + K) * (1 + sq(K * X)) / (K * sq(_d2)) * sq(la(K));
        }, x, k)
        + evenx([&] (double const& X, double const& K)
        {
          return -pbgg(X, K) * (2 * Theta(X, K) + 2 * L(X, -K) * La(X, -K) + sq(La(X, -K)) + 67. / 9 - Pi2 / 3)
                 - (1 - K) * (12 * (1 + K) - (12 + 17 * K + 19 * sq(K)) * K * X + (24 + 53 * K - 5 * sq(K)) * sq(K * X)) /
                 (3 * cb(K) * X * d(X, K) * _d2) * La(X, -K)
                 + (4 * sq(1 - K) / (K * sq(d(X, K)))
                    - 2 * (1 + sq(K)) * (1 + sq(K * X)) / (K * sq(_d2))) * sq(La(X, -K));
        }, x, k)) +
        CA * TR * nf * (8 * (8 - 12 * k + 14 * sq(k) - (13 - 14 * k - 15 * sq(k) + 6 * cb(k)) * k * sq(x)) / (9 * k * sq(_d2))
                        + oddk([&] (double const& X, double const& K)
        {
          return 8 * sq(1 + K) * (1 + sq(K * X)) / (3 * K * sq(_d2)) * la(K);
        }, x, k)
        + evenx([&] (double const& X, double const& K)
        {
          return 20. / 9 * pbgg(X, K) - 4 * sq(1 - K) / (3 * K * sq(d(X, K))) * La(X, -K);
        }, x, k)) +
        CF * TR * nf * (-16 * (1 - k) * (6 - 3 * k + (5 + 2 * k + 2 * sq(k)) * k * sq(x)) / (3 * k * sq(_d2))
                        + oddk([&] (double const& X, double const& K)
        {
          return 16 * (1 + K) * (1 + (2 + K) * sq(K * X)) / (K * sq(_d2)) * la(K)
                 + 4 * sq(1 + K) * (1 + sq(K * X)) / (K * sq(_d2)) * sq(la(K));
        }, x, k)
        - evenx([&] (double const& X, double const& K)
        {
          return 8 * (1 - K) * (1 - (2 - K) * K * X) / (K * d(X, K) * _d2) * La(X, -K)
                 + 2 * sq(1 - K) / (K * sq(d(X, K))) * sq(La(X, -K));
        }, x, k));
      }
    };

    // The kernels are analytic in y at kappa y = 1 for kappa > 1, but
    // the closed forms have poles there that only cancel in the
    // sum. Close to that point the value is obtained by interpolating
    // through four points on each side, where the closed forms are
    // accurate (relative interpolation error below 1e-9).
    double AcrossKappaYOne(double (TwoLoopKernels::*kernel)(int const&) const, double const& y, double const& kappa, int const& nf)
    {
      const double h = 2e-2 * std::min(1., kappa - 1);
      const double t = ( kappa * y - 1 ) / h;
      if (kappa < 1 || std::abs(t) > 1)
        return (TwoLoopKernels{y, kappa}.*kernel)(nf);
      const std::vector<double> nodes{-4, -3, -2, -1, 1, 2, 3, 4};
      double res = 0;
      for (double const& ti : nodes)
        {
          double w = 1;
          for (double const& tj : nodes)
            if (tj != ti)
              w *= ( t - tj ) / ( ti - tj );
          res += w * (TwoLoopKernels{( 1 + ti * h ) / kappa, kappa}.*kernel)(nf);
        }
      return res;
    }
  }

  namespace
  {
    // Series in xi of the non-singlet kernel, summed over colour
    // factors, for xi << |x|: it avoids the 1/xi cancellations of the
    // closed forms. x > 0 is q -> q and x < 0 minus q -> qbar.
    double Pgpd1qq_small(double const& x, double const& xi, int const& nf)
    {
      const double x2  = x * x;
      const double x3  = x2 * x;
      const double x4  = x2 * x2;
      const double xi2 = xi * xi;
      if (x > 0)
        {
          const double s1 = log(1 - x);
          const double s2 = log(x);
          return CF * CF * ( (20*((-1 + x) * (-1 + x)) - 2*(s2 * s2)*(-1 + x2) + 4*s2*(3 + 2*x - 2*x2 + 2*s1*(1 + x2)))/(-1 + x) + (2*(-10 + 64*x - 117*x2 - 9*(s2 * s2)*(-1 + x2)*x2 + 18*s1*(-1 + x2)*(1 + x2 + 2*s2*x2) - 44*x3 + s2*(-3 + 12*x + 72*x2 - 45*x4) + 107*x4)*xi2)/(9.*(-1 + x)*x2) )
                 + CF * CA * ( -0.1111111111111111*(374 - 480*x + 374*x2 - 6*Pi2*(1 + x2) + 18*(s2 * s2)*(1 + x2) + 6*s2*(17 + 5*x2))/(-1 + x) + ((-15 + 105*x + (-65 + 6*Pi2)*x2 - 18*(s2 * s2)*(1 + x)*x2 + (-425 + 6*Pi2)*x3 - 6*s2*(1 - 3*x + 2*x2 + 6*x3))*xi2)/(9.*x2) )
                 + CF * TR * nf * ( (88 - 96*x + 88*x2 + 24*s2*(1 + x2))/(9.*(-1 + x)) + (4*(1 - 3*x + 7*x2 + 6*s2*(1 + x)*x2 + 27*x3)*xi2)/(9.*x2) );
        }
      else
        {
          const double s1 = log(1 - x);
          const double s2 = log(-x);
          const double s3 = log(x/(-1 + x));
          const double s4 = dilog(1/(1 - x));
          const double s5 = dilog(x/(-1 + x));
          return CF * CF * ( (4*(4 + 2*s2 - 2*s1*s2 + (s2 * s2) - 4*s2*x - 4*x2 + 2*s2*x2 - 2*s1*s2*x2 + (s2 * s2)*x2 - 2*s4*(1 + x2) + 2*s5*(1 + x2)))/(-1 + x) - (4*(2 + 3*s2 - 38*x - 12*s2*x - 36*x2 + 9*s1*x2 + 27*s2*x2 - 18*s1*s2*x2 + 9*(s2 * s2)*x2 + 9*s3*x2 + 18*s4*(-1 + x2)*x2 - 18*s5*(-1 + x2)*x2 + 38*x3 + 24*s2*x3 + 34*x4 + 9*s1*x4 - 24*s2*x4 + 18*s1*s2*x4 - 9*(s2 * s2)*x4 + 9*s3*x4)*xi2)/(9.*(-1 + x)*x2) )
                 + CF * CA * ( (-2*(4 + 2*s2 - 2*s1*s2 + (s2 * s2) - 4*s2*x - 4*x2 + 2*s2*x2 - 2*s1*s2*x2 + (s2 * s2)*x2 - 2*s4*(1 + x2) + 2*s5*(1 + x2)))/(-1 + x) + (2*(2 + 3*s2 - 38*x - 12*s2*x - 36*x2 + 9*s1*x2 + 27*s2*x2 - 18*s1*s2*x2 + 9*(s2 * s2)*x2 + 9*s3*x2 + 18*s4*(-1 + x2)*x2 - 18*s5*(-1 + x2)*x2 + 38*x3 + 24*s2*x3 + 34*x4 + 9*s1*x4 - 24*s2*x4 + 18*s1*s2*x4 - 9*(s2 * s2)*x4 + 9*s3*x4)*xi2)/(9.*(-1 + x)*x2) )
                 + CF * TR * nf * ( 0 );
        }
    }

    // Non-singlet kernels and q -> qbar kernel at y != 1
    double Pgpd1nsp_ker(double const& y, double const& kappa, int const& nf)
    {
      if (kappa < 1 && y >= 1)
        return 0;
      if (kappa < 1e-3 && kappa * y < 1e-4)
        return Pgpd1qq_small(y, kappa * y, nf) - Pgpd1qq_small(- y, kappa * y, nf);
      return AcrossKappaYOne(&TwoLoopKernels::nsp, y, kappa, nf);
    }
    double Pgpd1nsm_ker(double const& y, double const& kappa, int const& nf)
    {
      if (kappa < 1 && y >= 1)
        return 0;
      if (kappa < 1e-3 && kappa * y < 1e-4)
        return Pgpd1qq_small(y, kappa * y, nf) + Pgpd1qq_small(- y, kappa * y, nf);
      return AcrossKappaYOne(&TwoLoopKernels::nsm, y, kappa, nf);
    }
    double Pgpd1qqb_ker(double const& y, double const& kappa, int const& nf)
    {
      if (kappa < 1 && y >= 1)
        return 0;
      if (kappa < 1e-3 && kappa * y < 1e-4)
        return - Pgpd1qq_small(- y, kappa * y, nf);
      return AcrossKappaYOne(&TwoLoopKernels::qqb, y, kappa, nf);
    }
  }


  // BEGIN generated kappa = 1 line functions (LightConeGPDs/singlet/apfelxx/gen_line.wl; do not edit by hand): the two-loop
  // kernels on the line x = xi, P_line(x) = lim_{xi -> x} P(x, xi), 0 < x < 1, colour factor stripped, normalisation as Pgpd1qq
  // (ns: P(x, x); nsm: P(-x, x)) and as the singlet kernels below.
  namespace
  {
    double Pgpd1ns_CF2_line(double const& x)
    {
      const double ln2 = log(2.);
      if (x > 0.999)
        {
          const double p1  = pow(1 - x, 2);
          const double p2  = pow(1 - x, 3);
          const double l1  = log(1 - x);
          return 0.020833333333333332*l1*(96 + 56*p1 + 45*p2 + 72*(1 - x)) + 0.006944444444444444*(288 - 288*ln2 + 212*p1 - 168*ln2*p1 + 150*p2 - 135*ln2*p2 + 288*(1 - x) - 216*ln2*(1 - x));
        }
      const double p1 = ln2 * ln2;
      const double l1 = log(1 - x);
      const double l2 = log(x);
      const double l3 = log(1 + x);
      const double d1 = dilog((-2*x)/(-1 - x));
      const double l2p2 = l2 * l2;
      const double l3p2 = l3 * l3;
      return ln2*(8/(-1 + x) - (4*l1)/(-1 + x) + (4*l2)/(-1 + x)) + l1*((-4*l2)/(-1 + x) + (4*l3)/(-1 + x)) - (8*d1)/(-1 + x) + (8*l2)/(-1 + x) - (8*l3)/(-1 + x) + (2*l2p2)/(-1 + x) - (2*l3p2)/(-1 + x) + (2*p1)/(-1 + x) + (1.3333333333333333*(-3 + Pi2 + 3*x + Pi2*x))/((-1 + x)*(1 + x));
    }

    double Pgpd1ns_CFCA_line(double const& x)
    {
      if (x > 0.999)
        {
          const double p1 = pow(1 - x, 2);
          const double p2 = pow(1 - x, 3);
          const double p3 = pow(1 - x, 4);
          return (0.001736111111111111*(8576 - 384*Pi2 + 1056*p1 + 480*p2 + 225*p3 + 2304*(1 - x)))/(1 - x);
        }
      const double ln2 = log(2.);
      const double p1  = ln2 * ln2;
      const double l1  = log(1 - x);
      const double l2  = log(x);
      const double l3  = log(1 + x);
      const double d1  = dilog((-2*x)/(-1 - x));
      const double l2p2 = l2 * l2;
      const double l3p2 = l3 * l3;
      return ln2*(-7.333333333333333/(-1 + x) + (4*l1)/(-1 + x) - (4*l2)/(-1 + x)) + l1*((4*l2)/(-1 + x) - (4*l3)/(-1 + x)) + (4*d1)/(-1 + x) - (7.333333333333333*l2)/(-1 + x) + (7.333333333333333*l3)/(-1 + x) - (2*l2p2)/(-1 + x) + (2*l3p2)/(-1 + x) - (2*p1)/(-1 + x) - (0.4444444444444444*(59 + 8*x))/((-1 + x)*(1 + x));
    }

    double Pgpd1ns_CFTFnf_line(double const& x)
    {

      if (x > 0.999)
        {
          const double p1 = pow(1 - x, 2);
          const double p2 = pow(1 - x, 3);
          const double p3 = pow(1 - x, 4);
          return (0.013888888888888888*(-320 + 24*p1 + 32*p2 + 33*p3))/(1 - x);
        }
      const double ln2 = log(2.);
      const double l1  = log(x);
      const double l2  = log(1 + x);
      return (2.6666666666666665*l1)/(-1 + x) - (2.6666666666666665*l2)/(-1 + x) + (2.6666666666666665*ln2)/(-1 + x) + (1.7777777777777777*(4 + x))/((-1 + x)*(1 + x));
    }

    double Pgpd1nsm_CF2_line(double const& x)
    {
      if (x > 0.999)
        {
          const double p1 = pow(1 - x, 2);
          const double p2 = pow(1 - x, 3);
          return 0.5*(-p1 - 2*p2);
        }
      const double ln2 = log(2.);
      const double p1 = ln2 * ln2;
      const double l1 = log(1 - x);
      const double l2 = log(x);
      const double l3 = log(1 + x);
      const double d1 = dilog((-2*x)/(-1 - x));
      const double d2 = dilog((1 - x)/(1 + x));
      const double l2p2 = l2 * l2;
      const double l3p2 = l3 * l3;
      return -13.15947253478581/(1 + x) + (8*d1)/(1 + x) + (8*d2)/(1 + x) - (4*l2p2)/(1 + x) + (4*l3p2)/(1 + x) - (4*p1)/(1 + x) + ln2*((8*l1)/(1 + x) - (8*l2)/(1 + x)) + l1*((8*l2)/(1 + x) - (8*l3)/(1 + x));
    }

    double Pgpd1nsm_CFCA_line(double const& x)
    {
      if (x > 0.999)
        {
          const double p1 = pow(1 - x, 2);
          const double p2 = pow(1 - x, 3);
          return 0.25*(p1 + 2*p2);
        }
      const double ln2 = log(2.);
      const double p1 = ln2 * ln2;
      const double l1 = log(1 - x);
      const double l2 = log(x);
      const double l3 = log(1 + x);
      const double d1 = dilog((-2*x)/(-1 - x));
      const double d2 = dilog((1 - x)/(1 + x));
      const double l2p2 = l2 * l2;
      const double l3p2 = l3 * l3;
      return 6.579736267392905/(1 + x) - (4*d1)/(1 + x) - (4*d2)/(1 + x) + (2*l2p2)/(1 + x) - (2*l3p2)/(1 + x) + (2*p1)/(1 + x) + ln2*((-4*l1)/(1 + x) + (4*l2)/(1 + x)) + l1*((-4*l2)/(1 + x) + (4*l3)/(1 + x));
    }

    double Pgpd1nsm_CFTFnf_line(double const& x)
    {
      if (x > 0.999)
        {
          return 0;
        }
      return 0;
    }

    double Pgpd1ps_CFTF_line(double const& x)
    {
      if (x > 0.999)
        {
          const double p1 = pow(1 - x, 2);
          const double p2 = pow(1 - x, 3);
          return 0.041666666666666664*(204*p1 + 245*p2 + 132*(1 - x));
        }
      const double ln2 = log(2.);
      const double p1 = ln2 * ln2;
      const double l1 = log(x);
      const double l2 = log(1 + x);
      const double l1p2 = l1 * l1;
      const double l2p2 = l2 * l2;
      return l1*(-12/(-1 + x) - (8*l2)/(-1 + x)) + ln2*(-12/(-1 + x) + (8*l1)/(-1 + x) - (8*l2)/(-1 + x)) + (12*l2)/(-1 + x) + (4*l1p2)/(-1 + x) + (4*l2p2)/(-1 + x) + (4*p1)/(-1 + x) - (4*(-4 + x))/(x*(1 + x));
    }

    double Pgpd1qg_TFCF_line(double const& x)
    {
      const double ln2 = log(2.);
      if (x > 0.999)
        {
          const double p1 = ln2 * ln2;
          const double p2 = pow(1 - x, 2);
          const double p3 = pow(1 - x, 3);
          const double p4 = pow(1 - x, 4);
          const double l1 = log(1 - x);
          const double l1p2 = l1 * l1;
          return 0.125*l1p2*(4 + 3*p2 + 2*p3 + 4*(1 - x)) + (0.041666666666666664*l1*(48 + 12*p2 - 24*ln2*p2 + 24*p3 - 18*ln2*p3 + 29*p4 - 12*ln2*p4 - 24*ln2*(1 - x)))/(1 - x) + (0.0020833333333333333*(-960 - 960*ln2 + 3440*p2 - 240*ln2*p2 + 240*p1*p2 - 160*Pi2*p2 + 2555*p3 - 480*ln2*p3 + 180*p1*p3 - 120*Pi2*p3 + 1824*p4 - 580*ln2*p4 + 120*p1*p4 - 80*Pi2*p4 + 3720*(1 - x) + 240*p1*(1 - x) - 160*Pi2*(1 - x)))/(1 - x);
        }
      const double p1 = ln2 * ln2;
      const double x2 = x * x;
      const double p2 = pow(-1 + x, 2);
      const double p3 = pow(1 + x, 2);
      const double l1 = log(1 - x);
      const double l2 = log(x);
      const double l3 = log(1 + x);
      const double d1 = dilog((-1 + x)/(-1 - x));
      const double d2 = dilog((-0.5*(1 - x))/x);
      const double d3 = dilog((-2*x)/(-1 - x));
      const double d4 = dilog((2*x)/(-1 + x));
      const double l1p2 = l1 * l1;
      const double l2p2 = l2 * l2;
      const double l3p2 = l3 * l3;
      return (-2*l3)/p2 - (2*d1)/p3 - (2*d2)/p3 - (2*d3)/p3 - (2*d4)/p3 + l1p2/p3 + l2p2/p3 - (2*l3p2)/p3 + p1/p3 + l2*((2*l3)/p3 + (2*(1 + 5*x2 - 2*x))/(p2*p3)) + ln2*((-4*l1)/p3 + (2*l2)/p3 + (2*l3)/p3 + (2*(1 + 5*x2 - 2*x))/(p2*p3)) - (0.6666666666666666*(39 - 2*Pi2 - 45*x + 2*Pi2*x))/(p3*(-1 + x)) + l1*((-4*l2)/p3 + (2*l3)/p3 - (8*x)/(p3*(-1 + x)));
    }

    double Pgpd1qg_TFCA_line(double const& x)
    {
      const double ln2 = log(2.);
      if (x > 0.999)
        {
          const double p1 = ln2 * ln2;
          const double p2 = pow(1 - x, 2);
          const double p3 = pow(1 - x, 3);
          const double p4 = pow(1 - x, 4);
          const double l1 = log(1 - x);
          const double l1p2 = l1 * l1;
          return 0.125*l1p2*(-4 - 3*p2 - 2*p3 - 4*(1 - x)) + (0.041666666666666664*l1*(-48 + 24*ln2*p2 - 3*p3 + 18*ln2*p3 - 4*p4 + 12*ln2*p4 + 24*ln2*(1 - x)))/(1 - x) + (0.0006944444444444445*(2880 + 2880*ln2 + 4200*p2 - 720*p1*p2 + 240*Pi2*p2 + 8400*p3 + 180*ln2*p3 - 540*p1*p3 + 180*Pi2*p3 + 11683*p4 + 240*ln2*p4 - 360*p1*p4 + 120*Pi2*p4 - 720*p1*(1 - x) + 240*Pi2*(1 - x)))/(1 - x);
        }
      const double p1 = ln2 * ln2;
      const double x2 = x * x;
      const double p2 = pow(-1 + x, 2);
      const double p3 = pow(1 + x, 2);
      const double l1 = log(1 - x);
      const double l2 = log(x);
      const double l3 = log(1 + x);
      const double d1 = dilog((-0.5*(1 - x))/x);
      const double d2 = dilog((-2*x)/(-1 - x));
      const double d3 = dilog((2*x)/(-1 + x));
      const double d4 = dilog((1 - x)/(1 + x));
      const double d5 = dilog((2*x)/(1 + x));
      const double l1p2 = l1 * l1;
      const double l2p2 = l2 * l2;
      const double l3p2 = l3 * l3;
      return (-2*d4)/p2 + (2*d5)/p2 + d3/p3 - (1.5*l1p2)/p3 + (0.5*l2p2*(-9 - 9*x2 - 22*x))/(p2*p3) + (0.5*p1*(-9 - 9*x2 - 22*x))/(p2*p3) + (l3p2*(-3 - 3*x2 - 14*x))/(p2*p3) + (d1*(-1 - x2 - 6*x))/(p2*p3) + (2*d2*(1 + x2 - 6*x))/(p2*p3) - (4*l3*(3 + x))/(p2*(1 + x)) + (0.16666666666666666*(-96 - 72*x2 + Pi2*x2 + 24*x - Pi2*x))/(p3*(-1 + x)*x) + l1*((3*l2)/p3 + (8*x)/(p3*(-1 + x))) + l2*((-4*(-3 + x2 - 6*x))/(p2*p3) + (2*l3*(3 + 3*x2 + 14*x))/(p2*p3)) + ln2*((3*l1)/p3 + (l2*(-9 - 9*x2 - 22*x))/(p2*p3) - (4*(-3 + x2 - 6*x))/(p2*p3) + (2*l3*(3 + 3*x2 + 14*x))/(p2*p3));
    }

    double Pgpd1gq_CF2_line(double const& x)
    {
      const double ln2 = log(2.);
      if (x > 0.999)
        {
          const double p1 = ln2 * ln2;
          const double p2 = pow(1 - x, 2);
          const double p3 = pow(1 - x, 3);
          const double l1 = log(1 - x);
          const double l1p2 = l1 * l1;
          return 0.25*l1p2*(-8 - 14*p2 - 15*p3 - 12*(1 - x)) + 0.16666666666666666*l1*(-36 + 24*ln2 - 84*p2 + 42*ln2*p2 - 94*p3 + 45*ln2*p3 - 66*(1 - x) + 36*ln2*(1 - x)) + 0.020833333333333332*(-576 + 288*ln2 - 96*p1 - 540*p2 + 672*ln2*p2 - 168*p1*p2 - 585*p3 + 752*ln2*p3 - 180*p1*p3 - 504*(1 - x) + 528*ln2*(1 - x) - 144*p1*(1 - x));
        }
      const double p1 = ln2 * ln2;
      const double x2 = x * x;
      const double l1 = log(1 - x);
      const double l2 = log(x);
      const double l3 = log(1 + x);
      const double l1p2 = l1 * l1;
      const double l2p2 = l2 * l2;
      const double l3p2 = l3 * l3;
      return (-4*l3p2)/x - 12/(1 + x) - (4*l2p2)/(1 + x) - (4*p1)/(1 + x) - (4*l1p2)/(x*(1 + x)) + (12*l3*(-1 + x2 + 2*x))/((-1 + x)*x*(1 + x)) + l2*(-12/(-1 + x) + (8*l3)/(1 + x)) + ln2*(-12/(-1 + x) - (8*l2)/(1 + x) + (8*l3)/(1 + x)) + l1*(-12/(x*(1 + x)) + (8*l3)/(x*(1 + x)));
    }

    double Pgpd1gq_CFCA_line(double const& x)
    {
      const double ln2 = log(2.);
      if (x > 0.999)
        {
          const double p1 = ln2 * ln2;
          const double p2 = pow(1 - x, 2);
          const double p3 = pow(1 - x, 3);
          const double l1 = log(1 - x);
          const double l1p2 = l1 * l1;
          return 0.25*l1p2*(8 + 14*p2 + 15*p3 + 12*(1 - x)) + 0.08333333333333333*l1*(88 - 48*ln2 + 250*p2 - 84*ln2*p2 + 301*p3 - 90*ln2*p3 + 180*(1 - x) - 72*ln2*(1 - x)) + 0.027777777777777776*(1216 - 264*ln2 + 72*p1 - 24*Pi2 + 1540*p2 - 750*ln2*p2 + 126*p1*p2 - 42*Pi2*p2 + 1614*p3 - 903*ln2*p3 + 135*p1*p3 - 45*Pi2*p3 + 1416*(1 - x) - 540*ln2*(1 - x) + 108*p1*(1 - x) - 36*Pi2*(1 - x));
        }
      const double p1 = ln2 * ln2;
      const double x2 = x * x;
      const double l1 = log(1 - x);
      const double l2 = log(x);
      const double l3 = log(1 + x);
      const double d1 = dilog((-1 + x)/(-1 - x));
      const double d2 = dilog((-0.5*(1 - x))/x);
      const double d3 = dilog((-2*x)/(-1 - x));
      const double d4 = dilog((2*x)/(-1 + x));
      const double d5 = dilog((1 - x)/(1 + x));
      const double d6 = dilog((2*x)/(1 + x));
      const double l1p2 = l1 * l1;
      const double l2p2 = l2 * l2;
      const double l3p2 = l3 * l3;
      return (-4*d5)/((-1 + x)*x) + (4*d6)/((-1 + x)*x) - (4*d1)/(x*(1 + x)) - (2*d4)/(x*(1 + x)) + (3*l1p2)/(x*(1 + x)) - (8*d3)/((-1 + x)*x*(1 + x)) + (l2p2*(-1 - 8*x2 - 11*x))/((-1 + x)*x*(1 + x)) + (p1*(-1 - 8*x2 - 11*x))/((-1 + x)*x*(1 + x)) - (2*d2*(1 + 3*x))/((-1 + x)*x*(1 + x)) - (2*l3p2*(1 + 4*x))/((-1 + x)*x) - (1.3333333333333333*l3*(-11 + 18*x2 + 29*x))/((-1 + x)*x*(1 + x)) + (0.1111111111111111*(284 - 21*Pi2 + 108*x))/(x*(1 + x)) + l1*(14.666666666666666/(x*(1 + x)) - (2*l2)/(x*(1 + x)) - (4*l3)/(x*(1 + x))) + l2*(24/(-1 + x) + (8*l3*(3 + 2*x))/((-1 + x)*(1 + x))) + ln2*(24/(-1 + x) - (2*l1)/(x*(1 + x)) + (8*l3*(3 + 2*x))/((-1 + x)*(1 + x)) - (2*l2*(1 + 8*x2 + 11*x))/((-1 + x)*x*(1 + x)));
    }

    double Pgpd1gq_CFTFnf_line(double const& x)
    {
      const double ln2 = log(2.);
      if (x > 0.999)
        {
          const double p1 = pow(1 - x, 2);
          const double p2 = pow(1 - x, 3);
          const double l1 = log(1 - x);
          return 0.3333333333333333*l1*(-8 - 14*p1 - 15*p2 - 12*(1 - x)) + 0.05555555555555555*(-160 + 48*ln2 - 322*p1 + 84*ln2*p1 - 353*p2 + 90*ln2*p2 - 264*(1 - x) + 72*ln2*(1 - x));
        }
      const double l1 = log(1 - x);
      const double l2 = log(1 + x);
      return -17.77777777777778/(x*(1 + x)) - (5.333333333333333*l1)/(x*(1 + x)) + (5.333333333333333*l2)/(x*(1 + x));
    }

    double Pgpd1gg_CA2_line(double const& x)
    {
      const double ln2 = log(2.);
      if (x > 0.999)
        {
          const double p1 = pow(1 - x, 2);
          const double p2 = pow(1 - x, 3);
          const double p3 = pow(1 - x, 4);
          const double l1 = log(1 - x);
          return 0.020833333333333332*l1*(96 + 248*p1 + 335*p2 + 168*(1 - x)) + (0.001736111111111111*(8576 - 384*Pi2 + 14704*p1 - 2016*ln2*p1 - 480*Pi2*p1 + 16296*p2 - 2976*ln2*p2 - 576*Pi2*p2 + 16983*p3 - 4020*ln2*p3 - 648*Pi2*p3 + 11744*(1 - x) - 1152*ln2*(1 - x) - 384*Pi2*(1 - x)))/(1 - x);
        }
      const double p1 = ln2 * ln2;
      const double x2 = x * x;
      const double x3 = x * x * x;
      const double p2 = pow(-1 + x, 2);
      const double p3 = pow(1 + x, 2);
      const double l1 = log(1 - x);
      const double l2 = log(x);
      const double l3 = log(1 + x);
      const double d1 = dilog((-1 + x)/(-1 - x));
      const double d2 = dilog((-0.5*(1 - x))/x);
      const double d3 = dilog((-2*x)/(-1 - x));
      const double d4 = dilog((2*x)/(-1 + x));
      const double d5 = dilog((1 - x)/(1 + x));
      const double d6 = dilog((2*x)/(1 + x));
      const double l1p2 = l1 * l1;
      const double l2p2 = l2 * l2;
      const double l3p2 = l3 * l3;
      return l1*((2*l2*(1 + x2))/(p3*(-1 + x)*x) - (4*l3*(1 + x2))/(p3*(-1 + x)*x)) + (8*d3*(1 + x2))/(p2*p3*x) + (4*d1*(1 + x2))/(p3*(-1 + x)*x) + (2*d4*(1 + x2))/(p3*(-1 + x)*x) + (l1p2*(1 + x2))/(p3*(-1 + x)*x) + (0.1111111111111111*(-248 + 21*Pi2 - 260*x2 + 21*Pi2*x2 - 148*x))/(p3*(-1 + x)*x) + (4*d5*(1 + x2))/(p2*x*(1 + x)) - (4*d6*(1 + x2))/(p2*x*(1 + x)) + (2*d2*(1 + x2 + 3*x3 + 3*x))/(p2*p3*x) + (2*l3p2*(-1 + 7*x2 + 8*x))/(p2*x*(1 + x)) + (l2p2*(1 + 33*x2 + 11*x3 + 11*x))/(p2*p3*x) + (p1*(1 + 33*x2 + 11*x3 + 11*x))/(p2*p3*x) - (1.3333333333333333*l3*(-7 + 17*x))/(p2*(1 + x)) + l2*((-8*l3*(3 + 3*x2 + 8*x))/(p2*p3) + (1.3333333333333333*(-7 + 17*x))/(p2*(1 + x))) + ln2*((2*l1*(1 + x2))/(p3*(-1 + x)*x) - (8*l3*(3 + 3*x2 + 8*x))/(p2*p3) + (2*l2*(1 + 33*x2 + 11*x3 + 11*x))/(p2*p3*x) + (1.3333333333333333*(-7 + 17*x))/(p2*(1 + x)));
    }

    double Pgpd1gg_CATFnf_line(double const& x)
    {
      if (x > 0.999)
        {
          const double p1 = pow(1 - x, 2);
          const double p2 = pow(1 - x, 3);
          const double p3 = pow(1 - x, 4);
          return (0.005555555555555556*(-800 - 2200*p1 - 2705*p2 - 3044*p3 - 1520*(1 - x)))/(1 - x);
        }
      const double ln2 = log(2.);
      const double x2 = x * x;
      const double p1 = pow(-1 + x, 2);
      const double p2 = pow(1 + x, 2);
      const double l1 = log(x);
      const double l2 = log(1 + x);
      return (-5.333333333333333*l1)/p1 + (5.333333333333333*l2)/p1 - (5.333333333333333*ln2)/p1 + (0.8888888888888888*(23 + 8*x2 + x))/(p2*(-1 + x)*x);
    }

    double Pgpd1gg_CFTFnf_line(double const& x)
    {
      if (x > 0.999)
        {
          const double p1 = pow(1 - x, 2);
          const double p2 = pow(1 - x, 3);
          return 0.008333333333333333*(-240 - 15*p1 + 114*p2 - 160*(1 - x));
        }
      const double ln2 = log(2.);
      const double p1 = ln2 * ln2;
      const double x2 = x * x;
      const double p2 = pow(-1 + x, 2);
      const double p3 = pow(1 + x, 2);
      const double l1 = log(x);
      const double l2 = log(1 + x);
      const double l1p2 = l1 * l1;
      const double l2p2 = l2 * l2;
      return (-8*l1p2)/p2 - (8*l2p2)/p2 - (8*p1)/p2 + (16*l2*(1 + 3*x))/(p2*(1 + x)) + (5.333333333333333*(-1 + 5*x2 + 8*x))/(p3*(-1 + x)*x) + l1*((16*l2)/p2 - (16*(1 + 3*x))/(p2*(1 + x))) + ln2*((-16*l1)/p2 + (16*l2)/p2 - (16*(1 + 3*x))/(p2*(1 + x)));
    }

  }
  // END generated kappa = 1 line functions

  // BEGIN generated near y = 1 series (LightConeGPDs/singlet/apfelxx/gen_near1.wl; do not edit by hand): the two-loop
  // non-singlet (P(x), normalisation of Pgpd1qq) and gluon-gluon kernels at y = 1 -+ h, fixed kappa (xi = kappa y), to O(h^3), without
  // their pole c/h (c = A for kappa < 1, A/2 for kappa > 1, the part subtracted by Singular()): the regular part. For h small
  // compared to 1e-4 and |1 - kappa|, where the closed forms lose digits.
  namespace
  {
    double Pgpd1ns_CF2_near1(double const& y, double const& kappa)
    {
      if (y > 1)
        {
          // X2
          const double ln2 = log(2.);
          const double h = y - 1;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa;
          const double p5 = kappa * kappa * kappa * kappa;
          const double p6 = pow(kappa, 5);
          const double p7 = pow(kappa, 6);
          const double p8 = pow(kappa, 7);
          const double p9 = ln2 * ln2;
          const double p10 = pow(-1 + kappa, 2);
          const double p11 = pow(-1 + kappa, 3);
          const double p12 = pow(-1 + kappa, 4);
          const double p13 = pow(1 + kappa, 2);
          const double p14 = pow(1 + kappa, 3);
          const double p15 = pow(1 + kappa, 4);
          const double l1 = log(h);
          const double l2 = log(1 - (0.5*(-1 + kappa))/kappa);
          const double l3 = log(-1 + kappa);
          const double l4 = log(kappa);
          const double l5 = log(1 + kappa);
          const double d1 = dilog((0.5*(-1 + kappa))/kappa);
          const double l3p2 = l3 * l3;
          const double l4p2 = l4 * l4;
          const double l5p2 = l5 * l5;
          return 22/((-1 + kappa)*(1 + kappa)) - 2/((-1 + kappa)*kappa*(1 + kappa)) - (8*kappa)/((-1 + kappa)*(1 + kappa)) + (8*d1)/((-1 + kappa)*kappa*(1 + kappa)) + (8*kappa*d1)/((-1 + kappa)*(1 + kappa)) + (8*l1)/(-1 + kappa) - (14*l3)/((-1 + kappa)*(1 + kappa)) - l3/((-1 + kappa)*kappa*(1 + kappa)) - (kappa*l3)/((-1 + kappa)*(1 + kappa)) + (2*l4)/((-1 + kappa)*kappa*(1 + kappa)) + (2*kappa*l4)/((-1 + kappa)*(1 + kappa)) - (4*l3*l4)/((-1 + kappa)*(1 + kappa)) - (10*l3*l4)/((-1 + kappa)*kappa*(1 + kappa)) - (10*kappa*l3*l4)/((-1 + kappa)*(1 + kappa)) + (6*l5)/((-1 + kappa)*(1 + kappa)) - l5/((-1 + kappa)*kappa*(1 + kappa)) - (9*kappa*l5)/((-1 + kappa)*(1 + kappa)) + (12*l3*l5)/((-1 + kappa)*kappa*(1 + kappa)) + (12*kappa*l3*l5)/((-1 + kappa)*(1 + kappa)) + (4*l4*l5)/((-1 + kappa)*(1 + kappa)) - (2*l4*l5)/((-1 + kappa)*kappa*(1 + kappa)) - (2*kappa*l4*l5)/((-1 + kappa)*(1 + kappa)) + (2*ln2)/((-1 + kappa)*kappa*(1 + kappa)) + (2*kappa*ln2)/((-1 + kappa)*(1 + kappa)) - (4*l3*ln2)/((-1 + kappa)*(1 + kappa)) - (10*l3*ln2)/((-1 + kappa)*kappa*(1 + kappa)) - (10*kappa*l3*ln2)/((-1 + kappa)*(1 + kappa)) + (12*l4*ln2)/((-1 + kappa)*kappa*(1 + kappa)) + (12*kappa*l4*ln2)/((-1 + kappa)*(1 + kappa)) + (4*l5*ln2)/((-1 + kappa)*(1 + kappa)) - (2*l5*ln2)/((-1 + kappa)*kappa*(1 + kappa)) - (2*kappa*l5*ln2)/((-1 + kappa)*(1 + kappa)) + (2*l3p2)/((-1 + kappa)*(1 + kappa)) - l3p2/((-1 + kappa)*kappa*(1 + kappa)) - (kappa*l3p2)/((-1 + kappa)*(1 + kappa)) + (6*l4p2)/((-1 + kappa)*kappa*(1 + kappa)) + (6*kappa*l4p2)/((-1 + kappa)*(1 + kappa)) - (2*l5p2)/((-1 + kappa)*(1 + kappa)) - (5*l5p2)/((-1 + kappa)*kappa*(1 + kappa)) - (5*kappa*l5p2)/((-1 + kappa)*(1 + kappa)) + (6*p9)/((-1 + kappa)*kappa*(1 + kappa)) + (6*kappa*p9)/((-1 + kappa)*(1 + kappa)) - (4*h*l1)/((1 + kappa)*p10) - (4*h*kappa*l1)/((1 + kappa)*p10) - (8*h*l1*p3)/((1 + kappa)*p10) - (11*h)/(p10*p13) - (4*h)/(kappa*p10*p13) + (2*h*kappa)/(p10*p13) - (24*h*kappa*d1)/(p10*p13) - (8*h*l2)/(p10*p13) - (8*h*l2)/(kappa*p10*p13) - (8*h*kappa*l2)/(p10*p13) + (3*h*l3)/(p10*p13) + (4*h*l3)/(kappa*p10*p13) + (7*h*kappa*l3)/(p10*p13) - (8*h*l4)/(p10*p13) - (8*h*l4)/(kappa*p10*p13) - (14*h*kappa*l4)/(p10*p13) + (2*h*l3*l4)/(p10*p13) + (30*h*kappa*l3*l4)/(p10*p13) + (9*h*l5)/(p10*p13) + (4*h*l5)/(kappa*p10*p13) + (15*h*kappa*l5)/(p10*p13) - (36*h*kappa*l3*l5)/(p10*p13) - (2*h*l4*l5)/(p10*p13) + (6*h*kappa*l4*l5)/(p10*p13) - (8*h*ln2)/(p10*p13) - (8*h*ln2)/(kappa*p10*p13) - (14*h*kappa*ln2)/(p10*p13) + (2*h*l3*ln2)/(p10*p13) + (30*h*kappa*l3*ln2)/(p10*p13) - (36*h*kappa*l4*ln2)/(p10*p13) - (2*h*l5*ln2)/(p10*p13) + (6*h*kappa*l5*ln2)/(p10*p13) - (39*h*p3)/(p10*p13) - (8*h*l2*p3)/(p10*p13) + (17*h*l3*p3)/(p10*p13) - (8*h*l4*p3)/(p10*p13) + (6*h*l3*l4*p3)/(p10*p13) + (3*h*l5*p3)/(p10*p13) - (6*h*l4*l5*p3)/(p10*p13) - (8*h*ln2*p3)/(p10*p13) + (6*h*l3*ln2*p3)/(p10*p13) - (6*h*l5*ln2*p3)/(p10*p13) - (8*h*d1*p4)/(p10*p13) + (h*l3*p4)/(p10*p13) - (2*h*l4*p4)/(p10*p13) + (10*h*l3*l4*p4)/(p10*p13) + (9*h*l5*p4)/(p10*p13) - (12*h*l3*l5*p4)/(p10*p13) + (2*h*l4*l5*p4)/(p10*p13) - (2*h*ln2*p4)/(p10*p13) + (10*h*l3*ln2*p4)/(p10*p13) - (12*h*l4*ln2*p4)/(p10*p13) + (2*h*l5*ln2*p4)/(p10*p13) - (h*l3p2)/(p10*p13) + (3*h*kappa*l3p2)/(p10*p13) - (3*h*p3*l3p2)/(p10*p13) + (h*p4*l3p2)/(p10*p13) - (18*h*kappa*l4p2)/(p10*p13) - (6*h*p4*l4p2)/(p10*p13) + (h*l5p2)/(p10*p13) + (15*h*kappa*l5p2)/(p10*p13) + (3*h*p3*l5p2)/(p10*p13) + (5*h*p4*l5p2)/(p10*p13) - (18*h*kappa*p9)/(p10*p13) - (6*h*p4*p9)/(p10*p13) + (2.6666666666666665*l1*p1)/(p11*p13) + (1.3333333333333333*kappa*l1*p1)/(p11*p13) + (14.666666666666666*l1*p1*p3)/(p11*p13) + (8*l1*p1*p4)/(p11*p13) + (8*l1*p1*p5)/(p11*p13) + (3.7777777777777777*p1)/(p11*p14) - (3*p1)/(kappa*p11*p14) + (4.666666666666667*kappa*p1)/(p11*p14) + (8*kappa*d1*p1)/(p11*p14) - (4*l2*p1)/(kappa*p11*p14) + (32*kappa*l2*p1)/(p11*p14) - (5.333333333333333*l3*p1)/(p11*p14) + (2*l3*p1)/(kappa*p11*p14) - (17*kappa*l3*p1)/(p11*p14) - (4*l4*p1)/(kappa*p11*p14) + (34*kappa*l4*p1)/(p11*p14) - (10*kappa*l3*l4*p1)/(p11*p14) + (2.6666666666666665*l5*p1)/(p11*p14) + (2*l5*p1)/(kappa*p11*p14) - (21*kappa*l5*p1)/(p11*p14) + (12*kappa*l3*l5*p1)/(p11*p14) - (2*kappa*l4*l5*p1)/(p11*p14) - (4*ln2*p1)/(kappa*p11*p14) + (34*kappa*ln2*p1)/(p11*p14) - (10*kappa*l3*ln2*p1)/(p11*p14) + (12*kappa*l4*ln2*p1)/(p11*p14) - (2*kappa*l5*ln2*p1)/(p11*p14) + (47.333333333333336*p1*p3)/(p11*p14) + (32*l2*p1*p3)/(p11*p14) - (12*l3*p1*p3)/(p11*p14) + (32*l4*p1*p3)/(p11*p14) - (8*l3*l4*p1*p3)/(p11*p14) - (36*l5*p1*p3)/(p11*p14) + (8*l4*l5*p1*p3)/(p11*p14) + (32*ln2*p1*p3)/(p11*p14) - (8*l3*ln2*p1*p3)/(p11*p14) + (8*l5*ln2*p1*p3)/(p11*p14) + (7.222222222222222*p1*p4)/(p11*p14) + (48*d1*p1*p4)/(p11*p14) + (20*l2*p1*p4)/(p11*p14) - (16*l3*p1*p4)/(p11*p14) + (32*l4*p1*p4)/(p11*p14) - (60*l3*l4*p1*p4)/(p11*p14) - (38.666666666666664*l5*p1*p4)/(p11*p14) + (72*l3*l5*p1*p4)/(p11*p14) - (12*l4*l5*p1*p4)/(p11*p14) + (32*ln2*p1*p4)/(p11*p14) - (60*l3*ln2*p1*p4)/(p11*p14) + (72*l4*ln2*p1*p4)/(p11*p14) - (12*l5*ln2*p1*p4)/(p11*p14) + (56*p1*p5)/(p11*p14) + (16*l2*p1*p5)/(p11*p14) - (20*l3*p1*p5)/(p11*p14) + (16*l4*p1*p5)/(p11*p14) - (8*l3*l4*p1*p5)/(p11*p14) - (12*l5*p1*p5)/(p11*p14) + (8*l4*l5*p1*p5)/(p11*p14) + (16*ln2*p1*p5)/(p11*p14) - (8*l3*ln2*p1*p5)/(p11*p14) + (8*l5*ln2*p1*p5)/(p11*p14) + (4*p1*p6)/(p11*p14) + (8*d1*p1*p6)/(p11*p14) - (l3*p1*p6)/(p11*p14) + (2*l4*p1*p6)/(p11*p14) - (10*l3*l4*p1*p6)/(p11*p14) - (9*l5*p1*p6)/(p11*p14) + (12*l3*l5*p1*p6)/(p11*p14) - (2*l4*l5*p1*p6)/(p11*p14) + (2*ln2*p1*p6)/(p11*p14) - (10*l3*ln2*p1*p6)/(p11*p14) + (12*l4*ln2*p1*p6)/(p11*p14) - (2*l5*ln2*p1*p6)/(p11*p14) - (kappa*p1*l3p2)/(p11*p14) + (4*p1*p3*l3p2)/(p11*p14) - (6*p1*p4*l3p2)/(p11*p14) + (4*p1*p5*l3p2)/(p11*p14) - (p1*p6*l3p2)/(p11*p14) + (6*kappa*p1*l4p2)/(p11*p14) + (36*p1*p4*l4p2)/(p11*p14) + (6*p1*p6*l4p2)/(p11*p14) - (5*kappa*p1*l5p2)/(p11*p14) - (4*p1*p3*l5p2)/(p11*p14) - (30*p1*p4*l5p2)/(p11*p14) - (4*p1*p5*l5p2)/(p11*p14) - (5*p1*p6*l5p2)/(p11*p14) + (6*kappa*p1*p9)/(p11*p14) + (36*p1*p4*p9)/(p11*p14) + (6*p1*p6*p9)/(p11*p14) + (1.3333333333333333*l1*p2)/(p12*p14) - (1.3333333333333333*kappa*l1*p2)/(p12*p14) - (14.666666666666666*l1*p2*p3)/(p12*p14) - (8*l1*p2*p4)/(p12*p14) - (32*l1*p2*p5)/(p12*p14) - (12*l1*p2*p6)/(p12*p14) - (8*l1*p2*p7)/(p12*p14) + (3.388888888888889*p2)/(p12*p15) - (2.3333333333333335*p2)/(kappa*p12*p15) + (7*kappa*p2)/(p12*p15) - (2.6666666666666665*l2*p2)/(kappa*p12*p15) + (9.333333333333334*kappa*l2*p2)/(p12*p15) - (2.6666666666666665*l3*p2)/(p12*p15) + (1.3333333333333333*l3*p2)/(kappa*p12*p15) - (4.666666666666667*kappa*l3*p2)/(p12*p15) - (2.6666666666666665*l4*p2)/(kappa*p12*p15) + (9.333333333333334*kappa*l4*p2)/(p12*p15) + (1.3333333333333333*l5*p2)/(p12*p15) + (1.3333333333333333*l5*p2)/(kappa*p12*p15) - (4.666666666666667*kappa*l5*p2)/(p12*p15) - (2.6666666666666665*ln2*p2)/(kappa*p12*p15) + (9.333333333333334*kappa*ln2*p2)/(p12*p15) - (28.666666666666668*p2*p3)/(p12*p15) - (10.666666666666666*l2*p2*p3)/(p12*p15) + (25.666666666666668*l3*p2*p3)/(p12*p15) - (10.666666666666666*l4*p2*p3)/(p12*p15) + (2*l3*l4*p2*p3)/(p12*p15) + (l5*p2*p3)/(p12*p15) - (2*l4*l5*p2*p3)/(p12*p15) - (10.666666666666666*ln2*p2*p3)/(p12*p15) + (2*l3*ln2*p2*p3)/(p12*p15) - (2*l5*ln2*p2*p3)/(p12*p15) - (3.888888888888889*p2*p4)/(p12*p15) - (40*d1*p2*p4)/(p12*p15) - (88*l2*p2*p4)/(p12*p15) + (49*l3*p2*p4)/(p12*p15) - (98*l4*p2*p4)/(p12*p15) + (50*l3*l4*p2*p4)/(p12*p15) + (71.66666666666667*l5*p2*p4)/(p12*p15) - (60*l3*l5*p2*p4)/(p12*p15) + (10*l4*l5*p2*p4)/(p12*p15) - (98*ln2*p2*p4)/(p12*p15) + (50*l3*ln2*p2*p4)/(p12*p15) - (60*l4*ln2*p2*p4)/(p12*p15) + (10*l5*ln2*p2*p4)/(p12*p15) - (125.5*p2*p5)/(p12*p15) - (82.66666666666667*l2*p2*p5)/(p12*p15) + (28.666666666666668*l3*p2*p5)/(p12*p15) - (82.66666666666667*l4*p2*p5)/(p12*p15) + (20*l3*l4*p2*p5)/(p12*p15) + (94*l5*p2*p5)/(p12*p15) - (20*l4*l5*p2*p5)/(p12*p15) - (82.66666666666667*ln2*p2*p5)/(p12*p15) + (20*l3*ln2*p2*p5)/(p12*p15) - (20*l5*ln2*p2*p5)/(p12*p15) - (28.333333333333332*p2*p6)/(p12*p15) - (80*d1*p2*p6)/(p12*p15) - (36*l2*p2*p6)/(p12*p15) + (28*l3*p2*p6)/(p12*p15) - (56*l4*p2*p6)/(p12*p15) + (100*l3*l4*p2*p6)/(p12*p15) + (72*l5*p2*p6)/(p12*p15) - (120*l3*l5*p2*p6)/(p12*p15) + (20*l4*l5*p2*p6)/(p12*p15) - (56*ln2*p2*p6)/(p12*p15) + (100*l3*ln2*p2*p6)/(p12*p15) - (120*l4*ln2*p2*p6)/(p12*p15) + (20*l5*ln2*p2*p6)/(p12*p15) - (73.66666666666667*p2*p7)/(p12*p15) - (24*l2*p2*p7)/(p12*p15) + (23*l3*p2*p7)/(p12*p15) - (24*l4*p2*p7)/(p12*p15) + (10*l3*l4*p2*p7)/(p12*p15) + (21*l5*p2*p7)/(p12*p15) - (10*l4*l5*p2*p7)/(p12*p15) - (24*ln2*p2*p7)/(p12*p15) + (10*l3*ln2*p2*p7)/(p12*p15) - (10*l5*ln2*p2*p7)/(p12*p15) - (6.666666666666667*p2*p8)/(p12*p15) - (8*d1*p2*p8)/(p12*p15) + (l3*p2*p8)/(p12*p15) - (2*l4*p2*p8)/(p12*p15) + (10*l3*l4*p2*p8)/(p12*p15) + (9*l5*p2*p8)/(p12*p15) - (12*l3*l5*p2*p8)/(p12*p15) + (2*l4*l5*p2*p8)/(p12*p15) - (2*ln2*p2*p8)/(p12*p15) + (10*l3*ln2*p2*p8)/(p12*p15) - (12*l4*ln2*p2*p8)/(p12*p15) + (2*l5*ln2*p2*p8)/(p12*p15) - (p2*p3*l3p2)/(p12*p15) + (5*p2*p4*l3p2)/(p12*p15) - (10*p2*p5*l3p2)/(p12*p15) + (10*p2*p6*l3p2)/(p12*p15) - (5*p2*p7*l3p2)/(p12*p15) + (p2*p8*l3p2)/(p12*p15) - (30*p2*p4*l4p2)/(p12*p15) - (60*p2*p6*l4p2)/(p12*p15) - (6*p2*p8*l4p2)/(p12*p15) + (p2*p3*l5p2)/(p12*p15) + (25*p2*p4*l5p2)/(p12*p15) + (10*p2*p5*l5p2)/(p12*p15) + (50*p2*p6*l5p2)/(p12*p15) + (5*p2*p7*l5p2)/(p12*p15) + (5*p2*p8*l5p2)/(p12*p15) - (30*p2*p4*p9)/(p12*p15) - (60*p2*p6*p9)/(p12*p15) - (6*p2*p8*p9)/(p12*p15);
        }
      else if (kappa < 1)
        {
          // DGLAP
          const double h = 1 - y;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa;
          const double p5 = kappa * kappa * kappa * kappa;
          const double p6 = pow(kappa, 5);
          const double p7 = pow(kappa, 6);
          const double p8 = pow(kappa, 7);
          const double p9 = pow(-1 + kappa, 2);
          const double p10 = pow(-1 + kappa, 3);
          const double p11 = pow(-1 + kappa, 4);
          const double p12 = pow(1 + kappa, 2);
          const double p13 = pow(1 + kappa, 3);
          const double p14 = pow(1 + kappa, 4);
          const double l1 = log(h);
          const double l2 = log(1 - kappa);
          const double l3 = log(1 + kappa);
          const double l4 = log(1 + (2*kappa)/(-1 - kappa));
          const double d1 = dilog((-2*kappa)/(-1 - kappa));
          const double d2 = dilog((2*kappa)/(1 + kappa));
          return -12/((-1 + kappa)*(1 + kappa)) - (8*d1)/((-1 + kappa)*kappa*(1 + kappa)) - (8*kappa*d1)/((-1 + kappa)*(1 + kappa)) + (8*d2)/((-1 + kappa)*kappa*(1 + kappa)) + (8*kappa*d2)/((-1 + kappa)*(1 + kappa)) - (16*l1)/((-1 + kappa)*(1 + kappa)) + (8*l2)/((-1 + kappa)*(1 + kappa)) + (8*kappa*l2)/((-1 + kappa)*(1 + kappa)) + (8*l3)/((-1 + kappa)*(1 + kappa)) - (8*kappa*l3)/((-1 + kappa)*(1 + kappa)) - (6*h)/(p9*p12) - (24*h*kappa*d1)/(p9*p12) + (24*h*kappa*d2)/(p9*p12) - (8*h*l1)/(p9*p12) + (12*h*l2)/(p9*p12) - (8*h*l2)/(kappa*p9*p12) - (4*h*l3)/(p9*p12) + (8*h*l3)/(kappa*p9*p12) - (8*h*l4)/(p9*p12) + (8*h*l4)/(kappa*p9*p12) + (8*h*kappa*l4)/(p9*p12) - (46*h*p3)/(p9*p12) - (24*h*l1*p3)/(p9*p12) + (20*h*l2*p3)/(p9*p12) + (4*h*l3*p3)/(p9*p12) - (8*h*l4*p3)/(p9*p12) - (8*h*d1*p4)/(p9*p12) + (8*h*d2*p4)/(p9*p12) + (8*h*l2*p4)/(p9*p12) - (8*h*l3*p4)/(p9*p12) + (4*p1)/(p10*p13) - (8*kappa*d1*p1)/(p10*p13) + (8*kappa*d2*p1)/(p10*p13) - (5.333333333333333*l1*p1)/(p10*p13) + (2.6666666666666665*l2*p1)/(p10*p13) + (4*l2*p1)/(kappa*p10*p13) - (28*kappa*l2*p1)/(p10*p13) + (2.6666666666666665*l3*p1)/(p10*p13) - (4*l3*p1)/(kappa*p10*p13) + (28*kappa*l3*p1)/(p10*p13) - (4*l4*p1)/(kappa*p10*p13) + (32*kappa*l4*p1)/(p10*p13) - (44*p1*p3)/(p10*p13) - (32*l1*p1*p3)/(p10*p13) + (48*l2*p1*p3)/(p10*p13) - (16*l3*p1*p3)/(p10*p13) - (32*l4*p1*p3)/(p10*p13) - (48*d1*p1*p4)/(p10*p13) + (48*d2*p1*p4)/(p10*p13) + (2.6666666666666665*l2*p1*p4)/(p10*p13) - (2.6666666666666665*l3*p1*p4)/(p10*p13) + (20*l4*p1*p4)/(p10*p13) - (80*p1*p5)/(p10*p13) - (32*l1*p1*p5)/(p10*p13) + (32*l2*p1*p5)/(p10*p13) - (16*l4*p1*p5)/(p10*p13) - (8*d1*p1*p6)/(p10*p13) + (8*d2*p1*p6)/(p10*p13) + (8*l2*p1*p6)/(p10*p13) - (8*l3*p1*p6)/(p10*p13) - (0.3333333333333333*p2)/(p11*p14) + (2.6666666666666665*l1*p2)/(p11*p14) - (1.3333333333333333*l2*p2)/(p11*p14) - (2.6666666666666665*l2*p2)/(kappa*p11*p14) + (9.333333333333334*kappa*l2*p2)/(p11*p14) - (1.3333333333333333*l3*p2)/(p11*p14) + (2.6666666666666665*l3*p2)/(kappa*p11*p14) - (9.333333333333334*kappa*l3*p2)/(p11*p14) + (2.6666666666666665*l4*p2)/(kappa*p11*p14) - (9.333333333333334*kappa*l4*p2)/(p11*p14) + (4*p2*p3)/(p11*p14) - (32*l1*p2*p3)/(p11*p14) + (26.666666666666668*l2*p2*p3)/(p11*p14) + (5.333333333333333*l3*p2*p3)/(p11*p14) - (10.666666666666666*l4*p2*p3)/(p11*p14) - (40*d1*p2*p4)/(p11*p14) + (40*d2*p2*p4)/(p11*p14) - (65.33333333333333*l2*p2*p4)/(p11*p14) + (65.33333333333333*l3*p2*p4)/(p11*p14) + (88*l4*p2*p4)/(p11*p14) - (147*p2*p5)/(p11*p14) - (80*l1*p2*p5)/(p11*p14) + (122.66666666666667*l2*p2*p5)/(p11*p14) - (42.666666666666664*l3*p2*p5)/(p11*p14) - (82.66666666666667*l4*p2*p5)/(p11*p14) - (80*d1*p2*p6)/(p11*p14) + (80*d2*p2*p6)/(p11*p14) + (8*l2*p2*p6)/(p11*p14) - (8*l3*p2*p6)/(p11*p14) + (36*l4*p2*p6)/(p11*p14) - (115.33333333333333*p2*p7)/(p11*p14) - (40*l1*p2*p7)/(p11*p14) + (44*l2*p2*p7)/(p11*p14) - (4*l3*p2*p7)/(p11*p14) - (24*l4*p2*p7)/(p11*p14) - (8*d1*p2*p8)/(p11*p14) + (8*d2*p2*p8)/(p11*p14) + (8*l2*p2*p8)/(p11*p14) - (8*l3*p2*p8)/(p11*p14);
        }
      else
        {
          // X1
          const double ln2 = log(2.);
          const double h = 1 - y;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa;
          const double p5 = kappa * kappa * kappa * kappa;
          const double p6 = pow(kappa, 5);
          const double p7 = pow(kappa, 6);
          const double p8 = pow(kappa, 7);
          const double p9 = ln2 * ln2;
          const double p10 = pow(-1 + kappa, 2);
          const double p11 = pow(-1 + kappa, 3);
          const double p12 = pow(-1 + kappa, 4);
          const double p13 = pow(1 + kappa, 2);
          const double p14 = pow(1 + kappa, 3);
          const double p15 = pow(1 + kappa, 4);
          const double l1 = log(h);
          const double l2 = log(-1 + kappa);
          const double l3 = log(kappa);
          const double l4 = log(1 + kappa);
          const double d1 = dilog((0.5*(1 + kappa))/kappa);
          const double l2p2 = l2 * l2;
          const double l3p2 = l3 * l3;
          const double l4p2 = l4 * l4;
          return 10/((-1 + kappa)*(1 + kappa)) + 11.15947253478581/((-1 + kappa)*kappa*(1 + kappa)) + (5.1594725347858095*kappa)/((-1 + kappa)*(1 + kappa)) - (8*d1)/((-1 + kappa)*kappa*(1 + kappa)) - (8*kappa*d1)/((-1 + kappa)*(1 + kappa)) + (8*l1)/(1 + kappa) - (6*l2)/((-1 + kappa)*(1 + kappa)) - l2/((-1 + kappa)*kappa*(1 + kappa)) + (7*kappa*l2)/((-1 + kappa)*(1 + kappa)) + (2*l3)/((-1 + kappa)*kappa*(1 + kappa)) + (2*kappa*l3)/((-1 + kappa)*(1 + kappa)) - (4*l2*l3)/((-1 + kappa)*(1 + kappa)) - (2*l2*l3)/((-1 + kappa)*kappa*(1 + kappa)) - (2*kappa*l2*l3)/((-1 + kappa)*(1 + kappa)) + (14*l4)/((-1 + kappa)*(1 + kappa)) - l4/((-1 + kappa)*kappa*(1 + kappa)) - (17*kappa*l4)/((-1 + kappa)*(1 + kappa)) + (4*l2*l4)/((-1 + kappa)*kappa*(1 + kappa)) + (4*kappa*l2*l4)/((-1 + kappa)*(1 + kappa)) + (4*l3*l4)/((-1 + kappa)*(1 + kappa)) + (6*l3*l4)/((-1 + kappa)*kappa*(1 + kappa)) + (6*kappa*l3*l4)/((-1 + kappa)*(1 + kappa)) + (2*ln2)/((-1 + kappa)*kappa*(1 + kappa)) + (2*kappa*ln2)/((-1 + kappa)*(1 + kappa)) - (4*l2*ln2)/((-1 + kappa)*(1 + kappa)) - (2*l2*ln2)/((-1 + kappa)*kappa*(1 + kappa)) - (2*kappa*l2*ln2)/((-1 + kappa)*(1 + kappa)) - (4*l3*ln2)/((-1 + kappa)*kappa*(1 + kappa)) - (4*kappa*l3*ln2)/((-1 + kappa)*(1 + kappa)) + (4*l4*ln2)/((-1 + kappa)*(1 + kappa)) + (6*l4*ln2)/((-1 + kappa)*kappa*(1 + kappa)) + (6*kappa*l4*ln2)/((-1 + kappa)*(1 + kappa)) + (2*l2p2)/((-1 + kappa)*(1 + kappa)) - l2p2/((-1 + kappa)*kappa*(1 + kappa)) - (kappa*l2p2)/((-1 + kappa)*(1 + kappa)) - (2*l3p2)/((-1 + kappa)*kappa*(1 + kappa)) - (2*kappa*l3p2)/((-1 + kappa)*(1 + kappa)) - (2*l4p2)/((-1 + kappa)*(1 + kappa)) - (5*l4p2)/((-1 + kappa)*kappa*(1 + kappa)) - (5*kappa*l4p2)/((-1 + kappa)*(1 + kappa)) - (2*p9)/((-1 + kappa)*kappa*(1 + kappa)) - (2*kappa*p9)/((-1 + kappa)*(1 + kappa)) + (4*h*l1)/((-1 + kappa)*p13) - (4*h*kappa*l1)/((-1 + kappa)*p13) + (8*h*l1*p3)/((-1 + kappa)*p13) + (5*h)/(p10*p13) + (4*h)/(kappa*p10*p13) - (2*h*kappa)/(p10*p13) - (24*h*kappa*d1)/(p10*p13) + (h*l2)/(p10*p13) - (4*h*l2)/(kappa*p10*p13) + (h*kappa*l2)/(p10*p13) + (6*h*kappa*l3)/(p10*p13) - (2*h*l2*l3)/(p10*p13) - (6*h*kappa*l2*l3)/(p10*p13) + (3*h*l4)/(p10*p13) + (4*h*l4)/(kappa*p10*p13) - (15*h*kappa*l4)/(p10*p13) + (12*h*kappa*l2*l4)/(p10*p13) + (2*h*l3*l4)/(p10*p13) + (18*h*kappa*l3*l4)/(p10*p13) + (6*h*kappa*ln2)/(p10*p13) - (2*h*l2*ln2)/(p10*p13) - (6*h*kappa*l2*ln2)/(p10*p13) - (12*h*kappa*l3*ln2)/(p10*p13) + (2*h*l4*ln2)/(p10*p13) + (18*h*kappa*l4*ln2)/(p10*p13) - (7*h*p3)/(p10*p13) - (5*h*l2*p3)/(p10*p13) - (6*h*l2*l3*p3)/(p10*p13) + (17*h*l4*p3)/(p10*p13) + (6*h*l3*l4*p3)/(p10*p13) - (6*h*l2*ln2*p3)/(p10*p13) + (6*h*l4*ln2*p3)/(p10*p13) + (13.15947253478581*h*p4)/(p10*p13) - (8*h*d1*p4)/(p10*p13) + (7*h*l2*p4)/(p10*p13) + (2*h*l3*p4)/(p10*p13) - (2*h*l2*l3*p4)/(p10*p13) - (17*h*l4*p4)/(p10*p13) + (4*h*l2*l4*p4)/(p10*p13) + (6*h*l3*l4*p4)/(p10*p13) + (2*h*ln2*p4)/(p10*p13) - (2*h*l2*ln2*p4)/(p10*p13) - (4*h*l3*ln2*p4)/(p10*p13) + (6*h*l4*ln2*p4)/(p10*p13) + (h*l2p2)/(p10*p13) - (3*h*kappa*l2p2)/(p10*p13) + (3*h*p3*l2p2)/(p10*p13) - (h*p4*l2p2)/(p10*p13) - (6*h*kappa*l3p2)/(p10*p13) - (2*h*p4*l3p2)/(p10*p13) - (h*l4p2)/(p10*p13) - (15*h*kappa*l4p2)/(p10*p13) - (3*h*p3*l4p2)/(p10*p13) - (5*h*p4*l4p2)/(p10*p13) - (6*h*kappa*p9)/(p10*p13) - (2*h*p4*p9)/(p10*p13) + (4*h*kappa*Pi2)/(p10*p13) + (2.6666666666666665*l1*p1)/(p10*p14) - (1.3333333333333333*kappa*l1*p1)/(p10*p14) + (14.666666666666666*l1*p1*p3)/(p10*p14) - (8*l1*p1*p4)/(p10*p14) + (8*l1*p1*p5)/(p10*p14) + (7.777777777777778*p1)/(p11*p14) - (3*p1)/(kappa*p11*p14) + (17.826139201452477*kappa*p1)/(p11*p14) - (8*kappa*d1*p1)/(p11*p14) - (2.6666666666666665*l2*p1)/(p11*p14) + (2*l2*p1)/(kappa*p11*p14) - (13*kappa*l2*p1)/(p11*p14) + (2*kappa*l3*p1)/(p11*p14) - (2*kappa*l2*l3*p1)/(p11*p14) + (5.333333333333333*l4*p1)/(p11*p14) - (2*l4*p1)/(kappa*p11*p14) + (7*kappa*l4*p1)/(p11*p14) + (4*kappa*l2*l4*p1)/(p11*p14) + (6*kappa*l3*l4*p1)/(p11*p14) + (2*kappa*ln2*p1)/(p11*p14) - (2*kappa*l2*ln2*p1)/(p11*p14) - (4*kappa*l3*ln2*p1)/(p11*p14) + (6*kappa*l4*ln2*p1)/(p11*p14) + (3.3333333333333335*p1*p3)/(p11*p14) + (4*l2*p1*p3)/(p11*p14) - (8*l2*l3*p1*p3)/(p11*p14) + (12*l4*p1*p3)/(p11*p14) + (8*l3*l4*p1*p3)/(p11*p14) - (8*l2*ln2*p1*p3)/(p11*p14) + (8*l4*ln2*p1*p3)/(p11*p14) + (7.222222222222222*p1*p4)/(p11*p14) - (48*d1*p1*p4)/(p11*p14) + (6.666666666666667*l2*p1*p4)/(p11*p14) + (12*l3*p1*p4)/(p11*p14) - (12*l2*l3*p1*p4)/(p11*p14) - (41.333333333333336*l4*p1*p4)/(p11*p14) + (24*l2*l4*p1*p4)/(p11*p14) + (36*l3*l4*p1*p4)/(p11*p14) + (12*ln2*p1*p4)/(p11*p14) - (12*l2*ln2*p1*p4)/(p11*p14) - (24*l3*ln2*p1*p4)/(p11*p14) + (36*l4*ln2*p1*p4)/(p11*p14) - (24*p1*p5)/(p11*p14) - (4*l2*p1*p5)/(p11*p14) - (8*l2*l3*p1*p5)/(p11*p14) + (20*l4*p1*p5)/(p11*p14) + (8*l3*l4*p1*p5)/(p11*p14) - (8*l2*ln2*p1*p5)/(p11*p14) + (8*l4*ln2*p1*p5)/(p11*p14) + (17.15947253478581*p1*p6)/(p11*p14) - (8*d1*p1*p6)/(p11*p14) + (7*l2*p1*p6)/(p11*p14) + (2*l3*p1*p6)/(p11*p14) - (2*l2*l3*p1*p6)/(p11*p14) - (17*l4*p1*p6)/(p11*p14) + (4*l2*l4*p1*p6)/(p11*p14) + (6*l3*l4*p1*p6)/(p11*p14) + (2*ln2*p1*p6)/(p11*p14) - (2*l2*ln2*p1*p6)/(p11*p14) - (4*l3*ln2*p1*p6)/(p11*p14) + (6*l4*ln2*p1*p6)/(p11*p14) - (kappa*p1*l2p2)/(p11*p14) + (4*p1*p3*l2p2)/(p11*p14) - (6*p1*p4*l2p2)/(p11*p14) + (4*p1*p5*l2p2)/(p11*p14) - (p1*p6*l2p2)/(p11*p14) - (2*kappa*p1*l3p2)/(p11*p14) - (12*p1*p4*l3p2)/(p11*p14) - (2*p1*p6*l3p2)/(p11*p14) - (5*kappa*p1*l4p2)/(p11*p14) - (4*p1*p3*l4p2)/(p11*p14) - (30*p1*p4*l4p2)/(p11*p14) - (4*p1*p5*l4p2)/(p11*p14) - (5*p1*p6*l4p2)/(p11*p14) - (2*kappa*p1*p9)/(p11*p14) - (12*p1*p4*p9)/(p11*p14) - (2*p1*p6*p9)/(p11*p14) + (8*p1*p4*Pi2)/(p11*p14) - (1.3333333333333333*l1*p2)/(p11*p15) - (1.3333333333333333*kappa*l1*p2)/(p11*p15) + (14.666666666666666*l1*p2*p3)/(p11*p15) - (8*l1*p2*p4)/(p11*p15) + (32*l1*p2*p5)/(p11*p15) - (12*l1*p2*p6)/(p11*p15) + (8*l1*p2*p7)/(p11*p15) - (3.7222222222222223*p2)/(p12*p15) + (2.3333333333333335*p2)/(kappa*p12*p15) - (7*kappa*p2)/(p12*p15) + (1.3333333333333333*l2*p2)/(p12*p15) - (1.3333333333333333*l2*p2)/(kappa*p12*p15) + (4.666666666666667*kappa*l2*p2)/(p12*p15) - (2.6666666666666665*l4*p2)/(p12*p15) + (1.3333333333333333*l4*p2)/(kappa*p12*p15) - (4.666666666666667*kappa*l4*p2)/(p12*p15) + (32.666666666666664*p2*p3)/(p12*p15) - (9.666666666666666*l2*p2*p3)/(p12*p15) - (2*l2*l3*p2*p3)/(p12*p15) + (25.666666666666668*l4*p2*p3)/(p12*p15) + (2*l3*l4*p2*p3)/(p12*p15) - (2*l2*ln2*p2*p3)/(p12*p15) + (2*l4*ln2*p2*p3)/(p12*p15) + (69.68625156281794*p2*p4)/(p12*p15) - (40*d1*p2*p4)/(p12*p15) - (26.333333333333332*l2*p2*p4)/(p12*p15) + (10*l3*p2*p4)/(p12*p15) - (10*l2*l3*p2*p4)/(p12*p15) - (6.333333333333333*l4*p2*p4)/(p12*p15) + (20*l2*l4*p2*p4)/(p12*p15) + (30*l3*l4*p2*p4)/(p12*p15) + (10*ln2*p2*p4)/(p12*p15) - (10*l2*ln2*p2*p4)/(p12*p15) - (20*l3*ln2*p2*p4)/(p12*p15) + (30*l4*ln2*p2*p4)/(p12*p15) - (21.5*p2*p5)/(p12*p15) + (11.333333333333334*l2*p2*p5)/(p12*p15) - (20*l2*l3*p2*p5)/(p12*p15) + (28.666666666666668*l4*p2*p5)/(p12*p15) + (20*l3*l4*p2*p5)/(p12*p15) - (20*l2*ln2*p2*p5)/(p12*p15) + (20*l4*ln2*p2*p5)/(p12*p15) + (159.92805868119146*p2*p6)/(p12*p15) - (80*d1*p2*p6)/(p12*p15) + (16*l2*p2*p6)/(p12*p15) + (20*l3*p2*p6)/(p12*p15) - (20*l2*l3*p2*p6)/(p12*p15) - (80*l4*p2*p6)/(p12*p15) + (40*l2*l4*p2*p6)/(p12*p15) + (60*l3*l4*p2*p6)/(p12*p15) + (20*ln2*p2*p6)/(p12*p15) - (20*l2*ln2*p2*p6)/(p12*p15) - (40*l3*ln2*p2*p6)/(p12*p15) + (60*l4*ln2*p2*p6)/(p12*p15) - (41.666666666666664*p2*p7)/(p12*p15) - (3*l2*p2*p7)/(p12*p15) - (10*l2*l3*p2*p7)/(p12*p15) + (23*l4*p2*p7)/(p12*p15) + (10*l3*l4*p2*p7)/(p12*p15) - (10*l2*ln2*p2*p7)/(p12*p15) + (10*l4*ln2*p2*p7)/(p12*p15) + (19.826139201452477*p2*p8)/(p12*p15) - (8*d1*p2*p8)/(p12*p15) + (7*l2*p2*p8)/(p12*p15) + (2*l3*p2*p8)/(p12*p15) - (2*l2*l3*p2*p8)/(p12*p15) - (17*l4*p2*p8)/(p12*p15) + (4*l2*l4*p2*p8)/(p12*p15) + (6*l3*l4*p2*p8)/(p12*p15) + (2*ln2*p2*p8)/(p12*p15) - (2*l2*ln2*p2*p8)/(p12*p15) - (4*l3*ln2*p2*p8)/(p12*p15) + (6*l4*ln2*p2*p8)/(p12*p15) + (p2*p3*l2p2)/(p12*p15) - (5*p2*p4*l2p2)/(p12*p15) + (10*p2*p5*l2p2)/(p12*p15) - (10*p2*p6*l2p2)/(p12*p15) + (5*p2*p7*l2p2)/(p12*p15) - (p2*p8*l2p2)/(p12*p15) - (10*p2*p4*l3p2)/(p12*p15) - (20*p2*p6*l3p2)/(p12*p15) - (2*p2*p8*l3p2)/(p12*p15) - (p2*p3*l4p2)/(p12*p15) - (25*p2*p4*l4p2)/(p12*p15) - (10*p2*p5*l4p2)/(p12*p15) - (50*p2*p6*l4p2)/(p12*p15) - (5*p2*p7*l4p2)/(p12*p15) - (5*p2*p8*l4p2)/(p12*p15) - (10*p2*p4*p9)/(p12*p15) - (20*p2*p6*p9)/(p12*p15) - (2*p2*p8*p9)/(p12*p15);
        }
    }

    double Pgpd1ns_CFCA_near1(double const& y, double const& kappa)
    {
      if (y > 1)
        {
          // X2
          const double ln2 = log(2.);
          const double h = y - 1;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa;
          const double p5 = kappa * kappa * kappa * kappa;
          const double p6 = pow(kappa, 5);
          const double p7 = pow(kappa, 6);
          const double p8 = pow(kappa, 7);
          const double p9 = ln2 * ln2;
          const double p10 = pow(-1 + kappa, 2);
          const double p11 = pow(-1 + kappa, 3);
          const double p12 = pow(-1 + kappa, 4);
          const double p13 = pow(1 + kappa, 2);
          const double p14 = pow(1 + kappa, 3);
          const double p15 = pow(1 + kappa, 4);
          const double l1 = log(1 - (0.5*(-1 + kappa))/kappa);
          const double l2 = log(-1 + kappa);
          const double l3 = log(kappa);
          const double l4 = log(1 + kappa);
          const double d1 = dilog((0.5*(-1 + kappa))/kappa);
          const double l3p2 = l3 * l3;
          const double l4p2 = l4 * l4;
          return -23.64248595482932/((-1 + kappa)*(1 + kappa)) - 9.82124297741466/((-1 + kappa)*kappa*(1 + kappa)) + (2.178757022585341*kappa)/((-1 + kappa)*(1 + kappa)) - (4*d1)/((-1 + kappa)*kappa*(1 + kappa)) - (4*kappa*d1)/((-1 + kappa)*(1 + kappa)) + (4*l2)/((-1 + kappa)*(1 + kappa)) - (4*kappa*l2)/((-1 + kappa)*(1 + kappa)) + (4*l2*l3)/((-1 + kappa)*kappa*(1 + kappa)) + (4*kappa*l2*l3)/((-1 + kappa)*(1 + kappa)) - (4*l4)/((-1 + kappa)*(1 + kappa)) + (4*kappa*l4)/((-1 + kappa)*(1 + kappa)) - (4*l2*l4)/((-1 + kappa)*kappa*(1 + kappa)) - (4*kappa*l2*l4)/((-1 + kappa)*(1 + kappa)) + (4*l2*ln2)/((-1 + kappa)*kappa*(1 + kappa)) + (4*kappa*l2*ln2)/((-1 + kappa)*(1 + kappa)) - (4*l3*ln2)/((-1 + kappa)*kappa*(1 + kappa)) - (4*kappa*l3*ln2)/((-1 + kappa)*(1 + kappa)) - (2*l3p2)/((-1 + kappa)*kappa*(1 + kappa)) - (2*kappa*l3p2)/((-1 + kappa)*(1 + kappa)) + (2*l4p2)/((-1 + kappa)*kappa*(1 + kappa)) + (2*kappa*l4p2)/((-1 + kappa)*(1 + kappa)) - (2*p9)/((-1 + kappa)*kappa*(1 + kappa)) - (2*kappa*p9)/((-1 + kappa)*(1 + kappa)) + (23.15457631074799*h)/(p10*p13) + (3.6666666666666665*h)/(kappa*p10*p13) + (35*h*kappa)/(p10*p13) + (12*h*kappa*d1)/(p10*p13) + (4*h*l1)/(p10*p13) + (4*h*l1)/(kappa*p10*p13) + (4*h*kappa*l1)/(p10*p13) - (2*h*l2)/(kappa*p10*p13) + (2*h*kappa*l2)/(p10*p13) + (4*h*l3)/(p10*p13) + (4*h*l3)/(kappa*p10*p13) + (4*h*kappa*l3)/(p10*p13) - (12*h*kappa*l2*l3)/(p10*p13) - (4*h*l4)/(p10*p13) - (2*h*l4)/(kappa*p10*p13) - (6*h*kappa*l4)/(p10*p13) + (12*h*kappa*l2*l4)/(p10*p13) + (4*h*ln2)/(p10*p13) + (4*h*ln2)/(kappa*p10*p13) + (4*h*kappa*ln2)/(p10*p13) - (12*h*kappa*l2*ln2)/(p10*p13) + (12*h*kappa*l3*ln2)/(p10*p13) + (37.333333333333336*h*p3)/(p10*p13) + (4*h*l1*p3)/(p10*p13) - (4*h*l2*p3)/(p10*p13) + (4*h*l3*p3)/(p10*p13) + (4*h*ln2*p3)/(p10*p13) - (2.178757022585341*h*p4)/(p10*p13) + (4*h*d1*p4)/(p10*p13) + (4*h*l2*p4)/(p10*p13) - (4*h*l2*l3*p4)/(p10*p13) - (4*h*l4*p4)/(p10*p13) + (4*h*l2*l4*p4)/(p10*p13) - (4*h*l2*ln2*p4)/(p10*p13) + (4*h*l3*ln2*p4)/(p10*p13) + (6*h*kappa*l3p2)/(p10*p13) + (2*h*p4*l3p2)/(p10*p13) - (6*h*kappa*l4p2)/(p10*p13) - (2*h*p4*l4p2)/(p10*p13) + (6*h*kappa*p9)/(p10*p13) + (2*h*p4*p9)/(p10*p13) - (h*kappa*Pi2)/(p10*p13) - (h*p3*Pi2)/(p10*p13) - (5.333333333333333*p1)/(p11*p14) + (1.8333333333333333*p1)/(kappa*p11*p14) - (25.487909644081327*kappa*p1)/(p11*p14) - (4*kappa*d1*p1)/(p11*p14) + (2*l1*p1)/(kappa*p11*p14) - (16*kappa*l1*p1)/(p11*p14) + (1.3333333333333333*l2*p1)/(p11*p14) - (l2*p1)/(kappa*p11*p14) + (6*kappa*l2*p1)/(p11*p14) + (2*l3*p1)/(kappa*p11*p14) - (16*kappa*l3*p1)/(p11*p14) + (4*kappa*l2*l3*p1)/(p11*p14) - (1.3333333333333333*l4*p1)/(p11*p14) - (l4*p1)/(kappa*p11*p14) + (10*kappa*l4*p1)/(p11*p14) - (4*kappa*l2*l4*p1)/(p11*p14) + (2*ln2*p1)/(kappa*p11*p14) - (16*kappa*ln2*p1)/(p11*p14) + (4*kappa*l2*ln2*p1)/(p11*p14) - (4*kappa*l3*ln2*p1)/(p11*p14) - (73.95163857632531*p1*p3)/(p11*p14) - (16*l1*p1*p3)/(p11*p14) - (16*l3*p1*p3)/(p11*p14) + (16*l4*p1*p3)/(p11*p14) - (16*ln2*p1*p3)/(p11*p14) - (61.72222222222222*p1*p4)/(p11*p14) - (24*d1*p1*p4)/(p11*p14) - (10*l1*p1*p4)/(p11*p14) - (6.333333333333333*l2*p1*p4)/(p11*p14) - (10*l3*p1*p4)/(p11*p14) + (24*l2*l3*p1*p4)/(p11*p14) + (16.333333333333332*l4*p1*p4)/(p11*p14) - (24*l2*l4*p1*p4)/(p11*p14) - (10*ln2*p1*p4)/(p11*p14) + (24*l2*ln2*p1*p4)/(p11*p14) - (24*l3*ln2*p1*p4)/(p11*p14) - (31.284971909658633*p1*p5)/(p11*p14) - (8*l1*p1*p5)/(p11*p14) + (4*l2*p1*p5)/(p11*p14) - (8*l3*p1*p5)/(p11*p14) + (4*l4*p1*p5)/(p11*p14) - (8*ln2*p1*p5)/(p11*p14) + (2.178757022585341*p1*p6)/(p11*p14) - (4*d1*p1*p6)/(p11*p14) - (4*l2*p1*p6)/(p11*p14) + (4*l2*l3*p1*p6)/(p11*p14) + (4*l4*p1*p6)/(p11*p14) - (4*l2*l4*p1*p6)/(p11*p14) + (4*l2*ln2*p1*p6)/(p11*p14) - (4*l3*ln2*p1*p6)/(p11*p14) - (2*kappa*p1*l3p2)/(p11*p14) - (12*p1*p4*l3p2)/(p11*p14) - (2*p1*p6*l3p2)/(p11*p14) + (2*kappa*p1*l4p2)/(p11*p14) + (12*p1*p4*l4p2)/(p11*p14) + (2*p1*p6*l4p2)/(p11*p14) - (2*kappa*p1*p9)/(p11*p14) - (12*p1*p4*p9)/(p11*p14) - (2*p1*p6*p9)/(p11*p14) + (2*p1*p4*Pi2)/(p11*p14) - (2.5*p2)/(p12*p15) + (1.2222222222222223*p2)/(kappa*p12*p15) - (2.9444444444444446*kappa*p2)/(p12*p15) + (1.3333333333333333*l1*p2)/(kappa*p12*p15) - (4.666666666666667*kappa*l1*p2)/(p12*p15) + (0.6666666666666666*l2*p2)/(p12*p15) - (0.6666666666666666*l2*p2)/(kappa*p12*p15) + (2.3333333333333335*kappa*l2*p2)/(p12*p15) + (1.3333333333333333*l3*p2)/(kappa*p12*p15) - (4.666666666666667*kappa*l3*p2)/(p12*p15) - (0.6666666666666666*l4*p2)/(p12*p15) - (0.6666666666666666*l4*p2)/(kappa*p12*p15) + (2.3333333333333335*kappa*l4*p2)/(p12*p15) + (1.3333333333333333*ln2*p2)/(kappa*p12*p15) - (4.666666666666667*kappa*ln2*p2)/(p12*p15) + (45.71013186630355*p2*p3)/(p12*p15) + (5.333333333333333*l1*p2*p3)/(p12*p15) - (5.333333333333333*l2*p2*p3)/(p12*p15) + (5.333333333333333*l3*p2*p3)/(p12*p15) + (5.333333333333333*ln2*p2*p3)/(p12*p15) + (84.66177044262885*p2*p4)/(p12*p15) + (20*d1*p2*p4)/(p12*p15) + (44*l1*p2*p4)/(p12*p15) - (10.666666666666666*l2*p2*p4)/(p12*p15) + (44*l3*p2*p4)/(p12*p15) - (20*l2*l3*p2*p4)/(p12*p15) - (33.333333333333336*l4*p2*p4)/(p12*p15) + (20*l2*l4*p2*p4)/(p12*p15) + (44*ln2*p2*p4)/(p12*p15) - (20*l2*ln2*p2*p4)/(p12*p15) + (20*l3*ln2*p2*p4)/(p12*p15) + (157.9346519963688*p2*p5)/(p12*p15) + (41.333333333333336*l1*p2*p5)/(p12*p15) + (0.6666666666666666*l2*p2*p5)/(p12*p15) + (41.333333333333336*l3*p2*p5)/(p12*p15) - (42*l4*p2*p5)/(p12*p15) + (41.333333333333336*ln2*p2*p5)/(p12*p15) + (60.37909644081324*p2*p6)/(p12*p15) + (40*d1*p2*p6)/(p12*p15) + (18*l1*p2*p6)/(p12*p15) + (13*l2*p2*p6)/(p12*p15) + (18*l3*p2*p6)/(p12*p15) - (40*l2*l3*p2*p6)/(p12*p15) - (31*l4*p2*p6)/(p12*p15) + (40*l2*l4*p2*p6)/(p12*p15) + (18*ln2*p2*p6)/(p12*p15) - (40*l2*ln2*p2*p6)/(p12*p15) + (40*l3*ln2*p2*p6)/(p12*p15) + (35.10621488707329*p2*p7)/(p12*p15) + (12*l1*p2*p7)/(p12*p15) - (4*l2*p2*p7)/(p12*p15) + (12*l3*p2*p7)/(p12*p15) - (8*l4*p2*p7)/(p12*p15) + (12*ln2*p2*p7)/(p12*p15) - (2.178757022585341*p2*p8)/(p12*p15) + (4*d1*p2*p8)/(p12*p15) + (4*l2*p2*p8)/(p12*p15) - (4*l2*l3*p2*p8)/(p12*p15) - (4*l4*p2*p8)/(p12*p15) + (4*l2*l4*p2*p8)/(p12*p15) - (4*l2*ln2*p2*p8)/(p12*p15) + (4*l3*ln2*p2*p8)/(p12*p15) + (10*p2*p4*l3p2)/(p12*p15) + (20*p2*p6*l3p2)/(p12*p15) + (2*p2*p8*l3p2)/(p12*p15) - (10*p2*p4*l4p2)/(p12*p15) - (20*p2*p6*l4p2)/(p12*p15) - (2*p2*p8*l4p2)/(p12*p15) + (10*p2*p4*p9)/(p12*p15) + (20*p2*p6*p9)/(p12*p15) + (2*p2*p8*p9)/(p12*p15);
        }
      else if (kappa < 1)
        {
          // DGLAP
          const double h = 1 - y;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa;
          const double p5 = kappa * kappa * kappa * kappa;
          const double p6 = pow(kappa, 5);
          const double p7 = pow(kappa, 6);
          const double p8 = pow(kappa, 7);
          const double p9 = pow(-1 + kappa, 2);
          const double p10 = pow(-1 + kappa, 3);
          const double p11 = pow(-1 + kappa, 4);
          const double p12 = pow(1 + kappa, 2);
          const double p13 = pow(1 + kappa, 3);
          const double p14 = pow(1 + kappa, 4);
          const double l1 = log(1 - kappa);
          const double l2 = log(1 + kappa);
          const double l3 = log(1 + (2*kappa)/(-1 - kappa));
          const double d1 = dilog((-2*kappa)/(-1 - kappa));
          const double d2 = dilog((2*kappa)/(1 + kappa));
          return 31.284971909658633/((-1 + kappa)*(1 + kappa)) + (4*d1)/((-1 + kappa)*kappa*(1 + kappa)) + (4*kappa*d1)/((-1 + kappa)*(1 + kappa)) - (4*d2)/((-1 + kappa)*kappa*(1 + kappa)) - (4*kappa*d2)/((-1 + kappa)*(1 + kappa)) + (38.30915262149598*h)/(p9*p12) + (12*h*kappa*d1)/(p9*p12) - (12*h*kappa*d2)/(p9*p12) - (4*h*l1)/(p9*p12) + (4*h*l1)/(kappa*p9*p12) + (4*h*kappa*l1)/(p9*p12) + (4*h*l2)/(p9*p12) - (4*h*l2)/(kappa*p9*p12) - (4*h*kappa*l2)/(p9*p12) + (4*h*l3)/(p9*p12) - (4*h*l3)/(kappa*p9*p12) - (4*h*kappa*l3)/(p9*p12) + (58.666666666666664*h*p3)/(p9*p12) - (4*h*l1*p3)/(p9*p12) + (4*h*l2*p3)/(p9*p12) + (4*h*l3*p3)/(p9*p12) + (4*h*d1*p4)/(p9*p12) - (4*h*d2*p4)/(p9*p12) - (2*h*p3*Pi2)/(p9*p12) + (4.888888888888889*p1)/(p10*p13) + (4*kappa*d1*p1)/(p10*p13) - (4*kappa*d2*p1)/(p10*p13) - (2*l1*p1)/(kappa*p10*p13) + (16*kappa*l1*p1)/(p10*p13) + (2*l2*p1)/(kappa*p10*p13) - (16*kappa*l2*p1)/(p10*p13) + (2*l3*p1)/(kappa*p10*p13) - (16*kappa*l3*p1)/(p10*p13) + (122.56994381931727*p1*p3)/(p10*p13) - (16*l1*p1*p3)/(p10*p13) + (16*l2*p1*p3)/(p10*p13) + (16*l3*p1*p3)/(p10*p13) + (24*d1*p1*p4)/(p10*p13) - (24*d2*p1*p4)/(p10*p13) + (10*l1*p1*p4)/(p10*p13) - (10*l2*p1*p4)/(p10*p13) - (10*l3*p1*p4)/(p10*p13) + (46.56994381931727*p1*p5)/(p10*p13) - (8*l1*p1*p5)/(p10*p13) + (8*l2*p1*p5)/(p10*p13) + (8*l3*p1*p5)/(p10*p13) + (4*d1*p1*p6)/(p10*p13) - (4*d2*p1*p6)/(p10*p13) - (1.4444444444444444*p2)/(p11*p14) + (1.3333333333333333*l1*p2)/(kappa*p11*p14) - (4.666666666666667*kappa*l1*p2)/(p11*p14) - (1.3333333333333333*l2*p2)/(kappa*p11*p14) + (4.666666666666667*kappa*l2*p2)/(p11*p14) - (1.3333333333333333*l3*p2)/(kappa*p11*p14) + (4.666666666666667*kappa*l3*p2)/(p11*p14) + (60.753597065940426*p2*p3)/(p11*p14) - (5.333333333333333*l1*p2*p3)/(p11*p14) + (5.333333333333333*l2*p2*p3)/(p11*p14) + (5.333333333333333*l3*p2*p3)/(p11*p14) + (20*d1*p2*p4)/(p11*p14) - (20*d2*p2*p4)/(p11*p14) + (44*l1*p2*p4)/(p11*p14) - (44*l2*p2*p4)/(p11*p14) - (44*l3*p2*p4)/(p11*p14) + (263.8693039927376*p2*p5)/(p11*p14) - (41.333333333333336*l1*p2*p5)/(p11*p14) + (41.333333333333336*l2*p2*p5)/(p11*p14) + (41.333333333333336*l3*p2*p5)/(p11*p14) + (40*d1*p2*p6)/(p11*p14) - (40*d2*p2*p6)/(p11*p14) + (18*l1*p2*p6)/(p11*p14) - (18*l2*p2*p6)/(p11*p14) - (18*l3*p2*p6)/(p11*p14) + (54.212429774146585*p2*p7)/(p11*p14) - (12*l1*p2*p7)/(p11*p14) + (12*l2*p2*p7)/(p11*p14) + (12*l3*p2*p7)/(p11*p14) + (4*d1*p2*p8)/(p11*p14) - (4*d2*p2*p8)/(p11*p14);
        }
      else
        {
          // X1
          const double ln2 = log(2.);
          const double h = 1 - y;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa;
          const double p5 = kappa * kappa * kappa * kappa;
          const double p6 = pow(kappa, 5);
          const double p7 = pow(kappa, 6);
          const double p8 = pow(kappa, 7);
          const double p9 = ln2 * ln2;
          const double p10 = pow(-1 + kappa, 2);
          const double p11 = pow(-1 + kappa, 3);
          const double p12 = pow(-1 + kappa, 4);
          const double p13 = pow(1 + kappa, 2);
          const double p14 = pow(1 + kappa, 3);
          const double p15 = pow(1 + kappa, 4);
          const double l1 = log(-1 + kappa);
          const double l2 = log(kappa);
          const double l3 = log(1 + kappa);
          const double d1 = dilog((0.5*(1 + kappa))/kappa);
          const double l2p2 = l2 * l2;
          const double l3p2 = l3 * l3;
          return 7.642485954829317/((-1 + kappa)*(1 + kappa)) - 16.400979244807562/((-1 + kappa)*kappa*(1 + kappa)) - (4.400979244807564*kappa)/((-1 + kappa)*(1 + kappa)) + (4*d1)/((-1 + kappa)*kappa*(1 + kappa)) + (4*kappa*d1)/((-1 + kappa)*(1 + kappa)) + (4*l1)/((-1 + kappa)*(1 + kappa)) - (4*kappa*l1)/((-1 + kappa)*(1 + kappa)) - (4*l3)/((-1 + kappa)*(1 + kappa)) + (4*kappa*l3)/((-1 + kappa)*(1 + kappa)) - (4*l2*l3)/((-1 + kappa)*kappa*(1 + kappa)) - (4*kappa*l2*l3)/((-1 + kappa)*(1 + kappa)) + (4*l2*ln2)/((-1 + kappa)*kappa*(1 + kappa)) + (4*kappa*l2*ln2)/((-1 + kappa)*(1 + kappa)) - (4*l3*ln2)/((-1 + kappa)*kappa*(1 + kappa)) - (4*kappa*l3*ln2)/((-1 + kappa)*(1 + kappa)) + (2*l2p2)/((-1 + kappa)*kappa*(1 + kappa)) + (2*kappa*l2p2)/((-1 + kappa)*(1 + kappa)) + (2*l3p2)/((-1 + kappa)*kappa*(1 + kappa)) + (2*kappa*l3p2)/((-1 + kappa)*(1 + kappa)) + (2*p9)/((-1 + kappa)*kappa*(1 + kappa)) + (2*kappa*p9)/((-1 + kappa)*(1 + kappa)) + (15.154576310747991*h)/(p10*p13) - (3.6666666666666665*h)/(kappa*p10*p13) - (35*h*kappa)/(p10*p13) + (12*h*kappa*d1)/(p10*p13) + (2*h*l1)/(kappa*p10*p13) - (2*h*kappa*l1)/(p10*p13) - (2*h*l3)/(kappa*p10*p13) + (2*h*kappa*l3)/(p10*p13) - (12*h*kappa*l2*l3)/(p10*p13) + (12*h*kappa*l2*ln2)/(p10*p13) - (12*h*kappa*l3*ln2)/(p10*p13) + (21.333333333333332*h*p3)/(p10*p13) + (4*h*l1*p3)/(p10*p13) - (4*h*l3*p3)/(p10*p13) - (4.400979244807564*h*p4)/(p10*p13) + (4*h*d1*p4)/(p10*p13) - (4*h*l1*p4)/(p10*p13) + (4*h*l3*p4)/(p10*p13) - (4*h*l2*l3*p4)/(p10*p13) + (4*h*l2*ln2*p4)/(p10*p13) - (4*h*l3*ln2*p4)/(p10*p13) + (6*h*kappa*l2p2)/(p10*p13) + (2*h*p4*l2p2)/(p10*p13) + (6*h*kappa*l3p2)/(p10*p13) + (2*h*p4*l3p2)/(p10*p13) + (6*h*kappa*p9)/(p10*p13) + (2*h*p4*p9)/(p10*p13) - (h*kappa*Pi2)/(p10*p13) - (h*p3*Pi2)/(p10*p13) - (0.4444444444444444*p1)/(p11*p14) + (1.8333333333333333*p1)/(kappa*p11*p14) - (32.06764591147423*kappa*p1)/(p11*p14) + (4*kappa*d1*p1)/(p11*p14) + (1.3333333333333333*l1*p1)/(p11*p14) - (l1*p1)/(kappa*p11*p14) + (6*kappa*l1*p1)/(p11*p14) - (1.3333333333333333*l3*p1)/(p11*p14) + (l3*p1)/(kappa*p11*p14) - (6*kappa*l3*p1)/(p11*p14) - (4*kappa*l2*l3*p1)/(p11*p14) + (4*kappa*l2*ln2*p1)/(p11*p14) - (4*kappa*l3*ln2*p1)/(p11*p14) + (48.618305242991966*p1*p3)/(p11*p14) - (61.72222222222222*p1*p4)/(p11*p14) + (24*d1*p1*p4)/(p11*p14) - (6.333333333333333*l1*p1*p4)/(p11*p14) + (6.333333333333333*l3*p1*p4)/(p11*p14) - (24*l2*l3*p1*p4)/(p11*p14) + (24*l2*ln2*p1*p4)/(p11*p14) - (24*l3*ln2*p1*p4)/(p11*p14) + (15.284971909658633*p1*p5)/(p11*p14) + (4*l1*p1*p5)/(p11*p14) - (4*l3*p1*p5)/(p11*p14) - (4.400979244807564*p1*p6)/(p11*p14) + (4*d1*p1*p6)/(p11*p14) - (4*l1*p1*p6)/(p11*p14) + (4*l3*p1*p6)/(p11*p14) - (4*l2*l3*p1*p6)/(p11*p14) + (4*l2*ln2*p1*p6)/(p11*p14) - (4*l3*ln2*p1*p6)/(p11*p14) + (2*kappa*p1*l2p2)/(p11*p14) + (12*p1*p4*l2p2)/(p11*p14) + (2*p1*p6*l2p2)/(p11*p14) + (2*kappa*p1*l3p2)/(p11*p14) + (12*p1*p4*l3p2)/(p11*p14) + (2*p1*p6*l3p2)/(p11*p14) + (2*kappa*p1*p9)/(p11*p14) + (12*p1*p4*p9)/(p11*p14) + (2*p1*p6*p9)/(p11*p14) - (2*p1*p4*Pi2)/(p11*p14) + (1.0555555555555556*p2)/(p12*p15) - (1.2222222222222223*p2)/(kappa*p12*p15) + (2.9444444444444446*kappa*p2)/(p12*p15) - (0.6666666666666666*l1*p2)/(p12*p15) + (0.6666666666666666*l1*p2)/(kappa*p12*p15) - (2.3333333333333335*kappa*l1*p2)/(p12*p15) + (0.6666666666666666*l3*p2)/(p12*p15) - (0.6666666666666666*l3*p2)/(kappa*p12*p15) + (2.3333333333333335*kappa*l3*p2)/(p12*p15) + (15.04346519963688*p2*p3)/(p12*p15) + (5.333333333333333*l1*p2*p3)/(p12*p15) - (5.333333333333333*l3*p2*p3)/(p12*p15) - (117.56045177959338*p2*p4)/(p12*p15) + (20*d1*p2*p4)/(p12*p15) + (10.666666666666666*l1*p2*p4)/(p12*p15) - (10.666666666666666*l3*p2*p4)/(p12*p15) - (20*l2*l3*p2*p4)/(p12*p15) + (20*l2*ln2*p2*p4)/(p12*p15) - (20*l3*ln2*p2*p4)/(p12*p15) + (105.93465199636881*p2*p5)/(p12*p15) - (0.6666666666666666*l1*p2*p5)/(p12*p15) + (0.6666666666666666*l3*p2*p5)/(p12*p15) - (126.1764591147423*p2*p6)/(p12*p15) + (40*d1*p2*p6)/(p12*p15) - (13*l1*p2*p6)/(p12*p15) + (13*l3*p2*p6)/(p12*p15) - (40*l2*l3*p2*p6)/(p12*p15) + (40*l2*ln2*p2*p6)/(p12*p15) - (40*l3*ln2*p2*p6)/(p12*p15) + (19.106214887073293*p2*p7)/(p12*p15) + (4*l1*p2*p7)/(p12*p15) - (4*l3*p2*p7)/(p12*p15) - (4.400979244807564*p2*p8)/(p12*p15) + (4*d1*p2*p8)/(p12*p15) - (4*l1*p2*p8)/(p12*p15) + (4*l3*p2*p8)/(p12*p15) - (4*l2*l3*p2*p8)/(p12*p15) + (4*l2*ln2*p2*p8)/(p12*p15) - (4*l3*ln2*p2*p8)/(p12*p15) + (10*p2*p4*l2p2)/(p12*p15) + (20*p2*p6*l2p2)/(p12*p15) + (2*p2*p8*l2p2)/(p12*p15) + (10*p2*p4*l3p2)/(p12*p15) + (20*p2*p6*l3p2)/(p12*p15) + (2*p2*p8*l3p2)/(p12*p15) + (10*p2*p4*p9)/(p12*p15) + (20*p2*p6*p9)/(p12*p15) + (2*p2*p8*p9)/(p12*p15);
        }
    }

    double Pgpd1ns_CFTFnf_near1(double const& y, double const& kappa)
    {
      if (y > 1)
        {
          // X2
          const double h = y - 1;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa;
          const double p5 = pow(-1 + kappa, 2);
          const double p6 = pow(-1 + kappa, 3);
          const double p7 = pow(-1 + kappa, 4);
          return 3.5555555555555554/(-1 + kappa) + 3.5555555555555554/((-1 + kappa)*kappa) - (3.5555555555555554*h)/p5 - (1.3333333333333333*h)/(kappa*p5) - (3.5555555555555554*h*kappa)/p5 + (2.888888888888889*p1)/p6 - (0.6666666666666666*p1)/(kappa*p6) + (3.5555555555555554*kappa*p1)/p6 + (3.5555555555555554*p1*p3)/p6 + (2.2222222222222223*p2)/p7 - (0.4444444444444444*p2)/(kappa*p7) - (4.666666666666667*kappa*p2)/p7 - (3.5555555555555554*p2*p3)/p7 - (3.5555555555555554*p2*p4)/p7;
        }
      else if (kappa < 1)
        {
          // DGLAP
          const double h = 1 - y;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa * kappa;
          const double p5 = pow(kappa, 6);
          const double p6 = pow(-1 + kappa, 2);
          const double p7 = pow(-1 + kappa, 3);
          const double p8 = pow(-1 + kappa, 4);
          const double p9 = pow(1 + kappa, 2);
          const double p10 = pow(1 + kappa, 3);
          const double p11 = pow(1 + kappa, 4);
          return -14.222222222222221/((-1 + kappa)*(1 + kappa)) - (12.444444444444445*h)/(p6*p9) - (21.333333333333332*h*p3)/(p6*p9) - (1.7777777777777777*p1)/(p7*p10) - (44.44444444444444*p1*p3)/(p7*p10) - (28.444444444444443*p1*p4)/(p7*p10) + (0.8888888888888888*p2)/(p8*p11) - (21.333333333333332*p2*p3)/(p8*p11) - (104*p2*p4)/(p8*p11) - (35.55555555555556*p2*p5)/(p8*p11);
        }
      else
        {
          // X1
          const double h = 1 - y;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa;
          const double p5 = pow(1 + kappa, 2);
          const double p6 = pow(1 + kappa, 3);
          const double p7 = pow(1 + kappa, 4);
          return 3.5555555555555554/(1 + kappa) - 3.5555555555555554/(kappa*(1 + kappa)) - (3.5555555555555554*h)/p5 + (1.3333333333333333*h)/(kappa*p5) + (3.5555555555555554*h*kappa)/p5 + (2.888888888888889*p1)/p6 + (0.6666666666666666*p1)/(kappa*p6) - (3.5555555555555554*kappa*p1)/p6 + (3.5555555555555554*p1*p3)/p6 + (2.2222222222222223*p2)/p7 + (0.4444444444444444*p2)/(kappa*p7) + (4.666666666666667*kappa*p2)/p7 - (3.5555555555555554*p2*p3)/p7 + (3.5555555555555554*p2*p4)/p7;
        }
    }

    double Pgpd1gg_CA2_near1(double const& y, double const& kappa)
    {
      if (y > 1)
        {
          // X2
          const double ln2 = log(2.);
          const double h = y - 1;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa;
          const double p5 = kappa * kappa * kappa * kappa;
          const double p6 = pow(kappa, 5);
          const double p7 = pow(kappa, 6);
          const double p8 = pow(kappa, 7);
          const double p9 = pow(kappa, 8);
          const double p10 = pow(kappa, 9);
          const double p11 = pow(kappa, 10);
          const double p12 = ln2 * ln2;
          const double p13 = pow(-1 + kappa, 2);
          const double p14 = pow(-1 + kappa, 3);
          const double p15 = pow(-1 + kappa, 4);
          const double p16 = pow(-1 + kappa, 5);
          const double p17 = pow(1 + kappa, 2);
          const double p18 = pow(1 + kappa, 3);
          const double p19 = pow(1 + kappa, 4);
          const double p20 = pow(1 + kappa, 5);
          const double l1 = log(h);
          const double l2 = log(1 + 2/(-1 + kappa));
          const double l3 = log(1 + 0.5*(-1 + kappa));
          const double l4 = log(1 - (0.5*(-1 + kappa))/kappa);
          const double l5 = log(-1 + kappa);
          const double l6 = log(kappa);
          const double l7 = log(1 + kappa);
          const double l8 = log(1 - 2/(1 + kappa));
          const double l9 = log(1 - (0.5*(1 + kappa))/kappa);
          const double d1 = dilog(0.5*(1 - kappa));
          const double d2 = dilog(-2/(-1 + kappa));
          const double d3 = dilog((-1 - kappa)/(-1 + kappa));
          const double d4 = dilog((0.5*(-1 + kappa))/kappa);
          const double d5 = dilog(2/(1 + kappa));
          const double d6 = dilog((1 - kappa)/(1 + kappa));
          const double d7 = dilog((0.5*(1 + kappa))/kappa);
          const double l5p2 = l5 * l5;
          const double l6p2 = l6 * l6;
          const double l7p2 = l7 * l7;
          const double l8p2 = l8 * l8;
          return (8*l1)/(-1 + kappa) - (4*h*l1)/((1 + kappa)*p13) - (4*h*kappa*l1)/((1 + kappa)*p13) - (16*h*l1*p3)/((1 + kappa)*p13) + 50.007043927704984/(p13*p17) + 10.937250312563588/(kappa*p13*p17) - (15.45883270820616*kappa)/(p13*p17) - (9*d1)/(p13*p17) - (9*d2)/(p13*p17) + (4*d3)/(kappa*p13*p17) + (8*kappa*d3)/(p13*p17) - (20*d4)/(kappa*p13*p17) + (12*kappa*d4)/(p13*p17) - (36*d5)/(p13*p17) + (4*d6)/(kappa*p13*p17) + (8*kappa*d6)/(p13*p17) + (28*d7)/(kappa*p13*p17) + (4*kappa*d7)/(p13*p17) + (18.666666666666668*l5)/(p13*p17) + (6.333333333333333*l5)/(kappa*p13*p17) - (18*kappa*l5)/(p13*p17) + (6.666666666666667*l6)/(kappa*p13*p17) + (13.333333333333334*kappa*l6)/(p13*p17) - (32*l5*l6)/(p13*p17) + (28*l5*l6)/(kappa*p13*p17) + (4*kappa*l5*l6)/(p13*p17) - (10.666666666666666*l7)/(p13*p17) - (13*l7)/(kappa*p13*p17) + (12.666666666666666*kappa*l7)/(p13*p17) + (2.3125*l5*l7)/(p13*p17) + (5.3125*l5*l7)/(kappa*p13*p17) + (40.375*kappa*l5*l7)/(p13*p17) + (32*l6*l7)/(p13*p17) - (20*l6*l7)/(kappa*p13*p17) + (12*kappa*l6*l7)/(p13*p17) + (6.666666666666667*ln2)/(kappa*p13*p17) + (13.333333333333334*kappa*ln2)/(p13*p17) - (59*l5*ln2)/(p13*p17) + (28*l5*ln2)/(kappa*p13*p17) + (4*kappa*l5*ln2)/(p13*p17) - (8*l6*ln2)/(kappa*p13*p17) - (16*kappa*l6*ln2)/(p13*p17) + (68*l7*ln2)/(p13*p17) - (20*l7*ln2)/(kappa*p13*p17) + (12*kappa*l7*ln2)/(p13*p17) - 8/(p3*p13*p17) - (8*l5)/(p3*p13*p17) + (8*l7)/(p3*p13*p17) - (45.55555555555556*p3)/(p13*p17) + (2*d1*p3)/(p13*p17) + (2*d2*p3)/(p13*p17) + (8*d5*p3)/(p13*p17) + (2.6666666666666665*l5*p3)/(p13*p17) - (32*l5*l6*p3)/(p13*p17) - (10.666666666666666*l7*p3)/(p13*p17) - (0.625*l5*l7*p3)/(p13*p17) + (32*l6*l7*p3)/(p13*p17) - (26*l5*ln2*p3)/(p13*p17) + (24*l7*ln2*p3)/(p13*p17) + (4*d4)/(p4*p13*p17) - (4*d7)/(p4*p13*p17) + (4*l5)/(p4*p13*p17) - (4*l5*l6)/(p4*p13*p17) - (4*l7)/(p4*p13*p17) + (4*l6*l7)/(p4*p13*p17) - (4*l5*ln2)/(p4*p13*p17) + (4*l7*ln2)/(p4*p13*p17) + (17.15947253478581*p4)/(p13*p17) + (4*d3*p4)/(p13*p17) + (4*d4*p4)/(p13*p17) + (4*d6*p4)/(p13*p17) + (4*d7*p4)/(p13*p17) - (5.666666666666667*l5*p4)/(p13*p17) + (6.666666666666667*l6*p4)/(p13*p17) + (4*l5*l6*p4)/(p13*p17) - (9*l7*p4)/(p13*p17) + (4.3125*l5*l7*p4)/(p13*p17) + (4*l6*l7*p4)/(p13*p17) + (6.666666666666667*ln2*p4)/(p13*p17) + (4*l5*ln2*p4)/(p13*p17) - (8*l6*ln2*p4)/(p13*p17) + (4*l7*ln2*p4)/(p13*p17) - (5.799510377596219*p5)/(p13*p17) - (d1*p5)/(p13*p17) - (d2*p5)/(p13*p17) - (4*d5*p5)/(p13*p17) + (0.3125*l5*l7*p5)/(p13*p17) - (3*l5*ln2*p5)/(p13*p17) + (4*l7*ln2*p5)/(p13*p17) + (28.34375*l5p2)/(p13*p17) - (16.65625*l5p2)/(kappa*p13*p17) - (22.1875*kappa*l5p2)/(p13*p17) + (13.3125*p3*l5p2)/(p13*p17) + (2*l5p2)/(p4*p13*p17) - (4.15625*p4*l5p2)/(p13*p17) + (1.34375*p5*l5p2)/(p13*p17) - (4*l6p2)/(kappa*p13*p17) - (8*kappa*l6p2)/(p13*p17) - (4*p4*l6p2)/(p13*p17) - (35.15625*l7p2)/(p13*p17) + (7.34375*l7p2)/(kappa*p13*p17) - (26.1875*kappa*l7p2)/(p13*p17) - (11.6875*p3*l7p2)/(p13*p17) - (2*l7p2)/(p4*p13*p17) - (4.15625*p4*l7p2)/(p13*p17) - (2.15625*p5*l7p2)/(p13*p17) + (1.15625*l8p2)/(p13*p17) + (0.65625*l8p2)/(kappa*p13*p17) + (0.1875*kappa*l8p2)/(p13*p17) - (0.3125*p3*l8p2)/(p13*p17) + (0.15625*p4*l8p2)/(p13*p17) + (0.15625*p5*l8p2)/(p13*p17) - (4.5*p12)/(p13*p17) - (4*p12)/(kappa*p13*p17) - (8*kappa*p12)/(p13*p17) + (p3*p12)/(p13*p17) - (4*p4*p12)/(p13*p17) - (0.5*p5*p12)/(p13*p17) + (p3*Pi2)/(p13*p17) + (14.666666666666666*l1*p1)/(p14*p17) + (1.3333333333333333*kappa*l1*p1)/(p14*p17) + (22.666666666666668*l1*p1*p3)/(p14*p17) + (12*l1*p1*p4)/(p14*p17) + (24*l1*p1*p5)/(p14*p17) - (62.8005842294298*h)/(p14*p18) - (3.3333333333333335*h)/(kappa*p14*p18) + (102.66666666666667*h*kappa)/(p14*p18) + (4.5*h*d1)/(p14*p18) + (4.5*h*d2)/(p14*p18) - (24*h*kappa*d3)/(p14*p18) - (20*h*d4)/(kappa*p14*p18) + (68*h*kappa*d4)/(p14*p18) + (18*h*d5)/(p14*p18) - (24*h*kappa*d6)/(p14*p18) + (20*h*d7)/(kappa*p14*p18) - (116*h*kappa*d7)/(p14*p18) + (13.5*h*l2)/(p14*p18) + (9*h*kappa*l2)/(p14*p18) + (4.5*h*l3)/(p14*p18) + (9*h*kappa*l3)/(p14*p18) + (24*h*l4)/(p14*p18) + (24*h*l4)/(kappa*p14*p18) - (4*h*kappa*l4)/(p14*p18) + (2.5416666666666665*h*l5)/(p14*p18) - (17.3125*h*l5)/(kappa*p14*p18) + (50.979166666666664*h*kappa*l5)/(p14*p18) + (48*h*l6)/(p14*p18) - (104*h*kappa*l6)/(p14*p18) + (20*h*l5*l6)/(kappa*p14*p18) - (116*h*kappa*l5*l6)/(p14*p18) - (95.04166666666667*h*l7)/(p14*p18) + (17.3125*h*l7)/(kappa*p14*p18) + (72.02083333333333*h*kappa*l7)/(p14*p18) + (15.09375*h*l5*l7)/(p14*p18) - (0.15625*h*l5*l7)/(kappa*p14*p18) - (61.40625*h*kappa*l5*l7)/(p14*p18) - (20*h*l6*l7)/(kappa*p14*p18) + (68*h*kappa*l6*l7)/(p14*p18) + (3.625*h*l8)/(p14*p18) + (1.3125*h*l8)/(kappa*p14*p18) + (20.6875*h*kappa*l8)/(p14*p18) + (24*h*l9)/(p14*p18) - (24*h*l9)/(kappa*p14*p18) + (4*h*kappa*l9)/(p14*p18) + (88.5*h*ln2)/(p14*p18) - (131*h*kappa*ln2)/(p14*p18) + (13.5*h*l5*ln2)/(p14*p18) + (20*h*l5*ln2)/(kappa*p14*p18) - (116*h*kappa*l5*ln2)/(p14*p18) + (48*h*kappa*l6*ln2)/(p14*p18) - (18*h*l7*ln2)/(p14*p18) - (20*h*l7*ln2)/(kappa*p14*p18) + (68*h*kappa*l7*ln2)/(p14*p18) - (8*h)/(p3*p14*p18) - (4*h*l4)/(p3*p14*p18) + (4*h*l5)/(p3*p14*p18) - (8*h*l6)/(p3*p14*p18) + (4*h*l7)/(p3*p14*p18) - (4*h*l9)/(p3*p14*p18) - (8*h*ln2)/(p3*p14*p18) - (10.056178794861523*h*p3)/(p14*p18) + (28.5*h*d1*p3)/(p14*p18) + (28.5*h*d2*p3)/(p14*p18) + (114*h*d5*p3)/(p14*p18) - (7.5*h*l2*p3)/(p14*p18) + (3.5*h*l3*p3)/(p14*p18) - (4*h*l4*p3)/(p14*p18) - (94.58333333333333*h*l5*p3)/(p14*p18) - (8*h*l6*p3)/(p14*p18) + (192*h*l5*l6*p3)/(p14*p18) + (91.08333333333333*h*l7*p3)/(p14*p18) - (39.65625*h*l5*l7*p3)/(p14*p18) - (192*h*l6*l7*p3)/(p14*p18) - (18.25*h*l8*p3)/(p14*p18) - (4*h*l9*p3)/(p14*p18) - (12.5*h*ln2*p3)/(p14*p18) + (277.5*h*l5*ln2*p3)/(p14*p18) - (306*h*l7*ln2*p3)/(p14*p18) + (4*h*d4)/(p4*p14*p18) - (4*h*d7)/(p4*p14*p18) - (4*h*l4)/(p4*p14*p18) - (4*h*l5*l6)/(p4*p14*p18) + (4*h*l6*l7)/(p4*p14*p18) + (4*h*l9)/(p4*p14*p18) - (4*h*l5*ln2)/(p4*p14*p18) + (4*h*l7*ln2)/(p4*p14*p18) - (28.609113611619804*h*p4)/(p14*p18) - (32*h*d3*p4)/(p14*p18) - (44*h*d4*p4)/(p14*p18) - (32*h*d6*p4)/(p14*p18) - (20*h*d7*p4)/(p14*p18) - (2*h*l2*p4)/(p14*p18) - (2*h*l3*p4)/(p14*p18) + (43.645833333333336*h*l5*p4)/(p14*p18) + (10.666666666666666*h*l6*p4)/(p14*p18) - (20*h*l5*l6*p4)/(p14*p18) - (68.3125*h*l7*p4)/(p14*p18) - (129.71875*h*l5*l7*p4)/(p14*p18) - (44*h*l6*l7*p4)/(p14*p18) - (4.3125*h*l8*p4)/(p14*p18) + (16.666666666666668*h*ln2*p4)/(p14*p18) - (20*h*l5*ln2*p4)/(p14*p18) + (64*h*l6*ln2*p4)/(p14*p18) - (44*h*l7*ln2*p4)/(p14*p18) + (74.22574418607472*h*p5)/(p14*p18) - (2.5*h*d1*p5)/(p14*p18) - (2.5*h*d2*p5)/(p14*p18) - (10*h*d5*p5)/(p14*p18) + (2.5*h*l2*p5)/(p14*p18) - (0.5*h*l3*p5)/(p14*p18) + (5.208333333333333*h*l5*p5)/(p14*p18) + (64*h*l5*l6*p5)/(p14*p18) + (11.291666666666666*h*l7*p5)/(p14*p18) + (17.03125*h*l5*l7*p5)/(p14*p18) - (64*h*l6*l7*p5)/(p14*p18) + (4.625*h*l8*p5)/(p14*p18) + (3.5*h*ln2*p5)/(p14*p18) + (56.5*h*l5*ln2*p5)/(p14*p18) - (54*h*l7*ln2*p5)/(p14*p18) - (42.31894506957162*h*p6)/(p14*p18) - (8*h*d3*p6)/(p14*p18) - (8*h*d4*p6)/(p14*p18) - (8*h*d6*p6)/(p14*p18) - (8*h*d7*p6)/(p14*p18) + (h*l2*p6)/(p14*p18) + (h*l3*p6)/(p14*p18) + (12.020833333333334*h*l5*p6)/(p14*p18) - (13.333333333333334*h*l6*p6)/(p14*p18) - (8*h*l5*l6*p6)/(p14*p18) + (20.3125*h*l7*p6)/(p14*p18) - (8.71875*h*l5*l7*p6)/(p14*p18) - (8*h*l6*l7*p6)/(p14*p18) + (2.3125*h*l8*p6)/(p14*p18) - (16.333333333333332*h*ln2*p6)/(p14*p18) - (8*h*l5*ln2*p6)/(p14*p18) + (16*h*l6*ln2*p6)/(p14*p18) - (8*h*l7*ln2*p6)/(p14*p18) + (4.544689255646335*h*p7)/(p14*p18) + (1.5*h*d1*p7)/(p14*p18) + (1.5*h*d2*p7)/(p14*p18) + (6*h*d5*p7)/(p14*p18) - (0.5*h*l2*p7)/(p14*p18) + (0.5*h*l3*p7)/(p14*p18) + (1.5*h*l5*p7)/(p14*p18) - (2*h*l7*p7)/(p14*p18) - (0.46875*h*l5*l7*p7)/(p14*p18) - (2*h*l8*p7)/(p14*p18) + (0.5*h*ln2*p7)/(p14*p18) + (4.5*h*l5*ln2*p7)/(p14*p18) - (6*h*l7*ln2*p7)/(p14*p18) - (14.296875*h*l5p2)/(p14*p18) - (9.921875*h*l5p2)/(kappa*p14*p18) + (88.703125*h*kappa*l5p2)/(p14*p18) - (118.921875*h*p3*l5p2)/(p14*p18) + (2*h*l5p2)/(p4*p14*p18) + (74.859375*h*p4*l5p2)/(p14*p18) - (36.765625*h*p5*l5p2)/(p14*p18) + (8.359375*h*p6*l5p2)/(p14*p18) - (2.015625*h*p7*l5p2)/(p14*p18) + (24*h*kappa*l6p2)/(p14*p18) + (32*h*p4*l6p2)/(p14*p18) + (8*h*p6*l6p2)/(p14*p18) + (1.453125*h*l7p2)/(p14*p18) + (10.078125*h*l7p2)/(kappa*p14*p18) - (3.296875*h*kappa*l7p2)/(p14*p18) + (172.828125*h*p3*l7p2)/(p14*p18) - (2*h*l7p2)/(p4*p14*p18) + (86.859375*h*p4*l7p2)/(p14*p18) + (18.484375*h*p5*l7p2)/(p14*p18) + (8.359375*h*p6*l7p2)/(p14*p18) + (3.234375*h*p7*l7p2)/(p14*p18) - (0.453125*h*l8p2)/(p14*p18) - (0.078125*h*l8p2)/(kappa*p14*p18) - (2.703125*h*kappa*l8p2)/(p14*p18) - (3.828125*h*p3*l8p2)/(p14*p18) - (0.859375*h*p4*l8p2)/(p14*p18) + (0.515625*h*p5*l8p2)/(p14*p18) - (0.359375*h*p6*l8p2)/(p14*p18) - (0.234375*h*p7*l8p2)/(p14*p18) + (2.25*h*p12)/(p14*p18) + (24*h*kappa*p12)/(p14*p18) + (14.25*h*p3*p12)/(p14*p18) + (32*h*p4*p12)/(p14*p18) - (1.25*h*p5*p12)/(p14*p18) + (8*h*p6*p12)/(p14*p18) + (0.75*h*p7*p12)/(p14*p18) - (8*h*kappa*Pi2)/(p14*p18) + (7.333333333333333*l1*p2)/(p15*p18) - (7.333333333333333*kappa*l1*p2)/(p15*p18) - (79.33333333333333*l1*p2*p3)/(p15*p18) - (11.333333333333334*l1*p2*p4)/(p15*p18) - (66.66666666666667*l1*p2*p5)/(p15*p18) - (24*l1*p2*p6)/(p15*p18) - (32*l1*p2*p7)/(p15*p18) + (74.63338063684634*p1)/(p15*p19) + (2.3333333333333335*p1)/(kappa*p15*p19) + (7.333333333333333*kappa*p1)/(p15*p19) - (3.75*d1*p1)/(p15*p19) - (3.75*d2*p1)/(p15*p19) + (12*kappa*d3*p1)/(p15*p19) - (28*d4*p1)/(kappa*p15*p19) + (48*kappa*d4*p1)/(p15*p19) - (15*d5*p1)/(p15*p19) + (12*kappa*d6*p1)/(p15*p19) + (28*d7*p1)/(kappa*p15*p19) - (24*kappa*d7*p1)/(p15*p19) + (1.125*l2*p1)/(p15*p19) - (4.5*kappa*l2*p1)/(p15*p19) - (1.125*l3*p1)/(p15*p19) - (4.5*kappa*l3*p1)/(p15*p19) + (24*l4*p1)/(p15*p19) + (38*l4*p1)/(kappa*p15*p19) - (130*kappa*l4*p1)/(p15*p19) - (13.46875*l5*p1)/(p15*p19) + (15.5*l5*p1)/(kappa*p15*p19) + (10.59375*kappa*l5*p1)/(p15*p19) + (48*l6*p1)/(p15*p19) + (52*kappa*l6*p1)/(p15*p19) + (28*l5*l6*p1)/(kappa*p15*p19) - (24*kappa*l5*l6*p1)/(p15*p19) - (18.739583333333332*l7*p1)/(p15*p19) - (15.5*l7*p1)/(kappa*p15*p19) - (60.09375*kappa*l7*p1)/(p15*p19) + (1.171875*l5*l7*p1)/(p15*p19) + (0.296875*l5*l7*p1)/(kappa*p15*p19) + (14.6875*kappa*l5*l7*p1)/(p15*p19) - (28*l6*l7*p1)/(kappa*p15*p19) + (48*kappa*l6*l7*p1)/(p15*p19) + (4.59375*l8*p1)/(p15*p19) + (0.5*l8*p1)/(kappa*p15*p19) - (17.09375*kappa*l8*p1)/(p15*p19) + (24*l9*p1)/(p15*p19) - (38*l9*p1)/(kappa*p15*p19) + (130*kappa*l9*p1)/(p15*p19) + (46.875*ln2*p1)/(p15*p19) + (65.5*kappa*ln2*p1)/(p15*p19) - (11.25*l5*ln2*p1)/(p15*p19) + (28*l5*ln2*p1)/(kappa*p15*p19) - (24*kappa*l5*ln2*p1)/(p15*p19) - (24*kappa*l6*ln2*p1)/(p15*p19) + (15*l7*ln2*p1)/(p15*p19) - (28*l7*ln2*p1)/(kappa*p15*p19) + (48*kappa*l7*ln2*p1)/(p15*p19) - (8*p1)/(p3*p15*p19) - (4*l4*p1)/(p3*p15*p19) + (4*l5*p1)/(p3*p15*p19) - (8*l6*p1)/(p3*p15*p19) + (4*l7*p1)/(p3*p15*p19) - (4*l9*p1)/(p3*p15*p19) - (8*ln2*p1)/(p3*p15*p19) + (246.6538252898686*p1*p3)/(p15*p19) - (27*d1*p1*p3)/(p15*p19) - (27*d2*p1*p3)/(p15*p19) - (108*d5*p1*p3)/(p15*p19) - (62.5*l2*p1*p3)/(p15*p19) - (23.5*l3*p1*p3)/(p15*p19) - (116*l4*p1*p3)/(p15*p19) + (85.65625*l5*p1*p3)/(p15*p19) - (232*l6*p1*p3)/(p15*p19) - (96*l5*l6*p1*p3)/(p15*p19) + (351.1770833333333*l7*p1*p3)/(p15*p19) - (42.3125*l5*l7*p1*p3)/(p15*p19) + (96*l6*l7*p1*p3)/(p15*p19) - (10.15625*l8*p1*p3)/(p15*p19) - (116*l9*p1*p3)/(p15*p19) - (427.5*ln2*p1*p3)/(p15*p19) - (177*l5*ln2*p1*p3)/(p15*p19) + (204*l7*ln2*p1*p3)/(p15*p19) + (4*d4*p1)/(p4*p15*p19) - (4*d7*p1)/(p4*p15*p19) - (6*l4*p1)/(p4*p15*p19) - (2*l5*p1)/(p4*p15*p19) - (4*l5*l6*p1)/(p4*p15*p19) + (2*l7*p1)/(p4*p15*p19) + (4*l6*l7*p1)/(p4*p15*p19) + (6*l9*p1)/(p4*p15*p19) - (4*l5*ln2*p1)/(p4*p15*p19) + (4*l7*ln2*p1)/(p4*p15*p19) - (456.22222222222223*p1*p4)/(p15*p19) + (84*d3*p1*p4)/(p15*p19) - (144*d4*p1*p4)/(p15*p19) + (84*d6*p1*p4)/(p15*p19) + (312*d7*p1*p4)/(p15*p19) - (37.5*l2*p1*p4)/(p15*p19) - (37.5*l3*p1*p4)/(p15*p19) + (18*l4*p1*p4)/(p15*p19) - (251.07291666666666*l5*p1*p4)/(p15*p19) + (332*l6*p1*p4)/(p15*p19) + (312*l5*l6*p1*p4)/(p15*p19) - (174.76041666666666*l7*p1*p4)/(p15*p19) + (290.90625*l5*l7*p1*p4)/(p15*p19) - (144*l6*l7*p1*p4)/(p15*p19) - (87.09375*l8*p1*p4)/(p15*p19) - (18*l9*p1*p4)/(p15*p19) + (444.5*ln2*p1*p4)/(p15*p19) + (312*l5*ln2*p1*p4)/(p15*p19) - (168*l6*ln2*p1*p4)/(p15*p19) - (144*l7*ln2*p1*p4)/(p15*p19) - (194.0555331329531*p1*p5)/(p15*p19) - (64.5*d1*p1*p5)/(p15*p19) - (64.5*d2*p1*p5)/(p15*p19) - (258*d5*p1*p5)/(p15*p19) + (26.75*l2*p1*p5)/(p15*p19) - (14.75*l3*p1*p5)/(p15*p19) + (16*l4*p1*p5)/(p15*p19) + (253.71875*l5*p1*p5)/(p15*p19) + (32*l6*p1*p5)/(p15*p19) - (576*l5*l6*p1*p5)/(p15*p19) - (282.96875*l7*p1*p5)/(p15*p19) + (113.65625*l5*l7*p1*p5)/(p15*p19) + (576*l6*l7*p1*p5)/(p15*p19) + (71.03125*l8*p1*p5)/(p15*p19) + (16*l9*p1*p5)/(p15*p19) + (41.25*ln2*p1*p5)/(p15*p19) - (769.5*l5*ln2*p1*p5)/(p15*p19) + (834*l7*ln2*p1*p5)/(p15*p19) - (66.44444444444444*p1*p6)/(p15*p19) + (84*d3*p1*p6)/(p15*p19) + (108*d4*p1*p6)/(p15*p19) + (84*d6*p1*p6)/(p15*p19) + (60*d7*p1*p6)/(p15*p19) + (4.5*l2*p1*p6)/(p15*p19) + (4.5*l3*p1*p6)/(p15*p19) - (94.30208333333333*l5*p1*p6)/(p15*p19) - (84*l6*p1*p6)/(p15*p19) + (60*l5*l6*p1*p6)/(p15*p19) + (181.13541666666666*l7*p1*p6)/(p15*p19) + (280.9375*l5*l7*p1*p6)/(p15*p19) + (108*l6*l7*p1*p6)/(p15*p19) + (9.46875*l8*p1*p6)/(p15*p19) - (97.5*ln2*p1*p6)/(p15*p19) + (60*l5*ln2*p1*p6)/(p15*p19) - (168*l6*ln2*p1*p6)/(p15*p19) + (108*l7*ln2*p1*p6)/(p15*p19) - (109.05540535137968*p1*p7)/(p15*p19) + (d1*p1*p7)/(p15*p19) + (d2*p1*p7)/(p15*p19) + (4*d5*p1*p7)/(p15*p19) - (6.5*l2*p1*p7)/(p15*p19) + (0.5*l3*p1*p7)/(p15*p19) - (26.53125*l5*p1*p7)/(p15*p19) - (96*l5*l6*p1*p7)/(p15*p19) + (2.03125*l7*p1*p7)/(p15*p19) - (49.0625*l5*l7*p1*p7)/(p15*p19) + (96*l6*l7*p1*p7)/(p15*p19) - (9.96875*l8*p1*p7)/(p15*p19) - (11.5*ln2*p1*p7)/(p15*p19) - (93*l5*ln2*p1*p7)/(p15*p19) + (92*l7*ln2*p1*p7)/(p15*p19) + (33*p1*p8)/(p15*p19) + (12*d3*p1*p8)/(p15*p19) + (12*d4*p1*p8)/(p15*p19) + (12*d6*p1*p8)/(p15*p19) + (12*d7*p1*p8)/(p15*p19) - (2.5*l2*p1*p8)/(p15*p19) - (2.5*l3*p1*p8)/(p15*p19) - (18.71875*l5*p1*p8)/(p15*p19) + (20*l6*p1*p8)/(p15*p19) + (12*l5*l6*p1*p8)/(p15*p19) - (32.78125*l7*p1*p8)/(p15*p19) + (13.171875*l5*l7*p1*p8)/(p15*p19) + (12*l6*l7*p1*p8)/(p15*p19) - (5.78125*l8*p1*p8)/(p15*p19) + (27.5*ln2*p1*p8)/(p15*p19) + (12*l5*ln2*p1*p8)/(p15*p19) - (24*l6*ln2*p1*p8)/(p15*p19) + (12*l7*ln2*p1*p8)/(p15*p19) - (3.9172786946713942*p1*p9)/(p15*p19) - (1.75*d1*p1*p9)/(p15*p19) - (1.75*d2*p1*p9)/(p15*p19) - (7*d5*p1*p9)/(p15*p19) + (1.125*l2*p1*p9)/(p15*p19) - (1.125*l3*p1*p9)/(p15*p19) - (3.375*l5*p1*p9)/(p15*p19) + (4.5*l7*p1*p9)/(p15*p19) + (0.546875*l5*l7*p1*p9)/(p15*p19) + (4.5*l8*p1*p9)/(p15*p19) - (1.125*ln2*p1*p9)/(p15*p19) - (5.25*l5*ln2*p1*p9)/(p15*p19) + (7*l7*ln2*p1*p9)/(p15*p19) + (5.0390625*p1*l5p2)/(p15*p19) - (14.1484375*p1*l5p2)/(kappa*p15*p19) + (4.65625*kappa*p1*l5p2)/(p15*p19) + (109.65625*p1*p3*l5p2)/(p15*p19) + (2*p1*l5p2)/(p4*p15*p19) - (301.453125*p1*p4*l5p2)/(p15*p19) + (327.921875*p1*p5*l5p2)/(p15*p19) - (170.46875*p1*p6*l5p2)/(p15*p19) + (71.03125*p1*p7*l5p2)/(p15*p19) - (12.5859375*p1*p8*l5p2)/(p15*p19) + (2.3515625*p1*p9*l5p2)/(p15*p19) - (12*kappa*p1*l6p2)/(p15*p19) - (84*p1*p4*l6p2)/(p15*p19) - (84*p1*p6*l6p2)/(p15*p19) - (12*p1*p8*l6p2)/(p15*p19) - (8.0859375*p1*l7p2)/(p15*p19) + (13.8515625*p1*l7p2)/(kappa*p15*p19) - (31.34375*kappa*p1*l7p2)/(p15*p19) - (80.84375*p1*p3*l7p2)/(p15*p19) - (2*p1*l7p2)/(p4*p15*p19) - (73.453125*p1*p4*l7p2)/(p15*p19) - (473.828125*p1*p5*l7p2)/(p15*p19) - (194.46875*p1*p6*l7p2)/(p15*p19) - (21.46875*p1*p7*l7p2)/(p15*p19) - (12.5859375*p1*p8*l7p2)/(p15*p19) - (3.7734375*p1*p9*l7p2)/(p15*p19) + (0.5859375*p1*l8p2)/(p15*p19) + (0.1484375*p1*l8p2)/(kappa*p15*p19) + (1.34375*kappa*p1*l8p2)/(p15*p19) + (2.84375*p1*p3*l8p2)/(p15*p19) + (7.453125*p1*p4*l8p2)/(p15*p19) + (8.828125*p1*p5*l8p2)/(p15*p19) + (2.46875*p1*p6*l8p2)/(p15*p19) - (0.53125*p1*p7*l8p2)/(p15*p19) + (0.5859375*p1*p8*l8p2)/(p15*p19) + (0.2734375*p1*p9*l8p2)/(p15*p19) - (1.875*p1*p12)/(p15*p19) - (12*kappa*p1*p12)/(p15*p19) - (13.5*p1*p3*p12)/(p15*p19) - (84*p1*p4*p12)/(p15*p19) - (32.25*p1*p5*p12)/(p15*p19) - (84*p1*p6*p12)/(p15*p19) + (0.5*p1*p7*p12)/(p15*p19) - (12*p1*p8*p12)/(p15*p19) - (0.875*p1*p9*p12)/(p15*p19) + (4*kappa*p1*Pi2)/(p15*p19) + (28*p1*p4*Pi2)/(p15*p19) + (28*p1*p6*Pi2)/(p15*p19) + (4*p1*p8*Pi2)/(p15*p19) + (14.340871030260521*p2)/(p16*p20) + (2.888888888888889*p2)/(kappa*p16*p20) - (3.5555555555555554*kappa*p2)/(p16*p20) - (1.875*d1*p2)/(p16*p20) - (1.875*d2*p2)/(p16*p20) - (32*d4*p2)/(kappa*p16*p20) + (112*kappa*d4*p2)/(p16*p20) - (7.5*d5*p2)/(p16*p20) + (32*d7*p2)/(kappa*p16*p20) - (112*kappa*d7*p2)/(p16*p20) + (7.3125*l2*p2)/(p16*p20) + (3.75*kappa*l2*p2)/(p16*p20) + (1.6875*l3*p2)/(p16*p20) + (3.75*kappa*l3*p2)/(p16*p20) + (30.666666666666668*l4*p2)/(p16*p20) + (56*l4*p2)/(kappa*p16*p20) - (145.33333333333334*kappa*l4*p2)/(p16*p20) - (17.390625*l5*p2)/(p16*p20) + (30.010416666666668*l5*p2)/(kappa*p16*p20) - (121.78645833333333*kappa*l5*p2)/(p16*p20) + (61.333333333333336*l6*p2)/(p16*p20) + (32*l5*l6*p2)/(kappa*p16*p20) - (112*kappa*l5*l6*p2)/(p16*p20) - (56.296875*l7*p2)/(p16*p20) - (30.010416666666668*l7*p2)/(kappa*p16*p20) + (133.03645833333334*kappa*l7*p2)/(p16*p20) + (0.7109375*l5*l7*p2)/(p16*p20) + (0.2734375*l5*l7*p2)/(kappa*p16*p20) - (2.3671875*kappa*l5*l7*p2)/(p16*p20) - (32*l6*l7*p2)/(kappa*p16*p20) + (112*kappa*l6*l7*p2)/(p16*p20) + (4.036458333333333*l8*p2)/(p16*p20) + (0.65625*l8*p2)/(kappa*p16*p20) + (7.703125*kappa*l8*p2)/(p16*p20) + (30.666666666666668*l9*p2)/(p16*p20) - (56*l9*p2)/(kappa*p16*p20) + (145.33333333333334*kappa*l9*p2)/(p16*p20) + (81.02083333333333*ln2*p2)/(p16*p20) - (11.25*kappa*ln2*p2)/(p16*p20) - (5.625*l5*ln2*p2)/(p16*p20) + (32*l5*ln2*p2)/(kappa*p16*p20) - (112*kappa*l5*ln2*p2)/(p16*p20) + (7.5*l7*ln2*p2)/(p16*p20) - (32*l7*ln2*p2)/(kappa*p16*p20) + (112*kappa*l7*ln2*p2)/(p16*p20) - (8*p2)/(p3*p16*p20) - (4*l4*p2)/(p3*p16*p20) + (4*l5*p2)/(p3*p16*p20) - (8*l6*p2)/(p3*p16*p20) + (4*l7*p2)/(p3*p16*p20) - (4*l9*p2)/(p3*p16*p20) - (8*ln2*p2)/(p3*p16*p20) - (368.863226869385*p2*p3)/(p16*p20) + (29.375*d1*p2*p3)/(p16*p20) + (29.375*d2*p2*p3)/(p16*p20) + (117.5*d5*p2*p3)/(p16*p20) + (5.6875*l2*p2*p3)/(p16*p20) + (13.979166666666666*l3*p2*p3)/(p16*p20) - (52*l4*p2*p3)/(p16*p20) - (8.041666666666666*l5*p2*p3)/(p16*p20) - (104*l6*p2*p3)/(p16*p20) - (35.270833333333336*l7*p2*p3)/(p16*p20) + (23.4453125*l5*l7*p2*p3)/(p16*p20) - (32.270833333333336*l8*p2*p3)/(p16*p20) - (52*l9*p2*p3)/(p16*p20) - (50.6875*ln2*p2*p3)/(p16*p20) + (88.125*l5*ln2*p2*p3)/(p16*p20) - (117.5*l7*ln2*p2*p3)/(p16*p20) + (4*d4*p2)/(p4*p16*p20) - (4*d7*p2)/(p4*p16*p20) - (7.333333333333333*l4*p2)/(p4*p16*p20) - (3.3333333333333335*l5*p2)/(p4*p16*p20) - (4*l5*l6*p2)/(p4*p16*p20) + (3.3333333333333335*l7*p2)/(p4*p16*p20) + (4*l6*l7*p2)/(p4*p16*p20) + (7.333333333333333*l9*p2)/(p4*p16*p20) - (4*l5*ln2*p2)/(p4*p16*p20) + (4*l7*ln2*p2)/(p4*p16*p20) - (111.18945069571623*p2*p4)/(p16*p20) - (80*d3*p2*p4)/(p16*p20) - (72*d4*p2*p4)/(p16*p20) - (80*d6*p2*p4)/(p16*p20) - (88*d7*p2*p4)/(p16*p20) + (34.5*l2*p2*p4)/(p16*p20) + (34.5*l3*p2*p4)/(p16*p20) + (424*l4*p2*p4)/(p16*p20) + (226.625*l5*p2*p4)/(p16*p20) - (389.3333333333333*l6*p2*p4)/(p16*p20) - (88*l5*l6*p2*p4)/(p16*p20) + (175.54166666666666*l7*p2*p4)/(p16*p20) - (158.390625*l5*l7*p2*p4)/(p16*p20) - (72*l6*l7*p2*p4)/(p16*p20) + (100.875*l8*p2*p4)/(p16*p20) - (424*l9*p2*p4)/(p16*p20) - (492.8333333333333*ln2*p2*p4)/(p16*p20) - (88*l5*ln2*p2*p4)/(p16*p20) + (160*l6*ln2*p2*p4)/(p16*p20) - (72*l7*ln2*p2*p4)/(p16*p20) - (431.5379266907113*p2*p5)/(p16*p20) + (97.25*d1*p2*p5)/(p16*p20) + (97.25*d2*p2*p5)/(p16*p20) + (389*d5*p2*p5)/(p16*p20) + (178.125*l2*p2*p5)/(p16*p20) + (79.54166666666667*l3*p2*p5)/(p16*p20) + (342.6666666666667*l4*p2*p5)/(p16*p20) - (465.46875*l5*p2*p5)/(p16*p20) + (685.3333333333334*l6*p2*p5)/(p16*p20) + (640*l5*l6*p2*p5)/(p16*p20) - (806.0729166666666*l7*p2*p5)/(p16*p20) + (10.484375*l5*l7*p2*p5)/(p16*p20) - (640*l6*l7*p2*p5)/(p16*p20) - (3.7395833333333335*l8*p2*p5)/(p16*p20) + (342.6666666666667*l9*p2*p5)/(p16*p20) + (1280.2083333333333*ln2*p2*p5)/(p16*p20) + (931.75*l5*ln2*p2*p5)/(p16*p20) - (1029*l7*ln2*p2*p5)/(p16*p20) + (1215.7777777777778*p2*p6)/(p16*p20) - (240*d3*p2*p6)/(p16*p20) + (220*d4*p2*p6)/(p16*p20) - (240*d6*p2*p6)/(p16*p20) - (700*d7*p2*p6)/(p16*p20) + (101.33333333333333*l2*p2*p6)/(p16*p20) + (101.33333333333333*l3*p2*p6)/(p16*p20) - (50*l4*p2*p6)/(p16*p20) + (705.65625*l5*p2*p6)/(p16*p20) - (656*l6*p2*p6)/(p16*p20) - (700*l5*l6*p2*p6)/(p16*p20) + (254.34375*l7*p2*p6)/(p16*p20) - (914.859375*l5*l7*p2*p6)/(p16*p20) + (220*l6*l7*p2*p6)/(p16*p20) + (237.67708333333334*l8*p2*p6)/(p16*p20) + (50*l9*p2*p6)/(p16*p20) - (960*ln2*p2*p6)/(p16*p20) - (700*l5*ln2*p2*p6)/(p16*p20) + (480*l6*ln2*p2*p6)/(p16*p20) + (220*l7*ln2*p2*p6)/(p16*p20) + (632.5715097518627*p2*p7)/(p16*p20) + (126.75*d1*p2*p7)/(p16*p20) + (126.75*d2*p2*p7)/(p16*p20) + (507*d5*p2*p7)/(p16*p20) - (61.625*l2*p2*p7)/(p16*p20) + (40.625*l3*p2*p7)/(p16*p20) - (40*l4*p2*p7)/(p16*p20) - (494.8541666666667*l5*p2*p7)/(p16*p20) - (80*l6*p2*p7)/(p16*p20) + (1280*l5*l6*p2*p7)/(p16*p20) + (598.2291666666666*l7*p2*p7)/(p16*p20) - (194.734375*l5*l7*p2*p7)/(p16*p20) - (1280*l6*l7*p2*p7)/(p16*p20) - (180.77083333333334*l8*p2*p7)/(p16*p20) - (40*l9*p2*p7)/(p16*p20) - (81.375*ln2*p2*p7)/(p16*p20) + (1660.25*l5*ln2*p2*p7)/(p16*p20) - (1787*l7*ln2*p2*p7)/(p16*p20) - (612.1279026416868*p2*p8)/(p16*p20) - (176*d3*p2*p8)/(p16*p20) - (216*d4*p2*p8)/(p16*p20) - (176*d6*p2*p8)/(p16*p20) - (136*d7*p2*p8)/(p16*p20) - (5.166666666666667*l2*p2*p8)/(p16*p20) - (5.166666666666667*l3*p2*p8)/(p16*p20) + (187.90625*l5*p2*p8)/(p16*p20) + (218.66666666666666*l6*p2*p8)/(p16*p20) - (136*l5*l6*p2*p8)/(p16*p20) - (363.40625*l7*p2*p8)/(p16*p20) - (507.0078125*l5*l7*p2*p8)/(p16*p20) - (216*l6*l7*p2*p8)/(p16*p20) - (10.072916666666666*l8*p2*p8)/(p16*p20) + (234.16666666666666*ln2*p2*p8)/(p16*p20) - (136*l5*ln2*p2*p8)/(p16*p20) + (352*l6*ln2*p2*p8)/(p16*p20) - (216*l7*ln2*p2*p8)/(p16*p20) + (141.19456270322698*p2*p9)/(p16*p20) + (2.625*d1*p2*p9)/(p16*p20) + (2.625*d2*p2*p9)/(p16*p20) + (10.5*d5*p2*p9)/(p16*p20) + (10.895833333333334*l2*p2*p9)/(p16*p20) + (1.1041666666666667*l3*p2*p9)/(p16*p20) + (64.56770833333333*l5*p2*p9)/(p16*p20) + (128*l5*l6*p2*p9)/(p16*p20) - (33.671875*l7*p2*p9)/(p16*p20) + (96.6796875*l5*l7*p2*p9)/(p16*p20) - (128*l6*l7*p2*p9)/(p16*p20) + (11.661458333333334*l8*p2*p9)/(p16*p20) + (25.104166666666668*ln2*p2*p9)/(p16*p20) + (135.875*l5*ln2*p2*p9)/(p16*p20) - (138.5*l7*ln2*p2*p9)/(p16*p20) - (106.63789013914324*p2*p10)/(p16*p20) - (16*d3*p2*p10)/(p16*p20) - (16*d4*p2*p10)/(p16*p20) - (16*d6*p2*p10)/(p16*p20) - (16*d7*p2*p10)/(p16*p20) + (4.25*l2*p2*p10)/(p16*p20) + (4.25*l3*p2*p10)/(p16*p20) + (25.588541666666668*l5*p2*p10)/(p16*p20) - (26.666666666666668*l6*p2*p10)/(p16*p20) - (16*l5*l6*p2*p10)/(p16*p20) + (45.828125*l7*p2*p10)/(p16*p20) - (17.6484375*l5*l7*p2*p10)/(p16*p20) - (16*l6*l7*p2*p10)/(p16*p20) + (9.828125*l8*p2*p10)/(p16*p20) - (39.416666666666664*ln2*p2*p10)/(p16*p20) - (16*l5*ln2*p2*p10)/(p16*p20) + (32*l6*ln2*p2*p10)/(p16*p20) - (16*l7*ln2*p2*p10)/(p16*p20) + (3.6035734141839235*p2*p11)/(p16*p20) + (1.875*d1*p2*p11)/(p16*p20) + (1.875*d2*p2*p11)/(p16*p20) + (7.5*d5*p2*p11)/(p16*p20) - (1.7291666666666667*l2*p2*p11)/(p16*p20) + (1.7291666666666667*l3*p2*p11)/(p16*p20) + (5.1875*l5*p2*p11)/(p16*p20) - (6.916666666666667*l7*p2*p11)/(p16*p20) - (0.5859375*l5*l7*p2*p11)/(p16*p20) - (6.916666666666667*l8*p2*p11)/(p16*p20) + (1.7291666666666667*ln2*p2*p11)/(p16*p20) + (5.625*l5*ln2*p2*p11)/(p16*p20) - (7.5*l7*ln2*p2*p11)/(p16*p20) + (2.45703125*p2*l5p2)/(p16*p20) - (16.13671875*p2*l5p2)/(kappa*p16*p20) + (57.18359375*kappa*p2*l5p2)/(p16*p20) - (55.78515625*p2*p3*l5p2)/(p16*p20) + (2*p2*l5p2)/(p4*p16*p20) + (123.1953125*p2*p4*l5p2)/(p16*p20) - (471.1171875*p2*p5*l5p2)/(p16*p20) + (807.4296875*p2*p6*l5p2)/(p16*p20) - (732.7578125*p2*p7*l5p2)/(p16*p20) + (321.50390625*p2*p8*l5p2)/(p16*p20) - (116.27734375*p2*p9*l5p2)/(p16*p20) + (16.82421875*p2*p10*l5p2)/(p16*p20) - (2.51953125*p2*p11*l5p2)/(p16*p20) + (80*p2*p4*l6p2)/(p16*p20) + (240*p2*p6*l6p2)/(p16*p20) + (176*p2*p8*l6p2)/(p16*p20) + (16*p2*p10*l6p2)/(p16*p20) - (4.10546875*p2*l7p2)/(p16*p20) + (15.86328125*p2*l7p2)/(kappa*p16*p20) - (54.81640625*kappa*p2*l7p2)/(p16*p20) + (47.02734375*p2*p3*l7p2)/(p16*p20) - (2*p2*l7p2)/(p4*p16*p20) + (115.1953125*p2*p4*l7p2)/(p16*p20) + (509.2578125*p2*p5*l7p2)/(p16*p20) + (347.4296875*p2*p6*l7p2)/(p16*p20) + (990.8671875*p2*p7*l7p2)/(p16*p20) + (361.50390625*p2*p8*l7p2)/(p16*p20) + (20.91015625*p2*p9*l7p2)/(p16*p20) + (16.82421875*p2*p10*l7p2)/(p16*p20) + (4.04296875*p2*p11*l7p2)/(p16*p20) + (0.35546875*p2*l8p2)/(p16*p20) + (0.13671875*p2*l8p2)/(kappa*p16*p20) - (1.18359375*kappa*p2*l8p2)/(p16*p20) - (4.27734375*p2*p3*l8p2)/(p16*p20) - (7.1953125*p2*p4*l8p2)/(p16*p20) - (10.7578125*p2*p5*l8p2)/(p16*p20) - (17.4296875*p2*p6*l8p2)/(p16*p20) - (17.3671875*p2*p7*l8p2)/(p16*p20) - (5.50390625*p2*p8*l8p2)/(p16*p20) + (0.33984375*p2*p9*l8p2)/(p16*p20) - (0.82421875*p2*p10*l8p2)/(p16*p20) - (0.29296875*p2*p11*l8p2)/(p16*p20) - (0.9375*p2*p12)/(p16*p20) + (14.6875*p2*p3*p12)/(p16*p20) + (80*p2*p4*p12)/(p16*p20) + (48.625*p2*p5*p12)/(p16*p20) + (240*p2*p6*p12)/(p16*p20) + (63.375*p2*p7*p12)/(p16*p20) + (176*p2*p8*p12)/(p16*p20) + (1.3125*p2*p9*p12)/(p16*p20) + (16*p2*p10*p12)/(p16*p20) + (0.9375*p2*p11*p12)/(p16*p20) - (80*p2*p6*Pi2)/(p16*p20);
        }
      else if (kappa < 1)
        {
          // DGLAP
          const double ln2 = log(2.);
          const double h = 1 - y;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa;
          const double p5 = kappa * kappa * kappa * kappa;
          const double p6 = pow(kappa, 5);
          const double p7 = pow(kappa, 6);
          const double p8 = pow(kappa, 7);
          const double p9 = pow(kappa, 8);
          const double p10 = pow(kappa, 9);
          const double p11 = pow(kappa, 10);
          const double p12 = pow(-1 + kappa, 2);
          const double p13 = pow(-1 + kappa, 3);
          const double p14 = pow(-1 + kappa, 4);
          const double p15 = pow(-1 + kappa, 5);
          const double p16 = pow(1 + kappa, 2);
          const double p17 = pow(1 + kappa, 3);
          const double p18 = pow(1 + kappa, 4);
          const double p19 = pow(1 + kappa, 5);
          const double l1 = log(h);
          const double l2 = log(1 + 0.5*(-1 - kappa));
          const double l3 = log(1 + 0.5*(-1 + kappa));
          const double l4 = log(1 + (0.5*(1 - kappa))/kappa);
          const double l5 = log(1 - kappa);
          const double l6 = log(kappa);
          const double l7 = log(1 + kappa);
          const double l8 = log(1 + (2*kappa)/(-1 - kappa));
          const double d1 = dilog((-0.5*(1 - kappa))/kappa);
          const double d2 = dilog((0.5*(-1 + kappa))/kappa);
          const double d3 = dilog((-2*kappa)/(-1 - kappa));
          const double d4 = dilog((2*kappa)/(1 + kappa));
          return (-16*l1)/((-1 + kappa)*(1 + kappa)) - 16.61830524299197/(p12*p16) + (24*d1)/(kappa*p12*p16) - (4*kappa*d1)/(p12*p16) - (24*d2)/(kappa*p12*p16) + (4*kappa*d2)/(p12*p16) + (24*d3)/(kappa*p12*p16) - (4*kappa*d3)/(p12*p16) - (24*d4)/(kappa*p12*p16) + (4*kappa*d4)/(p12*p16) - (8*h*l1)/(p12*p16) - (8*l5)/(p12*p16) - (8*kappa*l5)/(p12*p16) - (8*l7)/(p12*p16) + (8*kappa*l7)/(p12*p16) - (40*h*l1*p3)/(p12*p16) + (8*l5*p3)/(p12*p16) + (8*l7*p3)/(p12*p16) - (4*d1)/(p4*p12*p16) + (4*d2)/(p4*p12*p16) - (4*d3)/(p4*p12*p16) + (4*d4)/(p4*p12*p16) + (8*l5*p4)/(p12*p16) - (8*l7*p4)/(p12*p16) + (16.61830524299197*p5)/(p12*p16) - (79.23661048598393*h)/(p13*p17) - (20*h*d1)/(kappa*p13*p17) + (92*h*kappa*d1)/(p13*p17) + (20*h*d2)/(kappa*p13*p17) - (92*h*kappa*d2)/(p13*p17) - (20*h*d3)/(kappa*p13*p17) + (92*h*kappa*d3)/(p13*p17) + (20*h*d4)/(kappa*p13*p17) - (92*h*kappa*d4)/(p13*p17) + (18*h*l2)/(p13*p17) - (18*h*kappa*l2)/(p13*p17) + (18*h*l3)/(p13*p17) + (18*h*kappa*l3)/(p13*p17) + (24*h*l4)/(p13*p17) + (24*h*l4)/(kappa*p13*p17) - (4*h*kappa*l4)/(p13*p17) - (46*h*l5)/(p13*p17) + (24*h*l5)/(kappa*p13*p17) + (6*h*kappa*l5)/(p13*p17) + (24*h*l6)/(p13*p17) + (24*h*l6)/(kappa*p13*p17) - (4*h*kappa*l6)/(p13*p17) - (22*h*l7)/(p13*p17) - (48*h*l7)/(kappa*p13*p17) - (2*h*kappa*l7)/(p13*p17) + (24*h*l8)/(p13*p17) - (24*h*l8)/(kappa*p13*p17) + (4*h*kappa*l8)/(p13*p17) + (60*h*ln2)/(p13*p17) + (24*h*ln2)/(kappa*p13*p17) - (4*h*kappa*ln2)/(p13*p17) - (29.333333333333332*l1*p1)/(p13*p17) - (4*h*l4)/(p3*p13*p17) + (4*h*l5)/(p3*p13*p17) - (4*h*l6)/(p3*p13*p17) - (4*h*l8)/(p3*p13*p17) - (4*h*ln2)/(p3*p13*p17) + (91.38169475700803*h*p3)/(p13*p17) - (4*h*l2*p3)/(p13*p17) - (4*h*l3*p3)/(p13*p17) - (4*h*l4*p3)/(p13*p17) - (8*h*l5*p3)/(p13*p17) - (4*h*l6*p3)/(p13*p17) - (12*h*l7*p3)/(p13*p17) - (4*h*l8*p3)/(p13*p17) - (12*h*ln2*p3)/(p13*p17) - (48*l1*p1*p3)/(p13*p17) + (4*h*d1)/(p4*p13*p17) - (4*h*d2)/(p4*p13*p17) + (4*h*d3)/(p4*p13*p17) - (4*h*d4)/(p4*p13*p17) - (4*h*l4)/(p4*p13*p17) - (4*h*l5)/(p4*p13*p17) - (4*h*l6)/(p4*p13*p17) + (8*h*l7)/(p4*p13*p17) + (4*h*l8)/(p4*p13*p17) - (4*h*ln2)/(p4*p13*p17) - (12*h*d1*p4)/(p13*p17) + (12*h*d2*p4)/(p13*p17) - (12*h*d3*p4)/(p13*p17) + (12*h*d4*p4)/(p13*p17) + (4*h*l2*p4)/(p13*p17) - (4*h*l3*p4)/(p13*p17) - (12*h*l5*p4)/(p13*p17) + (12*h*l7*p4)/(p13*p17) - (28.763389514016062*h*p5)/(p13*p17) + (2*h*l2*p5)/(p13*p17) + (2*h*l3*p5)/(p13*p17) + (18*h*l5*p5)/(p13*p17) + (18*h*l7*p5)/(p13*p17) + (4*h*ln2*p5)/(p13*p17) - (72*l1*p1*p5)/(p13*p17) - (2*h*l2*p6)/(p13*p17) + (2*h*l3*p6)/(p13*p17) + (18*h*l5*p6)/(p13*p17) - (18*h*l7*p6)/(p13*p17) + (16.61830524299197*h*p7)/(p13*p17) - (32*p1)/(p14*p18) + (28*d1*p1)/(kappa*p14*p18) - (36*kappa*d1*p1)/(p14*p18) - (28*d2*p1)/(kappa*p14*p18) + (36*kappa*d2*p1)/(p14*p18) + (28*d3*p1)/(kappa*p14*p18) - (36*kappa*d3*p1)/(p14*p18) - (28*d4*p1)/(kappa*p14*p18) + (36*kappa*d4*p1)/(p14*p18) - (9*kappa*l2*p1)/(p14*p18) + (9*kappa*l3*p1)/(p14*p18) - (24*l4*p1)/(p14*p18) - (38*l4*p1)/(kappa*p14*p18) + (130*kappa*l4*p1)/(p14*p18) + (9.333333333333334*l5*p1)/(p14*p18) - (38*l5*p1)/(kappa*p14*p18) + (123*kappa*l5*p1)/(p14*p18) - (24*l6*p1)/(p14*p18) - (38*l6*p1)/(kappa*p14*p18) + (130*kappa*l6*p1)/(p14*p18) - (14.666666666666666*l7*p1)/(p14*p18) + (76*l7*p1)/(kappa*p14*p18) - (253*kappa*l7*p1)/(p14*p18) - (24*l8*p1)/(p14*p18) + (38*l8*p1)/(kappa*p14*p18) - (130*kappa*l8*p1)/(p14*p18) - (24*ln2*p1)/(p14*p18) - (38*ln2*p1)/(kappa*p14*p18) + (130*kappa*ln2*p1)/(p14*p18) + (14.666666666666666*l1*p2)/(p14*p18) + (4*l4*p1)/(p3*p14*p18) - (4*l5*p1)/(p3*p14*p18) + (4*l6*p1)/(p3*p14*p18) + (4*l8*p1)/(p3*p14*p18) + (4*ln2*p1)/(p3*p14*p18) - (358*p1*p3)/(p14*p18) + (86*l2*p1*p3)/(p14*p18) + (86*l3*p1*p3)/(p14*p18) + (116*l4*p1*p3)/(p14*p18) - (211.33333333333334*l5*p1*p3)/(p14*p18) + (116*l6*p1*p3)/(p14*p18) - (95.33333333333333*l7*p1*p3)/(p14*p18) + (116*l8*p1*p3)/(p14*p18) + (288*ln2*p1*p3)/(p14*p18) - (173.33333333333334*l1*p2*p3)/(p14*p18) - (4*d1*p1)/(p4*p14*p18) + (4*d2*p1)/(p4*p14*p18) - (4*d3*p1)/(p4*p14*p18) + (4*d4*p1)/(p4*p14*p18) + (6*l4*p1)/(p4*p14*p18) + (6*l5*p1)/(p4*p14*p18) + (6*l6*p1)/(p4*p14*p18) - (12*l7*p1)/(p4*p14*p18) - (6*l8*p1)/(p4*p14*p18) + (6*ln2*p1)/(p4*p14*p18) + (228*d1*p1*p4)/(p14*p18) - (228*d2*p1*p4)/(p14*p18) + (228*d3*p1*p4)/(p14*p18) - (228*d4*p1*p4)/(p14*p18) - (75*l2*p1*p4)/(p14*p18) + (75*l3*p1*p4)/(p14*p18) - (18*l4*p1*p4)/(p14*p18) + (38.333333333333336*l5*p1*p4)/(p14*p18) - (18*l6*p1*p4)/(p14*p18) - (20.333333333333332*l7*p1*p4)/(p14*p18) + (18*l8*p1*p4)/(p14*p18) - (18*ln2*p1*p4)/(p14*p18) + (397.3333333333333*p1*p5)/(p14*p18) - (12*l2*p1*p5)/(p14*p18) - (12*l3*p1*p5)/(p14*p18) - (16*l4*p1*p5)/(p14*p18) + (16*l5*p1*p5)/(p14*p18) - (16*l6*p1*p5)/(p14*p18) - (16*l8*p1*p5)/(p14*p18) - (40*ln2*p1*p5)/(p14*p18) - (156*l1*p2*p5)/(p14*p18) - (24*d1*p1*p6)/(p14*p18) + (24*d2*p1*p6)/(p14*p18) - (24*d3*p1*p6)/(p14*p18) + (24*d4*p1*p6)/(p14*p18) + (9*l2*p1*p6)/(p14*p18) - (9*l3*p1*p6)/(p14*p18) + (1.6666666666666667*l5*p1*p6)/(p14*p18) - (1.6666666666666667*l7*p1*p6)/(p14*p18) - (102.90847378504017*p1*p7)/(p14*p18) + (6*l2*p1*p7)/(p14*p18) + (6*l3*p1*p7)/(p14*p18) + (30*l5*p1*p7)/(p14*p18) + (30*l7*p1*p7)/(p14*p18) + (12*ln2*p1*p7)/(p14*p18) - (112*l1*p2*p7)/(p14*p18) - (5*l2*p1*p8)/(p14*p18) + (5*l3*p1*p8)/(p14*p18) + (29*l5*p1*p8)/(p14*p18) - (29*l7*p1*p8)/(p14*p18) + (16.61830524299197*p1*p9)/(p14*p18) + (12*p1*p3*Pi2)/(p14*p18) - (4*p1*p5*Pi2)/(p14*p18) - (37.618305242991966*p2)/(p15*p19) - (32*d1*p2)/(kappa*p15*p19) + (112*kappa*d1*p2)/(p15*p19) + (32*d2*p2)/(kappa*p15*p19) - (112*kappa*d2*p2)/(p15*p19) - (32*d3*p2)/(kappa*p15*p19) + (112*kappa*d3*p2)/(p15*p19) + (32*d4*p2)/(kappa*p15*p19) - (112*kappa*d4*p2)/(p15*p19) + (9*l2*p2)/(p15*p19) - (7.5*kappa*l2*p2)/(p15*p19) + (9*l3*p2)/(p15*p19) + (7.5*kappa*l3*p2)/(p15*p19) + (30.666666666666668*l4*p2)/(p15*p19) + (56*l4*p2)/(kappa*p15*p19) - (145.33333333333334*kappa*l4*p2)/(p15*p19) - (32.333333333333336*l5*p2)/(p15*p19) + (56*l5*p2)/(kappa*p15*p19) - (137.83333333333334*kappa*l5*p2)/(p15*p19) + (30.666666666666668*l6*p2)/(p15*p19) + (56*l6*p2)/(kappa*p15*p19) - (145.33333333333334*kappa*l6*p2)/(p15*p19) - (1.6666666666666667*l7*p2)/(p15*p19) - (112*l7*p2)/(kappa*p15*p19) + (283.1666666666667*kappa*l7*p2)/(p15*p19) + (30.666666666666668*l8*p2)/(p15*p19) - (56*l8*p2)/(kappa*p15*p19) + (145.33333333333334*kappa*l8*p2)/(p15*p19) + (48.666666666666664*ln2*p2)/(p15*p19) + (56*ln2*p2)/(kappa*p15*p19) - (145.33333333333334*kappa*ln2*p2)/(p15*p19) - (4*l4*p2)/(p3*p15*p19) + (4*l5*p2)/(p3*p15*p19) - (4*l6*p2)/(p3*p15*p19) - (4*l8*p2)/(p3*p15*p19) - (4*ln2*p2)/(p3*p15*p19) - (166.9516385763253*p2*p3)/(p15*p19) + (19.666666666666668*l2*p2*p3)/(p15*p19) + (19.666666666666668*l3*p2*p3)/(p15*p19) - (52*l4*p2*p3)/(p15*p19) - (61.666666666666664*l5*p2*p3)/(p15*p19) - (52*l6*p2*p3)/(p15*p19) - (113.66666666666667*l7*p2*p3)/(p15*p19) - (52*l8*p2*p3)/(p15*p19) - (12.666666666666666*ln2*p2*p3)/(p15*p19) + (4*d1*p2)/(p4*p15*p19) - (4*d2*p2)/(p4*p15*p19) + (4*d3*p2)/(p4*p15*p19) - (4*d4*p2)/(p4*p15*p19) - (7.333333333333333*l4*p2)/(p4*p15*p19) - (7.333333333333333*l5*p2)/(p4*p15*p19) - (7.333333333333333*l6*p2)/(p4*p15*p19) + (14.666666666666666*l7*p2)/(p4*p15*p19) + (7.333333333333333*l8*p2)/(p4*p15*p19) - (7.333333333333333*ln2*p2)/(p4*p15*p19) + (8*d1*p2*p4)/(p15*p19) - (8*d2*p2*p4)/(p15*p19) + (8*d3*p2*p4)/(p15*p19) - (8*d4*p2*p4)/(p15*p19) - (69*l2*p2*p4)/(p15*p19) + (69*l3*p2*p4)/(p15*p19) + (424*l4*p2*p4)/(p15*p19) + (402.3333333333333*l5*p2*p4)/(p15*p19) + (424*l6*p2*p4)/(p15*p19) - (826.3333333333334*l7*p2*p4)/(p15*p19) - (424*l8*p2*p4)/(p15*p19) + (424*ln2*p2*p4)/(p15*p19) - (665.6666666666666*p2*p5)/(p15*p19) + (257.6666666666667*l2*p2*p5)/(p15*p19) + (257.6666666666667*l3*p2*p5)/(p15*p19) + (342.6666666666667*l4*p2*p5)/(p15*p19) - (591.6666666666666*l5*p2*p5)/(p15*p19) + (342.6666666666667*l6*p2*p5)/(p15*p19) - (249*l7*p2*p5)/(p15*p19) + (342.6666666666667*l8*p2*p5)/(p15*p19) + (858*ln2*p2*p5)/(p15*p19) + (460*d1*p2*p6)/(p15*p19) - (460*d2*p2*p6)/(p15*p19) + (460*d3*p2*p6)/(p15*p19) - (460*d4*p2*p6)/(p15*p19) - (202.66666666666666*l2*p2*p6)/(p15*p19) + (202.66666666666666*l3*p2*p6)/(p15*p19) - (50*l4*p2*p6)/(p15*p19) + (152.66666666666666*l5*p2*p6)/(p15*p19) - (50*l6*p2*p6)/(p15*p19) - (102.66666666666667*l7*p2*p6)/(p15*p19) + (50*l8*p2*p6)/(p15*p19) - (50*ln2*p2*p6)/(p15*p19) + (761.5595505545382*p2*p7)/(p15*p19) - (21*l2*p2*p7)/(p15*p19) - (21*l3*p2*p7)/(p15*p19) - (40*l4*p2*p7)/(p15*p19) + (83*l5*p2*p7)/(p15*p19) - (40*l6*p2*p7)/(p15*p19) + (43*l7*p2*p7)/(p15*p19) - (40*l8*p2*p7)/(p15*p19) - (82*ln2*p2*p7)/(p15*p19) - (40*d1*p2*p8)/(p15*p19) + (40*d2*p2*p8)/(p15*p19) - (40*d3*p2*p8)/(p15*p19) + (40*d4*p2*p8)/(p15*p19) + (10.333333333333334*l2*p2*p8)/(p15*p19) - (10.333333333333334*l3*p2*p8)/(p15*p19) + (48.333333333333336*l5*p2*p8)/(p15*p19) - (48.333333333333336*l7*p2*p8)/(p15*p19) - (105.33333333333333*p2*p9)/(p15*p19) + (12*l2*p2*p9)/(p15*p19) + (12*l3*p2*p9)/(p15*p19) + (44*l5*p2*p9)/(p15*p19) + (44*l7*p2*p9)/(p15*p19) + (24*ln2*p2*p9)/(p15*p19) - (8.5*l2*p2*p10)/(p15*p19) + (8.5*l3*p2*p10)/(p15*p19) + (40.5*l5*p2*p10)/(p15*p19) - (40.5*l7*p2*p10)/(p15*p19) + (16.61830524299197*p2*p11)/(p15*p19) + (32*p2*p5*Pi2)/(p15*p19) - (12*p2*p9*Pi2)/(p15*p19);
        }
      else
        {
          // X1
          const double ln2 = log(2.);
          const double h = 1 - y;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa;
          const double p5 = kappa * kappa * kappa * kappa;
          const double p6 = pow(kappa, 5);
          const double p7 = pow(kappa, 6);
          const double p8 = pow(kappa, 7);
          const double p9 = pow(kappa, 8);
          const double p10 = pow(kappa, 9);
          const double p11 = pow(kappa, 10);
          const double p12 = ln2 * ln2;
          const double p13 = pow(-1 + kappa, 2);
          const double p14 = pow(-1 + kappa, 3);
          const double p15 = pow(-1 + kappa, 4);
          const double p16 = pow(-1 + kappa, 5);
          const double p17 = pow(1 + kappa, 2);
          const double p18 = pow(1 + kappa, 3);
          const double p19 = pow(1 + kappa, 4);
          const double p20 = pow(1 + kappa, 5);
          const double l1 = log(h);
          const double l2 = log(1 + 2/(-1 - kappa));
          const double l3 = log(1 - 2/(1 - kappa));
          const double l4 = log(1 + 0.5*(-1 + kappa));
          const double l5 = log(-1 + kappa);
          const double l6 = log(kappa);
          const double l7 = log(1 + kappa);
          const double l8 = log(1 - 2/(1 + kappa));
          const double d1 = dilog(-2/(-1 - kappa));
          const double d2 = dilog(2/(1 - kappa));
          const double d3 = dilog(0.5*(1 - kappa));
          const double d4 = dilog((-1 - kappa)/(-1 + kappa));
          const double d5 = dilog((0.5*(-1 + kappa))/kappa);
          const double d6 = dilog((1 - kappa)/(1 + kappa));
          const double d7 = dilog((0.5*(1 + kappa))/kappa);
          const double l5p2 = l5 * l5;
          const double l6p2 = l6 * l6;
          const double l7p2 = l7 * l7;
          const double l8p2 = l8 * l8;
          return (8*l1)/(1 + kappa) + (4*h*l1)/((-1 + kappa)*p17) - (4*h*kappa*l1)/((-1 + kappa)*p17) + (16*h*l1*p3)/((-1 + kappa)*p17) + 33.38873868471302/(p13*p17) + 10.937250312563588/(kappa*p13*p17) - (15.45883270820616*kappa)/(p13*p17) - (36*d1)/(p13*p17) - (9*d2)/(p13*p17) - (9*d3)/(p13*p17) + (4*d4)/(kappa*p13*p17) + (8*kappa*d4)/(p13*p17) - (20*d5)/(kappa*p13*p17) + (12*kappa*d5)/(p13*p17) + (4*d6)/(kappa*p13*p17) + (8*kappa*d6)/(p13*p17) + (28*d7)/(kappa*p13*p17) + (4*kappa*d7)/(p13*p17) + (10.666666666666666*l5)/(p13*p17) + (6.333333333333333*l5)/(kappa*p13*p17) - (26*kappa*l5)/(p13*p17) + (6.666666666666667*l6)/(kappa*p13*p17) + (13.333333333333334*kappa*l6)/(p13*p17) - (32*l5*l6)/(p13*p17) + (28*l5*l6)/(kappa*p13*p17) + (4*kappa*l5*l6)/(p13*p17) - (18.666666666666668*l7)/(p13*p17) - (13*l7)/(kappa*p13*p17) + (20.666666666666668*kappa*l7)/(p13*p17) + (2.3125*l5*l7)/(p13*p17) + (5.3125*l5*l7)/(kappa*p13*p17) + (40.375*kappa*l5*l7)/(p13*p17) + (32*l6*l7)/(p13*p17) - (20*l6*l7)/(kappa*p13*p17) + (12*kappa*l6*l7)/(p13*p17) + (6.666666666666667*ln2)/(kappa*p13*p17) + (13.333333333333334*kappa*ln2)/(p13*p17) - (59*l5*ln2)/(p13*p17) + (28*l5*ln2)/(kappa*p13*p17) + (4*kappa*l5*ln2)/(p13*p17) - (8*l6*ln2)/(kappa*p13*p17) - (16*kappa*l6*ln2)/(p13*p17) + (68*l7*ln2)/(p13*p17) - (20*l7*ln2)/(kappa*p13*p17) + (12*kappa*l7*ln2)/(p13*p17) - 8/(p3*p13*p17) - (8*l5)/(p3*p13*p17) + (8*l7)/(p3*p13*p17) - (45.55555555555556*p3)/(p13*p17) + (8*d1*p3)/(p13*p17) + (2*d2*p3)/(p13*p17) + (2*d3*p3)/(p13*p17) + (10.666666666666666*l5*p3)/(p13*p17) - (32*l5*l6*p3)/(p13*p17) - (2.6666666666666665*l7*p3)/(p13*p17) - (0.625*l5*l7*p3)/(p13*p17) + (32*l6*l7*p3)/(p13*p17) - (26*l5*ln2*p3)/(p13*p17) + (24*l7*ln2*p3)/(p13*p17) + (4*d5)/(p4*p13*p17) - (4*d7)/(p4*p13*p17) + (4*l5)/(p4*p13*p17) - (4*l5*l6)/(p4*p13*p17) - (4*l7)/(p4*p13*p17) + (4*l6*l7)/(p4*p13*p17) - (4*l5*ln2)/(p4*p13*p17) + (4*l7*ln2)/(p4*p13*p17) + (17.15947253478581*p4)/(p13*p17) + (4*d4*p4)/(p13*p17) + (4*d5*p4)/(p13*p17) + (4*d6*p4)/(p13*p17) + (4*d7*p4)/(p13*p17) + (2.3333333333333335*l5*p4)/(p13*p17) + (6.666666666666667*l6*p4)/(p13*p17) + (4*l5*l6*p4)/(p13*p17) - (17*l7*p4)/(p13*p17) + (4.3125*l5*l7*p4)/(p13*p17) + (4*l6*l7*p4)/(p13*p17) + (6.666666666666667*ln2*p4)/(p13*p17) + (4*l5*ln2*p4)/(p13*p17) - (8*l6*ln2*p4)/(p13*p17) + (4*l7*ln2*p4)/(p13*p17) + (10.818794865395747*p5)/(p13*p17) - (4*d1*p5)/(p13*p17) - (d2*p5)/(p13*p17) - (d3*p5)/(p13*p17) + (0.3125*l5*l7*p5)/(p13*p17) - (3*l5*ln2*p5)/(p13*p17) + (4*l7*ln2*p5)/(p13*p17) + (28.34375*l5p2)/(p13*p17) - (16.65625*l5p2)/(kappa*p13*p17) - (22.1875*kappa*l5p2)/(p13*p17) + (13.3125*p3*l5p2)/(p13*p17) + (2*l5p2)/(p4*p13*p17) - (4.15625*p4*l5p2)/(p13*p17) + (1.34375*p5*l5p2)/(p13*p17) - (4*l6p2)/(kappa*p13*p17) - (8*kappa*l6p2)/(p13*p17) - (4*p4*l6p2)/(p13*p17) - (35.15625*l7p2)/(p13*p17) + (7.34375*l7p2)/(kappa*p13*p17) - (26.1875*kappa*l7p2)/(p13*p17) - (11.6875*p3*l7p2)/(p13*p17) - (2*l7p2)/(p4*p13*p17) - (4.15625*p4*l7p2)/(p13*p17) - (2.15625*p5*l7p2)/(p13*p17) + (1.15625*l8p2)/(p13*p17) + (0.65625*l8p2)/(kappa*p13*p17) + (0.1875*kappa*l8p2)/(p13*p17) - (0.3125*p3*l8p2)/(p13*p17) + (0.15625*p4*l8p2)/(p13*p17) + (0.15625*p5*l8p2)/(p13*p17) - (4.5*p12)/(p13*p17) - (4*p12)/(kappa*p13*p17) - (8*kappa*p12)/(p13*p17) + (p3*p12)/(p13*p17) - (4*p4*p12)/(p13*p17) - (0.5*p5*p12)/(p13*p17) + (p3*Pi2)/(p13*p17) + (14.666666666666666*l1*p1)/(p13*p18) - (1.3333333333333333*kappa*l1*p1)/(p13*p18) + (22.666666666666668*l1*p1*p3)/(p13*p18) - (12*l1*p1*p4)/(p13*p18) + (24*l1*p1*p5)/(p13*p18) - (16.436026256554136*h)/(p14*p18) + (3.3333333333333335*h)/(kappa*p14*p18) - (102.66666666666667*h*kappa)/(p14*p18) - (18*h*d1)/(p14*p18) - (4.5*h*d2)/(p14*p18) - (4.5*h*d3)/(p14*p18) + (24*h*kappa*d4)/(p14*p18) + (20*h*d5)/(kappa*p14*p18) - (68*h*kappa*d5)/(p14*p18) + (24*h*kappa*d6)/(p14*p18) - (20*h*d7)/(kappa*p14*p18) + (116*h*kappa*d7)/(p14*p18) + (18*h*l2)/(p14*p18) - (36*h*kappa*l2)/(p14*p18) - (13.5*h*l3)/(p14*p18) - (9*h*kappa*l3)/(p14*p18) + (13.5*h*l4)/(p14*p18) + (9*h*kappa*l4)/(p14*p18) - (48.541666666666664*h*l5)/(p14*p18) + (41.3125*h*l5)/(kappa*p14*p18) - (44.979166666666664*h*kappa*l5)/(p14*p18) + (104*h*kappa*l6)/(p14*p18) - (20*h*l5*l6)/(kappa*p14*p18) + (116*h*kappa*l5*l6)/(p14*p18) + (67.04166666666667*h*l7)/(p14*p18) - (41.3125*h*l7)/(kappa*p14*p18) - (96.02083333333333*h*kappa*l7)/(p14*p18) - (15.09375*h*l5*l7)/(p14*p18) + (0.15625*h*l5*l7)/(kappa*p14*p18) + (61.40625*h*kappa*l5*l7)/(p14*p18) + (20*h*l6*l7)/(kappa*p14*p18) - (68*h*kappa*l6*l7)/(p14*p18) - (3.625*h*l8)/(p14*p18) - (1.3125*h*l8)/(kappa*p14*p18) - (2.6875*h*kappa*l8)/(p14*p18) - (22.5*h*ln2)/(p14*p18) + (149*h*kappa*ln2)/(p14*p18) - (13.5*h*l5*ln2)/(p14*p18) - (20*h*l5*ln2)/(kappa*p14*p18) + (116*h*kappa*l5*ln2)/(p14*p18) - (48*h*kappa*l6*ln2)/(p14*p18) + (18*h*l7*ln2)/(p14*p18) + (20*h*l7*ln2)/(kappa*p14*p18) - (68*h*kappa*l7*ln2)/(p14*p18) + (8*h)/(p3*p14*p18) + (101.43787355186956*h*p3)/(p14*p18) - (114*h*d1*p3)/(p14*p18) - (28.5*h*d2*p3)/(p14*p18) - (28.5*h*d3*p3)/(p14*p18) + (14*h*l2*p3)/(p14*p18) + (7.5*h*l3*p3)/(p14*p18) - (7.5*h*l4*p3)/(p14*p18) + (86.58333333333333*h*l5*p3)/(p14*p18) - (192*h*l5*l6*p3)/(p14*p18) - (103.08333333333333*h*l7*p3)/(p14*p18) + (39.65625*h*l5*l7*p3)/(p14*p18) + (192*h*l6*l7*p3)/(p14*p18) + (0.25*h*l8*p3)/(p14*p18) + (0.5*h*ln2*p3)/(p14*p18) - (277.5*h*l5*ln2*p3)/(p14*p18) + (306*h*l7*ln2*p3)/(p14*p18) - (4*h*d5)/(p4*p14*p18) + (4*h*d7)/(p4*p14*p18) - (4*h*l5)/(p4*p14*p18) + (4*h*l5*l6)/(p4*p14*p18) + (4*h*l7)/(p4*p14*p18) - (4*h*l6*l7)/(p4*p14*p18) + (4*h*l5*ln2)/(p4*p14*p18) - (4*h*l7*ln2)/(p4*p14*p18) + (28.609113611619804*h*p4)/(p14*p18) + (32*h*d4*p4)/(p14*p18) + (44*h*d5*p4)/(p14*p18) + (32*h*d6*p4)/(p14*p18) + (20*h*d7*p4)/(p14*p18) + (8*h*l2*p4)/(p14*p18) + (2*h*l3*p4)/(p14*p18) - (2*h*l4*p4)/(p14*p18) - (55.645833333333336*h*l5*p4)/(p14*p18) - (10.666666666666666*h*l6*p4)/(p14*p18) + (20*h*l5*l6*p4)/(p14*p18) + (84.3125*h*l7*p4)/(p14*p18) + (129.71875*h*l5*l7*p4)/(p14*p18) + (44*h*l6*l7*p4)/(p14*p18) + (0.3125*h*l8*p4)/(p14*p18) - (20.666666666666668*h*ln2*p4)/(p14*p18) + (20*h*l5*ln2*p4)/(p14*p18) - (64*h*l6*ln2*p4)/(p14*p18) + (44*h*l7*ln2*p4)/(p14*p18) - (102.98913370009079*h*p5)/(p14*p18) + (10*h*d1*p5)/(p14*p18) + (2.5*h*d2*p5)/(p14*p18) + (2.5*h*d3*p5)/(p14*p18) - (2*h*l2*p5)/(p14*p18) - (2.5*h*l3*p5)/(p14*p18) + (2.5*h*l4*p5)/(p14*p18) + (12.791666666666666*h*l5*p5)/(p14*p18) - (64*h*l5*l6*p5)/(p14*p18) + (8.708333333333334*h*l7*p5)/(p14*p18) - (17.03125*h*l5*l7*p5)/(p14*p18) + (64*h*l6*l7*p5)/(p14*p18) - (0.625*h*l8*p5)/(p14*p18) - (1.5*h*ln2*p5)/(p14*p18) - (56.5*h*l5*ln2*p5)/(p14*p18) + (54*h*l7*ln2*p5)/(p14*p18) + (42.31894506957162*h*p6)/(p14*p18) + (8*h*d4*p6)/(p14*p18) + (8*h*d5*p6)/(p14*p18) + (8*h*d6*p6)/(p14*p18) + (8*h*d7*p6)/(p14*p18) - (4*h*l2*p6)/(p14*p18) - (h*l3*p6)/(p14*p18) + (h*l4*p6)/(p14*p18) + (5.979166666666667*h*l5*p6)/(p14*p18) + (13.333333333333334*h*l6*p6)/(p14*p18) + (8*h*l5*l6*p6)/(p14*p18) - (40.3125*h*l7*p6)/(p14*p18) + (8.71875*h*l5*l7*p6)/(p14*p18) + (8*h*l6*l7*p6)/(p14*p18) - (0.3125*h*l8*p6)/(p14*p18) + (18.333333333333332*h*ln2*p6)/(p14*p18) + (8*h*l5*ln2*p6)/(p14*p18) - (16*h*l6*ln2*p6)/(p14*p18) + (8*h*l7*ln2*p6)/(p14*p18) + (12.073615987345633*h*p7)/(p14*p18) - (6*h*d1*p7)/(p14*p18) - (1.5*h*d2*p7)/(p14*p18) - (1.5*h*d3*p7)/(p14*p18) + (2*h*l2*p7)/(p14*p18) + (0.5*h*l3*p7)/(p14*p18) - (0.5*h*l4*p7)/(p14*p18) - (1.5*h*l5*p7)/(p14*p18) + (2*h*l7*p7)/(p14*p18) + (0.46875*h*l5*l7*p7)/(p14*p18) - (0.5*h*ln2*p7)/(p14*p18) - (4.5*h*l5*ln2*p7)/(p14*p18) + (6*h*l7*ln2*p7)/(p14*p18) + (14.296875*h*l5p2)/(p14*p18) + (9.921875*h*l5p2)/(kappa*p14*p18) - (88.703125*h*kappa*l5p2)/(p14*p18) + (118.921875*h*p3*l5p2)/(p14*p18) - (2*h*l5p2)/(p4*p14*p18) - (74.859375*h*p4*l5p2)/(p14*p18) + (36.765625*h*p5*l5p2)/(p14*p18) - (8.359375*h*p6*l5p2)/(p14*p18) + (2.015625*h*p7*l5p2)/(p14*p18) - (24*h*kappa*l6p2)/(p14*p18) - (32*h*p4*l6p2)/(p14*p18) - (8*h*p6*l6p2)/(p14*p18) - (1.453125*h*l7p2)/(p14*p18) - (10.078125*h*l7p2)/(kappa*p14*p18) + (3.296875*h*kappa*l7p2)/(p14*p18) - (172.828125*h*p3*l7p2)/(p14*p18) + (2*h*l7p2)/(p4*p14*p18) - (86.859375*h*p4*l7p2)/(p14*p18) - (18.484375*h*p5*l7p2)/(p14*p18) - (8.359375*h*p6*l7p2)/(p14*p18) - (3.234375*h*p7*l7p2)/(p14*p18) + (0.453125*h*l8p2)/(p14*p18) + (0.078125*h*l8p2)/(kappa*p14*p18) + (2.703125*h*kappa*l8p2)/(p14*p18) + (3.828125*h*p3*l8p2)/(p14*p18) + (0.859375*h*p4*l8p2)/(p14*p18) - (0.515625*h*p5*l8p2)/(p14*p18) + (0.359375*h*p6*l8p2)/(p14*p18) + (0.234375*h*p7*l8p2)/(p14*p18) - (2.25*h*p12)/(p14*p18) - (24*h*kappa*p12)/(p14*p18) - (14.25*h*p3*p12)/(p14*p18) - (32*h*p4*p12)/(p14*p18) + (1.25*h*p5*p12)/(p14*p18) - (8*h*p6*p12)/(p14*p18) - (0.75*h*p7*p12)/(p14*p18) + (8*h*kappa*Pi2)/(p14*p18) - (7.333333333333333*l1*p2)/(p14*p19) - (7.333333333333333*kappa*l1*p2)/(p14*p19) + (79.33333333333333*l1*p2*p3)/(p14*p19) - (11.333333333333334*l1*p2*p4)/(p14*p19) + (66.66666666666667*l1*p2*p5)/(p14*p19) - (24*l1*p2*p6)/(p14*p19) + (32*l1*p2*p7)/(p14*p19) + (42.63338063684634*p1)/(p15*p19) + (2.3333333333333335*p1)/(kappa*p15*p19) + (7.333333333333333*kappa*p1)/(p15*p19) - (15*d1*p1)/(p15*p19) - (3.75*d2*p1)/(p15*p19) - (3.75*d3*p1)/(p15*p19) + (12*kappa*d4*p1)/(p15*p19) - (28*d5*p1)/(kappa*p15*p19) + (48*kappa*d5*p1)/(p15*p19) + (12*kappa*d6*p1)/(p15*p19) + (28*d7*p1)/(kappa*p15*p19) - (24*kappa*d7*p1)/(p15*p19) + (4.5*l2*p1)/(p15*p19) - (18*kappa*l2*p1)/(p15*p19) + (1.125*l3*p1)/(p15*p19) - (4.5*kappa*l3*p1)/(p15*p19) - (1.125*l4*p1)/(p15*p19) + (4.5*kappa*l4*p1)/(p15*p19) - (4.135416666666667*l5*p1)/(p15*p19) - (22.5*l5*p1)/(kappa*p15*p19) + (133.59375*kappa*l5*p1)/(p15*p19) + (52*kappa*l6*p1)/(p15*p19) + (28*l5*l6*p1)/(kappa*p15*p19) - (24*kappa*l5*l6*p1)/(p15*p19) - (9.40625*l7*p1)/(p15*p19) + (22.5*l7*p1)/(kappa*p15*p19) - (192.09375*kappa*l7*p1)/(p15*p19) + (1.171875*l5*l7*p1)/(p15*p19) + (0.296875*l5*l7*p1)/(kappa*p15*p19) + (14.6875*kappa*l5*l7*p1)/(p15*p19) - (28*l6*l7*p1)/(kappa*p15*p19) + (48*kappa*l6*l7*p1)/(p15*p19) + (0.09375*l8*p1)/(p15*p19) + (0.5*l8*p1)/(kappa*p15*p19) - (8.09375*kappa*l8*p1)/(p15*p19) - (1.125*ln2*p1)/(p15*p19) + (74.5*kappa*ln2*p1)/(p15*p19) - (11.25*l5*ln2*p1)/(p15*p19) + (28*l5*ln2*p1)/(kappa*p15*p19) - (24*kappa*l5*ln2*p1)/(p15*p19) - (24*kappa*l6*ln2*p1)/(p15*p19) + (15*l7*ln2*p1)/(p15*p19) - (28*l7*ln2*p1)/(kappa*p15*p19) + (48*kappa*l7*ln2*p1)/(p15*p19) - (8*p1)/(p3*p15*p19) + (7.089078102940931*p1*p3)/(p15*p19) - (108*d1*p1*p3)/(p15*p19) - (27*d2*p1*p3)/(p15*p19) - (27*d3*p1*p3)/(p15*p19) + (94*l2*p1*p3)/(p15*p19) - (62.5*l3*p1*p3)/(p15*p19) + (62.5*l4*p1*p3)/(p15*p19) - (125.67708333333333*l5*p1*p3)/(p15*p19) - (96*l5*l6*p1*p3)/(p15*p19) + (225.84375*l7*p1*p3)/(p15*p19) - (42.3125*l5*l7*p1*p3)/(p15*p19) + (96*l6*l7*p1*p3)/(p15*p19) - (18.15625*l8*p1*p3)/(p15*p19) - (109.5*ln2*p1*p3)/(p15*p19) - (177*l5*ln2*p1*p3)/(p15*p19) + (204*l7*ln2*p1*p3)/(p15*p19) + (4*d5*p1)/(p4*p15*p19) - (4*d7*p1)/(p4*p15*p19) + (4*l5*p1)/(p4*p15*p19) - (4*l5*l6*p1)/(p4*p15*p19) - (4*l7*p1)/(p4*p15*p19) + (4*l6*l7*p1)/(p4*p15*p19) - (4*l5*ln2*p1)/(p4*p15*p19) + (4*l7*ln2*p1)/(p4*p15*p19) - (456.22222222222223*p1*p4)/(p15*p19) + (84*d4*p1*p4)/(p15*p19) - (144*d5*p1*p4)/(p15*p19) + (84*d6*p1*p4)/(p15*p19) + (312*d7*p1*p4)/(p15*p19) - (150*l2*p1*p4)/(p15*p19) - (37.5*l3*p1*p4)/(p15*p19) + (37.5*l4*p1*p4)/(p15*p19) - (212.73958333333334*l5*p1*p4)/(p15*p19) + (332*l6*p1*p4)/(p15*p19) + (312*l5*l6*p1*p4)/(p15*p19) - (288.09375*l7*p1*p4)/(p15*p19) + (290.90625*l5*l7*p1*p4)/(p15*p19) - (144*l6*l7*p1*p4)/(p15*p19) - (12.09375*l8*p1*p4)/(p15*p19) + (519.5*ln2*p1*p4)/(p15*p19) + (312*l5*ln2*p1*p4)/(p15*p19) - (168*l6*ln2*p1*p4)/(p15*p19) - (144*l7*ln2*p1*p4)/(p15*p19) + (163.79938259602278*p1*p5)/(p15*p19) - (258*d1*p1*p5)/(p15*p19) - (64.5*d2*p1*p5)/(p15*p19) - (64.5*d3*p1*p5)/(p15*p19) + (59*l2*p1*p5)/(p15*p19) + (26.75*l3*p1*p5)/(p15*p19) - (26.75*l4*p1*p5)/(p15*p19) + (269.71875*l5*p1*p5)/(p15*p19) - (576*l5*l6*p1*p5)/(p15*p19) - (278.96875*l7*p1*p5)/(p15*p19) + (113.65625*l5*l7*p1*p5)/(p15*p19) + (576*l6*l7*p1*p5)/(p15*p19) + (0.03125*l8*p1*p5)/(p15*p19) - (2.75*ln2*p1*p5)/(p15*p19) - (769.5*l5*ln2*p1*p5)/(p15*p19) + (834*l7*ln2*p1*p5)/(p15*p19) - (66.44444444444444*p1*p6)/(p15*p19) + (84*d4*p1*p6)/(p15*p19) + (108*d5*p1*p6)/(p15*p19) + (84*d6*p1*p6)/(p15*p19) + (60*d7*p1*p6)/(p15*p19) + (18*l2*p1*p6)/(p15*p19) + (4.5*l3*p1*p6)/(p15*p19) - (4.5*l4*p1*p6)/(p15*p19) - (92.63541666666667*l5*p1*p6)/(p15*p19) - (84*l6*p1*p6)/(p15*p19) + (60*l5*l6*p1*p6)/(p15*p19) + (188.46875*l7*p1*p6)/(p15*p19) + (280.9375*l5*l7*p1*p6)/(p15*p19) + (108*l6*l7*p1*p6)/(p15*p19) + (0.46875*l8*p1*p6)/(p15*p19) - (106.5*ln2*p1*p6)/(p15*p19) + (60*l5*ln2*p1*p6)/(p15*p19) - (168*l6*ln2*p1*p6)/(p15*p19) + (108*l7*ln2*p1*p6)/(p15*p19) - (211.96387913641985*p1*p7)/(p15*p19) + (4*d1*p1*p7)/(p15*p19) + (d2*p1*p7)/(p15*p19) + (d3*p1*p7)/(p15*p19) - (2*l2*p1*p7)/(p15*p19) - (6.5*l3*p1*p7)/(p15*p19) + (6.5*l4*p1*p7)/(p15*p19) + (3.46875*l5*p1*p7)/(p15*p19) - (96*l5*l6*p1*p7)/(p15*p19) + (38.03125*l7*p1*p7)/(p15*p19) - (49.0625*l5*l7*p1*p7)/(p15*p19) + (96*l6*l7*p1*p7)/(p15*p19) - (1.96875*l8*p1*p7)/(p15*p19) - (5.5*ln2*p1*p7)/(p15*p19) - (93*l5*ln2*p1*p7)/(p15*p19) + (92*l7*ln2*p1*p7)/(p15*p19) + (33*p1*p8)/(p15*p19) + (12*d4*p1*p8)/(p15*p19) + (12*d5*p1*p8)/(p15*p19) + (12*d6*p1*p8)/(p15*p19) + (12*d7*p1*p8)/(p15*p19) - (10*l2*p1*p8)/(p15*p19) - (2.5*l3*p1*p8)/(p15*p19) + (2.5*l4*p1*p8)/(p15*p19) + (10.28125*l5*p1*p8)/(p15*p19) + (20*l6*p1*p8)/(p15*p19) + (12*l5*l6*p1*p8)/(p15*p19) - (66.78125*l7*p1*p8)/(p15*p19) + (13.171875*l5*l7*p1*p8)/(p15*p19) + (12*l6*l7*p1*p8)/(p15*p19) - (0.78125*l8*p1*p8)/(p15*p19) + (32.5*ln2*p1*p8)/(p15*p19) + (12*l5*ln2*p1*p8)/(p15*p19) - (24*l6*ln2*p1*p8)/(p15*p19) + (12*l7*ln2*p1*p8)/(p15*p19) + (12.701026548320574*p1*p9)/(p15*p19) - (7*d1*p1*p9)/(p15*p19) - (1.75*d2*p1*p9)/(p15*p19) - (1.75*d3*p1*p9)/(p15*p19) + (4.5*l2*p1*p9)/(p15*p19) + (1.125*l3*p1*p9)/(p15*p19) - (1.125*l4*p1*p9)/(p15*p19) - (3.375*l5*p1*p9)/(p15*p19) + (4.5*l7*p1*p9)/(p15*p19) + (0.546875*l5*l7*p1*p9)/(p15*p19) - (1.125*ln2*p1*p9)/(p15*p19) - (5.25*l5*ln2*p1*p9)/(p15*p19) + (7*l7*ln2*p1*p9)/(p15*p19) + (5.0390625*p1*l5p2)/(p15*p19) - (14.1484375*p1*l5p2)/(kappa*p15*p19) + (4.65625*kappa*p1*l5p2)/(p15*p19) + (109.65625*p1*p3*l5p2)/(p15*p19) + (2*p1*l5p2)/(p4*p15*p19) - (301.453125*p1*p4*l5p2)/(p15*p19) + (327.921875*p1*p5*l5p2)/(p15*p19) - (170.46875*p1*p6*l5p2)/(p15*p19) + (71.03125*p1*p7*l5p2)/(p15*p19) - (12.5859375*p1*p8*l5p2)/(p15*p19) + (2.3515625*p1*p9*l5p2)/(p15*p19) - (12*kappa*p1*l6p2)/(p15*p19) - (84*p1*p4*l6p2)/(p15*p19) - (84*p1*p6*l6p2)/(p15*p19) - (12*p1*p8*l6p2)/(p15*p19) - (8.0859375*p1*l7p2)/(p15*p19) + (13.8515625*p1*l7p2)/(kappa*p15*p19) - (31.34375*kappa*p1*l7p2)/(p15*p19) - (80.84375*p1*p3*l7p2)/(p15*p19) - (2*p1*l7p2)/(p4*p15*p19) - (73.453125*p1*p4*l7p2)/(p15*p19) - (473.828125*p1*p5*l7p2)/(p15*p19) - (194.46875*p1*p6*l7p2)/(p15*p19) - (21.46875*p1*p7*l7p2)/(p15*p19) - (12.5859375*p1*p8*l7p2)/(p15*p19) - (3.7734375*p1*p9*l7p2)/(p15*p19) + (0.5859375*p1*l8p2)/(p15*p19) + (0.1484375*p1*l8p2)/(kappa*p15*p19) + (1.34375*kappa*p1*l8p2)/(p15*p19) + (2.84375*p1*p3*l8p2)/(p15*p19) + (7.453125*p1*p4*l8p2)/(p15*p19) + (8.828125*p1*p5*l8p2)/(p15*p19) + (2.46875*p1*p6*l8p2)/(p15*p19) - (0.53125*p1*p7*l8p2)/(p15*p19) + (0.5859375*p1*p8*l8p2)/(p15*p19) + (0.2734375*p1*p9*l8p2)/(p15*p19) - (1.875*p1*p12)/(p15*p19) - (12*kappa*p1*p12)/(p15*p19) - (13.5*p1*p3*p12)/(p15*p19) - (84*p1*p4*p12)/(p15*p19) - (32.25*p1*p5*p12)/(p15*p19) - (84*p1*p6*p12)/(p15*p19) + (0.5*p1*p7*p12)/(p15*p19) - (12*p1*p8*p12)/(p15*p19) - (0.875*p1*p9*p12)/(p15*p19) + (4*kappa*p1*Pi2)/(p15*p19) + (28*p1*p4*Pi2)/(p15*p19) + (28*p1*p6*Pi2)/(p15*p19) + (4*p1*p8*Pi2)/(p15*p19) - (51.959176273252496*p2)/(p16*p20) - (2.888888888888889*p2)/(kappa*p16*p20) + (3.5555555555555554*kappa*p2)/(p16*p20) + (7.5*d1*p2)/(p16*p20) + (1.875*d2*p2)/(p16*p20) + (1.875*d3*p2)/(p16*p20) + (32*d5*p2)/(kappa*p16*p20) - (112*kappa*d5*p2)/(p16*p20) - (32*d7*p2)/(kappa*p16*p20) + (112*kappa*d7*p2)/(p16*p20) + (6.75*l2*p2)/(p16*p20) - (15*kappa*l2*p2)/(p16*p20) - (7.3125*l3*p2)/(p16*p20) - (3.75*kappa*l3*p2)/(p16*p20) + (7.3125*l4*p2)/(p16*p20) + (3.75*kappa*l4*p2)/(p16*p20) - (14.942708333333334*l5*p2)/(p16*p20) + (25.989583333333332*l5*p2)/(kappa*p16*p20) - (16.046875*kappa*l5*p2)/(p16*p20) - (32*l5*l6*p2)/(kappa*p16*p20) + (112*kappa*l5*l6*p2)/(p16*p20) + (32.963541666666664*l7*p2)/(p16*p20) - (25.989583333333332*l7*p2)/(kappa*p16*p20) - (2.703125*kappa*l7*p2)/(p16*p20) - (0.7109375*l5*l7*p2)/(p16*p20) - (0.2734375*l5*l7*p2)/(kappa*p16*p20) + (2.3671875*kappa*l5*l7*p2)/(p16*p20) + (32*l6*l7*p2)/(kappa*p16*p20) - (112*kappa*l6*l7*p2)/(p16*p20) - (1.7864583333333333*l8*p2)/(p16*p20) - (0.65625*l8*p2)/(kappa*p16*p20) - (0.203125*kappa*l8*p2)/(p16*p20) - (10.6875*ln2*p2)/(p16*p20) + (18.75*kappa*ln2*p2)/(p16*p20) + (5.625*l5*ln2*p2)/(p16*p20) - (32*l5*ln2*p2)/(kappa*p16*p20) + (112*kappa*l5*ln2*p2)/(p16*p20) - (7.5*l7*ln2*p2)/(p16*p20) + (32*l7*ln2*p2)/(kappa*p16*p20) - (112*kappa*l7*ln2*p2)/(p16*p20) + (8*p2)/(p3*p16*p20) + (201.91158829305965*p2*p3)/(p16*p20) - (117.5*d1*p2*p3)/(p16*p20) - (29.375*d2*p2*p3)/(p16*p20) - (29.375*d3*p2*p3)/(p16*p20) + (55.916666666666664*l2*p2*p3)/(p16*p20) - (5.6875*l3*p2*p3)/(p16*p20) + (5.6875*l4*p2*p3)/(p16*p20) - (53.625*l5*p2*p3)/(p16*p20) - (6.729166666666667*l7*p2*p3)/(p16*p20) - (23.4453125*l5*l7*p2*p3)/(p16*p20) - (3.9791666666666665*l8*p2*p3)/(p16*p20) - (33.645833333333336*ln2*p2*p3)/(p16*p20) - (88.125*l5*ln2*p2*p3)/(p16*p20) + (117.5*l7*ln2*p2*p3)/(p16*p20) - (4*d5*p2)/(p4*p16*p20) + (4*d7*p2)/(p4*p16*p20) - (4*l5*p2)/(p4*p16*p20) + (4*l5*l6*p2)/(p4*p16*p20) + (4*l7*p2)/(p4*p16*p20) - (4*l6*l7*p2)/(p4*p16*p20) + (4*l5*ln2*p2)/(p4*p16*p20) - (4*l7*ln2*p2)/(p4*p16*p20) + (111.18945069571623*p2*p4)/(p16*p20) + (80*d4*p2*p4)/(p16*p20) + (72*d5*p2*p4)/(p16*p20) + (80*d6*p2*p4)/(p16*p20) + (88*d7*p2*p4)/(p16*p20) - (138*l2*p2*p4)/(p16*p20) - (34.5*l3*p2*p4)/(p16*p20) + (34.5*l4*p2*p4)/(p16*p20) + (175.70833333333334*l5*p2*p4)/(p16*p20) + (389.3333333333333*l6*p2*p4)/(p16*p20) + (88*l5*l6*p2*p4)/(p16*p20) - (646.875*l7*p2*p4)/(p16*p20) + (158.390625*l5*l7*p2*p4)/(p16*p20) + (72*l6*l7*p2*p4)/(p16*p20) - (31.875*l8*p2*p4)/(p16*p20) + (561.8333333333334*ln2*p2*p4)/(p16*p20) + (88*l5*ln2*p2*p4)/(p16*p20) - (160*l6*ln2*p2*p4)/(p16*p20) + (72*l7*ln2*p2*p4)/(p16*p20) + (81.69860085890417*p2*p5)/(p16*p20) - (389*d1*p2*p5)/(p16*p20) - (97.25*d2*p2*p5)/(p16*p20) - (97.25*d3*p2*p5)/(p16*p20) + (318.1666666666667*l2*p2*p5)/(p16*p20) - (178.125*l3*p2*p5)/(p16*p20) + (178.125*l4*p2*p5)/(p16*p20) - (126.19791666666667*l5*p2*p5)/(p16*p20) - (640*l5*l6*p2*p5)/(p16*p20) + (472.0729166666667*l7*p2*p5)/(p16*p20) - (10.484375*l5*l7*p2*p5)/(p16*p20) + (640*l6*l7*p2*p5)/(p16*p20) - (56.760416666666664*l8*p2*p5)/(p16*p20) - (337.2083333333333*ln2*p2*p5)/(p16*p20) - (931.75*l5*ln2*p2*p5)/(p16*p20) + (1029*l7*ln2*p2*p5)/(p16*p20) - (1215.7777777777778*p2*p6)/(p16*p20) + (240*d4*p2*p6)/(p16*p20) - (220*d5*p2*p6)/(p16*p20) + (240*d6*p2*p6)/(p16*p20) + (700*d7*p2*p6)/(p16*p20) - (405.3333333333333*l2*p2*p6)/(p16*p20) - (101.33333333333333*l3*p2*p6)/(p16*p20) + (101.33333333333333*l4*p2*p6)/(p16*p20) - (552.9895833333334*l5*p2*p6)/(p16*p20) + (656*l6*p2*p6)/(p16*p20) + (700*l5*l6*p2*p6)/(p16*p20) - (609.6770833333334*l7*p2*p6)/(p16*p20) + (914.859375*l5*l7*p2*p6)/(p16*p20) - (220*l6*l7*p2*p6)/(p16*p20) - (35.010416666666664*l8*p2*p6)/(p16*p20) + (1162.6666666666667*ln2*p2*p6)/(p16*p20) + (700*l5*ln2*p2*p6)/(p16*p20) - (480*l6*ln2*p2*p6)/(p16*p20) - (220*l7*ln2*p2*p6)/(p16*p20) + (128.9880408026754*p2*p7)/(p16*p20) - (507*d1*p2*p7)/(p16*p20) - (126.75*d2*p2*p7)/(p16*p20) - (126.75*d3*p2*p7)/(p16*p20) + (162.5*l2*p2*p7)/(p16*p20) + (61.625*l3*p2*p7)/(p16*p20) - (61.625*l4*p2*p7)/(p16*p20) + (577.8541666666666*l5*p2*p7)/(p16*p20) - (1280*l5*l6*p2*p7)/(p16*p20) - (536.2291666666666*l7*p2*p7)/(p16*p20) + (194.734375*l5*l7*p2*p7)/(p16*p20) + (1280*l6*l7*p2*p7)/(p16*p20) - (2.7291666666666665*l8*p2*p7)/(p16*p20) - (19.625*ln2*p2*p7)/(p16*p20) - (1660.25*l5*ln2*p2*p7)/(p16*p20) + (1787*l7*ln2*p2*p7)/(p16*p20) + (612.1279026416868*p2*p8)/(p16*p20) + (176*d4*p2*p8)/(p16*p20) + (216*d5*p2*p8)/(p16*p20) + (176*d6*p2*p8)/(p16*p20) + (136*d7*p2*p8)/(p16*p20) + (20.666666666666668*l2*p2*p8)/(p16*p20) + (5.166666666666667*l3*p2*p8)/(p16*p20) - (5.166666666666667*l4*p2*p8)/(p16*p20) - (139.57291666666666*l5*p2*p8)/(p16*p20) - (218.66666666666666*l6*p2*p8)/(p16*p20) + (136*l5*l6*p2*p8)/(p16*p20) + (325.40625*l7*p2*p8)/(p16*p20) + (507.0078125*l5*l7*p2*p8)/(p16*p20) + (216*l6*l7*p2*p8)/(p16*p20) - (0.2604166666666667*l8*p2*p8)/(p16*p20) - (244.5*ln2*p2*p8)/(p16*p20) + (136*l5*ln2*p2*p8)/(p16*p20) - (352*l6*ln2*p2*p8)/(p16*p20) + (216*l7*ln2*p2*p8)/(p16*p20) - (364.9631488496326*p2*p9)/(p16*p20) - (10.5*d1*p2*p9)/(p16*p20) - (2.625*d2*p2*p9)/(p16*p20) - (2.625*d3*p2*p9)/(p16*p20) + (4.416666666666667*l2*p2*p9)/(p16*p20) - (10.895833333333334*l3*p2*p9)/(p16*p20) + (10.895833333333334*l4*p2*p9)/(p16*p20) - (20.567708333333332*l5*p2*p9)/(p16*p20) - (128*l5*l6*p2*p9)/(p16*p20) + (89.671875*l7*p2*p9)/(p16*p20) - (96.6796875*l5*l7*p2*p9)/(p16*p20) + (128*l6*l7*p2*p9)/(p16*p20) - (4.078125*l8*p2*p9)/(p16*p20) - (13.104166666666666*ln2*p2*p9)/(p16*p20) - (135.875*l5*ln2*p2*p9)/(p16*p20) + (138.5*l7*ln2*p2*p9)/(p16*p20) + (106.63789013914324*p2*p10)/(p16*p20) + (16*d4*p2*p10)/(p16*p20) + (16*d5*p2*p10)/(p16*p20) + (16*d6*p2*p10)/(p16*p20) + (16*d7*p2*p10)/(p16*p20) - (17*l2*p2*p10)/(p16*p20) - (4.25*l3*p2*p10)/(p16*p20) + (4.25*l4*p2*p10)/(p16*p20) + (14.911458333333334*l5*p2*p10)/(p16*p20) + (26.666666666666668*l6*p2*p10)/(p16*p20) + (16*l5*l6*p2*p10)/(p16*p20) - (94.828125*l7*p2*p10)/(p16*p20) + (17.6484375*l5*l7*p2*p10)/(p16*p20) + (16*l6*l7*p2*p10)/(p16*p20) - (1.328125*l8*p2*p10)/(p16*p20) + (47.916666666666664*ln2*p2*p10)/(p16*p20) + (16*l5*ln2*p2*p10)/(p16*p20) - (32*l6*ln2*p2*p10)/(p16*p20) + (16*l7*ln2*p2*p10)/(p16*p20) + (13.014731828808042*p2*p11)/(p16*p20) - (7.5*d1*p2*p11)/(p16*p20) - (1.875*d2*p2*p11)/(p16*p20) - (1.875*d3*p2*p11)/(p16*p20) + (6.916666666666667*l2*p2*p11)/(p16*p20) + (1.7291666666666667*l3*p2*p11)/(p16*p20) - (1.7291666666666667*l4*p2*p11)/(p16*p20) - (5.1875*l5*p2*p11)/(p16*p20) + (6.916666666666667*l7*p2*p11)/(p16*p20) + (0.5859375*l5*l7*p2*p11)/(p16*p20) - (1.7291666666666667*ln2*p2*p11)/(p16*p20) - (5.625*l5*ln2*p2*p11)/(p16*p20) + (7.5*l7*ln2*p2*p11)/(p16*p20) - (2.45703125*p2*l5p2)/(p16*p20) + (16.13671875*p2*l5p2)/(kappa*p16*p20) - (57.18359375*kappa*p2*l5p2)/(p16*p20) + (55.78515625*p2*p3*l5p2)/(p16*p20) - (2*p2*l5p2)/(p4*p16*p20) - (123.1953125*p2*p4*l5p2)/(p16*p20) + (471.1171875*p2*p5*l5p2)/(p16*p20) - (807.4296875*p2*p6*l5p2)/(p16*p20) + (732.7578125*p2*p7*l5p2)/(p16*p20) - (321.50390625*p2*p8*l5p2)/(p16*p20) + (116.27734375*p2*p9*l5p2)/(p16*p20) - (16.82421875*p2*p10*l5p2)/(p16*p20) + (2.51953125*p2*p11*l5p2)/(p16*p20) - (80*p2*p4*l6p2)/(p16*p20) - (240*p2*p6*l6p2)/(p16*p20) - (176*p2*p8*l6p2)/(p16*p20) - (16*p2*p10*l6p2)/(p16*p20) + (4.10546875*p2*l7p2)/(p16*p20) - (15.86328125*p2*l7p2)/(kappa*p16*p20) + (54.81640625*kappa*p2*l7p2)/(p16*p20) - (47.02734375*p2*p3*l7p2)/(p16*p20) + (2*p2*l7p2)/(p4*p16*p20) - (115.1953125*p2*p4*l7p2)/(p16*p20) - (509.2578125*p2*p5*l7p2)/(p16*p20) - (347.4296875*p2*p6*l7p2)/(p16*p20) - (990.8671875*p2*p7*l7p2)/(p16*p20) - (361.50390625*p2*p8*l7p2)/(p16*p20) - (20.91015625*p2*p9*l7p2)/(p16*p20) - (16.82421875*p2*p10*l7p2)/(p16*p20) - (4.04296875*p2*p11*l7p2)/(p16*p20) - (0.35546875*p2*l8p2)/(p16*p20) - (0.13671875*p2*l8p2)/(kappa*p16*p20) + (1.18359375*kappa*p2*l8p2)/(p16*p20) + (4.27734375*p2*p3*l8p2)/(p16*p20) + (7.1953125*p2*p4*l8p2)/(p16*p20) + (10.7578125*p2*p5*l8p2)/(p16*p20) + (17.4296875*p2*p6*l8p2)/(p16*p20) + (17.3671875*p2*p7*l8p2)/(p16*p20) + (5.50390625*p2*p8*l8p2)/(p16*p20) - (0.33984375*p2*p9*l8p2)/(p16*p20) + (0.82421875*p2*p10*l8p2)/(p16*p20) + (0.29296875*p2*p11*l8p2)/(p16*p20) + (0.9375*p2*p12)/(p16*p20) - (14.6875*p2*p3*p12)/(p16*p20) - (80*p2*p4*p12)/(p16*p20) - (48.625*p2*p5*p12)/(p16*p20) - (240*p2*p6*p12)/(p16*p20) - (63.375*p2*p7*p12)/(p16*p20) - (176*p2*p8*p12)/(p16*p20) - (1.3125*p2*p9*p12)/(p16*p20) - (16*p2*p10*p12)/(p16*p20) - (0.9375*p2*p11*p12)/(p16*p20) + (80*p2*p6*Pi2)/(p16*p20);
        }
    }

    double Pgpd1gg_CATFnf_near1(double const& y, double const& kappa)
    {
      if (y > 1)
        {
          // X2
          const double ln2 = log(2.);
          const double h = y - 1;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa;
          const double p5 = kappa * kappa * kappa * kappa;
          const double p6 = pow(kappa, 5);
          const double p7 = pow(kappa, 6);
          const double p8 = pow(kappa, 7);
          const double p9 = pow(kappa, 8);
          const double p10 = pow(kappa, 9);
          const double p11 = pow(kappa, 10);
          const double p12 = pow(-1 + kappa, 2);
          const double p13 = pow(-1 + kappa, 3);
          const double p14 = pow(-1 + kappa, 4);
          const double p15 = pow(-1 + kappa, 5);
          const double p16 = pow(1 + kappa, 2);
          const double p17 = pow(1 + kappa, 3);
          const double p18 = pow(1 + kappa, 4);
          const double p19 = pow(1 + kappa, 5);
          const double l1 = log(-1 + kappa);
          const double l2 = log(kappa);
          const double l3 = log(1 + kappa);
          return -46.666666666666664/(p12*p16) + 7.111111111111111/(kappa*p12*p16) + (24.88888888888889*kappa)/(p12*p16) - (5.333333333333333*l1)/(p12*p16) + (1.3333333333333333*l1)/(kappa*p12*p16) + (8*kappa*l1)/(p12*p16) - (5.333333333333333*l2)/(kappa*p12*p16) - (10.666666666666666*kappa*l2)/(p12*p16) + (5.333333333333333*l3)/(p12*p16) + (4*l3)/(kappa*p12*p16) + (2.6666666666666665*kappa*l3)/(p12*p16) - (5.333333333333333*ln2)/(kappa*p12*p16) - (10.666666666666666*kappa*ln2)/(p12*p16) + (17.77777777777778*p3)/(p12*p16) - (5.333333333333333*l1*p3)/(p12*p16) + (5.333333333333333*l3*p3)/(p12*p16) - (5.333333333333333*p4)/(p12*p16) + (1.3333333333333333*l1*p4)/(p12*p16) - (5.333333333333333*l2*p4)/(p12*p16) + (4*l3*p4)/(p12*p16) - (5.333333333333333*ln2*p4)/(p12*p16) + (2.2222222222222223*p5)/(p12*p16) + (36.666666666666664*h)/(p13*p17) + (2.6666666666666665*h)/(kappa*p13*p17) - (53.333333333333336*h*kappa)/(p13*p17) + (2.6666666666666665*h*l1)/(p13*p17) - (13.333333333333334*h*kappa*l1)/(p13*p17) + (32*h*kappa*l2)/(p13*p17) - (2.6666666666666665*h*l3)/(p13*p17) - (18.666666666666668*h*kappa*l3)/(p13*p17) + (32*h*kappa*ln2)/(p13*p17) + (112.22222222222223*h*p3)/(p13*p17) + (26.666666666666668*h*l1*p3)/(p13*p17) - (26.666666666666668*h*l3*p3)/(p13*p17) - (66.66666666666667*h*p4)/(p13*p17) - (26.666666666666668*h*l1*p4)/(p13*p17) + (42.666666666666664*h*l2*p4)/(p13*p17) - (16*h*l3*p4)/(p13*p17) + (42.666666666666664*h*ln2*p4)/(p13*p17) - (41.111111111111114*h*p5)/(p13*p17) + (13.333333333333334*h*l1*p5)/(p13*p17) - (13.333333333333334*h*l3*p5)/(p13*p17) + (10.666666666666666*h*p6)/(p13*p17) - (2.6666666666666665*h*l1*p6)/(p13*p17) + (10.666666666666666*h*l2*p6)/(p13*p17) - (8*h*l3*p6)/(p13*p17) + (10.666666666666666*h*ln2*p6)/(p13*p17) - (1.1111111111111112*h*p7)/(p13*p17) - (22.555555555555557*p1)/(p14*p18) + (1.3333333333333333*p1)/(kappa*p14*p18) + (14.666666666666666*kappa*p1)/(p14*p18) + (4*kappa*l1*p1)/(p14*p18) - (16*kappa*l2*p1)/(p14*p18) + (12*kappa*l3*p1)/(p14*p18) - (16*kappa*ln2*p1)/(p14*p18) - (173.77777777777777*p1*p3)/(p14*p18) - (24*l1*p1*p3)/(p14*p18) + (24*l3*p1*p3)/(p14*p18) + (188.88888888888889*p1*p4)/(p14*p18) + (60*l1*p1*p4)/(p14*p18) - (112*l2*p1*p4)/(p14*p18) + (52*l3*p1*p4)/(p14*p18) - (112*ln2*p1*p4)/(p14*p18) - (188.66666666666666*p1*p5)/(p14*p18) - (80*l1*p1*p5)/(p14*p18) + (80*l3*p1*p5)/(p14*p18) + (131.11111111111111*p1*p6)/(p14*p18) + (60*l1*p1*p6)/(p14*p18) - (112*l2*p1*p6)/(p14*p18) + (52*l3*p1*p6)/(p14*p18) - (112*ln2*p1*p6)/(p14*p18) + (64.44444444444444*p1*p7)/(p14*p18) - (24*l1*p1*p7)/(p14*p18) + (24*l3*p1*p7)/(p14*p18) - (16*p1*p8)/(p14*p18) + (4*l1*p1*p8)/(p14*p18) - (16*l2*p1*p8)/(p14*p18) + (12*l3*p1*p8)/(p14*p18) - (16*ln2*p1*p8)/(p14*p18) + (0.5555555555555556*p1*p9)/(p14*p18) - (1.5*p2)/(p15*p19) + (0.8888888888888888*p2)/(kappa*p15*p19) - (0.8888888888888888*kappa*p2)/(p15*p19) + (165.72222222222223*p2*p3)/(p15*p19) + (5.333333333333333*l1*p2*p3)/(p15*p19) - (5.333333333333333*l3*p2*p3)/(p15*p19) - (153.77777777777777*p2*p4)/(p15*p19) - (37.333333333333336*l1*p2*p4)/(p15*p19) + (106.66666666666667*l2*p2*p4)/(p15*p19) - (69.33333333333333*l3*p2*p4)/(p15*p19) + (106.66666666666667*ln2*p2*p4)/(p15*p19) + (509.44444444444446*p2*p5)/(p15*p19) + (112*l1*p2*p5)/(p15*p19) - (112*l3*p2*p5)/(p15*p19) - (496.8888888888889*p2*p6)/(p15*p19) - (186.66666666666666*l1*p2*p6)/(p15*p19) + (320*l2*p2*p6)/(p15*p19) - (133.33333333333334*l3*p2*p6)/(p15*p19) + (320*ln2*p2*p6)/(p15*p19) + (267.44444444444446*p2*p7)/(p15*p19) + (186.66666666666666*l1*p2*p7)/(p15*p19) - (186.66666666666666*l3*p2*p7)/(p15*p19) - (224*p2*p8)/(p15*p19) - (112*l1*p2*p8)/(p15*p19) + (234.66666666666666*l2*p2*p8)/(p15*p19) - (122.66666666666667*l3*p2*p8)/(p15*p19) + (234.66666666666666*ln2*p2*p8)/(p15*p19) - (87.5*p2*p9)/(p15*p19) + (37.333333333333336*l1*p2*p9)/(p15*p19) - (37.333333333333336*l3*p2*p9)/(p15*p19) + (21.333333333333332*p2*p10)/(p15*p19) - (5.333333333333333*l1*p2*p10)/(p15*p19) + (21.333333333333332*l2*p2*p10)/(p15*p19) - (16*l3*p2*p10)/(p15*p19) + (21.333333333333332*ln2*p2*p10)/(p15*p19) - (0.2777777777777778*p2*p11)/(p15*p19);
        }
      else if (kappa < 1)
        {
          // DGLAP
          const double h = 1 - y;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa * kappa;
          const double p5 = pow(kappa, 6);
          const double p6 = pow(kappa, 8);
          const double p7 = pow(-1 + kappa, 2);
          const double p8 = pow(-1 + kappa, 3);
          const double p9 = pow(-1 + kappa, 4);
          const double p10 = pow(1 + kappa, 2);
          const double p11 = pow(1 + kappa, 3);
          const double p12 = pow(1 + kappa, 4);
          return -8.88888888888889/((-1 + kappa)*(1 + kappa)) - (8.88888888888889*p3)/((-1 + kappa)*(1 + kappa)) - (33.77777777777778*h)/(p7*p10) - (10.666666666666666*h*p3)/(p7*p10) - (8.88888888888889*h*p4)/(p7*p10) - (128*p1*p3)/(p8*p11) - (5.333333333333333*p1*p4)/(p8*p11) - (8.88888888888889*p1*p5)/(p8*p11) - (19.555555555555557*p2)/(p9*p12) - (28.444444444444443*p2*p3)/(p9*p12) - (305.77777777777777*p2*p4)/(p9*p12) + (7.111111111111111*p2*p5)/(p9*p12) - (8.88888888888889*p2*p6)/(p9*p12);
        }
      else
        {
          // X1
          const double ln2 = log(2.);
          const double h = 1 - y;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa;
          const double p5 = kappa * kappa * kappa * kappa;
          const double p6 = pow(kappa, 5);
          const double p7 = pow(kappa, 6);
          const double p8 = pow(kappa, 7);
          const double p9 = pow(kappa, 8);
          const double p10 = pow(kappa, 9);
          const double p11 = pow(kappa, 10);
          const double p12 = pow(-1 + kappa, 2);
          const double p13 = pow(-1 + kappa, 3);
          const double p14 = pow(-1 + kappa, 4);
          const double p15 = pow(-1 + kappa, 5);
          const double p16 = pow(1 + kappa, 2);
          const double p17 = pow(1 + kappa, 3);
          const double p18 = pow(1 + kappa, 4);
          const double p19 = pow(1 + kappa, 5);
          const double l1 = log(-1 + kappa);
          const double l2 = log(kappa);
          const double l3 = log(1 + kappa);
          return -37.77777777777778/(p12*p16) + 7.111111111111111/(kappa*p12*p16) + (24.88888888888889*kappa)/(p12*p16) - (5.333333333333333*l1)/(p12*p16) + (1.3333333333333333*l1)/(kappa*p12*p16) + (8*kappa*l1)/(p12*p16) - (5.333333333333333*l2)/(kappa*p12*p16) - (10.666666666666666*kappa*l2)/(p12*p16) + (5.333333333333333*l3)/(p12*p16) + (4*l3)/(kappa*p12*p16) + (2.6666666666666665*kappa*l3)/(p12*p16) - (5.333333333333333*ln2)/(kappa*p12*p16) - (10.666666666666666*kappa*ln2)/(p12*p16) + (17.77777777777778*p3)/(p12*p16) - (5.333333333333333*l1*p3)/(p12*p16) + (5.333333333333333*l3*p3)/(p12*p16) - (5.333333333333333*p4)/(p12*p16) + (1.3333333333333333*l1*p4)/(p12*p16) - (5.333333333333333*l2*p4)/(p12*p16) + (4*l3*p4)/(p12*p16) - (5.333333333333333*ln2*p4)/(p12*p16) - (6.666666666666667*p5)/(p12*p16) - (2.888888888888889*h)/(p13*p17) - (2.6666666666666665*h)/(kappa*p13*p17) + (53.333333333333336*h*kappa)/(p13*p17) - (2.6666666666666665*h*l1)/(p13*p17) + (13.333333333333334*h*kappa*l1)/(p13*p17) - (32*h*kappa*l2)/(p13*p17) + (2.6666666666666665*h*l3)/(p13*p17) + (18.666666666666668*h*kappa*l3)/(p13*p17) - (32*h*kappa*ln2)/(p13*p17) - (135.33333333333334*h*p3)/(p13*p17) - (26.666666666666668*h*l1*p3)/(p13*p17) + (26.666666666666668*h*l3*p3)/(p13*p17) + (66.66666666666667*h*p4)/(p13*p17) + (26.666666666666668*h*l1*p4)/(p13*p17) - (42.666666666666664*h*l2*p4)/(p13*p17) + (16*h*l3*p4)/(p13*p17) - (42.666666666666664*h*ln2*p4)/(p13*p17) + (39.333333333333336*h*p5)/(p13*p17) - (13.333333333333334*h*l1*p5)/(p13*p17) + (13.333333333333334*h*l3*p5)/(p13*p17) - (10.666666666666666*h*p6)/(p13*p17) + (2.6666666666666665*h*l1*p6)/(p13*p17) - (10.666666666666666*h*l2*p6)/(p13*p17) + (8*h*l3*p6)/(p13*p17) - (10.666666666666666*h*ln2*p6)/(p13*p17) - (7.777777777777778*h*p7)/(p13*p17) - (22.555555555555557*p1)/(p14*p18) + (1.3333333333333333*p1)/(kappa*p14*p18) + (14.666666666666666*kappa*p1)/(p14*p18) + (4*kappa*l1*p1)/(p14*p18) - (16*kappa*l2*p1)/(p14*p18) + (12*kappa*l3*p1)/(p14*p18) - (16*kappa*ln2*p1)/(p14*p18) - (45.77777777777778*p1*p3)/(p14*p18) - (24*l1*p1*p3)/(p14*p18) + (24*l3*p1*p3)/(p14*p18) + (188.88888888888889*p1*p4)/(p14*p18) + (60*l1*p1*p4)/(p14*p18) - (112*l2*p1*p4)/(p14*p18) + (52*l3*p1*p4)/(p14*p18) - (112*ln2*p1*p4)/(p14*p18) - (311.3333333333333*p1*p5)/(p14*p18) - (80*l1*p1*p5)/(p14*p18) + (80*l3*p1*p5)/(p14*p18) + (131.11111111111111*p1*p6)/(p14*p18) + (60*l1*p1*p6)/(p14*p18) - (112*l2*p1*p6)/(p14*p18) + (52*l3*p1*p6)/(p14*p18) - (112*ln2*p1*p6)/(p14*p18) + (68*p1*p7)/(p14*p18) - (24*l1*p1*p7)/(p14*p18) + (24*l3*p1*p7)/(p14*p18) - (16*p1*p8)/(p14*p18) + (4*l1*p1*p8)/(p14*p18) - (16*l2*p1*p8)/(p14*p18) + (12*l3*p1*p8)/(p14*p18) - (16*ln2*p1*p8)/(p14*p18) - (8.333333333333334*p1*p9)/(p14*p18) + (21.055555555555557*p2)/(p15*p19) - (0.8888888888888888*p2)/(kappa*p15*p19) + (0.8888888888888888*kappa*p2)/(p15*p19) - (156.83333333333334*p2*p3)/(p15*p19) - (5.333333333333333*l1*p2*p3)/(p15*p19) + (5.333333333333333*l3*p2*p3)/(p15*p19) + (153.77777777777777*p2*p4)/(p15*p19) + (37.333333333333336*l1*p2*p4)/(p15*p19) - (106.66666666666667*l2*p2*p4)/(p15*p19) + (69.33333333333333*l3*p2*p4)/(p15*p19) - (106.66666666666667*ln2*p2*p4)/(p15*p19) - (232.11111111111111*p2*p5)/(p15*p19) - (112*l1*p2*p5)/(p15*p19) + (112*l3*p2*p5)/(p15*p19) + (496.8888888888889*p2*p6)/(p15*p19) + (186.66666666666666*l1*p2*p6)/(p15*p19) - (320*l2*p2*p6)/(p15*p19) + (133.33333333333334*l3*p2*p6)/(p15*p19) - (320*ln2*p2*p6)/(p15*p19) - (580.3333333333334*p2*p7)/(p15*p19) - (186.66666666666666*l1*p2*p7)/(p15*p19) + (186.66666666666666*l3*p2*p7)/(p15*p19) + (224*p2*p8)/(p15*p19) + (112*l1*p2*p8)/(p15*p19) - (234.66666666666666*l2*p2*p8)/(p15*p19) + (122.66666666666667*l3*p2*p8)/(p15*p19) - (234.66666666666666*ln2*p2*p8)/(p15*p19) + (103.5*p2*p9)/(p15*p19) - (37.333333333333336*l1*p2*p9)/(p15*p19) + (37.333333333333336*l3*p2*p9)/(p15*p19) - (21.333333333333332*p2*p10)/(p15*p19) + (5.333333333333333*l1*p2*p10)/(p15*p19) - (21.333333333333332*l2*p2*p10)/(p15*p19) + (16*l3*p2*p10)/(p15*p19) - (21.333333333333332*ln2*p2*p10)/(p15*p19) - (8.61111111111111*p2*p11)/(p15*p19);
        }
    }

    double Pgpd1gg_CFTFnf_near1(double const& y, double const& kappa)
    {
      if (y > 1)
        {
          // X2
          const double ln2 = log(2.);
          const double h = y - 1;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa;
          const double p5 = kappa * kappa * kappa * kappa;
          const double p6 = pow(kappa, 5);
          const double p7 = pow(kappa, 6);
          const double p8 = pow(kappa, 7);
          const double p9 = pow(kappa, 8);
          const double p10 = pow(kappa, 9);
          const double p11 = ln2 * ln2;
          const double p12 = pow(-1 + kappa, 2);
          const double p13 = pow(-1 + kappa, 3);
          const double p14 = pow(-1 + kappa, 4);
          const double p15 = pow(-1 + kappa, 5);
          const double p16 = pow(1 + kappa, 2);
          const double p17 = pow(1 + kappa, 3);
          const double p18 = pow(1 + kappa, 4);
          const double p19 = pow(1 + kappa, 5);
          const double l1 = log(-1 + kappa);
          const double l2 = log(kappa);
          const double l3 = log(1 + kappa);
          const double l1p2 = l1 * l1;
          const double l2p2 = l2 * l2;
          const double l3p2 = l3 * l3;
          return 21.333333333333332/(p12*p16) - 32/(kappa*p12*p16) - (32*l1)/(p12*p16) + (8*l1)/(kappa*p12*p16) + (48*kappa*l1)/(p12*p16) - (32*l2)/(kappa*p12*p16) - (64*kappa*l2)/(p12*p16) + (16*l1*l2)/(p12*p16) - (8*l1*l2)/(kappa*p12*p16) - (16*kappa*l1*l2)/(p12*p16) + (32*l3)/(p12*p16) + (24*l3)/(kappa*p12*p16) + (16*kappa*l3)/(p12*p16) + (4*l1*l3)/(kappa*p12*p16) - (8*kappa*l1*l3)/(p12*p16) - (16*l2*l3)/(p12*p16) - (8*l2*l3)/(kappa*p12*p16) - (16*kappa*l2*l3)/(p12*p16) - (32*ln2)/(kappa*p12*p16) - (64*kappa*ln2)/(p12*p16) + (16*l1*ln2)/(p12*p16) - (8*l1*ln2)/(kappa*p12*p16) - (16*kappa*l1*ln2)/(p12*p16) + (16*l2*ln2)/(kappa*p12*p16) + (32*kappa*l2*ln2)/(p12*p16) - (16*l3*ln2)/(p12*p16) - (8*l3*ln2)/(kappa*p12*p16) - (16*kappa*l3*ln2)/(p12*p16) - (32*l1*p3)/(p12*p16) + (16*l1*l2*p3)/(p12*p16) + (32*l3*p3)/(p12*p16) - (16*l2*l3*p3)/(p12*p16) + (16*l1*ln2*p3)/(p12*p16) - (16*l3*ln2*p3)/(p12*p16) + (10.666666666666666*p4)/(p12*p16) + (8*l1*p4)/(p12*p16) - (32*l2*p4)/(p12*p16) - (8*l1*l2*p4)/(p12*p16) + (24*l3*p4)/(p12*p16) + (4*l1*l3*p4)/(p12*p16) - (8*l2*l3*p4)/(p12*p16) - (32*ln2*p4)/(p12*p16) - (8*l1*ln2*p4)/(p12*p16) + (16*l2*ln2*p4)/(p12*p16) - (8*l3*ln2*p4)/(p12*p16) - (8*l1p2)/(p12*p16) + (2*l1p2)/(kappa*p12*p16) + (12*kappa*l1p2)/(p12*p16) - (8*p3*l1p2)/(p12*p16) + (2*p4*l1p2)/(p12*p16) + (8*l2p2)/(kappa*p12*p16) + (16*kappa*l2p2)/(p12*p16) + (8*p4*l2p2)/(p12*p16) + (8*l3p2)/(p12*p16) + (2*l3p2)/(kappa*p12*p16) + (12*kappa*l3p2)/(p12*p16) + (8*p3*l3p2)/(p12*p16) + (2*p4*l3p2)/(p12*p16) + (8*p11)/(kappa*p12*p16) + (16*kappa*p11)/(p12*p16) + (8*p4*p11)/(p12*p16) + (37.333333333333336*h)/(p13*p17) + (16*h)/(kappa*p13*p17) + (80*h*kappa)/(p13*p17) + (20*h*l1)/(p13*p17) + (4*h*l1)/(kappa*p13*p17) - (104*h*kappa*l1)/(p13*p17) + (256*h*kappa*l2)/(p13*p17) + (48*h*kappa*l1*l2)/(p13*p17) - (20*h*l3)/(p13*p17) - (4*h*l3)/(kappa*p13*p17) - (152*h*kappa*l3)/(p13*p17) - (8*h*l1*l3)/(p13*p17) - (8*h*kappa*l1*l3)/(p13*p17) + (48*h*kappa*l2*l3)/(p13*p17) + (256*h*kappa*ln2)/(p13*p17) + (48*h*kappa*l1*ln2)/(p13*p17) - (96*h*kappa*l2*ln2)/(p13*p17) + (48*h*kappa*l3*ln2)/(p13*p17) - (122.66666666666667*h*p3)/(p13*p17) + (168*h*l1*p3)/(p13*p17) - (96*h*l1*l2*p3)/(p13*p17) - (168*h*l3*p3)/(p13*p17) + (16*h*l1*l3*p3)/(p13*p17) + (96*h*l2*l3*p3)/(p13*p17) - (96*h*l1*ln2*p3)/(p13*p17) + (96*h*l3*ln2*p3)/(p13*p17) + (10.666666666666666*h*p4)/(p13*p17) - (140*h*l1*p4)/(p13*p17) + (192*h*l2*p4)/(p13*p17) + (64*h*l1*l2*p4)/(p13*p17) - (52*h*l3*p4)/(p13*p17) + (16*h*l1*l3*p4)/(p13*p17) + (64*h*l2*l3*p4)/(p13*p17) + (192*h*ln2*p4)/(p13*p17) + (64*h*l1*ln2*p4)/(p13*p17) - (128*h*l2*ln2*p4)/(p13*p17) + (64*h*l3*ln2*p4)/(p13*p17) + (68*h*l1*p5)/(p13*p17) - (32*h*l1*l2*p5)/(p13*p17) - (68*h*l3*p5)/(p13*p17) - (8*h*l1*l3*p5)/(p13*p17) + (32*h*l2*l3*p5)/(p13*p17) - (32*h*l1*ln2*p5)/(p13*p17) + (32*h*l3*ln2*p5)/(p13*p17) - (21.333333333333332*h*p6)/(p13*p17) - (16*h*l1*p6)/(p13*p17) + (64*h*l2*p6)/(p13*p17) + (16*h*l1*l2*p6)/(p13*p17) - (48*h*l3*p6)/(p13*p17) - (8*h*l1*l3*p6)/(p13*p17) + (16*h*l2*l3*p6)/(p13*p17) + (64*h*ln2*p6)/(p13*p17) + (16*h*l1*ln2*p6)/(p13*p17) - (32*h*l2*ln2*p6)/(p13*p17) + (16*h*l3*ln2*p6)/(p13*p17) + (4*h*l1p2)/(p13*p17) - (20*h*kappa*l1p2)/(p13*p17) + (40*h*p3*l1p2)/(p13*p17) - (40*h*p4*l1p2)/(p13*p17) + (20*h*p5*l1p2)/(p13*p17) - (4*h*p6*l1p2)/(p13*p17) - (48*h*kappa*l2p2)/(p13*p17) - (64*h*p4*l2p2)/(p13*p17) - (16*h*p6*l2p2)/(p13*p17) + (4*h*l3p2)/(p13*p17) - (20*h*kappa*l3p2)/(p13*p17) - (56*h*p3*l3p2)/(p13*p17) - (40*h*p4*l3p2)/(p13*p17) - (12*h*p5*l3p2)/(p13*p17) - (4*h*p6*l3p2)/(p13*p17) - (48*h*kappa*p11)/(p13*p17) - (64*h*p4*p11)/(p13*p17) - (16*h*p6*p11)/(p13*p17) - (26.666666666666668*p1)/(p14*p18) + (4*p1)/(kappa*p14*p18) - (132*kappa*p1)/(p14*p18) - (8*l1*p1)/(p14*p18) + (2*l1*p1)/(kappa*p14*p18) + (22*kappa*l1*p1)/(p14*p18) - (128*kappa*l2*p1)/(p14*p18) - (24*kappa*l1*l2*p1)/(p14*p18) + (8*l3*p1)/(p14*p18) - (2*l3*p1)/(kappa*p14*p18) + (106*kappa*l3*p1)/(p14*p18) + (12*kappa*l1*l3*p1)/(p14*p18) - (24*kappa*l2*l3*p1)/(p14*p18) - (128*kappa*ln2*p1)/(p14*p18) - (24*kappa*l1*ln2*p1)/(p14*p18) + (48*kappa*l2*ln2*p1)/(p14*p18) - (24*kappa*l3*ln2*p1)/(p14*p18) - (37.333333333333336*p1*p3)/(p14*p18) - (156*l1*p1*p3)/(p14*p18) + (48*l1*l2*p1*p3)/(p14*p18) + (156*l3*p1*p3)/(p14*p18) + (24*l1*l3*p1*p3)/(p14*p18) - (48*l2*l3*p1*p3)/(p14*p18) + (48*l1*ln2*p1*p3)/(p14*p18) - (48*l3*ln2*p1*p3)/(p14*p18) - (137.33333333333334*p1*p4)/(p14*p18) + (422*l1*p1*p4)/(p14*p18) - (864*l2*p1*p4)/(p14*p18) - (168*l1*l2*p1*p4)/(p14*p18) + (442*l3*p1*p4)/(p14*p18) - (12*l1*l3*p1*p4)/(p14*p18) - (168*l2*l3*p1*p4)/(p14*p18) - (864*ln2*p1*p4)/(p14*p18) - (168*l1*ln2*p1*p4)/(p14*p18) + (336*l2*ln2*p1*p4)/(p14*p18) - (168*l3*ln2*p1*p4)/(p14*p18) + (320*p1*p5)/(p14*p18) - (496*l1*p1*p5)/(p14*p18) + (288*l1*l2*p1*p5)/(p14*p18) + (496*l3*p1*p5)/(p14*p18) - (48*l1*l3*p1*p5)/(p14*p18) - (288*l2*l3*p1*p5)/(p14*p18) + (288*l1*ln2*p1*p5)/(p14*p18) - (288*l3*ln2*p1*p5)/(p14*p18) - (22.666666666666668*p1*p6)/(p14*p18) + (298*l1*p1*p6)/(p14*p18) - (448*l2*p1*p6)/(p14*p18) - (168*l1*l2*p1*p6)/(p14*p18) + (150*l3*p1*p6)/(p14*p18) - (12*l1*l3*p1*p6)/(p14*p18) - (168*l2*l3*p1*p6)/(p14*p18) - (448*ln2*p1*p6)/(p14*p18) - (168*l1*ln2*p1*p6)/(p14*p18) + (336*l2*ln2*p1*p6)/(p14*p18) - (168*l3*ln2*p1*p6)/(p14*p18) - (108*l1*p1*p7)/(p14*p18) + (48*l1*l2*p1*p7)/(p14*p18) + (108*l3*p1*p7)/(p14*p18) + (24*l1*l3*p1*p7)/(p14*p18) - (48*l2*l3*p1*p7)/(p14*p18) + (48*l1*ln2*p1*p7)/(p14*p18) - (48*l3*ln2*p1*p7)/(p14*p18) + (32*p1*p8)/(p14*p18) + (24*l1*p1*p8)/(p14*p18) - (96*l2*p1*p8)/(p14*p18) - (24*l1*l2*p1*p8)/(p14*p18) + (72*l3*p1*p8)/(p14*p18) + (12*l1*l3*p1*p8)/(p14*p18) - (24*l2*l3*p1*p8)/(p14*p18) - (96*ln2*p1*p8)/(p14*p18) - (24*l1*ln2*p1*p8)/(p14*p18) + (48*l2*ln2*p1*p8)/(p14*p18) - (24*l3*ln2*p1*p8)/(p14*p18) + (6*kappa*p1*l1p2)/(p14*p18) - (36*p1*p3*l1p2)/(p14*p18) + (90*p1*p4*l1p2)/(p14*p18) - (120*p1*p5*l1p2)/(p14*p18) + (90*p1*p6*l1p2)/(p14*p18) - (36*p1*p7*l1p2)/(p14*p18) + (6*p1*p8*l1p2)/(p14*p18) + (24*kappa*p1*l2p2)/(p14*p18) + (168*p1*p4*l2p2)/(p14*p18) + (168*p1*p6*l2p2)/(p14*p18) + (24*p1*p8*l2p2)/(p14*p18) + (6*kappa*p1*l3p2)/(p14*p18) + (12*p1*p3*l3p2)/(p14*p18) + (90*p1*p4*l3p2)/(p14*p18) + (168*p1*p5*l3p2)/(p14*p18) + (90*p1*p6*l3p2)/(p14*p18) + (12*p1*p7*l3p2)/(p14*p18) + (6*p1*p8*l3p2)/(p14*p18) + (24*kappa*p1*p11)/(p14*p18) + (168*p1*p4*p11)/(p14*p18) + (168*p1*p6*p11)/(p14*p18) + (24*p1*p8*p11)/(p14*p18) + (2.6666666666666665*p2)/(p15*p19) + (1.3333333333333333*p2)/(kappa*p15*p19) + (14.666666666666666*kappa*p2)/(p15*p19) - (4*l1*p2)/(p15*p19) + (1.3333333333333333*l1*p2)/(kappa*p15*p19) + (1.3333333333333333*kappa*l1*p2)/(p15*p19) + (4*l3*p2)/(p15*p19) - (1.3333333333333333*l3*p2)/(kappa*p15*p19) - (1.3333333333333333*kappa*l3*p2)/(p15*p19) + (165.33333333333334*p2*p3)/(p15*p19) + (78.66666666666667*l1*p2*p3)/(p15*p19) - (78.66666666666667*l3*p2*p3)/(p15*p19) - (16*l1*l3*p2*p3)/(p15*p19) + (473.3333333333333*p2*p4)/(p15*p19) - (294.6666666666667*l1*p2*p4)/(p15*p19) + (896*l2*p2*p4)/(p15*p19) + (160*l1*l2*p2*p4)/(p15*p19) - (601.3333333333334*l3*p2*p4)/(p15*p19) - (48*l1*l3*p2*p4)/(p15*p19) + (160*l2*l3*p2*p4)/(p15*p19) + (896*ln2*p2*p4)/(p15*p19) + (160*l1*ln2*p2*p4)/(p15*p19) - (320*l2*ln2*p2*p4)/(p15*p19) + (160*l3*ln2*p2*p4)/(p15*p19) - (221.33333333333334*p2*p5)/(p15*p19) + (710.6666666666666*l1*p2*p5)/(p15*p19) - (320*l1*l2*p2*p5)/(p15*p19) - (710.6666666666666*l3*p2*p5)/(p15*p19) - (16*l1*l3*p2*p5)/(p15*p19) + (320*l2*l3*p2*p5)/(p15*p19) - (320*l1*ln2*p2*p5)/(p15*p19) + (320*l3*ln2*p2*p5)/(p15*p19) + (209.33333333333334*p2*p6)/(p15*p19) - (1180*l1*p2*p6)/(p15*p19) + (2176*l2*p2*p6)/(p15*p19) + (480*l1*l2*p2*p6)/(p15*p19) - (996*l3*p2*p6)/(p15*p19) + (80*l1*l3*p2*p6)/(p15*p19) + (480*l2*l3*p2*p6)/(p15*p19) + (2176*ln2*p2*p6)/(p15*p19) + (480*l1*ln2*p2*p6)/(p15*p19) - (960*l2*ln2*p2*p6)/(p15*p19) + (480*l3*ln2*p2*p6)/(p15*p19) - (629.3333333333334*p2*p7)/(p15*p19) + (1110.6666666666667*l1*p2*p7)/(p15*p19) - (640*l1*l2*p2*p7)/(p15*p19) - (1110.6666666666667*l3*p2*p7)/(p15*p19) + (80*l1*l3*p2*p7)/(p15*p19) + (640*l2*l3*p2*p7)/(p15*p19) - (640*l1*ln2*p2*p7)/(p15*p19) + (640*l3*ln2*p2*p7)/(p15*p19) + (26.666666666666668*p2*p8)/(p15*p19) - (544*l1*p2*p8)/(p15*p19) + (896*l2*p2*p8)/(p15*p19) + (352*l1*l2*p2*p8)/(p15*p19) - (352*l3*p2*p8)/(p15*p19) - (16*l1*l3*p2*p8)/(p15*p19) + (352*l2*l3*p2*p8)/(p15*p19) + (896*ln2*p2*p8)/(p15*p19) + (352*l1*ln2*p2*p8)/(p15*p19) - (704*l2*ln2*p2*p8)/(p15*p19) + (352*l3*ln2*p2*p8)/(p15*p19) + (152*l1*p2*p9)/(p15*p19) - (64*l1*l2*p2*p9)/(p15*p19) - (152*l3*p2*p9)/(p15*p19) - (48*l1*l3*p2*p9)/(p15*p19) + (64*l2*l3*p2*p9)/(p15*p19) - (64*l1*ln2*p2*p9)/(p15*p19) + (64*l3*ln2*p2*p9)/(p15*p19) - (42.666666666666664*p2*p10)/(p15*p19) - (32*l1*p2*p10)/(p15*p19) + (128*l2*p2*p10)/(p15*p19) + (32*l1*l2*p2*p10)/(p15*p19) - (96*l3*p2*p10)/(p15*p19) - (16*l1*l3*p2*p10)/(p15*p19) + (32*l2*l3*p2*p10)/(p15*p19) + (128*ln2*p2*p10)/(p15*p19) + (32*l1*ln2*p2*p10)/(p15*p19) - (64*l2*ln2*p2*p10)/(p15*p19) + (32*l3*ln2*p2*p10)/(p15*p19) + (8*p2*p3*l1p2)/(p15*p19) - (56*p2*p4*l1p2)/(p15*p19) + (168*p2*p5*l1p2)/(p15*p19) - (280*p2*p6*l1p2)/(p15*p19) + (280*p2*p7*l1p2)/(p15*p19) - (168*p2*p8*l1p2)/(p15*p19) + (56*p2*p9*l1p2)/(p15*p19) - (8*p2*p10*l1p2)/(p15*p19) - (160*p2*p4*l2p2)/(p15*p19) - (480*p2*p6*l2p2)/(p15*p19) - (352*p2*p8*l2p2)/(p15*p19) - (32*p2*p10*l2p2)/(p15*p19) + (8*p2*p3*l3p2)/(p15*p19) - (56*p2*p4*l3p2)/(p15*p19) - (152*p2*p5*l3p2)/(p15*p19) - (280*p2*p6*l3p2)/(p15*p19) - (360*p2*p7*l3p2)/(p15*p19) - (168*p2*p8*l3p2)/(p15*p19) - (8*p2*p9*l3p2)/(p15*p19) - (8*p2*p10*l3p2)/(p15*p19) - (160*p2*p4*p11)/(p15*p19) - (480*p2*p6*p11)/(p15*p19) - (352*p2*p8*p11)/(p15*p19) - (32*p2*p10*p11)/(p15*p19);
        }
      else if (kappa < 1)
        {
          // DGLAP
          const double h = 1 - y;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa * kappa;
          const double p5 = pow(-1 + kappa, 2);
          const double p6 = pow(-1 + kappa, 3);
          const double p7 = pow(1 + kappa, 2);
          const double p8 = pow(1 + kappa, 3);
          return (16*h)/((-1 + kappa)*(1 + kappa)) + (8*p1)/(p5*p7) + (48*p1*p3)/(p5*p7) + (1.3333333333333333*p2)/(p6*p8) + (62.666666666666664*p2*p3)/(p6*p8) + (96*p2*p4)/(p6*p8);
        }
      else
        {
          // X1
          const double ln2 = log(2.);
          const double h = 1 - y;
          const double p1 = h * h;
          const double p2 = h * h * h;
          const double p3 = kappa * kappa;
          const double p4 = kappa * kappa * kappa;
          const double p5 = kappa * kappa * kappa * kappa;
          const double p6 = pow(kappa, 5);
          const double p7 = pow(kappa, 6);
          const double p8 = pow(kappa, 7);
          const double p9 = pow(kappa, 8);
          const double p10 = pow(kappa, 9);
          const double p11 = ln2 * ln2;
          const double p12 = pow(-1 + kappa, 2);
          const double p13 = pow(-1 + kappa, 3);
          const double p14 = pow(-1 + kappa, 4);
          const double p15 = pow(-1 + kappa, 5);
          const double p16 = pow(1 + kappa, 2);
          const double p17 = pow(1 + kappa, 3);
          const double p18 = pow(1 + kappa, 4);
          const double p19 = pow(1 + kappa, 5);
          const double l1 = log(-1 + kappa);
          const double l2 = log(kappa);
          const double l3 = log(1 + kappa);
          const double l1p2 = l1 * l1;
          const double l2p2 = l2 * l2;
          const double l3p2 = l3 * l3;
          return 21.333333333333332/(p12*p16) - 32/(kappa*p12*p16) - (32*l1)/(p12*p16) + (8*l1)/(kappa*p12*p16) + (48*kappa*l1)/(p12*p16) - (32*l2)/(kappa*p12*p16) - (64*kappa*l2)/(p12*p16) + (16*l1*l2)/(p12*p16) - (8*l1*l2)/(kappa*p12*p16) - (16*kappa*l1*l2)/(p12*p16) + (32*l3)/(p12*p16) + (24*l3)/(kappa*p12*p16) + (16*kappa*l3)/(p12*p16) + (4*l1*l3)/(kappa*p12*p16) - (8*kappa*l1*l3)/(p12*p16) - (16*l2*l3)/(p12*p16) - (8*l2*l3)/(kappa*p12*p16) - (16*kappa*l2*l3)/(p12*p16) - (32*ln2)/(kappa*p12*p16) - (64*kappa*ln2)/(p12*p16) + (16*l1*ln2)/(p12*p16) - (8*l1*ln2)/(kappa*p12*p16) - (16*kappa*l1*ln2)/(p12*p16) + (16*l2*ln2)/(kappa*p12*p16) + (32*kappa*l2*ln2)/(p12*p16) - (16*l3*ln2)/(p12*p16) - (8*l3*ln2)/(kappa*p12*p16) - (16*kappa*l3*ln2)/(p12*p16) - (32*l1*p3)/(p12*p16) + (16*l1*l2*p3)/(p12*p16) + (32*l3*p3)/(p12*p16) - (16*l2*l3*p3)/(p12*p16) + (16*l1*ln2*p3)/(p12*p16) - (16*l3*ln2*p3)/(p12*p16) + (10.666666666666666*p4)/(p12*p16) + (8*l1*p4)/(p12*p16) - (32*l2*p4)/(p12*p16) - (8*l1*l2*p4)/(p12*p16) + (24*l3*p4)/(p12*p16) + (4*l1*l3*p4)/(p12*p16) - (8*l2*l3*p4)/(p12*p16) - (32*ln2*p4)/(p12*p16) - (8*l1*ln2*p4)/(p12*p16) + (16*l2*ln2*p4)/(p12*p16) - (8*l3*ln2*p4)/(p12*p16) - (8*l1p2)/(p12*p16) + (2*l1p2)/(kappa*p12*p16) + (12*kappa*l1p2)/(p12*p16) - (8*p3*l1p2)/(p12*p16) + (2*p4*l1p2)/(p12*p16) + (8*l2p2)/(kappa*p12*p16) + (16*kappa*l2p2)/(p12*p16) + (8*p4*l2p2)/(p12*p16) + (8*l3p2)/(p12*p16) + (2*l3p2)/(kappa*p12*p16) + (12*kappa*l3p2)/(p12*p16) + (8*p3*l3p2)/(p12*p16) + (2*p4*l3p2)/(p12*p16) + (8*p11)/(kappa*p12*p16) + (16*kappa*p11)/(p12*p16) + (8*p4*p11)/(p12*p16) - (21.333333333333332*h)/(p13*p17) - (16*h)/(kappa*p13*p17) - (80*h*kappa)/(p13*p17) - (20*h*l1)/(p13*p17) - (4*h*l1)/(kappa*p13*p17) + (104*h*kappa*l1)/(p13*p17) - (256*h*kappa*l2)/(p13*p17) - (48*h*kappa*l1*l2)/(p13*p17) + (20*h*l3)/(p13*p17) + (4*h*l3)/(kappa*p13*p17) + (152*h*kappa*l3)/(p13*p17) + (8*h*l1*l3)/(p13*p17) + (8*h*kappa*l1*l3)/(p13*p17) - (48*h*kappa*l2*l3)/(p13*p17) - (256*h*kappa*ln2)/(p13*p17) - (48*h*kappa*l1*ln2)/(p13*p17) + (96*h*kappa*l2*ln2)/(p13*p17) - (48*h*kappa*l3*ln2)/(p13*p17) + (90.66666666666667*h*p3)/(p13*p17) - (168*h*l1*p3)/(p13*p17) + (96*h*l1*l2*p3)/(p13*p17) + (168*h*l3*p3)/(p13*p17) - (16*h*l1*l3*p3)/(p13*p17) - (96*h*l2*l3*p3)/(p13*p17) + (96*h*l1*ln2*p3)/(p13*p17) - (96*h*l3*ln2*p3)/(p13*p17) - (10.666666666666666*h*p4)/(p13*p17) + (140*h*l1*p4)/(p13*p17) - (192*h*l2*p4)/(p13*p17) - (64*h*l1*l2*p4)/(p13*p17) + (52*h*l3*p4)/(p13*p17) - (16*h*l1*l3*p4)/(p13*p17) - (64*h*l2*l3*p4)/(p13*p17) - (192*h*ln2*p4)/(p13*p17) - (64*h*l1*ln2*p4)/(p13*p17) + (128*h*l2*ln2*p4)/(p13*p17) - (64*h*l3*ln2*p4)/(p13*p17) + (16*h*p5)/(p13*p17) - (68*h*l1*p5)/(p13*p17) + (32*h*l1*l2*p5)/(p13*p17) + (68*h*l3*p5)/(p13*p17) + (8*h*l1*l3*p5)/(p13*p17) - (32*h*l2*l3*p5)/(p13*p17) + (32*h*l1*ln2*p5)/(p13*p17) - (32*h*l3*ln2*p5)/(p13*p17) + (21.333333333333332*h*p6)/(p13*p17) + (16*h*l1*p6)/(p13*p17) - (64*h*l2*p6)/(p13*p17) - (16*h*l1*l2*p6)/(p13*p17) + (48*h*l3*p6)/(p13*p17) + (8*h*l1*l3*p6)/(p13*p17) - (16*h*l2*l3*p6)/(p13*p17) - (64*h*ln2*p6)/(p13*p17) - (16*h*l1*ln2*p6)/(p13*p17) + (32*h*l2*ln2*p6)/(p13*p17) - (16*h*l3*ln2*p6)/(p13*p17) - (4*h*l1p2)/(p13*p17) + (20*h*kappa*l1p2)/(p13*p17) - (40*h*p3*l1p2)/(p13*p17) + (40*h*p4*l1p2)/(p13*p17) - (20*h*p5*l1p2)/(p13*p17) + (4*h*p6*l1p2)/(p13*p17) + (48*h*kappa*l2p2)/(p13*p17) + (64*h*p4*l2p2)/(p13*p17) + (16*h*p6*l2p2)/(p13*p17) - (4*h*l3p2)/(p13*p17) + (20*h*kappa*l3p2)/(p13*p17) + (56*h*p3*l3p2)/(p13*p17) + (40*h*p4*l3p2)/(p13*p17) + (12*h*p5*l3p2)/(p13*p17) + (4*h*p6*l3p2)/(p13*p17) + (48*h*kappa*p11)/(p13*p17) + (64*h*p4*p11)/(p13*p17) + (16*h*p6*p11)/(p13*p17) - (18.666666666666668*p1)/(p14*p18) + (4*p1)/(kappa*p14*p18) - (132*kappa*p1)/(p14*p18) - (8*l1*p1)/(p14*p18) + (2*l1*p1)/(kappa*p14*p18) + (22*kappa*l1*p1)/(p14*p18) - (128*kappa*l2*p1)/(p14*p18) - (24*kappa*l1*l2*p1)/(p14*p18) + (8*l3*p1)/(p14*p18) - (2*l3*p1)/(kappa*p14*p18) + (106*kappa*l3*p1)/(p14*p18) + (12*kappa*l1*l3*p1)/(p14*p18) - (24*kappa*l2*l3*p1)/(p14*p18) - (128*kappa*ln2*p1)/(p14*p18) - (24*kappa*l1*ln2*p1)/(p14*p18) + (48*kappa*l2*ln2*p1)/(p14*p18) - (24*kappa*l3*ln2*p1)/(p14*p18) - (5.333333333333333*p1*p3)/(p14*p18) - (156*l1*p1*p3)/(p14*p18) + (48*l1*l2*p1*p3)/(p14*p18) + (156*l3*p1*p3)/(p14*p18) + (24*l1*l3*p1*p3)/(p14*p18) - (48*l2*l3*p1*p3)/(p14*p18) + (48*l1*ln2*p1*p3)/(p14*p18) - (48*l3*ln2*p1*p3)/(p14*p18) - (137.33333333333334*p1*p4)/(p14*p18) + (422*l1*p1*p4)/(p14*p18) - (864*l2*p1*p4)/(p14*p18) - (168*l1*l2*p1*p4)/(p14*p18) + (442*l3*p1*p4)/(p14*p18) - (12*l1*l3*p1*p4)/(p14*p18) - (168*l2*l3*p1*p4)/(p14*p18) - (864*ln2*p1*p4)/(p14*p18) - (168*l1*ln2*p1*p4)/(p14*p18) + (336*l2*ln2*p1*p4)/(p14*p18) - (168*l3*ln2*p1*p4)/(p14*p18) + (232*p1*p5)/(p14*p18) - (496*l1*p1*p5)/(p14*p18) + (288*l1*l2*p1*p5)/(p14*p18) + (496*l3*p1*p5)/(p14*p18) - (48*l1*l3*p1*p5)/(p14*p18) - (288*l2*l3*p1*p5)/(p14*p18) + (288*l1*ln2*p1*p5)/(p14*p18) - (288*l3*ln2*p1*p5)/(p14*p18) - (22.666666666666668*p1*p6)/(p14*p18) + (298*l1*p1*p6)/(p14*p18) - (448*l2*p1*p6)/(p14*p18) - (168*l1*l2*p1*p6)/(p14*p18) + (150*l3*p1*p6)/(p14*p18) - (12*l1*l3*p1*p6)/(p14*p18) - (168*l2*l3*p1*p6)/(p14*p18) - (448*ln2*p1*p6)/(p14*p18) - (168*l1*ln2*p1*p6)/(p14*p18) + (336*l2*ln2*p1*p6)/(p14*p18) - (168*l3*ln2*p1*p6)/(p14*p18) + (48*p1*p7)/(p14*p18) - (108*l1*p1*p7)/(p14*p18) + (48*l1*l2*p1*p7)/(p14*p18) + (108*l3*p1*p7)/(p14*p18) + (24*l1*l3*p1*p7)/(p14*p18) - (48*l2*l3*p1*p7)/(p14*p18) + (48*l1*ln2*p1*p7)/(p14*p18) - (48*l3*ln2*p1*p7)/(p14*p18) + (32*p1*p8)/(p14*p18) + (24*l1*p1*p8)/(p14*p18) - (96*l2*p1*p8)/(p14*p18) - (24*l1*l2*p1*p8)/(p14*p18) + (72*l3*p1*p8)/(p14*p18) + (12*l1*l3*p1*p8)/(p14*p18) - (24*l2*l3*p1*p8)/(p14*p18) - (96*ln2*p1*p8)/(p14*p18) - (24*l1*ln2*p1*p8)/(p14*p18) + (48*l2*ln2*p1*p8)/(p14*p18) - (24*l3*ln2*p1*p8)/(p14*p18) + (6*kappa*p1*l1p2)/(p14*p18) - (36*p1*p3*l1p2)/(p14*p18) + (90*p1*p4*l1p2)/(p14*p18) - (120*p1*p5*l1p2)/(p14*p18) + (90*p1*p6*l1p2)/(p14*p18) - (36*p1*p7*l1p2)/(p14*p18) + (6*p1*p8*l1p2)/(p14*p18) + (24*kappa*p1*l2p2)/(p14*p18) + (168*p1*p4*l2p2)/(p14*p18) + (168*p1*p6*l2p2)/(p14*p18) + (24*p1*p8*l2p2)/(p14*p18) + (6*kappa*p1*l3p2)/(p14*p18) + (12*p1*p3*l3p2)/(p14*p18) + (90*p1*p4*l3p2)/(p14*p18) + (168*p1*p5*l3p2)/(p14*p18) + (90*p1*p6*l3p2)/(p14*p18) + (12*p1*p7*l3p2)/(p14*p18) + (6*p1*p8*l3p2)/(p14*p18) + (24*kappa*p1*p11)/(p14*p18) + (168*p1*p4*p11)/(p14*p18) + (168*p1*p6*p11)/(p14*p18) + (24*p1*p8*p11)/(p14*p18) - (1.3333333333333333*p2)/(p15*p19) - (1.3333333333333333*p2)/(kappa*p15*p19) - (14.666666666666666*kappa*p2)/(p15*p19) + (4*l1*p2)/(p15*p19) - (1.3333333333333333*l1*p2)/(kappa*p15*p19) - (1.3333333333333333*kappa*l1*p2)/(p15*p19) - (4*l3*p2)/(p15*p19) + (1.3333333333333333*l3*p2)/(kappa*p15*p19) + (1.3333333333333333*kappa*l3*p2)/(p15*p19) - (105.33333333333333*p2*p3)/(p15*p19) - (78.66666666666667*l1*p2*p3)/(p15*p19) + (78.66666666666667*l3*p2*p3)/(p15*p19) + (16*l1*l3*p2*p3)/(p15*p19) - (473.3333333333333*p2*p4)/(p15*p19) + (294.6666666666667*l1*p2*p4)/(p15*p19) - (896*l2*p2*p4)/(p15*p19) - (160*l1*l2*p2*p4)/(p15*p19) + (601.3333333333334*l3*p2*p4)/(p15*p19) + (48*l1*l3*p2*p4)/(p15*p19) - (160*l2*l3*p2*p4)/(p15*p19) - (896*ln2*p2*p4)/(p15*p19) - (160*l1*ln2*p2*p4)/(p15*p19) + (320*l2*ln2*p2*p4)/(p15*p19) - (160*l3*ln2*p2*p4)/(p15*p19) + (193.33333333333334*p2*p5)/(p15*p19) - (710.6666666666666*l1*p2*p5)/(p15*p19) + (320*l1*l2*p2*p5)/(p15*p19) + (710.6666666666666*l3*p2*p5)/(p15*p19) + (16*l1*l3*p2*p5)/(p15*p19) - (320*l2*l3*p2*p5)/(p15*p19) + (320*l1*ln2*p2*p5)/(p15*p19) - (320*l3*ln2*p2*p5)/(p15*p19) - (209.33333333333334*p2*p6)/(p15*p19) + (1180*l1*p2*p6)/(p15*p19) - (2176*l2*p2*p6)/(p15*p19) - (480*l1*l2*p2*p6)/(p15*p19) + (996*l3*p2*p6)/(p15*p19) - (80*l1*l3*p2*p6)/(p15*p19) - (480*l2*l3*p2*p6)/(p15*p19) - (2176*ln2*p2*p6)/(p15*p19) - (480*l1*ln2*p2*p6)/(p15*p19) + (960*l2*ln2*p2*p6)/(p15*p19) - (480*l3*ln2*p2*p6)/(p15*p19) + (500*p2*p7)/(p15*p19) - (1110.6666666666667*l1*p2*p7)/(p15*p19) + (640*l1*l2*p2*p7)/(p15*p19) + (1110.6666666666667*l3*p2*p7)/(p15*p19) - (80*l1*l3*p2*p7)/(p15*p19) - (640*l2*l3*p2*p7)/(p15*p19) + (640*l1*ln2*p2*p7)/(p15*p19) - (640*l3*ln2*p2*p7)/(p15*p19) - (26.666666666666668*p2*p8)/(p15*p19) + (544*l1*p2*p8)/(p15*p19) - (896*l2*p2*p8)/(p15*p19) - (352*l1*l2*p2*p8)/(p15*p19) + (352*l3*p2*p8)/(p15*p19) + (16*l1*l3*p2*p8)/(p15*p19) - (352*l2*l3*p2*p8)/(p15*p19) - (896*ln2*p2*p8)/(p15*p19) - (352*l1*ln2*p2*p8)/(p15*p19) + (704*l2*ln2*p2*p8)/(p15*p19) - (352*l3*ln2*p2*p8)/(p15*p19) + (96*p2*p9)/(p15*p19) - (152*l1*p2*p9)/(p15*p19) + (64*l1*l2*p2*p9)/(p15*p19) + (152*l3*p2*p9)/(p15*p19) + (48*l1*l3*p2*p9)/(p15*p19) - (64*l2*l3*p2*p9)/(p15*p19) + (64*l1*ln2*p2*p9)/(p15*p19) - (64*l3*ln2*p2*p9)/(p15*p19) + (42.666666666666664*p2*p10)/(p15*p19) + (32*l1*p2*p10)/(p15*p19) - (128*l2*p2*p10)/(p15*p19) - (32*l1*l2*p2*p10)/(p15*p19) + (96*l3*p2*p10)/(p15*p19) + (16*l1*l3*p2*p10)/(p15*p19) - (32*l2*l3*p2*p10)/(p15*p19) - (128*ln2*p2*p10)/(p15*p19) - (32*l1*ln2*p2*p10)/(p15*p19) + (64*l2*ln2*p2*p10)/(p15*p19) - (32*l3*ln2*p2*p10)/(p15*p19) - (8*p2*p3*l1p2)/(p15*p19) + (56*p2*p4*l1p2)/(p15*p19) - (168*p2*p5*l1p2)/(p15*p19) + (280*p2*p6*l1p2)/(p15*p19) - (280*p2*p7*l1p2)/(p15*p19) + (168*p2*p8*l1p2)/(p15*p19) - (56*p2*p9*l1p2)/(p15*p19) + (8*p2*p10*l1p2)/(p15*p19) + (160*p2*p4*l2p2)/(p15*p19) + (480*p2*p6*l2p2)/(p15*p19) + (352*p2*p8*l2p2)/(p15*p19) + (32*p2*p10*l2p2)/(p15*p19) - (8*p2*p3*l3p2)/(p15*p19) + (56*p2*p4*l3p2)/(p15*p19) + (152*p2*p5*l3p2)/(p15*p19) + (280*p2*p6*l3p2)/(p15*p19) + (360*p2*p7*l3p2)/(p15*p19) + (168*p2*p8*l3p2)/(p15*p19) + (8*p2*p9*l3p2)/(p15*p19) + (8*p2*p10*l3p2)/(p15*p19) + (160*p2*p4*p11)/(p15*p19) + (480*p2*p6*p11)/(p15*p19) + (352*p2*p8*p11)/(p15*p19) + (32*p2*p10*p11)/(p15*p19);
        }
    }

  }
  // END generated near y = 1 series

  namespace
  {
    // kappa = 1 (see KappaOne): line value of P_qq^[1], P(y, y) and
    // P(-y, y), and the finite part D0 of the delta(1 - y)
    // coefficient generated by the corner. At kappa = 1 the NLO
    // non-singlet kernels are (A/2) [1/(1 - y)]_+ + (c0 - (A/2) ln2 +
    // D0) delta(1 - y) + regular.
    double Pgpd1qq_line(double const& y, int const& nf)
    {
      return CF * CF * Pgpd1ns_CF2_line(y) + CF * CA * Pgpd1ns_CFCA_line(y) + CF * TR * nf * Pgpd1ns_CFTFnf_line(y);
    }
    double Pgpd1qqm_line(double const& y, int const& nf)
    {
      return CF * CF * Pgpd1nsm_CF2_line(y) + CF * CA * Pgpd1nsm_CFCA_line(y) + CF * TR * nf * Pgpd1nsm_CFTFnf_line(y);
    }
    double Dgpd1ns(int const& nf)
    {
      return CF * CF * ( Pi2 - 4 * zeta3 ) - CF * CA * 11 * Pi2 / 9 + CF * TR * nf * 4 * Pi2 / 9;
    }

    // Near y = 1 (kappa != 1) the closed forms lose the digits of the
    // regular part (P - pole). There the series in |1 - y| at fixed
    // kappa (generated above, pole removed) are used: for |1 - y| <
    // 1e-4 and < 1e-2 |1 - kappa| (series to O(h^3), relative
    // truncation error below 1e-8), on the support (y < kappa), and
    // for kappa > 1e-2: the coefficients are singular at kappa = 0 (ln
    // kappa) and lose digits for kappa -> 0, where the closed forms
    // (small-xi series) are fine.
    bool NearOne(double const& y, double const& kappa)
    {
      return kappa > 1e-2 && std::abs(1 - y) < std::min(1e-4, 1e-2 * std::abs(1 - kappa)) && ( y < 1 || kappa > 1 );
    }
    // regular part of P_qq^[1](y, kappa y) near y = 1
    double Pgpd1qq_near1(double const& y, double const& kappa, int const& nf)
    {
      return CF * CF * Pgpd1ns_CF2_near1(y, kappa) + CF * CA * Pgpd1ns_CFCA_near1(y, kappa) + CF * TR * nf * Pgpd1ns_CFTFnf_near1(y, kappa);
    }
  }

  //_________________________________________________________________________________
  Pgpd1nsp::Pgpd1nsp(int const& nf, double const& xi):
    Expression(1 / xi),
    _nf(nf)
  {
  }
  double Pgpd1nsp::Regular(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return (y < 1 ? Pgpd1qq_line(y, _nf) - Pgpd1qqm_line(y, _nf) : 0) - Singular(y);
    if (NearOne(y, kappa))
      return Pgpd1qq_near1(y, kappa, _nf) + Pgpd1qqb_ker(y, kappa, _nf);
    return Pgpd1nsp_ker(y, kappa, _nf) - Singular(y);
  }
  double Pgpd1nsp::Singular(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return (y <= 1 ? Agpd1ns(_nf) / 2 / ( 1 - y ) : 0);
    return Agpd1ns(_nf) * ( (y <= 1 ? 1 : 0) - (kappa > 1 ? 0.5 : 0) ) / ( 1 - y );
  }
  double Pgpd1nsp::Local(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    const double A     = Agpd1ns(_nf);
    if (KappaOne(kappa))
      return A / 2 * log(1 - y) + Cgpd1ns(_nf) - A / 2 * log(2.) + Dgpd1ns(_nf);
    return A * log(1 - y) + Cgpd1ns(_nf) - A / 2 * log(std::abs(1 - kappa * kappa));
  }
  double Pgpd1nsp::LocalPP(double const& c, double const& d) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return 0;
    return ( kappa > 1 ? - Agpd1ns(_nf) / 2 * ( log(1 - c) - (d > 1 ? log(d - 1) : 0) ) : 0 );
  }

  //_________________________________________________________________________________
  Pgpd1nsm::Pgpd1nsm(int const& nf, double const& xi):
    Expression(1 / xi),
    _nf(nf)
  {
  }
  double Pgpd1nsm::Regular(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return (y < 1 ? Pgpd1qq_line(y, _nf) + Pgpd1qqm_line(y, _nf) : 0) - Singular(y);
    if (NearOne(y, kappa))
      return Pgpd1qq_near1(y, kappa, _nf) - Pgpd1qqb_ker(y, kappa, _nf);
    return Pgpd1nsm_ker(y, kappa, _nf) - Singular(y);
  }
  double Pgpd1nsm::Singular(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return (y <= 1 ? Agpd1ns(_nf) / 2 / ( 1 - y ) : 0);
    return Agpd1ns(_nf) * ( (y <= 1 ? 1 : 0) - (kappa > 1 ? 0.5 : 0) ) / ( 1 - y );
  }
  double Pgpd1nsm::Local(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    const double A     = Agpd1ns(_nf);
    if (KappaOne(kappa))
      return A / 2 * log(1 - y) + Cgpd1ns(_nf) - A / 2 * log(2.) + Dgpd1ns(_nf);
    return A * log(1 - y) + Cgpd1ns(_nf) - A / 2 * log(std::abs(1 - kappa * kappa));
  }
  double Pgpd1nsm::LocalPP(double const& c, double const& d) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return 0;
    return ( kappa > 1 ? - Agpd1ns(_nf) / 2 * ( log(1 - c) - (d > 1 ? log(d - 1) : 0) ) : 0 );
  }

  //_________________________________________________________________________________
  // Two-loop singlet kernels (pure singlet, quark-gluon, gluon-quark,
  // gluon-gluon). BEGIN generated small-xi series
  // (LightConeGPDs/singlet/apfelxx/gen_cpp.wl; do not edit by hand):
  // the kernels in the DGLAP region at fixed x, to xi^4, colour factors
  // stripped. They avoid the cancellations of the closed forms.
  namespace
  {
    double Pgpd1ps_CFTF_small(double const& x, double const& xi)
    {
      const double x2  = x * x;
      const double x3  = x * x2;
      const double x4  = x * x3;
      const double x5  = x * x4;
      const double xi2 = xi * xi;
      const double xi4 = xi2 * xi2;
      const double l1 = log(x);
      const double l1p2 = l1 * l1;
      return -8 + 4*l1 - 4*l1p2 - 24.88888888888889*x2 + 10.666666666666666*l1*x2 + 5.555555555555555*xi2 - 2.6666666666666665*l1*xi2 - 4*l1p2*xi2 - (2*xi2)/x2 + (1.3333333333333333*l1*xi2)/x2 - 27.093333333333334*x2*xi2 + 12.8*l1*x2*xi2 + (2.2044444444444444*xi2)/x3 + 6.693333333333333*xi4 - 4.133333333333334*l1*xi4 - 4*l1p2*xi4 + (1.3333333333333333*l1*xi4)/x2 - 27.635374149659864*x2*xi4 + 13.714285714285714*l1*x2*xi4 - (0.13333333333333333*xi4)/x3 - (0.6666666666666666*l1*xi4)/x3 - (0.9333333333333333*xi4)/x4 + (0.4*l1*xi4)/x4 + (1.0753741496598639*xi4)/x5 + 8.88888888888889/x - (4.666666666666667*xi2)/x - (4*l1*xi2)/x - (5.333333333333333*xi4)/x - (4*l1*xi4)/x + 24*x + 20*l1*x - 4*l1p2*x + 26*xi2*x + 18.666666666666668*l1*xi2*x - 4*l1p2*xi2*x + 26.266666666666666*xi4*x + 18.266666666666666*l1*xi4*x - 4*l1p2*xi4*x;
    }

    double Pgpd1qg_TFCF_small(double const& x, double const& xi)
    {
      const double x2 = x * x;
      const double x3 = x * x2;
      const double x4 = x * x3;
      const double xi2 = xi * xi;
      const double xi4 = xi2 * xi2;
      const double l1 = log(1 - (-1 + x)/x);
      const double l2 = log(1 - x);
      const double l3 = log(x);
      const double l4 = log(1 - x/(-1 + x));
      const double d1 = dilog(1 - x);
      const double d2 = dilog((-1 + x)/x);
      const double d3 = dilog(x);
      const double d4 = dilog(x/(-1 + x));
      const double l2p2 = l2 * l2;
      const double l3p2 = l3 * l3;
      return 14.84052746521419 - 4*d1 - 4*d2 - 4*d3 - 4*d4 + 6*l3 - 8*l2*l3 + 2*l2p2 + 13.681054930428381*x2 - 8*d1*x2 - 8*d2*x2 - 8*d3*x2 - 8*d4*x2 - 16*l2*x2 + 16*l3*x2 - 16*l2*l3*x2 + 4*l2p2*x2 + 4*l3p2*x2 + 39.840527465214194*xi2 - 4*d1*xi2 - 4*d2*xi2 - 4*d3*xi2 - 4*d4*xi2 + 4*l1*xi2 + 4*l2*xi2 + 12*l3*xi2 - 8*l2*l3*xi2 - 4*l4*xi2 + 2*l2p2*xi2 - 4*l3p2*xi2 - (0.3333333333333333*xi2)/x2 + (2*l1*xi2)/x2 + (2*l2*xi2)/x2 + (1.3333333333333333*l3*xi2)/x2 - (2*l4*xi2)/x2 + 27.362109860856762*x2*xi2 - 16*d1*x2*xi2 - 16*d2*x2*xi2 - 16*d3*x2*xi2 - 16*d4*x2*xi2 - 32*l2*x2*xi2 + 32*l3*x2*xi2 - 32*l2*l3*x2*xi2 + 8*l2p2*x2*xi2 + 8*l3p2*x2*xi2 + 64.17386079854752*xi4 - 4*d1*xi4 - 4*d2*xi4 - 4*d3*xi4 - 4*d4*xi4 + 8*l1*xi4 + 8*l2*xi4 + 17.666666666666668*l3*xi4 - 8*l2*l3*xi4 - 8*l4*xi4 + 2*l2p2*xi4 - 8*l3p2*xi4 - (4*xi4)/x2 + (4*l1*xi4)/x2 + (4*l2*xi4)/x2 + (6*l3*xi4)/x2 - (4*l4*xi4)/x2 + 120*x2*xi4 - 24*d1*x2*xi4 - 24*d2*x2*xi4 - 24*d3*x2*xi4 - 24*d4*x2*xi4 - 48*l2*x2*xi4 + 48*l3*x2*xi4 - 48*l2*l3*x2*xi4 + 12*l2p2*x2*xi4 + 12*l3p2*x2*xi4 - 8*Pi2*x2*xi4 + (2.3333333333333335*xi4)/x3 - (2*l1*xi4)/x3 - (2*l2*xi4)/x3 - (2.6666666666666665*l3*xi4)/x3 + (2*l4*xi4)/x3 + (0.06666666666666667*xi4)/x4 + (l1*xi4)/x4 + (l2*xi4)/x4 + (0.8*l3*xi4)/x4 - (l4*xi4)/x4 - (4*l1*xi2)/x - (4*l2*xi2)/x - (8*l3*xi2)/x + (4*l4*xi2)/x + (2*xi4)/x - (8*l1*xi4)/x - (8*l2*xi4)/x - (16*l3*xi4)/x + (8*l4*xi4)/x - 31.68105493042838*x + 8*d1*x + 8*d2*x + 8*d3*x + 8*d4*x + 16*l2*x - 8*l3*x + 16*l2*l3*x - 4*l2p2*x - 66.02877652752343*xi2*x + 16*d1*xi2*x + 16*d2*xi2*x + 16*d3*xi2*x + 16*d4*xi2*x + 32*l2*xi2*x - 17.333333333333332*l3*xi2*x + 32*l2*l3*xi2*x - 8*l2p2*xi2*x - 180.06666666666666*xi4*x + 24*d1*xi4*x + 24*d2*xi4*x + 24*d3*xi4*x + 24*d4*xi4*x + 48*l2*xi4*x - 26.8*l3*xi4*x + 48*l2*l3*xi4*x - 12*l2p2*xi4*x + 8*Pi2*xi4*x;
    }

    double Pgpd1qg_TFCA_small(double const& x, double const& xi)
    {
      const double x2 = x * x;
      const double x3 = x * x2;
      const double x4 = x * x3;
      const double x5 = pow(x, 5);
      const double xi2 = xi * xi;
      const double xi4 = xi2 * xi2;
      const double l1 = log(1 - (-1 + x)/x);
      const double l2 = log(1 - x);
      const double l3 = log(x);
      const double l4 = log(1 + x);
      const double l5 = log(1 - x/(-1 + x));
      const double l6 = log(1 - 1/(1 + x));
      const double l7 = log(1 - x/(1 + x));
      const double d1 = dilog((-1 + x)/x);
      const double d2 = dilog(x);
      const double d3 = dilog(x/(-1 + x));
      const double d4 = dilog(1/(1 + x));
      const double d5 = dilog(x/(1 + x));
      const double l2p2 = l2 * l2;
      const double l3p2 = l3 * l3;
      return -4.710131866303548 - 2*d1 + 4*d2 + 2*d3 - 4*d4 + 4*d5 + 4*l3 + 2*l2*l3 - 4*l3*l4 - 3*l2p2 - 5*l3p2 - 90.30915262149598*x2 - 4*d1*x2 + 8*d2*x2 + 4*d3*x2 - 8*d4*x2 + 8*d5*x2 + 16*l2*x2 + 58.666666666666664*l3*x2 + 4*l2*l3*x2 - 8*l3*l4*x2 - 6*l2p2*x2 - 2*l3p2*x2 + 20.84542368925201*xi2 - 2*d1*xi2 + 4*d2*xi2 + 2*d3*xi2 - 4*d4*xi2 + 4*d5*xi2 + 2*l1*xi2 - 2*l2*xi2 - 18.666666666666668*l3*xi2 + 2*l2*l3*xi2 + 2*l4*xi2 - 4*l3*l4*xi2 + 2*l5*xi2 - 2*l6*xi2 + 4*l7*xi2 - 3*l2p2*xi2 - 13*l3p2*xi2 - (2*xi2)/x2 + (l1*xi2)/x2 + (l2*xi2)/x2 + (2.3333333333333335*l3*xi2)/x2 + (2*l4*xi2)/x2 + (l5*xi2)/x2 + (2*l7*xi2)/x2 - 175.7116385763253*x2*xi2 - 8*d1*x2*xi2 + 16*d2*x2*xi2 + 8*d3*x2*xi2 - 16*d4*x2*xi2 + 16*d5*x2*xi2 + 24*l2*x2*xi2 + 126.13333333333334*l3*x2*xi2 + 8*l2*l3*x2*xi2 - 4*l4*x2*xi2 - 16*l3*l4*x2*xi2 - 4*l6*x2*xi2 - 12*l2p2*x2*xi2 - 4*l3p2*x2*xi2 + (2.2044444444444444*xi2)/x3 + 44.20542368925201*xi4 - 2*d1*xi4 + 4*d2*xi4 + 2*d3*xi4 - 4*d4*xi4 + 4*d5*xi4 + 4*l1*xi4 - 2*l2*xi4 - 43.13333333333333*l3*xi4 + 2*l2*l3*xi4 + 5*l4*xi4 - 4*l3*l4*xi4 + 4*l5*xi4 - 3*l6*xi4 + 8*l7*xi4 - 3*l2p2*xi4 - 21*l3p2*xi4 + (3.6666666666666665*xi4)/x2 + (2*l1*xi4)/x2 + (2*l2*xi4)/x2 + (6*l3*xi4)/x2 + (4*l4*xi4)/x2 + (2*l5*xi4)/x2 + (4*l7*xi4)/x2 - 280.27537414965985*x2*xi4 - 12*d1*x2*xi4 + 24*d2*x2*xi4 + 12*d3*x2*xi4 - 24*d4*x2*xi4 + 24*d5*x2*xi4 + 28*l2*x2*xi4 + 198.9142857142857*l3*x2*xi4 + 12*l2*l3*x2*xi4 - 10*l4*x2*xi4 - 24*l3*l4*x2*xi4 - 10*l6*x2*xi4 - 18*l2p2*x2*xi4 - 6*l3p2*x2*xi4 + 2*Pi2*x2*xi4 - (2.382222222222222*xi4)/x3 - (l1*xi4)/x3 - (l2*xi4)/x3 - (2.3333333333333335*l3*xi4)/x3 + (2*l4*xi4)/x3 - (l5*xi4)/x3 + (2*l7*xi4)/x3 - (0.9333333333333333*xi4)/x4 + (0.5*l1*xi4)/x4 + (0.5*l2*xi4)/x4 + (0.9*l3*xi4)/x4 + (l4*xi4)/x4 + (0.5*l5*xi4)/x4 + (l7*xi4)/x4 + (1.0753741496598639*xi4)/x5 + 8.88888888888889/x - (20.88888888888889*xi2)/x - (2*l1*xi2)/x - (2*l2*xi2)/x - (10*l3*xi2)/x + (4*l4*xi2)/x - (2*l5*xi2)/x + (4*l7*xi2)/x - (46.666666666666664*xi4)/x - (4*l1*xi4)/x - (4*l2*xi4)/x - (20*l3*xi4)/x + (8*l4*xi4)/x - (4*l5*xi4)/x + (8*l7*xi4)/x + 93.4202637326071*x + 4*d1*x - 8*d2*x - 4*d3*x - 8*d4*x + 8*d5*x - 16*l2*x + 32*l3*x - 4*l2*l3*x - 8*l3*l4*x + 6*l2p2*x - 6*l3p2*x + 178.8405274652142*xi2*x + 8*d1*xi2*x - 16*d2*xi2*x - 8*d3*xi2*x - 16*d4*xi2*x + 16*d5*xi2*x - 24*l2*xi2*x + 62.666666666666664*l3*xi2*x - 8*l2*l3*xi2*x - 4*l4*xi2*x - 16*l3*l4*xi2*x - 4*l6*xi2*x + 12*l2p2*xi2*x - 12*l3p2*xi2*x + 280.93333333333334*xi4*x + 12*d1*xi4*x - 24*d2*xi4*x - 12*d3*xi4*x - 24*d4*xi4*x + 24*d5*xi4*x - 28*l2*xi4*x + 91.6*l3*xi4*x - 12*l2*l3*xi4*x - 10*l4*xi4*x - 24*l3*l4*xi4*x - 10*l6*xi4*x + 18*l2p2*xi4*x - 18*l3p2*xi4*x - 2*Pi2*xi4*x;
    }

    double Pgpd1gq_CF2_small(double const& x, double const& xi)
    {
      const double x2 = x * x;
      const double x3 = x * x2;
      const double x4 = x * x3;
      const double xi2 = xi * xi;
      const double xi4 = xi2 * xi2;
      const double l1 = log(1 - x);
      const double l2 = log(x);
      const double l1p2 = l1 * l1;
      const double l2p2 = l2 * l2;
      return -10 + 24*l1 + 8*l2 + 8*l1p2 - 4*l2p2 - 6*xi2 + 32*l1*xi2 - 4*l2*xi2 + 8*l1p2*xi2 - 4*l2p2*xi2 + (2.6666666666666665*xi2)/x2 - (1.3333333333333333*l2*xi2)/x2 - 3.6666666666666665*xi4 + 36*l1*xi4 - 8.666666666666666*l2*xi4 + 8*l1p2*xi4 - 4*l2p2*xi4 + (0.6666666666666666*xi4)/x2 - (1.3333333333333333*l2*xi4)/x2 - (0.3333333333333333*l2*xi4)/x3 + (0.7333333333333333*xi4)/x4 - (0.13333333333333333*l2*xi4)/x4 - (24*l1)/x - (8*l1p2)/x + (9*xi2)/x - (12*l1*xi2)/x + (12*l2*xi2)/x - (4*l1p2*xi2)/x + (2*l2p2*xi2)/x + (16.333333333333332*xi4)/x - (12*l1*xi4)/x + (15.333333333333334*l2*xi4)/x - (4*l1p2*xi4)/x + (2*l2p2*xi4)/x - 14*x - 20*l1*x + 14*l2*x - 4*l1p2*x + 2*l2p2*x - 19.666666666666668*xi2*x - 24*l1*xi2*x + 17.333333333333332*l2*xi2*x - 4*l1p2*xi2*x + 2*l2p2*xi2*x - 22.733333333333334*xi4*x - 26*l1*xi4*x + 19.133333333333333*l2*xi4*x - 4*l1p2*xi4*x + 2*l2p2*xi4*x;
    }

    double Pgpd1gq_CFCA_small(double const& x, double const& xi)
    {
      const double x2 = x * x;
      const double x3 = x * x2;
      const double x4 = x * x3;
      const double x5 = pow(x, 5);
      const double xi2 = xi * xi;
      const double xi4 = xi2 * xi2;
      const double l1 = log(1 - (-1 + x)/x);
      const double l2 = log(1 - x);
      const double l3 = log(x);
      const double l4 = log(1 + x);
      const double l5 = log(1 - x/(-1 + x));
      const double l6 = log(1 - 1/(1 + x));
      const double l7 = log(1 - x/(1 + x));
      const double d1 = dilog(1 - x);
      const double d2 = dilog((-1 + x)/x);
      const double d3 = dilog(x/(-1 + x));
      const double d4 = dilog(1/(1 + x));
      const double d5 = dilog(x/(1 + x));
      const double l2p2 = l2 * l2;
      const double l3p2 = l3 * l3;
      return 28.18365324662316 + 8*d1 + 12*d2 + 4*d3 + 8*d4 - 8*d5 - 29.333333333333332*l2 - 48*l3 + 12*l2*l3 + 8*l3*l4 - 6*l2p2 + 14*l3p2 + 19.555555555555557*x2 - 10.666666666666666*l3*x2 - 10.222222222222221*xi2 + 8*d1*xi2 + 12*d2*xi2 + 4*d3*xi2 + 8*d4*xi2 - 8*d5*xi2 - 29.333333333333332*l2*xi2 - 44*l3*xi2 + 12*l2*l3*xi2 + 4*l4*xi2 + 8*l3*l4*xi2 + 4*l6*xi2 - 6*l2p2*xi2 + 14*l3p2*xi2 + 2*Pi2*xi2 + (2.6666666666666665*xi2)/x2 - (6*l1*xi2)/x2 - (6*l2*xi2)/x2 - (3.3333333333333335*l3*xi2)/x2 - (4*l4*xi2)/x2 + (2*l5*xi2)/x2 - (4*l7*xi2)/x2 + 20.69333333333333*x2*xi2 - 12.8*l3*x2*xi2 + (0.64*xi2)/x3 + (6*l1*xi2)/x3 + (6*l2*xi2)/x3 + (6*l3*xi2)/x3 - (4*l4*xi2)/x3 - (2*l5*xi2)/x3 - (4*l7*xi2)/x3 - 17.14666666666667*xi4 + 8*d1*xi4 + 12*d2*xi4 + 4*d3*xi4 + 8*d4*xi4 - 8*d5*xi4 - 29.333333333333332*l2*xi4 - 43.6*l3*xi4 + 12*l2*l3*xi4 + 6*l4*xi4 + 8*l3*l4*xi4 + 6*l6*xi4 - 6*l2p2*xi4 + 14*l3p2*xi4 + 2*Pi2*xi4 - (1.3333333333333333*xi4)/x2 - (6*l1*xi4)/x2 - (6*l2*xi4)/x2 - (3.3333333333333335*l3*xi4)/x2 - (4*l4*xi4)/x2 + (2*l5*xi4)/x2 - (4*l7*xi4)/x2 + 20.778231292517006*x2*xi4 - 13.714285714285714*l3*x2*xi4 + (0.5777777777777777*xi4)/x3 + (4.5*l1*xi4)/x3 + (4.5*l2*xi4)/x3 + (3.8333333333333335*l3*xi4)/x3 - (3*l4*xi4)/x3 - (1.5*l5*xi4)/x3 - (3*l7*xi4)/x3 + (2.533333333333333*xi4)/x4 - (3*l1*xi4)/x4 - (3*l2*xi4)/x4 - (2.7333333333333334*l3*xi4)/x4 - (2*l4*xi4)/x4 + (l5*xi4)/x4 - (2*l7*xi4)/x4 + (0.23510204081632652*xi4)/x5 + (3*l1*xi4)/x5 + (3*l2*xi4)/x5 + (3*l3*xi4)/x5 - (2*l4*xi4)/x5 - (l5*xi4)/x5 - (2*l7*xi4)/x5 + 4/x - (8*d1)/x - (12*d2)/x - (4*d3)/x + (8*d4)/x - (8*d5)/x + (29.333333333333332*l2)/x - (12*l2*l3)/x + (8*l3*l4)/x + (6*l2p2)/x - (6*l3p2)/x - (2*Pi2)/x - (21.555555555555557*xi2)/x - (4*d1*xi2)/x - (6*d2*xi2)/x - (2*d3*xi2)/x + (4*d4*xi2)/x - (4*d5*xi2)/x + (3*l1*xi2)/x + (9.666666666666666*l2*xi2)/x - (9*l3*xi2)/x - (6*l2*l3*xi2)/x + (2*l4*xi2)/x + (4*l3*l4*xi2)/x - (l5*xi2)/x + (4*l6*xi2)/x - (2*l7*xi2)/x + (3*l2p2*xi2)/x + (l3p2*xi2)/x - (Pi2*xi2)/x - (23.22222222222222*xi4)/x - (4*d1*xi4)/x - (6*d2*xi4)/x - (2*d3*xi4)/x + (4*d4*xi4)/x - (4*d5*xi4)/x + (3*l1*xi4)/x + (9.666666666666666*l2*xi4)/x - (7.666666666666667*l3*xi4)/x - (6*l2*l3*xi4)/x + (2*l4*xi4)/x + (4*l3*l4*xi4)/x - (l5*xi4)/x + (4*l6*xi4)/x - (2*l7*xi4)/x + (3*l2p2*xi4)/x + (l3p2*xi4)/x - (Pi2*xi4)/x + 16.444444444444443*x - 4*d1*x - 6*d2*x - 2*d3*x + 4*d4*x - 4*d5*x + 22.666666666666668*l2*x - 20*l3*x - 6*l2*l3*x + 4*l3*l4*x + 3*l2p2*x + l3p2*x - Pi2*x + 23.11111111111111*xi2*x - 4*d1*xi2*x - 6*d2*xi2*x - 2*d3*xi2*x + 4*d4*xi2*x - 4*d5*xi2*x + 22.666666666666668*l2*xi2*x - 20.666666666666668*l3*xi2*x - 6*l2*l3*xi2*x + 2*l4*xi2*x + 4*l3*l4*xi2*x + 2*l6*xi2*x + 3*l2p2*xi2*x + l3p2*xi2*x - Pi2*xi2*x + 26.91111111111111*xi4*x - 4*d1*xi4*x - 6*d2*xi4*x - 2*d3*xi4*x + 4*d4*xi4*x - 4*d5*xi4*x + 22.666666666666668*l2*xi4*x - 21.266666666666666*l3*xi4*x - 6*l2*l3*xi4*x + 3*l4*xi4*x + 4*l3*l4*xi4*x + 3*l6*xi4*x + 3*l2p2*xi4*x + l3p2*xi4*x - Pi2*xi4*x;
    }

    double Pgpd1gq_CFTFnf_small(double const& x, double const& xi)
    {
      const double xi2 = xi * xi;
      const double xi4 = xi2 * xi2;
      const double l1 = log(1 - x);
      return 17.77777777777778 + 10.666666666666666*l1 + 23.11111111111111*xi2 + 10.666666666666666*l1*xi2 + 25.77777777777778*xi4 + 10.666666666666666*l1*xi4 - 17.77777777777778/x - (10.666666666666666*l1)/x - (8.88888888888889*xi2)/x - (5.333333333333333*l1*xi2)/x - (8.88888888888889*xi4)/x - (5.333333333333333*l1*xi4)/x - 14.222222222222221*x - 5.333333333333333*l1*x - 16.88888888888889*xi2*x - 5.333333333333333*l1*xi2*x - 18.22222222222222*xi4*x - 5.333333333333333*l1*xi4*x;
    }

    double Pgpd1gg_CA2_small(double const& x, double const& xi)
    {
      const double x2 = x * x;
      const double x3 = x * x2;
      const double x4 = x * x3;
      const double x5 = pow(x, 5);
      const double xi2 = xi * xi;
      const double xi4 = xi2 * xi2;
      const double l1 = log(1 - (-1 + x)/x);
      const double l2 = log(1 - x);
      const double l3 = log(x);
      const double l4 = log(1 + x);
      const double l5 = log(1 - x/(-1 + x));
      const double l6 = log(1 - 1/(1 + x));
      const double l7 = log(1 - x/(1 + x));
      const double d1 = dilog(1 - x);
      const double d2 = dilog((-1 + x)/x);
      const double d3 = dilog(x/(-1 + x));
      const double d4 = dilog(1/(1 + x));
      const double d5 = dilog(x/(1 + x));
      const double l2p2 = l2 * l2;
      const double l3p2 = l3 * l3;
      return -24.22222222222222/((-1 + x)*(1 + x)) - (8*d1)/((-1 + x)*(1 + x)) - (12*d2)/((-1 + x)*(1 + x)) - (4*d3)/((-1 + x)*(1 + x)) - (8*d4)/((-1 + x)*(1 + x)) + (8*d5)/((-1 + x)*(1 + x)) + (33.333333333333336*l3)/((-1 + x)*(1 + x)) - (12*l2*l3)/((-1 + x)*(1 + x)) - (8*l3*l4)/((-1 + x)*(1 + x)) - (2*l2p2)/((-1 + x)*(1 + x)) - (14*l3p2)/((-1 + x)*(1 + x)) - (2*Pi2)/((-1 + x)*(1 + x)) - (5.555555555555555*x2)/((-1 + x)*(1 + x)) + (8*d1*x2)/((-1 + x)*(1 + x)) + (12*d2*x2)/((-1 + x)*(1 + x)) + (4*d3*x2)/((-1 + x)*(1 + x)) + (8*d4*x2)/((-1 + x)*(1 + x)) - (8*d5*x2)/((-1 + x)*(1 + x)) + (25.333333333333332*l3*x2)/((-1 + x)*(1 + x)) + (12*l2*l3*x2)/((-1 + x)*(1 + x)) + (8*l3*l4*x2)/((-1 + x)*(1 + x)) + (2*l2p2*x2)/((-1 + x)*(1 + x)) + (14*l3p2*x2)/((-1 + x)*(1 + x)) + (2*Pi2*x2)/((-1 + x)*(1 + x)) - (24.22222222222222*x3)/((-1 + x)*(1 + x)) - (8*d1*x3)/((-1 + x)*(1 + x)) - (12*d2*x3)/((-1 + x)*(1 + x)) - (4*d3*x3)/((-1 + x)*(1 + x)) + (8*d4*x3)/((-1 + x)*(1 + x)) - (8*d5*x3)/((-1 + x)*(1 + x)) + (14.666666666666666*l3*x3)/((-1 + x)*(1 + x)) - (12*l2*l3*x3)/((-1 + x)*(1 + x)) + (8*l3*l4*x3)/((-1 + x)*(1 + x)) - (2*l2p2*x3)/((-1 + x)*(1 + x)) + (10*l3p2*x3)/((-1 + x)*(1 + x)) - (2*Pi2*x3)/((-1 + x)*(1 + x)) + (8*d1*x4)/((-1 + x)*(1 + x)) + (12*d2*x4)/((-1 + x)*(1 + x)) + (4*d3*x4)/((-1 + x)*(1 + x)) + (8*d4*x4)/((-1 + x)*(1 + x)) - (8*d5*x4)/((-1 + x)*(1 + x)) - (58.666666666666664*l3*x4)/((-1 + x)*(1 + x)) + (12*l2*l3*x4)/((-1 + x)*(1 + x)) + (8*l3*l4*x4)/((-1 + x)*(1 + x)) + (2*l2p2*x4)/((-1 + x)*(1 + x)) - (2*l3p2*x4)/((-1 + x)*(1 + x)) + (2*Pi2*x4)/((-1 + x)*(1 + x)) - (17.555555555555557*xi2)/((-1 + x)*(1 + x)) - (24*d1*xi2)/((-1 + x)*(1 + x)) - (36*d2*xi2)/((-1 + x)*(1 + x)) - (12*d3*xi2)/((-1 + x)*(1 + x)) - (24*d4*xi2)/((-1 + x)*(1 + x)) + (24*d5*xi2)/((-1 + x)*(1 + x)) - (6*l1*xi2)/((-1 + x)*(1 + x)) - (14*l2*xi2)/((-1 + x)*(1 + x)) + (60.666666666666664*l3*xi2)/((-1 + x)*(1 + x)) - (36*l2*l3*xi2)/((-1 + x)*(1 + x)) - (8*l4*xi2)/((-1 + x)*(1 + x)) - (24*l3*l4*xi2)/((-1 + x)*(1 + x)) + (2*l5*xi2)/((-1 + x)*(1 + x)) - (4*l6*xi2)/((-1 + x)*(1 + x)) - (4*l7*xi2)/((-1 + x)*(1 + x)) - (6*l2p2*xi2)/((-1 + x)*(1 + x)) - (42*l3p2*xi2)/((-1 + x)*(1 + x)) - (6*Pi2*xi2)/((-1 + x)*(1 + x)) - (5.111111111111111*xi2)/(x2*(-1 + x)*(1 + x)) + (6*l1*xi2)/(x2*(-1 + x)*(1 + x)) + (6*l2*xi2)/(x2*(-1 + x)*(1 + x)) + (3.3333333333333335*l3*xi2)/(x2*(-1 + x)*(1 + x)) + (4*l4*xi2)/(x2*(-1 + x)*(1 + x)) - (2*l5*xi2)/(x2*(-1 + x)*(1 + x)) + (4*l7*xi2)/(x2*(-1 + x)*(1 + x)) + (25.973333333333333*x2*xi2)/((-1 + x)*(1 + x)) + (8*d1*x2*xi2)/((-1 + x)*(1 + x)) + (12*d2*x2*xi2)/((-1 + x)*(1 + x)) + (4*d3*x2*xi2)/((-1 + x)*(1 + x)) + (8*d4*x2*xi2)/((-1 + x)*(1 + x)) - (8*d5*x2*xi2)/((-1 + x)*(1 + x)) - (6*l1*x2*xi2)/((-1 + x)*(1 + x)) + (2*l2*x2*xi2)/((-1 + x)*(1 + x)) + (68.13333333333334*l3*x2*xi2)/((-1 + x)*(1 + x)) + (12*l2*l3*x2*xi2)/((-1 + x)*(1 + x)) + (8*l3*l4*x2*xi2)/((-1 + x)*(1 + x)) + (2*l5*x2*xi2)/((-1 + x)*(1 + x)) + (4*l6*x2*xi2)/((-1 + x)*(1 + x)) - (4*l7*x2*xi2)/((-1 + x)*(1 + x)) + (2*l2p2*x2*xi2)/((-1 + x)*(1 + x)) + (46*l3p2*x2*xi2)/((-1 + x)*(1 + x)) + (2*Pi2*x2*xi2)/((-1 + x)*(1 + x)) - (0.64*xi2)/(x3*(-1 + x)*(1 + x)) - (6*l1*xi2)/(x3*(-1 + x)*(1 + x)) - (6*l2*xi2)/(x3*(-1 + x)*(1 + x)) - (6*l3*xi2)/(x3*(-1 + x)*(1 + x)) + (4*l4*xi2)/(x3*(-1 + x)*(1 + x)) + (2*l5*xi2)/(x3*(-1 + x)*(1 + x)) + (4*l7*xi2)/(x3*(-1 + x)*(1 + x)) - (45.55555555555556*x3*xi2)/((-1 + x)*(1 + x)) - (16*d1*x3*xi2)/((-1 + x)*(1 + x)) - (24*d2*x3*xi2)/((-1 + x)*(1 + x)) - (8*d3*x3*xi2)/((-1 + x)*(1 + x)) + (16*d4*x3*xi2)/((-1 + x)*(1 + x)) - (16*d5*x3*xi2)/((-1 + x)*(1 + x)) - (8*l2*x3*xi2)/((-1 + x)*(1 + x)) + (30.666666666666668*l3*x3*xi2)/((-1 + x)*(1 + x)) - (24*l2*l3*x3*xi2)/((-1 + x)*(1 + x)) + (4*l4*x3*xi2)/((-1 + x)*(1 + x)) + (16*l3*l4*x3*xi2)/((-1 + x)*(1 + x)) + (4*l6*x3*xi2)/((-1 + x)*(1 + x)) - (4*l2p2*x3*xi2)/((-1 + x)*(1 + x)) + (20*l3p2*x3*xi2)/((-1 + x)*(1 + x)) - (4*Pi2*x3*xi2)/((-1 + x)*(1 + x)) - (3.3066666666666666*x4*xi2)/((-1 + x)*(1 + x)) + (16*d1*x4*xi2)/((-1 + x)*(1 + x)) + (24*d2*x4*xi2)/((-1 + x)*(1 + x)) + (8*d3*x4*xi2)/((-1 + x)*(1 + x)) + (16*d4*x4*xi2)/((-1 + x)*(1 + x)) - (16*d5*x4*xi2)/((-1 + x)*(1 + x)) + (8*l2*x4*xi2)/((-1 + x)*(1 + x)) - (126.13333333333334*l3*x4*xi2)/((-1 + x)*(1 + x)) + (24*l2*l3*x4*xi2)/((-1 + x)*(1 + x)) + (4*l4*x4*xi2)/((-1 + x)*(1 + x)) + (16*l3*l4*x4*xi2)/((-1 + x)*(1 + x)) + (4*l6*x4*xi2)/((-1 + x)*(1 + x)) + (4*l2p2*x4*xi2)/((-1 + x)*(1 + x)) - (4*l3p2*x4*xi2)/((-1 + x)*(1 + x)) + (4*Pi2*x4*xi2)/((-1 + x)*(1 + x)) - (55.85333333333333*xi4)/((-1 + x)*(1 + x)) - (32*d1*xi4)/((-1 + x)*(1 + x)) - (48*d2*xi4)/((-1 + x)*(1 + x)) - (16*d3*xi4)/((-1 + x)*(1 + x)) - (32*d4*xi4)/((-1 + x)*(1 + x)) + (32*d5*xi4)/((-1 + x)*(1 + x)) - (9*l1*xi4)/((-1 + x)*(1 + x)) - (37*l2*xi4)/((-1 + x)*(1 + x)) + (77.26666666666667*l3*xi4)/((-1 + x)*(1 + x)) - (48*l2*l3*xi4)/((-1 + x)*(1 + x)) - (20*l4*xi4)/((-1 + x)*(1 + x)) - (32*l3*l4*xi4)/((-1 + x)*(1 + x)) + (3*l5*xi4)/((-1 + x)*(1 + x)) - (14*l6*xi4)/((-1 + x)*(1 + x)) - (6*l7*xi4)/((-1 + x)*(1 + x)) - (8*l2p2*xi4)/((-1 + x)*(1 + x)) - (72*l3p2*xi4)/((-1 + x)*(1 + x)) - (8*Pi2*xi4)/((-1 + x)*(1 + x)) + (0.1111111111111111*xi4)/(x2*(-1 + x)*(1 + x)) + (15*l1*xi4)/(x2*(-1 + x)*(1 + x)) + (15*l2*xi4)/(x2*(-1 + x)*(1 + x)) + (7.266666666666667*l3*xi4)/(x2*(-1 + x)*(1 + x)) + (10*l4*xi4)/(x2*(-1 + x)*(1 + x)) - (5*l5*xi4)/(x2*(-1 + x)*(1 + x)) + (10*l7*xi4)/(x2*(-1 + x)*(1 + x)) + (65.36843537414966*x2*xi4)/((-1 + x)*(1 + x)) + (8*d1*x2*xi4)/((-1 + x)*(1 + x)) + (12*d2*x2*xi4)/((-1 + x)*(1 + x)) + (4*d3*x2*xi4)/((-1 + x)*(1 + x)) + (8*d4*x2*xi4)/((-1 + x)*(1 + x)) - (8*d5*x2*xi4)/((-1 + x)*(1 + x)) - (12*l1*x2*xi4)/((-1 + x)*(1 + x)) + (114.64761904761905*l3*x2*xi4)/((-1 + x)*(1 + x)) + (12*l2*l3*x2*xi4)/((-1 + x)*(1 + x)) - (2*l4*x2*xi4)/((-1 + x)*(1 + x)) + (8*l3*l4*x2*xi4)/((-1 + x)*(1 + x)) + (4*l5*x2*xi4)/((-1 + x)*(1 + x)) + (6*l6*x2*xi4)/((-1 + x)*(1 + x)) - (8*l7*x2*xi4)/((-1 + x)*(1 + x)) + (2*l2p2*x2*xi4)/((-1 + x)*(1 + x)) + (78*l3p2*x2*xi4)/((-1 + x)*(1 + x)) + (2*Pi2*x2*xi4)/((-1 + x)*(1 + x)) - (2.747120181405896*xi4)/(x3*(-1 + x)*(1 + x)) - (9*l1*xi4)/(x3*(-1 + x)*(1 + x)) - (9*l2*xi4)/(x3*(-1 + x)*(1 + x)) - (6.333333333333333*l3*xi4)/(x3*(-1 + x)*(1 + x)) + (6*l4*xi4)/(x3*(-1 + x)*(1 + x)) + (3*l5*xi4)/(x3*(-1 + x)*(1 + x)) + (6*l7*xi4)/(x3*(-1 + x)*(1 + x)) - (64.33333333333333*x3*xi4)/((-1 + x)*(1 + x)) - (24*d1*x3*xi4)/((-1 + x)*(1 + x)) - (36*d2*x3*xi4)/((-1 + x)*(1 + x)) - (12*d3*x3*xi4)/((-1 + x)*(1 + x)) + (24*d4*x3*xi4)/((-1 + x)*(1 + x)) - (24*d5*x3*xi4)/((-1 + x)*(1 + x)) - (20*l2*x3*xi4)/((-1 + x)*(1 + x)) + (48.4*l3*x3*xi4)/((-1 + x)*(1 + x)) - (36*l2*l3*x3*xi4)/((-1 + x)*(1 + x)) + (10*l4*x3*xi4)/((-1 + x)*(1 + x)) + (24*l3*l4*x3*xi4)/((-1 + x)*(1 + x)) + (10*l6*x3*xi4)/((-1 + x)*(1 + x)) - (6*l2p2*x3*xi4)/((-1 + x)*(1 + x)) + (30*l3p2*x3*xi4)/((-1 + x)*(1 + x)) - (6*Pi2*x3*xi4)/((-1 + x)*(1 + x)) - (2.7777777777777777*xi4)/(x4*(-1 + x)*(1 + x)) + (3*l1*xi4)/(x4*(-1 + x)*(1 + x)) + (3*l2*xi4)/(x4*(-1 + x)*(1 + x)) + (2.7333333333333334*l3*xi4)/(x4*(-1 + x)*(1 + x)) + (2*l4*xi4)/(x4*(-1 + x)*(1 + x)) - (l5*xi4)/(x4*(-1 + x)*(1 + x)) + (2*l7*xi4)/(x4*(-1 + x)*(1 + x)) - (6.84843537414966*x4*xi4)/((-1 + x)*(1 + x)) + (24*d1*x4*xi4)/((-1 + x)*(1 + x)) + (36*d2*x4*xi4)/((-1 + x)*(1 + x)) + (12*d3*x4*xi4)/((-1 + x)*(1 + x)) + (24*d4*x4*xi4)/((-1 + x)*(1 + x)) - (24*d5*x4*xi4)/((-1 + x)*(1 + x)) + (20*l2*x4*xi4)/((-1 + x)*(1 + x)) - (198.9142857142857*l3*x4*xi4)/((-1 + x)*(1 + x)) + (36*l2*l3*x4*xi4)/((-1 + x)*(1 + x)) + (10*l4*x4*xi4)/((-1 + x)*(1 + x)) + (24*l3*l4*x4*xi4)/((-1 + x)*(1 + x)) + (10*l6*x4*xi4)/((-1 + x)*(1 + x)) + (6*l2p2*x4*xi4)/((-1 + x)*(1 + x)) - (6*l3p2*x4*xi4)/((-1 + x)*(1 + x)) + (6*Pi2*x4*xi4)/((-1 + x)*(1 + x)) - (0.23510204081632652*xi4)/(x5*(-1 + x)*(1 + x)) - (3*l1*xi4)/(x5*(-1 + x)*(1 + x)) - (3*l2*xi4)/(x5*(-1 + x)*(1 + x)) - (3*l3*xi4)/(x5*(-1 + x)*(1 + x)) + (2*l4*xi4)/(x5*(-1 + x)*(1 + x)) + (l5*xi4)/(x5*(-1 + x)*(1 + x)) + (2*l7*xi4)/(x5*(-1 + x)*(1 + x)) + (8*d1)/((-1 + x)*x*(1 + x)) + (12*d2)/((-1 + x)*x*(1 + x)) + (4*d3)/((-1 + x)*x*(1 + x)) - (8*d4)/((-1 + x)*x*(1 + x)) + (8*d5)/((-1 + x)*x*(1 + x)) + (12*l2*l3)/((-1 + x)*x*(1 + x)) - (8*l3*l4)/((-1 + x)*x*(1 + x)) + (2*l2p2)/((-1 + x)*x*(1 + x)) + (6*l3p2)/((-1 + x)*x*(1 + x)) + (2*Pi2)/((-1 + x)*x*(1 + x)) + (23.75111111111111*xi2)/((-1 + x)*x*(1 + x)) + (8*d1*xi2)/((-1 + x)*x*(1 + x)) + (12*d2*xi2)/((-1 + x)*x*(1 + x)) + (4*d3*xi2)/((-1 + x)*x*(1 + x)) - (8*d4*xi2)/((-1 + x)*x*(1 + x)) + (8*d5*xi2)/((-1 + x)*x*(1 + x)) - (6*l1*xi2)/((-1 + x)*x*(1 + x)) + (2*l2*xi2)/((-1 + x)*x*(1 + x)) - (32.666666666666664*l3*xi2)/((-1 + x)*x*(1 + x)) + (12*l2*l3*xi2)/((-1 + x)*x*(1 + x)) - (8*l3*l4*xi2)/((-1 + x)*x*(1 + x)) + (2*l5*xi2)/((-1 + x)*x*(1 + x)) - (4*l6*xi2)/((-1 + x)*x*(1 + x)) + (4*l7*xi2)/((-1 + x)*x*(1 + x)) + (2*l2p2*xi2)/((-1 + x)*x*(1 + x)) - (10*l3p2*xi2)/((-1 + x)*x*(1 + x)) + (2*Pi2*xi2)/((-1 + x)*x*(1 + x)) + (29.204444444444444*xi4)/((-1 + x)*x*(1 + x)) + (16*d1*xi4)/((-1 + x)*x*(1 + x)) + (24*d2*xi4)/((-1 + x)*x*(1 + x)) + (8*d3*xi4)/((-1 + x)*x*(1 + x)) - (16*d4*xi4)/((-1 + x)*x*(1 + x)) + (16*d5*xi4)/((-1 + x)*x*(1 + x)) - (3*l1*xi4)/((-1 + x)*x*(1 + x)) + (9*l2*xi4)/((-1 + x)*x*(1 + x)) - (66.33333333333333*l3*xi4)/((-1 + x)*x*(1 + x)) + (24*l2*l3*xi4)/((-1 + x)*x*(1 + x)) - (4*l4*xi4)/((-1 + x)*x*(1 + x)) - (16*l3*l4*xi4)/((-1 + x)*x*(1 + x)) + (l5*xi4)/((-1 + x)*x*(1 + x)) - (6*l6*xi4)/((-1 + x)*x*(1 + x)) + (2*l7*xi4)/((-1 + x)*x*(1 + x)) + (4*l2p2*xi4)/((-1 + x)*x*(1 + x)) - (20*l3p2*xi4)/((-1 + x)*x*(1 + x)) + (4*Pi2*xi4)/((-1 + x)*x*(1 + x)) - (5.555555555555555*x)/((-1 + x)*(1 + x)) + (8*d1*x)/((-1 + x)*(1 + x)) + (12*d2*x)/((-1 + x)*(1 + x)) + (4*d3*x)/((-1 + x)*(1 + x)) - (8*d4*x)/((-1 + x)*(1 + x)) + (8*d5*x)/((-1 + x)*(1 + x)) - (14.666666666666666*l3*x)/((-1 + x)*(1 + x)) + (12*l2*l3*x)/((-1 + x)*(1 + x)) - (8*l3*l4*x)/((-1 + x)*(1 + x)) + (2*l2p2*x)/((-1 + x)*(1 + x)) - (10*l3p2*x)/((-1 + x)*(1 + x)) + (2*Pi2*x)/((-1 + x)*(1 + x)) + (22.444444444444443*xi2*x)/((-1 + x)*(1 + x)) + (8*d1*xi2*x)/((-1 + x)*(1 + x)) + (12*d2*xi2*x)/((-1 + x)*(1 + x)) + (4*d3*xi2*x)/((-1 + x)*(1 + x)) - (8*d4*xi2*x)/((-1 + x)*(1 + x)) + (8*d5*xi2*x)/((-1 + x)*(1 + x)) + (6*l1*xi2*x)/((-1 + x)*(1 + x)) + (14*l2*xi2*x)/((-1 + x)*(1 + x)) + (6*l3*xi2*x)/((-1 + x)*(1 + x)) + (12*l2*l3*xi2*x)/((-1 + x)*(1 + x)) - (8*l4*xi2*x)/((-1 + x)*(1 + x)) - (8*l3*l4*xi2*x)/((-1 + x)*(1 + x)) - (2*l5*xi2*x)/((-1 + x)*(1 + x)) - (4*l6*xi2*x)/((-1 + x)*(1 + x)) - (4*l7*xi2*x)/((-1 + x)*(1 + x)) + (2*l2p2*xi2*x)/((-1 + x)*(1 + x)) - (10*l3p2*xi2*x)/((-1 + x)*(1 + x)) + (2*Pi2*xi2*x)/((-1 + x)*(1 + x)) + (38.111111111111114*xi4*x)/((-1 + x)*(1 + x)) + (8*d1*xi4*x)/((-1 + x)*(1 + x)) + (12*d2*xi4*x)/((-1 + x)*(1 + x)) + (4*d3*xi4*x)/((-1 + x)*(1 + x)) - (8*d4*xi4*x)/((-1 + x)*(1 + x)) + (8*d5*xi4*x)/((-1 + x)*(1 + x)) + (12*l1*xi4*x)/((-1 + x)*(1 + x)) + (24*l2*xi4*x)/((-1 + x)*(1 + x)) + (26.266666666666666*l3*xi4*x)/((-1 + x)*(1 + x)) + (12*l2*l3*xi4*x)/((-1 + x)*(1 + x)) - (14*l4*xi4*x)/((-1 + x)*(1 + x)) - (8*l3*l4*xi4*x)/((-1 + x)*(1 + x)) - (4*l5*xi4*x)/((-1 + x)*(1 + x)) - (6*l6*xi4*x)/((-1 + x)*(1 + x)) - (8*l7*xi4*x)/((-1 + x)*(1 + x)) + (2*l2p2*xi4*x)/((-1 + x)*(1 + x)) - (10*l3p2*xi4*x)/((-1 + x)*(1 + x)) + (2*Pi2*xi4*x)/((-1 + x)*(1 + x));
    }

    double Pgpd1gg_CATFnf_small(double const& x, double const& xi)
    {
      const double x2 = x * x;
      const double x3 = x * x2;
      const double x4 = x * x3;
      const double xi2 = xi * xi;
      const double xi4 = xi2 * xi2;
      const double l1 = log(x);
      return 34.666666666666664*xi2 - 16*l1*xi2 - (0.8888888888888888*xi2)/x2 + 40.888888888888886*x2*xi2 + 43.111111111111114*xi4 - 26.666666666666668*l1*xi4 - (2.6666666666666665*xi4)/x2 + 61.333333333333336*x2*xi4 + (0.4444444444444444*xi4)/x3 - (0.08888888888888889*xi4)/x4 - 37.333333333333336/(-1 + x) + (5.333333333333333*l1)/(-1 + x) - (37.333333333333336*x2)/(-1 + x) - (5.333333333333333*l1*x2)/(-1 + x) + (20.444444444444443*x3)/(-1 + x) - (24*xi2)/x - (5.333333333333333*l1*xi2)/x - (35.55555555555556*xi4)/x - (10.666666666666666*l1*xi4)/x + 20.444444444444443/((-1 + x)*x) - 32.888888888888886*xi2*x - 10.666666666666666*l1*xi2*x - 48.8*xi4*x - 16*l1*xi4*x + (42.666666666666664*x)/(-1 + x);
    }

    double Pgpd1gg_CFTFnf_small(double const& x, double const& xi)
    {
      const double x2 = x * x;
      const double x3 = x * x2;
      const double x4 = x * x3;
      const double xi2 = xi * xi;
      const double xi4 = xi2 * xi2;
      const double l1 = log(x);
      const double l1p2 = l1 * l1;
      return -64 - 24*l1 - 8*l1p2 + 26.666666666666668*x2 - 100*xi2 - 80*l1*xi2 - 24*l1p2*xi2 - (1.3333333333333333*xi2)/x2 - (2.6666666666666665*l1*xi2)/x2 + 53.333333333333336*x2*xi2 - 142.66666666666666*xi4 - 137.33333333333334*l1*xi4 - 40*l1p2*xi4 - (5.333333333333333*xi4)/x2 - (8*l1*xi4)/x2 + 80*x2*xi4 - (1.3333333333333333*xi4)/x3 + (1.3333333333333333*l1*xi4)/x3 + (0.8*xi4)/x4 - (0.26666666666666666*l1*xi4)/x4 + 5.333333333333333/x - (25.333333333333332*xi2)/x - (32*l1*xi2)/x - (8*l1p2*xi2)/x - (48*xi4)/x - (61.333333333333336*l1*xi4)/x - (16*l1p2*xi4)/x + 32*x - 40*l1*x - 8*l1p2*x + 73.33333333333333*xi2*x - 77.33333333333333*l1*xi2*x - 16*l1p2*xi2*x + 116.53333333333333*xi4*x - 114.4*l1*xi4*x - 24*l1p2*xi4*x;
    }
  }
  // END generated small-xi series

  namespace
  {
    // Singlet kernels at y != 1
    double Pgpd1ps_ker(double const& y, double const& kappa, int const& nf)
    {
      if (kappa < 1 && y >= 1)
        return 0;
      if (kappa < 1e-2)
        return 2 * nf * CF * TR * Pgpd1ps_CFTF_small(y, kappa * y);
      return 2 * nf * AcrossKappaYOne(&TwoLoopKernels::ps, y, kappa, nf);
    }
    double Pgpd1qg_ker(double const& y, double const& kappa, int const& nf)
    {
      if (kappa < 1 && y >= 1)
        return 0;
      if (kappa < 1e-2)
        return 2 * nf * TR * ( CF * Pgpd1qg_TFCF_small(y, kappa * y) + CA * Pgpd1qg_TFCA_small(y, kappa * y) );
      return 2 * nf * AcrossKappaYOne(&TwoLoopKernels::qg, y, kappa, nf);
    }
    double Pgpd1gq_ker(double const& y, double const& kappa, int const& nf)
    {
      if (kappa < 1 && y >= 1)
        return 0;
      if (kappa < 1e-2)
        return CF * CF * Pgpd1gq_CF2_small(y, kappa * y) + CF * CA * Pgpd1gq_CFCA_small(y, kappa * y) + CF * TR * nf * Pgpd1gq_CFTFnf_small(y, kappa * y);
      return AcrossKappaYOne(&TwoLoopKernels::gq, y, kappa, nf);
    }
    double Pgpd1gg_ker(double const& y, double const& kappa, int const& nf)
    {
      if (kappa < 1 && y >= 1)
        return 0;
      if (kappa < 1e-2)
        return CA * CA * Pgpd1gg_CA2_small(y, kappa * y) + CA * TR * nf * Pgpd1gg_CATFnf_small(y, kappa * y) + CF * TR * nf * Pgpd1gg_CFTFnf_small(y, kappa * y);
      return AcrossKappaYOne(&TwoLoopKernels::gg, y, kappa, nf);
    }
  }

  namespace
  {
    // Cusp and delta(1-y) coefficient of the two-loop gluon-gluon
    // kernel (the latter from the momentum sum rule; both equal to the
    // forward ones).
    double Agpd1gg(int const& nf)
    {
      return CA * CA * ( 268. / 9 - 8 * zeta2 ) - 80. / 9 * CA * TR * nf;
    }
    double Cgpd1gg(int const& nf)
    {
      return CA * CA * ( 32. / 3 + 12 * zeta3 ) - 16. / 3 * CA * TR * nf - 4 * CF * TR * nf;
    }
    // kappa = 1 (see KappaOne): finite part D0 of the delta(1 - y)
    // coefficient generated by the corner. At kappa = 1 the kernel is
    // (A/2) [1/(1 - y)]_+ + (c0 - (A/2) ln2 + D0) delta(1 - y) +
    // regular.
    double Dgpd1gg(int const& nf)
    {
      return CA * CA * ( - 134. / 9 - 4 * zeta3 ) + 40. / 9 * CA * TR * nf;
    }
  }

  //_________________________________________________________________________________
  Pgpd1ps::Pgpd1ps(int const& nf, double const& xi):
    Expression(1 / xi),
    _nf(nf)
  {
  }
  double Pgpd1ps::Regular(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    // kappa = 1: line value (no corner terms)
    if (KappaOne(kappa))
      return (y < 1 ? 2 * _nf * CF * TR * Pgpd1ps_CFTF_line(y) : 0);
    return Pgpd1ps_ker(y, kappa, _nf);
  }

  //_________________________________________________________________________________
  Pgpd1qg::Pgpd1qg(int const& nf, double const& xi):
    Expression(1 / xi),
    _nf(nf)
  {
  }
  double Pgpd1qg::Regular(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return (y < 1 ? 2 * _nf * TR * ( CF * Pgpd1qg_TFCF_line(y) + CA * Pgpd1qg_TFCA_line(y) ) : 0) - Singular(y);
    return Pgpd1qg_ker(y, kappa, _nf);
  }
  double Pgpd1qg::Singular(double const& y) const
  {
    // kappa = 1 only: [(2 ln(1 - y) - 2 (1 + ln2)) / (1 - y)]_+ for T_F
    // C_F, opposite for T_F C_A
    const double kappa = 1 / _eta / _extvar;
    if (!KappaOne(kappa) || y > 1)
      return 0;
    return 2 * _nf * TR * ( CF - CA ) * 2 * ( log(1 - y) - 1 - log(2.) ) / ( 1 - y );
  }
  double Pgpd1qg::Local(double const& y) const
  {
    // kappa = 1 only: local part of the +-distribution and the finite
    // delta(1 - y) coefficient generated by the corner (no ln(1 -
    // kappa) left)
    const double kappa = 1 / _eta / _extvar;
    if (!KappaOne(kappa))
      return 0;
    const double l  = log(1 - y);
    const double l2 = log(2.);
    return 2 * _nf * TR * ( ( CF - CA ) * ( l * l - 2 * ( 1 + l2 ) * l )
                            + CF * ( 7 - 2 * Pi2 / 3 + 2 * l2 + l2 * l2 ) + CA * ( 2 * Pi2 / 3 - 2 * l2 - l2 * l2 ) );
  }

  //_________________________________________________________________________________
  Pgpd1gq::Pgpd1gq(int const& nf, double const& xi):
    Expression(1 / xi),
    _nf(nf)
  {
  }
  double Pgpd1gq::Regular(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    // kappa = 1: line value (no corner terms)
    if (KappaOne(kappa))
      return (y < 1 ? CF * CF * Pgpd1gq_CF2_line(y) + CF * CA * Pgpd1gq_CFCA_line(y) + CF * TR * _nf * Pgpd1gq_CFTFnf_line(y) : 0);
    return Pgpd1gq_ker(y, kappa, _nf);
  }

  //_________________________________________________________________________________
  Pgpd1gg::Pgpd1gg(int const& nf, double const& xi):
    Expression(1 / xi),
    _nf(nf)
  {
  }
  double Pgpd1gg::Regular(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return (y < 1 ? CA * CA * Pgpd1gg_CA2_line(y) + CA * TR * _nf * Pgpd1gg_CATFnf_line(y) + CF * TR * _nf * Pgpd1gg_CFTFnf_line(y) : 0)
             - Singular(y);
    // near y = 1: series of the regular part (see NearOne)
    if (NearOne(y, kappa))
      return CA * CA * Pgpd1gg_CA2_near1(y, kappa) + CA * TR * _nf * Pgpd1gg_CATFnf_near1(y, kappa) + CF * TR * _nf * Pgpd1gg_CFTFnf_near1(y, kappa);
    return Pgpd1gg_ker(y, kappa, _nf) - Singular(y);
  }
  double Pgpd1gg::Singular(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return (y <= 1 ? Agpd1gg(_nf) / 2 / ( 1 - y ) : 0);
    return Agpd1gg(_nf) * ( (y <= 1 ? 1 : 0) - (kappa > 1 ? 0.5 : 0) ) / ( 1 - y );
  }
  double Pgpd1gg::Local(double const& y) const
  {
    const double kappa = 1 / _eta / _extvar;
    const double A     = Agpd1gg(_nf);
    if (KappaOne(kappa))
      return A / 2 * log(1 - y) + Cgpd1gg(_nf) - A / 2 * log(2.) + Dgpd1gg(_nf);
    return A * log(1 - y) + Cgpd1gg(_nf) - A / 2 * log(std::abs(1 - kappa * kappa));
  }
  double Pgpd1gg::LocalPP(double const& c, double const& d) const
  {
    const double kappa = 1 / _eta / _extvar;
    if (KappaOne(kappa))
      return 0;
    return ( kappa > 1 ? - Agpd1gg(_nf) / 2 * ( log(1 - c) - (d > 1 ? log(d - 1) : 0) ) : 0 );
  }
}
