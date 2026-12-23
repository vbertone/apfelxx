//
// APFEL++ 2017
//
// Author: Valerio Bertone: valerio.bertone@cern.ch
//

#include "apfel/massivecoefficientfunctionsunp_sl.h"
#include "apfel/betaqcd.h"
#include "apfel/constants.h"
#include "apfel/specialfunctions.h"
#include "apfel/integrator.h"
#include "apfel/tools.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <mutex>
#include <vector>

namespace apfel
{
  //_________________________________________________________________________________
  Cm21gNC::Cm21gNC(double const& eta):
    Expression(),
    _eta(eta)
  {
  }
  double Cm21gNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    /*
    const double eta = this->_eta;
    const double z   = eta * x;
    double xi  = 4 * eta / ( 1 - eta );
    double wr  = xi * ( 1 / z - 1 ) / 4 - 1;
    const double cm21g = xi * c2log_(&wr, &xi) / z / M_PI;
    return _eta * cm21g;
    */
    const double eta   = this->_eta;
    const double z     = eta * x;
    const double z2    = z * z;
    const double epsi  = ( 1 - eta ) / eta / 4;
    const double epsi2 = epsi * epsi;
    const double v     = sqrt( 1 - 4 * epsi * z / ( 1 - z ));
    return _eta * 4 * TR * ( ( z2 + ( 1 - z ) * ( 1 - z ) + 4 * epsi * z * ( 1 - 3 * z )
                               - 8 * epsi2 * z2 ) * log( ( 1 + v ) / ( 1 - v ) )
                             + ( 8 * z * ( 1 - z ) - 1 - 4 * epsi * z * ( 1 - z ) ) * v );
  }

  //_________________________________________________________________________________
  CmL1gNC::CmL1gNC(double const& eta):
    Expression(),
    _eta(eta)
  {
  }
  double CmL1gNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    /*
    const double eta = this->_eta;
    const double z   = eta * x;
    double xi  = 4 * eta / ( 1 - eta );
    double wr  = xi * ( 1 / z - 1 ) / 4 - 1;
    const double cml1g = xi * cllog_(&wr, &xi) / z / M_PI;
    return _eta * cml1g;
    */
    const double eta  = this->_eta;
    const double z    = eta * x;
    const double z2   = z * z;
    const double epsi = ( 1 - eta ) / eta / 4;
    const double v    = sqrt( 1 - 4 * z / ( 1 - z ) * epsi );
    return _eta * 4 * TR * ( - 8 * epsi * z2 * log( ( 1 + v ) / ( 1 - v ) )
                             + 4 * v * z * ( 1 - z ) );
  }

  //_________________________________________________________________________________
  Cm22nsNC::Cm22nsNC(double const& eta):
    Expression(),
    _eta(eta)
  {
    // Compute integral needed to enforce the Adler sum rule. See
    // eqs. (71) and (97) of https://arxiv.org/pdf/1001.2312.pdf.
    const Integrator Integrand{[&] (double const& y) -> double{ return Regular(y); }};
    _adler = - Integrand.integrate(0, 1, eps5);
  }
  double Cm22nsNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    /*
    const double eta = this->_eta;
    const double z   = eta * x;
    double xi  = 4 * eta / ( 1 - eta );
    double wr  = xi * ( 1 / z - 1 ) / 4 - 1;
    const double cm22ns = 16 * M_PI * xi * d2nloq_(&wr, &xi) / z;
    return _eta * cm22ns;
    */
    const double eta = this->_eta;
    const double xi  = 4 * eta / ( 1 - eta );
    const double z   = eta * x;
    const double z2  = z * z;
    const double z3  = z * z2;
    const double omz = 1 - z;
    const double zr2  = z2 / xi / xi;
    const double qr   = z / omz / xi;
    const double qr2  = qr * qr;
    const double sq1  = sqrt( 1 - 4 * z / xi / omz );
    const double sq2  = sqrt( 1 - 4 * z / xi );
    if (sq1 == sq2)
      return 0;
    const double l1   = log( ( 1 + sq1 ) / ( 1 - sq1 ) );
    const double l2   = log( ( 1 + sq2 ) / ( 1 - sq2 ) );
    const double l3   = log( ( sq2 + sq1 ) / ( sq2 - sq1 ) );
    const double dil1 = dilog( omz * ( 1 + sq1 ) / ( 1 + sq2 ) );
    const double dil2 = dilog( ( 1 - sq2 ) / ( 1 + sq1 ) );
    const double dil3 = dilog( ( 1 - sq1 ) / ( 1 + sq2 ) );
    const double dil4 = dilog( ( 1 + sq1 ) / ( 1 + sq2 ) );
    return _eta * CF * TR * ( ( 4. / 3 * ( 1 + z2 ) / omz - 16 / omz * zr2 * ( 1 - 9 * z + 9 * z2 ) )
                              * ( log( omz / z2 ) * l1 + l1 * l2 + 2 * ( - dil1 + dil2 + dil3 - dil4 ) )
                              + ( - 8. / 3 + 4 / omz + qr2 * ( 128. - 432 * z + 288 * z2 - 8 / omz ) ) * l1
                              + ( 88. / 9 + 136. / 9 * z - 152. / 9 / omz
                                  + qr * ( 464. / 9 - 512. / 3 * z + 2048. / 9 * z2 )
                                  + qr2 * ( - 832. / 9 + 6208. / 9 * z - 11392. / 9 * z2 + 6016. / 9 * z3 ) ) * l3 / sq2
                              + ( - 272. / 27 - 1244. / 27 * z + 718. / 27 / omz
                                  + qr * ( - 3424. / 27 + 15608. / 27 * z - 4304. / 9 * z2 + 20. / 27 / omz ) ) * sq1 );
  }
  double Cm22nsNC::Local(double const&) const
  {
    return _eta * _adler;
  }

  //_________________________________________________________________________________
  CmL2nsNC::CmL2nsNC(double const& eta):
    Expression(),
    _eta(eta)
  {
  }
  double CmL2nsNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    /*
    const double eta = this->_eta;
    const double z   = eta * x;
    double xi  = 4 * eta / ( 1 - eta );
    double wr  = xi * ( 1 / z - 1 ) / 4 - 1;
    const double cml2ns = 16 * M_PI * xi * dlnloq_(&wr, &xi) / z;
    return _eta * cml2ns;
    */
    const double eta = this->_eta;
    const double xi  = 4 * eta / ( 1 - eta );
    const double z   = eta * x;
    const double z2  = z * z;
    const double omz = 1 - z;
    const double zr2 = z2 / xi / xi;
    const double qr  = z / omz / xi;
    const double qr2 = qr * qr;
    const double sq1 = sqrt( 1 - 4 * z / xi / omz );
    const double sq2 = sqrt( 1 - 4 * z / xi );
    if (sq1 == sq2)
      return 0;
    const double l1   = log( ( 1 + sq1 ) / ( 1 - sq1 ) );
    const double l2   = log( ( 1 + sq2 ) / ( 1 - sq2 ) );
    const double l3   = log( ( sq2 + sq1 ) / ( sq2 - sq1 ) );
    const double dil1 = dilog( omz * ( 1 + sq1 ) / ( 1 + sq2 ) );
    const double dil2 = dilog( ( 1 - sq2 ) / ( 1 + sq1 ) );
    const double dil3 = dilog( ( 1 - sq1 ) / ( 1 + sq2 ) );
    const double dil4 = dilog( ( 1 + sq1 ) / ( 1 + sq2 ) );
    return _eta * CF * TR * ( 96 * z * zr2 * ( log( omz / z2 ) * l1 + l1 * l2 + 2 * ( - dil1 + dil2 + dil3 - dil4 ) )
                              + qr2 * ( 64 - 288 * z + 192 * z2 ) * l1
                              + z * ( 16. / 3 - 416 * z / 3 / xi + 1408 * z2 / 3 / xi / xi ) * l3 / sq2
                              + ( 16. / 3 - 400 * z / 18
                                  + z * ( - 160. / 3 + 3824 * z / 9 - 992 * z2 / 3 ) / omz / xi ) * sq1);
  }

  //_________________________________________________________________________________
  Cm22gNC::Cm22gNC(double const& eta):
    Expression(),
    _eta(eta)
  {
  }
  double Cm22gNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    const double eta = this->_eta;
    const double z   = eta * x;
    double xi = 4 * eta / ( 1 - eta );
    double wr = xi * ( 1 / z - 1 ) / 4 - 1;
    return _eta * 16 * M_PI * xi * c2nlog_(&wr, &xi) / z;
  }

  //_________________________________________________________________________________
  CmL2gNC::CmL2gNC(double const& eta):
    Expression(),
    _eta(eta)
  {
  }
  double CmL2gNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    const double eta = this->_eta;
    const double z   = eta * x;
    double xi = 4 * eta / ( 1 - eta );
    double wr = xi * ( 1 / z - 1 ) / 4 - 1;
    return _eta * 16 * M_PI * xi * clnlog_(&wr, &xi) / z;
  }

  //_________________________________________________________________________________
  Cm22psNC::Cm22psNC(double const& eta):
    Expression(),
    _eta(eta)
  {
  }
  double Cm22psNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    const double eta = this->_eta;
    const double z   = eta * x;
    double xi = 4 * eta / ( 1 - eta );
    double wr = xi * ( 1 / z - 1 ) / 4 - 1;
    return _eta * 16 * M_PI * xi * c2nloq_(&wr, &xi) / z;
  }

  //_________________________________________________________________________________
  CmL2psNC::CmL2psNC(double const& eta):
    Expression(),
    _eta(eta)
  {
  }
  double CmL2psNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    const double eta = this->_eta;
    const double z   = eta * x;
    double xi = 4 * eta / ( 1 - eta );
    double wr = xi * ( 1 / z - 1 ) / 4 - 1;
    return _eta * 16 * M_PI * xi * clnloq_(&wr, &xi) / z;
  }

  //_________________________________________________________________________________
  Cm22bargNC::Cm22bargNC(double const& eta):
    Expression(),
    _eta(eta)
  {
  }
  double Cm22bargNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    const double eta = this->_eta;
    const double z   = eta * x;
    double xi = 4 * eta / ( 1 - eta );
    double wr = xi * ( 1 / z - 1 ) / 4 - 1;
    return _eta * 16 * M_PI * xi * c2nlobarg_(&wr, &xi) / z;
  }

  //_________________________________________________________________________________
  CmL2bargNC::CmL2bargNC(double const& eta):
    Expression(),
    _eta(eta)
  {
  }
  double CmL2bargNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    const double eta = this->_eta;
    const double z   = eta * x;
    double xi = 4 * eta / ( 1 - eta );
    double wr = xi * ( 1 / z - 1 ) / 4 - 1;
    return _eta * 16 * M_PI * xi * clnlobarg_(&wr, &xi) / z;
  }

  //_________________________________________________________________________________
  Cm22barpsNC::Cm22barpsNC(double const& eta):
    Expression(),
    _eta(eta)
  {
  }
  double Cm22barpsNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    const double eta = this->_eta;
    const double z   = eta * x;
    double xi = 4 * eta / ( 1 - eta );
    double wr = xi * ( 1 / z - 1 ) / 4 - 1;
    return _eta * 16 * M_PI * xi * c2nlobarq_(&wr, &xi) / z;
  }

  //_________________________________________________________________________________
  CmL2barpsNC::CmL2barpsNC(double const& eta):
    Expression(),
    _eta(eta)
  {
  }
  double CmL2barpsNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    const double eta = this->_eta;
    const double z   = eta * x;
    double xi = 4 * eta / ( 1 - eta );
    double wr = xi * ( 1 / z - 1 ) / 4 - 1;
    return _eta * 16 * M_PI * xi * clnlobarq_(&wr, &xi) / z;
  }

  //_________________________________________________________________________________
  // Helper functions for the approximated O(as^3) coefficient
  // functions. The correspond to Eqs. (3.10) and (3.11) of
  // https://arxiv.org/pdf/1205.5727.
  //_________________________________________________________________________________
  double c0Th(double const& xi)
  {
    const double y  = sqrt(1 + 4 / xi);
    const double L1 = log(1 + xi / 2);
    const double L2 = log(2 + xi / 2);
    const double L3 = log(sqrt(xi) * ( y - 1 ) / 2);
    const double xip2 = 2 + xi;
    const double xip4 = 4 + xi;
    const double Li2 = dilog(-2 / xip2);
    return CA * ( 50 - Pi2 + 12 * L3 / y + 4 * L3 * L3 + L1 * L1 + 6 * L2
                  - 4 * L2 * L2 + 2 * Li2 + 48 / xip2 - 4 * L2 / xip2
                  + 64 * L2 / xip2 / xip2 - 128 * L2 / ( xip2 * xip2 * xip4 )
                  - 160 / xip2 / xip4 - 64 * L2 / xip2 / xip4
                  + 128 / ( xip2 * xip4 * xip4 ) - 12 * ( 4 + zeta2 ) / xip4
                  - 8 * L3 * L3 / xip4 + 64 / xip4 / xip4 )
           + CF * ( -18. - 2. / 3. * Pi2 - 24. * L3 / y - 8. * L3 * L3
                    + 2. * L1 * L1 - 6. * L2 + 4. * Li2 - 48. / xip2
                    + 8. * L2 / xip2 + 360. / xip2 / xip4
                    + 128. * L2 / xip2 / xip4 - 544. / (xip2 * xip4 * xip4)
                    + 48. * L3 * L3 / xip4 - 8. * L1 * L1 / xip4
                    + (44. + 40. * zeta2) / xip4 - 120. * L2 / xip2 / xip2
                    + 256. * L2 / (xip2 * xip2 * xip4) - 16. * Li2 / xip4
                    - 272. / xip4 / xip4 );
  }
  double c0Thbar(double const& xi)
  {
    return 4 * CA * ( 2 + log(1 + xi / 4) ) - 4 * TR / 3;
  }
  double ThExpansiong3F2(int const& nf, double const& xi, double const& z, bool const& muterms)
  {
    const double beta = sqrt(1 - 4 * z / xi / ( 1 - z ));
    const double l  = log(beta);
    const double l2 = l * l;
    const double l3 = l * l2;
    const double l4 = l * l3;
    const double Lm  = (muterms ? - log(xi) : 0);
    const double Lm2 = Lm * Lm;
    const double ln2  = log(2);
    const double ln22 = ln2 * ln2;
    const double ln23 = ln2 * ln22;
    const double c_log4 = 128 * CA * CA;
    const double c_log3 = ( 768 * ln2 - 6464 / 9. ) * CA * CA + 128. / 9. * CA * nf + 128 * CA * CA * Lm;
    const double c_log2 = ( 1728 * ln22 - 3232 * ln2 - 208 / 3. * Pi2 + 15520 / 9. ) * CA * CA
                          + ( 64. * ln2 - 640 / 9. ) * CA * nf + 16 * CA * c0Th(xi) + 32 * CA * ( CF - CA / 2 ) * Pi2 / beta
                          - ( ( - 512 * ln2 + 1136 / 3. ) * CA * CA - 32 / 3. * CA * nf + 16 * CA * c0Thbar(xi) ) * Lm
                          + 32 * CA * CA * Lm2;
    const double c_log_const = ( 1728 * ln23 - 4848 * ln22 + 15520 / 3. * ln2 - 208 * Pi2 * ln2
                                 + 936 * zeta3 + 608. / 3. * Pi2 - 88856. / 27.) * CA * CA
                               + ( 96 * ln22 - 640 / 3. * ln2 - 16 / 3. * Pi2 + 4592 / 27. ) * CA * nf
                               - 32 * CF * ( CF - CA / 2 ) * Pi2 + ( 48 * ln2 - 40 ) * CA * c0Th(xi);
    const double c_log_fracbeta = ( ( - 92 / 3. + 32 * ln2 ) * CA + 8 / 3. * nf) * ( CF - CA / 2 ) * Pi2;
    const double c_log_Lm = - ( ( - 672 * ln22 + 976 * ln2 + 104 / 3. * Pi2 - 4160 / 9. ) * CA * CA
                                + ( - 32 * ln2 + 320 / 9. ) * CA * nf + ( 48  * ln2 - 40 ) * CA * c0Thbar(xi)
                                - 8 * CA * c0Th(xi) - 16 * CA * ( CF - CA / 2 ) * Pi2 / beta );
    const double c_log_Lm2 = ( 64 * ln2 - 44 / 3. ) * CA * CA + 8 / 3. * CA * nf - 8 * CA * c0Thbar(xi);
    const double c_log = c_log_const + c_log_fracbeta / beta + c_log_Lm * Lm + c_log_Lm2 * Lm2;
    const double c_fracbeta = ( ( 8 * ln22 - 68 / 3. * ln2 + 8 / 3. * Pi2 - 658 / 9. ) * CA
                                + ( 8 / 3. * ln2 - 20 / 9.) * nf + 2 * c0Th(xi)
                                + ( 26 / 3. * CA + 4 / 3. * nf - 2 * c0Thbar(xi) ) * Lm ) * ( CF - CA / 2 ) * Pi2;
    const double c_fracbeta2 = 4 / 3. * ( CF - CA / 2 ) * ( CF - CA / 2 ) * Pi2 * Pi2;
    return c_log4 * l4 + c_log3 * l3 + c_log2 * l2 + c_log * l + c_fracbeta / beta + c_fracbeta2 / beta / beta;
  }
  double ThExpansiong3constF2(double const& xi, bool const& muterms)
  {
    const double Lm  = (muterms ? - log(xi) : 0);
    return pow(c0Th(xi) + 36 * CA * pow(log(2), 2) - 60 * CA * log(2) + Lm * ( 8 * CA * log(2) - c0Thbar(xi) ), 2);
  }
  double aL_10_OK(double const& m2Q2)
  {
    const double rhoq = -4. * m2Q2;
    const double betaq = sqrt(1. - rhoq);
    const double chiq = (betaq - 1) / (betaq + 1);
    const double rhoq_p_1_2 = (-1 + rhoq) * (-1 + rhoq);
    const double log_chi = log(chiq);
    const double log_chi_2 = log_chi * log_chi;
    const double ln2 = log(2);
    const double g1 = ( - M_PI * M_PI / 2. + dilog( - ( rhoq / ( - 2 + rhoq ) ) )
                        - ( 2 * ( 1 - rhoq ) * log_chi ) / betaq - ( 3 * log_chi_2 ) / 2.
                        + pow(log(rhoq / ( - 2 + rhoq )), 2) / 2.) / 8.;
    const double g2 = ( 12.5 - 15 * ln2 + 9 * ln2 * ln2 + log_chi_2 - pow(log(rhoq / ( 2. * ( - 1 + rhoq ) )), 2)) / 4.;
    return 0.6805555555555556 + g2
           - ( M_PI * M_PI * ( - 4 + rhoq ) * rhoq ) / ( 24. * rhoq_p_1_2 )
           + ( g1 * ( 1 + 2 * rhoq ) ) / rhoq_p_1_2 - ln2
           - ( ( - 4 + rhoq ) * rhoq * log_chi_2 ) / ( 8. * rhoq_p_1_2 )
           + ( ( - 1 + rhoq * ( - 3 - 2 * ( - 3 + rhoq ) * rhoq ) ) * log(rhoq / ( 2. * ( - 1 + rhoq ) )) )
           / ( 4. * ( - 2 + rhoq ) * rhoq_p_1_2 );
  }
  double aL_10_QED(double const& m2Q2)
  {
    const double rhoq = -4. * m2Q2;
    const double betaq = sqrt(1. - rhoq);
    const double chiq = (betaq - 1) / (betaq + 1);
    const double rhoq_p_1_2 = (-1 + rhoq) * (-1 + rhoq);
    const double log_chi = log(chiq);
    const double log_chi_2 = log_chi * log_chi;
    const double g1 = ( - M_PI * M_PI / 2. + dilog(- ( rhoq / ( - 2 + rhoq ) ))
                        - ( 2 * ( 1 - rhoq ) * log_chi ) / betaq - ( 3 * log_chi_2 ) / 2.
                        + pow(log(rhoq / ( - 2 + rhoq )), 2) / 2.) / 8.;
    return ( 3 - 2 * rhoq ) / ( 8. * ( - 2 + rhoq ) )
           - ( g1 * ( - 1 + 6 * rhoq ) ) / rhoq_p_1_2
           - ( M_PI * M_PI * ( - 1 + 6 * rhoq ) ) / ( 24. * rhoq_p_1_2 )
           + ( ( - 6 + rhoq + rhoq * rhoq ) * log_chi ) / ( 8. * betaq * ( - 2 + rhoq ) )
           - ( ( - 1 + 6 * rhoq ) * log_chi_2 ) / ( 8. * rhoq_p_1_2 )
           + ( ( 3 + 2 * rhoq * ( 5 + ( - 5 + rhoq ) * rhoq ) )
               * log( rhoq / ( 2. * ( - 1 + rhoq ) ) ) )
           / ( 4. * ( - 2 + rhoq ) * ( - 2 + rhoq ) * ( - 1 + rhoq ) );
  }
  double ThExpansiong3FL(int const& nf, double const& xi, double const& x, bool const& muterms)
  {
    const double m2Q2 = 1. / xi;
    const double beta = sqrt(1. - 4. * m2Q2 * x / (1. - x));
    const double rhoq = -4. * m2Q2;
    const double betaq = sqrt(1. - rhoq);
    const double chiq = (betaq - 1) / (betaq + 1);
    const double Lmu = (muterms ? log(m2Q2) : 0);
    const double Lmu2 = Lmu * Lmu;
    const double logb = log(beta);
    const double log2b = logb * logb;
    const double log3b = log2b * logb;
    const double log4b = log3b * logb;
    const double pi2 = M_PI * M_PI;
    const double pi4 = pi2 * pi2;
    const double ln2 = log(2);
    const double c_log4 = 128. * CA * CA;
    const double c_log3 = ( 128 * CA * CA * Lmu + 128 * CA * nf / 9 + CA * CA * (-8000. / 9 + 768 * ln2) );
    const double c_log2 = ( 32 * CA * CA * Lmu2 + CA * CA * ( 21088. / 9 + 256 * aL_10_OK(m2Q2) - 208 * pi2 / 3 - 2784 * ln2 + 1152 * ln2 * ln2)
                            + CA * ( 512 * aL_10_QED(m2Q2) * CF + nf * (-256. / 3 + 64 * ln2))
                            + Lmu * ( 32 * CA * nf / 3 + CA * CA * (-1904. / 3 + 576 * ln2 - 64 * log((1 + chiq) * (1 + chiq) / (2 * chiq) ) ) ) )
                          + (32 * CA * (-CA / 2 + CF) * pi2 / beta );
    const double c_log = ( - 32 * CF * CF * pi2 + CA * ( CF * ( -4864 * aL_10_QED(m2Q2) / 3 + 16 * pi2 + 1536 * aL_10_QED(m2Q2) * ln2 )
                                                         + nf * ( 6128. / 27 - 16 * pi2 / 3 - 256 * ln2 + 96 * ln2 * ln2 ) )
                           + Lmu2 * ( 8 * CA * nf / 3 + CA * CA * (-100 + 96 * ln2 - 32 * log((1 + chiq) * (1 + chiq) / (2 * chiq) ) ) )
                           + Lmu * ( CA * ( 256 * aL_10_QED(m2Q2) * CF + nf * (-128. / 3 + 32 * ln2) )
                                     + CA * CA * ( 9632. / 9 + 128 * aL_10_OK(m2Q2) - (104 * pi2) / 3 - 1296 * ln2 + 576 * ln2 * ln2
                                                   + 608. / 3 * log((1 + chiq) * (1 + chiq) / (2 * chiq)) - 192 * ln2 * log((1 + chiq) * (1 + chiq) / (2 * chiq)) ) )
                           + CA * CA * ( -112792. / 27 - 2432 * aL_10_OK(m2Q2) / 3 + 2240 * pi2 / 9 + 9536 * ln2 / 3 + 768 * aL_10_OK(m2Q2) * ln2
                                         - 208 * pi2 * ln2 - 528 * ln2 * ln2 + 936 * zeta3) )
                         + (-CA / 2 + CF) * ( 16 * CA * Lmu * pi2 + 8 * nf * pi2 / 3 + CA * (-92. / 3 * pi2 + 32 * pi2 * ln2) ) / beta;
    const double c_fracbeta = (-CA / 2 + CF) * ( 64 * aL_10_QED(m2Q2) * CF * pi2
                                                 + CA * ( -962 * pi2 / 9 + 32 * aL_10_OK(m2Q2) * pi2 + 8 * pi4 / 3
                                                          + 388. / 3 * pi2 * ln2 - 64 * pi2 * ln2 * ln2 )
                                                 + nf * ( -20 * pi2 / 9 + 4. / 9 * pi2 * 6 * ln2 )
                                                 + Lmu * ( 4 * nf * pi2 / 3 + CA * (-22 * pi2 / 3 + 16 * pi2 * ln2 - 8 * pi2 * log(2 + 1 / chiq + chiq)) ) );
    const double c_fracbeta2 = (CA - 2 * CF) * (CA - 2 * CF) * pi4 / 3.;
    return c_log4 * log4b + c_log3 * log3b + c_log2 * log2b + c_log * logb + c_fracbeta / beta + c_fracbeta2 / beta / beta;
  }
  double ThExpansiong3constFL(double const& xi, bool const& muterms)
  {
    const double m2Q2   = 1. / xi;
    const double rhoq   = - 4. * m2Q2;
    const double betaq  = sqrt(1. - rhoq);
    const double chiq   = ( betaq - 1 ) / ( betaq + 1 );
    const double ln2    = log(2);
    const double muterm = (muterms ? - 3. / 4 * ln2 + 0.5 + log(( 1 + chiq ) * (1 + chiq) / 2 / chiq) + 1. / 6 : 0);
    return pow(16 * ( CA * aL_10_OK(m2Q2) + 2 * CF * aL_10_QED(m2Q2) - CA * log(m2Q2) * muterm ), 2);
  }
  double C2_g1_threshold(double const& x, double const& m2Q2)
  {
    const double beta = sqrt(1. - 4 * m2Q2 * x / ( 1 - x ));
    const double xi = 1 / m2Q2;
    return xi * TR * beta / ( 1 + xi / 4 ) / x;
  }
  double CL_g1_threshold(double const& x, double const& m2Q2)
  {
    const double beta = sqrt(1 - 4 * m2Q2 * x / ( 1 - x ));
    const double beta3 = beta * beta * beta;
    const double xi = 1 / m2Q2;
    const double xi_p_4 = 4 + xi;
    return 64. / 3 * xi * xi * beta3 / ( xi_p_4 * xi_p_4 * xi_p_4 ) / x;
  }

  //_________________________________________________________________________________
  Cmth23gNC::Cmth23gNC(int const& nf, double const& eta, bool const& muterms, int const& imod):
    Expression(),
    _nf(nf),
    _eta(eta),
    _muterms(muterms),
    _imod(imod),
    _c21g(Cm21gNC{eta})
  {
  }
  double Cmth23gNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    const double eta = this->_eta;
    const double z   = eta * x;
    const double xi  = 4 * eta / ( 1 - eta );
    const double expansion_beta_ = ThExpansiong3F2(_nf, xi, z, _muterms);
    const double expansion_no_beta_ = ThExpansiong3constF2(xi, _muterms);
    const double exp = expansion_beta_ + expansion_no_beta_;
    const double nlo = _c21g.Regular(x);
    const double central = nlo * exp;
    const double delta_prefactor = std::abs(central - eta * C2_g1_threshold(z, 1 / xi) * exp);
    const double delta_const = std::abs(nlo * expansion_no_beta_);
    const double delta = sqrt(delta_prefactor * delta_prefactor + delta_const * delta_const);
    if (_imod == 1)
      return central - delta;
    else if (_imod == 2)
      return central + delta;
    else
      return central;
  }
  double Cmth23gNC::Delta(double const& x) const
  {
    if (x >= 1)
      return 0;
    const double eta = this->_eta;
    const double z   = eta * x;
    const double xi  = 4 * eta / ( 1 - eta );
    const double expansion_beta_ = ThExpansiong3F2(_nf, xi, z, _muterms);
    const double expansion_no_beta_ = ThExpansiong3constF2(xi, _muterms);
    const double exp = expansion_beta_ + expansion_no_beta_;
    const double nlo = _c21g.Regular(x);
    const double central = nlo * exp;
    const double delta_prefactor = std::abs(central - eta * C2_g1_threshold(z, 1 / xi) * exp);
    const double delta_const = std::abs(nlo * expansion_no_beta_);
    return sqrt(delta_prefactor * delta_prefactor + delta_const * delta_const);
  }

  //_________________________________________________________________________________
  CmthL3gNC::CmthL3gNC(int const& nf, double const& eta, bool const& muterms, int const& imod):
    Expression(),
    _nf(nf),
    _eta(eta),
    _muterms(muterms),
    _imod(imod),
    _cL1g(CmL1gNC{eta})
  {
  }
  double CmthL3gNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    const double eta = this->_eta;
    const double z   = eta * x;
    const double xi  = 4 * eta / ( 1 - eta );
    const double expansion_beta_ = ThExpansiong3FL(_nf, xi, z, _muterms);
    const double expansion_no_beta_ = ThExpansiong3constFL(xi, _muterms);
    const double exp = expansion_beta_ + expansion_no_beta_;
    const double nlo = _cL1g.Regular(x);
    const double central = nlo * exp;
    const double delta_prefactor = std::abs(central - eta * CL_g1_threshold(z, 1 / xi) * exp);
    const double delta_const = std::abs(nlo * expansion_no_beta_);
    const double delta = sqrt(delta_prefactor * delta_prefactor + delta_const * delta_const);
    if (_imod == 1)
      return central - delta;
    else if (_imod == 2)
      return central + delta;
    else
      return central;
  }
  double CmthL3gNC::Delta(double const& x) const
  {
    if (x >= 1)
      return 0;
    const double eta = this->_eta;
    const double z   = eta * x;
    const double xi  = 4 * eta / ( 1 - eta );
    const double expansion_beta_ = ThExpansiong3FL(_nf, xi, z, _muterms);
    const double expansion_no_beta_ = ThExpansiong3constFL(xi, _muterms);
    const double exp = expansion_beta_ + expansion_no_beta_;
    const double nlo = _cL1g.Regular(x);
    const double central = nlo * exp;
    const double delta_prefactor = std::abs(central - eta * CL_g1_threshold(z, 1 / xi) * exp);
    const double delta_const = std::abs(nlo * expansion_no_beta_);
    return sqrt(delta_prefactor * delta_prefactor + delta_const * delta_const);
  }

  //_________________________________________________________________________________
  Cmsx23gNC::Cmsx23gNC(int const& nf, double const& eta, bool const& muterms, int const& imod):
    Expression(),
    _nf(nf),
    _muterms(muterms),
    _imod(imod)
  {
    // Definitions
    const double xi   = 4 * eta / ( 1 - eta );
    const double Lmu  = (_muterms ? - log(xi) : 0);
    const double Lmu2 = Lmu * Lmu;
    const double a11  = CA;
    const double a21  = _nf * ( 26 * CF - 23 * CA ) / 36;
    const double a10  = - ( 11 * CA + 2 * _nf * ( 1 - 2 * CF / CA ) ) / 12;
    const double bt0  = beta0qcd(_nf) / 4;
    const double z    = sqrt(1 / ( 1 + 4 / xi ));
    const double L    = log(( 1 + z ) / ( 1 - z ));

    // Call polylogs
    double wx = z;
    int nw = 3;
    int n1 = -1;
    int n2 = 1;
    int sz = n2 - n1 + 1;
    double *Hr1 = new double[sz];
    double *Hr2 = new double[sz * sz];
    double *Hr3 = new double[sz * sz * sz];
    double *Hr4 = new double[sz * sz * sz * sz];
    double *Hr5 = new double[sz * sz * sz * sz * sz];
    apf_hplog_(&wx, &nw, Hr1, Hr2, Hr3, Hr4, Hr5, &n1, &n2);

    // weight 2
    const double Hm1m1 = Hr2[0];
    const double H1m1  = Hr2[2];
    const double Hm11  = Hr2[6];
    const double H11   = Hr2[8];

    // weight 3
    const double Hm1m1m1 = Hr3[0];
    const double H1m1m1  = Hr3[2];
    const double Hm11m1  = Hr3[6];
    const double H11m1   = Hr3[8];
    const double Hm1m11  = Hr3[18];
    const double H1m11   = Hr3[20];
    const double Hm111   = Hr3[24];
    const double H111    = Hr3[26];

    // Deallocate pointers
    delete[] Hr1;
    delete[] Hr2;
    delete[] Hr3;
    delete[] Hr4;
    delete[] Hr5;

    const double Hmp  = H11 + H1m1 - Hm11 - Hm1m1;
    const double Hmpm = H111 - H11m1 + H1m11 - H1m1m1 - Hm111 + Hm11m1 - Hm1m11 + Hm1m1m1;
    const double I    = 4 * z * Hmp;
    const double J    = 4 * z * L;
    const double K    = 4 * z * Hmpm;
    const double Lnxi = log(1 + xi / 4);
    const double ln2  = log(2);

    // Compute coefficients of LL and NLL contributions
    _cll = CA * CA * ( - 1472 / 27. - 8 / 3. * K * ( - 1 + 1 / xi ) + 8 / 27. * J * ( - 71 + 92 / xi )
                       + I * ( 8 / 3. * Lnxi * ( - 1 + 1 / xi ) + 8 / 9. * ( - 13 + 10 / xi ) )
                       + ( - 160 / 9. + 16 / 3. * I * ( - 1 + 1 / xi ) + 8 / 9. * J * ( - 13 + 10 / xi ) ) * Lmu
                       + ( - 16 / 3. + 8 / 3. * J * ( - 1 + 1 / xi ) ) * Lmu2 );
    _cnllc = ( a21 * ( 160 / 9. - 16 / 3. * I * ( - 1 + 1 / xi ) - 8 / 9. * J * ( - 13 + 10 * 1 / xi ) )
               + a10 * a11 * ( 2944 / 27. + 16 / 3. * K * ( - 1 + 1 / xi ) - 16 / 27. * J * ( - 71 + 92 * 1 / xi )
                               + I * ( - 16 / 3. * Lnxi * ( - 1 + 1 / xi ) - 16 / 9. * ( - 13 + 10 * 1 / xi ) ) )
               + a11 * bt0 * ( - 1472 / 27. - 8 / 3. * K * ( - 1 + 1 / xi ) + 8 / 27. * J * ( - 71 + 92 * 1 / xi )
                               + I * ( 8 / 3. * Lnxi * ( - 1 + 1 / xi ) + 8 / 9. * ( - 13 + 10 * 1 / xi ) ) )
               + ( a21 * ( 32 / 3. - 16 / 3. * J * ( - 1 + 1 / xi ) )
                   + a10 * a11 * ( 320 / 9. - 32 / 3. * I * ( - 1 + 1 / xi ) - 16 / 9. * J * ( - 13 + 10 * 1 / xi ) )
                   + a11 * bt0 * ( - 160 / 9. + 16 / 3. * I * ( - 1 + 1 / xi ) + 8 / 9. * J * ( - 13 + 10 * 1 / xi ) ) ) * Lmu
               + ( a10 * a11 * ( 32 / 3. - 16 / 3. * J * ( - 1 + 1 / xi ) )
                   + a11 * bt0 * ( - 16 / 3. + 8 / 3. * J * ( - 1 + 1 / xi ) ) ) * Lmu2 );
    _cnllv = ( a10 * a11 * ( 2944 / 27. + 16 / 3. * K * ( - 1 + 1 / xi ) - 16 / 27. * J * ( - 71 + 92 * 1 / xi )
                             + I * ( - 16 / 3. * Lnxi * ( - 1 + 1 / xi ) - 16 / 9. * ( - 13 + 10 * 1 / xi ) ) )
               + ( a10 * a11 * ( 32 / 3. - 16 / 3. * J * ( - 1 + 1 / xi ) )
                   + a11 * bt0 * ( - 16 / 3. + 8 / 3. * J * ( - 1 + 1 / xi ) ) ) * Lmu2
               + a11 * bt0 * ( - 1472 / 27. - 8 / 3. * K * ( - 1 + 1 / xi ) - 640 * ln2 / 9. + 140 * zeta3 / 3
                               + I * ( 8 / 3. * Lnxi * ( - 1 + 1 / xi ) + 8 / 9. * ( - 13 + 10 * 1 / xi )
                                       + 64 / 3. * ( - 1 + 1 / xi ) * ln2 - 14 * ( - 1 + 1 / xi ) * zeta3 )
                               + J * ( 8 / 27. * ( - 71 + 92 * 1 / xi ) + 32 / 9. * ( - 13 + 10 * 1 / xi ) * ln2
                                       - 7 / 3. * ( - 13 + 10 * 1 / xi ) * zeta3) )
               + Lmu * ( a10 * a11 * ( 320 / 9. - 32 / 3. * I * ( - 1 + 1 / xi ) - 16 / 9. * J * ( - 13 + 10 * 1 / xi ) )
                         + a11 * bt0 * ( - 160 / 9. + 16 / 3. * I * ( - 1 + 1 / xi ) - 128 * ln2 / 3 + 28 * zeta3
                                         + J * ( 8 / 9. * ( - 13 + 10 * 1 / xi ) + 64 / 3. * ( - 1 + 1 / xi ) * ln2
                                                 - 14 * ( - 1 + 1 / xi ) * zeta3) ) ) );
  }
  double Cmsx23gNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    const double ll   = _cll * log(x) / x;
    const double nllc = _cnllc / x;
    const double nllv = _cnllv / x;

    // Compute variation
    const double delta = std::abs(nllc - nllv);

    // Return according to _imod
    if (_imod == 1)
      return ll + nllc - delta;
    else if (_imod == 2)
      return ll + nllc + delta;
    else
      return ll + nllc;
  }

  //_________________________________________________________________________________
  Cmsx23psNC::Cmsx23psNC(int const& nf, double const& eta, bool const& muterms, int const& imod):
    Expression(),
    _c23g(Cmsx23gNC{nf, eta, muterms, imod})
  {
  }
  double Cmsx23psNC::Regular(double const& x) const
  {
    return CF / CA * _c23g.Regular(x);
  }
  double Cmsx23psNC::CoefficientLL() const
  {
    return CF / CA * _c23g.CoefficientLL();
  }
  double Cmsx23psNC::CoefficientNLLCentral() const
  {
    return CF / CA * _c23g.CoefficientNLLCentral();
  }
  double Cmsx23psNC::CoefficientNLLVariation() const
  {
    return CF / CA * _c23g.CoefficientNLLVariation();
  }

  //_________________________________________________________________________________
  CmsxL3gNC::CmsxL3gNC(int const& nf, double const& eta, bool const& muterms, int const& imod):
    Expression(),
    _nf(nf),
    _muterms(muterms),
    _imod(imod)
  {
    // Definitions
    const double xi   = 4 * eta / ( 1 - eta );
    const double Lmu  = (_muterms ? - log(xi) : 0);
    const double Lmu2 = Lmu * Lmu;
    const double a11  = CA;
    const double a21  = _nf * ( 26 * CF - 23 * CA ) / 36;
    const double a10  = - ( 11 * CA + 2 * _nf * ( 1 - 2 * CF / CA ) ) / 12;
    const double bt0  = beta0qcd(_nf) / 4;
    const double z    = sqrt(1 / ( 1 + 4 / xi ));
    const double L    = log(( 1 + z ) / ( 1 - z ));

    // Call polylogs
    double wx = z;
    int nw = 3;
    int n1 = -1;
    int n2 = 1;
    int sz = n2 - n1 + 1;
    double *Hr1 = new double[sz];
    double *Hr2 = new double[sz * sz];
    double *Hr3 = new double[sz * sz * sz];
    double *Hr4 = new double[sz * sz * sz * sz];
    double *Hr5 = new double[sz * sz * sz * sz * sz];
    apf_hplog_(&wx, &nw, Hr1, Hr2, Hr3, Hr4, Hr5, &n1, &n2);

    // weight 2
    const double Hm1m1 = Hr2[0];
    const double H1m1  = Hr2[2];
    const double Hm11  = Hr2[6];
    const double H11   = Hr2[8];

    // weight 3
    const double Hm1m1m1 = Hr3[0];
    const double H1m1m1  = Hr3[2];
    const double Hm11m1  = Hr3[6];
    const double H11m1   = Hr3[8];
    const double Hm1m11  = Hr3[18];
    const double H1m11   = Hr3[20];
    const double Hm111   = Hr3[24];
    const double H111    = Hr3[26];

    // Deallocate pointers
    delete[] Hr1;
    delete[] Hr2;
    delete[] Hr3;
    delete[] Hr4;
    delete[] Hr5;

    const double Hmp  = H11 + H1m1 - Hm11 - Hm1m1;
    const double Hmpm = H111 - H11m1 + H1m11 - H1m1m1 - Hm111 + Hm11m1 - Hm1m11 + Hm1m1m1;
    const double I    = 4 * z * Hmp;
    const double J    = 4 * z * L;
    const double K    = 4 * z * Hmpm;
    const double Lnxi = log(1 + xi / 4);
    const double ln2  = log(2);

    // Compute coefficients of LL and NLL contributions
    _cll = a11 * a11 * ( - 32 / 3. * K / xi * ( 1 + 3 / xi ) - 128 / 27. * ( 17 + 120 / xi )
                         + 16 / 27. * J * (3 + 136 / xi + 480 / xi / xi )
                         + I * ( 32 / 3. * Lnxi / xi * ( 1 + 3 / xi ) + 16 / 9. * ( - 3 - 4 / xi + 24 / xi / xi ) )
                         + ( 64 / 3. * I / xi * ( 1 + 3 / xi ) - 64 / 9. * ( - 1 + 12 / xi )
                             + 16 / 9. * J * ( - 3 - 4 / xi + 24 / xi / xi ) ) * Lmu
                         + ( 32 / 3. * J / xi * ( 1 + 3 / xi ) - 32 / 3. * ( 1 + 6 / xi ) ) * Lmu2) / ( 1 + 4 / xi );
    _cnllc = ( a21 * ( - 64 / 3. * I / xi * ( 1 + 3 / xi ) + 64 / 9. * ( - 1 + 12 / xi )
                       - 16 / 9. * J * ( - 3 - 4 / xi + 24 / xi / xi ) )
               + a10 * a11 * ( 64 / 3. * K / xi * ( 1 + 3 / xi ) + 256 / 27. * ( 17 + 120 / xi )
                               - 32 / 27. * J * (3 + 136 / xi + 480 / xi / xi )
                               + I * ( - 64 / 3. * Lnxi / xi * ( 1 + 3 / xi ) - 32 / 9. * ( - 3 - 4 / xi + 24 / xi / xi ) ) )
               + a11 * bt0 * ( - 32 / 3. * K / xi * ( 1 + 3 / xi ) - 128 / 27. * ( 17 + 120 / xi )
                               + 16 / 27. * J * (3 + 136 / xi + 480 / xi / xi )
                               + I * ( 32 / 3. * Lnxi / xi * ( 1 + 3 / xi ) + 16 / 9. * ( - 3 - 4 / xi + 24 / xi / xi ) ) )
               + ( a21 * ( - 64 / 3. * J / xi * ( 1 + 3 / xi ) + 64 / 3. * ( 1 + 6 / xi ) )
                   + a10 * a11 * ( - 128 / 3. * I / xi * ( 1 + 3 / xi ) + 128 / 9. * ( - 1 + 12 / xi )
                                   - 32 / 9. * J * ( - 3 - 4 / xi + 24 / xi / xi ) )
                   + a11 * bt0 * ( 64 / 3. * I / xi * ( 1 + 3 / xi ) - 64 / 9. * ( - 1 + 12 / xi )
                                   + 16 / 9. * J * ( - 3 - 4 / xi + 24 / xi / xi ) ) ) * Lmu
               + ( a11 * bt0 * ( 32 / 3. * J / xi * ( 1 + 3 / xi ) - 32 / 3. * ( 1 + 6 / xi ) )
                   + a10 * a11 * ( - 64 / 3. * J / xi * ( 1 + 3 / xi ) + 64 / 3. * ( 1 + 6 / xi ) ) ) * Lmu2 ) / ( 1 + 4 / xi );
    _cnllv = ( a10 * a11 * ( 64 / 3. * K / xi * ( 1 + 3 / xi ) + 256 / 27. * ( 17 + 120 / xi )
                             - 32 / 27. * J * (3 + 136 / xi + 480 / xi / xi )
                             + I * ( - 64 / 3. * Lnxi / xi * ( 1 + 3 / xi ) - 32 / 9. * ( - 3 - 4 / xi + 24 / xi / xi ) ) )
               + ( a11 * bt0 * ( 32 / 3. * J / xi * ( 1 + 3 / xi ) - 32 / 3. * ( 1 + 6 / xi ) )
                   + a10 * a11 * ( - 64 / 3. * J / xi * ( 1 + 3 / xi ) + 64 / 3. * ( 1 + 6 / xi ) ) ) * Lmu2
               + a11 * bt0 * ( - 32 / 3. * K / xi * ( 1 + 3 / xi ) - 128 / 27. * ( 17 + 120 / xi )
                               - 256 / 9. * ( - 1 + 12 / xi ) * ln2 + 56 / 3. * ( - 1 + 12 / xi ) * zeta3
                               + I * ( 32 / 3. * Lnxi / xi * ( 1 + 3 / xi ) + 16 / 9. * ( - 3 - 4 / xi + 24 / xi / xi )
                                       + 256 / 3. / xi * ( 1 + 3 / xi ) * ln2 - 56 / xi * ( 1 + 3 / xi ) * zeta3 )
                               + J * ( 16 / 27. * (3 + 136 / xi + 480 / xi / xi ) + 64 / 9. * ( - 3 - 4 / xi + 24 / xi / xi ) * ln2
                                       - 14 / 3. * ( - 3 - 4 / xi + 24 / xi / xi ) * zeta3) )
               + Lmu * ( a10 * a11 * ( - 128 / 3. * I / xi * ( 1 + 3 / xi ) + 128 / 9. * ( - 1 + 12 / xi )
                                       - 32 / 9. * J * ( - 3 - 4 / xi + 24 / xi / xi ) )
                         + a11 * bt0 * ( 64 / 3. * I / xi * ( 1 + 3 / xi ) - 64 / 9. * ( - 1 + 12 / xi )
                                         - 256 / 3. * ( 1 + 6 / xi ) * ln2 + 56 * ( 1 + 6 / xi ) * zeta3
                                         + J * ( 16 / 9. * ( - 3 - 4 / xi + 24 / xi / xi ) + 256 / 3. / xi * ( 1 + 3 / xi ) * ln2
                                                 - 56 / xi * ( 1 + 3 / xi ) * zeta3) ) ) ) / ( 1 + 4 / xi );
  }
  double CmsxL3gNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    const double ll   = _cll * log(x) / x;
    const double nllc = _cnllc / x;
    const double nllv = _cnllv / x;

    // Compute variation
    const double delta = std::abs(nllc - nllv);

    // Return according to _imod
    if (_imod == 1)
      return ll + nllc - delta;
    else if (_imod == 2)
      return ll + nllc + delta;
    else
      return ll + nllc;
  }

  //_________________________________________________________________________________
  CmsxL3psNC::CmsxL3psNC(int const& nf, double const& eta, bool const& muterms, int const& imod):
    Expression(),
    _cL3g(CmsxL3gNC{nf, eta, muterms, imod})
  {
  }
  double CmsxL3psNC::Regular(double const& x) const
  {
    return CF / CA * _cL3g.Regular(x);
  }
  double CmsxL3psNC::CoefficientLL() const
  {
    return CF / CA * _cL3g.CoefficientLL();
  }
  double CmsxL3psNC::CoefficientNLLCentral() const
  {
    return CF / CA * _cL3g.CoefficientNLLCentral();
  }
  double CmsxL3psNC::CoefficientNLLVariation() const
  {
    return CF / CA * _cL3g.CoefficientNLLVariation();
  }

  //_________________________________________________________________________________
  Cm0sx23gNC::Cm0sx23gNC(int const& nf, double const& eta, bool const& muterms, int const& imod):
    Expression(),
    _nf(nf),
    _muterms(muterms),
    _imod(imod)
  {
    // Definitions
    const double xi   = 4 * eta / ( 1 - eta );
    const double Lmu  = (_muterms ? - log(xi) : 0);
    const double Lmu2 = Lmu * Lmu;
    const double LQ   = - log(xi);
    const double LQ2  = LQ * LQ;
    const double LQ3  = LQ * LQ2;
    const double a11  = CA;
    const double a21  = _nf * ( 26 * CF - 23 * CA ) / 36;
    const double a10  = - ( 11 * CA + 2 * _nf * ( 1 - 2 * CF / CA ) ) / 12;
    const double bt0  = beta0qcd(_nf) / 4;

    // Compute coefficients of LL and NLL contributions
    _cll = CA * CA * ( - 32 / 27. * ( - 71 + 18 * zeta2 ) * LQ - 208 / 9. * LQ2 + 32 / 9. * LQ3
                       + Lmu2 * ( - 16 / 3. + 32 / 3. * LQ )
                       + Lmu * ( 32 / 9. * ( - 5 + 6 * zeta2 ) + 416 / 9. * LQ - 32 / 3. * LQ2 )
                       + 16 / 27. * ( - 92 + 78 * zeta2 - 72 * zeta3 ) );
    _cnllc = ( - 32 / 9. * a21 * ( - 5 + Pi2 )
               + ( - 416 * a21 / 9 + 64 / 27. * a10 * a11 * ( - 71 + 3 * Pi2 ) - 32 / 27. * a11 * bt0 * ( - 71 + 3 * Pi2 ) ) * LQ
               + ( 416 * a10 * a11 / 9 + 32 * a21 / 3 - 208 * a11 * bt0 / 9 ) * LQ2
               + ( - 64 * a10 * a11 / 9 + 32 * a11 * bt0 / 9 ) * LQ3
               + Lmu2 * ( 32 * a10 * a11 / 3 - 16 * a11 * bt0 / 3 + ( - 64 * a10 * a11 / 3 + 32 * a11 * bt0 / 3 ) * LQ )
               + Lmu * ( 32 * a21 / 3 - 64 / 9. * a10 * a11 * ( - 5 + Pi2 ) + 32 / 9. * a11 * bt0 * ( - 5 + Pi2 )
                         + ( - 832 * a10 * a11 / 9 - 64 * a21 / 3 + 416 * a11 * bt0 / 9 ) * LQ
                         + ( 64 * a10 * a11 / 3 - 32 * a11 * bt0 / 3 ) * LQ2 )
               - 32 / 27. * a10 * a11 * ( - 92 + 13 * Pi2 - 72 * zeta3 )
               + 16 / 27. * a11 * bt0 * ( - 92 + 13 * Pi2 - 72 * zeta3 ) );
    _cnllv = ( ( - 64 * a10 * a11 / 9 + 32 * a11 * bt0 / 9 ) * LQ3
               + Lmu2 * ( 32 * a10 * a11 / 3 - 16 * a11 * bt0 / 3 + ( - 64 * a10 * a11 / 3 + 32 * a11 * bt0 / 3 ) * LQ )
               + LQ2 * ( 416 * a10 * a11 / 9 - 4 / 9. * a11 * bt0 * ( 52 + 96 * log(2) - 63 * zeta3 ) )
               - 32 / 27. * a10 * a11 * ( - 92 + 13 * Pi2 - 72 * zeta3 )
               + 4 / 27. * a11 * bt0 * ( - 368 + 52 * Pi2 - 480 * log(2) + 96 * Pi2 * log(2) + 27 * zeta3 - 63 * Pi2 * zeta3 )
               + Lmu * ( - 64 / 9. * a10 * a11 * ( - 5 + Pi2 ) + ( 64 * a10 * a11 / 3 - 32 * a11 * bt0 / 3 ) * LQ2
                         + LQ * ( - 832 * a10 * a11 / 9 + 8 / 9. * a11 * bt0 * ( 52 + 96 * log(2) - 63 * zeta3 ) )
                         + 4 / 9. * a11 * bt0 * ( - 40 + 8 * Pi2 - 96 * log(2) + 63 * zeta3 ) )
               + LQ * ( 64 / 27. * a10 * a11 * ( - 71 + 3 * Pi2 )
                        - 4. / 27 * a11 * bt0 * ( - 568 + 24 * Pi2 - 1248 * log(2) + 819 * zeta3 ) ) );
  }
  double Cm0sx23gNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    const double ll   = _cll * log(x) / x;
    const double nllc = _cnllc / x;
    const double nllv = _cnllv / x;

    // Compute variation
    const double delta = std::abs(nllc - nllv);

    // Return according to _imod
    if (_imod == 1)
      return ll + nllc - delta;
    else if (_imod == 2)
      return ll + nllc + delta;
    else
      return ll + nllc;
  }

  //_________________________________________________________________________________
  Cm0sx23psNC::Cm0sx23psNC(int const& nf, double const& eta, bool const& muterms, int const& imod):
    Expression(),
    _c23g(Cm0sx23gNC{nf, eta, muterms, imod})
  {
  }
  double Cm0sx23psNC::Regular(double const& x) const
  {
    return CF / CA * _c23g.Regular(x);
  }
  double Cm0sx23psNC::CoefficientLL() const
  {
    return CF / CA * _c23g.CoefficientLL();
  }
  double Cm0sx23psNC::CoefficientNLLCentral() const
  {
    return CF / CA * _c23g.CoefficientNLLCentral();
  }
  double Cm0sx23psNC::CoefficientNLLVariation() const
  {
    return CF / CA * _c23g.CoefficientNLLVariation();
  }

  //_________________________________________________________________________________
  Cm0sxL3gNC::Cm0sxL3gNC(int const& nf, double const& eta, bool const& muterms, int const& imod):
    Expression(),
    _nf(nf),
    _muterms(muterms),
    _imod(imod)
  {
    // Definitions
    const double xi   = 4 * eta / ( 1 - eta );
    const double Lmu  = (_muterms ? - log(xi) : 0);
    const double Lmu2 = Lmu * Lmu;
    const double LQ   = - log(xi);
    const double LQ2  = LQ * LQ;
    const double a11  = CA;
    const double a21  = _nf * ( 26 * CF - 23 * CA ) / 36;
    const double a10  = - ( 11 * CA + 2 * _nf * ( 1 - 2 * CF / CA ) ) / 12;
    const double bt0  = beta0qcd(_nf) / 4;

    // Compute coefficients of LL and NLL contributions
    _cll = CA * CA * ( 32 / 27. * ( - 68 + 18 * zeta2 ) - 32 / 3. * Lmu2 - 64 / 9. * LQ
                       - 32 / 3. * LQ2 + Lmu * ( 64 / 9. + 64 / 3. * LQ ) );
    _cnllc = ( - 64 * a21 / 9 - 64 / 27. * a10 * a11 * ( - 68 + 3 * Pi2 )
               + 32 / 27. * a11 * bt0 * ( - 68 + 3 * Pi2 )
               + ( 64 * a10 * a11 / 3 - 32 * a11 * bt0 / 3 ) * Lmu2
               + ( 128 * a10 * a11 / 9 - 64 * a21 / 3 - 64 * a11 * bt0 / 9 ) * LQ
               + ( 64 * a10 * a11 / 3 - 32 * a11 * bt0 / 3 ) * LQ2
               + ( - 128 * a10 * a11 / 9 + 64 * a21 / 3 + 64 * a11 * bt0 / 9
                   + ( - 128 * a10 * a11 / 3 + 64 * a11 * bt0 / 3 ) * LQ ) * Lmu );
    _cnllv = ( - 64. / 27 * a10 * a11 * ( - 68 + 3 * Pi2 )
               + ( 64 * a10 * a11 / 3 - 32 * a11 * bt0 / 3 ) * Lmu2
               + ( 64 * a10 * a11 / 3 - 32 * a11 * bt0 / 3 ) * LQ2
               + ( - 128 * a10 * a11 / 9 + ( - 128 * a10 * a11 / 3 + 64 * a11 * bt0 / 3 ) * LQ
                   - 8. / 9 * a11 * bt0 * ( - 8 + 96 * log(2) - 63 * zeta3 ) ) * Lmu
               + ( 128 * a10 * a11 / 9 + 8. / 9 * a11 * bt0 * ( - 8 + 96 * log(2) - 63 * zeta3 ) ) * LQ
               + 8. / 27 * a11 * bt0 * ( - 272 + 12 * Pi2 + 96 * log(2) - 63 * zeta3 ) );
  }
  double Cm0sxL3gNC::Regular(double const& x) const
  {
    if (x >= 1)
      return 0;
    const double ll   = _cll * log(x) / x;
    const double nllc = _cnllc / x;
    const double nllv = _cnllv / x;

    // Compute variation
    const double delta = std::abs(nllc - nllv);

    // Return according to _imod
    if (_imod == 1)
      return ll + nllc - delta;
    else if (_imod == 2)
      return ll + nllc + delta;
    else
      return ll + nllc;
  }

  //_________________________________________________________________________________
  Cm0sxL3psNC::Cm0sxL3psNC(int const& nf, double const& eta, bool const& muterms, int const& imod):
    Expression(),
    _cL3g(Cm0sxL3gNC{nf, eta, muterms, imod})
  {
  }
  double Cm0sxL3psNC::Regular(double const& x) const
  {
    return CF / CA * _cL3g.Regular(x);
  }
  double Cm0sxL3psNC::CoefficientLL() const
  {
    return CF / CA * _cL3g.CoefficientLL();
  }
  double Cm0sxL3psNC::CoefficientNLLCentral() const
  {
    return CF / CA * _cL3g.CoefficientNLLCentral();
  }
  double Cm0sxL3psNC::CoefficientNLLVariation() const
  {
    return CF / CA * _cL3g.CoefficientNLLVariation();
  }

  //_________________________________________________________________________________
  Grid const& HighScaleGrid()
  {
    // Grid used to tabulate the Q >> m limits below
    static const Grid g{{SubGrid{300, 1e-7, 4}, SubGrid{100, 1e-2, 4}, SubGrid{100, 3e-1, 4}, SubGrid{100, 8e-1, 4}, SubGrid{100, 9.8e-1, 4}}};
    return g;
  }

  //_________________________________________________________________________________
  Cm2a3gNC::Cm2a3gNC(int const& nf, double const& eta, double const& imodthr, double const& imodasy, double const& damppow, bool const& muterms):
    Expression(),
    _eta(eta),
    _imodthr(imodthr),
    _imodasy(imodasy),
    _damppow(damppow),
    _cmth23g(Cmth23gNC{nf, eta, muterms}),
    _cm023g_c(Cm023gNC_c{nf}),
    _cm023g_l(Cm023gNC_l{nf, muterms}),
    _cm023g_l2(Cm023gNC_l2{nf, muterms}),
    _cm023g_l3(Cm023gNC_l3{nf, muterms}),
    _cmsx23g(Cmsx23gNC{nf, eta, muterms}),
    _cm0sx23g(Cm0sx23gNC{nf, eta, muterms}),
    _m0(HighScaleGrid(), [&] (double const& x) -> double { return x * HighScale(eta * x); })
  {
    _cllsx    = _cmsx23g.CoefficientLL();
    _cllsx0   = _cm0sx23g.CoefficientLL();
    _cnllcsx  = _cmsx23g.CoefficientNLLCentral();
    _cnllcsx0 = _cm0sx23g.CoefficientNLLCentral();
    _cnllvsx  = _cmsx23g.CoefficientNLLVariation();
    _cnllvsx0 = _cm0sx23g.CoefficientNLLVariation();
  }
  double Cm2a3gNC::HighScale(double const& z) const
  {
    const double lxi  = log(4 * _eta / ( 1 - _eta ));
    const double lxi2 = lxi * lxi;
    const double lxi3 = lxi * lxi2;
    return _cm023g_c.Regular(z) + lxi * _cm023g_l.Regular(z) + lxi2 * _cm023g_l2.Regular(z) + lxi3 * _cm023g_l3.Regular(z);
  }
  double Cm2a3gNC::Regular(double const& x) const
  {
    const double eta  = this->_eta;
    const double xi   = 4 * eta / ( 1 - eta );
    const double z    = eta * x;
    const double rho  = 1.3;
    const double eta0 = 2;
    const double fthr = 1 / ( 1 + pow(( 0.25 * xi * ( 1 - z ) / z - 1 ) / eta0, rho) );
    const double fasy = 1 - fthr;
    const double thr  = _cmth23g.Regular(x);
    const double dthr = _cmth23g.Delta(x);
    const double m0   = (x < _m0.GetGrid().GetJointGrid().xMin() ? HighScale(z) : _m0.Evaluate(x) / x);
    const double sx   = ( _cllsx * log(z) + _cnllcsx ) / z;
    const double sx0  = ( _cllsx0 * log(z) + _cnllcsx0 ) / z;
    const double A2   = 1.2;
    const double R    = exp( - 2 * log(A2) / M_PI * atan( M_PI * ( _cllsx0 / _cllsx - 1 ) / 2 / log(A2) ) );
    const double damp = 1 / pow(1 + 1 / xi, _damppow);

    // Additive matching (central as in ADANI)
    const double am = eta * ( m0 + sx - sx0 );

    // Modified multiplicative matching 1 (as in ADANI)
    const double mm1 = eta * ( m0 + ( _cnllcsx - _cnllcsx0 ) / z + ( _cllsx / R - _cllsx0 ) * log(z) / z ) * R;

    // Modified multiplicative matching 2 (as in ADANI)
    const double mm2 = eta * ( m0 + ( _cllsx / R - _cllsx0 ) * log(z) / z ) * R;

    // Compute varations
    const double delta = sqrt(pow(am - mm1, 2) + pow(am - mm2, 2));

    // Return approriate variation
    return damp * ( fthr * ( thr + _imodthr * dthr ) + fasy * ( am + _imodasy * delta ) );
  }

  //_________________________________________________________________________________
  Cm2a3psNC::Cm2a3psNC(int const& nf, double const& eta, double const& imodasy, double const& damppow, bool const& muterms):
    Expression(),
    _eta(eta),
    _imodasy(imodasy),
    _damppow(damppow),
    _cm023ps_c(Cm023psNC_c{nf}),
    _cm023ps_l(Cm023psNC_l{nf, muterms}),
    _cm023ps_l2(Cm023psNC_l2{nf, muterms}),
    _cm023ps_l3(Cm023psNC_l3{nf, muterms}),
    _cmsx23ps(Cmsx23psNC{nf, eta, muterms}),
    _cm0sx23ps(Cm0sx23psNC{nf, eta, muterms}),
    _m0(HighScaleGrid(), [&] (double const& x) -> double { return x * HighScale(eta * x); })
  {
    _cllsx    = _cmsx23ps.CoefficientLL();
    _cllsx0   = _cm0sx23ps.CoefficientLL();
    _cnllcsx  = _cmsx23ps.CoefficientNLLCentral();
    _cnllcsx0 = _cm0sx23ps.CoefficientNLLCentral();
    _cnllvsx  = _cmsx23ps.CoefficientNLLVariation();
    _cnllvsx0 = _cm0sx23ps.CoefficientNLLVariation();
  }
  double Cm2a3psNC::HighScale(double const& z) const
  {
    const double lxi  = log(4 * _eta / ( 1 - _eta ));
    const double lxi2 = lxi * lxi;
    const double lxi3 = lxi * lxi2;
    return _cm023ps_c.Regular(z) + lxi * _cm023ps_l.Regular(z) + lxi2 * _cm023ps_l2.Regular(z) + lxi3 * _cm023ps_l3.Regular(z);
  }
  double Cm2a3psNC::Regular(double const& x) const
  {
    const double eta  = this->_eta;
    const double xi   = 4 * eta / ( 1 - eta );
    const double z    = eta * x;
    const double rho  = 1.3;
    const double eta0 = 2;
    const double fthr = 1 / ( 1 + pow(( 0.25 * xi * ( 1 - z ) / z - 1 ) / eta0, rho) );
    const double fasy = 1 - fthr;
    const double m0   = (x < _m0.GetGrid().GetJointGrid().xMin() ? HighScale(z) : _m0.Evaluate(x) / x);
    const double sx   = ( _cllsx * log(z) + _cnllcsx ) / z;
    const double sx0  = ( _cllsx0 * log(z) + _cnllcsx0 ) / z;
    const double A2   = 1.2;
    const double R    = exp( - 2 * log(A2) / M_PI * atan( M_PI * ( _cllsx0 / _cllsx - 1 ) / 2 / log(A2) ) );
    const double damp = 1 / pow(1 + 1 / xi, _damppow);

    // Additive matching (central as in ADANI)
    const double am  = eta * ( m0 + sx - sx0 );

    // Modified multiplicative matching 1 (as in ADANI)
    const double mm1 = eta * ( m0 + ( _cnllcsx - _cnllcsx0 ) / z + ( _cllsx / R - _cllsx0 ) * log(z) / z ) * R;

    // Modified multiplicative matching 2 (as in ADANI)
    const double mm2 = eta * ( m0 + ( _cllsx / R - _cllsx0 ) * log(z) / z ) * R;

    // Compute varations
    const double delta = sqrt(pow(am - mm1, 2) + pow(am - mm2, 2));

    // Return approriate variation
    return damp * fasy * ( am + _imodasy * delta );
  }

  //_________________________________________________________________________________
  CmLa3gNC::CmLa3gNC(int const& nf, double const& eta, double const& imodthr, double const& imodasy, double const& damppow, bool const& muterms):
    Expression(),
    _eta(eta),
    _imodthr(imodthr),
    _imodasy(imodasy),
    _damppow(damppow),
    _cmthL3g(CmthL3gNC{nf, eta, muterms}),
    _cm0L3g_c(Cm0L3gNC_c{nf}),
    _cm0L3g_l(Cm0L3gNC_l{nf, muterms}),
    _cm0L3g_l2(Cm0L3gNC_l2{nf, muterms}),
    _cmsxL3g(CmsxL3gNC{nf, eta, muterms}),
    _cm0sxL3g(Cm0sxL3gNC{nf, eta, muterms}),
    _m0(HighScaleGrid(), [&] (double const& x) -> double { return x * HighScale(eta * x); })
  {
    _cllsx    = _cmsxL3g.CoefficientLL();
    _cllsx0   = _cm0sxL3g.CoefficientLL();
    _cnllcsx  = _cmsxL3g.CoefficientNLLCentral();
    _cnllcsx0 = _cm0sxL3g.CoefficientNLLCentral();
    _cnllvsx  = _cmsxL3g.CoefficientNLLVariation();
    _cnllvsx0 = _cm0sxL3g.CoefficientNLLVariation();
  }
  double CmLa3gNC::HighScale(double const& z) const
  {
    const double lxi  = log(4 * _eta / ( 1 - _eta ));
    const double lxi2 = lxi * lxi;
    return _cm0L3g_c.Regular(z) + lxi * _cm0L3g_l.Regular(z) + lxi2 * _cm0L3g_l2.Regular(z);
  }
  double CmLa3gNC::Regular(double const& x) const
  {
    const double eta  = this->_eta;
    const double xi   = 4 * eta / ( 1 - eta );
    const double z    = eta * x;
    const double rho  = 1.3;
    const double eta0 = 2;
    const double fthr = 1 / ( 1 + pow(( 0.25 * xi * ( 1 - z ) / z - 1 ) / eta0, rho) );
    const double fasy = 1. - fthr;
    const double thr  = _cmthL3g.Regular(x);
    const double dthr = _cmthL3g.Delta(x);
    const double m0   = (x < _m0.GetGrid().GetJointGrid().xMin() ? HighScale(z) : _m0.Evaluate(x) / x);
    const double R    = _cllsx / _cllsx0;
    const double damp = 1 / pow(1 + 1 / xi, _damppow);

    // Modified multiplicative matching 1 (as in ADANI)
    const double mm1 = eta * ( m0 + ( _cnllcsx - _cnllcsx0 ) / z + ( _cllsx / R - _cllsx0 ) * log(z) / z ) * R;

    // Modified multiplicative matching 2 (as in ADANI)
    const double mm2 = eta * ( m0 + ( _cllsx / R - _cllsx0 ) * log(z) / z ) * R;

    // Compute varations
    const double delta = std::abs(mm2 - mm1);

    // Return approriate variation
    return damp * ( fthr * ( thr + _imodthr * dthr ) + fasy * ( mm1 + _imodasy * delta ) );
  }

  //_________________________________________________________________________________
  CmLa3psNC::CmLa3psNC(int const& nf, double const& eta, double const& imodasy, double const& damppow, bool const& muterms):
    Expression(),
    _eta(eta),
    _imodasy(imodasy),
    _damppow(damppow),
    _cm0L3ps_c(Cm0L3psNC_c{nf}),
    _cm0L3ps_l(Cm0L3psNC_l{nf, muterms}),
    _cm0L3ps_l2(Cm0L3psNC_l2{nf, muterms}),
    _cmsxL3ps(CmsxL3psNC{nf, eta, muterms}),
    _cm0sxL3ps(Cm0sxL3psNC{nf, eta, muterms}),
    _m0(HighScaleGrid(), [&] (double const& x) -> double { return x * HighScale(eta * x); })
  {
    _cllsx    = _cmsxL3ps.CoefficientLL();
    _cllsx0   = _cm0sxL3ps.CoefficientLL();
    _cnllcsx  = _cmsxL3ps.CoefficientNLLCentral();
    _cnllcsx0 = _cm0sxL3ps.CoefficientNLLCentral();
    _cnllvsx  = _cmsxL3ps.CoefficientNLLVariation();
    _cnllvsx0 = _cm0sxL3ps.CoefficientNLLVariation();
  }
  double CmLa3psNC::HighScale(double const& z) const
  {
    const double lxi  = log(4 * _eta / ( 1 - _eta ));
    const double lxi2 = lxi * lxi;
    return _cm0L3ps_c.Regular(z) + lxi * _cm0L3ps_l.Regular(z) + lxi2 * _cm0L3ps_l2.Regular(z);
  }
  double CmLa3psNC::Regular(double const& x) const
  {
    const double eta  = this->_eta;
    const double xi   = 4 * eta / ( 1 - eta );
    const double z    = eta * x;
    const double rho  = 1.3;
    const double eta0 = 2;
    const double fthr = 1 / ( 1 + pow(( 0.25 * xi * ( 1 - z ) / z - 1 ) / eta0, rho) );
    const double fasy = 1 - fthr;
    const double m0   = (x < _m0.GetGrid().GetJointGrid().xMin() ? HighScale(z) : _m0.Evaluate(x) / x);
    const double R    = _cllsx / _cllsx0;
    const double damp = 1 / pow(1 + 1 / xi, _damppow);

    // Modified multiplicative matching 1 (as in ADANI)
    const double mm1 = eta * ( m0 + ( _cnllcsx - _cnllcsx0 ) / z + ( _cllsx / R - _cllsx0 ) * log(z) / z ) * R;

    // Modified multiplicative matching 2 (as in ADANI)
    const double mm2 = eta * ( m0 + ( _cllsx / R - _cllsx0 ) * log(z) / z ) * R;

    // Compute varations
    const double delta = std::abs(mm2 - mm1);

    // Return approriate variation
    return damp * fasy * ( mm1 + _imodasy * delta );
  }

  //_________________________________________________________________________________
  Cm11ns::Cm11ns(double const& m1, double const& m2, double const& Q, double const& Splus, double const& Sminus):
    Expression(2 * pow(Q, 2) / ( pow(Q, 2) + pow(m2, 2) - pow(m1, 2) + DeltaFun(pow(m1, 2), pow(m2, 2), - pow(Q, 2)))),
    _m1(m1),
    _m2(m2),
    _Splus(Splus),
    _Sminus(Sminus),
    _m12(_m1 * _m1),
    _m22(_m2 * _m2),
    _Q2(Q * Q),
    _Del(DeltaFun(_m12, _m22, - _Q2)),
    _Del2(_Del * _Del),
    _Spp(_Q2 + _m22 + _m12),
    _Spm(_Q2 + _m22 - _m12),
    _Smp(_Q2 - _m22 + _m12),
    _fact1(2 * CF * ( _Spp - 2 * _m1 * _m2 * _Sminus / _Splus ) / _Del)
  {
    const double I1    = log( ( _Spp + _Del ) / ( _Spp - _Del ) ) / _Del;
    const double Cplus = 2 * m1 * m2 * I1;
    const double CRm   = ( _Del2 / 2 / _Q2 + _Spp * ( 1 + log( _Q2 / _Del ) ) ) * I1
                         + ( _m22 - _m12 ) / 2 / _Q2 * log( _m12 / _m22 )
                         - log( _Q2 / _m12 ) - log( _Q2 / _m22 ) - 4
                         + _Spp / _Del * ( + pow(log( dabs( ( _Del - _Spm ) / 2 / _Q2 ) ), 2) / 2
                                           + pow(log( dabs( ( _Del - _Smp ) / 2 / _Q2 ) ), 2) / 2
                                           - pow(log( dabs( ( _Del + _Spm ) / 2 / _Q2 ) ), 2) / 2
                                           - pow(log( dabs( ( _Del + _Smp ) / 2 / _Q2 ) ), 2) / 2
                                           - dilog( ( _Del - _Spm ) / 2 / _Del ) - dilog( ( _Del - _Smp ) / 2 / _Del )
                                           + dilog( ( _Del + _Spm ) / 2 / _Del ) + dilog( ( _Del + _Smp ) / 2 / _Del ) );

    // Soft and virtual contributions
    _S1 = 2 + _Spp / _Del * ( _Del * I1 + dilog( 2 * _Del / ( _Del - _Spp ) ) - dilog( 2 * _Del / ( _Del + _Spp ) ) )
          + log( _Del2 / _m22 / _Q2 ) * ( - 2 + _Spp * I1 );
    _V1 = CRm + ( _Sminus * _Spp - 2 * _Splus * _m1 * _m2 ) / ( _Splus * _Spp - 2 * _Sminus * _m1 * _m2 ) * Cplus;

    // Do not compute _R exactly at one to avoid numerical problems
    _R1 = _R(1 - eps15);
  }

  //_________________________________________________________________________________
  double Cm11ns::_R(double const& x) const
  {
    const double s1h   = ( 1 - x ) * ( ( _Del - _Spm ) * x + _Del + _Spm ) / 2 / x;
    const double s1h2  = s1h * s1h;
    const double Delp  = DeltaFun(_m12, s1h + _m22, - _Q2);
    const double Delp2 = Delp * Delp;
    const double Lxi   = log( ( _Spp + s1h - Delp ) / ( _Spp + s1h + Delp ) );
    const double Ixi   = ( ( s1h + 2 * _m22 ) / s1h2 + ( s1h + _m22 ) / Delp / s1h2 * _Spp * Lxi );
    const double N1    = ( _Splus * _Spp - 2 * _m1 * _m2 * _Sminus ) / 2 / _Del;
    const double f1hat = 8 / Delp2 * ( - _Del2 * ( _Splus * _Spp - 2 * _m1 * _m2 * _Sminus ) * Ixi + 2 * _m1 * _m2 * _Sminus
                                       * ( 1 / s1h * ( Delp2 + 4 * _m22 * _Spm ) + 2 * _Spm - _Smp + (_Spp + s1h) / 2 + ( s1h + _m22 ) / Delp / s1h
                                           * ( Delp2 + 2 * _Spm * _Spp + ( _m22 + _Q2 ) * s1h ) * Lxi )
                                       + _Splus * ( ( - _m22 * _Spp ) / ( ( s1h + _m22 ) * s1h ) * ( _Del2 + 4 * _m22 * _Spm) - 1. / 4 / ( s1h + _m22 )
                                                    * ( 3 * pow(_Spp, 2) * _Smp + 4 * _m22 * (10 * _Spp * _Spm - _Spm * _Smp - _m12 * _Spp )
                                                        + s1h * ( - 7 * _Spp * _Smp + 18 * _Del2 - 4 * _m12 * ( 7 * _Q2 - 4 * _m22 + 7 * _m12 ) )
                                                        + 3 * s1h2 * ( _Spm - 2 * _m12 ) - pow(s1h, 3) ) + ( s1h + _m22 ) / 2 / Delp
                                                    * ( - 2 / s1h * _Spp * ( _Del2 + 2 * _Spm * _Spp )
                                                        + ( 4 * _m12 * _m22 - 7 * _Spm * _Spp ) - 4 * _Spm * s1h - pow(s1h, 2) ) * Lxi ) );

    return ( 1 - x ) * s1h * f1hat / N1 / 8 / ( s1h + _m22 );
  }

  //_________________________________________________________________________________
  double Cm11ns::Regular(double const& x) const
  {
    return _fact1 * ( _R(x) - _R1 ) / ( 1 - x );
  }

  //_________________________________________________________________________________
  double Cm11ns::Singular(double const& x) const
  {
    return _fact1 *_R1 / ( 1 - x );
  }

  //_________________________________________________________________________________
  double Cm11ns::Local(double const& x) const
  {
    return _fact1 * ( _S1 + _V1 + _R1 * log(1 - x) );
  }

  //_________________________________________________________________________________
  Cm21ns::Cm21ns(double const& m1, double const& m2, double const& Q, double const& Splus, double const& Sminus):
    Expression(2 * pow(Q, 2) / ( pow(Q, 2) + pow(m2, 2) - pow(m1, 2) + DeltaFun(pow(m1, 2), pow(m2, 2), - pow(Q, 2)))),
    _m1(m1),
    _m2(m2),
    _Splus(Splus),
    _Sminus(Sminus),
    _m12(_m1 * _m1),
    _m22(_m2 * _m2),
    _Q2(Q * Q),
    _Del(DeltaFun(_m12, _m22, - _Q2)),
    _Del2(_Del * _Del),
    _Spp(_Q2 + _m22 + _m12),
    _Spm(_Q2 + _m22 - _m12),
    _Smp(_Q2 - _m22 + _m12),
    _fact2(2 * CF * _Del / _Q2)
  {
    const double I1    = log( ( _Spp + _Del ) / ( _Spp - _Del ) ) / _Del;
    const double Cplus = 2 * m1 * m2 * I1;
    const double C1m   = - ( _Spm * I1 + log( _m12 / _m22 ) ) / _Q2;
    const double C1p   = - ( _Smp * I1 - log( _m12 / _m22 ) ) / _Q2;
    const double CRm   = ( _Del2 / 2 / _Q2 + _Spp * ( 1 + log( _Q2 / _Del ) ) ) * I1
                         + ( _m22 - _m12 ) / 2 / _Q2 * log( _m12 / _m22 )
                         - log( _Q2 / _m12 ) - log( _Q2 / _m22 ) - 4
                         + _Spp / _Del * ( + pow(log( dabs( ( _Del - _Spm ) / 2 / _Q2 ) ), 2) / 2
                                           + pow(log( dabs( ( _Del - _Smp ) / 2 / _Q2 ) ), 2) / 2
                                           - pow(log( dabs( ( _Del + _Spm ) / 2 / _Q2 ) ), 2) / 2
                                           - pow(log( dabs( ( _Del + _Smp ) / 2 / _Q2 ) ), 2) / 2
                                           - dilog( ( _Del - _Spm ) / 2 / _Del ) - dilog( ( _Del - _Smp ) / 2 / _Del )
                                           + dilog( ( _Del + _Spm ) / 2 / _Del ) + dilog( ( _Del + _Smp ) / 2 / _Del ) );

    // Soft and virtual contributions
    _S2 = 2 + _Spp / _Del * ( _Del * I1 + dilog( 2 * _Del / ( _Del - _Spp ) ) - dilog( 2 * _Del / ( _Del + _Spp ) ) )
          + log( _Del2 / _m22 / _Q2 ) * ( - 2 + _Spp * I1 );
    _V2 = CRm + ( _m12 * C1p + _m22 * C1m ) / 2 + _Sminus / _Splus * ( Cplus + m1 * m2 / 2 * ( C1p + C1m ) );

    // Do not compute _R exactly at one to avoid numerical problems
    _R1 = _R(1 - eps15);
  }

  //_________________________________________________________________________________
  double Cm21ns::_R(double const& x) const
  {
    const double s1h   = ( 1 - x ) * ( ( _Del - _Spm ) * x + _Del + _Spm ) / 2 / x;
    const double s1h2  = s1h * s1h;
    const double Delp  = DeltaFun(_m12, s1h + _m22, - _Q2);
    const double Delp2 = Delp * Delp;
    const double Lxi   = log( ( _Spp + s1h - Delp ) / ( _Spp + s1h + Delp ) );
    const double Ixi   = ( ( s1h + 2 * _m22 ) / s1h2 + ( s1h + _m22 ) / Delp / s1h2 * _Spp * Lxi );
    const double N2    = 2 * _Splus * _Del / Delp2;
    const double f2hat = 16 / pow(Delp, 4) * ( - 2 * pow(_Del, 4) * _Splus * Ixi + 2 * _m1 * _m2 * _Sminus *
                                               ( ( ( s1h + _m22 ) / Delp ) * ( Delp2 - 6 * _m12 * _Q2 ) * Lxi
                                                 - Delp2 * ( s1h + _Spp ) / 2 / ( s1h + _m22 ) + ( 2 * Delp2 - 3 * _Q2 * ( s1h + _Spp) ) )
                                               + _Splus * ( - 2 * ( _Del2 - 6 * _m12 * _Q2 ) * ( s1h + _m22 ) - 2 * ( _m12 + _m22 ) * s1h2
                                                            - 9 * _m22 * pow(_Spm, 2) + _Del2 * ( 2 * _Spp - _m22 ) + 2 * s1h * ( 2 * _Del2 + ( _m12 - 5 * _m22 ) * _Spm )
                                                            + ( Delp2 - 6 * _Q2 * ( _m22 + s1h ) ) * _Spp * ( s1h + _Spp ) / 2 / ( s1h + _m22 )
                                                            - 2 * _Del2 / s1h * ( _Del2 + 2 * ( 2 * _m22 + s1h ) * _Spm ) + ( s1h + _m22 ) / Delp
                                                            * ( - 2 / s1h * _Del2 * ( _Del2 + 2 * _Spm * _Spp ) - 2 * s1h * ( _Del2 - 6 * _m12 * _Q2 )
                                                                - ( Delp2 - 18 * _m12 * _Q2 ) * _Spp - 2 * _Del2 * ( _Spp + 2 * _Spm) ) * Lxi ) );

    return ( 1 - x ) * s1h * f2hat / N2 / 8 / ( s1h + _m22 );
  }

  //_________________________________________________________________________________
  double Cm21ns::Regular(double const& x) const
  {
    return _fact2 * ( _R(x) - _R1 ) / ( 1 - x );
  }

  //_________________________________________________________________________________
  double Cm21ns::Singular(double const& x) const
  {
    return _fact2 * _R1 / ( 1 - x );
  }

  //_________________________________________________________________________________
  double Cm21ns::Local(double const& x) const
  {
    return _fact2 * ( _S2 + _V2 + _R1 * log(1 - x) );
  }

  //_________________________________________________________________________________
  Cm31ns::Cm31ns(double const& m1, double const& m2, double const& Q, double const& Rplus, double const& Rminus):
    Expression(2 * pow(Q, 2) / ( pow(Q, 2) + pow(m2, 2) - pow(m1, 2) + DeltaFun(pow(m1, 2), pow(m2, 2), - pow(Q, 2)))),
    _m1(m1),
    _m2(m2),
    _Rplus(Rplus),
    _Rminus(Rminus),
    _m12(_m1 * _m1),
    _m22(_m2 * _m2),
    _Q2(Q * Q),
    _Del(DeltaFun(_m12, _m22, - _Q2)),
    _Del2(_Del * _Del),
    _Spp(_Q2 + _m22 + _m12),
    _Spm(_Q2 + _m22 - _m12),
    _Smp(_Q2 - _m22 + _m12),
    _fact3(2 * CF)
  {
    const double I1    = log( ( _Spp + _Del ) / ( _Spp - _Del ) ) / _Del;
    const double Cplus = 2 * m1 * m2 * I1;
    const double CRm   = ( _Del2 / 2 / _Q2 + _Spp * ( 1 + log( _Q2 / _Del ) ) ) * I1
                         + ( _m22 - _m12 ) / 2 / _Q2 * log( _m12 / _m22 )
                         - log( _Q2 / _m12 ) - log( _Q2 / _m22 ) - 4
                         + _Spp / _Del * ( + pow(log( dabs( ( _Del - _Spm ) / 2 / _Q2 ) ), 2) / 2
                                           + pow(log( dabs( ( _Del - _Smp ) / 2 / _Q2 ) ), 2) / 2
                                           - pow(log( dabs( ( _Del + _Spm ) / 2 / _Q2 ) ), 2) / 2
                                           - pow(log( dabs( ( _Del + _Smp ) / 2 / _Q2 ) ), 2) / 2
                                           - dilog( ( _Del - _Spm ) / 2 / _Del ) - dilog( ( _Del - _Smp ) / 2 / _Del )
                                           + dilog( ( _Del + _Spm ) / 2 / _Del ) + dilog( ( _Del + _Smp ) / 2 / _Del ) );

    // Soft and virtual contributions
    _S3 = 2 + _Spp / _Del * ( _Del * I1 + dilog( 2 * _Del / ( _Del - _Spp ) ) - dilog( 2 * _Del / ( _Del + _Spp ) ) )
          + log( _Del2 / _m22 / _Q2 ) * ( - 2 + _Spp * I1 );
    _V3 = CRm + _Rminus / _Rplus * Cplus;

    // Do not compute _R exactly at one to avoid numerical problems
    _R1 = _R(1 - eps15);
  }

  //_________________________________________________________________________________
  double Cm31ns::_R(double const& x) const
  {
    const double s1h   = ( 1 - x ) * ( ( _Del - _Spm ) * x + _Del + _Spm ) / 2 / x;
    const double s1h2  = s1h * s1h;
    const double Delp  = DeltaFun(_m12, s1h + _m22, - _Q2);
    const double Delp2 = Delp * Delp;
    const double Lxi   = log( ( _Spp + s1h - Delp ) / ( _Spp + s1h + Delp ) );
    const double Ixi   = ( ( s1h + 2 * _m22 ) / s1h2 + ( s1h + _m22 ) / Delp / s1h2 * _Spp * Lxi );
    const double N3    = 2 * _Rplus / Delp;
    const double f3hat = 16 / Delp2 * ( - 2 * _Del2 * _Rplus * Ixi + 2 * _m1 * _m2 * _Rminus
                                        * ( 1 - _Smp / s1h + ( s1h + _m22 ) * ( s1h + _Spm ) / Delp / s1h * Lxi )
                                        + _Rplus * ( _Smp - 3 * _Spm - 2 / s1h * ( _Del2 + 2 * _m22 * _Spm )
                                                     - ( s1h - _Smp ) * ( s1h + _Spp ) / 2 / ( s1h + _m22 )
                                                     + ( s1h + _m22 ) / Delp / s1h
                                                     * ( - s1h2 + 4 * ( _m12 * _Smp - _Del2 ) - 3 * s1h * _Spm ) * Lxi ) );

    return ( 1 - x ) * s1h * f3hat / N3 / 8 / ( s1h + _m22 );
  }

  //_________________________________________________________________________________
  double Cm31ns::Regular(double const& x) const
  {
    return _fact3 * ( _R(x) - _R1 ) / ( 1 - x );
  }

  //_________________________________________________________________________________
  double Cm31ns::Singular(double const& x) const
  {
    return _fact3 * _R1 / ( 1 - x );
  }

  //_________________________________________________________________________________
  double Cm31ns::Local(double const& x) const
  {
    return _fact3 * ( _S3 + _V3 + _R1 * log(1 - x) );
  }

  //_________________________________________________________________________________
  CmL1ns::CmL1ns(double const& m1, double const& m2, double const& Q, double const& Splus, double const& Sminus):
    Expression(2 * pow(Q, 2) / ( pow(Q, 2) + pow(m2, 2) - pow(m1, 2) + DeltaFun(pow(m1, 2), pow(m2, 2), - pow(Q, 2)))),
    _C1(Cm11ns{m1, m2, Q, Splus, Sminus}),
    _C2(Cm21ns{m1, m2, Q, Splus, Sminus}),
    _factL(2 * Splus / ( Splus + Sminus ))
  {
  }

  //_________________________________________________________________________________
  double CmL1ns::Regular(double const& x) const
  {
    return _factL * ( _C2.Regular(x) - _C1.Regular(x) );
  }

  //_________________________________________________________________________________
  double CmL1ns::Singular(double const& x) const
  {
    return _factL * ( _C2.Singular(x) - _C1.Singular(x) );
  }

  //_________________________________________________________________________________
  double CmL1ns::Local(double const& x) const
  {
    return _factL * ( _C2.Local(x) - _C1.Local(x) );
  }

  //_________________________________________________________________________________
  Cm21qCC::Cm21qCC(double const& lambda):
    Expression(),
    _lambda(lambda)
  {
  }
  double Cm21qCC::Regular(double const& z) const
  {
    return 2 * CF * ( - ( 1 + pow(z, 2) ) * log(z) / ( 1 - z )
                      + ( 2 + log(_lambda) - 2 * log(1 - z) + log(1 - _lambda * z) ) * ( 1 + z )
                      + 1 / _lambda );
  }
  double Cm21qCC::Singular(double const& z) const
  {
    return 2 * CF * ( 2 * ( 2 * log(1 - z) - log(1 - _lambda * z) ) / ( 1 - z )
                      + 2 * ( - 1 - log(_lambda) ) / ( 1 - z )
                      + ( 2 * pow(_lambda, 2) - _lambda - 1 ) / _lambda / ( 1 - _lambda * z )
                      + ( 1 - z ) / pow(1 - _lambda * z, 2) / 2 );
  }
  double Cm21qCC::Local(double const& z) const
  {
    const double KA = ( 1 - _lambda ) * log(1 - _lambda) / _lambda;
    const double Rx = - dilog(1 / ( 1 - _lambda )) + dilog(( 1 - z * _lambda ) / ( 1 - _lambda ))
                      + log(_lambda * ( 1 - z ) / ( 1 - _lambda )) * log(1 - _lambda * z);
    return 2 * CF * ( - 4 - 1. / 2. / _lambda - 2 * zeta2 + ( 1 + 3 * _lambda ) * KA / 2 / _lambda - 3 * log(_lambda) / 2
                      + 2 * pow(log(1 - z), 2) - 2 * Rx + 2 * ( - 1 - log(_lambda) ) * log(1 - z)
                      + ( 2 * pow(_lambda, 2) - _lambda - 1 ) * log(1 - _lambda * z) / pow(_lambda, 2)
                      + log(1 - _lambda * z) / 2 / pow(_lambda, 2)
                      + ( 1 - _lambda ) * z / 2 / _lambda / ( 1 - _lambda * z ) );
  }

  //_________________________________________________________________________________
  Cm21gCC::Cm21gCC(double const& lambda):
    Expression(),
    _lambda(lambda)
  {
  }
  double Cm21gCC::Regular(double const& z) const
  {
    return 4 * TR * ( ( pow(z, 2) + pow(1 - z, 2) ) * ( log(( 1 - z ) / z) - log(1 - _lambda) / 2 - log(_lambda) / 2 )
                      + 8 * z * ( 1 - z ) - 1
                      + ( 1 - _lambda ) * ( - 6 * ( 1 + 2 * _lambda ) * z * ( 1 - z ) + 1 / ( 1 - _lambda * z )
                                            + 6 * _lambda * z * ( 1 - 2 * _lambda * z ) * log(( 1 - _lambda * z ) / ( 1 - _lambda ) / z) ) );
  }

  //_________________________________________________________________________________
  CmL1qCC::CmL1qCC(double const& lambda):
    Expression(),
    _lambda(lambda)
  {
  }
  double CmL1qCC::Regular(double const& z) const
  {
    return 2 * CF * ( 1 - _lambda ) * ( - ( 1 + pow(z, 2) ) * log(z) / ( 1 - z )
                                        + ( log(_lambda) - 2 * log(1 - z) + log(1 - _lambda * z) ) * ( 1 + z )
                                        + 3 )
           + 2 * CF * ( 1 + _lambda ) * z;
  }
  double CmL1qCC::Singular(double const& z) const
  {
    return 2 * CF * ( 1 - _lambda ) * ( 2 * ( 2 * log(1 - z) - log(1 - _lambda * z) ) / ( 1 - z )
                                        + 2 * ( - 1 - log(_lambda) ) / ( 1 - z )
                                        - 2 / ( 1 - _lambda * z )
                                        + ( 1 - z ) / pow(1 - _lambda * z, 2) / 2 );
  }
  double CmL1qCC::Local(double const& z) const
  {
    const double KA = ( 1 - _lambda ) * log(1 - _lambda) / _lambda;
    const double Rx = - dilog(1 / ( 1 - _lambda )) + dilog(( 1 - z * _lambda ) / ( 1 - _lambda ))
                      + log(_lambda * ( 1 - z ) / ( 1 - _lambda )) * log(1 - _lambda * z);
    return 2 * CF * ( - 1 / _lambda + 4 + 3 * _lambda ) * KA / 2
           + 2 * CF * ( 1 - _lambda ) * ( - 4 - 1. / 2. / _lambda - 2 * zeta2 - 3 * log(_lambda) / 2
                                          + 2 * pow(log(1 - z), 2) - 2 * Rx + 2 * ( - 1 - log(_lambda) ) * log(1 - z)
                                          - 2 * log(1 - _lambda * z) / _lambda
                                          + log(1 - _lambda * z) / 2 / pow(_lambda, 2)
                                          + ( 1 - _lambda ) * z / 2 / _lambda / ( 1 - _lambda * z ) );
  }

  //_________________________________________________________________________________
  CmL1gCC::CmL1gCC(double const& lambda):
    Expression(),
    _lambda(lambda)
  {
  }
  double CmL1gCC::Regular(double const& z) const
  {
    return 4 * TR * ( ( 1 - _lambda ) * ( pow(z, 2) + pow(1 - z, 2) ) * ( log(( 1 - z ) / z) - log(1 - _lambda) / 2 - log(_lambda) / 2 )
                      + 4 * ( 2 - _lambda ) * z * ( 1 - z )
                      + ( 1 - _lambda ) * ( - 2 * ( 3 + 4 * _lambda ) * z * ( 1 - z )
                                            + 4 * _lambda * z * ( 1 - 2 * _lambda * z ) * log(( 1 - _lambda * z ) / ( 1 - _lambda ) / z) ) );
  }

  //_________________________________________________________________________________
  Cm31qCC::Cm31qCC(double const& lambda):
    Expression(),
    _lambda(lambda)
  {
  }
  double Cm31qCC::Regular(double const& z) const
  {
    return 2 * CF * ( - ( 1 + pow(z, 2) ) * log(z) / ( 1 - z )
                      + ( 1 + log(_lambda) - 2 * log(1 - z) + log(1 - _lambda * z) ) * ( 1 + z )
                      + 1 / _lambda );
  }
  double Cm31qCC::Singular(double const& z) const
  {
    return 2 * CF * ( 2 * ( 2 * log(1 - z) - log(1 - _lambda * z) ) / ( 1 - z )
                      + 2 * ( - 1 - log(_lambda) ) / ( 1 - z )
                      + ( _lambda - 1 ) / _lambda / ( 1 - _lambda * z )
                      + ( 1 - z ) / pow(1 - _lambda * z, 2) / 2 );
  }
  double Cm31qCC::Local(double const& z) const
  {
    const double KA = ( 1 - _lambda ) * log(1 - _lambda) / _lambda;
    const double Rx = - dilog(1 / ( 1 - _lambda )) + dilog(( 1 - z * _lambda ) / ( 1 - _lambda ))
                      + log(_lambda * ( 1 - z ) / ( 1 - _lambda )) * log(1 - _lambda * z);
    return 2 * CF * ( - 4 - 1. / 2. / _lambda - 2 * zeta2 + ( 1 - 3 * _lambda ) * KA / 2 / _lambda - 3 * log(_lambda) / 2
                      + 2 * pow(log(1 - z), 2) - 2 * Rx + 2 * ( - 1 - log(_lambda) ) * log(1 - z)
                      + ( _lambda - 1 ) * log(1 - _lambda * z) / pow(_lambda, 2)
                      + log(1 - _lambda * z) / 2 / pow(_lambda, 2)
                      + ( 1 - _lambda ) * z / 2 / _lambda / ( 1 - _lambda * z ) );
  }

  //_________________________________________________________________________________
  Cm31gCC::Cm31gCC(double const& lambda):
    Expression(),
    _lambda(lambda)
  {
  }
  double Cm31gCC::Regular(double const& z) const
  {
    return 4 * TR * ( ( pow(z, 2) + pow(1 - z, 2) ) * ( log(( 1 - z ) / ( 1 - _lambda * z )) + log(1 - _lambda) / 2 - log(_lambda) / 2 )
                      + ( 1 - _lambda ) * ( 2 * z * ( 1 - z ) - 2 * z * ( 1 - ( 1 + _lambda ) * z ) * log(( 1 - _lambda * z ) / ( 1 - _lambda ) / z) ) );
  }

  //_________________________________________________________________________________
  extern"C"
  {
    void ccdis_regular_1m(int nf, double xr, double z, double* res);
    void ccdis_regular_2m(int nf, double xr, double z, double* res);
    void ccdis_regular_3m(int nf, double xr, double z, double* res);
    void ccdis_singular(int nf, double z, double* plus, double* delta1, double* delta0);
  }

  // The coefficient functions are too expensive to be called directly
  // upon integration. Therefore, at any given value of the mass, the
  // regular terms (times x) are interpolated in t = log(x / ( 1 - x ))
  // over a set of panels, each with Chebyshev nodes.
  struct Cm2CC::Table
  {
    // Number of nodes per panel
    static constexpr int n = 12;

    // Upper bound in M2 / Q2 of the validity range of the expressions
    // for the channel with three heavy quarks
    static constexpr double z3m = 0.09;

    // Value of t below which QBNS, Q3H, and Q2H are extrapolated to
    // avoid large numerical cancellations.
    static constexpr double tlow = -9.2;

    std::vector<double>                edges;
    std::array<double, n>              nodes;
    std::array<double, n>              weights;
    std::vector<std::vector<double>>   reg;
    std::vector<std::array<double, 4>> low;
    double                             plus[4][3];
    double                             delta1[3];
    double                             delta0[3];

    // Position of the regular function in the table
    static int Index(int const& sf, int const& ch) { return 3 * ch + sf; }

    // Whether the small-x behaviour is extrapolated
    static bool IsExtrapolated(int const& ch) { return ch == QBNS || ch == Q3H || ch == Q2H; }

    // Compute all regular functions at a given point. For z > z3m, the
    // channel with three heavy quarks is extrapolated with a power law
    // in z whose exponent is determined close to z3m. The
    // normalisation is fixed afterwards by means of the Adler sum
    // rule.
    static std::array<double, 18> Compute(int const& nf, double const& x, double const& z)
    {
      std::array<double, 18> f;
      ccdis_regular_1m(nf, x, z, f.data());
      if (z <= z3m)
        ccdis_regular_3m(nf, x, z, f.data() + 12);
      else
        {
          const double z1 = 0.9 * z3m;
          double f0[3], f1[3];
          ccdis_regular_3m(nf, x, z3m, f0);
          ccdis_regular_3m(nf, x, z1,  f1);
          for (int i = 0; i < 3; i++)
            {
              const double r = f1[i] / f0[i];
              const double p = (r > 0 ? std::min(std::max(log(r) / log(z3m / z1), 0.), 2.) : 1);
              f[12 + i] = f0[i] * pow(z3m / z, p);
            }
        }
      ccdis_regular_2m(nf, x, z, f.data() + 15);
      return f;
    }

    Table(int const& nf, double const& z)
    {
      // Singular and local terms
      ccdis_singular(nf, z, &plus[0][0], delta1, delta0);

      // Panels. Make sure that log(3) is one of the edges because the
      // channel Q3H changes representation at x = 3 / 4.
      const double tb = log(3);
      for (double const& t : {-20.8, -17.9, -15., -12.1})
        edges.push_back(t);
      for (int i = 0; i < 7; i++)
        edges.push_back(tlow + i * ( tb - tlow ) / 7);
      for (int i = 0; i < 8; i++)
        edges.push_back(tb + i * ( 12.9 - tb ) / 8);
      for (double const& t : {12.9, 15.6, 18.4, 21.2, 24.})
        edges.push_back(t);

      // Chebyshev nodes and barycentric weights
      for (int j = 0; j < n; j++)
        {
          const double th = ( 2 * j + 1 ) * M_PI / 2 / n;
          nodes[j]   = cos(th);
          weights[j] = (j % 2 == 0 ? 1 : - 1) * sin(th);
        }

      // Extrapolation at small x: cubic polynomials in log(x)
      // determined at four points.
      const std::array<double, 4> xl{3e-5, 1e-4, 3e-4, 1e-3};
      std::array<std::array<double, 18>, 4> fl;
      for (int i = 0; i < 4; i++)
        fl[i] = Compute(nf, xl[i], z);
      low.resize(18);
      for (int k = 0; k < 18; k++)
        {
          // Newton's divided differences
          std::array<double, 4> c;
          for (int i = 0; i < 4; i++)
            c[i] = fl[i][k];
          for (int j = 1; j < 4; j++)
            for (int i = 3; i >= j; i--)
              c[i] = ( c[i] - c[i-1] ) / ( log(xl[i]) - log(xl[i-j]) );
          low[k] = c;
        }

      // Regular terms
      const int np = edges.size() - 1;
      reg.assign(18, std::vector<double>(np * n));
      for (int ip = 0; ip < np; ip++)
        for (int j = 0; j < n; j++)
          {
            const double t = ( edges[ip] + edges[ip+1] ) / 2 + nodes[j] * ( edges[ip+1] - edges[ip] ) / 2;
            const double x = 1 / ( 1 + exp(-t) );
            const std::array<double, 18> f = Compute(nf, x, z);
            for (int k = 0; k < 18; k++)
              reg[k][ip * n + j] = x * f[k];
          }

      // Impose the Adler sum rule on the extrapolated channel, i.e.
      // the integral of QNS - QBNS + Q3H for F2 has to vanish. The
      // same factor is applied to FL and F3.
      if (z > z3m)
        {
          const double norm = ( Integral(F2, QBNS) - Integral(F2, QNS) - delta1[F2] ) / Integral(F2, Q3H);
          for (int sf = 0; sf < 3; sf++)
            {
              for (auto& f : reg[Index(sf, Q3H)])
                f *= norm;
              for (auto& c : low[Index(sf, Q3H)])
                c *= norm;
            }
        }
    }

    // Integral of the regular terms between zero and one by means of
    // the Fejer quadrature on each panel.
    double Integral(int const& sf, int const& ch) const
    {
      double I = 0;
      for (int ip = 0; ip < (int) edges.size() - 1; ip++)
        for (int j = 0; j < n; j++)
          {
            double w = 1;
            for (int k = 1; k <= n / 2; k++)
              w -= 2 * cos(k * ( 2 * j + 1 ) * M_PI / n) / ( 4 * k * k - 1 );
            const double h = ( edges[ip+1] - edges[ip] ) / 2;
            const double t = ( edges[ip] + edges[ip+1] ) / 2 + nodes[j] * h;
            const double x = 1 / ( 1 + exp(-t) );
            I += 2 * w / n * h * x / ( 1 + exp(t) ) * Regular(sf, ch, x);
          }
      return I;
    }

    // Interpolate the regular terms
    double Regular(int const& sf, int const& ch, double const& x) const
    {
      const int k = Index(sf, ch);
      const double t = std::min(std::max(log(x / ( 1 - x )), edges.front()), edges.back());
      if (t < tlow && IsExtrapolated(ch))
        {
          const double lx = log(x);
          const std::array<double, 4>& c = low[k];
          return c[0] + ( lx - log(3e-5) ) * ( c[1] + ( lx - log(1e-4) ) * ( c[2] + ( lx - log(3e-4) ) * c[3] ) );
        }
      const int ip = std::min(std::max((int) (std::upper_bound(edges.begin(), edges.end(), t) - edges.begin()) - 1, 0), (int) edges.size() - 2);
      const double u = ( 2 * t - edges[ip] - edges[ip+1] ) / ( edges[ip+1] - edges[ip] );
      const double* f = reg[k].data() + ip * n;
      double num = 0;
      double den = 0;
      for (int j = 0; j < n; j++)
        {
          const double d = u - nodes[j];
          if (d == 0)
            return f[j] / x;
          num += weights[j] / d * f[j];
          den += weights[j] / d;
        }
      return num / den / x;
    }

    // Function that returns the table for a given number of flavours
    // and mass. Since the Fortran routines are not thread safe and are
    // expensive, tables are computed once and shared.
    static std::shared_ptr<Table> Get(int const& nf, double const& z)
    {
      static std::mutex mtx;
      static std::map<std::pair<int, double>, std::shared_ptr<Table>> tables;
      std::lock_guard<std::mutex> lock(mtx);
      std::shared_ptr<Table>& tab = tables[{nf, z}];
      if (!tab)
        tab = std::make_shared<Table>(nf, z);
      return tab;
    }
  };

  //_________________________________________________________________________________
  Cm2CC::Cm2CC(StructureFunction const& sf, Channel const& ch, int const& nf, double const& lambda):
    Expression(),
    _sf(sf),
    _ch(ch),
    _table(Table::Get(nf, ( 1 - lambda ) / lambda))
  {
  }
  double Cm2CC::Regular(double const& x) const
  {
    if (x >= 1 || _ch == Q0H)
      return 0;
    return 4 * _table->Regular(_sf, _ch, x);
  }
  double Cm2CC::Singular(double const& x) const
  {
    if (x >= 1 || _ch != QNS)
      return 0;
    const double l1 = log(1 - x);
    return 4 * ( _table->plus[0][_sf] + l1 * ( _table->plus[1][_sf] + l1 * ( _table->plus[2][_sf] + l1 * _table->plus[3][_sf] ) ) ) / ( 1 - x );
  }
  double Cm2CC::Local(double const& x) const
  {
    if (_ch == Q0H)
      return 4 * _table->delta0[_sf];
    if (_ch != QNS)
      return 0;
    const double l1 = log(1 - x);
    return 4 * ( _table->delta1[_sf] + l1 * ( _table->plus[0][_sf] + l1 * ( _table->plus[1][_sf] / 2 + l1 * ( _table->plus[2][_sf] / 3 + l1 * _table->plus[3][_sf] / 4 ) ) ) );
  }
  double Cm2CC::Rescaling(Channel const& ch, double const& lambda)
  {
    const double z = ( 1 - lambda ) / lambda;
    const int n = (ch == Q0H ? 0 : (ch == Q2H ? 2 : (ch == Q3H ? 3 : 1)));
    return 1 / ( 1 + n * n * z );
  }
}
