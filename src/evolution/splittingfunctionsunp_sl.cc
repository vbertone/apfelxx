//
// APFEL++ 2017
//
// Author: Valerio Bertone: valerio.bertone@cern.ch
//

#include "apfel/splittingfunctionsunp_sl.h"
#include "apfel/constants.h"
#include "apfel/specialfunctions.h"
#include "apfel/messages.h"

namespace apfel
{
  //_________________________________________________________________________________
  P0ns::P0ns():
    Expression()
  {
  }
  double P0ns::Regular(double const& x) const
  {
    return - 2 * CF * ( 1 + x );
  }
  double P0ns::Singular(double const& x) const
  {
    return 4 * CF / ( 1 - x );
  }
  double P0ns::Local(double const& x) const
  {
    return 4 * CF * log(1 - x) + 3 * CF;
  }

  //_________________________________________________________________________________
  P0qg::P0qg(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double P0qg::Regular(double const& x) const
  {
    return 4 * _nf * TR * ( 1 - 2 * x + 2 * x * x );
  }

  //_________________________________________________________________________________
  P0gq::P0gq():
    Expression()
  {
  }
  double P0gq::Regular(double const& x) const
  {
    return 4 * CF * ( - 1 + 0.5 * x + 1 / x );
  }

  //_________________________________________________________________________________
  P0gg::P0gg(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double P0gg::Regular(double const& x) const
  {
    return 4 * CA * ( - 2 + x - x * x + 1 / x );
  }
  double P0gg::Singular(double const& x) const
  {
    return 4 * CA / ( 1 - x );
  }
  double P0gg::Local(double const& x) const
  {
    return 4 * CA * log(1 - x) - 2 / 3. * _nf + 11 / 3. * CA;
  }

  //_________________________________________________________________________________
  P1nsp::P1nsp(int const& nf):
    Expression(),
    _nf(nf)
  {
    _a2 = - 40 / 9. * CF * _nf + ( 268 / 9. - 8 * zeta2 ) * CA * CF;
  }
  double P1nsp::Regular(double const& x) const
  {
    const double lnx   = log(x);
    const double lnx2  = lnx * lnx;
    const double ln1mx = log(1 - x);
    const double pqq   = 2 / ( 1 - x ) - 1 - x;
    const double pqqmx = 2 / ( 1 + x ) - 1 + x;
    const double S2x   = - 2 * dilog(-x) + lnx2 / 2 - 2 * lnx * log(1+x) - Pi2 / 6;
    const double gqq1  =
      + 2 * CF * _nf * ( ( - 10 / 9. - 2 * lnx / 3 ) * pqq - 4 * ( 1 - x ) / 3 )
      + 4 * CA * CF * ( ( 67 / 18. + 11 * lnx / 6 + lnx2 / 2 - Pi2 / 6 ) * pqq
                        + 20 * ( 1 - x ) / 3 + lnx * ( 1 + x ) )
      + 4 * CF * CF * ( ( - 3 * lnx / 2 - 2 * ln1mx * lnx ) * pqq - 5 * ( 1 - x )
                        - lnx2 * ( 1 + x ) / 2 - lnx * ( 1.5 + 7 * x / 2 ) )
      + 4 * CF * ( CF - CA / 2 ) * ( 2 * pqqmx * S2x + 4 * ( 1 - x ) + 2 * lnx * ( 1 + x ) );
    const double gqq1l = _a2 / ( 1 - x );
    return gqq1 - gqq1l;
  }
  double P1nsp::Singular(double const& x) const
  {
    return _a2 / ( 1 - x );
  }
  double P1nsp::Local(double const& x) const
  {
    const double p1delta =
      - 1 / 3. * CF * _nf + 3 / 2. * CF * CF + 17 / 6. * CA * CF + 24 * zeta3 * CF * CF - 12 * zeta3 * CA * CF
      - 8 / 3. * zeta2 * CF * _nf - 12 * zeta2 * CF * CF + 44 / 3. * zeta2 * CA * CF;
    return log(1 - x) * _a2 + p1delta;
  }

  //_________________________________________________________________________________
  P1nsm::P1nsm(int const& nf):
    P1nsp(nf)
  {
  }
  double P1nsm::Regular(double const& x) const
  {
    const double lnx   = log(x);
    const double lnx2  = lnx * lnx;
    const double ln1mx = log(1 - x);
    const double pqq   = 2 / ( 1 - x ) - 1 - x;
    const double pqqmx = 2 / ( 1 + x ) - 1 + x;
    const double S2x   = - 2 * dilog(-x) + lnx2 / 2 - 2 * lnx * log(1+x) - Pi2 / 6;
    const double gqq1  =
      + 2 * CF * _nf * ( ( - 10 / 9. - 2 * lnx / 3 ) * pqq - 4 * ( 1 - x ) / 3 )
      + 4 * CA * CF * ( ( 67 / 18. + 11 * lnx / 6 + lnx2 / 2 - Pi2 / 6 ) * pqq
                        + 20 * ( 1 - x ) / 3 + lnx * ( 1 + x ) )
      + 4 * CF * CF * ( ( - 3 * lnx / 2 - 2 * ln1mx * lnx ) * pqq - 5 * ( 1 - x )
                        - lnx2 * ( 1 + x ) / 2 - lnx * ( 1.5 + 7 * x / 2 ) )
      - 4 * CF * ( CF - CA / 2 ) * ( 2 * pqqmx * S2x + 4 * ( 1 - x ) + 2 * lnx * ( 1 + x ) );
    const double gqq1l = _a2 / ( 1 - x );
    return gqq1 - gqq1l;
  }

  //_________________________________________________________________________________
  P1ps::P1ps(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double P1ps::Regular(double const& x) const
  {
    const double lnx  = log(x);
    const double lnx2 = lnx * lnx;
    return
      _nf * CF * ( - 8 + 24 * x - 224 / 9. * x * x + 80 / 9. / x
                   + ( 4 + 20 * x ) * lnx + 32 / 3. * x * x * lnx
                   - ( 4 + 4 * x ) * lnx2 );
  }

  //_________________________________________________________________________________
  P1qg::P1qg(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double P1qg::Regular(double const& x) const
  {
    const double lnx   = log(x);
    const double lnx2  = lnx * lnx;
    const double ln1mx = log(1 - x);
    const double pqg   = x * x + ( 1 - x ) * ( 1 - x );
    const double pqgmx = x * x + ( 1 + x ) * ( 1 + x );
    const double S2x   = - 2 * dilog(-x) + lnx2 / 2 - 2 * lnx * log(1+x) - Pi2 / 6;
    return
      + 2 * CF * _nf * ( 4  + 4 * ln1mx + ( 10 - 4 * ( ln1mx - lnx ) + 2 * ( - ln1mx + lnx ) * ( - ln1mx + lnx ) - 2 * Pi2 / 3 ) * pqg
                         - lnx * ( 1 - 4 * x ) - lnx2 * ( 1  - 2 * x ) - 9 * x )
      + 2 * CA * _nf * ( 182 / 9. - 4 * ln1mx
                         + ( - 218 / 9. + 4 * ln1mx - 2 * ln1mx * ln1mx + 44 * lnx / 3 - lnx2 + Pi2 / 3 ) * pqg
                         + 2 * pqgmx * S2x + 40 / ( 9 * x ) + 14 * x / 9 - lnx2 * ( 2 + 8 * x )
                         + lnx * ( - 38 / 3. + 136 * x / 3 ) );
  }

  //_________________________________________________________________________________
  P1gq::P1gq(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double P1gq::Regular(double const& x) const
  {
    const double lnx   = log(x);
    const double lnx2  = lnx * lnx;
    const double ln1mx = log(1 - x);
    const double pgq   = ( 1 + ( 1 - x ) * ( 1 - x ) ) / x;
    const double pgqmx = - ( 1 + ( 1 + x ) * ( 1 + x ) ) / x;
    const double S2x   = - 2 * dilog(-x) + lnx2 / 2 - 2 * lnx * log(1+x) - Pi2 / 6;
    return
      + 2 * CF * _nf * ( - ( 20 / 9. + 4 * ln1mx / 3 ) * pgq - 4 * x / 3 )
      + 4 * CF * CF  * ( - 2.5 - ( 3 * ln1mx + ln1mx * ln1mx ) * pgq - lnx2 * ( 1 - x / 2 ) - 7 * x / 2
                         - 2 * ln1mx * x + lnx * ( 2 + 7 * x / 2 ) )
      + 4 * CA * CF  * ( 28 / 9. + pgq * ( 0.5 + 11 * ln1mx / 3 + ln1mx * ln1mx - 2 * ln1mx * lnx + lnx2 / 2 - Pi2 / 6 ) + pgqmx * S2x
                         + 65 * x / 18 + 2 * ln1mx * x + 44 * x * x / 9 + lnx2 * ( 4 + x ) - lnx * ( 12 + 5 * x + 8 * x * x / 3 ) );
  }

  //_________________________________________________________________________________
  P1gg::P1gg(int const& nf):
    Expression(),
    _nf(nf)
  {
    _a2g = - 40 / 9. * CA * _nf + ( 268 / 9. - 8 * zeta2 ) * CA * CA;
  }
  double P1gg::Regular(double const& x) const
  {
    const double lnx   = log(x);
    const double lnx2  = lnx * lnx;
    const double ln1mx = log(1 - x);
    const double pgg   = ( 1 / ( 1 - x ) +  1 / x - 2 + x * ( 1 - x ) );
    const double pggmx = ( 1 / ( 1 + x ) -  1 / x - 2 - x * ( 1 + x ) );
    const double S2x   = - 2 * dilog(-x) + lnx2 / 2 - 2 * lnx * log(1+x) - Pi2 / 6;
    const double ggg1  =
      + 2 * CF * _nf * ( - 16 + 4 / ( 3 * x ) + 8 * x + ( 20 * x * x ) / 3 - lnx2 * ( 2 + 2 * x ) - lnx * ( 6 + 10 * x ) )
      + 2 * CA * _nf * ( 2 - 20 * pgg / 9 - 2 * x - 4 * lnx * ( 1 + x ) / 3 + 26 * ( - 1 / x + x * x ) / 9 )
      + 4 * CA *  CA * ( pgg * ( 67 / 9. - 4 * ln1mx * lnx + lnx2 - Pi2 / 3 ) + 2 * pggmx * S2x
                         + 27 * ( 1 - x ) / 2 + 4 * lnx2 * ( 1 + x ) + 67 * ( - 1 / x + x * x ) / 9
                         - lnx * ( 25 / 3. - 11 * x / 3 + 44 * x * x / 3 ) );
    const double ggg1l = _a2g / ( 1 - x );
    return ggg1 - ggg1l;
  }
  double P1gg::Singular(double const& x) const
  {
    return _a2g / ( 1 - x );
  }
  double P1gg::Local(double const& x) const
  {
    const double p1delta = ( - 2 * CF - 8 / 3. * CA ) * _nf + ( 32 / 3. + 12 * zeta3 ) * CA * CA;
    return log(1 - x) * _a2g + p1delta;
  }

  //_________________________________________________________________________________
  P2nsp::P2nsp(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double P2nsp::Regular(double const& x) const
  {
    const double x_2  = x * x;
    const double x_3  = x_2 * x;
    const double dl   = log(x);
    const double dl_2 = dl * dl;
    const double dl_3 = dl_2 * dl;
    const double dl_4 = dl_3 * dl;
    const double dl1  = log(1 - x);
    const double d81  = 1. / 81.;
    return
      1641.1 - 3135. * x + 243.6 * x_2 - 522.1 * x_3
      + 128. * d81 * dl_4 + 2400. * d81 * dl_3
      + 294.9 * dl_2 + 1258. * dl
      + 714.1 * dl1 + dl * dl1 * ( 563.9 + 256.8 * dl )
      + _nf * ( -197.0 + 381.1 * x + 72.94 * x_2 + 44.79 * x_3
                - 192. * d81 * dl_3  - 2608. * d81 * dl_2 - 152.6 * dl
                - 5120. * d81 * dl1 - 56.66 * dl * dl1 - 1.497 * x * dl_3 )
      + _nf * _nf * ( 32. * x * dl / ( 1 - x ) * ( 3. * dl + 10. ) + 64.
                      + ( 48. * dl_2 + 352. * dl + 384. ) * ( 1 - x ) ) * d81;
  }
  double P2nsp::Singular(double const& x) const
  {
    return ( 1174.898 - _nf * 183.187 - _nf * _nf * 64. / 81. ) / ( 1 - x );
  }
  double P2nsp::Local(double const& x) const
  {
    const double dl1 = log(1 - x);
    return
      1174.898 * dl1 + 1295.624 - 0.24
      - _nf * ( 183.187 * dl1 + 173.938 - 0.011 )
      + _nf * _nf * ( - 64. / 81. * dl1 + 1.13067 );
  }

  //_________________________________________________________________________________
  P2nsm::P2nsm(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double P2nsm::Regular(double const& x) const
  {
    const double x_2  = x * x;
    const double x_3  = x_2 * x;
    const double dl   = log(x);
    const double dl_2 = dl * dl;
    const double dl_3 = dl_2 * dl;
    const double dl1  = log(1 - x);
    const double d81  = 1. / 81.;
    return
      1860.2 - 3505.* x + 297.0 * x_2 - 433.2 * x_3
      + 116. * d81 * dl_3 * dl + 2880. * d81 * dl_3
      + 399.2 * dl_2 + 1465.2 * dl
      + 714.1 * dl1 + dl * dl1 * ( 684.0 + 251.2 * dl )
      + _nf * ( -216.62 + 406.5 * x + 77.89 * x_2 + 34.76 * x_3
                - 256. * d81 * dl_3  - 3216. * d81 * dl_2 - 172.69 * dl
                - 5120. * d81 * dl1 - 65.43 * dl * dl1 - 1.136 * x * dl_3 )
      + _nf * _nf * ( 32.* x * dl / ( 1 - x ) * ( 3. * dl + 10. ) + 64.
                      + ( 48.* dl_2 + 352.* dl + 384. ) * ( 1.-x ) ) * d81;
  }
  double P2nsm::Singular(double const& x) const
  {
    return ( 1174.898 - _nf * 183.187 - _nf * _nf * 64. / 81. ) / ( 1 - x );
  }
  double P2nsm::Local(double const& x) const
  {
    const double dl1 = log(1 - x);
    return
      1174.898 * dl1 + 1295.624 - 0.154
      - _nf * ( 183.187 * dl1 + 173.938  - 0.005 )
      + _nf * _nf * ( - 64. / 81. * dl1 + 1.13067 );
  }

  //_________________________________________________________________________________
  P2nss::P2nss(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double P2nss::Regular(double const& x) const
  {
    const double x_2  = x * x;
    const double d27  = 1. / 27.;
    const double dl   = log(x);
    const double dl_2 = dl * dl;
    const double dl_3 = dl_2 * dl;
    const double dl_4 = dl_3 * dl;
    const double x1   = 1 - x;
    const double dl1  = log(x1);
    return
      _nf * ( x1 * ( 151.49 + 44.51 * x - 43.12 * x_2 + 4.820 * x_2 * x )
              + 40. * d27 * dl_4 - 80. * d27 * dl_3 + 6.892 * dl_2
              + 178.04 * dl + dl * dl1 * ( - 173.1 + 46.18 * dl )
              + x1 * dl1 * ( - 163.9 / x - 7.208 * x ) );
  }

  //_________________________________________________________________________________
  P2ps::P2ps(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double P2ps::Regular(double const& x) const
  {
    const double x_2   = x * x;
    const double x_3   = x_2 * x;
    const double dl    = log(x);
    const double dl_2  = dl * dl;
    const double dl_3  = dl_2 * dl;
    const double dl_4  = dl_3 * dl;
    const double dl1   = log(1 - x);
    const double dl1_2 = dl1 * dl1;
    const double dl1_3 = dl1_2 * dl1;
    const double  p2ps1 =
      - 3584. / ( 27. * x ) * dl - 506.0 / x + 160. / 27. * dl_4
      - 400. / 9. * dl_3 + 131.4 * dl_2 - 661.6 * dl
      - 5.926 * dl1_3 - 9.751 * dl1_2 - 72.11 * dl1
      + 177.4 + 392.9 * x - 101.4 * x_2 - 57.04 * dl * dl1;
    const double p2ps2  =
      256. / ( 81. * x ) + 32. / 27. * dl_3 + 17.89 * dl_2
      + 61.75 * dl + 1.778 * dl1_2 + 5.944 * dl1 + 100.1
      - 125.2 * x + 49.26 * x_2 - 12.59 * x_3
      - 1.889 * dl * dl1;
    return ( 1 - x ) * _nf * ( p2ps1 + _nf * p2ps2 );
  }

  //_________________________________________________________________________________
  P2qg::P2qg(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double P2qg::Regular(double const& x) const
  {
    const double x_2   = x * x;
    const double x_3   = x_2 * x;
    const double dl    = log(x);
    const double dl_2  = dl * dl;
    const double dl_3  = dl_2 * dl;
    const double dl_4  = dl_3 * dl;
    const double dl1   = log(1 - x);
    const double dl1_2 = dl1 * dl1;
    const double dl1_3 = dl1_2 * dl1;
    const double dl1_4 = dl1_3 * dl1;
    const double p2qg1 =
      - 896. / ( 3. * x ) * dl - 1268.3 / x + 536./27. * dl_4
      - 44. / 3. * dl_3 + 881.5 * dl_2 + 424.9 * dl
      + 100. / 27. * dl1_4 - 70. / 9. * dl1_3
      - 120.5 * dl1_2 + 104.42 * dl1
      + 2522. - 3316. * x + 2126. * x_2
      + dl * dl1 * ( 1823. - 25.22 * dl ) - 252.5 * x * dl_3;
    const double p2qg2 =
      1112. / ( 243. * x ) - 16. / 9. * dl_4
      - 376. / 27. * dl_3 - 90.8 * dl_2 - 254.0 * dl
      + 20./27. * dl1_3 + 200. / 27. * dl1_2 - 5.496 * dl1
      - 252.0  + 158.0 * x + 145.4 * x_2 - 139.28 * x_3
      - dl * dl1 * ( 53.09  + 80.616 * dl ) - 98.07 * x * dl_2
      + 11.70 * x * dl_3;
    return _nf * ( p2qg1 + _nf * p2qg2 );
  }

  //_________________________________________________________________________________
  P2gq::P2gq(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double P2gq::Regular(double const& x) const
  {
    const double x_2   = x * x;
    const double x_3   = x_2 * x;
    const double dl    = log(x);
    const double dl_2  = dl * dl;
    const double dl_3  = dl_2 * dl;
    const double dl_4  = dl_3 * dl;
    const double dl1   = log(1 - x);
    const double dl1_2 = dl1 * dl1;
    const double dl1_3 = dl1_2 * dl1;
    const double dl1_4 = dl1_3 * dl1;
    const double p2gq0 =
      1189.3 * dl / x + 6163.1 / x - 4288. / 81. * dl_4
      + 1568. / 9. * dl_3 - 1794. * dl_2 + 4033. * dl
      + 400. / 81. * dl1_4 + 2200. / 27. * dl1_3
      + 606.3 * dl1_2 + 2193. * dl1
      - 4307. + 489.3 * x + 1452.* x_2 + 146.0 * x_3
      - 447.3 * dl_2 * dl1 - 972.9 * x * dl_2;
    const double p2gq1 =
      71.082 * dl / x  - 46.41 / x + 128. / 27. * dl_4
      + 704/81. * dl_3 + 20.39 * dl_2 + 174.8 * dl
      - 400./81. * dl1_3 - 68.069 * dl1_2 - 296.7 * dl1
      - 183.8 + 33.35 * x - 277.9 * x * x + 108.6 * x * dl_2
      - 49.68 * dl * dl1;
    const double p2gq2 =
      ( 64. * ( - 1. / x + 1. + 2. * x )
        + 320. * dl1 * ( 1. / x - 1. + 0.8 * x )
        + 96. * dl1_2 * ( 1. / x - 1. + 0.5 * x ) ) / 27.;
    return ( p2gq0 + _nf * ( p2gq1 + _nf * p2gq2 ) );
  }

  //_________________________________________________________________________________
  P2gg::P2gg(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double P2gg::Regular(double const& x) const
  {
    const double x_2   = x * x;
    const double x_3   = x_2 * x;
    const double dl    = log(x);
    const double dl_2  = dl * dl;
    const double dl_3  = dl_2 * dl;
    const double dl_4  = dl_3 * dl;
    const double dl1   = log(1 - x);
    const double p2gga0 =
      2675.8 * dl / x + 14214. / x - 144. * dl_4 + 72. * dl_3
      - 7471. * dl_2 + 274.4 * dl + 3589. * dl1 - 20852.
      + 3968. * x - 3363. * x_2 + 4848. * x_3
      + dl * dl1 * ( 7305. + 8757. * dl );
    const double p2gga1 =
      157.27 * dl / x + 182.96 / x + 512./27. * dl_4
      + 832. / 9. * dl_3 + 491.3 * dl_2 + 1541. * dl
      - 320.0 * dl1 - 350.2 + 755.7 * x - 713.8 * x_2
      + 559.3 * x_3 + dl * dl1 * ( 26.15 - 808.7 * dl );
    const double p2gga2 =
      - 680. / ( 243. * x ) - 32. / 27. * dl_3 + 9.680 * dl_2
      - 3.422 * dl - 13.878 + 153.4 * x - 187.7 * x_2
      + 52.75 * x_3 - dl * dl1 * ( 115.6 - 85.25 * x + 63.23 * dl);
    return p2gga0 + _nf * ( p2gga1 + _nf * p2gga2 );
  }
  double P2gg::Singular(double const& x) const
  {
    return ( 2643.521 - _nf * 412.172 - _nf * _nf * 16. / 9. ) / ( 1 - x );
  }
  double P2gg::Local(double const& x) const
  {
    const double dl1 = log(1 - x);
    return
      2643.521 * dl1 + 4425.448 + 0.446
      - _nf * ( 412.172 * dl1 +  528.720 + 0.003 )
      + _nf * _nf * ( - 16. / 9. * dl1 + 6.4630 );
  }

  // //_________________________________________________________________________________
  // P3nsp::P3nsp(int const& nf, int const& imod, double const& rho):
  //   Expression(),
  //   _nf(nf),
  //   _imod(imod),
  //   _rho(rho)
  // {
  //   const int nf2 = _nf * _nf;
  //   const int nf3 = _nf * nf2;

  //   // Moments for the known exact small-x and large-x contributions (Vogt)
  //   std::vector<double> N(8, 0.);
  //   N[0] = -0.00021211
  //          - _nf * ( 0.1654801313006386 + 0.20740623526104135 - 0.1502823524 + 0.01076711056 - 0.2333500675 )
  //          - nf2 * ( -0.004654314166031352 -0.007842937752425193 + 4.7723213922e-03 + 7.774039377e-03 )
  //          - nf3 * ( -6.62104090137594e-05 - 0.0001312258806063389 + 7.653104787e-05 + 1.209052801e-04 )
  //          + _rho * 0.375;
  //   N[1] = -0.00021141
  //          - _nf * ( 0.11120681844515805 + 0.3802447646452425 - 0.2688473229 + 0.01076711056 - 0.2333500675 )
  //          - nf2 * ( 9.571697043e-3 + 7.774039377e-03 -0.0029670140315604917 - 0.014378719212779521 )
  //          - nf3 * ( -3.609651149299798e-05 -0.00024058078111162135 + 1.55772043e-04 + 1.209052801e-04 )
  //          + _rho * 0.0234375;
  //   N[2] = -0.00021069
  //          - _nf * ( 0.08533032993183774 + 0.4735775705127111 - 0.3363034306 + 0.01076711056 - 0.2333500675 )
  //          - nf2 * ( 0.01237066021 + 7.774039377e-03 - 0.002236654071582081 -0.01790804120137086 )
  //          - nf3 * ( -2.4727034394311423e-05 -0.0002996324273844739 + 2.034542201e-04 + 1.209052801e-04 )
  //          + _rho * 0.004629629629528962;
  //   N[3] = -0.00020986
  //          - _nf * ( 0.06978655862237221 + 0.5377747385697003 - 0.3849568093 + 0.01076711056 - 0.2333500675 )
  //          - nf2 * ( -0.001806806533621782 -0.020335617172359613 + 0.01436839622 + 7.774039377e-03 )
  //          - nf3 * ( -1.875753442493042e-05 -0.00034024996185786445 + 2.381022604e-04 + 1.209052801e-04 )
  //          + _rho * 0.0014648437499999065;
  //   N[4] = -0.00020809
  //          - _nf * ( 0.059311724466073266 + 0.5867456552285572 - 0.4234530704 + 0.01076711056 - 0.2333500675 )
  //          - nf2 * ( -0.0015200868207649136 -0.02218742191946 + 0.01593349271 + 7.774039377e-03 )
  //          - nf3 * ( -1.5092063174265756e-05 - 0.0003712338503343612 + 2.654206822e-04 + 1.209052801e-04 )
  //          + _rho * 0.0005999999999999996;
  //   N[5] = -0.0002073
  //          - _nf * ( 0.0517320184770643 + 0.6263413910511195 - 0.4554694245 + 0.01076711056 - 0.2333500675 )
  //          - nf2 * ( -0.001314205205204153 -0.023684710035832085 + 0.0172249122 + 7.774039377e-03 )
  //          - nf3 * ( -1.2617371403920047e-05 -0.0003962860639046623 + 2.879982076e-04 + 1.209052801e-04 )
  //          + _rho * 0.0002893518518518518;
  //   N[6] = -0.00020562
  //          - _nf * ( 0.045972268757607376 + 0.6595795697788507 - 0.4829482701 + 0.01076711056 - 0.2333500675 )
  //          - nf2 * ( -0.0011588022146498728 -0.024941591085900227 + 0.0183264033 + 7.774039377e-03 )
  //          - nf3 * ( -1.0836262424080888e-05 -0.0004173158524633704 + 3.072468902e-04 + 1.209052801e-04 )
  //          + _rho * 0.00015618492294877136;
  //   N[7] = -0.00020381
  //          - _nf * ( 0.04143575048971359 + 0.6882213832196611 - 0.5070540331 + 0.01076711056 - 0.2333500675 )
  //          - nf2 * ( -0.0010371493846056854 -0.026024663442187512 + 0.01928783511 + 7.774039377e-03 )
  //          - nf3 * ( -9.493881167514427e-06 -0.00043543752168996016 + 3.240261808e-04 + 1.209052801e-04 )
  //          + _rho * 9.155273437499997e-05;

  //   // Matrix
  //   const std::vector<std::vector<double>>  inv_A
  //   {
  //     {9.67452285e-02, 7.12205880e03, 2.55568773e03, 4.41612871e02, -3.63251998e02, 8.54599881e03,  -8.03082218e03, 5.66780493e01},
  //     {-1.10377154e01, -7.11199538e05, -2.58657431e05, -4.59602884e04, 2.63108547e04, -8.24798082e05, 7.81924565e05, -3.25280541e03},
  //     {1.99489100e02, 1.15489637e07, 4.23773320e06, 7.69318756e05, -3.54975874e05, 1.31604354e07, -1.25178270e07, 4.09448382e04},
  //     {-1.28368247e03, -6.79475656e07, -2.50856870e07, -4.63268153e06, 1.85137884e06, -7.66032630e07, 7.29666144e07, -2.06388099e05},
  //     {3.82370653e03, 1.87306734e08, 6.94570801e07, 1.30090317e07, -4.68326682e06, 2.09632375e08, -1.99805999e08, 5.11458122e05},
  //     {-5.75484319e03, -2.63212244e08, -9.79232841e07, -1.85597818e07, 6.16625773e06, -2.93018936e08, 2.79351504e08, -6.64139088e05},
  //     {4.25513991e03, 1.82949771e08, 6.82322632e07, 1.30646558e07, -4.07104678e06, 2.02835925e08, -1.93381943e08, 4.34087442e05},
  //     {-1.22905233e03, -4.99408525e07, -1.86617424e07, -3.60495568e06, 1.06569809e06, -5.51895151e07, 5.26130529e07, -1.12766384e05}
  //   };

  //   // Matrix multiplication of inv_A and N
  //   _C.resize(N.size(), 0.);
  //   for (int i = 0; i < (int) N.size(); i++)
  //     for (int j = 0; j < (int) N.size(); j++)
  //       _C[i] += inv_A[j][i] * N[j];
  // }
  // double P3nsp::Regular(double const& y) const
  // {
  //   const double y2   = y * y;
  //   const double y3   = y2 * y;
  //   const double omy  = 1 - y;
  //   const double dm   = 1 / omy;
  //   const double dl   = log(y);
  //   const double dl2  = dl * dl;
  //   const double dl3  = dl2 * dl;
  //   const double dl4  = dl3 * dl;
  //   const double dl5  = dl4 * dl;
  //   const double dl6  = dl5 * dl;
  //   const double dlm  = log(omy);
  //   const double dlm2 = dlm * dlm;
  //   const double dlm3 = dlm2 * dlm;

  //   // Leading large-n_c, nf^0 and nf^1, parametrized.
  //   const double p3nsa0 =
  //     2.5e4 * ( omy * ( 3.5254 + 8.6935 * y - 1.5051 * y2 + 1.8300 * y3 )
  //               + 11.883 * y * dl - 0.09066 * y * dl2 + 11.410 * omy * dlm + 13.376 * dl * dlm )
  //     + 5.167133e4 * dl + 1.712095e4 * dl2 + 2.863226e3 * dl3 + 2.978255e2 * dl4
  //     + 1.6e1 * dl5 + 5e-1 * dl6 - 2.973385e4 + 1.906980e4 * dlm;
  //   const double p3nsa1 =
  //     2.5e4* ( omy * ( - 0.74077 + 1.4860 * y - 0.23631 * y2 + 0.31584 * y3 )
  //              + 2.5251 * omy * dlm + 2.5203 * dl * dlm + 2.2242 * y * dl
  //              - 0.02460 * y * dl2 + 0.00310 * y * dl3 )
  //     - 9.239374e3 * dl - 2.917312e3 * dl2 - 4.305308e2 * dl3 - 3.6e1 * dl4
  //     - 4. / 3. * dl5 + 8.115605e3 - 3.079761e3 * dlm;

  //   // Nonleading large-n_c, nf^0 and nf^1: two approximations
  //   const double p3npa01 =
  //     3948.16 * omy - 2464.61 * ( 2 * y - y2 ) * omy - 1839.44 * dl2 - 402.156 * dl3
  //     - 1777.27 * dlm2 * omy - 204.183 * dlm3 * omy + 507.152 - 5.587553e+1 * dl4
  //     - 2.831276 * dl5 - 1.488340e-1 * dl6 - 2.601749e+3 - 2.118867e+3 * dlm;
  //   const double p3npa02 =
  //     ( 8698.39 - 10490.47 * y ) * y * omy + 1389.73 * dl + 189.576 * dl2
  //     - 173.936 * dlm2 * omy + 223.078 * dlm3 * omy + 505.209 - 5.587553e+1 * dl4
  //     - 2.831276 * dl5 - 1.488340e-1 * dl6 - 2.601749e+3 - 2.118867e+3 * dlm;

  //   const double p3npa11 =
  //     ( - 1116.34 + 1071.24 * y ) * y * omy - 59.3041 * dl2 - 8.4620 * dl3
  //     - 143.813 * dlm * omy - 18.8803 * dlm3 * omy - 7.33927 + 4.658436 * dl4
  //     + 2.798354e-1 * dl5 + 3.121643e+2 + 3.379310e+2 * dlm;
  //   const double p3npa12 =
  //     ( - 690.151 - 656.386 * y2 ) * omy + 133.702 * dl2 + 34.0569 * dl3
  //     - 745.573 * dlm * omy + 8.61438 * dlm3 * omy - 7.53662 + 4.658437 * dl4
  //     + 2.798354e-1 * dl5 + 3.121643e+2 + 3.379310e+2 * dlm;

  //   // nf^2 (parametrized) and nf^3 (exact)
  //   const double p3nspa2 =
  //     2.5e2 *  ( omy * ( 3.0008 + 0.8619 * y - 0.12411 * y2 + 0.31595 * y3 )
  //                - 0.37529 * y * dl - 0.21684 * y * dl2 - 0.02295 * y * dl3
  //                + 0.03394 * omy * dlm + 0.40431 * dl * dlm )
  //     + 3.930056e+2 * dl + 1.125705e+2 * dl2 + 1.652675e+1 * dl3
  //     + 7.901235e-1 * dl4 - 3.760092e+2 + 2.668861e+1 * dlm;
  //   const double p3nsa3  =
  //     - 2.426296e0 - 8.460488e-1 * y + ( 5.267490e-1 * dm - 3.687243e0 + 3.160494e0 * y ) * dl
  //     - ( 1.316872e0 * ( dm + 1e-1 ) - 1.448560e0 * y ) * dl2
  //     - ( 2.633745e-1 * dm - 1.31687e-1 * ( 1 + y ) ) * dl3;

  //   // Assembly
  //   const double p3nspai = p3nsa0 + _nf * ( p3nsa1 + _nf * ( p3nspa2 + _nf * p3nsa3 ) )
  //                          + ( _C[1] * omy * dlm + _C[2] * omy * dlm2 + _C[3] * omy * dlm3
  //                              + _C[4] + _C[5] * y + _C[6] * y2 + _C[7] * dl2 + _rho * dl3 ) * pow(FourPi, 4);
  //   if (_imod == 1)
  //     return p3nspai + p3npa01 + _nf * p3npa11;
  //   else if (_imod == 2)
  //     return p3nspai + p3npa02 + _nf * p3npa12;
  //   else
  //     return p3nspai + 0.5 * ( ( p3npa01 + p3npa02 ) + _nf * ( p3npa11 + p3npa12 ) );
  // }
  // double P3nsp::Singular(double const& y) const
  // {
  //   const double d1 = 1 / ( 1 - y );
  //   const double a4qi =
  //     2.120902e+4
  //     - 5.179372e+3 * _nf
  //     + 1.955772e+2 * _nf * _nf
  //     + 3.272344 * _nf * _nf * _nf
  //     + _C[0] * pow(FourPi, 4);
  //   const double a4ap1 = - 507.152 + 7.33927 * _nf;
  //   const double a4ap2 = - 505.209 + 7.53662 * _nf;

  //   if (_imod == 1)
  //     return ( a4qi + a4ap1 ) * d1;
  //   else if (_imod == 2)
  //     return ( a4qi + a4ap2 ) * d1;
  //   else
  //     return ( a4qi + 0.5 * ( a4ap1 + a4ap2 ) ) * d1;
  // }
  // double P3nsp::Local(double const& y) const
  // {
  //   const double dl1 = log(1 - y);
  //   const double a4qi  =
  //     2.120902e+4
  //     - 5.179372e+3 * _nf
  //     + 1.955772e+2 * _nf * _nf
  //     + 3.272344 * _nf * _nf * _nf
  //     + _C[0] * pow(FourPi, 4);
  //   const double a4ap1 = - 507.152 + 7.33927 * _nf;
  //   const double a4ap2 = - 505.209 + 7.53662 * _nf;

  //   const double b4qi =
  //     2.579609e+4 + 0.08
  //     - ( 5.818637e+3 + 0.97 ) * _nf
  //     + ( 1.938554e+2 + 0.0037)* _nf * _nf
  //     + 3.014982 * _nf * _nf * _nf;
  //   const double b4ap1 = - 2405.03 + 267.965 * _nf;
  //   const double b4ap2 = - 2394.47 + 269.028 * _nf;

  //   if (_imod == 1)
  //     return ( a4qi + a4ap1 ) * dl1 + b4qi + b4ap1;
  //   else if (_imod == 2)
  //     return ( a4qi + a4ap1 ) * dl1 + b4qi + b4ap2;
  //   else
  //     return ( a4qi + 0.5 * ( a4ap1 + a4ap2 ) ) * dl1
  //            + b4qi + 0.5 * ( b4ap1 + b4ap2 );
  // }

  //_________________________________________________________________________________
  aP3nsp::aP3nsp(int const& nf, int const& imod):
    Expression(),
    _nf(nf),
    _imod(imod)
  {
  }
  double aP3nsp::Regular(double const& y) const
  {
    const double y2   = y * y;
    const double y3   = y2 * y;
    const double omy  = 1 - y;
    const double dm   = 1 / omy;
    const double dl   = log(y);
    const double dl2  = dl * dl;
    const double dl3  = dl2 * dl;
    const double dl4  = dl3 * dl;
    const double dl5  = dl4 * dl;
    const double dl6  = dl5 * dl;
    const double dlm  = log(omy);
    const double dlm2 = dlm * dlm;
    const double dlm3 = dlm2 * dlm;

    // Leading large-n_c, nf^0 and nf^1, parametrized
    const double p3nsa0  =
      2.5e+4 * ( omy * ( 3.5254 + 8.6935 * y - 1.5051 * y2 + 1.8300 * y3 )
                 + 11.883 * y * dl - 0.09066 * y * dl2 + 11.410 * omy * dlm + 13.376 * dl * dlm )
      + 5.167133e+4 * dl + 1.712095e+4 * dl2 + 2.863226e+3 * dl3 + 2.978255e+2 * dl4
      + 1.6e+1 * dl5 + 5.e-1 * dl6 - 2.973385e+4 + 1.906980e+4 * dlm;
    const double p3nsa1  =
      2.5e+4 * ( omy * ( - 0.74077 + 1.4860 * y - 0.23631 * y2 + 0.31584 * y3 )
                 + 2.5251 * omy * dlm + 2.5203 * dl * dlm + 2.2242 * y * dl
                 - 0.02460 * y * dl2 + 0.00310 * y * dl3 )
      - 9.239374e+3 * dl - 2.917312e+3 * dl2 - 4.305308e+2 *dl3 - 3.6e+1 * dl4
      - 4. / 3. * dl5 + 8.115605e+3 - 3.079761e+3 * dlm;

    // Nonleading large-n_c, nf^0 and nf^1: two approximations
    const double p3npa01 =
      3948.16 * omy - 2464.61 * ( 2 * y - y2 ) * omy - 1839.44 * dl2 - 402.156 * dl3
      - 1777.27 * dlm2 * omy - 204.183 * dlm3 * omy + 507.152 - 5.587553e1 * dl4 - 2.831276e0 * dl5
      - 1.488340e-1 * dl6 - 2.601749e3 - 2.118867e3 * dlm;
    const double p3npa02 =
      ( 8698.39 - 10490.47 * y ) * y * omy + 1389.73 * dl + 189.576 * dl2
      - 173.936 * dlm2 * omy + 223.078 * dlm3 * omy + 505.209 - 5.587553e1 * dl4 - 2.831276e0 * dl5
      - 1.488340e-1 * dl6 - 2.601749e3 - 2.118867e3 * dlm;

    const double p3npa11 =
      ( - 1116.34 + 1071.24 * y ) * y * omy - 59.3041 * dl2 - 8.4620 * dl3
      - 143.813 * dlm * omy - 18.8803 * dlm3 * omy - 7.33927 + 4.658436e0*dl4 + 2.798354e-1 * dl5
      + 3.121643e2 + 3.379310e2 * dlm;
    const double p3npa12 =
      ( - 690.151 - 656.386 * y2 ) * omy + 133.702 * dl2 + 34.0569 * dl3
      - 745.573 * dlm * omy + 8.61438 * dlm3 * omy - 7.53662 + 4.658437e0 * dl4 + 2.798354e-1 * dl5
      + 3.121643e2 + 3.379310e2 * dlm;

    // nf^2 (parametrized) and nf^3 (exact)
    const double p3nspa2 =
      2.5e+2 * ( omy * ( 3.0008 + 0.8619 * y - 0.12411 * y2 + 0.31595* y3 )
                 - 0.37529 * y * dl - 0.21684 * y * dl2 - 0.02295 * y * dl3
                 + 0.03394 * omy * dlm + 0.40431 * dl * dlm )
      + 3.930056e+2 * dl + 1.125705e+2 * dl2 + 1.652675e+1 * dl3
      + 7.901235e-1 * dl4 - 3.760092e+2 + 2.668861e+1 * dlm;
    const double p3nsa3  =
      - 2.426296 - 8.460488e-1 * y + ( 5.267490e-1 * dm - 3.687243 + 3.160494 * y ) * dl
      - ( 1.316872 * ( dm + 1e-1) - 1.448560 * y ) * dl2
      - ( 2.633745e-1 * dm - 1.31687e-1 * ( 1 + y ) ) * dl3;

    // Assembly
    const double p3nspai = p3nsa0 + _nf * p3nsa1 + _nf * _nf * p3nspa2 + _nf * _nf * _nf * p3nsa3;
    if (_imod == 1)
      return p3nspai + p3npa01 + _nf * p3npa11;
    else if (_imod == 2)
      return p3nspai + p3npa02 + _nf * p3npa12;
    else
      return p3nspai + 0.5 * ( ( p3npa01 + p3npa02 ) + _nf * ( p3npa11 + p3npa12 ) );
  }
  double aP3nsp::Singular(double const& y) const
  {
    const double d1 = 1 / ( 1 - y );

    const double a4qi  =
      2.120902e+4
      - 5.179372e+3 * _nf
      + 1.955772e+2 * _nf * _nf
      + 3.272344e+0 * _nf * _nf * _nf;
    const double a4ap1 = - 507.152 + 7.33927 * _nf;
    const double a4ap2 = - 505.209 + 7.53662 * _nf;

    if (_imod == 1)
      return ( a4qi + a4ap1 ) * d1;
    else if (_imod == 2)
      return ( a4qi + a4ap2 ) * d1;
    else
      return ( a4qi + 0.5 * ( a4ap1 + a4ap2 ) ) * d1;
  }
  double aP3nsp::Local(double const& y) const
  {
    const double dl1 = log(1 - y);

    const double a4qi  =
      2.120902e+4
      - 5.179372e+3 * _nf
      + 1.955772e+2 * _nf * _nf
      + 3.272344e+0 * _nf * _nf * _nf;
    const double a4ap1 = - 507.152 + 7.33927 * _nf;
    const double a4ap2 = - 505.209 + 7.53662 * _nf;

    const double b4qi =
      2.579609e+4 + 0.08
      - ( 5.818637e+3 + 0.97 ) * _nf
      + ( 1.938554e+2 + 0.0037 ) * _nf * _nf
      +   3.014982e+0 * _nf * _nf * _nf;
    const double b4ap1 = - 2405.03 + 267.965 * _nf;
    const double b4ap2 = - 2394.47 + 269.028 * _nf;

    if (_imod == 1)
      return ( a4qi + a4ap1 ) * dl1 + b4qi + b4ap1;
    else if (_imod == 2)
      return ( a4qi + a4ap1 ) * dl1 + b4qi + b4ap2;
    else
      return ( a4qi + 0.5 * ( a4ap1 + a4ap2 ) ) * dl1 + b4qi + 0.5 * ( b4ap1 + b4ap2 );
  }

  //_________________________________________________________________________________
  aP3nsm::aP3nsm(int const& nf, int const& imod):
    Expression(),
    _nf(nf),
    _imod(imod)
  {
  }
  double aP3nsm::Regular(double const& y) const
  {
    const double y2   = y * y;
    const double y3   = y2 * y;
    const double omy  = 1 - y;
    const double dm   = 1 / omy;
    const double dl   = log(y);
    const double dl2  = dl * dl;
    const double dl3  = dl2 * dl;
    const double dl4  = dl3 * dl;
    const double dl5  = dl4 * dl;
    const double dl6  = dl5 * dl;
    const double dlm  = log(omy);
    const double dlm2 = dlm * dlm;
    const double dlm3 = dlm2 * dlm;

    // Leading large-n_c, nf^0 and nf^1, parametrized
    const double p3nsa0  =
      2.5e+4 * ( omy * ( 3.5254 + 8.6935 * y - 1.5051 * y2 + 1.8300 * y3 )
                 + 11.883 * y * dl - 0.09066 * y * dl2 + 11.410 * omy * dlm + 13.376 * dl * dlm )
      + 5.167133e+4 * dl + 1.712095e+4 * dl2 + 2.863226e+3 * dl3 + 2.978255e+2 * dl4
      + 1.6e+1 * dl5 + 5.e-1 * dl6 - 2.973385e+4 + 1.906980e+4 * dlm;
    const double p3nsa1  =
      2.5e+4 * ( omy * ( - 0.74077 + 1.4860 * y - 0.23631 * y2 + 0.31584 * y3 )
                 + 2.5251 * omy * dlm + 2.5203 * dl * dlm + 2.2242 * y * dl
                 - 0.02460 * y * dl2 + 0.00310 * y * dl3 )
      - 9.239374e+3 * dl - 2.917312e+3 * dl2 - 4.305308e+2 *dl3 - 3.6e+1 * dl4
      - 4. / 3. * dl5 + 8.115605e+3 - 3.079761e+3 * dlm;

    // Nonleading large-n_c, nf^0 and nf^1: two approximations
    const double p3nma01 =
      ( 5992.88 * ( 1 + 2 * y ) + 31321.44 * y2 ) * omy + 511.228 - 1618.07 * dl + 2.25480 * dl3
      + 31897.82 * dlm * omy + 4653.76 * dlm2 * omy + 4.964335e-1 * ( dl6 + 6 * dl5 )
      - 2.601749e+3 - 2.118867e+3 * dlm;
    const double p3nma02 =
      ( 4043.59 - 15386.6 * y ) * y * omy + 502.481 + 1532.96 * dl2 + 31.6023 * dl3
      - 3997.39 * dlm * omy + 511.567 * dlm3 * omy + 4.964335e-1 * ( dl6 + 18 * dl5 )
      - 2.601749e+3 - 2.118867e+3 * dlm;

    const double p3nma11 =
      ( 114.457 * ( 1 + 2 * y ) + 2570.73 * y2 ) * omy - 7.08645 - 127.012 * dl2 + 2.69618 * dl4
      + 1856.63 * dlm * omy + 440.17 * dlm2 * omy + 3.121643e+2 + 3.379310e+2 * dlm;
    const double p3nma12 =
      ( - 335.995 * ( 2 + y ) - 1605.91 * y2 ) * omy - 7.82077 - 9.76627 * dl2 + 0.14218 * dl5
      - 1360.04 * dlm * omy + 38.7337 * dlm3 * omy + 3.121643e+2 + 3.379310e+2 * dlm;

    // nf^2 (parametrized) and nf^3 (exact)
    const double p3nsma2 =
      2.5e+2 * ( omy * ( 3.2206 + 1.7507 * y + 0.13281 * y2 + 0.45969 * y3 )
                 + 1.5641 * y * dl - 0.37902 * y * dl2 - 0.03248 * y *dl3
                 + 2.7511 * omy * dlm + 3.2709 * dl * dlm )
      + 4.378810e+2 * dl + 1.282948e+2 * dl2 + 1.959945e+1 * dl3
      + 9.876543e-1 * dl4 - 3.760092e+2 + 2.668861e+1 * dlm;
    const double p3nsa3  =
      - 2.426296 - 8.460488e-1 * y + ( 5.267490e-1 * dm - 3.687243 + 3.160494 * y ) * dl
      - ( 1.316872 * ( dm + 1e-1) - 1.448560 * y ) * dl2
      - ( 2.633744e-1 * dm - 1.31687e-1 * ( 1 + y ) ) * dl3;

    // Assembly
    const double p3nsmai = p3nsa0 + _nf * p3nsa1 + _nf * _nf * p3nsma2 + _nf * _nf * _nf * p3nsa3;
    if (_imod == 1)
      return p3nsmai + p3nma01 + _nf * p3nma11;
    else if (_imod == 2)
      return p3nsmai + p3nma02 + _nf * p3nma12;
    else
      return p3nsmai + 0.5 * ( ( p3nma01 + p3nma02 ) + _nf * ( p3nma11 + p3nma12 ) );
  }
  double aP3nsm::Singular(double const& y) const
  {
    const double d1 = 1 / ( 1 - y );

    const double a4qi  =
      2.120902e+4
      - 5.179372e+3 * _nf
      + 1.955772e+2 * _nf * _nf
      + 3.272344e+0 * _nf * _nf * _nf;
    const double a4ap1 = - 511.228 + 7.08645 * _nf;
    const double a4ap2 = - 502.481 + 7.82077 * _nf;

    if (_imod == 1)
      return ( a4qi + a4ap1 ) * d1;
    else if (_imod == 2)
      return ( a4qi + a4ap2 ) * d1;
    else
      return ( a4qi + 0.5 * ( a4ap1 + a4ap2 ) ) * d1;
  }
  double aP3nsm::Local(double const& y) const
  {
    const double dl1 = log(1 - y);

    const double a4qi  =
      2.120902e+4
      - 5.179372e+3 * _nf
      + 1.955772e+2 * _nf * _nf
      + 3.272344e+0 * _nf * _nf * _nf;
    const double a4ap1 = - 511.228 + 7.08645 * _nf;
    const double a4ap2 = - 502.481 + 7.82077 * _nf;

    const double b4qi =
      2.579609e+4 + 0.08
      - ( 5.818637e+3 + 0.97 ) * _nf
      + ( 1.938554e+2 + 0.0037 ) * _nf * _nf
      +   3.014982e+0 * _nf * _nf * _nf;
    const double b4ap1 = - 2426.05  + 266.674 * _nf - 0.05 * _nf;
    const double b4ap2 = - 2380.255 + 270.518 * _nf - 0.05 * _nf;

    if (_imod == 1)
      return ( a4qi + a4ap1 ) * dl1 + b4qi + b4ap1;
    else if (_imod == 2)
      return ( a4qi + a4ap1 ) * dl1 + b4qi + b4ap2;
    else
      return ( a4qi + 0.5 * ( a4ap1 + a4ap2 ) ) * dl1 + b4qi + 0.5 * ( b4ap1 + b4ap2 );
  }

  //_________________________________________________________________________________
  aP3nss::aP3nss(int const& nf, int const& imod):
    Expression(),
    _nf(nf),
    _imod(imod)
  {
  }
  double aP3nss::Regular(double const& y) const
  {
    const double y2   = y * y;
    const double omy  = 1 - y;
    const double dl   = log(y);
    const double dl2  = dl * dl;
    const double dl3  = dl2 * dl;
    const double dl4  = dl3 * dl;
    const double dl5  = dl4 * dl;
    const double dl6  = dl5 * dl;
    const double dlm  = log(omy);
    const double dlm2 = dlm * dlm;
    const double dlm3 = dlm2 * dlm;

    // nf^1: two approximations
    const double p3nsa11 =
      omy * y * ( 4989.2 - 1607.73 * y ) + 3687.6 * dl + 3296.6 * dl2 + 1271.11* dl3
      + 533.44 * dl4 + 97.27 * dl5 + 4 * dl6 + 60.40 * omy * dlm2 + 4.685 * omy * dlm3;
    const double p3nsa12 =
      1030.79 * omy * y + 1266.77 * omy * ( 2 - y2 ) + 2987.83 * dl + 273.05 * dl2 - 923.48 * dl3
      - 236.76 * dl4 - 33.886 * dl5 - 4 * dl6 - 254.63 * omy * dlm - 0.28953 * omy * dlm3;

    // nf^2 (parametrized)
    const double p3nssa2 =
      2.5e+2 * ( omy * ( - 4.7656 + 1.6908 * y + 0.1703 * y2 )
                 - 0.41652 * y *dl + 0.90777 * y * dl2 + 0.12478 * y * dl3
                 + 0.17155 * omy * dlm + 0.17191 * dl * dlm )
      - 6.473971e+2 * dl - 6.641219e+1 * dl2 - 5.353347 * dl3 - 5.925926 * dl4
      - 3.950617e-1 * dl5 + 1.970002e+1 * omy * dlm - 3.435474 * omy * dlm2;

    if (_imod == 1)
      return _nf * p3nsa11 + _nf * _nf * p3nssa2;
    else if (_imod == 2)
      return _nf * p3nsa12 + _nf * _nf * p3nssa2;
    else
      return 0.5 *_nf * ( p3nsa11 + p3nsa12 ) + _nf * _nf * p3nssa2;
  }

  //_________________________________________________________________________________
  P3nsp::P3nsp(int const& nf):
    Expression(),
    _nf(nf)
  {
    const double CF2    = CF * CF;
    const double CF3    = CF * CF2;
    const double CF4    = CF * CF3;
    const double CA2    = CA * CA;
    const double CA3    = CA * CA2;
    const double nf2    = _nf * _nf;
    const double nf3    = _nf * nf2;
    const double d4FF   = 5. / 36.;
    const double d4FA   = 5. / 2.;
    const double zeta32 =  zeta3 * zeta3;

    // Coefficient of the singular part
    _csing = nf3*CF*(-0.3950617283950617 + (64*zeta3)/27.) + nf2*CA*CF*(11.395061728395062 - (608*zeta2)/81. + (2240*zeta3)/27. - (112*zeta4)/3.) + CF2*nf2*(29.530864197530864 - (640*zeta3)/9. + 32*zeta4) + d4FF*nf*(256*zeta2 - (256*zeta3)/3. - (1280*zeta5)/3.) + CF3*nf*(63.55555555555556 + (592*zeta3)/3. - 320*zeta5) + CF2*CA*nf*(-420.5679012345679 + (440*zeta2)/3. + (3712*zeta3)/9. - 128*zeta2*zeta3 - 176*zeta4 + 160*zeta5) + CA2*CF*nf*(-297.98765432098764 + (20320*zeta2)/81. - (23104*zeta3)/27. + (448*zeta2*zeta3)/3. - (176*zeta4)/3. + (2096*zeta5)/9.) + d4FA*(-384*zeta32 - 128*zeta2 + (128*zeta3)/3. + (3520*zeta5)/3. - 992*zeta6) + CA3*CF*(1040.469135802469 - 16*zeta32 - (88400*zeta2)/81. + (20944*zeta3)/27. - (352*zeta2*zeta3)/3. + 1804*zeta4 - (3608*zeta5)/9. - (2504*zeta6)/3.);

    // Coefficient of the local part
    _cloc = nf3*CF*(-1.617283950617284 + (32*zeta2)/81. + (304*zeta3)/81. - (32*zeta4)/27.) + nf2*CA*CF*(-3.574074074074074 + (3170*zeta2)/81. - (320*zeta3)/9. + (80*zeta2*zeta3)/3. - (80*zeta4)/9. - (88*zeta5)/9.) + CF2*nf2*(-6.962962962962963 + (1244*zeta2)/27. + (56*zeta3)/27. - (160*zeta2*zeta3)/9. - (2104*zeta4)/27. + (368*zeta5)/9.) + CF3*nf*(32 + 224*zeta32 + 162*zeta2 - 308*zeta3 - (256*zeta2*zeta3)/3. - 204*zeta4 + 912*zeta5 - (6434*zeta6)/9.) + CA2*CF*nf*(185.4351851851852 + (416*zeta32)/3. - (41092*zeta2)/81. + (9554*zeta3)/27. - (580*zeta2*zeta3)/3. + (1234*zeta4)/9. + (1130*zeta5)/9. - (3913*zeta6)/27.) + d4FF*nf*(-192 + 256*zeta32 + (1888*zeta2)/3. - (992*zeta3)/3. + 64*zeta2*zeta3 - (352*zeta4)/3. - 1120*zeta5 + (1792*zeta6)/9.) + CF2*CA*nf*(-143.53703703703704 - (1232*zeta32)/3. - (3892*zeta2)/27. - (15400*zeta3)/27. + (2672*zeta2*zeta3)/9. + (27854*zeta4)/27. - (7432*zeta5)/9. + 351*zeta6) + CF3*CA*(-521.25 + 3220*zeta32 + 1167*zeta2 - 3260*zeta3 - (1988*zeta2*zeta3)/3. + 2167*zeta4 + 128*zeta3*zeta4 - 976*zeta5 + 2064*zeta2*zeta5 + (79297*zeta6)/18. - 10920*zeta7) + CA3*CF*(-576.841049382716 + (1672*zeta32)/3. + (13864*zeta2)/9. - (152284*zeta3)/81. + (584*zeta2*zeta3)/3. - (11206*zeta4)/27. + (32*zeta3*zeta4)/3. + (11522*zeta5)/9. + (1472*zeta2*zeta5)/3. + (73333*zeta6)/108. - (8960*zeta7)/3.) + d4FA*(96 - 704*zeta32 - (944*zeta2)/3. - (1232*zeta3)/3. - 896*zeta2*zeta3 + (32*zeta4)/3. - 64*zeta3*zeta4 - 400*zeta5 + 320*zeta2*zeta5 - (1562*zeta6)/9. + 2800*zeta7) + CF4*(203.04166666666666 - 1152*zeta32 - 450*zeta2 + 2004*zeta3 - 120*zeta2*zeta3 - 342*zeta4 + 64*zeta3*zeta4 - 2520*zeta5 - 384*zeta2*zeta5 - 2111*zeta6 + 5880*zeta7) + CA2*CF2*(823.3055555555555 - (7102*zeta32)/3. - (46771*zeta2)/27. + (129662*zeta3)/27. + (2096*zeta2*zeta3)/9. - (60850*zeta4)/27. - 32*zeta3*zeta4 + (5354*zeta5)/9. - 2104*zeta2*zeta5 - (5497*zeta6)/2. + 8610*zeta7);
  }
  double P3nsp::Regular(double const& x) const
  {
    const double CF2    = CF * CF;
    const double CF3    = CF * CF2;
    const double CF4    = CF * CF3;
    const double CA2    = CA * CA;
    const double CA3    = CA * CA2;
    const double nf2    = _nf * _nf;
    const double nf3    = _nf * nf2;
    const double d4FF   = 5. / 36.;
    const double d4FA   = 5. / 2.;
    const double x2     = x * x;
    const double x3     = x * x2;
    const double x4     = x * x3;
    const double x5     = x * x4;
    const double x6     = x * x5;
    const double x7     = x * x6;
    const double x8     = x * x7;
    const double omx    = 1 - x;
    const double omx2   = omx * omx;
    const double omx3   = omx * omx2;
    const double dl     = log(x);
    const double dl2    = dl * dl;
    const double dl3    = dl * dl2;
    const double dl4    = dl * dl3;
    const double dl5    = dl * dl4;
    const double dl6    = dl * dl5;
    const double dlm    = log(omx);
    const double dlm2   = dlm * dlm;
    const double dlm3   = dlm * dlm2;
    const double zeta32 = zeta3 * zeta3;
    return CF4*(121.73518255221838 - 137761.66937038003*x4 + 888660.0564771394*x5 - 255257.20831827258*x6 + 56504.70015666814*x7 - 7278.481839298749*x8 + x3*(-196836.46298324046 + 1.0996580796252204e7*dl2 - 6.798217475425384e6*dl3 + 1.340842882472595e6*dl4 - 229248.56457283554*dl5 + 12605.764064403846*dl6 - 2.0837808397693438e6*dl) + x2*(-180757.92110024643 - 1.1427983746250909e7*dl2 - 5.0079164792098645e6*dl3 - 1.058688186339151e6*dl4 - 99625.29984005733*dl5 - 6009.869754559037*dl6 + 1.5050014971501704e6*dl) + omx2*(16586.159495222895*dlm2 + 1038.401448631465*dlm3 + 110402.60213600783*dlm) + omx3*(-13972.072122209684*dlm2 + 14939.171721197328*dlm3 + 273767.4277486546*dlm) + (-397.1540209993292*dlm2 + 0.24353717515070297*dlm3 + 547.3217280230208*dlm)*omx + (-187793.43566668688 - 272975.4083456475*dl2 - 32222.89268614284*dl3 - 1899.367309507996*dl4 - 65.60390271679701*dl5 - 1.4220980561652938*dl6 - 992616.5325918229*dl)*x) + CA2*CF2*(-728.668509396418 - 167997.72967007212*x4 + 986146.2332668182*x5 - 268462.9724140581*x6 + 57771.64073654107*x7 - 7240.601318488816*x8 + x3*(-220193.98305849134 + 8.824375823232185e6*dl2 - 5.7398593715630155e6*dl3 + 1.0189101632009936e6*dl4 - 194250.00358779266*dl5 + 7112.390846749811*dl6 - 2.0242373129066303e6*dl) + x2*(-202657.24740802383 - 9.58711278625441e6*dl2 - 4.210101667003363e6*dl3 - 907810.8681686072*dl4 - 86078.89413077169*dl5 - 5323.493376729169*dl6 + 1.1890735285366746e6*dl) + omx2*(12769.367663618052*dlm2 + 768.3119553170851*dlm3 + 88450.7605898829*dlm) + omx3*(-10494.56996911999*dlm2 + 12172.812302881772*dlm3 + 222673.13555037434*dlm) + (-661.8195813012476*dlm2 + 0.18526411962171732*dlm3 - 1828.180282374631*dlm)*omx + (-200222.11550904167 - 250087.51217235738*dl2 - 28924.23478513794*dl3 - 1662.5749133856066*dl4 - 59.564825403137895*dl5 - 1.8185973174100227*dl6 - 911280.7829857245*dl)*x) + CF2*CA*_nf*(370.6001594432628 + 799434.5974829213*x4 - 67907.67129934975*x5 + 9880.545611107753*x6 - 1269.9942552438415*x7 + 74.68927728188892*x8 + x2*(-99174.85084372171 - 2.9898023369751773e6*dl2 - 631426.1187814261*dl3 - 58592.83992113247*dl4 - 3625.9742502930985*dl5 - 7.2653375741749e6*dl) + x3*(-141788.3896555702 - 3.808543091966822e6*dl2 + 777618.9527348245*dl3 - 126281.62912098368*dl4 + 8558.917188265248*dl5 + 5.634684668728132e6*dl) + omx2*(570.9521875047908*dlm2 + 35.307625663134054*dlm3 + 3095.7651560163004*dlm) + omx3*(-513.3493365021654*dlm2 + 455.29211536712467*dlm3 + 8333.830827089663*dlm) + (56.33453802583154*dlm2 + 0.009608500861648456*dlm3 + 695.0138554664134*dlm)*omx + (-495541.4430229262 - 19889.30196603619*dl2 - 1278.464112494632*dl3 - 50.8156065570392*dl4 - 2.7841754100636877*dl5 - 155251.58696595568*dl)*x) + d4FA*(-506.66340818310766 - 4.329556468716501e6*x4 + 508981.3459170827*x5 - 117868.25604538301*x6 + 24606.770421637448*x7 - 3074.2575871542062*x8 + x2*(1.9398652900259148e6 + 636585.9649376993*dl2 + 78148.53843811863*dl3 + 5009.325260994501*dl4 + 2.1318103492321437e6*dl) + x3*(1.8875659942023659e6 + 1.9415560919244129e6*dl2 + 197398.6790655809*dl3 + 78444.8677876684*dl4 + 3.576973766379004e6*dl) + omx2*(5171.07848405067*dlm2 + 331.7446262231697*dlm3 + 35250.80135330049*dlm) + omx3*(-4036.3487792030483*dlm2 + 4677.461593764502*dlm3 + 87539.14104842396*dlm) + (75.10476849634433*dlm2 + 0.13044891131346173*dlm3 + 607.1944877801232*dlm)*omx + (84132.64443824427 - 1877.13988474203*dl2 - 38.17797656984607*dl3 + 14.510990721390725*dl4 - 3351.563779565061*dl)*x) + nf2*CA*CF*(107.92551889087873 - 297.70764883478756*x4 + 42.01399152473712*x5 - 11.596855466174036*x6 + 2.7534590854193453*x7 - 0.4025822296503464*x8 + x2*(72.83488400209473 + 21.530781944043902*dl2 + 1.1809166879530217*dl3 + 0.08973776498862204*dl4 + 129.28699197826893*dl) + x3*(67.78094670252176 + 69.38350967404082*dl2 + 22.694030912388943*dl3 + 3.163423879086563*dl4 + 357.24999308537286*dl) + omx2*(1.8217092380978652*dlm2 + 0.11272803608622221*dlm3 + 14.233747014427246*dlm) + omx3*(-1.4171756023213926*dlm2 + 1.6241938240599578*dlm3 + 28.236966075945485*dlm) + (0.0009608074399317006*dlm2 + 0.000027234310987381596*dlm3 - 9.469801733439*dlm)*omx + (-8.089603268815807 - 1.6733275892250057*dl2 + 3.8034174084181855*dl3 + 0.44446537065492814*dl4 - 41.04322718063796*dl)*x) + nf3*CF*(2.849320066876777 + 1.5778955408839035*x4 - 0.2428128949159311*x5 + 0.07946833215589176*x6 - 0.021458020712737814*x7 + 0.003981190661424573*x8 + x2*(7.240534816215909 - 0.716558816419646*dl2 - 0.1811756547208233*dl3 + 2.275202396134914*dl) + x3*(-7.954453420016102 - 1.5838160725737989*dl2 + 0.03281266693551782*dl3 + 3.124356372847891*dl) + omx3*(0.057419921457276014*dlm2 - 0.04004790832050069*dlm3 - 0.7450079808395396*dlm) + omx2*(-0.05022057865224671*dlm2 - 0.0031700366899497004*dlm3 - 0.3392957609314987*dlm) + (-0.00002953650315556271*dlm2 - 8.434884097324452e-7*dlm3 - 0.00035650148080391205*dlm)*omx + (-1.7127538494132848 + 0.09888998684399462*dl2 - 0.0987619258909032*dl3 + 2.766957117784918*dl)*x) + CF2*nf2*(-31.327270381911053 + 557.0249813832176*x4 - 79.30115418703222*x5 + 22.01533518002141*x6 - 5.23966601700404*x7 + 0.7625913053893202*x8 + x3*(-174.99499169459878 - 148.50059831055054*dl2 - 34.93164233841145*dl3 - 7.285176288384152*dl4 - 648.1631918432682*dl) + x2*(-184.34582034713034 - 20.308939110350888*dl2 + 9.894262353740865*dl3 + 1.418247640083144*dl4 - 227.2960956698377*dl) + omx3*(3.6325667862153983*dlm2 - 2.9718169465160837*dlm3 - 52.105746356010826*dlm) + omx2*(-3.4575561146559917*dlm2 - 0.21419487155635558*dlm3 + 12.207229364996438*dlm) + (-0.0018263228124021519*dlm2 - 0.0000517557761867042*dlm3 - 27.676526507241057*dlm)*omx + (-259.95126953131216 - 5.201696577727609*dl2 - 5.8266275240497345*dl3 - 0.4444391803746076*dl4 + 13.872433818871743*dl)*x) + d4FF*_nf*(-123.8949105144963 + 7756.561787567016*x4 - 1465.8144670310546*x5 + 397.4749710700201*x6 - 89.6714067694069*x7 + 10.829318643634043*x8 + x3*(15768.109243027382 + 1359.6345015828995*dl2 - 897.6356307396716*dl3 - 19453.035062524057*dl) + x2*(-22730.285780160026 - 776.1597099178529*dl2 - 57.75829747940975*dl3 - 9132.81086646499*dl) + omx3*(49.30497145936295*dlm2 + 15.061672795339389*dlm3 + 98.97222878925778*dlm) + omx2*(2.4434834042739535*dlm2 - 0.5242569579866798*dlm3 + 143.53928915894295*dlm) + (103.38634822188118*dlm2 - 0.0021996168803625166*dlm3 - 550.5998005914264*dlm)*omx + (86.21392136313702 - 0.38558578640141494*dl2 - 0.010760648217204617*dl3 + 1586.1598305321193*dl)*x) + CA2*CF*_nf*(-887.3724270672252 - 204987.45583928737*x4 + 16901.44195032383*x5 - 2378.6683590547*x6 + 289.6530398882654*x7 - 14.28663874844101*x8 + x3*(36442.01740471579 + 974023.537118974*dl2 - 198046.03785629736*dl3 + 32265.218772401502*dl4 - 2154.146609880292*dl5 - 1.439892304434672e6*dl) + x2*(25516.511338875236 + 765273.7259452463*dl2 + 161941.7424526509*dl3 + 15035.704235225456*dl4 + 933.1658219000408*dl5 + 1.859548642988758e6*dl) + omx3*(137.4696382374695*dlm2 - 126.46582822197561*dlm3 - 2322.638153793919*dlm) + omx2*(-152.30666318928016*dlm2 - 9.53264165810479*dlm3 - 1024.5106646046727*dlm) + (-6.442431739430879*dlm2 - 0.0024636803429999394*dlm3 - 134.05338833196546*dlm)*omx + (128897.32027199857 + 5155.70717501893*dl2 + 328.46130521796755*dl3 + 11.240309110575737*dl4 + 0.7021449010525752*dl5 + 40048.15200000848*dl)*x) + CF3*_nf*(113.41221457835701 - 767091.3027906149*x4 + 67353.01196871749*x5 - 10058.271981251883*x6 + 1339.072385984154*x7 - 84.76953943607374*x8 + x3*(138577.39123400202 + 3.6823290441043833e6*dl2 - 756023.1375171966*dl3 + 122202.07382561707*dl4 - 8439.911701988003*dl5 - 5.459801343849226e6*dl) + x2*(97446.95746981385 + 2.8862623960465887e6*dl2 + 607955.7080382529*dl3 + 56341.6979506201*dl4 + 3472.729891374825*dl5 + 7.011348675681651e6*dl) + omx3*(717.606547128552*dlm2 - 518.7784148927017*dlm3 - 9800.22111124406*dlm) + omx2*(-677.025573480704*dlm2 - 45.20002399972181*dlm3 - 4645.676081926284*dlm) + (-155.16913512094587*dlm2 - 0.01472552973385878*dlm3 - 306.6155867170534*dlm)*omx + (468632.1777954987 + 19090.085881841096*dl2 + 1242.2641338231685*dl3 + 49.341578928705054*dl4 + 2.305824070339687*dl5 + 148619.10906279602*dl)*x) + CA3*CF*(1369.216887096375 + 34118.92218901031*x4 - 211373.19275504685*x5 + 57734.501139348504*x6 - 12398.489671128014*x7 + 1540.3997104452503*x8 + x2*(42567.74198550853 + 2.3095183359807394e6*dl2 + 1.0105275555364704e6*dl3 + 217078.7587967714*dl4 + 20521.31958156479*dl5 + 1263.7164471829185*dl6 - 291911.46194368193*dl) + x3*(46351.00517614079 - 2.159531725563034e6*dl2 + 1.3712314052620581e6*dl3 - 253429.3997975875*dl4 + 46221.71835164751*dl5 - 1971.7482860179384*dl6 + 465496.8109809639*dl) + omx3*(1724.5119193371845*dlm2 - 2210.3009088962867*dlm3 - 40390.87947077632*dlm) + omx2*(-2205.9873120443294*dlm2 - 134.09881258930523*dlm3 - 15304.527003547117*dlm) + (161.1867148029785*dlm2 - 0.03461957826159862*dlm3 + 424.1546800696331*dlm)*omx + (43012.48613470983 + 57719.618832880726*dl2 + 6704.8563777494655*dl3 + 386.80597907635683*dl4 + 14.982073423927492*dl5 + 0.48375285002626467*dl6 + 207289.66976113827*dl)*x) + CF3*CA*(-692.1934770585552 + 265696.88491901703*x4 - 1.5968128439986897e6*x5 + 442983.58123761095*x6 - 96367.17450121965*x7 + 12220.624733525234*x8 + x2*(327962.37316182157 + 1.6962648731186297e7*dl2 + 7.445803409061612e6*dl3 + 1.5931792133384976e6*dl4 + 150680.08194620957*dl5 + 9228.434334895213*dl6 - 2.152293192045573e6*dl) + x3*(356494.3161569876 - 1.5871225912189448e7*dl2 + 1.0142445565402087e7*dl3 - 1.8727925363546691e6*dl4 + 343015.05029526824*dl5 - 14889.673374939224*dl6 + 3.401481149806218e6*dl) + omx3*(20629.888349439283*dlm2 - 22758.686382907068*dlm3 - 416181.2637399787*dlm) + omx2*(-24521.261272747648*dlm2 - 1469.8523879596457*dlm3 - 165095.6880263144*dlm) + (1338.0618050064645*dlm2 - 0.34857985087752774*dlm3 + 868.3501374635733*dlm)*omx + (328675.4849485309 + 429472.2963143897*dl2 + 50033.50514405304*dl3 + 2919.268383126514*dl4 + 100.44156542235578*dl5 + 2.5619362962574574*dl6 + 1.566757506902313e6*dl)*x) + nf3*CF*(-0.3950617283950617 - (88*dl2)/81. - (8*dl3)/81. - (64*dl)/27. - (32*zeta3)/9.) + CF2*nf2*(16.691358024691358 + (152*dl3)/27. + (4*dl4)/9. + (1216*dlm)/81. + (3040*zeta2)/81. + dl2*(26.469135802469136 + (16*zeta2)/9.) + dl*(95.50617283950618 + (64*zeta2)/9.) + (3296*zeta3)/27. - (320*zeta4)/9.) + nf2*CA*CF*(31.69753086419753 + (44*dl3)/27. + dl2*(23.85185185185185 - (16*zeta2)/3.) - (632*zeta2)/81. - (3616*zeta3)/27. + dl*(93.34567901234568 - (304*zeta2)/9. + (32*zeta3)/3.) + (488*zeta4)/9.) + CF2*CA*_nf*(-451.41975308641975 - (44*dl4)/9. + dl3*(-77.48148148148148 - 48*zeta2) - (117152*zeta2)/81. + dlm*(-512.395061728395 + (640*zeta2)/3. - (896*zeta3)/3.) + dl2*(-407.01234567901236 - (4928*zeta2)/9. - 64*zeta3) - (45712*zeta3)/27. + (128*zeta2*zeta3)/3. + dl*(-1117.7530864197531 - (9584*zeta2)/9. - (1328*zeta3)/3. - (1448*zeta4)/3.) + (5272*zeta4)/9. - (872*zeta5)/3.) + CF3*_nf*(-72 - (20*dl4)/9. - (4*dl5)/9. + (5272*zeta2)/3. + dl3*(-5.333333333333333 + 64*zeta2) + (1600*zeta3)/3. + (256*zeta2*zeta3)/3. + dl2*(-56.666666666666664 + (1840*zeta2)/3. + (256*zeta3)/3.) + dlm*(-293.3333333333333 + 256*zeta3) - 488*zeta4 + dl*(166.66666666666666 + (3592*zeta2)/3. + (2080*zeta3)/3. + 304*zeta4) + (1616*zeta5)/3.) + CF3*CA*(-1119.6666666666667 + (22*dl5)/9. - 1928*zeta32 + (129704*zeta2)/3. + dl4*(18.88888888888889 + 168*zeta2) - 4828*zeta3 - (53200*zeta2*zeta3)/3. + dl3*(3.3333333333333335 + 240*zeta2 + 48*zeta3) + dl2*(98 + (3032*zeta2)/3. + (416*zeta3)/3. - 7972*zeta4) - 20594*zeta4 + dl*(-920.3333333333334 + (47312*zeta2)/3. - (12448*zeta3)/3. - 13248*zeta2*zeta3 - 16976*zeta4 - 960*zeta5) - 3556*zeta5 - 39158*zeta6) + CA3*CF*(266.7037037037037 + (128*zeta32)/3. + (1363420*zeta2)/81. + 38*dl4*zeta2 + dl3*(16.432098765432098 + (320*zeta2)/3.) - (90592*zeta3)/27. - 4792*zeta2*zeta3 + dl*(1808.4197530864199 + (37580*zeta2)/9. - 264*zeta3 - 3280*zeta2*zeta3 - 3368*zeta4) + dl2*(308.679012345679 + (866*zeta2)/3. - 1040*zeta4) - (89947*zeta4)/9. - (2090*zeta5)/9. - (45661*zeta6)/6.) + d4FF*_nf*(128 - 512*zeta32 + (3904*zeta2)/3. + (4480*zeta3)/3. - 256*zeta2*zeta3 - 672*zeta4 + (1280*zeta5)/3. - 1984*zeta6) + CA2*CF*_nf*(-177.56172839506172 - (64*zeta32)/3. - (116*zeta2)/81. + dl3*(-8.962962962962964 + 16*zeta2) + dl2*(-154.44444444444446 + (620*zeta2)/3.) + (43520*zeta3)/27. - (544*zeta2*zeta3)/3. + (1028*zeta4)/9. + dl*(-796.0617283950618 + (6104*zeta2)/9. - (32*zeta3)/3. + 56*zeta4) - (2600*zeta5)/9. - (248*zeta6)/3.) + CF4*(10.666666666666666 - (4*dl5)/3. + dl6/9. + 1984*zeta32 + dl4*(5.333333333333333 - (248*zeta2)/3.) - (37172*zeta2)/3. + dl3*(-35.333333333333336 - 64*zeta2 - (320*zeta3)/3.) - (2240*zeta3)/3. + 5792*zeta2*zeta3 + 10588*zeta4 + dl2*(-112 - 1528*zeta2 - 256*zeta3 + 5320*zeta4) + (4040*zeta5)/3. + dl*(-130 - 6200*zeta2 - 944*zeta3 + 6144*zeta2*zeta3 + 8624*zeta4 + 1920*zeta5) + (42376*zeta6)/3.) + d4FA*(-64 + 1568*zeta32 - (70720*zeta2)/3. - 256*dl3*zeta2 - 48*dl4*zeta2 - (9376*zeta3)/3. + 9664*zeta2*zeta3 + 11200*zeta4 + dl2*(-2112*zeta2 + 1920*zeta4) + dl*(-9984*zeta2 + 6144*zeta2*zeta3 + 5760*zeta4) - (560*zeta5)/3. + 15388*zeta6) + CA2*CF2*(3298.283950617284 + 540*zeta32 + dl3*(241.85185185185185 - 360*zeta2) + dl4*(13.444444444444445 - 140*zeta2) - (4007276*zeta2)/81. + (184004*zeta3)/27. + (49984*zeta2*zeta3)/3. + (192076*zeta4)/9. + dlm*(2193.382716049383 - (4288*zeta2)/3. + (704*zeta3)/3. + 864*zeta4) + dl2*(1416.5432098765432 - (12404*zeta2)/9. + 32*zeta3 + 4812*zeta4) + dl*(3138.58024691358 - (149132*zeta2)/9. + (8984*zeta3)/3. + 11232*zeta2*zeta3 + (40388*zeta4)/3. - 240*zeta5) + (8396*zeta5)/3. + (101669*zeta6)/3.);
  }
  double P3nsp::Singular(double const& x) const
  {
    return _csing / ( 1 - x );
  }
  double P3nsp::Local(double const& x) const
  {
    return _cloc + _csing * log(1 - x);
  }

  //_________________________________________________________________________________
  P3nsm::P3nsm(int const& nf):
    Expression(),
    _nf(nf)
  {
    const double CF2    = CF * CF;
    const double CF3    = CF * CF2;
    const double CF4    = CF * CF3;
    const double CA2    = CA * CA;
    const double CA3    = CA * CA2;
    const double nf2    = _nf * _nf;
    const double nf3    = _nf * nf2;
    const double d4FF   = 5. / 36.;
    const double d4FA   = 5. / 2.;
    const double zeta32 = zeta3 * zeta3;

    // Coefficient of the singular part
    _csing = nf3*CF*(-0.3950617283950617 + (64*zeta3)/27.) + nf2*CA*CF*(11.395061728395062 - (608*zeta2)/81. + (2240*zeta3)/27. - (112*zeta4)/3.) + CF2*nf2*(29.530864197530864 - (640*zeta3)/9. + 32*zeta4) + d4FF*nf*(256*zeta2 - (256*zeta3)/3. - (1280*zeta5)/3.) + CF3*nf*(63.55555555555556 + (592*zeta3)/3. - 320*zeta5) + CF2*CA*nf*(-420.5679012345679 + (440*zeta2)/3. + (3712*zeta3)/9. - 128*zeta2*zeta3 - 176*zeta4 + 160*zeta5) + CA2*CF*nf*(-297.98765432098764 + (20320*zeta2)/81. - (23104*zeta3)/27. + (448*zeta2*zeta3)/3. - (176*zeta4)/3. + (2096*zeta5)/9.) + d4FA*(-384*zeta32 - 128*zeta2 + (128*zeta3)/3. + (3520*zeta5)/3. - 992*zeta6) + CA3*CF*(1040.469135802469 - 16*zeta32 - (88400*zeta2)/81. + (20944*zeta3)/27. - (352*zeta2*zeta3)/3. + 1804*zeta4 - (3608*zeta5)/9. - (2504*zeta6)/3.);

    // Coefficient of the local part
    _cloc = nf3*CF*(-1.617283950617284 + (32*zeta2)/81. + (304*zeta3)/81. - (32*zeta4)/27.) + nf2*CA*CF*(-3.574074074074074 + (3170*zeta2)/81. - (320*zeta3)/9. + (80*zeta2*zeta3)/3. - (80*zeta4)/9. - (88*zeta5)/9.) + CF2*nf2*(-6.962962962962963 + (1244*zeta2)/27. + (56*zeta3)/27. - (160*zeta2*zeta3)/9. - (2104*zeta4)/27. + (368*zeta5)/9.) + CF3*nf*(32 + 224*zeta32 + 162*zeta2 - 308*zeta3 - (256*zeta2*zeta3)/3. - 204*zeta4 + 912*zeta5 - (6434*zeta6)/9.) + CA2*CF*nf*(185.4351851851852 + (416*zeta32)/3. - (41092*zeta2)/81. + (9554*zeta3)/27. - (580*zeta2*zeta3)/3. + (1234*zeta4)/9. + (1130*zeta5)/9. - (3913*zeta6)/27.) + d4FF*nf*(-192 + 256*zeta32 + (1888*zeta2)/3. - (992*zeta3)/3. + 64*zeta2*zeta3 - (352*zeta4)/3. - 1120*zeta5 + (1792*zeta6)/9.) + CF2*CA*nf*(-143.53703703703704 - (1232*zeta32)/3. - (3892*zeta2)/27. - (15400*zeta3)/27. + (2672*zeta2*zeta3)/9. + (27854*zeta4)/27. - (7432*zeta5)/9. + 351*zeta6) + CF3*CA*(-521.25 + 3220*zeta32 + 1167*zeta2 - 3260*zeta3 - (1988*zeta2*zeta3)/3. + 2167*zeta4 + 128*zeta3*zeta4 - 976*zeta5 + 2064*zeta2*zeta5 + (79297*zeta6)/18. - 10920*zeta7) + CA3*CF*(-576.841049382716 + (1672*zeta32)/3. + (13864*zeta2)/9. - (152284*zeta3)/81. + (584*zeta2*zeta3)/3. - (11206*zeta4)/27. + (32*zeta3*zeta4)/3. + (11522*zeta5)/9. + (1472*zeta2*zeta5)/3. + (73333*zeta6)/108. - (8960*zeta7)/3.) + d4FA*(96 - 704*zeta32 - (944*zeta2)/3. - (1232*zeta3)/3. - 896*zeta2*zeta3 + (32*zeta4)/3. - 64*zeta3*zeta4 - 400*zeta5 + 320*zeta2*zeta5 - (1562*zeta6)/9. + 2800*zeta7) + CF4*(203.04166666666666 - 1152*zeta32 - 450*zeta2 + 2004*zeta3 - 120*zeta2*zeta3 - 342*zeta4 + 64*zeta3*zeta4 - 2520*zeta5 - 384*zeta2*zeta5 - 2111*zeta6 + 5880*zeta7) + CA2*CF2*(823.3055555555555 - (7102*zeta32)/3. - (46771*zeta2)/27. + (129662*zeta3)/27. + (2096*zeta2*zeta3)/9. - (60850*zeta4)/27. - 32*zeta3*zeta4 + (5354*zeta5)/9. - 2104*zeta2*zeta5 - (5497*zeta6)/2. + 8610*zeta7);
  }
  double P3nsm::Regular(double const& x) const
  {
    const double CF2    = CF * CF;
    const double CF3    = CF * CF2;
    const double CF4    = CF * CF3;
    const double CA2    = CA * CA;
    const double CA3    = CA * CA2;
    const double nf2    = _nf * _nf;
    const double nf3    = _nf * nf2;
    const double d4FF   = 5. / 36.;
    const double d4FA   = 5. / 2.;
    const double x2     = x * x;
    const double x3     = x * x2;
    const double x4     = x * x3;
    const double x5     = x * x4;
    const double x6     = x * x5;
    const double x7     = x * x6;
    const double x8     = x * x7;
    const double omx    = 1 - x;
    const double omx2   = omx * omx;
    const double omx3   = omx * omx2;
    const double dl     = log(x);
    const double dl2    = dl * dl;
    const double dl3    = dl * dl2;
    const double dl4    = dl * dl3;
    const double dl5    = dl * dl4;
    const double dl6    = dl * dl5;
    const double dlm    = log(omx);
    const double dlm2   = dlm * dlm;
    const double dlm3   = dlm * dlm2;
    const double zeta32 = zeta3 * zeta3;
    return CF3*_nf*(113.4120011174599 + 787667.5006855791*x4 - 68944.41842103818*x5 + 10444.757676331326*x6 - 1429.3517136370274*x7 + 100.90309206931782*x8 + x2*(-96519.37592063358 - 2.9340805919559924e6*dl2 - 618512.3410903295*dl3 - 57330.94696879176*dl4 - 3538.5528631916163*dl5 - 7.135628003351676e6*dl) + x3*(-138350.49163423278 - 3.740043929391008e6*dl2 + 766122.8569936334*dl3 - 124147.99008644585*dl4 + 8520.171490437902*dl5 + 5.529008686694059e6*dl) + omx2*(266.5359487842269*dlm2 + 13.867860498918636*dlm3 + 1776.9187575857466*dlm) + omx3*(-190.03579309525333*dlm2 + 252.05562965820678*dlm3 + 4475.263419548655*dlm) + (-154.64370308875067*dlm2 + 0.0002093661917441519*dlm3 - 354.97007323696033*dlm)*omx + (-492194.9725145989 - 19141.699732073655*dl2 - 1230.4312227300568*dl3 - 41.506554179371335*dl4 - 1.0765269645845665*dl5 - 152426.3024361366*dl)*x) + CA3*CF*(1369.217519745186 - 3.167881711882702e6*x4 + 348119.3683051468*x5 - 77368.55928350042*x6 + 15688.824444186066*x7 - 1929.8497157624467*x8 + x2*(1.439824098101666e6 + 526299.661927352*dl2 + 68481.40052896808*dl3 + 4371.5079671261465*dl4 + 1.6836547425229268e6*dl) + x3*(1.4027632858755412e6 + 1.5195805473395456e6*dl2 + 135221.43730526615*dl3 + 63070.51393958626*dl4 + 2.512513110795898e6*dl) + omx2*(4177.310114904137*dlm2 + 252.80594247052406*dlm3 + 28856.27811679158*dlm) + omx3*(-3887.409565287275*dlm2 + 3888.607346724233*dlm3 + 70972.98833072656*dlm) + (164.1565305097854*dlm2 + 0.048774245433928595*dlm3 + 609.795490950153*dlm)*omx + (36225.29391643096 - 3169.0079796313844*dl2 + 137.9995460570473*dl3 + 61.46292492602557*dl4 - 25284.961198493354*dl)*x) + CF2*CA*_nf*(370.6003037488185 - 462508.2416989307*x4 + 24447.28902853565*x5 + 330.9263809726774*x6 - 1048.4823118340987*x7 + 281.1092423149506*x8 + x3*(259838.6172544616 + 365330.62775616406*dl2 + 5483.820939105746*dl3 + 15785.155341676613*dl4 + 174513.055220927*dl) + x2*(263279.26213149785 + 133657.25041702559*dl2 + 18962.27321648177*dl3 + 1360.0550938462907*dl4 + 342100.3265687574*dl) + omx3*(3184.3110552344992*dlm2 - 2570.082689755375*dlm3 - 47518.097787198836*dlm) + omx2*(-3066.5582174804717*dlm2 - 192.0036436947431*dlm3 - 21629.536475379886*dlm) + (54.31702504129046*dlm2 - 0.04775744473275153*dlm3 + 791.2961359608357*dlm)*omx + (-87758.01293199288 - 988.0495485093652*dl2 - 82.06315662638144*dl3 - 5.278253811335637*dl4 - 6107.9967223525755*dl)*x) + d4FF*_nf*(-123.89491025696954 - 11531.986154326696*x4 + 1994.4421549201586*x5 - 600.9716183870293*x6 + 148.25775779875013*x7 - 23.207216688958674*x8 + x2*(29136.96598793167 + 3213.0393361286797*dl2 + 337.8877003544379*dl3 + 14382.228098150168*dl) + x3*(-20350.66858316156 - 1213.7485250357531*dl2 + 1178.8950976332733*dl3 + 26474.205228356233*dl) + omx2*(125.75298965964336*dlm2 + 7.049420659444683*dlm3 + 989.8725879460665*dlm) + omx3*(-59.821788972978645*dlm2 + 126.03013723657844*dlm3 + 2124.460713664157*dlm) + (103.44825997834246*dlm2 - 0.00045180719369195953*dlm3 - 549.8443183952782*dlm)*omx + (1552.8175713892379 - 0.26010203052752384*dl2 - 0.0066212493037045754*dl3 - 112.97222573861521*dl)*x) + nf2*CA*CF*(107.92551891691646 + 345.32988032993137*x4 - 52.28200320120174*x5 + 15.686683844082285*x6 - 3.95008763455563*x7 + 0.64263966466164*x8 + x3*(1594.2194527773343 + 170.57224874226287*dl2 - 57.323720836592976*dl3 - 1381.5099070572926*dl) + x2*(-1788.292719111005 - 164.6052941973352*dl2 - 10.537025904433872*dl3 - 932.9200650027723*dl) + omx3*(6.25729838749635*dlm2 - 4.396691644027627*dlm3 - 82.76591642264498*dlm) + omx2*(-5.445464178167316*dlm2 - 0.3424019447490028*dlm3 - 35.09204367873701*dlm) + (-0.003132685552463405*dlm2 - 0.00008932225315034865*dlm3 - 5.9637934245955035*dlm)*omx + (-367.442354199891 - 4.440986860249375*dl2 + 1.6305741303485624*dl3 - 68.50311472577103*dl)*x) + nf3*CF*(2.849320066876777 + 1.5778955408839035*x4 - 0.2428128949159311*x5 + 0.07946833215589176*x6 - 0.021458020712737814*x7 + 0.003981190661424573*x8 + x2*(7.240534816215909 - 0.716558816419646*dl2 - 0.1811756547208233*dl3 + 2.275202396134914*dl) + x3*(-7.954453420016102 - 1.5838160725737989*dl2 + 0.03281266693551782*dl3 + 3.124356372847891*dl) + omx3*(0.057419921457276014*dlm2 - 0.04004790832050069*dlm3 - 0.7450079808395396*dlm) + omx2*(-0.05022057865224671*dlm2 - 0.0031700366899497004*dlm3 - 0.3392957609314987*dlm) + (-0.00002953650315556271*dlm2 - 8.434884097324452e-7*dlm3 - 0.00035650148080391205*dlm)*omx + (-1.7127538494132848 + 0.09888998684399462*dl2 - 0.0987619258909032*dl3 + 2.766957117784918*dl)*x) + CF2*nf2*(-31.327270397119623 - 481.08894631542955*x4 + 79.52756210961634*x5 - 22.85735731471352*x6 + 5.5065485801989995*x7 - 0.8136351975238172*x8 + x2*(122.93305400257658 + 2.1883445849374894*dl2 - 1.4926248019419401*dl3 - 0.11039609496027437*dl4 + 139.68588899894712*dl) + x3*(113.42212556293273 + 36.403606452595085*dl2 + 49.55995032597273*dl3 - 0.05660354544904601*dl4 + 657.038315653278*dl) + omx2*(3.723226793364631*dlm2 + 0.23088701511423912*dlm3 + 61.23937734284941*dlm) + omx3*(-3.1721502487369735*dlm2 + 3.2631949654841494*dlm3 + 61.68644504185927*dlm) + (0.001983598289117164*dlm2 + 0.00005625570897168679*dlm3 - 34.741331774717764*dlm)*omx + (306.6908527139879 + 0.46258752550226667*dl2 - 1.4759460881820659*dl3 + 0.44455634898561014*dl4 + 70.21398376725462*dl)*x) + CA2*CF*_nf*(-887.3724602781684 - 27169.426501192134*x4 + 7991.108241202866*x5 - 4062.7896168319885*x6 + 1286.492888078763*x7 - 254.2687314315045*x8 + x2*(-178712.12913621156 - 2733.1887734703046*dl2 - 234.56547158478818*dl3 - 16081.744208728664*dl) + x3*(135543.99809670684 + 6455.691916855717*dl2 - 1297.2910736715903*dl3 - 12991.615329976765*dl) + omx2*(2977.9306742459303*dlm2 + 187.37815357365395*dlm3 + 20164.8076716133*dlm) + omx3*(-3304.801645755466*dlm2 + 2406.766935131687*dlm3 + 44670.275995742675*dlm) + (-4.637323182222187*dlm2 + 0.04901212005553582*dlm3 - 158.92219830571142*dlm)*omx + (68288.64669366983 + 204.94184313672926*dl2 + 17.240188957721895*dl3 + 890.2537335813006*dl)*x) + d4FA*(-506.6635780077066 + 4.622114690252967e6*x4 - 538439.8919028032*x5 + 126716.46836564715*x6 - 26923.278918400705*x7 + 3528.0126001461804*x8 + x3*(-1.969515379221794e6 - 2.0164382703023518e6*dl2 - 220693.35578531132*dl3 - 82944.98012873487*dl4 - 3.9475154768777634e6*dl) + x2*(-2.0262887772176547e6 - 691887.5489957804*dl2 - 89272.25992109484*dl3 - 5824.5249867833345*dl4 - 2.3330426765472745e6*dl) + omx3*(11023.015966757292*dlm2 - 10567.28110793159*dlm3 - 192045.35092650057*dlm) + omx2*(-11483.66526330298*dlm2 - 687.6110596362346*dlm3 - 79312.6513020516*dlm) + (66.89212025151248*dlm2 - 0.1011662205949918*dlm3 + 506.8795273387555*dlm)*omx + (-197133.66207966537 + 956.9933151215305*dl2 - 351.3282831987833*dl3 - 77.61354982878737*dl4 + 45754.07924075656*dl)*x) + CA2*CF2*(-728.6712270831409 + 1.4241417283367464e7*x4 - 1.5685079256841217e6*x5 + 348765.8835480323*x6 - 70736.07381296491*x7 + 8686.83251256517*x8 + x3*(-6.306106568756023e6 - 6.830482178074538e6*dl2 - 607233.0686799908*dl3 - 282905.1456679518*dl4 - 1.1283478629923292e7*dl) + x2*(-6.472861368971234e6 - 2.3605279385382356e6*dl2 - 305759.81975707575*dl3 - 19510.803193158154*dl4 - 7.5593930570589565e6*dl) + omx3*(15895.27169451532*dlm2 - 16597.769752564756*dlm3 - 302593.4066956257*dlm) + omx2*(-17513.37831457797*dlm2 - 1069.8147361125834*dlm3 - 120818.27283989845*dlm) + (-676.0326162292066*dlm2 - 0.2141140159883218*dlm3 - 2451.314411759972*dlm)*omx + (-174191.0723327886 + 13399.355607032627*dl2 - 446.0023807975091*dl3 - 212.20681109865998*dl4 + 93251.76729806514*dl)*x) + CF3*CA*(-692.1893416387634 - 9.962241394257875e6*x4 + 2.2920324243658893e6*x5 - 566465.1556926225*x6 + 120267.634449529*x7 - 15450.955922185132*x8 + x3*(2.360959760440094e6 + 5.53076064866208e7*dl2 - 1.364408905960994e7*dl3 + 1.9056761631784623e6*dl4 - 222961.44237587837*dl5 - 8.566014616781591e7*dl) + x2*(1.7739047933254014e6 + 4.160260431364982e7*dl2 + 7.8969469695762e6*dl3 + 707550.1555457156*dl4 + 36443.42183609345*dl5 + 1.0125747827535492e8*dl) + omx2*(43062.903355551585*dlm2 + 2668.8590936989794*dlm3 + 299580.1569490727*dlm) + omx3*(-41208.04899037176*dlm2 + 39108.61570781123*dlm3 + 716874.1094195545*dlm) + (1371.5386664651849*dlm2 + 0.5959962169983869*dlm3 + 1578.063952545771*dlm)*omx + (3.9926481299965256e6 + 98464.40379486867*dl2 + 7691.925041041126*dl3 + 472.7735343480742*dl4 + 5.4002689994334725*dl5 + 852618.969499146*dl)*x) + CF4*(121.73047345037378 + 154747.88277554477*x4 - 956192.7576718889*x5 + 270300.05198926176*x6 - 59756.33041132081*x7 + 7769.780726916616*x8 + x2*(190032.33160055583 + 9.483117480970714e6*dl2 + 4.1926739586004033e6*dl3 + 892937.4646463047*dl4 + 84555.44861057342*dl5 + 5142.049126439339*dl6 - 1.1877773418158703e6*dl) + x3*(206612.29691312896 - 8.860216992281096e6*dl2 + 5.745848068750033e6*dl3 - 1.047518912736338e6*dl4 + 195072.02668046625*dl5 - 8350.779124625957*dl6 + 1.954415823507961e6*dl) + omx3*(18606.037687600412*dlm2 - 18382.58397326322*dlm3 - 336497.6625129542*dlm) + omx2*(-19715.57127121846*dlm2 - 1183.2296251357725*dlm3 - 139343.02810175167*dlm) + (-415.0657521561032*dlm2 - 0.26170700033084665*dlm3 + 328.5699195257726*dlm)*omx + (188166.56945165712 + 252131.1006306902*dl2 + 29405.253696824544*dl3 + 1801.4508313381757*dl4 + 62.68043791283*dl5 + 1.0016401872997682*dl6 + 939491.6489762529*dl)*x) + nf3*CF*(-0.3950617283950617 - (88*dl2)/81. - (8*dl3)/81. - (64*dl)/27. - (32*zeta3)/9.) + CF2*nf2*(-92.74074074074075 - (664*dl3)/81. - (4*dl4)/9. + (1216*dlm)/81. + dl2*(-32.592592592592595 - (16*zeta2)/3.) + (1952*zeta2)/81. + dl*(-23.80246913580247 - (1024*zeta2)/27. - (64*zeta3)/9.) + (608*zeta3)/27. - 32*zeta4) + nf2*CA*CF*(86.41358024691358 + (692*dl3)/81. + (4*dl4)/9. + dl2*(53.382716049382715 - (16*zeta2)/9.) - (88*zeta2)/81. - (2272*zeta3)/27. + dl*(153 - (304*zeta2)/27. + (128*zeta3)/9.) + (472*zeta4)/9.) + CF2*CA*_nf*(-3578.925925925926 - (68*dl4)/3. - (32*dl5)/15. + (51800*zeta2)/81. + dl3*(-52.79012345679013 + (368*zeta2)/9.) + dlm*(-512.395061728395 + (640*zeta2)/3. - (896*zeta3)/3.) + (77888*zeta3)/27. + (1568*zeta2*zeta3)/3. + dl2*(-507.7037037037037 + 592*zeta2 + (704*zeta3)/3.) + (3416*zeta4)/3. + dl*(-3107.8765432098767 + (42416*zeta2)/27. + (18032*zeta3)/9. + 224*zeta4) - (2344*zeta5)/3.) + CF3*_nf*(2904 + (196*dl4)/9. + (76*dl5)/45. + dl3*(119.11111111111111 - (128*zeta2)/3.) - 904*zeta2 + dl2*(895.3333333333334 - (1744*zeta2)/3. - (320*zeta3)/3.) - (5504*zeta3)/3. - (832*zeta2*zeta3)/3. + dlm*(-293.3333333333333 + 256*zeta3) + dl*(2918.6666666666665 - (2936*zeta2)/3. - 1248*zeta3 - 416*zeta4) - 104*zeta4 + 432*zeta5) + CA2*CF2*(3125.8888888888887 + (104*dl5)/15. - (8*dl6)/9. - 4284*zeta32 + (1011020*zeta2)/81. + dl4*(98.11111111111111 + 132*zeta2) + (89012*zeta3)/27. - (38192*zeta2*zeta3)/3. + dl3*(-49.01234567901235 + (2776*zeta2)/9. + (1280*zeta3)/3.) + dl2*(274.962962962963 - (2468*zeta2)/3. + (4960*zeta3)/3. - 2172*zeta4) + (11296*zeta4)/3. + dlm*(2193.382716049383 - (4288*zeta2)/3. + (704*zeta3)/3. + 864*zeta4) + (18172*zeta5)/3. + dl*(6693.3456790123455 + (86372*zeta2)/27. - (9976*zeta3)/9. - 7536*zeta2*zeta3 - 2712*zeta4 + 4096*zeta5) - (34277*zeta6)/3.) + CF4*(-12816 + (92*dl5)/15. - (19*dl6)/45. - 3008*zeta32 + (55652*zeta2)/3. + dl4*(18.666666666666668 + (376*zeta2)/3.) + 12392*zeta3 - 8320*zeta2*zeta3 + dl3*(183.33333333333334 + 256*zeta2 + (1088*zeta3)/3.) + dl2*(1024 + 2040*zeta2 + 768*zeta3 - 3592*zeta4) - 1816*zeta4 - 2616*zeta5 + dl*(552.6666666666666 + (27848*zeta2)/3. + 5152*zeta3 - 7168*zeta2*zeta3 - (21688*zeta4)/3. + 1760*zeta5) - 8888*zeta6) + d4FF*_nf*(-3776 - 512*zeta32 + (3584*zeta2)/3. + 2112*zeta3 - 256*zeta2*zeta3 + (3136*zeta4)/3. + dl*(-1322.6666666666667 + (640*zeta2)/3. + 384*zeta3 + (1024*zeta4)/3.) + 1280*zeta5 - 1984*zeta6) + d4FA*(949.3333333333334 + 928*zeta32 - (6752*zeta2)/3. + 16*dl4*zeta2 + 4480*zeta3 - 2688*zeta2*zeta3 + dl2*(-64*zeta2 - 640*zeta4) + (38608*zeta4)/3. + dl*(192 - 640*zeta2 + 2112*zeta3 - 384*zeta2*zeta3 + 1360*zeta4 - 4000*zeta5) - 4496*zeta5 - (2860*zeta6)/3.) + CA2*CF*_nf*(723.5246913580247 + (26*dl4)/9. + (8*dl5)/15. - (64*zeta32)/3. + dl3*(-52.41975308641975 - (16*zeta2)/9.) - (30520*zeta2)/81. + dl2*(-342.0987654320988 - (580*zeta2)/9. - (304*zeta3)/3.) - (2644*zeta3)/27. - (992*zeta2*zeta3)/3. + dl*(-461.44444444444446 - (2704*zeta2)/27. - (6808*zeta3)/9. - (1120*zeta4)/9.) - 294*zeta4 - (104*zeta5)/3. - (248*zeta6)/3.) + CA3*CF*(1734.0123456790122 - (8*dl5)/15. + (4*dl6)/15. + (3256*zeta32)/3. + dl4*(-9.333333333333334 - 30*zeta2) - (121276*zeta2)/81. + dl3*(235.64197530864197 - (992*zeta2)/9. - (256*zeta3)/3.) - (34264*zeta3)/27. + 3376*zeta2*zeta3 - (42961*zeta4)/9. + dl2*(1556.8024691358025 - (1270*zeta2)/9. - (1136*zeta3)/3. + (1388*zeta4)/3.) + dl*(2329.703703703704 - (33652*zeta2)/27. + (9200*zeta3)/9. + 1456*zeta2*zeta3 - (58*zeta4)/3. - (3580*zeta5)/3.) - (8078*zeta5)/3. + (67057*zeta6)/18.) + CF3*CA*(-399.6666666666667 - (586*dl5)/45. + (44*dl6)/45. + 6152*zeta32 + dl4*(-119.77777777777777 - (656*zeta2)/3.) - 26380*zeta2 + dl3*(-401.1111111111111 - 432*zeta2 - (2096*zeta3)/3.) - (41920*zeta3)/3. + (52480*zeta2*zeta3)/3. - 400*zeta4 + dl2*(-3179.3333333333335 - (1520*zeta2)/3. - (6304*zeta3)/3. + 4868*zeta4) + dl*(-10488.333333333334 - (34136*zeta2)/3. - 4488*zeta3 + 13088*zeta2*zeta3 + (31916*zeta4)/3. - 4112*zeta5) + 2468*zeta5 + (61082*zeta6)/3.);
  }
  double P3nsm::Singular(double const& x) const
  {
    return _csing / ( 1 - x );
  }
  double P3nsm::Local(double const& x) const
  {
    return _cloc + _csing * log(1 - x);
  }

  //_________________________________________________________________________________
  P3nss::P3nss(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double P3nss::Regular(double const& x) const
  {
    const double nf2    = _nf * _nf;
    const double d33c   = 5. / 18.;
    const double zeta32 = zeta3 * zeta3;
    const double x2     = x * x;
    const double x3     = x * x2;
    const double x4     = x * x3;
    const double x5     = x * x4;
    const double x6     = x * x5;
    const double x7     = x * x6;
    const double x8     = x * x7;
    const double omx    = 1 - x;
    const double omx2   = omx * omx;
    const double omx3   = omx * omx2;
    const double dl     = log(x);
    const double dl2    = dl * dl;
    const double dl3    = dl * dl2;
    const double dl4    = dl * dl3;
    const double dl5    = dl * dl4;
    const double dl6    = dl * dl5;
    const double dlm    = log(omx);
    const double dlm2   = dlm * dlm;
    const double dlm3   = dlm * dlm2;
    return nf2*d33c*(2.2372847169819517e-7 + 1597.1970598101527*x4 - 196.00864203198256*x5 + 43.831055972943524*x6 - 9.277810393710654*x7 + 1.3461215825361428*x8 + x3*(10751.684725885321 + 853.0162380265076*dl2 - 305.83143843874046*dl3 - 7519.694114104166*dl) + x2*(-12782.959507592881 - 1299.394376974993*dl2 - 1.234542687938335*dl3 - 5641.709178519317*dl) + omx2*(18.073466366678986*dlm2 + 1.0031692988720067*dlm3 + 126.28769397184625*dlm) + omx3*(-124.10987269781114*dlm2 + 27.429976953362896*dlm3 + 404.8743868729487*dlm) + (-12.362585066214681*dlm2 + 0.00013935927496978607*dlm3 + 70.98480615207401*dlm)*omx + (4889.000322137329 + 441.28447966969014*dl2 + 70.19038282912722*dl3 - 1798.0939409073276*dl)*x) + CA*d33c*_nf*(2.789630128993521e-6 + 4921.928178511819*x4 - 1937.2737574599053*x5 + 572.3341159882642*x6 - 126.34143068647165*x7 + 14.953465495510972*x8 + x2*(4112.389215159002 - 4794.148616796044*dl2 - 2184.6028365689886*dl3 - 437.4971457920455*dl4 - 16595.40050162117*dl) + x3*(4385.899382108362 - 2263.80240047488*dl2 + 815.6999149196427*dl3 + 112.45292920411022*dl4 - 4.024215883505673*dl) + omx3*(1054.6108655826722*dlm2 - 254.16191987627218*dlm3 - 4513.836078808586*dlm) + omx2*(-186.4834060522691*dlm2 - 10.551754754034768*dlm3 - 1393.3402344655901*dlm) + (-10.001790392395147*dlm2 - 0.0016132972331901125*dlm3 - 586.2047281592162*dlm)*omx + (-28346.73119239501 - 1694.0538250599097*dl2 - 705.1757403326384*dl3 + 78.8935012478646*dl4 - 1180.4610053078118*dl)*x) + CF*d33c*_nf*(-2.8938674895671293e-6 + 5725.068868393673*x4 - 1304.1365405152335*x5 + 353.590048501875*x6 - 82.21475727039513*x7 + 13.717098299273657*x8 + x3*(-8733.584011596065 + 13484.017506557846*dl2 - 3195.326081487795*dl3 + 488.77155721924305*dl4 - 31860.21164357397*dl) + x2*(-8692.735834158228 + 17170.373971256962*dl2 + 5433.814008202391*dl3 + 599.629735221736*dl4 + 35591.735712496644*dl) + omx2*(137.6122912642083*dlm2 + 5.31431824468334*dlm3 + 520.5775210297081*dlm) + omx3*(-1554.6381462366246*dlm2 + 163.07101012866482*dlm3 + 4795.342783328088*dlm) + (22.70277878442328*dlm2 + 0.0004253556673694253*dlm3 + 576.8211260294426*dlm)*omx + (26598.093426532727 + 2782.211975825979*dl2 + 868.7771646065672*dl3 - 157.84177341388818*dl4 + 3581.392736654987*dl)*x) + nf2*d33c*(-4522.666666666667 - (64*dl4)/3. - (64*dl5)/45. + (6976*zeta2)/3. + dl3*(-42.666666666666664 + (128*zeta2)/9.) + dl2*(-1194.6666666666667 + 768*zeta2 - 256*zeta3) - 3200*zeta3 + 1280*zeta2*zeta3 + dl*(-2944 - (1664*zeta2)/3. + (4096*zeta3)/3. - (320*zeta4)/3.) - (1664*zeta4)/3. - (4864*zeta5)/3.) + CA*d33c*_nf*(-97834.66666666667 + (256*dl5)/45. - (16*dl6)/5. - 6176*zeta32 + 44032*zeta2 + dl4*(-234.66666666666666 + 144*zeta2) + 52064*zeta3 - 15232*zeta2*zeta3 + dl3*(-1472 + (640*zeta2)/9. + 896*zeta3) + (26432*zeta4)/3. + dl2*(-9557.333333333334 + 3648*zeta2 + 4160*zeta3 + 1712*zeta4) + (28672*zeta5)/3. + dl*(-38506.666666666664 + 19968*zeta2 + (52352*zeta3)/3. - 7936*zeta2*zeta3 + 1760*zeta4 + 11136*zeta5) - 1160*zeta6) + CF*d33c*_nf*(18432 - (128*dl5)/15. + (32*dl6)/15. + 3840*zeta32 + dl4*(282.6666666666667 - (608*zeta2)/3.) - 36800*zeta2 + dl3*(725.3333333333334 + (512*zeta2)/3. - (2048*zeta3)/3.) - 13952*zeta3 + 5888*zeta2*zeta3 + 26288*zeta4 + dl2*(7936 - 8480*zeta2 - 512*zeta3 + 5024*zeta4) - 128*zeta5 + dl*(13312 - 15104*zeta2 - 12544*zeta3 + 7680*zeta2*zeta3 + 1920*zeta4 + 768*zeta5) - (1520*zeta6)/3.);
  }

  // //_________________________________________________________________________________
  // P3ps::P3ps(int const& nf, double const& rho):
  //   Expression(),
  //   _nf(nf),
  //   _rho(rho)
  // {
  //   // Moments for the known exact small-x contribution (Vogt)
  //   const std::vector<double> N{-1.28827235e-01 - _rho * 0.75, -2.42108771e-03 - _rho * 0.04861111111078488,
  //                               -6.81270332e-05 - _rho * 0.012222222222363594, 4.79640375e-05 - _rho * 0.004783163265306247};

  //   // Matrix
  //   const std::vector<std::vector<double>>  inv_A
  //   {
  //     {-4.33423515e+01, 1.04394869e+03, -3.26481918e+03, 2.49215628e+03},
  //     {1.01800794e+02, -2.29059693e+03, 7.08126548e+03, -5.37933607e+03},
  //     {1.28895321e+02, -3.28605015e+03, 1.09724714e+04, -8.75612151e+03},
  //     {-9.56650450, 2.57515782e+02, -9.20800163e+02, 7.84949427e+02}
  //   };

  //   // Matrix multiplication of inv_A and N
  //   _C.resize(N.size(), 0.);
  //   for (int i = 0; i < (int) N.size(); i++)
  //     for (int j = 0; j < (int) N.size(); j++)
  //       _C[i] += inv_A[i][j] * N[j];
  // }
  // double P3ps::Regular(double const& x) const
  // {
  //   const double dl  = log(x);
  //   const double dl2 = dl * dl;
  //   const double dlm = log(1 - x);
  //   return _nf * ( ( 1 - x ) * ( _C[0] / x + _C[1] * dl2 + _C[2] * pow(x, 2) + _C[3] * pow(dlm, 2) - _rho * dl / x )
  //                  + pow(CA, 2) * CF * ( 82. / 81. + 2 * zeta3 ) * dl2 / x / 6 / pow(M_PI, 4) ) * pow(FourPi, 4);
  // }

  //_________________________________________________________________________________
  aP3ps::aP3ps(int const& nf, int const& imod):
    Expression(),
    _nf(nf),
    _imod(imod)
  {
  }
  double aP3ps::Regular(double const& y) const
  {
    const int nf      = _nf;
    const int nf2     = _nf * _nf;
    const int nf3     = _nf * nf2;
    const double ym   = 1 / y;
    const double y1   = 1 - y;
    const double dl   = log(y);
    const double dl2  = dl * dl;
    const double dl3  = dl * dl2;
    const double dl4  = dl * dl3;
    const double dl5  = dl * dl4;
    const double dl6  = dl * dl5;
    const double dl1  = log(1 - y);
    const double dl12 = dl1 * dl1;
    const double dl13 = dl1 * dl12;
    const double dl14 = dl1 * dl13;

    // Known large-x coefficients
    const double x1l4cff = - 5.6460905e1 * nf + 3.6213992e0 * nf2;
    const double x1l3cff = - 2.4755054e2 * nf + 4.0559671e1 * nf2 - 1.5802469e0 * nf3;
    const double y1l4cff = - 1.3168724e+1 * nf;
    const double y1l3cff = - 1.9911111e+2 * nf + 1.3695473e+1 * nf2;

    // Known small-x coefficients
    const double bfkl1   =   1.7492273e3 * nf;
    const double x0l6cff = - 7.5061728e0 * nf + 7.9012346e-1 * nf2;
    const double x0l5cff =   2.8549794e1 * nf + 3.7925926e0 * nf2;
    const double x0l4cff = - 8.5480010e2 * nf + 7.7366255e1 * nf2 - 1.9753086e-1 * nf3;

    // The resulting part of the function
    const double p3ps01 =
      + bfkl1 * dl2 * ym
      + x0l6cff * dl6
      + x0l5cff * dl5
      + x0l4cff * dl4
      + x1l3cff * y1 * dl13
      + x1l4cff * y1 * dl14
      + y1l3cff * y1 * y1 * dl13
      + y1l4cff * y1 * y1 * dl14;

    // The selected approximations for nf = 3,...,6
    double p3psapp1 = 0;
    double p3psapp2 = 0;
    if (nf == 3)
      {
        p3psapp1 = p3ps01
                   + 67731. * y1 * dl * ym
                   + 274100. * y1 * ym
                   - 104493. * y1 * (1.+2. * y)
                   + 34403. * y1 * y * y
                   + 353656. * y1 * dl
                   + 10620. * dl2
                   + 40006. * dl3
                   - 7412.1 * y1 * dl1
                   - 2365.1 * y1 * dl12
                   + 1533.0 * y1 * y1 * dl12;
        p3psapp2  = p3ps01
                    + 54593. * y1 * dl * ym
                    + 179748. * y1 * ym
                    - 195263. * y1
                    + 12789. * y1 * y * (1.+y)
                    + 4700.0 * y1 * dl
                    - 103604. * dl2
                    - 2758.3 * dl3
                    - 2801.2 * y1 * dl1
                    - 1986.9 * y1 * dl12
                    - 6005.9 * y1 * y1 * dl12;
      }
    else if (nf == 4)
      {
        p3psapp1 = p3ps01
                   + 90154. * y1 * dl * ym
                   + 359084. * y1 * ym
                   - 136319. * y1 * (1.+2. * y)
                   + 45379. * y1 * y * y
                   + 461167. * y1 * dl
                   + 13869. * dl2
                   + 52525. * dl3
                   - 7498.2 * y1 * dl1
                   - 2491.5 * y1 * dl12
                   + 1727.2 * y1 * y1 * dl12;
        p3psapp2  = p3ps01
                    + 72987. * y1 * dl * ym
                    + 235802. * y1 * ym
                    - 254921. * y1
                    + 17138. * y1 * y * (1.+y)
                    + 5212.9 * y1 * dl
                    - 135378. * dl2
                    - 3350.9 * dl3
                    - 1472.7 * y1 * dl1
                    - 1997.2 * y1 * dl12
                    - 8123.3 * y1 * y1 * dl12;
      }
    else if (nf == 5)
      {
        p3psapp1 = p3ps01
                   + 112481. * y1 * dl * ym
                   + 440555. * y1 * ym
                   - 166581. * y1 * (1.+2. * y)
                   + 56087. * y1 * y * y
                   + 562992. * y1 * dl
                   + 16882. * dl2
                   + 64577. * dl3
                   - 6570.1 * y1 * dl1
                   - 2365.7 * y1 * dl12
                   + 1761.7 * y1 * y1 * dl12;
        p3psapp2  = p3ps01
                    + 91468. * y1 * dl * ym
                    + 289658. * y1 * ym
                    - 311749. * y1
                    + 21521. * y1 * y * (1.+y)
                    + 4908.9 * y1 * dl
                    - 165795. * dl2
                    - 3814.9 * dl3
                    +  804.5 * y1 * dl1
                    - 1760.8 * y1 * dl12
                    - 10295. * y1 * y1 * dl12;
      }
    else if (nf == 6)
      {
        p3psapp1 = p3ps01
                   + 134701. * y1 * dl * ym
                   + 518318. * y1 * ym
                   - 195241. * y1 * (1.+2. * y)
                   + 66517. * y1 * y * y
                   + 658832. * y1 * dl
                   + 19605. * dl2
                   + 76125. * dl3
                   - 4734.5 * y1 * dl1
                   - 2035.2 * y1 * dl12
                   + 1633.1 * y1 * y1 * dl12;
        p3psapp2  = p3ps01
                    + 110032. * y1 * dl * ym
                    + 341158. * y1 * ym
                    - 365676. * y1
                    + 25934. * y1 * y * (1.+y)
                    + 3614.4 * y1 * dl
                    - 194868. * dl2
                    - 4172.2 * dl3
                    + 3924.3 * y1 * dl1
                    - 1324.9 * y1 * dl12
                    - 12520. * y1 * y1 * dl12;
      }
    else
      throw std::runtime_error(error("aP3ps::Regular", "nf out of range."));

    // We return one of the two error-band representatives or their average
    if (_imod == 1)
      return p3psapp1;
    else if (_imod == 2)
      return p3psapp2;
    else
      return 0.5 * ( p3psapp1 + p3psapp2 );
  }

  //_________________________________________________________________________________
  pP3ps::pP3ps(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double pP3ps::Regular(double const& x) const
  {
    const double nf2      = _nf * _nf;
    const double nf3      = _nf * nf2;
    const double d4FFonNC = 5. / 36.;
    const double zeta32   = zeta3 * zeta3;
    const double x2       = x * x;
    const double x3       = x * x2;
    const double x4       = x * x3;
    const double x5       = x * x4;
    const double x6       = x * x5;
    const double x7       = x * x6;
    const double x8       = x * x7;
    const double x9       = x * x8;
    const double x10      = x * x9;
    const double omx      = 1 - x;
    const double omx2     = omx * omx;
    const double omx3     = omx * omx2;
    const double dl       = log(x);
    const double dl2      = dl * dl;
    const double dl3      = dl * dl2;
    const double dl4      = dl * dl3;
    const double dl5      = dl * dl4;
    const double dl6      = dl * dl5;
    const double dlm      = log(omx);
    const double dlm2     = dlm * dlm;
    const double dlm3     = dlm * dlm2;
    const double dlm4     = dlm * dlm3;
    const double dlm5     = dlm * dlm4;
    const double dlm6     = dlm * dlm5;

    // Fitted remainder (first seven terms) plus exact small-x
    // contribution up to next-to-leading power (last seven terms)
    return CA * CA * CF * _nf * (53012.44290903491*x4 - 3630.2166290529985*x5 + 1786.5664334669405*x6 - 955.7602552979317*x7 + 454.2757679390449*x8 - 146.42279182407188*x9 + 24.860051351818832*x10 + omx3*(59863.98907205016*dlm - 26430.084582795807*dlm2 + 2628.8706282997236*dlm3 - 838.0072895275127*dlm4 + 10.887975910013978*dlm5 - 7.1828679127805*dlm6) + omx*(-41288.29135247053*dlm - 6785.665382446305*dlm2 - 594.7064664449701*dlm3 - 42.84443254288937*dlm4 - 0.8427057904052923*dlm5 - 0.010439030918655758*dlm6) + omx2*(-18575.697719579628*dlm + 33215.74996524211*dlm2 - 2034.1641618547535*dlm3 + 880.8517220704022*dlm4 - 10.045270119608686*dlm5 + 7.193306943699156*dlm6) + x3*(-236185.66579883592 + 125601.68712219762*dl - 67431.25317655166*dl2 + 4907.986665164961*dl3 - 2318.6652540223145*dl4 - 16.2428552209856*dl5 - 20.003113592634183*dl6) + x*(-244094.68338812466 - 87940.00885791803*dl - 12573.857492070129*dl2 - 1023.0505726461887*dl3 - 100.23902841503485*dl4 + 10.620602370679128*dl5 - 1.6617218614822742*dl6) + x2*(431881.2434141584 - 37661.67826427959*dl + 80005.11066862178*dl2 - 3884.936092518772*dl3 + 2418.904282437349*dl4 + 5.622252850306472*dl5 + 21.664835454116457*dl6))
           + CA * CF * CF * _nf * (4.11311785186275e6*x4 - 261311.96777943813*x5 + 255693.4988196867*x6 - 168987.18106035647*x7 + 100720.10108678674*x8 - 38412.45048939981*x9 + 7784.544533493065*x10 + omx3*(-894982.6522923087*dlm - 1.9853236025770968e6*dlm2 - 177342.81770161988*dlm3 - 93384.71347172899*dlm4 - 4605.2803257442565*dlm5 - 908.4184294492948*dlm6) + omx*(-465443.67639200855*dlm - 55.900815580555125*dlm2 + 7303.748281614868*dlm3 + 834.2189366852613*dlm4 + 37.2348056190016*dlm5 + 0.6582209155773863*dlm6) + omx2*(1.3604263286843174e6*dlm + 1.9853795033926773e6*dlm2 + 170039.06942000502*dlm3 + 92550.49453504373*dlm4 + 4568.045520125255*dlm5 + 907.7602085337173*dlm6) + x3*(-5.774416845253081e6 - 967901.2864264344*dl - 524980.3704940764*dl2 - 109864.9443761726*dl3 - 23652.624330235627*dl4 - 1934.8410620053876*dl5 - 174.0945791433898*dl6) + x*(-139650.01288666186 - 8468.409097735244*dl + 3905.376630935445*dl2 + 1268.1996710381713*dl3 + 125.13710463870608*dl4 - 5.676413706065233*dl5 - 1.0020934700880457*dl6) + x2*(1.908849079030854e6 + 976369.6955241696*dl + 521074.99386314093*dl2 + 108596.74470513444*dl3 + 23527.48722559692*dl4 + 1940.5174757114528*dl5 + 175.09667261347786*dl6))
           + CF * CF * CF * _nf * (-2.7805615866801576e6*x4 - 47224.10351988599*x5 - 34266.75895269454*x6 + 17245.572398326236*x7 - 12746.023080716463*x8 + 5109.439284668653*x9 - 1277.8735126488098*x10 + omx2*(8.314505068425547e6*dlm - 1.228051222897316e7*dlm2 + 921827.4263592326*dlm3 - 295135.31510816753*dlm4 + 7518.945536534309*dlm5 - 2257.343202628385*dlm6) + omx*(1.6392064763604548e7*dlm + 2.655126664564667e6*dlm2 + 239475.24018642574*dlm3 + 12657.590148935757*dlm4 + 372.5274792344972*dlm5 + 4.750556310922247*dlm6) + omx3*(-2.4706569832030095e7*dlm + 9.625385564408492e6*dlm2 - 1.1613026665456584e6*dlm3 + 282477.7249592318*dlm4 - 7891.473015768806*dlm5 + 2252.592646317463*dlm6) + x3*(-3.88560242554622e7 + 429065.5760650766*dl - 117525.25268641624*dl2 + 24308.533953838538*dl3 - 3607.3284806386278*dl4 + 174.60985146367165*dl5 - 33.91734625724153*dl6) + x*(-648529.0386528682 - 235652.88735009168*dl - 38023.13205717606*dl2 - 3435.886189004341*dl3 - 126.50837762383397*dl4 + 4.7455052776696105*dl5 + 0.05122189833935287*dl6) + x2*(4.235112593020263e7 - 193412.6887149849*dl + 155548.3847435923*dl2 - 20872.647764834197*dl3 + 3733.8368582624616*dl4 - 179.35535674134127*dl5 + 33.866124358902184*dl6))
           + d4FFonNC * _nf * (-124483.27901071576*x4 + 20585.580676049787*x5 - 8658.158917928296*x6 + 4152.873453153911*x7 - 1833.7957067234597*x8 + 575.9271928629994*x9 - 94.8324924962539*x10 + omx2*(-4955.222651949013*dlm - 8356.989260710756*dlm2 - 702.6237751916818*dlm3 - 261.67472461863883*dlm4 - 12.65849848605571*dlm5 - 1.4706687086200452*dlm6) + omx*(6309.746385160503*dlm + 1150.9142957889935*dlm2 + 107.46863419578692*dlm3 + 6.172558842807231*dlm4 + 0.1994412066068935*dlm5 + 0.0028234255755819966*dlm6) + omx3*(-1354.5237332114903*dlm + 7206.074964921762*dlm2 + 595.155140995895*dlm3 + 255.50216577583163*dlm4 + 12.459057279448816*dlm5 + 1.4678452830444633*dlm6) + x2*(-31470.88626131119 - 84552.25837829387*dl - 28802.75909706257*dl2 - 8296.235510460292*dl3 - 956.8973278846017*dl4 - 89.55144164945938*dl5 - 3.237723961745178*dl6) + x*(-26426.469051460703 - 10614.792283220031*dl - 180.13903344073304*dl2 - 837.1304557682971*dl3 + 104.05320417250923*dl4 - 0.01557159053154215*dl5 + 0.00007245800199536888*dl6) + x3*(167703.2825830573 + 95167.0506615139*dl + 28982.898130503305*dl2 + 9133.36596622859*dl3 + 852.8441237120925*dl4 + 89.56701323999091*dl5 + 3.237651503743183*dl6))
           + CA * CF * nf2 * (755932.7598760056*x4 - 35574.41121748764*x5 + 31281.756802208554*x6 - 18923.44082778891*x7 + 10896.781388205893*x8 - 4061.6408146381636*x9 + 825.18788490272*x10 + omx3*(2.447533314284252e6*dlm - 1.1103761549046692e6*dlm2 + 105419.65359180928*dlm3 - 34764.10185717442*dlm4 + 488.16547082138777*dlm5 - 285.71924684027*dlm6) + omx*(-1.7042958529275781e6*dlm - 271938.0332399379*dlm2 - 24116.761972951663*dlm3 - 1252.8101204069853*dlm4 - 36.19234491463386*dlm5 - 0.4522543876397327*dlm6) + omx2*(-743237.4613566739*dlm + 1.382314188144607e6*dlm2 - 81302.89161885763*dlm3 + 36016.9119775814*dlm4 - 451.9731259067539*dlm5 + 286.17150122790974*dlm6) + x3*(2.631921898807511e6 + 115668.53670171443*dl - 214638.0335359029*dl2 - 6037.524171835793*dl3 - 8403.169947180078*dl4 - 293.6507659939827*dl5 - 71.83011907447742*dl6) + x*(-531225.0662450533 - 179776.62120865725*dl - 26272.681282035053*dl2 - 2145.203834031492*dl3 - 85.75625608853431*dl4 - 2.1198385892448393*dl5 - 0.02759907922690952*dl6) + x2*(-2.842384222049883e6 + 64108.08450694282*dl + 240910.71481793796*dl2 + 8182.728005867285*dl3 + 8488.926203268613*dl4 + 295.77060458322757*dl5 + 71.85771815370433*dl6))
           + CF * CF * nf2 * (-42524.76169709941*x4 + 2481.2741151182518*x5 - 1839.5670144877804*x6 + 1086.2849903698996*x7 - 609.6492376117924*x8 + 224.12372891089663*x9 - 44.76494145214898*x10 + omx2*(35257.67363495748*dlm - 66306.2754859509*dlm2 + 3855.4559517149646*dlm3 - 1731.3834433824084*dlm4 + 21.125690427259688*dlm5 - 13.754535203871368*dlm6) + omx*(81309.69729557719*dlm + 12929.068685947974*dlm2 + 1139.846091692814*dlm3 + 58.267386805263016*dlm4 + 1.726838929481729*dlm5 + 0.021560141405330253*dlm6) + omx3*(-116567.37093053467*dlm + 53377.20680000293*dlm2 - 4995.302043407779*dlm3 + 1673.1160565771454*dlm4 - 22.852529356741417*dlm5 + 13.732975062466037*dlm6) + x2*(151355.3891839444 - 9114.141368824197*dl - 10762.380596037292*dl2 - 1272.9303896028587*dl3 - 420.3947089762918*dl4 - 22.506590525946052*dl5 - 3.1622246587342624*dl6) + x*(19368.724922631547 + 2715.825896925924*dl + 834.5227999434941*dl2 + 44.19578076605319*dl3 - 21.714499838958588*dl4 - 0.45794734427313066*dl5 + 0.4452445469546589*dl6) + x3*(-126319.97978233907 + 6398.315471898273*dl + 9927.857796093798*dl2 + 1228.7346088368054*dl3 + 442.1092088152504*dl4 + 22.964537870219182*dl5 + 2.7169801117796033*dl6))
           + CF * nf3 * (21.46775684707587*x4 - 0.6621766434315235*x5 - 2.5028158701522427*x6 + 2.0929647540064353*x7 - 1.3820069370764396*x8 + 0.5576660863893416*x9 - 0.11931579742771765*x10 + omx2*(234.3980455908109*dlm - 258.39291883362336*dlm2 + 26.773765401581834*dlm3 - 5.644469585064609*dlm4 + 0.27300102478681887*dlm5 - 0.044267767436518085*dlm6) + omx*(362.1711327965077*dlm + 55.067846119792065*dlm2 + 4.3245847460594184*dlm3 + 0.2917933022178387*dlm4 + 0.008580993859174088*dlm5 + 0.0001093290877810424*dlm6) + omx3*(-596.5691783873186*dlm + 203.32507271383128*dlm2 - 31.098350147641252*dlm3 + 5.352676282846771*dlm4 - 0.28158201864599297*dlm5 + 0.04415843834873704*dlm6) + x3*(-1142.646686388185 - 9.08962779358231*dl - 30.587477586166354*dl2 - 4.984730190007338*dl3 - 1.7827646653497282*dl4 - 0.1262511737353348*dl5 - 0.012240366048949337*dl6) + x*(54.86558523214505 - 94.17194456035256*dl - 22.55948079183504*dl2 - 3.0422871334039203*dl3 - 0.15615952768315314*dl4 - 0.00019747110956723845*dl5 - 2.0803909484917816e-6*dl6) + x2*(1193.3487545815917 + 103.26157235393487*dl + 53.14695837800139*dl2 + 8.027017323411258*dl3 + 1.9389241930328813*dl4 + 0.12644864484490204*dl5 + 0.012242446439897829*dl6))
           + CA * CA * CF * _nf * (-1053706./81. + 45387703./(2187.*x) + (407008.*dl)/81. + (2015440.*dl)/(729.*x) - (194576.*dl2)/81. + (10496.*dl2)/(243.*x) + (36454.*dl3)/81. - (1709.*dl4)/27. + (272.*dl5)/45. - (8.*dl6)/9. - (43444.*zeta2)/27. - (796624.*zeta2)/(243.*x) + (84592.*dl*zeta2)/81. - (4576.*dl*zeta2)/(9.*x) + (17192.*dl2*zeta2)/27. + (5368.*dl3*zeta2)/27. + (34.*dl4*zeta2)/9. + (669380.*zeta3)/81. - (26512.*zeta3)/(9.*x) + (33344.*dl*zeta3)/ 27. - (1024.*dl*zeta3)/(9.*x) + (9448.*dl2*zeta3)/9. + (256.*dl2*zeta3)/(3.*x) - (2816.*dl3*zeta3)/9. + (9760.*zeta2*zeta3)/9. + (512.*zeta2*zeta3)/(3.*x) - (2128.*dl*zeta2*zeta3)/3. - (4940.*zeta32)/3. + (59716.*zeta4)/27. - (32992.*zeta4)/(9.*x) + (15116.*dl*zeta4)/9. - (1504.*dl*zeta4)/(9.*x) - (2902.*dl2*zeta4)/3. + (6640.*zeta5)/9. - (17504.*zeta5)/(9.*x) - 4304.*dl*zeta5 - (48848.*zeta6)/9.)
           + CA * CF * CF * _nf * (1419055./162. - 842548./(243.*x) - (623345.*dl)/81. - (13688.*dl)/(27.*x) - (32024.*dl2)/81. - (74506.*dl3)/81. + (541.*dl4)/27. - (428.*dl5)/45. + (8.*dl6)/9. - (86636.*zeta2)/81. + (78736.*zeta2)/(243.*x) + (156532.*dl*zeta2)/81. - (22828.*dl2*zeta2)/27. + (1696.*dl3*zeta2)/27. - (136.*dl4*zeta2)/3. - (242744.*zeta3)/27. + (57520.*zeta3)/(81.*x) - (22288.*dl*zeta3)/27. + (2432.*dl*zeta3)/(9.*x) - (11120.*dl2*zeta3)/9. + (608.*dl3*zeta3)/3. - (20192.*zeta2*zeta3)/9. - (4480.*zeta2*zeta3)/(9.*x) - (3712.*dl*zeta2*zeta3)/3. + (3760.*zeta32)/3. + (95570.*zeta4)/27. + (7280.*zeta4)/(9.*x) - (5312.*dl*zeta4)/9. + (128.*dl*zeta4)/x + 544.*dl2*zeta4 + (6152.*zeta5)/9. + (12544.*zeta5)/(9.*x) + (5776.*dl*zeta5)/3. - (2212.*zeta6)/3.)
           + CF * CF * CF * _nf * (-385./2. + 34184./(27.*x) + (8791.*dl)/3. - (199.*dl2)/3. + (2354.*dl3)/9. - (173.*dl4)/3. + (128.*dl5)/45. - (2.*dl6)/3. + 3532.*zeta2 - (2480.*zeta2)/(3.*x) - 212.*dl*zeta2 + (4996.*dl2*zeta2)/3. - 8.*dl3*zeta2 + (524.*dl4*zeta2)/9. + (11384.*zeta3)/3. - (7040.*zeta3)/(27.*x) + (6080.*dl*zeta3)/3. + 528.*dl2*zeta3 + (992.*dl3*zeta3)/9. + 1344.*zeta2*zeta3 + (3584.*zeta2*zeta3)/(9.*x) + (704.*dl*zeta2*zeta3)/3. - (2192.*zeta32)/3. - 5086.*zeta4 + (4064.*zeta4)/(9.*x) + 676.*dl*zeta4 - (3260.*dl2*zeta4)/3. - (2704.*zeta5)/3. - (1792.*zeta5)/(3.*x) + (896.*dl*zeta5)/3. + (4594.*zeta6)/3.)
           + d4FFonNC * _nf * ((100672.*zeta2)/3. + 10752.*dl*zeta2 + 3456.*dl2*zeta2 - 128.*dl3*zeta2 + 64.*dl4*zeta2 + (3904.*zeta3)/3. - 1792.*zeta2*zeta3 - (2048.*zeta2*zeta3)/x - 12288.*dl*zeta2*zeta3 - 27776.*zeta4 - 3840.*dl2*zeta4 - (8320.*zeta5)/3. - (48016.*zeta6)/3.)
           + CA * CF * nf2 * (-15964./81. + 1453406./(2187.*x) + (9424.*dl)/9. + (92800.*dl)/(729.*x) - (1196.*dl2)/9. + (160.*dl3)/3. - 12.*dl4 + (84160.*zeta2)/81. - (1928.*zeta2)/(9.*x) + (23936.*dl*zeta2)/81. - (2944.*dl*zeta2)/(81.*x) + (352.*dl2*zeta2)/27. - (304.*dl3*zeta2)/27. - (9728.*zeta3)/81. - (320.*zeta3)/(9.*x) - (19136.*dl*zeta3)/27. + (128.*dl*zeta3)/(3.*x) + (368.*dl2*zeta3)/9. - (736.*zeta2*zeta3)/9. - (9328.*zeta4)/27. + (4384.*zeta4)/(27.*x) + (2848.*dl*zeta4)/9. + 32.*zeta5)
           + CF * CF * nf2 * (43195./81. - 4127560./(2187.*x) - (75598.*dl)/81. - (210176.*dl)/(729.*x) + (104432.*dl2)/81. + (8524.*dl3)/81. + (1904.*dl4)/27. + (32.*dl5)/15. + (4.*dl6)/9. - (79168.*zeta2)/81. + (2944.*zeta2)/(9.*x) - (6184.*dl*zeta2)/81. + (5888.*dl*zeta2)/(81.*x) - (5840.*dl2*zeta2)/27. - (112.*dl3*zeta2)/27. - (5056.*zeta3)/27. + (1792.*zeta3)/(9.*x) + (4768.*dl*zeta3)/27. - (256.*dl*zeta3)/(9.*x) - (640.*dl2*zeta3)/9. - (1024.*zeta2*zeta3)/9. - (1208.*zeta4)/27. - (256.*zeta4)/(3.*x) - (7672.*dl*zeta4)/9. - (3488.*zeta5)/9.)
           + CF * nf3 * (-832./81. + 64./(27.*x) - (1888.*dl)/81. - (1168.*dl2)/81. - (232.*dl3)/81. - (4.*dl4)/27. - (3136.*zeta2)/81. - (928.*dl*zeta2)/27. - (32.*dl2*zeta2)/9. - (128.*zeta3)/9. - (128.*zeta3)/(9.*x) - (128.*dl*zeta3)/9. - (160.*zeta4)/9.);
  }

  //_________________________________________________________________________________
  P3ps::P3ps(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double P3ps::Regular(double const& x) const
  {
    // Harmonic polylogarithms up to weight 6
    double wx = x;
    int nw = 6;
    int n1 = -1;
    int n2 = 1;
    double Hr1[3], Hr2[9], Hr3[27], Hr4[81], Hr5[243], Hr6[729];
    apf_hplog6_(&wx, &nw, Hr1, Hr2, Hr3, Hr4, Hr5, Hr6, &n1, &n2);

    // weight 1
    const double Hm1 = Hr1[0];
    const double H0  = Hr1[1];
    const double H1  = Hr1[2];

    // weight 2
    const double Hm1m1 = Hr2[0];
    const double H0m1  = Hr2[1];
    const double Hm10  = Hr2[3];
    const double H00   = Hr2[4];
    const double H10   = Hr2[5];
    const double H01   = Hr2[7];
    const double H11   = Hr2[8];

    // weight 3
    const double Hm1m1m1 = Hr3[0];
    const double H0m1m1  = Hr3[1];
    const double Hm10m1  = Hr3[3];
    const double H00m1   = Hr3[4];
    const double H10m1   = Hr3[5];
    const double Hm1m10  = Hr3[9];
    const double H0m10   = Hr3[10];
    const double Hm100   = Hr3[12];
    const double H000    = Hr3[13];
    const double H100    = Hr3[14];
    const double H010    = Hr3[16];
    const double H110    = Hr3[17];
    const double Hm101   = Hr3[21];
    const double H001    = Hr3[22];
    const double H101    = Hr3[23];
    const double H011    = Hr3[25];
    const double H111    = Hr3[26];

    // weight 4
    const double H0m1m1m1 = Hr4[1];
    const double H00m1m1  = Hr4[4];
    const double H10m1m1  = Hr4[5];
    const double H0m10m1  = Hr4[10];
    const double H000m1   = Hr4[13];
    const double H100m1   = Hr4[14];
    const double H010m1   = Hr4[16];
    const double Hm1m1m10 = Hr4[27];
    const double H0m1m10  = Hr4[28];
    const double Hm10m10  = Hr4[30];
    const double H00m10   = Hr4[31];
    const double H10m10   = Hr4[32];
    const double Hm1m100  = Hr4[36];
    const double H0m100   = Hr4[37];
    const double Hm1000   = Hr4[39];
    const double H0000    = Hr4[40];
    const double H1000    = Hr4[41];
    const double H0100    = Hr4[43];
    const double H1100    = Hr4[44];
    const double Hm1010   = Hr4[48];
    const double H0010    = Hr4[49];
    const double H1010    = Hr4[50];
    const double H0110    = Hr4[52];
    const double H1110    = Hr4[53];
    const double Hm1m101  = Hr4[63];
    const double H0m101   = Hr4[64];
    const double Hm1001   = Hr4[66];
    const double H0001    = Hr4[67];
    const double H1001    = Hr4[68];
    const double H0101    = Hr4[70];
    const double H1101    = Hr4[71];
    const double Hm1011   = Hr4[75];
    const double H0011    = Hr4[76];
    const double H1011    = Hr4[77];
    const double H0111    = Hr4[79];
    const double H1111    = Hr4[80];

    // weight 5
    const double Hm1m1m1m10 = Hr5[81];
    const double H0m1m1m10  = Hr5[82];
    const double Hm10m1m10  = Hr5[84];
    const double H00m1m10   = Hr5[85];
    const double H10m1m10   = Hr5[86];
    const double Hm1m10m10  = Hr5[90];
    const double H0m10m10   = Hr5[91];
    const double Hm100m10   = Hr5[93];
    const double H000m10    = Hr5[94];
    const double H100m10    = Hr5[95];
    const double H010m10    = Hr5[97];
    const double H110m10    = Hr5[98];
    const double Hm1m1m100  = Hr5[108];
    const double H0m1m100   = Hr5[109];
    const double Hm10m100   = Hr5[111];
    const double H00m100    = Hr5[112];
    const double H10m100    = Hr5[113];
    const double Hm1m1000   = Hr5[117];
    const double H0m1000    = Hr5[118];
    const double Hm10000    = Hr5[120];
    const double H00000     = Hr5[121];
    const double H10000     = Hr5[122];
    const double H01000     = Hr5[124];
    const double H11000     = Hr5[125];
    const double Hm10100    = Hr5[129];
    const double H00100     = Hr5[130];
    const double H10100     = Hr5[131];
    const double H01100     = Hr5[133];
    const double H11100     = Hr5[134];
    const double Hm1m1010   = Hr5[144];
    const double H0m1010    = Hr5[145];
    const double Hm10010    = Hr5[147];
    const double H00010     = Hr5[148];
    const double H10010     = Hr5[149];
    const double H01010     = Hr5[151];
    const double H11010     = Hr5[152];
    const double Hm10110    = Hr5[156];
    const double H00110     = Hr5[157];
    const double H10110     = Hr5[158];
    const double H01110     = Hr5[160];
    const double H11110     = Hr5[161];
    const double Hm1m1m101  = Hr5[189];
    const double H0m1m101   = Hr5[190];
    const double Hm10m101   = Hr5[192];
    const double H00m101    = Hr5[193];
    const double H10m101    = Hr5[194];
    const double Hm1m1001   = Hr5[198];
    const double H0m1001    = Hr5[199];
    const double Hm10001    = Hr5[201];
    const double H00001     = Hr5[202];
    const double H10001     = Hr5[203];
    const double H01001     = Hr5[205];
    const double H11001     = Hr5[206];
    const double Hm10101    = Hr5[210];
    const double H00101     = Hr5[211];
    const double H10101     = Hr5[212];
    const double H01101     = Hr5[214];
    const double H11101     = Hr5[215];
    const double Hm1m1011   = Hr5[225];
    const double H0m1011    = Hr5[226];
    const double Hm10011    = Hr5[228];
    const double H00011     = Hr5[229];
    const double H10011     = Hr5[230];
    const double H01011     = Hr5[232];
    const double H11011     = Hr5[233];
    const double Hm10111    = Hr5[237];
    const double H00111     = Hr5[238];
    const double H10111     = Hr5[239];
    const double H01111     = Hr5[241];

    // weight 6
    const double H0m1m1m1m10 = Hr6[244];
    const double H00m1m1m10  = Hr6[247];
    const double H10m1m1m10  = Hr6[248];
    const double H0m10m1m10  = Hr6[253];
    const double H000m1m10   = Hr6[256];
    const double H100m1m10   = Hr6[257];
    const double H010m1m10   = Hr6[259];
    const double H0m1m10m10  = Hr6[271];
    const double H00m10m10   = Hr6[274];
    const double H10m10m10   = Hr6[275];
    const double H0m100m10   = Hr6[280];
    const double Hm1000m10   = Hr6[282];
    const double H0000m10    = Hr6[283];
    const double H0100m10    = Hr6[286];
    const double Hm1010m10   = Hr6[291];
    const double H0010m10    = Hr6[292];
    const double H0110m10    = Hr6[295];
    const double H0m1m1m100  = Hr6[325];
    const double H00m1m100   = Hr6[328];
    const double H10m1m100   = Hr6[329];
    const double H0m10m100   = Hr6[334];
    const double H000m100    = Hr6[337];
    const double H100m100    = Hr6[338];
    const double H010m100    = Hr6[340];
    const double H0m1m1000   = Hr6[352];
    const double H00m1000    = Hr6[355];
    const double H10m1000    = Hr6[356];
    const double H0m10000    = Hr6[361];
    const double H000000     = Hr6[364];
    const double H010000     = Hr6[367];
    const double Hm101000    = Hr6[372];
    const double H001000     = Hr6[373];
    const double H011000     = Hr6[376];
    const double H0m10100    = Hr6[388];
    const double Hm100100    = Hr6[390];
    const double H000100     = Hr6[391];
    const double H010100     = Hr6[394];
    const double Hm101100    = Hr6[399];
    const double H001100     = Hr6[400];
    const double H011100     = Hr6[403];
    const double H0m1m1010   = Hr6[433];
    const double H00m1010    = Hr6[436];
    const double H0m10010    = Hr6[442];
    const double Hm100010    = Hr6[444];
    const double H000010     = Hr6[445];
    const double H010010     = Hr6[448];
    const double H001010     = Hr6[454];
    const double H011010     = Hr6[457];
    const double H0m10110    = Hr6[469];
    const double H000110     = Hr6[472];
    const double H010110     = Hr6[475];
    const double H001110     = Hr6[481];
    const double H011110     = Hr6[484];
    const double H0m1m1m101  = Hr6[568];
    const double H00m1m101   = Hr6[571];
    const double H0m10m101   = Hr6[577];
    const double H000m101    = Hr6[580];
    const double H010m101    = Hr6[583];
    const double H0m1m1001   = Hr6[595];
    const double H00m1001    = Hr6[598];
    const double H0m10001    = Hr6[604];
    const double H000001     = Hr6[607];
    const double H010001     = Hr6[610];
    const double Hm101001    = Hr6[615];
    const double H001001     = Hr6[616];
    const double H011001     = Hr6[619];
    const double H0m10101    = Hr6[631];
    const double H000101     = Hr6[634];
    const double H010101     = Hr6[637];
    const double H001101     = Hr6[643];
    const double H011101     = Hr6[646];
    const double H0m1m1011   = Hr6[676];
    const double H00m1011    = Hr6[679];
    const double H0m10011    = Hr6[685];
    const double Hm100011    = Hr6[687];
    const double H000011     = Hr6[688];
    const double H010011     = Hr6[691];
    const double H001011     = Hr6[697];
    const double H011011     = Hr6[700];
    const double H0m10111    = Hr6[712];
    const double H000111     = Hr6[715];
    const double H010111     = Hr6[718];
    const double H001111     = Hr6[724];

    // Colour factors
    const double nf2      = _nf * _nf;
    const double nf3      = _nf * nf2;
    const double d4FFonNC = 5. / 36.;
    const double x2       = x * x;

    return CA * CA * CF * _nf * (-218249./9. + 45391159./(2187.*x) + (17056480.*x)/243. - (145864972.*x2)/2187. + (-10736./9. + (13736.*x)/9. + (1664.*x2)/3.)*H00001 + (-272./3. - (1936.*x)/3.)*H000001 + (-2336./3. - 96.*x)*H0000m10 + (14896./9. + (1312.*x)/3. - (2432.*x2)/9. - 32./(3.*(1. + x)))*H000m10 + (1120. - 32.*x)*H000m101 + (5200./9. + (5696.*x)/9. - (5888.*x2)/9.)*H00m101 + (3584./3. - (1216.*x)/3.)*H00m1001 + (3248./9. - 3200./(9.*x) + (4432.*x)/9. - (7808.*x2)/9.)*H0m1001 + (448. - 448.*x)*H0m10001 + (416./3. - 3200./(9.*x) + (416.*x)/3. - (3200.*x2)/9.)*Hm10001 + (2160. - 1888./(27.*x) - (5080.*x)/3. - (10712.*x2)/27.)*H1001 + (-928./9. - 1600./(9.*x) + (928.*x)/9. + (1600.*x2)/9.)*H10001 + (2104./3. - 2432./(9.*x) + 960.*x - (320.*x2)/9. - 64./(3.*(1. + x)))*H01001 + (-640./3. - (640.*x)/3.)*H010001 + (856./9. + 512./(9.*x) - (1552.*x)/9. + (64.*x2)/9.)*H00101 + (416./3. - (1568.*x)/3.)*H001001 + (-2696./9. + (10256.*x)/9. + (1984.*x2)/9. + 32./(3.*(1. + x)))*H00010 + (4424./9. - (896.*x)/9. + (1472.*x2)/9. + 64./(3.*(1. + x)))*H00011 + (128./3. + (256.*x)/3.)*H000101 + (-80./3. - (880.*x)/3.)*H000010 + (-832./3. + (64.*x)/3.)*H000011 + (-1568. - 608.*x)*H000m1m10 + (512. - 32.*x)*H000m100 + (-1024./3. - 256.*x)*H00m10m10 + (-3184./9. - 64./(3.*(-1. + x)) + (8000.*x)/9. + (2176.*x2)/3.)*H00m1m10 + (-1216. - 192.*x)*H00m1m101 + (1872. + 32./(3.*(-1. + x)) + (2960.*x)/3. - (6080.*x2)/9.)*H00m100 + (640./3. - 256.*x)*H00m1010 + (-320. - (64.*x)/3.)*H00m1011 + (-1664./3. + (1664.*x)/3.)*H0m100m10 + (-464. - 64./(3.*(-1. + x)) - 1280./(9.*x) + (608.*x)/3. + (2048.*x2)/9.)*H0m10m10 + (-1088./3. + (1088.*x)/3.)*H0m10m101 + (-4096./9. - 640./(9.*x) - (2240.*x)/9. + (7552.*x2)/9.)*H0m1m101 + (-1472./3. + (1472.*x)/3.)*H0m1m1001 + (224./9. - 1792./(9.*x) + (1216.*x)/9. - (2432.*x2)/9.)*H0m1010 + (-1696./9. - 896./(9.*x) - (2720.*x)/9. + (640.*x2)/9.)*H0m1011 + (64./3. - (64.*x)/3.)*H0m10101 + (416./3. - (416.*x)/3.)*H0m10010 + (-256. + 256.*x)*H0m10011 + (64./3. + (64.*x)/3.)*Hm1000m10 + (-1472./9. + 3712./(9.*x) - (1472.*x)/9. + (3712.*x2)/9.)*Hm100m10 + (-12464./9. - 5152./(9.*x) - (16736.*x)/9. - (9424.*x2)/9.)*Hm10m10 + (-96. + 896./(3.*x) - 96.*x + (896.*x2)/3.)*Hm10m101 + (-2176. - 25024./(27.*x) - 3200.*x - (52672.*x2)/27.)*Hm1m101 + (32./3. + 4480./(9.*x) + (32.*x)/3. + (4480.*x2)/9.)*Hm1m1001 + (32./3. - 128./(9.*x) + (32.*x)/3. - (128.*x2)/9.)*Hm10101 + (128./3. + (128.*x)/3.)*Hm101001 + (-16. - 448./(3.*x) - 16.*x - (448.*x2)/3.)*Hm10010 + (-896./3. + 512./(9.*x) - (896.*x)/3. + (512.*x2)/9.)*Hm10011 + (-64./3. - (64.*x)/3.)*Hm100010 + (-128./3. - (128.*x)/3.)*Hm100011 + (2096./3. + 4352./(9.*x) - (2096.*x)/3. - (4352.*x2)/9.)*H100m10 + (9088./3. - 6016./(9.*x) - (10784.*x)/3. + (11104.*x2)/9.)*H10m10 + (1088./9. + 256./(9.*x) - (1088.*x)/9. - (256.*x2)/9.)*H10m101 + (26056./27. - 3160./(9.*x) - (47608.*x)/27. + (3448.*x2)/3.)*H111 + (-4552./9. + 896./(9.*x) + (2512.*x)/9. + (1144.*x2)/9.)*H1101 + (192. + 640./(3.*x) - 192.*x - (640.*x2)/3.)*H11001 + (-424./3. + 7904./(27.*x) + (1048.*x)/3. - (13520.*x2)/27.)*H1010 + (-48. + 704./(9.*x) + (40.*x)/3. - (392.*x2)/9.)*H1011 + (64. + 256./(3.*x) - 64.*x - (256.*x2)/3.)*H10101 + (32. - 128./(3.*x) - 32.*x + (128.*x2)/3.)*H10010 + (416./3. + 128./(9.*x) - (416.*x)/3. - (128.*x2)/9.)*H10011 + (2848./3. + (2848.*x)/3.)*H0100m10 + (6800./9. + 512./(9.*x) - (5872.*x)/9. - (5632.*x2)/9. - 64./(3.*(1. + x)))*H010m10 + (128./3. + (128.*x)/3.)*H010m101 + (-1264./9. - 5440./(27.*x) + (7312.*x)/9. - (7744.*x2)/27.)*H0111 + (-344. + 1280./(9.*x) - (2176.*x)/3. - (448.*x2)/3.)*H01101 + (1024./3. + (1024.*x)/3.)*H011001 + (-976./9. + 896./(9.*x) - (1408.*x)/9. - (128.*x2)/9.)*H01010 + (-856./9. + 256./(9.*x) - (2080.*x)/9. - 64.*x2)*H01011 + (128. + 128.*x)*H010101 + (-64./3. - (64.*x)/3.)*H010010 + (320./3. + (320.*x)/3.)*H010011 + (1344. + 256.*x)*H0010m10 + (-2944./9. - 512./(9.*x) + (9280.*x)/9. - (2816.*x2)/9. - 32./(3.*(1. + x)))*H00100 + (-32. + 512./(9.*x) - (2608.*x)/9.)*H00110 + (-2752./9. + 1664./(9.*x) - (8128.*x)/9. - (256.*x2)/3.)*H00111 + (128. + 256.*x)*H001101 + (32. + 160.*x)*H001010 + (160./3. + (160.*x)/3.)*H001011 + (2192./3. - (1712.*x)/3.)*H000100 + (-256. + 384.*x)*H000110 + (64./3. + 512.*x)*H000111 + (-832./3. + 192.*x)*H00m1m1m10 + (-4288./3. - 512.*x)*H00m1m100 + (544. - (2048.*x)/3.)*H00m1000 + (-320. + 320.*x)*H0m10m1m10 + (-1216./3. + (1216.*x)/3.)*H0m10m100 + (-1408./3. + (1408.*x)/3.)*H0m1m10m10 + (7024./9. + 128./(3.*(-1. + x)) + 896./(3.*x) - (9184.*x)/9. + (256.*x2)/3.)*H0m1m1m10 + (-1024./3. + (1024.*x)/3.)*H0m1m1m101 + (-2264./3. - 64./(3.*(-1. + x)) - 128./x - 176.*x + (2368.*x2)/3.)*H0m1m100 + (-128. + 128.*x)*H0m1m1010 + (896./3. - (896.*x)/3.)*H0m1m1011 + (3128./3. + 32./(3.*(-1. + x)) - 1408./(3.*x) - 280.*x - (1792.*x2)/3.)*H0m1000 + (1216./3. - (1216.*x)/3.)*H0m10100 + (-704./3. + (704.*x)/3.)*H0m10110 + (-640./3. + (640.*x)/3.)*H0m10111 + (-160. + 640./(3.*x) - 160.*x + (640.*x2)/3.)*Hm10m1m10 + (-160. + 896./(3.*x) - 160.*x + (896.*x2)/3.)*Hm10m100 + (-704./3. + 2816./(9.*x) - (704.*x)/3. + (2816.*x2)/9.)*Hm1m10m10 + (6880./9. + 320./(3.*x) + (6736.*x)/9. + (272.*x2)/3.)*Hm1m1m10 + (-1024./3. + 1024./(9.*x) - (1024.*x)/3. + (1024.*x2)/9.)*Hm1m1m101 + (-31568./9. - 37376./(27.*x) - (42488.*x)/9. - (70136.*x2)/27.)*Hm1m100 + (320./3. + 1792./(9.*x) + (320.*x)/3. + (1792.*x2)/9.)*Hm1m1010 + (1472./3. + 256./(9.*x) + (1472.*x)/3. + (256.*x2)/9.)*Hm1m1011 + (128./3. + (128.*x)/3.)*Hm1010m10 + (800./3. - 2048./(9.*x) + (800.*x)/3. - (2048.*x2)/9.)*Hm10100 + (-352./3. + 1408./(9.*x) - (352.*x)/3. + (1408.*x2)/9.)*Hm10110 + (-320./3. + 1280./(9.*x) - (320.*x)/3. + (1280.*x2)/9.)*Hm10111 + (64./3. + (64.*x)/3.)*Hm100100 + (128./3. - (128.*x)/3.)*H100m1m10 + (-64./3. + (64.*x)/3.)*H100m100 + (128./3. - (128.*x)/3.)*H10m10m10 + (-128. - 256./x + 128.*x + 256.*x2)*H10m1m10 + (3616./9. + 512./x - (3616.*x)/9. - 512.*x2)*H10m100 + (2272./3. + 256./(9.*x) - (2272.*x)/3. - (256.*x2)/9.)*H110m10 + (-56./3. + 5440./(27.*x) - 8.*x - (4720.*x2)/27.)*H1100 + (-6680./9. - 320./(9.*x) + (3272.*x)/9. + (3728.*x2)/9.)*H1110 + (-4816./9. - 5824./(27.*x) + (976.*x)/9. + (17344.*x2)/27.)*H1111 + (544./3. + 2176./(9.*x) - (544.*x)/3. - (2176.*x2)/9.)*H11101 + (736./3. + 2944./(9.*x) - (736.*x)/3. - (2944.*x2)/9.)*H11010 + (352./3. + 1408./(9.*x) - (352.*x)/3. - (1408.*x2)/9.)*H11011 + (-80. + 80.*x)*H10100 + (608./3. + 2432./(9.*x) - (608.*x)/3. - (2432.*x2)/9.)*H10110 + (224./3. + 896./(9.*x) - (224.*x)/3. - (896.*x2)/9.)*H10111 + (-1024./3. - (1024.*x)/3.)*H010m1m10 + (2240./3. + (2240.*x)/3.)*H010m100 + (560./9. - 384./x + (7232.*x)/9. - (256.*x2)/9. - 32./(3.*(1. + x)))*H01000 + (1600./3. + (1600.*x)/3.)*H0110m10 + (224./3. - 128./(9.*x) + 16.*x - (640.*x2)/3. - 64./(3.*(1. + x)))*H01100 + (-5872./9. + 2048./(9.*x) - (10816.*x)/9. - 256.*x2)*H01110 + (-3872./9. + 1280./(9.*x) - (7712.*x)/9. - (1280.*x2)/9.)*H01111 + (1088./3. + (1088.*x)/3.)*H011101 + (1472./3. + (1472.*x)/3.)*H011010 + (704./3. + (704.*x)/3.)*H011011 + (-160./3. - (160.*x)/3.)*H010100 + (1216./3. + (1216.*x)/3.)*H010110 + (448./3. + (448.*x)/3.)*H010111 + (400./3. - 976.*x)*H001000 + (704.*x*H001100)/3. + (736./3. + (1120.*x)/3.)*H001110 + (640./3. + (640.*x)/3.)*H001111 + (2176./3. - (2176.*x)/3.)*H0m1m1m1m10 + (-1472./3. + (1472.*x)/3.)*H0m1m1m100 + (-1696./3. + (1696.*x)/3.)*H0m1m1000 + (1712./3. - (1712.*x)/3.)*H0m10000 + (1088./3. - 4352./(9.*x) + (1088.*x)/3. - (4352.*x2)/9.)*Hm1m1m1m10 + (-992./3. + 2432./(9.*x) - (992.*x)/3. + (2432.*x2)/9.)*Hm1m1m100 + (-176./3. + 4736./(9.*x) - (176.*x)/3. + (4736.*x2)/9.)*Hm1m1000 + (1528./9. - 3968./(9.*x) + (1528.*x)/9. - (3968.*x2)/9.)*Hm10000 + (64./3. + (64.*x)/3.)*Hm101000 + (128./3. + (128.*x)/3.)*Hm101100 + (2176./3. + (13088.*x)/9.)*H00000 + (-256./3. + (256.*x)/3.)*H10m1m1m10 + (128./3. - (128.*x)/3.)*H10m1m100 + (-64./3. + (64.*x)/3.)*H10m1000 + (-3176./9. - 256./x + (3176.*x)/9. + 256.*x2)*H10000 + (-944./3. + 1408./(9.*x) + (944.*x)/3. - (1408.*x2)/9.)*H11000 + (-32. + 512./(3.*x) + 32.*x - (512.*x2)/3.)*H11100 + (224. + 896./(3.*x) - 224.*x - (896.*x2)/3.)*H11110 + (-1424./3. - (1424.*x)/3.)*H010000 + (-160./3. - (160.*x)/3.)*H011000 + (448./3. + (448.*x)/3.)*H011100 + (448. + 448.*x)*H011110 + (-640. - 1184.*x)*H000000 + (-1904. - 272.*x)*H000m1*zeta2 + (3232./3. + 288.*x)*H00m1m1*zeta2 + (608./3. - (608.*x)/3.)*H0m10m1*zeta2 + (16. - 192./x + 16.*x - 192.*x2)*Hm10m1*zeta2 + (64./3. - (64.*x)/3.)*H100m1*zeta2 + (-640./3. - (640.*x)/3.)*H010m1*zeta2 + (704. - 704.*x)*H0m1m1m1*zeta2 + (1568./3. - 3200./(9.*x) + (1568.*x)/3. - (3200.*x2)/9.)*Hm1m1m1*zeta2 + (-128./3. + (128.*x)/3.)*H10m1m1*zeta2 + (-390784./315. - (54448.*x)/45.)*(zeta2 * zeta2 * zeta2) + H0011*(-2080./9. + 7040./(27.*x) + (3464.*x)/3. - (19928.*x2)/27. + (32./3. - 160.*x)*zeta2) + H0m101*(14768./27. - 64./(9.*(-1. + x)) + 15104./(27.*x) + (63136.*x)/27. + (21184.*x2)/27. + (448./3. - (448.*x)/3.)*zeta2) + Hm1011*(-1712./3. - 1088./(27.*x) - (1712.*x)/3. - (1088.*x2)/27. + (-128./3. - (128.*x)/3.)*zeta2) + Hm1010*(-400./3. - 4960./(27.*x) + (496.*x)/3. + (3104.*x2)/27. + (-128./3. - (128.*x)/3.)*zeta2) + Hm1001*(3416./3. - 1472./(27.*x) + 1992.*x + (21568.*x2)/27. + (-64./3. - (64.*x)/3.)*zeta2) + H1000*(6488./3. - 19328./(27.*x) - (5176.*x)/3. + (7520.*x2)/27. + (32./3. - (32.*x)/3.)*zeta2) + H0m1m10*(-30880./27. - 8704./(27.*x) - (25664.*x)/27. - (16432.*x2)/9. + (-32./3. + (32.*x)/3.)*zeta2) + Hm1000*(-152./9. - 32000./(27.*x) + (6664.*x)/9. - (11552.*x2)/27. + (32./3. + (32.*x)/3.)*zeta2) + H0101*(7240./27. + 4256./(27.*x) + (856.*x)/27. - (2344.*x2)/9. + (32. + 32.*x)*zeta2) + H00m10*(-9904./27. - (24256.*x)/9. - (57712.*x2)/27. - 32./(9.*(1. + x)) + (-2080./3. + (448.*x)/3.)*zeta2) + H0110*(-2824./9. + 1888./(27.*x) + (560.*x)/3. - (27376.*x2)/27. + (160. + 160.*x)*zeta2) + H0001*(-19888./27. + 32./(9.*(-1. + x)) - (44312.*x)/27. + (10376.*x2)/27. + (-2480./3. + (656.*x)/3.)*zeta2) + H0m100*(344./3. - 32./(9.*(-1. + x)) + 9728./(9.*x) + (37360.*x)/9. - (25480.*x2)/27. + (-752./3. + (752.*x)/3.)*zeta2) + H0100*(11900./27. + 6016./(27.*x) - (33316.*x)/27. + (13552.*x2)/9. + (1232./3. + (1232.*x)/3.)*zeta2) + H0000*(-7400./9. + 16./(9.*(-1. + x)) - (53336.*x)/27. + (34496.*x2)/27. + 16./(9.*(1. + x)) + (272./3. + (1648.*x)/3.)*zeta2) + H0010*(-6796./27. + 2560./(9.*x) - (1948.*x)/27. + (3824.*x2)/27. + (1088./3. + (2336.*x)/3.)*zeta2) + Hm1m10*(2272./27. - 23192./(81.*x) + (61864.*x)/27. + (155584.*x2)/81. + (-1520./3. - 2944./(9.*x) - (1520.*x)/3. - (2944.*x2)/9.)*zeta2) + H101*(2900./27. + 12928./(81.*x) - (27800.*x)/27. + (61772.*x2)/81. + (16. + 64./(3.*x) - 16.*x - (64.*x2)/3.)*zeta2) + H110*(1544./9. - 3592./(27.*x) - (15968.*x)/9. + (46864.*x2)/27. + (304. - 128./(3.*x) - 304.*x + (128.*x2)/3.)*zeta2) + (805268./81. - 26512./(9.*x) - (1381468.*x)/81. + (805652.*x2)/81.)*zeta3 + (-4940./3. + 1412.*x)*(zeta3 * zeta3) + H00m1*((-2264./3. - 32./(3.*(-1. + x)) - (1696.*x)/9. + (9152.*x2)/9.)*zeta2 + (-1840./3. - (688.*x)/3.)*zeta3) + Hm101*(59624./27. + 113824./(81.*x) + (73280.*x)/27. + (154792.*x2)/81. + (160./3. - 1024./(9.*x) + (160.*x)/3. - (1024.*x2)/9.)*zeta2 + (-256./3. - (256.*x)/3.)*zeta3) + H10m1*((-1664./9. - 1408./(9.*x) + (1664.*x)/9. + (1408.*x2)/9.)*zeta2 + (128./3. - (128.*x)/3.)*zeta3) + Hm100*(201308./27. + 35732./(9.*x) + (271460.*x)/27. + (59116.*x2)/9. + (1160./9. + 320./x + (1160.*x)/9. + 320.*x2)*zeta2 + (-64./3. - (64.*x)/3.)*zeta3) + H100*(-32524./9. + 26296./(27.*x) + (14948.*x)/3. - (63256.*x2)/27. + (1112./3. + 640./(3.*x) - (1112.*x)/3. - (640.*x2)/3.)*zeta2 + (-64./3. + (64.*x)/3.)*zeta3) + H0m1m1*((2536./3. + 64./(3.*(-1. + x)) + 1984./(9.*x) - (784.*x)/3. - (7168.*x2)/9.)*zeta2 + (-704. + 704.*x)*zeta3) + H0m10*(578672./81. - 59104./(81.*x) - (333680.*x)/81. + (583168.*x2)/81. + (-1936./9. + 256./x - (584.*x)/9. + (6016.*x2)/9.)*zeta2 + (-3872./3. + (3872.*x)/3.)*zeta3) + H000*(42820./9. - (293980.*x)/81. + (84524.*x2)/81. + (10736./9. - 16./(3.*(-1. + x)) - (9800.*x)/9. - (1664.*x2)/3. - 16./(3.*(1. + x)))*zeta2 + (-5632./3. + (4000.*x)/3.)*zeta3) + H010*(-143624./81. + 5504./(9.*x) - (75812.*x)/81. - (29360.*x2)/27. + (-5000./9. + 3328./(9.*x) - (12488.*x)/9. - (1472.*x2)/9. + 64./(3.*(1. + x)))*zeta2 + (4240./3. + (4240.*x)/3.)*zeta3) + H011*(-63236./81. + 51248./(81.*x) - (131744.*x)/81. + (147752.*x2)/81. + (-416./9. + 64./(9.*x) + (1936.*x)/9. + (320.*x2)/3. + 64./(3.*(1. + x)))*zeta2 + (4832./3. + (4832.*x)/3.)*zeta3) + H001*(-67024./81. - 17920./(81.*x) - (417724.*x)/81. - (182044.*x2)/81. + (-272. - 512./(9.*x) - 272.*x + (3200.*x2)/9. + 32./(3.*(1. + x)))*zeta2 + (5072./3. + (5072.*x)/3.)*zeta3) + H11*(-270694./81. + 9512./(27.*x) + (302536.*x)/81. - (20126.*x2)/27. + (1112./9. - 416./(9.*x) + (856.*x)/9. - (1552.*x2)/9.)*zeta2 + (5072./3. + 4352./(9.*x) - (5072.*x)/3. - (4352.*x2)/9.)*zeta3) + Hm1m1*((23024./9. + 26464./(27.*x) + (32168.*x)/9. + (53896.*x2)/27.)*zeta2 + (-1952./3. + 2432./(9.*x) - (1952.*x)/3. + (2432.*x2)/9.)*zeta3) + zeta2*(127364./81. - 796624./(243.*x) - (1278254.*x)/81. + (127226.*x2)/81. + (10048./9. + 16./(3.*(-1. + x)) + 512./(3.*x) + (25936.*x)/9. + 320.*x2 - 80./(3.*(1. + x)))*zeta3) + (18112./27. - 16./(9.*(-1. + x)) - 32992./(9.*x) - (301336.*x)/27. - (117572.*x2)/27. - 28./(3.*(1. + x)))*zeta4 + H00*(-1126396./81. + 20992./(243.*x) + (537922.*x)/81. - (4346590.*x2)/243. + (19888./27. - 16./(3.*(-1. + x)) - (28456.*x)/27. - (10376.*x2)/27. - 16./(9.*(1. + x)))*zeta2 + (18896./9. + 32./(3.*(-1. + x)) + 512./(3.*x) - (15056.*x)/9. + 32./(3.*(1. + x)))*zeta3 + (-5804./3. - (524.*x)/3.)*zeta4) + Hm10*(-2456. + 128./(81.*x2) - 1174912./(243.*x) - (889348.*x)/81. - (3246532.*x2)/243. + (-2848./9. + 2768./(27.*x) - (10120.*x)/9. - (19048.*x2)/27.)*zeta2 + (-3056./9. + 9280./(9.*x) - (3056.*x)/9. + (9280.*x2)/9.)*zeta3 + (-136./3. - (136.*x)/3.)*zeta4) + H10*(-169942./81. + 32600./(243.*x) - (104540.*x)/81. + (790846.*x2)/243. + (-12040./9. + 592./(27.*x) + (7432.*x)/9. + (13232.*x2)/27.)*zeta2 + (1160. + 6208./(9.*x) - 1160.*x - (6208.*x2)/9.)*zeta3 + (16./3. - (16.*x)/3.)*zeta4) + H01*(-127364./81. - 42032./(27.*x) + (388906.*x)/81. - (127226.*x2)/81. + (-840. + 32./(9.*x) + (3992.*x)/9. - (5872.*x2)/9.)*zeta2 + (-8176./9. + 2816./(3.*x) - (34144.*x)/9. - (1856.*x2)/3. + 128./(3.*(1. + x)))*zeta3 + (2336./3. + (2336.*x)/3.)*zeta4) + H0m1*((-30208./27. + 64./(9.*(-1. + x)) - 19456./(27.*x) - (75968.*x)/27. - (45832.*x2)/27.)*zeta2 + (-1904./3. - 64./(3.*(-1. + x)) - 1280./(9.*x) + 488.*x + (4672.*x2)/9.)*zeta3 + (-2508. + 2508.*x)*zeta4) + (6400./9. - 8./(3.*(-1. + x)) - 17504./(9.*x) - (94624.*x)/9. + (14240.*x2)/9. + 24./(1. + x))*zeta5 + H0*(5031356./243. + 2014288./(729.*x) + (806729.*x)/81. + (4233508.*x2)/81. + (-13168./27. - 16./(3.*(-1. + x)) - 1024./(9.*x) - (30056.*x)/27. - (134072.*x2)/27. - 32./(9.*(1. + x)))*zeta3 + zeta2*(67024./81. - 4576./(9.*x) + (84044.*x)/81. + (182044.*x2)/81. + (-2128./3. - (320.*x)/3.)*zeta3) + (14888./9. - 8./(3.*(-1. + x)) - 1504./(9.*x) - (6836.*x)/3. + (3040.*x2)/9. + 68./(3.*(1. + x)))*zeta4 + (-4304. - (4856.*x)/3.)*zeta5) + Hm1*((-15632./9. - 18512./(27.*x) - (21896.*x)/9. - (37304.*x2)/27.)*zeta3 + zeta2*(-19496./9. - 125420./(81.*x) - (14116.*x)/9. - (77000.*x2)/81. + (160./3. + (160.*x)/3.)*zeta3) + (-4286./3. + 13216./(9.*x) - (4286.*x)/3. + (13216.*x2)/9.)*zeta4 + (-48. - 48.*x)*zeta5) + H1*(933148./81. - 1019735./(243.*x) - (841603.*x)/81. + (745100.*x2)/243. + (-8080./9. - 608./(9.*x) - (2720.*x)/9. + (11408.*x2)/9.)*zeta3 + zeta2*(-196./3. - 148./(9.*x) - 116.*x + (1780.*x2)/9. + (-32./3. + (32.*x)/3.)*zeta3) + (9656./9. + 80./x - (9656.*x)/9. - 80.*x2)*zeta4 + (16./3. - (16.*x)/3.)*zeta5))
           + CA * CF * CF * _nf * (2796241./486. - 843892./(243.*x) - (3327115.*x)/162. + (4436444.*x2)/243. + (-3392./9. + (4480.*x)/9. - (1792.*x2)/9.)*H00001 + (1088. - (2176.*x)/3.)*H000001 + (-1152. - 128.*x)*H0000m10 + (-3744. + (2528.*x)/3. + (8192.*x2)/9.)*H000m10 + (1088. + 192.*x)*H000m101 + (-576. - 768.*x - (9088.*x2)/9.)*H00m101 + (1248. - (1184.*x)/3.)*H00m1001 + (-224./3. + 416.*x - 1024.*x2)*H0m1001 + (2176./3. - (2176.*x)/3.)*H0m10001 + (1752. + 8192./(9.*x) + 2264.*x + (12800.*x2)/9.)*Hm1001 + (-256./3. - 7040./(9.*x) - (256.*x)/3. - (7040.*x2)/9.)*Hm10001 + (-27328./9. + 5968./(27.*x) + (25120.*x)/9. + (656.*x2)/27.)*H1001 + (-1696./3. - 2752./(9.*x) + (1696.*x)/3. + (2752.*x2)/9.)*H10001 + (-11024./9. + 2048./(9.*x) - (6272.*x)/9. + (1472.*x2)/3.)*H01001 + (-2048./3. - (2048.*x)/3.)*H010001 + (8912./9. + (12080.*x)/9. + (1600.*x2)/9.)*H00101 + (-2848./3. - 224.*x)*H001001 + (1696./9. + (14080.*x)/9. - (64.*x2)/9.)*H00010 + (10640./9. + (18512.*x)/9. - (448.*x2)/3.)*H00011 + (-192. - (704.*x)/3.)*H000101 + (656. - (1552.*x)/3.)*H000010 + (288. - (32.*x)/3.)*H000011 + 256.*H000m1m10 + (800./3. - 96.*x)*H000m100 - (128.*x*H00m10m10)/3. + (6688./3. - (5696.*x)/3. - (512.*x2)/3.)*H00m1m10 + (896./3. + 128.*x)*H00m1m101 + (-3440. + (2144.*x)/3. - (4928.*x2)/9.)*H00m100 + (2432./3. - 128.*x)*H00m1010 + (448. + (448.*x)/3.)*H00m1011 + (1472./3. - (1472.*x)/3.)*H0m100m10 + (4192./3. - (4480.*x)/3. + (1664.*x2)/9.)*H0m10m10 + (320. - 320.*x)*H0m10m101 + (3008./3. - (3968.*x)/3. - (1280.*x2)/9.)*H0m1m101 + (64. - 64.*x)*H0m1m1001 + (-96. + 224.*x - 768.*x2)*H0m1010 + (-1024./3. - (64.*x)/3. - (4864.*x2)/9.)*H0m1011 + (-64./3. + (64.*x)/3.)*H0m10101 + (1696./3. - (1696.*x)/3.)*H0m10010 + (256. - 256.*x)*H0m10011 + (352./3. - 3712./(9.*x) + (352.*x)/3. - (3712.*x2)/9.)*Hm100m10 + (12784./9. - 9952./(27.*x) + (11824.*x)/9. - (12832.*x2)/27.)*Hm10m10 + (32. - 896./(3.*x) + 32.*x - (896.*x2)/3.)*Hm10m101 + (10144./9. - 5888./(9.*x) + (7072.*x)/9. - (8960.*x2)/9.)*Hm1m101 + (32. - 128./(3.*x) + 32.*x - (128.*x2)/3.)*Hm1m1001 + (1200. + 3520./(9.*x) + (4496.*x)/3. + (6208.*x2)/9.)*Hm1010 + (7472./9. + 2048./(9.*x) + (7472.*x)/9. + (2048.*x2)/9.)*Hm1011 + (-800./3. - 1408./(9.*x) - (800.*x)/3. - (1408.*x2)/9.)*Hm10101 + (-496./3. - 6080./(9.*x) - (496.*x)/3. - (6080.*x2)/9.)*Hm10010 + (-384. - 512./x - 384.*x - 512.*x2)*Hm10011 + (-2560./3. - 1024./(9.*x) + (2560.*x)/3. + (1024.*x2)/9.)*H100m10 + (-14752./9. + 13888./(27.*x) + (20128.*x)/9. - (30016.*x2)/27.)*H10m10 + (448./3. + 1792./(9.*x) - (448.*x)/3. - (1792.*x2)/9.)*H10m101 + (5656./9. + 208./(27.*x) - (1432.*x)/9. - (12880.*x2)/27.)*H1101 + (-416. - 896./(3.*x) + 416.*x + (896.*x2)/3.)*H11001 + (7208./9. + 4096./(27.*x) - (2504.*x)/9. - (18208.*x2)/27.)*H1010 + (80. - 80./(9.*x) - 16.*x - (496.*x2)/9.)*H1011 + (64. + 256./(3.*x) - 64.*x - (256.*x2)/3.)*H10101 + (-464./3. - 128./(9.*x) + (464.*x)/3. + (128.*x2)/9.)*H10010 + (-320./3. + 1024./(9.*x) + (320.*x)/3. - (1024.*x2)/9.)*H10011 + (-2048./3. - (2048.*x)/3.)*H0100m10 + (-2176./3. + (3776.*x)/3. + 256.*x2)*H010m10 + (896./3. + (896.*x)/3.)*H010m101 + (3152./9. - 128./(9.*x) + (7040.*x)/9. + (1088.*x2)/9.)*H01101 + (-576. - 576.*x)*H011001 + (4384./9. - 128./(3.*x) + (8704.*x)/9. + (2048.*x2)/9.)*H01010 + (-112./9. + 896./(9.*x) + (512.*x)/9. - (64.*x2)/9.)*H01011 + (128. + 128.*x)*H010101 + (-352./3. - (352.*x)/3.)*H010010 + (128./3. + (128.*x)/3.)*H010011 + (-640. - 1152.*x)*H0010m10 + (-1568./9. + (3952.*x)/9. + (11008.*x2)/9.)*H00100 + (9920./9. + (17744.*x)/9. + (1408.*x2)/9.)*H00110 + (4544./9. + (9632.*x)/9.)*H00111 + (64. - 64.*x)*H001101 + (-96. - 224.*x)*H001010 + (160./3. + (160.*x)/3.)*H001011 + (-3712./3. - (2048.*x)/3.)*H000100 + (256. - 384.*x)*H000110 + (352. - (416.*x)/3.)*H000111 + (-832./3. + (1088.*x)/3.)*H00m1m1m10 + (32./3. + 160.*x)*H00m1m100 + (4928./3. - 1152.*x)*H00m1000 + (704./3. - (704.*x)/3.)*H0m10m1m10 + (256./3. - (256.*x)/3.)*H0m10m100 + (896./3. - (896.*x)/3.)*H0m1m10m10 + (-3040./3. + (3200.*x)/3. - (896.*x2)/9.)*H0m1m1m10 + (-1024./3. + (1024.*x)/3.)*H0m1m1m101 + (7024./3. - (7232.*x)/3. + (704.*x2)/9.)*H0m1m100 + (-256. + 256.*x)*H0m1m1010 + (-896./3. + (896.*x)/3.)*H0m1m1011 + (-976. + (6416.*x)/3. - (4480.*x2)/3.)*H0m1000 + (-64. + 64.*x)*H0m10100 + (704./3. - (704.*x)/3.)*H0m10110 + (640./3. - (640.*x)/3.)*H0m10111 + (352./3. - 1408./(9.*x) + (352.*x)/3. - (1408.*x2)/9.)*Hm10m1m10 + (-64./3. - 896./(9.*x) - (64.*x)/3. - (896.*x2)/9.)*Hm10m100 + (448./3. - 1792./(9.*x) + (448.*x)/3. - (1792.*x2)/9.)*Hm1m10m10 + (-7264./9. + 352./(27.*x) - (6880.*x)/9. + (1504.*x2)/27.)*Hm1m1m10 + (1024./3. + 5120./(9.*x) + (1024.*x)/3. + (5120.*x2)/9.)*Hm1m1m101 + (24032./9. - 8752./(9.*x) + (23072.*x)/9. - (9712.*x2)/9.)*Hm1m100 + (256./x + 256.*x2)*Hm1m1010 + (-448./3. + 1792./(9.*x) - (448.*x)/3. + (1792.*x2)/9.)*Hm1m1011 + (1000. + 11168./(9.*x) + (4888.*x)/3. + (16832.*x2)/9.)*Hm1000 + (-288. - 128./x - 288.*x - 128.*x2)*Hm10100 + (-416./3. - 2944./(9.*x) - (416.*x)/3. - (2944.*x2)/9.)*Hm10110 + (320./3. - 1280./(9.*x) + (320.*x)/3. - (1280.*x2)/9.)*Hm10111 + (512./3. + 2048./(9.*x) - (512.*x)/3. - (2048.*x2)/9.)*H10m1m10 + (-608./3. - 2432./(9.*x) + (608.*x)/3. + (2432.*x2)/9.)*H10m100 + (-42220./9. + 5408./(9.*x) + (45004.*x)/9. - (8192.*x2)/9.)*H1000 + (-3584./3. + 4096./(9.*x) + (3584.*x)/3. - (4096.*x2)/9.)*H110m10 + (4096./9. + 3008./(9.*x) + (2432.*x)/9. - (9536.*x2)/9.)*H1100 + (984. + 1952./(9.*x) - (712.*x)/3. - (8672.*x2)/9.)*H1110 + (9136./9. + 9664./(27.*x) - (1456.*x)/9. - (32704.*x2)/27.)*H1111 + (-64. - 256./(3.*x) + 64.*x + (256.*x2)/3.)*H11101 + (64./3. + 256./(9.*x) - (64.*x)/3. - (256.*x2)/9.)*H11011 + (80. - 256./(3.*x) - 80.*x + (256.*x2)/3.)*H10100 + (-64./3. - 256./(9.*x) + (64.*x)/3. + (256.*x2)/9.)*H10110 + (128. + 512./(3.*x) - 128.*x - (512.*x2)/3.)*H10111 + (1024./3. + (1024.*x)/3.)*H010m1m10 + (-1216./3. - (1216.*x)/3.)*H010m100 + (-12544./9. + 512./(3.*x) - (7696.*x)/9. + (3968.*x2)/3.)*H01000 + (-1024./3. - (1024.*x)/3.)*H0110m10 + (3104./9. - 256./(9.*x) + (8864.*x)/9. + (2048.*x2)/3.)*H01100 + (2816./3. - 896./(9.*x) + 1632.*x + (3200.*x2)/9.)*H01110 + (7712./9. - 1280./(9.*x) + (13472.*x)/9. + (1280.*x2)/9.)*H01111 + (-128. - 128.*x)*H011101 + (128./3. + (128.*x)/3.)*H011011 + (-32. - 32.*x)*H010100 + (-128./3. - (128.*x)/3.)*H010110 + (256. + 256.*x)*H010111 + (-5264./3. - (400.*x)/3.)*H001000 + (-1664./3. - (2560.*x)/3.)*H001100 + (-32. - 160.*x)*H001110 + (-2432./3. + (2432.*x)/3.)*H0m1m1m1m10 + (-704./3. + (704.*x)/3.)*H0m1m1m100 + (-576. + 576.*x)*H0m1m1000 + (960. - 960.*x)*H0m10000 + (-1216./3. + 4864./(9.*x) - (1216.*x)/3. + (4864.*x2)/9.)*Hm1m1m1m10 + (416./3. + 2944./(9.*x) + (416.*x)/3. + (2944.*x2)/9.)*Hm1m1m100 + (-352. + 1024./(3.*x) - 352.*x + (1024.*x2)/3.)*Hm1m1000 + (416. - 2048./(3.*x) + 416.*x - (2048.*x2)/3.)*Hm10000 + (-3424./3. - (2896.*x)/3.)*H00000 + (-800./3. - 4352./(9.*x) + (800.*x)/3. + (4352.*x2)/9.)*H10000 + (368./3. - 7168./(9.*x) - (368.*x)/3. + (7168.*x2)/9.)*H11000 + (416. + 128./(3.*x) - 416.*x - (128.*x2)/3.)*H11100 + (-192. - 256./x + 192.*x + 256.*x2)*H11110 + (-1984./3. - (1984.*x)/3.)*H010000 + (-2144./3. - (2144.*x)/3.)*H011000 + (320. + 320.*x)*H011100 + (-384. - 384.*x)*H011110 + (640. - (2240.*x)/3.)*H000000 + (-960. - 192.*x)*H000m1*zeta2 + (-1312./3. + (160.*x)/3.)*H00m1m1*zeta2 + (-608./3. + (608.*x)/3.)*H0m10m1*zeta2 + (80./3. + 1984./(9.*x) + (80.*x)/3. + (1984.*x2)/9.)*Hm10m1*zeta2 + (-64. - 256./(3.*x) + 64.*x + (256.*x2)/3.)*H10m1*zeta2 + (-128. - 128.*x)*H010m1*zeta2 + (-64. + 64.*x)*H0m1m1m1*zeta2 + (-544. - 896./(3.*x) - 544.*x - (896.*x2)/3.)*Hm1m1m1*zeta2 + (-2528./15. - (8704.*x)/21.)*(zeta2 * zeta2 * zeta2) + H0010*(72428./27. - (37396.*x)/27. + (47776.*x2)/27. + (1888./3. - (992.*x)/3.)*zeta2) + H0111*(5168./9. + 9728./(27.*x) - (9904.*x)/9. - (13888.*x2)/27. + (-832./3. - (832.*x)/3.)*zeta2) + H0m1m10*(18272./9. + (5392.*x)/3. - (18400.*x2)/27. + (256. - 256.*x)*zeta2) + H0101*(41216./27. + 9152./(27.*x) + (6512.*x)/27. - (2128.*x2)/3. + (-736./3. - (736.*x)/3.)*zeta2) + H0m101*(4832./9. + (9376.*x)/9. + (11008.*x2)/9. + (-448./3. + (448.*x)/3.)*zeta2) + H0001*(75032./27. - (45352.*x)/27. + (28336.*x2)/9. + (320. + (704.*x)/3.)*zeta2) + H0011*(33752./9. - (488.*x)/3. + 528.*x2 + (224./3. + (736.*x)/3.)*zeta2) + H0110*(71224./27. + 12608./(27.*x) + (9880.*x)/27. - (5920.*x2)/27. + (256. + 256.*x)*zeta2) + H0100*(-14128./27. + 5632./(27.*x) + (63344.*x)/27. - 1216.*x2 + (1760./3. + (1760.*x)/3.)*zeta2) + H0000*(14824./9. - (128.*x)/3. + (30656.*x2)/9. + (-1088. + (1792.*x)/3.)*zeta2) + H0m100*(-26528./9. + (824.*x)/3. + (15856.*x2)/9. + (-2464./3. + (2464.*x)/3.)*zeta2) + H00m10*(-38512./9. + (18224.*x)/9. + (736.*x2)/3. + (-1568. + (2848.*x)/3.)*zeta2) + H100*(48712./27. + 41144./(81.*x) - (32560.*x)/27. - (89600.*x2)/81. + (592./3. + 4096./(9.*x) - (592.*x)/3. - (4096.*x2)/9.)*zeta2) + H110*(35000./27. + 33856./(27.*x) - (17720.*x)/27. - (51136.*x2)/27. + (-256. + 1280./(3.*x) + 256.*x - (1280.*x2)/3.)*zeta2) + H010*(-59644./81. - 34160./(81.*x) - (76012.*x)/81. - (379232.*x2)/81. + (14048./9. - 2048./(9.*x) + (18656.*x)/9. - (2432.*x2)/9.)*zeta2) + H101*(13880./9. + 46576./(81.*x) - (15512.*x)/9. - (31888.*x2)/81. + (-368./3. - 1472./(9.*x) + (368.*x)/3. + (1472.*x2)/9.)*zeta2) + Hm1m10*(68528./27. + 17056./(27.*x) + (83360.*x)/27. + (31888.*x2)/27. + (640. + 512./(3.*x) + 640.*x + (512.*x2)/3.)*zeta2) + H111*(-17908./27. + 48464./(81.*x) + (33460.*x)/27. - (95120.*x2)/81. + (-416./3. - 1664./(9.*x) + (416.*x)/3. + (1664.*x2)/9.)*zeta2) + Hm101*(-9968./3. - 12944./(27.*x) - (22736.*x)/9. + (8560.*x2)/27. + (544./3. + 2432./(9.*x) + (544.*x)/3. + (2432.*x2)/9.)*zeta2) + Hm100*(-30544./3. - 8632./(9.*x) - (30808.*x)/3. - (9424.*x2)/9. + (-848./3. + 5696./(9.*x) - (848.*x)/3. + (5696.*x2)/9.)*zeta2) + (-25832./3. + 57520./(81.*x) + (45232.*x)/27. - (431848.*x2)/81.)*zeta3 + (3760./3. - 336.*x)*(zeta3 * zeta3) + H011*(283100./81. - 48368./(81.*x) + (56192.*x)/81. - (238288.*x2)/81. + (1408./9. + 128./(9.*x) - (2240.*x)/9. - (640.*x2)/9.)*zeta2 + (-3200./3. - (3200.*x)/3.)*zeta3) + H0m10*(-25280./3. - (12704.*x)/9. - (49168.*x2)/27. + (1232./3. - 1792.*x + (11200.*x2)/9.)*zeta2 + (928. - 928.*x)*zeta3) + H001*(-354724./81. + (150128.*x)/81. - (442016.*x2)/81. + (1120./9. - (3536.*x)/9. - (2368.*x2)/9.)*zeta2 + (2368./3. - 832.*x)*zeta3) + H000*(-234836./27. + (278696.*x)/27. - (45904.*x2)/9. + (3392./9. + (3104.*x)/9. + (1792.*x2)/9.)*zeta2 + (1216. - (1280.*x)/3.)*zeta3) + H0m1m1*((-4528./3. + 1856.*x + (832.*x2)/9.)*zeta2 + (704./3. - (704.*x)/3.)*zeta3) + H00m1*((5072./3. - (544.*x)/3. + (8320.*x2)/9.)*zeta2 + (416./3. - 160.*x)*zeta3) + Hm10*(-119008./27. - 448./(81.*x2) + 31448./(27.*x) - (242296.*x)/81. + (7760.*x2)/3. + (-5584./3. - 36496./(27.*x) - (8176.*x)/3. - (59824.*x2)/27.)*zeta2 + (304. - 2176./(3.*x) + 304.*x - (2176.*x2)/3.)*zeta3) + H10*(435856./81. - 56488./(27.*x) - (469048.*x)/81. + (67552.*x2)/27. + (26344./9. + 1984./(9.*x) - (20968.*x)/9. - (7360.*x2)/9.)*zeta2 + (-768. + 512./x + 768.*x - 512.*x2)*zeta3) + H11*(770252./81. - 127660./(81.*x) - (820616.*x)/81. + (178024.*x2)/81. + (-2024./9. - 32./(27.*x) - (2008.*x)/9. + (12128.*x2)/27.)*zeta2 + (-6976./3. + 4352./(9.*x) + (6976.*x)/3. - (4352.*x2)/9.)*zeta3) + Hm1m1*((-4592./3. + 17840./(27.*x) - 1168.*x + (27632.*x2)/27.)*zeta2 + (1504./3. + 896./(9.*x) + (1504.*x)/3. + (896.*x2)/9.)*zeta3) + zeta2*(-268060./81. + 78736./(243.*x) + (518000.*x)/81. - (1420936.*x2)/243. + (-20192./9. - 4480./(9.*x) - (19232.*x)/9. + (11264.*x2)/9.)*zeta3) + (128258./27. + 7280./(9.*x) - (102124.*x)/27. + (6712.*x2)/3.)*zeta4 + H0m1*((4304./9. - (1288.*x)/9. - (42224.*x2)/27.)*zeta2 + (3952./3. - (4016.*x)/3. + (512.*x2)/3.)*zeta3 + (2616. - 2616.*x)*zeta4) + H01*(268060./81. + 204296./(243.*x) - (253432.*x)/27. + (1420936.*x2)/243. + (-13808./27. - 9152./(27.*x) - (30776.*x)/27. + (9952.*x2)/27.)*zeta2 + (25088./9. - 4480./(9.*x) + (55088.*x)/9. - (4544.*x2)/9.)*zeta3 + (208. + 208.*x)*zeta4) + H00*(75632./27. - (285536.*x)/81. + (1683616.*x2)/243. + (-75032./27. + (100024.*x)/27. - (28336.*x2)/9.)*zeta2 + (-22240./9. + (26048.*x)/9. - (5440.*x2)/9.)*zeta3 + (1088. + 1488.*x)*zeta4) + Hm1*((123976./27. + 21472./(27.*x) + (109888.*x)/27. + (7384.*x2)/27.)*zeta2 + (6760./9. - 15920./(27.*x) + (4840.*x)/9. - (21680.*x2)/27.)*zeta3 + (652. - 6544./(3.*x) + 652.*x - (6544.*x2)/3.)*zeta4) + H1*(-672082./81. + 950582./(243.*x) + (178388.*x)/27. - (539828.*x2)/243. + (-7376./27. - 72160./(81.*x) + (4856.*x)/27. + (79720.*x2)/81.)*zeta2 + (43736./9. + 4448./(9.*x) - (26264.*x)/9. - (21920.*x2)/9.)*zeta3 + (-1144. + 2912./(3.*x) + 1144.*x - (2912.*x2)/3.)*zeta4) + (6152./9. + 12544./(9.*x) + (72176.*x)/9. - (3104.*x2)/3.)*zeta5 + H0*(-89129./9. - 40616./(81.*x) - (23635.*x)/81. - (3029300.*x2)/243. + (-16528./27. + 2432./(9.*x) - (39856.*x)/27. + (79568.*x2)/27.)*zeta3 + zeta2*(354724./81. - (264464.*x)/81. + (442016.*x2)/81. + (-3712./3. - (2240.*x)/3.)*zeta3) + (-5312./9. + 128./x + (45376.*x)/9. - (496.*x2)/9.)*zeta4 + (5776./3. + (752.*x)/3.)*zeta5))
           + CF * CF * CF * _nf * (-31649./162. + 34312./(27.*x) + (65585.*x)/162. - (39968.*x2)/27. + (48. + (1616.*x)/3. + (20224.*x2)/9.)*H00001 + (-4192./3. - (4192.*x)/3.)*H000001 + (1792. - 256.*x)*H0000m10 + (2816. - (1792.*x)/3. - 2048.*x2)*H000m10 + (128. - 128.*x)*H000m101 + (512. + 512.*x)*H00m101 + (1216. - 1216.*x)*H0m101 + (2464. + 32./(3.*x) + 2464.*x + (32.*x2)/3.)*Hm101 + (9872./9. + 13408./(27.*x) - (5648.*x)/9. - (26080.*x2)/27.)*H1001 + (96. + 128./x - 96.*x - 128.*x2)*H10001 + (3200./3. + (4192.*x)/3. + (640.*x2)/3.)*H01001 + (192. + 192.*x)*H010001 + (-1216./3. + 512.*x + (2560.*x2)/3.)*H00101 + (64./3. - (704.*x)/3.)*H001001 + (-384. + 352.*x + (17152.*x2)/9.)*H00010 + (-848. + 176.*x + (13568.*x2)/9.)*H00011 + (-3200./3. - (3200.*x)/3.)*H000101 + (-4960./3. - (4960.*x)/3.)*H000010 + (-5600./3. - (5600.*x)/3.)*H000011 + (-1152. + 384.*x)*H000m1m10 + (4480./3. - 512.*x)*H000m100 + (-1408./3. + (640.*x)/3.)*H00m10m10 + (-4864./3. + (2816.*x)/3. + (5120.*x2)/9.)*H00m1m10 + (2560. - 256.*x - (11776.*x2)/9.)*H00m100 + (-256. + 256.*x)*H0m100m10 + (-512. + (256.*x)/3. + (2560.*x2)/9.)*H0m10m10 + (49280./9. + (2432.*x)/3. + (6944.*x2)/9.)*H0m100 + (-128. + 512./(3.*x) - 128.*x + (512.*x2)/3.)*Hm100m10 + (-11072./9. - 2240./(9.*x) - (14144.*x)/9. - (5312.*x2)/9.)*Hm10m10 + (72992./9. + 6896./(27.*x) + (84304.*x)/9. + (40832.*x2)/27.)*Hm100 + (128. + 512./(3.*x) - 128.*x - (512.*x2)/3.)*H100m10 + (10048./9. - 1408./(3.*x) - (15424.*x)/9. + (3200.*x2)/3.)*H10m10 + (-1376./9. + 1120./(9.*x) - (736.*x)/9. + (992.*x2)/9.)*H1101 + (256./3. + 1024./(9.*x) - (256.*x)/3. - (1024.*x2)/9.)*H11001 + (-5456./9. + 3712./(9.*x) + (7184.*x)/9. - (5440.*x2)/9.)*H1010 + (-544./9. + 4448./(27.*x) + (352.*x)/9. - (3872.*x2)/27.)*H1011 + (-128. - 512./(3.*x) + 128.*x + (512.*x2)/3.)*H10101 + (-448./3. - 1792./(9.*x) + (448.*x)/3. + (1792.*x2)/9.)*H10010 + (-96. - 128./x + 96.*x + 128.*x2)*H10011 + (256. + 256.*x)*H0100m10 + (896./3. - 384.*x - (5120.*x2)/9.)*H010m10 + (640./3. + (512.*x)/3. + (1408.*x2)/9.)*H01101 + (512./3. + (512.*x)/3.)*H011001 + (1024./3. + (2944.*x)/3. + (6016.*x2)/9.)*H01010 + (992./3. + (1216.*x)/3. + (1792.*x2)/9.)*H01011 + (-256. - 256.*x)*H010101 + (-896./3. - (896.*x)/3.)*H010010 + (-192. - 192.*x)*H010011 + (1792./3. + (1792.*x)/3.)*H0010m10 + (736./3. + 736.*x + (4352.*x2)/9.)*H00100 + (-448. + (224.*x)/3. + (8192.*x2)/9.)*H00110 + (80. + (400.*x)/3. + (2432.*x2)/9.)*H00111 + (-192. - 192.*x)*H001101 + (-704. - 704.*x)*H001010 + (-320./3. - (320.*x)/3.)*H001011 + (-1312./3. - (2336.*x)/3.)*H000100 + (-1216. - 1216.*x)*H000110 + (-1120./3. - (1120.*x)/3.)*H000111 + (-2816./3. + (1280.*x)/3.)*H00m1m100 + (448. - 64.*x)*H00m1000 + (-512./3. + (512.*x)/3.)*H0m10m1m10 + (-256./3. + (256.*x)/3.)*H0m10m100 + (-256./3. + (256.*x)/3.)*H0m1m10m10 + (-64. + (64.*x)/3. + (512.*x2)/9.)*H0m1m1m10 + (-1056. + (544.*x)/3. + (1792.*x2)/3.)*H0m1m100 + (2528./3. - 480.*x - (2048.*x2)/9.)*H0m1000 + (-256./3. + (256.*x)/3.)*H0m10100 + (-256./3. + 1024./(9.*x) - (256.*x)/3. + (1024.*x2)/9.)*Hm10m1m10 + (-128./3. + 512./(9.*x) - (128.*x)/3. + (512.*x2)/9.)*Hm10m100 + (-128./3. + 512./(9.*x) - (128.*x)/3. + (512.*x2)/9.)*Hm1m10m10 + (-832./9. + 64./x - (1216.*x)/9. + (64.*x2)/3.)*Hm1m1m10 + (-7520./3. - 4192./(9.*x) - (9632.*x)/3. - (10528.*x2)/9.)*Hm1m100 + (13984./9. + 64./(9.*x) + (16096.*x)/9. + (2176.*x2)/9.)*Hm1000 + (-128./3. + 512./(9.*x) - (128.*x)/3. + (512.*x2)/9.)*Hm10100 + (512./3. + 2048./(9.*x) - (512.*x)/3. - (2048.*x2)/9.)*H10m100 + (14456./9. + 2624./(9.*x) - (12728.*x)/9. - (4352.*x2)/9.)*H1000 + (-256./3. - 1024./(9.*x) + (256.*x)/3. + (1024.*x2)/9.)*H110m10 + (-8000./9. + 4544./(27.*x) + (8000.*x)/9. - (4544.*x2)/27.)*H1100 + (-848./3. + 1408./(27.*x) - (304.*x)/3. + (8960.*x2)/27.)*H1110 + (-480. - 1280./(9.*x) + (160.*x)/3. + (5120.*x2)/9.)*H1111 + (-352./3. - 1408./(9.*x) + (352.*x)/3. + (1408.*x2)/9.)*H11101 + (-736./3. - 2944./(9.*x) + (736.*x)/3. + (2944.*x2)/9.)*H11010 + (-416./3. - 1664./(9.*x) + (416.*x)/3. + (1664.*x2)/9.)*H11011 + (-416./3. - 1664./(9.*x) + (416.*x)/3. + (1664.*x2)/9.)*H10100 + (-544./3. - 2176./(9.*x) + (544.*x)/3. + (2176.*x2)/9.)*H10110 + (-608./3. - 2432./(9.*x) + (608.*x)/3. + (2432.*x2)/9.)*H10111 + (1024./3. + (1024.*x)/3.)*H010m100 + (3136./3. + (3232.*x)/3. - (256.*x2)/9.)*H01000 + (-512./3. - (512.*x)/3.)*H0110m10 + (-96. + (320.*x)/3. + 256.*x2)*H01100 + (-64. - 224.*x + (256.*x2)/9.)*H01110 + (-1280./3. - 640.*x)*H01111 + (-704./3. - (704.*x)/3.)*H011101 + (-1472./3. - (1472.*x)/3.)*H011010 + (-832./3. - (832.*x)/3.)*H011011 + (-832./3. - (832.*x)/3.)*H010100 + (-1088./3. - (1088.*x)/3.)*H010110 + (-1216./3. - (1216.*x)/3.)*H010111 + (224. - 160.*x)*H001000 + (-1024./3. - (256.*x)/3.)*H001100 + (-640./3. - (640.*x)/3.)*H001110 + (-640./3. - (640.*x)/3.)*H001111 + (256./3. - (256.*x)/3.)*H0m1m1m1m10 + (-128. + 128.*x)*H0m1m1m100 + (-256./3. + (256.*x)/3.)*H0m1m1000 + (-256./3. + (256.*x)/3.)*H0m10000 + (128./3. - 512./(9.*x) + (128.*x)/3. - (512.*x2)/9.)*Hm1m1m1m10 + (-64. + 256./(3.*x) - 64.*x + (256.*x2)/3.)*Hm1m1m100 + (-128./3. + 512./(9.*x) - (128.*x)/3. + (512.*x2)/9.)*Hm1m1000 + (-128./3. + 512./(9.*x) - (128.*x)/3. + (512.*x2)/9.)*Hm10000 + (1024./3. + (3296.*x)/3. + (13952.*x2)/9.)*H00000 + (224./3. + 896./(9.*x) - (224.*x)/3. - (896.*x2)/9.)*H10000 + (448./3. + 1792./(9.*x) - (448.*x)/3. - (1792.*x2)/9.)*H11000 + (-544./3. - 2176./(9.*x) + (544.*x)/3. + (2176.*x2)/9.)*H11100 + (-32. - 128./(3.*x) + 32.*x + (128.*x2)/3.)*H11110 + (448./3. + (448.*x)/3.)*H010000 + (896./3. + (896.*x)/3.)*H011000 + (-1088./3. - (1088.*x)/3.)*H011100 + (-64. - 64.*x)*H011110 + (-480. + (224.*x)/3.)*H000000 + (-704. + 320.*x)*H000m1*zeta2 + (-3968./3. - (128.*x)/3. + (2560.*x2)/9.)*H00m1*zeta2 + (-256./3. + (256.*x)/3.)*H0m10m1*zeta2 + (-128./3. + 512./(9.*x) - (128.*x)/3. + (512.*x2)/9.)*Hm10m1*zeta2 + (128./3. - (128.*x)/3.)*H0m1m1m1*zeta2 + (64./3. - 256./(9.*x) + (64.*x)/3. - (256.*x2)/9.)*Hm1m1m1*zeta2 + (36752./105. + (18224.*x)/35.)*(zeta2 * zeta2 * zeta2) + H0110*(-24272./9. - (1504.*x)/9. + (2816.*x2)/27. + (-640./3. - (640.*x)/3.)*zeta2) + H0100*(-1816./3. + (2408.*x)/9. - (7616.*x2)/27. + (-192. - 192.*x)*zeta2) + H00m10*(5760. - (1600.*x)/3. + (12352.*x2)/9. + (64. - 192.*x)*zeta2) + H0m1m10*(-27712./9. - (11200.*x)/9. - (2240.*x2)/9. + (128./3. - (128.*x)/3.)*zeta2) + H0011*(-12616./3. - (2432.*x)/3. - (16160.*x2)/27. + (192. + 192.*x)*zeta2) + H0111*(-4504./9. + (1768.*x)/9. + (5120.*x2)/9. + (832./3. + (832.*x)/3.)*zeta2) + H0101*(-2208. + (496.*x)/3. - (352.*x2)/3. + (1024./3. + (1024.*x)/3.)*zeta2) + H0010*(-31640./9. + (2120.*x)/9. - (9536.*x2)/9. + (128./3. + (1280.*x)/3.)*zeta2) + H0001*(-10376./3. - (2272.*x)/3. - (44512.*x2)/27. + (1472./3. + (2624.*x)/3.)*zeta2) + H0000*(-13864./9. - (3656.*x)/3. - (1408.*x2)/9. + (4192./3. + (3424.*x)/3.)*zeta2) + H101*(-17416./9. - 15152./(27.*x) + (24968.*x)/9. - (7504.*x2)/27. + (512./3. + 2048./(9.*x) - (512.*x)/3. - (2048.*x2)/9.)*zeta2) + H111*(-1220./3. - 2144./(9.*x) + (4364.*x)/9. + 160.*x2 + (416./3. + 1664./(9.*x) - (416.*x)/3. - (1664.*x2)/9.)*zeta2) + Hm1m10*(-15392./9. + 12416./(27.*x) - (24128.*x)/9. - (13792.*x2)/27. + (64./3. - 256./(9.*x) + (64.*x)/3. - (256.*x2)/9.)*zeta2) + H100*(-32552./27. - 5584./(27.*x) + (39704.*x)/27. - (1568.*x2)/27. + (-96. - 128./x + 96.*x + 128.*x2)*zeta2) + H110*(-54664./27. - 21776./(27.*x) + (68872.*x)/27. + (7568.*x2)/27. + (-320./3. - 1280./(9.*x) + (320.*x)/3. + (1280.*x2)/9.)*zeta2) + (34184./9. - 7040./(27.*x) + 8000.*x + (10720.*x2)/27.)*zeta3 + (-2192./3. - (2960.*x)/3.)*(zeta3 * zeta3) + H010*(-7976./9. + (42136.*x)/9. + (18832.*x2)/27. + (-3520./3. - 1632.*x - (3200.*x2)/9.)*zeta2 + (-640. - 640.*x)*zeta3) + H001*(-4228./27. + (89656.*x)/27. + (4912.*x2)/9. + (-1216./3. - (2944.*x)/3. - (5120.*x2)/9.)*zeta2 + (-2240./3. - (1856.*x)/3.)*zeta3) + H011*(-89228./27. + (41648.*x)/27. + (25696.*x2)/27. + (-544./3. - 160.*x - (1664.*x2)/9.)*zeta2 + (-448. - 448.*x)*zeta3) + H0m10*(61568./9. + (29024.*x)/9. + (27616.*x2)/27. + (-320./3. + (704.*x)/3. - (1280.*x2)/9.)*zeta2 + (640./3. - (640.*x)/3.)*zeta3) + H0m1m1*((-32. + (32.*x)/3. + (256.*x2)/9.)*zeta2 + (-128./3. + (128.*x)/3.)*zeta3) + H000*(12844./9. - 5860.*x - (43808.*x2)/27. + (-48. - 1136.*x - (20224.*x2)/9.)*zeta2 + (1984./3. + (448.*x)/3.)*zeta3) + Hm10*(131200./27. + 128./(27.*x2) - 2480./(3.*x) + (48464.*x)/9. - (2752.*x2)/9. + (-512./9. + 992./(9.*x) + (640.*x)/9. + (2144.*x2)/9.)*zeta2 + (320./3. - 1280./(9.*x) + (320.*x)/3. - (1280.*x2)/9.)*zeta3) + zeta2*(23516./9. - 2480./(3.*x) + (3952.*x)/27. + (124192.*x2)/81. + (1344. + 3584./(9.*x) + (5312.*x)/3. + (128.*x2)/9.)*zeta3) + Hm1m1*((-416./9. + 32./x - (608.*x)/9. + (32.*x2)/3.)*zeta2 + (-64./3. + 256./(9.*x) - (64.*x)/3. + (256.*x2)/9.)*zeta3) + H11*(-155332./27. + 65680./(81.*x) + (167828.*x)/27. - (103168.*x2)/81. + (1792./9. - 832./(9.*x) + (128.*x)/9. - (1088.*x2)/9.)*zeta2 + (-224. - 896./(3.*x) + 224.*x + (896.*x2)/3.)*zeta3) + H10*(-68740./27. + 60776./(81.*x) + (11068.*x)/3. - (153392.*x2)/81. + (-10384./9. - 16384./(27.*x) + (5008.*x)/9. + (32512.*x2)/27.)*zeta2 + (-320. - 1280./(3.*x) + 320.*x + (1280.*x2)/3.)*zeta3) + (-38606./9. + 4064./(9.*x) - (7036.*x)/9. + (21280.*x2)/27.)*zeta4 + H00*(-1054./27. - (121162.*x)/27. - (194576.*x2)/81. + (10376./3. + 224.*x + (44512.*x2)/27.)*zeta2 + (1056. - (2848.*x)/3. - (11776.*x2)/9.)*zeta3 + (-6520./3. - (11096.*x)/3.)*zeta4) + H01*(-23516./9. + (141440.*x)/27. - (124192.*x2)/81. + (6016./9. + (4112.*x)/9. - (64.*x2)/9.)*zeta2 + (-3392./3. - (4288.*x)/3. + 128.*x2)*zeta3 + (-3968./3. - (3968.*x)/3.)*zeta4) + H0m1*((-24800./9. + (5344.*x)/9. - (1120.*x2)/9.)*zeta2 + (32. - (32.*x)/3. - (256.*x2)/9.)*zeta3 + (-128. + 128.*x)*zeta4) + Hm1*((-29872./9. + 5920./(27.*x) - (34240.*x)/9. - (7184.*x2)/27.)*zeta2 + (416./9. - 32./x + (608.*x)/9. - (32.*x2)/3.)*zeta3 + (-64. + 256./(3.*x) - 64.*x + (256.*x2)/3.)*zeta4) + H1*(-224098./81. + 512./(27.*x) + (384250.*x)/81. - (53896.*x2)/27. + (1080. + 8944./(27.*x) - (12904.*x)/9. + (608.*x2)/27.)*zeta2 + (-4112./3. - 4864./(9.*x) + (784.*x)/3. + (14848.*x2)/9.)*zeta3 + (-1984./3. - 7936./(9.*x) + (1984.*x)/3. + (7936.*x2)/9.)*zeta4) + (-2704./3. - 1792./(3.*x) - (16880.*x)/3. - (5632.*x2)/9.)*zeta5 + H0*(236149./81. - 128./(27.*x) + (260405.*x)/81. - (29752.*x2)/27. + (23360./9. - (400.*x)/9. + (4384.*x2)/3.)*zeta3 + zeta2*(4228./27. - (2584.*x)/27. - (4912.*x2)/9. + (704./3. - (320.*x)/3.)*zeta3) + (676. - (1676.*x)/3. + (3904.*x2)/3.)*zeta4 + (896./3. + (1792.*x)/3.)*zeta5))
           + d4FFonNC * _nf * ((768. + 2048.*x2)*H00001 - 1536.*H000001 + (-1024. + 1536.*x)*H0000m10 + (-768.*x + (4096.*x2)/3. + 512./(1. + x))*H000m10 + (6144. - 3072.*x)*H000m101 + (6656./3. + (10240.*x)/3. - (16384.*x2)/3.)*H00m101 + (11776. + 1536.*x)*H00m1001 + (1280. - 2304.*x - (32768.*x2)/3.)*H0m1001 + (2048. - 2048.*x)*H0m10001 + (-1024. - 8192./(3.*x) - 1024.*x - (8192.*x2)/3.)*Hm10001 + (4480./3. - (4480.*x)/3.)*H1001 + (3712./3. + 2048./(3.*x) - (3712.*x)/3. - (2048.*x2)/3.)*H10001 + (1408. + 2688.*x + (4096.*x2)/3. + 1024./(1. + x))*H01001 + (2304. + 2304.*x)*H010001 + (256. + 256.*x)*H001001 + (256. + 768.*x + (4096.*x2)/3. - 512./(1. + x))*H00010 + (512. + 1536.*x + (8192.*x2)/3. - 1024./(1. + x))*H00011 + (-1536. - 1536.*x)*H000010 + (-3072. - 3072.*x)*H000011 + (-4608. - 1536.*x)*H000m1m10 + (5376. - 768.*x)*H000m100 + (-1024. + 1024.*x)*H00m10m10 + (-8960./3. + 1024./(-1. + x) + (12544.*x)/3. + (8192.*x2)/3.)*H00m1m10 + (-17408. + 3072.*x)*H00m1m101 + (7808./3. - 512./(-1. + x) - 384.*x - 4096.*x2)*H00m100 + (3072. + 3072.*x)*H00m1010 + (6144. + 6144.*x)*H00m1011 + (-3072. + 3072.*x)*H0m100m10 + (-512. + 1024./(-1. + x) + 1536.*x)*H0m10m10 + (-10240. + 10240.*x)*H0m10m101 + (-1536. - 4608.*x + 16384.*x2)*H0m1m101 + (-10240. + 10240.*x)*H0m1m1001 + (512. - 4608.*x - (8192.*x2)/3.)*H0m1010 + (1024. - 9216.*x - (16384.*x2)/3.)*H0m1011 + (-1024. - 1024.*x)*Hm1000m10 + (-1024./3. + 2048./x - (1024.*x)/3. + 2048.*x2)*Hm100m10 + (-2048. - 2048.*x)*Hm10m10 + (-3072. + 8192./x - 3072.*x + 8192.*x2)*Hm10m101 + (-37376. - 37376.*x)*Hm1m101 + (1024. + 32768./(3.*x) + 1024.*x + (32768.*x2)/3.)*Hm1m1001 + (-2048. - 2048.*x)*Hm101001 + (-2048. - 4096./(3.*x) - 2048.*x - (4096.*x2)/3.)*Hm10010 + (-4096. - 8192./(3.*x) - 4096.*x - (8192.*x2)/3.)*Hm10011 + (1024. + 1024.*x)*Hm100010 + (2048. + 2048.*x)*Hm100011 + (-256. - 10240./(3.*x) + 256.*x + (10240.*x2)/3.)*H100m10 + (-78848./3. + (78848.*x)/3.)*H10m10 + (1024./3. - 8192./(3.*x) - (1024.*x)/3. + (8192.*x2)/3.)*H10m101 + (-256. - 4096./(3.*x) + 256.*x + (4096.*x2)/3.)*H11001 + (1536. - 1536.*x)*H10010 + (3072. - 3072.*x)*H10011 + (-3584. - 3584.*x)*H0100m10 + (-4352. + 2304.*x + (28672.*x2)/3. + 1024./(1. + x))*H010m10 + (-4096. - 4096.*x)*H010m101 + (-1536. - 1536.*x)*H011001 + (1024. + 1024.*x)*H010010 + (2048. + 2048.*x)*H010011 + (-11776. + 512.*x)*H0010m10 + (-384. + 384.*x - (2048.*x2)/3. + 512./(1. + x))*H00100 + (768. + 768.*x)*H000100 + (2048. - 2048.*x)*H00m1m1m10 + (-9728. + 2560.*x)*H00m1m100 + (6400. - 256.*x)*H00m1000 + (-5120. + 5120.*x)*H0m10m100 + (1024. - 2048./(-1. + x) - 3072.*x)*H0m1m1m10 + (20480. - 20480.*x)*H0m1m1m101 + (-1280. + 1024./(-1. + x) - 768.*x + 8192.*x2)*H0m1m100 + (1920. - 512./(-1. + x) - 1152.*x - (14336.*x2)/3.)*H0m1000 + (-1536. + 4096./x - 1536.*x + 4096.*x2)*Hm10m100 + (4096. + 4096.*x)*Hm1m1m10 + (6144. - 16384./x + 6144.*x - 16384.*x2)*Hm1m1m101 + (-20736. - 20736.*x)*Hm1m100 + (4096. + 8192./(3.*x) + 4096.*x + (8192.*x2)/3.)*Hm1m1010 + (8192. + 16384./(3.*x) + 8192.*x + (16384.*x2)/3.)*Hm1m1011 + (-2048. - 2048.*x)*Hm1010m10 + (-1024. - 1024.*x)*Hm100100 + (-2048. + 2048.*x)*H100m1m10 + (1024. - 1024.*x)*H100m100 + (-2048. + 2048.*x)*H10m10m10 + (-5120. - 8192./(3.*x) + 5120.*x + (8192.*x2)/3.)*H10m1m10 + (8192./3. - (8192.*x)/3.)*H10m100 + (-5632. - 28672./(3.*x) + 5632.*x + (28672.*x2)/3.)*H110m10 + (3200./3. - (3200.*x)/3.)*H1100 + (-1408. + 2048./(3.*x) + 1408.*x - (2048.*x2)/3.)*H10100 + (-6144. - 6144.*x)*H010m1m10 + (1024. + 1024.*x)*H010m100 + (1920. + 1152.*x - (14336.*x2)/3. + 512./(1. + x))*H01000 + (-13312. - 13312.*x)*H0110m10 + (-1920. + 1920.*x - (4096.*x2)/3. + 1024./(1. + x))*H01100 + (-256. - 256.*x)*H010100 + (6400. + 256.*x)*H001000 + (768. + 768.*x)*H001100 + (10240. - 10240.*x)*H0m1m1m100 + (-5632. + 5632.*x)*H0m1m1000 + (2816. - 2816.*x)*H0m10000 + (3072. - 8192./x + 3072.*x - 8192.*x2)*Hm1m1m100 + (-1280. + 14336./(3.*x) - 1280.*x + (14336.*x2)/3.)*Hm1m1000 + (1664./3. - 2048./x + (1664.*x)/3. - 2048.*x2)*Hm10000 + (-1024. - 1024.*x)*Hm101000 + (-2048. - 2048.*x)*Hm101100 + (4096. - 4096.*x)*H10m1m1m10 + (-2048. + 2048.*x)*H10m1m100 + (1024. - 1024.*x)*H10m1000 + (1664./3. + 2048./x - (1664.*x)/3. - 2048.*x2)*H10000 + (1280. + 14336./(3.*x) - 1280.*x - (14336.*x2)/3.)*H11000 + (-2816. + 4096./(3.*x) + 2816.*x - (4096.*x2)/3.)*H11100 + (2816. + 2816.*x)*H010000 + (5632. + 5632.*x)*H011000 + (-512. - 512.*x)*H011100 + (-8448. + 2304.*x)*H000m1*zeta2 + (18432. - 4096.*x)*H00m1m1*zeta2 + (10240. - 10240.*x)*H0m10m1*zeta2 + (3072. - 8192./x + 3072.*x - 8192.*x2)*Hm10m1*zeta2 + (-1024. + 1024.*x)*H100m1*zeta2 + (1024. + 1024.*x)*H010m1*zeta2 + (-20480. + 20480.*x)*H0m1m1m1*zeta2 + (-6144. + 16384./x - 6144.*x + 16384.*x2)*Hm1m1m1*zeta2 + (2048. - 2048.*x)*H10m1m1*zeta2 + (-2560. - 10240./(3.*x) + 2560.*x + (10240.*x2)/3.)*H110*zeta2 + (-5120. - 5120.*x)*H0110*zeta2 + (-384128./105. - (391808.*x)/105.)*(zeta2 * zeta2 * zeta2) + H0m1m10*(-41728./3. + (29440.*x)/3. + (16896. - 16896.*x)*zeta2) + H0100*(7936./3. + (4736.*x)/3. + (-5632. - 5632.*x)*zeta2) + H0m101*(18176. - 512./(3.*(-1. + x)) + (57088.*x)/3. + (3072. - 3072.*x)*zeta2) + H00m10*(-7936./3. + (35072.*x)/3. - 256./(3.*(1. + x)) + (-18176. - 1280.*x)*zeta2) + H0011*(-20992./3. - (17920.*x)/3. + (-1024. - 1024.*x)*zeta2) + H0010*(-10496./3. - (8960.*x)/3. + (-6656. - 512.*x)*zeta2) + Hm1000*(43264./3. + (43264.*x)/3. + (-512. - 512.*x)*zeta2) + H1000*(43264./3. - (43264.*x)/3. + (-512. + 512.*x)*zeta2) + H0001*(-14336./3. + 256./(3.*(-1. + x)) - (18560.*x)/3. + (-2304. + 768.*x)*zeta2) + Hm1001*(75520./3. + (75520.*x)/3. + (1024. + 1024.*x)*zeta2) + H0000*(128./(3.*(-1. + x)) - 8704.*x + 128./(3.*(1. + x)) + (1536. + 1536.*x)*zeta2) + Hm1010*(19456./3. + (19456.*x)/3. + (2048. + 2048.*x)*zeta2) + Hm1011*(38912./3. + (38912.*x)/3. + (2048. + 2048.*x)*zeta2) + H0m100*(48128./3. - 256./(3.*(-1. + x)) + 4608.*x + (-5376. + 5376.*x)*zeta2) + Hm1m10*(-84992./3. - (84992.*x)/3. + (1792. - 47104./(3.*x) + 1792.*x - (47104.*x2)/3.)*zeta2) + H000*(-38912.*x + (-768. + 256./(-1. + x) - 768.*x - 2048.*x2 + 256./(1. + x))*zeta2) + (3904./3. + 97088.*x)*zeta3 - 2560.*x*(zeta3 * zeta3) + H0m1m1*((2048. - 1024./(-1. + x) + 3072.*x - 16384.*x2)*zeta2 + (15360. - 15360.*x)*zeta3) + H011*(-45440./3. - (45440.*x)/3. + (-512. - 1536.*x - 1024./(1. + x))*zeta2 + (-12288. - 12288.*x)*zeta3) + H010*(-22720./3. - (22720.*x)/3. + (-3840. - 2304.*x + (10240.*x2)/3. - 1024./(1. + x))*zeta2 + (-7168. - 7168.*x)*zeta3) + H100*(16448./3. - (16448.*x)/3. + (-1536. - 10240./(3.*x) + 1536.*x + (10240.*x2)/3.)*zeta2 + (1024. - 1024.*x)*zeta3) + H001*(-12800. - (116864.*x)/3. + (-4480./3. - (6272.*x)/3. + (4096.*x2)/3. - 512./(1. + x))*zeta2 + (-15616. - 768.*x)*zeta3) + H00m1*((-3712. + 512./(-1. + x) - (3968.*x)/3. + (20480.*x2)/3.)*zeta2 + (-17152. + 256.*x)*zeta3) + Hm100*(97408./3. + (97408.*x)/3. + (2176./3. + 16384./(3.*x) + (2176.*x)/3. + (16384.*x2)/3.)*zeta2 + (1024. + 1024.*x)*zeta3) + H10m1*((-8704./3. + 4096./(3.*x) + (8704.*x)/3. - (4096.*x2)/3.)*zeta2 + (-2048. + 2048.*x)*zeta3) + Hm101*(36608. + 36608.*x + (2560. - 4096./(3.*x) + 2560.*x - (4096.*x2)/3.)*zeta2 + (4096. + 4096.*x)*zeta3) + H0m10*(-18560./3. + (103552.*x)/3. + (-3712. + 1920.*x + (47104.*x2)/3.)*zeta2 + (-6656. + 6656.*x)*zeta3) + Hm1m1*((39424. + 39424.*x)*zeta2 + (512. - 45056./(3.*x) + 512.*x - (45056.*x2)/3.)*zeta3) + H11*(-97792./3. + (97792.*x)/3. + (-2048. + 2048.*x)*zeta2 + (-1024. - 34816./(3.*x) + 1024.*x + (34816.*x2)/3.)*zeta3) + zeta2*(94528./3. - (44864.*x)/3. + (-3328. - 256./(-1. + x) - 2048./x + 11008.*x + 12288.*x2 + 1280./(1. + x))*zeta3) + (-59744./3. - 128./(3.*(-1. + x)) + (37472.*x)/3. - 224./(1. + x))*zeta4 + H00*(-1344.*x + (14336./3. - 128./(-1. + x) + (53632.*x)/3. - 128./(3.*(1. + x)))*zeta2 + (-512./(-1. + x) - 3072.*x - 512./(1. + x))*zeta3 + (-7680. - 5120.*x)*zeta4) + H01*(-94528./3. + 1088.*x + (-20864./3. - (14720.*x)/3.)*zeta2 + (-3968. - 4992.*x + (34816.*x2)/3. - 2048./(1. + x))*zeta3 + (-4992. - 4992.*x)*zeta4) + H10*(-48896./3. + (48896.*x)/3. + (-46976./3. + (46976.*x)/3.)*zeta2 + (768. - 19456./(3.*x) - 768.*x + (19456.*x2)/3.)*zeta3 + (-256. + 256.*x)*zeta4) + Hm10*(-41600./3. - (41600.*x)/3. + (-118016./3. - (118016.*x)/3.)*zeta2 + (2816./3. + 19456./(3.*x) + (2816.*x)/3. + (19456.*x2)/3.)*zeta3 + (2176. + 2176.*x)*zeta4) + H0m1*((-75392./3. + 512./(3.*(-1. + x)) - (42368.*x)/3.)*zeta2 + (-2176. + 1024./(-1. + x) + 2688.*x + (45056.*x2)/3.)*zeta3 + (-6720. + 6720.*x)*zeta4) + (-4480./3. + 128./(-1. + x) - 6592.*x - (2560.*x2)/3. - 1152./(1. + x))*zeta5 + H0*((188288.*x)/3. + (-128./3. - 128./(-1. + x) + (68608.*x)/3. - 256./(3.*(1. + x)))*zeta3 + zeta2*(12800. + 73472.*x + (-12288. - 6144.*x)*zeta3) + (1216. + 128./(-1. + x) + (7232.*x)/3. + 7680.*x2 - 1088./(1. + x))*zeta4 - 640.*x*zeta5) + H1*(-188288./3. + (188288.*x)/3. + (-104192./3. + (104192.*x)/3.)*zeta3 + zeta2*(-42496./3. + (42496.*x)/3. + (512. - 512.*x)*zeta3) + (12352./3. - 22016./(3.*x) - (12352.*x)/3. + (22016.*x2)/3.)*zeta4 + (-256. + 256.*x)*zeta5) + Hm1*((-109696./3. - (109696.*x)/3.)*zeta3 + zeta2*(-152320./3. - (152320.*x)/3. + (-2560. - 2560.*x)*zeta3) + (-7456. - 1024./(3.*x) - 7456.*x - (1024.*x2)/3.)*zeta4 + (2304. + 2304.*x)*zeta5))
           + CA * CF * nf2 * (-35746./729. + 1451678./(2187.*x) + (1343200.*x)/729. - (5374040.*x2)/2187. + (-704./27. - (1000.*x)/27. + (128.*x2)/9.)*H0001 + (608./9. - (416.*x)/9.)*H00001 + (1856./9. + 64.*x)*H000m10 + (-1568./27. - (176.*x)/3. - 128.*x2)*H00m10 + (320./3. - (64.*x)/3.)*H00m101 + (1504./27. + (608.*x)/27. - (1792.*x2)/27.)*H0m101 + (352./9. - (352.*x)/9.)*H0m1001 + (6496./27. + 10624./(81.*x) + (9184.*x)/27. + (18688.*x2)/81.)*Hm101 + (-16./9. - 1088./(27.*x) - (16.*x)/9. - (1088.*x2)/27.)*Hm1001 + (-1424./27. + 4832./(81.*x) + (3008.*x)/27. - (9584.*x2)/81.)*H101 + (-80./3. - 320./(9.*x) + (80.*x)/3. + (320.*x2)/9.)*H1001 + (176./27. + 256./(27.*x) + (512.*x)/27. + (64.*x2)/9.)*H0101 + (-160./3. - (160.*x)/3.)*H01001 + (-56./27. + (1072.*x)/27. + (128.*x2)/27.)*H0010 + (800./9. + (704.*x)/9. + (256.*x2)/27.)*H0011 + (-64./9. + (448.*x)/9.)*H00101 + (80./9. - (368.*x)/9.)*H00010 + (-512./9. + (128.*x)/9.)*H00011 + (-512./3. + (256.*x)/3.)*H00m1m10 + (928./9. + (32.*x)/3.)*H00m100 + (64./3. - (64.*x)/3.)*H0m10m10 + (-6464./27. + (2816.*x)/27. + (2560.*x2)/27.)*H0m1m10 + (640./9. - (640.*x)/9.)*H0m1m101 + (-368./9. + 256./(27.*x) + (1136.*x)/9. - (2176.*x2)/27.)*H0m100 + (64./9. - (64.*x)/9.)*H0m1010 + (-320./9. + (320.*x)/9.)*H0m1011 + (32./3. - 128./(9.*x) + (32.*x)/3. - (128.*x2)/9.)*Hm10m10 + (-1024./3. - 5504./(81.*x) - (4480.*x)/9. - (18176.*x2)/81.)*Hm1m10 + (704./9. - 512./(27.*x) + (704.*x)/9. - (512.*x2)/27.)*Hm1m101 + (848./3. + 12032./(81.*x) + (3184.*x)/9. + (17792.*x2)/81.)*Hm100 + (-160./9. - 512./(27.*x) - (160.*x)/9. - (512.*x2)/27.)*Hm1010 + (-928./9. - 896./(27.*x) - (928.*x)/9. - (896.*x2)/27.)*Hm1011 + (704./9. + 512./(27.*x) - (704.*x)/9. - (512.*x2)/27.)*H10m10 + (11576./27. + 64./(27.*x) - (12728.*x)/27. + (1088.*x2)/27.)*H100 + (1360./27. - 1312./(27.*x) - (1408.*x)/27. + (1360.*x2)/27.)*H110 + (-2944./27. - 6560./(81.*x) + (1024.*x)/27. + (12320.*x2)/81.)*H111 + (80./3. + 320./(9.*x) - (80.*x)/3. - (320.*x2)/9.)*H1101 + (128./9. + 512./(27.*x) - (128.*x)/9. - (512.*x2)/27.)*H1010 + (32./9. + 128./(27.*x) - (32.*x)/9. - (128.*x2)/27.)*H1011 + (640./9. + (640.*x)/9.)*H010m10 + (7768./27. - 256./(27.*x) + (6328.*x)/27. - (1408.*x2)/27.)*H0100 + (-1040./9. - (1280.*x)/9. - (704.*x2)/27.)*H0110 + (-1664./9. + 1408./(27.*x) - (896.*x)/3. - (1408.*x2)/27.)*H0111 + (160./3. + (160.*x)/3.)*H01101 + (256./9. + (256.*x)/9.)*H01010 + (64./9. + (64.*x)/9.)*H01011 + (1168./9. + (272.*x)/9.)*H00100 + (64./3. - (320.*x)/9.)*H00110 + (832./9. + (640.*x)/9.)*H00111 + (-1408./9. + (1408.*x)/9.)*H0m1m1m10 + (-128./3. + (128.*x)/3.)*H0m1m100 + (-32. + 32.*x)*H0m1000 + (-704./9. + 2816./(27.*x) - (704.*x)/9. + (2816.*x2)/27.)*Hm1m1m10 + (128./(3.*x) + (128.*x2)/3.)*Hm1m100 + (-16./3. + 256./(9.*x) - (16.*x)/3. + (256.*x2)/9.)*Hm1000 + (-288. + (8816.*x)/27.)*H0000 + (176./9. + 1280./(27.*x) - (176.*x)/9. - (1280.*x2)/27.)*H1000 + (-48. - 128./(3.*x) + 48.*x + (128.*x2)/3.)*H1100 + (464./9. + 1856./(27.*x) - (464.*x)/9. - (1856.*x2)/27.)*H1110 + (352./9. + 1408./(27.*x) - (352.*x)/9. - (1408.*x2)/27.)*H1111 + (544./9. + (544.*x)/9.)*H01000 + (-224./3. - (224.*x)/3.)*H01100 + (928./9. + (928.*x)/9.)*H01110 + (704./9. + (704.*x)/9.)*H01111 + (448.*x*H00000)/ 9. + (-192. + 64.*x)*H00m1*zeta2 + (-448./3. + (448.*x)/3.)*H0m1m1*zeta2 + (-352./3. + 640./(9.*x) - (352.*x)/3. + (640.*x2)/9.)*Hm1m1*zeta2 + H001*(-17792./81. - (23480.*x)/81. + (8848.*x2)/81. + (-704./9. - (832.*x)/9.)*zeta2) + H0m10*(64000./81. - 2944./(81.*x) - (44080.*x)/81. + (40960.*x2)/81. + (64./9. - (64.*x)/9.)*zeta2) + H011*(46256./81. + 1280./(81.*x) + (42128.*x)/81. - (1952.*x2)/27. + (224./9. + (224.*x)/9.)*zeta2) + H010*(10856./81. + 1280./(81.*x) - (7288.*x)/81. - (1936.*x2)/81. + (896./9. + (896.*x)/9.)*zeta2) + H000*(6592./27. - (24968.*x)/81. - (64.*x2)/81. + (-608./9. + (992.*x)/9.)*zeta2) + H10*(2176./81. + 8372./(243.*x) - (17212.*x)/81. + (36736.*x2)/243. + (640./9. + 1408./(27.*x) - (640.*x)/9. - (1408.*x2)/27.)*zeta2) + H11*(19952./27. + 35488./(243.*x) - (3040.*x)/3. + (31184.*x2)/243. + (112./9. + 448./(27.*x) - (112.*x)/9. - (448.*x2)/27.)*zeta2) + Hm10*(52792./81. - 64./(81.*x2) - 65240./(243.*x) + (7264.*x)/27. - (158048.*x2)/243. + (416./9. + 640./(27.*x) + (416.*x)/9. + (640.*x2)/27.)*zeta2) + (-18752./81. - 320./(9.*x) + (4144.*x)/81. + (18992.*x2)/27.)*zeta3 + zeta2*(106528./81. - 1928./(9.*x) + (119020.*x)/81. + (83440.*x2)/243. + (-736./9. - (1888.*x)/9.)*zeta3) + H0m1*((-4736./27. + (800.*x)/27. + (1024.*x2)/9.)*zeta2 + (416./3. - (416.*x)/3.)*zeta3) + H01*(-106528./81. - 13184./(243.*x) - (97228.*x)/81. - (83440.*x2)/243. + (-1136./9. - 256./(27.*x) - (640.*x)/9. + (1088.*x2)/27.)*zeta2 + (2752./9. + (2752.*x)/9.)*zeta3) + H00*(-27608./81. - (87872.*x)/81. - (8096.*x2)/9. + (704./27. - (584.*x)/27. - (128.*x2)/9.)*zeta2 + (736./9. + (3872.*x)/9.)*zeta3) + H1*(-206332./243. - 323510./(729.*x) + (135406.*x)/243. + (536288.*x2)/729. + (-3184./27. - 2080./(81.*x) + (3712.*x)/27. + (496.*x2)/81.)*zeta2 + (2048./9. + 4160./(27.*x) - (2048.*x)/9. - (4160.*x2)/27.)*zeta3) + Hm1*((-11104./27. - 13376./(81.*x) - (15904.*x)/27. - (27776.*x2)/81.)*zeta2 + (144. - 128./(3.*x) + 144.*x - (128.*x2)/3.)*zeta3) + (-9328./27. + 4384./(27.*x) - (24458.*x)/27. - (7120.*x2)/27.)*zeta4 + H0*(111484./81. + 93376./(729.*x) + (431590.*x)/243. + (206624.*x2)/81. + (17792./81. - 2944./(81.*x) - (20600.*x)/81. - (8848.*x2)/81.)*zeta2 + (-19136./27. + 128./(3.*x) - (24544.*x)/27. - (704.*x2)/3.)*zeta3 + (2848./9. + (2512.*x)/9.)*zeta4) + (32. + (7360.*x)/9.)*zeta5)
           + CF * CF * nf2 * (66451./81. - 4127560./(2187.*x) - (477697.*x)/243. + (6632656.*x2)/2187. + (11680./27. + (11584.*x)/27. + (2816.*x2)/27.)*H0001 + (224./9. + (224.*x)/9.)*H00001 + (-896./3. - 128.*x)*H000m10 + (-896./3. + 128.*x + (2048.*x2)/27.)*H00m10 + (-1120. + 5888./(81.*x) + (1952.*x)/3. - (21760.*x2)/81.)*H0m10 + (-896. + 2944./(9.*x) - (1984.*x)/3. + (5056.*x2)/9.)*Hm10 + (-1264./9. + 4928./(81.*x) + (2288.*x)/9. - (14144.*x2)/81.)*H101 + (64./9. + 256./(27.*x) - (64.*x)/9. - (256.*x2)/27.)*H1001 + (-896./27. + (3136.*x)/27. + (2944.*x2)/27.)*H0101 + (128./9. + (128.*x)/9.)*H01001 + (5728./27. + (7648.*x)/27. + (3200.*x2)/27.)*H0010 + (-352./3. + (640.*x)/9. + (5248.*x2)/27.)*H0011 + (-1088./9. - (1088.*x)/9.)*H00101 + (-640./9. - (640.*x)/9.)*H00010 + (-2144./9. - (2144.*x)/9.)*H00011 + (-256./3. - (256.*x)/3.)*H00m100 + (-256./3. - 512./(27.*x) + (256.*x)/3. + (512.*x2)/27.)*H0m100 + (-1024./3. - 5632./(81.*x) - (1024.*x)/3. - (5632.*x2)/81.)*Hm100 + (-3232./9. + 1792./(81.*x) + 416.*x - (6400.*x2)/81.)*H100 + (-2288./27. + 8896./(81.*x) + (6128.*x)/27. - (20416.*x2)/81.)*H110 + (3640./27. + 3008./(27.*x) - (1720.*x)/27. - (4928.*x2)/27.)*H111 + (32./9. + 128./(27.*x) - (32.*x)/9. - (128.*x2)/27.)*H1101 + (-32./9. - 128./(27.*x) + (32.*x)/9. + (128.*x2)/27.)*H1010 + (224./9. + 896./(27.*x) - (224.*x)/9. - (896.*x2)/27.)*H1011 + (-5216./27. + 256./(27.*x) - (2912.*x)/27. + (2048.*x2)/27.)*H0100 + (1856./27. + (6656.*x)/27. + 128.*x2)*H0110 + (736./3. + 320.*x + (1408.*x2)/27.)*H0111 + (64./9. + (64.*x)/9.)*H01101 + (-64./9. - (64.*x)/9.)*H01010 + (448./9. + (448.*x)/9.)*H01011 + (-1216./9. - (448.*x)/9.)*H00100 + (-1088./9. - (1088.*x)/9.)*H00110 + (-32./9. - (32.*x)/9.)*H00111 + (15232./9. - (5344.*x)/9. + (1024.*x2)/9.)*H0000 + (-256./9. - 1024./(27.*x) + (256.*x)/9. + (1024.*x2)/27.)*H1000 + (128./9. + 512./(27.*x) - (128.*x)/9. - (512.*x2)/27.)*H1100 + (-32./3. - 128./(9.*x) + (32.*x)/3. + (128.*x2)/9.)*H1110 + (-352./9. - 1408./(27.*x) + (352.*x)/9. + (1408.*x2)/27.)*H1111 + (-512./9. - (512.*x)/9.)*H01000 + (256./9. + (256.*x)/9.)*H01100 + (-64./3. - (64.*x)/3.)*H01110 + (-704./9. - (704.*x)/9.)*H01111 + (256. - 64.*x)*H00000 + (320. + 320.*x)*H000000 + H000*(2008./3. + (6008.*x)/27. - (8192.*x2)/9. + (-224./9. - (1376.*x)/9.)*zeta2) + H010*(-14048./81. - (15920.*x)/81. - (29632.*x2)/81. + (-128./9. - (128.*x)/9.)*zeta2) + H011*(-62168./81. - (24104.*x)/81. - (6976.*x2)/27. + (-64./9. - (64.*x)/9.)*zeta2) + H001*(5416./81. + (1336.*x)/81. - (32576.*x2)/81. + (1088./9. + (1088.*x)/9.)*zeta2) + H11*(-49120./81. - 47536./(243.*x) + (62320.*x)/81. + (7936.*x2)/243. + (-32./9. - 128./(27.*x) + (32.*x)/9. + (128.*x2)/27.)*zeta2) + H10*(-872./81. - 15280./(243.*x) - (5992.*x)/81. + (35872.*x2)/243. + (-64./9. - 256./(27.*x) + (64.*x)/9. + (256.*x2)/27.)*zeta2) + (-1472./9. + 1792./(9.*x) + 384.*x - (17024.*x2)/27.)*zeta3 + H00*(210400./81. + (145024.*x)/81. + (279712.*x2)/243. + (-11680./27. - (8128.*x)/27. - (2816.*x2)/27.)*zeta2 + (-1280./9. - (2432.*x)/9.)*zeta3) + zeta2*(-75008./81. + 2944./(9.*x) - (43240.*x)/27. - (32320.*x2)/243. + (-1024./9. - (1024.*x)/9.)*zeta3) + H01*(75008./81. + (25384.*x)/27. + (32320.*x2)/243. + (896./27. - (3136.*x)/27. - (2944.*x2)/27.)*zeta2 + (-320./9. - (320.*x)/9.)*zeta3) + H1*(170236./243. + 38984./(243.*x) - (139252.*x)/243. - (69968.*x2)/243. + (1264./9. - 4928./(81.*x) - (2288.*x)/9. + (14144.*x2)/81.)*zeta2 + (-160./9. - 640./(27.*x) + (160.*x)/9. + (640.*x2)/27.)*zeta3) + (-1208./27. - 256./(3.*x) + (29968.*x)/27. + (4768.*x2)/9.)*zeta4 + H0*(-315578./243. - 210176./(729.*x) - (780682.*x)/243. - (1771376.*x2)/729. + (-5416./81. + 5888./(81.*x) + (51368.*x)/81. + (32576.*x2)/81.)*zeta2 + (4768./27. - 256./(9.*x) + (20896.*x)/27. + (1408.*x2)/27.)*zeta3 + (-7672./9. - (5944.*x)/9.)*zeta4) + (-3488./9. - (2336.*x)/9.)*zeta5)
           + CF * nf3 * (-320./27. + 64./(27.*x) + (1216.*x)/81. - (448.*x2)/81. + (3008./81. + 128./(81.*x) - (5312.*x)/81. + (2176.*x2)/81.)*H1 + (3136./81. + (64.*x)/81. - (2432.*x2)/81.)*H01 + (928./27. + (928.*x)/27.)*H001 + (64./9. + (64.*x)/9.)*H0001 + (-320./9. + (448.*x)/9. - (128.*x2)/9.)*H11 + (-832./27. - (448.*x)/27. + (256.*x2)/27.)*H011 + (-128./9. - (128.*x)/9.)*H0011 + (-464./27. - (464.*x)/27.)*H000 + (64./9. + 256./(27.*x) - (64.*x)/9. - (256.*x2)/27.)*H111 + (128./9. + (128.*x)/9.)*H0111 + (-32./9. - (32.*x)/9.)*H0000 + (-3136./81. - (64.*x)/81. + (2432.*x2)/81.)*zeta2 + H00*(-2336./81. - (2336.*x)/81. + (-64./9. - (64.*x)/9.)*zeta2) + (-128./9. - 128./(9.*x) - (64.*x)/9. + (128.*x2)/27.)*zeta3 + H0*(-1888./81. - (352.*x)/81. + (2048.*x2)/81. + (-928./27. - (928.*x)/27.)*zeta2 + (-128./9. - (128.*x)/9.)*zeta3) + (-160./9. - (160.*x)/9.)*zeta4);
  }

  // //_________________________________________________________________________________
  // P3qg::P3qg(int const& nf, double const& rho):
  //   Expression(),
  //   _nf(nf),
  //   _rho(rho)
  // {
  //   // Moments for the known exact small-x contribution (Vogt)
  //   const std::vector<double> N{-0.32821791 - _rho * 0.9999999999999999, -0.0079068 - _rho * 0.11111111111076043,
  //                               0.00668085 - _rho * 0.04000000000013782, 0.0112976 - _rho * 0.02040816};

  //   // Matrix
  //   const std::vector<std::vector<double>>  inv_A
  //   {
  //     {1.50859345e1, -1.73502577e2, 3.81181701e2, -2.25021001e2},
  //     {1.39350535e1, -2.33166358e2, 5.53133581e2, -3.37644014e2},
  //     {3.92339377, -8.52278788e1, 2.57493287e2, -1.79628628e2},
  //     {-1.15513419e-2, 2.74882781e-1, -9.19800075e-1, 7.20490480e-1}
  //   };

  //   // Matrix multiplication of inv_A and N
  //   _C.resize(N.size(), 0.);
  //   for (int i = 0; i < (int) N.size(); i++)
  //     for (int j = 0; j < (int) N.size(); j++)
  //       _C[i] += inv_A[i][j] * N[j];
  // }
  // double P3qg::Regular(double const& x) const
  // {
  //   const double dl  = log(x);
  //   const double dl2 = dl * dl;
  //   const double dlm = log(1 - x);
  //   return _nf * ( _C[0] * dl2 + _C[1] * dl + _C[2] * pow(x, 2) + _C[3] * pow(dlm, 4) - _rho * dl / x
  //                  + pow(CA, 3) * ( 82. / 81. + 2 * zeta3 ) * dl2 / x / 6 / pow(M_PI, 4) ) * pow(FourPi, 4);
  // }

  //_________________________________________________________________________________
  aP3qg::aP3qg(int const& nf, int const& imod):
    Expression(),
    _nf(nf),
    _imod(imod)
  {
  }
  double aP3qg::Regular(double const& y) const
  {
    const int nf      = _nf;
    const int nf2     = _nf * _nf;
    const int nf3     = _nf * nf2;
    const double ym   = 1 / y;
    const double y1   = 1 - y;
    const double dl   = log(y);
    const double dl2  = dl * dl;
    const double dl3  = dl * dl2;
    const double dl4  = dl * dl3;
    const double dl5  = dl * dl4;
    const double dl6  = dl * dl5;
    const double dl1  = log(1 - y);
    const double dl12 = dl1 * dl1;
    const double dl13 = dl1 * dl12;
    const double dl14 = dl1 * dl13;
    const double dl15 = dl1 * dl14;

    // Known large-x coefficients
    const double x1l5cff =   1.8518519e0 * nf - 4.1152263e-1 * nf2;
    const double x1l4cff =   3.5687794e1 * nf - 3.5116598e0 * nf2 - 8.2304527e-2 * nf3;
    const double y1l5cff =   2.8806584e0 * nf + 8.2304527e-1 * nf2;
    const double y1l4cff = - 4.0511391e1 * nf + 5.5418381e0 * nf2 + 1.6460905e-1 * nf3;

    // Known small-x coefficients
    const double bfkl1   =   3.9357613e3 * nf;
    const double x0l6cff = - 1.9588477e1 * nf + 2.7654321e0 * nf2;
    const double x0l5cff =   2.1573663e1 * nf + 1.7244444e1 * nf2;
    const double x0l4cff = - 2.8667643e3 * nf + 3.0122403e2 * nf2 + 4.1316872e0 * nf3 ;

    // The resulting part of the function
    const double p3qg01 =
      + bfkl1 * ym * dl2
      + x0l6cff * dl6
      + x0l5cff * dl5
      + x0l4cff * dl4
      + x1l4cff * dl14
      + x1l5cff * dl15
      + y1l4cff * y1 * dl14
      + y1l5cff * y1 * dl15;

    // The selected approximations for nf = 3,...,6
    double p3qgapp1 = 0;
    double p3qgapp2 = 0;
    if (nf == 3)
      {
        p3qgapp1 = p3qg01
                   + 187500. * ym * dl
                   + 826060. * ym * y1
                   - 150474.
                   + 226254. * y * (2.-y)
                   + 577733. * dl
                   - 180747. * dl2
                   + 95411. * dl3
                   +  119.8 * dl13
                   + 7156.3 * dl12
                   + 45790. * dl1
                   - 95682. * dl * dl1;
        p3qgapp2  = p3qg01
                    + 135000. * ym * dl
                    + 484742. * ym * y1
                    - 11627.
                    - 187478. * y * (2.-y)
                    + 413512. * dl
                    - 82500. * dl2
                    + 29987. * dl3
                    -  850.1 * dl13
                    - 11425. * dl12
                    - 75323. * dl1
                    + 282836. * dl * dl1;
      }
    else if (nf == 4)
      {
        p3qgapp1 = p3qg01
                   + 250000. * ym * dl
                   + 1089180. * ym * y1
                   - 241088.
                   + 342902. * y * (2.-y)
                   + 720081. * dl
                   - 247071. * dl2
                   + 126405. * dl3
                   +  272.4 * dl13
                   + 10911. * dl12
                   + 60563. * dl1
                   - 161448. * dl * dl1;
        p3qgapp2  = p3qg01
                    + 180000. * ym * dl
                    + 634090. * ym * y1
                    - 55958.
                    - 208744. * y * (2.-y)
                    + 501120. * dl
                    - 116073. * dl2
                    + 39173. * dl3
                    - 1020.8 * dl13
                    - 13864. * dl12
                    - 100922. * dl1
                    + 343243. * dl * dl1;
      }
    else if (nf == 5)
      {
        p3qgapp1 = p3qg01
                   + 312500. * ym * dl
                   + 1345700. * ym * y1
                   - 350466.
                   + 480028. * y * (2.-y)
                   + 837903. * dl
                   - 315928. * dl2
                   + 157086. * dl3
                   +  472.7 * dl13
                   + 15415. * dl12
                   + 75644. * dl1
                   - 244869. * dl * dl1;
        p3qgapp2  = p3qg01
                    + 225000. * ym * dl
                    + 776837. * ym * y1
                    - 119054.
                    - 209530. * y * (2.-y)
                    + 564202. * dl
                    - 152181. * dl2
                    + 48046. * dl3
                    - 1143.8 * dl13
                    - 15553. * dl12
                    - 126212. * dl1
                    + 385995. * dl * dl1;
      }
    else if (nf == 6)
      {
        p3qgapp1 = p3qg01
                   + 375000. * ym * dl
                   + 1595330. * ym * y1
                   - 477729.
                   + 637552. * y * (2.-y)
                   + 931556. * dl
                   - 387017. * dl2
                   + 187509. * dl3
                   +  715.5 * dl13
                   + 20710. * dl12
                   + 91373. * dl1
                   - 346374. * dl * dl1;
        p3qgapp2  = p3qg01
                    + 270000. * ym * dl
                    + 912695. * ym * y1
                    - 200034.
                    - 189918. * y * (2.-y)
                    + 603114. * dl
                    - 190521. * dl2
                    + 56661. * dl3
                    - 1224.3 * dl13
                    - 16453. * dl12
                    - 150856. * dl1
                    + 410661. * dl * dl1;
      }
    else
      throw std::runtime_error(error("aP3qg::Regular", "nf out of range."));

    // We return one of the two error-band representatives or their average
    if (_imod == 1)
      return p3qgapp1;
    else if (_imod == 2)
      return p3qgapp2;
    else
      return 0.5 * ( p3qgapp1 + p3qgapp2 );
  }

  //_________________________________________________________________________________
  pP3qg::pP3qg(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double pP3qg::Regular(double const& x) const
  {
    const double nf2      = _nf * _nf;
    const double nf3      = _nf * nf2;
    const double d4FAonNA = 15. / 16.;
    const double d4FFonNA = 5. / 96.;
    const double zeta32   = zeta3 * zeta3;
    const double x2       = x * x;
    const double x3       = x * x2;
    const double x4       = x * x3;
    const double x5       = x * x4;
    const double x6       = x * x5;
    const double x7       = x * x6;
    const double x8       = x * x7;
    const double omx      = 1 - x;
    const double omx2     = omx * omx;
    const double omx3     = omx * omx2;
    const double dl       = log(x);
    const double dl2      = dl * dl;
    const double dl3      = dl * dl2;
    const double dl4      = dl * dl3;
    const double dl5      = dl * dl4;
    const double dl6      = dl * dl5;
    const double dlm      = log(omx);
    const double dlm2     = dlm * dlm;
    const double dlm3     = dlm * dlm2;
    const double dlm4     = dlm * dlm3;
    const double dlm5     = dlm * dlm4;

    // The numerical coefficients parameterise the remainder after
    // subtracting the exact small- and large-x contributions up to
    // next-to-leading power, also included below.
    return CA * CA * CA * _nf * (-37.126244219 - 5889.50243256*x4 + 1500.440682629*x5 - 510.844011405*x6 + 127.707794197*x7 - 21.01343854*x8 + omx3*(-7746.738200606*dlm + 1771.753057951*dlm2) + omx2*(-8020.224102929*dlm - 1603.475531151*dlm2 - 539.134145334*dlm3) + omx*(-962.865535196*dlm - 484.413779691*dlm2 + 128.775377451*dlm3 + 11.310054163*dlm4 - 1.628651309*dlm5) + x3*(34936.27347088 - 14103.510641047*dl + 2385.34084636*dl2) + x2*(-33815.347559107 - 22484.038488224*dl - 9183.241264227*dl2 - 686.439919825*dl3) + x*(13969.379749192 + 9142.177178578*dl + 4063.314377709*dl2 + 648.361839975*dl3 + 32.356485901*dl4 - 11.487337521*dl5 - 5.511010481*dl6) + 22./27.*dlm5 + (293./27. - 80.*zeta2/9.)*dlm4 + (2252./243. + 88.*zeta2/27. - 152.*zeta3/3.)*dlm3 + (-67352./243. + 5668.*zeta2/27. + 316.*zeta3/9. + 314.*zeta4/3.)*dlm2 + (3118./81. + 7408.*zeta2/27. + 8080.*zeta3/9. - 32.*zeta2*zeta3/3. - 3464.*zeta4/9. - 232.*zeta5)*dlm - 2759749./243. + 47375893./(2187.*x) + 1301768.*dl/243. + 227792.*dl/(81.*x) - 681376.*dl2/243. + 10496.*dl2/(243.*x) + 53794.*dl3/243. - 8555.*dl4/81. + 52.*dl5/45. - 8.*dl6/9. + (506404./81. - 29360./(9.*x) - 26948.*dl/27. - 256.*dl/(3.*x) + 2636.*dl2/9. + 256.*dl2/(3.*x) - 2752.*dl3/9.)*zeta3 - 3592.*zeta32/3. + zeta2*(535894./243. - 96256./(27.*x) + 122680.*dl/81. - 4576.*dl/(9.*x) + 1066.*dl2/9. + 1952.*dl3/27. - 2.*dl4 + (-26288./9. + 1792./(9.*x) - 5344.*dl/3.)*zeta3) + (-15061./27. - 11008./(3.*x) - 2338.*dl/3. - 1504.*dl/(9.*x) - 3920.*dl2/3.)*zeta4 + (-15740./9. - 5152./(3.*x) - 12280.*dl/3.)*zeta5 - 39169.*zeta6/6. + 189266./243. + 89150.*zeta2/243. - 51308.*zeta3/81. - 2036.*zeta2*zeta3/9. + 372.*zeta32 - 5138.*zeta4/27. - 1232.*zeta5/3. - 83.*zeta6/2.)
           + CA * CA * CF * _nf * (-779.705925611 - 84893.721656236*x4 + 14234.3855028*x5 - 3012.062810551*x6 + 507.631723223*x7 - 35.260235467*x8 + omx3*(11726.485372833*dlm - 2876.333929508*dlm2) + omx2*(12248.139473104*dlm - 800.982289304*dlm2 + 961.224092671*dlm3) + omx*(2520.14514086*dlm + 2005.65174433*dlm2 - 366.587137216*dlm3 - 59.984727306*dlm4 + 7.706419131*dlm5) + x3*(366186.113889973 - 76705.976761004*dl + 60160.033851878*dl2) + x2*(-317320.679383352 - 123334.874841342*dl - 29517.638254728*dl2 - 4053.384195763*dl3) + x*(4258.284425688 + 6621.245493522*dl - 4346.903292508*dl2 + 834.330590864*dl3 + 196.816409149*dl4 - 1.273527541*dl5 - 2.254085884*dl6) - 80./27.*dlm5 + (-797./162. + 56.*zeta2/3.)*dlm4 + (-27329./243. + 520.*zeta2/27. + 608.*zeta3/3.)*dlm3 + (337./2. - 5516.*zeta2/27. - 592.*zeta3/9. - 560.*zeta4)*dlm2 + (-5329./162. - 2758.*zeta2/81. - 27128.*zeta3/27. - 208.*zeta2*zeta3 + 3272.*zeta4/9. - 2056.*zeta5/3.)*dlm + 2143061./243. - 823586./(243.*x) - 419711.*dl/162. - 13688.*dl/(27.*x) + 1016083.*dl2/486. - 38101.*dl3/243. + 6427.*dl4/81. - 8.*dl5/5. + 4.*dl6/9. + (-75724./27. + 116176./(81.*x) + 10420.*dl/3. + 2432.*dl/(9.*x) - 362.*dl2/3. + 496.*dl3/3.)*zeta3 + 3328.*zeta32/3. + zeta2*(-1438402./243. + 85040./(243.*x) + 59570.*dl/81. - 23570.*dl2/27. + 3944.*dl3/27. - 332.*dl4/9. + (6360. - 2432./(9.*x) + 5504.*dl/3.)*zeta3) + (80099./9. + 7376./(9.*x) + 13549.*dl/9. + 128.*dl/x + 4040.*dl2/3.)*zeta4 + (28034./9. + 2816./(9.*x) + 3364.*dl/3.)*zeta5 - 4378.*zeta6/3. - 196253./243. - 90199.*zeta2/162. + 92935.*zeta3/81. + 3200.*zeta2*zeta3/9. - 244.*zeta32 - 62722.*zeta4/27. + 2104.*zeta5 + 19571.*zeta6/18.)
           + CA * CF * CF * _nf * (854.029097234 + 129283.015179557*x4 - 26394.626816121*x5 + 7664.303349801*x6 - 1817.017121922*x7 + 263.076886514*x8 + omx3*(23112.159479079*dlm - 7206.82558886*dlm2) + omx2*(29437.385128362*dlm + 11421.05588842*dlm2 + 323.230459627*dlm3) + omx*(-1099.139523715*dlm - 2286.041924454*dlm2 + 254.397021469*dlm3 + 88.060188163*dlm4 - 10.523386801*dlm5) + x3*(-259014.234335711 + 30076.325716931*dl - 65512.82950017*dl2) + x2*(119168.65729888 + 61662.951210289*dl + 19670.267756061*dl2 + 23.517512035*dl3) + x*(48363.148805028 - 14117.477326128*dl + 4003.013611419*dl2 - 545.811505831*dl3 - 109.042813835*dl4 + 5.289856977*dl5 - 0.029142852*dl6) + 94./27.*dlm5 + (-1853./81. - 32.*zeta2/3.)*dlm4 + (15028./81. - 1256.*zeta2/27. - 760.*zeta3/3.)*dlm3 + (-292./243. + 3716.*zeta2/27. - 100.*zeta3/3. + 590.*zeta4)*dlm2 + (2534./81. - 11594.*zeta2/27. - 4928.*zeta3/3. + 656.*zeta2*zeta3 + 16.*zeta4/3. + 7520.*zeta5/3.)*dlm + 4311./8. - 79723.*zeta2/486. + 43241.*zeta3/81. - 212.*zeta2*zeta3 - 1688.*zeta32/3. + 68990.*zeta4/27. - 34228.*zeta5/9. + 5710.*zeta6/9. + 10521167./1944. + 28396./(27.*x) + 343918.*dl/81. + 91375.*dl2/243. + 376.*dl3/3. - 6707.*dl4/324. + 79.*dl5/45. - 2.*dl6/9. + (-267202./81. - 17536./(27.*x) - 28624.*dl/9. + 146.*dl2/9. + 344.*dl3/9.)*zeta3 - 5084.*zeta32/3. + zeta2*(-606113./243. - 6640./(9.*x) - 299198.*dl/81. + 3616.*dl2/27. - 1244.*dl3/9. + 214.*dl4/9. + (-61136./9. + 1280./(9.*x) - 2544.*dl)*zeta3) + (-48938./27. + 1216./(3.*x) + 28355.*dl/9. - 3608.*dl2/3.)*zeta4 + (-5624./9. + 256./x + 420.*dl)*zeta5 + 24178.*zeta6/9.)
           + CF * CF * CF * _nf * (-456.692247005 - 106567.484342866*x4 + 19194.268669508*x5 - 4299.290165996*x6 + 745.931267823*x7 - 54.827021166*x8 + omx3*(-9002.017886975*dlm + 923.70913876*dlm2) + omx2*(-9017.802753168*dlm - 4580.25418555*dlm2 - 253.096019711*dlm3) + omx*(690.407024826*dlm + 910.493416815*dlm2 - 7.594172251*dlm3 - 39.059771413*dlm4 + 4.450791721*dlm5) + x3*(254237.559252756 - 32018.527094263*dl + 61774.76786959*dl2) + x2*(-95526.981239071 - 99216.222311016*dl - 6703.355061039*dl2 - 3943.747620857*dl3) + x*(-75696.211872741 - 17870.691579703*dl - 7011.53139706*dl2 - 166.211413431*dl3 + 31.69260163*dl4 + 4.569162624*dl5 + 0.275342816*dl6) - 4./3.*dlm5 + (305./18. + 8.*zeta2/9.)*dlm4 + (-247./3. + 24.*zeta2 + 304.*zeta3/3.)*dlm3 + (661./6. - 428.*zeta2/3. + 64.*zeta3 - 404.*zeta4/3.)*dlm2 + (11./6. + 248.*zeta2 + 1752.*zeta3 - 1312.*zeta2*zeta3/3. - 40.*zeta4 - 4768.*zeta5/3.)*dlm - 539./24. - 337.*zeta2/3. - 1474.*zeta3/3. + 8.*zeta2*zeta3 + 1280.*zeta32/3. + 2558.*zeta4/3. + 1768.*zeta5 - 18878.*zeta6/9. + 32927./24. + 7429.*dl/6. + 2741.*dl2/6. + 245.*dl3/3. + 557.*dl4/36. + 4.*dl5/45. + dl6/9. + (442./3. - 2888.*dl/3. - 268.*dl2 - 664.*dl3/9.)*zeta3 + 3656.*zeta32/3. + zeta2*(41./3. - 2144.*dl/3. - 1604.*dl2/3. - 308.*dl3/9. - 146.*dl4/9. + (11120./3. + 5312.*dl/3.)*zeta3) + (-3620./3. - 1888.*dl/3. + 1688.*dl2/3.)*zeta4 + (-2464./3. + 552.*dl)*zeta5 - 710.*zeta6/9.)
           + d4FAonNA * _nf * (483.017643545 - 2298914.376463057*x4 + 211933.451355191*x5 - 41136.217728659*x6 + 7554.72212966*x7 - 856.273615239*x8 + omx*(4.510831626*dlm + 0.351466202*dlm2 + 0.009328151*dlm3) + omx2*(1378.869743335*dlm + 2106.481670614*dlm2 + 60.295502936*dlm3) + omx3*(21661.133920526*dlm - 396.999008017*dlm2 + 1018.558290951*dlm3) + x2*(-16601189.03984703 - 6557477.564075547*dl - 1075223.05865461*dl2 - 93866.606672099*dl3 - 3754.960989377*dl4) + x*(-18392.483365217 - 20087.150486859*dl - 1679.567246261*dl2 - 2018.511403863*dl3 + 294.565640658*dl4) + x3*(18729054.06432469 - 8054396.22429547*dl + 3661366.58843716*dl2 - 243169.857999655*dl3 + 78805.900367013*dl4) - 128. - 320.*zeta2 - 448.*zeta3/3. - 384.*zeta32 + 32.*zeta4 + 5440.*zeta5/3. - 992.*zeta6 - 64. - 10432.*zeta3/3. + 960.*zeta32 + zeta2*(-10880. - 9216.*dl - 768.*dl2 - 640.*dl3 - 32.*dl4 + (17280. - 2048./x)*zeta3) + (-8672. + 11520.*dl)*zeta4 + 5920.*zeta5/3. + 27832.*zeta6/3.)
           + CA * CA * nf2 * (241.67202025 + 1610.438318647*x4 - 537.911089982*x5 + 207.30350298*x6 - 58.534346734*x7 + 9.728181411*x8 + omx3*(523.340380597*dlm - 186.766679029*dlm2) + omx2*(-186.344238908*dlm + 274.175414053*dlm2 + 43.875563148*dlm3) + omx*(774.386702503*dlm - 72.917101794*dlm2 - 10.744346835*dlm3 + 1.40119542*dlm4 + 0.296571582*dlm5) + x3*(644.443743797 - 1243.219516507*dl - 43.758337638*dl2) + x2*(-7482.867765216 + 2602.173727635*dl - 1348.11339164*dl2 + 149.101320597*dl3) + x*(5393.363232447 + 2022.177237031*dl - 46.328742925*dl2 + 149.275788966*dl3 + 54.55285192*dl4 + 3.759918107*dl5 - 0.266705862*dl6) - 4./27.*dlm5 - 116./81.*dlm4 + (1184./243. - 16.*zeta2/27.)*dlm3 + (172./3. - 896.*zeta2/27. + 152.*zeta3/9.)*dlm2 - 72352./243. - 1048.*zeta2/27. + 812.*zeta3/27. - 16.*zeta2*zeta3/9. + 82.*zeta4/9. + 224.*zeta5/3. + (-22820./243. - 5072.*zeta2/81. - 3328.*zeta3/27. + 656.*zeta4/9.)*dlm - 263248./243. + 2808602./(2187.*x) + 44912.*dl/81. + 35968.*dl/(243.*x) - 21902.*dl2/81. + 14932.*dl3/243. - 592.*dl4/81. + 8.*dl5/9. + (41836./81. - 2368./(27.*x) - 7352.*dl/27. + 640.*dl/(9.*x) + 952.*dl2/9.)*zeta3 - 188.*zeta32/3. + zeta2*(-439498./243. - 28184./(81.*x) - 83840.*dl/81. - 2944.*dl/(81.*x) - 8876.*dl2/27. - 632.*dl3/27. - 6.*dl4 + (5264./9. + 752.*dl/3.)*zeta3) + (25360./27. + 6208./(27.*x) + 1080.*dl + 170.*dl2)*zeta4 + (4016./9. + 112.*dl/3.)*zeta5 + 83.*zeta6/9.)
           + CA * CF * nf2 * (9.823102376 + 1370.628258141*x4 - 346.291819248*x5 + 105.574593453*x6 - 24.366960876*x7 + 3.568648721*x8 + omx3*(-617.904096019*dlm - 32.911260209*dlm2) + omx2*(1488.010176427*dlm - 117.213570501*dlm2 - 47.412192534*dlm3) + omx*(-1307.045099543*dlm + 35.911804525*dlm2 + 27.679449717*dlm3 - 2.030311956*dlm4 - 0.593032493*dlm5) + x3*(20850.393755469 - 9909.663285081*dl + 893.908229361*dl2) + x2*(-21602.930209006 - 13385.5403899*dl - 2849.241069649*dl2 - 920.575966448*dl3) + x*(-3333.842254256 - 1845.101665531*dl + 116.441399573*dl2 - 364.630399592*dl3 - 67.756697872*dl4 + 10.806367655*dl5 + 2.489140389*dl6) + 8./27.*dlm5 + 83./27.*dlm4 + (286./243. - 16.*zeta2/27.)*dlm3 + (35./243. + 632.*zeta2/27. - 200.*zeta3/9.)*dlm2 + 36322./243. - 3881.*zeta2/243. - 434.*zeta3 + 448.*zeta2*zeta3/9. + 8896.*zeta4/27. - 64.*zeta5 + (42233./243. - 1196.*zeta2/81. + 7280.*zeta3/27. - 824.*zeta4/9.)*dlm + 777997./243. - 7124200./(2187.*x) - 21415.*dl/243. - 80128.*dl/(243.*x) + 519517.*dl2/243. + 52358.*dl3/243. + 2951.*dl4/27. + 176.*dl5/45. + 8.*dl6/9. + (-15616./81. + 1088./(3.*x) + 39296.*dl/27. - 256.*dl/(3.*x) + 740.*dl2/3. + 832.*dl3/9.)*zeta3 + 680.*zeta32/3. + zeta2*(113296./81. + 140032./(243.*x) + 106196.*dl/81. + 5888.*dl/(81.*x) + 10388.*dl2/27. + 176.*dl3/3. + 136.*dl4/9. + (-9344./9. - 1760.*dl/3.)*zeta3) + (-1502./3. - 3968./(27.*x) - 7970.*dl/9. - 344.*dl2/3.)*zeta4 + (8528./9. + 976.*dl)*zeta5 + 8972.*zeta6/9.)
           + CF * CF * nf2 * (66.057633466 + 1710.120321502*x4 - 374.651618072*x5 + 143.946938129*x6 - 42.965743122*x7 + 7.861154159*x8 + omx3*(414.721295674*dlm - 159.625726076*dlm2) + omx2*(-129.561699381*dlm + 37.601665959*dlm2 + 23.617763085*dlm3) + omx*(426.404684329*dlm + 9.989348423*dlm2 - 17.388126168*dlm3 + 0.644184056*dlm4 + 0.296699978*dlm5) + x3*(-22844.788840853 + 8954.841339445*dl - 2020.344169197*dl2) + x2*(31914.30018074 + 5985.316900923*dl + 4375.153596896*dl2 - 133.546912074*dl3) + x*(-8475.577937655 - 5850.025673134*dl - 1436.519423965*dl2 - 313.021515827*dl3 - 15.576988958*dl4 + 5.047670599*dl5 + 0.888319855*dl6) - 4./27.*dlm5 - 133./81.*dlm4 + (-490./81. + 32.*zeta2/27.)*dlm3 + (-14111./243. + 232.*zeta2/27. + 16.*zeta3/3.)*dlm2 - 4721./36. + 26414.*zeta2/243. + 11044.*zeta3/81. - 64.*zeta2*zeta3/3. - 10196.*zeta4/27. + 1504.*zeta5/9. + (-9491./81. + 608.*zeta2/27. - 1360.*zeta3/9. + 224.*zeta4/3.)*dlm - 7654081./972. + 17912./(81.*x) - 486067.*dl/81. - 665995.*dl2/243. - 1382.*dl3/3. - 13583.*dl4/162. - 18.*dl5/5. - 4.*dl6/9. + (72700./81. - 4096./(27.*x) + 456.*dl + 328.*dl2/9. + 224.*dl3/9.)*zeta3 - 416.*zeta32/3. + zeta2*(907706./243. + 320./(27.*x) + 188816.*dl/81. + 28580.*dl2/27. + 1112.*dl3/9. + 200.*dl4/9. + (2432./9. + 192.*dl)*zeta3) + (-8848./27. + 896./(27.*x) + 568.*dl/9. + 464.*dl2/3.)*zeta4 + (-6496./9. - 1120.*dl/3.)*zeta5 - 6884.*zeta6/9.)
           + d4FFonNA * nf2 * (171.186591209 + 5893.628788184*x4 - 384.726509274*x5 - 63.106029957*x6 + 41.968472002*x7 - 7.48186788*x8 + omx2*(-79.199202461*dlm - 1.370202041*dlm2) + omx*(0.371888163*dlm + 0.040852367*dlm2 + 0.001535881*dlm3) + x3*(-26044.08751267 + 8048.975844888*dl - 5891.297889801*dl2) + x2*(20311.175422646 + 5810.872063358*dl + 1559.774096223*dl2 + 182.780384177*dl3) + x*(1187.284779507 + 613.066789654*dl + 780.992430991*dl2 + 0.702503374*dl3 + 0.014543436*dl4) + 256. + 640.*zeta2 + 896.*zeta3/3. - 64.*zeta4 - 5120.*zeta5/3. + 128. - 2816.*zeta2 + 128.*zeta3/3. + 256.*zeta32 + 5248.*zeta4 - 5120.*zeta5/3. - 2752.*zeta6/3.)
           + CA * nf3 * (-25.682809409 - 7.745365395*x4 + 5.105970533*x5 - 1.95754118*x6 + 0.573213012*x7 - 0.083233387*x8 + omx3*(33.056677888*dlm - 5.626080112*dlm2) + omx2*(38.985634986*dlm + 12.065004476*dlm2 + 0.388473581*dlm3) + omx*(-2.932196215*dlm - 2.25258879*dlm2 + 0.919809613*dlm3 + 0.098726665*dlm4) + x3*(59.269455102 + 28.72812192*dl - 6.375567378*dl2) + x2*(-0.656574223 + 28.21675815*dl - 20.708053926*dl2 + 3.34630194*dl3) + x*(-62.298757687 - 117.606001412*dl - 41.217165253*dl2 - 4.93005938*dl3 + 0.099085498*dl4 + 5.076e-06*dl5) - 4./81.*dlm4 - 160./243.*dlm3 + 1310./243. - 448./(729.*x) + 2572.*dl/243. - 554.*dl2/243. + 232.*dl3/243. - 4.*dl4/27. + (1412./81. + 724.*dl/81. + 128.*dl2/27.)*zeta2 + (256./81. - 128./(27.*x) - 128.*dl/27.)*zeta3 + 16.*zeta4/9. + 2192./243. + 376.*zeta2/243. + 800.*zeta3/81. + 56.*zeta4/27. + (-160./243. + 16.*zeta2/27.)*dlm2 + (1760./243. + 320.*zeta2/81. - 128.*zeta3/27.)*dlm)
           + CF * nf3 * (-1.697480222 - 72.504453407*x4 + 11.711714483*x5 - 4.425669725*x6 + 1.313558472*x7 - 0.265857982*x8 + omx3*(-43.384130216*dlm + 16.186454579*dlm2) + omx2*(-54.731668968*dlm - 16.144974064*dlm2 - 0.702791942*dlm3) + omx*(-11.516704104*dlm + 1.960862017*dlm2 - 0.723421038*dlm3 - 0.098750242*dlm4) + x3*(960.986772328 - 382.167568641*dl + 90.678295767*dl2) + x2*(-804.204881383 - 535.078975036*dl - 93.152729278*dl2 - 43.198538755*dl3) + x*(-791.873840399 + 136.361244488*dl - 77.773566748*dl2 - 54.205313602*dl3 - 8.044991865*dl4 + 6.4793e-05*dl5) + 4./81.*dlm4 + 160./243.*dlm3 - 2996./243. + 992.*zeta2/243. + 752.*zeta3/81. - 32.*zeta4/9. + 232./243.*dlm2 + 28148./81. + 4352./(729.*x) + 63616.*dl/243. + 3340.*dl2/27. + 3860.*dl3/243. + 278.*dl4/81. + zeta2*(46048./243. + 12128.*dl/81. + 80.*dl2/3. + 160.*dl3/27. - 64.*zeta3/9.) + (7984./81. - 512./(27.*x) + 640.*dl/27. + 32.*dl2/3.)*zeta3 + (-320./9. - 128.*dl/9.)*zeta4 - 64.*zeta5/9. + (-1136./243. + 64.*zeta3/9.)*dlm);
  }

  //_________________________________________________________________________________
  P3qg::P3qg(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double P3qg::Regular(double const& x) const
  {
    // Harmonic polylogarithms up to weight 6
    double wx = x;
    int nw = 6;
    int n1 = -1;
    int n2 = 1;
    double Hr1[3], Hr2[9], Hr3[27], Hr4[81], Hr5[243], Hr6[729];
    apf_hplog6_(&wx, &nw, Hr1, Hr2, Hr3, Hr4, Hr5, Hr6, &n1, &n2);

    // weight 1
    const double Hm1 = Hr1[0];
    const double H0  = Hr1[1];
    const double H1  = Hr1[2];

    // weight 2
    const double Hm1m1 = Hr2[0];
    const double H0m1  = Hr2[1];
    const double Hm10  = Hr2[3];
    const double H00   = Hr2[4];
    const double H10   = Hr2[5];
    const double H01   = Hr2[7];
    const double H11   = Hr2[8];

    // weight 3
    const double Hm1m1m1 = Hr3[0];
    const double H0m1m1  = Hr3[1];
    const double Hm10m1  = Hr3[3];
    const double H00m1   = Hr3[4];
    const double H10m1   = Hr3[5];
    const double Hm1m10  = Hr3[9];
    const double H0m10   = Hr3[10];
    const double Hm100   = Hr3[12];
    const double H000    = Hr3[13];
    const double H100    = Hr3[14];
    const double H010    = Hr3[16];
    const double H110    = Hr3[17];
    const double Hm101   = Hr3[21];
    const double H001    = Hr3[22];
    const double H101    = Hr3[23];
    const double H011    = Hr3[25];
    const double H111    = Hr3[26];

    // weight 4
    const double Hm1m1m1m1 = Hr4[0];
    const double H0m1m1m1  = Hr4[1];
    const double Hm10m1m1  = Hr4[3];
    const double H00m1m1   = Hr4[4];
    const double H10m1m1   = Hr4[5];
    const double Hm1m10m1  = Hr4[9];
    const double H0m10m1   = Hr4[10];
    const double Hm100m1   = Hr4[12];
    const double H000m1    = Hr4[13];
    const double H100m1    = Hr4[14];
    const double H010m1    = Hr4[16];
    const double H110m1    = Hr4[17];
    const double Hm1m1m10  = Hr4[27];
    const double H0m1m10   = Hr4[28];
    const double Hm10m10   = Hr4[30];
    const double H00m10    = Hr4[31];
    const double H10m10    = Hr4[32];
    const double Hm1m100   = Hr4[36];
    const double H0m100    = Hr4[37];
    const double Hm1000    = Hr4[39];
    const double H0000     = Hr4[40];
    const double H1000     = Hr4[41];
    const double H0100     = Hr4[43];
    const double H1100     = Hr4[44];
    const double Hm1010    = Hr4[48];
    const double H0010     = Hr4[49];
    const double H1010     = Hr4[50];
    const double H0110     = Hr4[52];
    const double H1110     = Hr4[53];
    const double Hm1m101   = Hr4[63];
    const double H0m101    = Hr4[64];
    const double Hm1001    = Hr4[66];
    const double H0001     = Hr4[67];
    const double H1001     = Hr4[68];
    const double H0101     = Hr4[70];
    const double H1101     = Hr4[71];
    const double Hm1011    = Hr4[75];
    const double H0011     = Hr4[76];
    const double H1011     = Hr4[77];
    const double H0111     = Hr4[79];
    const double H1111     = Hr4[80];

    // weight 5
    const double Hm1m1m1m10 = Hr5[81];
    const double H0m1m1m10  = Hr5[82];
    const double Hm10m1m10  = Hr5[84];
    const double H00m1m10   = Hr5[85];
    const double H10m1m10   = Hr5[86];
    const double Hm1m10m10  = Hr5[90];
    const double H0m10m10   = Hr5[91];
    const double Hm100m10   = Hr5[93];
    const double H000m10    = Hr5[94];
    const double H100m10    = Hr5[95];
    const double H010m10    = Hr5[97];
    const double H110m10    = Hr5[98];
    const double Hm1m1m100  = Hr5[108];
    const double H0m1m100   = Hr5[109];
    const double Hm10m100   = Hr5[111];
    const double H00m100    = Hr5[112];
    const double H10m100    = Hr5[113];
    const double Hm1m1000   = Hr5[117];
    const double H0m1000    = Hr5[118];
    const double Hm10000    = Hr5[120];
    const double H00000     = Hr5[121];
    const double H10000     = Hr5[122];
    const double H01000     = Hr5[124];
    const double H11000     = Hr5[125];
    const double Hm10100    = Hr5[129];
    const double H00100     = Hr5[130];
    const double H10100     = Hr5[131];
    const double H01100     = Hr5[133];
    const double H11100     = Hr5[134];
    const double Hm1m1010   = Hr5[144];
    const double H0m1010    = Hr5[145];
    const double Hm10010    = Hr5[147];
    const double H00010     = Hr5[148];
    const double H10010     = Hr5[149];
    const double H01010     = Hr5[151];
    const double H11010     = Hr5[152];
    const double Hm10110    = Hr5[156];
    const double H00110     = Hr5[157];
    const double H10110     = Hr5[158];
    const double H01110     = Hr5[160];
    const double H11110     = Hr5[161];
    const double Hm1m1m101  = Hr5[189];
    const double H0m1m101   = Hr5[190];
    const double Hm10m101   = Hr5[192];
    const double H00m101    = Hr5[193];
    const double H10m101    = Hr5[194];
    const double Hm1m1001   = Hr5[198];
    const double H0m1001    = Hr5[199];
    const double Hm10001    = Hr5[201];
    const double H00001     = Hr5[202];
    const double H10001     = Hr5[203];
    const double H01001     = Hr5[205];
    const double H11001     = Hr5[206];
    const double Hm10101    = Hr5[210];
    const double H00101     = Hr5[211];
    const double H10101     = Hr5[212];
    const double H01101     = Hr5[214];
    const double H11101     = Hr5[215];
    const double Hm1m1011   = Hr5[225];
    const double H0m1011    = Hr5[226];
    const double Hm10011    = Hr5[228];
    const double H00011     = Hr5[229];
    const double H10011     = Hr5[230];
    const double H01011     = Hr5[232];
    const double H11011     = Hr5[233];
    const double Hm10111    = Hr5[237];
    const double H00111     = Hr5[238];
    const double H10111     = Hr5[239];
    const double H01111     = Hr5[241];
    const double H11111     = Hr5[242];

    // weight 6
    const double Hm1m1m1m1m10 = Hr6[243];
    const double H0m1m1m1m10  = Hr6[244];
    const double Hm10m1m1m10  = Hr6[246];
    const double H00m1m1m10   = Hr6[247];
    const double H10m1m1m10   = Hr6[248];
    const double Hm1m10m1m10  = Hr6[252];
    const double H0m10m1m10   = Hr6[253];
    const double Hm100m1m10   = Hr6[255];
    const double H000m1m10    = Hr6[256];
    const double H100m1m10    = Hr6[257];
    const double H010m1m10    = Hr6[259];
    const double H110m1m10    = Hr6[260];
    const double Hm1m1m10m10  = Hr6[270];
    const double H0m1m10m10   = Hr6[271];
    const double Hm10m10m10   = Hr6[273];
    const double H00m10m10    = Hr6[274];
    const double H10m10m10    = Hr6[275];
    const double Hm1m100m10   = Hr6[279];
    const double H0m100m10    = Hr6[280];
    const double Hm1000m10    = Hr6[282];
    const double H0000m10     = Hr6[283];
    const double H1000m10     = Hr6[284];
    const double H0100m10     = Hr6[286];
    const double H1100m10     = Hr6[287];
    const double Hm1010m10    = Hr6[291];
    const double H0010m10     = Hr6[292];
    const double H1010m10     = Hr6[293];
    const double H0110m10     = Hr6[295];
    const double H1110m10     = Hr6[296];
    const double Hm1m1m1m100  = Hr6[324];
    const double H0m1m1m100   = Hr6[325];
    const double Hm10m1m100   = Hr6[327];
    const double H00m1m100    = Hr6[328];
    const double H10m1m100    = Hr6[329];
    const double Hm1m10m100   = Hr6[333];
    const double H0m10m100    = Hr6[334];
    const double Hm100m100    = Hr6[336];
    const double H000m100     = Hr6[337];
    const double H100m100     = Hr6[338];
    const double H010m100     = Hr6[340];
    const double H110m100     = Hr6[341];
    const double Hm1m1m1000   = Hr6[351];
    const double H0m1m1000    = Hr6[352];
    const double Hm10m1000    = Hr6[354];
    const double H00m1000     = Hr6[355];
    const double H10m1000     = Hr6[356];
    const double Hm1m10000    = Hr6[360];
    const double H0m10000     = Hr6[361];
    const double Hm100000     = Hr6[363];
    const double H000000      = Hr6[364];
    const double H100000      = Hr6[365];
    const double H010000      = Hr6[367];
    const double H110000      = Hr6[368];
    const double Hm101000     = Hr6[372];
    const double H001000      = Hr6[373];
    const double H101000      = Hr6[374];
    const double H011000      = Hr6[376];
    const double H111000      = Hr6[377];
    const double Hm1m10100    = Hr6[387];
    const double H0m10100     = Hr6[388];
    const double Hm100100     = Hr6[390];
    const double H000100      = Hr6[391];
    const double H100100      = Hr6[392];
    const double H010100      = Hr6[394];
    const double H110100      = Hr6[395];
    const double Hm101100     = Hr6[399];
    const double H001100      = Hr6[400];
    const double H101100      = Hr6[401];
    const double H011100      = Hr6[403];
    const double H111100      = Hr6[404];
    const double Hm1m1m1010   = Hr6[432];
    const double H0m1m1010    = Hr6[433];
    const double Hm10m1010    = Hr6[435];
    const double H00m1010     = Hr6[436];
    const double H10m1010     = Hr6[437];
    const double Hm1m10010    = Hr6[441];
    const double H0m10010     = Hr6[442];
    const double Hm100010     = Hr6[444];
    const double H000010      = Hr6[445];
    const double H100010      = Hr6[446];
    const double H010010      = Hr6[448];
    const double H110010      = Hr6[449];
    const double Hm101010     = Hr6[453];
    const double H001010      = Hr6[454];
    const double H101010      = Hr6[455];
    const double H011010      = Hr6[457];
    const double H111010      = Hr6[458];
    const double Hm1m10110    = Hr6[468];
    const double H0m10110     = Hr6[469];
    const double Hm100110     = Hr6[471];
    const double H000110      = Hr6[472];
    const double H100110      = Hr6[473];
    const double H010110      = Hr6[475];
    const double H110110      = Hr6[476];
    const double Hm101110     = Hr6[480];
    const double H001110      = Hr6[481];
    const double H101110      = Hr6[482];
    const double H011110      = Hr6[484];
    const double H111110      = Hr6[485];
    const double Hm1m1m1m101  = Hr6[567];
    const double H0m1m1m101   = Hr6[568];
    const double Hm10m1m101   = Hr6[570];
    const double H00m1m101    = Hr6[571];
    const double H10m1m101    = Hr6[572];
    const double Hm1m10m101   = Hr6[576];
    const double H0m10m101    = Hr6[577];
    const double Hm100m101    = Hr6[579];
    const double H000m101     = Hr6[580];
    const double H100m101     = Hr6[581];
    const double H010m101     = Hr6[583];
    const double H110m101     = Hr6[584];
    const double Hm1m1m1001   = Hr6[594];
    const double H0m1m1001    = Hr6[595];
    const double Hm10m1001    = Hr6[597];
    const double H00m1001     = Hr6[598];
    const double H10m1001     = Hr6[599];
    const double Hm1m10001    = Hr6[603];
    const double H0m10001     = Hr6[604];
    const double Hm100001     = Hr6[606];
    const double H000001      = Hr6[607];
    const double H100001      = Hr6[608];
    const double H010001      = Hr6[610];
    const double H110001      = Hr6[611];
    const double Hm101001     = Hr6[615];
    const double H001001      = Hr6[616];
    const double H101001      = Hr6[617];
    const double H011001      = Hr6[619];
    const double H111001      = Hr6[620];
    const double Hm1m10101    = Hr6[630];
    const double H0m10101     = Hr6[631];
    const double Hm100101     = Hr6[633];
    const double H000101      = Hr6[634];
    const double H100101      = Hr6[635];
    const double H010101      = Hr6[637];
    const double H110101      = Hr6[638];
    const double Hm101101     = Hr6[642];
    const double H001101      = Hr6[643];
    const double H101101      = Hr6[644];
    const double H011101      = Hr6[646];
    const double H111101      = Hr6[647];
    const double Hm1m1m1011   = Hr6[675];
    const double H0m1m1011    = Hr6[676];
    const double Hm10m1011    = Hr6[678];
    const double H00m1011     = Hr6[679];
    const double H10m1011     = Hr6[680];
    const double Hm1m10011    = Hr6[684];
    const double H0m10011     = Hr6[685];
    const double Hm100011     = Hr6[687];
    const double H000011      = Hr6[688];
    const double H100011      = Hr6[689];
    const double H010011      = Hr6[691];
    const double H110011      = Hr6[692];
    const double Hm101011     = Hr6[696];
    const double H001011      = Hr6[697];
    const double H101011      = Hr6[698];
    const double H011011      = Hr6[700];
    const double H111011      = Hr6[701];
    const double Hm1m10111    = Hr6[711];
    const double H0m10111     = Hr6[712];
    const double Hm100111     = Hr6[714];
    const double H000111      = Hr6[715];
    const double H100111      = Hr6[716];
    const double H010111      = Hr6[718];
    const double H110111      = Hr6[719];
    const double Hm101111     = Hr6[723];
    const double H001111      = Hr6[724];
    const double H101111      = Hr6[725];
    const double H011111      = Hr6[727];

    // Colour factors and auxiliary variables
    const double nf2      = _nf * _nf;
    const double nf3      = _nf * nf2;
    const double d4FAonNA = 15. / 16.;
    const double d4FFonNA = 5. / 96.;
    const double zeta32   = zeta3 * zeta3;
    const double x2       = x * x;
    const double xm1      = x - 1;
    const double xm12     = xm1 * xm1;
    const double xp1      = 1 + x;
    const double xp12     = xp1 * xp1;
    return CA * CA * CA * _nf * (-17005870./729. + 47377621./(2187.*x) + 173126248.*x/729. - 514035361.*x2/2187. + (5159108./243. + 227728./(81.*x) + 12105520.*x/243. + 15589144.*x2/81.)*H0 + (275305./81. - 2669141./(729.*x) - 1552058.*x/243. + 4819508.*x2/729.)*H1 + (-1382422./243. - 128528./(81.*x) - 826312.*x/243. - 3638581.*x2/243.)*H01 + (-101944./81. - 17920./(81.*x) - 432316.*x/27. - 159046.*x2/27.)*H001 + (1636./3. + 14764.*x/27. + 70856.*x2/9.)*H0001 + (-3904./9. + 15856.*x/9. + 3200.*x2)*H00001 + (48. - 8960.*x/3. - 704.*x2)*H000001 + (-3712./3. - 3296.*x/3. - 1408.*x2/3.)*H0000m10 + (4520./9. + 6656.*x/9. - 15136.*x2/9.)*H000m10 + (5216./3. - 128.*x + 6272.*x2/3.)*H000m101 + (-2360. - 44896.*x/27. - 285016.*x2/27.)*H00m10 + (22448./9. - 28832.*x/9. - 26080.*x2/9.)*H00m101 + (6080./3. - 6752.*x/3. + 3072.*x2)*H00m1001 + (396220./81. - 59104./(81.*x) - 479560.*x/81. + 872996.*x2/27.)*H0m10 + (14936./3. + 15104./(27.*x) + 94592.*x/9. - 33032.*x2/27.)*H0m101 + (24748./9. - 3200./(9.*x) - 43000.*x/9. - 3920.*x2)*H0m1001 + (464. - 5600.*x/3. + 640.*x2/3.)*H0m10001 + (-1337414./243. + 64./(81.*x2) - 417296./(81.*x) - 12889828.*x/243. - 13041322.*x2/243.)*Hm10 + (1019884./81. + 4288./(3.*x) + 1628528.*x/81. + 730556.*x2/81.)*Hm101 + (164720./27. - 9344./(27.*x) + 218332.*x/27. + 30812.*x2/27.)*Hm1001 + (-2080./9. - 1280./(3.*x) - 18608.*x/9. - 24704.*x2/9.)*Hm10001 + (-1312./3. - 2624.*x/3. - 2624.*x2/3.)*Hm100001 + (-3587540./243. + 20992./(243.*x) + 2531372.*x/243. - 20634269.*x2/243.)*H00 + (-765547./243. + 9224./(27.*x) - 307390.*x/243. + 1019185.*x2/243.)*H10 + (-902443./243. + 433384./(243.*x) + 3941216.*x/243. - 1202287.*x2/81.)*H11 + (132262./81. + 26144./(81.*x) - 138752.*x/81. - 8626.*x2/27.)*H101 + (91592./27. - 2560./(27.*x) - 68080.*x/27. + 4244.*x2/27.)*H1001 + (-848./9. - 3200./(9.*x) - 14528.*x/9. + 14320.*x2/9.)*H10001 + (832./3. - 1664.*x/3. + 1664.*x2/3.)*H100001 + (-132542./81. + 18752./(27.*x) + 149752.*x/81. - 451610.*x2/81.)*H010 + (120698./81. + 64816./(81.*x) + 437144.*x/81. + 90824.*x2/9.)*H011 + (26360./27. + 7072./(27.*x) + 68120.*x/27. - 968.*x2/3.)*H0101 + (4472./9. - 2176./(9.*x) - 1376.*x/9. - 336.*x2)*H01001 + (-1952./3. - 1792.*x - 1856.*x2/3.)*H010001 + (2764./27. + 2560./(9.*x) + 127120.*x/27. + 49652.*x2/27.)*H0010 + (-12344./27. + 7040./(27.*x) + 143980.*x/27. - 164288.*x2/27.)*H0011 + (3368./9. + 512./(9.*x) + 1456.*x/9. - 80.*x2)*H00101 + (-400./3. - 5920.*x/3. - 1664.*x2/3.)*H001001 + (-536./3. + 15520.*x/9. + 9472.*x2/9.)*H00010 + (604./3. + 3368.*x/3. - 5632.*x2/9.)*H00011 + (208./3. + 608.*x/3. + 128.*x2)*H000101 + (176./3. - 1024.*x + 512.*x2/3.)*H000010 + (-400. + 4096.*x/3. + 1024.*x2/3.)*H000011 + (-5008./3. - 4832.*x/3. - 896.*x2)*H000m1m10 + (808. - 2128.*x/3. + 4480.*x2/3.)*H000m100 + (-128. - 4672.*x/3.)*H00m10m10 + (-18656./9. - 30704.*x/9. + 6496.*x2/3.)*H00m1m10 + (-7648./3. - 896.*x/3. - 17408.*x2/3.)*H00m1m101 + (26456./9. + 9224.*x/9. - 3328.*x2)*H00m100 + (608./3. - 3968.*x/3. + 512.*x2/3.)*H00m1010 + (-608. - 704.*x + 1024.*x2/3.)*H00m1011 + (-1664./3. + 3968.*x/3. - 2176.*x2/3.)*H0m100m10 + (1208./9. - 1280./(9.*x) - 14416.*x/9. + 1600.*x2/9.)*H0m10m10 + (-832./3. + 1664.*x/3. - 2176.*x2/3.)*H0m10m101 + (-14312./3. - 8704./(27.*x) + 11320.*x/9. - 20096.*x2/3.)*H0m1m10 + (-13976./3. - 640./(9.*x) + 16336.*x/3. + 20128.*x2/9.)*H0m1m101 + (-928./3. + 640.*x/3. - 2816.*x2/3.)*H0m1m1001 + (80848./27. + 9728./(9.*x) + 400724.*x/27. - 24076.*x2/3.)*H0m100 + (-120. - 1792./(9.*x) - 1072.*x/3. - 9952.*x2/9.)*H0m1010 + (-5024./9. - 896./(9.*x) + 5792.*x/9. + 8000.*x2/3.)*H0m1011 + (-32. - 64.*x - 128.*x2/3.)*H0m10101 + (112./3. - 928.*x - 192.*x2)*H0m10010 + (-320. + 3968.*x/3. + 256.*x2/3.)*H0m10011 + (2432./3. + 4864.*x/3. + 4672.*x2/3.)*Hm1000m10 + (-6848./9. + 2560./(9.*x) + 320.*x/9. + 4448.*x2/3.)*Hm100m10 + (1216./3. + 2432.*x/3. + 2432.*x2/3.)*Hm100m101 + (-3856./3. - 17888./(27.*x) - 17464.*x/3. - 145928.*x2/27.)*Hm10m10 + (1424./9. + 2048./(9.*x) + 2848.*x/9. + 2624.*x2/3.)*Hm10m101 + (288. + 576.*x + 576.*x2)*Hm10m1001 + (-542804./81. - 632./(9.*x) + 42752.*x/81. + 592820.*x2/81.)*Hm1m10 + (-117056./9. - 18560./(27.*x) - 158936.*x/9. - 128456.*x2/27.)*Hm1m101 + (488./9. + 1984./(9.*x) - 3728.*x/9. + 1904.*x2/9.)*Hm1m1001 + (192. + 384.*x + 384.*x2)*Hm1m10001 + (1112288./81. + 330580./(81.*x) + 3374968.*x/81. + 2550572.*x2/81.)*Hm100 + (-5296./9. - 8416./(27.*x) - 7432.*x/9. - 15112.*x2/27.)*Hm1010 + (-12032./9. - 4480./(9.*x) - 32192.*x/9. - 6560.*x2/3.)*Hm1011 + (-64./3. - 128./(9.*x) - 32.*x/3. - 32.*x2/9.)*Hm10101 + (320./3. + 640.*x/3. + 256.*x2/3.)*Hm101001 + (-248./3. - 2048./(9.*x) - 800.*x - 8240.*x2/9.)*Hm10010 + (1888./9. + 1408./(9.*x) + 18176.*x/9. + 6368.*x2/3.)*Hm10011 + (-32./3. - 64.*x/3. - 64.*x2/3.)*Hm100101 + (-640./3. - 1280.*x/3. - 1088.*x2/3.)*Hm100010 + (-128./3. - 256.*x/3. + 128.*x2/3.)*Hm100011 + (236900./81. - 913160.*x/81. + 57950.*x2/9.)*H000 + (-480. + 960.*x - 960.*x2)*H1000m10 + (-928./9. + 1664./(3.*x) + 32144.*x/9. - 34880.*x2/9.)*H100m10 + (2176./3. - 4352.*x/3. + 4352.*x2/3.)*H100m101 + (-67600./27. - 6400./(9.*x) - 79840.*x/27. + 149200.*x2/27.)*H10m10 + (-5312./9. + 256./(3.*x) + 12160.*x/9. + 7424.*x2/9.)*H10m101 + (2560./3. - 5120.*x/3. + 5120.*x2/3.)*H10m1001 + (-5390./3. + 102376./(81.*x) + 372008.*x/27. - 1037062.*x2/81.)*H100 + (26246./81. + 328./(9.*x) - 204760.*x/81. + 204262.*x2/81.)*H110 + (-139912./81. - 31240./(81.*x) + 30992.*x/81. + 135656.*x2/81.)*H111 + (-26480./27. + 1280./(9.*x) + 9136.*x/27. + 680.*x2/27.)*H1101 + (2096./3. + 2432./(9.*x) + 1648.*x - 24512.*x2/9.)*H11001 + (-448. + 896.*x - 896.*x2)*H110001 + (-6892./27. + 9376./(27.*x) + 64100.*x/27. - 2924.*x2)*H1010 + (-1672./3. + 1088./(9.*x) + 496.*x/3. + 432.*x2)*H1011 + (-8./3. + 64./(3.*x) + 800.*x/3. - 384.*x2)*H10101 + (-192. + 384.*x - 384.*x2)*H101001 + (-3616./9. - 1024./(9.*x) + 4208.*x/9. + 80.*x2/9.)*H10010 + (-3416./9. - 64./(9.*x) + 11584.*x/9. - 1104.*x2)*H10011 + (-96. + 192.*x - 192.*x2)*H100101 + (192. - 384.*x + 384.*x2)*H100010 + (-224./3. + 448.*x/3. - 448.*x2/3.)*H100011 + (1040./3. + 10784.*x/3. - 3200.*x2/3.)*H0100m10 + (-3728./3. + 512./(9.*x) - 13840.*x/3. - 57152.*x2/9.)*H010m10 + (-128./3. + 1792.*x/3. - 256.*x2)*H010m101 + (3872./3. + 8320./(27.*x) + 31232.*x/9. + 162220.*x2/27.)*H0100 + (-13832./27. + 1568./(9.*x) + 53392.*x/27. - 31424.*x2/9.)*H0110 + (-41240./27. - 3328./(27.*x) - 47744.*x/27. - 29528.*x2/27.)*H0111 + (512./(3.*x) - 976.*x/9. - 10448.*x2/9.)*H01101 + (464. + 7264.*x/3. - 576.*x2)*H011001 + (2084./9. + 128./x + 3352.*x/3. - 4112.*x2/3.)*H01010 + (-520./3. + 512./(9.*x) - 512.*x - 64.*x2/3.)*H01011 + (80. + 96.*x + 256.*x2/3.)*H010101 + (-592./3. - 2080.*x/3. - 256.*x2/3.)*H010010 + (-16./3. + 96.*x - 64.*x2)*H010011 + (464. - 96.*x - 3584.*x2)*H0010m10 + (1336./9. - 512./(9.*x) + 168.*x - 848.*x2/9.)*H00100 + (-1384./9. + 512./(9.*x) + 1728.*x - 4496.*x2/9.)*H00110 + (-1808./9. + 1664./(9.*x) + 128.*x/3. - 3376.*x2/3.)*H00111 + (256. + 1408.*x)*H001101 + (656./3. + 3136.*x/3.)*H001010 + (-224./3. + 896.*x/3. - 512.*x2/3.)*H001011 + (664. - 6928.*x/3. + 1472.*x2/3.)*H000100 + (-752./3. + 4448.*x/3. + 128.*x2)*H000110 + (32. + 6592.*x/3. - 768.*x2)*H000111 + (-3232./3. + 6976.*x/3.)*H00m1m1m10 + (-2112. - 5984.*x/3. - 8704.*x2/3.)*H00m1m100 + (1144. - 10384.*x/3. + 4096.*x2/3.)*H00m1000 + (-352. + 3008.*x/3. - 256.*x2/3.)*H0m10m1m10 + (-176./3. + 800.*x/3. - 832.*x2/3.)*H0m10m100 + (-480. + 4544.*x/3. - 256.*x2/3.)*H0m1m10m10 + (-5840./9. + 896./(3.*x) + 3872.*x/9. + 33536.*x2/9.)*H0m1m1m10 + (128. + 2048.*x + 5632.*x2/3.)*H0m1m1m101 + (-8300./3. - 128./x + 6776.*x/9. + 23344.*x2/9.)*H0m1m100 + (-512./3. + 896.*x - 256.*x2/3.)*H0m1m1010 + (-832./3. + 256.*x - 512.*x2)*H0m1m1011 + (19208./9. - 1408./(3.*x) - 65512.*x/9. - 32048.*x2/9.)*H0m1000 + (256. - 5632.*x/3. - 1280.*x2/3.)*H0m10100 + (-608./3. + 1856.*x/3. - 128.*x2/3.)*H0m10110 + (448./3. + 2816.*x/3. + 512.*x2)*H0m10111 + (320. + 640.*x + 640.*x2)*Hm100m1m10 + (512./3. + 1024.*x/3. + 1024.*x2/3.)*Hm100m100 + (512. + 1024.*x + 1024.*x2)*Hm10m10m10 + (-1120./9. + 1664./(9.*x) + 12256.*x/9. + 1632.*x2)*Hm10m1m10 + (1408./3. + 2816.*x/3. + 2816.*x2/3.)*Hm10m1m101 + (5224./9. + 1088./(9.*x) + 2144.*x/9. + 208.*x2/9.)*Hm10m100 + (128./3. + 256.*x/3. + 256.*x2/3.)*Hm10m1010 + (64./3. + 128.*x/3. + 128.*x2/3.)*Hm10m1011 + (704./3. + 1408.*x/3. + 1408.*x2/3.)*Hm1m100m10 + (-208. + 2432./(9.*x) + 5504.*x/3. + 20288.*x2/9.)*Hm1m10m10 + (1408./3. + 2816.*x/3. + 2816.*x2/3.)*Hm1m10m101 + (3200./3. - 2560./(27.*x) - 1232.*x - 23440.*x2/27.)*Hm1m1m10 + (400. + 1280./(9.*x) + 3360.*x + 21056.*x2/9.)*Hm1m1m101 + (480. + 960.*x + 960.*x2)*Hm1m1m1001 + (-233456./27. - 12608./(9.*x) - 545620.*x/27. - 335092.*x2/27.)*Hm1m100 + (-144. + 640./(3.*x) + 928.*x/3. + 2176.*x2/3.)*Hm1m1010 + (-8704./9. + 896./(9.*x) - 11840.*x/9. - 288.*x2)*Hm1m1011 + (-128./3. - 256.*x/3. - 256.*x2/3.)*Hm1m10101 + (192. + 384.*x + 384.*x2)*Hm1m10010 + (-352./3. - 704.*x/3. - 704.*x2/3.)*Hm1m10011 + (18776./9. - 30848./(27.*x) - 2840.*x/9. - 111104.*x2/27.)*Hm1000 + (5888./3. + 11776.*x/3. + 11392.*x2/3.)*Hm1010m10 + (-2512./9. - 896./(3.*x) - 23456.*x/9. - 26720.*x2/9.)*Hm10100 + (-320./3. + 896./(9.*x) + 672.*x + 7904.*x2/9.)*Hm10110 + (3776./9. + 2176./(9.*x) + 12352.*x/9. + 10400.*x2/9.)*Hm10111 + (320./3. + 640.*x/3. + 640.*x2/3.)*Hm101101 + (128. + 256.*x + 256.*x2)*Hm101010 + (64. + 128.*x + 128.*x2)*Hm101011 + (-992./3. - 1984.*x/3. - 2176.*x2/3.)*Hm100100 + (96. + 192.*x + 192.*x2)*Hm100110 + (992./3. + 1984.*x/3. + 1984.*x2/3.)*Hm100111 + (-36568./27. - 60560.*x/27. + 350176.*x2/27.)*H0000 + (832./3. - 1664.*x/3. + 1280.*x2/3.)*H100m1m10 + (-928./3. + 1856.*x/3. - 1664.*x2/3.)*H100m100 + (128. - 256.*x + 128.*x2)*H10m10m10 + (6272./9. - 1280./(9.*x) - 4864.*x/9. - 1472.*x2/3.)*H10m1m10 + (-6208./3. + 12416.*x/3. - 12416.*x2/3.)*H10m1m101 + (-3808./9. + 512./x + 31424.*x/9. - 23264.*x2/9.)*H10m100 + (320. - 640.*x + 640.*x2)*H10m1011 + (142784./27. - 20320./(27.*x) - 198424.*x/27. + 95456.*x2/27.)*H1000 + (-2560./3. + 5120.*x/3. - 5120.*x2/3.)*H1100m10 + (-256./9. + 512./(3.*x) + 15008.*x/9. - 17216.*x2/9.)*H110m10 + (64. - 128.*x + 128.*x2)*H110m101 + (-21812./27. + 8096./(27.*x) + 98512.*x/27. - 3356.*x2)*H1100 + (-14792./27. + 1792./(27.*x) - 18464.*x/27. - 464.*x2/27.)*H1110 + (-848./3. + 1216./(9.*x) + 9424.*x/9. - 5752.*x2/9.)*H1111 + (1624./9. + 448./(9.*x) - 5840.*x/9. + 4384.*x2/9.)*H11101 + (-2752./3. + 5504.*x/3. - 5504.*x2/3.)*H111001 + (2824./9. + 832./(3.*x) + 12064.*x/9. - 16336.*x2/9.)*H11010 + (592./3. + 128./(3.*x) - 1568.*x/3. + 848.*x2/3.)*H11011 + (-608./3. + 1216.*x/3. - 1216.*x2/3.)*H110101 + (-384. + 768.*x - 768.*x2)*H110010 + (-1472./3. + 2944.*x/3. - 2944.*x2/3.)*H110011 + (-640. + 1280.*x - 1280.*x2)*H1010m10 + (-304./3. + 320./(9.*x) + 1664.*x/3. - 6608.*x2/9.)*H10100 + (1520./9. + 512./(3.*x) + 8432.*x/9. - 10352.*x2/9.)*H10110 + (496./9. - 3104.*x/9. + 2960.*x2/9.)*H10111 + (-320./3. + 640.*x/3. - 640.*x2/3.)*H101101 + (-1408./3. + 2816.*x/3. - 2816.*x2/3.)*H101010 + (256./3. - 512.*x/3. + 512.*x2/3.)*H101011 + (-160./3. + 320.*x/3. - 320.*x2/3.)*H100100 + (-256. + 512.*x - 512.*x2)*H100110 + (-1856./3. + 3712.*x/3. - 3712.*x2/3.)*H100111 + (1024./3. + 256.*x2/3.)*H010m1m10 + (1216./3. + 2688.*x - 512.*x2/3.)*H010m100 + (1784./3. - 3712./(9.*x) - 7000.*x/9. + 11584.*x2/9.)*H01000 + (-160. + 7232.*x/3. - 2048.*x2)*H0110m10 + (-1624./3. + 128./(9.*x) + 880.*x/9. - 11872.*x2/9.)*H01100 + (4424./9. + 256./x + 2608.*x/3. - 21088.*x2/9.)*H01110 + (16./3. - 128./(9.*x) - 256.*x/3. + 17824.*x2/9.)*H01111 + (320./3. + 832.*x/3. + 64.*x2)*H011101 + (464. + 4768.*x/3. + 256.*x2/3.)*H011010 + (96. + 832.*x/3. + 64.*x2)*H011011 + (-128.*x/3. + 512.*x2/3.)*H010100 + (272. + 2912.*x/3. + 64.*x2/3.)*H010110 + (-32. + 64.*x - 64.*x2)*H010111 + (680./3. - 11440.*x/3. + 1664.*x2)*H001000 + (-272./3. + 2336.*x/3. + 896.*x2/3.)*H001100 + (2080./3. + 2176.*x + 512.*x2/3.)*H001110 + (-832./3. - 1280.*x/3.)*H001111 + (-2560./3. + 4480.*x + 2560.*x2/3.)*H0m1m1m100 + (-608./3. + 2816.*x/3. - 896.*x2/3.)*H0m1m1000 + (840. - 9008.*x/3. + 1088.*x2/3.)*H0m10000 + (-1280./3. - 2560.*x/3. - 2560.*x2/3.)*Hm10m1m1m10 + (1792./3. + 3584.*x/3. + 3584.*x2/3.)*Hm10m1m100 + (224. + 448.*x + 448.*x2)*Hm10m1000 + (-1664./3. - 3328.*x/3. - 3328.*x2/3.)*Hm1m10m1m10 + (1984./3. + 3968.*x/3. + 3968.*x2/3.)*Hm1m10m100 + (-2048./3. - 4096.*x/3. - 4096.*x2/3.)*Hm1m1m10m10 + (-6160./9. - 256./(3.*x) - 1952.*x/9. + 6784.*x2/9.)*Hm1m1m1m10 + (-1344. - 2688.*x - 2688.*x2)*Hm1m1m1m101 + (-5552./9. + 5888./(9.*x) + 47264.*x/9. + 56416.*x2/9.)*Hm1m1m100 + (128./3. + 256.*x/3. + 256.*x2/3.)*Hm1m1m1010 + (-128. - 256.*x - 256.*x2)*Hm1m1m1011 + (10072./9. + 2752./(9.*x) + 18896.*x/9. + 1616.*x2)*Hm1m1000 + (1664./3. + 3328.*x/3. + 3328.*x2/3.)*Hm1m10100 + (-640./3. - 1280.*x/3. - 1280.*x2/3.)*Hm1m10110 + (-1088./3. - 2176.*x/3. - 2176.*x2/3.)*Hm1m10111 + (1112./9. - 5248./(9.*x) - 28616.*x/9. - 13216.*x2/3.)*Hm10000 + (-2624./3. - 5248.*x/3. - 5440.*x2/3.)*Hm101000 + (320./3. + 640.*x/3. + 256.*x2/3.)*Hm101100 + (448./3. + 896.*x/3. + 896.*x2/3.)*Hm101110 + (-640./3. - 1280.*x/3. - 1280.*x2/3.)*Hm101111 + (416./3. - 10688.*x/9. + 960.*x2)*H00000 + (192. - 384.*x + 640.*x2)*H10m1m1m10 + (-1984./3. + 3968.*x/3. - 4352.*x2/3.)*H10m1m100 + (512./3. - 1024.*x/3. + 1216.*x2/3.)*H10m1000 + (-344. - 1792./(3.*x) - 3576.*x + 4448.*x2)*H10000 + (-192. + 384.*x - 384.*x2)*H110m1m10 + (-1408./3. + 2816.*x/3. - 2816.*x2/3.)*H110m100 + (8./9. + 64./(3.*x) + 1712.*x/9. - 1184.*x2/9.)*H11000 + (-704. + 1408.*x - 1408.*x2)*H1110m10 + (496. + 1280./(3.*x) + 1712.*x - 8960.*x2/3.)*H11100 + (-104./3. + 64./(3.*x) - 1936.*x/3. + 864.*x2)*H11110 + (-1840./9. - 1280./(9.*x) - 2080.*x/9. + 480.*x2)*H11111 + (832./3. - 1664.*x/3. + 1664.*x2/3.)*H111101 + (-1408./3. + 2816.*x/3. - 2816.*x2/3.)*H111010 + (512./3. - 1024.*x/3. + 1024.*x2/3.)*H111011 + (-832./3. + 1664.*x/3. - 1664.*x2/3.)*H110100 + (-384. + 768.*x - 768.*x2)*H110110 + (256./3. - 512.*x/3. + 512.*x2/3.)*H110111 + (128. - 256.*x + 256.*x2)*H101000 + (-224. + 448.*x - 448.*x2)*H101100 + (-288. + 576.*x - 576.*x2)*H101110 + (64./3. - 128.*x/3. + 128.*x2/3.)*H101111 + (-2696./3. - 3760.*x + 320.*x2/3.)*H010000 + (32./3. - 1280.*x/3. + 1600.*x2/3.)*H011000 + (592. + 6496.*x/3. + 448.*x2)*H011100 + (64.*x - 64.*x2)*H011110 + (-640./3. - 2560.*x/3.)*H011111 + (-384. - 768.*x - 768.*x2)*Hm1m1m1m1m10 + (-1888. - 3776.*x - 3776.*x2)*Hm1m1m1m100 + (1088./3. + 2176.*x/3. + 2176.*x2/3.)*Hm1m1m1000 + (1376./3. + 2752.*x/3. + 2752.*x2/3.)*Hm1m10000 + (-416. - 832.*x - 832.*x2)*Hm100000 + (-640. - 3968.*x)*H000000 + (224. - 448.*x + 448.*x2)*H100000 + (1568./3. - 3136.*x/3. + 3136.*x2/3.)*H110000 + (-1088./3. + 2176.*x/3. - 2176.*x2/3.)*H111000 + (-1088./3. + 2176.*x/3. - 2176.*x2/3.)*H111100 + (1216./3. - 2432.*x/3. + 2432.*x2/3.)*H111110 + (560404./81. - 29360./(9.*x) - 2880508.*x/81. + 2515508.*x2/81. + (-1080. - 1008.*x - 13568.*x2/3.)*H00m1 + (-26872./9. - 1280./(9.*x) + 34216.*x/9. - 15344.*x2/9.)*H0m1 + (-260444./27. - 1264./(9.*x) - 286744.*x/27. - 46924.*x2/27.)*Hm1 + (-75716./27. - 256./(3.*x) - 15112.*x/9. - 228388.*x2/9.)*H0 + (-240508./27. + 2816./(9.*x) + 120608.*x/27. + 18880.*x2/27.)*H1 + (-1712./3. + 3328./(3.*x) - 2000.*x - 101072.*x2/9.)*H01 + (5312./3. + 23008.*x/3. - 12416.*x2/3.)*H001 + (736./3. + 4544.*x/3. + 5056.*x2/3.)*H0m1m1 + (-5104./3. + 14560.*x/3. - 1152.*x2)*H0m10 + (1328./3. + 2656.*x/3. + 2656.*x2/3.)*Hm10m1 + (10000./9. + 1088./(9.*x) + 29600.*x/9. + 14176.*x2/9.)*Hm1m1 + (-8168./9. + 896./x + 41312.*x/9. + 72944.*x2/9.)*Hm10 + (7136./3. + 14272.*x/3. + 15040.*x2/3.)*Hm101 + (5272./9. + 512./(3.*x) - 6448.*x/9. - 2736.*x2)*H00 + (-5408./3. + 10816.*x/3. - 11200.*x2/3.)*H10m1 + (320./3. + 8192./(9.*x) + 16088.*x/3. - 46880.*x2/9.)*H10 + (128. + 1472./(9.*x) + 1616.*x/3. - 2624.*x2/9.)*H11 + (-5648./3. + 11296.*x/3. - 11296.*x2/3.)*H101 + (3304./3. + 17552.*x/3. - 896.*x2)*H010 + (16./3. + 7712.*x/3. - 2368.*x2)*H011 + (-2000./3. - 4000.*x/3. - 4000.*x2/3.)*Hm1m1m1 + (-2416./3. - 4832.*x/3. - 4832.*x2/3.)*Hm1m10 + (1728. + 3456.*x + 3520.*x2)*Hm100 + (-5504./3. + 3328.*x)*H000 + (-96. + 192.*x - 128.*x2)*H100 + (-752. + 1504.*x - 1504.*x2)*H110 + (-432. + 864.*x - 864.*x2)*H111)*zeta3 + (-3592./3. + 30880.*x/3. - 64.*x2/3.)*zeta32 + zeta2*(1382422./243. - 96256./(27.*x) - 4021172.*x/81. + 3638581.*x2/243. + (-7720./3. - 2032.*x/3. - 7616.*x2/3.)*H000m1 + (-10592./3. + 13480.*x/9. + 35824.*x2/9.)*H00m1 + (-7364. - 19456./(27.*x) - 29644.*x/3. - 57400.*x2/27.)*H0m1 + (-1291286./81. - 13180./(9.*x) - 1607152.*x/81. - 434146.*x2/81.)*Hm1 + (101944./81. - 4576./(9.*x) + 817388.*x/81. + 159046.*x2/27.)*H0 + (-403664./81. - 23300./(81.*x) + 117376.*x/81. + 322288.*x2/81.)*H1 + (-90764./27. - 2720./(27.*x) - 85100.*x/27. - 9080.*x2/3.)*H01 + (-4232./3. - 512./(9.*x) + 1544.*x + 3488.*x2/3.)*H001 + (-904. + 1808.*x/3. - 576.*x2)*H0001 + (6032./3. + 4384.*x/3. + 17408.*x2/3.)*H00m1m1 + (-5576./3. + 1520.*x - 4864.*x2)*H00m10 + (304./3. - 160.*x/3. + 2048.*x2/3.)*H0m10m1 + (39008./9. + 1984./(9.*x) - 47072.*x/9. - 1120.*x2/3.)*H0m1m1 + (-3304. + 256./x + 56552.*x/9. + 7504.*x2/9.)*H0m10 + (-416./3. + 64.*x)*H0m101 + (-736./3. - 1472.*x/3. - 1472.*x2/3.)*Hm100m1 + (-1984./9. - 1216./(9.*x) + 3280.*x/9. - 176.*x2/3.)*Hm10m1 + (121856./9. + 640./x + 153392.*x/9. + 38912.*x2/9.)*Hm1m1 + (-215872./27. + 10000./(27.*x) - 257000.*x/27. - 29176.*x2/27.)*Hm10 + (-2944./9. - 512./(9.*x) - 2336.*x/9. + 2240.*x2/9.)*Hm101 + (-128. - 256.*x - 192.*x2)*Hm1001 + (-1636./3. - 59660.*x/27. - 70856.*x2/9.)*H00 + (-1760./3. + 3520.*x/3. - 3712.*x2/3.)*H100m1 + (2816./3. - 1408./(9.*x) - 4864.*x/3. - 9632.*x2/9.)*H10m1 + (-142744./27. + 1904./(27.*x) + 106748.*x/27. - 2608.*x2/27.)*H10 + (12080./27. - 5120./(27.*x) - 25768.*x/27. + 3680.*x2/9.)*H11 + (584./9. + 640./(9.*x) + 3728.*x/9. - 432.*x2)*H101 + (-64. + 128.*x - 128.*x2)*H1001 + (640./3. - 1792.*x/3. + 896.*x2/3.)*H010m1 + (-9460./9. + 1024./(3.*x) - 12176.*x/9. - 24752.*x2/9.)*H010 + (2920./9. - 64./(3.*x) + 2912.*x/9. - 6320.*x2/9.)*H011 + (96. + 1216.*x/3. - 128.*x2/3.)*H0101 + (904./3. + 2704.*x - 3712.*x2/3.)*H0010 + (848./3. - 736.*x/3.)*H0011 + (-128. - 2048.*x - 5632.*x2/3.)*H0m1m1m1 + (448./3. + 5248.*x/3. + 1920.*x2)*H0m1m10 + (-568. + 2192.*x/3. - 3328.*x2/3.)*H0m100 + (-2048./3. - 4096.*x/3. - 4096.*x2/3.)*Hm10m1m1 + (288. + 576.*x + 576.*x2)*Hm10m10 + (-2240./3. - 4480.*x/3. - 4480.*x2/3.)*Hm1m10m1 + (-6680./9. - 1664./(9.*x) - 31216.*x/9. - 5888.*x2/3.)*Hm1m1m1 + (-144. + 6496.*x/3. + 1872.*x2)*Hm1m10 + (-160./3. - 320.*x/3. - 320.*x2/3.)*Hm1m101 + (-1808./9. + 2624./(9.*x) + 2696.*x/9. + 13936.*x2/9.)*Hm100 + (2432./3. + 4864.*x/3. + 5248.*x2/3.)*Hm1010 + (-32./3. - 64.*x/3. + 320.*x2/3.)*Hm1011 + (3904./9. - 9200.*x/9. - 3200.*x2)*H000 + (6496./3. - 12992.*x/3. + 13376.*x2/3.)*H10m1m1 + (-5312./3. + 10624.*x/3. - 10624.*x2/3.)*H10m10 + (-3040./9. + 1472./(3.*x) + 30440.*x/9. - 25088.*x2/9.)*H100 + (-160. + 320.*x - 320.*x2)*H110m1 + (-5480./9. - 448./(9.*x) + 928.*x/9. + 640.*x2)*H110 + (-1568./3. - 64./(9.*x) + 2272.*x/3. - 992.*x2/9.)*H111 + (-224./3. + 448.*x/3. - 448.*x2/3.)*H1101 + (-384. + 768.*x - 768.*x2)*H1010 + (-320./3. + 640.*x/3. - 640.*x2/3.)*H1011 + (1640./3. + 2928.*x - 832.*x2/3.)*H0100 + (-304. - 1376.*x/3. - 1216.*x2/3.)*H0110 + (-320./3. - 832.*x/3. - 64.*x2)*H0111 + (1152. + 2304.*x + 2304.*x2)*Hm1m1m1m1 + (-3520./3. - 7040.*x/3. - 7040.*x2/3.)*Hm1m1m10 + (352. + 704.*x + 704.*x2)*Hm1m100 + (1808./3. + 3616.*x/3. + 3520.*x2/3.)*Hm1000 + (-48. + 1888.*x + 704.*x2)*H0000 + (-112. + 224.*x - 256.*x2)*H1000 + (-96. + 192.*x - 192.*x2)*H1100 + (224. - 448.*x + 448.*x2)*H1110 + (-256./3. + 512.*x/3. - 512.*x2/3.)*H1111 + (-26288./9. + 1792./(9.*x) + 11696.*x - 21280.*x2/9. + (-3760./3. - 7520.*x/3. - 8000.*x2/3.)*Hm1 + (-5344./3. + 9664.*x/3. - 3648.*x2)*H0 + (-10192./3. + 20384.*x/3. - 20288.*x2/3.)*H1)*zeta3) + (-48373./27. - 11008./(3.*x) - 1019518.*x/27. - 43298.*x2/3. + (-7850./3. + 27124.*x/3. - 2384.*x2/3.)*H0m1 + (-18196./9. + 12832./(9.*x) + 77938.*x/9. + 126872.*x2/9.)*Hm1 + (-2338./3. - 1504./(9.*x) - 15544.*x/3. - 17492.*x2/9.)*H0 + (-686. - 192./x - 508.*x/3. + 6440.*x2/3.)*H1 + (-616. - 144.*x - 4960.*x2/3.)*H01 + (-6208./3. - 12416.*x/3. - 12416.*x2/3.)*Hm1m1 + (6368./3. + 12736.*x/3. + 13144.*x2/3.)*Hm10 + (-7840./3. + 1040.*x/3. - 720.*x2)*H00 + (1604./3. - 3208.*x/3. + 3160.*x2/3.)*H10 + (-32. + 64.*x - 64.*x2)*H11)*zeta4 + (-15740./9. - 5152./(3.*x) - 369356.*x/9. + 20896.*x2/3. + (14648./3. + 29296.*x/3. + 29728.*x2/3.)*Hm1 + (-12280./3. - 28424.*x/3.)*H0 + (16720./3. - 33440.*x/3. + 33392.*x2/3.)*H1)*zeta5 + (-39169./6. - 186931.*x/9. - 38308.*x2/9.)*zeta6)
           + CA * CA * CF * _nf * (4759261./729. - 823586./(243.*x) - 109535525.*x/1458. + 34593667.*x2/486. + (-2186909./486. - 13688./(27.*x) - 1999793.*x/81. - 30148673.*x2/729.)*H0 + (-1645337./486. + 2241098./(729.*x) - 289343.*x/81. + 2854975.*x2/729.)*H1 + (1907794./243. + 190216./(243.*x) - 2445620.*x/243. + 6497819.*x2/243.)*H01 + (-226658./81. + 32./(3.*xm1) + 906788.*x/27. - 2143654.*x2/81.)*H001 + (63940./27. - 32./(3.*xm12) + 131996.*x/27. + 436216.*x2/27.)*H0001 + (-7888./9. - 1688.*x/9. + 31280.*x2/9.)*H00001 + (2656./3. - 9856.*x/3. + 1344.*x2)*H000001 + (-736./3. + 1472.*x/3. - 640.*x2)*H0000m10 + (-6656./3. + 12208.*x/9. - 13952.*x2/3.)*H000m10 + (-608./3. + 3392.*x/3. - 17792.*x2/3.)*H000m101 + (-1792./27. - 33320.*x/27. - 32120.*x2/27. - 32./(3.*xp12))*H00m10 + (-39872./9. + 61376.*x/9. - 102560.*x2/9.)*H00m101 + (-10624./3. - 864.*x - 45824.*x2/3.)*H00m1001 + (-60200./27. - 617984.*x/27. - 60716.*x2/9. - 32./(3.*xp1))*H0m10 + (-394432./27. + 64./(3.*xm12) - 759728.*x/27. + 114056.*x2/27.)*H0m101 + (-90020./9. + 37384.*x/9. - 130384.*x2/9.)*H0m1001 + (-1744. - 15136.*x/3. - 15104.*x2/3.)*H0m10001 + (-2783./27. + 30584./(27.*x) + 345034.*x/27. + 133786.*x2/9.)*Hm10 + (-2837380./81. - 64./(3.*xm1) - 336./x - 2546096.*x/81. + 256420.*x2/81.)*Hm101 + (-194984./9. + 29888./(27.*x) - 174580.*x/9. + 38684.*x2/27.)*Hm1001 + (-37376./9. - 6400./(9.*x) - 99856.*x/9. - 63296.*x2/9.)*Hm10001 + (-576. - 1152.*x - 1152.*x2)*Hm100001 + (1756675./243. - 2905646.*x/243. + 2056889.*x2/81.)*H00 + (472759./81. - 468680./(243.*x) - 390398.*x/27. + 2595329.*x2/243.)*H10 + (271412./81. - 666244./(243.*x) - 1931336.*x/81. + 5727907.*x2/243.)*H11 + (64148./81. + 34672./(81.*x) + 50588.*x/81. - 12770.*x2/9.)*H101 + (-18392./3. + 4208./(27.*x) + 51416.*x/9. - 42140.*x2/27.)*H1001 + (-18760./9. + 896./(9.*x) + 25328.*x/9. + 7520.*x2/9.)*H10001 + (2368./3. - 4736.*x/3. + 4736.*x2/3.)*H100001 + (4594./81. - 35056./(81.*x) - 208772.*x/81. - 456746.*x2/27.)*H010 + (-80330./81. - 6320./(9.*x) - 960716.*x/81. - 144148.*x2/9.)*H011 + (36188./27. + 2240./(9.*x) + 38528.*x/27. - 29456.*x2/27.)*H0101 + (-16448./9. + 1792./(9.*x) + 352.*x + 16592.*x2/9.)*H01001 + (544./3. - 5888.*x/3. + 4288.*x2/3.)*H010001 + (10268./3. - 16120.*x/9. + 318428.*x2/27.)*H0010 + (99524./27. - 86884.*x/27. + 181864.*x2/27.)*H0011 + (368./3. + 5792.*x/3. - 11104.*x2/9.)*H00101 + (-1696./3. + 5632.*x2/3.)*H001001 + (5872./9. + 12872.*x/9. + 9968.*x2/3.)*H00010 + (3796./3. + 2488.*x/3. + 22016.*x2/9.)*H00011 + (-16./3. - 800.*x + 1664.*x2/3.)*H000101 + (3160./3. - 9200.*x/3. + 5504.*x2/3.)*H000010 + (3424./3. - 2976.*x + 8704.*x2/3.)*H000011 + (3328./3. + 256.*x + 19712.*x2/3.)*H000m1m10 + (-2128./3. - 96.*x - 18752.*x2/3.)*H000m100 + (-800./3. + 1792.*x/3. + 1408.*x2/3.)*H00m10m10 + (57328./9. + 59792.*x/9. + 90560.*x2/9.)*H00m1m10 + (26144./3. - 1792.*x + 78848.*x2/3.)*H00m1m101 + (-58360./9. - 4184.*x/9. - 35024.*x2/3.)*H00m100 + (1280./3. - 2624.*x/3. - 4864.*x2/3.)*H00m1010 + (96. + 448.*x - 2048.*x2)*H00m1011 + (4768./3. + 1856.*x + 14720.*x2/3.)*H0m100m10 + (5384./9. + 112.*x + 33152.*x2/9.)*H0m10m10 + (3296. + 8000.*x/3. + 8320.*x2)*H0m10m101 + (130912./9. - 151096.*x/9. - 39488.*x2/27.)*H0m1m10 + (191576./9. - 173488.*x/9. + 92096.*x2/9.)*H0m1m101 + (3888. + 19936.*x/3. + 11008.*x2)*H0m1m1001 + (-411152./27. + 32./(3.*xm12) - 197980.*x/27. + 158476.*x2/27.)*H0m100 + (568./3. - 37904.*x/9. - 59680.*x2/9.)*H0m1010 + (6752./9. - 4288.*x - 4896.*x2)*H0m1011 + (-160. - 320.*x - 256.*x2)*H0m10101 + (-1984./3. - 12224.*x/3. - 8768.*x2/3.)*H0m10010 + (-2048./3. - 9856.*x/3. - 1856.*x2)*H0m10011 + (224./3. + 448.*x/3. + 448.*x2/3.)*Hm1000m10 + (31232./9. - 512./(9.*x) + 62560.*x/9. + 19280.*x2/9.)*Hm100m10 + (1600./3. + 3200.*x/3. + 3200.*x2/3.)*Hm100m101 + (14840./27. - 1120./(3.*x) - 39080.*x/27. - 46712.*x2/27.)*Hm10m10 + (51104./9. - 2048./(9.*x) + 95392.*x/9. + 36032.*x2/9.)*Hm10m101 + (8320./3. + 16640.*x/3. + 16640.*x2/3.)*Hm10m1001 + (270628./9. + 9088./(27.*x) + 248080.*x/9. - 15796.*x2/9.)*Hm1m10 + (1361216./27. - 2752./(3.*x) + 1210408.*x/27. - 125432.*x2/27.)*Hm1m101 + (61792./9. + 704./(3.*x) + 141584.*x/9. + 78320.*x2/9.)*Hm1m1001 + (7168./3. + 14336.*x/3. + 14336.*x2/3.)*Hm1m10001 + (-2909912./81. - 32./(3.*xm1) - 17864./(27.*x) - 3071368.*x/81. - 197788.*x2/81.)*Hm100 + (23536./9. + 12736./(27.*x) + 31496.*x/9. + 25384.*x2/27.)*Hm1010 + (49328./9. + 17600./(27.*x) + 80480.*x/9. + 96752.*x2/27.)*Hm1011 + (-3616./9. - 1408./(9.*x) - 6752.*x/9. - 1504.*x2/3.)*Hm10101 + (-320./3. - 640.*x/3. - 640.*x2/3.)*Hm101001 + (-1904. - 1792./(3.*x) - 6560.*x - 16816.*x2/3.)*Hm10010 + (-15232./9. - 5504./(9.*x) - 44960.*x/9. - 36736.*x2/9.)*Hm10011 + (-416./3. - 832.*x/3. - 832.*x2/3.)*Hm100101 + (-2752./3. - 5504.*x/3. - 5504.*x2/3.)*Hm100010 + (-2048./3. - 4096.*x/3. - 4096.*x2/3.)*Hm100011 + (-272138./81. + 16./(3.*xm1) + 2962336.*x/81. - 138362.*x2/9. + 16./(3.*xp1))*H000 + (-1184./3. + 2368.*x/3. - 2368.*x2/3.)*H1000m10 + (-10624./9. + 128./(3.*x) + 9152.*x/9. - 4784.*x2/9.)*H100m10 + (-3136. + 6272.*x - 6272.*x2)*H100m101 + (182152./9. + 13504./(27.*x) - 134368.*x/9. - 159520.*x2/27.)*H10m10 + (50464./9. + 1280./(9.*x) - 84800.*x/9. - 3776.*x2/3.)*H10m101 + (-4352. + 8704.*x - 8704.*x2)*H10m1001 + (325922./81. + 3320./(27.*x) - 544324.*x/81. + 165082.*x2/81.)*H100 + (178304./81. + 100256./(81.*x) + 385352.*x/81. - 649918.*x2/81.)*H110 + (260290./81. + 77600./(81.*x) - 228956.*x/81. - 18092.*x2/27.)*H111 + (15500./27. - 400./x - 23008.*x/27. - 3152.*x2/27.)*H1101 + (-20816./9. - 2176./(9.*x) - 9488.*x/9. + 10784.*x2/3.)*H11001 + (2464./3. - 4928.*x/3. + 4928.*x2/3.)*H110001 + (-80./9. - 320./(9.*x) + 11228.*x/9. - 12244.*x2/9.)*H1010 + (3296./9. - 10480./(27.*x) - 5072.*x/3. + 1432.*x2/27.)*H1011 + (-2344./9. + 1600./(9.*x) + 20048.*x/9. - 6928.*x2/3.)*H10101 + (448. - 896.*x + 896.*x2)*H101001 + (12952./9. + 1280./(9.*x) - 14288.*x/9. - 64.*x2)*H10010 + (6064./3. + 832./(3.*x) - 7456.*x/3. + 272.*x2/3.)*H10011 + (224./3. - 448.*x/3. + 448.*x2/3.)*H100101 + (1472./3. - 2944.*x/3. + 2944.*x2/3.)*H100010 + (3584./3. - 7168.*x/3. + 7168.*x2/3.)*H100011 + (-64. - 1152.*x + 1792.*x2/3.)*H0100m10 + (73136./9. + 151136.*x/9. + 6656.*x2/3.)*H010m10 + (2368. - 384.*x + 5248.*x2)*H010m101 + (20224./27. + 2944./(27.*x) - 8132.*x/27. - 67420.*x2/27.)*H0100 + (29308./9. + 3392./(9.*x) + 42664.*x/9. + 128560.*x2/27.)*H0110 + (7720./3. + 9152./(27.*x) + 25952.*x/9. + 2776.*x2)*H0111 + (-16./3. - 128./(3.*x) + 3008.*x/3. - 26320.*x2/9.)*H01101 + (-1040./3. - 5216.*x + 8768.*x2/3.)*H011001 + (-4./3. - 640./(9.*x) + 216.*x + 4496.*x2/9.)*H01010 + (1400./9. + 640./(9.*x) + 16784.*x/9. - 13408.*x2/3.)*H01011 + (128. + 1280.*x - 320.*x2)*H010101 + (2848./3. - 64.*x + 1792.*x2)*H010010 + (4832./3. + 320.*x/3. + 2816.*x2)*H010011 + (9664./3. + 640.*x + 35456.*x2/3.)*H0010m10 + (-5348./9. + 19720.*x/9. + 704.*x2/9.)*H00100 + (3856./9. - 352.*x/3. + 14816.*x2/9.)*H00110 + (632./3. - 12176.*x/9. - 8944.*x2/3.)*H00111 + (384. + 1472.*x/3. - 512.*x2/3.)*H001101 + (-832./3. - 3104.*x/3. - 1024.*x2/3.)*H001010 + (2176./3. + 4672.*x/3. + 128.*x2)*H001011 + (-2480./3. - 5696.*x/3. - 768.*x2)*H000100 + (560./3. - 2464.*x + 1664.*x2/3.)*H000110 + (2944./3. - 640.*x/3. + 1280.*x2)*H000111 + (416./3. + 1216.*x/3. - 256.*x2/3.)*H00m1m1m10 + (11648./3. + 288.*x + 13952.*x2)*H00m1m100 + (-1120./3. - 2944.*x - 19264.*x2/3.)*H00m1000 + (160./3. - 320.*x - 256.*x2)*H0m10m1m10 + (1536. + 3200.*x + 14528.*x2/3.)*H0m10m100 + (64. - 1664.*x/3. - 384.*x2)*H0m1m10m10 + (256./3. - 22144.*x/9. - 23264.*x2/9.)*H0m1m1m10 + (-5504. - 3072.*x - 38656.*x2/3.)*H0m1m1m101 + (101204./9. - 102952.*x/9. + 87728.*x2/9.)*H0m1m100 + (864. + 2880.*x + 9344.*x2/3.)*H0m1m1010 + (544. + 1216.*x + 2560.*x2/3.)*H0m1m1011 + (-41600./9. + 5008.*x - 116240.*x2/9.)*H0m1000 + (-1312./3. + 704.*x/3. - 512.*x2)*H0m10100 + (-352./3. - 3776.*x/3. - 768.*x2)*H0m10110 + (1888./3. - 1216.*x/3. + 3200.*x2/3.)*H0m10111 + (-2432. - 4864.*x - 4864.*x2)*Hm100m1m10 + (5408./3. + 10816.*x/3. + 10816.*x2/3.)*Hm100m100 + (-256. - 512.*x - 512.*x2)*Hm10m10m10 + (-9760./9. - 128./x - 15968.*x/9. - 6176.*x2/9.)*Hm10m1m10 + (-9088./3. - 18176.*x/3. - 18176.*x2/3.)*Hm10m1m101 + (23168./9. + 1216./(9.*x) + 58432.*x/9. + 35792.*x2/9.)*Hm10m100 + (2240./3. + 4480.*x/3. + 4480.*x2/3.)*Hm10m1010 + (-2112. - 4224.*x - 4224.*x2)*Hm1m100m10 + (-3968./3. - 1408./(9.*x) - 2496.*x - 12544.*x2/9.)*Hm1m10m10 + (-2880. - 5760.*x - 5760.*x2)*Hm1m10m101 + (2672./9. + 8480./(27.*x) + 23792.*x/9. + 40016.*x2/27.)*Hm1m1m10 + (-30688./3. + 4864./(9.*x) - 52928.*x/3. - 46688.*x2/9.)*Hm1m1m101 + (-11008./3. - 22016.*x/3. - 22016.*x2/3.)*Hm1m1m1001 + (685864./27. - 9712./(9.*x) + 549524.*x/27. - 109708.*x2/27.)*Hm1m100 + (16672./9. + 2176./(9.*x) + 44576.*x/9. + 10880.*x2/3.)*Hm1m1010 + (10784./9. + 128./x + 18208.*x/9. + 8512.*x2/9.)*Hm1m1011 + (192. + 384.*x + 384.*x2)*Hm1m10101 + (4736./3. + 9472.*x/3. + 9472.*x2/3.)*Hm1m10010 + (1408./3. + 2816.*x/3. + 2816.*x2/3.)*Hm1m10011 + (-239080./27. + 28768./(27.*x) - 168464.*x/27. + 70064.*x2/27.)*Hm1000 + (-13888./3. - 27776.*x/3. - 27776.*x2/3.)*Hm1010m10 + (3776./9. + 256./(9.*x) + 14752.*x/9. + 14096.*x2/9.)*Hm10100 + (-1856./3. - 2432./(9.*x) - 6496.*x/3. - 16736.*x2/9.)*Hm10110 + (4768./9. - 2176./(9.*x) + 2528.*x/9. - 3776.*x2/9.)*Hm10111 + (256. + 512.*x + 512.*x2)*Hm101101 + (256./3. + 512.*x/3. + 512.*x2/3.)*Hm101010 + (896./3. + 1792.*x/3. + 1792.*x2/3.)*Hm101011 + (-608./3. - 1216.*x/3. - 1216.*x2/3.)*Hm100100 + (-1312./3. - 2624.*x/3. - 2624.*x2/3.)*Hm100110 + (1280./3. + 2560.*x/3. + 2560.*x2/3.)*Hm100111 + (66008./27. - 16./(3.*xm12) + 48832.*x/27. + 286688.*x2/27. + 16./(3.*xp12))*H0000 + (3968./3. - 7936.*x/3. + 7936.*x2/3.)*H100m1m10 + (-5984./3. + 11968.*x/3. - 11968.*x2/3.)*H100m100 + (512./3. - 1024.*x/3. + 1024.*x2/3.)*H10m10m10 + (18944./9. + 1024./(9.*x) - 53248.*x/9. + 16096.*x2/3.)*H10m1m10 + (25856./3. - 51712.*x/3. + 51712.*x2/3.)*H10m1m101 + (7088./3. - 896./(9.*x) - 4064.*x - 11440.*x2/9.)*H10m100 + (-320./3. + 640.*x/3. - 640.*x2/3.)*H10m1010 + (-1024./3. + 2048.*x/3. - 2048.*x2/3.)*H10m1011 + (-46288./3. + 16576./(27.*x) + 50692.*x/3. - 63184.*x2/27.)*H1000 + (-12544./9. + 1280./(3.*x) + 4736.*x/9. + 3136.*x2/9.)*H110m10 + (2176. - 4352.*x + 4352.*x2)*H110m101 + (2504. + 352./(27.*x) - 5384.*x/9. - 39484.*x2/27.)*H1100 + (-18608./27. - 2656./(27.*x) + 58720.*x/27. - 1168.*x2/3.)*H1110 + (25636./27. - 12352./(27.*x) - 96224.*x/27. + 26584.*x2/9.)*H1111 + (112./9. + 1088./(9.*x) + 10960.*x/9. - 1280.*x2)*H11101 + (6016./3. - 12032.*x/3. + 12032.*x2/3.)*H111001 + (3376./9. - 320./(9.*x) - 416.*x/9. - 2384.*x2/9.)*H11010 + (-3104./9. + 640./(9.*x) + 7552.*x/9. - 4112.*x2/9.)*H11011 + (-1024./3. + 2048.*x/3. - 2048.*x2/3.)*H110101 + (2080./3. - 4160.*x/3. + 4160.*x2/3.)*H110010 + (4544./3. - 9088.*x/3. + 9088.*x2/3.)*H110011 + (832. - 1664.*x + 1664.*x2)*H1010m10 + (-10528./9. - 64./x + 30368.*x/9. - 16688.*x2/9.)*H10100 + (1288./3. + 128./(3.*x) + 192.*x - 2560.*x2/3.)*H10110 + (4432./9. + 1664./(9.*x) - 5312.*x/9. + 272.*x2/3.)*H10111 + (-1088./3. + 2176.*x/3. - 2176.*x2/3.)*H101101 + (-1120./3. + 2240.*x/3. - 2240.*x2/3.)*H101010 + (-1120./3. + 2240.*x/3. - 2240.*x2/3.)*H101011 + (-544./3. + 1088.*x/3. - 1088.*x2/3.)*H100100 + (1120./3. - 2240.*x/3. + 2240.*x2/3.)*H100110 + (4160./3. - 8320.*x/3. + 8320.*x2/3.)*H100111 + (3008./3. - 7552.*x/3. + 13952.*x2/3.)*H010m1m10 + (2240./3. - 256.*x/3. + 3712.*x2/3.)*H010m100 + (-47092./9. + 1792./(9.*x) - 51968.*x/9. + 25472.*x2/9.)*H01000 + (2368./3. - 7808.*x/3. + 12416.*x2/3.)*H0110m10 + (3368./3. - 512./(9.*x) + 49808.*x/9. - 32.*x2/9.)*H01100 + (-2672./3. - 128./x - 4480.*x/3. + 3328.*x2/9.)*H01110 + (424./9. + 128./(9.*x) - 3632.*x/9. - 36224.*x2/9.)*H01111 + (-784./3. + 1440.*x - 704.*x2)*H011101 + (-192. + 512.*x/3. - 64.*x2)*H011010 + (-640./3. + 2176.*x/3. - 1408.*x2/3.)*H011011 + (-416. + 832.*x - 5312.*x2/3.)*H010100 + (368./3. + 416.*x + 640.*x2/3.)*H010110 + (480. + 704.*x + 1792.*x2/3.)*H010111 + (-9880./3. - 944.*x/3. - 6976.*x2)*H001000 + (-1984./3. - 1984.*x - 7552.*x2/3.)*H001100 + (-480. - 2624.*x/3. - 1792.*x2/3.)*H001110 + (832. + 4736.*x/3. + 1280.*x2/3.)*H001111 + (-1216./3. - 4736.*x/3. - 1408.*x2)*H0m1m1m1m10 + (-7520./3. - 3392.*x - 20032.*x2/3.)*H0m1m1m100 + (2336./3. + 7232.*x + 5440.*x2)*H0m1m1000 + (-1664./3. - 14272.*x/3. - 10112.*x2/3.)*H0m10000 + (-1792. - 3584.*x - 3584.*x2)*Hm10m1m100 + (4832./3. + 9664.*x/3. + 9664.*x2/3.)*Hm10m1000 + (-256./3. - 512.*x/3. - 512.*x2/3.)*Hm1m10m1m10 + (-4960./3. - 9920.*x/3. - 9920.*x2/3.)*Hm1m10m100 + (64./3. + 128.*x/3. + 128.*x2/3.)*Hm1m1m10m10 + (2848. + 1280./(9.*x) + 9536.*x/3. - 2272.*x2/9.)*Hm1m1m1m10 + (11776./3. + 23552.*x/3. + 23552.*x2/3.)*Hm1m1m1m101 + (-14944./3. - 512./(9.*x) - 10240.*x - 43520.*x2/9.)*Hm1m1m100 + (-960. - 1920.*x - 1920.*x2)*Hm1m1m1010 + (1024. + 2048.*x + 2048.*x2)*Hm1m1m1011 + (8816./9. + 1856./(3.*x) + 71296.*x/9. + 72688.*x2/9.)*Hm1m1000 + (128. + 256.*x + 256.*x2)*Hm1m10100 + (1856./3. + 3712.*x/3. + 3712.*x2/3.)*Hm1m10110 + (-1280./3. - 2560.*x/3. - 2560.*x2/3.)*Hm1m10111 + (-14960./9. - 1664./(3.*x) - 65920.*x/9. - 50464.*x2/9.)*Hm10000 + (6688./3. + 13376.*x/3. + 13376.*x2/3.)*Hm101000 + (192. + 384.*x + 384.*x2)*Hm101100 + (256./3. + 512.*x/3. + 512.*x2/3.)*Hm101110 + (1280./3. + 2560.*x/3. + 2560.*x2/3.)*Hm101111 + (-192. - 2720.*x/9. + 960.*x2)*H00000 + (-512./3. + 1024.*x/3. - 1024.*x2/3.)*H10m1m1m10 + (13696./3. - 27392.*x/3. + 27392.*x2/3.)*H10m1m100 + (-6752./3. + 13504.*x/3. - 13504.*x2/3.)*H10m1000 + (-848. + 128./(9.*x) + 2528.*x - 8480.*x2/9.)*H10000 + (7168./3. - 14336.*x/3. + 14336.*x2/3.)*H110m1m10 + (1600./3. - 3200.*x/3. + 3200.*x2/3.)*H110m100 + (-11216./9. - 5056./(9.*x) + 6256.*x/9. + 3488.*x2/3.)*H11000 + (3584./3. - 7168.*x/3. + 7168.*x2/3.)*H1110m10 + (-17744./9. - 896./(3.*x) + 36592.*x/9. - 9184.*x2/9.)*H11100 + (7520./9. + 1088./(9.*x) + 4784.*x/9. - 15616.*x2/9.)*H11110 + (3200./9. + 2560./(9.*x) + 2240.*x/9. - 1600.*x2/3.)*H11111 + (-1088./3. + 2176.*x/3. - 2176.*x2/3.)*H111101 + (-704./3. + 1408.*x/3. - 1408.*x2/3.)*H111010 + (512./3. - 1024.*x/3. + 1024.*x2/3.)*H111011 + (-3232./3. + 6464.*x/3. - 6464.*x2/3.)*H110100 + (-512./3. + 1024.*x/3. - 1024.*x2/3.)*H110110 + (1856./3. - 3712.*x/3. + 3712.*x2/3.)*H110111 + (-1696./3. + 3392.*x/3. - 3392.*x2/3.)*H101000 + (-3232./3. + 6464.*x/3. - 6464.*x2/3.)*H101100 + (-800./3. + 1600.*x/3. - 1600.*x2/3.)*H101110 + (1472./3. - 2944.*x/3. + 2944.*x2/3.)*H101111 + (-544./3. + 1664.*x/3. - 3328.*x2/3.)*H010000 + (-2992./3. - 1568.*x - 2112.*x2)*H011000 + (-1072. + 1504.*x/3. - 2880.*x2)*H011100 + (-112. + 1824.*x - 1856.*x2/3.)*H011110 + (1600./3. + 4480.*x/3.)*H011111 + (2816./3. + 5632.*x/3. + 5632.*x2/3.)*Hm1m1m1m1m10 + (5248./3. + 10496.*x/3. + 10496.*x2/3.)*Hm1m1m1m100 + (-2240. - 4480.*x - 4480.*x2)*Hm1m1m1000 + (1920. + 3840.*x + 3840.*x2)*Hm1m10000 + (-704./3. - 1408.*x/3. - 1408.*x2/3.)*Hm100000 + (320. - 4864.*x/3.)*H000000 + (1216./3. - 2432.*x/3. + 2432.*x2/3.)*H100000 + (-448. + 896.*x - 896.*x2)*H110000 + (-256. + 512.*x - 512.*x2)*H111000 + (-1408. + 2816.*x - 2816.*x2)*H111100 + (-2752./3. + 5504.*x/3. - 5504.*x2/3.)*H111110 + (-42220./27. - 16./xm1 + 116176./(81.*x) - 304256.*x/9. - 1221512.*x2/81. - 32./(3.*xp1) + (6416. - 1824.*x + 62272.*x2/3.)*H00m1 + (138488./9. - 101536.*x/9. + 99488.*x2/9.)*H0m1 + (935804./27. - 3536./(3.*x) + 748096.*x/27. - 155852.*x2/27.)*Hm1 + (35692./9. + 16./xm12 + 2432./(9.*x) - 71060.*x/27. + 300380.*x2/27. - 32./(3.*xp12))*H0 + (663692./27. + 928./(9.*x) - 389008.*x/27. - 251000.*x2/27.)*H1 + (69104./9. - 6016./(9.*x) + 41456.*x/3. + 51488.*x2/9.)*H01 + (10112./3. - 2304.*x + 41920.*x2/3.)*H001 + (-12352./3. - 2112.*x - 27232.*x2/3.)*H0m1m1 + (3968. - 3200.*x/3. + 7552.*x2)*H0m10 + (-6640./3. - 13280.*x/3. - 13280.*x2/3.)*Hm10m1 + (-84208./9. + 2240./(9.*x) - 138032.*x/9. - 12208.*x2/3.)*Hm1m1 + (44464./9. - 6080./(9.*x) + 38240.*x/9. - 5248.*x2)*Hm10 + (-17056./3. - 34112.*x/3. - 34112.*x2/3.)*Hm101 + (-724./3. + 45176.*x/9. - 44176.*x2/9.)*H00 + (6720. - 13440.*x + 13440.*x2)*H10m1 + (17848./9. + 1600./(9.*x) - 32144.*x/9. - 20528.*x2/9.)*H10 + (1888./3. + 9152./(9.*x) + 6800.*x/3. - 41456.*x2/9.)*H11 + (912. - 1824.*x + 1824.*x2)*H101 + (800./3. - 512.*x + 6592.*x2/3.)*H010 + (2080./3. + 2176.*x/3. + 4192.*x2)*H011 + (5344./3. + 10688.*x/3. + 10688.*x2/3.)*Hm1m1m1 + (-1456. - 2912.*x - 2912.*x2)*Hm1m10 + (-1616. - 3232.*x - 3232.*x2)*Hm100 + (992. + 3424.*x/3.)*H000 + (-6704./3. + 13408.*x/3. - 13408.*x2/3.)*H100 + (16./3. - 32.*x/3. + 32.*x2/3.)*H110 + (-1408./3. + 2816.*x/3. - 2816.*x2/3.)*H111)*zeta3 + (3328./3. - 37984.*x/3. + 1104.*x2)*zeta32 + zeta2*(-1907794./243. + 85040./(243.*x) + 5550926.*x/243. - 6497819.*x2/243. + (2272./3. - 3008.*x/3. + 9216.*x2)*H000m1 + (68536./9. - 31480.*x/9. + 49280.*x2/3.)*H00m1 + (590800./27. - 64./(3.*xm12) + 533084.*x/27. - 44600.*x2/9.)*H0m1 + (4055206./81. + 64./(3.*xm1) + 13616./(27.*x) + 3662456.*x/81. - 327502.*x2/81.)*Hm1 + (226658./81. - 16./xm1 - 1524772.*x/27. + 2143654.*x2/81. - 16./(3.*xp1))*H0 + (1153678./81. - 48304./(81.*x) - 1166948.*x/81. + 1624.*x2/3.)*H1 + (160180./27. - 2240./(9.*x) + 188116.*x/27. + 9712.*x2/27.)*H01 + (27560./9. - 47272.*x/9. + 56384.*x2/9.)*H001 + (560. + 672.*x + 8192.*x2/3.)*H0001 + (-25936./3. + 5984.*x/3. - 78976.*x2/3.)*H00m1m1 + (15056./3. + 2528.*x/3. + 64256.*x2/3.)*H00m10 + (-9808./3. - 8480.*x/3. - 8448.*x2)*H0m10m1 + (-191192./9. + 162416.*x/9. - 34576.*x2/3.)*H0m1m1 + (129280./9. - 112448.*x/9. + 156944.*x2/9.)*H0m10 + (-1024./3. - 2816.*x/3. - 6208.*x2/3.)*H0m101 + (-5248./3. - 10496.*x/3. - 10496.*x2/3.)*Hm100m1 + (-55984./9. + 1472./(9.*x) - 103376.*x/9. - 13040.*x2/3.)*Hm10m1 + (-1357208./27. + 29008./(27.*x) - 1174720.*x/27. + 16160.*x2/3.)*Hm1m1 + (865600./27. - 41680./(27.*x) + 705752.*x/27. - 141800.*x2/27.)*Hm10 + (-1952./3. + 640./(3.*x) - 2208.*x - 6544.*x2/3.)*Hm101 + (-1568./3. - 3136.*x/3. - 3136.*x2/3.)*Hm1001 + (-63940./27. + 16./xm12 - 165316.*x/27. - 436216.*x2/27. - 16./(3.*xp12))*H00 + (11392./3. - 22784.*x/3. + 22784.*x2/3.)*H100m1 + (-13664./3. - 256./(3.*x) + 6464.*x + 11824.*x2/3.)*H10m1 + (446176./27. + 2528./(9.*x) - 336260.*x/27. - 60976.*x2/27.)*H10 + (-19508./27. + 15040./(27.*x) + 58696.*x/27. - 16856.*x2/27.)*H11 + (2408./3. - 2176./(9.*x) - 9344.*x/3. + 23872.*x2/9.)*H101 + (3424./3. - 6848.*x/3. + 6848.*x2/3.)*H1001 + (-5600./3. - 2624.*x/3. - 8768.*x2/3.)*H010m1 + (55708./9. - 1792./(9.*x) + 71896.*x/9. + 9968.*x2/9.)*H010 + (-112./3. + 128./(3.*x) - 20096.*x/9. + 37952.*x2/9.)*H011 + (-464./3. - 1440.*x + 448.*x2)*H0101 + (6128./3. + 64.*x/3. + 12800.*x2/3.)*H0010 + (-1360./3. - 288.*x + 640.*x2/3.)*H0011 + (15904./3. + 6848.*x/3. + 36544.*x2/3.)*H0m1m1m1 + (-12752./3. - 8224.*x - 39808.*x2/3.)*H0m1m10 + (7520./3. + 19648.*x/3. + 23360.*x2/3.)*H0m100 + (9088./3. + 18176.*x/3. + 18176.*x2/3.)*Hm10m1m1 + (-9952./3. - 19904.*x/3. - 19904.*x2/3.)*Hm10m10 + (8512./3. + 17024.*x/3. + 17024.*x2/3.)*Hm1m10m1 + (34960./3. - 1408./(3.*x) + 19232.*x + 15184.*x2/3.)*Hm1m1m1 + (-61472./9. - 896./(9.*x) - 150448.*x/9. - 28720.*x2/3.)*Hm1m10 + (3008./3. + 6016.*x/3. + 6016.*x2/3.)*Hm1m101 + (47680./9. + 1984./(3.*x) + 126560.*x/9. + 70544.*x2/9.)*Hm100 + (-6880./3. - 13760.*x/3. - 13760.*x2/3.)*Hm1010 + (-1024./3. - 2048.*x/3. - 2048.*x2/3.)*Hm1011 + (7888./9. + 1544.*x - 31280.*x2/9.)*H000 + (-8704. + 17408.*x - 17408.*x2)*H10m1m1 + (6752. - 13504.*x + 13504.*x2)*H10m10 + (9688./3. - 448./(9.*x) - 17344.*x/3. - 272.*x2/9.)*H100 + (-2944./3. + 5888.*x/3. - 5888.*x2/3.)*H110m1 + (6832./3. + 3392./(9.*x) + 208.*x/3. - 24512.*x2/9.)*H110 + (12704./9. - 192./x - 25264.*x/9. + 10384.*x2/9.)*H111 + (896./3. - 1792.*x/3. + 1792.*x2/3.)*H1101 + (96. - 192.*x + 192.*x2)*H1010 + (1088./3. - 2176.*x/3. + 2176.*x2/3.)*H1011 + (1744./3. + 1376.*x/3. + 3968.*x2/3.)*H0100 + (2128./3. + 10912.*x/3. - 1984.*x2/3.)*H0110 + (176./3. - 1952.*x/3.)*H0111 + (-3456. - 6912.*x - 6912.*x2)*Hm1m1m1m1 + (12832./3. + 25664.*x/3. + 25664.*x2/3.)*Hm1m1m10 + (-10336./3. - 20672.*x/3. - 20672.*x2/3.)*Hm1m100 + (416. + 832.*x + 832.*x2)*Hm1000 + (-2656./3. + 3776.*x - 1344.*x2)*H0000 + (-2848./3. + 5696.*x/3. - 5696.*x2/3.)*H1000 + (704./3. - 1408.*x/3. + 1408.*x2/3.)*H1100 + (-4192./3. + 8384.*x/3. - 8384.*x2/3.)*H1110 + (-320./3. + 640.*x/3. - 640.*x2/3.)*H1111 + (6360. - 2432./(9.*x) - 181024.*x/9. + 138368.*x2/9. + (5584./3. + 11168.*x/3. + 11168.*x2/3.)*Hm1 + (5504./3. - 11136.*x + 10368.*x2)*H0 + (8560. - 17120.*x + 17120.*x2)*H1)*zeta3) + (85999./9. + 16./(3.*xm12) + 7376./(9.*x) + 104291.*x/27. + 241576.*x2/27. - 28./xp12 + (2732. - 23720.*x/3. + 4224.*x2)*H0m1 + (36580./9. - 16432./(9.*x) - 12940.*x/9. - 104198.*x2/9.)*Hm1 + (13549./9. + 128./x + 80806.*x/9. - 11680.*x2/9.)*H0 + (1700. + 10736./(9.*x) + 4100.*x/3. - 64274.*x2/9.)*H1 + (5812./3. + 3160.*x + 10528.*x2/3.)*H01 + (-1336. - 2672.*x - 2672.*x2)*Hm1m1 + (-7612./3. - 15224.*x/3. - 15224.*x2/3.)*Hm10 + (8080./3. - 352.*x + 12848.*x2/3.)*H00 + (-3308./3. + 6616.*x/3. - 6616.*x2/3.)*H10 + (64. - 128.*x + 128.*x2)*H11)*zeta4 + (28034./9. + 2816./(9.*x) + 360380.*x/9. - 32900.*x2/9. + (-20800./3. - 41600.*x/3. - 41600.*x2/3.)*Hm1 + (3364./3. + 4984.*x + 400.*x2)*H0 + (-8496. + 16992.*x - 16992.*x2)*H1)*zeta5 + (-4378./3. + 21562.*x/9. + 25700.*x2/9.)*zeta6)
           + CA * CF * CF * _nf * (10001071./1944. + 28396./(27.*x) + 15104977.*x/972. - 3433997.*x2/162. + (1082978./243. + 841834.*x/243. + 20404.*x2/81.)*H0 + (2259770./243. + 1532./(27.*x) + 481072.*x/243. - 920744.*x2/81.)*H1 + (874769./243. + 2582660.*x/243. - 543302.*x2/81.)*H01 + (242846./81. - 64./(3.*xm1) - 3152164.*x/81. + 2128.*x2)*H001 + (-5120./27. + 64./(3.*xm12) - 49184.*x/3. - 257584.*x2/27.)*H0001 + (2488./3. + 21088.*x/9. + 20944.*x2/9.)*H00001 + (-1712./3. - 1312.*x - 896.*x2/3.)*H000001 + (4480./3. - 1664.*x/3. + 3328.*x2)*H0000m10 + (37160./9. + 2480.*x/9. + 12448.*x2/3.)*H000m10 + (1984. - 768.*x + 6400.*x2)*H000m101 + (146744./27. + 157432.*x/27. + 203504.*x2/27. + 64./(3.*xp12))*H00m10 + (60368./9. - 51104.*x/9. + 97472.*x2/9.)*H00m101 + (14960./3. - 736.*x + 49664.*x2/3.)*H00m1001 + (776996./81. + 2845216.*x/81. + 268616.*x2/81. + 64./(3.*xp1))*H0m10 + (467960./27. - 128./(3.*xm12) + 1228144.*x/27. + 40448.*x2/27.)*H0m101 + (134672./9. - 2768.*x/9. + 158912.*x2/9.)*H0m1001 + (2272./3. + 64.*x/3. + 4736.*x2/3.)*H0m10001 + (1165045./81. - 6640./(9.*x) + 928354.*x/81. - 13720.*x2/3.)*Hm10 + (1022032./27. + 128./(3.*xm1) + 32./(3.*x) + 1022464.*x/27. + 40.*x2/3.)*Hm101 + (871712./27. + 998824.*x/27. + 130168.*x2/27.)*Hm1001 + (41632./9. + 87776.*x/9. + 38144.*x2/9.)*Hm10001 + (-4352./3. - 8704.*x/3. - 8704.*x2/3.)*Hm100001 + (211166./243. - 1225858.*x/243. - 32410.*x2/81.)*H00 + (-783259./243. + 99640./(243.*x) + 2348582.*x/243. - 504274.*x2/81.)*H10 + (89374./243. + 140312./(243.*x) + 2727748.*x/243. - 986006.*x2/81.)*H11 + (-163994./81. - 35792./(81.*x) + 443404.*x/81. - 315128.*x2/81.)*H101 + (90328./27. + 15520./(27.*x) + 52672.*x/27. - 105608.*x2/27.)*H1001 + (26264./9. - 896./(9.*x) - 33424.*x/9. - 2320.*x2/3.)*H10001 + (-1760./3. + 3520.*x/3. - 3520.*x2/3.)*H100001 + (-131984./81. + 219568.*x/81. + 547064.*x2/81.)*H010 + (-21950./81. + 664096.*x/81. + 122852.*x2/81.)*H011 + (-26932./27. + 32288.*x/27. - 49240.*x2/27.)*H0101 + (18808./9. + 15104.*x/9. - 5152.*x2/9.)*H01001 + (992./3. + 1728.*x - 1024.*x2)*H010001 + (-66668./27. - 95192.*x/27. - 181744.*x2/27.)*H0010 + (-35972./27. + 100000.*x/27. - 49016.*x2/9.)*H0011 + (1592./3. + 6512.*x/3. + 58640.*x2/9.)*H00101 + (704./3. - 960.*x - 3328.*x2)*H001001 + (-1808./3. + 3056.*x/3. + 3664.*x2)*H00010 + (-928./9. + 47440.*x/9. + 41696.*x2/9.)*H00011 + (-3232./3. - 7360.*x/3. - 1664.*x2/3.)*H000101 + (-4864./3. - 6976.*x/3. - 6400.*x2/3.)*H000010 + (-6016./3. - 2048.*x - 8320.*x2/3.)*H000011 + (-11744./3. + 448.*x/3. - 30592.*x2/3.)*H000m1m10 + (10192./3. - 1120.*x/3. + 26944.*x2/3.)*H000m100 + (-1600./3. + 3328.*x/3. - 384.*x2)*H00m10m10 + (-29728./3. - 71744.*x/9. - 34048.*x2/3.)*H00m1m10 + (-10592. + 3904.*x - 93440.*x2/3.)*H00m1m101 + (83720./9. + 17168.*x/9. + 6176.*x2)*H00m100 + (-416. + 1856.*x/3. + 512.*x2)*H00m1010 + (-1536. - 2816.*x/3. - 1792.*x2)*H00m1011 + (-5440./3. - 8192.*x/3. - 6272.*x2)*H0m100m10 + (-12592./9. - 6272.*x/3. - 12992.*x2/9.)*H0m10m10 + (-12128./3. - 12992.*x/3. - 28672.*x2/3.)*H0m10m101 + (-184936./9. + 200944.*x/9. - 15904.*x2/9.)*H0m1m10 + (-30208. + 13600.*x - 21856.*x2)*H0m1m101 + (-4048. - 17504.*x/3. - 34688.*x2/3.)*H0m1m1001 + (553256./27. - 64./(3.*xm12) + 371728.*x/27. - 36496.*x2/27.)*H0m100 + (224./3. + 5280.*x + 16576.*x2/3.)*H0m1010 + (-22048./9. + 31552.*x/9. + 11552.*x2/9.)*H0m1011 + (-896. - 768.*x - 6016.*x2/3.)*H0m10101 + (-1520./3. + 1952.*x/3. + 512.*x2)*H0m10010 + (-1600. - 768.*x - 2880.*x2)*H0m10011 + (-3136./3. - 6272.*x/3. - 6272.*x2/3.)*Hm1000m10 + (-5248. - 512./(9.*x) - 36544.*x/3. - 53024.*x2/9.)*Hm100m10 + (-1856./3. - 3712.*x/3. - 3712.*x2/3.)*Hm100m101 + (-45544./27. - 192./x - 64448.*x/27. - 11120.*x2/27.)*Hm10m10 + (-99376./9. - 222656.*x/9. - 122240.*x2/9.)*Hm10m101 + (-9376./3. - 18752.*x/3. - 18752.*x2/3.)*Hm10m1001 + (-3438232./81. + 12160./(27.*x) - 3417800.*x/81. - 29288.*x2/81.)*Hm1m10 + (-1768528./27. - 1799120.*x/27. - 36128.*x2/27.)*Hm1m101 + (-115432./9. - 273920.*x/9. - 161792.*x2/9.)*Hm1m1001 + (-1984./3. - 3968.*x/3. - 3968.*x2/3.)*Hm1m10001 + (3513440./81. + 64./(3.*xm1) + 3952./(27.*x) + 3791332.*x/81. + 306928.*x2/81.)*Hm100 + (-176. + 2480.*x + 7552.*x2/3.)*Hm1010 + (-49328./9. - 48032.*x/9. + 752.*x2/3.)*Hm1011 + (-3424./3. - 2176.*x - 3200.*x2/3.)*Hm10101 + (320./3. + 640.*x/3. + 640.*x2/3.)*Hm101001 + (1048. + 10240.*x/3. + 2912.*x2)*Hm10010 + (-8800./9. - 8864.*x/9. + 928.*x2/9.)*Hm10011 + (-2752./3. - 5504.*x/3. - 5504.*x2/3.)*Hm100101 + (-800. - 1600.*x - 1600.*x2)*Hm100010 + (-4672./3. - 9344.*x/3. - 9344.*x2/3.)*Hm100011 + (13072./27. - 32./(3.*xm1) - 3515014.*x/81. - 94312.*x2/81. - 32./(3.*xp1))*H000 + (640./3. - 1280.*x/3. + 1280.*x2/3.)*H1000m10 + (2176./9. - 512./(9.*x) - 5216.*x/9. + 16192.*x2/9.)*H100m10 + (8704./3. - 17408.*x/3. + 17408.*x2/3.)*H100m101 + (-219544./9. - 384./x + 159184.*x/9. + 71840.*x2/9.)*H10m10 + (-24064./3. + 47488.*x/3. - 2304.*x2)*H10m101 + (5056. - 10112.*x + 10112.*x2)*H10m1001 + (-102178./81. + 368./(81.*x) + 185336.*x/81. - 34120.*x2/81.)*H100 + (-184778./81. - 64880./(81.*x) + 66424.*x/81. + 105352.*x2/81.)*H110 + (-44644./27. - 13648./(27.*x) + 17536.*x/3. - 43196.*x2/9.)*H111 + (-24604./27. + 4768./(9.*x) + 113720.*x/27. - 86888.*x2/27.)*H1101 + (6368./3. + 7744.*x/3. - 4832.*x2)*H11001 + (-2464./3. + 4928.*x/3. - 4928.*x2/3.)*H110001 + (8876./27. + 15296./(27.*x) + 41696.*x/27. - 40480.*x2/27.)*H1010 + (-32248./27. + 14624./(27.*x) + 156248.*x/27. - 118216.*x2/27.)*H1011 + (352./9. - 1792./(9.*x) - 1808.*x/9. + 624.*x2)*H10101 + (-4928./3. + 9856.*x/3. - 9856.*x2/3.)*H101001 + (-6152./3. - 2560./(9.*x) + 7504.*x/3. + 4336.*x2/9.)*H10010 + (-33064./9. - 2432./(9.*x) + 62240.*x/9. - 2208.*x2)*H10011 + (-3008./3. + 6016.*x/3. - 6016.*x2/3.)*H100101 + (-2624./3. + 5248.*x/3. - 5248.*x2/3.)*H100010 + (-2400. + 4800.*x - 4800.*x2)*H100011 + (-1312. + 960.*x - 2816.*x2)*H0100m10 + (-30880./3. - 17312.*x - 31616.*x2/9.)*H010m10 + (-11072./3. + 9088.*x/3. - 9856.*x2)*H010m101 + (9004./9. - 19808.*x/9. + 42416.*x2/9.)*H0100 + (-30772./27. - 89056.*x/27. - 71840.*x2/27.)*H0110 + (-43796./27. + 65224.*x/27. - 31216.*x2/9.)*H0111 + (-704./3. + 4144.*x/9. + 30496.*x2/9.)*H01101 + (-1088./3. + 16384.*x/3. - 14848.*x2/3.)*H011001 + (3200./9. + 9808.*x/9. + 41888.*x2/9.)*H01010 + (-1040./3. + 2576.*x/3. + 30784.*x2/9.)*H01011 + (-848./3. - 3680.*x/3. - 192.*x2)*H010101 + (-3776./3. - 3328.*x/3. - 7552.*x2/3.)*H010010 + (-8176./3. + 1184.*x - 5824.*x2)*H010011 + (-4064. - 3264.*x - 43904.*x2/3.)*H0010m10 + (15968./9. - 5440.*x/3. + 99712.*x2/9.)*H00100 + (5368./9. + 15616.*x/9. + 4080.*x2)*H00110 + (-1552./9. + 37088.*x/9. + 24800.*x2/9.)*H00111 + (-2080./3. - 5504.*x/3. - 512.*x2)*H001101 + (-1360./3. - 8864.*x/3. + 768.*x2)*H001010 + (-2624./3. - 1408.*x - 3712.*x2/3.)*H001011 + (224./3. - 2112.*x + 5056.*x2/3.)*H000100 + (-2912./3. - 6848.*x/3. - 128.*x2/3.)*H000110 + (-4304./3. - 3040.*x/3. - 6272.*x2/3.)*H000111 + (-3328.*x/3. - 3584.*x2/3.)*H00m1m1m10 + (-18352./3. + 12320.*x/3. - 16000.*x2)*H00m1m100 + (7024./3. - 1184.*x + 22336.*x2/3.)*H00m1000 + (-320. - 1664.*x/3. - 768.*x2)*H0m10m1m10 + (-1424. - 1184.*x - 9344.*x2/3.)*H0m10m100 + (-928./3. - 3136.*x/3. - 3200.*x2/3.)*H0m1m10m10 + (4112./9. + 57280.*x/9. + 2656.*x2/3.)*H0m1m1m10 + (7616. + 6528.*x + 46592.*x2/3.)*H0m1m1m101 + (-145432./9. + 73040.*x/9. - 87232.*x2/9.)*H0m1m100 + (-160. - 1600.*x - 2688.*x2)*H0m1m1010 + (3616./3. + 1856.*x/3. + 6656.*x2/3.)*H0m1m1011 + (56744./9. - 13216.*x/3. + 62272.*x2/9.)*H0m1000 + (-2336./3. - 1856.*x/3. - 5888.*x2/3.)*H0m10100 + (-2048./3. - 1024.*x/3. - 1152.*x2)*H0m10110 + (-2528./3. - 1984.*x/3. - 5504.*x2/3.)*H0m10111 + (11200./3. + 22400.*x/3. + 22400.*x2/3.)*Hm100m1m10 + (-2240. - 4480.*x - 4480.*x2)*Hm100m100 + (19264./9. + 1024./(9.*x) + 43328.*x/9. + 2816.*x2)*Hm10m1m10 + (14720./3. + 29440.*x/3. + 29440.*x2/3.)*Hm10m1m101 + (-49928./9. - 120448.*x/9. - 69760.*x2/9.)*Hm10m100 + (-192. - 384.*x - 384.*x2)*Hm10m1010 + (1088. + 2176.*x + 2176.*x2)*Hm10m1011 + (9728./3. + 19456.*x/3. + 19456.*x2/3.)*Hm1m100m10 + (2256. + 512./(9.*x) + 4544.*x + 23360.*x2/9.)*Hm1m10m10 + (4672. + 9344.*x + 9344.*x2)*Hm1m10m101 + (-1312. + 64./x - 1072.*x/3. + 832.*x2)*Hm1m1m10 + (20048. + 42848.*x + 21920.*x2)*Hm1m1m101 + (16672./3. + 33344.*x/3. + 33344.*x2/3.)*Hm1m1m1001 + (-916024./27. - 352./x - 926576.*x/27. - 8624.*x2/27.)*Hm1m100 + (-8560./3. - 22336.*x/3. - 16000.*x2/3.)*Hm1m1010 + (-1696./9. - 10400.*x/9. - 9824.*x2/9.)*Hm1m1011 + (3008./3. + 6016.*x/3. + 6016.*x2/3.)*Hm1m10101 + (-128. - 256.*x - 256.*x2)*Hm1m10010 + (1632. + 3264.*x + 3264.*x2)*Hm1m10011 + (373936./27. + 64./(3.*x) + 368432.*x/27. - 28960.*x2/27.)*Hm1000 + (5376. + 10752.*x + 10752.*x2)*Hm1010m10 + (-21440./9. - 256./(9.*x) - 41632.*x/9. - 20288.*x2/9.)*Hm10100 + (-1856./3. - 2752.*x/3. - 704.*x2/3.)*Hm10110 + (-3232./3. - 5920.*x/3. - 928.*x2)*Hm10111 + (-320. - 640.*x - 640.*x2)*Hm101101 + (-1664./3. - 3328.*x/3. - 3328.*x2/3.)*Hm101010 + (-1088./3. - 2176.*x/3. - 2176.*x2/3.)*Hm101011 + (-672. - 1344.*x - 1344.*x2)*Hm100100 + (-2048./3. - 4096.*x/3. - 4096.*x2/3.)*Hm100110 + (-2464./3. - 4928.*x/3. - 4928.*x2/3.)*Hm100111 + (-13798./27. + 32./(3.*xm12) - 92260.*x/9. + 34976.*x2/9. - 32./(3.*xp12))*H0000 + (-5248./3. + 10496.*x/3. - 10496.*x2/3.)*H100m1m10 + (6208./3. - 12416.*x/3. + 12416.*x2/3.)*H100m100 + (-320. + 640.*x - 640.*x2)*H10m10m10 + (-14432./3. + 37952.*x/3. - 32000.*x2/3.)*H10m1m10 + (-10560. + 21120.*x - 21120.*x2)*H10m1m101 + (-27376./9. + 512./(9.*x) + 49952.*x/9. + 12992.*x2/9.)*H10m100 + (-192. + 384.*x - 384.*x2)*H10m1010 + (-192. + 384.*x - 384.*x2)*H10m1011 + (51824./3. + 7040./(27.*x) - 152488.*x/9. - 6896.*x2/27.)*H1000 + (-1152. + 2304.*x - 2304.*x2)*H1100m10 + (-15968./9. - 2048./(9.*x) + 39040.*x/9. - 18944.*x2/9.)*H110m10 + (-14272./3. + 28544.*x/3. - 28544.*x2/3.)*H110m101 + (-7580./9. + 10112./(27.*x) - 2256.*x + 79360.*x2/27.)*H1100 + (13472./27. + 8512./(27.*x) + 10016.*x/27. - 12304.*x2/9.)*H1110 + (-35392./27. + 8704./(27.*x) + 118424.*x/27. - 11840.*x2/3.)*H1111 + (104./9. - 512./(3.*x) - 1600.*x/9. + 256.*x2/9.)*H11101 + (-3200. + 6400.*x - 6400.*x2)*H111001 + (-4040./9. - 2176./(9.*x) - 4736.*x/9. + 1056.*x2)*H11010 + (3136./9. - 1024./(9.*x) + 4192.*x/9. - 928.*x2)*H11011 + (-1376./3. + 2752.*x/3. - 2752.*x2/3.)*H110101 + (-4000./3. + 8000.*x/3. - 8000.*x2/3.)*H110010 + (-9920./3. + 19840.*x/3. - 19840.*x2/3.)*H110011 + (-5056./3. + 10112.*x/3. - 10112.*x2/3.)*H1010m10 + (26224./9. - 2176./(9.*x) - 75680.*x/9. + 6240.*x2)*H10100 + (-6680./9. - 640./(3.*x) + 5488.*x/9. + 3824.*x2/9.)*H10110 + (-6176./9. - 1664./(9.*x) + 22816.*x/9. - 18368.*x2/9.)*H10111 + (-576. + 1152.*x - 1152.*x2)*H101101 + (224. - 448.*x + 448.*x2)*H101010 + (-3424./3. + 6848.*x/3. - 6848.*x2/3.)*H101011 + (1408./3. - 2816.*x/3. + 2816.*x2/3.)*H100100 + (-2464./3. + 4928.*x/3. - 4928.*x2/3.)*H100110 + (-7360./3. + 14720.*x/3. - 14720.*x2/3.)*H100111 + (-3904./3. + 10880.*x/3. - 4992.*x2)*H010m1m10 + (-5312./3. + 4096.*x/3. - 15232.*x2/3.)*H010m100 + (8064. + 30016.*x/9. + 61696.*x2/9.)*H01000 + (-8704./3. + 7424.*x/3. - 17536.*x2/3.)*H0110m10 + (6952./9. - 9584.*x + 79648.*x2/9.)*H01100 + (4232./9. + 13744.*x/9. + 4096.*x2/3.)*H01110 + (-2680./9. + 9344.*x/9. + 14560.*x2/9.)*H01111 + (-112. - 3296.*x/3. + 896.*x2/3.)*H011101 + (144. - 8032.*x/3. + 3392.*x2/3.)*H011010 + (-1280./3. + 256.*x - 1984.*x2/3.)*H011011 + (3232./3. - 4416.*x + 4160.*x2)*H010100 + (-224. - 5696.*x/3. + 192.*x2)*H010110 + (-1216. + 768.*x - 1984.*x2)*H010111 + (10304./3. - 384.*x + 9536.*x2)*H001000 + (1696./3. - 9280.*x/3. + 12928.*x2/3.)*H001100 + (64./3. - 1728.*x + 896.*x2)*H001110 + (-1072. - 352.*x/3. - 4480.*x2/3.)*H001111 + (128./3. + 7168.*x/3. + 5248.*x2/3.)*H0m1m1m1m10 + (2528. + 4288.*x/3. + 11456.*x2/3.)*H0m1m1m100 + (-1616./3. - 6560.*x/3. - 9664.*x2/3.)*H0m1m1000 + (880./3. + 928.*x + 4288.*x2/3.)*H0m10000 + (-256. - 512.*x - 512.*x2)*Hm10m1m1m10 + (6208./3. + 12416.*x/3. + 12416.*x2/3.)*Hm10m1m100 + (-2432./3. - 4864.*x/3. - 4864.*x2/3.)*Hm10m1000 + (512./3. + 1024.*x/3. + 1024.*x2/3.)*Hm1m10m1m10 + (5024./3. + 10048.*x/3. + 10048.*x2/3.)*Hm1m10m100 + (1216./3. + 2432.*x/3. + 2432.*x2/3.)*Hm1m1m10m10 + (-34064./9. - 512./(9.*x) - 48736.*x/9. - 3808.*x2/3.)*Hm1m1m1m10 + (-22208./3. - 44416.*x/3. - 44416.*x2/3.)*Hm1m1m1m101 + (88496./9. + 256./(3.*x) + 202528.*x/9. + 111712.*x2/9.)*Hm1m1m100 + (1088. + 2176.*x + 2176.*x2)*Hm1m1m1010 + (-4480./3. - 8960.*x/3. - 8960.*x2/3.)*Hm1m1m1011 + (-28952./9. - 95200.*x/9. - 69760.*x2/9.)*Hm1m1000 + (1024. + 2048.*x + 2048.*x2)*Hm1m10100 + (576. + 1152.*x + 1152.*x2)*Hm1m10110 + (2752./3. + 5504.*x/3. + 5504.*x2/3.)*Hm1m10111 + (13048./9. + 640./(9.*x) + 39872.*x/9. + 6368.*x2/3.)*Hm10000 + (-8000./3. - 16000.*x/3. - 16000.*x2/3.)*Hm101000 + (-704./3. - 1408.*x/3. - 1408.*x2/3.)*Hm101100 + (-832./3. - 1664.*x/3. - 1664.*x2/3.)*Hm101110 + (-640./3. - 1280.*x/3. - 1280.*x2/3.)*Hm101111 + (632./3. + 6640.*x/9. + 36416.*x2/9.)*H00000 + (-192. + 384.*x - 384.*x2)*H10m1m1m10 + (-6080. + 12160.*x - 12160.*x2)*H10m1m100 + (2880. - 5760.*x + 5760.*x2)*H10m1000 + (27112./9. - 512./(9.*x) - 65696.*x/9. + 32416.*x2/9.)*H10000 + (-8000./3. + 16000.*x/3. - 16000.*x2/3.)*H110m1m10 + (-7360./3. + 14720.*x/3. - 14720.*x2/3.)*H110m100 + (48152./9. + 896./(9.*x) - 91360.*x/9. + 47360.*x2/9.)*H11000 + (-7232./3. + 14464.*x/3. - 14464.*x2/3.)*H1110m10 + (37072./9. - 1408./(9.*x) - 96896.*x/9. + 19264.*x2/3.)*H11100 + (-9464./9. - 1280./(9.*x) + 8512.*x/9. + 1600.*x2/9.)*H11110 + (-880./9. - 1280./(9.*x) + 1760.*x/9. - 1120.*x2/3.)*H11111 + (-64. + 128.*x - 128.*x2)*H111101 + (1600./3. - 3200.*x/3. + 3200.*x2/3.)*H111010 + (-896. + 1792.*x - 1792.*x2)*H111011 + (5984./3. - 11968.*x/3. + 11968.*x2/3.)*H110100 + (-4480./3. + 8960.*x/3. - 8960.*x2/3.)*H110111 + (5536./3. - 11072.*x/3. + 11072.*x2/3.)*H101000 + (1984. - 3968.*x + 3968.*x2)*H101100 + (128./3. - 256.*x/3. + 256.*x2/3.)*H101110 + (-3136./3. + 6272.*x/3. - 6272.*x2/3.)*H101111 + (4592./3. - 6752.*x/3. + 12992.*x2/3.)*H010000 + (8240./3. - 5600.*x/3. + 15872.*x2/3.)*H011000 + (5536./3. - 5184.*x + 18944.*x2/3.)*H011100 + (16. - 1952.*x + 768.*x2)*H011110 + (-1280./3. - 1280.*x/3.)*H011111 + (-2176./3. - 4352.*x/3. - 4352.*x2/3.)*Hm1m1m1m1m10 + (-6560./3. - 13120.*x/3. - 13120.*x2/3.)*Hm1m1m1m100 + (4736./3. + 9472.*x/3. + 9472.*x2/3.)*Hm1m1m1000 + (-2272./3. - 4544.*x/3. - 4544.*x2/3.)*Hm1m10000 + (-1120./3. - 2240.*x/3. - 2240.*x2/3.)*Hm100000 + (-160. - 64.*x/3.)*H000000 + (800./3. - 1600.*x/3. + 1600.*x2/3.)*H100000 + (6112./3. - 12224.*x/3. + 12224.*x2/3.)*H110000 + (6272./3. - 12544.*x/3. + 12544.*x2/3.)*H111000 + (8896./3. - 17792.*x/3. + 17792.*x2/3.)*H111100 + (1856./3. - 3712.*x/3. + 3712.*x2/3.)*H111110 + (-261058./81. + 32./xm1 - 17536./(27.*x) + 7165192.*x/81. + 1128176.*x2/81. + 64./(3.*xp1) + (-21344./3. + 12224.*x/3. - 21632.*x2)*H00m1 + (-191528./9. + 52592.*x/9. - 149008.*x2/9.)*H0m1 + (-45016. - 32./x - 415264.*x/9. - 12200.*x2/9.)*Hm1 + (-2800. - 32./xm12 + 113164.*x/9. + 247136.*x2/27. + 64./(3.*xp12))*H0 + (-66776./3. - 10880./(27.*x) + 100712.*x/9. + 399800.*x2/27.)*H1 + (-101368./9. - 87136.*x/9. - 45296.*x2/9.)*H01 + (-16160./3. - 6912.*x - 15232.*x2)*H001 + (14752./3. + 9472.*x/3. + 8992.*x2)*H0m1m1 + (-7504./3. - 9568.*x/3. - 7232.*x2)*H0m10 + (3200. + 6400.*x + 6400.*x2)*Hm10m1 + (16320. + 256./(9.*x) + 34096.*x + 151600.*x2/9.)*Hm1m1 + (-20360./3. - 512./(9.*x) - 47584.*x/3. - 56720.*x2/9.)*Hm10 + (16928./3. + 33856.*x/3. + 33856.*x2/3.)*Hm101 + (292./9. - 7576.*x/9. + 3168.*x2)*H00 + (-7744. + 15488.*x - 15488.*x2)*H10m1 + (-54232./9. - 2816./(9.*x) + 73472.*x/9. + 8528.*x2/3.)*H10 + (-20960./3. - 512./x + 25904.*x/3. - 2960.*x2/3.)*H11 + (-1760./3. + 3520.*x/3. - 3520.*x2/3.)*H101 + (-8656./3. - 3616.*x/3. - 5632.*x2)*H010 + (-9184./3. - 5120.*x/3. - 4576.*x2)*H011 + (-4176. - 8352.*x - 8352.*x2)*Hm1m1m1 + (3520. + 7040.*x + 7040.*x2)*Hm1m10 + (3056./3. + 6112.*x/3. + 6112.*x2/3.)*Hm100 + (688./3. - 1472.*x + 2176.*x2/3.)*H000 + (1648. - 3296.*x + 3296.*x2)*H100 + (-5632./3. + 11264.*x/3. - 11264.*x2/3.)*H110 + (-1936./3. + 3872.*x/3. - 3872.*x2/3.)*H111)*zeta3 + (-5084./3. + 14680.*x/3. - 6832.*x2/3.)*zeta32 + zeta2*(-874769./243. - 6640./(9.*x) + 202402.*x/243. + 543302.*x2/81. + (-11824./3. + 2528.*x/3. - 34496.*x2/3.)*H000m1 + (-104960./9. + 15232.*x/9. - 148544.*x2/9.)*H00m1 + (-745364./27. + 128./(3.*xm12) - 926728.*x/27. - 64304.*x2/27.)*H0m1 + (-4785212./81. - 128./(3.*xm1) + 5792./(27.*x) - 4776292.*x/81. - 15724.*x2/81.)*Hm1 + (-242846./81. + 32./xm1 + 5997380.*x/81. - 2128.*x2 + 32./(3.*xp1))*H0 + (-518374./27. + 17552./(81.*x) + 421832.*x/27. + 300484.*x2/81.)*H1 + (-250472./27. - 333704.*x/27. + 25384.*x2/27.)*H01 + (-16456./3. + 16336.*x/9. - 109712.*x2/9.)*H001 + (-880. + 7136.*x/3. - 4544.*x2)*H0001 + (10592. - 13376.*x/3. + 91648.*x2/3.)*H00m1m1 + (-21856./3. + 8768.*x/3. - 24064.*x2)*H00m10 + (11648./3. + 12160.*x/3. + 27520.*x2/3.)*H0m10m1 + (273928./9. - 93760.*x/9. + 66896.*x2/3.)*H0m1m1 + (-187288./9. + 71264.*x/9. - 181216.*x2/9.)*H0m10 + (4640./3. + 7744.*x/3. + 13504.*x2/3.)*H0m101 + (7456./3. + 14912.*x/3. + 14912.*x2/3.)*Hm100m1 + (12112. + 512./(9.*x) + 81440.*x/3. + 134912.*x2/9.)*Hm10m1 + (1750816./27. + 32./x + 1794296.*x/27. + 47360.*x2/27.)*Hm1m1 + (-1223800./27. + 96./x - 1269824.*x/27. - 27968.*x2/27.)*Hm10 + (10640./3. + 25504.*x/3. + 6400.*x2)*Hm101 + (1792. + 3584.*x + 3584.*x2)*Hm1001 + (5120./27. - 32./xm12 + 600088.*x/27. + 257584.*x2/27. + 32./(3.*xp12))*H00 + (-3776. + 7552.*x - 7552.*x2)*H100m1 + (5616. - 9504.*x - 9088.*x2/3.)*H10m1 + (-147472./9. - 18112./(27.*x) + 72776.*x/9. + 207808.*x2/27.)*H10 + (42316./27. - 4480./(9.*x) - 118544.*x/27. + 75656.*x2/27.)*H11 + (-3328./3. + 256./x + 2608.*x - 2032.*x2)*H101 + (-864. + 1728.*x - 1728.*x2)*H1001 + (3040. - 1216.*x + 7360.*x2)*H010m1 + (-7936. - 83600.*x/9. - 17152.*x2/9.)*H010 + (56./9. + 24496.*x/9. - 34480.*x2/9.)*H011 + (1328./3. + 2848.*x/3. + 576.*x2)*H0101 + (-7600./3. - 3680.*x/3. - 12544.*x2/3.)*H0010 + (2080./3. + 1280.*x + 3328.*x2/3.)*H0011 + (-22784./3. - 16000.*x/3. - 14656.*x2)*H0m1m1m1 + (5344. + 19648.*x/3. + 13952.*x2)*H0m1m10 + (-2320. - 5600.*x/3. - 18368.*x2/3.)*H0m100 + (-15104./3. - 30208.*x/3. - 30208.*x2/3.)*Hm10m1m1 + (3968. + 7936.*x + 7936.*x2)*Hm10m10 + (-13760./3. - 27520.*x/3. - 27520.*x2/3.)*Hm1m10m1 + (-197464./9. - 256./(9.*x) - 410000.*x/9. - 67664.*x2/3.)*Hm1m1m1 + (133568./9. - 256./(3.*x) + 313888.*x/9. + 182944.*x2/9.)*Hm1m10 + (-2336. - 4672.*x - 4672.*x2)*Hm1m101 + (-64160./9. - 139984.*x/9. - 56560.*x2/9.)*Hm100 + (8224./3. + 16448.*x/3. + 16448.*x2/3.)*Hm1010 + (224. + 448.*x + 448.*x2)*Hm1011 + (-2488./3. - 18608.*x/9. - 20944.*x2/9.)*H000 + (10464. - 20928.*x + 20928.*x2)*H10m1m1 + (-7904. + 15808.*x - 15808.*x2)*H10m10 + (-16264./3. + 896./(9.*x) + 28544.*x/3. - 11456.*x2/9.)*H100 + (3424. - 6848.*x + 6848.*x2)*H110m1 + (-37240./9. - 256./(3.*x) + 16736.*x/9. + 22336.*x2/9.)*H110 + (-1904. + 1792./(9.*x) + 8656.*x/3. - 5968.*x2/9.)*H111 + (544. - 1088.*x + 1088.*x2)*H1101 + (800. - 1600.*x + 1600.*x2)*H1010 + (448. - 896.*x + 896.*x2)*H1011 + (-5680./3. + 352.*x/3. - 3520.*x2)*H0100 + (-2800./3. - 14240.*x/3. + 2560.*x2)*H0110 + (400./3. - 96.*x + 576.*x2)*H0111 + (7040. + 14080.*x + 14080.*x2)*Hm1m1m1m1 + (-6560. - 13120.*x - 13120.*x2)*Hm1m1m10 + (8576./3. + 17152.*x/3. + 17152.*x2/3.)*Hm1m100 + (3104./3. + 6208.*x/3. + 6208.*x2/3.)*Hm1000 + (1712./3. + 2272.*x/3. + 896.*x2/3.)*H0000 + (512./3. - 1024.*x/3. + 1024.*x2/3.)*H1000 + (-1376. + 2752.*x - 2752.*x2)*H1100 + (6592./3. - 13184.*x/3. + 13184.*x2/3.)*H1110 + (1280./3. - 2560.*x/3. + 2560.*x2/3.)*H1111 + (-61136./9. + 1280./(9.*x) + 131840.*x/9. - 40256.*x2/3. + (-2128./3. - 4256.*x/3. - 4256.*x2/3.)*Hm1 + (-2544. + 26560.*x/3. - 35776.*x2/3.)*H0 + (-21200./3. + 42400.*x/3. - 42400.*x2/3.)*H1)*zeta3) + (-21554./27. - 32./(3.*xm12) + 1216./(3.*x) + 198563.*x/27. + 5242.*x2/9. + 56./xp12 + (-11276./3. - 5528.*x - 30832.*x2/3.)*H0m1 + (-51286./9. - 2048./(9.*x) - 109976.*x/9. - 41020.*x2/9.)*Hm1 + (28355./9. - 6290.*x/3. + 116356.*x2/9.)*H0 + (-18760./3. - 832./x + 7420.*x + 3248.*x2)*H1 + (-15460./3. - 4648.*x/3. - 26656.*x2/3.)*H01 + (16952./3. + 33904.*x/3. + 33904.*x2/3.)*Hm1m1 + (-5464./3. - 10928.*x/3. - 10928.*x2/3.)*Hm10 + (-7216./3. - 6160.*x - 1120.*x2)*H00 + (-392./3. + 784.*x/3. - 784.*x2/3.)*H10 + (-3408. + 6816.*x - 6816.*x2)*H11)*zeta4 + (-5624./9. + 256./x - 44972.*x - 12776.*x2/9. + (13912./3. + 27824.*x/3. + 27824.*x2/3.)*Hm1 + (420. - 9016.*x/3. + 1424.*x2)*H0 + (5968. - 11936.*x + 11936.*x2)*H1)*zeta5 + (24178./9. - 29426.*x/3. + 35720.*x2/9.)*zeta6)
           + CF * CF * CF * _nf * (32927./24. + 5507.*x/12. - 5560.*x2/3. + (7429./6. + 19040.*x/3. - 686.*x2/3.)*H0 + (-26303./6. + 13832.*x/3. - 686.*x2/3.)*H1 + (-41./3. - 20326.*x/3. + 9188.*x2/3.)*H01 + (2176./3. + 32./(3.*xm1) + 23136.*x + 8040.*x2)*H001 + (1080. - 32./(3.*xm12) + 26752.*x/3. + 33872.*x2/3.)*H0001 + (616./3. + 1792.*x/3. + 25312.*x2/3.)*H00001 + (1168./3. + 32.*x + 9344.*x2/3.)*H000001 + (-3040./3. - 448.*x/3. - 4352.*x2)*H0000m10 + (-7472./3. - 1984.*x/3. - 19712.*x2/3.)*H000m10 + (-5632./3. - 512.*x/3. - 18944.*x2/3.)*H000m101 + (-14704./3. - 3664.*x - 6208.*x2 - 32./(3.*xp12))*H00m10 + (-12736./3. + 1664.*x/3. - 26048.*x2/3.)*H00m101 + (-13312./3. - 4096.*x/3. - 40832.*x2/3.)*H00m1001 + (-27896./3. - 48880.*x/3. - 3248.*x2 - 32./(3.*xp1))*H0m10 + (-9376. + 64./(3.*xm12) - 79936.*x/3. - 14720.*x2/3.)*H0m101 + (-30176./3. - 19072.*x/3. - 42848.*x2/3.)*H0m1001 + (-7168./3. - 7936.*x/3. - 5888.*x2)*H0m10001 + (-16296. - 54776.*x/3. - 1928.*x2)*Hm10 + (-17168. - 64./(3.*xm1) - 20160.*x - 8816.*x2/3.)*Hm101 + (-61024./3. - 80992.*x/3. - 7136.*x2)*Hm1001 + (-4896. - 33344.*x/3. - 17024.*x2/3.)*Hm10001 + (-1280./3. - 2560.*x/3. - 2560.*x2/3.)*Hm100001 + (2741./3. + 20642.*x/3. + 3104.*x2)*H00 + (22543./3. - 8598.*x + 1176.*x2)*H10 + (8621./3. - 5716.*x + 9188.*x2/3.)*H11 + (636. - 5280.*x + 15304.*x2/3.)*H101 + (4040./3. - 15760.*x/3. + 12464.*x2/3.)*H1001 + (-736. - 1248.*x + 8288.*x2/3.)*H10001 + (3328./3. - 6656.*x/3. + 6656.*x2/3.)*H100001 + (12488./3. + 7964.*x/3. + 10024.*x2/3.)*H010 + (4190./3. - 340.*x + 3728.*x2)*H011 + (936. - 15056.*x/3. + 9152.*x2/3.)*H0101 + (752./3. - 4672.*x/3. + 11456.*x2/3.)*H01001 + (1568./3. - 3008.*x + 9472.*x2/3.)*H010001 + (7628./3. - 24.*x + 7568.*x2)*H0010 + (3488./3. - 12320.*x/3. + 14944.*x2/3.)*H0011 + (1184./3. - 2496.*x + 5248.*x2/3.)*H00101 + (1856./3. - 6400.*x/3. + 4992.*x2)*H001001 + (3520./3. + 1568.*x/3. + 19424.*x2/3.)*H00010 + (2488./3. - 7808.*x/3. + 13888.*x2/3.)*H00011 + (2944./3. - 6400.*x/3. + 3456.*x2)*H000101 + (3104./3. - 576.*x + 13952.*x2/3.)*H000010 + (3632./3. - 5728.*x/3. + 4992.*x2)*H000011 + (8512./3. + 2176.*x/3. + 8448.*x2)*H000m1m10 + (-2592. - 1984.*x/3. - 9600.*x2)*H000m100 + (4352./3. + 1280.*x/3. + 3328.*x2)*H00m10m10 + (5984. + 3072.*x + 24320.*x2/3.)*H00m1m10 + (18752./3. - 2944.*x/3. + 51200.*x2/3.)*H00m1m101 + (-5616. - 5056.*x/3. - 27040.*x2/3.)*H00m100 + (-2432./3. - 3328.*x/3. - 3328.*x2)*H00m1010 + (-704./3. + 128.*x/3. - 4352.*x2/3.)*H00m1011 + (4672./3. + 2176.*x + 4608.*x2)*H0m100m10 + (6272./3. + 5248.*x/3. + 6400.*x2/3.)*H0m10m10 + (3776. + 11392.*x/3. + 22784.*x2/3.)*H0m10m101 + (34880./3. - 21344.*x/3. + 1248.*x2)*H0m1m10 + (46720./3. - 448.*x/3. + 14208.*x2)*H0m1m101 + (15616./3. + 18688.*x/3. + 36736.*x2/3.)*H0m1m1001 + (-12016. + 32./(3.*xm12) - 13744.*x - 14128.*x2/3.)*H0m100 + (-5056./3. - 13568.*x/3. - 5120.*x2)*H0m1010 + (-320./3. - 2880.*x - 1856.*x2)*H0m1011 + (64. + 128.*x + 256.*x2)*H0m10101 + (-3424./3. - 6080.*x/3. - 12160.*x2/3.)*H0m10010 + (-1408./3. - 2048.*x/3. - 4480.*x2/3.)*H0m10011 + (3712./3. + 7424.*x/3. + 7424.*x2/3.)*Hm1000m10 + (10144./3. + 24448.*x/3. + 13120.*x2/3.)*Hm100m10 + (4480./3. + 8960.*x/3. + 8960.*x2/3.)*Hm100m101 + (10592./3. + 15424.*x/3. + 6272.*x2/3.)*Hm10m10 + (7584. + 51712.*x/3. + 29248.*x2/3.)*Hm10m101 + (12736./3. + 25472.*x/3. + 25472.*x2/3.)*Hm10m1001 + (65584./3. + 73888.*x/3. + 3248.*x2)*Hm1m10 + (95744./3. + 108736.*x/3. + 14720.*x2/3.)*Hm1m101 + (31328./3. + 73216.*x/3. + 42848.*x2/3.)*Hm1m1001 + (2944. + 5888.*x + 5888.*x2)*Hm1m10001 + (-21808. - 32./(3.*xm1) - 26192.*x - 13216.*x2/3.)*Hm100 + (-9824./3. - 19456.*x/3. - 10016.*x2/3.)*Hm1010 + (320./3. - 1152.*x - 4160.*x2/3.)*Hm1011 + (160. + 384.*x + 256.*x2)*Hm10101 + (-1024./3. - 2048.*x/3. - 2048.*x2/3.)*Hm101001 + (-7568./3. - 18560.*x/3. - 3904.*x2)*Hm10010 + (-3392./3. - 7616.*x/3. - 1472.*x2)*Hm10011 + (128./3. + 256.*x/3. + 256.*x2/3.)*Hm100101 + (-2240./3. - 4480.*x/3. - 4480.*x2/3.)*Hm100010 + (-256. - 512.*x - 512.*x2)*Hm100011 + (490. + 16./(3.*xm1) + 23870.*x + 17440.*x2/3. + 16./(3.*xp1))*H000 + (-2816./3. + 5632.*x/3. - 5632.*x2/3.)*H1000m10 + (-1312. + 8512.*x/3. - 6592.*x2/3.)*H100m10 + (-1664. + 3328.*x - 3328.*x2)*H100m101 + (20080./3. - 10336.*x/3. - 12352.*x2/3.)*H10m10 + (3264. - 6400.*x + 3200.*x2/3.)*H10m101 + (-2560. + 5120.*x - 5120.*x2)*H10m1001 + (-310./3. - 4312.*x/3. + 1408.*x2)*H100 + (952./3. - 9512.*x/3. + 10024.*x2/3.)*H110 + (-146./3. - 9556.*x/3. + 3728.*x2)*H111 + (1328. - 11152.*x/3. + 9152.*x2/3.)*H1101 + (-2848./3. - 7936.*x/3. + 11456.*x2/3.)*H11001 + (4672./3. - 9344.*x/3. + 9344.*x2/3.)*H110001 + (6176./3. - 15680.*x/3. + 12688.*x2/3.)*H1010 + (1384. - 12704.*x/3. + 10784.*x2/3.)*H1011 + (192. - 6688.*x/3. + 6016.*x2/3.)*H10101 + (6464./3. - 12928.*x/3. + 12928.*x2/3.)*H101001 + (1232. - 12512.*x/3. + 7712.*x2/3.)*H10010 + (1808. - 16384.*x/3. + 9472.*x2/3.)*H10011 + (1792. - 3584.*x + 3584.*x2)*H100101 + (4672./3. - 9344.*x/3. + 9344.*x2/3.)*H100010 + (6656./3. - 13312.*x/3. + 13312.*x2/3.)*H100011 + (-1408./3. + 2048.*x/3. - 1280.*x2)*H0100m10 + (2816. + 19520.*x/3. + 128.*x2/3.)*H010m10 + (1280. - 1024.*x + 11008.*x2/3.)*H010m101 + (-220./3. - 5416.*x/3. + 1760.*x2/3.)*H0100 + (1648./3. - 9728.*x/3. + 4592.*x2/3.)*H0110 + (1636./3. - 10720.*x/3. + 1632.*x2)*H0111 + (1472./3. - 3040.*x/3. + 2336.*x2/3.)*H01101 + (896. - 13312.*x/3. + 4224.*x2)*H011001 + (2128./3. - 5344.*x/3. + 1088.*x2)*H01010 + (592. - 5408.*x/3. + 1088.*x2)*H01011 + (2528./3. - 5056.*x/3. + 5888.*x2/3.)*H010101 + (3776./3. - 6784.*x/3. + 10880.*x2/3.)*H010010 + (1824. - 9152.*x/3. + 4608.*x2)*H010011 + (3008./3. + 2176.*x + 3840.*x2)*H0010m10 + (-1184./3. - 640.*x/3. - 3808.*x2/3.)*H00100 + (1216./3. - 1376.*x + 5120.*x2/3.)*H00110 + (1384./3. - 6848.*x/3. + 4288.*x2/3.)*H00111 + (2464./3. - 1600.*x + 6656.*x2/3.)*H001101 + (896. - 1920.*x + 7936.*x2/3.)*H001010 + (992. - 1984.*x + 2816.*x2)*H001011 + (736./3. - 832.*x + 5888.*x2/3.)*H000100 + (3008./3. - 1920.*x + 2944.*x2)*H000110 + (3568./3. - 7520.*x/3. + 9344.*x2/3.)*H000111 + (-4544./3. - 1408.*x/3. - 5888.*x2/3.)*H00m1m1m10 + (15232./3. - 256.*x + 40064.*x2/3.)*H00m1m100 + (-2944. - 3200.*x/3. - 30208.*x2/3.)*H00m1000 + (-2368./3. - 384.*x - 2816.*x2/3.)*H0m10m1m10 + (9152./3. + 9856.*x/3. + 17920.*x2/3.)*H0m10m100 + (-2048./3. - 512.*x/3. - 512.*x2)*H0m1m10m10 + (-1344. - 10048.*x/3. - 768.*x2)*H0m1m1m10 + (-5824. - 4480.*x - 28928.*x2/3.)*H0m1m1m101 + (30752./3. + 576.*x + 26560.*x2/3.)*H0m1m100 + (4352./3. + 7168.*x/3. + 14336.*x2/3.)*H0m1m1010 + (576. + 640.*x + 1536.*x2)*H0m1m1011 + (-5552. - 3360.*x - 26464.*x2/3.)*H0m1000 + (256. + 512.*x2)*H0m10100 + (-64./3. - 128.*x/3. - 256.*x2/3.)*H0m10110 + (64. + 128.*x + 256.*x2)*H0m10111 + (-7424./3. - 14848.*x/3. - 14848.*x2/3.)*Hm100m1m10 + (2752. + 5504.*x + 5504.*x2)*Hm100m100 + (-1024. - 2048.*x - 2048.*x2)*Hm10m10m10 + (-5024./3. - 3968.*x - 7168.*x2/3.)*Hm10m1m10 + (-11648./3. - 23296.*x/3. - 23296.*x2/3.)*Hm10m1m101 + (15616./3. + 38848.*x/3. + 7584.*x2)*Hm10m100 + (1536. + 3072.*x + 3072.*x2)*Hm10m1010 + (1792./3. + 3584.*x/3. + 3584.*x2/3.)*Hm10m1011 + (-2304. - 4608.*x - 4608.*x2)*Hm1m100m10 + (-4480./3. - 10496.*x/3. - 6400.*x2/3.)*Hm1m10m10 + (-11392./3. - 22784.*x/3. - 22784.*x2/3.)*Hm1m10m101 + (-2336./3. - 1856.*x - 1248.*x2)*Hm1m1m10 + (-12224. - 26432.*x - 14208.*x2)*Hm1m1m101 + (-18368./3. - 36736.*x/3. - 36736.*x2/3.)*Hm1m1m1001 + (61232./3. + 71872.*x/3. + 14128.*x2/3.)*Hm1m100 + (9856./3. + 24064.*x/3. + 5120.*x2)*Hm1m1010 + (1536. + 3264.*x + 1856.*x2)*Hm1m1011 + (-128. - 256.*x - 256.*x2)*Hm1m10101 + (6080./3. + 12160.*x/3. + 12160.*x2/3.)*Hm1m10010 + (2240./3. + 4480.*x/3. + 4480.*x2/3.)*Hm1m10011 + (-11480. - 45088.*x/3. - 11392.*x2/3.)*Hm1000 + (-5888./3. - 11776.*x/3. - 11776.*x2/3.)*Hm1010m10 + (992. + 1728.*x + 704.*x2)*Hm10100 + (-224./3. - 512.*x/3. - 128.*x2)*Hm10110 + (128. + 320.*x + 192.*x2)*Hm10111 + (-128./3. - 256.*x/3. - 256.*x2/3.)*Hm101101 + (256./3. + 512.*x/3. + 512.*x2/3.)*Hm101010 + (64./3. + 128.*x/3. + 128.*x2/3.)*Hm100100 + (64. + 128.*x + 128.*x2)*Hm100111 + (1114./3. - 16./(3.*xm12) + 6012.*x + 5712.*x2 + 16./(3.*xp12))*H0000 + (5248./3. - 10496.*x/3. + 10496.*x2/3.)*H100m1m10 + (-2048. + 4096.*x - 4096.*x2)*H100m100 + (640. - 1280.*x + 1280.*x2)*H10m10m10 + (3392. - 23680.*x/3. + 17152.*x2/3.)*H10m1m10 + (13952./3. - 27904.*x/3. + 27904.*x2/3.)*H10m1m101 + (1408./3. - 1472.*x/3. - 4288.*x2/3.)*H10m100 + (-128. + 256.*x - 256.*x2)*H10m1010 + (-128. + 256.*x - 256.*x2)*H10m1011 + (-12344./3. + 8320.*x/3. + 5744.*x2/3.)*H1000 + (-640. + 1280.*x - 1280.*x2)*H1100m10 + (-1280.*x/3. + 128.*x2/3.)*H110m10 + (5504./3. - 11008.*x/3. + 11008.*x2/3.)*H110m101 + (4048./3. - 3040.*x/3. + 1760.*x2/3.)*H1100 + (2200./3. - 5680.*x/3. + 4592.*x2/3.)*H1110 + (644. - 5608.*x/3. + 1632.*x2)*H1111 + (-592./3. - 1216.*x/3. + 2336.*x2/3.)*H11101 + (2112. - 4224.*x + 4224.*x2)*H111001 + (-208. - 832.*x + 1088.*x2)*H11010 + (-208. - 768.*x + 1088.*x2)*H11011 + (3008./3. - 6016.*x/3. + 6016.*x2/3.)*H110101 + (1792. - 3584.*x + 3584.*x2)*H110010 + (6848./3. - 13696.*x/3. + 13696.*x2/3.)*H110011 + (-128./3. + 256.*x/3. - 256.*x2/3.)*H1010m10 + (-3008./3. + 1216.*x - 1696.*x2/3.)*H10100 + (144. - 5216.*x/3. + 4736.*x2/3.)*H10110 + (416./3. - 1600.*x + 4864.*x2/3.)*H10111 + (3136./3. - 6272.*x/3. + 6272.*x2/3.)*H101101 + (4160./3. - 8320.*x/3. + 8320.*x2/3.)*H101010 + (4288./3. - 8576.*x/3. + 8576.*x2/3.)*H101011 + (1024. - 2048.*x + 2048.*x2)*H100100 + (1472. - 2944.*x + 2944.*x2)*H100110 + (5056./3. - 10112.*x/3. + 10112.*x2/3.)*H100111 + (4480./3. - 5888.*x/3. + 3328.*x2)*H010m1m10 + (64. + 128.*x + 2560.*x2/3.)*H010m100 + (-6304./3. - 4160.*x/3. - 2272.*x2/3.)*H01000 + (896./3. - 256.*x/3. - 256.*x2)*H0110m10 + (-32. + 10208.*x/3. - 2208.*x2)*H01100 + (640./3. - 608.*x + 2080.*x2/3.)*H01110 + (736./3. - 1648.*x/3. + 1280.*x2/3.)*H01111 + (800./3. - 1856.*x/3. + 1024.*x2/3.)*H011101 + (352. - 1856.*x/3. + 384.*x2)*H011010 + (544. - 3776.*x/3. + 3200.*x2/3.)*H011011 + (640./3. - 256.*x + 640.*x2/3.)*H010100 + (1792./3. - 1024.*x + 3328.*x2/3.)*H010110 + (768. - 1536.*x + 4352.*x2/3.)*H010111 + (-704. - 1280.*x - 640.*x2)*H001000 + (320. - 896.*x/3. + 1664.*x2/3.)*H001100 + (1600./3. - 3328.*x/3. + 3200.*x2/3.)*H001110 + (1552./3. - 3104.*x/3. + 3200.*x2/3.)*H001111 + (1088./3. - 2432.*x/3. - 1024.*x2/3.)*H0m1m1m1m10 + (-3776. - 7552.*x/3. - 13952.*x2/3.)*H0m1m1m100 + (3136. + 13696.*x/3. + 24320.*x2/3.)*H0m1m1000 + (-4256./3. - 2240.*x - 13312.*x2/3.)*H0m10000 + (2048./3. + 4096.*x/3. + 4096.*x2/3.)*Hm10m1m1m10 + (-9536./3. - 19072.*x/3. - 19072.*x2/3.)*Hm10m1m100 + (3200. + 6400.*x + 6400.*x2)*Hm10m1000 + (1408./3. + 2816.*x/3. + 2816.*x2/3.)*Hm1m10m1m10 + (-8960./3. - 17920.*x/3. - 17920.*x2/3.)*Hm1m10m100 + (256. + 512.*x + 512.*x2)*Hm1m1m10m10 + (4864./3. + 7360.*x/3. + 768.*x2)*Hm1m1m1m10 + (14464./3. + 28928.*x/3. + 28928.*x2/3.)*Hm1m1m1m101 + (-6816. - 47296.*x/3. - 26560.*x2/3.)*Hm1m1m100 + (-7168./3. - 14336.*x/3. - 14336.*x2/3.)*Hm1m1m1010 + (-768. - 1536.*x - 1536.*x2)*Hm1m1m1011 + (15616./3. + 42176.*x/3. + 26464.*x2/3.)*Hm1m1000 + (-256. - 512.*x - 512.*x2)*Hm1m10100 + (128./3. + 256.*x/3. + 256.*x2/3.)*Hm1m10110 + (-128. - 256.*x - 256.*x2)*Hm1m10111 + (-2480. - 6528.*x - 10304.*x2/3.)*Hm10000 + (2432./3. + 4864.*x/3. + 4864.*x2/3.)*Hm101000 + (-640./3. - 1280.*x/3. - 1280.*x2/3.)*Hm101100 + (128./3. + 256.*x/3. + 256.*x2/3.)*Hm101110 + (32./3. + 2080.*x/3. + 10304.*x2/3.)*H00000 + (-896./3. + 1792.*x/3. - 1792.*x2/3.)*H10m1m1m10 + (10496./3. - 20992.*x/3. + 20992.*x2/3.)*H10m1m100 + (-5504./3. + 11008.*x/3. - 11008.*x2/3.)*H10m1000 + (-1904./3. + 960.*x)*H10000 + (1664. - 3328.*x + 3328.*x2)*H110m1m10 + (1280./3. - 2560.*x/3. + 2560.*x2/3.)*H110m100 + (-5776./3. + 7808.*x/3. - 2272.*x2/3.)*H11000 + (-128. + 256.*x - 256.*x2)*H1110m10 + (-5936./3. + 12608.*x/3. - 2208.*x2)*H11100 + (752./3. - 832.*x + 2080.*x2/3.)*H11110 + (-160./3. - 640.*x/3. + 1280.*x2/3.)*H11111 + (448./3. - 896.*x/3. + 896.*x2/3.)*H111101 + (512./3. - 1024.*x/3. + 1024.*x2/3.)*H111010 + (1664./3. - 3328.*x/3. + 3328.*x2/3.)*H111011 + (128. - 256.*x + 256.*x2)*H110100 + (1664./3. - 3328.*x/3. + 3328.*x2/3.)*H110110 + (2368./3. - 4736.*x/3. + 4736.*x2/3.)*H110111 + (512. - 1024.*x + 1024.*x2)*H101000 + (256./3. - 512.*x/3. + 512.*x2/3.)*H101100 + (512. - 1024.*x + 1024.*x2)*H101110 + (1600./3. - 3200.*x/3. + 3200.*x2/3.)*H101111 + (-224./3. - 448.*x + 384.*x2)*H010000 + (-928./3. - 2752.*x/3. + 1792.*x2/3.)*H011000 + (-416. + 1344.*x - 2432.*x2)*H011100 + (96. + 64.*x - 256.*x2/3.)*H011110 + (320./3. - 640.*x/3.)*H011111 + (512./3. + 1024.*x/3. + 1024.*x2/3.)*Hm1m1m1m1m10 + (6976./3. + 13952.*x/3. + 13952.*x2/3.)*Hm1m1m1m100 + (-12160./3. - 24320.*x/3. - 24320.*x2/3.)*Hm1m1m1000 + (6656./3. + 13312.*x/3. + 13312.*x2/3.)*Hm1m10000 + (-1088./3. - 2176.*x/3. - 2176.*x2/3.)*Hm100000 + (80. + 608.*x/3. + 1280.*x2)*H000000 + (832./3. - 1664.*x/3. + 1664.*x2/3.)*H100000 + (192. - 384.*x + 384.*x2)*H110000 + (320. - 640.*x + 640.*x2)*H111000 + (-3584./3. + 7168.*x/3. - 7168.*x2/3.)*H111100 + (-320./3. + 640.*x/3. - 640.*x2/3.)*H111110 + (142. - 16./xm1 - 137660.*x/3. - 17696.*x2/3. - 32./(3.*xp1) + (16544./3. - 1856.*x/3. + 42880.*x2/3.)*H00m1 + (12144. + 8128.*x/3. + 34304.*x2/3.)*H0m1 + (71152./3. + 27808.*x + 4672.*x2)*Hm1 + (-968. + 16./xm12 - 28280.*x/3. - 9904.*x2 - 32./(3.*xp12))*H0 + (12056./3. - 2048.*x/3. - 5232.*x2)*H1 + (8368./3. + 2048.*x - 992.*x2/3.)*H01 + (3040./3. + 3264.*x + 6272.*x2/3.)*H001 + (-14272./3. - 9472.*x/3. - 7488.*x2)*H0m1m1 + (2368. + 8192.*x/3. + 5760.*x2)*H0m10 + (-10304./3. - 20608.*x/3. - 20608.*x2/3.)*Hm10m1 + (-31136./3. - 65632.*x/3. - 34304.*x2/3.)*Hm1m1 + (4800. + 33664.*x/3. + 17120.*x2/3.)*Hm10 + (-1728. - 3456.*x - 3456.*x2)*Hm101 + (-536. - 2624.*x/3. - 24160.*x2/3.)*H00 + (3712. - 7424.*x + 7424.*x2)*H10m1 + (3088./3. - 2048.*x/3. - 7040.*x2/3.)*H10 + (1328. - 4384.*x/3. - 992.*x2/3.)*H11 + (-2240./3. + 4480.*x/3. - 4480.*x2/3.)*H101 + (-928./3. + 1856.*x - 4736.*x2/3.)*H010 + (-1184./3. + 2112.*x - 8768.*x2/3.)*H011 + (3744. + 7488.*x + 7488.*x2)*Hm1m1m1 + (-2880. - 5760.*x - 5760.*x2)*Hm1m10 + (736./3. + 1472.*x/3. + 1472.*x2/3.)*Hm100 + (-1328./3. + 1568.*x/3. - 10624.*x2/3.)*H000 + (-4576./3. + 9152.*x/3. - 9152.*x2/3.)*H100 + (-2368./3. + 4736.*x/3. - 4736.*x2/3.)*H110 + (-4576./3. + 9152.*x/3. - 9152.*x2/3.)*H111)*zeta3 + (3656./3. - 5584.*x/3. + 10144.*x2/3.)*zeta32 + zeta2*(41./3. - 34450.*x/3. - 9188.*x2/3. + (3296. + 1600.*x/3. + 31616.*x2/3.)*H000m1 + (21712./3. + 2944.*x/3. + 12736.*x2)*H00m1 + (45568./3. - 64./(3.*xm12) + 23088.*x + 16592.*x2/3.)*H0m1 + (84296./3. + 64./(3.*xm1) + 97424.*x/3. + 13688.*x2/3.)*Hm1 + (-2176./3. - 16./xm1 - 118288.*x/3. - 8040.*x2 - 16./(3.*xp1))*H0 + (30884./3. - 21104.*x/3. - 10432.*x2/3.)*H1 + (14632./3. + 8576.*x - 7280.*x2/3.)*H01 + (7792./3. + 960.*x + 2304.*x2)*H001 + (1312./3. + 5312.*x/3. + 768.*x2)*H0001 + (-7008. + 2240.*x/3. - 18048.*x2)*H00m1m1 + (5664. + 1472.*x/3. + 51584.*x2/3.)*H00m10 + (-12512./3. - 11968.*x/3. - 8064.*x2)*H0m10m1 + (-48736./3. - 4576.*x/3. - 14592.*x2)*H0m1m1 + (12512. + 11936.*x/3. + 46112.*x2/3.)*H0m10 + (-2432./3. - 3328.*x/3. - 1920.*x2)*H0m101 + (-8192./3. - 16384.*x/3. - 16384.*x2/3.)*Hm100m1 + (-25264./3. - 57664.*x/3. - 10944.*x2)*Hm10m1 + (-32304. - 111520.*x/3. - 16592.*x2/3.)*Hm1m1 + (76360./3. + 93872.*x/3. + 18368.*x2/3.)*Hm10 + (-1856. - 12992.*x/3. - 9344.*x2/3.)*Hm101 + (-2752./3. - 5504.*x/3. - 5504.*x2/3.)*Hm1001 + (-1080. + 16./xm12 - 37744.*x/3. - 33872.*x2/3. - 16./(3.*xp12))*H00 + (7616./3. - 15232.*x/3. + 15232.*x2/3.)*H100m1 + (-1568. + 7360.*x/3. + 1792.*x2)*H10m1 + (11296./3. + 960.*x - 5168.*x2)*H10 + (-2816./3. + 8368.*x/3. - 7280.*x2/3.)*H11 + (1936./3. + 736.*x/3. - 2432.*x2/3.)*H101 + (-1664./3. + 3328.*x/3. - 3328.*x2/3.)*H1001 + (-1600./3. + 128.*x/3. - 6016.*x2/3.)*H010m1 + (6608./3. + 3936.*x - 8192.*x2/3.)*H010 + (544./3. - 1984.*x/3. - 1184.*x2/3.)*H011 + (-448. + 4480.*x/3. - 4480.*x2/3.)*H0101 + (608. + 3008.*x - 1408.*x2)*H0010 + (-64. + 4096.*x/3. - 3712.*x2/3.)*H0011 + (18016./3. + 12224.*x/3. + 9472.*x2)*H0m1m1m1 + (-5696. - 19072.*x/3. - 37120.*x2/3.)*H0m1m10 + (8800./3. + 3392.*x + 7552.*x2)*H0m100 + (4224. + 8448.*x + 8448.*x2)*Hm10m1m1 + (-4736. - 9472.*x - 9472.*x2)*Hm10m10 + (4032. + 8064.*x + 8064.*x2)*Hm1m10m1 + (39104./3. + 82976.*x/3. + 14592.*x2)*Hm1m1m1 + (-33568./3. - 26368.*x - 46112.*x2/3.)*Hm1m10 + (960. + 1920.*x + 1920.*x2)*Hm1m101 + (17792./3. + 41312.*x/3. + 20288.*x2/3.)*Hm100 + (-960. - 1920.*x - 1920.*x2)*Hm1010 + (-320./3. - 640.*x/3. - 640.*x2/3.)*Hm1011 + (-616./3. - 3776.*x/3. - 25312.*x2/3.)*H000 + (-4800. + 9600.*x - 9600.*x2)*H10m1m1 + (11584./3. - 23168.*x/3. + 23168.*x2/3.)*H10m10 + (5312./3. - 1408.*x - 5024.*x2/3.)*H100 + (-3008./3. + 6016.*x/3. - 6016.*x2/3.)*H110m1 + (1696. + 2048.*x/3. - 8192.*x2/3.)*H110 + (1008. - 2464.*x/3. - 1184.*x2/3.)*H111 + (-768. + 1536.*x - 1536.*x2)*H1101 + (-1664. + 3328.*x - 3328.*x2)*H1010 + (-704. + 1408.*x - 1408.*x2)*H1011 + (64./3. + 6784.*x/3. - 4480.*x2/3.)*H0100 + (-1216./3. + 12928.*x/3. - 4096.*x2)*H0110 + (-256./3. + 1024.*x - 512.*x2)*H0111 + (-4736. - 9472.*x - 9472.*x2)*Hm1m1m1m1 + (18560./3. + 37120.*x/3. + 37120.*x2/3.)*Hm1m1m10 + (-3776. - 7552.*x - 7552.*x2)*Hm1m100 + (576. + 1152.*x + 1152.*x2)*Hm1000 + (-1168./3. - 544.*x/3. - 9344.*x2/3.)*H0000 + (-960. + 1920.*x - 1920.*x2)*H1000 + (-2176./3. + 4352.*x/3. - 4352.*x2/3.)*H1100 + (-2048. + 4096.*x - 4096.*x2)*H1110 + (-704./3. + 1408.*x/3. - 1408.*x2/3.)*H1111 + (11120./3. - 4480.*x/3. + 32896.*x2/3. + (-2080./3. - 4160.*x/3. - 4160.*x2/3.)*Hm1 + (5312./3. - 13120.*x/3. + 27136.*x2/3.)*H0 + (11296./3. - 22592.*x/3. + 22592.*x2/3.)*H1)*zeta3) + (-1184. + 16./(3.*xm12) - 98.*x + 10232.*x2/3. - 28./xp12 + (-3032./3. - 3728.*x/3. - 5920.*x2/3.)*H0m1 + (-2452./3. - 8432.*x/3. - 7024.*x2/3.)*Hm1 + (-1888./3. + 3128.*x + 5768.*x2/3.)*H0 + (-108. - 4376.*x/3. - 1256.*x2/3.)*H1 + (1984./3. - 1568.*x + 1824.*x2)*H01 + (2960./3. + 5920.*x/3. + 5920.*x2/3.)*Hm1m1 + (-2416./3. - 4832.*x/3. - 4832.*x2/3.)*Hm10 + (3376./3. - 2960.*x/3. + 11392.*x2/3.)*H00 + (2896./3. - 5792.*x/3. + 5792.*x2/3.)*H10 + (784. - 1568.*x + 1568.*x2)*H11)*zeta4 + (-2464./3. + 48424.*x/3. - 464.*x2/3. + (-8624./3. - 17248.*x/3. - 17248.*x2/3.)*Hm1 + (552. + 5008.*x/3. - 224.*x2)*H0 + (-8960./3. + 17920.*x/3. - 17920.*x2/3.)*H1)*zeta5 + (-710./9. + 60340.*x/9. - 280.*x2/9.)*zeta6)
           + d4FAonNA * _nf * (-64. - 1216.*x + 1152.*x2 + (-26624.*x + 960.*x2)*H0 + (25280. - 26240.*x + 960.*x2)*H1 + (12928. + 13696.*x/3.)*H01 + (7168. + 25728.*x - 16384.*x2)*H001 + (3584. + 13312.*x/3. - 9344.*x2)*H0001 + (3840. - 1024.*x + 22784.*x2)*H00001 + (768. + 6144.*x2)*H000001 + (512. + 4608.*x + 4096.*x2)*H0000m10 + (2560. - 7424.*x + 54784.*x2/3.)*H000m10 + (1024. - 9216.*x - 16384.*x2)*H000m101 + (-1280./3. - 22528.*x/3. - 4608.*x2)*H00m10 + (-6400. + 55296.*x - 140800.*x2/3.)*H00m101 + (12544. + 4608.*x - 10240.*x2)*H00m1001 + (-19456./3. - 2048.*x - 12032.*x2)*H0m10 + (-30208./3. + 203008.*x/3. + 16384.*x2)*H0m101 + (-5376. + 16640.*x - 263168.*x2/3.)*H0m1001 + (-7680. - 9216.*x - 16384.*x2)*H0m10001 + (-48896./3. - 49664.*x/3. + 384.*x2)*Hm10 + (-85760./3. - 39680.*x/3. + 16384.*x2)*Hm101 + (25600./3. + 45568.*x/3. + 6656.*x2)*Hm1001 + (-20736. - 8192./(3.*x) - 43008.*x - 75008.*x2/3.)*Hm10001 + (-2560. - 5120.*x - 5120.*x2)*Hm100001 + (73600.*x/3. - 384.*x2)*H00 + (10240./3. - 10240.*x/3.)*H10 + (20480./3. - 20480.*x/3.)*H11 + (-86144./3. + 94208.*x/3. - 2688.*x2)*H1001 + (11648. + 2048./(3.*x) - 3968.*x - 6656.*x2/3.)*H10001 + (3584. - 7168.*x + 7168.*x2)*H100001 + (5120./3. + 5120.*x/3.)*H010 + (10240./3. + 10240.*x/3.)*H011 + (-10880. - 2432.*x + 27136.*x2/3.)*H01001 + (11904. + 7424.*x + 18432.*x2)*H010001 + (2560./3. + 22528.*x/3. + 1536.*x2)*H0010 + (5120./3. + 45056.*x/3. + 3072.*x2)*H0011 + (-7040. + 4352.*x - 8192.*x2)*H001001 + (1792. + 5376.*x + 40960.*x2/3.)*H00010 + (3584. + 10752.*x + 81920.*x2/3.)*H00011 + (-256. - 4608.*x + 4096.*x2)*H000010 + (-512. - 9216.*x + 8192.*x2)*H000011 + (-2816. - 4608.*x + 8192.*x2)*H000m1m10 + (1920. - 2304.*x - 12288.*x2)*H000m100 + (2560. + 3072.*x + 8192.*x2)*H00m10m10 + (512. + 41216.*x + 40448.*x2/3.)*H00m1m10 + (-32256. + 9216.*x - 12288.*x2)*H00m1m101 + (-3456. + 7040.*x - 30208.*x2)*H00m100 + (-3584. + 9216.*x - 16384.*x2)*H00m1010 + (-7168. + 18432.*x - 32768.*x2)*H00m1011 + (-3584. + 15360.*x + 2048.*x2)*H0m100m10 + (2560. - 5632.*x)*H0m10m10 + (-27648. + 55296.*x - 24576.*x2)*H0m10m101 + (8192./3. + 54016.*x/3. - 1536.*x2)*H0m1m10 + (-4608. - 81408.*x + 120832.*x2)*H0m1m101 + (-15360. + 63488.*x)*H0m1m1001 + (-6400. + 24832.*x + 8960.*x2)*H0m100 + (-7680. - 24064.*x - 81920.*x2/3.)*H0m1010 + (-15360. - 48128.*x - 163840.*x2/3.)*H0m1011 + (-6144. - 4096.*x - 12288.*x2)*H0m10010 + (-12288. - 8192.*x - 24576.*x2)*H0m10011 + (-2560. - 5120.*x - 2048.*x2)*Hm1000m10 + (1024. + 2048./x + 20992.*x + 15872.*x2)*Hm100m10 + (-1024. - 2048.*x - 2048.*x2)*Hm100m101 + (7424. + 6656.*x - 768.*x2)*Hm10m10 + (-30720. + 8192./x + 21504.*x + 60416.*x2)*Hm10m101 + (8192. + 16384.*x + 16384.*x2)*Hm10m1001 + (34816./3. + 70912.*x/3. + 12032.*x2)*Hm1m10 + (-33792. - 50176.*x - 16384.*x2)*Hm1m101 + (-2048. + 32768./(3.*x) + 74752.*x + 263168.*x2/3.)*Hm1m1001 + (12288. + 24576.*x + 24576.*x2)*Hm1m10001 + (-20096. - 18432.*x + 2176.*x2)*Hm100 + (-25088./3. - 29696.*x/3. - 1536.*x2)*Hm1010 + (-50176./3. - 59392.*x/3. - 3072.*x2)*Hm1011 + (-1024. - 2048.*x + 4096.*x2)*Hm101001 + (-14336. - 4096./(3.*x) - 26624.*x - 40960.*x2/3.)*Hm10010 + (-28672. - 8192./(3.*x) - 53248.*x - 81920.*x2/3.)*Hm10011 + (-512. - 1024.*x - 4096.*x2)*Hm100010 + (-1024. - 2048.*x - 8192.*x2)*Hm100011 + 15104.*x*H000/3. + (3072. - 6144.*x + 6144.*x2)*H1000m10 + (15616. - 10240./(3.*x) - 46336.*x + 102400.*x2/3.)*H100m10 + (-17408. + 34816.*x - 34816.*x2)*H100m101 + (18688./3. - 1792.*x/3. - 5376.*x2)*H10m10 + (-24064. - 8192./(3.*x) + 1024.*x + 40448.*x2/3.)*H10m101 + (-13312. + 26624.*x - 26624.*x2)*H10m1001 + (2048./3. - 7808.*x/3. + 2176.*x2)*H100 + (-9984. - 4096./(3.*x) + 2304.*x + 27136.*x2/3.)*H11001 + (8192. - 16384.*x + 16384.*x2)*H110001 + (4608. - 4608.*x)*H10010 + (9216. - 9216.*x)*H10011 + (2048. - 4096.*x + 4096.*x2)*H100010 + (4096. - 8192.*x + 8192.*x2)*H100011 + (5888. - 20992.*x + 22528.*x2)*H0100m10 + (11264. + 25856.*x + 245248.*x2/3.)*H010m10 + (-26624. - 20480.*x - 40960.*x2)*H010m101 + (256./3. - 87808.*x/3. + 1920.*x2)*H0100 + (-5888. - 11776.*x - 4096.*x2)*H011001 + (1536. + 3072.*x)*H010010 + (3072. + 6144.*x)*H010011 + (-5376. + 1536.*x + 24576.*x2)*H0010m10 + (-896. - 6016.*x - 18176.*x2/3.)*H00100 + (128. + 2304.*x - 2048.*x2)*H000100 + (-5120. - 6144.*x - 16384.*x2)*H00m1m1m10 + (-13568. + 7680.*x + 2048.*x2)*H00m1m100 + (3456. - 768.*x - 12288.*x2)*H00m1000 + (-13824. + 27648.*x - 12288.*x2)*H0m10m100 + (-5120. + 11264.*x)*H0m1m1m10 + (55296. - 110592.*x + 49152.*x2)*H0m1m1m101 + (256. - 46336.*x + 60416.*x2)*H0m1m100 + (12288. + 8192.*x + 24576.*x2)*H0m1m1010 + (24576. + 16384.*x + 49152.*x2)*H0m1m1011 + (-4864. + 9088.*x - 122624.*x2/3.)*H0m1000 + (10752. - 5120.*x + 16384.*x2)*H0m10100 + (-8192. - 16384.*x - 16384.*x2)*Hm100m1m10 + (3584. + 7168.*x + 7168.*x2)*Hm100m100 + (-15360. + 4096./x + 10752.*x + 30208.*x2)*Hm10m100 + (8192. + 16384.*x + 16384.*x2)*Hm10m1010 + (16384. + 32768.*x + 32768.*x2)*Hm10m1011 + (-4096. - 8192.*x - 8192.*x2)*Hm1m100m10 + (-14848. - 13312.*x + 1536.*x2)*Hm1m1m10 + (61440. - 16384./x - 43008.*x - 120832.*x2)*Hm1m1m101 + (-16384. - 32768.*x - 32768.*x2)*Hm1m1m1001 + (-9472. - 18432.*x - 8960.*x2)*Hm1m100 + (28672. + 8192./(3.*x) + 53248.*x + 81920.*x2/3.)*Hm1m1010 + (57344. + 16384./(3.*x) + 106496.*x + 163840.*x2/3.)*Hm1m1011 + (8192. + 16384.*x + 16384.*x2)*Hm1m10010 + (16384. + 32768.*x + 32768.*x2)*Hm1m10011 + (-10496./3. - 3200.*x/3. + 2304.*x2)*Hm1000 + (-17408. - 34816.*x - 28672.*x2)*Hm1010m10 + (17408. + 18944.*x + 1536.*x2)*Hm10100 + (1536. + 3072.*x + 6144.*x2)*Hm100100 + (-3072. + 6144.*x)*H100m1m10 + (-7168. + 14336.*x - 17408.*x2)*H100m100 + (1024. - 2048.*x + 8192.*x2)*H10m10m10 + (-37376. - 8192./(3.*x) + 26624.*x + 40448.*x2/3.)*H10m1m10 + (18432. - 36864.*x + 36864.*x2)*H10m1m101 + (6656. - 12800.*x)*H10m100 + (-4096. + 8192.*x - 8192.*x2)*H10m1010 + (-8192. + 16384.*x - 16384.*x2)*H10m1011 + (-10496./3. + 3200.*x/3. + 2304.*x2)*H1000 + (16384. - 32768.*x + 32768.*x2)*H1100m10 + (-6144. - 28672./(3.*x) - 66048.*x + 245248.*x2/3.)*H110m10 + (-16384. + 32768.*x - 32768.*x2)*H110m101 + (83840./3. - 89600.*x/3. + 1920.*x2)*H1100 + (12288. - 24576.*x + 24576.*x2)*H1010m10 + (384. + 2048./(3.*x) + 3456.*x - 13568.*x2/3.)*H10100 + (1024. - 2048.*x + 2048.*x2)*H100100 + (-21504. - 26624.*x - 24576.*x2)*H010m1m10 + (-2560. + 3072.*x - 8192.*x2)*H010m100 + (-4864. - 9088.*x - 122624.*x2/3.)*H01000 + (-9728. - 68608.*x + 20480.*x2)*H0110m10 + (12416. + 10112.*x - 27136.*x2/3.)*H01100 + (1408. + 2816.*x + 2048.*x2)*H010100 + (3456. + 768.*x - 12288.*x2)*H001000 + (8576. - 1280.*x + 8192.*x2)*H001100 + (27648. - 55296.*x + 24576.*x2)*H0m1m1m100 + (-3328. + 31232.*x + 10240.*x2)*H0m1m1000 + (1152. - 14592.*x - 6144.*x2)*H0m10000 + (6144. + 12288.*x + 12288.*x2)*Hm10m1000 + (30720. - 8192./x - 21504.*x - 60416.*x2)*Hm1m1m100 + (-16384. - 32768.*x - 32768.*x2)*Hm1m1m1010 + (-32768. - 65536.*x - 65536.*x2)*Hm1m1m1011 + (1536. + 14336./(3.*x) + 37632.*x + 122624.*x2/3.)*Hm1m1000 + (-8192. - 16384.*x - 16384.*x2)*Hm1m10100 + (-3456. - 2048./x - 22656.*x - 18176.*x2)*Hm10000 + (5632. + 11264.*x + 14336.*x2)*Hm101000 + (-5120. - 10240.*x - 4096.*x2)*Hm101100 + 2048.*x*H00000 + (-2048. + 4096.*x - 16384.*x2)*H10m1m1m10 + (10240. - 20480.*x + 26624.*x2)*H10m1m100 + (-5632. + 11264.*x - 14336.*x2)*H10m1000 + (-3456. + 2048./x + 22656.*x - 18176.*x2)*H10000 + (-8192. + 16384.*x - 16384.*x2)*H110m1m10 + (-4096. + 8192.*x - 8192.*x2)*H110m100 + (-1536. + 14336./(3.*x) + 37632.*x - 122624.*x2/3.)*H11000 + (24576. - 49152.*x + 49152.*x2)*H1110m10 + (768. + 4096./(3.*x) + 6912.*x - 27136.*x2/3.)*H11100 + (-6144. + 12288.*x - 12288.*x2)*H101000 + (1152. + 14592.*x - 6144.*x2)*H010000 + (3328. + 31232.*x - 10240.*x2)*H011000 + (2816. + 5632.*x + 4096.*x2)*H011100 + (-12288. - 24576.*x - 24576.*x2)*Hm1m1m1000 + (6144. + 12288.*x + 12288.*x2)*Hm1m10000 + (-1024. - 2048.*x - 2048.*x2)*Hm100000 + (-1024. + 2048.*x - 2048.*x2)*H100000 + (-6144. + 12288.*x - 12288.*x2)*H110000 + (-12288. + 24576.*x - 24576.*x2)*H111000 + (-10432./3. - 48256.*x + 28288.*x2/3. + (-18048. + 768.*x + 15360.*x2)*H00m1 + (6784. - 42624.*x + 353792.*x2/3.)*H0m1 + (-28672./3. - 63232.*x/3. - 11520.*x2)*Hm1 + (163072.*x/3. + 8320.*x2)*H0 + (-10112./3. + 20864.*x/3. - 3200.*x2)*H1 + (5376. + 3456.*x + 304384.*x2/3.)*H01 + (-8832. + 1280.*x + 35840.*x2)*H001 + (29184. - 91136.*x + 12288.*x2)*H0m1m1 + (-14080. + 44544.*x - 3072.*x2)*H0m10 + (-8192. - 16384.*x - 16384.*x2)*Hm10m1 + (17408. - 45056./(3.*x) - 85504.*x - 353792.*x2/3.)*Hm1m1 + (-4864. + 19456./(3.*x) + 48896.*x + 162304.*x2/3.)*Hm10 + (-10752. - 21504.*x - 33792.*x2)*Hm101 + 3072.*x*H00 + (18944. - 37888.*x + 44032.*x2)*H10m1 + (3328. - 19456./(3.*x) - 60160.*x + 162304.*x2/3.)*H10 + (14592. - 34816./(3.*x) - 104448.*x + 304384.*x2/3.)*H11 + (18432. - 36864.*x + 36864.*x2)*H101 + (-11008. - 42496.*x + 1024.*x2)*H010 + (-512. - 74752.*x + 38912.*x2)*H011 + (16384. + 32768.*x + 32768.*x2)*Hm1m1m1 + (-8192. - 16384.*x - 16384.*x2)*Hm1m10 + (-1536. - 3072.*x - 6144.*x2)*Hm100 + (-1536. + 3072.*x - 6144.*x2)*H100 + (10240. - 20480.*x + 20480.*x2)*H110 + (36864. - 73728.*x + 73728.*x2)*H111)*zeta3 + (960. - 5760.*x + 1024.*x2)*zeta32 + zeta2*(-12928. - 21120.*x + (-2432. + 6912.*x + 20480.*x2)*H000m1 + (6656. - 34688.*x + 161024.*x2/3.)*H00m1 + (34304./3. - 176000.*x/3. - 17152.*x2)*H0m1 + (103168./3. + 75136.*x/3. - 10368.*x2)*Hm1 + (-7168. - 27776.*x + 16384.*x2)*H0 + (17408./3. - 35456.*x/3. + 6016.*x2)*H1 + (4096./3. - 27008.*x/3. - 768.*x2)*H01 + (256. - 20608.*x + 20224.*x2/3.)*H001 + (-1408. + 2304.*x + 4096.*x2)*H0001 + (29696. - 12288.*x + 4096.*x2)*H00m1m1 + (-13952. - 3840.*x + 26624.*x2)*H00m10 + (27648. - 55296.*x + 24576.*x2)*H0m10m1 + (2048. + 87040.*x - 120832.*x2)*H0m1m1 + (12288. - 32384.*x + 385792.*x2/3.)*H0m10 + (10752. - 13312.*x + 12288.*x2)*H0m101 + (-3072. - 6144.*x - 6144.*x2)*Hm100m1 + (30720. - 8192./x - 21504.*x - 60416.*x2)*Hm10m1 + (26368. + 43520.*x + 17152.*x2)*Hm1m1 + (-5120./3. - 34688.*x/3. - 9728.*x2)*Hm10 + (18688. - 4096./(3.*x) + 13312.*x - 20224.*x2/3.)*Hm101 + (1536. + 3072.*x)*Hm1001 + (-3584. - 35840.*x/3. + 9344.*x2)*H00 + (15872. - 31744.*x + 34816.*x2)*H100m1 + (5376. + 4096./(3.*x) + 12288.*x - 20224.*x2/3.)*H10m1 + (106624./3. - 105088.*x/3. - 384.*x2)*H10 + (7424. - 6656.*x - 768.*x2)*H11 + (4096. - 8192.*x + 8192.*x2)*H1001 + (15872. + 7168.*x + 28672.*x2)*H010m1 + (17792. + 18176.*x + 95488.*x2/3.)*H010 + (2560. + 5632.*x)*H011 + (5632. - 5120.*x + 24576.*x2)*H0010 + (2560. - 3072.*x + 8192.*x2)*H0011 + (-55296. + 110592.*x - 49152.*x2)*H0m1m1m1 + (20224. - 97792.*x - 10240.*x2)*H0m1m10 + (8832. + 27392.*x + 28672.*x2)*H0m100 + (-14336. - 28672.*x - 28672.*x2)*Hm10m10 + (-61440. + 16384./x + 43008.*x + 120832.*x2)*Hm1m1m1 + (5120. - 47104./(3.*x) - 107776.*x - 385792.*x2/3.)*Hm1m10 + (-4096. - 8192.*x - 8192.*x2)*Hm1m101 + (29056. + 16384./(3.*x) + 76672.*x + 150016.*x2/3.)*Hm100 + (-8192. - 16384.*x - 22528.*x2)*Hm1010 + (-1024. - 2048.*x - 8192.*x2)*Hm1011 + (-3840. - 6400.*x - 22784.*x2)*H000 + (-19456. + 38912.*x - 45056.*x2)*H10m1m1 + (22528. - 45056.*x + 45056.*x2)*H10m10 + (-3328. - 10240./(3.*x) - 29696.*x + 81664.*x2/3.)*H100 + (12288. - 24576.*x + 24576.*x2)*H110m1 + (6912. - 10240./(3.*x) - 35328.*x + 95488.*x2/3.)*H110 + (6144. - 12288.*x + 12288.*x2)*H1010 + (-10752. - 25600.*x - 6144.*x2)*H0100 + (1024. - 22528.*x + 14336.*x2)*H0110 + (28672. + 57344.*x + 57344.*x2)*Hm1m1m10 + (-22528. - 45056.*x - 45056.*x2)*Hm1m100 + (2816. + 5632.*x + 7168.*x2)*Hm1000 + (-768. + 4608.*x - 6144.*x2)*H0000 + (-3328. + 6656.*x - 5120.*x2)*H1000 + (2048. - 4096.*x + 4096.*x2)*H1100 + (12288. - 24576.*x + 24576.*x2)*H1110 + (17280. - 2048./x + 4352.*x + 111360.*x2 + (-15616. - 31232.*x - 23552.*x2)*Hm1 + (-27136.*x + 36864.*x2)*H0 + (25856. - 51712.*x + 50176.*x2)*H1)*zeta3) + (-992. + 258080.*x/3. - 8384.*x2 + (-54624. + 29376.*x - 78848.*x2)*H0m1 + (-88512. - 1024./(3.*x) - 93024.*x - 62944.*x2/3.)*Hm1 + (11520. + 41728.*x + 85824.*x2)*H0 + (23520. - 22016./(3.*x) - 84096.*x + 194528.*x2/3.)*H1 + (3008. - 40064.*x + 24064.*x2)*H01 + (39936. + 79872.*x + 79872.*x2)*Hm1m1 + (-14144. - 28288.*x - 34816.*x2)*Hm10 + (-15360.*x + 23040.*x2)*H00 + (5248. - 10496.*x + 11264.*x2)*H10 + (23040. - 46080.*x + 46080.*x2)*H11)*zeta4 + (5920./3. + 245248.*x/3. + 5440.*x2/3. + (-11520. - 23040.*x - 29952.*x2)*Hm1 - 27520.*x*H0 + (-16640. + 33280.*x - 32512.*x2)*H1)*zeta5 + (27832./3. - 124048.*x/3. + 174976.*x2/3.)*zeta6)
           + CA * CA * nf2 * (-359278./243. + 2810330./(2187.*x) + 2504941.*x/243. - 22772465.*x2/2187. + (92092./81. + 35776./(243.*x) + 320.*x/3. + 6205697.*x2/729.)*H0 + (20365./9. - 39190./(243.*x) - 620524.*x/243. + 132679.*x2/243.)*H1 + (406570./243. - 13760./(243.*x) + 9844.*x/243. + 12074.*x2/243.)*H01 + (84032./81. - 54668.*x/81. - 10280.*x2/9.)*H001 + (17752./27. - 4720.*x/9. + 680.*x2/3.)*H0001 + (1264./9. + 4544.*x/9. - 896.*x2/3.)*H00001 + (144. - 800.*x/3.)*H000001 + (1408./3. + 64.*x/3.)*H0000m10 + (9520./9. + 3328.*x/9. - 448.*x2)*H000m10 + (-32./3. - 64.*x/3.)*H000m101 + (19088./9. - 18752.*x/27. + 17104.*x2/27.)*H00m10 + (880./9. + 416.*x/9. + 448.*x2/3.)*H00m101 + (16./3. + 32.*x/3.)*H00m1001 + (333104./81. - 2944./(81.*x) - 117560.*x/81. + 46736.*x2/81.)*H0m10 + (1984./9. + 2240.*x/9. - 64.*x2/3.)*H0m101 + (1232./9. + 112.*x/9. + 2144.*x2/9.)*H0m1001 + (128./3. - 256.*x/3.)*H0m10001 + (1337632./243. + 64./(81.*x2) - 98312./(243.*x) + 662312.*x/243. - 244472.*x2/81.)*Hm10 + (42776./81. + 7168./(81.*x) + 83872.*x/81. + 47576.*x2/81.)*Hm101 + (6688./27. + 64./(9.*x) + 8720.*x/27. + 3824.*x2/27.)*Hm1001 + (1600./9. + 2048.*x/9. + 896.*x2/9.)*Hm10001 + (-52364./81. - 1353356.*x/243. - 55858.*x2/27.)*H00 + (33034./243. - 9964./(243.*x) - 179504.*x/243. + 48554.*x2/81.)*H10 + (-362. + 9856./(243.*x) + 14516.*x/27. - 24670.*x2/243.)*H11 + (2536./81. + 3232./(81.*x) + 14320.*x/81. - 16496.*x2/81.)*H101 + (2416./9. - 256./(27.*x) - 2672.*x/9. - 1880.*x2/27.)*H1001 + (-352./9. + 704.*x/9. - 704.*x2/9.)*H10001 + (8720./81. + 832./(81.*x) + 2348.*x/81. + 4388.*x2/27.)*H010 + (-9896./81. - 704./(27.*x) - 25616.*x/81. + 19496.*x2/27.)*H011 + (976./27. + 128./(27.*x) + 1840.*x/27. + 488.*x2/3.)*H0101 + (1384./9. + 1376.*x/9. - 64.*x2)*H01001 + (56./9. + 352.*x/9. + 976.*x2/27.)*H0010 + (-5288./27. - 5312.*x/27. - 232.*x2/3.)*H0011 + (-248./9. + 704.*x/9. - 32.*x2)*H00101 + (64. - 128.*x)*H001001 + (-8./3. - 736.*x/9. - 32.*x2/9.)*H00010 + (40./3. - 560.*x/3. + 416.*x2/9.)*H00011 + (32./3. + 64.*x/3.)*H000101 + (-16. + 32.*x)*H000011 + (-320. - 640.*x)*H000m1m10 + (784./3. + 1184.*x/3.)*H000m100 + (-160./3. - 320.*x/3.)*H00m10m10 + (-4768./9. + 4448.*x/9. + 2560.*x2/9.)*H00m1m10 + (32./3. + 64.*x/3.)*H00m1m101 + (5272./9. - 896.*x/9. - 160.*x2)*H00m100 + (-32./3. - 64.*x/3.)*H00m1010 + (-1136./9. + 1120.*x/9. + 320.*x2/9.)*H0m10m10 + (-1328. + 9952.*x/9. - 6992.*x2/9.)*H0m1m10 + (-96. - 352.*x/3. - 3136.*x2/9.)*H0m1m101 + (35672./27. + 256./(27.*x) + 12016.*x/27. + 5624.*x2/9.)*H0m100 + (32./3. - 160.*x/3. + 320.*x2/9.)*H0m1010 + (-256./9. + 256.*x/9. - 256.*x2/9.)*H0m1011 + (128./9. + 256.*x/9. + 256.*x2/9.)*Hm100m10 + (-2576./9. - 128./(27.*x) - 3104.*x/9. - 752.*x2/27.)*Hm10m10 + (-800./9. - 1600.*x/9. - 1600.*x2/9.)*Hm10m101 + (-105376./81. + 12544./(81.*x) + 17200.*x/81. + 132512.*x2/81.)*Hm1m10 + (-352./3. + 128./(27.*x) - 224.*x - 4672.*x2/27.)*Hm1m101 + (-752./9. - 1504.*x/9. - 1504.*x2/9.)*Hm1m1001 + (207812./81. + 10304./(81.*x) + 236968.*x/81. + 17420.*x2/27.)*Hm100 + (-32./9. - 256./(27.*x) - 608.*x/9. - 1984.*x2/27.)*Hm1010 + (-352./3. - 448.*x/3. - 928.*x2/9.)*Hm1011 + (-16./3. - 32.*x/3. - 32.*x2/3.)*Hm10010 + (-256./9. - 512.*x/9. - 512.*x2/9.)*Hm10011 + (20456./81. - 74824.*x/81. - 8240.*x2/9.)*H000 + (-32./9. + 64.*x/9. - 64.*x2/9.)*H100m10 + (31120./27. - 1024./(27.*x) - 40736.*x/27. + 4640.*x2/9.)*H10m10 + (-640./9. + 1280.*x/9. - 1280.*x2/9.)*H10m101 + (84484./81. + 7280./(81.*x) - 49904.*x/81. - 604.*x2)*H100 + (-5932./81. - 2624./(27.*x) - 38248.*x/81. + 45676.*x2/81.)*H110 + (-1528./81. - 3376./(81.*x) - 10096.*x/81. + 12632.*x2/81.)*H111 + (584./3. - 800.*x/3. + 136.*x2)*H1101 + (32./3. - 64.*x/3. + 64.*x2/3.)*H11001 + (-2248./27. + 64./(27.*x) + 2240.*x/27. + 64.*x2)*H1010 + (-344./27. - 64./(27.*x) + 544.*x/27. - 24.*x2)*H1011 + (80./3. - 160.*x/3. + 160.*x2/3.)*H10101 + (64./9. - 128.*x/9. + 128.*x2/9.)*H10010 + (176./9. - 352.*x/9. + 352.*x2/9.)*H10011 + (1280./3. + 1120.*x/3. - 1408.*x2/9.)*H010m10 + (7456./9. - 128./(27.*x) + 1624.*x/3. + 9808.*x2/27.)*H0100 + (-3208./27. - 128./(27.*x) - 9376.*x/27. - 6992.*x2/27.)*H0110 + (-1168./27. + 128./(27.*x) - 5536.*x/27. - 3376.*x2/27.)*H0111 + (56. + 448.*x/9. - 32.*x2/9.)*H01101 + (-512./9. - 176.*x/3. + 224.*x2/9.)*H01010 + (-8./3. - 32.*x/3.)*H01011 + (544./3. - 1088.*x/3.)*H0010m10 + (2552./9. + 288.*x - 320.*x2/3.)*H00100 + (352./9. - 320.*x/3. + 256.*x2/9.)*H00110 + (224./9. + 64.*x/3.)*H00111 + (64./3. - 128.*x/3.)*H001101 + (-80./3. + 160.*x/3.)*H001010 + (464./3. - 224.*x)*H000100 + (-32./3. - 64.*x/3.)*H000110 + (-64./3. - 128.*x/3.)*H00m1m1m10 + (-144. - 288.*x)*H00m1m100 + (80. + 160.*x)*H00m1000 + (-592./9. + 832.*x/9. + 64.*x2/3.)*H0m1m1m10 + (-1160./3. + 1456.*x/9. - 640.*x2/9.)*H0m1m100 + (1600./9. + 880.*x/9. + 32.*x2/9.)*H0m1000 + (-128./3. + 256.*x/3.)*H0m10100 + (64./9. + 128.*x/9. + 128.*x2/9.)*Hm10m1m10 + (-400./9. - 800.*x/9. - 800.*x2/9.)*Hm10m100 + (32./3. + 64.*x/3. + 64.*x2/3.)*Hm1m10m10 + (-336. + 128./(27.*x) - 1280.*x/3. - 8080.*x2/27.)*Hm1m1m10 + (416./3. + 832.*x/3. + 832.*x2/3.)*Hm1m1m101 + (-25288./27. - 896./(27.*x) - 34736.*x/27. - 11944.*x2/27.)*Hm1m100 + (-32./3. - 64.*x/3. - 64.*x2/3.)*Hm1m1010 + (64./9. + 128.*x/9. + 128.*x2/9.)*Hm1m1011 + (16280./27. + 1792./(27.*x) + 29584.*x/27. + 17264.*x2/27.)*Hm1000 + (-512./9. + 128.*x/9. + 1280.*x2/9.)*Hm10100 + (64./9. + 128.*x/9. + 128.*x2/9.)*Hm10111 + (-4736./27. + 22720.*x/27. - 368.*x2/3.)*H0000 + (256./9. - 512.*x/9. + 512.*x2/9.)*H10m1m10 + (-320./9. + 640.*x/9. - 640.*x2/9.)*H10m100 + (-1520./27. + 448./(9.*x) + 10504.*x/27. - 13984.*x2/27.)*H1000 + (64./9. - 128.*x/9. + 128.*x2/9.)*H110m10 + (3008./9. - 64./(3.*x) - 560.*x + 2480.*x2/9.)*H1100 + (1216./27. + 128./(9.*x) - 1472.*x/27. + 4544.*x2/27.)*H1110 + (-784./27. + 64./(9.*x) + 1472.*x/27. - 1808.*x2/27.)*H1111 + (-112./9. + 224.*x/9. - 224.*x2/9.)*H11101 + (-112./9. + 224.*x/9. - 224.*x2/9.)*H11010 + (160./3. - 320.*x/3. + 320.*x2/3.)*H10100 + (-128./9. + 256.*x/9. - 256.*x2/9.)*H10110 + (-64./9. + 128.*x/9. - 128.*x2/9.)*H10111 + (296./3. + 2032.*x/9. + 992.*x2/9.)*H01000 + (128. + 32.*x/9. + 64.*x2/9.)*H01100 + (-320./9. + 32.*x + 32.*x2/9.)*H01110 + (32./3. + 128.*x/3.)*H01111 + (64. - 128.*x)*H001100 + (-64./3. + 128.*x/3.)*H001110 + (-608./9. - 1216.*x/9. - 1216.*x2/9.)*Hm1m1m1m10 + (416./9. + 832.*x/9. + 832.*x2/9.)*Hm1m1m100 + (-592./9. - 1184.*x/9. - 1184.*x2/9.)*Hm1m1000 + (352./9. + 704.*x/9. + 704.*x2/9.)*Hm10000 + (320./3. + 4064.*x/9.)*H00000 + (-128./3. + 256.*x/3. - 256.*x2/3.)*H10000 + (-80./9. + 160.*x/9. - 160.*x2/9.)*H11000 + (64. - 128.*x + 128.*x2)*H11100 + (-112./3. + 224.*x/3. - 224.*x2/3.)*H11110 + (160./9. - 320.*x/9. + 320.*x2/9.)*H11111 - 192.*x*H000000 + (39148./81. - 2368./(27.*x) + 10120.*x/27. + 2072.*x2 + (32./3. + 64.*x/3.)*H00m1 + (-344./9. - 1504.*x/9. - 2272.*x2/9.)*H0m1 + (2816./27. - 160./(27.*x) + 1408.*x/27. + 304.*x2/9.)*Hm1 + (-7352./27. + 640./(9.*x) - 36208.*x/27. - 12184.*x2/27.)*H0 + (5384./9. + 352./(9.*x) - 7040.*x/9. + 5720.*x2/9.)*H1 + (80. + 880.*x/3. + 160.*x2/3.)*H01 + (-80./3. + 160.*x/3.)*H001 + (128./3. - 256.*x/3.)*H0m10 + (1184./9. + 2368.*x/9. + 2368.*x2/9.)*Hm1m1 + (368./9. - 416.*x/9. - 1568.*x2/9.)*Hm10 + (1904./9. + 1600.*x/9.)*H00 + (-80./3. + 160.*x/3. - 160.*x2/3.)*H10 + (-128./3. + 256.*x/3. - 256.*x2/3.)*H11 + 960.*x*H000)*zeta3 + (-188./3. - 712.*x/3.)*zeta32 + zeta2*(-406570./243. - 28184./(81.*x) + 652468.*x/243. - 12074.*x2/243. + (-448./3. - 896.*x/3.)*H000m1 + (-1088./3. + 1808.*x/9. - 64.*x2/9.)*H00m1 + (-7960./9. + 304.*x - 3304.*x2/9.)*H0m1 + (-95464./81. - 896./(81.*x) - 75272.*x/81. + 18680.*x2/81.)*Hm1 + (-84032./81. - 2944./(81.*x) - 6988.*x/9. + 10280.*x2/9.)*H0 + (-6136./9. - 352./(3.*x) - 7640.*x/27. + 27584.*x2/27.)*H1 + (-18904./27. - 128./(27.*x) - 16768.*x/27. - 4960.*x2/9.)*H01 + (-712./3. - 976.*x/3. + 1568.*x2/9.)*H001 + (-512./3. + 896.*x/3.)*H0001 + (-64./3. - 128.*x/3.)*H00m1m1 + (176./3. + 352.*x/3.)*H00m10 + (568./9. + 1472.*x/9. + 3232.*x2/9.)*H0m1m1 + (40./3. - 1232.*x/9. - 896.*x2/3.)*H0m10 + (832./9. + 1664.*x/9. + 1664.*x2/9.)*Hm10m1 + (-152./3. - 64./(27.*x) + 32.*x/3. + 632.*x2/27.)*Hm1m1 + (5008./27. + 256./(27.*x) + 6992.*x/27. + 920.*x2/9.)*Hm10 + (-128./9. - 256.*x/9. - 256.*x2/9.)*Hm101 + (-17752./27. - 4592.*x/27. - 680.*x2/3.)*H00 + (256./3. - 512.*x/3. + 512.*x2/3.)*H10m1 + (4448./27. - 64./(9.*x) - 7696.*x/27. + 8464.*x2/27.)*H10 + (-80./3. + 64./(27.*x) + 160.*x/3. + 368.*x2/27.)*H11 + (-272./9. + 544.*x/9. - 544.*x2/9.)*H101 + (-32./9. - 256.*x/9. + 32.*x2/9.)*H010 + (-208./9. - 32.*x/9. - 64.*x2/9.)*H011 + (-32./3. + 64.*x/3.)*H0011 + (-128./3. + 256.*x/3.)*H0m100 + (-1552./9. - 3104.*x/9. - 3104.*x2/9.)*Hm1m1m1 + (256./3. + 512.*x/3. + 512.*x2/3.)*Hm1m10 + (-1552./9. - 1952.*x/9. - 800.*x2/9.)*Hm100 + (-1264./9. - 1216.*x/9. + 896.*x2/3.)*H000 + (400./9. - 800.*x/9. + 800.*x2/9.)*H100 + (-112./9. + 224.*x/9. - 224.*x2/9.)*H110 + (-64./3. + 128.*x/3. - 128.*x2/3.)*H111 + (-144. + 288.*x)*H0000 + (5264./9. - 1600.*x/3. - 1984.*x2/9. + (752./3. - 896.*x/3.)*H0)*zeta3) + (25360./27. + 6208./(27.*x) + 30716.*x/27. - 5384.*x2/9. + (256./3. - 512.*x/3.)*H0m1 + (580./9. - 1144.*x/9. - 3448.*x2/9.)*Hm1 + (1080. + 1076.*x/3. - 3040.*x2/9.)*H0 + (-388./3. + 776.*x/3. - 776.*x2/3.)*H1 + (340. + 568.*x/3.)*H00)*zeta4 + (4016./9. + 12104.*x/9. - 192.*x2 + (112./3. + 1664.*x/3.)*H0)*zeta5 + (83./9. + 4034.*x/9.)*zeta6)
           + CA * CF * nf2 * (322775./81. - 7129384./(2187.*x) - 732721.*x/243. + 5335846.*x2/2187. + (-281687./243. - 79552./(243.*x) + 526192.*x/243. - 3523264.*x2/729.)*H0 + (-399817./243. + 63016./(243.*x) + 363164.*x/243. - 68596.*x2/243.)*H1 + (-32656./27. + 11776./(243.*x) - 241220.*x/81. + 35740.*x2/27.)*H01 + (-112724./81. + 2036.*x/81. - 23524.*x2/27.)*H001 + (-20776./27. + 5704.*x/27. - 736.*x2)*H0001 + (-352. - 3104.*x/9. + 4736.*x2/9.)*H00001 + (-1088./3. + 704.*x)*H000001 + (-2080./3. + 704.*x/3.)*H0000m10 + (-5248./3. - 3424.*x/9. + 5312.*x2/9.)*H000m10 + (128./3. - 128.*x/3.)*H000m101 + (-114800./27. + 23888.*x/27. - 54848.*x2/27.)*H00m10 + (-1312./9. + 1024.*x/9. - 1024.*x2/3.)*H00m101 + (-16./3. - 32.*x/3.)*H00m1001 + (-229768./27. + 5888./(81.*x) + 24184.*x/27. + 135368.*x2/81.)*H0m10 + (5872./27. + 4544.*x/27. + 6304.*x2/9.)*H0m101 + (-1048./9. + 2336.*x/9. - 160.*x2)*H0m1001 + (-991630./81. - 64./(27.*x2) + 151808./(243.*x) - 908692.*x/81. + 408776.*x2/243.)*Hm10 + (-8./81. - 6656./(81.*x) - 36928.*x/81. - 13720.*x2/27.)*Hm101 + (1496./9. + 1280./(27.*x) + 5848.*x/9. + 20096.*x2/27.)*Hm1001 + (608./9. + 1216.*x/9. + 1216.*x2/9.)*Hm10001 + (1178042./243. + 2929292.*x/243. + 1684648.*x2/243.)*H00 + (559292./243. - 35824./(243.*x) - 941080.*x/243. + 417704.*x2/243.)*H10 + (747910./243. - 62120./(243.*x) - 894044.*x/243. + 208324.*x2/243.)*H11 + (-39200./81. - 1376./(81.*x) + 33088.*x/81. + 3004.*x2/81.)*H101 + (-5384./9. + 896./(27.*x) + 1936.*x/3. + 4528.*x2/27.)*H1001 + (592./9. - 1184.*x/9. + 1184.*x2/9.)*H10001 + (79280./81. - 1408./(27.*x) - 90460.*x/81. - 36572.*x2/81.)*H010 + (129112./81. - 896./(81.*x) + 52456.*x/81. - 1048.*x2/3.)*H011 + (-5600./27. - 256./(27.*x) - 896.*x/27. + 464.*x2/9.)*H0101 + (-3088./9. - 832.*x/3. + 1568.*x2/9.)*H01001 + (14456./27. - 5056.*x/27. - 10256.*x2/27.)*H0010 + (3728./3. + 2312.*x/9. + 1024.*x2/3.)*H0011 + (-544./9. + 1472.*x/9. + 64.*x2)*H00101 + (-160. + 320.*x)*H001001 + (72. - 3712.*x/9. + 64.*x2/3.)*H00010 + (808./3. - 256.*x - 192.*x2)*H00011 + (-32./3. - 64.*x/3.)*H000101 + (-176./3. + 352.*x/3.)*H000010 + (560./3. - 1120.*x/3.)*H000011 + (2816./3. + 5632.*x/3.)*H000m1m10 + (-832./3. - 1984.*x/3.)*H000m100 + (608./3. + 1216.*x/3.)*H00m10m10 + (13664./9. - 9536.*x/9. - 2560.*x2/3.)*H00m1m10 + (-32./3. - 64.*x/3.)*H00m1m101 + (-8096./9. + 8480.*x/9. - 128.*x2/9.)*H00m100 + (32./3. + 64.*x/3.)*H00m1010 + (3664./9. - 832.*x/3. - 640.*x2/3.)*H0m10m10 + (30352./9. - 18208.*x/9. + 44960.*x2/27.)*H0m1m10 + (16./9. + 2752.*x/9. + 1216.*x2/3.)*H0m1m101 + (-45376./27. - 512./(27.*x) - 14576.*x/27. - 5888.*x2/27.)*H0m100 + (-112./3. + 2240.*x/9. + 64.*x2/9.)*H0m1010 + (64./9. - 128.*x/3. - 128.*x2/9.)*H0m1011 + (-800./9. - 1600.*x/9. - 1600.*x2/9.)*Hm100m10 + (25696./27. + 1280./(27.*x) + 34640.*x/27. + 7360.*x2/27.)*Hm10m10 + (448./9. + 896.*x/9. + 896.*x2/9.)*Hm10m101 + (92200./27. - 22784./(81.*x) + 13024.*x/27. - 264584.*x2/81.)*Hm1m10 + (-11600./27. - 14128.*x/27. - 7648.*x2/27.)*Hm1m101 + (-16./9. - 32.*x/9. - 32.*x2/9.)*Hm1m1001 + (-291352./81. - 17024./(81.*x) - 324320.*x/81. - 49600.*x2/81.)*Hm100 + (400./9. + 1024./(27.*x) + 1072.*x/3. + 10912.*x2/27.)*Hm1010 + (928./9. + 1216.*x/9. + 928.*x2/9.)*Hm1011 + (-32./9. - 64.*x/9. - 64.*x2/9.)*Hm10101 + (64. + 128.*x + 128.*x2)*Hm10010 + (64./9. + 128.*x/9. + 128.*x2/9.)*Hm10011 + (93196./81. + 156712.*x/81. - 117896.*x2/27.)*H000 + (-32./9. + 64.*x/9. - 64.*x2/9.)*H100m10 + (-27808./9. + 256./(3.*x) + 34912.*x/9. - 1024.*x2)*H10m10 + (128./9. - 256.*x/9. + 256.*x2/9.)*H10m101 + (-314080./81. - 17792./(81.*x) + 212576.*x/81. + 39208.*x2/27.)*H100 + (85984./81. + 4960./(81.*x) - 134936.*x/81. + 40660.*x2/81.)*H110 + (25780./81. + 2368./(81.*x) - 80696.*x/81. + 51976.*x2/81.)*H111 + (-2504./27. - 256./(27.*x) + 1600.*x/27. + 128.*x2)*H1101 + (128./9. - 256.*x/9. + 256.*x2/9.)*H11001 + (3112./9. - 512./(27.*x) - 4312.*x/9. + 3968.*x2/27.)*H1010 + (560./3. - 2816.*x/9. + 2944.*x2/9.)*H1011 + (112./9. - 224.*x/9. + 224.*x2/9.)*H10101 + (-160./9. + 320.*x/9. - 320.*x2/9.)*H10010 + (16. - 32.*x + 32.*x2)*H10011 + (-11168./9. - 8960.*x/9. + 2944.*x2/9.)*H010m10 + (-79192./27. + 512./(27.*x) - 24088.*x/27. - 4976.*x2/3.)*H0100 + (5248./9. - 256./(27.*x) - 224.*x/9. - 4624.*x2/27.)*H0110 + (6880./27. - 256./(27.*x) - 7040.*x/27. - 2000.*x2/27.)*H0111 + (-80. - 96.*x - 320.*x2/9.)*H01101 + (376./3. + 256.*x/3. - 736.*x2/9.)*H01010 + (208./9. - 416.*x/9. + 32.*x2)*H01011 + (-1600./3. + 3200.*x/3.)*H0010m10 + (-3160./3. - 352.*x/3. + 4736.*x2/9.)*H00100 + (1312./9. - 3136.*x/9. - 64.*x2)*H00110 + (80./9. - 2144.*x/9. + 64.*x2/3.)*H00111 + (-64./3. + 128.*x/3.)*H001101 + (208./3. - 416.*x/3.)*H001010 + (-656. + 1056.*x)*H000100 + (96. - 448.*x/3.)*H000110 + (64./3. - 128.*x/3.)*H000111 + (64./3. + 128.*x/3.)*H00m1m1m10 + (1328./3. + 2656.*x/3.)*H00m1m100 + (-32./3. - 64.*x/3.)*H00m1000 + (160./3. - 896.*x/9. - 512.*x2/9.)*H0m1m1m10 + (7912./9. - 3104.*x/9. - 2464.*x2/9.)*H0m1m100 + (-1744./9. + 576.*x - 32.*x2/9.)*H0m1000 + (-32./9. - 64.*x/9. - 64.*x2/9.)*Hm10m1m10 + (-176./9. - 352.*x/9. - 352.*x2/9.)*Hm10m100 + (32. + 64.*x + 64.*x2)*Hm1m10m10 + (3296./9. + 4640.*x/9. + 1120.*x2/3.)*Hm1m1m10 + (-544./3. - 1088.*x/3. - 1088.*x2/3.)*Hm1m1m101 + (52856./27. + 3328./(27.*x) + 76168.*x/27. + 20096.*x2/27.)*Hm1m100 + (-544./9. - 1088.*x/9. - 1088.*x2/9.)*Hm1m1010 + (64./9. + 128.*x/9. + 128.*x2/9.)*Hm1m1011 + (-2744./27. + 640./(9.*x) + 11984.*x/27. + 21872.*x2/27.)*Hm1000 + (-416./9. - 832.*x/9. - 832.*x2/9.)*Hm10100 + (32./3. + 64.*x/3. + 64.*x2/3.)*Hm10110 + (-64./9. - 128.*x/9. - 128.*x2/9.)*Hm10111 + (23608./9. - 27680.*x/27. + 9184.*x2/9.)*H0000 + (-320./9. + 640.*x/9. - 640.*x2/9.)*H10m1m10 + (-32./3. + 64.*x/3. - 64.*x2/3.)*H10m100 + (-7936./9. + 640./(9.*x) + 1440.*x - 1552.*x2/3.)*H1000 + (256./9. - 512.*x/9. + 512.*x2/9.)*H110m10 + (-2504./3. + 640./(27.*x) + 9824.*x/9. - 9424.*x2/27.)*H1100 + (10784./27. - 1024./(27.*x) - 16384.*x/27. + 2336.*x2/27.)*H1110 + (2440./9. - 704./(27.*x) - 3808.*x/9. + 6800.*x2/27.)*H1111 + (-208./9. + 416.*x/9. - 416.*x2/9.)*H11101 + (-400./9. + 800.*x/9. - 800.*x2/9.)*H11010 + (-256./9. + 512.*x/9. - 512.*x2/9.)*H11011 + (-416./9. + 832.*x/9. - 832.*x2/9.)*H10100 + (-32./3. + 64.*x/3. - 64.*x2/3.)*H10110 + (-448./9. + 896.*x/9. - 896.*x2/9.)*H10111 + (-3536./9. + 224.*x/9. + 1184.*x2/9.)*H01000 + (-1072./3. - 1088.*x/9. - 448.*x2/3.)*H01100 + (592./3. + 32.*x - 608.*x2/9.)*H01110 + (272./9. + 32.*x/9. - 832.*x2/9.)*H01111 + (-640./3. + 1280.*x/3.)*H001000 + (-416./3. + 832.*x/3.)*H001100 + (320./3. - 640.*x/3.)*H001110 + (128./3. - 256.*x/3.)*H001111 + (160./3. + 320.*x/3. + 320.*x2/3.)*Hm1m1m1m10 + (-32. - 64.*x - 64.*x2)*Hm1m1m100 + (-1040./9. - 2080.*x/9. - 2080.*x2/9.)*Hm1m1000 + (1184./9. + 2368.*x/9. + 2368.*x2/9.)*Hm10000 + (1408./3. + 11648.*x/9.)*H00000 + (64./3. - 128.*x/3. + 128.*x2/3.)*H10000 + (-304./9. + 608.*x/9. - 608.*x2/9.)*H11000 + (-928./9. + 1856.*x/9. - 1856.*x2/9.)*H11100 + (208./9. - 416.*x/9. + 416.*x2/9.)*H11110 + (-320./9. + 640.*x/9. - 640.*x2/9.)*H11111 + (640. + 1792.*x)*H000000 + (-8704./81. + 1088./(3.*x) - 446704.*x/81. + 53816.*x2/81. + (-32./3. - 64.*x/3.)*H00m1 + (-176./9. + 2944.*x/9. + 3008.*x2/9.)*H0m1 + (-14456./27. + 64./(9.*x) - 17632.*x/27. - 11128.*x2/27.)*Hm1 + (39296./27. - 256./(3.*x) + 65032.*x/27. - 11152.*x2/27.)*H0 + (-19592./27. - 832./(9.*x) + 25696.*x/27. - 18616.*x2/27.)*H1 + (-1760./9. - 992.*x/3. - 288.*x2)*H01 + (160./3. - 320.*x/3.)*H001 + (-1568./9. - 3136.*x/9. - 3136.*x2/9.)*Hm1m1 + (272./9. + 544.*x/9. + 544.*x2/9.)*Hm10 + (1480./3. - 464.*x/9. - 3488.*x2/9.)*H00 + (-592./9. + 1184.*x/9. - 1184.*x2/9.)*H10 + (-128./3. + 256.*x/3. - 256.*x2/3.)*H11 + (1664./3. - 5504.*x/3.)*H000)*zeta3 + (680./3. + 1264.*x/3.)*zeta32 + zeta2*(32656./27. + 140032./(243.*x) - 667472.*x/81. - 35740.*x2/27. + (1280./3. + 2944.*x/3.)*H000m1 + (8144./9. - 5792.*x/9. - 256.*x2/3.)*H00m1 + (39656./27. - 31856.*x/27. + 3568.*x2/27.)*H0m1 + (138308./81. - 4736./(81.*x) + 56464.*x/81. - 91132.*x2/81.)*Hm1 + (112724./81. + 5888./(81.*x) + 70516.*x/81. + 23524.*x2/27.)*H0 + (177500./81. + 4256./(27.*x) - 52624.*x/81. - 135296.*x2/81.)*H1 + (51128./27. + 256./(27.*x) + 28208.*x/27. + 21088.*x2/27.)*H01 + (7376./9. + 3296.*x/9. - 1472.*x2/3.)*H001 + (480. - 2752.*x/3.)*H0001 + (64./3. + 128.*x/3.)*H00m1m1 + (-160. - 320.*x)*H00m10 + (224./9. - 3200.*x/9. - 3904.*x2/9.)*H0m1m1 + (-2704./9. + 896.*x/9. + 1952.*x2/9.)*H0m10 + (-464./9. - 928.*x/9. - 928.*x2/9.)*Hm10m1 + (16544./27. + 21088.*x/27. + 12688.*x2/27.)*Hm1m1 + (-33352./27. - 1792./(27.*x) - 52592.*x/27. - 1120.*x2)*Hm10 + (64./3. + 128.*x/3. + 128.*x2/3.)*Hm101 + (20776./27. + 18184.*x/27. + 736.*x2)*H00 + (-32. + 64.*x - 64.*x2)*H10m1 + (-12712./27. - 128./(9.*x) + 17624.*x/27. - 14672.*x2/27.)*H10 + (-2440./27. + 256./(27.*x) + 5360.*x/27. - 944.*x2/3.)*H11 + (-32./3. + 64.*x/3. - 64.*x2/3.)*H101 + (-664./9. - 736.*x/9. - 352.*x2/3.)*H010 + (160./3. + 416.*x/9. + 64.*x2)*H011 + (-16./3. + 32.*x/3.)*H0010 + (32./3. - 64.*x/3.)*H0011 + (208. + 416.*x + 416.*x2)*Hm1m1m1 + (32./9. + 64.*x/9. + 64.*x2/9.)*Hm1m10 + (-1024./9. - 2048.*x/9. - 2048.*x2/9.)*Hm100 + (352. - 320.*x/9. - 4736.*x2/9.)*H000 + (-112. + 224.*x - 224.*x2)*H100 + (-16. + 32.*x - 32.*x2)*H110 + (448./9. - 896.*x/9. + 896.*x2/9.)*H111 + (1088./3. - 1408.*x/3.)*H0000 + (-9344./9. - 7744.*x/9. + 7040.*x2/9. + (-1760./3. + 1792.*x/3.)*H0)*zeta3) + (-1502./3. - 3968./(27.*x) - 27524.*x/27. - 46052.*x2/27. + (644./9. + 1288.*x/9. + 1288.*x2/9.)*Hm1 + (-7970./9. - 33836.*x/9. + 5752.*x2/9.)*H0 + (536./3. - 1072.*x/3. + 1072.*x2/3.)*H1 + (-688./3. - 2528.*x/3.)*H00)*zeta4 + (8528./9. - 35632.*x/9. - 4624.*x2/9. + (976. - 2912.*x/3.)*H0)*zeta5 + (8972./9. - 1448.*x/3.)*zeta6)
           + CF * CF * nf2 * (-22243555./2916. + 5992./(27.*x) + 47909.*x/1458. + 1759850.*x2/243. + (-1470041./243. - 64./(81.*x) - 350860.*x/243. - 1228168.*x2/729.)*H0 + (-996311./243. - 144008./(729.*x) + 886568.*x/243. + 558656.*x2/729.)*H1 + (-915962./243. + 294508.*x/243. - 198344.*x2/243.)*H01 + (-185744./81. - 26000.*x/81. + 19208.*x2/27.)*H001 + (-57160./27. + 2464.*x/9. - 22112.*x2/27.)*H0001 + (-2224./3. + 7712.*x/9. + 4288.*x2/9.)*H00001 + (-1600./3. + 3200.*x/3.)*H000001 + 768.*H0000m10 + (11200./9. - 128.*x/9. - 6400.*x2/9.)*H000m10 + (90208./27. - 11392.*x/27. + 17696.*x2/9.)*H00m10 + (-128./9. - 256.*x/9. + 256.*x2/9.)*H00m101 + (411520./81. - 98752.*x/81. - 160016.*x2/81.)*H0m10 + (-1952./27. - 5824.*x/27. - 2048.*x2/27.)*H0m101 + (-704./9. - 640.*x/9. - 1280.*x2/9.)*H0m1001 + (604784./81. + 64./(81.*x2) + 320./(27.*x) + 203024.*x/27. + 1024.*x2/9.)*Hm10 + (-2032./27. - 3328.*x/27. - 272.*x2/3.)*Hm101 + (-3584./27. - 8128.*x/27. - 3904.*x2/27.)*Hm1001 + (-64./9. - 128.*x/9. - 128.*x2/9.)*Hm10001 + (-1346774./243. - 2024684.*x/243. - 93296.*x2/243.)*H00 + (-846578./243. + 23840./(243.*x) + 678292.*x/243. + 37328.*x2/81.)*H10 + (-588070./243. + 25600./(243.*x) + 580592.*x/243. - 15448.*x2/81.)*H11 + (32432./81. - 320./(81.*x) - 27904.*x/81. + 856.*x2/27.)*H101 + (7280./27. - 1024./(27.*x) - 7840.*x/27. - 5344.*x2/27.)*H1001 + (-1088./9. + 2176.*x/9. - 2176.*x2/9.)*H10001 + (-186064./81. - 27496.*x/81. - 89704.*x2/81.)*H010 + (-109804./81. - 52384.*x/81. - 40256.*x2/81.)*H011 + (256./27. + 6784.*x/27. - 8080.*x2/27.)*H0101 + (1568./9. + 640.*x/9. - 1088.*x2/9.)*H01001 + (-47464./27. + 7280.*x/27. - 640.*x2/3.)*H0010 + (-30016./27. + 5216.*x/27. - 6464.*x2/27.)*H0011 + (160./3. - 640.*x/3. - 128.*x2/9.)*H00101 + (320./3. - 640.*x/3.)*H001001 + (-1760./3. + 960.*x + 3200.*x2/9.)*H00010 + (-2432./9. + 3584.*x/9. + 2048.*x2/9.)*H00011 + (-1024./3. + 2048.*x/3.)*H000010 + (-512./3. + 1024.*x/3.)*H000011 + (-1280./3. - 2560.*x/3.)*H000m1m10 + (384. + 1280.*x/3.)*H000m100 + (-256./3. - 512.*x/3.)*H00m10m10 + (-1664./3. + 7424.*x/9. + 4352.*x2/9.)*H00m1m10 + (6016./9. - 3584.*x/9. - 512.*x2/3.)*H00m100 + (-1472./9. + 128.*x + 1280.*x2/9.)*H0m10m10 + (-1312. + 5440.*x/9. - 9440.*x2/9.)*H0m1m10 + 256.*H0m1m101/3. + (47584./27. - 13888.*x/27. + 31856.*x2/27.)*H0m100 + (-128./3. - 256.*x/3. - 512.*x2/3.)*H0m1010 + (-128./9. - 256.*x/9. - 512.*x2/9.)*H0m1011 + (128./3. + 256.*x/3. + 256.*x2/3.)*Hm100m10 + (-12128./27. - 512./(27.*x) - 17536.*x/27. - 800.*x2/3.)*Hm10m10 + (256./9. + 512.*x/9. + 512.*x2/9.)*Hm10m101 + (-64112./81. + 3584./(27.*x) + 68768.*x/81. + 151376.*x2/81.)*Hm1m10 + (3328./27. + 6656.*x/27. + 2048.*x2/27.)*Hm1m101 + (640./9. + 1280.*x/9. + 1280.*x2/9.)*Hm1m1001 + (211120./81. - 1792./(27.*x) + 155984.*x/81. - 64384.*x2/81.)*Hm100 + (-256./3. - 640.*x/3. - 128.*x2)*Hm1010 + (-256./9. - 640.*x/9. - 128.*x2/3.)*Hm1011 + (-128./3. - 256.*x/3. - 256.*x2/3.)*Hm10010 + (-128./9. - 256.*x/9. - 256.*x2/9.)*Hm10011 + (-73348./27. - 183092.*x/81. + 35072.*x2/81.)*H000 + (-256./9. + 512.*x/9. - 512.*x2/9.)*H100m10 + (3904./3. - 512./(9.*x) - 5248.*x/3. + 1856.*x2/3.)*H10m10 + (128./3. - 256.*x/3. + 256.*x2/3.)*H10m101 + (113188./81. + 6464./(81.*x) - 39104.*x/81. - 29120.*x2/27.)*H100 + (-54568./81. - 1856./(81.*x) + 119504.*x/81. - 6376.*x2/9.)*H110 + (-5060./27. - 64./(27.*x) + 7976.*x/9. - 17824.*x2/27.)*H111 + (-3056./27. + 256./(27.*x) + 6400.*x/27. - 7760.*x2/27.)*H1101 + (-9920./27. + 256./(27.*x) + 16960.*x/27. - 11456.*x2/27.)*H1010 + (-4688./27. + 7456.*x/27. - 7744.*x2/27.)*H1011 + (-64./9. + 128.*x/9. - 128.*x2/9.)*H10101 + (-64. + 128.*x - 128.*x2)*H10010 + (-32./9. + 64.*x/9. - 64.*x2/9.)*H10011 + (1408./3. + 1024.*x/3. - 2816.*x2/9.)*H010m10 + (9544./9. + 7088.*x/9. + 2320.*x2/9.)*H0100 + (-13520./27. + 13984.*x/27. - 464.*x2/9.)*H0110 + (-4984./27. + 12272.*x/27. + 128.*x2)*H0111 + (160./3. - 64.*x/9. + 256.*x2/3.)*H01101 + (-608./9. - 832.*x/9. + 704.*x2/9.)*H01010 + (32. - 64.*x + 704.*x2/9.)*H01011 + (256. - 512.*x)*H0010m10 + (3616./9. + 320.*x - 3584.*x2/9.)*H00100 + (-928./9. + 2432.*x/9. + 896.*x2/9.)*H00110 + (256./9. + 640.*x/9. + 256.*x2/3.)*H00111 + (-128./3. + 256.*x/3.)*H001010 + (832./3. - 384.*x)*H000100 + (-256./3. + 512.*x/3.)*H000110 + (-64./3. + 128.*x/3.)*H000111 + (-512./3. - 1024.*x/3.)*H00m1m100 + (128./3. + 256.*x/3.)*H00m1000 + (-128./9. - 256.*x/9. - 256.*x2/9.)*H0m1m1m10 + (-3008./9. + 1408.*x/9. + 896.*x2/9.)*H0m1m100 + (1120./9. + 64.*x/3. + 640.*x2/9.)*H0m1000 + (-256./9. - 512.*x/9. - 512.*x2/9.)*Hm10m1m10 + (-256./9. - 512.*x/9. - 512.*x2/9.)*Hm10m100 + (-128./3. - 256.*x/3. - 256.*x2/3.)*Hm1m10m10 + (-160./9. - 448.*x/9. - 32.*x2)*Hm1m1m10 + (-25136./27. - 1024./(27.*x) - 38176.*x/27. - 17264.*x2/27.)*Hm1m100 + (256./3. + 512.*x/3. + 512.*x2/3.)*Hm1m1010 + (256./9. + 512.*x/9. + 512.*x2/9.)*Hm1m1011 + (7136./27. + 256./(27.*x) + 13408.*x/27. + 6272.*x2/27.)*Hm1000 + (128./9. + 256.*x/9. + 256.*x2/9.)*Hm10100 + (-54332./27. + 4504.*x/3. - 21952.*x2/27.)*H0000 + (128./3. - 256.*x/3. + 256.*x2/3.)*H10m1m10 + (256./9. - 512.*x/9. + 512.*x2/9.)*H10m100 + (4768./9. - 512./(9.*x) - 704.*x + 1088.*x2/9.)*H1000 + (-640./9. + 1280.*x/9. - 1280.*x2/9.)*H110m10 + (208. - 256./(27.*x) - 832.*x/9. - 4688.*x2/27.)*H1100 + (-11840./27. + 256./(9.*x) + 18208.*x/27. - 7600.*x2/27.)*H1110 + (-6536./27. + 512./(27.*x) + 9952.*x/27. - 1664.*x2/9.)*H1111 + (256./9. - 512.*x/9. + 512.*x2/9.)*H11101 + (224./9. - 448.*x/9. + 448.*x2/9.)*H11010 + (320./9. - 640.*x/9. + 640.*x2/9.)*H11011 + (-928./9. + 1856.*x/9. - 1856.*x2/9.)*H10100 + (224./9. - 448.*x/9. + 448.*x2/9.)*H10110 + (512./9. - 1024.*x/9. + 1024.*x2/9.)*H10111 + (608./3. + 1280.*x/9. - 3136.*x2/9.)*H01000 + (800./9. + 128.*x - 512.*x2/9.)*H01100 + (-1280./9. - 640.*x/9. + 320.*x2/3.)*H01110 + (-368./9. - 416.*x/9. + 832.*x2/9.)*H01111 + (448./3. - 896.*x/3.)*H001000 + (64. - 128.*x)*H001100 + (-256./3. + 512.*x/3.)*H001110 + (-128./3. + 256.*x/3.)*H001111 + (128./9. + 256.*x/9. + 256.*x2/9.)*Hm1m1m1m10 + (64./9. + 128.*x/9. + 128.*x2/9.)*Hm1m1m100 + (-448./9. - 896.*x/9. - 896.*x2/9.)*Hm1m1000 + (128./9. + 256.*x/9. + 256.*x2/9.)*Hm10000 + (-432. + 5504.*x/9. + 640.*x2)*H00000 + (-832./9. + 1664.*x/9. - 1664.*x2/9.)*H10000 + (-800./9. + 1600.*x/9. - 1600.*x2/9.)*H11000 + (-160./9. + 320.*x/9. - 320.*x2/9.)*H11100 + (128./9. - 256.*x/9. + 256.*x2/9.)*H11110 + (160./9. - 320.*x/9. + 320.*x2/9.)*H11111 + (-320. + 640.*x)*H000000 + (68092./81. - 4096./(27.*x) - 44944.*x/81. - 88160.*x2/27. + (608./9. + 64.*x/9.)*H0m1 + (848./9. + 192.*x + 560.*x2/9.)*Hm1 + (456. - 15392.*x/9. + 48112.*x2/27.)*H0 + (544./9. + 512./(9.*x) + 320.*x/9. + 704.*x2/9.)*H1 + (448./9. + 832.*x/9. + 128.*x2)*H01 + (-64. + 128.*x)*H001 + (656./9. - 3104.*x/9. - 3776.*x2/9.)*H00 + (160./9. - 320.*x/9. + 320.*x2/9.)*H10 + (-64./3. + 128.*x/3. - 128.*x2/3.)*H11 + (448./3. + 1664.*x/3.)*H000)*zeta3 + (-416./3. - 704.*x/3.)*zeta32 + zeta2*(915962./243. + 320./(27.*x) + 1532708.*x/243. + 198344.*x2/243. + (-640./3. - 1280.*x/3.)*H000m1 + (-2368./9. + 3968.*x/9. + 640.*x2/3.)*H00m1 + (-15760./27. + 13984.*x/27. - 12112.*x2/27.)*H0m1 + (-25960./81. + 1792./(27.*x) + 44368.*x/81. + 83032.*x2/81.)*Hm1 + (185744./81. - 72752.*x/81. - 19208.*x2/27.)*H0 + (-21496./27. - 5056./(81.*x) - 80.*x + 73120.*x2/81.)*H1 + (-17968./27. - 14944.*x/27. - 6080.*x2/27.)*H01 + (-992./3. - 1792.*x/9. + 256.*x2)*H001 + (-640./3. + 1280.*x/3.)*H0001 + (256./3. + 512.*x/3.)*H00m10 + (-832./9. - 128.*x/9. - 128.*x2/9.)*H0m1m1 + (2080./9. - 320.*x/9. + 512.*x2/9.)*H0m10 + (-128./3. - 256.*x/3. - 256.*x2/3.)*Hm10m1 + (-3568./27. - 7328.*x/27. - 2480.*x2/27.)*Hm1m1 + (15088./27. + 512./(27.*x) + 22976.*x/27. + 8656.*x2/27.)*Hm10 + (-64./3. - 128.*x/3. - 128.*x2/3.)*Hm101 + (57160./27. - 18784.*x/27. + 22112.*x2/27.)*H00 + (-64./3. + 128.*x/3. - 128.*x2/3.)*H10m1 + (1408./9. + 512./(27.*x) - 2336.*x/9. + 10096.*x2/27.)*H10 + (3296./27. - 256./(27.*x) - 7072.*x/27. + 8192.*x2/27.)*H11 + (64./3. - 128.*x/3. + 128.*x2/3.)*H101 + (-64./3. + 320.*x/9. + 320.*x2/9.)*H010 + (-416./9. - 64.*x/9. - 640.*x2/9.)*H011 + (-64./3. + 128.*x/3.)*H0010 + (64./9. + 128.*x/9. + 128.*x2/9.)*Hm1m1m1 + (-512./9. - 1024.*x/9. - 1024.*x2/9.)*Hm1m10 + (128./9. + 256.*x/9. + 256.*x2/9.)*Hm100 + (2224./3. - 7840.*x/9. - 4288.*x2/9.)*H000 + (128. - 256.*x + 256.*x2)*H100 + (-128./9. + 256.*x/9. - 256.*x2/9.)*H110 + (-64./3. + 128.*x/3. - 128.*x2/3.)*H111 + (1600./3. - 3200.*x/3.)*H0000 + (2432./9. + 12544.*x/9. - 2176.*x2/9. + (192. - 128.*x)*H0)*zeta3) + (-8848./27. + 896./(27.*x) + 62368.*x/27. + 70376.*x2/27. + (136./9. + 272.*x/9. + 272.*x2/9.)*Hm1 + (568./9. + 2384.*x - 5344.*x2/9.)*H0 + (-88. + 176.*x - 176.*x2)*H1 + (928./3. + 2944.*x/3.)*H00)*zeta4 + (-6496./9. + 992.*x + 224.*x2 + (-1120./3. + 2624.*x/3.)*H0)*zeta5 + (-6884./9. + 840.*x)*zeta6)
           + d4FFonNA * nf2 * (128. + 2432.*x - 2304.*x2 + (-4096.*x - 1920.*x2)*H0 + (6784. - 4864.*x - 1920.*x2)*H1 + (2816. + 5888.*x)*H01 + (-10752.*x + 2816.*x2)*H001 + (-8192.*x + 2560.*x2)*H0001 + 1024.*H00m10 + (2560. - 3072.*x - 1280.*x2)*H0m10 + (2560. - 9216.*x - 2048.*x2)*H0m101 + (2048. - 4096.*x)*H0m10001 + (6400. + 6912.*x - 768.*x2)*Hm10 + (8960. + 8192.*x - 2816.*x2)*Hm101 + (-1024. - 2048.*x - 1024.*x2)*Hm1001 + (6144. + 6144.*x)*Hm10001 + (-1024.*x + 768.*x2)*H00 + (13824. - 15360.*x + 1536.*x2)*H1001 + (6144. + 6144.*x)*H01001 + (2048. - 4096.*x)*H001001 + (-512. + 1024.*x)*H0m1m10 + (1536. - 5120.*x - 1024.*x2)*H0m100 + (-256. + 1024.*x + 1280.*x2)*Hm1m10 + (2048. + 4096.*x + 2048.*x2)*Hm1m101 + (4608. + 3584.*x - 2048.*x2)*Hm100 + 512.*x*H000 + (512. - 1024.*x)*H10m10 + (-3072. + 4608.*x - 2048.*x2)*H100 + (-1024. + 13312.*x - 1536.*x2)*H0100 + (-2048. + 4096.*x)*H0m10100 + (1024. + 2048.*x + 1024.*x2)*Hm1m100 + (-256. - 512.*x)*Hm1000 + (-6144. - 6144.*x)*Hm10100 + (-256. + 512.*x)*H1000 + (-13824. + 15360.*x - 1536.*x2)*H1100 + (-6144. - 6144.*x)*H01100 + (-2048. + 4096.*x)*H001100 + (128./3. + 35072.*x/3. - 4736.*x2/3. + (1536. + 3072.*x + 1536.*x2)*Hm1 + (-27648.*x - 512.*x2)*H0 + (14080. - 15872.*x + 1024.*x2)*H1 + (6144. + 6144.*x)*H01 + (2048. - 4096.*x)*H001 + (2048. - 4096.*x)*H0m10 + (6144. + 6144.*x)*Hm10)*zeta3 + (256. - 512.*x)*zeta32 + zeta2*(-2816. + 1024.*x + (-2816. + 9728.*x + 2048.*x2)*H0m1 + (-9088. - 7680.*x + 3456.*x2)*Hm1 + (7680.*x - 2816.*x2)*H0 + (-128. - 512.*x + 640.*x2)*H1 + (-256. - 512.*x)*H01 + (-2048. - 4096.*x - 2048.*x2)*Hm1m1 + (1280. + 2560.*x + 1024.*x2)*Hm10 + (8192.*x - 2560.*x2)*H00 + (-13568. + 14848.*x - 1536.*x2)*H10 + (-6144. - 6144.*x)*H010 + (-2048. + 4096.*x)*H0010 + (-2048. + 4096.*x)*H0m100 + (-6144. - 6144.*x)*Hm100 + (-3072.*x + 2048.*x*H0)*zeta3) + (5248. - 24704.*x + 2560.*x2 + (4096. - 8192.*x)*H0m1 + (12288. + 12288.*x)*Hm1)*zeta4 + (-5120./3. - 81920.*x/3. - 10240.*x2/3. + 20480.*x*H0)*zeta5 + (-2752./3. + 5504.*x/3.)*zeta6)
           + CA * nf3 * (6682./729. - 448./(729.*x) - 71974.*x/729. + 72316.*x2/729. + (2156./243. - 9796.*x/243. + 17722.*x2/729.)*H0 + (-590./27. - 1504./(729.*x) - 1072.*x/27. + 41098.*x2/729.)*H1 + (-1412./81. - 464.*x/27. - 9548.*x2/243.)*H01 + (-724./81. + 1448.*x/81. + 2080.*x2/81.)*H001 + (-256./27. + 512.*x/27.)*H0001 - 16.*x*H0m10/27. + (-608./243. - 160.*x/243. - 448.*x2/243.)*Hm10 + (-1108./243. - 3944.*x/81. - 13172.*x2/243.)*H00 + (-208./27. + 416./(243.*x) + 524.*x/27. - 3188.*x2/243.)*H10 + (1264./243. - 416./(243.*x) - 4484.*x/243. + 3316.*x2/243.)*H11 + (-320./81. + 448.*x/81. - 448.*x2/81.)*H101 + (-32./27. + 64.*x/27. - 64.*x2/27.)*H1001 + (-20./27. + 128.*x/27. + 416.*x2/81.)*H010 + (20./27. - 40.*x/9. - 416.*x2/81.)*H011 + (-64./27. + 128.*x/27.)*H0010 + (64./27. - 128.*x/27.)*H0011 + (-640./81. - 896.*x/81. - 896.*x2/81.)*Hm100 + (464./81. - 256.*x/9. + 800.*x2/27.)*H000 + (320./81. - 448.*x/81. + 448.*x2/81.)*H100 + (320./81. - 448.*x/81. + 448.*x2/81.)*H110 + (320./81. - 448.*x/81. + 448.*x2/81.)*H111 + (32./27. - 64.*x/27. + 64.*x2/27.)*H1101 + (32./27. - 64.*x/27. + 64.*x2/27.)*H1010 + (32./27. - 64.*x/27. + 64.*x2/27.)*H1011 + (-128./27. - 256.*x/27. - 256.*x2/27.)*Hm1000 + (-32./9. + 64.*x/27.)*H0000 + (32./9. - 64.*x/9. + 64.*x2/9.)*H1000 + (32./27. - 64.*x/27. + 64.*x2/27.)*H1100 + (-32./27. + 64.*x/27. - 64.*x2/27.)*H1110 + (-32./27. + 64.*x/27. - 64.*x2/27.)*H1111 + (1412./81. + 4016.*x/243. + 9548.*x2/243. + (724./81. - 1496.*x/81. - 2080.*x2/81.)*H0 + (320./81. - 448.*x/81. + 448.*x2/81.)*H1 + (256./27. - 512.*x/27.)*H00 + (32./27. - 64.*x/27. + 64.*x2/27.)*H10 + (-32./27. + 64.*x/27. - 64.*x2/27.)*H11)*zeta2 + (256./81. - 128./(27.*x) - 1352.*x/81. + 2144.*x2/81. + (-128./27. - 896.*x/27.)*H0 + (256./27. - 512.*x/27. + 512.*x2/27.)*H1)*zeta3 + (16./9. - 544.*x/27.)*zeta4)
           + CF * nf3 * (233108./729. + 4352./(729.*x) - 253016.*x/729. + 6568.*x2/729. + (67328./243. + 45632.*x/243. + 150800.*x2/729.)*H0 + (-52480./243. + 9088./(729.*x) + 10336.*x/243. + 120752.*x2/729.)*H1 + (-45280./243. - 40384.*x/243. + 17504.*x2/243.)*H01 + (-12128./81. - 8480.*x/81. - 5056.*x2/81.)*H001 + (-160./3. + 512.*x/9. + 1280.*x2/27.)*H0001 + (-320./9. + 640.*x/9.)*H00001 + (19784./81. + 2728.*x/81. + 11488.*x2/81.)*H00 + (-30464./243. - 2944./(243.*x) - 11072.*x/243. + 4832.*x2/27.)*H10 + (7424./243. + 128./(81.*x) - 32464.*x/243. + 25120.*x2/243.)*H11 + (32. - 256./(81.*x) - 160.*x/3. + 1984.*x2/81.)*H101 + (-352./3. - 1024.*x/9. - 2624.*x2/27.)*H010 + (544./81. - 4160.*x/81. - 896.*x2/27.)*H011 + (32./3. - 256.*x2/27.)*H0101 + (-1280./27. + 256.*x/27. + 1280.*x2/27.)*H0010 + (-128./27. - 512.*x/27. + 256.*x2/27.)*H0011 + (64./9. - 128.*x/9.)*H00101 + (-256./9. + 512.*x/9.)*H00010 + (7720./81. - 17216.*x/81. - 4096.*x2/27.)*H000 + (-2272./81. + 256./(81.*x) + 3488.*x/81. - 128.*x2/9.)*H100 + (32. - 256./(81.*x) - 160.*x/3. + 1984.*x2/81.)*H110 + (2272./81. - 256./(81.*x) - 3872.*x/81. + 512.*x2/27.)*H111 + (-32./3. + 256.*x2/27.)*H0100 + (32./3. - 256.*x2/27.)*H0110 + (320./27. - 64.*x/27. - 64.*x2/9.)*H0111 + (-64./9. + 128.*x/9.)*H00100 + (64./9. - 128.*x/9.)*H00110 + (64./9. - 128.*x/9.)*H00111 + (2224./27. - 5216.*x/27. + 320.*x2/9.)*H0000 + (32./9. - 64.*x/9. + 64.*x2/9.)*H1000 + (32./27. - 64.*x/27. + 64.*x2/27.)*H1111 + (7984./81. - 512./(27.*x) - 31136.*x/81. + 3904.*x2/81. + (640./27. - 320.*x/27. - 896.*x2/27.)*H0 + (-64./9. + 128.*x/9. - 128.*x2/9.)*H1 + (64./3. - 128.*x/3.)*H00)*zeta3 + zeta2*(45280./243. + 40384.*x/243. - 17504.*x2/243. + (12128./81. + 8480.*x/81. + 5056.*x2/81.)*H0 + (-32. + 256./(81.*x) + 160.*x/3. - 1984.*x2/81.)*H1 + (-32./3. + 256.*x2/27.)*H01 + (-64./9. + 128.*x/9.)*H001 + (160./3. - 512.*x/9. - 1280.*x2/27.)*H00 + (320./9. - 640.*x/9.)*H000 + (-64./9. + 128.*x/9.)*zeta3) + (-320./9. - 64.*x/3. + 128.*x2/3. + (-128./9. + 256.*x/9.)*H0)*zeta4 + (-64./9. + 128.*x/9.)*zeta5);
  }

  // //_________________________________________________________________________________
  // P3gq::P3gq(double const& rho):
  //   Expression(),
  //   _rho(rho)
  // {
  //   // Moments for the known exact small-x contribution (Vogt)
  //   const std::vector<double> N{-0.78602265 - _rho * 1.9999999999999991, 0.05776039 - _rho * 0.07407407407348075,
  //                               0.04868481 - _rho * 0.016000000001040217, 0.04071129 - _rho * 0.0058309037900882415};

  //   // Matrix
  //   const std::vector<std::vector<double>>  inv_A
  //   {
  //     {-15.48054909, -39.22467343, 13.63767859, 3.69946174},
  //     {442.68554891, 1038.70260338, -415.55730182,-113.79603728},
  //     {-1263.91174116,  -2938.1594667, 1302.32965951,362.67726047},
  //     {874.63704072, 2025.64293423,-958.33374045, -272.56485302}
  //   };

  //   // Matrix multiplication of inv_A and N
  //   _C.resize(N.size(), 0.);
  //   for (int i = 0; i < (int) N.size(); i++)
  //     for (int j = 0; j < (int) N.size(); j++)
  //       _C[i] += inv_A[j][i] * N[j];
  // }
  // double P3gq::Regular(double const& x) const
  // {
  //   const double dl  = log(x);
  //   const double dl2 = dl * dl;
  //   const double dl3 = dl * dl2;
  //   const double dlm = log(1 - x);
  //   return ( - _C[0] * dl / x + _C[1] * dl3 + _C[2] * x + _C[3] * dlm + _rho * dl2 / x
  //            - pow(CA, 3) * CF * zeta3 * dl3 / x / 3 / pow(M_PI, 4) ) * pow(FourPi, 4);
  // }

  //_________________________________________________________________________________
  aP3gq::aP3gq(int const& nf, int const& imod):
    Expression(),
    _nf(nf),
    _imod(imod)
  {
  }
  double aP3gq::Regular(double const& y) const
  {
    const int nf      = _nf;
    const int nf2     = _nf * _nf;
    const double ym   = 1 / y;
    const double y1   = 1 - y;
    const double dl   = log(y);
    const double dl2  = dl * dl;
    const double dl3  = dl * dl2;
    const double dl4  = dl * dl3;
    const double dl5  = dl * dl4;
    const double dl6  = dl * dl5;
    const double dl1  = log(1 - y);
    const double dl12 = dl1 * dl1;
    const double dl13 = dl1 * dl12;
    const double dl14 = dl1 * dl13;
    const double dl15 = dl1 * dl14;

// Known large-x coefficients
    const double x1l5cff = 1.3443073e+1 - 5.4869684e-1 * nf;
    const double x1l4cff = 3.7539831e+2 - 3.4494742e+1 * nf + 8.7791495e-1 * nf2;
    const double y1l5cff = 2.2222222e+1 - 5.4869684e-1 * nf;
    const double y1l4cff = 6.6242163e+2 - 4.7992684e+1 * nf + 8.7791495e-1 * nf2;

// x^-1 small-x coeffs, casimir scaled from p_gg (approx. for bfkl1)
    const double bfkl0 =   - 8.3086173e+3 / 2.25;
    const double bfkl1 = ( - 1.0691199e+5 - nf * 9.9638304e+2 ) / 2.25;

// Small-x double-logs with x^0
    const double x0l6cff =   5.2235940e+1 - 7.3744856e+0 * nf;
    const double x0l5cff = - 2.9221399e+2 + 1.8436214e+0 * nf;
    const double x0l4cff =   7.3106077e+3 - 3.7887135e+2 * nf - 3.2438957e+1 * nf2;

// The resulting part of the function
    const double p3gq01 =
      + bfkl0 * ym * dl3
      + bfkl1 * ym * dl2
      + x0l6cff * dl6
      + x0l5cff * dl5
      + x0l4cff * dl4
      + x1l4cff * dl14
      + x1l5cff * dl15
      + y1l4cff * y1 * dl14
      + y1l5cff * y1 * dl15;

// The selected approximations for nf = 3,...,6
    double p3gqapp1 = 0;
    double p3gqapp2 = 0;
    if (nf == 3)
      {
        p3gqapp1 = p3gq01
                   + 3.5 * bfkl1 * ym * dl
                   - 27891. * ym * y1
                   - 309124.
                   + 1056866. * y * (2.-y)
                   - 124735. * dl
                   - 16246. * dl2
                   + 131175. * dl3
                   + 4970.1 * dl13
                   + 60041. * dl12
                   + 343181. * dl1
                   - 958330. * dl * dl1;
        p3gqapp2 = p3gq01
                   + 7. * bfkl1 * ym * dl
                   - 1139334. * ym * y1
                   + 143008.
                   - 290390. * y * (2.-y)
                   - 659492. * dl
                   + 303685. * dl2
                   - 81867. * dl3
                   + 1811.8 * dl13
                   -  465.9 * dl12
                   - 51206. * dl1
                   + 274249. * dl * dl1;
      }
    else if (nf == 4)
      {
        p3gqapp1 = p3gq01
                   + 3.5 * bfkl1 * ym * dl
                   - 8302.8 * ym * y1
                   - 347706.
                   + 1105306. * y * (2.-y)
                   - 127650. * dl
                   - 29728. * dl2
                   + 137537. * dl3
                   + 4658.1 * dl13
                   + 59205. * dl12
                   + 345513. * dl1
                   - 995120. * dl * dl1;
        p3gqapp2 = p3gq01
                   + 7. * bfkl1 * ym * dl
                   - 1129822. * ym * y1
                   + 108527.
                   - 254166. * y * (2.-y)
                   - 667254. * dl
                   + 293099. * dl2
                   - 77437. * dl3
                   + 1471.3 * dl13
                   - 1850.3 * dl12
                   - 52451. * dl1
                   + 248634. * dl * dl1;
      }
    else if (nf == 5)
      {
        p3gqapp1 = p3gq01
                   + 3.5 * bfkl1 * ym * dl
                   + 14035. * ym * y1
                   - 384003.
                   + 1152711. * y * (2.-y)
                   - 126346. * dl
                   - 42967. * dl2
                   + 144270. * dl3
                   + 4385.5 * dl13
                   + 58688. * dl12
                   + 348988. * dl1
                   - 1031165. * dl * dl1;
        p3gqapp2  = p3gq01
                    + 7. * bfkl1 * ym * dl
                    - 1117561. * ym * y1
                    + 76329.
                    - 218973. * y * (2.-y)
                    - 670799. * dl
                    + 282763. * dl2
                    - 72633. * dl3
                    + 1170.0 * dl13
                    - 2915.5 * dl12
                    - 52548. * dl1
                    + 223771. * dl * dl1;
      }
    else if (nf == 6)
      {
        p3gqapp1 = p3gq01
                   + 3.5 * bfkl1 * ym * dl
                   + 39203. * ym * y1
                   - 417914.
                   + 1199042. * y * (2.-y)
                   - 120750. * dl
                   - 55941. * dl2
                   + 151383. * dl3
                   + 4149.2 * dl13
                   + 58466. * dl12
                   + 353589. * dl1
                   - 1066510. * dl * dl1;
        p3gqapp2  = p3gq01
                    + 7. * bfkl1 * ym * dl
                    - 1102470. * ym * y1
                    + 46517.
                    - 184858. * y * (2.-y)
                    - 670056. * dl
                    + 272689. * dl2
                    - 67453. * dl3
                    + 905.0 * dl13
                    - 3686.2 * dl12
                    - 51523. * dl1
                    + 199594. * dl * dl1;
      }
    else
      throw std::runtime_error(error("aP3gq::Regular", "nf out of range."));

// We return one of the two error-band representatives or their average
    if (_imod == 1)
      return p3gqapp1;
    else if (_imod == 2)
      return p3gqapp2;
    else
      return 0.5 * ( p3gqapp1 + p3gqapp2 );
  }

  //_________________________________________________________________________________
  pP3gq::pP3gq(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double pP3gq::Regular(double const& x) const
  {
    const double nf2      = _nf * _nf;
    const double nf3      = _nf * nf2;
    const double d4FAonNC = 5. / 2.;
    const double d4FFonNC = 5. / 36.;
    const double zeta32   = zeta3 * zeta3;
    const double x2       = x * x;
    const double x3       = x * x2;
    const double x4       = x * x3;
    const double x5       = x * x4;
    const double x6       = x * x5;
    const double x7       = x * x6;
    const double x8       = x * x7;
    const double omx      = 1 - x;
    const double omx2     = omx * omx;
    const double omx3     = omx * omx2;
    const double dl       = log(x);
    const double dl2      = dl * dl;
    const double dl3      = dl * dl2;
    const double dl4      = dl * dl3;
    const double dl5      = dl * dl4;
    const double dl6      = dl * dl5;
    const double dlm      = log(omx);
    const double dlm2     = dlm * dlm;
    const double dlm3     = dlm * dlm2;
    const double dlm4     = dlm * dlm3;
    const double dlm5     = dlm * dlm4;

    // The numerical coefficients parameterise the remainder after
    // subtracting the exact small- and large-x contributions up to
    // next-to-leading power, also included below.
    return CA * CA * CA * CF * (-4521.688560839 - 22753.859343057*x4 + 3938.632706876*x5 - 863.709058943*x6 + 125.51346928*x7 - 0.823734938*x8 + omx3*(-18426.979044618*dlm + 3736.646756113*dlm2) + omx2*(-23733.437983282*dlm - 4331.197783428*dlm2 - 417.095819116*dlm3) + omx*(2132.803488954*dlm + 1168.598449143*dlm2 + 428.043662886*dlm3 + 45.106179944*dlm4 + 2.590305406*dlm5) + x3*(87429.082803248 - 37916.173818877*dl + 17097.445827662*dl2) + x2*(-20191.068293177 - 58391.692964805*dl - 9428.639559322*dl2 - 1139.62011037*dl3) + x*(-53371.671151877 + 3017.780123878*dl - 2219.623933984*dl2 + 30.810759914*dl3 + 74.404402381*dl4 - 15.937499479*dl5 + 2.932263471*dl6) + 70./27.*dlm5 + (3280./81. + 16.*zeta2/9.)*dlm4 + (86692./243. - 560.*zeta2/27. - 8.*zeta3)*dlm3 + (108394./81. - 1084.*zeta2/9. + 592.*zeta3/9. + 26.*zeta4/3.)*dlm2 + (740732./243. - 52616.*zeta2/81. + 19540.*zeta3/27. + 32.*zeta2*zeta3 + 3386.*zeta4/9. - 1528.*zeta5/3.)*dlm + 304711./81. - 7402.*zeta2/27. + 147388.*zeta3/81. - 1700.*zeta2*zeta3/9. + 380.*zeta32/3. + 11738.*zeta4/9. - 5192.*zeta5/3. - 2377.*zeta6/6. + 5574808./243. - 537735011./(4374.*x) - 341636.*dl/27. - 538726.*dl/(27.*x) + 1034062.*dl2/243. - 77120.*dl2/(81.*x) - 147880.*dl3/243. + 7742.*dl4/81. - 104.*dl5/9. + 16.*dl6/9. + (-636028./81. + 347116./(27.*x) + 51968.*dl/27. - 880.*dl/x - 14840.*dl2/9. - 1984.*dl2/(3.*x) + 4352.*dl3/9. - 256.*dl3/(3.*x))*zeta3 + (9808./3. + 304./x)*zeta32 + zeta2*(1595824./243. + 5962156./(243.*x) - 273964.*dl/81. + 280880.*dl/(81.*x) + 7300.*dl2/27. + 2144.*dl2/(9.*x) - 17744.*dl3/27. + 364.*dl4/9. + (-22048./9. - 18896./(9.*x) + 11680.*dl/3. + 1792.*dl/(3.*x))*zeta3) + (-115724./27. + 427948./(27.*x) - 29336.*dl/3. + 28640.*dl/(9.*x) + 5024.*dl2/3. + 80.*dl2/x)*zeta4 + (-9152./3. + 174512./(9.*x) + 21424.*dl/3. + 9440.*dl/(3.*x))*zeta5 + (134713./9. + 11968./x)*zeta6)
           + CA * CA * CF * CF * (4105.939944667 - 48119.537205783*x4 + 9316.933177689*x5 - 2955.886290581*x6 + 720.266344414*x7 - 124.521691784*x8 + omx3*(14891.800382138*dlm + 2397.482695878*dlm2) + omx2*(29660.619209774*dlm + 5962.67551911*dlm2 + 1256.474890863*dlm3) + omx*(2258.522829006*dlm + 95.274979078*dlm2 - 498.572606836*dlm3 - 58.536529281*dlm4 - 6.505518261*dlm5) + x3*(217810.110040222 - 34898.361462839*dl + 25560.397372365*dl2) + x2*(-205443.474791395 - 75853.410747414*dl - 13145.32271088*dl2 - 1652.783305727*dl3) + x*(41223.205916366 - 21446.593582106*dl + 2206.329792194*dl2 - 164.411200059*dl3 - 87.086746192*dl4 + 17.339395904*dl5 + 1.391185467*dl6) - 224./27.*dlm5 + (-4649./54. - 40.*zeta2/3.)*dlm4 + (-156592./243. - 872.*zeta2/27. + 320.*zeta3/3.)*dlm3 + (-340801./243. - 14480.*zeta2/27. + 5344.*zeta3/9. + 272.*zeta4/3.)*dlm2 + (-522548./243. - 114742.*zeta2/81. + 15872.*zeta3/9. - 976.*zeta2*zeta3/3. - 352.*zeta4/9. + 3224.*zeta5/3.)*dlm - 848095./324. - 1875335.*zeta2/486. + 78601.*zeta3/81. + 2720.*zeta2*zeta3/9. - 620.*zeta32/3. + 2309.*zeta4/9. + 29728.*zeta5/9. - 5471.*zeta6/18. - 2593603./243. + 1410323./(243.*x) + 451810.*dl/243. + 2210.*dl/(3.*x) - 281747.*dl2/243. + 24544.*dl3/243. + 3938.*dl4/81. + 32.*dl5/3. - 8.*dl6/9. + (239552./81. + 227572./(27.*x) + 43204.*dl/27. + 2688.*dl/x + 1676.*dl2 + 32.*dl3/9.)*zeta3 + (-1344. - 5632./(3.*x))*zeta32 + zeta2*(-120172./27. - 956876./(243.*x) - 160936.*dl/27. - 352.*dl/x + 14548.*dl2/27. + 13384.*dl3/27. + 136.*dl4/9. + (-704./9. + 37408./(9.*x) - 544.*dl + 2048.*dl/(3.*x))*zeta3) + (-62353./9. - 326758./(27.*x) + 54538.*dl/9. - 1472.*dl/x + 4792.*dl2/3.)*zeta4 + (-3592./9. + 39848./(9.*x) - 984.*dl - 9728.*dl/(3.*x))*zeta5 + (25570./3. - 21268./(3.*x))*zeta6)
           + CA * CF * CF * CF * (-861.583216459 + 106529.294138237*x4 - 24697.463437776*x5 + 8741.398245443*x6 - 2315.851664194*x7 + 391.599724432*x8 + omx3*(43712.414217852*dlm - 18498.967829073*dlm2) + omx2*(44066.81854092*dlm + 9149.400419629*dlm2 - 201.889569775*dlm3) + omx*(-3692.74793409*dlm - 1155.574905392*dlm2 - 27.290418225*dlm3 - 16.34239248*dlm4 + 5.246971801*dlm5) + x3*(-165129.318646403 + 13270.753275474*dl - 37917.182195102*dl2) + x2*(-23726.326475171 + 92701.071123403*dl + 16798.498897043*dl2 + 1650.869261311*dl3) + x*(79866.394884262 + 22261.643895253*dl - 8334.802873219*dl2 - 1179.629823966*dl3 - 104.157762635*dl4 - 4.635412399*dl5 - 0.073152573*dl6) + 238./27.*dlm5 + (4058./81. + 64.*zeta2/3.)*dlm4 + (22942./81. + 3040.*zeta2/27. - 568.*zeta3/3.)*dlm3 + (6091./243. + 2684.*zeta2/3. - 10880.*zeta3/9. + 26.*zeta4/3.)*dlm2 + (-19750./81. + 173722.*zeta2/81. - 65876.*zeta3/27. + 656.*zeta2*zeta3/3. + 4010.*zeta4/9. - 5824.*zeta5/3.)*dlm + 181757./216. + 1847821.*zeta2/486. - 17851.*zeta3/81. - 708.*zeta2*zeta3 - 24.*zeta32 + 33293.*zeta4/27. - 47732.*zeta5/9. - 3271.*zeta6/9. + 2755115./972. - 1115101./(162.*x) - 60529.*dl/81. - 1868.*dl/(3.*x) - 202903.*dl2/243. - 4067.*dl3/81. - 8633.*dl4/162. - 70.*dl5/9. + 4.*dl6/9. + (-368540./81. - 746152./(81.*x) - 59852.*dl/27. - 2368.*dl/x - 12692.*dl2/9. - 976.*dl3/3.)*zeta3 + (504. + 3808./(3.*x))*zeta32 + zeta2*(535916./243. + 153836./(27.*x) + 360976.*dl/81. + 416.*dl/x + 184.*dl2/3. - 3536.*dl3/9. - 560.*dl4/9. + (75472./9. - 66112./(9.*x) - 2080.*dl/3. - 768.*dl/x)*zeta3) + (27209./27. + 670532./(27.*x) - 11722.*dl/9. + 1568.*dl/x - 7684.*dl2/3.)*zeta4 + (28180./9. - 105200./(9.*x) + 3592.*dl/3. + 2560.*dl/x)*zeta5 + (-29614./9. + 74540./(9.*x))*zeta6)
           + CF * CF * CF * CF * (215.493624388 - 75270.499286709*x4 + 18553.105741322*x5 - 6393.350685301*x6 + 1685.204518024*x7 - 271.178200621*x8 + omx3*(-31199.070082253*dlm + 10064.875911052*dlm2) + omx2*(-37424.73642282*dlm - 8446.4585332*dlm2 - 421.856759142*dlm3) + omx*(839.965309356*dlm + 115.281940229*dlm2 + 105.425506564*dlm3 + 29.891633441*dlm4 - 1.329880513*dlm5) + x3*(112205.420534561 - 7970.521619781*dl + 26426.359176468*dl2) + x2*(25456.444623071 - 69622.17530457*dl - 13691.583291727*dl2 - 1319.628919261*dl3) + x*(-68072.278538444 - 9914.405370971*dl + 6544.636394849*dl2 + 831.682553934*dl3 + 32.207954839*dl4 - 6.301236441*dl5 - 0.496705343*dl6) - 28./9.*dlm5 + (-9./2. - 88.*zeta2/9.)*dlm4 + (14./3. - 536.*zeta2/9. + 272.*zeta3/3.)*dlm3 + (242./3. - 248.*zeta2 + 1648.*zeta3/3. - 108.*zeta4)*dlm2 + (146./3. - 1400.*zeta2/3. - 32.*zeta3/3. + 224.*zeta2*zeta3/3. - 1652.*zeta4/3. + 1376.*zeta5)*dlm - 10433./24. - 748.*zeta2 - 5768.*zeta3/3. + 520.*zeta2*zeta3 + 96.*zeta32 - 1550.*zeta4 + 10456.*zeta5/3. + 5816.*zeta6/9. + 5047./12. + 3458./(3.*x) - 51.*dl + 893.*dl2/3. + 107.*dl3/9. - 25.*dl4/18. + 8.*dl5/3. - 2.*dl6/9. + (14392./3. + 2016./x + 3576.*dl + 1648.*dl2/3. + 1712.*dl3/9.)*zeta3 + (-3904./3. - 64./(3.*x))*zeta32 + zeta2*(11812./3. - 3496./(3.*x) + 6760.*dl/3. + 4192.*dl2/3. + 800.*dl3/3. + 208.*dl4/3. + (-6368. + 3200./x - 1216.*dl)*zeta3) + (19078./3. - 36880./(3.*x) - 1976.*dl/3. + 1468.*dl2/3.)*zeta4 + (-6904./3. + 9536./x - 10064.*dl/3.)*zeta5 + (-84970./9. - 50696./(9.*x))*zeta6)
           + d4FAonNC * (241.508821772 - 530917.631665711*x4 + 57970.392830921*x5 - 12883.034345296*x6 + 2615.751323482*x7 - 327.582129499*x8 + omx*(2.877526792*dlm + 0.225863698*dlm2 + 0.006040571*dlm3) + omx2*(1156.574798628*dlm + 1127.571318141*dlm2 + 35.248792289*dlm3) + omx3*(9528.58955886*dlm + 377.423772678*dlm2 + 543.285441125*dlm3) + x2*(-2571240.438048633 - 985794.731661128*dl - 160513.262485942*dl2 - 12753.649704208*dl3 - 428.813192907*dl4) + x*(13783.504150066 + 6977.802939916*dl - 2486.026145533*dl2 + 947.711445682*dl3 - 73.620321762*dl4) + x3*(3042608.458417801 - 1115721.816096063*dl + 632550.173778708*dl2 - 29720.878220927*dl3 + 14549.16994801*dl4) - 64. - 160.*zeta2 - 224.*zeta3/3. - 192.*zeta32 + 16.*zeta4 + 2720.*zeta5/3. - 496.*zeta6 + 64. + 576./x + (10432./3. - 4672./(3.*x))*zeta3 + (-960. + 128./x)*zeta32 + zeta2*(-5248. - 192./x + 11520.*dl - 1536.*dl2 + 448.*dl3 + 32.*dl4 + (-17280. + 7552./x + 3072.*dl/x)*zeta3) + (25952. + 5296./x - 11520.*dl)*zeta4 + (-5920./3. + 12352./(3.*x))*zeta5 + (-27832./3. - 1984./x)*zeta6)
           + CA * CA * CF * _nf * (2306.811950895 - 197.927015292*x4 + 111.044358676*x5 + 113.173539431*x6 - 46.451399529*x7 + 13.388646909*x8 + omx3*(9054.946069644*dlm - 2894.472663227*dlm2) + omx2*(10136.57952016*dlm + 1971.676464974*dlm2 + 95.671574832*dlm3) + omx*(-1081.812891485*dlm - 506.185313496*dlm2 - 104.427607235*dlm3 - 9.359430812*dlm4 - 0.148521998*dlm5) + x3*(29722.149288934 - 4714.616185397*dl + 1918.869859682*dl2) + x2*(-46057.384954765 - 6665.781942388*dl - 1049.499399448*dl2 - 146.004617379*dl3) + x*(13432.256126498 + 319.427073549*dl - 1080.346075737*dl2 + 167.580209812*dl3 - 45.609348941*dl4 - 0.692413918*dl5 + 0.044307483*dl6) - 4./27.*dlm5 - 256./27.*dlm4 + (-26792./243. - 64.*zeta2/27.)*dlm3 + (-139916./243. + 560.*zeta2/27. - 16.*zeta3/9.)*dlm2 - 30253./27. + 26228.*zeta2/243. - 45428.*zeta3/27. - 64.*zeta2*zeta3/9. + 5054.*zeta4/27. + 1360.*zeta5/3. + (-336062./243. + 3056.*zeta2/27. - 8192.*zeta3/27. + 556.*zeta4/9.)*dlm + 1690018./243. - 4898651./(243.*x) - 1060636.*dl/243. - 2737600.*dl/(729.*x) + 36424.*dl2/27. - 14768.*dl2/(81.*x) - 77080.*dl3/243. + 4336.*dl4/81. - 16.*dl5/9. + (-7664./81. + 258248./(81.*x) + 71200.*dl/27. + 4352.*dl/(9.*x) - 5872.*dl2/9.)*zeta3 - 296.*zeta32/3. + zeta2*(75020./81. + 949468./(243.*x) - 6176.*dl/3. + 62192.*dl/(81.*x) + 19424.*dl2/27. + 416.*dl2/(9.*x) + 344.*dl3/27. + 4.*dl4 + (-1328./9. + 1408./(9.*x) + 1504.*dl/3.)*zeta3) + (11392./27. + 68704./(27.*x) - 596.*dl + 3200.*dl/(9.*x) - 92.*dl2)*zeta4 + (-6512./3. + 1312./(3.*x) + 224.*dl/3.)*zeta5 + 7514.*zeta6/9.)
           + CA * CF * CF * _nf * (-1759.824387684 - 84.141065018*x4 - 155.375903349*x5 - 18.146933415*x6 + 10.938860482*x7 - 3.993504832*x8 + omx3*(-16256.80863425*dlm + 3481.945011831*dlm2) + omx2*(-20188.428644955*dlm - 4918.454064173*dlm2 - 361.714721875*dlm3) + omx*(340.228446526*dlm + 34.118856881*dlm2 + 60.909652161*dlm3 + 14.176262915*dlm4 + 0.296868452*dlm5) + x3*(-40463.63864774 + 1730.735084439*dl - 832.06884828*dl2) + x2*(74886.457768857 + 2939.978908905*dl + 577.539647347*dl2 + 93.731509693*dl3) + x*(-36615.767264403 + 1379.532414628*dl + 1772.025544601*dl2 - 492.34194583*dl3 + 9.59078483*dl4 + 1.042001694*dl5 - 1.155493237*dl6) + 8./27.*dlm5 + 1553./81.*dlm4 + (36830./243. + 512.*zeta2/27.)*dlm3 + (36965./81. + 3584.*zeta2/27. - 1120.*zeta3/9.)*dlm2 - 35183./81. + 189517.*zeta2/243. + 25430.*zeta3/27. + 2128.*zeta2*zeta3/9. - 13264.*zeta4/27. - 1360.*zeta5/9. + (86021./243. + 47516.*zeta2/81. - 3760.*zeta3/27. - 1916.*zeta4/9.)*dlm - 644021./81. + 8641300./(243.*x) + 2484848.*dl/243. + 4434728.*dl/(729.*x) - 466888.*dl2/243. + 78112.*dl2/(243.*x) + 184312.*dl3/243. - 1634.*dl4/9. + 16.*dl5/3. - 16.*dl6/9. + (88240./81. - 558736./(81.*x) - 141400.*dl/27. - 3200.*dl/(3.*x) + 808.*dl2 - 2176.*dl3/9.)*zeta3 - 176.*zeta32/3. + zeta2*(-577432./243. - 1648064./(243.*x) + 158360.*dl/27. - 29120.*dl/(27.*x) - 8752.*dl2/9. - 832.*dl2/(9.*x) + 1504.*dl3/9. - 328.*dl4/9. + (-32./9. + 1792./(9.*x) - 1792.*dl/3.)*zeta3) + (133714./27. - 2168./x + 1828.*dl - 5888.*dl/(9.*x) - 568.*dl2/3.)*zeta4 + (-2144./3. - 26176./(9.*x) - 2528.*dl)*zeta5 - 8120.*zeta6/9.)
           + CF * CF * CF * _nf * (313.798931245 - 3006.473813742*x4 + 645.536576247*x5 - 191.859880951*x6 + 45.270151391*x7 - 6.902656233*x8 + omx3*(5748.449719796*dlm - 725.178327306*dlm2) + omx2*(7902.335723204*dlm + 2396.142228759*dlm2 + 221.338489379*dlm3) + omx*(-84.772744808*dlm + 265.602833443*dlm2 + 33.399362101*dlm3 - 4.824083769*dlm4 - 0.148457366*dlm5) + x3*(27204.928963473 - 2633.796887383*dl + 1686.354446112*dl2) + x2*(-39106.296847144 - 5558.058747941*dl - 1769.222688449*dl2 - 139.34150571*dl3) + x*(23117.969181359 - 1532.977328141*dl + 130.578910236*dl2 + 466.895040557*dl3 + 76.95922497*dl4 - 2.757589034*dl5 - 0.444471308*dl6) - 4./27.*dlm5 - 785./81.*dlm4 + (-3418./81. - 448.*zeta2/27.)*dlm3 + (10049./243. - 400.*zeta2/3. + 1136.*zeta3/9.)*dlm2 + 42005./108. - 61916.*zeta2/243. + 29800.*zeta3/81. - 608.*zeta2*zeta3/3. - 2408.*zeta4/27. - 1984.*zeta5/9. + (23179./81. - 24184.*zeta2/81. + 10400.*zeta3/27. - 728.*zeta4/9.)*dlm - 474535./486. - 423688./(243.*x) - 193406.*dl/81. - 3712.*dl/(27.*x) + 151582.*dl2/243. - 17242.*dl3/81. + 7747.*dl4/81. - 20.*dl5/9. + 8.*dl6/9. + (-43576./81. + 174880./(81.*x) - 20032.*dl/27. + 1408.*dl/(9.*x) - 112.*dl2/9. + 64.*dl3/9.)*zeta3 + 320.*zeta32/3. + zeta2*(-654872./243. + 68704./(243.*x) - 318304.*dl/81. + 896.*dl/(9.*x) - 1240.*dl2 - 144.*dl3 - 272.*dl4/9. + (2816./9. + 1280./(9.*x) + 384.*dl)*zeta3) + (-136004./27. - 74000./(27.*x) + 16.*dl/9. - 1408.*dl/(9.*x) - 416.*dl2/3.)*zeta4 + (27776./9. + 896./(3.*x) + 3520.*dl/3.)*zeta5 - 3736.*zeta6/9.)
           + d4FFonNC * _nf * (85.593295605 + 1577.244825006*x4 - 165.820442485*x5 - 2.23017223*x6 + 11.151201892*x7 - 2.707716219*x8 + omx2*(-26.73499468*dlm + 1.798675484*dlm2) + omx*(-0.257926289*dlm - 0.026597108*dlm2 - 0.000937994*dlm3) + x3*(-5821.642613309 + 1195.486697245*dl - 1160.700597344*dl2) + x2*(3984.799385537 + 2195.410989982*dl + 406.317665536*dl2 + 36.77495128*dl3) + x*(-287.282063396 + 470.327501189*dl - 189.621342591*dl2 + 0.127511019*dl3 + 0.002616201*dl4) + 128. + 320.*zeta2 + 448.*zeta3/3. - 32.*zeta4 - 2560.*zeta5/3. - 128. - 1152./x + (2816. + 384./x)*zeta2 + (-128./3. + 5888./(3.*x))*zeta3 - 256.*zeta32 + (-5248. - 512./x)*zeta4 + (5120./3. - 5120./(3.*x))*zeta5 + 2752.*zeta6/3.)
           + CA * CF * nf2 * (-171.307879156 - 280.627550969*x4 + 25.017958229*x5 - 14.392828394*x6 + 3.724891383*x7 - 1.005120456*x8 + omx3*(-529.967560707*dlm + 242.935278257*dlm2) + omx2*(-468.883558844*dlm - 18.989519605*dlm2 + 11.551041199*dlm3) + omx*(29.064606567*dlm + 41.146378005*dlm2 + 10.349392143*dlm3 + 0.395292646*dlm4) + x3*(-191.017431001 - 68.484926706*dl + 75.809143015*dl2) + x2*(1474.705392825 - 302.69862851*dl - 23.484933518*dl2 - 3.441986866*dl3) + x*(-621.011307733 - 176.064326641*dl + 97.157229267*dl2 - 0.207352511*dl3 - 0.150118021*dl4 - 3.0986e-05*dl5) + 32./81.*dlm4 + 2656./243.*dlm3 + 5561./81. - 2048.*zeta2/243. + 12800.*zeta3/81. - 1832.*zeta4/27. + 133714./243. - 384878./(2187.*x) - 106316.*dl/243. - 78080.*dl/(729.*x) + 32732.*dl2/243. - 2848.*dl3/243. + 8.*dl4/27. + (-16396./243. - 1640./(243.*x) + 12184.*dl/81. + 3392.*dl/(81.*x) - 32.*dl2/3.)*zeta2 + (-15488./27. + 1664./(27.*x) - 128.*dl/3. - 128.*dl/(3.*x))*zeta3 + (5296./27. - 608./(9.*x))*zeta4 + (18536./243. + 16.*zeta2/27.)*dlm2 + (12866./81. - 160.*zeta2/81. + 880.*zeta3/27.)*dlm)
           + CF * CF * nf2 * (45.535232055 + 92.652508816*x4 - 0.492080863*x5 + 3.403888652*x6 - 0.903788411*x7 + 0.328986056*x8 + omx3*(540.73625866*dlm - 166.761119685*dlm2) + omx2*(610.272207246*dlm + 83.765899276*dlm2 - 3.94193111*dlm3) + omx*(45.660386012*dlm + 8.28656047*dlm2 - 4.568700297*dlm3 - 0.395232035*dlm4) + x3*(886.926152912 + 4.695211661*dl - 9.794396804*dl2) + x2*(-2108.245848389 + 147.993160329*dl - 72.563307248*dl2 + 5.384258798*dl3) + x*(1996.316495145 + 180.858757776*dl - 267.278745732*dl2 + 23.149768949*dl3 + 11.975753339*dl4 + 7.085e-06*dl5) - 32./81.*dlm4 - 2404./243.*dlm3 + 1979./27. - 232.*zeta2/9. - 9472.*zeta3/81. + 1600.*zeta4/27. + (-8870./243. - 32.*zeta2/3.)*dlm2 - 565226./243. + 1475572./(2187.*x) + 24640.*dl/27. + 168448.*dl/(729.*x) - 7376.*dl2/9. + 4120.*dl3/243. - 1532.*dl4/81. + zeta2*(78640./243. + 128./(3.*x) - 21616.*dl/27. - 6784.*dl/(81.*x) - 112.*dl2/27. - 832.*dl3/27. - 128.*zeta3/9.) + (11296./27. - 1856./(81.*x) - 256.*dl/9. + 512.*dl/(9.*x) - 64.*dl2/3.)*zeta3 + (-9832./27. + 2368./(27.*x) - 256.*dl/9.)*zeta4 - 128.*zeta5/9. + (1870./81. - 4144.*zeta2/81. - 320.*zeta3/27.)*dlm)
           + CF * nf3 * (-5.698640133 - 1.485139782*x3 + 3.911117171*x4 - 4.154879275*x5 + 4.212406284*x6 - 2.451782308*x7 + 0.722671515*x8 + omx2*(11.725309316*dlm - 1.848172603*dlm2) + omx*(6.045374338*dlm - 0.656742991*dlm2 - 0.390367414*dlm3) + x2*(-10.276890526 + 0.832898369*dl + 0.3073583*dl2) + x*(16.801383969 - 0.11451866*dl - 0.013071766*dl2 - 0.000511236*dl3) + 128.*zeta3/27. - 128./(81.*x) + (-256./27. + 256./(27.*x))*zeta3 - 32./81.*dlm3 - 256./81.*dlm2 - 256./81.*dlm);
  }

  //_________________________________________________________________________________
  P3gq::P3gq(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double P3gq::Regular(double const& x) const
  {
    // Harmonic polylogarithms up to weight 6
    double wx = x;
    int nw = 6;
    int n1 = -1;
    int n2 = 1;
    double Hr1[3], Hr2[9], Hr3[27], Hr4[81], Hr5[243], Hr6[729];
    apf_hplog6_(&wx, &nw, Hr1, Hr2, Hr3, Hr4, Hr5, Hr6, &n1, &n2);

    // weight 1
    const double Hm1 = Hr1[0];
    const double H0  = Hr1[1];
    const double H1  = Hr1[2];

    // weight 2
    const double Hm1m1 = Hr2[0];
    const double H0m1  = Hr2[1];
    const double Hm10  = Hr2[3];
    const double H00   = Hr2[4];
    const double H10   = Hr2[5];
    const double H01   = Hr2[7];
    const double H11   = Hr2[8];

    // weight 3
    const double Hm1m1m1 = Hr3[0];
    const double H0m1m1  = Hr3[1];
    const double Hm10m1  = Hr3[3];
    const double H00m1   = Hr3[4];
    const double H10m1   = Hr3[5];
    const double Hm1m10  = Hr3[9];
    const double H0m10   = Hr3[10];
    const double Hm100   = Hr3[12];
    const double H000    = Hr3[13];
    const double H100    = Hr3[14];
    const double H010    = Hr3[16];
    const double H110    = Hr3[17];
    const double Hm101   = Hr3[21];
    const double H001    = Hr3[22];
    const double H101    = Hr3[23];
    const double H011    = Hr3[25];
    const double H111    = Hr3[26];

    // weight 4
    const double Hm1m1m1m1 = Hr4[0];
    const double H0m1m1m1  = Hr4[1];
    const double Hm10m1m1  = Hr4[3];
    const double H00m1m1   = Hr4[4];
    const double H10m1m1   = Hr4[5];
    const double Hm1m10m1  = Hr4[9];
    const double H0m10m1   = Hr4[10];
    const double Hm100m1   = Hr4[12];
    const double H000m1    = Hr4[13];
    const double H100m1    = Hr4[14];
    const double H010m1    = Hr4[16];
    const double H110m1    = Hr4[17];
    const double Hm1m1m10  = Hr4[27];
    const double H0m1m10   = Hr4[28];
    const double Hm10m10   = Hr4[30];
    const double H00m10    = Hr4[31];
    const double H10m10    = Hr4[32];
    const double Hm1m100   = Hr4[36];
    const double H0m100    = Hr4[37];
    const double Hm1000    = Hr4[39];
    const double H0000     = Hr4[40];
    const double H1000     = Hr4[41];
    const double H0100     = Hr4[43];
    const double H1100     = Hr4[44];
    const double Hm1010    = Hr4[48];
    const double H0010     = Hr4[49];
    const double H1010     = Hr4[50];
    const double H0110     = Hr4[52];
    const double H1110     = Hr4[53];
    const double Hm1m101   = Hr4[63];
    const double H0m101    = Hr4[64];
    const double Hm1001    = Hr4[66];
    const double H0001     = Hr4[67];
    const double H1001     = Hr4[68];
    const double H0101     = Hr4[70];
    const double H1101     = Hr4[71];
    const double Hm1011    = Hr4[75];
    const double H0011     = Hr4[76];
    const double H1011     = Hr4[77];
    const double H0111     = Hr4[79];
    const double H1111     = Hr4[80];

    // weight 5
    const double Hm1m1m1m10 = Hr5[81];
    const double H0m1m1m10  = Hr5[82];
    const double Hm10m1m10  = Hr5[84];
    const double H00m1m10   = Hr5[85];
    const double H10m1m10   = Hr5[86];
    const double Hm1m10m10  = Hr5[90];
    const double H0m10m10   = Hr5[91];
    const double Hm100m10   = Hr5[93];
    const double H000m10    = Hr5[94];
    const double H100m10    = Hr5[95];
    const double H010m10    = Hr5[97];
    const double H110m10    = Hr5[98];
    const double Hm1m1m100  = Hr5[108];
    const double H0m1m100   = Hr5[109];
    const double Hm10m100   = Hr5[111];
    const double H00m100    = Hr5[112];
    const double H10m100    = Hr5[113];
    const double Hm1m1000   = Hr5[117];
    const double H0m1000    = Hr5[118];
    const double Hm10000    = Hr5[120];
    const double H00000     = Hr5[121];
    const double H10000     = Hr5[122];
    const double H01000     = Hr5[124];
    const double H11000     = Hr5[125];
    const double Hm10100    = Hr5[129];
    const double H00100     = Hr5[130];
    const double H10100     = Hr5[131];
    const double H01100     = Hr5[133];
    const double H11100     = Hr5[134];
    const double Hm1m1010   = Hr5[144];
    const double H0m1010    = Hr5[145];
    const double Hm10010    = Hr5[147];
    const double H00010     = Hr5[148];
    const double H10010     = Hr5[149];
    const double H01010     = Hr5[151];
    const double H11010     = Hr5[152];
    const double Hm10110    = Hr5[156];
    const double H00110     = Hr5[157];
    const double H10110     = Hr5[158];
    const double H01110     = Hr5[160];
    const double H11110     = Hr5[161];
    const double Hm1m1m101  = Hr5[189];
    const double H0m1m101   = Hr5[190];
    const double Hm10m101   = Hr5[192];
    const double H00m101    = Hr5[193];
    const double H10m101    = Hr5[194];
    const double Hm1m1001   = Hr5[198];
    const double H0m1001    = Hr5[199];
    const double Hm10001    = Hr5[201];
    const double H00001     = Hr5[202];
    const double H10001     = Hr5[203];
    const double H01001     = Hr5[205];
    const double H11001     = Hr5[206];
    const double Hm10101    = Hr5[210];
    const double H00101     = Hr5[211];
    const double H10101     = Hr5[212];
    const double H01101     = Hr5[214];
    const double H11101     = Hr5[215];
    const double Hm1m1011   = Hr5[225];
    const double H0m1011    = Hr5[226];
    const double Hm10011    = Hr5[228];
    const double H00011     = Hr5[229];
    const double H10011     = Hr5[230];
    const double H01011     = Hr5[232];
    const double H11011     = Hr5[233];
    const double Hm10111    = Hr5[237];
    const double H00111     = Hr5[238];
    const double H10111     = Hr5[239];
    const double H01111     = Hr5[241];
    const double H11111     = Hr5[242];

    // weight 6
    const double Hm1m1m1m1m10 = Hr6[243];
    const double H0m1m1m1m10  = Hr6[244];
    const double Hm10m1m1m10  = Hr6[246];
    const double H00m1m1m10   = Hr6[247];
    const double H10m1m1m10   = Hr6[248];
    const double Hm1m10m1m10  = Hr6[252];
    const double H0m10m1m10   = Hr6[253];
    const double Hm100m1m10   = Hr6[255];
    const double H000m1m10    = Hr6[256];
    const double H100m1m10    = Hr6[257];
    const double H010m1m10    = Hr6[259];
    const double H110m1m10    = Hr6[260];
    const double Hm1m1m10m10  = Hr6[270];
    const double H0m1m10m10   = Hr6[271];
    const double Hm10m10m10   = Hr6[273];
    const double H00m10m10    = Hr6[274];
    const double H10m10m10    = Hr6[275];
    const double Hm1m100m10   = Hr6[279];
    const double H0m100m10    = Hr6[280];
    const double Hm1000m10    = Hr6[282];
    const double H0000m10     = Hr6[283];
    const double H1000m10     = Hr6[284];
    const double H0100m10     = Hr6[286];
    const double H1100m10     = Hr6[287];
    const double Hm1010m10    = Hr6[291];
    const double H0010m10     = Hr6[292];
    const double H1010m10     = Hr6[293];
    const double H0110m10     = Hr6[295];
    const double H1110m10     = Hr6[296];
    const double Hm1m1m1m100  = Hr6[324];
    const double H0m1m1m100   = Hr6[325];
    const double Hm10m1m100   = Hr6[327];
    const double H00m1m100    = Hr6[328];
    const double H10m1m100    = Hr6[329];
    const double Hm1m10m100   = Hr6[333];
    const double H0m10m100    = Hr6[334];
    const double Hm100m100    = Hr6[336];
    const double H000m100     = Hr6[337];
    const double H100m100     = Hr6[338];
    const double H010m100     = Hr6[340];
    const double H110m100     = Hr6[341];
    const double Hm1m1m1000   = Hr6[351];
    const double H0m1m1000    = Hr6[352];
    const double Hm10m1000    = Hr6[354];
    const double H00m1000     = Hr6[355];
    const double H10m1000     = Hr6[356];
    const double Hm1m10000    = Hr6[360];
    const double H0m10000     = Hr6[361];
    const double Hm100000     = Hr6[363];
    const double H000000      = Hr6[364];
    const double H100000      = Hr6[365];
    const double H010000      = Hr6[367];
    const double H110000      = Hr6[368];
    const double Hm101000     = Hr6[372];
    const double H001000      = Hr6[373];
    const double H101000      = Hr6[374];
    const double H011000      = Hr6[376];
    const double H111000      = Hr6[377];
    const double Hm1m10100    = Hr6[387];
    const double H0m10100     = Hr6[388];
    const double Hm100100     = Hr6[390];
    const double H000100      = Hr6[391];
    const double H100100      = Hr6[392];
    const double H010100      = Hr6[394];
    const double H110100      = Hr6[395];
    const double Hm101100     = Hr6[399];
    const double H001100      = Hr6[400];
    const double H101100      = Hr6[401];
    const double H011100      = Hr6[403];
    const double H111100      = Hr6[404];
    const double Hm1m1m1010   = Hr6[432];
    const double H0m1m1010    = Hr6[433];
    const double Hm10m1010    = Hr6[435];
    const double H00m1010     = Hr6[436];
    const double H10m1010     = Hr6[437];
    const double Hm1m10010    = Hr6[441];
    const double H0m10010     = Hr6[442];
    const double Hm100010     = Hr6[444];
    const double H000010      = Hr6[445];
    const double H100010      = Hr6[446];
    const double H010010      = Hr6[448];
    const double H110010      = Hr6[449];
    const double Hm101010     = Hr6[453];
    const double H001010      = Hr6[454];
    const double H101010      = Hr6[455];
    const double H011010      = Hr6[457];
    const double H111010      = Hr6[458];
    const double Hm1m10110    = Hr6[468];
    const double H0m10110     = Hr6[469];
    const double Hm100110     = Hr6[471];
    const double H000110      = Hr6[472];
    const double H100110      = Hr6[473];
    const double H010110      = Hr6[475];
    const double H110110      = Hr6[476];
    const double Hm101110     = Hr6[480];
    const double H001110      = Hr6[481];
    const double H101110      = Hr6[482];
    const double H011110      = Hr6[484];
    const double H111110      = Hr6[485];
    const double Hm1m1m1m101  = Hr6[567];
    const double H0m1m1m101   = Hr6[568];
    const double Hm10m1m101   = Hr6[570];
    const double H00m1m101    = Hr6[571];
    const double H10m1m101    = Hr6[572];
    const double Hm1m10m101   = Hr6[576];
    const double H0m10m101    = Hr6[577];
    const double Hm100m101    = Hr6[579];
    const double H000m101     = Hr6[580];
    const double H100m101     = Hr6[581];
    const double H010m101     = Hr6[583];
    const double H110m101     = Hr6[584];
    const double Hm1m1m1001   = Hr6[594];
    const double H0m1m1001    = Hr6[595];
    const double Hm10m1001    = Hr6[597];
    const double H00m1001     = Hr6[598];
    const double H10m1001     = Hr6[599];
    const double Hm1m10001    = Hr6[603];
    const double H0m10001     = Hr6[604];
    const double Hm100001     = Hr6[606];
    const double H000001      = Hr6[607];
    const double H100001      = Hr6[608];
    const double H010001      = Hr6[610];
    const double H110001      = Hr6[611];
    const double Hm101001     = Hr6[615];
    const double H001001      = Hr6[616];
    const double H101001      = Hr6[617];
    const double H011001      = Hr6[619];
    const double H111001      = Hr6[620];
    const double Hm1m10101    = Hr6[630];
    const double H0m10101     = Hr6[631];
    const double Hm100101     = Hr6[633];
    const double H000101      = Hr6[634];
    const double H100101      = Hr6[635];
    const double H010101      = Hr6[637];
    const double H110101      = Hr6[638];
    const double Hm101101     = Hr6[642];
    const double H001101      = Hr6[643];
    const double H101101      = Hr6[644];
    const double H011101      = Hr6[646];
    const double H111101      = Hr6[647];
    const double Hm1m1m1011   = Hr6[675];
    const double H0m1m1011    = Hr6[676];
    const double Hm10m1011    = Hr6[678];
    const double H00m1011     = Hr6[679];
    const double H10m1011     = Hr6[680];
    const double Hm1m10011    = Hr6[684];
    const double H0m10011     = Hr6[685];
    const double Hm100011     = Hr6[687];
    const double H000011      = Hr6[688];
    const double H100011      = Hr6[689];
    const double H010011      = Hr6[691];
    const double H110011      = Hr6[692];
    const double Hm101011     = Hr6[696];
    const double H001011      = Hr6[697];
    const double H101011      = Hr6[698];
    const double H011011      = Hr6[700];
    const double H111011      = Hr6[701];
    const double Hm1m10111    = Hr6[711];
    const double H0m10111     = Hr6[712];
    const double Hm100111     = Hr6[714];
    const double H000111      = Hr6[715];
    const double H100111      = Hr6[716];
    const double H010111      = Hr6[718];
    const double H110111      = Hr6[719];
    const double Hm101111     = Hr6[723];
    const double H001111      = Hr6[724];
    const double H101111      = Hr6[725];
    const double H011111      = Hr6[727];

    // Colour factors and auxiliary variables
    const double nf2      = _nf * _nf;
    const double nf3      = _nf * nf2;
    const double d4FAonNC = 5. / 2.;
    const double d4FFonNC = 5. / 36.;
    const double zeta32   = zeta3 * zeta3;
    const double x2       = x * x;
    const double xm1      = x - 1;
    const double xm12     = xm1 * xm1;
    const double xp1      = 1 + x;
    const double xp12     = xp1 * xp1;
    return CA * CA * CA * CF * (92967772./729. - 537707363./(4374.*x) - 60357785.*x/1458. + 88714240.*x2/2187. + (-8921707./81. - 1616690./(81.*x) - 2246221.*x/243. - 7550540.*x2/243.)*H0 + (-518531./81. + 3606155./(729.*x) - 242000.*x/243. - 435572.*x2/729.)*H1 + (-767572./243. + 532208./(81.*x) - 328183.*x/243. - 126646.*x2/81.)*H01 + (1281076./81. + 121792./(81.*x) + 734054.*x/81. + 142996.*x2/27.)*H001 + (-312776./27. + 56396.*x/9. - 11720.*x2/9.)*H0001 + (-5600./9. - 17704.*x/3. - 15808.*x2/9.)*H00001 + (-2912./3. + 7840.*x/3.)*H000001 + (2176. + 1520.*x/3.)*H0000m10 + (2672./9. - 8936.*x/9. + 9088.*x2/9.)*H000m10 + (-16384./3. + 32.*x)*H000m101 + (202864./27. + 4288./(9.*x) - 6104.*x/27. + 12112.*x2/27.)*H00m10 + (13024./3. - 1408./(3.*x) + 32864.*x/9. + 15104.*x2/9.)*H00m101 + (-7168./3. + 2816./x + 6640.*x/3.)*H00m1001 + (-1692928./81. + 134224./(27.*x) - 286576.*x/81. - 371152.*x2/81.)*H0m10 + (-18376./3. - 37504./(27.*x) - 227864.*x/27. - 61312.*x2/27.)*H0m101 + (48440./9. + 9824./(9.*x) + 10628.*x/3. + 18496.*x2/9.)*H0m1001 + (7840./3. + 15872./(3.*x) + 11056.*x/3.)*H0m10001 + (2260028./81. - 256./(81.*x2) + 7554172./(243.*x) + 27208.*x/3. + 2067748.*x2/243.)*Hm10 + (-1220216./81. - 256./(27.*x2) - 662980./(81.*x) - 831772.*x/81. - 113816.*x2/81.)*Hm101 + (-70756./9. + 12068./(9.*x) - 19372.*x/3. - 6464.*x2/3.)*Hm1001 + (20624./3. + 6080./x + 288.*x + 3200.*x2/3.)*Hm10001 + (3520. + 3520./x + 1760.*x)*Hm100001 + (12651884./243. - 153472./(81.*x) - 632911.*x/243. + 2354078.*x2/243.)*H00 + (-76774./27. + 1155401./(243.*x) + 166057.*x/81. - 440510.*x2/243.)*H10 + (-153202./27. + 2072939./(243.*x) + 54823.*x/81. - 208226.*x2/243.)*H11 + (151424./81. - 219368./(81.*x) - 73264.*x/81. - 3028.*x2/3.)*H101 + (-7388./27. - 44740./(27.*x) + 56116.*x/27. + 3784.*x2/3.)*H1001 + (-18992./9. + 21440./(9.*x) - 9464.*x/9. - 1216.*x2/3.)*H10001 + (-3136./3. + 3136./(3.*x) + 1568.*x/3.)*H100001 + (659300./81. - 32488./(9.*x) - 165106.*x/81. + 154528.*x2/81.)*H010 + (673336./81. - 240920./(81.*x) + 96406.*x/81. - 47960.*x2/81.)*H011 + (55388./27. - 3472./(9.*x) + 29212.*x/27. + 57512.*x2/27.)*H0101 + (-44912./9. + 544./x - 8792.*x/3. - 2432.*x2/3.)*H01001 + (3872./3. + 1856./x + 4432.*x/3.)*H010001 + (-177392./27. + 18304./(27.*x) + 71800.*x/27. + 496.*x2/3.)*H0010 + (-25096./27. + 3808./(9.*x) + 5324.*x/27. + 45704.*x2/27.)*H0011 + (-19312./3. - 7936./(9.*x) - 4400.*x - 3392.*x2/3.)*H00101 + (4480./3. + 4864./(3.*x) + 1664.*x)*H001001 + (-54232./9. - 16084.*x/3. - 13760.*x2/9.)*H00010 + (-97784./9. - 46420.*x/9. - 13504.*x2/9.)*H00011 + (2656./3. + 1536./x + 5648.*x/3.)*H000101 + (-1184. + 2352.*x)*H000010 + (-416./3. + 6176.*x/3.)*H000011 + (17888./3. + 1616.*x/3.)*H000m1m10 + (-3792. + 1288.*x/3.)*H000m100 + (-64./3. - 768./x - 832.*x/3.)*H00m10m10 + (-20048./3. + 1408./(3.*x) + 10016.*x/9. - 4480.*x2/3.)*H00m1m10 + (6080./3. - 1024./x - 1792.*x/3.)*H00m1m101 + (42344./9. - 2816./(3.*x) + 4480.*x/9. + 6848.*x2/3.)*H00m100 + (128. + 1536./x + 3488.*x/3.)*H00m1010 + (10304./3. + 1536./x + 2144.*x/3.)*H00m1011 + (256. - 4480./(3.*x) - 2944.*x/3.)*H0m100m10 + (-2608. + 1408./x - 1064.*x/3. - 7168.*x2/9.)*H0m10m10 + (-14848./3. - 8320./(3.*x) - 960.*x)*H0m10m101 + (254704./27. + 5824./(9.*x) - 44456.*x/27. + 91376.*x2/27.)*H0m1m10 + (55120./9. + 21856./(9.*x) - 55016.*x/9. - 3200.*x2/3.)*H0m1m101 + (-8064. - 19712./(3.*x) - 10144.*x/3.)*H0m1m1001 + (59884./27. - 100000./(27.*x) - 116264.*x/27. - 39848.*x2/27.)*H0m100 + (38992./9. + 3712./(3.*x) + 7336.*x/9. + 8704.*x2/9.)*H0m1010 + (17440./9. - 4960./(9.*x) + 1472.*x + 5632.*x2/9.)*H0m1011 + (1984. + 1024./x + 544.*x)*H0m10101 + (2784. + 3648./x + 7504.*x/3.)*H0m10010 + (5952. + 3776./x + 5984.*x/3.)*H0m10011 + (-4864./3. - 4672./(3.*x) - 2432.*x/3.)*Hm1000m10 + (-9632./9. - 18176./(9.*x) + 6272.*x/9. - 896.*x2/3.)*Hm100m10 + (-3328. - 3328./x - 1664.*x)*Hm100m101 + (143632./27. + 80344./(27.*x) + 35576.*x/27. + 5456.*x2/3.)*Hm10m10 + (-2272./9. + 18400./(9.*x) - 1856.*x/9. - 640.*x2/9.)*Hm10m101 + (-23488./3. - 23488./(3.*x) - 11744.*x/3.)*Hm10m1001 + (252176./81. + 256./(27.*x2) + 7232./(81.*x) + 407440.*x/81. - 60496.*x2/27.)*Hm1m10 + (421192./27. + 1384./x + 294872.*x/27. + 80768.*x2/27.)*Hm1m101 + (-37760./9. - 480./x - 5128.*x/9. - 6592.*x2/9.)*Hm1m1001 + (-23552./3. - 23552./(3.*x) - 11776.*x/3.)*Hm1m10001 + (-2383132./81. - 256./(27.*x2) - 1880510./(81.*x) - 1116362.*x/81. - 434284.*x2/81.)*Hm100 + (-26632./27. + 6872./(27.*x) - 22040.*x/27. - 2144.*x2/3.)*Hm1010 + (-2144. - 15328./(9.*x) + 592.*x/9. - 2560.*x2/3.)*Hm1011 + (15232./9. + 4384./(9.*x) + 6992.*x/9. + 512.*x2/3.)*Hm10101 + (1792./3. + 2176./(3.*x) + 896.*x/3.)*Hm101001 + (17360./3. + 4272./x + 3200.*x/3. + 2240.*x2/3.)*Hm10010 + (34592./9. + 6080./(9.*x) + 13744.*x/9. + 1664.*x2/3.)*Hm10011 + (6272./3. + 6272./(3.*x) + 3136.*x/3.)*Hm100101 + (11776./3. + 11584./(3.*x) + 5888.*x/3.)*Hm100010 + (4992. + 4864./x + 2496.*x)*Hm100011 + (-354788./81. + 153206.*x/27. + 257588.*x2/81.)*H000 + (5824./3. - 5824./(3.*x) - 2912.*x/3.)*H1000m10 + (3920. - 8416./(3.*x) - 800.*x/3. + 1408.*x2/3.)*H100m10 + (-768. + 768./x + 384.*x)*H100m101 + (-59824./27. + 29104./(9.*x) - 31648.*x/27. - 25952.*x2/27.)*H10m10 + (18368./9. + 5248./(9.*x) - 2560.*x/9. + 512.*x2/3.)*H10m101 + (-896. + 896./x + 448.*x)*H10m1001 + (246464./27. - 501518./(81.*x) - 114734.*x/27. + 148040.*x2/81.)*H100 + (85424./81. - 173204./(81.*x) - 46108.*x/81. - 30112.*x2/27.)*H110 + (-65480./81. - 8228./(9.*x) + 55900.*x/81. - 89752.*x2/81.)*H111 + (12508./27. - 520./(27.*x) + 25048.*x/27. + 6808.*x2/9.)*H1101 + (8432./9. - 288./x - 10240.*x/9. - 512.*x2/9.)*H11001 + (-3904./3. + 3904./(3.*x) + 1952.*x/3.)*H110001 + (23404./27. - 7588./(27.*x) + 24808.*x/27. + 15056.*x2/9.)*H1010 + (9380./27. + 12328./(27.*x) + 15956.*x/27. + 6424.*x2/9.)*H1011 + (17312./9. - 17536./(9.*x) - 14920.*x/9. + 320.*x2/9.)*H10101 + (-4736./3. + 4736./(3.*x) + 2368.*x/3.)*H101001 + (-2032./9. + 3712./(3.*x) - 15904.*x/9. - 2432.*x2/9.)*H10010 + (11792./9. - 320./x - 18088.*x/9. - 1088.*x2/9.)*H10011 + (-6592./3. + 6592./(3.*x) + 3296.*x/3.)*H100101 + (-1920. + 1920./x + 960.*x)*H100010 + (-6080./3. + 6080./(3.*x) + 3040.*x/3.)*H100011 + (928. - 6272./(3.*x) - 1840.*x)*H0100m10 + (24304./3. + 3008./(9.*x) + 1904.*x/3. + 6400.*x2/9.)*H010m10 + (128./3. - 2432./(3.*x) - 1984.*x/3.)*H010m101 + (-79016./27. - 112./x + 55580.*x/27. + 5072.*x2/27.)*H0100 + (6760./3. - 6992./(27.*x) + 23872.*x/27. + 59920.*x2/27.)*H0110 + (3248./9. + 6800./(9.*x) - 3568.*x/9. + 44992.*x2/27.)*H0111 + (320./3. - 10912./(9.*x) - 11576.*x/9. - 4288.*x2/9.)*H01101 + (-928./3. + 1088./x + 1072.*x/3.)*H011001 + (-28168./9. - 896./(9.*x) - 21572.*x/9. - 9152.*x2/9.)*H01010 + (688./3. - 992./x - 9224.*x/9. - 4736.*x2/9.)*H01011 + (-4000./3. + 3520./(3.*x) + 1616.*x/3.)*H010101 + (640./3. + 5504./(3.*x) + 4160.*x/3.)*H010010 + (-800./3. + 1536./x + 3152.*x/3.)*H010011 + (-3040./3. - 256./x + 1040.*x/3.)*H0010m10 + (-33368./9. + 6016./(9.*x) - 41840.*x/9. - 2624.*x2/3.)*H00100 + (-57152./9. - 7936./(9.*x) - 40216.*x/9. - 9344.*x2/9.)*H00110 + (-6544./3. - 18304./(9.*x) - 27424.*x/9. - 6784.*x2/9.)*H00111 + (-256. + 4096./(3.*x) + 3392.*x/3.)*H001101 + (3296./3. + 1920./x + 5728.*x/3.)*H001010 + (-1280./3. + 4096./(3.*x) + 1152.*x)*H001011 + (-688. + 1280./x + 2392.*x)*H000100 + (2528./3. + 1536./x + 5776.*x/3.)*H000110 + (-1472./3. + 1536./x + 4064.*x/3.)*H000111 + (4032. + 512./x - 32.*x)*H00m1m1m10 + (8704./3. - 1792./x - 816.*x)*H00m1m100 + (-8336./3. + 3072./x + 9640.*x/3.)*H00m1000 + (3520. + 1024./x + 352.*x/3.)*H0m10m1m10 + (-12128./3. - 12224./(3.*x) - 6832.*x/3.)*H0m10m100 + (10688./3. + 2944./(3.*x) + 224.*x/3.)*H0m1m10m10 + (-28384./9. - 2144./x + 15680.*x/9. + 3200.*x2/9.)*H0m1m1m10 + (29696./3. + 6656./(3.*x) - 2432.*x/3.)*H0m1m1m101 + (-40312./9. + 10208./(3.*x) - 7460.*x/3. - 16640.*x2/9.)*H0m1m100 + (-10624./3. - 9344./(3.*x) - 5632.*x/3.)*H0m1m1010 + (-20480./3. - 9472./(3.*x) - 3776.*x/3.)*H0m1m1011 + (66856./9. + 13888./(3.*x) + 10792.*x/9. + 18880.*x2/9.)*H0m1000 + (512. + 896./x + 2368.*x/3.)*H0m10100 + (6464./3. + 2560./(3.*x) + 1120.*x/3.)*H0m10110 + (6784./3. + 2432./(3.*x) + 896.*x/3.)*H0m10111 + (2432./3. + 2432./(3.*x) + 1216.*x/3.)*Hm100m1m10 + (-10048./3. - 10048./(3.*x) - 5024.*x/3.)*Hm100m100 + (7552./3. + 7552./(3.*x) + 3776.*x/3.)*Hm10m10m10 + (-2048./3. - 25312./(9.*x) + 400.*x/3. - 1792.*x2/9.)*Hm10m1m10 + (12544./3. + 12544./(3.*x) + 6272.*x/3.)*Hm10m1m101 + (-26128./9. - 7904./(9.*x) + 2104.*x/9. - 3904.*x2/9.)*Hm10m100 + (-4352. - 4352./x - 2176.*x)*Hm10m1010 + (-15488./3. - 15488./(3.*x) - 7744.*x/3.)*Hm10m1011 + (3584./3. + 3584./(3.*x) + 1792.*x/3.)*Hm1m100m10 + (-768. - 8768./(3.*x) + 144.*x - 640.*x2/3.)*Hm1m10m10 + (12416./3. + 12416./(3.*x) + 6208.*x/3.)*Hm1m10m101 + (-8968./9. + 57136./(27.*x) + 112.*x/9. - 21488.*x2/27.)*Hm1m1m10 + (-46720./9. - 9824./x + 4816.*x/9. - 5888.*x2/9.)*Hm1m1m101 + (30272./3. + 30272./(3.*x) + 15136.*x/3.)*Hm1m1m1001 + (153920./9. + 189788./(27.*x) + 22300.*x/3. + 118568.*x2/27.)*Hm1m100 + (-3040. - 11456./(9.*x) - 464.*x - 3968.*x2/9.)*Hm1m1010 + (256./3. + 30176./(9.*x) - 544.*x - 1408.*x2/9.)*Hm1m1011 + (-7808./3. - 7808./(3.*x) - 3904.*x/3.)*Hm1m10101 + (-19136./3. - 19136./(3.*x) - 9568.*x/3.)*Hm1m10010 + (-7616. - 7616./x - 3808.*x)*Hm1m10011 + (18848./9. + 188896./(27.*x) - 2720.*x - 24800.*x2/27.)*Hm1000 + (-9472./3. - 9088./(3.*x) - 4736.*x/3.)*Hm1010m10 + (20704./9. + 2016./x + 4208.*x/9. + 2048.*x2/9.)*Hm10100 + (14272./9. + 2528./(9.*x) + 8432.*x/9. + 1024.*x2/9.)*Hm10110 + (11456./9. - 800./(9.*x) + 8128.*x/9. + 896.*x2/9.)*Hm10111 + (640. + 640./x + 320.*x)*Hm101101 + (2560./3. + 2560./(3.*x) + 1280.*x/3.)*Hm101010 + (2432./3. + 2432./(3.*x) + 1216.*x/3.)*Hm101011 + (4160./3. + 4352./(3.*x) + 2080.*x/3.)*Hm100100 + (1920. + 1920./x + 960.*x)*Hm100110 + (5696./3. + 5696./(3.*x) + 2848.*x/3.)*Hm100111 + (-306608./27. + 174664.*x/27. - 27616.*x2/9.)*H0000 + (-7552./3. + 7168./(3.*x) + 3776.*x/3.)*H100m1m10 + (5056./3. - 4864./(3.*x) - 2528.*x/3.)*H100m100 + (-4480./3. + 4096./(3.*x) + 2240.*x/3.)*H10m10m10 + (-7040./9. - 11648./(9.*x) + 4384.*x/9. - 1280.*x2/9.)*H10m1m10 + (3200. - 3200./x - 1600.*x)*H10m1m101 + (27488./9. - 11264./(9.*x) - 304.*x/9. + 1408.*x2/3.)*H10m100 + (1408./3. - 1408./(3.*x) - 704.*x/3.)*H10m1010 + (1664./3. - 1664./(3.*x) - 832.*x/3.)*H10m1011 + (-33172./9. + 32476./(27.*x) + 23648.*x/9. + 17408.*x2/27.)*H1000 + (3840. - 3840./x - 1920.*x)*H1100m10 + (34208./9. - 23872./(9.*x) - 4960.*x/9. + 2048.*x2/9.)*H110m10 + (2944./3. - 2944./(3.*x) - 1472.*x/3.)*H110m101 + (4888./3. - 75076./(27.*x) + 492.*x + 32080.*x2/27.)*H1100 + (7904./9. - 856./(9.*x) + 5900.*x/9. + 2288.*x2/3.)*H1110 + (-3424./27. + 24232./(27.*x) + 2360.*x/27. + 1024.*x2/9.)*H1111 + (2160. - 2336./x - 3064.*x/3. + 448.*x2/3.)*H11101 + (-1280./3. + 1280./(3.*x) + 640.*x/3.)*H111001 + (17936./9. - 2112./x - 14728.*x/9. + 448.*x2/9.)*H11010 + (19312./9. - 19936./(9.*x) - 9872.*x/9. + 128.*x2)*H11011 + (-4672./3. + 4672./(3.*x) + 2336.*x/3.)*H110101 + (-1920. + 1920./x + 960.*x)*H110010 + (-1408. + 1408./x + 704.*x)*H110011 + (2688. - 2688./x - 1344.*x)*H1010m10 + (-1328./3. + 13552./(9.*x) - 1824.*x - 2752.*x2/9.)*H10100 + (1952. - 19744./(9.*x) - 4576.*x/3. + 640.*x2/9.)*H10110 + (6032./3. - 20480./(9.*x) - 2864.*x/3. + 1280.*x2/9.)*H10111 + (-4352./3. + 4352./(3.*x) + 2176.*x/3.)*H101101 + (-8192./3. + 8192./(3.*x) + 4096.*x/3.)*H101010 + (-4864./3. + 4864./(3.*x) + 2432.*x/3.)*H101011 + (-5312./3. + 5312./(3.*x) + 2656.*x/3.)*H100100 + (-6272./3. + 6272./(3.*x) + 3136.*x/3.)*H100110 + (-4736./3. + 4736./(3.*x) + 2368.*x/3.)*H100111 + (-1664. + 2944./(3.*x) + 704.*x/3.)*H010m1m10 + (-256./3. - 5504./(3.*x) - 4160.*x/3.)*H010m100 + (-60224./9. + 20864./(9.*x) - 25820.*x/9. - 8128.*x2/9.)*H01000 + (5696./3. - 4480./(3.*x) - 5216.*x/3.)*H0110m10 + (-41696./9. - 352./(9.*x) - 10616.*x/3. - 7040.*x2/9.)*H01100 + (1216./3. - 11168./(9.*x) - 10112.*x/9. - 448.*x2)*H01110 + (18400./9. - 9344./(9.*x) + 544.*x/9. - 1408.*x2/9.)*H01111 + (-4160./3. + 1600./(3.*x) + 128.*x/3.)*H011101 + (-4256./3. + 3392./(3.*x) + 496.*x)*H011010 + (-1280. + 1792./(3.*x) + 320.*x/3.)*H011011 + (1568./3. + 5056./(3.*x) + 1456.*x)*H010100 + (-4576./3. + 3200./(3.*x) + 432.*x)*H010110 + (-1408. + 1664./(3.*x) + 64.*x)*H010111 + (3376./3. + 4096./(3.*x) + 5032.*x/3.)*H001000 + (4544./3. + 4864./(3.*x) + 1888.*x)*H001100 + (128./3. + 4096./(3.*x) + 3328.*x/3.)*H001110 + (-3200./3. + 640./x + 384.*x)*H001111 + (-13952./3. - 2176./(3.*x) + 1088.*x/3.)*H0m1m1m1m10 + (27584./3. + 3520./x + 1760.*x/3.)*H0m1m1m100 + (-2752. - 18368./(3.*x) - 12416.*x/3.)*H0m1m1000 + (-1040. + 10432./(3.*x) + 8536.*x/3.)*H0m10000 + (-5888./3. - 5888./(3.*x) - 2944.*x/3.)*Hm10m1m1m10 + (5760. + 5760./x + 2880.*x)*Hm10m1m100 + (-19456./3. - 19456./(3.*x) - 9728.*x/3.)*Hm10m1000 + (-1920. - 1920./x - 960.*x)*Hm1m10m1m10 + (17152./3. + 17152./(3.*x) + 8576.*x/3.)*Hm1m10m100 + (-5632./3. - 5632./(3.*x) - 2816.*x/3.)*Hm1m1m10m10 + (6080./3. + 43808./(9.*x) - 400.*x + 3584.*x2/9.)*Hm1m1m1m10 + (-10624./3. - 10624./(3.*x) - 5312.*x/3.)*Hm1m1m1m101 + (-22048./9. - 64384./(9.*x) + 16.*x/9. - 896.*x2/3.)*Hm1m1m100 + (16640./3. + 16640./(3.*x) + 8320.*x/3.)*Hm1m1m1010 + (6400. + 6400./x + 3200.*x)*Hm1m1m1011 + (-74432./9. - 61600./(9.*x) - 2728.*x/9. - 10304.*x2/9.)*Hm1m1000 + (-1920. - 1920./x - 960.*x)*Hm1m10100 + (-2432. - 2432./x - 1216.*x)*Hm1m10110 + (-7040./3. - 7040./(3.*x) - 3520.*x/3.)*Hm1m10111 + (17656./3. + 64192./(9.*x) - 296.*x + 8320.*x2/9.)*Hm10000 + (5504./3. + 5696./(3.*x) + 2752.*x/3.)*Hm101000 + (512. + 640./x + 256.*x)*Hm101100 + (1408./3. + 1408./(3.*x) + 704.*x/3.)*Hm101110 + (1280./3. + 1280./(3.*x) + 640.*x/3.)*Hm101111 + (-10432./3. - 20576.*x/9. - 6272.*x2/9.)*H00000 + (7040./3. - 6272./(3.*x) - 3520.*x/3.)*H10m1m1m10 + (-256. + 128./x + 128.*x)*H10m1m100 + (256. - 192./x - 128.*x)*H10m1000 + (-27896./9. + 10208./(3.*x) - 4376.*x/9. - 4096.*x2/9.)*H10000 + (-4480./3. + 4480./(3.*x) + 2240.*x/3.)*H110m1m10 + (2176. - 2176./x - 1088.*x)*H110m100 + (-22048./9. + 29920./(9.*x) - 8584.*x/9. - 1088.*x2/3.)*H11000 + (4480. - 4480./x - 2240.*x)*H1110m10 + (2480./9. + 2432./(3.*x) - 17584.*x/9. - 2048.*x2/9.)*H11100 + (16112./9. - 20480./(9.*x) - 7288.*x/9. + 448.*x2/3.)*H11110 + (9440./9. - 11680./(9.*x) - 1840.*x/9. + 1280.*x2/9.)*H11111 + (-1408./3. + 1408./(3.*x) + 704.*x/3.)*H111101 + (-4352./3. + 4352./(3.*x) + 2176.*x/3.)*H111010 + (-1792./3. + 1792./(3.*x) + 896.*x/3.)*H111011 + (-6400./3. + 6400./(3.*x) + 3200.*x/3.)*H110100 + (-4352./3. + 4352./(3.*x) + 2176.*x/3.)*H110110 + (-2048./3. + 2048./(3.*x) + 1024.*x/3.)*H110111 + (-7360./3. + 7360./(3.*x) + 3680.*x/3.)*H101000 + (-6208./3. + 6208./(3.*x) + 3104.*x/3.)*H101100 + (-1344. + 1344./x + 672.*x)*H101110 + (-1664./3. + 1664./(3.*x) + 832.*x/3.)*H101111 + (944. + 1728./x + 5000.*x/3.)*H010000 + (352. + 1728./x + 5296.*x/3.)*H011000 + (416. + 1344./x + 1296.*x)*H011100 + (-4672./3. + 1600./(3.*x) + 128.*x/3.)*H011110 + (-2560./3. - 640.*x/3.)*H011111 + (3328./3. + 3328./(3.*x) + 1664.*x/3.)*Hm1m1m1m1m10 + (-16192./3. - 16192./(3.*x) - 8096.*x/3.)*Hm1m1m1m100 + (25216./3. + 25216./(3.*x) + 12608.*x/3.)*Hm1m1m1000 + (-12224./3. - 12224./(3.*x) - 6112.*x/3.)*Hm1m10000 + (4288./3. + 4288./(3.*x) + 2144.*x/3.)*Hm100000 + (1280. + 2112.*x)*H000000 + (-1984./3. + 1984./(3.*x) + 992.*x/3.)*H100000 + (-6464./3. + 6464./(3.*x) + 3232.*x/3.)*H110000 + (-2944. + 2944./x + 1472.*x)*H111000 + (-5632./3. + 5632./(3.*x) + 2816.*x/3.)*H111100 + (-1408./3. + 1408./(3.*x) + 704.*x/3.)*H111110 + (-2205832./81. + 347116./(27.*x) - 1230188.*x/81. - 445388.*x2/81. + (-6704./3. - 1792./x - 776.*x)*H00m1 + (45128./9. + 3280./x - 54808.*x/9. - 11392.*x2/9.)*H0m1 + (352628./27. + 17912./(27.*x) + 215584.*x/27. + 26840.*x2/9.)*Hm1 + (249296./27. - 880./x - 116384.*x/27. + 22504.*x2/27.)*H0 + (1336./9. + 14716./(3.*x) - 23800.*x/9. - 1328.*x2/3.)*H1 + (36032./3. - 1328./(9.*x) + 35704.*x/9. + 6848.*x2/9.)*H01 + (-6464./3. - 2048./(3.*x) - 2224.*x/3.)*H001 + (13024. + 3808./x + 16.*x/3.)*H0m1m1 + (-11008./3. - 8896./(3.*x) - 1376.*x)*H0m10 + (19808./3. + 19808./(3.*x) + 9904.*x/3.)*Hm10m1 + (-43040./9. - 100672./(9.*x) + 7064.*x/9. - 4928.*x2/9.)*Hm1m1 + (-1024. - 2096./(3.*x) + 104.*x/3. - 896.*x2/3.)*Hm10 + (-2880. - 3136./x - 1440.*x)*Hm101 + (3920./9. - 3968./(3.*x) + 10808.*x/3. + 11200.*x2/9.)*H00 + (2816./3. - 3200./(3.*x) - 1408.*x/3.)*H10m1 + (17032./3. - 40480./(9.*x) + 472.*x + 6784.*x2/9.)*H10 + (61328./9. - 75584./(9.*x) + 4712.*x/9. + 2240.*x2/3.)*H11 + (2592. - 2592./x - 1296.*x)*H101 + (-2128./3. - 2880./x - 9064.*x/3.)*H010 + (-3008./3. - 7456./(3.*x) - 10816.*x/3.)*H011 + (-19552./3. - 19552./(3.*x) - 9776.*x/3.)*Hm1m1m1 + (12512./3. + 12512./(3.*x) + 6256.*x/3.)*Hm1m10 + (-7840./3. - 8032./(3.*x) - 3920.*x/3.)*Hm100 + (8704./3. - 512./x - 5216.*x/3.)*H000 + (1120. - 1056./x - 560.*x)*H100 + (13856./3. - 13856./(3.*x) - 6928.*x/3.)*H110 + (18464./3. - 18464./(3.*x) - 9232.*x/3.)*H111)*zeta3 + (9808./3. + 304./x + 2432.*x/3.)*zeta32 + zeta2*(767572./243. + 5957548./(243.*x) + 2532031.*x/243. + 126646.*x2/81. + (25328./3. + 712.*x/3.)*H000m1 + (-23048./3. + 704./x - 27856.*x/9. - 21824.*x2/9.)*H00m1 + (292736./27. + 46240./(27.*x) + 205636.*x/27. + 107000.*x2/27.)*H0m1 + (448768./27. + 128./(9.*x2) + 666596./(81.*x) + 345164.*x/27. + 23072.*x2/81.)*Hm1 + (-1281076./81. + 280880./(81.*x) - 340210.*x/27. - 142996.*x2/27.)*H0 + (-25336./81. + 128./(27.*x2) + 215752./(81.*x) - 130456.*x/81. - 2996.*x2/27.)*H1 + (7996./3. + 560./(9.*x) - 776.*x/3. - 11824.*x2/27.)*H01 + (3096. + 5824./(9.*x) + 34592.*x/9. + 384.*x2)*H001 + (2096. - 1536./x - 2152.*x)*H0001 + (-32./3. + 1280./x + 1744.*x/3.)*H00m1m1 + (1872. - 3072./x - 7576.*x/3.)*H00m10 + (20128./3. + 9856./(3.*x) + 3056.*x/3.)*H0m10m1 + (-23104./3. - 31504./(9.*x) + 6984.*x + 11200.*x2/9.)*H0m1m1 + (-23720./9. - 1664./(3.*x) - 12112.*x/3. - 18880.*x2/9.)*H0m10 + (-1152. - 1600./(3.*x) - 1280.*x/3.)*H0m101 + (11200./3. + 11200./(3.*x) + 5600.*x/3.)*Hm100m1 + (-800./9. - 10352./(3.*x) + 2456.*x/9. - 256.*x2/9.)*Hm10m1 + (-434644./27. - 8800./(27.*x) - 294704.*x/27. - 10168.*x2/3.)*Hm1m1 + (84724./9. - 39688./(27.*x) + 69320.*x/9. + 69752.*x2/27.)*Hm10 + (-3904./3. - 10208./(9.*x) - 1600.*x/3. - 896.*x2/9.)*Hm101 + (-832. - 896./x - 416.*x)*Hm1001 + (312776./27. + 4288./(9.*x) - 175292.*x/27. + 11720.*x2/9.)*H00 + (-1472./3. + 1280./(3.*x) + 736.*x/3.)*H100m1 + (-2432. - 11072./(9.*x) + 528.*x - 2176.*x2/9.)*H10m1 + (49292./27. + 48224./(27.*x) - 89728.*x/27. - 22480.*x2/27.)*H10 + (944./27. + 3232./(3.*x) - 24880.*x/27. - 9680.*x2/27.)*H11 + (-14240./9. + 4880./(9.*x) + 15520.*x/9. + 64.*x2)*H101 + (1792. - 1792./x - 896.*x)*H1001 + (-2624./3. + 3904./(3.*x) + 2336.*x/3.)*H010m1 + (69632./9. - 9728./(9.*x) + 10276.*x/3. + 768.*x2)*H010 + (13232./9. + 1264./(9.*x) + 6472.*x/3. + 896.*x2/3.)*H011 + (-1280./3. - 1984./(3.*x) - 480.*x)*H0101 + (-6032./3. - 4096./(3.*x) - 1352.*x)*H0010 + (-1760. - 3328./(3.*x) - 3440.*x/3.)*H0011 + (-12224. - 7744./(3.*x) + 992.*x)*H0m1m1m1 + (8896. + 18944./(3.*x) + 7648.*x/3.)*H0m1m10 + (-6064./3. - 4992./x - 3256.*x)*H0m100 + (-15488./3. - 15488./(3.*x) - 7744.*x/3.)*Hm10m1m1 + (7744. + 7744./x + 3872.*x)*Hm10m10 + (-15296./3. - 15296./(3.*x) - 7648.*x/3.)*Hm1m10m1 + (55840./9. + 110320./(9.*x) - 6616.*x/9. + 2560.*x2/3.)*Hm1m1m1 + (17200./9. - 20768./(9.*x) + 3296.*x/9. + 512.*x2)*Hm1m10 + (1856. + 1856./x + 928.*x)*Hm1m101 + (-49048./9. - 51184./(9.*x) + 1744.*x/9. - 2944.*x2/3.)*Hm100 + (-4288./3. - 4672./(3.*x) - 2144.*x/3.)*Hm1010 + (1600./3. + 1216./(3.*x) + 800.*x/3.)*Hm1011 + (5600./9. + 44176.*x/9. + 15808.*x2/9.)*H000 + (-6080./3. + 6464./(3.*x) + 3040.*x/3.)*H10m1m1 + (1728. - 1728./x - 864.*x)*H10m10 + (31816./9. - 24976./(9.*x) + 5128.*x/9. + 1472.*x2/3.)*H100 + (-1728. + 1728./x + 864.*x)*H110m1 + (12128./9. - 22496./(9.*x) + 8408.*x/9. + 832.*x2/3.)*H110 + (-3440./3. - 880./(9.*x) + 3664.*x/3. + 448.*x2/9.)*H111 + (1792./3. - 1792./(3.*x) - 896.*x/3.)*H1101 + (1664. - 1664./x - 832.*x)*H1010 + (1408./3. - 1408./(3.*x) - 704.*x/3.)*H1011 + (-2096./3. - 6464./(3.*x) - 5720.*x/3.)*H0100 + (-1568./3. - 1344./x - 3568.*x/3.)*H0110 + (-2816./3. - 512./(3.*x) - 224.*x)*H0111 + (4096. + 4096./x + 2048.*x)*Hm1m1m1m1 + (-26368./3. - 26368./(3.*x) - 13184.*x/3.)*Hm1m1m10 + (6528. + 6528./x + 3264.*x)*Hm1m100 + (-3360. - 3328./x - 1680.*x)*Hm1000 + (2912./3. - 6320.*x/3.)*H0000 + (3616./3. - 3712./(3.*x) - 1808.*x/3.)*H1000 + (2624. - 2624./x - 1312.*x)*H1100 + (1728. - 1728./x - 864.*x)*H1110 + (-256./3. + 256./(3.*x) + 128.*x/3.)*H1111 + (-48160./9. - 18896./(9.*x) - 67096.*x/9. - 16576.*x2/9. + (2816. + 2976./x + 1408.*x)*Hm1 + (11680./3. + 1792./(3.*x) + 5392.*x/3.)*H0 + (320./3. - 224./(3.*x) - 160.*x/3.)*H1)*zeta3) + (34144./27. + 427948./(27.*x) + 93769.*x/27. + 26980.*x2/9. + (28852./3. + 16304./(3.*x) + 2842.*x)*H0m1 + (20266./3. + 2720./(9.*x) + 8492.*x/3. + 5264.*x2/9.)*Hm1 + (-49640./3. + 28640./(9.*x) - 5474.*x - 4928.*x2/3.)*H0 + (60116./9. - 31940./(9.*x) - 29254.*x/9. + 192.*x2)*H1 + (8384./3. - 2912./(3.*x) - 1168.*x)*H01 + (-34576./3. - 34576./(3.*x) - 17288.*x/3.)*Hm1m1 + (16048./3. + 15640./(3.*x) + 8024.*x/3.)*Hm10 + (10048./3. + 160./x + 8368.*x/3.)*H00 + (-4712./3. + 4664./(3.*x) + 2356.*x/3.)*H10 + (11936./3. - 11936./(3.*x) - 5968.*x/3.)*H11)*zeta4 + (-16864./3. + 174512./(9.*x) + 66868.*x/9. - 7712.*x2/9. + (544. + 400./x + 272.*x)*Hm1 + (21424./3. + 9440./(3.*x) + 10756.*x/3.)*H0 + (-6560./3. + 6512./(3.*x) + 3280.*x/3.)*H1)*zeta5 + (134713./9. + 11968./x + 69335.*x/6.)*zeta6)
           + CA * CA * CF * CF * (-8299954./729. + 1401491./(243.*x) + 15529981.*x/2916. - 565076.*x2/243. + (970277./243. + 62614./(81.*x) - 2936897.*x/243. + 2274644.*x2/729.)*H0 + (1265515./81. - 1398836./(729.*x) - 2990653.*x/243. + 548804.*x2/729.)*H1 + (139672./81. + 607100./(243.*x) + 1204882.*x/81. + 159368.*x2/243.)*H01 + (8720./27. + 32./(3.*xm1) + 1024./(3.*x) - 683804.*x/27. - 14672.*x2/81.)*H001 + (-153848./27. - 32./(3.*xm12) - 32./xm1 - 442060.*x/27. - 6848.*x2/9.)*H0001 + (-48272./9. + 16048.*x/9. - 5056.*x2/9.)*H00001 + (-1088./3. + 1184.*x)*H000001 + (8128./3. + 352.*x/3.)*H0000m10 + (21776./9. - 3376.*x/9. - 9728.*x2/9.)*H000m10 + (-256./3. + 2368.*x/3.)*H000m101 + (-23176./27. + 192680.*x/27. + 64.*x2/3. - 32./(3.*xp12) + 32./xp1)*H00m10 + (14320./3. - 19088.*x/9. - 128.*x2/9.)*H00m101 + (22880./3. + 1664.*x/3.)*H00m1001 + (-50600./81. - 32./(3.*x) + 1148672.*x/81. + 22432.*x2/81. - 32./(3.*xp1))*H0m10 + (472936./27. + 64./(3.*xm12) + 64./xm1 + 18656./(27.*x) + 1100152.*x/27. + 17728.*x2/27.)*H0m101 + (168776./9. + 10528./(9.*x) - 1700.*x - 1472.*x2/9.)*H0m1001 + (13216./3. + 2048./(3.*x) + 656.*x)*H0m10001 + (615266./81. + 512./(81.*x2) - 36560./(27.*x) + 423523.*x/81. + 1808.*x2/27.)*Hm10 + (747056./27. - 64./(3.*xm1) + 128./(3.*x2) + 367972./(81.*x) + 673516.*x/27. - 30464.*x2/81.)*Hm101 + (802988./27. + 111308./(27.*x) + 660184.*x/27. + 1088.*x2/3.)*Hm1001 + (8944. + 31552./(9.*x) + 16256.*x/3. + 640.*x2/9.)*Hm10001 + (3200./3. + 3200./(3.*x) + 1600.*x/3.)*Hm100001 + (-2570794./243. - 128./(3.*x) + 1479056.*x/243. + 113408.*x2/243.)*H00 + (-1918994./243. + 1404065./(243.*x) + 775678.*x/243. + 71744.*x2/81.)*H10 + (-355616./243. - 1189855./(243.*x) + 453061.*x/243. + 136936.*x2/81.)*H11 + (-117148./27. + 116800./(81.*x) + 26350.*x/9. + 73808.*x2/81.)*H101 + (-56756./27. + 14300./(3.*x) - 46820.*x/27. - 4864.*x2/27.)*H1001 + (16256./9. + 6928./(3.*x) - 15112.*x/9. + 448.*x2/9.)*H10001 + (-3968./3. + 3968./(3.*x) + 1984.*x/3.)*H100001 + (-462968./81. + 114896./(27.*x) + 301690.*x/81. + 19360.*x2/27.)*H010 + (-13300. + 254096./(81.*x) + 33148.*x/27. + 68672.*x2/81.)*H011 + (-57140./9. + 63536./(27.*x) - 1320.*x - 8608.*x2/9.)*H0101 + (4216./9. + 6112./(9.*x) + 30760.*x/9. + 512.*x2/9.)*H01001 + (192. + 1472./(3.*x) + 3200.*x/3.)*H010001 + (-103504./27. + 2560./(3.*x) - 19640.*x/27. - 18304.*x2/27.)*H0010 + (-123088./27. + 1536./x + 3488.*x/9. - 22240.*x2/27.)*H0011 + (10456./9. + 1408./x + 21824.*x/9. - 704.*x2/9.)*H00101 + (-8320./3. + 2048./(3.*x) + 4672.*x/3.)*H001001 + (-25528./9. + 11372.*x/9. - 5312.*x2/9.)*H00010 + (-192. + 12548.*x/9. - 832.*x2/3.)*H00011 + (-736./3. + 656.*x)*H000101 + (2864./3. + 3032.*x/3.)*H000010 + (5120./3. + 496.*x)*H000011 + (-7744./3. + 672.*x)*H000m1m10 + (1440. + 432.*x)*H000m100 + (1408./3. + 800.*x/3.)*H00m10m10 + (-52736./9. + 8512.*x/9. + 6400.*x2/9.)*H00m1m10 + (-47296./3. - 256.*x)*H00m1m101 + (48760./9. - 1480.*x/9. - 1472.*x2/3.)*H00m100 + (-1024./3. + 224.*x/3.)*H00m1010 + (128. - 640.*x/3.)*H00m1011 + (-6656./3. + 1280./x + 1664.*x/3.)*H0m100m10 + (11296./9. + 960./x + 23000.*x/9. + 2432.*x2/9.)*H0m10m10 + (-3456. + 2176./(3.*x) - 4352.*x/3.)*H0m10m101 + (-337264./27. - 7136./(27.*x) + 222176.*x/27. - 10112.*x2/27.)*H0m1m10 + (-112912./3. - 608./(3.*x) + 30904.*x/3. + 3328.*x2/9.)*H0m1m101 + (-3808. + 4480./(3.*x) - 3760.*x/3.)*H0m1m1001 + (270244./27. + 32./(3.*xm12) + 32./xm1 + 10592./(27.*x) + 382468.*x/27. + 7328.*x2/27.)*H0m100 + (-112./9. + 576./x + 8008.*x/9. + 640.*x2/9.)*H0m1010 + (-1216./9. + 4064./(3.*x) + 1648.*x/9. - 1408.*x2/9.)*H0m1011 + 128.*H0m10101 + (2144./3. + 1088./(3.*x) + 880.*x/3.)*H0m10010 + (-1024./3. - 1472./(3.*x) - 1088.*x/3.)*H0m10011 + (1856. + 1856./x + 928.*x)*Hm1000m10 + (-25312./9. + 4912./(9.*x) - 24224.*x/9. + 3200.*x2/9.)*Hm100m10 + (-1664./3. - 1664./(3.*x) - 832.*x/3.)*Hm100m101 + (2848./3. + 77080./(27.*x) + 6320.*x/9. - 3392.*x2/27.)*Hm10m10 + (-35360./3. - 68000./(9.*x) - 6144.*x + 640.*x2/9.)*Hm10m101 + (-9728./3. - 9728./(3.*x) - 4864.*x/3.)*Hm10m1001 + (-903752./81. - 128./(3.*x2) + 2240./x - 1424728.*x/81. - 56992.*x2/81.)*Hm1m10 + (-1465880./27. - 55592./(27.*x) - 1338208.*x/27. - 448.*x2)*Hm1m101 + (-116992./9. - 80992./(9.*x) - 66176.*x/9. + 832.*x2/3.)*Hm1m1001 + (-10240./3. - 10240./(3.*x) - 5120.*x/3.)*Hm1m10001 + (1743340./81. - 32./(3.*xm1) + 128./(3.*x2) + 134846./(81.*x) + 1750382.*x/81. + 3184.*x2/81.)*Hm100 + (9800./27. + 13448./(9.*x) - 31280.*x/27. + 2944.*x2/27.)*Hm1010 + (-6512./27. + 6656./(9.*x) - 58576.*x/27. + 17984.*x2/27.)*Hm1011 + (832. + 736./x + 576.*x)*Hm10101 + (128./3. + 128./(3.*x) + 64.*x/3.)*Hm101001 + (4976./3. + 14384./(9.*x) + 928.*x + 704.*x2/9.)*Hm10010 + (8608./9. + 15680./(9.*x) + 10208.*x/9. - 896.*x2/9.)*Hm10011 + (320./3. + 320./(3.*x) + 160.*x/3.)*Hm100101 + (1152. + 1152./x + 576.*x)*Hm100010 + (1024./3. + 1024./(3.*x) + 512.*x/3.)*Hm100011 + (11684./81. + 16./(3.*xm1) - 496234.*x/27. - 47312.*x2/81. + 16./(3.*xp1))*H000 + (-704. + 704./x + 352.*x)*H1000m10 + (-33664./9. + 11120./(9.*x) + 5984.*x/9. - 1408.*x2/9.)*H100m10 + (2432. - 2432./x - 1216.*x)*H100m101 + (-49520./3. + 32000./(9.*x) + 138152.*x/9. + 2432.*x2/9.)*H10m10 + (-136768./9. + 5888./(9.*x) + 76640.*x/9. + 512.*x2/9.)*H10m101 + (5888. - 5888./x - 2944.*x)*H10m1001 + (-910244./81. + 318506./(81.*x) + 352300.*x/81. + 35264.*x2/27.)*H100 + (-201332./81. - 39844./(81.*x) + 198586.*x/81. + 832.*x2)*H110 + (-273124./81. + 30856./(9.*x) + 202844.*x/81. + 105760.*x2/81.)*H111 + (-24652./9. + 85760./(27.*x) - 1312.*x/3. - 6752.*x2/27.)*H1101 + (-5968. + 9184./(3.*x) + 6832.*x/3.)*H11001 + (-320. + 320./x + 160.*x)*H110001 + (-23564./9. + 61460./(27.*x) + 1112.*x/9. - 2432.*x2/27.)*H1010 + (-67996./27. + 16648./(9.*x) + 5420.*x/27. - 7520.*x2/27.)*H1011 + (-7024./3. + 16976./(9.*x) + 4280.*x/3. - 320.*x2/9.)*H10101 + (-9472./3. + 9472./(3.*x) + 4736.*x/3.)*H101001 + (-2480. + 9040./(9.*x) + 1592.*x + 128.*x2/9.)*H10010 + (-28336./9. + 4640./(9.*x) + 23840.*x/9. + 1088.*x2/9.)*H10011 + (-1088./3. + 1088./(3.*x) + 544.*x/3.)*H100101 + (-768. + 768./x + 384.*x)*H100010 + (-256./3. + 256./(3.*x) + 128.*x/3.)*H100011 + (-2048./3. + 1024./x + 4480.*x/3.)*H0100m10 + (-131200./9. + 1024./x - 29200.*x/9. - 3584.*x2/9.)*H010m10 + (-6912. + 384./x + 896.*x)*H010m101 + (-93404./27. + 80704./(27.*x) - 44168.*x/27. - 8864.*x2/27.)*H0100 + (-143296./27. + 51472./(27.*x) - 46720.*x/27. - 24832.*x2/27.)*H0110 + (-65288./27. + 5120./(27.*x) - 1232.*x/27. - 49600.*x2/27.)*H0111 + (5960./9. + 928./(3.*x) + 9680.*x/9. + 448.*x2/3.)*H01101 + (-9056./3. + 3136./(3.*x) + 6736.*x/3.)*H011001 + (5864./9. + 5632./(9.*x) + 4988.*x/9. + 448.*x2/9.)*H01010 + (3112./9. + 3488./(9.*x) + 960.*x + 2816.*x2/9.)*H01011 + (-896. + 576./x + 576.*x)*H010101 + (-5536./3. + 2048./(3.*x) + 1840.*x/3.)*H010010 + (-6656./3. - 256./(3.*x))*H010011 + (-4736. + 1984.*x/3.)*H0010m10 + (-2488./9. + 896./x + 27908.*x/9. - 2752.*x2/3.)*H00100 + (12112./9. + 1408./x + 6304.*x/3. + 256.*x2/9.)*H00110 + (4240. + 1600./x + 32224.*x/9. + 1664.*x2/3.)*H00111 + (-1408. + 512./(3.*x) + 96.*x)*H001101 + (-1696. + 640./x + 1856.*x/3.)*H001010 + (-5216./3. + 512./(3.*x) + 496.*x/3.)*H001011 + (2208. + 2432.*x/3.)*H000100 + (-1376./3. + 400.*x)*H000110 + (-3968./3. - 640.*x/3.)*H000111 + (-3328./3. - 256.*x)*H00m1m1m10 + (-23968./3. + 320.*x/3.)*H00m1m100 + (1952. + 464.*x)*H00m1000 + (-8320./3. - 1024./x - 384.*x)*H0m10m1m10 + (-1920. + 3520./(3.*x) - 256.*x)*H0m10m100 + (-8960./3. - 2944./(3.*x) - 1280.*x/3.)*H0m1m10m10 + (208./3. - 3616./(3.*x) - 13328.*x/3. - 3584.*x2/9.)*H0m1m1m10 + (8192./3. - 5120./(3.*x) + 6784.*x/3.)*H0m1m1m101 + (-48496./3. + 5600./(9.*x) + 56500.*x/9. + 2176.*x2/3.)*H0m1m100 + (704. + 640./(3.*x) - 96.*x)*H0m1m1010 + (4032. + 2048./(3.*x) + 160.*x)*H0m1m1011 + (54800./9. + 1792./(9.*x) - 3032.*x/3. + 704.*x2/9.)*H0m1000 + (1280./3. + 640./x + 2240.*x/3.)*H0m10100 + (-896./3. + 512./(3.*x) + 128.*x/3.)*H0m10110 + (-6848./3. - 2432./(3.*x) - 928.*x/3.)*H0m10111 + (3584./3. + 3584./(3.*x) + 1792.*x/3.)*Hm100m1m10 + (-4288./3. - 4288./(3.*x) - 2144.*x/3.)*Hm100m100 + (-2816./3. - 2816./(3.*x) - 1408.*x/3.)*Hm10m10m10 + (-3072. + 4384./(9.*x) - 5120.*x/3. + 256.*x2/9.)*Hm10m1m10 + (14080./3. + 14080./(3.*x) + 7040.*x/3.)*Hm10m1m101 + (-9200./3. - 5920./(3.*x) - 7328.*x/3. + 704.*x2/3.)*Hm10m100 + (640./3. + 640./(3.*x) + 320.*x/3.)*Hm10m1010 + (7168./3. + 7168./(3.*x) + 3584.*x/3.)*Hm10m1011 + (3712./3. + 3712./(3.*x) + 1856.*x/3.)*Hm1m100m10 + (-33472./9. + 320./(9.*x) - 18368.*x/9. + 128.*x2/3.)*Hm1m10m10 + (14720./3. + 14720./(3.*x) + 7360.*x/3.)*Hm1m10m101 + (104024./27. - 6112./(3.*x) + 22744.*x/27. + 16768.*x2/27.)*Hm1m1m10 + (172000./9. + 40576./(3.*x) + 84512.*x/9. - 256.*x2/9.)*Hm1m1m101 + (10240./3. + 10240./(3.*x) + 5120.*x/3.)*Hm1m1m1001 + (-676856./27. + 28684./(9.*x) - 644164.*x/27. - 11296.*x2/27.)*Hm1m100 + (-5344./9. - 1792./x - 1760.*x/9. - 128.*x2/9.)*Hm1m1010 + (-2848./9. - 36032./(9.*x) + 2848.*x/9. - 640.*x2/9.)*Hm1m1011 + (896./3. + 896./(3.*x) + 448.*x/3.)*Hm1m10101 + (-128. - 128./x - 64.*x)*Hm1m10010 + (2816. + 2816./x + 1408.*x)*Hm1m10011 + (217528./27. - 256./(3.*x) + 207872.*x/27. - 5440.*x2/27.)*Hm1000 + (24448./3. + 24448./(3.*x) + 12224.*x/3.)*Hm1010m10 + (-192. - 368./(9.*x) - 1856.*x/3. + 1408.*x2/9.)*Hm10100 + (128./9. + 2464./(9.*x) + 160.*x/9. + 512.*x2/9.)*Hm10110 + (-5600./9. + 6848./(9.*x) - 4000.*x/9. - 896.*x2/9.)*Hm10111 + (-1024./3. - 1024./(3.*x) - 512.*x/3.)*Hm101101 + (-768. - 768./x - 384.*x)*Hm101011 + (3904./3. + 3904./(3.*x) + 1952.*x/3.)*Hm100100 + (64./3. + 64./(3.*x) + 32.*x/3.)*Hm100110 + (-5632./3. - 5632./(3.*x) - 2816.*x/3.)*Hm100111 + (-74480./27. - 16./(3.*xm12) - 16./xm1 - 233444.*x/27. - 31072.*x2/27. + 16./(3.*xp12) - 16./xp1)*H0000 + (-3584./3. + 3584./(3.*x) + 1792.*x/3.)*H100m1m10 + (2752./3. - 2752./(3.*x) - 1376.*x/3.)*H100m100 + (3584./3. - 3584./(3.*x) - 1792.*x/3.)*H10m10m10 + (-44480./9. + 60448./(9.*x) + 15616.*x/9. + 1024.*x2/9.)*H10m1m10 + (-13312. + 13312./x + 6656.*x)*H10m1m101 + (-8128. - 1136./(3.*x) + 4208.*x - 512.*x2/3.)*H10m100 + (-1664./3. + 1664./(3.*x) + 832.*x/3.)*H10m1010 + (-1024./3. + 1024./(3.*x) + 512.*x/3.)*H10m1011 + (175384./27. + 36220./(9.*x) - 234896.*x/27. + 3488.*x2/27.)*H1000 + (-6400./3. + 6400./(3.*x) + 3200.*x/3.)*H1100m10 + (-58304./9. + 36352./(9.*x) + 11200.*x/9. + 256.*x2/9.)*H110m10 + (-7424. + 7424./x + 3712.*x)*H110m101 + (11168./9. + 76532./(27.*x) - 6464.*x/9. + 6304.*x2/27.)*H1100 + (-3120. + 20576./(9.*x) - 3872.*x/9. - 4480.*x2/9.)*H1110 + (-880. - 15560./(27.*x) - 1460.*x/3. - 3328.*x2/27.)*H1111 + (-22864./9. + 6496./(3.*x) + 13328.*x/9. - 1088.*x2/9.)*H11101 + (-12928./3. + 12928./(3.*x) + 6464.*x/3.)*H111001 + (-1712./3. + 5632./(9.*x) + 896.*x + 320.*x2/9.)*H11010 + (-28496./9. + 2208./x + 17344.*x/9. - 640.*x2/9.)*H11011 + (128./3. - 128./(3.*x) - 64.*x/3.)*H110101 + (-960. + 960./x + 480.*x)*H110010 + (-1792./3. + 1792./(3.*x) + 896.*x/3.)*H110011 + (-10880./3. + 10880./(3.*x) + 5440.*x/3.)*H1010m10 + (-2224./3. - 848./x + 1152.*x - 64.*x2/3.)*H10100 + (-9328./9. + 1360./x + 7928.*x/9. - 128.*x2/9.)*H10110 + (-26960./9. + 24736./(9.*x) + 15184.*x/9. - 896.*x2/9.)*H10111 + (128./3. - 128./(3.*x) - 64.*x/3.)*H101101 + (-320. + 320./x + 160.*x)*H101010 + (320./3. - 320./(3.*x) - 160.*x/3.)*H101011 + (-1344. + 1344./x + 672.*x)*H100100 + (-448./3. + 448./(3.*x) + 224.*x/3.)*H100110 + (2048./3. - 2048./(3.*x) - 1024.*x/3.)*H100111 + (-2432./3. - 896./x + 3520.*x/3.)*H010m1m10 + (-9664./3. + 3200./(3.*x) + 1760.*x/3.)*H010m100 + (58216./9. + 12992./(9.*x) + 14048.*x/3. - 1216.*x2/3.)*H01000 + (-1664. + 1408./(3.*x) + 2880.*x)*H0110m10 + (7408./3. + 2528./(3.*x) + 20872.*x/9. - 512.*x2/3.)*H01100 + (2960./3. - 544./(9.*x) + 1864.*x/9. + 2624.*x2/9.)*H01110 + (-3408. + 16256./(9.*x) + 56.*x + 896.*x2/3.)*H01111 + (736./3. + 64./x + 336.*x)*H011101 + (-1600./3. + 704./(3.*x) + 160.*x)*H011010 + (-1024./3. + 128./(3.*x) + 320.*x)*H011011 + (-6752./3. + 4288./(3.*x) + 464.*x/3.)*H010100 + (-736./3. + 256./x + 976.*x/3.)*H010110 + (320. - 128./x + 288.*x)*H010111 + (2768. + 2048./(3.*x) + 792.*x)*H001000 + (-3808./3. + 2048./(3.*x) - 16.*x)*H001100 + (-1952. + 512./(3.*x) - 208.*x)*H001110 + (128. - 640./x - 1216.*x/3.)*H001111 + (22528./3. + 4480./(3.*x) - 256.*x/3.)*H0m1m1m1m10 + (2944./3. - 2624./x + 256.*x/3.)*H0m1m1m100 + (-7552./3. + 704./x - 1600.*x/3.)*H0m1m1000 + (2432. + 832./x + 3104.*x/3.)*H0m10000 + (5632./3. + 5632./(3.*x) + 2816.*x/3.)*Hm10m1m1m10 + (1536. + 1536./x + 768.*x)*Hm10m1m100 + (-5696./3. - 5696./(3.*x) - 2848.*x/3.)*Hm10m1000 + (1792. + 1792./x + 896.*x)*Hm1m10m1m10 + (1728. + 1728./x + 864.*x)*Hm1m10m100 + (6272./3. + 6272./(3.*x) + 3136.*x/3.)*Hm1m1m10m10 + (18080./9. - 15872./(3.*x) + 25120.*x/9. - 3584.*x2/9.)*Hm1m1m1m10 + (-16384./3. - 16384./(3.*x) - 8192.*x/3.)*Hm1m1m1m101 + (5536. + 14528./(3.*x) + 12352.*x/3. - 384.*x2)*Hm1m1m100 + (-3712./3. - 3712./(3.*x) - 1856.*x/3.)*Hm1m1m1010 + (-16384./3. - 16384./(3.*x) - 8192.*x/3.)*Hm1m1m1011 + (-15440./9. - 6176./(9.*x) - 14224.*x/9. + 832.*x2/3.)*Hm1m1000 + (-4096./3. - 4096./(3.*x) - 2048.*x/3.)*Hm1m10100 + (640. + 640./x + 320.*x)*Hm1m10110 + (8704./3. + 8704./(3.*x) + 4352.*x/3.)*Hm1m10111 + (48800./9. + 16928./(9.*x) + 22912.*x/9. + 128.*x2)*Hm10000 + (-3520. - 3520./x - 1760.*x)*Hm101000 + (128. + 128./x + 64.*x)*Hm101100 + (-512./3. - 512./(3.*x) - 256.*x/3.)*Hm101110 + (-2560./3. - 2560./(3.*x) - 1280.*x/3.)*Hm101111 + (-128. + 21728.*x/9. - 1408.*x2/3.)*H00000 + (-2048. + 2048./x + 1024.*x)*H10m1m1m10 + (-16384./3. + 16384./(3.*x) + 8192.*x/3.)*H10m1m100 + (2240. - 2240./x - 1120.*x)*H10m1000 + (11008./9. + 14176./(9.*x) - 11072.*x/9. - 1664.*x2/9.)*H10000 + (-11776./3. + 11776./(3.*x) + 5888.*x/3.)*H110m1m10 + (-10112./3. + 10112./(3.*x) + 5056.*x/3.)*H110m100 + (6080./9. - 1504./x + 4064.*x/9. - 1088.*x2/9.)*H11000 + (-5120. + 5120./x + 2560.*x)*H1110m10 + (5488./3. - 45536./(9.*x) + 1600.*x + 2048.*x2/9.)*H11100 + (-1296. + 21632./(9.*x) + 2624.*x/3. - 1088.*x2/9.)*H11110 + (-26560./9. + 29120./(9.*x) + 8960.*x/9. - 2560.*x2/9.)*H11111 + (896./3. - 896./(3.*x) - 448.*x/3.)*H111101 + (2432./3. - 2432./(3.*x) - 1216.*x/3.)*H111010 + (512./3. - 512./(3.*x) - 256.*x/3.)*H111011 + (192. - 192./x - 96.*x)*H110100 + (1792./3. - 1792./(3.*x) - 896.*x/3.)*H110110 + (1664./3. - 1664./(3.*x) - 832.*x/3.)*H110111 + (448./3. - 448./(3.*x) - 224.*x/3.)*H101000 + (448./3. - 448./(3.*x) - 224.*x/3.)*H101100 + (448. - 448./x - 224.*x)*H101110 + (1664./3. - 1664./(3.*x) - 832.*x/3.)*H101111 + (2752./3. + 3136./(3.*x) + 1280.*x/3.)*H010000 + (-4288./3. + 4928./(3.*x) - 416.*x)*H011000 + (-3680. + 2240./(3.*x) - 3920.*x/3.)*H011100 + (4576./3. - 448./x + 112.*x/3.)*H011110 + (4480./3. + 1600.*x/3.)*H011111 + (-9728./3. - 9728./(3.*x) - 4864.*x/3.)*Hm1m1m1m1m10 + (-1792./3. - 1792./(3.*x) - 896.*x/3.)*Hm1m1m1m100 + (5504./3. + 5504./(3.*x) + 2752.*x/3.)*Hm1m1m1000 + (-3200. - 3200./x - 1600.*x)*Hm1m10000 + (384. + 384./x + 192.*x)*Hm100000 + (-640. + 3008.*x/3.)*H000000 + (-1024. + 1024./x + 512.*x)*H100000 + (768. - 768./x - 384.*x)*H110000 + (1152. - 1152./x - 576.*x)*H111000 + (1408. - 1408./x - 704.*x)*H111100 + (2944./3. - 2944./(3.*x) - 1472.*x/3.)*H111110 + (243452./81. - 16./xm1 + 227572./(27.*x) + 524530.*x/9. - 17024.*x2/27. - 32./(3.*xp1) - 11456.*H00m1 + (-28168. - 3376./(9.*x) + 84736.*x/9. + 5440.*x2/9.)*H0m1 + (-1159964./27. - 27376./(27.*x) - 991828.*x/27. - 28160.*x2/27.)*Hm1 + (44740./27. + 16./xm12 + 48./xm1 + 2688./x + 263252.*x/9. + 4544.*x2/27. - 32./(3.*xp12) + 32./xp1)*H0 + (-169600./9. + 24196./(9.*x) + 44696.*x/3. + 4928.*x2/9.)*H1 + (-125536./9. - 4144./(9.*x) - 25360.*x/3. - 448.*x2)*H01 + (-3200./3. - 256./(3.*x) + 3392.*x/3.)*H001 + (-3264. - 7520./(3.*x) + 4864.*x/3.)*H0m1m1 + (-9056./3. + 1664./(3.*x) - 3536.*x/3.)*H0m10 + (4256./3. + 4256./(3.*x) + 2128.*x/3.)*Hm10m1 + (42272./3. + 44864./(3.*x) + 6016.*x + 448.*x2/3.)*Hm1m1 + (-75520./9. - 2064./x - 39632.*x/9. + 448.*x2/9.)*Hm10 + (24256./3. + 24256./(3.*x) + 12128.*x/3.)*Hm101 + (2200. - 37036.*x/9. - 384.*x2)*H00 + (-8832. + 8832./x + 4416.*x)*H10m1 + (-94000./9. + 20848./(9.*x) + 32168.*x/9. - 64.*x2)*H10 + (-15232./9. + 75968./(9.*x) - 36400.*x/9. - 448.*x2/9.)*H11 + (-2400. + 2400./x + 1200.*x)*H101 + (-2176. + 896./(3.*x) + 2592.*x)*H010 + (18880./3. - 1760./x + 11648.*x/3.)*H011 + (448./3. + 448./(3.*x) + 224.*x/3.)*Hm1m1m1 + (11872./3. + 11872./(3.*x) + 5936.*x/3.)*Hm1m10 + (6112./3. + 6112./(3.*x) + 3056.*x/3.)*Hm100 + (64./3. + 1040.*x)*H000 + (2656./3. - 2656./(3.*x) - 1328.*x/3.)*H100 + (-16736./3. + 16736./(3.*x) + 8368.*x/3.)*H110 + (-2432. + 2432./x + 1216.*x)*H111)*zeta3 + (-1344. - 5632./(3.*x) - 6496.*x/3.)*zeta32 + zeta2*(-139672./81. - 936140./(243.*x) - 260453.*x/27. - 159368.*x2/243. + (-3616./3. - 1360.*x/3.)*H000m1 + (-69328./9. + 23344.*x/9. + 3328.*x2/9.)*H00m1 + (-213856./9. - 64./(3.*xm12) - 64./xm1 - 7408./(9.*x) - 36632.*x - 22784.*x2/27.)*H0m1 + (-2693044./81. + 64./(3.*xm1) - 64./x2 - 277252./(81.*x) - 2732912.*x/81. + 656.*x2/27.)*Hm1 + (-8720./27. - 16./xm1 - 352./x + 3200084.*x/81. + 14672.*x2/81. - 16./(3.*xp1))*H0 + (-100432./81. - 64./(3.*x2) - 207520./(81.*x) + 475214.*x/81. - 102304.*x2/81.)*H1 + (2788./27. - 59968./(27.*x) - 75448.*x/27. + 20768.*x2/27.)*H01 + (-36824./9. - 1408./x - 26080.*x/9. + 3904.*x2/9.)*H001 + (-3136./3. - 992.*x)*H0001 + (45632./3. + 128.*x)*H00m1m1 + (-9760. - 752.*x)*H00m10 + (6208./3. - 3712./(3.*x) + 3776.*x/3.)*H0m10m1 + (37672. - 400./x - 37568.*x/3. - 5120.*x2/9.)*H0m1m1 + (-228728./9. - 10816./(9.*x) + 4600.*x + 896.*x2/9.)*H0m10 + (832./3. - 448./x + 1760.*x/3.)*H0m101 + (1152. + 1152./x + 576.*x)*Hm100m1 + (30752./3. + 70192./(9.*x) + 15872.*x/3. - 512.*x2/9.)*Hm10m1 + (505964./9. + 28088./(27.*x) + 449860.*x/9. + 20480.*x2/27.)*Hm1m1 + (-1013012./27. - 40256./(9.*x) - 857932.*x/27. - 7840.*x2/27.)*Hm10 + (14752./9. + 23600./(9.*x) + 2624.*x/9. - 512.*x2/9.)*Hm101 + (1472./3. + 1472./(3.*x) + 736.*x/3.)*Hm1001 + (153848./27. + 16./xm12 + 48./xm1 + 211580.*x/9. + 6848.*x2/9. - 16./(3.*xp12) + 16./xp1)*H00 + (-9088./3. + 9088./(3.*x) + 4544.*x/3.)*H100m1 + (38176./3. + 2704./x - 7648.*x)*H10m1 + (-153268./27. - 119240./(27.*x) + 244568.*x/27. + 2272.*x2/9.)*H10 + (21944./27. - 113264./(27.*x) + 23180.*x/27. - 544.*x2/9.)*H11 + (11632./3. - 4928./(3.*x) - 2280.*x + 64.*x2/3.)*H101 + (-704./3. + 704./(3.*x) + 352.*x/3.)*H1001 + (19520./3. - 832./x - 928.*x/3.)*H010m1 + (-64168./9. - 5824./(9.*x) - 56860.*x/9. - 1088.*x2/9.)*H010 + (-6272./9. - 912./x - 29672.*x/9. + 448.*x2/9.)*H011 + (6848./3. - 1088./x - 768.*x)*H0101 + (640. - 2048./(3.*x) - 1360.*x)*H0010 + (5888./3. - 512./(3.*x) - 224.*x)*H0011 + (1024. + 7360./(3.*x) - 2304.*x)*H0m1m1m1 + (9440./3. - 5248./(3.*x) + 2480.*x)*H0m1m10 + (-5856. - 1664./(3.*x) - 3376.*x/3.)*H0m100 + (-11264./3. - 11264./(3.*x) - 5632.*x/3.)*Hm10m1m1 + (13760./3. + 13760./(3.*x) + 6880.*x/3.)*Hm10m10 + (-12032./3. - 12032./(3.*x) - 6016.*x/3.)*Hm1m10m1 + (-54320./3. - 48512./(3.*x) - 23984.*x/3. - 512.*x2/3.)*Hm1m1m1 + (43136./3. + 99328./(9.*x) + 20864.*x/3. - 2432.*x2/9.)*Hm1m10 + (-6784./3. - 6784./(3.*x) - 3392.*x/3.)*Hm1m101 + (-109984./9. - 11552./(3.*x) - 63872.*x/9. + 256.*x2/9.)*Hm100 + (10304./3. + 10304./(3.*x) + 5152.*x/3.)*Hm1010 + (-2048./3. - 2048./(3.*x) - 1024.*x/3.)*Hm1011 + (48272./9. - 19424.*x/9. + 5056.*x2/9.)*H000 + (12288. - 12288./x - 6144.*x)*H10m1m1 + (-28096./3. + 28096./(3.*x) + 14048.*x/3.)*H10m10 + (-15248./3. - 17680./(9.*x) + 10072.*x/3. + 448.*x2/9.)*H100 + (16384./3. - 16384./(3.*x) - 8192.*x/3.)*H110m1 + (41296./9. - 1024./x - 24080.*x/9. - 64.*x2/9.)*H110 + (31904./9. + 480./x - 25888.*x/9. - 704.*x2/9.)*H111 + (2560./3. - 2560./(3.*x) - 1280.*x/3.)*H1101 + (5440./3. - 5440./(3.*x) - 2720.*x/3.)*H1010 + (896. - 896./x - 448.*x)*H1011 + (-4928./3. - 1856./(3.*x) - 1792.*x/3.)*H0100 + (3680. - 3904./(3.*x) - 3056.*x/3.)*H0110 + (10528./3. - 2432./(3.*x) - 880.*x/3.)*H0111 + (3840. + 3840./x + 1920.*x)*Hm1m1m1m1 + (-4928. - 4928./x - 2464.*x)*Hm1m1m10 + (15296./3. + 15296./(3.*x) + 7648.*x/3.)*Hm1m100 + (-1472./3. - 1472./(3.*x) - 736.*x/3.)*Hm1000 + (1088./3. - 3200.*x/3.)*H0000 + (5696./3. - 5696./(3.*x) - 2848.*x/3.)*H1000 + (-4096./3. + 4096./(3.*x) + 2048.*x/3.)*H1100 + (8384./3. - 8384./(3.*x) - 4192.*x/3.)*H1110 + (3968./3. - 3968./(3.*x) - 1984.*x/3.)*H1111 + (-46016./9. + 37408./(9.*x) + 73832.*x/9. - 1664.*x2/9. + (-7712./3. - 7712./(3.*x) - 3856.*x/3.)*Hm1 + (-544. + 2048./(3.*x) + 336.*x)*H0 + (-22816./3. + 22816./(3.*x) + 11408.*x/3.)*H1)*zeta3) + (-44149./9. + 16./(3.*xm12) + 16./xm1 - 326758./(27.*x) + 548293.*x/27. - 11936.*x2/27. - 28./xp12 + 84./xp1 + (-2608. + 6416./(3.*x) - 904.*x/3.)*H0m1 + (-27512./3. - 24022./(9.*x) - 4492.*x + 3200.*x2/9.)*Hm1 + (15658./9. - 1472./x - 6021.*x - 13744.*x2/9.)*H0 + (-16340./3. + 24946./(9.*x) + 5668.*x/3. + 2480.*x2/9.)*H1 + (-904. + 32./(3.*x) + 2236.*x)*H01 + (21872./3. + 21872./(3.*x) + 10936.*x/3.)*Hm1m1 + (15496./3. + 15496./(3.*x) + 7748.*x/3.)*Hm10 + (9584./3. + 1928.*x/3.)*H00 + (2536./3. - 2536./(3.*x) - 1268.*x/3.)*H10 + (-3040./3. + 3040./(3.*x) + 1520.*x/3.)*H11)*zeta4 + (-3976./9. + 39848./(9.*x) - 59302.*x/3. - 32.*x2 + (39328./3. + 39328./(3.*x) + 19664.*x/3.)*Hm1 + (-984. - 9728./(3.*x) - 3116.*x)*H0 + (39200./3. - 39200./(3.*x) - 19600.*x/3.)*H1)*zeta5 + (25570./3. - 21268./(3.*x) - 45130.*x/9.)*zeta6)
           + CA * CF * CF * CF * (2543441./324. - 41063./(6.*x) + 1378601.*x/648. - 61892.*x2/27. + (-147265./243. - 53636./(81.*x) + 7327427.*x/486. + 72328.*x2/81.)*H0 + (-707690./81. - 390160./(81.*x) + 357304.*x/27. + 45688.*x2/81.)*H1 + (-689228./243. - 31420./(27.*x) - 3824495.*x/243. - 62752.*x2/243.)*H01 + (347888./81. - 64./(3.*xm1) + 3368582.*x/81. + 6656.*x2/81.)*H001 + (55808./9. + 64./(3.*xm12) + 64./xm1 + 741580.*x/27. - 4928.*x2/27.)*H0001 + (5152./3. + 16712.*x/9. - 2560.*x2/9.)*H00001 + (4480./3. + 1664.*x/3.)*H000001 + (-12544./3. - 64.*x/3.)*H0000m10 + (-25040./9. + 2104.*x/9. + 13312.*x2/9.)*H000m10 + (-2304. - 3136.*x)*H000m101 + (4408./27. - 293704.*x/27. + 512.*x2/3. + 64./(3.*xp12) - 64./xp1)*H00m10 + (-130208./9. - 30928.*x/9.)*H00m101 + (-35392./3. - 5536.*x/3.)*H00m1001 + (574648./81. + 416./x - 1858864.*x/81. - 13952.*x2/27. + 64./(3.*xp1))*H0m10 + (-746864./27. - 128./(3.*xm12) - 128./xm1 + 448./x - 1671424.*x/27.)*H0m101 + (-291008./9. + 960./x - 11248.*x/9.)*H0m1001 + (-5248. + 256./x - 1472.*x/3.)*H0m10001 + (-69302./81. - 1792./(81.*x2) + 13232./(3.*x) - 94675.*x/27. - 6304.*x2/9.)*Hm10 + (-1174928./27. + 128./(3.*xm1) - 1664./(27.*x2) - 74392./(9.*x) - 966736.*x/27.)*Hm101 + (-1380872./27. - 285224./(27.*x) - 1111828.*x/27.)*Hm1001 + (-128512./9. - 45760./(9.*x) - 75296.*x/9.)*Hm10001 + (256./3. + 256./(3.*x) + 128.*x/3.)*Hm100001 + (-727478./243. + 1664./(27.*x) - 2325983.*x/243. + 303280.*x2/243.)*H00 + (526654./243. - 586466./(243.*x) - 564383.*x/243. + 3184.*x2/243.)*H10 + (1744304./243. - 993364./(243.*x) - 613510.*x/243. - 125248.*x2/243.)*H11 + (51064./27. + 30872./(81.*x) - 23462.*x/27. - 800.*x2/81.)*H101 + (35024./9. - 45016./(9.*x) + 5504.*x/9. + 64.*x2/3.)*H1001 + (-59312./9. - 11920./(9.*x) + 43600.*x/9.)*H10001 + (-1664./3. + 1664./(3.*x) + 832.*x/3.)*H100001 + (202340./81. - 3832./(3.*x) - 77200.*x/81. + 8032.*x2/27.)*H010 + (407968./81. - 1192./x - 292418.*x/81. - 28784.*x2/81.)*H011 + (59656./27. - 224./x + 14068.*x/27. - 1856.*x2/9.)*H0101 + (496. + 320./x - 26560.*x/9. + 256.*x2/3.)*H01001 + (-13024./3. + 512./x - 176.*x)*H010001 + (-34312./27. - 15748.*x/27. - 448.*x2)*H0010 + (7376./9. - 46268.*x/9. - 64.*x2)*H0011 + (640./3. + 464.*x + 512.*x2/3.)*H00101 + (2336./3. - 4016.*x/3.)*H001001 + (5344./9. + 1552.*x/9.)*H00010 + (4528./3. - 10472.*x/9. + 256.*x2)*H00011 + (-1600./3. + 352.*x/3.)*H000101 + (-1472./3. + 160.*x/3.)*H000010 + (-4448./3. - 208.*x)*H000011 + (14528./3. - 6880.*x/3.)*H000m1m10 + (-15584./3. - 1712.*x/3.)*H000m100 + (-768. - 1024.*x/3.)*H00m10m10 + (18688. - 43504.*x/9. - 1024.*x2/3.)*H00m1m10 + (66112./3. + 2144.*x)*H00m1m101 + (-16272. + 2608.*x/9. + 6656.*x2/9.)*H00m100 + (2944./3. - 320.*x/3.)*H00m1010 + (2624. + 1120.*x/3.)*H00m1011 + (1856. - 4352./(3.*x) - 1376.*x/3.)*H0m100m10 + (-6880./9. - 1408./x - 19312.*x/9. - 512.*x2/3.)*H0m10m10 + (27776./3. - 512./x + 8384.*x/3.)*H0m10m101 + (196928./9. - 960./x - 118856.*x/9. - 3584.*x2/9.)*H0m1m10 + (56064. - 960./x - 2288.*x)*H0m1m101 + (9440. - 896./x + 9104.*x/3.)*H0m1m1001 + (-578408./27. - 64./(3.*xm12) - 64./xm1 + 3008./(3.*x) - 727612.*x/27. + 512.*x2/3.)*H0m100 + (3712./3. + 384./x - 512.*x/3.)*H0m1010 + (52480./9. + 192./x + 10160.*x/9.)*H0m1011 + (-192. - 96.*x)*H0m10101 + (1024. + 256./x + 384.*x)*H0m10010 + (1856. + 128./x + 608.*x)*H0m10011 + (-1024. - 1024./x - 512.*x)*Hm1000m10 + (6240. + 19456./(9.*x) + 12512.*x/3. - 2048.*x2/9.)*Hm100m10 + (14848./3. + 14848./(3.*x) + 7424.*x/3.)*Hm100m101 + (-70208./27. - 119072./(27.*x) - 18664.*x/27. + 1280.*x2/9.)*Hm10m10 + (266176./9. + 145408./(9.*x) + 144128.*x/9.)*Hm10m101 + (8896. + 8896./x + 4448.*x)*Hm10m1001 + (1022632./81. + 1664./(27.*x2) - 868136./(81.*x) + 1983344.*x/81. + 19712.*x2/27.)*Hm1m10 + (2262016./27. + 306928./(27.*x) + 1977368.*x/27.)*Hm1m101 + (289408./9. + 166336./(9.*x) + 154664.*x/9.)*Hm1m1001 + (17920./3. + 17920./(3.*x) + 8960.*x/3.)*Hm1m10001 + (-2286428./81. + 64./(3.*xm1) - 1664./(27.*x2) + 263320./(81.*x) - 2599684.*x/81. - 20224.*x2/27.)*Hm100 + (336. - 2992./(3.*x) + 3608.*x/3.)*Hm1010 + (66160./9. + 4928./(3.*x) + 57088.*x/9.)*Hm1011 + (-512. - 320./x - 560.*x/3.)*Hm10101 + (1024./3. + 1024./(3.*x) + 512.*x/3.)*Hm101001 + (5696./3. + 2624./(3.*x) + 2848.*x/3.)*Hm10010 + (41920./9. + 20608./(9.*x) + 20432.*x/9.)*Hm10011 + (-704./3. - 704./(3.*x) - 352.*x/3.)*Hm100101 + (1088./3. + 1088./(3.*x) + 544.*x/3.)*Hm100010 + (512. + 512./x + 256.*x)*Hm100011 + (-69622./27. - 32./(3.*xm1) + 2527882.*x/81. + 48416.*x2/81. - 32./(3.*xp1))*H000 + (256. - 256./x - 128.*x)*H1000m10 + (40352./9. - 4096./(9.*x) - 16480.*x/9. + 2048.*x2/9.)*H100m10 + (1280./3. - 1280./(3.*x) - 640.*x/3.)*H100m101 + (26512. - 20608./(3.*x) - 22120.*x - 1024.*x2/3.)*H10m10 + (25280. - 16960./(3.*x) - 13376.*x)*H10m101 + (-6400. + 6400./x + 3200.*x)*H10m1001 + (182176./27. + 8336./(27.*x) - 144722.*x/27. - 2656.*x2/9.)*H100 + (5444./27. + 131672./(81.*x) + 982.*x/9. + 2656.*x2/81.)*H110 + (165676./27. - 82268./(27.*x) - 119708.*x/27. - 9584.*x2/27.)*H111 + (51832./27. - 86168./(27.*x) - 25928.*x/27. - 7232.*x2/27.)*H1101 + (25792./3. - 5696./x - 7760.*x/3. + 256.*x2/3.)*H11001 + (-7936./3. + 7936./(3.*x) + 3968.*x/3.)*H110001 + (-7808./27. + 6608./(27.*x) - 8528.*x/27. - 1088.*x2/9.)*H1010 + (39752./27. - 17728./(9.*x) - 32416.*x/27. - 5312.*x2/27.)*H1011 + (3088./9. - 880./(9.*x) + 2080.*x/9.)*H10101 + (11392./3. - 11392./(3.*x) - 5696.*x/3.)*H101001 + (7600./9. - 2320./(9.*x) - 2168.*x/9.)*H10010 + (28448./9. - 5792./(9.*x) - 14680.*x/9.)*H10011 + (1280./3. - 1280./(3.*x) - 640.*x/3.)*H100101 + (-128./3. + 128./(3.*x) + 64.*x/3.)*H100010 + (448./3. - 448./(3.*x) - 224.*x/3.)*H100011 + (7744./3. - 4352./(3.*x) - 3680.*x/3.)*H0100m10 + (182048./9. - 1024./x - 13312.*x/9. + 5632.*x2/9.)*H010m10 + (34688./3. - 768./x - 6976.*x/3.)*H010m101 + (1520./9. - 544./(3.*x) + 7972.*x/3. - 320.*x2/3.)*H0100 + (7448./27. + 224./(3.*x) + 27848.*x/27. - 704.*x2/3.)*H0110 + (76928./27. - 2768./(3.*x) + 31760.*x/27. + 11008.*x2/27.)*H0111 + (-5744./9. + 448./x + 520.*x/3. + 1792.*x2/9.)*H01101 + (6592./3. - 2048./(3.*x) - 2528.*x)*H011001 + (-4640./9. + 704./x + 7712.*x/9. + 256.*x2/3.)*H01010 + (-1760./3. + 192./x - 280.*x/3. + 256.*x2/3.)*H01011 + (1376./3. - 640./(3.*x) - 688.*x/3.)*H010101 + (128./3. + 896./(3.*x) + 320.*x/3.)*H010010 + (4000./3. + 256./(3.*x) - 400.*x/3.)*H010011 + (20032./3. - 4064.*x/3.)*H0010m10 + (-11776./9. + 5384.*x/9. + 3584.*x2/9.)*H00100 + (-560./3. + 584.*x/3. - 512.*x2/9.)*H00110 + (-8336./3. - 544.*x + 128.*x2/9.)*H00111 + (-896./3. - 800.*x/3.)*H001101 + (-512. + 416.*x/3.)*H001010 + (1120./3. - 1264.*x/3.)*H001011 + (-5536./3. + 784.*x)*H000100 + (-1408./3. + 512.*x/3.)*H000110 + (-1280./3. - 256.*x/3.)*H000111 + (9280./3. - 736.*x/3.)*H00m1m1m10 + (37376./3. + 640.*x)*H00m1m100 + (-14336./3. - 320.*x)*H00m1000 + (2368. + 1024./x + 1376.*x/3.)*H0m10m1m10 + (4576. - 4352./(3.*x) + 1136.*x)*H0m10m100 + (8000./3. + 1024./x + 608.*x)*H0m1m10m10 + (28096./9. + 1728./x + 30704.*x/9.)*H0m1m1m10 + (-40576./3. + 512./x - 10304.*x/3.)*H0m1m1m101 + (95776./3. - 2240./x - 20176.*x/9. - 1024.*x2/3.)*H0m1m100 + (-704. - 512./x - 96.*x)*H0m1m1010 + (-8896./3. - 256./x - 2528.*x/3.)*H0m1m1011 + (-123776./9. + 1408./x - 416.*x/3. + 1280.*x2/9.)*H0m1000 + (-256. - 256./x - 1024.*x)*H0m10100 + (1472./3. + 736.*x/3.)*H0m10110 + (448./3. + 224.*x/3.)*H0m10111 + (-3200./3. - 3200./(3.*x) - 1600.*x/3.)*Hm100m1m10 + (11200./3. + 11200./(3.*x) + 5600.*x/3.)*Hm100m100 + (1408./3. + 1408./(3.*x) + 704.*x/3.)*Hm10m10m10 + (24640./9. - 896./(9.*x) + 14480.*x/9.)*Hm10m1m10 + (-36608./3. - 36608./(3.*x) - 18304.*x/3.)*Hm10m1m101 + (48512./3. + 77824./(9.*x) + 9128.*x - 512.*x2/9.)*Hm10m100 + (128. + 128./x + 64.*x)*Hm10m1010 + (-7040./3. - 7040./(3.*x) - 3520.*x/3.)*Hm10m1011 + (-6016./3. - 6016./(3.*x) - 3008.*x/3.)*Hm1m100m10 + (33088./9. + 4864./(9.*x) + 18032.*x/9.)*Hm1m10m10 + (-37120./3. - 37120./(3.*x) - 18560.*x/3.)*Hm1m10m101 + (1664./9. + 13936./(9.*x) + 1176.*x)*Hm1m1m10 + (-128864./3. - 66848./(3.*x) - 74192.*x/3.)*Hm1m1m101 + (-39616./3. - 39616./(3.*x) - 19808.*x/3.)*Hm1m1m1001 + (1161856./27. - 8048./(27.*x) + 1069688.*x/27. + 2560.*x2/9.)*Hm1m100 + (512./3. + 2624./(3.*x) - 144.*x)*Hm1m1010 + (-59552./9. - 23648./(9.*x) - 30016.*x/9.)*Hm1m1011 + (512. + 512./x + 256.*x)*Hm1m10101 + (-3136./3. - 3136./(3.*x) - 1568.*x/3.)*Hm1m10010 + (-8768./3. - 8768./(3.*x) - 4384.*x/3.)*Hm1m10011 + (-423664./27. + 33872./(27.*x) - 414176.*x/27. - 256.*x2/9.)*Hm1000 + (-6656. - 6656./x - 3328.*x)*Hm1010m10 + (1472./3. - 224./(3.*x) + 3616.*x/3. - 256.*x2/3.)*Hm10100 + (4736./3. + 1088./x + 688.*x)*Hm10110 + (-992./3. - 480./x - 992.*x/3.)*Hm10111 + (-640./3. - 640./(3.*x) - 320.*x/3.)*Hm101101 + (-512. - 512./x - 256.*x)*Hm101010 + (-128./3. - 128./(3.*x) - 64.*x/3.)*Hm101011 + (-3520./3. - 3520./(3.*x) - 1760.*x/3.)*Hm100100 + (1088./3. + 1088./(3.*x) + 544.*x/3.)*Hm100110 + (320./3. + 320./(3.*x) + 160.*x/3.)*Hm100111 + (-69188./27. + 32./(3.*xm12) + 32./xm1 + 122662.*x/9. - 17984.*x2/27. - 32./(3.*xp12) + 32./xp1)*H0000 + (17152./3. - 17152./(3.*x) - 8576.*x/3.)*H100m1m10 + (-5888./3. + 5888./(3.*x) + 2944.*x/3.)*H100m100 + (-1280./3. + 1280./(3.*x) + 640.*x/3.)*H10m10m10 + (55424./3. - 16192./x - 24064.*x/3.)*H10m1m10 + (43136./3. - 43136./(3.*x) - 21568.*x/3.)*H10m1m101 + (24992./3. + 1152./x - 4224.*x + 512.*x2/3.)*H10m100 + (2816./3. - 2816./(3.*x) - 1408.*x/3.)*H10m1010 + (3712./3. - 3712./(3.*x) - 1856.*x/3.)*H10m1011 + (-426376./27. + 40384./(27.*x) + 352652.*x/27. + 64.*x2/3.)*H1000 + (8960./3. - 8960./(3.*x) - 4480.*x/3.)*H1100m10 + (152128./9. - 75200./(9.*x) - 74624.*x/9. + 1024.*x2/9.)*H110m10 + (43648./3. - 43648./(3.*x) - 21824.*x/3.)*H110m101 + (-47536./9. + 7040./(3.*x) + 6740.*x/9. - 704.*x2/3.)*H1100 + (5648./3. - 57160./(27.*x) - 2204.*x/9. - 1088.*x2/27.)*H1110 + (42952./27. - 31424./(27.*x) + 20680.*x/27. + 256.*x2/27.)*H1111 + (-1312./3. + 10624./(9.*x) + 232.*x - 256.*x2/9.)*H11101 + (6016. - 6016./x - 3008.*x)*H111001 + (-9152./9. + 5888./(9.*x) + 4456.*x/9. - 256.*x2/3.)*H11010 + (4064./9. + 2944./(3.*x) - 2272.*x/9. - 512.*x2/9.)*H11011 + (1088. - 1088./x - 544.*x)*H110101 + (2624./3. - 2624./(3.*x) - 1312.*x/3.)*H110010 + (1920. - 1920./x - 960.*x)*H110011 + (19712./3. - 19712./(3.*x) - 9856.*x/3.)*H1010m10 + (-5984./3. + 24352./(9.*x) + 2288.*x/3. + 512.*x2/9.)*H10100 + (-6224./9. + 304./(9.*x) + 4456.*x/9. - 512.*x2/9.)*H10110 + (5984./9. - 224./(9.*x) - 2368.*x/9. - 128.*x2/3.)*H10111 + (1024. - 1024./x - 512.*x)*H101101 + (1088./3. - 1088./(3.*x) - 544.*x/3.)*H101010 + (4160./3. - 4160./(3.*x) - 2080.*x/3.)*H101011 + (-512./3. + 512./(3.*x) + 256.*x/3.)*H100100 + (832./3. - 832./(3.*x) - 416.*x/3.)*H100110 + (896./3. - 896./(3.*x) - 448.*x/3.)*H100111 + (9472./3. + 768./x - 8576.*x/3.)*H010m1m10 + (4800. - 1280./x - 800.*x)*H010m100 + (-108784./9. + 8464.*x/9. + 128.*x2/3.)*H01000 + (20864./3. - 3328./(3.*x) - 9280.*x/3.)*H0110m10 + (-13904./9. + 448./x + 7256.*x/9. + 2048.*x2/9.)*H01100 + (-10240./9. + 832./x + 2984.*x/3. + 256.*x2/9.)*H01110 + (9536./9. - 768./x - 2776.*x/9. - 1280.*x2/9.)*H01111 + (1248. - 1792./(3.*x) - 1168.*x/3.)*H011101 + (224./3. + 512./(3.*x) + 240.*x)*H011010 + (1856. - 640./x - 1376.*x/3.)*H011011 + (-256./x + 2624.*x/3.)*H010100 + (-512./3. + 640./(3.*x) + 128.*x)*H010110 + (1216. - 1280./(3.*x) - 416.*x)*H010111 + (-5152. + 2896.*x/3.)*H001000 + (-384. + 2368.*x/3.)*H001100 + (224./3. + 112.*x/3.)*H001110 + (1184. - 304.*x/3.)*H001111 + (-13568./3. - 768./x - 1024.*x/3.)*H0m1m1m1m10 + (-18880./3. + 1664./x - 1760.*x)*H0m1m1m100 + (4128. - 4352./(3.*x) + 3568.*x/3.)*H0m1m1000 + (-2464. + 1280./(3.*x) - 752.*x/3.)*H0m10000 + (-2816./3. - 2816./(3.*x) - 1408.*x/3.)*Hm10m1m1m10 + (-20992./3. - 20992./(3.*x) - 10496.*x/3.)*Hm10m1m100 + (13760./3. + 13760./(3.*x) + 6880.*x/3.)*Hm10m1000 + (-1152. - 1152./x - 576.*x)*Hm1m10m1m10 + (-7104. - 7104./x - 3552.*x)*Hm1m10m100 + (-5248./3. - 5248./(3.*x) - 2624.*x/3.)*Hm1m1m10m10 + (-77216./9. - 8288./(9.*x) - 48592.*x/9.)*Hm1m1m1m10 + (43136./3. + 43136./(3.*x) + 21568.*x/3.)*Hm1m1m1m101 + (-228992./9. - 133184./(9.*x) - 130480.*x/9.)*Hm1m1m100 + (-640./3. - 640./(3.*x) - 320.*x/3.)*Hm1m1m1010 + (4352. + 4352./x + 2176.*x)*Hm1m1m1011 + (40928./3. + 63904./(9.*x) + 7336.*x - 512.*x2/9.)*Hm1m1000 + (7040./3. + 7040./(3.*x) + 3520.*x/3.)*Hm1m10100 + (-2560./3. - 2560./(3.*x) - 1280.*x/3.)*Hm1m10110 + (-2432./3. - 2432./(3.*x) - 1216.*x/3.)*Hm1m10111 + (-18368./3. - 10624./(9.*x) - 3576.*x + 128.*x2/9.)*Hm10000 + (2944. + 2944./x + 1472.*x)*Hm101000 + (-256./3. - 256./(3.*x) - 128.*x/3.)*Hm101100 + (-384. - 384./x - 192.*x)*Hm101110 + (1280./3. + 1280./(3.*x) + 640.*x/3.)*Hm101111 + (-6256./3. - 224.*x - 384.*x2)*H00000 + (5248./3. - 5248./(3.*x) - 2624.*x/3.)*H10m1m1m10 + (7680. - 7680./x - 3840.*x)*H10m1m100 + (-8192./3. + 8192./(3.*x) + 4096.*x/3.)*H10m1000 + (-27776./3. + 9056./(3.*x) + 4952.*x)*H10000 + (26240./3. - 26240./(3.*x) - 13120.*x/3.)*H110m1m10 + (5632. - 5632./x - 2816.*x)*H110m100 + (-10720. + 18976./(3.*x) + 5688.*x + 128.*x2/3.)*H11000 + (26752./3. - 26752./(3.*x) - 13376.*x/3.)*H1110m10 + (-7648./9. + 42080./(9.*x) - 6256.*x/9. - 256.*x2/9.)*H11100 + (-15776./9. + 512./x + 7336.*x/9. - 256.*x2/9.)*H11110 + (24800./9. - 23200./(9.*x) - 12400.*x/9. + 1280.*x2/9.)*H11111 + (896. - 896./x - 448.*x)*H111101 + (128./3. - 128./(3.*x) - 64.*x/3.)*H111010 + (4096./3. - 4096./(3.*x) - 2048.*x/3.)*H111011 + (-576. + 576./x + 288.*x)*H110100 + (512./3. - 512./(3.*x) - 256.*x/3.)*H110110 + (2816./3. - 2816./(3.*x) - 1408.*x/3.)*H110111 + (-12160./3. + 12160./(3.*x) + 6080.*x/3.)*H101000 + (-384. + 384./x + 192.*x)*H101100 + (1280./3. - 1280./(3.*x) - 640.*x/3.)*H101110 + (1664./3. - 1664./(3.*x) - 832.*x/3.)*H101111 + (-12896./3. + 512./(3.*x) + 1232.*x)*H010000 + (-12832./3. + 5648.*x/3.)*H011000 + (7808./3. - 1408./(3.*x) + 3776.*x/3.)*H011100 + (-992./3. - 256./(3.*x) - 80.*x/3.)*H011110 + (-1280./3. - 1280.*x/3.)*H011111 + (9472./3. + 9472./(3.*x) + 4736.*x/3.)*Hm1m1m1m1m10 + (26048./3. + 26048./(3.*x) + 13024.*x/3.)*Hm1m1m1m100 + (-7424. - 7424./x - 3712.*x)*Hm1m1m1000 + (10048./3. + 10048./(3.*x) + 5024.*x/3.)*Hm1m10000 + (704./3. + 704./(3.*x) + 352.*x/3.)*Hm100000 + (320. - 160.*x/3.)*H000000 + (-2752./3. + 2752./(3.*x) + 1376.*x/3.)*H100000 + (-16192./3. + 16192./(3.*x) + 8096.*x/3.)*H110000 + (-15872./3. + 15872./(3.*x) + 7936.*x/3.)*H111000 + (2816./3. - 2816./(3.*x) - 1408.*x/3.)*H111100 + (-1664./3. + 1664./(3.*x) + 832.*x/3.)*H111110 + (100612./81. + 32./xm1 - 746152./(81.*x) - 6304042.*x/81. + 42832.*x2/27. + 64./(3.*xp1) + (42080./3. + 4912.*x/3.)*H00m1 + (346832./9. - 1632./x - 32528.*x/9.)*H0m1 + (545656./9. + 67016./(9.*x) + 52116.*x)*Hm1 + (-156668./27. - 32./xm12 - 96./xm1 - 2368./x - 1230428.*x/27. - 2560.*x2/27. + 64./(3.*xp12) - 64./xp1)*H0 + (809632./27. - 81784./(9.*x) - 616784.*x/27. - 13312.*x2/27.)*H1 + (62848./3. - 352./x + 320.*x/3. + 2048.*x2/3.)*H01 + (8576./3. - 3712.*x/3.)*H001 + (-21152./3. + 832./x - 2256.*x)*H0m1m1 + (20576./3. - 256./x + 2384.*x)*H0m10 + (-23552./3. - 23552./(3.*x) - 11776.*x/3.)*Hm10m1 + (-237376./9. - 144064./(9.*x) - 135368.*x/9.)*Hm1m1 + (162272./9. + 62624./(9.*x) + 81640.*x/9. + 256.*x2/3.)*Hm10 + (-23744./3. - 23744./(3.*x) - 11872.*x/3.)*Hm101 + (-4072./9. - 10892.*x/9. + 9472.*x2/9.)*H00 + (9408. - 9408./x - 4704.*x)*H10m1 + (174640./9. - 39184./(9.*x) - 85760.*x/9. + 256.*x2/3.)*H10 + (91520./9. - 95296./(9.*x) - 32392.*x/9. - 256.*x2/9.)*H11 + (17600./3. - 17600./(3.*x) - 8800.*x/3.)*H101 + (9440. - 1152./x - 9872.*x/3.)*H010 + (1504. + 704./x - 11056.*x/3.)*H011 + (23648./3. + 23648./(3.*x) + 11824.*x/3.)*Hm1m1m1 + (-32576./3. - 32576./(3.*x) - 16288.*x/3.)*Hm1m10 + (128./3. + 128./(3.*x) + 64.*x/3.)*Hm100 + (-1952. - 6176.*x/3.)*H000 + (7232./3. - 7232./(3.*x) - 3616.*x/3.)*H100 + (12352. - 12352./x - 6176.*x)*H110 + (5216. - 5216./x - 2608.*x)*H111)*zeta3 + (504. + 3808./(3.*x) + 1908.*x)*zeta32 + zeta2*(689228./243. + 150508./(27.*x) + 2972420.*x/243. + 62752.*x2/243. + (14176./3. + 5968.*x/3.)*H000m1 + (214304./9. + 9176.*x/9. - 512.*x2/3.)*H00m1 + (1042256./27. + 128./(3.*xm12) + 128./xm1 - 928./x + 1493140.*x/27. - 1792.*x2/9.)*H0m1 + (4036100./81. - 128./(3.*xm1) + 832./(9.*x2) + 235460./(81.*x) + 3891880.*x/81. + 9856.*x2/27.)*Hm1 + (-347888./81. + 32./xm1 + 416./x - 1742482.*x/27. - 6656.*x2/81. + 32./(3.*xp1))*H0 + (358124./81. + 832./(27.*x2) + 403196./(81.*x) - 921286.*x/81. + 30368.*x2/81.)*H1 + (235736./27. + 704./x + 164216.*x/27. + 64.*x2/9.)*H01 + (27392./3. + 17576.*x/9. - 1024.*x2/3.)*H001 + (8864./3. + 3088.*x/3.)*H0001 + (-61472./3. - 6800.*x/3.)*H00m1m1 + (14752. + 2352.*x)*H00m10 + (-24224./3. + 1024./x - 7696.*x/3.)*H0m10m1 + (-490528./9. + 1824./x + 35944.*x/9.)*H0m1m1 + (378592./9. - 1152./x + 8248.*x/9. + 2048.*x2/9.)*H0m10 + (-4160./3. + 384./x - 4000.*x/3.)*H0m101 + (-16448./3. - 16448./(3.*x) - 8224.*x/3.)*Hm100m1 + (-253856./9. - 145856./(9.*x) - 136888.*x/9.)*Hm10m1 + (-2259520./27. - 286024./(27.*x) - 1961492.*x/27.)*Hm1m1 + (1703680./27. + 318424./(27.*x) + 1401116.*x/27. - 896.*x2/9.)*Hm10 + (-26176./3. - 7776./x - 3824.*x)*Hm101 + (-2624. - 2624./x - 1312.*x)*Hm1001 + (-55808./9. - 32./xm12 - 96./xm1 - 1035284.*x/27. + 4928.*x2/27. + 32./(3.*xp12) - 32./xp1)*H00 + (2432. - 2432./x - 1216.*x)*H100m1 + (-48128./3. - 7328./(3.*x) + 28096.*x/3.)*H10m1 + (217736./27. + 101848./(27.*x) - 305800.*x/27. - 1088.*x2/9.)*H10 + (-54328./27. + 107072./(27.*x) + 41804.*x/27. + 7232.*x2/27.)*H11 + (-1712. + 48./x + 1720.*x/3.)*H101 + (320./3. - 320./(3.*x) - 160.*x/3.)*H1001 + (-9984. + 1152./x + 896.*x)*H010m1 + (83120./9. - 128./x + 29560.*x/9. + 1280.*x2/9.)*H010 + (-2768./3. + 416./x + 13792.*x/9. - 1792.*x2/9.)*H011 + (-4928./3. + 2176./(3.*x) + 1376.*x/3.)*H0101 + (2176. + 832.*x)*H0010 + (-1248. + 144.*x)*H0011 + (11264. - 896./x + 3264.*x)*H0m1m1m1 + (-11584. + 2560./(3.*x) - 12832.*x/3.)*H0m1m10 + (22400./3. - 256./x + 2624.*x/3.)*H0m100 + (35200./3. + 35200./(3.*x) + 17600.*x/3.)*Hm10m1m1 + (-35840./3. - 35840./(3.*x) - 17920.*x/3.)*Hm10m10 + (35392./3. + 35392./(3.*x) + 17696.*x/3.)*Hm1m10m1 + (347984./9. + 196400./(9.*x) + 198280.*x/9.)*Hm1m1m1 + (-348928./9. - 67168./(3.*x) - 182960.*x/9. - 512.*x2/9.)*Hm1m10 + (11584./3. + 11584./(3.*x) + 5792.*x/3.)*Hm1m101 + (176768./9. + 57536./(9.*x) + 102304.*x/9.)*Hm100 + (-3456. - 3456./x - 1728.*x)*Hm1010 + (1088. + 1088./x + 544.*x)*Hm1011 + (-5152./3. - 14608.*x/9. + 2560.*x2/9.)*H000 + (-13504. + 13504./x + 6752.*x)*H10m1m1 + (28544./3. - 28544./(3.*x) - 14272.*x/3.)*H10m10 + (11952. + 16./x - 23536.*x/3.)*H100 + (-10176. + 10176./x + 5088.*x)*H110m1 + (-1984. + 16096./(9.*x) - 1672.*x/3. - 256.*x2/9.)*H110 + (-34672./9. - 720./x + 22208.*x/9. + 256.*x2/9.)*H111 + (-1664. + 1664./x + 832.*x)*H1101 + (-2240./3. + 2240./(3.*x) + 1120.*x/3.)*H1010 + (-4480./3. + 4480./(3.*x) + 2240.*x/3.)*H1011 + (6560. - 512./x - 208.*x)*H0100 + (-160./3. + 640./x + 3856.*x/3.)*H0110 + (-10528./3. + 2944./(3.*x) + 560.*x)*H0111 + (-12800. - 12800./x - 6400.*x)*Hm1m1m1m1 + (50368./3. + 50368./(3.*x) + 25184.*x/3.)*Hm1m1m10 + (-25408./3. - 25408./(3.*x) - 12704.*x/3.)*Hm1m100 + (-1408./3. - 1408./(3.*x) - 704.*x/3.)*Hm1000 + (-4480./3. - 576.*x)*H0000 + (512./3. - 512./(3.*x) - 256.*x/3.)*H1000 + (15424./3. - 15424./(3.*x) - 7712.*x/3.)*H1100 + (-2432. + 2432./x + 1216.*x)*H1110 + (-7424./3. + 7424./(3.*x) + 3712.*x/3.)*H1111 + (90064./9. - 66112./(9.*x) - 22736.*x/9. + 3968.*x2/9. + (960. + 960./x + 480.*x)*Hm1 + (-2080./3. - 768./x - 544.*x/3.)*H0 + (7744./3. - 7744./(3.*x) - 3872.*x/3.)*H1)*zeta3) + (-360487./27. - 32./(3.*xm12) - 32./xm1 + 670532./(27.*x) - 583823.*x/27. - 34160.*x2/27. + 56./xp12 - 168./xp1 + (21872./3. - 4352./(3.*x) + 3632.*x)*H0m1 + (216100./9. + 144248./(9.*x) + 94886.*x/9. - 2816.*x2/9.)*Hm1 + (-12730./9. + 1568./x - 24067.*x/9. + 14272.*x2/9.)*H0 + (35116./9. + 536./(9.*x) - 20216.*x/9. - 896.*x2/3.)*H1 + (11144./3. - 224./(3.*x) - 4364.*x/3.)*H01 + (-14688. - 14688./x - 7344.*x)*Hm1m1 + (5584./3. + 5584./(3.*x) + 2792.*x/3.)*Hm10 + (-15368./3. - 6556.*x/3.)*H00 + (5248./3. - 5248./(3.*x) - 2624.*x/3.)*H10 + (7712./3. - 7712./(3.*x) - 3856.*x/3.)*H11)*zeta4 + (63028./9. - 105200./(9.*x) + 22916.*x/3. + 8704.*x2/9. + (-25408./3. - 25408./(3.*x) - 12704.*x/3.)*Hm1 + (3592./3. + 2560./x - 1796.*x/3.)*H0 + (-13792./3. + 13792./(3.*x) + 6896.*x/3.)*H1)*zeta5 + (-29614./9. + 74540./(9.*x) + 19888.*x/3.)*zeta6)
           + CF * CF * CF * CF * (-138281./108. + 30866./(27.*x) - 21421.*x/72. + (21163./27. + 256./(27.*x) - 1999.*x/6.)*H0 + (-4588./9. + 7870./(9.*x) - 1240.*x/3.)*H1 + (-35524./9. - 256./(9.*x) + 17008.*x/3.)*H01 + (-25720./3. + 32./(3.*xm1) - 221320.*x/9.)*H001 + (-23648./3. - 32./(3.*xm12) - 32./xm1 - 50144.*x/3.)*H0001 + (-8896./3. - 6688.*x/3.)*H00001 + (-1664. - 576.*x)*H000001 + (3904./3. + 160.*x/3.)*H0000m10 + (11264./3. + 400.*x/3.)*H000m10 + (13696./3. + 6848.*x/3.)*H000m101 + (5392./3. + 13328.*x/3. - 32./(3.*xp12) + 32./xp1)*H00m10 + (11840. + 14720.*x/3.)*H00m101 + (25472./3. + 5056.*x/3.)*H00m1001 + (-13600./3. + 137192.*x/9. - 32./(3.*xp1))*H0m10 + (53248./3. + 64./(3.*xm12) + 64./xm1 + 31552.*x)*H0m101 + (61120./3. + 13376.*x/3.)*H0m1001 + (12160./3. + 2752.*x/3.)*H0m10001 + (-18344./9. + 512./(27.*x2) - 10232./(9.*x) - 42040.*x/27.)*Hm10 + (26048. - 64./(3.*xm1) + 256./(9.*x2) + 19696./(3.*x) + 175504.*x/9.)*Hm101 + (97472./3. + 8576./x + 24544.*x)*Hm1001 + (12032. + 5760./x + 20512.*x/3.)*Hm10001 + (3328./3. + 3328./(3.*x) + 1664.*x/3.)*Hm100001 + (12350./9. - 256./(9.*x) + 192160.*x/27.)*H00 + (-608./3. - 444./x + 3164.*x/3.)*H10 + (-5732./3. + 872./x + 1200.*x)*H11 + (1144./3. - 632./(3.*x) - 904.*x/3.)*H101 + (-8752./3. + 8464./(3.*x) + 128.*x/3.)*H1001 + (10528./3. + 672./x - 6896.*x/3.)*H10001 + (-256. + 256./x + 128.*x)*H100001 + (-3164./3. - 1292.*x)*H010 + (-2536./3. + 2672.*x/3.)*H011 + (-272./3. + 296.*x/3.)*H0101 + (1408./3. + 3952.*x/3.)*H01001 + (6272./3. + 448.*x/3.)*H010001 + (56. - 748.*x)*H0010 + (2256. + 10064.*x/3.)*H0011 + (128./3. - 608.*x/3.)*H00101 + (192. + 1952.*x/3.)*H001001 + (-944./3. + 496.*x/3.)*H00010 + (-256./3. + 3280.*x/3.)*H00011 + (-128./3. - 64.*x)*H000101 + (-992./3. + 80.*x)*H000010 + (64./3. + 1312.*x/3.)*H000011 + (-14848./3. + 3968.*x/3.)*H000m1m10 + (17216./3. + 1888.*x/3.)*H000m100 + (-2176./3. + 64.*x)*H00m10m10 + (-38848./3. + 2720.*x)*H00m1m10 + (-35840./3. - 5120.*x/3.)*H00m1m101 + (15040. + 1680.*x)*H00m100 + (1280./3. + 640.*x/3.)*H00m1010 + (-4864./3. - 896.*x/3.)*H00m1011 + (-4352./3. - 1280.*x/3.)*H0m100m10 + (-1472. - 1472.*x/3.)*H0m10m10 + (-19072./3. - 1728.*x)*H0m10m101 + (-42016./3. + 18688.*x/3.)*H0m1m10 + (-83776./3. - 13280.*x/3.)*H0m1m101 + (-7040. - 6080.*x/3.)*H0m1m1001 + (17680. + 32./(3.*xm12) + 32./xm1 + 17664.*x)*H0m100 + (2560./3. + 1856.*x/3.)*H0m1010 + (-3392. - 2528.*x/3.)*H0m1011 + (128. + 64.*x)*H0m10101 + (64./3. + 32.*x/3.)*H0m10010 + (-3968./3. - 1600.*x/3.)*H0m10011 + (-4096./3. - 4096./(3.*x) - 2048.*x/3.)*Hm1000m10 + (-15040./3. - 2496./x - 8608.*x/3.)*Hm100m10 + (-14080./3. - 14080./(3.*x) - 7040.*x/3.)*Hm100m101 + (-1024. + 2912./(3.*x) - 992.*x)*Hm10m10 + (-60416./3. - 10880./x - 34912.*x/3.)*Hm10m101 + (-18560./3. - 18560./(3.*x) - 9280.*x/3.)*Hm10m1001 + (-9344. - 256./(9.*x2) + 13504./(3.*x) - 129568.*x/9.)*Hm1m10 + (-44640. - 28384./(3.*x) - 36224.*x)*Hm1m101 + (-68480./3. - 12800./x - 13088.*x)*Hm1m1001 + (-13312./3. - 13312./(3.*x) - 6656.*x/3.)*Hm1m10001 + (59456./3. - 32./(3.*xm1) + 256./(9.*x2) + 1288./(3.*x) + 175048.*x/9.)*Hm100 + (7232./3. + 3776./(3.*x) + 1152.*x)*Hm1010 + (-4448. - 3424./(3.*x) - 10304.*x/3.)*Hm1011 + (384. + 256./x + 160.*x)*Hm10101 + (-512. - 512./x - 256.*x)*Hm101001 + (1024./3. + 320./x + 880.*x/3.)*Hm10010 + (-10496./3. - 1920./x - 4832.*x/3.)*Hm10011 + (256./3. + 256./(3.*x) + 128.*x/3.)*Hm100101 + (-256./3. - 256./(3.*x) - 128.*x/3.)*Hm100010 + (-768. - 768./x - 384.*x)*Hm100011 + (662./3. + 16./(3.*xm1) - 189488.*x/9. + 16./(3.*xp1))*H000 + (5120./3. - 5120./(3.*x) - 2560.*x/3.)*H1000m10 + (5696./3. - 2496./x - 2336.*x/3.)*H100m10 + (256. - 256./x - 128.*x)*H100m101 + (-30368./3. + 5888./(3.*x) + 25360.*x/3.)*H10m10 + (-32896./3. + 2944./x + 5504.*x)*H10m101 + (10240./3. - 10240./(3.*x) - 5120.*x/3.)*H10m1001 + (-7988./3. - 4024./(3.*x) + 11728.*x/3.)*H100 + (2896./3. - 712./(3.*x) - 2800.*x/3.)*H110 + (-5992./3. + 560./x + 4228.*x/3.)*H111 + (688./3. + 80./(3.*x) + 1184.*x/3.)*H1101 + (-2624. + 2368./x + 800.*x)*H11001 + (2048. - 2048./x - 1024.*x)*H110001 + (560./3. - 2192./(3.*x) - 48.*x)*H1010 + (544. - 992./(3.*x) + 344.*x)*H1011 + (1568./3. - 288./x - 224.*x)*H10101 + (-1792./3. + 1792./(3.*x) + 896.*x/3.)*H101001 + (-992./3. + 416./x + 336.*x)*H10010 + (-2048./3. + 576.*x)*H10011 + (1792./3. - 1792./(3.*x) - 896.*x/3.)*H100101 + (256./3. - 256./(3.*x) - 128.*x/3.)*H100011 + (512./3. - 1408.*x/3.)*H0100m10 + (-20800./3. + 4736.*x/3.)*H010m10 + (-13568./3. + 2944.*x/3.)*H010m101 + (-5000./3. - 1260.*x)*H0100 + (1760./3. + 144.*x)*H0110 + (-2672./3. - 696.*x)*H0111 + (224. - 1168.*x/3.)*H01101 + (-512./3. + 2432.*x/3.)*H011001 + (96. - 304.*x/3.)*H01010 + (928./3. - 240.*x)*H01011 + (704./3. - 352.*x/3.)*H010101 + (256./3. - 128.*x/3.)*H010010 + (-256. - 256.*x/3.)*H010011 + (-2176. + 1856.*x/3.)*H0010m10 + (304./3. - 1856.*x/3.)*H00100 + (160./3. + 448.*x)*H00110 + (992. - 432.*x)*H00111 + (1280./3. - 192.*x)*H001101 + (1024./3. - 704.*x/3.)*H001010 + (256. - 128.*x)*H001011 + (32./3. - 1232.*x/3.)*H000100 + (448./3. + 96.*x)*H000110 + (704. - 288.*x)*H000111 + (-3328./3. - 128.*x/3.)*H00m1m1m10 + (-8832. - 3008.*x/3.)*H00m1m100 + (15808./3. + 2912.*x/3.)*H00m1000 + (-896./3. - 64.*x)*H0m10m1m10 + (-14464./3. - 4160.*x/3.)*H0m10m100 + (-1280./3. - 128.*x)*H0m1m10m10 + (-2816./3. - 1664.*x/3.)*H0m1m1m10 + (8064. + 1472.*x)*H0m1m1m101 + (-20384. - 12176.*x/3.)*H0m1m100 + (-1280./3. - 640.*x/3.)*H0m1m1010 + (1664. + 576.*x)*H0m1m1011 + (38432./3. + 3872.*x)*H0m1000 + (2176./3. + 1856.*x/3.)*H0m10100 + (-896./3. - 448.*x/3.)*H0m10110 + (-128. - 64.*x)*H0m10111 + (768. + 768./x + 384.*x)*Hm100m1m10 + (-11776./3. - 11776./(3.*x) - 5888.*x/3.)*Hm100m100 + (-512. - 512./x - 256.*x)*Hm10m10m10 + (512./3. + 640./x + 1504.*x/3.)*Hm10m1m10 + (6400. + 6400./x + 3200.*x)*Hm10m1m101 + (-45952./3. - 8448./x - 27424.*x/3.)*Hm10m100 + (-256. - 256./x - 128.*x)*Hm10m1010 + (5120./3. + 5120./(3.*x) + 2560.*x/3.)*Hm10m1011 + (4352./3. + 4352./(3.*x) + 2176.*x/3.)*Hm1m100m10 + (-256./3. + 512./x + 1216.*x/3.)*Hm1m10m10 + (6400. + 6400./x + 3200.*x)*Hm1m10m101 + (-6080./3. - 1152./x - 4928.*x/3.)*Hm1m1m10 + (26048. + 12864./x + 16384.*x)*Hm1m1m101 + (21632./3. + 21632./(3.*x) + 10816.*x/3.)*Hm1m1m1001 + (-85520./3. - 12368./(3.*x) - 23328.*x)*Hm1m100 + (-5504./3. - 1408./x - 3200.*x/3.)*Hm1m1010 + (4544. + 2368./x + 2240.*x)*Hm1m1011 + (-256. - 256./x - 128.*x)*Hm1m10101 + (640./3. + 640./(3.*x) + 320.*x/3.)*Hm1m10010 + (6784./3. + 6784./(3.*x) + 3392.*x/3.)*Hm1m10011 + (15920. + 2560./x + 37000.*x/3.)*Hm1000 + (512./3. + 512./(3.*x) + 256.*x/3.)*Hm1010m10 + (3328./3. + 896./x + 352.*x/3.)*Hm10100 + (-2432./3. - 512./x - 992.*x/3.)*Hm10110 + (-320. - 192./x - 128.*x)*Hm10111 + (-256./3. - 256./(3.*x) - 128.*x/3.)*Hm101101 + (512./3. + 512./(3.*x) + 256.*x/3.)*Hm101010 + (2560./3. + 2560./(3.*x) + 1280.*x/3.)*Hm100100 + (-256. - 256./x - 128.*x)*Hm100110 + (-128. - 128./x - 64.*x)*Hm100111 + (-1484. - 16./(3.*xm12) - 16./xm1 - 29434.*x/3. + 16./(3.*xp12) - 16./xp1)*H0000 + (-15616./3. + 15616./(3.*x) + 7808.*x/3.)*H100m1m10 + (11776./3. - 11776./(3.*x) - 5888.*x/3.)*H100m100 + (-512. + 512./x + 256.*x)*H10m10m10 + (-41984./3. + 10240./x + 20864.*x/3.)*H10m1m10 + (-16640./3. + 16640./(3.*x) + 8320.*x/3.)*H10m1m101 + (2624./3. - 3008./x - 1216.*x/3.)*H10m100 + (-768. + 768./x + 384.*x)*H10m1011 + (6680. - 3776./(3.*x) - 15604.*x/3.)*H1000 + (1792./3. - 1792./(3.*x) - 896.*x/3.)*H1100m10 + (-24704./3. + 3456./x + 13376.*x/3.)*H110m10 + (-20224./3. + 20224./(3.*x) + 10112.*x/3.)*H110m101 + (1232. - 1792./x + 1760.*x/3.)*H1100 + (176. - 16./x - 48.*x)*H1110 + (-584. + 2528./(3.*x) - 1100.*x/3.)*H1111 + (832. - 1024./x - 2096.*x/3.)*H11101 + (-1280. + 1280./x + 640.*x)*H111001 + (512./3. + 256./x - 128.*x/3.)*H11010 + (1664./3. - 960./x - 1712.*x/3.)*H11011 + (1280./3. - 1280./(3.*x) - 640.*x/3.)*H110101 + (1408./3. - 1408./(3.*x) - 704.*x/3.)*H110010 + (256./3. - 256./(3.*x) - 128.*x/3.)*H110011 + (-2560. + 2560./x + 1280.*x)*H1010m10 + (1792./3. - 960./x + 208.*x)*H10100 + (288. + 288./x - 320.*x/3.)*H10110 + (320. - 448./x - 1408.*x/3.)*H10111 + (384. - 384./x - 192.*x)*H101101 + (1152. - 1152./x - 576.*x)*H101010 + (128. - 128./x - 64.*x)*H101011 + (768. - 768./x - 384.*x)*H100100 + (1280./3. - 1280./(3.*x) - 640.*x/3.)*H100110 + (1792./3. - 1792./(3.*x) - 896.*x/3.)*H100111 + (-11264./3. + 5632.*x/3.)*H010m1m10 + (-384. - 448.*x)*H010m100 + (5136. - 4592.*x/3.)*H01000 + (-9728./3. + 2560.*x/3.)*H0110m10 + (-352./3. - 80.*x/3.)*H01100 + (160. - 496.*x)*H01110 + (304. + 192.*x)*H01111 + (-320./3. + 32.*x/3.)*H011101 + (1024./3. - 128.*x)*H011010 + (-704./3. + 32.*x)*H011011 + (-64./3. - 544.*x)*H010100 + (1216./3. - 352.*x/3.)*H010110 + (-128. + 64.*x)*H010111 + (5792./3. - 1616.*x/3.)*H001000 + (-128. - 1088.*x/3.)*H001100 + (896./3. - 512.*x/3.)*H001110 + (-736./3. + 368.*x/3.)*H001111 + (1664. + 64.*x)*H0m1m1m1m10 + (16000./3. + 1088.*x)*H0m1m1m100 + (-15616./3. - 1792.*x)*H0m1m1000 + (2752. + 2720.*x/3.)*H0m10000 + (1024. + 1024./x + 512.*x)*Hm10m1m1m10 + (12928./3. + 12928./(3.*x) + 6464.*x/3.)*Hm10m1m100 + (-13952./3. - 13952./(3.*x) - 6976.*x/3.)*Hm10m1000 + (1280. + 1280./x + 640.*x)*Hm1m10m1m10 + (12800./3. + 12800./(3.*x) + 6400.*x/3.)*Hm1m10m100 + (1536. + 1536./x + 768.*x)*Hm1m1m10m10 + (4544. + 1344./x + 3008.*x)*Hm1m1m1m10 + (-5376. - 5376./x - 2688.*x)*Hm1m1m1m101 + (56960./3. + 10496./x + 36448.*x/3.)*Hm1m1m100 + (1024./3. + 1024./(3.*x) + 512.*x/3.)*Hm1m1m1010 + (-2560. - 2560./x - 1280.*x)*Hm1m1m1011 + (-47168./3. - 8896./x - 26464.*x/3.)*Hm1m1000 + (-5888./3. - 5888./(3.*x) - 2944.*x/3.)*Hm1m10100 + (1792./3. + 1792./(3.*x) + 896.*x/3.)*Hm1m10110 + (256. + 256./x + 128.*x)*Hm1m10111 + (20800./3. + 3008./x + 10960.*x/3.)*Hm10000 + (-256. - 256./x - 128.*x)*Hm101000 + (-256. - 256./x - 128.*x)*Hm101100 + (256./3. + 256./(3.*x) + 128.*x/3.)*Hm101110 + (-448./3. - 3728.*x/3.)*H00000 + (-3328./3. + 3328./(3.*x) + 1664.*x/3.)*H10m1m1m10 + (-4608. + 4608./x + 2304.*x)*H10m1m100 + (2304. - 2304./x - 1152.*x)*H10m1000 + (11840./3. - 1088./x - 6448.*x/3.)*H10000 + (-17152./3. + 17152./(3.*x) + 8576.*x/3.)*H110m1m10 + (-512. + 512./x + 256.*x)*H110m100 + (19072./3. - 3136./x - 9808.*x/3.)*H11000 + (-12544./3. + 12544./(3.*x) + 6272.*x/3.)*H1110m10 + (-3904./3. - 960./x + 1344.*x)*H11100 + (3776./3. - 640./x - 880.*x)*H11110 + (-2560./3. + 640./x + 1760.*x/3.)*H11111 + (-2176./3. + 2176./(3.*x) + 1088.*x/3.)*H111101 + (1792./3. - 1792./(3.*x) - 896.*x/3.)*H111010 + (-2816./3. + 2816./(3.*x) + 1408.*x/3.)*H111011 + (2944./3. - 2944./(3.*x) - 1472.*x/3.)*H110100 + (2048./3. - 2048./(3.*x) - 1024.*x/3.)*H110110 + (-2432./3. + 2432./(3.*x) + 1216.*x/3.)*H110111 + (7552./3. - 7552./(3.*x) - 3776.*x/3.)*H101000 + (768. - 768./x - 384.*x)*H101100 + (1408./3. - 1408./(3.*x) - 704.*x/3.)*H101110 + (-1664./3. + 1664./(3.*x) + 832.*x/3.)*H101111 + (5056./3. - 1120.*x/3.)*H010000 + (7360./3. - 2528.*x/3.)*H011000 + (-3712./3. - 1984.*x/3.)*H011100 + (1088./3. - 160.*x/3.)*H011110 + (-640./3. + 320.*x/3.)*H011111 + (-1024. - 1024./x - 512.*x)*Hm1m1m1m1m10 + (-2688. - 2688./x - 1344.*x)*Hm1m1m1m100 + (5888. + 5888./x + 2944.*x)*Hm1m1m1000 + (-11264./3. - 11264./(3.*x) - 5632.*x/3.)*Hm1m10000 + (2176./3. + 2176./(3.*x) + 1088.*x/3.)*Hm100000 + (-160. - 1072.*x/3.)*H000000 + (256. - 256./x - 128.*x)*H100000 + (2176. - 2176./x - 1088.*x)*H110000 + (10496./3. - 10496./(3.*x) - 5248.*x/3.)*H111000 + (-1408./3. + 1408./(3.*x) + 704.*x/3.)*H111100 + (128./3. - 128./(3.*x) - 64.*x/3.)*H111110 + (5400. - 16./xm1 + 2016./x + 363520.*x/9. - 32./(3.*xp1) + (-7808. - 3520.*x/3.)*H00m1 + (-58592./3. - 2768.*x)*H0m1 + (-31024. - 18416./(3.*x) - 25232.*x)*Hm1 + (7288. + 16./xm12 + 48./xm1 + 61160.*x/3. - 32./(3.*xp12) + 32./xp1)*H0 + (-9872. + 5488./(3.*x) + 7968.*x)*H1 + (-23936./3. + 2896.*x/3.)*H01 + (-3520./3. - 32.*x/3.)*H001 + (14144./3. + 928.*x)*H0m1m1 + (-13312./3. - 4480.*x/3.)*H0m10 + (3840. + 3840./x + 1920.*x)*Hm10m1 + (47872./3. + 8384./x + 30224.*x/3.)*Hm1m1 + (-36160./3. - 5696./x - 6368.*x)*Hm10 + (4480./3. + 4480./(3.*x) + 2240.*x/3.)*Hm101 + (9952./3. + 5992.*x/3.)*H00 + (-9856./3. + 9856./(3.*x) + 4928.*x/3.)*H10m1 + (-5600. - 224./x + 8080.*x/3.)*H10 + (-15808./3. + 4288./x + 6592.*x/3.)*H11 + (-4352./3. + 4352./(3.*x) + 2176.*x/3.)*H101 + (-8704./3. + 2176.*x/3.)*H010 + (-1280. + 4672.*x/3.)*H011 + (-2880. - 2880./x - 1440.*x)*Hm1m1m1 + (17920./3. + 17920./(3.*x) + 8960.*x/3.)*Hm1m10 + (-6656./3. - 6656./(3.*x) - 3328.*x/3.)*Hm100 + (3424./3. + 2992.*x/3.)*H000 + (-13696./3. + 13696./(3.*x) + 6848.*x/3.)*H110 + (-8384./3. + 8384./(3.*x) + 4192.*x/3.)*H111)*zeta3 + (-3904./3. - 64./(3.*x) - 2656.*x/3.)*zeta32 + zeta2*(35524./9. - 9976./(9.*x) - 195112.*x/27. + (-7040. - 4864.*x/3.)*H000m1 + (-54944./3. - 10640.*x/3.)*H00m1 + (-24752. - 64./(3.*xm12) - 64./xm1 - 85312.*x/3.)*H0m1 + (-30720. + 64./(3.*xm1) - 128./(3.*x2) - 12944./(3.*x) - 80096.*x/3.)*Hm1 + (25720./3. - 16./xm1 + 119504.*x/3. - 16./(3.*xp1))*H0 + (-15160./3. - 128./(9.*x2) - 2040./x + 67496.*x/9.)*H1 + (-6912. - 9640.*x/3.)*H01 + (-19552./3. - 3472.*x/3.)*H001 + (-2432. - 1792.*x/3.)*H0001 + (11392. + 5056.*x/3.)*H00m1m1 + (-29824./3. - 5888.*x/3.)*H00m10 + (6208. + 1696.*x)*H0m10m1 + (27456. + 12448.*x/3.)*H0m1m1 + (-24576. - 16480.*x/3.)*H0m10 + (5248./3. + 2624.*x/3.)*H0m101 + (15232./3. + 15232./(3.*x) + 7616.*x/3.)*Hm100m1 + (20224. + 11200./x + 11888.*x)*Hm10m1 + (130880./3. + 26656./(3.*x) + 106208.*x/3.)*Hm1m1 + (-38064. - 9072./x - 87800.*x/3.)*Hm10 + (19840./3. + 4864./x + 9952.*x/3.)*Hm101 + (7552./3. + 7552./(3.*x) + 3776.*x/3.)*Hm1001 + (23648./3. + 16./xm12 + 48./xm1 + 63472.*x/3. - 16./(3.*xp12) + 16./xp1)*H00 + (-8576./3. + 8576./(3.*x) + 4288.*x/3.)*H100m1 + (3968. + 2176./x - 6080.*x/3.)*H10m1 + (-2656. - 6976./(3.*x) + 4680.*x)*H10 + (784. - 1808./(3.*x) - 1216.*x)*H11 + (-608. + 608./x + 1424.*x/3.)*H101 + (-2944./3. + 2944./(3.*x) + 1472.*x/3.)*H1001 + (7936./3. - 128.*x/3.)*H010m1 + (-4672. - 848.*x/3.)*H010 + (736./3. + 112.*x)*H011 + (-256./3. + 256.*x/3.)*H0101 + (-4928./3. - 1120.*x/3.)*H0010 + (128. + 512.*x/3.)*H0011 + (-7232. - 1440.*x)*H0m1m1m1 + (8448. + 7168.*x/3.)*H0m1m10 + (-14080./3. - 896.*x)*H0m100 + (-5888. - 5888./x - 2944.*x)*Hm10m1m1 + (21632./3. + 21632./(3.*x) + 10816.*x/3.)*Hm10m10 + (-5760. - 5760./x - 2880.*x)*Hm1m10m1 + (-23776. - 12192./x - 14880.*x)*Hm1m1m1 + (80704./3. + 14784./x + 15520.*x)*Hm1m10 + (-7808./3. - 7808./(3.*x) - 3904.*x/3.)*Hm1m101 + (-40768./3. - 5760./x - 23648.*x/3.)*Hm100 + (2560./3. + 2560./(3.*x) + 1280.*x/3.)*Hm1010 + (-1408./3. - 1408./(3.*x) - 704.*x/3.)*Hm1011 + (8896./3. + 7088.*x/3.)*H000 + (4992. - 4992./x - 2496.*x)*H10m1m1 + (-11264./3. + 11264./(3.*x) + 5632.*x/3.)*H10m10 + (-15200./3. - 672./x + 3344.*x)*H100 + (11648./3. - 11648./(3.*x) - 5824.*x/3.)*H110m1 + (-4352./3. - 384./x + 1632.*x)*H110 + (1440. + 352./x - 2416.*x/3.)*H111 + (640./3. - 640./(3.*x) - 320.*x/3.)*H1101 + (-1280./3. + 1280./(3.*x) + 640.*x/3.)*H1010 + (128. - 128./x - 64.*x)*H1011 + (-8192./3. - 512.*x/3.)*H0100 + (-3712./3. - 448.*x)*H0110 + (2816./3. - 128.*x/3.)*H0111 + (4864. + 4864./x + 2432.*x)*Hm1m1m1m1 + (-25600./3. - 25600./(3.*x) - 12800.*x/3.)*Hm1m1m10 + (4864. + 4864./x + 2432.*x)*Hm1m100 + (-2816./3. - 2816./(3.*x) - 1408.*x/3.)*Hm1000 + (1664. + 1888.*x/3.)*H0000 + (1280./3. - 1280./(3.*x) - 640.*x/3.)*H1000 + (-7424./3. + 7424./(3.*x) + 3712.*x/3.)*H1100 + (-128./3. + 128./(3.*x) + 64.*x/3.)*H1110 + (3712./3. - 3712./(3.*x) - 1856.*x/3.)*H1111 + (-16672./3. + 3200./x + 1744.*x/3. + (384. + 384./x + 192.*x)*Hm1 + (-1216. - 704.*x/3.)*H0 + (3584./3. - 3584./(3.*x) - 1792.*x/3.)*H1)*zeta3) + (13290. + 16./(3.*xm12) + 16./xm1 - 36880./(3.*x) - 5374.*x/3. - 28./xp12 + 84./xp1 + (-4992. - 10064.*x/3.)*H0m1 + (-44312./3. - 10264./x - 4900.*x)*Hm1 + (12232./3. + 13966.*x/3.)*H0 + (2024. - 1448./x - 1740.*x)*H1 + (736. + 1312.*x/3.)*H01 + (37376./3. + 37376./(3.*x) + 18688.*x/3.)*Hm1m1 + (-18880./3. - 18880./(3.*x) - 9440.*x/3.)*Hm10 + (2936./3. + 6988.*x/3.)*H00 + (-4672./3. + 4672./(3.*x) + 2336.*x/3.)*H10 + (-352. + 352./x + 176.*x)*H11)*zeta4 + (-12280./3. + 9536./x + 1784.*x/3. + (-4608. - 4608./x - 2304.*x)*Hm1 + (-10064./3. + 9128.*x/3.)*H0 + (-6400. + 6400./x + 3200.*x)*H1)*zeta5 + (-84970./9. - 50696./(9.*x) - 21883.*x/9.)*zeta6)
           + d4FAonNC * (-608. + 576./x - 32.*x + (192. + 12640.*x)*H0 + (-13120. + 480./x + 12640.*x)*H1 + (-5696. - 9152.*x/3.)*H01 + (4544. - 12416.*x)*H001 + (-5248. - 17984.*x/3.)*H0001 + (-8832. + 512.*x - 1024.*x2)*H00001 - 768.*H000001 + (-512. - 1152.*x)*H0000m10 + (-5888. + 2944.*x - 2048.*x2/3.)*H000m10 + (-1024. + 2304.*x)*H000m101 + (-6656./3. + 17024.*x/3.)*H00m10 + (24320. - 21888.*x + 8192.*x2/3.)*H00m101 + (-12544. - 1152.*x)*H00m1001 + (32384./3. + 2560.*x)*H0m10 + (26240./3. - 65792.*x/3.)*H0m101 + (45696. - 3712.*x + 16384.*x2/3.)*H0m1001 + (7680. + 4096./x + 2304.*x)*H0m10001 + (24832./3. - 192./x + 24448.*x/3.)*Hm10 + (19840./3. - 8192./x + 42880.*x/3.)*Hm101 + (-22784./3. - 3328./x - 12800.*x/3.)*Hm1001 + (21504. + 37504./(3.*x) + 10368.*x + 4096.*x2/3.)*Hm10001 + (2560. + 2560./x + 1280.*x)*Hm100001 - 38720.*x*H00/3. + (-5120./3. + 5120.*x/3.)*H10 + (-10240./3. + 10240.*x/3.)*H11 + (47104./3. - 1344./x - 43072.*x/3.)*H1001 + (-1984. - 3328./(3.*x) + 5824.*x + 1024.*x2/3.)*H10001 + (-3584. + 3584./x + 1792.*x)*H100001 + (-2560./3. - 2560.*x/3.)*H010 + (-5120./3. - 5120.*x/3.)*H011 + (2368. + 448.*x - 2048.*x2/3.)*H01001 + (-11904. - 1024./x - 1856.*x)*H010001 + (-3584./3. - 11264.*x/3.)*H0010 + (-7168./3. - 22528.*x/3.)*H0011 + (7040. - 1088.*x)*H001001 + (-6272. - 1920.*x - 2048.*x2/3.)*H00010 + (-12544. - 3840.*x - 4096.*x2/3.)*H00011 + (256. + 1152.*x)*H000010 + (512. + 2304.*x)*H000011 + (2816. + 1152.*x)*H000m1m10 + (-1920. + 576.*x)*H000m100 + (-2560. - 768.*x)*H00m10m10 + (-12928. - 16384.*x - 4096.*x2/3.)*H00m1m10 + (32256. - 2304.*x)*H00m1m101 + (18624. - 2752.*x + 2048.*x2)*H00m100 + (3584. - 2304.*x)*H00m1010 + (7168. - 4608.*x)*H00m1011 + (3584. - 3072./x - 3840.*x)*H0m100m10 + (-2816. + 1280.*x)*H0m10m10 + (27648. - 12288./x - 13824.*x)*H0m10m101 + (7040./3. - 18176.*x/3.)*H0m1m10 + (-62208. + 28416.*x - 8192.*x2)*H0m1m101 + (15360. - 16384./x - 15872.*x)*H0m1m1001 + (3200. - 7936.*x)*H0m100 + (14592. + 10496.*x + 4096.*x2/3.)*H0m1010 + (29184. + 20992.*x + 8192.*x2/3.)*H0m1011 + (6144. + 2048./x + 1024.*x)*H0m10010 + (12288. + 4096./x + 2048.*x)*H0m10011 + (2560. + 1024./x + 1280.*x)*Hm1000m10 + (-10496. - 7936./x - 512.*x - 1024.*x2)*Hm100m10 + (1024. + 1024./x + 512.*x)*Hm100m101 + (-3328. + 384./x - 3712.*x)*Hm10m10 + (-10752. - 30208./x + 15360.*x - 4096.*x2)*Hm10m101 + (-8192. - 8192./x - 4096.*x)*Hm10m1001 + (-35456./3. - 6016./x - 17408.*x/3.)*Hm1m10 + (25088. + 8192./x + 16896.*x)*Hm1m101 + (-37376. - 131584./(3.*x) + 1024.*x - 16384.*x2/3.)*Hm1m1001 + (-12288. - 12288./x - 6144.*x)*Hm1m10001 + (9216. - 1088./x + 10048.*x)*Hm100 + (14848./3. + 768./x + 12544.*x/3.)*Hm1010 + (29696./3. + 1536./x + 25088.*x/3.)*Hm1011 + (1024. - 2048./x + 512.*x)*Hm101001 + (13312. + 20480./(3.*x) + 7168.*x + 2048.*x2/3.)*Hm10010 + (26624. + 40960./(3.*x) + 14336.*x + 4096.*x2/3.)*Hm10011 + (512. + 2048./x + 256.*x)*Hm100010 + (1024. + 4096./x + 512.*x)*Hm100011 - 11200.*x*H000/3. + (-3072. + 3072./x + 1536.*x)*H1000m10 + (-23168. + 51200./(3.*x) + 7808.*x - 5120.*x2/3.)*H100m10 + (17408. - 17408./x - 8704.*x)*H100m101 + (-896./3. - 2688./x + 9344.*x/3.)*H10m10 + (512. + 20224./(3.*x) - 12032.*x - 4096.*x2/3.)*H10m101 + (13312. - 13312./x - 6656.*x)*H10m1001 + (-3904./3. + 1088./x + 1024.*x/3.)*H100 + (1152. + 13568./(3.*x) - 4992.*x - 2048.*x2/3.)*H11001 + (-8192. + 8192./x + 4096.*x)*H110001 + (-2304. + 2304.*x)*H10010 + (-4608. + 4608.*x)*H10011 + (-2048. + 2048./x + 1024.*x)*H100010 + (-4096. + 4096./x + 2048.*x)*H100011 + (-5888. + 5120./x + 5248.*x)*H0100m10 + (-45952. - 8704.*x - 14336.*x2/3.)*H010m10 + (26624. + 4096./x + 5120.*x)*H010m101 + (-896./3. + 41792.*x/3.)*H0100 + (5888. + 2048./x + 2944.*x)*H011001 + (-1536. - 768.*x)*H010010 + (-3072. - 1536.*x)*H010011 + (5376. - 384.*x)*H0010m10 + (3136. + 2240.*x + 1024.*x2/3.)*H00100 + (-128. - 576.*x)*H000100 + (5120. + 1536.*x)*H00m1m1m10 + (13568. - 1920.*x)*H00m1m100 + (-3456. + 192.*x)*H00m1000 + (13824. - 6144./x - 6912.*x)*H0m10m100 + (5632. - 2560.*x)*H0m1m1m10 + (-55296. + 24576./x + 27648.*x)*H0m1m1m101 + (-33920. + 15488.*x - 4096.*x2)*H0m1m100 + (-12288. - 4096./x - 2048.*x)*H0m1m1010 + (-24576. - 8192./x - 4096.*x)*H0m1m1011 + (23360. - 1664.*x + 7168.*x2/3.)*H0m1000 + (-10752. + 1280.*x)*H0m10100 + (8192. + 8192./x + 4096.*x)*Hm100m1m10 + (-3584. - 3584./x - 1792.*x)*Hm100m100 + (-5376. - 15104./x + 7680.*x - 2048.*x2)*Hm10m100 + (-8192. - 8192./x - 4096.*x)*Hm10m1010 + (-16384. - 16384./x - 8192.*x)*Hm10m1011 + (4096. + 4096./x + 2048.*x)*Hm1m100m10 + (6656. - 768./x + 7424.*x)*Hm1m1m10 + (21504. + 60416./x - 30720.*x + 8192.*x2)*Hm1m1m101 + (16384. + 16384./x + 8192.*x)*Hm1m1m1001 + (9216. + 4480./x + 4736.*x)*Hm1m100 + (-26624. - 40960./(3.*x) - 14336.*x - 4096.*x2/3.)*Hm1m1010 + (-53248. - 81920./(3.*x) - 28672.*x - 8192.*x2/3.)*Hm1m1011 + (-8192. - 8192./x - 4096.*x)*Hm1m10010 + (-16384. - 16384./x - 8192.*x)*Hm1m10011 + (1600./3. - 1152./x + 5248.*x/3.)*Hm1000 + (17408. + 14336./x + 8704.*x)*Hm1010m10 + (-9472. - 768./x - 8704.*x)*Hm10100 + (-1536. - 3072./x - 768.*x)*Hm100100 - 1920.*x*H0000 + (3072. - 1536.*x)*H100m1m10 + (7168. - 8704./x - 3584.*x)*H100m100 + (-1024. + 4096./x + 512.*x)*H10m10m10 + (13312. + 20224./(3.*x) - 18688.*x - 4096.*x2/3.)*H10m1m10 + (-18432. + 18432./x + 9216.*x)*H10m1m101 + (-6400. + 3328.*x)*H10m100 + (4096. - 4096./x - 2048.*x)*H10m1010 + (8192. - 8192./x - 4096.*x)*H10m1011 + (1600./3. + 1152./x - 5248.*x/3.)*H1000 + (-16384. + 16384./x + 8192.*x)*H1100m10 + (-33024. + 122624./(3.*x) - 3072.*x - 14336.*x2/3.)*H110m10 + (16384. - 16384./x - 8192.*x)*H110m101 + (-44800./3. + 960./x + 41920.*x/3.)*H1100 + (-12288. + 12288./x + 6144.*x)*H1010m10 + (1728. - 6784./(3.*x) + 192.*x + 1024.*x2/3.)*H10100 + (-1024. + 1024./x + 512.*x)*H100100 + (21504. + 4096./x + 6656.*x)*H010m1m10 + (2560. - 768.*x)*H010m100 + (23360. + 1664.*x + 7168.*x2/3.)*H01000 + (9728. + 14336./x + 17152.*x)*H0110m10 + (-1600. - 5824.*x + 2048.*x2/3.)*H01100 + (-1408. - 1024./x - 704.*x)*H010100 + (-3456. - 192.*x)*H001000 + (-8576. + 320.*x)*H001100 + (-27648. + 12288./x + 13824.*x)*H0m1m1m100 + (3328. - 7168./x - 7808.*x)*H0m1m1000 + (-1152. + 3072./x + 3648.*x)*H0m10000 + (-6144. - 6144./x - 3072.*x)*Hm10m1000 + (10752. + 30208./x - 15360.*x + 4096.*x2)*Hm1m1m100 + (16384. + 16384./x + 8192.*x)*Hm1m1m1010 + (32768. + 32768./x + 16384.*x)*Hm1m1m1011 + (-18816. - 61312./(3.*x) - 768.*x - 7168.*x2/3.)*Hm1m1000 + (8192. + 8192./x + 4096.*x)*Hm1m10100 + (11328. + 9088./x + 1728.*x + 1024.*x2)*Hm10000 + (-5632. - 7168./x - 2816.*x)*Hm101000 + (5120. + 2048./x + 2560.*x)*Hm101100 - 1024.*x*H00000 + (2048. - 8192./x - 1024.*x)*H10m1m1m10 + (-10240. + 13312./x + 5120.*x)*H10m1m100 + (5632. - 7168./x - 2816.*x)*H10m1000 + (11328. - 9088./x - 1728.*x + 1024.*x2)*H10000 + (8192. - 8192./x - 4096.*x)*H110m1m10 + (4096. - 4096./x - 2048.*x)*H110m100 + (18816. - 61312./(3.*x) - 768.*x + 7168.*x2/3.)*H11000 + (-24576. + 24576./x + 12288.*x)*H1110m10 + (3456. - 13568./(3.*x) + 384.*x + 2048.*x2/3.)*H11100 + (6144. - 6144./x - 3072.*x)*H101000 + (-1152. - 3072./x - 3648.*x)*H010000 + (-3328. - 7168./x - 7808.*x)*H011000 + (-2816. - 2048./x - 1408.*x)*H011100 + (12288. + 12288./x + 6144.*x)*Hm1m1m1000 + (-6144. - 6144./x - 3072.*x)*Hm1m10000 + (1024. + 1024./x + 512.*x)*Hm100000 + (1024. - 1024./x - 512.*x)*H100000 + (6144. - 6144./x - 3072.*x)*H110000 + (12288. - 12288./x - 6144.*x)*H111000 + (-2048./3. - 4672./(3.*x) + 81632.*x/3. + (18048. - 192.*x)*H00m1 + (-64064. + 12096.*x - 22528.*x2/3.)*H0m1 + (31616./3. + 5760./x + 14336.*x/3.)*Hm1 - 48704.*x*H0/3. + (10432./3. - 1600./x - 5056.*x/3.)*H1 + (-53952. + 4608.*x - 17408.*x2/3.)*H01 + (8832. - 320.*x)*H001 + (-29184. + 22528./x + 22784.*x)*H0m1m1 + (14080. - 9728./x - 11136.*x)*H0m10 + (8192. + 8192./x + 4096.*x)*Hm10m1 + (42752. + 176896./(3.*x) - 8704.*x + 22528.*x2/3.)*Hm1m1 + (-24448. - 81152./(3.*x) + 2432.*x - 9728.*x2/3.)*Hm10 + (10752. + 16896./x + 5376.*x)*Hm101 + (-18944. + 22016./x + 9472.*x)*H10m1 + (-30080. + 81152./(3.*x) + 1664.*x - 9728.*x2/3.)*H10 + (-52224. + 152192./(3.*x) + 7296.*x - 17408.*x2/3.)*H11 + (-18432. + 18432./x + 9216.*x)*H101 + (11008. + 9728./x + 10624.*x)*H010 + (512. + 17408./x + 18688.*x)*H011 + (-16384. - 16384./x - 8192.*x)*Hm1m1m1 + (8192. + 8192./x + 4096.*x)*Hm1m10 + (1536. + 3072./x + 768.*x)*Hm100 + (1536. - 3072./x - 768.*x)*H100 + (-10240. + 10240./x + 5120.*x)*H110 + (-36864. + 36864./x + 18432.*x)*H111)*zeta3 + (-960. + 128./x + 1440.*x)*zeta32 + zeta2*(5696. - 192./x + 11200.*x + (2432. - 1728.*x)*H000m1 + (-30784. + 13696.*x - 10240.*x2/3.)*H00m1 + (-22720./3. + 56704.*x/3.)*H0m1 + (-37568./3. + 5184./x - 51584.*x/3.)*Hm1 + (-4544. + 14976.*x)*H0 + (-17728./3. + 3008./x + 8704.*x/3.)*H1 + (3520./3. + 9088.*x/3.)*H01 + (-6464. + 8192.*x - 2048.*x2/3.)*H001 + (1408. - 576.*x)*H0001 + (-29696. + 3072.*x)*H00m1m1 + (13952. + 960.*x)*H00m10 + (-27648. + 12288./x + 13824.*x)*H0m10m1 + (65024. - 29696.*x + 8192.*x2)*H0m1m1 + (-70080. + 8704.*x - 23552.*x2/3.)*H0m10 + (-10752. + 2048./x + 3328.*x)*H0m101 + (3072. + 3072./x + 1536.*x)*Hm100m1 + (10752. + 30208./x - 15360.*x + 4096.*x2)*Hm10m1 + (-21760. - 8576./x - 13184.*x)*Hm1m1 + (17344./3. + 4864./x + 2560.*x/3.)*Hm10 + (-6656. + 10112./(3.*x) - 9344.*x + 2048.*x2/3.)*Hm101 + (-1536. - 768.*x)*Hm1001 + (5248. + 35008.*x/3.)*H00 + (-15872. + 17408./x + 7936.*x)*H100m1 + (6144. - 10112./(3.*x) + 2688.*x + 2048.*x2/3.)*H10m1 + (-52544./3. - 192./x + 53312.*x/3.)*H10 + (-3328. - 384./x + 3712.*x)*H11 + (-4096. + 4096./x + 2048.*x)*H1001 + (-15872. - 2048./x - 1792.*x)*H010m1 + (-26752. - 5440.*x - 5120.*x2/3.)*H010 + (-2816. - 1280.*x)*H011 + (-5632. + 1280.*x)*H0010 + (-2560. + 768.*x)*H0011 + (55296. - 24576./x - 27648.*x)*H0m1m1m1 + (-20224. + 23552./x + 24448.*x)*H0m1m10 + (-8832. - 8192./x - 6848.*x)*H0m100 + (14336. + 14336./x + 7168.*x)*Hm10m10 + (-21504. - 60416./x + 30720.*x - 8192.*x2)*Hm1m1m1 + (53888. + 192896./(3.*x) - 2560.*x + 23552.*x2/3.)*Hm1m10 + (4096. + 4096./x + 2048.*x)*Hm1m101 + (-38336. - 75008./(3.*x) - 14528.*x - 8192.*x2/3.)*Hm100 + (8192. + 11264./x + 4096.*x)*Hm1010 + (1024. + 4096./x + 512.*x)*Hm1011 + (8832. + 2432.*x + 1024.*x2)*H000 + (19456. - 22528./x - 9728.*x)*H10m1m1 + (-22528. + 22528./x + 11264.*x)*H10m10 + (-14848. + 40832./(3.*x) - 1664.*x - 5120.*x2/3.)*H100 + (-12288. + 12288./x + 6144.*x)*H110m1 + (-17664. + 47744./(3.*x) + 3456.*x - 5120.*x2/3.)*H110 + (-6144. + 6144./x + 3072.*x)*H1010 + (10752. + 5120./x + 6400.*x)*H0100 + (-1024. + 5120./x + 5632.*x)*H0110 + (-28672. - 28672./x - 14336.*x)*Hm1m1m10 + (22528. + 22528./x + 11264.*x)*Hm1m100 + (-2816. - 3584./x - 1408.*x)*Hm1000 + (768. - 1152.*x)*H0000 + (3328. - 2560./x - 1664.*x)*H1000 + (-2048. + 2048./x + 1024.*x)*H1100 + (-12288. + 12288./x + 6144.*x)*H1110 + (-54144. + 7552./x - 10240.*x - 6144.*x2 + (15616. + 11776./x + 7808.*x)*Hm1 + (3072./x + 6784.*x)*H0 + (-25856. + 25088./x + 12928.*x)*H1)*zeta3) + (-5440. + 5296./x - 101344.*x/3. + (54624. + 512./x - 7344.*x)*H0m1 + (46512. + 31472./(3.*x) + 44256.*x + 512.*x2/3.)*Hm1 + (-34560. - 16976.*x - 3840.*x2)*H0 + (-42048. + 97264./(3.*x) + 11760.*x - 11008.*x2/3.)*H1 + (-3008. + 11008./x + 10016.*x)*H01 + (-39936. - 39936./x - 19968.*x)*Hm1m1 + (14144. + 17408./x + 7072.*x)*Hm10 + 3840.*x*H00 + (-5248. + 5632./x + 2624.*x)*H10 + (-23040. + 23040./x + 11520.*x)*H11)*zeta4 + (-2080./3. + 12352./(3.*x) - 108784.*x/3. + 1280.*x2/3. + (11520. + 14976./x + 5760.*x)*Hm1 + 6880.*x*H0 + (16640. - 16256./x - 8320.*x)*H1)*zeta5 + (-27832./3. - 1984./x + 31012.*x/3.)*zeta6)
           + CA * CA * CF * _nf * (1571336./81. - 4900955./(243.*x) - 1514470.*x/243. + 476380.*x2/81. + (-4406788./243. - 2730688./(729.*x) - 645200.*x/243. - 3409136.*x2/729.)*H0 + (-198796./243. + 676066./(243.*x) - 162104.*x/243. + 20896.*x2/243.)*H1 + (-10388./27. + 74816./(81.*x) + 178412.*x/81. - 225800.*x2/243.)*H01 + (84208./27. + 32864./(81.*x) + 157840.*x/81. + 54896.*x2/81.)*H001 + (-51424./27. - 12056.*x/27. - 3424.*x2/27.)*H0001 + (-688./9. + 8.*x/3.)*H00001 + (-96. + 176.*x/3.)*H000001 + (-640./3. + 32.*x/3.)*H0000m10 + (-9248./9. - 2032.*x/9.)*H000m10 + (-1216./3. + 544.*x/3.)*H000m101 + (1888./3. + 832./(9.*x) + 10640.*x/27. + 2624.*x2/27.)*H00m10 + (128. - 256./(3.*x) - 6848.*x/9.)*H00m101 + (32./3. + 16.*x/3.)*H00m1001 + (-37184./9. + 95056./(81.*x) - 171368.*x/81. - 52672.*x2/81.)*H0m10 + (-2560. - 2048./(3.*x) + 43952.*x/27. + 128.*x2/9.)*H0m101 + (8752./9. + 2048./(9.*x) - 32.*x)*H0m1001 + (-256./3. + 128.*x/3.)*H0m10001 + (437936./81. - 128./(27.*x2) + 1176220./(243.*x) + 110956.*x/81. + 405760.*x2/243.)*Hm10 + (-292784./81. + 128./(27.*x2) - 6616./(9.*x) - 212920.*x/81. - 28288.*x2/81.)*Hm101 + (-9328./27. - 10240./(9.*x) - 128.*x/27. + 256.*x2/27.)*Hm1001 + (896./3. + 1280./(3.*x) + 256.*x/3.)*Hm10001 + (533240./81. - 29920./(81.*x) + 159368.*x/81. + 230288.*x2/243.)*H00 + (-821960./243. + 460916./(243.*x) + 453304.*x/243. - 74384.*x2/81.)*H10 + (-389404./243. + 19588./(81.*x) + 198656.*x/243. - 147848.*x2/243.)*H11 + (1952./27. + 27448./(81.*x) + 4696.*x/27. + 11888.*x2/81.)*H101 + (-1664./3. + 5072./(27.*x) + 2528.*x/9. - 992.*x2/27.)*H1001 + (-352./9. + 352./(9.*x) + 176.*x/9.)*H10001 + (10016./9. + 39920./(81.*x) + 4208.*x/9. + 48656.*x2/81.)*H010 + (-25768./81. + 71552./(81.*x) - 6148.*x/81. + 5456.*x2/9.)*H011 + (9776./27. - 7904./(27.*x) - 7064.*x/27. - 2336.*x2/27.)*H0101 + (944./9. + 128./x - 656.*x/3.)*H01001 + (-43072./27. - 14464./(27.*x) - 496.*x - 3200.*x2/27.)*H0010 + (-30704./27. - 352./x - 7184.*x/9. - 544.*x2/3.)*H0011 + (80./3. + 640./(3.*x) + 560.*x/3.)*H00101 + (-704./3. + 352.*x/3.)*H001001 + (1408./9. - 352.*x/3.)*H00010 + (3104./9. + 544.*x/9.)*H00011 + (64./3. + 32.*x/3.)*H000101 + (-96. + 48.*x)*H000010 + (-32. + 16.*x)*H000011 + (512. + 256.*x)*H000m1m10 + (-2656./3. - 176.*x/3.)*H000m100 + (832./3. + 416.*x/3.)*H00m10m10 + (-128./3. + 256./(3.*x) - 4304.*x/9.)*H00m1m10 + (64./3. + 32.*x/3.)*H00m1m101 + (-4448./9. - 512./(3.*x) - 3208.*x/9.)*H00m100 + (-64./3. - 32.*x/3.)*H00m1010 + (-1280./3. + 128./(9.*x) - 256.*x)*H0m10m10 + (90944./27. - 3584./(27.*x) - 19744.*x/27. + 320.*x2/27.)*H0m1m10 + (-15904./9. + 128./(3.*x) + 3776.*x/9.)*H0m1m101 + (-89312./27. - 37696./(27.*x) + 14264.*x/27. + 224.*x2/27.)*H0m100 + (3104./9. + 256./(3.*x) + 512.*x/9.)*H0m1010 + (7808./9. + 640./(3.*x) + 128.*x/3.)*H0m1011 + (-640./9. - 640./(9.*x) - 320.*x/9.)*Hm100m10 + (37952./27. + 30176./(27.*x) + 22240.*x/27. + 64.*x2)*Hm10m10 + (-4352./9. - 4352./(9.*x) - 2176.*x/9.)*Hm10m101 + (-1328./27. - 128./(27.*x2) - 185936./(81.*x) + 7264.*x/9. - 16256.*x2/81.)*Hm1m10 + (34912./27. + 70880./(27.*x) - 2656.*x/27. + 3328.*x2/27.)*Hm1m101 + (-8608./9. - 8608./(9.*x) - 4304.*x/9.)*Hm1m1001 + (-185776./27. + 128./(27.*x2) - 148556./(81.*x) - 43684.*x/9. - 35264.*x2/81.)*Hm100 + (160./3. - 3968./(27.*x) + 320.*x/9. + 256.*x2/27.)*Hm1010 + (8000./27. - 7328./(27.*x) + 8224.*x/27. + 512.*x2/27.)*Hm1011 + (1472./9. + 1472./(9.*x) + 736.*x/9.)*Hm10101 + (896./3. + 896./(3.*x) + 448.*x/3.)*Hm10010 + (5824./9. + 5824./(9.*x) + 2912.*x/9.)*Hm10011 + (-68528./81. + 342148.*x/81. + 37696.*x2/81.)*H000 + (320. - 320./x - 160.*x)*H100m10 + (2272./3. - 320./(27.*x) - 4432.*x/9. + 896.*x2/27.)*H10m10 + (3328./9. - 3328./(9.*x) - 1664.*x/9.)*H10m101 + (112936./81. - 3796./(3.*x) - 42788.*x/81. + 15296.*x2/81.)*H100 + (-9952./27. + 26824./(81.*x) + 17944.*x/27. + 8336.*x2/81.)*H110 + (-53888./81. + 27304./(27.*x) + 27400.*x/81. - 1840.*x2/81.)*H111 + (25552./27. - 7904./(9.*x) - 14720.*x/27. + 992.*x2/27.)*H1101 + (64./9. - 64./(9.*x) - 32.*x/9.)*H11001 + (1712./3. - 19952./(27.*x) - 3232.*x/9. + 128.*x2/27.)*H1010 + (21008./27. - 2720./(3.*x) - 9712.*x/27. + 1120.*x2/27.)*H1011 + (-2528./9. + 2528./(9.*x) + 1264.*x/9.)*H10101 + (-1088./9. + 1088./(9.*x) + 544.*x/9.)*H10010 + (-1952./9. + 1952./(9.*x) + 976.*x/9.)*H10011 + (608./3. - 1024./(9.*x) + 544.*x/3.)*H010m10 + (-16232./27. - 3872./(9.*x) - 44200.*x/27. - 704.*x2/27.)*H0100 + (304./9. - 928./(3.*x) - 10136.*x/27. - 896.*x2/9.)*H0110 + (34208./27. - 15584./(27.*x) - 1120.*x/27. - 1216.*x2/27.)*H0111 + (-336. + 512./(3.*x) + 800.*x/9.)*H01101 + (-2192./9. + 448./(3.*x) - 64.*x/9.)*H01010 + (-1264./3. + 1408./(9.*x) - 352.*x/9.)*H01011 + (704./3. - 352.*x/3.)*H0010m10 + (512./9. + 256./(3.*x) + 2552.*x/9.)*H00100 + (608./9. + 640./(3.*x) + 2608.*x/9.)*H00110 + (-1408./3. + 832./(3.*x) + 1504.*x/9.)*H00111 + (128./3. - 64.*x/3.)*H001101 + (-160./3. + 80.*x/3.)*H001010 + (352./3. - 16.*x)*H000100 + (-64./3. - 32.*x/3.)*H000110 + (-128./3. - 64.*x/3.)*H00m1m1m10 + (480. + 240.*x)*H00m1m100 + (-480. - 240.*x)*H00m1000 + (12064./9. + 128./x - 896.*x/9.)*H0m1m1m10 + (-8096./9. - 640./(9.*x) - 1312.*x/3.)*H0m1m100 + (-400./9. - 64./x + 4976.*x/9.)*H0m1000 + (256./3. - 128.*x/3.)*H0m10100 + (1216./3. + 1216./(3.*x) + 608.*x/3.)*Hm10m1m10 + (-5216./9. - 5216./(9.*x) - 2608.*x/9.)*Hm10m100 + (1216./3. + 1216./(3.*x) + 608.*x/3.)*Hm1m10m10 + (-29216./27. - 50176./(27.*x) - 4288.*x/27. - 3008.*x2/27.)*Hm1m1m10 + (7360./9. + 7360./(9.*x) + 3680.*x/9.)*Hm1m1m101 + (23168./9. + 61712./(27.*x) + 13424.*x/9. + 1952.*x2/27.)*Hm1m100 + (-448. - 448./x - 224.*x)*Hm1m1010 + (-2560./3. - 2560./(3.*x) - 1280.*x/3.)*Hm1m1011 + (-55760./27. - 27680./(27.*x) - 40600.*x/27. - 128.*x2/3.)*Hm1000 + (896./9. - 256./(9.*x) + 1024.*x/9.)*Hm10100 + (1088./9. + 1088./(9.*x) + 544.*x/9.)*Hm10110 + (1408./9. + 1408./(9.*x) + 704.*x/9.)*Hm10111 + (33920./27. - 26800.*x/27. - 256.*x2/27.)*H0000 + (-3712./9. + 3712./(9.*x) + 1856.*x/9.)*H10m1m10 + (3904./9. - 3904./(9.*x) - 1952.*x/9.)*H10m100 + (-14104./27. + 608./(9.*x) + 9248.*x/27. - 512.*x2/27.)*H1000 + (1792./9. - 1792./(9.*x) - 896.*x/9.)*H110m10 + (47072./27. + 128./(9.*x) - 47680.*x/27. - 704.*x2/27.)*H1100 + (5344./9. - 6256./(9.*x) - 3296.*x/9. + 128.*x2/9.)*H1110 + (5248./9. - 18320./(27.*x) - 560.*x/3. + 1472.*x2/27.)*H1111 + (-608./3. + 608./(3.*x) + 304.*x/3.)*H11101 + (-2720./9. + 2720./(9.*x) + 1360.*x/9.)*H11010 + (-1792./9. + 1792./(9.*x) + 896.*x/9.)*H11011 + (-128. + 128./x + 64.*x)*H10100 + (-896./3. + 896./(3.*x) + 448.*x/3.)*H10110 + (-640./3. + 640./(3.*x) + 320.*x/3.)*H10111 + (608./9. - 64./(9.*x) - 2008.*x/9.)*H01000 + (7040./9. + 896./(9.*x) + 2528.*x/3.)*H01100 + (-352. + 2048./(9.*x) + 800.*x/9.)*H01110 + (-3520./9. + 64./x - 448.*x/9.)*H01111 + (-224. + 112.*x)*H001000 + (1472./3. - 736.*x/3.)*H001100 + (-128./3. + 64.*x/3.)*H001110 + (-1600./3. - 1600./(3.*x) - 800.*x/3.)*Hm1m1m1m10 + (9280./9. + 9280./(9.*x) + 4640.*x/9.)*Hm1m1m100 + (-4000./9. - 4000./(9.*x) - 2000.*x/9.)*Hm1m1000 + (-640./3. - 736.*x/9.)*H00000 + (-256./9. + 256./(9.*x) + 128.*x/9.)*H10000 + (160./9. - 160./(9.*x) - 80.*x/9.)*H11000 + (-1664./9. + 1664./(9.*x) + 832.*x/9.)*H11100 + (-2144./9. + 2144./(9.*x) + 1072.*x/9.)*H11110 + (-320./9. + 320./(9.*x) + 160.*x/9.)*H11111 + 32.*x*H000000 + (-231056./81. + 258248./(81.*x) - 326492.*x/81. - 112384.*x2/81. + (64./3. + 32.*x/3.)*H00m1 + (-21488./9. - 1664./(9.*x) + 2896.*x/9.)*H0m1 + (34480./27. + 79664./(27.*x) - 4144.*x/27. + 3328.*x2/27.)*Hm1 + (108928./27. + 4352./(9.*x) + 119008.*x/27. + 4192.*x2/9.)*H0 + (-1216./9. - 23344./(27.*x) + 7144.*x/9. + 1888.*x2/27.)*H1 + (-1840./3. - 4864./(9.*x) - 5872.*x/9.)*H01 + (-32. + 16.*x)*H001 + (-256./3. + 128.*x/3.)*H0m10 + (11936./9. + 11936./(9.*x) + 5968.*x/9.)*Hm1m1 + (-864. - 736./x - 496.*x)*Hm10 + (-11744./9. - 4144.*x/3.)*H00 + (1984./3. - 1984./(3.*x) - 992.*x/3.)*H10 + (-800./9. + 800./(9.*x) + 400.*x/9.)*H11 + 96.*x*H000)*zeta3 + (-296./3. - 132.*x)*zeta32 + zeta2*(10388./27. + 951772./(243.*x) - 67456.*x/81. + 225800.*x2/243. + (1984./3. - 160.*x/3.)*H000m1 + (-448./3. + 128./x + 4696.*x/9.)*H00m1 + (114592./27. + 16640./(27.*x) - 53824.*x/27. - 224.*x2/27.)*H0m1 + (290792./81. - 64./(9.*x2) - 33424./(81.*x) + 245608.*x/81. + 2240.*x2/9.)*Hm1 + (-84208./27. + 62192./(81.*x) - 109736.*x/27. - 54896.*x2/81.)*H0 + (-872./9. - 64./(27.*x2) + 7280./(9.*x) - 15592.*x/27. - 2224.*x2/9.)*H1 + (35696./27. + 3232./(9.*x) + 16936.*x/27. + 832.*x2/9.)*H01 + (-48. - 256./x + 472.*x/9.)*H001 + (704./3. - 416.*x/3.)*H0001 + (-128./3. - 64.*x/3.)*H00m1m1 + (736./3. + 368.*x/3.)*H00m10 + (7312./3. + 64./(3.*x) - 1408.*x/3.)*H0m1m1 + (-9760./9. - 1472./(9.*x) - 560.*x/3.)*H0m10 + (6176./9. + 6176./(9.*x) + 3088.*x/9.)*Hm10m1 + (-49520./27. - 95968./(27.*x) + 512.*x/27. - 4832.*x2/27.)*Hm1m1 + (38528./27. + 45968./(27.*x) + 17896.*x/27. + 352.*x2/9.)*Hm10 + (128./3. + 128./(3.*x) + 64.*x/3.)*Hm101 + (51424./27. + 832./(9.*x) + 22696.*x/27. + 3424.*x2/27.)*H00 + (-576. + 576./x + 288.*x)*H10m1 + (44176./27. - 20320./(27.*x) - 25352.*x/27. + 256.*x2/3.)*H10 + (-1216./3. - 1376./(27.*x) + 4192.*x/9. + 512.*x2/27.)*H11 + (704./9. - 704./(9.*x) - 352.*x/9.)*H101 + (-1952./9. - 192./x + 1312.*x/3.)*H010 + (-3008./9. - 320./(3.*x) - 416.*x/3.)*H011 + (1472./3. - 736.*x/3.)*H0010 + (-64./3. + 32.*x/3.)*H0011 + (256./3. - 128.*x/3.)*H0m100 + (-9760./9. - 9760./(9.*x) - 4880.*x/9.)*Hm1m1m1 + (9536./9. + 9536./(9.*x) + 4768.*x/9.)*Hm1m10 + (-1568./9. - 2720./(9.*x) - 208.*x/9.)*Hm100 + (688./9. - 2056.*x/9.)*H000 + (1472./9. - 1472./(9.*x) - 736.*x/9.)*H100 + (-992./9. + 992./(9.*x) + 496.*x/9.)*H110 + (-64. + 64./x + 32.*x)*H111 + (96. - 48.*x)*H0000 + (-1328./9. + 1408./(9.*x) + 10000.*x/9. + (1504./3. - 96.*x)*H0)*zeta3) + (-8144./27. + 68704./(27.*x) + 32678.*x/9. - 2864.*x2/27. + (-512./3. + 256.*x/3.)*H0m1 + (1736./3. + 2504./(3.*x) + 484.*x/3.)*Hm1 + (-596. + 3200./(9.*x) - 1412.*x)*H0 + (1000./9. - 1000./(9.*x) - 500.*x/9.)*H1 + (-184. + 1964.*x/3.)*H00)*zeta4 + (-6512./3. + 1312./(3.*x) - 6652.*x/9. + (224./3. + 416.*x/3.)*H0)*zeta5 + (7514./9. - 1513.*x/9.)*zeta6)
           + CA * CF * CF * _nf * (-2723941./81. + 8645332./(243.*x) + 27310.*x/81. - 660988.*x2/243. + (8064892./243. + 4422632./(729.*x) + 234866.*x/81. + 1610728.*x2/729.)*H0 + (-293666./81. + 11420./(81.*x) + 263191.*x/81. - 28856.*x2/243.)*H1 + (381640./243. - 314768./(243.*x) - 612986.*x/243. + 181088.*x2/243.)*H01 + (-17992./3. - 39488./(81.*x) - 99584.*x/27. - 37216.*x2/81.)*H001 + (5408./3. + 5576.*x/27. + 640.*x2/9.)*H0001 + (-3008./3. + 1056.*x)*H00001 + (2624./3. - 448.*x)*H000001 + (-1088./3. - 416.*x/3.)*H0000m10 + (15520./9. + 2560.*x/9.)*H000m10 + (2560./3. - 1216.*x/3.)*H000m101 + (25888./27. - 1664./(9.*x) + 2608.*x/27. - 256.*x2/27.)*H00m10 + (-64./3. + 512./(3.*x) + 14816.*x/9.)*H00m101 + (-32./3. - 16.*x/3.)*H00m1001 + (600512./81. - 126848./(81.*x) + 533080.*x/81. + 640.*x2/9.)*H0m10 + (98048./27. + 6784./(27.*x) - 114112.*x/27. + 3200.*x2/27.)*H0m101 + (-7904./9. + 2048./(9.*x) + 440.*x)*H0m1001 + (-180908./27. + 320./(27.*x2) - 1965136./(243.*x) + 6038.*x/9. - 217696.*x2/243.)*Hm10 + (129712./27. - 128./(27.*x2) + 31184./(81.*x) + 38000.*x/9. + 12416.*x2/81.)*Hm101 + (-15176./27. + 4784./(9.*x) - 25384.*x/27. + 2048.*x2/27.)*Hm1001 + (448./3. + 448./(3.*x) + 224.*x/3.)*Hm10001 + (-2896208./243. + 157376./(243.*x) - 559490.*x/243. - 103904.*x2/81.)*H00 + (747716./243. - 664060./(243.*x) - 230398.*x/243. - 22336.*x2/243.)*H10 + (36628./9. - 196780./(81.*x) - 103390.*x/81. + 14816.*x2/27.)*H11 + (-73960./81. + 12976./(27.*x) + 43436.*x/81. + 2656.*x2/81.)*H101 + (21760./9. - 13472./(27.*x) - 19168.*x/9. + 1280.*x2/27.)*H1001 + (64./9. - 64./(9.*x) - 32.*x/9.)*H10001 + (-115040./81. - 35392./(81.*x) - 34808.*x/81. - 10336.*x2/81.)*H010 + (-89768./81. - 51440./(81.*x) + 33928.*x/81. - 14560.*x2/27.)*H011 + (2432./27. - 736./(9.*x) - 6448.*x/27. - 256.*x2/27.)*H0101 + (3584./9. + 128./(9.*x) + 10304.*x/9.)*H01001 + (7904./3. + 512./(3.*x) - 2072.*x/27. + 1024.*x2/27.)*H0010 + (78568./27. + 448./(27.*x) + 2560.*x/9. + 1664.*x2/27.)*H0011 + (-800./3. - 256./(9.*x) + 1616.*x/9.)*H00101 + (768. - 384.*x)*H001001 + (-1088./3. + 608.*x)*H00010 + (-32. + 2440.*x/9.)*H00011 + (-64./3. - 32.*x/3.)*H000101 + (2048./3. - 1024.*x/3.)*H000010 + (1120./3. - 560.*x/3.)*H000011 + (-4736./3. - 2368.*x/3.)*H000m1m10 + (4288./3. + 64.*x/3.)*H000m100 + (-2240./3. - 1120.*x/3.)*H00m10m10 + (-448./9. - 512./(3.*x) + 8960.*x/9.)*H00m1m10 + (-64./3. - 32.*x/3.)*H00m1m101 + (14528./9. + 1024./(3.*x) + 6064.*x/9.)*H00m100 + (64./3. + 32.*x/3.)*H00m1010 + (-448./9. - 3328./(9.*x) + 5392.*x/9.)*H0m10m10 + (-183488./27. + 20224./(27.*x) + 35488.*x/27. - 7552.*x2/27.)*H0m1m10 + (6784./3. - 2176./(3.*x) - 1136.*x)*H0m1m101 + (193856./27. + 9536./(9.*x) - 56944.*x/27. + 4096.*x2/27.)*H0m100 + (-704./9. + 256./(9.*x) + 80.*x/9.)*H0m1010 + (-3776./9. + 128./x + 1568.*x/9.)*H0m1011 + (1600./9. + 1600./(9.*x) + 800.*x/9.)*Hm100m10 + (-8336./3. - 38944./(27.*x) - 16064.*x/9. - 3328.*x2/27.)*Hm10m10 + (-64./3. - 64./(3.*x) - 32.*x/3.)*Hm10m101 + (-193600./81. + 128./(27.*x2) + 220384./(81.*x) - 315584.*x/81. + 60032.*x2/81.)*Hm1m10 + (11216./27. - 55936./(27.*x) + 51568.*x/27. - 2176.*x2/9.)*Hm1m101 + (544./9. + 544./(9.*x) + 272.*x/9.)*Hm1m1001 + (1156904./81. - 128./(27.*x2) + 27304./(9.*x) + 916480.*x/81. + 26368.*x2/81.)*Hm100 + (-752./27. + 32./(27.*x) - 1264.*x/27. + 256.*x2/27.)*Hm1010 + (9056./27. + 18656./(27.*x) - 1472.*x/27. + 128.*x2/3.)*Hm1011 + (32. + 32./x + 16.*x)*Hm10010 + (-448./9. - 448./(9.*x) - 224.*x/9.)*Hm10011 + (468416./81. - 909476.*x/81. + 49984.*x2/81.)*H000 + (-2240./9. + 2240./(9.*x) + 1120.*x/9.)*H100m10 + (-16736./9. - 320./(3.*x) + 1440.*x - 256.*x2/9.)*H10m10 + (-2816./9. + 2816./(9.*x) + 1408.*x/9.)*H10m101 + (-85648./27. + 55192./(27.*x) + 50708.*x/27. - 8768.*x2/27.)*H100 + (-2336./3. + 33944./(27.*x) - 1204.*x/27. - 736.*x2/9.)*H110 + (-5560./81. - 17360./(27.*x) - 9652.*x/81. - 6368.*x2/81.)*H111 + (-6256./27. - 1472./(27.*x) + 6728.*x/27. + 128.*x2/9.)*H1101 + (-1280./3. + 1280./(3.*x) + 640.*x/3.)*H11001 + (10360./27. - 3776./(27.*x) - 8192.*x/27. + 640.*x2/27.)*H1010 + (-1024./3. + 848./(3.*x) + 544.*x/3.)*H1011 + (-544./3. + 544./(3.*x) + 272.*x/3.)*H10101 + (-640./3. + 640./(3.*x) + 320.*x/3.)*H10010 + (-1184./9. + 1184./(9.*x) + 592.*x/9.)*H10011 + (-6272./9. + 256./(3.*x) - 5600.*x/9.)*H010m10 + (10936./9. + 1984./(9.*x) + 22256.*x/9. + 640.*x2/27.)*H0100 + (8560./9. + 2464./(27.*x) - 1144.*x/9. + 1024.*x2/27.)*H0110 + (-832. + 11584./(27.*x) - 2264.*x/9. + 2368.*x2/27.)*H0111 + (-3392./9. + 128./x + 352.*x/9.)*H01101 + (-1760./9. + 640./(9.*x) + 2200.*x/9.)*H01010 + (-1984./9. + 128./x + 544.*x/3.)*H01011 + (-1664./3. + 832.*x/3.)*H0010m10 + (-1184./3. - 512./(9.*x) - 360.*x)*H00100 + (-928./3. - 256./(9.*x) + 2512.*x/9.)*H00110 + (-4736./9. - 256./(9.*x) + 640.*x/3.)*H00111 + (-128./3. + 64.*x/3.)*H001101 + (416./3. - 208.*x/3.)*H001010 + (160. - 208.*x)*H000100 + (192. - 224.*x/3.)*H000110 + (128./3. - 64.*x/3.)*H000111 + (128./3. + 64.*x/3.)*H00m1m1m10 + (-4256./3. - 2128.*x/3.)*H00m1m100 + (2816./3. + 1408.*x/3.)*H00m1000 + (-2560./3. + 128./x + 416.*x/3.)*H0m1m1m10 + (1216./3. - 8192./(9.*x) + 6824.*x/9.)*H0m1m100 + (8800./9. + 512./(3.*x) - 3184.*x/3.)*H0m1000 + (-512./3. - 512./(3.*x) - 256.*x/3.)*Hm10m1m10 + (-160. - 160./x - 80.*x)*Hm10m100 + (-1088./9. - 1088./(9.*x) - 544.*x/9.)*Hm1m10m10 + (-5408./27. + 27808./(27.*x) - 9856.*x/27. + 128.*x2/3.)*Hm1m1m10 + (-448./9. - 448./(9.*x) - 224.*x/9.)*Hm1m1m101 + (-143608./27. - 29200./(9.*x) - 77720.*x/27. - 8192.*x2/27.)*Hm1m100 + (448./9. + 448./(9.*x) + 224.*x/9.)*Hm1m1010 + (2560./9. + 2560./(9.*x) + 1280.*x/9.)*Hm1m1011 + (88160./27. + 14720./(27.*x) + 69640.*x/27. + 512.*x2/9.)*Hm1000 + (832./3. + 832./(3.*x) + 416.*x/3.)*Hm10100 + (640./9. + 640./(9.*x) + 320.*x/9.)*Hm10110 + (-1408./9. - 1408./(9.*x) - 704.*x/9.)*Hm10111 + (-39152./9. - 1072.*x/3. + 64.*x2/27.)*H0000 + (3584./9. - 3584./(9.*x) - 1792.*x/9.)*H10m1m10 + (-640./3. + 640./(3.*x) + 320.*x/3.)*H10m100 + (110104./27. - 42800./(27.*x) - 75848.*x/27. + 3520.*x2/27.)*H1000 + (-3712./9. + 3712./(9.*x) + 1856.*x/9.)*H110m10 + (-142096./27. + 10976./(27.*x) + 116696.*x/27. - 1792.*x2/27.)*H1100 + (6352./9. - 9200./(27.*x) - 2528.*x/9. + 1664.*x2/27.)*H1110 + (-19808./27. + 24848./(27.*x) + 8344.*x/27. - 320.*x2/9.)*H1111 + (-608./9. + 608./(9.*x) + 304.*x/9.)*H11101 + (-608./3. + 608./(3.*x) + 304.*x/3.)*H11010 + (-640./9. + 640./(9.*x) + 320.*x/9.)*H11011 + (-1216./3. + 1216./(3.*x) + 608.*x/3.)*H10100 + (-1280./9. + 1280./(9.*x) + 640.*x/9.)*H10110 + (512./9. - 512./(9.*x) - 256.*x/9.)*H10111 + (3392./9. - 3328./(9.*x) + 3032.*x/3.)*H01000 + (-2176. + 3584./(9.*x) - 15136.*x/9.)*H01100 + (-288. + 256./(9.*x) + 1616.*x/9.)*H01110 + (928./3. - 1088./(9.*x) + 464.*x/3.)*H01111 + (3232./3. - 1616.*x/3.)*H001000 + (-4096./3. + 2048.*x/3.)*H001100 + (640./3. - 320.*x/3.)*H001110 + (256./3. - 128.*x/3.)*H001111 + (6592./9. + 6592./(9.*x) + 3296.*x/9.)*Hm1m1m1m10 + (64./3. + 64./(3.*x) + 32.*x/3.)*Hm1m1m100 + (-2848./9. - 2848./(9.*x) - 1424.*x/9.)*Hm1m1000 + (640./9. + 640./(9.*x) + 320.*x/9.)*Hm10000 + (640. + 1120.*x/9.)*H00000 + (704./9. - 704./(9.*x) - 352.*x/9.)*H10000 + (-1376./9. + 1376./(9.*x) + 688.*x/9.)*H11000 + (-640. + 640./x + 320.*x)*H11100 + (416./3. - 416./(3.*x) - 208.*x/3.)*H11110 + (640./9. - 640./(9.*x) - 320.*x/9.)*H11111 + (-1280. - 832.*x)*H000000 + (488992./81. - 558736./(81.*x) + 300208.*x/27. + 98048.*x2/81. + (-64./3. - 32.*x/3.)*H00m1 + (6848./3. - 640./x - 8944.*x/9.)*H0m1 + (7472./27. - 64096./(27.*x) + 43792.*x/27. - 640.*x2/3.)*Hm1 + (-152056./27. - 3200./(3.*x) - 70064.*x/9. - 2816.*x2/9.)*H0 + (91520./27. - 41552./(27.*x) - 61912.*x/27. + 128.*x2)*H1 + (4096./9. + 400.*x)*H01 + (704./3. - 352.*x/3.)*H001 + (-1696./3. - 1696./(3.*x) - 848.*x/3.)*Hm1m1 + (1312./9. + 1312./(9.*x) + 656.*x/9.)*Hm10 + (1616. + 18760.*x/9.)*H00 + (-2240./9. + 2240./(9.*x) + 1120.*x/9.)*H10 + (3040./9. - 3040./(9.*x) - 1520.*x/9.)*H11 + (-4352./3. + 512.*x/3.)*H000)*zeta3 + (-176./3. + 1400.*x/3.)*zeta32 + zeta2*(-381640./243. - 1650368./(243.*x) + 776012.*x/243. - 181088.*x2/243. + (-4928./3. + 32.*x/3.)*H000m1 + (-32./9. - 256./x - 10336.*x/9.)*H00m1 + (-21088./3. + 3328./(27.*x) + 43952.*x/9. - 6976.*x2/27.)*H0m1 + (-485936./81. + 64./(9.*x2) + 26336./(27.*x) - 499792.*x/81. + 17600.*x2/81.)*Hm1 + (17992./3. - 29120./(27.*x) + 831832.*x/81. + 37216.*x2/81.)*H0 + (-22840./81. + 64./(27.*x2) - 149120./(81.*x) + 114356.*x/81. + 3040.*x2/9.)*H1 + (-3488. - 7904./(27.*x) - 11296.*x/27. - 3520.*x2/27.)*H01 + (2176./9. + 1024./(9.*x) - 2032.*x/3.)*H001 + (-768. + 1216.*x/3.)*H0001 + (128./3. + 64.*x/3.)*H00m1m1 + (-640. - 320.*x)*H00m10 + (-2688. + 2368./(3.*x) + 3616.*x/3.)*H0m1m1 + (4544./9. - 4096./(9.*x) + 512.*x/3.)*H0m10 + (-64. - 64./x - 32.*x)*Hm10m1 + (-4640./9. + 7760./(3.*x) - 18832.*x/9. + 2368.*x2/9.)*Hm1m1 + (-47440./27. - 32384./(27.*x) - 18152.*x/27. - 4096.*x2/27.)*Hm10 + (-1792./9. - 1792./(9.*x) - 896.*x/9.)*Hm101 + (-5408./3. - 1664./(9.*x) - 2968.*x/27. - 640.*x2/9.)*H00 + (512. - 512./x - 256.*x)*H10m1 + (-42632./9. + 31504./(27.*x) + 33680.*x/9. - 3328.*x2/27.)*H10 + (8960./27. + 15376./(27.*x) - 11656.*x/27. - 320.*x2/9.)*H11 + (800./3. - 800./(3.*x) - 400.*x/3.)*H101 + (-6944./9. + 640./(3.*x) - 15800.*x/9.)*H010 + (7232./9. - 64./x + 272.*x/9.)*H011 + (-4256./3. + 2128.*x/3.)*H0010 + (64./3. - 32.*x/3.)*H0011 + (416. + 416./x + 208.*x)*Hm1m1m1 + (256./3. + 256./(3.*x) + 128.*x/3.)*Hm1m10 + (-1664./9. - 1664./(9.*x) - 832.*x/9.)*Hm100 + (3008./3. - 6944.*x/9.)*H000 + (-128./3. + 128./(3.*x) + 64.*x/3.)*H100 + (2528./9. - 2528./(9.*x) - 1264.*x/9.)*H110 + (3904./9. - 3904./(9.*x) - 1952.*x/9.)*H111 + (-2624./3. + 928.*x/3.)*H0000 + (-32./9. + 1792./(9.*x) - 3920.*x/3. + (-1792./3. - 544.*x/3.)*H0)*zeta3) + (100090./27. - 2168./x - 40976.*x/9. - 32.*x2/9. + (2648./3. + 2648./(3.*x) + 1324.*x/3.)*Hm1 + (1828. - 5888./(9.*x) + 30910.*x/9.)*H0 + (-1088./3. + 1088./(3.*x) + 544.*x/3.)*H1 + (-1136./3. - 4312.*x/3.)*H00)*zeta4 + (-2144./3. - 26176./(9.*x) + 7928.*x/9. + (-2528. + 1232.*x/3.)*H0)*zeta5 + (-8120./9. - 292.*x/3.)*zeta6)
           + CF * CF * CF * _nf * (664451./1458. - 425608./(243.*x) + 9076145.*x/2916. - 38552.*x2/27. + (-773482./243. - 10496./(81.*x) - 951263.*x/243. + 209488.*x2/729.)*H0 + (1121342./243. - 50188./(729.*x) - 1178987.*x/243. + 14512.*x2/729.)*H1 + (565160./243. - 66688./(243.*x) + 471692.*x/243. - 10528.*x2/27.)*H01 + (287488./81. + 159544.*x/81. + 11968.*x2/81.)*H001 + (19504./9. + 4832.*x/27. + 512.*x2/9.)*H0001 + (864. - 6608.*x/9.)*H00001 + (2176./3. - 1088.*x/3.)*H000001 - 512.*H0000m10 + (-2560./9. + 512.*x/9.)*H000m10 + (-512. + 256.*x)*H000m101 + (-84160./27. + 5152.*x/27. - 512.*x2/9.)*H00m10 + (128./9. - 6464.*x/9.)*H00m101 + (-179008./81. + 896./(9.*x) - 381584.*x/81. + 27904.*x2/81.)*H0m10 + (-54592./27. + 3968./(27.*x) + 75520.*x/27. - 1280.*x2/27.)*H0m101 + (5120./9. - 512./(9.*x) + 256.*x/9.)*H0m1001 + (-27088./27. - 640./(81.*x2) + 224./(27.*x) - 93424.*x/81. - 448.*x2/27.)*Hm10 + (-51904./27. + 61984./(81.*x) - 69664.*x/27. + 1792.*x2/81.)*Hm101 + (30848./27. + 1280./(3.*x) + 20224.*x/27. - 512.*x2/27.)*Hm1001 + (1408./9. + 1408./(9.*x) + 704.*x/9.)*Hm10001 + (439916./243. + 662720.*x/243. - 44864.*x2/81.)*H00 + (-2800./243. - 18272./(243.*x) + 168956.*x/243. - 3712.*x2/9.)*H10 + (-776276./243. + 534968./(243.*x) + 339646.*x/243. - 26080.*x2/81.)*H11 + (8432./27. - 9904./(81.*x) - 13240.*x/27. + 64.*x2/81.)*H101 + (-17024./9. + 2144./(9.*x) + 14656.*x/9. - 256.*x2/9.)*H1001 + (-1408./9. + 1408./(9.*x) + 704.*x/9.)*H10001 + (42328./81. + 10880./(81.*x) - 23312.*x/81. + 21440.*x2/81.)*H010 + (73592./81. + 37120./(81.*x) - 31312.*x/81. + 27776.*x2/81.)*H011 + (-2944./27. - 320./(27.*x) + 8480.*x/27.)*H0101 + (-1984./3. + 256./(3.*x) - 6464.*x/9.)*H01001 + (-3968./27. + 17752.*x/27. - 512.*x2/27.)*H0010 + (-18992./9. + 2360.*x/9. - 2560.*x2/27.)*H0011 + (128./3. - 224.*x/3.)*H00101 + (-1664./3. + 832.*x/3.)*H001001 + (2336./9. - 1168.*x/9.)*H00010 + (-256./3. - 160.*x/9.)*H00011 + (640./3. - 320.*x/3.)*H000010 + (-1024./3. + 512.*x/3.)*H000011 + (2048./3. + 1024.*x/3.)*H000m1m10 + (-1280. - 128.*x/3.)*H000m100 + (1024./3. + 512.*x/3.)*H00m10m10 + (128./3. - 4160.*x/9.)*H00m1m10 + (-2432./3. - 640.*x/9.)*H00m100 + (256./9. + 1024./(9.*x) - 3200.*x/9.)*H0m10m10 + (28480./9. - 10880./(27.*x) - 2944.*x/3. + 2816.*x2/27.)*H0m1m10 + (-1152. + 256./x + 1088.*x/3.)*H0m1m101 + (-167296./27. + 7424./(27.*x) + 46528.*x/27. - 1024.*x2/9.)*H0m100 + (256./3. + 128.*x/3.)*H0m1010 + (2432./9. - 256./(3.*x) - 1088.*x/9.)*H0m1011 + (-1024./3. - 1024./(3.*x) - 512.*x/3.)*Hm100m10 + (32384./27. + 640./x + 23296.*x/27. + 1024.*x2/27.)*Hm10m10 + (-2560./9. - 2560./(9.*x) - 1280.*x/9.)*Hm10m101 + (166208./81. - 58976./(81.*x) + 207520.*x/81. - 27904.*x2/81.)*Hm1m10 + (-33856./27. + 3584./(27.*x) - 37952.*x/27. + 256.*x2/3.)*Hm1m101 + (-4480./9. - 4480./(9.*x) - 2240.*x/9.)*Hm1m1001 + (-598720./81. + 3776./(9.*x) - 621824.*x/81. + 14848.*x2/81.)*Hm100 + (640./3. + 128./x + 256.*x/3.)*Hm1010 + (320./9. - 1792./(9.*x) + 1856.*x/9. - 256.*x2/9.)*Hm1011 + (256./3. + 256./(3.*x) + 128.*x/3.)*Hm10010 + (128./9. + 128./(9.*x) + 64.*x/9.)*Hm10011 + (-43220./27. + 670016.*x/81. - 1280.*x2/81.)*H000 + (2560./9. - 2560./(9.*x) - 1280.*x/9.)*H100m10 + (13312./9. + 1024./(9.*x) - 9664.*x/9. + 512.*x2/9.)*H10m10 + (512./3. - 512./(3.*x) - 256.*x/3.)*H10m101 + (60296./27. - 48368./(81.*x) - 52192.*x/27. + 8960.*x2/81.)*H100 + (21248./27. - 67216./(81.*x) - 13624.*x/27. + 15040.*x2/81.)*H110 + (20704./27. - 3280./(9.*x) - 2708.*x/9. + 4096.*x2/27.)*H111 + (-14176./27. + 16352./(27.*x) + 8960.*x/27. - 256.*x2/27.)*H1101 + (-128./3. + 128./(3.*x) + 64.*x/3.)*H11001 + (-16480./27. + 8096./(27.*x) + 10880.*x/27. - 256.*x2/27.)*H1010 + (-6272./27. + 8000./(27.*x) + 5680.*x/27.)*H1011 + (128./9. - 128./(9.*x) - 64.*x/9.)*H10101 + (-1024./9. + 1024./(9.*x) + 512.*x/9.)*H10010 + (-896./9. + 896./(9.*x) + 448.*x/9.)*H10011 + (4096./9. - 512./(3.*x) + 4480.*x/9.)*H010m10 + (1952./3. - 4480./(27.*x) - 14360.*x/9. + 512.*x2/27.)*H0100 + (-17600./27. - 4544./(27.*x) + 11728.*x/27. - 2048.*x2/27.)*H0110 + (-6704./27. - 320./(3.*x) + 7864.*x/27. - 1280.*x2/27.)*H0111 + (704./9. + 256./(9.*x) + 32.*x/3.)*H01101 + (-1216./9. + 256./(9.*x) - 416.*x/9.)*H01010 + (64. - 32.*x)*H01011 + (512. - 256.*x)*H0010m10 + (2464./9. + 3760.*x/9.)*H00100 + (192. - 256.*x)*H00110 + (1024./3. - 896.*x/3.)*H00111 + (-256./3. + 128.*x/3.)*H001010 + 512.*H000100/3. + (-512./3. + 256.*x/3.)*H000110 + (-128./3. + 64.*x/3.)*H000111 + (2048./3. + 1024.*x/3.)*H00m1m100 + (-2048./3. - 1024.*x/3.)*H00m1000 + (5504./9. - 256./(3.*x) - 1088.*x/9.)*H0m1m1m10 + (-512./3. + 2560./(9.*x) - 5888.*x/9.)*H0m1m100 + (-5632./9. - 1024./(9.*x) + 896.*x)*H0m1000 + (2048./9. + 2048./(9.*x) + 1024.*x/9.)*Hm10m1m10 + (-256. - 256./x - 128.*x)*Hm10m100 + (2048./9. + 2048./(9.*x) + 1024.*x/9.)*Hm1m10m10 + (8512./9. + 256./(9.*x) + 832.*x - 256.*x2/9.)*Hm1m1m10 + (512./3. + 512./(3.*x) + 256.*x/3.)*Hm1m1m101 + (57728./27. + 11008./(9.*x) + 39424.*x/27. + 2560.*x2/27.)*Hm1m100 + (-512./3. - 512./(3.*x) - 256.*x/3.)*Hm1m1010 + (-256./9. - 256./(9.*x) - 128.*x/9.)*Hm1m1011 + (-66752./27. - 576./x - 55840.*x/27. - 1024.*x2/27.)*Hm1000 + (-512./3. - 512./(3.*x) - 256.*x/3.)*Hm10100 + (60248./27. + 3724.*x/3. + 4096.*x2/27.)*H0000 + (-512. + 512./x + 256.*x)*H10m1m10 + (512./3. - 512./(3.*x) - 256.*x/3.)*H10m100 + (-68384./27. + 7136./(9.*x) + 46360.*x/27. - 2560.*x2/27.)*H1000 + (3584./9. - 3584./(9.*x) - 1792.*x/9.)*H110m10 + (3552. - 4160./(9.*x) - 25984.*x/9. + 512.*x2/9.)*H1100 + (-9376./9. + 5536./(9.*x) + 2080.*x/3. - 256.*x2/9.)*H1110 + (4064./27. - 2176./(9.*x) - 3304.*x/27. - 512.*x2/27.)*H1111 + (256. - 256./x - 128.*x)*H11101 + (-640./9. + 640./(9.*x) + 320.*x/9.)*H11010 + (2560./9. - 2560./(9.*x) - 1280.*x/9.)*H11011 + (128./3. - 128./(3.*x) - 64.*x/3.)*H10100 + (-640./9. + 640./(9.*x) + 320.*x/9.)*H10110 + (1408./9. - 1408./(9.*x) - 704.*x/9.)*H10111 + (-2912./9. + 2560./(9.*x) - 5872.*x/9.)*H01000 + (10496./9. - 512./(3.*x) + 10528.*x/9.)*H01100 + (-704./9. + 256./(3.*x) - 416.*x/3.)*H01110 + (736./9. + 512./(9.*x) - 944.*x/9.)*H01111 + (-2176./3. + 1088.*x/3.)*H001000 + (896. - 448.*x)*H001100 + (-512./3. + 256.*x/3.)*H001110 + (-256./3. + 128.*x/3.)*H001111 + (-1792./9. - 1792./(9.*x) - 896.*x/9.)*Hm1m1m1m10 + (4736./9. + 4736./(9.*x) + 2368.*x/9.)*Hm1m1m100 + (-640./3. - 640./(3.*x) - 320.*x/3.)*Hm1m1000 + (128./3. + 128./(3.*x) + 64.*x/3.)*Hm10000 + (-800./3. - 992.*x/3.)*H00000 + (-64./3. + 64./(3.*x) + 32.*x/3.)*H10000 + (-128. + 128./x + 64.*x)*H11000 + (1792./9. - 1792./(9.*x) - 896.*x/9.)*H11100 + (896./9. - 896./(9.*x) - 448.*x/9.)*H11110 + (-320./9. + 320./(9.*x) + 160.*x/9.)*H11111 + (640. - 320.*x)*H000000 + (-228568./81. + 174880./(81.*x) - 553928.*x/81. + 37696.*x2/81. + (-11648./9. + 2432./(9.*x) + 3392.*x/9.)*H0m1 + (-13120./9. + 4064./(27.*x) - 1568.*x + 2432.*x2/27.)*Hm1 + (-19264./27. + 1408./(9.*x) + 161432.*x/27. - 256.*x2/3.)*H0 + (-80512./27. + 15616./(9.*x) + 54320.*x/27. - 896.*x2/27.)*H1 + (-2048./3. + 896./(9.*x) - 352.*x/3.)*H01 + (-128. + 64.*x)*H001 + (2368./9. + 2368./(9.*x) + 1184.*x/9.)*Hm1m1 + (-512./9. - 512./(9.*x) - 256.*x/9.)*Hm10 + (-224./9. - 7312.*x/9.)*H00 + (-256./9. + 256./(9.*x) + 128.*x/9.)*H10 + (-704./9. + 704./(9.*x) + 352.*x/9.)*H11 + (128./3. - 320.*x/3.)*H000)*zeta3 + (320./3. - 928.*x/3.)*zeta32 + zeta2*(-565160./243. + 68704./(243.*x) - 751964.*x/243. + 10528.*x2/27. + (2560./3. - 256.*x/3.)*H000m1 + (64./9. + 4384.*x/9.)*H00m1 + (97312./27. - 3136./(9.*x) - 88768.*x/27. + 896.*x2/9.)*H0m1 + (238816./81. - 91472./(81.*x) + 312752.*x/81. - 5248.*x2/27.)*Hm1 + (-287488./81. + 896./(9.*x) - 180376.*x/27. - 11968.*x2/81.)*H0 + (57808./81. + 39392./(81.*x) - 64040.*x/81. - 4672.*x2/27.)*H1 + (45664./27. + 640./(3.*x) + 4768.*x/27. + 1408.*x2/27.)*H01 + (-64./3. + 2752.*x/9.)*H001 + (1024./3. - 512.*x/3.)*H0001 + (1280./3. + 640.*x/3.)*H00m10 + (13120./9. - 896./(3.*x) - 3808.*x/9.)*H0m1m1 + (-2944./9. + 1792./(9.*x) - 4096.*x/9.)*H0m10 + (3584./9. + 3584./(9.*x) + 1792.*x/9.)*Hm10m1 + (46624./27. - 3200./(27.*x) + 49184.*x/27. - 896.*x2/9.)*Hm1m1 + (5312./27. - 1472./(9.*x) + 5920.*x/27. + 1792.*x2/27.)*Hm10 + (256. + 256./x + 128.*x)*Hm101 + (-19504./9. + 320.*x/27. - 512.*x2/9.)*H00 + (-1280./3. + 1280./(3.*x) + 640.*x/3.)*H10m1 + (87232./27. - 1504./(3.*x) - 70112.*x/27. + 2048.*x2/27.)*H10 + (1408./27. - 15968./(27.*x) + 2272.*x/27. + 640.*x2/27.)*H11 + (-128. + 128./x + 64.*x)*H101 + (8128./9. - 2048./(9.*x) + 10304.*x/9.)*H010 + (-384. - 640./(9.*x) - 640.*x/9.)*H011 + (2944./3. - 1472.*x/3.)*H0010 + (-2432./9. - 2432./(9.*x) - 1216.*x/9.)*Hm1m1m1 + (3712./9. + 3712./(9.*x) + 1856.*x/9.)*Hm1m10 + (-1664./9. - 1664./(9.*x) - 832.*x/9.)*Hm100 + (-864. + 7120.*x/9.)*H000 + (128. - 128./x - 64.*x)*H100 + (128. - 128./x - 64.*x)*H110 + (-3200./9. + 3200./(9.*x) + 1600.*x/9.)*H111 + (-2176./3. + 1088.*x/3.)*H0000 + (2816./9. + 1280./(9.*x) + 5408.*x/9. + (384. + 192.*x)*H0)*zeta3) + (-112964./27. - 74000./(27.*x) + 94430.*x/27. - 5824.*x2/27. + (-4720./9. - 4720./(9.*x) - 2360.*x/9.)*Hm1 + (16./9. - 1408./(9.*x) - 15344.*x/9.)*H0 + (2960./9. - 2960./(9.*x) - 1480.*x/9.)*H1 + (-832./3. + 1856.*x/3.)*H00)*zeta4 + (27776./9. + 896./(3.*x) - 1328.*x/3. + (3520./3. - 2336.*x/3.)*H0)*zeta5 + (-3736./9. - 412.*x/3.)*zeta6)
           + d4FFonNC * _nf * (1216. - 1152./x + 64.*x + (-384. + 3392.*x)*H0 + (-2432. - 960./x + 3392.*x)*H1 + (-2944. - 1408.*x)*H01 + (-1280. + 4480.*x)*H001 + 5120.*x*H0001 - 1024.*H00m10 + (-1024. + 1152.*x)*H0m10 + (-2560. + 2304.*x)*H0m101 + (-2048. + 1024.*x)*H0m10001 + (-3456. + 384./x - 3200.*x)*Hm10 + (-4096. + 1408./x - 4480.*x)*Hm101 + (1024. + 512./x + 512.*x)*Hm1001 + (-3072. - 3072.*x)*Hm10001 + 1792.*x*H00 + (-7680. + 768./x + 6912.*x)*H1001 + (-3072. - 3072.*x)*H01001 + (-2048. + 1024.*x)*H001001 + (512. - 256.*x)*H0m1m10 + (-1536. + 1280.*x)*H0m100 + (-512. - 640./x + 128.*x)*Hm1m10 + (-2048. - 1024./x - 1024.*x)*Hm1m101 + (-1792. + 1024./x - 2304.*x)*Hm100 - 512.*x*H000 + (-512. + 256.*x)*H10m10 + (2304. - 1024./x - 1536.*x)*H100 + (1024. - 6400.*x)*H0100 + (2048. - 1024.*x)*H0m10100 + (-1024. - 512./x - 512.*x)*Hm1m100 + (256. + 128.*x)*Hm1000 + (3072. + 3072.*x)*Hm10100 + (256. - 128.*x)*H1000 + (7680. - 768./x - 6912.*x)*H1100 + (3072. + 3072.*x)*H01100 + (2048. - 1024.*x)*H001100 + (640./3. + 5888./(3.*x) - 20480.*x/3. + (-1536. - 768./x - 768.*x)*Hm1 + 9984.*x*H0 + (-7936. + 512./x + 7040.*x)*H1 + (-3072. - 3072.*x)*H01 + (-2048. + 1024.*x)*H001 + (-2048. + 1024.*x)*H0m10 + (-3072. - 3072.*x)*Hm10)*zeta3 + (-256. + 128.*x)*zeta32 + zeta2*(2944. + 384./x - 1792.*x + (2816. - 2432.*x)*H0m1 + (3840. - 1728./x + 4544.*x)*Hm1 + (1280. - 3328.*x)*H0 + (-256. + 320./x - 64.*x)*H1 + (256. + 128.*x)*H01 + (2048. + 1024./x + 1024.*x)*Hm1m1 + (-1280. - 512./x - 640.*x)*Hm10 - 5120.*x*H00 + (7424. - 768./x - 6784.*x)*H10 + (3072. + 3072.*x)*H010 + (2048. - 1024.*x)*H0010 + (2048. - 1024.*x)*H0m100 + (3072. + 3072.*x)*Hm100 + (1536.*x - 512.*x*H0)*zeta3) + (-5248. - 512./x + 12320.*x + (-4096. + 2048.*x)*H0m1 + (-6144. - 6144.*x)*Hm1)*zeta4 + (5120./3. - 5120./(3.*x) + 43520.*x/3. - 5120.*x*H0)*zeta5 + (2752./3. - 1376.*x/3.)*zeta6)
           + CA * CF * nf2 * (123316./729. - 383150./(2187.*x) - 91561.*x/729. + 438032.*x2/2187. + (-42428./81. - 78656./(729.*x) - 24278.*x/243. - 159104.*x2/729.)*H0 + (-35960./81. + 264050./(729.*x) + 15932.*x/243. - 104000.*x2/729.)*H1 + (65980./243. + 8536./(81.*x) + 9760.*x/243. + 19232.*x2/243.)*H01 + (-11992./81. - 2744.*x/27. + 64.*x2/81.)*H001 + (64./3. - 256.*x/27.)*H0001 + 1280.*H00m10/27. + (-15296./81. + 3392./(81.*x) + 2432.*x/27. - 512.*x2/81.)*H0m10 + (1024./9. - 256./(9.*x) - 128.*x/3.)*H0m101 + (3616./81. + 64./(81.*x2) + 23968./(243.*x) + 112.*x/81. + 3712.*x2/243.)*Hm10 + (-2240./81. - 10208./(81.*x) + 3872.*x/81. - 256.*x2/27.)*Hm101 + (736./27. + 736./(27.*x) + 368.*x/27.)*Hm1001 + (69880./243. + 12364.*x/243. + 7040.*x2/243.)*H00 + (10904./243. - 2440./(81.*x) + 2408.*x/243. + 832.*x2/243.)*H10 + (-34988./243. + 49532./(243.*x) + 23968.*x/243. - 160.*x2/27.)*H11 + (4432./81. - 4976./(81.*x) - 3008.*x/81. + 64.*x2/81.)*H101 + (800./27. - 800./(27.*x) - 400.*x/27.)*H1001 + (1072./81. - 3392./(81.*x) - 2120.*x/81. - 64.*x2/81.)*H010 + (1400./9. - 1216./(27.*x) - 28.*x/27. - 64.*x2/9.)*H011 + (-448./27. + 256./(27.*x) - 32.*x/27.)*H0101 + (128./9. + 32.*x/27.)*H0010 + (64./3. + 352.*x/27.)*H0011 + (-1024./9. + 256./(9.*x) + 128.*x/3.)*H0m1m10 + (1792./27. - 512./(27.*x) - 256.*x/9.)*H0m100 + (-128./9. - 128./(9.*x) - 64.*x/9.)*Hm10m10 + (7360./81. + 15328./(81.*x) - 544.*x/81. + 256.*x2/27.)*Hm1m10 + (-1472./27. - 1472./(27.*x) - 736.*x/27.)*Hm1m101 + (-4160./81. - 8800./(81.*x) + 800.*x/81. - 512.*x2/81.)*Hm100 + (64./27. + 64./(27.*x) + 32.*x/27.)*Hm1010 + (640./27. + 640./(27.*x) + 320.*x/27.)*Hm1011 + (-5312./81. - 76.*x/81. + 128.*x2/81.)*H000 + (640./27. - 640./(27.*x) - 320.*x/27.)*H10m10 + (-2944./81. + 6944./(81.*x) - 1696.*x/81. - 640.*x2/81.)*H100 + (4528./81. - 1328./(27.*x) - 3968.*x/81. - 64.*x2/81.)*H110 + (11200./81. - 4144./(27.*x) - 4784.*x/81. + 704.*x2/81.)*H111 + (-800./27. + 800./(27.*x) + 400.*x/27.)*H1101 + (-256./27. + 256./(27.*x) + 128.*x/27.)*H1010 + (-832./27. + 832./(27.*x) + 416.*x/27.)*H1011 + (1792./27. + 512./(27.*x) + 704.*x/27.)*H0100 + (-64./9. + 128./(9.*x) + 352.*x/27.)*H0110 + (-2240./27. + 832./(27.*x) + 64.*x/27.)*H0111 + (1856./27. + 1856./(27.*x) + 928.*x/27.)*Hm1m1m10 + (-256./9. - 256./(9.*x) - 128.*x/9.)*Hm1m100 + (-64./27. - 64./(27.*x) - 32.*x/27.)*Hm1000 + (64./9. - 32.*x/9.)*H0000 + (64./27. - 64./(27.*x) - 32.*x/27.)*H1000 + (448./27. - 448./(27.*x) - 224.*x/27.)*H1100 + (-32. + 32./x + 16.*x)*H1110 + (-512./27. + 512./(27.*x) + 256.*x/27.)*H1111 + (-65980./243. - 1640./(243.*x) - 9424.*x/243. - 19232.*x2/243. + (-512./3. + 128./(3.*x) + 64.*x)*H0m1 + (5920./81. + 17872./(81.*x) - 4144.*x/81. + 128.*x2/9.)*Hm1 + (11992./81. + 3392./(81.*x) + 5176.*x/27. - 64.*x2/81.)*H0 + (-752./81. - 896./(27.*x) + 3280.*x/81. + 320.*x2/81.)*H1 + (-1088./27. - 640./(27.*x) - 544.*x/27.)*H01 + (800./9. + 800./(9.*x) + 400.*x/9.)*Hm1m1 + (-608./27. - 608./(27.*x) - 304.*x/27.)*Hm10 + (-64./3. + 256.*x/27.)*H00 + (-224./9. + 224./(9.*x) + 112.*x/9.)*H10 + (-128./27. + 128./(27.*x) + 64.*x/27.)*H11)*zeta2 + (-12032./27. + 1664./(27.*x) + 34348.*x/81. + 128.*x2/27. + (-800./9. - 800./(9.*x) - 400.*x/9.)*Hm1 + (-128./3. - 128./(3.*x) - 2336.*x/27.)*H0 + (352./9. - 352./(9.*x) - 176.*x/9.)*H1)*zeta3 + (5296./27. - 608./(9.*x) - 472.*x/27.)*zeta4)
           + CF * CF * nf2 * (-727558./729. + 1475572./(2187.*x) + 326947.*x/729. - 113440.*x2/2187. + (7168./9. + 168448./(729.*x) + 1556.*x/243. + 103904.*x2/729.)*H0 + (289484./243. - 744824./(729.*x) - 61102.*x/243. + 42848.*x2/729.)*H1 + (-107632./243. - 48896./(243.*x) - 23128.*x/243. - 22144.*x2/243.)*H01 + (7120./9. + 2080.*x/9. + 2560.*x2/81.)*H001 + (224./27. - 496.*x/27.)*H0001 + (1664./9. - 832.*x/9.)*H00001 - 512.*H00m10/9. + (2560./9. - 6784./(81.*x) - 1664.*x/9. + 1024.*x2/81.)*H0m10 + (-512./3. + 512./(9.*x) + 256.*x/3.)*H0m101 + (-2560./27. - 38528./(243.*x) + 896.*x/27. - 7424.*x2/243.)*Hm10 + (3968./(27.*x) - 128.*x + 512.*x2/27.)*Hm101 + (-129760./81. - 37192.*x/81. - 33280.*x2/243.)*H00 + (-13600./81. + 60416./(243.*x) + 328.*x/81. - 14336.*x2/243.)*H10 + (-27688./243. + 7856./(243.*x) + 8108.*x/243. - 6016.*x2/243.)*H11 + (6688./81. - 5312./(81.*x) - 4400.*x/81. + 256.*x2/81.)*H101 + (-256./27. + 256./(27.*x) + 128.*x/27.)*H1001 + (24832./81. + 5888./(81.*x) - 2384.*x/81. + 1792.*x2/81.)*H010 + (2576./81. + 64./(3.*x) - 3904.*x/81. + 512.*x2/81.)*H011 + (-320./27. - 256./(27.*x) + 448.*x/27.)*H0101 + (-1280./27. + 2080.*x/27.)*H0010 + (-544./9. + 48.*x)*H0011 + (128./9. - 64.*x/9.)*H00101 + (640./9. - 320.*x/9.)*H00010 + (512./3. - 512./(9.*x) - 256.*x/3.)*H0m1m10 + (-1024./9. + 1024./(27.*x) + 512.*x/9.)*H0m100 + (-3968./(27.*x) + 128.*x - 512.*x2/27.)*Hm1m10 + (7936./(81.*x) - 256.*x/3. + 1024.*x2/81.)*Hm100 + (9008./81. - 1456.*x/81. + 2560.*x2/81.)*H000 + (12224./81. - 3904./(27.*x) - 4144.*x/81. + 1024.*x2/81.)*H100 + (8672./81. - 2432./(27.*x) - 5776.*x/81. + 256.*x2/81.)*H110 + (-4288./81. + 1856./(27.*x) + 3272.*x/81. + 256.*x2/81.)*H111 + (-896./27. + 896./(27.*x) + 448.*x/27.)*H1101 + (-256./27. + 256./(27.*x) + 128.*x/27.)*H1010 + (-512./27. + 512./(27.*x) + 256.*x/27.)*H1011 + (-1600./27. - 1024./(27.*x) - 160.*x/27.)*H0100 + (-320./27. - 256./(27.*x) + 448.*x/27.)*H0110 + (-352./27. - 256./(27.*x) + 464.*x/27.)*H0111 + (256./9. - 128.*x/9.)*H00100 + (128./9. - 64.*x/9.)*H00110 + (128./9. - 64.*x/9.)*H00111 + (-12256./27. + 7760.*x/27.)*H0000 + (256./27. - 256./(27.*x) - 128.*x/27.)*H1000 + (-512./27. + 512./(27.*x) + 256.*x/27.)*H1100 + (-128./3. + 128./(3.*x) + 64.*x/3.)*H1110 + (512./27. - 512./(27.*x) - 256.*x/27.)*H1111 + (10784./27. - 1856./(81.*x) - 20608.*x/27. + 1280.*x2/81. + (-256./9. + 512./(9.*x) + 608.*x/3.)*H0 + (-512./27. + 512./(27.*x) + 256.*x/27.)*H1 + (-128./3. + 64.*x/3.)*H00)*zeta3 + zeta2*(107632./243. + 128./(3.*x) + 31192.*x/243. + 22144.*x2/243. + (256. - 256./(3.*x) - 128.*x)*H0m1 + (-1984./(9.*x) + 192.*x - 256.*x2/9.)*Hm1 + (-7120./9. - 6784./(81.*x) - 416.*x - 2560.*x2/81.)*H0 + (-6688./81. + 11264./(81.*x) - 784.*x/81. - 1024.*x2/81.)*H1 + (2624./27. + 1024./(27.*x) + 704.*x/27.)*H01 + (-128./9. + 64.*x/9.)*H001 + (-224./27. + 496.*x/27.)*H00 + (256./27. - 256./(27.*x) - 128.*x/27.)*H10 + (896./27. - 896./(27.*x) - 448.*x/27.)*H11 + (-1664./9. + 832.*x/9.)*H000 + (-128./9. + 64.*x/9.)*zeta3) + (-9832./27. + 2368./(27.*x) + 5180.*x/27. + (-256./9. + 128.*x/9.)*H0)*zeta4 + (-128./9. + 64.*x/9.)*zeta5)
           + CF * nf3 * (128./81. - 128./(81.*x) + (128./81. - 128./(81.*x) + 256.*x/81.)*H1 + (640./81. - 640./(81.*x) - 512.*x/81.)*H11 + (-128./27. + 128./(27.*x) + 64.*x/27.)*H111 + (-256./27. + 256./(27.*x) + 128.*x/27.)*zeta3);
  }

  // //_________________________________________________________________________________
  // P3gg::P3gg(double const& rho):
  //   Expression(),
  //   _rho(rho)
  // {
  //   // Moments for the known exact small-x contribution (Vogt)
  //   const std::vector<double> N{6.94542399 - _rho * 0.9999999999999999, 0.01255781 - _rho * 0.11111111111076043,
  //                               -0.24160401 - _rho * 0.04000000000013782, -0.27416992 - _rho * 0.02040816};

  //   // Matrix
  //   const std::vector<std::vector<double>>  inv_A
  //   {
  //     {1.57592805e1, -1.89525930e2, 4.34798303e2, -2.67019531e2},
  //     {1.51046749e1, -2.60999383e2, 6.46267166e2, -4.10596673e2},
  //     {6.05043429, -1.35844233e2, 4.26863395e2, -3.12298274e2},
  //     {-3.86434270e-1, 9.19582568, -3.07706474e1, 2.41030189e1}
  //   };

  //   // Matrix multiplication of inv_A and N
  //   _C.resize(N.size(), 0.);
  //   for (int i = 0; i < (int) N.size(); i++)
  //     for (int j = 0; j < (int) N.size(); j++)
  //       _C[i] += inv_A[i][j] * N[j];
  // }
  // double P3gg::Regular(double const& x) const
  // {
  //   const double nf  = 4;
  //   const double dl  = log(x);
  //   const double dl2 = dl * dl;
  //   const double dl3 = dl * dl2;
  //   const double dlm = log(1 - x);
  //   return ( _C[0] * dl2 + _C[1] * dl + _C[2] * pow(x, 2) + _C[3] * pow(dlm, 2) - _rho * dl / x
  //            - pow(CA, 4) / (3 * pow(Pi2, 2)) * zeta3 * dl3 / x
  //            + ( pow(CA, 4) * ( - 1205. / 162. + 67. / 36. * zeta2 + 1. / 4. * pow(zeta2, 2) - 11. / 2. * zeta3 )
  //                + nf * pow(CA, 3) * ( - 233. / 162. + 13. / 36. * zeta2 - 1. / 3. * zeta3 )
  //                + nf * pow(CA, 2) * CF * ( 617. / 243. - 13. / 18. * zeta2 + 2. / 3. * zeta3) ) * dl2 / x / pow(Pi2, 2) / 2 ) * pow(FourPi, 4);
  // }

  // //_________________________________________________________________________________
  // P3gg::P3gg(int const& nf, int const& imod):
  //   Expression(),
  //   _nf(std::min(nf, 5)),
  //   _imod(imod)
  // {
  //   _A4gluon = 40880.330e0 - 11714.246e0 * _nf + 440.04876e0 * pow(_nf, 2) + 7.3627750e0 * pow(_nf, 3);
  // }
  // double P3gg::Regular(double const& x) const
  // {
  //   const int nf2     = _nf * _nf;
  //   const double xm   = 1 / x;
  //   const double x1   = 1 - x;
  //   const double dl   = log(x);
  //   const double dl2  = dl * dl;
  //   const double dl3  = dl * dl2;
  //   const double dlm  = log(1 - x);
  //   const double dlm2 = dlm * dlm;
  //   const double dlm3 = dlm * dlm2;

  //   // The known large-x coefficients [except delta(1-x)]
  //   const double Ccoeff  = 8.5814120e4 - 1.3880515e4 * _nf + 1.3511111e2 * nf2;
  //   const double Dcoeff  = 5.4482808e4 - 4.3411337e3 * _nf - 2.1333333e1 * nf2;

  //   // The known coefficients of 1/x*ln^a x terms, a = 3,2
  //   const double bfkl0 = - 8.308617314e3;
  //   const double bfkl1 = - 1.069119905e5 - 9.963830436e2 * _nf;

  //   // The resulting part of the function
  //   const double P3gg01 =
  //     + bfkl0 * dl3 * xm
  //     + bfkl1 * dl2 * xm
  //     + Ccoeff * dlm
  //     + Dcoeff - _A4gluon;

  //   // The selected approximations for nf = 3, 4, 5
  //   double P3ggApp1 = P3gg01;
  //   double P3ggApp2 = P3gg01;
  //   if (_nf <= 3)
  //     {
  //       P3ggApp1 +=
  //         + 3.4 * bfkl1 * dl * xm
  //         - 345063. * x1 * xm
  //         + 86650. * ( 1 + x * x ) * x1
  //         + 158160. * dl
  //         - 15741. * x1 * dlm2
  //         - 9417. * x1 * dlm3;
  //       P3ggApp2 +=
  //         + 5.4 * bfkl1 * dl * xm
  //         - 1265632. * x1 * xm
  //         - 656644. * ( 1 + x * x ) * x1
  //         - 1352233. * dl
  //         + 203298. * x1 * dlm2
  //         + 39112. * x1 * dlm3;
  //     }
  //   else if (_nf == 4)
  //     {
  //       P3ggApp1 +=
  //         + 3.4 * bfkl1 * dl * xm
  //         - 342625. * x1 * xm
  //         + 100372. * ( 1 + x * x ) * x1
  //         + 189167. * dl
  //         - 29762. * x1 * dlm2
  //         - 12102. * x1 * dlm3;
  //       P3ggApp2 +=
  //         + 5.4 * bfkl1 * dl * xm
  //         - 1271540. * x1 * xm
  //         - 649661. * ( 1 + x * x ) * x1
  //         - 1334919. * dl
  //         + 191263. * x1 * dlm2
  //         + 36867. * x1 * dlm3;
  //     }
  //   else if (_nf >= 5)
  //     {
  //       P3ggApp1 +=
  //         + 3.4 * bfkl1 * dl * xm
  //         - 337540. * x1 * xm
  //         + 119366. * ( 1 + x * x ) * x1
  //         + 223769. * dl
  //         - 45129. * x1 * dlm2
  //         - 15046. * x1 * dlm3;
  //       P3ggApp2 +=
  //         + 5.4 * bfkl1 * dl * xm
  //         - 1274800. * x1 * xm
  //         - 637406. * ( 1 + x * x ) * x1
  //         - 1314010. * dl
  //         + 177882. * x1 * dlm2
  //         + 34362. * x1 * dlm3;
  //     }

  //   // We return (for now) one of the two error-band boundaries or the
  //   // present best estimate, their average
  //   if (_imod == 1)
  //     return P3ggApp1;
  //   else if (_imod == 2)
  //     return P3ggApp2;
  //   else
  //     return 0.5 * ( P3ggApp1 + P3ggApp2 );
  // }
  // double P3gg::Singular(double const& x) const
  // {
  //   return _A4gluon / ( 1 - x );
  // }
  // double P3gg::Local(double const& x) const
  // {
  //   const double B4gluon = 68587.64 - 18143.983e0 * _nf + 423.81135e0 * pow(_nf, 2) + 9.0672154e-1 * pow(_nf, 3);
  //   return log(1 - x) * _A4gluon + B4gluon;
  // }

  //_________________________________________________________________________________
  aP3gg::aP3gg(int const& nf, int const& imod):
    Expression(),
    _nf(nf),
    _imod(imod)
  {
    _A4gluon = 40880.330e0 - 11714.246e0 * _nf + 440.04876e0 * pow(_nf, 2) + 7.3627750e0 * pow(_nf, 3);
  }
  double aP3gg::Regular(double const& y) const
  {
    const int nf      = _nf;
    const int nf2     = _nf * _nf;
    const int nf3     = _nf * nf2;
    const double ym   = 1 / y;
    const double y1   = 1 - y;
    const double dl   = log(y);
    const double dl2  = dl * dl;
    const double dl3  = dl * dl2;
    const double dl4  = dl * dl3;
    const double dl5  = dl * dl4;
    const double dl6  = dl * dl5;
    const double dl1  = log(1 - y);
    const double dl12 = dl1 * dl1;
    const double dl13 = dl1 * dl12;
    const double dl14 = dl1 * dl13;

    // Known large-y coefficients [except delta(1-x)]
    const double ccoeff  = 8.5814120e4 - 1.3880515e4 * nf + 1.3511111e2 * nf2;
    const double dcoeff  = 5.4482808e4 - 4.3411337e3 * nf - 2.1333333e1 * nf2;

    const double x1l4cff = 5.6460905e1 * nf - 3.6213992e0 * nf2;
    const double x1l3cff = 2.4755054e2 * nf - 4.0559671e1 * nf2 + 1.5802469e0 * nf3;

    // Known small-x coefficients
    const double bfkl0  = - 8.3086173e3;
    const double bfkl1  = - 1.0691199e5 - 9.9638304e2 * nf;

    const double x0l6cff =  1.44e2 - 2.7786008e1 * nf + 7.9012346e-1 * nf2;
    const double x0l5cff = -1.44e2 - 1.6208066e2 * nf + 1.4380247e1 * nf2;
    const double x0l4cff =  2.6165784e4 - 3.3447551e3 * nf + 9.1522635e1 * nf2 - 1.9753086e-1 * nf3;

    // The resulting part of the function
    const double p3gg01 =
      + bfkl0 * dl3 * ym
      + bfkl1 * dl2 * ym
      + x0l6cff * dl6
      + x0l5cff * dl5
      + x0l4cff * dl4
      + ccoeff * dl1
      + dcoeff - _A4gluon
      + x1l4cff * y1 * dl14
      + x1l3cff * y1 * dl13;

    // The selected approximations for nf = 3,...,6
    double p3ggapp1 = 0;
    double p3ggapp2 = 0;
    if (nf == 3)
      {
        p3ggapp1 = p3gg01
                   - 421311. * y1 * dl * ym
                   - 325557. * y1 * ym
                   + 1679790. * y1
                   - 1456863. * y1 * y
                   + 3246307. * y1 * dl
                   + 2026324. * dl * dl
                   + 549188. * dl3
                   +   8337. * y1 * dl1
                   +  26718. * y1 * dl1 * dl1
                   -  27049. * y1 * y1 * dl13;
        p3ggapp2 = p3gg01
                   - 700113. * y1 * dl * ym
                   - 2300581. * y1 * ym
                   + 896407. * y1 * (1.+2. * y)
                   - 162733. * y1 * y * y
                   - 2661862. * y1 * dl
                   + 196759. * dl * dl
                   - 260607. * dl3
                   +  84068. * y1 * dl1
                   + 346318. * y1 * dl1 * dl1
                   + 315725. * dl * dl1 * dl1;
      }
    else if (nf == 4)
      {
        p3ggapp1 = p3gg01
                   - 437084. * y1 * dl * ym
                   - 361570. * y1 * ym
                   + 1696070. * y1
                   - 1457385. * y1 * y
                   + 3195104. * y1 * dl
                   + 2009021. * dl * dl
                   + 544380. * dl3
                   +  9938. * y1 * dl1
                   +  24376. * y1 * dl1 * dl1
                   -  22143. * y1 * y1 * dl13;
        p3ggapp2 = p3gg01
                   - 706649. * y1 * dl * ym
                   - 2274637. * y1 * ym
                   + 836544. * y1 * (1.+2. * y)
                   - 199929. * y1 * y * y
                   - 2683760. * y1 * dl
                   + 168802. * dl * dl
                   - 250799. * dl3
                   +  36967. * y1 * dl1
                   +  24530. * y1 * dl1 * dl1
                   -  71470. * y1 * y1 * dl1 * dl1;
      }
    else if (nf == 5)
      {
        p3ggapp1 = p3gg01
                   - 439426. * y1 * dl * ym
                   - 293679. * y1 * ym
                   + 1916281. * y1
                   - 1615883. * y1 * y
                   + 3648786. * y1 * dl
                   + 2166231. * dl * dl
                   + 594588. * dl3
                   +  50406. * y1 * dl1
                   +  24692. * y1 * dl1 * dl1
                   + 174067. * y1 * y1 * dl1;
        p3ggapp2 = p3gg01
                   - 705978. * y1 * dl * ym
                   - 2192234. * y1 * ym
                   + 1730508. * y1 * y
                   + 353143. * y1 * (2.-y * y)
                   - 2602682. * y1 * dl
                   + 178960. * dl * dl
                   - 218133. * dl3
                   +   2285. * y1 * dl1
                   +  19295. * y1 * dl1 * dl1
                   -  13719. * y1 * y1 * dl1 * dl1;
      }
    else if (nf == 6)
      {
        p3ggapp1 = p3gg01
                   - 476018. * y1 * dl * ym
                   - 469289. * y1 * ym
                   + 2049351. * y1
                   - 1589000. * y1 * y
                   + 3185549. * y1 * dl
                   + 1994521. * dl * dl
                   + 527723. * dl3
                   - 340674. * y1 * dl1
                   +  22460. * y1 * dl1 * dl1
                   - 394556. * dl * dl1;
        p3ggapp2 = p3gg01
                   - 709863. * y1 * dl * ym
                   - 2134347. * y1 * ym
                   + 1605315. * y1 * y
                   + 360743. * y1 * (2.-y * y)
                   - 2426250. * y1 * dl
                   + 230631. * dl * dl
                   - 185804. * dl3
                   - 7992.9 * y1 * dl1
                   + 15918. * y1 * dl1 * dl1
                   - 32771. * y1 * y1 * dl1;
      }
    else
      throw std::runtime_error(error("aP3gg::Regular", "nf out of range."));

    // We return one of the two error-band representatives or their average
    if (_imod == 1)
      return p3ggapp1;
    else if (_imod == 2)
      return p3ggapp2;
    else
      return 0.5 * ( p3ggapp1 + p3ggapp2 );
  }
  double aP3gg::Singular(double const& y) const
  {
    return _A4gluon / ( 1 - y );
  }
  double aP3gg::Local(double const& y) const
  {
    double B4gluon = 68587.64 - 18143.983e0 * _nf + 423.81135e0 * pow(_nf, 2) + 9.0672154e-1 * pow(_nf, 3);
    if (_imod == 1)
      B4gluon += - 0.2;
    if (_imod == 2)
      B4gluon += 0.2;
    return log(1 - y) * _A4gluon + B4gluon;
  }

  //_________________________________________________________________________________
  pP3gg::pP3gg(int const& nf):
    Expression(),
    _nf(nf)
  {
    const double nf2      = _nf * _nf;
    const double nf3      = _nf * nf2;
    const double d4AAonNA = 135. / 8.;
    const double d4FAonNA = 15. / 16.;
    const double d4FFonNA = 5. / 96.;
    const double zeta32   = zeta3 * zeta3;

    // Coefficient of the plus-prescripted term, i.e. the four-loop
    // gluon cusp anomalous dimension
    _csing = CA * CA * CA * CA * (84278./81. + zeta2*(-88400./81. - 352.*zeta3/3.) + 20944.*zeta3/27. - 16.*zeta32 + 1804.*zeta4 - 3608.*zeta5/9. - 2504.*zeta6/3.)
             + d4AAonNA * (-128.*zeta2 + 128.*zeta3/3. - 384.*zeta32 + 3520.*zeta5/3. - 992.*zeta6)
             + CA * CA * CA * _nf * (-24137./81. - 23104.*zeta3/27. + zeta2*(20320./81. + 448.*zeta3/3.) - 176.*zeta4/3. + 2096.*zeta5/9.)
             + CA * CA * CF * _nf * (-34066./81. + zeta2*(440./3. - 128.*zeta3) + 3712.*zeta3/9. - 176.*zeta4 + 160.*zeta5)
             + CA * CF * CF * _nf * (572./9. + 592.*zeta3/3. - 320.*zeta5)
             + d4FAonNA * _nf * (256.*zeta2 - 256.*zeta3/3. - 1280.*zeta5/3.)
             + CA * CA * nf2 * (923./81. - 608.*zeta2/81. + 2240.*zeta3/27. - 112.*zeta4/3.)
             + CA * CF * nf2 * (2392./81. - 640.*zeta3/9. + 32.*zeta4)
             + CA * nf3 * (-32./81. + 64.*zeta3/27.);

    // Coefficient of the delta function
    _cloc = CA * CA * CA * CA * (48443./486. + 770.*zeta32/3. + 8941.*zeta4/54. + zeta3*(48550./27. + 512.*zeta4/3.) - 14467.*zeta5/9. + zeta2*(2452./27. - 3566.*zeta3/9. + 200.*zeta5/3.) - 37477.*zeta6/108. + 1750.*zeta7/3.)
            + d4AAonNA * (64./9. - 704.*zeta32 + zeta3*(-672. - 64.*zeta4) - 476.*zeta4/3. - 440.*zeta5/3. + zeta2*(80. - 1168.*zeta3 + 320.*zeta5) - 814.*zeta6/9. + 2800.*zeta7)
            + CA * CA * CA * _nf * (-7. - 12749.*zeta3/27. - 836.*zeta32/3. + zeta2*(-2579./27. + 718.*zeta3/9.) - 1601.*zeta4/54. + 931.*zeta5/3. + 1727.*zeta6/54.)
            + CA * CA * CF * _nf * (-22627./486. + zeta2*(34./3. - 8.*zeta3) - 2182.*zeta3/9. + 232.*zeta32 + 65.*zeta4/3. - 80.*zeta5 + 280.*zeta6/9.)
            + CA * CF * CF * _nf * (-1859./27. + 176.*zeta3/9.)
            + CF * CF * CF * _nf * 23.
            + d4FAonNA * _nf * (224./9. + 320.*zeta3/3. + 256.*zeta32 + zeta2*(-160. + 608.*zeta3) + 664.*zeta4/3. - 4880.*zeta5/3. + 296.*zeta6/9.)
            + CA * CA * nf2 * (1352./81. + zeta2*(37./27. - 32.*zeta3/9.) + 289.*zeta3/27. + 200.*zeta4/27. - 8.*zeta5/9.)
            + CA * CF * nf2 * (3910./243. + 160.*zeta3/9.)
            + CF * CF * nf2 * (338./27. - 176.*zeta3/9.)
            + d4FFonNA * nf2 * (-704./9. + 512.*zeta3/3.)
            + CA * nf3 * (5./243.)
            + CF * nf3 * (154./243.);
  }
  double pP3gg::Regular(double const& x) const
  {
    const double nf2      = _nf * _nf;
    const double nf3      = _nf * nf2;
    const double d4AAonNA = 135. / 8.;
    const double d4FAonNA = 15. / 16.;
    const double d4FFonNA = 5. / 96.;
    const double zeta32   = zeta3 * zeta3;
    const double x2       = x * x;
    const double x3       = x * x2;
    const double x4       = x * x3;
    const double x5       = x * x4;
    const double x6       = x * x5;
    const double x7       = x * x6;
    const double omx      = 1 - x;
    const double omx2     = omx * omx;
    const double omx3     = omx * omx2;
    const double dl       = log(x);
    const double dl2      = dl * dl;
    const double dl3      = dl * dl2;
    const double dl4      = dl * dl3;
    const double dl5      = dl * dl4;
    const double dl6      = dl * dl5;
    const double dlm      = log(omx);
    const double dlm2     = dlm * dlm;
    const double dlm3     = dlm * dlm2;
    const double dlm4     = dlm * dlm3;
    const double dlm5     = dlm * dlm4;

    // The numerical coefficients parameterise the remainder after
    // subtracting the exact small- and large-x contributions up to
    // next-to-leading power, also included below.
    return CA * CA * CA * CA * (-672.62725655388*omx - 21405.33701682975*x + omx*x*(-230943.1888735089 - 225471.48718220647*x + 48453.76021050913*x2 + 417714.55475831334*x3 - 200266.8069647964*x4 + 20426.93997475408*x5 - 1872.97246043335*x6 + 55.5571904744*x7) + omx3*(-208366.48024772896*dlm + 27132.81052767582*dlm2 - 25960.11787236599*dlm3 + 631.25672030725*dlm4 - 471.59475333982*dlm5) + omx*(690.54719475103*dlm + 468.73169792955*dlm2 + 1.22821532227*dlm3 + 0.03568793344*dlm4 + 0.00042158242*dlm5) + omx2*(57205.29471551528*dlm + 28267.57737480811*dlm2 + 5207.68525936269*dlm3 + 444.77211374431*dlm4 + 18.84426075491*dlm5) + x4*(-241291.1740745521*dl - 80324.4489651995*dl2 + 1173585.8413862938*dl3 - 715130.680729955*dl4 + 121544.29104620373*dl5 - 22004.14235554498*dl6) + x3*(193011.81795782983*dl - 410615.7913421072*dl2 - 301856.41185610945*dl3 - 736820.1563492886*dl4 - 69670.98461095146*dl5 - 15154.75251698232*dl6) + x*(-19304.94436808282*dl - 4401.27084831363*dl2 - 750.51728301516*dl3 - 30.96966511003*dl4 + 39.43286148734*dl5 + 11.19896678698*dl6) + x2*(-103040.39905685312*dl + 1188284.0009139809*dl2 + 426684.06998257973*dl3 + 66375.15789382947*dl4 + 4939.28643784817*dl5 + 185.6855941407*dl6) + (177664./81. - 4288.*zeta2/3. + 704.*zeta3/3. + 864.*zeta4)*dlm - 90230./81. + 89696.*zeta2/81. + 8000.*zeta3/27. - 128.*zeta2*zeta3/3. + 16.*zeta32 - 5192.*zeta4/3. + 728.*zeta5/9. + 2504.*zeta6/3. + 10710632./405. - 94830682./(729.*x) - 688648.*dl/81. - 5003648.*dl/(243.*x) + 5551.*dl2 - 77120.*dl2/(81.*x) - 16586.*dl3/81. + 548.*dl4/3. - 16.*dl5/9. + 16.*dl6/9. + (-140548./27. + 380432./(27.*x) + 38840.*dl/9. - 8368.*dl/(9.*x) - 544.*dl2 - 704.*dl2/x + 1408.*dl3/3. - 256.*dl3/(3.*x))*zeta3 + (2568. - 976./(3.*x))*zeta32 + zeta2*(693728./135. + 2157296./(81.*x) - 99208.*dl/27. + 102016.*dl/(27.*x) + 14648.*dl2/9. + 2144.*dl2/(9.*x) - 256.*dl3 + 232.*dl4/3. + (-352./5. - 16720./(9.*x) + 3072.*dl + 512.*dl/x)*zeta3) + (-18826./9. + 152780./(9.*x) - 12616.*dl/3. + 10208.*dl/(3.*x) + 2920.*dl2 + 80.*dl2/x)*zeta4 + (-1524. + 201784./(9.*x) + 6720.*dl + 2464.*dl/x)*zeta5 + (152482./9. + 7528./x)*zeta6)
           + d4AAonNA * (-8761.71586268341*x + omx*x*(-785298.2827613415 - 742196.7595075363*x + 144795.06742724671*x2 + 1353275.5930091522*x3 - 566882.4809929635*x4 + 50461.38138678463*x5 - 3287.01250877461*x6 - 143.79842086404*x7) + omx3*(-798716.387469886*dlm + 97151.58977111052*dlm2 - 104386.69603178484*dlm3 + 2442.23166367752*dlm4 - 1940.92098835035*dlm5) + omx*(2462.3192798391*dlm + 119.91011598919*dlm2 + 4.98666223982*dlm3 + 0.14472351467*dlm4 + 0.00170755921*dlm5) + omx2*(262876.26497304573*dlm + 123790.83133073125*dlm2 + 22101.2993909683*dlm3 + 1876.81617985689*dlm4 + 78.58251293645*dlm5) + x4*(-757554.6255638183*dl - 208962.2740136348*dl2 + 3913157.458722879*dl3 - 2303227.4768815055*dl4 + 399950.974390876*dl5 - 69673.76821636628*dl6) + x3*(635877.4770527118*dl - 1355171.3756163553*dl2 - 857208.7314787062*dl3 - 2424285.8183444026*dl4 - 224492.37946376187*dl5 - 50304.73099702356*dl6) + x*(-44125.37292414974*dl - 12138.84457037039*dl2 + 1557.81621946789*dl3 - 232.39266579141*dl4 - 0.43711384423*dl5 - 0.00369081608*dl6) + x2*(-370467.51477389655*dl + 4017244.8581988183*dl2 + 1447220.2827059336*dl3 + 226212.4918956026*dl4 + 16877.90730937889*dl5 + 638.34412862815*dl6) + 128.*zeta2 - 128.*zeta3/3. + 384.*zeta32 - 3520.*zeta5/3. + 992.*zeta6 - 1168./15. - 736./(3.*x) + (-8064. - 3008./(3.*x))*zeta3 + (2880. + 128./x)*zeta32 + zeta2*(-253216./15. + 128./(3.*x) + 8832.*dl - 3264.*dl2 + 384.*dl3 + (-57344./5. + 23936./(3.*x) + 4608.*dl + 3072.*dl/x)*zeta3) + (33120. + 21472./(3.*x) - 9600.*dl + 1920.*dl2)*zeta4 + (1376. + 11968./(3.*x))*zeta5 + (9136./3. - 1984./x)*zeta6)
           + CA * CA * CA * _nf * (157.22717417274*omx - 3326.35554576748*x + omx*x*(-16586.73660187697 - 8545.09234118515*x - 1764.14305489645*x2 + 9374.10424853974*x3 + 11975.20757977286*x4 - 2670.2317773672*x5 + 504.05892313465*x6 - 61.73838007902*x7) + omx3*(-24932.0579322605*dlm + 1221.88802626692*dlm2 - 4324.36915720458*dlm3 + 59.21192102805*dlm4 - 87.95618489448*dlm5) + omx*(-301.76151486535*dlm - 102.52935092831*dlm2 + 0.21617245274*dlm3 + 0.00624755276*dlm4 + 7.340169e-05*dlm5) + omx2*(18741.46831096989*dlm + 7150.2065376952*dlm2 + 1164.99389864545*dlm3 + 93.92329128378*dlm4 + 3.76115438809*dlm5) + x3*(7502.62504656108*dl - 15413.78474952404*dl2 + 16892.77660411377*dl3 - 24973.93150965187*dl4 - 1458.02654251534*dl5 - 601.88425917279*dl6) + x4*(-675.87694040451*dl + 8044.209311203*dl2 + 50751.02556099728*dl3 - 14354.70759616448*dl4 + 4245.95599745458*dl5 - 210.72408152704*dl6) + x*(-1938.07657008894*dl - 589.53501839156*dl2 - 202.08165741035*dl3 - 173.5960853969*dl4 - 1.34378779495*dl5 + 0.44435461425*dl6) + x2*(-9687.40794267585*dl + 64667.78639460285*dl2 + 23352.68275021392*dl3 + 3784.72041750339*dl4 + 289.34571095656*dl5 + 11.57721599294*dl6) + (-41504./81. + 640.*zeta2/3. - 896.*zeta3/3.)*dlm + 30281./81. - 21616.*zeta2/81. + 18784.*zeta3/27. - 448.*zeta2*zeta3/3. + 136.*zeta4/3. - 2096.*zeta5/9. + 2766676./405. - 6213535./(243.*x) - 390572.*dl/81. - 356608.*dl/(81.*x) + 107906.*dl2/81. - 14912.*dl2/(81.*x) - 2876.*dl3/9. + 320.*dl4/9. - 32.*dl5/9. + (-59428./27. + 41824./(9.*x) + 9440.*dl/9. + 4288.*dl/(9.*x) - 704.*dl2 - 128.*dl2/(3.*x))*zeta3 - 832.*zeta32/3. + zeta2*(3818282./405. + 146116./(27.*x) + 16792.*dl/9. + 23872.*dl/(27.*x) + 14396.*dl2/9. + 416.*dl2/(9.*x) + 8.*dl3/3. + 80.*dl4/3. + (-27248./15. + 352./(9.*x) - 96.*dl)*zeta3) + (10124./9. + 60526./(27.*x) - 7160.*dl/3. + 96.*dl/x - 52.*dl2)*zeta4 + (-6592./3. - 880./(9.*x))*zeta5 - 2589.*zeta6)
           + CA * CA * CF * _nf * (8.0*omx + 27097.11821721959*x + omx*x*(6433.88676457653 - 231718.22127137755*x + 7138.36491972824*x2 - 166.41817546403*x3 + 2.95563322057*x4 + 5.37624250434*x5 - 1.03256282075*x6) + omx2*(1258.15772725835*dlm + 232.9912568912*dlm2 + 45.01497829961*dlm3) + omx3*(2452.18685957297*dlm - 379.29074698908*dlm2 + 201.90207145901*dlm3) + omx*(-275.41838797973*dlm - 192.49731237041*dlm2 + 24.48846294597*dlm3 + 13.40869578262*dlm4 + 1.790406e-05*dlm5) + x2*(-95975.33014501532*dl - 19002.56394063277*dl2 - 1599.28338370936*dl3 - 81.59056889528*dl4) + x3*(-121978.60508226225*dl + 35789.08536330593*dl2 - 3947.07559631724*dl3 + 604.5064526452*dl4) + x*(-3881.17082551054*dl + 142.7020925954*dl2 - 276.54229078206*dl3 + 132.94436085369*dl4 - 40.3815556601*dl5 - 6.39996250012*dl6) + (-880./3. + 256.*zeta3)*dlm + 33418./81. - 440.*zeta2/3. - 3712.*zeta3/9. + 128.*zeta2*zeta3 + 176.*zeta4 - 160.*zeta5 - 2004176./81. + 102657155./(2187.*x) + 9428.*dl/27. + 5369072.*dl/(729.*x) - 196420.*dl2/27. + 78976.*dl2/(243.*x) - 38410.*dl3/81. - 917.*dl4/3. - 232.*dl5/45. - 8.*dl6/3. + (134536./81. - 233216./(27.*x) - 187040.*dl/27. - 7744.*dl/(9.*x) + 488.*dl2/9. + 256.*dl2/(3.*x) - 3136.*dl3/9.)*zeta3 - 3352.*zeta32/3. + zeta2*(-92216./9. - 2364848./(243.*x) - 195712.*dl/81. - 37184.*dl/(27.*x) - 81812.*dl2/27. - 832.*dl2/(9.*x) + 944.*dl3/27. - 904.*dl4/9. + (34064./9. - 128./(3.*x) + 1504.*dl/3.)*zeta3) + (15626./27. - 34744./(9.*x) + 38716.*dl/9. - 2624.*dl/(9.*x) - 1472.*dl2/3.)*zeta4 + (-18104./3. - 8512./(9.*x) - 4336.*dl)*zeta5 - 2988.*zeta6)
           + CA * CF * CF * _nf * (6088.37300194238*x + omx*x*(-248.12874880765 - 59.68615963991*x - 22.11559960855*x2 + 138.85990844957*x3 - 476.07697993223*x4 + 40.25607907313*x5 - 1.80098726123*x6 - 0.60536501944*x7) + omx2*(-60.20427725364*dlm - 269.13491278121*dlm2 - 83.2260101179*dlm3 + 0.34325225171*dlm4 - 0.1820384194*dlm5) + omx*(183.50362634807*dlm + 392.77444217544*dlm2 + 2.76784813817*dlm3 - 24.5188506797*dlm4 - 3.88859e-06*dlm5) + omx3*(875.53597010869*dlm - 1558.48863129745*dlm2 + 38.13378224033*dlm3 - 68.51143093424*dlm4 + 1.81784864334*dlm5) + x4*(-174.89651686724*dl - 76.60280290784*dl2 + 1242.20681897261*dl3 - 1121.44398742172*dl4 + 158.41829150245*dl5 - 41.04799488369*dl6) + x3*(216.85266023148*dl - 41.41993795936*dl2 - 1432.0382782645*dl3 - 1057.32679103555*dl4 - 122.24188716309*dl5 - 18.94393169474*dl6) + x*(-3098.84352962664*dl - 134.82041831516*dl2 + 344.70279527142*dl3 - 89.18624653937*dl4 - 16.31113434631*dl5 - 1.36296311694*dl6) + x2*(-238.12787942104*dl + 729.21587066643*dl2 + 488.7646756273*dl3 + 66.84968931533*dl4 + 4.02382395468*dl5 + 0.13490951887*dl6) - 572./9. - 592.*zeta3/3. + 320.*zeta5 - 534679./162. - 665036./(243.*x) - 106951.*dl/81. - 4360.*dl/(27.*x) + 39854.*dl2/81. + 17230.*dl3/81. + 1997.*dl4/27. - 32.*dl5/45. + 8.*dl6/9. + (-53896./27. + 224000./(81.*x) + 18832.*dl/27. + 3200.*dl/(9.*x) - 1120.*dl2/9. - 128.*dl3)*zeta3 - 1360.*zeta32/3. + zeta2*(314408./81. + 205856./(243.*x) + 98348.*dl/81. + 64.*dl/x + 12712.*dl2/27. - 4480.*dl3/27. - 20.*dl4 + (-17632./9. + 1408./(9.*x) - 5312.*dl/3.)*zeta3) + (-351692./27. - 1592./(3.*x) - 29944.*dl/9. - 384.*dl/x - 1868.*dl2)*zeta4 + (63136./9. - 18880./(9.*x) + 2864.*dl/3.)*zeta5 + 14858.*zeta6/3.)
           + CF * CF * CF * _nf * (-31.34494086757*x + omx*x*(11945.25485099003 + 69047.59454257328*x - 3940.1795720147*x2 + 192.36809052157*x3 - 18.63971032218*x4 + 1.29494145931*x5 - 0.03597616583*x6) + omx2*(4750.16369900273*dlm + 976.97182375899*dlm2 + 99.92727165142*dlm3) + omx3*(5883.84196223569*dlm - 1250.20755568207*dlm2 + 165.73630152207*dlm3) + omx*(62.68737361598*dlm - 197.97053415597*dlm2 - 25.67410619736*dlm3 + 11.10873707853*dlm4 - 3.11741e-05*dlm5) + x3*(44106.64459519633*dl - 14842.14978324788*dl2 + 1512.42993913639*dl3 - 268.96022567675*dl4) + x2*(31780.78634971863*dl + 5011.87943424485*dl2 + 345.14809942741*dl3 + 33.44592954781*dl4) + x*(377.16638293137*dl + 1335.94808448067*dl2 + 107.07369899374*dl3 + 76.18159465334*dl4 + 3.64224713691*dl5 + 0.07405154166*dl6) - 2207./2. + 1760./(3.*x) - 4675.*dl/3. - 1463.*dl2/3. - 1322.*dl3/9. - 65.*dl4/3. - 8.*dl5/45. - 2.*dl6/9. + (9496./3. - 64./(3.*x) + 7456.*dl/3. + 400.*dl2 + 1120.*dl3/9.)*zeta3 + 944.*zeta32/3. + zeta2*(-2676. - 176./x + 52.*dl + 524.*dl2/3. + 72.*dl3 + 148.*dl4/9. + (-768. + 1024./(9.*x) + 64.*dl/3.)*zeta3) + (9198. - 2096./(3.*x) + 268.*dl + 812.*dl2/3.)*zeta4 + (-2336./3. + 640./(3.*x) - 1856.*dl/3.)*zeta5 - 6206.*zeta6)
           + d4FAonNA * _nf * (20717.90303351916*x + omx*x*(-3859.38228394473 + 645.34798395111*x - 1601.01067807251*x2 - 4028.17729889091*x3 + 6138.33172870406*x4 - 1025.67441029447*x5 + 164.24360353301*x6 - 17.45184534644*x7) + omx3*(-956.92542971802*dlm - 958.51862836898*dlm2 - 592.10195360103*dlm3 - 18.44537577079*dlm4 - 13.94609425988*dlm5) + omx*(-3096.14725936128*dlm + 188.4254620439*dlm2 + 0.03477273024*dlm3 + 0.00100081958*dlm4 + 1.171046e-05*dlm5) + omx2*(6737.38000283861*dlm + 1764.27528969295*dlm2 + 247.91184076744*dlm3 + 18.46785516078*dlm4 + 0.69092402083*dlm5) + x*(-19392.12593458356*dl + 1440.71728697045*dl2 - 1160.22326551744*dl3 + 115.91095643915*dl4 - 0.00067164702*dl5 - 6.04361e-06*dl6) + x2*(-806.9883715336*dl + 263.98546149128*dl2 - 905.09029156644*dl3 - 59.28506714858*dl4 - 2.44632690328*dl5 + 0.07153604864*dl6) + x3*(-373.9766095822*dl + 1960.99784312721*dl2 + 8452.03473044887*dl3 + 4295.80179534757*dl4 + 625.29706462831*dl5 + 69.77842827852*dl6) + x4*(3692.83799079136*dl + 3032.47333387421*dl2 - 4107.47306242922*dl3 + 6800.7933295248*dl4 - 697.80427085756*dl5 + 262.50588242101*dl6) - 256.*zeta2 + 256.*zeta3/3. + 1280.*zeta5/3. + 1792./15. + 8000./(9.*x) + (26624. + 768./x)*zeta3 - 8960.*zeta32 + zeta2*(133888./5. - 1792./(9.*x) + 5376.*dl + 3456.*dl2 + 128.*dl3 + 64.*dl4 + (-59904./5. - 2560./(3.*x) - 9216.*dl)*zeta3) + (-17824. - 39136./(9.*x) - 3840.*dl - 3840.*dl2)*zeta4 + (-6144. - 4352./(3.*x))*zeta5 - 27696.*zeta6)
           + CA * CA * nf2 * (2.37037037037*omx - 29.06787444816*x + omx*x*(-305.75784594262 - 634.41261159114*x - 926.51225145978*x2 + 85.54759894412*x3 - 20.68504629043*x4 + 4.62335355026*x5 - 0.75877868704*x6) + omx3*(-77.61526644304*dlm - 5.23872200328*dlm2 - 8.12437113508*dlm3) + omx2*(46.87127208742*dlm - 0.23648739029*dlm2 - 0.6015397896*dlm3) + omx*(36.49004806903*dlm + 13.1973799124*dlm2 - 0.00342177779*dlm3 - 0.00012384484*dlm4 - 1.82281e-06*dlm5) + x3*(-904.51839383546*dl - 437.02224509618*dl2 - 51.56116210472*dl3 - 18.79517723304*dl4) + x2*(-1151.73770544462*dl - 126.49613598901*dl2 - 24.60491128414*dl3 - 1.88483122693*dl4) + x*(-5.93493939255*dl + 132.86553073702*dl2 + 12.17066329643*dl3 - 4.88073075654*dl4 + 0.17798398921*dl5 + 2.20211e-06*dl6) - 1115./81. + 608.*zeta2/81. - 2240.*zeta3/27. + 112.*zeta4/3. + 1216./81.*dlm + 262532./405. - 177535./(243.*x) - 35960.*dl/81. - 12880.*dl/(81.*x) + 11660.*dl2/81. - 616.*dl3/27. + 16.*dl4/9. + (-13576./27. + 656./(9.*x) + 608.*dl/9. - 448.*dl/(9.*x))*zeta3 + 128.*zeta32/3. + zeta2*(70034./405. + 12748./(81.*x) - 1168.*dl/9. + 1472.*dl/(27.*x) + 296.*dl2/9. - 16.*dl3/3. + 2624.*zeta3/15.) + (-4114./9. - 2800./(27.*x) + 152.*dl)*zeta4 + 112.*zeta5 + 496.*zeta6/3.)
           + CA * CF * nf2 * (-331.96459465344*x + omx*x*(-317.72335335372 + 7038.24255934123*x - 292.78765210778*x2 + 6.69063464645*x3 - 4.39840053114*x4 + 0.8432062786*x5 - 0.27864490379*x6) + omx3*(-447.14746084473*dlm + 54.43001100256*dlm2 - 35.9613377372*dlm3) + omx2*(-235.79244324029*dlm - 32.24689722745*dlm2 - 4.50213538813*dlm3) + omx*(181.99071411423*dlm - 4.50299188132*dlm2 - 16.00107254987*dlm3 - 1.62966126089*dlm4 - 3.6423e-07*dlm5) + x3*(3368.99037229768*dl - 961.72362022907*dl2 + 107.45882244433*dl3 - 15.24175914854*dl4) + x2*(3044.9686692328*dl + 264.73146045168*dl2 + 86.86800861713*dl3 + 2.43275425121*dl4) + x*(409.0954850098*dl - 50.50102346703*dl2 + 209.1205747149*dl3 + 46.0936918337*dl4 - 0.94827328288*dl5 - 1.30503e-06*dl6) - 2392./81. + 640.*zeta3/9. - 32.*zeta4 - 190852./81. + 5697790./(2187.*x) + 146032.*dl/81. + 317120.*dl/(729.*x) - 59660.*dl2/81. + 4160.*dl3/27. - 596.*dl4/27. + 16.*dl5/9. + zeta2*(-86872./81. - 31784./(81.*x) - 17984.*dl/81. - 10880.*dl/(81.*x) - 4960.*dl2/27. - 320.*dl3/27. - 4736.*zeta3/9.) + (154952./81. - 7328./(27.*x) + 3968.*dl/27. + 512.*dl/(9.*x) + 1648.*dl2/9.)*zeta3 + (35944./27. + 2000./(27.*x) - 4264.*dl/9.)*zeta4 + 112.*zeta5/3.)
           + CF * CF * nf2 * (-6303.82395150857*x + omx*x*(733.65493078348 - 435.57940043363*x + 184.37992243051*x2 - 6.96155423193*x3 + 3.58624094501*x4 - 0.62497751971*x5 + 0.17281313105*x6) + omx2*(259.91918060109*dlm + 62.45141039557*dlm2 + 2.11060381787*dlm3) + omx3*(535.35176889647*dlm - 91.74971808011*dlm2 + 35.33020175139*dlm3) + omx*(-65.61347454314*dlm - 10.0684214504*dlm2 + 13.19113983102*dlm3 + 1.62983663424*dlm4 + 2.92438e-06*dlm5) + x3*(271.38424704937*dl - 5.60028847874*dl2 + 11.26923349195*dl3 + 0.33844151846*dl4) + x2*(152.9296276169*dl - 27.77782183181*dl2 - 11.10081542292*dl3 + 4.93986068116*dl4) + x*(519.92306687346*dl + 366.97150789642*dl2 - 34.50983271931*dl3 - 1.03762306637*dl4 + 5.68887424005*dl5 + 0.44444428966*dl6) + 754277./81. - 3561920./(2187.*x) + 471742.*dl/81. - 145984.*dl/(729.*x) + 238684.*dl2/81. + 35468.*dl3/81. + 2488.*dl4/27. + 184.*dl5/45. + 4.*dl6/9. + (-37568./27. + 832./(3.*x) - 15136.*dl/27. + 256.*dl/(9.*x) - 1088.*dl2/9.)*zeta3 + zeta2*(33808./81. + 6304./(27.*x) + 7912.*dl/81. + 4096.*dl/(81.*x) - 1648.*dl2/27. + 304.*dl3/27. + 1408.*zeta3/9.) + (-40264./27. + 1120./(9.*x) - 776.*dl/9.)*zeta4 + 512.*zeta5/9.)
           + d4FFonNA * nf2 * (-227.01379588468*x + omx*x*(234.94903507299 - 116338.65318118548*x + 3678.95386114268*x2 - 212.62674433699*x3 + 27.93259237938*x4 - 3.95026883557*x5 + 0.24819050711*x6) + omx3*(-502.37591139816*dlm + 92.60882305268*dlm2 - 32.54130491485*dlm3) + omx2*(-158.39322660471*dlm - 32.32789092353*dlm2 - 2.25375414157*dlm3) + omx*(240.78655042422*dlm + 61.49879180527*dlm2 - 0.01057566641*dlm3 - 0.00037722087*dlm4 - 5.47098e-06*dlm5) + x2*(-49505.82339141107*dl - 9177.9612888786*dl2 - 836.92165348691*dl3 - 40.60774625876*dl4) + x3*(-63066.1303734229*dl + 18806.74650857915*dl2 - 2084.44332121083*dl3 + 294.24585903601*dl4) + x*(247.46389165892*dl - 428.28064013364*dl2 + 44.20949096491*dl3 + 0.06921748741*dl4 + 0.00168438463*dl5 + 1.732631e-05*dl6) + 1088./15. - 7168./(9.*x) + (-7168. + 512./(3.*x))*zeta3 + 2048.*zeta32 + zeta2*(-20864./15. + 2048./(9.*x) + 3584.*zeta3/5.) + (-3520. + 2048./(9.*x))*zeta4 + 2304.*zeta5 + 7936.*zeta6)
           + CA * nf3 * (3.18508214696*x + omx*x*(-5.13877707961 + 9.79580198922*x - 1.35692445198*x2 + 0.00611909087*x3 - 0.07527270185*x4 + 0.02050020687*x5 - 0.01014146571*x6) + omx3*(-1.57516024745*dlm - 0.7446517314*dlm2) + omx2*(-4.51701288459*dlm - 0.5423203445*dlm2 - 0.04580713281*dlm3) + omx*(-0.46541993789*dlm - 1.33576368483*dlm2 - 0.000128221*dlm3 - 2.58837e-06*dlm4) + x3*(1.61400295114*dl - 0.45497467819*dl2) + x2*(-6.77300838442*dl + 1.524558563*dl2 + 0.02748943403*dl3) + x*(1.56971105712*dl + 1.06782994995*dl2 - 0.19706475289*dl3 + 1.819533e-05*dl4 + 2.8913e-07*dl5) + 32./81. - 64.*zeta3/27. + 458./81. + 160./(243.*x) - 460.*dl/81. + 152.*dl2/81. - 16.*dl3/81. + (-608./81. + 64.*dl/27.)*zeta2 + 64.*zeta3/(27.*x))
           + CF * nf3 * (-39.69626729247*x + omx*x*(-35.95064826027 + 15.48614689313*x + 4.86346040279*x2 + 0.16790609697*x3 + 0.14361316138*x4 - 0.02542714414*x5 + 0.01733878777*x6) + omx3*(-17.56900302415*dlm + 7.00906554263*dlm2) + omx2*(-5.6463305259*dlm + 2.04019381972*dlm2 - 0.09553353233*dlm3) + omx*(-4.20818909017*dlm - 1.18699967808*dlm2 + 1.18509780148*dlm3 - 1.60089e-06*dlm4) + x3*(-5.78871004469*dl + 1.34771348086*dl2) + x2*(18.0110964627*dl - 13.68077400704*dl2 + 0.76210943955*dl3) + x*(-5.59608824671*dl - 8.57720636313*dl2 + 2.86373140703*dl3 - 0.14816632567*dl4 - 2.8855e-07*dl5) - 352./9. - 1088./(243.*x) + 2864.*dl/81. - 1120.*dl2/81. + 184.*dl3/81. - 4.*dl4/27. + (2944./81. - 736.*dl/27. + 32.*dl2/9.)*zeta2 + (64./3. + 128./(9.*x) + 256.*dl/9.)*zeta3 - 160.*zeta4/9.);
  }
  double pP3gg::Singular(double const& x) const
  {
    return _csing / ( 1 - x );
  }
  double pP3gg::Local(double const& x) const
  {
    return _cloc + _csing * log(1 - x);
  }

  //_________________________________________________________________________________
  P3gg::P3gg(int const& nf):
    Expression(),
    _nf(nf)
  {
    const double nf2      = _nf * _nf;
    const double nf3      = _nf * nf2;
    const double d4AAonNA = 135. / 8.;
    const double d4FAonNA = 15. / 16.;
    const double d4FFonNA = 5. / 96.;
    const double zeta32   = zeta3 * zeta3;

    // Coefficient of the plus-prescripted term, i.e. the four-loop
    // gluon cusp anomalous dimension
    _csing = CA * CA * CA * CA * (84278./81. + zeta2*(-88400./81. - 352.*zeta3/3.) + 20944.*zeta3/27. - 16.*zeta32 + 1804.*zeta4 - 3608.*zeta5/9. - 2504.*zeta6/3.)
             + d4AAonNA * (-128.*zeta2 + 128.*zeta3/3. - 384.*zeta32 + 3520.*zeta5/3. - 992.*zeta6)
             + CA * CA * CA * _nf * (-24137./81. - 23104.*zeta3/27. + zeta2*(20320./81. + 448.*zeta3/3.) - 176.*zeta4/3. + 2096.*zeta5/9.)
             + CA * CA * CF * _nf * (-34066./81. + zeta2*(440./3. - 128.*zeta3) + 3712.*zeta3/9. - 176.*zeta4 + 160.*zeta5)
             + CA * CF * CF * _nf * (572./9. + 592.*zeta3/3. - 320.*zeta5)
             + d4FAonNA * _nf * (256.*zeta2 - 256.*zeta3/3. - 1280.*zeta5/3.)
             + CA * CA * nf2 * (923./81. - 608.*zeta2/81. + 2240.*zeta3/27. - 112.*zeta4/3.)
             + CA * CF * nf2 * (2392./81. - 640.*zeta3/9. + 32.*zeta4)
             + CA * nf3 * (-32./81. + 64.*zeta3/27.);

    // Coefficient of the delta function
    _cloc = CA * CA * CA * CA * (48443./486. + 770.*zeta32/3. + 8941.*zeta4/54. + zeta3*(48550./27. + 512.*zeta4/3.) - 14467.*zeta5/9. + zeta2*(2452./27. - 3566.*zeta3/9. + 200.*zeta5/3.) - 37477.*zeta6/108. + 1750.*zeta7/3.)
            + d4AAonNA * (64./9. - 704.*zeta32 + zeta3*(-672. - 64.*zeta4) - 476.*zeta4/3. - 440.*zeta5/3. + zeta2*(80. - 1168.*zeta3 + 320.*zeta5) - 814.*zeta6/9. + 2800.*zeta7)
            + CA * CA * CA * _nf * (-7. - 12749.*zeta3/27. - 836.*zeta32/3. + zeta2*(-2579./27. + 718.*zeta3/9.) - 1601.*zeta4/54. + 931.*zeta5/3. + 1727.*zeta6/54.)
            + CA * CA * CF * _nf * (-22627./486. + zeta2*(34./3. - 8.*zeta3) - 2182.*zeta3/9. + 232.*zeta32 + 65.*zeta4/3. - 80.*zeta5 + 280.*zeta6/9.)
            + CA * CF * CF * _nf * (-1859./27. + 176.*zeta3/9.)
            + CF * CF * CF * _nf * 23.
            + d4FAonNA * _nf * (224./9. + 320.*zeta3/3. + 256.*zeta32 + zeta2*(-160. + 608.*zeta3) + 664.*zeta4/3. - 4880.*zeta5/3. + 296.*zeta6/9.)
            + CA * CA * nf2 * (1352./81. + zeta2*(37./27. - 32.*zeta3/9.) + 289.*zeta3/27. + 200.*zeta4/27. - 8.*zeta5/9.)
            + CA * CF * nf2 * (3910./243. + 160.*zeta3/9.)
            + CF * CF * nf2 * (338./27. - 176.*zeta3/9.)
            + d4FFonNA * nf2 * (-704./9. + 512.*zeta3/3.)
            + CA * nf3 * (5./243.)
            + CF * nf3 * (154./243.);
  }
  double P3gg::Regular(double const& x) const
  {
    // Close to x = 1 the exact expression suffers from large numerical
    // cancellations between terms proportional to inverse powers of
    // 1 - x. In this region, use the parameterisation whose x -> 1
    // limit is exact up to next-to-leading power.
    if (x > 0.999)
      return pP3gg{_nf}.Regular(x);

    // Harmonic polylogarithms up to weight 6
    double wx = x;
    int nw = 6;
    int n1 = -1;
    int n2 = 1;
    double Hr1[3], Hr2[9], Hr3[27], Hr4[81], Hr5[243], Hr6[729];
    apf_hplog6_(&wx, &nw, Hr1, Hr2, Hr3, Hr4, Hr5, Hr6, &n1, &n2);

    // weight 1
    const double Hm1 = Hr1[0];
    const double H0  = Hr1[1];
    const double H1  = Hr1[2];

    // weight 2
    const double Hm1m1 = Hr2[0];
    const double H0m1  = Hr2[1];
    const double Hm10  = Hr2[3];
    const double H00   = Hr2[4];
    const double H10   = Hr2[5];
    const double H01   = Hr2[7];
    const double H11   = Hr2[8];

    // weight 3
    const double Hm1m1m1 = Hr3[0];
    const double H0m1m1  = Hr3[1];
    const double Hm10m1  = Hr3[3];
    const double H00m1   = Hr3[4];
    const double H10m1   = Hr3[5];
    const double Hm1m10  = Hr3[9];
    const double H0m10   = Hr3[10];
    const double Hm100   = Hr3[12];
    const double H000    = Hr3[13];
    const double H100    = Hr3[14];
    const double H010    = Hr3[16];
    const double H110    = Hr3[17];
    const double Hm101   = Hr3[21];
    const double H001    = Hr3[22];
    const double H101    = Hr3[23];
    const double H011    = Hr3[25];
    const double H111    = Hr3[26];

    // weight 4
    const double H0m1m1m1 = Hr4[1];
    const double Hm10m1m1 = Hr4[3];
    const double H00m1m1  = Hr4[4];
    const double H10m1m1  = Hr4[5];
    const double Hm1m10m1 = Hr4[9];
    const double H0m10m1  = Hr4[10];
    const double Hm100m1  = Hr4[12];
    const double H000m1   = Hr4[13];
    const double H100m1   = Hr4[14];
    const double H010m1   = Hr4[16];
    const double H110m1   = Hr4[17];
    const double Hm1m1m10 = Hr4[27];
    const double H0m1m10  = Hr4[28];
    const double Hm10m10  = Hr4[30];
    const double H00m10   = Hr4[31];
    const double H10m10   = Hr4[32];
    const double Hm1m100  = Hr4[36];
    const double H0m100   = Hr4[37];
    const double Hm1000   = Hr4[39];
    const double H0000    = Hr4[40];
    const double H1000    = Hr4[41];
    const double H0100    = Hr4[43];
    const double H1100    = Hr4[44];
    const double Hm1010   = Hr4[48];
    const double H0010    = Hr4[49];
    const double H1010    = Hr4[50];
    const double H0110    = Hr4[52];
    const double H1110    = Hr4[53];
    const double Hm1m101  = Hr4[63];
    const double H0m101   = Hr4[64];
    const double Hm1001   = Hr4[66];
    const double H0001    = Hr4[67];
    const double H1001    = Hr4[68];
    const double H0101    = Hr4[70];
    const double H1101    = Hr4[71];
    const double Hm1011   = Hr4[75];
    const double H0011    = Hr4[76];
    const double H1011    = Hr4[77];
    const double H0111    = Hr4[79];
    const double H1111    = Hr4[80];

    // weight 5
    const double Hm1m1m1m10 = Hr5[81];
    const double H0m1m1m10  = Hr5[82];
    const double Hm10m1m10  = Hr5[84];
    const double H00m1m10   = Hr5[85];
    const double H10m1m10   = Hr5[86];
    const double Hm1m10m10  = Hr5[90];
    const double H0m10m10   = Hr5[91];
    const double Hm100m10   = Hr5[93];
    const double H000m10    = Hr5[94];
    const double H100m10    = Hr5[95];
    const double H010m10    = Hr5[97];
    const double H110m10    = Hr5[98];
    const double Hm1m1m100  = Hr5[108];
    const double H0m1m100   = Hr5[109];
    const double Hm10m100   = Hr5[111];
    const double H00m100    = Hr5[112];
    const double H10m100    = Hr5[113];
    const double Hm1m1000   = Hr5[117];
    const double H0m1000    = Hr5[118];
    const double Hm10000    = Hr5[120];
    const double H00000     = Hr5[121];
    const double H10000     = Hr5[122];
    const double H01000     = Hr5[124];
    const double H11000     = Hr5[125];
    const double Hm10100    = Hr5[129];
    const double H00100     = Hr5[130];
    const double H10100     = Hr5[131];
    const double H01100     = Hr5[133];
    const double H11100     = Hr5[134];
    const double Hm1m1010   = Hr5[144];
    const double H0m1010    = Hr5[145];
    const double Hm10010    = Hr5[147];
    const double H00010     = Hr5[148];
    const double H10010     = Hr5[149];
    const double H01010     = Hr5[151];
    const double H11010     = Hr5[152];
    const double Hm10110    = Hr5[156];
    const double H00110     = Hr5[157];
    const double H10110     = Hr5[158];
    const double H01110     = Hr5[160];
    const double H11110     = Hr5[161];
    const double Hm1m1m101  = Hr5[189];
    const double H0m1m101   = Hr5[190];
    const double Hm10m101   = Hr5[192];
    const double H00m101    = Hr5[193];
    const double H10m101    = Hr5[194];
    const double Hm1m1001   = Hr5[198];
    const double H0m1001    = Hr5[199];
    const double Hm10001    = Hr5[201];
    const double H00001     = Hr5[202];
    const double H10001     = Hr5[203];
    const double H01001     = Hr5[205];
    const double H11001     = Hr5[206];
    const double Hm10101    = Hr5[210];
    const double H00101     = Hr5[211];
    const double H10101     = Hr5[212];
    const double H01101     = Hr5[214];
    const double H11101     = Hr5[215];
    const double Hm1m1011   = Hr5[225];
    const double H0m1011    = Hr5[226];
    const double Hm10011    = Hr5[228];
    const double H00011     = Hr5[229];
    const double H10011     = Hr5[230];
    const double H01011     = Hr5[232];
    const double H11011     = Hr5[233];
    const double Hm10111    = Hr5[237];
    const double H00111     = Hr5[238];
    const double H10111     = Hr5[239];
    const double H01111     = Hr5[241];

    // weight 6
    const double H0m1m1m1m10 = Hr6[244];
    const double H00m1m1m10  = Hr6[247];
    const double H10m1m1m10  = Hr6[248];
    const double H0m10m1m10  = Hr6[253];
    const double Hm100m1m10  = Hr6[255];
    const double H000m1m10   = Hr6[256];
    const double H100m1m10   = Hr6[257];
    const double H010m1m10   = Hr6[259];
    const double H110m1m10   = Hr6[260];
    const double H0m1m10m10  = Hr6[271];
    const double Hm10m10m10  = Hr6[273];
    const double H00m10m10   = Hr6[274];
    const double H10m10m10   = Hr6[275];
    const double Hm1m100m10  = Hr6[279];
    const double H0m100m10   = Hr6[280];
    const double Hm1000m10   = Hr6[282];
    const double H0000m10    = Hr6[283];
    const double H1000m10    = Hr6[284];
    const double H0100m10    = Hr6[286];
    const double H1100m10    = Hr6[287];
    const double Hm1010m10   = Hr6[291];
    const double H0010m10    = Hr6[292];
    const double H1010m10    = Hr6[293];
    const double H0110m10    = Hr6[295];
    const double H1110m10    = Hr6[296];
    const double H0m1m1m100  = Hr6[325];
    const double Hm10m1m100  = Hr6[327];
    const double H00m1m100   = Hr6[328];
    const double H10m1m100   = Hr6[329];
    const double Hm1m10m100  = Hr6[333];
    const double H0m10m100   = Hr6[334];
    const double Hm100m100   = Hr6[336];
    const double H000m100    = Hr6[337];
    const double H100m100    = Hr6[338];
    const double H010m100    = Hr6[340];
    const double H110m100    = Hr6[341];
    const double Hm1m1m1000  = Hr6[351];
    const double H0m1m1000   = Hr6[352];
    const double Hm10m1000   = Hr6[354];
    const double H00m1000    = Hr6[355];
    const double H10m1000    = Hr6[356];
    const double Hm1m10000   = Hr6[360];
    const double H0m10000    = Hr6[361];
    const double Hm100000    = Hr6[363];
    const double H000000     = Hr6[364];
    const double H100000     = Hr6[365];
    const double H010000     = Hr6[367];
    const double H110000     = Hr6[368];
    const double Hm101000    = Hr6[372];
    const double H001000     = Hr6[373];
    const double H101000     = Hr6[374];
    const double H011000     = Hr6[376];
    const double H111000     = Hr6[377];
    const double Hm1m10100   = Hr6[387];
    const double H0m10100    = Hr6[388];
    const double Hm100100    = Hr6[390];
    const double H000100     = Hr6[391];
    const double H100100     = Hr6[392];
    const double H010100     = Hr6[394];
    const double H110100     = Hr6[395];
    const double Hm101100    = Hr6[399];
    const double H001100     = Hr6[400];
    const double H101100     = Hr6[401];
    const double H011100     = Hr6[403];
    const double Hm1m1m1010  = Hr6[432];
    const double H0m1m1010   = Hr6[433];
    const double Hm10m1010   = Hr6[435];
    const double H00m1010    = Hr6[436];
    const double H10m1010    = Hr6[437];
    const double Hm1m10010   = Hr6[441];
    const double H0m10010    = Hr6[442];
    const double Hm100010    = Hr6[444];
    const double H000010     = Hr6[445];
    const double H100010     = Hr6[446];
    const double H010010     = Hr6[448];
    const double H110010     = Hr6[449];
    const double Hm101010    = Hr6[453];
    const double H001010     = Hr6[454];
    const double H101010     = Hr6[455];
    const double H011010     = Hr6[457];
    const double Hm1m10110   = Hr6[468];
    const double H0m10110    = Hr6[469];
    const double Hm100110    = Hr6[471];
    const double H000110     = Hr6[472];
    const double H100110     = Hr6[473];
    const double H010110     = Hr6[475];
    const double H001110     = Hr6[481];
    const double H011110     = Hr6[484];
    const double H0m1m1m101  = Hr6[568];
    const double Hm10m1m101  = Hr6[570];
    const double H00m1m101   = Hr6[571];
    const double H10m1m101   = Hr6[572];
    const double Hm1m10m101  = Hr6[576];
    const double H0m10m101   = Hr6[577];
    const double Hm100m101   = Hr6[579];
    const double H000m101    = Hr6[580];
    const double H100m101    = Hr6[581];
    const double H010m101    = Hr6[583];
    const double H110m101    = Hr6[584];
    const double Hm1m1m1001  = Hr6[594];
    const double H0m1m1001   = Hr6[595];
    const double Hm10m1001   = Hr6[597];
    const double H00m1001    = Hr6[598];
    const double H10m1001    = Hr6[599];
    const double Hm1m10001   = Hr6[603];
    const double H0m10001    = Hr6[604];
    const double Hm100001    = Hr6[606];
    const double H000001     = Hr6[607];
    const double H100001     = Hr6[608];
    const double H010001     = Hr6[610];
    const double H110001     = Hr6[611];
    const double Hm101001    = Hr6[615];
    const double H001001     = Hr6[616];
    const double H101001     = Hr6[617];
    const double H011001     = Hr6[619];
    const double Hm1m10101   = Hr6[630];
    const double H0m10101    = Hr6[631];
    const double Hm100101    = Hr6[633];
    const double H000101     = Hr6[634];
    const double H100101     = Hr6[635];
    const double H010101     = Hr6[637];
    const double H001101     = Hr6[643];
    const double H011101     = Hr6[646];
    const double Hm1m1m1011  = Hr6[675];
    const double H0m1m1011   = Hr6[676];
    const double Hm10m1011   = Hr6[678];
    const double H00m1011    = Hr6[679];
    const double H10m1011    = Hr6[680];
    const double Hm1m10011   = Hr6[684];
    const double H0m10011    = Hr6[685];
    const double Hm100011    = Hr6[687];
    const double H000011     = Hr6[688];
    const double H100011     = Hr6[689];
    const double H010011     = Hr6[691];
    const double H001011     = Hr6[697];
    const double H011011     = Hr6[700];
    const double H0m10111    = Hr6[712];
    const double H000111     = Hr6[715];
    const double H010111     = Hr6[718];
    const double H001111     = Hr6[724];

    // Colour factors and auxiliary variables
    const double nf2      = _nf * _nf;
    const double nf3      = _nf * nf2;
    const double d4AAonNA = 135. / 8.;
    const double d4FAonNA = 15. / 16.;
    const double d4FFonNA = 5. / 96.;
    const double zeta32   = zeta3 * zeta3;
    const double x2       = x * x;
    const double omx      = 1 - x;
    const double xm1      = x - 1;
    const double xm12     = xm1 * xm1;
    const double xm13     = xm1 * xm12;
    const double xp1      = 1 + x;
    const double xp12     = xp1 * xp1;
    const double xp13     = xp1 * xp12;
    const double dlm      = log(omx);
    return CA * CA * CA * CA * (165403526./1215. - 94830682./(729.*x) - 166667696.*x/1215. + 94830682.*x2/729. + (-4893092./45. - 1984./(27.*xm1) - 5003648./(243.*x) - 3245918.*x/135. - 27057412.*x2/243. - 4664./(135.*xp1))*H0 + (146894./405. + 352580./(243.*x) - 146894.*x/405. - 352580.*x2/243.)*H1 + (-56720./9. - 177664./(81.*xm1) + 674480./(81.*x) + 124496.*x/27. - 159992.*x2/27. - 824./(9.*xp1))*H01 + (1572568./135. - 64./(135.*xm12) - 87976./(135.*xm1) + 50560./(27.*x) + 829976.*x/135. + 4348544.*x2/405. - 64./(9.*xp1))*H001 + (-3507896./135. + 64./(135.*xm13) + 128./(135.*xm12) - 409552./(135.*xm1) + 216392.*x/27. - 783560.*x2/27. + 25096./(9.*xp1))*H0001 + (-22096./3. + 176./(9.*xm1) - 17120.*x/9. - 51040.*x2/3. - 352./(9.*xp1))*H00001 + (-5312. - 1728./xm1 + 11072.*x - 3456.*x2 + 1728./xp1)*H000001 + (14464./3. + 3200./(3.*xm1) + 1920.*x + 6400.*x2/3. - 3200./(3.*xp1))*H0000m10 + (28192./9. - 4048./(9.*xm1) - 192.*x + 76736.*x2/9. - 64./(9.*xp13) + 128./(9.*xp12) + 336./xp1)*H000m10 + (-5504./3. + 5632./(3.*xm1) + 11264.*x2/3. - 5632./(3.*xp1))*H000m101 + (1680064./135. + 12520./(9.*xm1) + 4288./(9.*x) + 102928.*x/27. + 103664.*x2/9. - 64./(135.*xp13) - 832./(135.*xp12) - 218648./(135.*xp1))*H00m10 + (153952./45. - 9856./(9.*xm1) - 1408./(3.*x) + 248128.*x/45. + 33088.*x2/3. + 4576./(9.*xp1))*H00m101 + (8832. + 9664./(3.*xm1) + 2816./x + 18304.*x/3. + 27776.*x2/3. - 18112./(3.*xp1))*H00m1001 + (-2972872./135. - 27160./(27.*xm1) + 152576./(27.*x) + 840104.*x/135. - 7857136.*x2/405. - 64./(135.*xp12) - 448./(45.*xp1))*H0m10 + (720752./135. - 128./(135.*xm13) - 256./(135.*xm12) + 269264./(135.*xm1) - 3872./(9.*x) + 108496.*x/27. + 13808.*x2/3. - 4288./xp1)*H0m101 + (104704./9. - 2464./(3.*xm1) + 11968./(3.*x) + 118304.*x/9. + 130240.*x2/9.)*H0m1001 + (42112./3. + 4352./(3.*xm1) + 18688./(3.*x) + 31360.*x/3. + 27392.*x2/3. - 7680./xp1)*H0m10001 + (922912./27. + 2831776./(81.*x) + 12950944.*x/405. + 2831776.*x2/81. - 892736./(405.*xp1))*Hm10 + (-862792./135. + 128./(135.*xm12) + 64./(45.*xm1) - 2144384./(405.*x) - 859976.*x/135. - 2144384.*x2/405. + 64./(3.*xp1))*Hm101 + (71000./9. + 128408./(27.*x) + 19544.*x/9. + 128408.*x2/27. - 17152./(3.*xp1))*Hm1001 + (16512. + 108416./(9.*x) + 48832.*x/3. + 108416.*x2/9. - 704./(3.*xp1))*Hm10001 + (34688./3. + 17344./(3.*x) + 17344.*x/3. + 17344.*x2/3. - 17344./(3.*xp1))*Hm100001 + (19104562./405. - 84584./(81.*xm1) - 154240./(81.*x) + 740126.*x/405. + 2975380.*x2/81. + 427828./(405.*xp1))*H00 + (-534524./81. - 177664./(81.*xm1) + 577228./(81.*x) + 356860.*x/81. - 577228.*x2/81.)*H10 + (21512./9. + 12584./(81.*x) - 21512.*x/9. - 12584.*x2/81.)*H11 + (992./9. - 13216./(27.*x) - 992.*x/9. + 13216.*x2/27.)*H101 + (-40976./9. - 23792./(9.*xm1) + 12592./(9.*x) + 17120.*x/9. - 12592.*x2/9. - 128./(9.*xp12) + 64./(3.*xp1))*H1001 + (-59264./15. - 2464./(9.*xm1) + 42592./(9.*x) + 165472.*x/45. - 42592.*x2/9.)*H10001 + (-19072./3. - 9536./(3.*xm1) + 9536./(3.*x) + 9536.*x/3. - 9536.*x2/3.)*H100001 + (15136./3. - 64./(3.*xm1) - 12032./(27.*x) + 4352.*x/3. + 36928.*x2/9. + 32./(9.*xp1))*H010 + (29008./27. - 13216./(27.*x) + 23248.*x/27. + 13216.*x2/27. + 64./(9.*xp1))*H011 + (-40576./9. - 8576./(3.*xm1) + 17152./(9.*x) + 5504.*x/9. - 17152.*x2/9.)*H0101 + (-4224. - 704./(3.*xm1) + 2112./x + 18656.*x/9. - 37312.*x2/9. - 128./(9.*xp13) + 256./(9.*xp12) + 608./(3.*xp1))*H01001 + (-3264. - 8704./(3.*xm1) + 8576./(3.*x) + 16448.*x/3. - 2944.*x2 + 128./(3.*xp1))*H010001 + (-146624./9. - 10720./(3.*xm1) + 4288./(3.*x) + 52624.*x/9. - 450896.*x2/27. + 64./(9.*xp12) + 704./xp1)*H0010 + (-14624./3. - 8576./(3.*xm1) + 17152./(9.*x) - 832.*x/3. - 48736.*x2/27. + 128./(9.*xp12) - 64./(3.*xp1))*H0011 + (-14144./3. - 704./(3.*xm1) + 2816./(3.*x) + 256.*x/3. - 18304.*x2/3.)*H00101 + (-2624. - 7936./(3.*xm1) + 2304./x + 16832.*x/3. - 8960.*x2/3. + 1024./(3.*xp1))*H001001 + (-78208./9. - 3520./(9.*xm1) - 4096.*x/9. - 124960.*x2/9. + 64./(9.*xp13) - 128./(9.*xp12) - 32./(9.*xp1))*H00010 + (-84416./9. - 4928./(9.*xm1) - 37184.*x/9. - 95744.*x2/9. + 128./(9.*xp13) - 256./(9.*xp12) - 64./(9.*xp1))*H00011 + (-2304. - 2560./xm1 + 1536./x + 6400.*x - 3584.*x2 + 1024./xp1)*H000101 + (-14848./3. - 6784./(3.*xm1) + 9856.*x - 13568.*x2/3. + 6784./(3.*xp1))*H000010 + (-10496./3. - 8192./(3.*xm1) + 7424.*x - 16384.*x2/3. + 8192./(3.*xp1))*H000011 + (6016./3. - 5888./(3.*xm1) + 1024.*x - 11776.*x2/3. + 5888./(3.*xp1))*H000m1m10 + (1664. + 2688./xm1 + 2560.*x + 5376.*x2 - 2688./xp1)*H000m100 + (-3584. - 3968./(3.*xm1) - 768./x - 1280.*x/3. - 10240.*x2/3. + 6272./(3.*xp1))*H00m10m10 + (-20128./5. - 128./(9.*xm13) - 256./(9.*xm12) + 8512./(9.*xm1) + 1408./(3.*x) + 128.*x/45. - 71456.*x2/9. - 1408./(9.*xp1))*H00m1m10 + (-28160./3. - 2688./xm1 - 1024./x - 1024.*x - 6400.*x2 + 3712./xp1)*H00m1m101 + (253952./45. + 64./(9.*xm13) + 128./(9.*xm12) - 13408./(9.*xm1) - 2816./(3.*x) + 65120.*x/9. + 148720.*x2/9. + 2992./(9.*xp1))*H00m100 + (13184./3. + 4096./(3.*xm1) + 1536./x + 9088.*x/3. + 12800.*x2/3. - 8704./(3.*xp1))*H00m1010 + (27904./3. + 5120./(3.*xm1) + 1536./x + 2816.*x/3. + 14848.*x2/3. - 9728./(3.*xp1))*H00m1011 + (-11264./3. - 1280./(3.*xm1) - 1664./x - 2944.*x - 7552.*x2/3. + 6272./(3.*xp1))*H0m100m10 + (-29632./9. - 128./(9.*xm13) - 256./(9.*xm12) + 2176./(9.*xm1) + 704./x - 16448.*x/9. - 3520.*x2)*H0m10m10 + (-33280./3. - 1536./xm1 - 2560./x - 8192.*x/3. - 5632.*x2 + 4096./xp1)*H0m10m101 + (109648./27. + 128./(9.*xm12) - 11984./(9.*xm1) - 1568./(3.*x) + 30752.*x/27. + 155008.*x2/27. + 8576./(3.*xp1))*H0m1m10 + (-16768./3. + 3520./(9.*xm1) + 2816./(3.*x) - 33728.*x/9. - 30976.*x2/9.)*H0m1m101 + (-59392./3. - 7168./(3.*xm1) - 17920./(3.*x) - 7680.*x - 10752.*x2 + 25088./(3.*xp1))*H0m1m1001 + (223984./15. - 64./(135.*xm13) - 1088./(135.*xm12) + 224512./(135.*xm1) - 23648./(9.*x) - 75176.*x/27. + 348088.*x2/27. - 6432./xp1)*H0m100 + (50560./9. - 3520./(9.*xm1) + 7744./(3.*x) + 61120.*x/9. + 64064.*x2/9.)*H0m1010 + (43136./9. - 2816./(9.*xm1) + 1408./x + 41600.*x/9. + 26752.*x2/9.)*H0m1011 + (4096. + 512./xm1 + 1024./x + 1024.*x + 2048.*x2 - 1536./xp1)*H0m10101 + (10496. + 3584./(3.*xm1) + 12800./(3.*x) + 21248.*x/3. + 6656.*x2 - 16384./(3.*xp1))*H0m10010 + (12288. + 4096./(3.*xm1) + 10240./(3.*x) + 10240.*x/3. + 6144.*x2 - 14336./(3.*xp1))*H0m10011 + (-12800./3. - 6272./(3.*x) - 2176.*x - 6272.*x2/3. + 6272./(3.*xp1))*Hm1000m10 + (-46736./15. - 2288./x - 152528.*x/45. - 2288.*x2 - 2464./(9.*xp1))*Hm100m10 + (-21760./3. - 10880./(3.*x) - 10880.*x/3. - 10880.*x2/3. + 10880./(3.*xp1))*Hm100m101 + (5552./3. + 128./(9.*xm12) + 64./(3.*xm1) + 70448./(27.*x) + 42320.*x/9. + 70448.*x2/27. + 8576./(3.*xp1))*Hm10m10 + (-4864. - 11264./(9.*x) - 4864.*x - 11264.*x2/9.)*Hm10m101 + (-50176./3. - 25088./(3.*x) - 25088.*x/3. - 25088.*x2/3. + 25088./(3.*xp1))*Hm10m1001 + (-344024./135. - 1811984./(405.*x) - 344024.*x/135. - 1811984.*x2/405.)*Hm1m10 + (-69712./9. + 11408./(9.*x) - 18256.*x/9. + 11408.*x2/9. + 17152./(3.*xp1))*Hm1m101 + (-11392. - 52096./(9.*x) - 11392.*x - 52096.*x2/9.)*Hm1m1001 + (-19456. - 9728./x - 9728.*x - 9728.*x2 + 9728./xp1)*Hm1m10001 + (-2598904./135. + 64./(135.*xm12) + 32./(45.*xm1) - 167704./(9.*x) - 866792.*x/45. - 167704.*x2/9. - 32./(3.*xp1))*Hm100 + (2064. + 72080./(27.*x) + 1904.*x/3. + 72080.*x2/27. - 4288./(3.*xp1))*Hm1010 + (224. - 2720./(27.*x) + 224.*x - 2720.*x2/27.)*Hm1011 + (3200. + 1408./x + 3200.*x + 1408.*x2)*Hm10101 + (1024. + 1792./(3.*x) + 1280.*x/3. + 1792.*x2/3. - 1792./(3.*xp1))*Hm101001 + (11136. + 73216./(9.*x) + 11136.*x + 73216.*x2/9.)*Hm10010 + (8064. + 32384./(9.*x) + 8064.*x + 32384.*x2/9.)*Hm10011 + (4096. + 2048./x + 2048.*x + 2048.*x2 - 2048./xp1)*Hm100101 + (32000./3. + 15872./(3.*x) + 5376.*x + 15872.*x2/3. - 15872./(3.*xp1))*Hm100010 + (30208./3. + 14848./(3.*x) + 5120.*x + 14848.*x2/3. - 14848./(3.*xp1))*Hm100011 + (-184228./27. - 32./(135.*xm12) - 4136./(45.*xm1) + 274732.*x/45. - 292888.*x2/27. + 32./(135.*xp12) + 2104./(45.*xp1))*H000 + (6400. + 3200./xm1 - 3200./x - 3200.*x + 3200.*x2)*H1000m10 + (21904./3. - 1408./(3.*xm1) - 47696./(9.*x) - 23312.*x/3. + 47696.*x2/9.)*H100m10 + (14080./3. + 7040./(3.*xm1) - 7040./(3.*x) - 7040.*x/3. + 7040.*x2/3.)*H100m101 + (-45520./9. + 4288./(3.*xm1) + 52960./(27.*x) + 6480.*x - 52960.*x2/27. - 128./(9.*xp12) + 64./(3.*xp1))*H10m10 + (-6272./15. - 7744./(9.*xm1) - 16192./(9.*x) - 19904.*x/45. + 16192.*x2/9.)*H10m101 + (12032./3. + 6016./(3.*xm1) - 6016./(3.*x) - 6016.*x/3. + 6016.*x2/3.)*H10m1001 + (58688./27. - 14816./(27.*xm1) - 77632./(27.*x) - 73504.*x/27. + 77632.*x2/27.)*H100 + (992./9. - 13216./(27.*x) - 992.*x/9. + 13216.*x2/27.)*H110 + (-704. - 704./(9.*x) + 704.*x + 704.*x2/9.)*H11001 + (-13312./3. - 6656./(3.*xm1) + 6656./(3.*x) + 6656.*x/3. - 6656.*x2/3.)*H110001 + (-11968./3. - 8576./(3.*xm1) + 17152./(9.*x) + 3392.*x/3. - 17152.*x2/9.)*H1010 + (-3072. - 1536./xm1 + 1536./x + 1536.*x - 1536.*x2)*H101001 + (-8416./3. - 704./(3.*xm1) + 3168./x + 7712.*x/3. - 3168.*x2)*H10010 + (-3072. - 1536./xm1 + 1536./x + 1536.*x - 1536.*x2)*H100101 + (-16384./3. - 8192./(3.*xm1) + 8192./(3.*x) + 8192.*x/3. - 8192.*x2/3.)*H100010 + (-11264./3. - 5632./(3.*xm1) + 5632./(3.*x) + 5632.*x/3. - 5632.*x2/3.)*H100011 + (7040. + 10624./(3.*xm1) - 7552./(3.*x) - 4608.*x + 13696.*x2/3. - 1024./xp1)*H0100m10 + (46976./9. + 704./(3.*xm1) + 704./(3.*x) - 51520.*x/9. + 68288.*x2/9. - 128./(9.*xp13) + 256./(9.*xp12) + 2176./(9.*xp1))*H010m10 + (896. + 3584./(3.*xm1) - 3584./(3.*x) - 2688.*x + 3584.*x2/3.)*H010m101 + (-104368./9. - 10720./(3.*xm1) + 27248./(9.*x) + 41872.*x/9. - 96544.*x2/9. - 64./(9.*xp12) - 96./xp1)*H0100 + (-40576./9. - 8576./(3.*xm1) + 17152./(9.*x) + 5504.*x/9. - 17152.*x2/9.)*H0110 + (-10240./3. - 1536./xm1 + 4352./(3.*x) + 1280.*x - 4864.*x2/3. + 256./(3.*xp1))*H011001 + (-7808./3. + 5632./(3.*x) + 6016.*x/3. - 11264.*x2/3.)*H01010 + (-3072. - 1536./xm1 + 1536./x + 1536.*x - 1536.*x2)*H010101 + (-11776./3. - 2816./xm1 + 2816./x + 13568.*x/3. - 2816.*x2)*H010010 + (-8960./3. - 1536./xm1 + 1536./x + 4864.*x/3. - 1536.*x2)*H010011 + (-256./3. + 1408./xm1 - 256./x + 3200.*x/3. + 2560.*x2 - 1152./xp1)*H0010m10 + (-46672./9. - 3344./(9.*xm1) + 5632./(3.*x) + 10400.*x/3. - 80432.*x2/9. - 64./(9.*xp13) + 128./(9.*xp12) + 1264./(9.*xp1))*H00100 + (-14144./3. - 704./(3.*xm1) + 2816./(3.*x) + 256.*x/3. - 18304.*x2/3.)*H00110 + (-3072. - 1536./xm1 + 1536./x + 1536.*x - 1536.*x2)*H001101 + (-3072. - 2816./xm1 + 2560./x + 5632.*x - 3072.*x2 + 256./xp1)*H001010 + (-3072. - 1536./xm1 + 1536./x + 1536.*x - 1536.*x2)*H001011 + (-8896./3. - 6976./(3.*xm1) + 1280./x + 9408.*x - 10112.*x2/3. + 3136./(3.*xp1))*H000100 + (-2304. - 2560./xm1 + 1536./x + 6400.*x - 3584.*x2 + 1024./xp1)*H000110 + (-3072. - 1536./xm1 + 1536./x + 1536.*x - 1536.*x2)*H000111 + (8704. + 4096./(3.*xm1) + 512./x - 5120.*x/3. + 9728.*x2/3. - 5632./(3.*xp1))*H00m1m1m10 + (-22528./3. - 9920./(3.*xm1) - 1792./x - 6656.*x/3. - 25216.*x2/3. + 15296./(3.*xp1))*H00m1m100 + (14528./3. + 2304./xm1 + 3072./x + 32128.*x/3. + 7680.*x2 - 5376./xp1)*H00m1000 + (5120. + 512./xm1 + 1024./x + 2048.*x2 - 1536./xp1)*H0m10m1m10 + (-39680./3. - 1536./xm1 - 4352./x - 17920.*x/3. - 7424.*x2 + 5888./xp1)*H0m10m100 + (5120. + 512./xm1 + 1024./x + 2048.*x2 - 1536./xp1)*H0m1m10m10 + (5504./9. + 256./(9.*xm13) + 512./(9.*xm12) - 128./(9.*xm1) - 1408./x + 1024.*x/9. - 1408.*x2)*H0m1m1m10 + (38912./3. + 2048./xm1 + 1024./x - 5120.*x/3. + 5120.*x2 - 3072./xp1)*H0m1m1m101 + (-81664./9. - 128./(9.*xm13) - 256./(9.*xm12) + 672./xm1 + 3520./(3.*x) - 5472.*x - 85184.*x2/9.)*H0m1m100 + (-8704. - 2560./(3.*xm1) - 10240./(3.*x) - 14848.*x/3. - 5120.*x2 + 12800./(3.*xp1))*H0m1m1010 + (-8192. - 2048./(3.*xm1) - 8192./(3.*x) - 8192.*x/3. - 4096.*x2 + 10240./(3.*xp1))*H0m1m1011 + (10720. + 64./(9.*xm13) + 128./(9.*xm12) - 5312./(9.*xm1) + 7040./x + 47360.*x/3. + 158048.*x2/9. - 704./(3.*xp1))*H0m1000 + (10048./3. + 1664./(3.*xm1) + 1280./x + 8128.*x/3. + 7168.*x2/3. - 5504./(3.*xp1))*H0m10100 + (4096. + 512./xm1 + 1024./x + 1024.*x + 2048.*x2 - 1536./xp1)*H0m10110 + (10240./3. + 5120./(3.*x) + 5120.*x/3. + 5120.*x2/3. - 5120./(3.*xp1))*Hm100m1m10 + (-29824./3. - 14912./(3.*x) - 14912.*x/3. - 14912.*x2/3. + 14912./(3.*xp1))*Hm100m100 + (3072. + 1536./x + 1536.*x + 1536.*x2 - 1536./xp1)*Hm10m10m10 + (384. - 1408./x + 384.*x - 1408.*x2)*Hm10m1m10 + (6144. + 3072./x + 3072.*x + 3072.*x2 - 3072./xp1)*Hm10m1m101 + (-7616. - 37312./(9.*x) - 7616.*x - 37312.*x2/9.)*Hm10m100 + (-25600./3. - 12800./(3.*x) - 12800.*x/3. - 12800.*x2/3. + 12800./(3.*xp1))*Hm10m1010 + (-20480./3. - 10240./(3.*x) - 10240.*x/3. - 10240.*x2/3. + 10240./(3.*xp1))*Hm10m1011 + (11264./3. + 5632./(3.*x) + 5632.*x/3. + 5632.*x2/3. - 5632./(3.*xp1))*Hm1m100m10 + (384. - 1408./x + 384.*x - 1408.*x2)*Hm1m10m10 + (6144. + 3072./x + 3072.*x + 3072.*x2 - 3072./xp1)*Hm1m10m101 + (2336./3. - 256./(9.*xm12) - 128./(3.*xm1) + 992./(27.*x) + 7136.*x/9. + 992.*x2/27.)*Hm1m1m10 + (-45056./(9.*x) - 45056.*x2/9.)*Hm1m1m101 + (45056./3. + 22528./(3.*x) + 22528.*x/3. + 22528.*x2/3. - 22528./(3.*xp1))*Hm1m1m1001 + (1960./9. + 128./(9.*xm12) + 64./(3.*xm1) + 158504./(27.*x) + 26360.*x/3. + 158504.*x2/27. + 8576./xp1)*Hm1m100 + (-6528. - 40832./(9.*x) - 6528.*x - 40832.*x2/9.)*Hm1m1010 + (-3328. - 14080./(9.*x) - 3328.*x - 14080.*x2/9.)*Hm1m1011 + (-4096. - 2048./x - 2048.*x - 2048.*x2 + 2048./xp1)*Hm1m10101 + (-44032./3. - 22016./(3.*x) - 22016.*x/3. - 22016.*x2/3. + 22016./(3.*xp1))*Hm1m10010 + (-32768./3. - 16384./(3.*x) - 16384.*x/3. - 16384.*x2/3. + 16384./(3.*xp1))*Hm1m10011 + (126568./9. - 64./(9.*xm12) - 32./(3.*xm1) + 340544./(27.*x) + 25048.*x/3. + 340544.*x2/27. - 17152./(3.*xp1))*Hm1000 + (-8704./3. - 4096./(3.*x) - 1536.*x - 4096.*x2/3. + 4096./(3.*xp1))*Hm1010m10 + (11824./3. + 28336./(9.*x) + 11824.*x/3. + 28336.*x2/9.)*Hm10100 + (3200. + 1408./x + 3200.*x + 1408.*x2)*Hm10110 + (1024. + 512./x + 512.*x + 512.*x2 - 512./xp1)*Hm101010 + (14336./3. + 2432./x + 7040.*x/3. + 2432.*x2 - 2432./xp1)*Hm100100 + (4096. + 2048./x + 2048.*x + 2048.*x2 - 2048./xp1)*Hm100110 + (-62240./3. + 32./(135.*xm13) + 64./(135.*xm12) - 191336./(135.*xm1) + 343424.*x/27. - 324736.*x2/9. + 32./(135.*xp13) - 64./(135.*xp12) + 194584./(135.*xp1))*H0000 + (-18944./3. - 3072./xm1 + 3072./x + 9728.*x/3. - 3072.*x2)*H100m1m10 + (9088. + 13504./(3.*xm1) - 13504./(3.*x) - 13760.*x/3. + 13504.*x2/3.)*H100m100 + (-7168./3. - 3328./(3.*xm1) + 3328./(3.*x) + 1280.*x - 3328.*x2/3.)*H10m10m10 + (-3104./3. + 2816./(3.*xm1) - 352./(9.*x) + 5920.*x/3. + 352.*x2/9.)*H10m1m10 + (-2560. - 1280./xm1 + 1280./x + 1280.*x - 1280.*x2)*H10m1m101 + (12208./5. - 12320./(9.*xm1) - 12496./(3.*x) - 171472.*x/45. + 12496.*x2/3.)*H10m100 + (5120./3. + 2560./(3.*xm1) - 2560./(3.*x) - 2560.*x/3. + 2560.*x2/3.)*H10m1010 + (4096./3. + 2048./(3.*xm1) - 2048./(3.*x) - 2048.*x/3. + 2048.*x2/3.)*H10m1011 + (-69184./9. - 24760./(9.*xm1) + 173104./(27.*x) + 44392.*x/9. - 173104.*x2/27. - 64./(9.*xp12) + 32./(3.*xp1))*H1000 + (31744./3. + 15872./(3.*xm1) - 15872./(3.*x) - 15872.*x/3. + 15872.*x2/3.)*H1100m10 + (27904./3. + 2816./(3.*xm1) - 36608./(9.*x) - 25088.*x/3. + 36608.*x2/9.)*H110m10 + (8192./3. + 4096./(3.*xm1) - 4096./(3.*x) - 4096.*x/3. + 4096.*x2/3.)*H110m101 + (-29536./9. - 8576./(3.*xm1) + 10384./(9.*x) + 416.*x - 10384.*x2/9. - 128./(9.*xp12) + 64./(3.*xp1))*H1100 + (-3072. - 1536./xm1 + 1536./x + 1536.*x - 1536.*x2)*H110010 + (6144. + 3072./xm1 - 3072./x - 3072.*x + 3072.*x2)*H1010m10 + (-7360./3. - 704./(3.*xm1) + 28864./(9.*x) + 6656.*x/3. - 28864.*x2/9.)*H10100 + (-3072. - 1536./xm1 + 1536./x + 1536.*x - 1536.*x2)*H101010 + (-15104./3. - 7552./(3.*xm1) + 7552./(3.*x) + 7552.*x/3. - 7552.*x2/3.)*H100100 + (-3072. - 1536./xm1 + 1536./x + 1536.*x - 1536.*x2)*H100110 + (-6016. - 5888./(3.*xm1) + 2560./(3.*x) + 2944.*x/3. - 3072.*x2 + 3328./(3.*xp1))*H010m1m10 + (3456. + 7808./(3.*xm1) - 2048./x - 14720.*x/3. + 9472.*x2/3. - 1664./(3.*xp1))*H010m100 + (-6528. - 704./xm1 + 4224./x + 8032.*x - 86944.*x2/9. - 64./(9.*xp13) + 128./(9.*xp12) + 1088./(9.*xp1))*H01000 + (8064. + 3072./xm1 - 6400./(3.*x) - 6272.*x/3. + 12032.*x2/3. - 2816./(3.*xp1))*H0110m10 + (-32128./9. - 704./(3.*xm1) + 5632./(3.*x) + 4192.*x/3. - 40832.*x2/9. - 128./(9.*xp13) + 256./(9.*xp12) + 2528./(9.*xp1))*H01100 + (-3072. - 1536./xm1 + 1536./x + 1536.*x - 1536.*x2)*H011010 + (-3840. - 2816./xm1 + 8576./(3.*x) + 13696.*x/3. - 8320.*x2/3. - 128./(3.*xp1))*H010100 + (-3072. - 1536./xm1 + 1536./x + 1536.*x - 1536.*x2)*H010110 + (-4672./3. - 2816./xm1 + 2048./x + 21248.*x/3. - 3584.*x2 + 768./xp1)*H001000 + (-1856. - 7424./(3.*xm1) + 2304./x + 17344.*x/3. - 7936.*x2/3. + 512./(3.*xp1))*H001100 + (-3072. - 1536./xm1 + 1536./x + 1536.*x - 1536.*x2)*H001110 + (50176./3. + 2048./xm1 + 2560./x - 2560.*x/3. + 6656.*x2 - 4608./xp1)*H0m1m1m100 + (-45376./3. - 4736./(3.*xm1) - 20608./(3.*x) - 35392.*x/3. - 30080.*x2/3. + 8448./xp1)*H0m1m1000 + (6272. + 640./xm1 + 4736./x + 10496.*x + 6016.*x2 - 5376./xp1)*H0m10000 + (9216. + 4608./x + 4608.*x + 4608.*x2 - 4608./xp1)*Hm10m1m100 + (-16896. - 8448./x - 8448.*x - 8448.*x2 + 8448./xp1)*Hm10m1000 + (9216. + 4608./x + 4608.*x + 4608.*x2 - 4608./xp1)*Hm1m10m100 + (768. - 47872./(9.*x) + 768.*x - 47872.*x2/9.)*Hm1m1m100 + (26624./3. + 13312./(3.*x) + 13312.*x/3. + 13312.*x2/3. - 13312./(3.*xp1))*Hm1m1m1010 + (16384./3. + 8192./(3.*x) + 8192.*x/3. + 8192.*x2/3. - 8192./(3.*xp1))*Hm1m1m1011 + (-44384./3. - 103136./(9.*x) - 42976.*x/3. - 103136.*x2/9. + 1408./(3.*xp1))*Hm1m1000 + (-17408./3. - 8704./(3.*x) - 8704.*x/3. - 8704.*x2/3. + 8704./(3.*xp1))*Hm1m10100 + (-4096. - 2048./x - 2048.*x - 2048.*x2 + 2048./xp1)*Hm1m10110 + (193168./15. + 36256./(3.*x) + 569824.*x/45. + 36256.*x2/3. - 1936./(9.*xp1))*Hm10000 + (2048. + 3200./(3.*x) + 2944.*x/3. + 3200.*x2/3. - 3200./(3.*xp1))*Hm101000 + (2048./3. + 1280./(3.*x) + 256.*x + 1280.*x2/3. - 1280./(3.*xp1))*Hm101100 + (-16000./3. + 176./(9.*xm1) + 41152.*x/9. - 28160.*x2/3. + 176./(9.*xp1))*H00000 + (5120./3. + 2048./(3.*xm1) - 2048./(3.*x) - 1024.*x + 2048.*x2/3.)*H10m1m1m10 + (-15616./3. - 7552./(3.*xm1) + 7552./(3.*x) + 2688.*x - 7552.*x2/3.)*H10m1m100 + (4096. + 6016./(3.*xm1) - 6016./(3.*x) - 6272.*x/3. + 6016.*x2/3.)*H10m1000 + (-35664./5. - 2288./(9.*xm1) + 22880./(3.*x) + 309536.*x/45. - 22880.*x2/3.)*H10000 + (-14336./3. - 7168./(3.*xm1) + 7168./(3.*x) + 7168.*x/3. - 7168.*x2/3.)*H110m1m10 + (23552./3. + 11776./(3.*xm1) - 11776./(3.*x) - 11776.*x/3. + 11776.*x2/3.)*H110m100 + (-25376./3. - 3520./(3.*xm1) + 53152./(9.*x) + 21856.*x/3. - 53152.*x2/9.)*H11000 + (8192. + 4096./xm1 - 4096./x - 4096.*x + 4096.*x2)*H1110m10 + (704. + 704./(9.*x) - 704.*x - 704.*x2/9.)*H11100 + (-3072. - 1536./xm1 + 1536./x + 1536.*x - 1536.*x2)*H110100 + (-7680. - 3840./xm1 + 3840./x + 3840.*x - 3840.*x2)*H101000 + (-3072. - 1536./xm1 + 1536./x + 1536.*x - 1536.*x2)*H101100 + (-3456. - 3328./xm1 + 2944./x + 6912.*x - 3712.*x2 + 384./xp1)*H010000 + (-20288./3. - 3840./xm1 + 10112./(3.*x) + 15680.*x/3. - 12928.*x2/3. + 1408./(3.*xp1))*H011000 + (-2816. - 1536./xm1 + 4864./(3.*x) + 5120.*x/3. - 4352.*x2/3. - 256./(3.*xp1))*H011100 + (17408. + 8704./x + 8704.*x + 8704.*x2 - 8704./xp1)*Hm1m1m1000 + (-15360. - 7680./x - 7680.*x - 7680.*x2 + 7680./xp1)*Hm1m10000 + (16640./3. + 8320./(3.*x) + 8320.*x/3. + 8320.*x2/3. - 8320./(3.*xp1))*Hm100000 + (-640./xm1 + 8064.*x - 1280.*x2 + 640./xp1)*H000000 + (-14080./3. - 7040./(3.*xm1) + 7040./(3.*x) + 7040.*x/3. - 7040.*x2/3.)*H100000 + (-9216. - 4608./xm1 + 4608./x + 4608.*x - 4608.*x2)*H110000 + (-7168. - 3584./xm1 + 3584./x + 3584.*x - 3584.*x2)*H111000 + (-2720384./135. + 32./(45.*xm12) - 46636./(135.*xm1) + 380432./(27.*x) + 99344.*x/9. - 7111072.*x2/405. - 64./(135.*xp12) + 592./(45.*xp1) + (-48128./3. - 3552./xm1 - 1792./x - 384.*x - 8896.*x2 + 5344./xp1)*H00m1 + (-62048./9. - 128./(9.*xm13) - 256./(9.*xm12) + 4112./(9.*xm1) + 704./x - 15536.*x/3. - 30272.*x2/9.)*H0m1 + (-18932./3. + 128./(9.*xm12) + 64./(3.*xm1) + 2948./(3.*x) - 18268.*x/9. + 2948.*x2/3. + 4288./xp1)*Hm1 + (2468488./135. - 32./(45.*xm13) - 128./(15.*xm12) + 13844./(5.*xm1) - 8368./(9.*x) + 79192.*x/27. + 473152.*x2/27. - 64./(135.*xp13) + 1088./(135.*xp12) - 237668./(135.*xp1))*H0 + (9068./9. + 17360./(9.*xm1) + 476./(27.*x) + 8420.*x/9. - 476.*x2/27. + 256./(9.*xp12) - 128./(3.*xp1))*H1 + (10752. + 1760./(3.*xm1) - 3520./(3.*x) - 19568.*x/3. + 35200.*x2/3. + 256./(9.*xp13) - 512./(9.*xp12) - 8048./(9.*xp1))*H01 + (-448./3. + 6112./(3.*xm1) - 768./x - 2304.*x + 9920.*x2/3. - 3808./(3.*xp1))*H001 + (13824. + 5632./(3.*xm1) + 6400./(3.*x) + 256.*x/3. + 5888.*x2 - 12032./(3.*xp1))*H0m1m1 + (-26752./3. - 3392./(3.*xm1) - 8000./(3.*x) - 10816.*x/3. - 4928.*x2 + 11392./(3.*xp1))*H0m10 + (24064./3. + 12032./(3.*x) + 12032.*x/3. + 12032.*x2/3. - 12032./(3.*xp1))*Hm10m1 + (1664. - 26752./(9.*x) + 1664.*x - 26752.*x2/9.)*Hm1m1 + (-79136./15. - 21824./(9.*x) - 239168.*x/45. - 21824.*x2/9. - 352./(9.*xp1))*Hm10 + (-7808./3. - 1472./x - 3392.*x/3. - 1472.*x2 + 1472./xp1)*Hm101 + (16480./3. + 64./(9.*xm13) + 128./(9.*xm12) - 4960./(9.*xm1) - 1408./x - 5536.*x/9. + 37664.*x2/3. + 64./(9.*xp13) - 128./(9.*xp12) + 320./(9.*xp1))*H00 + (-3456. - 4928./(3.*xm1) + 4928./(3.*x) + 5440.*x/3. - 4928.*x2/3.)*H10m1 + (130096./15. - 528./xm1 - 70048./(9.*x) - 138016.*x/15. + 70048.*x2/9.)*H10 + (12672. + 1408./xm1 - 7040./x - 11264.*x + 7040.*x2)*H11 + (9216. + 4608./xm1 - 4608./x - 4608.*x + 4608.*x2)*H101 + (25216./3. + 14464./(3.*xm1) - 11200./(3.*x) - 21440.*x/3. + 17728.*x2/3. - 1088./xp1)*H010 + (10560. + 4608./xm1 - 10624./(3.*x) - 12992.*x/3. + 17024.*x2/3. - 3200./(3.*xp1))*H011 + (-8192./3. - 4096./(3.*x) - 4096.*x/3. - 4096.*x2/3. + 4096./(3.*xp1))*Hm1m1m1 + (19456./3. + 9728./(3.*x) + 9728.*x/3. + 9728.*x2/3. - 9728./(3.*xp1))*Hm1m10 + (-16640./3. - 2816./x - 8192.*x/3. - 2816.*x2 + 2816./xp1)*Hm100 + (5632. + 1664./xm1 - 512./x - 4736.*x + 2816.*x2 - 1152./xp1)*H000 + (26368./3. + 4352./xm1 - 4352./x - 13312.*x/3. + 4352.*x2)*H100 + (40960./3. + 20480./(3.*xm1) - 20480./(3.*x) - 20480.*x/3. + 20480.*x2/3.)*H110 + (12288. + 6144./xm1 - 6144./x - 6144.*x + 6144.*x2)*H111)*zeta3 + (1144./3. - 2840./(3.*xm1) - 976./(3.*x) - 1240.*x/3. - 6560.*x2/3. + 1256./xp1)*zeta32 + zeta2*(56720./9. - 16./(135.*xm1) + 2157296./(81.*x) + 11083504.*x/405. + 159992.*x2/27. - 409288./(405.*xp1) + (8512./3. - 8576./(3.*xm1) + 512.*x - 17152.*x2/3. + 8576./(3.*xp1))*H000m1 + (-244528./45. - 64./(9.*xm13) - 128./(9.*xm12) + 1568./xm1 + 704./x - 82688.*x/15. - 134992.*x2/9. - 1760./(3.*xp1))*H00m1 + (-446632./135. + 128./(135.*xm13) + 1216./(135.*xm12) - 359144./(135.*xm1) + 1520./(9.*x) - 31040.*x/9. - 46768.*x2/27. + 17152./(3.*xp1))*H0m1 + (46052./9. - 128./(135.*xm12) - 64./(45.*xm1) + 1238392./(405.*x) + 687964.*x/135. + 1238392.*x2/405. - 64./(3.*xp1))*Hm1 + (-1572568./135. + 32./(45.*xm12) + 2156./(15.*xm1) + 102016./(27.*x) + 3376.*x/45. - 4348544.*x2/405. - 32./(135.*xp12) - 67612./(135.*xp1))*H0 + (-186892./135. - 32./(9.*xm1) + 1104232./(405.*x) + 186892.*x/135. - 1104232.*x2/405.)*H1 + (176552./27. + 4288./(3.*xm1) - 14800./(9.*x) - 31888.*x/27. + 128960.*x2/27. + 64./(9.*xp12) + 5992./(9.*xp1))*H01 + (40528./15. + 2816./(9.*xm1) - 3520./(3.*x) - 3904.*x/45. + 19184.*x2/9. + 64./(9.*xp13) - 128./(9.*xp12) - 4256./(9.*xp1))*H001 + (9920./3. + 4736./(3.*xm1) - 1536./x - 6912.*x + 4864.*x2/3. - 128./(3.*xp1))*H0001 + (41216./3. + 10112./(3.*xm1) + 1280./x + 512.*x/3. + 24064.*x2/3. - 13952./(3.*xp1))*H00m1m1 + (-32000./3. - 9920./(3.*xm1) - 3072./x - 6848.*x - 29056.*x2/3. + 19136./(3.*xp1))*H00m10 + (40960./3. + 1792./xm1 + 3072./x + 8192.*x/3. + 6656.*x2 - 4864./xp1)*H0m10m1 + (53056./9. + 128./(9.*xm13) + 256./(9.*xm12) - 3584./(9.*xm1) - 4928./(3.*x) + 34240.*x/9. + 24640.*x2/9.)*H0m1m1 + (-96032./9. + 2464./(3.*xm1) - 11264./(3.*x) - 100768.*x/9. - 37312.*x2/3. - 352./(3.*xp1))*H0m10 + (-1088. + 128./(3.*xm1) - 1792./(3.*x) - 1600.*x/3. - 512.*x2 + 1664./(3.*xp1))*H0m101 + (8960. + 4480./x + 4480.*x + 4480.*x2 - 4480./xp1)*Hm100m1 + (5056. + 4928./(9.*x) + 5056.*x + 4928.*x2/9.)*Hm10m1 + (73216./9. - 128./(9.*xm12) - 64./(3.*xm1) - 33728./(27.*x) + 21824.*x/9. - 33728.*x2/27. - 17152./(3.*xp1))*Hm1m1 + (-85432./9. - 4432./x - 27544.*x/9. - 4432.*x2 + 6432./xp1)*Hm10 + (-8048./3. - 12848./(9.*x) - 6640.*x/3. - 12848.*x2/9. + 1408./(3.*xp1))*Hm101 + (-2816./3. - 512./x - 1280.*x/3. - 512.*x2 + 512./xp1)*Hm1001 + (3507896./135. - 32./(45.*xm13) + 32./(15.*xm12) + 43792./(15.*xm1) + 4288./(9.*x) - 113464.*x/27. + 783560.*x2/27. - 32./(135.*xp13) - 416./(135.*xp12) - 391864./(135.*xp1))*H00 + (-23552./3. - 11648./(3.*xm1) + 11648./(3.*x) + 3968.*x - 11648.*x2/3.)*H100m1 + (-496./5. + 11968./(9.*xm1) + 16016./(9.*x) + 64304.*x/45. - 16016.*x2/9.)*H10m1 + (8848./3. + 17360./(9.*xm1) - 46520./(27.*x) - 3040.*x/3. + 46520.*x2/27. + 128./(9.*xp12) - 64./(3.*xp1))*H10 + (-1168./3. + 496./(27.*x) + 3568.*x/9. - 496.*x2/27. + 128./(9.*xp12) - 64./(3.*xp1))*H11 + (-192. - 704./x + 192.*x + 704.*x2)*H101 + (4096./3. + 2048./(3.*xm1) - 2048./(3.*x) - 2048.*x/3. + 2048.*x2/3.)*H1001 + (-3904. - 2176./xm1 + 4864./(3.*x) + 9536.*x/3. - 8192.*x2/3. + 1664./(3.*xp1))*H010m1 + (46688./9. + 352./xm1 - 7040./(3.*x) - 12064.*x/3. + 55616.*x2/9. + 128./(9.*xp13) - 256./(9.*xp12) - 608./(3.*xp1))*H010 + (-2752./9. - 704./x + 512.*x/9. + 704.*x2 + 128./(9.*xp13) - 256./(9.*xp12) - 64./(9.*xp1))*H011 + (512. + 768./xm1 - 1024./x - 1536.*x + 512.*x2 + 256./xp1)*H0101 + (2368./3. + 2304./xm1 - 2048./x - 4864.*x + 2560.*x2 - 256./xp1)*H0010 + (-1280. + 1792./(3.*xm1) - 1280./x - 7168.*x/3. - 256.*x2/3. + 2048./(3.*xp1))*H0011 + (-38912./3. - 2048./xm1 - 1024./x + 5120.*x/3. - 5120.*x2 + 3072./xp1)*H0m1m1m1 + (54976./3. + 2176./xm1 + 16256./(3.*x) + 19904.*x/3. + 29312.*x2/3. - 22784./(3.*xp1))*H0m1m10 + (-37184./3. - 1152./xm1 - 17408./(3.*x) - 28864.*x/3. - 24320.*x2/3. + 20864./(3.*xp1))*H0m100 + (-6144. - 3072./x - 3072.*x - 3072.*x2 + 3072./xp1)*Hm10m1m1 + (45568./3. + 22784./(3.*x) + 22784.*x/3. + 22784.*x2/3. - 22784./(3.*xp1))*Hm10m10 + (-6144. - 3072./x - 3072.*x - 3072.*x2 + 3072./xp1)*Hm1m10m1 + (45056./(9.*x) + 45056.*x2/9.)*Hm1m1m1 + (20800./3. + 9152./(3.*x) + 22208.*x/3. + 9152.*x2/3. + 1408./(3.*xp1))*Hm1m10 + (5120./3. + 2560./(3.*x) + 2560.*x/3. + 2560.*x2/3. - 2560./(3.*xp1))*Hm1m101 + (-72096./5. - 94864./(9.*x) - 633904.*x/45. - 94864.*x2/9. + 2992./(9.*xp1))*Hm100 + (-1280. - 2176./(3.*x) - 1664.*x/3. - 2176.*x2/3. + 2176./(3.*xp1))*Hm1010 + (2560./3. + 1024./(3.*x) + 512.*x + 1024.*x2/3. - 1024./(3.*xp1))*Hm1011 + (22096./3. - 32./(9.*xm13) - 64./(9.*xm12) - 688./(9.*xm1) + 15392.*x/9. + 51040.*x2/3. - 32./(9.*xp13) + 64./(9.*xp12) - 160./(9.*xp1))*H000 + (10240./3. + 4864./(3.*xm1) - 4864./(3.*x) - 1792.*x + 4864.*x2/3.)*H10m1m1 + (-11264./3. - 5632./(3.*xm1) + 5632./(3.*x) + 5632.*x/3. - 5632.*x2/3.)*H10m10 + (90656./15. + 176./xm1 - 56144./(9.*x) - 88016.*x/15. + 56144.*x2/9.)*H100 + (-5120. - 2560./xm1 + 2560./x + 2560.*x - 2560.*x2)*H110m1 + (15488./3. + 1408./(3.*xm1) - 23936./(9.*x) - 14080.*x/3. + 23936.*x2/9.)*H110 + (4608. + 2304./xm1 - 2304./x - 2304.*x + 2304.*x2)*H1010 + (14720./3. + 10880./(3.*xm1) - 9856./(3.*x) - 18944.*x/3. + 3968.*x2 - 1024./(3.*xp1))*H0100 + (14656./3. + 2304./xm1 - 6016./(3.*x) - 6976.*x/3. + 7808.*x2/3. - 896./(3.*xp1))*H0110 + (-32768./3. - 16384./(3.*x) - 16384.*x/3. - 16384.*x2/3. + 16384./(3.*xp1))*Hm1m1m10 + (48128./3. + 24064./(3.*x) + 24064.*x/3. + 24064.*x2/3. - 24064./(3.*xp1))*Hm1m100 + (-10496. - 15680./(3.*x) - 15808.*x/3. - 15680.*x2/3. + 15680./(3.*xp1))*Hm1000 + (5312. + 1728./xm1 - 9152.*x + 3456.*x2 - 1728./xp1)*H0000 + (7424. + 11200./(3.*xm1) - 11200./(3.*x) - 11072.*x/3. + 11200.*x2/3.)*H1000 + (23552./3. + 11776./(3.*xm1) - 11776./(3.*x) - 11776.*x/3. + 11776.*x2/3.)*H1100 + (4096. + 2048./xm1 - 2048./x - 2048.*x + 2048.*x2)*H1110 - 32.*dlm/(9.*xm1) + (-69136./15. + 32./(9.*xm13) + 64./(9.*xm12) + 2048./(3.*xm1) - 16720./(9.*x) - 15952.*x/45. - 29216.*x2/3. - 160./(9.*xp13) + 320./(9.*xp12) - 560./(3.*xp1) + (9856./3. + 5248./(3.*x) + 1536.*x + 5248.*x2/3. - 5248./(3.*xp1))*Hm1 + (-768. - 2176./xm1 + 512./x + 4640.*x - 3840.*x2 + 1664./xp1)*H0 + (-22400./3. - 11264./(3.*xm1) + 11264./(3.*x) + 3712.*x - 11264.*x2/3.)*H1)*zeta3) + (-1027304./135. - 32./(135.*xm13) + 176./(135.*xm12) + 281411./(135.*xm1) + 152780./(9.*x) + 235820.*x/9. - 49954.*x2/27. - 56./(45.*xp13) + 88./(5.*xp12) + 218203./(45.*xp1) + (18568. + 4048./(3.*xm1) + 18368./(3.*x) + 15592.*x/3. + 26464.*x2/3. - 7472./xp1)*H0m1 + (54046./5. + 43582./(9.*x) + 50746.*x/5. + 43582.*x2/9. - 660./xp1)*Hm1 + (-11612. - 16./(9.*xm13) - 32./(9.*xm12) + 1394./(9.*xm1) + 10208./(3.*x) - 180248.*x/15. - 93104.*x2/9. + 136./(9.*xp13) - 272./(9.*xp12) + 10030./(9.*xp1))*H0 + (133982./15. + 3872./(9.*xm1) - 22814./(9.*x) - 382586.*x/45. + 22814.*x2/9.)*H1 + (33512./3. + 3120./xm1 - 3104./(3.*x) - 824.*x/3. + 15616.*x2/3. - 6256./(3.*xp1))*H01 + (-12928. - 6464./x - 6464.*x - 6464.*x2 + 6464./xp1)*Hm1m1 + (36224./3. + 17840./(3.*x) + 6128.*x + 17840.*x2/3. - 17840./(3.*xp1))*Hm10 + (-400. - 3200./xm1 + 160./x + 9760.*x - 6240.*x2 + 3040./xp1)*H00 + (-1056. - 1552./(3.*xm1) + 1552./(3.*x) + 1616.*x/3. - 1552.*x2/3.)*H10 + (10368. + 5184./xm1 - 5184./x - 5184.*x + 5184.*x2)*H11)*zeta4 + (-2192. - 16./(9.*xm13) - 32./(9.*xm12) + 1000./(3.*xm1) + 201784./(9.*x) - 19040.*x/9. - 11132.*x2/9. + 16./xp13 - 32./xp12 + 2660./(3.*xp1) + (1056. + 432./x + 624.*x + 432.*x2 - 432./xp1)*Hm1 + (5120. - 2032./xm1 + 2464./x + 23312.*x/3. - 1600.*x2 - 432./xp1)*H0 + (-224. - 304./(3.*xm1) + 304./(3.*x) + 368.*x/3. - 304.*x2/3.)*H1)*zeta5 + (129650./9. - 52804./(9.*xm1) + 7528./x + 250094.*x/9. - 22832.*x2/9. - 22460./(9.*xp1))*zeta6)
           + d4AAonNA * (9296./45. - 736./(3.*x) - 9296.*x/45. + 736.*x2/3. + (9056./45. - 1253056.*x/135. + 2944.*x2/9. - 7136./(45.*xp1))*H0 + (1258816./135. - 2944./(9.*x) - 1258816.*x/135. + 2944.*x2/9.)*H1 + (130912./27. - 115232.*x/27. + 512.*x2/3. - 640./xp1)*H01 + (159104./15. - 256./(45.*xm12) - 576./(5.*xm1) + 1201024.*x/45. + 1331456.*x2/135. - 256./(3.*xp1))*H001 + (236416./45. + 256./(45.*xm13) + 512./(45.*xm12) + 304832./(45.*xm1) + 104000.*x/9. + 61120.*x2/9. - 4672./(3.*xp1))*H0001 + (-12672. - 5632./(3.*xm1) + 2944.*x/3. - 12672.*x2 + 7040./(3.*xp1))*H00001 + (-3072. - 1536./xm1 - 3072.*x2 + 1536./xp1)*H000001 + (-2048. - 1024./xm1 - 3072.*x - 2048.*x2 + 1024./xp1)*H0000m10 + (-27392./3. - 1408./(3.*xm1) + 9216.*x - 30976.*x2/3. + 512./(3.*xp13) - 1024./(3.*xp12) + 3200./xp1)*H000m10 + (4096. + 4096./xm1 + 3072.*x + 8192.*x2 - 4096./xp1)*H000m101 + (256./45. + 2752./(3.*xm1) - 8192.*x/9. + 9344.*x2/3. - 256./(45.*xp13) + 8192./(45.*xp12) - 258752./(45.*xp1))*H00m10 + (256768./15. - 22528./(3.*xm1) - 482048.*x/15. + 25344.*x2 - 19712./(3.*xp1))*H00m101 + (-15360. + 2560./xm1 - 5120.*x + 5120.*x2 - 2560./xp1)*H00m1001 + (-36608./45. - 2752./(3.*xm1) - 1777024.*x/45. + 957056.*x2/135. - 256./(45.*xp12) + 128./(15.*xp1))*H0m10 + (-1128832./45. - 512./(45.*xm13) - 1024./(45.*xm12) - 609664./(45.*xm1) - 942464.*x/9. - 10880.*x2)*H0m101 + (71680./3. - 8448./xm1 - 256.*x/3. + 140800.*x2/3.)*H0m1001 + (16384. + 2048./xm1 + 4096./x + 4096.*x + 8192.*x2 - 6144./xp1)*H0m10001 + (-409184./27. + 128./(3.*x) - 2011744.*x/135. + 128.*x2/3. + 11392./(45.*xp1))*Hm10 + (-1501888./45. + 512./(45.*xm12) + 256./(15.*xm1) - 1331456./(135.*x) - 1502144.*x/45. - 1331456.*x2/135.)*Hm101 + (-145600./3. - 38080./(9.*x) - 145600.*x/3. - 38080.*x2/9.)*Hm1001 + (26240. + 40832./(3.*x) + 26240.*x + 40832.*x2/3.)*Hm10001 + (5120. + 2560./x + 2560.*x + 2560.*x2 - 2560./xp1)*Hm100001 + (3776./45. - 1088./(3.*xm1) + 669248.*x/45. + 128.*x2/3. - 20096./(45.*xp1))*H00 + (38144./9. - 256./(3.*x) - 38144.*x/9. + 256.*x2/3.)*H10 + (76288./9. - 512./(3.*x) - 76288.*x/9. + 512.*x2/3.)*H11 + (73472./3. - 2560./x - 24320.*x + 2560.*x2 + 1024./(3.*xp12) - 512./xp1)*H1001 + (-93696./5. - 14080./(3.*xm1) - 2816./(3.*x) + 210688.*x/15. + 2816.*x2/3.)*H10001 + (-7168. - 3584./xm1 + 3584./x + 3584.*x - 3584.*x2)*H100001 + (18496./9. + 17728.*x/9. - 256./(3.*xp1))*H010 + (36992./9. + 35456.*x/9. - 512./(3.*xp1))*H011 + (4608. + 45824.*x/3. - 14080.*x2/3. + 1024./(3.*xp13) - 2048./(3.*xp12) - 2048./xp1)*H01001 + (-26112. - 4096./xm1 - 1024./x - 8704.*x - 9216.*x2 + 5120./xp1)*H010001 + (-3200./3. - 25856.*x/3. - 10880.*x2/9. - 512./(3.*xp12) + 256./xp1)*H0010 + (-6400./3. - 51712.*x/3. - 21760.*x2/9. - 1024./(3.*xp12) + 512./xp1)*H0011 + (10752. + 2048./xm1 - 8704.*x + 4096.*x2 - 2048./xp1)*H001001 + (-24064./3. - 5632./(3.*xm1) - 21760.*x/3. - 22528.*x2/3. - 512./(3.*xp13) + 1024./(3.*xp12) + 256./(3.*xp1))*H00010 + (-48128./3. - 11264./(3.*xm1) - 43520.*x/3. - 45056.*x2/3. - 1024./(3.*xp13) + 2048./(3.*xp12) + 512./(3.*xp1))*H00011 + (-1024. - 1024./xm1 + 3072.*x - 2048.*x2 + 1024./xp1)*H000010 + (-2048. - 2048./xm1 + 6144.*x - 4096.*x2 + 2048./xp1)*H000011 + (1024. - 2048./xm1 - 4096.*x2 + 2048./xp1)*H000m1m10 + (1536. + 3072./xm1 + 1536.*x + 6144.*x2 - 3072./xp1)*H000m100 + (-6144. - 2048./xm1 - 2048.*x - 4096.*x2 + 2048./xp1)*H00m10m10 + (-256./5. + 1024./(3.*xm13) + 2048./(3.*xm12) - 512./(3.*xm1) - 260608.*x/15. - 19712.*x2/3. - 22528./(3.*xp1))*H00m1m10 + (53248. + 3072./xm1 + 6144.*x2 - 3072./xp1)*H00m1m101 + (128768./15. - 512./(3.*xm13) - 1024./(3.*xm12) - 11008./(3.*xm1) - 22144.*x/3. + 47872.*x2/3. + 1408./(3.*xp1))*H00m100 + (11264. + 4096./xm1 - 5120.*x + 8192.*x2 - 4096./xp1)*H00m1010 + (22528. + 8192./xm1 - 10240.*x + 16384.*x2 - 8192./xp1)*H00m1011 + (4096. + 1024./xm1 - 3072./x - 9216.*x - 1024.*x2 + 2048./xp1)*H0m100m10 + (-10240./3. + 1024./(3.*xm13) + 2048./(3.*xm12) - 512./(3.*xm1) + 8704.*x/3.)*H0m10m10 + (45056. + 12288./xm1 - 12288./x - 32768.*x + 12288.*x2)*H0m10m101 + (247936./9. - 1024./(3.*xm12) - 7040./(3.*xm1) - 343552.*x/9. + 7936.*x2/9.)*H0m1m10 + (-6144. + 73216./(3.*xm1) + 119296.*x/3. - 191488.*x2/3.)*H0m1m101 + (20480. + 8192./xm1 - 16384./x - 36864.*x + 8192./xp1)*H0m1m1001 + (-131584./5. - 256./(45.*xm13) + 7168./(45.*xm12) - 252032./(45.*xm1) - 299456.*x/9. - 52928.*x2/9.)*H0m100 + (62464./3. + 11264./(3.*xm1) + 59392.*x/3. + 45056.*x2/3.)*H0m1010 + (124928./3. + 22528./(3.*xm1) + 118784.*x/3. + 90112.*x2/3.)*H0m1011 + (12288. + 2048./xm1 + 2048./x + 2048.*x + 6144.*x2 - 4096./xp1)*H0m10010 + (24576. + 4096./xm1 + 4096./x + 4096.*x + 12288.*x2 - 8192./xp1)*H0m10011 + (4096. + 1024./x + 3072.*x + 1024.*x2 - 1024./xp1)*Hm1000m10 + (-39424./5. - 8448./x - 188672.*x/15. - 8448.*x2 - 14080./(3.*xp1))*Hm100m10 + (2048. + 1024./x + 1024.*x + 1024.*x2 - 1024./xp1)*Hm100m101 + (-4480. - 1024./(3.*xm12) - 512./xm1 + 3968./(9.*x) - 12928.*x/3. + 3968.*x2/9.)*Hm10m10 + (4608. - 95744./(3.*x) + 4608.*x - 95744.*x2/3.)*Hm10m101 + (-16384. - 8192./x - 8192.*x - 8192.*x2 + 8192./xp1)*Hm10m1001 + (1772224./45. - 957056./(135.*x) + 1772224.*x/45. - 957056.*x2/135.)*Hm1m10 + (348800./3. + 10880./x + 348800.*x/3. + 10880.*x2)*Hm1m101 + (-32256. - 140800./(3.*x) - 32256.*x - 140800.*x2/3.)*Hm1m1001 + (-24576. - 12288./x - 12288.*x - 12288.*x2 + 12288./xp1)*Hm1m10001 + (-1637056./45. + 256./(45.*xm12) + 128./(15.*xm1) - 4160./(3.*x) - 545728.*x/15. - 4160.*x2/3.)*Hm100 + (9600. + 10880./(9.*x) + 9600.*x + 10880.*x2/9.)*Hm1010 + (19200. + 21760./(9.*x) + 19200.*x + 21760.*x2/9.)*Hm1011 + (-2048./x + 2048.*x - 2048.*x2 + 2048./xp1)*Hm101001 + (18432. + 22528./(3.*x) + 18432.*x + 22528.*x2/3.)*Hm10010 + (36864. + 45056./(3.*x) + 36864.*x + 45056.*x2/3.)*Hm10011 + (2048. + 2048./x + 2048.*x2 - 2048./xp1)*Hm100010 + (4096. + 4096./x + 4096.*x2 - 4096./xp1)*Hm100011 + (-128./(45.*xm12) + 6016./(15.*xm1) + 573248.*x/15. + 128./(45.*xp12) + 6016./(15.*xp1))*H000 + (-6144. - 3072./xm1 + 3072./x + 3072.*x - 3072.*x2)*H1000m10 + (-26112. + 56320./(3.*x) + 26112.*x - 56320.*x2/3.)*H100m10 + (34816. + 17408./xm1 - 17408./x - 17408.*x + 17408.*x2)*H100m101 + (85376./3. - 32000./(9.*x) - 28288.*x + 32000.*x2/9. + 1024./(3.*xp12) - 512./xp1)*H10m10 + (122112./5. + 28160./(3.*xm1) + 19712./(3.*x) - 225536.*x/15. - 19712.*x2/3.)*H10m101 + (26624. + 13312./xm1 - 13312./x - 13312.*x + 13312.*x2)*H10m1001 + (-31168./3. + 4160./(3.*x) + 31168.*x/3. - 4160.*x2/3.)*H100 + (-13056. + 14080./(3.*x) + 13056.*x - 14080.*x2/3.)*H11001 + (-16384. - 8192./xm1 + 8192./x + 8192.*x - 8192.*x2)*H110001 + (-4096. - 2048./xm1 + 2048./x + 2048.*x - 2048.*x2)*H100010 + (-8192. - 4096./xm1 + 4096./x + 4096.*x - 4096.*x2)*H100011 + (-15360. - 8192./xm1 + 5120./x + 12288.*x - 11264.*x2 + 3072./xp1)*H0100m10 + (-99328./3. - 9472.*x/3. - 132352.*x2/3. + 1024./(3.*xp13) - 2048./(3.*xp12) - 17408./(3.*xp1))*H010m10 + (52224. + 8192./xm1 + 4096./x + 15360.*x + 20480.*x2 - 12288./xp1)*H010m101 + (-19456./3. + 65152.*x/3. - 1792.*x2 + 512./(3.*xp12) + 384./xp1)*H0100 + (2048. + 2048./x + 2048.*x2 - 2048./xp1)*H011001 + (-1024. - 1024.*x)*H010010 + (-2048. - 2048.*x)*H010011 + (-1024. - 6144./xm1 - 4096.*x - 12288.*x2 + 6144./xp1)*H0010m10 + (12416./3. + 5632./(3.*xm1) + 6400.*x + 9856.*x2/3. + 512./(3.*xp13) - 1024./(3.*xp12) + 2560./(3.*xp1))*H00100 + (512. + 512./xm1 - 1536.*x + 1024.*x2 - 512./xp1)*H000100 + (12288. + 4096./xm1 + 4096.*x + 8192.*x2 - 4096./xp1)*H00m1m1m10 + (20480. - 512./xm1 - 2048.*x - 1024.*x2 + 512./xp1)*H00m1m100 + (-1024. + 3072./xm1 - 512.*x + 6144.*x2 - 3072./xp1)*H00m1000 + (22528. + 6144./xm1 - 6144./x - 16384.*x + 6144.*x2)*H0m10m100 + (20480./3. - 2048./(3.*xm13) - 4096./(3.*xm12) + 1024./(3.*xm1) - 17408.*x/3.)*H0m1m1m10 + (-90112. - 24576./xm1 + 24576./x + 65536.*x - 24576.*x2)*H0m1m1m101 + (-19456./3. + 1024./(3.*xm13) + 2048./(3.*xm12) + 12032./xm1 + 22784.*x - 95744.*x2/3.)*H0m1m100 + (-24576. - 4096./xm1 - 4096./x - 4096.*x - 12288.*x2 + 8192./xp1)*H0m1m1010 + (-49152. - 8192./xm1 - 8192./x - 8192.*x - 24576.*x2 + 16384./xp1)*H0m1m1011 + (15872. - 512./(3.*xm13) - 1024./(3.*xm12) - 8192./(3.*xm1) - 384.*x + 66176.*x2/3.)*H0m1000 + (-22016. - 4096./xm1 + 5632.*x - 8192.*x2 + 4096./xp1)*H0m10100 + (16384. + 8192./x + 8192.*x + 8192.*x2 - 8192./xp1)*Hm100m1m10 + (-7168. - 3584./x - 3584.*x - 3584.*x2 + 3584./xp1)*Hm100m100 + (2304. - 47872./(3.*x) + 2304.*x - 47872.*x2/3.)*Hm10m100 + (-16384. - 8192./x - 8192.*x - 8192.*x2 + 8192./xp1)*Hm10m1010 + (-32768. - 16384./x - 16384.*x - 16384.*x2 + 16384./xp1)*Hm10m1011 + (8192. + 4096./x + 4096.*x + 4096.*x2 - 4096./xp1)*Hm1m100m10 + (8960. + 2048./(3.*xm12) + 1024./xm1 - 7936./(9.*x) + 25856.*x/3. - 7936.*x2/9.)*Hm1m1m10 + (-9216. + 191488./(3.*x) - 9216.*x + 191488.*x2/3.)*Hm1m1m101 + (32768. + 16384./x + 16384.*x + 16384.*x2 - 16384./xp1)*Hm1m1m1001 + (160960./3. - 1024./(3.*xm12) - 512./xm1 + 52928./(9.*x) + 53824.*x + 52928.*x2/9.)*Hm1m100 + (-36864. - 45056./(3.*x) - 36864.*x - 45056.*x2/3.)*Hm1m1010 + (-73728. - 90112./(3.*x) - 73728.*x - 90112.*x2/3.)*Hm1m1011 + (-16384. - 8192./x - 8192.*x - 8192.*x2 + 8192./xp1)*Hm1m10010 + (-32768. - 16384./x - 16384.*x - 16384.*x2 + 16384./xp1)*Hm1m10011 + (-47168./3. + 512./(3.*xm12) + 256./xm1 - 12544./(9.*x) - 15808.*x - 12544.*x2/9.)*Hm1000 + (32768. + 14336./x + 18432.*x + 14336.*x2 - 14336./xp1)*Hm1010m10 + (-20480. - 2816./(3.*x) - 20480.*x - 2816.*x2/3.)*Hm10100 + (-4096. - 3072./x - 1024.*x - 3072.*x2 + 3072./xp1)*Hm100100 + (128./(45.*xm13) + 256./(45.*xm12) + 102976./(45.*xm1) + 85760.*x/9. + 128./(45.*xp13) - 256./(45.*xp12) + 102976./(45.*xp1))*H0000 + (4096. - 4096.*x)*H100m1m10 + (15360. + 8704./xm1 - 8704./x - 6656.*x + 8704.*x2)*H100m100 + (-4096. - 4096./xm1 + 4096./x - 4096.*x2)*H10m10m10 + (16128. + 19712./(3.*x) - 16128.*x - 19712.*x2/3.)*H10m1m10 + (-36864. - 18432./xm1 + 18432./x + 18432.*x - 18432.*x2)*H10m1m101 + (20736./5. + 14080./(3.*xm1) + 8192.*x/15.)*H10m100 + (8192. + 4096./xm1 - 4096./x - 4096.*x + 4096.*x2)*H10m1010 + (16384. + 8192./xm1 - 8192./x - 8192.*x + 8192.*x2)*H10m1011 + (-47168./3. + 12544./(9.*x) + 15808.*x - 12544.*x2/9. + 512./(3.*xp12) - 256./xp1)*H1000 + (-32768. - 16384./xm1 + 16384./x + 16384.*x - 16384.*x2)*H1100m10 + (-36096. + 132352./(3.*x) + 36096.*x - 132352.*x2/3.)*H110m10 + (32768. + 16384./xm1 - 16384./x - 16384.*x + 16384.*x2)*H110m101 + (-82432./3. + 1792./x + 27648.*x - 1792.*x2 + 1024./(3.*xp12) - 512./xp1)*H1100 + (-24576. - 12288./xm1 + 12288./x + 12288.*x - 12288.*x2)*H1010m10 + (6528. - 7040./(3.*x) - 6528.*x + 7040.*x2/3.)*H10100 + (-2048. - 1024./xm1 + 1024./x + 1024.*x - 1024.*x2)*H100100 + (33792. + 4096./xm1 + 4096./x + 13312.*x + 12288.*x2 - 8192./xp1)*H010m1m10 + (9216. + 2048./xm1 + 1024.*x + 4096.*x2 - 2048./xp1)*H010m100 + (15872. + 384.*x + 66176.*x2/3. + 512./(3.*xp13) - 1024./(3.*xp12) + 8192./(3.*xp1))*H01000 + (3072. - 12288./xm1 + 14336./x + 37888.*x - 10240.*x2 - 2048./xp1)*H0110m10 + (-17920./3. - 17664.*x + 14080.*x2/3. + 1024./(3.*xp13) - 2048./(3.*xp12) + 5120./(3.*xp1))*H01100 + (-1024./x + 1024.*x - 1024.*x2 + 1024./xp1)*H010100 + (-1024. + 3072./xm1 + 512.*x + 6144.*x2 - 3072./xp1)*H001000 + (-13824. - 2048./xm1 + 5632.*x - 4096.*x2 + 2048./xp1)*H001100 + (-45056. - 12288./xm1 + 12288./x + 32768.*x - 12288.*x2)*H0m1m1m100 + (512. + 1024./xm1 - 7168./x - 17920.*x - 5120.*x2 + 6144./xp1)*H0m1m1000 + (3072./x + 9216.*x + 3072.*x2 - 3072./xp1)*H0m10000 + (-12288. - 6144./x - 6144.*x - 6144.*x2 + 6144./xp1)*Hm10m1000 + (-4608. + 95744./(3.*x) - 4608.*x + 95744.*x2/3.)*Hm1m1m100 + (32768. + 16384./x + 16384.*x + 16384.*x2 - 16384./xp1)*Hm1m1m1010 + (65536. + 32768./x + 32768.*x + 32768.*x2 - 32768./xp1)*Hm1m1m1011 + (-18048. - 66176./(3.*x) - 18048.*x - 66176.*x2/3.)*Hm1m1000 + (16384. + 8192./x + 8192.*x + 8192.*x2 - 8192./xp1)*Hm1m10100 + (38912./5. + 9856./x + 151936.*x/15. + 9856.*x2 + 7040./(3.*xp1))*Hm10000 + (-12288. - 7168./x - 5120.*x - 7168.*x2 + 7168./xp1)*Hm101000 + (8192. + 2048./x + 6144.*x + 2048.*x2 - 2048./xp1)*Hm101100 + (-1408./(3.*xm1) - 5888.*x/3. - 1408./(3.*xp1))*H00000 + (8192. + 8192./xm1 - 8192./x + 8192.*x2)*H10m1m1m10 + (-22528. - 13312./xm1 + 13312./x + 9216.*x - 13312.*x2)*H10m1m100 + (12288. + 7168./xm1 - 7168./x - 5120.*x + 7168.*x2)*H10m1000 + (38912./5. - 7040./(3.*xm1) - 9856./x - 151936.*x/15. + 9856.*x2)*H10000 + (16384. + 8192./xm1 - 8192./x - 8192.*x + 8192.*x2)*H110m1m10 + (8192. + 4096./xm1 - 4096./x - 4096.*x + 4096.*x2)*H110m100 + (18048. - 66176./(3.*x) - 18048.*x + 66176.*x2/3.)*H11000 + (-49152. - 24576./xm1 + 24576./x + 24576.*x - 24576.*x2)*H1110m10 + (13056. - 14080./(3.*x) - 13056.*x + 14080.*x2/3.)*H11100 + (12288. + 6144./xm1 - 6144./x - 6144.*x + 6144.*x2)*H101000 + (3072./xm1 - 3072./x - 9216.*x + 3072.*x2)*H010000 + (-512. + 6144./xm1 - 7168./x - 17920.*x + 5120.*x2 + 1024./xp1)*H011000 + (-2048./x + 2048.*x - 2048.*x2 + 2048./xp1)*H011100 + (24576. + 12288./x + 12288.*x + 12288.*x2 - 12288./xp1)*Hm1m1m1000 + (-12288. - 6144./x - 6144.*x - 6144.*x2 + 6144./xp1)*Hm1m10000 + (2048. + 1024./x + 1024.*x + 1024.*x2 - 1024./xp1)*Hm100000 + (2048. + 1024./xm1 - 1024./x - 1024.*x + 1024.*x2)*H100000 + (12288. + 6144./xm1 - 6144./x - 6144.*x + 6144.*x2)*H110000 + (24576. + 12288./xm1 - 12288./x - 12288.*x + 12288.*x2)*H111000 + (-218272./15. + 128./(15.*xm12) - 20768./(15.*xm1) - 3008./(3.*x) - 723296.*x/9. - 904768.*x2/135. - 256./(45.*xp12) + 1408./(15.*xp1) + (22528. - 3840./xm1 + 3072.*x - 7680.*x2 + 3840./xp1)*H00m1 + (-86528./3. + 1024./(3.*xm13) + 2048./(3.*xm12) + 43136./(3.*xm1) + 12928.*x - 188672.*x2/3.)*H0m1 + (73120. - 1024./(3.*xm12) - 512./xm1 + 7392./x + 219872.*x/3. + 7392.*x2)*Hm1 + (-230528./45. - 128./(15.*xm13) + 768./(5.*xm12) - 134816./(15.*xm1) - 596480.*x/9. - 44672.*x2/9. - 256./(45.*xp13) - 7168./(45.*xp12) - 173792./(45.*xp1))*H0 + (112672./3. - 21856./(9.*x) - 113696.*x/3. + 21856.*x2/9. - 2048./(3.*xp12) + 1024./xp1)*H1 + (-42496. + 23808.*x - 54912.*x2 - 2048./(3.*xp13) + 4096./(3.*xp12) - 11648./(3.*xp1))*H01 + (-1024. - 8960./xm1 - 7680.*x - 17920.*x2 + 8960./xp1)*H001 + (-43008. - 14336./xm1 + 22528./x + 53248.*x - 6144.*x2 - 8192./xp1)*H0m1m1 + (23552. + 5632./xm1 - 9728./x - 30208.*x + 1536.*x2 + 4096./xp1)*H0m10 + (16384. + 8192./x + 8192.*x + 8192.*x2 - 8192./xp1)*Hm10m1 + (29952. + 188672./(3.*x) + 29952.*x + 188672.*x2/3.)*Hm1m1 + (-30464./5. - 87296./(3.*x) - 161792.*x/15. - 87296.*x2/3. - 14080./(3.*xp1))*Hm10 + (25600. + 16896./x + 8704.*x + 16896.*x2 - 16896./xp1)*Hm101 + (-512./(3.*xm13) - 1024./(3.*xm12) - 2560./(3.*xm1) - 1024.*x/3. - 512./(3.*xp13) + 1024./(3.*xp12) - 2560./(3.*xp1))*H00 + (-39936. - 22016./xm1 + 22016./x + 17920.*x - 22016.*x2)*H10m1 + (-122496./5. + 7040./xm1 + 87296./(3.*x) + 157696.*x/5. - 87296.*x2/3.)*H10 + (-69504. + 54912./x + 69504.*x - 54912.*x2)*H11 + (-36864. - 18432./xm1 + 18432./x + 18432.*x - 18432.*x2)*H101 + (13312. - 5120./xm1 + 9728./x + 24064.*x - 512.*x2 - 4608./xp1)*H010 + (-19968. - 18432./xm1 + 17408./x + 36352.*x - 19456.*x2 + 1024./xp1)*H011 + (-32768. - 16384./x - 16384.*x - 16384.*x2 + 16384./xp1)*Hm1m1m1 + (16384. + 8192./x + 8192.*x + 8192.*x2 - 8192./xp1)*Hm1m10 + (4096. + 3072./x + 1024.*x + 3072.*x2 - 3072./xp1)*Hm100 + (4096. + 3072./xm1 - 3072./x - 1024.*x + 3072.*x2)*H100 + (-20480. - 10240./xm1 + 10240./x + 10240.*x - 10240.*x2)*H110 + (-73728. - 36864./xm1 + 36864./x + 36864.*x - 36864.*x2)*H111)*zeta3 + (2368. - 704./xm1 + 128./x + 4544.*x - 512.*x2 + 192./xp1)*zeta32 + zeta2*(-130912./27. - 64./(45.*xm1) + 128./(3.*x) - 478528.*x/45. - 512.*x2/3. + 34496./(45.*xp1) + (-3584. - 5120./xm1 - 3072.*x - 10240.*x2 + 5120./xp1)*H000m1 + (-257152./15. + 512./(3.*xm13) + 1024./(3.*xm12) + 7424./xm1 + 117248.*x/5. - 85888.*x2/3. + 2816./xp1)*H00m1 + (1748672./45. + 512./(45.*xm13) - 6656./(45.*xm12) + 556864./(45.*xm1) + 85632.*x + 101888.*x2/9.)*H0m1 + (159200./3. - 512./(45.*xm12) - 256./(15.*xm1) + 852928./(135.*x) + 2388256.*x/45. + 852928.*x2/135.)*Hm1 + (-159104./15. + 128./(15.*xm12) - 1696./(5.*xm1) - 2978048.*x/45. - 1331456.*x2/135. - 128./(45.*xp12) - 5536./(15.*xp1))*H0 + (886112./45. + 256./(3.*xm1) + 478528./(135.*x) - 886112.*x/45. - 478528.*x2/135.)*H1 + (123968./9. + 171776.*x/9. + 3968.*x2/9. - 512./(3.*xp12) + 3520./(3.*xp1))*H01 + (-128./5. + 11264./(3.*xm1) + 130304.*x/15. - 9856.*x2/3. - 512./(3.*xp13) + 1024./(3.*xp12) + 256./(3.*xp1))*H001 + (512. - 1024./xm1 - 2048.*x2 + 1024./xp1)*H0001 + (-47104. - 1024./xm1 + 2048.*x - 2048.*x2 + 1024./xp1)*H00m1m1 + (11776. - 6656./xm1 + 6144.*x - 13312.*x2 + 6656./xp1)*H00m10 + (-45056. - 12288./xm1 + 12288./x + 32768.*x - 12288.*x2)*H0m10m1 + (28672./3. - 1024./(3.*xm13) - 2048./(3.*xm12) - 72704./(3.*xm1) - 128000.*x/3. + 191488.*x2/3.)*H0m1m1 + (-126464./3. + 11264./xm1 + 9344.*x/3. - 68992.*x2)*H0m10 + (-16896. - 4096./xm1 + 2048./x + 6656.*x - 6144.*x2 + 2048./xp1)*H0m101 + (6144. + 3072./x + 3072.*x + 3072.*x2 - 3072./xp1)*Hm100m1 + (-4608. + 95744./(3.*x) - 4608.*x + 95744.*x2/3.)*Hm10m1 + (-335360./3. + 1024./(3.*xm12) + 512./xm1 - 101888./(9.*x) - 335872.*x/3. - 101888.*x2/9.)*Hm1m1 + (181568./3. + 18688./(3.*x) + 181568.*x/3. + 18688.*x2/3.)*Hm10 + (-8064. + 9856./(3.*x) - 8064.*x + 9856.*x2/3.)*Hm101 + (-2048. - 2048.*x)*Hm1001 + (-236416./45. - 128./(15.*xm13) - 512./(5.*xm12) - 45952./(5.*xm1) - 112192.*x/9. - 61120.*x2/9. - 128./(45.*xp13) + 4096./(45.*xp12) - 38656./(45.*xp1))*H00 + (-32768. - 17408./xm1 + 17408./x + 15360.*x - 17408.*x2)*H100m1 + (-81792./5. - 28160./(3.*xm1) - 9856./(3.*x) + 104576.*x/15. + 9856.*x2/3.)*H10m1 + (-37504./3. + 5056./(9.*x) + 36992.*x/3. - 5056.*x2/9. - 1024./(3.*xp12) + 512./xp1)*H10 + (-4480. - 3968./(9.*x) + 12928.*x/3. + 3968.*x2/9. - 1024./(3.*xp12) + 512./xp1)*H11 + (-8192. - 4096./xm1 + 4096./x + 4096.*x - 4096.*x2)*H1001 + (-35328. - 6144./xm1 - 2048./x - 8704.*x - 14336.*x2 + 8192./xp1)*H010m1 + (-68608./3. - 18304.*x - 52096.*x2/3. - 1024./(3.*xp13) + 2048./(3.*xp12) - 768./xp1)*H010 + (-10240./3. - 8704.*x/3. - 1024./(3.*xp13) + 2048./(3.*xp12) + 512./(3.*xp1))*H011 + (-14336. - 6144./xm1 + 7680.*x - 12288.*x2 + 6144./xp1)*H0010 + (-6144. - 2048./xm1 + 2048.*x - 4096.*x2 + 2048./xp1)*H0011 + (90112. + 24576./xm1 - 24576./x - 65536.*x + 24576.*x2)*H0m1m1m1 + (-22016. - 9216./xm1 + 23552./x + 55808.*x + 5120.*x2 - 14336./xp1)*H0m1m10 + (-22016. - 3072./xm1 - 8192./x - 14848.*x - 14336.*x2 + 11264./xp1)*H0m100 + (28672. + 14336./x + 14336.*x + 14336.*x2 - 14336./xp1)*Hm10m10 + (9216. - 191488./(3.*x) + 9216.*x - 191488.*x2/3.)*Hm1m1m1 + (50304. + 68992./x + 50304.*x + 68992.*x2)*Hm1m10 + (8192. + 4096./x + 4096.*x + 4096.*x2 - 4096./xp1)*Hm1m101 + (-216192./5. - 81664./(3.*x) - 683776.*x/15. - 81664.*x2/3. - 7040./(3.*xp1))*Hm100 + (18432. + 11264./x + 7168.*x + 11264.*x2 - 11264./xp1)*Hm1010 + (4096. + 4096./x + 4096.*x2 - 4096./xp1)*Hm1011 + (12672. + 256./(3.*xm13) + 512./(3.*xm12) + 9728./(3.*xm1) + 24704.*x/3. + 12672.*x2 + 256./(3.*xp13) - 512./(3.*xp12) - 2944./(3.*xp1))*H000 + (40960. + 22528./xm1 - 22528./x - 18432.*x + 22528.*x2)*H10m1m1 + (-45056. - 22528./xm1 + 22528./x + 22528.*x - 22528.*x2)*H10m10 + (8704./5. + 7040./xm1 + 43648./(3.*x) + 26496.*x/5. - 43648.*x2/3.)*H100 + (-24576. - 12288./xm1 + 12288./x + 12288.*x - 12288.*x2)*H110m1 + (-4992. + 52096./(3.*x) + 4992.*x - 52096.*x2/3.)*H110 + (-12288. - 6144./xm1 + 6144./x + 6144.*x - 6144.*x2)*H1010 + (20480. - 1024./xm1 + 5120./x + 19456.*x + 3072.*x2 - 4096./xp1)*H0100 + (-512. - 6144./xm1 + 5120./x + 18944.*x - 7168.*x2 + 1024./xp1)*H0110 + (-57344. - 28672./x - 28672.*x - 28672.*x2 + 28672./xp1)*Hm1m1m10 + (45056. + 22528./x + 22528.*x + 22528.*x2 - 22528./xp1)*Hm1m100 + (-6144. - 3584./x - 2560.*x - 3584.*x2 + 3584./xp1)*Hm1000 + (3072. + 1536./xm1 - 3072.*x + 3072.*x2 - 1536./xp1)*H0000 + (6144. + 2560./xm1 - 2560./x - 3584.*x + 2560.*x2)*H1000 + (-4096. - 2048./xm1 + 2048./x + 2048.*x - 2048.*x2)*H1100 + (-24576. - 12288./xm1 + 12288./x + 12288.*x - 12288.*x2)*H1110 + 256.*dlm/(3.*xm1) + (-258944./5. - 256./(3.*xm13) - 512./(3.*xm12) - 2304./xm1 + 23936./(3.*x) - 283648.*x/15. - 60544.*x2 + 1280./(3.*xp13) - 2560./(3.*xp12) + 1664./xp1 + (28672. + 11776./x + 16896.*x + 11776.*x2 - 11776./xp1)*Hm1 + (-13824. - 10752./xm1 + 3072./x + 16128.*x - 18432.*x2 + 7680./xp1)*H0 + (-51200. - 25088./xm1 + 25088./x + 26112.*x - 25088.*x2)*H1)*zeta3) + (492064./45. - 128./(45.*xm13) - 2176./(45.*xm12) - 129496./(45.*xm1) + 21472./(3.*x) - 299216.*x/3. + 56144.*x2/9. - 224./(15.*xp13) - 1664./(5.*xp12) - 248008./(15.*xp1) + (102720. + 19456./xm1 + 512./x - 23360.*x + 39424.*x2 - 19968./xp1)*H0m1 + (454832./5. + 37840./(3.*x) + 393232.*x/5. + 37840.*x2/3. - 12320./xp1)*Hm1 + (-48032. + 128./(3.*xm13) + 256./(3.*xm12) - 32272./(3.*xm1) - 141792.*x/5. - 143264.*x2/3. - 1088./(3.*xp13) + 2176./(3.*xp12) + 12688./(3.*xp1))*H0 + (-239952./5. + 7040./(3.*xm1) + 105424./(3.*x) + 755056.*x/15. - 105424.*x2/3.)*H1 + (-15424. - 11520./xm1 + 11008./x + 19648.*x - 12032.*x2 + 512./xp1)*H01 + (-79872. - 39936./x - 39936.*x - 39936.*x2 + 39936./xp1)*Hm1m1 + (30464. + 17408./x + 13056.*x + 17408.*x2 - 17408./xp1)*Hm10 + (-7680. - 5760./xm1 + 8832.*x - 11520.*x2 + 5760./xp1)*H00 + (-10752. - 5632./xm1 + 5632./x + 5120.*x - 5632.*x2)*H10 + (-46080. - 23040./xm1 + 23040./x + 23040.*x - 23040.*x2)*H11)*zeta4 + (-3264. + 128./(3.*xm13) + 256./(3.*xm12) - 4480./xm1 + 11968./(3.*x) - 173504.*x/3. - 1760.*x2/3. - 384./xp13 + 768./xp12 - 160./xp1 + (25344. + 14976./x + 10368.*x + 14976.*x2 - 14976./xp1)*Hm1 + 24704.*x*H0 + (33024. + 16256./xm1 - 16256./x - 16768.*x + 16256.*x2)*H1)*zeta5 + (-78352./3. - 43744./(3.*xm1) - 1984./x + 133904.*x/3. - 87488.*x2/3. + 46720./(3.*xp1))*zeta6)
           + CA * CA * CA * _nf * (29937493./1215. - 6213535./(243.*x) - 29575438.*x/1215. + 6213535.*x2/243. + (-2579498./135. + 2048./(27.*xm1) - 356608./(81.*x) + 2221508.*x/405. - 4225606.*x2/243. + 5278./(135.*xp1))*H0 + (-4141088./405. - 266810./(243.*x) + 4141088.*x/405. + 266810.*x2/243.)*H1 + (-702286./81. + 41504./(81.*xm1) + 6632./(27.*x) - 214306.*x/81. - 115280.*x2/81. + 244./(9.*xp1))*H01 + (50984./135. + 128./(135.*xm12) + 29912./(135.*xm1) + 9088./(27.*x) + 271048.*x/135. + 1673072.*x2/405. + 64./(9.*xp1))*H001 + (-305288./135. - 128./(135.*xm13) - 256./(135.*xm12) + 62744./(135.*xm1) - 8704.*x/27. + 17176.*x2/27. - 1096./(3.*xp1))*H0001 + (-208./3. - 224./(9.*xm1) - 9712.*x/9. + 448.*x2/3. + 256./(9.*xp1))*H00001 + (-640. + 864.*x)*H000001 + (-3968./3. + 96.*x)*H0000m10 + (-22720./9. + 736./(9.*xm1) - 4336.*x/3. + 2432.*x2/9. + 64./(9.*xp13) - 128./(9.*xp12) - 64./xp1)*H000m10 + (1472. + 256.*x)*H000m101 + (-550208./135. - 1864./(9.*xm1) + 832./(9.*x) + 73120.*x/27. - 34096.*x2/27. + 128./(135.*xp13) + 704./(135.*xp12) + 40936./(135.*xp1))*H00m10 + (65216./45. + 1792./(9.*xm1) - 256./(3.*x) - 32032.*x/15. - 4096.*x2/9. - 832./(9.*xp1))*H00m101 + (7840./3. - 4192.*x/3.)*H00m1001 + (-55488./5. + 8360./(27.*xm1) + 32960./(27.*x) + 266272.*x/135. - 1036528.*x2/405. + 128./(135.*xp12) + 416./(45.*xp1))*H0m10 + (-551824./135. + 256./(135.*xm13) + 512./(135.*xm12) - 49648./(135.*xm1) - 8000./(9.*x) + 360976.*x/27. - 18992.*x2/9. + 640./xp1)*H0m101 + (34064./9. + 448./(3.*xm1) - 128./x + 15472.*x/9. - 640.*x2)*H0m1001 + (-128. + 128.*x)*H0m10001 + (-7496. + 16972./(3.*x) - 2823848.*x/405. + 16972.*x2/3. + 212032./(405.*xp1))*Hm10 + (-756856./135. - 256./(135.*xm12) - 128./(45.*xm1) - 423152./(405.*x) - 759608.*x/135. - 423152.*x2/405. - 64./(3.*xp1))*Hm101 + (35000./9. - 50744./(27.*x) + 42680.*x/9. - 50744.*x2/27. + 2560./(3.*xp1))*Hm1001 + (-640. - 448./(9.*x) - 1792.*x/3. - 448.*x2/9. + 128./(3.*xp1))*Hm10001 + (1062452./135. + 19474./(81.*xm1) - 29824./(81.*x) + 3733078.*x/405. + 553624.*x2/81. - 100526./(405.*xp1))*H00 + (-222140./81. + 41504./(81.*xm1) + 67588./(81.*x) + 263644.*x/81. - 67588.*x2/81.)*H10 + (-23008./27. - 5680./(27.*x) + 23008.*x/27. + 5680.*x2/27.)*H11 + (10832./9. + 6560./(27.*x) - 10832.*x/9. - 6560.*x2/27.)*H101 + (-66544./9. + 3136./(9.*xm1) - 4640./(27.*x) + 23248.*x/3. + 4640.*x2/27. + 128./(9.*xp12) - 64./(3.*xp1))*H1001 + (16544./45. + 448./(9.*xm1) - 512./(9.*x) - 4768.*x/15. + 512.*x2/9.)*H10001 + (13504./9. + 64./(3.*xm1) - 7456./(27.*x) - 3520.*x + 17888.*x2/9. - 32./(9.*xp1))*H010 + (15568./27. + 6560./(27.*x) - 49616.*x/27. - 6560.*x2/27. - 64./(9.*xp1))*H011 + (16160./9. + 1280./(3.*xm1) - 5504./(9.*x) + 2336.*x/9. + 5504.*x2/9.)*H0101 + (-27824./9. + 128./(3.*xm1) + 128./(3.*x) - 39472.*x/9. + 2432.*x2/9. + 128./(9.*xp13) - 256./(9.*xp12))*H01001 + (704./3. + 704.*x/3.)*H010001 + (608. + 1600./(3.*xm1) - 704./x + 688.*x/3. + 19280.*x2/27. - 64./(9.*xp12) - 96./xp1)*H0010 + (26560./9. + 1280./(3.*xm1) - 5504./(9.*x) + 25504.*x/9. + 19744.*x2/27. - 128./(9.*xp12) + 64./(3.*xp1))*H0011 + (32./3. + 128./(3.*xm1) - 1696.*x/3. - 256.*x2/3.)*H00101 + (-4352./3. + 1856.*x)*H001001 + (3040./9. + 640./(9.*xm1) - 14960.*x/9. - 1216.*x2/9. - 64./(9.*xp13) + 128./(9.*xp12) + 32./(9.*xp1))*H00010 + (1472./9. + 896./(9.*xm1) - 15040.*x/9. - 2816.*x2/9. - 128./(9.*xp13) + 256./(9.*xp12) + 64./(9.*xp1))*H00011 + (192. + 192.*x)*H000101 + (320. + 672.*x)*H000010 + (832. + 832.*x)*H000011 + (-160. + 1696.*x)*H000m1m10 + (176. - 976.*x)*H000m100 + (-2048./3. + 4736.*x/3.)*H00m10m10 + (-2224./5. + 128./(9.*xm13) + 256./(9.*xm12) - 1600./(9.*xm1) + 256./(3.*x) - 22576.*x/45. + 1216.*x2/9. + 256./(9.*xp1))*H00m1m10 + (-14272./3. + 1728.*x)*H00m1m101 + (8056./45. - 64./(9.*xm13) - 128./(9.*xm12) + 2464./(9.*xm1) - 512./(3.*x) - 13688.*x/9. - 1888.*x2/9. - 544./(9.*xp1))*H00m100 + (-256./3. - 1408.*x/3.)*H00m1010 + (-2432./3. - 2432.*x/3.)*H00m1011 + (-832. + 832.*x)*H0m100m10 + (-64. + 128./(9.*xm13) + 256./(9.*xm12) - 448./(9.*xm1) + 896./(3.*x) - 1792.*x + 640.*x2/3.)*H0m10m10 + (-8576./3. + 8576.*x/3.)*H0m10m101 + (126976./27. - 128./(9.*xm12) + 1616./(9.*xm1) + 256./(9.*x) + 4976.*x/27. + 57472.*x2/27. - 1280./(3.*xp1))*H0m1m10 + (-5856. - 640./(9.*xm1) + 1024./(3.*x) - 6688.*x/9. + 13312.*x2/9.)*H0m1m101 + (-9728./3. + 9728.*x/3.)*H0m1m1001 + (-103048./15. + 128./(135.*xm13) + 1216./(135.*xm12) - 36944./(135.*xm1) - 15776./(9.*x) + 164752.*x/27. - 93320.*x2/27. + 960./xp1)*H0m100 + (3584./9. + 640./(9.*xm1) + 128./(3.*x) + 10688.*x/9. + 1664.*x2/9.)*H0m1010 + (-1088./9. + 512./(9.*xm1) + 256./(3.*x) + 18496.*x/9. + 4864.*x2/9.)*H0m1011 + (192. - 192.*x)*H0m10010 + (64./3. + 64.*x/3.)*Hm1000m10 + (-36224./45. + 800./(3.*x) - 3776.*x/5. + 800.*x2/3. + 448./(9.*xp1))*Hm100m10 + (22976./9. - 128./(9.*xm12) - 64./(3.*xm1) + 29120./(27.*x) + 6400.*x/3. + 29120.*x2/27. - 1280./(3.*xp1))*Hm10m10 + (-3264. + 8192./(9.*x) - 3264.*x + 8192.*x2/9.)*Hm10m101 + (96328./135. - 1146512./(405.*x) + 96328.*x/135. - 1146512.*x2/405.)*Hm1m10 + (-73232./9. + 21232./(9.*x) - 80912.*x/9. + 21232.*x2/9. - 2560./(3.*xp1))*Hm1m101 + (-13568./3. + 768./x - 13568.*x/3. + 768.*x2)*Hm1m1001 + (-1605472./135. - 128./(135.*xm12) - 64./(45.*xm1) - 29488./(9.*x) - 534656.*x/45. - 29488.*x2/9. + 32./(3.*xp1))*Hm100 + (-5552./9. - 10256./(27.*x) - 3632.*x/9. - 10256.*x2/27. + 640./(3.*xp1))*Hm1010 + (-18976./9. - 3232./(27.*x) - 18976.*x/9. - 3232.*x2/27.)*Hm1011 + (256. + 256./(3.*x) + 256.*x + 256.*x2/3.)*Hm10101 + (128./3. + 128.*x/3.)*Hm101001 + (3040./3. + 1792./(9.*x) + 3040.*x/3. + 1792.*x2/9.)*Hm10010 + (3584./3. + 3584./(9.*x) + 3584.*x/3. + 3584.*x2/9.)*Hm10011 + (-64./3. - 64.*x/3.)*Hm100010 + (-128./3. - 128.*x/3.)*Hm100011 + (12440./9. + 64./(135.*xm12) + 704./(15.*xm1) + 141308.*x/135. + 141568.*x2/27. - 64./(135.*xp12) - 256./(15.*xp1))*H000 + (720. + 256./(3.*xm1) - 224./(9.*x) - 1904.*x/3. + 224.*x2/9.)*H100m10 + (-26704./9. - 640./(3.*xm1) + 7088./(27.*x) + 24848.*x/9. - 7088.*x2/27. + 128./(9.*xp12) - 64./(3.*xp1))*H10m10 + (18752./45. + 1408./(9.*xm1) - 3328./(9.*x) - 3904.*x/15. + 3328.*x2/9.)*H10m101 + (89156./27. + 5200./(27.*xm1) - 55792./(27.*x) - 83956.*x/27. + 55792.*x2/27.)*H100 + (10832./9. + 6560./(27.*x) - 10832.*x/9. - 6560.*x2/27.)*H110 + (928. - 1664./(9.*x) - 928.*x + 1664.*x2/9.)*H11001 + (2944./3. + 1280./(3.*xm1) - 5504./(9.*x) - 1664.*x/3. + 5504.*x2/9.)*H1010 + (-848./3. + 128./(3.*xm1) - 320./(3.*x) + 976.*x/3. + 320.*x2/3.)*H10010 + (-960. - 512./(3.*x) + 960.*x + 512.*x2/3.)*H10011 + (800./3. + 800.*x/3.)*H0100m10 + (-12368./9. - 128./(3.*xm1) + 128./(3.*x) - 7472.*x/9. + 2048.*x2/9. + 128./(9.*xp13) - 256./(9.*xp12) - 448./(9.*xp1))*H010m10 + (-1664./3. - 1664.*x/3.)*H010m101 + (11180./9. + 1600./(3.*xm1) - 9248./(9.*x) - 68204.*x/9. + 976.*x2 + 64./(9.*xp12))*H0100 + (16160./9. + 1280./(3.*xm1) - 5504./(9.*x) + 2336.*x/9. + 5504.*x2/9.)*H0110 + (64. + 64.*x)*H011001 + (-256./3. - 256.*x/3.)*H01010 + (-800./3. - 800.*x/3.)*H010010 + (-2176./3. - 2176.*x/3.)*H010011 + (-2528./3. + 544.*x/3.)*H0010m10 + (-2816./9. + 800./(9.*xm1) - 2240.*x/3. + 32.*x2/3. + 64./(9.*xp13) - 128./(9.*xp12) - 448./(9.*xp1))*H00100 + (32./3. + 128./(3.*xm1) - 1696.*x/3. - 256.*x2/3.)*H00110 + (-16. + 560.*x)*H000100 + (192. + 192.*x)*H000110 + (4480./3. - 4480.*x/3.)*H00m1m1m10 + (-8992./3. + 9824.*x/3.)*H00m1m100 + (2320./3. - 5968.*x/3.)*H00m1000 + (768. - 768.*x)*H0m10m1m10 + (-7744./3. + 7744.*x/3.)*H0m10m100 + (768. - 768.*x)*H0m1m10m10 + (-1856./3. - 256./(9.*xm13) - 512./(9.*xm12) + 128./(9.*xm1) - 256./x + 7360.*x/3. - 256.*x2)*H0m1m1m10 + (14848./3. - 14848.*x/3.)*H0m1m1m101 + (-10096./3. + 128./(9.*xm13) + 256./(9.*xm12) - 128./xm1 + 640./x - 24560.*x/9. + 9344.*x2/9.)*H0m1m100 + (-384. + 384.*x)*H0m1m1010 + (11960./9. - 64./(9.*xm13) - 128./(9.*xm12) + 992./(9.*xm1) - 1024./(3.*x) + 18328.*x/9. - 2944.*x2/9. + 128./(3.*xp1))*H0m1000 + (4096./3. - 4096.*x/3.)*H0m10100 + (896. - 256./x + 896.*x - 256.*x2)*Hm10m1m10 + (-2976. + 7552./(9.*x) - 2976.*x + 7552.*x2/9.)*Hm10m100 + (896. - 256./x + 896.*x - 256.*x2)*Hm1m10m10 + (-15424./9. + 256./(9.*xm12) + 128./(3.*xm1) + 12800./(27.*x) - 1728.*x + 12800.*x2/27.)*Hm1m1m10 + (5376. - 14848./(9.*x) + 5376.*x - 14848.*x2/9.)*Hm1m1m101 + (1624./9. - 128./(9.*xm12) - 64./(3.*xm1) + 96488./(27.*x) - 9832.*x/9. + 96488.*x2/27. - 1280./xp1)*Hm1m100 + (-3776./3. - 1280./(9.*x) - 3776.*x/3. - 1280.*x2/9.)*Hm1m1010 + (-4096./3. - 4096./(9.*x) - 4096.*x/3. - 4096.*x2/9.)*Hm1m1011 + (-22192./9. + 64./(9.*xm12) + 32./(3.*xm1) - 68080./(27.*x) - 1616.*x - 68080.*x2/27. + 2560./(3.*xp1))*Hm1000 + (128./3. + 128.*x/3.)*Hm1010m10 + (7840./3. - 1120./(9.*x) + 7840.*x/3. - 1120.*x2/9.)*Hm10100 + (256. + 256./(3.*x) + 256.*x + 256.*x2/3.)*Hm10110 + (64./3. + 64.*x/3.)*Hm100100 + (4352./3. - 64./(135.*xm13) - 128./(135.*xm12) + 26872./(135.*xm1) - 130432.*x/27. + 6656.*x2/9. - 64./(135.*xp13) + 128./(135.*xp12) - 30728./(135.*xp1))*H0000 + (128./3. - 128.*x/3.)*H100m1m10 + (-64./3. + 64.*x/3.)*H100m100 + (128./3. - 128.*x/3.)*H10m10m10 + (-1920. - 512./(3.*xm1) - 1984./(9.*x) + 5248.*x/3. + 1984.*x2/9.)*H10m1m10 + (60256./45. + 2240./(9.*xm1) - 160./x - 16352.*x/15. + 160.*x2)*H10m100 + (2612./3. + 3488./(9.*xm1) - 14672./(27.*x) - 4316.*x/9. + 14672.*x2/27. + 64./(9.*xp12) - 32./(3.*xp1))*H1000 + (-2464./3. - 512./(3.*xm1) - 896./(9.*x) + 1952.*x/3. + 896.*x2/9.)*H110m10 + (25544./3. + 1280./(3.*xm1) - 10352./(9.*x) - 72728.*x/9. + 10352.*x2/9. + 128./(9.*xp12) - 64./(3.*xp1))*H1100 + (640./3. + 128./(3.*xm1) + 1408./(9.*x) - 512.*x/3. - 1408.*x2/9.)*H10100 + (-1152. - 1152.*x)*H010m1m10 + (896./3. + 896.*x/3.)*H010m100 + (2624./9. + 128./xm1 - 12640.*x/9. - 640.*x2/9. + 64./(9.*xp13) - 128./(9.*xp12) - 224./(9.*xp1))*H01000 + (-1856./3. - 1856.*x/3.)*H0110m10 + (23776./9. + 128./(3.*xm1) + 2144.*x - 2816.*x2/9. + 128./(9.*xp13) - 256./(9.*xp12) - 896./(9.*xp1))*H01100 + (1280./3. + 1280.*x/3.)*H010100 + (1456./3. + 2512.*x/3.)*H001000 + (6464./3. - 1152.*x)*H001100 + (12032./3. - 12032.*x/3.)*H0m1m1m100 + (-2016. + 2016.*x)*H0m1m1000 + (656. - 656.*x)*H0m10000 + (4480. - 12032./(9.*x) + 4480.*x - 12032.*x2/9.)*Hm1m1m100 + (-7888./3. + 5248./(9.*x) - 8144.*x/3. + 5248.*x2/9. - 256./(3.*xp1))*Hm1m1000 + (31912./45. - 192./x + 11224.*x/15. - 192.*x2 + 352./(9.*xp1))*Hm10000 + (64./3. + 64.*x/3.)*Hm101000 + (128./3. + 128.*x/3.)*Hm101100 + (-1280./3. - 32./(9.*xm1) - 1504.*x/9. - 32./(9.*xp1))*H00000 + (-256./3. + 256.*x/3.)*H10m1m1m10 + (128./3. - 128.*x/3.)*H10m1m100 + (-64./3. + 64.*x/3.)*H10m1000 + (7912./45. + 416./(9.*xm1) + 64./(3.*x) - 648.*x/5. - 64.*x2/3.)*H10000 + (4448./3. + 640./(3.*xm1) + 640./(9.*x) - 3808.*x/3. - 640.*x2/9.)*H11000 + (32. + 3200./(9.*x) - 32.*x - 3200.*x2/9.)*H11100 + (272. + 272.*x)*H010000 + (960. + 960.*x)*H011000 + (1984./3. + 1984.*x/3.)*H011100 + 320.*x*H000000 + (-467152./135. - 64./(45.*xm12) + 11732./(135.*xm1) + 41824./(9.*x) - 36920.*x/9. - 1370296.*x2/405. + 128./(135.*xp12) - 208./(15.*xp1) + (-11728./3. + 2448.*x)*H00m1 + (-36200./9. + 128./(9.*xm13) + 256./(9.*xm12) - 800./(9.*xm1) + 1024./(3.*x) - 25304.*x/9. + 8704.*x2/9.)*H0m1 + (-37724./9. - 128./(9.*xm12) - 64./(3.*xm1) + 42988./(27.*x) - 43420.*x/9. + 42988.*x2/27. - 640./xp1)*Hm1 + (107584./135. + 64./(45.*xm13) + 448./(45.*xm12) - 19492./(45.*xm1) + 4288./(9.*x) + 503368.*x/27. + 2080.*x2/27. + 128./(135.*xp13) - 1216./(135.*xp12) + 41716./(135.*xp1))*H0 + (-60956./9. - 2176./(9.*xm1) + 10516./(27.*x) + 58652.*x/9. - 10516.*x2/27. - 256./(9.*xp12) + 128./(3.*xp1))*H1 + (-7504./3. + 448./(3.*xm1) - 1792./(3.*x) - 160.*x + 7360.*x2/9. - 256./(9.*xp13) + 512./(9.*xp12) + 1952./(9.*xp1))*H01 + (-9632./3. - 1408.*x/3.)*H001 + (3712. - 3712.*x)*H0m1m1 + (-8960./3. + 8960.*x/3.)*H0m10 + (14144./3. - 9088./(9.*x) + 14144.*x/3. - 9088.*x2/9.)*Hm1m1 + (-222464./45. + 896./(3.*x) - 70208.*x/15. + 896.*x2/3. + 2368./(9.*xp1))*Hm10 + (-256./3. - 256.*x/3.)*Hm101 + (-1088. - 64./(9.*xm13) - 128./(9.*xm12) + 1888./(9.*xm1) - 256./(3.*x) - 18080.*x/9. + 320.*x2 - 64./(9.*xp13) + 128./(9.*xp12) - 992./(9.*xp1))*H00 + (128./3. - 128.*x/3.)*H10m1 + (3896./5. + 352./xm1 - 2368./(3.*x) - 2136.*x/5. + 2368.*x2/3.)*H10 + (-2224. - 256./xm1 - 5824./(9.*x) + 1968.*x + 5824.*x2/9.)*H11 + (-976. - 976.*x)*H010 + (-6688./3. - 6688.*x/3.)*H011 + (-64./3. - 64.*x/3.)*Hm100 - 1408.*x*H000 + (-64./3. + 64.*x/3.)*H100)*zeta3 + (-832./3. + 1456.*x/3.)*zeta32 + zeta2*(702286./81. + 32./(135.*xm1) + 146116./(27.*x) - 194702.*x/45. + 115280.*x2/81. + 95036./(405.*xp1) + (-1552. + 592.*x)*H000m1 + (-75224./45. + 64./(9.*xm13) + 128./(9.*xm12) - 288./xm1 + 128./x + 84808.*x/45. + 1568.*x2/3. + 320./(3.*xp1))*H00m1 + (869264./135. - 256./(135.*xm13) - 1472./(135.*xm12) + 61768./(135.*xm1) + 8128./(9.*x) - 39832.*x/3. + 85712.*x2/27. - 2560./(3.*xp1))*H0m1 + (53668./9. + 256./(135.*xm12) + 128./(45.*xm1) - 150104./(405.*x) + 807772.*x/135. - 150104.*x2/405. + 64./(3.*xp1))*Hm1 + (-50984./135. - 64./(45.*xm12) - 932./(15.*xm1) + 23872./(27.*x) - 1592.*x/45. - 1673072.*x2/405. + 64./(135.*xp12) + 20564./(135.*xp1))*H0 + (-114316./135. + 32./(9.*xm1) + 474856./(405.*x) + 114316.*x/135. - 474856.*x2/405.)*H1 + (15008./27. - 640./(3.*xm1) + 1792./(3.*x) - 9496.*x/27. + 12224.*x2/27. - 64./(9.*xp12) - 808./(9.*xp1))*H01 + (-3496./15. - 512./(9.*xm1) - 128./(3.*x) + 36728.*x/45. + 1376.*x2/9. - 64./(9.*xp13) + 128./(9.*xp12) + 800./(9.*xp1))*H001 + (-272. - 1040.*x)*H0001 + (5504. - 7424.*x/3.)*H00m1m1 + (-3376. + 2096.*x)*H00m10 + (9728./3. - 9728.*x/3.)*H0m10m1 + (16640./3. - 128./(9.*xm13) - 256./(9.*xm12) + 704./(9.*xm1) - 1408./(3.*x) + 17728.*x/9. - 14464.*x2/9.)*H0m1m1 + (-4504. - 448./(3.*xm1) + 256./x - 2200.*x + 7744.*x2/9. + 64./(3.*xp1))*H0m10 + (576. - 576.*x)*H0m101 + (3712. - 9344./(9.*x) + 3712.*x - 9344.*x2/9.)*Hm10m1 + (7280. + 128./(9.*xm12) + 64./(3.*xm1) - 57296./(27.*x) + 73136.*x/9. - 57296.*x2/27. + 2560./(3.*xp1))*Hm1m1 + (-4096. + 61760./(27.*x) - 5056.*x + 61760.*x2/27. - 960./xp1)*Hm10 + (704. - 1760./(9.*x) + 1856.*x/3. - 1760.*x2/9. - 256./(3.*xp1))*Hm101 + (-64./3. - 64.*x/3.)*Hm1001 + (305288./135. + 64./(45.*xm13) - 32./(45.*xm12) - 18752./(45.*xm1) + 832./(9.*x) + 81824.*x/27. - 17176.*x2/27. + 64./(135.*xp13) + 352./(135.*xp12) + 55808./(135.*xp1))*H00 + (64./3. - 64.*x/3.)*H100m1 + (-61952./45. - 2176./(9.*xm1) + 2336./(9.*x) + 17024.*x/15. - 2336.*x2/9.)*H10m1 + (21560./3. - 2176./(9.*xm1) - 6376./(27.*x) - 66920.*x/9. + 6376.*x2/27. - 128./(9.*xp12) + 64./(3.*xp1))*H10 + (7712./9. + 6400./(27.*x) - 864.*x - 6400.*x2/27. - 128./(9.*xp12) + 64./(3.*xp1))*H11 + (-448. - 128./x + 448.*x + 128.*x2)*H101 + (-64./3. - 64.*x/3.)*H010m1 + (21352./9. - 64./xm1 - 512./(3.*x) + 14600.*x/3. - 448.*x2/9. - 128./(9.*xp13) + 256./(9.*xp12))*H010 + (928./3. - 128./x + 3680.*x/3. + 128.*x2 - 128./(9.*xp13) + 256./(9.*xp12) + 64./(9.*xp1))*H011 + (-384. - 384.*x)*H0101 + (688. - 7664.*x/3.)*H0010 + (-2240./3. - 2240.*x/3.)*H0011 + (-14848./3. + 14848.*x/3.)*H0m1m1m1 + (3936. - 3936.*x)*H0m1m10 + (-464./3. + 464.*x/3.)*H0m100 + (-5376. + 14848./(9.*x) - 5376.*x + 14848.*x2/9.)*Hm1m1m1 + (16144./3. - 8512./(9.*x) + 5296.*x - 8512.*x2/9. - 256./(3.*xp1))*Hm1m10 + (26888./45. + 1760./(9.*x) + 8056.*x/15. + 1760.*x2/9. - 544./(9.*xp1))*Hm100 + (-128./3. - 128.*x/3.)*Hm1010 + (-128./3. - 128.*x/3.)*Hm1011 + (208./3. + 32./(9.*xm13) + 64./(9.*xm12) + 304./(9.*xm1) - 3296.*x/9. - 448.*x2/3. + 32./(9.*xp13) - 64./(9.*xp12) - 176./(9.*xp1))*H000 + (-128./3. + 128.*x/3.)*H10m1m1 + (-6152./15. - 32./xm1 - 800./(9.*x) + 5672.*x/15. + 800.*x2/9.)*H100 + (-5360./3. - 256./(3.*xm1) + 64./(9.*x) + 5104.*x/3. - 64.*x2/9.)*H110 + (-1552./3. - 1552.*x/3.)*H0100 + (-2272./3. - 2272.*x/3.)*H0110 + (32./3. + 32.*x/3.)*Hm1000 + (640. - 768.*x)*H0000 + (32./3. - 32.*x/3.)*H1000 + 32.*dlm/(9.*xm1) + (-33328./15. - 32./(9.*xm13) - 64./(9.*xm12) - 368./(3.*xm1) + 352./(9.*x) + 31888.*x/15. - 256.*x2 + 160./(9.*xp13) - 320./(9.*xp12) + 464./(3.*xp1) + (160./3. + 160.*x/3.)*Hm1 + (-96. + 928.*x)*H0 + (-32./3. + 32.*x/3.)*H1)*zeta3) + (111688./135. + 64./(135.*xm13) - 112./(135.*xm12) - 36847./(135.*xm1) + 60526./(27.*x) + 149954.*x/9. + 610.*x2/9. + 112./(45.*xp13) - 904./(45.*xp12) - 25001./(45.*xp1) + (-7588./3. + 7588.*x/3.)*H0m1 + (-42646./15. + 7180./(9.*x) - 40846.*x/15. + 7180.*x2/9. + 120./xp1)*Hm1 + (-6964./3. + 16./(9.*xm13) + 32./(9.*xm12) - 644./(9.*xm1) + 96./x - 120032.*x/45. - 1792.*x2/9. - 136./(9.*xp13) + 272./(9.*xp12) - 1384./(9.*xp1))*H0 + (9848./45. - 704./(9.*xm1) - 140./x - 4456.*x/15. + 140.*x2)*H1 + (-1496./3. - 1496.*x/3.)*H01 + (-136./3. - 136.*x/3.)*Hm10 + (-104. + 2920.*x)*H00 + (16./3. - 16.*x/3.)*H10)*zeta4 + (-7064./3. + 16./(9.*xm13) + 32./(9.*xm12) - 168./xm1 - 880./(9.*x) + 63844.*x/9. - 1016.*x2/9. - 16./xp13 + 32./xp12 - 784./(3.*xp1) + (-48. - 48.*x)*Hm1 - 12200.*x*H0/3. + (16./3. - 16.*x/3.)*H1)*zeta5 + (-2589. - 32273.*x/9.)*zeta6)
           + CA * CA * CF * _nf * (-13919185./243. + 102653699./(2187.*x) + 105838.*x/9. - 2179886.*x2/2187. + (6507868./243. - 8./xm1 + 5370224./(729.*x) - 379883.*x/27. + 235408.*x2/81. - 20./(3.*xp1))*H0 + (566968./81. + 261929./(81.*x) - 658513.*x/81. - 170384.*x2/81.)*H1 + (864128./81. + 880./(3.*xm1) - 26608./(27.*x) + 577106.*x/81. + 92714.*x2/81. + 40./(3.*xp1))*H01 + (104992./81. + 128./(3.*xm1) - 36608./(81.*x) - 297140.*x/81. - 117716.*x2/81.)*H001 + (186952./27. - 66472.*x/27. + 79480.*x2/27. - 32./xp1)*H0001 + (-1504./9. + 64./(3.*xm1) + 6040.*x/9. - 128.*x2/3. - 64./(3.*xp1))*H00001 + (7232./3. - 12416.*x/3.)*H000001 + (1600. - 832.*x)*H0000m10 + (51248./9. + 3536.*x/3. - 3968.*x2/9.)*H000m10 + (-2432. - 896.*x)*H000m101 + (271888./27. - 1664./(9.*x) - 90736.*x/9. + 20656.*x2/27.)*H00m10 + (-4048./3. + 512./(3.*x) + 16256.*x/3. + 4480.*x2/3.)*H00m101 + (-6560. + 6880.*x/3.)*H00m1001 + (2090296./81. + 32./xm1 - 148160./(81.*x) - 313096.*x/81. - 100720.*x2/81.)*H0m10 + (136288./27. + 12352./(27.*x) - 1347376.*x/27. + 29120.*x2/27.)*H0m101 + (-95168./9. - 640./(9.*x) - 32704.*x/9. + 17536.*x2/9.)*H0m1001 + (640./3. - 640.*x/3.)*H0m10001 + (242680./9. - 128./(81.*x2) - 2604320./(243.*x) + 2898292.*x/81. - 532700.*x2/243. + 880./(3.*xp1))*Hm10 + (222136./27. + 43280./(81.*x) + 208480.*x/27. + 2312.*x2/81.)*Hm101 + (-182632./9. + 34976./(27.*x) - 190312.*x/9. + 11936.*x2/27.)*Hm1001 + (512./3. - 3008./(9.*x) + 512.*x/3. - 3008.*x2/9.)*Hm10001 + (-216388./9. + 404./(3.*xm1) + 157952./(243.*x) - 2907794.*x/81. - 1275386.*x2/243. - 140./xp1)*H00 + (67738./81. + 880./(3.*xm1) - 289712./(243.*x) + 230504.*x/81. - 533734.*x2/243.)*H10 + (-218762./81. + 50920./(81.*x) + 186920.*x/81. - 19078.*x2/81.)*H11 + (-69764./27. - 37888./(81.*x) + 94664.*x/27. - 36812.*x2/81.)*H101 + (237632./9. - 15296./(27.*x) - 241832.*x/9. + 27896.*x2/27.)*H1001 + (464./3. - 4480./(9.*x) - 464.*x/3. + 4480.*x2/9.)*H10001 + (-127156./81. - 832./(9.*x) + 375992.*x/81. - 12560.*x2/27.)*H010 + (-243484./81. - 46448./(81.*x) + 226208.*x/81. - 93032.*x2/81.)*H011 + (-59176./27. + 4192./(27.*x) - 30904.*x/27. - 472.*x2/9.)*H0101 + (33784./3. - 2944./(9.*x) + 28240.*x/3. - 6848.*x2/9. - 128./(3.*xp1))*H01001 + (-2144./3. - 2144.*x/3.)*H010001 + (34528./27. + 2432./(9.*x) - 99416.*x/27. + 40336.*x2/27.)*H0010 + (-37232./9. + 2944./(27.*x) - 27224.*x/3. - 424.*x2/27.)*H0011 + (680./9. - 2048./(9.*x) + 12304.*x/9. + 3008.*x2/9.)*H00101 + (4544. - 13568.*x/3.)*H001001 + (-1648./9. + 7288.*x/9. + 3520.*x2/9.)*H00010 + (-1160./9. + 21824.*x/9. + 4928.*x2/9.)*H00011 + (-3200./3. - 3328.*x/3.)*H000101 + (1328./3. - 9200.*x/3.)*H000010 + (-4544./3. - 5440.*x/3.)*H000011 + (-1216. - 5568.*x)*H000m1m10 + (-672. + 1504.*x)*H000m100 + (2240./3. - 11968.*x/3.)*H00m10m10 + (-4736./3. - 512./(3.*x) + 4176.*x - 5504.*x2/9.)*H00m1m10 + (44672./3. - 3712.*x)*H00m1m101 + (13624./9. + 1024./(3.*x) - 4904.*x/3. + 9344.*x2/9.)*H00m100 + (3008./3. + 704.*x)*H00m1010 + (2240. + 5824.*x/3.)*H00m1011 + (6464./3. - 6464.*x/3.)*H0m100m10 + (-1200. - 5632./(9.*x) + 5664.*x - 2816.*x2/9.)*H0m10m10 + (8896. - 8896.*x)*H0m10m101 + (-275648./27. + 21184./(27.*x) - 115072.*x/27. - 7600.*x2/3.)*H0m1m10 + (184672./9. - 7040./(9.*x) - 928.*x/9. - 45952.*x2/9.)*H0m1m101 + (9280. - 9280.*x)*H0m1m1001 + (100240./9. + 12608./(9.*x) - 219064.*x/9. + 76072.*x2/27.)*H0m100 + (1216./9. - 2816./(9.*x) - 27232.*x/9. - 4736.*x2/9.)*H0m1010 + (10720./9. - 2176./(9.*x) - 41632.*x/9. - 1152.*x2)*H0m1011 + (-64./3. + 64.*x/3.)*H0m10101 + (736./3. - 736.*x/3.)*H0m10010 + (256. - 256.*x)*H0m10011 + (7456./3. - 5440./(9.*x) + 7456.*x/3. - 5440.*x2/9.)*Hm100m10 + (-62080./9. - 1376./x - 57808.*x/9. - 2704.*x2/3.)*Hm10m10 + (9952. - 8576./(3.*x) + 9952.*x - 8576.*x2/3.)*Hm10m101 + (-79072./27. + 484424./(81.*x) - 138664.*x/27. + 305648.*x2/81.)*Hm1m10 + (124736./3. - 73856./(27.*x) + 127808.*x/3. - 46208.*x2/27.)*Hm1m101 + (12320. - 6784./(3.*x) + 12320.*x - 6784.*x2/3.)*Hm1m1001 + (574372./27. + 3244./x + 504220.*x/27. + 5812.*x2/9.)*Hm100 + (17648./9. - 416./(27.*x) + 14960.*x/9. - 8480.*x2/27.)*Hm1010 + (61072./9. + 11456./(27.*x) + 61072.*x/9. + 11456.*x2/27.)*Hm1011 + (-1568./3. - 1408./(9.*x) - 1568.*x/3. - 1408.*x2/9.)*Hm10101 + (-5200./3. - 7616./(9.*x) - 5200.*x/3. - 7616.*x2/9.)*Hm10010 + (-2176. - 2816./(3.*x) - 2176.*x - 2816.*x2/3.)*Hm10011 + (-17132./9. + 40./(3.*xm1) - 612716.*x/81. + 292036.*x2/81. - 40./(3.*xp1))*H000 + (-1216./3. + 3776./(9.*x) + 1216.*x/3. - 3776.*x2/9.)*H100m10 + (131264./9. + 7424./(9.*x) - 126176.*x/9. - 12512.*x2/9.)*H10m10 + (9280./3. + 10624./(9.*x) - 9280.*x/3. - 10624.*x2/9.)*H10m101 + (-26512./9. + 16./xm1 + 24712./(9.*x) + 14336.*x/9. - 12392.*x2/9.)*H100 + (-2648. - 1576./(9.*x) + 12752.*x/3. - 12848.*x2/9.)*H110 + (-26056./27. + 3160./(9.*x) + 47608.*x/27. - 3448.*x2/3.)*H111 + (4552./9. - 896./(9.*x) - 2512.*x/9. - 1144.*x2/9.)*H1101 + (7456./3. + 6784./(9.*x) - 7456.*x/3. - 6784.*x2/9.)*H11001 + (-264. + 544./(27.*x) + 56.*x + 5072.*x2/27.)*H1010 + (48. - 704./(9.*x) - 40.*x/3. + 392.*x2/9.)*H1011 + (-64. - 256./(3.*x) + 64.*x + 256.*x2/3.)*H10101 + (1184. - 256./(3.*x) - 1184.*x + 256.*x2/3.)*H10010 + (10336./3. + 4480./(9.*x) - 10336.*x/3. - 4480.*x2/9.)*H10011 + (1408./3. + 1408.*x/3.)*H0100m10 + (66976./9. - 1280./(9.*x) + 53056.*x/9. - 4480.*x2/3.)*H010m10 + (10112./3. + 10112.*x/3.)*H010m101 + (60184./27. + 14912./(27.*x) + 628648.*x/27. + 48.*x2 + 32./xp1)*H0100 + (-14488./9. + 6560./(27.*x) - 11696.*x/9. + 18928.*x2/27.)*H0110 + (1264./9. + 5440./(27.*x) - 7312.*x/9. + 7744.*x2/27.)*H0111 + (344. - 1280./(9.*x) + 2176.*x/3. + 448.*x2/3.)*H01101 + (7232./3. + 7232.*x/3.)*H011001 + (1744./9. - 2432./(9.*x) + 4480.*x/9. + 1664.*x2/9.)*H01010 + (856./9. - 256./(9.*x) + 2080.*x/9. + 64.*x2)*H01011 + (-128. - 128.*x)*H010101 + (448. + 448.*x)*H010010 + (6848./3. + 6848.*x/3.)*H010011 + (13696./3. - 2432.*x/3.)*H0010m10 + (18880./9. - 64./(3.*xm1) - 2560./(9.*x) - 7024.*x/9. + 1600.*x2/9. + 64./(3.*xp1))*H00100 + (608./3. - 2048./(9.*x) + 13360.*x/9. + 1024.*x2/3.)*H00110 + (2752./9. - 1664./(9.*x) + 8128.*x/9. + 256.*x2/3.)*H00111 + (-128. - 256.*x)*H001101 + (-544. - 672.*x)*H001010 + (-160./3. - 160.*x/3.)*H001011 + (2560./3. - 11200.*x/3.)*H000100 + (-768. - 1408.*x)*H000110 + (-64./3. - 512.*x)*H000111 + (-11584./3. + 11840.*x/3.)*H00m1m1m10 + (7008. - 23584.*x/3.)*H00m1m100 + (-3712./3. + 2560.*x)*H00m1000 + (-1728. + 1728.*x)*H0m10m1m10 + (6976. - 6976.*x)*H0m10m100 + (-4736./3. + 4736.*x/3.)*H0m1m10m10 + (19280./9. + 1664./(3.*x) - 58208.*x/9. + 1280.*x2/3.)*H0m1m1m10 + (-48640./3. + 48640.*x/3.)*H0m1m1m101 + (8920. - 1408./x + 23968.*x/3. - 8512.*x2/3.)*H0m1m100 + (384. - 384.*x)*H0m1m1010 + (-896./3. + 896.*x/3.)*H0m1m1011 + (-6400./3. - 128./x - 17248.*x/3. + 4160.*x2/9.)*H0m1000 + (-9856./3. + 9856.*x/3.)*H0m10100 + (704./3. - 704.*x/3.)*H0m10110 + (640./3. - 640.*x/3.)*H0m10111 + (-2144. + 1408./(3.*x) - 2144.*x + 1408.*x2/3.)*Hm10m1m10 + (8160. - 6272./(3.*x) + 8160.*x - 6272.*x2/3.)*Hm10m100 + (-6208./3. + 3328./(9.*x) - 6208.*x/3. + 3328.*x2/9.)*Hm1m10m10 + (48032./9. - 4672./(3.*x) + 48176.*x/9. - 4624.*x2/3.)*Hm1m1m10 + (-51968./3. + 49664./(9.*x) - 51968.*x/3. + 49664.*x2/9.)*Hm1m1m101 + (87248./9. - 136864./(27.*x) + 98168.*x/9. - 104104.*x2/27.)*Hm1m100 + (2368. + 1792./(3.*x) + 2368.*x + 1792.*x2/3.)*Hm1m1010 + (7232./3. + 9472./(9.*x) + 7232.*x/3. + 9472.*x2/9.)*Hm1m1011 + (-11024./9. + 34592./(27.*x) - 17840.*x/9. + 14144.*x2/27.)*Hm1000 + (-17600./3. + 3392./(9.*x) - 17600.*x/3. + 3392.*x2/9.)*Hm10100 + (-1184./3. - 2944./(9.*x) - 1184.*x/3. - 2944.*x2/9.)*Hm10110 + (320./3. - 1280./(9.*x) + 320.*x/3. - 1280.*x2/9.)*Hm10111 + (-56936./9. + 162584.*x/27. + 49984.*x2/27.)*H0000 + (8960./3. + 10496./(9.*x) - 8960.*x/3. - 10496.*x2/9.)*H10m1m10 + (288. + 320./x - 288.*x - 320.*x2)*H10m100 + (1952./9. - 63520./(27.*x) - 5888.*x/9. + 75328.*x2/27.)*H1000 + (1664. + 3968./(3.*x) - 1664.*x - 3968.*x2/3.)*H110m10 + (-244496./9. + 52064./(27.*x) + 244736.*x/9. - 52784.*x2/27.)*H1100 + (6680./9. + 320./(9.*x) - 3272.*x/9. - 3728.*x2/9.)*H1110 + (4816./9. + 5824./(27.*x) - 976.*x/9. - 17344.*x2/27.)*H1111 + (-544./3. - 2176./(9.*x) + 544.*x/3. + 2176.*x2/9.)*H11101 + (-736./3. - 2944./(9.*x) + 736.*x/3. + 2944.*x2/9.)*H11010 + (-352./3. - 1408./(9.*x) + 352.*x/3. + 1408.*x2/9.)*H11011 + (-10496./3. - 8576./(9.*x) + 10496.*x/3. + 8576.*x2/9.)*H10100 + (-608./3. - 2432./(9.*x) + 608.*x/3. + 2432.*x2/9.)*H10110 + (-224./3. - 896./(9.*x) + 224.*x/3. + 896.*x2/9.)*H10111 + (8704./3. + 8704.*x/3.)*H010m1m10 + (704. + 704.*x)*H010m100 + (-18200./9. - 2176./(3.*x) + 22792.*x/9. + 3008.*x2/3.)*H01000 + (2816. + 2816.*x)*H0110m10 + (-29696./3. - 1408./(9.*x) - 7984.*x/3. + 17536.*x2/9. + 128./(3.*xp1))*H01100 + (5872./9. - 2048./(9.*x) + 10816.*x/9. + 256.*x2)*H01110 + (3872./9. - 1280./(9.*x) + 7712.*x/9. + 1280.*x2/9.)*H01111 + (-1088./3. - 1088.*x/3.)*H011101 + (-1472./3. - 1472.*x/3.)*H011010 + (-704./3. - 704.*x/3.)*H011011 + (-9088./3. - 9088.*x/3.)*H010100 + (-1216./3. - 1216.*x/3.)*H010110 + (-448./3. - 448.*x/3.)*H010111 + (-6608./3. - 12592.*x/3.)*H001000 + (-8480. + 3040.*x/3.)*H001100 + (-736./3. - 1120.*x/3.)*H001110 + (-640./3. - 640.*x/3.)*H001111 + (-2176./3. + 2176.*x/3.)*H0m1m1m1m10 + (-35648./3. + 35648.*x/3.)*H0m1m1m100 + (13184./3. - 13184.*x/3.)*H0m1m1000 + (-3904./3. + 3904.*x/3.)*H0m10000 + (-1088./3. + 4352./(9.*x) - 1088.*x/3. + 4352.*x2/9.)*Hm1m1m1m10 + (-39328./3. + 35200./(9.*x) - 39328.*x/3. + 35200.*x2/9.)*Hm1m1m100 + (19840./3. - 5824./(9.*x) + 19840.*x/3. - 5824.*x2/9.)*Hm1m1000 + (-7136./3. - 640./(9.*x) - 7136.*x/3. - 640.*x2/9.)*Hm10000 + (-1856./3. - 43616.*x/9.)*H00000 + (-1856. - 2816./(3.*x) + 1856.*x + 2816.*x2/3.)*H10000 + (-3776. - 4160./(3.*x) + 3776.*x + 4160.*x2/3.)*H11000 + (-18688./3. - 14848./(9.*x) + 18688.*x/3. + 14848.*x2/9.)*H11100 + (-224. - 896./(3.*x) + 224.*x + 896.*x2/3.)*H11110 + (-2304. - 2304.*x)*H010000 + (-3840. - 3840.*x)*H011000 + (-15872./3. - 15872.*x/3.)*H011100 + (-448. - 448.*x)*H011110 + (-1920. - 4608.*x)*H000000 + (312568./81. - 32./(3.*xm1) - 233216./(27.*x) + 1833808.*x/81. - 122732.*x2/81. + (35936./3. - 5728.*x)*H00m1 + (13720. - 6784./(9.*x) + 5456.*x - 10304.*x2/3.)*H0m1 + (75392./3. - 41248./(27.*x) + 77480.*x/3. - 22456.*x2/27.)*Hm1 + (-193856./27. - 7744./(9.*x) - 1765432.*x/27. - 23752.*x2/27. - 32./xp1)*H0 + (31976. - 3184./(9.*x) - 30776.*x - 7616.*x2/9.)*H1 + (120976./9. - 256./xm1 + 896./(3.*x) + 11824.*x/9. - 35584.*x2/9. - 128./(3.*xp1))*H01 + (40640./3. + 6976.*x/3.)*H001 + (-11712. + 11712.*x)*H0m1m1 + (28480./3. - 28480.*x/3.)*H0m10 + (-14048. + 10240./(3.*x) - 14048.*x + 10240.*x2/3.)*Hm1m1 + (39776./3. - 19136./(9.*x) + 39008.*x/3. - 19136.*x2/9. - 256./xp1)*Hm10 + (-944./9. - 320./(3.*xm1) + 512./(3.*x) + 54272.*x/9. - 640.*x2/3. + 320./(3.*xp1))*H00 + (5408. - 256./xm1 + 7232./(3.*x) - 5664.*x - 7232.*x2/3.)*H10 + (32480./3. + 28352./(9.*x) - 32480.*x/3. - 28352.*x2/9.)*H11 + (6336. + 6336.*x)*H010 + (29632./3. + 29632.*x/3.)*H011 + (-6272./3. + 12416.*x/3.)*H000)*zeta3 + (-3352./3. - 14984.*x/3.)*zeta32 + zeta2*(-864128./81. - 2364848./(243.*x) + 2321186.*x/81. - 92714.*x2/81. + 400./(3.*xp1) + (1824. - 1888.*x)*H000m1 + (560. - 256./x - 9992.*x/3. - 16192.*x2/9.)*H00m1 + (-274112./27. - 1760./(27.*x) + 1289840.*x/27. - 63320.*x2/27.)*H0m1 + (-87224./9. + 198932./(81.*x) - 30868.*x/3. + 150512.*x2/81.)*Hm1 + (-104992./81. - 80./(3.*xm1) - 37184./(27.*x) - 15956.*x/81. + 117716.*x2/81. + 16./xp1)*H0 + (10076./9. - 68108./(27.*x) - 8444.*x/9. + 63212.*x2/27.)*H1 + (-26216./9. - 4928./(9.*x) + 29480.*x/9. - 10928.*x2/9.)*H01 + (-7784./9. + 2816./(9.*x) - 31096.*x/9. - 640.*x2)*H001 + (1376./3. + 11680.*x/3.)*H0001 + (-50464./3. + 17056.*x/3.)*H00m1m1 + (9216. - 11648.*x/3.)*H00m10 + (-9760. + 9760.*x)*H0m10m1 + (-19448. + 9536./(9.*x) - 9392.*x/3. + 47872.*x2/9.)*H0m1m1 + (123256./9. - 512./(3.*x) + 31664.*x/9. - 25664.*x2/9.)*H0m10 + (-4288./3. + 4288.*x/3.)*H0m101 + (-11024. + 9280./(3.*x) - 11024.*x + 9280.*x2/3.)*Hm10m1 + (-350192./9. + 52832./(27.*x) - 359336.*x/9. + 25400.*x2/27.)*Hm1m1 + (24136. - 64688./(27.*x) + 24944.*x - 42872.*x2/27.)*Hm10 + (-2912./3. + 6656./(9.*x) - 2912.*x/3. + 6656.*x2/9.)*Hm101 + (-186952./27. - 1664./(9.*x) - 205736.*x/27. - 79480.*x2/27. + 32./xp1)*H00 + (-1600. - 1792./(3.*x) + 1600.*x + 1792.*x2/3.)*H10m1 + (-22560. + 45008./(27.*x) + 23072.*x - 58832.*x2/27.)*H10 + (-28568./9. - 6112./(9.*x) + 26600.*x/9. + 8080.*x2/9.)*H11 + (1136. + 320./x - 1136.*x - 320.*x2)*H101 + (-1920. - 1920.*x)*H010m1 + (-73264./9. + 5120./(9.*x) - 83680.*x/9. - 1280.*x2/9. + 128./(3.*xp1))*H010 + (-12736./9. + 3776./(9.*x) - 35632.*x/9. - 1088.*x2/3.)*H011 + (992. + 992.*x)*H0101 + (-1888. + 6112.*x)*H0010 + (6176./3. + 6688.*x/3.)*H0011 + (47552./3. - 47552.*x/3.)*H0m1m1m1 + (-34432./3. + 34432.*x/3.)*H0m1m10 + (3296./3. - 3296.*x/3.)*H0m100 + (51424./3. - 47488./(9.*x) + 51424.*x/3. - 47488.*x2/9.)*Hm1m1m1 + (-42560./3. + 27968./(9.*x) - 42560.*x/3. + 27968.*x2/9.)*Hm1m10 + (2608./3. - 1600./(9.*x) + 2608.*x/3. - 1600.*x2/9.)*Hm100 + (1504./9. - 64./(3.*xm1) + 4568.*x/9. + 128.*x2/3. + 64./(3.*xp1))*H000 + (2656./3. + 9088./(9.*x) - 2656.*x/3. - 9088.*x2/9.)*H100 + (-1856./3. + 832./(9.*x) + 1856.*x/3. - 832.*x2/9.)*H110 + (6080./3. + 6080.*x/3.)*H0100 + (-640./3. - 640.*x/3.)*H0110 + (-7232./3. + 9920.*x/3.)*H0000 + (36368./9. - 128./(3.*x) - 58048.*x/9. - 1792.*x2/3. - 128./xp1 + (1504./3. - 14272.*x/3.)*H0)*zeta3) + (51818./27. - 34744./(9.*x) - 1570784.*x/27. + 40364.*x2/27. - 64./xp1 + (7384. - 7384.*x)*H0m1 + (8060. - 8128./(3.*x) + 8060.*x - 8128.*x2/3.)*Hm1 + (39484./9. + 128./(3.*xm1) - 2624./(9.*x) + 108580.*x/9. + 1184.*x2/9. - 128./(3.*xp1))*H0 + (22232./3. + 14480./(9.*x) - 22232.*x/3. - 14480.*x2/9.)*H1 + (18448./3. + 18448.*x/3.)*H01 + (-2944./3. - 18032.*x/3.)*H00)*zeta4 + (-18584./3. + 320./(3.*xm1) - 8512./(9.*x) + 50044.*x/9. - 1600.*x2/9. + 320./(3.*xp1) + (-4336. + 13840.*x)*H0)*zeta5 + (-2988. - 28.*x)*zeta6)
           + CA * CF * CF * _nf * (-530857./486. - 663692./(243.*x) + 853897.*x/54. - 2928860.*x2/243. + (-136007./81. - 13528./(81.*x) + 186721.*x/27. + 1513400.*x2/243.)*H0 + (-225578./81. - 347642./(243.*x) + 120832.*x/27. - 63112.*x2/243.)*H1 + (-360568./81. - 103112./(243.*x) + 5236.*x/27. - 315112.*x2/243.)*H01 + (-95996./81. + 551872.*x/81. + 149888.*x2/81.)*H001 + (-12176./27. + 68680.*x/27. + 5200.*x2/9.)*H0001 + (8960./9. - 12304.*x/9. + 2176.*x2/9.)*H00001 + (480. - 4064.*x/3.)*H000001 + (-3328. - 128.*x)*H0000m10 + (-6048. - 2240.*x/3. + 6400.*x2/9.)*H000m10 + (3072. + 768.*x)*H000m101 + (-147248./9. + 80224.*x/9. - 2848.*x2/9.)*H00m10 + (5440./3. - 6528.*x - 12416.*x2/9.)*H00m101 + (7328. - 5344.*x/3.)*H00m1001 + (-238784./9. + 64./x + 15520.*x/3. + 102160.*x2/27.)*H0m10 + (-34064./9. + 128./x + 403184.*x/9. - 5120.*x2/3.)*H0m101 + (29056./3. - 512./(3.*x) - 3776.*x/3. - 7168.*x2/3.)*H0m1001 + (-1600./3. + 1600.*x/3.)*H0m10001 + (-1226060./27. + 448./(81.*x2) + 11416./(27.*x) - 3792908.*x/81. - 8992.*x2/9.)*Hm10 + (-75616./9. + 4688./(9.*x) - 82784.*x/9. - 2480.*x2/9.)*Hm101 + (63304./3. - 3136./(3.*x) + 61768.*x/3. - 4672.*x2/3.)*Hm1001 + (-9632./3. - 6016./(9.*x) - 9632.*x/3. - 6016.*x2/9.)*Hm10001 + (22708./27. + 3894884.*x/81. - 294784.*x2/243.)*H00 + (-109816./81. + 2024./(81.*x) + 143008.*x/81. - 35216.*x2/81.)*H10 + (-88412./81. + 1132./(81.*x) + 138776.*x/81. - 51496.*x2/81.)*H11 + (9544./9. - 8944./(81.*x) - 7912.*x/9. - 5744.*x2/81.)*H101 + (-263696./9. + 20336./(27.*x) + 265904.*x/9. - 26960.*x2/27.)*H1001 + (-944./3. + 1600./(9.*x) + 944.*x/3. - 1600.*x2/9.)*H10001 + (64864./81. + 5552./(81.*x) - 205904.*x/81. + 232928.*x2/81.)*H010 + (72724./81. + 24944./(81.*x) - 122000.*x/81. + 139600.*x2/81.)*H011 + (4000./27. - 6080./(27.*x) + 36400.*x/27. + 2128.*x2/3.)*H0101 + (-108784./9. - 512./(9.*x) - 80416.*x/9. + 3392.*x2/3.)*H01001 + (416./3. + 416.*x/3.)*H010001 + (2632./27. + 23104.*x/27. + 9440.*x2/27.)*H0010 + (4120./9. + 16024.*x/3. - 1424.*x2/9.)*H0011 + (-5936./9. - 9680.*x/9. - 64.*x2/9.)*H00101 + (-18464./3. + 3616.*x)*H001001 + (3824./9. - 15328.*x/9. + 1600.*x2/9.)*H00010 + (-80./9. - 4496.*x/9. + 320.*x2)*H00011 + (-384. - 1024.*x/3.)*H000101 + (-320. - 3008.*x/3.)*H000010 + (-992. - 2080.*x/3.)*H000011 + (-1024. + 3072.*x)*H000m1m10 + (1024./3. - 1408.*x)*H000m100 + (-768. + 6272.*x/3.)*H00m10m10 + (5024./3. - 11264.*x/3. + 2048.*x2/3.)*H00m1m10 + (-38528./3. + 2176.*x)*H00m1m101 + (-6736./3. - 1088.*x - 5056.*x2/9.)*H00m100 + (448./3. - 576.*x)*H00m1010 + (-1216. - 2752.*x/3.)*H00m1011 + (-4928./3. + 4928.*x/3.)*H0m100m10 + (4288./3. + 1024./(3.*x) - 9760.*x/3. - 128.*x2/9.)*H0m10m10 + (-7104. + 7104.*x)*H0m10m101 + (66496./9. - 4480./(9.*x) - 592.*x/3. + 24544.*x2/27.)*H0m1m10 + (-16640. + 1024./(3.*x) + 2752.*x + 38144.*x2/9.)*H0m1m101 + (-7488. + 7488.*x)*H0m1m1001 + (-126616./9. + 2816./(9.*x) + 81616.*x/3. - 24688.*x2/9.)*H0m100 + (704. + 128.*x + 256.*x2/3.)*H0m1010 + (-2432./3. + 5056.*x/3. + 4864.*x2/9.)*H0m1011 + (64./3. - 64.*x/3.)*H0m10101 + (800./3. - 800.*x/3.)*H0m10010 + (-256. + 256.*x)*H0m10011 + (-5536./3. + 3712./(9.*x) - 5536.*x/3. + 3712.*x2/9.)*Hm100m10 + (36800./9. + 6304./(27.*x) + 37760.*x/9. + 9184.*x2/27.)*Hm10m10 + (-7136. + 7552./(3.*x) - 7136.*x + 7552.*x2/3.)*Hm10m101 + (183328./27. - 86176./(27.*x) + 168496.*x/27. - 101008.*x2/27.)*Hm1m10 + (-339712./9. + 3712./(3.*x) - 336640.*x/9. + 4736.*x2/3.)*Hm1m101 + (-8096. + 2432./x - 8096.*x + 2432.*x2)*Hm1m1001 + (-66640./3. + 46616./(27.*x) - 66376.*x/3. + 48992.*x2/27.)*Hm100 + (1072./3. - 3136./(9.*x) + 176.*x/3. - 5824.*x2/9.)*Hm1010 + (-33200./9. - 3328./(9.*x) - 33200.*x/9. - 3328.*x2/9.)*Hm1011 + (32./3. - 128./(9.*x) + 32.*x/3. - 128.*x2/9.)*Hm10101 + (1552./3. - 64./(9.*x) + 1552.*x/3. - 64.*x2/9.)*Hm10010 + (384. + 1024./(3.*x) + 384.*x + 1024.*x2/3.)*Hm10011 + (35804./27. + 173092.*x/27. + 69296.*x2/27.)*H000 + (-3392./3. - 4352./(9.*x) + 3392.*x/3. + 4352.*x2/9.)*H100m10 + (-89888./9. - 38656./(27.*x) + 84512.*x/9. + 54784.*x2/27.)*H10m10 + (-10432./3. - 9472./(9.*x) + 10432.*x/3. + 9472.*x2/9.)*H10m101 + (12560./27. - 138440./(81.*x) - 28712.*x/27. + 186896.*x2/81.)*H100 + (35272./27. - 2368./(3.*x) - 52552.*x/27. + 4288.*x2/3.)*H110 + (17908./27. - 48464./(81.*x) - 33460.*x/27. + 95120.*x2/81.)*H111 + (-5656./9. - 208./(27.*x) + 1432.*x/9. + 12880.*x2/27.)*H1101 + (-3552. - 1152./x + 3552.*x + 1152.*x2)*H11001 + (-6824./9. - 2560./(27.*x) + 2120.*x/9. + 16672.*x2/27.)*H1010 + (-80. + 80./(9.*x) + 16.*x + 496.*x2/9.)*H1011 + (-64. - 256./(3.*x) + 64.*x + 256.*x2/3.)*H10101 + (-2848./3. - 1408./(9.*x) + 2848.*x/3. + 1408.*x2/9.)*H10010 + (-7168./3. - 4096./(9.*x) + 7168.*x/3. + 4096.*x2/9.)*H10011 + (-3712./3. - 3712.*x/3.)*H0100m10 + (-17920./3. - 9664.*x/3. + 2816.*x2/3.)*H010m10 + (-10112./3. - 10112.*x/3.)*H010m101 + (-63992./27. - 11008./(27.*x) - 764336.*x/27. + 15296.*x2/9.)*H0100 + (-26008./27. - 9536./(27.*x) + 33032.*x/27. + 5920.*x2/27.)*H0110 + (-5168./9. - 9728./(27.*x) + 9904.*x/9. + 13888.*x2/27.)*H0111 + (-3152./9. + 128./(9.*x) - 7040.*x/9. - 1088.*x2/9.)*H01101 + (-3520. - 3520.*x)*H011001 + (-4768./9. - 128./x - 6784.*x/9. - 512.*x2/9.)*H01010 + (112./9. - 896./(9.*x) - 512.*x/9. + 64.*x2/9.)*H01011 + (-128. - 128.*x)*H010101 + (-1856./3. - 1856.*x/3.)*H010010 + (-5120./3. - 5120.*x/3.)*H010011 + (-3328. - 256.*x)*H0010m10 + (-24448./9. - 3424.*x/9. + 128.*x2/9.)*H00100 + (-6944./9. - 15344.*x/9. + 128.*x2/9.)*H00110 + (-4544./9. - 9632.*x/9.)*H00111 + (-64. + 64.*x)*H001101 + (-416. - 288.*x)*H001010 + (-160./3. - 160.*x/3.)*H001011 + (-3488./3. + 1760.*x/3.)*H000100 + (-832. - 192.*x)*H000110 + (-352. + 416.*x/3.)*H000111 + (5440./3. - 5696.*x/3.)*H00m1m1m10 + (-21152./3. + 4320.*x)*H00m1m100 + (8032./3. - 2656.*x)*H00m1000 + (1600./3. - 1600.*x/3.)*H0m10m1m10 + (-14656./3. + 14656.*x/3.)*H0m10m100 + (1408./3. - 1408.*x/3.)*H0m1m10m10 + (-2400. - 1024./(3.*x) + 12416.*x/3. + 896.*x2/9.)*H0m1m1m10 + (37888./3. - 37888.*x/3.)*H0m1m1m101 + (-18640./3. + 2048./(3.*x) - 11296.*x/3. + 20800.*x2/9.)*H0m1m100 + (-384. + 384.*x)*H0m1m1010 + (896./3. - 896.*x/3.)*H0m1m1011 + (8176./3. - 1024./(3.*x) + 1520.*x - 2176.*x2/3.)*H0m1000 + (4160. - 4160.*x)*H0m10100 + (-704./3. + 704.*x/3.)*H0m10110 + (-640./3. + 640.*x/3.)*H0m10111 + (2336./3. - 128./(9.*x) + 2336.*x/3. - 128.*x2/9.)*Hm10m1m10 + (-15008./3. + 14720./(9.*x) - 15008.*x/3. + 14720.*x2/9.)*Hm10m100 + (2240./3. + 256./(9.*x) + 2240.*x/3. + 256.*x2/9.)*Hm1m10m10 + (-41312./9. + 30752./(27.*x) - 41696.*x/9. + 29600.*x2/27.)*Hm1m1m10 + (38912./3. - 38912./(9.*x) + 38912.*x/3. - 38912.*x2/9.)*Hm1m1m101 + (-113936./9. + 14128./(9.*x) - 112976.*x/9. + 15088.*x2/9.)*Hm1m100 + (-960. - 256./(3.*x) - 960.*x - 256.*x2/3.)*Hm1m1010 + (-2624./3. - 4864./(9.*x) - 2624.*x/3. - 4864.*x2/9.)*Hm1m1011 + (8464./3. - 15584./(9.*x) + 2192.*x - 21248.*x2/9.)*Hm1000 + (6816. - 640./x + 6816.*x - 640.*x2)*Hm10100 + (-352./3. + 1408./(9.*x) - 352.*x/3. + 1408.*x2/9.)*Hm10110 + (-320./3. + 1280./(9.*x) - 320.*x/3. + 1280.*x2/9.)*Hm10111 + (20840./9. - 39568.*x/3. + 11200.*x2/9.)*H0000 + (-4352./3. - 8192./(9.*x) + 4352.*x/3. + 8192.*x2/9.)*H10m1m10 + (-4000./3. - 4480./(9.*x) + 4000.*x/3. + 4480.*x2/9.)*H10m100 + (-16016./9. + 1312./x + 13232.*x/9. - 3008.*x2/3.)*H1000 + (-9088./3. - 8704./(9.*x) + 9088.*x/3. + 8704.*x2/9.)*H110m10 + (264992./9. - 13760./(9.*x) - 271520.*x/9. + 20288.*x2/9.)*H1100 + (-984. - 1952./(9.*x) + 712.*x/3. + 8672.*x2/9.)*H1110 + (-9136./9. - 9664./(27.*x) + 1456.*x/9. + 32704.*x2/27.)*H1111 + (64. + 256./(3.*x) - 64.*x - 256.*x2/3.)*H11101 + (-64./3. - 256./(9.*x) + 64.*x/3. + 256.*x2/9.)*H11011 + (3040. + 640./x - 3040.*x - 640.*x2)*H10100 + (64./3. + 256./(9.*x) - 64.*x/3. - 256.*x2/9.)*H10110 + (-128. - 512./(3.*x) + 128.*x + 512.*x2/3.)*H10111 + (-5632./3. - 5632.*x/3.)*H010m1m10 + (-4160./3. - 4160.*x/3.)*H010m100 + (2512./9. + 512./(3.*x) - 31568.*x/9. - 896.*x2/3.)*H01000 + (-8960./3. - 8960.*x/3.)*H0110m10 + (99424./9. - 1280./(9.*x) + 37504.*x/9. - 5888.*x2/3.)*H01100 + (-2816./3. + 896./(9.*x) - 1632.*x - 3200.*x2/9.)*H01110 + (-7712./9. + 1280./(9.*x) - 13472.*x/9. - 1280.*x2/9.)*H01111 + (128. + 128.*x)*H011101 + (-128./3. - 128.*x/3.)*H011011 + (2496. + 2496.*x)*H010100 + (128./3. + 128.*x/3.)*H010110 + (-256. - 256.*x)*H010111 + (2144./3. + 6112.*x/3.)*H001000 + (23552./3. - 7040.*x/3.)*H001100 + (32. + 160.*x)*H001110 + (2432./3. - 2432.*x/3.)*H0m1m1m1m10 + (23744./3. - 23744.*x/3.)*H0m1m1m100 + (-3456. + 3456.*x)*H0m1m1000 + (2496. - 2496.*x)*H0m10000 + (1216./3. - 4864./(9.*x) + 1216.*x/3. - 4864.*x2/9.)*Hm1m1m1m10 + (24928./3. - 22912./(9.*x) + 24928.*x/3. - 22912.*x2/9.)*Hm1m1m100 + (-3904. + 2816./(3.*x) - 3904.*x + 2816.*x2/3.)*Hm1m1000 + (2272. - 2944./(3.*x) + 2272.*x - 2944.*x2/3.)*Hm10000 + (-256./3. - 5872.*x/3.)*H00000 + (5600./3. + 3968./(9.*x) - 5600.*x/3. - 3968.*x2/9.)*H10000 + (9472./3. + 4864./(9.*x) - 9472.*x/3. - 4864.*x2/9.)*H11000 + (6048. + 5248./(3.*x) - 6048.*x - 5248.*x2/3.)*H11100 + (192. + 256./x - 192.*x - 256.*x2)*H11110 + (5056./3. + 5056.*x/3.)*H010000 + (7424./3. + 7424.*x/3.)*H011000 + (5440. + 5440.*x)*H011100 + (384. + 384.*x)*H011110 + (640. - 2944.*x/3.)*H000000 + (-20216./9. + 224000./(81.*x) - 532456.*x/27. + 423784.*x2/81. + (-29792./3. + 3040.*x)*H00m1 + (-32288./3. + 1280./(3.*x) - 1024.*x + 8704.*x2/3.)*H0m1 + (-216784./9. + 14096./(27.*x) - 214864.*x/9. + 19856.*x2/27.)*Hm1 + (3856./27. + 3200./(9.*x) + 1926112.*x/27. - 39440.*x2/27.)*H0 + (-310376./9. - 3712./(9.*x) + 292904.*x/9. + 21184.*x2/9.)*H1 + (-139328./9. + 640./(9.*x) - 35696.*x/9. + 25280.*x2/9.)*H01 + (-37504./3. - 1024.*x)*H001 + (26944./3. - 26944.*x/3.)*H0m1m1 + (-9728. + 9728.*x)*H0m10 + (29984./3. - 24704./(9.*x) + 29984.*x/3. - 24704.*x2/9.)*Hm1m1 + (-12480. + 2560./x - 12480.*x + 2560.*x2)*Hm10 + (-2240./9. - 57536.*x/9. + 832.*x2/9.)*H00 + (-7264. - 6016./(3.*x) + 7264.*x + 6016.*x2/3.)*H10 + (-32960./3. - 24320./(9.*x) + 32960.*x/3. + 24320.*x2/9.)*H11 + (-6720. - 6720.*x)*H010 + (-28288./3. - 28288.*x/3.)*H011 + (-768. - 5824.*x/3.)*H000)*zeta3 + (-1360./3. + 4912.*x)*zeta32 + zeta2*(360568./81. + 205856./(243.*x) - 3808616.*x/81. + 315112.*x2/243. + (-3584. + 768.*x)*H000m1 + (-976. + 13952.*x/3. + 15488.*x2/9.)*H00m1 + (67312./9. - 3392./(9.*x) - 404072.*x/9. + 58352.*x2/27.)*H0m1 + (318512./27. - 57152./(27.*x) + 332600.*x/27. - 43064.*x2/27.)*Hm1 + (95996./81. + 64./x - 132832.*x/81. - 149888.*x2/81.)*H0 + (63032./27. + 138208./(81.*x) - 60512.*x/27. - 145768.*x2/81.)*H1 + (95744./27. + 12800./(27.*x) - 33736.*x/27. - 6880.*x2/27.)*H01 + (13472./9. + 26576.*x/9. + 3136.*x2/9.)*H001 + (-128. - 3584.*x/3.)*H0001 + (41248./3. - 9376.*x/3.)*H00m1m1 + (-9376. + 8864.*x/3.)*H00m10 + (22112./3. - 22112.*x/3.)*H0m10m1 + (15440. - 512./x - 2048.*x/3. - 37696.*x2/9.)*H0m1m1 + (-35872./3. + 1024./(3.*x) + 3728.*x/3. + 25664.*x2/9.)*H0m10 + (2752./3. - 2752.*x/3.)*H0m101 + (22576./3. - 22720./(9.*x) + 22576.*x/3. - 22720.*x2/9.)*Hm10m1 + (106352./3. - 18032./(27.*x) + 35088.*x - 27824.*x2/27.)*Hm1m1 + (-72152./3. + 50704./(27.*x) - 69560.*x/3. + 74032.*x2/27.)*Hm10 + (2144./3. - 3968./(9.*x) + 2144.*x/3. - 3968.*x2/9.)*Hm101 + (12176./27. + 171992.*x/27. - 5200.*x2/9.)*H00 + (2752. + 1792./(3.*x) - 2752.*x - 1792.*x2/3.)*H10m1 + (237152./9. - 14272./(9.*x) - 242528.*x/9. + 19648.*x2/9.)*H10 + (26312./9. + 15584./(27.*x) - 22280.*x/9. - 27680.*x2/27.)*H11 + (-976./3. + 704./(9.*x) + 976.*x/3. - 704.*x2/9.)*H101 + (2432. + 2432.*x)*H010m1 + (88336./9. - 1024./(9.*x) + 80560.*x/9. - 6016.*x2/9.)*H010 + (13952./9. - 1664./(9.*x) + 25664.*x/9. + 640.*x2/9.)*H011 + (-416./3. - 416.*x/3.)*H0101 + (12320./3. - 14368.*x/3.)*H0010 + (-2528./3. - 3040.*x/3.)*H0011 + (-12224. + 12224.*x)*H0m1m1m1 + (9216. - 9216.*x)*H0m1m10 + (-2720./3. + 2720.*x/3.)*H0m100 + (-12768. + 12160./(3.*x) - 12768.*x + 12160.*x2/3.)*Hm1m1m1 + (9984. - 8704./(3.*x) + 9984.*x - 8704.*x2/3.)*Hm1m10 + (5168./3. + 10048./(9.*x) + 5168.*x/3. + 10048.*x2/9.)*Hm100 + (-8960./9. + 5584.*x/9. - 2176.*x2/9.)*H000 + (-3520./3. - 5632./(9.*x) + 3520.*x/3. + 5632.*x2/9.)*H100 + (1664. + 2048./(3.*x) - 1664.*x - 2048.*x2/3.)*H110 + (416./3. + 1664./(9.*x) - 416.*x/3. - 1664.*x2/9.)*H111 + (-4736./3. - 4736.*x/3.)*H0100 + (1792. + 1792.*x)*H0110 + (832./3. + 832.*x/3.)*H0111 + (-480. + 3680.*x/3.)*H0000 + (-17632./9. + 1408./(9.*x) + 60320.*x/9. + 11008.*x2/9. + (-5312./3. + 6656.*x/3.)*H0)*zeta3) + (-343196./27. - 1592./(3.*x) + 1397404.*x/27. + 56.*x2/3. + (-9048. + 9048.*x)*H0m1 + (-13772. + 5104./(3.*x) - 13772.*x + 5104.*x2/3.)*Hm1 + (-29944./9. - 384./x - 53596.*x/9. + 10000.*x2/9.)*H0 + (-9560. - 2016./x + 9560.*x + 2016.*x2)*H1 + (-7664. - 7664.*x)*H01 + (-3736. + 904.*x)*H00)*zeta4 + (66016./9. - 18880./(9.*x) + 127192.*x/9. + 1184.*x2/3. + (2864./3. - 62192.*x/3.)*H0)*zeta5 + (14858./3. - 4334.*x/3.)*zeta6)
           + CF * CF * CF * _nf * (-97925./54. + 15712./(27.*x) + 28871.*x/18. - 3352.*x2/9. + (-7249./9. + 128./(27.*x) - 95375.*x/27. + 6064.*x2/3.)*H0 + (36394./9. - 1192./(27.*x) - 162566.*x/27. + 6064.*x2/3.)*H1 + (58892./27. + 18608.*x/27. + 4384.*x2/9.)*H01 + (10660./27. - 276232.*x/27. + 7120.*x2/9.)*H001 + (-664./3. - 13952.*x/3. + 28192.*x2/27.)*H0001 + (-432. - 3152.*x/3. + 1280.*x2/9.)*H00001 + (-1184./3. - 1184.*x/3.)*H000001 + 1280.*H0000m10 + (2816. + 256.*x/3. - 2048.*x2/3.)*H000m10 + (128. - 128.*x)*H000m101 + (7552. - 11200.*x/3. - 14144.*x2/9.)*H00m10 + (640. + 1408.*x)*H00m101 - 1024.*H00m1001 + (134176./9. - 800.*x/3. - 1312.*x2)*H0m10 + (4032. - 33472.*x/3.)*H0m101 + (-1408. + 384.*x + 1024.*x2/3.)*H0m1001 + (1280. - 1280.*x)*H0m10001 + (215480./9. - 128./(27.*x2) - 176./x + 632248.*x/27. - 6272.*x2/9.)*Hm10 + (8096. - 352./(3.*x) + 8096.*x - 352.*x2/3.)*Hm101 + (-10688./3. - 10688.*x/3.)*Hm1001 + (2688. + 2688.*x)*Hm10001 + (-3982./3. - 575558.*x/27. + 18608.*x2/9.)*H00 + (-5704./9. - 6136./(27.*x) - 13760.*x/27. + 4112.*x2/3.)*H10 + (-14876./27. - 656./(27.*x) + 2380.*x/27. + 4384.*x2/9.)*H11 + (-1736./9. + 496./(3.*x) - 5816.*x/9. + 6064.*x2/9.)*H101 + (98032./9. - 15520./(27.*x) - 102256.*x/9. + 28192.*x2/27.)*H1001 + (96. - 128./x - 96.*x + 128.*x2)*H10001 + (-11576./9. - 4408.*x/3. + 1040.*x2/9.)*H010 + (-17044./27. - 33008.*x/27. - 160.*x2)*H011 + (128. - 1744.*x/3. - 992.*x2/9.)*H0101 + (11968./3. + 6752.*x/3. - 1664.*x2/3.)*H01001 + (-64. - 64.*x)*H010001 + (-2104./9. - 6104.*x/9. + 1472.*x2/3.)*H0010 + (136./3. - 64.*x/3. + 3872.*x2/27.)*H0011 + (-1088./3. - 768.*x - 512.*x2/3.)*H00101 + (7232./3. - 4288.*x/3.)*H001001 + (-576. - 672.*x - 256.*x2/9.)*H00010 + (-688. - 688.*x - 1280.*x2/9.)*H00011 + (128./3. + 128.*x/3.)*H000101 + (-800./3. - 800.*x/3.)*H000010 + (-544./3. - 544.*x/3.)*H000011 + (-640. - 128.*x)*H000m1m10 + 3968.*H000m100/3. + (-896./3. + 128.*x/3.)*H00m10m10 + (-7040./3. + 2944.*x/3. + 1024.*x2/9.)*H00m1m10 + 2048.*H00m1m101 + (3200. - 640.*x - 6656.*x2/9.)*H00m100 + (-1280. + 4352.*x/3. + 512.*x2/9.)*H0m10m10 + (1024. - 1024.*x)*H0m10m101 + (-49472./9. + 33088.*x/9. + 832.*x2/3.)*H0m1m10 + (2816. - 768.*x - 2048.*x2/3.)*H0m1m101 + (1024. - 1024.*x)*H0m1m1001 + (79744./9. - 8896.*x - 9632.*x2/9.)*H0m100 + (256. + 512./(3.*x) + 256.*x + 512.*x2/3.)*Hm100m10 + (-16576./9. + 2368./(9.*x) - 13504.*x/9. + 5440.*x2/9.)*Hm10m10 + (1024. - 1024./(3.*x) + 1024.*x - 1024.*x2/3.)*Hm10m101 + (-78208./9. + 1024./(3.*x) - 69472.*x/9. + 1312.*x2)*Hm1m10 + (21376./3. + 21376.*x/3.)*Hm1m101 + (1024. - 1024./(3.*x) + 1024.*x - 1024.*x2/3.)*Hm1m1001 + (50032./3. - 592./(3.*x) + 138784.*x/9. - 13088.*x2/9.)*Hm100 + (-5372./9. - 7812.*x + 13088.*x2/9.)*H000 + (768. + 512./x - 768.*x - 512.*x2)*H100m10 + (25664./9. + 3328./(9.*x) - 20288.*x/9. - 8704.*x2/9.)*H10m10 + (1024. + 1024./(3.*x) - 1024.*x - 1024.*x2/3.)*H10m101 + (-10288./27. + 2384./(9.*x) + 3136.*x/27.)*H100 + (-2792./27. + 1232./(3.*x) - 11416.*x/27. + 1040.*x2/9.)*H110 + (1220./3. + 2144./(9.*x) - 4364.*x/9. - 160.*x2)*H111 + (1376./9. - 1120./(9.*x) + 736.*x/9. - 992.*x2/9.)*H1101 + (4736./3. + 5120./(9.*x) - 4736.*x/3. - 5120.*x2/9.)*H11001 + (-2032./9. - 896./(3.*x) + 304.*x/9. + 1472.*x2/3.)*H1010 + (544./9. - 4448./(27.*x) - 352.*x/9. + 3872.*x2/27.)*H1011 + (128. + 512./(3.*x) - 128.*x - 512.*x2/3.)*H10101 + (64./3. + 256./(9.*x) - 64.*x/3. - 256.*x2/9.)*H10010 + (96. + 128./x - 96.*x - 128.*x2)*H10011 + (1024. + 1024.*x)*H0100m10 + (5248./3. + 1152.*x - 1024.*x2/9.)*H010m10 + (1024. + 1024.*x)*H010m101 + (408. + 98536.*x/9. - 4096.*x2/27.)*H0100 + (5552./9. - 2240.*x/9. - 8960.*x2/27.)*H0110 + (4504./9. - 1768.*x/9. - 5120.*x2/9.)*H0111 + (-640./3. - 512.*x/3. - 1408.*x2/9.)*H01101 + (4864./3. + 4864.*x/3.)*H011001 + (-2176./3. - 3328.*x/3. - 2944.*x2/9.)*H01010 + (-992./3. - 1216.*x/3. - 1792.*x2/9.)*H01011 + (256. + 256.*x)*H010101 + (128./3. + 128.*x/3.)*H010010 + (192. + 192.*x)*H010011 + (3584./3. + 512.*x/3.)*H0010m10 + (992./3. - 800.*x + 256.*x2/9.)*H00100 + (-320. - 992.*x/3. - 2048.*x2/9.)*H00110 + (-80. - 400.*x/3. - 2432.*x2/9.)*H00111 + (192. + 192.*x)*H001101 + (192. + 192.*x)*H001010 + (320./3. + 320.*x/3.)*H001011 + (160./3. - 352.*x/3.)*H000100 + (192. + 192.*x)*H000110 + (1120./3. + 1120.*x/3.)*H000111 + (1280./3. + 256.*x/3.)*H00m1m100 + (64. - 192.*x)*H00m1000 + (512./3. - 512.*x/3.)*H0m10m1m10 + (256./3. - 256.*x/3.)*H0m10m100 + (256./3. - 256.*x/3.)*H0m1m10m10 + (832. - 2368.*x/3. - 512.*x2/9.)*H0m1m1m10 + (-2048. + 2048.*x)*H0m1m1m101 + (-736. + 6368.*x/3. - 256.*x2)*H0m1m100 + (2464./3. - 1184.*x - 2560.*x2/9.)*H0m1000 + (-5120./3. + 5120.*x/3.)*H0m10100 + (256./3. - 1024./(9.*x) + 256.*x/3. - 1024.*x2/9.)*Hm10m1m10 + (896./3. + 1024./(9.*x) + 896.*x/3. + 1024.*x2/9.)*Hm10m100 + (128./3. - 512./(9.*x) + 128.*x/3. - 512.*x2/9.)*Hm1m10m10 + (7744./9. - 320./x + 8128.*x/9. - 832.*x2/3.)*Hm1m1m10 + (-2048. + 2048./(3.*x) - 2048.*x + 2048.*x2/3.)*Hm1m1m101 + (928./3. + 3296./(9.*x) + 3040.*x/3. + 9632.*x2/9.)*Hm1m100 + (12320./9. - 1856./(9.*x) + 10208.*x/9. - 3968.*x2/9.)*Hm1000 + (-9472./3. + 1024./(9.*x) - 9472.*x/3. + 1024.*x2/9.)*Hm10100 + (-3272./9. + 10552.*x/3. + 7808.*x2/9.)*H0000 + (2560./3. + 5632./(9.*x) - 2560.*x/3. - 5632.*x2/9.)*H10m100 + (2632./9. - 704./(3.*x) - 4360.*x/9. + 1280.*x2/3.)*H1000 + (2560./3. + 1024./(9.*x) - 2560.*x/3. - 1024.*x2/9.)*H110m10 + (-103936./9. + 4096./(27.*x) + 103936.*x/9. - 4096.*x2/27.)*H1100 + (848./3. - 1408./(27.*x) + 304.*x/3. - 8960.*x2/27.)*H1110 + (480. + 1280./(9.*x) - 160.*x/3. - 5120.*x2/9.)*H1111 + (352./3. + 1408./(9.*x) - 352.*x/3. - 1408.*x2/9.)*H11101 + (736./3. + 2944./(9.*x) - 736.*x/3. - 2944.*x2/9.)*H11010 + (416./3. + 1664./(9.*x) - 416.*x/3. - 1664.*x2/9.)*H11011 + (-2080./3. - 1408./(9.*x) + 2080.*x/3. + 1408.*x2/9.)*H10100 + (544./3. + 2176./(9.*x) - 544.*x/3. - 2176.*x2/9.)*H10110 + (608./3. + 2432./(9.*x) - 608.*x/3. - 2432.*x2/9.)*H10111 + (3584./3. + 3584.*x/3.)*H010m100 + (-448./3. + 224.*x/3. - 1280.*x2/9.)*H01000 + (2048./3. + 2048.*x/3.)*H0110m10 + (-4960. - 10496.*x/3. + 1280.*x2/3.)*H01100 + (64. + 224.*x - 256.*x2/9.)*H01110 + (1280./3. + 640.*x)*H01111 + (704./3. + 704.*x/3.)*H011101 + (1472./3. + 1472.*x/3.)*H011010 + (832./3. + 832.*x/3.)*H011011 + (-1856./3. - 1856.*x/3.)*H010100 + (1088./3. + 1088.*x/3.)*H010110 + (1216./3. + 1216.*x/3.)*H010111 + (-224. - 96.*x)*H001000 + (-7808./3. + 3712.*x/3.)*H001100 + (640./3. + 640.*x/3.)*H001110 + (640./3. + 640.*x/3.)*H001111 + (-256./3. + 256.*x/3.)*H0m1m1m1m10 + (-896. + 896.*x)*H0m1m1m100 + (-512./3. + 512.*x/3.)*H0m1m1000 + (-1280./3. + 1280.*x/3.)*H0m10000 + (-128./3. + 512./(9.*x) - 128.*x/3. + 512.*x2/9.)*Hm1m1m1m10 + (-960. + 256./x - 960.*x + 256.*x2)*Hm1m1m100 + (512./3. + 2560./(9.*x) + 512.*x/3. + 2560.*x2/9.)*Hm1m1000 + (-1408./3. + 1024./(9.*x) - 1408.*x/3. + 1024.*x2/9.)*Hm10000 + (-64./3. + 1312.*x/3. + 1408.*x2/9.)*H00000 + (-1760./3. - 2432./(9.*x) + 1760.*x/3. + 2432.*x2/9.)*H10000 + (-832./3. + 1280./(9.*x) + 832.*x/3. - 1280.*x2/9.)*H11000 + (-4448./3. - 3968./(9.*x) + 4448.*x/3. + 3968.*x2/9.)*H11100 + (32. + 128./(3.*x) - 32.*x - 128.*x2/3.)*H11110 + (-1984./3. - 1984.*x/3.)*H010000 + (-128./3. - 128.*x/3.)*H011000 + (-4288./3. - 4288.*x/3.)*H011100 + (64. + 64.*x)*H011110 + (-160. + 160.*x/3.)*H000000 + (10232./3. - 64./(3.*x) + 115552.*x/9. - 1472.*x2 + 1536.*H00m1 + (1696. - 544.*x/3. - 4352.*x2/9.)*H0m1 + (44224./9. + 160./x + 44032.*x/9. + 416.*x2/3.)*Hm1 + (17248./9. - 239120.*x/9. - 12704.*x2/9.)*H0 + (37616./3. + 1472./(9.*x) - 34288.*x/3. - 11456.*x2/9.)*H1 + (16448./3. + 10048.*x/3. - 2432.*x2/3.)*H01 + (12608./3. - 832.*x/3.)*H001 + (-4480./3. + 4480.*x/3.)*H0m1m1 + (8576./3. - 8576.*x/3.)*H0m10 + (-4544./3. + 4352./(9.*x) - 4544.*x/3. + 4352.*x2/9.)*Hm1m1 + (13120./3. - 4096./(9.*x) + 13120.*x/3. - 4096.*x2/9.)*Hm10 + (800. + 5152.*x/3. - 5120.*x2/9.)*H00 + (2304. + 1024./x - 2304.*x - 1024.*x2)*H10 + (2528. + 2432./(3.*x) - 2528.*x - 2432.*x2/3.)*H11 + (2560. + 2560.*x)*H010 + (2496. + 2496.*x)*H011 + (2240./3. + 2240.*x/3.)*H000)*zeta3 + (944./3. - 1936.*x/3.)*zeta32 + zeta2*(-58892./27. - 176./x + 613640.*x/27. - 4384.*x2/9. + (-448. + 64.*x)*H000m1 + (-5440./3. - 2752.*x/3. + 512.*x2/9.)*H00m1 + (-61024./9. + 116960.*x/9. + 416.*x2/3.)*H0m1 + (-111968./9. + 288./x - 107600.*x/9. + 2320.*x2/3.)*Hm1 + (-10660./27. + 269032.*x/27. - 7120.*x2/9.)*H0 + (-4152. - 336./x + 40552.*x/9. - 160.*x2/9.)*H1 + (-25888./9. - 11312.*x/9. + 2240.*x2/9.)*H01 + (-2432./3. + 832.*x/3. + 2048.*x2/9.)*H001 + (-1088./3. + 64.*x/3.)*H0001 - 2048.*H00m1m1 + (1472. - 64.*x)*H00m10 + (-2816./3. + 2816.*x/3.)*H0m10m1 + (-2400. + 1120.*x/3. + 5888.*x2/9.)*H0m1m1 + (4928./3. - 704.*x/3. - 3328.*x2/9.)*H0m10 + (-2944./3. + 2560./(9.*x) - 2944.*x/3. + 2560.*x2/9.)*Hm10m1 + (-60256./9. - 160./x - 60064.*x/9. - 416.*x2/3.)*Hm1m1 + (36608./9. - 160./(3.*x) + 35456.*x/9. - 544.*x2/3.)*Hm10 + (664./3. + 2752.*x/3. - 28192.*x2/27.)*H00 + (-1024. - 1024./(3.*x) + 1024.*x + 1024.*x2/3.)*H10m1 + (-93488./9. + 16960./(27.*x) + 98864.*x/9. - 33088.*x2/27.)*H10 + (-5248./9. - 320./(9.*x) + 3328.*x/9. + 2240.*x2/9.)*H11 + (-512./3. - 2048./(9.*x) + 512.*x/3. + 2048.*x2/9.)*H101 + (-1024. - 1024.*x)*H010m1 + (-11264./3. - 2400.*x + 4736.*x2/9.)*H010 + (-608./3. - 224.*x + 1664.*x2/9.)*H011 + (-1024./3. - 1024.*x/3.)*H0101 + (-5888./3. + 4480.*x/3.)*H0010 + (-192. - 192.*x)*H0011 + (6016./3. - 6016.*x/3.)*H0m1m1m1 + (-3968./3. + 3968.*x/3.)*H0m1m10 + (-768. + 768.*x)*H0m100 + (6080./3. - 5888./(9.*x) + 6080.*x/3. - 5888.*x2/9.)*Hm1m1m1 + (-4288./3. + 3328./(9.*x) - 4288.*x/3. + 3328.*x2/9.)*Hm1m10 + (-2176. - 512./(3.*x) - 2176.*x - 512.*x2/3.)*Hm100 + (432. + 1136.*x - 1280.*x2/9.)*H000 + (416. + 896./(3.*x) - 416.*x - 896.*x2/3.)*H100 + (-3520./3. - 4864./(9.*x) + 3520.*x/3. + 4864.*x2/9.)*H110 + (-416./3. - 1664./(9.*x) + 416.*x/3. + 1664.*x2/9.)*H111 + (576. + 576.*x)*H0100 + (-3968./3. - 3968.*x/3.)*H0110 + (-832./3. - 832.*x/3.)*H0111 + (1184./3. + 1184.*x/3.)*H0000 + (-768. + 1024./(9.*x) - 15488.*x/3. - 1664.*x2/9. + (64./3. + 704.*x/3.)*H0)*zeta3) + (75614./9. - 2096./(3.*x) - 169700.*x/9. - 25408.*x2/27. + (3584. - 3584.*x)*H0m1 + (6848. - 128./(3.*x) + 6848.*x - 128.*x2/3.)*Hm1 + (268. + 3356.*x/3. - 2240.*x2/3.)*H0 + (7360./3. + 7552./(9.*x) - 7360.*x/3. - 7552.*x2/9.)*H1 + (7424./3. + 7424.*x/3.)*H01 + (1624./3. - 2248.*x/3.)*H00)*zeta4 + (-2336./3. + 640./(3.*x) - 16768.*x/3. + 1792.*x2/9. + (-1856./3. + 25664.*x/3.)*H0)*zeta5 + (-6206. - 2222.*x)*zeta6)
           + d4FAonNA * _nf * (-12928./15. + 8000./(9.*x) + 12928.*x/15. - 8000.*x2/9. + (-17984./45. + 6634624.*x/135. - 3200.*x2/3. + 14144./(45.*xp1))*H0 + (-6646144./135. + 3200./(3.*x) + 6646144.*x/135. - 3200.*x2/3.)*H1 + (-664960./27. + 124544.*x/27. - 5120.*x2/9. + 1280./xp1)*H01 + (-206336./15. + 1024./(45.*xm12) + 3712./(15.*xm1) - 3481856.*x/45. - 675584.*x2/135. + 512./(3.*xp1))*H001 + (-396544./45. - 1024./(45.*xm13) - 2048./(45.*xm12) - 165248./(45.*xm1) - 222464.*x/9. - 52864.*x2/9. + 2432./(3.*xp1))*H0001 + (768. + 2048./(3.*xm1) - 512.*x/3. + 2560.*x2 - 2560./(3.*xp1))*H00001 - 1536.*H000001 + (-1024. + 1536.*x)*H0000m10 + (1024./3. + 512./(3.*xm1) - 3328.*x + 7168.*x2/3. - 1024./(3.*xp13) + 2048./(3.*xp12) - 1024./xp1)*H000m10 + (6144. + 3072.*x)*H000m101 + (256256./45. - 896./(3.*xm1) + 82688.*x/9. - 16640.*x2/9. + 1024./(45.*xp13) - 17408./(45.*xp12) + 142208./(45.*xp1))*H00m10 + (206848./15. + 8192./(3.*xm1) - 68096.*x/5. - 11264.*x2/3. + 7168./(3.*xp1))*H00m101 + (15872. + 5632.*x)*H00m1001 + (1113472./45. + 3200./(3.*xm1) + 3767936.*x/45. - 214784.*x2/135. + 1024./(45.*xp12) - 512./(15.*xp1))*H0m10 + (2099968./45. + 2048./(45.*xm13) + 4096./(45.*xm12) + 330496./(45.*xm1) + 1153280.*x/9. + 6400.*x2)*H0m101 + (89344./3. + 3072./xm1 - 58624.*x/3. - 6144.*x2)*H0m1001 + (-3072. + 3072.*x)*H0m10001 + (1410560./27. - 1792./(9.*x) + 6985216.*x/135. - 1792.*x2/9. - 22528./(45.*xp1))*Hm10 + (3521152./45. - 2048./(45.*xm12) - 1024./(15.*xm1) + 675584./(135.*x) + 3522176.*x/45. + 675584.*x2/135.)*Hm101 + (227968./3. + 20864./(9.*x) + 227968.*x/3. + 20864.*x2/9.)*Hm1001 + (-10240. - 6656./(3.*x) - 10240.*x - 6656.*x2/3.)*Hm10001 + (-7424./45. + 2176./(3.*xm1) - 2749952.*x/45. - 256.*x2/3. + 40064./(45.*xp1))*H00 + (-125824./9. + 2560./(9.*x) + 125824.*x/9. - 2560.*x2/9.)*H10 + (-251648./9. + 5120./(9.*x) + 251648.*x/9. - 5120.*x2/9.)*H11 + (-15744. + 32000./(9.*x) + 46208.*x/3. - 32000.*x2/9. - 2048./(3.*xp12) + 1024./xp1)*H1001 + (372352./15. + 5120./(3.*xm1) - 1024./(3.*x) - 115584.*x/5. + 1024.*x2/3.)*H10001 + (-59648./9. - 58112.*x/9. + 512./(3.*xp1))*H010 + (-119296./9. - 116224.*x/9. + 1024./(3.*xp1))*H011 + (-4480./3. - 103040.*x/3. + 1024.*x2/3. - 2048./(3.*xp13) + 4096./(3.*xp12) + 1024./xp1)*H01001 + (11008. + 11008.*x)*H010001 + (-256. + 8192.*x + 7936.*x2/9. + 1024./(3.*xp12) - 512./xp1)*H0010 + (-512. + 16384.*x + 15872.*x2/9. + 2048./(3.*xp12) - 1024./xp1)*H0011 + (-256. + 16128.*x)*H001001 + (1280./3. + 2048./(3.*xm1) + 8960.*x/3. + 4096.*x2/3. + 1024./(3.*xp13) - 2048./(3.*xp12) - 512./(3.*xp1))*H00010 + (2560./3. + 4096./(3.*xm1) + 17920.*x/3. + 8192.*x2/3. + 2048./(3.*xp13) - 4096./(3.*xp12) - 1024./(3.*xp1))*H00011 + (-1536. - 1536.*x)*H000010 + (-3072. - 3072.*x)*H000011 + (-4608. + 4608.*x)*H000m1m10 + (5376. - 768.*x)*H000m100 + (-1024. + 1024.*x)*H00m10m10 + (-71936./5. - 2048./(3.*xm13) - 4096./(3.*xm12) + 1024./(3.*xm1) - 251648.*x/15. - 1024.*x2/3. + 8192./(3.*xp1))*H00m1m10 + (-29696. - 9216.*x)*H00m1m101 + (211328./15. + 1024./(3.*xm13) + 2048./(3.*xm12) + 3584./(3.*xm1) + 4736.*x/3. - 5120.*x2/3. - 512./(3.*xp1))*H00m100 + (1024. + 1024.*x)*H00m1010 + (2048. + 2048.*x)*H00m1011 + (-3072. + 3072.*x)*H0m100m10 + (512. - 2048./(3.*xm13) - 4096./(3.*xm12) + 1024./(3.*xm1) + 512.*x)*H0m10m10 + (-10240. + 10240.*x)*H0m10m101 + (-500224./9. + 2048./(3.*xm12) + 4864./(3.*xm1) + 471808.*x/9. + 2048.*x2/9.)*H0m1m10 + (-72192. - 26624./(3.*xm1) + 97792.*x/3. + 20480.*x2/3.)*H0m1m101 + (-10240. + 10240.*x)*H0m1m1001 + (255616./5. + 1024./(45.*xm13) - 13312./(45.*xm12) + 128768./(45.*xm1) + 340736.*x/9. + 27776.*x2/9.)*H0m100 + (-18944./3. - 4096./(3.*xm1) - 9728.*x/3. - 8192.*x2/3.)*H0m1010 + (-37888./3. - 8192./(3.*xm1) - 19456.*x/3. - 16384.*x2/3.)*H0m1011 + (-1024. - 1024.*x)*Hm1000m10 + (-5632./15. + 1024./x + 6656.*x/5. + 1024.*x2 + 5120./(3.*xp1))*Hm100m10 + (-5120./3. + 2048./(3.*xm12) + 1024./xm1 + 1024./(9.*x) - 2048.*x + 1024.*x2/9.)*Hm10m10 + (-15360. + 10240./(3.*x) - 15360.*x + 10240.*x2/3.)*Hm10m101 + (-4832896./45. + 214784./(135.*x) - 4832896.*x/45. + 214784.*x2/135.)*Hm1m10 + (-502528./3. - 6400./x - 502528.*x/3. - 6400.*x2)*Hm1m101 + (-7168. + 6144./x - 7168.*x + 6144.*x2)*Hm1m1001 + (4177024./45. - 1024./(45.*xm12) - 512./(15.*xm1) + 5120./(3.*x) + 1392512.*x/15. + 5120.*x2/3.)*Hm100 + (-23296./3. - 7936./(9.*x) - 23296.*x/3. - 7936.*x2/9.)*Hm1010 + (-46592./3. - 15872./(9.*x) - 46592.*x/3. - 15872.*x2/9.)*Hm1011 + (-2048. - 2048.*x)*Hm101001 + (-4096. - 4096./(3.*x) - 4096.*x - 4096.*x2/3.)*Hm10010 + (-8192. - 8192./(3.*x) - 8192.*x - 8192.*x2/3.)*Hm10011 + (1024. + 1024.*x)*Hm100010 + (2048. + 2048.*x)*Hm100011 + (512./(45.*xm12) - 2048./(5.*xm1) - 1244032.*x/15. - 512./(45.*xp12) - 2048./(5.*xp1))*H000 + (1280. - 10240./(3.*x) - 1280.*x + 10240.*x2/3.)*H100m10 + (-165632./3. + 15616./(9.*x) + 164608.*x/3. - 15616.*x2/9. - 2048./(3.*xp12) + 1024./xp1)*H10m10 + (-364544./15. - 10240./(3.*xm1) + 1024./(3.*x) + 104448.*x/5. - 1024.*x2/3.)*H10m101 + (21120. - 5120./(3.*x) - 21120.*x + 5120.*x2/3.)*H100 + (34560. - 1024./(3.*x) - 34560.*x + 1024.*x2/3.)*H11001 + (-4608. + 4608.*x)*H10010 + (-9216. + 9216.*x)*H10011 + (-3584. - 3584.*x)*H0100m10 + (-49408./3. - 63232.*x/3. + 19456.*x2/3. - 2048./(3.*xp13) + 4096./(3.*xp12) + 7168./(3.*xp1))*H010m10 + (-10240. - 10240.*x)*H010m101 + (39808./3. - 39424.*x/3. + 2560.*x2 - 1024./(3.*xp12))*H0100 + (13824. + 13824.*x)*H011001 + (-1024. - 1024.*x)*H010010 + (-2048. - 2048.*x)*H010011 + (-11776. + 6656.*x)*H0010m10 + (-1408./3. - 2048./(3.*xm1) - 1408.*x - 512.*x2 - 1024./(3.*xp13) + 2048./(3.*xp12) - 512./(3.*xp1))*H00100 + (768. + 768.*x)*H000100 + (2048. - 2048.*x)*H00m1m1m10 + (-15872. - 3584.*x)*H00m1m100 + (7424. + 1792.*x)*H00m1000 + (-5120. + 5120.*x)*H0m10m100 + (-1024. + 4096./(3.*xm13) + 8192./(3.*xm12) - 2048./(3.*xm1) - 1024.*x)*H0m1m1m10 + (20480. - 20480.*x)*H0m1m1m101 + (-35584. - 2048./(3.*xm13) - 4096./(3.*xm12) - 4096./xm1 + 50432.*x/3. + 10240.*x2/3.)*H0m1m100 + (32128./3. + 1024./(3.*xm13) + 2048./(3.*xm12) + 2560./(3.*xm1) - 28288.*x/3. - 9728.*x2/3.)*H0m1000 + (8192. - 8192.*x)*H0m10100 + (-7680. + 5120./(3.*x) - 7680.*x + 5120.*x2/3.)*Hm10m100 + (10240./3. - 4096./(3.*xm12) - 2048./xm1 - 2048./(9.*x) + 4096.*x - 2048.*x2/9.)*Hm1m1m10 + (30720. - 20480./(3.*x) + 30720.*x - 20480.*x2/3.)*Hm1m1m101 + (-256384./3. + 2048./(3.*xm12) + 1024./xm1 - 27776./(9.*x) - 257408.*x/3. - 27776.*x2/9.)*Hm1m100 + (8192. + 8192./(3.*x) + 8192.*x + 8192.*x2/3.)*Hm1m1010 + (16384. + 16384./(3.*x) + 16384.*x + 16384.*x2/3.)*Hm1m1011 + (97792./3. - 1024./(3.*xm12) - 512./xm1 + 3328./(9.*x) + 32768.*x + 3328.*x2/9.)*Hm1000 + (-2048. - 2048.*x)*Hm1010m10 + (20480. + 1024./(3.*x) + 20480.*x + 1024.*x2/3.)*Hm10100 + (-1024. - 1024.*x)*Hm100100 + (-512./(45.*xm13) - 1024./(45.*xm12) - 52864./(45.*xm1) - 156416.*x/9. - 512./(45.*xp13) + 1024./(45.*xp12) - 52864./(45.*xp1))*H0000 + (-2048. + 2048.*x)*H100m1m10 + (1024. - 1024.*x)*H100m100 + (-2048. + 2048.*x)*H10m10m10 + (5120. + 1024./(3.*x) - 5120.*x - 1024.*x2/3.)*H10m1m10 + (-220672./15. - 5120./(3.*xm1) + 65024.*x/5.)*H10m100 + (97792./3. - 3328./(9.*x) - 32768.*x + 3328.*x2/9. - 1024./(3.*xp12) + 512./xp1)*H1000 + (7680. - 19456./(3.*x) - 7680.*x + 19456.*x2/3.)*H110m10 + (25728. - 2560./x - 78208.*x/3. + 2560.*x2 - 2048./(3.*xp12) + 1024./xp1)*H1100 + (-12672. + 512./(3.*x) + 12672.*x - 512.*x2/3.)*H10100 + (-5120. - 5120.*x)*H010m100 + (32128./3. + 28288.*x/3. - 9728.*x2/3. - 1024./(3.*xp13) + 2048./(3.*xp12) - 2560./(3.*xp1))*H01000 + (-7168. - 7168.*x)*H0110m10 + (19328./3. + 32128.*x - 1024.*x2/3. - 2048./(3.*xp13) + 4096./(3.*xp12) - 1024./(3.*xp1))*H01100 + (-5888. - 5888.*x)*H010100 + (7424. - 1792.*x)*H001000 + (3328. - 13056.*x)*H001100 + (10240. - 10240.*x)*H0m1m1m100 + (-4608. + 4608.*x)*H0m1m1000 + (3840. - 3840.*x)*H0m10000 + (15360. - 10240./(3.*x) + 15360.*x - 10240.*x2/3.)*Hm1m1m100 + (-768. + 9728./(3.*x) - 768.*x + 9728.*x2/3.)*Hm1m1000 + (58496./15. - 1536./x + 15232.*x/5. - 1536.*x2 - 2560./(3.*xp1))*Hm10000 + (-1024. - 1024.*x)*Hm101000 + (-2048. - 2048.*x)*Hm101100 + (512./(3.*xm1) + 1024.*x/3. + 512./(3.*xp1))*H00000 + (4096. - 4096.*x)*H10m1m1m10 + (-2048. + 2048.*x)*H10m1m100 + (1024. - 1024.*x)*H10m1000 + (58496./15. + 2560./(3.*xm1) + 1536./x - 15232.*x/5. - 1536.*x2)*H10000 + (768. + 9728./(3.*x) - 768.*x - 9728.*x2/3.)*H11000 + (-25344. + 1024./(3.*x) + 25344.*x - 1024.*x2/3.)*H11100 + (3840. + 3840.*x)*H010000 + (4608. + 4608.*x)*H011000 + (-11776. - 11776.*x)*H011100 + (455488./15. - 512./(15.*xm12) + 23872./(15.*xm1) + 768./x + 1883200.*x/9. + 694912.*x2/135. + 1024./(45.*xp12) - 1024./(5.*xp1) + (-24320. - 6912.*x)*H00m1 + (-141952./3. - 2048./(3.*xm13) - 4096./(3.*xm12) - 14848./(3.*xm1) + 84608.*x/3. + 23552.*x2/3.)*H0m1 + (-358720./3. + 2048./(3.*xm12) + 1024./xm1 - 34240./(9.*x) - 359744.*x/3. - 34240.*x2/9.)*Hm1 + (134912./45. + 512./(15.*xm13) - 4096./(15.*xm12) + 23488./(5.*xm1) + 720128.*x/9. + 16640.*x2/9. + 1024./(45.*xp13) + 13312./(45.*xp12) + 75968./(45.*xp1))*H0 + (-75840. + 17600./(9.*x) + 229568.*x/3. - 17600.*x2/9. + 4096./(3.*xp12) - 2048./xp1)*H1 + (-17792. - 53632.*x + 25088.*x2/3. + 4096./(3.*xp13) - 8192./(3.*xp12) + 2560./(3.*xp1))*H01 + (-17152. + 17152.*x)*H001 + (15360. - 15360.*x)*H0m1m1 + (-17920. + 17920.*x)*H0m10 + (14848. - 23552./(3.*x) + 14848.*x - 23552.*x2/3.)*Hm1m1 + (-454912./15. + 4096./x - 143104.*x/5. + 4096.*x2 + 5120./(3.*xp1))*Hm10 + (4096. + 4096.*x)*Hm101 + (1024./(3.*xm13) + 2048./(3.*xm12) + 512./(3.*xm1) - 7168.*x/3. + 1024./(3.*xp13) - 2048./(3.*xp12) + 512./(3.*xp1))*H00 + (-2048. + 2048.*x)*H10m1 + (7424./5. - 2560./xm1 - 4096./x - 20224.*x/5. + 4096.*x2)*H10 + (35328. - 25088./(3.*x) - 35328.*x + 25088.*x2/3.)*H11 + (-4608. - 4608.*x)*H010 + (4096. + 4096.*x)*H011 + (1024. + 1024.*x)*Hm100 + (1024. - 1024.*x)*H100)*zeta3 + (-8960. - 4096.*x)*zeta32 + zeta2*(664960./27. + 256./(45.*xm1) - 1792./(9.*x) + 235648.*x/5. + 5120.*x2/9. - 68864./(45.*xp1) + (-8448. - 768.*x)*H000m1 + (-314752./15. - 1024./(3.*xm13) - 2048./(3.*xm12) - 2560./xm1 + 78464.*x/15. + 3584.*x2 - 1024./xp1)*H00m1 + (-3350528./45. - 2048./(45.*xm13) + 11264./(45.*xm12) - 294016./(45.*xm1) - 305792.*x/3. - 56576.*x2/9.)*H0m1 + (-395840./3. + 2048./(45.*xm12) + 1024./(15.*xm1) - 568192./(135.*x) - 5938624.*x/45. - 568192.*x2/135.)*Hm1 + (206336./15. - 512./(15.*xm12) + 1344./(5.*xm1) + 7249792.*x/45. + 675584.*x2/135. + 512./(45.*xp12) + 1728./(5.*xp1))*H0 + (-2416448./45. - 512./(3.*xm1) - 107392./(135.*x) + 2416448.*x/45. + 107392.*x2/135.)*H1 + (-250112./9. - 235904.*x/9. + 1024.*x2/9. + 1024./(3.*xp12) - 2432./(3.*xp1))*H01 + (-35968./5. - 4096./(3.*xm1) + 125824.*x/15. - 512.*x2/3. + 1024./(3.*xp13) - 2048./(3.*xp12) - 512./(3.*xp1))*H001 + (-2304. - 2304.*x)*H0001 + (30720. + 8192.*x)*H00m1m1 + (-22272. - 8448.*x)*H00m10 + (10240. - 10240.*x)*H0m10m1 + (71680. + 2048./(3.*xm13) + 4096./(3.*xm12) + 25600./(3.*xm1) - 99328.*x/3. - 20480.*x2/3.)*H0m1m1 + (-37760. - 4096./xm1 + 30336.*x + 28160.*x2/3.)*H0m10 + (15360. - 10240./(3.*x) + 15360.*x - 10240.*x2/3.)*Hm10m1 + (169216. - 2048./(3.*xm12) - 1024./xm1 + 56576./(9.*x) + 508672.*x/3. + 56576.*x2/9.)*Hm1m1 + (-104448. - 28160./(9.*x) - 104448.*x - 28160.*x2/9.)*Hm10 + (-2560. + 512./(3.*x) - 2560.*x + 512.*x2/3.)*Hm101 + (1024. + 1024.*x)*Hm1001 + (396544./45. + 512./(15.*xm13) + 3584./(15.*xm12) + 76544./(15.*xm1) + 305152.*x/9. + 52864.*x2/9. + 512./(45.*xp13) - 8704./(45.*xp12) + 27904./(45.*xp1))*H00 + (-1024. + 1024.*x)*H100m1 + (402944./15. + 10240./(3.*xm1) - 512./(3.*x) - 117248.*x/5. + 512.*x2/3.)*H10m1 + (-38144./3. - 24704./(9.*x) + 13056.*x + 24704.*x2/9. + 2048./(3.*xp12) - 1024./xp1)*H10 + (-5120./3. - 1024./(9.*x) + 2048.*x + 1024.*x2/9. + 2048./(3.*xp12) - 1024./xp1)*H11 + (10240. + 10240.*x)*H010m1 + (-19456./3. + 23552.*x + 8704.*x2/3. + 2048./(3.*xp13) - 4096./(3.*xp12))*H010 + (512. - 512.*x + 2048./(3.*xp13) - 4096./(3.*xp12) - 1024./(3.*xp1))*H011 + (-6144. - 13312.*x)*H0010 + (-1024. - 1024.*x)*H0011 + (-20480. + 20480.*x)*H0m1m1m1 + (13824. - 13824.*x)*H0m1m10 + (-256. + 256.*x)*H0m100 + (-30720. + 20480./(3.*x) - 30720.*x + 20480.*x2/3.)*Hm1m1m1 + (3328. - 28160./(3.*x) + 3328.*x - 28160.*x2/3.)*Hm1m10 + (160384./15. + 13312./(3.*x) + 57728.*x/5. + 13312.*x2/3. + 2560./(3.*xp1))*Hm100 + (2048. + 2048.*x)*Hm1010 + (2048. + 2048.*x)*Hm1011 + (-768. - 512./(3.*xm13) - 1024./(3.*xm12) - 3328./(3.*xm1) - 9472.*x/3. - 2560.*x2 - 512./(3.*xp13) + 1024./(3.*xp12) + 1280./(3.*xp1))*H000 + (2048. - 2048.*x)*H10m1m1 + (-121856./5. - 2560./xm1 - 5632./(3.*x) + 109056.*x/5. + 5632.*x2/3.)*H100 + (-30720. - 8704./(3.*x) + 30720.*x + 8704.*x2/3.)*H110 + (-14336. - 14336.*x)*H0100 + (-17408. - 17408.*x)*H0110 + (-512. - 512.*x)*Hm1000 + (1536. + 1536.*x)*H0000 + (-512. + 512.*x)*H1000 - 512.*dlm/(3.*xm1) + (-59904./5. + 512./(3.*xm13) + 1024./(3.*xm12) + 768./xm1 - 2560./(3.*x) + 111104.*x/5. + 9728.*x2 - 2560./(3.*xp13) + 5120./(3.*xp12) - 256./xp1 + (-2560. - 2560.*x)*Hm1 + (-9216. - 6144.*x)*H0 + (512. - 512.*x)*H1)*zeta3) + (-650656./45. + 512./(45.*xm13) + 4864./(45.*xm12) + 79984./(45.*xm1) - 39136./(9.*x) + 305408.*x/3. - 6112.*x2 + 896./(15.*xp13) + 9088./(15.*xp12) + 110032./(15.*xp1) + (-21440. + 21440.*x)*H0m1 + (-257568./5. - 12736./(3.*x) - 235168.*x/5. - 12736.*x2/3. + 4480./xp1)*Hm1 + (2752. - 256./(3.*xm13) - 512./(3.*xm12) + 11840./(3.*xm1) - 54976.*x/15. + 29056.*x2/3. + 2176./(3.*xp13) - 4352./(3.*xp12) - 5504./(3.*xp1))*H0 + (253504./15. - 2560./(3.*xm1) - 5440./x - 88768.*x/5. + 5440.*x2)*H1 + (2816. + 2816.*x)*H01 + (2176. + 2176.*x)*Hm10 + (-7680. - 2304.*x)*H00 + (-256. + 256.*x)*H10)*zeta4 + (-2944. - 256./(3.*xm13) - 512./(3.*xm12) + 1664./xm1 - 4352./(3.*x) + 128192.*x/3. + 3200.*x2/3. + 768./xp13 - 1536./xp12 - 256./xp1 + (2304. + 2304.*x)*Hm1 - 32128.*x*H0 + (-256. + 256.*x)*H1)*zeta5 + (-27696. - 158416.*x/3.)*zeta6)
           + CA * CA * nf2 * (954181./1215. - 177535./(243.*x) - 968026.*x/1215. + 177535.*x2/243. + (-100946./135. - 64./(27.*xm1) - 12880./(81.*x) - 19358.*x/135. - 166030.*x2/243. + 286./(135.*xp1))*H0 + (-63506./405. + 17950./(243.*x) + 63506.*x/405. - 17950.*x2/243.)*H1 + (-2806./81. - 1216./(81.*xm1) + 7576./(81.*x) - 52426.*x/81. + 488.*x2/27. + 28./(9.*xp1))*H01 + (15968./135. - 64./(135.*xm12) - 1696./(135.*xm1) - 9184.*x/135. + 45344.*x2/405.)*H001 + (-7856./135. + 64./(135.*xm13) + 128./(135.*xm12) + 128./(135.*xm1) - 2512.*x/27. - 368.*x2/27. - 64./(9.*xp1))*H0001 + (32. + 32.*x)*H00001 + (448./3. - 64.*x/3.)*H000m10 + (-16496./135. + 2752.*x/27. - 1664.*x2/27. - 64./(135.*xp13) + 128./(135.*xp12) - 1568./(135.*xp1))*H00m10 + (1984./15. - 832.*x/45.)*H00m101 + (-20312./135. - 640./(27.*xm1) + 1472./(27.*x) + 8968.*x/45. + 6464.*x2/405. - 64./(135.*xp12) + 32./(45.*xp1))*H0m10 + (33152./135. - 128./(135.*xm13) - 256./(135.*xm12) + 704./(135.*xm1) - 128./(9.*x) - 704.*x/27. - 128.*x2/3.)*H0m101 + (256./3. - 256.*x/3.)*H0m1001 + (3640./27. + 20324./(81.*x) + 48424.*x/405. + 20324.*x2/81. - 6176./(405.*xp1))*Hm10 + (40448./135. + 128./(135.*xm12) + 64./(45.*xm1) - 45344./(405.*x) + 40384.*x/135. - 45344.*x2/405.)*Hm101 + (448./3. - 128./(9.*x) + 448.*x/3. - 128.*x2/9.)*Hm1001 + (11908./45. - 662./(81.*xm1) - 91874.*x/405. + 7004.*x2/81. + 3718./(405.*xp1))*H00 + (24328./81. - 1216./(81.*xm1) + 3056./(81.*x) - 25544.*x/81. - 3056.*x2/81.)*H10 + (5336./9. + 1480./(27.*x) - 5336.*x/9. - 1480.*x2/27.)*H11 + (176./9. - 832./(27.*x) - 176.*x/9. + 832.*x2/27.)*H101 + (-224./9. + 64./(9.*xm1) + 368./(27.*x) + 32.*x - 368.*x2/27.)*H1001 + (-3872./45. + 3872.*x/45.)*H10001 + (5200./27. - 832./(27.*x) + 4144.*x/27. + 832.*x2/27.)*H010 + (3152./9. - 832./(27.*x) + 2800.*x/9. + 832.*x2/27.)*H011 + (-256./9. - 256.*x/9.)*H0101 + (-160./9. + 1568.*x/9.)*H01001 + (-128./3. - 128.*x/3.)*H010001 + (-32./3. - 352.*x/3. - 128.*x2/9.)*H0010 + (-320./9. - 1472.*x/9. - 256.*x2/9.)*H0011 + (-128./3. - 128.*x/3.)*H001001 + (64./3. + 64.*x/3.)*H00010 + (128./3. + 128.*x/3.)*H00011 + (-2624./15. + 4928.*x/45.)*H00m1m10 + (768./5. - 64.*x)*H00m100 + (-1280./9. + 1280.*x/9.)*H0m10m10 + (3952./27. + 128./(9.*x) - 13072.*x/27. + 2176.*x2/27.)*H0m1m10 + (-512./3. + 512.*x/3.)*H0m1m101 + (248./5. - 64./(135.*xm13) - 128./(135.*xm12) + 352./(135.*xm1) - 128./(9.*x) + 6184.*x/27. - 1664.*x2/27.)*H0m100 + (-448./45. - 448.*x/45.)*Hm100m10 + (-1520./9. + 1280./(27.*x) - 1520.*x/9. + 1280.*x2/27.)*Hm10m10 + (-9824./135. - 28544./(405.*x) - 9824.*x/135. - 28544.*x2/405.)*Hm1m10 + (-640./3. + 512./(9.*x) - 640.*x/3. + 512.*x2/9.)*Hm1m101 + (25136./135. + 64./(135.*xm12) + 32./(45.*xm1) - 560./(27.*x) + 8368.*x/45. - 560.*x2/27.)*Hm100 + (128./3. + 128./(9.*x) + 128.*x/3. + 128.*x2/9.)*Hm1010 + (256./3. + 256./(9.*x) + 256.*x/3. + 256.*x2/9.)*Hm1011 + (-144. - 32./(135.*xm12) - 16./(45.*xm1) - 14464.*x/135. - 352.*x2/27. + 32./(135.*xp12) - 16./(45.*xp1))*H000 + (80. + 256./(9.*x) - 80.*x - 256.*x2/9.)*H10m10 + (-896./45. + 896.*x/45.)*H10m101 + (1160./27. - 320./(27.*xm1) + 80./(3.*x) - 1480.*x/27. - 80.*x2/3.)*H100 + (176./9. - 832./(27.*x) - 176.*x/9. + 832.*x2/27.)*H110 + (-192. + 192.*x)*H11001 + (256./3. + 256.*x/3.)*H010m10 + (-32. + 64./(3.*x) - 288.*x - 80.*x2/3.)*H0100 + (-256./9. - 256.*x/9.)*H0110 + (-256./3. - 256.*x/3.)*H011001 + (176./3. + 176.*x/3.)*H00100 + (2560./9. - 2560.*x/9.)*H0m1m1m10 + (-2048./9. + 2048.*x/9.)*H0m1m100 + (448./9. - 448.*x/9.)*H0m1000 + (3040./9. - 2560./(27.*x) + 3040.*x/9. - 2560.*x2/27.)*Hm1m1m10 + (-2480./9. + 2048./(27.*x) - 2480.*x/9. + 2048.*x2/27.)*Hm1m100 + (784./9. - 256./(27.*x) + 784.*x/9. - 256.*x2/27.)*Hm1000 + (128./3. + 32./(135.*xm13) + 64./(135.*xm12) + 304./(135.*xm1) - 3328.*x/27. + 32./(135.*xp13) - 64./(135.*xp12) + 304./(135.*xp1))*H0000 + (-448./45. + 448.*x/45.)*H10m100 + (680./9. + 32./(9.*xm1) + 448./(27.*x) - 72.*x - 448.*x2/27.)*H1000 + (256. + 48./x - 256.*x - 48.*x2)*H1100 + (96. - 96.*x)*H10100 + (496./9. + 496.*x/9.)*H01000 + (640./3. + 64.*x/3.)*H01100 + (128./3. + 128.*x/3.)*H010100 + (128./3. + 128.*x/3.)*H001100 + (224./45. + 224.*x/45.)*Hm10000 + 64.*x*H00000/3. + (224./45. - 224.*x/45.)*H10000 + (192. - 192.*x)*H11100 + (256./3. + 256.*x/3.)*H011100 + (-77704./135. + 32./(45.*xm12) - 1456./(135.*xm1) + 656./(9.*x) + 18136.*x/27. - 68992.*x2/405. - 64./(135.*xp12) + 32./(45.*xp1) + (-2432./9. + 2432.*x/9.)*H0m1 + (-3344./9. + 2048./(27.*x) - 3344.*x/9. + 2048.*x2/27.)*Hm1 + (9808./135. - 32./(45.*xm13) - 64./(45.*xm12) + 16./(45.*xm1) - 448./(9.*x) + 20416.*x/27. + 208.*x2/27. - 64./(135.*xp13) + 128./(135.*xp12) - 608./(135.*xp1))*H0 + (-4256./9. - 64./(9.*xm1) - 880./(9.*x) + 4192.*x/9. + 880.*x2/9.)*H1 + (-1120./3. - 544.*x/3.)*H01 + (-128./3. - 128.*x/3.)*H001 + (-448./45. - 448.*x/45.)*Hm10 - 192.*x*H00 + (-1664./15. + 1664.*x/15.)*H10 + (-192. + 192.*x)*H11 + (-128./3. - 128.*x/3.)*H010 + (-256./3. - 256.*x/3.)*H011)*zeta3 + (128./3. + 128.*x/3.)*zeta32 + zeta2*(2806./81. - 16./(135.*xm1) + 12748./(81.*x) + 3834.*x/5. - 488.*x2/27. - 4348./(405.*xp1) + (-3296./15. + 3296.*x/45.)*H00m1 + (-23272./135. + 128./(135.*xm13) + 256./(135.*xm12) - 704./(135.*xm1) + 64./(3.*x) - 216.*x + 2240.*x2/27.)*H0m1 + (-336. - 128./(135.*xm12) - 64./(45.*xm1) + 31072./(405.*x) - 45296.*x/135. + 31072.*x2/405.)*Hm1 + (-15968./135. + 32./(45.*xm12) + 16./(15.*xm1) + 1472./(27.*x) + 36088.*x/135. - 45344.*x2/405. - 32./(135.*xp12) - 1552./(135.*xp1))*H0 + (-7552./135. + 26752./(405.*x) + 7552.*x/135. - 26752.*x2/405.)*H1 + (2744./27. - 64./(9.*x) + 7304.*x/27. + 1088.*x2/27.)*H01 + (-1312./15. - 2464.*x/45.)*H001 + (2816./9. - 2816.*x/9.)*H0m1m1 + (-1024./9. + 1024.*x/9.)*H0m10 + (3440./9. - 2816./(27.*x) + 3440.*x/9. - 2816.*x2/27.)*Hm1m1 + (-1744./9. + 640./(27.*x) - 1744.*x/9. + 640.*x2/27.)*Hm10 + (7856./135. - 32./(45.*xm13) - 64./(45.*xm12) - 304./(45.*xm1) + 5264.*x/27. + 368.*x2/27. - 32./(135.*xp13) + 64./(135.*xp12) + 176./(135.*xp1))*H00 + (896./45. - 896.*x/45.)*H10m1 + (-176./9. - 64./(9.*xm1) - 208./(9.*x) + 112.*x/9. + 208.*x2/9.)*H10 + (-1520./9. - 1280./(27.*x) + 1520.*x/9. + 1280.*x2/27.)*H11 + (-32./3. - 608.*x/3.)*H010 + (-1280./9. - 1280.*x/9.)*H011 + (128./3. + 128.*x/3.)*H0010 + (-224./45. - 224.*x/45.)*Hm100 + (-32. - 160.*x/3.)*H000 + (1216./15. - 1216.*x/15.)*H100 + (192. - 192.*x)*H110 + (128./3. + 128.*x/3.)*H0100 + (256./3. + 256.*x/3.)*H0110 + (2624./15. + 12928.*x/45.)*zeta3) + (-54674./135. - 32./(135.*xm13) - 64./(135.*xm12) - 1024./(135.*xm1) - 2800./(27.*x) - 1118.*x/9. - 1328.*x2/27. - 56./(45.*xp13) + 112./(45.*xp12) - 1052./(45.*xp1) + (-392./15. - 392.*x/15.)*Hm1 + (152. - 4984.*x/45.)*H0 + (-8864./45. + 8864.*x/45.)*H1 + (-256./3. - 256.*x/3.)*H01)*zeta4 + (112. - 1040.*x/9.)*zeta5 + (496./3. + 496.*x/3.)*zeta6)
           + CA * CF * nf2 * (-1841582./729. + 5699518./(2187.*x) + 512600.*x/729. - 1777156.*x2/2187. + (203476./81. + 316544./(729.*x) - 231454.*x/243. + 148520.*x2/243.)*H0 + (379588./243. - 261634./(729.*x) - 308662.*x/243. + 48856.*x2/729.)*H1 + (56056./81. - 39040./(243.*x) + 111700.*x/81. - 62672.*x2/243.)*H01 + (30272./81. + 27896.*x/81. + 7856.*x2/81.)*H001 + (9920./27. + 10648.*x/27. + 896.*x2/9.)*H0001 + (640./9. - 3520.*x/9.)*H00001 + (-1472./9. + 64.*x)*H000m10 + (10496./27. + 112.*x/3. + 512.*x2/9.)*H00m10 - 512.*H00m101/3. + (79280./81. - 10880./(81.*x) - 7616.*x/81. - 17728.*x2/81.)*H0m10 + (-12160./27. + 256./(9.*x) - 896.*x/27. + 1024.*x2/27.)*H0m101 + (-544./9. + 544.*x/9.)*H0m1001 + (64856./81. + 64./(81.*x2) - 134392./(243.*x) + 31952.*x/27. - 41584.*x2/243.)*Hm10 + (-13408./27. + 17984./(81.*x) - 16096.*x/27. + 9920.*x2/81.)*Hm101 + (-2384./9. - 1600./(27.*x) - 2384.*x/9. - 1600.*x2/27.)*Hm1001 + (-148760./81. - 33440.*x/81. - 80272.*x2/81.)*H00 + (-34648./81. + 38572./(243.*x) + 49684.*x/81. - 83680.*x2/243.)*H10 + (-24080./27. - 30688./(243.*x) + 10496.*x/9. - 35984.*x2/243.)*H11 + (-2224./27. + 3616./(81.*x) + 640.*x/27. + 1136.*x2/81.)*H101 + (-656./3. - 832./(9.*x) + 656.*x/3. + 832.*x2/9.)*H1001 + (-7712./81. + 12544./(81.*x) - 1664.*x/81. + 11536.*x2/81.)*H010 + (-64976./81. + 8704./(81.*x) - 38960.*x/81. - 352.*x2/27.)*H011 + (592./27. - 1792./(27.*x) + 2560.*x/27. + 448.*x2/9.)*H0101 + (-224. - 224.*x)*H01001 + (6560./27. + 8744.*x/27. + 2560.*x2/27.)*H0010 + (64. + 928.*x/3. + 2816.*x2/27.)*H0011 + (-1472./9. - 1984.*x/9.)*H00101 + (-320./9. - 2560.*x/9.)*H00010 + (-1984./9. - 2624.*x/9.)*H00011 + (896./3. - 128.*x)*H00m1m10 + (-832./9. + 448.*x/3.)*H00m100 + (640./3. - 640.*x/3.)*H0m10m10 + (-18304./27. - 256./(9.*x) + 39808.*x/27. - 4096.*x2/27.)*H0m1m10 + (2816./9. - 2816.*x/9.)*H0m1m101 + (-256./9. + 1280./(27.*x) - 4736.*x/9. - 512.*x2/27.)*H0m100 + (704./9. - 704.*x/9.)*H0m1010 + (320./9. - 320.*x/9.)*H0m1011 + (320. - 256./(9.*x) + 320.*x - 256.*x2/9.)*Hm10m10 + (-3808./9. + 16448./(81.*x) - 800.*x/3. + 29120.*x2/81.)*Hm1m10 + (4096./9. - 1792./(27.*x) + 4096.*x/9. - 1792.*x2/27.)*Hm1m101 + (3040./9. + 17152./(81.*x) + 800.*x/3. + 11392.*x2/81.)*Hm100 + (-416./9. - 2176./(27.*x) - 416.*x/9. - 2176.*x2/27.)*Hm1010 + (-1376./9. - 2176./(27.*x) - 1376.*x/9. - 2176.*x2/27.)*Hm1011 + (27776./27. + 60536.*x/81. + 34432.*x2/81.)*H000 + (-2240./9. - 2048./(27.*x) + 2240.*x/9. + 2048.*x2/27.)*H10m10 + (2128./27. + 2048./(27.*x) - 976.*x/27. - 3200.*x2/27.)*H100 + (-5008./27. + 1376./(9.*x) + 5056.*x/27. - 464.*x2/3.)*H110 + (2944./27. + 6560./(81.*x) - 1024.*x/27. - 12320.*x2/81.)*H111 + (-80./3. - 320./(9.*x) + 80.*x/3. + 320.*x2/9.)*H1101 + (-512./9. - 2048./(27.*x) + 512.*x/9. + 2048.*x2/27.)*H1010 + (-32./9. - 128./(27.*x) + 32.*x/9. + 128.*x2/27.)*H1011 + (-2176./9. - 2176.*x/9.)*H010m10 + (8096./27. - 2048./(27.*x) + 19616.*x/27. + 3712.*x2/27.)*H0100 + (144. - 512./(9.*x) + 256.*x + 2240.*x2/27.)*H0110 + (1664./9. - 1408./(27.*x) + 896.*x/3. + 1408.*x2/27.)*H0111 + (-160./3. - 160.*x/3.)*H01101 + (-1024./9. - 1024.*x/9.)*H01010 + (-64./9. - 64.*x/9.)*H01011 + (-2368./9. - 2240.*x/9.)*H00100 + (-192. - 1216.*x/9.)*H00110 + (-832./9. - 640.*x/9.)*H00111 + (-5504./9. + 5504.*x/9.)*H0m1m1m10 + (320. - 320.*x)*H0m1m100 + (128./3. - 128.*x/3.)*H0m1000 + (-6592./9. + 4864./(27.*x) - 6592.*x/9. + 4864.*x2/27.)*Hm1m1m10 + (1568./3. - 256./(9.*x) + 1568.*x/3. - 256.*x2/9.)*Hm1m100 + (-96. - 704./(9.*x) - 96.*x - 704.*x2/9.)*Hm1000 + (-4768./9. + 29872.*x/27.)*H0000 + (-1088./9. - 704./(27.*x) + 1088.*x/9. + 704.*x2/27.)*H1000 + (-1088./3. - 1408./(9.*x) + 1088.*x/3. + 1408.*x2/9.)*H1100 + (-464./9. - 1856./(27.*x) + 464.*x/9. + 1856.*x2/27.)*H1110 + (-352./9. - 1408./(27.*x) + 352.*x/9. + 1408.*x2/27.)*H1111 + (-832./9. - 832.*x/9.)*H01000 + (-384. - 384.*x)*H01100 + (-928./9. - 928.*x/9.)*H01110 + (-704./9. - 704.*x/9.)*H01111 + (640./3. - 1024.*x/9.)*H00000 + (157640./81. - 7328./(27.*x) - 98680.*x/81. - 560.*x2/27. + (1600./3. - 1600.*x/3.)*H0m1 + (2368./3. - 320./(3.*x) + 2368.*x/3. - 320.*x2/3.)*Hm1 + (3968./27. + 512./(9.*x) - 26912.*x/27. - 1024.*x2/9.)*H0 + (5920./9. + 3904./(27.*x) - 5920.*x/9. - 3904.*x2/27.)*H1 + (4736./9. + 4736.*x/9.)*H01 + (3296./9. + 3424.*x/9.)*H00)*zeta3 + zeta2*(-56056./81. - 31784./(81.*x) - 15844.*x/81. + 62672.*x2/243. + (320. - 64.*x)*H00m1 + (3008./27. - 128./(3.*x) + 20800.*x/27. - 1024.*x2/9.)*H0m1 + (7696./27. - 9760./(81.*x) + 12496.*x/27. + 4640.*x2/81.)*Hm1 + (-30272./81. - 10880./(81.*x) - 35512.*x/81. - 7856.*x2/81.)*H0 + (-3488./27. - 11840./(81.*x) + 2960.*x/27. + 13424.*x2/81.)*H1 + (-3248./9. + 2176./(27.*x) - 832.*x - 3392.*x2/27.)*H01 + (2816./9. + 2560.*x/9.)*H001 + (-1856./3. + 1856.*x/3.)*H0m1m1 + (416./9. - 416.*x/9.)*H0m10 + (-2464./3. + 1408./(9.*x) - 2464.*x/3. + 1408.*x2/9.)*Hm1m1 + (2704./9. + 2240./(27.*x) + 2704.*x/9. + 2240.*x2/27.)*Hm10 + (-9920./27. - 9640.*x/27. - 896.*x2/9.)*H00 + (2288./9. + 1856./(27.*x) - 2288.*x/9. - 1856.*x2/27.)*H10 + (3536./9. + 3392./(27.*x) - 3536.*x/9. - 3392.*x2/27.)*H11 + (1888./9. + 1888.*x/9.)*H010 + (3232./9. + 3232.*x/9.)*H011 + (-640./9. + 4096.*x/9.)*H000 + (-4736./9. - 5504.*x/9.)*zeta3) + (35080./27. + 2000./(27.*x) + 25406.*x/27. + 9184.*x2/27. + (-4264./9. - 1048.*x/9.)*H0)*zeta4 + (112./3. - 1648.*x/9.)*zeta5)
           + CF * CF * nf2 * (2395319./243. - 3561920./(2187.*x) - 2116975.*x/243. + 1056824.*x2/2187. + (1311050./243. - 145984./(729.*x) + 529978.*x/243. - 320032.*x2/729.)*H0 + (-165244./243. - 4504./(243.*x) + 134260.*x/243. + 35488.*x2/243.)*H1 + (-37328./81. - 1768.*x/3. + 15488.*x2/243.)*H01 + (-2536./81. - 25528.*x/81. + 11072.*x2/81.)*H001 + (3296./27. + 1664.*x/27. + 1792.*x2/27.)*H0001 + (-608./9. - 608.*x/9.)*H00001 + (128./3. - 128.*x)*H000m10 + (-640. - 128.*x - 2048.*x2/27.)*H00m10 + 512.*H00m101/3. + (-8800./9. + 4096./(81.*x) + 1120.*x/3. + 11008.*x2/81.)*H0m10 + (512./3. - 512.*x2/9.)*H0m101 + (256./3. - 256.*x/3.)*H0m1001 + (-13072./9. + 6304./(27.*x) - 15184.*x/9. - 32.*x2/27.)*Hm10 + (4288./9. + 4288.*x/9.)*Hm101 + (256./3. - 256./(9.*x) + 256.*x/3. - 256.*x2/9.)*Hm1001 + (488120./81. + 159872.*x/81. + 77024.*x2/243.)*H00 + (5504./81. - 8624./(243.*x) + 1360.*x/81. - 11968.*x2/243.)*H10 + (7648./81. + 24112./(243.*x) - 20848.*x/81. + 15488.*x2/243.)*H11 + (-1232./9. - 1856./(81.*x) + 208.*x/9. + 11072.*x2/81.)*H101 + (320./9. - 1024./(27.*x) - 320.*x/9. + 1024.*x2/27.)*H1001 + (944./81. + 26432.*x/81. + 17344.*x2/81.)*H010 + (17240./81. + 24104.*x/81. + 4928.*x2/27.)*H011 + (-2560./27. - 4288.*x/27. + 128.*x2/27.)*H0101 + (-128./9. - 128.*x/9.)*H01001 + (-832./27. - 1024.*x/27. + 1408.*x2/27.)*H0010 + (-416./3. - 1408.*x/9. + 896.*x2/27.)*H0011 + (-448./9. - 448.*x/9.)*H00101 + (-704./9. - 704.*x/9.)*H00010 + (-928./9. - 928.*x/9.)*H00011 + (-256. + 256.*x/3.)*H00m1m10 + (128./3. - 640.*x/3.)*H00m100 + (-512./3. + 512.*x/3.)*H0m10m10 + (1280./3. - 768.*x + 1024.*x2/9.)*H0m1m10 + (-512./3. + 512.*x/3.)*H0m1m101 + (-896./3. - 1024./(27.*x) + 1664.*x/3. - 1280.*x2/27.)*H0m100 + (-512./3. + 512./(9.*x) - 512.*x/3. + 512.*x2/9.)*Hm10m10 + (448./9. - 1792./(9.*x) + 448.*x/9. - 1792.*x2/9.)*Hm1m10 + (-512./3. + 512./(9.*x) - 512.*x/3. + 512.*x2/9.)*Hm1m101 + (-1408./3. - 3200./(81.*x) - 1408.*x/3. - 3200.*x2/81.)*Hm100 + (8024./3. - 4376.*x/27.)*H000 + (512./3. + 512./(9.*x) - 512.*x/3. - 512.*x2/9.)*H10m10 + (256./3. - 7552./(81.*x) - 1280.*x/9. + 12160.*x2/81.)*H100 + (-5200./27. - 5824./(81.*x) + 1360.*x/27. + 17344.*x2/81.)*H110 + (-3640./27. - 3008./(27.*x) + 1720.*x/27. + 4928.*x2/27.)*H111 + (-32./9. - 128./(27.*x) + 32.*x/9. + 128.*x2/27.)*H1101 + (-352./9. - 1408./(27.*x) + 352.*x/9. + 1408.*x2/27.)*H1010 + (-224./9. - 896./(27.*x) + 224.*x/9. + 896.*x2/27.)*H1011 + (512./3. + 512.*x/3.)*H010m10 + (-3136./27. - 256./(27.*x) - 7744.*x/27. - 512.*x2/27.)*H0100 + (-5312./27. - 7808.*x/27. - 128.*x2/9.)*H0110 + (-736./3. - 320.*x - 1408.*x2/27.)*H0111 + (-64./9. - 64.*x/9.)*H01101 + (-704./9. - 704.*x/9.)*H01010 + (-448./9. - 448.*x/9.)*H01011 + (1024./9. - 512.*x/9.)*H00100 + (-448./9. - 448.*x/9.)*H00110 + (32./9. + 32.*x/9.)*H00111 + (1024./3. - 1024.*x/3.)*H0m1m1m10 + (-256. + 256.*x)*H0m1m100 + (128./3. - 128.*x/3.)*H0m1000 + (1024./3. - 1024./(9.*x) + 1024.*x/3. - 1024.*x2/9.)*Hm1m1m10 + (-256. + 256./(3.*x) - 256.*x + 256.*x2/3.)*Hm1m100 + (128./3. - 128./(9.*x) + 128.*x/3. - 128.*x2/9.)*Hm1000 + (19904./9. - 224.*x/9. + 1024.*x2/9.)*H0000 + (64./9. - 896./(27.*x) - 64.*x/9. + 896.*x2/27.)*H1000 + (1216./9. + 256./(27.*x) - 1216.*x/9. - 256.*x2/27.)*H1100 + (32./3. + 128./(9.*x) - 32.*x/3. - 128.*x2/9.)*H1110 + (352./9. + 1408./(27.*x) - 352.*x/9. - 1408.*x2/27.)*H1111 + (-256./9. - 256.*x/9.)*H01000 + (896./9. + 896.*x/9.)*H01100 + (64./3. + 64.*x/3.)*H01110 + (704./9. + 704.*x/9.)*H01111 + (1472./3. + 2048.*x/3.)*H00000 + (320. + 320.*x)*H000000 + (-12736./9. + 832./(3.*x) + 19232.*x/9. + 3520.*x2/9. + (-896./3. + 896.*x/3.)*H0m1 + (-896./3. + 896./(9.*x) - 896.*x/3. + 896.*x2/9.)*Hm1 + (-15136./27. + 256./(9.*x) + 992.*x/27. + 128.*x2/27.)*H0 + (-2528./9. - 2048./(27.*x) + 2528.*x/9. + 2048.*x2/27.)*H1 + (-2368./9. - 2368.*x/9.)*H01 + (-2176./9. - 1792.*x/9.)*H00)*zeta3 + zeta2*(37328./81. + 6304./(27.*x) - 9880.*x/9. - 15488.*x2/243. + (-896./3. + 128.*x/3.)*H00m1 + (128./3. - 384.*x + 1024.*x2/9.)*H0m1 + (-4064./9. - 896./(9.*x) - 4064.*x/9. - 896.*x2/9.)*Hm1 + (2536./81. + 4096./(81.*x) + 55768.*x/81. - 11072.*x2/81.)*H0 + (1456./9. + 9920./(81.*x) - 48.*x - 19136.*x2/81.)*H1 + (8320./27. + 14656.*x/27. + 1408.*x2/27.)*H01 + (-704./9. + 64.*x/9.)*H001 + (1024./3. - 1024.*x/3.)*H0m1m1 + (-256./3. + 256.*x/3.)*H0m10 + (1024./3. - 1024./(9.*x) + 1024.*x/3. - 1024.*x2/9.)*Hm1m1 + (-256./3. + 256./(9.*x) - 256.*x/3. + 256.*x2/9.)*Hm10 + (-3296./27. - 5120.*x/27. - 1792.*x2/27.)*H00 + (-320./9. + 1024./(27.*x) + 320.*x/9. - 1024.*x2/27.)*H10 + (-1504./9. - 1408./(27.*x) + 1504.*x/9. + 1408.*x2/27.)*H11 + (128./9. + 128.*x/9.)*H010 + (-1472./9. - 1472.*x/9.)*H011 + (608./9. - 544.*x/9.)*H000 + (1408./9. + 1408.*x/9.)*zeta3) + (-40264./27. + 1120./(9.*x) - 50128.*x/27. - 1568.*x2/9. + (-776./9. + 88.*x/9.)*H0)*zeta4 + (512./9. + 8960.*x/9.)*zeta5)
           + d4FFonNA * nf2 * (40384./45. - 7168./(9.*x) - 40384.*x/45. + 7168.*x2/9. + (-256./45. - 515584.*x/135. + 7424.*x2/9. + 256./(45.*xp1))*H0 + (515584./135. - 7424./(9.*x) - 515584.*x/135. + 7424.*x2/9.)*H1 + (32128./27. - 193664.*x/27. + 4096.*x2/9.)*H01 + (10496./15. - 1024./(45.*xm12) - 512./(15.*xm1) + 143872.*x/15. + 68864.*x2/135.)*H001 + (8704./45. + 1024./(45.*xm13) + 2048./(45.*xm12) + 9728./(45.*xm1) + 57344.*x/9. + 6400.*x2/9.)*H0001 + (-106496./45. + 2560.*x/9. + 4096.*x2/9. - 1024./(45.*xp13) + 2048./(45.*xp12) - 9728./(45.*xp1))*H00m10 + (-9216./5. - 13312.*x/15.)*H00m101 + (-99584./15. - 69632.*x/15. + 22784.*x2/135. - 1024./(45.*xp12) + 512./(15.*xp1))*H0m10 + (-137728./45. - 2048./(45.*xm13) - 4096./(45.*xm12) - 19456./(45.*xm1) + 24064.*x/9.)*H0m101 + (-373376./27. + 2048./(9.*x) - 1868416.*x/135. + 2048.*x2/9. - 512./(45.*xp1))*Hm10 + (-316672./45. + 2048./(45.*xm12) + 1024./(15.*xm1) - 68864./(135.*x) - 317696.*x/45. - 68864.*x2/135.)*Hm101 + (-256./45. + 488192.*x/45. + 256./(45.*xp1))*H00 + (12544./3. - 2048./(9.*x) - 12544.*x/3. + 2048.*x2/9.)*H10 + (25088./3. - 4096./(9.*x) - 25088.*x/3. + 4096.*x2/9.)*H11 + (-27136./3. - 6400./(9.*x) + 27136.*x/3. + 6400.*x2/9.)*H1001 + (-61952./15. + 61952.*x/15.)*H10001 + (4864./3. + 4864.*x/3.)*H010 + (9728./3. + 9728.*x/3.)*H011 + (-17920./3. + 9728.*x/3.)*H01001 + (-2048. - 2048.*x)*H010001 + (-2048. - 2048.*x)*H001001 + (9216./5. - 13312.*x/15.)*H00m1m10 - 9216.*H00m100/5. + (4096./3. - 4096.*x/3.)*H0m10m10 + (47104./9. - 13312.*x/9. - 8192.*x2/9.)*H0m1m10 + (-20736./5. - 1024./(45.*xm13) - 2048./(45.*xm12) - 9728./(45.*xm1) + 18688.*x/9. + 4096.*x2/9.)*H0m100 + (-7168./15. - 7168.*x/15.)*Hm100m10 + (5632./3. - 4096./(9.*x) + 5632.*x/3. - 4096.*x2/9.)*Hm10m10 + (507136./45. - 22784./(135.*x) + 507136.*x/45. - 22784.*x2/135.)*Hm1m10 + (-411904./45. + 1024./(45.*xm12) + 512./(15.*xm1) - 512./(3.*x) - 45824.*x/5. - 512.*x2/3.)*Hm100 + (-512./(45.*xm12) - 256./(15.*xm1) + 70912.*x/15. + 512./(45.*xp12) - 256./(15.*xp1))*H000 + (512. - 512.*x)*H10m10 + (-14336./15. + 14336.*x/15.)*H10m101 + (-1280. + 512./(3.*x) + 1280.*x - 512.*x2/3.)*H100 + (-9216. + 9216.*x)*H11001 + (-1280. - 8448.*x - 256.*x2)*H0100 + (-4096. - 4096.*x)*H011001 + (-8192./3. + 8192.*x/3.)*H0m1m1m10 + (4096./3. - 4096.*x/3.)*H0m1m100 + (-2048./3. + 2048.*x/3.)*H0m1000 + (-11264./3. + 8192./(9.*x) - 11264.*x/3. + 8192.*x2/9.)*Hm1m1m10 + (5632./3. - 4096./(9.*x) + 5632.*x/3. - 4096.*x2/9.)*Hm1m100 + (-3584./3. + 2048./(9.*x) - 3584.*x/3. + 2048.*x2/9.)*Hm1000 + (512./(45.*xm13) + 1024./(45.*xm12) + 4864./(45.*xm1) - 2560.*x/9. + 512./(45.*xp13) - 1024./(45.*xp12) + 4864./(45.*xp1))*H0000 + (-7168./15. + 7168.*x/15.)*H10m100 + (-3584./3. - 2048./(9.*x) + 3584.*x/3. + 2048.*x2/9.)*H1000 + (7168. + 256./x - 7168.*x - 256.*x2)*H1100 + (4608. - 4608.*x)*H10100 + (-2048./3. - 2048.*x/3.)*H01000 + (4608. - 4608.*x)*H01100 + (2048. + 2048.*x)*H010100 + (2048. + 2048.*x)*H001100 + (3584./15. + 3584.*x/15.)*Hm10000 + (3584./15. - 3584.*x/15.)*H10000 + (9216. - 9216.*x)*H11100 + (4096. + 4096.*x)*H011100 + (-107008./15. + 512./(15.*xm12) + 256./(5.*xm1) + 512./(3.*x) - 53888.*x/3. - 103552.*x2/135. - 1024./(45.*xp12) + 512./(15.*xp1) + (4096./3. - 4096.*x/3.)*H0m1 + (5632./3. - 4096./(9.*x) + 5632.*x/3. - 4096.*x2/9.)*Hm1 + (-4352./45. - 512./(15.*xm13) - 1024./(15.*xm12) - 4864./(15.*xm1) + 98560.*x/9. + 256.*x2/9. - 1024./(45.*xp13) + 2048./(45.*xp12) - 9728./(45.*xp1))*H0 + (-3584. + 1280./(3.*x) + 3584.*x - 1280.*x2/3.)*H1 + (-2560. + 6656.*x)*H01 + (-2048. - 2048.*x)*H001 + (-7168./15. - 7168.*x/15.)*Hm10 + (-26624./5. + 26624.*x/5.)*H10 + (-9216. + 9216.*x)*H11 + (-2048. - 2048.*x)*H010 + (-4096. - 4096.*x)*H011)*zeta3 + (2048. + 2048.*x)*zeta32 + zeta2*(-32128./27. - 256./(45.*xm1) + 2048./(9.*x) - 300032.*x/45. - 4096.*x2/9. - 256./(45.*xp1) + (13824./5. + 6656.*x/15.)*H00m1 + (255488./45. + 2048./(45.*xm13) + 4096./(45.*xm12) + 19456./(45.*xm1) - 10240.*x/3. - 4096.*x2/9.)*H0m1 + (12672. - 2048./(45.*xm12) - 1024./(15.*xm1) + 57472./(135.*x) + 571264.*x/45. + 57472.*x2/135.)*Hm1 + (-10496./15. + 512./(15.*xm12) + 256./(5.*xm1) - 71168.*x/5. - 68864.*x2/135. - 512./(45.*xp12) + 256./(15.*xp1))*H0 + (253568./45. + 11392./(135.*x) - 253568.*x/45. - 11392.*x2/135.)*H1 + (23552./9. + 6656.*x/9. - 4096.*x2/9.)*H01 + (4608./5. + 6656.*x/15.)*H001 + (-4096./3. + 4096.*x/3.)*H0m1m1 + (2048./3. - 2048.*x/3.)*H0m10 + (-5632./3. + 4096./(9.*x) - 5632.*x/3. + 4096.*x2/9.)*Hm1m1 + (3584./3. - 2048./(9.*x) + 3584.*x/3. - 2048.*x2/9.)*Hm10 + (-8704./45. - 512./(15.*xm13) - 1024./(15.*xm12) - 4864./(15.*xm1) - 54784.*x/9. - 6400.*x2/9. - 512./(45.*xp13) + 1024./(45.*xp12) - 4864./(45.*xp1))*H00 + (14336./15. - 14336.*x/15.)*H10m1 + (10240. + 2816./(3.*x) - 10240.*x - 2816.*x2/3.)*H10 + (5632./3. + 4096./(9.*x) - 5632.*x/3. - 4096.*x2/9.)*H11 + (6656. - 2560.*x)*H010 + (4096./3. + 4096.*x/3.)*H011 + (2048. + 2048.*x)*H0010 + (-3584./15. - 3584.*x/15.)*Hm100 + (19456./5. - 19456.*x/5.)*H100 + (9216. - 9216.*x)*H110 + (2048. + 2048.*x)*H0100 + (4096. + 4096.*x)*H0110 + (3584./5. - 31232.*x/15.)*zeta3) + (-139904./45. - 512./(45.*xm13) - 1024./(45.*xm12) - 4864./(45.*xm1) + 2048./(9.*x) + 14976.*x + 13312.*x2/9. - 896./(15.*xp13) + 1792./(15.*xp12) - 8512./(15.*xp1) + (-6272./5. - 6272.*x/5.)*Hm1 - 16384.*x*H0/15. + (-141824./15. + 141824.*x/15.)*H1 + (-4096. - 4096.*x)*H01)*zeta4 + (2304. + 9472.*x/3.)*zeta5 + (7936. + 7936.*x)*zeta6)
           + CA * nf3 * (-14./243. + 160./(243.*x) + 110.*x/243. - 160.*x2/243. + (-28./9. - 28.*x/81. - 860.*x2/243.)*H0 + (-224./81. + 860./(243.*x) + 224.*x/81. - 860.*x2/243.)*H1 + (608./81. + 344.*x/81. + 416.*x2/81.)*H01 + (-64./27. - 64.*x/27.)*H001 + (304./81. + 172.*x/81. + 208.*x2/81.)*H00 + (44./27. - 208./(81.*x) - 44.*x/27. + 208.*x2/81.)*H10 + (88./27. - 416./(81.*x) - 88.*x/27. + 416.*x2/81.)*H11 + (-64./27. - 64.*x/27.)*H010 + (-128./27. - 128.*x/27.)*H011 + (-32./27. - 32.*x/27.)*H000 + (-608./81. - 344.*x/81. - 416.*x2/81. + (64./27. + 64.*x/27.)*H0)*zeta2 + (-64./27. + 64./(27.*x) + 128.*x/27. - 64.*x2/27.)*zeta3)
           + CF * nf3 * (608./243. - 1088./(243.*x) - 1376.*x/243. + 1856.*x2/243. + (112./9. - 176.*x/9. - 2368.*x2/243.)*H0 + (2144./81. - 4544./(243.*x) + 160.*x/81. - 2368.*x2/243.)*H1 + (-2176./81. + 2048.*x/81. - 512.*x2/81.)*H01 + (736./27. + 928.*x/27. + 256.*x2/27.)*H001 + (-64./9. - 64.*x/9.)*H0001 + (-1856./81. - 1280.*x/81. - 1472.*x2/81.)*H00 + (-64./9. + 1472./(81.*x) + 64.*x/9. - 1472.*x2/81.)*H10 + (-320./9. + 1664./(81.*x) + 64.*x/3. - 512.*x2/81.)*H11 + (-64./9. - 256./(27.*x) + 64.*x/9. + 256.*x2/27.)*H101 + (736./27. + 928.*x/27. + 256.*x2/27.)*H010 + (448./27. + 448.*x/27. + 256.*x2/27.)*H011 + (-128./9. - 128.*x/9.)*H0101 + (-64./9. - 64.*x/9.)*H0010 + (-128./9. - 128.*x/9.)*H0011 + (368./27. + 464.*x/27. + 128.*x2/27.)*H000 + (-32./9. - 128./(27.*x) + 32.*x/9. + 128.*x2/27.)*H100 + (-64./9. - 256./(27.*x) + 64.*x/9. + 256.*x2/27.)*H110 + (-64./9. - 256./(27.*x) + 64.*x/9. + 256.*x2/27.)*H111 + (-64./9. - 64.*x/9.)*H0100 + (-128./9. - 128.*x/9.)*H0110 + (-128./9. - 128.*x/9.)*H0111 + (-32./9. - 32.*x/9.)*H0000 + (2176./81. - 2048.*x/81. + 512.*x2/81. + (-736./27. - 928.*x/27. - 256.*x2/27.)*H0 + (64./9. + 256./(27.*x) - 64.*x/9. - 256.*x2/27.)*H1 + (128./9. + 128.*x/9.)*H01 + (64./9. + 64.*x/9.)*H00)*zeta2 + (64./3. + 128./(9.*x) + 64.*x/9. - 128.*x2/9. + (256./9. + 256.*x/9.)*H0)*zeta3 + (-160./9. - 160.*x/9.)*zeta4);
  }
  double P3gg::Singular(double const& x) const
  {
    return _csing / ( 1 - x );
  }
  double P3gg::Local(double const& x) const
  {
    return _cloc + _csing * log(1 - x);
  }
}
