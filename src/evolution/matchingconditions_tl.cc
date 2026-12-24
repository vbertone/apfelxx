//
// APFEL++ 2017
//
// Author: Valerio Bertone: valerio.bertone@cern.ch
//

#include "apfel/matchingconditions_tl.h"
#include "apfel/constants.h"
#include "apfel/specialfunctions.h"

namespace apfel
{
  //_________________________________________________________________________________
  ATS1Hg_0::ATS1Hg_0():
    Expression()
  {
  }
  double ATS1Hg_0::Regular(double const& x) const
  {
    return 4 * CF * ( 1 + ( 1 - x ) * ( 1 - x ) ) * ( - 1 - 2 * log(x) ) / x;
  }

  //_________________________________________________________________________________
  ATS1Hg_L::ATS1Hg_L():
    Expression()
  {
  }
  double ATS1Hg_L::Regular(double const& x) const
  {
    return 4 * CF * ( 1 + ( 1 - x ) * ( 1 - x ) ) / x;
  }

  //_________________________________________________________________________________
  ATS1ggH_L::ATS1ggH_L():
    Expression()
  {
  }
  double ATS1ggH_L::Local(double const&) const
  {
    return - 4 * TR / 3.;
  }

  //_________________________________________________________________________________
  ATS1HH_L::ATS1HH_L():
    Expression()
  {
  }
  double ATS1HH_L::Singular(double const& x) const
  {
    return 2 * CF * ( 1 + pow(x, 2) ) / ( 1 - x );
  }
  double ATS1HH_L::Local(double const& x) const
  {
    return CF * ( x * ( 2 + x ) + 4 * log(1 - x) );
  }

  //_________________________________________________________________________________
  ATS1HH_0::ATS1HH_0():
    Expression()
  {
  }
  double ATS1HH_0::Singular(double const& x) const
  {
    return 2 * CF * ( 1 + pow(x, 2) ) * ( - 1 - 2 * log(1 - x) ) / ( 1 - x );
  }
  double ATS1HH_0::Local(double const& x) const
  {
    return 4 * CF * x - 2 * CF * log(1 - x) * ( - 1 + x * ( 2 + x ) + 2 * log(1 - x) );
  }

  //_________________________________________________________________________________
  ATS1gH_L::ATS1gH_L():
    Expression()
  {
  }
  double ATS1gH_L::Regular(double const& x) const
  {
    return 2 * TR * ( x * x + ( 1 - x ) * ( 1 - x ) );
  }

  //_________________________________________________________________________________
  ATNS2qqH_0::ATNS2qqH_0():
    Expression()
  {
  }
  double ATNS2qqH_0::Regular(double const& x) const
  {
    const double lnx  = log(x);
    const double lnx2 = lnx * lnx;
    const double a0   = 4 * ( - 67 * x / 27 + ( - x / 6 + 1. / 3 / ( 1 - x ) - 1. / 6 ) * lnx2
                              + ( - 11 * x / 9 + 10. / 9 / ( 1 - x ) + 1. / 9 ) * lnx + 11. / 27 );
    return CF * TR * a0;
  }
  double ATNS2qqH_0::Singular(double const& x) const
  {
    const double a0 = 224 / 27. / ( 1 - x );
    return CF * TR * a0;
  }
  double ATNS2qqH_0::Local(double const& x) const
  {
    const double ln1mx = log(1 - x);
    const double a0    = 224 * ln1mx / 27 + 4 * ( 73. / 72 + 5 * Pi2 / 27 - 2 * zeta3 / 3 );
    return CF * TR * a0;
  }

  //_________________________________________________________________________________
  ATNS2qqH_L::ATNS2qqH_L():
    Expression()
  {
  }
  double ATNS2qqH_L::Regular(double const& x) const
  {
    const double x2    = x * x;
    const double lnx   = log(x);
    const double omeL1 = - 8 * ( 1 + x2 ) * lnx / 3 / ( 1 - x ) - 8. / 9 + 88 * x / 9;
    return CF * TR * omeL1;
  }
  double ATNS2qqH_L::Singular(double const& x) const
  {
    const double omeL1 = - 80. / 9 / ( 1 - x );
    return CF * TR * omeL1;
  }
  double ATNS2qqH_L::Local(double const& x) const
  {
    const double ln1mx = log(1 - x);
    const double omeL1 = - 80 * ln1mx / 9 - 8 * Pi2 / 9 - 2. / 3;
    return CF * TR * omeL1;
  }

  //_________________________________________________________________________________
  ATNS2qqH_L2::ATNS2qqH_L2():
    Expression()
  {
  }
  double ATNS2qqH_L2::Regular(double const& x) const
  {
    const double omeL2 = - 4. / 3 - 4 * x / 3;
    return CF * TR * omeL2;
  }
  double ATNS2qqH_L2::Singular(double const& x) const
  {
    const double omeL2 = 8. / 3. / ( 1 - x );
    return CF * TR * omeL2;
  }
  double ATNS2qqH_L2::Local(double const& x) const
  {
    const double ln1mx = log(1 - x);
    const double omeL2 = 8 * ln1mx / 3 + 2;
    return CF * TR * omeL2;
  }

  //_________________________________________________________________________________
  ATS2ggH_0::ATS2ggH_0():
    Expression()
  {
  }
  double ATS2ggH_0::Regular(double const& x) const
  {
    const double x2    = x * x;
    const double x3    = x2 * x;
    const double x4    = x3 * x;
    const double ln1mx = log(1 - x);
    const double lnx   = log(x);
    const double lnx2  = lnx * lnx;
    const double lnx3  = lnx2 * lnx;
    // CF * TR part
    const double a01 =
      - ( x + 1 ) * lnx3 / 3
      - ( 16 * x3 + 33 * x2 + 15 * x + 16 ) * lnx2 / 6 / x
      + 4 * ( 3 * x3 - 81 * x2 - 27 * x - 23 ) * lnx / 9 / x
      - 2 * ( 1 - x ) * ( 283 * x2 + 283 * x + 175 ) / 27 / x;
    // CA * TR part
    const double a02 =
      ( 4 * x4 - 11 * x3 + 12 * x2 - 5 * x + 4 ) * lnx2 / 3 / ( 1 - x ) / x
      + ( 46 * x4 - 97 * x3 + 90 * x2 - 65 * x + 46 ) * lnx / 9 / ( 1 - x ) / x
      + ln1mx / 3
      - ( 139 * x3 - 101 * x2 + 193 * x - 175 ) / 27 / x;
    return 4 * ( CF * TR * a01 + CA * TR * a02 );
  }
  double ATS2ggH_0::Singular(double const& x) const
  {
    // CA * TR part
    const double a01 = 56. / 27;
    return 4 * CA * TR * a01 / ( 1 - x );
  }
  double ATS2ggH_0::Local(double const& x) const
  {
    const double ln1mx = log(1 - x);
    // CF * TR part
    const double a01 = - 15. / 4;
    // CA * TR part
    const double a02 = 5. / 18 + 56 * ln1mx / 27;
    return 4 * ( CF * TR * a01 + CA * TR * a02 );
  }

  //_________________________________________________________________________________
  ATS2ggH_L::ATS2ggH_L():
    Expression()
  {
  }
  double ATS2ggH_L::Regular(double const& x) const
  {
    const double x2   = x * x;
    const double x3   = x2 * x;
    const double x4   = x3 * x;
    const double lnx  = log(x);
    const double lnx2 = lnx * lnx;
    // CF * TR part
    const double a01 =
      - 2 * ( x + 1 ) * lnx2 + 2 * ( 8 * x2 + 9 * x - 3 ) * lnx / 3 + 2 * ( 1 - x ) * ( 44 * x2 - 19 * x + 8 ) / 9 / x;
    // CA * TR part
    const double a02 =
      - 4 * ( 2 * x4 - 5 * x3 + 6 * x2 - 3 * x + 2 ) * lnx / 3 / ( 1 - x ) / x + 2 * ( 23 * x3 - 19 * x2 + 29 * x - 23 ) / 9 / x;
    return 4 * ( CF * TR * a01 + CA * TR * a02 );
  }
  double ATS2ggH_L::Singular(double const& x) const
  {
    // CA * TR part
    const double a01 = - 20. / 9;
    return 4 * CA * TR * a01 / ( 1 - x );
  }
  double ATS2ggH_L::Local(double const& x) const
  {
    const double ln1mx = log(1 - x);
    // CF * TR part
    const double a01 = - 1;
    // CA * TR part
    const double a02 = - 4. / 3 - 20 * ln1mx / 9;
    return 4 * ( CF * TR * a01 + CA * TR * a02 );
  }

  //_________________________________________________________________________________
  ATS2ggH_L2::ATS2ggH_L2():
    Expression()
  {
  }
  double ATS2ggH_L2::Regular(double const& x) const
  {
    const double x2  = x * x;
    const double x3  = x2 * x;
    const double lnx = log(x);
    // CF * TR part
    const double a01 = 2 * ( x + 1 ) * lnx + ( 1 - x ) * ( 4 * x2 + 7 * x + 4 ) / 3 / x;
    // CA * TR part
    const double a02 = - 2 * ( x3 - x2 + 2 * x - 1 ) / 3 / x;
    return 4 * ( CF * TR * a01 + CA * TR * a02 );
  }
  double ATS2ggH_L2::Singular(double const& x) const
  {
    // CA * TR part
    const double a01 = 2. / 3;
    return 4 * CA * TR * a01 / ( 1 - x );
  }
  double ATS2ggH_L2::Local(double const& x) const
  {
    const double ln1mx = log(1 - x);
    // CA * TR part
    const double a01 = 2 * ln1mx / 3;
    // TR * TR part
    const double a02 = 4. / 9;
    return 4 * ( CA * TR * a01 + TR * TR * a02 );
  }

  //_________________________________________________________________________________
  ATS2gqH_0::ATS2gqH_0():
    Expression()
  {
  }
  double ATS2gqH_0::Regular(double const& x) const
  {
    const double x2    = x * x;
    const double ln1mx = log(1 - x);
    const double lnx   = log(x);
    // TR * TR part
    const double a01 =
      ( 9 * ( x2 + pow(1 - x, 2) ) * pow(lnx + ln1mx, 2)
        - 9 * Pi2 * ( x2 + pow(1 - x, 2) )
        + 88 * x2
        - 88 * x
        + 56
        + 6 * ( 4 * x2 - 4 * x + 5 ) * ( lnx + ln1mx ) ) / 27;
    return 4 * TR * TR * a01;
  }

  //_________________________________________________________________________________
  ATS2gqH_L::ATS2gqH_L():
    Expression()
  {
  }
  double ATS2gqH_L::Regular(double const& x) const
  {
    const double x2    = x * x;
    const double ln1mx = log(1 - x);
    const double lnx   = log(x);
    // TR * TR part
    const double a01 = - 4 * ( 4 * x2 - 4 * x + 5 + 3 * ( x2 + pow(1 - x, 2) ) * ( lnx + ln1mx ) ) / 9;
    return 4 * TR * TR * a01;
  }

  //_________________________________________________________________________________
  ATS2gqH_L2::ATS2gqH_L2():
    Expression()
  {
  }
  double ATS2gqH_L2::Regular(double const& x) const
  {
    const double x2 = x * x;
    // TR * TR part
    const double a01 = 2 * ( x2 + pow(1 - x, 2) ) / 3;
    return 4 * TR * TR * a01;
  }

  //_________________________________________________________________________________
  ATS2gH_0::ATS2gH_0(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double ATS2gH_0::Regular(double const& x) const
  {
    const double y1     = ( 2 * x - 1 ) / x;
    const double y2     = ( 2 * x - 1 ) / ( x - 1 );
    const double x2     = x * x;
    const double x3     = x2 * x;
    const double x4     = x3 * x;
    const double x5     = x4 * x;
    const double S11mx  = dilog(-x);
    const double S11x   = dilog(x);
    const double S11y1  = dilog(y1);
    const double S211mx = wgplg(2,1,1 - x);
    const double S21mx  = wgplg(2,1,-x);
    const double S21x   = wgplg(2,1,x);
    const double S21y1  = wgplg(2,1,y1);
    const double S21y2  = wgplg(2,1,y2);
    const double S12mx  = wgplg(1,2,-x);
    const double S12x2  = wgplg(1,2,x2);
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double ln1mx3 = ln1mx2 * ln1mx;
    const double ln1px  = log(1 + x);
    const double ln1px2 = ln1px * ln1px;
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    const double lnx3   = lnx2 * lnx;
    // CF * TR part
    const double a01 =
      - 16 * ( 2 * x2 - 2 * x + 1 ) * ( S21y1 + S21y2 )
      - 2 * ( 8 * x2 - 10 * x + 5 ) * S21x
      - 16 * ( 2 * x2 - 2 * x + 1 ) * S211mx
      + ( - 8 * ( 2 * x2 - 2 * x + 1 ) * lnx + 8 * ( 2 * x2 - 2 * x + 1 ) * ln1mx + 8 * pow(1 - 2 * x, 3) / 3 ) * S11y1
      + ( - 12 * ( 2 * x2 - 2 * x + 1 ) * ln1mx + ( 8 * x2 - 10 * x + 5 ) * lnx + ( 32 * x3 - 24 * x2 + 12 * x - 1 ) / 6 ) * S11x
      - ( 36 * x2 - 34 * x + 17 ) * lnx3 / 12
      + 5 * ( 2 * x2 - 2 * x + 1 ) * ln1mx3 / 2
      - 29 * ( 2 * x2 - 2 * x + 1 ) * lnx * ln1mx2 / 2
      + 11 * ( 2 * x2 - 2 * x + 1 ) * lnx2 * ln1mx / 2
      - ( 256 * x3 - 372 * x2 + 156 * x - 29 ) * lnx2 / 24
      - ( 32 * x3 - 46 * x2 + 22 * x - 5 ) * ln1mx2 / 4
      + ( 64 * x3 - 87 * x2 + 33 * x + 5 ) * lnx * ln1mx / 3
      + ( ( 96 * x3 - 196 * x2 + 255 * x - 48 ) / 12 - ( 2 * x2 - 2 * x + 1 ) * Pi2 / 6 ) * lnx
      - ( ( 24 * x3 - 65 * x2 + 79 * x - 26 ) / 3 - 11 * ( 2 * x2 - 2 * x + 1 ) * Pi2 / 6 ) * ln1mx
      - 2 * Pi2 * ( 2 * x2 - 2 * x + 1 ) * std::abs(lnx - ln1mx)
      + 2 * Pi2 * std::abs(1 - 2 * x) * pow(1 - 2 * x, 2) / 3
      + ( 32 * x3 - 54 * x2 + 6 * x + 19 ) * Pi2 / 36
      + ( 56 * x2 - 60 * x + 30 ) * zeta3
      - ( 152 * x2 - 173 * x + 69 ) / 12;
    // CA * TR part
    const double a02 =
      2 * ( 2 * x2 + 2 * x + 1 ) * ( S12mx - S12x2 )
      + 8 * ( 2 * x2 - 2 * x + 1 ) * ( S21y1 + S21y2 )
      + ( 6 * x2 + 18 * x + 7 ) * S21x
      + 2 * ( 2 * x2 - 10 * x + 1 ) * S211mx
      + ( 2 * x2 + 2 * x + 1 ) * S21mx
      + ( 4 * ( 2 * x2 - 2 * x + 1 ) * lnx - 4 * ( 2 * x2 - 2 * x + 1 ) * ln1mx - 4 * pow(1 - 2 * x, 3) / 3 ) * S11y1
      + ( - ( 6 * x2 + 2 * x + 5 ) * lnx
          + 2 * ( 2 * x2 - 10 * x + 1 ) * ln1mx
          - 4 * ( 2 * x2 + 2 * x + 1 ) * ln1px
          - ( 8 * x3 + 4 * x2 - 33 * x - 7 ) / 3
          + 4. / 3 / x ) * S11x
      + ( - ( 2 * x2 + 2 * x + 1 ) * lnx - 2 * ( 2 * x2 + 2 * x + 1 ) * ln1px + 2 * x * ( 1 + x ) ) * S11mx
      + ( 8 * x2 + 2 * x + 5 ) * lnx3 / 6
      - 7 * ( 2 * x2 - 2 * x + 1 ) * ln1mx3 / 6
      + ( 10 * x2 - 18 * x + 5 ) * lnx * ln1mx2
      - 3 * ( 2 * x2 - 2 * x + 1 ) * lnx2 * ln1mx
      - ( 2 * x2 + 2 * x + 1 ) * lnx2 * ln1px / 2
      - ( 2 * x2 + 2 * x + 1 ) * lnx * ln1px2
      + ( 32 * x3 - 50 * x2 + 25 * x - 6 ) * lnx2 / 6
      - ( ( 64 * x3 - 44 * x2 + 10 * x - 15 ) / 6 - 4. / 3 / x ) * lnx * ln1mx
      + 2 * x * ( 1 + x ) * lnx * ln1px
      + ( 48 * x3 - 44 * x2 - 16 * x + 23 ) * ln1mx2 / 12
      - ( ( 24 * x3 - 624 * x2 - 475 * x - 181 ) / 18 + ( 2 * x2 + 6 * x + 1 ) * Pi2 / 6 ) * lnx
      + ( ( 22 * x - 6 * x2 - 3 ) * Pi2 / 6 + ( 12 * x3 + 76 * x2 - 28 * x - 22 ) / 9 ) * ln1mx
      + Pi2 * ( 2 * x2 + 2 * x + 1 ) * ln1px / 2
      + Pi2 * ( 2 * x2 - 2 * x + 1 ) * std::abs(lnx - ln1mx)
      - Pi2 * std::abs(1 - 2 * x) * pow(1 - 2 * x, 2) / 3
      - ( 16 * x3 + 24 * x2 + 12 * x + 29 ) * Pi2 / 36
      - 2 * ( 10 * x2 - 3 * x + 7 ) * zeta3
      - ( 2568 * x2 - 1583 * x - 1331 ) / 54
      + 56. / 27 / x;
    // TR * TR part
    const double a03 =
      - ( 2 * x2 - 2 * x + 1 ) * ( lnx2 + ln1mx2 ) / 3
      + 2 * ( 2 * x2 - 2 * x + 1 ) * lnx * ln1mx
      - ( 128 * x5 - 320 * x4 + 160 * x3 + 40 * x2 - 160 * x + 50 ) * lnx / 45
      + ( 128 * x5 - 320 * x4 + 160 * x3 + 120 * x2 - 240 * x + 102 ) * ln1mx / 45
      + ( 2 * x2 - 2 * x + 1 ) * Pi2 / 3
      + ( 384 * x4 - 768 * x3 + 568 * x2 - 184 * x - 280 ) / 135;
    // TR * TR * _nf part
    const double a04 =
      - ( 2 * x2 - 2 * x + 1 ) * pow(lnx + ln1mx, 2) / 3
      - 2 * ( 4 * x2 - 4 * x + 5 ) * ( lnx + ln1mx ) / 9
      + ( 2 * x2 - 2 * x + 1 ) * Pi2 / 3
      - ( 88 * x2 - 88 * x + 56 ) / 27;
    return 4 * ( CF * TR * a01 + CA * TR * a02 + TR * TR * a03 + TR * TR * _nf * a04 );
  }

  //_________________________________________________________________________________
  ATS2gH_L::ATS2gH_L(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double ATS2gH_L::Regular(double const& x) const
  {
    const double x2     = x * x;
    const double S11mx  = dilog(-x);
    const double S11x   = dilog(x);
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double ln1px  = log(1 + x);
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    // CF * TR part
    const double a01 =
      2 * ( 4 * x2 - 6 * x + 3 ) * S11x
      - ( 4 * x2 - 2 * x + 1 ) * lnx2 / 2
      + 6 * ( 2 * x2 - 2 * x + 1 ) * ln1mx * lnx
      - 3 * ( 2 * x2 - 2 * x + 1 ) * ln1mx2
      + ( 8 * x - 3 ) * lnx / 2
      - ( 4 * x + 1 ) * ln1mx
      - ( 10 * x2 - 13 * x + 8 ) / 2
      + 2 * Pi2 * x2 / 3;
    // CA * TR part
    const double a02 =
      - 8 * ( 2 * x2 - 2 * x + 1 ) * S11x
      - 2 * ( 2 * x2 + 2 * x + 1 ) * S11mx
      + ( 6 * x + 1 ) * lnx2
      - 4 * ( 2 * x2 - 2 * x + 1 ) * lnx * ln1mx
      - 2 * ( 2 * x2 + 2 * x + 1 ) * lnx * ln1px
      + ( 2 * x2 - 2 * x + 1 ) * ln1mx2
      - 2 * ( 2 * x2 + 17 * x + 2 ) * lnx / 3
      + ( 10 * x2 - 10 * x + 11 ) * ln1mx / 3
      - 2 * Pi2 * x / 3
      + ( 178 * x2 - 95 * x + 13 ) / 9
      - 20. / 9 / x;
    // TR * TR part
    const double a03 = - 4 * ( 2 * x2 - 2 * x + 1 ) * ( lnx + ln1mx ) / 3 - 4 * ( 4 * x2 - 4 * x + 5 ) / 9;
    // TR * TR * _nf part
    const double a04 = - 4 * ( 2 * x2 - 2 * x + 1 ) * ( lnx + ln1mx ) / 3 - 4 * ( 4 * x2 - 4 * x + 5 ) / 9;
    return 4 * ( CF * TR * a01 + CA * TR * a02 + TR * TR * a03 + TR * TR * _nf * a04 );
  }

  //_________________________________________________________________________________
  ATS2gH_L2::ATS2gH_L2(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double ATS2gH_L2::Regular(double const& x) const
  {
    const double x2    = x * x;
    const double ln1mx = log(1 - x);
    const double lnx   = log(x);
    // CF * TR part
    const double a01 = - ( 4 * x2 - 2 * x + 1 ) * lnx / 2 + x - 1. / 4 + ( 2 * x2 - 2 * x + 1 ) * ln1mx;
    // CA * TR part
    const double a02 = ( 4 * x + 1 ) * lnx + ( 2 * x2 - 2 * x + 1 ) * ln1mx - ( 9 * x2 - 2 * x - 14 ) / 6 + 2. / 3 / x;
    // TR * TR part
    const double a03 = - 2 * ( 2 * x2 - 2 * x + 1 ) / 3;
    // TR * TR * _nf part
    const double a04 = - 2 * ( 2 * x2 - 2 * x + 1 ) / 3;
    return 4 * ( CF * TR * a01 + CA * TR * a02 + TR * TR * a03 + TR * TR * _nf * a04 );
  }

  //_________________________________________________________________________________
  ATS2qH_0::ATS2qH_0():
    Expression()
  {
  }
  double ATS2qH_0::Regular(double const& x) const
  {
    const double x2    = x * x;
    const double S11x  = dilog(x);
    const double S21x  = wgplg(2,1,x);
    const double ln1mx = log(1 - x);
    const double lnx   = log(x);
    const double lnx2  = lnx * lnx;
    const double lnx3  = lnx2 * lnx;
    // CF * TR part
    const double a01 =
      ( 2 * ( 1 + x ) * lnx + ( 1 - x ) * ( 4 * x2 + 7 * x + 4 ) / 3 / x ) * ( S11x + ln1mx * lnx )
      + 4 * ( 1 + x ) * ( S21x - lnx * S11x + lnx3 / 24 - ln1mx * lnx2 / 2 - zeta3 )
      - ( 15 + 27 * x + 8 * x2 ) * lnx2 / 12
      + ( 16. / 3 + 56 * x / 3 + 56 * x2 / 9 ) * lnx
      + 7 * ( 1 - x ) * ( 16 + 133 * x + 88 * x2 ) / 54 / x;
    return 8 * CF * TR * a01;
  }

  //_________________________________________________________________________________
  ATS2qH_L::ATS2qH_L():
    Expression()
  {
  }
  double ATS2qH_L::Regular(double const& x) const
  {
    const double x2   = x * x;
    const double lnx  = log(x);
    const double lnx2 = lnx * lnx;
    // CF * TR part
    const double a01 = ( 1 + x ) * lnx2 - ( 8 * x2 + 27 * x + 15 ) * lnx / 3 - 4 * ( 1 - x ) * ( 14 * x2 + 23 * x + 5 ) / 9 / x;
    return 8 * CF * TR * a01;
  }

  //_________________________________________________________________________________
  ATS2qH_L2::ATS2qH_L2():
    Expression()
  {
  }
  double ATS2qH_L2::Regular(double const& x) const
  {
    const double x2  = x * x;
    const double lnx = log(x);
    // CF * TR part
    const double a01 = ( 1 + x ) * lnx + ( 1 - x ) * ( 4 * x2 + 7 * x + 4 ) / 6 / x;
    return 8 * CF * TR * a01;
  }

  //_________________________________________________________________________________
  ATS2Hg_0::ATS2Hg_0():
    Expression()
  {
  }
  double ATS2Hg_0::Regular(double const& x) const
  {
    const double x2     = x * x;
    const double x3     = x2 * x;
    const double S11mx  = dilog(-x);
    const double S11x   = dilog(x);
    const double S21mx  = wgplg(2,1,-x);
    const double S21x   = wgplg(2,1,x);
    const double S12mx  = wgplg(1,2,-x);
    const double S12x   = wgplg(1,2,x);
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double ln1mx3 = ln1mx2 * ln1mx;
    const double ln1px  = log(1 + x);
    const double ln1px2 = ln1px * ln1px;
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    const double lnx3   = lnx2 * lnx;
    // CF * CF part
    const double a01 =
      ( 1 + pow(1 - x, 2) ) * ( 12 * lnx2 * ln1mx - 9 * lnx * ln1mx2 + ln1mx3 - 3 * Pi2 * ln1mx + 6 * S12x ) / 6 / x
      + ( x - 2 ) * lnx3 / 12
      - ( x - 2 ) * Pi2 * lnx / 3
      - ( x - 2 ) * lnx * S11x
      + 2 * ( 5 * x2 - 10 * x + 8 ) * S21x / x
      - 2 * ( 5 * x2 - 10 * x + 8 ) * zeta3 / x
      - ( x - 40 ) * lnx2 / 8
      + ( 3 * x2 - 32 * x + 32 ) * lnx * ln1mx / 2 / x
      + ( 4 * x - 5 ) * ln1mx2 / 2 / x
      - ( 3 * x2 - 12 * x + 4 ) * Pi2 / 6 / x
      + ( 7 * x2 - 40 * x + 32 ) * S11x / 2 / x
      - 3 * ( 13 * x - 27 ) * lnx / 4
      - ( 17 * x - 16 ) * ln1mx / 2 / x
      + ( 47 * x2 - 116 * x + 76 ) / 4 / x;
    // CA * CF part
    const double a02 =
      ( 1 + pow(1 - x, 2) ) * ( 12 * lnx * ln1mx2 - 33 * lnx2 * ln1mx - ln1mx3 + 3 * Pi2 * ln1mx - 6 * S12x ) / 6 / x
      + ( 1 + pow(1 + x, 2) ) * ( 15 * lnx2 * ln1px - 6 * lnx * ln1px2 + 6 * lnx * S11mx - Pi2 * ln1px
                                  - 12 * ln1px * S11mx + 18 * S21mx - 12 * S12mx ) / 6 / ( - x )
      + ( 33 * x2 + 26 * x + 40 ) * lnx3 / 6 / x
      + 4 * ( 2 * x - 1 ) * Pi2 * lnx / 3 / x
      + ( x2 + 10 * x - 2 ) * lnx * S11x / x
      - ( 11 * x2 + 2 * x + 14 ) * S21x / x
      + ( 11 * x2 - 8 * x + 14 ) * zeta3 / x
      - ( 24 * x3 + 15 * x2 + 24 * x - 308 ) * lnx2 / 12 / x
      + ( 4 * x3 - 3 * x2 + 60 * x - 70 ) * lnx * ln1mx / 3 / x
      - pow(x + 2, 2) * lnx * ln1px / x
      + ( x2 - 8 * x + 9 ) * ln1mx2 / 4 / x
      - ( 16 * x3 + 9 * x2 + 72 * x - 76 ) * Pi2 / 36 / x
      - pow(x + 2, 2) * S11mx / x
      + ( 8 * x3 - 15 * x2 + 96 * x - 116 ) * S11x / 6 / x
      - ( 64 * x3 + 228 * x2 + 897 * x - 426 ) * lnx / 18 / x
      + ( x2 + 8 * x - 8 ) * ln1mx / 2 / x
      + ( 340 * x3 + 693 * x2 - 360 * x - 646 ) / 54 / x;
    return 8 * ( CF * CF * a01 + CA * CF * a02 );
  }

  //_________________________________________________________________________________
  ATS2Hg_L::ATS2Hg_L():
    Expression()
  {
  }
  double ATS2Hg_L::Regular(double const& x) const
  {
    const double x2     = x * x;
    const double x3     = x2 * x;
    const double S11mx  = dilog(-x);
    const double S11x   = dilog(x);
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double ln1px  = log(1 + x);
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    // CF * TR part
    const double a01 = 2 * ( 1 + pow(1 - x, 2) ) * ( 2 * lnx + 1 ) / 3 / x;
    // CF * CF part
    const double a02 =
      - ( 1 + pow(1 - x, 2) ) * ( 12 * lnx * ln1mx - 3 * ln1mx2 + 2 * Pi2 + 12 * S11x ) / 3 / x
      + ( x - 2 ) * lnx2 / 2
      + ( x - 16 ) * lnx / 2
      - 4 * ( 1 - x ) * ln1mx / x
      + ( 12 * x2 - 17 * x + 10 ) / 2 / x;
    // CA * CF part
    const double a03 =
      ( 1 + pow(1 - x, 2) ) * ( 6 * lnx * ln1mx - ln1mx2 + 4 * S11x ) / x
      - 2 * ( 1 + pow(1 + x, 2) ) * ( lnx * ln1px + S11mx ) / ( - x )
      - ( 7 * x2 + 6 * x + 8 ) * lnx2 / x
      + 2 * ( x2 - x + 2 ) * Pi2 / 3 / x
      + ( 8 * x3 + 9 * x2 + 24 * x - 74 ) * lnx / 3 / x
      + 4 * ( 1 - x ) * ln1mx / x
      - ( 2 * x3 + 3 * x2 - 57 * x + 49 ) / 3 / x;
    return 8 * ( CF * TR * a01 + CF * CF * a02 + CA * CF * a03 );
  }

  //_________________________________________________________________________________
  ATS2Hg_L2::ATS2Hg_L2():
    Expression()
  {
  }
  double ATS2Hg_L2::Regular(double const& x) const
  {
    const double x2    = x * x;
    const double ln1mx = log(1 - x);
    const double lnx   = log(x);
    // CF * TR part
    const double a01 = - 2 * ( 1 + pow(1 - x, 2) ) / 3 / x;
    // CF * CF part
    const double a02 = ( 1 + pow(1 - x, 2) ) * ln1mx / x - ( x - 2 ) * lnx / 2 - ( x - 4 ) / 4;
    // CA * CF part
    const double a03 =
      - ( 1 + pow(1 - x, 2) ) * ln1mx / x + 2 * ( x2 + x + 1 ) * lnx / x + ( 1 - x ) * ( 4 * x2 + 7 * x + 31 ) / 6 / x;
    return 8 * ( CF * TR * a01 + CF * CF * a02 + CA * CF * a03 );
  }

  //_________________________________________________________________________________
  ATPS2Hq_0::ATPS2Hq_0():
    Expression()
  {
  }
  double ATPS2Hq_0::Regular(double const& x) const
  {
    const double x2     = x * x;
    const double x3     = x2 * x;
    const double S111mx = dilog(1 - x);
    const double S121mx = wgplg(1,2,1 - x);
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    const double lnx3   = lnx2 * lnx;
    // CF * TR part
    const double a01 =
      - 13 * ( x + 1 ) * lnx3 / 6
      - ( x + 1 ) * Pi2 * lnx / 3
      - 2 * ( x + 1 ) * lnx * S111mx
      - 4 * ( x + 1 ) * S121mx
      + ( 24 * x3 + 51 * x2 - 21 * x - 32 ) * lnx2 / 12 / x
      - ( 1 - x ) * ( 4 * x2 + 7 * x + 4 ) * Pi2 / 18 / x
      - ( 1 - x ) * ( 4 * x2 + 7 * x + 4 ) * S111mx / 3 / x
      + ( 20 * x3 + 87 * x2 + 165 * x - 36 ) * lnx / 9 / x
      + ( 1 - x ) * ( 400 * x2 + 931 * x + 112 ) / 54 / x;
    return 8 * CF * TR * a01;
  }

  //_________________________________________________________________________________
  ATPS2Hq_L::ATPS2Hq_L():
    Expression()
  {
  }
  double ATPS2Hq_L::Regular(double const& x) const
  {
    const double x2   = x * x;
    const double x3   = x2 * x;
    const double lnx  = log(x);
    const double lnx2 = lnx * lnx;
    // CF * TR part
    const double a01 =
      3 * ( x + 1 ) * lnx2 - ( 8 * x3 + 15 * x2 - 3 * x - 8 ) * lnx / 3 / x - ( 1 - x ) * ( 2 * x2 + 5 * x - 2 ) / x;
    return 8 * CF * TR * a01;
  }

  //_________________________________________________________________________________
  ATPS2Hq_L2::ATPS2Hq_L2():
    Expression()
  {
  }
  double ATPS2Hq_L2::Regular(double const& x) const
  {
    const double x2  = x * x;
    const double lnx = log(x);
    // CF * TR part
    const double a01 = - ( x + 1 ) * lnx - ( 1 - x ) * ( 4 * x2 + 7 * x + 4 ) / 6 / x;
    return 8 * CF * TR * a01;
  }

  //_________________________________________________________________________________
  ATS2HH_0::ATS2HH_0(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double ATS2HH_0::Regular(double const& x) const
  {
    // Steep at large x: bisection can reach x = 1 by rounding
    if (x >= 1)
      return 0;

    const double omx    = 1 - x;
    const double x2     = x * x;
    const double x3     = x2 * x;
    const double x4     = x3 * x;
    const double x5     = x4 * x;
    const double x6     = x5 * x;
    const double x7     = x6 * x;
    const double x8     = x7 * x;
    const double x9     = x8 * x;
    const double S11mx  = dilog(-x);
    const double S11x   = dilog(x);
    const double S211mx = wgplg(2,1,1 - x);
    const double S21mx  = wgplg(2,1,-x);
    const double S21x   = wgplg(2,1,x);
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double ln1mx3 = ln1mx2 * ln1mx;
    const double ln1px  = log(1 + x);
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    const double lnx3   = lnx2 * lnx;
    // CF * CF part
    const double a01 =
      ( 1 + x2 ) * ( 8 * S21mx - 4 * S11mx * lnx + 9 * ln1mx * lnx2 / 2 + Pi2 * lnx / 6 ) / ( 1 - x )
      + 2 * ( 1 + 7 * x2 ) * S21x / ( 1 - x )
      - 4 * zeta3 / ( 1 - x )
      - ( 7 - x2 ) * ( S211mx + S11x * ln1mx ) / ( 1 - x )
      - 8 * x2 * S11x * lnx / ( 1 - x )
      - ( 9 * x2 + 7 ) * lnx3 / 12 / ( 1 - x )
      - ( 17 * x2 + 25 ) * ln1mx2 * lnx / 2 / ( 1 - x )
      - 4 * ( 1 + x ) * ln1mx3
      - 8 * x * ( 1 + x ) * S11mx / ( 1 - x )
      - ( 21 * x2 + 22 * x - 22 ) * S11x / 3 / ( 1 - x )
      + ( 33 * x4 - 40 * x3 + 3 * x2 - 18 * x + 6 ) * lnx2 / 12 / pow(1 - x, 3)
      - ( 21 * x2 + 46 * x - 13 ) * ln1mx * lnx / 3 / ( 1 - x )
      - 8 * x * ( 1 + x ) * ln1px * lnx / ( 1 - x )
      - 2 * ( x + 6 ) * ln1mx2
      - ( 3 * x2 - 5 ) * Pi2 * ln1mx / 2 / ( 1 - x )
      - ( 63 * x4 - 144 * x3 + 40 * x2 - 32 * x + 9 ) * lnx / 6 / pow(1 - x, 2) / ( 1 + x )
      + ( 16 * x - 5 ) * ln1mx / 2
      + ( 3 * x2 - 10 * x + 6 ) * Pi2 / 6 / ( 1 - x )
      + ( 21 * x2 - 26 * x + 45 ) / 6 / ( 1 - x );
    // CA * CF part
    const double a02 =
      ( 1 + x2 ) * ( - 5 * S21x
                     - 4 * S21mx
                     - S211mx
                     + lnx3 / 4
                     + S11x * ( 2 * lnx + ln1mx )
                     + 2 * S11mx * lnx
                     - ln1mx * lnx2
                     + ln1mx2 * lnx
                     + Pi2 * lnx / 6 ) / ( 1 - x )
      - ( 5 * x2 - 13 ) * zeta3 / 2 / ( 1 - x )
      + Pi2 * ( x2 - 3 ) * ln1mx / 6 / ( 1 - x )
      + ( 33 * x2 - 2 * x + 8 ) * S11x / 6 / ( 1 - x )
      + 4 * x * ( 1 + x ) * S11mx / ( 1 - x )
      - ( 2 * x2 + 4 * x + 7 ) * ln1mx * lnx / 3 / ( 1 - x )
      - ( 13 * x4 - 18 * x3 + 2 * x2 - 2 * x - 11 ) * lnx2 / 24 / pow(1 - x, 3)
      + 4 * x * ( 1 + x ) * ln1px * lnx / ( 1 - x )
      - ( 41 * x + 47 ) * ln1mx2 / 12
      - ( 6 * x2 - 4 * x + 3 ) * Pi2 / 12 / ( 1 - x )
      + ( 173 * x - 37 ) * ln1mx / 18
      + ( 43 * x4 - 159 * x3 + 96 * x2 - 105 * x + 29 ) * lnx / 18 / pow(1 - x, 2) / ( 1 + x )
      + ( 2 * x2 - 39 * x - 53 ) / 27 / ( 1 - x );
    // Terms of the CF * TR part with large cancellations for x -> 1, expanded
    // in 1 - x close to the endpoint.
    const double b03 = ( omx > 0.05 ?
                         ( 20 * x9 + 45 * x7 + 40 * x8 - 339 * x6 - 215 * x5
                           - 345 * x2 + 921 * x4 - 457 * x3 + 159 * x + 43 ) * lnx / 9 / pow(1 + x, 3) / pow(1 - x, 4)
                         + ( 400 * x7 + 93 * x6 - 1970 * x5 + 963 * x4 + 1396 * x3
                             - 765 * x2 - 1170 * x + 669 ) / 54 / pow(1 + x, 2) / pow(1 - x, 3) :
                         ( - 142. / 27 + omx * ( 701. / 270 + omx * ( - 53. / 18 + omx * ( 851. / 1890
                                                                                           + omx * ( 3067. / 3780 + omx * ( 1592. / 2835 + omx * ( 1571. / 5670 + omx * ( 7961. / 124740
                                                                                                                            + omx * ( - 97. / 1320 + omx * ( - 24923. / 162162
                                                                                                                              + omx * ( - 79619. / 405405 ) ) ) ) ) ) ) ) ) ) ) );
    // CF * TR part
    const double a03 =
      ( 1 + x ) * ( - 8 * S21x - 16 * S21mx + 4 * lnx * ( 2 * S11mx + S11x ) + lnx3 / 6 - 4 * zeta3 )
      + 4 * ( x - 1 ) * ( x2 + 4 * x + 1 ) * ( 2 * S11mx + S11x + ln1mx * lnx + 2 * ln1px * lnx ) / 3 / x
      + ( 8 * x3 + 17 * x2 - 12 * x - 17 ) * lnx2 / 12 / ( 1 - x )
      + 56. / 27 / x
      + b03;
    // CF * TR * _nf part
    const double a04 =
      ( 1 + x2 ) * ( 4 * ln1mx * lnx / 3 - lnx2 / 6 ) / ( 1 - x )
      + 4 * ( 1 + x ) * ln1mx2 / 3
      - ( 5 * x2 - 12 * x + 5 ) * lnx / 9 / ( 1 - x )
      - 16 * ( 2 * x - 1 ) * ln1mx / 9
      + ( 19 * x - 23 ) / 27;
    return 4 * ( CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04 );
  }
  double ATS2HH_0::Singular(double const& x) const
  {
    // Steep at large x: bisection can reach x = 1 by rounding
    if (x >= 1)
      return 0;

    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double ln1mx3 = ln1mx2 * ln1mx;
    // CF * CF part
    const double a01 = - 4 - 4 * Pi2 / 3 + 16 * zeta3 + ( - 4 - 8 * Pi2 / 3 ) * ln1mx + 12 * ln1mx2 + 8 * ln1mx3;
    // CA * CF part
    const double a02 = 55. / 27 + Pi2 / 3 - 9 * zeta3 + ( - 68. / 9 + 2 * Pi2 / 3 ) * ln1mx + 22 * ln1mx2 / 3;
    // CF * TR part
    const double a03 = 56. / 27;
    // CF * TR * _nf part
    const double a04 = 4. / 27 + 16 * ln1mx / 9 - 8 * ln1mx2 / 3;
    return 4 * ( CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04 ) / ( 1 - x );
  }
  double ATS2HH_0::Local(double const& x) const
  {
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double ln1mx3 = ln1mx2 * ln1mx;
    const double ln1mx4 = ln1mx3 * ln1mx;
    // CF * CF part
    const double a01 =
      241. / 32
      + 7 * Pi2 / 12
      - 2 * Pi2 * log(2)
      - 5 * Pi2 * Pi2 / 36
      + 13 * zeta3 / 2
      + ( - 4 - 4 * Pi2 / 3 + 16 * zeta3 ) * ln1mx
      + ( - 4 - 8 * Pi2 / 3 ) * ln1mx2 / 2
      + 12 * ln1mx3 / 3
      + 8 * ln1mx4 / 4;
    // CA * CF part
    const double a02 =
      1141. / 288
      + 41 * Pi2 / 54
      + Pi2 * log(2)
      + Pi2 * Pi2 / 36
      - zeta3 / 2
      + ( 55. / 27 + Pi2 / 3 - 9 * zeta3 ) * ln1mx
      + ( - 68. / 9 + 2 * Pi2 / 3 ) * ln1mx2 / 2
      + 22 * ln1mx3 / 3 / 3;
    // CF * TR part
    const double a03 = 3139. / 648 - Pi2 / 3 + 2 * zeta3 / 3 + 56 * ln1mx / 27;
    // CF * TR * _nf part
    const double a04 = - 173. / 72 - 8 * Pi2 / 27 - 2 * zeta3 + 4 * ln1mx / 27 + 16 * ln1mx2 / 9 / 2 - 8 * ln1mx3 / 3 / 3;
    return 4 * ( CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04 );
  }

  //_________________________________________________________________________________
  ATS2HH_L::ATS2HH_L(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double ATS2HH_L::Regular(double const& x) const
  {
    // Steep at large x: bisection can reach x = 1 by rounding
    if (x >= 1)
      return 0;

    const double x2     = x * x;
    const double x3     = x2 * x;
    const double S11x   = dilog(x);
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    // CF * CF part
    const double a01 =
      ( 1 + x ) * ( 2 * S11x - Pi2 )
      - ( 3 + 5 * x2 ) * lnx2 / 2 / ( 1 - x )
      + 6 * ( 1 + x2 ) * ln1mx * lnx / ( 1 - x )
      + ( 4 * x2 + 4 * x - 1 ) * lnx / ( 1 - x )
      + 6 * ( 1 + x ) * ln1mx2
      + ( 11 + 3 * x ) * ln1mx
      + ( 9 * x - 11 ) / 2;
    // CA * CF part
    const double a02 =
      ( 1 + x2 ) * lnx2 / 2 / ( 1 - x )
      + ( 17 + 5 * x2 ) * lnx / 6 / ( 1 - x )
      + 11 * ( 1 + x ) * ln1mx / 3
      + Pi2 * ( 1 + x ) / 6
      + ( 43 - 77 * x ) / 9;
    // CF * TR part
    const double a03 =
      ( 1 + x ) * lnx2
      + ( 8 * x3 + 17 * x2 - 12 * x - 17 ) * lnx / 3 / ( 1 - x )
      - 4 * ( 1 + x ) * ln1mx / 3
      + ( 56 * x2 + 52 * x - 80 ) / 9
      - 20. / 9 / x;
    // CF * TR * _nf part
    const double a04 = - 2 * ( 1 + x2 ) * lnx / 3 / ( 1 - x ) - 4 * ( 1 + x ) * ln1mx / 3 + ( 16 * x - 8 ) / 9;
    return 4 * ( CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04 );
  }
  double ATS2HH_L::Singular(double const& x) const
  {
    // Steep at large x: bisection can reach x = 1 by rounding
    if (x >= 1)
      return 0;

    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    // CF * CF part
    const double a01 = 1 + 4 * Pi2 / 3 - 14 * ln1mx - 12 * ln1mx2;
    // CA * CF part
    const double a02 = 34. / 9 - Pi2 / 3 - 22 * ln1mx / 3;
    // CF * TR part
    const double a03 = - 8. / 9 + 8 * ln1mx / 3;
    // CF * TR * _nf part
    const double a04 = - 8. / 9 + 8 * ln1mx / 3;
    return 4 * ( CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04 ) / ( 1 - x );
  }
  double ATS2HH_L::Local(double const& x) const
  {
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double ln1mx3 = ln1mx2 * ln1mx;
    // CF * CF part
    const double a01 = 27. / 8 + Pi2 / 6 - 2 * zeta3 + ( 1 + 4 * Pi2 / 3 ) * ln1mx - 14 * ln1mx2 / 2 - 12 * ln1mx3 / 3;
    // CA * CF part
    const double a02 = 35. / 8 + 11 * Pi2 / 18 - 3 * zeta3 + ( 34. / 9 - Pi2 / 3 ) * ln1mx - 22 * ln1mx2 / 3 / 2;
    // CF * TR part
    const double a03 = - 3. / 2 - 2 * Pi2 / 9 - 8 * ln1mx / 9 + 8 * ln1mx2 / 3 / 2;
    // CF * TR * _nf part
    const double a04 = - 3. / 2 - 2 * Pi2 / 9 - 8 * ln1mx / 9 + 8 * ln1mx2 / 3 / 2;
    return 4 * ( CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04 );
  }

  //_________________________________________________________________________________
  ATS2HH_L2::ATS2HH_L2(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double ATS2HH_L2::Regular(double const& x) const
  {
    const double x2    = x * x;
    const double ln1mx = log(1 - x);
    const double lnx   = log(x);
    // CF * CF part
    const double a01 = - ( 1 + 3 * x2 ) * lnx / 2 / ( 1 - x ) - 2 * ( 1 + x ) * ln1mx - ( 5 + x ) / 2;
    // CA * CF part
    const double a02 = - 11 * ( 1 + x ) / 12;
    // CF * TR part
    const double a03 = ( 1 + x ) * lnx - ( 4 * x2 + x - 5 ) / 6 + 2. / 3 / x;
    // CF * TR * _nf part
    const double a04 = ( 1 + x ) / 3;
    return 4 * ( CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04 );
  }
  double ATS2HH_L2::Singular(double const& x) const
  {
    const double ln1mx = log(1 - x);
    // CF * CF part
    const double a01 = 3 + 4 * ln1mx;
    // CA * CF part
    const double a02 = 11. / 6;
    // CF * TR part
    const double a03 = - 2. / 3;
    // CF * TR * _nf part
    const double a04 = - 2. / 3;
    return 4 * ( CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04 ) / ( 1 - x );
  }
  double ATS2HH_L2::Local(double const& x) const
  {
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    // CF * CF part
    const double a01 = 9. / 8 - Pi2 / 3 + 3 * ln1mx + 4 * ln1mx2 / 2;
    // CA * CF part
    const double a02 = 11. / 8 + 11 * ln1mx / 6;
    // CF * TR part
    const double a03 = - 1. / 2 - 2 * ln1mx / 3;
    // CF * TR * _nf part
    const double a04 = - 1. / 2 - 2 * ln1mx / 3;
    return 4 * ( CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04 );
  }

  //_________________________________________________________________________________
  ATS2HHb_0::ATS2HHb_0():
    Expression()
  {
  }
  double ATS2HHb_0::Regular(double const& x) const
  {
    const double x2     = x * x;
    const double x3     = x2 * x;
    const double x4     = x3 * x;
    const double x5     = x4 * x;
    const double S11mx  = dilog(-x);
    const double S11x   = dilog(x);
    const double S21mx  = wgplg(2,1,-x);
    const double S21x   = wgplg(2,1,x);
    const double S12mx  = wgplg(1,2,-x);
    const double ln1mx  = log(1 - x);
    const double ln1px  = log(1 + x);
    const double ln1px2 = ln1px * ln1px;
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    const double lnx3   = lnx2 * lnx;
    // CF * TR part
    const double a01 =
      ( 1 + x ) * ( 4 * lnx * S11x + 8 * lnx * S11mx - 8 * S21x - 16 * S21mx + lnx3 / 6 - 4 * zeta3 )
      + 4 * ( x - 1 ) * ( x2 + 4 * x + 1 ) * ( S11x + 2 * S11mx + ln1mx * lnx + 2 * ln1px * lnx ) / 3 / x
      - ( 8 * x2 + 27 * x + 15 ) * lnx2 / 12
      + ( 20 * x5 + 147 * x4 + 489 * x3 + 713 * x2 + 351 * x + 48 ) * lnx / 9 / pow(1 + x, 3)
      - ( 400 * x4 + 1331 * x3 + 499 * x2 - 963 * x - 819 ) / 54 / pow(1 + x, 2)
      + 56. / 27 / x;
    // CF * ( CF - CA / 2 ) part
    const double a02 =
      ( 1 + x2 ) * ( 4 * S21x - 2 * S21mx + 12 * S12mx + lnx3 / 2 - 2 * lnx * S11x - 2 * lnx * S11mx
                     + 12 * ln1px * S11mx - 3 * ln1px * lnx2 + 6 * ln1px2 * lnx - 2 * Pi2 * lnx / 3
                     - 7 * zeta3 + Pi2 * ln1px ) / ( 1 + x )
      - 4 * ( 3 * x4 + 8 * x3 + 12 * x2 + 12 * x + 1 ) * ( S11x + ln1mx * lnx ) / 3 / pow(1 + x, 3)
      + 2 * ( 3 * x2 - 10 * x - 1 ) * ( S11mx + ln1px * lnx ) / 3 / ( 1 + x )
      - x * ( 3 * x3 + x2 - 3 * x + 3 ) * lnx2 / 3 / pow(1 + x, 3)
      + ( 15 * x4 + 36 * x3 - 30 * x2 - 28 * x - 9 ) * lnx / 6 / pow(1 + x, 3)
      + ( 15 * x4 + 28 * x3 + 30 * x2 + 36 * x + 3 ) * Pi2 / 18 / pow(1 + x, 3)
      + ( 45 * x3 + 29 * x2 - 29 * x - 45 ) / 6 / pow(1 + x, 2);
    return 4 * ( CF * TR * a01 + CF * ( CF - CA / 2 ) * a02 );
  }

  //_________________________________________________________________________________
  ATS2HHb_L::ATS2HHb_L():
    Expression()
  {
  }
  double ATS2HHb_L::Regular(double const& x) const
  {
    const double x2    = x * x;
    const double S11mx = dilog(-x);
    const double ln1px = log(1 + x);
    const double lnx   = log(x);
    const double lnx2  = lnx * lnx;
    // CF * TR part
    const double a01 = ( 1 + x ) * lnx2 - ( 8 * x2 + 27 * x + 15 ) * lnx / 3 + ( 56 * x2 + 36 * x - 72 ) / 9 - 20. / 9 / x;
    // CF * ( CF - CA / 2 ) part
    const double a02 =
      ( 1 + x2 ) * ( - 4 * S11mx + lnx2 - 4 * ln1px * lnx - Pi2 / 3 ) / ( 1 + x ) + 2 * ( 1 + x ) * lnx + 4 * ( 1 - x );
    return 4 * ( CF * TR * a01 + CF * ( CF - CA / 2 ) * a02 );
  }

  //_________________________________________________________________________________
  ATS2HHb_L2::ATS2HHb_L2():
    Expression()
  {
  }
  double ATS2HHb_L2::Regular(double const& x) const
  {
    const double x2  = x * x;
    const double lnx = log(x);
    // CF * TR part
    const double a01 = ( 1 + x ) * lnx - ( 4 * x2 + 3 * x - 3 ) / 6 + 2. / 3 / x;
    return 4 * CF * TR * a01;
  }
}
