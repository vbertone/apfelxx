//
// APFEL++ 2017
//
// Author: Valerio Bertone: valerio.bertone@cern.ch
//

#include "apfel/matchingconditions_sl.h"
#include "apfel/constants.h"
#include "apfel/specialfunctions.h"
#include "apfel/integrator.h"

namespace apfel
{
  //_________________________________________________________________________________
  AS1Hg_L::AS1Hg_L():
    Expression()
  {
  }
  double AS1Hg_L::Regular(double const& x) const
  {
    return 4 * TR * ( x * x + ( 1 - x ) * ( 1 - x ) );
  }

  //_________________________________________________________________________________
  AS1ggH_L::AS1ggH_L():
    Expression()
  {
  }
  double AS1ggH_L::Local(double const&) const
  {
    return - 4 * TR / 3.;
  }

  //_________________________________________________________________________________
  AS1HH_L::AS1HH_L():
    Expression()
  {
  }
  double AS1HH_L::Singular(double const& x) const
  {
    return 2 * CF * ( 1 + pow(x, 2) ) / ( 1 - x );
  }
  double AS1HH_L::Local(double const& x) const
  {
    return CF * ( x * ( 2 + x ) + 4 * log(1 - x) );
  }

  //_________________________________________________________________________________
  AS1HH_0::AS1HH_0():
    Expression()
  {
  }
  double AS1HH_0::Singular(double const& x) const
  {
    return 2 * CF * ( 1 + pow(x, 2) ) * ( - 1 - 2 * log(1 - x) ) / ( 1 - x );
  }
  double AS1HH_0::Local(double const& x) const
  {
    return 4 * CF * x - 2 * CF * log(1 - x) * ( - 1 + x * ( 2 + x ) + 2 * log(1 - x) );
  }

  //_________________________________________________________________________________
  AS1gH_L::AS1gH_L():
    Expression()
  {
  }
  double AS1gH_L::Regular(double const& x) const
  {
    return 2 * CF * ( 1 + pow(1 - x, 2) ) / x;
  }

  //_________________________________________________________________________________
  AS1gH_0::AS1gH_0():
    Expression()
  {
  }
  double AS1gH_0::Regular(double const& x) const
  {
    return 2 * CF * ( 1 + pow(1 - x, 2) ) * ( - 1 - 2 * log(x) ) / x;
  }

  //_________________________________________________________________________________
  APS2Hq_0::APS2Hq_0():
    Expression()
  {
  }
  double APS2Hq_0::Regular(double const& x) const
  {
    const double lnx    = log(x);
    const double x2     = x * x;
    const double Li21mx = dilog(1 - x);
    const double S121mx = wgplg(1,2,1 - x);
    const double a0 =
      ( 1 + x ) * ( 32 * S121mx + 16 * lnx * Li21mx - 16 * zeta2 * lnx - 4 * pow(lnx,3) / 3 )
      + ( 32 / 3. / x + 8 - 8 * x - 32 * x2 / 3 ) * ( Li21mx - zeta2 )
      + ( 2 + 10 * x + 16 * x2 / 3 ) * lnx * lnx - ( 56 / 3. + 88 * x / 3 + 448 * x2 / 9 ) * lnx
      - 448 / 27. / x - 4 / 3. - 124 * x / 3 + 1600 * x2 / 27;
    return CF * TR * a0;
  }

  //_________________________________________________________________________________
  APS2Hq_L::APS2Hq_L():
    Expression()
  {
  }
  double APS2Hq_L::Regular(double const& x) const
  {
    const double lnx   = log(x);
    const double lnx2  = lnx * lnx;
    const double x2    = x * x;
    const double omeL1 =
      8 * ( 1 + x ) * lnx2 - ( 8 + 40 * x + 64 * x2 / 3 ) * lnx
      - 160. / 9 / x + 16 - 48 * x + 448 * x2 / 9;
    return - CF * TR * omeL1;
  }

  //_________________________________________________________________________________
  APS2Hq_L2::APS2Hq_L2():
    Expression()
  {
  }
  double APS2Hq_L2::Regular(double const& x) const
  {
    const double lnx   = log(x);
    const double x2    = x * x;
    const double omeL2 = - 8 * ( 1 + x ) * lnx - 16. / 3 / x - 4 + 4 * x + 16 * x2 / 3;
    return CF * TR * omeL2;
  }

  //_________________________________________________________________________________
  AS2Hg_0::AS2Hg_0():
    Expression()
  {
  }
  double AS2Hg_0::Regular(double const& x) const
  {
    const double S121mx = wgplg(1,2,1 - x);
    const double S12mx  = wgplg(1,2,-x);
    const double S211mx = wgplg(2,1,1 - x);
    const double S21mx  = wgplg(2,1,-x);
    const double S111mx = dilog(1 - x);
    const double S11mx  = dilog(-x);

    const double x2     = x * x;
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    const double lnx3   = lnx2 * lnx;
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double ln1mx3 = ln1mx2 * ln1mx;
    const double ln1px  = log(1 + x);
    const double ln1px2 = ln1px * ln1px;

    // CF * TR  part
    const double a01 =
      ( 1 - 2 * x + 2 * x2 ) * ( 8 * zeta3 + 4 * ln1mx3 / 3 - 8 * ln1mx * S111mx
                                 + 8 * zeta2 * lnx - 4 * lnx * ln1mx2 + 2 * lnx3 / 3
                                 - 8 * lnx * S111mx + 8 * S211mx - 24 * S121mx );
    const double b01 =
      - ( 4 + 96 * x - 64 * x2 ) * S111mx
      - ( 4 - 48 * x + 40 * x2 ) * zeta2
      - ( 8 + 48 * x - 24 * x2 ) * lnx * ln1mx
      + ( 4 + 8 * x - 12 * x2 ) * ln1mx2
      - ( 1 + 12 * x - 20 * x2 ) * lnx2
      - ( 52 * x - 48 * x2 ) * ln1mx
      - ( 16 + 18 * x + 48 * x2 ) * lnx
      + 26 - 82 * x + 80 * x2
      + x2 * ( - 16 * zeta2 * lnx + 4 * lnx3 / 3 +  16 * lnx * S111mx +  32 * S121mx );
    // CA * TR  part
    const double a02 =
      ( 1 - 2 * x + 2 * x2 ) * ( - 4 * ln1mx3 / 3 + 8 * ln1mx * S111mx - 8 * S211mx )
      + ( 1 + 2 * x + 2 * x2 ) * ( - 8 * zeta2 * ln1px - 16 * ln1px * S11mx - 8 * lnx * ln1px2
                                   + 4 * lnx2 * ln1px + 8 * lnx * S11mx - 8 * S21mx - 16 * S12mx )
      + ( 16 + 64 * x ) * ( 2 * S121mx + lnx * S111mx )
      - ( 4 + 8 * x ) * lnx3 / 3
      + ( 8 - 32 * x + 16 * x2 ) * zeta3
      - ( 16 + 64 * x ) * zeta2 * lnx;
    const double b02 =
      ( 16 * x + 16 * x2 ) * ( S11mx + lnx * ln1px ) // There is a typo here in the e-Print ( 16 -> 16x )
      + ( 32 / x / 3 + 12 + 64 * x - 272 * x2 / 3 ) * S111mx
      - ( 12 + 48 * x - 260 * x2 / 3 + 32 / x / 3 ) * zeta2
      - 4 * x2 * lnx * ln1mx
      - ( 2 + 8 * x - 10 * x2 ) * ln1mx2
      + ( 2 + 8 * x + 46 * x2 / 3 ) * lnx2
      + ( 4 + 16 * x - 16 * x2 ) * ln1mx
      - ( 56. / 3 + 172 * x / 3 + 1600 * x2 / 9 ) * lnx
      - 448 / x / 27 - 4. / 3 - 628 * x / 3 + 6352 * x2 / 27;
    return TR * ( CF * ( a01 + b01 )  +  CA * ( a02 + b02 ) );
  }

  //_________________________________________________________________________________
  AS2Hg_MSbarMass_0::AS2Hg_MSbarMass_0():
    Expression(),
    _h1(4 * CF),
    _AS2Hg_0(AS2Hg_0{})
  {
  }
  double AS2Hg_MSbarMass_0::Regular(double const& x) const
  {
    return _AS2Hg_0.Regular(x) - 2 * _h1 * 4 * TR * ( pow(x, 2) + pow(1 - x, 2) );
  }

  //_________________________________________________________________________________
  AS2Hg_L::AS2Hg_L():
    Expression()
  {
  }
  double AS2Hg_L::Regular(double const& x) const
  {
    const double x2      = x * x;
    const double lnx     = log(x);
    const double lnx2    = lnx * lnx;
    const double ln1mx   = log(1 - x);
    const double ln1mx2  = ln1mx * ln1mx;
    const double ln1px   = log(1 + x);
    const double S11mx   = dilog(-x);
    const double omeL1p1 =
      CF * TR * ( ( 8 - 16 * x + 16 * x2 ) * ( 2 * lnx * ln1mx - ln1mx2 + 2 * zeta2 )
                  - ( 4 - 8 * x + 16 * x2 ) * lnx2 - 32 * x * ( 1 - x ) * ln1mx
                  - ( 12 - 16 * x + 32 * x2 ) * lnx - 56 + 116 * x - 80 * x2 );
    const double omeL1p2 =
      CA * TR * ( ( 16 + 32 * x + 32 * x2 ) * ( S11mx + lnx * ln1px ) + ( 8 - 16 * x + 16 * x2)
                  * ln1mx2 + ( 8 + 16 * x ) * lnx2 + 32 * x * zeta2 + 32 * x * ( 1 - x ) * ln1mx
                  - ( 8 + 64 * x + 352 * x2 / 3 ) * lnx - 160. / 9 / x + 16 - 200 * x + 1744 * x2 / 9 );
    return - omeL1p1 - omeL1p2;
  }

  //_________________________________________________________________________________
  AS2Hg_MSbarMass_L::AS2Hg_MSbarMass_L():
    Expression(),
    _h1(3 * CF),
    _AS2Hg_L(AS2Hg_L{})
  {
  }
  double AS2Hg_MSbarMass_L::Regular(double const& x) const
  {
    return _AS2Hg_L.Regular(x) - 2 * _h1 * 4 * TR * ( pow(x, 2) + pow(1 - x, 2) );
  }

  //_________________________________________________________________________________
  AS2Hg_L2::AS2Hg_L2():
    Expression()
  {
  }
  double AS2Hg_L2::Regular(double const& x) const
  {
    const double x2      = x * x;
    const double lnx     = log(x);
    const double ln1mx   = log(1 - x);
    const double omeL2p1 =
      CF * TR * ( ( 8 - 16 * x + 16 * x2 ) * ln1mx
                  - ( 4 - 8 * x + 16 * x2 ) * lnx - ( 2 - 8 * x ) );
    const double omeL2p2 =
      CA * TR * ( - ( 8 - 16 * x + 16 * x2 ) * ln1mx - ( 8 + 32 * x ) * lnx
                  - 16. / 3 / x - 4 - 32 * x + 124 * x2 / 3 );
    const double omeL2p3 = TR * TR * ( - 16 * ( x2 + pow(1 - x,2) ) / 3 );
    return omeL2p1 + omeL2p2 + omeL2p3;
  }

  //_________________________________________________________________________________
  ANS2qqH_0::ANS2qqH_0():
    Expression()
  {
  }
  double ANS2qqH_0::Regular(double const& x) const
  {
    const double x2   = x * x;
    const double lnx  = log(x);
    const double lnx2 = lnx * lnx;
    const double a0   =
      ( 1 + x2 ) * ( 2 * lnx2 / 3 + 20 * lnx / 9 ) / ( 1 - x )
      + 8 * ( 1 - x ) * lnx / 3 + 44 / 27. - 268 * x / 27;
    return CF * TR * a0;
  }
  double ANS2qqH_0::Singular(double const& x) const
  {
    const double a0 = 224 / 27.;
    return CF * TR * a0 / ( 1 - x );
  }
  double ANS2qqH_0::Local(double const& x) const
  {
    const double ln1mx = log(1 - x);
    const double a0    = - 8 * zeta3 / 3 + 40 * zeta2 / 9 + 73 / 18. + 224 * ln1mx / 27;
    return CF * TR * a0;
  }

  //_________________________________________________________________________________
  ANS2qqH_L::ANS2qqH_L():
    Expression()
  {
  }
  double ANS2qqH_L::Regular(double const& x) const
  {
    const double x2    = x * x;
    const double lnx   = log(x);
    const double omeL1 = 8 * ( 1 + x2 ) * lnx / 3 / ( 1 - x ) + 8. / 9 - 88 * x / 9;
    return - CF * TR * omeL1;
  }
  double ANS2qqH_L::Singular(double const& x) const
  {
    const double omeL1 = 80. / 9 / ( 1 - x );
    return - CF * TR * omeL1;
  }
  double ANS2qqH_L::Local(double const& x) const
  {
    const double ln1mx = log(1 - x);
    const double omeL1 = 80 * ln1mx / 9 + 16 * zeta2 / 3 + 2. / 3;
    return - CF * TR * omeL1;
  }

  //_________________________________________________________________________________
  ANS2qqH_L2::ANS2qqH_L2():
    Expression()
  {
  }
  double ANS2qqH_L2::Regular(double const& x) const
  {
    const double omeL2 = - 4. / 3 - 4 * x / 3;
    return CF * TR * omeL2;
  }
  double ANS2qqH_L2::Singular(double const& x) const
  {
    const double omeL2 = 8. / 3. / ( 1 - x );
    return CF * TR * omeL2;
  }
  double ANS2qqH_L2::Local(double const& x) const
  {
    const double ln1mx = log(1 - x);
    const double omeL2 = 8 * ln1mx / 3 + 2;
    return CF * TR * omeL2;
  }

  //_________________________________________________________________________________
  AS2gqH_0::AS2gqH_0():
    Expression()
  {
  }
  double AS2gqH_0::Regular(double const& x) const
  {
    const double ln1mx = log(1 - x);
    const double a0    =
      4 * ( 2 / x - 2 + x ) * ln1mx * ln1mx / 3
      + 8 * ( 10 / x - 10 + 8 * x ) * ln1mx / 9
      + ( 448 / x - 448 + 344 * x ) / 27;
    return CF * TR * a0;
  }

  //_________________________________________________________________________________
  AS2gqH_L::AS2gqH_L():
    Expression()
  {
  }
  double AS2gqH_L::Regular(double const& x) const
  {
    const double ln1mx = log(1 - x);
    const double omeL1 =
      160. / 9 / x - 160. / 9 + 128 * x / 9
      + ( 32. / 3 / x - 32. / 3 + 16 * x / 3 ) * ln1mx;
    return - CF * TR * omeL1;
  }

  //_________________________________________________________________________________
  AS2gqH_L2::AS2gqH_L2():
    Expression()
  {
  }
  double AS2gqH_L2::Regular(double const& x) const
  {
    const double omeL2 = 16. / 3 / x - 16. / 3 + 8 * x / 3;
    return CF * TR * omeL2;
  }

  //_________________________________________________________________________________
  AS2ggH_0::AS2ggH_0():
    Expression()
  {
  }
  double AS2ggH_0::Regular(double const& x) const
  {
    const double x2    = x * x;
    const double lnx   = log(x);
    const double lnx2  = lnx * lnx;
    const double lnx3  = lnx2 * lnx;
    const double ln1mx = log(1 - x);
    // CF * TR part
    const double a01   =
      4 * ( 1 + x ) * lnx3 / 3 + ( 6 + 10 * x) * lnx2
      + ( 32 + 48 * x ) * lnx - 8 / x + 80 - 48 * x - 24 * x2;
    // CA * TR part
    const double a02   =
      4 * ( 1 + x ) * lnx2 / 3 + ( 52 + 88 * x ) * lnx / 9
      - 4 * x * ln1mx / 3 + ( 556 / x - 628 + 548 * x - 700 * x2 ) / 27;
    return TR * ( CF * a01 + CA * a02 );
  }
  double AS2ggH_0::Singular(double const& x) const
  {
    const double a0 = 224 / 27.;
    return CA * TR * a0 / ( 1 - x );
  }
  double AS2ggH_0::Local(double const& x) const
  {
    const double ln1mx = log(1 - x);
    const double a01   = - 15.;
    const double a02   = 10 / 9. + 224 * ln1mx / 27;
    return TR * ( CF * a01 + CA * a02 );
  }

  //_________________________________________________________________________________
  AS2ggH_MSbarMass_0::AS2ggH_MSbarMass_0():
    Expression(),
    _h1(4 * CF),
    _AS2ggH_0(AS2ggH_0{})
  {
  }
  double AS2ggH_MSbarMass_0::Regular(double const& x) const
  {
    return _AS2ggH_0.Regular(x);
  }
  double AS2ggH_MSbarMass_0::Singular(double const& x) const
  {
    return _AS2ggH_0.Singular(x);
  }
  double AS2ggH_MSbarMass_0::Local(double const& x) const
  {
    return _AS2ggH_0.Local(x) - 2 * _h1 * ( - 4. * TR / 3. );
  }

  //_________________________________________________________________________________
  AS2ggH_L::AS2ggH_L():
    Expression()
  {
  }
  double AS2ggH_L::Regular(double const& x) const
  {
    const double x2    = x * x;
    const double lnx   = log(x);
    const double lnx2  = lnx * lnx;
    const double omeL1 =
      + CF * TR * ( 8 * ( 1 + x ) * lnx2 + ( 24 + 40 * x ) * lnx
                    - 16. / 3 / x + 64 - 32 * x - 80 * x2 / 3 )
      + CA * TR * ( 16 * ( 1 + x ) * lnx / 3 + 184. / 9 / x
                    - 232. / 9 + 152 * x / 9 - 184 * x2 / 9 );
    return - omeL1;
  }
  double AS2ggH_L::Singular(double const& x) const
  {
    const double omeL1 = 80. / 9 / ( 1 - x );
    return - CA * TR * omeL1;
  }
  double AS2ggH_L::Local(double const& x) const
  {
    const double ln1mx = log(1 - x);
    const double omeL1 = CF * TR * 4 + CA * TR * ( 16. / 3 + 80 * ln1mx / 9 );
    return - omeL1;
  }

  //_________________________________________________________________________________
  AS2ggH_MSbarMass_L::AS2ggH_MSbarMass_L():
    Expression(),
    _h1(3 * CF),
    _AS2ggH_L(AS2ggH_L{})
  {
  }
  double AS2ggH_MSbarMass_L::Regular(double const& x) const
  {
    return _AS2ggH_L.Regular(x);
  }
  double AS2ggH_MSbarMass_L::Singular(double const& x) const
  {
    return _AS2ggH_L.Singular(x);
  }
  double AS2ggH_MSbarMass_L::Local(double const& x) const
  {
    return _AS2ggH_L.Local(x) - 2 * _h1 * ( - 4. * TR / 3. );
  }

  //_________________________________________________________________________________
  AS2ggH_L2::AS2ggH_L2():
    Expression()
  {
  }
  double AS2ggH_L2::Regular(double const& x) const
  {
    const double x2    = x * x;
    const double lnx   = log(x);
    const double omeL2 =
      + CF * TR * ( 8 * ( 1 + x ) * lnx + 16. / 3 / x + 4
                    - 4 * x - 16 * x2 / 3 )
      + CA * TR * ( 8. / 3 / x - 16. / 3 + 8 * x / 3
                    - 8 * x2 / 3 );
    return omeL2;
  }
  double AS2ggH_L2::Singular(double const& x) const
  {
    const double omeL2 = 8. / 3 / ( 1 - x );
    return CA * TR * omeL2;
  }
  double AS2ggH_L2::Local(double const& x) const
  {
    const double ln1mx = log(1 - x);
    const double omeL2 = TR * TR * 16. / 9 + CA * TR * 8 * ln1mx / 3;
    return omeL2;
  }

  //_________________________________________________________________________________
  static double AS2gHh(double const& x)
  {
    // Rational and ln(1-x) terms of the CF * TR part of AS2gH_0. Expand
    // at small x to avoid large numerical cancellations.
    if (x < 0.05)
      {
        const std::vector<double> c{448. / 27, - 688. / 27, 10064. / 675, - 472. / 135, - 668. / 945, - 164. / 945, - 4. / 567, 808. / 14175, 2614. / 31185, 986. / 10395, 634. / 6435, 296. / 3003};
        double s = 0;
        for (int i = (int) c.size() - 1; i >= 0; i--)
          s = s * x + c[i];
        return s / x;
      }
    const double x2 = x * x;
    const double x3 = x2 * x;
    const double x4 = x3 * x;
    const double x5 = x4 * x;
    return 16. * ( 32 - 80 * x + 40 * x2 + 45 * x3 - 75 * x4 + 33 * x5 ) * log(1 - x) / 45 / x4
           + 8. * ( 192 - 384 * x + 344 * x2 - 152 * x3 - 65 * x4 ) / 135 / x3;
  }

  //_________________________________________________________________________________
  static double AS2HHh(double const& x)
  {
    // Rational and ln(x) terms of the CF * TR part of AS2HH_0 due to
    // the heavy-quark loop. Expand at large x to avoid large numerical
    // cancellations.
    const double omx = 1 - x;
    if (omx < 0.05)
      {
        const std::vector<double> c{- 344. / 27, 1712. / 135, - 112. / 27, - 748. / 945, - 118. / 945, 43. / 567, 412. / 2835, 1051. / 6237, 1801. / 10395, 2191. / 12870, 4432. / 27027};
        double s = 0;
        for (int i = (int) c.size() - 1; i >= 0; i--)
          s = s * omx + c[i];
        return s;
      }
    const double x2   = x * x;
    const double x3   = x2 * x;
    const double x4   = x3 * x;
    const double x5   = x4 * x;
    const double omx3 = omx * omx * omx;
    const double omx4 = omx3 * omx;
    return - 4. * ( 5 - 15 * x - 28 * x2 + 132 * x3 - 105 * x4 + 27 * x5 ) * log(x) / 9 / omx4
           - 4. * ( 75 - 312 * x + 466 * x2 - 200 * x3 + 19 * x4 ) / 27 / omx3;
  }

  //_________________________________________________________________________________
  static double APS2HH_0(double const& x)
  {
    const double x2     = x * x;
    const double x3     = x2 * x;
    const double x4     = x3 * x;
    const double x5     = x4 * x;
    const double opx    = 1 + x;
    const double opx2   = opx * opx;
    const double opx3   = opx * opx * opx;
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    const double lnx3   = lnx2 * lnx;
    const double ln1px  = log(1 + x);
    const double Li21mx = dilog(1 - x);
    const double S11mx  = dilog(-x);
    const double S121mx = wgplg(1,2,1 - x);
    const double S21mx  = wgplg(2,1,-x);
    // Pure-singlet term common to AS2HH and AS2HHb
    const double a01 =
      - 16 * ( 1 + x ) * Li21mx * lnx
      - 32 * ( 1 + x ) * S11mx * lnx
      + 64 * ( 1 + x ) * S21mx
      - 32 * ( 1 + x ) * S121mx
      - 2. * ( 1 + x ) * lnx3 / 3
      + 8. * ( 1 + x ) * lnx * Pi2 / 3
      + 48 * ( 1 + x ) * zeta3
      - 16. * ( 1 + 3 * x - 3 * x2 - x3 ) * Li21mx / 3 / x
      + 32. * ( 1 + 3 * x - 3 * x2 - x3 ) * S11mx / 3 / x
      + ( 3 + 87 * x + 8 * x2 ) * lnx2 / 3
      + 32. * ( 1 + 3 * x - 3 * x2 - x3 ) * lnx * ln1px / 3 / x
      + 8. * ( 1 + 3 * x - 3 * x2 - x3 ) * Pi2 / 9 / x
      - 4. * ( 21 + 93 * x + 245 * x2 + 411 * x3 + 210 * x4 + 20 * x5 ) * lnx / 9 / opx3
      - 2. * ( 112 + 233 * x + 553 * x2 + 23 * x3 - 521 * x4 - 400 * x5 ) / 27 / x / opx2;
    return CF * TR * a01;
  }

  //_________________________________________________________________________________
  static double APS2HH_L(double const& x)
  {
    const double x2   = x * x;
    const double x3   = x2 * x;
    const double lnx  = log(x);
    const double lnx2 = lnx * lnx;
    // Pure-singlet term common to AS2HH and AS2HHb
    const double a01 =
      - 12 * ( 1 + x ) * lnx2
      - 4. * ( 8 + 15 * x - 3 * x2 - 8 * x3 ) * lnx / 3 / x
      - 4 * ( 2 + 3 * x - 7 * x2 + 2 * x3 ) / x;
    return CF * TR * a01;
  }

  //_________________________________________________________________________________
  static double APS2HH_L2(double const& x)
  {
    const double x2  = x * x;
    const double x3  = x2 * x;
    const double lnx = log(x);
    // Pure-singlet term common to AS2HH and AS2HHb
    const double a01 =
      4 * ( 1 + x ) * lnx
      + 2. * ( 4 + 3 * x - 3 * x2 - 4 * x3 ) / 3 / x;
    return CF * TR * a01;
  }

  //_________________________________________________________________________________
  AS2gH_0::AS2gH_0(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double AS2gH_0::Regular(double const& x) const
  {
    const double x2     = x * x;
    const double x3     = x2 * x;
    const double x4     = x3 * x;
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    const double lnx3   = lnx2 * lnx;
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double ln1mx3 = ln1mx2 * ln1mx;
    const double ln1px  = log(1 + x);
    const double ln1px2 = ln1px * ln1px;
    const double ln2mx  = log(2 - x);
    const double Li21mx = dilog(1 - x);
    const double Li2xm1 = dilog(x - 1);
    const double S11mx  = dilog(-x);
    const double S121mx = wgplg(1,2,1 - x);
    const double S12mx  = wgplg(1,2,-x);
    const double S12x2  = wgplg(1,2,x2);
    const double S211mx = wgplg(2,1,1 - x);
    const double S21mx  = wgplg(2,1,-x);
    const double S21xm1 = wgplg(2,1,x - 1);
    // CF * CF part
    const double a01 =
      - 16 * ( 2 - 2 * x + x2 ) * Li21mx * ln1mx / x
      + 12 * ( 2 - x ) * Li21mx * lnx
      - 32 * ( 2 - 2 * x + x2 ) * Li2xm1 * ln1mx / x
      + 32 * ( 2 - 2 * x + x2 ) * S211mx / x
      + 64 * ( 2 - 2 * x + x2 ) * S21xm1 / x
      + 8 * ( 2 - x ) * S121mx
      - 2. * ( 2 - 2 * x + x2 ) * ln1mx3 / 3 / x
      + 8 * ( 2 - x ) * ln1mx * lnx2
      + ( 2 - x ) * lnx3 / 3
      - 2. * ( 2 - x ) * lnx * Pi2 / 3
      + 16 * ( 2 - 2 * x + x2 ) * zeta3 / x
      + 2. * ( 32 - 48 * x + 36 * x2 - 13 * x3 ) * Li21mx / 3 / x2
      + 32. * ( 8 - 12 * x + 6 * x2 - x3 ) * Li2xm1 / 3 / x2
      - ( 32 - 66 * x + 42 * x2 - 15 * x3 ) * ln1mx2 / x2
      + 8. * ( 6 - 5 * x ) * ln1mx * lnx / 3
      + 32. * ( 8 - 12 * x + 6 * x2 - x3 ) * ln1mx * ln2mx / 3 / x2
      + ( 12 + 23 * x ) * lnx2 / 6
      + ( 32 - 48 * x + 12 * x2 + 7 * x3 ) * Pi2 / 9 / x2
      - 2. * ( 48 - 64 * x + 56 * x2 - 37 * x3 ) * ln1mx / 3 / x2
      - ( 64 - 67 * x + 59 * x2 ) * lnx / 3 / x
      - ( 32 - 20 * x + 33 * x2 ) / 3 / x;
    // CA * CF part
    const double a02 =
      8 * ( 2 - 10 * x + x2 ) * Li21mx * ln1mx / x
      + 8 * ( 4 - 4 * x + x2 ) * Li21mx * lnx / x
      - 16 * ( 2 + 2 * x + x2 ) * Li21mx * ln1px / x
      + 16 * ( 2 - 2 * x + x2 ) * Li2xm1 * ln1mx / x
      + 4 * ( 2 + 2 * x + x2 ) * S11mx * lnx / x
      + 8 * ( 2 + 2 * x + x2 ) * S11mx * ln1px / x
      - 8 * ( 2 - 10 * x + x2 ) * S211mx / x
      - 32 * ( 2 - 2 * x + x2 ) * S21xm1 / x
      - 20 * ( 2 + 2 * x + x2 ) * S21mx / x
      - 4 * ( 2 + 6 * x + 5 * x2 ) * S121mx / x
      - 8 * ( 2 + 2 * x + x2 ) * S12mx / x
      + 8 * ( 2 + 2 * x + x2 ) * S12x2 / x
      + 2. * ( 2 - 2 * x + x2 ) * ln1mx3 / 3 / x
      - 2 * ( 2 + 14 * x + x2 ) * ln1mx2 * lnx / x
      + 8 * ( 6 - 4 * x + 3 * x2 ) * ln1mx * lnx2 / x
      - 16 * ( 2 + 2 * x + x2 ) * ln1mx * lnx * ln1px / x
      - 2. * ( 16 + 26 * x + 21 * x2 ) * lnx3 / 3 / x
      - 6 * ( 2 + 2 * x + x2 ) * lnx2 * ln1px / x
      + 4 * ( 2 + 2 * x + x2 ) * lnx * ln1px2 / x
      + 4. * ( 4 - 12 * x + x2 ) * lnx * Pi2 / 3 / x
      + 2. * ( 2 + 2 * x + x2 ) * ln1px * Pi2 / 3 / x
      - 4 * ( 14 + 8 * x + 7 * x2 ) * zeta3 / x
      - 4. * ( 8 + 4 * x - 33 * x2 - 7 * x3 - 4 * x4 ) * Li21mx / 3 / x2
      - 16. * ( 8 - 12 * x + 6 * x2 - x3 ) * Li2xm1 / 3 / x2
      - 4 * ( 4 + 4 * x + x2 ) * S11mx / x
      + ( 48 - 56 * x - 4 * x2 + 17 * x3 ) * ln1mx2 / 3 / x2
      - 8. * ( 4 - 25 * x + 10 * x2 ) * ln1mx * lnx / 3 / x
      - 16. * ( 8 - 12 * x + 6 * x2 - x3 ) * ln1mx * ln2mx / 3 / x2
      - ( 48 + 92 * x - 41 * x2 - 24 * x3 ) * lnx2 / 3 / x
      - 4 * ( 4 + 4 * x + x2 ) * lnx * ln1px / x
      - 2. * ( 8 - 8 * x + 57 * x2 - 41 * x3 - 4 * x4 ) * Pi2 / 9 / x2
      + 2. * ( 24 + 122 * x - 26 * x2 - 77 * x3 ) * ln1mx / 9 / x2
      - 2. * ( 632 - 347 * x - 98 * x2 - 64 * x3 ) * lnx / 9 / x
      - 4. * ( 107 - 70 * x - 322 * x2 + 170 * x3 ) / 27 / x;
    // CF * TR part
    const double a03 =
      - 4. * ( 2 - 2 * x + x2 ) * ln1mx2 / 3 / x
      + 64. * x * lnx / 15
      + AS2gHh(x);
    // CF * TR * _nf part
    const double a04 =
      - 4. * ( 2 - 2 * x + x2 ) * ln1mx2 / 3 / x
      + 32. * ( 2 - 2 * x + x2 ) * ln1mx * lnx / 3 / x
      - 32. * ( 2 - 2 * x + x2 ) * lnx2 / 3 / x
      + 16. * ( 1 - x - x2 ) * ln1mx / 9 / x
      + 32. * ( 4 - 4 * x + 5 * x2 ) * lnx / 9 / x
      - 8. * ( 32 - 32 * x + 13 * x2 ) / 27 / x;
    return CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04;
  }

  //_________________________________________________________________________________
  AS2gH_MSbarMass_0::AS2gH_MSbarMass_0(int const& nf):
    Expression(),
    _h1(4 * CF),
    _AS2gH_0(AS2gH_0{nf}),
    _AS1gH_L(AS1gH_L{})
  {
  }
  double AS2gH_MSbarMass_0::Regular(double const& x) const
  {
    return _AS2gH_0.Regular(x) - 2 * _h1 * _AS1gH_L.Regular(x);
  }

  //_________________________________________________________________________________
  AS2gH_L::AS2gH_L(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double AS2gH_L::Regular(double const& x) const
  {
    const double x2     = x * x;
    const double x3     = x2 * x;
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double ln1px  = log(1 + x);
    const double Li21mx = dilog(1 - x);
    const double S11mx  = dilog(-x);
    // CF * CF part
    const double a01 =
      - 8 * ( 2 - x ) * Li21mx
      - 12 * ( 2 - 2 * x + x2 ) * ln1mx2 / x
      - 8 * ( 2 - x ) * ln1mx * lnx
      - 2 * ( 2 - x ) * lnx2
      - 4 * ( 4 + 3 * x2 ) * ln1mx / x
      + 10 * x * lnx
      - 2 * ( 3 + 5 * x );
    // CA * CF part
    const double a02 =
      - 16 * ( 2 - 2 * x + x2 ) * Li21mx / x
      + 8 * ( 2 + 2 * x + x2 ) * S11mx / x
      + 4 * ( 2 - 2 * x + x2 ) * ln1mx2 / x
      - 24 * ( 2 - 2 * x + x2 ) * ln1mx * lnx / x
      + 4 * ( 4 + 6 * x + 5 * x2 ) * lnx2 / x
      + 8 * ( 2 + 2 * x + x2 ) * lnx * ln1px / x
      + 8. * Pi2 / 3
      + 4. * ( 10 - 10 * x + 11 * x2 ) * ln1mx / 3 / x
      + 4. * ( 12 + 8 * x - 19 * x2 - 8 * x3 ) * lnx / 3 / x
      + 4. * ( 107 - 41 * x + 4 * x2 + 6 * x3 ) / 9 / x;
    // CF * TR part
    const double a03 =
      - 16. * ( 2 - 2 * x + x2 ) * ln1mx / 3 / x
      + 32. * ( 2 - 2 * x + x2 ) * lnx / 3 / x
      - 16. * ( 4 - 4 * x + 5 * x2 ) / 9 / x;
    // CF * TR * _nf part
    const double a04 =
      - 16. * ( 2 - 2 * x + x2 ) * ln1mx / 3 / x
      + 32. * ( 2 - 2 * x + x2 ) * lnx / 3 / x
      - 16. * ( 4 - 4 * x + 5 * x2 ) / 9 / x;
    return CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04;
  }

  //_________________________________________________________________________________
  AS2gH_MSbarMass_L::AS2gH_MSbarMass_L(int const& nf):
    Expression(),
    _h1(3 * CF),
    _AS2gH_L(AS2gH_L{nf}),
    _AS1gH_L(AS1gH_L{})
  {
  }
  double AS2gH_MSbarMass_L::Regular(double const& x) const
  {
    return _AS2gH_L.Regular(x) - 2 * _h1 * _AS1gH_L.Regular(x);
  }

  //_________________________________________________________________________________
  AS2gH_L2::AS2gH_L2(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double AS2gH_L2::Regular(double const& x) const
  {
    const double x2    = x * x;
    const double x3    = x2 * x;
    const double lnx   = log(x);
    const double ln1mx = log(1 - x);
    // CF * CF part
    const double a01 =
      4 * ( 2 - 2 * x + x2 ) * ln1mx / x
      + 2 * ( 2 - x ) * lnx
      + ( 4 - x );
    // CA * CF part
    const double a02 =
      4 * ( 2 - 2 * x + x2 ) * ln1mx / x
      - 8 * ( 1 + x + x2 ) * lnx / x
      - 2. * ( 9 - 2 * x - 14 * x2 - 4 * x3 ) / 3 / x;
    // CF * TR part
    const double a03 = - 8. * ( 2 - 2 * x + x2 ) / 3 / x;
    // CF * TR * _nf part
    const double a04 = - 8. * ( 2 - 2 * x + x2 ) / 3 / x;
    return CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04;
  }

  //_________________________________________________________________________________
  AS2qH_0::AS2qH_0():
    Expression()
  {
  }
  double AS2qH_0::Regular(double const& x) const
  {
    const double x2     = x * x;
    const double x3     = x2 * x;
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    const double lnx3   = lnx2 * lnx;
    const double Li21mx = dilog(1 - x);
    const double S121mx = wgplg(1,2,1 - x);
    // CF * TR part
    const double a01 =
      8 * ( 1 + x ) * Li21mx * lnx
      + 16 * ( 1 + x ) * S121mx
      + 26. * ( 1 + x ) * lnx3 / 3
      + 4. * ( 1 + x ) * lnx * Pi2 / 3
      + 4. * ( 4 + 3 * x - 3 * x2 - 4 * x3 ) * Li21mx / 3 / x
      + ( 32 + 81 * x + 9 * x2 - 24 * x3 ) * lnx2 / 3 / x
      + 2. * ( 4 + 3 * x - 3 * x2 - 4 * x3 ) * Pi2 / 9 / x
      + 8. * ( 18 + 30 * x - 75 * x2 - 10 * x3 ) * lnx / 9 / x
      + 2. * ( 104 - 225 * x - 279 * x2 + 400 * x3 ) / 27 / x;
    return 2 * CF * TR * a01;
  }

  //_________________________________________________________________________________
  AS2qH_L::AS2qH_L():
    Expression()
  {
  }
  double AS2qH_L::Regular(double const& x) const
  {
    const double x2   = x * x;
    const double x3   = x2 * x;
    const double lnx  = log(x);
    const double lnx2 = lnx * lnx;
    // CF * TR part
    const double a01 =
      - 12 * ( 1 + x ) * lnx2
      - 4. * ( 8 + 15 * x - 3 * x2 - 8 * x3 ) * lnx / 3 / x
      - 4 * ( 2 + 3 * x - 7 * x2 + 2 * x3 ) / x;
    return 2 * CF * TR * a01;
  }

  //_________________________________________________________________________________
  AS2qH_L2::AS2qH_L2():
    Expression()
  {
  }
  double AS2qH_L2::Regular(double const& x) const
  {
    const double x2  = x * x;
    const double x3  = x2 * x;
    const double lnx = log(x);
    // CF * TR part
    const double a01 =
      4 * ( 1 + x ) * lnx
      + 2. * ( 4 + 3 * x - 3 * x2 - 4 * x3 ) / 3 / x;
    return 2 * CF * TR * a01;
  }

  //_________________________________________________________________________________
  AS2HH_0::AS2HH_0(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double AS2HH_0::Regular(double const& x) const
  {
    // Steep at large x: bisection can reach x = 1 by rounding
    if (x >= 1)
      return 0;

    const double x2     = x * x;
    const double x3     = x2 * x;
    const double x4     = x3 * x;
    const double omx    = 1 - x;
    const double omx2   = omx * omx;
    const double omx3   = omx2 * omx;
    const double opx    = 1 + x;
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    const double lnx3   = lnx2 * lnx;
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double ln1mx3 = ln1mx2 * ln1mx;
    const double ln1px  = log(1 + x);
    const double Li21mx = dilog(1 - x);
    const double S11mx  = dilog(-x);
    const double S121mx = wgplg(1,2,1 - x);
    const double S211mx = wgplg(2,1,1 - x);
    const double S21mx  = wgplg(2,1,-x);
    // CF * CF part
    const double a01 =
      4 * ( 1 - 7 * x2 ) * Li21mx * ln1mx / omx
      - 8 * ( 1 + 3 * x2 ) * Li21mx * lnx / omx
      - 16 * ( 1 + x2 ) * S11mx * lnx / omx
      - 4 * ( 1 - 7 * x2 ) * S211mx / omx
      + 32 * ( 1 + x2 ) * S21mx / omx
      - 4 * ( 9 + 13 * x2 ) * S121mx / omx
      - 16 * ( 1 + x ) * ln1mx3
      + 2 * ( 3 - 5 * x2 ) * ln1mx2 * lnx / omx
      - 4 * ( 1 + 3 * x2 ) * ln1mx * lnx2 / omx
      + 16. * ( 1 + x ) * ln1mx * Pi2 / 3
      - ( 1 + x ) * lnx3 / 3
      + 4. * ( 1 + 3 * x2 ) * lnx * Pi2 / 3 / omx
      - 8 * ( 1 - 7 * x2 ) * zeta3 / omx
      - 4. * ( 33 - 2 * x - 10 * x2 ) * Li21mx / 3 / omx
      + 32 * ( 1 + x ) * S11mx / omx
      - 40 * ln1mx2
      - 4 * ( 4 + 4 * x - 3 * x2 ) * ln1mx * lnx / omx
      - ( 9 + 24 * x - 69 * x2 + 30 * x3 + 22 * x4 ) * lnx2 / 3 / omx3
      + 32 * ( 1 + x ) * lnx * ln1px / omx
      + 8. * ( 9 + 2 * x - 5 * x2 ) * Pi2 / 9 / omx
      - 2 * ( 8 - 13 * x ) * ln1mx
      - 2. * ( 21 - 45 * x + 49 * x2 - 131 * x3 + 42 * x4 ) * lnx / 3 / omx2 / opx
      + 2. * ( 45 - 26 * x + 21 * x2 ) / 3 / omx;
    // CA * CF part
    const double a02 =
      4 * ( 1 + x2 ) * Li21mx * ln1mx / omx
      + 4 * ( 1 + x2 ) * Li21mx * lnx / omx
      + 8 * ( 1 + x2 ) * S11mx * lnx / omx
      + 4 * ( 1 + x2 ) * S211mx / omx
      - 16 * ( 1 + x2 ) * S21mx / omx
      + 16 * ( 1 + x2 ) * S121mx / omx
      - 4. * ( 1 + x ) * ln1mx * Pi2 / 3
      + ( 1 + x2 ) * lnx3 / 3 / omx
      - 2. * ( 1 + x2 ) * lnx * Pi2 / 3 / omx
      + 6 * ( 1 - 5 * x2 ) * zeta3 / omx
      + 2. * ( 33 - 2 * x + 8 * x2 ) * Li21mx / 3 / omx
      - 16 * ( 1 + x ) * S11mx / omx
      - ( 47 + 41 * x ) * ln1mx2 / 3
      - 2. * ( 4 + 19 * x2 ) * ln1mx * lnx / 3 / omx
      + ( 11 + 2 * x - 8 * x2 - 34 * x3 + 45 * x4 ) * lnx2 / 6 / omx3
      - 16 * ( 1 + x ) * lnx * ln1px / omx
      - 2. * ( 15 - 2 * x - x2 ) * Pi2 / 9 / omx
      - 2. * ( 37 - 173 * x ) * ln1mx / 9
      + 2. * ( 29 - 129 * x + 96 * x2 - 135 * x3 + 43 * x4 ) * lnx / 9 / omx2 / opx
      - 4. * ( 53 + 39 * x - 2 * x2 ) / 27 / omx;
    // CF * TR part
    const double a03 =
      - 2. * ( 1 + x2 ) * lnx2 / 3 / omx
      + AS2HHh(x);
    // CF * TR * _nf part
    const double a04 =
      16. * ( 1 + x ) * ln1mx2 / 3
      + 16. * ( 1 + x2 ) * ln1mx * lnx / 3 / omx
      - 2. * ( 1 + x2 ) * lnx2 / 3 / omx
      + 64. * ( 1 - 2 * x ) * ln1mx / 9
      - 4. * ( 5 - 12 * x + 5 * x2 ) * lnx / 9 / omx
      - 4. * ( 23 - 19 * x ) / 27;
    return CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04 + APS2HH_0(x);
  }
  double AS2HH_0::Singular(double const& x) const
  {
    // Steep at large x: bisection can reach x = 1 by rounding
    if (x >= 1)
      return 0;

    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double ln1mx3 = ln1mx2 * ln1mx;
    // CF * CF part
    const double a01 = 64 * zeta3 - 16 - 16 * Pi2 / 3 + ( - 16 - 32 * Pi2 / 3 ) * ln1mx + 48 * ln1mx2 + 32 * ln1mx3;
    // CA * CF part
    const double a02 = 220. / 27 + 4 * Pi2 / 3 - 36 * zeta3 + ( - 272. / 9 + 8 * Pi2 / 3 ) * ln1mx + 88. / 3 * ln1mx2;
    // CF * TR part
    const double a03 = 224. / 27;
    // CF * TR * _nf part
    const double a04 = 16. / 27 + 64. / 9 * ln1mx - 32. / 3 * ln1mx2;
    return ( CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04 ) / ( 1 - x );
  }
  double AS2HH_0::Local(double const& x) const
  {
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double ln1mx3 = ln1mx2 * ln1mx;
    const double ln1mx4 = ln1mx3 * ln1mx;
    // CF * CF part
    const double a01 =
      241. / 8 + 7 * Pi2 / 3 - 5 * Pi2 * Pi2 / 9 - 8 * Pi2 * log(2) + 26 * zeta3
      + ( 64 * zeta3 - 16 - 16 * Pi2 / 3 ) * ln1mx
      + ( - 16 - 32 * Pi2 / 3 ) * ln1mx2 / 2
      + 48 * ln1mx3 / 3
      + 32 * ln1mx4 / 4;
    // CA * CF part
    const double a02 =
      1141. / 72 - 26 * Pi2 / 27 + Pi2 * Pi2 / 9 + 4 * Pi2 * log(2) - 2 * zeta3
      + ( 220. / 27 + 4 * Pi2 / 3 - 36 * zeta3 ) * ln1mx
      + ( - 272. / 9 + 8 * Pi2 / 3 ) * ln1mx2 / 2
      + 88. / 3 * ln1mx3 / 3;
    // CF * TR part
    const double a03 =
      3139. / 162 - 4 * Pi2 / 3 + 8 * zeta3 / 3
      + 224. / 27 * ln1mx;
    // CF * TR * _nf part
    const double a04 =
      - 173. / 18 - 32 * Pi2 / 27 - 8 * zeta3
      + 16. / 27 * ln1mx
      + 64. / 9 * ln1mx2 / 2
      - 32. / 3 * ln1mx3 / 3;
    return CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04;
  }

  //_________________________________________________________________________________
  AS2HH_MSbarMass_0::AS2HH_MSbarMass_0(int const& nf):
    Expression(),
    _h1(4 * CF),
    _AS2HH_0(AS2HH_0{nf}),
    _AS1HH_L(AS1HH_L{})
  {
  }
  double AS2HH_MSbarMass_0::Regular(double const& x) const
  {
    return _AS2HH_0.Regular(x);
  }
  double AS2HH_MSbarMass_0::Singular(double const& x) const
  {
    if (x >= 1)
      return 0;

    return _AS2HH_0.Singular(x) - 2 * _h1 * _AS1HH_L.Singular(x);
  }
  double AS2HH_MSbarMass_0::Local(double const& x) const
  {
    return _AS2HH_0.Local(x) - 2 * _h1 * _AS1HH_L.Local(x);
  }

  //_________________________________________________________________________________
  AS2HH_L::AS2HH_L(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double AS2HH_L::Regular(double const& x) const
  {
    // Steep at large x: bisection can reach x = 1 by rounding
    if (x >= 1)
      return 0;

    const double x2     = x * x;
    const double omx    = 1 - x;
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double Li21mx = dilog(1 - x);
    // CF * CF part
    const double a01 =
      - 8 * ( 1 + x ) * Li21mx
      + 24 * ( 1 + x ) * ln1mx2
      + 16 * x2 * ln1mx * lnx / omx
      - 2 * ( 1 + x ) * lnx2
      - 8. * ( 1 + x ) * Pi2 / 3
      + 4 * ( 11 + 3 * x ) * ln1mx
      - 4 * ( 2 - 3 * x2 ) * lnx / omx
      - 2 * ( 11 - 9 * x );
    // CA * CF part
    const double a02 =
      2 * ( 1 + x2 ) * lnx2 / omx
      + 2. * ( 1 + x ) * Pi2 / 3
      + 44. * ( 1 + x ) * ln1mx / 3
      + 2. * ( 17 + 5 * x2 ) * lnx / 3 / omx
      + 4. * ( 43 - 77 * x ) / 9;
    // CF * TR part
    const double a03 =
      - 16. * ( 1 + x ) * ln1mx / 3
      - 8. * ( 1 + x2 ) * lnx / 3 / omx
      - 32. * ( 1 - 2 * x ) / 9;
    // CF * TR * _nf part
    const double a04 =
      - 16. * ( 1 + x ) * ln1mx / 3
      - 8. * ( 1 + x2 ) * lnx / 3 / omx
      - 32. * ( 1 - 2 * x ) / 9;
    return CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04 + APS2HH_L(x);
  }
  double AS2HH_L::Singular(double const& x) const
  {
    // Steep at large x: bisection can reach x = 1 by rounding
    if (x >= 1)
      return 0;

    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    // CF * CF part
    const double a01 = 4 + 16 * Pi2 / 3 - 56 * ln1mx - 48 * ln1mx2;
    // CA * CF part
    const double a02 = 136. / 9 - 4 * Pi2 / 3 - 88. / 3 * ln1mx;
    // CF * TR part
    const double a03 = - 32. / 9 + 32. / 3 * ln1mx;
    // CF * TR * _nf part
    const double a04 = - 32. / 9 + 32. / 3 * ln1mx;
    return ( CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04 ) / ( 1 - x );
  }
  double AS2HH_L::Local(double const& x) const
  {
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double ln1mx3 = ln1mx2 * ln1mx;
    // CF * CF part
    const double a01 =
      27. / 2 + 2 * Pi2 / 3 - 8 * zeta3
      + ( 4 + 16 * Pi2 / 3 ) * ln1mx
      - 56 * ln1mx2 / 2
      - 48 * ln1mx3 / 3;
    // CA * CF part
    const double a02 =
      35. / 2 + 22 * Pi2 / 9 - 12 * zeta3
      + ( 136. / 9 - 4 * Pi2 / 3 ) * ln1mx
      - 88. / 3 * ln1mx2 / 2;
    // CF * TR part
    const double a03 =
      - 6 - 8 * Pi2 / 9
      - 32. / 9 * ln1mx
      + 32. / 3 * ln1mx2 / 2;
    // CF * TR * _nf part
    const double a04 =
      - 6 - 8 * Pi2 / 9
      - 32. / 9 * ln1mx
      + 32. / 3 * ln1mx2 / 2;
    return CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04;
  }

  //_________________________________________________________________________________
  AS2HH_MSbarMass_L::AS2HH_MSbarMass_L(int const& nf):
    Expression(),
    _h1(3 * CF),
    _AS2HH_L(AS2HH_L{nf}),
    _AS1HH_L(AS1HH_L{})
  {
  }
  double AS2HH_MSbarMass_L::Regular(double const& x) const
  {
    return _AS2HH_L.Regular(x);
  }
  double AS2HH_MSbarMass_L::Singular(double const& x) const
  {
    if (x >= 1)
      return 0;

    return _AS2HH_L.Singular(x) - 2 * _h1 * _AS1HH_L.Singular(x);
  }
  double AS2HH_MSbarMass_L::Local(double const& x) const
  {
    return _AS2HH_L.Local(x) - 2 * _h1 * _AS1HH_L.Local(x);
  }

  //_________________________________________________________________________________
  AS2HH_L2::AS2HH_L2(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double AS2HH_L2::Regular(double const& x) const
  {
    // Steep at large x: bisection can reach x = 1 by rounding
    if (x >= 1)
      return 0;

    const double x2    = x * x;
    const double omx   = 1 - x;
    const double lnx   = log(x);
    const double ln1mx = log(1 - x);
    // CF * CF part
    const double a01 =
      - 8 * ( 1 + x ) * ln1mx
      - 2 * ( 1 + 3 * x2 ) * lnx / omx
      - 2 * ( 5 + x );
    // CA * CF part
    const double a02 = - 11. * ( 1 + x ) / 3;
    // CF * TR part
    const double a03 = 4. * ( 1 + x ) / 3;
    // CF * TR * _nf part
    const double a04 = 4. * ( 1 + x ) / 3;
    return CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04 + APS2HH_L2(x);
  }
  double AS2HH_L2::Singular(double const& x) const
  {
    // Steep at large x: bisection can reach x = 1 by rounding
    if (x >= 1)
      return 0;

    const double ln1mx = log(1 - x);
    // CF * CF part
    const double a01 = 12 + 16 * ln1mx;
    // CA * CF part
    const double a02 = 22. / 3;
    // CF * TR part
    const double a03 = - 8. / 3;
    // CF * TR * _nf part
    const double a04 = - 8. / 3;
    return ( CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04 ) / ( 1 - x );
  }
  double AS2HH_L2::Local(double const& x) const
  {
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    // CF * CF part
    const double a01 =
      9. / 2 - 4 * Pi2 / 3
      + 12 * ln1mx
      + 16 * ln1mx2 / 2;
    // CA * CF part
    const double a02 =
      11. / 2
      + 22. / 3 * ln1mx;
    // CF * TR part
    const double a03 =
      - 2.
      - 8. / 3 * ln1mx;
    // CF * TR * _nf part
    const double a04 =
      - 2.
      - 8. / 3 * ln1mx;
    return CF * CF * a01 + CA * CF * a02 + CF * TR * a03 + CF * TR * _nf * a04;
  }

  //_________________________________________________________________________________
  AS2HHb_0::AS2HHb_0():
    Expression()
  {
  }
  double AS2HHb_0::Regular(double const& x) const
  {
    const double x2     = x * x;
    const double x3     = x2 * x;
    const double x4     = x3 * x;
    const double opx    = 1 + x;
    const double opx2   = opx * opx;
    const double opx3   = opx * opx * opx;
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    const double lnx3   = lnx2 * lnx;
    const double ln1px  = log(1 + x);
    const double ln1px2 = ln1px * ln1px;
    const double Li21mx = dilog(1 - x);
    const double S11mx  = dilog(-x);
    const double S121mx = wgplg(1,2,1 - x);
    const double S12mx  = wgplg(1,2,-x);
    const double S21mx  = wgplg(2,1,-x);
    // CF * ( CF - CA / 2 ) part
    const double a01 =
      8 * ( 1 + x2 ) * Li21mx * lnx / opx
      + 24 * ( 1 + x2 ) * S11mx * lnx / opx
      + 48 * ( 1 + x2 ) * S11mx * ln1px / opx
      - 40 * ( 1 + x2 ) * S21mx / opx
      + 16 * ( 1 + x2 ) * S121mx / opx
      + 48 * ( 1 + x2 ) * S12mx / opx
      + 2. * ( 1 + x2 ) * lnx3 / 3 / opx
      + 4 * ( 1 + x2 ) * lnx2 * ln1px / opx
      + 24 * ( 1 + x2 ) * lnx * ln1px2 / opx
      - 4. * ( 1 + x2 ) * lnx * Pi2 / 3 / opx
      + 4 * ( 1 + x2 ) * ln1px * Pi2 / opx
      - 36 * ( 1 + x2 ) * zeta3 / opx
      + 16. * ( 3 + 8 * x + 12 * x2 + 12 * x3 + x4 ) * Li21mx / 3 / opx3
      + 8. * ( 3 - 10 * x - x2 ) * S11mx / 3 / opx
      - 4 * ( x - x2 - 5 * x3 + x4 ) * lnx2 / opx3
      + 8. * ( 3 - 10 * x - x2 ) * lnx * ln1px / 3 / opx
      + 2. * ( 3 - 10 * x - x2 ) * Pi2 / 9 / opx
      - 2. * ( 9 + 12 * x + 30 * x2 - 20 * x3 - 15 * x4 ) * lnx / 3 / opx3
      - 2. * ( 45 + 29 * x - 29 * x2 - 45 * x3 ) / 3 / opx2;
    return CF * ( CF - CA / 2 ) * a01 + APS2HH_0(x);
  }

  //_________________________________________________________________________________
  AS2HHb_L::AS2HHb_L():
    Expression()
  {
  }
  double AS2HHb_L::Regular(double const& x) const
  {
    const double x2    = x * x;
    const double opx   = 1 + x;
    const double lnx   = log(x);
    const double lnx2  = lnx * lnx;
    const double ln1px = log(1 + x);
    const double S11mx = dilog(-x);
    // CF * ( CF - CA / 2 ) part
    const double a01 =
      - 16 * ( 1 + x2 ) * S11mx / opx
      + 4 * ( 1 + x2 ) * lnx2 / opx
      - 16 * ( 1 + x2 ) * lnx * ln1px / opx
      - 4. * ( 1 + x2 ) * Pi2 / 3 / opx
      + 8 * ( 1 + x ) * lnx
      + 16 * ( 1 - x );
    return CF * ( CF - CA / 2 ) * a01 + APS2HH_L(x);
  }

  //_________________________________________________________________________________
  AS2HHb_L2::AS2HHb_L2():
    Expression()
  {
  }
  double AS2HHb_L2::Regular(double const& x) const
  {
    return APS2HH_L2(x);
  }

  //_________________________________________________________________________________
  APS3Hq_0::APS3Hq_0(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double APS3Hq_0::Regular(double const& x) const
  {
    double xr  = x;
    double nfr = _nf;
    double asr = 1;
    double LLr = 0;
    return ps_(&xr, &nfr, &asr, &LLr) + aps1_(&xr, &nfr, &asr, &LLr) + aps2_(&xr, &nfr, &asr, &LLr);
  }

  //_________________________________________________________________________________
  AS3Hg_0::AS3Hg_0(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double AS3Hg_0::Regular(double const& x) const
  {
    double xr  = x;
    double nfr = _nf;
    double asr = 1;
    double LLr = 0;
    return qg_(&xr, &nfr, &asr, &LLr) + aqg3_(&xr) / 2 + (x < 0.5 ? red0_(&xr) : red1_(&xr)) + _nf * aqg3nf_(&xr);
  }

  //_________________________________________________________________________________
  ANS3qqH_0::ANS3qqH_0(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double ANS3qqH_0::Regular(double const& x) const
  {
    double xr  = x;
    double nfr = _nf;
    double asr = 1;
    double LLr = 0;
    return nsreg_(&xr, &nfr, &asr, &LLr) + ansreg_(&xr, &nfr, &asr, &LLr);
  }
  double ANS3qqH_0::Singular(double const& x) const
  {
    double xr  = x;
    double nfr = _nf;
    double asr = 1;
    double LLr = 0;
    return nsplu_(&xr, &nfr, &asr, &LLr) + ansplu1_(&xr, &nfr, &asr, &LLr) + ansplu2_(&xr, &nfr, &asr, &LLr);
  }
  double ANS3qqH_0::Local(double const& x) const
  {
    double xr  = x;
    double nfr = _nf;
    double asr = 1;
    double LLr = 0;
    const double Iansplu1 = Integrator{[=, this] (double const& y) -> double
      {
        double yr  = y;
        double nfr = _nf;
        double asr = 1;
        double LLr = 0;
        return ansplu1_(&yr, &nfr, &asr, &LLr);
      }
    }.integrate(0, x, eps5);
    const double Iansplu2 = Integrator{[=, this] (double const& y) -> double
      {
        double yr  = y;
        double nfr = _nf;
        double asr = 1;
        double LLr = 0;
        return ansplu2_(&yr, &nfr, &asr, &LLr);
      }
    }.integrate(0, x, eps5);
    return nsdel_(&xr, &nfr, &asr, &LLr) + ansdel_(&xr, &nfr, &asr, &LLr) + nsplu_(&xr, &nfr, &asr, &LLr) * ( 1 - x ) * log(1 - x) - Iansplu1 - Iansplu2;
  }

  //_________________________________________________________________________________
  ANS3qqHm_0::ANS3qqHm_0(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double ANS3qqHm_0::Regular(double const& x) const
  {
    double xr  = x;
    double nfr = _nf;
    double asr = 1;
    double LLr = 0;
    return oreg_(&asr, &LLr, &nfr, &xr);
  }
  double ANS3qqHm_0::Singular(double const& x) const
  {
    double xr  = x;
    double nfr = _nf;
    double asr = 1;
    double LLr = 0;
    return oplus1_(&asr, &LLr, &nfr, &xr) + oplus2_(&asr, &LLr, &nfr, &xr);
  }
  double ANS3qqHm_0::Local(double const& x) const
  {
    double nfr = _nf;
    double asr = 1;
    double LLr = 0;
    const double Ioplus1 = Integrator{[=, this] (double const& y) -> double
      {
        double yr  = y;
        double nfr = _nf;
        double asr = 1;
        double LLr = 0;
        return oplus1_(&asr, &LLr, &nfr, &yr);
      }
    }.integrate(0, x, eps5);
    const double Ioplus2 = Integrator{[=, this] (double const& y) -> double
      {
        double yr  = y;
        double nfr = _nf;
        double asr = 1;
        double LLr = 0;
        return oplus2_(&asr, &LLr, &nfr, &yr);
      }
    }.integrate(0, x, eps5);
    return odel_(&asr, &LLr, &nfr) - Ioplus1 - Ioplus2;
  }

  //_________________________________________________________________________________
  AS3gqH_0::AS3gqH_0(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double AS3gqH_0::Regular(double const& x) const
  {
    double xr  = x;
    double nfr = _nf;
    double asr = 1;
    double LLr = 0;
    return gq_(&xr, &nfr, &asr, &LLr) + agq_(&xr, &nfr, &asr, &LLr);
  }

  //_________________________________________________________________________________
  AS3ggH_0::AS3ggH_0(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double AS3ggH_0::Regular(double const& x) const
  {
    double xr  = x;
    double nfr = _nf;
    double asr = 1;
    double LLr = 0;
    return ggreg_(&xr, &nfr, &asr, &LLr) + (x < 0.5 ? aggreg0_(&xr, &nfr, &asr, &LLr) : aggreg1_(&xr, &nfr, &asr, &LLr));
  }
  double AS3ggH_0::Singular(double const& x) const
  {
    double xr  = x;
    double nfr = _nf;
    double asr = 1;
    double LLr = 0;
    return ggplu_(&xr, &nfr, &asr, &LLr) + aggplu_(&xr, &nfr, &asr, &LLr);
  }
  double AS3ggH_0::Local(double const& x) const
  {
    double xr  = x;
    double nfr = _nf;
    double asr = 1;
    double LLr = 0;
    return ggdel_(&xr, &nfr, &asr, &LLr) + aggdel_(&xr, &nfr, &asr, &LLr) + ( ggplu_(&xr, &nfr, &asr, &LLr) + aggplu_(&xr, &nfr, &asr, &LLr) ) * ( 1 - x ) * log(1 - x);
  }

  //_________________________________________________________________________________
  AS3qgQ_0::AS3qgQ_0(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double AS3qgQ_0::Regular(double const& x) const
  {
    double xr  = x;
    double nfr = _nf;
    double asr = 1;
    double LLr = 0;
    return qgl_(&xr, &nfr, &asr, &LLr);
  }

  //_________________________________________________________________________________
  APS3qqQ_0::APS3qqQ_0(int const& nf):
    Expression(),
    _nf(nf)
  {
  }
  double APS3qqQ_0::Regular(double const& x) const
  {
    double xr  = x;
    double nfr = _nf;
    double asr = 1;
    double LLr = 0;
    return psl_(&xr, &nfr, &asr, &LLr);
  }

  //_________________________________________________________________________________
  AS1polHg_L::AS1polHg_L():
    Expression()
  {
  }
  double AS1polHg_L::Regular(double const& x) const
  {
    return 4 * TR * ( 2 * x - 1 );
  }

  //_________________________________________________________________________________
  AS1polggH_L::AS1polggH_L():
    Expression()
  {
  }
  double AS1polggH_L::Local(double const&) const
  {
    return - 4 * TR / 3.;
  }

  //_________________________________________________________________________________
  AS1polHH_L::AS1polHH_L():
    Expression()
  {
  }
  double AS1polHH_L::Singular(double const& x) const
  {
    return 2 * CF * ( 1 + pow(x, 2) ) / ( 1 - x );
  }
  double AS1polHH_L::Local(double const& x) const
  {
    return CF * ( x * ( 2 + x ) + 4 * log(1 - x) );
  }

  //_________________________________________________________________________________
  AS1polHH_0::AS1polHH_0():
    Expression()
  {
  }
  double AS1polHH_0::Singular(double const& x) const
  {
    return 2 * CF * ( 1 + pow(x, 2) ) * ( - 1 - 2 * log(1 - x) ) / ( 1 - x );
  }
  double AS1polHH_0::Local(double const& x) const
  {
    return 4 * CF * x - 2 * CF * log(1 - x) * ( - 1 + x * ( 2 + x ) + 2 * log(1 - x) );
  }

  //_________________________________________________________________________________
  AS1polgH_L::AS1polgH_L():
    Expression()
  {
  }
  double AS1polgH_L::Regular(double const& x) const
  {
    return 2 * CF * ( 2 - x );
  }

  //_________________________________________________________________________________
  AS1polgH_0::AS1polgH_0():
    Expression()
  {
  }
  double AS1polgH_0::Regular(double const& x) const
  {
    return 2 * CF * ( 2 - 2 * x - 2 * ( 2 - x ) * log(x) );
  }

  //_________________________________________________________________________________
  APS2polHq_0::APS2polHq_0():
    Expression()
  {
  }
  double APS2polHq_0::Regular(double const& x) const
  {
    // Eq. (A.4) of https://arxiv.org/pdf/hep-ph/9608342
    const double S121mx = wgplg(1, 2, 1 - x);
    const double Li21mx = dilog(1 - x);
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    const double lnx3   = lnx * lnx2;
    return CF * TR * ( ( 1 + x ) * ( 32 * S121mx + 16 * lnx * Li21mx - 24 * zeta2 * lnx - 4 * lnx3 / 3 )
                       + 20 * ( 1 - x ) * ( 2 * Li21mx - 3 * zeta2 ) - ( 2 - 6 * x ) * lnx2
                       - ( 12 + 60 * x ) * lnx - 72 * ( 1 - x ) )
           // Last term in Eq. (138) of https://arxiv.org/pdf/2211.15337
           + 4 * CF * TR * zeta2 * ( 5 * ( 1 - x ) + 2 * ( 1 + x ) * lnx )
           // Second term in the r.h.s. of Eq. (141) of
           // https://arxiv.org/pdf/2211.15337 for one (heavy) flavour:
           // conversion from the Larin to the MSbar scheme
           + 4 * CF * TR * ( ( 2 + x ) * lnx2 + 2 * ( 3 - x ) * lnx + 4 * ( 1 - x ) );
  }

  //_________________________________________________________________________________
  APS2polHq_L::APS2polHq_L():
    Expression()
  {
  }
  double APS2polHq_L::Regular(double const& x) const
  {
    const double lnx = log(x);
    return - 8 * CF * TR * ( - 1 + x + lnx * ( 1 - 3 * x + ( 1 + x ) * lnx ) );
  }

  //_________________________________________________________________________________
  APS2polHq_L2::APS2polHq_L2():
    Expression()
  {
  }
  double APS2polHq_L2::Regular(double const& x) const
  {
    return - 4 * CF * TR * ( 5 - 5 * x + 2 * ( 1 + x ) * log(x) );
  }

  //_________________________________________________________________________________
  AS2polHg_0::AS2polHg_0():
    Expression()
  {
  }
  double AS2polHg_0::Regular(double const& x) const
  {
    const double x2     = x * x;
    const double lnx    = log(x);
    const double ln1mx  = log(1 - x);
    const double ln1px  = log(1 + x);
    const double Li2x   = dilog(x);
    const double Li21mx = dilog(1 - x);
    const double Li2mx  = dilog(- x);
    const double Li3x   = trilog(x);
    const double Li31mx = trilog(1 - x);
    const double Li3mx  = trilog(- x);
    const double S12mx  = wgplg(1, 2, - x);
    return TR*(CF*(Li21mx*(8.*ln1mx - 16.*ln1mx*x) + lnx*(lnx*(-5. + 4.*x*(2. + x) + (- 4.*ln1mx + 0.6666666666666666*lnx)*(-1. + 2.*x)) +
                                                          2.*(-8. + 8.*Li2x*(1. - 2.*x) - 25.*x + 2.*ln1mx*(11. + 2.*(-4. - x)*x - ln1mx*(-1. + 2.*x)))) + 8.*(-9. + x*(2. + x))*zeta2 +
                   2.*(-11. + 23.*x + 2.*(Li2x*(29. + 4.*(-3. - x)*x) + ln1mx*(-16. + 15.*x + ln1mx*(3. - x*(2. + x) + (0.3333333333333333*ln1mx)*(-1. + 2.*x)))) + (-1. + 2.*x)*(4.*Li31mx + 12.*Li3x - 8.*zeta3)))\
               + CA*(8.*(-(Li3mx*(1. + 2.*x)) + Li2mx*(2.*(1. + x) + (-2.*ln1px + lnx)*(1. + 2.*x))) +
                     2.*(8.*Li21mx*ln1mx*x + ln1mx*(2. - 4.*Li21mx + ln1mx*(-5. + x*(4. + x) + (- 0.6666666666666666*ln1mx)*(-1. + 2.*x))) +
                         lnx*(2.*ln1px*(4.*(1. + x) - 2.*ln1px*(1. + 2.*x) + lnx*(1. + 2.*x)) + 2.*(-14. - 37.*x + 8.*Li2x*(1. + x) + ln1mx*(-25. + x*(24. + x))) +
                              lnx*(-3. + (0.6666666666666666*lnx)*(-1. - 2.*x) - x2)) + 2.*(-51. + 53.*x - 16.*Li3x*(1. + x) - 2.*Li31mx*(-1. + 2.*x) + Li2x*(-25. + 2.*x*(14. + x)) +
                                                                                            (4. - x*(4. + x) - 2.*ln1px*(1. + 2.*x))*zeta2 - 4.*(S12mx*(1. + 2.*x) - (3. + 5.*x)*zeta3)))));
    /*
    // Eq. (A.2) of https://arxiv.org/pdf/hep-ph/9608342
    const double x2     = x * x;
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double ln1mx3 = ln1mx * ln1mx2;
    const double ln1px  = log(1 + x);
    const double ln1px2 = ln1px * ln1px;
    const double Li21mx = dilog(1 - x);
    const double Li2mx  = dilog(- x);
    const double Li31mx = trilog(1 - x);
    const double Li3mx  = trilog(- x);
    const double S121mx = wgplg(1, 2, 1 - x);
    const double S12mx  = wgplg(1, 2, - x);
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    const double lnx3   = lnx * lnx2;
    return ( CF * TR * ( ( - 1 + 2 * x ) * ( 8 * zeta3 + 8 * zeta2 * ln1mx + 4 * ln1mx3 / 3 - 8 * ln1mx * Li21mx + 4 * zeta2 * lnx - 4 * lnx * ln1mx2
                                               + 2 * lnx3 / 3 - 8 * lnx * Li21mx + 8 * Li31mx - 24 * S121mx )
                           - ( 116 - 48 * x - 16 * x2 ) * Li21mx + ( 50 - 32 * x - 8 * x2 ) * zeta2 - ( 72 - 16 * x - 8 * x2 ) * lnx * ln1mx
                           + ( 12 - 8 * x - 4 * x2 ) * ln1mx2 - ( 5 - 8 * x - 4 * x2 ) * lnx2 - ( 64 - 60 * x ) * ln1mx - ( 16 + 50 * x ) * lnx - 22 + 46 * x )
               + CA * TR * ( ( - 1 + 2 * x ) * ( - 8 * zeta2 * ln1mx - 4 * ln1mx3 / 3 + 8 * ln1mx * Li21mx - 8 * Li31mx )
                             + ( 1 + 2 * x) * ( - 4 * lnx3 / 3 - 8 * zeta2 * ln1px - 16 * ln1px * Li2mx - 8 * lnx * ln1px2 + 4 * lnx2 * ln1px + 8 * lnx * Li2mx
                                                - 8 * Li3mx - 16 * S12mx )
                             + 16 * ( 1 + x ) * ( 4 * S121mx + 2 * lnx * Li21mx - 3 * zeta2 * lnx + Li2mx + lnx * ln1px ) - 16 * ( 1 - x ) * zeta3
                             + ( 100 - 112 * x - 8 * x2 ) * Li21mx - ( 132 - 144 * x - 4 * x2 ) * zeta2 - 4 * x * ( 4 +  x ) * lnx * ln1mx
                             - ( 10 - 8 * x - 2 * x2 ) * ln1mx2 - ( 6 + 2 * x2 ) * lnx2 + 4 * ln1mx - ( 56 + 148 * x ) * lnx - 204 + 212 * x ) );
           // Last term in the second line of Eq. (111) of https://arxiv.org/pdf/2211.15337
           + 2 * CF * TR * ( - 3 - 2 * ( 1 - 2 * x ) * lnx + 4 * ( 1 - 2 * x ) * ln1mx )
           + 8 * CA * TR * ( 6 * ( 1 - x ) + 2 * ( 1 + x ) * lnx - ( 1 - 2 * x ) * ln1mx );
    */
  }

  //_________________________________________________________________________________
  AS2polHg_L::AS2polHg_L():
    Expression()
  {
  }
  double AS2polHg_L::Regular(double const& x) const
  {
    const double lnx    = log(x);
    const double lnx2   = lnx * lnx;
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    const double ln1px  = log(1 + x);
    const double Li2mx  = dilog(- x);
    return -TR*(-96.*CA - 8.*CF + 16.*CA*Li2mx + 32.*CA*ln1mx - 32.*CF*ln1mx - 8.*CA*ln1mx2 + 8.*CF*ln1mx2 - 8.*CA*lnx + 4.*CF*lnx - 16.*CF*ln1mx*lnx + 16.*CA*ln1px*lnx + 8.*CA*lnx2 +
                4.*CF*lnx2 + 88.*CA*x - 12.*CF*x + 32.*CA*Li2mx*x - 32.*CA*ln1mx*x + 32.*CF*ln1mx*x + 16.*CA*ln1mx2*x - 16.*CF*ln1mx2*x - 64.*CA*lnx*x - 64.*CF*lnx*x + 32.*CF*ln1mx*lnx*x +
                32.*CA*ln1px*lnx*x + 16.*CA*lnx2*x - 8.*CF*lnx2*x + 16.*CA*zeta2 - 16.*CF*zeta2 + 32.*CF*x*zeta2)
           // Conversion from the Larin to the MSbar scheme:
           // - 8 CF ( 1 - x ) convoluted with AS1polHg_L
           - 32 * CF * TR * ( 3 * ( 1 - x ) + ( 1 + 2 * x ) * lnx );
    /*
    const double lnx   = log(x);
    const double ln1mx = log(1 - x);
    const double ln1px = log(1 + x);
    return - 4. / 3 * TR * ( 8 * TR * ( 1 - 2 * x ) + 66 * CA * x + 12 * CA * ( - 6 + zeta2 )
                             + 3 * CF * ( - 2 - 4 * zeta2 + x * ( - 3 + 8 * zeta2 ) )
                             + 6 * ( CA - CF ) * ( - 1 + 2 * x ) * pow(ln1mx, 2)
                             + 3 * ln1mx * ( - 8 * ( CA - CF ) * ( - 1 + x ) + 4 * CF * ( - 1 + 2 * x ) * lnx )
                             + 3 * lnx * ( CF - 2 * ( CA + 8 * ( CA + CF ) * x ) + ( CF - 2 * CF * x + CA * ( 2 + 4 * x ) ) * lnx
                                           + 4 * ( CA + 2 * CA * x ) *ln1px ) + 12 * CA * ( 1 + 2 * x ) * dilog(-x) );
    */
  }

  //_________________________________________________________________________________
  AS2polHg_L2::AS2polHg_L2():
    Expression()
  {
  }
  double AS2polHg_L2::Regular(double const& x) const
  {
    const double lnx   = log(x);
    const double ln1mx = log(1 - x);
    return -5.333333333333333 * pow(TR,2)*(-1. + 2.*x) + TR*(-48.*CA + 6.*CF + 8.*CA*ln1mx - 8.*CF*ln1mx - 16.*CA*lnx + 4.*CF*lnx + 48.*CA*x - 16.*CA*ln1mx*x + 16.*CF*ln1mx*x - 16.*CA*lnx*x - 8.*CF*lnx*x);
    /*
    return - 2 * TR * ( - 3 * ( CF + 8 * CA * ( - 1 + x ) ) + 4 * ( CA - CF ) * ( - 1 + 2 * x ) * log(1 - x)
                        + ( - 2 * CF + 4 * CF * x + 8 * CA * ( 1 + x ) ) * log(x) );
    */
  }

  //_________________________________________________________________________________
  ANS2polqqH_0::ANS2polqqH_0():
    Expression()
  {
  }
  double ANS2polqqH_0::Regular(double const& x) const
  {
    // In the MSbar scheme this is equal to the unpolarised one
    return 2. / 27 * CF * TR * ( 22 - 134 * x - 3 * log(x) * ( 22 - 24 * x + 22 * pow(x, 2) + 3 * ( 1 + pow(x, 2) ) * log(x) ) / ( - 1 + x ) );
  }
  double ANS2polqqH_0::Singular(double const& x) const
  {
    return CF * TR * 224. / 27 / ( 1 - x );
  }
  double ANS2polqqH_0::Local(double const& x) const
  {
    return CF * TR / 18 * ( 73 + 80 * zeta2 - 48 * zeta3 ) + CF * TR * 224. / 27 * log(1 - x);
  }

  //_________________________________________________________________________________
  ANS2polqqH_L::ANS2polqqH_L():
    Expression()
  {
  }
  double ANS2polqqH_L::Regular(double const& x) const
  {
    return 8. / 9 * CF * TR * ( - 1 + 11 * x - 3. * ( 1 + pow(x, 2) ) * log(x) / ( 1 - x ) );
  }
  double ANS2polqqH_L::Singular(double const& x) const
  {
    return - CF * TR * 80. / 9 / ( 1 - x );
  }
  double ANS2polqqH_L::Local(double const& x) const
  {
    return - CF * TR / 18 *( 12 + 96 * zeta2 ) - CF * TR * 80. / 9 * log(1 - x);
  }

  //_________________________________________________________________________________
  ANS2polqqH_L2::ANS2polqqH_L2():
    Expression()
  {
  }
  double ANS2polqqH_L2::Regular(double const& x) const
  {
    return -4. / 3 * CF * TR * ( 1 + x );
  }
  double ANS2polqqH_L2::Singular(double const& x) const
  {
    return CF * TR * 8. / 3 / ( 1 - x );
  }
  double ANS2polqqH_L2::Local(double const& x) const
  {
    return 2 * CF * TR + CF * TR * 8. / 3 * log(1 - x);
  }

  //_________________________________________________________________________________
  AS2polgqH_0::AS2polgqH_0():
    Expression()
  {
  }
  double AS2polgqH_0::Regular(double const& x) const
  {
    const double ln1mx  = log(1 - x);
    const double ln1mx2 = ln1mx * ln1mx;
    return CF * TR * ( - ( 32 * ( - 11 + 4 * x ) ) / 27 + ( 8 * ( 4 + x ) * ln1mx ) / 9 - ( 4 * ( - 2 + x ) * ln1mx2 ) / 3 );
  }

  //_________________________________________________________________________________
  AS2polgqH_L::AS2polgqH_L():
    Expression()
  {
  }
  double AS2polgqH_L::Regular(double const& x) const
  {
    return - CF * TR * ( 16 * ( 4 + x ) / 9 - 16 * ( - 2 + x ) * log(1 - x) / 3 );
  }

  //_________________________________________________________________________________
  AS2polgqH_L2::AS2polgqH_L2():
    Expression()
  {
  }
  double AS2polgqH_L2::Regular(double const& x) const
  {
    return - CF * TR * 8 * ( - 2 + x ) / 3;
  }

  //_________________________________________________________________________________
  AS2polggH_0::AS2polggH_0():
    Expression()
  {
  }
  double AS2polggH_0::Regular(double const& x) const
  {
    const double lnx   = log(x);
    const double lnx2  = lnx * lnx;
    const double lnx3  = lnx * lnx2;
    const double ln1mx = log(1 - x);
    return CA * TR * ( - 2 * ( - 337 + 449 * x ) / 27 - 4 * x * ln1mx / 3 + 4 * ( 22 + x ) * lnx / 9  + 4 * ( 1 + x ) * lnx2 / 3 )
           + CF * TR * ( - 56 * ( - 1 + x ) + 12 * ( 3 + x ) * lnx -  2 * ( - 5 + x ) * lnx2 + 4 * ( 1 + x ) * lnx3 / 3 );
  }
  double AS2polggH_0::Singular(double const& x ) const
  {
    return CA * 224. / 27 * TR / ( 1 - x );
  }
  double AS2polggH_0::Local(double const& x) const
  {
    return - CF * 15 * TR + 2. / 9 * CA * 5 * TR + CA * 224. / 27 * TR * log(1 - x);
  }

  //_________________________________________________________________________________
  AS2polggH_L::AS2polggH_L():
    Expression()
  {
  }
  double AS2polggH_L::Regular(double const& x) const
  {
    const double lnx  = log(x);
    const double lnx2 = lnx * lnx;
    return - CA * TR * ( - 16 * ( - 14 + 19 * x ) / 9 + 16 * ( 1 + x ) * lnx / 3 )
           - CF * TR * ( - 40 * ( - 1 + x ) - 8 * ( - 5 + x ) * lnx + 8 * ( 1 + x ) * lnx2 );
  }
  double AS2polggH_L::Singular(double const& x) const
  {
    return - CA * 80. / 9 * TR / ( 1 - x );
  }
  double AS2polggH_L::Local(double const& x) const
  {
    return - CF * 4 * TR - 2. / 9 * CA * 24 * TR - CA * 80. / 9 * TR * log(1 - x);
  }

  //_________________________________________________________________________________
  AS2polggH_L2::AS2polggH_L2():
    Expression()
  {
  }
  double AS2polggH_L2::Regular(double const& x) const
  {
    const double lnx = log(x);
    return - CA * TR * 8 * ( - 1 + 2 * x ) / 3 + CF * TR * ( - 20 * ( - 1 + x ) + 8 * ( 1 + x ) * lnx );
  }
  double AS2polggH_L2::Singular(double const& x) const
  {
    return CA * 8. / 3 * TR / ( 1 - x );
  }
  double AS2polggH_L2::Local(double const& x) const
  {
    return 16 * pow(TR, 2) / 9 + CA * 8. / 3 * TR * log(1 - x);
  }

  //_________________________________________________________________________________
  AS1qedHgm_L::AS1qedHgm_L():
    Expression()
  {
  }
  double AS1qedHgm_L::Regular(double const& x) const
  {
    return 4 * ( x * x + ( 1 - x ) * ( 1 - x ) );
  }

  //_________________________________________________________________________________
  AS1qedgmgmH_L::AS1qedgmgmH_L():
    Expression()
  {
  }
  double AS1qedgmgmH_L::Local(double const&) const
  {
    return - 4. / 3.;
  }

  //_________________________________________________________________________________
  AS1qedHH_L::AS1qedHH_L():
    Expression()
  {
  }
  double AS1qedHH_L::Singular(double const& x) const
  {
    return 2 * ( 1 + pow(x, 2) ) / ( 1 - x );
  }
  double AS1qedHH_L::Local(double const& x) const
  {
    return ( x * ( 2 + x ) + 4 * log(1 - x) );
  }

  //_________________________________________________________________________________
  AS1qedHH_0::AS1qedHH_0():
    Expression()
  {
  }
  double AS1qedHH_0::Singular(double const& x) const
  {
    return 2 * ( 1 + pow(x, 2) ) * ( - 1 - 2 * log(1 - x) ) / ( 1 - x );
  }
  double AS1qedHH_0::Local(double const& x) const
  {
    return 4 * x - 2 * log(1 - x) * ( - 1 + x * ( 2 + x ) + 2 * log(1 - x) );
  }

  //_________________________________________________________________________________
  AS1qedgmH_L::AS1qedgmH_L():
    Expression()
  {
  }
  double AS1qedgmH_L::Regular(double const& x) const
  {
    return 2 * ( 1 + pow(1 - x, 2) ) / x;
  }

  //_________________________________________________________________________________
  AS1qedgmH_0::AS1qedgmH_0():
    Expression()
  {
  }
  double AS1qedgmH_0::Regular(double const& x) const
  {
    return 2 * ( 1 + pow(1 - x, 2) ) * ( - 1 - 2 * log(x) ) / x;
  }
}
