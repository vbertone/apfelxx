//
// APFEL++ 2017
//
// Author: Valerio Bertone: valerio.bertone@cern.ch
//

#include "apfel/lagrangeinterpolator.h"
#include "apfel/constants.h"
#include "apfel/tools.h"

#include <algorithm>

namespace apfel
{
  //_________________________________________________________________________________
  LagrangeInterpolator::LagrangeInterpolator(Grid const& gr):
    Interpolator{gr}
  {
  }

  //_________________________________________________________________________________
  LagrangeInterpolator::LagrangeInterpolator(Grid                             const& gr,
                                             std::vector<std::vector<double>> const& distsubgrid,
                                             std::vector<double>              const& distjointgrid):
    Interpolator{gr, distsubgrid, distjointgrid}
  {
  }

  //_________________________________________________________________________________
  double LagrangeInterpolator::InterpolantLog(int const& beta, double const& lnx, SubGrid const& sg) const
  {
    // Get the logarithmic step first. Since this function is (and
    // should only be) used to compute operators, the logarithmic step
    // should be defined. Its knowledge, along with the number of
    // intervals and the fact that the upper bound of the grid is
    // always at x = 1, allows one to avoid knowing the grid itself
    // because the interpolant can be written in terms of the relevant
    // indices. This is advantageous because one can indefinitely
    // extend the grid beyond its original definition bounds.
    const double s = sg.Step();

    // Number of intervals between xmin and xmax
    const int nx = sg.nx();

    // Rescaled value to be interpolated. This can be interpreted as a
    // continuos index on the grid associated to "lnx".
    const double ix = lnx / s + nx;

    // Return immediately 1 if "ix" coincides with "beta"
    if (std::abs(ix - beta) < eps10)
      return 1;

    // Get the interpolation degree
    const int id = sg.InterDegree();

    // Return 0 if "x" is outside the range in which the interpolant
    // is different from zero. Ideally, this function should never be
    // called if "beta" and "x" are such that "Interpolant" is
    // identically zero. Use "SumBounds" to know where "beta" should
    // run over given "x".
    if (ix < beta - id || ix >= beta + 1)
      return 0;

    // Find the the neighbors of "x" on the grid
    int j;
    for (j = 0; j <= id; j++)
      if (ix >= beta - j)
        break;

    // Compute the interpolant
    const double num = ix - beta;
    double w_int = 1;
    for (int delta = beta - j; delta < beta; delta++)
      w_int *= 1 + num / ( beta - delta );
    for (int delta = beta + 1; delta <= beta - j + id; delta++)
      w_int *= 1 + num / ( beta - delta );

    return w_int;
  }

  //_________________________________________________________________________________
  double LagrangeInterpolator::Interpolant(int const& beta, double const& x, SubGrid const& sg) const
  {
    // Get the grid
    const std::vector<double>& xg = sg.GetGrid();

    // Return immediately 1 if "x" coincides with "xg[beta]". Values
    // of "x" that fall below the first node because of rounding
    // errors are identified with the first node (see "SumBounds").
    if (x == xg[beta] || (beta == 0 && x < xg[0] && x >= xg[0] * ( 1 - eps12 )))
      return 1;

    // Get the interpolation degree
    const int id = sg.InterDegree();

    // Define the lower bound of the interpolation range
    const int bound = std::max(beta - id, 0);

    // Return 0 if "x" is outside the range in which the interpolant
    // is different from zero. Ideally this functions should never be
    // called if "beta" and "x" are such that "Interpolant" is
    // identically zero. Use "SumBounds" to know where "beta" should
    // run over given "x".
    if (x < xg[bound] || x >= xg[beta + 1])
      return 0;

    // Find the the neighbors of "x" on the grid
    int j;
    for (j = 0; j <= beta - bound; j++)
      if (x >= xg[beta-j])
        break;

    // Compute the interpolant
    const double xgb = xg[beta];
    const double num = x - xgb;
    const std::vector<double>& ixgij = sg.GetInverseDelta()[beta];
    double w_int = 1;
    for (int delta = beta - j; delta < beta; delta++)
      w_int *= 1 + num * ixgij[delta];
    for (int delta = beta + 1; delta <= beta - j + id; delta++)
      w_int *= 1 + num * ixgij[delta];

    return w_int;
  }

  //_________________________________________________________________________________
  double LagrangeInterpolator::DerInterpolant(int const& beta, double const& xi, SubGrid const& sg) const
  {
    // Get the grid
    const std::vector<double>& xg = sg.GetGrid();

    // Identify values of "xi" that fall below the first node
    // because of rounding errors with the first node (see
    // "SumBounds").
    const double x = (xi < xg[0] && xi >= xg[0] * ( 1 - eps12 ) ? xg[0] : xi);

    // Get the interpolation degree
    const int id = sg.InterDegree();

    // Define the lower bound of the interpolation range
    const int bound = std::max(beta - id, 0);

    // Return 0 if "x" is outside the range in which the interpolant
    // is different from zero. Ideally this functions should never be
    // called if "beta" and "x" are such that "Interpolant" is
    // identically zero. Use "SumBounds" to know where "beta" should
    // run over given "x".
    if (x < xg[bound] || x >= xg[beta + 1])
      return 0;

    // Find the the neighbors of "x" on the grid
    int j;
    for (j = 0; j <= beta - bound; j++)
      if (x >= xg[beta - j])
        break;

    // Compute the interpolant
    const double xgb = xg[beta];
    const double num = x - xgb;
    const std::vector<double>& ixgij = sg.GetInverseDelta()[beta];
    double dw_int = 0;
    for (int gamma = beta - j; gamma <= beta - j + id; gamma++)
      {
        double w = 1;
        for (int delta = beta - j; delta <= beta - j + id; delta++)
          if (delta != beta && delta != gamma)
            w *= 1 + num * ixgij[delta];
        if (gamma != beta)
          {
            w /= xgb - xg[gamma];
            dw_int += w;
          }
      }
    return dw_int;
  }

  //_________________________________________________________________________________
  double LagrangeInterpolator::IntInterpolant(int const& beta, double const& a, double const& b, SubGrid const& sg) const
  {
    // Get the grid
    const std::vector<double>& xg = sg.GetGrid();

    // Get the interpolation degree
    const int k = sg.InterDegree();

    // Return 0 if "a" and "b" are outside the range in which the
    // interpolant is different from zero.
    if (a > xg[beta + 1] || b < xg[std::max(beta - k, 0)])
      return 0;

    // Construct interpolant
    const std::vector<double>& ixgij = sg.GetInverseDelta()[beta];
    double iw_int = 0;
    for (int i = 0; i <= std::min(k, beta); i++)
      {
        if (xg[beta - i] > b || xg[beta - i + 1] < a)
          continue;

        // Product of denominators
        double dp = 1;
        std::vector<double> r(k);
        int j = 0;
        for (int m = 0; m <= k; m++)
          if(m != i)
            {
              dp *= ixgij[beta - i + m];
              r[j++] = xg[beta - i + m];
            }

        // Expansion coefficients
        const std::vector<double> p = ProductExpansion(r);

        // Integration bounds
        const double ab = std::max(a, xg[beta - i]);
        const double bb = std::min(b, xg[beta - i + 1]);

        // Sum of the integrals
        double sum = 0;
        for (int n = 0; n <= k; n++)
          sum += pow(-1, n) * p[n] * ( pow(bb, k - n + 1) - pow(ab, k - n + 1) ) / ( k - n + 1 );

        iw_int += dp * sum;
      }
    return iw_int;
  }

  //_________________________________________________________________________________
  std::array<int, 2> LagrangeInterpolator::SumBounds(double const& x, SubGrid const& sg) const
  {
    const std::vector<double>& xsg = sg.GetGrid();

    std::array<int,2> bounds = {{0, 0}};
    if (x < xsg.front() * ( 1 - eps12 ) || x > xsg.back() + eps12)
      return bounds;

    // Values of "x" that fall below the first node because of
    // rounding errors are identified with the first node.
    if (x <= xsg.front())
      return {{0, 1}};

    const int low = std::lower_bound(xsg.begin(), xsg.end() - sg.InterDegree() - 1, x) - xsg.begin();
    bounds[0] = low;
    bounds[1] = low;

    if (x == xsg[low])
      bounds[1] += 1;
    else
      {
        bounds[0] -= 1;
        bounds[1] += sg.InterDegree();
      }
    return bounds;
  }
}
