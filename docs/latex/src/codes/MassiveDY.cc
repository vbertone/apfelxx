/*
 * Author: Valerio Bertone
 */

// Drell-Yan qT spectrum at NNLL with massless and massive heavy quarks,
// with the setup of tests/tmd_test.cc. It writes the data files used by
// ../plots/MassiveDY.py.

#include <iostream>
#include <fstream>
#include <iomanip>
#include <algorithm>

// APFEL++ libs
#include <apfel/apfelxx.h>

// Kinematics
const double Vs   = 13000;
const double Q    = apfel::ZMass;
const double y    = 0;
const double x1   = Q * exp(y) / Vs;
const double x2   = Q / exp(y) / Vs;
const double bmax = 2 * exp( - apfel::emc);

// x-space grid. It has to outlive the distributions, that only store a
// reference to it.
const apfel::Grid g{{apfel::SubGrid{100, 1e-5, 3}, apfel::SubGrid{100, 1e-1, 3}, apfel::SubGrid{100, 6e-1, 3}, apfel::SubGrid{80, 8.5e-1, 5}}};

// Product of evolved TMDs at Q as a function of mub = b0 / bT for given
// thresholds, possibly including the prefactor of the cross section
std::function<double(double const&)> Luminosity(std::vector<double> const& Thresholds, bool const& MassiveMatching, bool const& MassiveEvolution, bool const& Prefactor)
{
  // Strong coupling
  apfel::AlphaQCD a{0.35, sqrt(2), Thresholds, apfel::NLO};
  const apfel::TabulateObject<double> TabAlphas{a, 500, 0.9, 1001, 3};
  const auto Alphas = [=] (double const& mu) -> double{ return TabAlphas.Evaluate(mu); };

  // Collinear PDFs
  const auto EvolvedPDFs = BuildDglap(InitializeDglapObjectsQCDOme(g, Thresholds), apfel::LHToyPDFs, sqrt(2), apfel::NLO, Alphas);
  const apfel::TabulateObject<apfel::Set<apfel::Distribution>> TabPDFs{*EvolvedPDFs, 200, 1, 20000, 3};
  const auto CollPDFs = [=] (double const& mu) -> apfel::Set<apfel::Distribution> { return TabPDFs.Evaluate(mu); };

  // Matched TMDs and evolution factors
  const auto TmdObj = InitializeTmdObjects(g, Thresholds);
  const auto Matched = (MassiveMatching ? MatchTmdPDFsMassive(TmdObj, CollPDFs, Alphas, apfel::NNLL) : MatchTmdPDFs(TmdObj, CollPDFs, Alphas, apfel::NNLL));
  const auto Evolution = (MassiveEvolution ? EvolutionFactorsMassive(TmdObj, Alphas, apfel::NNLL) : EvolutionFactors(TmdObj, Alphas, apfel::NNLL));

  // Combine TMDs with the electroweak charges
  const int nf = apfel::NF(Q, Thresholds);
  const std::vector<double> Bq = apfel::ElectroWeakCharges(Q, true);
  const double pref = (Prefactor ? apfel::ConvFact * 8 * M_PI * pow(apfel::alphaem, 2) * HardFactor("DY", TmdObj, Alphas, apfel::NNLL)(Q) / pow(Q, 3) / 9 : 1);
  return [=] (double const& mub) -> double
  {
    const double b = bmax / mub;
    const std::map<int, apfel::Distribution> xF = apfel::QCDEvToPhys((Evolution(b, Q, Q * Q) * Matched(b)).GetObjects());
    double lumi = 0;
    for (int i = 1; i <= nf; i++)
      lumi += Bq[i-1] * ( xF.at(i).Evaluate(x1) * xF.at(-i).Evaluate(x2) + xF.at(-i).Evaluate(x1) * xF.at(i).Evaluate(x2) );
    return pref * lumi;
  };
}

// qT spectrum. The luminosity is tabulated separately between
// thresholds, where the massless one is discontinuous.
std::vector<double> Spectrum(std::vector<double> const& qTv, std::vector<double> const& Thresholds, bool const& MassiveMatching, bool const& MassiveEvolution)
{
  const auto Lumi = Luminosity(Thresholds, MassiveMatching, MassiveEvolution, true);

  // Bounds in b* of the tables: thresholds, upper bound of the table of
  // alphas, and a few more to speed up the convergence.
  std::vector<double> bounds{1e-4, bmax / 1001, bmax / 50, bmax / 10, bmax / 2.5, bmax};
  for (auto const& m : Thresholds)
    if (m > 1)
      bounds.push_back(bmax / m);
  std::sort(bounds.begin(), bounds.end());
  const int nt = bounds.size() - 1;

  // Tabulate on Chebyshev nodes in ln(b*)
  const int nc = 30;
  std::vector<std::vector<double>> nodes(nt), values(nt);
  for (int t = 0; t < nt; t++)
    for (int k = 0; k <= nc; k++)
      {
        const double lo = log(bounds[t]) + 1e-10;
        const double hi = log(bounds[t+1]) - (t < nt - 1 ? 1e-10 : 0);
        nodes[t].push_back(( lo + hi ) / 2 - ( hi - lo ) / 2 * cos(M_PI * k / nc));
        values[t].push_back(Lumi(bmax * exp( - nodes[t][k])));
      }
  const double lumimax = values.back().back();

  // Integrand but the Bessel function, using barycentric interpolation
  const auto Integrand = [&] (double const& b) -> double
  {
    const double bs = std::max(b / sqrt( 1 + pow(b / bmax, 2) ), 1e-4);
    int t = 0;
    while (t < nt - 1 && bs > bounds[t+1])
      t++;
    double num = 0;
    double den = 0;
    for (int k = 0; k <= nc; k++)
      {
        const double d = log(bs) - nodes[t][k];
        if (std::abs(d) < 1e-14)
          return b * ( values[t][k] - lumimax );
        const double w = (k % 2 == 0 ? 1 : -1) * (k == 0 || k == nc ? 0.5 : 1) / d;
        num += w * values[t][k];
        den += w;
      }
    return b * ( num / den - lumimax );
  };

  // Nodes and weights of the 16-point Gauss-Legendre quadrature
  const std::vector<double> gx{0.0950125098376374, 0.2816035507792589, 0.4580167776572274, 0.6178762444026438,
                               0.7554044083550030, 0.8656312023878318, 0.9445750230732326, 0.9894009349916499};
  const std::vector<double> gw{0.1894506104550685, 0.1826034150449236, 0.1691565193950025, 0.1495959888165767,
                               0.1246289712555339, 0.0951585116824928, 0.0622535239386479, 0.0271524594117541};

  std::vector<double> xsec;
  for (auto const& qT : qTv)
    {
      // Zeros of J0, at least 20 of which beyond bT = 30 GeV^{-1}
      std::vector<double> zeros;
      while (zeros.size() < 40 || zeros[zeros.size() - 21] < 30)
        {
          const double c = ( zeros.size() + 0.75 ) * M_PI;
          zeros.push_back(( c + 1 / ( 8 * c ) ) / qT);
        }

      // Integrate between zeros, bounds of the tables, and
      // logarithmically spaced points
      std::vector<double> points{0};
      for (double b = 1e-4; b < zeros.back(); b *= 1.25)
        points.push_back(b);
      for (int t = 1; t < nt; t++)
        points.push_back(bounds[t] / sqrt( 1 - pow(bounds[t] / bmax, 2) ));
      points.insert(points.end(), zeros.begin(), zeros.end());
      std::sort(points.begin(), points.end());

      double integ = 0;
      std::vector<double> partial;
      for (int j = 0; points[j] < zeros.back(); j++)
        {
          const double m = ( points[j+1] + points[j] ) / 2;
          const double h = ( points[j+1] - points[j] ) / 2;
          for (int i = 0; i < (int) gx.size(); i++)
            for (double const& b : {m - h * gx[i], m + h * gx[i]})
              integ += h * gw[i] * Integrand(b) * j0(qT * b);
          if (points[j+1] == zeros[partial.size()])
            partial.push_back(integ);
        }

      // Accelerate the convergence of the oscillating tail by repeated
      // averaging of the last 20 partial integrals
      std::vector<double> tail(partial.end() - 20, partial.end());
      while (tail.size() > 1)
        {
          for (int k = 0; k < (int) tail.size() - 1; k++)
            tail[k] = ( tail[k] + tail[k+1] ) / 2;
          tail.pop_back();
        }
      xsec.push_back(qT * tail[0]);
    }
  return xsec;
}

int main()
{
  apfel::SetVerbosityLevel(0);

  // Thresholds with charm and bottom masses rescaled by "r"
  const auto Thresholds = [] (double const& r) -> std::vector<double> { return {0, 0, 0, r * sqrt(2), r * 4.5}; };
  std::vector<double> ThresholdsTop = Thresholds(1);
  ThresholdsTop.push_back(175);

  // qT spectrum
  std::vector<double> qTv;
  for (int i = 0; i <= 200; i++)
    qTv.push_back(0.01 + 29.99 * pow(i / 200., 1.6));

  std::vector<std::vector<double>> columns{qTv};
  columns.push_back(Spectrum(qTv, ThresholdsTop, false, false));
  columns.push_back(Spectrum(qTv, ThresholdsTop, true,  true));
  columns.push_back(Spectrum(qTv, ThresholdsTop, true,  false));
  columns.push_back(Spectrum(qTv, ThresholdsTop, false, true));
  columns.push_back(Spectrum(qTv, Thresholds(1), false, false));
  columns.push_back(Spectrum(qTv, Thresholds(1), true,  true));
  columns.push_back(Spectrum(qTv, Thresholds(0), false, false));
  for (double const& r : {0.3, 0.1, 0.03, 0.01})
    columns.push_back(Spectrum(qTv, Thresholds(r), true, true));

  std::ofstream spectrum("../plots/MassiveDY.dat");
  spectrum << "# qT [GeV], d sigma / dQ dy dqT [pb / GeV^2]: massless, massive, massive matching only, massive evolution only; "
           << "without top quark: massless, massive, massless with nf = 5 at all scales, massive with mc and mb multiplied by 0.3, 0.1, 0.03, 0.01\n";
  spectrum << std::scientific << std::setprecision(8);
  for (int i = 0; i < (int) qTv.size(); i++)
    for (int c = 0; c < (int) columns.size(); c++)
      spectrum << columns[c][i] << (c < (int) columns.size() - 1 ? " " : "\n");

  // Luminosity, with points on both sides of the thresholds
  std::vector<double> mubv;
  for (int i = 0; i <= 160; i++)
    mubv.push_back(20 * pow(20, - i / 160.));
  for (double const& m : {sqrt(2), 4.5})
    for (double const& s : {1 - 1e-7, 1 + 1e-7})
      mubv.push_back(s * m);
  std::sort(mubv.rbegin(), mubv.rend());

  const auto Massless = Luminosity(Thresholds(1), false, false, false);
  const auto Massive  = Luminosity(Thresholds(1), true,  true,  false);
  const auto Nf5      = Luminosity(Thresholds(0), false, false, false);
  std::ofstream luminosity("../plots/MassiveDYLumi.dat");
  luminosity << "# bT [1 / GeV], mub [GeV], evolved luminosity at Q = MZ without top quark: massless, massive, massless with nf = 5 at all scales\n";
  luminosity << std::scientific << std::setprecision(10);
  for (auto const& mub : mubv)
    luminosity << bmax / mub << " " << mub << " " << Massless(mub) << " " << Massive(mub) << " " << Nf5(mub) << "\n";

  return 0;
}
