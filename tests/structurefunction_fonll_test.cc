//
// APFEL++ 2017
//
// Author: Valerio Bertone: valerio.bertone@cern.ch
//

#include <apfel/apfelxx.h>

#include <iomanip>

int main()
{
  apfel::Banner();

  // x-space grid
  const apfel::Grid g{{apfel::SubGrid{100,1e-5,3}, apfel::SubGrid{60,1e-1,3}, apfel::SubGrid{50,6e-1,3}, apfel::SubGrid{50,8e-1,3}}};

  // Initial scale
  const double mu0 = sqrt(2);

  // Vectors of masses and thresholds. Charm and bottom are activated at
  // twice their masses, while top is never active.
  const std::vector<double> Masses{0, 0, 0, sqrt(2), 4.5, 175};
  const std::vector<double> Thresholds{0, 0, 0, 2 * sqrt(2), 9};

  // Effective charges
  const std::function<std::vector<double>(double const&)> fBq = [=] (double const& Q) -> std::vector<double> { return apfel::ElectroWeakCharges(Q, false); };

  // Initialize evolution kernels and coefficient functions
  const auto DglapObj = InitializeDglapObjectsQCD(g, Masses, Thresholds, false, 1e-5, true);
  const auto F2Obj = InitializeF2NCObjectsFONLL(g, Masses, Thresholds);
  const auto FLObj = InitializeFLNCObjectsFONLL(g, Masses, Thresholds);

  // NNLO and NNNLO
  for (int const& PerturbativeOrder : {2, 3})
    {
      // Running coupling
      apfel::AlphaQCD a{0.35, sqrt(2), Masses, Thresholds, PerturbativeOrder};
      const apfel::TabulateObject<double> Alphas{a, 100, 0.9, 1001, 3};
      const auto as = [&] (double const& mu) -> double{ return Alphas.Evaluate(mu); };

      // Construct the DGLAP object and tabulate PDFs
      const auto EvolvedPDFs = BuildDglap(DglapObj, apfel::LHToyPDFs, mu0, PerturbativeOrder, as);
      const apfel::TabulateObject<apfel::Set<apfel::Distribution>> TabulatedPDFs{*EvolvedPDFs, 50, 1, 1000, 3};
      const auto PDFs = [&] (double const& x, double const& Q) -> std::map<int, double> { return TabulatedPDFs.EvaluateMapxQ(x, Q); };

      // Build structure functions
      const auto F2 = BuildStructureFunctions(F2Obj, PDFs, PerturbativeOrder, as, fBq);
      const auto FL = BuildStructureFunctions(FLObj, PDFs, PerturbativeOrder, as, fBq);

      // Print results with zero, one, and two active heavy quarks
      const std::vector<double> xlha = {1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 3e-1, 5e-1, 7e-1};
      for (double const& Q : {2., 5., 100.})
        {
          const apfel::Distribution F2total  = F2.at(0).Evaluate(Q);
          const apfel::Distribution F2charm  = F2.at(4).Evaluate(Q);
          const apfel::Distribution F2bottom = F2.at(5).Evaluate(Q);
          const apfel::Distribution FLtotal  = FL.at(0).Evaluate(Q);
          const apfel::Distribution FLcharm  = FL.at(4).Evaluate(Q);
          const apfel::Distribution FLbottom = FL.at(5).Evaluate(Q);

          std::cout << std::scientific << std::endl;
          std::cout << "Q = " << std::setprecision(1) << Q << " GeV, nf = " << apfel::NF(Q, Thresholds) << ", perturbative order = " << PerturbativeOrder << std::endl;
          std::cout << "    x   "
                    << "   F2total  "
                    << "   F2charm  "
                    << "  F2bottom  "
                    << "   FLtotal  "
                    << "   FLcharm  "
                    << "  FLbottom  "
                    << std::endl;
          for (double const& x : xlha)
            std::cout << std::setprecision(1) << x << "  " << std::setprecision(4)
                      << F2total.Evaluate(x)  << "  "
                      << F2charm.Evaluate(x)  << "  "
                      << F2bottom.Evaluate(x) << "  "
                      << FLtotal.Evaluate(x)  << "  "
                      << FLcharm.Evaluate(x)  << "  "
                      << FLbottom.Evaluate(x) << "  "
                      << std::endl;
        }
    }
  std::cout << std::endl;

  return 0;
}
