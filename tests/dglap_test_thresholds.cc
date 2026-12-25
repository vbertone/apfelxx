//
// APFEL++ 2017
//
// Author: Valerio Bertone: valerio.bertone@cern.ch
//

#include <apfel/apfelxx.h>
#include <iomanip>

int main()
{
  // Quark masses, thresholds different from the masses, and
  // perturbative order
  const std::vector<double> Masses{0, 0, 0, 1.4, 4.75};
  const std::vector<double> Thresholds{0, 0, 0, 2.8, 9.5};
  const int PerturbativeOrder = 3;

  // Initial and final scales
  const double mu0 = 2;
  const double mu  = 100;

  // Running coupling
  apfel::AlphaQCD a{0.3, mu0, Masses, Thresholds, PerturbativeOrder};
  const apfel::TabulateObject<double> Alphas{a, 100, 0.9, 1001, 3};
  const auto as = [&] (double const& mu) -> double{ return Alphas.Evaluate(mu); };

  // x-space grid
  const apfel::Grid g{{apfel::SubGrid{100, 1e-5, 3}, apfel::SubGrid{60, 1e-1, 3}, apfel::SubGrid{50, 6e-1, 3}, apfel::SubGrid{50, 8e-1, 3}}};

  // DGLAP objects
  const auto DglapObj = InitializeDglapObjectsQCD(g, Masses, Thresholds, false, 1e-5, true);

  // Evolve upwards through the charm and bottom thresholds
  const auto EvolvedUp = BuildDglap(DglapObj, apfel::LHToyPDFs, mu0, PerturbativeOrder, as);
  const std::map<int, apfel::Distribution> EvPDFs = EvolvedUp->Evaluate(mu).GetObjects();
  const std::map<int, apfel::Distribution> PDFsUp = apfel::QCDEvToPhys(EvPDFs);

  // Evolve back downwards to the initial scale
  const auto EvolvedDown = BuildDglap(DglapObj, [&] (double const& x, double const&) -> std::map<int, double>
  {
    std::map<int, double> f;
    for (auto const& d : EvPDFs)
      f.insert({d.first, d.second.Evaluate(x)});
    return f;
  }, mu, PerturbativeOrder, as);
  const std::map<int, apfel::Distribution> PDFsDown = apfel::QCDEvToPhys(EvolvedDown->Evaluate(mu0).GetObjects());

  // Print results
  const std::vector<double> xlha{1e-4, 1e-3, 1e-2, 1e-1, 3e-1, 5e-1, 7e-1};
  std::cout << std::scientific << std::setprecision(6);
  std::cout << "\nN3LO evolution with thresholds at twice the masses from mu0 = " << mu0 << " GeV to mu = " << mu << " GeV" << std::endl;
  std::cout << "      x             u+            s+            c+            b+          gluon" << std::endl;
  for (double const& x : xlha)
    {
      std::cout << std::setw(13) << x;
      for (int const& i : {2, 3, 4, 5})
        std::cout << std::setw(14) << (PDFsUp.at(i) + PDFsUp.at(-i)).Evaluate(x);
      std::cout << std::setw(14) << PDFsUp.at(0).Evaluate(x) << std::endl;
    }

  std::cout << "\nEvolution back to mu0: ratio to the initial PDFs, and heavy quarks left over relative to the gluon" << std::endl;
  std::cout << "      x             u+            s+          gluon         c+/g          b+/g" << std::endl;
  for (double const& x : xlha)
    {
      const std::map<int, double> In = apfel::QCDEvToPhys(apfel::LHToyPDFs(x, mu0));
      std::cout << std::setw(13) << x;
      for (int const& i : {2, 3})
        std::cout << std::setw(14) << (PDFsDown.at(i) + PDFsDown.at(-i)).Evaluate(x) / ( In.at(i) + In.at(-i) );
      std::cout << std::setw(14) << PDFsDown.at(0).Evaluate(x) / In.at(0);
      for (int const& i : {4, 5})
        std::cout << std::setw(14) << (PDFsDown.at(i) + PDFsDown.at(-i)).Evaluate(x) / In.at(0);
      std::cout << std::endl;
    }

  return 0;
}
