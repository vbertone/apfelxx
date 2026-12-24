//
// APFEL++ 2017
//
// Author: Valerio Bertone: valerio.bertone@cern.ch
//

#include "apfel/factorisationschemes.h"
#include "apfel/factorisationschemekernels.h"
#include "apfel/constants.h"
#include "apfel/evolutionbasisqcd.h"
#include "apfel/matchingbasisqcd.h"
#include "apfel/betaqcd.h"
#include "apfel/messages.h"
#include "apfel/timer.h"

#include <algorithm>

namespace apfel
{
  //_____________________________________________________________________________
  std::map<int, std::map<int, Set<Operator>>> InitializeSchemeChangeKernelsKrk(Grid                const& g,
                                                                               std::vector<double> const& Thresholds,
                                                                               double              const& IntEps)
  {
    report("Initializing scheme-change kernels from MSbar to Krk for space-like QCD unpolarised evolution... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // ===============================================================
    // NLO scheme-change-kernel operators
    std::map<int, std::map<int, Operator>> KNLO;
    const Operator K1ns{g, K1qqKrk{}, IntEps};
    const Operator K1qg{g, K1qgKrk{}, IntEps};
    const Operator K1gq{g, K1gqKrk{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator K1gg{g, K1ggKrk{nf}, IntEps};
        std::map<int, Operator> OK;
        OK.insert({EvolutionBasisQCD::PNSP, K1ns});
        OK.insert({EvolutionBasisQCD::PNSM, K1ns});
        OK.insert({EvolutionBasisQCD::PNSV, K1ns});
        OK.insert({EvolutionBasisQCD::PQQ,  K1ns});
        OK.insert({EvolutionBasisQCD::PQG,  2 * nf * K1qg});
        OK.insert({EvolutionBasisQCD::PGQ,  K1gq});
        OK.insert({EvolutionBasisQCD::PGG,  K1gg});
        KNLO.insert({nf, OK});
      }

    // Define object of the structure containing the kernels
    std::map<int, std::map<int, Set<Operator>>> KObj;

    // Run over active flavours
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Set<Operator>> Knf;
        Knf.insert({1, Set<Operator>{EvolutionBasisQCD{nf}, KNLO.at(nf)}});
        KObj.insert({nf, Knf});
      }
    t.stop();

    return KObj;
  }

  //_____________________________________________________________________________
  std::map<int, std::map<int, Set<Operator>>> InitializeSchemeChangeKernelsPHYS(Grid                const& g,
                                                                                std::vector<double> const& Thresholds,
                                                                                double              const& IntEps)
  {
    report("Initializing scheme-change kernels from MSbar to PHYS for space-like QCD unpolarised evolution... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // ===============================================================
    // NLO scheme-change-kernel operators
    std::map<int, std::map<int, Operator>> KNLO;
    const Operator K1ns{g, K1qqPHYS{}, IntEps};
    const Operator K1qg{g, K1qgPHYS{}, IntEps};
    const Operator K1gq{g, K1gqPHYS{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator K1gg{g, K1ggPHYS{nf}, IntEps};
        std::map<int, Operator> OK;
        OK.insert({EvolutionBasisQCD::PNSP, K1ns});
        OK.insert({EvolutionBasisQCD::PNSM, K1ns});
        OK.insert({EvolutionBasisQCD::PNSV, K1ns});
        OK.insert({EvolutionBasisQCD::PQQ,  K1ns});
        OK.insert({EvolutionBasisQCD::PQG,  2 * nf * K1qg});
        OK.insert({EvolutionBasisQCD::PGQ,  K1gq});
        OK.insert({EvolutionBasisQCD::PGG,  K1gg});
        KNLO.insert({nf, OK});
      }

    // Define object of the structure containing the kernels
    std::map<int, std::map<int, Set<Operator>>> KObj;

    // Run over active flavours
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Set<Operator>> Knf;
        Knf.insert({1, Set<Operator>{EvolutionBasisQCD{nf}, KNLO.at(nf)}});
        KObj.insert({nf, Knf});
      }
    t.stop();

    return KObj;
  }

  //_____________________________________________________________________________
  std::map<int, std::map<int, Set<Operator>>> InitializeSchemeChangeKernelsPOS(Grid                const& g,
                                                                               std::vector<double> const& Thresholds,
                                                                               double              const& IntEps)
  {
    report("Initializing scheme-change kernels from MSbar to POS for space-like QCD unpolarised evolution... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // ===============================================================
    // NLO scheme-change-kernel operators
    std::map<int, std::map<int, Operator>> KNLO;
    const Operator Zero{g, Null{},     IntEps};
    const Operator K1qg{g, K1qgPOS{}, IntEps};
    const Operator K1gq{g, K1gqPOS{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Operator> OK;
        OK.insert({EvolutionBasisQCD::PNSP, Zero});
        OK.insert({EvolutionBasisQCD::PNSM, Zero});
        OK.insert({EvolutionBasisQCD::PNSV, Zero});
        OK.insert({EvolutionBasisQCD::PQQ,  Zero});
        OK.insert({EvolutionBasisQCD::PQG,  2 * nf * K1qg});
        OK.insert({EvolutionBasisQCD::PGQ,  K1gq});
        OK.insert({EvolutionBasisQCD::PGG,  Zero});
        KNLO.insert({nf, OK});
      }

    // Define object of the structure containing the kernels
    std::map<int, std::map<int, Set<Operator>>> KObj;

    // Run over active flavours
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Set<Operator>> Knf;
        Knf.insert({1, Set<Operator>{EvolutionBasisQCD{nf}, KNLO.at(nf)}});
        KObj.insert({nf, Knf});
      }
    t.stop();

    return KObj;
  }

  //_____________________________________________________________________________
  std::map<int, std::map<int, Set<Operator>>> InitializeSchemeChangeKernelsMPOS(Grid                const& g,
                                                                                std::vector<double> const& Thresholds,
                                                                                double              const& IntEps)
  {
    report("Initializing scheme-change kernels from MSbar to MPOS for space-like QCD unpolarised evolution... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // ===============================================================
    // NLO scheme-change-kernel operators
    std::map<int, std::map<int, Operator>> KNLO;
    const Operator K1ns{g, K1qqMPOS{}, IntEps};
    const Operator K1qg{g, K1qgMPOS{}, IntEps};
    const Operator K1gq{g, K1gqMPOS{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator K1gg{g, K1ggMPOS{nf}, IntEps};
        std::map<int, Operator> OK;
        OK.insert({EvolutionBasisQCD::PNSP, K1ns});
        OK.insert({EvolutionBasisQCD::PNSM, K1ns});
        OK.insert({EvolutionBasisQCD::PNSV, K1ns});
        OK.insert({EvolutionBasisQCD::PQQ,  K1ns});
        OK.insert({EvolutionBasisQCD::PQG,  2 * nf * K1qg});
        OK.insert({EvolutionBasisQCD::PGQ,  K1gq});
        OK.insert({EvolutionBasisQCD::PGG,  K1gg});
        KNLO.insert({nf, OK});
      }

    // Define object of the structure containing the kernels
    std::map<int, std::map<int, Set<Operator>>> KObj;

    // Run over active flavours
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Set<Operator>> Knf;
        Knf.insert({1, Set<Operator>{EvolutionBasisQCD{nf}, KNLO.at(nf)}});
        KObj.insert({nf, Knf});
      }
    t.stop();

    return KObj;
  }

  //_____________________________________________________________________________
  std::map<int, std::map<int, Set<Operator>>> InitializeSchemeChangeKernelsMPOSDelta(Grid                const& g,
                                                                                     std::vector<double> const& Thresholds,
                                                                                     double              const& IntEps)
  {
    report("Initializing scheme-change kernels from MSbar to MPOSDelta for space-like QCD unpolarised evolution... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // ===============================================================
    // NLO scheme-change-kernel operators
    std::map<int, std::map<int, Operator>> KNLO;
    const Operator K1ns{g, K1qqMPOSDelta{}, IntEps};
    const Operator K1qg{g, K1qgMPOSDelta{}, IntEps};
    const Operator K1gq{g, K1gqMPOSDelta{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator K1gg{g, K1ggMPOSDelta{nf}, IntEps};
        std::map<int, Operator> OK;
        OK.insert({EvolutionBasisQCD::PNSP, K1ns});
        OK.insert({EvolutionBasisQCD::PNSM, K1ns});
        OK.insert({EvolutionBasisQCD::PNSV, K1ns});
        OK.insert({EvolutionBasisQCD::PQQ,  K1ns});
        OK.insert({EvolutionBasisQCD::PQG,  2 * nf * K1qg});
        OK.insert({EvolutionBasisQCD::PGQ,  K1gq});
        OK.insert({EvolutionBasisQCD::PGG,  K1gg});
        KNLO.insert({nf, OK});
      }

    // Define object of the structure containing the kernels
    std::map<int, std::map<int, Set<Operator>>> KObj;

    // Run over active flavours
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Set<Operator>> Knf;
        Knf.insert({1, Set<Operator>{EvolutionBasisQCD{nf}, KNLO.at(nf)}});
        KObj.insert({nf, Knf});
      }
    t.stop();

    return KObj;
  }

  //_____________________________________________________________________________
  std::map<int, std::map<int, Set<Operator>>> InitializeSchemeChangeKernelsAversa(Grid                const& g,
                                                                                  std::vector<double> const& Thresholds,
                                                                                  double              const& IntEps)
  {
    report("Initializing scheme-change kernels from MSbar to Aversa for space-like QCD unpolarised evolution... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // ===============================================================
    // NLO scheme-change-kernel operators
    std::map<int, std::map<int, Operator>> KNLO;
    const Operator K1ns{g, K1qqAversa{}, IntEps};
    const Operator K1qg{g, K1qgAversa{}, IntEps};
    const Operator K1gq{g, K1gqAversa{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator K1gg{g, K1ggAversa{nf}, IntEps};
        std::map<int, Operator> OK;
        OK.insert({EvolutionBasisQCD::PNSP, K1ns});
        OK.insert({EvolutionBasisQCD::PNSM, K1ns});
        OK.insert({EvolutionBasisQCD::PNSV, K1ns});
        OK.insert({EvolutionBasisQCD::PQQ,  K1ns});
        OK.insert({EvolutionBasisQCD::PQG,  2 * nf * K1qg});
        OK.insert({EvolutionBasisQCD::PGQ,  K1gq});
        OK.insert({EvolutionBasisQCD::PGG,  K1gg});
        KNLO.insert({nf, OK});
      }

    // Define object of the structure containing the kernels
    std::map<int, std::map<int, Set<Operator>>> KObj;

    // Run over active flavours
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Set<Operator>> Knf;
        Knf.insert({1, Set<Operator>{EvolutionBasisQCD{nf}, KNLO.at(nf)}});
        KObj.insert({nf, Knf});
      }
    t.stop();

    return KObj;
  }

  //_____________________________________________________________________________
  std::map<int, std::map<int, Set<Operator>>> InitializeSchemeChangeKernelsDIS(Grid                const& g,
                                                                               std::vector<double> const& Thresholds,
                                                                               double              const& IntEps)
  {
    report("Initializing scheme-change kernels from MSbar to DIS for space-like QCD unpolarised evolution... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // ===============================================================
    // NLO scheme-change-kernel operators
    std::map<int, std::map<int, Operator>> KNLO;
    const Operator K1ns{g, K1qqDIS{}, IntEps};
    const Operator K1qg{g, K1qgDIS{}, IntEps};
    const Operator K1gq{g, K1gqDIS{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator K1gg{g, K1ggDIS{nf}, IntEps};
        std::map<int, Operator> OK;
        OK.insert({EvolutionBasisQCD::PNSP, K1ns});
        OK.insert({EvolutionBasisQCD::PNSM, K1ns});
        OK.insert({EvolutionBasisQCD::PNSV, K1ns});
        OK.insert({EvolutionBasisQCD::PQQ,  K1ns});
        OK.insert({EvolutionBasisQCD::PQG,  2 * nf * K1qg});
        OK.insert({EvolutionBasisQCD::PGQ,  K1gq});
        OK.insert({EvolutionBasisQCD::PGG,  K1gg});
        KNLO.insert({nf, OK});
      }

    // Define object of the structure containing the kernels
    std::map<int, std::map<int, Set<Operator>>> KObj;

    // Run over active flavours
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Set<Operator>> Knf;
        Knf.insert({1, Set<Operator>{EvolutionBasisQCD{nf}, KNLO.at(nf)}});
        KObj.insert({nf, Knf});
      }
    t.stop();

    return KObj;
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> ChangeFactorisationSchemeMSbarToK(std::map<int, DglapObjects>                 const& DOMSbar,
                                                                std::map<int, std::map<int, Set<Operator>>> const& K)
  {
    // Set output equal to input
    std::map<int, DglapObjects> DOK = DOMSbar;

    // Adjust NLO splitting functions and matching conditions
    for (auto const& Knf : K)
      {
        const int nf = Knf.first;
        const std::map<int, Operator> KnfNLO = Knf.second.at(1).GetObjects();
        const std::map<int, Operator> PLO    = DOMSbar.at(nf).SplittingFunctions.at(0).GetObjects();
        const std::map<int, Operator> PMSNLO = DOMSbar.at(nf).SplittingFunctions.at(1).GetObjects();
        const std::map<int, Operator> MMSNLO = DOMSbar.at(nf).MatchingConditions.at(1).GetObjects();

        // NLO splitting functions tranformed
        std::map<int, Operator> PKNLO;
        PKNLO.insert({EvolutionBasisQCD::PNSP, PMSNLO.at(EvolutionBasisQCD::PNSP) - beta0qcd(nf) * KnfNLO.at(EvolutionBasisQCD::PNSP)});
        PKNLO.insert({EvolutionBasisQCD::PNSM, PMSNLO.at(EvolutionBasisQCD::PNSM) - beta0qcd(nf) * KnfNLO.at(EvolutionBasisQCD::PNSM)});
        PKNLO.insert({EvolutionBasisQCD::PNSV, PMSNLO.at(EvolutionBasisQCD::PNSV) - beta0qcd(nf) * KnfNLO.at(EvolutionBasisQCD::PNSV)});
        PKNLO.insert({EvolutionBasisQCD::PQQ,  PMSNLO.at(EvolutionBasisQCD::PQQ)  - beta0qcd(nf) * ( nf / 6.) * KnfNLO.at(EvolutionBasisQCD::PQQ)
                      + KnfNLO.at(EvolutionBasisQCD::PQG) * PLO.at(EvolutionBasisQCD::PGQ)
                      - ( nf / 6. ) * PLO.at(EvolutionBasisQCD::PQG) * KnfNLO.at(EvolutionBasisQCD::PGQ)});
        PKNLO.insert({EvolutionBasisQCD::PQG,  PMSNLO.at(EvolutionBasisQCD::PQG)  - beta0qcd(nf) * KnfNLO.at(EvolutionBasisQCD::PQG)
                      + KnfNLO.at(EvolutionBasisQCD::PQQ) * PLO.at(EvolutionBasisQCD::PQG) + KnfNLO.at(EvolutionBasisQCD::PQG) * PLO.at(EvolutionBasisQCD::PGG)
                      - ( 6. / nf ) * PLO.at(EvolutionBasisQCD::PQQ) * KnfNLO.at(EvolutionBasisQCD::PQG) - PLO.at(EvolutionBasisQCD::PQG) * KnfNLO.at(EvolutionBasisQCD::PGG)});
        PKNLO.insert({EvolutionBasisQCD::PGQ,  PMSNLO.at(EvolutionBasisQCD::PGQ)  - beta0qcd(nf) * ( nf / 6. ) * KnfNLO.at(EvolutionBasisQCD::PGQ)
                      + KnfNLO.at(EvolutionBasisQCD::PGQ) * PLO.at(EvolutionBasisQCD::PQQ) + KnfNLO.at(EvolutionBasisQCD::PGG) * PLO.at(EvolutionBasisQCD::PGQ)
                      - PLO.at(EvolutionBasisQCD::PGQ) * KnfNLO.at(EvolutionBasisQCD::PQQ) - ( nf / 6. ) * PLO.at(EvolutionBasisQCD::PGG) * KnfNLO.at(EvolutionBasisQCD::PGQ)});
        PKNLO.insert({EvolutionBasisQCD::PGG,  PMSNLO.at(EvolutionBasisQCD::PGG)  - beta0qcd(nf) * KnfNLO.at(EvolutionBasisQCD::PGG)
                      + KnfNLO.at(EvolutionBasisQCD::PGQ) * PLO.at(EvolutionBasisQCD::PQG)
                      - ( 6. / nf ) * PLO.at(EvolutionBasisQCD::PGQ) * KnfNLO.at(EvolutionBasisQCD::PQG)});

        // Replace NLO splitting functions
        DOK[nf].SplittingFunctions[1].SetObjects(PKNLO);

        // NLO matching conditions tranformed
        std::map<int, Operator> MKNLO;
        if (K.contains(nf+1))
          {
            MKNLO.insert({MatchingBasisQCD::M0,  MMSNLO.at(MatchingBasisQCD::M0)});
            MKNLO.insert({MatchingBasisQCD::M1,  MMSNLO.at(MatchingBasisQCD::M1) + K.at(nf+1).at(1).at(EvolutionBasisQCD::PGG) - KnfNLO.at(EvolutionBasisQCD::PGG)});
            MKNLO.insert({MatchingBasisQCD::M2,  MMSNLO.at(MatchingBasisQCD::M2)});
            MKNLO.insert({MatchingBasisQCD::M3,  MMSNLO.at(MatchingBasisQCD::M3)});
            MKNLO.insert({MatchingBasisQCD::M4,  MMSNLO.at(MatchingBasisQCD::M4) + K.at(nf+1).at(1).at(EvolutionBasisQCD::PQG) - KnfNLO.at(EvolutionBasisQCD::PQG)});
            MKNLO.insert({MatchingBasisQCD::M5,  MMSNLO.at(MatchingBasisQCD::M5)});
            MKNLO.insert({MatchingBasisQCD::M6,  MMSNLO.at(MatchingBasisQCD::M6)});
            MKNLO.insert({MatchingBasisQCD::M7,  MMSNLO.at(MatchingBasisQCD::M7)});
            MKNLO.insert({MatchingBasisQCD::M8,  MMSNLO.at(MatchingBasisQCD::M8) + K.at(nf+1).at(1).at(EvolutionBasisQCD::PQG) - KnfNLO.at(EvolutionBasisQCD::PQG)});
            MKNLO.insert({MatchingBasisQCD::M9,  MMSNLO.at(MatchingBasisQCD::M9)});
            MKNLO.insert({MatchingBasisQCD::M10, MMSNLO.at(MatchingBasisQCD::M10)});
            MKNLO.insert({MatchingBasisQCD::M11, MMSNLO.at(MatchingBasisQCD::M11)});
            MKNLO.insert({MatchingBasisQCD::M12, MMSNLO.at(MatchingBasisQCD::M12)});
          }

        // Replace NLO matching conditions
        DOK[nf].MatchingConditions[1].SetObjects(MKNLO);
      }

    return DOK;
  }

  //_____________________________________________________________________________
  Set<Distribution> ChangeFactorisationSchemeMSbarToK(Set<Distribution>                           const& fMSbar,
                                                      std::map<int, std::map<int, Set<Operator>>> const& K,
                                                      int                                         const& nf,
                                                      double                                      const& as)
  {
    // Set output equal to input
    Set<Distribution> fK = fMSbar;

    // Accumulate the perturbative corrections
    for (auto const& Kk : K.at(nf))
      {
        // Adjust the normalisation of the PQQ and PGQ entries for the
        // direct application of the operators to the distributions.
        Set<Operator> Kloc = Kk.second;
        std::map<int, Operator> Kobj = Kloc.GetObjects();
        Kobj.at(EvolutionBasisQCD::PQQ) *= nf / 6.;
        Kobj.at(EvolutionBasisQCD::PGQ) *= nf / 6.;
        Kloc.SetObjects(Kobj);
        fK += pow(as / FourPi, Kk.first) * ( Kloc * fMSbar );
      }
    return fK;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> ChangeFactorisationSchemeMSbarToK(std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> const& FOMSbar,
                                                                                                                       std::map<int, std::map<int, Set<Operator>>>                                        const& K)
  {
    // Define object of the structure containing the DglapObjects
    const auto FOK = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Get structure function objectes at the current scale
      StructureFunctionObjects FOKQ = FOMSbar(Q, Ch);

      // Get scheme-change kernels at the current nf
      const std::map<int, Operator> K1k = K.at(FOKQ.nf).at(1).GetObjects();

      // F3-like objects (singlet skipped): CS acts on the valence,
      // which does not mix with the gluon. CNS acts on the V's if T3
      // is skipped.
      const auto Skipped = [&] (int const& i) -> bool{ return std::find(FOKQ.skip.begin(), FOKQ.skip.end(), i) != FOKQ.skip.end(); };
      const bool Valence = Skipped(DISNCBasis::SIGMA);
      const int  KNS     = (Skipped(DISNCBasis::T3) ? EvolutionBasisQCD::PNSM : EvolutionBasisQCD::PNSP);

      // Modify single structure function components
      for (int k = 0; k <= 6; k++)
        {
          std::map<int, Operator> FOKQC0k = FOKQ.C0[k].GetObjects();
          std::map<int, Operator> FOKQC1k = FOKQ.C1[k].GetObjects();

          // Only the CNS, CS, and CG operands change. Any other
          // operand (e.g. CQ11 and CG11 of the fl11 contributions,
          // which vanish at LO) is left untouched.
          std::map<int, Operator> FOKC1k = FOKQC1k;
          FOKC1k.at(DISNCBasis::CNS) = FOKQC1k.at(DISNCBasis::CNS) - FOKQC0k.at(DISNCBasis::CNS) * K1k.at(KNS);
          if (Valence)
            FOKC1k.at(DISNCBasis::CS) = FOKQC1k.at(DISNCBasis::CS) - FOKQC0k.at(DISNCBasis::CS) * K1k.at(EvolutionBasisQCD::PNSV);
          else
            {
              FOKC1k.at(DISNCBasis::CS) = FOKQC1k.at(DISNCBasis::CS) - FOKQC0k.at(DISNCBasis::CS) * K1k.at(EvolutionBasisQCD::PQQ) - FOKQC0k.at(DISNCBasis::CG) * K1k.at(EvolutionBasisQCD::PGQ);
              FOKC1k.at(DISNCBasis::CG) = FOKQC1k.at(DISNCBasis::CG) - ( 1. / FOKQ.nf ) * FOKQC0k.at(DISNCBasis::CS) * K1k.at(EvolutionBasisQCD::PQG) - FOKQC0k.at(DISNCBasis::CG) * K1k.at(EvolutionBasisQCD::PGG);
            }
          FOKQ.C1[k].SetObjects(FOKC1k);
        }
      return FOKQ;
    };

    // Return modified structure function object
    return FOK;
  }
}
