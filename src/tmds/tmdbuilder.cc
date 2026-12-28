//
// APFEL++ 2017
//
// Author: Valerio Bertone: valerio.bertone@cern.ch
//

#include "apfel/tmdbuilder.h"
#include "apfel/timer.h"
#include "apfel/matchingfunctionspdf.h"
#include "apfel/matchingfunctionsff.h"
#include "apfel/evolutionbasisqcd.h"
#include "apfel/matchingbasisqcd.h"
#include "apfel/splittingfunctionsunp_sl.h"
#include "apfel/betaqcd.h"
#include "apfel/gammak.h"
#include "apfel/gammaf.h"
#include "apfel/kcs.h"
#include "apfel/hardfactors.h"
#include "apfel/tools.h"
#include "apfel/integrator.h"
#include "apfel/tmcoperator.h"

namespace apfel
{
  //_____________________________________________________________________________
  std::map<int, TmdObjects> InitializeTmdObjects(Grid                const& g,
                                                 std::vector<double> const& Thresholds,
                                                 double              const& IntEps)
  {
    // Initialise space-like and time-like splitting functions on the
    // grid required to compute the log terms of the matching
    // functions.
    const std::map<int, DglapObjects> DglapObjpdf = InitializeDglapObjectsQCDOme(g, Thresholds, false, IntEps);
    const std::map<int, DglapObjects> DglapObjff  = InitializeDglapObjectsQCDT(g, Thresholds, false, IntEps);

    report("Initializing TMD objects for matching and evolution... ");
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
    // LO matching functions operators
    std::map<int, std::map<int, Operator>> C00;
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, Id});
        OM.insert({EvolutionBasisQCD::PNSM, Id});
        OM.insert({EvolutionBasisQCD::PNSV, Id});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * Id});
        OM.insert({EvolutionBasisQCD::PQG,  Zero});
        OM.insert({EvolutionBasisQCD::PGQ,  Zero});
        OM.insert({EvolutionBasisQCD::PGG,  Id});
        C00.insert({nf, OM});
      }

    // ===============================================================
    // NLO matching functions operators
    // PDFs
    std::map<int, std::map<int, Operator>> C10pdf;
    const Operator O1nspdf{g, C1nspdf{}, IntEps};
    const Operator O1qgpdf{g, C1qgpdf{}, IntEps};
    const Operator O1gqpdf{g, C1gqpdf{}, IntEps};
    const Operator O1ggpdf{g, C1ggpdf{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O1nspdf});
        OM.insert({EvolutionBasisQCD::PNSM, O1nspdf});
        OM.insert({EvolutionBasisQCD::PNSV, O1nspdf});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O1nspdf});
        OM.insert({EvolutionBasisQCD::PQG,           nf * O1qgpdf});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O1gqpdf});
        OM.insert({EvolutionBasisQCD::PGG,                O1ggpdf});
        C10pdf.insert({nf, OM});
      }

    // Terms proportion to one power of log(mu0/mub)
    std::map<int, std::map<int, Operator>> C11pdf;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O11gmVq = gammaFq0() * Id;
        const Operator O11gmVg = gammaFg0(nf) * Id;
        const auto P0 = DglapObjpdf.at(nf).SplittingFunctions.at(0);
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O11gmVq - 2 * P0.at(0)});
        OM.insert({EvolutionBasisQCD::PNSM, O11gmVq - 2 * P0.at(1)});
        OM.insert({EvolutionBasisQCD::PNSV, O11gmVq - 2 * P0.at(2)});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O11gmVq - 2 * P0.at(3)});
        OM.insert({EvolutionBasisQCD::PQG,                        - 2 * P0.at(4)});
        OM.insert({EvolutionBasisQCD::PGQ,                        - 2 * P0.at(5)});
        OM.insert({EvolutionBasisQCD::PGG,                O11gmVg - 2 * P0.at(6)});
        C11pdf.insert({nf, OM});
      }

    // Terms proportion to two powers of log(mu0/mub)
    std::map<int, std::map<int, Operator>> C12;
    const Operator O12gmKq = - CF * gammaK0() / 2 * Id;
    const Operator O12gmKg = - CA * gammaK0() / 2 * Id;
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O12gmKq});
        OM.insert({EvolutionBasisQCD::PNSM, O12gmKq});
        OM.insert({EvolutionBasisQCD::PNSV, O12gmKq});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O12gmKq});
        OM.insert({EvolutionBasisQCD::PQG,                Zero});
        OM.insert({EvolutionBasisQCD::PGQ,                Zero});
        OM.insert({EvolutionBasisQCD::PGG,                O12gmKg});
        C12.insert({nf, OM});
      }

    // FFs
    std::map<int, std::map<int, Operator>> C10ff;
    const Operator O1nsff{g, C1nsff{}, IntEps};
    const Operator O1qgff{g, C1qgff{}, IntEps};
    const Operator O1gqff{g, C1gqff{}, IntEps};
    const Operator O1ggff{g, C1ggff{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O1nsff});
        OM.insert({EvolutionBasisQCD::PNSM, O1nsff});
        OM.insert({EvolutionBasisQCD::PNSV, O1nsff});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O1nsff});
        OM.insert({EvolutionBasisQCD::PQG,           nf * O1qgff});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O1gqff});
        OM.insert({EvolutionBasisQCD::PGG,                O1ggff});
        C10ff.insert({nf, OM});
      }

    // Terms proportion to one power of log(mu0/mub)
    std::map<int, std::map<int, Operator>> C11ff;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O11gmVq = gammaFq0() * Id;
        const Operator O11gmVg = gammaFg0(nf) * Id;
        const auto P0 = DglapObjff.at(nf).SplittingFunctions.at(0);
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O11gmVq - 2 * P0.at(0)});
        OM.insert({EvolutionBasisQCD::PNSM, O11gmVq - 2 * P0.at(1)});
        OM.insert({EvolutionBasisQCD::PNSV, O11gmVq - 2 * P0.at(2)});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O11gmVq - 2 * P0.at(3)});
        OM.insert({EvolutionBasisQCD::PQG,                        - 2 * P0.at(4)});
        OM.insert({EvolutionBasisQCD::PGQ,                        - 2 * P0.at(5)});
        OM.insert({EvolutionBasisQCD::PGG,                O11gmVg - 2 * P0.at(6)});
        C11ff.insert({nf, OM});
      }

    // Terms proportion to two powers of log(mu0/mub) equal to that of
    // PDFs.

    // ===============================================================
    // NNLO matching functions operators
    // PDFs
    std::map<int, std::map<int, Operator>> C20pdf;
    const Operator O2pspdf{g, C2pspdf{}, IntEps};
    const Operator O2qgpdf{g, C2qgpdf{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O2gqpdf {g, C2gqpdf{nf},  IntEps};
        const Operator O2ggpdf {g, C2ggpdf{nf},  IntEps};
        const Operator O2nsppdf{g, C2nsppdf{nf}, IntEps};
        const Operator O2nsmpdf{g, C2nsmpdf{nf}, IntEps};
        const Operator O2qqpdf = O2nsppdf + nf * O2pspdf;
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O2nsppdf});
        OM.insert({EvolutionBasisQCD::PNSM, O2nsmpdf});
        OM.insert({EvolutionBasisQCD::PNSV, O2nsmpdf});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O2qqpdf});
        OM.insert({EvolutionBasisQCD::PQG,           nf * O2qgpdf});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O2gqpdf});
        OM.insert({EvolutionBasisQCD::PGG,                O2ggpdf});
        C20pdf.insert({nf, OM});
      }

    // Terms proportion to one power of log(mu0/mub)
    std::map<int, std::map<int, Operator>> C21pdf;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const double b0   = beta0qcd(nf);
        const double gFq0 = gammaFq0();
        const double gFg0 = gammaFg0(nf);
        const Operator O21gmVq = ( gammaFq1(nf) + CF * KCS10(nf) ) * Id;
        const Operator O21gmVg = ( gammaFg1(nf) + CA * KCS10(nf) ) * Id;
        const auto P0 = DglapObjpdf.at(nf).SplittingFunctions.at(0);
        const auto P1 = DglapObjpdf.at(nf).SplittingFunctions.at(1);
        const auto C1 = C10pdf.at(nf);
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O21gmVq - 2 * P1.at(0) + ( gFq0 + 2 * b0 ) * C1.at(0) - 2 * C1.at(0) * P0.at(0)});
        OM.insert({EvolutionBasisQCD::PNSM, O21gmVq - 2 * P1.at(1) + ( gFq0 + 2 * b0 ) * C1.at(1) - 2 * C1.at(1) * P0.at(1)});
        OM.insert({EvolutionBasisQCD::PNSV, O21gmVq - 2 * P1.at(2) + ( gFq0 + 2 * b0 ) * C1.at(2) - 2 * C1.at(2) * P0.at(2)});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O21gmVq - 2 * P1.at(3) + ( gFq0 + 2 * b0 ) * C1.at(3) - 2 * ( ( 6. / nf ) * C1.at(3) * P0.at(3) + C1.at(4) * P0.at(5) )});
        OM.insert({EvolutionBasisQCD::PQG,                        - 2 * P1.at(4) + ( gFq0 + 2 * b0 ) * C1.at(4) - 2 * ( ( 6. / nf ) * C1.at(3) * P0.at(4) + C1.at(4) * P0.at(6) )});
        OM.insert({EvolutionBasisQCD::PGQ,                        - 2 * P1.at(5) + ( gFg0 + 2 * b0 ) * C1.at(5) - 2 * ( ( 6. / nf ) * C1.at(5) * P0.at(3) + C1.at(6) * P0.at(5) )});
        OM.insert({EvolutionBasisQCD::PGG,                O21gmVg - 2 * P1.at(6) + ( gFg0 + 2 * b0 ) * C1.at(6) - 2 * ( ( 6. / nf ) * C1.at(5) * P0.at(4) + C1.at(6) * P0.at(6) )});
        C21pdf.insert({nf, OM});
      }

    // Terms proportion to two powers of log(mu0/mub)
    std::map<int, std::map<int, Operator>> C22pdf;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const double b0   = beta0qcd(nf);
        const double gK0  = gammaK0();
        const double gK1  = gammaK1(nf);
        const double gFq0 = gammaFq0();
        const double gFg0 = gammaFg0(nf);
        const Operator O22gmVq = ( b0 * gFq0 + pow(gFq0, 2) / 2 - CF * gK1 / 2 ) * Id;
        const Operator O22gmVg = ( b0 * gFg0 + pow(gFg0, 2) / 2 - CA * gK1 / 2 ) * Id;
        const auto P0 = DglapObjpdf.at(nf).SplittingFunctions.at(0);
        const auto C1 = C10pdf.at(nf);
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O22gmVq - 2 * ( b0 + gFq0 ) * P0.at(0) - CF * gK0 / 2 * C1.at(0) + 2 * P0.at(0) * P0.at(0)});
        OM.insert({EvolutionBasisQCD::PNSM, O22gmVq - 2 * ( b0 + gFq0 ) * P0.at(1) - CF * gK0 / 2 * C1.at(1) + 2 * P0.at(1) * P0.at(1)});
        OM.insert({EvolutionBasisQCD::PNSV, O22gmVq - 2 * ( b0 + gFq0 ) * P0.at(2) - CF * gK0 / 2 * C1.at(2) + 2 * P0.at(2) * P0.at(2)});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O22gmVq - 2 * ( b0 + gFq0 ) * P0.at(3) - CF * gK0 / 2 * C1.at(3) + 2 * ( ( 6. / nf ) * P0.at(3) * P0.at(3) + P0.at(4) * P0.at(5) )});
        OM.insert({EvolutionBasisQCD::PQG,                        - 2 * ( b0 + gFq0 ) * P0.at(4) - CF * gK0 / 2 * C1.at(4) + 2 * ( ( 6. / nf ) * P0.at(3) * P0.at(4) + P0.at(4) * P0.at(6) )});
        OM.insert({EvolutionBasisQCD::PGQ,                        - 2 * ( b0 + gFg0 ) * P0.at(5) - CA * gK0 / 2 * C1.at(5) + 2 * ( ( 6. / nf ) * P0.at(5) * P0.at(3) + P0.at(6) * P0.at(5) )});
        OM.insert({EvolutionBasisQCD::PGG,                O22gmVg - 2 * ( b0 + gFg0 ) * P0.at(6) - CA * gK0 / 2 * C1.at(6) + 2 * ( ( 6. / nf ) * P0.at(5) * P0.at(4) + P0.at(6) * P0.at(6) )});
        C22pdf.insert({nf, OM});
      }

    // Terms proportion to three powers of log(mu0/mub)
    std::map<int, std::map<int, Operator>> C23pdf;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const double b0   = beta0qcd(nf);
        const double gK0  = gammaK0();
        const double gFq0 = gammaFq0();
        const double gFg0 = gammaFg0(nf);
        const Operator O23gmVq = CF * gK0 * ( - gFq0 / 2 - 2 * b0 / 3 ) * Id;
        const Operator O23gmVg = CA * gK0 * ( - gFg0 / 2 - 2 * b0 / 3 ) * Id;
        const auto P0 = DglapObjpdf.at(nf).SplittingFunctions.at(0);
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O23gmVq + CF * gK0 * P0.at(0)});
        OM.insert({EvolutionBasisQCD::PNSM, O23gmVq + CF * gK0 * P0.at(1)});
        OM.insert({EvolutionBasisQCD::PNSV, O23gmVq + CF * gK0 * P0.at(2)});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O23gmVq + CF * gK0 * P0.at(3)});
        OM.insert({EvolutionBasisQCD::PQG,                        + CF * gK0 * P0.at(4)});
        OM.insert({EvolutionBasisQCD::PGQ,                        + CA * gK0 * P0.at(5)});
        OM.insert({EvolutionBasisQCD::PGG,                O23gmVg + CA * gK0 * P0.at(6)});
        C23pdf.insert({nf, OM});
      }

    // Terms proportion to four powers of log(mu0/mub)
    std::map<int, std::map<int, Operator>> C24;
    const double gK0 = gammaK0();
    const Operator O24gmVq = pow(CF * gK0, 2) / 8 * Id;
    const Operator O24gmVg = pow(CA * gK0, 2) / 8 * Id;
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O24gmVq});
        OM.insert({EvolutionBasisQCD::PNSM, O24gmVq});
        OM.insert({EvolutionBasisQCD::PNSV, O24gmVq});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O24gmVq});
        OM.insert({EvolutionBasisQCD::PQG,                Zero});
        OM.insert({EvolutionBasisQCD::PGQ,                Zero});
        OM.insert({EvolutionBasisQCD::PGG,                O24gmVg});
        C24.insert({nf, OM});
      }

    // FFs
    std::map<int, std::map<int, Operator>> C20ff;
    const Operator O2psff{g, C2psff{}, IntEps};
    const Operator O2qgff{g, C2qgff{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O2gqff {g, C2gqff{nf},  IntEps};
        const Operator O2ggff {g, C2ggff{nf},  IntEps};
        const Operator O2nspff{g, C2nspff{nf}, IntEps};
        const Operator O2nsmff{g, C2nsmff{nf}, IntEps};
        const Operator O2qqff = O2nspff + nf * O2psff;
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O2nspff});
        OM.insert({EvolutionBasisQCD::PNSM, O2nsmff});
        OM.insert({EvolutionBasisQCD::PNSV, O2nsmff});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O2qqff});
        OM.insert({EvolutionBasisQCD::PQG,           nf * O2qgff});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O2gqff});
        OM.insert({EvolutionBasisQCD::PGG,                O2ggff});
        C20ff.insert({nf, OM});
      }

    // Terms proportion to one power of log(mu0/mub)
    std::map<int, std::map<int, Operator>> C21ff;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const double b0   = beta0qcd(nf);
        const double gFq0 = gammaFq0();
        const double gFg0 = gammaFg0(nf);
        const Operator O21gmVq = ( gammaFq1(nf) + CF * KCS10(nf) ) * Id;
        const Operator O21gmVg = ( gammaFg1(nf) + CA * KCS10(nf) ) * Id;
        const auto P0 = DglapObjff.at(nf).SplittingFunctions.at(0);
        const auto P1 = DglapObjff.at(nf).SplittingFunctions.at(1);
        const auto C1 = C10ff.at(nf);
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O21gmVq - 2 * P1.at(0) + ( gFq0 + 2 * b0 ) * C1.at(0) - 2 * C1.at(0) * P0.at(0)});
        OM.insert({EvolutionBasisQCD::PNSM, O21gmVq - 2 * P1.at(1) + ( gFq0 + 2 * b0 ) * C1.at(1) - 2 * C1.at(1) * P0.at(1)});
        OM.insert({EvolutionBasisQCD::PNSV, O21gmVq - 2 * P1.at(2) + ( gFq0 + 2 * b0 ) * C1.at(2) - 2 * C1.at(2) * P0.at(2)});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O21gmVq - 2 * P1.at(3) + ( gFq0 + 2 * b0 ) * C1.at(3) - 2 * ( ( 6. / nf ) * C1.at(3) * P0.at(3) + C1.at(4) * P0.at(5) )});
        OM.insert({EvolutionBasisQCD::PQG,                        - 2 * P1.at(4) + ( gFq0 + 2 * b0 ) * C1.at(4) - 2 * ( ( 6. / nf ) * C1.at(3) * P0.at(4) + C1.at(4) * P0.at(6) )});
        OM.insert({EvolutionBasisQCD::PGQ,                        - 2 * P1.at(5) + ( gFg0 + 2 * b0 ) * C1.at(5) - 2 * ( ( 6. / nf ) * C1.at(5) * P0.at(3) + C1.at(6) * P0.at(5) )});
        OM.insert({EvolutionBasisQCD::PGG,                O21gmVg - 2 * P1.at(6) + ( gFg0 + 2 * b0 ) * C1.at(6) - 2 * ( ( 6. / nf ) * C1.at(5) * P0.at(4) + C1.at(6) * P0.at(6) )});
        C21ff.insert({nf, OM});
      }

    // Terms proportion to two powers of log(mu0/mub)
    std::map<int, std::map<int, Operator>> C22ff;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const double b0   = beta0qcd(nf);
        const double gK0  = gammaK0();
        const double gK1  = gammaK1(nf);
        const double gFq0 = gammaFq0();
        const double gFg0 = gammaFg0(nf);
        const Operator O22gmVq = ( b0 * gFq0 + pow(gFq0, 2) / 2 - CF * gK1 / 2 ) * Id;
        const Operator O22gmVg = ( b0 * gFg0 + pow(gFg0, 2) / 2 - CA * gK1 / 2 ) * Id;
        const auto P0 = DglapObjff.at(nf).SplittingFunctions.at(0);
        const auto C1 = C10ff.at(nf);
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O22gmVq - 2 * ( b0 + gFq0 ) * P0.at(0) - CF * gK0 / 2 * C1.at(0) + 2 * P0.at(0) * P0.at(0)});
        OM.insert({EvolutionBasisQCD::PNSM, O22gmVq - 2 * ( b0 + gFq0 ) * P0.at(1) - CF * gK0 / 2 * C1.at(1) + 2 * P0.at(1) * P0.at(1)});
        OM.insert({EvolutionBasisQCD::PNSV, O22gmVq - 2 * ( b0 + gFq0 ) * P0.at(2) - CF * gK0 / 2 * C1.at(2) + 2 * P0.at(2) * P0.at(2)});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O22gmVq - 2 * ( b0 + gFq0 ) * P0.at(3) - CF * gK0 / 2 * C1.at(3) + 2 * ( ( 6. / nf ) * P0.at(3) * P0.at(3) + P0.at(4) * P0.at(5) )});
        OM.insert({EvolutionBasisQCD::PQG,                        - 2 * ( b0 + gFq0 ) * P0.at(4) - CF * gK0 / 2 * C1.at(4) + 2 * ( ( 6. / nf ) * P0.at(3) * P0.at(4) + P0.at(4) * P0.at(6) )});
        OM.insert({EvolutionBasisQCD::PGQ,                        - 2 * ( b0 + gFg0 ) * P0.at(5) - CA * gK0 / 2 * C1.at(5) + 2 * ( ( 6. / nf ) * P0.at(5) * P0.at(3) + P0.at(6) * P0.at(5) )});
        OM.insert({EvolutionBasisQCD::PGG,                O22gmVg - 2 * ( b0 + gFg0 ) * P0.at(6) - CA * gK0 / 2 * C1.at(6) + 2 * ( ( 6. / nf ) * P0.at(5) * P0.at(4) + P0.at(6) * P0.at(6) )});
        C22ff.insert({nf, OM});
      }

    // Terms proportion to three powers of log(mu0/mub)
    std::map<int, std::map<int, Operator>> C23ff;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const double b0   = beta0qcd(nf);
        const double gK0  = gammaK0();
        const double gFq0 = gammaFq0();
        const double gFg0 = gammaFg0(nf);
        const Operator O23gmVq = CF * gK0 * ( - gFq0 / 2 - 2 * b0 / 3 ) * Id;
        const Operator O23gmVg = CA * gK0 * ( - gFg0 / 2 - 2 * b0 / 3 ) * Id;
        const auto P0 = DglapObjff.at(nf).SplittingFunctions.at(0);
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O23gmVq + CF * gK0 * P0.at(0)});
        OM.insert({EvolutionBasisQCD::PNSM, O23gmVq + CF * gK0 * P0.at(1)});
        OM.insert({EvolutionBasisQCD::PNSV, O23gmVq + CF * gK0 * P0.at(2)});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O23gmVq + CF * gK0 * P0.at(3)});
        OM.insert({EvolutionBasisQCD::PQG,                        + CF * gK0 * P0.at(4)});
        OM.insert({EvolutionBasisQCD::PGQ,                        + CA * gK0 * P0.at(5)});
        OM.insert({EvolutionBasisQCD::PGG,                O23gmVg + CA * gK0 * P0.at(6)});
        C23ff.insert({nf, OM});
      }

    // Terms proportion to four powers of log(mu0/mub) equal to that
    // of PDFs.

    // ===============================================================
    // NNNLO matching functions operators
    // PDFs
    std::map<int, std::map<int, Operator>> C30pdf;
    const Operator O3pvpdf{g, C3pvpdf{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O3pspdf {g, C3pspdf{nf},  IntEps};
        const Operator O3qgpdf {g, C3qgpdf{nf},  IntEps};
        const Operator O3gqpdf {g, C3gqpdf{nf},  IntEps};
        const Operator O3ggpdf {g, C3ggpdf{nf},  IntEps};
        const Operator O3nsppdf{g, C3nsppdf{nf}, IntEps};
        const Operator O3nsmpdf{g, C3nsmpdf{nf}, IntEps};
        const Operator O3qqpdf  = O3nsppdf + nf * O3pspdf;
        const Operator O3nsvpdf = O3nsmpdf + nf * O3pvpdf;
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O3nsppdf});
        OM.insert({EvolutionBasisQCD::PNSM, O3nsmpdf});
        OM.insert({EvolutionBasisQCD::PNSV, O3nsvpdf});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O3qqpdf});
        OM.insert({EvolutionBasisQCD::PQG,           nf * O3qgpdf});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O3gqpdf});
        OM.insert({EvolutionBasisQCD::PGG,                O3ggpdf});
        C30pdf.insert({nf, OM});
      }

    // FFs
    std::map<int, std::map<int, Operator>> C30ff;
    const Operator O3pvff{g, C3pvff{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O3psff {g, C3psff{nf},  IntEps};
        const Operator O3qgff {g, C3qgff{nf},  IntEps};
        const Operator O3gqff {g, C3gqff{nf},  IntEps};
        const Operator O3ggff {g, C3ggff{nf},  IntEps};
        const Operator O3nspff{g, C3nspff{nf}, IntEps};
        const Operator O3nsmff{g, C3nsmff{nf}, IntEps};
        const Operator O3qqff  = O3nspff + nf * O3psff;
        const Operator O3nsvff = O3nsmff + nf * O3pvff;
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O3nspff});
        OM.insert({EvolutionBasisQCD::PNSM, O3nsmff});
        OM.insert({EvolutionBasisQCD::PNSV, O3nsvff});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O3qqff});
        OM.insert({EvolutionBasisQCD::PQG,           nf * O3qgff});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O3gqff});
        OM.insert({EvolutionBasisQCD::PGG,                O3ggff});
        C30ff.insert({nf, OM});
      }

    // Define map containing the TmdObjects for each nf
    std::map<int, TmdObjects> TmdObj;

    // Construct a set of operators for each perturbative order for
    // the matching functions. Initialize also coefficients of: beta
    // function, gammaK, gammaF, and Collins-Soper anomalous
    // dimensions.
    for (int nf = nfi; nf <= nff; nf++)
      {
        TmdObjects obj;

        // Threshold
        obj.Threshold = Thresholds[nf-1];

        // Beta function
        obj.Beta.insert({0, beta0qcd(nf)});
        obj.Beta.insert({1, beta1qcd(nf)});
        obj.Beta.insert({2, beta2qcd(nf)});
        obj.Beta.insert({3, beta3qcd(nf)});
        obj.Beta.insert({4, beta4qcd(nf)});

        // GammaF quark
        obj.GammaFq.insert({0, gammaFq0()});
        obj.GammaFq.insert({1, gammaFq1(nf)});
        obj.GammaFq.insert({2, gammaFq2(nf)});
        obj.GammaFq.insert({3, gammaFq3(nf)});

        // GammaF gluon
        obj.GammaFg.insert({0, gammaFg0(nf)});
        obj.GammaFg.insert({1, gammaFg1(nf)});
        obj.GammaFg.insert({2, gammaFg2(nf)});
        obj.GammaFg.insert({3, gammaFg3(nf)});

        // gammaK (multiply by CF for quarks and by CA for gluons)
        obj.GammaK.insert({0, gammaK0()});
        obj.GammaK.insert({1, gammaK1(nf)});
        obj.GammaK.insert({2, gammaK2(nf)});
        obj.GammaK.insert({3, gammaK3(nf)});
        obj.GammaK.insert({4, gammaK4(nf)});

        // Collins-Soper anomalous dimensions (multiply by CF for
        // quarks and by CA for gluons).
        obj.KCS.insert({0, {KCS00(),   KCS01()}});
        obj.KCS.insert({1, {KCS10(nf), KCS11(nf), KCS12(nf)}});
        obj.KCS.insert({2, {KCS20(nf), KCS21(nf), KCS22(nf), KCS23(nf)}});
        obj.KCS.insert({3, {KCS30(nf), KCS31(nf), KCS32(nf), KCS33(nf), KCS34(nf)}});

        // Matching functions
        const EvolutionBasisQCD evb{nf};

        // PDFs
        obj.MatchingFunctionsPDFs.insert({0, {{evb, C00.at(nf)}}});
        obj.MatchingFunctionsPDFs.insert({1, {{evb, C10pdf.at(nf)}, {evb, C11pdf.at(nf)}, {evb, C12.at(nf)}}});
        obj.MatchingFunctionsPDFs.insert({2, {{evb, C20pdf.at(nf)}, {evb, C21pdf.at(nf)}, {evb, C22pdf.at(nf)}, {evb, C23pdf.at(nf)}, {evb, C24.at(nf)}}});
        obj.MatchingFunctionsPDFs.insert({3, {{evb, C30pdf.at(nf)}}});

        // FFs
        obj.MatchingFunctionsFFs.insert({0, {{evb, C00.at(nf)}}});
        obj.MatchingFunctionsFFs.insert({1, {{evb, C10ff.at(nf)}, {evb, C11ff.at(nf)}, {evb, C12.at(nf)}}});
        obj.MatchingFunctionsFFs.insert({2, {{evb, C20ff.at(nf)}, {evb, C21ff.at(nf)}, {evb, C22ff.at(nf)}, {evb, C23ff.at(nf)}, {evb, C24.at(nf)}}});
        obj.MatchingFunctionsFFs.insert({3, {{evb, C30ff.at(nf)}}});

        // Hard factors (set to zero when unknown). In addition,
        // H3Ch() should be multiplied by N_{nf,j} =
        // (\sum_{i=1}^{nf}e_q) / e_j channel by channel. Here we set
        // this factor to the constant 1 / 4 because it results from
        // the average ( N_{5,u} + N_{5,d} ) / 2. The numerical
        // difference for different choices is however very small.
        obj.HardFactors.insert({"DY",    {{1, H1DY()},    {2, H2DY(nf)},    {3, H3DY(nf)    + H3Ch() / 4}}});
        obj.HardFactors.insert({"SIDIS", {{1, H1SIDIS()}, {2, H2SIDIS(nf)}, {3, H3SIDIS(nf) + H3Ch() / 4}}});
        obj.HardFactors.insert({"ggH",   {{1, H1ggH()},   {2, H2ggH(nf)},   {3, 0}}});

        // Insert full object
        TmdObj.insert({nf, obj});
      }
    t.stop();

    return TmdObj;
  }

  //_____________________________________________________________________________
  std::map<int, TmdObjects> InitializeTmdObjectsDYResScheme(Grid                const& g,
                                                            std::vector<double> const& Thresholds,
                                                            double              const& IntEps)
  {
    // Get TMD objects
    std::map<int, TmdObjects> TmdObjs = InitializeTmdObjects(g, Thresholds, IntEps);

    // Run of all active flavours
    for (auto& to : TmdObjs)
      {
        // Transform non-cusp anomalous dimension of the quarks
        to.second.GammaFq.at(2) += - to.second.Beta.at(1) * to.second.HardFactors.at("DY").at(1)
                                   - 2 * to.second.Beta.at(0) * ( to.second.HardFactors.at("DY").at(2) - pow(to.second.HardFactors.at("DY").at(1), 2) / 2 );
        to.second.GammaFq.at(1) += - to.second.Beta.at(0) * to.second.HardFactors.at("DY").at(1);

        // Transform PDF matching functions. Only non log terms need
        // to me modified.
        to.second.MatchingFunctionsPDFs.at(2)[0] += ( to.second.HardFactors.at("DY").at(1) / 2 ) * to.second.MatchingFunctionsPDFs.at(1)[0]
                                                    + ( ( to.second.HardFactors.at("DY").at(2) - pow(to.second.HardFactors.at("DY").at(1), 2) / 4 ) / 2 ) * to.second.MatchingFunctionsPDFs.at(0)[0];
        to.second.MatchingFunctionsPDFs.at(1)[0] += ( to.second.HardFactors.at("DY").at(1) / 2 ) * to.second.MatchingFunctionsPDFs.at(0)[0];

        // Transform hard function for DY, set all coefficients to
        // zero.
        for (auto& h : to.second.HardFactors.at("DY"))
          h.second = 0;
      }

    return TmdObjs;
  }

  //_____________________________________________________________________________
  std::map<int, TmdObjects> InitializeTmdObjectsBM(Grid                const& g,
                                                   std::vector<double> const& Thresholds,
                                                   double              const& IntEps)
  {
    // Initialise space-like splitting functions on the grid required
    // to compute the log terms of the matching functions.
    const std::map<int, DglapObjects> DglapObjpdf = InitializeDglapObjectsQCDOme(g, Thresholds, false, IntEps);

    report("Initializing TMD objects for matching and evolution of the Boer-Mulders gluon TMD... ");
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
    // Zero operator
    const Operator Zero{g, Null{}, IntEps};

    // ===============================================================
    // NLO matching functions operators
    // PDFs
    std::map<int, std::map<int, Operator>> C10pdf;
    const Operator O1gqpdf{g, C1gqpdfBM{}, IntEps};
    const Operator O1ggpdf{g, C1ggpdfBM{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Operator> OM;
        for (int iOp = 0; iOp < 5; iOp++)
          OM.insert({iOp, Zero});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O1gqpdf});
        OM.insert({EvolutionBasisQCD::PGG,                O1ggpdf});
        C10pdf.insert({nf, OM});
      }

    // No log terms because the LO matching functions vanish.

    // ===============================================================
    // NNLO matching functions operators
    // PDFs
    std::map<int, std::map<int, Operator>> C20pdf;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O2gqpdf{g, C2gqpdf{nf}, IntEps};
        const Operator O2ggpdf{g, C2ggpdf{nf}, IntEps};
        std::map<int, Operator> OM;
        for (int iOp = 0; iOp < 5; iOp++)
          OM.insert({iOp, Zero});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O2gqpdf});
        OM.insert({EvolutionBasisQCD::PGG,                O2ggpdf});
        C20pdf.insert({nf, OM});
      }

    // Terms proportion to one power of log(mu0/mub)
    std::map<int, std::map<int, Operator>> C21pdf;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const double b0   = beta0qcd(nf);
        const double gFg0 = gammaFg0(nf);
        const auto P0 = DglapObjpdf.at(nf).SplittingFunctions.at(0);
        const auto C1 = C10pdf.at(nf);
        std::map<int, Operator> OM;
        for (int iOp = 0; iOp < 5; iOp++)
          OM.insert({iOp, Zero});
        OM.insert({EvolutionBasisQCD::PGQ, ( gFg0 + 2 * b0 ) * C1.at(5) - 2 * ( ( 6. / nf ) * C1.at(5) * P0.at(3) + C1.at(6) * P0.at(5) )});
        OM.insert({EvolutionBasisQCD::PGG, ( gFg0 + 2 * b0 ) * C1.at(6) - 2 * ( ( 6. / nf ) * C1.at(5) * P0.at(4) + C1.at(6) * P0.at(6) )});
        C21pdf.insert({nf, OM});
      }

    // Terms proportion to two powers of log(mu0/mub)
    std::map<int, std::map<int, Operator>> C22pdf;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const double gK0 = gammaK0();
        const auto C1 = C10pdf.at(nf);
        std::map<int, Operator> OM;
        for (int iOp = 0; iOp < 5; iOp++)
          OM.insert({iOp, Zero});
        OM.insert({EvolutionBasisQCD::PGQ, - CA * gK0 / 2 * C1.at(5)});
        OM.insert({EvolutionBasisQCD::PGG, - CA * gK0 / 2 * C1.at(6)});
        C22pdf.insert({nf, OM});
      }

    // Terms proportion to three and four powers of log(mu0/mub)
    // vanish. FFs are unknown, thus set to zero.
    std::map<int, Operator> ZeroOp;
    for (int iOp = 0; iOp < 7; iOp++)
      ZeroOp.insert({iOp, Zero});

    // Define map containing the TmdObjects for each nf
    std::map<int, TmdObjects> TmdObj;

    // Construct a set of operators for each perturbative order for
    // the matching functions. Initialize also coefficients of: beta
    // function, gammaK, gammaF, and Collins-Soper anomalous
    // dimensions.
    for (int nf = nfi; nf <= nff; nf++)
      {
        TmdObjects obj;

        // Threshold
        obj.Threshold = Thresholds[nf-1];

        // Beta function
        obj.Beta.insert({0, beta0qcd(nf)});
        obj.Beta.insert({1, beta1qcd(nf)});
        obj.Beta.insert({2, beta2qcd(nf)});
        obj.Beta.insert({3, beta3qcd(nf)});
        obj.Beta.insert({4, beta4qcd(nf)});

        // GammaF quark
        obj.GammaFq.insert({0, 0});
        obj.GammaFq.insert({1, 0});
        obj.GammaFq.insert({2, 0});
        obj.GammaFq.insert({3, 0});

        // GammaF gluon
        obj.GammaFg.insert({0, gammaFg0(nf)});
        obj.GammaFg.insert({1, gammaFg1(nf)});
        obj.GammaFg.insert({2, gammaFg2(nf)});
        obj.GammaFg.insert({3, gammaFg3(nf)});

        // gammaK (multiply by CF for quarks and by CA for gluons)
        obj.GammaK.insert({0, gammaK0()});
        obj.GammaK.insert({1, gammaK1(nf)});
        obj.GammaK.insert({2, gammaK2(nf)});
        obj.GammaK.insert({3, gammaK3(nf)});
        obj.GammaK.insert({4, gammaK4(nf)});

        // Collins-Soper anomalous dimensions (multiply by CF for
        // quarks and by CA for gluons).
        obj.KCS.insert({0, {KCS00(),   KCS01()}});
        obj.KCS.insert({1, {KCS10(nf), KCS11(nf), KCS12(nf)}});
        obj.KCS.insert({2, {KCS20(nf), KCS21(nf), KCS22(nf), KCS23(nf)}});
        obj.KCS.insert({3, {KCS30(nf), KCS31(nf), KCS32(nf), KCS33(nf), KCS34(nf)}});

        // Matching functions
        const EvolutionBasisQCD evb{nf};

        // PDFs
        obj.MatchingFunctionsPDFs.insert({0, {{evb, ZeroOp}}});
        obj.MatchingFunctionsPDFs.insert({1, {{evb, C10pdf.at(nf)}, {evb, ZeroOp}, {evb, ZeroOp}}});
        obj.MatchingFunctionsPDFs.insert({2, {{evb, C20pdf.at(nf)}, {evb, C21pdf.at(nf)}, {evb, C22pdf.at(nf)}, {evb, ZeroOp}, {evb, ZeroOp}}});
        obj.MatchingFunctionsPDFs.insert({3, {{evb, ZeroOp}}});

        // FFs
        obj.MatchingFunctionsFFs.insert({0, {{evb, ZeroOp}}});
        obj.MatchingFunctionsFFs.insert({1, {{evb, ZeroOp}, {evb, ZeroOp}, {evb, ZeroOp}}});
        obj.MatchingFunctionsFFs.insert({2, {{evb, ZeroOp}, {evb, ZeroOp}, {evb, ZeroOp}, {evb, ZeroOp}, {evb, ZeroOp}}});
        obj.MatchingFunctionsFFs.insert({3, {{evb, ZeroOp}}});

        // Hard factors different from zero only for Higgs production.
        obj.HardFactors.insert({"DY",    {{1, 0}, {2, 0}, {3, 0}}});
        obj.HardFactors.insert({"SIDIS", {{1, 0}, {2, 0}, {3, 0}}});
        obj.HardFactors.insert({"ggH",   {{1, H1ggH()}, {2, H2ggH(nf)}, {3, 0}}});

        // Insert full object
        TmdObj.insert({nf, obj});
      }
    t.stop();

    return TmdObj;
  }

  //_____________________________________________________________________________
  std::map<int, TmdObjects> InitializeTmdObjectsSivers(Grid                const& g,
                                                       std::vector<double> const& Thresholds,
                                                       double              const& IntEps)
  {
    // Do not compute the log terms to the matching function because
    // the collinear evolution of the Qiu-Sterman is not exactly
    // known.

    report("Initializing TMD objects for matching and evolution of the Sivers quark TMD... ");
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
    // LO matching functions operators
    std::map<int, std::map<int, Operator>> C00;
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, Id});
        OM.insert({EvolutionBasisQCD::PNSM, Id});
        OM.insert({EvolutionBasisQCD::PNSV, Id});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * Id});
        OM.insert({EvolutionBasisQCD::PQG,  Zero});
        OM.insert({EvolutionBasisQCD::PGQ,  Zero});
        OM.insert({EvolutionBasisQCD::PGG,  Zero});
        C00.insert({nf, OM});
      }

    // ===============================================================
    // NLO matching functions operators
    // PDFs
    std::map<int, std::map<int, Operator>> C10pdf;
    const Operator O1nspdf{g, C1nspdfSivers{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O1nspdf});
        OM.insert({EvolutionBasisQCD::PNSM, O1nspdf});
        OM.insert({EvolutionBasisQCD::PNSV, O1nspdf});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O1nspdf});
        OM.insert({EvolutionBasisQCD::PQG,  Zero});
        OM.insert({EvolutionBasisQCD::PGQ,  Zero});
        OM.insert({EvolutionBasisQCD::PGG,  Zero});
        C10pdf.insert({nf, OM});
      }

    // FFs (not implemented, set to zero)
    std::map<int, Operator> ZeroOp;
    for (int iOp = 0; iOp < 7; iOp++)
      ZeroOp.insert({iOp, Zero});

    // Define map containing the TmdObjects for each nf
    std::map<int, TmdObjects> TmdObj;

    // Construct a set of operators for each perturbative order for
    // the matching functions. Initialize also coefficients of: beta
    // function, gammaK, gammaF, and Collins-Soper anomalous
    // dimensions.
    for (int nf = nfi; nf <= nff; nf++)
      {
        TmdObjects obj;

        // Threshold
        obj.Threshold = Thresholds[nf-1];

        // Beta function
        obj.Beta.insert({0, beta0qcd(nf)});
        obj.Beta.insert({1, beta1qcd(nf)});
        obj.Beta.insert({2, beta2qcd(nf)});
        obj.Beta.insert({3, beta3qcd(nf)});
        obj.Beta.insert({4, beta4qcd(nf)});

        // GammaF quark
        obj.GammaFq.insert({0, gammaFq0()});
        obj.GammaFq.insert({1, gammaFq1(nf)});
        obj.GammaFq.insert({2, gammaFq2(nf)});
        obj.GammaFq.insert({3, gammaFq3(nf)});

        // GammaF gluon
        obj.GammaFg.insert({0, gammaFg0(nf)});
        obj.GammaFg.insert({1, gammaFg1(nf)});
        obj.GammaFg.insert({2, gammaFg2(nf)});
        obj.GammaFg.insert({3, gammaFg3(nf)});

        // gammaK (multiply by CF for quarks and by CA for gluons)
        obj.GammaK.insert({0, gammaK0()});
        obj.GammaK.insert({1, gammaK1(nf)});
        obj.GammaK.insert({2, gammaK2(nf)});
        obj.GammaK.insert({3, gammaK3(nf)});
        obj.GammaK.insert({4, gammaK4(nf)});

        // Collins-Soper anomalous dimensions (multiply by CF for
        // quarks and by CA for gluons).
        obj.KCS.insert({0, {KCS00(),   KCS01()}});
        obj.KCS.insert({1, {KCS10(nf), KCS11(nf), KCS12(nf)}});
        obj.KCS.insert({2, {KCS20(nf), KCS21(nf), KCS22(nf), KCS23(nf)}});
        obj.KCS.insert({3, {KCS30(nf), KCS31(nf), KCS32(nf), KCS33(nf), KCS34(nf)}});

        // Matching functions
        const EvolutionBasisQCD evb{nf};

        // PDFs
        obj.MatchingFunctionsPDFs.insert({0, {{evb, C00.at(nf)}}});
        obj.MatchingFunctionsPDFs.insert({1, {{evb, C10pdf.at(nf)}, {evb, ZeroOp}, {evb, ZeroOp}}});
        obj.MatchingFunctionsPDFs.insert({2, {{evb, ZeroOp}, {evb, ZeroOp}, {evb, ZeroOp}, {evb, ZeroOp}, {evb, ZeroOp}}});
        obj.MatchingFunctionsPDFs.insert({3, {{evb, ZeroOp}}});

        // FFs
        obj.MatchingFunctionsFFs.insert({0, {{evb, ZeroOp}}});
        obj.MatchingFunctionsFFs.insert({1, {{evb, ZeroOp}, {evb, ZeroOp}, {evb, ZeroOp}}});
        obj.MatchingFunctionsFFs.insert({2, {{evb, ZeroOp}, {evb, ZeroOp}, {evb, ZeroOp}, {evb, ZeroOp}, {evb, ZeroOp}}});
        obj.MatchingFunctionsFFs.insert({3, {{evb, ZeroOp}}});

        // Hard factors (set to zero when unknown). In addition,
        // H3Ch() should be multiplied by N_{nf,j} =
        // (\sum_{i=1}^{nf}e_q) / e_j channel by channel. Here we set
        // this factor to the constant 1 / 4 because it results from
        // the average ( N_{5,u} + N_{5,d} ) / 2. The numerical
        // difference for different choices is however very small.
        obj.HardFactors.insert({"DY",    {{1, H1DY()},    {2, H2DY(nf)},    {3, H3DY(nf)    + H3Ch() / 4}}});
        obj.HardFactors.insert({"SIDIS", {{1, H1SIDIS()}, {2, H2SIDIS(nf)}, {3, H3SIDIS(nf) + H3Ch() / 4}}});
        obj.HardFactors.insert({"ggH",   {{1, H1ggH()},   {2, H2ggH(nf)},   {3, 0}}});

        // Insert full object
        TmdObj.insert({nf, obj});
      }
    t.stop();

    return TmdObj;
  }

  //_____________________________________________________________________________
  std::map<int, TmdObjects> InitializeTmdObjectsg1(Grid                const& g,
                                                   std::vector<double> const& Thresholds,
                                                   double              const& IntEps)
  {
    // Initialise space-like and time-like longitudinally polarised
    // splitting functions on the grid required to compute the log
    // terms of the matching functions.
    const std::map<int, DglapObjects> DglapObjpdf = InitializeDglapObjectsQCDpol(g, Thresholds, false, IntEps);
    const std::map<int, DglapObjects> DglapObjff  = InitializeDglapObjectsQCDTpol(g, Thresholds, false, IntEps);

    report("Initializing TMD objects for matching and evolution of g1... ");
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
    // LO matching functions operators
    std::map<int, std::map<int, Operator>> C00;
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, Id});
        OM.insert({EvolutionBasisQCD::PNSM, Id});
        OM.insert({EvolutionBasisQCD::PNSV, Id});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * Id});
        OM.insert({EvolutionBasisQCD::PQG,  Zero});
        OM.insert({EvolutionBasisQCD::PGQ,  Zero});
        OM.insert({EvolutionBasisQCD::PGG,  Id});
        C00.insert({nf, OM});
      }

    // ===============================================================
    // NLO matching functions operators
    // PDFs
    std::map<int, std::map<int, Operator>> C10pdf;
    const Operator O1nspdf{g, C1nspdfg1{}, IntEps};
    const Operator O1qgpdf{g, C1qgpdfg1{}, IntEps};
    const Operator O1gqpdf{g, C1gqpdfg1{}, IntEps};
    const Operator O1ggpdf{g, C1ggpdfg1{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O1nspdf});
        OM.insert({EvolutionBasisQCD::PNSM, O1nspdf});
        OM.insert({EvolutionBasisQCD::PNSV, O1nspdf});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O1nspdf});
        OM.insert({EvolutionBasisQCD::PQG,           nf * O1qgpdf});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O1gqpdf});
        OM.insert({EvolutionBasisQCD::PGG,                O1ggpdf});
        C10pdf.insert({nf, OM});
      }

    // Terms proportion to one power of log(mu0/mub)
    std::map<int, std::map<int, Operator>> C11pdf;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O11gmVq = gammaFq0() * Id;
        const Operator O11gmVg = gammaFg0(nf) * Id;
        const auto P0 = DglapObjpdf.at(nf).SplittingFunctions.at(0);
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O11gmVq - 2 * P0.at(0)});
        OM.insert({EvolutionBasisQCD::PNSM, O11gmVq - 2 * P0.at(1)});
        OM.insert({EvolutionBasisQCD::PNSV, O11gmVq - 2 * P0.at(2)});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O11gmVq - 2 * P0.at(3)});
        OM.insert({EvolutionBasisQCD::PQG,                        - 2 * P0.at(4)});
        OM.insert({EvolutionBasisQCD::PGQ,                        - 2 * P0.at(5)});
        OM.insert({EvolutionBasisQCD::PGG,                O11gmVg - 2 * P0.at(6)});
        C11pdf.insert({nf, OM});
      }

    // Terms proportion to two powers of log(mu0/mub)
    std::map<int, std::map<int, Operator>> C12;
    const Operator O12gmKq = - CF * gammaK0() / 2 * Id;
    const Operator O12gmKg = - CA * gammaK0() / 2 * Id;
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O12gmKq});
        OM.insert({EvolutionBasisQCD::PNSM, O12gmKq});
        OM.insert({EvolutionBasisQCD::PNSV, O12gmKq});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O12gmKq});
        OM.insert({EvolutionBasisQCD::PQG,                Zero});
        OM.insert({EvolutionBasisQCD::PGQ,                Zero});
        OM.insert({EvolutionBasisQCD::PGG,                O12gmKg});
        C12.insert({nf, OM});
      }

    // FFs
    std::map<int, std::map<int, Operator>> C10ff;
    const Operator O1nsff{g, C1nsffg1{}, IntEps};
    const Operator O1qgff{g, C1qgffg1{}, IntEps};
    const Operator O1gqff{g, C1gqffg1{}, IntEps};
    const Operator O1ggff{g, C1ggffg1{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O1nsff});
        OM.insert({EvolutionBasisQCD::PNSM, O1nsff});
        OM.insert({EvolutionBasisQCD::PNSV, O1nsff});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O1nsff});
        OM.insert({EvolutionBasisQCD::PQG,           nf * O1qgff});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O1gqff});
        OM.insert({EvolutionBasisQCD::PGG,                O1ggff});
        C10ff.insert({nf, OM});
      }

    // Terms proportion to one power of log(mu0/mub)
    std::map<int, std::map<int, Operator>> C11ff;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O11gmVq = gammaFq0() * Id;
        const Operator O11gmVg = gammaFg0(nf) * Id;
        const auto P0 = DglapObjff.at(nf).SplittingFunctions.at(0);
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O11gmVq - 2 * P0.at(0)});
        OM.insert({EvolutionBasisQCD::PNSM, O11gmVq - 2 * P0.at(1)});
        OM.insert({EvolutionBasisQCD::PNSV, O11gmVq - 2 * P0.at(2)});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O11gmVq - 2 * P0.at(3)});
        OM.insert({EvolutionBasisQCD::PQG,                        - 2 * P0.at(4)});
        OM.insert({EvolutionBasisQCD::PGQ,                        - 2 * P0.at(5)});
        OM.insert({EvolutionBasisQCD::PGG,                O11gmVg - 2 * P0.at(6)});
        C11ff.insert({nf, OM});
      }

    // Terms proportion to two powers of log(mu0/mub) equal to that of
    // PDFs.

    // Construct zero set of operators for the unknown bits
    std::map<int, Operator> ZeroOp;
    for (int iOp = 0; iOp < 7; iOp++)
      ZeroOp.insert({iOp, Zero});

    // Define map containing the TmdObjects for each nf
    std::map<int, TmdObjects> TmdObj;

    // Construct a set of operators for each perturbative order for
    // the matching functions. Initialize also coefficients of: beta
    // function, gammaK, gammaF, and Collins-Soper anomalous
    // dimensions.
    for (int nf = nfi; nf <= nff; nf++)
      {
        TmdObjects obj;

        // Threshold
        obj.Threshold = Thresholds[nf-1];

        // Beta function
        obj.Beta.insert({0, beta0qcd(nf)});
        obj.Beta.insert({1, beta1qcd(nf)});
        obj.Beta.insert({2, beta2qcd(nf)});
        obj.Beta.insert({3, beta3qcd(nf)});
        obj.Beta.insert({4, beta4qcd(nf)});

        // GammaF quark
        obj.GammaFq.insert({0, gammaFq0()});
        obj.GammaFq.insert({1, gammaFq1(nf)});
        obj.GammaFq.insert({2, gammaFq2(nf)});
        obj.GammaFq.insert({3, gammaFq3(nf)});

        // GammaF gluon
        obj.GammaFg.insert({0, gammaFg0(nf)});
        obj.GammaFg.insert({1, gammaFg1(nf)});
        obj.GammaFg.insert({2, gammaFg2(nf)});
        obj.GammaFg.insert({3, gammaFg3(nf)});

        // gammaK (multiply by CF for quarks and by CA for gluons)
        obj.GammaK.insert({0, gammaK0()});
        obj.GammaK.insert({1, gammaK1(nf)});
        obj.GammaK.insert({2, gammaK2(nf)});
        obj.GammaK.insert({3, gammaK3(nf)});
        obj.GammaK.insert({4, gammaK4(nf)});

        // Collins-Soper anomalous dimensions (multiply by CF for
        // quarks and by CA for gluons).
        obj.KCS.insert({0, {KCS00(),   KCS01()}});
        obj.KCS.insert({1, {KCS10(nf), KCS11(nf), KCS12(nf)}});
        obj.KCS.insert({2, {KCS20(nf), KCS21(nf), KCS22(nf), KCS23(nf)}});
        obj.KCS.insert({3, {KCS30(nf), KCS31(nf), KCS32(nf), KCS33(nf), KCS34(nf)}});

        // Matching functions
        const EvolutionBasisQCD evb{nf};

        // PDFs
        obj.MatchingFunctionsPDFs.insert({0, {{evb, C00.at(nf)}}});
        obj.MatchingFunctionsPDFs.insert({1, {{evb, C10pdf.at(nf)}, {evb, C11pdf.at(nf)}, {evb, C12.at(nf)}}});
        obj.MatchingFunctionsPDFs.insert({2, {{evb, ZeroOp}, {evb, ZeroOp}, {evb, ZeroOp}, {evb, ZeroOp}, {evb, ZeroOp}}});
        obj.MatchingFunctionsPDFs.insert({3, {{evb, ZeroOp}}});

        // FFs
        obj.MatchingFunctionsFFs.insert({0, {{evb, C00.at(nf)}}});
        obj.MatchingFunctionsFFs.insert({1, {{evb, C10ff.at(nf)}, {evb, C11ff.at(nf)}, {evb, C12.at(nf)}}});
        obj.MatchingFunctionsFFs.insert({2, {{evb, ZeroOp}, {evb, ZeroOp}, {evb, ZeroOp}, {evb, ZeroOp}, {evb, ZeroOp}}});
        obj.MatchingFunctionsFFs.insert({3, {{evb, ZeroOp}}});

        // Hard factors (set to zero when unknown). In addition,
        // H3Ch() should be multiplied by N_{nf,j} =
        // (\sum_{i=1}^{nf}e_q) / e_j channel by channel. Here we set
        // this factor to the constant 1 / 4 because it results from
        // the average ( N_{5,u} + N_{5,d} ) / 2. The numerical
        // difference for different choices is however very small.
        obj.HardFactors.insert({"DY",    {{1, H1DY()},    {2, H2DY(nf)},    {3, H3DY(nf)    + H3Ch() / 4}}});
        obj.HardFactors.insert({"SIDIS", {{1, H1SIDIS()}, {2, H2SIDIS(nf)}, {3, H3SIDIS(nf) + H3Ch() / 4}}});
        obj.HardFactors.insert({"ggH",   {{1, H1ggH()},   {2, H2ggH(nf)},   {3, 0}}});

        // Insert full object
        TmdObj.insert({nf, obj});
      }
    t.stop();

    return TmdObj;
  }

  //_____________________________________________________________________________
  std::function<Set<Distribution>(double const&, double const&, double const&)> BuildTmdPDFs(std::map<int, TmdObjects>                       const& TmdObj,
                                                                                             std::function<Set<Distribution>(double const&)> const& CollPDFs,
                                                                                             std::function<double(double const&)>            const& Alphas,
                                                                                             int                                             const& PerturbativeOrder,
                                                                                             double                                          const& Ci,
                                                                                             double                                          const& IntEps)
  {
    // Match TMDs onto collinear PDFs
    const std::function<Set<Distribution>(double const&)> MatchedTmdPDFs = MatchTmdPDFs(TmdObj, CollPDFs, Alphas, PerturbativeOrder, Ci);

    // Compute TMD evolution factors
    const std::function<std::vector<double>(double const&, double const&, double const&)> EvolFactors = EvolutionFactors(TmdObj, Alphas, PerturbativeOrder, Ci, IntEps);

    // Computed TMDPDFs at the final scale by multiplying the initial
    // scale TMDPDFs by the evolution factor.
    const auto EvolvedTMDs = [=] (double const& b, double const& muf, double const& zetaf) -> Set<Distribution>
    {
      return EvolFactors(b, muf, zetaf) * MatchedTmdPDFs(b);
    };

    return EvolvedTMDs;
  }

  //_____________________________________________________________________________
  std::function<Set<Distribution>(double const&, double const&, double const&)> BuildTmdFFs(std::map<int, TmdObjects>                       const& TmdObj,
                                                                                            std::function<Set<Distribution>(double const&)> const& CollFFs,
                                                                                            std::function<double(double const&)>            const& Alphas,
                                                                                            int                                             const& PerturbativeOrder,
                                                                                            double                                          const& Ci,
                                                                                            double                                          const& IntEps)
  {
    // Match TMDs onto collinear FFs
    const std::function<Set<Distribution>(double const&)> MatchedTmdFFs = MatchTmdFFs(TmdObj, CollFFs, Alphas, PerturbativeOrder, Ci);

    // Compute TMD evolution factors
    const std::function<std::vector<double>(double const&, double const&, double const&)> EvolFactors = EvolutionFactors(TmdObj, Alphas, PerturbativeOrder, Ci, IntEps);

    // Computed TMDFFs at the final scale by multiplying the initial
    // scale TMDFFs by the evolution factor.
    const auto EvolvedTMDs = [=] (double const& b, double const& muf, double const& zetaf) -> Set<Distribution>
    {
      return EvolFactors(b, muf, zetaf) * MatchedTmdFFs(b);
    };

    return EvolvedTMDs;
  }

  //_____________________________________________________________________________
  std::function<Set<Distribution>(double const&, double const&, double const&)> BuildTmdPDFsWithTMCs(std::map<int, TmdObjects>                       const& TmdObj,
                                                                                                     std::function<Set<Distribution>(double const&)> const& CollPDFs,
                                                                                                     std::function<double(double const&)>            const& Alphas,
                                                                                                     int                                             const& PerturbativeOrder,
                                                                                                     double                                          const& M,
                                                                                                     double                                          const& Ci,
                                                                                                     double                                          const& IntEps)
  {
    // Match TMDs onto collinear PDFs
    const std::function<Set<Distribution>(double const&)> MatchedTmdPDFs = MatchTmdPDFsWithTMCs(TmdObj, CollPDFs, Alphas, PerturbativeOrder, M, Ci);

    // Compute TMD evolution factors
    const std::function<std::vector<double>(double const&, double const&, double const&)> EvolFactors = EvolutionFactors(TmdObj, Alphas, PerturbativeOrder, Ci, IntEps);

    // Computed TMDPDFs at the final scale by multiplying the initial
    // scale TMDPDFs by the evolution factor.
    const auto EvolvedTMDs = [=] (double const& b, double const& muf, double const& zetaf) -> Set<Distribution>
    {
      return EvolFactors(b, muf, zetaf) * MatchedTmdPDFs(b);
    };

    return EvolvedTMDs;
  }

  //_____________________________________________________________________________
  std::function<Set<Distribution>(double const&)> MatchTmdPDFs(std::map<int, TmdObjects>                       const& TmdObj,
                                                               std::function<Set<Distribution>(double const&)> const& CollPDFs,
                                                               std::function<double(double const&)>            const& Alphas,
                                                               int                                             const& PerturbativeOrder,
                                                               double                                          const& Ci)
  {
    // Get matching functions
    const std::function<Set<Operator>(double const&)> MatchFunc = MatchingFunctionsPDFs(TmdObj, Alphas, PerturbativeOrder, Ci);

    // Construct function that returns the product of matching
    // functions and collinear PDFs.
    const auto MatchedTMDs = [=] (double const& b) -> Set<Distribution>
    {
      // Define lower scales
      const double mu0 = Ci * 2 * exp(- emc) / b;

      // Convolute matching functions with the collinear PDFs and
      // return.
      return MatchFunc(mu0) * CollPDFs(mu0);
    };

    return MatchedTMDs;
  }

  //_____________________________________________________________________________
  std::function<Set<Distribution>(double const&)> MatchTmdFFs(std::map<int, TmdObjects>                       const& TmdObj,
                                                              std::function<Set<Distribution>(double const&)> const& CollFFs,
                                                              std::function<double(double const&)>            const& Alphas,
                                                              int                                             const& PerturbativeOrder,
                                                              double                                          const& Ci)
  {
    // Get matching functions
    const std::function<Set<Operator>(double const&)> MatchFunc = MatchingFunctionsFFs(TmdObj, Alphas, PerturbativeOrder, Ci);

    // Construct function that returns the product of matching
    // functions and collinear FFs. Includes a factor z^2 typical of
    // FFs.
    const auto MatchedTMDs = [=] (double const& b) -> Set<Distribution>
    {
      // Define lower scales
      const double mu0 = Ci * 2 * exp(- emc) / b;

      // Convolute matching functions with the collinear FFs and
      // return.
      return MatchFunc(mu0) * CollFFs(mu0);
    };

    return MatchedTMDs;
  }

  //_____________________________________________________________________________
  std::function<Set<Distribution>(double const&)> MatchTmdPDFsWithTMCs(std::map<int, TmdObjects>                       const& TmdObj,
                                                                       std::function<Set<Distribution>(double const&)> const& CollPDFs,
                                                                       std::function<double(double const&)>            const& Alphas,
                                                                       int                                             const& PerturbativeOrder,
                                                                       double                                          const& M,
                                                                       double                                          const& Ci)
  {
    // Get matching functions
    const std::function<Set<Operator>(double const&)> MatchFunc = MatchingFunctionsPDFs(TmdObj, Alphas, PerturbativeOrder, Ci);

    // Construct function that returns the product of matching
    // functions and collinear PDFs.
    const auto MatchedTMDs = [=] (double const& b) -> Set<Distribution>
    {
      // Define lower scales
      const double mu0 = Ci * 2 * exp(- emc) / b;

      // Convolute TMC-corrected matching functions with the collinear
      // PDFs and return.
      return IncludeTMCsToTmdPdfs(M, b, MatchFunc(mu0)) * CollPDFs(mu0);
    };

    return MatchedTMDs;
  }

  //_____________________________________________________________________________
  std::function<Set<Operator>(double const&)> MatchingFunctionsPDFs(std::map<int, TmdObjects>            const& TmdObj,
                                                                    std::function<double(double const&)> const& Alphas,
                                                                    int                                  const& PerturbativeOrder,
                                                                    double                               const& Ci)
  {
    // Retrieve thresholds from "TmdObj"
    std::vector<double> thrs;
    for(auto const& obj : TmdObj)
      {
        const int    nf  = obj.first;
        const double thr = obj.second.Threshold;
        if ((int) thrs.size() < nf)
          thrs.resize(nf);
        thrs[nf-1] = thr;
      }

    // Define the log(Ci) to assess scale variations
    const double Lmu = log(Ci);

    // Matching functions as functions of the absolute value of the
    // impact parameter b.
    std::function<Set<Operator>(double const&)> MatchFunc;
    if (PerturbativeOrder == LL || PerturbativeOrder == NLL)
      MatchFunc = [=] (double const& mu) -> Set<Operator>
      {
        return TmdObj.at(NF(mu, thrs)).MatchingFunctionsPDFs.at(0)[0];
      };
    else if (PerturbativeOrder == NNLL || PerturbativeOrder == NLLp)
      MatchFunc = [=] (double const& mu) -> Set<Operator>
      {
        const double coup = Alphas(mu) / FourPi;
        const auto& mf = TmdObj.at(NF(mu, thrs)).MatchingFunctionsPDFs;
        const auto c0  = mf.at(0);
        const auto c1  = mf.at(1);
        const auto lo  = c0[0];
        const auto nlo = c1[0] + Lmu * ( c1[1] + Lmu * c1[2] );
        return lo + coup * nlo;
      };
    else if (PerturbativeOrder == NNNLL || PerturbativeOrder == NNLLp)
      MatchFunc = [=] (double const& mu) -> Set<Operator>
      {
        const double coup = Alphas(mu) / FourPi;
        const auto& mf  = TmdObj.at(NF(mu, thrs)).MatchingFunctionsPDFs;
        const auto c0   = mf.at(0);
        const auto c1   = mf.at(1);
        const auto c2   = mf.at(2);
        const auto lo   = c0[0];
        const auto nlo  = c1[0] + Lmu * ( c1[1] + Lmu * c1[2] );
        const auto nnlo = c2[0] + Lmu * ( c2[1] + Lmu * ( c2[2] + Lmu * ( c2[3] + Lmu * c2[4] ) ) );
        return lo + coup * ( nlo + coup * nnlo );
      };
    else if (PerturbativeOrder == NNNLLp || PerturbativeOrder == N4LL)
      MatchFunc = [=] (double const& mu) -> Set<Operator>
      {
        const double coup = Alphas(mu) / FourPi;
        const auto& mf   = TmdObj.at(NF(mu, thrs)).MatchingFunctionsPDFs;
        const auto c0    = mf.at(0);
        const auto c1    = mf.at(1);
        const auto c2    = mf.at(2);
        const auto lo    = c0[0];
        const auto nlo   = c1[0] + Lmu * ( c1[1] + Lmu * c1[2] );
        const auto nnlo  = c2[0] + Lmu * ( c2[1] + Lmu * ( c2[2] + Lmu * ( c2[3] + Lmu * c2[4] ) ) );
        const auto nnnlo = mf.at(3)[0];
        return lo + coup * ( nlo + coup * ( nnlo + coup * nnnlo ) );
      };

    // Return matching functions
    return MatchFunc;
  }

  //_____________________________________________________________________________
  std::function<Set<Operator>(double const&)> MatchingFunctionsFFs(std::map<int, TmdObjects>             const& TmdObj,
                                                                   std::function<double(double const&)>  const& Alphas,
                                                                   int                                   const& PerturbativeOrder,
                                                                   double                                const& Ci)
  {
    // Retrieve thresholds from "TmdObj"
    std::vector<double> thrs;
    for(auto const& obj : TmdObj)
      {
        const int    nf  = obj.first;
        const double thr = obj.second.Threshold;
        if ((int) thrs.size() < nf)
          thrs.resize(nf);
        thrs[nf-1] = thr;
      }

    // Define the log(Ci) to assess scale variations
    const double Lmu = log(Ci);

    // Matching functions as functions of the absolute value of the
    // impact parameter b.
    std::function<Set<Operator>(double const&)> MatchFunc;
    if (PerturbativeOrder == LL || PerturbativeOrder == NLL)
      MatchFunc = [=] (double const& mu) -> Set<Operator>
      {
        return TmdObj.at(NF(mu, thrs)).MatchingFunctionsFFs.at(0)[0];
      };
    else if (PerturbativeOrder == NNLL || PerturbativeOrder == NLLp)
      MatchFunc = [=] (double const& mu) -> Set<Operator>
      {
        const double coup = Alphas(mu) / FourPi;
        const auto& mf = TmdObj.at(NF(mu, thrs)).MatchingFunctionsFFs;
        const auto c0  = mf.at(0);
        const auto c1  = mf.at(1);
        const auto lo  = c0[0];
        const auto nlo = c1[0] + Lmu * ( c1[1] + Lmu * c1[2] );
        return lo + coup * nlo;
      };
    else if (PerturbativeOrder == NNNLL || PerturbativeOrder == NNLLp)
      MatchFunc = [=] (double const& mu) -> Set<Operator>
      {
        const double coup = Alphas(mu) / FourPi;
        const auto& mf  = TmdObj.at(NF(mu, thrs)).MatchingFunctionsFFs;
        const auto c0   = mf.at(0);
        const auto c1   = mf.at(1);
        const auto c2   = mf.at(2);
        const auto lo   = c0[0];
        const auto nlo  = c1[0] + Lmu * ( c1[1] + Lmu * c1[2] );
        const auto nnlo = c2[0] + Lmu * ( c2[1] + Lmu * ( c2[2] + Lmu * ( c2[3] + Lmu * c2[4] ) ) );
        return lo + coup * ( nlo + coup * nnlo );
      };
    else if (PerturbativeOrder == NNNLLp || PerturbativeOrder == N4LL)
      MatchFunc = [=] (double const& mu) -> Set<Operator>
      {
        const double coup = Alphas(mu) / FourPi;
        const auto& mf   = TmdObj.at(NF(mu, thrs)).MatchingFunctionsFFs;
        const auto c0    = mf.at(0);
        const auto c1    = mf.at(1);
        const auto c2    = mf.at(2);
        const auto lo    = c0[0];
        const auto nlo   = c1[0] + Lmu * ( c1[1] + Lmu * c1[2] );
        const auto nnlo  = c2[0] + Lmu * ( c2[1] + Lmu * ( c2[2] + Lmu * ( c2[3] + Lmu * c2[4] ) ) );
        const auto nnnlo = mf.at(3)[0];
        return lo + coup * ( nlo + coup * ( nnlo + coup * nnnlo ) );
      };

    // Return matching functions
    return MatchFunc;
  }

  //_____________________________________________________________________________
  std::function<std::vector<double>(double const&, double const&, double const&)> EvolutionFactors(std::map<int, TmdObjects>            const& TmdObj,
                                                                                                   std::function<double(double const&)> const& Alphas,
                                                                                                   int                                  const& PerturbativeOrder,
                                                                                                   double                               const& Ci,
                                                                                                   double                               const& IntEps)
  {
    // Retrieve thresholds from "TmdObj"
    std::vector<double> thrs;
    for(auto const& obj : TmdObj)
      {
        const int    nf  = obj.first;
        const double thr = obj.second.Threshold;
        if ((int) thrs.size() < nf)
          thrs.resize(nf);
        thrs[nf-1] = thr;
      }

    // Define the log(Ci) to assess scale variations
    const double Lmu = log(Ci);

    // Create functions needed for the TMD evolution
    std::function<double(double const&)> gammaFq;
    std::function<double(double const&)> gammaFg;
    std::function<double(double const&)> gammaK;
    std::function<double(double const&)> K;
    // LL
    if (PerturbativeOrder == LL)
      {
        gammaFq = [=] (double const&) -> double{ return 0; };
        gammaFg = [=] (double const&) -> double{ return 0; };
        gammaK  = [=] (double const& mu) -> double
        {
          const double coup = Alphas(mu) / FourPi;
          return coup * TmdObj.at(NF(mu, thrs)).GammaK.at(0);
        };
        K = [=] (double const&) -> double{ return 0; };
      }
    // NLL
    else if (PerturbativeOrder == NLL || PerturbativeOrder == NLLp)
      {
        gammaFq = [=] (double const& mu) -> double
        {
          const double coup = Alphas(mu) / FourPi;
          return coup * TmdObj.at(NF(mu, thrs)).GammaFq.at(0);
        };
        gammaFg = [=] (double const& mu) -> double
        {
          const double coup = Alphas(mu) / FourPi;
          return coup * TmdObj.at(NF(mu, thrs)).GammaFg.at(0);
        };
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * gc.at(1) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const double coup = Alphas(mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          return coup * lo;
        };
      }
    // NNLL
    else if (PerturbativeOrder == NNLL || PerturbativeOrder == NNLLp)
      {
        gammaFq = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFq;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * gv.at(1) );
        };
        gammaFg = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFg;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * gv.at(1) );
        };
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * ( gc.at(1) + coup * gc.at(2) ) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const std::vector<double> d1 = d.at(1);
          const double coup = Alphas(mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          const double nlo  = d1[0] + Lmu * ( d1[1] + Lmu * d1[2] );
          return coup * ( lo + coup * nlo );
        };
      }
    // N3LL
    else if (PerturbativeOrder == NNNLL || PerturbativeOrder == NNNLLp)
      {
        gammaFq = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFq;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * ( gv.at(1) + coup * gv.at(2) ) );
        };
        gammaFg = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFg;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * ( gv.at(1) + coup * gv.at(2) ) );
        };
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * ( gc.at(1) + coup * ( gc.at(2) + coup * gc.at(3) ) ) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const std::vector<double> d1 = d.at(1);
          const std::vector<double> d2 = d.at(2);
          const double coup = Alphas(mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          const double nlo  = d1[0] + Lmu * ( d1[1] + Lmu * d1[2] );
          const double nnlo = d2[0] + Lmu * ( d2[1] + Lmu * ( d2[2] + Lmu * d2[3] ) );
          return coup * ( lo + coup * ( nlo + coup * nnlo ) );
        };
      }
    // N4LL
    else if (PerturbativeOrder == N4LL)
      {
        gammaFq = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFq;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * ( gv.at(1) + coup * ( gv.at(2) + coup * gv.at(3) ) ) );
        };
        gammaFg = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFg;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * ( gv.at(1) + coup * ( gv.at(2) + coup * gv.at(3) ) ) );
        };
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * ( gc.at(1) + coup * ( gc.at(2) + coup * ( gc.at(3) + coup * gc.at(4) ) ) ) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const std::vector<double> d1 = d.at(1);
          const std::vector<double> d2 = d.at(2);
          const std::vector<double> d3 = d.at(3);
          const double coup  = Alphas(mu) / FourPi;
          const double lo    = d0[0] + Lmu * d0[1];
          const double nlo   = d1[0] + Lmu * ( d1[1] + Lmu * d1[2] );
          const double nnlo  = d2[0] + Lmu * ( d2[1] + Lmu * ( d2[2] + Lmu * d2[3] ) );
          const double nnnlo = d3[0] + Lmu * ( d3[1] + Lmu * ( d3[2] + Lmu * ( d3[3] + Lmu * d3[4] ) ) );
          return coup * ( lo + coup * ( nlo + coup * ( nnlo + coup * nnnlo ) ) );
        };
      }

    // Define the integrands
    const Integrator I1q{[=] (double const& mu) -> double{ return gammaFq(mu) / mu; }};
    const Integrator I1g{[=] (double const& mu) -> double{ return gammaFg(mu) / mu; }};
    const Integrator I2 {[=] (double const& mu) -> double{ return gammaK(mu) / mu; }};
    const Integrator I3 {[=] (double const& mu) -> double{ return gammaK(mu) * log(mu) / mu; }};

    // Construct function that returns the perturbative evolution
    // kernel.
    const auto EvolFactors = [=] (double const& b, double const& muf, double const& zetaf) -> std::vector<double>
    {
      // Define lower scales
      const double mu0   = Ci * 2 * exp(- emc) / b;
      const double zeta0 = mu0 * mu0;

      // Compute argument of the exponent of the evolution factors
      const double IntI1q = I1q.integrate(mu0, muf, thrs, IntEps);
      const double IntI1g = I1g.integrate(mu0, muf, thrs, IntEps);
      const double IntI2  = I2.integrate(mu0, muf, thrs, IntEps) * log(zetaf);
      const double IntI3  = I3.integrate(mu0, muf, thrs, IntEps);

      // Compute the evolution factors
      const double Klz = ( K(mu0) * log( zetaf / zeta0 ) - IntI2 ) / 2 + IntI3;
      const double Rq  = exp( CF * Klz + IntI1q );
      const double Rg  = exp( CA * Klz + IntI1g );

      // Return vector of evolution factors
      return std::vector<double>{Rg, Rq, Rq, Rq, Rq, Rq, Rq, Rq, Rq, Rq, Rq, Rq, Rq};
    };

    return EvolFactors;
  }

  //_____________________________________________________________________________
  std::function<std::vector<double>(double const&, double const&, double const&)> EvolutionFactorsK(std::map<int, TmdObjects>            const& TmdObj,
                                                                                                    std::function<double(double const&)> const& Alphas,
                                                                                                    int                                  const& PerturbativeOrder,
                                                                                                    double                               const& Ci,
                                                                                                    double                               const& IntEps)
  {
    // Retrieve thresholds from "TmdObj"
    std::vector<double> thrs;
    for(auto const& obj : TmdObj)
      {
        const int    nf  = obj.first;
        const double thr = obj.second.Threshold;
        if ((int) thrs.size() < nf)
          thrs.resize(nf);
        thrs[nf-1] = thr;
      }

    // Define the log(Ci) to assess scale variations
    const double Lmu = log(Ci);

    // Create functions needed for the TMD evolution
    std::function<double(double const&)> gammaFq;
    std::function<double(double const&)> gammaFg;
    std::function<double(double const&)> gammaK1;
    std::function<double(double const&)> gammaK2;
    std::function<double(double const&)> K;
    // LL
    if (PerturbativeOrder == LL)
      {
        gammaFq = [=] (double const&) -> double{ return 0; };
        gammaFg = [=] (double const&) -> double{ return 0; };
        gammaK1 = [=] (double const&) -> double{ return 0; };
        gammaK2 = [=] (double const& mu) -> double
        {
          const double coup = Alphas(mu) / FourPi;
          return coup * TmdObj.at(NF(mu, thrs)).GammaK.at(0);
        };
        K = [=] (double const&) -> double{ return 0; };
      }
    // NLL
    else if (PerturbativeOrder == NLL || PerturbativeOrder == NLLp)
      {
        gammaFq = [=] (double const& mu) -> double
        {
          const double coup = Alphas(mu) / FourPi;
          return coup * TmdObj.at(NF(mu, thrs)).GammaFq.at(0);
        };
        gammaFg = [=] (double const& mu) -> double
        {
          const double coup = Alphas(mu) / FourPi;
          return coup * TmdObj.at(NF(mu, thrs)).GammaFg.at(0);
        };
        gammaK1 = [=] (double const& mu) -> double
        {
          const double coup = Alphas(mu) / FourPi;
          return coup * TmdObj.at(NF(mu, thrs)).GammaK.at(0);
        };
        gammaK2 = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * gc.at(1) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const double coup = Alphas(mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          return coup * lo;
        };
      }
    // NNLL
    else if (PerturbativeOrder == NNLL || PerturbativeOrder == NNLLp)
      {
        gammaFq = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFq;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * gv.at(1) );
        };
        gammaFg = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFg;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * gv.at(1) );
        };
        gammaK1 = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * gc.at(1) );
        };
        gammaK2 = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * ( gc.at(1) + coup * gc.at(2) ) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const std::vector<double> d1 = d.at(1);
          const double coup = Alphas(mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          const double nlo  = d1[0] + Lmu * ( d1[1] + Lmu * d1[2] );
          return coup * ( lo + coup * nlo );
        };
      }
    // N3LL
    else if (PerturbativeOrder == NNNLL || PerturbativeOrder == NNNLLp)
      {
        gammaFq = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFq;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * ( gv.at(1) + coup * gv.at(2) ) );
        };
        gammaFg = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFg;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * ( gv.at(1) + coup * gv.at(2) ) );
        };
        gammaK1 = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * ( gc.at(1) + coup * gc.at(2) ) );
        };
        gammaK2 = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * ( gc.at(1) + coup * ( gc.at(2) + coup * gc.at(3) ) ) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const std::vector<double> d1 = d.at(1);
          const std::vector<double> d2 = d.at(2);
          const double coup = Alphas(mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          const double nlo  = d1[0] + Lmu * ( d1[1] + Lmu * d1[2] );
          const double nnlo = d2[0] + Lmu * ( d2[1] + Lmu * ( d2[2] + Lmu * d2[3] ) );
          return coup * ( lo + coup * ( nlo + coup * nnlo ) );
        };
      }
    // N4LL
    else if (PerturbativeOrder == N4LL)
      {
        gammaFq = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFq;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * ( gv.at(1) + coup * ( gv.at(2) + coup * gv.at(3) ) ) );
        };
        gammaFg = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFg;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * ( gv.at(1) + coup * ( gv.at(2) + coup * gv.at(3) ) ) );
        };
        gammaK1 = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * ( gc.at(1) + coup * ( gc.at(2) + coup * gc.at(3) ) ) );
        };
        gammaK2 = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * ( gc.at(1) + coup * ( gc.at(2) + coup * ( gc.at(3) + coup * gc.at(4) ) ) ) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const std::vector<double> d1 = d.at(1);
          const std::vector<double> d2 = d.at(2);
          const std::vector<double> d3 = d.at(3);
          const double coup  = Alphas(mu) / FourPi;
          const double lo    = d0[0] + Lmu * d0[1];
          const double nlo   = d1[0] + Lmu * ( d1[1] + Lmu * d1[2] );
          const double nnlo  = d2[0] + Lmu * ( d2[1] + Lmu * ( d2[2] + Lmu * d2[3] ) );
          const double nnnlo = d3[0] + Lmu * ( d3[1] + Lmu * ( d3[2] + Lmu * ( d3[3] + Lmu * d3[4] ) ) );
          return coup * ( lo + coup * ( nlo + coup * ( nnlo + coup * nnnlo ) ) );
        };
      }

    // Define the integrands
    const Integrator I1q{[=] (double const& mu) -> double{ return gammaFq(mu) / mu; }};
    const Integrator I1g{[=] (double const& mu) -> double{ return gammaFg(mu) / mu; }};
    const Integrator I2 {[=] (double const& mu) -> double{ return gammaK2(mu) / mu; }};
    const Integrator I3 {[=] (double const& mu) -> double{ return gammaK2(mu) * log(mu) / mu; }};
    const Integrator I4 {[=] (double const& mu) -> double{ return gammaK1(mu) / mu; }};

    // Construct function that returns the perturbative evolution
    // kernel.
    const auto EvolFactors = [=] (double const& b, double const& muf, double const& zetaf) -> std::vector<double>
    {
      // Define lower scales
      const double mu0   = Ci * 2 * exp(- emc) / b;
      const double zeta0 = mu0 * mu0;

      // Compute argument of the exponent of the evolution factors
      const double IntI1q = I1q.integrate(mu0, muf, thrs, IntEps);
      const double IntI1g = I1g.integrate(mu0, muf, thrs, IntEps);
      const double IntI2  = I2.integrate(mu0, muf, thrs, IntEps) * log(muf);
      const double IntI4  = I4.integrate(mu0, muf, thrs, IntEps) * log(zetaf / pow(muf, 2));
      const double IntI3  = I3.integrate(mu0, muf, thrs, IntEps);

      // Compute the evolution factors
      const double Klz = ( K(mu0) * log( zetaf / zeta0 ) - IntI4 ) / 2 - IntI2 + IntI3;
      const double Rq  = exp( CF * Klz + IntI1q );
      const double Rg  = exp( CA * Klz + IntI1g );

      // Return vector of evolution factors
      return std::vector<double>{Rg, Rq, Rq, Rq, Rq, Rq, Rq, Rq, Rq, Rq, Rq, Rq, Rq};
    };

    return EvolFactors;
  }

  //_____________________________________________________________________________
  std::function<double(double const&, double const&, double const&)> QuarkEvolutionFactor(std::map<int, TmdObjects>            const& TmdObj,
                                                                                          std::function<double(double const&)> const& Alphas,
                                                                                          int                                  const& PerturbativeOrder,
                                                                                          double                               const& Ci,
                                                                                          double                               const& IntEps)
  {
    // Retrieve thresholds from "TmdObj"
    std::vector<double> thrs;
    for(auto const& obj : TmdObj)
      {
        const int    nf  = obj.first;
        const double thr = obj.second.Threshold;
        if ((int) thrs.size() < nf)
          thrs.resize(nf);
        thrs[nf-1] = thr;
      }

    // Define the log(Ci) to assess scale variations
    const double Lmu = log(Ci);

    // Create functions needed for the TMD evolution
    std::function<double(double const&)> gammaFq;
    std::function<double(double const&)> gammaK;
    std::function<double(double const&)> K;
    // LL
    if (PerturbativeOrder == LL)
      {
        gammaFq = [=] (double const&) -> double{ return 0; };
        gammaK  = [=] (double const& mu) -> double
        {
          const double coup = Alphas(mu) / FourPi;
          return coup * TmdObj.at(NF(mu, thrs)).GammaK.at(0);
        };
        K = [=] (double const&) -> double{ return 0; };
      }
    // NLL
    else if (PerturbativeOrder == NLL || PerturbativeOrder == NLLp)
      {
        gammaFq = [=] (double const& mu) -> double
        {
          const double coup = Alphas(mu) / FourPi;
          return coup * TmdObj.at(NF(mu, thrs)).GammaFq.at(0);
        };
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * gc.at(1) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const double coup = Alphas(mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          return coup * lo;
        };
      }
    // NNLL
    else if (PerturbativeOrder == NNLL || PerturbativeOrder == NNLLp)
      {
        gammaFq = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFq;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * gv.at(1) );
        };
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * ( gc.at(1) + coup * gc.at(2) ) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const std::vector<double> d1 = d.at(1);
          const double coup = Alphas(mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          const double nlo  = d1[0] + Lmu * ( d1[1] + Lmu * d1[2] );
          return coup * ( lo + coup * nlo );
        };
      }
    // N3LL
    else if (PerturbativeOrder == NNNLL || PerturbativeOrder == NNNLLp)
      {
        gammaFq = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFq;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * ( gv.at(1) + coup * gv.at(2) ) );
        };
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * ( gc.at(1) + coup * ( gc.at(2) + coup * gc.at(3) ) ) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const std::vector<double> d1 = d.at(1);
          const std::vector<double> d2 = d.at(2);
          const double coup = Alphas(mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          const double nlo  = d1[0] + Lmu * ( d1[1] + Lmu * d1[2] );
          const double nnlo = d2[0] + Lmu * ( d2[1] + Lmu * ( d2[2] + Lmu * d2[3] ) );
          return coup * ( lo + coup * ( nlo + coup * nnlo ) );
        };
      }
    // N4LL
    else if (PerturbativeOrder == N4LL)
      {
        gammaFq = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFq;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * ( gv.at(1) + coup * ( gv.at(2) + coup * gv.at(3) ) ) );
        };
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * ( gc.at(1) + coup * ( gc.at(2) + coup * ( gc.at(3) + coup * gc.at(4) ) ) ) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const std::vector<double> d1 = d.at(1);
          const std::vector<double> d2 = d.at(2);
          const std::vector<double> d3 = d.at(3);
          const double coup  = Alphas(mu) / FourPi;
          const double lo    = d0[0] + Lmu * d0[1];
          const double nlo   = d1[0] + Lmu * ( d1[1] + Lmu * d1[2] );
          const double nnlo  = d2[0] + Lmu * ( d2[1] + Lmu * ( d2[2] + Lmu * d2[3] ) );
          const double nnnlo = d3[0] + Lmu * ( d3[1] + Lmu * ( d3[2] + Lmu * ( d3[3] + Lmu * d3[4] ) ) );
          return coup * ( lo + coup * ( nlo + coup * ( nnlo + coup * nnnlo ) ) );
        };
      }

    // Define the integrands
    const Integrator I1{[=] (double const& mu) -> double{ return gammaFq(mu) / mu; }};
    const Integrator I2{[=] (double const& mu) -> double{ return gammaK(mu) / mu; }};
    const Integrator I3{[=] (double const& mu) -> double{ return gammaK(mu) * log(mu) / mu; }};

    // Construct function that returns the perturbative evolution
    // kernel.
    const auto EvolFactor = [=] (double const& b, double const& muf, double const& zetaf) -> double
    {
      // Define lower scales
      const double mu0   = Ci * 2 * exp(- emc) / b;
      const double zeta0 = mu0 * mu0;

      // Compute argument of the exponent of the evolution factors
      const double IntI1 = I1.integrate(mu0, muf, thrs, IntEps);
      const double IntI2 = I2.integrate(mu0, muf, thrs, IntEps) * log(zetaf);
      const double IntI3 = I3.integrate(mu0, muf, thrs, IntEps);

      // Compute the evolution factors
      const double Klz = ( K(mu0) * log( zetaf / zeta0 ) - IntI2 ) / 2 + IntI3;
      const double Rq  = exp( CF * Klz + IntI1 );

      // Return the evolution factor
      return Rq;
    };

    return EvolFactor;
  }

  //_____________________________________________________________________________
  std::function<double(double const&, double const&, double const&)> QuarkEvolutionFactorxi(std::map<int, TmdObjects>            const& TmdObj,
                                                                                            std::function<double(double const&)> const& Alphas,
                                                                                            int                                  const& PerturbativeOrder,
                                                                                            double                               const& xi,
                                                                                            double                               const& Ci,
                                                                                            double                               const& IntEps)
  {
    // Retrieve thresholds from "TmdObj"
    std::vector<double> thrs;
    for(auto const& obj : TmdObj)
      {
        const int    nf  = obj.first;
        const double thr = obj.second.Threshold;
        if ((int) thrs.size() < nf)
          thrs.resize(nf);
        thrs[nf-1] = thr;
      }

    // Define the log(xi) and log(Ci) to assess scale variations
    const double Lxi = log(xi);
    const double Lmu = log(Ci);

    // Create functions needed for the TMD evolution
    std::function<double(double const&)> gammaFq;
    std::function<double(double const&)> gammaK;
    std::function<double(double const&)> K;
    // LL
    if (PerturbativeOrder == LL)
      {
        gammaFq = [=] (double const&) -> double{ return 0; };
        gammaK  = [=] (double const& mu) -> double
        {
          const double coup = Alphas(xi * mu) / FourPi;
          return coup * TmdObj.at(NF(mu, thrs)).GammaK.at(0);
        };
        K = [=] (double const&) -> double{ return 0; };
      }
    // NLL
    else if (PerturbativeOrder == NLL || PerturbativeOrder == NLLp)
      {
        gammaFq = [=] (double const& mu) -> double
        {
          const double coup = Alphas(xi * mu) / FourPi;
          return coup * TmdObj.at(NF(mu, thrs)).GammaFq.at(0);
        };
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double bt0  = - 2 * TmdObj.at(NF(mu, thrs)).Beta.at(0);
          const double coup = Alphas(xi * mu) / FourPi;
          return coup * gc.at(0) + pow(coup, 2) * ( gc.at(1) - Lxi * bt0 * gc.at(0) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const double coup = Alphas(xi * mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          return coup * lo;
        };
      }
    // NNLL
    else if (PerturbativeOrder == NNLL || PerturbativeOrder == NNLLp)
      {
        gammaFq = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFq;
          const double bt0  = - 2 * TmdObj.at(NF(mu, thrs)).Beta.at(0);
          const double coup = Alphas(xi * mu) / FourPi;
          return coup * gv.at(0) + pow(coup, 2) * ( gv.at(1) - Lxi * bt0 * gv.at(0) );
        };
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double bt0  = - 2 * TmdObj.at(NF(mu, thrs)).Beta.at(0);
          const double b1   = - 2 * TmdObj.at(NF(mu, thrs)).Beta.at(1) / bt0;
          const double coup = Alphas(xi * mu) / FourPi;
          return coup * gc.at(0) + pow(coup, 2) * ( gc.at(1) - Lxi * bt0 * gc.at(0) )
                          + pow(coup, 3) * ( gc.at(2) - 2 * Lxi * bt0 * gc.at(1) + ( - Lxi * b1 * bt0 + pow(Lxi * bt0, 2) ) * gc.at(0) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const std::vector<double> d1 = d.at(1);
          const double coup = Alphas(xi * mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          const double nlo  = d1[0] + Lmu * ( d1[1] + Lmu * d1[2] );
          const double bt0  = - 2 * TmdObj.at(NF(mu, thrs)).Beta.at(0);
          return coup * lo + pow(coup, 2) * ( nlo - Lxi * bt0 * lo );
        };
      }
    // N3LL
    else if (PerturbativeOrder == NNNLL || PerturbativeOrder == NNNLLp)
      {
        gammaFq = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFq;
          const double bt0  = - 2 * TmdObj.at(NF(mu, thrs)).Beta.at(0);
          const double b1   = - 2 * TmdObj.at(NF(mu, thrs)).Beta.at(1) / bt0;
          const double coup = Alphas(xi * mu) / FourPi;
          return coup * gv.at(0) + pow(coup, 2) * ( gv.at(1) - Lxi * bt0 * gv.at(0) )
                          + pow(coup, 3) * ( gv.at(2) - 2 * Lxi * bt0 * gv.at(1) + ( - Lxi * b1 * bt0 + pow(Lxi * bt0, 2) ) * gv.at(0) );
        };
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double bt0  = - 2 * TmdObj.at(NF(mu, thrs)).Beta.at(0);
          const double b1   = - 2 * TmdObj.at(NF(mu, thrs)).Beta.at(1) / bt0;
          const double b2   = - 2 * TmdObj.at(NF(mu, thrs)).Beta.at(2) / bt0;
          const double coup = Alphas(xi * mu) / FourPi;
          return coup * gc.at(0) + pow(coup, 2) * ( gc.at(1) - Lxi * bt0 * gc.at(0) )
                          + pow(coup, 3) * ( gc.at(2) - 2 * Lxi * bt0 * gc.at(1) + ( - Lxi * b1 * bt0 + pow(Lxi * bt0, 2) ) * gc.at(0) )
                          + pow(coup, 4) * ( gc.at(3) - 3 * Lxi * bt0 * gc.at(2) + ( - 2 * Lxi * b1 * bt0 + 3 * pow(Lxi * bt0, 2) ) * gc.at(1)
                                             + ( - 2 * Lxi * b2 * bt0 + 5 * pow(Lxi * bt0, 2) * b1 - 2 * pow(Lxi * bt0, 3) ) * gc.at(0) /  2 );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const std::vector<double> d1 = d.at(1);
          const std::vector<double> d2 = d.at(2);
          const double coup = Alphas(xi * mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          const double nlo  = d1[0] + Lmu * ( d1[1] + Lmu * d1[2] );
          const double nnlo = d2[0] + Lmu * ( d2[1] + Lmu * ( d2[2] + Lmu * d2[3] ) );
          const double bt0  = - 2 * TmdObj.at(NF(mu, thrs)).Beta.at(0);
          const double b1   = - 2 * TmdObj.at(NF(mu, thrs)).Beta.at(1) / bt0;
          return coup * lo + pow(coup, 2) * ( nlo - Lxi * bt0 * lo )
          + pow(coup, 3) * ( nnlo - 2 * Lxi * bt0 * nlo + ( - Lxi * b1 * bt0 + pow(Lxi * bt0, 2) ) * lo );
        };
      }

    // Define the integrands
    const Integrator I1{[=] (double const& mu) -> double{ return gammaFq(mu) / mu; }};
    const Integrator I2{[=] (double const& mu) -> double{ return gammaK(mu) / mu; }};
    const Integrator I3{[=] (double const& mu) -> double{ return gammaK(mu) * log(mu) / mu; }};

    // Construct function that returns the perturbative evolution
    // kernel.
    const auto EvolFactor = [=] (double const& b, double const& muf, double const& zetaf) -> double
    {
      // Define lower scales
      const double mu0   = Ci * 2 * exp(- emc) / b;
      const double zeta0 = mu0 * mu0;

      // Compute argument of the exponent of the evolution factors
      const double IntI1 = I1.integrate(mu0, muf, thrs, IntEps);
      const double IntI2 = I2.integrate(mu0, muf, thrs, IntEps) * log(zetaf);
      const double IntI3 = I3.integrate(mu0, muf, thrs, IntEps);

      // Compute the evolution factors
      const double Klz = ( K(mu0) * log( zetaf / zeta0 ) - IntI2 ) / 2 + IntI3;
      const double Rq  = exp( CF * Klz + IntI1 );

      // Return the evolution factor
      return Rq;
    };

    return EvolFactor;
  }

  //_____________________________________________________________________________
  std::function<double(double const&, double const&, double const&)> GluonEvolutionFactor(std::map<int, TmdObjects>            const& TmdObj,
                                                                                          std::function<double(double const&)> const& Alphas,
                                                                                          int                                  const& PerturbativeOrder,
                                                                                          double                               const& Ci,
                                                                                          double                               const& IntEps)
  {
    // Retrieve thresholds from "TmdObj"
    std::vector<double> thrs;
    for(auto const& obj : TmdObj)
      {
        const int    nf  = obj.first;
        const double thr = obj.second.Threshold;
        if ((int) thrs.size() < nf)
          thrs.resize(nf);
        thrs[nf-1] = thr;
      }

    // Define the log(Ci) to assess scale variations
    const double Lmu = log(Ci);

    // Create functions needed for the TMD evolution
    std::function<double(double const&)> gammaFg;
    std::function<double(double const&)> gammaK;
    std::function<double(double const&)> K;
    // LL
    if (PerturbativeOrder == LL)
      {
        gammaFg = [=] (double const&) -> double{ return 0; };
        gammaK  = [=] (double const& mu) -> double
        {
          const double coup = Alphas(mu) / FourPi;
          return coup * TmdObj.at(NF(mu, thrs)).GammaK.at(0);
        };
        K = [=] (double const&) -> double{ return 0; };
      }
    // NLL
    else if (PerturbativeOrder == NLL || PerturbativeOrder == NLLp)
      {
        gammaFg = [=] (double const& mu) -> double
        {
          const double coup = Alphas(mu) / FourPi;
          return coup * TmdObj.at(NF(mu, thrs)).GammaFg.at(0);
        };
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * gc.at(1) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const double coup = Alphas(mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          return coup * lo;
        };
      }
    // NNLL
    else if (PerturbativeOrder == NNLL || PerturbativeOrder == NNLLp)
      {
        gammaFg = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFg;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * gv.at(1) );
        };
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * ( gc.at(1) + coup * gc.at(2) ) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const std::vector<double> d1 = d.at(1);
          const double coup = Alphas(mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          const double nlo  = d1[0] + Lmu * ( d1[1] + Lmu * d1[2] );
          return coup * ( lo + coup * nlo );
        };
      }
    // N3LL
    else if (PerturbativeOrder == NNNLL || PerturbativeOrder == NNNLLp)
      {
        gammaFg = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFg;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * ( gv.at(1) + coup * gv.at(2) ) );
        };
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * ( gc.at(1) + coup * ( gc.at(2) + coup * gc.at(3) ) ) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const std::vector<double> d1 = d.at(1);
          const std::vector<double> d2 = d.at(2);
          const double coup = Alphas(mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          const double nlo  = d1[0] + Lmu * ( d1[1] + Lmu * d1[2] );
          const double nnlo = d2[0] + Lmu * ( d2[1] + Lmu * ( d2[2] + Lmu * d2[3] ) );
          return coup * ( lo + coup * ( nlo + coup * nnlo ) );
        };
      }
    // N4LL
    else if (PerturbativeOrder == N4LL)
      {
        gammaFg = [=] (double const& mu) -> double
        {
          const auto& gv    = TmdObj.at(NF(mu, thrs)).GammaFg;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gv.at(0) + coup * ( gv.at(1) + coup * ( gv.at(2) + coup * gv.at(3) ) ) );
        };
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * ( gc.at(1) + coup * ( gc.at(2) + coup * ( gc.at(3) + coup * gc.at(4) ) ) ) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const std::vector<double> d1 = d.at(1);
          const std::vector<double> d2 = d.at(2);
          const std::vector<double> d3 = d.at(3);
          const double coup  = Alphas(mu) / FourPi;
          const double lo    = d0[0] + Lmu * d0[1];
          const double nlo   = d1[0] + Lmu * ( d1[1] + Lmu * d1[2] );
          const double nnlo  = d2[0] + Lmu * ( d2[1] + Lmu * ( d2[2] + Lmu * d2[3] ) );
          const double nnnlo = d3[0] + Lmu * ( d3[1] + Lmu * ( d3[2] + Lmu * ( d3[3] + Lmu * d3[4] ) ) );
          return coup * ( lo + coup * ( nlo + coup * ( nnlo + coup * nnnlo ) ) );
        };
      }

    // Define the integrands
    const Integrator I1{[=] (double const& mu) -> double{ return gammaFg(mu) / mu; }};
    const Integrator I2{[=] (double const& mu) -> double{ return gammaK(mu) / mu; }};
    const Integrator I3{[=] (double const& mu) -> double{ return gammaK(mu) * log(mu) / mu; }};

    // Construct function that returns the perturbative evolution
    // kernel.
    const auto EvolFactor = [=] (double const& b, double const& muf, double const& zetaf) -> double
    {
      // Define lower scales
      const double mu0   = Ci * 2 * exp(- emc) / b;
      const double zeta0 = mu0 * mu0;

      // Compute argument of the exponent of the evolution factors
      const double IntI1 = I1.integrate(mu0, muf, thrs, IntEps);
      const double IntI2 = I2.integrate(mu0, muf, thrs, IntEps) * log(zetaf);
      const double IntI3 = I3.integrate(mu0, muf, thrs, IntEps);

      // Compute the evolution factors
      const double Klz = ( K(mu0) * log( zetaf / zeta0 ) - IntI2 ) / 2 + IntI3;
      const double Rg  = exp( CA * Klz + IntI1 );

      // Return the evolution factor
      return Rg;
    };

    return EvolFactor;
  }

  //_____________________________________________________________________________
  std::function<double(double const&)> QuarkAnalyticEvolutionFactor(TmdObjects const& TmdObj,
                                                                    double     const& mu0,
                                                                    double     const& Alphas0,
                                                                    double     const& kappa,
                                                                    double     const& kappa0,
                                                                    int        const& PerturbativeOrder)
  {
    // Useful definitions
    const double LQ   = log(kappa / kappa0);
    const double LQ2  = LQ * LQ;
    const double LQ3  = LQ * LQ2;
    const double LQ4  = LQ * LQ3;

    const double lnk  = log(kappa);
    const double lnk2 = lnk * lnk;
    const double lnk3 = lnk * lnk2;

    const double a0  = Alphas0 / FourPi;
    const double a02 = a0 * a0;
    const double a03 = a0 * a02;

    const double bt0 = - 2 * TmdObj.Beta.at(0);
    const double bt1 = - 2 * TmdObj.Beta.at(1);
    const double bt2 = - 2 * TmdObj.Beta.at(2);
    const double bt3 = - 2 * TmdObj.Beta.at(3);
    const double b1  = bt1 / bt0;
    const double b2  = bt2 / bt0;
    const double b3  = bt3 / bt0;

    const double bt02 = bt0 * bt0;
    const double bt03 = bt0 * bt02;
    const double bt04 = bt0 * bt03;
    const double bt12 = bt1 * bt1;
    const double b12  = b1 * b1;
    const double b13  = b1 * b12;

    const double A1q = CF * TmdObj.GammaK.at(0) / 2;
    const double A2q = CF * ( TmdObj.GammaK.at(1) / 2 + TmdObj.Beta.at(0) * TmdObj.KCS.at(0)[0] / 2 );
    const double A3q = CF * ( TmdObj.GammaK.at(2) / 2 + TmdObj.Beta.at(1) * TmdObj.KCS.at(0)[0] / 2 + TmdObj.Beta.at(0) * TmdObj.KCS.at(1)[0] );
    const double A4q = CF * ( TmdObj.GammaK.at(3) / 2 + TmdObj.Beta.at(2) * TmdObj.KCS.at(0)[0] / 2 + TmdObj.Beta.at(1) * TmdObj.KCS.at(1)[0] + 3 * TmdObj.Beta.at(0) * TmdObj.KCS.at(2)[0] / 2 );

    const double B1q = - TmdObj.GammaFq.at(0) - CF * TmdObj.KCS.at(0)[0];
    const double B2q = - TmdObj.GammaFq.at(1) - CF * TmdObj.KCS.at(1)[0];
    const double B3q = - TmdObj.GammaFq.at(2) - CF * TmdObj.KCS.at(2)[0];

    const double Bb1q = B1q + 2 * A1q * LQ;
    const double Bb2q = B2q + 2 * A2q * LQ;
    const double Bb3q = B3q + 2 * A3q * LQ;

    // Construct function that returns the perturbative evolution
    // kernel.
    return [=] (double const& b) -> double
    {
      // Define lambda
      const double mub = 2 * exp(- emc) / b;
      const double L   = log(kappa * mub / mu0);
      const double lm  = a0 * bt0 * L;

      // Useful definitions
      const double lm2    = lm * lm;
      const double lm3    = lm * lm2;
      const double oml    = 1 - lm;
      const double oml2   = oml * oml;
      const double lmo    = - oml;
      const double lmo2   = lmo * lmo;
      const double lmo3   = lmo * lmo2;
      const double lnoml  = log(oml);
      const double lnoml2 = lnoml * lnoml;
      const double lnoml3 = lnoml * lnoml2;

      // g0 function for quarks computed at fixed perturbative order
      const double g0q = 1
      + (PerturbativeOrder > NLL || PerturbativeOrder <= NLLp ?
         - 2 * a0 * ( LQ2 * A1q + LQ * B1q ) : 0)
      + (PerturbativeOrder > NNLL || PerturbativeOrder <= NNLLp ?
         ( a02 * ( 4 * pow(LQ2 * A1q + LQ * B1q, 2)
                   + ( 2 * ( - 6 * LQ2 * A2q - 6 * LQ * B2q - 2 * LQ3 * A1q * bt0 + 6 * LQ2 * lnk * A1q * bt0 - 3 * LQ2 * B1q * bt0 + 6 * LQ * lnk * B1q * bt0 ) ) / 3. ) ) / 2. : 0)
      + (PerturbativeOrder > NNNLL || PerturbativeOrder <= NNNLLp ?
         ( a03 * ( - 6 * LQ2 * A3q - 6 * LQ * B3q - 4 * LQ3 * A2q * bt0 + 12 * LQ2 * lnk * A2q * bt0 - 2 * LQ3 * A1q * b1 * bt0 + 6 * LQ2 * lnk * A1q * b1 * bt0 - 3 * LQ2 * b1 * B1q * bt0
                   + 6 * LQ * lnk * b1 * B1q * bt0 - 6 * LQ2 * B2q * bt0 + 12 * LQ * lnk * B2q * bt0 - LQ4 * A1q * bt02 + 4 * LQ3 * lnk * A1q * bt02 - 6 * LQ2 * lnk2 * A1q * bt02 - 2 * LQ3 * B1q * bt02
                   + 6 * LQ2 * lnk * B1q * bt02 - 6 * LQ * lnk2 * B1q * bt02
                   - ( 4 * ( LQ2 * A1q + LQ * B1q ) * ( - 6 * LQ2 * A2q - 6 * LQ * B2q - 2 * LQ3 * A1q * bt0 + 6 * LQ2 * lnk * A1q * bt0 - 3 * LQ2 * B1q * bt0 + 6 * LQ * lnk * B1q * bt0 ) ) / 3.
                   - ( LQ2 * A1q + LQ * B1q ) * ( 4 * pow(LQ2 * A1q + LQ * B1q, 2) + ( 2 * ( - 6 * LQ2 * A2q - 6 * LQ * B2q - 2 * LQ3 * A1q * bt0 + 6 * LQ2 * lnk * A1q * bt0
                                                                                             - 3 * LQ2 * B1q * bt0 + 6 * LQ * lnk * B1q * bt0 ) ) / 3. ) ) ) / 3. : 0);

      // Initialise argument of the exponent with the g1-functions, i.e. LL
      const double g1q = 4 * A1q / bt0 * ( lm + log(1 - lm) ) / lm;
      double Sq = L * g1q;

      // Include NLL correction if necessary
      if(PerturbativeOrder >= NLL || PerturbativeOrder <= NLLp)
        {
          const double g2q = 4 * bt1 * A1q / pow(bt0, 3) * ( pow(lnoml, 2) / 2 + lnoml / oml + lm / oml )
          - ( 4 * A2q / pow(bt0, 2) - 4 * A1q * lnk / bt0 ) * ( lm / oml + lnoml ) - 2 * Bb1q / bt0 * lnoml;
          Sq += g2q;
        }

      // Include NNLL correction if necessary
      if(PerturbativeOrder >= NNLL || PerturbativeOrder <= NNLLp)
        {
          const double g3q = - 4 * ( bt0 * bt2 - bt12 ) * A1q / bt04 * ( lm * ( 3 * lm - 2 ) / 2 / oml2 - lnoml )
          + 2 * bt12 * A1q / bt04 * ( 2 * lm / oml + 2 * lnoml / oml + ( 1 - 2 * lm ) * lnoml2 / oml2 )
          + ( 4 * bt1 * A2q / bt03 - 4 * bt1 * A1q * lnk / bt02 ) * ( lm * ( 3 * lm - 2 ) / 2 / oml2 - ( 1 - 2 * lm ) * lnoml / oml2 )
          - ( 2 * A3q / bt02 - 4 * A2q * lnk / bt0 + 2 * A1q * pow(lnk, 2) - 2 * bt1 * A1q * lnk / bt02 ) * pow(lm, 2) / oml2
          - 2 * bt1 * Bb1q / bt02 * ( lm / oml + lnoml / oml ) + ( 2 * Bb2q / bt0 - 2 * Bb1q * lnk ) * lm / oml;
          Sq += a0 * g3q;
        }

      // Include NNNLL correction if necessary
      if(PerturbativeOrder >= NNNLL || PerturbativeOrder <= NNNLLp)
        {
          const double g4q = A3q * ( ( ( lm * ( 6 - 15 * lm + 5 * lm2 ) + ( 6 - 18 * lm ) * lnoml ) * b1 ) / ( 3. * lmo3 * bt02 ) + ( 2 * ( -3 + lm ) * lm2 * lnk ) / ( lmo3 * bt0 ) )
          - ( 2 * ( -3 + lm ) * lm2 * A4q ) / ( 3. * lmo3 * bt02 ) + ( Bb3q * ( - 6 * lm * bt0 + 9 * lm2 * bt0 - 3 * lm3 * bt0 ) ) / ( 3. * lmo3 * bt02 )
          + A2q * ( ( - 6 * lm * b12 + 9 * lm2 * b12 - 11 * lm3 * b12 - 6 * lnoml * b12 +  6 * lm * lnoml * b12 - 6 * lnoml2 * b12 + 18 * lm * lnoml2 * b12 + 8 * lm3 * b2 ) / ( 3. * lmo3 * bt02 )
                    + ( lnk * ( -12 * lm * b1 * bt0 + 18 * lm2 * b1 * bt0 - 6 * lm3 * b1 * bt0 - 12 * lnoml * b1 * bt0 + 36 * lm * lnoml * b1 * bt0 ) ) / ( 3. * lmo3 * bt02 )
                    + ( lnk2 * ( 18 * lm2 * bt02 - 6 * lm3 * bt02 ) ) / ( 3. * lmo3 * bt02 ) )
          + Bb2q * ( ( 6 * lm * b1 * bt0 - 9 * lm2 * b1 * bt0 + 3 * lm3 * b1 * bt0 + 6 * lnoml * b1 * bt0 - 6 * lm * lnoml * b1 * bt0 ) / ( 3. * lmo3 * bt02 )
                     + ( lnk * ( 12 * lm * bt02 - 18 * lm2 * bt02 + 6 * lm3 * bt02 ) ) / ( 3. * lmo3 * bt02 ) )
          + Bb1q * ( ( 3 * lm2 * b12 * bt0 - 3 * lm3 * b12 * bt0 - 3 * lnoml2 * b12 * bt0 + 3 * lm * lnoml2 * b12 * bt0 - 3 * lm2 * b2 * bt0 + 3 * lm3 * b2 * bt0 ) / ( 3. * lmo3 * bt02 )
                     + ( lnk * ( - 6 * lnoml * b1 * bt02 + 6 * lm * lnoml * b1 * bt02 ) ) / ( 3. * lmo3 * bt02 ) + ( lnk2 * ( - 6 * lm * bt03 + 9 * lm2 * bt03 - 3 * lm3 * bt03 ) ) / ( 3. * lmo3 * bt02 ) )
          + A1q * ( ( 2 * lm3 * b13 + 6 * lm2 * lnoml * b13 + 6 * lm3 * lnoml * b13 + 6 * lm * lnoml2 * b13 + 2 * lnoml3 * b13 - 6 * lm * lnoml3 * b13
                      + 6 * lm * b1 * b2 - 15 * lm2 * b1 * b2 + 5 * lm3 * b1 * b2 + 6 * lnoml * b1 * b2 - 18 * lm * lnoml * b1 * b2 + 12 * lm2 * lnoml * b1 * b2
                      - 12 * lm3 * lnoml * b1 * b2 - 6 * lm * b3 + 15 * lm2 * b3 - 7 * lm3 * b3 - 6 * lnoml * b3 + 18 * lm * lnoml * b3 - 18 * lm2 * lnoml * b3 + 6 * lm3 * lnoml * b3 ) / ( 3. * lmo3 * bt02 )
                    + ( lnk * ( 6 * lm2 * b12 * bt0 + 6 * lm3 * b12 * bt0 + 12 * lm * lnoml * b12 * bt0 + 6 * lnoml2 * b12 * bt0
                                - 18 * lm * lnoml2 * b12 * bt0 - 6 * lm2 * b2 * bt0 - 6 * lm3 * b2 * bt0 ) ) / ( 3. * lmo3 * bt02 )
                    + ( lnk2 * ( 6 * lm * b1 * bt02 + 6 * lnoml * b1 * bt02 - 18 * lm * lnoml * b1 * bt02 ) ) / ( 3. * lmo3 * bt02 )
                    + ( lnk3 * ( - 6 * lm2 * bt03 + 2 * lm3 * bt03 ) ) / ( 3. * lmo3 * bt02 ) );
          Sq += a02 * g4q;
        }

      // Construct form factor and return
      return sqrt(g0q * exp(Sq));
    };
  }

  //_____________________________________________________________________________
  std::function<double(double const&)> GluonAnalyticEvolutionFactor(TmdObjects const& TmdObj,
                                                                    double     const& mu0,
                                                                    double     const& Alphas0,
                                                                    double     const& kappa,
                                                                    double     const& kappa0,
                                                                    int        const& PerturbativeOrder)
  {
    // Useful definitions
    const double LQ   = log(kappa / kappa0);
    const double LQ2  = LQ * LQ;
    const double LQ3  = LQ * LQ2;
    const double LQ4  = LQ * LQ3;

    const double lnk  = log(kappa);
    const double lnk2 = lnk * lnk;
    const double lnk3 = lnk * lnk2;

    const double a0  = Alphas0 / FourPi;
    const double a02 = a0 * a0;
    const double a03 = a0 * a02;

    const double bt0 = - 2 * TmdObj.Beta.at(0);
    const double bt1 = - 2 * TmdObj.Beta.at(1);
    const double bt2 = - 2 * TmdObj.Beta.at(2);
    const double bt3 = - 2 * TmdObj.Beta.at(3);
    const double b1  = bt1 / bt0;
    const double b2  = bt2 / bt0;
    const double b3  = bt3 / bt0;

    const double bt02 = bt0 * bt0;
    const double bt03 = bt0 * bt02;
    const double bt04 = bt0 * bt03;
    const double bt12 = bt1 * bt1;
    const double b12  = b1 * b1;
    const double b13  = b1 * b12;

    const double A1g = CA * TmdObj.GammaK.at(0) / 2;
    const double A2g = CA * ( TmdObj.GammaK.at(1) / 2 + TmdObj.Beta.at(0) * TmdObj.KCS.at(0)[0] / 2 );
    const double A3g = CA * ( TmdObj.GammaK.at(2) / 2 + TmdObj.Beta.at(1) * TmdObj.KCS.at(0)[0] / 2 + TmdObj.Beta.at(0) * TmdObj.KCS.at(1)[0] );
    const double A4g = CA * ( TmdObj.GammaK.at(3) / 2 + TmdObj.Beta.at(2) * TmdObj.KCS.at(0)[0] / 2 + TmdObj.Beta.at(1) * TmdObj.KCS.at(1)[0] + 3 * TmdObj.Beta.at(0) * TmdObj.KCS.at(2)[0] / 2 );

    const double B1g = - TmdObj.GammaFg.at(0) - CA * TmdObj.KCS.at(0)[0];
    const double B2g = - TmdObj.GammaFg.at(1) - CA * TmdObj.KCS.at(1)[0];
    const double B3g = - TmdObj.GammaFg.at(2) - CA * TmdObj.KCS.at(2)[0];

    const double Bb1g = B1g + 2 * A1g * LQ;
    const double Bb2g = B2g + 2 * A2g * LQ;
    const double Bb3g = B3g + 2 * A3g * LQ;

    // Construct function that returns the perturbative evolution
    // kernel.
    return [=] (double const& b) -> double
    {
      // Define lambda
      const double mub = 2 * exp(- emc) / b;
      const double L   = log(kappa * mub / mu0);
      const double lm  = a0 * bt0 * L;

      // Useful definitions
      const double lm2    = lm * lm;
      const double lm3    = lm * lm2;
      const double oml    = 1 - lm;
      const double oml2   = oml * oml;
      const double lmo    = - oml;
      const double lmo2   = lmo * lmo;
      const double lmo3   = lmo * lmo2;
      const double lnoml  = log(oml);
      const double lnoml2 = lnoml * lnoml;
      const double lnoml3 = lnoml * lnoml2;

      // g0 function for gluons computed at fixed perturbative order
      const double g0g = 1
      + (PerturbativeOrder > NLL || PerturbativeOrder <= NLLp ?
         - 2 * a0 * ( LQ2 * A1g + LQ * B1g ) : 0)
      + (PerturbativeOrder > NNLL || PerturbativeOrder <= NNLLp ?
         ( a02 * ( 4 * pow(LQ2 * A1g + LQ * B1g, 2)
                   + ( 2 * ( - 6 * LQ2 * A2g - 6 * LQ * B2g - 2 * LQ3 * A1g * bt0 + 6 * LQ2 * lnk * A1g * bt0 - 3 * LQ2 * B1g * bt0 + 6 * LQ * lnk * B1g * bt0 ) ) / 3. ) ) / 2. : 0)
      + (PerturbativeOrder > NNNLL || PerturbativeOrder <= NNNLLp ?
         ( a03 * ( - 6 * LQ2 * A3g - 6 * LQ * B3g - 4 * LQ3 * A2g * bt0 + 12 * LQ2 * lnk * A2g * bt0 - 2 * LQ3 * A1g * b1 * bt0 + 6 * LQ2 * lnk * A1g * b1 * bt0 - 3 * LQ2 * b1 * B1g * bt0
                   + 6 * LQ * lnk * b1 * B1g * bt0 - 6 * LQ2 * B2g * bt0 + 12 * LQ * lnk * B2g * bt0 - LQ4 * A1g * bt02 + 4 * LQ3 * lnk * A1g * bt02 - 6 * LQ2 * lnk2 * A1g * bt02 - 2 * LQ3 * B1g * bt02
                   + 6 * LQ2 * lnk * B1g * bt02 - 6 * LQ * lnk2 * B1g * bt02
                   - ( 4 * ( LQ2 * A1g + LQ * B1g ) * ( - 6 * LQ2 * A2g - 6 * LQ * B2g - 2 * LQ3 * A1g * bt0 + 6 * LQ2 * lnk * A1g * bt0 - 3 * LQ2 * B1g * bt0 + 6 * LQ * lnk * B1g * bt0 ) ) / 3.
                   - ( LQ2 * A1g + LQ * B1g ) * ( 4 * pow(LQ2 * A1g + LQ * B1g, 2) + ( 2 * ( - 6 * LQ2 * A2g - 6 * LQ * B2g - 2 * LQ3 * A1g * bt0 + 6 * LQ2 * lnk * A1g * bt0
                                                                                             - 3 * LQ2 * B1g * bt0 + 6 * LQ * lnk * B1g * bt0 ) ) / 3. ) ) ) / 3. : 0);

      // Initialise argument of the exponent with the g1-functions, i.e. LL
      const double g1g = 4 * A1g / bt0 * ( lm + log(1 - lm) ) / lm;
      double Sg = L * g1g;

      // Include NLL correction if necessary
      if(PerturbativeOrder >= NLL || PerturbativeOrder <= NLLp)
        {
          const double g2g = 4 * bt1 * A1g / pow(bt0, 3) * ( pow(lnoml, 2) / 2 + lnoml / oml + lm / oml )
          - ( 4 * A2g / pow(bt0, 2) - 4 * A1g * lnk / bt0 ) * ( lm / oml + lnoml ) - 2 * Bb1g / bt0 * lnoml;
          Sg += g2g;
        }

      // Include NNLL correction if necessary
      if(PerturbativeOrder >= NNLL || PerturbativeOrder <= NNLLp)
        {
          const double g3g = - 4 * ( bt0 * bt2 - bt12 ) * A1g / bt04 * ( lm * ( 3 * lm - 2 ) / 2 / oml2 - lnoml )
          + 2 * bt12 * A1g / bt04 * ( 2 * lm / oml + 2 * lnoml / oml + ( 1 - 2 * lm ) * lnoml2 / oml2 )
          + ( 4 * bt1 * A2g / bt03 - 4 * bt1 * A1g * lnk / bt02 ) * ( lm * ( 3 * lm - 2 ) / 2 / oml2 - ( 1 - 2 * lm ) * lnoml / oml2 )
          - ( 2 * A3g / bt02 - 4 * A2g * lnk / bt0 + 2 * A1g * pow(lnk, 2) - 2 * bt1 * A1g * lnk / bt02 ) * pow(lm, 2) / oml2
          - 2 * bt1 * Bb1g / bt02 * ( lm / oml + lnoml / oml ) + ( 2 * Bb2g / bt0 - 2 * Bb1g * lnk ) * lm / oml;
          Sg += a0 * g3g;
        }

      // Include NNNLL correction if necessary
      if(PerturbativeOrder >= NNNLL || PerturbativeOrder <= NNNLLp)
        {
          const double g4g = A3g * ( ( ( lm * ( 6 - 15 * lm + 5 * lm2 ) + ( 6 - 18 * lm ) * lnoml ) * b1 ) / ( 3. * lmo3 * bt02 ) + ( 2 * ( -3 + lm ) * lm2 * lnk ) / ( lmo3 * bt0 ) )
          - ( 2 * ( -3 + lm ) * lm2 * A4g ) / ( 3. * lmo3 * bt02 ) + ( Bb3g * ( - 6 * lm * bt0 + 9 * lm2 * bt0 - 3 * lm3 * bt0 ) ) / ( 3. * lmo3 * bt02 )
          + A2g * ( ( - 6 * lm * b12 + 9 * lm2 * b12 - 11 * lm3 * b12 - 6 * lnoml * b12 +  6 * lm * lnoml * b12 - 6 * lnoml2 * b12 + 18 * lm * lnoml2 * b12 + 8 * lm3 * b2 ) / ( 3. * lmo3 * bt02 )
                    + ( lnk * ( -12 * lm * b1 * bt0 + 18 * lm2 * b1 * bt0 - 6 * lm3 * b1 * bt0 - 12 * lnoml * b1 * bt0 + 36 * lm * lnoml * b1 * bt0 ) ) / ( 3. * lmo3 * bt02 )
                    + ( lnk2 * ( 18 * lm2 * bt02 - 6 * lm3 * bt02 ) ) / ( 3. * lmo3 * bt02 ) )
          + Bb2g * ( ( 6 * lm * b1 * bt0 - 9 * lm2 * b1 * bt0 + 3 * lm3 * b1 * bt0 + 6 * lnoml * b1 * bt0 - 6 * lm * lnoml * b1 * bt0 ) / ( 3. * lmo3 * bt02 )
                     + ( lnk * ( 12 * lm * bt02 - 18 * lm2 * bt02 + 6 * lm3 * bt02 ) ) / ( 3. * lmo3 * bt02 ) )
          + Bb1g * ( ( 3 * lm2 * b12 * bt0 - 3 * lm3 * b12 * bt0 - 3 * lnoml2 * b12 * bt0 + 3 * lm * lnoml2 * b12 * bt0 - 3 * lm2 * b2 * bt0 + 3 * lm3 * b2 * bt0 ) / ( 3. * lmo3 * bt02 )
                     + ( lnk * ( - 6 * lnoml * b1 * bt02 + 6 * lm * lnoml * b1 * bt02 ) ) / ( 3. * lmo3 * bt02 ) + ( lnk2 * ( - 6 * lm * bt03 + 9 * lm2 * bt03 - 3 * lm3 * bt03 ) ) / ( 3. * lmo3 * bt02 ) )
          + A1g * ( ( 2 * lm3 * b13 + 6 * lm2 * lnoml * b13 + 6 * lm3 * lnoml * b13 + 6 * lm * lnoml2 * b13 + 2 * lnoml3 * b13 - 6 * lm * lnoml3 * b13
                      + 6 * lm * b1 * b2 - 15 * lm2 * b1 * b2 + 5 * lm3 * b1 * b2 + 6 * lnoml * b1 * b2 - 18 * lm * lnoml * b1 * b2 + 12 * lm2 * lnoml * b1 * b2
                      - 12 * lm3 * lnoml * b1 * b2 - 6 * lm * b3 + 15 * lm2 * b3 - 7 * lm3 * b3 - 6 * lnoml * b3 + 18 * lm * lnoml * b3 - 18 * lm2 * lnoml * b3 + 6 * lm3 * lnoml * b3 ) / ( 3. * lmo3 * bt02 )
                    + ( lnk * ( 6 * lm2 * b12 * bt0 + 6 * lm3 * b12 * bt0 + 12 * lm * lnoml * b12 * bt0 + 6 * lnoml2 * b12 * bt0
                                - 18 * lm * lnoml2 * b12 * bt0 - 6 * lm2 * b2 * bt0 - 6 * lm3 * b2 * bt0 ) ) / ( 3. * lmo3 * bt02 )
                    + ( lnk2 * ( 6 * lm * b1 * bt02 + 6 * lnoml * b1 * bt02 - 18 * lm * lnoml * b1 * bt02 ) ) / ( 3. * lmo3 * bt02 )
                    + ( lnk3 * ( - 6 * lm2 * bt03 + 2 * lm3 * bt03 ) ) / ( 3. * lmo3 * bt02 ) );
          Sg += a02 * g4g;
        }

      // Construct form factors and return
      return sqrt(g0g * exp(Sg));
    };
  }

  //_____________________________________________________________________________
  std::function<double(double const&, double const&)> CollinsSoperKernel(std::map<int, TmdObjects>            const& TmdObj,
                                                                         std::function<double(double const&)> const& Alphas,
                                                                         int                                  const& PerturbativeOrder,
                                                                         double                               const& Ci,
                                                                         double                               const& IntEps)
  {
    // Retrieve thresholds from "TmdObj"
    std::vector<double> thrs;
    for(auto const& obj : TmdObj)
      {
        const int    nf  = obj.first;
        const double thr = obj.second.Threshold;
        if ((int) thrs.size() < nf)
          thrs.resize(nf);
        thrs[nf-1] = thr;
      }

    // Define the log(Ci) to assess scale variations
    const double Lmu = log(Ci);

    // Create functions needed for the TMD evolution
    std::function<double(double const&)> gammaK;
    std::function<double(double const&)> K;
    // LL
    if (PerturbativeOrder == LL)
      {
        gammaK  = [=] (double const& mu) -> double
        {
          const double coup = Alphas(mu) / FourPi;
          return coup * TmdObj.at(NF(mu, thrs)).GammaK.at(0);
        };
        K = [=] (double const&) -> double{ return 0; };
      }
    // NLL
    else if (PerturbativeOrder == NLL || PerturbativeOrder == NLLp)
      {
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * gc.at(1) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const double coup = Alphas(mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          return coup * lo;
        };
      }
    // NNLL
    else if (PerturbativeOrder == NNLL || PerturbativeOrder == NNLLp)
      {
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * ( gc.at(1) + coup * gc.at(2) ) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const std::vector<double> d1 = d.at(1);
          const double coup = Alphas(mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          const double nlo  = d1[0] + Lmu * ( d1[1] + Lmu * d1[2] );
          return coup * ( lo + coup * nlo );
        };
      }
    // N3LL
    else if (PerturbativeOrder == NNNLL || PerturbativeOrder == NNNLLp)
      {
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * ( gc.at(1) + coup * ( gc.at(2) + coup * gc.at(3) ) ) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const std::vector<double> d1 = d.at(1);
          const std::vector<double> d2 = d.at(2);
          const double coup = Alphas(mu) / FourPi;
          const double lo   = d0[0] + Lmu * d0[1];
          const double nlo  = d1[0] + Lmu * ( d1[1] + Lmu * d1[2] );
          const double nnlo = d2[0] + Lmu * ( d2[1] + Lmu * ( d2[2] + Lmu * d2[3] ) );
          return coup * ( lo + coup * ( nlo + coup * nnlo ) );
        };
      }
    // N4LL
    else if (PerturbativeOrder == N4LL)
      {
        gammaK = [=] (double const& mu) -> double
        {
          const auto& gc    = TmdObj.at(NF(mu, thrs)).GammaK;
          const double coup = Alphas(mu) / FourPi;
          return coup * ( gc.at(0) + coup * ( gc.at(1) + coup * ( gc.at(2) + coup * ( gc.at(3) + coup * gc.at(4) ) ) ) );
        };
        K = [=] (double const& mu) -> double
        {
          const auto& d = TmdObj.at(NF(mu, thrs)).KCS;
          const std::vector<double> d0 = d.at(0);
          const std::vector<double> d1 = d.at(1);
          const std::vector<double> d2 = d.at(2);
          const std::vector<double> d3 = d.at(3);
          const double coup  = Alphas(mu) / FourPi;
          const double lo    = d0[0] + Lmu * d0[1];
          const double nlo   = d1[0] + Lmu * ( d1[1] + Lmu * d1[2] );
          const double nnlo  = d2[0] + Lmu * ( d2[1] + Lmu * ( d2[2] + Lmu * d2[3] ) );
          const double nnnlo = d3[0] + Lmu * ( d3[1] + Lmu * ( d3[2] + Lmu * ( d3[3] + Lmu * d3[4] ) ) );
          return coup * ( lo + coup * ( nlo + coup * ( nnlo + coup * nnnlo ) ) );
        };
      }

    // Define the integrands
    const Integrator I2{[=] (double const& mu) -> double{ return gammaK(mu) / mu; }};

    // Construct function that returns the perturbative evolution
    // kernel.
    const auto CSKernel = [=] (double const& b, double const& muf) -> double
    {
      // Define lower scales
      const double mu0 = Ci * 2 * exp(- emc) / b;

      // Compute argument of the exponent of the evolution factors
      const double IntI2 = I2.integrate(mu0, muf, thrs, IntEps);

      // Compute the evolution factors
      const double Klz = CF * ( K(mu0) - IntI2 );

      // Return the evolution factor
      return Klz;
    };

    return CSKernel;
  }

  //_____________________________________________________________________________
  std::function<Set<Distribution>(double const&, double const&, double const&)> BuildTmdPDFsMassive(std::map<int, TmdObjects>                       const& TmdObj,
                                                                                                    std::function<Set<Distribution>(double const&)> const& CollPDFs,
                                                                                                    std::function<double(double const&)>            const& Alphas,
                                                                                                    int                                             const& PerturbativeOrder,
                                                                                                    double                                          const& Ci,
                                                                                                    double                                          const& IntEps)
  {
    // Match TMDs onto collinear PDFs
    const std::function<Set<Distribution>(double const&)> MatchedTmdPDFs = MatchTmdPDFsMassive(TmdObj, CollPDFs, Alphas, PerturbativeOrder, Ci);

    // Compute TMD evolution factors
    const std::function<std::vector<double>(double const&, double const&, double const&)> EvolFactors = EvolutionFactorsMassive(TmdObj, Alphas, PerturbativeOrder, Ci, IntEps);

    // Computed TMDPDFs at the final scale by multiplying the initial
    // scale TMDPDFs by the evolution factor.
    const auto EvolvedTMDs = [=] (double const& b, double const& muf, double const& zetaf) -> Set<Distribution>
    {
      return EvolFactors(b, muf, zetaf) * MatchedTmdPDFs(b);
    };

    return EvolvedTMDs;
  }

  //_____________________________________________________________________________
  std::function<Set<Distribution>(double const&)> MatchTmdPDFsMassive(std::map<int, TmdObjects>                       const& TmdObj,
                                                                      std::function<Set<Distribution>(double const&)> const& CollPDFs,
                                                                      std::function<double(double const&)>            const& Alphas,
                                                                      int                                             const& PerturbativeOrder,
                                                                      double                                          const& Ci)
  {
    // Mass effects start at NLL'
    if (PerturbativeOrder == LL || PerturbativeOrder == NLL)
      return MatchTmdPDFs(TmdObj, CollPDFs, Alphas, PerturbativeOrder, Ci);

    // Get massless matching functions
    const std::function<Set<Operator>(double const&)> MatchFunc = MatchingFunctionsPDFs(TmdObj, Alphas, PerturbativeOrder, Ci);

    // Retrieve heavy-quark masses from "TmdObj"
    std::map<int, double> masses;
    for (auto const& obj : TmdObj)
      if (obj.second.Threshold > 0)
        masses.insert({obj.first, obj.second.Threshold});

    // Mass-independent operators
    const Grid& g = TmdObj.begin()->second.MatchingFunctionsPDFs.at(0)[0].GetObjects().begin()->second.GetGrid();
    const Operator Zero {g, Null{}};
    const Operator O1ns {g, C1nspdf{}};
    const Operator O1qg {g, C1qgpdf{}};
    const Operator O1gq {g, C1gqpdf{}};
    const Operator O0qg {g, P0qg{1}};

    // Construct function that returns the product of matching
    // functions and collinear PDFs.
    const auto MatchedTMDs = [=] (double const& b) -> Set<Distribution>
    {
      // Define lower scale
      const double mu0 = Ci * 2 * exp(- emc) / b;

      // Massless TMDs
      Set<Distribution> PDFs = CollPDFs(mu0);
      Set<Distribution> TMDs = MatchFunc(mu0) * PDFs;

      // Include mass effects quark by quark
      const double coup = Alphas(mu0) / FourPi;
      for (auto const& hq : masses)
        {
          const double mb = hq.second * b;
          std::map<int, Operator> OM;
          for (int i = MatchingBasisQCD::M0; i <= MatchingBasisQCD::M12; i++)
            OM.insert({i, Zero});

          if (mu0 > hq.second)
            {
              // Replace massless with massive matching functions
              const Operator Ohg = Operator{O0qg.GetGrid(), C1hgpdf{mb}} - O1qg;
              const Operator Ogh = Operator{O0qg.GetGrid(), C1ghpdf{mb}} - O1gq;
              const Operator Ohh = Operator{O0qg.GetGrid(), C1hhpdf{mb}} - O1ns;
              OM.at(MatchingBasisQCD::M2) = Ogh;
              OM.at(MatchingBasisQCD::M3) = Ogh;
              OM.at(MatchingBasisQCD::M4) = Ohg;
              OM.at(MatchingBasisQCD::M8) = Ohg;
              OM.at(MatchingBasisQCD::M5) = Ohh;
              OM.at(MatchingBasisQCD::M6) = Ohh;
              OM.at(MatchingBasisQCD::M9) = Ohh;
            }
          else
            {
              // Undo the subtraction of the collinear logarithm
              const Operator Ohg = Operator{O0qg.GetGrid(), C1hgpdf{mb}} - 2 * ( log(mb / 2) + emc ) * O0qg;
              OM.at(MatchingBasisQCD::M4) = Ohg;
              OM.at(MatchingBasisQCD::M8) = Ohg;
            }

          // Convolute with the PDFs
          const int h = hq.first;
          PDFs.SetMap(MatchingBasisQCD{h - 1});
          std::map<int, Distribution> DTMDs = ( Set<Operator> {MatchingBasisQCD{h - 1}, OM} * PDFs ).GetObjects();

          // Include the hh channel for h - hbar, that is not part of
          // the matching basis.
          Distribution hm = PDFs.at(MatchingBasisQCD::VALENCE) / 6 - PDFs.at(2 * h) / h;
          for (int k = h + 1; k <= 6; k++)
            hm += PDFs.at(2 * k) / ( k * ( k - 1 ) );
          const Distribution Chm = OM.at(MatchingBasisQCD::M5) * hm;
          DTMDs.at(MatchingBasisQCD::VALENCE) += Chm;
          DTMDs.at(2 * h) -= ( h - 1 ) * Chm;
          for (int k = h + 1; k <= 6; k++)
            DTMDs.at(2 * k) += Chm;

          // Add to the massless TMDs
          TMDs += coup * Set<Distribution> {TMDs.GetMap(), DTMDs};
        }

      return TMDs;
    };

    return MatchedTMDs;
  }

  //_____________________________________________________________________________
  std::function<std::vector<double>(double const&, double const&, double const&)> EvolutionFactorsMassive(std::map<int, TmdObjects>            const& TmdObj,
                                                                                                          std::function<double(double const&)> const& Alphas,
                                                                                                          int                                  const& PerturbativeOrder,
                                                                                                          double                               const& Ci,
                                                                                                          double                               const& IntEps)
  {
    // Get massless evolution factors
    const std::function<std::vector<double>(double const&, double const&, double const&)> EvolFactors = EvolutionFactors(TmdObj, Alphas, PerturbativeOrder, Ci, IntEps);

    // Mass effects start at NNLL
    if (std::abs(PerturbativeOrder) < NNLL)
      return EvolFactors;

    // Retrieve heavy-quark masses from "TmdObj"
    std::vector<double> masses;
    for (auto const& obj : TmdObj)
      if (obj.second.Threshold > 0)
        masses.push_back(obj.second.Threshold);

    // Construct function that returns the massive evolution factors
    const auto EvolFactorsMassive = [=] (double const& b, double const& muf, double const& zetaf) -> std::vector<double>
    {
      // Define lower scale
      const double mu0  = Ci * 2 * exp(- emc) / b;
      const double coup = Alphas(mu0) / FourPi;

      // Compute the mass correction to the exponent
      double DS = 0;
      for (auto const& m : masses)
        {
          // Collins-Soper kernel in mu0. If the heavy quark is not
          // active, only the integral part of KCS10m contributes.
          const double L  = 2 * ( log(m * b / 2) + emc );
          const double DK = KCS10m(m * b) + TR * ( mu0 > m ? - 224. / 27 : 8 * L * L / 3 + 80 * L / 9 + 224. / 27 );
          DS += pow(coup, 2) * DK * log(sqrt(zetaf) / mu0);

          // Threshold crossing
          if (mu0 <= m && muf > m)
            DS -= pow(Alphas(m) / FourPi, 2) * 224 * TR / 27 * log(sqrt(zetaf) / m);
          else if (mu0 > m && muf <= m)
            DS += pow(Alphas(m) / FourPi, 2) * 224 * TR / 27 * log(sqrt(zetaf) / m);
        }

      // Correct the massless evolution factors
      std::vector<double> R = EvolFactors(b, muf, zetaf);
      R[0] *= exp(CA * DS);
      for (int i = 1; i < (int) R.size(); i++)
        R[i] *= exp(CF * DS);

      return R;
    };

    return EvolFactorsMassive;
  }

  //_____________________________________________________________________________
  std::function<double(double const&, double const&, double const&)> QuarkEvolutionFactorMassive(std::map<int, TmdObjects>            const& TmdObj,
                                                                                                 std::function<double(double const&)> const& Alphas,
                                                                                                 int                                  const& PerturbativeOrder,
                                                                                                 double                               const& Ci,
                                                                                                 double                               const& IntEps)
  {
    const auto EvolFactors = EvolutionFactorsMassive(TmdObj, Alphas, PerturbativeOrder, Ci, IntEps);
    return [=] (double const& b, double const& muf, double const& zetaf) -> double{ return EvolFactors(b, muf, zetaf)[1]; };
  }

  //_____________________________________________________________________________
  std::function<double(double const&, double const&, double const&)> GluonEvolutionFactorMassive(std::map<int, TmdObjects>            const& TmdObj,
                                                                                                 std::function<double(double const&)> const& Alphas,
                                                                                                 int                                  const& PerturbativeOrder,
                                                                                                 double                               const& Ci,
                                                                                                 double                               const& IntEps)
  {
    const auto EvolFactors = EvolutionFactorsMassive(TmdObj, Alphas, PerturbativeOrder, Ci, IntEps);
    return [=] (double const& b, double const& muf, double const& zetaf) -> double{ return EvolFactors(b, muf, zetaf)[0]; };
  }

  //_____________________________________________________________________________
  std::function<double(double const&, double const&)> CollinsSoperKernelMassive(std::map<int, TmdObjects>            const& TmdObj,
                                                                                std::function<double(double const&)> const& Alphas,
                                                                                int                                  const& PerturbativeOrder,
                                                                                double                               const& Ci,
                                                                                double                               const& IntEps)
  {
    // Get massless Collins-Soper kernel
    const std::function<double(double const&, double const&)> CSKernel = CollinsSoperKernel(TmdObj, Alphas, PerturbativeOrder, Ci, IntEps);

    // Mass effects start at NNLL
    if (std::abs(PerturbativeOrder) < NNLL)
      return CSKernel;

    // Retrieve heavy-quark masses from "TmdObj"
    std::vector<double> masses;
    for (auto const& obj : TmdObj)
      if (obj.second.Threshold > 0)
        masses.push_back(obj.second.Threshold);

    // Construct function that returns the massive Collins-Soper kernel
    const auto CSKernelMassive = [=] (double const& b, double const& muf) -> double
    {
      // Define lower scale
      const double mu0  = Ci * 2 * exp(- emc) / b;
      const double coup = Alphas(mu0) / FourPi;

      // Compute the mass correction (see "EvolutionFactorsMassive")
      double DK = 0;
      for (auto const& m : masses)
        {
          const double L = 2 * ( log(m * b / 2) + emc );
          DK += pow(coup, 2) * ( KCS10m(m * b) + TR * ( mu0 > m ? - 224. / 27 : 8 * L * L / 3 + 80 * L / 9 + 224. / 27 ) );
          if (mu0 <= m && muf > m)
            DK -= pow(Alphas(m) / FourPi, 2) * 224 * TR / 27;
          else if (mu0 > m && muf <= m)
            DK += pow(Alphas(m) / FourPi, 2) * 224 * TR / 27;
        }

      return CSKernel(b, muf) + CF * DK;
    };

    return CSKernelMassive;
  }

  //_____________________________________________________________________________
  std::function<double(double const&)> HardFactor(std::string                          const& Process,
                                                  std::map<int, TmdObjects>            const& TmdObj,
                                                  std::function<double(double const&)> const& Alphas,
                                                  int                                  const& PerturbativeOrder,
                                                  double                               const& Cf)
  {
    // Retrieve thresholds from "TmdObj"
    std::vector<double> thrs;
    for(auto const& obj : TmdObj)
      {
        const int    nf  = obj.first;
        const double thr = obj.second.Threshold;
        if ((int) thrs.size() < nf)
          thrs.resize(nf);
        thrs[nf-1] = thr;
      }

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = thrs.size();
    for (auto const& v : thrs)
      if (v <= 0)
        nfi++;

    // Compute log and its powers
    const double lQ  = log(Cf);
    const double lQ2 = lQ * lQ;
    const double lQ3 = lQ * lQ2;
    const double lQ4 = lQ * lQ3;
    const double lQ5 = lQ * lQ4;
    const double lQ6 = lQ * lQ5;

    // Select coefficients according to the process
    std::map<int, double> b0;
    std::map<int, double> b1;
    std::map<int, double> gK0;
    std::map<int, double> gK1;
    std::map<int, double> gK2;
    std::map<int, double> gF0;
    std::map<int, double> gF1;
    std::map<int, double> gF2;
    std::map<int, double> H1;
    std::map<int, double> H2;
    std::map<int, double> H3;
    if (Process == "DY" || Process == "SIDIS")
      for (int nf = nfi; nf <= nff; nf++)
        {
          b0.insert({nf, TmdObj.at(nf).Beta.at(0)});
          b1.insert({nf, TmdObj.at(nf).Beta.at(1)});
          gK0.insert({nf, CF * TmdObj.at(nf).GammaK.at(0)});
          gK1.insert({nf, CF * TmdObj.at(nf).GammaK.at(1)});
          gK2.insert({nf, CF * TmdObj.at(nf).GammaK.at(2)});
          gF0.insert({nf, TmdObj.at(nf).GammaFq.at(0)});
          gF1.insert({nf, TmdObj.at(nf).GammaFq.at(1)});
          gF2.insert({nf, TmdObj.at(nf).GammaFq.at(2)});
          H1.insert({nf, TmdObj.at(nf).HardFactors.at(Process).at(1)});
          H2.insert({nf, TmdObj.at(nf).HardFactors.at(Process).at(2)});
          H3.insert({nf, TmdObj.at(nf).HardFactors.at(Process).at(3)});
        }
    else if (Process == "ggH")
      for (int nf = nfi; nf <= nff; nf++)
        {
          b0.insert({nf, TmdObj.at(nf).Beta.at(0)});
          b1.insert({nf, TmdObj.at(nf).Beta.at(1)});
          gK0.insert({nf, CA * TmdObj.at(nf).GammaK.at(0)});
          gK1.insert({nf, CA * TmdObj.at(nf).GammaK.at(1)});
          gK2.insert({nf, CA * TmdObj.at(nf).GammaK.at(2)});
          gF0.insert({nf, TmdObj.at(nf).GammaFg.at(0)});
          gF1.insert({nf, TmdObj.at(nf).GammaFg.at(1)});
          gF2.insert({nf, TmdObj.at(nf).GammaFg.at(2)});
          H1.insert({nf, TmdObj.at(nf).HardFactors.at(Process).at(1)});
          H2.insert({nf, TmdObj.at(nf).HardFactors.at(Process).at(2)});
          H3.insert({nf, TmdObj.at(nf).HardFactors.at(Process).at(3)});
        }
    else
      throw std::runtime_error(error("HardFactor", "Process not available."));

    // Construct function that returns the hard function
    const auto HardFactor = [=] (double const& Q) -> double
    {
      // The strong coupling
      const double coup = Alphas(Q) / FourPi;

      // Number of active flavours
      const int nf = NF(Q, thrs);

      // Compute hard function
      double H = 1;
      if (PerturbativeOrder > 1 || PerturbativeOrder < 0)
        H += coup * ( H1.at(nf)
                      - 2 * gF0.at(nf) * lQ - gK0.at(nf) * lQ2 );
      if (PerturbativeOrder > 2 || PerturbativeOrder < -1)
        H += pow(coup, 2) * ( H2.at(nf)
                              + ( - 2 * H1.at(nf) * gF0.at(nf) - 2 * gF1.at(nf) ) * lQ
                              + ( - gK0.at(nf) * H1.at(nf) + 2 * b0.at(nf) * gF0.at(nf) + 2 * pow(gF0.at(nf), 2) - gK1.at(nf) ) * lQ2
                              + ( 4 * b0.at(nf) * gK0.at(nf) / 3 + 2 * gF0.at(nf) * gK0.at(nf) ) * lQ3
                              + pow(gK0.at(nf), 2) / 2 * lQ4 );
      if (PerturbativeOrder > 3 || PerturbativeOrder < -2)
        H += pow(coup, 3) * ( H3.at(nf)
                              + ( - 2 * gF0.at(nf) * H2.at(nf) - 2 * gF1.at(nf) * H1.at(nf) - 2 * gF2.at(nf) ) * lQ
                              + ( 2 * b0.at(nf) * gF0.at(nf) * H1.at(nf) + 2 * pow(gF0.at(nf), 2) * H1.at(nf)
                                  + 4 * gF0.at(nf) * gF1.at(nf) - gK0.at(nf) * H2.at(nf) + 2 * b1.at(nf) * gF0.at(nf)
                                  + 4 * b0.at(nf) * gF1.at(nf) - H1.at(nf) * gK1.at(nf) - gK2.at(nf) ) * lQ2
                              + ( 2 * gF0.at(nf) * gK0.at(nf) * H1.at(nf) + 2 * gF0.at(nf) * gK1.at(nf)
                                  + 2 * gK0.at(nf) * gF1.at(nf) + 4 * b0.at(nf) * gK0.at(nf) * H1.at(nf) / 3
                                  - 4 * b0.at(nf) * pow(gF0.at(nf), 2) - 8 * pow(b0.at(nf), 2) * gF0.at(nf) / 3
                                  - 4 * pow(gF0.at(nf), 3) / 3 + 4 * b1.at(nf) * gK0.at(nf) / 3 + 8 * b0.at(nf) * gK1.at(nf) ) * lQ3
                              + ( pow(gK0.at(nf), 2) * H1.at(nf) / 2 + gK0.at(nf) * gK1.at(nf)
                                  - 14 * b0.at(nf) * gF0.at(nf) * gK0.at(nf) / 3 - 2 * pow(gF0.at(nf), 2) * gK0.at(nf)
                                  - 2 * pow(b0.at(nf), 2) * gK0.at(nf) ) * lQ4
                              + ( 4 * b0.at(nf) * pow(gK0.at(nf), 2) / 3 - gF0.at(nf) * pow(gK0.at(nf), 2) ) * lQ5
                              - pow(gK0.at(nf), 3) / 6 * lQ6 );

      // Return hard factor
      return H;
    };

    return HardFactor;
  }

  //_____________________________________________________________________________
  Set<Operator> IncludeTMCsToTmdPdfs(double const& M, double const& b, Set<Operator> const& C)
  {
    // Get objects from input set of operators
    const std::map<int, Operator> CObj = C.GetObjects();

    // Get grid
    const Grid& g = CObj.begin()->second.GetGrid();

    // Get vector of subgrids
    const std::vector<SubGrid>& sg = g.GetSubGrids();

    // Get integration accuracy
    const double IntEps = CObj.begin()->second.GetIntegrationAccuracy();

    // Allocate contained for TMC corrected set of operators
    std::map<int, std::vector<matrix<double>>> tmcops;
    for (const auto& [key, value] : CObj)
      tmcops.emplace(key, std::vector<matrix<double>>(sg.size()));

    // Run over subgrids
    for (int ig = 0; ig < (int) sg.size(); ig++)
      {
        // Get current grid
        const std::vector<double>& csg = sg[ig].GetGrid();

        // Size of current grid
        const int nx = sg[ig].nx();

        // Run over nodes of current subgrid and ompute TMC operator
        // on all nodes.
        std::vector<matrix<double>> D((size_t) nx);
        for (int alpha = 0; alpha < nx; alpha++)
          D[alpha] = Operator{g, TMCoperator{M, b, csg[alpha]}, IntEps}.GetOperator()[ig];

        // Run over objects of the input set
        for (auto const& O : CObj)
          {
            // Get operator of current object
            const matrix<double> C = O.second.GetOperator()[ig];

            // Allocate product matrix
            matrix<double> CD{(size_t) nx, (size_t) nx};

            // Perform multiplication
            for (int alpha = 0; alpha < nx; alpha++)
              for (int gamma = alpha; gamma < nx; gamma++)
                for (int beta = gamma; beta < nx; beta++)
                  CD(alpha, beta) = C(0, gamma - alpha) * D[alpha](0, beta - gamma);

            // Store result
            tmcops[O.first][ig] = CD;
          }
      }

    // Finally rearrange and construct set of operators
    std::map<int, Operator> OpMap;
    for (const auto& [key, value] : tmcops)
      OpMap.emplace(key, Operator{g, value});

    // Construct and return set of TMC corrected operators
    return Set<Operator> {C.GetMap(), OpMap};
  }
}
