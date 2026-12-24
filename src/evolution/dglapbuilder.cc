//
// APFEL++ 2017
//
// Author: Valerio Bertone: valerio.bertone@cern.ch
//

#include "apfel/dglapbuilder.h"
#include "apfel/timer.h"
#include "apfel/constants.h"
#include "apfel/tools.h"
#include "apfel/messages.h"
#include "apfel/splittingfunctionsunp_sl.h"
#include "apfel/splittingfunctionsunp_tl.h"
#include "apfel/splittingfunctionspol_sl.h"
#include "apfel/splittingfunctionspol_tl.h"
#include "apfel/splittingfunctionstrans_sl.h"
#include "apfel/splittingfunctionstrans_tl.h"
#include "apfel/splittingfunctionsunp_sl_krk.h"
#include "apfel/splittingfunctionsunp_sl_phys.h"
#include "apfel/matchingconditions_sl.h"
#include "apfel/matchingconditions_sl_ome.h"
#include "apfel/matchingconditions_tl.h"
#include "apfel/factorisationschemekernels.h"
#include "apfel/evolutionbasisqcd.h"
#include "apfel/physicalbasisqcd.h"
#include "apfel/matchingbasisqcd.h"
#include "apfel/betaqcd.h"

namespace apfel
{
  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCD(Grid                const& g,
                                                        std::vector<double> const& Masses,
                                                        std::vector<double> const& Thresholds,
                                                        bool                const& OpEvol,
                                                        double              const& IntEps,
                                                        bool                const& n3lo)
  {
    if (!n3lo)
      warning("InitializeDglapObjectsQCD", "N3LO corrections will not be initialised.");
    report("Initializing DglapObjects for space-like QCD unpolarised evolution... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // Compute logs of muth2 / m2 needed for the matching
    // conditions. Push a zero at last to extend the vector but that
    // entry will never be effectively used in the evolution.
    std::vector<double> LogKth;
    for (int im = 0; im < (int) Thresholds.size(); im++)
      if (Thresholds[im] < eps12 || Masses[im] < eps12)
        LogKth.push_back(0);
      else
        LogKth.push_back(2 * log( Thresholds[im] / Masses[im] ));
    LogKth.push_back(0);

    // Allocate needed operators (matching conditions and splitting
    // functions). By now the code is fast enough to precompute
    // everything at all available perturbative orders and the current
    // perturbative order is accounted for only when the actual
    // splitting functions and matching conditions (lambda) functions
    // are defined.
    // ===============================================================
    // LO matching conditions
    std::map<int, Operator> MatchLO;
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};
    MatchLO.insert({MatchingBasisQCD::M0,  Id});
    MatchLO.insert({MatchingBasisQCD::M1,  Zero});
    MatchLO.insert({MatchingBasisQCD::M2,  Zero});
    MatchLO.insert({MatchingBasisQCD::M3,  Zero});
    MatchLO.insert({MatchingBasisQCD::M4,  Zero});
    MatchLO.insert({MatchingBasisQCD::M5,  Zero});
    MatchLO.insert({MatchingBasisQCD::M6,  Zero});
    MatchLO.insert({MatchingBasisQCD::M7,  Zero});
    MatchLO.insert({MatchingBasisQCD::M8,  Zero});
    MatchLO.insert({MatchingBasisQCD::M9,  Zero});
    MatchLO.insert({MatchingBasisQCD::M10, Zero});
    MatchLO.insert({MatchingBasisQCD::M11, Zero});
    MatchLO.insert({MatchingBasisQCD::M12, Zero});

    // ===============================================================
    // LO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapLO;
    const Operator O0ns{g, P0ns{}, IntEps};
    const Operator O0gq{g, P0gq{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O0qg{g, P0qg{nf}, IntEps};
        const Operator O0gg{g, P0gg{nf}, IntEps};
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O0ns});
        OM.insert({EvolutionBasisQCD::PNSM, O0ns});
        OM.insert({EvolutionBasisQCD::PNSV, O0ns});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O0ns});
        OM.insert({EvolutionBasisQCD::PQG,                O0qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O0gq});
        OM.insert({EvolutionBasisQCD::PGG,                O0gg});
        OpMapLO.insert({nf, OM});
      }

    // ===============================================================
    // NLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNLO;
    const Operator AS1HgL {g, AS1Hg_L{},  IntEps};
    const Operator AS1ggHL{g, AS1ggH_L{}, IntEps};
    const Operator AS1gH0 {g, AS1gH_0{},  IntEps};
    const Operator AS1gHL {g, AS1gH_L{},  IntEps};
    const Operator AS1HH0 {g, AS1HH_0{},  IntEps};
    const Operator AS1HHL {g, AS1HH_L{},  IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg  =          LogKth[nf] * AS1HgL;
        const Operator AS1ggH =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH  = AS1gH0 + LogKth[nf] * AS1gHL;
        const Operator AS1HH  = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS1ggH});
        OM.insert({MatchingBasisQCD::M2,  AS1gH});
        OM.insert({MatchingBasisQCD::M3,  AS1gH});
        OM.insert({MatchingBasisQCD::M4,  AS1Hg});
        OM.insert({MatchingBasisQCD::M5,  AS1HH});
        OM.insert({MatchingBasisQCD::M6,  AS1HH});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  AS1Hg});
        OM.insert({MatchingBasisQCD::M9,  AS1HH});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNLO.insert({nf, OM});
      }

    // Argument X = AS1HH of the inverse in the heavy-initiated elements
    // of the forward matching, A_HH = 1 / ( 1 - as * X ) and A_gH = as *
    // AS1gH * A_HH. It is labelled with perturbative order -1.
    std::map<int, std::map<int, Operator>> MatchNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1HH = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  Zero});
        OM.insert({MatchingBasisQCD::M2,  AS1HH});
        OM.insert({MatchingBasisQCD::M3,  AS1HH});
        OM.insert({MatchingBasisQCD::M4,  Zero});
        OM.insert({MatchingBasisQCD::M5,  AS1HH});
        OM.insert({MatchingBasisQCD::M6,  AS1HH});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  Zero});
        OM.insert({MatchingBasisQCD::M9,  AS1HH});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O1nsp{g, P1nsp{nf}, IntEps};
        const Operator O1nsm{g, P1nsm{nf}, IntEps};
        const Operator O1ps {g, P1ps{nf},  IntEps};
        const Operator O1qg {g, P1qg{nf},  IntEps};
        const Operator O1gq {g, P1gq{nf},  IntEps};
        const Operator O1gg {g, P1gg{nf},  IntEps};
        const Operator O1qq = O1nsp + O1ps;
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O1nsp});
        OM.insert({EvolutionBasisQCD::PNSM, O1nsm});
        OM.insert({EvolutionBasisQCD::PNSV, O1nsm});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O1qq});
        OM.insert({EvolutionBasisQCD::PQG,                O1qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O1gq});
        OM.insert({EvolutionBasisQCD::PGG,                O1gg});
        OpMapNLO.insert({nf, OM});
      }

    // ===============================================================
    // NNLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNNLO;
    const Operator APS2Hq0  {g, APS2Hq_0{},   IntEps};
    const Operator APS2HqL  {g, APS2Hq_L{},   IntEps};
    const Operator APS2HqL2 {g, APS2Hq_L2{},  IntEps};
    const Operator ANS2qqH0 {g, ANS2qqH_0{},  IntEps};
    const Operator ANS2qqHL {g, ANS2qqH_L{},  IntEps};
    const Operator ANS2qqHL2{g, ANS2qqH_L2{}, IntEps};
    const Operator AS2Hg0   {g, AS2Hg_0{},    IntEps};
    const Operator AS2HgL   {g, AS2Hg_L{},    IntEps};
    const Operator AS2HgL2  {g, AS2Hg_L2{},   IntEps};
    const Operator AS2gqH0  {g, AS2gqH_0{},   IntEps};
    const Operator AS2gqHL  {g, AS2gqH_L{},   IntEps};
    const Operator AS2gqHL2 {g, AS2gqH_L2{},  IntEps};
    const Operator AS2ggH0  {g, AS2ggH_0{},   IntEps};
    const Operator AS2ggHL  {g, AS2ggH_L{},   IntEps};
    const Operator AS2ggHL2 {g, AS2ggH_L2{},  IntEps};
    const Operator AS2qqH0  = ANS2qqH0  + APS2Hq0;
    const Operator AS2qqHL  = ANS2qqHL  + APS2HqL;
    const Operator AS2qqHL2 = ANS2qqHL2 + APS2HqL2;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const double lnk  = LogKth[nf];
        const double lnk2 = lnk * lnk;
        const Operator ANS2qqH = ANS2qqH0 + lnk * ANS2qqHL + lnk2 * ANS2qqHL2;
        const Operator AS2Hg   = AS2Hg0   + lnk * AS2HgL   + lnk2 * AS2HgL2;
        const Operator AS2gqH  = AS2gqH0  + lnk * AS2gqHL  + lnk2 * AS2gqHL2;
        const Operator AS2ggH  = AS2ggH0  + lnk * AS2ggHL  + lnk2 * AS2ggHL2;
        const Operator AS2qqH  = AS2qqH0  + lnk * AS2qqHL  + lnk2 * AS2qqHL2;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS2ggH});
        OM.insert({MatchingBasisQCD::M2,  nf * AS2gqH});
        OM.insert({MatchingBasisQCD::M3,  (-1) * AS2gqH});
        OM.insert({MatchingBasisQCD::M4,  AS2Hg});
        OM.insert({MatchingBasisQCD::M5,  nf * AS2qqH});
        OM.insert({MatchingBasisQCD::M6,  (-1) * AS2qqH});
        OM.insert({MatchingBasisQCD::M7,  ANS2qqH});
        OM.insert({MatchingBasisQCD::M8,  AS2Hg});
        OM.insert({MatchingBasisQCD::M9,  nf * AS2qqH});
        OM.insert({MatchingBasisQCD::M10, ANS2qqH});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNNLO.insert({nf, OM});
      }

    // Auxiliary NNLO contributions to be used for backward
    // matching. They are essentially the square of the NLO matching
    // matrix, subtracted of the NNLO terms of A_HH and A_gH. They are
    // labelled with perturbative order -2.
    std::map<int, std::map<int, Operator>> MatchNNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg   =          LogKth[nf] * AS1HgL;
        const Operator AS1ggH  =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH   = AS1gH0 + LogKth[nf] * AS1gHL;
        const Operator AS1HH   = AS1HH0 + LogKth[nf] * AS1HHL;
        const Operator AS1Hg2  = AS1Hg  * AS1ggH + AS1HH * AS1Hg;
        const Operator AS1ggH2 = AS1ggH * AS1ggH + AS1gH * AS1Hg;
        const Operator AS1gH2  = AS1ggH * AS1gH  + AS1gH * AS1HH;
        const Operator AS1HH2  = AS1Hg  * AS1gH  + AS1HH * AS1HH;
        const Operator AS2gH   = AS1gH  * AS1HH;
        const Operator AS2HH   = AS1HH  * AS1HH;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS1ggH2});
        OM.insert({MatchingBasisQCD::M2,  AS1gH2 - AS2gH});
        OM.insert({MatchingBasisQCD::M3,  AS1gH2 - AS2gH});
        OM.insert({MatchingBasisQCD::M4,  AS1Hg2});
        OM.insert({MatchingBasisQCD::M5,  AS1HH2 - AS2HH});
        OM.insert({MatchingBasisQCD::M6,  AS1HH2 - AS2HH});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  AS1Hg2});
        OM.insert({MatchingBasisQCD::M9,  AS1HH2 - AS2HH});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NNLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O2nsp{g, P2nsp{nf}, IntEps};
        const Operator O2nsm{g, P2nsm{nf}, IntEps};
        const Operator O2nss{g, P2nss{nf}, IntEps};
        const Operator O2ps {g, P2ps{nf},  IntEps};
        const Operator O2qg {g, P2qg{nf},  IntEps};
        const Operator O2gq {g, P2gq{nf},  IntEps};
        const Operator O2gg {g, P2gg{nf},  IntEps};
        const Operator O2qq  = O2nsp + O2ps;
        const Operator O2nsv = O2nsm + O2nss;
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O2nsp});
        OM.insert({EvolutionBasisQCD::PNSM, O2nsm});
        OM.insert({EvolutionBasisQCD::PNSV, O2nsv});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O2qq});
        OM.insert({EvolutionBasisQCD::PQG,                O2qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O2gq});
        OM.insert({EvolutionBasisQCD::PGG,                O2gg});
        OpMapNNLO.insert({nf, OM});
      }

    // ===============================================================
    // NNNLO corrections (upon request)
    std::map<int, std::map<int, Operator>> MatchNNNLO;
    std::map<int, std::map<int, Operator>> MatchNNNLOb;
    std::map<int, std::map<int, Operator>> OpMapNNNLO;
    if (n3lo)
      {
        // ===============================================================
        // NNNLO matching conditions
        for (int nf = nfi; nf <= nff; nf++)
          {
            Operator APS3Hq  {g, APS3Hq_0{nf},      IntEps};
            Operator APS3Hqs {g, APS3Hqs_0_ome{nf}, IntEps};
            Operator ANS3qqH {g, ANS3qqH_0{nf},     IntEps};
            Operator ANS3qqHm{g, ANS3qqHm_0{nf},    IntEps};
            Operator AS3Hg   {g, AS3Hg_0{nf},       IntEps};
            Operator AS3gqH  {g, AS3gqH_0{nf},      IntEps};
            Operator AS3ggH  {g, AS3ggH_0{nf},      IntEps};
            Operator AS3qgQ  {g, AS3qgQ_0{nf},      IntEps};
            Operator APS3qqQ {g, APS3qqQ_0{nf},     IntEps};

            // Logarithmic terms (only present if threshold and mass differ)
            if (LogKth[nf] != 0)
              {
                const double lnk  = LogKth[nf];
                const double lnk2 = lnk * lnk;
                const double lnk3 = lnk * lnk2;
                APS3Hq   += lnk * Operator{g, APS3Hq_L_ome{nf}, IntEps} + lnk2 * Operator{g, APS3Hq_L2_ome{nf}, IntEps} + lnk3 * Operator{g, APS3Hq_L3_ome{nf}, IntEps};
                APS3Hqs  += lnk * Operator{g, APS3Hqs_L_ome{nf}, IntEps};
                ANS3qqH  += lnk * Operator{g, ANS3qqH_L_ome{nf}, IntEps} + lnk2 * Operator{g, ANS3qqH_L2_ome{nf}, IntEps} + lnk3 * Operator{g, ANS3qqH_L3_ome{nf}, IntEps};
                ANS3qqHm += lnk * Operator{g, ANS3qqHm_L_ome{nf}, IntEps} + lnk2 * Operator{g, ANS3qqHm_L2_ome{nf}, IntEps} + lnk3 * Operator{g, ANS3qqHm_L3_ome{nf}, IntEps};
                AS3Hg    += lnk * Operator{g, AS3Hg_L_ome{nf}, IntEps} + lnk2 * Operator{g, AS3Hg_L2_ome{nf}, IntEps} + lnk3 * Operator{g, AS3Hg_L3_ome{nf}, IntEps};
                AS3gqH   += lnk * Operator{g, AS3gqH_L_ome{nf}, IntEps} + lnk2 * Operator{g, AS3gqH_L2_ome{nf}, IntEps} + lnk3 * Operator{g, AS3gqH_L3_ome{nf}, IntEps};
                AS3ggH   += lnk * Operator{g, AS3ggH_L_ome{nf}, IntEps} + lnk2 * Operator{g, AS3ggH_L2_ome{nf}, IntEps} + lnk3 * Operator{g, AS3ggH_L3_ome{nf}, IntEps};
                AS3qgQ   += lnk * Operator{g, AS3qgQ_L_ome{nf}, IntEps} + lnk2 * Operator{g, AS3qgQ_L2_ome{nf}, IntEps} + lnk3 * Operator{g, AS3qgQ_L3_ome{nf}, IntEps};
                APS3qqQ  += lnk * Operator{g, APS3qqQ_L_ome{nf}, IntEps} + lnk2 * Operator{g, APS3qqQ_L2_ome{nf}, IntEps} + lnk3 * Operator{g, APS3qqQ_L3_ome{nf}, IntEps};
              }
            const Operator AS3qqH = ANS3qqH + APS3Hq;
            std::map<int, Operator> OM;
            OM.insert({MatchingBasisQCD::M0,  Zero});
            OM.insert({MatchingBasisQCD::M1,  AS3ggH});
            OM.insert({MatchingBasisQCD::M2,  nf * AS3gqH});
            OM.insert({MatchingBasisQCD::M3,  (-1) * AS3gqH});
            OM.insert({MatchingBasisQCD::M4,  AS3Hg + AS3qgQ});
            OM.insert({MatchingBasisQCD::M5,  nf * ( AS3qqH + APS3qqQ)});
            OM.insert({MatchingBasisQCD::M6,  (-1) * ( AS3qqH + APS3qqQ )});
            OM.insert({MatchingBasisQCD::M7,  ANS3qqH});
            OM.insert({MatchingBasisQCD::M8,  AS3Hg - AS3qgQ / nf});
            OM.insert({MatchingBasisQCD::M9,  ( nf * AS3qqH - APS3qqQ )});
            OM.insert({MatchingBasisQCD::M10, ANS3qqHm});
            OM.insert({MatchingBasisQCD::M11, APS3Hqs});
            OM.insert({MatchingBasisQCD::M12, Zero});
            MatchNNNLO.insert({nf, OM});
          }

        // Auxiliary NNNLO contributions to be used for backward
        // matching. They are labelled with perturbative order -3.
        for (int nf = nfi; nf <= nff; nf++)
          {
            const double lnk  = LogKth[nf];
            const double lnk2 = lnk * lnk;
            const Operator AS1Hg   =          lnk * AS1HgL;
            const Operator AS1ggH  =          lnk * AS1ggHL;
            const Operator AS1gH   = AS1gH0 + lnk * AS1gHL;
            const Operator AS1HH   = AS1HH0 + lnk * AS1HHL;
            const Operator AS2Hg   = AS2Hg0  + lnk * AS2HgL  + lnk2 * AS2HgL2;
            const Operator AS2ggH  = AS2ggH0 + lnk * AS2ggHL + lnk2 * AS2ggHL2;
            const Operator AS2gqH  = AS2gqH0 + lnk * AS2gqHL + lnk2 * AS2gqHL2;
            const Operator APS2Hq  = APS2Hq0 + lnk * APS2HqL + lnk2 * APS2HqL2;
            const Operator AS2gH   = AS1gH * AS1HH;
            const Operator AS2HH   = AS1HH * AS1HH;
            const Operator AS1Hg2  = AS1Hg  * AS1ggH + AS1HH * AS1Hg;
            const Operator AS1ggH2 = AS1ggH * AS1ggH + AS1gH * AS1Hg;
            const Operator AS1gH2  = AS1ggH * AS1gH  + AS1gH * AS1HH;
            const Operator AS1HH2  = AS1Hg  * AS1gH  + AS1HH * AS1HH;
            const Operator AS12Hg  = AS1Hg  * AS2ggH + AS1HH * AS2Hg;
            const Operator AS12ggH = AS1ggH * AS2ggH + AS1gH * AS2Hg;
            const Operator AS12gH  = AS1ggH * AS2gH  + AS1gH * AS2HH;
            const Operator AS12HH  = AS1Hg  * AS2gH  + AS1HH * AS2HH;
            const Operator AS12gq  = AS1ggH * AS2gqH + AS1gH * APS2Hq;
            const Operator AS12Hq  = AS1Hg  * AS2gqH + AS1HH * APS2Hq;
            const Operator AS21Hg  = AS2Hg  * AS1ggH + AS2HH * AS1Hg;
            const Operator AS21ggH = AS2ggH * AS1ggH + AS2gH * AS1Hg;
            const Operator AS21gH  = AS2ggH * AS1gH  + AS2gH * AS1HH;
            const Operator AS21HH  = AS2Hg  * AS1gH  + AS2HH * AS1HH;
            const Operator AS1Hg3  = AS1Hg  * AS1ggH2 + AS1HH * AS1Hg2;
            const Operator AS1ggH3 = AS1ggH * AS1ggH2 + AS1gH * AS1Hg2;
            const Operator AS1gH3  = AS1ggH * AS1gH2  + AS1gH * AS1HH2;
            const Operator AS1HH3  = AS1Hg  * AS1gH2  + AS1HH * AS1HH2;
            const Operator AS3gH   = AS1gH * AS2HH;
            const Operator AS3HH   = AS1HH * AS2HH;
            std::map<int, Operator> OM;
            OM.insert({MatchingBasisQCD::M0,  Zero});
            OM.insert({MatchingBasisQCD::M1,  AS12ggH + AS21ggH - AS1ggH3});
            OM.insert({MatchingBasisQCD::M2,  AS12gH  + AS21gH  - AS1gH3 - AS3gH + nf * AS12gq});
            OM.insert({MatchingBasisQCD::M3,  AS12gH  + AS21gH  - AS1gH3 - AS3gH - AS12gq});
            OM.insert({MatchingBasisQCD::M4,  AS12Hg  + AS21Hg  - AS1Hg3});
            OM.insert({MatchingBasisQCD::M5,  AS12HH  + AS21HH  - AS1HH3 - AS3HH + nf * AS12Hq});
            OM.insert({MatchingBasisQCD::M6,  AS12HH  + AS21HH  - AS1HH3 - AS3HH - AS12Hq});
            OM.insert({MatchingBasisQCD::M7,  Zero});
            OM.insert({MatchingBasisQCD::M8,  AS12Hg  + AS21Hg  - AS1Hg3});
            OM.insert({MatchingBasisQCD::M9,  AS12HH  + AS21HH  - AS1HH3 - AS3HH + nf * AS12Hq});
            OM.insert({MatchingBasisQCD::M10, Zero});
            OM.insert({MatchingBasisQCD::M11, Zero});
            OM.insert({MatchingBasisQCD::M12, Zero});
            MatchNNNLOb.insert({nf, OM});
          }

        // ===============================================================
        // NNNLO splitting function operators
        for (int nf = nfi; nf <= nff; nf++)
          {
            const Operator O3nsp{g, P3nsp{nf}, IntEps};
            const Operator O3nsm{g, P3nsm{nf}, IntEps};
            const Operator O3nss{g, P3nss{nf}, IntEps};
            const Operator O3ps {g, pP3ps{nf}, IntEps};
            const Operator O3qg {g, pP3qg{nf}, IntEps};
            const Operator O3gq {g, pP3gq{nf}, IntEps};
            const Operator O3gg {g, pP3gg{nf}, IntEps};
            const Operator O3qq  = O3nsp + O3ps;
            const Operator O3nsv = O3nsm + O3nss;
            std::map<int, Operator> OM;
            OM.insert({EvolutionBasisQCD::PNSP, O3nsp});
            OM.insert({EvolutionBasisQCD::PNSM, O3nsm});
            OM.insert({EvolutionBasisQCD::PNSV, O3nsv});
            OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O3qq});
            OM.insert({EvolutionBasisQCD::PQG,                O3qg});
            OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O3gq});
            OM.insert({EvolutionBasisQCD::PGG,                O3gg});
            OpMapNNNLO.insert({nf, OM});
          }
      }
    else
      {
        for (int nf = nfi; nf <= nff; nf++)
          {
            MatchNNNLO.insert({nf, std::map<int, Operator> {{MatchingBasisQCD::M0, Zero}, {MatchingBasisQCD::M1, Zero}, {MatchingBasisQCD::M2, Zero},
                {MatchingBasisQCD::M3, Zero}, {MatchingBasisQCD::M4, Zero}, {MatchingBasisQCD::M5, Zero},
                {MatchingBasisQCD::M6, Zero}, {MatchingBasisQCD::M7, Zero}, {MatchingBasisQCD::M8, Zero},
                {MatchingBasisQCD::M9, Zero}, {MatchingBasisQCD::M10, Zero}, {MatchingBasisQCD::M11, Zero},
                {MatchingBasisQCD::M12, Zero}
              }});
            MatchNNNLOb.insert({nf, std::map<int, Operator> {{MatchingBasisQCD::M0, Zero}, {MatchingBasisQCD::M1, Zero}, {MatchingBasisQCD::M2, Zero},
                {MatchingBasisQCD::M3, Zero}, {MatchingBasisQCD::M4, Zero}, {MatchingBasisQCD::M5, Zero},
                {MatchingBasisQCD::M6, Zero}, {MatchingBasisQCD::M7, Zero}, {MatchingBasisQCD::M8, Zero},
                {MatchingBasisQCD::M9, Zero}, {MatchingBasisQCD::M10, Zero}, {MatchingBasisQCD::M11, Zero},
                {MatchingBasisQCD::M12, Zero}
              }});
            OpMapNNNLO.insert({nf, std::map<int, Operator> {{EvolutionBasisQCD::PNSP, Zero}, {EvolutionBasisQCD::PNSM, Zero}, {EvolutionBasisQCD::PNSV, Zero},
                {EvolutionBasisQCD::PQQ,  Zero}, {EvolutionBasisQCD::PQG,  Zero}, {EvolutionBasisQCD::PGQ,  Zero},
                {EvolutionBasisQCD::PGG,  Zero}
              }});
          }
      }

    // Define object of the structure containing the DglapObjects
    std::map<int, DglapObjects> DglapObj;

    // Allocate convolution maps for evolution and matching, and set
    // of operators.
    for (int nf = nfi; nf <= nff; nf++)
      {
        DglapObjects obj;
        obj.Threshold = (nf > 0 ? Thresholds[nf - 1] : 0);
        if (OpEvol)
          {
            std::map<int, Operator> MapUnity;
            for (auto const& coord : Gkj)
              MapUnity.insert({coord.second, (coord.first.first == coord.first.second ? Id : Zero)});
            obj.UnitySet = Set<Operator> {EvolutionOperatorBasisQCD{nf}, MapUnity};
            obj.SplittingFunctions.insert({ 0, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 3, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapNNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({-1, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 3, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNNNLO.at(nf)}});
            obj.MatchingConditions.insert({-3, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNNNLOb.at(nf)}});
          }
        else
          {
            obj.SplittingFunctions.insert({ 0, Set<Operator>{EvolutionBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{EvolutionBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{EvolutionBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 3, Set<Operator>{EvolutionBasisQCD{nf}, OpMapNNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{MatchingBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{MatchingBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({-1, Set<Operator>{MatchingBasisQCD{nf}, MatchNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{MatchingBasisQCD{nf}, MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{MatchingBasisQCD{nf}, MatchNNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 3, Set<Operator>{MatchingBasisQCD{nf}, MatchNNNLO.at(nf)}});
            obj.MatchingConditions.insert({-3, Set<Operator>{MatchingBasisQCD{nf}, MatchNNNLOb.at(nf)}});
          }
        DglapObj.insert({nf, obj});
      }
    t.stop();

    return DglapObj;
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCD(Grid                const& g,
                                                        std::vector<double> const& Thresholds,
                                                        bool                const& OpEvol,
                                                        double              const& IntEps,
                                                        bool                const& n3lo)
  {
    return InitializeDglapObjectsQCD(g, Thresholds, Thresholds, OpEvol, IntEps, n3lo);
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDOme(Grid                const& g,
                                                           std::vector<double> const& Masses,
                                                           std::vector<double> const& Thresholds,
                                                           bool                const& OpEvol,
                                                           double              const& IntEps)
  {
    report("Initializing DglapObjects for space-like QCD unpolarised evolution... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // Compute logs of muth2 / m2 needed for the matching
    // conditions. Push a zero at last to extend the vector but that
    // entry will never be effectively used in the evolution.
    std::vector<double> LogKth;
    for (int im = 0; im < (int) Thresholds.size(); im++)
      if (Thresholds[im] < eps12 || Masses[im] < eps12)
        LogKth.push_back(0);
      else
        LogKth.push_back(2 * log( Thresholds[im] / Masses[im] ));
    LogKth.push_back(0);

    // Allocate needed operators (matching conditions and splitting
    // functions). By now the code is fast enough to precompute
    // everything at all available perturbative orders and the current
    // perturbative order is accounted for only when the actual
    // splitting functions and matching conditions (lambda) functions
    // are defined.
    // ===============================================================
    // LO matching conditions
    std::map<int, Operator> MatchLO;
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};
    MatchLO.insert({MatchingBasisQCD::M0,  Id});
    MatchLO.insert({MatchingBasisQCD::M1,  Zero});
    MatchLO.insert({MatchingBasisQCD::M2,  Zero});
    MatchLO.insert({MatchingBasisQCD::M3,  Zero});
    MatchLO.insert({MatchingBasisQCD::M4,  Zero});
    MatchLO.insert({MatchingBasisQCD::M5,  Zero});
    MatchLO.insert({MatchingBasisQCD::M6,  Zero});
    MatchLO.insert({MatchingBasisQCD::M7,  Zero});
    MatchLO.insert({MatchingBasisQCD::M8,  Zero});
    MatchLO.insert({MatchingBasisQCD::M9,  Zero});
    MatchLO.insert({MatchingBasisQCD::M10, Zero});
    MatchLO.insert({MatchingBasisQCD::M11, Zero});
    MatchLO.insert({MatchingBasisQCD::M12, Zero});

    // ===============================================================
    // LO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapLO;
    const Operator O0ns{g, P0ns{}, IntEps};
    const Operator O0gq{g, P0gq{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O0qg{g, P0qg{nf}, IntEps};
        const Operator O0gg{g, P0gg{nf}, IntEps};
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O0ns});
        OM.insert({EvolutionBasisQCD::PNSM, O0ns});
        OM.insert({EvolutionBasisQCD::PNSV, O0ns});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O0ns});
        OM.insert({EvolutionBasisQCD::PQG,                O0qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O0gq});
        OM.insert({EvolutionBasisQCD::PGG,                O0gg});
        OpMapLO.insert({nf, OM});
      }

    // ===============================================================
    // NLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNLO;
    const Operator AS1HgL {g, AS1Hg_L_ome{},  IntEps};
    const Operator AS1ggHL{g, AS1ggH_L_ome{}, IntEps};
    const Operator AS1gH0 {g, AS1gH_0{},      IntEps};
    const Operator AS1gHL {g, AS1gH_L{},      IntEps};
    const Operator AS1HH0 {g, AS1HH_0{},      IntEps};
    const Operator AS1HHL {g, AS1HH_L{},      IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg  =          LogKth[nf] * AS1HgL;
        const Operator AS1ggH =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH  = AS1gH0 + LogKth[nf] * AS1gHL;
        const Operator AS1HH  = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS1ggH});
        OM.insert({MatchingBasisQCD::M2,  AS1gH});
        OM.insert({MatchingBasisQCD::M3,  AS1gH});
        OM.insert({MatchingBasisQCD::M4,  AS1Hg});
        OM.insert({MatchingBasisQCD::M5,  AS1HH});
        OM.insert({MatchingBasisQCD::M6,  AS1HH});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  AS1Hg});
        OM.insert({MatchingBasisQCD::M9,  AS1HH});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNLO.insert({nf, OM});
      }

    // Argument X = AS1HH of the inverse in the heavy-initiated elements
    // of the forward matching, A_HH = 1 / ( 1 - as * X ) and A_gH = as *
    // AS1gH * A_HH. It is labelled with perturbative order -1.
    std::map<int, std::map<int, Operator>> MatchNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1HH = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  Zero});
        OM.insert({MatchingBasisQCD::M2,  AS1HH});
        OM.insert({MatchingBasisQCD::M3,  AS1HH});
        OM.insert({MatchingBasisQCD::M4,  Zero});
        OM.insert({MatchingBasisQCD::M5,  AS1HH});
        OM.insert({MatchingBasisQCD::M6,  AS1HH});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  Zero});
        OM.insert({MatchingBasisQCD::M9,  AS1HH});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O1nsp{g, P1nsp{nf}, IntEps};
        const Operator O1nsm{g, P1nsm{nf}, IntEps};
        const Operator O1ps {g, P1ps{nf},  IntEps};
        const Operator O1qg {g, P1qg{nf},  IntEps};
        const Operator O1gq {g, P1gq{nf},  IntEps};
        const Operator O1gg {g, P1gg{nf},  IntEps};
        const Operator O1qq = O1nsp + O1ps;
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O1nsp});
        OM.insert({EvolutionBasisQCD::PNSM, O1nsm});
        OM.insert({EvolutionBasisQCD::PNSV, O1nsm});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O1qq});
        OM.insert({EvolutionBasisQCD::PQG,                O1qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O1gq});
        OM.insert({EvolutionBasisQCD::PGG,                O1gg});
        OpMapNLO.insert({nf, OM});
      }

    // ===============================================================
    // NNLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNNLO;
    const Operator APS2Hq0  {g, APS2Hq_0_ome{},   IntEps};
    const Operator APS2HqL  {g, APS2Hq_L_ome{},   IntEps};
    const Operator APS2HqL2 {g, APS2Hq_L2_ome{},  IntEps};
    const Operator ANS2qqH0 {g, ANS2qqH_0_ome{},  IntEps};
    const Operator ANS2qqHL {g, ANS2qqH_L_ome{},  IntEps};
    const Operator ANS2qqHL2{g, ANS2qqH_L2_ome{}, IntEps};
    const Operator AS2Hg0   {g, AS2Hg_0_ome{},    IntEps};
    const Operator AS2HgL   {g, AS2Hg_L_ome{},    IntEps};
    const Operator AS2HgL2  {g, AS2Hg_L2_ome{},   IntEps};
    const Operator AS2gqH0  {g, AS2gqH_0_ome{},   IntEps};
    const Operator AS2gqHL  {g, AS2gqH_L_ome{},   IntEps};
    const Operator AS2gqHL2 {g, AS2gqH_L2_ome{},  IntEps};
    const Operator AS2ggH0  {g, AS2ggH_0_ome{},   IntEps};
    const Operator AS2ggHL  {g, AS2ggH_L_ome{},   IntEps};
    const Operator AS2ggHL2 {g, AS2ggH_L2_ome{},  IntEps};
    const Operator AS2qqH0  = ANS2qqH0  + APS2Hq0;
    const Operator AS2qqHL  = ANS2qqHL  + APS2HqL;
    const Operator AS2qqHL2 = ANS2qqHL2 + APS2HqL2;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const double lnk  = LogKth[nf];
        const double lnk2 = lnk * lnk;
        const Operator ANS2qqH = ANS2qqH0 + lnk * ANS2qqHL + lnk2 * ANS2qqHL2;
        const Operator AS2Hg   = AS2Hg0   + lnk * AS2HgL   + lnk2 * AS2HgL2;
        const Operator AS2gqH  = AS2gqH0  + lnk * AS2gqHL  + lnk2 * AS2gqHL2;
        const Operator AS2ggH  = AS2ggH0  + lnk * AS2ggHL  + lnk2 * AS2ggHL2;
        const Operator AS2qqH  = AS2qqH0  + lnk * AS2qqHL  + lnk2 * AS2qqHL2;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS2ggH});
        OM.insert({MatchingBasisQCD::M2,  nf * AS2gqH});
        OM.insert({MatchingBasisQCD::M3,  (-1) * AS2gqH});
        OM.insert({MatchingBasisQCD::M4,  AS2Hg});
        OM.insert({MatchingBasisQCD::M5,  nf * AS2qqH});
        OM.insert({MatchingBasisQCD::M6,  (-1) * AS2qqH});
        OM.insert({MatchingBasisQCD::M7,  ANS2qqH});
        OM.insert({MatchingBasisQCD::M8,  AS2Hg});
        OM.insert({MatchingBasisQCD::M9,  nf * AS2qqH});
        OM.insert({MatchingBasisQCD::M10, ANS2qqH});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNNLO.insert({nf, OM});
      }

    // Auxiliary NNLO contributions to be used for backward
    // matching. They are essentially the square of the NLO matching
    // matrix, subtracted of the NNLO terms of A_HH and A_gH. They are
    // labelled with perturbative order -2.
    std::map<int, std::map<int, Operator>> MatchNNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg   =          LogKth[nf] * AS1HgL;
        const Operator AS1ggH  =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH   = AS1gH0 + LogKth[nf] * AS1gHL;
        const Operator AS1HH   = AS1HH0 + LogKth[nf] * AS1HHL;
        const Operator AS1Hg2  = AS1Hg  * AS1ggH + AS1HH * AS1Hg;
        const Operator AS1ggH2 = AS1ggH * AS1ggH + AS1gH * AS1Hg;
        const Operator AS1gH2  = AS1ggH * AS1gH  + AS1gH * AS1HH;
        const Operator AS1HH2  = AS1Hg  * AS1gH  + AS1HH * AS1HH;
        const Operator AS2gH   = AS1gH  * AS1HH;
        const Operator AS2HH   = AS1HH  * AS1HH;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS1ggH2});
        OM.insert({MatchingBasisQCD::M2,  AS1gH2 - AS2gH});
        OM.insert({MatchingBasisQCD::M3,  AS1gH2 - AS2gH});
        OM.insert({MatchingBasisQCD::M4,  AS1Hg2});
        OM.insert({MatchingBasisQCD::M5,  AS1HH2 - AS2HH});
        OM.insert({MatchingBasisQCD::M6,  AS1HH2 - AS2HH});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  AS1Hg2});
        OM.insert({MatchingBasisQCD::M9,  AS1HH2 - AS2HH});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NNLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O2nsp{g, P2nsp{nf}, IntEps};
        const Operator O2nsm{g, P2nsm{nf}, IntEps};
        const Operator O2nss{g, P2nss{nf}, IntEps};
        const Operator O2ps {g, P2ps{nf},  IntEps};
        const Operator O2qg {g, P2qg{nf},  IntEps};
        const Operator O2gq {g, P2gq{nf},  IntEps};
        const Operator O2gg {g, P2gg{nf},  IntEps};
        const Operator O2qq  = O2nsp + O2ps;
        const Operator O2nsv = O2nsm + O2nss;
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O2nsp});
        OM.insert({EvolutionBasisQCD::PNSM, O2nsm});
        OM.insert({EvolutionBasisQCD::PNSV, O2nsv});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O2qq});
        OM.insert({EvolutionBasisQCD::PQG,                O2qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O2gq});
        OM.insert({EvolutionBasisQCD::PGG,                O2gg});
        OpMapNNLO.insert({nf, OM});
      }

    // ===============================================================
    // NNNLO corrections
    // ===============================================================
    // NNNLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNNNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        Operator APS3Hq  {g, APS3Hq_0_ome{nf},   IntEps};
        Operator APS3Hqs {g, APS3Hqs_0_ome{nf},  IntEps};
        Operator ANS3qqH {g, ANS3qqH_0_ome{nf},  IntEps};
        Operator ANS3qqHm{g, ANS3qqHm_0_ome{nf}, IntEps};
        Operator AS3Hg   {g, AS3Hg_0_ome{nf},    IntEps};
        Operator AS3gqH  {g, AS3gqH_0_ome{nf},   IntEps};
        Operator AS3ggH  {g, AS3ggH_0_ome{nf},   IntEps};
        Operator AS3qgQ  {g, AS3qgQ_0_ome{nf},   IntEps};
        Operator APS3qqQ {g, APS3qqQ_0_ome{nf},  IntEps};

        // Logarithmic terms (only present if threshold and mass differ)
        if (LogKth[nf] != 0)
          {
            const double lnk  = LogKth[nf];
            const double lnk2 = lnk * lnk;
            const double lnk3 = lnk * lnk2;
            APS3Hq   += lnk * Operator{g, APS3Hq_L_ome{nf}, IntEps} + lnk2 * Operator{g, APS3Hq_L2_ome{nf}, IntEps} + lnk3 * Operator{g, APS3Hq_L3_ome{nf}, IntEps};
            APS3Hqs  += lnk * Operator{g, APS3Hqs_L_ome{nf}, IntEps};
            ANS3qqH  += lnk * Operator{g, ANS3qqH_L_ome{nf}, IntEps} + lnk2 * Operator{g, ANS3qqH_L2_ome{nf}, IntEps} + lnk3 * Operator{g, ANS3qqH_L3_ome{nf}, IntEps};
            ANS3qqHm += lnk * Operator{g, ANS3qqHm_L_ome{nf}, IntEps} + lnk2 * Operator{g, ANS3qqHm_L2_ome{nf}, IntEps} + lnk3 * Operator{g, ANS3qqHm_L3_ome{nf}, IntEps};
            AS3Hg    += lnk * Operator{g, AS3Hg_L_ome{nf}, IntEps} + lnk2 * Operator{g, AS3Hg_L2_ome{nf}, IntEps} + lnk3 * Operator{g, AS3Hg_L3_ome{nf}, IntEps};
            AS3gqH   += lnk * Operator{g, AS3gqH_L_ome{nf}, IntEps} + lnk2 * Operator{g, AS3gqH_L2_ome{nf}, IntEps} + lnk3 * Operator{g, AS3gqH_L3_ome{nf}, IntEps};
            AS3ggH   += lnk * Operator{g, AS3ggH_L_ome{nf}, IntEps} + lnk2 * Operator{g, AS3ggH_L2_ome{nf}, IntEps} + lnk3 * Operator{g, AS3ggH_L3_ome{nf}, IntEps};
            AS3qgQ   += lnk * Operator{g, AS3qgQ_L_ome{nf}, IntEps} + lnk2 * Operator{g, AS3qgQ_L2_ome{nf}, IntEps} + lnk3 * Operator{g, AS3qgQ_L3_ome{nf}, IntEps};
            APS3qqQ  += lnk * Operator{g, APS3qqQ_L_ome{nf}, IntEps} + lnk2 * Operator{g, APS3qqQ_L2_ome{nf}, IntEps} + lnk3 * Operator{g, APS3qqQ_L3_ome{nf}, IntEps};
          }
        const Operator AS3qqH = ANS3qqH + APS3Hq;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS3ggH});
        OM.insert({MatchingBasisQCD::M2,  nf * AS3gqH});
        OM.insert({MatchingBasisQCD::M3,  (-1) * AS3gqH});
        OM.insert({MatchingBasisQCD::M4,  AS3Hg + AS3qgQ});
        OM.insert({MatchingBasisQCD::M5,  nf * ( AS3qqH + APS3qqQ)});
        OM.insert({MatchingBasisQCD::M6,  (-1) * ( AS3qqH + APS3qqQ )});
        OM.insert({MatchingBasisQCD::M7,  ANS3qqH});
        OM.insert({MatchingBasisQCD::M8,  AS3Hg - AS3qgQ / nf});
        OM.insert({MatchingBasisQCD::M9,  ( nf * AS3qqH - APS3qqQ )});
        OM.insert({MatchingBasisQCD::M10, ANS3qqHm});
        OM.insert({MatchingBasisQCD::M11, APS3Hqs});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNNNLO.insert({nf, OM});
      }

    // Auxiliary NNNLO contributions to be used for backward
    // matching. They are labelled with perturbative order -3.
    std::map<int, std::map<int, Operator>> MatchNNNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const double lnk  = LogKth[nf];
        const double lnk2 = lnk * lnk;
        const Operator AS1Hg   =          lnk * AS1HgL;
        const Operator AS1ggH  =          lnk * AS1ggHL;
        const Operator AS1gH   = AS1gH0 + lnk * AS1gHL;
        const Operator AS1HH   = AS1HH0 + lnk * AS1HHL;
        const Operator AS2Hg   = AS2Hg0  + lnk * AS2HgL  + lnk2 * AS2HgL2;
        const Operator AS2ggH  = AS2ggH0 + lnk * AS2ggHL + lnk2 * AS2ggHL2;
        const Operator AS2gqH  = AS2gqH0 + lnk * AS2gqHL + lnk2 * AS2gqHL2;
        const Operator APS2Hq  = APS2Hq0 + lnk * APS2HqL + lnk2 * APS2HqL2;
        const Operator AS2gH   = AS1gH * AS1HH;
        const Operator AS2HH   = AS1HH * AS1HH;
        const Operator AS1Hg2  = AS1Hg  * AS1ggH + AS1HH * AS1Hg;
        const Operator AS1ggH2 = AS1ggH * AS1ggH + AS1gH * AS1Hg;
        const Operator AS1gH2  = AS1ggH * AS1gH  + AS1gH * AS1HH;
        const Operator AS1HH2  = AS1Hg  * AS1gH  + AS1HH * AS1HH;
        const Operator AS12Hg  = AS1Hg  * AS2ggH + AS1HH * AS2Hg;
        const Operator AS12ggH = AS1ggH * AS2ggH + AS1gH * AS2Hg;
        const Operator AS12gH  = AS1ggH * AS2gH  + AS1gH * AS2HH;
        const Operator AS12HH  = AS1Hg  * AS2gH  + AS1HH * AS2HH;
        const Operator AS12gq  = AS1ggH * AS2gqH + AS1gH * APS2Hq;
        const Operator AS12Hq  = AS1Hg  * AS2gqH + AS1HH * APS2Hq;
        const Operator AS21Hg  = AS2Hg  * AS1ggH + AS2HH * AS1Hg;
        const Operator AS21ggH = AS2ggH * AS1ggH + AS2gH * AS1Hg;
        const Operator AS21gH  = AS2ggH * AS1gH  + AS2gH * AS1HH;
        const Operator AS21HH  = AS2Hg  * AS1gH  + AS2HH * AS1HH;
        const Operator AS1Hg3  = AS1Hg  * AS1ggH2 + AS1HH * AS1Hg2;
        const Operator AS1ggH3 = AS1ggH * AS1ggH2 + AS1gH * AS1Hg2;
        const Operator AS1gH3  = AS1ggH * AS1gH2  + AS1gH * AS1HH2;
        const Operator AS1HH3  = AS1Hg  * AS1gH2  + AS1HH * AS1HH2;
        const Operator AS3gH   = AS1gH * AS2HH;
        const Operator AS3HH   = AS1HH * AS2HH;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS12ggH + AS21ggH - AS1ggH3});
        OM.insert({MatchingBasisQCD::M2,  AS12gH  + AS21gH  - AS1gH3 - AS3gH + nf * AS12gq});
        OM.insert({MatchingBasisQCD::M3,  AS12gH  + AS21gH  - AS1gH3 - AS3gH - AS12gq});
        OM.insert({MatchingBasisQCD::M4,  AS12Hg  + AS21Hg  - AS1Hg3});
        OM.insert({MatchingBasisQCD::M5,  AS12HH  + AS21HH  - AS1HH3 - AS3HH + nf * AS12Hq});
        OM.insert({MatchingBasisQCD::M6,  AS12HH  + AS21HH  - AS1HH3 - AS3HH - AS12Hq});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  AS12Hg  + AS21Hg  - AS1Hg3});
        OM.insert({MatchingBasisQCD::M9,  AS12HH  + AS21HH  - AS1HH3 - AS3HH + nf * AS12Hq});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNNNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NNNLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNNNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        //const Operator O3nsp{g, aP3nsp{nf}, IntEps};
        //const Operator O3nsm{g, aP3nsm{nf}, IntEps};
        //const Operator O3nss{g, aP3nss{nf}, IntEps};
        const Operator O3nsp{g, P3nsp{nf}, IntEps};
        const Operator O3nsm{g, P3nsm{nf}, IntEps};
        const Operator O3nss{g, P3nss{nf}, IntEps};
        const Operator O3ps {g, pP3ps{nf}, IntEps};
        const Operator O3qg {g, pP3qg{nf}, IntEps};
        const Operator O3gq {g, pP3gq{nf}, IntEps};
        const Operator O3gg {g, pP3gg{nf}, IntEps};
        const Operator O3qq  = O3nsp + O3ps;
        const Operator O3nsv = O3nsm + O3nss;
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O3nsp});
        OM.insert({EvolutionBasisQCD::PNSM, O3nsm});
        OM.insert({EvolutionBasisQCD::PNSV, O3nsv});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O3qq});
        OM.insert({EvolutionBasisQCD::PQG,                O3qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O3gq});
        OM.insert({EvolutionBasisQCD::PGG,                O3gg});
        OpMapNNNLO.insert({nf, OM});
      }

    // Define object of the structure containing the DglapObjects
    std::map<int, DglapObjects> DglapObj;

    // Allocate convolution maps for evolution and matching, and set
    // of operators.
    for (int nf = nfi; nf <= nff; nf++)
      {
        DglapObjects obj;
        obj.Threshold = (nf > 0 ? Thresholds[nf - 1] : 0);
        if (OpEvol)
          {
            std::map<int, Operator> MapUnity;
            for (auto const& coord : Gkj)
              MapUnity.insert({coord.second, (coord.first.first == coord.first.second ? Id : Zero)});
            obj.UnitySet = Set<Operator> {EvolutionOperatorBasisQCD{nf}, MapUnity};
            obj.SplittingFunctions.insert({ 0, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 3, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapNNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{MatchingOperatorBasisQCD{nf},  MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{MatchingOperatorBasisQCD{nf},  MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({-1, Set<Operator>{MatchingOperatorBasisQCD{nf},  MatchNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{MatchingOperatorBasisQCD{nf},  MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{MatchingOperatorBasisQCD{nf},  MatchNNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 3, Set<Operator>{MatchingOperatorBasisQCD{nf},  MatchNNNLO.at(nf)}});
            obj.MatchingConditions.insert({-3, Set<Operator>{MatchingOperatorBasisQCD{nf},  MatchNNNLOb.at(nf)}});
          }
        else
          {
            obj.SplittingFunctions.insert({ 0, Set<Operator>{EvolutionBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{EvolutionBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{EvolutionBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 3, Set<Operator>{EvolutionBasisQCD{nf}, OpMapNNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{MatchingBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{MatchingBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({-1, Set<Operator>{MatchingBasisQCD{nf}, MatchNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{MatchingBasisQCD{nf}, MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{MatchingBasisQCD{nf}, MatchNNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 3, Set<Operator>{MatchingBasisQCD{nf}, MatchNNNLO.at(nf)}});
            obj.MatchingConditions.insert({-3, Set<Operator>{MatchingBasisQCD{nf}, MatchNNNLOb.at(nf)}});
          }
        DglapObj.insert({nf, obj});
      }
    t.stop();

    return DglapObj;
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDOme(Grid                const& g,
                                                           std::vector<double> const& Thresholds,
                                                           bool                const& OpEvol,
                                                           double              const& IntEps)
  {
    return InitializeDglapObjectsQCDOme(g, Thresholds, Thresholds, OpEvol, IntEps);
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDPhys(Grid                const& g,
                                                            std::vector<double> const& Masses,
                                                            std::vector<double> const& Thresholds,
                                                            bool                const& OpEvol,
                                                            double              const& IntEps,
                                                            bool                const& n3lo)
  {
    if (!n3lo)
      warning("InitializeDglapObjectsQCD", "N3LO corrections will not be initialised.");
    report("Initializing DglapObjects for space-like QCD unpolarised evolution (using the physical basis)... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // Compute logs of muth2 / m2 needed for the matching
    // conditions. Push a zero at last to extend the vector but that
    // entry will never be effectively used in the evolution.
    std::vector<double> LogKth;
    for (int im = 0; im < (int) Thresholds.size(); im++)
      if (Thresholds[im] < eps12 || Masses[im] < eps12)
        LogKth.push_back(0);
      else
        LogKth.push_back(2 * log( Thresholds[im] / Masses[im] ));
    LogKth.push_back(0);

    // Allocate needed operators (matching conditions and splitting
    // functions). By now the code is fast enough to precompute
    // everything at all available perturbative orders and the current
    // perturbative order is accounted for only when the actual
    // splitting functions and matching conditions (lambda) functions
    // are defined.
    // ===============================================================
    // LO matching conditions
    std::map<int, Operator> MatchLO;
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};
    MatchLO.insert({PhysicalMatchingBasisQCD::ONE,   Id});
    MatchLO.insert({PhysicalMatchingBasisQCD::KGG,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KGL,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KGH,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLL,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KHG,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KHL,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KHH,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLLm,  Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLH,   Zero});

    // ===============================================================
    // LO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapLO;
    const Operator O0ns{g, P0ns{}, IntEps};
    const Operator O0gq{g, P0gq{}, IntEps};
    const Operator O0qg{g, P0qg{1}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O0gg{g, P0gg{nf}, IntEps};
        std::map<int, Operator> OM;
        OM.insert({PhysicalBasisQCD::PNV, O0ns});
        OM.insert({PhysicalBasisQCD::PPV, Zero});
        OM.insert({PhysicalBasisQCD::PNS, O0ns});
        OM.insert({PhysicalBasisQCD::PPS, Zero});
        OM.insert({PhysicalBasisQCD::PQG, O0qg});
        OM.insert({PhysicalBasisQCD::PGQ, O0gq});
        OM.insert({PhysicalBasisQCD::PGG, O0gg});
        OpMapLO.insert({nf, OM});
      }

    // ===============================================================
    // NLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNLO;
    const Operator AS1HgL {g, AS1Hg_L{},  IntEps};
    const Operator AS1ggHL{g, AS1ggH_L{}, IntEps};
    const Operator AS1gH0 {g, AS1gH_0{},  IntEps};
    const Operator AS1gHL {g, AS1gH_L{},  IntEps};
    const Operator AS1HH0 {g, AS1HH_0{},  IntEps};
    const Operator AS1HHL {g, AS1HH_L{},  IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg  =          LogKth[nf] * AS1HgL;
        const Operator AS1ggH =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH  = AS1gH0 + LogKth[nf] * AS1gHL;
        const Operator AS1HH  = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGG,   AS1ggH});
        OM.insert({PhysicalMatchingBasisQCD::KGL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGH,   AS1gH});
        OM.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHG,   AS1Hg});
        OM.insert({PhysicalMatchingBasisQCD::KHL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHH,   AS1HH});
        OM.insert({PhysicalMatchingBasisQCD::KLLm,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLH,   Zero});
        MatchNLO.insert({nf, OM});
      }

    // Argument X = AS1HH of the inverse in the heavy-initiated elements
    // of the forward matching, A_HH = 1 / ( 1 - as * X ) and A_gH = as *
    // AS1gH * A_HH. It is labelled with perturbative order -1.
    std::map<int, std::map<int, Operator>> MatchNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1HH = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGH,   AS1HH});
        OM.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHH,   AS1HH});
        OM.insert({PhysicalMatchingBasisQCD::KLLm,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLH,   Zero});
        MatchNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O1nsp{g, P1nsp{nf}, IntEps};
        const Operator O1nsm{g, P1nsm{nf}, IntEps};
        const Operator O1ps {g, P1ps{nf},  IntEps};
        const Operator O1qg {g, P1qg{nf},  IntEps};
        const Operator O1gq {g, P1gq{nf},  IntEps};
        const Operator O1gg {g, P1gg{nf},  IntEps};
        std::map<int, Operator> OM;
        OM.insert({PhysicalBasisQCD::PNV, O1nsm});
        OM.insert({PhysicalBasisQCD::PPV, Zero});
        OM.insert({PhysicalBasisQCD::PNS, O1nsp + O1ps / nf});
        OM.insert({PhysicalBasisQCD::PPS, O1ps / nf});
        OM.insert({PhysicalBasisQCD::PQG, O1qg / nf});
        OM.insert({PhysicalBasisQCD::PGQ, O1gq});
        OM.insert({PhysicalBasisQCD::PGG, O1gg});
        OpMapNLO.insert({nf, OM});
      }

    // ===============================================================
    // NNLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNNLO;
    const Operator APS2Hq0  {g, APS2Hq_0{},   IntEps};
    const Operator APS2HqL  {g, APS2Hq_L{},   IntEps};
    const Operator APS2HqL2 {g, APS2Hq_L2{},  IntEps};
    const Operator ANS2qqH0 {g, ANS2qqH_0{},  IntEps};
    const Operator ANS2qqHL {g, ANS2qqH_L{},  IntEps};
    const Operator ANS2qqHL2{g, ANS2qqH_L2{}, IntEps};
    const Operator AS2Hg0   {g, AS2Hg_0{},    IntEps};
    const Operator AS2HgL   {g, AS2Hg_L{},    IntEps};
    const Operator AS2HgL2  {g, AS2Hg_L2{},   IntEps};
    const Operator AS2gqH0  {g, AS2gqH_0{},   IntEps};
    const Operator AS2gqHL  {g, AS2gqH_L{},   IntEps};
    const Operator AS2gqHL2 {g, AS2gqH_L2{},  IntEps};
    const Operator AS2ggH0  {g, AS2ggH_0{},   IntEps};
    const Operator AS2ggHL  {g, AS2ggH_L{},   IntEps};
    const Operator AS2ggHL2 {g, AS2ggH_L2{},  IntEps};
    const Operator AS2qqH0  = ANS2qqH0  + APS2Hq0;
    const Operator AS2qqHL  = ANS2qqHL  + APS2HqL;
    const Operator AS2qqHL2 = ANS2qqHL2 + APS2HqL2;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const double lnk  = LogKth[nf];
        const double lnk2 = lnk * lnk;
        const Operator ANS2qqH = ANS2qqH0 + lnk * ANS2qqHL + lnk2 * ANS2qqHL2;
        const Operator AS2Hg   = AS2Hg0   + lnk * AS2HgL   + lnk2 * AS2HgL2;
        const Operator AS2gqH  = AS2gqH0  + lnk * AS2gqHL  + lnk2 * AS2gqHL2;
        const Operator AS2ggH  = AS2ggH0  + lnk * AS2ggHL  + lnk2 * AS2ggHL2;
        const Operator AS2qqH  = AS2qqH0  + lnk * AS2qqHL  + lnk2 * AS2qqHL2;
        std::map<int, Operator> OM;
        OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGG,   AS2ggH});
        OM.insert({PhysicalMatchingBasisQCD::KGL,   AS2gqH});
        OM.insert({PhysicalMatchingBasisQCD::KGH,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLL,   ANS2qqH});
        OM.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHG,   AS2Hg});
        OM.insert({PhysicalMatchingBasisQCD::KHL,   AS2qqH - ANS2qqH});
        OM.insert({PhysicalMatchingBasisQCD::KHH,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLm,  ANS2qqH});
        OM.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLH,   Zero});
        MatchNNLO.insert({nf, OM});
      }

    // Auxiliary NNLO contributions to be used for backward
    // matching. They are essentially the square of the NLO matching
    // matrix, subtracted of the NNLO terms of A_HH and A_gH. They are
    // labelled with perturbative order -2.
    std::map<int, std::map<int, Operator>> MatchNNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg   =          LogKth[nf] * AS1HgL;
        const Operator AS1ggH  =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH   = AS1gH0 + LogKth[nf] * AS1gHL;
        const Operator AS1HH   = AS1HH0 + LogKth[nf] * AS1HHL;
        const Operator AS1Hg2  = AS1Hg  * AS1ggH + AS1HH * AS1Hg;
        const Operator AS1ggH2 = AS1ggH * AS1ggH + AS1gH * AS1Hg;
        const Operator AS1gH2  = AS1ggH * AS1gH  + AS1gH * AS1HH;
        const Operator AS1HH2  = AS1Hg  * AS1gH  + AS1HH * AS1HH;
        const Operator AS2gH   = AS1gH  * AS1HH;
        const Operator AS2HH   = AS1HH  * AS1HH;
        std::map<int, Operator> OM;
        OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGG,   AS1ggH2});
        OM.insert({PhysicalMatchingBasisQCD::KGL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGH,   AS1gH2 - AS2gH});
        OM.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHG,   AS1Hg2});
        OM.insert({PhysicalMatchingBasisQCD::KHL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHH,   AS1HH2 - AS2HH});
        OM.insert({PhysicalMatchingBasisQCD::KLLm,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLH,   Zero});
        MatchNNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NNLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O2nsp{g, P2nsp{nf}, IntEps};
        const Operator O2nsm{g, P2nsm{nf}, IntEps};
        const Operator O2nss{g, P2nss{nf}, IntEps};
        const Operator O2ps {g, P2ps{nf},  IntEps};
        const Operator O2qg {g, P2qg{nf},  IntEps};
        const Operator O2gq {g, P2gq{nf},  IntEps};
        const Operator O2gg {g, P2gg{nf},  IntEps};
        std::map<int, Operator> OM;
        OM.insert({PhysicalBasisQCD::PNV, O2nsm + O2nss / nf});
        OM.insert({PhysicalBasisQCD::PPV, O2nss / nf});
        OM.insert({PhysicalBasisQCD::PNS, O2nsp + O2ps / nf});
        OM.insert({PhysicalBasisQCD::PPS, O2ps / nf});
        OM.insert({PhysicalBasisQCD::PQG, O2qg / nf});
        OM.insert({PhysicalBasisQCD::PGQ, O2gq});
        OM.insert({PhysicalBasisQCD::PGG, O2gg});
        OpMapNNLO.insert({nf, OM});
      }

    // ===============================================================
    // NNNLO corrections (upon request)
    std::map<int, std::map<int, Operator>> MatchNNNLO;
    std::map<int, std::map<int, Operator>> MatchNNNLOb;
    std::map<int, std::map<int, Operator>> OpMapNNNLO;
    if (n3lo)
      {
        // ===============================================================
        // NNNLO matching conditions
        for (int nf = nfi; nf <= nff; nf++)
          {
            Operator APS3Hq  {g, APS3Hq_0{nf},      IntEps};
            Operator APS3Hqs {g, APS3Hqs_0_ome{nf}, IntEps};
            Operator ANS3qqH {g, ANS3qqH_0{nf},     IntEps};
            Operator ANS3qqHm{g, ANS3qqHm_0{nf},    IntEps};
            Operator AS3Hg   {g, AS3Hg_0{nf},       IntEps};
            Operator AS3gqH  {g, AS3gqH_0{nf},      IntEps};
            Operator AS3ggH  {g, AS3ggH_0{nf},      IntEps};
            Operator AS3qgQ  {g, AS3qgQ_0{nf},      IntEps};
            Operator APS3qqQ {g, APS3qqQ_0{nf},     IntEps};

            // Logarithmic terms (only present if threshold and mass differ)
            if (LogKth[nf] != 0)
              {
                const double lnk  = LogKth[nf];
                const double lnk2 = lnk * lnk;
                const double lnk3 = lnk * lnk2;
                APS3Hq   += lnk * Operator{g, APS3Hq_L_ome{nf}, IntEps} + lnk2 * Operator{g, APS3Hq_L2_ome{nf}, IntEps} + lnk3 * Operator{g, APS3Hq_L3_ome{nf}, IntEps};
                APS3Hqs  += lnk * Operator{g, APS3Hqs_L_ome{nf}, IntEps};
                ANS3qqH  += lnk * Operator{g, ANS3qqH_L_ome{nf}, IntEps} + lnk2 * Operator{g, ANS3qqH_L2_ome{nf}, IntEps} + lnk3 * Operator{g, ANS3qqH_L3_ome{nf}, IntEps};
                ANS3qqHm += lnk * Operator{g, ANS3qqHm_L_ome{nf}, IntEps} + lnk2 * Operator{g, ANS3qqHm_L2_ome{nf}, IntEps} + lnk3 * Operator{g, ANS3qqHm_L3_ome{nf}, IntEps};
                AS3Hg    += lnk * Operator{g, AS3Hg_L_ome{nf}, IntEps} + lnk2 * Operator{g, AS3Hg_L2_ome{nf}, IntEps} + lnk3 * Operator{g, AS3Hg_L3_ome{nf}, IntEps};
                AS3gqH   += lnk * Operator{g, AS3gqH_L_ome{nf}, IntEps} + lnk2 * Operator{g, AS3gqH_L2_ome{nf}, IntEps} + lnk3 * Operator{g, AS3gqH_L3_ome{nf}, IntEps};
                AS3ggH   += lnk * Operator{g, AS3ggH_L_ome{nf}, IntEps} + lnk2 * Operator{g, AS3ggH_L2_ome{nf}, IntEps} + lnk3 * Operator{g, AS3ggH_L3_ome{nf}, IntEps};
                AS3qgQ   += lnk * Operator{g, AS3qgQ_L_ome{nf}, IntEps} + lnk2 * Operator{g, AS3qgQ_L2_ome{nf}, IntEps} + lnk3 * Operator{g, AS3qgQ_L3_ome{nf}, IntEps};
                APS3qqQ  += lnk * Operator{g, APS3qqQ_L_ome{nf}, IntEps} + lnk2 * Operator{g, APS3qqQ_L2_ome{nf}, IntEps} + lnk3 * Operator{g, APS3qqQ_L3_ome{nf}, IntEps};
              }
            const Operator AS3qqH = ANS3qqH + APS3Hq;
            std::map<int, Operator> OM;
            OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
            OM.insert({PhysicalMatchingBasisQCD::KGG,   AS3ggH});
            OM.insert({PhysicalMatchingBasisQCD::KGL,   AS3gqH});
            OM.insert({PhysicalMatchingBasisQCD::KGH,   Zero});
            OM.insert({PhysicalMatchingBasisQCD::KLG,   AS3qgQ / nf});
            OM.insert({PhysicalMatchingBasisQCD::KLL,   ANS3qqH});
            OM.insert({PhysicalMatchingBasisQCD::KLLP,  APS3qqQ / nf});
            OM.insert({PhysicalMatchingBasisQCD::KHG,   AS3Hg});
            OM.insert({PhysicalMatchingBasisQCD::KHL,   AS3qqH - ANS3qqH});
            OM.insert({PhysicalMatchingBasisQCD::KHH,   Zero});
            OM.insert({PhysicalMatchingBasisQCD::KLLm,  ANS3qqHm});
            OM.insert({PhysicalMatchingBasisQCD::KLLPm, APS3Hqs});
            OM.insert({PhysicalMatchingBasisQCD::KLH,   Zero});
            MatchNNNLO.insert({nf, OM});
          }

        // Auxiliary NNNLO contributions to be used for backward
        // matching. They are labelled with perturbative order -3.
        for (int nf = nfi; nf <= nff; nf++)
          {
            const double lnk  = LogKth[nf];
            const double lnk2 = lnk * lnk;
            const Operator AS1Hg   =          lnk * AS1HgL;
            const Operator AS1ggH  =          lnk * AS1ggHL;
            const Operator AS1gH   = AS1gH0 + lnk * AS1gHL;
            const Operator AS1HH   = AS1HH0 + lnk * AS1HHL;
            const Operator AS2Hg   = AS2Hg0  + lnk * AS2HgL  + lnk2 * AS2HgL2;
            const Operator AS2ggH  = AS2ggH0 + lnk * AS2ggHL + lnk2 * AS2ggHL2;
            const Operator AS2gqH  = AS2gqH0 + lnk * AS2gqHL + lnk2 * AS2gqHL2;
            const Operator APS2Hq  = APS2Hq0 + lnk * APS2HqL + lnk2 * APS2HqL2;
            const Operator AS2gH   = AS1gH * AS1HH;
            const Operator AS2HH   = AS1HH * AS1HH;
            const Operator AS1Hg2  = AS1Hg  * AS1ggH + AS1HH * AS1Hg;
            const Operator AS1ggH2 = AS1ggH * AS1ggH + AS1gH * AS1Hg;
            const Operator AS1gH2  = AS1ggH * AS1gH  + AS1gH * AS1HH;
            const Operator AS1HH2  = AS1Hg  * AS1gH  + AS1HH * AS1HH;
            const Operator AS12Hg  = AS1Hg  * AS2ggH + AS1HH * AS2Hg;
            const Operator AS12ggH = AS1ggH * AS2ggH + AS1gH * AS2Hg;
            const Operator AS12gH  = AS1ggH * AS2gH  + AS1gH * AS2HH;
            const Operator AS12HH  = AS1Hg  * AS2gH  + AS1HH * AS2HH;
            const Operator AS12gq  = AS1ggH * AS2gqH + AS1gH * APS2Hq;
            const Operator AS12Hq  = AS1Hg  * AS2gqH + AS1HH * APS2Hq;
            const Operator AS21Hg  = AS2Hg  * AS1ggH + AS2HH * AS1Hg;
            const Operator AS21ggH = AS2ggH * AS1ggH + AS2gH * AS1Hg;
            const Operator AS21gH  = AS2ggH * AS1gH  + AS2gH * AS1HH;
            const Operator AS21HH  = AS2Hg  * AS1gH  + AS2HH * AS1HH;
            const Operator AS1Hg3  = AS1Hg  * AS1ggH2 + AS1HH * AS1Hg2;
            const Operator AS1ggH3 = AS1ggH * AS1ggH2 + AS1gH * AS1Hg2;
            const Operator AS1gH3  = AS1ggH * AS1gH2  + AS1gH * AS1HH2;
            const Operator AS1HH3  = AS1Hg  * AS1gH2  + AS1HH * AS1HH2;
            const Operator AS3gH   = AS1gH * AS2HH;
            const Operator AS3HH   = AS1HH * AS2HH;
            std::map<int, Operator> OM;
            OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
            OM.insert({PhysicalMatchingBasisQCD::KGG,   AS12ggH + AS21ggH - AS1ggH3});
            OM.insert({PhysicalMatchingBasisQCD::KGL,   AS12gq});
            OM.insert({PhysicalMatchingBasisQCD::KGH,   AS12gH  + AS21gH  - AS1gH3 - AS3gH});
            OM.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
            OM.insert({PhysicalMatchingBasisQCD::KLL,   Zero});
            OM.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
            OM.insert({PhysicalMatchingBasisQCD::KHG,   AS12Hg  + AS21Hg  - AS1Hg3});
            OM.insert({PhysicalMatchingBasisQCD::KHL,   AS12Hq});
            OM.insert({PhysicalMatchingBasisQCD::KHH,   AS12HH  + AS21HH  - AS1HH3 - AS3HH});
            OM.insert({PhysicalMatchingBasisQCD::KLLm,  Zero});
            OM.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
            OM.insert({PhysicalMatchingBasisQCD::KLH,   Zero});
            MatchNNNLOb.insert({nf, OM});
          }

        // ===============================================================
        // NNNLO splitting function operators
        for (int nf = nfi; nf <= nff; nf++)
          {
            const Operator O3nsp{g, P3nsp{nf}, IntEps};
            const Operator O3nsm{g, P3nsm{nf}, IntEps};
            const Operator O3nss{g, P3nss{nf}, IntEps};
            const Operator O3ps {g, pP3ps{nf}, IntEps};
            const Operator O3qg {g, pP3qg{nf}, IntEps};
            const Operator O3gq {g, pP3gq{nf}, IntEps};
            const Operator O3gg {g, pP3gg{nf}, IntEps};
            std::map<int, Operator> OM;
            OM.insert({PhysicalBasisQCD::PNV, O3nsm + O3nss / nf});
            OM.insert({PhysicalBasisQCD::PPV, O3nss / nf});
            OM.insert({PhysicalBasisQCD::PNS, O3nsp + O3ps / nf});
            OM.insert({PhysicalBasisQCD::PPS, O3ps / nf});
            OM.insert({PhysicalBasisQCD::PQG, O3qg / nf});
            OM.insert({PhysicalBasisQCD::PGQ, O3gq});
            OM.insert({PhysicalBasisQCD::PGG, O3gg});
            OpMapNNNLO.insert({nf, OM});
          }
      }
    else
      {
        for (int nf = nfi; nf <= nff; nf++)
          {
            MatchNNNLO.insert({nf, std::map<int, Operator> {{PhysicalMatchingBasisQCD::ONE, Zero}, {PhysicalMatchingBasisQCD::KGG, Zero}, {PhysicalMatchingBasisQCD::KGL, Zero},
                {PhysicalMatchingBasisQCD::KGH, Zero}, {PhysicalMatchingBasisQCD::KLG, Zero}, {PhysicalMatchingBasisQCD::KLL, Zero},
                {PhysicalMatchingBasisQCD::KLLP, Zero}, {PhysicalMatchingBasisQCD::KHG, Zero}, {PhysicalMatchingBasisQCD::KHL, Zero},
                {PhysicalMatchingBasisQCD::KHH, Zero}, {PhysicalMatchingBasisQCD::KLLm, Zero}, {PhysicalMatchingBasisQCD::KLLPm, Zero},
                {PhysicalMatchingBasisQCD::KLH, Zero}
              }});
            MatchNNNLOb.insert({nf, std::map<int, Operator> {{PhysicalMatchingBasisQCD::ONE, Zero}, {PhysicalMatchingBasisQCD::KGG, Zero}, {PhysicalMatchingBasisQCD::KGL, Zero},
                {PhysicalMatchingBasisQCD::KGH, Zero}, {PhysicalMatchingBasisQCD::KLG, Zero}, {PhysicalMatchingBasisQCD::KLL, Zero},
                {PhysicalMatchingBasisQCD::KLLP, Zero}, {PhysicalMatchingBasisQCD::KHG, Zero}, {PhysicalMatchingBasisQCD::KHL, Zero},
                {PhysicalMatchingBasisQCD::KHH, Zero}, {PhysicalMatchingBasisQCD::KLLm, Zero}, {PhysicalMatchingBasisQCD::KLLPm, Zero},
                {PhysicalMatchingBasisQCD::KLH, Zero}
              }});
            OpMapNNNLO.insert({nf, std::map<int, Operator> {{PhysicalBasisQCD::PNV, Zero}, {PhysicalBasisQCD::PPV, Zero}, {PhysicalBasisQCD::PNS, Zero},
                {PhysicalBasisQCD::PPS, Zero}, {PhysicalBasisQCD::PQG, Zero}, {PhysicalBasisQCD::PGQ, Zero},
                {PhysicalBasisQCD::PGG, Zero}
              }});
          }
      }

    // Define object of the structure containing the DglapObjects
    std::map<int, DglapObjects> DglapObj;

    // Allocate convolution maps for evolution and matching, and set
    // of operators.
    for (int nf = nfi; nf <= nff; nf++)
      {
        DglapObjects obj;
        obj.Threshold = (nf > 0 ? Thresholds[nf - 1] : 0);
        if (OpEvol)
          {
            std::map<int, Operator> MapUnity;
            for (auto const& coord : GkjPhys)
              MapUnity.insert({coord.second, (coord.first.first == coord.first.second ? Id : Zero)});
            obj.UnitySet = Set<Operator> {PhysicalOperatorBasisQCD{nf}, MapUnity};
            obj.SplittingFunctions.insert({ 0, Set<Operator>{PhysicalOperatorBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{PhysicalOperatorBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{PhysicalOperatorBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 3, Set<Operator>{PhysicalOperatorBasisQCD{nf}, OpMapNNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({-1, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 3, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNNNLO.at(nf)}});
            obj.MatchingConditions.insert({-3, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNNNLOb.at(nf)}});
          }
        else
          {
            obj.SplittingFunctions.insert({ 0, Set<Operator>{PhysicalBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{PhysicalBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{PhysicalBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 3, Set<Operator>{PhysicalBasisQCD{nf}, OpMapNNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({-1, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 3, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNNNLO.at(nf)}});
            obj.MatchingConditions.insert({-3, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNNNLOb.at(nf)}});
          }
        DglapObj.insert({nf, obj});
      }
    t.stop();

    return DglapObj;
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDPhys(Grid                const& g,
                                                            std::vector<double> const& Thresholds,
                                                            bool                const& OpEvol,
                                                            double              const& IntEps,
                                                            bool                const& n3lo)
  {
    return InitializeDglapObjectsQCDPhys(g, Thresholds, Thresholds, OpEvol, IntEps, n3lo);
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDPhysOme(Grid                const& g,
                                                               std::vector<double> const& Masses,
                                                               std::vector<double> const& Thresholds,
                                                               bool                const& OpEvol,
                                                               double              const& IntEps)
  {
    report("Initializing DglapObjects for space-like QCD unpolarised evolution (using the physical basis)... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // Compute logs of muth2 / m2 needed for the matching
    // conditions. Push a zero at last to extend the vector but that
    // entry will never be effectively used in the evolution.
    std::vector<double> LogKth;
    for (int im = 0; im < (int) Thresholds.size(); im++)
      if (Thresholds[im] < eps12 || Masses[im] < eps12)
        LogKth.push_back(0);
      else
        LogKth.push_back(2 * log( Thresholds[im] / Masses[im] ));
    LogKth.push_back(0);

    // Allocate needed operators (matching conditions and splitting
    // functions). By now the code is fast enough to precompute
    // everything at all available perturbative orders and the current
    // perturbative order is accounted for only when the actual
    // splitting functions and matching conditions (lambda) functions
    // are defined.
    // ===============================================================
    // LO matching conditions
    std::map<int, Operator> MatchLO;
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};
    MatchLO.insert({PhysicalMatchingBasisQCD::ONE,   Id});
    MatchLO.insert({PhysicalMatchingBasisQCD::KGG,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KGL,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KGH,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLL,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KHG,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KHL,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KHH,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLLm,  Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLH,   Zero});

    // ===============================================================
    // LO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapLO;
    const Operator O0ns{g, P0ns{}, IntEps};
    const Operator O0gq{g, P0gq{}, IntEps};
    const Operator O0qg{g, P0qg{1}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O0gg{g, P0gg{nf}, IntEps};
        std::map<int, Operator> OM;
        OM.insert({PhysicalBasisQCD::PNV, O0ns});
        OM.insert({PhysicalBasisQCD::PPV, Zero});
        OM.insert({PhysicalBasisQCD::PNS, O0ns});
        OM.insert({PhysicalBasisQCD::PPS, Zero});
        OM.insert({PhysicalBasisQCD::PQG, O0qg});
        OM.insert({PhysicalBasisQCD::PGQ, O0gq});
        OM.insert({PhysicalBasisQCD::PGG, O0gg});
        OpMapLO.insert({nf, OM});
      }

    // ===============================================================
    // NLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNLO;
    const Operator AS1HgL {g, AS1Hg_L_ome{},  IntEps};
    const Operator AS1ggHL{g, AS1ggH_L_ome{}, IntEps};
    const Operator AS1gH0 {g, AS1gH_0{},      IntEps};
    const Operator AS1gHL {g, AS1gH_L{},      IntEps};
    const Operator AS1HH0 {g, AS1HH_0{},      IntEps};
    const Operator AS1HHL {g, AS1HH_L{},      IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg  =          LogKth[nf] * AS1HgL;
        const Operator AS1ggH =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH  = AS1gH0 + LogKth[nf] * AS1gHL;
        const Operator AS1HH  = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGG,   AS1ggH});
        OM.insert({PhysicalMatchingBasisQCD::KGL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGH,   AS1gH});
        OM.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHG,   AS1Hg});
        OM.insert({PhysicalMatchingBasisQCD::KHL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHH,   AS1HH});
        OM.insert({PhysicalMatchingBasisQCD::KLLm,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLH,   Zero});
        MatchNLO.insert({nf, OM});
      }

    // Argument X = AS1HH of the inverse in the heavy-initiated elements
    // of the forward matching, A_HH = 1 / ( 1 - as * X ) and A_gH = as *
    // AS1gH * A_HH. It is labelled with perturbative order -1.
    std::map<int, std::map<int, Operator>> MatchNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1HH = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGH,   AS1HH});
        OM.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHH,   AS1HH});
        OM.insert({PhysicalMatchingBasisQCD::KLLm,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLH,   Zero});
        MatchNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O1nsp{g, P1nsp{nf}, IntEps};
        const Operator O1nsm{g, P1nsm{nf}, IntEps};
        const Operator O1ps {g, P1ps{nf},  IntEps};
        const Operator O1qg {g, P1qg{nf},  IntEps};
        const Operator O1gq {g, P1gq{nf},  IntEps};
        const Operator O1gg {g, P1gg{nf},  IntEps};
        std::map<int, Operator> OM;
        OM.insert({PhysicalBasisQCD::PNV, O1nsm});
        OM.insert({PhysicalBasisQCD::PPV, Zero});
        OM.insert({PhysicalBasisQCD::PNS, O1nsp + O1ps / nf});
        OM.insert({PhysicalBasisQCD::PPS, O1ps / nf});
        OM.insert({PhysicalBasisQCD::PQG, O1qg / nf});
        OM.insert({PhysicalBasisQCD::PGQ, O1gq});
        OM.insert({PhysicalBasisQCD::PGG, O1gg});
        OpMapNLO.insert({nf, OM});
      }

    // ===============================================================
    // NNLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNNLO;
    const Operator APS2Hq0  {g, APS2Hq_0_ome{},   IntEps};
    const Operator APS2HqL  {g, APS2Hq_L_ome{},   IntEps};
    const Operator APS2HqL2 {g, APS2Hq_L2_ome{},  IntEps};
    const Operator ANS2qqH0 {g, ANS2qqH_0_ome{},  IntEps};
    const Operator ANS2qqHL {g, ANS2qqH_L_ome{},  IntEps};
    const Operator ANS2qqHL2{g, ANS2qqH_L2_ome{}, IntEps};
    const Operator AS2Hg0   {g, AS2Hg_0_ome{},    IntEps};
    const Operator AS2HgL   {g, AS2Hg_L_ome{},    IntEps};
    const Operator AS2HgL2  {g, AS2Hg_L2_ome{},   IntEps};
    const Operator AS2gqH0  {g, AS2gqH_0_ome{},   IntEps};
    const Operator AS2gqHL  {g, AS2gqH_L_ome{},   IntEps};
    const Operator AS2gqHL2 {g, AS2gqH_L2_ome{},  IntEps};
    const Operator AS2ggH0  {g, AS2ggH_0_ome{},   IntEps};
    const Operator AS2ggHL  {g, AS2ggH_L_ome{},   IntEps};
    const Operator AS2ggHL2 {g, AS2ggH_L2_ome{},  IntEps};
    const Operator AS2qqH0  = ANS2qqH0  + APS2Hq0;
    const Operator AS2qqHL  = ANS2qqHL  + APS2HqL;
    const Operator AS2qqHL2 = ANS2qqHL2 + APS2HqL2;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const double lnk  = LogKth[nf];
        const double lnk2 = lnk * lnk;
        const Operator ANS2qqH = ANS2qqH0 + lnk * ANS2qqHL + lnk2 * ANS2qqHL2;
        const Operator AS2Hg   = AS2Hg0   + lnk * AS2HgL   + lnk2 * AS2HgL2;
        const Operator AS2gqH  = AS2gqH0  + lnk * AS2gqHL  + lnk2 * AS2gqHL2;
        const Operator AS2ggH  = AS2ggH0  + lnk * AS2ggHL  + lnk2 * AS2ggHL2;
        const Operator AS2qqH  = AS2qqH0  + lnk * AS2qqHL  + lnk2 * AS2qqHL2;
        std::map<int, Operator> OM;
        OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGG,   AS2ggH});
        OM.insert({PhysicalMatchingBasisQCD::KGL,   AS2gqH});
        OM.insert({PhysicalMatchingBasisQCD::KGH,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLL,   ANS2qqH});
        OM.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHG,   AS2Hg});
        OM.insert({PhysicalMatchingBasisQCD::KHL,   AS2qqH - ANS2qqH});
        OM.insert({PhysicalMatchingBasisQCD::KHH,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLm,  ANS2qqH});
        OM.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLH,   Zero});
        MatchNNLO.insert({nf, OM});
      }

    // Auxiliary NNLO contributions to be used for backward
    // matching. They are essentially the square of the NLO matching
    // matrix, subtracted of the NNLO terms of A_HH and A_gH. They are
    // labelled with perturbative order -2.
    std::map<int, std::map<int, Operator>> MatchNNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg   =          LogKth[nf] * AS1HgL;
        const Operator AS1ggH  =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH   = AS1gH0 + LogKth[nf] * AS1gHL;
        const Operator AS1HH   = AS1HH0 + LogKth[nf] * AS1HHL;
        const Operator AS1Hg2  = AS1Hg  * AS1ggH + AS1HH * AS1Hg;
        const Operator AS1ggH2 = AS1ggH * AS1ggH + AS1gH * AS1Hg;
        const Operator AS1gH2  = AS1ggH * AS1gH  + AS1gH * AS1HH;
        const Operator AS1HH2  = AS1Hg  * AS1gH  + AS1HH * AS1HH;
        const Operator AS2gH   = AS1gH  * AS1HH;
        const Operator AS2HH   = AS1HH  * AS1HH;
        std::map<int, Operator> OM;
        OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGG,   AS1ggH2});
        OM.insert({PhysicalMatchingBasisQCD::KGL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGH,   AS1gH2 - AS2gH});
        OM.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHG,   AS1Hg2});
        OM.insert({PhysicalMatchingBasisQCD::KHL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHH,   AS1HH2 - AS2HH});
        OM.insert({PhysicalMatchingBasisQCD::KLLm,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLH,   Zero});
        MatchNNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NNLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O2nsp{g, P2nsp{nf}, IntEps};
        const Operator O2nsm{g, P2nsm{nf}, IntEps};
        const Operator O2nss{g, P2nss{nf}, IntEps};
        const Operator O2ps {g, P2ps{nf},  IntEps};
        const Operator O2qg {g, P2qg{nf},  IntEps};
        const Operator O2gq {g, P2gq{nf},  IntEps};
        const Operator O2gg {g, P2gg{nf},  IntEps};
        std::map<int, Operator> OM;
        OM.insert({PhysicalBasisQCD::PNV, O2nsm + O2nss / nf});
        OM.insert({PhysicalBasisQCD::PPV, O2nss / nf});
        OM.insert({PhysicalBasisQCD::PNS, O2nsp + O2ps / nf});
        OM.insert({PhysicalBasisQCD::PPS, O2ps / nf});
        OM.insert({PhysicalBasisQCD::PQG, O2qg / nf});
        OM.insert({PhysicalBasisQCD::PGQ, O2gq});
        OM.insert({PhysicalBasisQCD::PGG, O2gg});
        OpMapNNLO.insert({nf, OM});
      }

    // ===============================================================
    // NNNLO corrections
    // ===============================================================
    // NNNLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNNNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        Operator APS3Hq  {g, APS3Hq_0_ome{nf},   IntEps};
        Operator APS3Hqs {g, APS3Hqs_0_ome{nf},  IntEps};
        Operator ANS3qqH {g, ANS3qqH_0_ome{nf},  IntEps};
        Operator ANS3qqHm{g, ANS3qqHm_0_ome{nf}, IntEps};
        Operator AS3Hg   {g, AS3Hg_0_ome{nf},    IntEps};
        Operator AS3gqH  {g, AS3gqH_0_ome{nf},   IntEps};
        Operator AS3ggH  {g, AS3ggH_0_ome{nf},   IntEps};
        Operator AS3qgQ  {g, AS3qgQ_0_ome{nf},   IntEps};
        Operator APS3qqQ {g, APS3qqQ_0_ome{nf},  IntEps};

        // Logarithmic terms (only present if threshold and mass differ)
        if (LogKth[nf] != 0)
          {
            const double lnk  = LogKth[nf];
            const double lnk2 = lnk * lnk;
            const double lnk3 = lnk * lnk2;
            APS3Hq   += lnk * Operator{g, APS3Hq_L_ome{nf}, IntEps} + lnk2 * Operator{g, APS3Hq_L2_ome{nf}, IntEps} + lnk3 * Operator{g, APS3Hq_L3_ome{nf}, IntEps};
            APS3Hqs  += lnk * Operator{g, APS3Hqs_L_ome{nf}, IntEps};
            ANS3qqH  += lnk * Operator{g, ANS3qqH_L_ome{nf}, IntEps} + lnk2 * Operator{g, ANS3qqH_L2_ome{nf}, IntEps} + lnk3 * Operator{g, ANS3qqH_L3_ome{nf}, IntEps};
            ANS3qqHm += lnk * Operator{g, ANS3qqHm_L_ome{nf}, IntEps} + lnk2 * Operator{g, ANS3qqHm_L2_ome{nf}, IntEps} + lnk3 * Operator{g, ANS3qqHm_L3_ome{nf}, IntEps};
            AS3Hg    += lnk * Operator{g, AS3Hg_L_ome{nf}, IntEps} + lnk2 * Operator{g, AS3Hg_L2_ome{nf}, IntEps} + lnk3 * Operator{g, AS3Hg_L3_ome{nf}, IntEps};
            AS3gqH   += lnk * Operator{g, AS3gqH_L_ome{nf}, IntEps} + lnk2 * Operator{g, AS3gqH_L2_ome{nf}, IntEps} + lnk3 * Operator{g, AS3gqH_L3_ome{nf}, IntEps};
            AS3ggH   += lnk * Operator{g, AS3ggH_L_ome{nf}, IntEps} + lnk2 * Operator{g, AS3ggH_L2_ome{nf}, IntEps} + lnk3 * Operator{g, AS3ggH_L3_ome{nf}, IntEps};
            AS3qgQ   += lnk * Operator{g, AS3qgQ_L_ome{nf}, IntEps} + lnk2 * Operator{g, AS3qgQ_L2_ome{nf}, IntEps} + lnk3 * Operator{g, AS3qgQ_L3_ome{nf}, IntEps};
            APS3qqQ  += lnk * Operator{g, APS3qqQ_L_ome{nf}, IntEps} + lnk2 * Operator{g, APS3qqQ_L2_ome{nf}, IntEps} + lnk3 * Operator{g, APS3qqQ_L3_ome{nf}, IntEps};
          }
        const Operator AS3qqH = ANS3qqH + APS3Hq;
        std::map<int, Operator> OM;
        OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGG,   AS3ggH});
        OM.insert({PhysicalMatchingBasisQCD::KGL,   AS3gqH});
        OM.insert({PhysicalMatchingBasisQCD::KGH,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLG,   AS3qgQ / nf});
        OM.insert({PhysicalMatchingBasisQCD::KLL,   ANS3qqH});
        OM.insert({PhysicalMatchingBasisQCD::KLLP,  APS3qqQ / nf});
        OM.insert({PhysicalMatchingBasisQCD::KHG,   AS3Hg});
        OM.insert({PhysicalMatchingBasisQCD::KHL,   AS3qqH - ANS3qqH});
        OM.insert({PhysicalMatchingBasisQCD::KHH,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLm,  ANS3qqHm});
        OM.insert({PhysicalMatchingBasisQCD::KLLPm, APS3Hqs});
        OM.insert({PhysicalMatchingBasisQCD::KLH,   Zero});
        MatchNNNLO.insert({nf, OM});
      }

    // Auxiliary NNNLO contributions to be used for backward
    // matching. They are labelled with perturbative order -3.
    std::map<int, std::map<int, Operator>> MatchNNNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const double lnk  = LogKth[nf];
        const double lnk2 = lnk * lnk;
        const Operator AS1Hg   =          lnk * AS1HgL;
        const Operator AS1ggH  =          lnk * AS1ggHL;
        const Operator AS1gH   = AS1gH0 + lnk * AS1gHL;
        const Operator AS1HH   = AS1HH0 + lnk * AS1HHL;
        const Operator AS2Hg   = AS2Hg0  + lnk * AS2HgL  + lnk2 * AS2HgL2;
        const Operator AS2ggH  = AS2ggH0 + lnk * AS2ggHL + lnk2 * AS2ggHL2;
        const Operator AS2gqH  = AS2gqH0 + lnk * AS2gqHL + lnk2 * AS2gqHL2;
        const Operator APS2Hq  = APS2Hq0 + lnk * APS2HqL + lnk2 * APS2HqL2;
        const Operator AS2gH   = AS1gH * AS1HH;
        const Operator AS2HH   = AS1HH * AS1HH;
        const Operator AS1Hg2  = AS1Hg  * AS1ggH + AS1HH * AS1Hg;
        const Operator AS1ggH2 = AS1ggH * AS1ggH + AS1gH * AS1Hg;
        const Operator AS1gH2  = AS1ggH * AS1gH  + AS1gH * AS1HH;
        const Operator AS1HH2  = AS1Hg  * AS1gH  + AS1HH * AS1HH;
        const Operator AS12Hg  = AS1Hg  * AS2ggH + AS1HH * AS2Hg;
        const Operator AS12ggH = AS1ggH * AS2ggH + AS1gH * AS2Hg;
        const Operator AS12gH  = AS1ggH * AS2gH  + AS1gH * AS2HH;
        const Operator AS12HH  = AS1Hg  * AS2gH  + AS1HH * AS2HH;
        const Operator AS12gq  = AS1ggH * AS2gqH + AS1gH * APS2Hq;
        const Operator AS12Hq  = AS1Hg  * AS2gqH + AS1HH * APS2Hq;
        const Operator AS21Hg  = AS2Hg  * AS1ggH + AS2HH * AS1Hg;
        const Operator AS21ggH = AS2ggH * AS1ggH + AS2gH * AS1Hg;
        const Operator AS21gH  = AS2ggH * AS1gH  + AS2gH * AS1HH;
        const Operator AS21HH  = AS2Hg  * AS1gH  + AS2HH * AS1HH;
        const Operator AS1Hg3  = AS1Hg  * AS1ggH2 + AS1HH * AS1Hg2;
        const Operator AS1ggH3 = AS1ggH * AS1ggH2 + AS1gH * AS1Hg2;
        const Operator AS1gH3  = AS1ggH * AS1gH2  + AS1gH * AS1HH2;
        const Operator AS1HH3  = AS1Hg  * AS1gH2  + AS1HH * AS1HH2;
        const Operator AS3gH   = AS1gH * AS2HH;
        const Operator AS3HH   = AS1HH * AS2HH;
        std::map<int, Operator> OM;
        OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGG,   AS12ggH + AS21ggH - AS1ggH3});
        OM.insert({PhysicalMatchingBasisQCD::KGL,   AS12gq});
        OM.insert({PhysicalMatchingBasisQCD::KGH,   AS12gH  + AS21gH  - AS1gH3 - AS3gH});
        OM.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHG,   AS12Hg  + AS21Hg  - AS1Hg3});
        OM.insert({PhysicalMatchingBasisQCD::KHL,   AS12Hq});
        OM.insert({PhysicalMatchingBasisQCD::KHH,   AS12HH  + AS21HH  - AS1HH3 - AS3HH});
        OM.insert({PhysicalMatchingBasisQCD::KLLm,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLH,   Zero});
        MatchNNNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NNNLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNNNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O3nsp{g, P3nsp{nf}, IntEps};
        const Operator O3nsm{g, P3nsm{nf}, IntEps};
        const Operator O3nss{g, P3nss{nf}, IntEps};
        const Operator O3ps {g, pP3ps{nf}, IntEps};
        const Operator O3qg {g, pP3qg{nf}, IntEps};
        const Operator O3gq {g, pP3gq{nf}, IntEps};
        const Operator O3gg {g, pP3gg{nf}, IntEps};
        std::map<int, Operator> OM;
        OM.insert({PhysicalBasisQCD::PNV, O3nsm + O3nss / nf});
        OM.insert({PhysicalBasisQCD::PPV, O3nss / nf});
        OM.insert({PhysicalBasisQCD::PNS, O3nsp + O3ps / nf});
        OM.insert({PhysicalBasisQCD::PPS, O3ps / nf});
        OM.insert({PhysicalBasisQCD::PQG, O3qg / nf});
        OM.insert({PhysicalBasisQCD::PGQ, O3gq});
        OM.insert({PhysicalBasisQCD::PGG, O3gg});
        OpMapNNNLO.insert({nf, OM});
      }

    // Define object of the structure containing the DglapObjects
    std::map<int, DglapObjects> DglapObj;

    // Allocate convolution maps for evolution and matching, and set
    // of operators.
    for (int nf = nfi; nf <= nff; nf++)
      {
        DglapObjects obj;
        obj.Threshold = (nf > 0 ? Thresholds[nf - 1] : 0);
        if (OpEvol)
          {
            std::map<int, Operator> MapUnity;
            for (auto const& coord : GkjPhys)
              MapUnity.insert({coord.second, (coord.first.first == coord.first.second ? Id : Zero)});
            obj.UnitySet = Set<Operator> {PhysicalOperatorBasisQCD{nf}, MapUnity};
            obj.SplittingFunctions.insert({ 0, Set<Operator>{PhysicalOperatorBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{PhysicalOperatorBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{PhysicalOperatorBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 3, Set<Operator>{PhysicalOperatorBasisQCD{nf}, OpMapNNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({-1, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 3, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNNNLO.at(nf)}});
            obj.MatchingConditions.insert({-3, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNNNLOb.at(nf)}});
          }
        else
          {
            obj.SplittingFunctions.insert({ 0, Set<Operator>{PhysicalBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{PhysicalBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{PhysicalBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 3, Set<Operator>{PhysicalBasisQCD{nf}, OpMapNNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({-1, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 3, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNNNLO.at(nf)}});
            obj.MatchingConditions.insert({-3, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNNNLOb.at(nf)}});
          }
        DglapObj.insert({nf, obj});
      }
    t.stop();

    return DglapObj;
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDPhysOme(Grid                const& g,
                                                               std::vector<double> const& Thresholds,
                                                               bool                const& OpEvol,
                                                               double              const& IntEps)
  {
    return InitializeDglapObjectsQCDPhysOme(g, Thresholds, Thresholds, OpEvol, IntEps);
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDMSbarMass(Grid                const& g,
                                                                 std::vector<double> const& Masses,
                                                                 std::vector<double> const& Thresholds,
                                                                 bool                const& OpEvol,
                                                                 double              const& IntEps)
  {
    report("Initializing DglapObjects for space-like QCD unpolarised evolution with MSbar masses... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // Compute logs of muth2 / m2 needed for the matching
    // conditions. Push a zero at last to extend the vector but that
    // entry will never be effectively used in the evolution.
    std::vector<double> LogKth;
    for (int im = 0; im < (int) Thresholds.size(); im++)
      if (Thresholds[im] < eps12 || Masses[im] < eps12)
        LogKth.push_back(0);
      else
        LogKth.push_back(2 * log( Thresholds[im] / Masses[im] ));
    LogKth.push_back(0);

    // Allocate needed operators (matching conditions and splitting
    // functions). By now the code is fast enough to precompute
    // everything at all available perturbative orders and the current
    // perturbative order is accounted for only when the actual
    // splitting functions and matching conditions (lambda) functions
    // are defined.
    // ===============================================================
    // LO matching conditions
    std::map<int, Operator> MatchLO;
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};
    MatchLO.insert({MatchingBasisQCD::M0,  Id});
    MatchLO.insert({MatchingBasisQCD::M1,  Zero});
    MatchLO.insert({MatchingBasisQCD::M2,  Zero});
    MatchLO.insert({MatchingBasisQCD::M3,  Zero});
    MatchLO.insert({MatchingBasisQCD::M4,  Zero});
    MatchLO.insert({MatchingBasisQCD::M5,  Zero});
    MatchLO.insert({MatchingBasisQCD::M6,  Zero});
    MatchLO.insert({MatchingBasisQCD::M7,  Zero});
    MatchLO.insert({MatchingBasisQCD::M8,  Zero});
    MatchLO.insert({MatchingBasisQCD::M9,  Zero});
    MatchLO.insert({MatchingBasisQCD::M10, Zero});
    MatchLO.insert({MatchingBasisQCD::M11, Zero});
    MatchLO.insert({MatchingBasisQCD::M12, Zero});

    // ===============================================================
    // LO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapLO;
    const Operator O0ns{g, P0ns{}, IntEps};
    const Operator O0gq{g, P0gq{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O0qg{g, P0qg{nf}, IntEps};
        const Operator O0gg{g, P0gg{nf}, IntEps};
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O0ns});
        OM.insert({EvolutionBasisQCD::PNSM, O0ns});
        OM.insert({EvolutionBasisQCD::PNSV, O0ns});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O0ns});
        OM.insert({EvolutionBasisQCD::PQG,                O0qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O0gq});
        OM.insert({EvolutionBasisQCD::PGG,                O0gg});
        OpMapLO.insert({nf, OM});
      }

    // ===============================================================
    // NLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNLO;
    const Operator AS1HgL {g, AS1Hg_L{},  IntEps};
    const Operator AS1ggHL{g, AS1ggH_L{}, IntEps};
    const Operator AS1gH0 {g, AS1gH_0{},  IntEps};
    const Operator AS1gHL {g, AS1gH_L{},  IntEps};
    const Operator AS1HH0 {g, AS1HH_0{},  IntEps};
    const Operator AS1HHL {g, AS1HH_L{},  IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg  =          LogKth[nf] * AS1HgL;
        const Operator AS1ggH =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH  = AS1gH0 + LogKth[nf] * AS1gHL;
        const Operator AS1HH  = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS1ggH});
        OM.insert({MatchingBasisQCD::M2,  AS1gH});
        OM.insert({MatchingBasisQCD::M3,  AS1gH});
        OM.insert({MatchingBasisQCD::M4,  AS1Hg});
        OM.insert({MatchingBasisQCD::M5,  AS1HH});
        OM.insert({MatchingBasisQCD::M6,  AS1HH});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  AS1Hg});
        OM.insert({MatchingBasisQCD::M9,  AS1HH});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNLO.insert({nf, OM});
      }

    // Argument X = AS1HH of the inverse in the heavy-initiated elements
    // of the forward matching, A_HH = 1 / ( 1 - as * X ) and A_gH = as *
    // AS1gH * A_HH. It is labelled with perturbative order -1.
    std::map<int, std::map<int, Operator>> MatchNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1HH = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  Zero});
        OM.insert({MatchingBasisQCD::M2,  AS1HH});
        OM.insert({MatchingBasisQCD::M3,  AS1HH});
        OM.insert({MatchingBasisQCD::M4,  Zero});
        OM.insert({MatchingBasisQCD::M5,  AS1HH});
        OM.insert({MatchingBasisQCD::M6,  AS1HH});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  Zero});
        OM.insert({MatchingBasisQCD::M9,  AS1HH});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O1nsp{g, P1nsp{nf}, IntEps};
        const Operator O1nsm{g, P1nsm{nf}, IntEps};
        const Operator O1ps {g, P1ps{nf},  IntEps};
        const Operator O1qg {g, P1qg{nf},  IntEps};
        const Operator O1gq {g, P1gq{nf},  IntEps};
        const Operator O1gg {g, P1gg{nf},  IntEps};
        const Operator O1qq = O1nsp + O1ps;
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O1nsp});
        OM.insert({EvolutionBasisQCD::PNSM, O1nsm});
        OM.insert({EvolutionBasisQCD::PNSV, O1nsm});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O1qq});
        OM.insert({EvolutionBasisQCD::PQG,                O1qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O1gq});
        OM.insert({EvolutionBasisQCD::PGG,                O1gg});
        OpMapNLO.insert({nf, OM});
      }

    // ===============================================================
    // NNLO matching conditions (accounting for MSbar masses)
    std::map<int, std::map<int, Operator>> MatchNNLO;
    const Operator APS2Hq0  {g, APS2Hq_0{},           IntEps};
    const Operator APS2HqL  {g, APS2Hq_L{},           IntEps};
    const Operator APS2HqL2 {g, APS2Hq_L2{},          IntEps};
    const Operator ANS2qqH0 {g, ANS2qqH_0{},          IntEps};
    const Operator ANS2qqHL {g, ANS2qqH_L{},          IntEps};
    const Operator ANS2qqHL2{g, ANS2qqH_L2{},         IntEps};
    const Operator AS2Hg0   {g, AS2Hg_MSbarMass_0{},  IntEps};
    const Operator AS2HgL   {g, AS2Hg_MSbarMass_L{},  IntEps};
    const Operator AS2HgL2  {g, AS2Hg_L2{},           IntEps};
    const Operator AS2gqH0  {g, AS2gqH_0{},           IntEps};
    const Operator AS2gqHL  {g, AS2gqH_L{},           IntEps};
    const Operator AS2gqHL2 {g, AS2gqH_L2{},          IntEps};
    const Operator AS2ggH0  {g, AS2ggH_MSbarMass_0{}, IntEps};
    const Operator AS2ggHL  {g, AS2ggH_MSbarMass_L{}, IntEps};
    const Operator AS2ggHL2 {g, AS2ggH_L2{},          IntEps};
    const Operator AS2qqH0  = ANS2qqH0  + APS2Hq0;
    const Operator AS2qqHL  = ANS2qqHL  + APS2HqL;
    const Operator AS2qqHL2 = ANS2qqHL2 + APS2HqL2;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const double lnk  = LogKth[nf];
        const double lnk2 = lnk * lnk;
        const Operator ANS2qqH = ANS2qqH0 + lnk * ANS2qqHL + lnk2 * ANS2qqHL2;
        const Operator AS2Hg   = AS2Hg0   + lnk * AS2HgL   + lnk2 * AS2HgL2;
        const Operator AS2gqH  = AS2gqH0  + lnk * AS2gqHL  + lnk2 * AS2gqHL2;
        const Operator AS2ggH  = AS2ggH0  + lnk * AS2ggHL  + lnk2 * AS2ggHL2;
        const Operator AS2qqH  = AS2qqH0  + lnk * AS2qqHL  + lnk2 * AS2qqHL2;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS2ggH});
        OM.insert({MatchingBasisQCD::M2,  nf * AS2gqH});
        OM.insert({MatchingBasisQCD::M3,  (-1) * AS2gqH});
        OM.insert({MatchingBasisQCD::M4,  AS2Hg});
        OM.insert({MatchingBasisQCD::M5,  nf * AS2qqH});
        OM.insert({MatchingBasisQCD::M6,  (-1) * AS2qqH});
        OM.insert({MatchingBasisQCD::M7,  ANS2qqH});
        OM.insert({MatchingBasisQCD::M8,  AS2Hg});
        OM.insert({MatchingBasisQCD::M9,  nf * AS2qqH});
        OM.insert({MatchingBasisQCD::M10, ANS2qqH});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNNLO.insert({nf, OM});
      }

    // Auxiliary NNLO contributions to be used for backward
    // matching. They are essentially the square of the NLO matching
    // matrix, subtracted of the NNLO terms of A_HH and A_gH. They are
    // labelled with perturbative order -2.
    std::map<int, std::map<int, Operator>> MatchNNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg   =          LogKth[nf] * AS1HgL;
        const Operator AS1ggH  =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH   = AS1gH0 + LogKth[nf] * AS1gHL;
        const Operator AS1HH   = AS1HH0 + LogKth[nf] * AS1HHL;
        const Operator AS1Hg2  = AS1Hg  * AS1ggH + AS1HH * AS1Hg;
        const Operator AS1ggH2 = AS1ggH * AS1ggH + AS1gH * AS1Hg;
        const Operator AS1gH2  = AS1ggH * AS1gH  + AS1gH * AS1HH;
        const Operator AS1HH2  = AS1Hg  * AS1gH  + AS1HH * AS1HH;
        const Operator AS2gH   = AS1gH  * AS1HH;
        const Operator AS2HH   = AS1HH  * AS1HH;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS1ggH2});
        OM.insert({MatchingBasisQCD::M2,  AS1gH2 - AS2gH});
        OM.insert({MatchingBasisQCD::M3,  AS1gH2 - AS2gH});
        OM.insert({MatchingBasisQCD::M4,  AS1Hg2});
        OM.insert({MatchingBasisQCD::M5,  AS1HH2 - AS2HH});
        OM.insert({MatchingBasisQCD::M6,  AS1HH2 - AS2HH});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  AS1Hg2});
        OM.insert({MatchingBasisQCD::M9,  AS1HH2 - AS2HH});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NNLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O2nsp{g, P2nsp{nf}, IntEps};
        const Operator O2nsm{g, P2nsm{nf}, IntEps};
        const Operator O2nss{g, P2nss{nf}, IntEps};
        const Operator O2ps {g, P2ps{nf},  IntEps};
        const Operator O2qg {g, P2qg{nf},  IntEps};
        const Operator O2gq {g, P2gq{nf},  IntEps};
        const Operator O2gg {g, P2gg{nf},  IntEps};
        const Operator O2qq  = O2nsp + O2ps;
        const Operator O2nsv = O2nsm + O2nss;
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O2nsp});
        OM.insert({EvolutionBasisQCD::PNSM, O2nsm});
        OM.insert({EvolutionBasisQCD::PNSV, O2nsv});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O2qq});
        OM.insert({EvolutionBasisQCD::PQG,                O2qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O2gq});
        OM.insert({EvolutionBasisQCD::PGG,                O2gg});
        OpMapNNLO.insert({nf, OM});
      }

    // Define object of the structure containing the DglapObjects
    std::map<int, DglapObjects> DglapObj;

    // Allocate convolution maps for evolution and matching, and set
    // of operators.
    for (int nf = nfi; nf <= nff; nf++)
      {
        DglapObjects obj;
        obj.Threshold = (nf > 0 ? Thresholds[nf - 1] : 0);
        if (OpEvol)
          {
            std::map<int, Operator> MapUnity;
            for (auto const& coord : Gkj)
              MapUnity.insert({coord.second, (coord.first.first == coord.first.second ? Id : Zero)});
            obj.UnitySet = Set<Operator> {EvolutionOperatorBasisQCD{nf}, MapUnity};
            obj.SplittingFunctions.insert({ 0, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({-1, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNNLOb.at(nf)}});
          }
        else
          {
            obj.SplittingFunctions.insert({ 0, Set<Operator>{EvolutionBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{EvolutionBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{EvolutionBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{MatchingBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{MatchingBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({-1, Set<Operator>{MatchingBasisQCD{nf}, MatchNLOb.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{MatchingBasisQCD{nf}, MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{MatchingBasisQCD{nf}, MatchNNLOb.at(nf)}});
          }
        DglapObj.insert({nf, obj});
      }
    t.stop();

    return DglapObj;
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDMSbarMass(Grid                const& g,
                                                                 std::vector<double> const& Thresholds,
                                                                 bool                const& OpEvol,
                                                                 double              const& IntEps)
  {
    return InitializeDglapObjectsQCDMSbarMass(g, Thresholds, Thresholds, OpEvol, IntEps);
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDpol(Grid                const& g,
                                                           std::vector<double> const& Masses,
                                                           std::vector<double> const& Thresholds,
                                                           bool                const& OpEvol,
                                                           double              const& IntEps)
  {
    report("Initializing DglapObjects for space-like QCD longitudinally polarised evolution... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // Compute logs of muth2 / m2 needed for the matching
    // conditions. Push a zero at last to extend the vector but that
    // entry will never be effectively used in the evolution.
    std::vector<double> LogKth;
    for (int im = 0; im < (int) Thresholds.size(); im++)
      if (Thresholds[im] < eps12 || Masses[im] < eps12)
        LogKth.push_back(0);
      else
        LogKth.push_back(2 * log( Thresholds[im] / Masses[im] ));
    LogKth.push_back(0);

    // Allocate needed operators (matching conditions and splitting
    // functions). By now the code is fast enough to precompute
    // everything at all available perturbative orders and the current
    // perturbative order is accounted for only when the actual
    // splitting functions and matching conditions (lambda) functions
    // are defined.
    // ===============================================================
    // LO matching conditions
    std::map<int, Operator> MatchLO;
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};
    MatchLO.insert({MatchingBasisQCD::M0,  Id});
    MatchLO.insert({MatchingBasisQCD::M1,  Zero});
    MatchLO.insert({MatchingBasisQCD::M2,  Zero});
    MatchLO.insert({MatchingBasisQCD::M3,  Zero});
    MatchLO.insert({MatchingBasisQCD::M4,  Zero});
    MatchLO.insert({MatchingBasisQCD::M5,  Zero});
    MatchLO.insert({MatchingBasisQCD::M6,  Zero});
    MatchLO.insert({MatchingBasisQCD::M7,  Zero});
    MatchLO.insert({MatchingBasisQCD::M8,  Zero});
    MatchLO.insert({MatchingBasisQCD::M9,  Zero});
    MatchLO.insert({MatchingBasisQCD::M10, Zero});
    MatchLO.insert({MatchingBasisQCD::M11, Zero});
    MatchLO.insert({MatchingBasisQCD::M12, Zero});

    // ===============================================================
    // LO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapLO;
    const Operator O0ns{g, P0polns{}, IntEps};
    const Operator O0gq{g, P0polgq{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O0qg{g, P0polqg{nf}, IntEps};
        const Operator O0gg{g, P0polgg{nf}, IntEps};
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O0ns});
        OM.insert({EvolutionBasisQCD::PNSM, O0ns});
        OM.insert({EvolutionBasisQCD::PNSV, O0ns});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O0ns});
        OM.insert({EvolutionBasisQCD::PQG,                O0qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O0gq});
        OM.insert({EvolutionBasisQCD::PGG,                O0gg});
        OpMapLO.insert({nf, OM});
      }

    // ===============================================================
    // NLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNLO;
    const Operator AS1HgL {g, AS1polHg_L{},  IntEps};
    const Operator AS1ggHL{g, AS1polggH_L{}, IntEps};
    const Operator AS1gH0 {g, AS1polgH_0{},  IntEps};
    const Operator AS1gHL {g, AS1polgH_L{},  IntEps};
    const Operator AS1HH0 {g, AS1polHH_0{},  IntEps};
    const Operator AS1HHL {g, AS1polHH_L{},  IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg  =          LogKth[nf] * AS1HgL;
        const Operator AS1ggH =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH  = AS1gH0 + LogKth[nf] * AS1gHL;
        const Operator AS1HH  = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS1ggH});
        OM.insert({MatchingBasisQCD::M2,  AS1gH});
        OM.insert({MatchingBasisQCD::M3,  AS1gH});
        OM.insert({MatchingBasisQCD::M4,  AS1Hg});
        OM.insert({MatchingBasisQCD::M5,  AS1HH});
        OM.insert({MatchingBasisQCD::M6,  AS1HH});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  AS1Hg});
        OM.insert({MatchingBasisQCD::M9,  AS1HH});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNLO.insert({nf, OM});
      }

    // ===============================================================
    // NLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O1nsp{g, P1polnsp{nf}, IntEps};
        const Operator O1nsm{g, P1polnsm{nf}, IntEps};
        const Operator O1ps {g, P1polps{nf},  IntEps};
        const Operator O1qg {g, P1polqg{nf},  IntEps};
        const Operator O1gq {g, P1polgq{nf},  IntEps};
        const Operator O1gg {g, P1polgg{nf},  IntEps};
        const Operator O1qq = O1nsp + O1ps;
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O1nsp});
        OM.insert({EvolutionBasisQCD::PNSM, O1nsm});
        OM.insert({EvolutionBasisQCD::PNSV, O1nsm});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O1qq});
        OM.insert({EvolutionBasisQCD::PQG,                O1qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O1gq});
        OM.insert({EvolutionBasisQCD::PGG,                O1gg});
        OpMapNLO.insert({nf, OM});
      }

    // ===============================================================
    // NNLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNNLO;
    const Operator APS2HqL  {g, APS2polHq_L{},   IntEps};
    const Operator APS2HqL2 {g, APS2polHq_L2{},  IntEps};
    const Operator ANS2qqH0 {g, ANS2polqqH_0{},  IntEps};
    const Operator ANS2qqHL {g, ANS2polqqH_L{},  IntEps};
    const Operator ANS2qqHL2{g, ANS2polqqH_L2{}, IntEps};
    const Operator AS2Hg0   {g, AS2polHg_0{},    IntEps};
    const Operator AS2HgL   {g, AS2polHg_L{},    IntEps};
    const Operator AS2HgL2  {g, AS2polHg_L2{},   IntEps};
    const Operator AS2gqH0  {g, AS2polgqH_0{},   IntEps};
    const Operator AS2gqHL  {g, AS2polgqH_L{},   IntEps};
    const Operator AS2gqHL2 {g, AS2polgqH_L2{},  IntEps};
    const Operator AS2ggH0  {g, AS2polggH_0{},   IntEps};
    const Operator AS2ggHL  {g, AS2polggH_L{},   IntEps};
    const Operator AS2ggHL2 {g, AS2polggH_L2{},  IntEps};
    const Operator APS2Hq0  {g, APS2polHq_0{},   IntEps};
    const Operator AS2qqHL  = ANS2qqHL  + APS2HqL;
    const Operator AS2qqHL2 = ANS2qqHL2 + APS2HqL2;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS2qqH0 = ANS2qqH0  + APS2Hq0;
        const double lnk  = LogKth[nf];
        const double lnk2 = lnk * lnk;
        const Operator ANS2qqH = ANS2qqH0 + lnk * ANS2qqHL + lnk2 * ANS2qqHL2;
        const Operator AS2Hg   = AS2Hg0   + lnk * AS2HgL   + lnk2 * AS2HgL2;
        const Operator AS2gqH  = AS2gqH0  + lnk * AS2gqHL  + lnk2 * AS2gqHL2;
        const Operator AS2ggH  = AS2ggH0  + lnk * AS2ggHL  + lnk2 * AS2ggHL2;
        const Operator AS2qqH  = AS2qqH0  + lnk * AS2qqHL  + lnk2 * AS2qqHL2;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS2ggH});
        OM.insert({MatchingBasisQCD::M2,  nf * AS2gqH});
        OM.insert({MatchingBasisQCD::M3,  (-1) * AS2gqH});
        OM.insert({MatchingBasisQCD::M4,  AS2Hg});
        OM.insert({MatchingBasisQCD::M5,  nf * AS2qqH});
        OM.insert({MatchingBasisQCD::M6,  (-1) * AS2qqH});
        OM.insert({MatchingBasisQCD::M7,  ANS2qqH});
        OM.insert({MatchingBasisQCD::M8,  AS2Hg});
        OM.insert({MatchingBasisQCD::M9,  nf * AS2qqH});
        OM.insert({MatchingBasisQCD::M10, ANS2qqH});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNNLO.insert({nf, OM});
      }

    // Auxiliary NNLO contributions to be used for backward
    // matching. They are essentially the square of the NLO matching
    // matrix. They are labelled with perturbative order -2.
    std::map<int, std::map<int, Operator>> MatchNNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg   =          LogKth[nf] * AS1HgL;
        const Operator AS1ggH  =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH   = AS1gH0 + LogKth[nf] * AS1gHL;
        const Operator AS1HH   = AS1HH0 + LogKth[nf] * AS1HHL;
        const Operator AS1Hg2  = AS1Hg  * AS1ggH + AS1HH * AS1Hg;
        const Operator AS1ggH2 = AS1ggH * AS1ggH + AS1gH * AS1Hg;
        const Operator AS1gH2  = AS1ggH * AS1gH  + AS1gH * AS1HH;
        const Operator AS1HH2  = AS1Hg  * AS1gH  + AS1HH * AS1HH;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS1ggH2});
        OM.insert({MatchingBasisQCD::M2,  AS1gH2});
        OM.insert({MatchingBasisQCD::M3,  AS1gH2});
        OM.insert({MatchingBasisQCD::M4,  AS1Hg2});
        OM.insert({MatchingBasisQCD::M5,  AS1HH2});
        OM.insert({MatchingBasisQCD::M6,  AS1HH2});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  AS1Hg2});
        OM.insert({MatchingBasisQCD::M9,  AS1HH2});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NNLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O2nsp{g, P2polnsp{nf}, IntEps};
        const Operator O2nsm{g, P2polnsm{nf}, IntEps};
        const Operator O2nss{g, P2polnss{nf}, IntEps};
        const Operator O2ps {g, P2polps{nf},  IntEps};
        const Operator O2qg {g, P2polqg{nf},  IntEps};
        const Operator O2gq {g, P2polgq{nf},  IntEps};
        const Operator O2gg {g, P2polgg{nf},  IntEps};
        const Operator O2qq  = O2nsp + O2ps;
        const Operator O2nsv = O2nsm + O2nss;
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O2nsp});
        OM.insert({EvolutionBasisQCD::PNSM, O2nsm});
        OM.insert({EvolutionBasisQCD::PNSV, O2nsv});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O2qq});
        OM.insert({EvolutionBasisQCD::PQG,                O2qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O2gq});
        OM.insert({EvolutionBasisQCD::PGG,                O2gg});
        OpMapNNLO.insert({nf, OM});
      }

    // Define object of the structure containing the DglapObjects
    std::map<int, DglapObjects> DglapObj;

    // Allocate convolution maps for evolution and matching, and set
    // of operators.
    for (int nf = nfi; nf <= nff; nf++)
      {
        DglapObjects obj;
        obj.Threshold = (nf > 0 ? Thresholds[nf - 1] : 0);
        if (OpEvol)
          {
            std::map<int, Operator> MapUnity;
            for (auto const& coord : Gkj)
              MapUnity.insert({coord.second, (coord.first.first == coord.first.second ? Id : Zero)});
            obj.UnitySet = Set<Operator> {EvolutionOperatorBasisQCD{nf}, MapUnity};
            obj.SplittingFunctions.insert({ 0, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNNLOb.at(nf)}});
          }
        else
          {
            obj.SplittingFunctions.insert({ 0, Set<Operator>{EvolutionBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{EvolutionBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{EvolutionBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{MatchingBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{MatchingBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{MatchingBasisQCD{nf}, MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{MatchingBasisQCD{nf}, MatchNNLOb.at(nf)}});
          }
        DglapObj.insert({nf, obj});
      }
    t.stop();

    return DglapObj;
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDpol(Grid                const& g,
                                                           std::vector<double> const& Thresholds,
                                                           bool                const& OpEvol,
                                                           double              const& IntEps)
  {
    return InitializeDglapObjectsQCDpol(g, Thresholds, Thresholds, OpEvol, IntEps);
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDpolPhys(Grid                const& g,
                                                               std::vector<double> const& Masses,
                                                               std::vector<double> const& Thresholds,
                                                               bool                const& OpEvol,
                                                               double              const& IntEps)
  {
    report("Initializing DglapObjects for space-like QCD longitudinally polarised evolution (using the physical basis)... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // Compute logs of muth2 / m2 needed for the matching
    // conditions. Push a zero at last to extend the vector but that
    // entry will never be effectively used in the evolution.
    std::vector<double> LogKth;
    for (int im = 0; im < (int) Thresholds.size(); im++)
      if (Thresholds[im] < eps12 || Masses[im] < eps12)
        LogKth.push_back(0);
      else
        LogKth.push_back(2 * log( Thresholds[im] / Masses[im] ));
    LogKth.push_back(0);

    // Allocate needed operators (matching conditions and splitting
    // functions). By now the code is fast enough to precompute
    // everything at all available perturbative orders and the current
    // perturbative order is accounted for only when the actual
    // splitting functions and matching conditions (lambda) functions
    // are defined.
    // ===============================================================
    // LO matching conditions
    std::map<int, Operator> MatchLO;
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};
    MatchLO.insert({PhysicalMatchingBasisQCD::ONE,   Id});
    MatchLO.insert({PhysicalMatchingBasisQCD::KGG,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KGL,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KGH,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLL,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KHG,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KHL,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KHH,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLLm,  Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLH,   Zero});

    // ===============================================================
    // LO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapLO;
    const Operator O0ns{g, P0polns{}, IntEps};
    const Operator O0gq{g, P0polgq{}, IntEps};
    const Operator O0qg{g, P0polqg{1}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O0gg{g, P0polgg{nf}, IntEps};
        std::map<int, Operator> OM;
        OM.insert({PhysicalBasisQCD::PNV, O0ns});
        OM.insert({PhysicalBasisQCD::PPV, Zero});
        OM.insert({PhysicalBasisQCD::PNS, O0ns});
        OM.insert({PhysicalBasisQCD::PPS, Zero});
        OM.insert({PhysicalBasisQCD::PQG, O0qg});
        OM.insert({PhysicalBasisQCD::PGQ, O0gq});
        OM.insert({PhysicalBasisQCD::PGG, O0gg});
        OpMapLO.insert({nf, OM});
      }

    // ===============================================================
    // NLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNLO;
    const Operator AS1HgL {g, AS1polHg_L{},  IntEps};
    const Operator AS1ggHL{g, AS1polggH_L{}, IntEps};
    const Operator AS1gH0 {g, AS1polgH_0{},  IntEps};
    const Operator AS1gHL {g, AS1polgH_L{},  IntEps};
    const Operator AS1HH0 {g, AS1polHH_0{},  IntEps};
    const Operator AS1HHL {g, AS1polHH_L{},  IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg  =          LogKth[nf] * AS1HgL;
        const Operator AS1ggH =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH  = AS1gH0 + LogKth[nf] * AS1gHL;
        const Operator AS1HH  = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGG,   AS1ggH});
        OM.insert({PhysicalMatchingBasisQCD::KGL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGH,   AS1gH});
        OM.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHG,   AS1Hg});
        OM.insert({PhysicalMatchingBasisQCD::KHL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHH,   AS1HH});
        OM.insert({PhysicalMatchingBasisQCD::KLLm,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLH,   Zero});
        MatchNLO.insert({nf, OM});
      }

    // ===============================================================
    // NLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O1nsp{g, P1polnsp{nf}, IntEps};
        const Operator O1nsm{g, P1polnsm{nf}, IntEps};
        const Operator O1ps {g, P1polps{nf},  IntEps};
        const Operator O1qg {g, P1polqg{nf},  IntEps};
        const Operator O1gq {g, P1polgq{nf},  IntEps};
        const Operator O1gg {g, P1polgg{nf},  IntEps};
        std::map<int, Operator> OM;
        OM.insert({PhysicalBasisQCD::PNV, O1nsm});
        OM.insert({PhysicalBasisQCD::PPV, Zero});
        OM.insert({PhysicalBasisQCD::PNS, O1nsp + O1ps / nf});
        OM.insert({PhysicalBasisQCD::PPS, O1ps / nf});
        OM.insert({PhysicalBasisQCD::PQG, O1qg / nf});
        OM.insert({PhysicalBasisQCD::PGQ, O1gq});
        OM.insert({PhysicalBasisQCD::PGG, O1gg});
        OpMapNLO.insert({nf, OM});
      }

    // ===============================================================
    // NNLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNNLO;
    const Operator APS2HqL  {g, APS2polHq_L{},   IntEps};
    const Operator APS2HqL2 {g, APS2polHq_L2{},  IntEps};
    const Operator ANS2qqH0 {g, ANS2polqqH_0{},  IntEps};
    const Operator ANS2qqHL {g, ANS2polqqH_L{},  IntEps};
    const Operator ANS2qqHL2{g, ANS2polqqH_L2{}, IntEps};
    const Operator AS2Hg0   {g, AS2polHg_0{},    IntEps};
    const Operator AS2HgL   {g, AS2polHg_L{},    IntEps};
    const Operator AS2HgL2  {g, AS2polHg_L2{},   IntEps};
    const Operator AS2gqH0  {g, AS2polgqH_0{},   IntEps};
    const Operator AS2gqHL  {g, AS2polgqH_L{},   IntEps};
    const Operator AS2gqHL2 {g, AS2polgqH_L2{},  IntEps};
    const Operator AS2ggH0  {g, AS2polggH_0{},   IntEps};
    const Operator AS2ggHL  {g, AS2polggH_L{},   IntEps};
    const Operator AS2ggHL2 {g, AS2polggH_L2{},  IntEps};
    const Operator APS2Hq0  {g, APS2polHq_0{},   IntEps};
    const Operator AS2qqHL  = ANS2qqHL  + APS2HqL;
    const Operator AS2qqHL2 = ANS2qqHL2 + APS2HqL2;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS2qqH0 = ANS2qqH0  + APS2Hq0;
        const double lnk  = LogKth[nf];
        const double lnk2 = lnk * lnk;
        const Operator ANS2qqH = ANS2qqH0 + lnk * ANS2qqHL + lnk2 * ANS2qqHL2;
        const Operator AS2Hg   = AS2Hg0   + lnk * AS2HgL   + lnk2 * AS2HgL2;
        const Operator AS2gqH  = AS2gqH0  + lnk * AS2gqHL  + lnk2 * AS2gqHL2;
        const Operator AS2ggH  = AS2ggH0  + lnk * AS2ggHL  + lnk2 * AS2ggHL2;
        const Operator AS2qqH  = AS2qqH0  + lnk * AS2qqHL  + lnk2 * AS2qqHL2;
        std::map<int, Operator> OM;
        OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGG,   AS2ggH});
        OM.insert({PhysicalMatchingBasisQCD::KGL,   AS2gqH});
        OM.insert({PhysicalMatchingBasisQCD::KGH,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLL,   ANS2qqH});
        OM.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHG,   AS2Hg});
        OM.insert({PhysicalMatchingBasisQCD::KHL,   AS2qqH - ANS2qqH});
        OM.insert({PhysicalMatchingBasisQCD::KHH,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLm,  ANS2qqH});
        OM.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLH,   Zero});
        MatchNNLO.insert({nf, OM});
      }

    // Auxiliary NNLO contributions to be used for backward
    // matching. They are essentially the square of the NLO matching
    // matrix. They are labelled with perturbative order -2.
    std::map<int, std::map<int, Operator>> MatchNNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg   =          LogKth[nf] * AS1HgL;
        const Operator AS1ggH  =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH   = AS1gH0 + LogKth[nf] * AS1gHL;
        const Operator AS1HH   = AS1HH0 + LogKth[nf] * AS1HHL;
        const Operator AS1Hg2  = AS1Hg  * AS1ggH + AS1HH * AS1Hg;
        const Operator AS1ggH2 = AS1ggH * AS1ggH + AS1gH * AS1Hg;
        const Operator AS1gH2  = AS1ggH * AS1gH  + AS1gH * AS1HH;
        const Operator AS1HH2  = AS1Hg  * AS1gH  + AS1HH * AS1HH;
        std::map<int, Operator> OM;
        OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGG,   AS1ggH2});
        OM.insert({PhysicalMatchingBasisQCD::KGL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGH,   AS1gH2});
        OM.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHG,   AS1Hg2});
        OM.insert({PhysicalMatchingBasisQCD::KHL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHH,   AS1HH2});
        OM.insert({PhysicalMatchingBasisQCD::KLLm,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLH,   Zero});
        MatchNNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NNLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O2nsp{g, P2polnsp{nf}, IntEps};
        const Operator O2nsm{g, P2polnsm{nf}, IntEps};
        const Operator O2nss{g, P2polnss{nf}, IntEps};
        const Operator O2ps {g, P2polps{nf},  IntEps};
        const Operator O2qg {g, P2polqg{nf},  IntEps};
        const Operator O2gq {g, P2polgq{nf},  IntEps};
        const Operator O2gg {g, P2polgg{nf},  IntEps};
        std::map<int, Operator> OM;
        OM.insert({PhysicalBasisQCD::PNV, O2nsm + O2nss / nf});
        OM.insert({PhysicalBasisQCD::PPV, O2nss / nf});
        OM.insert({PhysicalBasisQCD::PNS, O2nsp + O2ps / nf});
        OM.insert({PhysicalBasisQCD::PPS, O2ps / nf});
        OM.insert({PhysicalBasisQCD::PQG, O2qg / nf});
        OM.insert({PhysicalBasisQCD::PGQ, O2gq});
        OM.insert({PhysicalBasisQCD::PGG, O2gg});
        OpMapNNLO.insert({nf, OM});
      }

    // Define object of the structure containing the DglapObjects
    std::map<int, DglapObjects> DglapObj;

    // Allocate convolution maps for evolution and matching, and set
    // of operators.
    for (int nf = nfi; nf <= nff; nf++)
      {
        DglapObjects obj;
        obj.Threshold = (nf > 0 ? Thresholds[nf - 1] : 0);
        if (OpEvol)
          {
            std::map<int, Operator> MapUnity;
            for (auto const& coord : GkjPhys)
              MapUnity.insert({coord.second, (coord.first.first == coord.first.second ? Id : Zero)});
            obj.UnitySet = Set<Operator> {PhysicalOperatorBasisQCD{nf}, MapUnity};
            obj.SplittingFunctions.insert({ 0, Set<Operator>{PhysicalOperatorBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{PhysicalOperatorBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{PhysicalOperatorBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNNLOb.at(nf)}});
          }
        else
          {
            obj.SplittingFunctions.insert({ 0, Set<Operator>{PhysicalBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{PhysicalBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{PhysicalBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNNLOb.at(nf)}});
          }
        DglapObj.insert({nf, obj});
      }
    t.stop();

    return DglapObj;
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDpolPhys(Grid                const& g,
                                                               std::vector<double> const& Thresholds,
                                                               bool                const& OpEvol,
                                                               double              const& IntEps)
  {
    return InitializeDglapObjectsQCDpolPhys(g, Thresholds, Thresholds, OpEvol, IntEps);
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDT(Grid                const& g,
                                                         std::vector<double> const& Masses,
                                                         std::vector<double> const& Thresholds,
                                                         bool                const& OpEvol,
                                                         double              const& IntEps)
  {
    report("Initializing DglapObjects for time-like QCD unpolarised evolution... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // Compute logs of muth2 / m2 needed for the matching
    // conditions. Push a zero at last to extend the vector but that
    // entry will never be effectively used in the evolution.
    std::vector<double> LogKth;
    for (int im = 0; im < (int) Thresholds.size(); im++)
      if (Thresholds[im] < eps12 || Masses[im] < eps12)
        LogKth.push_back(0);
      else
        LogKth.push_back(2 * log( Thresholds[im] / Masses[im] ));
    LogKth.push_back(0);

    // Allocate needed operators (matching conditions and splitting
    // functions). By now the code is fast enough to precompute
    // everything at all available perturbative orders and the current
    // perturbative order is accounted for only when the actual
    // splitting functions and matching conditions (lambda) functions
    // are defined.
    // ===============================================================
    // LO matching conditions
    std::map<int, Operator> MatchLO;
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};
    MatchLO.insert({MatchingBasisQCD::M0,  Id});
    MatchLO.insert({MatchingBasisQCD::M1,  Zero});
    MatchLO.insert({MatchingBasisQCD::M2,  Zero});
    MatchLO.insert({MatchingBasisQCD::M3,  Zero});
    MatchLO.insert({MatchingBasisQCD::M4,  Zero});
    MatchLO.insert({MatchingBasisQCD::M5,  Zero});
    MatchLO.insert({MatchingBasisQCD::M6,  Zero});
    MatchLO.insert({MatchingBasisQCD::M7,  Zero});
    MatchLO.insert({MatchingBasisQCD::M8,  Zero});
    MatchLO.insert({MatchingBasisQCD::M9,  Zero});
    MatchLO.insert({MatchingBasisQCD::M10, Zero});
    MatchLO.insert({MatchingBasisQCD::M11, Zero});
    MatchLO.insert({MatchingBasisQCD::M12, Zero});

    // ===============================================================
    // LO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapLO;
    const Operator O0ns{g, P0Tns{}, IntEps};
    const Operator O0gq{g, P0Tgq{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O0qg{g, P0Tqg{nf}, IntEps};
        const Operator O0gg{g, P0Tgg{nf}, IntEps};
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O0ns});
        OM.insert({EvolutionBasisQCD::PNSM, O0ns});
        OM.insert({EvolutionBasisQCD::PNSV, O0ns});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O0ns});
        OM.insert({EvolutionBasisQCD::PQG,                O0qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O0gq});
        OM.insert({EvolutionBasisQCD::PGG,                O0gg});
        OpMapLO.insert({nf, OM});
      }

    // ===============================================================
    // NLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNLO;
    const Operator AS1Hg0 {g, ATS1Hg_0{},  IntEps};
    const Operator AS1HgL {g, ATS1Hg_L{},  IntEps};
    const Operator AS1ggHL{g, ATS1ggH_L{}, IntEps};
    const Operator AS1gHL {g, ATS1gH_L{},  IntEps};
    const Operator AS1HH0 {g, ATS1HH_0{},  IntEps};
    const Operator AS1HHL {g, ATS1HH_L{},  IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg  = AS1Hg0 + LogKth[nf] * AS1HgL;
        const Operator AS1ggH =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH  =          LogKth[nf] * AS1gHL;
        const Operator AS1HH  = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS1ggH});
        OM.insert({MatchingBasisQCD::M2,  AS1gH});
        OM.insert({MatchingBasisQCD::M3,  AS1gH});
        OM.insert({MatchingBasisQCD::M4,  AS1Hg});
        OM.insert({MatchingBasisQCD::M5,  AS1HH});
        OM.insert({MatchingBasisQCD::M6,  AS1HH});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  AS1Hg});
        OM.insert({MatchingBasisQCD::M9,  AS1HH});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNLO.insert({nf, OM});
      }

    // ===============================================================
    // NLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O1nsp{g, P1Tnsp{nf}, IntEps};
        const Operator O1nsm{g, P1Tnsm{nf}, IntEps};
        const Operator O1ps {g, P1Tps{nf},  IntEps};
        const Operator O1qg {g, P1Tqg{nf},  IntEps};
        const Operator O1gq {g, P1Tgq{nf},  IntEps};
        const Operator O1gg {g, P1Tgg{nf},  IntEps};
        const Operator O1qq = O1nsp + O1ps;
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O1nsp});
        OM.insert({EvolutionBasisQCD::PNSM, O1nsm});
        OM.insert({EvolutionBasisQCD::PNSV, O1nsm});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O1qq});
        OM.insert({EvolutionBasisQCD::PQG,                O1qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O1gq});
        OM.insert({EvolutionBasisQCD::PGG,                O1gg});
        OpMapNLO.insert({nf, OM});
      }

    // ===============================================================
    // NNLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNNLO;
    const Operator APS2Hq0  {g, ATPS2Hq_0{},   IntEps};
    const Operator APS2HqL  {g, ATPS2Hq_L{},   IntEps};
    const Operator APS2HqL2 {g, ATPS2Hq_L2{},  IntEps};
    const Operator ANS2qqH0 {g, ATNS2qqH_0{},  IntEps};
    const Operator ANS2qqHL {g, ATNS2qqH_L{},  IntEps};
    const Operator ANS2qqHL2{g, ATNS2qqH_L2{}, IntEps};
    const Operator AS2Hg0   {g, ATS2Hg_0{},    IntEps};
    const Operator AS2HgL   {g, ATS2Hg_L{},    IntEps};
    const Operator AS2HgL2  {g, ATS2Hg_L2{},   IntEps};
    const Operator AS2gqH0  {g, ATS2gqH_0{},   IntEps};
    const Operator AS2gqHL  {g, ATS2gqH_L{},   IntEps};
    const Operator AS2gqHL2 {g, ATS2gqH_L2{},  IntEps};
    const Operator AS2ggH0  {g, ATS2ggH_0{},   IntEps};
    const Operator AS2ggHL  {g, ATS2ggH_L{},   IntEps};
    const Operator AS2ggHL2 {g, ATS2ggH_L2{},  IntEps};
    const Operator AS2qH0   {g, ATS2qH_0{},    IntEps};
    const Operator AS2qHL   {g, ATS2qH_L{},    IntEps};
    const Operator AS2qHL2  {g, ATS2qH_L2{},   IntEps};
    const Operator AS2HHb0  {g, ATS2HHb_0{},   IntEps};
    const Operator AS2HHbL  {g, ATS2HHb_L{},   IntEps};
    const Operator AS2HHbL2 {g, ATS2HHb_L2{},  IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const double lnk  = LogKth[nf];
        const double lnk2 = lnk * lnk;
        const Operator AS2gH0  {g, ATS2gH_0{nf},  IntEps};
        const Operator AS2gHL  {g, ATS2gH_L{nf},  IntEps};
        const Operator AS2gHL2 {g, ATS2gH_L2{nf}, IntEps};
        const Operator AS2HH0  {g, ATS2HH_0{nf},  IntEps};
        const Operator AS2HHL  {g, ATS2HH_L{nf},  IntEps};
        const Operator AS2HHL2 {g, ATS2HH_L2{nf}, IntEps};
        const Operator APS2Hq  = APS2Hq0  + lnk * APS2HqL  + lnk2 * APS2HqL2;
        const Operator ANS2qqH = ANS2qqH0 + lnk * ANS2qqHL + lnk2 * ANS2qqHL2;
        const Operator AS2Hg   = AS2Hg0   + lnk * AS2HgL   + lnk2 * AS2HgL2;
        const Operator AS2gqH  = AS2gqH0  + lnk * AS2gqHL  + lnk2 * AS2gqHL2;
        const Operator AS2ggH  = AS2ggH0  + lnk * AS2ggHL  + lnk2 * AS2ggHL2;
        const Operator AS2qH   = AS2qH0   + lnk * AS2qHL   + lnk2 * AS2qHL2;
        const Operator AS2gH   = AS2gH0   + lnk * AS2gHL   + lnk2 * AS2gHL2;
        const Operator AS2HH   = AS2HH0 + AS2HHb0 + lnk * ( AS2HHL + AS2HHbL ) + lnk2 * ( AS2HHL2 + AS2HHbL2 );
        const Operator AS2qqH  = ANS2qqH + APS2Hq;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS2ggH});
        OM.insert({MatchingBasisQCD::M2,  AS2gH + nf * AS2gqH});
        OM.insert({MatchingBasisQCD::M3,  AS2gH - AS2gqH});
        OM.insert({MatchingBasisQCD::M4,  AS2Hg});
        OM.insert({MatchingBasisQCD::M5,  AS2HH + nf * ( AS2qH + AS2qqH )});
        OM.insert({MatchingBasisQCD::M6,  AS2HH + nf * AS2qH - AS2qqH});
        OM.insert({MatchingBasisQCD::M7,  ANS2qqH});
        OM.insert({MatchingBasisQCD::M8,  AS2Hg});
        OM.insert({MatchingBasisQCD::M9,  AS2HH + nf * ( AS2qH + AS2qqH )});
        OM.insert({MatchingBasisQCD::M10, ANS2qqH});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, AS2qH});
        MatchNNLO.insert({nf, OM});
      }

    // Auxiliary NNLO contributions to be used for backward
    // matching. They are essentially the square of the NLO matching
    // matrix. They are labelled with perturbative order -2.
    std::map<int, std::map<int, Operator>> MatchNNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg   = AS1Hg0 + LogKth[nf] * AS1HgL;
        const Operator AS1ggH  =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH   =          LogKth[nf] * AS1gHL;
        const Operator AS1HH   = AS1HH0 + LogKth[nf] * AS1HHL;
        const Operator AS1Hg2  = AS1Hg  * AS1ggH + AS1HH * AS1Hg;
        const Operator AS1ggH2 = AS1ggH * AS1ggH + AS1gH * AS1Hg;
        const Operator AS1gH2  = AS1ggH * AS1gH  + AS1gH * AS1HH;
        const Operator AS1HH2  = AS1Hg  * AS1gH  + AS1HH * AS1HH;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS1ggH2});
        OM.insert({MatchingBasisQCD::M2,  AS1gH2});
        OM.insert({MatchingBasisQCD::M3,  AS1gH2});
        OM.insert({MatchingBasisQCD::M4,  AS1Hg2});
        OM.insert({MatchingBasisQCD::M5,  AS1HH2});
        OM.insert({MatchingBasisQCD::M6,  AS1HH2});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  AS1Hg2});
        OM.insert({MatchingBasisQCD::M9,  AS1HH2});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NNLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O2nsp{g, P2Tnsp{nf}, IntEps};
        const Operator O2nsm{g, P2Tnsm{nf}, IntEps};
        const Operator O2nss{g, P2Tnss{nf}, IntEps};
        const Operator O2ps {g, P2Tps{nf},  IntEps};
        const Operator O2qg {g, P2Tqg{nf},  IntEps};
        const Operator O2gq {g, P2Tgq{nf},  IntEps};
        const Operator O2gg {g, P2Tgg{nf},  IntEps};
        const Operator O2qq  = O2nsp + O2ps;
        const Operator O2nsv = O2nsm + O2nss;
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O2nsp});
        OM.insert({EvolutionBasisQCD::PNSM, O2nsm});
        OM.insert({EvolutionBasisQCD::PNSV, O2nsv});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O2qq});
        OM.insert({EvolutionBasisQCD::PQG,                O2qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O2gq});
        OM.insert({EvolutionBasisQCD::PGG,                O2gg});
        OpMapNNLO.insert({nf, OM});
      }

    // Define object of the structure containing the DglapObjects
    std::map<int, DglapObjects> DglapObj;

    // Allocate convolution maps for evolution and matching, and set
    // of operators.
    for (int nf = nfi; nf <= nff; nf++)
      {
        DglapObjects obj;
        obj.Threshold = (nf > 0 ? Thresholds[nf - 1] : 0);
        if (OpEvol)
          {
            std::map<int, Operator> MapUnity;
            for (auto const& coord : Gkj)
              MapUnity.insert({coord.second, (coord.first.first == coord.first.second ? Id : Zero)});
            obj.UnitySet = Set<Operator> {EvolutionOperatorBasisQCD{nf}, MapUnity};
            obj.SplittingFunctions.insert({ 0, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNNLOb.at(nf)}});
          }
        else
          {
            obj.SplittingFunctions.insert({ 0, Set<Operator>{EvolutionBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{EvolutionBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{EvolutionBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{MatchingBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{MatchingBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{MatchingBasisQCD{nf}, MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{MatchingBasisQCD{nf}, MatchNNLOb.at(nf)}});
          }
        DglapObj.insert({nf, obj});
      }
    t.stop();

    return DglapObj;
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDT(Grid                const& g,
                                                         std::vector<double> const& Thresholds,
                                                         bool                const& OpEvol,
                                                         double              const& IntEps)
  {
    return InitializeDglapObjectsQCDT(g, Thresholds, Thresholds, OpEvol, IntEps);
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDTPhys(Grid                const& g,
                                                             std::vector<double> const& Masses,
                                                             std::vector<double> const& Thresholds,
                                                             bool                const& OpEvol,
                                                             double              const& IntEps)
  {
    report("Initializing DglapObjects for time-like QCD unpolarised evolution (using the physical basis)... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // Compute logs of muth2 / m2 needed for the matching
    // conditions. Push a zero at last to extend the vector but that
    // entry will never be effectively used in the evolution.
    std::vector<double> LogKth;
    for (int im = 0; im < (int) Thresholds.size(); im++)
      if (Thresholds[im] < eps12 || Masses[im] < eps12)
        LogKth.push_back(0);
      else
        LogKth.push_back(2 * log( Thresholds[im] / Masses[im] ));
    LogKth.push_back(0);

    // Allocate needed operators (matching conditions and splitting
    // functions). By now the code is fast enough to precompute
    // everything at all available perturbative orders and the current
    // perturbative order is accounted for only when the actual
    // splitting functions and matching conditions (lambda) functions
    // are defined.
    // ===============================================================
    // LO matching conditions
    std::map<int, Operator> MatchLO;
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};
    MatchLO.insert({PhysicalMatchingBasisQCD::ONE,   Id});
    MatchLO.insert({PhysicalMatchingBasisQCD::KGG,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KGL,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KGH,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLL,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KHG,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KHL,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KHH,   Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLLm,  Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
    MatchLO.insert({PhysicalMatchingBasisQCD::KLH,   Zero});

    // ===============================================================
    // LO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapLO;
    const Operator O0ns{g, P0Tns{}, IntEps};
    const Operator O0gq{g, P0Tgq{}, IntEps};
    const Operator O0qg{g, P0Tqg{1}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O0gg{g, P0Tgg{nf}, IntEps};
        std::map<int, Operator> OM;
        OM.insert({PhysicalBasisQCD::PNV, O0ns});
        OM.insert({PhysicalBasisQCD::PPV, Zero});
        OM.insert({PhysicalBasisQCD::PNS, O0ns});
        OM.insert({PhysicalBasisQCD::PPS, Zero});
        OM.insert({PhysicalBasisQCD::PQG, O0qg});
        OM.insert({PhysicalBasisQCD::PGQ, O0gq});
        OM.insert({PhysicalBasisQCD::PGG, O0gg});
        OpMapLO.insert({nf, OM});
      }

    // ===============================================================
    // NLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNLO;
    const Operator AS1Hg0 {g, ATS1Hg_0{},  IntEps};
    const Operator AS1HgL {g, ATS1Hg_L{},  IntEps};
    const Operator AS1ggHL{g, ATS1ggH_L{}, IntEps};
    const Operator AS1gHL {g, ATS1gH_L{},  IntEps};
    const Operator AS1HH0 {g, ATS1HH_0{},  IntEps};
    const Operator AS1HHL {g, ATS1HH_L{},  IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg  = AS1Hg0 + LogKth[nf] * AS1HgL;
        const Operator AS1ggH =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH  =          LogKth[nf] * AS1gHL;
        const Operator AS1HH  = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGG,   AS1ggH});
        OM.insert({PhysicalMatchingBasisQCD::KGL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGH,   AS1gH});
        OM.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHG,   AS1Hg});
        OM.insert({PhysicalMatchingBasisQCD::KHL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHH,   AS1HH});
        OM.insert({PhysicalMatchingBasisQCD::KLLm,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLH,   Zero});
        MatchNLO.insert({nf, OM});
      }

    // ===============================================================
    // NLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O1nsp{g, P1Tnsp{nf}, IntEps};
        const Operator O1nsm{g, P1Tnsm{nf}, IntEps};
        const Operator O1ps {g, P1Tps{nf},  IntEps};
        const Operator O1qg {g, P1Tqg{nf},  IntEps};
        const Operator O1gq {g, P1Tgq{nf},  IntEps};
        const Operator O1gg {g, P1Tgg{nf},  IntEps};
        std::map<int, Operator> OM;
        OM.insert({PhysicalBasisQCD::PNV, O1nsm});
        OM.insert({PhysicalBasisQCD::PPV, Zero});
        OM.insert({PhysicalBasisQCD::PNS, O1nsp + O1ps / nf});
        OM.insert({PhysicalBasisQCD::PPS, O1ps / nf});
        OM.insert({PhysicalBasisQCD::PQG, O1qg / nf});
        OM.insert({PhysicalBasisQCD::PGQ, O1gq});
        OM.insert({PhysicalBasisQCD::PGG, O1gg});
        OpMapNLO.insert({nf, OM});
      }

    // ===============================================================
    // NNLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNNLO;
    const Operator APS2Hq0  {g, ATPS2Hq_0{},   IntEps};
    const Operator APS2HqL  {g, ATPS2Hq_L{},   IntEps};
    const Operator APS2HqL2 {g, ATPS2Hq_L2{},  IntEps};
    const Operator ANS2qqH0 {g, ATNS2qqH_0{},  IntEps};
    const Operator ANS2qqHL {g, ATNS2qqH_L{},  IntEps};
    const Operator ANS2qqHL2{g, ATNS2qqH_L2{}, IntEps};
    const Operator AS2Hg0   {g, ATS2Hg_0{},    IntEps};
    const Operator AS2HgL   {g, ATS2Hg_L{},    IntEps};
    const Operator AS2HgL2  {g, ATS2Hg_L2{},   IntEps};
    const Operator AS2gqH0  {g, ATS2gqH_0{},   IntEps};
    const Operator AS2gqHL  {g, ATS2gqH_L{},   IntEps};
    const Operator AS2gqHL2 {g, ATS2gqH_L2{},  IntEps};
    const Operator AS2ggH0  {g, ATS2ggH_0{},   IntEps};
    const Operator AS2ggHL  {g, ATS2ggH_L{},   IntEps};
    const Operator AS2ggHL2 {g, ATS2ggH_L2{},  IntEps};
    const Operator AS2qH0   {g, ATS2qH_0{},    IntEps};
    const Operator AS2qHL   {g, ATS2qH_L{},    IntEps};
    const Operator AS2qHL2  {g, ATS2qH_L2{},   IntEps};
    const Operator AS2HHb0  {g, ATS2HHb_0{},   IntEps};
    const Operator AS2HHbL  {g, ATS2HHb_L{},   IntEps};
    const Operator AS2HHbL2 {g, ATS2HHb_L2{},  IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const double lnk  = LogKth[nf];
        const double lnk2 = lnk * lnk;
        const Operator AS2gH0  {g, ATS2gH_0{nf},  IntEps};
        const Operator AS2gHL  {g, ATS2gH_L{nf},  IntEps};
        const Operator AS2gHL2 {g, ATS2gH_L2{nf}, IntEps};
        const Operator AS2HH0  {g, ATS2HH_0{nf},  IntEps};
        const Operator AS2HHL  {g, ATS2HH_L{nf},  IntEps};
        const Operator AS2HHL2 {g, ATS2HH_L2{nf}, IntEps};
        const Operator APS2Hq  = APS2Hq0  + lnk * APS2HqL  + lnk2 * APS2HqL2;
        const Operator ANS2qqH = ANS2qqH0 + lnk * ANS2qqHL + lnk2 * ANS2qqHL2;
        const Operator AS2Hg   = AS2Hg0   + lnk * AS2HgL   + lnk2 * AS2HgL2;
        const Operator AS2gqH  = AS2gqH0  + lnk * AS2gqHL  + lnk2 * AS2gqHL2;
        const Operator AS2ggH  = AS2ggH0  + lnk * AS2ggHL  + lnk2 * AS2ggHL2;
        const Operator AS2qH   = AS2qH0   + lnk * AS2qHL   + lnk2 * AS2qHL2;
        const Operator AS2gH   = AS2gH0   + lnk * AS2gHL   + lnk2 * AS2gHL2;
        const Operator AS2HH   = AS2HH0 + AS2HHb0 + lnk * ( AS2HHL + AS2HHbL ) + lnk2 * ( AS2HHL2 + AS2HHbL2 );
        std::map<int, Operator> OM;
        OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGG,   AS2ggH});
        OM.insert({PhysicalMatchingBasisQCD::KGL,   AS2gqH});
        OM.insert({PhysicalMatchingBasisQCD::KGH,   AS2gH});
        OM.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLL,   ANS2qqH});
        OM.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHG,   AS2Hg});
        OM.insert({PhysicalMatchingBasisQCD::KHL,   APS2Hq});
        OM.insert({PhysicalMatchingBasisQCD::KHH,   AS2HH});
        OM.insert({PhysicalMatchingBasisQCD::KLLm,  ANS2qqH});
        OM.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLH,   AS2qH});
        MatchNNLO.insert({nf, OM});
      }

    // Auxiliary NNLO contributions to be used for backward
    // matching. They are essentially the square of the NLO matching
    // matrix. They are labelled with perturbative order -2.
    std::map<int, std::map<int, Operator>> MatchNNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg   = AS1Hg0 + LogKth[nf] * AS1HgL;
        const Operator AS1ggH  =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH   =          LogKth[nf] * AS1gHL;
        const Operator AS1HH   = AS1HH0 + LogKth[nf] * AS1HHL;
        const Operator AS1Hg2  = AS1Hg  * AS1ggH + AS1HH * AS1Hg;
        const Operator AS1ggH2 = AS1ggH * AS1ggH + AS1gH * AS1Hg;
        const Operator AS1gH2  = AS1ggH * AS1gH  + AS1gH * AS1HH;
        const Operator AS1HH2  = AS1Hg  * AS1gH  + AS1HH * AS1HH;
        std::map<int, Operator> OM;
        OM.insert({PhysicalMatchingBasisQCD::ONE,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGG,   AS1ggH2});
        OM.insert({PhysicalMatchingBasisQCD::KGL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KGH,   AS1gH2});
        OM.insert({PhysicalMatchingBasisQCD::KLG,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLP,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHG,   AS1Hg2});
        OM.insert({PhysicalMatchingBasisQCD::KHL,   Zero});
        OM.insert({PhysicalMatchingBasisQCD::KHH,   AS1HH2});
        OM.insert({PhysicalMatchingBasisQCD::KLLm,  Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLLPm, Zero});
        OM.insert({PhysicalMatchingBasisQCD::KLH,   Zero});
        MatchNNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NNLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O2nsp{g, P2Tnsp{nf}, IntEps};
        const Operator O2nsm{g, P2Tnsm{nf}, IntEps};
        const Operator O2nss{g, P2Tnss{nf}, IntEps};
        const Operator O2ps {g, P2Tps{nf},  IntEps};
        const Operator O2qg {g, P2Tqg{nf},  IntEps};
        const Operator O2gq {g, P2Tgq{nf},  IntEps};
        const Operator O2gg {g, P2Tgg{nf},  IntEps};
        std::map<int, Operator> OM;
        OM.insert({PhysicalBasisQCD::PNV, O2nsm + O2nss / nf});
        OM.insert({PhysicalBasisQCD::PPV, O2nss / nf});
        OM.insert({PhysicalBasisQCD::PNS, O2nsp + O2ps / nf});
        OM.insert({PhysicalBasisQCD::PPS, O2ps / nf});
        OM.insert({PhysicalBasisQCD::PQG, O2qg / nf});
        OM.insert({PhysicalBasisQCD::PGQ, O2gq});
        OM.insert({PhysicalBasisQCD::PGG, O2gg});
        OpMapNNLO.insert({nf, OM});
      }

    // Define object of the structure containing the DglapObjects
    std::map<int, DglapObjects> DglapObj;

    // Allocate convolution maps for evolution and matching, and set
    // of operators.
    for (int nf = nfi; nf <= nff; nf++)
      {
        DglapObjects obj;
        obj.Threshold = (nf > 0 ? Thresholds[nf - 1] : 0);
        if (OpEvol)
          {
            std::map<int, Operator> MapUnity;
            for (auto const& coord : GkjPhys)
              MapUnity.insert({coord.second, (coord.first.first == coord.first.second ? Id : Zero)});
            obj.UnitySet = Set<Operator> {PhysicalOperatorBasisQCD{nf}, MapUnity};
            obj.SplittingFunctions.insert({ 0, Set<Operator>{PhysicalOperatorBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{PhysicalOperatorBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{PhysicalOperatorBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{PhysicalMatchingOperatorBasisQCD{nf}, MatchNNLOb.at(nf)}});
          }
        else
          {
            obj.SplittingFunctions.insert({ 0, Set<Operator>{PhysicalBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({ 1, Set<Operator>{PhysicalBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.SplittingFunctions.insert({ 2, Set<Operator>{PhysicalBasisQCD{nf}, OpMapNNLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({ 1, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({ 2, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNNLO.at(nf)}});
            obj.MatchingConditions.insert({-2, Set<Operator>{PhysicalMatchingBasisQCD{nf}, MatchNNLOb.at(nf)}});
          }
        DglapObj.insert({nf, obj});
      }
    t.stop();

    return DglapObj;
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDTPhys(Grid                const& g,
                                                             std::vector<double> const& Thresholds,
                                                             bool                const& OpEvol,
                                                             double              const& IntEps)
  {
    return InitializeDglapObjectsQCDTPhys(g, Thresholds, Thresholds, OpEvol, IntEps);
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDTpol(Grid                const& g,
                                                            std::vector<double> const& Masses,
                                                            std::vector<double> const& Thresholds,
                                                            bool                const& OpEvol,
                                                            double              const& IntEps)
  {
    report("Initializing DglapObjects for time-like QCD longitudinally polarised evolution... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // Compute logs of muth2 / m2 needed for the matching
    // conditions. Push a zero at last to extend the vector but that
    // entry will never be effectively used in the evolution.
    std::vector<double> LogKth;
    for (int im = 0; im < (int) Thresholds.size(); im++)
      if (Thresholds[im] < eps12 || Masses[im] < eps12)
        LogKth.push_back(0);
      else
        LogKth.push_back(2 * log( Thresholds[im] / Masses[im] ));
    LogKth.push_back(0);

    // Allocate needed operators (matching conditions and splitting
    // functions). By now the code is fast enough to precompute
    // everything at all available perturbative orders and the current
    // perturbative order is accounted for only when the actual
    // splitting functions and matching conditions (lambda) functions
    // are defined.
    // ===============================================================
    // LO matching conditions
    std::map<int, Operator> MatchLO;
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};
    MatchLO.insert({MatchingBasisQCD::M0,  Id});
    MatchLO.insert({MatchingBasisQCD::M1,  Zero});
    MatchLO.insert({MatchingBasisQCD::M2,  Zero});
    MatchLO.insert({MatchingBasisQCD::M3,  Zero});
    MatchLO.insert({MatchingBasisQCD::M4,  Zero});
    MatchLO.insert({MatchingBasisQCD::M5,  Zero});
    MatchLO.insert({MatchingBasisQCD::M6,  Zero});
    MatchLO.insert({MatchingBasisQCD::M7,  Zero});
    MatchLO.insert({MatchingBasisQCD::M8,  Zero});
    MatchLO.insert({MatchingBasisQCD::M9,  Zero});
    MatchLO.insert({MatchingBasisQCD::M10, Zero});
    MatchLO.insert({MatchingBasisQCD::M11, Zero});
    MatchLO.insert({MatchingBasisQCD::M12, Zero});

    // ===============================================================
    // LO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapLO;
    const Operator O0ns{g, P0Tpolns{}, IntEps};
    const Operator O0gq{g, P0Tpolgq{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O0qg{g, P0Tpolqg{nf}, IntEps};
        const Operator O0gg{g, P0Tpolgg{nf}, IntEps};
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O0ns});
        OM.insert({EvolutionBasisQCD::PNSM, O0ns});
        OM.insert({EvolutionBasisQCD::PNSV, O0ns});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O0ns});
        OM.insert({EvolutionBasisQCD::PQG,                O0qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O0gq});
        OM.insert({EvolutionBasisQCD::PGG,                O0gg});
        OpMapLO.insert({nf, OM});
      }

    // Define object of the structure containing the DglapObjects
    std::map<int, DglapObjects> DglapObj;

    // Allocate convolution maps for evolution and matching, and set
    // of operators.
    for (int nf = nfi; nf <= nff; nf++)
      {
        DglapObjects obj;
        obj.Threshold = (nf > 0 ? Thresholds[nf - 1] : 0);
        if (OpEvol)
          {
            std::map<int, Operator> MapUnity;
            for (auto const& coord : Gkj)
              MapUnity.insert({coord.second, (coord.first.first == coord.first.second ? Id : Zero)});
            obj.UnitySet = Set<Operator> {EvolutionOperatorBasisQCD{nf}, MapUnity};
            obj.SplittingFunctions.insert({ 0, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchLO}});
          }
        else
          {
            obj.SplittingFunctions.insert({ 0, Set<Operator>{EvolutionBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.MatchingConditions.insert({ 0, Set<Operator>{MatchingBasisQCD{nf}, MatchLO}});
          }
        DglapObj.insert({nf, obj});
      }
    t.stop();

    return DglapObj;
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDTpol(Grid                const& g,
                                                            std::vector<double> const& Thresholds,
                                                            bool                const& OpEvol,
                                                            double              const& IntEps)
  {
    return InitializeDglapObjectsQCDTpol(g, Thresholds, Thresholds, OpEvol, IntEps);
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDtrans(Grid                const& g,
                                                             std::vector<double> const& Masses,
                                                             std::vector<double> const& Thresholds,
                                                             bool                const& OpEvol,
                                                             double              const& IntEps)
  {
    report("Initializing DglapObjects for space-like QCD transversely polarised evolution... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // Compute logs of muth2 / m2 needed for the matching conditions
    // (not possible for transversities yet). Push a zero at last to
    // extend the vector but that entry will never be effectively used
    // in the evolution.
    std::vector<double> LogKth;
    for (int im = 0; im < (int) Thresholds.size(); im++)
      if (Thresholds[im] < eps12 || Masses[im] < eps12)
        LogKth.push_back(0);
      else
        LogKth.push_back(2 * log( Thresholds[im] / Masses[im] ));
    LogKth.push_back(0);

    // Allocate needed operators (matching conditions and splitting
    // functions). By now the code is fast enough to precompute
    // everything at all available perturbative orders and the current
    // perturbative order is accounted for only when the actual
    // splitting functions and matching conditions (lambda) functions
    // are defined.
    // ===============================================================
    // LO matching conditions
    std::map<int, Operator> MatchLO;
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};
    MatchLO.insert({MatchingBasisQCD::M0,  Id});
    MatchLO.insert({MatchingBasisQCD::M1,  Zero});
    MatchLO.insert({MatchingBasisQCD::M2,  Zero});
    MatchLO.insert({MatchingBasisQCD::M3,  Zero});
    MatchLO.insert({MatchingBasisQCD::M4,  Zero});
    MatchLO.insert({MatchingBasisQCD::M5,  Zero});
    MatchLO.insert({MatchingBasisQCD::M6,  Zero});
    MatchLO.insert({MatchingBasisQCD::M7,  Zero});
    MatchLO.insert({MatchingBasisQCD::M8,  Zero});
    MatchLO.insert({MatchingBasisQCD::M9,  Zero});
    MatchLO.insert({MatchingBasisQCD::M10, Zero});
    MatchLO.insert({MatchingBasisQCD::M11, Zero});
    MatchLO.insert({MatchingBasisQCD::M12, Zero});

    // ===============================================================
    // LO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapLO;
    const Operator O0ns{g, P0transns{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O0gg{g, P0transgg{nf}, IntEps};
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O0ns});
        OM.insert({EvolutionBasisQCD::PNSM, O0ns});
        OM.insert({EvolutionBasisQCD::PNSV, O0ns});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O0ns});
        OM.insert({EvolutionBasisQCD::PQG,                Zero});
        OM.insert({EvolutionBasisQCD::PGQ,                Zero});
        OM.insert({EvolutionBasisQCD::PGG,                O0gg});
        OpMapLO.insert({nf, OM});
      }

    // ===============================================================
    // NLO Matching conditions (Null)
    std::map<int, Operator> MatchNLO;
    for (int i = MatchingBasisQCD::M0; i <= MatchingBasisQCD::M12; i++)
      MatchNLO.insert({i, Zero});

    // ===============================================================
    // NLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O1nsp{g, P1transnsp{nf}, IntEps};
        const Operator O1nsm{g, P1transnsm{nf}, IntEps};
        const Operator O1gg {g, P0transgg{nf},  IntEps};
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O1nsp});
        OM.insert({EvolutionBasisQCD::PNSM, O1nsm});
        OM.insert({EvolutionBasisQCD::PNSV, O1nsm});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O1nsp});
        OM.insert({EvolutionBasisQCD::PQG,                Zero});
        OM.insert({EvolutionBasisQCD::PGQ,                Zero});
        OM.insert({EvolutionBasisQCD::PGG,                O1gg});
        OpMapNLO.insert({nf, OM});
      }

    // Define object of the structure containing the DglapObjects
    std::map<int, DglapObjects> DglapObj;

    // Allocate convolution maps for evolution and matching, and set
    // of operators.
    for (int nf = nfi; nf <= nff; nf++)
      {
        DglapObjects obj;
        obj.Threshold = (nf > 0 ? Thresholds[nf - 1] : 0);
        if (OpEvol)
          {
            std::map<int, Operator> MapUnity;
            for (auto const& coord : Gkj)
              MapUnity.insert({coord.second, (coord.first.first == coord.first.second ? Id : Zero)});
            obj.UnitySet = Set<Operator> {EvolutionOperatorBasisQCD{nf}, MapUnity};
            obj.SplittingFunctions.insert({0, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({1, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.MatchingConditions.insert({0, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({1, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNLO}});
          }
        else
          {
            obj.SplittingFunctions.insert({0, Set<Operator>{EvolutionBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({1, Set<Operator>{EvolutionBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.MatchingConditions.insert({0, Set<Operator>{MatchingBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({1, Set<Operator>{MatchingBasisQCD{nf}, MatchNLO}});
          }
        DglapObj.insert({nf, obj});
      }
    t.stop();

    return DglapObj;
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDtrans(Grid                const& g,
                                                             std::vector<double> const& Thresholds,
                                                             bool                const& OpEvol,
                                                             double              const& IntEps)
  {
    return InitializeDglapObjectsQCDtrans(g, Thresholds, Thresholds, OpEvol, IntEps);
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDTtrans(Grid                const& g,
                                                              std::vector<double> const& Masses,
                                                              std::vector<double> const& Thresholds,
                                                              bool                const& OpEvol,
                                                              double              const& IntEps)
  {
    report("Initializing DglapObjects for time-like QCD transversely polarised evolution... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // Compute logs of muth2 / m2 needed for the matching conditions
    // (not possible for transversities yet). Push a zero at last to
    // extend the vector but that entry will never be effectively used
    // in the evolution.
    std::vector<double> LogKth;
    for (int im = 0; im < (int) Thresholds.size(); im++)
      if (Thresholds[im] < eps12 || Masses[im] < eps12)
        LogKth.push_back(0);
      else
        LogKth.push_back(2 * log( Thresholds[im] / Masses[im] ));
    LogKth.push_back(0);

    // Allocate needed operators (matching conditions and splitting
    // functions). By now the code is fast enough to precompute
    // everything at all available perturbative orders and the current
    // perturbative order is accounted for only when the actual
    // splitting functions and matching conditions (lambda) functions
    // are defined.
    // ===============================================================
    // LO matching conditions
    std::map<int, Operator> MatchLO;
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};
    MatchLO.insert({MatchingBasisQCD::M0,  Id});
    MatchLO.insert({MatchingBasisQCD::M1,  Zero});
    MatchLO.insert({MatchingBasisQCD::M2,  Zero});
    MatchLO.insert({MatchingBasisQCD::M3,  Zero});
    MatchLO.insert({MatchingBasisQCD::M4,  Zero});
    MatchLO.insert({MatchingBasisQCD::M5,  Zero});
    MatchLO.insert({MatchingBasisQCD::M6,  Zero});
    MatchLO.insert({MatchingBasisQCD::M7,  Zero});
    MatchLO.insert({MatchingBasisQCD::M8,  Zero});
    MatchLO.insert({MatchingBasisQCD::M9,  Zero});
    MatchLO.insert({MatchingBasisQCD::M11, Zero});
    MatchLO.insert({MatchingBasisQCD::M12, Zero});

    // ===============================================================
    // LO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapLO;
    const Operator O0ns{g, P0Ttransns{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O0ns});
        OM.insert({EvolutionBasisQCD::PNSM, O0ns});
        OM.insert({EvolutionBasisQCD::PNSV, O0ns});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O0ns});
        OM.insert({EvolutionBasisQCD::PQG,                Zero});
        OM.insert({EvolutionBasisQCD::PGQ,                Zero});
        OM.insert({EvolutionBasisQCD::PGG,                Zero});
        OpMapLO.insert({nf, OM});
      }

    // ===============================================================
    // NLO Matching conditions (Null)
    std::map<int, Operator> MatchNLO;
    for (int i = MatchingBasisQCD::M0; i <= MatchingBasisQCD::M12; i++)
      MatchNLO.insert({i, Zero});

    // ===============================================================
    // NLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNLO;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O1nsp{g, P1Ttransnsp{nf}, IntEps};
        const Operator O1nsm{g, P1Ttransnsm{nf}, IntEps};
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O1nsp});
        OM.insert({EvolutionBasisQCD::PNSM, O1nsm});
        OM.insert({EvolutionBasisQCD::PNSV, O1nsm});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O1nsp});
        OM.insert({EvolutionBasisQCD::PQG,                Zero});
        OM.insert({EvolutionBasisQCD::PGQ,                Zero});
        OM.insert({EvolutionBasisQCD::PGG,                Zero});
        OpMapNLO.insert({nf, OM});
      }

    // Define object of the structure containing the DglapObjects
    std::map<int, DglapObjects> DglapObj;

    // Allocate convolution maps for evolution and matching, and set
    // of operators.
    for (int nf = nfi; nf <= nff; nf++)
      {
        DglapObjects obj;
        obj.Threshold = (nf > 0 ? Thresholds[nf - 1] : 0);
        if (OpEvol)
          {
            std::map<int, Operator> MapUnity;
            for (auto const& coord : Gkj)
              MapUnity.insert({coord.second, (coord.first.first == coord.first.second ? Id : Zero)});
            obj.UnitySet = Set<Operator> {EvolutionOperatorBasisQCD{nf}, MapUnity};
            obj.SplittingFunctions.insert({0, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({1, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.MatchingConditions.insert({0, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({1, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNLO}});
          }
        else
          {
            obj.SplittingFunctions.insert({0, Set<Operator>{EvolutionBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({1, Set<Operator>{EvolutionBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.MatchingConditions.insert({0, Set<Operator>{MatchingBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({1, Set<Operator>{MatchingBasisQCD{nf}, MatchNLO}});
          }
        DglapObj.insert({nf, obj});
      }
    t.stop();

    return DglapObj;
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDTtrans(Grid                const& g,
                                                              std::vector<double> const& Thresholds,
                                                              bool                const& OpEvol,
                                                              double              const& IntEps)
  {
    return InitializeDglapObjectsQCDTtrans(g, Thresholds, Thresholds, OpEvol, IntEps);
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDKrk(Grid                const& g,
                                                           std::vector<double> const& Masses,
                                                           std::vector<double> const& Thresholds,
                                                           bool                const& OpEvol,
                                                           double              const& IntEps)
  {
    report("Initializing DglapObjects for space-like QCD unpolarised evolution in the Krk scheme... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // Compute logs of muth2 / m2 needed for the matching
    // conditions. Push a zero at last to extend the vector but that
    // entry will never be effectively used in the evolution.
    std::vector<double> LogKth;
    for (int im = 0; im < (int) Thresholds.size(); im++)
      if (Thresholds[im] < eps12 || Masses[im] < eps12)
        LogKth.push_back(0);
      else
        LogKth.push_back(2 * log( Thresholds[im] / Masses[im] ));
    LogKth.push_back(0);

    // Allocate needed operators (matching conditions and splitting
    // functions). By now the code is fast enough to precompute
    // everything at all available perturbative orders and the current
    // perturbative order is accounted for only when the actual
    // splitting functions and matching conditions (lambda) functions
    // are defined.
    // ===============================================================
    // LO matching conditions
    std::map<int, Operator> MatchLO;
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};
    MatchLO.insert({MatchingBasisQCD::M0,  Id});
    MatchLO.insert({MatchingBasisQCD::M1,  Zero});
    MatchLO.insert({MatchingBasisQCD::M2,  Zero});
    MatchLO.insert({MatchingBasisQCD::M3,  Zero});
    MatchLO.insert({MatchingBasisQCD::M4,  Zero});
    MatchLO.insert({MatchingBasisQCD::M5,  Zero});
    MatchLO.insert({MatchingBasisQCD::M6,  Zero});
    MatchLO.insert({MatchingBasisQCD::M7,  Zero});
    MatchLO.insert({MatchingBasisQCD::M8,  Zero});
    MatchLO.insert({MatchingBasisQCD::M9,  Zero});
    MatchLO.insert({MatchingBasisQCD::M10, Zero});
    MatchLO.insert({MatchingBasisQCD::M11, Zero});
    MatchLO.insert({MatchingBasisQCD::M12, Zero});

    // ===============================================================
    // LO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapLO;
    const Operator O0ns{g, P0ns{}, IntEps};
    const Operator O0gq{g, P0gq{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O0qg{g, P0qg{nf}, IntEps};
        const Operator O0gg{g, P0gg{nf}, IntEps};
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O0ns});
        OM.insert({EvolutionBasisQCD::PNSM, O0ns});
        OM.insert({EvolutionBasisQCD::PNSV, O0ns});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O0ns});
        OM.insert({EvolutionBasisQCD::PQG,                O0qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O0gq});
        OM.insert({EvolutionBasisQCD::PGG,                O0gg});
        OpMapLO.insert({nf, OM});
      }

    // ===============================================================
    // NLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNLO;
    const Operator AS1HgL {g, AS1Hg_L{},  IntEps};
    const Operator AS1ggHL{g, AS1ggH_L{}, IntEps};
    const Operator AS1gH0 {g, AS1gH_0{},  IntEps};
    const Operator AS1gHL {g, AS1gH_L{},  IntEps};
    const Operator AS1HH0 {g, AS1HH_0{},  IntEps};
    const Operator AS1HHL {g, AS1HH_L{},  IntEps};
    const Operator K1qg   {g, K1qgKrk{},  IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg  =          LogKth[nf] * AS1HgL;
        const Operator AS1ggH =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH  = AS1gH0 + LogKth[nf] * AS1gHL;
        const Operator AS1HH  = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS1ggH + ( 59. / 18. * TR ) * Id});
        OM.insert({MatchingBasisQCD::M2,  AS1gH});
        OM.insert({MatchingBasisQCD::M3,  AS1gH});
        OM.insert({MatchingBasisQCD::M4,  AS1Hg + 2 * K1qg});
        OM.insert({MatchingBasisQCD::M5,  AS1HH});
        OM.insert({MatchingBasisQCD::M6,  AS1HH});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  AS1Hg + 2 * K1qg});
        OM.insert({MatchingBasisQCD::M9,  AS1HH});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNLO.insert({nf, OM});
      }

    // Argument X = AS1HH of the inverse in the heavy-initiated elements
    // of the forward matching, A_HH = 1 / ( 1 - as * X ) and A_gH = as *
    // AS1gH * A_HH. It is labelled with perturbative order -1.
    std::map<int, std::map<int, Operator>> MatchNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1HH = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  Zero});
        OM.insert({MatchingBasisQCD::M2,  AS1HH});
        OM.insert({MatchingBasisQCD::M3,  AS1HH});
        OM.insert({MatchingBasisQCD::M4,  Zero});
        OM.insert({MatchingBasisQCD::M5,  AS1HH});
        OM.insert({MatchingBasisQCD::M6,  AS1HH});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  Zero});
        OM.insert({MatchingBasisQCD::M9,  AS1HH});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNLO;
    const Operator O1qiqbi{g, P1qiqbiKrk{}, IntEps};
    const Operator O1qiqk {g, P1qiqkKrk{},  IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O1qiqi{g, P1qiqiKrk{nf}, IntEps};
        const Operator O1qg  {g, P1qigKrk{nf},  IntEps};
        const Operator O1gq  {g, P1gqKrk{nf},   IntEps};
        const Operator O1gg  {g, P1ggKrk{nf},   IntEps};
        const Operator O1nsp = O1qiqi + O1qiqbi - 2 * O1qiqk;
        const Operator O1nsm = O1qiqi - O1qiqbi;
        const Operator O1qq  = O1nsp + 2 * nf * O1qiqk;
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O1nsp});
        OM.insert({EvolutionBasisQCD::PNSM, O1nsm});
        OM.insert({EvolutionBasisQCD::PNSV, O1nsm});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O1qq});
        OM.insert({EvolutionBasisQCD::PQG,                O1qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O1gq});
        OM.insert({EvolutionBasisQCD::PGG,                O1gg});
        OpMapNLO.insert({nf, OM});
      }

    // Define object of the structure containing the DglapObjects
    std::map<int, DglapObjects> DglapObj;

    // Allocate convolution maps for evolution and matching, and set
    // of operators.
    for (int nf = nfi; nf <= nff; nf++)
      {
        DglapObjects obj;
        obj.Threshold = (nf > 0 ? Thresholds[nf - 1] : 0);
        if (OpEvol)
          {
            std::map<int, Operator> MapUnity;
            for (auto const& coord : Gkj)
              MapUnity.insert({coord.second, (coord.first.first == coord.first.second ? Id : Zero)});
            obj.UnitySet = Set<Operator> {EvolutionOperatorBasisQCD{nf}, MapUnity};
            obj.SplittingFunctions.insert({0, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({1, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.MatchingConditions.insert({0, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({1, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({-1, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNLOb.at(nf)}});
          }
        else
          {
            obj.SplittingFunctions.insert({0, Set<Operator>{EvolutionBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({1, Set<Operator>{EvolutionBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.MatchingConditions.insert({0, Set<Operator>{MatchingBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({1, Set<Operator>{MatchingBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({-1, Set<Operator>{MatchingBasisQCD{nf}, MatchNLOb.at(nf)}});
          }
        DglapObj.insert({nf, obj});
      }
    t.stop();

    return DglapObj;
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDKrk(Grid                const& g,
                                                           std::vector<double> const& Thresholds,
                                                           bool                const& OpEvol,
                                                           double              const& IntEps)
  {
    return InitializeDglapObjectsQCDKrk(g, Thresholds, Thresholds, OpEvol, IntEps);
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDPHYS(Grid                const& g,
                                                            std::vector<double> const& Masses,
                                                            std::vector<double> const& Thresholds,
                                                            bool                const& OpEvol,
                                                            double              const& IntEps)
  {
    report("Initializing DglapObjects for space-like QCD unpolarised evolution in the PHYS scheme... ");
    Timer t;

    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // Compute logs of muth2 / m2 needed for the matching
    // conditions. Push a zero at last to extend the vector but that
    // entry will never be effectively used in the evolution.
    std::vector<double> LogKth;
    for (int im = 0; im < (int) Thresholds.size(); im++)
      if (Thresholds[im] < eps12 || Masses[im] < eps12)
        LogKth.push_back(0);
      else
        LogKth.push_back(2 * log( Thresholds[im] / Masses[im] ));
    LogKth.push_back(0);

    // Allocate needed operators (matching conditions and splitting
    // functions). By now the code is fast enough to precompute
    // everything at all available perturbative orders and the current
    // perturbative order is accounted for only when the actual
    // splitting functions and matching conditions (lambda) functions
    // are defined.
    // ===============================================================
    // LO matching conditions
    std::map<int, Operator> MatchLO;
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};
    MatchLO.insert({MatchingBasisQCD::M0,  Id});
    MatchLO.insert({MatchingBasisQCD::M1,  Zero});
    MatchLO.insert({MatchingBasisQCD::M2,  Zero});
    MatchLO.insert({MatchingBasisQCD::M3,  Zero});
    MatchLO.insert({MatchingBasisQCD::M4,  Zero});
    MatchLO.insert({MatchingBasisQCD::M5,  Zero});
    MatchLO.insert({MatchingBasisQCD::M6,  Zero});
    MatchLO.insert({MatchingBasisQCD::M7,  Zero});
    MatchLO.insert({MatchingBasisQCD::M8,  Zero});
    MatchLO.insert({MatchingBasisQCD::M9,  Zero});
    MatchLO.insert({MatchingBasisQCD::M10, Zero});
    MatchLO.insert({MatchingBasisQCD::M11, Zero});
    MatchLO.insert({MatchingBasisQCD::M12, Zero});

    // ===============================================================
    // LO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapLO;
    const Operator O0ns{g, P0ns{}, IntEps};
    const Operator O0gq{g, P0gq{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O0qg{g, P0qg{nf}, IntEps};
        const Operator O0gg{g, P0gg{nf}, IntEps};
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O0ns});
        OM.insert({EvolutionBasisQCD::PNSM, O0ns});
        OM.insert({EvolutionBasisQCD::PNSV, O0ns});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O0ns});
        OM.insert({EvolutionBasisQCD::PQG,                O0qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O0gq});
        OM.insert({EvolutionBasisQCD::PGG,                O0gg});
        OpMapLO.insert({nf, OM});
      }

    // ===============================================================
    // NLO matching conditions
    std::map<int, std::map<int, Operator>> MatchNLO;
    const Operator AS1HgL {g, AS1Hg_L{},  IntEps};
    const Operator AS1ggHL{g, AS1ggH_L{}, IntEps};
    const Operator AS1gH0 {g, AS1gH_0{},  IntEps};
    const Operator AS1gHL {g, AS1gH_L{},  IntEps};
    const Operator AS1HH0 {g, AS1HH_0{},  IntEps};
    const Operator AS1HHL {g, AS1HH_L{},  IntEps};
    const Operator K1qg   {g, K1qgPHYS{}, IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1Hg  =          LogKth[nf] * AS1HgL;
        const Operator AS1ggH =          LogKth[nf] * AS1ggHL;
        const Operator AS1gH  = AS1gH0 + LogKth[nf] * AS1gHL;
        const Operator AS1HH  = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  AS1ggH + ( 29. / 18. * TR ) * Id});
        OM.insert({MatchingBasisQCD::M2,  AS1gH});
        OM.insert({MatchingBasisQCD::M3,  AS1gH});
        OM.insert({MatchingBasisQCD::M4,  AS1Hg + 2 * K1qg});
        OM.insert({MatchingBasisQCD::M5,  AS1HH});
        OM.insert({MatchingBasisQCD::M6,  AS1HH});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  AS1Hg + 2 * K1qg});
        OM.insert({MatchingBasisQCD::M9,  AS1HH});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNLO.insert({nf, OM});
      }

    // Argument X = AS1HH of the inverse in the heavy-initiated elements
    // of the forward matching, A_HH = 1 / ( 1 - as * X ) and A_gH = as *
    // AS1gH * A_HH. It is labelled with perturbative order -1.
    std::map<int, std::map<int, Operator>> MatchNLOb;
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator AS1HH = AS1HH0 + LogKth[nf] * AS1HHL;
        std::map<int, Operator> OM;
        OM.insert({MatchingBasisQCD::M0,  Zero});
        OM.insert({MatchingBasisQCD::M1,  Zero});
        OM.insert({MatchingBasisQCD::M2,  AS1HH});
        OM.insert({MatchingBasisQCD::M3,  AS1HH});
        OM.insert({MatchingBasisQCD::M4,  Zero});
        OM.insert({MatchingBasisQCD::M5,  AS1HH});
        OM.insert({MatchingBasisQCD::M6,  AS1HH});
        OM.insert({MatchingBasisQCD::M7,  Zero});
        OM.insert({MatchingBasisQCD::M8,  Zero});
        OM.insert({MatchingBasisQCD::M9,  AS1HH});
        OM.insert({MatchingBasisQCD::M10, Zero});
        OM.insert({MatchingBasisQCD::M11, Zero});
        OM.insert({MatchingBasisQCD::M12, Zero});
        MatchNLOb.insert({nf, OM});
      }

    // ===============================================================
    // NLO splitting function operators
    std::map<int, std::map<int, Operator>> OpMapNLO;
    const Operator O1qiqbi{g, P1qiqbiPHYS{}, IntEps};
    const Operator O1qiqk {g, P1qiqkPHYS{},  IntEps};
    for (int nf = nfi; nf <= nff; nf++)
      {
        const Operator O1qiqi{g, P1qiqiPHYS{nf}, IntEps};
        const Operator O1qg  {g, P1qigPHYS{nf},  IntEps};
        const Operator O1gq  {g, P1gqPHYS{nf},   IntEps};
        const Operator O1gg  {g, P1ggPHYS{nf},   IntEps};
        const Operator O1nsp = O1qiqi + O1qiqbi - 2 * O1qiqk;
        const Operator O1nsm = O1qiqi - O1qiqbi;
        const Operator O1qq  = O1nsp + 2 * nf * O1qiqk;
        std::map<int, Operator> OM;
        OM.insert({EvolutionBasisQCD::PNSP, O1nsp});
        OM.insert({EvolutionBasisQCD::PNSM, O1nsm});
        OM.insert({EvolutionBasisQCD::PNSV, O1nsm});
        OM.insert({EvolutionBasisQCD::PQQ,  ( nf / 6. ) * O1qq});
        OM.insert({EvolutionBasisQCD::PQG,                O1qg});
        OM.insert({EvolutionBasisQCD::PGQ,  ( nf / 6. ) * O1gq});
        OM.insert({EvolutionBasisQCD::PGG,                O1gg});
        OpMapNLO.insert({nf, OM});
      }

    // Define object of the structure containing the DglapObjects
    std::map<int, DglapObjects> DglapObj;

    // Allocate convolution maps for evolution and matching, and set
    // of operators.
    for (int nf = nfi; nf <= nff; nf++)
      {
        DglapObjects obj;
        obj.Threshold = (nf > 0 ? Thresholds[nf - 1] : 0);
        if (OpEvol)
          {
            std::map<int, Operator> MapUnity;
            for (auto const& coord : Gkj)
              MapUnity.insert({coord.second, (coord.first.first == coord.first.second ? Id : Zero)});
            obj.UnitySet = Set<Operator> {EvolutionOperatorBasisQCD{nf}, MapUnity};
            obj.SplittingFunctions.insert({0, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({1, Set<Operator>{EvolutionOperatorBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.MatchingConditions.insert({0, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({1, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({-1, Set<Operator>{MatchingOperatorBasisQCD{nf}, MatchNLOb.at(nf)}});
          }
        else
          {
            obj.SplittingFunctions.insert({0, Set<Operator>{EvolutionBasisQCD{nf}, OpMapLO.at(nf)}});
            obj.SplittingFunctions.insert({1, Set<Operator>{EvolutionBasisQCD{nf}, OpMapNLO.at(nf)}});
            obj.MatchingConditions.insert({0, Set<Operator>{MatchingBasisQCD{nf}, MatchLO}});
            obj.MatchingConditions.insert({1, Set<Operator>{MatchingBasisQCD{nf}, MatchNLO.at(nf)}});
            obj.MatchingConditions.insert({-1, Set<Operator>{MatchingBasisQCD{nf}, MatchNLOb.at(nf)}});
          }
        DglapObj.insert({nf, obj});
      }
    t.stop();

    return DglapObj;
  }

  //_____________________________________________________________________________
  std::map<int, DglapObjects> InitializeDglapObjectsQCDPHYS(Grid                const& g,
                                                            std::vector<double> const& Thresholds,
                                                            bool                const& OpEvol,
                                                            double              const& IntEps)
  {
    return InitializeDglapObjectsQCDPHYS(g, Thresholds, Thresholds, OpEvol, IntEps);
  }

  //_____________________________________________________________________________
  std::function<Set<Operator>(int const&, double const&)> SplittingFunctions(std::map<int, DglapObjects>          const& DglapObj,
                                                                             int                                  const& PerturbativeOrder,
                                                                             std::function<double(double const&)> const& Alphas,
                                                                             double                               const& xi)
  {
    if (PerturbativeOrder == 0)
      return [=] (int const& nf, double const& t) -> Set<Operator>
      {
        return ( Alphas(xi * exp(t / 2)) / FourPi ) * DglapObj.at(nf).SplittingFunctions.at(0);
      };
    else if (PerturbativeOrder == 1)
      return [=] (int const& nf, double const& t) -> Set<Operator>
      {
        const double cp  = Alphas(xi * exp(t / 2)) / FourPi;
        const double cp2 = cp * cp;
        const double blx = - 2 * beta0qcd(nf) * log(xi);
        const auto& sf = DglapObj.at(nf).SplittingFunctions;
        return cp2 * sf.at(1) + ( cp - cp2 * blx ) * sf.at(0);
      };
    else if (PerturbativeOrder == 2)
      return [=] (int const& nf, double const& t) -> Set<Operator>
      {
        const double cp   = Alphas(xi * exp(t / 2)) / FourPi;
        const double cp2  = cp * cp;
        const double cp3  = cp * cp2;
        const double blx  = - 2 * beta0qcd(nf) * log(xi);
        const double blx2 = blx * blx;
        const double b1   = beta1qcd(nf) / beta0qcd(nf);
        const auto& sf = DglapObj.at(nf).SplittingFunctions;
        return cp3 * sf.at(2) + ( cp2 - 2 * cp3 * blx ) * sf.at(1) + ( cp - cp2 * blx + cp3 * ( - b1 * blx + blx2 ) ) * sf.at(0);
      };
    else if (PerturbativeOrder == 3)
      return [=] (int const& nf, double const& t) -> Set<Operator>
      {
        const double cp   = Alphas(xi * exp(t / 2)) / FourPi;
        const double cp2  = cp * cp;
        const double cp3  = cp * cp2;
        const double cp4  = cp * cp3;
        const double blx  = - 2 * beta0qcd(nf) * log(xi);
        const double blx2 = blx * blx;
        const double blx3 = blx * blx2;
        const double b1   = beta1qcd(nf) / beta0qcd(nf);
        const double b2   = beta2qcd(nf) / beta0qcd(nf);
        const auto& sf = DglapObj.at(nf).SplittingFunctions;
        return cp4 * sf.at(3) + ( cp3 - 3 * cp4 * blx ) * sf.at(2) + ( cp2 - 2 * cp3 * blx + cp4 * ( - 2 * b1 * blx + 3 * blx2 ) ) * sf.at(1)
                       + ( cp - cp2 * blx + cp3 * ( - b1 * blx + blx2 ) + cp4 * ( - b2 * blx + 5 * b1 * blx2 / 2 - blx3 ) ) * sf.at(0);
      };
    else
      throw std::runtime_error(error("SplittingFunctions","Perturbative order not allowed."));
  }

  //_____________________________________________________________________________
  std::function<Set<Operator>(bool const&, int const&)> MatchingConditions(std::map<int, DglapObjects>              const& DglapObj,
                                                                           int                                      const& PerturbativeOrder,
                                                                           std::map<int, double>                    const& AlphasTh)
  {
    // The matching coefficients multiply powers of the coupling with
    // nf + 1 active flavours, i.e. above threshold, in both directions.

    // Contributions beyond NLO to the heavy-initiated elements of the
    // forward matching, defined as A_HH = 1 / ( 1 - as * A_HH^(1) ) and
    // A_gH = as * A_gH^(1) * A_HH if the argument of the inverse (order
    // -1) is available. This makes the matching matrix safely
    // invertible and conserves momentum.
    std::map<int, Set<Operator>> AH;
    if (PerturbativeOrder > 0)
      for (auto const& obj : DglapObj)
        {
          const auto& mc = obj.second.MatchingConditions;
          if (!mc.contains(-1) || !AlphasTh.contains(obj.first+1))
            continue;
          const double cp = AlphasTh.at(obj.first+1) / FourPi;
          std::map<int, Operator> OM;
          for (auto const& o : mc.at(-1).GetObjects())
            {
              const Operator Id{o.second.GetGrid(), Identity{}, eps5};
              Operator Inv = Id - cp * o.second;
              Inv.Invert();
              OM.insert({o.first, cp * mc.at(1).at(o.first) * ( Inv - Id )});
            }
          AH.insert({obj.first, Set<Operator>{mc.at(1).GetMap(), OM}});
        }

    if (PerturbativeOrder == 0)
      return [=] (bool const&, int const& nf) -> Set<Operator>
      {
        return DglapObj.at(nf).MatchingConditions.at(0);
      };
    else if (PerturbativeOrder == 1)
      return [=] (bool const& Up, int const& nf) -> Set<Operator>
      {
        const double cp = AlphasTh.at(nf+1) / FourPi;
        const auto& mc = DglapObj.at(nf).MatchingConditions;
        const Set<Operator> m = mc.at(0) + (Up ? 1 : -1) * cp * mc.at(1);
        return (Up && AH.contains(nf) ? m + AH.at(nf) : m);
      };
    else if (PerturbativeOrder == 2)
      return [=] (bool const& Up, int const& nf) -> Set<Operator>
      {
        const double cp = AlphasTh.at(nf+1) / FourPi;
        const auto& mc = DglapObj.at(nf).MatchingConditions;
        const Set<Operator> m = mc.at(0) + (Up ? 1 : -1) * cp * ( mc.at(1) + cp * ( mc.at(2) - (Up ? 0 : 1) * mc.at(-2) ) );
        return (Up && AH.contains(nf) ? m + AH.at(nf) : m);
      };
    else if (PerturbativeOrder == 3)
      return [=] (bool const& Up, int const& nf) -> Set<Operator>
      {
        const double cp = AlphasTh.at(nf+1) / FourPi;
        const auto& mc = DglapObj.at(nf).MatchingConditions;
        const Set<Operator> m = mc.at(0) + (Up ? 1 : -1) * cp * ( mc.at(1) + cp * ( ( mc.at(2) - (Up ? 0 : 1) * mc.at(-2) ) + cp * ( mc.at(3) - (Up ? 0 : 1) * mc.at(-3) ) ) );
        return (Up && AH.contains(nf) ? m + AH.at(nf) : m);
      };
    else
      throw std::runtime_error(error("MatchingConditions","Perturbative order not allowed."));
  }

  //_____________________________________________________________________________
  std::unique_ptr<Dglap<Distribution>> BuildDglap(std::map<int, DglapObjects>                                        const& DglapObj,
                                                  std::function<std::map<int, double>(double const&, double const&)> const& InDistFunc,
                                                  double                                                             const& MuRef,
                                                  int                                                                const& PerturbativeOrder,
                                                  std::function<double(double const&)>                               const& Alphas,
                                                  double                                                             const& xi,
                                                  int                                                                const& nsteps)
  {
    // Collect thresholds and coupling above them
    std::vector<double> Thresholds;
    std::map<int, double> AlphasTh;
    for (auto const& obj : DglapObj)
      {
        const int    nf  = obj.first;
        const double thr = obj.second.Threshold;
        if ((int) Thresholds.size() < nf)
          Thresholds.resize(nf);
        if (nf > 0)
          Thresholds[nf-1] = thr;
        AlphasTh.insert({nf, Alphas(thr * ( 1 + eps8 ))});
      }

    // Create set of initial distributions
    const Set<Distribution> InPDFs{DglapObj.at(NF(MuRef, Thresholds)).SplittingFunctions.at(0).GetMap(),
                                   DistributionMap(DglapObj.begin()->second.SplittingFunctions.at(0).at(0).GetGrid(), InDistFunc, MuRef)};

    // Initialize DGLAP evolution
    return std::unique_ptr<Dglap<Distribution>>(new Dglap<Distribution> {SplittingFunctions(DglapObj, PerturbativeOrder, Alphas, xi),
                                                                         MatchingConditions(DglapObj, PerturbativeOrder, AlphasTh),
                                                                         nullptr, InPDFs, MuRef, Thresholds, nsteps
                                                                        });
  }

  //_____________________________________________________________________________
  std::unique_ptr<Dglap<Operator>> BuildDglap(std::map<int, DglapObjects>          const& DglapObj,
                                              double                               const& MuRef,
                                              int                                  const& PerturbativeOrder,
                                              std::function<double(double const&)> const& Alphas,
                                              double                               const& xi,
                                              int                                  const& nsteps)
  {
    // Collect thresholds and coupling above them
    std::vector<double> Thresholds;
    std::map<int, double> AlphasTh;
    for (auto const& obj : DglapObj)
      {
        const int    nf  = obj.first;
        const double thr = obj.second.Threshold;
        if ((int) Thresholds.size() < nf)
          Thresholds.resize(nf);
        if (nf > 0)
          Thresholds[nf-1] = thr;
        AlphasTh.insert({nf, Alphas(thr * ( 1 + eps8 ))});
      }

    // Initialize DGLAP evolution. When computing evolution operators,
    // no inhomogeneous terms are allowed because their presence would
    // prevent wrinting the DGLAP evolution equations in terms of the
    // evolution operators. In other words, evolution operators can be
    // computed in the homogeneous case only. Set InhomogeneousTerms
    // to nullptr.
    return std::unique_ptr<Dglap<Operator>>(new Dglap<Operator> {SplittingFunctions(DglapObj, PerturbativeOrder, Alphas, xi),
                                                                 MatchingConditions(DglapObj, PerturbativeOrder, AlphasTh),
                                                                 nullptr, DglapObj.at(NF(MuRef, Thresholds)).UnitySet, MuRef, Thresholds, nsteps
                                                                });
  }

  //_____________________________________________________________________________
  std::unique_ptr<Dglap<Distribution>> BuildDglap(std::function<DglapObjects(double const&)>                         const& DglapObj,
                                                  std::vector<double>                                                const& Thresholds,
                                                  std::function<std::map<int, double>(double const&, double const&)> const& InDistFunc,
                                                  double                                                             const& MuRef,
                                                  int                                                                const& PerturbativeOrder,
                                                  std::function<double(double const&)>                               const& Alphas,
                                                  int                                                                const& nsteps)
  {
    // Compute initial and final number of active flavours according
    // to the vector of thresholds (it assumes that the threshold
    // vector entries are ordered).
    int nfi = 0;
    int nff = Thresholds.size();
    for (auto const& v : Thresholds)
      if (v <= 0)
        nfi++;

    // Compute coupling above the thresholds
    std::map<int, double> asTh;
    for (int nf = nfi + 1; nf <= nff; nf++)
      asTh.insert({nf, Alphas(Thresholds[nf-1] * ( 1 + eps8 ) ) / FourPi});

    // Create splitting functions and matching conditions lambda
    // functions according to the requested perturbative order.
    std::function<Set<Operator>(int const&, double const&)> SplittingFunctions;
    std::function<Set<Operator>(bool const&, int const&)>   MatchingConditions;
    if (PerturbativeOrder == 0)
      {
        SplittingFunctions = [=] (int const&, double const& t) -> Set<Operator>
        {
          const double mu = exp(t / 2);
          const double cp = Alphas(mu) / FourPi;
          return cp * DglapObj(mu).SplittingFunctions.at(0);
        };
        MatchingConditions = [=] (bool const&, int const& nf) -> Set<Operator>
        {
          return DglapObj(Thresholds[nf-1]).MatchingConditions.at(0);
        };
      }
    else if (PerturbativeOrder == 1)
      {
        SplittingFunctions = [=] (int const&, double const& t) -> Set<Operator>
        {
          const double mu = exp(t / 2);
          const double cp = Alphas(mu) / FourPi;
          const auto& sf = DglapObj(mu).SplittingFunctions;
          return cp * ( sf.at(0) + cp * sf.at(1) );
        };
        MatchingConditions = [=] (bool const& Up, int const& nf) -> Set<Operator>
        {
          const double cp = asTh.at(nf+1);
          const auto& mc = DglapObj(Thresholds[nf-1]).MatchingConditions;
          return mc.at(0) + (Up ? 1 : -1) * cp * mc.at(1);
        };
      }
    else if (PerturbativeOrder == 2)
      {
        SplittingFunctions = [=] (int const&, double const& t) -> Set<Operator>
        {
          const double mu = exp(t / 2);
          const double cp = Alphas(mu) / FourPi;
          const auto& sf = DglapObj(mu).SplittingFunctions;
          return cp * ( sf.at(0) + cp * ( sf.at(1) + cp * sf.at(2) ) );
        };
        MatchingConditions = [=] (bool const& Up, int const& nf) -> Set<Operator>
        {
          const double cp = asTh.at(nf+1);
          const auto& mc = DglapObj(Thresholds[nf-1]).MatchingConditions;
          return mc.at(0) + (Up ? 1 : -1) * cp * ( mc.at(1) + cp * mc.at(2) );
        };
      }
    else if (PerturbativeOrder == 3)
      {
        SplittingFunctions = [=] (int const&, double const& t) -> Set<Operator>
        {
          const double mu = exp(t / 2);
          const double cp = Alphas(mu) / FourPi;
          const auto& sf = DglapObj(mu).SplittingFunctions;
          return cp * ( sf.at(0) + cp * ( sf.at(1) + cp * ( sf.at(2) + cp * sf.at(3) ) ) );
        };
        MatchingConditions = [=] (bool const& Up, int const& nf) -> Set<Operator>
        {
          const double cp = asTh.at(nf+1);
          const auto& mc = DglapObj(Thresholds[nf-1]).MatchingConditions;
          return mc.at(0) + (Up ? 1 : -1) * cp * ( mc.at(1) + cp * mc.at(2) );
        };
      }

    // Create set of initial distributions
    const Set<Distribution> InPDFs{DglapObj(MuRef).SplittingFunctions.at(0).GetMap(),
                                   DistributionMap(DglapObj(MuRef).SplittingFunctions.at(0).at(0).GetGrid(), InDistFunc, MuRef)};

    // Initialize DGLAP evolution
    return std::unique_ptr<Dglap<Distribution>>(new Dglap<Distribution> {SplittingFunctions, MatchingConditions, nullptr, InPDFs, MuRef, Thresholds, nsteps});
  }

  //_____________________________________________________________________________
  std::unique_ptr<Dglap<Distribution>> BuildDglap(std::function<DglapObjects(double const&)>                         const& DglapObj,
                                                  std::vector<double>                                                const& Thresholds,
                                                  std::function<std::map<int, double>(double const&, double const&)> const& InDistFunc,
                                                  double                                                             const& MuRef,
                                                  int                                                                const& nsteps)
  {
    // Create splitting functions and matching conditions lambda
    // functions.
    const std::function<Set<Operator>(int const&, double const&)> SplittingFunctions = [=] (int const&, double const& t) -> Set<Operator>
    {
      const double mu = exp(t / 2);
      return DglapObj(mu).SplittingFunctions.at(0);
    };
    const std::function<Set<Operator>(bool const&, int const&)> MatchingConditions = [=] (bool const&, int const& nf) -> Set<Operator>
    {
      return DglapObj(Thresholds[nf-1] + eps6).MatchingConditions.at(0);
    };

    // Create set of initial distributions
    const Set<Distribution> InPDFs{DglapObj(MuRef).SplittingFunctions.at(0).GetMap(),
                                   DistributionMap(DglapObj(MuRef).SplittingFunctions.at(0).at(0).GetGrid(), InDistFunc, MuRef)};

    // Initialize DGLAP evolution
    return std::unique_ptr<Dglap<Distribution>>(new Dglap<Distribution> {SplittingFunctions, MatchingConditions, nullptr, InPDFs, MuRef, Thresholds, nsteps});
  }

  //_____________________________________________________________________________
  std::unique_ptr<DglapNonLinear> BuildDglapNonLinear(std::map<int, DglapObjects>                                                                      const& DglapObj,
                                                      std::function<std::map<int, std::function<double(std::map<int, double> const&)>>(double const&)> const& TranformationFuncs,
                                                      std::function<std::map<int, double>(double const&, double const&)>                               const& InDistFunc,
                                                      double                                                                                           const& MuRef,
                                                      int                                                                                              const& PerturbativeOrder,
                                                      std::function<double(double const&)>                                                             const& Alphas,
                                                      double                                                                                           const& xi,
                                                      int                                                                                              const& nsteps)
  {
    // Collect thresholds and coupling above them
    std::vector<double> Thresholds;
    std::map<int, double> AlphasTh;
    for (auto const& obj : DglapObj)
      {
        const int    nf  = obj.first;
        const double thr = obj.second.Threshold;
        if ((int) Thresholds.size() < nf)
          Thresholds.resize(nf);
        if (nf > 0)
          Thresholds[nf-1] = thr;
        AlphasTh.insert({nf, Alphas(thr * ( 1 + eps8 ))});
      }

    // Create set of initial distributions
    const Set<Distribution> InPDFs{DglapObj.at(NF(MuRef, Thresholds)).SplittingFunctions.at(0).GetMap(),
                                   DistributionMap(DglapObj.begin()->second.SplittingFunctions.at(0).at(0).GetGrid(), InDistFunc, MuRef)};

    // Initialize DGLAP evolution
    return std::unique_ptr<DglapNonLinear>(new DglapNonLinear {SplittingFunctions(DglapObj, PerturbativeOrder, Alphas, xi),
                                                               MatchingConditions(DglapObj, PerturbativeOrder, AlphasTh),
                                                               TranformationFuncs,
                                                               InPDFs, MuRef, Thresholds, nsteps
                                                              });
  }
}
