//
// APFEL++ 2017
//
// Author: Valerio Bertone: valerio.bertone@cern.ch
//

#include "apfel/structurefunctionbuilder.h"
#include "apfel/timer.h"
#include "apfel/tools.h"
#include "apfel/constants.h"
#include "apfel/zeromasscoefficientfunctionsunp_sl.h"
#include "apfel/zeromasscoefficientfunctionspol_sl.h"
#include "apfel/massivecoefficientfunctionsunp_sl.h"
#include "apfel/massivezerocoefficientfunctionsunp_sl.h"
#include "apfel/matchingconditions_sl.h"
#include "apfel/matchingconditions_sl_ome.h"
#include "apfel/zeromasscoefficientfunctionsunp_tl.h"
#include "apfel/splittingfunctionspol_sl.h"
#include "apfel/tabulateobject.h"
#include "apfel/betaqcd.h"
#include "apfel/matchingbasisqcd.h"

#include <algorithm>
#include <numeric>

namespace apfel
{
  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2NCObjectsZM(Grid                const& g,
                                                                                                             std::vector<double> const& Thresholds,
                                                                                                             double              const& IntEps)
  {
    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDOme(g, Thresholds);

    report("Initializing StructureFunctionObjects for F2 NC Zero Mass... ");
    Timer t;

    // ===============================================================
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};

    // LO
    std::map<int, Operator> C2LO;
    C2LO.insert({DISNCBasis::CNS, Id});
    C2LO.insert({DISNCBasis::CS,  Id});
    C2LO.insert({DISNCBasis::CG,  Zero});

    // NLO
    std::map<int, Operator> C2NLO;
    const Operator O21ns{g, C21ns{}, IntEps};
    const Operator O21g {g, C21g{},  IntEps};
    C2NLO.insert({DISNCBasis::CNS, O21ns});
    C2NLO.insert({DISNCBasis::CS,  O21ns});
    C2NLO.insert({DISNCBasis::CG,  O21g});

    // NNLO
    std::map<int, std::map<int, Operator>> C2NNLO;
    const Operator O22ps{g, C22ps{}, IntEps};
    const Operator O22g {g, C22g{},  IntEps};
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator O22nsp{g, C22nsp{nf}, IntEps};
        const Operator O22t = O22nsp + 6 * O22ps;
        std::map<int, Operator> C2NNLOnf;
        C2NNLOnf.insert({DISNCBasis::CNS, O22nsp});
        C2NNLOnf.insert({DISNCBasis::CS,  O22t});
        C2NNLOnf.insert({DISNCBasis::CG,  O22g});
        C2NNLO.insert({nf, C2NNLOnf});
      }

    // NNNLO
    std::map<int, std::map<int, Operator>> C2NNNLO;
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator O23ps{g, C23ps{nf}, IntEps};
        const Operator O23g {g, C23g{nf},  IntEps};
        const Operator O23nsp{g, C23nsp{nf}, IntEps};
        const Operator O23t = O23nsp + 6 * O23ps;
        std::map<int, Operator> C2NNNLOnf;
        C2NNNLOnf.insert({DISNCBasis::CNS, O23nsp});
        C2NNNLOnf.insert({DISNCBasis::CS,  O23t});
        C2NNNLOnf.insert({DISNCBasis::CG,  O23g});
        C2NNNLO.insert({nf, C2NNNLOnf});
      }

    // Same as above with the fl11 contributions separated out, to be
    // used with their own charges (see Fl11Charges). The fl11
    // operands vanish below O(as^3).
    const Operator O23q11{g, C23q11{}, IntEps};
    const Operator O23g11{g, C23g11{}, IntEps};
    std::map<int, Operator> C2LO11  = C2LO;
    std::map<int, Operator> C2NLO11 = C2NLO;
    std::map<int, std::map<int, Operator>> C2NNLO11 = C2NNLO;
    std::map<int, std::map<int, Operator>> C2NNNLO11;
    for (auto m : {&C2LO11, &C2NLO11})
      {
        m->insert({DISNCBasis::CQ11, Zero});
        m->insert({DISNCBasis::CG11, Zero});
      }
    for (int nf = 1; nf <= 6; nf++)
      {
        C2NNLO11.at(nf).insert({DISNCBasis::CQ11, Zero});
        C2NNLO11.at(nf).insert({DISNCBasis::CG11, Zero});
        const Operator O23ps{g, C23ps{nf, false}, IntEps};
        const Operator O23g {g, C23g{nf, false},  IntEps};
        const Operator O23nsp{g, C23nsp{nf, false}, IntEps};
        std::map<int, Operator> C2NNNLOnf;
        C2NNNLOnf.insert({DISNCBasis::CNS,  O23nsp});
        C2NNNLOnf.insert({DISNCBasis::CS,   O23nsp + 6 * O23ps});
        C2NNNLOnf.insert({DISNCBasis::CG,   O23g});
        C2NNNLOnf.insert({DISNCBasis::CQ11, O23q11});
        C2NNNLOnf.insert({DISNCBasis::CG11, O23g11});
        C2NNNLO11.insert({nf, C2NNNLOnf});
      }

    // Vector of distributions to skip
    const std::vector<int> skip = {2, 4, 6, 8, 10, 12};

    // Define object of the structure containing the DglapObjects
    const auto F2Obj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Determine number of active flavours.
      const int nf = NF(Q, Thresholds);

      // Effective charges. The charges of the components with mh >
      // Q are set to zero.
      std::vector<double> EffCh;
      for (int k = 1; k <= 6; k++)
        EffCh.push_back((k > nf ? 0 : Ch[k-1]));

      // fl11 charges, if provided
      const bool fl11 = (Ch.size() == 30);
      const std::vector<double> Ch11 = (fl11 ? Fl11Charges(Ch, nf) : std::vector<double>{});

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = nf;
      FObj.P    = PDFObj.at(nf);
      FObj.skip = skip;
      // Single structure function components.
      for (int k = 0; k <= 6; k++)
        {
// *INDENT-OFF*
          if (fl11)
            FObj.ConvBasis.insert({k, (k == 0 ? DISNCBasis{EffCh, Ch11} : DISNCBasis{k, EffCh[k-1], Ch11[k-1]})});
          else
            FObj.ConvBasis.insert({k, (k == 0 ? DISNCBasis{EffCh} : DISNCBasis{k, EffCh[k-1]})});
// *INDENT-ON*
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), (fl11 ? C2LO11 : C2LO)}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), (fl11 ? C2NLO11 : C2NLO)}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), (fl11 ? C2NNLO11 : C2NNLO).at(nf)}});
          FObj.C3.insert({k, Set<Operator>{FObj.ConvBasis.at(k), (fl11 ? C2NNNLO11 : C2NNNLO).at(nf)}});
        }
      return FObj;
    };
    t.stop();

    return F2Obj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLNCObjectsZM(Grid                const& g,
                                                                                                             std::vector<double> const& Thresholds,
                                                                                                             double              const& IntEps)
  {
    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDOme(g, Thresholds);

    report("Initializing StructureFunctionObjects for FL NC Zero Mass... ");
    Timer t;

    // ===============================================================
    const Operator Zero{g, Null{}, IntEps};

    // LO
    std::map<int, Operator> CLLO;
    CLLO.insert({DISNCBasis::CNS, Zero});
    CLLO.insert({DISNCBasis::CS,  Zero});
    CLLO.insert({DISNCBasis::CG,  Zero});

    // NLO
    std::map<int, Operator> CLNLO;
    const Operator OL1ns{g, CL1ns{}, IntEps};
    const Operator OL1g {g, CL1g{},  IntEps};
    CLNLO.insert({DISNCBasis::CNS, OL1ns});
    CLNLO.insert({DISNCBasis::CS,  OL1ns});
    CLNLO.insert({DISNCBasis::CG,  OL1g});

    // NNLO
    std::map<int, std::map<int, Operator>> CLNNLO;
    const Operator OL2ps{g, CL2ps{}, IntEps};
    const Operator OL2g {g, CL2g{},  IntEps};
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator OL2nsp{g, CL2nsp{nf}, IntEps};
        const Operator OL2t = OL2nsp + 6 * OL2ps;
        std::map<int, Operator> CLNNLOnf;
        CLNNLOnf.insert({DISNCBasis::CNS, OL2nsp});
        CLNNLOnf.insert({DISNCBasis::CS,  OL2t});
        CLNNLOnf.insert({DISNCBasis::CG,  OL2g});
        CLNNLO.insert({nf, CLNNLOnf});
      }

    // NNNLO
    std::map<int, std::map<int, Operator>> CLNNNLO;
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator OL3ps{g, CL3ps{nf}, IntEps};
        const Operator OL3g {g, CL3g{nf},  IntEps};
        const Operator OL3nsp{g, CL3nsp{nf}, IntEps};
        const Operator OL3t = OL3nsp + 6 * OL3ps;
        std::map<int, Operator> CLNNNLOnf;
        CLNNNLOnf.insert({DISNCBasis::CNS, OL3nsp});
        CLNNNLOnf.insert({DISNCBasis::CS,  OL3t});
        CLNNNLOnf.insert({DISNCBasis::CG,  OL3g});
        CLNNNLO.insert({nf, CLNNNLOnf});
      }

    // Same as above with the fl11 contributions separated out, to be
    // used with their own charges (see Fl11Charges). The fl11
    // operands vanish below O(as^3).
    const Operator OL3q11{g, CL3q11{}, IntEps};
    const Operator OL3g11{g, CL3g11{}, IntEps};
    std::map<int, Operator> CLLO11  = CLLO;
    std::map<int, Operator> CLNLO11 = CLNLO;
    std::map<int, std::map<int, Operator>> CLNNLO11 = CLNNLO;
    std::map<int, std::map<int, Operator>> CLNNNLO11;
    for (auto m : {&CLLO11, &CLNLO11})
      {
        m->insert({DISNCBasis::CQ11, Zero});
        m->insert({DISNCBasis::CG11, Zero});
      }
    for (int nf = 1; nf <= 6; nf++)
      {
        CLNNLO11.at(nf).insert({DISNCBasis::CQ11, Zero});
        CLNNLO11.at(nf).insert({DISNCBasis::CG11, Zero});
        const Operator OL3ps{g, CL3ps{nf, false}, IntEps};
        const Operator OL3g {g, CL3g{nf, false},  IntEps};
        const Operator OL3nsp{g, CL3nsp{nf, false}, IntEps};
        std::map<int, Operator> CLNNNLOnf;
        CLNNNLOnf.insert({DISNCBasis::CNS,  OL3nsp});
        CLNNNLOnf.insert({DISNCBasis::CS,   OL3nsp + 6 * OL3ps});
        CLNNNLOnf.insert({DISNCBasis::CG,   OL3g});
        CLNNNLOnf.insert({DISNCBasis::CQ11, OL3q11});
        CLNNNLOnf.insert({DISNCBasis::CG11, OL3g11});
        CLNNNLO11.insert({nf, CLNNNLOnf});
      }

    // Vector of distributions to skip
    const std::vector<int> skip = {2, 4, 6, 8, 10, 12};

    // Define object of the structure containing the DglapObjects
    const auto FLObj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Determine number of active flavours.
      const int nf = NF(Q, Thresholds);

      // Effective charges. The charges of the components with mh >
      // Q are set to zero.
      std::vector<double> EffCh;
      for (int k = 1; k <= 6; k++)
        EffCh.push_back((k > nf ? 0 : Ch[k-1]));

      // fl11 charges, if provided
      const bool fl11 = (Ch.size() == 30);
      const std::vector<double> Ch11 = (fl11 ? Fl11Charges(Ch, nf) : std::vector<double>{});

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = nf;
      FObj.P    = PDFObj.at(nf);
      FObj.skip = skip;
      // Single structure function components.
      for (int k = 0; k <= 6; k++)
        {
// *INDENT-OFF*
          if (fl11)
            FObj.ConvBasis.insert({k, (k == 0 ? DISNCBasis{EffCh, Ch11} : DISNCBasis{k, EffCh[k-1], Ch11[k-1]})});
          else
            FObj.ConvBasis.insert({k, (k == 0 ? DISNCBasis{EffCh} : DISNCBasis{k, EffCh[k-1]})});
// *INDENT-ON*
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), (fl11 ? CLLO11 : CLLO)}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), (fl11 ? CLNLO11 : CLNLO)}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), (fl11 ? CLNNLO11 : CLNNLO).at(nf)}});
          FObj.C3.insert({k, Set<Operator>{FObj.ConvBasis.at(k), (fl11 ? CLNNNLO11 : CLNNNLO).at(nf)}});
        }
      return FObj;
    };
    t.stop();

    return FLObj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF3NCObjectsZM(Grid                const& g,
                                                                                                             std::vector<double> const& Thresholds,
                                                                                                             double              const& IntEps)
  {
    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDOme(g, Thresholds);

    report("Initializing StructureFunctionObjects for F3 NC Zero Mass... ");
    Timer t;

    // ===============================================================
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};

    // LO
    std::map<int, Operator> C3LO;
    C3LO.insert({DISNCBasis::CNS, Id});
    C3LO.insert({DISNCBasis::CS,  Id});
    C3LO.insert({DISNCBasis::CG,  Zero});

    // NLO
    std::map<int, Operator> C3NLO;
    const Operator O31ns{g, C31ns{}, IntEps};
    C3NLO.insert({DISNCBasis::CNS, O31ns});
    C3NLO.insert({DISNCBasis::CS,  O31ns});
    C3NLO.insert({DISNCBasis::CG,  Zero});

    // NNLO
    std::map<int, std::map<int, Operator>> C3NNLO;
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator O32nsm{g, C32nsm{nf}, IntEps};
        std::map<int, Operator> C3NNLOnf;
        C3NNLOnf.insert({DISNCBasis::CNS, O32nsm});
        C3NNLOnf.insert({DISNCBasis::CS,  O32nsm});
        C3NNLOnf.insert({DISNCBasis::CG,  Zero});
        C3NNLO.insert({nf, C3NNLOnf});
      }

    // NNNLO
    std::map<int, std::map<int, Operator>> C3NNNLO;
    const Operator O33nsv{g, C33nsv{}, IntEps};
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator O33nsm{g, C33nsm{nf}, IntEps};
        const Operator O33t = O33nsm + 6 * O33nsv;
        std::map<int, Operator> C3NNNLOnf;
        C3NNNLOnf.insert({DISNCBasis::CNS, O33nsm});
        C3NNNLOnf.insert({DISNCBasis::CS,  O33t});
        C3NNNLOnf.insert({DISNCBasis::CG,  Zero});
        C3NNNLO.insert({nf, C3NNNLOnf});
      }

    // Vector of distributions to skip
    const std::vector<int> skip = {1, 3, 5, 7, 9, 11};

    // Define object of the structure containing the DglapObjects
    const auto F3Obj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Determine number of active flavours.
      const int nf = NF(Q, Thresholds);

      // Effective charges. The charges of the components with mh >
      // Q are set to zero.
      std::vector<double> EffCh;
      for (int k = 1; k <= 6; k++)
        EffCh.push_back((k > nf ? 0 : Ch[k-1]));

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = nf;
      FObj.P    = PDFObj.at(nf);
      FObj.skip = skip;
      // Single structure function components.
      for (int k = 0; k <= 6; k++)
        {
// *INDENT-OFF*
          FObj.ConvBasis.insert({k, (k == 0 ? DISNCBasis{EffCh} : DISNCBasis{k, EffCh[k-1]})});
// *INDENT-ON*
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C3LO}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C3NLO}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C3NNLO.at(nf)}});
          FObj.C3.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C3NNNLO.at(nf)}});
        }
      return FObj;
    };
    t.stop();

    return F3Obj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> Initializeg4NCObjectsZM(Grid                const& g,
                                                                                                             std::vector<double> const& Thresholds,
                                                                                                             double              const& IntEps)
  {
    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDpol(g, Thresholds);

    report("Initializing StructureFunctionObjects for g4 NC Zero Mass... ");
    Timer t;

    // ===============================================================
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};

    // LO
    std::map<int, Operator> G4LO;
    G4LO.insert({DISNCBasis::CNS, Id});
    G4LO.insert({DISNCBasis::CS,  Id});
    G4LO.insert({DISNCBasis::CG,  Zero});

    // NLO
    std::map<int, Operator> G4NLO;
    const Operator O41ns{g, G41ns{}, IntEps};
    G4NLO.insert({DISNCBasis::CNS, O41ns});
    G4NLO.insert({DISNCBasis::CS,  O41ns});
    G4NLO.insert({DISNCBasis::CG,  Zero});

    // NNLO
    // According to Eq. (19) of https://arxiv.org/pdf/2210.12014.pdf
    // the NNLO corrections to g4 coincide with the NNLO non-singlet
    // corrections to F2.
    std::map<int, std::map<int, Operator>> G4NNLO;
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator O42nsp{g, C22nsp{nf}, IntEps};
        std::map<int, Operator> G4NNLOnf;
        G4NNLOnf.insert({DISNCBasis::CNS, O42nsp});
        G4NNLOnf.insert({DISNCBasis::CS,  O42nsp});
        G4NNLOnf.insert({DISNCBasis::CG,  Zero});
        G4NNLO.insert({nf, G4NNLOnf});
      }

    // Vector of distributions to skip
    const std::vector<int> skip = {1, 3, 5, 7, 9, 11};

    // Define object of the structure containing the DglapObjects
    const auto g4Obj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Determine number of active flavours.
      const int nf = NF(Q, Thresholds);

      // Effective charges. The charges of the components with mh >
      // Q are set to zero.
      std::vector<double> EffCh;
      for (int k = 1; k <= 6; k++)
        EffCh.push_back((k > nf ? 0 : Ch[k-1]));

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = nf;
      FObj.P    = PDFObj.at(nf);
      FObj.skip = skip;
      // Single structure function components.
      for (int k = 0; k <= 6; k++)
        {
// *INDENT-OFF*
          FObj.ConvBasis.insert({k, (k == 0 ? DISNCBasis{EffCh} : DISNCBasis{k, EffCh[k-1]})});
// *INDENT-ON*
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), G4LO}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), G4NLO}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), G4NNLO.at(nf)}});
        }
      return FObj;
    };
    t.stop();

    return g4Obj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializegLNCObjectsZM(Grid                const& g,
                                                                                                             std::vector<double> const& Thresholds,
                                                                                                             double              const& IntEps)
  {
    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDpol(g, Thresholds);

    report("Initializing StructureFunctionObjects for gL NC Zero Mass... ");
    Timer t;

    // ===============================================================
    const Operator Zero{g, Null{}, IntEps};

    // LO
    std::map<int, Operator> GLLO;
    GLLO.insert({DISNCBasis::CNS, Zero});
    GLLO.insert({DISNCBasis::CS,  Zero});
    GLLO.insert({DISNCBasis::CG,  Zero});

    // NLO
    std::map<int, Operator> GLNLO;
    const Operator OL1ns{g, GL1ns{}, IntEps};
    GLNLO.insert({DISNCBasis::CNS, OL1ns});
    GLNLO.insert({DISNCBasis::CS,  OL1ns});
    GLNLO.insert({DISNCBasis::CG,  Zero});

    // NNLO
    // According to Eq. (19) of https://arxiv.org/pdf/2210.12014.pdf
    // the NNLO corrections to gL coincide with the NNLO non-singlet
    // corrections to FL.
    std::map<int, std::map<int, Operator>> GLNNLO;
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator OL2nsp{g, CL2nsp{nf}, IntEps};
        std::map<int, Operator> GLNNLOnf;
        GLNNLOnf.insert({DISNCBasis::CNS, OL2nsp});
        GLNNLOnf.insert({DISNCBasis::CS,  OL2nsp});
        GLNNLOnf.insert({DISNCBasis::CG,  Zero});
        GLNNLO.insert({nf, GLNNLOnf});
      }

    // Vector of distributions to skip
    const std::vector<int> skip = {1, 3, 5, 7, 9, 11};

    // Define object of the structure containing the DglapObjects
    const auto gLObj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Determine number of active flavours.
      const int nf = NF(Q, Thresholds);

      // Effective charges. The charges of the components with mh >
      // Q are set to zero.
      std::vector<double> EffCh;
      for (int k = 1; k <= 6; k++)
        EffCh.push_back((k > nf ? 0 : Ch[k-1]));

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = nf;
      FObj.P    = PDFObj.at(nf);
      FObj.skip = skip;
      // Single structure function components.
      for (int k = 0; k <= 6; k++)
        {
// *INDENT-OFF*
          FObj.ConvBasis.insert({k, (k == 0 ? DISNCBasis{EffCh} : DISNCBasis{k, EffCh[k-1]})});
// *INDENT-ON*
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), GLLO}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), GLNLO}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), GLNNLO.at(nf)}});
        }
      return FObj;
    };
    t.stop();

    return gLObj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> Initializeg1NCObjectsZM(Grid                const& g,
                                                                                                             std::vector<double> const& Thresholds,
                                                                                                             double              const& IntEps)
  {
    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDpol(g, Thresholds);

    report("Initializing StructureFunctionObjects for g1 NC Zero Mass... ");
    Timer t;

    // ===============================================================
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};

    // LO
    std::map<int, Operator> G1LO;
    G1LO.insert({DISNCBasis::CNS, Id});
    G1LO.insert({DISNCBasis::CS,  Id});
    G1LO.insert({DISNCBasis::CG,  Zero});

    // NLO
    std::map<int, Operator> G1NLO;
    const Operator O11ns{g, G11ns{}, IntEps};
    const Operator O11g {g, G11g{},  IntEps};
    G1NLO.insert({DISNCBasis::CNS, O11ns});
    G1NLO.insert({DISNCBasis::CS,  O11ns});
    G1NLO.insert({DISNCBasis::CG,  O11g});

    // NNLO
    std::map<int, std::map<int, Operator>> G1NNLO;
    const Operator O12ps{g, G12ps{}, IntEps};
    const Operator O12g {g, G12g{},  IntEps};
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator O12nsp{g, G12nsp{nf}, IntEps};
        const Operator O12t = O12nsp + 6 * O12ps;
        std::map<int, Operator> G1NNLOnf;
        G1NNLOnf.insert({DISNCBasis::CNS, O12nsp});
        G1NNLOnf.insert({DISNCBasis::CS,  O12t});
        G1NNLOnf.insert({DISNCBasis::CG,  O12g});
        G1NNLO.insert({nf, G1NNLOnf});
      }

    // Vector of distributions to skip
    const std::vector<int> skip = {2, 4, 6, 8, 10, 12};

    // Define object of the structure containing the DglapObjects
    const auto g1Obj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Determine number of active flavours.
      const int nf = NF(Q, Thresholds);

      // Effective charges. The charges of the components with mh >
      // Q are set to zero.
      std::vector<double> EffCh;
      for (int k = 1; k <= 6; k++)
        EffCh.push_back((k > nf ? 0 : Ch[k-1]));

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = nf;
      FObj.P    = PDFObj.at(nf);
      FObj.skip = skip;
      // Single structure function components.
      for (int k = 0; k <= 6; k++)
        {
// *INDENT-OFF*
          FObj.ConvBasis.insert({k, (k == 0 ? DISNCBasis{EffCh} : DISNCBasis{k, EffCh[k-1]})});
// *INDENT-ON*
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), G1LO}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), G1NLO}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), G1NNLO.at(nf)}});
        }
      return FObj;
    };
    t.stop();

    return g1Obj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2CCPlusObjectsZM(Grid                const& g,
                                                                                                                 std::vector<double> const& Thresholds,
                                                                                                                 double              const& IntEps)
  {
    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDOme(g, Thresholds);

    report("Initializing StructureFunctionObjects for ( F2(nu) + F2(nubar) ) / 2 Zero Mass... ");
    Timer t;

    // ===============================================================
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};

    // LO
    std::map<int, Operator> C2LO;
    C2LO.insert({DISCCBasis::CNS, Id});
    C2LO.insert({DISCCBasis::CS,  Id});
    C2LO.insert({DISCCBasis::CG,  Zero});

    // NLO
    std::map<int, Operator> C2NLO;
    const Operator O21ns{g, C21ns{}, IntEps};
    const Operator O21g {g, C21g{},  IntEps};
    C2NLO.insert({DISCCBasis::CNS, O21ns});
    C2NLO.insert({DISCCBasis::CS,  O21ns});
    C2NLO.insert({DISCCBasis::CG,  O21g});

    // NNLO
    std::map<int, std::map<int, Operator>> C2NNLO;
    const Operator O22ps{g, C22ps{}, IntEps};
    const Operator O22g {g, C22g{},  IntEps};
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator O22nsp{g, C22nsp{nf}, IntEps};
        const Operator O22t = O22nsp + 6 * O22ps;
        std::map<int, Operator> C2NNLOnf;
        C2NNLOnf.insert({DISCCBasis::CNS, O22nsp});
        C2NNLOnf.insert({DISCCBasis::CS,  O22t});
        C2NNLOnf.insert({DISCCBasis::CG,  O22g});
        C2NNLO.insert({nf, C2NNLOnf});
      }

    // NNNLO
    std::map<int, std::map<int, Operator>> C2NNNLO;
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator O23ps{g, C23ps{nf, false}, IntEps};
        const Operator O23g {g, C23g{nf, false},  IntEps};
        const Operator O23nsp{g, C23nsp{nf, false}, IntEps};
        const Operator O23t = O23nsp + 6 * O23ps;
        std::map<int, Operator> C2NNNLOnf;
        C2NNNLOnf.insert({DISCCBasis::CNS, O23nsp});
        C2NNNLOnf.insert({DISCCBasis::CS,  O23t});
        C2NNNLOnf.insert({DISCCBasis::CG,  O23g});
        C2NNNLO.insert({nf, C2NNNLOnf});
      }

    // Vector of distributions to skip
    const std::vector<int> skip = {2, 4, 6, 8, 10, 12};

    // Define object of the structure containing the DglapObjects
    const auto F2Obj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Determine number of active flavours.
      const int nf = NF(Q, Thresholds);

      // Effective charges.
      std::vector<double> EffCh;
      if (nf <= 3)
        EffCh = {Ch[0], Ch[1], 0, 0, 0, 0, 0, 0, 0};
      else if (nf == 4)
        EffCh = {Ch[0], Ch[1], 0, Ch[3], Ch[4], 0, 0, 0, 0};
      else if (nf == 5)
        EffCh = {Ch[0], Ch[1], Ch[2], Ch[3], Ch[4], Ch[5], 0, 0, 0};
      else
        EffCh = Ch;

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = nf;
      FObj.P    = PDFObj.at(nf);
      FObj.skip = skip;
      // Single structure function components.
      for (int k = 0; k <= 6; k++)
        {
          FObj.ConvBasis.insert({k, (k == 0 ? DISCCBasis{EffCh, false} : DISCCBasis{k, false, EffCh[k-1]})});
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C2LO}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C2NLO}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C2NNLO.at(nf)}});
          FObj.C3.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C2NNNLO.at(nf)}});
        }
      return FObj;
    };
    t.stop();

    return F2Obj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2CCMinusObjectsZM(Grid                const& g,
                                                                                                                  std::vector<double> const& Thresholds,
                                                                                                                  double              const& IntEps)
  {
    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDOme(g, Thresholds);

    report("Initializing StructureFunctionObjects for ( F2(nu) - F2(nubar) ) / 2 Zero Mass... ");
    Timer t;

    // ===============================================================
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};

    // LO
    std::map<int, Operator> C2LO;
    C2LO.insert({DISCCBasis::CNS, Id});
    C2LO.insert({DISCCBasis::CS,  Zero});
    C2LO.insert({DISCCBasis::CG,  Zero});

    // NLO
    std::map<int, Operator> C2NLO;
    const Operator O21ns{g, C21ns{}, IntEps};
    C2NLO.insert({DISCCBasis::CNS, O21ns});
    C2NLO.insert({DISCCBasis::CS,  Zero});
    C2NLO.insert({DISCCBasis::CG,  Zero});

    // NNLO
    std::map<int, std::map<int, Operator>> C2NNLO;
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator O22nsm{g, C22nsm{nf}, IntEps};
        std::map<int, Operator> C2NNLOnf;
        C2NNLOnf.insert({DISCCBasis::CNS, O22nsm});
        C2NNLOnf.insert({DISCCBasis::CS,  Zero});
        C2NNLOnf.insert({DISCCBasis::CG,  Zero});
        C2NNLO.insert({nf, C2NNLOnf});
      }

    // NNNLO
    std::map<int, std::map<int, Operator>> C2NNNLO;
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator O23nsm{g, C23nsm{nf, false}, IntEps};
        std::map<int, Operator> C2NNNLOnf;
        C2NNNLOnf.insert({DISCCBasis::CNS, O23nsm});
        C2NNNLOnf.insert({DISCCBasis::CS,  Zero});
        C2NNNLOnf.insert({DISCCBasis::CG,  Zero});
        C2NNNLO.insert({nf, C2NNNLOnf});
      }

    // Vector of distributions to skip
    const std::vector<int> skip = {0, 1, 2, 3, 5, 7, 9, 11};

    // Define object of the structure containing the DglapObjects
    const auto F2Obj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Determine number of active flavours.
      const int nf = NF(Q, Thresholds);

      // Effective charges.
      std::vector<double> EffCh;
      if (nf <= 3)
        EffCh = {Ch[0], Ch[1], 0, 0, 0, 0, 0, 0, 0};
      else if (nf == 4)
        EffCh = {Ch[0], Ch[1], 0, Ch[3], Ch[4], 0, 0, 0, 0};
      else if (nf == 5)
        EffCh = {Ch[0], Ch[1], Ch[2], Ch[3], Ch[4], Ch[5], 0, 0, 0};
      else
        EffCh = Ch;

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = nf;
      FObj.P    = PDFObj.at(nf);
      FObj.skip = skip;
      // Single structure function components.
      for (int k = 0; k <= 6; k++)
        {
          FObj.ConvBasis.insert({k, (k == 0 ? DISCCBasis{EffCh, false} : DISCCBasis{k, false, EffCh[k-1]})});
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C2LO}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C2NLO}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C2NNLO.at(nf)}});
          FObj.C3.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C2NNNLO.at(nf)}});
        }
      return FObj;
    };
    t.stop();

    return F2Obj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLCCPlusObjectsZM(Grid                const& g,
                                                                                                                 std::vector<double> const& Thresholds,
                                                                                                                 double              const& IntEps)
  {
    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDOme(g, Thresholds);

    report("Initializing StructureFunctionObjects for ( FL(nu) + FL(nubar) ) / 2 Zero Mass... ");
    Timer t;

    // ===============================================================
    const Operator Zero{g, Null{}, IntEps};

    // LO
    std::map<int, Operator> CLLO;
    CLLO.insert({DISCCBasis::CNS, Zero});
    CLLO.insert({DISCCBasis::CS,  Zero});
    CLLO.insert({DISCCBasis::CG,  Zero});

    // NLO
    std::map<int, Operator> CLNLO;
    const Operator OL1ns{g, CL1ns{}, IntEps};
    const Operator OL1g {g, CL1g{},  IntEps};
    CLNLO.insert({DISCCBasis::CNS, OL1ns});
    CLNLO.insert({DISCCBasis::CS,  OL1ns});
    CLNLO.insert({DISCCBasis::CG,  OL1g});

    // NNLO
    std::map<int, std::map<int, Operator>> CLNNLO;
    const Operator OL2ps{g, CL2ps{}, IntEps};
    const Operator OL2g {g, CL2g{},  IntEps};
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator OL2nsp{g, CL2nsp{nf}, IntEps};
        const Operator OL2t = OL2nsp + 6 * OL2ps;
        std::map<int, Operator> CLNNLOnf;
        CLNNLOnf.insert({DISCCBasis::CNS, OL2nsp});
        CLNNLOnf.insert({DISCCBasis::CS,  OL2t});
        CLNNLOnf.insert({DISCCBasis::CG,  OL2g});
        CLNNLO.insert({nf, CLNNLOnf});
      }

    // NNNLO
    std::map<int, std::map<int, Operator>> CLNNNLO;
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator OL3ps{g, CL3ps{nf, false}, IntEps};
        const Operator OL3g {g, CL3g{nf, false},  IntEps};
        const Operator OL3nsp{g, CL3nsp{nf, false}, IntEps};
        const Operator OL3t = OL3nsp + 6 * OL3ps;
        std::map<int, Operator> CLNNNLOnf;
        CLNNNLOnf.insert({DISCCBasis::CNS, OL3nsp});
        CLNNNLOnf.insert({DISCCBasis::CS,  OL3t});
        CLNNNLOnf.insert({DISCCBasis::CG,  OL3g});
        CLNNNLO.insert({nf, CLNNNLOnf});
      }

    // Vector of distributions to skip
    const std::vector<int> skip = {2, 4, 6, 8, 10, 12};

    // Define object of the structure containing the DglapObjects
    const auto FLObj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Determine number of active flavours.
      const int nf = NF(Q, Thresholds);

      // Effective charges.
      std::vector<double> EffCh;
      if (nf <= 3)
        EffCh = {Ch[0], Ch[1], 0, 0, 0, 0, 0, 0, 0};
      else if (nf == 4)
        EffCh = {Ch[0], Ch[1], 0, Ch[3], Ch[4], 0, 0, 0, 0};
      else if (nf == 5)
        EffCh = {Ch[0], Ch[1], Ch[2], Ch[3], Ch[4], Ch[5], 0, 0, 0};
      else
        EffCh = Ch;

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = nf;
      FObj.P    = PDFObj.at(nf);
      FObj.skip = skip;
      // Single structure function components.
      for (int k = 0; k <= 6; k++)
        {
          FObj.ConvBasis.insert({k, (k == 0 ? DISCCBasis{EffCh, false} : DISCCBasis{k, false, EffCh[k-1]})});
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), CLLO}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), CLNLO}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), CLNNLO.at(nf)}});
          FObj.C3.insert({k, Set<Operator>{FObj.ConvBasis.at(k), CLNNNLO.at(nf)}});
        }
      return FObj;
    };
    t.stop();

    return FLObj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLCCMinusObjectsZM(Grid                const& g,
                                                                                                                  std::vector<double> const& Thresholds,
                                                                                                                  double              const& IntEps)
  {
    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDOme(g, Thresholds);

    report("Initializing StructureFunctionObjects for ( FL(nu) - FL(nubar) ) / 2 Zero Mass... ");
    Timer t;

    // ===============================================================
    const Operator Zero{g, Null{}, IntEps};

    // LO
    std::map<int, Operator> CLLO;
    CLLO.insert({DISCCBasis::CNS, Zero});
    CLLO.insert({DISCCBasis::CS,  Zero});
    CLLO.insert({DISCCBasis::CG,  Zero});

    // NLO
    std::map<int, Operator> CLNLO;
    const Operator OL1ns{g, CL1ns{}, IntEps};
    CLNLO.insert({DISCCBasis::CNS, OL1ns});
    CLNLO.insert({DISCCBasis::CS,  Zero});
    CLNLO.insert({DISCCBasis::CG,  Zero});

    // NNLO
    std::map<int, std::map<int, Operator>> CLNNLO;
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator OL2nsm{g, CL2nsm{nf}, IntEps};
        std::map<int, Operator> CLNNLOnf;
        CLNNLOnf.insert({DISCCBasis::CNS, OL2nsm});
        CLNNLOnf.insert({DISCCBasis::CS,  Zero});
        CLNNLOnf.insert({DISCCBasis::CG,  Zero});
        CLNNLO.insert({nf, CLNNLOnf});
      }

    // NNNLO
    std::map<int, std::map<int, Operator>> CLNNNLO;
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator OL3nsm{g, CL3nsm{nf, false}, IntEps};
        std::map<int, Operator> CLNNNLOnf;
        CLNNNLOnf.insert({DISCCBasis::CNS, OL3nsm});
        CLNNNLOnf.insert({DISCCBasis::CS,  Zero});
        CLNNNLOnf.insert({DISCCBasis::CG,  Zero});
        CLNNNLO.insert({nf, CLNNNLOnf});
      }

    // Vector of distributions to skip
    const std::vector<int> skip = {0, 1, 2, 3, 5, 7, 9, 11};

    // Define object of the structure containing the DglapObjects
    const auto FLObj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Determine number of active flavours.
      const int nf = NF(Q, Thresholds);

      // Effective charges.
      std::vector<double> EffCh;
      if (nf <= 3)
        EffCh = {Ch[0], Ch[1], 0, 0, 0, 0, 0, 0, 0};
      else if (nf == 4)
        EffCh = {Ch[0], Ch[1], 0, Ch[3], Ch[4], 0, 0, 0, 0};
      else if (nf == 5)
        EffCh = {Ch[0], Ch[1], Ch[2], Ch[3], Ch[4], Ch[5], 0, 0, 0};
      else
        EffCh = Ch;

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = nf;
      FObj.P    = PDFObj.at(nf);
      FObj.skip = skip;
      // Single structure function components.
      for (int k = 0; k <= 6; k++)
        {
          FObj.ConvBasis.insert({k, (k == 0 ? DISCCBasis{EffCh, false} : DISCCBasis{k, false, EffCh[k-1]})});
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), CLLO}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), CLNLO}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), CLNNLO.at(nf)}});
          FObj.C3.insert({k, Set<Operator>{FObj.ConvBasis.at(k), CLNNNLO.at(nf)}});
        }
      return FObj;
    };
    t.stop();

    return FLObj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF3CCPlusObjectsZM(Grid                const& g,
                                                                                                                 std::vector<double> const& Thresholds,
                                                                                                                 double              const& IntEps)
  {
    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDOme(g, Thresholds);

    report("Initializing StructureFunctionObjects for ( F3(nu) + F3(nubar) ) / 2 Zero Mass... ");
    Timer t;

    // ===============================================================
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};

    // LO
    std::map<int, Operator> C3LO;
    C3LO.insert({DISCCBasis::CNS, Id});
    C3LO.insert({DISCCBasis::CS,  Id});
    C3LO.insert({DISCCBasis::CG,  Zero});

    // NLO
    std::map<int, Operator> C3NLO;
    const Operator O31ns{g, C31ns{}, IntEps};
    C3NLO.insert({DISCCBasis::CNS, O31ns});
    C3NLO.insert({DISCCBasis::CS,  O31ns});
    C3NLO.insert({DISCCBasis::CG,  Zero});

    // NNLO
    std::map<int, std::map<int, Operator>> C3NNLO;
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator O32nsp{g, C32nsp{nf}, IntEps};
        std::map<int, Operator> C3NNLOnf;
        C3NNLOnf.insert({DISCCBasis::CNS, O32nsp});
        C3NNLOnf.insert({DISCCBasis::CS,  O32nsp});
        C3NNLOnf.insert({DISCCBasis::CG,  Zero});
        C3NNLO.insert({nf, C3NNLOnf});
      }

    // NNNLO
    std::map<int, std::map<int, Operator>> C3NNNLO;
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator O33nsp{g, C33nsp{nf}, IntEps};
        std::map<int, Operator> C3NNNLOnf;
        C3NNNLOnf.insert({DISCCBasis::CNS, O33nsp});
        C3NNNLOnf.insert({DISCCBasis::CS,  O33nsp});
        C3NNNLOnf.insert({DISCCBasis::CG,  Zero});
        C3NNNLO.insert({nf, C3NNNLOnf});
      }

    // Vector of distributions to skip
    const std::vector<int> skip = {0, 1, 2, 4, 6, 8, 10, 12};

    // Define object of the structure containing the DglapObjects
    const auto F3Obj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Determine number of active flavours.
      const int nf = NF(Q, Thresholds);

      // Effective charges.
      std::vector<double> EffCh;
      if (nf <= 3)
        EffCh = {Ch[0], Ch[1], 0, 0, 0, 0, 0, 0, 0};
      else if (nf == 4)
        EffCh = {Ch[0], Ch[1], 0, Ch[3], Ch[4], 0, 0, 0, 0};
      else if (nf == 5)
        EffCh = {Ch[0], Ch[1], Ch[2], Ch[3], Ch[4], Ch[5], 0, 0, 0};
      else
        EffCh = Ch;

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = nf;
      FObj.P    = PDFObj.at(nf);
      FObj.skip = skip;
      // Single structure function components.
      for (int k = 0; k <= 6; k++)
        {
          FObj.ConvBasis.insert({k, (k == 0 ? DISCCBasis{EffCh, true} : DISCCBasis{k, true, EffCh[k-1]})});
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C3LO}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C3NLO}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C3NNLO.at(nf)}});
          FObj.C3.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C3NNNLO.at(nf)}});
        }
      return FObj;
    };
    t.stop();

    return F3Obj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF3CCMinusObjectsZM(Grid                const& g,
                                                                                                                  std::vector<double> const& Thresholds,
                                                                                                                  double              const& IntEps)
  {
    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDOme(g, Thresholds);

    report("Initializing StructureFunctionObjects for ( F3(nu) - F3(nubar) ) / 2 Zero Mass... ");
    Timer t;

    // ===============================================================
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};

    // LO
    std::map<int, Operator> C3LO;
    C3LO.insert({DISCCBasis::CNS, Id});
    C3LO.insert({DISCCBasis::CS,  Id});
    C3LO.insert({DISCCBasis::CG,  Zero});

    // NLO
    std::map<int, Operator> C3NLO;
    const Operator O31ns{g, C31ns{}, IntEps};
    C3NLO.insert({DISCCBasis::CNS, O31ns});
    C3NLO.insert({DISCCBasis::CS,  O31ns});
    C3NLO.insert({DISCCBasis::CG,  Zero});

    // NNLO
    std::map<int, std::map<int, Operator>> C3NNLO;
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator O32nsm{g, C32nsm{nf}, IntEps};
        std::map<int, Operator> C3NNLOnf;
        C3NNLOnf.insert({DISCCBasis::CNS, O32nsm});
        C3NNLOnf.insert({DISCCBasis::CS,  O32nsm});
        C3NNLOnf.insert({DISCCBasis::CG,  Zero});
        C3NNLO.insert({nf, C3NNLOnf});
      }

    // NNNLO
    std::map<int, std::map<int, Operator>> C3NNNLO;
    const Operator O33nsv{g, C33nsv{}, IntEps};
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator O33nsm{g, C33nsm{nf}, IntEps};
        const Operator O33t = O33nsm + 6 * O33nsv;
        std::map<int, Operator> C3NNNLOnf;
        C3NNNLOnf.insert({DISCCBasis::CNS, O33nsm});
        C3NNNLOnf.insert({DISCCBasis::CS,  O33t});
        C3NNNLOnf.insert({DISCCBasis::CG,  Zero});
        C3NNNLO.insert({nf, C3NNNLOnf});
      }

    // Vector of distributions to skip
    const std::vector<int> skip = {0, 1, 3, 5, 7, 9, 11};

    // Define object of the structure containing the DglapObjects
    const auto F3Obj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Determine number of active flavours.
      const int nf = NF(Q, Thresholds);

      // Effective charges.
      std::vector<double> EffCh;
      if (nf <= 3)
        EffCh = {Ch[0], Ch[1], 0, 0, 0, 0, 0, 0, 0};
      else if (nf == 4)
        EffCh = {Ch[0], Ch[1], 0, Ch[3], Ch[4], 0, 0, 0, 0};
      else if (nf == 5)
        EffCh = {Ch[0], Ch[1], Ch[2], Ch[3], Ch[4], Ch[5], 0, 0, 0};
      else
        EffCh = Ch;

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = nf;
      FObj.P    = PDFObj.at(nf);
      FObj.skip = skip;
      // Single structure function components.
      for (int k = 0; k <= 6; k++)
        {
          FObj.ConvBasis.insert({k, (k == 0 ? DISCCBasis{EffCh, true} : DISCCBasis{k, true, EffCh[k-1]})});
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C3LO}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C3NLO}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C3NNLO.at(nf)}});
          FObj.C3.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C3NNNLO.at(nf)}});
        }
      return FObj;
    };
    t.stop();

    return F3Obj;
  }

  //_____________________________________________________________________________
  // Function that initialises the massive CC structure functions. It
  // is common to F2, FL, and xF3, and to the "Plus" and "Minus"
  // combinations that involve T- and V-like distributions,
  // respectively.
  static std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeCCObjectsMassive(std::string              const& name,
                                                                                                                       Cm2CC::StructureFunction const& sf,
                                                                                                                       bool                     const& plus,
                                                                                                                       Grid                     const& g,
                                                                                                                       std::vector<double>      const& Masses,
                                                                                                                       double                   const& IntEps,
                                                                                                                       int                      const& nxi,
                                                                                                                       double                   const& ximin,
                                                                                                                       double                   const& ximax,
                                                                                                                       int                      const& intdeg,
                                                                                                                       double                   const& lambda)
  {
    // Make sure that the vector of masses contains all the 6 masses.
    if (Masses.size() != 6)
      throw std::runtime_error(error("Initialize" + name + "ObjectsMassive", "The vector of masses has to contain exactly 6 ordered masses."));

    // Determine number of active flavours
    int actnf = 0;
    for (auto const& m : Masses)
      if (m < eps8)
        actnf++;

    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDOme(g, std::vector<double>(actnf, 0.));

    report("Initializing StructureFunctionObjects for " + name + " Massive with " + std::to_string(actnf) + " active flavours... ");
    Timer t;

    // Structure function flags
    const bool Is3 = (sf == Cm2CC::F3);
    const bool IsL = (sf == Cm2CC::FL);

    // ===============================================================
    const auto Op = [=, &g] (Expression const& e) -> Operator { return Operator{g, e, IntEps}; };
    const Operator Id   = Op(Identity{});
    const Operator Zero = Op(Null{});

    // Function that combines non-singlet, pure-singlet, and gluon
    // coefficient functions into the operands of the convolution
    // basis. The sign is only relevant to the "Plus" combination of
    // F3 in which up- and down-type quarks contribute with opposite
    // signs. In this case, the non-singlet does not enter the singlet
    // coefficient function. For the "Minus" combinations, the role of
    // the pure singlet is played by the total-valence contribution
    // that is only present in F3.
    const auto Combine = [=] (Operator const& ns, Operator const& ps, Operator const& gl, int const& sgn) -> std::map<int, Operator>
    {
      if (plus)
        return {{DISCCBasis::CNS, ns}, {DISCCBasis::CS, (Is3 ? ( 6 * sgn ) * ps : ns + 6 * ps)}, {DISCCBasis::CG, sgn * gl}};
      else
        return {{DISCCBasis::CNS, ns}, {DISCCBasis::CS, (Is3 ? ns + 6 * ps : Zero)}, {DISCCBasis::CG, Zero}};
    };

    // Zero-mass coefficient functions for the light components up to
    // NNNLO.
    std::vector<std::map<int, Operator>> Light;
    if (sf == Cm2CC::F2)
      {
        Light.push_back(Combine(Op(Identity{}), Zero, Zero, 1));
        Light.push_back(Combine(Op(C21ns{}), Zero, (plus ? Op(C21g{}) : Zero), 1));
        Light.push_back(Combine((plus ? Op(C22nsp{actnf}) : Op(C22nsm{actnf})),
                                (plus ? Op(C22ps{}) : Zero), (plus ? Op(C22g{}) : Zero), 1));
        Light.push_back(Combine((plus ? Op(C23nsp{actnf, false}) : Op(C23nsm{actnf, false})),
                                (plus ? Op(C23ps{actnf, false}) : Zero), (plus ? Op(C23g{actnf, false}) : Zero), 1));
      }
    else if (sf == Cm2CC::FL)
      {
        Light.push_back(Combine(Zero, Zero, Zero, 1));
        Light.push_back(Combine(Op(CL1ns{}), Zero, (plus ? Op(CL1g{}) : Zero), 1));
        Light.push_back(Combine((plus ? Op(CL2nsp{actnf}) : Op(CL2nsm{actnf})),
                                (plus ? Op(CL2ps{}) : Zero), (plus ? Op(CL2g{}) : Zero), 1));
        Light.push_back(Combine((plus ? Op(CL3nsp{actnf, false}) : Op(CL3nsm{actnf, false})),
                                (plus ? Op(CL3ps{actnf, false}) : Zero), (plus ? Op(CL3g{actnf, false}) : Zero), 1));
      }
    else
      {
        Light.push_back(Combine(Op(Identity{}), Zero, Zero, 1));
        Light.push_back(Combine(Op(C31ns{}), Zero, Zero, 1));
        Light.push_back(Combine((plus ? Op(C32nsp{actnf}) : Op(C32nsm{actnf})), Zero, Zero, 1));
        Light.push_back(Combine((plus ? Op(C33nsp{actnf}) : Op(C33nsm{actnf})), (plus ? Zero : Op(C33nsv{})), Zero, 1));
      }

    // Massive coefficient functions tabulated in xi = Q2 / M2. The
    // tables are functions of the rescaled Bjorken variable. The
    // rescaling is applied upon evaluation.
    const auto Tabulate = [=] (std::function<Operator(double const&)> const& f) -> TabulateObject<Operator>
    {
      return TabulateObject<Operator>{[=] (double const& xi) -> Operator { return f(xi / ( 1 + xi )); }, nxi, ximin, ximax, intdeg, {}, lambda};
    };

    // NLO massive. Contrary to the NNLO, the F3 coefficient functions
    // do not include the factor lam due to the fact that x (rather
    // than the rescaled variable) multiplies F3.
    const TabulateObject<Operator> TabO1ns = Tabulate([=] (double const& lam) -> Operator
    {
      return (IsL ? Op(CmL1qCC{lam}) : (Is3 ? lam * Op(Cm31qCC{lam}) : Op(Cm21qCC{lam})));
    });
    const TabulateObject<Operator> TabO1g = Tabulate([=] (double const& lam) -> Operator
    {
      return (!plus ? 0 * Id : (IsL ? Op(CmL1gCC{lam}) : (Is3 ? lam * Op(Cm31gCC{lam}) : Op(Cm21gCC{lam}))));
    });

    // NNLO massive
    const auto Op2 = [=] (Cm2CC::Channel const& ch, double const& lam) -> Operator { return Op(Cm2CC{sf, ch, actnf, lam}); };
    const TabulateObject<Operator> TabO2ns = Tabulate([=] (double const& lam) -> Operator { return Op2(Cm2CC::QNS, lam) + ( plus ? 1 : - 1 ) * Op2(Cm2CC::QBNS, lam); });
    const TabulateObject<Operator> TabO2ps = Tabulate([=] (double const& lam) -> Operator { return (plus ? Op2(Cm2CC::PS, lam) : 0 * Id); });
    const TabulateObject<Operator> TabO2g  = Tabulate([=] (double const& lam) -> Operator { return (plus ? Op2(Cm2CC::G,  lam) : 0 * Id); });
    const TabulateObject<Operator> TabO23h = Tabulate([=] (double const& lam) -> Operator { return Op2(Cm2CC::Q3H, lam); });
    const TabulateObject<Operator> TabO22h = Tabulate([=] (double const& lam) -> Operator { return Op2(Cm2CC::Q2H, lam); });
    const TabulateObject<Operator> TabO20h = Tabulate([=] (double const& lam) -> Operator { return Op2(Cm2CC::Q0H, lam); });

    // Vector of distributions to skip
    const std::vector<int> skip = (plus ? std::vector<int> {2, 4, 6, 8, 10, 12} : (Is3 ? std::vector<int>{0, 1, 3, 5, 7, 9, 11} : std::vector<int>{0, 1, 2, 3, 5, 7, 9, 11}));

    // Define object of the structure containing the DglapObjects
    const auto FCCObj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = actnf;
      FObj.P    = PDFObj.at(actnf);
      FObj.skip = skip;

      // Set of vanishing coefficient functions
      const std::vector<std::map<int, Operator>> Not(4, {{DISCCBasis::CNS, Zero}, {DISCCBasis::CS, Zero}, {DISCCBasis::CG, Zero}});

      // Coefficient functions for the production of one single heavy
      // quark for all heavy flavours. No NNNLO corrections available.
      std::map<int, std::vector<std::map<int, Operator>>> Heavy;
      std::vector<std::map<int, Operator>> LightQ = Light;
      for (int h = actnf + 1; h <= 6; h++)
        {
          // Compute value of xi and check that it is within the
          // allowed interpolation range.
          const double xi = pow(Q / Masses[h-1], 2);
          Heavy.insert({h, Not});
          if (xi < ximin || xi > ximax)
            continue;

          // Rescaling factors
          const double lam  = xi / ( 1 + xi );
          const double eta1 = Cm2CC::Rescaling(Cm2CC::QNS, lam);
          const double eta2 = Cm2CC::Rescaling(Cm2CC::Q2H, lam);
          const double eta3 = Cm2CC::Rescaling(Cm2CC::Q3H, lam);

          // Up-type (down-type) quarks have even (odd) index
          const int sgn = (Is3 && h % 2 != 0 ? - 1 : 1);

          // LO
          Heavy.at(h)[0] = Combine((IsL ? 1 - lam : (Is3 ? lam : 1)) * Operator{Id, eta1}, Zero, Zero, sgn);

          // NLO
          Heavy.at(h)[1] = Combine(Operator{TabO1ns.Evaluate(xi), eta1}, Zero, (plus ? Operator{TabO1g.Evaluate(xi), eta1} : Zero), sgn);

          // NNLO
          Heavy.at(h)[2] = Combine(Operator{TabO2ns.Evaluate(xi), eta1} + Operator{TabO23h.Evaluate(xi), eta3},
                                   (plus ? Operator{TabO2ps.Evaluate(xi), eta1} : Zero), (plus ? Operator{TabO2g.Evaluate(xi), eta1} : Zero), sgn);

          // Massive corrections to the light components
          const std::map<int, Operator> lc = Combine(Operator{TabO20h.Evaluate(xi), 1} + Operator{TabO22h.Evaluate(xi), eta2}, Zero, Zero, 1);
          for (auto const& o : lc)
            LightQ[2].at(o.first) += o.second;
        }

      // Structure function components. Those in which both quarks are
      // massive are not available and are set to zero.
      std::vector<std::map<int, Operator>> Tot(4);
      std::map<int, std::vector<ConvolutionMap::rule>> TotRules;
      for (int k = 1; k <= 9; k++)
        {
          // Convolution basis. Get rid of the rules relative to the
          // distributions to be skipped.
          const DISCCBasis Basis{k, Is3, Ch[k-1]};
          std::map<int, std::vector<ConvolutionMap::rule>> Rules = Basis.GetRules();
          for (int const& s : skip)
            Rules.erase(s);
          ConvolutionMap CMap{Basis.GetName()};
          CMap.SetRules(Rules);
          FObj.ConvBasis.insert({k, CMap});

          // Select coefficient functions according to the indices of
          // the up- and down-type quarks.
          const int up = 2 * Basis.Vij.at(k).first;
          const int dw = 2 * Basis.Vij.at(k).second - 1;
          const std::vector<std::map<int, Operator>>& Cf = (std::max(up, dw) <= actnf ? LightQ : (std::min(up, dw) <= actnf ? Heavy.at(std::max(up, dw)) : Not));
          FObj.C0.insert({k, Set<Operator>{CMap, Cf[0]}});
          FObj.C1.insert({k, Set<Operator>{CMap, Cf[1]}});
          FObj.C2.insert({k, Set<Operator>{CMap, Cf[2]}});
          FObj.C3.insert({k, Set<Operator>{CMap, Cf[3]}});

          // Total structure functions. Since the coefficient
          // functions depend on the component, there is one operand
          // per distribution.
          for (auto const& r : Rules)
            {
              TotRules[r.first] = {{r.first, r.first, 1}};
              for (int i = 0; i < 4; i++)
                {
                  const Operator c = r.second[0].coefficient * Cf[i].at(r.second[0].operand);
                  const auto it = Tot[i].find(r.first);
                  if (it == Tot[i].end())
                    Tot[i].insert({r.first, c});
                  else
                    it->second += c;
                }
            }
        }
      ConvolutionMap TMap{"DISCCBasis_totmassive"};
      TMap.SetRules(TotRules);
      FObj.ConvBasis.insert({0, TMap});
      FObj.C0.insert({0, Set<Operator>{TMap, Tot[0]}});
      FObj.C1.insert({0, Set<Operator>{TMap, Tot[1]}});
      FObj.C2.insert({0, Set<Operator>{TMap, Tot[2]}});
      FObj.C3.insert({0, Set<Operator>{TMap, Tot[3]}});
      return FObj;
    };
    t.stop();

    return FCCObj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2CCPlusObjectsMassive(Grid                const& g,
                                                                                                                      std::vector<double> const& Masses,
                                                                                                                      double              const& IntEps,
                                                                                                                      int                 const& nxi,
                                                                                                                      double              const& ximin,
                                                                                                                      double              const& ximax,
                                                                                                                      int                 const& intdeg,
                                                                                                                      double              const& lambda)
  {
    return InitializeCCObjectsMassive("F2CCPlus", Cm2CC::F2, true, g, Masses, IntEps, nxi, ximin, ximax, intdeg, lambda);
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2CCMinusObjectsMassive(Grid                const& g,
                                                                                                                       std::vector<double> const& Masses,
                                                                                                                       double              const& IntEps,
                                                                                                                       int                 const& nxi,
                                                                                                                       double              const& ximin,
                                                                                                                       double              const& ximax,
                                                                                                                       int                 const& intdeg,
                                                                                                                       double              const& lambda)
  {
    return InitializeCCObjectsMassive("F2CCMinus", Cm2CC::F2, false, g, Masses, IntEps, nxi, ximin, ximax, intdeg, lambda);
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLCCPlusObjectsMassive(Grid                const& g,
                                                                                                                      std::vector<double> const& Masses,
                                                                                                                      double              const& IntEps,
                                                                                                                      int                 const& nxi,
                                                                                                                      double              const& ximin,
                                                                                                                      double              const& ximax,
                                                                                                                      int                 const& intdeg,
                                                                                                                      double              const& lambda)
  {
    return InitializeCCObjectsMassive("FLCCPlus", Cm2CC::FL, true, g, Masses, IntEps, nxi, ximin, ximax, intdeg, lambda);
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLCCMinusObjectsMassive(Grid                const& g,
                                                                                                                       std::vector<double> const& Masses,
                                                                                                                       double              const& IntEps,
                                                                                                                       int                 const& nxi,
                                                                                                                       double              const& ximin,
                                                                                                                       double              const& ximax,
                                                                                                                       int                 const& intdeg,
                                                                                                                       double              const& lambda)
  {
    return InitializeCCObjectsMassive("FLCCMinus", Cm2CC::FL, false, g, Masses, IntEps, nxi, ximin, ximax, intdeg, lambda);
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF3CCPlusObjectsMassive(Grid                const& g,
                                                                                                                      std::vector<double> const& Masses,
                                                                                                                      double              const& IntEps,
                                                                                                                      int                 const& nxi,
                                                                                                                      double              const& ximin,
                                                                                                                      double              const& ximax,
                                                                                                                      int                 const& intdeg,
                                                                                                                      double              const& lambda)
  {
    return InitializeCCObjectsMassive("F3CCPlus", Cm2CC::F3, true, g, Masses, IntEps, nxi, ximin, ximax, intdeg, lambda);
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF3CCMinusObjectsMassive(Grid                const& g,
                                                                                                                       std::vector<double> const& Masses,
                                                                                                                       double              const& IntEps,
                                                                                                                       int                 const& nxi,
                                                                                                                       double              const& ximin,
                                                                                                                       double              const& ximax,
                                                                                                                       int                 const& intdeg,
                                                                                                                       double              const& lambda)
  {
    return InitializeCCObjectsMassive("F3CCMinus", Cm2CC::F3, false, g, Masses, IntEps, nxi, ximin, ximax, intdeg, lambda);
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2NCObjectsMassive(Grid                const& g,
                                                                                                                  std::vector<double> const& Masses,
                                                                                                                  double              const& IntEps,
                                                                                                                  int                 const& nxi,
                                                                                                                  double              const& ximin,
                                                                                                                  double              const& ximax,
                                                                                                                  int                 const& intdeg,
                                                                                                                  double              const& lambda,
                                                                                                                  double              const& IModThr,
                                                                                                                  double              const& IModAsy,
                                                                                                                  double              const& DampPow)
  {
    // Make sure that the vector of masses contains all the 6 masses.
    if (Masses.size() != 6)
      throw std::runtime_error(error("InitializeF2NCObjectsMassive", "The vector of masses has to contain exactly 6 ordered masses."));

    // Determine number of active flavours
    int actnf = 0;
    for (auto const& m : Masses)
      if (m < eps8)
        actnf++;

    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDOme(g, std::vector<double>(actnf, 0.));

    report("Initializing StructureFunctionObjects for F2 NC Massive with " + std::to_string(actnf) + " active flavours... ");
    Timer t;

    // ===============================================================
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};

    // Zero Mass coefficient functions
    // LO
    std::map<int, Operator> C2LO;
    C2LO.insert({DISNCBasis::CNS, Id});
    C2LO.insert({DISNCBasis::CS,  Id});
    C2LO.insert({DISNCBasis::CG,  Zero});

    // NLO massless
    std::map<int, Operator> C2NLO;
    const Operator O21ns{g, C21ns{}, IntEps};
    const Operator O21g {g, C21g{},  IntEps};
    C2NLO.insert({DISNCBasis::CNS, O21ns});
    C2NLO.insert({DISNCBasis::CS,  O21ns});
    C2NLO.insert({DISNCBasis::CG,  O21g});

    // NNLO massless
    const Operator O22ps {g, C22ps{},       IntEps};
    const Operator O22g  {g, C22g{},        IntEps};
    const Operator O22nsp{g, C22nsp{actnf}, IntEps};

    // NNNLO massless
    const Operator O23ps {g, C23ps{actnf},  IntEps};
    const Operator O23g  {g, C23g{actnf},   IntEps};
    const Operator O23nsp{g, C23nsp{actnf}, IntEps};
    const Operator O23t = O23nsp + 6 * O23ps;

    // Same as above with the fl11 contributions separated out, to be
    // used with their own charges (see Fl11Charges). The fl11
    // operands vanish below O(as^3).
    const Operator O23ps0 {g, C23ps{actnf, false},  IntEps};
    const Operator O23g0  {g, C23g{actnf, false},   IntEps};
    const Operator O23nsp0{g, C23nsp{actnf, false}, IntEps};
    const Operator O23t0 = O23nsp0 + 6 * O23ps0;
    const Operator O23q11{g, C23q11{}, IntEps};
    const Operator O23g11{g, C23g11{}, IntEps};
    std::map<int, Operator> C2LO11  = C2LO;
    std::map<int, Operator> C2NLO11 = C2NLO;
    for (auto m : {&C2LO11, &C2NLO11})
      {
        m->insert({DISNCBasis::CQ11, Zero});
        m->insert({DISNCBasis::CG11, Zero});
      }

    // Massive coefficient functions
    // Null set of operator needed for the massive LO coefficient
    // functions.
    std::map<int, Operator> Not;
    Not.insert({DISNCBasis::CNS, Zero});
    Not.insert({DISNCBasis::CS,  Zero});
    Not.insert({DISNCBasis::CG,  Zero});

    // NLO massive
    const TabulateObject<Operator> TabO21g{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        return Operator{g, Cm21gNC{teta}, IntEps};
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // NNLO massive
    const TabulateObject<Operator> TabO22ns{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        return Operator{g, Cm22nsNC{teta}, IntEps};
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabO22s{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        const Operator O22psc{g, Cm22psNC{teta}, IntEps};
        const Operator O22psl{g, Cm22barpsNC{teta}, IntEps};
        return 6 * ( O22psc + log(xi) * O22psl );
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabO22g{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        const Operator O22gc{g, Cm22gNC{teta}, IntEps};
        const Operator O22gl{g, Cm22bargNC{teta}, IntEps};
        return O22gc + log(xi) * O22gl;
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // NNNLO massive (no non-singlet currently available)
    // Beta-function and splitting-function coefficients (easier to
    // recompute them rather than extracting them from PDFObj).
    const double beta0 = beta0qcd(actnf);
    const double beta1 = beta1qcd(actnf);
    const Operator p0qq{g, P0ns{},      IntEps};
    const Operator p0qg{g, P0qg{actnf}, IntEps};
    const Operator p0gq{g, P0gq{},      IntEps};
    const Operator p0gg{g, P0gg{actnf}, IntEps};
    const Operator p1gq{g, P1gq{actnf}, IntEps};
    const Operator p1gg{g, P1gg{actnf}, IntEps};
    const TabulateObject<Operator> TabO23s{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        const double lxi  = log(xi);
        const double lxi2 = lxi * lxi;
        const Operator O21g {g, Cm21gNC{teta},                       IntEps};
        const Operator O22g {g, Cm22gNC{teta},                       IntEps};
        const Operator O22ps{g, Cm22psNC{teta},                      IntEps};
        const Operator O23ps{g, Cm2a3psNC{actnf, teta, IModAsy, DampPow, false}, IntEps};
        return 6 * ( O23ps - lxi * ( O21g * p1gq + O22g * p0gq + O22ps * p0qq - 2 * beta0 * O22ps )
                     + lxi2 / 2 * ( O21g * p0gg * p0gq + O21g * p0qq * p0gq - 3 * beta0 * O21g * p0gq ) );
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabO23g{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        const double lxi  = log(xi);
        const double lxi2 = lxi * lxi;
        const Operator O21g {g, Cm21gNC{teta},                      IntEps};
        const Operator O22g {g, Cm22gNC{teta},                      IntEps};
        const Operator O22ps{g, Cm22psNC{teta},                     IntEps};
        const Operator O23g {g, Cm2a3gNC{actnf, teta, IModThr, IModAsy, DampPow, false}, IntEps};
        return O23g - lxi * ( O21g * p1gg - beta1 * O21g + O22ps * p0qg + O22g * p0gg - 2 * beta0 * O22g )
               + lxi2 / 2 * ( O21g * p0gg * p0gg + O21g * p0gq * p0qg - 3 * beta0 * O21g * p0gg + 2 * pow(beta0, 2) * O21g );
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // Vector of distributions to skip
    const std::vector<int> skip = {2, 4, 6, 8, 10, 12};

    // Define object of the structure containing the DglapObjects
    const auto F2Obj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // fl11 charges, if provided
      const bool fl11 = (Ch.size() == 30);
      const std::vector<double> Ch11 = (fl11 ? Fl11Charges(Ch, actnf) : std::vector<double>{});

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = actnf;
      FObj.P    = PDFObj.at(actnf);
      FObj.skip = skip;

      // Start with the heavy-quark structure function components.
      const double Q2  = Q * Q;
      Operator lNNLOns = O22nsp;
      for (int k = actnf + 1; k <= 6; k++)
        {
          // Compute value of xi.
          const double M2 = Masses[k-1] * Masses[k-1];
          const double xi = Q2 / M2;

          // Boolean that defines whether xi is withing the allowed
          // interpolation range
          const bool xiin = xi >= ximin && xi <= ximax;

          // Convolution Basis
          FObj.ConvBasis.insert({k, DISNCBasis{k, Ch[k-1]}});

          // Set LO non-singlet and singlet coefficient
          // functions to zero (gluon is already zero).
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), Not}});

          // Now insert NLO
          std::map<int, Operator> NLO;
          NLO.insert({DISNCBasis::CNS, Zero});
          NLO.insert({DISNCBasis::CS,  Zero});
          NLO.insert({DISNCBasis::CG,  (xiin ? TabO21g.Evaluate(xi) : Zero)});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), NLO}});

          // Now insert NNLO
          std::map<int, Operator> NNLO;
          NNLO.insert({DISNCBasis::CNS, Zero});
          NNLO.insert({DISNCBasis::CS,  (xiin ? TabO22s.Evaluate(xi) : Zero)});
          NNLO.insert({DISNCBasis::CG,  (xiin ? TabO22g.Evaluate(xi) : Zero)});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), NNLO}});

          // Include the massive bit to the non-singlet coefficient
          // function needed for the light structure functions.
          if (xiin)
            lNNLOns += TabO22ns.Evaluate(xi);

          // Now insert NNNLO
          std::map<int, Operator> NNNLO;
          NNNLO.insert({DISNCBasis::CNS, Zero});
          NNNLO.insert({DISNCBasis::CS,  (xiin ? TabO23s.Evaluate(xi) : Zero)});
          NNNLO.insert({DISNCBasis::CG,  (xiin ? TabO23g.Evaluate(xi) : Zero)});
          FObj.C3.insert({k, Set<Operator>{FObj.ConvBasis.at(k), NNNLO}});
        }

      // Now fill in the light components. To be updated in the loop
      // over the heavy component (not true for the NNNLO bit because
      // of the absence of the non-singlet contribution, but keep it
      // here for coherence).
      std::map<int, Operator> C2NNLO;
      C2NNLO.insert({DISNCBasis::CNS, lNNLOns});
      C2NNLO.insert({DISNCBasis::CS,  lNNLOns + 6 * O22ps});
      C2NNLO.insert({DISNCBasis::CG,  O22g});

      std::map<int, Operator> C2NNNLO;
      C2NNNLO.insert({DISNCBasis::CNS, (fl11 ? O23nsp0 : O23nsp)});
      C2NNNLO.insert({DISNCBasis::CS,  (fl11 ? O23t0 : O23t)});
      C2NNNLO.insert({DISNCBasis::CG,  (fl11 ? O23g0 : O23g)});

      // fl11 operands
      if (fl11)
        {
          C2NNLO.insert({DISNCBasis::CQ11, Zero});
          C2NNLO.insert({DISNCBasis::CG11, Zero});
          C2NNNLO.insert({DISNCBasis::CQ11, O23q11});
          C2NNNLO.insert({DISNCBasis::CG11, O23g11});
        }

      for (int k = 1; k <= actnf; k++)
        {
          // Convolution Basis
          FObj.ConvBasis.insert({k, (fl11 ? DISNCBasis{k, Ch[k-1], Ch11[k-1]} : DISNCBasis{k, Ch[k-1]})});
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), (fl11 ? C2LO11 : C2LO)}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), (fl11 ? C2NLO11 : C2NLO)}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C2NNLO}});
          FObj.C3.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C2NNNLO}});
        }

      // Total structure function. This simple construction is based
      // on the fact that up to O(as^2) there are no non-singlet
      // contributions to the massive components. No non-singlet
      // included also at O(as^3).
      std::vector<double> ChL(6, 0.);
      std::map<int, Operator> C2NLOtot   = (fl11 ? C2NLO11 : C2NLO);
      std::map<int, Operator> C2NNLOtot  = C2NNLO;
      std::map<int, Operator> C2NNNLOtot = C2NNNLO;
      for (int k = 0; k < actnf; k++)
        ChL[k] += Ch[k];
      const double SumChL = accumulate(ChL.begin(), ChL.end(), 0.);
      for (int k = actnf + 1; k <= 6; k++)
        {
          const double wch = Ch[k-1] / SumChL;
          C2NLOtot.at(DISNCBasis::CG)   += wch * FObj.C1.at(k).GetObjects().at(DISNCBasis::CG);
          C2NNLOtot.at(DISNCBasis::CS)  += wch * FObj.C2.at(k).GetObjects().at(DISNCBasis::CS);
          C2NNLOtot.at(DISNCBasis::CG)  += wch * FObj.C2.at(k).GetObjects().at(DISNCBasis::CG);
          C2NNNLOtot.at(DISNCBasis::CS) += wch * FObj.C3.at(k).GetObjects().at(DISNCBasis::CS);
          C2NNNLOtot.at(DISNCBasis::CG) += wch * FObj.C3.at(k).GetObjects().at(DISNCBasis::CG);
        }

      FObj.ConvBasis.insert({0, (fl11 ? DISNCBasis{ChL, Ch11} : DISNCBasis{ChL})});
      FObj.C0.insert({0, Set<Operator>{FObj.ConvBasis.at(0), (fl11 ? C2LO11 : C2LO)}});
      FObj.C1.insert({0, Set<Operator>{FObj.ConvBasis.at(0), C2NLOtot}});
      FObj.C2.insert({0, Set<Operator>{FObj.ConvBasis.at(0), C2NNLOtot}});
      FObj.C3.insert({0, Set<Operator>{FObj.ConvBasis.at(0), C2NNNLOtot}});
      return FObj;
    };
    t.stop();

    return F2Obj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLNCObjectsMassive(Grid                const& g,
                                                                                                                  std::vector<double> const& Masses,
                                                                                                                  double              const& IntEps,
                                                                                                                  int                 const& nxi,
                                                                                                                  double              const& ximin,
                                                                                                                  double              const& ximax,
                                                                                                                  int                 const& intdeg,
                                                                                                                  double              const& lambda,
                                                                                                                  double              const& IModThr,
                                                                                                                  double              const& IModAsy,
                                                                                                                  double              const& DampPow)
  {
    // Make sure that the vector of masses contains all the 6 masses.
    if (Masses.size() != 6)
      throw std::runtime_error(error("InitializeFLNCObjectsMassive", "The vector of masses has to contain exactly 6 ordered masses."));

    // Determine number of active flavours
    int actnf = 0;
    for (auto const& m : Masses)
      if (m < eps8)
        actnf++;

    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDOme(g, std::vector<double>(actnf, 0.));

    report("Initializing StructureFunctionObjects for FL NC Massive with " + std::to_string(actnf) + " active flavours... ");
    Timer t;

    // ===============================================================
    const Operator Zero{g, Null{}, IntEps};

    // Zero Mass coefficient functions
    // LO
    std::map<int, Operator> CLLO;
    CLLO.insert({DISNCBasis::CNS, Zero});
    CLLO.insert({DISNCBasis::CS,  Zero});
    CLLO.insert({DISNCBasis::CG,  Zero});

    // NLO massless
    std::map<int, Operator> CLNLO;
    const Operator OL1ns{g, CL1ns{}, IntEps};
    const Operator OL1g {g, CL1g{},  IntEps};
    CLNLO.insert({DISNCBasis::CNS, OL1ns});
    CLNLO.insert({DISNCBasis::CS,  OL1ns});
    CLNLO.insert({DISNCBasis::CG,  OL1g});

    // NNLO massless
    const Operator OL2ps {g, CL2ps{},       IntEps};
    const Operator OL2g  {g, CL2g{},        IntEps};
    const Operator OL2nsp{g, CL2nsp{actnf}, IntEps};

    // NNNLO massless
    const Operator OL3ps {g, CL3ps{actnf},  IntEps};
    const Operator OL3g  {g, CL3g{actnf},   IntEps};
    const Operator OL3nsp{g, CL3nsp{actnf}, IntEps};
    const Operator OL3t = OL3nsp + 6 * OL3ps;

    // Same as above with the fl11 contributions separated out, to be
    // used with their own charges (see Fl11Charges). The fl11
    // operands vanish below O(as^3).
    const Operator OL3ps0 {g, CL3ps{actnf, false},  IntEps};
    const Operator OL3g0  {g, CL3g{actnf, false},   IntEps};
    const Operator OL3nsp0{g, CL3nsp{actnf, false}, IntEps};
    const Operator OL3t0 = OL3nsp0 + 6 * OL3ps0;
    const Operator OL3q11{g, CL3q11{}, IntEps};
    const Operator OL3g11{g, CL3g11{}, IntEps};
    std::map<int, Operator> CLLO11  = CLLO;
    std::map<int, Operator> CLNLO11 = CLNLO;
    for (auto m : {&CLLO11, &CLNLO11})
      {
        m->insert({DISNCBasis::CQ11, Zero});
        m->insert({DISNCBasis::CG11, Zero});
      }

    // Massive coefficient functions
    // Null set of operator needed for the massive LO coefficient
    // functions.
    std::map<int, Operator> Not;
    Not.insert({DISNCBasis::CNS, Zero});
    Not.insert({DISNCBasis::CS,  Zero});
    Not.insert({DISNCBasis::CG,  Zero});

    // NLO massive
    const TabulateObject<Operator> TabOL1g{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        return Operator{g, CmL1gNC{teta}, IntEps};
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // NNLO massive
    const TabulateObject<Operator> TabOL2ns{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        return Operator{g, CmL2nsNC{teta}, IntEps};
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabOL2s{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        const Operator OL2psc{g, CmL2psNC{teta}, IntEps};
        const Operator OL2psl{g, CmL2barpsNC{teta}, IntEps};
        return 6 * ( OL2psc + log(xi) * OL2psl );
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabOL2g{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        const Operator OL2gc{g, CmL2gNC{teta}, IntEps};
        const Operator OL2gl{g, CmL2bargNC{teta}, IntEps};
        return OL2gc + log(xi) * OL2gl;
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // NNNLO massive (no non-singlet currently available)
    // Beta-function and splitting-function coefficients (easier to
    // recompute them rather than extracting them from PDFObj).
    const double beta0 = beta0qcd(actnf);
    const double beta1 = beta1qcd(actnf);
    const Operator p0qq{g, P0ns{},      IntEps};
    const Operator p0qg{g, P0qg{actnf}, IntEps};
    const Operator p0gq{g, P0gq{},      IntEps};
    const Operator p0gg{g, P0gg{actnf}, IntEps};
    const Operator p1gq{g, P1gq{actnf}, IntEps};
    const Operator p1gg{g, P1gg{actnf}, IntEps};
    const TabulateObject<Operator> TabOL3s{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        const double lxi  = log(xi);
        const double lxi2 = lxi * lxi;
        const Operator OL1g {g, CmL1gNC{teta},                       IntEps};
        const Operator OL2g {g, CmL2gNC{teta},                       IntEps};
        const Operator OL2ps{g, CmL2psNC{teta},                      IntEps};
        const Operator OL3ps{g, CmLa3psNC{actnf, teta, IModAsy, DampPow, false}, IntEps};
        return 6 * ( OL3ps - lxi * ( OL1g * p1gq + OL2g * p0gq + OL2ps * p0qq - 2 * beta0 * OL2ps )
                     + lxi2 / 2 * ( OL1g * p0gg * p0gq + OL1g * p0qq * p0gq - 3 * beta0 * OL1g * p0gq ) );
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabOL3g{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        const double lxi  = log(xi);
        const double lxi2 = lxi * lxi;
        const Operator OL1g {g, CmL1gNC{teta},                      IntEps};
        const Operator OL2g {g, CmL2gNC{teta},                      IntEps};
        const Operator OL2ps{g, CmL2psNC{teta},                     IntEps};
        const Operator OL3g {g, CmLa3gNC{actnf, teta, IModThr, IModAsy, DampPow, false}, IntEps};
        return OL3g - lxi * ( OL1g * p1gg - beta1 * OL1g + OL2ps * p0qg + OL2g * p0gg - 2 * beta0 * OL2g )
               + lxi2 / 2 * ( OL1g * p0gg * p0gg + OL1g * p0gq * p0qg - 3 * beta0 * OL1g * p0gg+ 2 * pow(beta0, 2) * OL1g );
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // Vector of distributions to skip
    const std::vector<int> skip = {2, 4, 6, 8, 10, 12};

    // Define object of the structure containing the DglapObjects
    const auto FLObj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // fl11 charges, if provided
      const bool fl11 = (Ch.size() == 30);
      const std::vector<double> Ch11 = (fl11 ? Fl11Charges(Ch, actnf) : std::vector<double>{});

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = actnf;
      FObj.P    = PDFObj.at(actnf);
      FObj.skip = skip;

      // Start with the heavy quark structure function components.
      const double Q2  = Q * Q;
      Operator lNNLOns = OL2nsp;
      for (int k = actnf + 1; k <= 6; k++)
        {
          // Compute value of xi.
          const double M2 = Masses[k-1] * Masses[k-1];
          const double xi = Q2 / M2;

          // Boolean that defines whether xi is withing the allowed
          // interpolation range
          const bool xiin = xi >= ximin && xi <= ximax;

          // Convolution Basis
          FObj.ConvBasis.insert({k, DISNCBasis{k, Ch[k-1]}});

          // Set LO non-singlet and singlet coefficient
          // functions to zero (gluon is already zero).
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), Not}});

          // Now insert NLO
          std::map<int, Operator> NLO;
          NLO.insert({DISNCBasis::CNS, Zero});
          NLO.insert({DISNCBasis::CS,  Zero});
          NLO.insert({DISNCBasis::CG,  (xiin ? TabOL1g.Evaluate(xi) : Zero)});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), NLO}});

          // Now insert NNLO
          std::map<int, Operator> NNLO;
          NNLO.insert({DISNCBasis::CNS, Zero});
          NNLO.insert({DISNCBasis::CS,  (xiin ? TabOL2s.Evaluate(xi) : Zero)});
          NNLO.insert({DISNCBasis::CG,  (xiin ? TabOL2g.Evaluate(xi) : Zero)});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), NNLO}});

          // Include the massive bit to the non-singlet coefficient
          // function needed for the light structure functions.
          if (xiin)
            lNNLOns += TabOL2ns.Evaluate(xi);

          // Now insert NNNLO
          std::map<int, Operator> NNNLO;
          NNNLO.insert({DISNCBasis::CNS, Zero});
          NNNLO.insert({DISNCBasis::CS,  (xiin ? TabOL3s.Evaluate(xi) : Zero)});
          NNNLO.insert({DISNCBasis::CG,  (xiin ? TabOL3g.Evaluate(xi) : Zero)});
          FObj.C3.insert({k, Set<Operator>{FObj.ConvBasis.at(k), NNNLO}});
        }

      // Now fill in the light components. To be updated in the loop
      // over the heavy component (not true for the NNNLO bit because
      // of the absence of the non-singlet contribution, but keep it
      // here for coherence).
      std::map<int, Operator> CLNNLO;
      CLNNLO.insert({DISNCBasis::CNS, lNNLOns});
      CLNNLO.insert({DISNCBasis::CS,  lNNLOns + 6 * OL2ps});
      CLNNLO.insert({DISNCBasis::CG,  OL2g});

      std::map<int, Operator> CLNNNLO;
      CLNNNLO.insert({DISNCBasis::CNS, (fl11 ? OL3nsp0 : OL3nsp)});
      CLNNNLO.insert({DISNCBasis::CS,  (fl11 ? OL3t0 : OL3t)});
      CLNNNLO.insert({DISNCBasis::CG,  (fl11 ? OL3g0 : OL3g)});

      // fl11 operands
      if (fl11)
        {
          CLNNLO.insert({DISNCBasis::CQ11, Zero});
          CLNNLO.insert({DISNCBasis::CG11, Zero});
          CLNNNLO.insert({DISNCBasis::CQ11, OL3q11});
          CLNNNLO.insert({DISNCBasis::CG11, OL3g11});
        }

      for (int k = 1; k <= actnf; k++)
        {
          // Convolution Basis
          FObj.ConvBasis.insert({k, (fl11 ? DISNCBasis{k, Ch[k-1], Ch11[k-1]} : DISNCBasis{k, Ch[k-1]})});
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), (fl11 ? CLLO11 : CLLO)}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), (fl11 ? CLNLO11 : CLNLO)}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), CLNNLO}});
          FObj.C3.insert({k, Set<Operator>{FObj.ConvBasis.at(k), CLNNNLO}});
        }

      // Total structure function. This simple construction is based
      // on the fact that up to O(as^2) there are no non-singlet
      // contributions to the massive components. No non-singlet
      // included also at O(as^3).
      std::vector<double> ChL(6, 0.);
      std::map<int, Operator> CLNLOtot   = (fl11 ? CLNLO11 : CLNLO);
      std::map<int, Operator> CLNNLOtot  = CLNNLO;
      std::map<int, Operator> CLNNNLOtot = CLNNNLO;
      for (int k = 0; k < actnf; k++)
        ChL[k] += Ch[k];
      const double SumChL = accumulate(ChL.begin(), ChL.end(), 0.);
      for (int k = actnf + 1; k <= 6; k++)
        {
          const double wch = Ch[k-1] / SumChL;
          CLNLOtot.at(DISNCBasis::CG)   += wch * FObj.C1.at(k).GetObjects().at(DISNCBasis::CG);
          CLNNLOtot.at(DISNCBasis::CS)  += wch * FObj.C2.at(k).GetObjects().at(DISNCBasis::CS);
          CLNNLOtot.at(DISNCBasis::CG)  += wch * FObj.C2.at(k).GetObjects().at(DISNCBasis::CG);
          CLNNNLOtot.at(DISNCBasis::CS) += wch * FObj.C3.at(k).GetObjects().at(DISNCBasis::CS);
          CLNNNLOtot.at(DISNCBasis::CG) += wch * FObj.C3.at(k).GetObjects().at(DISNCBasis::CG);
        }

      FObj.ConvBasis.insert({0, (fl11 ? DISNCBasis{ChL, Ch11} : DISNCBasis{ChL})});
      FObj.C0.insert({0, Set<Operator>{FObj.ConvBasis.at(0), (fl11 ? CLLO11 : CLLO)}});
      FObj.C1.insert({0, Set<Operator>{FObj.ConvBasis.at(0), CLNLOtot}});
      FObj.C2.insert({0, Set<Operator>{FObj.ConvBasis.at(0), CLNNLOtot}});
      FObj.C3.insert({0, Set<Operator>{FObj.ConvBasis.at(0), CLNNNLOtot}});
      return FObj;
    };
    t.stop();

    return FLObj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2NCObjectsMassiveZero(Grid                const& g,
                                                                                                                      std::vector<double> const& Masses,
                                                                                                                      double              const& IntEps,
                                                                                                                      int                 const& nxi,
                                                                                                                      double              const& ximin,
                                                                                                                      double              const& ximax,
                                                                                                                      int                 const& intdeg,
                                                                                                                      double              const& lambda)
  {
    // Make sure that the vector of masses contains all the 6 masses.
    if (Masses.size() != 6)
      throw std::runtime_error(error("InitializeF2NCObjectsMassiveZero", "The vector of masses has to contain exactly 6 ordered masses."));

    // Determine number of active flavours
    int actnf = 0;
    for (auto const& m : Masses)
      if (m < eps8)
        actnf++;

    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDOme(g, std::vector<double>(actnf, 0.));

    report("Initializing StructureFunctionObjects for F2 NC Massive Zero with " + std::to_string(actnf) + " active flavours... ");
    Timer t;

    // ===============================================================
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};

    // Zero Mass coefficient functions
    // LO
    std::map<int, Operator> C2LO;
    C2LO.insert({DISNCBasis::CNS, Id});
    C2LO.insert({DISNCBasis::CS,  Id});
    C2LO.insert({DISNCBasis::CG,  Zero});

    // NLO massless
    std::map<int, Operator> C2NLO;
    const Operator O21ns{g, C21ns{}, IntEps};
    const Operator O21g {g, C21g{},  IntEps};
    C2NLO.insert({DISNCBasis::CNS, O21ns});
    C2NLO.insert({DISNCBasis::CS,  O21ns});
    C2NLO.insert({DISNCBasis::CG,  O21g});

    // NNLO massless
    const Operator O22ps {g, C22ps{},       IntEps};
    const Operator O22g  {g, C22g{},        IntEps};
    const Operator O22nsp{g, C22nsp{actnf}, IntEps};

    // NNNLO massless
    const Operator O23ps {g, C23ps{actnf},  IntEps};
    const Operator O23g  {g, C23g{actnf},   IntEps};
    const Operator O23nsp{g, C23nsp{actnf}, IntEps};
    const Operator O23t = O23nsp + 6 * O23ps;

    // Same as above with the fl11 contributions separated out, to be
    // used with their own charges (see Fl11Charges). The fl11
    // operands vanish below O(as^3).
    const Operator O23ps0 {g, C23ps{actnf, false},  IntEps};
    const Operator O23g0  {g, C23g{actnf, false},   IntEps};
    const Operator O23nsp0{g, C23nsp{actnf, false}, IntEps};
    const Operator O23t0 = O23nsp0 + 6 * O23ps0;
    const Operator O23q11{g, C23q11{}, IntEps};
    const Operator O23g11{g, C23g11{}, IntEps};
    std::map<int, Operator> C2LO11  = C2LO;
    std::map<int, Operator> C2NLO11 = C2NLO;
    for (auto m : {&C2LO11, &C2NLO11})
      {
        m->insert({DISNCBasis::CQ11, Zero});
        m->insert({DISNCBasis::CG11, Zero});
      }

    // Massive zero coefficient functions
    // Null set of operator needed for the massive LO coefficient
    // functions.
    std::map<int, Operator> Not;
    Not.insert({DISNCBasis::CNS, Zero});
    Not.insert({DISNCBasis::CS,  Zero});
    Not.insert({DISNCBasis::CG,  Zero});

    // Initialize massive zero coefficient functions
    const Operator Om021gc  {g, Cm021gNC_c{},        IntEps};
    const Operator Om021gl  {g, Cm021gNC_l{},        IntEps};
    const Operator Om022nsc {g, Cm022nsNC_c{},       IntEps};
    const Operator Om022nsl {g, Cm022nsNC_l{},       IntEps};
    const Operator Om022nsl2{g, Cm022nsNC_l2{},      IntEps};
    const Operator Om022psc {g, Cm022psNC_c{},       IntEps};
    const Operator Om022psl {g, Cm022psNC_l{},       IntEps};
    const Operator Om022psl2{g, Cm022psNC_l2{},      IntEps};
    const Operator Om022psf {g, Cm022psNC_f{},       IntEps};
    const Operator Om022pslf{g, Cm022psNC_lf{},      IntEps};
    const Operator Om022gc  {g, Cm022gNC_c{},        IntEps};
    const Operator Om022gl  {g, Cm022gNC_l{},        IntEps};
    const Operator Om022gl2 {g, Cm022gNC_l2{},       IntEps};
    const Operator Om022gf  {g, Cm022gNC_f{},        IntEps};
    const Operator Om022glf {g, Cm022gNC_lf{},       IntEps};
    const Operator Om023psc {g, Cm023psNC_c{actnf},  IntEps};
    const Operator Om023psl {g, Cm023psNC_l{actnf},  IntEps};
    const Operator Om023psl2{g, Cm023psNC_l2{actnf}, IntEps};
    const Operator Om023psl3{g, Cm023psNC_l3{actnf}, IntEps};
    const Operator Om023gc  {g, Cm023gNC_c{actnf},   IntEps};
    const Operator Om023gl  {g, Cm023gNC_l{actnf},   IntEps};
    const Operator Om023gl2 {g, Cm023gNC_l2{actnf},  IntEps};
    const Operator Om023gl3 {g, Cm023gNC_l3{actnf},  IntEps};

    // NLO massive
    const TabulateObject<Operator> TabO21g{[=] (double const& xi) -> Operator
      {
        const double lxi = log(xi);
        return Om021gc + lxi * Om021gl;
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // NNLO massive
    const TabulateObject<Operator> TabO22ns{[=] (double const& xi) -> Operator
      {
        const double lxi  = log(xi);
        const double lxi2 = lxi * lxi;
        return Om022nsc + lxi * Om022nsl + lxi2 * Om022nsl2;
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabO22s{[=] (double const& xi) -> Operator
      {
        const double lxi  = log(xi);
        const double lxi2 = lxi * lxi;
        const double lxiF = - lxi;
        return 6 * ( Om022psc + lxi * Om022psl + lxi2 * Om022psl2 + lxiF * Om022psf + lxi * lxiF * Om022pslf );
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabO22g{[=] (double const& xi) -> Operator
      {
        const double lxi  = log(xi);
        const double lxi2 = lxi * lxi;
        const double lxiF = - lxi;
        return Om022gc  + lxi * Om022gl + lxi2 * Om022gl2 + lxiF * Om022gf + lxi * lxiF * Om022glf;
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // NNNLO massive (no non-singlet currently available)
    const TabulateObject<Operator> TabO23s{[=] (double const& xi) -> Operator
      {
        const double lxi  = log(xi);
        const double lxi2 = lxi * lxi;
        const double lxi3 = lxi * lxi2;
        return 6 * ( Om023psc + lxi * Om023psl + lxi2 * Om023psl2 + lxi3 * Om023psl3 );
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabO23g{[=] (double const& xi) -> Operator
      {
        const double lxi  = log(xi);
        const double lxi2 = lxi * lxi;
        const double lxi3 = lxi * lxi2;
        return Om023gc + lxi * Om023gl + lxi2 * Om023gl2 + lxi3 * Om023gl3;
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // Vector of distributions to skip
    const std::vector<int> skip = {2, 4, 6, 8, 10, 12};

    // Define object of the structure containing the DglapObjects
    const auto F2Obj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // fl11 charges, if provided
      const bool fl11 = (Ch.size() == 30);
      const std::vector<double> Ch11 = (fl11 ? Fl11Charges(Ch, actnf) : std::vector<double>{});

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = actnf;
      FObj.P    = PDFObj.at(actnf);
      FObj.skip = skip;

      // Start with the heavy quark structure function components.
      const double Q2  = Q * Q;
      Operator lNNLOns = O22nsp;
      for (int k = actnf + 1; k <= 6; k++)
        {
          // Compute value of xi.
          const double M2 = Masses[k-1] * Masses[k-1];
          const double xi = Q2 / M2;

          // Convolution Basis
          FObj.ConvBasis.insert({k, DISNCBasis{k, Ch[k-1]}});

          // Set LO non-singlet and singlet coefficient
          // functions to zero (gluon is already zero).
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), Not}});

          // Now insert NLO
          std::map<int, Operator> NLO;
          NLO.insert({DISNCBasis::CNS, Zero});
          NLO.insert({DISNCBasis::CS,  Zero});
          NLO.insert({DISNCBasis::CG,  TabO21g.Evaluate(xi)});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), NLO}});

          // Now insert NNLO
          std::map<int, Operator> NNLO;
          NNLO.insert({DISNCBasis::CNS, Zero});
          NNLO.insert({DISNCBasis::CS,  TabO22s.Evaluate(xi)});
          NNLO.insert({DISNCBasis::CG,  TabO22g.Evaluate(xi)});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), NNLO}});

          // Include the massive bit to the non-singlet coefficient
          // function needed for the light structure functions.
          lNNLOns += TabO22ns.Evaluate(xi);

          // Now insert NNNLO
          std::map<int, Operator> NNNLO;
          NNNLO.insert({DISNCBasis::CNS, Zero});
          NNNLO.insert({DISNCBasis::CS,  TabO23s.Evaluate(xi)});
          NNNLO.insert({DISNCBasis::CG,  TabO23g.Evaluate(xi)});
          FObj.C3.insert({k, Set<Operator>{FObj.ConvBasis.at(k), NNNLO}});
        }

      // Now fill in the light components. To be updated in the loop
      // over the heavy component (not true for the NNNLO bit because
      // of the absence of the non-singlet contribution, but keep it
      // here for coherence).
      std::map<int, Operator> C2NNLO;
      C2NNLO.insert({DISNCBasis::CNS, lNNLOns});
      C2NNLO.insert({DISNCBasis::CS,  lNNLOns + 6 * O22ps});
      C2NNLO.insert({DISNCBasis::CG,  O22g});

      std::map<int, Operator> C2NNNLO;
      C2NNNLO.insert({DISNCBasis::CNS, (fl11 ? O23nsp0 : O23nsp)});
      C2NNNLO.insert({DISNCBasis::CS,  (fl11 ? O23t0 : O23t)});
      C2NNNLO.insert({DISNCBasis::CG,  (fl11 ? O23g0 : O23g)});

      // fl11 operands
      if (fl11)
        {
          C2NNLO.insert({DISNCBasis::CQ11, Zero});
          C2NNLO.insert({DISNCBasis::CG11, Zero});
          C2NNNLO.insert({DISNCBasis::CQ11, O23q11});
          C2NNNLO.insert({DISNCBasis::CG11, O23g11});
        }

      for (int k = 1; k <= actnf; k++)
        {
          // Convolution Basis
          FObj.ConvBasis.insert({k, (fl11 ? DISNCBasis{k, Ch[k-1], Ch11[k-1]} : DISNCBasis{k, Ch[k-1]})});
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), (fl11 ? C2LO11 : C2LO)}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), (fl11 ? C2NLO11 : C2NLO)}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C2NNLO}});
          FObj.C3.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C2NNNLO}});
        }

      // Total structure function set to zero for now. Need to
      // construct it a posteriori as a sum of light and heavy
      // components.
      FObj.ConvBasis.insert({0, DISNCBasis{std::vector<double>(Ch.begin(), Ch.begin() + 6)}});
      FObj.C0.insert({0, Set<Operator>{FObj.ConvBasis.at(0), Not}});
      FObj.C1.insert({0, Set<Operator>{FObj.ConvBasis.at(0), Not}});
      FObj.C2.insert({0, Set<Operator>{FObj.ConvBasis.at(0), Not}});
      FObj.C3.insert({0, Set<Operator>{FObj.ConvBasis.at(0), Not}});
      return FObj;
    };
    t.stop();

    return F2Obj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLNCObjectsMassiveZero(Grid                const& g,
                                                                                                                      std::vector<double> const& Masses,
                                                                                                                      double              const& IntEps,
                                                                                                                      int                 const& nxi,
                                                                                                                      double              const& ximin,
                                                                                                                      double              const& ximax,
                                                                                                                      int                 const& intdeg,
                                                                                                                      double              const& lambda)
  {
    // Make sure that the vector of masses contains all the 6 masses.
    if (Masses.size() != 6)
      throw std::runtime_error(error("InitializeFLNCObjectsMassiveZero", "The vector of masses has to contain exactly 6 ordered masses."));

    // Determine number of active flavours
    int actnf = 0;
    for (auto const& m : Masses)
      if (m < eps8)
        actnf++;

    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDOme(g, std::vector<double>(actnf, 0.));

    report("Initializing StructureFunctionObjects for FL NC Massive Zero with " + std::to_string(actnf) + " active flavours... ");
    Timer t;

    // ===============================================================
    const Operator Zero{g, Null{}, IntEps};

    // Zero Mass coefficient functions
    // LO
    std::map<int, Operator> CLLO;
    CLLO.insert({DISNCBasis::CNS, Zero});
    CLLO.insert({DISNCBasis::CS,  Zero});
    CLLO.insert({DISNCBasis::CG,  Zero});

    // NLO massless
    std::map<int, Operator> CLNLO;
    const Operator OL1ns{g, CL1ns{}, IntEps};
    const Operator OL1g {g, CL1g{},  IntEps};
    CLNLO.insert({DISNCBasis::CNS, OL1ns});
    CLNLO.insert({DISNCBasis::CS,  OL1ns});
    CLNLO.insert({DISNCBasis::CG,  OL1g});

    // NNLO massless
    const Operator OL2ps {g, CL2ps{},       IntEps};
    const Operator OL2g  {g, CL2g{},        IntEps};
    const Operator OL2nsp{g, CL2nsp{actnf}, IntEps};

    // NNNLO massless
    const Operator OL3ps {g, CL3ps{actnf},  IntEps};
    const Operator OL3g  {g, CL3g{actnf},   IntEps};
    const Operator OL3nsp{g, CL3nsp{actnf}, IntEps};
    const Operator OL3t = OL3nsp + 6 * OL3ps;

    // Same as above with the fl11 contributions separated out, to be
    // used with their own charges (see Fl11Charges). The fl11
    // operands vanish below O(as^3).
    const Operator OL3ps0 {g, CL3ps{actnf, false},  IntEps};
    const Operator OL3g0  {g, CL3g{actnf, false},   IntEps};
    const Operator OL3nsp0{g, CL3nsp{actnf, false}, IntEps};
    const Operator OL3t0 = OL3nsp0 + 6 * OL3ps0;
    const Operator OL3q11{g, CL3q11{}, IntEps};
    const Operator OL3g11{g, CL3g11{}, IntEps};
    std::map<int, Operator> CLLO11  = CLLO;
    std::map<int, Operator> CLNLO11 = CLNLO;
    for (auto m : {&CLLO11, &CLNLO11})
      {
        m->insert({DISNCBasis::CQ11, Zero});
        m->insert({DISNCBasis::CG11, Zero});
      }

    // Massive zero coefficient functions
    // Null set of operator needed for the massive LO coefficient
    // functions.
    std::map<int, Operator> Not;
    Not.insert({DISNCBasis::CNS, Zero});
    Not.insert({DISNCBasis::CS,  Zero});
    Not.insert({DISNCBasis::CG,  Zero});

    // Initialize massive zero coefficient functions
    const Operator Om0L1g   {g, Cm0L1gNC_c{},        IntEps};
    const Operator Om0L2nsc {g, Cm0L2nsNC_c{},       IntEps};
    const Operator Om0L2nsl {g, Cm0L2nsNC_l{},       IntEps};
    const Operator Om0L2psc {g, Cm0L2psNC_c{},       IntEps};
    const Operator Om0L2psl {g, Cm0L2psNC_l{},       IntEps};
    const Operator Om0L2psf {g, Cm0L2psNC_f{},       IntEps};
    const Operator Om0L2gc  {g, Cm0L2gNC_c{},        IntEps};
    const Operator Om0L2gl  {g, Cm0L2gNC_l{},        IntEps};
    const Operator Om0L2gf  {g, Cm0L2gNC_f{},        IntEps};
    const Operator Om0L3psc {g, Cm0L3psNC_c{actnf},  IntEps};
    const Operator Om0L3psl {g, Cm0L3psNC_l{actnf},  IntEps};
    const Operator Om0L3psl2{g, Cm0L3psNC_l2{actnf}, IntEps};
    const Operator Om0L3gc  {g, Cm0L3gNC_c{actnf},   IntEps};
    const Operator Om0L3gl  {g, Cm0L3gNC_l{actnf},   IntEps};
    const Operator Om0L3gl2 {g, Cm0L3gNC_l2{actnf},  IntEps};

    // NNLO massive
    const TabulateObject<Operator> TabOL2ns{[=] (double const& xi) -> Operator
      {
        const double lxi = log(xi);
        return Om0L2nsc + lxi * Om0L2nsl;
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabOL2s{[=] (double const& xi) -> Operator
      {
        const double lxi  = log(xi);
        const double lxiF = - lxi;
        return 6 * ( Om0L2psc + lxi * Om0L2psl + lxiF * Om0L2psf );
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabOL2g{[=] (double const& xi) -> Operator
      {
        const double lxi  = log(xi);
        const double lxiF = - lxi;
        return Om0L2gc + lxi * Om0L2gl + lxiF * Om0L2gf;
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // NNNLO massive (no non-singlet currently available)
    const TabulateObject<Operator> TabOL3s{[=] (double const& xi) -> Operator
      {
        const double lxi  = log(xi);
        const double lxi2 = lxi * lxi;
        return 6 * ( Om0L3psc + lxi * Om0L3psl + lxi2 * Om0L3psl2 );
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabOL3g{[=] (double const& xi) -> Operator
      {
        const double lxi  = log(xi);
        const double lxi2 = lxi * lxi;
        return Om0L3gc + lxi * Om0L3gl + lxi2 * Om0L3gl2;
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // Vector of distributions to skip
    const std::vector<int> skip = {2, 4, 6, 8, 10, 12};

    // Define object of the structure containing the DglapObjects
    const auto FLObj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // fl11 charges, if provided
      const bool fl11 = (Ch.size() == 30);
      const std::vector<double> Ch11 = (fl11 ? Fl11Charges(Ch, actnf) : std::vector<double>{});

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = actnf;
      FObj.P    = PDFObj.at(actnf);
      FObj.skip = skip;

      // Start with the heavy quark structure function components.
      const double Q2  = Q * Q;
      Operator lNNLOns = OL2nsp;
      for (int k = actnf + 1; k <= 6; k++)
        {
          // Compute value of xi.
          const double M2 = Masses[k-1] * Masses[k-1];
          const double xi = Q2 / M2;

          // Convolution Basis
          FObj.ConvBasis.insert({k, DISNCBasis{k, Ch[k-1]}});

          // Set LO non-singlet and singlet coefficient
          // functions to zero (gluon is already zero).
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), Not}});

          // Now insert NLO
          std::map<int, Operator> NLO;
          NLO.insert({DISNCBasis::CNS, Zero});
          NLO.insert({DISNCBasis::CS,  Zero});
          NLO.insert({DISNCBasis::CG,  Om0L1g});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), NLO}});

          // Now insert NNLO
          std::map<int, Operator> NNLO;
          NNLO.insert({DISNCBasis::CNS, Zero});
          NNLO.insert({DISNCBasis::CS,  TabOL2s.Evaluate(xi)});
          NNLO.insert({DISNCBasis::CG,  TabOL2g.Evaluate(xi)});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), NNLO}});

          // Include the massive bit to the non-singlet coefficient
          // function needed for the light structure functions.
          lNNLOns += TabOL2ns.Evaluate(xi);

          // Now insert NNNLO
          std::map<int, Operator> NNNLO;
          NNNLO.insert({DISNCBasis::CNS, Zero});
          NNNLO.insert({DISNCBasis::CS,  TabOL3s.Evaluate(xi)});
          NNNLO.insert({DISNCBasis::CG,  TabOL3g.Evaluate(xi)});
          FObj.C3.insert({k, Set<Operator>{FObj.ConvBasis.at(k), NNNLO}});
        }

      // Now fill in the light components. To be updated in the loop
      // over the heavy component (not true for the NNNLO bit because
      // of the absence of the non-singlet contribution, but keep it
      // here for coherence).
      std::map<int, Operator> CLNNLO;
      CLNNLO.insert({DISNCBasis::CNS, lNNLOns});
      CLNNLO.insert({DISNCBasis::CS,  lNNLOns + 6 * OL2ps});
      CLNNLO.insert({DISNCBasis::CG,  OL2g});

      std::map<int, Operator> CLNNNLO;
      CLNNNLO.insert({DISNCBasis::CNS, (fl11 ? OL3nsp0 : OL3nsp)});
      CLNNNLO.insert({DISNCBasis::CS,  (fl11 ? OL3t0 : OL3t)});
      CLNNNLO.insert({DISNCBasis::CG,  (fl11 ? OL3g0 : OL3g)});

      // fl11 operands
      if (fl11)
        {
          CLNNLO.insert({DISNCBasis::CQ11, Zero});
          CLNNLO.insert({DISNCBasis::CG11, Zero});
          CLNNNLO.insert({DISNCBasis::CQ11, OL3q11});
          CLNNNLO.insert({DISNCBasis::CG11, OL3g11});
        }

      for (int k = 1; k <= actnf; k++)
        {
          // Convolution Basis
          FObj.ConvBasis.insert({k, (fl11 ? DISNCBasis{k, Ch[k-1], Ch11[k-1]} : DISNCBasis{k, Ch[k-1]})});
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), (fl11 ? CLLO11 : CLLO)}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), (fl11 ? CLNLO11 : CLNLO)}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), CLNNLO}});
          FObj.C3.insert({k, Set<Operator>{FObj.ConvBasis.at(k), CLNNNLO}});
        }

      // Total structure function set to zero for now. Need to
      // construct it a posteriori as a sum of light and heavy
      // components.
      FObj.ConvBasis.insert({0, DISNCBasis{std::vector<double>(Ch.begin(), Ch.begin() + 6)}});
      FObj.C0.insert({0, Set<Operator>{FObj.ConvBasis.at(0), Not}});
      FObj.C1.insert({0, Set<Operator>{FObj.ConvBasis.at(0), Not}});
      FObj.C2.insert({0, Set<Operator>{FObj.ConvBasis.at(0), Not}});
      FObj.C3.insert({0, Set<Operator>{FObj.ConvBasis.at(0), Not}});
      return FObj;
    };
    t.stop();

    return FLObj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2NCObjectsFONLL(Grid                const& g,
                                                                                                                std::vector<double> const& Masses,
                                                                                                                std::vector<double> const& Thresholds,
                                                                                                                double              const& IntEps,
                                                                                                                int                 const& nxi,
                                                                                                                double              const& ximin,
                                                                                                                double              const& ximax,
                                                                                                                int                 const& intdeg,
                                                                                                                double              const& lambda,
                                                                                                                double              const& IModThr,
                                                                                                                double              const& IModAsy,
                                                                                                                double              const& DampPow,
                                                                                                                double              const& xiZMmin,
                                                                                                                double              const& xiZMmax)
  {
    // Make sure that the vector of masses contains all the 6 masses.
    if (Masses.size() != 6)
      throw std::runtime_error(error("InitializeF2NCObjectsFONLL", "The vector of masses has to contain exactly 6 ordered masses."));

    // Make sure that the bounds of the transition region are sensible.
    if (xiZMmin <= 0 || xiZMmax < xiZMmin)
      throw std::runtime_error(error("InitializeF2NCObjectsFONLL", "The bounds xiZMmin and xiZMmax have to be positive and ordered."));

    // Determine number of massless flavours
    int nl = 0;
    for (auto const& m : Masses)
      if (m < eps8)
        nl++;

    // Make sure that massless quarks are always active and massive
    // ones are not.
    if (NF(eps8, Thresholds) != nl)
      throw std::runtime_error(error("InitializeF2NCObjectsFONLL", "The number of vanishing thresholds has to match that of vanishing masses."));

    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDOme(g, Masses, Thresholds);

    report("Initializing StructureFunctionObjects for F2 NC FONLL with " + std::to_string(nl) + " massless flavours... ");
    Timer t;

    // ===============================================================
    // The coefficient functions are defined on grids in x / eta, with
    // eta depending on the contribution. They are combined on the
    // grid in x by means of the rescaling constructor of Operator.
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};

    // Zero Mass coefficient functions
    const Operator O21ns{g, C21ns{}, IntEps};
    const Operator O21g {g, C21g{},  IntEps};
    const Operator O22ps{g, C22ps{}, IntEps};
    const Operator O22g {g, C22g{},  IntEps};
    std::map<int, Operator> O22nsp;
    for (int nf = nl; nf <= 6; nf++)
      O22nsp.insert({nf, Operator{g, C22nsp{nf}, IntEps}});

    // NNNLO, also with the fl11 contributions separated out, to be used
    // with their own charges (see Fl11Charges).
    std::map<int, Operator> O23nsp;
    std::map<int, Operator> O23ps;
    std::map<int, Operator> O23g;
    std::map<int, Operator> O23nsp0;
    std::map<int, Operator> O23ps0;
    std::map<int, Operator> O23g0;
    for (int nf = nl; nf <= 6; nf++)
      {
        O23nsp.insert({nf, Operator{g, C23nsp{nf}, IntEps}});
        O23ps.insert({nf, Operator{g, C23ps{nf}, IntEps}});
        O23g.insert({nf, Operator{g, C23g{nf}, IntEps}});
        O23nsp0.insert({nf, Operator{g, C23nsp{nf, false}, IntEps}});
        O23ps0.insert({nf, Operator{g, C23ps{nf, false}, IntEps}});
        O23g0.insert({nf, Operator{g, C23g{nf, false}, IntEps}});
      }
    const Operator O23q11{g, C23q11{}, IntEps};
    const Operator O23g11{g, C23g11{}, IntEps};

    // Massless limit of the gluon-radiation coefficient function
    const Operator Om022nsc {g, Cm022nsNC_c{},  IntEps};
    const Operator Om022nsl {g, Cm022nsNC_l{},  IntEps};
    const Operator Om022nsl2{g, Cm022nsNC_l2{}, IntEps};

    // Matching functions
    const Operator A1hg_l {g, AS1Hg_L{},   IntEps};
    const Operator A1hh_c {g, AS1HH_0{},   IntEps};
    const Operator A1hh_l {g, AS1HH_L{},   IntEps};
    const Operator A2hg_c {g, AS2Hg_0{},   IntEps};
    const Operator A2hg_l {g, AS2Hg_L{},   IntEps};
    const Operator A2hg_l2{g, AS2Hg_L2{},  IntEps};
    const Operator A2hq_c {g, APS2Hq_0{},  IntEps};
    const Operator A2hq_l {g, APS2Hq_L{},  IntEps};
    const Operator A2hq_l2{g, APS2Hq_L2{}, IntEps};
    const Operator A2gg_c {g, AS2ggH_0{},  IntEps};
    const Operator A2gg_l {g, AS2ggH_L{},  IntEps};
    const Operator A2gg_l2{g, AS2ggH_L2{}, IntEps};
    const Operator A2gq_c {g, AS2gqH_0{},  IntEps};
    const Operator A2gq_l {g, AS2gqH_L{},  IntEps};
    const Operator A2gq_l2{g, AS2gqH_L2{}, IntEps};
    std::map<int, std::vector<Operator>> A3hg;
    std::map<int, std::vector<Operator>> A3hq;
    for (int nf = nl; nf < 6; nf++)
      {
        A3hg.insert({nf, {{g, AS3Hg_0_ome{nf}, IntEps}, {g, AS3Hg_L_ome{nf}, IntEps}, {g, AS3Hg_L2_ome{nf}, IntEps}, {g, AS3Hg_L3_ome{nf}, IntEps}}});
        A3hq.insert({nf, {{g, APS3Hq_0_ome{nf}, IntEps}, {g, APS3Hq_L_ome{nf}, IntEps}, {g, APS3Hq_L2_ome{nf}, IntEps}, {g, APS3Hq_L3_ome{nf}, IntEps}}});
      }

    // Splitting functions needed to set the scale of the NNNLO massive
    // coefficient functions to Q.
    const Operator p0qq{g, P0ns{}, IntEps};
    const Operator p0gq{g, P0gq{}, IntEps};
    std::map<int, Operator> p0qg;
    std::map<int, Operator> p0gg;
    std::map<int, Operator> p1gq;
    std::map<int, Operator> p1gg;
    for (int nf = nl; nf < 6; nf++)
      {
        p0qg.insert({nf, Operator{g, P0qg{nf}, IntEps}});
        p0gg.insert({nf, Operator{g, P0gg{nf}, IntEps}});
        p1gq.insert({nf, Operator{g, P1gq{nf}, IntEps}});
        p1gg.insert({nf, Operator{g, P1gg{nf}, IntEps}});
      }

    // Pair production, to be computed at x / eta with
    // eta = 1 / ( 1 + 4 / xi ).
    // NLO
    const TabulateObject<Operator> TabO21g{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        return Operator{g, Cm21gNC{teta}, IntEps};
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // NNLO
    const TabulateObject<Operator> TabO22ps{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        const Operator O22psc{g, Cm22psNC{teta}, IntEps};
        const Operator O22psl{g, Cm22barpsNC{teta}, IntEps};
        return O22psc + log(xi) * O22psl;
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabO22g{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        const Operator O22gc{g, Cm22gNC{teta}, IntEps};
        const Operator O22gl{g, Cm22bargNC{teta}, IntEps};
        return O22gc + log(xi) * O22gl;
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // NNNLO (approximated) at the scale of the heavy-quark mass. Since
    // it is linear in the number of massless flavours, tabulate the
    // value at nl and the slope.
    const TabulateObject<Operator> TabO23ps{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        return Operator{g, Cm2a3psNC{nl, teta, IModAsy, DampPow, false}, IntEps};
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabO23psnf{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        return Operator{g, Cm2a3psNC{nl + 1, teta, IModAsy, DampPow, false}, IntEps} - TabO23ps.Evaluate(xi);
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabO23g{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        return Operator{g, Cm2a3gNC{nl, teta, IModThr, IModAsy, DampPow, false}, IntEps};
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabO23gnf{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        return Operator{g, Cm2a3gNC{nl + 1, teta, IModThr, IModAsy, DampPow, false}, IntEps} - TabO23g.Evaluate(xi);
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // Gluon radiation. The virtual part, proportional to delta(1-x),
    // is separated out because it is to be computed at x.
    const TabulateObject<Operator> TabO22nsr{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        const Cm22nsNC cm22ns{teta};
        return Operator{g, cm22ns, IntEps} - cm22ns.Local(0) * Id;
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<double> TabO22nsv{[=] (double const& xi) -> double
      {
        const double teta = 1 / ( 1 + 4 / xi );
        return Cm22nsNC{teta}.Local(0) / teta;
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // Heavy-quark-initiated channels along with the respective
    // subtraction terms, to be computed at x / eta with
    // eta = 2 / ( 1 + kappa ) and kappa = sqrt( 1 + 4 / xi ), where
    // kappa is also the LO coefficient function.
    // NLO
    const TabulateObject<Operator> TabB21hh{[=,&g] (double const& xi) -> Operator
      {
        const double lxi   = log(xi);
        const double kappa = sqrt( 1 + 4 / xi );
        return Operator{g, Cm21ns{1, 1, sqrt(xi), 1, 1}, IntEps} - kappa * ( A1hh_c + lxi * A1hh_l );
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabB21hg{[=] (double const& xi) -> Operator
      {
        const double kappa = sqrt( 1 + 4 / xi );
        return ( - kappa * log(xi) ) * A1hg_l;
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // NNLO
    const TabulateObject<Operator> TabB22hq{[=] (double const& xi) -> Operator
      {
        const double lxi   = log(xi);
        const double lxi2  = lxi * lxi;
        const double kappa = sqrt( 1 + 4 / xi );
        return ( - kappa ) * ( A2hq_c + lxi * A2hq_l + lxi2 * A2hq_l2 );
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabB22hg{[=,&g] (double const& xi) -> Operator
      {
        const double lxi   = log(xi);
        const double lxi2  = lxi * lxi;
        const double kappa = sqrt( 1 + 4 / xi );
        const Operator B21hh = Operator{g, Cm21ns{1, 1, sqrt(xi), 1, 1}, IntEps} - kappa * ( A1hh_c + lxi * A1hh_l );
        return ( - lxi ) * ( B21hh * A1hg_l ) - kappa * ( A2hg_c + lxi * A2hg_l + lxi2 * ( A2hg_l2 + 4 * TR / 3 * A1hg_l ) );
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // Vector of distributions to skip
    const std::vector<int> skip = {2, 4, 6, 8, 10, 12};

    // Define object of the structure containing the DglapObjects
    const auto F2Obj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Determine number of active flavours
      const int nf = NF(Q, Thresholds);

      // fl11 charges, if provided
      const bool fl11 = (Ch.size() == 30);
      const std::vector<double> Ch11 = (fl11 ? Fl11Charges(Ch, nf) : std::vector<double>{});

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = nf;
      FObj.P    = PDFObj.at(nf);
      FObj.skip = skip;

      // Mass corrections to the NNLO non-singlet coefficient function
      // due to the radiation of a pair of heavy quarks from a gluon.
      std::map<int, Operator> GlRad;
      Operator lNNLOns = O22nsp.at(nf);
      for (int h = nl + 1; h <= 6; h++)
        {
          const double xi = pow(Q / Masses[h-1], 2);
          Operator gr = Zero;
          if (xi >= ximin && xi <= ximax)
            {
              const double teta = 1 / ( 1 + 4 / xi );
              gr += Operator{TabO22nsr.Evaluate(xi), teta} + TabO22nsv.Evaluate(xi) * Id;

              // Subtract the massless limit if the heavy quark is
              // active because already included in the ZM coefficient
              // function.
              if (h <= nf)
                {
                  const double lxi = log(xi);
                  gr -= Om022nsc + lxi * Om022nsl + ( lxi * lxi ) * Om022nsl2;
                }
            }
          lNNLOns += gr;
          GlRad.insert({h, gr});
        }

      // Coefficient functions of the single components
      std::map<int, std::vector<std::map<int, Operator>>> Cf;

      // Light components. The NNNLO corrections are massless.
      const Operator l3ns = (fl11 ? O23nsp0 : O23nsp).at(nf);
      const Operator l3ps = (fl11 ? O23ps0 : O23ps).at(nf);
      const Operator l3g  = (fl11 ? O23g0 : O23g).at(nf);
      for (int k = 1; k <= nl; k++)
        Cf.insert({k, {
            {{DISNCBasis::CNS, Id},      {DISNCBasis::CS, Id},                  {DISNCBasis::CG, Zero}},
            {{DISNCBasis::CNS, O21ns},   {DISNCBasis::CS, O21ns},               {DISNCBasis::CG, O21g}},
            {{DISNCBasis::CNS, lNNLOns}, {DISNCBasis::CS, lNNLOns + 6 * O22ps}, {DISNCBasis::CG, O22g}},
            {{DISNCBasis::CNS, l3ns},    {DISNCBasis::CS, l3ns + 6 * l3ps},     {DISNCBasis::CG, l3g}}
          }});

      // Heavy components
      for (int k = nl + 1; k <= 6; k++)
        {
          // Compute value of xi and check whether it is within the
          // allowed interpolation range.
          const double xi  = pow(Q / Masses[k-1], 2);
          const bool  xiin = xi >= ximin && xi <= ximax;

          // Quark- (ns), other-quark- (ps), and gluon-initiated (g)
          // coefficient functions. The quark-initiated channel is
          // massless at NNLO, except for the gluon-radiation
          // corrections due to the other heavy quarks, and at NNNLO. If
          // the quark is not active, it only multiplies its intrinsic
          // component and is included up to NLO, where it is known.
          Operator O0ns = Zero;
          Operator O1ns = Zero;
          Operator O1g  = Zero;
          Operator O2ns = Zero;
          Operator O2ps = Zero;
          Operator O2g  = Zero;
          Operator O3ns = Zero;
          Operator O3ps = Zero;
          Operator O3g  = Zero;
          if (xiin)
            {
              const double teta = 1 / ( 1 + 4 / xi );
              O1g  += Operator{TabO21g.Evaluate(xi),  teta};
              O2ps += Operator{TabO22ps.Evaluate(xi), teta};
              O2g  += Operator{TabO22g.Evaluate(xi),  teta};

              // NNNLO massive coefficient functions at the scale Q. The
              // other active heavy quarks are treated as massless.
              const int      nfl   = (k <= nf ? nf - 1 : nf);
              const double   lxi   = log(xi);
              const double   lxi2  = lxi * lxi;
              const double   beta0 = beta0qcd(nfl);
              const double   beta1 = beta1qcd(nfl);
              const Operator C1g   = TabO21g.Evaluate(xi);
              const Operator C2ps  = TabO22ps.Evaluate(xi);
              const Operator C2g   = TabO22g.Evaluate(xi);
              const Operator C1gp0gg = C1g * p0gg.at(nfl);
              const Operator C1gp0gq = C1g * p0gq;
              const Operator C3ps  = TabO23ps.Evaluate(xi) + ( nfl - nl ) * TabO23psnf.Evaluate(xi)
                                     - lxi * ( C1g * p1gq.at(nfl) + C2g * p0gq + C2ps * p0qq - 2 * beta0 * C2ps )
                                     - lxi2 / 2 * ( C1gp0gg * p0gq + C1gp0gq * p0qq - 3 * beta0 * C1gp0gq );
              const Operator C3g   = TabO23g.Evaluate(xi) + ( nfl - nl ) * TabO23gnf.Evaluate(xi)
                                     - lxi * ( C1g * p1gg.at(nfl) - beta1 * C1g + C2ps * p0qg.at(nfl) + C2g * p0gg.at(nfl) - 2 * beta0 * C2g )
                                     - lxi2 / 2 * ( C1gp0gg * p0gg.at(nfl) + C1gp0gq * p0qg.at(nfl) - 3 * beta0 * C1gp0gg + 2 * pow(beta0, 2) * C1g );
              O3ps += Operator{C3ps, teta};
              O3g  += Operator{C3g,  teta};
              if (k <= nf)
                {
                  const double kappa = sqrt( 1 + 4 / xi );
                  const double heta  = 2 / ( 1 + kappa );
                  O0ns += ( heta * kappa ) * Operator{Id, heta};
                  O1ns += heta * Operator{TabB21hh.Evaluate(xi), heta};
                  O1g  += heta * Operator{TabB21hg.Evaluate(xi), heta};
                  O2ps += heta * Operator{TabB22hq.Evaluate(xi), heta};
                  O2g  += heta * Operator{TabB22hg.Evaluate(xi), heta};
                  O2ns += lNNLOns - GlRad.at(k) + O22ps;

                  // Matching at NNNLO
                  const double   lxi3   = lxi * lxi2;
                  const double   M1     = 4 * TR * lxi / 3;
                  const double   M2     = M1 * M1 + 38 * lxi / 3 + 14. / 3;
                  const Operator A1hg   = lxi * A1hg_l;
                  const Operator A2hg   = A2hg_c + lxi * A2hg_l + lxi2 * A2hg_l2;
                  const Operator A2hq   = A2hq_c + lxi * A2hq_l + lxi2 * A2hq_l2;
                  const Operator A2gg   = A2gg_c + lxi * A2gg_l + lxi2 * A2gg_l2;
                  const Operator A2gq   = A2gq_c + lxi * A2gq_l + lxi2 * A2gq_l2;
                  const Operator Ah2hg  = A2hg + M1 * A1hg;
                  const Operator Ah3hg  = A3hg.at(nfl)[0] + lxi * A3hg.at(nfl)[1] + lxi2 * A3hg.at(nfl)[2] + lxi3 * A3hg.at(nfl)[3]
                                          + M1 * Ah2hg - A1hg * A2gg;
                  const Operator Ah3hq  = A3hq.at(nfl)[0] + lxi * A3hq.at(nfl)[1] + lxi2 * A3hq.at(nfl)[2] + lxi3 * A3hq.at(nfl)[3]
                                          - A1hg * A2gq;
                  const Operator B1hh   = TabB21hh.Evaluate(xi);
                  O3ps -= Operator{2 * M1 * C2ps + C1g * A2gq, teta} + heta * Operator{B1hh * A2hq + kappa * Ah3hq, heta};
                  O3g  -= Operator{M1 * C2g + ( M2 - 2 * M1 * M1 ) * C1g + C1g * A2gg, teta} + heta * Operator{B1hh * Ah2hg + kappa * Ah3hg, heta}
                          + ( O22nsp.at(nf) + O22ps ) * A1hg;

                  // The fl11 contributions are only known in the massless limit
                  O3ps += l3ps - O23ps0.at(nf);
                  O3g  += l3g  - O23g0.at(nf);
                  O3ns += l3ns + l3ps;

                  // Smooth transition of the NNNLO corrections to the
                  // massless limit, approached too slowly by the
                  // approximated coefficient functions.
                  const double tzm = log(xi / xiZMmin) / log(xiZMmax / xiZMmin);
                  const double wzm = (xi <= xiZMmin ? 1 : (xi >= xiZMmax ? 0 : 1 - tzm * tzm * ( 3 - 2 * tzm )));
                  O3ps = wzm * O3ps + ( 1 - wzm ) * l3ps;
                  O3g  = wzm * O3g  + ( 1 - wzm ) * l3g;
                }
              else
                {
                  // Remove the matching term from the NLO correction
                  const double kappa = sqrt( 1 + 4 / xi );
                  const double heta  = 2 / ( 1 + kappa );
                  O0ns += ( heta * kappa ) * Operator{Id, heta};
                  O1ns += heta * Operator{TabB21hh.Evaluate(xi) + kappa * ( A1hh_c + lxi * A1hh_l ), heta};
                }
            }
          else if (k <= nf)
            {
              O0ns += Id;
              O1ns += O21ns;
              O1g  += O21g;
              O2ns += lNNLOns - GlRad.at(k) + O22ps;
              O2ps += O22ps;
              O2g  += O22g;
              O3ns += l3ns + l3ps;
              O3ps += l3ps;
              O3g  += l3g;
            }

          // The singlet operand multiplies the sum over all quarks. The
          // non-singlet one has to compensate for the contribution of
          // the quark k.
          const Operator O2nsk = (k <= nf ? O2ns - O2ps : Zero);
          const Operator O3nsk = (k <= nf ? O3ns - O3ps : Zero);
          Cf.insert({k, {
              {{DISNCBasis::CNS, O0ns},  {DISNCBasis::CS, O0ns},             {DISNCBasis::CG, Zero}},
              {{DISNCBasis::CNS, O1ns},  {DISNCBasis::CS, O1ns},             {DISNCBasis::CG, O1g}},
              {{DISNCBasis::CNS, O2nsk}, {DISNCBasis::CS, O2nsk + 6 * O2ps}, {DISNCBasis::CG, O2g}},
              {{DISNCBasis::CNS, O3nsk}, {DISNCBasis::CS, O3nsk + 6 * O3ps}, {DISNCBasis::CG, O3g}}
            }});
        }

      // fl11 operands. They vanish below O(as^3) and for inactive quarks.
      if (fl11)
        for (auto& c : Cf)
          for (int i = 0; i < 4; i++)
            {
              c.second[i].insert({DISNCBasis::CQ11, (i == 3 && c.first <= nf ? O23q11 : Zero)});
              c.second[i].insert({DISNCBasis::CG11, (i == 3 && c.first <= nf ? O23g11 : Zero)});
            }

      // Fill in the single components and construct the total structure
      // function. Since the coefficient functions depend on the
      // component, the latter needs one operand per distribution.
      std::vector<std::map<int, Operator>> Tot(4);
      std::map<int, std::vector<ConvolutionMap::rule>> TotRules;
      for (int k = 1; k <= 6; k++)
        {
          // Convolution Basis
          const DISNCBasis Basis = (fl11 ? DISNCBasis{k, Ch[k-1], Ch11[k-1]} : DISNCBasis{k, Ch[k-1]});
          FObj.ConvBasis.insert({k, Basis});
          FObj.C0.insert({k, Set<Operator>{Basis, Cf.at(k)[0]}});
          FObj.C1.insert({k, Set<Operator>{Basis, Cf.at(k)[1]}});
          FObj.C2.insert({k, Set<Operator>{Basis, Cf.at(k)[2]}});
          FObj.C3.insert({k, Set<Operator>{Basis, Cf.at(k)[3]}});

          for (auto const& r : Basis.GetRules())
            {
              // Get rid of the distributions to be skipped
              if (std::find(skip.begin(), skip.end(), r.first) != skip.end())
                continue;

              TotRules[r.first] = {{r.first, r.first, 1}};
              for (int i = 0; i < 4; i++)
                {
                  Operator c = Zero;
                  for (auto const& o : r.second)
                    c += o.coefficient * Cf.at(k)[i].at(o.operand);
                  const auto it = Tot[i].find(r.first);
                  if (it == Tot[i].end())
                    Tot[i].insert({r.first, c});
                  else
                    it->second += c;
                }
            }
        }
      ConvolutionMap TMap{"DISNCBasis_totFONLL"};
      TMap.SetRules(TotRules);
      FObj.ConvBasis.insert({0, TMap});
      FObj.C0.insert({0, Set<Operator>{TMap, Tot[0]}});
      FObj.C1.insert({0, Set<Operator>{TMap, Tot[1]}});
      FObj.C2.insert({0, Set<Operator>{TMap, Tot[2]}});
      FObj.C3.insert({0, Set<Operator>{TMap, Tot[3]}});
      return FObj;
    };
    t.stop();

    return F2Obj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLNCObjectsFONLL(Grid                const& g,
                                                                                                                std::vector<double> const& Masses,
                                                                                                                std::vector<double> const& Thresholds,
                                                                                                                double              const& IntEps,
                                                                                                                int                 const& nxi,
                                                                                                                double              const& ximin,
                                                                                                                double              const& ximax,
                                                                                                                int                 const& intdeg,
                                                                                                                double              const& lambda,
                                                                                                                double              const& IModThr,
                                                                                                                double              const& IModAsy,
                                                                                                                double              const& DampPow,
                                                                                                                double              const& xiZMmin,
                                                                                                                double              const& xiZMmax)
  {
    // Make sure that the vector of masses contains all the 6 masses.
    if (Masses.size() != 6)
      throw std::runtime_error(error("InitializeFLNCObjectsFONLL", "The vector of masses has to contain exactly 6 ordered masses."));

    // Make sure that the bounds of the transition region are sensible.
    if (xiZMmin <= 0 || xiZMmax < xiZMmin)
      throw std::runtime_error(error("InitializeFLNCObjectsFONLL", "The bounds xiZMmin and xiZMmax have to be positive and ordered."));

    // Determine number of massless flavours
    int nl = 0;
    for (auto const& m : Masses)
      if (m < eps8)
        nl++;

    // Make sure that massless quarks are always active and massive
    // ones are not.
    if (NF(eps8, Thresholds) != nl)
      throw std::runtime_error(error("InitializeFLNCObjectsFONLL", "The number of vanishing thresholds has to match that of vanishing masses."));

    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDOme(g, Masses, Thresholds);

    report("Initializing StructureFunctionObjects for FL NC FONLL with " + std::to_string(nl) + " massless flavours... ");
    Timer t;

    // ===============================================================
    // The coefficient functions are defined on grids in x / eta, with
    // eta depending on the contribution. They are combined on the
    // grid in x by means of the rescaling constructor of Operator.
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};

    // Zero Mass coefficient functions
    const Operator OL1ns{g, CL1ns{}, IntEps};
    const Operator OL1g {g, CL1g{},  IntEps};
    const Operator OL2ps{g, CL2ps{}, IntEps};
    const Operator OL2g {g, CL2g{},  IntEps};
    std::map<int, Operator> OL2nsp;
    for (int nf = nl; nf <= 6; nf++)
      OL2nsp.insert({nf, Operator{g, CL2nsp{nf}, IntEps}});

    // NNNLO, also with the fl11 contributions separated out, to be used
    // with their own charges (see Fl11Charges).
    std::map<int, Operator> OL3nsp;
    std::map<int, Operator> OL3ps;
    std::map<int, Operator> OL3g;
    std::map<int, Operator> OL3nsp0;
    std::map<int, Operator> OL3ps0;
    std::map<int, Operator> OL3g0;
    for (int nf = nl; nf <= 6; nf++)
      {
        OL3nsp.insert({nf, Operator{g, CL3nsp{nf}, IntEps}});
        OL3ps.insert({nf, Operator{g, CL3ps{nf}, IntEps}});
        OL3g.insert({nf, Operator{g, CL3g{nf}, IntEps}});
        OL3nsp0.insert({nf, Operator{g, CL3nsp{nf, false}, IntEps}});
        OL3ps0.insert({nf, Operator{g, CL3ps{nf, false}, IntEps}});
        OL3g0.insert({nf, Operator{g, CL3g{nf, false}, IntEps}});
      }
    const Operator OL3q11{g, CL3q11{}, IntEps};
    const Operator OL3g11{g, CL3g11{}, IntEps};

    // Massless limit of the gluon-radiation coefficient function
    const Operator Om0L2nsc{g, Cm0L2nsNC_c{}, IntEps};
    const Operator Om0L2nsl{g, Cm0L2nsNC_l{}, IntEps};

    // Matching functions
    const Operator A1hg_l {g, AS1Hg_L{},   IntEps};
    const Operator A1hh_c {g, AS1HH_0{},   IntEps};
    const Operator A1hh_l {g, AS1HH_L{},   IntEps};
    const Operator A2hg_c {g, AS2Hg_0{},   IntEps};
    const Operator A2hg_l {g, AS2Hg_L{},   IntEps};
    const Operator A2hg_l2{g, AS2Hg_L2{},  IntEps};
    const Operator A2hq_c {g, APS2Hq_0{},  IntEps};
    const Operator A2hq_l {g, APS2Hq_L{},  IntEps};
    const Operator A2hq_l2{g, APS2Hq_L2{}, IntEps};
    const Operator A2gg_c {g, AS2ggH_0{},  IntEps};
    const Operator A2gg_l {g, AS2ggH_L{},  IntEps};
    const Operator A2gg_l2{g, AS2ggH_L2{}, IntEps};
    const Operator A2gq_c {g, AS2gqH_0{},  IntEps};
    const Operator A2gq_l {g, AS2gqH_L{},  IntEps};
    const Operator A2gq_l2{g, AS2gqH_L2{}, IntEps};
    std::map<int, std::vector<Operator>> A3hg;
    std::map<int, std::vector<Operator>> A3hq;
    for (int nf = nl; nf < 6; nf++)
      {
        A3hg.insert({nf, {{g, AS3Hg_0_ome{nf}, IntEps}, {g, AS3Hg_L_ome{nf}, IntEps}, {g, AS3Hg_L2_ome{nf}, IntEps}, {g, AS3Hg_L3_ome{nf}, IntEps}}});
        A3hq.insert({nf, {{g, APS3Hq_0_ome{nf}, IntEps}, {g, APS3Hq_L_ome{nf}, IntEps}, {g, APS3Hq_L2_ome{nf}, IntEps}, {g, APS3Hq_L3_ome{nf}, IntEps}}});
      }

    // Splitting functions needed to set the scale of the NNNLO massive
    // coefficient functions to Q.
    const Operator p0qq{g, P0ns{}, IntEps};
    const Operator p0gq{g, P0gq{}, IntEps};
    std::map<int, Operator> p0qg;
    std::map<int, Operator> p0gg;
    std::map<int, Operator> p1gq;
    std::map<int, Operator> p1gg;
    for (int nf = nl; nf < 6; nf++)
      {
        p0qg.insert({nf, Operator{g, P0qg{nf}, IntEps}});
        p0gg.insert({nf, Operator{g, P0gg{nf}, IntEps}});
        p1gq.insert({nf, Operator{g, P1gq{nf}, IntEps}});
        p1gg.insert({nf, Operator{g, P1gg{nf}, IntEps}});
      }

    // Pair production, to be computed at x / eta with
    // eta = 1 / ( 1 + 4 / xi ).
    // NLO
    const TabulateObject<Operator> TabOL1g{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        return Operator{g, CmL1gNC{teta}, IntEps};
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // NNLO
    const TabulateObject<Operator> TabOL2ps{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        const Operator OL2psc{g, CmL2psNC{teta}, IntEps};
        const Operator OL2psl{g, CmL2barpsNC{teta}, IntEps};
        return OL2psc + log(xi) * OL2psl;
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabOL2g{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        const Operator OL2gc{g, CmL2gNC{teta}, IntEps};
        const Operator OL2gl{g, CmL2bargNC{teta}, IntEps};
        return OL2gc + log(xi) * OL2gl;
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // NNNLO (approximated) at the scale of the heavy-quark mass. Since
    // it is linear in the number of massless flavours, tabulate the
    // value at nl and the slope.
    const TabulateObject<Operator> TabOL3ps{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        return Operator{g, CmLa3psNC{nl, teta, IModAsy, DampPow, false}, IntEps};
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabOL3psnf{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        return Operator{g, CmLa3psNC{nl + 1, teta, IModAsy, DampPow, false}, IntEps} - TabOL3ps.Evaluate(xi);
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabOL3g{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        return Operator{g, CmLa3gNC{nl, teta, IModThr, IModAsy, DampPow, false}, IntEps};
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabOL3gnf{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        return Operator{g, CmLa3gNC{nl + 1, teta, IModThr, IModAsy, DampPow, false}, IntEps} - TabOL3g.Evaluate(xi);
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // Gluon radiation (no virtual part for FL)
    const TabulateObject<Operator> TabOL2ns{[=,&g] (double const& xi) -> Operator
      {
        const double teta = 1 / ( 1 + 4 / xi );
        return Operator{g, CmL2nsNC{teta}, IntEps};
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // Heavy-quark-initiated channels along with the respective
    // subtraction terms, to be computed at x / eta with
    // eta = 2 / ( 1 + kappa ) and kappa = sqrt( 1 + 4 / xi ). The LO
    // coefficient function is kappaL = 4 / xi / kappa.
    // NLO
    const TabulateObject<Operator> TabBL1hh{[=,&g] (double const& xi) -> Operator
      {
        const double lxi    = log(xi);
        const double kappaL = 4 / xi / sqrt( 1 + 4 / xi );
        return Operator{g, CmL1ns{1, 1, sqrt(xi), 1, 1}, IntEps} - kappaL * ( A1hh_c + lxi * A1hh_l );
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabBL1hg{[=] (double const& xi) -> Operator
      {
        const double kappaL = 4 / xi / sqrt( 1 + 4 / xi );
        return ( - kappaL * log(xi) ) * A1hg_l;
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // NNLO
    const TabulateObject<Operator> TabBL2hq{[=] (double const& xi) -> Operator
      {
        const double lxi    = log(xi);
        const double lxi2   = lxi * lxi;
        const double kappaL = 4 / xi / sqrt( 1 + 4 / xi );
        return ( - kappaL ) * ( A2hq_c + lxi * A2hq_l + lxi2 * A2hq_l2 );
      }, nxi, ximin, ximax, intdeg, {}, lambda};
    const TabulateObject<Operator> TabBL2hg{[=,&g] (double const& xi) -> Operator
      {
        const double lxi    = log(xi);
        const double lxi2   = lxi * lxi;
        const double kappaL = 4 / xi / sqrt( 1 + 4 / xi );
        const Operator BL1hh = Operator{g, CmL1ns{1, 1, sqrt(xi), 1, 1}, IntEps} - kappaL * ( A1hh_c + lxi * A1hh_l );
        return ( - lxi ) * ( BL1hh * A1hg_l ) - kappaL * ( A2hg_c + lxi * A2hg_l + lxi2 * ( A2hg_l2 + 4 * TR / 3 * A1hg_l ) );
      }, nxi, ximin, ximax, intdeg, {}, lambda};

    // Vector of distributions to skip
    const std::vector<int> skip = {2, 4, 6, 8, 10, 12};

    // Define object of the structure containing the DglapObjects
    const auto FLObj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Determine number of active flavours
      const int nf = NF(Q, Thresholds);

      // fl11 charges, if provided
      const bool fl11 = (Ch.size() == 30);
      const std::vector<double> Ch11 = (fl11 ? Fl11Charges(Ch, nf) : std::vector<double>{});

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = nf;
      FObj.P    = PDFObj.at(nf);
      FObj.skip = skip;

      // Mass corrections to the NNLO non-singlet coefficient function
      // due to the radiation of a pair of heavy quarks from a gluon.
      std::map<int, Operator> GlRad;
      Operator lNNLOns = OL2nsp.at(nf);
      for (int h = nl + 1; h <= 6; h++)
        {
          const double xi = pow(Q / Masses[h-1], 2);
          Operator gr = Zero;
          if (xi >= ximin && xi <= ximax)
            {
              const double teta = 1 / ( 1 + 4 / xi );
              gr += Operator{TabOL2ns.Evaluate(xi), teta};

              // Subtract the massless limit if the heavy quark is
              // active because already included in the ZM coefficient
              // function.
              if (h <= nf)
                gr -= Om0L2nsc + log(xi) * Om0L2nsl;
            }
          lNNLOns += gr;
          GlRad.insert({h, gr});
        }

      // Coefficient functions of the single components
      std::map<int, std::vector<std::map<int, Operator>>> Cf;

      // Light components. The NNNLO corrections are massless.
      const Operator l3ns = (fl11 ? OL3nsp0 : OL3nsp).at(nf);
      const Operator l3ps = (fl11 ? OL3ps0 : OL3ps).at(nf);
      const Operator l3g  = (fl11 ? OL3g0 : OL3g).at(nf);
      for (int k = 1; k <= nl; k++)
        Cf.insert({k, {
            {{DISNCBasis::CNS, Zero},    {DISNCBasis::CS, Zero},                {DISNCBasis::CG, Zero}},
            {{DISNCBasis::CNS, OL1ns},   {DISNCBasis::CS, OL1ns},               {DISNCBasis::CG, OL1g}},
            {{DISNCBasis::CNS, lNNLOns}, {DISNCBasis::CS, lNNLOns + 6 * OL2ps}, {DISNCBasis::CG, OL2g}},
            {{DISNCBasis::CNS, l3ns},    {DISNCBasis::CS, l3ns + 6 * l3ps},     {DISNCBasis::CG, l3g}}
          }});

      // Heavy components
      for (int k = nl + 1; k <= 6; k++)
        {
          // Compute value of xi and check whether it is within the
          // allowed interpolation range.
          const double xi  = pow(Q / Masses[k-1], 2);
          const bool  xiin = xi >= ximin && xi <= ximax;

          // Quark- (ns), other-quark- (ps), and gluon-initiated (g)
          // coefficient functions. The quark-initiated channel is
          // massless at NNLO, except for the gluon-radiation
          // corrections due to the other heavy quarks, and at NNNLO. If
          // the quark is not active, it only multiplies its intrinsic
          // component and is included up to NLO, where it is known.
          Operator O0ns = Zero;
          Operator O1ns = Zero;
          Operator O1g  = Zero;
          Operator O2ns = Zero;
          Operator O2ps = Zero;
          Operator O2g  = Zero;
          Operator O3ns = Zero;
          Operator O3ps = Zero;
          Operator O3g  = Zero;
          if (xiin)
            {
              const double teta = 1 / ( 1 + 4 / xi );
              O1g  += Operator{TabOL1g.Evaluate(xi),  teta};
              O2ps += Operator{TabOL2ps.Evaluate(xi), teta};
              O2g  += Operator{TabOL2g.Evaluate(xi),  teta};

              // NNNLO massive coefficient functions at the scale Q. The
              // other active heavy quarks are treated as massless.
              const int      nfl   = (k <= nf ? nf - 1 : nf);
              const double   lxi   = log(xi);
              const double   lxi2  = lxi * lxi;
              const double   beta0 = beta0qcd(nfl);
              const double   beta1 = beta1qcd(nfl);
              const Operator C1g   = TabOL1g.Evaluate(xi);
              const Operator C2ps  = TabOL2ps.Evaluate(xi);
              const Operator C2g   = TabOL2g.Evaluate(xi);
              const Operator C1gp0gg = C1g * p0gg.at(nfl);
              const Operator C1gp0gq = C1g * p0gq;
              const Operator C3ps  = TabOL3ps.Evaluate(xi) + ( nfl - nl ) * TabOL3psnf.Evaluate(xi)
                                     - lxi * ( C1g * p1gq.at(nfl) + C2g * p0gq + C2ps * p0qq - 2 * beta0 * C2ps )
                                     - lxi2 / 2 * ( C1gp0gg * p0gq + C1gp0gq * p0qq - 3 * beta0 * C1gp0gq );
              const Operator C3g   = TabOL3g.Evaluate(xi) + ( nfl - nl ) * TabOL3gnf.Evaluate(xi)
                                     - lxi * ( C1g * p1gg.at(nfl) - beta1 * C1g + C2ps * p0qg.at(nfl) + C2g * p0gg.at(nfl) - 2 * beta0 * C2g )
                                     - lxi2 / 2 * ( C1gp0gg * p0gg.at(nfl) + C1gp0gq * p0qg.at(nfl) - 3 * beta0 * C1gp0gg + 2 * pow(beta0, 2) * C1g );
              O3ps += Operator{C3ps, teta};
              O3g  += Operator{C3g,  teta};
              if (k <= nf)
                {
                  const double kappa = sqrt( 1 + 4 / xi );
                  const double heta  = 2 / ( 1 + kappa );
                  O0ns += ( heta * 4 / xi / kappa ) * Operator{Id, heta};
                  O1ns += heta * Operator{TabBL1hh.Evaluate(xi), heta};
                  O1g  += heta * Operator{TabBL1hg.Evaluate(xi), heta};
                  O2ps += heta * Operator{TabBL2hq.Evaluate(xi), heta};
                  O2g  += heta * Operator{TabBL2hg.Evaluate(xi), heta};
                  O2ns += lNNLOns - GlRad.at(k) + OL2ps;

                  // Matching at NNNLO
                  const double   lxi3   = lxi * lxi2;
                  const double   kappaL = 4 / xi / kappa;
                  const double   M1     = 4 * TR * lxi / 3;
                  const double   M2     = M1 * M1 + 38 * lxi / 3 + 14. / 3;
                  const Operator A1hg   = lxi * A1hg_l;
                  const Operator A2hg   = A2hg_c + lxi * A2hg_l + lxi2 * A2hg_l2;
                  const Operator A2hq   = A2hq_c + lxi * A2hq_l + lxi2 * A2hq_l2;
                  const Operator A2gg   = A2gg_c + lxi * A2gg_l + lxi2 * A2gg_l2;
                  const Operator A2gq   = A2gq_c + lxi * A2gq_l + lxi2 * A2gq_l2;
                  const Operator Ah2hg  = A2hg + M1 * A1hg;
                  const Operator Ah3hg  = A3hg.at(nfl)[0] + lxi * A3hg.at(nfl)[1] + lxi2 * A3hg.at(nfl)[2] + lxi3 * A3hg.at(nfl)[3]
                                          + M1 * Ah2hg - A1hg * A2gg;
                  const Operator Ah3hq  = A3hq.at(nfl)[0] + lxi * A3hq.at(nfl)[1] + lxi2 * A3hq.at(nfl)[2] + lxi3 * A3hq.at(nfl)[3]
                                          - A1hg * A2gq;
                  const Operator B1hh   = TabBL1hh.Evaluate(xi);
                  O3ps -= Operator{2 * M1 * C2ps + C1g * A2gq, teta} + heta * Operator{B1hh * A2hq + kappaL * Ah3hq, heta};
                  O3g  -= Operator{M1 * C2g + ( M2 - 2 * M1 * M1 ) * C1g + C1g * A2gg, teta} + heta * Operator{B1hh * Ah2hg + kappaL * Ah3hg, heta}
                          + ( OL2nsp.at(nf) + OL2ps ) * A1hg;

                  // The fl11 contributions are only known in the massless limit
                  O3ps += l3ps - OL3ps0.at(nf);
                  O3g  += l3g  - OL3g0.at(nf);
                  O3ns += l3ns + l3ps;

                  // Smooth transition of the NNNLO corrections to the
                  // massless limit, approached too slowly by the
                  // approximated coefficient functions.
                  const double tzm = log(xi / xiZMmin) / log(xiZMmax / xiZMmin);
                  const double wzm = (xi <= xiZMmin ? 1 : (xi >= xiZMmax ? 0 : 1 - tzm * tzm * ( 3 - 2 * tzm )));
                  O3ps = wzm * O3ps + ( 1 - wzm ) * l3ps;
                  O3g  = wzm * O3g  + ( 1 - wzm ) * l3g;
                }
              else
                {
                  // Remove the matching term from the NLO correction
                  const double kappa = sqrt( 1 + 4 / xi );
                  const double heta  = 2 / ( 1 + kappa );
                  O0ns += ( heta * 4 / xi / kappa ) * Operator{Id, heta};
                  O1ns += heta * Operator{TabBL1hh.Evaluate(xi) + ( 4 / xi / kappa ) * ( A1hh_c + lxi * A1hh_l ), heta};
                }
            }
          else if (k <= nf)
            {
              O1ns += OL1ns;
              O1g  += OL1g;
              O2ns += lNNLOns - GlRad.at(k) + OL2ps;
              O2ps += OL2ps;
              O2g  += OL2g;
              O3ns += l3ns + l3ps;
              O3ps += l3ps;
              O3g  += l3g;
            }

          // The singlet operand multiplies the sum over all quarks. The
          // non-singlet one has to compensate for the contribution of
          // the quark k.
          const Operator O2nsk = (k <= nf ? O2ns - O2ps : Zero);
          const Operator O3nsk = (k <= nf ? O3ns - O3ps : Zero);
          Cf.insert({k, {
              {{DISNCBasis::CNS, O0ns},  {DISNCBasis::CS, O0ns},             {DISNCBasis::CG, Zero}},
              {{DISNCBasis::CNS, O1ns},  {DISNCBasis::CS, O1ns},             {DISNCBasis::CG, O1g}},
              {{DISNCBasis::CNS, O2nsk}, {DISNCBasis::CS, O2nsk + 6 * O2ps}, {DISNCBasis::CG, O2g}},
              {{DISNCBasis::CNS, O3nsk}, {DISNCBasis::CS, O3nsk + 6 * O3ps}, {DISNCBasis::CG, O3g}}
            }});
        }

      // fl11 operands. They vanish below O(as^3) and for inactive quarks.
      if (fl11)
        for (auto& c : Cf)
          for (int i = 0; i < 4; i++)
            {
              c.second[i].insert({DISNCBasis::CQ11, (i == 3 && c.first <= nf ? OL3q11 : Zero)});
              c.second[i].insert({DISNCBasis::CG11, (i == 3 && c.first <= nf ? OL3g11 : Zero)});
            }

      // Fill in the single components and construct the total structure
      // function. Since the coefficient functions depend on the
      // component, the latter needs one operand per distribution.
      std::vector<std::map<int, Operator>> Tot(4);
      std::map<int, std::vector<ConvolutionMap::rule>> TotRules;
      for (int k = 1; k <= 6; k++)
        {
          // Convolution Basis
          const DISNCBasis Basis = (fl11 ? DISNCBasis{k, Ch[k-1], Ch11[k-1]} : DISNCBasis{k, Ch[k-1]});
          FObj.ConvBasis.insert({k, Basis});
          FObj.C0.insert({k, Set<Operator>{Basis, Cf.at(k)[0]}});
          FObj.C1.insert({k, Set<Operator>{Basis, Cf.at(k)[1]}});
          FObj.C2.insert({k, Set<Operator>{Basis, Cf.at(k)[2]}});
          FObj.C3.insert({k, Set<Operator>{Basis, Cf.at(k)[3]}});

          for (auto const& r : Basis.GetRules())
            {
              // Get rid of the distributions to be skipped
              if (std::find(skip.begin(), skip.end(), r.first) != skip.end())
                continue;

              TotRules[r.first] = {{r.first, r.first, 1}};
              for (int i = 0; i < 4; i++)
                {
                  Operator c = Zero;
                  for (auto const& o : r.second)
                    c += o.coefficient * Cf.at(k)[i].at(o.operand);
                  const auto it = Tot[i].find(r.first);
                  if (it == Tot[i].end())
                    Tot[i].insert({r.first, c});
                  else
                    it->second += c;
                }
            }
        }
      ConvolutionMap TMap{"DISNCBasis_totFONLL"};
      TMap.SetRules(TotRules);
      FObj.ConvBasis.insert({0, TMap});
      FObj.C0.insert({0, Set<Operator>{TMap, Tot[0]}});
      FObj.C1.insert({0, Set<Operator>{TMap, Tot[1]}});
      FObj.C2.insert({0, Set<Operator>{TMap, Tot[2]}});
      FObj.C3.insert({0, Set<Operator>{TMap, Tot[3]}});
      return FObj;
    };
    t.stop();

    return FLObj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2NCObjectsZMT(Grid                const& g,
                                                                                                              std::vector<double> const& Thresholds,
                                                                                                              double              const& IntEps)
  {
    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDT(g, Thresholds);

    report("Initializing StructureFunctionObjects for F2 Zero Mass for SIA... ");
    Timer t;

    // ===============================================================
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};

    // LO
    std::map<int, Operator> C2LO;
    C2LO.insert({DISNCBasis::CNS, Id});
    C2LO.insert({DISNCBasis::CS,  Id});
    C2LO.insert({DISNCBasis::CG,  Zero});

    // NLO
    std::map<int, Operator> C2NLO;
    const Operator O21ns{g, C21Tns{}, IntEps};
    const Operator O21g {g, C21Tg{},  IntEps};
    C2NLO.insert({DISNCBasis::CNS, O21ns});
    C2NLO.insert({DISNCBasis::CS,  O21ns});
    C2NLO.insert({DISNCBasis::CG,  O21g});

    // NNLO
    std::map<int, std::map<int, Operator>> C2NNLO;
    const Operator O22ps{g, C22Tps{}, IntEps};
    const Operator O22g {g, C22Tg{},  IntEps};
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator O22nsp{g, C22Tnsp{nf}, IntEps};
        const Operator O22t = O22nsp + 6 * O22ps;
        std::map<int, Operator> C2NNLOnf;
        C2NNLOnf.insert({DISNCBasis::CNS, O22nsp});
        C2NNLOnf.insert({DISNCBasis::CS,  O22t});
        C2NNLOnf.insert({DISNCBasis::CG,  O22g});
        C2NNLO.insert({nf, C2NNLOnf});
      }

    // Vector of distributions to skip
    const std::vector<int> skip = {2, 4, 6, 8, 10, 12};

    // Define object of the structure containing the DglapObjects
    const auto F2Obj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Determine number of active flavours.
      const int nf = NF(Q, Thresholds);

      // Effective charges. The charges of the components with mh >
      // Q are set to zero.
      std::vector<double> EffCh;
      for (int k = 1; k <= 6; k++)
        EffCh.push_back((k > nf ? 0 : Ch[k-1]));

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = nf;
      FObj.P    = PDFObj.at(nf);
      FObj.skip = skip;
      // Single structure function components.
      for (int k = 0; k <= 6; k++)
        {
// *INDENT-OFF*
          FObj.ConvBasis.insert({k, (k == 0 ? DISNCBasis{EffCh} : DISNCBasis{k, EffCh[k-1]})});
// *INDENT-ON*
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C2LO}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C2NLO}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C2NNLO.at(nf)}});
        }
      return FObj;
    };
    t.stop();

    return F2Obj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLNCObjectsZMT(Grid                const& g,
                                                                                                              std::vector<double> const& Thresholds,
                                                                                                              double              const& IntEps)
  {
    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDT(g, Thresholds);

    report("Initializing StructureFunctionObjects for FL Zero Mass for SIA... ");
    Timer t;

    // ===============================================================
    const Operator Zero{g, Null{}, IntEps};

    // LO
    std::map<int, Operator> CLLO;
    CLLO.insert({DISNCBasis::CNS, Zero});
    CLLO.insert({DISNCBasis::CS,  Zero});
    CLLO.insert({DISNCBasis::CG,  Zero});

    // NLO
    std::map<int, Operator> CLNLO;
    const Operator OL1ns{g, CL1Tns{}, IntEps};
    const Operator OL1g {g, CL1Tg{},  IntEps};
    CLNLO.insert({DISNCBasis::CNS, OL1ns});
    CLNLO.insert({DISNCBasis::CS,  OL1ns});
    CLNLO.insert({DISNCBasis::CG,  OL1g});

    // NNLO (for nf from 1 to 6)
    std::map<int, std::map<int, Operator>> CLNNLO;
    const Operator OL2ps{g, CL2Tps{}, IntEps};
    const Operator OL2g {g, CL2Tg{},  IntEps};
    for (int nf = 1; nf <= 6; nf++)
      {
        const Operator OL2nsp{g, CL2Tnsp{nf}, IntEps};
        const Operator OL2t = OL2nsp + 6 * OL2ps;
        std::map<int, Operator> CLNNLOnf;
        CLNNLOnf.insert({DISNCBasis::CNS, OL2nsp});
        CLNNLOnf.insert({DISNCBasis::CS,  OL2t});
        CLNNLOnf.insert({DISNCBasis::CG,  OL2g});
        CLNNLO.insert({nf, CLNNLOnf});
      }

    // Vector of distributions to skip
    const std::vector<int> skip = {2, 4, 6, 8, 10, 12};

    // Define object of the structure containing the DglapObjects
    const auto FLObj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Determine number of active flavours.
      const int nf = NF(Q, Thresholds);

      // Effective charges. The charges of the components with mh >
      // Q are set to zero.
      std::vector<double> EffCh;
      for (int k = 1; k <= 6; k++)
        EffCh.push_back((k > nf ? 0 : Ch[k-1]));

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = nf;
      FObj.P    = PDFObj.at(nf);
      FObj.skip = skip;
      // Single structure function components.
      for (int k = 0; k <= 6; k++)
        {
// *INDENT-OFF*
          FObj.ConvBasis.insert({k, (k == 0 ? DISNCBasis{EffCh} : DISNCBasis{k, EffCh[k-1]})});
// *INDENT-ON*
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), CLLO}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), CLNLO}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), CLNNLO.at(nf)}});
        }
      return FObj;
    };
    t.stop();

    return FLObj;
  }

  //_____________________________________________________________________________
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF3NCObjectsZMT(Grid                const& g,
                                                                                                              std::vector<double> const& Thresholds,
                                                                                                              double              const& IntEps)
  {
    // Initalise DGLAP objects need for scale variations
    const auto PDFObj = InitializeDglapObjectsQCDT(g, Thresholds);

    report("Initializing StructureFunctionObjects for F3 Zero Mass for SIA...\n");
    warning("InitializeF3NCObjectsZMT", "NNLO corrections currently unavailable");
    Timer t;

    // ===============================================================
    const Operator Id  {g, Identity{}, IntEps};
    const Operator Zero{g, Null{},     IntEps};

    // LO
    std::map<int, Operator> C3LO;
    C3LO.insert({DISNCBasis::CNS, Id});
    C3LO.insert({DISNCBasis::CS,  Id});
    C3LO.insert({DISNCBasis::CG,  Zero});

    // NLO
    std::map<int, Operator> C3NLO;
    const Operator O31ns{g, C31Tns{}, IntEps};
    C3NLO.insert({DISNCBasis::CNS, O31ns});
    C3NLO.insert({DISNCBasis::CS,  O31ns});
    C3NLO.insert({DISNCBasis::CG,  Zero});

    // NNLO
    std::map<int, std::map<int, Operator>> C3NNLO;
    for (int nf = 1; nf <= 6; nf++)
      {
        std::map<int, Operator> C3NNLOnf;
        C3NNLOnf.insert({DISNCBasis::CNS, Zero});
        C3NNLOnf.insert({DISNCBasis::CS,  Zero});
        C3NNLOnf.insert({DISNCBasis::CG,  Zero});
        C3NNLO.insert({nf, C3NNLOnf});
      }
    /*
        // NNLO
        std::map<int, std::map<int, Operator>> C3NNLO;
        for (int nf = 1; nf <= 6; nf++)
          {
            const Operator O32nsm{g, C32Tnsm{nf}, IntEps};
            const Operator O32t = O32nsm;
            std::map<int, Operator> C3NNLOnf;
            C3NNLOnf.insert({DISNCBasis::CNS, O32nsm});
            C3NNLOnf.insert({DISNCBasis::CS,  O32t});
            C3NNLOnf.insert({DISNCBasis::CG,  Zero});
            C3NNLO.insert({nf, C3NNLOnf});
          }
    */
    // Vector of distributions to skip
    const std::vector<int> skip = {1, 3, 5, 7, 9, 11};

    // Define object of the structure containing the DglapObjects
    const auto F3Obj = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      // Determine number of active flavours.
      const int nf = NF(Q, Thresholds);

      // Effective charges. The charges of the components with mh >
      // Q are set to zero.
      std::vector<double> EffCh;
      for (int k = 1; k <= 6; k++)
        EffCh.push_back((k > nf ? 0 : Ch[k-1]));

      // Fill in structure function object
      StructureFunctionObjects FObj;
      FObj.nf   = nf;
      FObj.P    = PDFObj.at(nf);
      FObj.skip = skip;
      // Single structure function components.
      for (int k = 0; k <= 6; k++)
        {
// *INDENT-OFF*
          FObj.ConvBasis.insert({k, (k == 0 ? DISNCBasis{EffCh} : DISNCBasis{k, EffCh[k-1]})});
// *INDENT-ON*
          FObj.C0.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C3LO}});
          FObj.C1.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C3NLO}});
          FObj.C2.insert({k, Set<Operator>{FObj.ConvBasis.at(k), C3NNLO.at(nf)}});
        }
      return FObj;
    };
    t.stop();

    return F3Obj;
  }

  //_____________________________________________________________________________
  std::pair<std::function<StructureFunctionObjects(double const&, std::vector<double> const&)>, std::map<int, DglapObjects>> EnforceThresholdContinuity(std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> const& FObj,
                                                                                                                                                        std::map<int, DglapObjects>                                                        const& DglapObj,
                                                                                                                                                        int                                                                                const& PerturbativeOrder,
                                                                                                                                                        std::function<double(double const&)>                                               const& Alphas,
                                                                                                                                                        double                                                                             const& xiR,
                                                                                                                                                        double                                                                             const& xiF,
                                                                                                                                                        std::function<double(double const&)>                                               const& AlphasSF)
  {
    report("Enforcing the continuity of the structure functions at the heavy-quark thresholds... ");
    Timer t;

    // Scale variation factors
    const double tR = 2 * log(xiR);
    const double tF = 2 * log(xiF);

    // Coupling used in the structure functions
    const std::function<double(double const&)> AlphasF = (AlphasSF ? AlphasSF : Alphas);

    // Make sure that the evolution basis is used and that the matching
    // has not been modified by this function already, in which case the
    // zeroth-order coefficient would not be equal to the unity matrix.
    for (auto const& obj : DglapObj)
      {
        const Set<Operator>& M0 = obj.second.MatchingConditions.at(0);
        if (M0.GetMap().GetName().find("Physical") != std::string::npos)
          throw std::runtime_error(error("EnforceThresholdContinuity", "The evolution objects have to be in the evolution basis."));

        for (auto const& m : M0.at(MatchingBasisQCD::M5).GetOperator())
          for (int i = 0; i < (int) m.size(0); i++)
            for (int j = 0; j < (int) m.size(1); j++)
              if (m(i, j) != 0)
                throw std::runtime_error(error("EnforceThresholdContinuity", "The matching of the evolution objects has already been modified. Use the original ones."));
      }

    // Collect heavy-quark thresholds and coupling above them
    const int nl = DglapObj.begin()->first;
    std::map<int, double> Thresholds;
    std::map<int, double> AlphasTh;
    for (auto const& obj : DglapObj)
      if (obj.first > nl)
        {
          const double thr = obj.second.Threshold;
          Thresholds.insert({obj.first, thr});
          AlphasTh.insert({obj.first, Alphas(thr * ( 1 + eps8 ))});
        }

    // Auxiliary operators
    const Grid& g = DglapObj.begin()->second.SplittingFunctions.at(0).at(0).GetGrid();
    const Operator Zero{g, Null{}, eps5};
    const Operator Id{g, Identity{}, eps5};

    // Evolution objects with the modified matching and inverse of the
    // upward matching matrix in the evolution basis. The label is the
    // number of active flavours above threshold.
    std::map<int, DglapObjects> DglapObjC = DglapObj;
    const auto Match = MatchingConditions(DglapObj, PerturbativeOrder, AlphasTh);
    std::map<int, std::map<int, std::map<int, Operator>>> InvMatch;
    for (auto const& thr : Thresholds)
      {
        const int nf = thr.first - 1;
        const Set<Operator> MatchUp = Match(true, nf);
        std::map<int, Operator> Up = MatchUp.GetObjects();

        // Redefine the heavy-initiated elements of the matching matrix
        // according to Eq. (4.53) of
        // docs/latex/pdf/StructureFunctions.pdf:
        //
        //   A_HH = 1 / ( 1 - as * A_HH^(1) - as^2 * ( A_HH^(2) - A_HH^(1) * A_HH^(1) ) ),
        //   A_gH = ( as * A_gH^(1) + as^2 * ( A_gH^(2) - A_gH^(1) * A_HH^(1) ) ) * A_HH,
        //   A_qH = as^2 * A_qH^(2) * A_HH,
        //
        // where A_qH refers to a single light flavour. This makes the
        // matching matrix safely invertible and conserves momentum. The
        // terms proportional to as^2 are included from NNLO on.
        if (PerturbativeOrder > 0)
          {
            const double cp  = AlphasTh.at(thr.first) / FourPi;
            const double cp2 = cp * cp;
            const std::map<int, Set<Operator>>& mc = DglapObj.at(nf).MatchingConditions;

            // Truncated elements
            const Operator AgH1 = mc.at(1).at(MatchingBasisQCD::M2);
            const Operator AHH1 = mc.at(1).at(MatchingBasisQCD::M5);
            Operator dAgH = ( - cp ) * AgH1;
            Operator dAHH = ( - cp ) * AHH1;
            Operator dAqH = Zero;

            // Inverse of A_HH, and A_gH and A_qH divided by A_HH
            Operator AHH = Id - cp * AHH1;
            Operator RgH = cp * AgH1;
            Operator RqH = Zero;
            if (PerturbativeOrder > 1)
              {
                // Extract the heavy-initiated coefficients by combining
                // the operands in such a way that the light-initiated
                // ones cancel.
                const Operator AqH2 = mc.at(2).at(MatchingBasisQCD::M12);
                const Operator AgH2 = ( 1. / ( nf + 1 ) ) * ( mc.at(2).at(MatchingBasisQCD::M2) + nf * mc.at(2).at(MatchingBasisQCD::M3) );
                const Operator AHH2 = ( 1. / ( nf + 1 ) ) * ( mc.at(2).at(MatchingBasisQCD::M5) + nf * mc.at(2).at(MatchingBasisQCD::M6) ) - nf * AqH2;
                dAgH -= cp2 * AgH2;
                dAHH -= cp2 * AHH2;
                dAqH -= cp2 * AqH2;
                AHH  -= cp2 * ( AHH2 - AHH1 * AHH1 );
                RgH  += cp2 * ( AgH2 - AgH1 * AHH1 );
                RqH  += cp2 * AqH2;
              }
            AHH.Invert();

            // Differences with respect to the truncated elements
            dAgH += RgH * AHH;
            dAHH += AHH - Id;
            dAqH += RqH * AHH;

            // Correct the operands
            const Operator dASH = dAHH + nf * dAqH;
            Up.at(MatchingBasisQCD::M2)  += dAgH;
            Up.at(MatchingBasisQCD::M3)  += dAgH;
            Up.at(MatchingBasisQCD::M5)  += dASH;
            Up.at(MatchingBasisQCD::M6)  += dASH;
            Up.at(MatchingBasisQCD::M9)  += dASH;
            Up.at(MatchingBasisQCD::M12) += dAqH;
          }

        // Matching matrix in the evolution basis
        const MatchingBasisQCD MatchBasis{nf};
        std::map<int, std::map<int, Operator>> A;
        std::map<int, std::map<int, Operator>> Ainv;
        for (auto const& r : MatchBasis.GetRules())
          {
            Ainv[r.first].insert({r.first, Id});
            for (auto const& o : r.second)
              {
                const auto it = A[r.first].find(o.object);
                if (it == A.at(r.first).end())
                  A.at(r.first).insert({o.object, o.coefficient * Up.at(o.operand)});
                else
                  it->second += o.coefficient * Up.at(o.operand);
              }
          }

        // Invert the matching matrix by operating on its columns until
        // it becomes the unity matrix, while applying the same
        // operations to the unity matrix (Gauss-Jordan elimination).
        for (int c = 0; c < (int) A.size(); c++)
          {
            Operator piv = A.at(c).at(c);
            piv.Invert();
            for (auto* m : {&A, &Ainv})
              for (auto& r : *m)
                if (r.second.contains(c))
                  r.second.at(c) *= piv;

            const std::map<int, Operator> Ac = A.at(c);
            for (auto const& o : Ac)
              if (o.first != c)
                for (auto* m : {&A, &Ainv})
                  for (auto& r : *m)
                    if (r.second.contains(c))
                      {
                        r.second.insert({o.first, Zero});
                        r.second.at(o.first) -= r.second.at(c) * o.second;
                      }
          }
        InvMatch.insert({thr.first, Ainv});

        // Extract the operands of the inverse by solving the rules in
        // MatchingBasisQCD.
        if (PerturbativeOrder > 0)
          {
            const int h = 2 * nf + 1;
            const int l = 2 * nf - 1;
            std::map<int, Operator> Down;
            Down.insert({MatchingBasisQCD::M0,  Id});
            Down.insert({MatchingBasisQCD::M1,  Ainv.at(0).at(0) - Id});
            Down.insert({MatchingBasisQCD::M2,  6 * Ainv.at(0).at(1)});
            Down.insert({MatchingBasisQCD::M3,  - ( nf + 1 ) * Ainv.at(0).at(h)});
            Down.insert({MatchingBasisQCD::M4,  Ainv.at(1).at(0)});
            Down.insert({MatchingBasisQCD::M5,  6 * ( Ainv.at(1).at(1) - Id )});
            Down.insert({MatchingBasisQCD::M6,  - ( nf + 1 ) * Ainv.at(1).at(h)});
            Down.insert({MatchingBasisQCD::M7,  Ainv.at(l).at(l) - Id});
            Down.insert({MatchingBasisQCD::M8,  ( - 1. / nf ) * Ainv.at(h).at(0)});
            Down.insert({MatchingBasisQCD::M10, Ainv.at(l+1).at(l+1) - Id});
            Down.insert({MatchingBasisQCD::M11, Ainv.at(2).at(2) - Ainv.at(l+1).at(l+1)});
            Down.insert({MatchingBasisQCD::M12, pow(nf + 1, -2) * ( Down.at(MatchingBasisQCD::M5) + nf * Down.at(MatchingBasisQCD::M6) + ( 6. / nf ) * Ainv.at(h).at(1) - ( nf + 1 ) * ( Ainv.at(h).at(h) - Id ) )});
            Down.insert({MatchingBasisQCD::M9,  ( nf + 1 ) * ( Down.at(MatchingBasisQCD::M7) + Down.at(MatchingBasisQCD::M12) ) - ( 6. / nf ) * Ainv.at(h).at(1)});

            // The evolution uses M0 + as * M1 + ... upwards and M0 - as
            // * M1 - ... downwards. Therefore, set M0 = ( A + A^{-1} )
            // / 2, M1 = ( A - A^{-1} ) / ( 2 * as ), and all other
            // coefficients to zero.
            const double cp = AlphasTh.at(thr.first) / FourPi;
            std::map<int, std::map<int, Operator>> Coeffs;
            for (auto const& m : DglapObj.at(nf).MatchingConditions)
              for (auto const& u : Up)
                if (m.first == 0)
                  Coeffs[m.first].insert({u.first, 0.5 * ( u.second + Down.at(u.first) )});
                else if (m.first == 1)
                  Coeffs[m.first].insert({u.first, ( 0.5 / cp ) * ( u.second - Down.at(u.first) )});
                else
                  Coeffs[m.first].insert({u.first, Zero});
            for (auto const& c : Coeffs)
              DglapObjC.at(nf).MatchingConditions.at(c.first) = Set<Operator>{MatchUp.GetMap(), c.second};
          }
      }

    // Terms in square brackets in Eq. (4.51) of
    // docs/latex/pdf/StructureFunctions.pdf for unit charges. The keys
    // are: number of charges (6 without and 30 with fl11
    // contributions), number of active flavours, {component, m}, and
    // distribution. m is zero except for the fl11 contributions, for
    // which it is the number of active flavours at which they switch on.
    std::map<int, std::map<int, std::map<std::pair<int, int>, std::map<int, Operator>>>> Brackets;
    for (int const& nch : {6, 30})
      {
        // Set charges in such a way that the fl11 ones are equal to one
        // for all active quarks.
        std::vector<double> Ch(nch, 0.);
        for (int i = 0; i < (nch == 6 ? 6 : 13); i++)
          Ch[i] = 1;

        for (auto const& thr : Thresholds)
          {
            // Coefficient functions below (h - 1) and above (h)
            // threshold, one operator per distribution. They include
            // the scale-variation terms and are computed where the
            // factorisation scale is equal to the threshold.
            const int h = thr.first;
            std::map<int, std::map<std::pair<int, int>, std::map<int, Operator>>> B;
            for (int const& nf : {h - 1, h})
              {
                const double Q  = thr.second / xiF * ( nf == h ? 1 + eps8 : 1 - eps8 );
                const double cp = AlphasF(xiR * Q) / FourPi;
                const double b0 = beta0qcd(nf);
                const double b1 = beta1qcd(nf);
                if (!( cp > 0 && cp < 1 / FourPi ))
                  throw std::runtime_error(error("EnforceThresholdContinuity", "The strong coupling at the scale " + std::to_string(xiR * Q) + " GeV is not perturbative. Use larger thresholds."));

                const StructureFunctionObjects FObjQ = FObj(Q, Ch);
                if (FObjQ.nf != nf)
                  throw std::runtime_error(error("EnforceThresholdContinuity", "The heavy-quark thresholds of the coefficient functions must be distinct and equal to those of the evolution divided by xiF."));

                // Renormalisation-scale variation: the i-th line gives
                // the coefficients of C0, C1, ... at order i.
                const std::vector<std::vector<double>> RV{{1}, {0, 1}, {0, tR * b0, 1}, {0, tR * ( b1 + pow(b0, 2) * tR ), 2 * tR * b0, 1}};

                // Factorisation-scale variation: the j-th line gives the
                // products of splitting functions, identified by their
                // orders, and the respective coefficients at order j.
                const std::vector<std::map<std::vector<int>, double>> FV
                {
                  {{{}, 1}},
                  {{{0}, - tF}},
                  {{{0}, - tF * tR * b0 + pow(tF, 2) * b0 / 2}, {{1}, - tF}, {{0, 0}, pow(tF, 2) / 2}},
                  {
                    {{0}, pow(tF, 2) * b1 / 2 - tF * tR * b1 - pow(tF, 3) * pow(b0, 2) / 3 + pow(tF, 2) * tR * pow(b0, 2) - tF * pow(tR, 2) * pow(b0, 2)},
                    {{1}, pow(tF, 2) * b0 - 2 * tF * tR * b0}, {{2}, - tF}, {{0, 0}, - pow(tF, 3) * b0 / 2 + pow(tF, 2) * tR * b0},
                    {{0, 1}, pow(tF, 2) / 2}, {{1, 0}, pow(tF, 2) / 2}, {{0, 0, 0}, - pow(tF, 3) / 6}
                  }
                };

                const std::vector<std::map<int, Set<Operator>>> C{FObjQ.C0, FObjQ.C1, FObjQ.C2, FObjQ.C3};
                for (int k = 1; k <= 6; k++)
                  {
                    // Coefficient functions order by order. The fl11
                    // contributions start at the highest order and thus
                    // have no scale-variation terms.
                    std::vector<std::map<int, Operator>> c(PerturbativeOrder + 1);
                    std::map<int, Operator> Empty;
                    std::map<int, Operator> c11;
                    for (auto const& r : FObjQ.ConvBasis.at(k).GetRules())
                      {
                        // Get rid of the distributions to be skipped
                        if (std::find(FObjQ.skip.begin(), FObjQ.skip.end(), r.first) != FObjQ.skip.end())
                          continue;

                        Empty.insert({r.first, Zero});
                        c11.insert({r.first, Zero});
                        for (int i = 0; i <= PerturbativeOrder; i++)
                          {
                            c[i].insert({r.first, Zero});
                            for (auto const& o : r.second)
                              if (o.operand == DISNCBasis::CQ11 || o.operand == DISNCBasis::CG11)
                                c11.at(r.first) += ( pow(cp, i) * o.coefficient ) * C[i].at(k).at(o.operand);
                              else
                                for (int l = 0; l <= i; l++)
                                  if (RV[i][l] != 0)
                                    c[i].at(r.first) += ( pow(cp, i) * RV[i][l] * o.coefficient ) * C[l].at(k).at(o.operand);
                          }
                      }

                    // Multiply by the splitting functions and sum over
                    // the orders.
                    std::map<int, Operator> ct = Empty;
                    for (int i = 0; i <= PerturbativeOrder; i++)
                      for (int j = 0; j <= PerturbativeOrder - i; j++)
                        for (auto const& v : FV[j])
                          {
                            if (v.second == 0)
                              continue;

                            std::map<int, Operator> cv = c[i];
                            for (int const& p : v.first)
                              {
                                const Set<Operator>& Sp = FObjQ.P.SplittingFunctions.at(p);
                                std::map<int, Operator> cvp = Empty;
                                for (auto const& d : cv)
                                  for (auto const& o : Sp.GetMap().GetRules().at(d.first))
                                    cvp.at(o.object) += o.coefficient * ( d.second * Sp.at(o.operand) );
                                cv = cvp;
                              }
                            for (auto const& d : cv)
                              ct.at(d.first) += ( pow(cp, j) * v.second ) * d.second;
                          }

                    B[nf].insert({{k, 0}, ct});
                    if (nch == 30)
                      for (int m = std::max(k, nl); m <= h; m++)
                        B[nf].insert({{k, m}, (nf >= m ? c11 : Empty)});
                  }
              }

            // Include the correction due to the previous threshold
            std::map<std::pair<int, int>, std::map<int, Operator>> D = B.at(h-1);
            if (h - 1 > nl)
              for (auto const& b : Brackets.at(nch).at(h-1))
                for (auto const& o : b.second)
                  D.at(b.first).at(o.first) += pow(Thresholds.at(h-1) / thr.second, 2) * o.second;

            // Multiply the coefficient functions by the inverse of the
            // matching matrix from the right and subtract those above
            // threshold.
            for (auto& b : D)
              {
                const std::map<int, Operator> Cb = b.second;
                for (auto& o : b.second)
                  o.second = ( - 1 ) * B.at(h).at(b.first).at(o.first);
                for (auto const& r : Cb)
                  for (auto const& o : InvMatch.at(h).at(r.first))
                    b.second.at(o.first) += r.second * o.second;
              }
            Brackets[nch].insert({h, D});
          }
      }

    // Define object with the correction included
    const auto FObjC = [=] (double const& Q, std::vector<double> const& Ch) -> StructureFunctionObjects
    {
      const StructureFunctionObjects FObjQ = FObj(Q, Ch);
      const int nf = FObjQ.nf;

      // Correction to the single components and to the total (zero) with
      // the appropriate charges.
      std::map<int, std::map<int, Operator>> Corr;
      if (nf > nl)
        for (auto const& b : Brackets.at(Ch.size()).at(nf))
          {
            const int k = b.first.first;
            const int m = b.first.second;
            double fact = (m == 0 ? Ch[k-1] : 0);
            if (m > 0)
              for (int j = 1; j <= nf; j++)
                if (std::max({j, k, nl}) == m)
                  fact += Ch[5+k] * Ch[11+j] + Ch[17+k] * Ch[23+j];
            fact *= pow(Thresholds.at(nf) / xiF / Q, 2) / pow(AlphasF(xiR * Q) / FourPi, PerturbativeOrder);
            for (int const& i : {0, k})
              for (auto const& o : b.second)
                {
                  const auto it = Corr[i].find(o.first);
                  if (it == Corr.at(i).end())
                    Corr.at(i).insert({o.first, fact * o.second});
                  else
                    it->second += fact * o.second;
                }
          }

      // Fill in structure function object using one operand per
      // distribution. The correction already includes the
      // scale-variation terms. Therefore, include it in the coefficient
      // functions of the highest order, which have none.
      StructureFunctionObjects FObjQC;
      FObjQC.nf   = nf;
      FObjQC.P    = FObjQ.P;
      FObjQC.skip = FObjQ.skip;
      const std::vector<std::map<int, Set<Operator>>> C{FObjQ.C0, FObjQ.C1, FObjQ.C2, FObjQ.C3};
      for (auto const& b : FObjQ.ConvBasis)
        {
          const int k = b.first;
          std::vector<std::map<int, Operator>> Cf(4);
          std::map<int, std::vector<ConvolutionMap::rule>> Rules;
          for (auto const& r : b.second.GetRules())
            {
              if (std::find(FObjQ.skip.begin(), FObjQ.skip.end(), r.first) != FObjQ.skip.end())
                continue;

              Rules[r.first] = {{r.first, r.first, 1}};
              for (int i = 0; i < 4; i++)
                {
                  Operator c = Zero;
                  for (auto const& o : r.second)
                    c += o.coefficient * C[i].at(k).at(o.operand);
                  if (i == PerturbativeOrder && nf > nl)
                    c += Corr.at(k).at(r.first);
                  Cf[i].insert({r.first, c});
                }
            }
          ConvolutionMap CMap{b.second.GetName() + "_continuous"};
          CMap.SetRules(Rules);
          FObjQC.ConvBasis.insert({k, CMap});
          FObjQC.C0.insert({k, Set<Operator>{CMap, Cf[0]}});
          FObjQC.C1.insert({k, Set<Operator>{CMap, Cf[1]}});
          FObjQC.C2.insert({k, Set<Operator>{CMap, Cf[2]}});
          FObjQC.C3.insert({k, Set<Operator>{CMap, Cf[3]}});
        }
      return FObjQC;
    };
    t.stop();

    return {FObjC, DglapObjC};
  }

  //_____________________________________________________________________________
  std::map<int, Observable<>> BuildStructureFunctions(std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> const& FObj,
                                                      std::function<std::map<int, double>(double const&, double const&)>                 const& InDistFunc,
                                                      int                                                                                const& PerturbativeOrder,
                                                      std::function<double(double const&)>                                               const& Alphas,
                                                      std::function<std::vector<double>(double const&)>                                  const& Couplings,
                                                      double                                                                             const& xiR,
                                                      double                                                                             const& xiF)
  {
    // Scale variation factors
    const double tR = 2 * log(xiR);
    const double tF = 2 * log(xiF);

    // Call FObj at energy 1 to use it for those quantities that do
    // not depend on Q.
    const StructureFunctionObjects FObj1 = FObj(1, Couplings(1));

    // Get grid.
    Grid const& g = FObj1.C0.at(1).at(0).GetGrid();

    // Get skip vector.
    const std::vector<int> skip = FObj1.skip;

    // Cycle over the key of the convolution basis map.
    std::map<int, Observable<>> F;
    for (auto it = FObj1.ConvBasis.begin(); it != FObj1.ConvBasis.end(); ++it)
      {
        // Structure function index.
        const int k = it->first;

        // Create Observable
        Observable<> Obs{};

        // Split the computation into different cases to avoid
        // computing more convolutions than necessary.
        if (xiF == 1)
          {
            // Declare and then allocate coefficient function
            // according to whether renormalisation-scale-variation
            // terms have to be included or not.
            std::function<Set<Operator>(double const&)> Cf;

            if (xiR == 1)
              Cf = [=] (double const& Q) -> Set<Operator>
              {
                const StructureFunctionObjects FObjQ = FObj(Q, Couplings(Q));
                const double cp  = Alphas(Q) / FourPi;
                const double cp2 = cp * cp;
                const double cp3 = cp * cp2;
                Set<Operator> CoefFuncs = FObjQ.C0.at(k);
                if (PerturbativeOrder > 0)
                  CoefFuncs += cp * FObjQ.C1.at(k);
                if (PerturbativeOrder > 1)
                  CoefFuncs += cp2 * FObjQ.C2.at(k);
                if (PerturbativeOrder > 2)
                  CoefFuncs += cp3 * FObjQ.C3.at(k);
                return CoefFuncs;
              };
            else
              Cf = [=] (double const& Q) -> Set<Operator>
              {
                const StructureFunctionObjects FObjQ = FObj(Q, Couplings(Q));
                const double cp  = Alphas(xiR * Q) / FourPi;
                const double cp2 = cp * cp;
                const double cp3 = cp * cp2;
                const double b0  = beta0qcd(FObjQ.nf);
                const double b1  = beta1qcd(FObjQ.nf);
                Set<Operator> CoefFuncs = FObjQ.C0.at(k);
                if (PerturbativeOrder > 0)
                  CoefFuncs += cp * FObjQ.C1.at(k);
                if (PerturbativeOrder > 1)
                  CoefFuncs += cp2 * ( FObjQ.C2.at(k) + ( tR * b0 ) * FObjQ.C1.at(k) );
                if (PerturbativeOrder > 2)
                  CoefFuncs += cp3 * ( FObjQ.C3.at(k) + ( 2 * tR * b0 ) * FObjQ.C2.at(k) + ( tR * ( b1 + pow(b0, 2) * tR ) ) * FObjQ.C1.at(k) );
                return CoefFuncs;
              };

            // Define distribution-function functions
            const auto DistF = [=, &g] (double const& Q) -> Set<Distribution>
            {
              return Set<Distribution>{FObj(Q, Couplings(Q)).ConvBasis.at(k), DistributionMap(g, InDistFunc, xiF * Q, skip)};
            };

            // Add pair to the observable
            Obs.AddConvolutionPair(Cf, DistF);
          }
        else
          {
            // Declare vectors of coefficient functions and PDFs, each
            // one having as many entried a perturbative orders
            // needed.
            std::vector<std::function<Set<Operator>(double const&)>> Cfv(PerturbativeOrder + 1);
            std::vector<std::function<Set<Distribution>(double const&)>> DistFv(PerturbativeOrder + 1);

            // LO
            Cfv[0] = [=] (double const& Q) -> Set<Operator> { return FObj(Q, Couplings(Q)).C0.at(k); };
            DistFv[0] = [=, &g] (double const& Q) -> Set<Distribution>
            {
              return Set<Distribution>{FObj(Q, Couplings(Q)).ConvBasis.at(k), DistributionMap(g, InDistFunc, xiF * Q, skip)};
            };

            // NLO
            if (PerturbativeOrder > 0)
              {
                Cfv[1] = [=] (double const& Q) -> Set<Operator> { return Alphas(xiR * Q) / FourPi * FObj(Q, Couplings(Q)).C1.at(k); };
                DistFv[1] = [=, &g] (double const& Q) -> Set<Distribution>
                {
                  const StructureFunctionObjects FObjQ = FObj(Q, Couplings(Q));
                  const double cp = Alphas(xiR * Q) / FourPi;
                  const ConvolutionMap CMap = FObjQ.P.SplittingFunctions.at(0).GetMap();
                  const Set<Distribution> F{CMap, DistributionMap(g, InDistFunc, xiF * Q)};
                  const Set<Distribution> P0F = FObjQ.P.SplittingFunctions.at(0) * F;
                  const Set<Distribution> D1  = ( - cp * tF ) * P0F;
                  return Set<Distribution>{FObjQ.ConvBasis.at(k), D1.GetObjects()};
                };
              }

            // NNLO
            if (PerturbativeOrder > 1)
              {
                Cfv[2] = [=] (double const& Q) -> Set<Operator>
                {
                  const StructureFunctionObjects FObjQ = FObj(Q, Couplings(Q));
                  return pow(Alphas(xiR * Q) / FourPi, 2) * ( FObjQ.C2.at(k) + ( tR * beta0qcd(FObjQ.nf) ) * FObjQ.C1.at(k) );
                };
                DistFv[2] = [=, &g] (double const& Q) -> Set<Distribution>
                {
                  const StructureFunctionObjects FObjQ = FObj(Q, Couplings(Q));
                  const double cp2 = pow(Alphas(xiR * Q) / FourPi, 2);
                  const double b0  = beta0qcd(FObjQ.nf);
                  const ConvolutionMap CMap = FObjQ.P.SplittingFunctions.at(0).GetMap();
                  const Set<Distribution> F{CMap, DistributionMap(g, InDistFunc, xiF * Q)};
                  const Set<Distribution> P0F   = FObjQ.P.SplittingFunctions.at(0) * F;
                  const Set<Distribution> P1F   = FObjQ.P.SplittingFunctions.at(1) * F;
                  const Set<Distribution> P0P0F = FObjQ.P.SplittingFunctions.at(0) * P0F;
                  const Set<Distribution> D2    = cp2 * ( ( - tF ) * P1F + ( pow(tF, 2) / 2 ) * P0P0F + ( - tF * tR * b0 + pow(tF, 2) * b0 / 2 ) * P0F );
                  return Set<Distribution>{FObjQ.ConvBasis.at(k), D2.GetObjects()};
                };
              }

            // NNNLO
            if (PerturbativeOrder > 2)
              {
                Cfv[3] = [=] (double const& Q) -> Set<Operator>
                {
                  const StructureFunctionObjects FObjQ = FObj(Q, Couplings(Q));
                  return pow(Alphas(xiR * Q) / FourPi, 3) * ( FObjQ.C3.at(k) + ( 2 * tR * beta0qcd(FObjQ.nf) ) * FObjQ.C2.at(k)
                                                              + ( tR * ( beta1qcd(FObjQ.nf) + pow(beta0qcd(FObjQ.nf), 2) * tR ) ) * FObjQ.C1.at(k) );
                };
                DistFv[3] = [=, &g] (double const& Q) -> Set<Distribution>
                {
                  const StructureFunctionObjects FObjQ = FObj(Q, Couplings(Q));
                  const double cp3 = pow(Alphas(xiR * Q) / FourPi, 3);
                  const double b0  = beta0qcd(FObjQ.nf);
                  const double b1  = beta1qcd(FObjQ.nf);
                  const ConvolutionMap CMap = FObjQ.P.SplittingFunctions.at(0).GetMap();
                  const Set<Distribution> F{CMap, DistributionMap(g, InDistFunc, xiF * Q)};
                  const Set<Distribution> P0F     = FObjQ.P.SplittingFunctions.at(0) * F;
                  const Set<Distribution> P1F     = FObjQ.P.SplittingFunctions.at(1) * F;
                  const Set<Distribution> P2F     = FObjQ.P.SplittingFunctions.at(2) * F;
                  const Set<Distribution> P0P0F   = FObjQ.P.SplittingFunctions.at(0) * P0F;
                  const Set<Distribution> P0P0P0F = FObjQ.P.SplittingFunctions.at(0) * P0P0F;
                  const Set<Distribution> P0P1F   = 0.5 * ( FObjQ.P.SplittingFunctions.at(0) * P1F + FObjQ.P.SplittingFunctions.at(1) * P0F );
                  const Set<Distribution> D3      = cp3 * ( ( pow(tF, 2) * b1 / 2 - tF * tR * b1 - pow(tF, 3) * pow(b0, 2) / 3 + pow(tF, 2) * tR * pow(b0, 2) - tF * pow(tR, 2) * pow(b0, 2) ) * P0F
                                                            + ( pow(tF, 2) * b0 - 2 * tF * tR * b0 ) * P1F
                                                            + ( - tF ) * P2F
                                                            + ( - pow(tF, 3) * b0 / 2 + pow(tF, 2) * tR * b0 ) * P0P0F
                                                            + ( - pow(tF, 3) / 6 ) * P0P0P0F
                                                            + pow(tF, 2) * P0P1F );
                  return Set<Distribution>{FObjQ.ConvBasis.at(k), D3.GetObjects()};
                };
              }

            // Combine coefficient functions and PDFs
            for (int i = 0; i <= PerturbativeOrder; i++)
              for (int j = 0; j <= PerturbativeOrder - i; j++)
                Obs.AddConvolutionPair(Cfv[i], DistFv[j]);
          }

        // Finally insert Observable
        F.insert({k, Obs});
      }
    return F;
  }

  //_____________________________________________________________________________
  std::map<int, Observable<>> BuildStructureFunctions(std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> const& FObj,
                                                      std::function<std::map<int, double>(double const&, double const&)>                 const& InDistFunc,
                                                      std::function<std::vector<double>(double const&)>                                  const& Couplings)
  {
    // Call FObj at energy 4 to use it for those quantities that do
    // not depend on Q.
    const StructureFunctionObjects FObjRef = FObj(4, Couplings(4));

    // Get grid.
    Grid const& g = FObjRef.C0.at(1).at(0).GetGrid();

    // Get skip vector.
    const std::vector<int> skip = FObjRef.skip;

    // Cycle over the key of the convolution basis map.
    std::map<int, Observable<>> F;
    for (auto it = FObjRef.ConvBasis.begin(); it != FObjRef.ConvBasis.end(); ++it)
      {
        // Structure function index.
        const int k = it->first;

        // Allocate coefficient functions
        const std::function<Set<Operator>(double const&)> Cf = [=] (double const& Q) -> Set<Operator> { return FObj(Q, Couplings(Q)).C0.at(k); };

        // Define distribution functions
        const auto DistF = [=, &g] (double const& Q) -> Set<Distribution>
        {
          return Set<Distribution>{FObj(Q, Couplings(Q)).ConvBasis.at(k), DistributionMap(g, InDistFunc, Q, skip)};
        };

        // Finally insert Observable
        F.insert({k, Observable<>{Cf, DistF}});
      }
    return F;
  }

  //_____________________________________________________________________________
  std::map<int, Observable<>> BuildStructureFunctions(std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> const& FObj,
                                                      std::function<double(int const&, double const&, double const&)>                    const& InDistFunc,
                                                      int                                                                                const& PerturbativeOrder,
                                                      std::function<double(double const&)>                                               const& Alphas,
                                                      std::function<std::vector<double>(double const&)>                                  const& Couplings,
                                                      double                                                                             const& xiR,
                                                      double                                                                             const& xiF)
  {
    const auto InDistFuncMap = [=] (double const& x, double const& Q) -> std::map<int, double>
    {
      std::map<int, double> DistMap;
      for (int i = 0; i <= 12; i++)
        DistMap.insert({i,InDistFunc(i, x, Q)});
      return DistMap;
    };
    return BuildStructureFunctions(FObj, InDistFuncMap, PerturbativeOrder, Alphas, Couplings, xiR, xiF);
  }

  //_____________________________________________________________________________
  Distribution BuildStructureFunctions(StructureFunctionObjects    const& FObjQ,
                                       std::map<int, Distribution> const& InDistFuncQ,
                                       int                         const& PerturbativeOrder,
                                       double                      const& AlphasQ,
                                       int                         const& k,
                                       double                      const& xiR,
                                       double                      const& xiF)
  {
    // Scale variation factors
    const double tR = 2 * log(xiR);
    const double tF = 2 * log(xiF);

    // Gather coupling constant and its powers, beta function
    // coefficients, and splitting functions convoluted with the input
    // PDFs.
    const double cp  = AlphasQ / FourPi;
    const double cp2 = cp * cp;
    const double cp3 = cp * cp2;
    const double b0  = beta0qcd(FObjQ.nf);
    const double b1  = beta1qcd(FObjQ.nf);

    const ConvolutionMap CMap = FObjQ.P.SplittingFunctions.at(0).GetMap();
    const Set<Distribution> F{CMap, InDistFuncQ};
    const Set<Distribution> P0F     = FObjQ.P.SplittingFunctions.at(0) * F;
    const Set<Distribution> P1F     = FObjQ.P.SplittingFunctions.at(1) * F;
    const Set<Distribution> P2F     = FObjQ.P.SplittingFunctions.at(2) * F;
    const Set<Distribution> P0P0F   = FObjQ.P.SplittingFunctions.at(0) * P0F;
    const Set<Distribution> P0P1F   = 0.5 * ( FObjQ.P.SplittingFunctions.at(0) * P1F + FObjQ.P.SplittingFunctions.at(1) * P0F );
    const Set<Distribution> P0P0P0F = FObjQ.P.SplittingFunctions.at(0) * P0P0F;

    // Allocate vectors of coeffient functions and PDFs
    std::vector<Set<Operator>> Cfv(PerturbativeOrder + 1);
    std::vector<Set<Distribution>> DistFv(PerturbativeOrder + 1);

    // LO. Drop the distributions in "skip" (e.g. the valence ones for
    // F2 and FL), as DistributionMap does for the Observable version.
    std::map<int, Distribution> InDistFuncQSkip = InDistFuncQ;
    for (int const& s : FObjQ.skip)
      InDistFuncQSkip.erase(s);
    Cfv[0] = FObjQ.C0.at(k);
    DistFv[0] = Set<Distribution> {FObjQ.ConvBasis.at(k), InDistFuncQSkip};

    // NLO
    if (PerturbativeOrder > 0)
      {
        Cfv[1] = cp * FObjQ.C1.at(k);
        DistFv[1] = Set<Distribution> {FObjQ.ConvBasis.at(k), (( - cp * tF ) * P0F).GetObjects()};
      }

    // NNLO
    if (PerturbativeOrder > 1)
      {
        Cfv[2] = cp2 * ( FObjQ.C2.at(k) + ( tR * b0 ) * FObjQ.C1.at(k) );
        DistFv[2] = Set<Distribution> {FObjQ.ConvBasis.at(k), (cp2 * ( ( - tF ) * P1F + ( pow(tF, 2) / 2 ) * P0P0F + ( - tF * tR * b0 + pow(tF, 2) * b0 / 2 ) * P0F )).GetObjects()};
      }

    // NNNLO
    if (PerturbativeOrder > 2)
      {
        Cfv[3] = cp3 * ( FObjQ.C3.at(k) + ( 2 * tR * b0 ) * FObjQ.C2.at(k) + ( tR * ( b1 + pow(b0, 2) * tR ) ) * FObjQ.C1.at(k) );
        DistFv[3] = Set<Distribution> {FObjQ.ConvBasis.at(k), (cp3 * ( ( pow(tF, 2) * b1 / 2 - tF * tR * b1 - pow(tF, 3) * pow(b0, 2) / 3 + pow(tF, 2) * tR * pow(b0, 2) - tF * pow(tR, 2) * pow(b0, 2) ) * P0F
                                                                       + ( pow(tF, 2) * b0 - 2 * tF * tR * b0 ) * P1F
                                                                       + ( - tF ) * P2F
                                                                       + ( - pow(tF, 3) * b0 / 2 + pow(tF, 2) * tR * b0 ) * P0P0F
                                                                       + ( - pow(tF, 3) / 6 ) * P0P0P0F
                                                                       + pow(tF, 2) * P0P1F )).GetObjects()
                                      };
      }

    // Convolute coefficient function with set of distributions
    Set<Distribution> SF = Cfv[0] * DistFv[0];
    for (int i = 0; i <= PerturbativeOrder; i++)
      for (int j = 0; j <= PerturbativeOrder - i; j++)
        if (i != 0 || j != 0)
          SF += Cfv[i] * DistFv[j];

    // Combine set of distributions and return
    return SF.Combine();
  }

  //_____________________________________________________________________________
  std::map<int, Distribution> BuildStructureFunctions(StructureFunctionObjects    const& FObjQ,
                                                      std::map<int, Distribution> const& InDistFuncQ,
                                                      int                         const& PerturbativeOrder,
                                                      double                      const& AlphasQ,
                                                      double                      const& xiR,
                                                      double                      const& xiF)
  {
    // Cycle over the key of the convolution basis map.
    std::map<int, Distribution> F;
    for (auto it = FObjQ.ConvBasis.begin(); it != FObjQ.ConvBasis.end(); ++it)
      // Push "Distribution".
      F.insert({it->first, BuildStructureFunctions(FObjQ, InDistFuncQ, PerturbativeOrder, AlphasQ, it->first, xiR, xiF)});

    return F;
  }
}
