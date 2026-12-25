//
// APFEL++ 2017
//
// Author: Valerio Bertone: valerio.bertone@cern.ch
//

#pragma once

#include "apfel/grid.h"
#include "apfel/dglap.h"
#include "apfel/observable.h"
#include "apfel/disbasis.h"
#include "apfel/dglapbuilder.h"

namespace apfel
{
  /**
   * @brief Structure that contains all the precomputed quantities
   * needed to compute the DIS structure functions, i.e. the
   * perturbative coefficients of the coefficient functions for
   * F<SUB>2</SUB>, F<SUB>L</SUB>, and xF<SUB>3</SUB>.
   */
  struct StructureFunctionObjects
  {
    int                           nf;
    DglapObjects                  P;
    std::vector<int>              skip;
    std::map<int, ConvolutionMap> ConvBasis;
    std::map<int, Set<Operator>>  C0;
    std::map<int, Set<Operator>>  C1;
    std::map<int, Set<Operator>>  C2;
    std::map<int, Set<Operator>>  C3;
  };

  /**
   * @name DIS structure function object initializers
   * Collection of functions that initialise StructureFunctionObjects
   * structure for the different kinds of structure functions
   * available.
   */
  ///@{
  /**
   * @brief The InitializeF2NCObjectsZM precomputes the perturbative
   * coefficients of coefficient functions for NC F2 in the ZM scheme
   * and store them in the 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Thresholds: the heavy quark thresholds
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2NCObjectsZM(Grid                const& g,
                                                                                                             std::vector<double> const& Thresholds,
                                                                                                             double              const& IntEps = 1e-5);

  /**
   * @brief The InitializeFLNCObjectsZM precomputes the perturbative
   * coefficients of coefficient functions for NC FL in the ZM scheme
   * and store them in the 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Thresholds: the heavy quark thresholds
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLNCObjectsZM(Grid                const& g,
                                                                                                             std::vector<double> const& Thresholds,
                                                                                                             double              const& IntEps = 1e-5);

  /**
   * @brief The InitializeF3NCObjectsZM precomputes the perturbative
   * coefficients of coefficient functions for NC xF3 in the ZM scheme
   * and store them in the 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Thresholds: the heavy quark thresholds
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF3NCObjectsZM(Grid                const& g,
                                                                                                             std::vector<double> const& Thresholds,
                                                                                                             double              const& IntEps = 1e-5);

  /**
   * @brief The Initializeg4NCObjectsZM precomputes the perturbative
   * coefficients of coefficient functions for NC g4 in the ZM scheme
   * and store them in the 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Thresholds: the heavy quark thresholds
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> Initializeg4NCObjectsZM(Grid                const& g,
                                                                                                             std::vector<double> const& Thresholds,
                                                                                                             double              const& IntEps = 1e-5);

  /**
   * @brief The InitializegLNCObjectsZM precomputes the perturbative
   * coefficients of coefficient functions for NC gL in the ZM scheme
   * and store them in the 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Thresholds: the heavy quark thresholds
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializegLNCObjectsZM(Grid                const& g,
                                                                                                             std::vector<double> const& Thresholds,
                                                                                                             double              const& IntEps = 1e-5);

  /**
   * @brief The Initializeg1NCObjectsZM precomputes the perturbative
   * coefficients of coefficient functions for NC xg1 in the ZM scheme
   * and store them in the 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Thresholds: the heavy quark thresholds
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> Initializeg1NCObjectsZM(Grid                const& g,
                                                                                                             std::vector<double> const& Thresholds,
                                                                                                             double              const& IntEps = 1e-5);

  /**
   * @brief The InitializeF2CCPlusObjectsZM precomputes the perturbative
   * coefficients of coefficient functions for combination ( F2(nu) +
   * F2(nubar) ) / 2 in the ZM scheme and store them in the
   * 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Thresholds: the heavy quark thresholds
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2CCPlusObjectsZM(Grid                const& g,
                                                                                                                 std::vector<double> const& Thresholds,
                                                                                                                 double              const& IntEps = 1e-5);

  /**
   * @brief The InitializeF2CCMinusObjectsZM precomputes the perturbative
   * coefficients of coefficient functions for combination ( F2(nu) -
   * F2(nubar) ) / 2 in the ZM scheme and store them in the
   * 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Thresholds: the heavy quark thresholds
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2CCMinusObjectsZM(Grid                const& g,
                                                                                                                  std::vector<double> const& Thresholds,
                                                                                                                  double              const& IntEps = 1e-5);

  /**
   * @brief The InitializeFLCCPlusObjectsZM precomputes the perturbative
   * coefficients of coefficient functions for combination ( FL(nu) +
   * FL(nubar) ) / 2 in the ZM scheme and store them in the
   * 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Thresholds: the heavy quark thresholds
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLCCPlusObjectsZM(Grid                const& g,
                                                                                                                 std::vector<double> const& Thresholds,
                                                                                                                 double              const& IntEps = 1e-5);

  /**
   * @brief The InitializeFLCCMinusObjectsZM precomputes the perturbative
   * coefficients of coefficient functions for combination ( FL(nu) -
   * FL(nubar) ) / 2 in the ZM scheme and store them in the
   * 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Thresholds: the heavy quark thresholds
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLCCMinusObjectsZM(Grid                const& g,
                                                                                                                  std::vector<double> const& Thresholds,
                                                                                                                  double              const& IntEps = 1e-5);

  /**
   * @brief The InitializeF3CCPlusObjectsZM precomputes the perturbative
   * coefficients of coefficient functions for combination ( F3(nu) +
   * F3(nubar) ) / 2 in the ZM scheme and store them in the
   * 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Thresholds: the heavy quark thresholds
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF3CCPlusObjectsZM(Grid                const& g,
                                                                                                                 std::vector<double> const& Thresholds,
                                                                                                                 double              const& IntEps = 1e-5);

  /**
   * @brief The InitializeF3CCMinusObjectsZM precomputes the perturbative
   * coefficients of coefficient functions for combination ( F3(nu) -
   * F3(nubar) ) / 2 in the ZM scheme and store them in the
   * 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Thresholds: the heavy quark thresholds
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF3CCMinusObjectsZM(Grid                const& g,
                                                                                                                  std::vector<double> const& Thresholds,
                                                                                                                  double              const& IntEps = 1e-5);

  /**
   * @brief The InitializeF2CCPlusObjectsMassive precomputes the
   * perturbative coefficients of coefficient functions for combination
   * ( F2(nu) + F2(nubar) ) / 2 in the massive scheme and store them in
   * the 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Masses: the heavy quark masses
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @param nxi: the number of nodes of the grid in &xi; = Q<SUP>2</SUP>/M<SUP>2</SUP> (default: 150)
   * @param ximin: the lower bound of the grid in &xi; (default: 0.05)
   * @param ximax: the upper bound of the grid in &xi; (default: 10000)
   * @param intdeg: the interpolation degree on the grid in &xi; (default: 3)
   * @param lambda: the value of the parameter in the function ln(ln(&xi;/&Lambda;<SUP>2</SUP>)) used for the tabulation (default: 0.0005)
   * @return A StructureFunctionObjects-valued function
   * @note This function and the analogous ones for the other
   * combinations of CC structure functions are accurate up to
   * O(&alpha;<SUB>s</SUB><SUP>2</SUP>)
   * (https://arxiv.org/pdf/2606.21702.pdf). At
   * O(&alpha;<SUB>s</SUB><SUP>3</SUP>), only the zero-mass coefficient
   * functions for the light components are included.
   * @note The components for which both quarks coupling to the W are
   * massive are not available and set to zero. Moreover, corrections
   * to the production of a heavy quark due to a second heavy flavour
   * are not included.
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2CCPlusObjectsMassive(Grid                const& g,
                                                                                                                      std::vector<double> const& Masses,
                                                                                                                      double              const& IntEps = 1e-5,
                                                                                                                      int                 const& nxi    = 150,
                                                                                                                      double              const& ximin  = 0.05,
                                                                                                                      double              const& ximax  = 10000,
                                                                                                                      int                 const& intdeg = 3,
                                                                                                                      double              const& lambda = 0.0005);

  /**
   * @brief The InitializeF2CCMinusObjectsMassive precomputes the
   * perturbative coefficients of coefficient functions for combination
   * ( F2(nu) - F2(nubar) ) / 2 in the massive scheme and store them in
   * the 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Masses: the heavy quark masses
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @param nxi: the number of nodes of the grid in &xi; = Q<SUP>2</SUP>/M<SUP>2</SUP> (default: 150)
   * @param ximin: the lower bound of the grid in &xi; (default: 0.05)
   * @param ximax: the upper bound of the grid in &xi; (default: 10000)
   * @param intdeg: the interpolation degree on the grid in &xi; (default: 3)
   * @param lambda: the value of the parameter in the function ln(ln(&xi;/&Lambda;<SUP>2</SUP>)) used for the tabulation (default: 0.0005)
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2CCMinusObjectsMassive(Grid                const& g,
                                                                                                                       std::vector<double> const& Masses,
                                                                                                                       double              const& IntEps = 1e-5,
                                                                                                                       int                 const& nxi    = 150,
                                                                                                                       double              const& ximin  = 0.05,
                                                                                                                       double              const& ximax  = 10000,
                                                                                                                       int                 const& intdeg = 3,
                                                                                                                       double              const& lambda = 0.0005);

  /**
   * @brief The InitializeFLCCPlusObjectsMassive precomputes the
   * perturbative coefficients of coefficient functions for combination
   * ( FL(nu) + FL(nubar) ) / 2 in the massive scheme and store them in
   * the 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Masses: the heavy quark masses
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @param nxi: the number of nodes of the grid in &xi; = Q<SUP>2</SUP>/M<SUP>2</SUP> (default: 150)
   * @param ximin: the lower bound of the grid in &xi; (default: 0.05)
   * @param ximax: the upper bound of the grid in &xi; (default: 10000)
   * @param intdeg: the interpolation degree on the grid in &xi; (default: 3)
   * @param lambda: the value of the parameter in the function ln(ln(&xi;/&Lambda;<SUP>2</SUP>)) used for the tabulation (default: 0.0005)
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLCCPlusObjectsMassive(Grid                const& g,
                                                                                                                      std::vector<double> const& Masses,
                                                                                                                      double              const& IntEps = 1e-5,
                                                                                                                      int                 const& nxi    = 150,
                                                                                                                      double              const& ximin  = 0.05,
                                                                                                                      double              const& ximax  = 10000,
                                                                                                                      int                 const& intdeg = 3,
                                                                                                                      double              const& lambda = 0.0005);

  /**
   * @brief The InitializeFLCCMinusObjectsMassive precomputes the
   * perturbative coefficients of coefficient functions for combination
   * ( FL(nu) - FL(nubar) ) / 2 in the massive scheme and store them in
   * the 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Masses: the heavy quark masses
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @param nxi: the number of nodes of the grid in &xi; = Q<SUP>2</SUP>/M<SUP>2</SUP> (default: 150)
   * @param ximin: the lower bound of the grid in &xi; (default: 0.05)
   * @param ximax: the upper bound of the grid in &xi; (default: 10000)
   * @param intdeg: the interpolation degree on the grid in &xi; (default: 3)
   * @param lambda: the value of the parameter in the function ln(ln(&xi;/&Lambda;<SUP>2</SUP>)) used for the tabulation (default: 0.0005)
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLCCMinusObjectsMassive(Grid                const& g,
                                                                                                                       std::vector<double> const& Masses,
                                                                                                                       double              const& IntEps = 1e-5,
                                                                                                                       int                 const& nxi    = 150,
                                                                                                                       double              const& ximin  = 0.05,
                                                                                                                       double              const& ximax  = 10000,
                                                                                                                       int                 const& intdeg = 3,
                                                                                                                       double              const& lambda = 0.0005);

  /**
   * @brief The InitializeF3CCPlusObjectsMassive precomputes the
   * perturbative coefficients of coefficient functions for combination
   * ( F3(nu) + F3(nubar) ) / 2 in the massive scheme and store them in
   * the 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Masses: the heavy quark masses
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @param nxi: the number of nodes of the grid in &xi; = Q<SUP>2</SUP>/M<SUP>2</SUP> (default: 150)
   * @param ximin: the lower bound of the grid in &xi; (default: 0.05)
   * @param ximax: the upper bound of the grid in &xi; (default: 10000)
   * @param intdeg: the interpolation degree on the grid in &xi; (default: 3)
   * @param lambda: the value of the parameter in the function ln(ln(&xi;/&Lambda;<SUP>2</SUP>)) used for the tabulation (default: 0.0005)
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF3CCPlusObjectsMassive(Grid                const& g,
                                                                                                                      std::vector<double> const& Masses,
                                                                                                                      double              const& IntEps = 1e-5,
                                                                                                                      int                 const& nxi    = 150,
                                                                                                                      double              const& ximin  = 0.05,
                                                                                                                      double              const& ximax  = 10000,
                                                                                                                      int                 const& intdeg = 3,
                                                                                                                      double              const& lambda = 0.0005);

  /**
   * @brief The InitializeF3CCMinusObjectsMassive precomputes the
   * perturbative coefficients of coefficient functions for combination
   * ( F3(nu) - F3(nubar) ) / 2 in the massive scheme and store them in
   * the 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Masses: the heavy quark masses
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @param nxi: the number of nodes of the grid in &xi; = Q<SUP>2</SUP>/M<SUP>2</SUP> (default: 150)
   * @param ximin: the lower bound of the grid in &xi; (default: 0.05)
   * @param ximax: the upper bound of the grid in &xi; (default: 10000)
   * @param intdeg: the interpolation degree on the grid in &xi; (default: 3)
   * @param lambda: the value of the parameter in the function ln(ln(&xi;/&Lambda;<SUP>2</SUP>)) used for the tabulation (default: 0.0005)
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF3CCMinusObjectsMassive(Grid                const& g,
                                                                                                                       std::vector<double> const& Masses,
                                                                                                                       double              const& IntEps = 1e-5,
                                                                                                                       int                 const& nxi    = 150,
                                                                                                                       double              const& ximin  = 0.05,
                                                                                                                       double              const& ximax  = 10000,
                                                                                                                       int                 const& intdeg = 3,
                                                                                                                       double              const& lambda = 0.0005);

  /**
   * @brief The InitializeF2NCObjectsMassive precomputes the
   * perturbative coefficients of coefficient functions for NC F2 in
   * the massive scheme and store them in the
   * 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Masses: the heavy quark masses
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @param nxi: the number of nodes of the grid in &xi; = Q<SUP>2</SUP>/M<SUP>2</SUP> (default: 150)
   * @param ximin: the lower bound of the grid in &xi; (default: 0.05)
   * @param ximax: the upper bound of the grid in &xi; (default: 10000)
   * @param intdeg: the interpolation degree on the grid in &xi; (default: 3)
   * @param lambda: the value of the parameter in the function ln(ln(&xi;/&Lambda;<SUP>2</SUP>)) used for the tabulation (default: 0.0005)
   * @param IModThr: parameter of the threshold part of the approximated N3LO coefficient functions (default: zero)
   * @param IModAsy: parameter of the asymptotic part of the approximated N3LO coefficient functions (default: zero)
   * @param DampPow: power of the damping factor of the approximated N3LO coefficient functions (default: one)
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2NCObjectsMassive(Grid                const& g,
                                                                                                                  std::vector<double> const& Masses,
                                                                                                                  double              const& IntEps = 1e-5,
                                                                                                                  int                 const& nxi    = 150,
                                                                                                                  double              const& ximin  = 0.05,
                                                                                                                  double              const& ximax  = 10000,
                                                                                                                  int                 const& intdeg = 3,
                                                                                                                  double              const& lambda = 0.0005,
                                                                                                                  double              const& IModThr = 0,
                                                                                                                  double              const& IModAsy = 0,
                                                                                                                  double              const& DampPow = 1);

  /**
   * @brief The InitializeFLNCObjectsMassive precomputes the
   * perturbative coefficients of coefficient functions for NC FL in
   * the massive scheme and store them in the
   * 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Masses: the heavy quark masses
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @param nxi: the number of nodes of the grid in &xi; = Q<SUP>2</SUP>/M<SUP>2</SUP> (default: 150)
   * @param ximin: the lower bound of the grid in &xi; (default: 0.05)
   * @param ximax: the upper bound of the grid in &xi; (default: 10000)
   * @param intdeg: the interpolation degree on the grid in &xi; (default: 3)
   * @param lambda: the value of the parameter in the function ln(ln(&xi;/&Lambda;<SUP>2</SUP>)) used for the tabulation (default: 0.0005)
   * @param IModThr: parameter of the threshold part of the approximated N3LO coefficient functions (default: zero)
   * @param IModAsy: parameter of the asymptotic part of the approximated N3LO coefficient functions (default: zero)
   * @param DampPow: power of the damping factor of the approximated N3LO coefficient functions (default: one)
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLNCObjectsMassive(Grid                const& g,
                                                                                                                  std::vector<double> const& Masses,
                                                                                                                  double              const& IntEps  = 1e-5,
                                                                                                                  int                 const& nxi     = 150,
                                                                                                                  double              const& ximin   = 0.05,
                                                                                                                  double              const& ximax   = 10000,
                                                                                                                  int                 const& intdeg  = 3,
                                                                                                                  double              const& lambda  = 0.0005,
                                                                                                                  double              const& IModThr = 0,
                                                                                                                  double              const& IModAsy = 0,
                                                                                                                  double              const& DampPow = 1);

  /**
   * @brief The InitializeF2NCObjectsMassiveZero precomputes the
   * perturbative coefficients of coefficient functions for NC F2 in
   * the massless limit of the massive scheme and store them in the
   * 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Masses: the heavy quark masses
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @param nxi: the number of nodes of the grid in &xi; = Q<SUP>2</SUP>/M<SUP>2</SUP> (default: 150)
   * @param ximin: the lower bound of the grid in &xi; (default: 0.05)
   * @param ximax: the upper bound of the grid in &xi; (default: 10000)
   * @param intdeg: the interpolation degree on the grid in &xi; (default: 3)
   * @param lambda: the value of the parameter in the function ln(ln(&xi;/&Lambda;<SUP>2</SUP>)) used for the tabulation (default: 0.0005)
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2NCObjectsMassiveZero(Grid                const& g,
                                                                                                                      std::vector<double> const& Masses,
                                                                                                                      double              const& IntEps = 1e-5,
                                                                                                                      int                 const& nxi    = 150,
                                                                                                                      double              const& ximin  = 0.05,
                                                                                                                      double              const& ximax  = 10000,
                                                                                                                      int                 const& intdeg = 3,
                                                                                                                      double              const& lambda = 0.0005);

  /**
   * @brief The InitializeFLNCObjectsMassiveZero precomputes the
   * perturbative coefficients of coefficient functions for NC FL in
   * the massless limit of the massive scheme and store them in the
   * 'StructureFunctionObjects' structure.
   * @param g: the x-space grid
   * @param Masses: the heavy quark masses
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @param nxi: the number of nodes of the grid in &xi; = Q<SUP>2</SUP>/M<SUP>2</SUP> (default: 150)
   * @param ximin: the lower bound of the grid in &xi; (default: 0.05)
   * @param ximax: the upper bound of the grid in &xi; (default: 10000)
   * @param intdeg: the interpolation degree on the grid in &xi; (default: 3)
   * @param lambda: the value of the parameter in the function ln(ln(&xi;/&Lambda;<SUP>2</SUP>)) used for the tabulation (default: 0.0005)
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLNCObjectsMassiveZero(Grid                const& g,
                                                                                                                      std::vector<double> const& Masses,
                                                                                                                      double              const& IntEps = 1e-5,
                                                                                                                      int                 const& nxi    = 150,
                                                                                                                      double              const& ximin  = 0.05,
                                                                                                                      double              const& ximax  = 10000,
                                                                                                                      int                 const& intdeg = 3,
                                                                                                                      double              const& lambda = 0.0005);

  /**
   * @brief The InitializeF2NCObjectsFONLL precomputes the
   * perturbative coefficients of coefficient functions for NC F2 in
   * the FONLL scheme up to NNNLO and store them in the
   * 'StructureFunctionObjects' structure. The heavy-quark masses are
   * retained both below and above the respective thresholds, and
   * heavy-quark-initiated contributions are included. Below threshold,
   * the latter only multiply the intrinsic component of the heavy quark
   * and are included up to NLO. See Sect. 4 of
   * docs/latex/pdf/StructureFunctions.pdf.
   * @param g: the x-space grid
   * @param Masses: the heavy quark masses
   * @param Thresholds: the scales at which the heavy quarks become active
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @param nxi: the number of nodes of the grid in &xi; = Q<SUP>2</SUP>/M<SUP>2</SUP> (default: 150)
   * @param ximin: the lower bound of the grid in &xi; (default: 0.05)
   * @param ximax: the upper bound of the grid in &xi; (default: 10000)
   * @param intdeg: the interpolation degree on the grid in &xi; (default: 3)
   * @param lambda: the value of the parameter in the function ln(ln(&xi;/&Lambda;<SUP>2</SUP>)) used for the tabulation (default: 0.0005)
   * @param IModThr: parameter of the threshold part of the approximated N3LO coefficient functions (default: zero)
   * @param IModAsy: parameter of the asymptotic part of the approximated N3LO coefficient functions (default: zero)
   * @param DampPow: power of the damping factor of the approximated N3LO coefficient functions (default: one)
   * @param xiZMmin: the value of &xi; above which the NNNLO corrections of the active heavy quarks start moving to their massless limit (default: 100)
   * @param xiZMmax: the value of &xi; above which these corrections are massless (default: 1000)
   * @return A StructureFunctionObjects-valued function
   * @note PDFs and strong coupling are to be evolved using the same
   * masses and thresholds. If the factorisation scale is varied, the
   * thresholds passed here have to be divided by xiF, so that
   * coefficient functions and PDFs always have the same number of
   * active flavours. Contrary to the massive scheme, the heavy
   * components are functions of x, i.e. no rescaling is
   * needed. Outside the grid in &xi;, active quarks are treated as
   * massless while the contribution of the inactive ones is set to
   * zero. At NNNLO, the light components are massless, while each heavy
   * component is computed treating the other active quarks as massless
   * and using the approximated massive coefficient functions. Since
   * these approach their massless limit slowly, for active quarks they
   * are smoothly replaced by the massless ones between xiZMmin and
   * xiZMmax. To disable the replacement, set both parameters to a value
   * larger than ximax. PDFs have to be evolved at NNNLO accordingly.
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2NCObjectsFONLL(Grid                const& g,
                                                                                                                std::vector<double> const& Masses,
                                                                                                                std::vector<double> const& Thresholds,
                                                                                                                double              const& IntEps = 1e-5,
                                                                                                                int                 const& nxi    = 150,
                                                                                                                double              const& ximin  = 0.05,
                                                                                                                double              const& ximax  = 10000,
                                                                                                                int                 const& intdeg = 3,
                                                                                                                double              const& lambda = 0.0005,
                                                                                                                double              const& IModThr = 0,
                                                                                                                double              const& IModAsy = 0,
                                                                                                                double              const& DampPow = 1,
                                                                                                                double              const& xiZMmin = 100,
                                                                                                                double              const& xiZMmax = 1000);

  /**
   * @brief The InitializeFLNCObjectsFONLL precomputes the
   * perturbative coefficients of coefficient functions for NC FL in
   * the FONLL scheme up to NNNLO and store them in the
   * 'StructureFunctionObjects' structure. The heavy-quark masses are
   * retained both below and above the respective thresholds, and
   * heavy-quark-initiated contributions are included. Below threshold,
   * the latter only multiply the intrinsic component of the heavy quark
   * and are included up to NLO. See Sect. 4 of
   * docs/latex/pdf/StructureFunctions.pdf.
   * @param g: the x-space grid
   * @param Masses: the heavy quark masses
   * @param Thresholds: the scales at which the heavy quarks become active
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @param nxi: the number of nodes of the grid in &xi; = Q<SUP>2</SUP>/M<SUP>2</SUP> (default: 150)
   * @param ximin: the lower bound of the grid in &xi; (default: 0.05)
   * @param ximax: the upper bound of the grid in &xi; (default: 10000)
   * @param intdeg: the interpolation degree on the grid in &xi; (default: 3)
   * @param lambda: the value of the parameter in the function ln(ln(&xi;/&Lambda;<SUP>2</SUP>)) used for the tabulation (default: 0.0005)
   * @param IModThr: parameter of the threshold part of the approximated N3LO coefficient functions (default: zero)
   * @param IModAsy: parameter of the asymptotic part of the approximated N3LO coefficient functions (default: zero)
   * @param DampPow: power of the damping factor of the approximated N3LO coefficient functions (default: one)
   * @param xiZMmin: the value of &xi; above which the NNNLO corrections of the active heavy quarks start moving to their massless limit (default: 1000)
   * @param xiZMmax: the value of &xi; above which these corrections are massless (default: 10000)
   * @return A StructureFunctionObjects-valued function
   * @note PDFs and strong coupling are to be evolved using the same
   * masses and thresholds. If the factorisation scale is varied, the
   * thresholds passed here have to be divided by xiF, so that
   * coefficient functions and PDFs always have the same number of
   * active flavours. Contrary to the massive scheme, the heavy
   * components are functions of x, i.e. no rescaling is
   * needed. Outside the grid in &xi;, active quarks are treated as
   * massless while the contribution of the inactive ones is set to
   * zero. At NNNLO, the light components are massless, while each heavy
   * component is computed treating the other active quarks as massless
   * and using the approximated massive coefficient functions. Since
   * these approach their massless limit slowly, for active quarks they
   * are smoothly replaced by the massless ones between xiZMmin and
   * xiZMmax. To disable the replacement, set both parameters to a value
   * larger than ximax. PDFs have to be evolved at NNNLO accordingly.
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLNCObjectsFONLL(Grid                const& g,
                                                                                                                std::vector<double> const& Masses,
                                                                                                                std::vector<double> const& Thresholds,
                                                                                                                double              const& IntEps = 1e-5,
                                                                                                                int                 const& nxi    = 150,
                                                                                                                double              const& ximin  = 0.05,
                                                                                                                double              const& ximax  = 10000,
                                                                                                                int                 const& intdeg = 3,
                                                                                                                double              const& lambda = 0.0005,
                                                                                                                double              const& IModThr = 0,
                                                                                                                double              const& IModAsy = 0,
                                                                                                                double              const& DampPow = 1,
                                                                                                                double              const& xiZMmin = 1000,
                                                                                                                double              const& xiZMmax = 10000);
  ///@}

  /**
   * @name SIA structure function object initializers
   * Collection of functions that initialise StructureFunctionObjects
   * structure for the different kinds of structure functions
   * available.
   * @note For now only Zero-Mass structure functions up to
   * O(&alpha;<SUB>s</SUB>) are implemented.
   */
  ///@{
  /**
   * @brief The InitializeF2NCObjectsZMT precomputes the perturbative
   * coefficients of coefficient functions for NC F2 for SIA in the ZM
   * scheme and store them in the 'StructureFunctionObjects'
   * structure.
   * @param g: the x-space grid
   * @param Thresholds: the heavy quark thresholds
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF2NCObjectsZMT(Grid                const& g,
                                                                                                              std::vector<double> const& Thresholds,
                                                                                                              double              const& IntEps = 1e-5);

  /**
   * @brief The InitializeFLNCObjectsZMT precomputes the perturbative
   * coefficients of coefficient functions for NC FL for SIA in the ZM
   * scheme and store them in the 'StructureFunctionObjects'
   * structure.
   * @param g: the x-space grid
   * @param Thresholds: the heavy quark thresholds
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeFLNCObjectsZMT(Grid                const& g,
                                                                                                              std::vector<double> const& Thresholds,
                                                                                                              double              const& IntEps = 1e-5);

  /**
   * @brief The InitializeF3NCObjectsZMT precomputes the perturbative
   * coefficients of coefficient functions for NC xF3 for SIA in the
   * ZM scheme and store them in the 'StructureFunctionObjects'
   * structure.
   * @param g: the x-space grid
   * @param Thresholds: the heavy quark thresholds
   * @param IntEps: the integration accuracy (default: 10<SUP>-5</SUP>})
   * @return A StructureFunctionObjects-valued function
   */
  std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> InitializeF3NCObjectsZMT(Grid                const& g,
                                                                                                              std::vector<double> const& Thresholds,
                                                                                                              double              const& IntEps = 1e-5);
  ///@}

  /**
   * @brief The EnforceThresholdContinuity function corrects the
   * coefficient functions of the NC structure functions in the FONLL
   * scheme and the matching of the PDFs in such a way that the
   * structure functions are continuous at the heavy-quark thresholds,
   * also in the presence of intrinsic heavy quarks. The correction to
   * the coefficient functions only affects scales above the respective
   * threshold, &mu;<SUB>h</SUB>, and is suppressed by
   * &mu;<SUB>h</SUB><SUP>2</SUP>/Q<SUP>2</SUP>. The heavy-initiated
   * elements of the matching matrix are resummed so that it can be
   * inverted, and its exact inverse is used in the downward
   * matching. See Sect. 4.3 of docs/latex/pdf/StructureFunctions.pdf.
   * @param FObj: the StructureFunctionObjects-valued function returned by InitializeF2NCObjectsFONLL or InitializeFLNCObjectsFONLL
   * @param DglapObj: the evolution objects in QCD, unpolarised, space-like, and in the evolution basis
   * @param PerturbativeOrder: the perturbative order
   * @param Alphas: the strong coupling function used to evolve the PDFs
   * @param xiR: the renormalisation scale-variation factor (default: 1)
   * @param xiF: the factorisation scale-variation factor (default: 1)
   * @param AlphasSF: the strong coupling function used in BuildStructureFunctions (default: Alphas)
   * @return The pair of the corrected StructureFunctionObjects-valued function and of the evolution objects with the modified matching
   * @note Without intrinsic heavy quarks, the upward evolution of the
   * PDFs is not affected. In all other cases, the PDFs have to be
   * evolved using the evolution objects returned by this function,
   * that do not depend on FObj nor on the scale-variation factors.
   * @note In the returned evolution objects, MatchingConditions encodes
   * the full matching matrix and its inverse, rather than their
   * perturbative coefficients. They cannot be passed to this function
   * again.
   * @note The correction depends on the perturbative order, on the
   * strong coupling, and on the scale-variation factors. Therefore, the
   * same ones have to be used in the evolution of the PDFs and in
   * BuildStructureFunctions. If xiF is different from one, FObj has to
   * be initialised with the thresholds of the evolution divided by
   * xiF. If xiR is different from xiF, AlphasSF has to be the same
   * coupling as Alphas but with thresholds multiplied by xiR / xiF, so
   * that its number of active flavours changes along with that of PDFs
   * and coefficient functions. Its reference value has to be given at a
   * scale at which the two couplings have the same number of active
   * flavours. If AlphasSF is not given, the discontinuity of the strong
   * coupling at &mu;<SUB>R</SUB> = &mu;<SUB>h</SUB> remains.
   */
  std::pair<std::function<StructureFunctionObjects(double const&, std::vector<double> const&)>, std::map<int, DglapObjects>> EnforceThresholdContinuity(std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> const& FObj,
                                                                                                                                                        std::map<int, DglapObjects>                                                        const& DglapObj,
                                                                                                                                                        int                                                                                const& PerturbativeOrder,
                                                                                                                                                        std::function<double(double const&)>                                               const& Alphas,
                                                                                                                                                        double                                                                             const& xiR = 1,
                                                                                                                                                        double                                                                             const& xiF = 1,
                                                                                                                                                        std::function<double(double const&)>                                               const& AlphasSF = nullptr);

  /**
   * @name Structure function builders
   * Collection of functions that build a map of Observable objects
   * corresponding to the different component of the structure
   * functions.
   */
  ///@{
  /**
   * @brief The BuildStructureFunctions function constructs a map of
   * "Observable" objects.
   * @param FObj: the StructureFunctionObjects-valued for the structure function objects
   * @param InDistFunc: the distribution to be convoluted with as a map<int,double>-valued function of x and Q
   * @param PerturbativeOrder: the perturbative order
   * @param Alphas: the strong coupling function
   * @param Couplings: the vector-valued function of (non-QCD) couplings
   * @param xiR: the renormalisation scale-variation factor (default: 1)
   * @param xiF: the factorisation scale-variation factor (default: 1)
   * @return A map of "Observable" objects, one for number of active flavours
   */
  std::map<int, Observable<>> BuildStructureFunctions(std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> const& FObj,
                                                      std::function<std::map<int, double>(double const&, double const&)>                 const& InDistFunc,
                                                      int                                                                                const& PerturbativeOrder,
                                                      std::function<double(double const&)>                                               const& Alphas,
                                                      std::function<std::vector<double>(double const&)>                                  const& Couplings,
                                                      double                                                                             const& xiR = 1,
                                                      double                                                                             const& xiF = 1);

  /**
   * @brief The BuildStructureFunctions function constructs a map of
   * "Observable" objects.
   * @param FObj: the StructureFunctionObjects-valued for the structure function objects
   * @param InDistFunc: the distribution to be convoluted with as a double-valued function of i, x, and Q
   * @param PerturbativeOrder: the perturbative order
   * @param Alphas: the strong coupling function
   * @param Couplings: the vector-valued function of (non-QCD) couplings
   * @param xiR: the renormalisation scale-variation factor (default: 1)
   * @param xiF: the factorisation scale-variation factor (default: 1)
   * @return A map of "Observable" objects, one for number of active flavours
   */
  std::map<int, Observable<>> BuildStructureFunctions(std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> const& FObj,
                                                      std::function<double(int const&, double const&, double const&)>                    const& InDistFunc,
                                                      int                                                                                const& PerturbativeOrder,
                                                      std::function<double(double const&)>                                               const& Alphas,
                                                      std::function<std::vector<double>(double const&)>                                  const& Couplings,
                                                      double                                                                             const& xiR = 1,
                                                      double                                                                             const& xiF = 1);

  /**
   * @brief The BuildStructureFunctions function constructs a map of
   * "Observable" objects.
   * @param FObj: the StructureFunctionObjects-valued for the
   * structure function objects. In this function, the
   * StructureFunctionObjects do not longer admit a truncated
   * perturbative expasion (as for example in resummation). The
   * relevant objects are to be stored in the C0 element of the
   * structure.
   * @param InDistFunc: the distribution to be convoluted with as a map<int,double>-valued function of x and Q
   * @param Couplings: the vector-valued function of (non-QCD) couplings
   * @return A map of "Observable" objects, one for number of active flavours
   */
  std::map<int, Observable<>> BuildStructureFunctions(std::function<StructureFunctionObjects(double const&, std::vector<double> const&)> const& FObj,
                                                      std::function<std::map<int, double>(double const&, double const&)>                 const& InDistFunc,
                                                      std::function<std::vector<double>(double const&)>                                  const& Couplings);

  /**
   * @brief The BuildStructureFunctions function constructs an
   * "Observable" object.
   * @param FObjQ: the StructureFunctionObjects at the scale Q
   * @param InDistFuncQ: the distribution to be convoluted with at the scale Q as a map<int,Distribution>
   * @param PerturbativeOrder: the perturbative order
   * @param AlphasQ: the strong coupling at the scale Q
   * @param k: the observable index
   * @param xiR: the renormalisation scale-variation factor (default: 1)
   * @param xiF: the factorisation scale-variation factor (default: 1)
   * @return A "Distribution" object
   */
  Distribution BuildStructureFunctions(StructureFunctionObjects    const& FObjQ,
                                       std::map<int, Distribution> const& InDistFuncQ,
                                       int                         const& PerturbativeOrder,
                                       double                      const& AlphasQ,
                                       int                         const& k,
                                       double                      const& xiR = 1,
                                       double                      const& xiF = 1);

  /**
   * @brief The BuildStructureFunctions function constructs a map of
   * "Observable" objects.
   * @param FObjQ: the StructureFunctionObjects at the scale Q
   * @param InDistFuncQ: the distribution to be convoluted with at the scale Q as a map<int, Distribution>
   * @param PerturbativeOrder: the perturbative order
   * @param AlphasQ: the strong coupling at the scale Q
   * @param xiR: the renormalisation scale-variation factor (default: 1)
   * @param xiF: the factorisation scale-variation factor (default: 1)
   * @return A map of "Distribution" objects, one for each number of active flavours
   */
  std::map<int, Distribution> BuildStructureFunctions(StructureFunctionObjects    const& FObjQ,
                                                      std::map<int, Distribution> const& InDistFuncQ,
                                                      int                         const& PerturbativeOrder,
                                                      double                      const& AlphasQ,
                                                      double                      const& xiR = 1,
                                                      double                      const& xiF = 1);
  ///@}
}
