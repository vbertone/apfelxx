//
// APFEL++ 2017
//
// Author: Valerio Bertone: valerio.bertone@cern.ch
//

#pragma once

#include "apfel/expression.h"

namespace apfel
{
  /// @cond UNNECESSARY
  /**
   * @name Fortran N<SUP>3</SUP>LO unpolarised space-like matching conditions
   * Wrapper to the fortran implementation of the O(&alpha;<SUB>s</SUB><SUP>2</SUP>)
   * matching conditions contained in 'src/evolution/evolution/matchingconditions_sl_n3lo.f'.
   * The relavent papers are:
   * - J. Ablinger, A. Behring, J. Blümlein, A. De Freitas, A. von Manteuffel, C. Schneider, and K. Schönwald,
   *   "The Variable Flavor Number Scheme at  Next-to-Next-to-Leading Order, DESY 24-037,
   * including results from arXiv:2207.00027, arXiv:2403.00513.
   */
  ///@{
  extern"C"
  {
    double ps_(double *z, double *nf, double *as, double *LL);
    double aps1_(double *z, double *nf, double *as, double *LL);
    double aps2_(double *z, double *nf, double *as, double *LL);
    double qg_(double *z, double *nf, double *as, double *LL);
    double aqg3_(double *z);
    double aqg3nf_(double *z);
    double nsreg_(double *z, double *nf, double *as, double *LL);
    double nsplu_(double *z, double *nf, double *as, double *LL);
    double nsdel_(double *z, double *nf, double *as, double *LL);
    double ansreg_(double *z, double *nf, double *as, double *LL);
    double ansplu1_(double *z, double *nf, double *as, double *LL);
    double ansplu2_(double *z, double *nf, double *as, double *LL);
    double ansdel_(double *z, double *nf, double *as, double *LL);
    double red0_(double *z);
    double red1_(double *z);
    double gq_(double *z, double *nf, double *as, double *LL);
    double agq_(double *z, double *nf, double *as, double *LL);
    double ggreg_(double *z, double *nf, double *as, double *LL);
    double ggplu_(double *z, double *nf, double *as, double *LL);
    double ggdel_(double *z, double *nf, double *as, double *LL);
    double aggreg0_(double *z, double *nf, double *as, double *LL);
    double aggreg1_(double *z, double *nf, double *as, double *LL);
    double aggplu_(double *z, double *nf, double *as, double *LL);
    double aggdel_(double *z, double *nf, double *as, double *LL);
    double qgl_(double *z, double *nf, double *as, double *LL);
    double psl_(double *z, double *nf, double *as, double *LL);
    double oreg_(double *as, double *LL, double *nf, double *z);
    double oplus1_(double *as, double *LL, double *nf, double *z);
    double oplus2_(double *as, double *LL, double *nf, double *z);
    double odel_(double *as, double *LL, double *nf);
  }
  ///@}
  /// \endcond

  /**
   * @defgroup MatchCond Space-like matching conditions
   * @note The expressions are taken from:
   * https://arxiv.org/pdf/hep-ph/9612398.pdf. Note that in these
   * expressions ln(m<SUP>2</SUP>/&mu;<SUP>2</SUP>) appears while we
   * need ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>), so we need to include a
   * minus sign in front of every term linear in this log.
   */
  ///@{
  /**
   * @defgroup NLOMC NLO unpolarised matching conditions
   * @ingroup MatchCond
   */
  ///@{
  /**
   * @brief O(&alpha;<SUB>s</SUB>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (B.2) of
   * https://arxiv.org/pdf/hep-ph/9612398.pdf.
   */
  class AS1Hg_L: public Expression
  {
  public:
    AS1Hg_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (B.6) of
   * https://arxiv.org/pdf/hep-ph/9612398.pdf.
   */
  class AS1ggH_L: public Expression
  {
  public:
    AS1ggH_L();
    double Local(double const&) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) for the HH matching. This is the QCD adaptation of
   * Eq. (4.121) of https://arxiv.org/pdf/1909.03886.pdf.
   */
  class AS1HH_L: public Expression
  {
  public:
    AS1HH_L();
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB>) constant term for the HH
   * matching. This is the QCD adaptation of Eq. (4.121) of
   * https://arxiv.org/pdf/1909.03886.pdf.
   */
  class AS1HH_0: public Expression
  {
  public:
    AS1HH_0();
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) for the gH matching. This is
   * the QCD adaptation of Eq. (4.189) of
   * https://arxiv.org/pdf/1909.03886.pdf.
   */
  class AS1gH_L: public Expression
  {
  public:
    AS1gH_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB>) constant term for the gH
   * matching. This is the QCD adaptation of Eq. (4.189) of
   * https://arxiv.org/pdf/1909.03886.pdf.
   */
  class AS1gH_0: public Expression
  {
  public:
    AS1gH_0();
    double Regular(double const& x) const;
  };
  ///@}

  /**
   * @defgroup NNLOMC NNLO unpolarised matching conditions
   * @ingroup MatchCond
   */
  ///@{
  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of Eq
   * (B.1) of https://arxiv.org/pdf/hep-ph/9612398.pdf.
   */
  class APS2Hq_0: public Expression
  {
  public:
    APS2Hq_0();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (B.1) of
   * https://arxiv.org/pdf/hep-ph/9612398.pdf.
   */
  class APS2Hq_L: public Expression
  {
  public:
    APS2Hq_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (B.1) of
   * https://arxiv.org/pdf/hep-ph/9612398.pdf.
   */
  class APS2Hq_L2: public Expression
  {
  public:
    APS2Hq_L2();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of Eq
   * (B.3) of https://arxiv.org/pdf/hep-ph/9612398.pdf.
   */
  class AS2Hg_0: public Expression
  {
  public:
    AS2Hg_0();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of Eq.
   * (B.3) of https://arxiv.org/pdf/hep-ph/9612398.pdf which includes
   * the correction to account for MSbar masses (see Eq. (2.31) of
   * https://arxiv.org/pdf/1605.01946).
   */
  class AS2Hg_MSbarMass_0: public Expression
  {
  public:
    AS2Hg_MSbarMass_0();
    double Regular(double const& x) const;
  private:
    double  const _h1;
    AS2Hg_0 const _AS2Hg_0;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (B.3) of
   * https://arxiv.org/pdf/hep-ph/9612398.pdf.
   */
  class AS2Hg_L: public Expression
  {
  public:
    AS2Hg_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (B.3) of
   * https://arxiv.org/pdf/hep-ph/9612398.pdf which includes the
   * correction to account for MSbar masses (see Eq. (2.31) of
   * https://arxiv.org/pdf/1605.01946).
   */
  class AS2Hg_MSbarMass_L: public Expression
  {
  public:
    AS2Hg_MSbarMass_L();
    double Regular(double const& x) const;
  private:
    double  const _h1;
    AS2Hg_L const _AS2Hg_L;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (B.3) of
   * https://arxiv.org/pdf/hep-ph/9612398.pdf.
   */
  class AS2Hg_L2: public Expression
  {
  public:
    AS2Hg_L2();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of Eq
   * (B.4) of https://arxiv.org/pdf/hep-ph/9612398.pdf.
   */
  class ANS2qqH_0: public Expression
  {
  public:
    ANS2qqH_0();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (B.4) of
   * https://arxiv.org/pdf/hep-ph/9612398.pdf.
   */
  class ANS2qqH_L: public Expression
  {
  public:
    ANS2qqH_L();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (B.4) of
   * https://arxiv.org/pdf/hep-ph/9612398.pdf.
   */
  class ANS2qqH_L2: public Expression
  {
  public:
    ANS2qqH_L2();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of Eq
   * (B.5) of https://arxiv.org/pdf/hep-ph/9612398.pdf.
   */
  class AS2gqH_0: public Expression
  {
  public:
    AS2gqH_0();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (B.5) of
   * https://arxiv.org/pdf/hep-ph/9612398.pdf.
   */
  class AS2gqH_L: public Expression
  {
  public:
    AS2gqH_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (B.5) of
   * https://arxiv.org/pdf/hep-ph/9612398.pdf.
   */
  class AS2gqH_L2: public Expression
  {
  public:
    AS2gqH_L2();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of Eq
   * (B.7) of https://arxiv.org/pdf/hep-ph/9612398.pdf.
   */
  class AS2ggH_0: public Expression
  {
  public:
    AS2ggH_0();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of Eq
   * (B.7) of https://arxiv.org/pdf/hep-ph/9612398.pdf which includes
   * the correction to account for MSbar masses (see Eq. (2.31) of
   * https://arxiv.org/pdf/1605.01946).
   */
  class AS2ggH_MSbarMass_0: public Expression
  {
  public:
    AS2ggH_MSbarMass_0();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  private:
    double   const _h1;
    AS2ggH_0 const _AS2ggH_0;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (B.7) of
   * https://arxiv.org/pdf/hep-ph/9612398.pdf.
   */
  class AS2ggH_L: public Expression
  {
  public:
    AS2ggH_L();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (B.7) of
   * https://arxiv.org/pdf/hep-ph/9612398.pdf which includes the
   * correction to account for MSbar masses (see Eq. (2.31) of
   * https://arxiv.org/pdf/1605.01946).
   */
  class AS2ggH_MSbarMass_L: public Expression
  {
  public:
    AS2ggH_MSbarMass_L();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  private:
    double   const _h1;
    AS2ggH_L const _AS2ggH_L;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (B.7) of
   * https://arxiv.org/pdf/hep-ph/9612398.pdf.
   */
  class AS2ggH_L2: public Expression
  {
  public:
    AS2ggH_L2();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of the
   * matching of the gluon from the heavy quark. See V. Bertone,
   * "Heavy-quark-initiated matching conditions for parton
   * distributions at two loops", in preparation.
   */
  class AS2gH_0: public Expression
  {
  public:
    /**
     * @brief The AS2gH_0 constructor
     * @param nf: number of light flavours
     */
    AS2gH_0(int const& nf);
    double Regular(double const& x) const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of the
   * matching of the gluon from the heavy quark. It includes the
   * correction to account for MSbar masses (see Eq. (2.31) of
   * https://arxiv.org/pdf/1605.01946).
   */
  class AS2gH_MSbarMass_0: public Expression
  {
  public:
    /**
     * @brief The AS2gH_MSbarMass_0 constructor
     * @param nf: number of light flavours
     */
    AS2gH_MSbarMass_0(int const& nf);
    double Regular(double const& x) const;
  private:
    double  const _h1;
    AS2gH_0 const _AS2gH_0;
    AS1gH_L const _AS1gH_L;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the
   * matching of the gluon from the heavy quark. See V. Bertone,
   * "Heavy-quark-initiated matching conditions for parton
   * distributions at two loops", in preparation.
   */
  class AS2gH_L: public Expression
  {
  public:
    /**
     * @brief The AS2gH_L constructor
     * @param nf: number of light flavours
     */
    AS2gH_L(int const& nf);
    double Regular(double const& x) const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the
   * matching of the gluon from the heavy quark. It includes the
   * correction to account for MSbar masses (see Eq. (2.31) of
   * https://arxiv.org/pdf/1605.01946).
   */
  class AS2gH_MSbarMass_L: public Expression
  {
  public:
    /**
     * @brief The AS2gH_MSbarMass_L constructor
     * @param nf: number of light flavours
     */
    AS2gH_MSbarMass_L(int const& nf);
    double Regular(double const& x) const;
  private:
    double  const _h1;
    AS2gH_L const _AS2gH_L;
    AS1gH_L const _AS1gH_L;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the
   * matching of the gluon from the heavy quark. See V. Bertone,
   * "Heavy-quark-initiated matching conditions for parton
   * distributions at two loops", in preparation.
   */
  class AS2gH_L2: public Expression
  {
  public:
    /**
     * @brief The AS2gH_L2 constructor
     * @param nf: number of light flavours
     */
    AS2gH_L2(int const& nf);
    double Regular(double const& x) const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of the
   * matching of the light quark plus antiquark, for a single light
   * flavour, from the heavy quark. See V. Bertone,
   * "Heavy-quark-initiated matching conditions for parton
   * distributions at two loops", in preparation.
   */
  class AS2qH_0: public Expression
  {
  public:
    AS2qH_0();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the
   * matching of the light quark plus antiquark, for a single light
   * flavour, from the heavy quark. See V. Bertone,
   * "Heavy-quark-initiated matching conditions for parton
   * distributions at two loops", in preparation.
   */
  class AS2qH_L: public Expression
  {
  public:
    AS2qH_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the
   * matching of the light quark plus antiquark, for a single light
   * flavour, from the heavy quark. See V. Bertone,
   * "Heavy-quark-initiated matching conditions for parton
   * distributions at two loops", in preparation.
   */
  class AS2qH_L2: public Expression
  {
  public:
    AS2qH_L2();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of the
   * heavy-quark-to-heavy-quark matching. See V. Bertone,
   * "Heavy-quark-initiated matching conditions for parton
   * distributions at two loops", in preparation.
   */
  class AS2HH_0: public Expression
  {
  public:
    /**
     * @brief The AS2HH_0 constructor
     * @param nf: number of light flavours
     */
    AS2HH_0(int const& nf);
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of the
   * heavy-quark-to-heavy-quark matching. It includes the
   * correction to account for MSbar masses (see Eq. (2.31) of
   * https://arxiv.org/pdf/1605.01946).
   */
  class AS2HH_MSbarMass_0: public Expression
  {
  public:
    /**
     * @brief The AS2HH_MSbarMass_0 constructor
     * @param nf: number of light flavours
     */
    AS2HH_MSbarMass_0(int const& nf);
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  private:
    double  const _h1;
    AS2HH_0 const _AS2HH_0;
    AS1HH_L const _AS1HH_L;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the
   * heavy-quark-to-heavy-quark matching. See V. Bertone,
   * "Heavy-quark-initiated matching conditions for parton
   * distributions at two loops", in preparation.
   */
  class AS2HH_L: public Expression
  {
  public:
    /**
     * @brief The AS2HH_L constructor
     * @param nf: number of light flavours
     */
    AS2HH_L(int const& nf);
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the
   * heavy-quark-to-heavy-quark matching. It includes the
   * correction to account for MSbar masses (see Eq. (2.31) of
   * https://arxiv.org/pdf/1605.01946).
   */
  class AS2HH_MSbarMass_L: public Expression
  {
  public:
    /**
     * @brief The AS2HH_MSbarMass_L constructor
     * @param nf: number of light flavours
     */
    AS2HH_MSbarMass_L(int const& nf);
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  private:
    double  const _h1;
    AS2HH_L const _AS2HH_L;
    AS1HH_L const _AS1HH_L;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the
   * heavy-quark-to-heavy-quark matching. See V. Bertone,
   * "Heavy-quark-initiated matching conditions for parton
   * distributions at two loops", in preparation.
   */
  class AS2HH_L2: public Expression
  {
  public:
    /**
     * @brief The AS2HH_L2 constructor
     * @param nf: number of light flavours
     */
    AS2HH_L2(int const& nf);
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of the
   * heavy-quark-to-heavy-antiquark matching. See V. Bertone,
   * "Heavy-quark-initiated matching conditions for parton
   * distributions at two loops", in preparation.
   */
  class AS2HHb_0: public Expression
  {
  public:
    AS2HHb_0();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the
   * heavy-quark-to-heavy-antiquark matching. See V. Bertone,
   * "Heavy-quark-initiated matching conditions for parton
   * distributions at two loops", in preparation.
   */
  class AS2HHb_L: public Expression
  {
  public:
    AS2HHb_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the
   * heavy-quark-to-heavy-antiquark matching. See V. Bertone,
   * "Heavy-quark-initiated matching conditions for parton
   * distributions at two loops", in preparation.
   */
  class AS2HHb_L2: public Expression
  {
  public:
    AS2HHb_L2();
    double Regular(double const& x) const;
  };
  ///@}

  /**
   * @defgroup NNNLOMC NNNLO unpolarised matching conditions
   * @note Reference:
   *   J. Ablinger, A. Behring, J. Blümlein, A. De Freitas, A. von Manteuffel, C. Schneider, and K. Schönwald,
   *   "The Variable Flavor Number Scheme at  Next-to-Next-to-Leading Order, DESY 24-037,.
   * @ingroup MatchCond
   */
  ///@{
  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>3</SUP>) constant term.
   */
  class APS3Hq_0: public Expression
  {
  public:
    APS3Hq_0(int const& nf);
    double Regular(double const& x) const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>3</SUP>) constant term.
   */
  class AS3Hg_0: public Expression
  {
  public:
    AS3Hg_0(int const& nf);
    double Regular(double const& x) const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>3</SUP>) constant term.
   */
  class ANS3qqH_0: public Expression
  {
  public:
    ANS3qqH_0(int const& nf);
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>3</SUP>) constant term.
   */
  class ANS3qqHm_0: public Expression
  {
  public:
    ANS3qqHm_0(int const& nf);
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>3</SUP>) constant term.
   */
  class AS3gqH_0: public Expression
  {
  public:
    AS3gqH_0(int const& nf);
    double Regular(double const& x) const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>3</SUP>) constant term.
   */
  class AS3ggH_0: public Expression
  {
  public:
    AS3ggH_0(int const& nf);
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>3</SUP>) constant term.
   */
  class AS3qgQ_0: public Expression
  {
  public:
    AS3qgQ_0(int const& nf);
    double Regular(double const& x)  const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>3</SUP>) constant term.
   */
  class APS3qqQ_0: public Expression
  {
  public:
    APS3qqQ_0(int const& nf);
    double Regular(double const& x)  const;
  private:
    int const _nf;
  };
  ///@}

  /**
   * @defgroup NLOMCpol NLO longitudinally polarised matching conditions
   * @ingroup MatchCond
   */
  ///@{
  /**
   * @brief O(&alpha;<SUB>s</SUB>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>).
   */
  class AS1polHg_L: public Expression
  {
  public:
    AS1polHg_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>).
   */
  class AS1polggH_L: public Expression
  {
  public:
    AS1polggH_L();
    double Local(double const&) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) for the HH matching.
   */
  class AS1polHH_L: public Expression
  {
  public:
    AS1polHH_L();
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB>) constant term for the HH
   * matching.
   */
  class AS1polHH_0: public Expression
  {
  public:
    AS1polHH_0();
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) for the gH matching.
   */
  class AS1polgH_L: public Expression
  {
  public:
    AS1polgH_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB>) constant term for the gH
   * matching.
   */
  class AS1polgH_0: public Expression
  {
  public:
    AS1polgH_0();
    double Regular(double const& x) const;
  };
  ///@}

  /**
   * @defgroup NNLOMCpol NNLO longitudinally polarised matching conditions
   * @ingroup MatchCond
   * @note These functions are in the MSbar scheme, consistently with
   * the longitudinally polarised splitting functions.
   */
  ///@{
  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term.
   */
  class APS2polHq_0: public Expression
  {
  public:
    APS2polHq_0();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>).
   */
  class APS2polHq_L: public Expression
  {
  public:
    APS2polHq_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>).
   */
  class APS2polHq_L2: public Expression
  {
  public:
    APS2polHq_L2();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term.
   */
  class AS2polHg_0: public Expression
  {
  public:
    AS2polHg_0();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>).
   */
  class AS2polHg_L: public Expression
  {
  public:
    AS2polHg_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>).
   */
  class AS2polHg_L2: public Expression
  {
  public:
    AS2polHg_L2();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term.
   */
  class ANS2polqqH_0: public Expression
  {
  public:
    ANS2polqqH_0();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>).
   */
  class ANS2polqqH_L: public Expression
  {
  public:
    ANS2polqqH_L();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>).
   */
  class ANS2polqqH_L2: public Expression
  {
  public:
    ANS2polqqH_L2();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term.
   */
  class AS2polgqH_0: public Expression
  {
  public:
    AS2polgqH_0();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>).
   */
  class AS2polgqH_L: public Expression
  {
  public:
    AS2polgqH_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>).
   */
  class AS2polgqH_L2: public Expression
  {
  public:
    AS2polgqH_L2();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term.
   */
  class AS2polggH_0: public Expression
  {
  public:
    AS2polggH_0();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>).
   */
  class AS2polggH_L: public Expression
  {
  public:
    AS2polggH_L();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>).
   */
  class AS2polggH_L2: public Expression
  {
  public:
    AS2polggH_L2();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };
  ///@}

  /**
   * @defgroup NLOMCQED NLO unpolarised matching conditions for QCDxQED
   * @ingroup MatchCond
   */
  ///@{
  /**
   * @brief O(&alpha;) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>).
   */
  class AS1qedHgm_L: public Expression
  {
  public:
    AS1qedHgm_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>).
   */
  class AS1qedgmgmH_L: public Expression
  {
  public:
    AS1qedgmgmH_L();
    double Local(double const&) const;
  };

  /**
   * @brief O(&alpha;) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) for the HH matching.
   */
  class AS1qedHH_L: public Expression
  {
  public:
    AS1qedHH_L();
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;) constant term for the HH matching.
   */
  class AS1qedHH_0: public Expression
  {
  public:
    AS1qedHH_0();
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) for the gmH matching.
   */
  class AS1qedgmH_L: public Expression
  {
  public:
    AS1qedgmH_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;) constant term for the gmH matching.
   */
  class AS1qedgmH_0: public Expression
  {
  public:
    AS1qedgmH_0();
    double Regular(double const& x) const;
  };
  ///@}
  ///@}
}
