//
// APFEL++ 2017
//
// Author: Valerio Bertone: valerio.bertone@cern.ch
//

#pragma once

#include "apfel/expression.h"

namespace apfel
{
  /**
   * @defgroup MatchCondTL Time-like matching conditions

   * @note The expressions at O(&alpha;<SUB>s</SUB>) are taken from:
   * https://arxiv.org/pdf/hep-ph/0504192.pdf. The
   * O(&alpha;<SUB>s</SUB><SUP>2</SUP>) contributions are taken from:
   * https://arxiv.org/pdf/2407.07623 (light-to-light quark) and
   * https://arxiv.org/pdf/2612.38700 (all others). The first index is
   * the parent parton. The expansion parameter is
   * &alpha;<SUB>s</SUB>/4&pi; with n<SUB>f</SUB>+1 active flavours and m
   * is the pole mass. The Hg, Hq, and qH functions are summed over
   * parent quark and antiquark.
   */
  ///@{
  ///@}
  /**
   * @defgroup NLOMCTL NLO unpolarised matching conditions
   * @ingroup MatchCondTL
   */
  ///@{
  /**
   * @brief O(&alpha;<SUB>s</SUB>) constant term of Eq. (15) of
   * https://arxiv.org/pdf/hep-ph/0504192.pdf, summed over heavy quark
   * and antiquark.
   */
  class ATS1Hg_0: public Expression
  {
  public:
    ATS1Hg_0();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (15) of
   * https://arxiv.org/pdf/hep-ph/0504192.pdf, summed over heavy quark
   * and antiquark.
   */
  class ATS1Hg_L: public Expression
  {
  public:
    ATS1Hg_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (22) of
   * https://arxiv.org/pdf/hep-ph/0504192.pdf.
   */
  class ATS1ggH_L: public Expression
  {
  public:
    ATS1ggH_L();
    double Local(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) for the HH matching. This is the QCD adaptation of
   * Eq. (4.121) of https://arxiv.org/pdf/1909.03886.pdf.
   */
  class ATS1HH_L: public Expression
  {
  public:
    ATS1HH_L();
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB>) constant term for the HH
   * matching. This is the QCD adaptation of Eq. (4.121) of
   * https://arxiv.org/pdf/1909.03886.pdf.
   */
  class ATS1HH_0: public Expression
  {
  public:
    ATS1HH_0();
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) for the gluon matching from the
   * heavy quark. See https://arxiv.org/pdf/2612.38700.
   */
  class ATS1gH_L: public Expression
  {
  public:
    ATS1gH_L();
    double Regular(double const& x) const;
  };
  ///@}

  /**
   * @defgroup NNLOMCTL NNLO unpolarised matching conditions
   * @ingroup MatchCondTL
   */
  ///@{
  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of Eq.
   * (46) of https://arxiv.org/pdf/2407.07623.
   */
  class ATNS2qqH_0: public Expression
  {
  public:
    ATNS2qqH_0();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (46) of
   * https://arxiv.org/pdf/2407.07623.
   */
  class ATNS2qqH_L: public Expression
  {
  public:
    ATNS2qqH_L();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term propotional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of Eq. (46) of
   * https://arxiv.org/pdf/2407.07623.
   */
  class ATNS2qqH_L2: public Expression
  {
  public:
    ATNS2qqH_L2();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of the
   * gluon-to-gluon matching. See Eq. (5.7) of
   * https://arxiv.org/pdf/2612.38700.
   */
  class ATS2ggH_0: public Expression
  {
  public:
    ATS2ggH_0();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the gluon-to-gluon
   * matching. See Eq. (5.7) of https://arxiv.org/pdf/2612.38700.
   */
  class ATS2ggH_L: public Expression
  {
  public:
    ATS2ggH_L();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the
   * gluon-to-gluon matching. See Eq. (5.7) of
   * https://arxiv.org/pdf/2612.38700.
   */
  class ATS2ggH_L2: public Expression
  {
  public:
    ATS2ggH_L2();
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of the
   * matching of the gluon from the light quarks. See Eq. (5.4) of
   * https://arxiv.org/pdf/2612.38700.
   */
  class ATS2gqH_0: public Expression
  {
  public:
    ATS2gqH_0();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the matching of the gluon
   * from the light quarks. See Eq. (5.4) of
   * https://arxiv.org/pdf/2612.38700.
   */
  class ATS2gqH_L: public Expression
  {
  public:
    ATS2gqH_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the matching of
   * the gluon from the light quarks. See Eq. (5.4) of
   * https://arxiv.org/pdf/2612.38700.
   */
  class ATS2gqH_L2: public Expression
  {
  public:
    ATS2gqH_L2();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of the
   * matching of the gluon from the heavy quark. See the ancillary
   * files of https://arxiv.org/pdf/2612.38700.
   */
  class ATS2gH_0: public Expression
  {
  public:
    /**
     * @brief The ATS2gH_0 constructor
     * @param nf: number of light flavours
     */
    ATS2gH_0(int const& nf);
    double Regular(double const& x) const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the matching of the gluon
   * from the heavy quark. See the ancillary files of
   * https://arxiv.org/pdf/2612.38700.
   */
  class ATS2gH_L: public Expression
  {
  public:
    /**
     * @brief The ATS2gH_L constructor
     * @param nf: number of light flavours
     */
    ATS2gH_L(int const& nf);
    double Regular(double const& x) const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the matching of
   * the gluon from the heavy quark. See the ancillary files of
   * https://arxiv.org/pdf/2612.38700.
   */
  class ATS2gH_L2: public Expression
  {
  public:
    /**
     * @brief The ATS2gH_L2 constructor
     * @param nf: number of light flavours
     */
    ATS2gH_L2(int const& nf);
    double Regular(double const& x) const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of the
   * matching of the light quarks from the heavy quark. See the
   * ancillary files of https://arxiv.org/pdf/2612.38700.
   */
  class ATS2qH_0: public Expression
  {
  public:
    ATS2qH_0();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the matching of the light
   * quarks from the heavy quark. See the ancillary files of
   * https://arxiv.org/pdf/2612.38700.
   */
  class ATS2qH_L: public Expression
  {
  public:
    ATS2qH_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the matching of
   * the light quarks from the heavy quark. See the ancillary files of
   * https://arxiv.org/pdf/2612.38700.
   */
  class ATS2qH_L2: public Expression
  {
  public:
    ATS2qH_L2();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of the
   * matching of the heavy quark from the gluon. See Eq. (5.10) of
   * https://arxiv.org/pdf/2612.38700.
   */
  class ATS2Hg_0: public Expression
  {
  public:
    ATS2Hg_0();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the matching of the heavy
   * quark from the gluon. See Eq. (5.10) of
   * https://arxiv.org/pdf/2612.38700.
   */
  class ATS2Hg_L: public Expression
  {
  public:
    ATS2Hg_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the matching of
   * the heavy quark from the gluon. See Eq. (5.10) of
   * https://arxiv.org/pdf/2612.38700.
   */
  class ATS2Hg_L2: public Expression
  {
  public:
    ATS2Hg_L2();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of the
   * matching of the heavy quark from the light quarks. See Eq. (5.8)
   * of https://arxiv.org/pdf/2612.38700.
   */
  class ATPS2Hq_0: public Expression
  {
  public:
    ATPS2Hq_0();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the matching of the heavy
   * quark from the light quarks. See Eq. (5.8) of
   * https://arxiv.org/pdf/2612.38700.
   */
  class ATPS2Hq_L: public Expression
  {
  public:
    ATPS2Hq_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the matching of
   * the heavy quark from the light quarks. See Eq. (5.8) of
   * https://arxiv.org/pdf/2612.38700.
   */
  class ATPS2Hq_L2: public Expression
  {
  public:
    ATPS2Hq_L2();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of the
   * heavy-quark-to-heavy-quark matching. See the ancillary files of
   * https://arxiv.org/pdf/2612.38700.
   */
  class ATS2HH_0: public Expression
  {
  public:
    /**
     * @brief The ATS2HH_0 constructor
     * @param nf: number of light flavours
     */
    ATS2HH_0(int const& nf);
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the
   * heavy-quark-to-heavy-quark matching. See the ancillary files of
   * https://arxiv.org/pdf/2612.38700.
   */
  class ATS2HH_L: public Expression
  {
  public:
    /**
     * @brief The ATS2HH_L constructor
     * @param nf: number of light flavours
     */
    ATS2HH_L(int const& nf);
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the
   * heavy-quark-to-heavy-quark matching. See the ancillary files of
   * https://arxiv.org/pdf/2612.38700.
   */
  class ATS2HH_L2: public Expression
  {
  public:
    /**
     * @brief The ATS2HH_L2 constructor
     * @param nf: number of light flavours
     */
    ATS2HH_L2(int const& nf);
    double Regular(double const& x)  const;
    double Singular(double const& x) const;
    double Local(double const& x)    const;
  private:
    int const _nf;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) constant term of the
   * heavy-quark-to-heavy-antiquark matching. See the ancillary files
   * of https://arxiv.org/pdf/2612.38700.
   */
  class ATS2HHb_0: public Expression
  {
  public:
    ATS2HHb_0();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the
   * heavy-quark-to-heavy-antiquark matching. See the ancillary files
   * of https://arxiv.org/pdf/2612.38700.
   */
  class ATS2HHb_L: public Expression
  {
  public:
    ATS2HHb_L();
    double Regular(double const& x) const;
  };

  /**
   * @brief O(&alpha;<SUB>s</SUB><SUP>2</SUP>) term proportional to
   * ln<SUP>2</SUP>(&mu;<SUP>2</SUP>/m<SUP>2</SUP>) of the
   * heavy-quark-to-heavy-antiquark matching. See the ancillary files
   * of https://arxiv.org/pdf/2612.38700.
   */
  class ATS2HHb_L2: public Expression
  {
  public:
    ATS2HHb_L2();
    double Regular(double const& x) const;
  };
  ///@}
}
