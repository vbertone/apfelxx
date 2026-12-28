//
// APFEL++ 2017
//
// Author: Valerio Bertone: valerio.bertone@cern.ch
//

#pragma once

namespace apfel
{
  /**
   * @name Collins-Soper anomalous dimension.  Coefficients of the
   * Collins-Soper anomalous dimension. The expressions are taken from
   * eq. (69) https://arxiv.org/pdf/1705.07167.pdf and from eq (D.9)
   * of https://arxiv.org/pdf/1604.07869.pdf. The
   * &alpha;<SUB>s</SUB><SUP>4</SUP> coefficients are taken from
   * https://arxiv.org/pdf/2205.02242
   * @note All the expressions do not include an overall factor
   * C<SUB>F</SUB> or C<SUB>A</SUB>. The log terms, with L =
   * ln(&mu;/&mu;<SUB>b</SUB>), assume that &alpha;<SUB>s</SUB> is
   * computed in &mu;.
   */
  ///@{
  /// &alpha;<SUB>s</SUB> term
  double KCS00();

  /// &alpha;<SUB>s</SUB>L term
  double KCS01();

  /// &alpha;<SUB>s</SUB><SUP>2</SUP> term
  double KCS10(int const& nf);

  /// Contribution of one massive quark to the
  /// &alpha;<SUB>s</SUB><SUP>2</SUP> term, with mb =
  /// m<SUB>h</SUB>b<SUB>T</SUB> and &alpha;<SUB>s</SUB> in the scheme
  /// in which the heavy quark is active. It tends to 224
  /// T<SUB>R</SUB> / 27 for mb &rarr; 0. See eq. (5.16) of
  /// https://arxiv.org/pdf/1703.09702.
  double KCS10m(double const& mb);

  /// &alpha;<SUB>s</SUB><SUP>2</SUP>L term
  double KCS11(int const& nf);

  /// &alpha;<SUB>s</SUB><SUP>2</SUP>L<SUP>2</SUP> term
  double KCS12(int const& nf);

  /// &alpha;<SUB>s</SUB><SUP>3</SUP> term
  double KCS20(int const& nf);

  /// &alpha;<SUB>s</SUB><SUP>3</SUP>L term
  double KCS21(int const& nf);

  /// &alpha;<SUB>s</SUB><SUP>3</SUP>L<SUP>2</SUP> term
  double KCS22(int const& nf);

  /// &alpha;<SUB>s</SUB><SUP>3</SUP>L<SUP>3</SUP> term
  double KCS23(int const& nf);

  /// &alpha;<SUB>s</SUB><SUP>4</SUP> term
  double KCS30(int const& nf);

  /// &alpha;<SUB>s</SUB><SUP>4</SUP>L term
  double KCS31(int const& nf);

  /// &alpha;<SUB>s</SUB><SUP>4</SUP>L<SUP>2</SUP> term
  double KCS32(int const& nf);

  /// &alpha;<SUB>s</SUB><SUP>4</SUP>L<SUP>3</SUP> term
  double KCS33(int const& nf);

  /// &alpha;<SUB>s</SUB><SUP>4</SUP>L<SUP>4</SUP> term
  double KCS34(int const& nf);

  /// &alpha;<SUB>s</SUB><SUP>4</SUP> term (gluon, overall C<SUB>A</SUB> stripped)
  double KCS30g(int const& nf);
  ///@}
}
