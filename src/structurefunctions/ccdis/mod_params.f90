! Reduced version of the module mod_params (src/params.f90) of the code
! ccdis-massive-nnlo v1.4.1 by F. Caola, G. Gambuti, and M. Link
! (https://github.com/martinlink00/ccdis-massive-nnlo, GPL-3.0-or-later),
! modified for APFEL++: only the constants needed by the coefficient
! functions are kept. All of the other files in this folder, except
! ccdis_interface.f90, are verbatim copies of the original ones.
module mod_params
  use mod_types
  use mod_consts_dp
  implicit none
  private
  integer,  public, parameter :: nf = 3, nlumi = 10, nGPLs = 256
  real(dp), public, parameter :: Cf = four/three, Ca = three, tr = half, xn = 3.0_dp
  real(dp), public, parameter :: Cf_col = Cf, Ca_col = Ca, tr_col = tr
  real(dp), public, parameter :: mq = zero
  real(dp), public, parameter :: buff = 1e-8_dp, onet = one - two*buff
end module mod_params
