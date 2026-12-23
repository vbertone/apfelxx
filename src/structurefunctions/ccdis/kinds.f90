! Kind parameter, constants and small utilities.
module mod_types
  implicit none
  integer, parameter :: dp = selected_real_kind(15)
end module mod_types

module mod_consts_dp
  use mod_types
  implicit none
  private
  real(dp), public, parameter :: pi     = 3.141592653589793238462643383279502884197_dp
  real(dp), public, parameter :: twopi  = 6.283185307179586476925286766559005768394_dp
  real(dp), public, parameter :: fourpi = 12.56637061435917295385057353311801153679_dp
  real(dp), public, parameter :: zeta2  = 1.644934066848226436472415166646025189219_dp
  real(dp), public, parameter :: zeta3  = 1.202056903159594285399738161511449990765_dp
  real(dp), public, parameter :: ln2    = log(2.0_dp)
  real(dp), public, parameter :: sqrt2  = 1.4142135623730950488016887242096980785696718753769_dp
  real(dp), public, parameter :: zero = 0.0_dp, half = 0.5_dp, one = 1.0_dp, two = 2.0_dp, three = 3.0_dp, four = 4.0_dp
  !-- (hbar c)^2 in GeV^2 fb, pb, nb
  real(dp), public, parameter :: GeVtoFb = 0.389379E12_dp, GeVtoPb = 0.389379E9_dp, GeVtoNb = 0.389379E6_dp
  !-- proton mass (target-mass term of the reduced cross section, Eq. (2.2) of arXiv:2009.00014)
  real(dp), public, parameter :: mp_proton = 0.938272_dp
  integer, public, parameter :: strlen = 200
end module mod_consts_dp

module mod_util
  use mod_types
  implicit none
  private
  public :: is_nan
contains
  logical function is_nan(x)
    real(dp), intent(in) :: x
    is_nan = .not. abs(x) <= huge(x)
  end function is_nan
end module mod_util
