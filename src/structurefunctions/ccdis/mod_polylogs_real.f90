!-- GENERATED from the analytic expressions of arXiv:2606.21702 (sqrtmast.m) -- do not edit by hand.
!-- real Li2(x), Li3(x) for x <= 1 (power series for |x| < 0.3, otherwise series in -log(1-x) after inversion/reflection)
module mod_polylogs_real
  use mod_types
  implicit none
  private
  public :: li2r, li3r
  real(dp), parameter, private :: pi = 3.14159265358979323846264338327950288_dp, zeta3 = 1.20205690315959428539973816151144999_dp
  real(dp), parameter :: bc(12) = [ 0.027777777777777777778_dp, -0.00027777777777777777778_dp, 4.7241118669690098262e-6_dp, -9.1857730746619635509e-8_dp, 1.8978869988970999072e-9_dp, -4.0647616451442255268e-11_dp, 8.9216910204564525552e-13_dp, -1.9939295860721075687e-14_dp, 4.5189800296199181917e-16_dp, -1.0356517612181247014e-17_dp, 2.3952186210261867457e-19_dp, -5.5817858743250093363e-21_dp ]
  real(dp), parameter :: c3(22) = [ 1._dp, -0.375_dp, 0.0787037037037037037037_dp, -0.008680555555555555555556_dp, 0.0001296296296296296296296_dp, 0.00008101851851851851851852_dp, -3.419357160853759493215e-6_dp, -1.328656462585034013605e-6_dp, 8.660871756109851347947e-8_dp, 2.526087595532039976484e-8_dp, -2.144694468364064760934e-9_dp, -5.140110622012978915336e-10_dp, 5.249582114600829436394e-11_dp, 1.088775440663631837537e-11_dp, -1.277939609449369530558e-12_dp, -2.36982417730874520998e-13_dp, 3.104357887965462294285e-14_dp, 5.261758629912506084132e-15_dp, -7.538479549949265365993e-16_dp, -1.186232257775228525308e-16_dp, 1.831697996549138338209e-17_dp, 2.706817103183735015149e-18_dp ]
contains
  function lisum(x, n) result(res)   ! sum_k x^k / k^n, |x| < 0.3
    real(dp), intent(in) :: x
    integer, intent(in) :: n
    real(dp) :: res, p
    integer :: k
    res = 0.0_dp; p = 1.0_dp
    do k = 1, 40
      p = p*x; res = res + p/real(k,dp)**n
      if (abs(p) < 1e-18_dp*abs(res)) exit
    end do
  end function lisum
  recursive function li2r(x) result(res)
    real(dp), intent(in) :: x
    real(dp) :: res, u, u2, s
    integer :: k
    if (x == 1.0_dp) then; res = pi**2/6.0_dp
    else if (abs(x) < 0.3_dp) then; res = lisum(x, 2)
    else if (x > 0.5_dp) then; res = pi**2/6.0_dp - log(x)*log(1.0_dp - x) - li2r(1.0_dp - x)
    else if (x < -1.0_dp) then; res = -pi**2/6.0_dp - 0.5_dp*log(-x)**2 - li2r(1.0_dp/x)
    else
      u = -log(1.0_dp - x); u2 = u*u; s = 0.0_dp
      do k = 12, 1, -1; s = s*u2 + bc(k); end do
      res = u - 0.25_dp*u2 + u*u2*s
    end if
  end function li2r
  recursive function li3r(x) result(res)
    real(dp), intent(in) :: x
    real(dp) :: res, u, s, lx
    integer :: k
    if (x == 1.0_dp) then; res = zeta3
    else if (abs(x) < 0.3_dp) then; res = lisum(x, 3)
    else if (x < -1.0_dp) then
      lx = log(-x); res = li3r(1.0_dp/x) - pi**2/6.0_dp*lx - lx**3/6.0_dp
    else if (x > 0.5_dp) then
      lx = log(x); res = -li3r(1.0_dp - x) - li3r(1.0_dp - 1.0_dp/x) + zeta3 + lx**3/6.0_dp + pi**2/6.0_dp*lx - 0.5_dp*lx**2*log(1.0_dp - x)
    else
      u = -log(1.0_dp - x); s = 0.0_dp
      do k = 22, 1, -1; s = s*u + c3(k); end do
      res = s*u
    end if
  end function li3r
end module mod_polylogs_real
