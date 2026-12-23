! log(1+d), log(q) given q - 1, and Li_n(f) - Li_n(f0) evaluated stably (used by the generated GPL modules)
module mod_polylog_diff
  use mod_types
  use mod_polylogs_real
  implicit none
  private
  public :: log1p, logq, li2d, li3d
contains

  !-- log(1 + d), accurate also for small |d|
  pure function log1p(d) result(res)
    real(dp), intent(in) :: d
    real(dp) :: res, u
    u = 1.0_dp + d
    if (u == 1.0_dp) then
       res = d
    else
       res = log(u)*d/(u - 1.0_dp)
    endif
  end function log1p

  !-- log(q) with d = q - 1 given separately: log1p(d) near q = 1, log(q) elsewhere
  pure function logq(q, d) result(res)
    real(dp), intent(in) :: q, d
    real(dp) :: res
    if (abs(d) < 0.5_dp) then
       res = log1p(d)
    else
       res = log(q)
    endif
  end function logq

  !-- Li2(f) - Li2(f0) and Li3(f) - Li3(f0) for real f, f0 < 1. When f is close to f0 (|f - f0| < |1 - f0|/4) the
  !-- difference is the integral of the derivative, -log(1-u)/u resp. Li2(u)/u, over [f0, f] by 10-point
  !-- Gauss-Legendre (the nearest singularity, u = 1, is at least 4 interval half-widths away: error < 1e-17);
  !-- otherwise the two values are subtracted directly.
  function li2d(f, f0) result(res)
    real(dp), intent(in) :: f, f0
    real(dp) :: res
    if (abs(f - f0) >= 0.25_dp*abs(1.0_dp - f0)) then
       res = li2r(f) - li2r(f0)
    else
       res = gl10(f0, f, 2)
    endif
  end function li2d

  function li3d(f, f0) result(res)
    real(dp), intent(in) :: f, f0
    real(dp) :: res
    if (abs(f - f0) >= 0.25_dp*abs(1.0_dp - f0)) then
       res = li3r(f) - li3r(f0)
    else
       res = gl10(f0, f, 3)
    endif
  end function li3d

  !-- int_a^b of dLi_n(u)/du = Li_(n-1)(u)/u (Li_1(u) = -log(1-u)), 10-point Gauss-Legendre
  function gl10(a, b, n) result(res)
    real(dp), intent(in) :: a, b
    integer, intent(in) :: n
    real(dp) :: res, c, h, u, g
    integer :: k
    real(dp), parameter :: xk(5) = [0.1488743389816312108848260_dp, 0.4333953941292471907992659_dp, &
         0.6794095682990244062343274_dp, 0.8650633666889845107320967_dp, 0.9739065285171717200779640_dp]
    real(dp), parameter :: wk(5) = [0.2955242247147528701738930_dp, 0.2692667193099963550912269_dp, &
         0.2190863625159820439955349_dp, 0.1494513491505805931457763_dp, 0.0666713443086881375935688_dp]
    c = 0.5_dp*(a + b); h = 0.5_dp*(b - a)
    res = 0.0_dp
    do k = 1, 5
       u = c - h*xk(k); res = res + wk(k)*g1(u)
       u = c + h*xk(k); res = res + wk(k)*g1(u)
    enddo
    res = res*h
  contains
    function g1(u) result(r)
      real(dp), intent(in) :: u
      real(dp) :: r
      if (u == 0.0_dp) then
         r = 1.0_dp
      elseif (n == 2) then
         r = -log1p(-u)/u
      else
         r = li2r(u)/u
      endif
    end function g1
  end function gl10

end module mod_polylog_diff
