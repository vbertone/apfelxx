!-- GENERATED from the analytic expressions of arXiv:2606.21702 (power series of the GPLs of xr) -- do not edit by hand.
!-- Power series in t of the GPLs G(a1, ..., an; t) of argument t = 1 - yr used by the 1m coefficient functions:
!-- G = sum_{n=0..NS} sum_{j=0..KL} c(n,j) t^n log(t)^j. Every nonzero letter has |a| >= 1, so for t <= 0.6 the
!-- terms fall like 0.6^n. The coefficients depend on z only and are rebuilt when z changes.
module mod_xgpl_series
  use mod_types
  use mod_consts_dp
  implicit none
  private
  public :: xgpl_series
  integer, parameter, public :: nxw = 61   ! words (GPLs), numbered as in xgpls.m
  integer, parameter :: nlet = 8, nnode = 72
  integer, parameter :: node_let(nnode) = [1, 2, 3, 4, 5, 6, 6, 0, 7, 0, 0, 0, 0, 7, 7, 0, 1, 2, 3, 3, 3, 3, 4, 4, 5, 6, 6, 2, 6, 6, 0, 6, 0, 0, 0, 0, 7, 0, 7, 0, 0, 8, 0, 0, 0, 0, 0, 0, 7, 7, 7, 7, 7, 7, 0, 2, 2, 2, 2, 2, 3, 3, 3, 7, 3, 3, 3, 3, 3, 3, 3, 3]
  integer, parameter :: node_child(nnode) = [0, 0, 0, 0, 0, 2, 0, 7, 0, 9, 1, 2, 3, 1, 3, 0, 16, 16, 16, 9, 2, 3, 16, 3, 3, 13, 18, 3, 28, 7, 30, 9, 32, 8, 10, 13, 7, 37, 9, 39, 15, 16, 42, 18, 28, 19, 20, 22, 13, 15, 42, 19, 20, 22, 16, 55, 10, 13, 19, 20, 55, 10, 13, 16, 64, 39, 15, 18, 28, 19, 20, 22]
  integer, parameter :: word_node(nxw) = [1, 2, 3, 4, 5, 6, 8, 10, 11, 12, 13, 14, 15, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 29, 31, 33, 34, 35, 36, 38, 40, 41, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 56, 57, 58, 59, 60, 61, 62, 63, 65, 66, 67, 68, 69, 70, 71, 72]
  integer, parameter :: NS = 80, KL = 3
  real(dp), save :: cz = -huge(1.0_dp)
  real(dp), save :: c(0:NS, 0:KL, nnode)
contains

  !-- v(1:nxw) = G(word; t) for t = 1 - yr <= 0.6
  subroutine xgpl_series(yr, z, v)
    real(dp), intent(in) :: yr, z
    real(dp), intent(out) :: v(nxw)
    real(dp) :: t, L, s(0:KL), tp
    integer :: i, k, n, j
    if (z /= cz) call build(z)
    t = 1.0_dp - yr
    L = log(t)
    do i = 1, nxw
       k = word_node(i)
       s = 0.0_dp
       tp = 1.0_dp
       do n = 0, NS
          s = s + c(n, :, k)*tp
          tp = tp*t
       enddo
       v(i) = s(KL)
       do j = KL-1, 0, -1
          v(i) = v(i)*L + s(j)
       enddo
    enddo
  end subroutine xgpl_series

  subroutine build(z)
    real(dp), intent(in) :: z
    real(dp) :: lv(nlet), a, g(0:NS, 0:KL), f(0:NS, 0:KL)
    integer :: k, n, j, i, ch
    real(dp) :: fact
    lv(1) = one + z**(-1)
    lv(2) = (-1 - z)*z**(-1)
    lv(3) = one + z
    lv(4) = -((one + z)*z**(-1))
    lv(5) = 1 + 2*z
    lv(6) = -one
    lv(7) = one
    lv(8) = -((-1 - z)*z**(-1))
    cz = z
    do k = 1, nnode
       ch = node_child(k)
       if (ch == 0) then
          f = 0.0_dp; f(0,0) = 1.0_dp
       else
          f = c(:,:,ch)
       endif
       !-- g = f/(s - a) (a /= 0) or f/s (a = 0), as a series in s
       if (node_let(k) /= 0) then
          a = lv(node_let(k))
          g(0,:) = -f(0,:)/a
          do n = 1, NS
             g(n,:) = (g(n-1,:) - f(n,:))/a
          enddo
       else
          !-- f/s: f has no s^0 log^j terms unless the word is all zeros, then G(0,...,0) = log^m/m!
          g = 0.0_dp
          g(0:NS-1,:) = f(1:NS,:)
          if (any(f(0,:) /= 0.0_dp)) then
             c(:,:,k) = 0.0_dp
             do j = 0, KL-1
                c(0, j+1, k) = f(0, j)/real(j+1, dp)
             enddo
             cycle
          endif
       endif
       !-- integrate: int_0^t s^n log^j s ds = t^(n+1) sum_i (-1)^i j!/(j-i)! log^(j-i) t /(n+1)^(i+1)
       c(:,:,k) = 0.0_dp
       do n = 0, NS-1
          do j = 0, KL
             if (g(n,j) == 0.0_dp) cycle
             fact = 1.0_dp
             do i = 0, j
                c(n+1, j-i, k) = c(n+1, j-i, k) + g(n,j)*fact/real(n+1, dp)**(i+1)
                fact = -fact*real(j-i, dp)
             enddo
          enddo
       enddo
    enddo
  end subroutine build

end module mod_xgpl_series
