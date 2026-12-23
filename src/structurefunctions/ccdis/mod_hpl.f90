!-- GENERATED (from the analytic expressions of arXiv:2606.21702) -- do not edit by hand.
!-- Harmonic polylogarithms G(w; t), letters 0 and +-1, 0 < t < 1: closed forms in Li3/Li2/log (every term vanishing
!-- at t = 0) for t > 0.2, power series in t (with log t terms) at the singular point t = 0 (t <= 0.2).
module mod_hpl
  use mod_types
  use mod_polylogs_real
  use mod_polylog_diff
  implicit none
  private
  public :: hpl_all
  integer, parameter, public :: nhpl = 22
  integer, parameter :: nnode = 24, NS = 40, KL = 3
  real(dp), parameter :: node_let(nnode) = [1.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, -1.0_dp, -1.0_dp, 0.0_dp, -1.0_dp, -1.0_dp, 1.0_dp, -1.0_dp, 0.0_dp, -1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp]
  integer, parameter :: node_child(nnode) = [0, 0, 1, 2, 1, 2, 0, 2, 7, 8, 6, 6, 7, 13, 1, 15, 8, 7, 18, 3, 9, 5, 13, 18]
  integer, parameter :: word_node(nhpl) = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 17, 19, 20, 21, 22, 18, 23, 24]
  real(dp), parameter :: pi = 3.14159265358979323846264338327950288_dp, zeta3 = 1.20205690315959428539973816151144999_dp
  real(dp), save :: c(0:NS, 0:KL, nnode)
  logical, save :: built = .false.
contains

  subroutine hpl_all(t, v)
    real(dp), intent(in) :: t
    real(dp), intent(out) :: v(nhpl)
    if (t <= 0.2_dp) then
       call hpl_series(t, v)
    else
       call hpl_closed(t, v)
    endif
  end subroutine hpl_all

  subroutine hpl_closed(t, v)
    real(dp), intent(in) :: t
    real(dp), intent(out) :: v(nhpl)
    real(dp) :: L3(6), L2(4), D3(4), D2(1), LG(6)
    LG(1) = log(2.0_dp)
    LG(2) = logq(1.0_dp - t, -t)
    LG(3) = logq((-1.0_dp - t)/(-1.0_dp + t), (-2.0_dp*t)/(-1.0_dp + t))
    LG(4) = logq(t, -1.0_dp + t)
    LG(5) = logq((1 - t)/(1 + t), (-2.0_dp*t)/(1 + t))
    LG(6) = logq(1.0_dp + t, t)
    L2(1) = li2r(-t)
    L2(2) = li2r(t)
    L2(3) = li2r(t/(-1.0_dp + t))
    L2(4) = li2r((2*t)/(-1.0_dp + t))
    L3(1) = li3r(-t)
    L3(2) = li3r(t)
    L3(3) = li3r(t/(-1.0_dp + t))
    L3(4) = li3r((2*t)/(-1.0_dp + t))
    L3(5) = li3r(t/(1 + t))
    L3(6) = li3r((2*t)/(1 + t))
    D3(1) = li3d((1 - t)*(1.0_dp/2.0_dp), (1.0_dp/2.0_dp))
    D3(2) = li3d((-1.0_dp + t)/(1 + t), -1.0_dp)
    D3(3) = li3d((1 + t)*(1.0_dp/2.0_dp), (1.0_dp/2.0_dp))
    D3(4) = li3d((1 + t)/(-1.0_dp + t), -1.0_dp)
    v(1) = LG(2)
    v(2) = LG(4)
    v(3) = -L2(2) - L2(3)
    v(4) = L2(2) + LG(2)*LG(4)
    v(5) = -L2(2)
    v(6) = LG(4)**2*(1.0_dp/2.0_dp)
    v(7) = LG(6)
    v(8) = L2(1) + LG(4)*LG(6)
    v(9) = -L2(1)
    v(10) = L3(1) + L3(5) + LG(6)**3*(-1.0_dp/6.0_dp) + LG(4)*LG(6)**2*(1.0_dp/2.0_dp)
    v(11) = -L3(1) + L2(1)*LG(4) + LG(4)**2*LG(6)*(1.0_dp/2.0_dp)
    v(12) = -L3(2) + L2(2)*LG(4) + LG(2)*LG(4)**2*(1.0_dp/2.0_dp)
    v(13) = L3(1) + L3(5) - L2(1)*LG(6) + LG(6)**3*(-1.0_dp/6.0_dp)
    v(14) = -D3(2) - D3(3) + L3(1) + L3(3) - L3(4) - L2(1)*LG(2) + LG(1)*LG(2)*LG(6) + LG(1)*LG(2)**2*(-1.0_dp/2.0_dp) + LG(1)**2*LG(6)*(-1.0_dp/2.0_dp) + LG(2)*LG(6)**2*(-1.0_dp/2.0_dp) + pi**2*LG(5)*(-1.0_dp/9.0_dp) + LG(6)**3*(1.0_dp/6.0_dp) + pi**2*LG(6)*(1.0_dp/18.0_dp) + pi**2*LG(2)*(1.0_dp/36.0_dp)
    v(15) = 2.0_dp*L3(1) - L2(1)*LG(4)
    v(16) = -D3(1) - D3(4) + L3(2) + L3(5) - L3(6) - L2(2)*LG(6) + LG(1)*LG(2)*LG(6) + LG(1)**2*LG(2)*(-1.0_dp/2.0_dp) + LG(2)**2*LG(6)*(-1.0_dp/2.0_dp) + LG(1)*LG(6)**2*(-1.0_dp/2.0_dp) + pi**2*LG(3)*(-1.0_dp/9.0_dp) + LG(2)**3*(1.0_dp/6.0_dp) + pi**2*LG(2)*(1.0_dp/18.0_dp) + pi**2*LG(6)*(1.0_dp/36.0_dp)
    v(17) = L3(2) + L3(3) - L2(2)*LG(2) + LG(2)**3*(-1.0_dp/6.0_dp)
    v(18) = -L3(1)
    v(19) = -L3(2)
    v(20) = -L2(1) - L2(3) + L2(4)
    v(21) = D3(1) + D3(4) - L2(1)*LG(6) + L2(2)*LG(6) + L2(4)*LG(6) - LG(1)*LG(2)*LG(6) + LG(2)**2*LG(6) + LG(2)*LG(6)**2*(-1.0_dp/2.0_dp) + LG(2)**3*(-1.0_dp/6.0_dp) + pi**2*LG(2)*(-1.0_dp/18.0_dp) + pi**2*LG(6)*(-1.0_dp/36.0_dp) + LG(1)**2*LG(2)*(1.0_dp/2.0_dp) + LG(1)*LG(6)**2*(1.0_dp/2.0_dp) + pi**2*LG(3)*(1.0_dp/9.0_dp)
    v(22) = -D3(1) + LG(1)**2*LG(2)*(-1.0_dp/2.0_dp) + LG(1)*LG(2)**2*(1.0_dp/2.0_dp) + pi**2*LG(2)*(1.0_dp/12.0_dp)
  end subroutine hpl_closed

  !-- sum_{n,j} c(n,j) t^n log(t)^j; coefficients from G(a,w;t) = int_0^t G(w;s)/(s-a) ds, built once
  subroutine hpl_series(t, v)
    real(dp), intent(in) :: t
    real(dp), intent(out) :: v(nhpl)
    real(dp) :: L, s(0:KL), tp
    integer :: i, k, n, j
    if (.not. built) call build()
    L = log(t)
    do i = 1, nhpl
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
  end subroutine hpl_series

  subroutine build()
    real(dp) :: a, g(0:NS, 0:KL), f(0:NS, 0:KL), fact
    integer :: k, n, j, i, ch
    do k = 1, nnode
       ch = node_child(k)
       if (ch == 0) then
          f = 0.0_dp; f(0,0) = 1.0_dp
       else
          f = c(:,:,ch)
       endif
       a = node_let(k)
       if (a /= 0.0_dp) then
          g(0,:) = -f(0,:)/a
          do n = 1, NS
             g(n,:) = (g(n-1,:) - f(n,:))/a
          enddo
       else
          g = 0.0_dp
          g(0:NS-1,:) = f(1:NS,:)
          if (any(f(0,:) /= 0.0_dp)) then   !-- all-zero word: log(t)^m/m!
             c(:,:,k) = 0.0_dp
             do j = 0, KL-1
                c(0, j+1, k) = f(0, j)/real(j+1, dp)
             enddo
             cycle
          endif
       endif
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
    built = .true.
  end subroutine build

end module mod_hpl
