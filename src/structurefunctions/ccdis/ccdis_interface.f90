! C interface to the O(as^2) massive charged-current coefficient
! functions of arXiv:2606.21702 as implemented in the code
! ccdis-massive-nnlo (https://github.com/martinlink00/ccdis-massive-nnlo).
!
! Conventions:
!  - expansion in as/(2pi), muR = muF = Q;
!  - xr is the partonic variable rescaled by (1 + n^2 z), with z = m^2/Q^2
!    and n the number of heavy quarks in the final state;
!  - the F3 coefficient functions include the factor 1/(1 + n^2 z), as
!    appropriate for xF3;
!  - contrary to the paper, that uses as with nf + 1 active flavours, as
!    runs here with nf active flavours, consistently with the PDFs. This
!    amounts to subtracting K1*c^(1), with K1 = 2/3 TR log(z), and
!    cancels all of the terms proportional to nh but those in the
!    delta-function terms and in the 2- and 3-heavy-quark channels.
module ccdis_interface
  use, intrinsic :: iso_c_binding
  use mod_types
  use mod_consts_dp
  use mod_params
  use mod_gpls
  use mod_cis_nlo_1
  use mod_cis_nnlo_0
  use mod_cis_nnlo_1
  use mod_cis_nnlo_2
  use mod_cis_nnlo_3
  implicit none
  private
contains

  !-- Regular terms: first index F2, FL, F3; second index quark
  !-- non-singlet, antiquark non-singlet, pure-singlet, gluon.
  subroutine ccdis_regular_1m(nfl, xr, z, res) bind(C, name='ccdis_regular_1m')
    integer(c_int), value :: nfl
    real(c_double), value :: xr, z
    real(c_double), intent(out) :: res(3,4)
    real(dp) :: GPLs(nGPLs), LL(1), c2(3,1), cL(3,1), c3(3,1), nn
    LL = zero
    nn = nfl
    call get_GPLs(2, 1, xr, z, GPLs)
    call ci_q_1_nnlo_ns_C(1, nn, zero, LL, GPLs, c2, cL, c3)
    res(:,1) = [c2(3,1), cL(3,1), c3(3,1)]
    call ci_q_1_nnlo_ns_Cb(1, nn, zero, LL, GPLs, c2, cL, c3)
    res(:,2) = [c2(3,1), cL(3,1), c3(3,1)]
    call ci_q_1_nnlo_ps_C(1, nn, zero, LL, GPLs, c2, cL, c3)
    res(:,3) = [c2(3,1), cL(3,1), c3(3,1)]
    call ci_g_1_nnlo(1, nn, zero, 1, LL, GPLs, c2, cL, c3)
    res(:,4) = [c2(3,1), cL(3,1), c3(3,1)]
  end subroutine ccdis_regular_1m

  !-- Two heavy quarks in the final state (regular only)
  subroutine ccdis_regular_2m(nfl, xr, z, res) bind(C, name='ccdis_regular_2m')
    integer(c_int), value :: nfl
    real(c_double), value :: xr, z
    real(c_double), intent(out) :: res(3)
    real(dp) :: GPLs(nGPLs), LL(1), c2(3,1), cL(3,1), c3(3,1), nn
    LL = zero
    nn = nfl
    call get_GPLs(2, 2, xr, z, GPLs)
    call ci_q_2_nnlo_CCb(1, nn, one, LL, GPLs, c2, cL, c3)
    res = [c2(3,1), cL(3,1), c3(3,1)]
  end subroutine ccdis_regular_2m

  !-- Three heavy quarks in the final state (regular only). Reliable
  !-- only for z <= 0.09.
  subroutine ccdis_regular_3m(nfl, xr, z, res) bind(C, name='ccdis_regular_3m')
    integer(c_int), value :: nfl
    real(c_double), value :: xr, z
    real(c_double), intent(out) :: res(3)
    real(dp) :: LL(1), c2(3,1), cL(3,1), c3(3,1), nn
    LL = zero
    nn = nfl
    call ci_q_3_nnlo_CCCb(xr, z, 1, nn, one, LL, c2, cL, c3)
    res = [c2(3,1), cL(3,1), c3(3,1)]
  end subroutine ccdis_regular_3m

  !-- Coefficients of the plus distributions [log^k(1-xr)/(1-xr)]_+, k =
  !-- 0,...,3, and of delta(1-xr) of the quark non-singlet channel with
  !-- one heavy quark (plus and delta1), and coefficient of delta(1-x) of
  !-- the massless transitions with a virtual heavy-quark loop (delta0).
  subroutine ccdis_singular(nfl, z, plus, delta1, delta0) bind(C, name='ccdis_singular')
    integer(c_int), value :: nfl
    real(c_double), value :: z
    real(c_double), intent(out) :: plus(3,0:3), delta1(3), delta0(3)
    real(dp), parameter :: yr(0:3) = [0.6_dp, 0.2_dp, 0.03_dp, 0.002_dp]
    real(dp) :: GPLs(nGPLs), LL(1), c2(3,1), cL(3,1), c3(3,1), nn, K1, L(0:3), v(3,0:3), p(0:3)
    integer :: i, j, k, m
    LL = zero
    nn = nfl
    K1 = two/three*tr_col*log(z)
    do i = 0, 3
       call get_GPLs(2, 1, one - yr(i), z, GPLs)
       call ci_q_1_nnlo_ns_C(1, nn, zero, LL, GPLs, c2, cL, c3)
       L(i) = log(yr(i))
       v(:,i) = yr(i)*[c2(2,1), cL(2,1), c3(2,1)]
    enddo
    !-- cubic polynomial in log(1-xr) through the four points
    plus = zero
    do i = 0, 3
       p = [one, zero, zero, zero]
       k = 0
       do j = 0, 3
          if (j == i) cycle
          k = k+1
          do m = k, 1, -1
             p(m) = (p(m-1) - L(j)*p(m))/(L(i) - L(j))
          enddo
          p(0) = -L(j)*p(0)/(L(i) - L(j))
       enddo
       do m = 0, 3
          plus(:,m) = plus(:,m) + v(:,i)*p(m)
       enddo
    enddo
    call ci_q_1_nnlo_ns_C(1, nn, one, LL, GPLs, c2, cL, c3)
    delta1 = [c2(1,1), cL(1,1), c3(1,1)]
    call get_GPLs(1, 1, half, z, GPLs)
    call ci_q_1_nlo(1, LL, GPLs, c2, cL, c3)
    delta1 = delta1 - K1*[c2(1,1), cL(1,1), c3(1,1)]
    call get_GPLs(2, 0, half, z, GPLs)
    call ci_q_0_nnlo_HQ_ns(1, nn, one, LL, GPLs, c2, cL, c3)
    !-- massless O(as) delta term: CF*(-9/2 - 2*zeta2) for F2 and F3
    delta0 = [c2(1,1), cL(1,1), c3(1,1)] + K1*Cf_col*(4.5_dp + two*zeta2)*[one, zero, one]
  end subroutine ccdis_singular
end module ccdis_interface
