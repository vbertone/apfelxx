!-- GENERATED from the analytic expressions of arXiv:2606.21702 (sqrtmast.m) -- do not edit by hand.
!-- threshold series of the square-root master T_q1, expansion in u = t_q around threshold t_q = 0,
!-- built once per z from the exact dT/dt of sqrtmast.m (weight <= 2 GPLs over (t - a)), power series with log(u) terms
! threshold series, generated -- do not edit
module mod_tq1_series
  use mod_types
  use mod_polylogs_real
  ! no matching
  implicit none
  private
  real(dp), parameter :: pi = 3.14159265358979323846264338327950288_dp
  public :: tq1s_ser, tq1s_u, tq1s_umax, tq1s_tau
  integer, parameter :: NS = 50, KS = 1
  logical, parameter :: ZERO_D0 = .false.
  integer, parameter :: NT = 17, NL = 9, NP = 0, IR1 = 0
  integer, parameter :: t_a(17) = [1,1,1,2,2,2,3,3,3,8,8,8,8,9,9,9,9]
  integer, parameter :: t_ty(17) = [1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1]
  integer, parameter :: t_i1(17) = [2,4,5,2,6,7,2,4,5,4,5,6,7,4,5,6,7]
  integer, parameter :: t_i2(17) = [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]
  integer, parameter :: p_b(0) = [integer ::]
  integer, parameter :: p_c(0) = [integer ::]
  real(dp), save :: zl = -1.0_dp, tau(0:NS,0:KS), s_sig, s_umax, s_res0, s_T0
contains
  ! hand-written part of the generated threshold-series modules (included). A series is s(0:NS,0:KS) = sum_n sum_k s(n,k) u^n log(u)^k.
  subroutine s_mul(a, b, c)
    real(dp), intent(in) :: a(0:NS,0:KS), b(0:NS,0:KS)
    real(dp), intent(out) :: c(0:NS,0:KS)
    integer :: n, m, k, j
    c = 0.0_dp
    do k = 0, KS
      do j = 0, KS
        do n = 0, NS
          if (a(n,k) == 0.0_dp) cycle
          if (k + j > KS) then
            if (any(b(:,j) /= 0.0_dp)) stop 'series: log power overflow'
            cycle
          end if
          do m = 0, NS - n
            c(n+m,k+j) = c(n+m,k+j) + a(n,k)*b(m,j)
          end do
        end do
      end do
    end do
  end subroutine s_mul
  ! c = int_0^u a(u') du' ;  int u^n L^k = u^(n+1) sum_j (-1)^j k!/(k-j)! L^(k-j)/(n+1)^(j+1)
  subroutine s_int(a, c)
    real(dp), intent(in) :: a(0:NS,0:KS)
    real(dp), intent(out) :: c(0:NS,0:KS)
    integer :: n, k, j
    real(dp) :: f, np1
    c = 0.0_dp
    do n = 0, NS - 1
      np1 = real(n + 1, dp)
      do k = 0, KS
        if (a(n,k) == 0.0_dp) cycle
        f = 1.0_dp
        do j = 0, k
          c(n+1,k-j) = c(n+1,k-j) + (-1)**j*f*a(n,k)/np1**(j+1)
          f = f*real(k - j, dp)
        end do
      end do
    end do
  end subroutine s_int
  ! engine, t = t0 + sig*u: cf = coefficients c_j(z), dra = t0 - a, kap = G(a; t0), g2c = G(b, c; t0) of the pairs
  subroutine ser_engine(cf, dra, kap, g2c)
    real(dp), intent(in) :: cf(NT), dra(NL), kap(NL), g2c(NP)
    real(dp) :: S1(0:NS,0:KS,NL), SI(0:NS,0:KS,NL), PW(0:NS,0:KS,NP), A(0:NS,0:KS,NL), w(0:NS,0:KS), w2(0:NS,0:KS), D(0:NS,0:KS)
    real(dp) :: rho, sig, scale
    integer :: i, j, n, ip
    logical :: used(NL)
    sig = s_sig
    s_umax = huge(1.0_dp)
    S1 = 0.0_dp; SI = 0.0_dp
    do i = 1, NL
      if (i == IR1) then
        S1(0,1,i) = 1.0_dp                       ! G(t0; t) = log(1 - t/t0) = log u  (sig = -t0)
      else
        rho = -sig/dra(i)
        s_umax = min(s_umax, 0.45_dp*abs(dra(i)/sig))
        S1(0,0,i) = kap(i)
        do n = 1, NS; S1(n,0,i) = -rho**n/real(n, dp); end do     ! log(1 - rho u)
        do n = 0, NS; SI(n,0,i) = rho**n/dra(i); end do           ! 1/(t - a) = 1/(dra + sig u)
      end if
    end do
    do ip = 1, NP                                   ! G(b, c; t) = G(b, c; t0) + sig int_0^u G(c) /(t - b)
      call s_mul(S1(:,:,p_c(ip)), SI(:,:,p_b(ip)), w)
      call s_int(w, w2)
      PW(:,:,ip) = sig*w2
      PW(0,0,ip) = PW(0,0,ip) + g2c(ip)
    end do
    A = 0.0_dp; used = .false.
    scale = 0.0_dp
    do j = 1, NT
      select case (t_ty(j))
      case (0); w = 0.0_dp; w(0,0) = 1.0_dp
      case (1); w = S1(:,:,t_i1(j))
      case (2); w = PW(:,:,t_i1(j))
      case (4)                                     ! G(t0, t0; t) = log(u)^2/2  (sig = -t0)
        if (KS < 2) stop 'series: log^2 rest needs KS >= 2'
        w = 0.0_dp; w(0,min(2,KS)) = 0.5_dp
      case (3)                                     ! G(t0, c; t) = G(t0; t) G(c; t) - G(c, t0; t)
        if (IR1 == 0) stop 'series: rest starting with t0 but t0 is not a letter'
        call s_mul(S1(:,:,IR1), S1(:,:,t_i1(j)), w)
        w = w - PW(:,:,t_i2(j))
      end select
      A(:,:,t_a(j)) = A(:,:,t_a(j)) + cf(j)*w
      used(t_a(j)) = .true.
      scale = max(scale, abs(cf(j))*maxval(abs(w(0,:)))/dra(t_a(j)))
    end do
    D = 0.0_dp
    do i = 1, NL
      if (.not. used(i)) cycle
      call s_mul(SI(:,:,i), A(:,:,i), w)
      D = D + w
    end do
    D = sig*D                                      ! dT/du = sig dT/dt
    s_res0 = maxval(abs(D(0,:)))/max(scale, tiny(1.0_dp))   ! relative size of the u^0 terms of dT/du
    if (ZERO_D0) D(0,:) = 0.0_dp                   ! they vanish analytically (T ~ u^2), checked in the generator notes
    call s_int(D, tau)
    tau(0,0) = tau(0,0) + s_T0
  end subroutine ser_engine
  function ser_umax(z) result(um)
    real(dp), intent(in) :: z
    real(dp) :: um
    if (z /= zl) then; call ser_build(z); zl = z; end if
    um = s_umax
  end function ser_umax
  function ser_eval(yr, z) result(res)
    real(dp), intent(in) :: yr, z
    real(dp) :: res
    if (z /= zl) then; call ser_build(z); zl = z; end if
    res = ser_poly(ser_u(yr, z))
  end function ser_eval
  ! T(t0) + sum tau(n,k) u^n log(u)^k (tau(0,0) holds T(t0))
  function ser_poly(u) result(res)
    real(dp), intent(in) :: u
    real(dp) :: res, L, pk
    integer :: n, k
    L = log(u)
    res = 0.0_dp
    do k = KS, 0, -1
      pk = 0.0_dp
      do n = NS, 1, -1; pk = pk*u + tau(n,k); end do
      res = res*L + pk*u + tau(0,k)
    end do
  end function ser_poly
  ! yr with ser_u(yr, z) = u (ser_u increases with yr)
  function ser_yr(u, z) result(yr)
    real(dp), intent(in) :: u, z
    real(dp) :: yr, lo, hi
    integer :: it
    lo = 0.0_dp; hi = 1.0_dp
    do it = 1, 80
      yr = 0.5_dp*(lo + hi)
      if (ser_u(yr, z) < u) then; lo = yr; else; hi = yr; end if
    end do
    yr = 0.5_dp*(lo + hi)
  end function ser_yr
  subroutine ser_tau(z, t, r0)
    real(dp), intent(in) :: z
    real(dp), intent(out) :: t(0:NS,0:KS), r0
    if (z /= zl) then; call ser_build(z); zl = z; end if
    t = tau; r0 = s_res0
  end subroutine ser_tau
  subroutine ser_build(z)
    real(dp), intent(in) :: z
    real(dp) :: R1, R11, R14, R16, dd(118), LG(1), F2(1)
    real(dp) :: cf(17), dra(9), kap(9), g2c(0)
    R1 = sqrt(1.0_dp + z)
    R11 = sqrt(z)
    R14 = sqrt(1.0_dp + 9.0_dp*z)
    R16 = sqrt(1.0_dp + 8.0_dp*z + 4.0_dp*z**2)
    dd(93) = R1*R14 + 3.0_dp*(1 + z)
    dd(95) = 1.0_dp + R1*R14 + 3.0_dp*z
    dd(97) = 1.0_dp + R1*(2*R11 + R14) + z
    dd(99) = 1.0_dp + z + (R1*(1 + 5.0_dp*z))/(2*R11 + R14)
    dd(102) = R1*R14 + R16 + z
    dd(104) = (-2.0_dp*R16*z - 2.0_dp*z*(1 + 2.0_dp*z))/(-(R1*R14) + (-1.0_dp - 8.0_dp*z - 3.0_dp*z**2)/(R16 + z))
    dd(107) = 1.0_dp + R1*R14 + z
    dd(112) = (8*z*(1 + z))/(1 + R1*R14 + z)
    dd(118) = (R1*R14*(1 + 2.0_dp*z) + (1 + z)*(1 + 6.0_dp*z))/(1 + 2.0_dp*z)
    cf(1) = -12.0_dp
    cf(2) = 12.0_dp
    cf(3) = 12.0_dp
    cf(4) = 12.0_dp
    cf(5) = -12.0_dp
    cf(6) = -12.0_dp
    cf(7) = 12.0_dp
    cf(8) = -12.0_dp
    cf(9) = -12.0_dp
    cf(10) = 4.0_dp
    cf(11) = 4.0_dp
    cf(12) = -4.0_dp
    cf(13) = -4.0_dp
    cf(14) = -4.0_dp
    cf(15) = -4.0_dp
    cf(16) = 4.0_dp
    cf(17) = 4.0_dp
    dra(1) = dd(93)
    dra(2) = dd(95)
    dra(3) = dd(107)
    dra(4) = dd(97)
    dra(5) = dd(99)
    dra(6) = dd(102)
    dra(7) = dd(104)
    dra(8) = dd(112)
    dra(9) = dd(118)
    kap(1) = 0.0_dp
    kap(2) = 0.0_dp
    kap(3) = 0.0_dp
    kap(4) = 0.0_dp
    kap(5) = 0.0_dp
    kap(6) = 0.0_dp
    kap(7) = 0.0_dp
    kap(8) = 0.0_dp
    kap(9) = 0.0_dp
    s_sig = 1.0_dp; s_T0 = 0.0_dp
    call ser_engine(cf, dra, kap, g2c)
  end subroutine ser_build
  function ser_u(yr, z) result(u)
    real(dp), intent(in) :: yr, z
    real(dp) :: u, xr, xn
    xr = 1.0_dp - yr; xn = xr/(1.0_dp + z)
    u = 2.0_dp*yr*(1.0_dp + z)*(1.0_dp + 3.0_dp*z + sqrt((1.0_dp + z)*(1.0_dp + 9.0_dp*z)))/((1.0_dp + z)*4.0_dp*xn*z*(1.0_dp + xn + xn*z)/(sqrt(1.0_dp + 4.0_dp*xn*z*(1.0_dp + xn + xn*z)) + 1.0_dp) + xr*(1.0_dp + z + sqrt((1.0_dp + z)*(1.0_dp + 9.0_dp*z))))
  end function ser_u
  function tq1s_ser(yr, z) result(r)
    real(dp), intent(in) :: yr, z
    real(dp) :: r
    r = ser_eval(yr, z)
  end function tq1s_ser
  function tq1s_u(yr, z) result(r)
    real(dp), intent(in) :: yr, z
    real(dp) :: r
    r = ser_u(yr, z)
  end function tq1s_u
  function tq1s_umax(z) result(r)
    real(dp), intent(in) :: z
    real(dp) :: r
    r = ser_umax(z)
  end function tq1s_umax
  subroutine tq1s_tau(z, t, r0)
    real(dp), intent(in) :: z
    real(dp), intent(out) :: t(0:NS,0:KS), r0
    call ser_tau(z, t, r0)
  end subroutine tq1s_tau
end module mod_tq1_series