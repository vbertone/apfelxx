!-- GENERATED from the analytic expressions of arXiv:2606.21702 (sqrtmast.m) -- do not edit by hand.
!-- threshold series of the square-root master T_g1, expansion in u = 1 - t_g1/R1 around threshold (T_g1 ~ u^2),
!-- built once per z from the exact dT/dt of sqrtmast.m (weight <= 2 GPLs over (t - a)), power series with log(u) terms
! threshold series, generated -- do not edit
module mod_tg1_series
  use mod_types
  use mod_polylogs_real
  ! no matching
  implicit none
  private
  real(dp), parameter :: pi = 3.14159265358979323846264338327950288_dp
  public :: tg1s_ser, tg1s_u, tg1s_umax, tg1s_tau
  integer, parameter :: NS = 50, KS = 1
  logical, parameter :: ZERO_D0 = .true.
  integer, parameter :: NT = 100, NL = 9, NP = 27, IR1 = 4
  integer, parameter :: t_a(100) = [1,2,5,1,1,1,1,1,1,1,2,2,2,2,2,2,2,5,5,5,5,5,5,5,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5]
  integer, parameter :: t_ty(100) = [0,0,0,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,2,2,2,2,2,2,2,2,2,2,2,2,3,3,3,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,3,3,3,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,3,3,3,2,2,2,2,2,2,2,2,2,2]
  integer, parameter :: t_i1(100) = [0,0,0,1,2,3,4,5,6,7,1,2,3,4,5,6,7,1,2,3,4,5,6,7,2,4,5,6,7,8,9,10,11,12,13,14,1,8,9,15,16,17,18,19,20,21,22,23,24,25,1,2,4,5,6,8,9,10,11,12,13,14,1,8,9,16,17,18,19,20,21,22,23,24,25,1,2,4,5,6,8,9,10,11,12,13,14,1,8,9,16,17,18,19,20,21,22,23,24,25]
  integer, parameter :: t_i2(100) = [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,3,26,27,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,3,26,27,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,3,26,27,0,0,0,0,0,0,0,0,0,0]
  integer, parameter :: p_b(27) = [1,1,1,1,1,1,2,2,2,2,2,3,3,3,5,5,5,5,5,6,6,6,7,7,7,8,9]
  integer, parameter :: p_c(27) = [1,2,4,5,8,9,1,2,5,8,9,1,8,9,1,2,5,8,9,1,2,5,1,2,5,4,4]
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
    real(dp) :: R1, R11, R15, dd(37), LG(1), F2(194)
    real(dp) :: cf(100), dra(9), kap(9), g2c(27)
    R1 = sqrt(1.0_dp + z)
    R11 = sqrt(z)
    R15 = sqrt(4.0_dp + z**2)
    dd(1) = 1.0_dp + R1
    dd(2) = 1.0_dp
    dd(4) = R1
    dd(6) = 1.0_dp + R1 + z
    dd(7) = 1.0_dp + z
    dd(9) = (2*R1 - (4*(1 + z)**2)/(-(R15*(1 + z)) - z*(1 + z)))*(1.0_dp/2.0_dp)
    dd(10) = (-2.0_dp*(1 + z)**2)/(-(R15*(1 + z)) - z*(1 + z))
    dd(11) = ((2*R15*z*(1 + z)**2 + 2.0_dp*z*(1 + z)*(2 + z + z**2))*(1.0_dp/2.0_dp))/(2*R1 + R15*(1 + z) + z*(1 + z))
    dd(12) = (R15*(1 + z) + z*(1 + z))*(1.0_dp/2.0_dp)
    dd(13) = -(z/(-1.0_dp - R1))
    dd(14) = R1
    dd(15) = z
    dd(16) = R1*R11 + z
    dd(17) = 1.0_dp + R1*R11 + z
    dd(18) = -(z/(-(R1*R11) - z))
    dd(19) = (1 + z)/(1 + R1*R11 + z)
    dd(20) = (z*(1 + z))/(1 + R1 + z)
    dd(21) = R1*R11
    dd(22) = R1*R11
    dd(23) = (-2.0_dp*z)/(-2.0_dp - z - z**2 - R15*(1 + z))
    dd(24) = (-8.0_dp*z**3*(1 + z)**2)/((2*R15*z*(1 + z)**2 + 2.0_dp*z*(1 + z)*(2 + z + z**2))*(-2.0_dp*R1 - (4*(1 + z)**2)/(-(R15*(-1.0_dp - z)) + z*(1 + z))))
    dd(25) = (2*z*(1 + z)**2)/(-(R15*(-1.0_dp - z)) + (1 + z)*(2 + z))
    dd(26) = (2 + z + z**2 + R15*(1 + z))*(1.0_dp/2.0_dp)
    dd(27) = (2*R1 + R15*(1 + z) + z*(1 + z))*(1.0_dp/2.0_dp)
    dd(28) = (R15*(1 + z) + (1 + z)*(2 + z))*(1.0_dp/2.0_dp)
    dd(32) = R1 - (1 + z)/(-1.0_dp - R1*R11 - z)
    dd(35) = 1.0_dp + R1*(1 + R11) + z
    dd(37) = 2.0_dp*R1
    F2(1) = li2r(dd(2)/dd(1))
    F2(2) = li2r(-(dd(2)/dd(4)))
    F2(3) = li2r(dd(4)/dd(1))
    F2(4) = li2r(-(dd(4)/dd(2)))
    F2(5) = li2r(dd(1)/dd(6))
    F2(6) = li2r(dd(4)/dd(6))
    F2(7) = li2r(dd(2)/dd(7))
    F2(8) = li2r(-(dd(4)/dd(7)))
    F2(9) = li2r((dd(2)*dd(6))/(dd(1)*dd(7)))
    F2(10) = li2r(-(dd(7)/dd(4)))
    F2(11) = li2r(dd(7)/dd(6))
    F2(12) = li2r(dd(1)/dd(9))
    F2(13) = li2r(dd(4)/dd(9))
    F2(14) = li2r(dd(2)/dd(10))
    F2(15) = li2r(-(dd(4)/dd(10)))
    F2(16) = li2r((dd(2)*dd(9))/(dd(1)*dd(10)))
    F2(17) = li2r(-(dd(10)/dd(4)))
    F2(18) = li2r(dd(10)/dd(7))
    F2(19) = li2r(dd(10)/dd(9))
    F2(20) = li2r((dd(6)*dd(10))/(dd(7)*dd(9)))
    F2(21) = li2r(-(dd(1)/dd(11)))
    F2(22) = li2r(-(dd(4)/dd(11)))
    F2(23) = li2r(-(dd(6)/dd(11)))
    F2(24) = li2r(-(dd(2)/dd(12)))
    F2(25) = li2r(dd(4)/dd(12))
    F2(26) = li2r(-(dd(7)/dd(12)))
    F2(27) = li2r(dd(11)/dd(12))
    F2(28) = li2r((dd(2)*dd(11))/(dd(1)*dd(12)))
    F2(29) = li2r((dd(7)*dd(11))/(dd(6)*dd(12)))
    F2(30) = li2r(-(dd(12)/dd(2)))
    F2(31) = li2r(-(dd(12)/dd(7)))
    F2(32) = li2r(-(dd(1)/dd(13)))
    F2(33) = li2r(-(dd(2)/dd(13)))
    F2(34) = li2r(-(dd(13)/dd(1)))
    F2(35) = li2r(-(dd(13)/dd(2)))
    F2(36) = li2r(dd(2)/dd(14))
    F2(37) = li2r(-(dd(4)/dd(14)))
    F2(38) = li2r(dd(10)/dd(14))
    F2(39) = li2r(-(dd(12)/dd(14)))
    F2(40) = li2r(dd(13)/dd(14))
    F2(41) = li2r((dd(4)*dd(13))/(dd(1)*dd(14)))
    F2(42) = li2r(-(dd(14)/dd(4)))
    F2(43) = li2r(-(dd(14)/dd(12)))
    F2(44) = li2r(-(dd(1)/dd(15)))
    F2(45) = li2r(-(dd(2)/dd(15)))
    F2(46) = li2r(-((dd(2)*dd(6))/(dd(4)*dd(15))))
    F2(47) = li2r(dd(13)/dd(15))
    F2(48) = li2r(-(dd(15)/dd(1)))
    F2(49) = li2r(-(dd(15)/dd(2)))
    F2(50) = li2r(dd(15)/dd(6))
    F2(51) = li2r(-((dd(4)*dd(15))/(dd(2)*dd(6))))
    F2(52) = li2r(dd(15)/dd(7))
    F2(53) = li2r(-(dd(1)/dd(16)))
    F2(54) = li2r(-(dd(2)/dd(16)))
    F2(55) = li2r(dd(15)/dd(16))
    F2(56) = li2r(-(dd(16)/dd(1)))
    F2(57) = li2r(-(dd(16)/dd(2)))
    F2(58) = li2r(dd(2)/dd(17))
    F2(59) = li2r(-(dd(4)/dd(17)))
    F2(60) = li2r(dd(7)/dd(17))
    F2(61) = li2r(dd(16)/dd(17))
    F2(62) = li2r((dd(4)*dd(16))/(dd(1)*dd(17)))
    F2(63) = li2r(-(dd(17)/dd(4)))
    F2(64) = li2r((dd(15)*dd(17))/(dd(7)*dd(16)))
    F2(65) = li2r(-(dd(15)/dd(18)))
    F2(66) = li2r(dd(18)/dd(1))
    F2(67) = li2r(dd(18)/dd(2))
    F2(68) = li2r(-(dd(18)/dd(15)))
    F2(69) = li2r(-(dd(4)/dd(19)))
    F2(70) = li2r(-(dd(18)/dd(19)))
    F2(71) = li2r(-((dd(4)*dd(18))/(dd(1)*dd(19))))
    F2(72) = li2r(dd(19)/dd(2))
    F2(73) = li2r(-(dd(19)/dd(4)))
    F2(74) = li2r(dd(19)/dd(7))
    F2(75) = li2r(-(dd(19)/dd(18)))
    F2(76) = li2r(-((dd(1)*dd(19))/(dd(4)*dd(18))))
    F2(77) = li2r(-((dd(15)*dd(19))/(dd(7)*dd(18))))
    F2(78) = li2r(-(dd(13)/dd(20)))
    F2(79) = li2r(-(dd(14)/dd(20)))
    F2(80) = li2r(dd(20)/dd(6))
    F2(81) = li2r(-(dd(20)/dd(13)))
    F2(82) = li2r(-((dd(2)*dd(20))/(dd(7)*dd(13))))
    F2(83) = li2r(-(dd(20)/dd(14)))
    F2(84) = li2r(-(dd(6)/dd(21)))
    F2(85) = li2r(-(dd(7)/dd(21)))
    F2(86) = li2r(-(dd(15)/dd(21)))
    F2(87) = li2r(-((dd(15)*dd(17))/(dd(2)*dd(21))))
    F2(88) = li2r(-(dd(21)/dd(6)))
    F2(89) = li2r(-(dd(21)/dd(7)))
    F2(90) = li2r(-(dd(21)/dd(15)))
    F2(91) = li2r(dd(21)/dd(16))
    F2(92) = li2r((dd(2)*dd(21))/(dd(7)*dd(16)))
    F2(93) = li2r(dd(21)/dd(17))
    F2(94) = li2r((dd(4)*dd(21))/(dd(6)*dd(17)))
    F2(95) = li2r(dd(15)/dd(22))
    F2(96) = li2r(dd(18)/dd(22))
    F2(97) = li2r((dd(7)*dd(18))/(dd(2)*dd(22)))
    F2(98) = li2r(-(dd(19)/dd(22)))
    F2(99) = li2r(-((dd(6)*dd(19))/(dd(4)*dd(22))))
    F2(100) = li2r((dd(15)*dd(19))/(dd(2)*dd(22)))
    F2(101) = li2r(dd(22)/dd(6))
    F2(102) = li2r(dd(22)/dd(7))
    F2(103) = li2r(-(dd(22)/dd(19)))
    F2(104) = li2r(-((dd(4)*dd(22))/(dd(6)*dd(19))))
    F2(105) = li2r(-(dd(1)/dd(23)))
    F2(106) = li2r(-(dd(2)/dd(23)))
    F2(107) = li2r(-((dd(2)*dd(9))/(dd(4)*dd(23))))
    F2(108) = li2r(-(dd(23)/dd(1)))
    F2(109) = li2r(-(dd(23)/dd(2)))
    F2(110) = li2r(dd(23)/dd(9))
    F2(111) = li2r(-((dd(4)*dd(23))/(dd(2)*dd(9))))
    F2(112) = li2r(dd(23)/dd(10))
    F2(113) = li2r((dd(14)*dd(23))/(dd(10)*dd(13)))
    F2(114) = li2r(dd(23)/dd(15))
    F2(115) = li2r((dd(7)*dd(23))/(dd(10)*dd(15)))
    F2(116) = li2r(-(dd(9)/dd(24)))
    F2(117) = li2r(-(dd(10)/dd(24)))
    F2(118) = li2r(-(dd(20)/dd(24)))
    F2(119) = li2r(-((dd(10)*dd(20))/(dd(7)*dd(24))))
    F2(120) = li2r(-(dd(23)/dd(24)))
    F2(121) = li2r(-((dd(14)*dd(23))/(dd(2)*dd(24))))
    F2(122) = li2r(-(dd(24)/dd(9)))
    F2(123) = li2r(-(dd(24)/dd(10)))
    F2(124) = li2r(dd(24)/dd(13))
    F2(125) = li2r(dd(24)/dd(14))
    F2(126) = li2r((dd(4)*dd(24))/(dd(9)*dd(14)))
    F2(127) = li2r(-(dd(24)/dd(20)))
    F2(128) = li2r(-(dd(24)/dd(23)))
    F2(129) = li2r(-(dd(9)/dd(25)))
    F2(130) = li2r(-(dd(10)/dd(25)))
    F2(131) = li2r(-(dd(23)/dd(25)))
    F2(132) = li2r(-((dd(7)*dd(23))/(dd(2)*dd(25))))
    F2(133) = li2r(dd(24)/dd(25))
    F2(134) = li2r(dd(25)/dd(6))
    F2(135) = li2r(dd(25)/dd(7))
    F2(136) = li2r(-(dd(25)/dd(9)))
    F2(137) = li2r((dd(4)*dd(25))/(dd(7)*dd(9)))
    F2(138) = li2r(-(dd(25)/dd(10)))
    F2(139) = li2r(dd(25)/dd(15))
    F2(140) = li2r((dd(2)*dd(25))/(dd(10)*dd(15)))
    F2(141) = li2r(-(dd(25)/dd(23)))
    F2(142) = li2r(dd(1)/dd(26))
    F2(143) = li2r(dd(2)/dd(26))
    F2(144) = li2r(dd(11)/dd(26))
    F2(145) = li2r(dd(12)/dd(26))
    F2(146) = li2r(-(dd(13)/dd(26)))
    F2(147) = li2r((dd(12)*dd(13))/(dd(14)*dd(26)))
    F2(148) = li2r(-(dd(15)/dd(26)))
    F2(149) = li2r((dd(12)*dd(15))/(dd(7)*dd(26)))
    F2(150) = li2r(-((dd(4)*dd(26))/(dd(2)*dd(11))))
    F2(151) = li2r(-(dd(26)/dd(15)))
    F2(152) = li2r(dd(11)/dd(27))
    F2(153) = li2r(dd(12)/dd(27))
    F2(154) = li2r(-((dd(12)*dd(13))/(dd(2)*dd(27))))
    F2(155) = li2r(dd(14)/dd(27))
    F2(156) = li2r(-(dd(20)/dd(27)))
    F2(157) = li2r((dd(12)*dd(20))/(dd(7)*dd(27)))
    F2(158) = li2r(dd(26)/dd(27))
    F2(159) = li2r(-((dd(4)*dd(27))/(dd(11)*dd(14))))
    F2(160) = li2r(-(dd(27)/dd(20)))
    F2(161) = li2r((dd(2)*dd(27))/(dd(14)*dd(26)))
    F2(162) = li2r(dd(6)/dd(28))
    F2(163) = li2r(dd(7)/dd(28))
    F2(164) = li2r(dd(11)/dd(28))
    F2(165) = li2r(dd(12)/dd(28))
    F2(166) = li2r(dd(15)/dd(28))
    F2(167) = li2r(-((dd(12)*dd(15))/(dd(2)*dd(28))))
    F2(168) = li2r(dd(20)/dd(28))
    F2(169) = li2r(dd(26)/dd(28))
    F2(170) = li2r(dd(27)/dd(28))
    F2(171) = li2r(-((dd(4)*dd(28))/(dd(7)*dd(11))))
    F2(172) = li2r(-((dd(2)*dd(28))/(dd(12)*dd(15))))
    F2(173) = li2r(-((dd(14)*dd(28))/(dd(12)*dd(20))))
    F2(174) = li2r((dd(2)*dd(28))/(dd(7)*dd(26)))
    F2(175) = li2r(-(dd(18)/dd(32)))
    F2(176) = li2r(dd(19)/dd(32))
    F2(177) = li2r((dd(1)*dd(19))/(dd(2)*dd(32)))
    F2(178) = li2r((dd(6)*dd(19))/(dd(7)*dd(32)))
    F2(179) = li2r(-(dd(22)/dd(32)))
    F2(180) = li2r(dd(32)/dd(1))
    F2(181) = li2r(dd(32)/dd(6))
    F2(182) = li2r(-(dd(32)/dd(18)))
    F2(183) = li2r(-(dd(32)/dd(22)))
    F2(184) = li2r(dd(16)/dd(35))
    F2(185) = li2r(dd(17)/dd(35))
    F2(186) = li2r(dd(21)/dd(35))
    F2(187) = li2r(dd(13)/dd(37))
    F2(188) = li2r(dd(14)/dd(37))
    F2(189) = li2r((dd(11)*dd(14))/(dd(12)*dd(37)))
    F2(190) = li2r(-(dd(20)/dd(37)))
    F2(191) = li2r(dd(24)/dd(37))
    F2(192) = li2r(-(dd(37)/dd(11)))
    F2(193) = li2r(-(dd(37)/dd(20)))
    F2(194) = li2r(dd(37)/dd(27))
    cf(1) = -2.0_dp*F2(4) + 10.0_dp*F2(8) - 8.0_dp*F2(59) - 8.0_dp*F2(69) - 5.0_dp*Log(dd(4))**2 + 12.0_dp*(F2(4) + Log(dd(1)/dd(2))*Log(dd(4))) - 5.0_dp*Log(dd(6)/dd(7))**2 - 10.0_dp*(F2(8) + Log(dd(4))*Log(dd(6)/dd(7))) - 2.0_dp*(F2(15) + Log(dd(4))*Log(dd(9)/dd(10))) - 2.0_dp*(F2(25) + Log(dd(4))*Log(dd(11)/dd(12))) - 4.0_dp*(-F2(32) + F2(33) + Log(dd(1)/dd(2))*Log(dd(13)/dd(14))) + 12.0_dp*(-F2(44) + F2(45) + Log(dd(1)/dd(2))*Log(dd(15)/dd(7))) - 8.0_dp*(-F2(53) + F2(54) + Log(dd(1)/dd(2))*Log(dd(16)/dd(17))) + 8.0_dp*(-F2(84) + F2(85) + Log(dd(6)/dd(7))*Log(dd(21)/dd(17))) + 4.0_dp* &
      & (-F2(116) + F2(117) + Log(dd(9)/dd(10))*Log(dd(24)/dd(14))) - 2.0_dp*(-F2(129) + F2(130) + Log(dd(9)/dd(10))*Log(dd(25)/dd(7))) - 2.0_dp*(-F2(144) + F2(145) + Log(dd(11)/dd(12))*Log(dd(26)/dd(2))) + 4.0_dp*(-F2(152) + F2(153) + Log(dd(11)/dd(12))*Log(dd(27)/dd(14))) - 2.0_dp*(-F2(164) + F2(165) + Log(dd(11)/dd(12))*Log(dd(28)/dd(7))) - 4.0_dp*(F2(1) + Log(dd(1)/dd(2))*Log(dd(1)/dd(4)) + pi**2*(-1.0_dp/6.0_dp)) + 4.0_dp*(F2(19) + Log(dd(9)/dd(4))*Log(dd(9)/dd(10)) + pi**2*(-1.0_dp/6.0_dp)) + 2.0_dp*(F2(50) - F2(52) + Log(dd(6)/dd(7))*Log(dd(15)/dd(2)) + (Log(dd(6)/dd(15))**2 - Log(dd(7)/ &
      & dd(15))**2)*(1.0_dp/2.0_dp)) - 8.0_dp*(F2(66) - F2(67) + Log(dd(1)/dd(2))*Log(dd(18)/dd(19)) + (Log(dd(1)/dd(18))**2 - Log(dd(2)/dd(18))**2)*(1.0_dp/2.0_dp)) + 8.0_dp*(F2(101) - F2(102) + Log(dd(6)/dd(7))*Log(dd(22)/dd(19)) + (Log(dd(6)/dd(22))**2 - Log(dd(7)/dd(22))**2)*(1.0_dp/2.0_dp)) - 2.0_dp*(F2(110) - F2(112) + Log(dd(9)/dd(10))*Log(dd(23)/dd(2)) + (Log(dd(9)/dd(23))**2 - Log(dd(10)/dd(23))**2)*(1.0_dp/2.0_dp)) + 4.0_dp*(-F2(27) + Log(dd(11)/dd(4))*Log(dd(11)/dd(12)) + Log(dd(12)/dd(11))**2*(-1.0_dp/2.0_dp) + pi**2*(1.0_dp/6.0_dp))
    cf(2) = 2.0_dp*F2(4) - 10.0_dp*F2(8) + 8.0_dp*F2(59) + 8.0_dp*F2(69) - 2.0_dp*Log(dd(1)/dd(2))**2 + 5.0_dp*Log(dd(4))**2 + 5.0_dp*Log(dd(6)/dd(7))**2 + 10.0_dp*(F2(8) + Log(dd(4))*Log(dd(6)/dd(7))) - 10.0_dp*(F2(15) + Log(dd(4))*Log(dd(9)/dd(10))) - 10.0_dp*(F2(25) + Log(dd(4))*Log(dd(11)/dd(12))) - 4.0_dp*(-F2(32) + F2(33) + Log(dd(1)/dd(2))*Log(dd(13)/dd(14))) + 8.0_dp*(-F2(53) + F2(54) + Log(dd(1)/dd(2))*Log(dd(16)/dd(17))) - 8.0_dp*(-F2(84) + F2(85) + Log(dd(6)/dd(7))*Log(dd(21)/dd(17))) + 4.0_dp*(-F2(116) + F2(117) + Log(dd(9)/dd(10))*Log(dd(24)/dd(14))) - 10.0_dp*(-F2(129) + F2(130) + &
      &  Log(dd(9)/dd(10))*Log(dd(25)/dd(7))) + 6.0_dp*(-F2(144) + F2(145) + Log(dd(11)/dd(12))*Log(dd(26)/dd(2))) + 4.0_dp*(-F2(152) + F2(153) + Log(dd(11)/dd(12))*Log(dd(27)/dd(14))) - 10.0_dp*(-F2(164) + F2(165) + Log(dd(11)/dd(12))*Log(dd(28)/dd(7))) - 4.0_dp*(F2(1) + Log(dd(1)/dd(2))*Log(dd(1)/dd(4)) + pi**2*(-1.0_dp/6.0_dp)) + 4.0_dp*(F2(19) + Log(dd(9)/dd(4))*Log(dd(9)/dd(10)) + pi**2*(-1.0_dp/6.0_dp)) - 2.0_dp*(F2(50) - F2(52) + Log(dd(6)/dd(7))*Log(dd(15)/dd(2)) + (Log(dd(6)/dd(15))**2 - Log(dd(7)/dd(15))**2)*(1.0_dp/2.0_dp)) + 8.0_dp*(F2(66) - F2(67) + Log(dd(1)/dd(2))*Log(dd(18)/ &
      & dd(19)) + (Log(dd(1)/dd(18))**2 - Log(dd(2)/dd(18))**2)*(1.0_dp/2.0_dp)) - 8.0_dp*(F2(101) - F2(102) + Log(dd(6)/dd(7))*Log(dd(22)/dd(19)) + (Log(dd(6)/dd(22))**2 - Log(dd(7)/dd(22))**2)*(1.0_dp/2.0_dp)) + 6.0_dp*(F2(110) - F2(112) + Log(dd(9)/dd(10))*Log(dd(23)/dd(2)) + (Log(dd(9)/dd(23))**2 - Log(dd(10)/dd(23))**2)*(1.0_dp/2.0_dp)) + 4.0_dp*(-F2(27) + Log(dd(11)/dd(4))*Log(dd(11)/dd(12)) + Log(dd(12)/dd(11))**2*(-1.0_dp/2.0_dp) + pi**2*(1.0_dp/6.0_dp))
    cf(3) = -2.0_dp*F2(4) + 10.0_dp*F2(8) - 8.0_dp*F2(59) - 8.0_dp*F2(69) + 2.0_dp*Log(dd(1)/dd(2))**2 - 5.0_dp*Log(dd(4))**2 - 5.0_dp*Log(dd(6)/dd(7))**2 - 10.0_dp*(F2(8) + Log(dd(4))*Log(dd(6)/dd(7))) + 10.0_dp*(F2(15) + Log(dd(4))*Log(dd(9)/dd(10))) + 10.0_dp*(F2(25) + Log(dd(4))*Log(dd(11)/dd(12))) + 4.0_dp*(-F2(32) + F2(33) + Log(dd(1)/dd(2))*Log(dd(13)/dd(14))) - 8.0_dp*(-F2(53) + F2(54) + Log(dd(1)/dd(2))*Log(dd(16)/dd(17))) + 8.0_dp*(-F2(84) + F2(85) + Log(dd(6)/dd(7))*Log(dd(21)/dd(17))) - 4.0_dp*(-F2(116) + F2(117) + Log(dd(9)/dd(10))*Log(dd(24)/dd(14))) + 10.0_dp*(-F2(129) + &
      &  F2(130) + Log(dd(9)/dd(10))*Log(dd(25)/dd(7))) - 6.0_dp*(-F2(144) + F2(145) + Log(dd(11)/dd(12))*Log(dd(26)/dd(2))) - 4.0_dp*(-F2(152) + F2(153) + Log(dd(11)/dd(12))*Log(dd(27)/dd(14))) + 10.0_dp*(-F2(164) + F2(165) + Log(dd(11)/dd(12))*Log(dd(28)/dd(7))) + 4.0_dp*(F2(1) + Log(dd(1)/dd(2))*Log(dd(1)/dd(4)) + pi**2*(-1.0_dp/6.0_dp)) - 4.0_dp*(F2(19) + Log(dd(9)/dd(4))*Log(dd(9)/dd(10)) + pi**2*(-1.0_dp/6.0_dp)) + 2.0_dp*(F2(50) - F2(52) + Log(dd(6)/dd(7))*Log(dd(15)/dd(2)) + (Log(dd(6)/dd(15))**2 - Log(dd(7)/dd(15))**2)*(1.0_dp/2.0_dp)) - 8.0_dp*(F2(66) - F2(67) + Log(dd(1)/dd(2))* &
      & Log(dd(18)/dd(19)) + (Log(dd(1)/dd(18))**2 - Log(dd(2)/dd(18))**2)*(1.0_dp/2.0_dp)) + 8.0_dp*(F2(101) - F2(102) + Log(dd(6)/dd(7))*Log(dd(22)/dd(19)) + (Log(dd(6)/dd(22))**2 - Log(dd(7)/dd(22))**2)*(1.0_dp/2.0_dp)) - 6.0_dp*(F2(110) - F2(112) + Log(dd(9)/dd(10))*Log(dd(23)/dd(2)) + (Log(dd(9)/dd(23))**2 - Log(dd(10)/dd(23))**2)*(1.0_dp/2.0_dp)) - 4.0_dp*(-F2(27) + Log(dd(11)/dd(4))*Log(dd(11)/dd(12)) + Log(dd(12)/dd(11))**2*(-1.0_dp/2.0_dp) + pi**2*(1.0_dp/6.0_dp))
    cf(4) = -2.0_dp*Log(dd(4)) - 2.0_dp*Log(dd(6)/dd(7)) + 2.0_dp*Log(dd(9)/dd(10)) + 2.0_dp*Log(dd(11)/dd(12))
    cf(5) = -12.0_dp*Log(dd(1)/dd(2)) + 10.0_dp*Log(dd(4)) + 10.0_dp*Log(dd(6)/dd(7)) + 2.0_dp*Log(dd(9)/dd(10)) + 2.0_dp*Log(dd(11)/dd(12))
    cf(6) = 4.0_dp*Log(dd(1)/dd(2)) - 4.0_dp*Log(dd(9)/dd(10)) - 4.0_dp*Log(dd(11)/dd(12))
    cf(7) = 4.0_dp*Log(dd(1)/dd(2)) - 4.0_dp*Log(dd(9)/dd(10)) - 4.0_dp*Log(dd(11)/dd(12))
    cf(8) = -12.0_dp*Log(dd(1)/dd(2)) + 10.0_dp*Log(dd(4)) + 10.0_dp*Log(dd(6)/dd(7)) + 2.0_dp*Log(dd(9)/dd(10)) + 2.0_dp*Log(dd(11)/dd(12))
    cf(9) = 8.0_dp*Log(dd(1)/dd(2)) - 8.0_dp*Log(dd(4)) - 8.0_dp*Log(dd(6)/dd(7))
    cf(10) = 8.0_dp*Log(dd(1)/dd(2)) - 8.0_dp*Log(dd(4)) - 8.0_dp*Log(dd(6)/dd(7))
    cf(11) = 4.0_dp*Log(dd(1)/dd(2)) + 2.0_dp*Log(dd(4)) + 2.0_dp*Log(dd(6)/dd(7)) - 6.0_dp*Log(dd(9)/dd(10)) - 6.0_dp*Log(dd(11)/dd(12))
    cf(12) = -10.0_dp*Log(dd(4)) - 10.0_dp*Log(dd(6)/dd(7)) + 10.0_dp*Log(dd(9)/dd(10)) + 10.0_dp*Log(dd(11)/dd(12))
    cf(13) = 4.0_dp*Log(dd(1)/dd(2)) - 4.0_dp*Log(dd(9)/dd(10)) - 4.0_dp*Log(dd(11)/dd(12))
    cf(14) = 4.0_dp*Log(dd(1)/dd(2)) - 4.0_dp*Log(dd(9)/dd(10)) - 4.0_dp*Log(dd(11)/dd(12))
    cf(15) = -10.0_dp*Log(dd(4)) - 10.0_dp*Log(dd(6)/dd(7)) + 10.0_dp*Log(dd(9)/dd(10)) + 10.0_dp*Log(dd(11)/dd(12))
    cf(16) = -8.0_dp*Log(dd(1)/dd(2)) + 8.0_dp*Log(dd(4)) + 8.0_dp*Log(dd(6)/dd(7))
    cf(17) = -8.0_dp*Log(dd(1)/dd(2)) + 8.0_dp*Log(dd(4)) + 8.0_dp*Log(dd(6)/dd(7))
    cf(18) = -4.0_dp*Log(dd(1)/dd(2)) - 2.0_dp*Log(dd(4)) - 2.0_dp*Log(dd(6)/dd(7)) + 6.0_dp*Log(dd(9)/dd(10)) + 6.0_dp*Log(dd(11)/dd(12))
    cf(19) = 10.0_dp*Log(dd(4)) + 10.0_dp*Log(dd(6)/dd(7)) - 10.0_dp*Log(dd(9)/dd(10)) - 10.0_dp*Log(dd(11)/dd(12))
    cf(20) = -4.0_dp*Log(dd(1)/dd(2)) + 4.0_dp*Log(dd(9)/dd(10)) + 4.0_dp*Log(dd(11)/dd(12))
    cf(21) = -4.0_dp*Log(dd(1)/dd(2)) + 4.0_dp*Log(dd(9)/dd(10)) + 4.0_dp*Log(dd(11)/dd(12))
    cf(22) = 10.0_dp*Log(dd(4)) + 10.0_dp*Log(dd(6)/dd(7)) - 10.0_dp*Log(dd(9)/dd(10)) - 10.0_dp*Log(dd(11)/dd(12))
    cf(23) = 8.0_dp*Log(dd(1)/dd(2)) - 8.0_dp*Log(dd(4)) - 8.0_dp*Log(dd(6)/dd(7))
    cf(24) = 8.0_dp*Log(dd(1)/dd(2)) - 8.0_dp*Log(dd(4)) - 8.0_dp*Log(dd(6)/dd(7))
    cf(25) = 2.0_dp
    cf(26) = 2.0_dp
    cf(27) = -2.0_dp
    cf(28) = -2.0_dp
    cf(29) = 12.0_dp
    cf(30) = -10.0_dp
    cf(31) = -10.0_dp
    cf(32) = -2.0_dp
    cf(33) = -2.0_dp
    cf(34) = -4.0_dp
    cf(35) = 4.0_dp
    cf(36) = 4.0_dp
    cf(37) = -4.0_dp
    cf(38) = 4.0_dp
    cf(39) = 4.0_dp
    cf(40) = 12.0_dp
    cf(41) = -10.0_dp
    cf(42) = -10.0_dp
    cf(43) = -2.0_dp
    cf(44) = -2.0_dp
    cf(45) = -8.0_dp
    cf(46) = 8.0_dp
    cf(47) = 8.0_dp
    cf(48) = -8.0_dp
    cf(49) = 8.0_dp
    cf(50) = 8.0_dp
    cf(51) = -4.0_dp
    cf(52) = -2.0_dp
    cf(53) = -2.0_dp
    cf(54) = 6.0_dp
    cf(55) = 6.0_dp
    cf(56) = 10.0_dp
    cf(57) = 10.0_dp
    cf(58) = -10.0_dp
    cf(59) = -10.0_dp
    cf(60) = -4.0_dp
    cf(61) = 4.0_dp
    cf(62) = 4.0_dp
    cf(63) = -4.0_dp
    cf(64) = 4.0_dp
    cf(65) = 4.0_dp
    cf(66) = 10.0_dp
    cf(67) = 10.0_dp
    cf(68) = -10.0_dp
    cf(69) = -10.0_dp
    cf(70) = 8.0_dp
    cf(71) = -8.0_dp
    cf(72) = -8.0_dp
    cf(73) = 8.0_dp
    cf(74) = -8.0_dp
    cf(75) = -8.0_dp
    cf(76) = 4.0_dp
    cf(77) = 2.0_dp
    cf(78) = 2.0_dp
    cf(79) = -6.0_dp
    cf(80) = -6.0_dp
    cf(81) = -10.0_dp
    cf(82) = -10.0_dp
    cf(83) = 10.0_dp
    cf(84) = 10.0_dp
    cf(85) = 4.0_dp
    cf(86) = -4.0_dp
    cf(87) = -4.0_dp
    cf(88) = 4.0_dp
    cf(89) = -4.0_dp
    cf(90) = -4.0_dp
    cf(91) = -10.0_dp
    cf(92) = -10.0_dp
    cf(93) = 10.0_dp
    cf(94) = 10.0_dp
    cf(95) = -8.0_dp
    cf(96) = 8.0_dp
    cf(97) = 8.0_dp
    cf(98) = -8.0_dp
    cf(99) = 8.0_dp
    cf(100) = 8.0_dp
    dra(1) = dd(1)
    dra(2) = dd(4)
    dra(3) = dd(37)
    dra(4) = 0.0_dp
    dra(5) = dd(6)
    dra(6) = dd(35)
    dra(7) = dd(32)
    dra(8) = dd(9)
    dra(9) = -dd(11)
    kap(1) = Log(dd(1)/dd(2))
    kap(2) = Log(dd(4))
    kap(3) = Log(dd(37)/dd(14))
    kap(4) = 0.0_dp
    kap(5) = Log(dd(6)/dd(7))
    kap(6) = Log(dd(35)/dd(17))
    kap(7) = Log(dd(32)/dd(19))
    kap(8) = Log(dd(9)/dd(10))
    kap(9) = Log(dd(11)/dd(12))
    g2c(1) = Log(dd(1)/dd(2))**2*(1.0_dp/2.0_dp)
    g2c(2) = F2(4) + Log(dd(1)/dd(2))*Log(dd(4))
    g2c(3) = F2(1) + Log(dd(1)/dd(2))*Log(dd(1)/dd(4)) + pi**2*(-1.0_dp/6.0_dp)
    g2c(4) = -F2(44) + F2(45) + Log(dd(1)/dd(2))*Log(dd(15)/dd(7))
    g2c(5) = -F2(105) + F2(106) + Log(dd(1)/dd(2))*Log(dd(23)/dd(10))
    g2c(6) = -F2(142) + F2(143) + Log(dd(1)/dd(2))*Log(dd(26)/dd(12))
    g2c(7) = -F2(4)
    g2c(8) = Log(dd(4))**2*(1.0_dp/2.0_dp)
    g2c(9) = -F2(8)
    g2c(10) = -F2(15)
    g2c(11) = -F2(25)
    g2c(12) = -F2(40) + F2(187) + Log(dd(13)/dd(2))*Log(dd(37)/dd(14)) + (-Log(dd(14)/dd(13))**2 + Log(dd(37)/dd(13))**2)*(1.0_dp/2.0_dp)
    g2c(13) = -F2(125) + F2(191) + Log(dd(24)/dd(10))*Log(dd(37)/dd(14)) + (-Log(dd(14)/dd(24))**2 + Log(dd(37)/dd(24))**2)*(1.0_dp/2.0_dp)
    g2c(14) = F2(155) - F2(194) + Log(dd(27)/dd(12))*Log(dd(37)/dd(14))
    g2c(15) = F2(50) - F2(52) + Log(dd(6)/dd(7))*Log(dd(15)/dd(2)) + (Log(dd(6)/dd(15))**2 - Log(dd(7)/dd(15))**2)*(1.0_dp/2.0_dp)
    g2c(16) = F2(8) + Log(dd(4))*Log(dd(6)/dd(7))
    g2c(17) = Log(dd(6)/dd(7))**2*(1.0_dp/2.0_dp)
    g2c(18) = F2(134) - F2(135) + Log(dd(6)/dd(7))*Log(dd(25)/dd(10)) + (Log(dd(6)/dd(25))**2 - Log(dd(7)/dd(25))**2)*(1.0_dp/2.0_dp)
    g2c(19) = -F2(162) + F2(163) + Log(dd(6)/dd(7))*Log(dd(28)/dd(12))
    g2c(20) = -F2(61) + F2(184) + Log(dd(16)/dd(2))*Log(dd(35)/dd(17)) + (-Log(dd(17)/dd(16))**2 + Log(dd(35)/dd(16))**2)*(1.0_dp/2.0_dp)
    g2c(21) = F2(59) + Log(dd(4))*Log(dd(35)/dd(17))
    g2c(22) = -F2(93) + F2(186) + Log(dd(21)/dd(7))*Log(dd(35)/dd(17)) + (-Log(dd(17)/dd(21))**2 + Log(dd(35)/dd(21))**2)*(1.0_dp/2.0_dp)
    g2c(23) = F2(75) - F2(182) + Log(dd(18)/dd(2))*Log(dd(32)/dd(19))
    g2c(24) = F2(69) + Log(dd(4))*Log(dd(32)/dd(19))
    g2c(25) = F2(98) - F2(183) + Log(dd(22)/dd(7))*Log(dd(32)/dd(19))
    g2c(26) = F2(19) + Log(dd(9)/dd(4))*Log(dd(9)/dd(10)) + pi**2*(-1.0_dp/6.0_dp)
    g2c(27) = -F2(27) + Log(dd(11)/dd(4))*Log(dd(11)/dd(12)) + Log(dd(12)/dd(11))**2*(-1.0_dp/2.0_dp) + pi**2*(1.0_dp/6.0_dp)
    s_sig = -R1; s_T0 = 0.0_dp
    call ser_engine(cf, dra, kap, g2c)
  end subroutine ser_build
  function ser_u(yr, z) result(u)
    real(dp), intent(in) :: yr, z
    real(dp) :: u, xr, xn
    xr = 1.0_dp - yr; xn = xr/(1.0_dp + z)
    u = 2.0_dp*yr*(1.0_dp + sqrt(1.0_dp + z))/(sqrt(1.0_dp + z)*sqrt(yr**2 + 4.0_dp*xn) + sqrt(1.0_dp + z)*yr + 2.0_dp)
  end function ser_u
  function tg1s_ser(yr, z) result(r)
    real(dp), intent(in) :: yr, z
    real(dp) :: r
    r = ser_eval(yr, z)
  end function tg1s_ser
  function tg1s_u(yr, z) result(r)
    real(dp), intent(in) :: yr, z
    real(dp) :: r
    r = ser_u(yr, z)
  end function tg1s_u
  function tg1s_umax(z) result(r)
    real(dp), intent(in) :: z
    real(dp) :: r
    r = ser_umax(z)
  end function tg1s_umax
  subroutine tg1s_tau(z, t, r0)
    real(dp), intent(in) :: z
    real(dp), intent(out) :: t(0:NS,0:KS), r0
    call ser_tau(z, t, r0)
  end subroutine tg1s_tau
end module mod_tg1_series