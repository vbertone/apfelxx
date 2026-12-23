module mod_gpls
  use mod_types
  use mod_consts_dp
  use mod_params
  use mod_sqrtmast_classical
  use mod_tg1_series
  use mod_tq1_series
  use mod_xgpl_classical, only: xgpl_all, nxgpl
  use mod_xgpl_series, only: xgpl_series
  use mod_hpl, only: hpl_all, nhpl
  use mod_polylogs_real, only: li2r
  use mod_zgpl, only: zgpl
  implicit none

  private

  public :: get_GPLs,get_GPLs_nnlo_1_split
  public :: get_zcut_nnlo_1, get_sqrt14z_0m, Gz

  !-- GPLs of z = mq^2/Q2 alone, cached per z
  integer, parameter :: ncache = 64
  real(dp), save :: cache_z = -huge(1.0_dp), cache_w(4,ncache), cache_v(ncache)
  integer, save :: cache_n = 0, cache_nw(ncache)
  real(dp), save :: zcut_z = -huge(1.0_dp)
  complex(dp), save :: zcut_v(7)
  real(dp), save :: s14_z = -huge(1.0_dp)
  complex(dp), save :: s14_v(6)

  !-- the GPLs of t = 1 - yr of the 1m fillers (numbered as in mod_xgpl_classical), filled once per call by fill_xv:
  !-- Li3/Li2/log forms of mod_xgpl_classical (every term vanishes at t = 0 and for large letters) for t > 0.2, power
  !-- series in t at the singular point t = 0 (t <= 0.2)
  real(dp), parameter :: xv_tmax = 0.2_dp
  real(dp), save :: xv(nxgpl)

contains


  !-- real GPL G(w;z) of argument z, cached per z
  function Gz(w,z) result(res)
    real(dp), intent(in) :: w(:), z
    real(dp) :: res
    integer :: k, n
    n = size(w)
    if (z /= cache_z) then
       cache_z = z
       cache_n = 0
    endif
    do k = 1, cache_n
       if (cache_nw(k) == n) then
          if (all(cache_w(1:n,k) == w)) then
             res = cache_v(k)
             return
          endif
       endif
    enddo
    res = real(zgpl(w, cmplx(z, zero, kind=dp)), dp)   !-- for z > 1 the real part (the same at z + i0 and z - i0)
    if (cache_n < ncache) then
       cache_n = cache_n+1
       cache_nw(cache_n) = n
       cache_w(1:n,cache_n) = w
       cache_v(cache_n) = res
    endif
  end function Gz

  subroutine fill_xv(yr, z)
    real(dp), intent(in) :: yr, z
    if (1.0_dp - yr <= xv_tmax) then
       call xgpl_series(yr, z, xv)
    else
       call xgpl_all(yr, z, xv)
    endif
  end subroutine fill_xv


  !-- z > 1 (Q2 < mq^2): the GPLs of z with a weight 1 in the nsq delta term are complex, and that term contains
  !-- products of them, so it is evaluated in complex arithmetic at z + i0 (real part at the end):
  !--   zc = [ G(1;z) = log(1-z), G(0,1;z), G(0,-1,1;z), G(0,0,1;z), G(0,1,-1;z), G(0,0,0,1;z), G(0,1,0,-1;z) ]
  subroutine get_zcut_nnlo_1(z, zc)
    real(dp), intent(in) :: z
    complex(dp), intent(out) :: zc(7)
    if (z == zcut_z) then
       zc = zcut_v
       return
    endif
    zc(1) = Gzc([one], z)
    zc(2) = Gzc([zero, one], z)
    zc(3) = Gzc([zero, -one, one], z)
    zc(4) = Gzc([zero, zero, one], z)
    zc(5) = Gzc([zero, one, -one], z)
    zc(6) = Gzc([zero, zero, zero, one], z)
    zc(7) = Gzc([zero, one, zero, -one], z)
    zcut_z = z
    zcut_v = zc
  end subroutine get_zcut_nnlo_1

  !-- 0m for z >= 1/4 (Q2 <= 4 mq^2): s = sqrt(1-4z) = i sqrt(4z-1); the quantities of fill_GPL_0_nnlo that depend on it,
  !-- [ s, G(1,-1;s), G(1,-1,-1;s), G(1,1,-1;s), log(1-s), log(1+s) ] (the path from 0 to s avoids the letters +-1).
  !-- The quark delta term is real in total; ci_q_0_nnlo_HQ_ns evaluates it in complex arithmetic.
  subroutine get_sqrt14z_0m(z, v)
    real(dp), intent(in) :: z
    complex(dp), intent(out) :: v(6)
    complex(dp) :: s
    if (z == s14_z) then
       v = s14_v
       return
    endif
    s = cmplx(zero, sqrt(4*z - 1), kind=dp)
    v(1) = s
    v(2) = Gcx([one, -one], s)
    v(3) = Gcx([one, -one, -one], s)
    v(4) = Gcx([one, one, -one], s)
    v(5) = log(1 - s)
    v(6) = log(1 + s)
    s14_z = z
    s14_v = v
  end subroutine get_sqrt14z_0m

  !-- G(w;y) of real weights w and complex argument y (off the real axis)
  function Gcx(w, y) result(res)
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in) :: y
    complex(dp) :: res
    res = zgpl(w, y)
  end function Gcx

  !-- complex GPL G(w;z) of real weights w and real argument z, at z + i0
  function Gzc(w, z) result(res)
    real(dp), intent(in) :: w(:), z
    complex(dp) :: res
    res = zgpl(w, cmplx(z, zero, kind=dp))
  end function Gzc

  subroutine get_GPLs(iord,imass,xr,z,GPLs)
    integer, intent(in) :: iord,imass
    real(dp), intent(in) :: xr,z
    real(dp), intent(out) :: GPLs(nGPLs)

    GPLs = zero
    
    !-- none at LO and for 3m

    if(iord.eq.1) then
      if (imass.eq.1) then
        call fill_GPL_1_nlo(xr, z, &
        GPLs(  1:  6),  & ! g2eval(6)
        GPLs(  7: 27),  & ! g3eval(21)
        GPLs( 28: 75),  & ! g4eval(48)
        GPLs( 76: 79),  & ! g5eval(4)
        GPLs( 80:233),  & ! mono(154)
        GPLs(234:242),  & ! inv(9)
        GPLs(243:245),  & ! sqrteval(3)
        GPLs(246:251),  & ! logeval(6)
        GPLs(252:256)   & ! mastsqrt(5)
        )      
      endif
    elseif(iord.eq.2) then
      if (imass.eq.0) then
        call fill_GPL_0_nnlo(xr, z, &
          GPLs(1:3),  & ! g3eval(3)
          GPLs(4:11), & ! g4eval(8)
          GPLs(12:18),& ! mono(7)
          GPLs(19:21),& ! inv(3)
          GPLs(22:22),& ! sqrteval(1)
          GPLs(23:28) & ! logeval(6)
        )
      elseif (imass.eq.1) then
        call fill_GPL_1_nnlo(xr, z, &
        GPLs(  1:  6),  & ! g2eval(6)
        GPLs(  7: 27),  & ! g3eval(21)
        GPLs( 28: 75),  & ! g4eval(48)
        GPLs( 76: 79),  & ! g5eval(4)
        GPLs( 80:233),  & ! mono(154)
        GPLs(234:242),  & ! inv(9)
        GPLs(243:245),  & ! sqrteval(3)
        GPLs(246:251),  & ! logeval(6)
        GPLs(252:256)   & ! mastsqrt(5)
        )
      elseif (imass.eq.2) then
        call fill_GPL_2_nnlo(xr, z, &
        GPLs( 1: 4),  & ! g3eval(4)
        GPLs( 5:30),  & ! mono(26)
        GPLs(31:33),  & ! inv(3)
        GPLs(34:41),  & ! sqrteval(8)
        GPLs(42:46)   & ! logeval(5)
          )
      endif
    endif
    
  end subroutine get_GPLs

  !-- NNLO, imass = 1: the GPLs of one channel only (1 nsq, 2 nsqb, 3 ps, 4 gluon), same layout as get_GPLs;
  !-- entries the channel does not use are left zero.
  subroutine get_GPLs_nnlo_1_split(channel,xr,z,GPLs)
    integer, intent(in) :: channel
    real(dp), intent(in) :: xr,z
    real(dp), intent(out) :: GPLs(nGPLs)

    GPLs = zero

    select case(channel)
    case(1) !-- nsq
       call fill_GPL_1_nnlo_nsq(xr, z, &
         GPLs(  1:  6), GPLs(  7: 27), GPLs( 28: 75), GPLs( 76: 79), &
         GPLs( 80:233), GPLs(234:242), GPLs(243:245), GPLs(246:251), &
         GPLs(252:256))
    case(2) !-- nsqb
       call fill_GPL_1_nnlo_nsqb(xr, z, &
         GPLs(  1:  6), GPLs(  7: 27), GPLs( 28: 75), GPLs( 76: 79), &
         GPLs( 80:233), GPLs(234:242), GPLs(243:245), GPLs(246:251), &
         GPLs(252:256))
    case(3) !-- ps
       call fill_GPL_1_nnlo_ps(xr, z, &
         GPLs(  1:  6), GPLs(  7: 27), GPLs( 28: 75), GPLs( 76: 79), &
         GPLs( 80:233), GPLs(234:242), GPLs(243:245), GPLs(246:251), &
         GPLs(252:256))
    case(4) !-- gluon
       call fill_GPL_1_nnlo_g(xr, z, &
         GPLs(  1:  6), GPLs(  7: 27), GPLs( 28: 75), GPLs( 76: 79), &
         GPLs( 80:233), GPLs(234:242), GPLs(243:245), GPLs(246:251), &
         GPLs(252:256))
    end select

  end subroutine get_GPLs_nnlo_1_split

  !-- NLO needs weight <= 3 only; g4eval and sqrteval are left unset.

  subroutine fill_GPL_0_nnlo(x,z,g3eval,g4eval,mono,inv,sqrteval,logeval)
    real(dp), intent(in) :: x,z
    real(dp), intent(out) :: g3eval(3),g4eval(8),mono(7),inv(3),sqrteval(1),logeval(6)
    real(dp) :: hy(nhpl), hs(nhpl)
    real(dp) :: ypow(0:5), zpow(0:2) ! y and z powers for quicker evaluation
    real(dp) :: y
    integer :: i
    
    y = 1-x

    ypow(0)=1.0_dp
    do i=1,5
      ypow(i)=ypow(i-1)*y
    end do

    zpow(0)=1.0_dp
    do i=1,2
      zpow(i)=zpow(i-1)*z
    end do
    ! Evaluate inverse factors, square roots, logs and gpls

    call hpl_all(1 - y, hy)
    g3eval(1) = hy(9)
    g3eval(2) = hy(5)
    g4eval(1) = hy(13)
    g4eval(2) = hy(14)
    g4eval(3) = hy(18)
    g4eval(4) = hy(19)
    g4eval(5) = hy(16)
    g4eval(6) = hy(17)
    logeval(1) = log(1 - y)
    logeval(2) = log(2 - y)
    logeval(3) = log(y)

    if (z.lt.one/four) then
      sqrteval(1) = sqrt(1 - 4*z)
      call hpl_all(sqrteval(1), hs)
      g3eval(3) = hs(20)
      g4eval(7) = hs(21)
      g4eval(8) = hs(22)
      logeval(5) = log(1 - sqrteval(1))
      logeval(6) = log(1 + sqrteval(1))
    else   !-- sqrt(1-4z) imaginary: these enter only the quark delta term, evaluated by get_sqrt14z_0m
      sqrteval(1) = zero
      g3eval(3) = zero
      g4eval(7) = zero
      g4eval(8) = zero
      logeval(5) = zero
      logeval(6) = zero
    endif
    logeval(4) = log(z)

    inv(1) = ((-2 + y)**(-1))
    inv(2) = ((-1 + y)**(-1))
    inv(3) = (y**(-1))
    ! Evaluate all monomials in yr and z

    mono(1) = y
    mono(2) = ypow(2)
    mono(3) = ypow(3)
    mono(4) = ypow(4)
    mono(5) = ypow(5)
    mono(6) = z
    mono(7) = zpow(2)
  end subroutine fill_GPL_0_nnlo

  subroutine fill_GPL_1_nlo(xr,z,g2eval,g3eval,g4eval,g5eval,mono,inv,sqrteval,logeval,mastsqrt)

    real(dp), intent(in) :: xr,z
    real(dp) :: yr
    real(dp), intent(out) :: mono(154),inv(9),sqrteval(3),logeval(6)
    real(dp), intent(out) :: g2eval(6),g3eval(21),g4eval(48),g5eval(4)
    
    real(dp), intent(out) :: mastsqrt(5)
    real(dp) :: yrpow(0:13), zpow(0:11) ! y and z powers for quicker evaluation
    integer :: i
    
    yr = 1-xr
    call fill_xv(yr, z)

    yrpow(0)=1.0_dp
    do i=1,13
      yrpow(i)=yrpow(i-1)*yr
    end do

    zpow(0)=1.0_dp
    do i=1,11
      zpow(i)=zpow(i-1)*z
    end do
    ! Evaluate inverse factors, square roots, logs and gpls

    g2eval(1) = Gz([-0.5_dp], z)
    g2eval(2) = xv(1)   ! G(1+z^(-1); t)
    g2eval(3) = xv(2)   ! G((-1-z)*z^(-1); t)
    g2eval(4) = xv(3)   ! G(1+z; t)
    g2eval(5) = xv(4)   ! G(-((1+z)*z^(-1)); t)
    g2eval(6) = xv(5)   ! G(1+2*z; t)

    g3eval(1) = xv(6)   ! G(-1, (-1-z)*z^(-1); t)
    g3eval(2) = Gz([-0.5_dp, -one], z)
    g3eval(3) = Gz([-0.5_dp, zero], z)
    g3eval(4) = xv(7)   ! G(0, -1; t)
    g3eval(5) = Gz([zero, -one], z)
    g3eval(6) = xv(8)   ! G(0, 1; t)
    g3eval(7) = Gz([zero, one], z)
    g3eval(8) = xv(9)   ! G(0, 1+z^(-1); t)
    g3eval(9) = xv(10)   ! G(0, (-1-z)*z^(-1); t)
    g3eval(10) = xv(11)   ! G(0, 1+z; t)
    g3eval(11) = xv(12)   ! G(1, 1+z^(-1); t)
    g3eval(12) = xv(13)   ! G(1, 1+z; t)
    g3eval(13) = xv(14)   ! G(1+z^(-1), 0; t)
    g3eval(14) = xv(15)   ! G((-1-z)*z^(-1), 0; t)
    g3eval(15) = xv(16)   ! G(1+z, 0; t)
    g3eval(16) = xv(17)   ! G(1+z, 1; t)
    g3eval(17) = xv(18)   ! G(1+z, (-1-z)*z^(-1); t)
    g3eval(18) = xv(19)   ! G(1+z, 1+z; t)
    g3eval(19) = xv(20)   ! G(-((1+z)*z^(-1)), 0; t)
    g3eval(20) = xv(21)   ! G(-((1+z)*z^(-1)), 1+z; t)
    g3eval(21) = xv(22)   ! G(1+2*z, 1+z; t)

    logeval(1) = log(one - yr)
    logeval(2) = log(2 - yr)
    logeval(3) = log(yr)
    !-- log|1-z| (the nsq delta term uses the complex log(1-z) of get_zcut_nnlo_1)
    logeval(4) = log(abs(1 - z))
    logeval(5) = log(z)
    logeval(6) = log(one + z)

    inv(1) = ((-2 + yr)**(-1))
    inv(2) = ((-1 + yr)**(-1))
    inv(3) = (yr**(-1))
    inv(4) = ((1 + z)**(-1))
    inv(5) = ((yr + z)**(-1))
    inv(6) = ((1 + yr*z)**(-1))
    ! Evaluate all monomials in yr and z

    mono(1) = yr
    mono(2) = yrpow(2)
    mono(3) = yrpow(3)
    mono(4) = yrpow(4)
    mono(5) = yrpow(5)
    mono(6) = yrpow(6)
    mono(7) = yrpow(7)
    mono(8) = yrpow(8)
    mono(9) = yrpow(9)
    mono(10) = yrpow(10)
    mono(11) = yrpow(11)
    mono(12) = yrpow(12)
    mono(13) = yrpow(13)
    mono(14) = z
    mono(15) = yr*z
    mono(16) = z*yrpow(2)
    mono(17) = z*yrpow(3)
    mono(18) = z*yrpow(4)
    mono(19) = z*yrpow(5)
    mono(20) = z*yrpow(6)
    mono(21) = z*yrpow(7)
    mono(22) = z*yrpow(8)
    mono(23) = z*yrpow(9)
    mono(24) = z*yrpow(10)
    mono(25) = z*yrpow(11)
    mono(26) = z*yrpow(12)
    mono(27) = z*yrpow(13)
    mono(28) = zpow(2)
    mono(29) = yr*zpow(2)
    mono(30) = yrpow(2)*zpow(2)
    mono(31) = yrpow(3)*zpow(2)
    mono(32) = yrpow(4)*zpow(2)
    mono(33) = yrpow(5)*zpow(2)
    mono(34) = yrpow(6)*zpow(2)
    mono(35) = yrpow(7)*zpow(2)
    mono(36) = yrpow(8)*zpow(2)
    mono(37) = yrpow(9)*zpow(2)
    mono(38) = yrpow(10)*zpow(2)
    mono(39) = yrpow(11)*zpow(2)
    mono(40) = yrpow(12)*zpow(2)
    mono(41) = yrpow(13)*zpow(2)
    mono(42) = zpow(3)
    mono(43) = yr*zpow(3)
    mono(44) = yrpow(2)*zpow(3)
    mono(45) = yrpow(3)*zpow(3)
  end subroutine fill_GPL_1_nlo

  subroutine fill_GPL_1_nnlo(xr,z,g2eval,g3eval,g4eval,g5eval,mono,inv,sqrteval,logeval,mastsqrt)

    real(dp), intent(in) :: xr,z
    real(dp) :: yr
    real(dp), intent(out) :: mono(154),inv(9),sqrteval(3),logeval(6)
    real(dp), intent(out) :: g2eval(6),g3eval(21),g4eval(48),g5eval(4)
    real(dp) :: myt1,myt2(2),myt3(2)
    real(dp), intent(out) :: mastsqrt(5)
    real(dp) :: yrpow(0:13), zpow(0:11) ! y and z powers for quicker evaluation
    integer :: i
    
    yr = 1-xr
    call fill_xv(yr, z)

    yrpow(0)=1.0_dp
    do i=1,13
      yrpow(i)=yrpow(i-1)*yr
    end do

    zpow(0)=1.0_dp
    do i=1,11
      zpow(i)=zpow(i-1)*z
    end do
    ! Evaluate inverse factors, square roots, logs and gpls

    g2eval(1) = Gz([-0.5_dp], z)
    g2eval(2) = xv(1)   ! G(1+z^(-1); t)
    g2eval(3) = xv(2)   ! G((-1-z)*z^(-1); t)
    g2eval(4) = xv(3)   ! G(1+z; t)
    g2eval(5) = xv(4)   ! G(-((1+z)*z^(-1)); t)
    g2eval(6) = xv(5)   ! G(1+2*z; t)

    g3eval(1) = xv(6)   ! G(-1, (-1-z)*z^(-1); t)
    g3eval(2) = Gz([-0.5_dp, -one], z)
    g3eval(3) = Gz([-0.5_dp, zero], z)
    g3eval(4) = xv(7)   ! G(0, -1; t)
    g3eval(5) = Gz([zero, -one], z)
    g3eval(6) = xv(8)   ! G(0, 1; t)
    g3eval(7) = Gz([zero, one], z)
    g3eval(8) = xv(9)   ! G(0, 1+z^(-1); t)
    g3eval(9) = xv(10)   ! G(0, (-1-z)*z^(-1); t)
    g3eval(10) = xv(11)   ! G(0, 1+z; t)
    g3eval(11) = xv(12)   ! G(1, 1+z^(-1); t)
    g3eval(12) = xv(13)   ! G(1, 1+z; t)
    g3eval(13) = xv(14)   ! G(1+z^(-1), 0; t)
    g3eval(14) = xv(15)   ! G((-1-z)*z^(-1), 0; t)
    g3eval(15) = xv(16)   ! G(1+z, 0; t)
    g3eval(16) = xv(17)   ! G(1+z, 1; t)
    g3eval(17) = xv(18)   ! G(1+z, (-1-z)*z^(-1); t)
    g3eval(18) = xv(19)   ! G(1+z, 1+z; t)
    g3eval(19) = xv(20)   ! G(-((1+z)*z^(-1)), 0; t)
    g3eval(20) = xv(21)   ! G(-((1+z)*z^(-1)), 1+z; t)
    g3eval(21) = xv(22)   ! G(1+2*z, 1+z; t)

    g4eval(1) = xv(23)   ! G(-1, 0, 1+z; t)
    g4eval(2) = xv(24)   ! G(-1, (-1-z)*z^(-1), 0; t)
    g4eval(3) = xv(25)   ! G(-1, (-1-z)*z^(-1), 1+z; t)
    g4eval(4) = Gz([-0.5_dp, -one, -one], z)
    g4eval(5) = Gz([-0.5_dp, -one, zero], z)
    g4eval(6) = Gz([-0.5_dp, zero, -one], z)
    g4eval(7) = Gz([-0.5_dp, zero, zero], z)
    g4eval(8) = xv(26)   ! G(0, -1, -1; t)
    g4eval(9) = Gz([zero, -one, -one], z)
    g4eval(10) = xv(27)   ! G(0, -1, 1; t)
    g4eval(11) = Gz([zero, -one, one], z)
    g4eval(12) = xv(28)   ! G(0, 0, -1; t)
    g4eval(13) = Gz([zero, zero, -one], z)
    g4eval(14) = xv(29)   ! G(0, 0, 1; t)
    g4eval(15) = Gz([zero, zero, one], z)
    g4eval(16) = xv(30)   ! G(0, 0, 1+z; t)
    g4eval(17) = xv(31)   ! G(0, 1, -1; t)
    g4eval(18) = Gz([zero, one, -one], z)
    g4eval(19) = xv(32)   ! G(0, 1, 1; t)
    g4eval(20) = xv(33)   ! G(0, 1, 1+z; t)
    g4eval(21) = xv(34)   ! G(0, -((-1-z)*z^(-1)), 0; t)
    g4eval(22) = xv(35)   ! G(0, (-1-z)*z^(-1), 0; t)
    g4eval(23) = xv(36)   ! G(0, (-1-z)*z^(-1), 1+z; t)
    g4eval(24) = xv(37)   ! G(0, 1+z, 0; t)
    g4eval(25) = xv(38)   ! G(0, 1+z, 1; t)
    g4eval(26) = xv(39)   ! G(0, 1+z, 1+z; t)
    g4eval(27) = xv(40)   ! G(1, 0, 1+z; t)
    g4eval(28) = xv(41)   ! G(1, 1, 1+z; t)
    g4eval(29) = xv(42)   ! G(1, -((-1-z)*z^(-1)), 0; t)
    g4eval(30) = xv(43)   ! G(1, 1+z, 0; t)
    g4eval(31) = xv(44)   ! G(1, 1+z, 1; t)
    g4eval(32) = xv(45)   ! G(1, 1+z, 1+z; t)
    g4eval(33) = xv(46)   ! G((-1-z)*z^(-1), 0, 0; t)
    g4eval(34) = xv(47)   ! G((-1-z)*z^(-1), 0, 1; t)
    g4eval(35) = xv(48)   ! G((-1-z)*z^(-1), 0, 1+z; t)
    g4eval(36) = xv(49)   ! G((-1-z)*z^(-1), 1+z, 0; t)
    g4eval(37) = xv(50)   ! G((-1-z)*z^(-1), 1+z, 1; t)
    g4eval(38) = xv(51)   ! G(1+z, 0, 0; t)
    g4eval(39) = xv(52)   ! G(1+z, 0, 1; t)
    g4eval(40) = xv(53)   ! G(1+z, 0, 1+z; t)
    g4eval(41) = xv(54)   ! G(1+z, 1, 0; t)
    g4eval(42) = xv(55)   ! G(1+z, 1, 1; t)
    g4eval(43) = xv(56)   ! G(1+z, 1, 1+z; t)
    g4eval(44) = xv(57)   ! G(1+z, (-1-z)*z^(-1), 0; t)
    g4eval(45) = xv(58)   ! G(1+z, (-1-z)*z^(-1), 1+z; t)
    g4eval(46) = xv(59)   ! G(1+z, 1+z, 0; t)
    g4eval(47) = xv(60)   ! G(1+z, 1+z, 1; t)
    g4eval(48) = xv(61)   ! G(1+z, 1+z, 1+z; t)

    g5eval(1) = Gz([zero, zero, -one, -one], z)
    g5eval(2) = Gz([zero, zero, zero, -one], z)
    g5eval(3) = Gz([zero, zero, zero, one], z)
    g5eval(4) = Gz([zero, one, zero, -one], z)

    logeval(1) = log(one - yr)
    logeval(2) = log(2 - yr)
    logeval(3) = log(yr)
    !-- log|1-z| (the nsq delta term uses the complex log(1-z) of get_zcut_nnlo_1)
    logeval(4) = log(abs(1 - z))
    logeval(5) = log(z)
    logeval(6) = log(one + z)

    sqrteval(1) = sqrt((1 + (1 + 2*(one - yr))**2*z)/(one + z))
    sqrteval(2) = sqrt((1 - 2*(one - yr)*(-one + z) + z + (one - yr)**2*(one + z))/(one + z))
    sqrteval(3) = sqrt((1 + 2*(one - yr)*(-one + z) + z + (one - yr)**2*(one + z))/(one + z))

    inv(1) = ((-2 + yr)**(-1))
    inv(2) = ((-1 + yr)**(-1))
    inv(3) = (yr**(-1))
    inv(4) = ((1 + z)**(-1))
    inv(5) = ((yr + z)**(-1))
    inv(6) = ((1 + yr*z)**(-1))
    inv(7) = ((-1 - 2*z + yr*z)**(-1))
    inv(8) = ((4 - 4*yr + yrpow(2) + z*yrpow(2))**(-1))
    inv(9) = ((4*z - 4*yr*z + yrpow(2) + z*yrpow(2))**(-1))
    ! Evaluate all monomials in yr and z

    mono(1) = yr
    mono(2) = yrpow(2)
    mono(3) = yrpow(3)
    mono(4) = yrpow(4)
    mono(5) = yrpow(5)
    mono(6) = yrpow(6)
    mono(7) = yrpow(7)
    mono(8) = yrpow(8)
    mono(9) = yrpow(9)
    mono(10) = yrpow(10)
    mono(11) = yrpow(11)
    mono(12) = yrpow(12)
    mono(13) = yrpow(13)
    mono(14) = z
    mono(15) = yr*z
    mono(16) = z*yrpow(2)
    mono(17) = z*yrpow(3)
    mono(18) = z*yrpow(4)
    mono(19) = z*yrpow(5)
    mono(20) = z*yrpow(6)
    mono(21) = z*yrpow(7)
    mono(22) = z*yrpow(8)
    mono(23) = z*yrpow(9)
    mono(24) = z*yrpow(10)
    mono(25) = z*yrpow(11)
    mono(26) = z*yrpow(12)
    mono(27) = z*yrpow(13)
    mono(28) = zpow(2)
    mono(29) = yr*zpow(2)
    mono(30) = yrpow(2)*zpow(2)
    mono(31) = yrpow(3)*zpow(2)
    mono(32) = yrpow(4)*zpow(2)
    mono(33) = yrpow(5)*zpow(2)
    mono(34) = yrpow(6)*zpow(2)
    mono(35) = yrpow(7)*zpow(2)
    mono(36) = yrpow(8)*zpow(2)
    mono(37) = yrpow(9)*zpow(2)
    mono(38) = yrpow(10)*zpow(2)
    mono(39) = yrpow(11)*zpow(2)
    mono(40) = yrpow(12)*zpow(2)
    mono(41) = yrpow(13)*zpow(2)
    mono(42) = zpow(3)
    mono(43) = yr*zpow(3)
    mono(44) = yrpow(2)*zpow(3)
    mono(45) = yrpow(3)*zpow(3)
    mono(46) = yrpow(4)*zpow(3)
    mono(47) = yrpow(5)*zpow(3)
    mono(48) = yrpow(6)*zpow(3)
    mono(49) = yrpow(7)*zpow(3)
    mono(50) = yrpow(8)*zpow(3)
    mono(51) = yrpow(9)*zpow(3)
    mono(52) = yrpow(10)*zpow(3)
    mono(53) = yrpow(11)*zpow(3)
    mono(54) = yrpow(12)*zpow(3)
    mono(55) = yrpow(13)*zpow(3)
    mono(56) = zpow(4)
    mono(57) = yr*zpow(4)
    mono(58) = yrpow(2)*zpow(4)
    mono(59) = yrpow(3)*zpow(4)
    mono(60) = yrpow(4)*zpow(4)
    mono(61) = yrpow(5)*zpow(4)
    mono(62) = yrpow(6)*zpow(4)
    mono(63) = yrpow(7)*zpow(4)
    mono(64) = yrpow(8)*zpow(4)
    mono(65) = yrpow(9)*zpow(4)
    mono(66) = yrpow(10)*zpow(4)
    mono(67) = yrpow(11)*zpow(4)
    mono(68) = yrpow(12)*zpow(4)
    mono(69) = zpow(5)
    mono(70) = yr*zpow(5)
    mono(71) = yrpow(2)*zpow(5)
    mono(72) = yrpow(3)*zpow(5)
    mono(73) = yrpow(4)*zpow(5)
    mono(74) = yrpow(5)*zpow(5)
    mono(75) = yrpow(6)*zpow(5)
    mono(76) = yrpow(7)*zpow(5)
    mono(77) = yrpow(8)*zpow(5)
    mono(78) = yrpow(9)*zpow(5)
    mono(79) = yrpow(10)*zpow(5)
    mono(80) = yrpow(11)*zpow(5)
    mono(81) = yrpow(12)*zpow(5)
    mono(82) = yrpow(13)*zpow(5)
    mono(83) = zpow(6)
    mono(84) = yr*zpow(6)
    mono(85) = yrpow(2)*zpow(6)
    mono(86) = yrpow(3)*zpow(6)
    mono(87) = yrpow(4)*zpow(6)
    mono(88) = yrpow(5)*zpow(6)
    mono(89) = yrpow(6)*zpow(6)
    mono(90) = yrpow(7)*zpow(6)
    mono(91) = yrpow(8)*zpow(6)
    mono(92) = yrpow(9)*zpow(6)
    mono(93) = yrpow(10)*zpow(6)
    mono(94) = yrpow(11)*zpow(6)
    mono(95) = yrpow(12)*zpow(6)
    mono(96) = yrpow(13)*zpow(6)
    mono(97) = zpow(7)
    mono(98) = yr*zpow(7)
    mono(99) = yrpow(2)*zpow(7)
    mono(100) = yrpow(3)*zpow(7)
    mono(101) = yrpow(4)*zpow(7)
    mono(102) = yrpow(5)*zpow(7)
    mono(103) = yrpow(6)*zpow(7)
    mono(104) = yrpow(7)*zpow(7)
    mono(105) = yrpow(8)*zpow(7)
    mono(106) = yrpow(9)*zpow(7)
    mono(107) = yrpow(10)*zpow(7)
    mono(108) = yrpow(11)*zpow(7)
    mono(109) = yrpow(12)*zpow(7)
    mono(110) = zpow(8)
    mono(111) = yr*zpow(8)
    mono(112) = yrpow(2)*zpow(8)
    mono(113) = yrpow(3)*zpow(8)
    mono(114) = yrpow(4)*zpow(8)
    mono(115) = yrpow(5)*zpow(8)
    mono(116) = yrpow(6)*zpow(8)
    mono(117) = yrpow(7)*zpow(8)
    mono(118) = yrpow(8)*zpow(8)
    mono(119) = yrpow(9)*zpow(8)
    mono(120) = yrpow(10)*zpow(8)
    mono(121) = yrpow(11)*zpow(8)
    mono(122) = yrpow(12)*zpow(8)
    mono(123) = zpow(9)
    mono(124) = yr*zpow(9)
    mono(125) = yrpow(2)*zpow(9)
    mono(126) = yrpow(3)*zpow(9)
    mono(127) = yrpow(4)*zpow(9)
    mono(128) = yrpow(5)*zpow(9)
    mono(129) = yrpow(6)*zpow(9)
    mono(130) = yrpow(7)*zpow(9)
    mono(131) = yrpow(8)*zpow(9)
    mono(132) = yrpow(9)*zpow(9)
    mono(133) = yrpow(10)*zpow(9)
    mono(134) = yrpow(11)*zpow(9)
    mono(135) = yrpow(12)*zpow(9)
    mono(136) = yr*zpow(10)
    mono(137) = yrpow(2)*zpow(10)
    mono(138) = yrpow(3)*zpow(10)
    mono(139) = yrpow(4)*zpow(10)
    mono(140) = yrpow(5)*zpow(10)
    mono(141) = yrpow(6)*zpow(10)
    mono(142) = yrpow(7)*zpow(10)
    mono(143) = yrpow(8)*zpow(10)
    mono(144) = yrpow(9)*zpow(10)
    mono(145) = yrpow(10)*zpow(10)
    mono(146) = yrpow(11)*zpow(10)
    mono(147) = yrpow(2)*zpow(11)
    mono(148) = yrpow(3)*zpow(11)
    mono(149) = yrpow(4)*zpow(11)
    mono(150) = yrpow(5)*zpow(11)
    mono(151) = yrpow(6)*zpow(11)
    mono(152) = yrpow(7)*zpow(11)
    mono(153) = yrpow(8)*zpow(11)
    mono(154) = yrpow(9)*zpow(11)
    ! Call square root masters from external functions

    myt1 = t1sqrtmast(yr,z)

    myt2 = t2sqrtmast(yr,z)

    myt3 = t3sqrtmast(yr,z)

    ! myt1: (Square root masters ff_rr_1_24_3)
    ! myt2: (Square root masters ff_rv_1_24_3 and ff_rr_1_25_3)
    ! myt3: (Square root masters ff_rr_1_21_2 and ff_rr_1_26_comb_3)

    mastsqrt(1) = myt3(1)
    mastsqrt(2) = myt1
    mastsqrt(3) = myt2(2)
    mastsqrt(4) = myt2(1)
    mastsqrt(5) = myt3(2)
  end subroutine fill_GPL_1_nnlo

  subroutine fill_GPL_1_nnlo_common(yr,z,mono,inv,sqrteval,logeval)
    real(dp), intent(in) :: yr,z
    real(dp), intent(out) :: mono(154),inv(9),sqrteval(3),logeval(6)
    real(dp) :: yrpow(0:13), zpow(0:11)
    integer :: i

    yrpow(0)=1.0_dp
    do i=1,13
      yrpow(i)=yrpow(i-1)*yr
    end do

    zpow(0)=1.0_dp
    do i=1,11
      zpow(i)=zpow(i-1)*z
    end do

    logeval(1) = log(one - yr)
    logeval(2) = log(2 - yr)
    logeval(3) = log(yr)
    !-- log|1-z| (the nsq delta term uses the complex log(1-z) of get_zcut_nnlo_1)
    logeval(4) = log(abs(1 - z))
    logeval(5) = log(z)
    logeval(6) = log(one + z)

    sqrteval(1) = sqrt((1 + (1 + 2*(one - yr))**2*z)/(one + z))
    sqrteval(2) = sqrt((1 - 2*(one - yr)*(-one + z) + z + (one - yr)**2*(one + z))/(one + z))
    sqrteval(3) = sqrt((1 + 2*(one - yr)*(-one + z) + z + (one - yr)**2*(one + z))/(one + z))

    inv(1) = ((-2 + yr)**(-1))
    inv(2) = ((-1 + yr)**(-1))
    inv(3) = (yr**(-1))
    inv(4) = ((1 + z)**(-1))
    inv(5) = ((yr + z)**(-1))
    inv(6) = ((1 + yr*z)**(-1))
    inv(7) = ((-1 - 2*z + yr*z)**(-1))
    inv(8) = ((4 - 4*yr + yrpow(2) + z*yrpow(2))**(-1))
    inv(9) = ((4*z - 4*yr*z + yrpow(2) + z*yrpow(2))**(-1))

    mono(1) = yr
    mono(2) = yrpow(2)
    mono(3) = yrpow(3)
    mono(4) = yrpow(4)
    mono(5) = yrpow(5)
    mono(6) = yrpow(6)
    mono(7) = yrpow(7)
    mono(8) = yrpow(8)
    mono(9) = yrpow(9)
    mono(10) = yrpow(10)
    mono(11) = yrpow(11)
    mono(12) = yrpow(12)
    mono(13) = yrpow(13)
    mono(14) = z
    mono(15) = yr*z
    mono(16) = z*yrpow(2)
    mono(17) = z*yrpow(3)
    mono(18) = z*yrpow(4)
    mono(19) = z*yrpow(5)
    mono(20) = z*yrpow(6)
    mono(21) = z*yrpow(7)
    mono(22) = z*yrpow(8)
    mono(23) = z*yrpow(9)
    mono(24) = z*yrpow(10)
    mono(25) = z*yrpow(11)
    mono(26) = z*yrpow(12)
    mono(27) = z*yrpow(13)
    mono(28) = zpow(2)
    mono(29) = yr*zpow(2)
    mono(30) = yrpow(2)*zpow(2)
    mono(31) = yrpow(3)*zpow(2)
    mono(32) = yrpow(4)*zpow(2)
    mono(33) = yrpow(5)*zpow(2)
    mono(34) = yrpow(6)*zpow(2)
    mono(35) = yrpow(7)*zpow(2)
    mono(36) = yrpow(8)*zpow(2)
    mono(37) = yrpow(9)*zpow(2)
    mono(38) = yrpow(10)*zpow(2)
    mono(39) = yrpow(11)*zpow(2)
    mono(40) = yrpow(12)*zpow(2)
    mono(41) = yrpow(13)*zpow(2)
    mono(42) = zpow(3)
    mono(43) = yr*zpow(3)
    mono(44) = yrpow(2)*zpow(3)
    mono(45) = yrpow(3)*zpow(3)
    mono(46) = yrpow(4)*zpow(3)
    mono(47) = yrpow(5)*zpow(3)
    mono(48) = yrpow(6)*zpow(3)
    mono(49) = yrpow(7)*zpow(3)
    mono(50) = yrpow(8)*zpow(3)
    mono(51) = yrpow(9)*zpow(3)
    mono(52) = yrpow(10)*zpow(3)
    mono(53) = yrpow(11)*zpow(3)
    mono(54) = yrpow(12)*zpow(3)
    mono(55) = yrpow(13)*zpow(3)
    mono(56) = zpow(4)
    mono(57) = yr*zpow(4)
    mono(58) = yrpow(2)*zpow(4)
    mono(59) = yrpow(3)*zpow(4)
    mono(60) = yrpow(4)*zpow(4)
    mono(61) = yrpow(5)*zpow(4)
    mono(62) = yrpow(6)*zpow(4)
    mono(63) = yrpow(7)*zpow(4)
    mono(64) = yrpow(8)*zpow(4)
    mono(65) = yrpow(9)*zpow(4)
    mono(66) = yrpow(10)*zpow(4)
    mono(67) = yrpow(11)*zpow(4)
    mono(68) = yrpow(12)*zpow(4)
    mono(69) = zpow(5)
    mono(70) = yr*zpow(5)
    mono(71) = yrpow(2)*zpow(5)
    mono(72) = yrpow(3)*zpow(5)
    mono(73) = yrpow(4)*zpow(5)
    mono(74) = yrpow(5)*zpow(5)
    mono(75) = yrpow(6)*zpow(5)
    mono(76) = yrpow(7)*zpow(5)
    mono(77) = yrpow(8)*zpow(5)
    mono(78) = yrpow(9)*zpow(5)
    mono(79) = yrpow(10)*zpow(5)
    mono(80) = yrpow(11)*zpow(5)
    mono(81) = yrpow(12)*zpow(5)
    mono(82) = yrpow(13)*zpow(5)
    mono(83) = zpow(6)
    mono(84) = yr*zpow(6)
    mono(85) = yrpow(2)*zpow(6)
    mono(86) = yrpow(3)*zpow(6)
    mono(87) = yrpow(4)*zpow(6)
    mono(88) = yrpow(5)*zpow(6)
    mono(89) = yrpow(6)*zpow(6)
    mono(90) = yrpow(7)*zpow(6)
    mono(91) = yrpow(8)*zpow(6)
    mono(92) = yrpow(9)*zpow(6)
    mono(93) = yrpow(10)*zpow(6)
    mono(94) = yrpow(11)*zpow(6)
    mono(95) = yrpow(12)*zpow(6)
    mono(96) = yrpow(13)*zpow(6)
    mono(97) = zpow(7)
    mono(98) = yr*zpow(7)
    mono(99) = yrpow(2)*zpow(7)
    mono(100) = yrpow(3)*zpow(7)
    mono(101) = yrpow(4)*zpow(7)
    mono(102) = yrpow(5)*zpow(7)
    mono(103) = yrpow(6)*zpow(7)
    mono(104) = yrpow(7)*zpow(7)
    mono(105) = yrpow(8)*zpow(7)
    mono(106) = yrpow(9)*zpow(7)
    mono(107) = yrpow(10)*zpow(7)
    mono(108) = yrpow(11)*zpow(7)
    mono(109) = yrpow(12)*zpow(7)
    mono(110) = zpow(8)
    mono(111) = yr*zpow(8)
    mono(112) = yrpow(2)*zpow(8)
    mono(113) = yrpow(3)*zpow(8)
    mono(114) = yrpow(4)*zpow(8)
    mono(115) = yrpow(5)*zpow(8)
    mono(116) = yrpow(6)*zpow(8)
    mono(117) = yrpow(7)*zpow(8)
    mono(118) = yrpow(8)*zpow(8)
    mono(119) = yrpow(9)*zpow(8)
    mono(120) = yrpow(10)*zpow(8)
    mono(121) = yrpow(11)*zpow(8)
    mono(122) = yrpow(12)*zpow(8)
    mono(123) = zpow(9)
    mono(124) = yr*zpow(9)
    mono(125) = yrpow(2)*zpow(9)
    mono(126) = yrpow(3)*zpow(9)
    mono(127) = yrpow(4)*zpow(9)
    mono(128) = yrpow(5)*zpow(9)
    mono(129) = yrpow(6)*zpow(9)
    mono(130) = yrpow(7)*zpow(9)
    mono(131) = yrpow(8)*zpow(9)
    mono(132) = yrpow(9)*zpow(9)
    mono(133) = yrpow(10)*zpow(9)
    mono(134) = yrpow(11)*zpow(9)
    mono(135) = yrpow(12)*zpow(9)
    mono(136) = yr*zpow(10)
    mono(137) = yrpow(2)*zpow(10)
    mono(138) = yrpow(3)*zpow(10)
    mono(139) = yrpow(4)*zpow(10)
    mono(140) = yrpow(5)*zpow(10)
    mono(141) = yrpow(6)*zpow(10)
    mono(142) = yrpow(7)*zpow(10)
    mono(143) = yrpow(8)*zpow(10)
    mono(144) = yrpow(9)*zpow(10)
    mono(145) = yrpow(10)*zpow(10)
    mono(146) = yrpow(11)*zpow(10)
    mono(147) = yrpow(2)*zpow(11)
    mono(148) = yrpow(3)*zpow(11)
    mono(149) = yrpow(4)*zpow(11)
    mono(150) = yrpow(5)*zpow(11)
    mono(151) = yrpow(6)*zpow(11)
    mono(152) = yrpow(7)*zpow(11)
    mono(153) = yrpow(8)*zpow(11)
    mono(154) = yrpow(9)*zpow(11)
  end subroutine fill_GPL_1_nnlo_common

  subroutine fill_GPL_1_nnlo_ps(xr,z,g2eval,g3eval,g4eval,g5eval,mono,inv,sqrteval,logeval,mastsqrt)
    real(dp), intent(in) :: xr,z
    real(dp), intent(out) :: mono(154),inv(9),sqrteval(3),logeval(6)
    real(dp), intent(out) :: g2eval(6),g3eval(21),g4eval(48),g5eval(4)
    real(dp), intent(out) :: mastsqrt(5)
    real(dp) :: yr, myt3(2)

    yr = 1 - xr
    call fill_xv(yr, z)
    g2eval = zero; g3eval = zero; g4eval = zero; g5eval = zero; mastsqrt = zero
    call fill_GPL_1_nnlo_common(yr,z,mono,inv,sqrteval,logeval)

    ! Pure-singlet channel only needs a subset of heavy GPLs.
    g2eval(4) = xv(3)   ! G(1+z; t)
    g2eval(5) = xv(4)   ! G(-((1+z)*z^(-1)); t)
    g2eval(6) = xv(5)   ! G(1+2*z; t)

    g3eval(4) = xv(7)   ! G(0, -1; t)
    g3eval(5) = Gz([zero, -one], z)
    g3eval(6) = xv(8)   ! G(0, 1; t)
    g3eval(9) = xv(10)   ! G(0, (-1-z)*z^(-1); t)
    g3eval(10) = xv(11)   ! G(0, 1+z; t)
    g3eval(12) = xv(13)   ! G(1, 1+z; t)
    g3eval(15) = xv(16)   ! G(1+z, 0; t)
    g3eval(16) = xv(17)   ! G(1+z, 1; t)
    g3eval(18) = xv(19)   ! G(1+z, 1+z; t)
    g3eval(19) = xv(20)   ! G(-((1+z)*z^(-1)), 0; t)
    g3eval(20) = xv(21)   ! G(-((1+z)*z^(-1)), 1+z; t)
    g3eval(21) = xv(22)   ! G(1+2*z, 1+z; t)

    g4eval(9)  = Gz([zero, -one, -one], z)
    g4eval(13) = Gz([zero, zero, -one], z)
    g4eval(14) = xv(29)   ! G(0, 0, 1; t)
    g4eval(16) = xv(30)   ! G(0, 0, 1+z; t)
    g4eval(19) = xv(32)   ! G(0, 1, 1; t)
    g4eval(20) = xv(33)   ! G(0, 1, 1+z; t)
    g4eval(22) = xv(35)   ! G(0, (-1-z)*z^(-1), 0; t)
    g4eval(23) = xv(36)   ! G(0, (-1-z)*z^(-1), 1+z; t)
    g4eval(24) = xv(37)   ! G(0, 1+z, 0; t)
    g4eval(25) = xv(38)   ! G(0, 1+z, 1; t)
    g4eval(26) = xv(39)   ! G(0, 1+z, 1+z; t)
    g4eval(48) = xv(61)   ! G(1+z, 1+z, 1+z; t)

    g5eval(4) = Gz([zero, one, zero, -one], z)

    myt3 = t3sqrtmast(yr,z)
    mastsqrt(5) = myt3(2)
  end subroutine fill_GPL_1_nnlo_ps

  subroutine fill_GPL_1_nnlo_g(xr,z,g2eval,g3eval,g4eval,g5eval,mono,inv,sqrteval,logeval,mastsqrt)
    real(dp), intent(in) :: xr,z
    real(dp), intent(out) :: mono(154),inv(9),sqrteval(3),logeval(6)
    real(dp), intent(out) :: g2eval(6),g3eval(21),g4eval(48),g5eval(4)
    real(dp), intent(out) :: mastsqrt(5)
    real(dp) :: yr, myt1, myt2(2), myt3(2)

    yr = 1 - xr
    call fill_xv(yr, z)
    g2eval = zero; g3eval = zero; g4eval = zero; g5eval = zero; mastsqrt = zero
    call fill_GPL_1_nnlo_common(yr,z,mono,inv,sqrteval,logeval)

    ! Gluon channel subset.
    g2eval(2) = xv(1)   ! G(1+z^(-1); t)
    g2eval(4) = xv(3)   ! G(1+z; t)
    g2eval(5) = xv(4)   ! G(-((1+z)*z^(-1)); t)
    g2eval(6) = xv(5)   ! G(1+2*z; t)

    g3eval(1)  = xv(6)   ! G(-1, (-1-z)*z^(-1); t)
    g3eval(4)  = xv(7)   ! G(0, -1; t)
    g3eval(5)  = Gz([zero, -one], z)
    g3eval(6)  = xv(8)   ! G(0, 1; t)
    g3eval(8)  = xv(9)   ! G(0, 1+z^(-1); t)
    g3eval(9)  = xv(10)   ! G(0, (-1-z)*z^(-1); t)
    g3eval(10) = xv(11)   ! G(0, 1+z; t)
    g3eval(12) = xv(13)   ! G(1, 1+z; t)
    g3eval(13) = xv(14)   ! G(1+z^(-1), 0; t)
    g3eval(15) = xv(16)   ! G(1+z, 0; t)
    g3eval(16) = xv(17)   ! G(1+z, 1; t)
    g3eval(18) = xv(19)   ! G(1+z, 1+z; t)
    g3eval(19) = xv(20)   ! G(-((1+z)*z^(-1)), 0; t)
    g3eval(20) = xv(21)   ! G(-((1+z)*z^(-1)), 1+z; t)
    g3eval(21) = xv(22)   ! G(1+2*z, 1+z; t)

    g4eval(1)  = xv(23)   ! G(-1, 0, 1+z; t)
    g4eval(2)  = xv(24)   ! G(-1, (-1-z)*z^(-1), 0; t)
    g4eval(3)  = xv(25)   ! G(-1, (-1-z)*z^(-1), 1+z; t)
    g4eval(8)  = xv(26)   ! G(0, -1, -1; t)
    g4eval(9)  = Gz([zero, -one, -one], z)
    g4eval(10) = xv(27)   ! G(0, -1, 1; t)
    g4eval(12) = xv(28)   ! G(0, 0, -1; t)
    g4eval(13) = Gz([zero, zero, -one], z)
    g4eval(14) = xv(29)   ! G(0, 0, 1; t)
    g4eval(16) = xv(30)   ! G(0, 0, 1+z; t)
    g4eval(17) = xv(31)   ! G(0, 1, -1; t)
    g4eval(19) = xv(32)   ! G(0, 1, 1; t)
    g4eval(20) = xv(33)   ! G(0, 1, 1+z; t)
    g4eval(21) = xv(34)   ! G(0, -((-1-z)*z^(-1)), 0; t)
    g4eval(22) = xv(35)   ! G(0, (-1-z)*z^(-1), 0; t)
    g4eval(23) = xv(36)   ! G(0, (-1-z)*z^(-1), 1+z; t)
    g4eval(24) = xv(37)   ! G(0, 1+z, 0; t)
    g4eval(25) = xv(38)   ! G(0, 1+z, 1; t)
    g4eval(26) = xv(39)   ! G(0, 1+z, 1+z; t)
    g4eval(27) = xv(40)   ! G(1, 0, 1+z; t)
    g4eval(28) = xv(41)   ! G(1, 1, 1+z; t)
    g4eval(30) = xv(43)   ! G(1, 1+z, 0; t)
    g4eval(31) = xv(44)   ! G(1, 1+z, 1; t)
    g4eval(32) = xv(45)   ! G(1, 1+z, 1+z; t)
    g4eval(38) = xv(51)   ! G(1+z, 0, 0; t)
    g4eval(39) = xv(52)   ! G(1+z, 0, 1; t)
    g4eval(40) = xv(53)   ! G(1+z, 0, 1+z; t)
    g4eval(41) = xv(54)   ! G(1+z, 1, 0; t)
    g4eval(42) = xv(55)   ! G(1+z, 1, 1; t)
    g4eval(43) = xv(56)   ! G(1+z, 1, 1+z; t)
    g4eval(46) = xv(59)   ! G(1+z, 1+z, 0; t)
    g4eval(47) = xv(60)   ! G(1+z, 1+z, 1; t)
    g4eval(48) = xv(61)   ! G(1+z, 1+z, 1+z; t)

    g5eval(4) = Gz([zero, one, zero, -one], z)

    myt1 = t1sqrtmast(yr,z)
    myt2 = t2sqrtmast(yr,z)
    myt3 = t3sqrtmast(yr,z)
    mastsqrt(2) = myt1
    mastsqrt(3) = myt2(2)
    mastsqrt(4) = myt2(1)
    mastsqrt(5) = myt3(2)
  end subroutine fill_GPL_1_nnlo_g

  subroutine fill_GPL_1_nnlo_nsq(xr,z,g2eval,g3eval,g4eval,g5eval,mono,inv,sqrteval,logeval,mastsqrt)
    real(dp), intent(in) :: xr,z
    real(dp), intent(out) :: mono(154),inv(9),sqrteval(3),logeval(6)
    real(dp), intent(out) :: g2eval(6),g3eval(21),g4eval(48),g5eval(4)
    real(dp), intent(out) :: mastsqrt(5)
    real(dp) :: yr, myt3(2)

    yr = 1 - xr
    call fill_xv(yr, z)
    g2eval = zero; g3eval = zero; g4eval = zero; g5eval = zero; mastsqrt = zero
    call fill_GPL_1_nnlo_common(yr,z,mono,inv,sqrteval,logeval)

    ! Non-singlet C (nsq) channel subset -- matches ci_q_1_nnlo_ns_C's usage.
    g2eval(1) = Gz([-0.5_dp], z)
    g2eval(2) = xv(1)   ! G(1+z^(-1); t)
    g2eval(4) = xv(3)   ! G(1+z; t)
    g2eval(5) = xv(4)   ! G(-((1+z)*z^(-1)); t)
    g2eval(6) = xv(5)   ! G(1+2*z; t)

    g3eval(4) = xv(7)   ! G(0, -1; t)
    g3eval(5) = Gz([zero, -one], z)
    g3eval(6) = xv(8)   ! G(0, 1; t)
    g3eval(7) = Gz([zero, one], z)
    g3eval(8) = xv(9)   ! G(0, 1+z^(-1); t)
    g3eval(10) = xv(11)   ! G(0, 1+z; t)
    g3eval(11) = xv(12)   ! G(1, 1+z^(-1); t)
    g3eval(12) = xv(13)   ! G(1, 1+z; t)
    g3eval(13) = xv(14)   ! G(1+z^(-1), 0; t)
    g3eval(15) = xv(16)   ! G(1+z, 0; t)
    g3eval(16) = xv(17)   ! G(1+z, 1; t)
    g3eval(18) = xv(19)   ! G(1+z, 1+z; t)
    g3eval(19) = xv(20)   ! G(-((1+z)*z^(-1)), 0; t)
    g3eval(20) = xv(21)   ! G(-((1+z)*z^(-1)), 1+z; t)
    g3eval(21) = xv(22)   ! G(1+2*z, 1+z; t)

    g4eval(4)  = Gz([-0.5_dp, -one, -one], z)
    g4eval(5)  = Gz([-0.5_dp, -one, zero], z)
    g4eval(6)  = Gz([-0.5_dp, zero, -one], z)
    g4eval(7)  = Gz([-0.5_dp, zero, zero], z)
    g4eval(9)  = Gz([zero, -one, -one], z)
    g4eval(11) = Gz([zero, -one, one], z)
    g4eval(12) = xv(28)   ! G(0, 0, -1; t)
    g4eval(13) = Gz([zero, zero, -one], z)
    g4eval(14) = xv(29)   ! G(0, 0, 1; t)
    g4eval(15) = Gz([zero, zero, one], z)
    g4eval(16) = xv(30)   ! G(0, 0, 1+z; t)
    g4eval(18) = Gz([zero, one, -one], z)
    g4eval(19) = xv(32)   ! G(0, 1, 1; t)
    g4eval(20) = xv(33)   ! G(0, 1, 1+z; t)
    g4eval(21) = xv(34)   ! G(0, -((-1-z)*z^(-1)), 0; t)
    g4eval(24) = xv(37)   ! G(0, 1+z, 0; t)
    g4eval(25) = xv(38)   ! G(0, 1+z, 1; t)
    g4eval(26) = xv(39)   ! G(0, 1+z, 1+z; t)
    g4eval(27) = xv(40)   ! G(1, 0, 1+z; t)
    g4eval(28) = xv(41)   ! G(1, 1, 1+z; t)
    g4eval(29) = xv(42)   ! G(1, -((-1-z)*z^(-1)), 0; t)
    g4eval(30) = xv(43)   ! G(1, 1+z, 0; t)
    g4eval(31) = xv(44)   ! G(1, 1+z, 1; t)
    g4eval(32) = xv(45)   ! G(1, 1+z, 1+z; t)
    g4eval(38) = xv(51)   ! G(1+z, 0, 0; t)
    g4eval(39) = xv(52)   ! G(1+z, 0, 1; t)
    g4eval(40) = xv(53)   ! G(1+z, 0, 1+z; t)
    g4eval(41) = xv(54)   ! G(1+z, 1, 0; t)
    g4eval(42) = xv(55)   ! G(1+z, 1, 1; t)
    g4eval(43) = xv(56)   ! G(1+z, 1, 1+z; t)
    g4eval(46) = xv(59)   ! G(1+z, 1+z, 0; t)
    g4eval(47) = xv(60)   ! G(1+z, 1+z, 1; t)
    g4eval(48) = xv(61)   ! G(1+z, 1+z, 1+z; t)

    g5eval(1) = Gz([zero, zero, -one, -one], z)
    g5eval(2) = Gz([zero, zero, zero, -one], z)
    g5eval(3) = Gz([zero, zero, zero, one], z)
    g5eval(4) = Gz([zero, one, zero, -one], z)

    myt3 = t3sqrtmast(yr,z)
    mastsqrt(5) = myt3(2)
  end subroutine fill_GPL_1_nnlo_nsq

  subroutine fill_GPL_1_nnlo_nsqb(xr,z,g2eval,g3eval,g4eval,g5eval,mono,inv,sqrteval,logeval,mastsqrt)
    real(dp), intent(in) :: xr,z
    real(dp), intent(out) :: mono(154),inv(9),sqrteval(3),logeval(6)
    real(dp), intent(out) :: g2eval(6),g3eval(21),g4eval(48),g5eval(4)
    real(dp), intent(out) :: mastsqrt(5)
    real(dp) :: yr, myt3(2)

    yr = 1 - xr
    call fill_xv(yr, z)
    g2eval = zero; g3eval = zero; g4eval = zero; g5eval = zero; mastsqrt = zero
    call fill_GPL_1_nnlo_common(yr,z,mono,inv,sqrteval,logeval)

    ! Non-singlet Cb (nsqb) channel subset -- matches ci_q_1_nnlo_ns_Cb's usage.
    g2eval(3) = xv(2)   ! G((-1-z)*z^(-1); t)
    g2eval(4) = xv(3)   ! G(1+z; t)
    g2eval(5) = xv(4)   ! G(-((1+z)*z^(-1)); t)
    g2eval(6) = xv(5)   ! G(1+2*z; t)

    g3eval(1)  = xv(6)   ! G(-1, (-1-z)*z^(-1); t)
    g3eval(2)  = Gz([-0.5_dp, -one], z)
    g3eval(3)  = Gz([-0.5_dp, zero], z)
    g3eval(4)  = xv(7)   ! G(0, -1; t)
    g3eval(5)  = Gz([zero, -one], z)
    g3eval(6)  = xv(8)   ! G(0, 1; t)
    g3eval(9)  = xv(10)   ! G(0, (-1-z)*z^(-1); t)
    g3eval(10) = xv(11)   ! G(0, 1+z; t)
    g3eval(12) = xv(13)   ! G(1, 1+z; t)
    g3eval(14) = xv(15)   ! G((-1-z)*z^(-1), 0; t)
    g3eval(15) = xv(16)   ! G(1+z, 0; t)
    g3eval(16) = xv(17)   ! G(1+z, 1; t)
    g3eval(17) = xv(18)   ! G(1+z, (-1-z)*z^(-1); t)
    g3eval(18) = xv(19)   ! G(1+z, 1+z; t)
    g3eval(19) = xv(20)   ! G(-((1+z)*z^(-1)), 0; t)
    g3eval(20) = xv(21)   ! G(-((1+z)*z^(-1)), 1+z; t)
    g3eval(21) = xv(22)   ! G(1+2*z, 1+z; t)

    g4eval(1)  = xv(23)   ! G(-1, 0, 1+z; t)
    g4eval(2)  = xv(24)   ! G(-1, (-1-z)*z^(-1), 0; t)
    g4eval(3)  = xv(25)   ! G(-1, (-1-z)*z^(-1), 1+z; t)
    g4eval(8)  = xv(26)   ! G(0, -1, -1; t)
    g4eval(9)  = Gz([zero, -one, -one], z)
    g4eval(10) = xv(27)   ! G(0, -1, 1; t)
    g4eval(13) = Gz([zero, zero, -one], z)
    g4eval(14) = xv(29)   ! G(0, 0, 1; t)
    g4eval(16) = xv(30)   ! G(0, 0, 1+z; t)
    g4eval(17) = xv(31)   ! G(0, 1, -1; t)
    g4eval(19) = xv(32)   ! G(0, 1, 1; t)
    g4eval(20) = xv(33)   ! G(0, 1, 1+z; t)
    g4eval(22) = xv(35)   ! G(0, (-1-z)*z^(-1), 0; t)
    g4eval(23) = xv(36)   ! G(0, (-1-z)*z^(-1), 1+z; t)
    g4eval(24) = xv(37)   ! G(0, 1+z, 0; t)
    g4eval(25) = xv(38)   ! G(0, 1+z, 1; t)
    g4eval(26) = xv(39)   ! G(0, 1+z, 1+z; t)
    g4eval(33) = xv(46)   ! G((-1-z)*z^(-1), 0, 0; t)
    g4eval(34) = xv(47)   ! G((-1-z)*z^(-1), 0, 1; t)
    g4eval(35) = xv(48)   ! G((-1-z)*z^(-1), 0, 1+z; t)
    g4eval(36) = xv(49)   ! G((-1-z)*z^(-1), 1+z, 0; t)
    g4eval(37) = xv(50)   ! G((-1-z)*z^(-1), 1+z, 1; t)
    g4eval(38) = xv(51)   ! G(1+z, 0, 0; t)
    g4eval(39) = xv(52)   ! G(1+z, 0, 1; t)
    g4eval(40) = xv(53)   ! G(1+z, 0, 1+z; t)
    g4eval(41) = xv(54)   ! G(1+z, 1, 0; t)
    g4eval(42) = xv(55)   ! G(1+z, 1, 1; t)
    g4eval(43) = xv(56)   ! G(1+z, 1, 1+z; t)
    g4eval(44) = xv(57)   ! G(1+z, (-1-z)*z^(-1), 0; t)
    g4eval(45) = xv(58)   ! G(1+z, (-1-z)*z^(-1), 1+z; t)
    g4eval(46) = xv(59)   ! G(1+z, 1+z, 0; t)
    g4eval(47) = xv(60)   ! G(1+z, 1+z, 1; t)
    g4eval(48) = xv(61)   ! G(1+z, 1+z, 1+z; t)

    g5eval(4) = Gz([zero, one, zero, -one], z)

    myt3 = t3sqrtmast(yr,z)
    mastsqrt(1) = myt3(1)
    mastsqrt(5) = myt3(2)
  end subroutine fill_GPL_1_nnlo_nsqb

  subroutine fill_GPL_2_nnlo(xr2,z,g3eval,mono,inv,sqrteval,logeval)
    real(dp), intent(in) :: xr2,z
    real(dp) :: yr
    real(dp), intent(out) :: g3eval(4),mono(26),inv(3),sqrteval(8),logeval(5)
    real(dp) :: yrpow(0:5), zpow(0:5) ! y and z powers for quicker evaluation
    integer :: i

    yr = 1-xr2

    yrpow(0)=1.0_dp
    do i=1,5
      yrpow(i)=yrpow(i-1)*yr
    end do

    zpow(0)=1.0_dp
    do i=1,5
      zpow(i)=zpow(i-1)*z
    end do

    inv(1) = ((1 + 4*z)**(-1))
    inv(2) = ((yr + 4*z)**(-1))

    mono(1) = yr
    mono(2) = yrpow(2)
    mono(3) = yrpow(3)
    mono(4) = z
    mono(5) = yr*z
    mono(6) = z*yrpow(2)
    mono(7) = z*yrpow(3)
    mono(8) = z*yrpow(4)
    mono(9) = zpow(2)
    mono(10) = yr*zpow(2)
    mono(11) = yrpow(2)*zpow(2)
    mono(12) = yrpow(3)*zpow(2)
    mono(13) = yrpow(4)*zpow(2)
    mono(14) = yrpow(5)*zpow(2)
    mono(15) = zpow(3)
    mono(16) = yr*zpow(3)
    mono(17) = yrpow(2)*zpow(3)
    mono(18) = yrpow(3)*zpow(3)
    mono(19) = yrpow(4)*zpow(3)
    mono(20) = zpow(4)
    mono(21) = yr*zpow(4)
    mono(22) = yrpow(2)*zpow(4)
    mono(23) = yrpow(3)*zpow(4)
    mono(24) = zpow(5)
    mono(25) = yr*zpow(5)
    mono(26) = yrpow(2)*zpow(5)

    sqrteval(1) = sqrt(yr)
    sqrteval(2) = sqrt(1 + 4*z)
    sqrteval(3) = sqrt(yr*(1 + 4*z))
    sqrteval(4) = sqrt(yr + 4*z)
    sqrteval(5) = sqrt((yr + 4*z)/(1 + 4*z))
    sqrteval(6) = sqrt(1 + 4*z - 4*(1 - yr)*z)
    sqrteval(7) = sqrt((1 + 4*z - 4*(1 - yr)*z)/(1 + 4*z))
    sqrteval(8) = sqrt(1 + 4*yr*z)

    logeval(1) = log((1 - yr)/(1 + 4*z))
    logeval(2) = log((1 + 4*z)/(yr + 4*z))
    logeval(3) = log((-sqrteval(3) + sqrteval(4))/(sqrteval(3) + sqrteval(4)))
    logeval(4) = log((sqrteval(2) - sqrteval(6))/(sqrteval(2) + sqrteval(6)))
    logeval(5) = log((-((1 + 4*z)*sqrteval(1)) + sqrteval(4)*sqrteval(8))/((1 + 4*z)*sqrteval(1) + sqrteval(4)*sqrteval(8)))

    !-- G(0,1;w) = -Li2(w), with 0 < w <= 1 for all four arguments
    g3eval(1) = -li2r((-((1 + 4*z)*sqrteval(1)) + sqrteval(2)*sqrteval(4))/(sqrteval(4)*(sqrteval(2) + sqrteval(6))))
    g3eval(2) = -li2r(((1 + 4*z)*sqrteval(1) + sqrteval(2)*sqrteval(4))/(sqrteval(4)*(sqrteval(2) + sqrteval(6))))
    g3eval(3) = -li2r((yr + 4*z + sqrteval(1)*sqrteval(2)*sqrteval(4))/(1 + 4*z + sqrteval(2)*sqrteval(6)))
    g3eval(4) = -li2r((sqrteval(4)*(sqrteval(2) - sqrteval(8)))/((1 + 4*z)*sqrteval(1) + sqrteval(2)*sqrteval(4)))

  end subroutine fill_GPL_2_nnlo

  !-- Square-root masters (arXiv:2606.21702, sqrtmast.m): analytic Li3/Li2/log form (mod_sqrtmast_classical).
  !-- Near threshold T_g1 and T_q1 vanish like u^2 and every closed form cancels, so there they come from their
  !-- threshold series (mod_tg1_series, mod_tq1_series), used below 0.45 x the radius of convergence.
  function t1sqrtmast(yr,z) result(res)
    real(dp) :: yr, z, res
    if (tg1s_u(yr,z) < tg1s_umax(z)) then
      res = tg1s_ser(yr,z)
    else
      res = sqm_tg1(yr,z)
    end if
  end function t1sqrtmast

  !-- res(1) = T_g2,RV, res(2) = T_g2,RR
  function t2sqrtmast(yr,z) result(res)
    real(dp) :: yr, z, res(2)
    res = [sqm_rv(yr,z), sqm_rr(yr,z)]
  end function t2sqrtmast

  !-- res(1) = T_q1, res(2) = T_q2
  function t3sqrtmast(yr,z) result(res)
    real(dp) :: yr, z, res(2)
    if (tq1s_u(yr,z) < tq1s_umax(z)) then
      res(1) = tq1s_ser(yr,z)
    else
      res(1) = sqm_tq1(yr,z)
    end if
    res(2) = sqm_tq2(yr,z)
  end function t3sqrtmast

end module mod_gpls
