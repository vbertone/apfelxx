module mod_cis_nlo_1
  use mod_types
  use mod_consts_dp
  use mod_params
  implicit none
  private

  public :: ci_q_1_nlo, ci_g_1_nlo

contains

  subroutine unpack_GPL_1(GPLs, g2eval, g3eval, g4eval, g5eval, mono, inv, sqrteval, logeval, mastsqrt)    
    real(dp), intent(in)  :: GPLs(256)
    real(dp), intent(out) :: g2eval(6), g3eval(21), g4eval(48), g5eval(4)
    real(dp), intent(out) :: mono(154), inv(9), sqrteval(3), logeval(6)
    real(dp), intent(out) :: mastsqrt(5)

    g2eval   = GPLs(  1:  6)
    g3eval   = GPLs(  7: 27)
    g4eval   = GPLs( 28: 75)
    g5eval   = GPLs( 76: 79)
    mono     = GPLs( 80:233)
    inv      = GPLs(234:242)
    sqrteval = GPLs(243:245)
    logeval  = GPLs(246:251)
    mastsqrt = GPLs(252:256)

  end subroutine unpack_GPL_1

  subroutine ci_q_1_nlo(nmur,LL,GPLs,c2_S_nlo_C,cL_S_nlo_C,c3_S_nlo_C)
    integer, intent(in) :: nmur
    real(dp), intent(in) :: LL(nmur), GPLs(256)
    real(dp):: mono(154),inv(9),sqrteval(3),logeval(6)
    real(dp) :: g2eval(6),g3eval(21),g4eval(48),g5eval(4)
    real(dp) :: mastsqrt(5)
    real(dp), intent(out) ::   c2_S_nlo_C(3,nmur),cL_S_nlo_C(3,nmur),c3_S_nlo_C(3,nmur)

    call unpack_GPL_1(GPLs, g2eval, g3eval, g4eval, g5eval, mono, inv, sqrteval, logeval, mastsqrt)  

    ! S -> C (Sb -> Cb)

    c2_S_nlo_C(1,:) = Cf_col*(-4 - 3._dp*LL(:)/2._dp - 2*g3eval(5) + logeval(5)*(1._dp/2._dp + logeval(5)) + logeval(6))
    cL_S_nlo_C(1,:) = Cf_col*inv(4)*(-4 - 3._dp*LL(:)/2._dp - 2*g3eval(5) + logeval(5)*(3._dp/2._dp + logeval(5)))*mono(14)
    c3_S_nlo_C(1,:) = Cf_col*(logeval(6) + inv(4)*(-4 - 3._dp*LL(:)/2._dp - 2*g3eval(5) + logeval(5)*(1._dp/2._dp + logeval(5) - &
     &  mono(14))))

    c2_S_nlo_C(2,:) = Cf_col*inv(3)*(-2 - 2*LL(:) + 4*logeval(3) - 2*logeval(5) + 4*logeval(6))
    cL_S_nlo_C(2,:) = Cf_col*inv(3)*inv(4)*(-2 - 2*LL(:) + 4*logeval(3) - 2*logeval(5) + 4*logeval(6))*mono(14)
    c3_S_nlo_C(2,:) = Cf_col*inv(3)*inv(4)*(-2 - 2*LL(:) + 4*logeval(3) - 2*logeval(5) + 4*logeval(6))

    c2_S_nlo_C(3,:) = Cf_col*(LL(:)*(2 - mono(1)) + 1._dp/2._dp*inv(5)**2*mono(1) + logeval(3)*(-4 + 2*mono(1)) + g2eval(4)*inv(3)*(-2 + 2* &
     & mono(1) - mono(2)) + inv(3)*(2*logeval(5) + logeval(1)*(-2 + 2*mono(1) - mono(2)) + logeval(6)*(-2 - 2* &
     & mono(1) + mono(2))) + inv(5)**2*(5*mono(2) - 2*mono(3) + 8*mono(15) - 3*mono(16) + 2*mono(28) - 1._dp/2._dp* &
     & mono(29)))

    cL_S_nlo_C(3,:) = Cf_col*inv(4)*(LL(:)*(2 - mono(1))*mono(14) + (logeval(3)*(-4 + 2*mono(1)) + g2eval(4)*inv(3)*(-2 + 2*mono(1)) + &
     &  inv(3)*(2*logeval(5) + logeval(6)*(-2 - 2*mono(1)) + logeval(1)*(-2 + 2*mono(1))))*mono(14) + (-(g2eval(4)* &
     & inv(3)) + inv(3)*(-logeval(1) + logeval(6)))*mono(2)*mono(14) + inv(5)**2*(2*mono(2) - 2*mono(3) + 5._dp/ &
     & 2._dp*mono(15) - mono(17) + 5*mono(29) - 2*mono(30) + 2*mono(42) - 1._dp/2._dp*mono(43)))

    c3_S_nlo_C(3,:) = Cf_col*(LL(:)*inv(4)*(2 - mono(1)) + inv(4)*(1._dp/2._dp*inv(5)**2*mono(1) + logeval(3)*(-4 + 2*mono(1)) + g2eval(4)* &
     & inv(3)*(-2 + 2*mono(1) - mono(2)) + inv(3)*(2*logeval(5) + logeval(1)*(-2 + 2*mono(1) - mono(2)) + logeval(6)* &
     & (-2 - 2*mono(1) + mono(2))) + inv(5)**2*(3*mono(2) - mono(3) + 6*mono(15) - mono(16) + 2*mono(28) + 1._dp/ &
     & 2._dp*mono(29))))

  end subroutine ci_q_1_nlo

  subroutine ci_g_1_nlo(nmur,ndoubl,LL,GPLs,c2_g_nlo_C,cL_g_nlo_C,c3_g_nlo_C)
    integer, intent(in) :: nmur
    integer, intent(in) :: ndoubl !-- number of massless doublts
    real(dp), intent(in) :: LL(nmur), GPLs(256)
    real(dp):: mono(154),inv(9),sqrteval(3),logeval(6)
    real(dp) :: g2eval(6),g3eval(21),g4eval(48),g5eval(4)
    real(dp) :: mastsqrt(5)

    real(dp), intent(out) ::   c2_g_nlo_C(3,nmur),cL_g_nlo_C(3,nmur),c3_g_nlo_C(3,nmur)

    call unpack_GPL_1(GPLs, g2eval, g3eval, g4eval, g5eval, mono, inv, sqrteval, logeval, mastsqrt)  

    c2_g_nlo_C(1,:) = zero
    cL_g_nlo_C(1,:) = zero
    c3_g_nlo_C(1,:) = zero

    c2_g_nlo_C(2,:) = zero
    cL_g_nlo_C(2,:) = zero
    c3_g_nlo_C(2,:) = zero

    c2_g_nlo_C(3,:) = LL(:)*tr_col*(-1 + 2*mono(1) - 2*mono(2)) + tr_col*(logeval(3)*(2 - 4*mono(1) + 4*mono(2)) + inv(4)**2*(mono(1)*(16* &
     & inv(5)*mono(1) + inv(5)*(-2 - 16*mono(2) + 12*mono(14) - 20*mono(15) + 4*mono(16) - 6*mono(28) + 8*mono(29) - &
     &  4*mono(30) + 4*mono(42) - 4*mono(43))) + inv(4)*(g2eval(4)*mono(14)*(-12 + 12*mono(14)) + mono(1)*(-24* &
     & g2eval(4)*mono(1)*mono(14) + g2eval(4)*(36 - 12*mono(14))*mono(14)) + logeval(1)*(-2 + 4*mono(1) - 4*mono(2) + &
     &  6*mono(14) - 24*mono(15) + 12*mono(16) - 18*mono(28) + 24*mono(29) - 12*mono(30) - 2*mono(42) + 4*mono(43) - &
     &  4*mono(44)) + logeval(5)*(-1 + 2*mono(1) - 2*mono(2) + 9*mono(14) - 30*mono(15) + 18*mono(16) - 15*mono(28) + &
     &  18*mono(29) - 6*mono(30) - mono(42) + 2*mono(43) - 2*mono(44)) + logeval(6)*(2 - 4*mono(1) + 4*mono(2) - 6* &
     & mono(14) + 24*mono(15) - 12*mono(16) + 18*mono(28) - 24*mono(29) + 12*mono(30) + 2*mono(42) - 4*mono(43) + 4* &
     & mono(44)))))

    cL_g_nlo_C(3,:) = tr_col*inv(4)*(LL(:)*(-1 - 2*mono(2))*mono(14) + logeval(3)*(2 + 4*mono(2))*mono(14) + mono(1)*(2*LL(:)*mono(14) - 4* &
     & logeval(3)*mono(14)) + inv(4)*(mono(1)*(8 - 4*mono(14) + mono(1)*(-8 + 4*mono(14) - 4*mono(28)) + 4* &
     & mono(28)) + inv(4)*(mono(1)*(-16*g2eval(4)*mono(1)*mono(14) + mono(14)*(24*g2eval(4) - 20*logeval(1) - 22* &
     & logeval(5) + 20*logeval(6) - 8*g2eval(4)*mono(14))) + mono(14)*(-8*g2eval(4) + (8*g2eval(4) - 12*logeval(1) - &
     &  10*logeval(5) + 12*logeval(6))*mono(14) + logeval(1)*(6 + 12*mono(2) + 16*mono(15) - 8*mono(16) - 2* &
     & mono(28) + 4*mono(29) - 4*mono(30)) + logeval(5)*(7 + 14*mono(2) + 12*mono(15) - 4*mono(16) - mono(28) + 2* &
     & mono(29) - 2*mono(30)) + logeval(6)*(-6 - 12*mono(2) - 16*mono(15) + 8*mono(16) + 2*mono(28) - 4*mono(29) + 4* &
     & mono(30))))))

    c3_g_nlo_C(3,:) = LL(:)*tr_col*inv(4)*(-1 + 2*mono(1) - 2*mono(2)) + tr_col*inv(4)*(logeval(3)*(2 - 4*mono(1) + 4*mono(2)) + inv(4)* &
     & (mono(1)*(4*mono(14) - 4*mono(1)*mono(14)) + inv(4)*(logeval(6)*mono(14)*(4 - 4*mono(15)) + logeval(1)* &
     & mono(14)*(-4 + 4*mono(15)) + mono(1)*(mono(1)*(-8*logeval(1)*mono(14) + 8*logeval(6)*mono(14)) + logeval(1)* &
     & mono(14)*(12 - 4*mono(15)) + logeval(6)*mono(14)*(-12 + 4*mono(15))) + g2eval(4)*(-2 + 4*mono(1) - 4*mono(2) - &
     &  4*mono(15) - 2*mono(28)) + logeval(5)*(1 - 2*mono(1) + 2*mono(2) - 2*mono(14) + 8*mono(15) - 4*mono(16) + &
     &  mono(28) + 2*mono(29) - 2*mono(30)))))

    c2_g_nlo_C = ndoubl*c2_g_nlo_C
    cL_g_nlo_C = ndoubl*cL_g_nlo_C
    c3_g_nlo_C = ndoubl*c3_g_nlo_C

  end subroutine ci_g_1_nlo

end module mod_cis_nlo_1
