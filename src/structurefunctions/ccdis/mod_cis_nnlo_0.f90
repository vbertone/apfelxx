module mod_cis_nnlo_0
  use mod_types
  use mod_consts_dp
  use mod_params
  use mod_gpls, only: get_sqrt14z_0m
  implicit none
  private

  public ::  ci_q_0_nnlo_HQ_ns, ci_g_0_nnlo_HQ

contains

  subroutine unpack_GPL_0(GPLs, g3eval, g4eval, mono, inv, sqrteval, logeval)
    real(dp), intent(in)  :: GPLs(nGPLs)
    real(dp), intent(out) :: g3eval(3), g4eval(8), mono(7), inv(3), sqrteval(1), logeval(6)

    g3eval   = GPLs( 1: 3)
    g4eval   = GPLs( 4:11)
    mono     = GPLs(12:18)
    inv      = GPLs(19:21)
    sqrteval = GPLs(22:22)
    logeval  = GPLs(23:28)
  end subroutine unpack_GPL_0

  subroutine ci_q_0_nnlo_HQ_ns(nmur,nn_f,nn_h,LL,GPLs,c2_D_nnlo_vvHQ_ns,cL_D_nnlo_vvHQ_ns,c3_D_nnlo_vvHQ_ns)
    real(dp), intent(in) :: LL(nmur),GPLs(nGPLs)
    integer, intent(in) :: nmur
    real(dp) :: g3eval(3),g4eval(8),mono(7),inv(3),sqrteval(1),logeval(6)
    real(dp), intent(out) :: c2_D_nnlo_vvHQ_ns(3,nmur),cL_D_nnlo_vvHQ_ns(3,nmur),c3_D_nnlo_vvHQ_ns(3,nmur)
    complex(dp) :: cg3(3),cg4(8),csq(1),clg(6),v(6)

    real(dp), intent(in) :: nn_f,nn_h

    call unpack_GPL_0(GPLs, g3eval, g4eval, mono, inv, sqrteval, logeval)
    !-- delta term in complex arithmetic: for z = mono(6) >= 1/4, sqrt(1-4z) is imaginary (the total stays real)
    cg3 = g3eval; cg4 = g4eval; csq = sqrteval; clg = logeval
    if (mono(6) >= one/four) then
       call get_sqrt14z_0m(mono(6), v)
       csq(1) = v(1); cg3(3) = v(2); cg4(7) = v(3); cg4(8) = v(4); clg(5) = v(5); clg(6) = v(6)
    endif

    ! D -> light quarks (non-singlet) (heavy quark VV0 contribution)
    
    c2_D_nnlo_vvHQ_ns(1,:) = real(Cf_col*nn_h*tr_col*(3355._dp/162._dp + LL*(3 + LL + 4._dp*zeta2/3._dp - clg(4)) - 4._dp*zeta2/3._dp*clg(4) - &
     &  476._dp/9._dp*mono(6) + cg4(7)*(8._dp/3._dp - 16*mono(7)) + cg4(8)*(8._dp/3._dp - 16*mono(7)) - 4._dp/ &
     & 3._dp*clg(6)**3*mono(7) + zeta3*(-14._dp/3._dp + 28*mono(7)) + cg3(3)*(clg(6)*(-8._dp/3._dp + 16* &
     & mono(7)) + 76._dp/9._dp*csq(1) - 184._dp/9._dp*mono(6)*csq(1)) + ln2*(clg(5)**2*(-16._dp/3._dp + &
     &  32*mono(7)) + clg(4)*(clg(5)*(16._dp/3._dp - 32*mono(7)) + 8*clg(4)*mono(7)) + ln2*(ln2*(-32._dp/ &
     & 9._dp + 32*mono(6)**2) + clg(5)*(32._dp/3._dp - 64*mono(7)) + clg(4)*(-8._dp/3._dp + 32*mono(7)) + &
     &  76._dp/9._dp*csq(1) - 184._dp/9._dp*mono(6)*csq(1))) + clg(4)*(184._dp/27._dp - 220._dp/9._dp* &
     & mono(6) + clg(5)*(76._dp/9._dp*csq(1) - 184._dp/9._dp*mono(6)*csq(1)) + clg(4)*(2._dp/9._dp* &
     & clg(4) - 19._dp/9._dp*csq(1) + 46._dp/9._dp*mono(6)*csq(1))) + clg(5)*(clg(5)*(-4._dp/ &
     & 3._dp*clg(5)*mono(7) + clg(6)*(-4._dp/3._dp + 4*mono(7)) - 38._dp/9._dp*csq(1) + 92._dp/9._dp* &
     & mono(6)*csq(1)) + clg(6)*(-4*clg(6)*mono(7) - 76._dp/9._dp*csq(1) + 184._dp/9._dp*mono(6)* &
     & csq(1)))), dp)

    cL_D_nnlo_vvHQ_ns(1,:) = zero
    
    c3_D_nnlo_vvHQ_ns(1,:) = real(Cf_col*nn_h*(1._dp/18._dp + tr_col*(3337._dp/162._dp + LL*(3 + LL + 4._dp*zeta2/3._dp - clg(4)) - 4._dp*zeta2/3._dp* &
     & clg(4) - 476._dp/9._dp*mono(6) + cg4(7)*(8._dp/3._dp - 16*mono(7)) + cg4(8)*(8._dp/3._dp - 16* &
     & mono(7)) - 4._dp/3._dp*clg(6)**3*mono(7) + zeta3*(-14._dp/3._dp + 28*mono(7)) + cg3(3)*(clg(6)*(- &
     & 8._dp/3._dp + 16*mono(7)) + 76._dp/9._dp*csq(1) - 184._dp/9._dp*mono(6)*csq(1)) + ln2*(clg(5)** &
     & 2*(-16._dp/3._dp + 32*mono(7)) + clg(4)*(clg(5)*(16._dp/3._dp - 32*mono(7)) + 8*clg(4)*mono(7)) + &
     &  ln2*(ln2*(-32._dp/9._dp + 32*mono(6)**2) + clg(5)*(32._dp/3._dp - 64*mono(7)) + clg(4)*(-8._dp/ &
     & 3._dp + 32*mono(7)) + 76._dp/9._dp*csq(1) - 184._dp/9._dp*mono(6)*csq(1))) + clg(4)*(184._dp/ &
     & 27._dp - 220._dp/9._dp*mono(6) + clg(5)*(76._dp/9._dp*csq(1) - 184._dp/9._dp*mono(6)*csq(1)) + &
     &  clg(4)*(2._dp/9._dp*clg(4) - 19._dp/9._dp*csq(1) + 46._dp/9._dp*mono(6)*csq(1))) + &
     &  clg(5)*(clg(5)*(-4._dp/3._dp*clg(5)*mono(7) + clg(6)*(-4._dp/3._dp + 4*mono(7)) - 38._dp/ &
     & 9._dp*csq(1) + 92._dp/9._dp*mono(6)*csq(1)) + clg(6)*(-4*clg(6)*mono(7) - 76._dp/9._dp* &
     & csq(1) + 184._dp/9._dp*mono(6)*csq(1))))), dp)

    c2_D_nnlo_vvHQ_ns(2,:) = Cf_col*(nn_h*tr_col*inv(3)*(-logeval(4) + 4._dp/3._dp*logeval(3)*logeval(4)) + LL*(4._dp*LL*nn_h*tr_col/3._dp*inv(3) + nn_h*tr_col* &
     & inv(3)*(1 - 4._dp/3._dp*logeval(3) - 4._dp/3._dp*logeval(4))))

    cL_D_nnlo_vvHQ_ns(2,:) = zero
    
    c3_D_nnlo_vvHQ_ns(2,:) = Cf_col*(nn_h*tr_col*inv(3)*(-logeval(4) + 4._dp/3._dp*logeval(3)*logeval(4)) + LL*(4._dp*LL*nn_h*tr_col/3._dp*inv(3) + nn_h*tr_col* &
     & inv(3)*(1 - 4._dp/3._dp*logeval(3) - 4._dp/3._dp*logeval(4))))

    c2_D_nnlo_vvHQ_ns(3,:) = Cf_col*(nn_h*tr_col*(logeval(4)*(10._dp/3._dp - 4._dp/3._dp*mono(1)) + logeval(3)*logeval(4)*(-4._dp/3._dp + 2._dp/ &
     & 3._dp*mono(1)) + inv(3)*logeval(1)*logeval(4)*(-4._dp/3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2))) + &
     &  LL*(LL*nn_h*tr_col*(-4._dp/3._dp + 2._dp/3._dp*mono(1)) + nn_h*tr_col*(-10._dp/3._dp + 4._dp/3._dp*mono(1) + logeval(3)* &
     & (4._dp/3._dp - 2._dp/3._dp*mono(1)) + logeval(4)*(4._dp/3._dp - 2._dp/3._dp*mono(1)) + inv(3)*logeval(1)* &
     & (4._dp/3._dp - 4._dp/3._dp*mono(1) + 2._dp/3._dp*mono(2)))))

    cL_D_nnlo_vvHQ_ns(3,:) = Cf_col*(nn_h*tr_col*logeval(4)*(4._dp/3._dp - 4._dp/3._dp*mono(1)) + LL*nn_h*tr_col*(-4._dp/3._dp + 4._dp/3._dp*mono(1)))
    
    c3_D_nnlo_vvHQ_ns(3,:) = Cf_col*(nn_h*tr_col*(logeval(4)*(2 - 2._dp/3._dp*mono(1)) + logeval(3)*logeval(4)*(-4._dp/3._dp + 2._dp/3._dp*mono(1)) + &
     &  inv(3)*logeval(1)*logeval(4)*(-4._dp/3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2))) + LL*(LL*nn_h*tr_col*(- &
     & 4._dp/3._dp + 2._dp/3._dp*mono(1)) + nn_h*tr_col*(-2 + 2._dp/3._dp*mono(1) + logeval(3)*(4._dp/3._dp - 2._dp/3._dp* &
     & mono(1)) + logeval(4)*(4._dp/3._dp - 2._dp/3._dp*mono(1)) + inv(3)*logeval(1)*(4._dp/3._dp - 4._dp/3._dp* &
     & mono(1) + 2._dp/3._dp*mono(2)))))

  end subroutine ci_q_0_nnlo_HQ_ns

  subroutine ci_g_0_nnlo_HQ(nmur,nn_f,nn_h,ndoubl,LL,GPLs,c2_g_nnlo_vvHQ,cL_g_nnlo_vvHQ,c3_g_nnlo_vvHQ)
    real(dp), intent(in) :: LL(nmur),GPLs(nGPLs)
    integer, intent(in) :: nmur, ndoubl
    real(dp) :: g3eval(3),g4eval(8),mono(7),inv(3),sqrteval(1),logeval(6)
    real(dp), intent(out) :: c2_g_nnlo_vvHQ(3,nmur),cL_g_nnlo_vvHQ(3,nmur),c3_g_nnlo_vvHQ(3,nmur)

    real(dp), intent(in) :: nn_f,nn_h

    call unpack_GPL_0(GPLs, g3eval, g4eval, mono, inv, sqrteval, logeval)

    ! g -> light quarks (heavy quark VV0 contribution)
    
    c2_g_nnlo_vvHQ(1,:) = zero
    cL_g_nnlo_vvHQ(1,:) = zero
    c3_g_nnlo_vvHQ(1,:) = zero

    c2_g_nnlo_vvHQ(2,:) = zero
    cL_g_nnlo_vvHQ(2,:) = zero
    c3_g_nnlo_vvHQ(2,:) = zero

    c2_g_nnlo_vvHQ(3,:) = nn_h*tr_col*(logeval(4)*(-2._dp/3._dp + 16._dp/3._dp*mono(1) - 16._dp/3._dp*mono(2)) + logeval(1)*logeval(4)*(- &
     & 2._dp/3._dp + 4._dp/3._dp*mono(1) - 4._dp/3._dp*mono(2)) + logeval(3)*logeval(4)*(2._dp/3._dp - 4._dp/3._dp* &
     & mono(1) + 4._dp/3._dp*mono(2))) + LL*(LL*nn_h*tr_col*(2._dp/3._dp - 4._dp/3._dp*mono(1) + 4._dp/3._dp*mono(2)) + nn_h* &
     & tr_col*(2._dp/3._dp - 16._dp/3._dp*mono(1) + 16._dp/3._dp*mono(2) + logeval(3)*(-2._dp/3._dp + 4._dp/3._dp* &
     & mono(1) - 4._dp/3._dp*mono(2)) + logeval(4)*(-2._dp/3._dp + 4._dp/3._dp*mono(1) - 4._dp/3._dp*mono(2)) + &
     &  logeval(1)*(2._dp/3._dp - 4._dp/3._dp*mono(1) + 4._dp/3._dp*mono(2))))

    cL_g_nnlo_vvHQ(3,:) = LL*nn_h*tr_col*mono(1)*(-8._dp/3._dp + 8._dp/3._dp*mono(1)) + nn_h*tr_col*mono(1)*(8._dp/3._dp*logeval(4) - 8._dp/3._dp* &
     & logeval(4)*mono(1))

    c3_g_nnlo_vvHQ(3,:) = zero

    c2_g_nnlo_vvHQ = ndoubl*c2_g_nnlo_vvHQ 
    cL_g_nnlo_vvHQ = ndoubl*cL_g_nnlo_vvHQ
    c3_g_nnlo_vvHQ = ndoubl*c3_g_nnlo_vvHQ

  end subroutine ci_g_0_nnlo_HQ

end module mod_cis_nnlo_0
