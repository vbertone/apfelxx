module mod_cis_nnlo_3
  use mod_types
  use mod_consts_dp
  use mod_params
  use mod_3mexp
  implicit none
  private

  public :: ci_q_3_nnlo_CCCb

contains

  subroutine ci_q_3_nnlo_CCCb(xr3,z,nmur,nn_f,nn_h,LL,c2_S_nnlo_CCCb,cL_S_nnlo_CCCb,c3_S_nnlo_CCCb)
    integer, intent(in) :: nmur
    real(dp), intent(in) :: xr3,z,LL(nmur)
    real(dp), intent(in) :: nn_f,nn_h
    real(dp), intent(out) :: c2_S_nnlo_CCCb(3,nmur),cL_S_nnlo_CCCb(3,nmur),c3_S_nnlo_CCCb(3,nmur)
    real(dp) :: couplingsc2(15,nmur),couplingscL(15,nmur),couplingsc3(15,nmur),approx(15),xr3_use
    integer :: i

    xr3_use = min(max(xr3,buff),onet)

    if (zero < xr3_use .and. xr3_use < three/four) then
      approx = smallmassexp(xr3_use,z)
    elseif (three/four <= xr3_use .and. xr3_use < one-z**2 ) then
      approx = threshexp(xr3_use,z)
    else
      approx = smallmassthreshexp(xr3_use,z)
    endif



    couplingsc2(1,:) = zero
    couplingsc2(2,:) = zero
    couplingsc2(3,:) = zero
    couplingsc2(4,:) = zero
    couplingsc2(5,:) = Cf_col**2*LL(:)
    couplingsc2(6,:) = Ca_col*Cf_col*LL(:)
    couplingsc2(7,:) = zero
    couplingsc2(8,:) = zero
    couplingsc2(9,:) = zero
    couplingsc2(10,:) = zero
    couplingsc2(11,:) = Cf_col**2
    couplingsc2(12,:) = Ca_col*Cf_col
    couplingsc2(13,:) = zero
    couplingsc2(14,:) = Cf_col*nn_h
    couplingsc2(15,:) = zero


    couplingscL(1,:) = zero
    couplingscL(2,:) = zero
    couplingscL(3,:) = Ca_col*Cf_col*LL(:)
    couplingscL(4,:) = Cf_col**2*LL(:)
    couplingscL(5,:) = zero
    couplingscL(6,:) = zero
    couplingscL(7,:) = zero
    couplingscL(8,:) = zero
    couplingscL(9,:) = Cf_col**2
    couplingscL(10,:) = Ca_col*Cf_col
    couplingscL(11,:) = zero
    couplingscL(12,:) = zero
    couplingscL(13,:) = zero
    couplingscL(14,:) = zero
    couplingscL(15,:) = Cf_col*nn_h


    couplingsc3(1,:) = Cf_col**2*LL(:)
    couplingsc3(2,:) = Ca_col*Cf_col*LL(:)
    couplingsc3(3,:) = zero
    couplingsc3(4,:) = zero
    couplingsc3(5,:) = zero
    couplingsc3(6,:) = zero
    couplingsc3(7,:) = Cf_col**2
    couplingsc3(8,:) = Ca_col*Cf_col
    couplingsc3(9,:) = zero
    couplingsc3(10,:) = zero
    couplingsc3(11,:) = zero
    couplingsc3(12,:) = zero
    couplingsc3(13,:) = Cf_col*nn_h
    couplingsc3(14,:) = zero
    couplingsc3(15,:) = zero

    do i = 1, nmur
      c2_S_nnlo_CCCb(3,i) = dot_product(couplingsc2(:,i), approx)
      cL_S_nnlo_CCCb(3,i) = dot_product(couplingscL(:,i), approx)
      c3_S_nnlo_CCCb(3,i) = dot_product(couplingsc3(:,i), approx)
    enddo

  end subroutine ci_q_3_nnlo_CCCb

end module mod_cis_nnlo_3
