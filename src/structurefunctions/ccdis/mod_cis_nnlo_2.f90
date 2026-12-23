module mod_cis_nnlo_2
  use mod_types
  use mod_consts_dp
  use mod_params
  implicit none
  private

  public :: ci_q_2_nnlo_CCb

contains

  subroutine unpack_GPL_2(GPLs, g3eval, mono, inv, sqrteval, logeval)
    implicit none
    real(dp), intent(in)  :: GPLs(nGPLs)
    real(dp), intent(out) :: g3eval(4), mono(26), inv(3), sqrteval(8), logeval(5)

    g3eval   = GPLs( 1: 4)
    mono     = GPLs( 5:30)
    inv      = GPLs(31:33)
    sqrteval = GPLs(34:41)
    logeval  = GPLs(42:46)

  end subroutine unpack_GPL_2

  subroutine ci_q_2_nnlo_CCb(nmur,nn_f,nn_h,LL,GPLs,c2_S_nnlo_CCb,cL_S_nnlo_CCb,c3_S_nnlo_CCb)
    integer, intent(in) :: nmur
    real(dp), intent(in) :: GPLs(256),LL(nmur)
    real(dp) :: g3eval(4),mono(26),inv(3),sqrteval(8),logeval(5)
    real(dp), intent(out) :: c2_S_nnlo_CCb(3,nmur),cL_S_nnlo_CCb(3,nmur),c3_S_nnlo_CCb(3,nmur)
    real(dp), intent(in) :: nn_f,nn_h
    integer :: i

    call unpack_GPL_2(GPLs, g3eval, mono, inv, sqrteval, logeval)

    ! q -> C Cb 

    c2_S_nnlo_CCb(3,:) = Cf_col*nn_h*tr_col*(g3eval(1)*inv(1)**4*inv(2)*(-4._dp/3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2) - 16*mono(4) + &
     &  32._dp/3._dp*mono(5) - 16._dp/3._dp*mono(6) - 200._dp/3._dp*mono(9) - 200._dp/3._dp*mono(10) + 640._dp/3._dp* &
     & mono(11) - 216*mono(12) + 72*mono(13) - 1184._dp/3._dp*mono(15) + 736*mono(16) - 800*mono(17) + 288*mono(18) - &
     &  128._dp/3._dp*mono(20) - 256*mono(21) + 128*mono(22)) + inv(1)**2*(inv(2)**3*(359._dp/54._dp*mono(1)* &
     & sqrteval(1)*sqrteval(5) - 379._dp/27._dp*mono(2)*sqrteval(1)*sqrteval(5) + 311._dp/27._dp*mono(3)*sqrteval(1)* &
     & sqrteval(5) + 241._dp/9._dp*mono(4)*sqrteval(1)*sqrteval(5) - 355._dp/9._dp*mono(5)*sqrteval(1)*sqrteval(5) + &
     &  3436._dp/27._dp*mono(6)*sqrteval(1)*sqrteval(5) - 4538._dp/27._dp*mono(7)*sqrteval(1)*sqrteval(5) + 1076._dp/ &
     & 9._dp*mono(8)*sqrteval(1)*sqrteval(5) + 628._dp/9._dp*mono(9)*sqrteval(1)*sqrteval(5) + 18932._dp/27._dp* &
     & mono(10)*sqrteval(1)*sqrteval(5) - 38632._dp/27._dp*mono(11)*sqrteval(1)*sqrteval(5) + 28520._dp/27._dp* &
     & mono(12)*sqrteval(1)*sqrteval(5) + 13712._dp/9._dp*mono(15)*sqrteval(1)*sqrteval(5) - 88720._dp/27._dp* &
     & mono(16)*sqrteval(1)*sqrteval(5) + 25376._dp/9._dp*mono(17)*sqrteval(1)*sqrteval(5) - 960*mono(20)* &
     & sqrteval(1)*sqrteval(5) + 54464._dp/27._dp*mono(21)*sqrteval(1)*sqrteval(5)) + inv(1)*(inv(1)*inv(2)* &
     & (logeval(3)*(logeval(2)*(2._dp/3._dp - 2._dp/3._dp*mono(1) + 1._dp/3._dp*mono(2) + 8*mono(4) - 16._dp/3._dp* &
     & mono(5) + 8._dp/3._dp*mono(6) + 100._dp/3._dp*mono(9) + 100._dp/3._dp*mono(10) - 320._dp/3._dp*mono(11) + 108* &
     & mono(12) - 36*mono(13) + 592._dp/3._dp*mono(15) - 368*mono(16) + 400*mono(17) - 144*mono(18) + 64._dp/3._dp* &
     & mono(20) + 128*mono(21) - 64*mono(22)) + logeval(4)*(2._dp/3._dp - 2._dp/3._dp*mono(1) + 1._dp/3._dp*mono(2) + &
     &  8*mono(4) - 16._dp/3._dp*mono(5) + 8._dp/3._dp*mono(6) + 100._dp/3._dp*mono(9) + 100._dp/3._dp*mono(10) - &
     &  320._dp/3._dp*mono(11) + 108*mono(12) - 36*mono(13) + 592._dp/3._dp*mono(15) - 368*mono(16) + 400*mono(17) - &
     &  144*mono(18) + 64._dp/3._dp*mono(20) + 128*mono(21) - 64*mono(22))) + g3eval(2)*(4._dp/3._dp - 4._dp/3._dp* &
     & mono(1) + 2._dp/3._dp*mono(2) + 16*mono(4) - 32._dp/3._dp*mono(5) + 16._dp/3._dp*mono(6) + 200._dp/3._dp* &
     & mono(9) + 200._dp/3._dp*mono(10) - 640._dp/3._dp*mono(11) + 216*mono(12) - 72*mono(13) + 1184._dp/3._dp* &
     & mono(15) - 736*mono(16) + 800*mono(17) - 288*mono(18) + 128._dp/3._dp*mono(20) + 256*mono(21) - 128* &
     & mono(22)) + g3eval(3)*(4._dp/3._dp - 4._dp/3._dp*mono(1) + 2._dp/3._dp*mono(2) + 16*mono(4) - 32._dp/3._dp* &
     & mono(5) + 16._dp/3._dp*mono(6) + 200._dp/3._dp*mono(9) + 200._dp/3._dp*mono(10) - 640._dp/3._dp*mono(11) + &
     &  216*mono(12) - 72*mono(13) + 1184._dp/3._dp*mono(15) - 736*mono(16) + 800*mono(17) - 288*mono(18) + 128._dp/ &
     & 3._dp*mono(20) + 256*mono(21) - 128*mono(22)) + logeval(1)*logeval(3)*(4._dp/3._dp - 4._dp/3._dp*mono(1) + &
     &  2._dp/3._dp*mono(2) + 16*mono(4) - 32._dp/3._dp*mono(5) + 16._dp/3._dp*mono(6) + 200._dp/3._dp*mono(9) + &
     &  200._dp/3._dp*mono(10) - 640._dp/3._dp*mono(11) + 216*mono(12) - 72*mono(13) + 1184._dp/3._dp*mono(15) - 736* &
     & mono(16) + 800*mono(17) - 288*mono(18) + 128._dp/3._dp*mono(20) + 256*mono(21) - 128*mono(22)) + g3eval(4)*(- &
     & 4._dp/3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2) - 16*mono(4) + 32._dp/3._dp*mono(5) - 16._dp/3._dp* &
     & mono(6) - 200._dp/3._dp*mono(9) - 200._dp/3._dp*mono(10) + 640._dp/3._dp*mono(11) - 216*mono(12) + 72* &
     & mono(13) - 1184._dp/3._dp*mono(15) + 736*mono(16) - 800*mono(17) + 288*mono(18) - 128._dp/3._dp*mono(20) - &
     &  256*mono(21) + 128*mono(22))) + inv(2)*(inv(2)**2*logeval(3)*(-mono(2) + 2._dp/3._dp*mono(3) - 8*mono(5) - 4* &
     & mono(6) + 16._dp/3._dp*mono(7) - 14*mono(9) - 64*mono(10) + 46*mono(11) - 388._dp/3._dp*mono(12) + 180* &
     & mono(13) - 72*mono(14) - 328._dp/3._dp*mono(15) + 112*mono(16) - 1256*mono(17) + 1760*mono(18) - 720* &
     & mono(19) + 1120._dp/3._dp*mono(20) - 3840*mono(21) + 5280*mono(22) - 2240*mono(23) - 6784._dp/3._dp*mono(24) + &
     &  3840*mono(25) - 1920*mono(26)) + 38._dp/9._dp*logeval(5)*sqrteval(7) - 56._dp/9._dp*logeval(5)*mono(1)* &
     & sqrteval(7) + 34._dp/9._dp*logeval(5)*mono(2)*sqrteval(7) + 140._dp/9._dp*logeval(5)*mono(4)*sqrteval(7) + &
     &  332._dp/9._dp*logeval(5)*mono(5)*sqrteval(7) - 656._dp/9._dp*logeval(5)*mono(6)*sqrteval(7) + 376._dp/9._dp* &
     & logeval(5)*mono(7)*sqrteval(7) + 1504._dp/9._dp*logeval(5)*mono(9)*sqrteval(7) - 2080._dp/9._dp*logeval(5)* &
     & mono(10)*sqrteval(7) + 448._dp/3._dp*logeval(5)*mono(11)*sqrteval(7) + 64._dp/3._dp*logeval(5)*mono(15)* &
     & sqrteval(7) + 832._dp/9._dp*logeval(5)*mono(16)*sqrteval(7)))))

    cL_S_nnlo_CCb(3,:) = Cf_col*nn_h*tr_col*(g3eval(1)*inv(1)**4*(-48 + 144*mono(1) - 144*mono(2) + 48*mono(3))*mono(9) + inv(1)**2*(272*inv(2)** &
     & 2*mono(9)*sqrteval(1)*sqrteval(5) + inv(2)**2*(-38._dp/9._dp*mono(1)*sqrteval(1)*sqrteval(5) + 50._dp/9._dp* &
     & mono(2)*sqrteval(1)*sqrteval(5) - 20._dp/3._dp*mono(4)*sqrteval(1)*sqrteval(5) + 536._dp/9._dp*mono(5)* &
     & sqrteval(1)*sqrteval(5) + (-1076._dp/9._dp*mono(6) + 248._dp/3._dp*mono(7) - 5696._dp/9._dp*mono(10) + &
     &  3824._dp/9._dp*mono(11) - 128*mono(15) + 640._dp/3._dp*mono(16))*sqrteval(1)*sqrteval(5)) + inv(1)*(inv(1)* &
     & (logeval(3)*(logeval(1)*(48 - 144*mono(1) + 144*mono(2) - 48*mono(3)) + logeval(2)*(24 - 72*mono(1) + 72* &
     & mono(2) - 24*mono(3)) + logeval(4)*(24 - 72*mono(1) + 72*mono(2) - 24*mono(3))) + g3eval(2)*(48 - 144* &
     & mono(1) + 144*mono(2) - 48*mono(3)) + g3eval(3)*(48 - 144*mono(1) + 144*mono(2) - 48*mono(3)) + g3eval(4)*(- &
     & 48 + 144*mono(1) - 144*mono(2) + 48*mono(3)))*mono(9) + mono(9)*(inv(2)**2*logeval(3)*(8 + 160*mono(4) + &
     &  mono(2)*(-40 - 48*mono(2) + 160*mono(4) - 288*mono(5)) - 288*mono(5) + mono(1)*(8 - 48*mono(1) + 120* &
     & mono(2) - 320*mono(4) + 576*mono(5))) + inv(2)**2*logeval(3)*(-256 + 512*mono(1) - 256*mono(2))*mono(9)) - &
     &  4._dp/3._dp*logeval(5)*sqrteval(7) + 24*logeval(5)*mono(4)*sqrteval(7) - 88._dp/3._dp*logeval(5)*mono(5)* &
     & sqrteval(7) + mono(1)*(4._dp/3._dp*logeval(5)*sqrteval(7) - 24*logeval(5)*mono(4)*sqrteval(7) + 88._dp/3._dp* &
     & logeval(5)*mono(5)*sqrteval(7)))))

    c3_S_nnlo_CCb(3,:) = Cf_col*nn_h*tr_col*(g3eval(1)*inv(1)**3*inv(2)*(-4._dp/3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2) - 32._dp/3._dp* &
     & mono(4) + 16._dp/3._dp*mono(5) - 8._dp/3._dp*mono(6) - 24*mono(9) - 24*mono(10) + 24*mono(11) - 8*mono(12) - &
     &  128._dp/3._dp*mono(15)) + inv(1)**2*(inv(2)**3*(logeval(3)*(-mono(2) + 2._dp/3._dp*mono(3) - 8*mono(5) + &
     &  8._dp/3._dp*mono(7) - 14*mono(9) - 40*mono(10) + 34*mono(11) - 20*mono(12) + 8*mono(13) - 256._dp/3._dp* &
     & mono(15) + 48*mono(16) - 96*mono(17) + 48*mono(18) + 32._dp/3._dp*mono(20) - 192*mono(21) + 96*mono(22)) + &
     &  359._dp/54._dp*mono(1)*sqrteval(1)*sqrteval(5) - 265._dp/27._dp*mono(2)*sqrteval(1)*sqrteval(5) + 218._dp/ &
     & 27._dp*mono(3)*sqrteval(1)*sqrteval(5) + 241._dp/9._dp*mono(4)*sqrteval(1)*sqrteval(5) - 143._dp/9._dp* &
     & mono(5)*sqrteval(1)*sqrteval(5) + 1774._dp/27._dp*mono(6)*sqrteval(1)*sqrteval(5) - 548._dp/27._dp*mono(7)* &
     & sqrteval(1)*sqrteval(5) + 200._dp/9._dp*mono(8)*sqrteval(1)*sqrteval(5) + 868._dp/9._dp*mono(9)*sqrteval(1)* &
     & sqrteval(5) + 6788._dp/27._dp*mono(10)*sqrteval(1)*sqrteval(5) - 592._dp/27._dp*mono(11)*sqrteval(1)* &
     & sqrteval(5) + 3920._dp/27._dp*mono(12)*sqrteval(1)*sqrteval(5) + 4400._dp/9._dp*mono(15)*sqrteval(1)* &
     & sqrteval(5) + 10832._dp/27._dp*mono(16)*sqrteval(1)*sqrteval(5) + 3296._dp/9._dp*mono(17)*sqrteval(1)* &
     & sqrteval(5) + 704*mono(20)*sqrteval(1)*sqrteval(5) + 14912._dp/27._dp*mono(21)*sqrteval(1)*sqrteval(5)) + &
     &  inv(1)*inv(2)*(g3eval(4)*(-4._dp/3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2) - 32._dp/3._dp*mono(4) + &
     &  16._dp/3._dp*mono(5) - 8._dp/3._dp*mono(6) - 24*mono(9) - 24*mono(10) + 24*mono(11) - 8*mono(12) - 128._dp/ &
     & 3._dp*mono(15)) + g3eval(2)*(4._dp/3._dp - 4._dp/3._dp*mono(1) + 2._dp/3._dp*mono(2) + 32._dp/3._dp*mono(4) - &
     &  16._dp/3._dp*mono(5) + 8._dp/3._dp*mono(6) + 24*mono(9) + 24*mono(10) - 24*mono(11) + 8*mono(12) + 128._dp/ &
     & 3._dp*mono(15)) + g3eval(3)*(4._dp/3._dp - 4._dp/3._dp*mono(1) + 2._dp/3._dp*mono(2) + 32._dp/3._dp*mono(4) - &
     &  16._dp/3._dp*mono(5) + 8._dp/3._dp*mono(6) + 24*mono(9) + 24*mono(10) - 24*mono(11) + 8*mono(12) + 128._dp/ &
     & 3._dp*mono(15)) + logeval(1)*logeval(3)*(4._dp/3._dp - 4._dp/3._dp*mono(1) + 2._dp/3._dp*mono(2) + 32._dp/ &
     & 3._dp*mono(4) - 16._dp/3._dp*mono(5) + 8._dp/3._dp*mono(6) + 24*mono(9) + 24*mono(10) - 24*mono(11) + 8* &
     & mono(12) + 128._dp/3._dp*mono(15)) + logeval(3)*(logeval(2)*(2._dp/3._dp - 2._dp/3._dp*mono(1) + 1._dp/3._dp* &
     & mono(2) + 16._dp/3._dp*mono(4) - 8._dp/3._dp*mono(5) + 4._dp/3._dp*mono(6) + 12*mono(9) + 12*mono(10) - 12* &
     & mono(11) + 4*mono(12) + 64._dp/3._dp*mono(15)) + logeval(4)*(2._dp/3._dp - 2._dp/3._dp*mono(1) + 1._dp/3._dp* &
     & mono(2) + 16._dp/3._dp*mono(4) - 8._dp/3._dp*mono(5) + 4._dp/3._dp*mono(6) + 12*mono(9) + 12*mono(10) - 12* &
     & mono(11) + 4*mono(12) + 64._dp/3._dp*mono(15))) + 38._dp/9._dp*logeval(5)*sqrteval(7) - 44._dp/9._dp* &
     & logeval(5)*mono(1)*sqrteval(7) + 28._dp/9._dp*logeval(5)*mono(2)*sqrteval(7) + 188._dp/9._dp*logeval(5)* &
     & mono(4)*sqrteval(7) + 116._dp/9._dp*logeval(5)*mono(5)*sqrteval(7) - 140._dp/9._dp*logeval(5)*mono(6)* &
     & sqrteval(7) + 100._dp/9._dp*logeval(5)*mono(7)*sqrteval(7) + 736._dp/9._dp*logeval(5)*mono(9)*sqrteval(7) + &
     &  128._dp/9._dp*logeval(5)*mono(10)*sqrteval(7) + 64._dp/3._dp*logeval(5)*mono(11)*sqrteval(7) + 256._dp/3._dp* &
     & logeval(5)*mono(15)*sqrteval(7) + 640._dp/9._dp*logeval(5)*mono(16)*sqrteval(7))))

  end subroutine ci_q_2_nnlo_CCb

end module mod_cis_nnlo_2
