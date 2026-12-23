module mod_cis_nnlo_1
  use mod_types
  use mod_consts_dp
  use mod_params
  use mod_nsq_threshold, only: nsq_threshold
  use mod_gpls, only: get_zcut_nnlo_1
  implicit none
  !-- ci_q_1_nnlo_ns_C takes its regular term from a threshold series when yr = 1-xr is below nsq_tayl_frac*z
  !-- (z <= 1: mod_nsq_threshold, order 24 in yr/z, <= 1e-12 there) or nsq_tayl_ymax_zgt1 (z > 1: taylexp, order 3);
  !-- the exact expression loses digits there
  real(dp), parameter :: nsq_tayl_frac = 0.25_dp, nsq_tayl_ymax_zgt1 = 1e-3_dp
  private

  public :: ci_q_1_nnlo_ns_C, ci_q_1_nnlo_ns_Cb, ci_q_1_nnlo_ps_C, ci_g_1_nnlo

contains

  subroutine unpack_GPL_1(GPLs, g2eval, g3eval, g4eval, g5eval, mono, inv, sqrteval, logeval, mastsqrt)    
    real(dp), intent(in)  :: GPLs(nGPLs)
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

function taylexp(nmur,mono,inv,logeval,g3eval,LL,Cf_lcl,Ca_lcl,tr_lcl,Nf_lcl,Nh_lcl) result(res)
    integer, intent(in) :: nmur
    real(dp) :: res(3,nmur)
    real(dp), intent(in) :: Cf_lcl,Ca_lcl,tr_lcl,Nf_lcl,Nh_lcl
    real(dp), intent(in) :: LL(nmur)
    real(dp), intent(in) :: mono(154),inv(9),logeval(6)
    real(dp), intent(in) :: g3eval(21)

    res(1,:) = LL**2*(Cf_lcl*(-0.916666666666667_dp*Ca_lcl*(-2 + mono(1)) + 0.3333333333333333_dp*Nf_lcl*tr_lcl*(-2 + mono(1)) + 0.666666666666667_dp*Nh_lcl*tr_lcl*(-2 + mono(1))) + Cf_lcl**2* &
     & (2*logeval(3)*(-2 + mono(1)) + 0.0833333333333333_dp*(-12 - 18*mono(1) + 8*mono(2) + 3*mono(3)))) + LL*(Cf_lcl**2*(logeval(5)**2*(2 - mono(1)) + &
     &  6.57973626739291_dp*(-2 + mono(1)) + 2*g3eval(5)*(-2 + mono(1)) - 6*logeval(3)**2*(-2 + mono(1)) - 0.3333333333333333_dp*logeval(6)*mono(1)*(-24 + 8* &
     & mono(1) + 3*mono(2)) + 0.1666666666666667_dp*logeval(5)*(12 - 30*mono(1) + 8*mono(2) + 3*mono(3)) + (0.02777777777777778_dp*(156*mono(3) - 90* &
     & mono(16) + 600*mono(17) + 27*mono(29) - 378*mono(30) + 495*mono(31) + 108*mono(42) + 108*mono(43) - 342*mono(44) + 60*mono(45) - 468*mono(56) - 261* &
     & mono(57) + 174*mono(58) + 14*mono(59)))/mono(14)**4 + logeval(3)*(4*logeval(5)*(-2 + mono(1)) - 8*logeval(6)*(-2 + mono(1)) - (0.3333333333333333_dp* &
     & (12*mono(3) - 10*mono(16) + 40*mono(17) + 9*mono(29) - 36*mono(30) + 18*mono(31) - 12*mono(42) + 36*mono(43) - 18*mono(44) + 54*mono(56) - 48* &
     & mono(57) + 16*mono(58) + 7*mono(59)))/mono(14)**4)) + Cf_lcl*(Nh_lcl*tr_lcl*(-1.333333333333333_dp*logeval(3)*(-2 + mono(1)) - 1.333333333333333_dp*logeval(6)*(- &
     & 2 + mono(1)) - (0.1111111111111111_dp*(12*mono(3) - 10*mono(16) + 40*mono(17) + 9*mono(29) - 36*mono(30) + 18*mono(31) - 12*mono(42) + 36*mono(43) - &
     &  18*mono(44) + 24*mono(56) - 9*mono(57) + 4*mono(58) + 2*mono(59)))/mono(14)**4) + Nf_lcl*tr_lcl*(-1.333333333333333_dp*logeval(3)*(-2 + mono(1)) + &
     &  0.666666666666667_dp*logeval(5)*(-2 + mono(1)) - 1.333333333333333_dp*logeval(6)*(-2 + mono(1)) - (0.1111111111111111_dp*(12*mono(3) - 10*mono(16) + &
     &  40*mono(17) + 9*mono(29) - 36*mono(30) + 18*mono(31) - 12*mono(42) + 36*mono(43) - 18*mono(44) + 56*mono(56) - 37*mono(57) + 8*mono(58) + 4* &
     & mono(59)))/mono(14)**4) + Ca_lcl*(1.644934066848226_dp*(-2 + mono(1)) + 3.666666666666667_dp*logeval(3)*(-2 + mono(1)) - 1.833333333333333_dp*logeval(5)* &
     & (-2 + mono(1)) + 3.666666666666667_dp*logeval(6)*(-2 + mono(1)) + (0.02777777777777778_dp*(132*mono(3) - 110*mono(16) + 440*mono(17) + 99*mono(29) - &
     &  396*mono(30) + 198*mono(31) - 132*mono(42) + 396*mono(43) - 198*mono(44) + 664*mono(56) - 503*mono(57) + 88*mono(58) + 35*mono(59)))/mono(14)**4))) + &
     &  Cf_lcl**2*(logeval(5)**3*(2 - mono(1)) + 4*logeval(3)**3*(-2 + mono(1)) + 0.3333333333333333_dp*logeval(6)**2*(12 - 30*mono(1) + 8*mono(2) + 3*mono(3)) + &
     &  pi**2*(-1.333333333333333_dp*logeval(3)*(-2 + mono(1)) + 0.666666666666667_dp*logeval(5)*(-2 + mono(1)) - 1.333333333333333_dp*logeval(6)*(-2 + &
     &  mono(1)) - (0.02777777777777778_dp*(6*mono(3) - 4*mono(16) + 27*mono(17) - 24*mono(30) + 8*mono(31) + 144*mono(42) - 132*mono(43) + 32*mono(44) + 13* &
     & mono(45)))/mono(14)**3) - (0.1666666666666667_dp*g3eval(5)*(24*mono(3) - 20*mono(16) + 86*mono(17) + 18*mono(29) - 76*mono(30) + 63*mono(31) - 24* &
     & mono(42) + 72*mono(43) - 60*mono(44) + 8*mono(45) + 48*mono(56) - 30*mono(57) + 8*mono(58) + 3*mono(59)))/mono(14)**4 + logeval(5)**2*(2*logeval(6)*(- &
     & 2 + mono(1)) + (0.0833333333333333_dp*(24*mono(3) - 20*mono(16) + 86*mono(17) + 18*mono(29) - 76*mono(30) + 63*mono(31) - 24*mono(42) + 72*mono(43) - &
     &  60*mono(44) + 8*mono(45) + 84*mono(56) - 72*mono(57) + 16*mono(58) + 6*mono(59)))/mono(14)**4) + logeval(3)**2*(-6*logeval(5)*(-2 + mono(1)) + 12* &
     & logeval(6)*(-2 + mono(1)) + (0.0833333333333333_dp*(48*mono(3) - 40*mono(16) + 154*mono(17) + 36*mono(29) - 140*mono(30) + 45*mono(31) - 48*mono(42) + &
     &  144*mono(43) - 48*mono(44) - 8*mono(45) + 372*mono(56) - 258*mono(57) + 76*mono(58) + 35*mono(59)))/mono(14)**4) + logeval(3)*(-4*g3eval(5)*(-2 + &
     &  mono(1)) + 4*logeval(5)**2*(-2 + mono(1)) + 8*logeval(6)**2*(-2 + mono(1)) + (0.666666666666667_dp*logeval(6)*(12*mono(3) - 10*mono(16) + 40* &
     & mono(17) + 9*mono(29) - 36*mono(30) + 18*mono(31) - 12*mono(42) + 36*mono(43) - 18*mono(44) + 66*mono(56) - 54*mono(57) + 16*mono(58) + 7* &
     & mono(59)))/mono(14)**4 - (0.01388888888888889_dp*(1158*mono(3) - 964*mono(16) + 4610*mono(17) + 720*mono(29) - 3956*mono(30) + 3759*mono(31) - 288* &
     & mono(42) + 3168*mono(43) - 3420*mono(44) + 40*mono(45) + 36*mono(56) - 2016*mono(57) + 916*mono(58) + 90*mono(59)))/mono(14)**4 + logeval(5)*(-8* &
     & logeval(6)*(-2 + mono(1)) - (0.3333333333333333_dp*(12*mono(3) - 10*mono(16) + 40*mono(17) + 9*mono(29) - 36*mono(30) + 18*mono(31) - 12*mono(42) + &
     &  36*mono(43) - 18*mono(44) + 78*mono(56) - 60*mono(57) + 16*mono(58) + 7*mono(59)))/mono(14)**4)) + logeval(6)*(-4*g3eval(5)*(-2 + mono(1)) + &
     &  (0.02777777777777778_dp*(-363*mono(3) + 302*mono(16) - 1340*mono(17) - 198*mono(29) + 1170*mono(30) - 777*mono(31) - 72*mono(42) - 774*mono(43) + &
     &  920*mono(44) + 80*mono(45) + 648*mono(56) + 630*mono(57) - 370*mono(58) - 27*mono(59) + 72*mono(70) - 96*mono(71) - 12*mono(72) - 64*mono(85) + 53* &
     & mono(86) + 54*mono(100)))/mono(14)**4) + logeval(5)*(2*g3eval(5)*(-2 + mono(1)) + 0.3333333333333333_dp*logeval(6)*(-24 + 36*mono(1) - 8*mono(2) - 3* &
     & mono(3)) - (0.02777777777777778_dp*(-207*mono(3) + 212*mono(16) - 740*mono(17) - 171*mono(29) + 792*mono(30) - 282*mono(31) + 36*mono(42) - 666* &
     & mono(43) + 578*mono(44) + 140*mono(45) + 180*mono(56) + 369*mono(57) - 196*mono(58) - 13*mono(59) + 72*mono(70) - 96*mono(71) - 12*mono(72) - 64* &
     & mono(85) + 53*mono(86) + 54*mono(100)))/mono(14)**4) - (0.0000462962962962963_dp*(-337191*mono(3) + 224900*mono(16) - 1318214*mono(17) - 110400* &
     & mono(29) + 969500*mono(30) - 1396371*mono(31) - 194400*mono(42) - 350400*mono(43) + 1051200*mono(44) - 355564*mono(45) + 388800*mono(56) + 289200* &
     & mono(57) - 233000*mono(58) - 38491*mono(59) - 38400*mono(71) + 15600*mono(72) + 32400*mono(86) + 345600*mono(56)*zeta3 - 172800*mono(57)* &
     & zeta3))/mono(14)**4) + Cf_lcl*(Nh_lcl*tr_lcl*(1.333333333333333_dp*logeval(3)*logeval(5)*(-2 + mono(1)) - 0.666666666666667_dp*logeval(5)**2*(-2 + mono(1)) + &
     &  logeval(5)*(1.333333333333333_dp*logeval(6)*(-2 + mono(1)) + (0.1111111111111111_dp*(12*mono(3) - 10*mono(16) + 40*mono(17) + 9*mono(29) - 36* &
     & mono(30) + 18*mono(31) - 12*mono(42) + 36*mono(43) - 18*mono(44) + 24*mono(56) - 9*mono(57) + 4*mono(58) + 2*mono(59)))/mono(14)**4)) + Nf_lcl*tr_lcl*(- &
     & 2.193245422464302_dp*(-2 + mono(1)) + 1.333333333333333_dp*logeval(3)**2*(-2 + mono(1)) + 0.3333333333333333_dp*logeval(5)**2*(-2 + mono(1)) + &
     &  1.333333333333333_dp*logeval(6)**2*(-2 + mono(1)) + (0.2222222222222222_dp*logeval(6)*(12*mono(3) - 10*mono(16) + 40*mono(17) + 9*mono(29) - 36* &
     & mono(30) + 18*mono(31) - 12*mono(42) + 36*mono(43) - 18*mono(44) + 56*mono(56) - 37*mono(57) + 8*mono(58) + 4*mono(59)))/mono(14)**4 - &
     &  (0.001851851851851852_dp*(2334*mono(3) - 1890*mono(16) + 8976*mono(17) + 1620*mono(29) - 8370*mono(30) + 7884*mono(31) - 2280*mono(42) + 9720* &
     & mono(43) - 8370*mono(44) + 696*mono(45) + 7360*mono(56) - 6320*mono(57) + 1790*mono(58) + 379*mono(59)))/mono(14)**4 + logeval(5)*(- &
     & 1.333333333333333_dp*logeval(6)*(-2 + mono(1)) - (0.1111111111111111_dp*(12*mono(3) - 10*mono(16) + 40*mono(17) + 9*mono(29) - 36*mono(30) + 18* &
     & mono(31) - 12*mono(42) + 36*mono(43) - 18*mono(44) + 56*mono(56) - 37*mono(57) + 8*mono(58) + 4*mono(59)))/mono(14)**4) + logeval(3)*(- &
     & 1.333333333333333_dp*logeval(5)*(-2 + mono(1)) + 2.666666666666667_dp*logeval(6)*(-2 + mono(1)) + (0.2222222222222222_dp*(12*mono(3) - 10*mono(16) + &
     &  40*mono(17) + 9*mono(29) - 36*mono(30) + 18*mono(31) - 12*mono(42) + 36*mono(43) - 18*mono(44) + 56*mono(56) - 37*mono(57) + 8*mono(58) + 4* &
     & mono(59)))/mono(14)**4)) + Ca_lcl*(-3.666666666666667_dp*logeval(6)**2*(-2 + mono(1)) - (0.0833333333333333_dp*g3eval(5)*mono(1)*(12*mono(2) - 8* &
     & mono(15) + 24*mono(16) - 22*mono(29) + 6*mono(30) - 6*mono(42) + 2*mono(43) + mono(44)))/mono(14)**3 + (0.04166666666666667_dp*logeval(5)**2*(12* &
     & mono(3) - 8*mono(16) + 24*mono(17) - 22*mono(30) + 6*mono(31) + 44*mono(42) - 28*mono(43) + 2*mono(44) + mono(45)))/mono(14)**3 - &
     &  (0.04166666666666667_dp*logeval(3)**2*(12*mono(3) - 8*mono(16) + 24*mono(17) - 22*mono(30) + 6*mono(31) - 176*mono(42) + 82*mono(43) + 2*mono(44) + &
     &  mono(45)))/mono(14)**3 + pi**2*(0.3333333333333333_dp*logeval(3)*(2 - mono(1)) + 0.3333333333333333_dp*logeval(6)*(2 - mono(1)) + &
     &  0.1666666666666667_dp*logeval(5)*(-2 + mono(1)) - (0.01388888888888889_dp*(24*mono(3) - 20*mono(16) + 92*mono(17) + 18*mono(29) - 80*mono(30) + 60* &
     & mono(31) - 24*mono(42) + 72*mono(43) - 58*mono(44) + 6*mono(45) + 136*mono(56) - 74*mono(57) + 10*mono(58) + 5*mono(59)))/mono(14)**4) + logeval(3)* &
     & (3.666666666666667_dp*logeval(5)*(-2 + mono(1)) - 7.33333333333333_dp*logeval(6)*(-2 + mono(1)) - (0.00694444444444444_dp*(606*mono(3) - 616* &
     & mono(16) + 2424*mono(17) + 684*mono(29) - 2512*mono(30) + 876*mono(31) - 1056*mono(42) + 2880*mono(43) - 1256*mono(44) - 282*mono(45) + 4952* &
     & mono(56) - 3664*mono(57) + 544*mono(58) + 235*mono(59)))/mono(14)**4) - (0.01388888888888889_dp*logeval(6)*(303*mono(3) - 308*mono(16) + 1454* &
     & mono(17) + 342*mono(29) - 1512*mono(30) + 600*mono(31) - 528*mono(42) + 1656*mono(43) - 964*mono(44) - 148*mono(45) + 2656*mono(56) - 1778*mono(57) + &
     &  244*mono(58) + 128*mono(59) + 72*mono(70) - 96*mono(71) - 12*mono(72) - 64*mono(85) + 53*mono(86) + 54*mono(100)))/mono(14)**4 + logeval(5)* &
     & (3.666666666666667_dp*logeval(6)*(-2 + mono(1)) + (0.01388888888888889_dp*(39*mono(3) - 88*mono(16) + 574*mono(17) + 144*mono(29) - 720*mono(30) + &
     &  204*mono(31) - 264*mono(42) + 864*mono(43) - 568*mono(44) - 148*mono(45) + 1328*mono(56) - 772*mono(57) + 68*mono(58) + 58*mono(59) + 72*mono(70) - &
     &  96*mono(71) - 12*mono(72) - 64*mono(85) + 53*mono(86) + 54*mono(100)))/mono(14)**4) + (0.00002314814814814815_dp*(349689*mono(3) - 329400*mono(16) + &
     &  1300356*mono(17) + 337800*mono(29) - 1519000*mono(30) + 1201734*mono(31) - 537600*mono(42) + 2187600*mono(43) - 1762100*mono(44) + 17406*mono(45) + &
     &  1408000*mono(56) - 1323200*mono(57) + 377900*mono(58) + 97564*mono(59) - 38400*mono(71) + 15600*mono(72) + 32400*mono(86) - 216000*mono(56)*zeta3 + &
     &  108000*mono(57)*zeta3))/mono(14)**4))

    res(2,:) = LL**2*(Cf_lcl*(-0.916666666666667_dp*Ca_lcl*inv(4)*(-2 + mono(1))*mono(14) + 0.3333333333333333_dp*Nf_lcl*tr_lcl*inv(4)*(-2 + mono(1))*mono(14) + &
     &  0.666666666666667_dp*Nh_lcl*tr_lcl*inv(4)*(-2 + mono(1))*mono(14)) + Cf_lcl**2*(2*inv(4)*logeval(3)*(-2 + mono(1))*mono(14) + 0.0833333333333333_dp*inv(4)*(-12 - &
     &  18*mono(1) + 8*mono(2) + 3*mono(3))*mono(14))) + LL*(Cf_lcl**2*(6.57973626739291_dp*inv(4)*(-2 + mono(1))*mono(14) + 2*g3eval(5)*inv(4)*(-2 + mono(1))* &
     & mono(14) - 6*inv(4)*logeval(3)**2*(-2 + mono(1))*mono(14) - inv(4)*logeval(5)**2*(-2 + mono(1))*mono(14) + 0.1666666666666667_dp*inv(4)*logeval(5)* &
     & (24 - 36*mono(1) + 8*mono(2) + 3*mono(3))*mono(14) - 0.3333333333333333_dp*inv(4)*logeval(6)*(6 - 27*mono(1) + 8*mono(2) + 3*mono(3))*mono(14) + &
     &  (0.02777777777777778_dp*inv(4)*(312*mono(3) - 198*mono(16) + 618*mono(17) + 63*mono(29) - 396*mono(30) + 333*mono(31) + 108*mono(42) + 54*mono(43) - &
     &  180*mono(44) + 66*mono(45) - 468*mono(56) - 261*mono(57) + 174*mono(58) + 14*mono(59)))/mono(14)**3 + logeval(3)*(4*inv(4)*logeval(5)*(-2 + mono(1))* &
     & mono(14) - 8*inv(4)*logeval(6)*(-2 + mono(1))*mono(14) - (0.3333333333333333_dp*inv(4)*(24*mono(3) - 22*mono(16) + 34*mono(17) + 21*mono(29) - 30* &
     & mono(30) + 12*mono(31) - 12*mono(42) + 18*mono(43) - 12*mono(44) + 54*mono(56) - 48*mono(57) + 16*mono(58) + 7*mono(59)))/mono(14)**3)) + Cf_lcl*(Nh_lcl*tr_lcl*(- &
     & 1.333333333333333_dp*inv(4)*logeval(3)*(-2 + mono(1))*mono(14) - 1.333333333333333_dp*inv(4)*logeval(6)*(-2 + mono(1))*mono(14) - &
     &  (0.1111111111111111_dp*inv(4)*(24*mono(3) - 22*mono(16) + 34*mono(17) + 21*mono(29) - 30*mono(30) + 12*mono(31) - 12*mono(42) + 18*mono(43) - 12* &
     & mono(44) + 24*mono(56) - 9*mono(57) + 4*mono(58) + 2*mono(59)))/mono(14)**3) + Nf_lcl*tr_lcl*(-1.333333333333333_dp*inv(4)*logeval(3)*(-2 + mono(1))* &
     & mono(14) + 0.666666666666667_dp*inv(4)*logeval(5)*(-2 + mono(1))*mono(14) - 1.333333333333333_dp*inv(4)*logeval(6)*(-2 + mono(1))*mono(14) - &
     &  (0.1111111111111111_dp*inv(4)*(24*mono(3) - 22*mono(16) + 34*mono(17) + 21*mono(29) - 30*mono(30) + 12*mono(31) - 12*mono(42) + 18*mono(43) - 12* &
     & mono(44) + 56*mono(56) - 37*mono(57) + 8*mono(58) + 4*mono(59)))/mono(14)**3) + Ca_lcl*(1.644934066848226_dp*inv(4)*(-2 + mono(1))*mono(14) + &
     &  3.666666666666667_dp*inv(4)*logeval(3)*(-2 + mono(1))*mono(14) - 1.833333333333333_dp*inv(4)*logeval(5)*(-2 + mono(1))*mono(14) + &
     &  3.666666666666667_dp*inv(4)*logeval(6)*(-2 + mono(1))*mono(14) + (0.02777777777777778_dp*inv(4)*(264*mono(3) - 242*mono(16) + 374*mono(17) + 231* &
     & mono(29) - 330*mono(30) + 132*mono(31) - 132*mono(42) + 198*mono(43) - 132*mono(44) + 664*mono(56) - 503*mono(57) + 88*mono(58) + 35* &
     & mono(59)))/mono(14)**3))) + Cf_lcl**2*(4*inv(4)*logeval(3)**3*(-2 + mono(1))*mono(14) - inv(4)*logeval(5)**3*(-2 + mono(1))*mono(14) + &
     &  0.3333333333333333_dp*inv(4)*logeval(6)**2*(24 - 36*mono(1) + 8*mono(2) + 3*mono(3))*mono(14) + pi**2*(-1.333333333333333_dp*inv(4)*logeval(3)*(-2 + &
     &  mono(1))*mono(14) + 0.666666666666667_dp*inv(4)*logeval(5)*(-2 + mono(1))*mono(14) - 1.333333333333333_dp*inv(4)*logeval(6)*(-2 + mono(1))*mono(14) - &
     &  (0.02777777777777778_dp*inv(4)*(14*mono(3) - 12*mono(16) + 19*mono(17) - 4*mono(30) + 8*mono(31) + 144*mono(42) - 132*mono(43) + 32*mono(44) + 13* &
     & mono(45)))/mono(14)**2) - (0.1666666666666667_dp*g3eval(5)*inv(4)*(48*mono(3) - 44*mono(16) + 82*mono(17) + 42*mono(29) - 72*mono(30) + 43*mono(31) - &
     &  24*mono(42) + 36*mono(43) - 28*mono(44) + 8*mono(45) + 48*mono(56) - 30*mono(57) + 8*mono(58) + 3*mono(59)))/mono(14)**3 + logeval(5)**2*(2*inv(4)* &
     & logeval(6)*(-2 + mono(1))*mono(14) + (0.0833333333333333_dp*inv(4)*(48*mono(3) - 44*mono(16) + 82*mono(17) + 42*mono(29) - 72*mono(30) + 43*mono(31) - &
     &  24*mono(42) + 36*mono(43) - 28*mono(44) + 8*mono(45) + 108*mono(56) - 84*mono(57) + 16*mono(58) + 6*mono(59)))/mono(14)**3) + logeval(3)**2*(-6* &
     & inv(4)*logeval(5)*(-2 + mono(1))*mono(14) + 12*inv(4)*logeval(6)*(-2 + mono(1))*mono(14) + (0.0833333333333333_dp*inv(4)*(96*mono(3) - 88*mono(16) + &
     &  122*mono(17) + 84*mono(29) - 108*mono(30) + 29*mono(31) - 48*mono(42) + 72*mono(43) - 44*mono(44) - 8*mono(45) + 372*mono(56) - 258*mono(57) + 76* &
     & mono(58) + 35*mono(59)))/mono(14)**3) + logeval(3)*(-4*g3eval(5)*inv(4)*(-2 + mono(1))*mono(14) + 4*inv(4)*logeval(5)**2*(-2 + mono(1))*mono(14) + 8* &
     & inv(4)*logeval(6)**2*(-2 + mono(1))*mono(14) + (0.666666666666667_dp*inv(4)*logeval(6)*(24*mono(3) - 22*mono(16) + 34*mono(17) + 21*mono(29) - 30* &
     & mono(30) + 12*mono(31) - 12*mono(42) + 18*mono(43) - 12*mono(44) + 72*mono(56) - 57*mono(57) + 16*mono(58) + 7*mono(59)))/mono(14)**3 - &
     &  (0.01388888888888889_dp*inv(4)*(2662*mono(3) - 2116*mono(16) + 5558*mono(17) + 1584*mono(29) - 4332*mono(30) + 2961*mono(31) - 288*mono(42) + 1872* &
     & mono(43) - 2144*mono(44) + 508*mono(45) + 36*mono(56) - 2016*mono(57) + 916*mono(58) + 90*mono(59)))/mono(14)**3 + logeval(5)*(-8*inv(4)*logeval(6)*(- &
     & 2 + mono(1))*mono(14) - (0.3333333333333333_dp*inv(4)*(24*mono(3) - 22*mono(16) + 34*mono(17) + 21*mono(29) - 30*mono(30) + 12*mono(31) - 12* &
     & mono(42) + 18*mono(43) - 12*mono(44) + 90*mono(56) - 66*mono(57) + 16*mono(58) + 7*mono(59)))/mono(14)**3)) + logeval(6)*(-4*g3eval(5)*inv(4)*(-2 + &
     &  mono(1))*mono(14) + (0.02777777777777778_dp*inv(4)*(-963*mono(3) + 698*mono(16) - 1810*mono(17) - 432*mono(29) + 1302*mono(30) - 1018*mono(31) - 396* &
     & mono(43) + 698*mono(44) - 202*mono(45) + 504*mono(56) + 720*mono(57) - 442*mono(58) - 59*mono(59) + 72*mono(70) - 144*mono(71) + 38*mono(72) - 64* &
     & mono(85) + 98*mono(86) + 54*mono(100)))/mono(14)**3) + logeval(5)*(2*g3eval(5)*inv(4)*(-2 + mono(1))*mono(14) - 0.3333333333333333_dp*inv(4)* &
     & logeval(6)*(42 - 45*mono(1) + 8*mono(2) + 3*mono(3))*mono(14) - (0.02777777777777778_dp*inv(4)*(-651*mono(3) + 500*mono(16) - 1192*mono(17) - 369* &
     & mono(29) + 906*mono(30) - 685*mono(31) + 108*mono(42) - 342*mono(43) + 518*mono(44) - 136*mono(45) + 36*mono(56) + 459*mono(57) - 268*mono(58) - 45* &
     & mono(59) + 72*mono(70) - 144*mono(71) + 38*mono(72) - 64*mono(85) + 98*mono(86) + 54*mono(100)))/mono(14)**3) - (0.0000462962962962963_dp*inv(4)*(- &
     & 592191*mono(3) + 433700*mono(16) - 1531614*mono(17) - 196800*mono(29) + 1061700*mono(30) - 1180121*mono(31) - 194400*mono(42) - 134400*mono(43) + &
     &  618800*mono(44) - 350464*mono(45) + 388800*mono(56) + 289200*mono(57) - 261800*mono(58) - 21991*mono(59) - 38400*mono(71) + 42600*mono(72) + 32400* &
     & mono(86) + 345600*mono(56)*zeta3 - 172800*mono(57)*zeta3))/mono(14)**3) + Cf_lcl*(Nh_lcl*tr_lcl*(1.333333333333333_dp*inv(4)*logeval(3)*logeval(5)*(-2 + &
     &  mono(1))*mono(14) - 0.666666666666667_dp*inv(4)*logeval(5)**2*(-2 + mono(1))*mono(14) + logeval(5)*(1.333333333333333_dp*inv(4)*logeval(6)*(-2 + &
     &  mono(1))*mono(14) + (0.1111111111111111_dp*inv(4)*(24*mono(3) - 22*mono(16) + 34*mono(17) + 21*mono(29) - 30*mono(30) + 12*mono(31) - 12*mono(42) + &
     &  18*mono(43) - 12*mono(44) + 24*mono(56) - 9*mono(57) + 4*mono(58) + 2*mono(59)))/mono(14)**3)) + Nf_lcl*tr_lcl*(-2.193245422464302_dp*inv(4)*(-2 + mono(1))* &
     & mono(14) + 1.333333333333333_dp*inv(4)*logeval(3)**2*(-2 + mono(1))*mono(14) + 0.3333333333333333_dp*inv(4)*logeval(5)**2*(-2 + mono(1))*mono(14) + &
     &  1.333333333333333_dp*inv(4)*logeval(6)**2*(-2 + mono(1))*mono(14) + (0.2222222222222222_dp*inv(4)*logeval(6)*(24*mono(3) - 22*mono(16) + 34* &
     & mono(17) + 21*mono(29) - 30*mono(30) + 12*mono(31) - 12*mono(42) + 18*mono(43) - 12*mono(44) + 56*mono(56) - 37*mono(57) + 8*mono(58) + 4* &
     & mono(59)))/mono(14)**3 - (0.001851851851851852_dp*inv(4)*(4314*mono(3) - 4050*mono(16) + 9606*mono(17) + 4260*mono(29) - 9210*mono(30) + 5274* &
     & mono(31) - 2280*mono(42) + 5040*mono(43) - 4890*mono(44) + 786*mono(45) + 7360*mono(56) - 6320*mono(57) + 1790*mono(58) + 379*mono(59)))/mono(14)**3 + &
     &  logeval(5)*(-1.333333333333333_dp*inv(4)*logeval(6)*(-2 + mono(1))*mono(14) - (0.1111111111111111_dp*inv(4)*(24*mono(3) - 22*mono(16) + 34*mono(17) + &
     &  21*mono(29) - 30*mono(30) + 12*mono(31) - 12*mono(42) + 18*mono(43) - 12*mono(44) + 56*mono(56) - 37*mono(57) + 8*mono(58) + 4*mono(59)))/mono(14)** &
     & 3) + logeval(3)*(-1.333333333333333_dp*inv(4)*logeval(5)*(-2 + mono(1))*mono(14) + 2.666666666666667_dp*inv(4)*logeval(6)*(-2 + mono(1))*mono(14) + &
     &  (0.2222222222222222_dp*inv(4)*(24*mono(3) - 22*mono(16) + 34*mono(17) + 21*mono(29) - 30*mono(30) + 12*mono(31) - 12*mono(42) + 18*mono(43) - 12* &
     & mono(44) + 56*mono(56) - 37*mono(57) + 8*mono(58) + 4*mono(59)))/mono(14)**3)) + Ca_lcl*(-3.666666666666667_dp*inv(4)*logeval(6)**2*(-2 + mono(1))* &
     & mono(14) - (0.0833333333333333_dp*g3eval(5)*inv(4)*mono(1)*(8*mono(2) - 8*mono(15) + 13*mono(16) - 6*mono(29) + 6*mono(30) - 6*mono(42) + 2*mono(43) + &
     &  mono(44)))/mono(14)**2 + (0.04166666666666667_dp*inv(4)*logeval(5)**2*(8*mono(3) - 8*mono(16) + 13*mono(17) - 6*mono(30) + 6*mono(31) + 44*mono(42) - &
     &  28*mono(43) + 2*mono(44) + mono(45)))/mono(14)**2 - (0.04166666666666667_dp*inv(4)*logeval(3)**2*(8*mono(3) - 8*mono(16) + 13*mono(17) - 6*mono(30) + &
     &  6*mono(31) - 176*mono(42) + 82*mono(43) + 2*mono(44) + mono(45)))/mono(14)**2 + pi**2*(-0.3333333333333333_dp*inv(4)*logeval(3)*(-2 + mono(1))* &
     & mono(14) + 0.1666666666666667_dp*inv(4)*logeval(5)*(-2 + mono(1))*mono(14) - 0.3333333333333333_dp*inv(4)*logeval(6)*(-2 + mono(1))*mono(14) - &
     &  (0.01388888888888889_dp*inv(4)*(48*mono(3) - 44*mono(16) + 76*mono(17) + 42*mono(29) - 68*mono(30) + 37*mono(31) - 24*mono(42) + 36*mono(43) - 30* &
     & mono(44) + 6*mono(45) + 136*mono(56) - 74*mono(57) + 10*mono(58) + 5*mono(59)))/mono(14)**3) + logeval(3)*(3.666666666666667_dp*inv(4)*logeval(5)*(- &
     & 2 + mono(1))*mono(14) - 7.33333333333333_dp*inv(4)*logeval(6)*(-2 + mono(1))*mono(14) - (0.00694444444444444_dp*inv(4)*(1910*mono(3) - 1720*mono(16) + &
     &  2720*mono(17) + 1596*mono(29) - 2368*mono(30) + 859*mono(31) - 1056*mono(42) + 1512*mono(43) - 1008*mono(44) - 132*mono(45) + 4952*mono(56) - 3664* &
     & mono(57) + 544*mono(58) + 235*mono(59)))/mono(14)**3) - (0.01388888888888889_dp*inv(4)*logeval(6)*(1215*mono(3) - 1100*mono(16) + 1818*mono(17) + &
     &  1014*mono(29) - 1692*mono(30) + 656*mono(31) - 528*mono(42) + 1080*mono(43) - 892*mono(44) - 70*mono(45) + 2656*mono(56) - 1742*mono(57) + 148* &
     & mono(58) + 99*mono(59) + 72*mono(70) - 144*mono(71) + 38*mono(72) - 64*mono(85) + 98*mono(86) + 54*mono(100)))/mono(14)**3 + logeval(5)* &
     & (3.666666666666667_dp*inv(4)*logeval(6)*(-2 + mono(1))*mono(14) + (0.01388888888888889_dp*inv(4)*(687*mono(3) - 616*mono(16) + 1070*mono(17) + 552* &
     & mono(29) - 1032*mono(30) + 392*mono(31) - 264*mono(42) + 684*mono(43) - 628*mono(44) - 70*mono(45) + 1328*mono(56) - 736*mono(57) - 28*mono(58) + 29* &
     & mono(59) + 72*mono(70) - 144*mono(71) + 38*mono(72) - 64*mono(85) + 98*mono(86) + 54*mono(100)))/mono(14)**3) + (0.00002314814814814815_dp*inv(4)* &
     & (712689*mono(3) - 787800*mono(16) + 1633156*mono(17) + 976200*mono(29) - 1860400*mono(30) + 898559*mono(31) - 537600*mono(42) + 1244400*mono(43) - &
     &  1107900*mono(44) + 102756*mono(45) + 1408000*mono(56) - 1323200*mono(57) + 349100*mono(58) + 114064*mono(59) - 38400*mono(71) + 42600*mono(72) + &
     &  32400*mono(86) - 216000*mono(56)*zeta3 + 108000*mono(57)*zeta3))/mono(14)**3))

    res(3,:) = LL**2*(Cf_lcl*(-0.916666666666667_dp*Ca_lcl*inv(4)*(-2 + mono(1)) + 0.3333333333333333_dp*Nf_lcl*tr_lcl*inv(4)*(-2 + mono(1)) + 0.666666666666667_dp*Nh_lcl*tr_lcl*inv(4)*(- &
     & 2 + mono(1))) + Cf_lcl**2*(2*inv(4)*logeval(3)*(-2 + mono(1)) + 0.0833333333333333_dp*inv(4)*(-12 - 18*mono(1) + 8*mono(2) + 3*mono(3)))) + LL*(Cf_lcl**2* &
     & (6.57973626739291_dp*inv(4)*(-2 + mono(1)) + 2*g3eval(5)*inv(4)*(-2 + mono(1)) - 6*inv(4)*logeval(3)**2*(-2 + mono(1)) - inv(4)*logeval(5)**2*(-2 + &
     &  mono(1)) - 0.3333333333333333_dp*inv(4)*logeval(6)*(-24*mono(1) + 8*mono(2) + 3*mono(3) - 6*mono(14) + 3*mono(15)) + 0.1666666666666667_dp*inv(4)* &
     & logeval(5)*(12 - 30*mono(1) + 8*mono(2) + 3*mono(3) - 12*mono(14) + 6*mono(15)) - (0.02777777777777778_dp*inv(4)*(-156*mono(3) + 90*mono(16) - 444* &
     & mono(17) - 27*mono(29) + 270*mono(30) - 399*mono(31) - 108*mono(42) - 72*mono(43) + 270*mono(44) - 96*mono(45) + 468*mono(56) + 243*mono(57) - 138* &
     & mono(58) + 4*mono(59)))/mono(14)**4 + logeval(3)*(4*inv(4)*logeval(5)*(-2 + mono(1)) - 8*inv(4)*logeval(6)*(-2 + mono(1)) - (0.3333333333333333_dp* &
     & inv(4)*(12*mono(3) - 10*mono(16) + 28*mono(17) + 9*mono(29) - 24*mono(30) + 18*mono(31) - 12*mono(42) + 24*mono(43) - 18*mono(44) + 54*mono(56) - 42* &
     & mono(57) + 16*mono(58) + 7*mono(59)))/mono(14)**4)) + Cf_lcl*(Nh_lcl*tr_lcl*(-1.333333333333333_dp*inv(4)*logeval(3)*(-2 + mono(1)) - 1.333333333333333_dp*inv(4)* &
     & logeval(6)*(-2 + mono(1)) - (0.1111111111111111_dp*inv(4)*(12*mono(3) - 10*mono(16) + 28*mono(17) + 9*mono(29) - 24*mono(30) + 18*mono(31) - 12* &
     & mono(42) + 24*mono(43) - 18*mono(44) + 24*mono(56) - 3*mono(57) + 4*mono(58) + 2*mono(59)))/mono(14)**4) + Nf_lcl*tr_lcl*(-1.333333333333333_dp*inv(4)* &
     & logeval(3)*(-2 + mono(1)) + 0.666666666666667_dp*inv(4)*logeval(5)*(-2 + mono(1)) - 1.333333333333333_dp*inv(4)*logeval(6)*(-2 + mono(1)) - &
     &  (0.1111111111111111_dp*inv(4)*(12*mono(3) - 10*mono(16) + 28*mono(17) + 9*mono(29) - 24*mono(30) + 18*mono(31) - 12*mono(42) + 24*mono(43) - 18* &
     & mono(44) + 56*mono(56) - 31*mono(57) + 8*mono(58) + 4*mono(59)))/mono(14)**4) + Ca_lcl*(1.644934066848226_dp*inv(4)*(-2 + mono(1)) + 3.666666666666667_dp* &
     & inv(4)*logeval(3)*(-2 + mono(1)) - 1.833333333333333_dp*inv(4)*logeval(5)*(-2 + mono(1)) + 3.666666666666667_dp*inv(4)*logeval(6)*(-2 + mono(1)) + &
     &  (0.02777777777777778_dp*inv(4)*(132*mono(3) - 110*mono(16) + 308*mono(17) + 99*mono(29) - 264*mono(30) + 198*mono(31) - 132*mono(42) + 264*mono(43) - &
     &  198*mono(44) + 664*mono(56) - 437*mono(57) + 88*mono(58) + 35*mono(59)))/mono(14)**4))) + Cf_lcl**2*(4*inv(4)*logeval(3)**3*(-2 + mono(1)) - inv(4)* &
     & logeval(5)**3*(-2 + mono(1)) + 0.3333333333333333_dp*inv(4)*logeval(6)**2*(12 - 30*mono(1) + 8*mono(2) + 3*mono(3) - 12*mono(14) + 6*mono(15)) + pi** &
     & 2*(-1.333333333333333_dp*inv(4)*logeval(3)*(-2 + mono(1)) + 0.666666666666667_dp*inv(4)*logeval(5)*(-2 + mono(1)) - 1.333333333333333_dp*inv(4)* &
     & logeval(6)*(-2 + mono(1)) - (0.02777777777777778_dp*inv(4)*(6*mono(3) - 4*mono(16) + 19*mono(17) - 16*mono(30) + 16*mono(31) + 144*mono(42) - 132* &
     & mono(43) + 24*mono(44) + 13*mono(45)))/mono(14)**3) - (0.1666666666666667_dp*g3eval(5)*inv(4)*(24*mono(3) - 20*mono(16) + 62*mono(17) + 18*mono(29) - &
     &  52*mono(30) + 55*mono(31) - 24*mono(42) + 48*mono(43) - 52*mono(44) + 16*mono(45) + 48*mono(56) - 18*mono(57) + 3*mono(59)))/mono(14)**4 + &
     &  logeval(3)**2*(-6*inv(4)*logeval(5)*(-2 + mono(1)) + 12*inv(4)*logeval(6)*(-2 + mono(1)) + (0.0833333333333333_dp*inv(4)*(48*mono(3) - 40*mono(16) + &
     &  106*mono(17) + 36*mono(29) - 92*mono(30) + 53*mono(31) - 48*mono(42) + 96*mono(43) - 56*mono(44) - 16*mono(45) + 372*mono(56) - 234*mono(57) + 84* &
     & mono(58) + 35*mono(59)))/mono(14)**4) + logeval(5)**2*(2*inv(4)*logeval(6)*(-2 + mono(1)) + (0.0833333333333333_dp*inv(4)*(24*mono(3) - 20*mono(16) + &
     &  62*mono(17) + 18*mono(29) - 52*mono(30) + 55*mono(31) - 24*mono(42) + 48*mono(43) - 52*mono(44) + 16*mono(45) + 84*mono(56) - 60*mono(57) + 8* &
     & mono(58) + 6*mono(59) - 24*mono(69) + 12*mono(70)))/mono(14)**4) + logeval(3)*(-4*g3eval(5)*inv(4)*(-2 + mono(1)) + 4*inv(4)*logeval(5)**2*(-2 + &
     &  mono(1)) + 8*inv(4)*logeval(6)**2*(-2 + mono(1)) + (0.01388888888888889_dp*inv(4)*(-1158*mono(3) + 964*mono(16) - 3106*mono(17) - 720*mono(29) + &
     &  2804*mono(30) - 2323*mono(31) + 288*mono(42) - 2304*mono(43) + 2684*mono(44) + 66*mono(45) - 36*mono(56) + 1584*mono(57) - 648*mono(58) + 314* &
     & mono(59)))/mono(14)**4 + (0.666666666666667_dp*inv(4)*logeval(6)*(12*mono(3) - 10*mono(16) + 28*mono(17) + 9*mono(29) - 24*mono(30) + 18*mono(31) - &
     &  12*mono(42) + 24*mono(43) - 18*mono(44) + 66*mono(56) - 48*mono(57) + 16*mono(58) + 7*mono(59) - 6*mono(69) + 3*mono(70)))/mono(14)**4 + logeval(5)* &
     & (-8*inv(4)*logeval(6)*(-2 + mono(1)) - (0.3333333333333333_dp*inv(4)*(12*mono(3) - 10*mono(16) + 28*mono(17) + 9*mono(29) - 24*mono(30) + 18* &
     & mono(31) - 12*mono(42) + 24*mono(43) - 18*mono(44) + 78*mono(56) - 54*mono(57) + 16*mono(58) + 7*mono(59) - 12*mono(69) + 6*mono(70)))/mono(14)**4)) + &
     &  logeval(5)*(2*g3eval(5)*inv(4)*(-2 + mono(1)) - 0.3333333333333333_dp*inv(4)*logeval(6)*(24 - 36*mono(1) + 8*mono(2) + 3*mono(3) - 18*mono(14) + 9* &
     & mono(15)) - (0.02777777777777778_dp*inv(4)*(-207*mono(3) + 212*mono(16) - 296*mono(17) - 171*mono(29) + 504*mono(30) + 284*mono(31) + 36*mono(42) - &
     &  468*mono(43) + 374*mono(44) + 617*mono(45) + 108*mono(56) + 297*mono(57) - 262*mono(58) + 191*mono(59) + 144*mono(69) - 18*mono(70) + 12*mono(71) + &
     &  8*mono(72) - 16*mono(85) - 13*mono(86) + 9*mono(100)))/mono(14)**4) + logeval(6)*(-4*g3eval(5)*inv(4)*(-2 + mono(1)) + (0.02777777777777778_dp* &
     & inv(4)*(-363*mono(3) + 302*mono(16) - 740*mono(17) - 198*mono(29) + 774*mono(30) - 115*mono(31) - 72*mono(42) - 540*mono(43) + 644*mono(44) + 521* &
     & mono(45) + 576*mono(56) + 540*mono(57) - 400*mono(58) + 195*mono(59) + 144*mono(69) - 18*mono(70) + 12*mono(71) + 8*mono(72) - 16*mono(85) - 13* &
     & mono(86) + 9*mono(100)))/mono(14)**4) - (0.0000462962962962963_dp*inv(4)*(-337191*mono(3) + 224900*mono(16) - 1063214*mono(17) - 110400*mono(29) + &
     &  760700*mono(30) - 1093571*mono(31) - 194400*mono(42) - 264000*mono(43) + 942800*mono(44) - 306014*mono(45) + 388800*mono(56) + 202800*mono(57) - &
     &  43600*mono(58) + 63209*mono(59) - 9600*mono(71) - 10500*mono(72) + 5400*mono(86) + 345600*mono(56)*zeta3 - 172800*mono(57)*zeta3))/mono(14)**4) + &
     &  Cf_lcl*(Nh_lcl*tr_lcl*(1.333333333333333_dp*inv(4)*logeval(3)*logeval(5)*(-2 + mono(1)) - 0.666666666666667_dp*inv(4)*logeval(5)**2*(-2 + mono(1)) + logeval(5)* &
     & (1.333333333333333_dp*inv(4)*logeval(6)*(-2 + mono(1)) + (0.1111111111111111_dp*inv(4)*(12*mono(3) - 10*mono(16) + 28*mono(17) + 9*mono(29) - 24* &
     & mono(30) + 18*mono(31) - 12*mono(42) + 24*mono(43) - 18*mono(44) + 24*mono(56) - 3*mono(57) + 4*mono(58) + 2*mono(59)))/mono(14)**4)) + Nf_lcl*tr_lcl*(- &
     & 2.193245422464302_dp*inv(4)*(-2 + mono(1)) + 1.333333333333333_dp*inv(4)*logeval(3)**2*(-2 + mono(1)) + 0.3333333333333333_dp*inv(4)*logeval(5)**2*(- &
     & 2 + mono(1)) + 1.333333333333333_dp*inv(4)*logeval(6)**2*(-2 + mono(1)) + (0.2222222222222222_dp*inv(4)*logeval(6)*(12*mono(3) - 10*mono(16) + 28* &
     & mono(17) + 9*mono(29) - 24*mono(30) + 18*mono(31) - 12*mono(42) + 24*mono(43) - 18*mono(44) + 56*mono(56) - 31*mono(57) + 8*mono(58) + 4* &
     & mono(59)))/mono(14)**4 - (0.001851851851851852_dp*inv(4)*(2334*mono(3) - 1890*mono(16) + 6996*mono(17) + 1620*mono(29) - 6210*mono(30) + 6174* &
     & mono(31) - 2280*mono(42) + 7080*mono(43) - 6570*mono(44) + 1146*mono(45) + 7360*mono(56) - 4280*mono(57) + 1430*mono(58) + 289*mono(59)))/mono(14)** &
     & 4 + logeval(5)*(-1.333333333333333_dp*inv(4)*logeval(6)*(-2 + mono(1)) - (0.1111111111111111_dp*inv(4)*(12*mono(3) - 10*mono(16) + 28*mono(17) + 9* &
     & mono(29) - 24*mono(30) + 18*mono(31) - 12*mono(42) + 24*mono(43) - 18*mono(44) + 56*mono(56) - 31*mono(57) + 8*mono(58) + 4*mono(59)))/mono(14)**4) + &
     &  logeval(3)*(-1.333333333333333_dp*inv(4)*logeval(5)*(-2 + mono(1)) + 2.666666666666667_dp*inv(4)*logeval(6)*(-2 + mono(1)) + (0.2222222222222222_dp* &
     & inv(4)*(12*mono(3) - 10*mono(16) + 28*mono(17) + 9*mono(29) - 24*mono(30) + 18*mono(31) - 12*mono(42) + 24*mono(43) - 18*mono(44) + 56*mono(56) - 31* &
     & mono(57) + 8*mono(58) + 4*mono(59)))/mono(14)**4)) + Ca_lcl*(-3.666666666666667_dp*inv(4)*logeval(6)**2*(-2 + mono(1)) - (0.0833333333333333_dp*g3eval(5)* &
     & inv(4)*mono(1)*(12*mono(2) - 8*mono(15) + 28*mono(16) - 22*mono(29) + 17*mono(30) - 6*mono(42) - 14*mono(43) + mono(44)))/mono(14)**3 + &
     &  (0.04166666666666667_dp*inv(4)*logeval(5)**2*(12*mono(3) - 8*mono(16) + 28*mono(17) - 22*mono(30) + 17*mono(31) + 44*mono(42) - 28*mono(43) - 14* &
     & mono(44) + mono(45)))/mono(14)**3 - (0.04166666666666667_dp*inv(4)*logeval(3)**2*(12*mono(3) - 8*mono(16) + 28*mono(17) - 22*mono(30) + 17*mono(31) - &
     &  176*mono(42) + 82*mono(43) - 14*mono(44) + mono(45)))/mono(14)**3 + pi**2*(-0.3333333333333333_dp*inv(4)*logeval(3)*(-2 + mono(1)) + &
     &  0.1666666666666667_dp*inv(4)*logeval(5)*(-2 + mono(1)) - 0.3333333333333333_dp*inv(4)*logeval(6)*(-2 + mono(1)) - (0.01388888888888889_dp*inv(4)*(24* &
     & mono(3) - 20*mono(16) + 68*mono(17) + 18*mono(29) - 56*mono(30) + 64*mono(31) - 24*mono(42) + 48*mono(43) - 58*mono(44) + 17*mono(45) + 136*mono(56) - &
     &  62*mono(57) - 6*mono(58) + 5*mono(59)))/mono(14)**4) + logeval(3)*(3.666666666666667_dp*inv(4)*logeval(5)*(-2 + mono(1)) - 7.33333333333333_dp* &
     & inv(4)*logeval(6)*(-2 + mono(1)) - (0.00694444444444444_dp*inv(4)*(606*mono(3) - 616*mono(16) + 1120*mono(17) + 684*mono(29) - 1408*mono(30) + 84* &
     & mono(31) - 1056*mono(42) + 1968*mono(43) - 872*mono(44) - 729*mono(45) + 4952*mono(56) - 3064*mono(57) + 824*mono(58) + 117*mono(59)))/mono(14)**4) - &
     &  (0.01388888888888889_dp*inv(4)*logeval(6)*(303*mono(3) - 308*mono(16) + 542*mono(17) + 342*mono(29) - 720*mono(30) - 64*mono(31) - 528*mono(42) + &
     &  984*mono(43) - 484*mono(44) - 520*mono(45) + 2656*mono(56) - 1730*mono(57) + 508*mono(58) + 38*mono(59) + 36*mono(70) + 36*mono(71) + 5*mono(72) - &
     &  16*mono(85) - 13*mono(86) + 9*mono(100)))/mono(14)**4 + logeval(5)*(3.666666666666667_dp*inv(4)*logeval(6)*(-2 + mono(1)) + (0.01388888888888889_dp* &
     & inv(4)*(39*mono(3) - 88*mono(16) - 74*mono(17) + 144*mono(29) - 192*mono(30) - 460*mono(31) - 264*mono(42) + 456*mono(43) - 88*mono(44) - 520* &
     & mono(45) + 1328*mono(56) - 856*mono(57) + 332*mono(58) - 32*mono(59) + 36*mono(70) + 36*mono(71) + 5*mono(72) - 16*mono(85) - 13*mono(86) + 9* &
     & mono(100)))/mono(14)**4) + (0.00002314814814814815_dp*inv(4)*(349689*mono(3) - 329400*mono(16) + 937356*mono(17) + 337800*mono(29) - 1060600* &
     & mono(30) + 653534*mono(31) - 537600*mono(42) + 1549200*mono(43) - 1186100*mono(44) - 106019*mono(45) + 1408000*mono(56) - 932000*mono(57) + 411900* &
     & mono(58) + 2614*mono(59) - 9600*mono(71) - 10500*mono(72) + 5400*mono(86) - 216000*mono(56)*zeta3 + 108000*mono(57)*zeta3))/mono(14)**4))

  end function taylexp

  subroutine ci_q_1_nnlo_ns_C(nmur,nn_f,nn_h,LL,GPLs,c2_S_nnlo_C_ns,cL_S_nnlo_C_ns,c3_S_nnlo_C_ns)
    real(dp), intent(in) :: GPLs(nGPLs),LL(nmur)
    integer, intent(in) :: nmur
    complex(dp) :: zc(7), d2(nmur), dL(nmur), d3(nmur)  !-- complex delta term, see below
    real(dp):: mono(154),inv(9),sqrteval(3),logeval(6)
    real(dp) :: g2eval(6),g3eval(21),g4eval(48),g5eval(4)
    real(dp) :: mastsqrt(5)
    real(dp) :: stablebdry
    real(dp) :: tayres(3,nmur)
    integer :: i
    logical :: dotayl
    real(dp), intent(out) :: c2_S_nnlo_C_ns(3,nmur),cL_S_nnlo_C_ns(3,nmur),c3_S_nnlo_C_ns(3,nmur)
    real(dp), intent(in) :: nn_f,nn_h

    call unpack_GPL_1(GPLs, g2eval, g3eval, g4eval, g5eval, mono, inv, sqrteval, logeval, mastsqrt)  

    if (mono(14) .le. one) then
      stablebdry = mono(14)*nsq_tayl_frac
    else
      stablebdry = nsq_tayl_ymax_zgt1
    endif
    dotayl = (mono(1) .lt. stablebdry)
    if (dotayl) then
      if (mono(14) .le. one) then
        do i = 1, nmur
          call nsq_threshold(mono(1), mono(14), LL(i), Cf_col, Ca_col, tr_col, nn_f, nn_h, tayres(:,i))
        enddo
      else
        tayres = taylexp(nmur,mono,inv,logeval,g3eval,LL,Cf_col,Ca_col,tr_col,nn_f,nn_h)
      endif
    endif

    ! S -> C (non singlet)

    !-- delta term in complex arithmetic (z > 1: complex GPLs of z, get_zcut_nnlo_1); zc(1:7) replace logeval(4),
    !-- g3eval(7), g4eval(11), g4eval(15), g4eval(18), g5eval(3), g5eval(4); the real part is taken below
    call get_zcut_nnlo_1(mono(14), zc)

    d2 = Cf_col*(LL*(LL*(nn_h*tr_col + 1._dp*nn_f*tr_col/2._dp) + nn_h*tr_col*(8._dp/3._dp + 4._dp/3._dp*g3eval(5) + logeval(5)*(-4._dp/ &
     & 3._dp - 2._dp/3._dp*logeval(5)) - 2._dp/3._dp*logeval(6)) + nn_f*tr_col*(4._dp*zeta2/3._dp + 17._dp/6._dp + 4._dp/ &
     & 3._dp*g3eval(5) + logeval(5)*(-1._dp/3._dp - 2._dp/3._dp*logeval(5)) - 2._dp/3._dp*logeval(6))) + nn_f*tr_col* &
     & (2._dp*zeta3/3._dp + 79._dp/24._dp + 8._dp/3._dp*g4eval(9) + 4._dp/3._dp*g4eval(13) + g3eval(5)*(38._dp/ &
     & 9._dp - 4._dp/3._dp*logeval(5) - 8._dp/3._dp*logeval(6)) + zeta2*(34._dp/9._dp + 8._dp/3._dp*logeval(5) - &
     &  8._dp/3._dp*logeval(6)) + logeval(5)*(-37._dp/18._dp - 2._dp/3._dp*logeval(6) + logeval(5)*(-29._dp/18._dp + &
     &  4._dp/3._dp*logeval(6)) - 2._dp/3._dp*mono(14)) + logeval(6)*(-7._dp/9._dp + 2._dp/3._dp*logeval(6) + 2._dp/ &
     & 3._dp*mono(14))) + nn_h*tr_col*(2._dp/3._dp*logeval(5)*logeval(6) + g3eval(5)*(-4._dp/3._dp*logeval(5) + inv(4)**3* &
     & (-38._dp/9._dp - 110._dp/9._dp*mono(28) + mono(14)*(6 - 16._dp/9._dp*mono(14) + 110._dp/9._dp*mono(28)))) + &
     &  zeta3*inv(4)**4*(-4._dp/3._dp - 16._dp/3._dp*mono(14) - 64._dp/3._dp*mono(42) - 4._dp/3._dp*mono(56)) + &
     &  g4eval(13)*inv(4)**4*(-4._dp/3._dp - 16._dp/3._dp*mono(14) - 64._dp/3._dp*mono(42) - 4._dp/3._dp*mono(56)) + &
     &  zeta2*inv(4)**3*(10._dp/9._dp - 34*mono(14) + 26*mono(28) - 322._dp/9._dp*mono(42) + inv(4)*logeval(5)* &
     & (4._dp/3._dp + 16._dp/3._dp*mono(14) + 64._dp/3._dp*mono(42) + 4._dp/3._dp*mono(56))) + inv(4)**2*(7951._dp/ &
     & 324._dp + 1543._dp/162._dp*mono(14) + 12775._dp/324._dp*mono(28) + logeval(5)*(193._dp/27._dp - 292._dp/ &
     & 27._dp*mono(14) + 805._dp/27._dp*mono(28) - 2._dp/3._dp*mono(42)) + logeval(6)*(-265._dp/27._dp + 148._dp/ &
     & 27._dp*mono(14) - 877._dp/27._dp*mono(28) + 2._dp/3._dp*mono(42)) + inv(4)*(logeval(5)**2*(22._dp/9._dp - 2* &
     & mono(14) + 8*mono(28) - 52._dp/9._dp*mono(42)) + inv(4)*logeval(5)**3*(8._dp/9._dp + 32._dp/9._dp*mono(14) + &
     &  4*mono(28) + 56._dp/9._dp*mono(42) + 8._dp/9._dp*mono(56))))) + Cf_col*(431._dp/32._dp + logeval(5)**3*(1._dp/ &
     & 2._dp*logeval(5) + 4._dp/3._dp*logeval(6)) + LL*(-14*zeta3 + 45._dp/8._dp + LL*(-2*zeta2 + 9._dp/8._dp) + 3* &
     & g3eval(5) + logeval(5)*(-3._dp/4._dp - 3._dp/2._dp*logeval(5)) - 3._dp/2._dp*logeval(6) + zeta2*(-1 - 4* &
     & logeval(5) + 8*logeval(6))) + zeta2*(16*logeval(5)*logeval(6) - 8*logeval(6)**2 + inv(4)*(ln2*(-12 + 60* &
     & mono(14)) + inv(4)**2*(18 + 28*mono(14) - 120*mono(28) + zc(1)*(-10 - 18*mono(28) + mono(14)*(-6 + 16* &
     & mono(14) + 18*mono(28))) + logeval(6)*(2 - 18*mono(14) + 74*mono(28) - 26*mono(42)) - 29*mono(42) + inv(4)* &
     & (mono(14)*(15*g2eval(1)*mono(14) + g2eval(1)*(6 + 18*mono(28) + 36*mono(42))) + logeval(5)*(-1 - 6*mono(14) - &
     &  77*mono(28) - 72*mono(42) + logeval(5)*(-2 - 6*mono(14) - 23*mono(28) + 8*mono(42) - 3*mono(56)) - 36* &
     & mono(56)) + zc(2)*(-4 - 16*mono(14) - 32*mono(28) - 4*mono(56))) - mono(56))) + g3eval(5)*inv(4)**4*(-8 - &
     &  40*mono(14) - 4*mono(28) - 96*mono(42) - 4*mono(56))) + g4eval(9)*inv(4)**4*(-10 + 16*mono(14) - 202* &
     & mono(28) - 160*mono(42) + 50*mono(56)) + g3eval(5)*(inv(4)**3*(-21._dp/2._dp + 57._dp/2._dp*mono(14) - 63._dp/ &
     & 2._dp*mono(28) + zc(1)*(20 + mono(14)*(12 - 32*mono(14) - 36*mono(28)) + 36*mono(28)) + logeval(6)*(-2 - &
     &  14*mono(14) + 56*mono(28) - 16*mono(42)) + 11._dp/2._dp*mono(42) + inv(4)*logeval(5)*(9 - 12*mono(14) + 142* &
     & mono(28) + 108*mono(42) + logeval(5)*(-6 - 22*mono(14) - 51*mono(28) - 7*mono(56)) - 37*mono(56)) + &
     &  mono(56)) + g3eval(5)*inv(4)**4*(6 + 22*mono(14) + 51*mono(28) + 7*mono(56))) + zeta3*(20*logeval(6) + &
     &  inv(4)**4*(-49._dp/2._dp - 110*mono(14) + 79*mono(28) + 112*mono(42) + logeval(5)*(-14 - 72*mono(14) + 12* &
     & mono(28) - 200*mono(42) - 6*mono(56)) - 87._dp/2._dp*mono(56))) + g4eval(13)*(-8*logeval(6) + inv(4)**4*(-20 + &
     &  20*mono(14) - 198*mono(28) - 134*mono(42) + 95*mono(56) + logeval(5)*(12 + 32*mono(14) + 192*mono(28) - 144* &
     & mono(42) + 20*mono(56)))) + inv(4)*(logeval(5)*(-19._dp/8._dp - 31._dp/8._dp*mono(14) - 1._dp/2._dp* &
     & mono(28)) + logeval(6)*(-13._dp/4._dp - 7._dp/4._dp*mono(14) + 1._dp/2._dp*mono(28)) + inv(4)*(logeval(5)* &
     & logeval(6)*(19 - 1._dp/2._dp*mono(14) + 55*mono(28) - 1._dp/2._dp*mono(42)) + logeval(6)**2*(-35._dp/4._dp + &
     &  7._dp/4._dp*mono(14) - 107._dp/4._dp*mono(28) + 1._dp/4._dp*mono(42)) + inv(4)*(zc(2)*logeval(5)*(20 + &
     &  mono(14)*(12 - 32*mono(14) - 36*mono(28)) + 36*mono(28)) + zc(1)*logeval(5)**2*(-10 - 18*mono(28) + &
     &  mono(14)*(-6 + 16*mono(14) + 18*mono(28))) + zc(3)*(-20 - 36*mono(28) + mono(14)*(-12 + 32*mono(14) + &
     &  36*mono(28))) + zc(4)*(-20 - 36*mono(28) + mono(14)*(-12 + 32*mono(14) + 36*mono(28))) + zc(5)*(- &
     & 20 - 36*mono(28) + mono(14)*(-12 + 32*mono(14) + 36*mono(28))) + logeval(5)**2*(-31._dp/8._dp - 179._dp/8._dp* &
     & mono(14) - 83._dp/8._dp*mono(28) - 237._dp/8._dp*mono(42) + logeval(6)*(1 + 7*mono(14) - 28*mono(28) + 8* &
     & mono(42)) - 1._dp/4._dp*mono(56)) + inv(4)*(mono(14)*((5*g4eval(4) - 5*g4eval(5) - 5*g4eval(6) + 5*g4eval(7))* &
     & mono(14) + g4eval(5)*(-2 - 6*mono(28) - 12*mono(42)) + g4eval(6)*(-2 - 6*mono(28) - 12*mono(42)) + g4eval(4)* &
     & (2 + 6*mono(28) + 12*mono(42)) + g4eval(7)*(2 + 6*mono(28) + 12*mono(42))) + g5eval(2)*(-20 - 44*mono(14) - &
     &  390*mono(28) + 352*mono(42) - 38*mono(56)) + zc(6)*(-24 - 96*mono(14) - 192*mono(28) - 24*mono(56)) + &
     &  g5eval(1)*(-4 - 144*mono(28) + 176*mono(42) - 12*mono(56)) + zc(2)*logeval(5)**2*(-4 - 16*mono(14) - 32* &
     & mono(28) - 4*mono(56)) + zc(7)*(8 + 32*mono(14) + 64*mono(28) + 8*mono(56)) + zc(4)*logeval(5)*(16 + &
     &  64*mono(14) + 128*mono(28) + 16*mono(56)) + logeval(5)**3*(1._dp/2._dp - 13._dp/3._dp*mono(28) - 5*mono(42) - &
     &  17._dp/3._dp*mono(56)) + pi**4*(-47._dp/180._dp - 77._dp/90._dp*mono(14) - 169._dp/60._dp*mono(28) + 8._dp/ &
     & 9._dp*mono(42) - 16._dp/45._dp*mono(56))))))) + Ca_col*(-2._dp/3._dp*logeval(5)**3*logeval(6) + LL*(3*zeta3 - &
     &  11._dp*zeta2/3._dp - 11._dp*LL/8._dp - 193._dp/24._dp - 11._dp/3._dp*g3eval(5) + logeval(5)*(11._dp/12._dp + &
     &  11._dp/6._dp*logeval(5)) + 11._dp/6._dp*logeval(6)) + g4eval(9)*inv(4)**4*(-13._dp/3._dp + 44._dp/3._dp* &
     & mono(14) - 41*mono(28) - 172._dp/3._dp*mono(42) + 35._dp/3._dp*mono(56)) + g4eval(13)*(4*logeval(6) + inv(4)** &
     & 4*(7._dp/3._dp + 103._dp/3._dp*mono(14) - 109._dp/2._dp*mono(28) + logeval(5)*(-4 - 32*mono(14) + 16* &
     & mono(28) - 40*mono(42)) - 266._dp/3._dp*mono(42) + 7._dp/3._dp*mono(56))) + zeta3*(-2*logeval(6) + inv(4)**4* &
     & (73._dp/6._dp - 16._dp/3._dp*mono(14) + 46*mono(28) + 131._dp/3._dp*mono(42) - 73._dp/3._dp*mono(56) + &
     &  logeval(5)*(5 + 4*mono(14) + 82*mono(28) - 28*mono(42) + 9*mono(56)))) + g3eval(5)*(g3eval(5)*inv(4)**4*(-2 - &
     &  10*mono(14) - 7*mono(28) - 11*mono(42) - 3._dp/2._dp*mono(56)) + inv(4)**3*(-58._dp/9._dp - 16._dp/3._dp* &
     & mono(14) - 133._dp/3._dp*mono(28) + zc(1)*(-10 - 18*mono(28) + mono(14)*(-6 + 16*mono(14) + 18* &
     & mono(28))) - 359._dp/18._dp*mono(42) + logeval(6)*(22._dp/3._dp + 11*mono(14) + 55._dp/2._dp*mono(28) + &
     &  17._dp/6._dp*mono(42)) + inv(4)*logeval(5)*(2._dp/3._dp - 55._dp/3._dp*mono(14) + 49._dp/2._dp*mono(28) + &
     &  125._dp/3._dp*mono(42) - 65._dp/6._dp*mono(56) + logeval(5)*(2 + 10*mono(14) + 7*mono(28) + 11*mono(42) + &
     &  3._dp/2._dp*mono(56))))) + inv(4)*(-1559._dp/96._dp - 1703._dp/96._dp*mono(14) + logeval(6)*(119._dp/36._dp + &
     &  215._dp/36._dp*mono(14) - 11._dp/6._dp*mono(28)) + logeval(5)*(341._dp/72._dp + 149._dp/72._dp*mono(14) + &
     &  11._dp/6._dp*mono(28)) + inv(4)*(logeval(6)**2*(17._dp/12._dp + 65._dp/6._dp*mono(14) - 10._dp/3._dp* &
     & mono(28)) + logeval(5)*logeval(6)*(-14._dp/3._dp - 76._dp/3._dp*mono(14) + 29._dp/6._dp*mono(28)) + inv(4)* &
     & (zc(1)*logeval(5)**2*(5 + mono(14)*(3 - 8*mono(14) - 9*mono(28)) + 9*mono(28)) + zc(3)*(10 + &
     &  mono(14)*(6 - 16*mono(14) - 18*mono(28)) + 18*mono(28)) + zc(4)*(10 + mono(14)*(6 - 16*mono(14) - 18* &
     & mono(28)) + 18*mono(28)) + zc(5)*(10 + mono(14)*(6 - 16*mono(14) - 18*mono(28)) + 18*mono(28)) + &
     &  zc(2)*logeval(5)*(-10 - 18*mono(28) + mono(14)*(-6 + 16*mono(14) + 18*mono(28))) + logeval(5)**2* &
     & (367._dp/72._dp + 391._dp/24._dp*mono(14) + 745._dp/24._dp*mono(28) + 511._dp/72._dp*mono(42) + logeval(6)*(- &
     & 11._dp/3._dp - 11._dp/2._dp*mono(14) - 55._dp/4._dp*mono(28) - 17._dp/12._dp*mono(42))) + inv(4)*(g5eval(1)* &
     & mono(14)*(16 + mono(14)*(-40 + 16*mono(14) - 4*mono(28)) + 8*mono(28)) + logeval(5)**3*mono(14)*(1 + 11._dp/ &
     & 3._dp*mono(14) + 7._dp/2._dp*mono(28) + 37._dp/12._dp*mono(42)) + mono(14)*((-5._dp/2._dp*g4eval(4) + 5._dp/ &
     & 2._dp*g4eval(5) + 5._dp/2._dp*g4eval(6) - 5._dp/2._dp*g4eval(7))*mono(14) + g4eval(4)*(-1 - 3*mono(28) - 6* &
     & mono(42)) + g4eval(7)*(-1 - 3*mono(28) - 6*mono(42)) + g4eval(5)*(1 + 3*mono(28) + 6*mono(42)) + g4eval(6)* &
     & (1 + 3*mono(28) + 6*mono(42))) + zc(4)*logeval(5)*(-8 - 32*mono(14) - 64*mono(28) - 8*mono(56)) + &
     &  g5eval(2)*(4 + 52*mono(14) - 66*mono(28) + 70*mono(42) - 5*mono(56)) + zc(7)*(-4 - 16*mono(14) - 32* &
     & mono(28) - 4*mono(56)) + zc(2)*logeval(5)**2*(2 + 8*mono(14) + 16*mono(28) + 2*mono(56)) + zc(6)*(12 + &
     &  48*mono(14) + 96*mono(28) + 12*mono(56)) + pi**4*(4._dp/45._dp + 49._dp/90._dp*mono(14) - 1._dp/45._dp* &
     & mono(28) + 29._dp/36._dp*mono(42) + 1._dp/24._dp*mono(56)))))) + zeta2*(-4*logeval(5)*logeval(6) + g3eval(5)* &
     & inv(4)**4*(8 + 24*mono(14) + 76*mono(28) + 4*mono(42) + 10*mono(56)) + inv(4)*(ln2*(6 - 30*mono(14)) + &
     &  inv(4)**2*(-253._dp/18._dp + 17._dp/6._dp*mono(14) - 151._dp/6._dp*mono(28) + zc(1)*(5 + mono(14)*(3 - &
     &  8*mono(14) - 9*mono(28)) + 9*mono(28)) + 593._dp/18._dp*mono(42) + logeval(6)*(34._dp/3._dp + 16*mono(14) + &
     &  73*mono(28) + 7._dp/3._dp*mono(42)) + inv(4)*(mono(14)*(-15._dp/2._dp*g2eval(1)*mono(14) + g2eval(1)*(-3 - 9* &
     & mono(28) - 18*mono(42))) + zc(2)*(2 + 8*mono(14) + 16*mono(28) + 2*mono(56)) + logeval(5)*(-28._dp/3._dp - &
     &  64._dp/3._dp*mono(14) - 42*mono(28) - 85._dp/3._dp*mono(42) + 59._dp/3._dp*mono(56) + logeval(5)*(-1 - 2* &
     & mono(14) - 13*mono(28) + 3*mono(42) - 3._dp/2._dp*mono(56)))))))))

    dL = Cf_col*(Cf_col*inv(4)*(mono(14)*(431._dp/32._dp + 20*zeta3*logeval(6) + 5._dp/2._dp*logeval(6) - 8*g4eval(13)* &
     & logeval(6) + zeta2*(16*logeval(5)*logeval(6) - 8*logeval(6)**2) + LL*(-14*zeta3 + 45._dp/8._dp + LL*(-2* &
     & zeta2 + 9._dp/8._dp) + 3*g3eval(5) + logeval(5)*(-9._dp/4._dp - 3._dp/2._dp*logeval(5)) + zeta2*(-1 - 4* &
     & logeval(5) + 8*logeval(6))) + logeval(5)*(-65._dp/8._dp + logeval(5)**2*(1._dp/2._dp*logeval(5) + 4._dp/3._dp* &
     & logeval(6))) + (-1._dp/2._dp*logeval(5) + 1._dp/2._dp*logeval(6))*mono(14)) + inv(4)*(mono(14)*(12*ln2*zeta2 + &
     &  logeval(5)*logeval(6) - 1._dp/2._dp*logeval(6)**2 + (60*ln2*zeta2 + 51*logeval(5)*logeval(6) - 51._dp/2._dp* &
     & logeval(6)**2)*mono(14)) + inv(4)*(mono(14)*(-16*zc(3) - 16*zc(4) - 16*zc(5) + 16*zc(2)* &
     & logeval(5) - 8*zc(1)*logeval(5)**2 + mono(14)*(-16*zc(3) - 16*zc(4) - 16*zc(5) + 16* &
     & zc(2)*logeval(5) - 8*zc(1)*logeval(5)**2 + logeval(5)**2*(-11._dp/4._dp - 22*logeval(6)) + zeta2*(- &
     & 86 - 8*zc(1) + 44*logeval(6)) + g3eval(5)*(-42 + 16*zc(1) + 44*logeval(6)) + (32*zc(3) + 32* &
     & zc(4) + 32*zc(5) + 16*zeta2*zc(1) - 32*zc(2)*logeval(5) + 16*zc(1)*logeval(5)**2 + &
     &  g3eval(5)*(-32*zc(1) - 15*logeval(6)) + 15._dp/2._dp*logeval(5)**2*logeval(6))*mono(14)) + zeta2* &
     & (19._dp/2._dp - 8*zc(1) + logeval(6)*(-8 - 28*mono(28)) - 57._dp/2._dp*mono(28) - mono(42)) + g3eval(5)* &
     & (4 + 16*zc(1) + 3*logeval(6) + 5*mono(28) + mono(42)) + logeval(5)**2*(-11._dp/8._dp - 3._dp/2._dp* &
     & logeval(6) - 215._dp/8._dp*mono(28) - 1._dp/2._dp*mono(42))) + inv(4)*mono(14)*(g4eval(5)*(-1 - 6*mono(28)) + &
     &  g4eval(6)*(-1 - 6*mono(28)) + g4eval(4)*(1 + 6*mono(28)) + g4eval(7)*(1 + 6*mono(28)) + mono(14)*(-27._dp* &
     & pi**4/20._dp - 178*g4eval(9) - 60*g5eval(1) - 168*g5eval(2) - 72*zc(6) + 24*zc(7) + 48*zc(4)* &
     & logeval(5) - 12*zc(2)*logeval(5)**2 + 11._dp/6._dp*logeval(5)**3 + zeta3*(153._dp/2._dp + 6*logeval(5)) + &
     &  g4eval(13)*(-199 + 84*logeval(5)) + g3eval(5)*(24*g3eval(5) + (122 - 24*logeval(5))*logeval(5)) + (6*zeta2* &
     & g2eval(1) + 2*g4eval(4) - 2*g4eval(5) - 2*g4eval(6) + 2*g4eval(7))*mono(14) + g4eval(5)*(-3 - 12*mono(28)) + &
     &  g4eval(6)*(-3 - 12*mono(28)) + g4eval(4)*(3 + 12*mono(28)) + g4eval(7)*(3 + 12*mono(28)) + zeta2*(-12* &
     & zc(2) + (-37 - 12*logeval(5))*logeval(5) + g2eval(1)*(9 + 36*mono(28)))) + zeta2*(g2eval(1)*(3 + 18* &
     & mono(28)) + logeval(5)*(3 - 47*mono(28) + logeval(5)*(-2 + 7*mono(28) - 3*mono(42)) - 31*mono(42)) + &
     &  g3eval(5)*(-8 - 76*mono(28) - 4*mono(42)) + zc(2)*(-4 + 4*mono(28) - 4*mono(42))) + g5eval(2)*(-20 + 318* &
     & mono(28) - 38*mono(42)) + zc(6)*(-24 + 24*mono(28) - 24*mono(42)) + g5eval(1)*(-4 + 156*mono(28) - 12* &
     & mono(42)) + zc(2)*logeval(5)**2*(-4 + 4*mono(28) - 4*mono(42)) + logeval(5)**3*(3._dp/2._dp - 2._dp/3._dp* &
     & mono(28) - 4*mono(42)) + zc(7)*(8 - 8*mono(28) + 8*mono(42)) + zc(4)*logeval(5)*(16 - 16*mono(28) + &
     &  16*mono(42)) + g4eval(9)*(-14 - 100*mono(28) + 52*mono(42)) + zeta3*(-53._dp/2._dp + 91._dp/2._dp*mono(28) + &
     &  logeval(5)*(-14 - 162*mono(28) - 6*mono(42)) - 103._dp/2._dp*mono(42)) + pi**4*(-47._dp/180._dp + 13._dp/ &
     & 15._dp*mono(28) - 16._dp/45._dp*mono(42)) + g3eval(5)*(logeval(5)*(8 + 62*mono(28) + logeval(5)*(-6 + 3* &
     & mono(28) - 7*mono(42)) - 40*mono(42)) + g3eval(5)*(6 - 3*mono(28) + 7*mono(42))) + g4eval(13)*(-19 - 82* &
     & mono(28) + 92*mono(42) + logeval(5)*(12 - 132*mono(28) + 20*mono(42))))))) + inv(4)*(mono(14)*(-4._dp*nn_h*tr_col/ &
     & 3._dp*g3eval(5)*logeval(5) + LL*(LL*(nn_h*tr_col + 1._dp*nn_f*tr_col/2._dp) + nn_h*tr_col*(8._dp/3._dp + 4._dp/3._dp*g3eval(5) + &
     &  logeval(5)*(-2 - 2._dp/3._dp*logeval(5))) + nn_f*tr_col*(4._dp*zeta2/3._dp + 17._dp/6._dp + 4._dp/3._dp*g3eval(5) + &
     &  logeval(5)*(-1 - 2._dp/3._dp*logeval(5)))) + nn_f*tr_col*(2._dp*zeta3/3._dp + 79._dp/24._dp + 8._dp/3._dp* &
     & g4eval(9) + 4._dp/3._dp*g4eval(13) + 2*logeval(6) + g3eval(5)*(32._dp/9._dp - 4._dp/3._dp*logeval(5) - 8._dp/ &
     & 3._dp*logeval(6)) + zeta2*(40._dp/9._dp + 8._dp/3._dp*logeval(5) - 8._dp/3._dp*logeval(6)) + logeval(5)*(- &
     & 29._dp/6._dp + logeval(5)*(-23._dp/18._dp + 4._dp/3._dp*logeval(6)))) + nn_f*tr_col*(-2._dp/3._dp*logeval(5) + &
     &  2._dp/3._dp*logeval(6))*mono(14)) + inv(4)**2*(mono(14)*(nn_h*tr_col*(7375._dp/162._dp + 674._dp/27._dp* &
     & logeval(5) - 818._dp/27._dp*logeval(6))*mono(14) + nn_h*tr_col*(4279._dp/324._dp + 12775._dp/324._dp*mono(28) + &
     &  logeval(5)*(118._dp/27._dp + 730._dp/27._dp*mono(28) - 2._dp/3._dp*mono(42)) + logeval(6)*(-190._dp/27._dp - &
     &  802._dp/27._dp*mono(28) + 2._dp/3._dp*mono(42)))) + inv(4)*mono(14)*(mono(14)*(104._dp*nn_h*tr_col/9._dp*g3eval(5)* &
     & mono(14) + nn_h*tr_col*(-4*zeta3 - 4*g4eval(13) + zeta2*(12 + 4*logeval(5)) + logeval(5)**2*(7 + 8._dp/3._dp* &
     & logeval(5)) + g3eval(5)*(-8 + 104._dp/9._dp*mono(28)))) + nn_h*tr_col*(g3eval(5)*(-32._dp/9._dp - 104._dp/9._dp* &
     & mono(28)) + zeta3*(-4._dp/3._dp - 20*mono(28) - 4._dp/3._dp*mono(42)) + g4eval(13)*(-4._dp/3._dp - 20* &
     & mono(28) - 4._dp/3._dp*mono(42)) + zeta2*(28._dp/9._dp - 12*mono(28) - 316._dp/9._dp*mono(42) + logeval(5)* &
     & (4._dp/3._dp + 20*mono(28) + 4._dp/3._dp*mono(42))) + logeval(5)**2*(25._dp/9._dp + 3*mono(28) - 43._dp/9._dp* &
     & mono(42) + logeval(5)*(8._dp/9._dp + 16._dp/3._dp*mono(28) + 8._dp/9._dp*mono(42)))))))) + Ca_col*Cf_col*inv(4)* &
     & (mono(14)*(-1703._dp/96._dp + LL*(3*zeta3 - 11._dp*zeta2/3._dp - 11._dp*LL/8._dp - 193._dp/24._dp - 11._dp/ &
     & 3._dp*g3eval(5) + logeval(5)*(11._dp/4._dp + 11._dp/6._dp*logeval(5))) - 2*zeta3*logeval(6) - 3._dp/2._dp* &
     & logeval(6) + 4*g4eval(13)*logeval(6) - 4*zeta2*logeval(5)*logeval(6) + logeval(5)*(229._dp/24._dp - 2._dp/ &
     & 3._dp*logeval(5)**2*logeval(6)) + (11._dp/6._dp*logeval(5) - 11._dp/6._dp*logeval(6))*mono(14)) + inv(4)* &
     & (mono(14)*(-6*ln2*zeta2 - 25._dp/2._dp*logeval(5)*logeval(6) + 25._dp/4._dp*logeval(6)**2 + (-30*ln2*zeta2 + &
     &  9._dp/2._dp*logeval(5)*logeval(6) - 9._dp/4._dp*logeval(6)**2)*mono(14)) + inv(4)*(mono(14)*(8*zc(3) + &
     &  8*zc(4) + 8*zc(5) - 8*zc(2)*logeval(5) + 4*zc(1)*logeval(5)**2 + mono(14)*(8*zc(3) + &
     &  8*zc(4) + 8*zc(5) - 8*zc(2)*logeval(5) + 4*zc(1)*logeval(5)**2 + g3eval(5)*(-571._dp/ &
     & 18._dp - 8*zc(1) + 59._dp/3._dp*logeval(6)) + zeta2*(-205._dp/9._dp + 4*zc(1) + 182._dp/3._dp* &
     & logeval(6)) + logeval(5)**2*(154._dp/9._dp - 59._dp/6._dp*logeval(6)) + (-16*zc(3) - 16*zc(4) - 16* &
     & zc(5) + zeta2*(280._dp/9._dp - 8*zc(1)) + 16*g3eval(5)*zc(1) + 16*zc(2)*logeval(5) - 8* &
     & zc(1)*logeval(5)**2)*mono(14)) + zeta2*(-35._dp/9._dp + 4*zc(1) + logeval(6)*(37._dp/3._dp + 13._dp/ &
     & 3._dp*mono(28))) + g3eval(5)*(61._dp/18._dp - 8*zc(1) - 163._dp/9._dp*mono(28) + logeval(6)*(17._dp/ &
     & 6._dp + 17._dp/6._dp*mono(28))) + logeval(5)**2*(229._dp/72._dp + 391._dp/72._dp*mono(28) + logeval(6)*(- &
     & 17._dp/12._dp - 17._dp/12._dp*mono(28)))) + inv(4)*(g5eval(1)*(-32 - 4*mono(28))*mono(28) + logeval(5)**3* &
     & mono(28)*(4._dp/3._dp + 11._dp/4._dp*mono(28)) + mono(14)*(g4eval(4)*(-1._dp/2._dp - 3*mono(28)) + g4eval(7)* &
     & (-1._dp/2._dp - 3*mono(28)) + 20*g5eval(1)*mono(28) + 31._dp/12._dp*logeval(5)**3*mono(28) + g4eval(5)*(1._dp/ &
     & 2._dp + 3*mono(28)) + g4eval(6)*(1._dp/2._dp + 3*mono(28)) + mono(14)*(-1._dp*pi**4/9._dp - 38*g4eval(9) - &
     &  60*g5eval(2) + 36*zc(6) - 12*zc(7) - 24*zc(4)*logeval(5) + 6*zc(2)*logeval(5)**2 + &
     &  g4eval(13)*(-99._dp/2._dp + 20*logeval(5)) + zeta3*(121._dp/2._dp + 47*logeval(5)) + g3eval(5)*(-2* &
     & g3eval(5) + logeval(5)*(53._dp/2._dp + 2*logeval(5))) + (-3*zeta2*g2eval(1) - g4eval(4) + g4eval(5) + &
     &  g4eval(6) - g4eval(7))*mono(14) + zeta2*(40*g3eval(5) + 6*zc(2) + (-38 - 7*logeval(5))*logeval(5) + &
     &  g2eval(1)*(-9._dp/2._dp - 18*mono(28))) + g4eval(4)*(-3._dp/2._dp - 6*mono(28)) + g4eval(7)*(-3._dp/2._dp - &
     &  6*mono(28)) + g4eval(5)*(3._dp/2._dp + 6*mono(28)) + g4eval(6)*(3._dp/2._dp + 6*mono(28))) + zc(4)* &
     & logeval(5)*(-8 + 8*mono(28) - 8*mono(42)) + g5eval(2)*(4 + 57*mono(28) - 5*mono(42)) + zc(7)*(-4 + 4* &
     & mono(28) - 4*mono(42)) + zc(2)*logeval(5)**2*(2 - 2*mono(28) + 2*mono(42)) + zc(6)*(12 - 12*mono(28) + &
     &  12*mono(42)) + g4eval(13)*(89._dp/6._dp + logeval(5)*(-4 - 32*mono(28)) - 63*mono(28) + 13._dp/3._dp* &
     & mono(42)) + g4eval(9)*(26._dp/3._dp - 41*mono(28) + 35._dp/3._dp*mono(42)) + pi**4*(4._dp/45._dp + 241._dp/ &
     & 360._dp*mono(28) + 1._dp/24._dp*mono(42)) + zeta3*(13._dp/6._dp + 40*mono(28) - 64._dp/3._dp*mono(42) + &
     &  logeval(5)*(5 - 29*mono(28) + 9*mono(42))) + zeta2*(g2eval(1)*(-3._dp/2._dp - 9*mono(28)) + zc(2)*(2 - 2* &
     & mono(28) + 2*mono(42)) + g3eval(5)*(8 - 2*mono(28) + 10*mono(42)) + logeval(5)*(-28._dp/3._dp - 24*mono(28) + &
     &  50._dp/3._dp*mono(42) + logeval(5)*(-1 + 7._dp/2._dp*mono(28) - 3._dp/2._dp*mono(42)))) + g3eval(5)* &
     & (g3eval(5)*(-2 - 17._dp/2._dp*mono(28) - 3._dp/2._dp*mono(42)) + logeval(5)*(-47._dp/6._dp + 59._dp/2._dp* &
     & mono(28) - 65._dp/6._dp*mono(42) + logeval(5)*(2 + 17._dp/2._dp*mono(28) + 3._dp/2._dp*mono(42)))))))))

    d3 = Ca_col*Cf_col*(11._dp*LL/6._dp*logeval(6) + inv(4)*(-1559._dp/96._dp - 2*zeta3*logeval(6) + 4*g4eval(13)*logeval(6) - &
     &  4*zeta2*logeval(5)*logeval(6) + logeval(5)*(341._dp/72._dp - 2._dp/3._dp*logeval(5)**2*logeval(6) - 269._dp/ &
     & 36._dp*mono(14)) + logeval(6)*(119._dp/36._dp + 269._dp/36._dp*mono(14)) + LL*(3*zeta3 - 11._dp*zeta2/3._dp - &
     &  11._dp*LL/8._dp - 193._dp/24._dp - 11._dp/3._dp*g3eval(5) + logeval(5)*(11._dp/12._dp + 11._dp/6._dp* &
     & logeval(5) - 11._dp/6._dp*mono(14))) + inv(4)*(ln2*zeta2*(6 - 18*mono(14)) + logeval(5)*logeval(6)*(-14._dp/ &
     & 3._dp - 77._dp/6._dp*mono(14) + 1._dp/3._dp*mono(28)) + logeval(6)**2*(17._dp/12._dp + 55._dp/12._dp* &
     & mono(14) - 13._dp/12._dp*mono(28)) + inv(4)*(zc(1)*logeval(5)**2*(5 + mono(14)*(-1 - 4*mono(14) - &
     &  mono(28)) + mono(28)) + zc(3)*(10 + mono(14)*(-2 - 8*mono(14) - 2*mono(28)) + 2*mono(28)) + zc(4)* &
     & (10 + mono(14)*(-2 - 8*mono(14) - 2*mono(28)) + 2*mono(28)) + zc(5)*(10 + mono(14)*(-2 - 8*mono(14) - 2* &
     & mono(28)) + 2*mono(28)) + zc(2)*logeval(5)*(-10 - 2*mono(28) + mono(14)*(2 + 8*mono(14) + 2*mono(28))) + &
     &  logeval(5)**2*(367._dp/72._dp + 118._dp/9._dp*mono(14) + 1003._dp/72._dp*mono(28) + logeval(6)*(-11._dp/ &
     & 3._dp - 49._dp/12._dp*mono(14) - 47._dp/12._dp*mono(28)) + 5._dp/3._dp*mono(42)) + g3eval(5)*(-58._dp/9._dp - &
     &  157._dp/18._dp*mono(14) - 227._dp/18._dp*mono(28) + logeval(6)*(22._dp/3._dp + 49._dp/6._dp*mono(14) + &
     &  47._dp/6._dp*mono(28)) + zc(1)*(-10 - 2*mono(28) + mono(14)*(2 + 8*mono(14) + 2*mono(28))) - 11._dp/ &
     & 6._dp*mono(42)) + zeta2*(-253._dp/18._dp + 121._dp/18._dp*mono(14) - 43._dp/18._dp*mono(28) + zc(1)*(5 + &
     &  mono(14)*(-1 - 4*mono(14) - mono(28)) + mono(28)) + logeval(6)*(34._dp/3._dp + 11._dp/3._dp*mono(14) + &
     &  37._dp/3._dp*mono(28) - 2*mono(42)) + 11._dp/6._dp*mono(42)) + inv(4)*(g5eval(1)*mono(14)*(16 - 8*mono(14) + &
     &  4*mono(28)) + mono(14)*((-g4eval(4) + g4eval(5) + g4eval(6) - g4eval(7))*mono(14) + g4eval(5)*(1._dp/2._dp - &
     &  mono(28)) + g4eval(6)*(1._dp/2._dp - mono(28)) + g4eval(4)*(-1._dp/2._dp + mono(28)) + g4eval(7)*(-1._dp/ &
     & 2._dp + mono(28))) + zc(4)*logeval(5)*(-8 - 24*mono(14) - 40*mono(28) - 8*mono(42)) + zc(7)*(-4 - 12* &
     & mono(14) - 20*mono(28) - 4*mono(42)) + zc(2)*logeval(5)**2*(2 + 6*mono(14) + 10*mono(28) + 2*mono(42)) + &
     &  zc(6)*(12 + 36*mono(14) + 60*mono(28) + 12*mono(42)) + g5eval(2)*(4 + 48*mono(14) - 6*mono(28) + 13* &
     & mono(42)) + g4eval(9)*(-13._dp/3._dp + 6*mono(14) - 3*mono(28) - 49._dp/3._dp*mono(42)) + logeval(5)**3* &
     & mono(14)*(1 + 7._dp/3._dp*mono(14) + 11._dp/12._dp*mono(28) + 1._dp/3._dp*mono(42)) + pi**4*(4._dp/45._dp + &
     &  41._dp/90._dp*mono(14) + 4._dp/45._dp*mono(28) + 49._dp/360._dp*mono(42)) + g3eval(5)*(g3eval(5)*(-2 - 8* &
     & mono(14) - 5*mono(28) - 5._dp/2._dp*mono(42)) + logeval(5)*(2._dp/3._dp - 21._dp/2._dp*mono(14) - 2*mono(28) + &
     &  73._dp/6._dp*mono(42) + logeval(5)*(2 + 8*mono(14) + 5*mono(28) + 5._dp/2._dp*mono(42)))) + zeta3*(73._dp/ &
     & 6._dp - 15._dp/2._dp*mono(14) - 29._dp/2._dp*mono(28) + 11._dp/3._dp*mono(42) + logeval(5)*(5 - mono(14) + 35* &
     & mono(28) + mono(42)) - 3*mono(56)) + g4eval(13)*(7._dp/3._dp + 39._dp/2._dp*mono(14) - 5*mono(28) + &
     &  logeval(5)*(-4 - 28*mono(14) - 4*mono(28) - 8*mono(42)) - 77._dp/3._dp*mono(42) - 2*mono(56)) + zeta2* &
     & (mono(14)*(-3*g2eval(1)*mono(14) + g2eval(1)*(-3._dp/2._dp + 3*mono(28))) + zc(2)*(2 + 6*mono(14) + 10* &
     & mono(28) + 2*mono(42)) + g3eval(5)*(8 + 16*mono(14) + 36*mono(28) + 6*mono(42)) + logeval(5)*(-28._dp/3._dp - &
     &  12*mono(14) - 4*mono(28) - 13._dp/3._dp*mono(42) + logeval(5)*(-1 - mono(14) - 6*mono(28) - 1._dp/2._dp* &
     & mono(42)) + 3*mono(56)))))))) + Cf_col*(2._dp*nn_h*tr_col/3._dp*logeval(5)*logeval(6) + LL*(-2._dp*nn_f*tr_col/3._dp* &
     & logeval(6) - 2._dp*nn_h*tr_col/3._dp*logeval(6)) + nn_f*tr_col*(-2._dp/3._dp*logeval(5)*logeval(6) + 2._dp/3._dp* &
     & logeval(6)**2) + inv(4)*(-4._dp*nn_h*tr_col/3._dp*g3eval(5)*logeval(5) + nn_f*tr_col*(2._dp*zeta3/3._dp + 79._dp/24._dp + &
     &  8._dp/3._dp*g4eval(9) + 4._dp/3._dp*g4eval(13) + zeta2*(34._dp/9._dp + 8._dp/3._dp*logeval(5) - 8._dp/3._dp* &
     & logeval(6) - 2._dp/3._dp*mono(14)) + g3eval(5)*(38._dp/9._dp - 4._dp/3._dp*logeval(5) - 8._dp/3._dp* &
     & logeval(6) + 2._dp/3._dp*mono(14)) + logeval(6)*(-7._dp/9._dp - 19._dp/9._dp*mono(14)) + logeval(5)*(-37._dp/ &
     & 18._dp + 19._dp/9._dp*mono(14) + logeval(5)*(-29._dp/18._dp + 4._dp/3._dp*logeval(6) - 1._dp/3._dp* &
     & mono(14)))) + LL*(LL*(nn_h*tr_col + 1._dp*nn_f*tr_col/2._dp) + nn_h*tr_col*(8._dp/3._dp + 4._dp/3._dp*g3eval(5) + logeval(5)*(- &
     & 4._dp/3._dp - 2._dp/3._dp*logeval(5) + 2._dp/3._dp*mono(14))) + nn_f*tr_col*(4._dp*zeta2/3._dp + 17._dp/6._dp + &
     &  4._dp/3._dp*g3eval(5) + logeval(5)*(-1._dp/3._dp - 2._dp/3._dp*logeval(5) + 2._dp/3._dp*mono(14)))) + &
     &  inv(4)**2*(nn_h*tr_col*(7951._dp/324._dp + 3379._dp/162._dp*mono(14) + 1111._dp/324._dp*mono(28) + logeval(6)*(- &
     & 265._dp/27._dp + 73._dp/27._dp*mono(14) + 89._dp/27._dp*mono(28) - 19._dp/9._dp*mono(42)) + logeval(5)* &
     & (193._dp/27._dp - 217._dp/27._dp*mono(14) - 161._dp/27._dp*mono(28) + 19._dp/9._dp*mono(42))) + nn_h*tr_col*inv(4)* &
     & (zeta3*(-4._dp/3._dp - 4*mono(14) + 4*mono(28) - 4._dp/3._dp*mono(42)) + g4eval(13)*(-4._dp/3._dp - 4* &
     & mono(14) + 4*mono(28) - 4._dp/3._dp*mono(42)) + g3eval(5)*(-38._dp/9._dp + 10._dp/9._dp*mono(28) - 2._dp/ &
     & 3._dp*mono(42) + mono(14)*(16._dp/3._dp - 10._dp/9._dp*mono(14) - 10._dp/9._dp*mono(28) + 2._dp/3._dp* &
     & mono(42))) + logeval(5)**2*(22._dp/9._dp - 7._dp/3._dp*mono(14) - mono(28) - 7._dp/9._dp*mono(42) + &
     &  logeval(5)*(8._dp/9._dp + 8._dp/3._dp*mono(14) + 4._dp/3._dp*mono(28) + 8._dp/9._dp*mono(42)) - mono(56)) + &
     &  zeta2*(10._dp/9._dp - 36*mono(14) - 20*mono(28) + 20._dp/9._dp*mono(42) + logeval(5)*(4._dp/3._dp + 4* &
     & mono(14) - 4*mono(28) + 4._dp/3._dp*mono(42)) - 2._dp/3._dp*mono(56))))) + Cf_col*(-3._dp*LL/2._dp*logeval(6) + &
     &  inv(4)*(431._dp/32._dp + 20*zeta3*logeval(6) - 8*g4eval(13)*logeval(6) + zeta2*(16*logeval(5)*logeval(6) - 8* &
     & logeval(6)**2) + logeval(6)*(-13._dp/4._dp - 17._dp/4._dp*mono(14)) + logeval(5)*(-19._dp/8._dp + logeval(5)** &
     & 2*(1._dp/2._dp*logeval(5) + 4._dp/3._dp*logeval(6)) + 17._dp/4._dp*mono(14)) + LL*(-14*zeta3 + 45._dp/8._dp + &
     &  LL*(-2*zeta2 + 9._dp/8._dp) + 3*g3eval(5) + zeta2*(-1 - 4*logeval(5) + 8*logeval(6)) + logeval(5)*(-3._dp/ &
     & 4._dp - 3._dp/2._dp*logeval(5) + 3._dp/2._dp*mono(14))) + inv(4)*(ln2*zeta2*(-12 + 36*mono(14)) + logeval(5)* &
     & logeval(6)*(19 - 3._dp/2._dp*mono(14) + 4*mono(28) - 1._dp/2._dp*mono(42)) + logeval(6)**2*(-35._dp/4._dp + &
     &  9._dp/4._dp*mono(14) - 5._dp/4._dp*mono(28) + 1._dp/4._dp*mono(42)) + inv(4)*(zc(2)*logeval(5)*(20 + &
     &  mono(14)*(-4 - 16*mono(14) - 4*mono(28)) + 4*mono(28)) + zc(1)*logeval(5)**2*(-10 - 2*mono(28) + &
     &  mono(14)*(2 + 8*mono(14) + 2*mono(28))) + zc(3)*(-20 - 4*mono(28) + mono(14)*(4 + 16*mono(14) + 4* &
     & mono(28))) + zc(4)*(-20 - 4*mono(28) + mono(14)*(4 + 16*mono(14) + 4*mono(28))) + zc(5)*(-20 - 4* &
     & mono(28) + mono(14)*(4 + 16*mono(14) + 4*mono(28))) + g3eval(5)*(-21._dp/2._dp + 49._dp/2._dp*mono(14) + &
     &  21._dp/2._dp*mono(28) + zc(1)*(20 + mono(14)*(-4 - 16*mono(14) - 4*mono(28)) + 4*mono(28)) + logeval(6)* &
     & (-2 - 17*mono(14) + 12*mono(28) - mono(42)) + 1._dp/2._dp*mono(42)) + zeta2*(18 + 37._dp/2._dp*mono(14) - 34* &
     & mono(28) + zc(1)*(-10 - 2*mono(28) + mono(14)*(2 + 8*mono(14) + 2*mono(28))) - 1._dp/2._dp*mono(42) + &
     &  logeval(6)*(2 - 10*mono(14) + 30*mono(28) + 2*mono(42))) + logeval(5)**2*(-31._dp/8._dp - 21*mono(14) - &
     &  61._dp/8._dp*mono(28) - 11._dp/4._dp*mono(42) + logeval(6)*(1 + 17._dp/2._dp*mono(14) - 6*mono(28) + 1._dp/ &
     & 2._dp*mono(42)) + 1._dp/4._dp*mono(56)) + inv(4)*(mono(14)*((2*g4eval(4) - 2*g4eval(5) - 2*g4eval(6) + 2* &
     & g4eval(7))*mono(14) + g4eval(4)*(1 - 2*mono(28)) + g4eval(7)*(1 - 2*mono(28)) + g4eval(5)*(-1 + 2*mono(28)) + &
     &  g4eval(6)*(-1 + 2*mono(28))) + zc(6)*(-24 - 72*mono(14) - 120*mono(28) - 24*mono(42)) + zc(2)* &
     & logeval(5)**2*(-4 - 12*mono(14) - 20*mono(28) - 4*mono(42)) + zc(7)*(8 + 24*mono(14) + 40*mono(28) + 8* &
     & mono(42)) + zc(4)*logeval(5)*(16 + 48*mono(14) + 80*mono(28) + 16*mono(42)) + g5eval(1)*(-4 + 4* &
     & mono(14) - 84*mono(28) + 20*mono(42)) + g5eval(2)*(-20 - 24*mono(14) - 222*mono(28) + 34*mono(42)) + pi**4*(- &
     & 47._dp/180._dp - 107._dp/180._dp*mono(14) - 22._dp/15._dp*mono(28) + 1._dp/45._dp*mono(42)) + zeta2*(mono(14)* &
     & (6*g2eval(1)*mono(14) + g2eval(1)*(3 - 6*mono(28))) + g3eval(5)*(-8 - 32*mono(14) - 4*mono(28) - 20* &
     & mono(42)) + zc(2)*(-4 - 12*mono(14) - 20*mono(28) - 4*mono(42)) + logeval(5)*(-1 - 9*mono(14) - 40* &
     & mono(28) - 25*mono(42) + logeval(5)*(-2 - 4*mono(14) - 11*mono(28) + mono(42)) - 5*mono(56))) + g4eval(9)*(- &
     & 10 + 30*mono(14) - 24*mono(28) - 60*mono(42) - 2*mono(56)) + g4eval(13)*(-20 + 39*mono(14) + mono(28) + &
     &  logeval(5)*(12 + 20*mono(14) + 108*mono(28) - 12*mono(42)) - 52*mono(42) + 3*mono(56)) + zeta3*(-49._dp/ &
     & 2._dp - 167._dp/2._dp*mono(14) + 5._dp/2._dp*mono(28) + logeval(5)*(-14 - 58*mono(14) + 6*mono(28) - 38* &
     & mono(42)) + 133._dp/2._dp*mono(42) + 8*mono(56)) + logeval(5)**3*(1._dp/2._dp - 3._dp/2._dp*mono(14) - 37._dp/ &
     & 6._dp*mono(28) - 13._dp/3._dp*mono(42) - 5._dp/3._dp*mono(56)) + g3eval(5)*(g3eval(5)*(6 + 16*mono(14) + 27* &
     & mono(28) + 3*mono(42)) + logeval(5)*(9 - 20*mono(14) + 20*mono(28) + logeval(5)*(-6 - 16*mono(14) - 27* &
     & mono(28) - 3*mono(42)) + 46*mono(42) + 3*mono(56)))))))))

    c2_S_nnlo_C_ns(1,:) = real(d2, dp)
    cL_S_nnlo_C_ns(1,:) = real(dL, dp)
    c3_S_nnlo_C_ns(1,:) = real(d3, dp)

    c2_S_nnlo_C_ns(2,:) = Ca_col*Cf_col*inv(3)*(5*zeta3 - 547._dp/27._dp + zeta2*(28._dp/3._dp - 4*logeval(3) + 2*logeval(5) - 4*logeval(6)) + &
     &  logeval(3)*(200._dp/9._dp - 22._dp/3._dp*logeval(3) + 22._dp/3._dp*logeval(5) - 44._dp/3._dp*logeval(6)) + &
     &  logeval(6)*(200._dp/9._dp - 22._dp/3._dp*logeval(6)) + LL*(2*zeta2 - 11._dp*LL/6._dp - 100._dp/9._dp + &
     &  22._dp/3._dp*logeval(3) - 11._dp/3._dp*logeval(5) + 22._dp/3._dp*logeval(6)) + logeval(5)*(-100._dp/9._dp - &
     &  11._dp/6._dp*logeval(5) + 22._dp/3._dp*logeval(6))) + Cf_col*(Cf_col*inv(3)*(8 + 16*zeta3 + zeta2*(8 - 16* &
     & logeval(3) + 8*logeval(5) - 16*logeval(6)) + g3eval(5)*(4 - 8*logeval(3) + 4*logeval(5) - 8*logeval(6)) + LL* &
     & (11 + 8*zeta2 + 4*g3eval(5) + LL*(3 + 4*logeval(3)) + (2 - 2*logeval(5))*logeval(5) + logeval(3)*(2 - 12* &
     & logeval(3) + 8*logeval(5) - 16*logeval(6)) - 8*logeval(6)) + logeval(6)*(-18 + 4*logeval(6)) + logeval(5)*(7 + &
     &  logeval(5)*(-3 - 2*logeval(5) + 4*logeval(6))) + logeval(3)*(-12 + logeval(5)*(10 + 8*logeval(5) - 16* &
     & logeval(6)) + logeval(6)*(-12 + 16*logeval(6)) + logeval(3)*(-12 + 8*logeval(3) - 12*logeval(5) + 24* &
     & logeval(6)))) + inv(3)*(LL*(LL*(2._dp*nn_f*tr_col/3._dp + 4._dp*nn_h*tr_col/3._dp) + nn_h*tr_col*(4._dp/3._dp - 8._dp/3._dp* &
     & logeval(3) - 8._dp/3._dp*logeval(6)) + nn_f*tr_col*(32._dp/9._dp - 8._dp/3._dp*logeval(3) + 4._dp/3._dp*logeval(5) - &
     &  8._dp/3._dp*logeval(6))) + nn_h*tr_col*(8._dp/3._dp*logeval(3)*logeval(5) + logeval(5)*(-4._dp/3._dp - 4._dp/3._dp* &
     & logeval(5) + 8._dp/3._dp*logeval(6))) + nn_f*tr_col*(-8._dp*zeta2/3._dp + 188._dp/27._dp + logeval(5)*(32._dp/ &
     & 9._dp + 2._dp/3._dp*logeval(5) - 8._dp/3._dp*logeval(6)) + logeval(6)*(-64._dp/9._dp + 8._dp/3._dp* &
     & logeval(6)) + logeval(3)*(-64._dp/9._dp + 8._dp/3._dp*logeval(3) - 8._dp/3._dp*logeval(5) + 16._dp/3._dp* &
     & logeval(6)))))

    cL_S_nnlo_C_ns(2,:) = Ca_col*Cf_col*inv(3)*inv(4)*(5*zeta3 - 547._dp/27._dp + zeta2*(28._dp/3._dp - 4*logeval(3) + 2*logeval(5) - 4* &
     & logeval(6)) + logeval(3)*(200._dp/9._dp - 22._dp/3._dp*logeval(3) + 22._dp/3._dp*logeval(5) - 44._dp/3._dp* &
     & logeval(6)) + logeval(6)*(200._dp/9._dp - 22._dp/3._dp*logeval(6)) + LL*(2*zeta2 - 11._dp*LL/6._dp - 100._dp/ &
     & 9._dp + 22._dp/3._dp*logeval(3) - 11._dp/3._dp*logeval(5) + 22._dp/3._dp*logeval(6)) + logeval(5)*(-100._dp/ &
     & 9._dp - 11._dp/6._dp*logeval(5) + 22._dp/3._dp*logeval(6)))*mono(14) + Cf_col*(Cf_col*inv(3)*inv(4)*(8 + 16*zeta3 + &
     &  zeta2*(8 - 16*logeval(3) + 8*logeval(5) - 16*logeval(6)) + g3eval(5)*(4 - 8*logeval(3) + 4*logeval(5) - 8* &
     & logeval(6)) + LL*(11 + 8*zeta2 + 4*g3eval(5) + LL*(3 + 4*logeval(3)) - 2*logeval(5)**2 + logeval(3)*(2 - 12* &
     & logeval(3) + 8*logeval(5) - 16*logeval(6)) - 6*logeval(6)) - 16*logeval(6) + logeval(5)*(5 + 6*logeval(6) + &
     &  logeval(5)*(-5 - 2*logeval(5) + 4*logeval(6))) + logeval(3)*(-12 + logeval(5)*(14 + 8*logeval(5) - 16* &
     & logeval(6)) + logeval(6)*(-16 + 16*logeval(6)) + logeval(3)*(-12 + 8*logeval(3) - 12*logeval(5) + 24* &
     & logeval(6))))*mono(14) + inv(3)*inv(4)*(LL*(LL*(2._dp*nn_f*tr_col/3._dp + 4._dp*nn_h*tr_col/3._dp) + nn_h*tr_col*(4._dp/3._dp - &
     &  8._dp/3._dp*logeval(3) - 8._dp/3._dp*logeval(6)) + nn_f*tr_col*(32._dp/9._dp - 8._dp/3._dp*logeval(3) + 4._dp/ &
     & 3._dp*logeval(5) - 8._dp/3._dp*logeval(6))) + nn_h*tr_col*(8._dp/3._dp*logeval(3)*logeval(5) + logeval(5)*(-4._dp/ &
     & 3._dp - 4._dp/3._dp*logeval(5) + 8._dp/3._dp*logeval(6))) + nn_f*tr_col*(-8._dp*zeta2/3._dp + 188._dp/27._dp + &
     &  logeval(5)*(32._dp/9._dp + 2._dp/3._dp*logeval(5) - 8._dp/3._dp*logeval(6)) + logeval(6)*(-64._dp/9._dp + &
     &  8._dp/3._dp*logeval(6)) + logeval(3)*(-64._dp/9._dp + 8._dp/3._dp*logeval(3) - 8._dp/3._dp*logeval(5) + &
     &  16._dp/3._dp*logeval(6))))*mono(14))

    c3_S_nnlo_C_ns(2,:) = Ca_col*Cf_col*inv(3)*inv(4)*(5*zeta3 - 547._dp/27._dp + zeta2*(28._dp/3._dp - 4*logeval(3) + 2*logeval(5) - 4* &
     & logeval(6)) + logeval(3)*(200._dp/9._dp - 22._dp/3._dp*logeval(3) + 22._dp/3._dp*logeval(5) - 44._dp/3._dp* &
     & logeval(6)) + logeval(6)*(200._dp/9._dp - 22._dp/3._dp*logeval(6)) + LL*(2*zeta2 - 11._dp*LL/6._dp - 100._dp/ &
     & 9._dp + 22._dp/3._dp*logeval(3) - 11._dp/3._dp*logeval(5) + 22._dp/3._dp*logeval(6)) + logeval(5)*(-100._dp/ &
     & 9._dp - 11._dp/6._dp*logeval(5) + 22._dp/3._dp*logeval(6))) + Cf_col*(inv(3)*inv(4)*(LL*(LL*(2._dp*nn_f*tr_col/3._dp + &
     &  4._dp*nn_h*tr_col/3._dp) + nn_h*tr_col*(4._dp/3._dp - 8._dp/3._dp*logeval(3) - 8._dp/3._dp*logeval(6)) + nn_f*tr_col*(32._dp/ &
     & 9._dp - 8._dp/3._dp*logeval(3) + 4._dp/3._dp*logeval(5) - 8._dp/3._dp*logeval(6))) + nn_h*tr_col*(8._dp/3._dp* &
     & logeval(3)*logeval(5) + logeval(5)*(-4._dp/3._dp - 4._dp/3._dp*logeval(5) + 8._dp/3._dp*logeval(6))) + nn_f*tr_col* &
     & (-8._dp*zeta2/3._dp + 188._dp/27._dp + logeval(5)*(32._dp/9._dp + 2._dp/3._dp*logeval(5) - 8._dp/3._dp* &
     & logeval(6)) + logeval(6)*(-64._dp/9._dp + 8._dp/3._dp*logeval(6)) + logeval(3)*(-64._dp/9._dp + 8._dp/3._dp* &
     & logeval(3) - 8._dp/3._dp*logeval(5) + 16._dp/3._dp*logeval(6)))) + Cf_col*inv(3)*(2*LL*logeval(5) + 4*logeval(6)** &
     & 2 + inv(4)*(8 + 16*zeta3 + zeta2*(8 - 16*logeval(3) + 8*logeval(5) - 16*logeval(6)) + g3eval(5)*(4 - 8* &
     & logeval(3) + 4*logeval(5) - 8*logeval(6)) + LL*(11 + 8*zeta2 + 4*g3eval(5) + LL*(3 + 4*logeval(3)) - 2* &
     & logeval(5)**2 + logeval(3)*(2 - 12*logeval(3) + 8*logeval(5) - 16*logeval(6)) + logeval(6)*(-8 - 2* &
     & mono(14))) + logeval(6)*(-18 - 2*mono(14)) + logeval(5)*(7 + 2*mono(14) - 6*logeval(6)*mono(14) + logeval(5)* &
     & (-3 - 2*logeval(5) + 4*logeval(6) + 2*mono(14))) + logeval(3)*(-12 + logeval(3)*(-12 + 8*logeval(3) - 12* &
     & logeval(5) + 24*logeval(6)) + logeval(5)*(10 + 8*logeval(5) - 16*logeval(6) - 4*mono(14)) + logeval(6)*(-12 + &
     &  16*logeval(6) + 4*mono(14))))))

    if (dotayl) then
		 c2_S_nnlo_C_ns(3,:) = tayres(1,:)
     cL_S_nnlo_C_ns(3,:) = tayres(2,:)
     c3_S_nnlo_C_ns(3,:) = tayres(3,:)
	  else
     c2_S_nnlo_C_ns(3,:) = Ca_col*Cf_col*(logeval(1)*logeval(2)*(-4 + 2*mono(1)) + g3eval(4)*(4 - 2*mono(1) + inv(3)*logeval(1)*(-4 + 4*mono(1) - &
      &  2*mono(2))) + g4eval(30)*inv(4)*(-4 + 5*mono(1) - mono(14) + mono(15)) + LL*(zeta2*(-2 + mono(1)) + 11._dp/ &
      & 12._dp*inv(5)**2*mono(1) + logeval(3)*(-22._dp/3._dp + 11._dp/3._dp*mono(1)) + LL*(11._dp/6._dp - 11._dp/ &
      & 12._dp*mono(1)) + g2eval(4)*inv(3)*(-11._dp/3._dp + 11._dp/3._dp*mono(1) - 11._dp/6._dp*mono(2)) + inv(3)* &
      & (11._dp/3._dp*logeval(5) + logeval(6)*(-11._dp/3._dp - 11._dp/3._dp*mono(1) + 11._dp/6._dp*mono(2)) + &
      &  logeval(1)*(-22._dp/3._dp + 16._dp/3._dp*mono(1) - 8._dp/3._dp*mono(2) + logeval(1)*(-1 + mono(1) - 1._dp/ &
      & 2._dp*mono(2)))) + inv(5)**2*(299._dp/18._dp*mono(2) - 253._dp/18._dp*mono(3) + 266._dp/9._dp*mono(15) - &
      &  473._dp/18._dp*mono(16) + 100._dp/9._dp*mono(28) - 407._dp/36._dp*mono(29))) + inv(4)*(g4eval(31)*(4 - 5* &
      & mono(1) + mono(14) - mono(15)) + inv(4)*(inv(4)*logeval(3)**2*(25._dp/3._dp*inv(5)*mono(1) + inv(5)*(-47._dp/ &
      & 12._dp*mono(2) + 28._dp/3._dp*mono(14) + 109._dp/12._dp*mono(15) + 39._dp/4._dp*mono(16) - 45._dp/4._dp* &
      & mono(17) + 16*mono(28) + 135._dp/4._dp*mono(29) - 111._dp/4._dp*mono(30) + 9._dp/4._dp*mono(31) + 27* &
      & mono(42) - 32._dp/3._dp*mono(43) - 11._dp/12._dp*mono(44) + 41._dp/6._dp*mono(56) - 19._dp/6._dp*mono(57))) + &
      &  logeval(3)*(-11._dp/6._dp*inv(5)**2*mono(1) + inv(5)**2*(-326._dp/9._dp*mono(2) + 623._dp/18._dp*mono(3) - &
      &  1._dp/2._dp*mono(14) - 1067._dp/18._dp*mono(15) - 269._dp/9._dp*mono(16) + 1435._dp/18._dp*mono(17) - &
      &  301._dp/18._dp*mono(28) - 1147._dp/9._dp*mono(29) + 1861._dp/18._dp*mono(30) + 569._dp/18._dp*mono(31) - &
      &  935._dp/18._dp*mono(42) - 62._dp/9._dp*mono(43) + 509._dp/9._dp*mono(44) - 200._dp/9._dp*mono(56) + 407._dp/ &
      & 18._dp*mono(57))))) + g3eval(6)*inv(3)*(inv(4)*(logeval(3)*(-5 + 3*mono(1) - 5*mono(14) + 9._dp/2._dp* &
      & mono(15) - 2*mono(16)) + inv(4)**3*(logeval(6)*(1 + mono(1) - 2*mono(2) + 47._dp/2._dp*mono(15) - 50* &
      & mono(16) + 39*mono(17) - 12*mono(18) + 20*mono(28) - 107._dp/2._dp*mono(29) + 53*mono(30) - 12*mono(31) - 6* &
      & mono(32) - 10*mono(42) + 55._dp/2._dp*mono(43) - 16*mono(44) + 2*mono(56) - 3._dp/2._dp*mono(57)) + &
      &  logeval(5)*(-1 - mono(1) + 2*mono(2) - 47._dp/2._dp*mono(15) + 50*mono(16) - 39*mono(17) + 12*mono(18) - 20* &
      & mono(28) + 107._dp/2._dp*mono(29) - 53*mono(30) + 12*mono(31) + 6*mono(32) + 10*mono(42) - 55._dp/2._dp* &
      & mono(43) + 16*mono(44) - 2*mono(56) + 3._dp/2._dp*mono(57)) + logeval(1)*(-1 - 5*mono(1) + 7*mono(2) - 4* &
      & mono(14) - 43._dp/2._dp*mono(15) + 46*mono(16) - 30*mono(17) + 12*mono(18) - 8*mono(28) - 13._dp/2._dp* &
      & mono(29) + 16*mono(30) - 6*mono(31) + 6*mono(32) - 29._dp/2._dp*mono(43) + 14*mono(44) - mono(56) - 1._dp/ &
      & 2._dp*mono(57) + mono(58)))) + inv(3)*inv(4)**3*inv(5)**2*(2._dp/3._dp*mono(3) + 73._dp/3._dp*mono(4) - &
      &  343._dp/6._dp*mono(5) + 54*mono(6) - 18*mono(7) - 8._dp/3._dp*mono(16) + 325._dp/6._dp*mono(17) - 148._dp/ &
      & 3._dp*mono(18) - 5._dp/2._dp*mono(19) + 63._dp/2._dp*mono(20) - 12*mono(21) - 13._dp/3._dp*mono(29) + 185._dp/ &
      & 6._dp*mono(30) + 401._dp/6._dp*mono(31) - 243._dp/2._dp*mono(32) + 80*mono(33) - 27._dp/2._dp*mono(34) - 2* &
      & mono(42) + 2*mono(43) + 123._dp/2._dp*mono(44) - 203._dp/6._dp*mono(45) + 10._dp/3._dp*mono(46) + 22._dp/ &
      & 3._dp*mono(47) - 4*mono(56) + 21._dp/2._dp*mono(57) + 94._dp/3._dp*mono(58) - 167._dp/6._dp*mono(59) + 55._dp/ &
      & 6._dp*mono(60) - 2*mono(69) + 61._dp/6._dp*mono(70) - 17._dp/3._dp*mono(71) + 4._dp/3._dp*mono(72))) + &
      &  g3eval(5)*(g2eval(4)*inv(3)*inv(4)**4*(2 - 6*mono(1) + 6*mono(2) + 8*mono(14) - 15*mono(15) - 4*mono(16) + &
      &  30*mono(17) - 12*mono(18) + 14*mono(28) - 37*mono(29) + 32*mono(30) + 6*mono(31) - 6*mono(32) + 4*mono(42) - &
      &  7*mono(43) + 8*mono(44) + 2*mono(56) - 3*mono(57) + 2*mono(58)) + inv(3)*(logeval(3)*(-2 + 2*mono(1) - &
      &  mono(2)) + inv(4)**4*(logeval(6)*(mono(2)*(-12*mono(2)*mono(14) + mono(14)*(-12 + 2*mono(14) - 6*mono(15) - &
      &  6*mono(16) - 4*mono(28))) + mono(14)*(2*mono(14) - 6*mono(15) - 6*mono(16) - 4*mono(28)) + mono(1)*(-12* &
      & mono(1)*mono(14) + 30*mono(2)*mono(14) + mono(14)*(6 - 4*mono(14) + 12*mono(15) + 12*mono(16) + 8* &
      & mono(28)))) + logeval(5)*(2 - 2*mono(1) + mono(2) + 4*mono(14) + mono(15) + 8*mono(16) - 21*mono(17) + 12* &
      & mono(18) + 22*mono(28) - 47*mono(29) + 49*mono(30) - 24*mono(31) + 6*mono(32) + 2*mono(42) + 4*mono(43) - 2* &
      & mono(44) + 3*mono(56) - 3*mono(57) + mono(58)) + logeval(1)*(2 - 2*mono(1) + mono(2) + 8*mono(14) - 14* &
      & mono(15) + 28*mono(16) - 30*mono(17) + 12*mono(18) + 10*mono(28) - 2*mono(29) - 2*mono(30) - 6*mono(31) + 6* &
      & mono(32) + 12*mono(42) - 16*mono(43) + 8*mono(44) + 2*mono(56) - 2*mono(57) + mono(58)) + inv(5)**2*(20._dp/ &
      & 3._dp*mono(2) - 77._dp/3._dp*mono(3) + 347._dp/6._dp*mono(4) - 54*mono(5) + 18*mono(6) + 43._dp/3._dp* &
      & mono(15) - 62._dp/3._dp*mono(16) + 45._dp/2._dp*mono(17) + 133._dp/3._dp*mono(18) - 147._dp/2._dp*mono(19) + &
      &  30*mono(20) + 43._dp/6._dp*mono(28) + 110._dp/3._dp*mono(29) - 189._dp/2._dp*mono(30) + 548._dp/3._dp* &
      & mono(31) - 203._dp/2._dp*mono(32) + 12*mono(34) + 86._dp/3._dp*mono(42) - 181._dp/6._dp*mono(43) + 38* &
      & mono(44) + 563._dp/6._dp*mono(45) - 293._dp/3._dp*mono(46) + 24*mono(47) + 43._dp/2._dp*mono(56) - 104._dp/ &
      & 3._dp*mono(57) + 761._dp/6._dp*mono(58) - 84*mono(59) + 77._dp/6._dp*mono(60) + 5._dp/3._dp*mono(69) + &
      &  110._dp/3._dp*mono(70) - 23*mono(71) + 5._dp/3._dp*mono(72) + 37._dp/6._dp*mono(83) - 11._dp/3._dp*mono(84) + &
      &  1._dp/3._dp*mono(85))))) + zeta2*(g2eval(4)*inv(3)*inv(4)**4*(-1 + 11*mono(1) - 13*mono(2) - 8*mono(14) + &
      &  91._dp/2._dp*mono(15) - 38*mono(16) - 21*mono(17) + 12*mono(18) + 4*mono(28) + 17._dp/2._dp*mono(29) - 5* &
      & mono(30) - 24*mono(31) + 6*mono(32) - 10*mono(42) + 67._dp/2._dp*mono(43) - 28*mono(44) + 5._dp/2._dp* &
      & mono(57) - 3*mono(58)) + inv(3)*(inv(4)**4*(logeval(5)*(-2 - 8*mono(14) - 12*mono(15) + 48*mono(16) - 60* &
      & mono(17) + 24*mono(18) - 16*mono(28) + 20*mono(29) - 16*mono(30) - 12*mono(31) + 12*mono(32) - 16*mono(43) + &
      &  8*mono(44) - 2*mono(56)) + logeval(3)*(-3 + 5*mono(1) - mono(2) - 12*mono(14) + 55._dp/2._dp*mono(15) - 30* &
      & mono(16) + 30*mono(17) - 12*mono(18) - 16*mono(28) + 49._dp/2._dp*mono(29) - 4*mono(30) + 6*mono(31) - 6* &
      & mono(32) - 16*mono(42) + 65._dp/2._dp*mono(43) - 14*mono(44) - 3*mono(56) + 13._dp/2._dp*mono(57) - 3* &
      & mono(58)) + logeval(6)*(2 + 2*mono(1) - mono(2) + 4*mono(14) + 23*mono(15) - 24*mono(16) + 9*mono(17) + 24* &
      & mono(28) - 33*mono(29) + 45*mono(30) - 18*mono(31) - 2*mono(42) + 28*mono(43) - 14*mono(44) + 3*mono(56) + &
      &  mono(57) - mono(58)) + logeval(1)*(2 - 2*mono(1) + mono(2) + 12*mono(14) - 23*mono(15) + 24*mono(16) - 9* &
      & mono(17) + 33*mono(29) - 45*mono(30) + 18*mono(31) + 18*mono(42) - 28*mono(43) + 14*mono(44) + mono(56) - &
      &  mono(57) + mono(58))) + inv(3)*inv(4)**4*inv(5)**2*(-8*mono(3) + 119._dp/3._dp*mono(4) - 653._dp/6._dp* &
      & mono(5) + 108*mono(6) - 36*mono(7) - 20*mono(16) + 323._dp/6._dp*mono(17) - 227._dp/2._dp*mono(18) - 55._dp/ &
      & 3._dp*mono(19) + 126*mono(20) - 60*mono(21) - 13*mono(29) - 131._dp/6._dp*mono(30) + 90*mono(31) - 1963._dp/ &
      & 6._dp*mono(32) + 493._dp/2._dp*mono(33) - 45*mono(34) - 12*mono(35) - 2*mono(42) - 36*mono(43) + 481._dp/ &
      & 6._dp*mono(44) - 517._dp/3._dp*mono(45) - 181._dp/3._dp*mono(46) + 254._dp/3._dp*mono(47) - 15._dp/2._dp* &
      & mono(48) - 6*mono(56) - 11._dp/2._dp*mono(57) + 61._dp/2._dp*mono(58) - 1195._dp/6._dp*mono(59) + 133._dp/ &
      & 2._dp*mono(60) + 157._dp/6._dp*mono(61) - 6*mono(69) + 20*mono(70) - 214._dp/3._dp*mono(71) - 13._dp/2._dp* &
      & mono(72) + 167._dp/6._dp*mono(73) - 2*mono(83) - 2*mono(84) - 28._dp/3._dp*mono(85) + 43._dp/6._dp* &
      & mono(86)))) + g2eval(4)*inv(3)*(inv(4)*(logeval(5)*logeval(6)*(1 + mono(1) - 2*mono(2) + mono(14) - 1._dp/ &
      & 2._dp*mono(15)) + logeval(6)**2*(-1._dp/2._dp - 1._dp/2._dp*mono(1) + mono(2) - 1._dp/2._dp*mono(14) + 1._dp/ &
      & 4._dp*mono(15)) + inv(4)**3*logeval(5)**2*(-3._dp/2._dp + 5._dp/2._dp*mono(1) - 2*mono(2) - 6*mono(14) + &
      &  25._dp/4._dp*mono(15) + 5*mono(16) - 15*mono(17) + 6*mono(18) - 10*mono(28) + 71._dp/4._dp*mono(29) - 13* &
      & mono(30) - 3*mono(31) + 3*mono(32) - 4*mono(42) + 15._dp/4._dp*mono(43) - 3*mono(44) - 3._dp/2._dp*mono(56) + &
      &  7._dp/4._dp*mono(57) - mono(58))) + inv(3)*inv(4)**3*(inv(5)*(-367._dp/36._dp*mono(2) + 145._dp/9._dp* &
      & mono(3) - 253._dp/18._dp*mono(4) - 475._dp/36._dp*mono(15) - 305._dp/36._dp*mono(16) + 160._dp/9._dp* &
      & mono(17) - 53._dp/3._dp*mono(18) - 18*mono(19) - 2*mono(28) - 421._dp/12._dp*mono(29) + 133._dp/4._dp* &
      & mono(30) - 167._dp/6._dp*mono(31) - 116._dp/3._dp*mono(32) - 4*mono(42) - 175._dp/12._dp*mono(43) - 535._dp/ &
      & 36._dp*mono(44) - 271._dp/18._dp*mono(45) - 59._dp/9._dp*mono(46) - 2*mono(56) - 637._dp/36._dp*mono(57) + &
      &  100._dp/9._dp*mono(58) - 145._dp/18._dp*mono(59) + 1._dp/2._dp*mono(70) - mono(71)) + inv(4)*(inv(5)**2* &
      & logeval(5)*(-20._dp/3._dp*mono(3) + 83._dp/3._dp*mono(4) - 353._dp/6._dp*mono(5) + 54*mono(6) - 18*mono(7) - &
      &  55._dp/3._dp*mono(16) + 104._dp/3._dp*mono(17) - 21*mono(18) - 190._dp/3._dp*mono(19) + 171._dp/2._dp* &
      & mono(20) - 30*mono(21) - 91._dp/6._dp*mono(29) - 77._dp/3._dp*mono(30) + 104*mono(31) - 554._dp/3._dp* &
      & mono(32) + 161._dp/2._dp*mono(33) + 18*mono(34) - 12*mono(35) - 4*mono(42) - 125._dp/3._dp*mono(43) + 101._dp/ &
      & 3._dp*mono(44) + 10*mono(45) - 412._dp/3._dp*mono(46) + 317._dp/3._dp*mono(47) - 18*mono(48) - 12*mono(56) - &
      &  37*mono(57) + 200._dp/3._dp*mono(58) - 316._dp/3._dp*mono(59) + 47*mono(60) - 11._dp/6._dp*mono(61) - 12* &
      & mono(69) - 14._dp/3._dp*mono(70) + 17._dp/6._dp*mono(71) - 8*mono(72) + 10._dp/3._dp*mono(73) - 4*mono(83) + &
      &  4._dp/3._dp*mono(84) - 1._dp/3._dp*mono(85) - 1._dp/3._dp*mono(86)) + inv(5)**2*logeval(6)*(31._dp/3._dp* &
      & mono(3) - 94._dp/3._dp*mono(4) + 182._dp/3._dp*mono(5) - 54*mono(6) + 18*mono(7) + 77._dp/3._dp*mono(16) - &
      &  82._dp/3._dp*mono(17) + 10*mono(18) + 212._dp/3._dp*mono(19) - 171._dp/2._dp*mono(20) + 30*mono(21) + &
      &  113._dp/6._dp*mono(29) + 154._dp/3._dp*mono(30) - 219._dp/2._dp*mono(31) + 532._dp/3._dp*mono(32) - 139._dp/ &
      & 2._dp*mono(33) - 18*mono(34) + 12*mono(35) + 4*mono(42) + 169._dp/3._dp*mono(43) - 13._dp/3._dp*mono(44) - 32* &
      & mono(45) + 434._dp/3._dp*mono(46) - 295._dp/3._dp*mono(47) + 18*mono(48) + 12*mono(56) + 59*mono(57) - &
      &  178._dp/3._dp*mono(58) + 272._dp/3._dp*mono(59) - 36*mono(60) + 11._dp/3._dp*mono(61) + 12*mono(69) + 58._dp/ &
      & 3._dp*mono(70) - 61._dp/6._dp*mono(71) + 8*mono(72) + 1._dp/3._dp*mono(73) + 4*mono(83) + 7._dp/3._dp* &
      & mono(84) - 10._dp/3._dp*mono(85) + 13._dp/6._dp*mono(86))))) + inv(3)*(g4eval(12)*(8 - 8*mono(1) + 4* &
      & mono(2)) + logeval(5)**2*logeval(6)*(-1 + mono(1) - 1._dp/2._dp*mono(2)) + g3eval(10)*inv(4)**4*(logeval(5)*(- &
      & 9*mono(2)*mono(14) + mono(1)*(-11*mono(1)*mono(14) + 9*mono(2)*mono(14) + mono(14)*(15 - 12*mono(14) + 33* &
      & mono(15) - 18*mono(16) + 10*mono(28) - 10*mono(29) - mono(42))) + mono(14)*(-4 + 12*mono(14) - 33*mono(15) + &
      &  18*mono(16) - 10*mono(28) + 10*mono(29) + mono(42))) + logeval(6)*(9*mono(2)*mono(14) + mono(14)*(4 - 12* &
      & mono(14) + 33*mono(15) - 18*mono(16) + 10*mono(28) - 10*mono(29) - mono(42)) + mono(1)*(11*mono(1)*mono(14) - &
      &  9*mono(2)*mono(14) + mono(14)*(-15 + 12*mono(14) - 33*mono(15) + 18*mono(16) - 10*mono(28) + 10*mono(29) + &
      &  mono(42))))) + g3eval(18)*inv(4)**4*(logeval(5)*(4*mono(1) - 5*mono(2) + 4*mono(14) - 2*mono(15) + 4* &
      & mono(16) - 9*mono(17) - 12*mono(28) + 60*mono(29) - 69*mono(30) + 18*mono(31) + 10*mono(42) - 13*mono(43) + 2* &
      & mono(44) - mono(56) + 2*mono(57) - mono(58)) + logeval(6)*(-4*mono(1) + 5*mono(2) - 4*mono(14) + 2*mono(15) - &
      &  4*mono(16) + 9*mono(17) + 12*mono(28) - 60*mono(29) + 69*mono(30) - 18*mono(31) - 10*mono(42) + 13*mono(43) - &
      &  2*mono(44) + mono(56) - 2*mono(57) + mono(58))) + inv(4)*(g4eval(38)*(-1 - mono(1) + 2*mono(2) - mono(14) + &
      &  1._dp/2._dp*mono(15)) + g4eval(28)*(3 - mono(1) - mono(2) + 3*mono(14) - 5._dp/2._dp*mono(15) + mono(16)) + &
      &  g4eval(41)*(1 - 3*mono(1) + 3*mono(2) + mono(14) - 3._dp/2._dp*mono(15) + mono(16)) + logeval(1)*logeval(3)** &
      & 2*(3._dp/2._dp - 5._dp/2._dp*mono(1) + 2*mono(2) + 3._dp/2._dp*mono(14) - 7._dp/4._dp*mono(15) + mono(16)) + &
      &  logeval(3)**2*(logeval(5)*(-3._dp/2._dp + 1._dp/2._dp*mono(1) + 1._dp/2._dp*mono(2) - 3._dp/2._dp*mono(14) + &
      &  5._dp/4._dp*mono(15) - 1._dp/2._dp*mono(16)) + logeval(6)*(3._dp/2._dp - 1._dp/2._dp*mono(1) - 1._dp/2._dp* &
      & mono(2) + 3._dp/2._dp*mono(14) - 5._dp/4._dp*mono(15) + 1._dp/2._dp*mono(16))) + inv(4)*(inv(5)**2*(131._dp/ &
      & 18._dp*mono(2) + 1121._dp/54._dp*mono(3) + 7._dp/27._dp*mono(4) - 18*mono(5) + 101._dp/12._dp*mono(15) + &
      &  5261._dp/108._dp*mono(16) + 1690._dp/27._dp*mono(17) - 4373._dp/54._dp*mono(18) + 4*mono(28) + 2647._dp/ &
      & 108._dp*mono(29) + 12287._dp/108._dp*mono(30) - 1798._dp/27._dp*mono(31) - 1147._dp/54._dp*mono(32) + 8* &
      & mono(42) + 4133._dp/108._dp*mono(43) + 2593._dp/108._dp*mono(44) - 1967._dp/54._dp*mono(45) + 4*mono(56) + &
      &  1747._dp/108._dp*mono(57) - 1331._dp/108._dp*mono(58)) + inv(4)**2*(mono(2)*((-12*g4eval(21) + 12* &
      & g4eval(29))*mono(2)*mono(14) + mono(14)*((2*g4eval(21) - 2*g4eval(29))*mono(14) + g4eval(21)*(-12 - 6* &
      & mono(15) - 6*mono(16) - 4*mono(28)) + g4eval(29)*(12 + 6*mono(15) + 6*mono(16) + 4*mono(28)))) + g4eval(32)* &
      & (mono(1)*(12*mono(1)*mono(14) - 30*mono(2)*mono(14) + mono(14)*(-6 + 4*mono(14) - 12*mono(15) - 12*mono(16) - &
      &  8*mono(28))) + mono(14)*(-2*mono(14) + 6*mono(15) + 6*mono(16) + 4*mono(28)) + mono(2)*(12*mono(2)*mono(14) + &
      &  mono(14)*(12 - 2*mono(14) + 6*mono(15) + 6*mono(16) + 4*mono(28)))) + mono(1)*(-4*g4eval(48) + (-12* &
      & g4eval(21) + 12*g4eval(29))*mono(1)*mono(14) + (30*g4eval(21) - 30*g4eval(29))*mono(2)*mono(14) + mono(14)*(- &
      & g3eval(19) + 1._dp/2._dp*g3eval(20) + (-4*g4eval(21) + 4*g4eval(29))*mono(14) + g4eval(29)*(-6 - 12*mono(15) - &
      &  12*mono(16) - 8*mono(28)) + g4eval(21)*(6 + 12*mono(15) + 12*mono(16) + 8*mono(28)))) + g4eval(20)*(-9* &
      & mono(2)*mono(14) + mono(1)*(-11*mono(1)*mono(14) + 9*mono(2)*mono(14) + mono(14)*(15 - 12*mono(14) + 33* &
      & mono(15) - 18*mono(16) + 10*mono(28) - 10*mono(29) - mono(42))) + mono(14)*(-4 + 12*mono(14) - 33*mono(15) + &
      &  18*mono(16) - 10*mono(28) + 10*mono(29) + mono(42))) + g4eval(24)*(-9*mono(2)*mono(14) + mono(1)*(-11* &
      & mono(1)*mono(14) + 9*mono(2)*mono(14) + mono(14)*(15 - 12*mono(14) + 33*mono(15) - 18*mono(16) + 10*mono(28) - &
      &  10*mono(29) - mono(42))) + mono(14)*(-4 + 12*mono(14) - 33*mono(15) + 18*mono(16) - 10*mono(28) + 10* &
      & mono(29) + mono(42))) + g4eval(26)*(-9*mono(2)*mono(14) + mono(1)*(-11*mono(1)*mono(14) + 9*mono(2)*mono(14) + &
      &  mono(14)*(15 - 12*mono(14) + 33*mono(15) - 18*mono(16) + 10*mono(28) - 10*mono(29) - mono(42))) + mono(14)*(- &
      & 4 + 12*mono(14) - 33*mono(15) + 18*mono(16) - 10*mono(28) + 10*mono(29) + mono(42))) + g4eval(42)*(-9*mono(2)* &
      & mono(14) + mono(1)*(-11*mono(1)*mono(14) + 9*mono(2)*mono(14) + mono(14)*(15 - 12*mono(14) + 33*mono(15) - 18* &
      & mono(16) + 10*mono(28) - 10*mono(29) - mono(42))) + mono(14)*(-4 + 12*mono(14) - 33*mono(15) + 18*mono(16) - &
      &  10*mono(28) + 10*mono(29) + mono(42))) + g4eval(25)*(9*mono(2)*mono(14) + mono(14)*(4 - 12*mono(14) + 33* &
      & mono(15) - 18*mono(16) + 10*mono(28) - 10*mono(29) - mono(42)) + mono(1)*(11*mono(1)*mono(14) - 9*mono(2)* &
      & mono(14) + mono(14)*(-15 + 12*mono(14) - 33*mono(15) + 18*mono(16) - 10*mono(28) + 10*mono(29) + mono(42)))) + &
      &  mono(14)*((-5*g3eval(19) + 5._dp/2._dp*g3eval(20) + 2*g4eval(21) - 2*g4eval(29))*mono(14) + g4eval(21)*(-6* &
      & mono(15) - 6*mono(16) - 4*mono(28)) + g4eval(29)*(6*mono(15) + 6*mono(16) + 4*mono(28)) + g3eval(19)*(-2 - 12* &
      & mono(15) + 8*mono(16) - 6*mono(28) - 26*mono(29) + 32*mono(30) - 9*mono(31) - 12*mono(42) + 12*mono(43) - 3* &
      & mono(44)) + g3eval(20)*(1 + 6*mono(15) - 4*mono(16) + 3*mono(28) + 13*mono(29) - 16*mono(30) + 9._dp/2._dp* &
      & mono(31) + 6*mono(42) - 6*mono(43) + 3._dp/2._dp*mono(44))) + g3eval(13)*(3._dp/2._dp + 4*mono(14) - 25._dp/ &
      & 2._dp*mono(15) + 25*mono(16) - 12*mono(17) - 6*mono(28) + 21*mono(29) - 51._dp/2._dp*mono(30) + 27*mono(31) - &
      &  12*mono(32) - 4*mono(42) + 8*mono(43) - mono(44) - 3._dp/2._dp*mono(45)) + g2eval(2)*logeval(6)*(-3._dp/ &
      & 2._dp - 4*mono(14) + 25._dp/2._dp*mono(15) - 25*mono(16) + 12*mono(17) + 6*mono(28) - 21*mono(29) + 51._dp/ &
      & 2._dp*mono(30) - 27*mono(31) + 12*mono(32) + 4*mono(42) - 8*mono(43) + mono(44) + 3._dp/2._dp*mono(45)) + &
      &  g4eval(40)*(1 + mono(1) - 2*mono(2) - 4*mono(14) + 53._dp/2._dp*mono(15) - 22*mono(16) - 12*mono(17) + 12* &
      & mono(18) + 28*mono(28) - 157._dp/2._dp*mono(29) + 88*mono(30) - 42*mono(31) + 6*mono(32) - 12*mono(42) + &
      &  63._dp/2._dp*mono(43) - 18*mono(44) + 3*mono(56) - 5._dp/2._dp*mono(57)) + g4eval(27)*(-1 - mono(1) + 2* &
      & mono(2) - 4*mono(14) + 7._dp/2._dp*mono(15) - 18*mono(16) + 30*mono(17) - 12*mono(18) - 4*mono(28) - 23._dp/ &
      & 2._dp*mono(29) + 14*mono(30) + 6*mono(31) - 6*mono(32) - 8*mono(42) + 17._dp/2._dp*mono(43) - 2*mono(44) - &
      &  mono(56) + 1._dp/2._dp*mono(57)) + g4eval(43)*(-3 + 5*mono(1) - 4*mono(2) - 8*mono(14) + 7._dp/2._dp* &
      & mono(15) + 6*mono(16) - 9*mono(17) - 30*mono(28) + 141._dp/2._dp*mono(29) - 69*mono(30) + 18*mono(31) - 2* &
      & mono(42) - 9._dp/2._dp*mono(43) - 4*mono(56) + 9._dp/2._dp*mono(57) - 2*mono(58)) + g4eval(39)*(4*mono(1) - 5* &
      & mono(2) + 4*mono(14) - 2*mono(15) + 4*mono(16) - 9*mono(17) - 12*mono(28) + 60*mono(29) - 69*mono(30) + 18* &
      & mono(31) + 10*mono(42) - 13*mono(43) + 2*mono(44) - mono(56) + 2*mono(57) - mono(58)) + g4eval(46)*(4* &
      & mono(1) - 5*mono(2) + 4*mono(14) - 2*mono(15) + 4*mono(16) - 9*mono(17) - 12*mono(28) + 60*mono(29) - 69* &
      & mono(30) + 18*mono(31) + 10*mono(42) - 13*mono(43) + 2*mono(44) - mono(56) + 2*mono(57) - mono(58)) + &
      &  g4eval(9)*(-2 + 2*mono(1) - mono(2) - 4*mono(14) - 7*mono(15) + 16*mono(16) - 9*mono(17) - 24*mono(28) + 57* &
      & mono(29) - 57*mono(30) + 18*mono(31) + 2*mono(42) - 12*mono(43) + 6*mono(44) - 3*mono(56) + 3*mono(57) - &
      &  mono(58)) + g4eval(13)*(-2 + 2*mono(1) - mono(2) - 10*mono(15) - 12*mono(16) + 42*mono(17) - 24*mono(18) - &
      &  32*mono(28) + 82*mono(29) - 92*mono(30) + 48*mono(31) - 12*mono(32) + 4*mono(42) - 16*mono(43) + 8*mono(44) - &
      &  4*mono(56) + 4*mono(57) - mono(58)) + g4eval(16)*(-2 + 2*mono(1) - mono(2) - 22*mono(15) + 36*mono(16) - 18* &
      & mono(17) - 36*mono(28) + 102*mono(29) - 108*mono(30) + 36*mono(31) + 12*mono(42) - 32*mono(43) + 16*mono(44) - &
      &  4*mono(56) + 4*mono(57) - mono(58)) + g4eval(48)*(5*mono(2) + 4*mono(14) - 22*mono(15) + 12*mono(16) + 21* &
      & mono(17) - 12*mono(18) - 10*mono(28) + 20*mono(29) - 25*mono(30) + 24*mono(31) - 6*mono(32) + 6*mono(42) - 19* &
      & mono(43) + 14*mono(44) - mono(56) + mono(58)) + g4eval(47)*(-4*mono(1) + 5*mono(2) - 4*mono(14) + 2*mono(15) - &
      &  4*mono(16) + 9*mono(17) + 12*mono(28) - 60*mono(29) + 69*mono(30) - 18*mono(31) - 10*mono(42) + 13*mono(43) - &
      &  2*mono(44) + mono(56) - 2*mono(57) + mono(58)) + g4eval(14)*(5 + mono(1) - 5*mono(2) + 16*mono(14) + 41._dp/ &
      & 2._dp*mono(15) - 58*mono(16) + 39*mono(17) - 12*mono(18) + 44*mono(28) - 125._dp/2._dp*mono(29) + 47* &
      & mono(30) - 12*mono(31) - 6*mono(32) + 6*mono(42) + 37._dp/2._dp*mono(43) - 16*mono(44) + 6*mono(56) - 9._dp/ &
      & 2._dp*mono(57) + mono(58)) + g4eval(19)*(7 - mono(1) - 4*mono(2) + 32*mono(14) - 47._dp/2._dp*mono(15) + 10* &
      & mono(16) - 9*mono(17) + 30*mono(28) + 51._dp/2._dp*mono(29) - 57*mono(30) + 18*mono(31) + 38*mono(42) - &
      &  75._dp/2._dp*mono(43) + 12*mono(44) + 6*mono(56) - 9._dp/2._dp*mono(57) + 2*mono(58)) + zeta3*(-6 + mono(1) - &
      &  1._dp/2._dp*mono(2) - 36*mono(14) + 49*mono(15) - 62*mono(16) + 27*mono(17) - 129*mono(29) + 150*mono(30) - &
      &  54*mono(31) - 54*mono(42) + 64*mono(43) - 32*mono(44) - 3*mono(56) - 2*mono(57) - 1._dp/2._dp*mono(58)) + &
      &  logeval(5)*(mono(2)*((-12*g3eval(8) + 12*g3eval(11))*mono(2)*mono(14) + mono(14)*((2*g3eval(8) - 2* &
      & g3eval(11))*mono(14) + g3eval(8)*(-12 - 6*mono(15) - 6*mono(16) - 4*mono(28)) + g3eval(11)*(12 + 6*mono(15) + &
      &  6*mono(16) + 4*mono(28)))) + mono(1)*((-12*g3eval(8) + 12*g3eval(11))*mono(1)*mono(14) + (30*g3eval(8) - 30* &
      & g3eval(11))*mono(2)*mono(14) + mono(14)*(-1._dp/2._dp*g2eval(5) + (-4*g3eval(8) + 4*g3eval(11))*mono(14) + &
      &  g3eval(11)*(-6 - 12*mono(15) - 12*mono(16) - 8*mono(28)) + g3eval(8)*(6 + 12*mono(15) + 12*mono(16) + 8* &
      & mono(28)))) + mono(14)*((-5._dp/2._dp*g2eval(5) + 2*g3eval(8) - 2*g3eval(11))*mono(14) + g3eval(8)*(-6* &
      & mono(15) - 6*mono(16) - 4*mono(28)) + g3eval(11)*(6*mono(15) + 6*mono(16) + 4*mono(28)) + g2eval(5)*(-1 - 6* &
      & mono(15) + 4*mono(16) - 3*mono(28) - 13*mono(29) + 16*mono(30) - 9._dp/2._dp*mono(31) - 6*mono(42) + 6* &
      & mono(43) - 3._dp/2._dp*mono(44))) + g2eval(2)*(3._dp/2._dp + 4*mono(14) - 25._dp/2._dp*mono(15) + 25* &
      & mono(16) - 12*mono(17) - 6*mono(28) + 21*mono(29) - 51._dp/2._dp*mono(30) + 27*mono(31) - 12*mono(32) - 4* &
      & mono(42) + 8*mono(43) - mono(44) - 3._dp/2._dp*mono(45)) + logeval(6)**2*(1 - mono(1) + 1._dp/2._dp*mono(2) + &
      &  4*mono(14) - 7*mono(15) + 14*mono(16) - 15*mono(17) + 6*mono(18) + 5*mono(28) - mono(29) - mono(30) - 3* &
      & mono(31) + 3*mono(32) + 6*mono(42) - 8*mono(43) + 4*mono(44) + mono(56) - mono(57) + 1._dp/2._dp*mono(58))) + &
      &  logeval(6)*(mono(2)*((12*g3eval(8) - 12*g3eval(11))*mono(2)*mono(14) + mono(14)*((-2*g3eval(8) + 2* &
      & g3eval(11))*mono(14) + g3eval(11)*(-12 - 6*mono(15) - 6*mono(16) - 4*mono(28)) + g3eval(8)*(12 + 6*mono(15) + &
      &  6*mono(16) + 4*mono(28)))) + mono(1)*((12*g3eval(8) - 12*g3eval(11))*mono(1)*mono(14) + (-30*g3eval(8) + 30* &
      & g3eval(11))*mono(2)*mono(14) + mono(14)*(1._dp/2._dp*g2eval(5) + (4*g3eval(8) - 4*g3eval(11))*mono(14) + &
      &  g3eval(8)*(-6 - 12*mono(15) - 12*mono(16) - 8*mono(28)) + g3eval(11)*(6 + 12*mono(15) + 12*mono(16) + 8* &
      & mono(28)))) + mono(14)*((5._dp/2._dp*g2eval(5) - 2*g3eval(8) + 2*g3eval(11))*mono(14) + g3eval(11)*(-6* &
      & mono(15) - 6*mono(16) - 4*mono(28)) + g3eval(8)*(6*mono(15) + 6*mono(16) + 4*mono(28)) + g2eval(5)*(1 + 6* &
      & mono(15) - 4*mono(16) + 3*mono(28) + 13*mono(29) - 16*mono(30) + 9._dp/2._dp*mono(31) + 6*mono(42) - 6* &
      & mono(43) + 3._dp/2._dp*mono(44))) + logeval(6)**2*(-1._dp/3._dp + 1._dp/3._dp*mono(1) - 1._dp/6._dp*mono(2) - &
      &  4._dp/3._dp*mono(14) + 7._dp/3._dp*mono(15) - 14._dp/3._dp*mono(16) + 5*mono(17) - 2*mono(18) - 5._dp/3._dp* &
      & mono(28) + 1._dp/3._dp*mono(29) + 1._dp/3._dp*mono(30) + mono(31) - mono(32) - 2*mono(42) + 8._dp/3._dp* &
      & mono(43) - 4._dp/3._dp*mono(44) - 1._dp/3._dp*mono(56) + 1._dp/3._dp*mono(57) - 1._dp/6._dp*mono(58))) + &
      &  logeval(3)*(logeval(6)**2*(1._dp/2._dp - 3._dp/2._dp*mono(1) + 3._dp/2._dp*mono(2) + 2*mono(14) - 9._dp/ &
      & 4._dp*mono(15) - 7*mono(16) + 15*mono(17) - 6*mono(18) + 4*mono(28) - 47._dp/4._dp*mono(29) + 10*mono(30) + 3* &
      & mono(31) - 3*mono(32) + 1._dp/4._dp*mono(43) + mono(44) + 1._dp/2._dp*mono(56) - 3._dp/4._dp*mono(57) + 1._dp/ &
      & 2._dp*mono(58)) + logeval(5)*(logeval(6)*(-1 + 3*mono(1) - 3*mono(2) - 4*mono(14) + 9._dp/2._dp*mono(15) + 14* &
      & mono(16) - 30*mono(17) + 12*mono(18) - 8*mono(28) + 47._dp/2._dp*mono(29) - 20*mono(30) - 6*mono(31) + 6* &
      & mono(32) - 1._dp/2._dp*mono(43) - 2*mono(44) - mono(56) + 3._dp/2._dp*mono(57) - mono(58)) + logeval(5)* &
      & (3._dp/2._dp - 5._dp/2._dp*mono(1) + 2*mono(2) + 6*mono(14) - 25._dp/4._dp*mono(15) - 5*mono(16) + 15* &
      & mono(17) - 6*mono(18) + 10*mono(28) - 71._dp/4._dp*mono(29) + 13*mono(30) + 3*mono(31) - 3*mono(32) + 4* &
      & mono(42) - 15._dp/4._dp*mono(43) + 3*mono(44) + 3._dp/2._dp*mono(56) - 7._dp/4._dp*mono(57) + mono(58)))) + &
      &  logeval(1)*(logeval(3)*(logeval(5)*(1 + mono(1) - 2*mono(2) + 4*mono(14) + 17._dp/2._dp*mono(15) - 30* &
      & mono(16) + 30*mono(17) - 12*mono(18) + 8*mono(28) - 17._dp/2._dp*mono(29) + 2*mono(30) + 6*mono(31) - 6* &
      & mono(32) + 15._dp/2._dp*mono(43) - 6*mono(44) + mono(56) - 1._dp/2._dp*mono(57)) + logeval(6)*(-1 - mono(1) + &
      &  2*mono(2) - 4*mono(14) - 17._dp/2._dp*mono(15) + 30*mono(16) - 30*mono(17) + 12*mono(18) - 8*mono(28) + &
      &  17._dp/2._dp*mono(29) - 2*mono(30) - 6*mono(31) + 6*mono(32) - 15._dp/2._dp*mono(43) + 6*mono(44) - &
      &  mono(56) + 1._dp/2._dp*mono(57))) + logeval(5)*logeval(6)*(-2 + 2*mono(1) - mono(2) - 8*mono(14) + 14* &
      & mono(15) - 28*mono(16) + 30*mono(17) - 12*mono(18) - 10*mono(28) + 2*mono(29) + 2*mono(30) + 6*mono(31) - 6* &
      & mono(32) - 12*mono(42) + 16*mono(43) - 8*mono(44) - 2*mono(56) + 2*mono(57) - mono(58)) + logeval(6)**2*(1 - &
      &  mono(1) + 1._dp/2._dp*mono(2) + 4*mono(14) - 7*mono(15) + 14*mono(16) - 15*mono(17) + 6*mono(18) + 5* &
      & mono(28) - mono(29) - mono(30) - 3*mono(31) + 3*mono(32) + 6*mono(42) - 8*mono(43) + 4*mono(44) + mono(56) - &
      &  mono(57) + 1._dp/2._dp*mono(58)) + logeval(1)*(logeval(5)*(mono(1)*(6*mono(1)*mono(14) - 15*mono(2)* &
      & mono(14) + mono(14)*(-3 + 2*mono(14) - 6*mono(15) - 6*mono(16) - 4*mono(28))) + mono(14)*(-mono(14) + 3* &
      & mono(15) + 3*mono(16) + 2*mono(28)) + mono(2)*(6*mono(2)*mono(14) + mono(14)*(6 - mono(14) + 3*mono(15) + 3* &
      & mono(16) + 2*mono(28)))) + logeval(3)*(1._dp/2._dp + 5._dp/2._dp*mono(1) - 7._dp/2._dp*mono(2) + 2*mono(14) + &
      &  43._dp/4._dp*mono(15) - 23*mono(16) + 15*mono(17) - 6*mono(18) + 4*mono(28) + 13._dp/4._dp*mono(29) - 8* &
      & mono(30) + 3*mono(31) - 3*mono(32) + 29._dp/4._dp*mono(43) - 7*mono(44) + 1._dp/2._dp*mono(56) + 1._dp/4._dp* &
      & mono(57) - 1._dp/2._dp*mono(58)) + logeval(6)*(1 - mono(1) + 1._dp/2._dp*mono(2) + 4*mono(14) - mono(15) - 10* &
      & mono(16) + 15*mono(17) - 6*mono(18) + 7*mono(28) - 11*mono(29) + 7*mono(30) + 3*mono(31) - 3*mono(32) + 2* &
      & mono(42) + mono(56) - mono(57) + 1._dp/2._dp*mono(58)) + logeval(1)*(-1._dp/2._dp + 1._dp/2._dp*mono(1) - &
      &  1._dp/4._dp*mono(2) - 2*mono(14) + mono(15) + 3*mono(16) - 5*mono(17) + 2*mono(18) - 10._dp/3._dp*mono(28) + &
      &  14._dp/3._dp*mono(29) - 17._dp/6._dp*mono(30) - mono(31) + mono(32) - 4._dp/3._dp*mono(42) + 2._dp/3._dp* &
      & mono(43) - 1._dp/3._dp*mono(44) - 1._dp/2._dp*mono(56) + 1._dp/2._dp*mono(57) - 1._dp/4._dp*mono(58))))))) + &
      &  g3eval(15)*inv(4)*(logeval(6)*(1 + mono(1) - 2*mono(2) + mono(14) - 1._dp/2._dp*mono(15)) + logeval(5)*(-1 - &
      &  mono(1) + 2*mono(2) - mono(14) + 1._dp/2._dp*mono(15)) + inv(4)**2*inv(5)**2*(-22._dp/3._dp*mono(2) + 22._dp/ &
      & 3._dp*mono(3) - 11._dp/3._dp*mono(4) - 47._dp/3._dp*mono(15) - 10._dp/3._dp*mono(16) + 26._dp/3._dp*mono(17) - &
      &  8*mono(18) - 47._dp/6._dp*mono(28) - 83._dp/3._dp*mono(29) - 151._dp/6._dp*mono(30) + 62*mono(31) - 38* &
      & mono(32) - 29._dp/2._dp*mono(42) - 82*mono(43) + 757._dp/6._dp*mono(44) - 179._dp/3._dp*mono(45) - 20._dp/ &
      & 3._dp*mono(46) - 79._dp/2._dp*mono(56) + 136._dp/3._dp*mono(57) - 71._dp/6._dp*mono(58) - 37._dp/3._dp* &
      & mono(59) - 35._dp/6._dp*mono(69) + 22._dp/3._dp*mono(70) - 31._dp/6._dp*mono(71))) + g3eval(16)*inv(4)**3* &
      & (inv(4)*(logeval(6)*(-3 + 5*mono(1) - 4*mono(2) - 8*mono(14) + 7._dp/2._dp*mono(15) + 6*mono(16) - 9* &
      & mono(17) - 30*mono(28) + 141._dp/2._dp*mono(29) - 69*mono(30) + 18*mono(31) - 2*mono(42) - 9._dp/2._dp* &
      & mono(43) - 4*mono(56) + 9._dp/2._dp*mono(57) - 2*mono(58)) + logeval(5)*(3 - 5*mono(1) + 4*mono(2) + 8* &
      & mono(14) - 7._dp/2._dp*mono(15) - 6*mono(16) + 9*mono(17) + 30*mono(28) - 141._dp/2._dp*mono(29) + 69* &
      & mono(30) - 18*mono(31) + 2*mono(42) + 9._dp/2._dp*mono(43) + 4*mono(56) - 9._dp/2._dp*mono(57) + 2* &
      & mono(58))) + inv(5)**2*(22._dp/3._dp*mono(2) - 22._dp/3._dp*mono(3) + 11._dp/3._dp*mono(4) + 47._dp/3._dp* &
      & mono(15) + 10._dp/3._dp*mono(16) - 26._dp/3._dp*mono(17) + 8*mono(18) + 47._dp/6._dp*mono(28) + 83._dp/3._dp* &
      & mono(29) + 151._dp/6._dp*mono(30) - 62*mono(31) + 38*mono(32) + 29._dp/2._dp*mono(42) + 82*mono(43) - 757._dp/ &
      & 6._dp*mono(44) + 179._dp/3._dp*mono(45) + 20._dp/3._dp*mono(46) + 79._dp/2._dp*mono(56) - 136._dp/3._dp* &
      & mono(57) + 71._dp/6._dp*mono(58) + 37._dp/3._dp*mono(59) + 35._dp/6._dp*mono(69) - 22._dp/3._dp*mono(70) + &
      &  31._dp/6._dp*mono(71))) + inv(3)*(g3eval(18)*inv(4)**4*inv(5)*(3*mono(2) - 26*mono(3) + 115._dp/2._dp* &
      & mono(4) - 54*mono(5) + 18*mono(6) + 7*mono(15) - 16*mono(16) - 47._dp/2._dp*mono(17) + 79*mono(18) - 81* &
      & mono(19) + 30*mono(20) + 4*mono(28) + 22*mono(29) - 207._dp/2._dp*mono(30) + 123*mono(31) - 127._dp/2._dp* &
      & mono(32) + 15*mono(33) + 12*mono(42) - 19._dp/2._dp*mono(43) - 45*mono(44) + 149._dp/2._dp*mono(45) - 23* &
      & mono(46) - 6*mono(47) + 12*mono(56) - 27*mono(57) + 61._dp/2._dp*mono(58) - mono(59) - 10*mono(60) + 4* &
      & mono(69) - 5._dp/2._dp*mono(70) + 3*mono(71) - 3*mono(72)) + g3eval(12)*inv(4)**3*inv(5)**2*(2._dp/3._dp* &
      & mono(3) + 61._dp/3._dp*mono(4) - 331._dp/6._dp*mono(5) + 54*mono(6) - 18*mono(7) - 8._dp/3._dp*mono(16) + &
      &  289._dp/6._dp*mono(17) - 401._dp/6._dp*mono(18) + 21._dp/2._dp*mono(19) + 63._dp/2._dp*mono(20) - 12* &
      & mono(21) - 13._dp/3._dp*mono(29) + 179._dp/6._dp*mono(30) + 97._dp/3._dp*mono(31) - 126*mono(32) + 98* &
      & mono(33) - 27._dp/2._dp*mono(34) - 2*mono(42) + 3*mono(43) + 50*mono(44) - 229._dp/3._dp*mono(45) + 76._dp/ &
      & 3._dp*mono(46) + 46._dp/3._dp*mono(47) - 4*mono(56) + 14*mono(57) + 53._dp/6._dp*mono(58) - 221._dp/6._dp* &
      & mono(59) + 145._dp/6._dp*mono(60) + mono(61) - 2*mono(69) + 38._dp/3._dp*mono(70) - 56._dp/3._dp*mono(71) + &
      &  22._dp/3._dp*mono(72) + 2*mono(73) - mono(85) + mono(86)) + g3eval(10)*inv(4)**4*inv(5)**2*(-53._dp/6._dp* &
      & mono(3) + 22._dp/3._dp*mono(4) - 19._dp/6._dp*mono(5) - 44._dp/3._dp*mono(16) - 163._dp/6._dp*mono(17) + 19* &
      & mono(18) + 49._dp/3._dp*mono(19) - 45._dp/2._dp*mono(20) - 13._dp/3._dp*mono(29) - 419._dp/6._dp*mono(30) + &
      &  17*mono(31) + 7._dp/6._dp*mono(32) + 32*mono(33) - 63*mono(34) + 12*mono(35) + 2*mono(42) - 97._dp/3._dp* &
      & mono(43) - 116._dp/3._dp*mono(44) - 47*mono(45) + 289._dp/3._dp*mono(46) - 296._dp/3._dp*mono(47) + 15* &
      & mono(48) + 6*mono(56) - 35*mono(57) - 307._dp/6._dp*mono(58) + 25._dp/3._dp*mono(59) + 13._dp/2._dp*mono(60) - &
      &  44._dp/3._dp*mono(61) + 6*mono(69) - 82._dp/3._dp*mono(70) - 305._dp/6._dp*mono(71) + 135._dp/2._dp* &
      & mono(72) - 82._dp/3._dp*mono(73) - mono(74) + 2*mono(83) - 149._dp/6._dp*mono(84) + 85._dp/3._dp*mono(85) - &
      &  55._dp/6._dp*mono(86) - 2*mono(87) + mono(99) - mono(100)) + inv(4)**3*(logeval(1)*(inv(5)**2*logeval(3)* &
      & (31._dp/2._dp*mono(3) - 37*mono(4) + 63*mono(5) - 54*mono(6) + 18*mono(7) + 34*mono(16) - 37*mono(17) + &
      &  113._dp/2._dp*mono(18) - 29*mono(19) - 9*mono(20) + 12*mono(21) + 20*mono(29) + 85._dp/2._dp*mono(30) - &
      &  81._dp/2._dp*mono(31) + 41*mono(32) - 17*mono(33) + 9*mono(34) + 2*mono(42) + 44*mono(43) + 2*mono(44) - &
      &  71._dp/2._dp*mono(45) + 115._dp/2._dp*mono(46) - 15*mono(47) + 4*mono(56) + 33*mono(57) - 87._dp/2._dp* &
      & mono(58) + 44*mono(59) - 10*mono(60) + 2*mono(69) + 3*mono(70) - mono(71) + 3._dp/2._dp*mono(72)) + inv(5)**2* &
      & (-179._dp/12._dp*mono(3) + 47._dp/6._dp*mono(4) + 46._dp/3._dp*mono(5) - 18*mono(6) - 63._dp/2._dp*mono(16) - &
      &  509._dp/12._dp*mono(17) + 713._dp/6._dp*mono(18) - 94*mono(19) - 53._dp/4._dp*mono(29) - 308._dp/3._dp* &
      & mono(30) + 865._dp/12._dp*mono(31) + 36*mono(32) - 91*mono(33) + 2*mono(42) - 163._dp/4._dp*mono(43) - 120* &
      & mono(44) + 2473._dp/12._dp*mono(45) - 356._dp/3._dp*mono(46) - 169._dp/6._dp*mono(47) + 4*mono(56) - 277._dp/ &
      & 4._dp*mono(57) + 117._dp/2._dp*mono(58) + 19._dp/3._dp*mono(59) - 149._dp/3._dp*mono(60) + 2*mono(69) - &
      &  65._dp/4._dp*mono(70) + 70._dp/3._dp*mono(71) - 115._dp/6._dp*mono(72))) + inv(5)**2*logeval(6)*(-433._dp/ &
      & 36._dp*mono(3) - 299._dp/18._dp*mono(4) + 253._dp/18._dp*mono(5) - 215._dp/9._dp*mono(16) - 1673._dp/36._dp* &
      & mono(17) - 773._dp/9._dp*mono(18) + 679._dp/6._dp*mono(19) - 30*mono(20) - 547._dp/36._dp*mono(29) - 1031._dp/ &
      & 18._dp*mono(30) - 5803._dp/36._dp*mono(31) + 91._dp/2._dp*mono(32) + 319._dp/6._dp*mono(33) - 12*mono(34) - 2* &
      & mono(42) - 469._dp/12._dp*mono(43) - 117._dp/2._dp*mono(44) - 6679._dp/36._dp*mono(45) + 2443._dp/18._dp* &
      & mono(46) + 5._dp/9._dp*mono(47) - 4*mono(56) - 199._dp/12._dp*mono(57) - 1046._dp/9._dp*mono(58) + 599._dp/ &
      & 18._dp*mono(59) + 485._dp/18._dp*mono(60) - 2*mono(69) - 637._dp/36._dp*mono(70) - 73._dp/9._dp*mono(71) + &
      &  199._dp/18._dp*mono(72) + 1._dp/2._dp*mono(84) - mono(85)) + inv(5)**2*logeval(5)*(100._dp/9._dp*mono(3) + &
      &  215._dp/9._dp*mono(16) + 85._dp/6._dp*mono(17) + 187._dp/3._dp*mono(18) - 71*mono(19) + 30*mono(20) + &
      &  547._dp/36._dp*mono(29) + 277._dp/6._dp*mono(30) + 973._dp/12._dp*mono(31) - 33._dp/2._dp*mono(32) - 11* &
      & mono(33) + 12*mono(34) + 2*mono(42) + 469._dp/12._dp*mono(43) + 151._dp/6._dp*mono(44) + 4675._dp/36._dp* &
      & mono(45) - 147._dp/2._dp*mono(46) + 27._dp/2._dp*mono(47) + 4*mono(56) + 199._dp/12._dp*mono(57) + 746._dp/ &
      & 9._dp*mono(58) - 347._dp/12._dp*mono(59) - 2._dp/3._dp*mono(60) + 2*mono(69) + 637._dp/36._dp*mono(70) - 3* &
      & mono(71) + 1._dp/4._dp*mono(72) - 1._dp/2._dp*mono(84) + mono(85)) + logeval(3)*(inv(5)**2*logeval(5)*(-2._dp/ &
      & 3._dp*mono(3) - 83._dp/3._dp*mono(4) + 353._dp/6._dp*mono(5) - 54*mono(6) + 18*mono(7) + 8._dp/3._dp* &
      & mono(16) - 377._dp/6._dp*mono(17) + 313._dp/6._dp*mono(18) + 1._dp/2._dp*mono(19) - 63._dp/2._dp*mono(20) + &
      &  12*mono(21) + 13._dp/3._dp*mono(29) - 223._dp/6._dp*mono(30) - 218._dp/3._dp*mono(31) + 126*mono(32) - 87* &
      & mono(33) + 27._dp/2._dp*mono(34) + 2*mono(42) - 3*mono(43) - 72*mono(44) + 130._dp/3._dp*mono(45) - 32._dp/ &
      & 3._dp*mono(46) - 35._dp/3._dp*mono(47) + 4*mono(56) - 14*mono(57) - 185._dp/6._dp*mono(58) + 199._dp/6._dp* &
      & mono(59) - 101._dp/6._dp*mono(60) - mono(61) + 2*mono(69) - 38._dp/3._dp*mono(70) + 34._dp/3._dp*mono(71) - &
      &  11._dp/3._dp*mono(72) - 2*mono(73) + mono(85) - mono(86)) + inv(5)**2*logeval(6)*(2._dp/3._dp*mono(3) + 35* &
      & mono(4) - 125._dp/2._dp*mono(5) + 54*mono(6) - 18*mono(7) - 8._dp/3._dp*mono(16) + 155._dp/2._dp*mono(17) - &
      &  75._dp/2._dp*mono(18) - 23._dp/2._dp*mono(19) + 63._dp/2._dp*mono(20) - 12*mono(21) - 13._dp/3._dp*mono(29) + &
      &  89._dp/2._dp*mono(30) + 113*mono(31) - 126*mono(32) + 76*mono(33) - 27._dp/2._dp*mono(34) - 2*mono(42) + 3* &
      & mono(43) + 94*mono(44) - 31._dp/3._dp*mono(45) - 4*mono(46) + 8*mono(47) - 4*mono(56) + 14*mono(57) + 317._dp/ &
      & 6._dp*mono(58) - 59._dp/2._dp*mono(59) + 19._dp/2._dp*mono(60) + mono(61) - 2*mono(69) + 38._dp/3._dp* &
      & mono(70) - 4*mono(71) + 2*mono(73) - mono(85) + mono(86))) + inv(4)*(logeval(1)*(inv(5)*logeval(1)*(-25._dp/ &
      & 3._dp*mono(2) + 235._dp/12._dp*mono(3) - 769._dp/24._dp*mono(4) + 27*mono(5) - 9*mono(6) - 34._dp/3._dp* &
      & mono(15) - 5*mono(16) + 649._dp/24._dp*mono(17) - 167._dp/3._dp*mono(18) + 93._dp/2._dp*mono(19) - 15* &
      & mono(20) - 3*mono(28) - 203._dp/6._dp*mono(29) + 118._dp/3._dp*mono(30) - 395._dp/12._dp*mono(31) + 3* &
      & mono(32) + 3._dp/2._dp*mono(33) - 9*mono(42) - 119._dp/4._dp*mono(43) + 575._dp/12._dp*mono(44) - 77._dp/ &
      & 3._dp*mono(45) - 127._dp/6._dp*mono(46) + 51._dp/4._dp*mono(47) - 9*mono(56) - 19._dp/3._dp*mono(57) + 71._dp/ &
      & 2._dp*mono(58) - 142._dp/3._dp*mono(59) + 365._dp/24._dp*mono(60) - 3*mono(69) + 23._dp/3._dp*mono(70) - &
      &  113._dp/12._dp*mono(71) + 59._dp/24._dp*mono(72)) + logeval(5)*(-2*inv(5)*mono(1)*mono(14) + inv(5)*(9._dp/ &
      & 2._dp*mono(2)*mono(14) + 15._dp/2._dp*mono(3)*mono(14) - 21*mono(4)*mono(14) + 12*mono(5)*mono(14) + mono(14)* &
      & (-2*mono(14) - 2*mono(15) + 31*mono(16) - 101._dp/2._dp*mono(17) + 85._dp/2._dp*mono(18) - 27*mono(19) + 12* &
      & mono(20) - 6*mono(28) + 31._dp/2._dp*mono(29) - 15._dp/2._dp*mono(30) + 49._dp/2._dp*mono(31) - 43*mono(32) + &
      &  45._dp/2._dp*mono(33) - 6*mono(42) + 17*mono(43) + 11*mono(44) - 77._dp/2._dp*mono(45) + 41._dp/2._dp* &
      & mono(46) - 2*mono(56) + 15*mono(57) - 22*mono(58) + 9*mono(59) + mono(60) - mono(71) + mono(72)))) + inv(5)* &
      & logeval(6)*(22._dp/3._dp*mono(2) - 16._dp/3._dp*mono(3) + 8._dp/3._dp*mono(4) + 28._dp/3._dp*mono(15) + &
      &  39._dp/2._dp*mono(16) - 157._dp/6._dp*mono(17) + 95._dp/3._dp*mono(18) - 12*mono(19) + 2*mono(28) + 94._dp/ &
      & 3._dp*mono(29) - 25._dp/3._dp*mono(30) + 175._dp/6._dp*mono(31) - 53._dp/2._dp*mono(32) + 27*mono(33) - 12* &
      & mono(34) + 6*mono(42) + 57._dp/2._dp*mono(43) + 29._dp/6._dp*mono(44) - 179._dp/6._dp*mono(45) + 161._dp/ &
      & 3._dp*mono(46) - 45._dp/2._dp*mono(47) + 6*mono(56) + 37._dp/3._dp*mono(57) - 25*mono(58) + 263._dp/6._dp* &
      & mono(59) - 107._dp/6._dp*mono(60) + 2*mono(69) - 23._dp/3._dp*mono(70) + 50._dp/3._dp*mono(71) - 19._dp/3._dp* &
      & mono(72) - mono(73) + mono(85) - mono(86))) + inv(5)*logeval(6)**2*(53._dp/6._dp*mono(2) - 11*mono(3) + 28* &
      & mono(4) - 27*mono(5) + 9*mono(6) + 59._dp/6._dp*mono(15) + 301._dp/12._dp*mono(16) - 17._dp/2._dp*mono(17) + &
      &  44*mono(18) - 183._dp/4._dp*mono(19) + 15*mono(20) + mono(28) + 233._dp/6._dp*mono(29) + 17._dp/2._dp* &
      & mono(30) + 173._dp/4._dp*mono(31) + 57._dp/4._dp*mono(32) - 75._dp/2._dp*mono(33) + 12*mono(34) + 3*mono(42) + &
      &  47*mono(43) - 71._dp/12._dp*mono(44) + 353._dp/4._dp*mono(45) - 63*mono(46) + 12*mono(47) + 3*mono(56) + &
      &  64._dp/3._dp*mono(57) + 91._dp/3._dp*mono(58) - 63._dp/4._dp*mono(59) + 9._dp/4._dp*mono(60) + mono(69) + &
      &  121._dp/12._dp*mono(70) - 5*mono(71) + 7._dp/4._dp*mono(72) + 1._dp/2._dp*mono(73) - 1._dp/2._dp*mono(85) + &
      &  1._dp/2._dp*mono(86)) + logeval(5)*(inv(5)*logeval(6)*(-14*mono(2) + 77._dp/3._dp*mono(3) - 347._dp/6._dp* &
      & mono(4) + 54*mono(5) - 18*mono(6) - 16*mono(15) - 191._dp/6._dp*mono(16) + 179._dp/6._dp*mono(17) - 286._dp/ &
      & 3._dp*mono(18) + 183._dp/2._dp*mono(19) - 30*mono(20) - 2*mono(28) - 63*mono(29) + 59._dp/3._dp*mono(30) - &
      &  431._dp/6._dp*mono(31) - 79._dp/2._dp*mono(32) + 75*mono(33) - 24*mono(34) - 6*mono(42) - 72*mono(43) + &
      &  97._dp/2._dp*mono(44) - 1037._dp/6._dp*mono(45) + 356._dp/3._dp*mono(46) - 24*mono(47) - 6*mono(56) - 28* &
      & mono(57) - 127._dp/3._dp*mono(58) + 167._dp/6._dp*mono(59) - 19._dp/3._dp*mono(60) - 2*mono(69) - 33._dp/ &
      & 2._dp*mono(70) + 41._dp/3._dp*mono(71) - 16._dp/3._dp*mono(72) - mono(73) + mono(85) - mono(86)) + inv(5)**2* &
      & logeval(5)*(11._dp/6._dp*mono(3) + 25._dp/6._dp*mono(16) + 73._dp/12._dp*mono(17) + 11._dp/4._dp*mono(18) - &
      &  3._dp/2._dp*mono(19) + 43._dp/12._dp*mono(29) + 173._dp/12._dp*mono(30) + 23._dp/2._dp*mono(31) - 31._dp/ &
      & 4._dp*mono(32) + 99._dp/4._dp*mono(33) - 45._dp/2._dp*mono(34) + 6*mono(35) + mono(42) + 77._dp/6._dp* &
      & mono(43) + 77._dp/4._dp*mono(44) - 44._dp/3._dp*mono(45) + 237._dp/4._dp*mono(46) - 48*mono(47) + 12* &
      & mono(48) + 3*mono(56) + 69._dp/4._dp*mono(57) - 91._dp/12._dp*mono(58) + 127._dp/3._dp*mono(59) - 125._dp/ &
      & 4._dp*mono(60) + 35._dp/4._dp*mono(61) + 3*mono(69) + 41._dp/6._dp*mono(70) + 89._dp/12._dp*mono(71) - 37._dp/ &
      & 4._dp*mono(72) + 5*mono(73) + 1._dp/2._dp*mono(74) + mono(83) + 10._dp/3._dp*mono(84) - 5*mono(85) + 2* &
      & mono(86) + mono(87) - 1._dp/2._dp*mono(99) + 1._dp/2._dp*mono(100)))))))) + Cf_col*(nn_h*tr_col*(logeval(3)*logeval(5)* &
      & (-8._dp/3._dp + 4._dp/3._dp*mono(1)) + g2eval(4)*inv(3)*logeval(5)*(-4._dp/3._dp + 4._dp/3._dp*mono(1) - &
      &  2._dp/3._dp*mono(2)) + inv(3)*(logeval(1)*logeval(5)*(-4._dp/3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp* &
      & mono(2)) + logeval(5)*(4._dp/3._dp*logeval(5) + logeval(6)*(-4._dp/3._dp - 4._dp/3._dp*mono(1) + 2._dp/3._dp* &
      & mono(2)))) + logeval(5)*(1._dp/3._dp*inv(5)**2*mono(1) + inv(5)**2*(10._dp/3._dp*mono(2) - 4._dp/3._dp* &
      & mono(3) + 16._dp/3._dp*mono(15) - 2*mono(16) + 4._dp/3._dp*mono(28) - 1._dp/3._dp*mono(29)))) + LL*(LL*(nn_f*tr_col* &
      & (-2._dp/3._dp + 1._dp/3._dp*mono(1)) + nn_h*tr_col*(-4._dp/3._dp + 2._dp/3._dp*mono(1))) + nn_h*tr_col*(-1._dp/3._dp* &
      & inv(5)**2*mono(1) + logeval(3)*(8._dp/3._dp - 4._dp/3._dp*mono(1)) + g2eval(4)*inv(3)*(4._dp/3._dp - 4._dp/ &
      & 3._dp*mono(1) + 2._dp/3._dp*mono(2)) + inv(3)*(logeval(5)*(-4._dp/3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp* &
      & mono(2)) + logeval(6)*(4._dp/3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2)) + logeval(1)*(4._dp/3._dp - &
      &  4._dp/3._dp*mono(1) + 2._dp/3._dp*mono(2))) + inv(5)**2*(-10._dp/3._dp*mono(2) + 4._dp/3._dp*mono(3) - &
      &  16._dp/3._dp*mono(15) + 2*mono(16) - 4._dp/3._dp*mono(28) + 1._dp/3._dp*mono(29))) + nn_f*tr_col*(-1._dp/3._dp* &
      & inv(5)**2*mono(1) + logeval(3)*(8._dp/3._dp - 4._dp/3._dp*mono(1)) + g2eval(4)*inv(3)*(4._dp/3._dp - 4._dp/ &
      & 3._dp*mono(1) + 2._dp/3._dp*mono(2)) + inv(3)*(-4._dp/3._dp*logeval(5) + logeval(6)*(4._dp/3._dp + 4._dp/ &
      & 3._dp*mono(1) - 2._dp/3._dp*mono(2)) + logeval(1)*(8._dp/3._dp - 8._dp/3._dp*mono(1) + 4._dp/3._dp*mono(2))) + &
      &  inv(5)**2*(-50._dp/9._dp*mono(2) + 34._dp/9._dp*mono(3) - 88._dp/9._dp*mono(15) + 62._dp/9._dp*mono(16) - &
      &  32._dp/9._dp*mono(28) + 25._dp/9._dp*mono(29)))) + nn_f*tr_col*(zeta2*(8._dp/3._dp - 4._dp/3._dp*mono(1)) + &
      &  g3eval(5)*inv(3)*(-4._dp/3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2)) + g3eval(6)*inv(3)*(-4._dp/ &
      & 3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2)) + g2eval(4)*inv(3)*(logeval(6)*(-8._dp/3._dp + 8._dp/3._dp* &
      & mono(1) - 4._dp/3._dp*mono(2)) + logeval(5)*(4._dp/3._dp - 4._dp/3._dp*mono(1) + 2._dp/3._dp*mono(2)) + &
      &  inv(3)*inv(4)*(29._dp/9._dp*mono(1) - 50._dp/9._dp*mono(2) + 34._dp/9._dp*mono(3) + 2*mono(14) + 29._dp/ &
      & 9._dp*mono(15) - 50._dp/9._dp*mono(16) + 34._dp/9._dp*mono(17))) + logeval(3)*(2._dp/3._dp*inv(5)**2*mono(1) + &
      &  logeval(3)*(-8._dp/3._dp + 4._dp/3._dp*mono(1)) + inv(5)**2*(100._dp/9._dp*mono(2) - 68._dp/9._dp*mono(3) + &
      &  176._dp/9._dp*mono(15) - 124._dp/9._dp*mono(16) + 64._dp/9._dp*mono(28) - 50._dp/9._dp*mono(29))) + inv(3)*(- &
      & 8._dp/3._dp*logeval(6)**2 + g3eval(16)*(-8._dp/3._dp + 8._dp/3._dp*mono(1) - 4._dp/3._dp*mono(2)) + &
      &  g3eval(12)*(-4._dp/3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2)) + g3eval(10)*(8._dp/3._dp - 8._dp/ &
      & 3._dp*mono(1) + 4._dp/3._dp*mono(2)) + g3eval(15)*(8._dp/3._dp - 8._dp/3._dp*mono(1) + 4._dp/3._dp*mono(2)) + &
      &  logeval(3)*(logeval(6)*(-4._dp/3._dp - 4*mono(1) + 2*mono(2)) + logeval(5)*(4._dp/3._dp + 4._dp/3._dp* &
      & mono(1) - 2._dp/3._dp*mono(2))) + logeval(5)*(-2._dp/3._dp*logeval(5) + logeval(6)*(4 - 4._dp/3._dp*mono(1) + &
      &  2._dp/3._dp*mono(2))) + logeval(1)*(logeval(3)*(-4 + 4*mono(1) - 2*mono(2)) + logeval(6)*(-8._dp/3._dp + &
      &  8._dp/3._dp*mono(1) - 4._dp/3._dp*mono(2)) + logeval(1)*(5._dp/3._dp - 5._dp/3._dp*mono(1) + 5._dp/6._dp* &
      & mono(2))) + inv(5)**2*(-43._dp/18._dp*mono(2) - 323._dp/27._dp*mono(3) + 244._dp/27._dp*mono(4) - 10._dp/ &
      & 3._dp*mono(15) - 550._dp/27._dp*mono(16) + 413._dp/27._dp*mono(17) - 2*mono(28) - 170._dp/27._dp*mono(29) + &
      &  281._dp/54._dp*mono(30)) + inv(3)*inv(4)*(inv(5)**2*logeval(5)*(-32._dp/9._dp*mono(3) - 76._dp/9._dp* &
      & mono(16) - 20._dp/9._dp*mono(17) - 2._dp/3._dp*mono(18) - 65._dp/9._dp*mono(29) - 40._dp/9._dp*mono(30) + &
      &  1._dp/3._dp*mono(31) - 2._dp/3._dp*mono(32) - 2*mono(42) - 29._dp/9._dp*mono(43) + 2*mono(44) - mono(45)) + &
      &  inv(5)**2*logeval(1)*(19._dp/3._dp*mono(3) - 32._dp/3._dp*mono(4) + 19._dp/3._dp*mono(5) + 12*mono(16) - &
      &  37._dp/3._dp*mono(17) + 2._dp/3._dp*mono(18) + 19._dp/3._dp*mono(19) + 3*mono(29) + 22._dp/3._dp*mono(30) - &
      &  43._dp/3._dp*mono(31) + 34._dp/3._dp*mono(32) - 2*mono(42) + 7*mono(43) - 20._dp/3._dp*mono(44) + 13._dp/ &
      & 3._dp*mono(45)) + inv(5)**2*logeval(6)*(35._dp/9._dp*mono(3) + 50._dp/9._dp*mono(4) - 34._dp/9._dp*mono(5) + &
      &  76._dp/9._dp*mono(16) + 37._dp/3._dp*mono(17) - 2._dp/3._dp*mono(18) - 34._dp/9._dp*mono(19) + 65._dp/9._dp* &
      & mono(29) + 8*mono(30) + 20._dp/3._dp*mono(31) - 56._dp/9._dp*mono(32) + 2*mono(42) + 29._dp/9._dp*mono(43) + &
      &  14._dp/9._dp*mono(44) - 16._dp/9._dp*mono(45))))) + Cf_col*(logeval(1)*logeval(2)*(8 - 4*mono(1)) + logeval(3)** &
      & 3*(-8 + 4*mono(1)) + g3eval(4)*(-8 + 4*mono(1) + inv(3)*logeval(1)*(8 - 8*mono(1) + 4*mono(2))) + LL* &
      & (g3eval(6)*(-4 + 2*mono(1)) + g3eval(5)*(-6 + 3*mono(1)) + zeta2*(-10 + 5*mono(1)) + LL*(-3 + 1._dp/2._dp* &
      & mono(1) + logeval(3)*(-4 + 2*mono(1)) + inv(3)*logeval(1)*(-2 + 3*mono(1) - 3._dp/2._dp*mono(2))) + &
      &  logeval(3)*(logeval(3)*(12 - 6*mono(1)) - inv(5)**2*mono(1) + inv(5)**2*(-8*mono(2) + 7*mono(3) - 12* &
      & mono(15) + 12*mono(16) - 2*mono(28) + 4*mono(29))) + inv(4)*(1._dp/4._dp*inv(5)**2*mono(1) + inv(5)**2*(- &
      & 33._dp/2._dp*mono(2) + 11*mono(3) - 107._dp/4._dp*mono(15) + 3*mono(16) + 9*mono(17) - 11*mono(28) - 73._dp/ &
      & 4._dp*mono(29) + 31._dp/2._dp*mono(30) - 11*mono(42) + 27._dp/4._dp*mono(43))) + inv(3)*(logeval(5)*(2* &
      & logeval(5) + logeval(6)*(-4 + 6*mono(1) - 3*mono(2))) + g3eval(10)*(-4 + 6*mono(1) - 3*mono(2)) + g3eval(15)* &
      & (-4 + 4*mono(1) - 2*mono(2)) + g3eval(12)*(4 - 4*mono(1) + 2*mono(2)) + g3eval(16)*(4 - 4*mono(1) + 2* &
      & mono(2)) + g3eval(18)*(4 - 4*mono(1) + 2*mono(2)) + logeval(6)**2*(2 - 3*mono(1) + 3._dp/2._dp*mono(2)) + &
      &  logeval(3)*(logeval(6)*(4 + 12*mono(1) - 6*mono(2)) + logeval(5)*(-4 - 4*mono(1) + 2*mono(2))) + logeval(1)* &
      & (logeval(1)*(-2 + 4*mono(1) - 2*mono(2)) + logeval(6)*(4 - 6*mono(1) + 3*mono(2)) + logeval(3)*(16 - 16* &
      & mono(1) + 8*mono(2))) + inv(4)**2*(inv(5)**2*logeval(5)*(-2*mono(2) - 6*mono(15) - 8*mono(16) + 9*mono(17) - &
      &  5*mono(18) - 3*mono(28) - 18*mono(29) + 7*mono(30) - mono(31) - 3*mono(32) - 6*mono(42) - 11*mono(43) + 7* &
      & mono(44) - 4*mono(45) - 3*mono(56) - mono(57)) + inv(5)**2*logeval(1)*(3*mono(2) + 8*mono(3) - 6*mono(4) + 4* &
      & mono(15) + 18*mono(16) + 13*mono(17) - 17*mono(18) + 2*mono(28) + 10*mono(29) + 38*mono(30) - 17*mono(31) - 9* &
      & mono(32) + 4*mono(42) + 15*mono(43) + 11*mono(44) - 16*mono(45) + 2*mono(56) + 7*mono(57) - 6*mono(58)) + &
      &  inv(5)**2*logeval(6)*(2*mono(2) + 6*mono(3) - mono(4) + 6*mono(15) + 20*mono(16) + mono(17) + 3*mono(18) + 3* &
      & mono(28) + 24*mono(29) + 16*mono(30) + 3*mono(31) + 2*mono(32) + 6*mono(42) + 23*mono(43) + 3*mono(44) + 2* &
      & mono(45) + 3*mono(56) + 7*mono(57) - mono(58)))) + g2eval(4)*inv(3)*(logeval(5)*(-4 + 4*mono(1) - 2*mono(2)) + &
      &  logeval(6)*(4 - 4*mono(1) + 2*mono(2)) + inv(4)**2*inv(5)**2*(2*mono(2) - 2*mono(3) - mono(4) + 6*mono(15) + &
      &  4*mono(16) - 15*mono(17) + 3*mono(18) + 3*mono(28) + 16*mono(29) - 16*mono(30) - 5*mono(31) + 2*mono(32) + 6* &
      & mono(42) + 7*mono(43) - 13*mono(44) + 2*mono(45) + 3*mono(56) - mono(57) - mono(58)))) + inv(4)**2*(inv(4)* &
      & logeval(3)**2*(inv(5)**2*mono(1) + inv(5)**2*(17*mono(2) - 21._dp/2._dp*mono(3) + 3*mono(4) - 3*mono(5) + 34* &
      & mono(15) + 12*mono(16) + 79._dp/2._dp*mono(17) - 69*mono(18) + 15*mono(19) + 12*mono(28) + 99._dp/2._dp* &
      & mono(29) + 138*mono(30) - 369._dp/2._dp*mono(31) + 36*mono(32) + 17*mono(42) + 323._dp/2._dp*mono(43) - 157* &
      & mono(44) + 35._dp/2._dp*mono(45) + 50*mono(56) - 49._dp/2._dp*mono(57) - 12*mono(58) + 9*mono(69) - 15._dp/ &
      & 2._dp*mono(70))) + inv(5)**3*logeval(3)*(-1._dp/2._dp*mono(2) + 27._dp/2._dp*mono(3) - 31*mono(4) + 6* &
      & mono(5) + 5*mono(15) + 39*mono(16) - 106*mono(17) + 65._dp/2._dp*mono(18) - 12*mono(19) + 4*mono(28) + &
      &  123._dp/2._dp*mono(29) - 271._dp/2._dp*mono(30) + 68*mono(31) - 44*mono(32) + 59._dp/2._dp*mono(42) - 79._dp/ &
      & 2._dp*mono(43) + 127._dp/2._dp*mono(44) - 63*mono(45) + 1._dp/2._dp*mono(46) + 10*mono(56) + 103._dp/2._dp* &
      & mono(57) - 49*mono(58) + 3._dp/2._dp*mono(59) + 41._dp/2._dp*mono(69) - 29._dp/2._dp*mono(70) + 1._dp/2._dp* &
      & mono(71))) + g3eval(6)*inv(3)*(inv(4)*(logeval(3)*(2 + 2*mono(1) - 4*mono(2) + 2*mono(14) - mono(15)) + &
      &  inv(4)**3*(logeval(6)*(-6 + 8*mono(1) - mono(2) - 28*mono(14) + 47*mono(15) - 28*mono(16) + 12*mono(17) - 14* &
      & mono(28) - 71*mono(29) + 184*mono(30) - 120*mono(31) + 24*mono(32) - 56*mono(42) + 105*mono(43) - 48* &
      & mono(44) - 4*mono(56) + 11*mono(57) - 7*mono(58)) + logeval(1)*(4 + 2*mono(1) - 10*mono(2) + 16*mono(14) + 11* &
      & mono(15) - 76*mono(16) + 60*mono(17) - 24*mono(18) + 28*mono(28) - 35*mono(29) - 8*mono(30) + 12*mono(31) - &
      &  12*mono(32) + 8*mono(42) - 3*mono(43) - 12*mono(44) + 4*mono(56) - 7*mono(57) + 2*mono(58)) + logeval(5)*(6 - &
      &  4*mono(1) - mono(2) + 28*mono(14) - 31*mono(15) + 20*mono(16) - 12*mono(17) + 14*mono(28) + 95*mono(29) - &
      &  196*mono(30) + 120*mono(31) - 24*mono(32) + 56*mono(42) - 89*mono(43) + 40*mono(44) + 4*mono(56) - 7* &
      & mono(57) + 5*mono(58)))) + inv(3)*inv(4)**3*inv(5)**2*(-2*mono(3) - 64*mono(4) + 119*mono(5) - 114*mono(6) + &
      &  42*mono(7) + 8*mono(16) - 139*mono(17) + 132*mono(18) - 199*mono(19) + 120*mono(20) - 6*mono(21) + 10* &
      & mono(29) - 63*mono(30) - 77*mono(31) - 247*mono(32) + 285*mono(33) - 54*mono(34) + 4*mono(42) - 71*mono(44) - &
      &  319*mono(45) + 343*mono(46) - 81*mono(47) + 8*mono(56) - 17*mono(57) - 136*mono(58) + 124*mono(59) - 30* &
      & mono(60) + 4*mono(69) - 19*mono(70) + 8*mono(71) - mono(72))) + g3eval(5)*(g2eval(4)*inv(3)*inv(4)**4*(-4 + &
      &  12*mono(1) - 12*mono(2) - 16*mono(14) + 30*mono(15) + 8*mono(16) - 60*mono(17) + 24*mono(18) - 28*mono(28) + &
      &  74*mono(29) - 64*mono(30) - 12*mono(31) + 12*mono(32) - 8*mono(42) + 14*mono(43) - 16*mono(44) - 4*mono(56) + &
      &  6*mono(57) - 4*mono(58)) + inv(3)*(logeval(3)*(4 + 4*mono(1) - 2*mono(2)) + inv(4)**4*(logeval(6)*(12* &
      & mono(1) - 6*mono(2) + 36*mono(15) + 24*mono(16) - 60*mono(17) + 24*mono(18) - 4*mono(28) + 92*mono(29) - 52* &
      & mono(30) - 12*mono(31) + 12*mono(32) + 8*mono(42) + 32*mono(43) - 16*mono(44) + 12*mono(57) - 6*mono(58)) + &
      &  logeval(5)*(-8 + 4*mono(1) - 2*mono(2) - 36*mono(14) + 52*mono(15) - 124*mono(16) + 132*mono(17) - 48* &
      & mono(18) - 18*mono(28) - 144*mono(29) + 222*mono(30) - 96*mono(31) - 80*mono(42) + 112*mono(43) - 56* &
      & mono(44) - 6*mono(56) + 4*mono(57) - 4*mono(58)) + logeval(1)*(-2*mono(1) + mono(2) + 4*mono(15) - 44* &
      & mono(16) + 60*mono(17) - 24*mono(18) + 4*mono(28) - 32*mono(29) + 22*mono(30) + 12*mono(31) - 12*mono(32) - 8* &
      & mono(42) + 8*mono(43) - 4*mono(44) - 2*mono(57) + mono(58)) + inv(5)**2*(-10*mono(2) + 32*mono(3) - 102* &
      & mono(4) + 114*mono(5) - 42*mono(6) - 22*mono(15) + 46*mono(16) - 254*mono(17) + 272*mono(18) - 54*mono(19) - &
      &  36*mono(20) - 11*mono(28) - 6*mono(29) - 293*mono(30) + 296*mono(31) + 2*mono(32) - 114*mono(33) + 6* &
      & mono(34) - 14*mono(42) - 222*mono(43) + 152*mono(44) + 123*mono(45) - 244*mono(46) + 45*mono(47) - 66* &
      & mono(56) - 46*mono(57) + 223*mono(58) - 314*mono(59) + 83*mono(60) - 40*mono(69) + 113*mono(70) - 176* &
      & mono(71) + 55*mono(72) + 14*mono(83) - 34*mono(84) + 12*mono(85))))) + zeta2*(g2eval(4)*inv(3)*inv(4)**4*(18 - &
      &  38*mono(1) + 34*mono(2) + 68*mono(14) - 101*mono(15) + 132*mono(17) - 48*mono(18) + 138*mono(28) - 351* &
      & mono(29) + 378*mono(30) - 96*mono(31) + 24*mono(42) - 11*mono(43) + 28*mono(44) + 20*mono(56) - 23*mono(57) + &
      &  12*mono(58)) + inv(3)*(inv(4)**4*(logeval(5)*(-8 - 32*mono(14) + 24*mono(15) - 96*mono(16) + 120*mono(17) - &
      &  48*mono(18) - 40*mono(28) - 40*mono(29) + 32*mono(30) + 24*mono(31) - 24*mono(32) - 48*mono(42) + 32* &
      & mono(43) - 16*mono(44) - 8*mono(56)) + logeval(3)*(-2 + 22*mono(1) - 14*mono(2) - 8*mono(14) + 73*mono(15) - &
      &  4*mono(16) - 60*mono(17) + 24*mono(18) - 16*mono(28) + 143*mono(29) - 88*mono(30) - 12*mono(31) + 12* &
      & mono(32) + 63*mono(43) - 36*mono(44) - 2*mono(56) + 19*mono(57) - 10*mono(58)) + logeval(6)*(12 + 4*mono(1) - &
      &  2*mono(2) + 44*mono(14) + 40*mono(15) - 76*mono(16) + 72*mono(17) - 24*mono(18) + 98*mono(28) - 124* &
      & mono(29) + 206*mono(30) - 108*mono(31) + 12*mono(32) + 8*mono(42) + 96*mono(43) - 48*mono(44) + 14*mono(56) + &
      &  4*mono(57) - 4*mono(58)) + logeval(1)*(12 - 16*mono(1) + 8*mono(2) + 52*mono(14) - 88*mono(15) + 100* &
      & mono(16) - 72*mono(17) + 24*mono(18) + 46*mono(28) + 52*mono(29) - 170*mono(30) + 108*mono(31) - 12*mono(32) + &
      &  88*mono(42) - 144*mono(43) + 72*mono(44) + 10*mono(56) - 16*mono(57) + 10*mono(58))) + inv(3)*inv(4)**4* &
      & inv(5)**2*(10*mono(3) - 114*mono(4) + 237*mono(5) - 216*mono(6) + 72*mono(7) + 36*mono(16) - 209*mono(17) + &
      &  176*mono(18) + 46*mono(19) - 228*mono(20) + 120*mono(21) + 24*mono(29) - 37*mono(30) - 239*mono(31) + 251* &
      & mono(32) - 255*mono(33) + 102*mono(34) + 24*mono(35) + 4*mono(42) + 34*mono(43) - 58*mono(44) - 308*mono(45) + &
      &  89*mono(46) + 86*mono(47) + 3*mono(48) + 12*mono(56) + 42*mono(57) - 179*mono(58) - 188*mono(59) + 263* &
      & mono(60) - 45*mono(61) + 12*mono(69) + 2*mono(70) - 163*mono(71) + 133*mono(72) - 15*mono(73) + 4*mono(83) - &
      &  21*mono(84) + 10*mono(85) + 3*mono(86)))) + g2eval(4)*inv(3)*(inv(4)*(logeval(6)**2*(-3 + 5*mono(1) - 4* &
      & mono(2) - 3*mono(14) + 7._dp/2._dp*mono(15) - 2*mono(16)) + logeval(5)*logeval(6)*(2 - 6*mono(1) + 6*mono(2) + &
      &  2*mono(14) - 3*mono(15) + 2*mono(16)) + inv(4)**3*logeval(5)**2*(3 - 5*mono(1) + 4*mono(2) + 12*mono(14) - &
      &  25._dp/2._dp*mono(15) - 10*mono(16) + 30*mono(17) - 12*mono(18) + 20*mono(28) - 71._dp/2._dp*mono(29) + 26* &
      & mono(30) + 6*mono(31) - 6*mono(32) + 8*mono(42) - 15._dp/2._dp*mono(43) + 6*mono(44) + 3*mono(56) - 7._dp/ &
      & 2._dp*mono(57) + 2*mono(58))) + inv(3)*inv(4)**3*(inv(5)*(23._dp/4._dp*mono(2) - 1._dp/2._dp*mono(3) + 10* &
      & mono(4) - 6*mono(5) + 21._dp/4._dp*mono(15) - 65._dp/4._dp*mono(16) + 156*mono(17) - 181*mono(18) + 66* &
      & mono(19) + 1._dp/2._dp*mono(28) - 15._dp/4._dp*mono(29) + 609._dp/4._dp*mono(30) - 204*mono(31) + 91* &
      & mono(32) + mono(42) + 191._dp/4._dp*mono(43) - 377._dp/4._dp*mono(44) + 75*mono(45) - 9*mono(46) + 1._dp/ &
      & 2._dp*mono(56) - 73._dp/4._dp*mono(57) + 30*mono(58) - 11._dp/2._dp*mono(59) + 3._dp/2._dp*mono(71)) + inv(4)* &
      & (inv(5)**2*logeval(5)*(mono(3) - 38*mono(4) + 103*mono(5) - 114*mono(6) + 42*mono(7) + 12*mono(16) - 90* &
      & mono(17) + 163*mono(18) - 155*mono(19) + 6*mono(20) + 36*mono(21) + 18*mono(29) - 36*mono(30) - 22*mono(31) - &
      &  21*mono(32) - 49*mono(33) + 66*mono(34) - 6*mono(35) + 8*mono(42) + 34*mono(43) - 91*mono(44) - 73*mono(45) + &
      &  48*mono(46) + 79*mono(47) - 45*mono(48) + 24*mono(56) - 121*mono(58) + 51*mono(59) + 121*mono(60) - 85* &
      & mono(61) + 24*mono(69) - 40*mono(70) - 10*mono(71) + 89*mono(72) - 59*mono(73) + 8*mono(83) - 15*mono(84) + &
      &  23*mono(85) - 14*mono(86)) + inv(5)**2*logeval(6)*(-3*mono(3) + 40*mono(4) - 102*mono(5) + 114*mono(6) - 42* &
      & mono(7) - 18*mono(16) + 82*mono(17) - 144*mono(18) + 154*mono(19) - 6*mono(20) - 36*mono(21) - 21*mono(29) + &
      &  8*mono(30) + 28*mono(31) + 58*mono(32) + 42*mono(33) - 66*mono(34) + 6*mono(35) - 8*mono(42) - 46*mono(43) + &
      &  46*mono(44) + 114*mono(45) - 25*mono(46) - 86*mono(47) + 45*mono(48) - 24*mono(56) - 18*mono(57) + 92* &
      & mono(58) - 8*mono(59) - 120*mono(60) + 83*mono(61) - 24*mono(69) + 28*mono(70) + 5*mono(71) - 74*mono(72) + &
      &  57*mono(73) - 8*mono(83) + 12*mono(84) - 22*mono(85) + 15*mono(86))))) + inv(3)*(g4eval(12)*(-16 + 16* &
      & mono(1) - 8*mono(2)) + logeval(5)**2*(2*logeval(5) + logeval(6)*(-2 - 2*mono(1) + mono(2))) + g3eval(12)* &
      & (logeval(6)*(-16 + 16*mono(1) - 8*mono(2)) + logeval(5)*(12 - 12*mono(1) + 6*mono(2))) + g4eval(30)*inv(4)* &
      & (12 - 4*mono(1) - 4*mono(2) + 12*mono(14) - 10*mono(15) + 4*mono(16)) + g3eval(18)*inv(4)**4*(logeval(6)*(-4 + &
      &  12*mono(1) - 12*mono(2) - 20*mono(14) + 66*mono(15) - 108*mono(16) + 72*mono(17) - 24*mono(18) + 2*mono(28) - &
      &  94*mono(29) + 170*mono(30) - 108*mono(31) + 12*mono(32) - 56*mono(42) + 110*mono(43) - 64*mono(44) - 2* &
      & mono(56) + 6*mono(57) - 6*mono(58)) + logeval(5)*(-8*mono(1) + 10*mono(2) + 4*mono(14) - 50*mono(15) + 100* &
      & mono(16) - 72*mono(17) + 24*mono(18) - 26*mono(28) + 118*mono(29) - 182*mono(30) + 108*mono(31) - 12* &
      & mono(32) + 40*mono(42) - 94*mono(43) + 56*mono(44) - 2*mono(56) - 2*mono(57) + 4*mono(58))) + g3eval(10)* &
      & inv(4)**4*(logeval(5)*(-8 + 10*mono(1) - 5*mono(2) - 36*mono(14) + 64*mono(15) - 88*mono(16) + 72*mono(17) - &
      &  24*mono(18) - 22*mono(28) - 88*mono(29) + 188*mono(30) - 108*mono(31) + 12*mono(32) - 72*mono(42) + 120* &
      & mono(43) - 60*mono(44) - 6*mono(56) + 10*mono(57) - 7*mono(58)) + logeval(6)*(12 - 16*mono(1) + 8*mono(2) + &
      &  52*mono(14) - 88*mono(15) + 100*mono(16) - 72*mono(17) + 24*mono(18) + 46*mono(28) + 52*mono(29) - 170* &
      & mono(30) + 108*mono(31) - 12*mono(32) + 88*mono(42) - 144*mono(43) + 72*mono(44) + 10*mono(56) - 16*mono(57) + &
      &  10*mono(58))) + inv(4)*(g4eval(41)*(2 + 2*mono(1) - 4*mono(2) + 2*mono(14) - mono(15)) + logeval(1)* &
      & logeval(3)**2*(-19 + 21*mono(1) - 12*mono(2) - 19*mono(14) + 39._dp/2._dp*mono(15) - 10*mono(16)) + &
      &  g4eval(28)*(-14 + 10*mono(1) - 2*mono(2) - 14*mono(14) + 13*mono(15) - 6*mono(16)) + g4eval(38)*(-6 + 10* &
      & mono(1) - 8*mono(2) - 6*mono(14) + 7*mono(15) - 4*mono(16)) + g4eval(31)*(-12 + 4*mono(1) + 4*mono(2) - 12* &
      & mono(14) + 10*mono(15) - 4*mono(16)) + logeval(3)**2*(logeval(5)*(7 + 7*mono(1) - 5*mono(2) + 7*mono(14) + &
      &  11._dp/2._dp*mono(15) - 3*mono(16)) + logeval(6)*(-7 - 19*mono(1) + 11*mono(2) - 7*mono(14) - 35._dp/2._dp* &
      & mono(15) + 9*mono(16))) + inv(4)*(inv(5)**2*(-39._dp/8._dp*mono(2) + 33._dp/4._dp*mono(3) - 171._dp/4._dp* &
      & mono(4) + 36*mono(5) - 19._dp/2._dp*mono(15) + 19._dp/4._dp*mono(16) - 347._dp/4._dp*mono(17) + 133._dp/2._dp* &
      & mono(18) - 9._dp/2._dp*mono(28) - 25._dp/2._dp*mono(29) - 223._dp/4._dp*mono(30) + 115._dp/4._dp*mono(31) - &
      &  43._dp/4._dp*mono(32) - 9*mono(42) - 31._dp/2._dp*mono(43) - 13._dp/4._dp*mono(44) - 81._dp/4._dp*mono(45) - &
      &  9._dp/2._dp*mono(56) - 1._dp/2._dp*mono(57) - 79._dp/8._dp*mono(58)) + inv(4)**2*(mono(2)*((24*g4eval(21) - &
      &  24*g4eval(29))*mono(2)*mono(14) + mono(14)*((-4*g4eval(21) + 4*g4eval(29))*mono(14) + g4eval(29)*(-24 - 12* &
      & mono(15) - 12*mono(16) - 8*mono(28)) + g4eval(21)*(24 + 12*mono(15) + 12*mono(16) + 8*mono(28)))) + mono(1)* &
      & (8*g4eval(48) + (24*g4eval(21) - 24*g4eval(29))*mono(1)*mono(14) + (-60*g4eval(21) + 60*g4eval(29))*mono(2)* &
      & mono(14) + mono(14)*(2*g3eval(19) - g3eval(20) + (8*g4eval(21) - 8*g4eval(29))*mono(14) + g4eval(21)*(-12 - &
      &  24*mono(15) - 24*mono(16) - 16*mono(28)) + g4eval(29)*(12 + 24*mono(15) + 24*mono(16) + 16*mono(28)))) + &
      &  mono(14)*((10*g3eval(19) - 5*g3eval(20) - 4*g4eval(21) + 4*g4eval(29))*mono(14) + g4eval(29)*(-12*mono(15) - &
      &  12*mono(16) - 8*mono(28)) + g4eval(21)*(12*mono(15) + 12*mono(16) + 8*mono(28)) + g3eval(20)*(-2 - 12* &
      & mono(15) + 8*mono(16) - 6*mono(28) - 26*mono(29) + 32*mono(30) - 9*mono(31) - 12*mono(42) + 12*mono(43) - 3* &
      & mono(44)) + g3eval(19)*(4 + 24*mono(15) - 16*mono(16) + 12*mono(28) + 52*mono(29) - 64*mono(30) + 18* &
      & mono(31) + 24*mono(42) - 24*mono(43) + 6*mono(44))) + g2eval(2)*logeval(6)*(3 + 8*mono(14) - 25*mono(15) + 50* &
      & mono(16) - 24*mono(17) - 12*mono(28) + 42*mono(29) - 51*mono(30) + 54*mono(31) - 24*mono(32) - 8*mono(42) + &
      &  16*mono(43) - 2*mono(44) - 3*mono(45)) + g3eval(13)*(-3 - 8*mono(14) + 25*mono(15) - 50*mono(16) + 24* &
      & mono(17) + 12*mono(28) - 42*mono(29) + 51*mono(30) - 54*mono(31) + 24*mono(32) + 8*mono(42) - 16*mono(43) + 2* &
      & mono(44) + 3*mono(45)) + g4eval(48)*(-10*mono(2) + 4*mono(14) - 10*mono(15) + 84*mono(16) - 132*mono(17) + 48* &
      & mono(18) - 30*mono(28) + 198*mono(29) - 270*mono(30) + 96*mono(31) + 48*mono(42) - 82*mono(43) + 32*mono(44) - &
      &  2*mono(56) + 2*mono(57)) + g4eval(24)*(-12 + 16*mono(1) - 8*mono(2) - 52*mono(14) + 88*mono(15) - 100* &
      & mono(16) + 72*mono(17) - 24*mono(18) - 46*mono(28) - 52*mono(29) + 170*mono(30) - 108*mono(31) + 12*mono(32) - &
      &  88*mono(42) + 144*mono(43) - 72*mono(44) - 10*mono(56) + 16*mono(57) - 10*mono(58)) + g4eval(47)*(-4 + 12* &
      & mono(1) - 12*mono(2) - 20*mono(14) + 66*mono(15) - 108*mono(16) + 72*mono(17) - 24*mono(18) + 2*mono(28) - 94* &
      & mono(29) + 170*mono(30) - 108*mono(31) + 12*mono(32) - 56*mono(42) + 110*mono(43) - 64*mono(44) - 2*mono(56) + &
      &  6*mono(57) - 6*mono(58)) + g4eval(42)*(-8 + 8*mono(1) - 4*mono(2) - 36*mono(14) + 56*mono(15) - 84*mono(16) + &
      &  72*mono(17) - 24*mono(18) - 22*mono(28) - 100*mono(29) + 194*mono(30) - 108*mono(31) + 12*mono(32) - 72* &
      & mono(42) + 112*mono(43) - 56*mono(44) - 6*mono(56) + 8*mono(57) - 6*mono(58)) + g4eval(14)*(-8 + 9*mono(2) - &
      &  36*mono(14) + 21*mono(15) + 4*mono(16) + 12*mono(17) - 26*mono(28) - 101*mono(29) + 220*mono(30) - 120* &
      & mono(31) + 24*mono(32) - 64*mono(42) + 91*mono(43) - 32*mono(44) - 6*mono(56) + 9*mono(57) - 5*mono(58)) + &
      &  g4eval(19)*(-8 + 4*mono(1) + 7*mono(2) - 28*mono(14) + mono(15) + 84*mono(16) - 72*mono(17) + 24*mono(18) - &
      &  74*mono(28) + 199*mono(29) - 212*mono(30) + 108*mono(31) - 12*mono(32) + 8*mono(42) - 37*mono(43) + 32* &
      & mono(44) - 10*mono(56) + 13*mono(57) - 3*mono(58)) + g4eval(40)*(2 - 6*mono(1) + 6*mono(2) + 39*mono(15) - &
      &  164*mono(16) + 204*mono(17) - 72*mono(18) + 68*mono(28) - 343*mono(29) + 476*mono(30) - 204*mono(31) + 12* &
      & mono(32) - 80*mono(42) + 161*mono(43) - 76*mono(44) + 6*mono(56) - 3*mono(57) - 2*mono(58)) + g4eval(32)*(-4 + &
      &  4*mono(1) - 2*mono(2) - 16*mono(14) + 28*mono(15) - 56*mono(16) + 60*mono(17) - 24*mono(18) - 20*mono(28) + &
      &  4*mono(29) + 4*mono(30) + 12*mono(31) - 12*mono(32) - 24*mono(42) + 32*mono(43) - 16*mono(44) - 4*mono(56) + &
      &  4*mono(57) - 2*mono(58)) + g4eval(16)*(-8 + 12*mono(1) - 6*mono(2) - 24*mono(14) + 112*mono(16) - 144* &
      & mono(17) + 48*mono(18) - 100*mono(28) + 368*mono(29) - 472*mono(30) + 216*mono(31) - 24*mono(32) + 48* &
      & mono(42) - 112*mono(43) + 56*mono(44) - 12*mono(56) + 12*mono(57) - 2*mono(58)) + g4eval(26)*(8 - 8*mono(1) + &
      &  4*mono(2) + 28*mono(14) - 8*mono(15) - 52*mono(16) + 72*mono(17) - 24*mono(18) + 74*mono(28) - 196*mono(29) + &
      &  242*mono(30) - 108*mono(31) + 12*mono(32) - 8*mono(42) + 48*mono(43) - 24*mono(44) + 10*mono(56) - 8* &
      & mono(57) + 2*mono(58)) + g4eval(20)*(8 - 10*mono(1) + 5*mono(2) + 28*mono(14) - 16*mono(15) - 48*mono(16) + &
      &  72*mono(17) - 24*mono(18) + 74*mono(28) - 208*mono(29) + 248*mono(30) - 108*mono(31) + 12*mono(32) - 8* &
      & mono(42) + 40*mono(43) - 20*mono(44) + 10*mono(56) - 10*mono(57) + 3*mono(58)) + g4eval(27)*(10 - 6*mono(1) + &
      &  40*mono(14) - 39*mono(15) + 52*mono(16) - 60*mono(17) + 24*mono(18) + 56*mono(28) - 25*mono(29) - 4* &
      & mono(30) - 12*mono(31) + 12*mono(32) + 48*mono(42) - 49*mono(43) + 20*mono(44) + 10*mono(56) - 9*mono(57) + 4* &
      & mono(58)) + zeta3*(4 - 22*mono(1) + 11*mono(2) + 4*mono(14) - 16*mono(15) - 160*mono(16) + 216*mono(17) - 72* &
      & mono(18) + 102*mono(28) - 576*mono(29) + 720*mono(30) - 324*mono(31) + 36*mono(32) - 104*mono(42) + 152* &
      & mono(43) - 76*mono(44) + 10*mono(56) - 22*mono(57) + 5*mono(58)) + g4eval(43)*(6 - 10*mono(1) + 8*mono(2) + &
      &  28*mono(14) - 61*mono(15) + 96*mono(16) - 72*mono(17) + 24*mono(18) + 10*mono(28) + 97*mono(29) - 182* &
      & mono(30) + 108*mono(31) - 12*mono(32) + 64*mono(42) - 111*mono(43) + 60*mono(44) + 4*mono(56) - 7*mono(57) + &
      &  6*mono(58)) + g4eval(46)*(4 - 12*mono(1) + 12*mono(2) + 20*mono(14) - 66*mono(15) + 108*mono(16) - 72* &
      & mono(17) + 24*mono(18) - 2*mono(28) + 94*mono(29) - 170*mono(30) + 108*mono(31) - 12*mono(32) + 56*mono(42) - &
      &  110*mono(43) + 64*mono(44) + 2*mono(56) - 6*mono(57) + 6*mono(58)) + g4eval(13)*(4 - 4*mono(1) + 2*mono(2) + &
      &  24*mono(14) - 88*mono(15) + 240*mono(16) - 264*mono(17) + 96*mono(18) - 36*mono(28) + 312*mono(29) - 456* &
      & mono(30) + 192*mono(31) + 112*mono(42) - 208*mono(43) + 104*mono(44) - 4*mono(57) + 6*mono(58)) + g4eval(9)* &
      & (8 - 10*mono(1) + 5*mono(2) + 36*mono(14) - 64*mono(15) + 88*mono(16) - 72*mono(17) + 24*mono(18) + 22* &
      & mono(28) + 88*mono(29) - 188*mono(30) + 108*mono(31) - 12*mono(32) + 72*mono(42) - 120*mono(43) + 60* &
      & mono(44) + 6*mono(56) - 10*mono(57) + 7*mono(58)) + g4eval(25)*(12 - 16*mono(1) + 8*mono(2) + 52*mono(14) - &
      &  88*mono(15) + 100*mono(16) - 72*mono(17) + 24*mono(18) + 46*mono(28) + 52*mono(29) - 170*mono(30) + 108* &
      & mono(31) - 12*mono(32) + 88*mono(42) - 144*mono(43) + 72*mono(44) + 10*mono(56) - 16*mono(57) + 10*mono(58)) + &
      &  g4eval(39)*(12 - 20*mono(1) + 16*mono(2) + 52*mono(14) - 98*mono(15) + 124*mono(16) - 72*mono(17) + 24* &
      & mono(18) + 46*mono(28) + 46*mono(29) - 146*mono(30) + 108*mono(31) - 12*mono(32) + 88*mono(42) - 142* &
      & mono(43) + 80*mono(44) + 10*mono(56) - 14*mono(57) + 10*mono(58)) + logeval(5)*(mono(2)*((24*g3eval(8) - 24* &
      & g3eval(11))*mono(2)*mono(14) + mono(14)*((-4*g3eval(8) + 4*g3eval(11))*mono(14) + g3eval(11)*(-24 - 12* &
      & mono(15) - 12*mono(16) - 8*mono(28)) + g3eval(8)*(24 + 12*mono(15) + 12*mono(16) + 8*mono(28)))) + mono(1)* &
      & ((24*g3eval(8) - 24*g3eval(11))*mono(1)*mono(14) + (-60*g3eval(8) + 60*g3eval(11))*mono(2)*mono(14) + &
      &  mono(14)*(g2eval(5) + (8*g3eval(8) - 8*g3eval(11))*mono(14) + g3eval(8)*(-12 - 24*mono(15) - 24*mono(16) - &
      &  16*mono(28)) + g3eval(11)*(12 + 24*mono(15) + 24*mono(16) + 16*mono(28)))) + mono(14)*((5*g2eval(5) - 4* &
      & g3eval(8) + 4*g3eval(11))*mono(14) + g3eval(11)*(-12*mono(15) - 12*mono(16) - 8*mono(28)) + g3eval(8)*(12* &
      & mono(15) + 12*mono(16) + 8*mono(28)) + g2eval(5)*(2 + 12*mono(15) - 8*mono(16) + 6*mono(28) + 26*mono(29) - &
      &  32*mono(30) + 9*mono(31) + 12*mono(42) - 12*mono(43) + 3*mono(44))) + g2eval(2)*(-3 - 8*mono(14) + 25* &
      & mono(15) - 50*mono(16) + 24*mono(17) + 12*mono(28) - 42*mono(29) + 51*mono(30) - 54*mono(31) + 24*mono(32) + &
      &  8*mono(42) - 16*mono(43) + 2*mono(44) + 3*mono(45)) + logeval(6)**2*(4 - 7*mono(1) + 7._dp/2._dp*mono(2) + &
      &  16*mono(14) - 22*mono(15) - 10*mono(16) + 30*mono(17) - 12*mono(18) + 26*mono(28) - 52*mono(29) + 29* &
      & mono(30) + 6*mono(31) - 6*mono(32) + 12*mono(42) - 20*mono(43) + 10*mono(44) + 4*mono(56) - 7*mono(57) + &
      &  7._dp/2._dp*mono(58))) + logeval(6)*(mono(2)*((-24*g3eval(8) + 24*g3eval(11))*mono(2)*mono(14) + mono(14)* &
      & ((4*g3eval(8) - 4*g3eval(11))*mono(14) + g3eval(8)*(-24 - 12*mono(15) - 12*mono(16) - 8*mono(28)) + &
      &  g3eval(11)*(24 + 12*mono(15) + 12*mono(16) + 8*mono(28)))) + mono(1)*((-24*g3eval(8) + 24*g3eval(11))* &
      & mono(1)*mono(14) + (60*g3eval(8) - 60*g3eval(11))*mono(2)*mono(14) + mono(14)*(-g2eval(5) + (-8*g3eval(8) + 8* &
      & g3eval(11))*mono(14) + g3eval(11)*(-12 - 24*mono(15) - 24*mono(16) - 16*mono(28)) + g3eval(8)*(12 + 24* &
      & mono(15) + 24*mono(16) + 16*mono(28)))) + mono(14)*((-5*g2eval(5) + 4*g3eval(8) - 4*g3eval(11))*mono(14) + &
      &  g3eval(8)*(-12*mono(15) - 12*mono(16) - 8*mono(28)) + g3eval(11)*(12*mono(15) + 12*mono(16) + 8*mono(28)) + &
      &  g2eval(5)*(-2 - 12*mono(15) + 8*mono(16) - 6*mono(28) - 26*mono(29) + 32*mono(30) - 9*mono(31) - 12* &
      & mono(42) + 12*mono(43) - 3*mono(44))) + logeval(6)**2*(-2 + 10._dp/3._dp*mono(1) - 5._dp/3._dp*mono(2) - 8* &
      & mono(14) + 34._dp/3._dp*mono(15) + 4._dp/3._dp*mono(16) - 10*mono(17) + 4*mono(18) - 38._dp/3._dp*mono(28) + &
      &  70._dp/3._dp*mono(29) - 38._dp/3._dp*mono(30) - 2*mono(31) + 2*mono(32) - 20._dp/3._dp*mono(42) + 32._dp/ &
      & 3._dp*mono(43) - 16._dp/3._dp*mono(44) - 2*mono(56) + 10._dp/3._dp*mono(57) - 5._dp/3._dp*mono(58))) + &
      &  logeval(3)*(logeval(6)**2*(-13 - mono(1) - mono(2) - 52*mono(14) - 23._dp/2._dp*mono(15) + 22*mono(16) - 30* &
      & mono(17) + 12*mono(18) - 80*mono(28) - 1._dp/2._dp*mono(29) - 8*mono(30) - 6*mono(31) + 6*mono(32) - 48* &
      & mono(42) - 33._dp/2._dp*mono(43) + 6*mono(44) - 13*mono(56) - 5._dp/2._dp*mono(57) + mono(58)) + logeval(5)* &
      & (logeval(5)*(-11 + 5*mono(1) - 4*mono(2) - 44*mono(14) + 25._dp/2._dp*mono(15) + 10*mono(16) - 30*mono(17) + &
      &  12*mono(18) - 68*mono(28) + 71._dp/2._dp*mono(29) - 26*mono(30) - 6*mono(31) + 6*mono(32) - 40*mono(42) + &
      &  15._dp/2._dp*mono(43) - 6*mono(44) - 11*mono(56) + 7._dp/2._dp*mono(57) - 2*mono(58)) + logeval(6)*(22 - 10* &
      & mono(1) + 8*mono(2) + 88*mono(14) - 25*mono(15) - 20*mono(16) + 60*mono(17) - 24*mono(18) + 136*mono(28) - 71* &
      & mono(29) + 52*mono(30) + 12*mono(31) - 12*mono(32) + 80*mono(42) - 15*mono(43) + 12*mono(44) + 22*mono(56) - &
      &  7*mono(57) + 4*mono(58)))) + logeval(1)*(logeval(5)*logeval(6)*(2*mono(1) - mono(2) - 4*mono(15) + 44* &
      & mono(16) - 60*mono(17) + 24*mono(18) - 4*mono(28) + 32*mono(29) - 22*mono(30) - 12*mono(31) + 12*mono(32) + 8* &
      & mono(42) - 8*mono(43) + 4*mono(44) + 2*mono(57) - mono(58)) + logeval(6)**2*(-2 + 2*mono(1) - mono(2) - 8* &
      & mono(14) + 14*mono(15) - 28*mono(16) + 30*mono(17) - 12*mono(18) - 10*mono(28) + 2*mono(29) + 2*mono(30) + 6* &
      & mono(31) - 6*mono(32) - 12*mono(42) + 16*mono(43) - 8*mono(44) - 2*mono(56) + 2*mono(57) - mono(58)) + &
      &  logeval(3)*(logeval(6)*(-18 + 22*mono(1) - 14*mono(2) - 72*mono(14) + 97*mono(15) - 100*mono(16) + 60* &
      & mono(17) - 24*mono(18) - 104*mono(28) + 103*mono(29) - 56*mono(30) + 12*mono(31) - 12*mono(32) - 80*mono(42) + &
      &  95*mono(43) - 52*mono(44) - 18*mono(56) + 19*mono(57) - 10*mono(58)) + logeval(5)*(2 - 6*mono(1) + 6* &
      & mono(2) + 8*mono(14) - 33*mono(15) + 68*mono(16) - 60*mono(17) + 24*mono(18) + 8*mono(28) - 7*mono(29) + 8* &
      & mono(30) - 12*mono(31) + 12*mono(32) + 16*mono(42) - 31*mono(43) + 20*mono(44) + 2*mono(56) - 3*mono(57) + 2* &
      & mono(58))) + logeval(1)*(logeval(5)*(mono(2)*(-12*mono(2)*mono(14) + mono(14)*(-12 + 2*mono(14) - 6*mono(15) - &
      &  6*mono(16) - 4*mono(28))) + mono(14)*(2*mono(14) - 6*mono(15) - 6*mono(16) - 4*mono(28)) + mono(1)*(-12* &
      & mono(1)*mono(14) + 30*mono(2)*mono(14) + mono(14)*(6 - 4*mono(14) + 12*mono(15) + 12*mono(16) + 8* &
      & mono(28)))) + logeval(6)*(2 + 8*mono(14) - 6*mono(15) + 12*mono(16) + 10*mono(28) + 6*mono(29) + 6*mono(30) + &
      &  12*mono(42) + mono(1)*(-4 - 16*mono(14) + 12*mono(15) - 24*mono(16) - 20*mono(28) - 12*mono(29) - 12* &
      & mono(30) - 24*mono(42) - 4*mono(56)) + 2*mono(56) + mono(2)*(2 + 8*mono(14) - 6*mono(15) + 12*mono(16) + 10* &
      & mono(28) + 6*mono(29) + 6*mono(30) + 12*mono(42) + 2*mono(56))) + logeval(3)*(10 - 16*mono(1) + 25._dp/2._dp* &
      & mono(2) + 40*mono(14) - 131._dp/2._dp*mono(15) + 68*mono(16) - 30*mono(17) + 12*mono(18) + 58*mono(28) - &
      &  145._dp/2._dp*mono(29) + 49*mono(30) - 6*mono(31) + 6*mono(32) + 44*mono(42) - 117._dp/2._dp*mono(43) + 36* &
      & mono(44) + 10*mono(56) - 23._dp/2._dp*mono(57) + 13._dp/2._dp*mono(58)) + logeval(1)*(-2._dp/3._dp + 3._dp/ &
      & 2._dp*mono(1) - 3._dp/4._dp*mono(2) - 8._dp/3._dp*mono(14) + 8*mono(15) - 11*mono(16) + 10*mono(17) - 4* &
      & mono(18) - 10._dp/3._dp*mono(28) + 17._dp/3._dp*mono(29) - 11._dp/6._dp*mono(30) + 2*mono(31) - 2*mono(32) - &
      &  4*mono(42) + 26._dp/3._dp*mono(43) - 13._dp/3._dp*mono(44) - 2._dp/3._dp*mono(56) + 3._dp/2._dp*mono(57) - &
      &  3._dp/4._dp*mono(58))))))) + g3eval(15)*inv(4)*(logeval(5)*(-2 + 6*mono(1) - 6*mono(2) - 2*mono(14) + 3* &
      & mono(15) - 2*mono(16)) + logeval(6)*(6 - 10*mono(1) + 8*mono(2) + 6*mono(14) - 7*mono(15) + 4*mono(16)) + &
      &  inv(4)**2*inv(5)**2*(-6*mono(2) + 6*mono(3) - 7*mono(4) - 8*mono(15) + 14*mono(16) - 71*mono(17) + 61* &
      & mono(18) - 24*mono(19) - 4*mono(28) + 18*mono(29) - 156*mono(30) + 213*mono(31) - 125*mono(32) + 12*mono(33) - &
      &  125*mono(43) + 280*mono(44) - 206*mono(45) + 23*mono(46) - 53*mono(56) + 163*mono(57) - 125*mono(58) + 8* &
      & mono(59) + 15*mono(69) - 10*mono(70) - 5*mono(71))) + g3eval(16)*inv(4)**3*(inv(4)*(logeval(5)*(-2 + 6* &
      & mono(1) - 6*mono(2) - 12*mono(14) + 45*mono(15) - 88*mono(16) + 72*mono(17) - 24*mono(18) + 14*mono(28) - 121* &
      & mono(29) + 194*mono(30) - 108*mono(31) + 12*mono(32) - 48*mono(42) + 95*mono(43) - 52*mono(44) + 3*mono(57) - &
      &  4*mono(58)) + logeval(6)*(-2 - 2*mono(1) + 4*mono(2) - 4*mono(14) - 29*mono(15) + 80*mono(16) - 72*mono(17) + &
      &  24*mono(18) - 38*mono(28) + 145*mono(29) - 206*mono(30) + 108*mono(31) - 12*mono(32) + 32*mono(42) - 79* &
      & mono(43) + 44*mono(44) - 4*mono(56) + mono(57) + 2*mono(58))) + inv(5)**2*(6*mono(2) - 6*mono(3) + 7*mono(4) + &
      &  8*mono(15) - 14*mono(16) + 71*mono(17) - 61*mono(18) + 24*mono(19) + 4*mono(28) - 18*mono(29) + 156* &
      & mono(30) - 213*mono(31) + 125*mono(32) - 12*mono(33) + 125*mono(43) - 280*mono(44) + 206*mono(45) - 23* &
      & mono(46) + 53*mono(56) - 163*mono(57) + 125*mono(58) - 8*mono(59) - 15*mono(69) + 10*mono(70) + 5*mono(71))) + &
      &  inv(3)*(g3eval(18)*inv(4)**4*inv(5)*(-3*mono(2) + 42*mono(3) - 109*mono(4) + 108*mono(5) - 36*mono(6) - 11* &
      & mono(15) + 58*mono(16) - 58*mono(17) - 56*mono(18) + 138*mono(19) - 60*mono(20) - 8*mono(28) - 2*mono(29) + &
      &  45*mono(30) - 60*mono(31) + 91*mono(32) - 42*mono(33) - 24*mono(42) - 6*mono(43) + 92*mono(44) + 14* &
      & mono(45) - 74*mono(46) + 24*mono(47) - 24*mono(56) + 16*mono(57) + 104*mono(58) - 114*mono(59) + 32*mono(60) - &
      &  8*mono(69) + 31*mono(70) - 28*mono(71) + 8*mono(72)) + g3eval(12)*inv(4)**3*inv(5)**2*(10*mono(3) - 54* &
      & mono(4) + 114*mono(5) - 114*mono(6) + 42*mono(7) + 28*mono(16) - 95*mono(17) + 189*mono(18) - 238*mono(19) + &
      &  120*mono(20) - 6*mono(21) + 20*mono(29) - 11*mono(30) + 49*mono(31) - 222*mono(32) + 230*mono(33) - 54* &
      & mono(34) + 4*mono(42) + 28*mono(43) - 4*mono(44) - 181*mono(45) + 285*mono(46) - 104*mono(47) + 8*mono(56) + &
      &  6*mono(57) - 77*mono(58) + 157*mono(59) - 70*mono(60) - 2*mono(61) + 4*mono(69) - 14*mono(70) + 34*mono(71) - &
      &  14*mono(72) - 4*mono(73) + 2*mono(85) - 2*mono(86)) + g3eval(10)*inv(4)**4*inv(5)*(2*mono(2) + 10*mono(3) - &
      &  5*mono(4) + 6*mono(5) - 6*mono(6) - 2*mono(15) + 17*mono(16) + 24*mono(17) + 66*mono(18) - 102*mono(19) + 24* &
      & mono(20) - 4*mono(28) - 12*mono(29) + 108*mono(30) + 49*mono(31) - 121*mono(32) + 12*mono(33) + 6*mono(34) - &
      &  12*mono(42) + 37*mono(43) + 93*mono(44) - 87*mono(45) - 42*mono(46) + 33*mono(47) - 12*mono(56) + 50* &
      & mono(57) - 10*mono(58) - 69*mono(59) + 44*mono(60) - 4*mono(69) + 12*mono(70) - 24*mono(71) + 13*mono(72) + 2* &
      & mono(73) - 2*mono(85) + 2*mono(86)) + inv(4)**3*(logeval(3)*(inv(5)*logeval(6)*(12*mono(2) - 30*mono(3) + 96* &
      & mono(4) - 114*mono(5) + 42*mono(6) + 16*mono(15) - 19*mono(16) + 133*mono(17) - 178*mono(18) + 78*mono(19) - &
      &  6*mono(20) + 4*mono(28) + 20*mono(29) + 30*mono(30) - 68*mono(31) + 98*mono(32) - 48*mono(33) + 8*mono(42) + &
      &  2*mono(43) - 27*mono(44) + 115*mono(45) - 74*mono(46) + 4*mono(56) - 14*mono(57) + 46*mono(58) - 28* &
      & mono(59) - 2*mono(60) + 2*mono(71) - 2*mono(72)) + inv(5)**2*logeval(5)*(-11*mono(3) + 38*mono(4) - 103* &
      & mono(5) + 114*mono(6) - 42*mono(7) - 28*mono(16) + 64*mono(17) - 217*mono(18) + 271*mono(19) - 120*mono(20) + &
      &  6*mono(21) - 20*mono(29) + mono(30) - 128*mono(31) + 234*mono(32) - 197*mono(33) + 54*mono(34) - 4*mono(42) - &
      &  28*mono(43) - 26*mono(44) + 120*mono(45) - 241*mono(46) + 115*mono(47) - 8*mono(56) - 6*mono(57) + 47* &
      & mono(58) - 161*mono(59) + 90*mono(60) + 2*mono(61) - 4*mono(69) + 14*mono(70) - 44*mono(71) + 22*mono(72) + 4* &
      & mono(73) - 2*mono(85) + 2*mono(86))) + logeval(1)*(inv(5)*logeval(3)*(6*mono(2) + 30*mono(3) - 100*mono(4) + &
      &  108*mono(5) - 36*mono(6) + 2*mono(15) + 71*mono(16) - 95*mono(17) + 28*mono(18) + 54*mono(19) - 24*mono(20) - &
      &  4*mono(28) + 34*mono(29) + 58*mono(30) - 92*mono(31) + 58*mono(32) + 6*mono(33) - 8*mono(42) + 52*mono(43) + &
      &  17*mono(44) - 67*mono(45) + 50*mono(46) - 4*mono(56) + 32*mono(57) - 36*mono(58) + 20*mono(59)) + inv(5)**3* &
      & (21._dp/4._dp*mono(4) + 57._dp/2._dp*mono(5) - 62*mono(6) + 36*mono(7) + 43._dp/4._dp*mono(17) + 575._dp/ &
      & 4._dp*mono(18) - 579._dp/2._dp*mono(19) + 401._dp/2._dp*mono(20) - 24*mono(21) + 51._dp/4._dp*mono(30) + &
      &  941._dp/4._dp*mono(31) - 2021._dp/4._dp*mono(32) + 467*mono(33) - 261._dp/2._dp*mono(34) + 12*mono(35) + &
      &  21._dp/4._dp*mono(43) + 761._dp/4._dp*mono(44) - 1815._dp/4._dp*mono(45) + 2299._dp/4._dp*mono(46) - 253* &
      & mono(47) + 83._dp/2._dp*mono(48) - 1._dp/2._dp*mono(56) + 245._dp/4._dp*mono(57) - 645._dp/4._dp*mono(58) + &
      &  1281._dp/4._dp*mono(59) - 417._dp/2._dp*mono(60) + 111._dp/2._dp*mono(61) - 1._dp/2._dp*mono(62) - mono(69) - &
      &  13._dp/4._dp*mono(70) + 335._dp/4._dp*mono(71) - 99*mono(72) + 85._dp/2._dp*mono(73) - 3._dp/2._dp*mono(74) - &
      &  1._dp/2._dp*mono(83) + 63._dp/4._dp*mono(84) - 49._dp/2._dp*mono(85) + 25._dp/2._dp*mono(86) - 1._dp/2._dp* &
      & mono(87))) + inv(5)**3*logeval(5)*(-7*mono(4) - 47._dp/2._dp*mono(17) - 3*mono(18) - 94*mono(19) + 137* &
      & mono(20) - 66*mono(21) - 83._dp/4._dp*mono(30) - 23*mono(31) - 1333._dp/4._dp*mono(32) + 481*mono(33) - 254* &
      & mono(34) + 6*mono(35) - 25._dp/4._dp*mono(43) - 37._dp/4._dp*mono(44) - 1895._dp/4._dp*mono(45) + 2607._dp/ &
      & 4._dp*mono(46) - 429*mono(47) + 44*mono(48) - 1._dp/2._dp*mono(56) + 7._dp/4._dp*mono(57) - 1061._dp/4._dp* &
      & mono(58) + 1533._dp/4._dp*mono(59) - 1621._dp/4._dp*mono(60) + 91*mono(61) - mono(69) - 195._dp/4._dp* &
      & mono(70) + 455._dp/4._dp*mono(71) - 939._dp/4._dp*mono(72) + 305._dp/4._dp*mono(73) - 1._dp/2._dp*mono(83) + &
      &  73._dp/4._dp*mono(84) - 58*mono(85) + 71._dp/4._dp*mono(86) + 1._dp/2._dp*mono(87) - 3._dp/2._dp*mono(99)) + &
      &  inv(5)**3*logeval(6)*(27._dp/4._dp*mono(4) + 33._dp/2._dp*mono(5) - 11*mono(6) + 93._dp/4._dp*mono(17) + &
      &  183._dp/4._dp*mono(18) + 113*mono(19) - 168*mono(20) + 66*mono(21) + 83._dp/4._dp*mono(30) + 241._dp/4._dp* &
      & mono(31) + 1739._dp/4._dp*mono(32) - 517*mono(33) + 225*mono(34) - 6*mono(35) + 25._dp/4._dp*mono(43) + &
      &  81._dp/4._dp*mono(44) + 2313._dp/4._dp*mono(45) - 2401._dp/4._dp*mono(46) + 366*mono(47) - 53*mono(48) + &
      &  1._dp/2._dp*mono(56) - 7._dp/4._dp*mono(57) + 1193._dp/4._dp*mono(58) - 1175._dp/4._dp*mono(59) + 376* &
      & mono(60) - 231._dp/2._dp*mono(61) + mono(69) + 195._dp/4._dp*mono(70) - 323._dp/4._dp*mono(71) + 501._dp/ &
      & 2._dp*mono(72) - 197._dp/2._dp*mono(73) + 1._dp/2._dp*mono(83) - 73._dp/4._dp*mono(84) + 69*mono(85) - 49._dp/ &
      & 2._dp*mono(86) - 1._dp/2._dp*mono(87) + 3._dp/2._dp*mono(99)) + inv(4)*(inv(5)**2*logeval(6)**2*(-4*mono(3) + &
      &  13*mono(4) - 101._dp/2._dp*mono(5) + 57*mono(6) - 21*mono(7) - 12*mono(16) + 39._dp/2._dp*mono(17) - 269._dp/ &
      & 2._dp*mono(18) + 136*mono(19) - 27*mono(20) - 18*mono(21) - 9*mono(29) - 23._dp/2._dp*mono(30) - 164* &
      & mono(31) + 333._dp/2._dp*mono(32) - 117._dp/2._dp*mono(33) - 12*mono(34) - 9*mono(35) - 2*mono(42) - 18* &
      & mono(43) - 269._dp/2._dp*mono(44) + 111*mono(45) - 60*mono(46) - 35*mono(47) - 3._dp/2._dp*mono(48) - 6* &
      & mono(56) - 91._dp/2._dp*mono(57) - 27._dp/2._dp*mono(58) + 67._dp/2._dp*mono(59) - 205._dp/2._dp*mono(60) + &
      &  43._dp/2._dp*mono(61) - 6*mono(69) - 19*mono(70) + 30*mono(71) - 133._dp/2._dp*mono(72) + 29._dp/2._dp* &
      & mono(73) - mono(74) - 2*mono(83) + 4*mono(84) - 11*mono(85) + 5._dp/2._dp*mono(86) - 2*mono(87) + mono(99) - &
      &  mono(100)) + logeval(5)*(inv(5)**2*logeval(5)*(3*mono(3) + 5*mono(16) + 29._dp/2._dp*mono(17) - 11._dp/2._dp* &
      & mono(18) + 3*mono(19) - 1._dp/2._dp*mono(29) + 49._dp/2._dp*mono(30) + 17*mono(31) + 31._dp/2._dp*mono(32) - &
      &  99._dp/2._dp*mono(33) + 45*mono(34) - 12*mono(35) - 2*mono(42) + mono(43) + 83._dp/2._dp*mono(44) + 56* &
      & mono(45) - 237._dp/2._dp*mono(46) + 96*mono(47) - 24*mono(48) - 6*mono(56) + 11._dp/2._dp*mono(57) + 137._dp/ &
      & 2._dp*mono(58) - 78*mono(59) + 125._dp/2._dp*mono(60) - 35._dp/2._dp*mono(61) - 6*mono(69) + 13*mono(70) - &
      &  3._dp/2._dp*mono(71) + 37._dp/2._dp*mono(72) - 10*mono(73) - mono(74) - 2*mono(83) + 10*mono(85) - 4* &
      & mono(86) - 2*mono(87) + mono(99) - mono(100)) + inv(5)**2*logeval(6)*(6*mono(3) - 32*mono(4) + 102*mono(5) - &
      &  114*mono(6) + 42*mono(7) + 18*mono(16) - 63*mono(17) + 256*mono(18) - 273*mono(19) + 54*mono(20) + 36* &
      & mono(21) + 15*mono(29) - 13*mono(30) + 270*mono(31) - 344*mono(32) + 110*mono(33) + 24*mono(34) + 18* &
      & mono(35) + 4*mono(42) + 24*mono(43) + 192*mono(44) - 277*mono(45) + 111*mono(46) + 63*mono(47) + 3*mono(48) + &
      &  12*mono(56) + 73*mono(57) - 50*mono(58) - 88*mono(59) + 198*mono(60) - 45*mono(61) + 12*mono(69) + 26* &
      & mono(70) - 97*mono(71) + 132*mono(72) - 31*mono(73) + 2*mono(74) + 4*mono(83) - 11*mono(84) + 15*mono(85) - 4* &
      & mono(86) + 4*mono(87) - 2*mono(99) + 2*mono(100))) + logeval(1)*(inv(5)**2*logeval(5)*(2*mono(2)*mono(14) - &
      &  13*mono(3)*mono(14) - 6*mono(4)*mono(14) + 37*mono(5)*mono(14) - 24*mono(6)*mono(14) + mono(14)*(7*mono(15) - &
      &  19*mono(16) - 76*mono(17) + 160*mono(18) - 122*mono(19) + 54*mono(20) - 24*mono(21) + 4*mono(28) + 12* &
      & mono(29) - 122*mono(30) + 137*mono(31) - 131*mono(32) + 129*mono(33) - 69*mono(34) + 12*mono(42) - 25* &
      & mono(43) - 44*mono(44) - 48*mono(45) + 154*mono(46) - 89*mono(47) + 12*mono(56) - 34*mono(57) - 61*mono(58) + &
      &  128*mono(59) - 63*mono(60) - 2*mono(61) + 4*mono(69) - 31*mono(70) + 43*mono(71) - 16*mono(72) - 4*mono(73) + &
      &  2*mono(85) - 2*mono(86))) + inv(5)**2*logeval(1)*(27._dp/4._dp*mono(3) - 45._dp/2._dp*mono(4) + 55*mono(5) - &
      &  54*mono(6) + 18*mono(7) + 35._dp/2._dp*mono(16) - 79._dp/2._dp*mono(17) + 135._dp/2._dp*mono(18) + 16* &
      & mono(19) - 75*mono(20) + 30*mono(21) + 71._dp/4._dp*mono(29) + mono(30) - 67*mono(31) + 443._dp/2._dp* &
      & mono(32) - 333._dp/2._dp*mono(33) + 27*mono(34) + 6*mono(42) + 42*mono(43) - 201._dp/2._dp*mono(44) + 115* &
      & mono(45) + 6*mono(46) - 8*mono(47) - 51._dp/2._dp*mono(48) + 18*mono(56) + 12*mono(57) - 175._dp/2._dp* &
      & mono(58) + 289._dp/4._dp*mono(59) + 72*mono(60) - 68*mono(61) + 18*mono(69) - 25*mono(70) - 97._dp/2._dp* &
      & mono(71) + 235._dp/2._dp*mono(72) - 115._dp/2._dp*mono(73) + 6*mono(83) - 105._dp/4._dp*mono(84) + 69._dp/ &
      & 2._dp*mono(85) - 14*mono(86)) + inv(5)**2*logeval(6)*(-3*mono(3) - 8*mono(4) + 6*mono(5) - 6*mono(16) - 11* &
      & mono(17) - 23*mono(18) - 8*mono(19) + 24*mono(20) - 9*mono(29) + mono(30) - mono(31) - 177*mono(32) + 171* &
      & mono(33) - 54*mono(34) + 24*mono(35) - 4*mono(42) - 20*mono(43) + 83*mono(44) - 242*mono(45) + 168*mono(46) - &
      &  94*mono(47) + 69*mono(48) - 12*mono(56) + 13*mono(57) - 3*mono(58) - 6*mono(59) - 105*mono(60) + 98* &
      & mono(61) - 12*mono(69) + 26*mono(70) + 32*mono(71) - 127*mono(72) + 79*mono(73) + 2*mono(74) - 4*mono(83) + &
      &  29*mono(84) - 50*mono(85) + 22*mono(86) + 4*mono(87) - 2*mono(99) + 2*mono(100)))))))))

     cL_S_nnlo_C_ns(3,:) = Ca_col*Cf_col*(g4eval(30)*inv(4)**2*(-4 - 4*mono(14) - mono(28) + mono(1)*(4 + 4*mono(14) + mono(28))) + inv(4)* &
      & (11._dp*LL/3._dp*inv(5)**2*mono(2) - 2*LL*zeta2*mono(14) + 4*g3eval(4)*mono(14) - 4*logeval(1)*logeval(2)* &
      & mono(14) - 22._dp*LL/3._dp*logeval(3)*mono(14) + mono(1)*(LL*zeta2*mono(14) - 11._dp*LL**2/12._dp*mono(14) - &
      &  2*g3eval(4)*mono(14) + 2*logeval(1)*logeval(2)*mono(14) + 11._dp*LL/3._dp*logeval(3)*mono(14) + inv(3)* &
      & (11._dp*LL/3._dp*g2eval(4)*mono(14) - 8*g4eval(12)*mono(14) + 2*g3eval(5)*logeval(3)*mono(14) - 11._dp*LL/ &
      & 3._dp*logeval(6)*mono(14) + logeval(5)**2*logeval(6)*mono(14) + logeval(1)*(16._dp*LL/3._dp*mono(14) + 4* &
      & g3eval(4)*mono(14) + LL*logeval(1)*mono(14)))) + inv(3)*(8*g4eval(12)*mono(14) + 4*g4eval(12)*mono(2)* &
      & mono(14) + g3eval(5)*logeval(3)*(-2*mono(14) - mono(2)*mono(14)) + g2eval(4)*(-11._dp*LL/3._dp*mono(14) - &
      &  11._dp*LL/6._dp*mono(2)*mono(14)) + logeval(6)*(-11._dp*LL/3._dp*mono(14) + 11._dp*LL/6._dp*mono(2)* &
      & mono(14)) + logeval(5)*(11._dp*LL/3._dp*mono(14) + logeval(5)*logeval(6)*(-mono(14) - 1._dp/2._dp*mono(2)* &
      & mono(14))) + logeval(1)*(-22._dp*LL/3._dp*mono(14) - 4*g3eval(4)*mono(14) + mono(2)*(-8._dp*LL/3._dp* &
      & mono(14) - 2*g3eval(4)*mono(14)) + logeval(1)*(-(LL*mono(14)) - 1._dp*LL/2._dp*mono(2)*mono(14)))) + LL* &
      & (11._dp*LL/6._dp*mono(14) + inv(5)**2*(-11._dp/3._dp*mono(3) + 55._dp/12._dp*mono(15) + 67._dp/9._dp* &
      & mono(16) - 110._dp/9._dp*mono(17) + 433._dp/18._dp*mono(29) - 220._dp/9._dp*mono(30) + 100._dp/9._dp* &
      & mono(42) - 407._dp/36._dp*mono(43))) + inv(4)*((2*g4eval(28)*inv(3) + inv(3)*(-2*g4eval(38) - 2*g4eval(41) - &
      &  2*g3eval(6)*logeval(3) - logeval(1)*logeval(3)**2 + logeval(3)**2*(-logeval(5) + logeval(6)) + g3eval(15)*(- &
      & 2*logeval(5) + 2*logeval(6)) + g2eval(4)*(2*logeval(5)*logeval(6) - logeval(6)**2)))*mono(1) + g4eval(31)*(4 + &
      &  4*mono(14) + mono(1)*(-4 - 4*mono(14) - mono(28)) + mono(28)) + g4eval(28)*inv(3)*(-2*mono(2) + 3*mono(14) - &
      &  mono(15) - 1._dp/2._dp*mono(16) + 3*mono(28) - 5._dp/2._dp*mono(29) + mono(30)) + logeval(3)*(-34._dp/3._dp* &
      & inv(5)**2*mono(2) + inv(5)**2*(34._dp/3._dp*mono(3) - 79._dp/6._dp*mono(15) - 589._dp/18._dp*mono(16) + &
      &  833._dp/18._dp*mono(17) + 3._dp/2._dp*mono(28) - 754._dp/9._dp*mono(29) + 115._dp/2._dp*mono(30) + 467._dp/ &
      & 18._dp*mono(31) - 535._dp/18._dp*mono(42) - 21*mono(43) + 467._dp/9._dp*mono(44) - 200._dp/9._dp*mono(56) + &
      &  407._dp/18._dp*mono(57))) + inv(3)*(g4eval(38)*(2*mono(2) - mono(14) - mono(15) + 3._dp/2._dp*mono(16) - &
      &  mono(28) + 1._dp/2._dp*mono(29)) + g3eval(15)*(logeval(6)*(-2*mono(2) + mono(14) + mono(15) - 3._dp/2._dp* &
      & mono(16) + mono(28) - 1._dp/2._dp*mono(29)) + logeval(5)*(2*mono(2) - mono(14) - mono(15) + 3._dp/2._dp* &
      & mono(16) - mono(28) + 1._dp/2._dp*mono(29))) + g2eval(4)*(logeval(5)*logeval(6)*(-2*mono(2) + mono(14) + &
      &  mono(15) - 3._dp/2._dp*mono(16) + mono(28) - 1._dp/2._dp*mono(29)) + logeval(6)**2*(mono(2) - 1._dp/2._dp* &
      & mono(14) - 1._dp/2._dp*mono(15) + 3._dp/4._dp*mono(16) - 1._dp/2._dp*mono(28) + 1._dp/4._dp*mono(29))) + &
      &  g3eval(6)*logeval(3)*(2*mono(2) - 5*mono(14) + 3*mono(15) - 1._dp/2._dp*mono(16) - 5*mono(28) + 9._dp/2._dp* &
      & mono(29) - 2*mono(30)) + g4eval(41)*(2*mono(2) + mono(14) - 3*mono(15) + 5._dp/2._dp*mono(16) + mono(28) - &
      &  3._dp/2._dp*mono(29) + mono(30)) + logeval(1)*logeval(3)**2*(mono(2) + 3._dp/2._dp*mono(14) - 5._dp/2._dp* &
      & mono(15) + 7._dp/4._dp*mono(16) + 3._dp/2._dp*mono(28) - 7._dp/4._dp*mono(29) + mono(30)) + logeval(3)**2* &
      & (logeval(5)*(mono(2) - 3._dp/2._dp*mono(14) + 1._dp/2._dp*mono(15) + 1._dp/4._dp*mono(16) - 3._dp/2._dp* &
      & mono(28) + 5._dp/4._dp*mono(29) - 1._dp/2._dp*mono(30)) + logeval(6)*(-mono(2) + 3._dp/2._dp*mono(14) - 1._dp/ &
      & 2._dp*mono(15) - 1._dp/4._dp*mono(16) + 3._dp/2._dp*mono(28) - 5._dp/4._dp*mono(29) + 1._dp/2._dp*mono(30))) + &
      &  inv(5)**2*(40._dp/9._dp*mono(3) + 8._dp/9._dp*mono(4) - 12*mono(5) + 133._dp/18._dp*mono(16) + 1895._dp/ &
      & 54._dp*mono(17) - 1439._dp/27._dp*mono(18) + 49._dp/12._dp*mono(29) + 6809._dp/108._dp*mono(30) - 817._dp/ &
      & 18._dp*mono(31) - 383._dp/27._dp*mono(32) + 4*mono(42) + 655._dp/27._dp*mono(43) + 62._dp/3._dp*mono(44) - &
      &  757._dp/27._dp*mono(45) + 4*mono(56) + 1747._dp/108._dp*mono(57) - 1187._dp/108._dp*mono(58))) + inv(4)* &
      & (47._dp/6._dp*logeval(3)**2*mono(1)*mono(14) + logeval(3)**2*(-15._dp/2._dp*mono(2)*mono(14) + mono(14)* &
      & (10._dp/3._dp + 115._dp/6._dp*mono(14) - 40._dp/3._dp*mono(15) + 3._dp/2._dp*mono(16) + 41._dp/6._dp* &
      & mono(28) - 19._dp/6._dp*mono(29))) + inv(3)*(g3eval(15)*(-28._dp/3._dp*inv(5)**2*mono(2)*mono(14) + inv(5)**2* &
      & (22._dp/3._dp*mono(3)*mono(14) - 5._dp/3._dp*mono(4)*mono(14) + mono(14)*(-47._dp/3._dp*mono(15) - 25* &
      & mono(16) + 154._dp/3._dp*mono(17) - 76._dp/3._dp*mono(18) - 35._dp/6._dp*mono(28) - 64*mono(29) + 557._dp/ &
      & 6._dp*mono(30) - 118._dp/3._dp*mono(31) - 17._dp/3._dp*mono(32) - 89._dp/3._dp*mono(42) + 31*mono(43) - &
      &  14._dp/3._dp*mono(44) - 34._dp/3._dp*mono(45) - 35._dp/6._dp*mono(56) + 22._dp/3._dp*mono(57) - 31._dp/6._dp* &
      & mono(58)))) + g3eval(16)*(28._dp/3._dp*inv(5)**2*mono(2)*mono(14) + inv(5)**2*(-22._dp/3._dp*mono(3)* &
      & mono(14) + 5._dp/3._dp*mono(4)*mono(14) + mono(14)*(47._dp/3._dp*mono(15) + 25*mono(16) - 154._dp/3._dp* &
      & mono(17) + 76._dp/3._dp*mono(18) + 35._dp/6._dp*mono(28) + 64*mono(29) - 557._dp/6._dp*mono(30) + 118._dp/ &
      & 3._dp*mono(31) + 17._dp/3._dp*mono(32) + 89._dp/3._dp*mono(42) - 31*mono(43) + 14._dp/3._dp*mono(44) + 34._dp/ &
      & 3._dp*mono(45) + 35._dp/6._dp*mono(56) - 22._dp/3._dp*mono(57) + 31._dp/6._dp*mono(58)))) + inv(3)*(g2eval(4)* &
      & inv(5)*(11._dp/3._dp*mono(3) - 11._dp/3._dp*mono(4) - 7._dp/36._dp*mono(16) + 31._dp/9._dp*mono(17) - 23._dp/ &
      & 9._dp*mono(18) - 12*mono(19) - 391._dp/36._dp*mono(29) + 241._dp/18._dp*mono(30) - 79._dp/6._dp*mono(31) - &
      &  226._dp/9._dp*mono(32) - 2*mono(42) - 101._dp/9._dp*mono(43) - 395._dp/36._dp*mono(44) - 8*mono(45) - 65._dp/ &
      & 9._dp*mono(46) - 2*mono(56) - 607._dp/36._dp*mono(57) + 109._dp/9._dp*mono(58) - 181._dp/18._dp*mono(59) + &
      &  1._dp/2._dp*mono(70) - 7._dp/3._dp*mono(71)) + inv(5)**2*logeval(5)*(-8._dp/9._dp*mono(3)*mono(14) + 40* &
      & mono(4)*mono(14) - 48*mono(5)*mono(14) + 20*mono(6)*mono(14) + mono(14)*(68._dp/9._dp*mono(16) + 530._dp/ &
      & 9._dp*mono(17) - 121._dp/6._dp*mono(18) - 8*mono(19) + 8*mono(20) + 463._dp/36._dp*mono(29) + 184._dp/9._dp* &
      & mono(30) + 3169._dp/36._dp*mono(31) - 169._dp/3._dp*mono(32) + 9*mono(33) + 2*mono(42) + 119._dp/9._dp* &
      & mono(43) + 563._dp/9._dp*mono(44) - 133._dp/6._dp*mono(45) - 1._dp/6._dp*mono(46) + 2*mono(56) + 607._dp/ &
      & 36._dp*mono(57) - 4*mono(58) + 43._dp/12._dp*mono(59) - 1._dp/2._dp*mono(70) + 7._dp/3._dp*mono(71))) + &
      &  g3eval(6)*inv(5)**2*(12*mono(4) - 36*mono(5) + 36*mono(6) - 12*mono(7) + 109._dp/6._dp*mono(17) - 89._dp/ &
      & 3._dp*mono(18) + 7._dp/3._dp*mono(19) + 21*mono(20) - 8*mono(21) + 10._dp/3._dp*mono(30) + 38*mono(31) - &
      &  221._dp/3._dp*mono(32) + 170._dp/3._dp*mono(33) - 9*mono(34) - 23._dp/6._dp*mono(43) + 32*mono(44) - 91._dp/ &
      & 6._dp*mono(45) + 11._dp/3._dp*mono(46) + 19._dp/3._dp*mono(47) - 2*mono(56) + 7._dp/3._dp*mono(57) + 29* &
      & mono(58) - 65._dp/3._dp*mono(59) + 23._dp/3._dp*mono(60) - 2*mono(69) + 61._dp/6._dp*mono(70) - 17._dp/3._dp* &
      & mono(71) + 4._dp/3._dp*mono(72)) + logeval(1)*(inv(5)**2*logeval(3)*(-12*mono(4) + 36*mono(5) - 36*mono(6) + &
      &  12*mono(7) - 13._dp/2._dp*mono(17) + 34*mono(18) - 24*mono(19) - 6*mono(20) + 8*mono(21) + 23*mono(30) - 11* &
      & mono(31) + 14*mono(32) - 10*mono(33) + 6*mono(34) + 19*mono(43) + 17*mono(44) - 35*mono(45) + 42*mono(46) - &
      &  10*mono(47) + 2*mono(56) + 26*mono(57) - 31*mono(58) + 31*mono(59) - 6*mono(60) + 2*mono(69) + 3*mono(70) - &
      &  mono(71) + 3._dp/2._dp*mono(72)) + inv(5)**2*(-29._dp/3._dp*mono(4) + 59._dp/3._dp*mono(5) - 12*mono(6) - &
      &  547._dp/12._dp*mono(17) + 230._dp/3._dp*mono(18) - 289._dp/6._dp*mono(19) - 109._dp/2._dp*mono(30) + 121._dp/ &
      & 6._dp*mono(31) + 136._dp/3._dp*mono(32) - 178._dp/3._dp*mono(33) - 53._dp/4._dp*mono(43) - 296._dp/3._dp* &
      & mono(44) + 1847._dp/12._dp*mono(45) - 82*mono(46) - 45._dp/2._dp*mono(47) + 2*mono(56) - 93._dp/2._dp* &
      & mono(57) + 217._dp/6._dp*mono(58) + 15*mono(59) - 45*mono(60) + 2*mono(69) - 65._dp/4._dp*mono(70) + 73._dp/ &
      & 3._dp*mono(71) - 115._dp/6._dp*mono(72))) + inv(5)**2*logeval(6)*(-11._dp/3._dp*mono(4) + 11._dp/3._dp* &
      & mono(5) - 133._dp/36._dp*mono(17) - 493._dp/9._dp*mono(18) + 608._dp/9._dp*mono(19) - 20*mono(20) - 68._dp/ &
      & 9._dp*mono(30) - 829._dp/9._dp*mono(31) + 469._dp/18._dp*mono(32) + 325._dp/9._dp*mono(33) - 8*mono(34) - &
      &  463._dp/36._dp*mono(43) - 284._dp/9._dp*mono(44) - 1553._dp/12._dp*mono(45) + 880._dp/9._dp*mono(46) + &
      &  29._dp/9._dp*mono(47) - 2*mono(56) - 119._dp/9._dp*mono(57) - 763._dp/9._dp*mono(58) + 373._dp/18._dp* &
      & mono(59) + 443._dp/18._dp*mono(60) - 2*mono(69) - 607._dp/36._dp*mono(70) - 64._dp/9._dp*mono(71) + 139._dp/ &
      & 18._dp*mono(72) + 1._dp/2._dp*mono(84) - 7._dp/3._dp*mono(85)) + logeval(3)*(inv(5)**2*logeval(5)*(-12* &
      & mono(4) + 36*mono(5) - 36*mono(6) + 12*mono(7) - 59._dp/3._dp*mono(17) + 100._dp/3._dp*mono(18) - 14._dp/ &
      & 3._dp*mono(19) - 21*mono(20) + 8*mono(21) - 13._dp/3._dp*mono(30) - 113._dp/3._dp*mono(31) + 229._dp/3._dp* &
      & mono(32) - 181._dp/3._dp*mono(33) + 9*mono(34) + 13._dp/3._dp*mono(43) - 109._dp/3._dp*mono(44) + 20* &
      & mono(45) - 22._dp/3._dp*mono(46) - 26._dp/3._dp*mono(47) + 2*mono(56) - 10._dp/3._dp*mono(57) - 92._dp/3._dp* &
      & mono(58) + 70._dp/3._dp*mono(59) - 37._dp/3._dp*mono(60) - mono(61) + 2*mono(69) - 35._dp/3._dp*mono(70) + &
      &  22._dp/3._dp*mono(71) - 11._dp/3._dp*mono(72) - 2*mono(73) - mono(86)) + inv(5)**2*logeval(6)*(12*mono(4) - &
      &  36*mono(5) + 36*mono(6) - 12*mono(7) + 59._dp/3._dp*mono(17) - 26*mono(18) + mono(19) + 21*mono(20) - 8* &
      & mono(21) + 13._dp/3._dp*mono(30) + 157._dp/3._dp*mono(31) - 69*mono(32) + 53*mono(33) - 9*mono(34) - 13._dp/ &
      & 3._dp*mono(43) + 131._dp/3._dp*mono(44) + 17._dp/3._dp*mono(45) + 5*mono(47) - 2*mono(56) + 10._dp/3._dp* &
      & mono(57) + 136._dp/3._dp*mono(58) - 16*mono(59) + 5*mono(60) + mono(61) - 2*mono(69) + 35._dp/3._dp*mono(70) + &
      &  2*mono(73) + mono(86))) + inv(5)**2*(12*g3eval(12)*mono(4) + g3eval(12)*(-36*mono(5) + 36*mono(6) - 12* &
      & mono(7) + 59._dp/3._dp*mono(17) - 122._dp/3._dp*mono(18) + 25._dp/3._dp*mono(19) + 21*mono(20) - 8*mono(21) + &
      &  13._dp/3._dp*mono(30) + 23*mono(31) - 251._dp/3._dp*mono(32) + 203._dp/3._dp*mono(33) - 9*mono(34) - 13._dp/ &
      & 3._dp*mono(43) + 29*mono(44) - 137._dp/3._dp*mono(45) + 44._dp/3._dp*mono(46) + 37._dp/3._dp*mono(47) - 2* &
      & mono(56) + 10._dp/3._dp*mono(57) + 16*mono(58) - 92._dp/3._dp*mono(59) + 59._dp/3._dp*mono(60) + mono(61) - 2* &
      & mono(69) + 35._dp/3._dp*mono(70) - 44._dp/3._dp*mono(71) + 22._dp/3._dp*mono(72) + 2*mono(73) + mono(86))))) + &
      &  inv(4)*(mono(1)*(inv(3)*mono(1)*(-4*g4eval(39) - 4*g4eval(46) + 4*g4eval(47) + 4*g4eval(48) + 4*g3eval(18)* &
      & logeval(6) + (8*g3eval(13) - 4*g4eval(20) - 8*g4eval(21) - 4*g4eval(24) + 4*g4eval(25) - 4*g4eval(26) + 8* &
      & g4eval(29) + 8*g4eval(32) - 4*g4eval(42))*mono(14) + 4*logeval(1)**2*logeval(5)*mono(14) - 8*g3eval(5)* &
      & logeval(6)*mono(14) + logeval(6)*(4*g3eval(10)*mono(14) + (-8*g2eval(2) + 8*g3eval(8) - 8*g3eval(11))* &
      & mono(14)) + logeval(5)*(-4*g3eval(18) - 4*g3eval(10)*mono(14) + (8*g2eval(2) - 8*g3eval(8) + 8*g3eval(11))* &
      & mono(14))) + inv(3)*(6*g4eval(14) + 6*g4eval(19) - 2*g4eval(27) + 2*g4eval(40) + 2*g4eval(43) + g2eval(4)*(-4* &
      & g3eval(5) + logeval(5)**2) + 2*g3eval(16)*logeval(6) + g3eval(6)*(-6*logeval(1) - 2*logeval(5) + 2* &
      & logeval(6)) + logeval(3)*(-logeval(6)**2 + logeval(5)*(-logeval(5) + 2*logeval(6))) + (-8*g3eval(13) + 6* &
      & g4eval(20) + 20*g4eval(21) + 6*g4eval(24) - 6*g4eval(25) + 6*g4eval(26) - 20*g4eval(29) - 20*g4eval(32) + 6* &
      & g4eval(42))*mono(2)*mono(14) + zeta2*(10*g2eval(4) - 2*logeval(3) - 6*logeval(1)*mono(14) - 8*logeval(5)* &
      & mono(14) + 6*logeval(6)*mono(14)) + logeval(1)*(logeval(3)*(2*logeval(5) - 2*logeval(6)) + 6*logeval(5)* &
      & logeval(6)*mono(14) - 3*logeval(6)**2*mono(14) + logeval(1)*(3*logeval(3) - 1._dp/6._dp*logeval(1)*mono(14) + &
      &  logeval(6)*mono(14) + logeval(5)*(-10*mono(2)*mono(14) + mono(14)*(-2 - 4*mono(15) - 4*mono(16) - 4* &
      & mono(28))))) + g3eval(5)*(-6*logeval(1)*mono(14) - 2*logeval(5)*mono(14) + logeval(6)*(20*mono(2)*mono(14) + &
      &  mono(14)*(4 + 8*mono(15) + 8*mono(16) + 8*mono(28)))) + mono(14)*(13*zeta3 - 2*g4eval(9) + 2*g4eval(13) - 6* &
      & g4eval(16) + (6*g3eval(13) - 4*g3eval(19) + 2*g3eval(20) - 8*g4eval(20) - 8*g4eval(24) + 8*g4eval(25) - 8* &
      & g4eval(26) - 8*g4eval(42))*mono(14) + g3eval(20)*(1 - mono(15)) + g3eval(19)*(-2 + 2*mono(15)) + g4eval(29)*(- &
      & 4 - 8*mono(15) - 8*mono(16) - 8*mono(28)) + g4eval(32)*(-4 - 8*mono(15) - 8*mono(16) - 8*mono(28)) + &
      &  g4eval(21)*(4 + 8*mono(15) + 8*mono(16) + 8*mono(28)) + g3eval(13)*(-9 - 10*mono(15) + 10*mono(16) - 8* &
      & mono(17) + 4*mono(28) - 4*mono(29) - mono(30)) + g4eval(20)*(4 + 23*mono(15) - 12*mono(16) + 9*mono(28) - 9* &
      & mono(29) - mono(42)) + g4eval(24)*(4 + 23*mono(15) - 12*mono(16) + 9*mono(28) - 9*mono(29) - mono(42)) + &
      &  g4eval(26)*(4 + 23*mono(15) - 12*mono(16) + 9*mono(28) - 9*mono(29) - mono(42)) + g4eval(42)*(4 + 23* &
      & mono(15) - 12*mono(16) + 9*mono(28) - 9*mono(29) - mono(42)) + g4eval(25)*(-4 - 23*mono(15) + 12*mono(16) - 9* &
      & mono(28) + 9*mono(29) + mono(42))) + logeval(6)*(logeval(6)**2*mono(14) + mono(2)*(-6*g3eval(10)*mono(14) + &
      &  (8*g2eval(2) - 20*g3eval(8) + 20*g3eval(11))*mono(14)) + mono(14)*((-6*g2eval(2) + 2*g2eval(5))*mono(14) + &
      &  g2eval(5)*(1 - mono(15)) + g3eval(8)*(-4 - 8*mono(15) - 8*mono(16) - 8*mono(28)) + g3eval(11)*(4 + 8* &
      & mono(15) + 8*mono(16) + 8*mono(28)) + g2eval(2)*(9 + 10*mono(15) - 10*mono(16) + 8*mono(17) - 4*mono(28) + 4* &
      & mono(29) + mono(30))) + g3eval(10)*mono(14)*(-4 + 8*mono(14) - 23*mono(15) + 12*mono(16) - 9*mono(28) + 9* &
      & mono(29) + mono(42))) + logeval(5)*(-2*g3eval(16) - 3*logeval(6)**2*mono(14) + mono(2)*(6*g3eval(10)* &
      & mono(14) + (-8*g2eval(2) + 20*g3eval(8) - 20*g3eval(11))*mono(14)) + mono(14)*((6*g2eval(2) - 2*g2eval(5))* &
      & mono(14) + g2eval(5)*(-1 + mono(15)) + g3eval(11)*(-4 - 8*mono(15) - 8*mono(16) - 8*mono(28)) + g3eval(8)*(4 + &
      &  8*mono(15) + 8*mono(16) + 8*mono(28)) + g2eval(2)*(-9 - 10*mono(15) + 10*mono(16) - 8*mono(17) + 4*mono(28) - &
      &  4*mono(29) - mono(30))) + g3eval(10)*mono(14)*(4 - 8*mono(14) + 23*mono(15) - 12*mono(16) + 9*mono(28) - 9* &
      & mono(29) - mono(42)) + g3eval(18)*(4 - 8*mono(15) - 6*mono(16) + 8*mono(28) - 36*mono(29) + 12*mono(30) - 9* &
      & mono(42) + 3*mono(43) + mono(56) - mono(57))) + g4eval(39)*(4 - 8*mono(15) - 6*mono(16) + 8*mono(28) - 36* &
      & mono(29) + 12*mono(30) - 9*mono(42) + 3*mono(43) + mono(56) - mono(57)) + g4eval(46)*(4 - 8*mono(15) - 6* &
      & mono(16) + 8*mono(28) - 36*mono(29) + 12*mono(30) - 9*mono(42) + 3*mono(43) + mono(56) - mono(57)) + &
      &  g4eval(47)*(-4 + 8*mono(15) + 6*mono(16) - 8*mono(28) + 36*mono(29) - 12*mono(30) + 9*mono(42) - 3*mono(43) - &
      &  mono(56) + mono(57)) + g3eval(18)*logeval(6)*(-4 + 8*mono(15) + 6*mono(16) - 8*mono(28) + 36*mono(29) - 12* &
      & mono(30) + 9*mono(42) - 3*mono(43) - mono(56) + mono(57)) + g4eval(48)*(-4 + 12*mono(15) + 6*mono(16) - 8* &
      & mono(17) + 8*mono(28) - 6*mono(29) + 12*mono(30) - 4*mono(31) - 5*mono(42) + 11*mono(43) + mono(56) + &
      &  mono(57)))) + inv(3)*((18*zeta3 - 6*g4eval(9) + 28*g4eval(13) - 12*g4eval(16))*mono(3)*mono(14) - 16* &
      & g4eval(13)*mono(4)*mono(14) + mono(2)*((-8*g4eval(21) + 8*g4eval(29) + 8*g4eval(32))*mono(2)*mono(14) + &
      &  mono(14)*(-61._dp*zeta3/2._dp + 8*g3eval(13) + 9*g4eval(9) - 13*g4eval(13) + 19*g4eval(16) - 6*g4eval(20) - &
      &  6*g4eval(24) + 6*g4eval(25) - 6*g4eval(26) - 6*g4eval(42) + g4eval(21)*(-8 - 4*mono(15) - 4*mono(16) - 4* &
      & mono(28)) + g4eval(29)*(8 + 4*mono(15) + 4*mono(16) + 4*mono(28)) + g4eval(32)*(8 + 4*mono(15) + 4*mono(16) + &
      &  4*mono(28)))) + mono(14)*(g4eval(21)*(-4*mono(15) - 4*mono(16) - 4*mono(28)) + g4eval(29)*(4*mono(15) + 4* &
      & mono(16) + 4*mono(28)) + g4eval(32)*(4*mono(15) + 4*mono(16) + 4*mono(28)) + g3eval(19)*(-1 + 6*mono(16) - 6* &
      & mono(28) + mono(15)*(-10 + 11*mono(15) - 6*mono(16) + 6*mono(28) - 3*mono(29)) + 3*mono(29)) + mono(14)*(6* &
      & zeta3 - 6*g3eval(13) - 14*g4eval(9) - 22*g4eval(13) - 22*g4eval(16) + 8*g4eval(20) + 8*g4eval(24) - 8* &
      & g4eval(25) + 8*g4eval(26) + 8*g4eval(42) + (-2*g3eval(19) + g3eval(20))*mono(14) + g3eval(20)*(3._dp/2._dp + &
      &  21._dp/2._dp*mono(15) - 6*mono(16) + 6*mono(28) - 3*mono(29)) + g3eval(19)*(-3 - 21*mono(15) + 12*mono(16) - &
      &  12*mono(28) + 6*mono(29))) + g3eval(20)*(1._dp/2._dp - 3*mono(16) + 3*mono(28) - 3._dp/2._dp*mono(29) + &
      &  mono(15)*(5 - 11._dp/2._dp*mono(15) + 3*mono(16) - 3*mono(28) + 3._dp/2._dp*mono(29))) + g3eval(13)*(1 + 10* &
      & mono(15) - 10*mono(16) + 8*mono(17) - 4*mono(28) + 4*mono(29) + mono(30)) + g4eval(25)*(23*mono(15) - 12* &
      & mono(16) + 9*mono(28) - 9*mono(29) - mono(42)) + g4eval(20)*(-23*mono(15) + 12*mono(16) - 9*mono(28) + 9* &
      & mono(29) + mono(42)) + g4eval(24)*(-23*mono(15) + 12*mono(16) - 9*mono(28) + 9*mono(29) + mono(42)) + &
      &  g4eval(26)*(-23*mono(15) + 12*mono(16) - 9*mono(28) + 9*mono(29) + mono(42)) + g4eval(42)*(-23*mono(15) + 12* &
      & mono(16) - 9*mono(28) + 9*mono(29) + mono(42)) + g4eval(9)*(-2 + 37*mono(15) - 38*mono(16) + 12*mono(17) + 3* &
      & mono(28) - 12*mono(29) + 6*mono(30) - 3*mono(42) + 3*mono(43) - mono(44)) + g4eval(13)*(-2 + 60*mono(15) - 65* &
      & mono(16) + 32*mono(17) - 8*mono(18) + 4*mono(28) - 14*mono(29) + 7*mono(30) - 4*mono(42) + 4*mono(43) - &
      &  mono(44)) + g4eval(16)*(-2 + 68*mono(15) - 73*mono(16) + 24*mono(17) + 12*mono(28) - 30*mono(29) + 15* &
      & mono(30) - 4*mono(42) + 4*mono(43) - mono(44)) + zeta3*(-6 - 90*mono(15) + 207._dp/2._dp*mono(16) - 36* &
      & mono(17) - 45*mono(28) + 57*mono(29) - 57._dp/2._dp*mono(30) - 3*mono(42) - 2*mono(43) - 1._dp/2._dp* &
      & mono(44))) + logeval(6)*(mono(2)*(6*g3eval(10)*mono(14) + (8*g3eval(8) - 8*g3eval(11))*mono(2)*mono(14) + &
      &  mono(14)*(-8*g2eval(2) + g3eval(11)*(-8 - 4*mono(15) - 4*mono(16) - 4*mono(28)) + g3eval(8)*(8 + 4*mono(15) + &
      &  4*mono(16) + 4*mono(28)))) + mono(14)*(g3eval(11)*(-4*mono(15) - 4*mono(16) - 4*mono(28)) + g3eval(8)*(4* &
      & mono(15) + 4*mono(16) + 4*mono(28)) + mono(14)*(6*g2eval(2) + g2eval(5)*mono(14) + g2eval(5)*(3._dp/2._dp + &
      &  21._dp/2._dp*mono(15) - 6*mono(16) + 6*mono(28) - 3*mono(29))) + g2eval(5)*(1._dp/2._dp - 3*mono(16) + 3* &
      & mono(28) - 3._dp/2._dp*mono(29) + mono(15)*(5 - 11._dp/2._dp*mono(15) + 3*mono(16) - 3*mono(28) + 3._dp/2._dp* &
      & mono(29))) + g2eval(2)*(-1 - 10*mono(15) + 10*mono(16) - 8*mono(17) + 4*mono(28) - 4*mono(29) - mono(30))) + &
      &  g3eval(10)*mono(14)*(-8*mono(14) + 23*mono(15) - 12*mono(16) + 9*mono(28) - 9*mono(29) - mono(42)) + &
      &  logeval(6)**2*(-17._dp/6._dp*mono(2)*mono(14) + 10._dp/3._dp*mono(3)*mono(14) - 4._dp/3._dp*mono(4)* &
      & mono(14) + mono(14)*(-1._dp/3._dp - mono(14) + 1._dp/3._dp*mono(15) + 1._dp/6._dp*mono(16) + 2._dp/3._dp* &
      & mono(17) - 2._dp/3._dp*mono(18) - 5._dp/3._dp*mono(28) + 7._dp/3._dp*mono(29) - 7._dp/6._dp*mono(30) - 1._dp/ &
      & 3._dp*mono(42) + 1._dp/3._dp*mono(43) - 1._dp/6._dp*mono(44)))) + g4eval(48)*(-12*mono(15) - 6*mono(16) + 8* &
      & mono(17) - 8*mono(28) + 6*mono(29) - 12*mono(30) + 4*mono(31) + 5*mono(42) - 11*mono(43) - mono(56) - &
      &  mono(57)) + g4eval(47)*(-8*mono(15) - 6*mono(16) + 8*mono(28) - 36*mono(29) + 12*mono(30) - 9*mono(42) + 3* &
      & mono(43) + mono(56) - mono(57)) + g3eval(18)*logeval(6)*(-8*mono(15) - 6*mono(16) + 8*mono(28) - 36*mono(29) + &
      &  12*mono(30) - 9*mono(42) + 3*mono(43) + mono(56) - mono(57)) + g4eval(39)*(8*mono(15) + 6*mono(16) - 8* &
      & mono(28) + 36*mono(29) - 12*mono(30) + 9*mono(42) - 3*mono(43) - mono(56) + mono(57)) + g4eval(46)*(8* &
      & mono(15) + 6*mono(16) - 8*mono(28) + 36*mono(29) - 12*mono(30) + 9*mono(42) - 3*mono(43) - mono(56) + &
      &  mono(57)) + g4eval(40)*(-2*mono(2) + mono(14) + 9*mono(15) - 19._dp/2._dp*mono(16) - 8*mono(17) + 8* &
      & mono(18) + 19*mono(28) - 109._dp/2._dp*mono(29) + 61*mono(30) - 28*mono(31) + 4*mono(32) - 11*mono(42) + 28* &
      & mono(43) - 31._dp/2._dp*mono(44) + 3*mono(56) - 5._dp/2._dp*mono(57)) + g4eval(27)*(2*mono(2) - mono(14) - &
      &  mono(15) - 21._dp/2._dp*mono(16) + 20*mono(17) - 8*mono(18) - 3*mono(28) - 15._dp/2._dp*mono(29) + 9* &
      & mono(30) + 4*mono(31) - 4*mono(32) - 7*mono(42) + 8*mono(43) - 5._dp/2._dp*mono(44) - mono(56) + 1._dp/2._dp* &
      & mono(57)) + zeta2*(logeval(5)*(32*mono(2)*mono(14) - 40*mono(3)*mono(14) + 16*mono(4)*mono(14) + mono(14)*(- &
      & 2 - 6*mono(14) + 8*mono(15) - 8*mono(16) - 8*mono(17) + 8*mono(18) + 2*mono(28) - 16*mono(29) + 8*mono(30) - &
      &  2*mono(42))) + logeval(6)*(-11*mono(2)*mono(14) + 6*mono(3)*mono(14) + mono(14)*(2 + 14*mono(14) - 25* &
      & mono(15) + 32*mono(16) - 12*mono(17) - 3*mono(28) + 24*mono(29) - 12*mono(30) + 3*mono(42) + mono(43) - &
      &  mono(44))) + logeval(1)*(11*mono(2)*mono(14) - 6*mono(3)*mono(14) + mono(14)*(2 - 2*mono(14) + 25*mono(15) - &
      &  32*mono(16) + 12*mono(17) + 15*mono(28) - 24*mono(29) + 12*mono(30) + mono(42) - mono(43) + mono(44))) + &
      &  g2eval(4)*(-10*mono(2) - mono(14) + 31*mono(15) - 49._dp/2._dp*mono(16) - 14*mono(17) + 8*mono(18) + 5* &
      & mono(28) + 17._dp/2._dp*mono(29) - 3*mono(30) - 16*mono(31) + 4*mono(32) - 8*mono(42) + 28*mono(43) - 43._dp/ &
      & 2._dp*mono(44) + 5._dp/2._dp*mono(57) - 3*mono(58)) + logeval(3)*(2*mono(2) - 3*mono(14) + 5*mono(15) - &
      &  27._dp/2._dp*mono(16) + 20*mono(17) - 8*mono(18) - 9*mono(28) + 21._dp/2._dp*mono(29) + 4*mono(31) - 4* &
      & mono(32) - 13*mono(42) + 26*mono(43) - 23._dp/2._dp*mono(44) - 3*mono(56) + 13._dp/2._dp*mono(57) - 3* &
      & mono(58))) + g4eval(43)*(-2*mono(2) - 3*mono(14) + 5*mono(15) + 5._dp/2._dp*mono(16) - 6*mono(17) - 17* &
      & mono(28) + 93._dp/2._dp*mono(29) - 46*mono(30) + 12*mono(31) - 6*mono(43) + 3._dp/2._dp*mono(44) - 4* &
      & mono(56) + 9._dp/2._dp*mono(57) - 2*mono(58)) + g3eval(16)*logeval(6)*(-2*mono(2) - 3*mono(14) + 5*mono(15) + &
      &  5._dp/2._dp*mono(16) - 6*mono(17) - 17*mono(28) + 93._dp/2._dp*mono(29) - 46*mono(30) + 12*mono(31) - 6* &
      & mono(43) + 3._dp/2._dp*mono(44) - 4*mono(56) + 9._dp/2._dp*mono(57) - 2*mono(58)) + g4eval(14)*(-6*mono(2) + &
      &  5*mono(14) + 21*mono(15) - 83._dp/2._dp*mono(16) + 26*mono(17) - 8*mono(18) + 23*mono(28) - 61._dp/2._dp* &
      & mono(29) + 27*mono(30) - 8*mono(31) - 4*mono(32) + 2*mono(42) + 20*mono(43) - 29._dp/2._dp*mono(44) + 6* &
      & mono(56) - 9._dp/2._dp*mono(57) + mono(58)) + g4eval(19)*(-6*mono(2) + 7*mono(14) + 7*mono(15) - 9._dp/2._dp* &
      & mono(16) - 6*mono(17) + 13*mono(28) + 59._dp/2._dp*mono(29) - 44*mono(30) + 12*mono(31) + 30*mono(42) - 30* &
      & mono(43) + 21._dp/2._dp*mono(44) + 6*mono(56) - 9._dp/2._dp*mono(57) + 2*mono(58)) + g3eval(6)*(logeval(6)*(- &
      & 2*mono(2) + mono(14) + 13*mono(15) - 63._dp/2._dp*mono(16) + 26*mono(17) - 8*mono(18) + 11*mono(28) - 63._dp/ &
      & 2._dp*mono(29) + 34*mono(30) - 8*mono(31) - 4*mono(32) - 10*mono(42) + 26*mono(43) - 29._dp/2._dp*mono(44) + &
      &  2*mono(56) - 3._dp/2._dp*mono(57)) + logeval(5)*(2*mono(2) - mono(14) - 13*mono(15) + 63._dp/2._dp*mono(16) - &
      &  26*mono(17) + 8*mono(18) - 11*mono(28) + 63._dp/2._dp*mono(29) - 34*mono(30) + 8*mono(31) + 4*mono(32) + 10* &
      & mono(42) - 26*mono(43) + 29._dp/2._dp*mono(44) - 2*mono(56) + 3._dp/2._dp*mono(57)) + logeval(1)*(6*mono(2) - &
      &  mono(14) - 21*mono(15) + 67._dp/2._dp*mono(16) - 20*mono(17) + 8*mono(18) - 3*mono(28) - 25._dp/2._dp* &
      & mono(29) + 14*mono(30) - 4*mono(31) + 4*mono(32) + mono(42) - 14*mono(43) + 23._dp/2._dp*mono(44) - mono(56) - &
      &  1._dp/2._dp*mono(57) + mono(58))) + g2eval(4)*(logeval(5)**2*(-mono(2) - 3._dp/2._dp*mono(14) + 5._dp/2._dp* &
      & mono(15) + 17._dp/4._dp*mono(16) - 10*mono(17) + 4*mono(18) - 9._dp/2._dp*mono(28) + 39._dp/4._dp*mono(29) - &
      &  15._dp/2._dp*mono(30) - 2*mono(31) + 2*mono(32) - 5._dp/2._dp*mono(42) + 2*mono(43) - 7._dp/4._dp*mono(44) - &
      &  3._dp/2._dp*mono(56) + 7._dp/4._dp*mono(57) - mono(58)) + g3eval(5)*(4*mono(2) + 2*mono(14) - 10*mono(15) - &
      &  3*mono(16) + 20*mono(17) - 8*mono(18) + 6*mono(28) - 23*mono(29) + 20*mono(30) + 4*mono(31) - 4*mono(32) + 2* &
      & mono(42) - 4*mono(43) + 5*mono(44) + 2*mono(56) - 3*mono(57) + 2*mono(58))) + logeval(5)*(mono(2)*(-6* &
      & g3eval(10)*mono(14) + (-8*g3eval(8) + 8*g3eval(11))*mono(2)*mono(14) + mono(14)*(8*g2eval(2) + g3eval(8)*(-8 - &
      &  4*mono(15) - 4*mono(16) - 4*mono(28)) + g3eval(11)*(8 + 4*mono(15) + 4*mono(16) + 4*mono(28)))) + mono(14)* &
      & (g3eval(8)*(-4*mono(15) - 4*mono(16) - 4*mono(28)) + g3eval(11)*(4*mono(15) + 4*mono(16) + 4*mono(28)) + &
      &  mono(14)*(-6*g2eval(2) - g2eval(5)*mono(14) + g2eval(5)*(-3._dp/2._dp - 21._dp/2._dp*mono(15) + 6*mono(16) - &
      &  6*mono(28) + 3*mono(29))) + g2eval(5)*(-1._dp/2._dp + 3*mono(16) - 3*mono(28) + 3._dp/2._dp*mono(29) + &
      &  mono(15)*(-5 + 11._dp/2._dp*mono(15) - 3*mono(16) + 3*mono(28) - 3._dp/2._dp*mono(29))) + g2eval(2)*(1 + 10* &
      & mono(15) - 10*mono(16) + 8*mono(17) - 4*mono(28) + 4*mono(29) + mono(30))) + g3eval(10)*mono(14)*(8*mono(14) - &
      &  23*mono(15) + 12*mono(16) - 9*mono(28) + 9*mono(29) + mono(42)) + logeval(6)**2*(17._dp/2._dp*mono(2)* &
      & mono(14) - 10*mono(3)*mono(14) + 4*mono(4)*mono(14) + mono(14)*(1 + 3*mono(14) - mono(15) - 1._dp/2._dp* &
      & mono(16) - 2*mono(17) + 2*mono(18) + 5*mono(28) - 7*mono(29) + 7._dp/2._dp*mono(30) + mono(42) - mono(43) + &
      &  1._dp/2._dp*mono(44))) + g3eval(18)*(8*mono(15) + 6*mono(16) - 8*mono(28) + 36*mono(29) - 12*mono(30) + 9* &
      & mono(42) - 3*mono(43) - mono(56) + mono(57)) + g3eval(16)*(2*mono(2) + 3*mono(14) - 5*mono(15) - 5._dp/2._dp* &
      & mono(16) + 6*mono(17) + 17*mono(28) - 93._dp/2._dp*mono(29) + 46*mono(30) - 12*mono(31) + 6*mono(43) - 3._dp/ &
      & 2._dp*mono(44) + 4*mono(56) - 9._dp/2._dp*mono(57) + 2*mono(58))) + logeval(3)*(logeval(6)**2*(mono(2) + &
      &  1._dp/2._dp*mono(14) - 3._dp/2._dp*mono(15) - 19._dp/4._dp*mono(16) + 10*mono(17) - 4*mono(18) + 3._dp/2._dp* &
      & mono(28) - 27._dp/4._dp*mono(29) + 6*mono(30) + 2*mono(31) - 2*mono(32) - 1._dp/2._dp*mono(42) + mono(43) + &
      &  1._dp/4._dp*mono(44) + 1._dp/2._dp*mono(56) - 3._dp/4._dp*mono(57) + 1._dp/2._dp*mono(58)) + logeval(5)* &
      & (logeval(6)*(-2*mono(2) - mono(14) + 3*mono(15) + 19._dp/2._dp*mono(16) - 20*mono(17) + 8*mono(18) - 3* &
      & mono(28) + 27._dp/2._dp*mono(29) - 12*mono(30) - 4*mono(31) + 4*mono(32) + mono(42) - 2*mono(43) - 1._dp/ &
      & 2._dp*mono(44) - mono(56) + 3._dp/2._dp*mono(57) - mono(58)) + logeval(5)*(mono(2) + 3._dp/2._dp*mono(14) - &
      &  5._dp/2._dp*mono(15) - 17._dp/4._dp*mono(16) + 10*mono(17) - 4*mono(18) + 9._dp/2._dp*mono(28) - 39._dp/ &
      & 4._dp*mono(29) + 15._dp/2._dp*mono(30) + 2*mono(31) - 2*mono(32) + 5._dp/2._dp*mono(42) - 2*mono(43) + 7._dp/ &
      & 4._dp*mono(44) + 3._dp/2._dp*mono(56) - 7._dp/4._dp*mono(57) + mono(58)))) + logeval(1)*(logeval(5)* &
      & logeval(6)*(-17*mono(2)*mono(14) + 20*mono(3)*mono(14) - 8*mono(4)*mono(14) + mono(14)*(-2 - 6*mono(14) + 2* &
      & mono(15) + mono(16) + 4*mono(17) - 4*mono(18) - 10*mono(28) + 14*mono(29) - 7*mono(30) - 2*mono(42) + 2* &
      & mono(43) - mono(44))) + logeval(6)**2*(17._dp/2._dp*mono(2)*mono(14) - 10*mono(3)*mono(14) + 4*mono(4)* &
      & mono(14) + mono(14)*(1 + 3*mono(14) - mono(15) - 1._dp/2._dp*mono(16) - 2*mono(17) + 2*mono(18) + 5*mono(28) - &
      &  7*mono(29) + 7._dp/2._dp*mono(30) + mono(42) - mono(43) + 1._dp/2._dp*mono(44))) + logeval(3)*(logeval(5)*(- &
      & 2*mono(2) + mono(14) + 9*mono(15) - 43._dp/2._dp*mono(16) + 20*mono(17) - 8*mono(18) + 3*mono(28) - 1._dp/ &
      & 2._dp*mono(29) - mono(30) + 4*mono(31) - 4*mono(32) - mono(42) + 8*mono(43) - 11._dp/2._dp*mono(44) + &
      &  mono(56) - 1._dp/2._dp*mono(57)) + logeval(6)*(2*mono(2) - mono(14) - 9*mono(15) + 43._dp/2._dp*mono(16) - &
      &  20*mono(17) + 8*mono(18) - 3*mono(28) + 1._dp/2._dp*mono(29) + mono(30) - 4*mono(31) + 4*mono(32) + &
      &  mono(42) - 8*mono(43) + 11._dp/2._dp*mono(44) - mono(56) + 1._dp/2._dp*mono(57))) + logeval(1)*(logeval(5)* &
      & (mono(14)*(2*mono(15) + 2*mono(16) + 2*mono(28)) + mono(2)*(4*mono(2)*mono(14) + mono(14)*(4 + 2*mono(15) + 2* &
      & mono(16) + 2*mono(28)))) + logeval(6)*(-15._dp/2._dp*mono(2)*mono(14) + 10*mono(3)*mono(14) - 4*mono(4)* &
      & mono(14) + mono(14)*(1 + 3*mono(14) - 5*mono(15) + 7._dp/2._dp*mono(16) + 2*mono(17) - 2*mono(18) + mono(28) + &
      &  mono(29) - 1._dp/2._dp*mono(30) + mono(42) - mono(43) + 1._dp/2._dp*mono(44))) + logeval(1)*(29._dp/12._dp* &
      & mono(2)*mono(14) - 10._dp/3._dp*mono(3)*mono(14) + 4._dp/3._dp*mono(4)*mono(14) + mono(14)*(-1._dp/2._dp - &
      &  3._dp/2._dp*mono(14) + 13._dp/6._dp*mono(15) - 17._dp/12._dp*mono(16) - 2._dp/3._dp*mono(17) + 2._dp/3._dp* &
      & mono(18) - 5._dp/6._dp*mono(28) + 1._dp/6._dp*mono(29) - 1._dp/12._dp*mono(30) - 1._dp/2._dp*mono(42) + 1._dp/ &
      & 2._dp*mono(43) - 1._dp/4._dp*mono(44))) + logeval(3)*(-3*mono(2) + 1._dp/2._dp*mono(14) + 21._dp/2._dp* &
      & mono(15) - 67._dp/4._dp*mono(16) + 10*mono(17) - 4*mono(18) + 3._dp/2._dp*mono(28) + 25._dp/4._dp*mono(29) - &
      &  7*mono(30) + 2*mono(31) - 2*mono(32) - 1._dp/2._dp*mono(42) + 7*mono(43) - 23._dp/4._dp*mono(44) + 1._dp/ &
      & 2._dp*mono(56) + 1._dp/4._dp*mono(57) - 1._dp/2._dp*mono(58)))) + g3eval(5)*(logeval(6)*(mono(2)*(-8*mono(2)* &
      & mono(14) + mono(14)*(-8 - 4*mono(15) - 4*mono(16) - 4*mono(28))) + mono(14)*(-4*mono(15) - 4*mono(16) - 4* &
      & mono(28))) + logeval(5)*(7*mono(2)*mono(14) - 14*mono(3)*mono(14) + 8*mono(4)*mono(14) + mono(14)*(2 + 14* &
      & mono(14) - 33*mono(15) + 34*mono(16) - 16*mono(17) + 4*mono(18) + mono(28) + 4*mono(29) - 2*mono(30) + 3* &
      & mono(42) - 3*mono(43) + mono(44))) + logeval(1)*(17*mono(2)*mono(14) - 20*mono(3)*mono(14) + 8*mono(4)* &
      & mono(14) + mono(14)*(2 + 6*mono(14) - 2*mono(15) - mono(16) - 4*mono(17) + 4*mono(18) + 10*mono(28) - 14* &
      & mono(29) + 7*mono(30) + 2*mono(42) - 2*mono(43) + mono(44))) + inv(5)**2*(-12*mono(3) + 36*mono(4) - 36* &
      & mono(5) + 12*mono(6) - 71._dp/6._dp*mono(16) + 64._dp/3._dp*mono(17) + 67._dp/3._dp*mono(18) - 49*mono(19) + &
      &  20*mono(20) + 28._dp/3._dp*mono(29) - 269._dp/6._dp*mono(30) + 356._dp/3._dp*mono(31) - 77*mono(32) + 8* &
      & mono(34) + 26._dp/3._dp*mono(42) - 59._dp/3._dp*mono(43) + 263._dp/6._dp*mono(44) + 50*mono(45) - 141._dp/ &
      & 2._dp*mono(46) + 16*mono(47) + 8*mono(56) - 9*mono(57) + 517._dp/6._dp*mono(58) - 194._dp/3._dp*mono(59) + &
      &  47._dp/6._dp*mono(60) + 5._dp/2._dp*mono(69) + 94._dp/3._dp*mono(70) - 61._dp/3._dp*mono(71) + 2._dp/3._dp* &
      & mono(72) + 37._dp/6._dp*mono(83) - 11._dp/3._dp*mono(84) + 1._dp/3._dp*mono(85))) + inv(3)*(g3eval(18)*inv(5)* &
      & (-12*mono(3) + 36*mono(4) - 36*mono(5) + 12*mono(6) - mono(16) - 14*mono(17) + 101._dp/2._dp*mono(18) - 54* &
      & mono(19) + 20*mono(20) + 13*mono(29) - 51*mono(30) + 157._dp/2._dp*mono(31) - 89._dp/2._dp*mono(32) + 10* &
      & mono(33) + 4*mono(42) - 39._dp/2._dp*mono(44) + 95._dp/2._dp*mono(45) - 19*mono(46) - 4*mono(47) + 8* &
      & mono(56) - 31._dp/2._dp*mono(57) + 51._dp/2._dp*mono(58) - 4*mono(59) - 8*mono(60) + 4*mono(69) - 5._dp/2._dp* &
      & mono(70) + 3*mono(71) - 3*mono(72)) + logeval(1)*(logeval(6)*(25._dp/3._dp*inv(5)*mono(2)*mono(14) + inv(5)*(- &
      & 37._dp/3._dp*mono(3)*mono(14) + 50._dp/3._dp*mono(4)*mono(14) - 8*mono(5)*mono(14) + mono(14)*(34._dp/3._dp* &
      & mono(15) - 4._dp/3._dp*mono(16) + 50._dp/3._dp*mono(17) - 19*mono(18) + 18*mono(19) - 8*mono(20) + 2* &
      & mono(28) + 19*mono(29) + 2*mono(30) - 21*mono(31) + 37*mono(32) - 15*mono(33) + 4*mono(42) + 10*mono(43) - &
      &  62._dp/3._dp*mono(44) + 95._dp/3._dp*mono(45) - 37._dp/3._dp*mono(46) + 2*mono(56) - 20._dp/3._dp*mono(57) + &
      &  35._dp/3._dp*mono(58) - 16._dp/3._dp*mono(59) - mono(60) - mono(72)))) + inv(5)*logeval(1)*(7*mono(3) - 19* &
      & mono(4) + 18*mono(5) - 6*mono(6) - 11._dp/6._dp*mono(16) + 139._dp/12._dp*mono(17) - 793._dp/24._dp*mono(18) + &
      &  31*mono(19) - 10*mono(20) - 37._dp/3._dp*mono(29) + 217._dp/12._dp*mono(30) - 451._dp/24._dp*mono(31) + &
      &  23._dp/8._dp*mono(32) + mono(33) - 3*mono(42) - 41._dp/2._dp*mono(43) + 133._dp/4._dp*mono(44) - 143._dp/ &
      & 8._dp*mono(45) - 113._dp/8._dp*mono(46) + 17._dp/2._dp*mono(47) - 6*mono(56) - 5*mono(57) + 311._dp/12._dp* &
      & mono(58) - 841._dp/24._dp*mono(59) + 263._dp/24._dp*mono(60) - 3*mono(69) + 23._dp/3._dp*mono(70) - 113._dp/ &
      & 12._dp*mono(71) + 59._dp/24._dp*mono(72)) + logeval(5)*(-(inv(5)*mono(2)*mono(14)) + inv(5)*(7*mono(3)* &
      & mono(14) - 14*mono(4)*mono(14) + 8*mono(5)*mono(14) + mono(14)*(-4*mono(15) + 18*mono(16) - 30*mono(17) + 27* &
      & mono(18) - 18*mono(19) + 8*mono(20) - 2*mono(28) + 3*mono(29) + 4*mono(30) + 13*mono(31) - 29*mono(32) + 15* &
      & mono(33) - 4*mono(42) + 12*mono(43) + 12*mono(44) - 29*mono(45) + 15*mono(46) - 2*mono(56) + 14*mono(57) - 17* &
      & mono(58) + 8*mono(59) + mono(60) + mono(72))))) + inv(5)**2*(-28._dp/3._dp*g3eval(10)*mono(3)*mono(14) + &
      &  g3eval(10)*(22._dp/3._dp*mono(4)*mono(14) + 37._dp/3._dp*mono(5)*mono(14) - 15*mono(6)*mono(14) + mono(14)*(- &
      & 50._dp/3._dp*mono(16) + 20._dp/3._dp*mono(17) - 7._dp/3._dp*mono(18) + 22*mono(19) - 42*mono(20) + 8* &
      & mono(21) - 35._dp/6._dp*mono(29) - 14._dp/3._dp*mono(30) - 349._dp/6._dp*mono(31) + 73*mono(32) - 66* &
      & mono(33) + 10*mono(34) + 2*mono(42) - 5._dp/2._dp*mono(43) - 58*mono(44) + 7._dp/6._dp*mono(45) + 37._dp/ &
      & 3._dp*mono(46) - 35._dp/3._dp*mono(47) + 4*mono(56) - 35._dp/2._dp*mono(57) - 161._dp/3._dp*mono(58) + &
      &  343._dp/6._dp*mono(59) - 67._dp/3._dp*mono(60) - mono(61) + 2*mono(69) - 143._dp/6._dp*mono(70) + 70._dp/ &
      & 3._dp*mono(71) - 55._dp/6._dp*mono(72) - 2*mono(73) - mono(86)))) + inv(5)*logeval(6)**2*(-6*mono(3) + 18* &
      & mono(4) - 18*mono(5) + 6*mono(6) + 49._dp/12._dp*mono(16) - 3*mono(17) + 109._dp/4._dp*mono(18) - 61._dp/ &
      & 2._dp*mono(19) + 10*mono(20) + 127._dp/12._dp*mono(29) + 5._dp/4._dp*mono(30) + 125._dp/4._dp*mono(31) + &
      &  23._dp/4._dp*mono(32) - 25*mono(33) + 8*mono(34) + mono(42) + 89._dp/4._dp*mono(43) + 19._dp/4._dp*mono(44) + &
      &  231._dp/4._dp*mono(45) - 179._dp/4._dp*mono(46) + 8*mono(47) + 2*mono(56) + 67._dp/4._dp*mono(57) + 325._dp/ &
      & 12._dp*mono(58) - 51._dp/4._dp*mono(59) + 5._dp/4._dp*mono(60) + mono(69) + 115._dp/12._dp*mono(70) - 5._dp/ &
      & 2._dp*mono(71) + 5._dp/4._dp*mono(72) + 1._dp/2._dp*mono(73) + 1._dp/2._dp*mono(86)) + zeta2*inv(5)**2*(22* &
      & mono(4) - 70*mono(5) + 72*mono(6) - 24*mono(7) + 26*mono(17) - 187._dp/3._dp*mono(18) - 83._dp/6._dp* &
      & mono(19) + 84*mono(20) - 40*mono(21) - 9*mono(30) + 175._dp/3._dp*mono(31) - 614._dp/3._dp*mono(32) + 325._dp/ &
      & 2._dp*mono(33) - 30*mono(34) - 8*mono(35) - 14*mono(43) + 134._dp/3._dp*mono(44) - 635._dp/6._dp*mono(45) - &
      &  44*mono(46) + 125._dp/2._dp*mono(47) - 5*mono(48) - 2*mono(56) - 5*mono(57) + 15*mono(58) - 283._dp/2._dp* &
      & mono(59) + 152._dp/3._dp*mono(60) + 127._dp/6._dp*mono(61) - 4*mono(69) + 10*mono(70) - 55*mono(71) - 37._dp/ &
      & 6._dp*mono(72) + 73._dp/3._dp*mono(73) - 2*mono(83) - 2*mono(84) - 28._dp/3._dp*mono(85) + 43._dp/6._dp* &
      & mono(86)) + g2eval(4)*(inv(5)**2*logeval(5)*(12*mono(4) - 36*mono(5) + 36*mono(6) - 12*mono(7) + 34._dp/3._dp* &
      & mono(17) - 55._dp/3._dp*mono(18) - 100._dp/3._dp*mono(19) + 57*mono(20) - 20*mono(21) - 43._dp/3._dp* &
      & mono(30) + 127._dp/3._dp*mono(31) - 338._dp/3._dp*mono(32) + 64*mono(33) + 12*mono(34) - 8*mono(35) - 103._dp/ &
      & 6._dp*mono(43) - 4._dp/3._dp*mono(44) - 7._dp/3._dp*mono(45) - 76*mono(46) + 151._dp/2._dp*mono(47) - 12* &
      & mono(48) - 4*mono(56) - 63._dp/2._dp*mono(57) + 30*mono(58) - 197._dp/3._dp*mono(59) + 116._dp/3._dp* &
      & mono(60) - 5._dp/6._dp*mono(61) - 8*mono(69) - 10*mono(70) + 5._dp/3._dp*mono(71) - 8._dp/3._dp*mono(72) + &
      &  7._dp/3._dp*mono(73) - 4*mono(83) + 4._dp/3._dp*mono(84) - 1._dp/3._dp*mono(85) - 1._dp/3._dp*mono(86)) + &
      &  inv(5)**2*logeval(6)*(-12*mono(4) + 36*mono(5) - 36*mono(6) + 12*mono(7) - 23._dp/3._dp*mono(17) + 44._dp/ &
      & 3._dp*mono(18) + 211._dp/6._dp*mono(19) - 57*mono(20) + 20*mono(21) + 65._dp/3._dp*mono(30) - 116._dp/3._dp* &
      & mono(31) + 316._dp/3._dp*mono(32) - 117._dp/2._dp*mono(33) - 12*mono(34) + 8*mono(35) + 125._dp/6._dp* &
      & mono(43) + 59._dp/3._dp*mono(44) - 41._dp/6._dp*mono(45) + 76*mono(46) - 70*mono(47) + 12*mono(48) + 4* &
      & mono(56) + 85._dp/2._dp*mono(57) - 19*mono(58) + 317._dp/6._dp*mono(59) - 94._dp/3._dp*mono(60) + 8._dp/3._dp* &
      & mono(61) + 8*mono(69) + 21*mono(70) - 16._dp/3._dp*mono(71) + 5._dp/6._dp*mono(72) + 4._dp/3._dp*mono(73) + 4* &
      & mono(83) + 7._dp/3._dp*mono(84) - 10._dp/3._dp*mono(85) + 13._dp/6._dp*mono(86))) + logeval(5)*(inv(5)* &
      & logeval(6)*(12*mono(3) - 36*mono(4) + 36*mono(5) - 12*mono(6) - 9._dp/2._dp*mono(16) + 29._dp/3._dp*mono(17) - &
      &  169._dp/3._dp*mono(18) + 61*mono(19) - 20*mono(20) - 35._dp/2._dp*mono(29) + 73._dp/6._dp*mono(30) - 160._dp/ &
      & 3._dp*mono(31) - 17*mono(32) + 50*mono(33) - 16*mono(34) - 2*mono(42) - 67._dp/2._dp*mono(43) + 25._dp/2._dp* &
      & mono(44) - 110*mono(45) + 84*mono(46) - 16*mono(47) - 4*mono(56) - 45._dp/2._dp*mono(57) - 79._dp/2._dp* &
      & mono(58) + 71._dp/3._dp*mono(59) - 13._dp/3._dp*mono(60) - 2*mono(69) - 31._dp/2._dp*mono(70) + 26._dp/3._dp* &
      & mono(71) - 13._dp/3._dp*mono(72) - mono(73) - mono(86)) + inv(5)**2*logeval(5)*(1._dp/3._dp*mono(3)*mono(14) + &
      &  5._dp/2._dp*mono(4)*mono(14) - mono(5)*mono(14) + mono(14)*(8._dp/3._dp*mono(16) + 6*mono(17) - 9._dp/2._dp* &
      & mono(18) + 33._dp/2._dp*mono(19) - 15*mono(20) + 4*mono(21) + 43._dp/12._dp*mono(29) + 19._dp/2._dp*mono(30) - &
      &  7*mono(31) + 77._dp/2._dp*mono(32) - 127._dp/4._dp*mono(33) + 8*mono(34) + mono(42) + 37._dp/4._dp*mono(43) - &
      &  3._dp/2._dp*mono(44) + 179._dp/6._dp*mono(45) - 43._dp/2._dp*mono(46) + 25._dp/4._dp*mono(47) + 2*mono(56) + &
      &  11._dp/2._dp*mono(57) + 49._dp/6._dp*mono(58) - 6*mono(59) + 4*mono(60) + 1._dp/2._dp*mono(61) + mono(69) + &
      &  17._dp/6._dp*mono(70) - 5._dp/2._dp*mono(71) + 2*mono(72) + mono(73) + 1._dp/2._dp*mono(86))))))))))) + Cf_col* &
      & (inv(4)*((-4._dp*LL*nn_f*tr_col/3._dp*inv(5)**2 - 4._dp*LL*nn_h*tr_col/3._dp*inv(5)**2)*mono(2) + 8._dp*nn_f*tr_col*zeta2/3._dp* &
      & mono(14) + mono(1)*(1._dp*LL**2*nn_f*tr_col/3._dp*mono(14) + 2._dp*LL**2*nn_h*tr_col/3._dp*mono(14) - 4._dp*nn_f*tr_col*zeta2/ &
      & 3._dp*mono(14) + logeval(3)*(-4._dp*LL*nn_f*tr_col/3._dp*mono(14) - 4._dp*LL*nn_h*tr_col/3._dp*mono(14) + 4._dp*nn_f*tr_col/ &
      & 3._dp*logeval(3)*mono(14) + 4._dp*nn_h*tr_col/3._dp*logeval(5)*mono(14)) + inv(3)*(4._dp*nn_f*tr_col/3._dp*g3eval(5)* &
      & mono(14) + 4._dp*nn_f*tr_col/3._dp*g3eval(6)*mono(14) - 8._dp*nn_f*tr_col/3._dp*g3eval(15)*mono(14) + 8._dp*nn_f*tr_col/3._dp* &
      & g3eval(16)*mono(14) + logeval(6)*(4._dp*LL*nn_f*tr_col/3._dp*mono(14) + 4._dp*LL*nn_h*tr_col/3._dp*mono(14)) + nn_f*tr_col*(- &
      & 8._dp/3._dp*g3eval(10)*mono(14) + 4._dp/3._dp*g3eval(12)*mono(14)) + logeval(3)*(4._dp*nn_f*tr_col/3._dp*logeval(5)* &
      & mono(14) - 4*nn_f*tr_col*logeval(6)*mono(14)) + logeval(1)*(-8._dp*LL*nn_f*tr_col/3._dp*mono(14) - 4._dp*LL*nn_h*tr_col/3._dp* &
      & mono(14) - 5._dp*nn_f*tr_col/3._dp*logeval(1)*mono(14) + 4*nn_f*tr_col*logeval(3)*mono(14) + 4._dp*nn_h*tr_col/3._dp*logeval(5)* &
      & mono(14) + 8._dp*nn_f*tr_col/3._dp*logeval(6)*mono(14)) + logeval(5)*(4._dp*LL*nn_h*tr_col/3._dp*mono(14) + logeval(6)*(- &
      & 4._dp*nn_f*tr_col/3._dp*mono(14) - 4._dp*nn_h*tr_col/3._dp*mono(14))) + g2eval(4)*(-4._dp*LL*nn_f*tr_col/3._dp*mono(14) - 4._dp* &
      & LL*nn_h*tr_col/3._dp*mono(14) + 8._dp*nn_f*tr_col/3._dp*logeval(6)*mono(14) + logeval(5)*(-4._dp*nn_f*tr_col/3._dp*mono(14) + &
      &  4._dp*nn_h*tr_col/3._dp*mono(14))))) + logeval(5)*(4._dp*nn_h*tr_col/3._dp*inv(5)**2*mono(2) + nn_h*tr_col*inv(5)**2*(-4._dp/ &
      & 3._dp*mono(3) + 5._dp/3._dp*mono(15) - 2._dp/3._dp*mono(17) + 10._dp/3._dp*mono(29) - 4._dp/3._dp*mono(30) + &
      &  4._dp/3._dp*mono(42) - 1._dp/3._dp*mono(43))) + LL*tr_col*(-4._dp*LL*nn_h/3._dp*mono(14) + nn_h*inv(5)**2*(4._dp/ &
      & 3._dp*mono(3) - 5._dp/3._dp*mono(15) + 2._dp/3._dp*mono(17) - 10._dp/3._dp*mono(29) + 4._dp/3._dp*mono(30) - &
      &  4._dp/3._dp*mono(42) + 1._dp/3._dp*mono(43))) + LL*nn_f*tr_col*(-2._dp*LL/3._dp*mono(14) + inv(5)**2*(4._dp/3._dp* &
      & mono(3) - 5._dp/3._dp*mono(15) - 20._dp/9._dp*mono(16) + 28._dp/9._dp*mono(17) - 70._dp/9._dp*mono(29) + &
      &  56._dp/9._dp*mono(30) - 32._dp/9._dp*mono(42) + 25._dp/9._dp*mono(43))) + logeval(3)*(8._dp*nn_f*tr_col/3._dp* &
      & inv(5)**2*mono(2) + 8._dp*LL*nn_h*tr_col/3._dp*mono(14) - 8._dp*nn_f*tr_col/3._dp*logeval(3)*mono(14) - 8._dp*nn_h*tr_col/3._dp* &
      & logeval(5)*mono(14) + nn_f*tr_col*(8._dp*LL/3._dp*mono(14) + inv(5)**2*(-8._dp/3._dp*mono(3) + 10._dp/3._dp* &
      & mono(15) + 40._dp/9._dp*mono(16) - 56._dp/9._dp*mono(17) + 140._dp/9._dp*mono(29) - 112._dp/9._dp*mono(30) + &
      &  64._dp/9._dp*mono(42) - 50._dp/9._dp*mono(43)))) + inv(3)*(nn_f*tr_col*mono(2)*(4._dp/3._dp*g3eval(10)*mono(14) - &
      &  2._dp/3._dp*g3eval(12)*mono(14)) + g3eval(16)*(-8._dp*nn_f*tr_col/3._dp*mono(14) - 4._dp*nn_f*tr_col/3._dp*mono(2)* &
      & mono(14)) + g3eval(5)*(-4._dp*nn_f*tr_col/3._dp*mono(14) - 2._dp*nn_f*tr_col/3._dp*mono(2)*mono(14)) + g3eval(6)*(-4._dp* &
      & nn_f*tr_col/3._dp*mono(14) - 2._dp*nn_f*tr_col/3._dp*mono(2)*mono(14)) + g3eval(15)*(8._dp*nn_f*tr_col/3._dp*mono(14) + 4._dp* &
      & nn_f*tr_col/3._dp*mono(2)*mono(14)) + logeval(6)*(4._dp*LL*nn_f*tr_col/3._dp*mono(14) + 4._dp*LL*nn_h*tr_col/3._dp*mono(14) - &
      &  8._dp*nn_f*tr_col/3._dp*logeval(6)*mono(14) + mono(2)*(-2._dp*LL*nn_f*tr_col/3._dp*mono(14) - 2._dp*LL*nn_h*tr_col/3._dp* &
      & mono(14))) + logeval(3)*(logeval(6)*(-4._dp*nn_f*tr_col/3._dp*mono(14) + 2*nn_f*tr_col*mono(2)*mono(14)) + logeval(5)* &
      & (4._dp*nn_f*tr_col/3._dp*mono(14) - 2._dp*nn_f*tr_col/3._dp*mono(2)*mono(14))) + logeval(1)*(8._dp*LL*nn_f*tr_col/3._dp* &
      & mono(14) + 4._dp*LL*nn_h*tr_col/3._dp*mono(14) + mono(2)*(4._dp*LL*nn_f*tr_col/3._dp*mono(14) + 2._dp*LL*nn_h*tr_col/3._dp* &
      & mono(14)) + logeval(3)*(-4*nn_f*tr_col*mono(14) - 2*nn_f*tr_col*mono(2)*mono(14)) + logeval(6)*(-8._dp*nn_f*tr_col/3._dp* &
      & mono(14) - 4._dp*nn_f*tr_col/3._dp*mono(2)*mono(14)) + logeval(5)*(-4._dp*nn_h*tr_col/3._dp*mono(14) - 2._dp*nn_h*tr_col/3._dp* &
      & mono(2)*mono(14)) + logeval(1)*(5._dp*nn_f*tr_col/3._dp*mono(14) + 5._dp*nn_f*tr_col/6._dp*mono(2)*mono(14))) + g2eval(4)* &
      & (4._dp*LL*nn_f*tr_col/3._dp*mono(14) + 4._dp*LL*nn_h*tr_col/3._dp*mono(14) + mono(2)*(2._dp*LL*nn_f*tr_col/3._dp*mono(14) + &
      &  2._dp*LL*nn_h*tr_col/3._dp*mono(14)) + logeval(6)*(-8._dp*nn_f*tr_col/3._dp*mono(14) - 4._dp*nn_f*tr_col/3._dp*mono(2)* &
      & mono(14)) + logeval(5)*(4._dp*nn_f*tr_col/3._dp*mono(14) - 4._dp*nn_h*tr_col/3._dp*mono(14) + mono(2)*(2._dp*nn_f*tr_col/3._dp* &
      & mono(14) - 2._dp*nn_h*tr_col/3._dp*mono(14)))) + logeval(5)*(-4._dp*LL*nn_f*tr_col/3._dp*mono(14) - 4._dp*LL*nn_h*tr_col/3._dp* &
      & mono(14) - 2._dp*LL*nn_h*tr_col/3._dp*mono(2)*mono(14) + logeval(5)*(-2._dp*nn_f*tr_col/3._dp*mono(14) + 4._dp*nn_h*tr_col/ &
      & 3._dp*mono(14)) + logeval(6)*(4*nn_f*tr_col*mono(14) - 4._dp*nn_h*tr_col/3._dp*mono(14) + mono(2)*(2._dp*nn_f*tr_col/3._dp* &
      & mono(14) + 2._dp*nn_h*tr_col/3._dp*mono(14)))) + nn_f*tr_col*(8._dp/3._dp*g3eval(10)*mono(14) - 4._dp/3._dp*g3eval(12)* &
      & mono(14) + inv(5)**2*(-38._dp/9._dp*mono(3) + 50._dp/9._dp*mono(4) - 143._dp/18._dp*mono(16) + 16._dp/27._dp* &
      & mono(17) + 169._dp/27._dp*mono(18) - 14._dp/3._dp*mono(29) - 361._dp/27._dp*mono(30) + 320._dp/27._dp* &
      & mono(31) - 2*mono(42) - 170._dp/27._dp*mono(43) + 245._dp/54._dp*mono(44)))) + inv(3)**2*inv(4)*(g2eval(4)*(- &
      & 4._dp*nn_f*tr_col/3._dp*mono(2) + nn_f*tr_col*(4._dp/3._dp*mono(3) + 41._dp/9._dp*mono(15) - 56._dp/9._dp*mono(16) + &
      &  40._dp/9._dp*mono(17) + 2*mono(28) + 23._dp/9._dp*mono(29) - 38._dp/9._dp*mono(30) + 28._dp/9._dp*mono(31) + &
      &  2._dp/3._dp*mono(44))) + nn_f*tr_col*inv(5)**2*logeval(5)*(-32._dp/9._dp*mono(3)*mono(14) + mono(14)*(-88._dp/ &
      & 9._dp*mono(16) - 8._dp/9._dp*mono(17) - 2._dp/3._dp*mono(18) - 77._dp/9._dp*mono(29) - 22._dp/9._dp*mono(30) - &
      &  mono(31) - 2._dp/3._dp*mono(32) - 2*mono(42) - 23._dp/9._dp*mono(43) + 2._dp/3._dp*mono(44) - 5._dp/3._dp* &
      & mono(45) - 2._dp/3._dp*mono(58))) + nn_f*tr_col*inv(5)**2*logeval(1)*(-8._dp/3._dp*mono(4) + 8._dp/3._dp*mono(5) + &
      &  5._dp/3._dp*mono(17) - 20._dp/3._dp*mono(18) + 23._dp/3._dp*mono(19) + 8*mono(30) - 11*mono(31) + 6* &
      & mono(32) + 5*mono(33) + mono(43) + 22._dp/3._dp*mono(44) - 31._dp/3._dp*mono(45) + 10*mono(46) - 2*mono(56) + &
      &  7*mono(57) - 20._dp/3._dp*mono(58) + 13._dp/3._dp*mono(59)) + nn_f*tr_col*inv(5)**2*logeval(6)*(4._dp/3._dp* &
      & mono(4) - 4._dp/3._dp*mono(5) + 47._dp/9._dp*mono(17) + 32._dp/9._dp*mono(18) - 40._dp/9._dp*mono(19) + &
      &  88._dp/9._dp*mono(30) + 31._dp/3._dp*mono(31) - 10._dp/3._dp*mono(32) - 28._dp/9._dp*mono(33) + 77._dp/9._dp* &
      & mono(43) + 6*mono(44) + 6*mono(45) - 50._dp/9._dp*mono(46) + 2*mono(56) + 23._dp/9._dp*mono(57) + 26._dp/ &
      & 9._dp*mono(58) - 10._dp/9._dp*mono(59) + 2._dp/3._dp*mono(71)))) + Cf_col*(g4eval(30)*inv(4)**2*(8*inv(3)* &
      & mono(1) + inv(3)*(-8*mono(2) + 12*mono(14) - 4*mono(15) - 2*mono(16) + 12*mono(28) - 10*mono(29) + 4* &
      & mono(30))) + inv(4)*(-3*LL*inv(5)**2*mono(2) - 10*LL*zeta2*mono(14) - 8*g3eval(4)*mono(14) - 6*LL*g3eval(5)* &
      & mono(14) - 4*LL*g3eval(6)*mono(14) + 8*logeval(1)*logeval(2)*mono(14) + mono(1)*(5*LL*zeta2*mono(14) + 1._dp* &
      & LL**2/2._dp*mono(14) + 4*g3eval(4)*mono(14) + 3*LL*g3eval(5)*mono(14) + 2*LL*g3eval(6)*mono(14) - 4* &
      & logeval(1)*logeval(2)*mono(14) + logeval(3)*(2*LL**2*mono(14) + logeval(3)*(-6*LL*mono(14) + 4*logeval(3)* &
      & mono(14))) + inv(3)*(4*LL*g3eval(15)*mono(14) - 4*LL*g3eval(16)*mono(14) - 4*LL*g3eval(18)*mono(14) + 16* &
      & g4eval(12)*mono(14) + 4*g3eval(5)*logeval(3)*mono(14) + LL*(6*g3eval(10)*mono(14) - 4*g3eval(12)*mono(14)) + &
      &  logeval(1)*(3*LL**2*mono(14) - 8*g3eval(4)*mono(14) + 4*LL*logeval(1)*mono(14) - 16*LL*logeval(3)*mono(14) - &
      &  6*LL*logeval(6)*mono(14)) + g2eval(4)*(4*LL*logeval(5)*mono(14) - 4*LL*logeval(6)*mono(14)) + logeval(6)*(16* &
      & g3eval(12)*mono(14) - 3*LL*logeval(6)*mono(14)) + logeval(3)*(-4*LL*logeval(5)*mono(14) + 12*LL*logeval(6)* &
      & mono(14)) + logeval(5)*(-12*g3eval(12)*mono(14) + 6*LL*logeval(6)*mono(14) - 2*logeval(5)*logeval(6)* &
      & mono(14)))) + LL*(-3*LL*mono(14) + inv(5)**2*(mono(3) - 11._dp/4._dp*mono(15) - 13*mono(16) + 17._dp/2._dp* &
      & mono(17) - 49._dp/2._dp*mono(29) + 16*mono(30) - 11*mono(42) + 31._dp/4._dp*mono(43))) + logeval(3)*(-4*LL* &
      & inv(5)**2*mono(2) + logeval(3)*(12*LL*mono(14) - 8*logeval(3)*mono(14)) + LL*(-4*LL*mono(14) + inv(5)**2*(4* &
      & mono(3) - 5*mono(15) + 2*mono(16) + 5*mono(17) - 6*mono(29) + 10*mono(30) - 2*mono(42) + 4*mono(43)))) + &
      &  inv(3)*(-16*g4eval(12)*mono(14) + LL*(-4*g3eval(10)*mono(14) + 4*g3eval(12)*mono(14)) + g3eval(5)*logeval(3)* &
      & (4*mono(14) - 2*mono(2)*mono(14)) + g3eval(15)*(-4*LL*mono(14) - 2*LL*mono(2)*mono(14)) + g3eval(16)*(4*LL* &
      & mono(14) + 2*LL*mono(2)*mono(14)) + g3eval(18)*(4*LL*mono(14) + 2*LL*mono(2)*mono(14)) + mono(2)*(-8* &
      & g4eval(12)*mono(14) + LL*(-3*g3eval(10)*mono(14) + 2*g3eval(12)*mono(14))) + logeval(3)*(logeval(6)*(4*LL* &
      & mono(14) - 6*LL*mono(2)*mono(14)) + logeval(5)*(-4*LL*mono(14) + 2*LL*mono(2)*mono(14))) + g2eval(4)*(6*LL* &
      & inv(5)**2*mono(2)*mono(14) + logeval(5)*(-4*LL*mono(14) - 2*LL*mono(2)*mono(14)) + logeval(6)*(4*LL*mono(14) + &
      &  2*LL*mono(2)*mono(14)) + LL*inv(5)**2*(-6*mono(3)*mono(14) + mono(4)*mono(14) + mono(14)*(10*mono(15) - 10* &
      & mono(16) + mono(17) + 3*mono(28) - 2*mono(29) - 2*mono(30) - mono(43)))) + logeval(6)*(-16*g3eval(12)* &
      & mono(14) + mono(2)*(-8*g3eval(12)*mono(14) + 6*LL*inv(5)**2*mono(14)) + logeval(6)*(2*LL*mono(14) + 3._dp*LL/ &
      & 2._dp*mono(2)*mono(14)) + LL*inv(5)**2*(2*mono(4)*mono(14) + mono(14)*(10*mono(15) + 2*mono(16) + 3*mono(17) + &
      &  3*mono(28) + 4*mono(29) - mono(30) - mono(43)))) + logeval(5)*(12*g3eval(12)*mono(14) + mono(2)*(6* &
      & g3eval(12)*mono(14) - 6*LL*inv(5)**2*mono(14)) + logeval(6)*(-4*LL*mono(14) - 3*LL*mono(2)*mono(14)) + &
      &  logeval(5)*(2*LL*mono(14) + 2*logeval(5)*mono(14) + logeval(6)*(-2*mono(14) + mono(2)*mono(14))) + LL* &
      & inv(5)**2*(6*mono(3)*mono(14) - 3*mono(4)*mono(14) + mono(14)*(-10*mono(15) + 10*mono(16) - 5*mono(17) - 3* &
      & mono(28) + 2*mono(29) + mono(43)))) + logeval(1)*(8*g3eval(4)*mono(14) + mono(2)*(-3._dp*LL**2/2._dp* &
      & mono(14) + 4*g3eval(4)*mono(14)) + logeval(1)*(-2*LL*mono(14) - 2*LL*mono(2)*mono(14)) + logeval(6)*(4*LL* &
      & mono(14) + 3*LL*mono(2)*mono(14)) + logeval(3)*(16*LL*mono(14) + 8*LL*mono(2)*mono(14)) + LL*(-2*LL*mono(14) + &
      &  inv(5)**2*(2*mono(3) - 2*mono(4) + 3*mono(16) + 7*mono(17) - 7*mono(18) + 2*mono(29) + 18*mono(30) - 14* &
      & mono(31) + 2*mono(42) + 7*mono(43) - 6*mono(44))))) + inv(4)*((-4*g4eval(28)*inv(3) + inv(3)*(4*g4eval(38) + &
      &  4*g4eval(41) + 4*g3eval(6)*logeval(3) + 2*logeval(1)*logeval(3)**2 + g3eval(15)*(4*logeval(5) - 4* &
      & logeval(6)) + logeval(3)**2*(2*logeval(5) - 2*logeval(6)) + g2eval(4)*(-4*logeval(5)*logeval(6) + 2* &
      & logeval(6)**2)))*mono(1) + g4eval(31)*(-8*inv(3)*mono(1) + inv(3)*(8*mono(2) - 12*mono(14) + 4*mono(15) + 2* &
      & mono(16) - 12*mono(28) + 10*mono(29) - 4*mono(30))) + g4eval(28)*inv(3)*(4*mono(2) - 14*mono(14) + 10* &
      & mono(15) - 3*mono(16) - 14*mono(28) + 13*mono(29) - 6*mono(30)) + inv(3)*(g4eval(41)*(-4*mono(2) + 2* &
      & mono(14) + 2*mono(15) - 3*mono(16) + 2*mono(28) - mono(29)) + g3eval(6)*logeval(3)*(-4*mono(2) + 2*mono(14) + &
      &  2*mono(15) - 3*mono(16) + 2*mono(28) - mono(29)) + logeval(1)*logeval(3)**2*(-2*mono(2) - 19*mono(14) + 21* &
      & mono(15) - 23._dp/2._dp*mono(16) - 19*mono(28) + 39._dp/2._dp*mono(29) - 10*mono(30)) + g4eval(38)*(-4* &
      & mono(2) - 6*mono(14) + 10*mono(15) - 7*mono(16) - 6*mono(28) + 7*mono(29) - 4*mono(30)) + g2eval(4)* &
      & (logeval(6)**2*(-2*mono(2) - 3*mono(14) + 5*mono(15) - 7._dp/2._dp*mono(16) - 3*mono(28) + 7._dp/2._dp* &
      & mono(29) - 2*mono(30)) + logeval(5)*logeval(6)*(4*mono(2) + 2*mono(14) - 6*mono(15) + 5*mono(16) + 2* &
      & mono(28) - 3*mono(29) + 2*mono(30))) + g3eval(15)*(logeval(5)*(-4*mono(2) - 2*mono(14) + 6*mono(15) - 5* &
      & mono(16) - 2*mono(28) + 3*mono(29) - 2*mono(30)) + logeval(6)*(4*mono(2) + 6*mono(14) - 10*mono(15) + 7* &
      & mono(16) + 6*mono(28) - 7*mono(29) + 4*mono(30))) + logeval(3)**2*(logeval(5)*(-2*mono(2) + 7*mono(14) + 7* &
      & mono(15) - 9._dp/2._dp*mono(16) + 7*mono(28) + 11._dp/2._dp*mono(29) - 3*mono(30)) + logeval(6)*(2*mono(2) - &
      &  7*mono(14) - 19*mono(15) + 21._dp/2._dp*mono(16) - 7*mono(28) - 35._dp/2._dp*mono(29) + 9*mono(30))) + &
      &  inv(5)**2*(13._dp/2._dp*mono(3) - 43._dp/2._dp*mono(4) + 24*mono(5) + 45._dp/8._dp*mono(16) - 81._dp/2._dp* &
      & mono(17) + 93._dp/2._dp*mono(18) - 9._dp/2._dp*mono(29) - 241._dp/8._dp*mono(30) + 55._dp/2._dp*mono(31) - 12* &
      & mono(32) - 9._dp/2._dp*mono(42) - 13*mono(43) + 15._dp/8._dp*mono(44) - 43._dp/2._dp*mono(45) - 9._dp/2._dp* &
      & mono(56) - 1._dp/2._dp*mono(57) - 83._dp/8._dp*mono(58))) + inv(5)**3*logeval(3)*(6*mono(3) - 6*mono(4) + 4* &
      & mono(5) + 31._dp/2._dp*mono(16) - 35._dp/2._dp*mono(17) + 61._dp/2._dp*mono(18) - 8*mono(19) + 13*mono(29) - &
      &  35._dp/2._dp*mono(30) + 82*mono(31) - 71._dp/2._dp*mono(32) + 4*mono(42) - 15._dp/2._dp*mono(43) + 109* &
      & mono(44) - 125._dp/2._dp*mono(45) + 1._dp/2._dp*mono(56) + 71*mono(57) - 99._dp/2._dp*mono(58) + 41._dp/2._dp* &
      & mono(69) - 33._dp/2._dp*mono(70) + 1._dp/2._dp*mono(71)) + inv(4)*(logeval(3)**2*(4*inv(5)**2*mono(2) + &
      &  inv(5)**2*(-4*mono(3) + 2*mono(4) - 2*mono(5) + 5*mono(15) + 7*mono(16) + 51._dp/2._dp*mono(17) - 46* &
      & mono(18) + 10*mono(19) + 19*mono(29) + 91*mono(30) - 128*mono(31) + 24*mono(32) + 4*mono(42) + 221._dp/2._dp* &
      & mono(43) - 116*mono(44) + 21._dp/2._dp*mono(45) + 37*mono(56) - 19*mono(57) - 12*mono(58) + 9*mono(69) - &
      &  15._dp/2._dp*mono(70))) + inv(3)*(g3eval(15)*(6*inv(5)**2*mono(2)*mono(14) + inv(5)**2*(-36*mono(3)* &
      & mono(14) + 45*mono(4)*mono(14) - 16*mono(5)*mono(14) + mono(14)*(4*mono(15) - 84*mono(16) + 152*mono(17) - 86* &
      & mono(18) + 8*mono(19) - 4*mono(28) - 78*mono(29) + 201*mono(30) - 146*mono(31) + 13*mono(32) - 38*mono(42) + &
      &  120*mono(43) - 100*mono(44) + 2*mono(45) + 14*mono(56) - 16*mono(57) - 7*mono(58) - 2*mono(70)))) + &
      &  g3eval(16)*(-6*inv(5)**2*mono(2)*mono(14) + inv(5)**2*(36*mono(3)*mono(14) - 45*mono(4)*mono(14) + 16* &
      & mono(5)*mono(14) + mono(14)*(-4*mono(15) + 84*mono(16) - 152*mono(17) + 86*mono(18) - 8*mono(19) + 4* &
      & mono(28) + 78*mono(29) - 201*mono(30) + 146*mono(31) - 13*mono(32) + 38*mono(42) - 120*mono(43) + 100* &
      & mono(44) - 2*mono(45) - 14*mono(56) + 16*mono(57) + 7*mono(58) + 2*mono(70)))) + inv(3)*(g2eval(4)*inv(5)*(3* &
      & mono(3) - mono(4) - 4*mono(5) - 17._dp/4._dp*mono(16) + 85*mono(17) - 267._dp/2._dp*mono(18) + 44*mono(19) + &
      &  1._dp/4._dp*mono(29) + 96*mono(30) - 333._dp/2._dp*mono(31) + 59*mono(32) + 1._dp/2._dp*mono(42) + 67._dp/ &
      & 2._dp*mono(43) - 323._dp/4._dp*mono(44) + 48*mono(45) - 5._dp/2._dp*mono(46) + 1._dp/2._dp*mono(56) - 67._dp/ &
      & 4._dp*mono(57) + 20*mono(58) + 5._dp/2._dp*mono(59) + 3*mono(71)) + g3eval(6)*inv(5)**2*(-28*mono(4) + 76* &
      & mono(5) - 76*mono(6) + 28*mono(7) - 37*mono(17) + 74*mono(18) - 121*mono(19) + 80*mono(20) - 4*mono(21) - 42* &
      & mono(31) - 154*mono(32) + 200*mono(33) - 36*mono(34) + 9*mono(43) - 30*mono(44) - 232*mono(45) + 264* &
      & mono(46) - 59*mono(47) + 4*mono(56) - 2*mono(57) - 118*mono(58) + 108*mono(59) - 24*mono(60) + 4*mono(69) - &
      &  19*mono(70) + 8*mono(71) - mono(72)) + inv(5)**3*logeval(5)*(9._dp/2._dp*mono(4)*mono(14) - 60*mono(5)* &
      & mono(14) + 93*mono(6)*mono(14) - 44*mono(7)*mono(14) + mono(14)*(9*mono(17) - 397._dp/2._dp*mono(18) + 317* &
      & mono(19) - 167*mono(20) + 4*mono(21) + 13._dp/4._dp*mono(30) - 497._dp/2._dp*mono(31) + 1709._dp/4._dp* &
      & mono(32) - 292*mono(33) + 30*mono(34) - 5._dp/4._dp*mono(43) - 293._dp/2._dp*mono(44) + 1191._dp/4._dp* &
      & mono(45) - 306*mono(46) + 61*mono(47) - 1._dp/2._dp*mono(56) - 69._dp/2._dp*mono(57) + 425._dp/4._dp* &
      & mono(58) - 177*mono(59) + 173._dp/4._dp*mono(60) - 1._dp/2._dp*mono(69) + 67._dp/4._dp*mono(70) - 45* &
      & mono(71) + 31._dp/4._dp*mono(72) - 1._dp/2._dp*mono(73) - 3*mono(85))) + inv(5)**2*(-24*g3eval(12)*mono(4) + &
      &  g3eval(12)*(72*mono(5) - 76*mono(6) + 28*mono(7) - 28*mono(17) + 104*mono(18) - 144*mono(19) + 80*mono(20) - &
      &  4*mono(21) + 14*mono(30) + 20*mono(31) - 136*mono(32) + 168*mono(33) - 36*mono(34) + 20*mono(43) + 8* &
      & mono(44) - 144*mono(45) + 230*mono(46) - 74*mono(47) + 4*mono(56) + 16*mono(57) - 76*mono(58) + 132*mono(59) - &
      &  54*mono(60) - 2*mono(61) + 4*mono(69) - 12*mono(70) + 26*mono(71) - 14*mono(72) - 4*mono(73) - 2*mono(86))) + &
      &  logeval(3)*(inv(5)*logeval(6)*(-16*mono(3) + 64*mono(4) - 76*mono(5) + 28*mono(6) - 2*mono(16) + 64* &
      & mono(17) - 100*mono(18) + 52*mono(19) - 4*mono(20) + 16*mono(29) + 12*mono(30) - 44*mono(31) + 76*mono(32) - &
      &  32*mono(33) + 4*mono(42) + 12*mono(43) - 32*mono(44) + 98*mono(45) - 58*mono(46) + 4*mono(56) - 12*mono(57) + &
      &  42*mono(58) - 28*mono(59) - 2*mono(60) - 2*mono(72)) + inv(5)**2*logeval(5)*(20*mono(4) - 68*mono(5) + 76* &
      & mono(6) - 28*mono(7) + 23*mono(17) - 122*mono(18) + 163*mono(19) - 80*mono(20) + 4*mono(21) - 14*mono(30) - &
      &  60*mono(31) + 134*mono(32) - 142*mono(33) + 36*mono(34) - 20*mono(43) - 22*mono(44) + 89*mono(45) - 196* &
      & mono(46) + 85*mono(47) - 4*mono(56) - 16*mono(57) + 48*mono(58) - 142*mono(59) + 76*mono(60) + 2*mono(61) - 4* &
      & mono(69) + 12*mono(70) - 40*mono(71) + 24*mono(72) + 4*mono(73) + 2*mono(86))) + logeval(1)*(inv(5)* &
      & logeval(3)*(20*mono(3) - 68*mono(4) + 72*mono(5) - 24*mono(6) + 26*mono(16) - 42*mono(17) + 8*mono(18) + 36* &
      & mono(19) - 16*mono(20) + 4*mono(29) + 52*mono(30) - 60*mono(31) + 36*mono(32) + 4*mono(33) - 4*mono(42) + 28* &
      & mono(43) + 30*mono(44) - 58*mono(45) + 40*mono(46) - 4*mono(56) + 32*mono(57) - 36*mono(58) + 20*mono(59)) + &
      &  inv(5)**3*(32*mono(5) - 54*mono(6) + 24*mono(7) + 487._dp/4._dp*mono(18) - 417._dp/2._dp*mono(19) + 229._dp/ &
      & 2._dp*mono(20) - 16*mono(21) + 689._dp/4._dp*mono(31) - 313*mono(32) + 499._dp/2._dp*mono(33) - 88*mono(34) + &
      &  8*mono(35) + 425._dp/4._dp*mono(44) - 225*mono(45) + 1225._dp/4._dp*mono(46) - 367._dp/2._dp*mono(47) + &
      &  67._dp/2._dp*mono(48) + 95._dp/4._dp*mono(57) - 79*mono(58) + 887._dp/4._dp*mono(59) - 391._dp/2._dp* &
      & mono(60) + 113._dp/2._dp*mono(61) - 1._dp/2._dp*mono(69) - 21._dp/2._dp*mono(70) + 341._dp/4._dp*mono(71) - &
      &  213._dp/2._dp*mono(72) + 43*mono(73) - 1._dp/2._dp*mono(83) + 63._dp/4._dp*mono(84) - 55._dp/2._dp*mono(85) + &
      &  29._dp/2._dp*mono(86) - 1._dp/2._dp*mono(87))) + inv(5)**3*logeval(6)*(3*mono(5) - mono(6) + 5._dp/4._dp* &
      & mono(18) + 78*mono(19) - 207._dp/2._dp*mono(20) + 44*mono(21) - 25._dp/4._dp*mono(31) + 495._dp/2._dp* &
      & mono(32) - 629._dp/2._dp*mono(33) + 149*mono(34) - 4*mono(35) - 13._dp/4._dp*mono(44) + 579._dp/2._dp* &
      & mono(45) - 1481._dp/4._dp*mono(46) + 255*mono(47) - 77._dp/2._dp*mono(48) + 5._dp/4._dp*mono(57) + 315._dp/ &
      & 2._dp*mono(58) - 927._dp/4._dp*mono(59) + 296*mono(60) - 171._dp/2._dp*mono(61) + 1._dp/2._dp*mono(69) + &
      &  69._dp/2._dp*mono(70) - 337._dp/4._dp*mono(71) + 197*mono(72) - 67*mono(73) + 1._dp/2._dp*mono(83) - 67._dp/ &
      & 4._dp*mono(84) + 56*mono(85) - 31._dp/2._dp*mono(86) + 1._dp/2._dp*mono(87) + 3*mono(99)))) + inv(4)*(mono(1)* &
      & (inv(3)*mono(1)*(12*g4eval(19) - 8*g4eval(48) + 4*g3eval(6)*logeval(6) + (-16*g3eval(13) + 16*g4eval(21) - 16* &
      & g4eval(29))*mono(14) + (16*g2eval(2) - 16*g3eval(8) + 16*g3eval(11))*logeval(6)*mono(14) + logeval(5)*(8* &
      & g3eval(18) + (-16*g2eval(2) + 16*g3eval(8) - 16*g3eval(11))*mono(14)) + logeval(1)**2*(-8*logeval(5)* &
      & mono(14) + 8*logeval(6)*mono(14))) + inv(3)*(-12*g4eval(14) + 4*g4eval(27) - 8*g4eval(39) - 4*g4eval(40) - 4* &
      & g4eval(43) - 8*g4eval(46) + 8*g4eval(47) + g2eval(4)*(8*g3eval(5) - 2*logeval(5)**2) - 4*g3eval(16)* &
      & logeval(6) + 8*g3eval(18)*logeval(6) + logeval(3)*(logeval(5)*(2*logeval(5) - 4*logeval(6)) + 2*logeval(6)** &
      & 2) + (16*g3eval(13) - 40*g4eval(21) + 40*g4eval(29))*mono(2)*mono(14) + g3eval(5)*(6*logeval(1)*mono(14) + 20* &
      & logeval(5)*mono(14) + 4*logeval(6)*mono(14)) + zeta2*(-20*g2eval(4) + 4*logeval(3) - 24*logeval(1)*mono(14) + &
      &  16*logeval(5)*mono(14) + 12*logeval(6)*mono(14)) + logeval(6)*(-24*g3eval(10)*mono(14) + 2*logeval(6)**2* &
      & mono(14) + (-16*g2eval(2) + 40*g3eval(8) - 40*g3eval(11))*mono(2)*mono(14) + mono(14)*((12*g2eval(2) - 4* &
      & g2eval(5))*mono(14) + g2eval(5)*(-2 + 2*mono(15)) + g3eval(11)*(-8 - 16*mono(15) - 16*mono(16) - 16* &
      & mono(28)) + g3eval(8)*(8 + 16*mono(15) + 16*mono(16) + 16*mono(28)) + g2eval(2)*(-18 - 20*mono(15) + 20* &
      & mono(16) - 16*mono(17) + 8*mono(28) - 8*mono(29) - 2*mono(30)))) + mono(14)*(2*zeta3 - 18*g4eval(9) - 36* &
      & g4eval(13) - 4*g4eval(16) - 2*g4eval(20) + 24*g4eval(24) - 24*g4eval(25) + 12*g4eval(32) + 16*g4eval(42) + (- &
      & 12*g3eval(13) + 8*g3eval(19) - 4*g3eval(20))*mono(14) + g3eval(19)*(4 - 4*mono(15)) + g3eval(20)*(-2 + 2* &
      & mono(15)) + g4eval(21)*(-8 - 16*mono(15) - 16*mono(16) - 16*mono(28)) + g4eval(29)*(8 + 16*mono(15) + 16* &
      & mono(16) + 16*mono(28)) + g3eval(13)*(18 + 20*mono(15) - 20*mono(16) + 16*mono(17) - 8*mono(28) + 8*mono(29) + &
      &  2*mono(30))) + logeval(1)*(logeval(3)*(-4*logeval(5) + 4*logeval(6)) - 6*logeval(5)*logeval(6)*mono(14) + 6* &
      & logeval(6)**2*mono(14) + logeval(1)*(-6*logeval(3) + 17._dp/6._dp*logeval(1)*mono(14) + logeval(5)*(20* &
      & mono(2)*mono(14) + mono(14)*(4 + 8*mono(15) + 8*mono(16) + 8*mono(28))) + logeval(6)*(-20*mono(2)*mono(14) + &
      &  mono(14)*(-8 - 12*mono(14) - 8*mono(15) - 8*mono(16) - 20*mono(28) - 4*mono(42))))) + g4eval(48)*(8 - 8* &
      & mono(15) - 56*mono(16) + 32*mono(17) + 12*mono(28) - 114*mono(29) + 64*mono(30) - 42*mono(42) + 30*mono(43) + &
      &  2*mono(56)) + g3eval(6)*(12*logeval(1) + 4*logeval(5) + logeval(6)*(-4 + 6*mono(14) + 6*mono(15) + 8* &
      & mono(16) + 6*mono(28) + 67*mono(29) - 64*mono(30) + 16*mono(31) + 44*mono(42) - 38*mono(43) + 4*mono(56) - 7* &
      & mono(57))) + g4eval(19)*(-12 + 8*mono(14) + 36*mono(15) - 32*mono(16) + 16*mono(17) + 36*mono(28) - 65* &
      & mono(29) + 64*mono(30) - 8*mono(31) - 10*mono(42) + 28*mono(43) + 10*mono(56) - 3*mono(57)) + logeval(5)*(4* &
      & g3eval(16) + 18*g3eval(10)*mono(14) - 3*logeval(6)**2*mono(14) + (16*g2eval(2) - 40*g3eval(8) + 40* &
      & g3eval(11))*mono(2)*mono(14) + mono(14)*((-12*g2eval(2) + 4*g2eval(5))*mono(14) + g2eval(5)*(2 - 2*mono(15)) + &
      &  g3eval(8)*(-8 - 16*mono(15) - 16*mono(16) - 16*mono(28)) + g3eval(11)*(8 + 16*mono(15) + 16*mono(16) + 16* &
      & mono(28)) + g2eval(2)*(18 + 20*mono(15) - 20*mono(16) + 16*mono(17) - 8*mono(28) + 8*mono(29) + 2*mono(30))) + &
      &  g3eval(18)*(-8 + 32*mono(15) - 32*mono(16) + 16*mono(17) + 12*mono(28) - 54*mono(29) + 64*mono(30) - 8* &
      & mono(31) - 34*mono(42) + 46*mono(43) + 2*mono(56) + 4*mono(57))))) + inv(3)*((144*zeta3 - 48*g4eval(9) - 176* &
      & g4eval(13) - 96*g4eval(16) + 48*g4eval(20) + 48*g4eval(24) - 48*g4eval(25) + 48*g4eval(26) + 40*g4eval(32) + &
      &  48*g4eval(42))*mono(3)*mono(14) + (-48*zeta3 + 16*g4eval(9) + 64*g4eval(13) + 32*g4eval(16) - 16*g4eval(20) - &
      &  16*g4eval(24) + 16*g4eval(25) - 16*g4eval(26) - 16*g4eval(32) - 16*g4eval(42))*mono(4)*mono(14) + mono(2)* &
      & ((16*g4eval(21) - 16*g4eval(29))*mono(2)*mono(14) + mono(14)*(-109*zeta3 - 16*g3eval(13) + 45*g4eval(9) + 146* &
      & g4eval(13) + 74*g4eval(16) - 35*g4eval(20) - 48*g4eval(24) + 48*g4eval(25) - 36*g4eval(26) - 34*g4eval(32) - &
      &  44*g4eval(42) + g4eval(29)*(-16 - 8*mono(15) - 8*mono(16) - 8*mono(28)) + g4eval(21)*(16 + 8*mono(15) + 8* &
      & mono(16) + 8*mono(28)))) + mono(14)*(g4eval(29)*(-8*mono(15) - 8*mono(16) - 8*mono(28)) + g4eval(21)*(8* &
      & mono(15) + 8*mono(16) + 8*mono(28)) + g3eval(20)*(-1 + 6*mono(16) - 6*mono(28) + mono(15)*(-10 + 11*mono(15) - &
      &  6*mono(16) + 6*mono(28) - 3*mono(29)) + 3*mono(29)) + g3eval(19)*(2 - 12*mono(16) + 12*mono(28) - 6* &
      & mono(29) + mono(15)*(20 - 22*mono(15) + 12*mono(16) - 12*mono(28) + 6*mono(29))) + mono(14)*(48*zeta3 + 12* &
      & g3eval(13) + 12*g4eval(9) - 12*g4eval(13) - 48*g4eval(16) + 36*g4eval(20) - 24*g4eval(24) + 24*g4eval(25) + &
      &  36*g4eval(26) - 12*g4eval(32) - 12*g4eval(42) + (4*g3eval(19) - 2*g3eval(20))*mono(14) + g3eval(19)*(6 + 42* &
      & mono(15) - 24*mono(16) + 24*mono(28) - 12*mono(29)) + g3eval(20)*(-3 - 21*mono(15) + 12*mono(16) - 12* &
      & mono(28) + 6*mono(29))) + g3eval(13)*(-2 - 20*mono(15) + 20*mono(16) - 16*mono(17) + 8*mono(28) - 8*mono(29) - &
      &  2*mono(30)) + g4eval(24)*(-12 - 44*mono(15) + 120*mono(16) - 72*mono(17) + 8*mono(18) - 70*mono(28) + 116* &
      & mono(29) - 58*mono(30) - 10*mono(42) + 16*mono(43) - 10*mono(44)) + g4eval(42)*(-8 - 68*mono(15) + 132* &
      & mono(16) - 72*mono(17) + 8*mono(18) - 58*mono(28) + 92*mono(29) - 46*mono(30) - 6*mono(42) + 8*mono(43) - 6* &
      & mono(44)) + g4eval(32)*(-4 + 4*mono(15) + 2*mono(16) + 8*mono(17) - 8*mono(18) - 20*mono(28) + 28*mono(29) - &
      &  14*mono(30) - 4*mono(42) + 4*mono(43) - 2*mono(44)) + g4eval(16)*(-8 + 220*mono(15) - 306*mono(16) + 144* &
      & mono(17) - 16*mono(18) + 44*mono(28) - 100*mono(29) + 50*mono(30) - 12*mono(42) + 12*mono(43) - 2*mono(44)) + &
      &  g4eval(26)*(8 - 116*mono(15) + 156*mono(16) - 72*mono(17) + 8*mono(18) - 10*mono(28) + 44*mono(29) - 22* &
      & mono(30) + 10*mono(42) - 8*mono(43) + 2*mono(44)) + g4eval(20)*(8 - 122*mono(15) + 159*mono(16) - 72* &
      & mono(17) + 8*mono(18) - 10*mono(28) + 38*mono(29) - 19*mono(30) + 10*mono(42) - 10*mono(43) + 3*mono(44)) + &
      &  zeta3*(4 - 342*mono(15) + 465*mono(16) - 216*mono(17) + 24*mono(18) - 90*mono(28) + 138*mono(29) - 69* &
      & mono(30) + 10*mono(42) - 22*mono(43) + 5*mono(44)) + g4eval(13)*(4 + 188*mono(15) - 298*mono(16) + 128* &
      & mono(17) + 96*mono(28) - 180*mono(29) + 90*mono(30) - 4*mono(43) + 6*mono(44)) + g4eval(9)*(8 + 62*mono(15) - &
      &  129*mono(16) + 72*mono(17) - 8*mono(18) + 58*mono(28) - 98*mono(29) + 49*mono(30) + 6*mono(42) - 10* &
      & mono(43) + 7*mono(44)) + g4eval(25)*(12 + 44*mono(15) - 120*mono(16) + 72*mono(17) - 8*mono(18) + 70* &
      & mono(28) - 116*mono(29) + 58*mono(30) + 10*mono(42) - 16*mono(43) + 10*mono(44))) + logeval(6)*(-48* &
      & g3eval(10)*mono(3)*mono(14) + mono(2)*(48*g3eval(10)*mono(14) + (-16*g3eval(8) + 16*g3eval(11))*mono(2)* &
      & mono(14) + mono(14)*(16*g2eval(2) + g3eval(8)*(-16 - 8*mono(15) - 8*mono(16) - 8*mono(28)) + g3eval(11)*(16 + &
      &  8*mono(15) + 8*mono(16) + 8*mono(28)))) + mono(14)*(g3eval(8)*(-8*mono(15) - 8*mono(16) - 8*mono(28)) + &
      &  g3eval(11)*(8*mono(15) + 8*mono(16) + 8*mono(28)) + g2eval(5)*(-1 + 6*mono(16) - 6*mono(28) + mono(15)*(-10 + &
      &  11*mono(15) - 6*mono(16) + 6*mono(28) - 3*mono(29)) + 3*mono(29)) + mono(14)*(-12*g2eval(2) - 2*g2eval(5)* &
      & mono(14) + g2eval(5)*(-3 - 21*mono(15) + 12*mono(16) - 12*mono(28) + 6*mono(29))) + g2eval(2)*(2 + 20* &
      & mono(15) - 20*mono(16) + 16*mono(17) - 8*mono(28) + 8*mono(29) + 2*mono(30))) + g3eval(10)*(16*mono(4)* &
      & mono(14) + mono(14)*(12 + 24*mono(14) + 44*mono(15) - 120*mono(16) + 72*mono(17) - 8*mono(18) + 70*mono(28) - &
      &  116*mono(29) + 58*mono(30) + 10*mono(42) - 16*mono(43) + 10*mono(44))) + logeval(6)**2*(11._dp/3._dp*mono(2)* &
      & mono(14) - 20._dp/3._dp*mono(3)*mono(14) + 8._dp/3._dp*mono(4)*mono(14) + mono(14)*(-2 - 6*mono(14) + 34._dp/ &
      & 3._dp*mono(15) - 19._dp/3._dp*mono(16) - 4._dp/3._dp*mono(17) + 4._dp/3._dp*mono(18) - 14._dp/3._dp*mono(28) + &
      &  22._dp/3._dp*mono(29) - 11._dp/3._dp*mono(30) - 2*mono(42) + 10._dp/3._dp*mono(43) - 5._dp/3._dp* &
      & mono(44)))) + g4eval(48)*(8*mono(15) + 56*mono(16) - 32*mono(17) - 12*mono(28) + 114*mono(29) - 64*mono(30) + &
      &  42*mono(42) - 30*mono(43) - 2*mono(56)) + g4eval(19)*(-8*mono(14) - 36*mono(15) + 32*mono(16) - 16*mono(17) - &
      &  36*mono(28) + 65*mono(29) - 64*mono(30) + 8*mono(31) + 10*mono(42) - 28*mono(43) - 10*mono(56) + 3* &
      & mono(57)) + logeval(5)*(48*g3eval(10)*mono(3)*mono(14) + mono(2)*(-45*g3eval(10)*mono(14) + (16*g3eval(8) - &
      &  16*g3eval(11))*mono(2)*mono(14) + mono(14)*(-16*g2eval(2) + g3eval(11)*(-16 - 8*mono(15) - 8*mono(16) - 8* &
      & mono(28)) + g3eval(8)*(16 + 8*mono(15) + 8*mono(16) + 8*mono(28)))) + mono(14)*(g3eval(11)*(-8*mono(15) - 8* &
      & mono(16) - 8*mono(28)) + g3eval(8)*(8*mono(15) + 8*mono(16) + 8*mono(28)) + mono(14)*(12*g2eval(2) + 2* &
      & g2eval(5)*mono(14) + g2eval(5)*(3 + 21*mono(15) - 12*mono(16) + 12*mono(28) - 6*mono(29))) + g2eval(5)*(1 - 6* &
      & mono(16) + 6*mono(28) - 3*mono(29) + mono(15)*(10 - 11*mono(15) + 6*mono(16) - 6*mono(28) + 3*mono(29))) + &
      &  g2eval(2)*(-2 - 20*mono(15) + 20*mono(16) - 16*mono(17) + 8*mono(28) - 8*mono(29) - 2*mono(30))) + &
      &  g3eval(10)*(-16*mono(4)*mono(14) + mono(14)*(-8 - 12*mono(14) - 62*mono(15) + 129*mono(16) - 72*mono(17) + 8* &
      & mono(18) - 58*mono(28) + 98*mono(29) - 49*mono(30) - 6*mono(42) + 10*mono(43) - 7*mono(44))) + logeval(6)**2* &
      & (-25._dp/2._dp*mono(2)*mono(14) + 20*mono(3)*mono(14) - 8*mono(4)*mono(14) + mono(14)*(4 + 12*mono(14) - 25* &
      & mono(15) + 29._dp/2._dp*mono(16) + 4*mono(17) - 4*mono(18) + 8*mono(28) - 13*mono(29) + 13._dp/2._dp* &
      & mono(30) + 4*mono(42) - 7*mono(43) + 7._dp/2._dp*mono(44))) + g3eval(18)*(-32*mono(15) + 32*mono(16) - 16* &
      & mono(17) - 12*mono(28) + 54*mono(29) - 64*mono(30) + 8*mono(31) + 34*mono(42) - 46*mono(43) - 2*mono(56) - 4* &
      & mono(57)) + g3eval(16)*(-4*mono(2) - 2*mono(14) + 22*mono(15) - 53*mono(16) + 48*mono(17) - 16*mono(18) + 6* &
      & mono(28) - 73*mono(29) + 128*mono(30) - 72*mono(31) + 8*mono(32) - 40*mono(42) + 80*mono(43) - 43*mono(44) + &
      &  3*mono(57) - 4*mono(58))) + g4eval(47)*(-8*mono(2) - 4*mono(14) + 36*mono(15) - 66*mono(16) + 48*mono(17) - &
      &  16*mono(18) - 54*mono(29) + 112*mono(30) - 72*mono(31) + 8*mono(32) - 46*mono(42) + 92*mono(43) - 52* &
      & mono(44) - 2*mono(56) + 6*mono(57) - 6*mono(58)) + g3eval(18)*logeval(6)*(-8*mono(2) - 4*mono(14) + 36* &
      & mono(15) - 66*mono(16) + 48*mono(17) - 16*mono(18) - 54*mono(29) + 112*mono(30) - 72*mono(31) + 8*mono(32) - &
      &  46*mono(42) + 92*mono(43) - 52*mono(44) - 2*mono(56) + 6*mono(57) - 6*mono(58)) + g4eval(14)*(12*mono(2) - 8* &
      & mono(14) - 24*mono(15) + 22*mono(16) + 8*mono(17) - 12*mono(28) - 87*mono(29) + 157*mono(30) - 80*mono(31) + &
      &  16*mono(32) - 50*mono(42) + 70*mono(43) - 26*mono(44) - 6*mono(56) + 9*mono(57) - 5*mono(58)) + g4eval(40)* &
      & (4*mono(2) + 2*mono(14) + 10*mono(15) - 99*mono(16) + 136*mono(17) - 48*mono(18) + 30*mono(28) - 211* &
      & mono(29) + 312*mono(30) - 136*mono(31) + 8*mono(32) - 70*mono(42) + 140*mono(43) - 67*mono(44) + 6*mono(56) - &
      &  3*mono(57) - 2*mono(58)) + g3eval(16)*logeval(6)*(4*mono(2) - 2*mono(14) - 18*mono(15) + 51*mono(16) - 48* &
      & mono(17) + 16*mono(18) - 18*mono(28) + 85*mono(29) - 134*mono(30) + 72*mono(31) - 8*mono(32) + 28*mono(42) - &
      &  68*mono(43) + 37*mono(44) - 4*mono(56) + mono(57) + 2*mono(58)) + g4eval(27)*(-4*mono(2) + 10*mono(14) - 6* &
      & mono(15) + 25*mono(16) - 40*mono(17) + 16*mono(18) + 30*mono(28) - 9*mono(29) - 6*mono(30) - 8*mono(31) + 8* &
      & mono(32) + 38*mono(42) - 40*mono(43) + 17*mono(44) + 10*mono(56) - 9*mono(57) + 4*mono(58)) + g4eval(43)*(4* &
      & mono(2) + 6*mono(14) - 26*mono(15) + 55*mono(16) - 48*mono(17) + 16*mono(18) + 6*mono(28) + 61*mono(29) - 122* &
      & mono(30) + 72*mono(31) - 8*mono(32) + 52*mono(42) - 92*mono(43) + 49*mono(44) + 4*mono(56) - 7*mono(57) + 6* &
      & mono(58)) + g4eval(46)*(8*mono(2) + 4*mono(14) - 36*mono(15) + 66*mono(16) - 48*mono(17) + 16*mono(18) + 54* &
      & mono(29) - 112*mono(30) + 72*mono(31) - 8*mono(32) + 46*mono(42) - 92*mono(43) + 52*mono(44) + 2*mono(56) - 6* &
      & mono(57) + 6*mono(58)) + g4eval(39)*(8*mono(2) + 12*mono(14) - 44*mono(15) + 70*mono(16) - 48*mono(17) + 16* &
      & mono(18) + 24*mono(28) + 30*mono(29) - 100*mono(30) + 72*mono(31) - 8*mono(32) + 70*mono(42) - 116*mono(43) + &
      &  64*mono(44) + 10*mono(56) - 14*mono(57) + 10*mono(58)) + g2eval(4)*(g3eval(5)*(-8*mono(2) - 4*mono(14) + 20* &
      & mono(15) + 6*mono(16) - 40*mono(17) + 16*mono(18) - 12*mono(28) + 46*mono(29) - 40*mono(30) - 8*mono(31) + 8* &
      & mono(32) - 4*mono(42) + 8*mono(43) - 10*mono(44) - 4*mono(56) + 6*mono(57) - 4*mono(58)) + logeval(5)**2*(2* &
      & mono(2) + 3*mono(14) - 5*mono(15) - 17._dp/2._dp*mono(16) + 20*mono(17) - 8*mono(18) + 9*mono(28) - 39._dp/ &
      & 2._dp*mono(29) + 15*mono(30) + 4*mono(31) - 4*mono(32) + 5*mono(42) - 4*mono(43) + 7._dp/2._dp*mono(44) + 3* &
      & mono(56) - 7._dp/2._dp*mono(57) + 2*mono(58))) + g3eval(6)*(logeval(6)*(-6*mono(14) - 6*mono(15) - 8* &
      & mono(16) - 6*mono(28) - 67*mono(29) + 64*mono(30) - 16*mono(31) - 44*mono(42) + 38*mono(43) - 4*mono(56) + 7* &
      & mono(57)) + logeval(1)*(-12*mono(2) + 4*mono(14) + 34*mono(15) - 63*mono(16) + 40*mono(17) - 16*mono(18) + 12* &
      & mono(28) + mono(29) - 16*mono(30) + 8*mono(31) - 8*mono(32) + 4*mono(42) + 4*mono(43) - 11*mono(44) + 4* &
      & mono(56) - 7*mono(57) + 2*mono(58)) + logeval(5)*(-4*mono(2) + 6*mono(14) + 4*mono(15) - 8*mono(17) + 6* &
      & mono(28) + 73*mono(29) - 137*mono(30) + 80*mono(31) - 16*mono(32) + 44*mono(42) - 70*mono(43) + 32*mono(44) + &
      &  4*mono(56) - 7*mono(57) + 5*mono(58))) + zeta2*(logeval(5)*(-64*mono(2)*mono(14) + 80*mono(3)*mono(14) - 32* &
      & mono(4)*mono(14) + mono(14)*(-8 - 24*mono(14) - 16*mono(15) + 16*mono(16) + 16*mono(17) - 16*mono(18) - 40* &
      & mono(28) + 32*mono(29) - 16*mono(30) - 8*mono(42))) + logeval(6)*(-42*mono(2)*mono(14) + 48*mono(3)*mono(14) - &
      &  16*mono(4)*mono(14) + mono(14)*(12 + 48*mono(14) - 80*mono(15) + 138*mono(16) - 72*mono(17) + 8*mono(18) + 2* &
      & mono(28) + 80*mono(29) - 40*mono(30) + 14*mono(42) + 4*mono(43) - 4*mono(44))) + logeval(1)*(48*mono(2)* &
      & mono(14) - 48*mono(3)*mono(14) + 16*mono(4)*mono(14) + mono(14)*(12 + 24*mono(14) + 44*mono(15) - 120* &
      & mono(16) + 72*mono(17) - 8*mono(18) + 70*mono(28) - 116*mono(29) + 58*mono(30) + 10*mono(42) - 16*mono(43) + &
      &  10*mono(44))) + logeval(3)*(-4*mono(2) - 2*mono(14) + 22*mono(15) + 11*mono(16) - 40*mono(17) + 16*mono(18) - &
      &  6*mono(28) + 75*mono(29) - 48*mono(30) - 8*mono(31) + 8*mono(32) + 2*mono(42) + 44*mono(43) - 25*mono(44) - &
      &  2*mono(56) + 19*mono(57) - 10*mono(58)) + g2eval(4)*(20*mono(2) + 18*mono(14) - 62*mono(15) - 3*mono(16) + &
      &  88*mono(17) - 32*mono(18) + 66*mono(28) - 219*mono(29) + 244*mono(30) - 64*mono(31) + 12*mono(42) + 15* &
      & mono(44) + 20*mono(56) - 23*mono(57) + 12*mono(58))) + logeval(3)*(logeval(6)**2*(-2*mono(2) - 13*mono(14) - &
      &  mono(15) + 23._dp/2._dp*mono(16) - 20*mono(17) + 8*mono(18) - 39*mono(28) + 3._dp/2._dp*mono(29) - 6* &
      & mono(30) - 4*mono(31) + 4*mono(32) - 35*mono(42) - 14*mono(43) + 11._dp/2._dp*mono(44) - 13*mono(56) - 5._dp/ &
      & 2._dp*mono(57) + mono(58)) + logeval(5)*(logeval(5)*(-2*mono(2) - 11*mono(14) + 5*mono(15) + 17._dp/2._dp* &
      & mono(16) - 20*mono(17) + 8*mono(18) - 33*mono(28) + 39._dp/2._dp*mono(29) - 15*mono(30) - 4*mono(31) + 4* &
      & mono(32) - 29*mono(42) + 4*mono(43) - 7._dp/2._dp*mono(44) - 11*mono(56) + 7._dp/2._dp*mono(57) - 2* &
      & mono(58)) + logeval(6)*(4*mono(2) + 22*mono(14) - 10*mono(15) - 17*mono(16) + 40*mono(17) - 16*mono(18) + 66* &
      & mono(28) - 39*mono(29) + 30*mono(30) + 8*mono(31) - 8*mono(32) + 58*mono(42) - 8*mono(43) + 7*mono(44) + 22* &
      & mono(56) - 7*mono(57) + 4*mono(58)))) + logeval(1)*(logeval(5)*logeval(6)*(31*mono(2)*mono(14) - 40*mono(3)* &
      & mono(14) + 16*mono(4)*mono(14) + mono(14)*(14*mono(15) - 11*mono(16) - 8*mono(17) + 8*mono(18) + 8*mono(28) - &
      &  10*mono(29) + 5*mono(30) + 2*mono(43) - mono(44))) + logeval(6)**2*(-17*mono(2)*mono(14) + 20*mono(3)* &
      & mono(14) - 8*mono(4)*mono(14) + mono(14)*(-2 - 6*mono(14) + 2*mono(15) + mono(16) + 4*mono(17) - 4*mono(18) - &
      &  10*mono(28) + 14*mono(29) - 7*mono(30) - 2*mono(42) + 2*mono(43) - mono(44))) + logeval(3)*(logeval(6)*(-4* &
      & mono(2) - 18*mono(14) + 38*mono(15) - 53*mono(16) + 40*mono(17) - 16*mono(18) - 54*mono(28) + 59*mono(29) - &
      &  32*mono(30) + 8*mono(31) - 8*mono(32) - 62*mono(42) + 76*mono(43) - 41*mono(44) - 18*mono(56) + 19*mono(57) - &
      &  10*mono(58)) + logeval(5)*(4*mono(2) + 2*mono(14) - 22*mono(15) + 45*mono(16) - 40*mono(17) + 16*mono(18) + &
      &  6*mono(28) - 11*mono(29) + 8*mono(30) - 8*mono(31) + 8*mono(32) + 14*mono(42) - 28*mono(43) + 17*mono(44) + &
      &  2*mono(56) - 3*mono(57) + 2*mono(58))) + logeval(1)*(logeval(5)*(mono(2)*(-8*mono(2)*mono(14) + mono(14)*(- &
      & 8 - 4*mono(15) - 4*mono(16) - 4*mono(28))) + mono(14)*(-4*mono(15) - 4*mono(16) - 4*mono(28))) + logeval(6)* &
      & (mono(14)*(2 + 6*mono(14) + 4*mono(15) + 4*mono(16) + 10*mono(28) + 2*mono(42)) + mono(2)*(8*mono(2)* &
      & mono(14) + mono(14)*(10 + 6*mono(14) + 4*mono(15) + 4*mono(16) + 10*mono(28) + 2*mono(42)))) + logeval(1)*(- &
      & 73._dp/12._dp*mono(2)*mono(14) + 20._dp/3._dp*mono(3)*mono(14) - 8._dp/3._dp*mono(4)*mono(14) + mono(14)*(- &
      & 2._dp/3._dp - 2*mono(14) + 19._dp/6._dp*mono(15) - 11._dp/12._dp*mono(16) + 4._dp/3._dp*mono(17) - 4._dp/ &
      & 3._dp*mono(18) - 10._dp/3._dp*mono(28) + 43._dp/6._dp*mono(29) - 43._dp/12._dp*mono(30) - 2._dp/3._dp* &
      & mono(42) + 3._dp/2._dp*mono(43) - 3._dp/4._dp*mono(44))) + logeval(3)*(6*mono(2) + 10*mono(14) - 32*mono(15) + &
      &  39*mono(16) - 20*mono(17) + 8*mono(18) + 30*mono(28) - 91._dp/2._dp*mono(29) + 61._dp/2._dp*mono(30) - 4* &
      & mono(31) + 4*mono(32) + 34*mono(42) - 47*mono(43) + 28*mono(44) + 10*mono(56) - 23._dp/2._dp*mono(57) + &
      &  13._dp/2._dp*mono(58)))) + g3eval(5)*(logeval(6)*(26*mono(2)*mono(14) - 40*mono(3)*mono(14) + 16*mono(4)* &
      & mono(14) + mono(14)*(44*mono(15) - 26*mono(16) - 8*mono(17) + 8*mono(18) + 8*mono(28) + 20*mono(29) - 10* &
      & mono(30) + 12*mono(43) - 6*mono(44))) + logeval(5)*(-74*mono(2)*mono(14) + 88*mono(3)*mono(14) - 32*mono(4)* &
      & mono(14) + mono(14)*(-8 - 12*mono(14) - 88*mono(15) + 146*mono(16) - 64*mono(17) - 66*mono(28) + 96*mono(29) - &
      &  48*mono(30) - 6*mono(42) + 4*mono(43) - 4*mono(44))) + logeval(1)*(-31*mono(2)*mono(14) + 40*mono(3)* &
      & mono(14) - 16*mono(4)*mono(14) + mono(14)*(-14*mono(15) + 11*mono(16) + 8*mono(17) - 8*mono(18) - 8*mono(28) + &
      &  10*mono(29) - 5*mono(30) - 2*mono(43) + mono(44))) + inv(5)**2*(18*mono(3) - 66*mono(4) + 76*mono(5) - 28* &
      & mono(6) + 19*mono(16) - 135*mono(17) + 167*mono(18) - 36*mono(19) - 24*mono(20) - 10*mono(29) - 157*mono(30) + &
      &  220*mono(31) - 25*mono(32) - 76*mono(33) + 4*mono(34) - 10*mono(42) - 153*mono(43) + 182*mono(44) + 34* &
      & mono(45) - 168*mono(46) + 30*mono(47) - 60*mono(56) + 12*mono(57) + 142*mono(58) - 234*mono(59) + 60* &
      & mono(60) - 31*mono(69) + 94*mono(70) - 143*mono(71) + 45*mono(72) + 13*mono(83) - 30*mono(84) + 13*mono(85) + &
      &  mono(98))) + inv(3)*(g3eval(18)*inv(5)*(20*mono(3) - 68*mono(4) + 72*mono(5) - 24*mono(6) + 5*mono(16) - 22* &
      & mono(17) - 33*mono(18) + 92*mono(19) - 40*mono(20) - 19*mono(29) + mono(30) - 11*mono(31) + 65*mono(32) - 28* &
      & mono(33) - 8*mono(42) - 45*mono(43) + 82*mono(44) + 9*mono(45) - 42*mono(46) + 16*mono(47) - 16*mono(56) + 4* &
      & mono(57) + 74*mono(58) - 78*mono(59) + 24*mono(60) - 8*mono(69) + 30*mono(70) - 28*mono(71) + 8*mono(72)) + &
      &  inv(5)*(2*g3eval(10)*mono(3) + g3eval(10)*(-2*mono(4) + 4*mono(5) - 4*mono(6) + 5*mono(16) + 11*mono(17) + &
      &  34*mono(18) - 68*mono(19) + 16*mono(20) - 3*mono(29) + 54*mono(30) + 44*mono(31) - 114*mono(32) + 8* &
      & mono(33) + 4*mono(34) - 4*mono(42) + 23*mono(43) + 69*mono(44) - 70*mono(45) - 48*mono(46) + 22*mono(47) - 8* &
      & mono(56) + 31*mono(57) + 11*mono(58) - 68*mono(59) + 32*mono(60) - 4*mono(69) + 11*mono(70) - 18*mono(71) + &
      &  11*mono(72) + 2*mono(73) - mono(85) + 2*mono(86))) + zeta2*inv(5)**2*(-50*mono(4) + 146*mono(5) - 144* &
      & mono(6) + 48*mono(7) - 58*mono(17) + 113*mono(18) + 14*mono(19) - 152*mono(20) + 80*mono(21) + 16*mono(30) - &
      &  64*mono(31) + 130*mono(32) - 182*mono(33) + 68*mono(34) + 16*mono(35) + 22*mono(43) + 49*mono(44) - 212* &
      & mono(45) + 58*mono(46) + 46*mono(47) + 2*mono(48) + 4*mono(56) + 58*mono(57) - 118*mono(58) - 130*mono(59) + &
      &  180*mono(60) - 34*mono(61) + 8*mono(69) + 10*mono(70) - 130*mono(71) + 98*mono(72) - 11*mono(73) + 4* &
      & mono(83) - 20*mono(84) + 6*mono(85) + 2*mono(86) - mono(99)) + g2eval(4)*(inv(5)**2*logeval(5)*(-20*mono(4) + &
      &  68*mono(5) - 76*mono(6) + 28*mono(7) - 29*mono(17) + 90*mono(18) - 88*mono(19) + 4*mono(20) + 24*mono(21) + &
      &  4*mono(30) - 11*mono(31) - 19*mono(32) - 10*mono(33) + 44*mono(34) - 4*mono(35) + 20*mono(43) - 24*mono(44) - &
      &  87*mono(45) + 73*mono(46) + 53*mono(47) - 30*mono(48) + 8*mono(56) + 20*mono(57) - 101*mono(58) + 45* &
      & mono(59) + 91*mono(60) - 63*mono(61) + 16*mono(69) - 23*mono(70) - 21*mono(71) + 74*mono(72) - 51*mono(73) + &
      &  8*mono(83) - 17*mono(84) + 21*mono(85) - 16*mono(86) - mono(99)) + inv(5)**2*logeval(6)*(20*mono(4) - 68* &
      & mono(5) + 76*mono(6) - 28*mono(7) + 23*mono(17) - 84*mono(18) + 87*mono(19) - 4*mono(20) - 24*mono(21) - 14* &
      & mono(30) + 3*mono(31) + 36*mono(32) + 7*mono(33) - 44*mono(34) + 4*mono(35) - 23*mono(43) - 4*mono(44) + 101* &
      & mono(45) - 58*mono(46) - 56*mono(47) + 30*mono(48) - 8*mono(56) - 29*mono(57) + 78*mono(58) - 15*mono(59) - &
      &  88*mono(60) + 62*mono(61) - 16*mono(69) + 14*mono(70) + 20*mono(71) - 58*mono(72) + 50*mono(73) - 8* &
      & mono(83) + 14*mono(84) - 16*mono(85) + 18*mono(86) + 2*mono(99))) + inv(5)**2*logeval(6)**2*(9*mono(4) - 33* &
      & mono(5) + 38*mono(6) - 14*mono(7) + 23._dp/2._dp*mono(17) - 139._dp/2._dp*mono(18) + 83*mono(19) - 18* &
      & mono(20) - 12*mono(21) - 3*mono(30) - 157._dp/2._dp*mono(31) + 124*mono(32) - 53*mono(33) - 8*mono(34) - 6* &
      & mono(35) - 13._dp/2._dp*mono(43) - 149._dp/2._dp*mono(44) + 251._dp/2._dp*mono(45) - 63*mono(46) - 28* &
      & mono(47) - mono(48) - 2*mono(56) - 63._dp/2._dp*mono(57) + 29*mono(58) + 55._dp/2._dp*mono(59) - 83*mono(60) + &
      &  15*mono(61) - 4*mono(69) - 19._dp/2._dp*mono(70) + 38*mono(71) - 54*mono(72) + 21._dp/2._dp*mono(73) - &
      &  mono(74) - 2*mono(83) + 13._dp/2._dp*mono(84) - 8*mono(85) + 3*mono(86) - 2*mono(87) + 3._dp/2._dp*mono(99) - &
      &  mono(100)) + logeval(5)*(inv(5)**2*logeval(5)*(8*mono(3)*mono(14) - 5*mono(4)*mono(14) + 2*mono(5)*mono(14) + &
      &  mono(14)*(12*mono(16) + 14*mono(17) + 9*mono(18) - 33*mono(19) + 30*mono(20) - 8*mono(21) + 3._dp/2._dp* &
      & mono(29) + 33*mono(30) + 40*mono(31) - 77*mono(32) + 127._dp/2._dp*mono(33) - 16*mono(34) - 2*mono(42) + &
      &  15._dp/2._dp*mono(43) + 55*mono(44) - 51*mono(45) + 43*mono(46) - 25._dp/2._dp*mono(47) - 4*mono(56) + 15* &
      & mono(57) + mono(58) + 12*mono(59) - 8*mono(60) - mono(61) - 2*mono(69) + 3*mono(70) + 5*mono(71) - 4* &
      & mono(72) - 2*mono(73) - mono(86))) + inv(5)**2*logeval(6)*(-18*mono(4) + 66*mono(5) - 76*mono(6) + 28* &
      & mono(7) - 29*mono(17) + 139*mono(18) - 168*mono(19) + 36*mono(20) + 24*mono(21) - 4*mono(30) + 137*mono(31) - &
      &  251*mono(32) + 100*mono(33) + 16*mono(34) + 12*mono(35) + 10*mono(43) + 115*mono(44) - 274*mono(45) + 117* &
      & mono(46) + 50*mono(47) + 2*mono(48) + 4*mono(56) + 54*mono(57) - 99*mono(58) - 64*mono(59) + 157*mono(60) - &
      &  32*mono(61) + 8*mono(69) + 10*mono(70) - 95*mono(71) + 109*mono(72) - 24*mono(73) + 2*mono(74) + 4*mono(83) - &
      &  16*mono(84) + 15*mono(85) - 5*mono(86) + 4*mono(87) - 2*mono(99) + 2*mono(100))) + logeval(1)*(inv(5)**2* &
      & logeval(5)*(-4*mono(3)*mono(14) - 8*mono(4)*mono(14) + 25*mono(5)*mono(14) - 16*mono(6)*mono(14) + mono(14)*(- &
      & 58*mono(17) + 101*mono(18) - 79*mono(19) + 36*mono(20) - 16*mono(21) + 9*mono(29) - 70*mono(30) + 64* &
      & mono(31) - 77*mono(32) + 85*mono(33) - 46*mono(34) + 4*mono(42) - 7*mono(43) - 55*mono(44) - 26*mono(45) + &
      &  107*mono(46) - 63*mono(47) + 8*mono(56) - 29*mono(57) - 53*mono(58) + 102*mono(59) - 51*mono(60) - 2* &
      & mono(61) + 4*mono(69) - 31*mono(70) + 39*mono(71) - 16*mono(72) - 4*mono(73) + mono(85) - 2*mono(86))) + &
      &  inv(5)**2*logeval(1)*(-12*mono(4) + 36*mono(5) - 36*mono(6) + 12*mono(7) - 81._dp/4._dp*mono(17) + 73._dp/ &
      & 2._dp*mono(18) + 14*mono(19) - 50*mono(20) + 20*mono(21) + 9._dp/2._dp*mono(30) - 215._dp/4._dp*mono(31) + &
      &  273._dp/2._dp*mono(32) - 104*mono(33) + 18*mono(34) + 79._dp/4._dp*mono(43) - 51*mono(44) + 153._dp/4._dp* &
      & mono(45) + 37._dp/2._dp*mono(46) - 6*mono(47) - 17*mono(48) + 6*mono(56) + 81._dp/4._dp*mono(57) - 81* &
      & mono(58) + 211._dp/4._dp*mono(59) + 107._dp/2._dp*mono(60) - 49*mono(61) + 12*mono(69) - 67._dp/4._dp* &
      & mono(70) - 44*mono(71) + 97*mono(72) - 47*mono(73) + 6*mono(83) - 105._dp/4._dp*mono(84) + 69._dp/2._dp* &
      & mono(85) - 14*mono(86)) + inv(5)**2*logeval(6)*(-2*mono(4) + 2*mono(5) + mono(17) - 5*mono(18) - 12*mono(19) + &
      &  16*mono(20) - 2*mono(30) + 31*mono(31) - 114*mono(32) + 106*mono(33) - 36*mono(34) + 16*mono(35) - 11* &
      & mono(43) + 57*mono(44) - 121*mono(45) + 96*mono(46) - 62*mono(47) + 46*mono(48) - 4*mono(56) + mono(57) + 28* &
      & mono(58) - 13*mono(59) - 72*mono(60) + 70*mono(61) - 8*mono(69) + 23*mono(70) + 30*mono(71) - 102*mono(72) + &
      &  65*mono(73) + 2*mono(74) - 4*mono(83) + 29*mono(84) - 46*mono(85) + 22*mono(86) + 4*mono(87) - mono(99) + 2* &
      & mono(100)))))))))))

     c3_S_nnlo_C_ns(3,:) = Ca_col*Cf_col*(LL*(LL*inv(4)*(11._dp/6._dp - 11._dp/12._dp*mono(1)) + inv(4)*(zeta2*(-2 + mono(1)) + 11._dp/12._dp* &
      & inv(5)**2*mono(1) + logeval(3)*(-22._dp/3._dp + 11._dp/3._dp*mono(1)) + g2eval(4)*inv(3)*(-11._dp/3._dp + &
      &  11._dp/3._dp*mono(1) - 11._dp/6._dp*mono(2)) + inv(3)*(11._dp/3._dp*logeval(5) + logeval(6)*(-11._dp/3._dp - &
      &  11._dp/3._dp*mono(1) + 11._dp/6._dp*mono(2)) + logeval(1)*(-22._dp/3._dp + 16._dp/3._dp*mono(1) - 8._dp/ &
      & 3._dp*mono(2) + logeval(1)*(-1 + mono(1) - 1._dp/2._dp*mono(2)))) + inv(5)**2*(233._dp/18._dp*mono(2) - &
      &  110._dp/9._dp*mono(3) + 233._dp/9._dp*mono(15) - 407._dp/18._dp*mono(16) + 100._dp/9._dp*mono(28) - 341._dp/ &
      & 36._dp*mono(29)))) + inv(4)*(logeval(1)*logeval(2)*(-4 + 2*mono(1)) + g3eval(4)*(4 - 2*mono(1) + inv(3)* &
      & logeval(1)*(-4 + 4*mono(1) - 2*mono(2))) + g3eval(5)*inv(3)*logeval(3)*(-2 + 2*mono(1) - mono(2)) + inv(3)* &
      & (g4eval(12)*(8 - 8*mono(1) + 4*mono(2)) + logeval(5)**2*logeval(6)*(-1 + mono(1) - 1._dp/2._dp*mono(2))) + &
      &  inv(4)*(g4eval(30)*(-mono(1) + mono(14) - 2*mono(15)) + g4eval(31)*(mono(1) - mono(14) + 2*mono(15)) + &
      &  g3eval(6)*inv(3)*logeval(3)*(-5 + 5*mono(1) - 3*mono(2) - 5*mono(14) + 11._dp/2._dp*mono(15) - 7._dp/2._dp* &
      & mono(16)) + g2eval(4)*inv(3)*(logeval(5)*logeval(6)*(1 - mono(1) + mono(2) + mono(14) - 3._dp/2._dp*mono(15) + &
      &  3._dp/2._dp*mono(16)) + logeval(6)**2*(-1._dp/2._dp + 1._dp/2._dp*mono(1) - 1._dp/2._dp*mono(2) - 1._dp/ &
      & 2._dp*mono(14) + 3._dp/4._dp*mono(15) - 3._dp/4._dp*mono(16))) + logeval(3)*(-11._dp/6._dp*inv(5)**2*mono(1) + &
      &  inv(5)**2*(-224._dp/9._dp*mono(2) + 377._dp/18._dp*mono(3) - 1._dp/2._dp*mono(14) - 415._dp/9._dp*mono(15) + &
      &  29._dp/6._dp*mono(16) + 220._dp/9._dp*mono(17) - 164._dp/9._dp*mono(28) - 118._dp/3._dp*mono(29) + 371._dp/ &
      & 9._dp*mono(30) - mono(31) - 200._dp/9._dp*mono(42) + 166._dp/9._dp*mono(43) - 2*mono(44))) + inv(3)* &
      & (g4eval(41)*(1 + mono(14) + 1._dp/2._dp*mono(15) + mono(1)*(-1 - mono(14) - 1._dp/2._dp*mono(15))) + &
      &  g4eval(38)*(-1 + mono(1) - mono(2) - mono(14) + 3._dp/2._dp*mono(15) - 3._dp/2._dp*mono(16)) + g4eval(28)* &
      & (3 - 3*mono(1) + 2*mono(2) + 3*mono(14) - 7._dp/2._dp*mono(15) + 5._dp/2._dp*mono(16)) + logeval(1)* &
      & logeval(3)**2*(3._dp/2._dp - 3._dp/2._dp*mono(1) + 1._dp/2._dp*mono(2) + 3._dp/2._dp*mono(14) - 5._dp/4._dp* &
      & mono(15) + 1._dp/4._dp*mono(16)) + g3eval(15)*(logeval(5)*(-1 + mono(1) - mono(2) - mono(14) + 3._dp/2._dp* &
      & mono(15) - 3._dp/2._dp*mono(16)) + logeval(6)*(1 - mono(1) + mono(2) + mono(14) - 3._dp/2._dp*mono(15) + &
      &  3._dp/2._dp*mono(16))) + logeval(3)**2*(logeval(5)*(-3._dp/2._dp + 3._dp/2._dp*mono(1) - mono(2) - 3._dp/ &
      & 2._dp*mono(14) + 7._dp/4._dp*mono(15) - 5._dp/4._dp*mono(16)) + logeval(6)*(3._dp/2._dp - 3._dp/2._dp* &
      & mono(1) + mono(2) + 3._dp/2._dp*mono(14) - 7._dp/4._dp*mono(15) + 5._dp/4._dp*mono(16))) + inv(5)**2*(131._dp/ &
      & 18._dp*mono(2) + 881._dp/54._dp*mono(3) - 320._dp/27._dp*mono(4) + 101._dp/12._dp*mono(15) + 4463._dp/108._dp* &
      & mono(16) - 2._dp/3._dp*mono(17) - 374._dp/27._dp*mono(18) + 4*mono(28) + 1103._dp/54._dp*mono(29) + 304._dp/ &
      & 9._dp*mono(30) - 1241._dp/54._dp*mono(31) + 4*mono(42) + 1513._dp/108._dp*mono(43) - 677._dp/108._dp* &
      & mono(44))) + inv(4)*(logeval(3)**2*(25._dp/3._dp*inv(5)*mono(1) + inv(5)*(-47._dp/12._dp*mono(2) + 28._dp/ &
      & 3._dp*mono(14) + 23._dp/4._dp*mono(15) + 23._dp/12._dp*mono(16) - 15._dp/4._dp*mono(17) + 38._dp/3._dp* &
      & mono(28) + 27._dp/4._dp*mono(29) - 83._dp/12._dp*mono(30) + 3._dp/4._dp*mono(31) + 47._dp/6._dp*mono(42) - &
      &  25._dp/6._dp*mono(43) + 3._dp/4._dp*mono(44))) + g2eval(4)*inv(3)**2*inv(5)*(-367._dp/36._dp*mono(2) + &
      &  112._dp/9._dp*mono(3) - 110._dp/9._dp*mono(4) - 475._dp/36._dp*mono(15) - 149._dp/18._dp*mono(16) + 41._dp/ &
      & 3._dp*mono(17) - 395._dp/18._dp*mono(18) - 2*mono(28) - 218._dp/9._dp*mono(29) + 757._dp/36._dp*mono(30) - 23* &
      & mono(31) - 11._dp/9._dp*mono(32) - 2*mono(42) - 121._dp/36._dp*mono(43) - 97._dp/18._dp*mono(44) + 23._dp/ &
      & 18._dp*mono(45) - 5._dp/6._dp*mono(57) + mono(58)) + g3eval(6)*inv(3)**2*inv(5)**2*(2._dp/3._dp*mono(3) + &
      &  37._dp/3._dp*mono(4) - 91._dp/6._dp*mono(5) + 6*mono(6) - 8._dp/3._dp*mono(16) + 36*mono(17) - 44._dp/3._dp* &
      & mono(18) - 95._dp/6._dp*mono(19) + 25._dp/2._dp*mono(20) - 13._dp/3._dp*mono(29) + 55._dp/2._dp*mono(30) + &
      &  137._dp/6._dp*mono(31) - 281._dp/6._dp*mono(32) + 73._dp/3._dp*mono(33) - 1._dp/2._dp*mono(34) - 2*mono(42) + &
      &  35._dp/6._dp*mono(43) + 49._dp/2._dp*mono(44) - 77._dp/3._dp*mono(45) + 41._dp/3._dp*mono(46) - mono(47) - 2* &
      & mono(56) + 49._dp/6._dp*mono(57) - 14._dp/3._dp*mono(58) + 17._dp/6._dp*mono(59) - 1._dp/2._dp*mono(60)) + &
      &  inv(3)*(g3eval(15)*inv(5)**2*(-22._dp/3._dp*mono(2) + 22._dp/3._dp*mono(3) - 11._dp/3._dp*mono(4) - 47._dp/ &
      & 3._dp*mono(15) + 6*mono(16) - 8._dp/3._dp*mono(17) - 7._dp/3._dp*mono(18) - 47._dp/6._dp*mono(28) - 12* &
      & mono(29) - 43._dp/6._dp*mono(30) + 38._dp/3._dp*mono(31) - 23._dp/3._dp*mono(32) - 26._dp/3._dp*mono(42) - 21* &
      & mono(43) + 85._dp/3._dp*mono(44) - 40._dp/3._dp*mono(45) - 59._dp/6._dp*mono(56) + 34._dp/3._dp*mono(57) - &
      &  31._dp/6._dp*mono(58)) + g3eval(16)*inv(5)**2*(22._dp/3._dp*mono(2) - 22._dp/3._dp*mono(3) + 11._dp/3._dp* &
      & mono(4) + 47._dp/3._dp*mono(15) - 6*mono(16) + 8._dp/3._dp*mono(17) + 7._dp/3._dp*mono(18) + 47._dp/6._dp* &
      & mono(28) + 12*mono(29) + 43._dp/6._dp*mono(30) - 38._dp/3._dp*mono(31) + 23._dp/3._dp*mono(32) + 26._dp/3._dp* &
      & mono(42) + 21*mono(43) - 85._dp/3._dp*mono(44) + 40._dp/3._dp*mono(45) + 59._dp/6._dp*mono(56) - 34._dp/3._dp* &
      & mono(57) + 31._dp/6._dp*mono(58)) + inv(3)*(g3eval(18)*inv(5)*(3*mono(2) - 14*mono(3) + 31._dp/2._dp*mono(4) - &
      &  6*mono(5) + 7*mono(15) - 18*mono(16) + 13._dp/2._dp*mono(17) + 5*mono(18) - 5*mono(19) + 4*mono(28) + 2* &
      & mono(29) - 53._dp/2._dp*mono(30) + 30*mono(31) - 14*mono(32) + 4*mono(42) - 23._dp/2._dp*mono(43) + 13* &
      & mono(44) - 7*mono(45)) + logeval(1)*(inv(5)**2*logeval(3)*(31._dp/2._dp*mono(3) - 25*mono(4) + 21*mono(5) - 6* &
      & mono(6) + 34*mono(16) - 61._dp/2._dp*mono(17) + 27._dp/2._dp*mono(18) + 10*mono(19) - 5*mono(20) + 20* &
      & mono(29) + 39._dp/2._dp*mono(30) - 61._dp/2._dp*mono(31) + 28*mono(32) - 3*mono(33) - mono(34) + 2*mono(42) + &
      &  25*mono(43) - 13*mono(44) + 3._dp/2._dp*mono(45) + 17._dp/2._dp*mono(46) - 2*mono(47) + 2*mono(56) + 7* &
      & mono(57) - 17._dp/2._dp*mono(58) + 6*mono(59) - mono(60)) + inv(5)**2*(-179._dp/12._dp*mono(3) + 31._dp/2._dp* &
      & mono(4) - 23._dp/2._dp*mono(5) - 63._dp/2._dp*mono(16) - 5._dp/6._dp*mono(17) + 59._dp/3._dp*mono(18) - 31* &
      & mono(19) - 53._dp/4._dp*mono(29) - 301._dp/6._dp*mono(30) + 421._dp/12._dp*mono(31) - 61._dp/6._dp*mono(32) - &
      &  27*mono(33) + 2*mono(42) - 55._dp/2._dp*mono(43) - 137._dp/6._dp*mono(44) + 50*mono(45) - 139._dp/3._dp* &
      & mono(46) + mono(47) + 2*mono(56) - 91._dp/4._dp*mono(57) + 179._dp/6._dp*mono(58) - 22*mono(59) + 2* &
      & mono(60))) + inv(5)**2*logeval(5)*(100._dp/9._dp*mono(3) + 215._dp/9._dp*mono(16) + 271._dp/18._dp*mono(17) + &
      &  49._dp/3._dp*mono(18) - 11*mono(19) + 547._dp/36._dp*mono(29) + 695._dp/18._dp*mono(30) + 541._dp/36._dp* &
      & mono(31) + 44._dp/3._dp*mono(32) - 35._dp/2._dp*mono(33) + 2*mono(42) + 236._dp/9._dp*mono(43) + 32._dp/9._dp* &
      & mono(44) + 127._dp/3._dp*mono(45) - 98._dp/3._dp*mono(46) + 2*mono(47) + 2*mono(56) + 121._dp/36._dp* &
      & mono(57) + 131._dp/6._dp*mono(58) - 79._dp/4._dp*mono(59) + 3*mono(60) + 5._dp/6._dp*mono(70) - mono(71)) + &
      &  inv(5)**2*logeval(6)*(-433._dp/36._dp*mono(3) - 233._dp/18._dp*mono(4) + 110._dp/9._dp*mono(5) - 215._dp/ &
      & 9._dp*mono(16) - 385._dp/9._dp*mono(17) - 353._dp/18._dp*mono(18) + 319._dp/9._dp*mono(19) - 547._dp/36._dp* &
      & mono(29) - 895._dp/18._dp*mono(30) - 233._dp/4._dp*mono(31) + 317._dp/18._dp*mono(32) + 535._dp/18._dp* &
      & mono(33) - 2*mono(42) - 236._dp/9._dp*mono(43) - 232._dp/9._dp*mono(44) - 887._dp/18._dp*mono(45) + 995._dp/ &
      & 18._dp*mono(46) - 2*mono(47) - 2*mono(56) - 121._dp/36._dp*mono(57) - 593._dp/18._dp*mono(58) + 263._dp/9._dp* &
      & mono(59) - 3*mono(60) - 5._dp/6._dp*mono(70) + mono(71)) + g3eval(12)*inv(5)**2*(2._dp/3._dp*mono(3) + 25._dp/ &
      & 3._dp*mono(4) - 79._dp/6._dp*mono(5) + 6*mono(6) - 8._dp/3._dp*mono(16) + 57._dp/2._dp*mono(17) - 91._dp/ &
      & 6._dp*mono(18) - 89._dp/6._dp*mono(19) + 25._dp/2._dp*mono(20) - 13._dp/3._dp*mono(29) + 51._dp/2._dp* &
      & mono(30) + 46._dp/3._dp*mono(31) - 130._dp/3._dp*mono(32) + 67._dp/3._dp*mono(33) - 1._dp/2._dp*mono(34) - 2* &
      & mono(42) + 22._dp/3._dp*mono(43) + 22*mono(44) - 71._dp/3._dp*mono(45) + 35._dp/3._dp*mono(46) - 2*mono(47) - &
      &  2*mono(56) + 32._dp/3._dp*mono(57) - 25._dp/6._dp*mono(58) + 23._dp/6._dp*mono(59) - 5._dp/2._dp*mono(60) + &
      &  mono(70) + mono(71) - mono(72)) + logeval(3)*(inv(5)**2*logeval(6)*(2._dp/3._dp*mono(3) + 23*mono(4) - &
      &  41._dp/2._dp*mono(5) + 6*mono(6) - 8._dp/3._dp*mono(16) + 347._dp/6._dp*mono(17) - 1._dp/2._dp*mono(18) - &
      &  59._dp/2._dp*mono(19) + 25._dp/2._dp*mono(20) - 13._dp/3._dp*mono(29) + 241._dp/6._dp*mono(30) + 200._dp/ &
      & 3._dp*mono(31) - 58*mono(32) + 15*mono(33) - 1._dp/2._dp*mono(34) - 2*mono(42) + 22._dp/3._dp*mono(43) + &
      &  154._dp/3._dp*mono(44) - 9*mono(45) - 3*mono(46) - 2*mono(47) - 2*mono(56) + 32._dp/3._dp*mono(57) + 21._dp/ &
      & 2._dp*mono(58) - 7._dp/2._dp*mono(59) - 5._dp/2._dp*mono(60) + mono(70) + mono(71) - mono(72)) + inv(5)**2* &
      & logeval(5)*(-2._dp/3._dp*mono(3) - 47._dp/3._dp*mono(4) + 101._dp/6._dp*mono(5) - 6*mono(6) + 8._dp/3._dp* &
      & mono(16) - 259._dp/6._dp*mono(17) + 47._dp/6._dp*mono(18) + 133._dp/6._dp*mono(19) - 25._dp/2._dp*mono(20) + &
      &  13._dp/3._dp*mono(29) - 197._dp/6._dp*mono(30) - 41*mono(31) + 152._dp/3._dp*mono(32) - 56._dp/3._dp* &
      & mono(33) + 1._dp/2._dp*mono(34) + 2*mono(42) - 22._dp/3._dp*mono(43) - 110._dp/3._dp*mono(44) + 49._dp/3._dp* &
      & mono(45) - 13._dp/3._dp*mono(46) + 2*mono(47) + 2*mono(56) - 32._dp/3._dp*mono(57) - 19._dp/6._dp*mono(58) - &
      &  1._dp/6._dp*mono(59) + 5._dp/2._dp*mono(60) - mono(70) - mono(71) + mono(72))))) + inv(4)*(g3eval(6)*inv(3)* &
      & (logeval(1)*(-1 + mono(1) - 2*mono(2) - 3*mono(14) + 5._dp/2._dp*mono(15) - 7._dp/2._dp*mono(16) - 2* &
      & mono(17) - 5*mono(28) + 10*mono(29) - 11*mono(30) - mono(42) + 5._dp/2._dp*mono(43) - 7._dp/2._dp*mono(44)) + &
      &  logeval(5)*(-1 + mono(1) - mono(2) + mono(14) - 19._dp/2._dp*mono(15) + 21._dp/2._dp*mono(16) - 5*mono(17) - &
      &  9*mono(28) + 22*mono(29) - 22*mono(30) + 6*mono(31) - 1._dp/2._dp*mono(43) - 1._dp/2._dp*mono(44)) + &
      &  logeval(6)*(1 - mono(1) + mono(2) - mono(14) + 19._dp/2._dp*mono(15) - 21._dp/2._dp*mono(16) + 5*mono(17) + &
      &  9*mono(28) - 22*mono(29) + 22*mono(30) - 6*mono(31) + 1._dp/2._dp*mono(43) + 1._dp/2._dp*mono(44))) + &
      &  g3eval(5)*(g2eval(4)*inv(3)*(2 + 6*mono(14) + 3*mono(15) - 2*mono(16) + 8*mono(28) + 2*mono(42) + mono(1)*(- &
      & 2 - 6*mono(14) - 3*mono(15) + 2*mono(16) - 8*mono(28) - 2*mono(42) - mono(43)) + mono(43)) + inv(3)* &
      & (logeval(6)*(2*mono(14)**2 + 2*mono(2)*mono(14)**2 + mono(1)*(-4*mono(1)*mono(14) + 2*mono(2)*mono(14) + (2 - &
      &  4*mono(14))*mono(14))) + logeval(5)*(2 - 2*mono(1) + mono(2) + 2*mono(14) + 3*mono(15) - 3*mono(16) + &
      &  mono(17) + 8*mono(28) - 16*mono(29) + 17*mono(30) - 6*mono(31) + mono(42)) + logeval(1)*(2 - 2*mono(1) + &
      &  mono(2) + 6*mono(14) - 8*mono(15) + 7*mono(16) - 2*mono(17) + 4*mono(28) - 2*mono(29) + mono(30) + 2* &
      & mono(42) - 2*mono(43) + mono(44)) + inv(5)**2*(20._dp/3._dp*mono(2) - 41._dp/3._dp*mono(3) + 95._dp/6._dp* &
      & mono(4) - 6*mono(5) + 43._dp/3._dp*mono(15) - 53._dp/6._dp*mono(16) - 53._dp/6._dp*mono(17) + 36*mono(18) - &
      &  37._dp/2._dp*mono(19) + 43._dp/6._dp*mono(28) + 82._dp/3._dp*mono(29) - 158._dp/3._dp*mono(30) + 66* &
      & mono(31) - 15._dp/2._dp*mono(32) - 12*mono(33) + 20*mono(42) - 19._dp/2._dp*mono(43) + 1._dp/6._dp*mono(44) + &
      &  281._dp/6._dp*mono(45) - 187._dp/6._dp*mono(46) + 2*mono(47) + 27._dp/2._dp*mono(56) - 59._dp/3._dp* &
      & mono(57) + 131._dp/3._dp*mono(58) - 82._dp/3._dp*mono(59) + 4*mono(60) - 5._dp/6._dp*mono(69) + 31._dp/3._dp* &
      & mono(70) - 26._dp/3._dp*mono(71) + 2*mono(72)))) + g2eval(4)*inv(3)*(logeval(5)**2*(-3._dp/2._dp + 3._dp/ &
      & 2._dp*mono(1) - 1._dp/2._dp*mono(2) - 9._dp/2._dp*mono(14) + 13._dp/4._dp*mono(15) + 3._dp/4._dp*mono(16) - &
      &  mono(17) - 11._dp/2._dp*mono(28) + 6*mono(29) - 2*mono(30) - 3._dp/2._dp*mono(42) + 5._dp/4._dp*mono(43) - &
      &  1._dp/4._dp*mono(44)) + inv(3)*(inv(5)**2*logeval(5)*(-20._dp/3._dp*mono(3) + 47._dp/3._dp*mono(4) - 101._dp/ &
      & 6._dp*mono(5) + 6*mono(6) - 55._dp/3._dp*mono(16) + 70._dp/3._dp*mono(17) + 10._dp/3._dp*mono(18) - 36* &
      & mono(19) + 37._dp/2._dp*mono(20) - 91._dp/6._dp*mono(29) - 34._dp/3._dp*mono(30) + 170._dp/3._dp*mono(31) - &
      &  64*mono(32) + 7._dp/2._dp*mono(33) + 12*mono(34) - 4*mono(42) - 49._dp/2._dp*mono(43) + 30*mono(44) + 7._dp/ &
      & 3._dp*mono(45) - 139._dp/3._dp*mono(46) + 157._dp/6._dp*mono(47) - 2*mono(48) - 8*mono(56) - 11._dp/2._dp* &
      & mono(57) + 74._dp/3._dp*mono(58) - 104._dp/3._dp*mono(59) + 55._dp/3._dp*mono(60) - 4*mono(61) - 4*mono(69) + &
      &  16._dp/3._dp*mono(70) - 35._dp/6._dp*mono(71) + 14._dp/3._dp*mono(72) - 2*mono(73)) + inv(5)**2*logeval(6)* &
      & (31._dp/3._dp*mono(3) - 58._dp/3._dp*mono(4) + 56._dp/3._dp*mono(5) - 6*mono(6) + 77._dp/3._dp*mono(16) - &
      &  59._dp/3._dp*mono(17) - 32._dp/3._dp*mono(18) + 83._dp/2._dp*mono(19) - 37._dp/2._dp*mono(20) + 113._dp/ &
      & 6._dp*mono(29) + 89._dp/3._dp*mono(30) - 395._dp/6._dp*mono(31) + 64*mono(32) + 2*mono(33) - 12*mono(34) + 4* &
      & mono(42) + 71._dp/2._dp*mono(43) - 19*mono(44) - 91._dp/6._dp*mono(45) + 161._dp/3._dp*mono(46) - 73._dp/ &
      & 3._dp*mono(47) + 2*mono(48) + 8*mono(56) + 33._dp/2._dp*mono(57) - 85._dp/3._dp*mono(58) + 197._dp/6._dp* &
      & mono(59) - 44._dp/3._dp*mono(60) + 4*mono(61) + 4*mono(69) - 5._dp/3._dp*mono(70) + 13._dp/6._dp*mono(71) - &
      &  17._dp/6._dp*mono(72) + 2*mono(73)))) + zeta2*(g2eval(4)*inv(3)*(-1 + mono(1) + 2*mono(2) - 7*mono(14) + &
      &  19._dp/2._dp*mono(15) + 5._dp/2._dp*mono(16) + mono(17) - mono(28) - 12*mono(29) + 25*mono(30) - 6*mono(31) - &
      &  2*mono(42) + 1._dp/2._dp*mono(43) + 7._dp/2._dp*mono(44)) + inv(3)*(logeval(5)*(-2 - 6*mono(14) - 4* &
      & mono(15) + 8*mono(16) - 4*mono(17) - 10*mono(28) + 8*mono(29) - 4*mono(30) - 2*mono(42)) + logeval(3)*(-3 - 9* &
      & mono(14) + 29._dp/2._dp*mono(15) - 2*mono(16) - 7*mono(28) + 11*mono(29) - 3*mono(42) + 9._dp/2._dp*mono(43) + &
      &  mono(1)*(7 - 4*mono(1) + 9*mono(14) - 29._dp/2._dp*mono(15) + 2*mono(16) + 7*mono(28) - 11*mono(29) + 3* &
      & mono(42) - 9._dp/2._dp*mono(43))) + logeval(6)*(2 + 2*mono(1) - mono(2) + 2*mono(14) + 17*mono(15) - 13* &
      & mono(16) + 3*mono(17) + 10*mono(28) - 8*mono(29) + 13*mono(30) - 6*mono(31) + mono(42) + 4*mono(43) - 2* &
      & mono(44)) + logeval(1)*(2 - 2*mono(1) + mono(2) + 10*mono(14) - 17*mono(15) + 13*mono(16) - 3*mono(17) + 2* &
      & mono(28) + 8*mono(29) - 13*mono(30) + 6*mono(31) + 3*mono(42) - 4*mono(43) + 2*mono(44)) + inv(3)*inv(5)**2*(- &
      & 8*mono(3) + 53._dp/3._dp*mono(4) - 155._dp/6._dp*mono(5) + 12*mono(6) - 20*mono(16) + 167._dp/6._dp*mono(17) - &
      &  223._dp/6._dp*mono(18) - 27._dp/2._dp*mono(19) + 22*mono(20) - 13*mono(29) - 77._dp/6._dp*mono(30) + 68._dp/ &
      & 3._dp*mono(31) - 189._dp/2._dp*mono(32) + 45*mono(33) + 11*mono(34) - 2*mono(42) - 22*mono(43) + 51._dp/2._dp* &
      & mono(44) - 143._dp/2._dp*mono(45) - 31._dp/3._dp*mono(46) + 235._dp/6._dp*mono(47) - 1._dp/2._dp*mono(48) - 4* &
      & mono(56) - 1._dp/2._dp*mono(57) - 5._dp/2._dp*mono(58) - 170._dp/3._dp*mono(59) + 263._dp/6._dp*mono(60) - &
      &  mono(61) - 2*mono(69) + 10*mono(70) - 85._dp/3._dp*mono(71) + 50._dp/3._dp*mono(72) - 1._dp/2._dp* &
      & mono(73)))) + inv(3)*(mono(2)*(-g4eval(48) + (2*g4eval(21) - 2*g4eval(29))*mono(14)**2) + g4eval(32)*(-2* &
      & mono(14)**2 - 2*mono(2)*mono(14)**2 + mono(1)*(4*mono(1)*mono(14) - 2*mono(2)*mono(14) + mono(14)*(-2 + 4* &
      & mono(14)))) + g4eval(25)*(mono(1)*(6*mono(1)*mono(14) - 3*mono(2)*mono(14) + mono(14)*(-11 + 8*mono(14) - 12* &
      & mono(15) - 2*mono(28))) + mono(14)*(4 - 4*mono(14) + 6*mono(15) + mono(28)) + mono(2)*mono(14)*(4 - 4* &
      & mono(14) + 6*mono(15) + mono(28))) + g4eval(20)*(mono(14)*(-4 + 4*mono(14) - 6*mono(15) - mono(28)) + mono(2)* &
      & mono(14)*(-4 + 4*mono(14) - 6*mono(15) - mono(28)) + mono(1)*(-6*mono(1)*mono(14) + 3*mono(2)*mono(14) + &
      &  mono(14)*(11 - 8*mono(14) + 12*mono(15) + 2*mono(28)))) + g4eval(24)*(mono(14)*(-4 + 4*mono(14) - 6* &
      & mono(15) - mono(28)) + mono(2)*mono(14)*(-4 + 4*mono(14) - 6*mono(15) - mono(28)) + mono(1)*(-6*mono(1)* &
      & mono(14) + 3*mono(2)*mono(14) + mono(14)*(11 - 8*mono(14) + 12*mono(15) + 2*mono(28)))) + g4eval(26)* &
      & (mono(14)*(-4 + 4*mono(14) - 6*mono(15) - mono(28)) + mono(2)*mono(14)*(-4 + 4*mono(14) - 6*mono(15) - &
      &  mono(28)) + mono(1)*(-6*mono(1)*mono(14) + 3*mono(2)*mono(14) + mono(14)*(11 - 8*mono(14) + 12*mono(15) + 2* &
      & mono(28)))) + g4eval(42)*(mono(14)*(-4 + 4*mono(14) - 6*mono(15) - mono(28)) + mono(2)*mono(14)*(-4 + 4* &
      & mono(14) - 6*mono(15) - mono(28)) + mono(1)*(-6*mono(1)*mono(14) + 3*mono(2)*mono(14) + mono(14)*(11 - 8* &
      & mono(14) + 12*mono(15) + 2*mono(28)))) + g3eval(10)*(logeval(6)*(mono(1)*(6*mono(1)*mono(14) - 3*mono(2)* &
      & mono(14) + mono(14)*(-11 + 8*mono(14) - 12*mono(15) - 2*mono(28))) + mono(14)*(4 - 4*mono(14) + 6*mono(15) + &
      &  mono(28)) + mono(2)*mono(14)*(4 - 4*mono(14) + 6*mono(15) + mono(28))) + logeval(5)*(mono(14)*(-4 + 4* &
      & mono(14) - 6*mono(15) - mono(28)) + mono(2)*mono(14)*(-4 + 4*mono(14) - 6*mono(15) - mono(28)) + mono(1)*(-6* &
      & mono(1)*mono(14) + 3*mono(2)*mono(14) + mono(14)*(11 - 8*mono(14) + 12*mono(15) + 2*mono(28))))) + mono(14)* &
      & ((-2*g3eval(19) + g3eval(20) + 2*g4eval(21) - 2*g4eval(29))*mono(14) + g3eval(19)*(-1 + 2*mono(28) - 6* &
      & mono(29) + 3*mono(30)) + g3eval(20)*(1._dp/2._dp - mono(28) + 3*mono(29) - 3._dp/2._dp*mono(30))) + &
      &  g3eval(13)*(3._dp/2._dp + mono(14)*(3 + 3*mono(15)) + mono(16) + 2*mono(29) - 1._dp/2._dp*mono(30) + &
      &  mono(15)*(1._dp/2._dp - mono(15) + mono(16) + 2*mono(29) - 1._dp/2._dp*mono(30))) + g2eval(2)*logeval(6)*(- &
      & 3._dp/2._dp + mono(14)*(-3 - 3*mono(15)) - mono(16) - 2*mono(29) + 1._dp/2._dp*mono(30) + mono(15)*(-1._dp/ &
      & 2._dp + mono(15) - mono(16) - 2*mono(29) + 1._dp/2._dp*mono(30))) + mono(1)*((-4*g4eval(21) + 4*g4eval(29))* &
      & mono(1)*mono(14) + (2*g4eval(21) - 2*g4eval(29))*mono(2)*mono(14) + mono(14)*(2*g4eval(21) - 2*g4eval(29) + &
      &  (2*g3eval(19) - g3eval(20) - 4*g4eval(21) + 4*g4eval(29))*mono(14) + g3eval(19)*(1 - 2*mono(28) + 6* &
      & mono(29) - 3*mono(30)) + g3eval(20)*(-1._dp/2._dp + mono(28) - 3*mono(29) + 3._dp/2._dp*mono(30)))) + &
      &  g4eval(9)*(-2 + 2*mono(1) - mono(2) - 2*mono(14) - 5*mono(15) + 7*mono(16) - 3*mono(17) - 10*mono(28) + 20* &
      & mono(29) - 19*mono(30) + 6*mono(31) - mono(42)) + g4eval(47)*(-mono(2) - 4*mono(14) + 12*mono(15) - 14* &
      & mono(16) + 3*mono(17) + 4*mono(28) - 12*mono(29) + 11*mono(30) - 6*mono(31) - mono(42) + 3*mono(43) - 3* &
      & mono(44)) + g4eval(48)*(4*mono(14) - 8*mono(15) + 2*mono(16) - mono(17) - 2*mono(28) + 12*mono(29) - 19* &
      & mono(30) + 6*mono(31) + mono(42) - mono(43) - mono(44)) + g4eval(16)*(-2 + 2*mono(1) - mono(2) + 2*mono(14) - &
      &  16*mono(15) + 17*mono(16) - 6*mono(17) - 14*mono(28) + 34*mono(29) - 35*mono(30) + 12*mono(31) - 2*mono(43) + &
      &  mono(44)) + g4eval(13)*(-2 + 2*mono(1) - mono(2) + 2*mono(14) - 12*mono(15) + 9*mono(16) - 2*mono(17) - 10* &
      & mono(28) + 26*mono(29) - 31*mono(30) + 12*mono(31) - 2*mono(43) + mono(44)) + g4eval(39)*(mono(2) + 4* &
      & mono(14) - 12*mono(15) + 14*mono(16) - 3*mono(17) - 4*mono(28) + 12*mono(29) - 11*mono(30) + 6*mono(31) + &
      &  mono(42) - 3*mono(43) + 3*mono(44)) + g4eval(46)*(mono(2) + 4*mono(14) - 12*mono(15) + 14*mono(16) - 3* &
      & mono(17) - 4*mono(28) + 12*mono(29) - 11*mono(30) + 6*mono(31) + mono(42) - 3*mono(43) + 3*mono(44)) + zeta3* &
      & (-6 + mono(1) - 1._dp/2._dp*mono(2) - 30*mono(14) + 36*mono(15) - 63._dp/2._dp*mono(16) + 9*mono(17) - 6* &
      & mono(28) - 39*mono(29) + 93._dp/2._dp*mono(30) - 18*mono(31) - 9*mono(42) + 7*mono(43) - 7._dp/2._dp* &
      & mono(44)) + g4eval(27)*(-1 + mono(1) - mono(2) - 3*mono(14) + 11._dp/2._dp*mono(15) - 15._dp/2._dp*mono(16) + &
      &  2*mono(17) - mono(28) - 2*mono(30) - mono(42) + 3._dp/2._dp*mono(43) - 3._dp/2._dp*mono(44)) + g4eval(40)* &
      & (1 - mono(1) + mono(2) - 5*mono(14) + 33._dp/2._dp*mono(15) - 25._dp/2._dp*mono(16) + 4*mono(17) + 9* &
      & mono(28) - 28*mono(29) + 34*mono(30) - 12*mono(31) - mono(42) + 5._dp/2._dp*mono(43) - 1._dp/2._dp*mono(44)) + &
      &  g4eval(43)*(-3 + 3*mono(1) - mono(2) - 5*mono(14) - 5._dp/2._dp*mono(15) + 15._dp/2._dp*mono(16) - 3* &
      & mono(17) - 13*mono(28) + 22*mono(29) - 18*mono(30) + 6*mono(31) - 2*mono(42) + 1._dp/2._dp*mono(43) + 1._dp/ &
      & 2._dp*mono(44)) + g4eval(14)*(5 - 5*mono(1) + 4*mono(2) + 11*mono(14) - 7._dp/2._dp*mono(15) - 1._dp/2._dp* &
      & mono(16) + 5*mono(17) + 21*mono(28) - 36*mono(29) + 33*mono(30) - 6*mono(31) + 4*mono(42) - 9._dp/2._dp* &
      & mono(43) + 9._dp/2._dp*mono(44)) + g4eval(19)*(7 - 7*mono(1) + 5*mono(2) + 25*mono(14) - 67._dp/2._dp* &
      & mono(15) + 53._dp/2._dp*mono(16) - 3*mono(17) + 17*mono(28) - 10*mono(29) + 2*mono(30) + 6*mono(31) + 8* &
      & mono(42) - 21._dp/2._dp*mono(43) + 15._dp/2._dp*mono(44)) + g3eval(18)*(logeval(6)*(-mono(2) - 4*mono(14) + &
      &  12*mono(15) - 14*mono(16) + 3*mono(17) + 4*mono(28) - 12*mono(29) + 11*mono(30) - 6*mono(31) - mono(42) + 3* &
      & mono(43) - 3*mono(44)) + logeval(5)*(mono(2) + 4*mono(14) - 12*mono(15) + 14*mono(16) - 3*mono(17) - 4* &
      & mono(28) + 12*mono(29) - 11*mono(30) + 6*mono(31) + mono(42) - 3*mono(43) + 3*mono(44))) + logeval(5)*((2* &
      & g3eval(8) - 2*g3eval(11))*mono(2)*mono(14)**2 + g2eval(2)*(3._dp/2._dp + mono(14)*(3 + 3*mono(15)) + &
      &  mono(16) + 2*mono(29) - 1._dp/2._dp*mono(30) + mono(15)*(1._dp/2._dp - mono(15) + mono(16) + 2*mono(29) - &
      &  1._dp/2._dp*mono(30))) + mono(14)*((-g2eval(5) + 2*g3eval(8) - 2*g3eval(11))*mono(14) + g2eval(5)*(-1._dp/ &
      & 2._dp + mono(28) - 3*mono(29) + 3._dp/2._dp*mono(30))) + mono(1)*((-4*g3eval(8) + 4*g3eval(11))*mono(1)* &
      & mono(14) + (2*g3eval(8) - 2*g3eval(11))*mono(2)*mono(14) + mono(14)*(2*g3eval(8) - 2*g3eval(11) + (g2eval(5) - &
      &  4*g3eval(8) + 4*g3eval(11))*mono(14) + g2eval(5)*(1._dp/2._dp - mono(28) + 3*mono(29) - 3._dp/2._dp* &
      & mono(30)))) + logeval(6)**2*(1 - mono(1) + 1._dp/2._dp*mono(2) + 3*mono(14) - 4*mono(15) + 7._dp/2._dp* &
      & mono(16) - mono(17) + 2*mono(28) - mono(29) + 1._dp/2._dp*mono(30) + mono(42) - mono(43) + 1._dp/2._dp* &
      & mono(44))) + g3eval(16)*(logeval(5)*(3 - 3*mono(1) + mono(2) + 5*mono(14) + 5._dp/2._dp*mono(15) - 15._dp/ &
      & 2._dp*mono(16) + 3*mono(17) + 13*mono(28) - 22*mono(29) + 18*mono(30) - 6*mono(31) + 2*mono(42) - 1._dp/2._dp* &
      & mono(43) - 1._dp/2._dp*mono(44)) + logeval(6)*(-3 + 3*mono(1) - mono(2) - 5*mono(14) - 5._dp/2._dp*mono(15) + &
      &  15._dp/2._dp*mono(16) - 3*mono(17) - 13*mono(28) + 22*mono(29) - 18*mono(30) + 6*mono(31) - 2*mono(42) + &
      &  1._dp/2._dp*mono(43) + 1._dp/2._dp*mono(44))) + logeval(6)*((-2*g3eval(8) + 2*g3eval(11))*mono(2)*mono(14)** &
      & 2 + mono(14)*((g2eval(5) - 2*g3eval(8) + 2*g3eval(11))*mono(14) + g2eval(5)*(1._dp/2._dp - mono(28) + 3* &
      & mono(29) - 3._dp/2._dp*mono(30))) + mono(1)*((4*g3eval(8) - 4*g3eval(11))*mono(1)*mono(14) + (-2*g3eval(8) + &
      &  2*g3eval(11))*mono(2)*mono(14) + mono(14)*(-2*g3eval(8) + 2*g3eval(11) + (-g2eval(5) + 4*g3eval(8) - 4* &
      & g3eval(11))*mono(14) + g2eval(5)*(-1._dp/2._dp + mono(28) - 3*mono(29) + 3._dp/2._dp*mono(30)))) + &
      &  logeval(6)**2*(-1._dp/3._dp + 1._dp/3._dp*mono(1) - 1._dp/6._dp*mono(2) - mono(14) + 4._dp/3._dp*mono(15) - &
      &  7._dp/6._dp*mono(16) + 1._dp/3._dp*mono(17) - 2._dp/3._dp*mono(28) + 1._dp/3._dp*mono(29) - 1._dp/6._dp* &
      & mono(30) - 1._dp/3._dp*mono(42) + 1._dp/3._dp*mono(43) - 1._dp/6._dp*mono(44))) + logeval(3)*(logeval(6)**2* &
      & (1._dp/2._dp + 3._dp/2._dp*mono(14) + 5._dp/4._dp*mono(15) - mono(16) + 5._dp/2._dp*mono(28) - 1._dp/2._dp* &
      & mono(29) + 1._dp/2._dp*mono(42) + 1._dp/4._dp*mono(43) + mono(1)*(-1._dp/2._dp - 3._dp/2._dp*mono(14) - 5._dp/ &
      & 4._dp*mono(15) + mono(16) - 5._dp/2._dp*mono(28) + 1._dp/2._dp*mono(29) - 1._dp/2._dp*mono(42) - 1._dp/4._dp* &
      & mono(43))) + logeval(5)*(logeval(6)*(-1 - 3*mono(14) - 5._dp/2._dp*mono(15) + 2*mono(16) - 5*mono(28) + &
      &  mono(29) - mono(42) - 1._dp/2._dp*mono(43) + mono(1)*(1 + 3*mono(14) + 5._dp/2._dp*mono(15) - 2*mono(16) + 5* &
      & mono(28) - mono(29) + mono(42) + 1._dp/2._dp*mono(43))) + logeval(5)*(3._dp/2._dp - 3._dp/2._dp*mono(1) + &
      &  1._dp/2._dp*mono(2) + 9._dp/2._dp*mono(14) - 13._dp/4._dp*mono(15) - 3._dp/4._dp*mono(16) + mono(17) + &
      &  11._dp/2._dp*mono(28) - 6*mono(29) + 2*mono(30) + 3._dp/2._dp*mono(42) - 5._dp/4._dp*mono(43) + 1._dp/4._dp* &
      & mono(44)))) + logeval(1)*(logeval(5)*logeval(6)*(-2 + 2*mono(1) - mono(2) - 6*mono(14) + 8*mono(15) - 7* &
      & mono(16) + 2*mono(17) - 4*mono(28) + 2*mono(29) - mono(30) - 2*mono(42) + 2*mono(43) - mono(44)) + &
      &  logeval(6)**2*(1 - mono(1) + 1._dp/2._dp*mono(2) + 3*mono(14) - 4*mono(15) + 7._dp/2._dp*mono(16) - &
      &  mono(17) + 2*mono(28) - mono(29) + 1._dp/2._dp*mono(30) + mono(42) - mono(43) + 1._dp/2._dp*mono(44)) + &
      &  logeval(3)*(logeval(6)*(-1 + mono(1) - mono(2) - 3*mono(14) + 3._dp/2._dp*mono(15) + 1._dp/2._dp*mono(16) - &
      &  2*mono(17) - 5*mono(28) + 8*mono(29) - 6*mono(30) - mono(42) + 3._dp/2._dp*mono(43) - 3._dp/2._dp*mono(44)) + &
      &  logeval(5)*(1 - mono(1) + mono(2) + 3*mono(14) - 3._dp/2._dp*mono(15) - 1._dp/2._dp*mono(16) + 2*mono(17) + &
      &  5*mono(28) - 8*mono(29) + 6*mono(30) + mono(42) - 3._dp/2._dp*mono(43) + 3._dp/2._dp*mono(44))) + logeval(1)* &
      & (logeval(5)*(-mono(14)**2 - mono(2)*mono(14)**2 + mono(1)*(2*mono(1)*mono(14) - mono(2)*mono(14) + mono(14)*(- &
      & 1 + 2*mono(14)))) + logeval(6)*(1 - mono(1) + 1._dp/2._dp*mono(2) + 3*mono(14) - 2*mono(15) - 1._dp/2._dp* &
      & mono(16) + mono(17) + 4*mono(28) - 5*mono(29) + 5._dp/2._dp*mono(30) + mono(42) - mono(43) + 1._dp/2._dp* &
      & mono(44)) + logeval(1)*(-1._dp/2._dp + 1._dp/2._dp*mono(1) - 1._dp/4._dp*mono(2) - 3._dp/2._dp*mono(14) + &
      &  7._dp/6._dp*mono(15) - 1._dp/12._dp*mono(16) - 1._dp/3._dp*mono(17) - 11._dp/6._dp*mono(28) + 13._dp/6._dp* &
      & mono(29) - 13._dp/12._dp*mono(30) - 1._dp/2._dp*mono(42) + 1._dp/2._dp*mono(43) - 1._dp/4._dp*mono(44)) + &
      &  logeval(3)*(1._dp/2._dp - 1._dp/2._dp*mono(1) + mono(2) + 3._dp/2._dp*mono(14) - 5._dp/4._dp*mono(15) + &
      &  7._dp/4._dp*mono(16) + mono(17) + 5._dp/2._dp*mono(28) - 5*mono(29) + 11._dp/2._dp*mono(30) + 1._dp/2._dp* &
      & mono(42) - 5._dp/4._dp*mono(43) + 7._dp/4._dp*mono(44)))) + inv(3)*(inv(5)*logeval(6)**2*(53._dp/6._dp* &
      & mono(2) - 5*mono(3) + 7*mono(4) - 3*mono(5) + 59._dp/6._dp*mono(15) + 21*mono(16) - 8*mono(17) + 73._dp/4._dp* &
      & mono(18) - 37._dp/4._dp*mono(19) + mono(28) + 113._dp/4._dp*mono(29) + 31._dp/4._dp*mono(30) + 31._dp/2._dp* &
      & mono(31) + 3*mono(32) - 13._dp/2._dp*mono(33) + 2*mono(42) + 99._dp/4._dp*mono(43) - 8._dp/3._dp*mono(44) + &
      &  24*mono(45) - 63._dp/4._dp*mono(46) + 2*mono(47) + mono(56) + 55._dp/12._dp*mono(57) + 45._dp/4._dp* &
      & mono(58) - 17._dp/2._dp*mono(59) + 3._dp/2._dp*mono(60) + 1._dp/2._dp*mono(70) + 1._dp/2._dp*mono(71) - 1._dp/ &
      & 2._dp*mono(72)) + logeval(1)*(logeval(5)*(-2*inv(5)*mono(1)*mono(14) + inv(5)*(11._dp/2._dp*mono(2)*mono(14) - &
      &  1._dp/2._dp*mono(3)*mono(14) - 2*mono(4)*mono(14) + mono(14)*(-2*mono(14) + 2*mono(15) + 12*mono(16) - &
      &  11._dp/2._dp*mono(17) - 3._dp/2._dp*mono(18) - mono(19) - 4*mono(28) + 25._dp/2._dp*mono(29) - 3._dp/2._dp* &
      & mono(30) + 21._dp/2._dp*mono(31) - 15*mono(32) + 7._dp/2._dp*mono(33) - 2*mono(42) + 5*mono(43) + 11* &
      & mono(44) - 25._dp/2._dp*mono(45) + 5._dp/2._dp*mono(46) + mono(57) + mono(58) - mono(59)))) + inv(5)* &
      & logeval(1)*(-25._dp/3._dp*mono(2) + 151._dp/12._dp*mono(3) - 253._dp/24._dp*mono(4) + 3*mono(5) - 34._dp/ &
      & 3._dp*mono(15) - 19._dp/6._dp*mono(16) + 359._dp/24._dp*mono(17) - 153._dp/8._dp*mono(18) + 11._dp/2._dp* &
      & mono(19) - 3*mono(28) - 43._dp/2._dp*mono(29) + 73._dp/4._dp*mono(30) - 61._dp/8._dp*mono(31) - 67._dp/8._dp* &
      & mono(32) + 5._dp/2._dp*mono(33) - 6*mono(42) - 37._dp/4._dp*mono(43) + 35._dp/3._dp*mono(44) - 127._dp/24._dp* &
      & mono(45) - 157._dp/24._dp*mono(46) + 9._dp/4._dp*mono(47) - 3*mono(56) - 4._dp/3._dp*mono(57) + 91._dp/12._dp* &
      & mono(58) - 211._dp/24._dp*mono(59) + 9._dp/4._dp*mono(60)) + inv(5)*logeval(6)*(22._dp/3._dp*mono(2) - 16._dp/ &
      & 3._dp*mono(3) + 8._dp/3._dp*mono(4) + 28._dp/3._dp*mono(15) + 67._dp/6._dp*mono(16) - 77._dp/6._dp*mono(17) + &
      &  10*mono(18) + 2*mono(28) + 20*mono(29) - 6*mono(30) - 5._dp/2._dp*mono(31) + 19._dp/2._dp*mono(32) + &
      &  mono(33) + 4*mono(42) + 19._dp/2._dp*mono(43) - 43._dp/6._dp*mono(44) - 47._dp/6._dp*mono(45) + 53._dp/3._dp* &
      & mono(46) - 7._dp/2._dp*mono(47) + 2*mono(56) + 7._dp/3._dp*mono(57) - 49._dp/3._dp*mono(58) + 91._dp/6._dp* &
      & mono(59) - 5._dp/2._dp*mono(60) - mono(70) - mono(71) + mono(72))) + g3eval(10)*inv(5)**2*(-53._dp/6._dp* &
      & mono(3) + 22._dp/3._dp*mono(4) - 19._dp/6._dp*mono(5) - 44._dp/3._dp*mono(16) - 107._dp/6._dp*mono(17) + &
      &  20._dp/3._dp*mono(18) + 9*mono(19) - 15._dp/2._dp*mono(20) - 13._dp/3._dp*mono(29) - 319._dp/6._dp*mono(30) - &
      &  2._dp/3._dp*mono(31) + 15._dp/2._dp*mono(32) + 6*mono(33) - 7*mono(34) + 2*mono(42) - 53._dp/2._dp*mono(43) - &
      &  40*mono(44) + 1._dp/6._dp*mono(45) + 25._dp/3._dp*mono(46) + 1._dp/3._dp*mono(47) - mono(48) + 4*mono(56) - &
      &  65._dp/2._dp*mono(57) - 19._dp/6._dp*mono(58) - 101._dp/6._dp*mono(59) + 97._dp/6._dp*mono(60) - mono(61) + &
      &  2*mono(69) - 59._dp/6._dp*mono(70) - 61._dp/6._dp*mono(71) + 22._dp/3._dp*mono(72) + mono(73) - mono(84) - &
      &  mono(85) + mono(86)) + logeval(5)*(inv(5)*logeval(6)*(-14*mono(2) + 41._dp/3._dp*mono(3) - 95._dp/6._dp* &
      & mono(4) + 6*mono(5) - 16*mono(15) - 82._dp/3._dp*mono(16) + 151._dp/6._dp*mono(17) - 42*mono(18) + 37._dp/ &
      & 2._dp*mono(19) - 2*mono(28) - 91._dp/2._dp*mono(29) + 13._dp/2._dp*mono(30) - 51._dp/2._dp*mono(31) - 23._dp/ &
      & 2._dp*mono(32) + 13*mono(33) - 4*mono(42) - 77._dp/2._dp*mono(43) + 20*mono(44) - 299._dp/6._dp*mono(45) + &
      &  89._dp/3._dp*mono(46) - 4*mono(47) - 2*mono(56) - 11._dp/2._dp*mono(57) - 113._dp/6._dp*mono(58) + 91._dp/ &
      & 6._dp*mono(59) - 3*mono(60) - mono(70) - mono(71) + mono(72)) + inv(5)**2*logeval(5)*(11._dp/6._dp*mono(3) + &
      &  25._dp/6._dp*mono(16) + 23._dp/4._dp*mono(17) - 1._dp/4._dp*mono(18) + 43._dp/12._dp*mono(29) + 47._dp/4._dp* &
      & mono(30) + 5*mono(31) + 3._dp/4._dp*mono(32) + 1._dp/4._dp*mono(33) - 1._dp/2._dp*mono(34) + mono(42) + &
      &  37._dp/4._dp*mono(43) + 39._dp/4._dp*mono(44) + 5._dp/6._dp*mono(45) + 29._dp/4._dp*mono(46) - 23._dp/4._dp* &
      & mono(47) + mono(48) + 2*mono(56) + 8*mono(57) - 13._dp/12._dp*mono(58) + 25._dp/2._dp*mono(59) - 35._dp/4._dp* &
      & mono(60) + 3._dp/2._dp*mono(61) + mono(69) + 4._dp/3._dp*mono(70) + 19._dp/4._dp*mono(71) - 11._dp/4._dp* &
      & mono(72) + 1._dp/2._dp*mono(84) + 1._dp/2._dp*mono(85) - 1._dp/2._dp*mono(86)))))))))) + Cf_col*(LL*(LL*inv(4)* &
      & (nn_f*tr_col*(-2._dp/3._dp + 1._dp/3._dp*mono(1)) + nn_h*tr_col*(-4._dp/3._dp + 2._dp/3._dp*mono(1))) + inv(4)*(nn_h*tr_col*(- &
      & 1._dp/3._dp*inv(5)**2*mono(1) + logeval(3)*(8._dp/3._dp - 4._dp/3._dp*mono(1)) + g2eval(4)*inv(3)*(4._dp/ &
      & 3._dp - 4._dp/3._dp*mono(1) + 2._dp/3._dp*mono(2)) + inv(3)*(logeval(5)*(-4._dp/3._dp + 4._dp/3._dp*mono(1) - &
      &  2._dp/3._dp*mono(2)) + logeval(6)*(4._dp/3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2)) + logeval(1)* &
      & (4._dp/3._dp - 4._dp/3._dp*mono(1) + 2._dp/3._dp*mono(2))) + inv(5)**2*(-2*mono(2) + 2._dp/3._dp*mono(3) - 4* &
      & mono(15) + 2._dp/3._dp*mono(16) - 4._dp/3._dp*mono(28) - 1._dp/3._dp*mono(29))) + nn_f*tr_col*(-1._dp/3._dp*inv(5)** &
      & 2*mono(1) + logeval(3)*(8._dp/3._dp - 4._dp/3._dp*mono(1)) + g2eval(4)*inv(3)*(4._dp/3._dp - 4._dp/3._dp* &
      & mono(1) + 2._dp/3._dp*mono(2)) + inv(3)*(-4._dp/3._dp*logeval(5) + logeval(6)*(4._dp/3._dp + 4._dp/3._dp* &
      & mono(1) - 2._dp/3._dp*mono(2)) + logeval(1)*(8._dp/3._dp - 8._dp/3._dp*mono(1) + 4._dp/3._dp*mono(2))) + &
      &  inv(5)**2*(-38._dp/9._dp*mono(2) + 28._dp/9._dp*mono(3) - 76._dp/9._dp*mono(15) + 50._dp/9._dp*mono(16) - &
      &  32._dp/9._dp*mono(28) + 19._dp/9._dp*mono(29))))) + inv(4)*(nn_h*tr_col*(logeval(3)*logeval(5)*(-8._dp/3._dp + &
      &  4._dp/3._dp*mono(1)) + g2eval(4)*inv(3)*logeval(5)*(-4._dp/3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp* &
      & mono(2)) + inv(3)*(logeval(1)*logeval(5)*(-4._dp/3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2)) + &
      &  logeval(5)*(4._dp/3._dp*logeval(5) + logeval(6)*(-4._dp/3._dp - 4._dp/3._dp*mono(1) + 2._dp/3._dp* &
      & mono(2)))) + logeval(5)*(1._dp/3._dp*inv(5)**2*mono(1) + inv(5)**2*(2*mono(2) - 2._dp/3._dp*mono(3) + 4* &
      & mono(15) - 2._dp/3._dp*mono(16) + 4._dp/3._dp*mono(28) + 1._dp/3._dp*mono(29)))) + nn_f*tr_col*(zeta2*(8._dp/3._dp - &
      &  4._dp/3._dp*mono(1)) + g3eval(5)*inv(3)*(-4._dp/3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2)) + &
      &  g3eval(6)*inv(3)*(-4._dp/3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2)) + g2eval(4)*inv(3)*(logeval(6)*(- &
      & 8._dp/3._dp + 8._dp/3._dp*mono(1) - 4._dp/3._dp*mono(2)) + logeval(5)*(4._dp/3._dp - 4._dp/3._dp*mono(1) + &
      &  2._dp/3._dp*mono(2))) + logeval(3)*(2._dp/3._dp*inv(5)**2*mono(1) + logeval(3)*(-8._dp/3._dp + 4._dp/3._dp* &
      & mono(1)) + inv(5)**2*(76._dp/9._dp*mono(2) - 56._dp/9._dp*mono(3) + 152._dp/9._dp*mono(15) - 100._dp/9._dp* &
      & mono(16) + 64._dp/9._dp*mono(28) - 38._dp/9._dp*mono(29))) + inv(3)*(-8._dp/3._dp*logeval(6)**2 + g3eval(16)* &
      & (-8._dp/3._dp + 8._dp/3._dp*mono(1) - 4._dp/3._dp*mono(2)) + g3eval(12)*(-4._dp/3._dp + 4._dp/3._dp*mono(1) - &
      &  2._dp/3._dp*mono(2)) + g3eval(10)*(8._dp/3._dp - 8._dp/3._dp*mono(1) + 4._dp/3._dp*mono(2)) + g3eval(15)* &
      & (8._dp/3._dp - 8._dp/3._dp*mono(1) + 4._dp/3._dp*mono(2)) + logeval(3)*(logeval(6)*(-4._dp/3._dp - 4*mono(1) + &
      &  2*mono(2)) + logeval(5)*(4._dp/3._dp + 4._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2))) + logeval(5)*(-2._dp/ &
      & 3._dp*logeval(5) + logeval(6)*(4 - 4._dp/3._dp*mono(1) + 2._dp/3._dp*mono(2))) + logeval(1)*(logeval(3)*(-4 + &
      &  4*mono(1) - 2*mono(2)) + logeval(6)*(-8._dp/3._dp + 8._dp/3._dp*mono(1) - 4._dp/3._dp*mono(2)) + logeval(1)* &
      & (5._dp/3._dp - 5._dp/3._dp*mono(1) + 5._dp/6._dp*mono(2))) + inv(5)**2*(-43._dp/18._dp*mono(2) - 209._dp/ &
      & 27._dp*mono(3) + 151._dp/27._dp*mono(4) - 10._dp/3._dp*mono(15) - 400._dp/27._dp*mono(16) + 245._dp/27._dp* &
      & mono(17) - 2*mono(28) - 134._dp/27._dp*mono(29) + 131._dp/54._dp*mono(30)))) + nn_f*tr_col*inv(4)*(g2eval(4)* &
      & inv(3)**2*(29._dp/9._dp*mono(1) - 38._dp/9._dp*mono(2) + 28._dp/9._dp*mono(3) + 2*mono(14) + 17._dp/9._dp* &
      & mono(15) - 38._dp/9._dp*mono(16) + 28._dp/9._dp*mono(17) + 2._dp/3._dp*mono(29)) + inv(3)**2*(inv(5)**2* &
      & logeval(1)*(19._dp/3._dp*mono(3) - 8*mono(4) + 5*mono(5) + 12*mono(16) - 23._dp/3._dp*mono(17) + 2._dp/3._dp* &
      & mono(18) + 5*mono(19) + 3*mono(29) + 34._dp/3._dp*mono(30) - 13*mono(31) + 26._dp/3._dp*mono(32) - 2* &
      & mono(42) + 9*mono(43) - 20._dp/3._dp*mono(44) + 3*mono(45)) + inv(5)**2*logeval(5)*(-32._dp/9._dp*mono(3) - &
      &  76._dp/9._dp*mono(16) - 20._dp/9._dp*mono(17) - 2._dp/3._dp*mono(18) - 65._dp/9._dp*mono(29) - 28._dp/9._dp* &
      & mono(30) - 5._dp/3._dp*mono(31) - 2._dp/3._dp*mono(32) - 2*mono(42) - 17._dp/9._dp*mono(43) - 2._dp/3._dp* &
      & mono(44) - mono(45) - 2._dp/3._dp*mono(57)) + inv(5)**2*logeval(6)*(35._dp/9._dp*mono(3) + 38._dp/9._dp* &
      & mono(4) - 28._dp/9._dp*mono(5) + 76._dp/9._dp*mono(16) + 11*mono(17) - 2._dp/3._dp*mono(18) - 28._dp/9._dp* &
      & mono(19) + 65._dp/9._dp*mono(29) + 20._dp/3._dp*mono(30) + 8*mono(31) - 44._dp/9._dp*mono(32) + 2*mono(42) + &
      &  17._dp/9._dp*mono(43) + 38._dp/9._dp*mono(44) - 10._dp/9._dp*mono(45) + 2._dp/3._dp*mono(57))))) + Cf_col*(LL* &
      & (LL*inv(4)*(-3 + 1._dp/2._dp*mono(1) + logeval(3)*(-4 + 2*mono(1)) + inv(3)*logeval(1)*(-2 + 3*mono(1) - &
      &  3._dp/2._dp*mono(2))) + inv(4)*(1._dp/4._dp*inv(5)**2*mono(1) + g3eval(6)*(-4 + 2*mono(1)) + g3eval(5)*(-6 + &
      &  3*mono(1)) + zeta2*(-10 + 5*mono(1)) + g2eval(4)*inv(3)*(logeval(5)*(-4 + 4*mono(1) - 2*mono(2)) + &
      &  logeval(6)*(4 - 4*mono(1) + 2*mono(2))) + inv(3)*(logeval(5)*(2*logeval(5) + logeval(6)*(-4 + 6*mono(1) - 3* &
      & mono(2))) + g3eval(10)*(-4 + 6*mono(1) - 3*mono(2)) + g3eval(15)*(-4 + 4*mono(1) - 2*mono(2)) + g3eval(12)* &
      & (4 - 4*mono(1) + 2*mono(2)) + g3eval(16)*(4 - 4*mono(1) + 2*mono(2)) + g3eval(18)*(4 - 4*mono(1) + 2* &
      & mono(2)) + logeval(6)**2*(2 - 3*mono(1) + 3._dp/2._dp*mono(2)) + logeval(3)*(logeval(6)*(4 + 12*mono(1) - 6* &
      & mono(2)) + logeval(5)*(-4 - 4*mono(1) + 2*mono(2))) + logeval(1)*(logeval(1)*(-2 + 4*mono(1) - 2*mono(2)) + &
      &  logeval(6)*(4 - 6*mono(1) + 3*mono(2)) + logeval(3)*(16 - 16*mono(1) + 8*mono(2)))) + logeval(3)*(logeval(3)* &
      & (12 - 6*mono(1)) + inv(5)**2*(-5*mono(2) - 8*mono(15) - 2*mono(28)) + mono(1)*(inv(5)**2*mono(1) + inv(5)**2* &
      & (-1 + 5*mono(2) + 8*mono(15) + 2*mono(28)))) + inv(5)**2*(-27._dp/2._dp*mono(2) + 19._dp/2._dp*mono(3) - 24* &
      & mono(15) + 33._dp/2._dp*mono(16) - 11*mono(28) + 29._dp/4._dp*mono(29)) + inv(4)*(g2eval(4)*inv(3)*inv(5)**2* &
      & (2*mono(2) - 2*mono(3) - mono(4) + 6*mono(15) - 2*mono(16) - 9*mono(17) + 2*mono(18) + 3*mono(28) + 6* &
      & mono(29) - 14*mono(30) + 2*mono(31) + 3*mono(42) - 3*mono(43) - mono(44)) + inv(3)*(inv(5)**2*logeval(1)*(3* &
      & mono(2) + 6*mono(3) - 5*mono(4) + 4*mono(15) + 15*mono(16) + mono(17) - 8*mono(18) + 2*mono(28) + 8*mono(29) + &
      &  16*mono(30) - 14*mono(31) + 2*mono(42) + 7*mono(43) - 5*mono(44)) + inv(5)**2*logeval(6)*(2*mono(2) + 6* &
      & mono(3) - mono(4) + 6*mono(15) + 14*mono(16) + mono(17) + mono(18) + 3*mono(28) + 14*mono(29) + 6*mono(30) + &
      &  2*mono(31) - mono(32) + 3*mono(42) + 7*mono(43) + 2*mono(44) - 2*mono(45) + 2*mono(57) - mono(58)) + inv(5)** &
      & 2*logeval(5)*(-2*mono(2) - 6*mono(15) - 2*mono(16) + 3*mono(17) - 2*mono(18) - 3*mono(28) - 8*mono(29) + 5* &
      & mono(30) - 4*mono(31) + mono(32) - 3*mono(42) - mono(43) - 3*mono(44) + 2*mono(45) - 2*mono(57) + &
      &  mono(58)))))) + inv(4)*(logeval(1)*logeval(2)*(8 - 4*mono(1)) + logeval(3)**3*(-8 + 4*mono(1)) + g3eval(5)* &
      & inv(3)*logeval(3)*(4 + 4*mono(1) - 2*mono(2)) + g3eval(4)*(-8 + 4*mono(1) + inv(3)*logeval(1)*(8 - 8*mono(1) + &
      &  4*mono(2))) + inv(3)*(g4eval(12)*(-16 + 16*mono(1) - 8*mono(2)) + logeval(5)**2*(2*logeval(5) + logeval(6)*(- &
      & 2 - 2*mono(1) + mono(2))) + g3eval(12)*(logeval(6)*(-16 + 16*mono(1) - 8*mono(2)) + logeval(5)*(12 - 12* &
      & mono(1) + 6*mono(2)))) + inv(4)*(g3eval(6)*inv(3)*logeval(3)*(2 - 2*mono(1) + 2*mono(2) + 2*mono(14) - 3* &
      & mono(15) + 3*mono(16)) + g2eval(4)*inv(3)*(logeval(5)*logeval(6)*(2 + 2*mono(14) + mono(1)*(-2 - 2*mono(14) - &
      &  mono(15)) + mono(15)) + logeval(6)**2*(-3 + 3*mono(1) - mono(2) - 3*mono(14) + 5._dp/2._dp*mono(15) - 1._dp/ &
      & 2._dp*mono(16))) + inv(3)*(g4eval(31)*(-12 + 12*mono(1) - 8*mono(2) - 12*mono(14) + 14*mono(15) - 10* &
      & mono(16)) + g4eval(28)*(-14 + 14*mono(1) - 8*mono(2) - 14*mono(14) + 15*mono(15) - 9*mono(16)) + g4eval(38)*(- &
      & 6 + 6*mono(1) - 2*mono(2) - 6*mono(14) + 5*mono(15) - mono(16)) + g4eval(41)*(2 - 2*mono(1) + 2*mono(2) + 2* &
      & mono(14) - 3*mono(15) + 3*mono(16)) + g4eval(30)*(12 - 12*mono(1) + 8*mono(2) + 12*mono(14) - 14*mono(15) + &
      &  10*mono(16)) + logeval(1)*logeval(3)**2*(-19 + 19*mono(1) - 9*mono(2) - 19*mono(14) + 37._dp/2._dp*mono(15) - &
      &  17._dp/2._dp*mono(16)) + g3eval(15)*(logeval(5)*(-2 - 2*mono(14) - mono(15) + mono(1)*(2 + 2*mono(14) + &
      &  mono(15))) + logeval(6)*(6 - 6*mono(1) + 2*mono(2) + 6*mono(14) - 5*mono(15) + mono(16))) + logeval(3)**2* &
      & (logeval(5)*(7 + 5*mono(1) - 2*mono(2) + 7*mono(14) + 9._dp/2._dp*mono(15) - 3._dp/2._dp*mono(16)) + &
      &  logeval(6)*(-7 - 17*mono(1) + 8*mono(2) - 7*mono(14) - 33._dp/2._dp*mono(15) + 15._dp/2._dp*mono(16))) + &
      &  inv(5)**2*(-39._dp/8._dp*mono(2) + 7._dp/4._dp*mono(3) - 15._dp/2._dp*mono(4) - 19._dp/2._dp*mono(15) - &
      &  7._dp/8._dp*mono(16) - 18*mono(17) - 7._dp/2._dp*mono(18) - 9._dp/2._dp*mono(28) - 8*mono(29) - 89._dp/8._dp* &
      & mono(30) - 33._dp/4._dp*mono(31) - 9._dp/2._dp*mono(42) - 5._dp/2._dp*mono(43) - 25._dp/8._dp*mono(44) - &
      &  1._dp/2._dp*mono(45))) + logeval(3)*(inv(5)**3*(-1._dp/2._dp*mono(2) + 7*mono(3) + 5*mono(15) + 57._dp/2._dp* &
      & mono(16) - 8*mono(17) + 4*mono(28) + 105._dp/2._dp*mono(29) - 31._dp/2._dp*mono(30) - 7._dp/2._dp*mono(31) + &
      &  51._dp/2._dp*mono(42) + 19._dp/2._dp*mono(43) - 10*mono(44) - 1._dp/2._dp*mono(45) + 19._dp/2._dp*mono(56) - &
      &  2*mono(57) - 3._dp/2._dp*mono(58)) + inv(5)**3*mono(1)*(1._dp/2._dp*mono(2) - 7*mono(3) - 5*mono(15) - &
      &  57._dp/2._dp*mono(16) + 8*mono(17) - 4*mono(28) - 105._dp/2._dp*mono(29) + 31._dp/2._dp*mono(30) + 7._dp/ &
      & 2._dp*mono(31) - 51._dp/2._dp*mono(42) - 19._dp/2._dp*mono(43) + 10*mono(44) + 1._dp/2._dp*mono(45) - 19._dp/ &
      & 2._dp*mono(56) + 2*mono(57) + 3._dp/2._dp*mono(58))) + inv(4)*(g2eval(4)*inv(3)**2*inv(5)*(23._dp/4._dp* &
      & mono(2) - 7._dp/2._dp*mono(3) + 11._dp/2._dp*mono(4) + 21._dp/4._dp*mono(15) - 12*mono(16) + 52*mono(17) - 25* &
      & mono(18) + 1._dp/2._dp*mono(28) - 4*mono(29) + 171._dp/4._dp*mono(30) - 39._dp/2._dp*mono(31) - 11._dp/2._dp* &
      & mono(32) + 1._dp/2._dp*mono(42) + 57._dp/4._dp*mono(43) - 16*mono(44) - 3._dp/2._dp*mono(57) - 3._dp/2._dp* &
      & mono(58)) + logeval(3)**2*(inv(5)**2*mono(1) + inv(5)**2*(13*mono(2) - 17._dp/2._dp*mono(3) - mono(4) + 29* &
      & mono(15) - mono(16) + 2*mono(17) - 12*mono(18) + 12*mono(28) + 53._dp/2._dp*mono(29) + 23*mono(30) - 71._dp/ &
      & 2._dp*mono(31) + mono(32) + 13*mono(42) + 37*mono(43) - 34*mono(44) + 2*mono(45) + 13*mono(56) - 19._dp/2._dp* &
      & mono(57) + mono(58))) + g3eval(6)*inv(3)**2*inv(5)**2*(-2*mono(3) - 36*mono(4) + 33*mono(5) - 10*mono(6) + 8* &
      & mono(16) - 102*mono(17) + 54*mono(18) - 34*mono(19) + 14*mono(20) + 10*mono(29) - 63*mono(30) - 21*mono(31) - &
      &  53*mono(32) + 41*mono(33) - 4*mono(34) + 4*mono(42) - 9*mono(43) - 33*mono(44) - 51*mono(45) + 37*mono(46) - &
      &  8*mono(47) + 4*mono(56) - 15*mono(57) - 6*mono(58) + 6*mono(59) - 4*mono(60)) + inv(4)*(g3eval(6)*inv(3)* &
      & (logeval(6)*(-6 + 12*mono(1) - 7*mono(2) - 22*mono(14) + 49*mono(15) - 34*mono(16) + 4*mono(17) - 8*mono(28) + &
      &  2*mono(29) + 19*mono(30) - 16*mono(31) - 12*mono(42) + 25*mono(43) - 14*mono(44)) + logeval(1)*(4 - 10* &
      & mono(1) + 8*mono(2) + 12*mono(14) - 29*mono(15) + 19*mono(16) + 4*mono(17) + 16*mono(28) - 44*mono(29) + 34* &
      & mono(30) + 4*mono(42) - 13*mono(43) + 11*mono(44)) + logeval(5)*(6 - 8*mono(1) + 5*mono(2) + 22*mono(14) - 37* &
      & mono(15) + 28*mono(16) - 4*mono(17) + 8*mono(28) + 10*mono(29) - 25*mono(30) + 16*mono(31) + 12*mono(42) - 21* &
      & mono(43) + 12*mono(44))) + g3eval(5)*(g2eval(4)*inv(3)*(-4 - 12*mono(14) - 6*mono(15) + 4*mono(16) - 16* &
      & mono(28) - 4*mono(42) - 2*mono(43) + mono(1)*(4 + 12*mono(14) + 6*mono(15) - 4*mono(16) + 16*mono(28) + 4* &
      & mono(42) + 2*mono(43))) + inv(3)*(logeval(5)*(-8 + 4*mono(1) - 2*mono(2) - 28*mono(14) + 32*mono(15) - 34* &
      & mono(16) + 12*mono(17) - 6*mono(28) - 40*mono(29) + 44*mono(30) - 16*mono(31) - 14*mono(42) + 16*mono(43) - 8* &
      & mono(44)) + logeval(6)*(12*mono(1) - 6*mono(2) + 32*mono(15) - 10*mono(16) - 4*mono(17) - 4*mono(28) + 44* &
      & mono(29) - 22*mono(30) + 12*mono(43) - 6*mono(44)) + logeval(1)*(-2*mono(1) + mono(2) - 2*mono(15) - 5* &
      & mono(16) + 4*mono(17) + 4*mono(28) - 14*mono(29) + 7*mono(30) - 2*mono(43) + mono(44)) + inv(5)**2*(-10* &
      & mono(2) + 14*mono(3) - 21*mono(4) + 10*mono(5) - 22*mono(15) + 27*mono(16) - 86*mono(17) + 51*mono(18) - 4* &
      & mono(19) - 11*mono(28) + 4*mono(29) - 113*mono(30) + 36*mono(31) + 29*mono(32) - 10*mono(33) - 4*mono(42) - &
      &  64*mono(43) - 52*mono(44) + 85*mono(45) - 26*mono(46) + mono(47) - 6*mono(56) - 66*mono(57) + 65*mono(58) - &
      &  20*mono(59) + 2*mono(60) - 9*mono(69) + 9*mono(70) - 3*mono(71) + mono(72) + mono(83)))) + zeta2*(g2eval(4)* &
      & inv(3)*(18 - 18*mono(1) + 4*mono(2) + 50*mono(14) - 29*mono(15) - 21*mono(16) + 12*mono(17) + 72*mono(28) - &
      &  96*mono(29) + 52*mono(30) - 16*mono(31) + 12*mono(42) - mono(43) - 7*mono(44)) + inv(3)*(logeval(5)*(-8 - 24* &
      & mono(14) + 8*mono(15) - 16*mono(16) + 8*mono(17) - 16*mono(28) - 16*mono(29) + 8*mono(30) - 8*mono(42)) + &
      &  logeval(6)*(12 + 4*mono(1) - 2*mono(2) + 32*mono(14) + 28*mono(15) - 26*mono(16) + 8*mono(17) + 50*mono(28) - &
      &  32*mono(29) + 40*mono(30) - 16*mono(31) + 6*mono(42) + 16*mono(43) - 8*mono(44)) + logeval(3)*(-2 + 18* &
      & mono(1) - 8*mono(2) - 6*mono(14) + 49*mono(15) - 15*mono(16) - 4*mono(17) - 10*mono(28) + 60*mono(29) - 26* &
      & mono(30) - 2*mono(42) + 17*mono(43) - 7*mono(44)) + logeval(1)*(12 - 16*mono(1) + 8*mono(2) + 40*mono(14) - &
      &  64*mono(15) + 44*mono(16) - 8*mono(17) + 22*mono(28) - 4*mono(29) - 22*mono(30) + 16*mono(31) + 18*mono(42) - &
      &  28*mono(43) + 14*mono(44)) + inv(3)*inv(5)**2*(10*mono(3) - 64*mono(4) + 68*mono(5) - 24*mono(6) + 36* &
      & mono(16) - 151*mono(17) + 40*mono(18) + 68*mono(19) - 44*mono(20) + 24*mono(29) - 53*mono(30) - 164*mono(31) + &
      &  125*mono(32) - 15*mono(33) - 22*mono(34) + 4*mono(42) + 12*mono(43) - 96*mono(44) - 52*mono(45) + 49* &
      & mono(46) - 28*mono(47) + mono(48) + 8*mono(56) - 16*mono(57) - 33*mono(58) - 20*mono(59) - mono(60) + 2* &
      & mono(61) + 4*mono(69) - 8*mono(70) - 11*mono(71) - mono(72) + mono(73) - mono(84)))) + g2eval(4)*inv(3)* &
      & (logeval(5)**2*(3 - 3*mono(1) + mono(2) + 9*mono(14) - 13._dp/2._dp*mono(15) - 3._dp/2._dp*mono(16) + 2* &
      & mono(17) + 11*mono(28) - 12*mono(29) + 4*mono(30) + 3*mono(42) - 5._dp/2._dp*mono(43) + 1._dp/2._dp* &
      & mono(44)) + inv(3)*(inv(5)**2*logeval(6)*(-3*mono(3) + 20*mono(4) - 20*mono(5) + 10*mono(6) - 18*mono(16) + &
      &  59*mono(17) - 42*mono(18) + 39*mono(19) - 4*mono(20) - 21*mono(29) + 22*mono(30) + 23*mono(31) + 22* &
      & mono(32) + 29*mono(33) - 10*mono(34) - 8*mono(42) - 23*mono(43) + 44*mono(44) + mono(45) + 59*mono(46) - 14* &
      & mono(47) + mono(48) - 16*mono(56) + 11*mono(57) + 2*mono(58) + 23*mono(59) + 4*mono(60) + mono(61) - 8* &
      & mono(69) + 14*mono(70) - 15*mono(71) + 12*mono(72) - mono(73) - 2*mono(84) + 2*mono(85) - mono(86)) + inv(5)** &
      & 2*logeval(5)*(mono(3) - 18*mono(4) + 21*mono(5) - 10*mono(6) + 12*mono(16) - 61*mono(17) + 55*mono(18) - 39* &
      & mono(19) + 4*mono(20) + 18*mono(29) - 40*mono(30) - 7*mono(31) - 4*mono(32) - 32*mono(33) + 10*mono(34) + 8* &
      & mono(42) + 14*mono(43) - 59*mono(44) + 30*mono(45) - 54*mono(46) + 12*mono(47) - mono(48) + 16*mono(56) - 20* &
      & mono(57) - 2*mono(58) - 7*mono(59) - 6*mono(60) - mono(61) + 8*mono(69) - 17*mono(70) + 18*mono(71) - 11* &
      & mono(72) + mono(73) + 2*mono(84) - 2*mono(85) + mono(86)))) + inv(3)*(mono(2)*(2*g4eval(48) + (-4*g4eval(21) + &
      &  4*g4eval(29))*mono(14)**2) + g2eval(2)*logeval(6)*(3 + mono(14)*(6 + 6*mono(15)) + 2*mono(16) + 4*mono(29) + &
      &  mono(15)*(1 - 2*mono(15) + 2*mono(16) + 4*mono(29) - mono(30)) - mono(30)) + g3eval(13)*(-3 + mono(14)*(-6 - &
      &  6*mono(15)) - 2*mono(16) - 4*mono(29) + mono(30) + mono(15)*(-1 + 2*mono(15) - 2*mono(16) - 4*mono(29) + &
      &  mono(30))) + mono(14)*((4*g3eval(19) - 2*g3eval(20) - 4*g4eval(21) + 4*g4eval(29))*mono(14) + g3eval(19)*(2 - &
      &  4*mono(28) + 12*mono(29) - 6*mono(30)) + g3eval(20)*(-1 + 2*mono(28) - 6*mono(29) + 3*mono(30))) + mono(1)* &
      & ((8*g4eval(21) - 8*g4eval(29))*mono(1)*mono(14) + (-4*g4eval(21) + 4*g4eval(29))*mono(2)*mono(14) + mono(14)* &
      & (-4*g4eval(21) + 4*g4eval(29) + (-4*g3eval(19) + 2*g3eval(20) + 8*g4eval(21) - 8*g4eval(29))*mono(14) + &
      &  g3eval(20)*(1 - 2*mono(28) + 6*mono(29) - 3*mono(30)) + g3eval(19)*(-2 + 4*mono(28) - 12*mono(29) + 6* &
      & mono(30)))) + g4eval(47)*(-4 - 16*mono(14) + 10*mono(15) - 8*mono(16) + 2*mono(28) - 34*mono(29) + 16* &
      & mono(30) - 10*mono(42) + mono(1)*(4 + 16*mono(14) - 10*mono(15) + 8*mono(16) - 2*mono(28) + 34*mono(29) - 16* &
      & mono(30) + 10*mono(42) - 4*mono(43)) + 4*mono(43)) + g4eval(40)*(2 - 2*mono(14) + 29*mono(15) - 20*mono(16) + &
      &  38*mono(28) - 62*mono(29) + 32*mono(30) - 10*mono(42) + mono(1)*(-2 + 2*mono(14) - 29*mono(15) + 20* &
      & mono(16) - 38*mono(28) + 62*mono(29) - 32*mono(30) + 10*mono(42) - 13*mono(43)) + 13*mono(43)) + g4eval(46)* &
      & (4 + 16*mono(14) - 10*mono(15) + 8*mono(16) - 2*mono(28) + 34*mono(29) - 16*mono(30) + 10*mono(42) - 4* &
      & mono(43) + mono(1)*(-4 - 16*mono(14) + 10*mono(15) - 8*mono(16) + 2*mono(28) - 34*mono(29) + 16*mono(30) - 10* &
      & mono(42) + 4*mono(43))) + g4eval(14)*(-8 + 12*mono(1) - 9*mono(2) - 28*mono(14) + 51*mono(15) - 42*mono(16) + &
      &  4*mono(17) - 14*mono(28) + 6*mono(29) + 9*mono(30) - 16*mono(31) - 14*mono(42) + 27*mono(43) - 18*mono(44)) + &
      &  g4eval(24)*(-12 + 16*mono(1) - 8*mono(2) - 40*mono(14) + 64*mono(15) - 44*mono(16) + 8*mono(17) - 22* &
      & mono(28) + 4*mono(29) + 22*mono(30) - 16*mono(31) - 18*mono(42) + 28*mono(43) - 14*mono(44)) + g4eval(42)*(- &
      & 8 + 8*mono(1) - 4*mono(2) - 28*mono(14) + 40*mono(15) - 32*mono(16) + 8*mono(17) - 10*mono(28) - 20*mono(29) + &
      &  34*mono(30) - 16*mono(31) - 14*mono(42) + 20*mono(43) - 10*mono(44)) + g4eval(19)*(-8 + 16*mono(1) - 11* &
      & mono(2) - 20*mono(14) + 35*mono(15) - 16*mono(16) - 8*mono(17) - 38*mono(28) + 98*mono(29) - 85*mono(30) + 16* &
      & mono(31) - 2*mono(42) + 7*mono(43) - 8*mono(44)) + zeta3*(4 - 22*mono(1) + 11*mono(2) - 18*mono(15) - 27* &
      & mono(16) + 24*mono(17) + 54*mono(28) - 198*mono(29) + 171*mono(30) - 48*mono(31) - 14*mono(42) + 14*mono(43) - &
      &  7*mono(44)) + g4eval(32)*(-4 + 4*mono(1) - 2*mono(2) - 12*mono(14) + 16*mono(15) - 14*mono(16) + 4*mono(17) - &
      &  8*mono(28) + 4*mono(29) - 2*mono(30) - 4*mono(42) + 4*mono(43) - 2*mono(44)) + g4eval(26)*(8 - 8*mono(1) + 4* &
      & mono(2) + 20*mono(14) - 8*mono(15) - 8*mono(16) + 8*mono(17) + 38*mono(28) - 68*mono(29) + 58*mono(30) - 16* &
      & mono(31) + 2*mono(42) + 4*mono(43) - 2*mono(44)) + g4eval(20)*(8 - 10*mono(1) + 5*mono(2) + 20*mono(14) - 14* &
      & mono(15) - 5*mono(16) + 8*mono(17) + 38*mono(28) - 74*mono(29) + 61*mono(30) - 16*mono(31) + 2*mono(42) + 2* &
      & mono(43) - mono(44)) + g4eval(16)*(-8 + 12*mono(1) - 6*mono(2) - 16*mono(14) + 4*mono(15) + 22*mono(16) - 16* &
      & mono(17) - 52*mono(28) + 124*mono(29) - 110*mono(30) + 32*mono(31) + 4*mono(42) - 12*mono(43) + 6*mono(44)) + &
      &  g4eval(43)*(6 - 6*mono(1) + 2*mono(2) + 22*mono(14) - 33*mono(15) + 25*mono(16) - 8*mono(17) + 4*mono(28) + &
      &  28*mono(29) - 42*mono(30) + 16*mono(31) + 12*mono(42) - 17*mono(43) + 7*mono(44)) + g4eval(27)*(10 - 10* &
      & mono(1) + 6*mono(2) + 30*mono(14) - 35*mono(15) + 27*mono(16) - 4*mono(17) + 26*mono(28) - 24*mono(29) + 16* &
      & mono(30) + 10*mono(42) - 11*mono(43) + 7*mono(44)) + g4eval(39)*(12 - 12*mono(1) + 4*mono(2) + 40*mono(14) - &
      &  50*mono(15) + 30*mono(16) - 8*mono(17) + 22*mono(28) + 12*mono(29) - 38*mono(30) + 16*mono(31) + 18* &
      & mono(42) - 22*mono(43) + 8*mono(44)) + g4eval(48)*(4*mono(14) - 22*mono(15) + 36*mono(16) - 12*mono(17) - 18* &
      & mono(28) + 48*mono(29) - 40*mono(30) + 16*mono(31) + 6*mono(42) - 14*mono(43) + 10*mono(44)) + g4eval(9)*(8 - &
      &  10*mono(1) + 5*mono(2) + 28*mono(14) - 46*mono(15) + 35*mono(16) - 8*mono(17) + 10*mono(28) + 14*mono(29) - &
      &  31*mono(30) + 16*mono(31) + 14*mono(42) - 22*mono(43) + 11*mono(44)) + g4eval(13)*(4 - 4*mono(1) + 2* &
      & mono(2) + 20*mono(14) - 52*mono(15) + 62*mono(16) - 24*mono(17) - 24*mono(28) + 92*mono(29) - 94*mono(30) + &
      &  32*mono(31) + 16*mono(42) - 28*mono(43) + 14*mono(44)) + g4eval(25)*(12 - 16*mono(1) + 8*mono(2) + 40* &
      & mono(14) - 64*mono(15) + 44*mono(16) - 8*mono(17) + 22*mono(28) - 4*mono(29) - 22*mono(30) + 16*mono(31) + 18* &
      & mono(42) - 28*mono(43) + 14*mono(44)) + g3eval(18)*(logeval(6)*(-4 - 16*mono(14) + 10*mono(15) - 8*mono(16) + &
      &  2*mono(28) - 34*mono(29) + 16*mono(30) - 10*mono(42) + mono(1)*(4 + 16*mono(14) - 10*mono(15) + 8*mono(16) - &
      &  2*mono(28) + 34*mono(29) - 16*mono(30) + 10*mono(42) - 4*mono(43)) + 4*mono(43)) + logeval(5)*(-2*mono(2) + &
      &  4*mono(14) - 14*mono(15) + 12*mono(16) - 8*mono(17) - 14*mono(28) + 48*mono(29) - 56*mono(30) + 16*mono(31) + &
      &  6*mono(42) - 10*mono(43) + 2*mono(44))) + g3eval(16)*(logeval(5)*(-2 - 10*mono(14) + 11*mono(15) - 8* &
      & mono(16) + 8*mono(28) - 32*mono(29) + 16*mono(30) - 8*mono(42) + mono(1)*(2 + 10*mono(14) - 11*mono(15) + 8* &
      & mono(16) - 8*mono(28) + 32*mono(29) - 16*mono(30) + 8*mono(42) - 5*mono(43)) + 5*mono(43)) + logeval(6)*(-2 + &
      &  2*mono(1) - 2*mono(2) - 2*mono(14) - 9*mono(15) + 13*mono(16) - 8*mono(17) - 20*mono(28) + 52*mono(29) - 54* &
      & mono(30) + 16*mono(31) + 4*mono(42) - 9*mono(43) + 3*mono(44))) + g3eval(10)*(logeval(5)*(-8 + 10*mono(1) - 5* &
      & mono(2) - 28*mono(14) + 46*mono(15) - 35*mono(16) + 8*mono(17) - 10*mono(28) - 14*mono(29) + 31*mono(30) - 16* &
      & mono(31) - 14*mono(42) + 22*mono(43) - 11*mono(44)) + logeval(6)*(12 - 16*mono(1) + 8*mono(2) + 40*mono(14) - &
      &  64*mono(15) + 44*mono(16) - 8*mono(17) + 22*mono(28) - 4*mono(29) - 22*mono(30) + 16*mono(31) + 18*mono(42) - &
      &  28*mono(43) + 14*mono(44))) + logeval(5)*((-4*g3eval(8) + 4*g3eval(11))*mono(2)*mono(14)**2 + mono(14)*((2* &
      & g2eval(5) - 4*g3eval(8) + 4*g3eval(11))*mono(14) + g2eval(5)*(1 - 2*mono(28) + 6*mono(29) - 3*mono(30))) + &
      &  g2eval(2)*(-3 + mono(14)*(-6 - 6*mono(15)) - 2*mono(16) - 4*mono(29) + mono(30) + mono(15)*(-1 + 2*mono(15) - &
      &  2*mono(16) - 4*mono(29) + mono(30))) + mono(1)*((8*g3eval(8) - 8*g3eval(11))*mono(1)*mono(14) + (-4* &
      & g3eval(8) + 4*g3eval(11))*mono(2)*mono(14) + mono(14)*(-4*g3eval(8) + 4*g3eval(11) + (-2*g2eval(5) + 8* &
      & g3eval(8) - 8*g3eval(11))*mono(14) + g2eval(5)*(-1 + 2*mono(28) - 6*mono(29) + 3*mono(30)))) + logeval(6)**2* &
      & (4 - 7*mono(1) + 7._dp/2._dp*mono(2) + 12*mono(14) - 19*mono(15) + 13._dp/2._dp*mono(16) + 2*mono(17) + 14* &
      & mono(28) - 25*mono(29) + 25._dp/2._dp*mono(30) + 4*mono(42) - 7*mono(43) + 7._dp/2._dp*mono(44))) + &
      &  logeval(6)*((4*g3eval(8) - 4*g3eval(11))*mono(2)*mono(14)**2 + mono(1)*((-8*g3eval(8) + 8*g3eval(11))* &
      & mono(1)*mono(14) + (4*g3eval(8) - 4*g3eval(11))*mono(2)*mono(14) + mono(14)*(4*g3eval(8) - 4*g3eval(11) + (2* &
      & g2eval(5) - 8*g3eval(8) + 8*g3eval(11))*mono(14) + g2eval(5)*(1 - 2*mono(28) + 6*mono(29) - 3*mono(30)))) + &
      &  mono(14)*((-2*g2eval(5) + 4*g3eval(8) - 4*g3eval(11))*mono(14) + g2eval(5)*(-1 + 2*mono(28) - 6*mono(29) + 3* &
      & mono(30))) + logeval(6)**2*(-2 + 10._dp/3._dp*mono(1) - 5._dp/3._dp*mono(2) - 6*mono(14) + 28._dp/3._dp* &
      & mono(15) - 11._dp/3._dp*mono(16) - 2._dp/3._dp*mono(17) - 20._dp/3._dp*mono(28) + 34._dp/3._dp*mono(29) - &
      &  17._dp/3._dp*mono(30) - 2*mono(42) + 10._dp/3._dp*mono(43) - 5._dp/3._dp*mono(44))) + logeval(3)* &
      & (logeval(6)**2*(-13 - 3*mono(1) + 2*mono(2) - 39*mono(14) - 23._dp/2._dp*mono(15) + 21._dp/2._dp*mono(16) - 2* &
      & mono(17) - 41*mono(28) - 6*mono(29) + 5*mono(30) - 13*mono(42) - 7._dp/2._dp*mono(43) + 5._dp/2._dp* &
      & mono(44)) + logeval(5)*(logeval(6)*(22 - 6*mono(1) + 2*mono(2) + 66*mono(14) - 13*mono(15) - 3*mono(16) + 4* &
      & mono(17) + 70*mono(28) - 24*mono(29) + 8*mono(30) + 22*mono(42) - 5*mono(43) + mono(44)) + logeval(5)*(-11 + &
      &  3*mono(1) - mono(2) - 33*mono(14) + 13._dp/2._dp*mono(15) + 3._dp/2._dp*mono(16) - 2*mono(17) - 35*mono(28) + &
      &  12*mono(29) - 4*mono(30) - 11*mono(42) + 5._dp/2._dp*mono(43) - 1._dp/2._dp*mono(44)))) + logeval(1)* &
      & (logeval(3)*(logeval(5)*(2 + 6*mono(14) - 3*mono(15) + 4*mono(16) + 2*mono(28) + 6*mono(29) + 2*mono(42) + &
      &  mono(1)*(-2 - 6*mono(14) + 3*mono(15) - 4*mono(16) - 2*mono(28) - 6*mono(29) - 2*mono(42) - mono(43)) + &
      &  mono(43)) + logeval(6)*(-18 + 18*mono(1) - 8*mono(2) - 54*mono(14) + 57*mono(15) - 31*mono(16) + 4*mono(17) - &
      &  50*mono(28) + 44*mono(29) - 18*mono(30) - 18*mono(42) + 17*mono(43) - 7*mono(44))) + logeval(5)*logeval(6)* &
      & (2*mono(1) - mono(2) + 2*mono(15) + 5*mono(16) - 4*mono(17) - 4*mono(28) + 14*mono(29) - 7*mono(30) + 2* &
      & mono(43) - mono(44)) + logeval(6)**2*(-2 + 2*mono(1) - mono(2) - 6*mono(14) + 8*mono(15) - 7*mono(16) + 2* &
      & mono(17) - 4*mono(28) + 2*mono(29) - mono(30) - 2*mono(42) + 2*mono(43) - mono(44)) + logeval(1)*(logeval(5)* &
      & (2*mono(14)**2 + 2*mono(2)*mono(14)**2 + mono(1)*(-4*mono(1)*mono(14) + 2*mono(2)*mono(14) + (2 - 4*mono(14))* &
      & mono(14))) + logeval(6)*(2 + 6*mono(14) - 2*mono(15) + 4*mono(28) + mono(1)*(-4 - 12*mono(14) + 4*mono(15) - &
      &  8*mono(28) - 4*mono(42)) + 2*mono(42) + mono(2)*(2 + 6*mono(14) - 2*mono(15) + 4*mono(28) + 2*mono(42))) + &
      &  logeval(3)*(10 - 10*mono(1) + 7._dp/2._dp*mono(2) + 30*mono(14) - 61._dp/2._dp*mono(15) + 13*mono(16) - 2* &
      & mono(17) + 28*mono(28) - 23*mono(29) + 11._dp/2._dp*mono(30) + 10*mono(42) - 17._dp/2._dp*mono(43) + 2* &
      & mono(44)) + logeval(1)*(-2._dp/3._dp + 3._dp/2._dp*mono(1) - 3._dp/4._dp*mono(2) - 2*mono(14) + 31._dp/6._dp* &
      & mono(15) - 43._dp/12._dp*mono(16) + 2._dp/3._dp*mono(17) - 4._dp/3._dp*mono(28) + 19._dp/6._dp*mono(29) - &
      &  19._dp/12._dp*mono(30) - 2._dp/3._dp*mono(42) + 3._dp/2._dp*mono(43) - 3._dp/4._dp*mono(44)))) + inv(3)* &
      & (g3eval(10)*inv(5)*(2*mono(2) + 8*mono(3) - 4*mono(4) - 2*mono(5) - 2*mono(15) + 12*mono(16) + 17*mono(17) + &
      &  16*mono(18) - 26*mono(19) - 4*mono(28) - 9*mono(29) + 59*mono(30) + 9*mono(31) - 7*mono(32) - 20*mono(33) - &
      &  8*mono(42) + 14*mono(43) + 40*mono(44) + 3*mono(45) - 34*mono(46) + 7*mono(47) - 4*mono(56) + 19*mono(57) + &
      &  5*mono(58) - 17*mono(59) + 5*mono(60) + mono(70) + 2*mono(71) - 2*mono(72)) + logeval(1)*(inv(5)**2* &
      & logeval(5)*(2*mono(2)*mono(14) - 9*mono(3)*mono(14) + 4*mono(4)*mono(14) + 2*mono(5)*mono(14) + mono(14)*(7* &
      & mono(15) - 19*mono(16) - 12*mono(17) + 17*mono(18) + 2*mono(20) + 4*mono(28) + 3*mono(29) - 48*mono(30) + 27* &
      & mono(31) - 21*mono(32) + 32*mono(33) - 7*mono(34) + 8*mono(42) - 18*mono(43) - 3*mono(44) - 41*mono(45) + 55* &
      & mono(46) - 11*mono(47) + 4*mono(56) - 5*mono(57) - 25*mono(58) + 22*mono(59) - mono(60) - 4*mono(71) + 3* &
      & mono(72))) + inv(5)**2*logeval(1)*(27._dp/4._dp*mono(3) - 21._dp/2._dp*mono(4) + 13*mono(5) - 6*mono(6) + &
      &  35._dp/2._dp*mono(16) - 77._dp/4._dp*mono(17) + 24*mono(18) + 5*mono(19) - 11*mono(20) + 71._dp/4._dp* &
      & mono(29) - 7._dp/2._dp*mono(30) - 29._dp/4._dp*mono(31) + 55*mono(32) - 49._dp/2._dp*mono(33) - 5*mono(34) + &
      &  6*mono(42) + 89._dp/4._dp*mono(43) - 85._dp/2._dp*mono(44) + 255._dp/4._dp*mono(45) - 19._dp/2._dp*mono(46) - &
      &  3*mono(47) - 9._dp/2._dp*mono(48) + 12*mono(56) - 33._dp/4._dp*mono(57) + 3._dp/2._dp*mono(58) + 19._dp/ &
      & 2._dp*mono(59) + 21._dp/2._dp*mono(60) - 9*mono(61) + 6*mono(69) - 33._dp/4._dp*mono(70) + 1._dp/2._dp* &
      & mono(71) + 19._dp/2._dp*mono(72) - 9._dp/2._dp*mono(73)) + inv(5)**2*logeval(6)*(-3*mono(3) - 6*mono(4) + 5* &
      & mono(5) - 6*mono(16) - 12*mono(17) - 17*mono(18) + 16*mono(19) - 9*mono(29) + 3*mono(30) - 37*mono(31) - 11* &
      & mono(32) + 21*mono(33) - 2*mono(34) - 4*mono(42) - 9*mono(43) + 21*mono(44) - 69*mono(45) + 48*mono(46) - 24* &
      & mono(47) + 7*mono(48) - 8*mono(56) + 12*mono(57) - 19*mono(58) + 35*mono(59) - 41*mono(60) + 11*mono(61) - 4* &
      & mono(69) + 3*mono(70) + 18*mono(71) - 17*mono(72) + mono(73) + 4*mono(85) - 3*mono(86))) + inv(5)**2* &
      & logeval(6)**2*(-4*mono(3) + 4*mono(4) - 10*mono(5) + 5*mono(6) - 12*mono(16) + 8*mono(17) - 95._dp/2._dp* &
      & mono(18) + 25*mono(19) - 2*mono(20) - 9*mono(29) - 17._dp/2._dp*mono(30) - 71*mono(31) + 25._dp/2._dp* &
      & mono(32) + 25._dp/2._dp*mono(33) - 4*mono(34) - 2*mono(42) - 23._dp/2._dp*mono(43) - 111._dp/2._dp*mono(44) - &
      &  77._dp/2._dp*mono(45) + 25*mono(46) - mono(47) - 3._dp/2._dp*mono(48) - 4*mono(56) - 14*mono(57) - 101._dp/ &
      & 2._dp*mono(58) + mono(59) + 17._dp/2._dp*mono(60) - mono(61) - 2*mono(69) - 19._dp/2._dp*mono(70) - 17* &
      & mono(71) + 7._dp/2._dp*mono(72) + 5._dp/2._dp*mono(73) - 5._dp/2._dp*mono(84) - 3*mono(85) + 2*mono(86)) + &
      &  logeval(5)*(inv(5)**2*logeval(6)*(6*mono(3) - 14*mono(4) + 21*mono(5) - 10*mono(6) + 18*mono(16) - 34* &
      & mono(17) + 82*mono(18) - 49*mono(19) + 4*mono(20) + 15*mono(29) - 9*mono(30) + 106*mono(31) - 35*mono(32) - &
      &  25*mono(33) + 8*mono(34) + 4*mono(42) + 14*mono(43) + 70*mono(44) + 49*mono(45) - 53*mono(46) + 3*mono(47) + &
      &  3*mono(48) + 8*mono(56) + 19*mono(57) + 71*mono(58) - 11*mono(59) - 15*mono(60) + 3*mono(61) + 4*mono(69) + &
      &  16*mono(70) + 23*mono(71) - 7*mono(72) - 3*mono(73) + 5*mono(84) + 4*mono(85) - 3*mono(86)) + inv(5)**2* &
      & logeval(5)*(3*mono(3) + 5*mono(16) + 13._dp/2._dp*mono(17) + 1._dp/2._dp*mono(18) - 1._dp/2._dp*mono(29) + &
      &  25._dp/2._dp*mono(30) + 4*mono(31) - 3._dp/2._dp*mono(32) - 1._dp/2._dp*mono(33) + mono(34) - 2*mono(42) - &
      &  1._dp/2._dp*mono(43) + 17._dp/2._dp*mono(44) - mono(45) - 29._dp/2._dp*mono(46) + 23._dp/2._dp*mono(47) - 2* &
      & mono(48) - 4*mono(56) - 2*mono(57) + 7._dp/2._dp*mono(58) - 27*mono(59) + 35._dp/2._dp*mono(60) - 3*mono(61) - &
      &  2*mono(69) - 2*mono(70) - 27._dp/2._dp*mono(71) + 11._dp/2._dp*mono(72) - 3*mono(84) - mono(85) + &
      &  mono(86)))))) + inv(3)*(g3eval(16)*inv(5)**2*(6*mono(2) - 6*mono(3) + 7*mono(4) + 8*mono(15) - 8*mono(16) + &
      &  23*mono(17) + 4*mono(18) + 4*mono(28) - 14*mono(29) + 52*mono(30) - 25*mono(31) + 21*mono(32) - 4*mono(42) + &
      &  39*mono(43) - 55*mono(44) + 42*mono(45) + 15*mono(56) - 35*mono(57) + 23*mono(58) - mono(69)) + g3eval(15)* &
      & inv(5)**2*(-6*mono(2) + 6*mono(3) - 7*mono(4) - 8*mono(15) + 8*mono(16) - 23*mono(17) - 4*mono(18) - 4* &
      & mono(28) + 14*mono(29) - 52*mono(30) + 25*mono(31) - 21*mono(32) + 4*mono(42) - 39*mono(43) + 55*mono(44) - &
      &  42*mono(45) - 15*mono(56) + 35*mono(57) - 23*mono(58) + mono(69)) + inv(3)*(g3eval(18)*inv(5)*(-3*mono(2) + &
      &  22*mono(3) - 27*mono(4) + 12*mono(5) - 11*mono(15) + 56*mono(16) - 54*mono(17) + 12*mono(18) + 10*mono(19) - &
      &  8*mono(28) + 28*mono(29) - 22*mono(30) + 13*mono(31) + 4*mono(32) - 8*mono(42) + 11*mono(43) + 8*mono(44) - &
      &  4*mono(45) + mono(57)) + logeval(3)*(inv(5)*logeval(6)*(12*mono(2) - 14*mono(3) + 16*mono(4) - 10*mono(5) + &
      &  16*mono(15) - 17*mono(16) + 51*mono(17) - 56*mono(18) + 14*mono(19) + 4*mono(28) + 4*mono(29) + 16*mono(30) - &
      &  36*mono(31) + 16*mono(32) - 4*mono(33) + 4*mono(42) - 10*mono(43) - mono(44) - mono(45) - 2*mono(57) - 6* &
      & mono(58) + 4*mono(59)) + inv(5)**2*logeval(5)*(-11*mono(3) + 18*mono(4) - 21*mono(5) + 10*mono(6) - 28* &
      & mono(16) + 41*mono(17) - 67*mono(18) + 56*mono(19) - 14*mono(20) - 20*mono(29) + 15*mono(30) - 52*mono(31) + &
      &  80*mono(32) - 35*mono(33) + 4*mono(34) - 4*mono(42) - 8*mono(43) - 2*mono(44) + 41*mono(45) - 23*mono(46) + &
      &  4*mono(47) - 4*mono(56) + 10*mono(57) + 5*mono(58) + 5*mono(59) - 4*mono(60) + 2*mono(70) + 6*mono(71) - 4* &
      & mono(72))) + g3eval(12)*inv(5)**2*(10*mono(3) - 30*mono(4) + 30*mono(5) - 10*mono(6) + 28*mono(16) - 67* &
      & mono(17) + 63*mono(18) - 40*mono(19) + 14*mono(20) + 20*mono(29) - 25*mono(30) + 17*mono(31) - 56*mono(32) + &
      &  40*mono(33) - 4*mono(34) + 4*mono(42) + 8*mono(43) - 14*mono(44) - 39*mono(45) + 35*mono(46) - 6*mono(47) + &
      &  4*mono(56) - 10*mono(57) - 7*mono(58) + 5*mono(59) - 2*mono(70) - 2*mono(71) + 2*mono(72)) + logeval(1)* &
      & (inv(5)*logeval(3)*(6*mono(2) + 10*mono(3) - 18*mono(4) + 12*mono(5) + 2*mono(15) + 45*mono(16) - 43* &
      & mono(17) + 16*mono(18) + 10*mono(19) - 4*mono(28) + 30*mono(29) + 2*mono(30) - 20*mono(31) + 20*mono(32) + 2* &
      & mono(33) - 4*mono(42) + 24*mono(43) - 21*mono(44) + 9*mono(45) + 2*mono(46)) + inv(5)**3*(21._dp/4._dp* &
      & mono(4) + 7._dp/2._dp*mono(5) - 2*mono(6) + 43._dp/4._dp*mono(17) + 43*mono(18) - 41*mono(19) + 21*mono(20) + &
      &  51._dp/4._dp*mono(30) + 84*mono(31) - 441._dp/4._dp*mono(32) + 173._dp/2._dp*mono(33) - 11._dp/2._dp* &
      & mono(34) + 21._dp/4._dp*mono(43) + 91*mono(44) - 643._dp/4._dp*mono(45) + 279._dp/2._dp*mono(46) - 7._dp/ &
      & 2._dp*mono(47) - 4*mono(48) - 1._dp/2._dp*mono(56) + 75._dp/2._dp*mono(57) - 249._dp/4._dp*mono(58) + 67._dp/ &
      & 2._dp*mono(59) + 37*mono(60) - 11*mono(61) - 1._dp/2._dp*mono(62) - 1._dp/2._dp*mono(69) + 29._dp/4._dp* &
      & mono(70) - 31._dp/2._dp*mono(71) + 35._dp/2._dp*mono(72) - 1._dp/2._dp*mono(73) - 3._dp/2._dp*mono(74))) + &
      &  inv(5)**3*logeval(6)*(27._dp/4._dp*mono(4) + 27._dp/2._dp*mono(5) - 19._dp/2._dp*mono(6) + 93._dp/4._dp* &
      & mono(17) + 89._dp/2._dp*mono(18) + 21*mono(19) - 36*mono(20) + 83._dp/4._dp*mono(30) + 133._dp/2._dp* &
      & mono(31) + 577._dp/4._dp*mono(32) - 251._dp/2._dp*mono(33) - 7._dp/2._dp*mono(34) + 25._dp/4._dp*mono(43) + &
      &  47._dp/2._dp*mono(44) + 987._dp/4._dp*mono(45) - 164*mono(46) - 13*mono(47) - 2*mono(48) + 1._dp/2._dp* &
      & mono(56) - 3*mono(57) + 509._dp/4._dp*mono(58) - 47*mono(59) - 29*mono(60) - 5*mono(61) + 1._dp/2._dp* &
      & mono(69) + 57._dp/4._dp*mono(70) + mono(71) - 1._dp/2._dp*mono(72) - 19._dp/2._dp*mono(73) - 3._dp/2._dp* &
      & mono(84) + 3._dp/2._dp*mono(85) - mono(87)) + inv(5)**3*logeval(5)*(-7*mono(4) - 47._dp/2._dp*mono(17) - &
      &  15._dp/2._dp*mono(18) - 20*mono(19) + 17*mono(20) - 83._dp/4._dp*mono(30) - 32*mono(31) - 373._dp/4._dp* &
      & mono(32) + 87*mono(33) - 6*mono(34) - 25._dp/4._dp*mono(43) - 25._dp/2._dp*mono(44) - 737._dp/4._dp*mono(45) + &
      &  154*mono(46) - 13*mono(47) + 2*mono(48) - 1._dp/2._dp*mono(56) + 3*mono(57) - 421._dp/4._dp*mono(58) + &
      &  135._dp/2._dp*mono(59) + 21._dp/4._dp*mono(60) + 5*mono(61) - 1._dp/2._dp*mono(69) - 57._dp/4._dp*mono(70) + &
      &  10*mono(71) - 27._dp/4._dp*mono(72) + 19._dp/2._dp*mono(73) + 3._dp/2._dp*mono(84) - 3._dp/2._dp*mono(85) + &
      &  mono(87)))))))))

    endif

  end subroutine ci_q_1_nnlo_ns_C

  subroutine ci_q_1_nnlo_ns_Cb(nmur,nn_f,nn_h,LL,GPLs,c2_S_nnlo_Cb_ns,cL_S_nnlo_Cb_ns,c3_S_nnlo_Cb_ns)
    real(dp):: mono(154),inv(9),sqrteval(3),logeval(6)
    real(dp) :: g2eval(6),g3eval(21),g4eval(48),g5eval(4)
    real(dp) :: mastsqrt(5)
    integer, intent(in) :: nmur
    real(dp), intent(in) :: GPLs(nGPLs),LL(nmur)
    real(dp), intent(out) :: c2_S_nnlo_Cb_ns(3,nmur),cL_S_nnlo_Cb_ns(3,nmur),c3_S_nnlo_Cb_ns(3,nmur)
    real(dp), intent(in) :: nn_f,nn_h
 
    call unpack_GPL_1(GPLs, g2eval, g3eval, g4eval, g5eval, mono, inv, sqrteval, logeval, mastsqrt)  

    ! S -> Cb (non singlet)

    c2_S_nnlo_Cb_ns(1,:) = zero
    cL_S_nnlo_Cb_ns(1,:) = zero
    c3_S_nnlo_Cb_ns(1,:) = zero

    c2_S_nnlo_Cb_ns(2,:) = zero
    cL_S_nnlo_Cb_ns(2,:) = zero
    c3_S_nnlo_Cb_ns(2,:) = zero

    c2_S_nnlo_Cb_ns(3,:) = Cf_col**2*((-2*g3eval(12) + 8*logeval(3))*mono(1) + 2*logeval(3)*logeval(5)*mono(1) - 2*logeval(3)*logeval(6)* &
     & mono(1) + LL*(-4*mono(1) + logeval(1)*(-4 + 2*mono(1)) + zeta2*inv(1)*(-4 + 4*mono(1) - 2*mono(2)) + inv(1)* &
     & (g3eval(4)*(8 - 8*mono(1) + 4*mono(2)) + logeval(1)*(logeval(2)*(-8 + 8*mono(1) - 4*mono(2)) + logeval(1)*(2 - &
     &  2*mono(1) + mono(2))))) + g3eval(6)*(8 - 4*mono(1) + inv(1)*(logeval(2)*(16 - 16*mono(1) + 8*mono(2)) + &
     &  inv(4)*(logeval(1)*(-280 + 360*mono(1) - 120*mono(2) - 80*mono(14) + 100*mono(15) - 40*mono(16)) + &
     &  logeval(5)*(-60 + 76*mono(1) - 26*mono(2) - 20*mono(14) + 24*mono(15) - 10*mono(16)) + logeval(6)*(284 - 364* &
     & mono(1) + 122*mono(2) + 84*mono(14) - 104*mono(15) + 42*mono(16))))) + inv(4)**2*(inv(2)*mono(1)* &
     & (109._dp/10._dp - 149._dp/10._dp*mono(1) + 18._dp/5._dp*mono(2) + 17._dp/5._dp*mono(14) - 23._dp/5._dp* &
     & mono(15) + 2._dp/5._dp*mono(16) - 59._dp/10._dp*mono(28) + 71._dp/10._dp*mono(29) - 8._dp/5._dp*mono(30)) + &
     &  inv(4)*(g2eval(4)*inv(2)*(4*mono(1) - 4*mono(2) + 2*mono(14) + 86._dp/5._dp*mono(15) - 112._dp/5._dp* &
     & mono(16) + 18._dp/5._dp*mono(17) + 76._dp/5._dp*mono(28) - 4*mono(29) - 12*mono(30) + 2*mono(31) + &
     &  62._dp/5._dp*mono(42) - 56._dp/5._dp*mono(43) - 8._dp/5._dp*mono(44) + 8._dp/5._dp*mono(45) + 12._dp/5._dp* &
     & mono(56) - 18._dp/5._dp*mono(57) + 8._dp/5._dp*mono(58)) + inv(2)*(logeval(5)*(-26._dp/5._dp*mono(1)* &
     & mono(14) + 52._dp/5._dp*mono(2)*mono(14) - 18._dp/5._dp*mono(3)*mono(14) + mono(14)*(-2 - 76._dp/5._dp* &
     & mono(14) + 16*mono(15) - 2*mono(17) - 62._dp/5._dp*mono(28) + 76._dp/5._dp*mono(29) - 12._dp/5._dp*mono(30) - &
     &  8._dp/5._dp*mono(31) - 12._dp/5._dp*mono(42) + 18._dp/5._dp*mono(43) - 8._dp/5._dp*mono(44))) + logeval(6)*(- &
     & 4*mono(1) + 4*mono(2) + 2*mono(14) - 34._dp/5._dp*mono(15) + 8._dp/5._dp*mono(16) + 18._dp/5._dp*mono(17) + &
     &  76._dp/5._dp*mono(28) - 28*mono(29) + 12*mono(30) + 2*mono(31) + 62._dp/5._dp*mono(42) - 96._dp/5._dp* &
     & mono(43) + 32._dp/5._dp*mono(44) + 8._dp/5._dp*mono(45) + 12._dp/5._dp*mono(56) - 18._dp/5._dp*mono(57) + &
     &  8._dp/5._dp*mono(58))) + inv(4)*(g3eval(18)*inv(2)**2*(-10*mono(1) + 20*mono(2) - 8*mono(3) - 6*mono(4) + &
     &  18._dp/5._dp*mono(5) - 8*mono(14) - 26*mono(15) + 94*mono(16) - 82*mono(17) + 16*mono(18) + 4*mono(19) - 36* &
     & mono(28) + 46*mono(29) + 28*mono(30) - 64*mono(31) + 20*mono(32) + 2*mono(33) - 36*mono(42) + 74*mono(43) - &
     &  46*mono(44) - 2*mono(45) + 6*mono(46) - 10*mono(56) + 20*mono(57) - 16*mono(58) + 4*mono(59) - 2._dp/5._dp* &
     & mono(69)) + g2eval(4)*inv(2)**2*(logeval(6)*(-10*mono(1) + 20*mono(2) - 8*mono(3) - 6*mono(4) + 18._dp/5._dp* &
     & mono(5) - 8*mono(14) - 26*mono(15) + 94*mono(16) - 82*mono(17) + 16*mono(18) + 4*mono(19) - 36*mono(28) + 46* &
     & mono(29) + 28*mono(30) - 64*mono(31) + 20*mono(32) + 2*mono(33) - 36*mono(42) + 74*mono(43) - 46*mono(44) - 2* &
     & mono(45) + 6*mono(46) - 10*mono(56) + 20*mono(57) - 16*mono(58) + 4*mono(59) - 2._dp/5._dp*mono(69)) + &
     &  logeval(5)*(10*mono(1) - 20*mono(2) + 8*mono(3) + 6*mono(4) - 18._dp/5._dp*mono(5) + 8*mono(14) + 26* &
     & mono(15) - 94*mono(16) + 82*mono(17) - 16*mono(18) - 4*mono(19) + 36*mono(28) - 46*mono(29) - 28*mono(30) + &
     &  64*mono(31) - 20*mono(32) - 2*mono(33) + 36*mono(42) - 74*mono(43) + 46*mono(44) + 2*mono(45) - 6*mono(46) + &
     &  10*mono(56) - 20*mono(57) + 16*mono(58) - 4*mono(59) + 2._dp/5._dp*mono(69)))))) + zeta2*inv(1)*(logeval(2)* &
     & (12 - 12*mono(1) + 6*mono(2)) + inv(4)*(g2eval(3)*(-336 + 432*mono(1) - 144*mono(2) - 96*mono(14) + 120* &
     & mono(15) - 48*mono(16)) + logeval(1)*(-172 + 220*mono(1) - 74*mono(2) - 52*mono(14) + 64*mono(15) - 26* &
     & mono(16)) + g2eval(4)*(14 - 18*mono(1) + 6*mono(2) + 4*mono(14) - 5*mono(15) + 2*mono(16)) + logeval(5)*(42 - &
     &  54*mono(1) + 18*mono(2) + 12*mono(14) - 15*mono(15) + 6*mono(16)) + logeval(6)*(102 - 130*mono(1) + 44* &
     & mono(2) + 32*mono(14) - 39*mono(15) + 16*mono(16)) + inv(2)**2*inv(4)**3*(-258._dp/5._dp + 854._dp/5._dp* &
     & mono(1) - 211*mono(2) + 108*mono(3) - 7*mono(4) - 66._dp/5._dp*mono(5) + 18._dp/5._dp*mono(6) - 220*mono(14) + &
     &  750*mono(15) - 996*mono(16) + 628*mono(17) - 176*mono(18) + 8*mono(19) + 4*mono(20) - 292*mono(28) + 930* &
     & mono(29) - 1120*mono(30) + 600*mono(31) - 122*mono(32) - 2*mono(33) + 2*mono(34) - 120*mono(42) + 256* &
     & mono(43) - 64*mono(44) - 228*mono(45) + 200*mono(46) - 48*mono(47) - 42*mono(56) + 152*mono(57) - 289* &
     & mono(58) + 364*mono(59) - 295*mono(60) + 132*mono(61) - 24*mono(62) - 196._dp/5._dp*mono(69) + 1058._dp/5._dp* &
     & mono(70) - 480*mono(71) + 576*mono(72) - 384*mono(73) + 672._dp/5._dp*mono(74) - 96._dp/5._dp*mono(75)))) + &
     &  inv(1)*(g4eval(10)*(-16 + 16*mono(1) - 8*mono(2)) + g4eval(17)*(-16 + 16*mono(1) - 8*mono(2)) + g4eval(1)*(- &
     & 8 + 8*mono(1) - 4*mono(2)) + g4eval(2)*(-8 + 8*mono(1) - 4*mono(2)) + g4eval(3)*(4 - 4*mono(1) + 2*mono(2)) + &
     &  g4eval(8)*(8 - 8*mono(1) + 4*mono(2)) + logeval(2)*(logeval(5)*logeval(6)*(-4 + 4*mono(1) - 2*mono(2)) + &
     &  logeval(6)**2*(2 - 2*mono(1) + mono(2))) + g3eval(5)*(logeval(1)*(-4 + 4*mono(1) - 2*mono(2)) + logeval(2)* &
     & (4 - 4*mono(1) + 2*mono(2))) + g3eval(1)*(logeval(5)*(-4 + 4*mono(1) - 2*mono(2)) + logeval(6)*(4 - 4* &
     & mono(1) + 2*mono(2))) + logeval(1)*(logeval(1)*logeval(2)*(-8 + 8*mono(1) - 4*mono(2)) + logeval(2)* &
     & (logeval(2)*(4 - 4*mono(1) + 2*mono(2)) + logeval(6)*(8 - 8*mono(1) + 4*mono(2)))) + zeta3*inv(4)*(-52 + 64* &
     & mono(1) - 23*mono(2) - 22*mono(14) + 25*mono(15) - 11*mono(16)) + g3eval(4)*(logeval(2)*(-8 + 8*mono(1) - 4* &
     & mono(2)) + logeval(6)*(-8 + 8*mono(1) - 4*mono(2)) + logeval(1)*(8 - 8*mono(1) + 4*mono(2)) + inv(2)**2* &
     & inv(4)**2*(107._dp/5._dp - 461._dp/5._dp*mono(1) + 143*mono(2) - 90*mono(3) + 8*mono(4) + 66._dp/5._dp* &
     & mono(5) - 18._dp/5._dp*mono(6) + 206._dp/5._dp*mono(14) - 998._dp/5._dp*mono(15) + 368*mono(16) - 333* &
     & mono(17) + 154*mono(18) - 172._dp/5._dp*mono(19) + 16._dp/5._dp*mono(20) - 39._dp/5._dp*mono(28) + &
     &  292._dp/5._dp*mono(29) - 167*mono(30) + 223*mono(31) - 148*mono(32) + 228._dp/5._dp*mono(33) - 24._dp/5._dp* &
     & mono(34) + 102._dp/5._dp*mono(42) - 491._dp/5._dp*mono(43) + 196*mono(44) - 212*mono(45) + 132*mono(46) - &
     &  224._dp/5._dp*mono(47) + 32._dp/5._dp*mono(48))) + inv(4)*(g4eval(34)*(-336 + 432*mono(1) - 144*mono(2) - 96* &
     & mono(14) + 120*mono(15) - 48*mono(16)) + g4eval(25)*(-224 + 288*mono(1) - 96*mono(2) - 64*mono(14) + 80* &
     & mono(15) - 32*mono(16)) + g4eval(42)*(-224 + 288*mono(1) - 96*mono(2) - 64*mono(14) + 80*mono(15) - 32* &
     & mono(16)) + g4eval(40)*(-154 + 198*mono(1) - 66*mono(2) - 44*mono(14) + 55*mono(15) - 22*mono(16)) + &
     &  g4eval(20)*(-164 + 212*mono(1) - 70*mono(2) - 44*mono(14) + 56*mono(15) - 22*mono(16)) + g3eval(16)* &
     & logeval(6)*(-140 + 180*mono(1) - 60*mono(2) - 40*mono(14) + 50*mono(15) - 20*mono(16)) + g4eval(36)*(-126 + &
     &  162*mono(1) - 54*mono(2) - 36*mono(14) + 45*mono(15) - 18*mono(16)) + g4eval(46)*(-126 + 162*mono(1) - 54* &
     & mono(2) - 36*mono(14) + 45*mono(15) - 18*mono(16)) + g4eval(9)*(-80 + 104*mono(1) - 34*mono(2) - 20*mono(14) + &
     &  26*mono(15) - 10*mono(16)) + g4eval(13)*(-80 + 104*mono(1) - 34*mono(2) - 20*mono(14) + 26*mono(15) - 10* &
     & mono(16)) + g4eval(44)*(-56 + 72*mono(1) - 24*mono(2) - 16*mono(14) + 20*mono(15) - 8*mono(16)) + g4eval(23)* &
     & (-32 + 40*mono(1) - 14*mono(2) - 12*mono(14) + 14*mono(15) - 6*mono(16)) + g3eval(9)*logeval(6)*(-32 + 40* &
     & mono(1) - 14*mono(2) - 12*mono(14) + 14*mono(15) - 6*mono(16)) + g4eval(38)*(-42 + 54*mono(1) - 18*mono(2) - &
     &  12*mono(14) + 15*mono(15) - 6*mono(16)) + g4eval(48)*(-42 + 54*mono(1) - 18*mono(2) - 12*mono(14) + 15* &
     & mono(15) - 6*mono(16)) + logeval(6)**3*(16._dp/3._dp - 20._dp/3._dp*mono(1) + 7._dp/3._dp*mono(2) + 2* &
     & mono(14) - 7._dp/3._dp*mono(15) + mono(16)) + g3eval(15)*logeval(6)*(14 - 18*mono(1) + 6*mono(2) + 4* &
     & mono(14) - 5*mono(15) + 2*mono(16)) + g4eval(26)*(38 - 50*mono(1) + 16*mono(2) + 8*mono(14) - 11*mono(15) + 4* &
     & mono(16)) + g4eval(45)*(28 - 36*mono(1) + 12*mono(2) + 8*mono(14) - 10*mono(15) + 4*mono(16)) + g3eval(17)* &
     & logeval(6)*(28 - 36*mono(1) + 12*mono(2) + 8*mono(14) - 10*mono(15) + 4*mono(16)) + g4eval(35)*(42 - 54* &
     & mono(1) + 18*mono(2) + 12*mono(14) - 15*mono(15) + 6*mono(16)) + g3eval(14)*logeval(6)*(42 - 54*mono(1) + 18* &
     & mono(2) + 12*mono(14) - 15*mono(15) + 6*mono(16)) + g4eval(43)*(84 - 108*mono(1) + 36*mono(2) + 24*mono(14) - &
     &  30*mono(15) + 12*mono(16)) + g4eval(22)*(64 - 80*mono(1) + 28*mono(2) + 24*mono(14) - 28*mono(15) + 12* &
     & mono(16)) + g3eval(18)*logeval(6)*(126 - 162*mono(1) + 54*mono(2) + 36*mono(14) - 45*mono(15) + 18*mono(16)) + &
     &  g4eval(41)*(140 - 180*mono(1) + 60*mono(2) + 40*mono(14) - 50*mono(15) + 20*mono(16)) + g4eval(16)*(144 - &
     &  184*mono(1) + 62*mono(2) + 44*mono(14) - 54*mono(15) + 22*mono(16)) + g4eval(24)*(168 - 216*mono(1) + 72* &
     & mono(2) + 48*mono(14) - 60*mono(15) + 24*mono(16)) + g4eval(37)*(168 - 216*mono(1) + 72*mono(2) + 48* &
     & mono(14) - 60*mono(15) + 24*mono(16)) + g4eval(39)*(168 - 216*mono(1) + 72*mono(2) + 48*mono(14) - 60* &
     & mono(15) + 24*mono(16)) + g4eval(47)*(168 - 216*mono(1) + 72*mono(2) + 48*mono(14) - 60*mono(15) + 24* &
     & mono(16)) + g2eval(5)*logeval(6)**2*(168 - 216*mono(1) + 72*mono(2) + 48*mono(14) - 60*mono(15) + 24* &
     & mono(16)) + g4eval(14)*(272 - 352*mono(1) + 116*mono(2) + 72*mono(14) - 92*mono(15) + 36*mono(16)) + &
     &  g4eval(33)*(336 - 432*mono(1) + 144*mono(2) + 96*mono(14) - 120*mono(15) + 48*mono(16)) + g4eval(19)*(448 - &
     &  576*mono(1) + 192*mono(2) + 128*mono(14) - 160*mono(15) + 64*mono(16)) + mastsqrt(5)*(7._dp/2._dp - &
     &  9._dp/2._dp*mono(1) + 3._dp/2._dp*mono(2) + mono(14) - 5._dp/4._dp*mono(15) + 1._dp/2._dp*mono(16)) + &
     &  g3eval(5)*(logeval(5)*(38 - 50*mono(1) + 16*mono(2) + 8*mono(14) - 11*mono(15) + 4*mono(16)) + logeval(6)* &
     & (42 - 54*mono(1) + 18*mono(2) + 12*mono(14) - 15*mono(15) + 6*mono(16))) + g2eval(4)*(logeval(5)*(logeval(6)* &
     & (-98 + 126*mono(1) - 42*mono(2) - 28*mono(14) + 35*mono(15) - 14*mono(16)) + logeval(5)*(-7 + 9*mono(1) - 3* &
     & mono(2) - 2*mono(14) + 5._dp/2._dp*mono(15) - mono(16))) + logeval(6)**2*(35 - 45*mono(1) + 15*mono(2) + 10* &
     & mono(14) - 25._dp/2._dp*mono(15) + 5*mono(16)) + g3eval(5)*(84 - 108*mono(1) + 36*mono(2) + 24*mono(14) - 30* &
     & mono(15) + 12*mono(16))) + g3eval(10)*(logeval(6)*(-186 + 238*mono(1) - 80*mono(2) - 56*mono(14) + 69* &
     & mono(15) - 28*mono(16)) + logeval(5)*(74 - 94*mono(1) + 32*mono(2) + 24*mono(14) - 29*mono(15) + 12* &
     & mono(16))) + g3eval(19)*(logeval(6)*(-336 + 432*mono(1) - 144*mono(2) - 96*mono(14) + 120*mono(15) - 48* &
     & mono(16)) + logeval(5)*(168 - 216*mono(1) + 72*mono(2) + 48*mono(14) - 60*mono(15) + 24*mono(16))) + &
     &  g3eval(20)*(logeval(5)*(-84 + 108*mono(1) - 36*mono(2) - 24*mono(14) + 30*mono(15) - 12*mono(16)) + &
     &  logeval(6)*(168 - 216*mono(1) + 72*mono(2) + 48*mono(14) - 60*mono(15) + 24*mono(16))) + g2eval(3)* &
     & (logeval(6)**2*(-84 + 108*mono(1) - 36*mono(2) - 24*mono(14) + 30*mono(15) - 12*mono(16)) + logeval(5)* &
     & (logeval(5)*(-84 + 108*mono(1) - 36*mono(2) - 24*mono(14) + 30*mono(15) - 12*mono(16)) + logeval(6)*(168 - &
     &  216*mono(1) + 72*mono(2) + 48*mono(14) - 60*mono(15) + 24*mono(16)))) + logeval(5)*(g2eval(5)*logeval(6)*(- &
     & 252 + 324*mono(1) - 108*mono(2) - 72*mono(14) + 90*mono(15) - 36*mono(16)) + g3eval(14)*(-42 + 54*mono(1) - &
     &  18*mono(2) - 12*mono(14) + 15*mono(15) - 6*mono(16)) + g3eval(18)*(-42 + 54*mono(1) - 18*mono(2) - 12* &
     & mono(14) + 15*mono(15) - 6*mono(16)) + logeval(6)**2*(-30 + 38*mono(1) - 13*mono(2) - 10*mono(14) + 12* &
     & mono(15) - 5*mono(16)) + g3eval(17)*(-28 + 36*mono(1) - 12*mono(2) - 8*mono(14) + 10*mono(15) - 4*mono(16)) + &
     &  g3eval(16)*(28 - 36*mono(1) + 12*mono(2) + 8*mono(14) - 10*mono(15) + 4*mono(16)) + g3eval(9)*(32 - 40* &
     & mono(1) + 14*mono(2) + 12*mono(14) - 14*mono(15) + 6*mono(16)) + g3eval(15)*(70 - 90*mono(1) + 30*mono(2) + &
     &  20*mono(14) - 25*mono(15) + 10*mono(16)) + logeval(5)*(logeval(6)*(-5 + 7*mono(1) - 2*mono(2) + 1._dp/2._dp* &
     & mono(15)) + g2eval(5)*(84 - 108*mono(1) + 36*mono(2) + 24*mono(14) - 30*mono(15) + 12*mono(16)) + logeval(5)* &
     & (49._dp/3._dp - 21*mono(1) + 7*mono(2) + 14._dp/3._dp*mono(14) - 35._dp/6._dp*mono(15) + 7._dp/3._dp* &
     & mono(16)))) + logeval(1)*(logeval(6)**2*(47 - 61*mono(1) + 20*mono(2) + 12*mono(14) - 31._dp/2._dp*mono(15) + &
     &  6*mono(16)) + logeval(5)*(logeval(5)*(-7 + 9*mono(1) - 3*mono(2) - 2*mono(14) + 5._dp/2._dp*mono(15) - &
     &  mono(16)) + logeval(6)*(18 - 22*mono(1) + 8*mono(2) + 8*mono(14) - 9*mono(15) + 4*mono(16))) + logeval(1)* &
     & (logeval(6)*(-72 + 92*mono(1) - 31*mono(2) - 22*mono(14) + 27*mono(15) - 11*mono(16)) + logeval(1)* &
     & (80._dp/3._dp - 34*mono(1) + 23._dp/2._dp*mono(2) + 25._dp/3._dp*mono(14) - 61._dp/6._dp*mono(15) + &
     &  25._dp/6._dp*mono(16)))) + inv(4)*(g3eval(2)*inv(2)**2*(47._dp/5._dp - 241._dp/5._dp*mono(1) + 81*mono(2) - &
     &  50*mono(3) - 2*mono(4) + 66._dp/5._dp*mono(5) - 18._dp/5._dp*mono(6) + 46._dp/5._dp*mono(14) - 418._dp/5._dp* &
     & mono(15) + 208*mono(16) - 233*mono(17) + 130*mono(18) - 172._dp/5._dp*mono(19) + 16._dp/5._dp*mono(20) - &
     &  179._dp/5._dp*mono(28) + 792._dp/5._dp*mono(29) - 301*mono(30) + 303*mono(31) - 166*mono(32) + 228._dp/5._dp* &
     & mono(33) - 24._dp/5._dp*mono(34) + 62._dp/5._dp*mono(42) - 351._dp/5._dp*mono(43) + 160*mono(44) - 192* &
     & mono(45) + 128*mono(46) - 224._dp/5._dp*mono(47) + 32._dp/5._dp*mono(48)) + inv(4)*(inv(2)*logeval(1)*(- &
     & 54._dp/5._dp + 68._dp/5._dp*mono(1) + 39._dp/10._dp*mono(2) - 107._dp/10._dp*mono(3) + 18._dp/5._dp*mono(4) - &
     &  14*mono(14) + 92._dp/5._dp*mono(15) - 47._dp/10._dp*mono(16) - 13._dp/10._dp*mono(17) + 2._dp/5._dp* &
     & mono(18) + 126._dp/5._dp*mono(28) - 348._dp/5._dp*mono(29) + 109._dp/2._dp*mono(30) - 81._dp/10._dp*mono(31) - &
     &  16._dp/5._dp*mono(32) + 22*mono(42) - 52*mono(43) + 343._dp/10._dp*mono(44) - 3._dp/2._dp*mono(45) - &
     &  16._dp/5._dp*mono(46)) + inv(4)*(g3eval(5)*inv(2)**2*(-4 + 34*mono(1) - 68*mono(2) + 46*mono(3) + 2*mono(4) - &
     &  66._dp/5._dp*mono(5) + 18._dp/5._dp*mono(6) + 102*mono(15) - 290*mono(16) + 300*mono(17) - 122*mono(18) + 8* &
     & mono(19) + 4*mono(20) + 54*mono(28) - 62*mono(29) - 94*mono(30) + 198*mono(31) - 110*mono(32) + 16*mono(33) + &
     &  2*mono(34) + 68*mono(42) - 170*mono(43) + 154*mono(44) - 44*mono(45) - 10*mono(46) + 6*mono(47) + 22* &
     & mono(56) - 58*mono(57) + 66*mono(58) - 36*mono(59) + 8*mono(60) + 4._dp/5._dp*mono(69) - 2._dp/5._dp* &
     & mono(70)) + inv(2)**2*(g3eval(10)*(-101._dp/5._dp + 243._dp/5._dp*mono(1) - 37*mono(2) + 6*mono(3) + 2* &
     & mono(4) - 100*mono(14) + 260*mono(15) - 236*mono(16) + 77*mono(17) - 4*mono(18) - 152*mono(28) + 373* &
     & mono(29) - 294*mono(30) + 35*mono(31) + 44*mono(32) - 12*mono(33) - 58*mono(42) + 39*mono(43) + 182*mono(44) - &
     &  315*mono(45) + 182*mono(46) - 36*mono(47) - 15*mono(56) + 40*mono(57) - 105*mono(58) + 191*mono(59) - 186* &
     & mono(60) + 88*mono(61) - 16*mono(62) - 114._dp/5._dp*mono(69) + 637._dp/5._dp*mono(70) - 302*mono(71) + 374* &
     & mono(72) - 254*mono(73) + 448._dp/5._dp*mono(74) - 64._dp/5._dp*mono(75)) + g3eval(19)*(-148._dp/5._dp + &
     &  384._dp/5._dp*mono(1) - 68*mono(2) + 20*mono(3) - 144*mono(14) + 396*mono(15) - 392*mono(16) + 152*mono(17) - &
     &  16*mono(18) - 212*mono(28) + 556*mono(29) - 504*mono(30) + 136*mono(31) + 28*mono(32) - 12*mono(33) - 80* &
     & mono(42) + 96*mono(43) + 124*mono(44) - 292*mono(45) + 180*mono(46) - 36*mono(47) - 8*mono(56) + 8*mono(57) - &
     &  60*mono(58) + 164*mono(59) - 180*mono(60) + 88*mono(61) - 16*mono(62) - 96._dp/5._dp*mono(69) + &
     &  568._dp/5._dp*mono(70) - 284*mono(71) + 364*mono(72) - 252*mono(73) + 448._dp/5._dp*mono(74) - 64._dp/5._dp* &
     & mono(75)) + logeval(6)**2*(27._dp/10._dp + 49._dp/10._dp*mono(1) - 47._dp/2._dp*mono(2) + 20*mono(3) + &
     &  mono(4) - 33._dp/5._dp*mono(5) + 9._dp/5._dp*mono(6) + 22*mono(14) - 9*mono(15) - 87*mono(16) + &
     &  257._dp/2._dp*mono(17) - 59*mono(18) + 4*mono(19) + 2*mono(20) + 59*mono(28) - 223._dp/2._dp*mono(29) + 16* &
     & mono(30) + 189._dp/2._dp*mono(31) - 67*mono(32) + 11*mono(33) + mono(34) + 45*mono(42) - 175._dp/2._dp* &
     & mono(43) + 23*mono(44) + 127._dp/2._dp*mono(45) - 53*mono(46) + 12*mono(47) + 31._dp/2._dp*mono(56) - 43* &
     & mono(57) + 127._dp/2._dp*mono(58) - 133._dp/2._dp*mono(59) + 50*mono(60) - 22*mono(61) + 4*mono(62) + 7* &
     & mono(69) - 71._dp/2._dp*mono(70) + 80*mono(71) - 96*mono(72) + 64*mono(73) - 112._dp/5._dp*mono(74) + &
     &  16._dp/5._dp*mono(75)) + g3eval(20)*(74._dp/5._dp - 192._dp/5._dp*mono(1) + 34*mono(2) - 10*mono(3) + 72* &
     & mono(14) - 198*mono(15) + 196*mono(16) - 76*mono(17) + 8*mono(18) + 106*mono(28) - 278*mono(29) + 252* &
     & mono(30) - 68*mono(31) - 14*mono(32) + 6*mono(33) + 40*mono(42) - 48*mono(43) - 62*mono(44) + 146*mono(45) - &
     &  90*mono(46) + 18*mono(47) + 4*mono(56) - 4*mono(57) + 30*mono(58) - 82*mono(59) + 90*mono(60) - 44*mono(61) + &
     &  8*mono(62) + 48._dp/5._dp*mono(69) - 284._dp/5._dp*mono(70) + 142*mono(71) - 182*mono(72) + 126*mono(73) - &
     &  224._dp/5._dp*mono(74) + 32._dp/5._dp*mono(75)) + g2eval(5)*logeval(6)*(74._dp/5._dp - 192._dp/5._dp* &
     & mono(1) + 34*mono(2) - 10*mono(3) + 72*mono(14) - 198*mono(15) + 196*mono(16) - 76*mono(17) + 8*mono(18) + &
     &  106*mono(28) - 278*mono(29) + 252*mono(30) - 68*mono(31) - 14*mono(32) + 6*mono(33) + 40*mono(42) - 48* &
     & mono(43) - 62*mono(44) + 146*mono(45) - 90*mono(46) + 18*mono(47) + 4*mono(56) - 4*mono(57) + 30*mono(58) - &
     &  82*mono(59) + 90*mono(60) - 44*mono(61) + 8*mono(62) + 48._dp/5._dp*mono(69) - 284._dp/5._dp*mono(70) + 142* &
     & mono(71) - 182*mono(72) + 126*mono(73) - 224._dp/5._dp*mono(74) + 32._dp/5._dp*mono(75)) + logeval(5)* &
     & (logeval(6)*(-27._dp/5._dp - 49._dp/5._dp*mono(1) + 47*mono(2) - 40*mono(3) - 2*mono(4) + 66._dp/5._dp* &
     & mono(5) - 18._dp/5._dp*mono(6) - 44*mono(14) + 18*mono(15) + 174*mono(16) - 257*mono(17) + 118*mono(18) - 8* &
     & mono(19) - 4*mono(20) - 118*mono(28) + 223*mono(29) - 32*mono(30) - 189*mono(31) + 134*mono(32) - 22* &
     & mono(33) - 2*mono(34) - 90*mono(42) + 175*mono(43) - 46*mono(44) - 127*mono(45) + 106*mono(46) - 24*mono(47) - &
     &  31*mono(56) + 86*mono(57) - 127*mono(58) + 133*mono(59) - 100*mono(60) + 44*mono(61) - 8*mono(62) - 14* &
     & mono(69) + 71*mono(70) - 160*mono(71) + 192*mono(72) - 128*mono(73) + 224._dp/5._dp*mono(74) - 32._dp/5._dp* &
     & mono(75)) + g2eval(5)*(-74._dp/5._dp + 192._dp/5._dp*mono(1) - 34*mono(2) + 10*mono(3) - 72*mono(14) + 198* &
     & mono(15) - 196*mono(16) + 76*mono(17) - 8*mono(18) - 106*mono(28) + 278*mono(29) - 252*mono(30) + 68* &
     & mono(31) + 14*mono(32) - 6*mono(33) - 40*mono(42) + 48*mono(43) + 62*mono(44) - 146*mono(45) + 90*mono(46) - &
     &  18*mono(47) - 4*mono(56) + 4*mono(57) - 30*mono(58) + 82*mono(59) - 90*mono(60) + 44*mono(61) - 8*mono(62) - &
     &  48._dp/5._dp*mono(69) + 284._dp/5._dp*mono(70) - 142*mono(71) + 182*mono(72) - 126*mono(73) + 224._dp/5._dp* &
     & mono(74) - 32._dp/5._dp*mono(75)) + logeval(5)*(47._dp/10._dp - 121._dp/10._dp*mono(1) + 21._dp/2._dp* &
     & mono(2) - 3*mono(3) + 22*mono(14) - 60*mono(15) + 58*mono(16) - 43._dp/2._dp*mono(17) + 2*mono(18) + 32* &
     & mono(28) - 161._dp/2._dp*mono(29) + 63*mono(30) - 9._dp/2._dp*mono(31) - 12*mono(32) + 3*mono(33) + 11* &
     & mono(42) - 5._dp/2._dp*mono(43) - 54*mono(44) + 171._dp/2._dp*mono(45) - 48*mono(46) + 9*mono(47) + &
     &  9._dp/2._dp*mono(56) - 14*mono(57) + 61._dp/2._dp*mono(58) - 97._dp/2._dp*mono(59) + 46*mono(60) - 22* &
     & mono(61) + 4*mono(62) + 33._dp/5._dp*mono(69) - 353._dp/10._dp*mono(70) + 80*mono(71) - 96*mono(72) + 64* &
     & mono(73) - 112._dp/5._dp*mono(74) + 16._dp/5._dp*mono(75))) + logeval(1)*(logeval(6)*(-181._dp/5._dp + &
     &  483._dp/5._dp*mono(1) - 89*mono(2) + 30*mono(3) - 2*mono(4) - 164*mono(14) + 452*mono(15) - 444*mono(16) + &
     &  173*mono(17) - 20*mono(18) - 248*mono(28) + 661*mono(29) - 606*mono(30) + 179*mono(31) + 20*mono(32) - 12* &
     & mono(33) - 122*mono(42) + 231*mono(43) - 26*mono(44) - 219*mono(45) + 166*mono(46) - 36*mono(47) - 31* &
     & mono(56) + 88*mono(57) - 157*mono(58) + 215*mono(59) - 190*mono(60) + 88*mono(61) - 16*mono(62) - &
     &  114._dp/5._dp*mono(69) + 637._dp/5._dp*mono(70) - 302*mono(71) + 374*mono(72) - 254*mono(73) + 448._dp/5._dp* &
     & mono(74) - 64._dp/5._dp*mono(75)) + logeval(1)*(65._dp/2._dp - 207._dp/2._dp*mono(1) + 245._dp/2._dp*mono(2) - &
     &  60*mono(3) + 4*mono(4) + 33._dp/5._dp*mono(5) - 9._dp/5._dp*mono(6) + 142*mono(14) - 465*mono(15) + 589* &
     & mono(16) - 703._dp/2._dp*mono(17) + 93*mono(18) - 4*mono(19) - 2*mono(20) + 199*mono(28) - 1235._dp/2._dp* &
     & mono(29) + 722*mono(30) - 747._dp/2._dp*mono(31) + 73*mono(32) + mono(33) - mono(34) + 97*mono(42) - &
     &  471._dp/2._dp*mono(43) + 151*mono(44) + 111._dp/2._dp*mono(45) - 89*mono(46) + 24*mono(47) + 61._dp/2._dp* &
     & mono(56) - 103*mono(57) + 351._dp/2._dp*mono(58) - 397._dp/2._dp*mono(59) + 151*mono(60) - 66*mono(61) + 12* &
     & mono(62) + 99._dp/5._dp*mono(69) - 1059._dp/10._dp*mono(70) + 240*mono(71) - 288*mono(72) + 192*mono(73) - &
     &  336._dp/5._dp*mono(74) + 48._dp/5._dp*mono(75)) + logeval(5)*(141._dp/5._dp - 363._dp/5._dp*mono(1) + 63* &
     & mono(2) - 18*mono(3) + 132*mono(14) - 356*mono(15) + 340*mono(16) - 125*mono(17) + 12*mono(18) + 200* &
     & mono(28) - 517*mono(29) + 450*mono(30) - 107*mono(31) - 32*mono(32) + 12*mono(33) + 90*mono(42) - 135* &
     & mono(43) - 78*mono(44) + 267*mono(45) - 174*mono(46) + 36*mono(47) + 23*mono(56) - 64*mono(57) + 131* &
     & mono(58) - 203*mono(59) + 188*mono(60) - 88*mono(61) + 16*mono(62) + 114._dp/5._dp*mono(69) - 637._dp/5._dp* &
     & mono(70) + 302*mono(71) - 374*mono(72) + 254*mono(73) - 448._dp/5._dp*mono(74) + 64._dp/5._dp*mono(75)))))) + &
     &  inv(2)**2*(logeval(1)*logeval(2)*(-107._dp/5._dp + 461._dp/5._dp*mono(1) - 143*mono(2) + 90*mono(3) - 8* &
     & mono(4) - 66._dp/5._dp*mono(5) + 18._dp/5._dp*mono(6) - 206._dp/5._dp*mono(14) + 998._dp/5._dp*mono(15) - 368* &
     & mono(16) + 333*mono(17) - 154*mono(18) + 172._dp/5._dp*mono(19) - 16._dp/5._dp*mono(20) + 39._dp/5._dp* &
     & mono(28) - 292._dp/5._dp*mono(29) + 167*mono(30) - 223*mono(31) + 148*mono(32) - 228._dp/5._dp*mono(33) + &
     &  24._dp/5._dp*mono(34) - 102._dp/5._dp*mono(42) + 491._dp/5._dp*mono(43) - 196*mono(44) + 212*mono(45) - 132* &
     & mono(46) + 224._dp/5._dp*mono(47) - 32._dp/5._dp*mono(48)) + g3eval(3)*(-47._dp/5._dp + 241._dp/5._dp* &
     & mono(1) - 81*mono(2) + 50*mono(3) + 2*mono(4) - 66._dp/5._dp*mono(5) + 18._dp/5._dp*mono(6) - 46._dp/5._dp* &
     & mono(14) + 418._dp/5._dp*mono(15) - 208*mono(16) + 233*mono(17) - 130*mono(18) + 172._dp/5._dp*mono(19) - &
     &  16._dp/5._dp*mono(20) + 179._dp/5._dp*mono(28) - 792._dp/5._dp*mono(29) + 301*mono(30) - 303*mono(31) + 166* &
     & mono(32) - 228._dp/5._dp*mono(33) + 24._dp/5._dp*mono(34) - 62._dp/5._dp*mono(42) + 351._dp/5._dp*mono(43) - &
     &  160*mono(44) + 192*mono(45) - 128*mono(46) + 224._dp/5._dp*mono(47) - 32._dp/5._dp*mono(48)) + g2eval(6)* &
     & logeval(5)*(-47._dp/5._dp + 241._dp/5._dp*mono(1) - 81*mono(2) + 50*mono(3) + 2*mono(4) - 66._dp/5._dp* &
     & mono(5) + 18._dp/5._dp*mono(6) - 46._dp/5._dp*mono(14) + 418._dp/5._dp*mono(15) - 208*mono(16) + 233* &
     & mono(17) - 130*mono(18) + 172._dp/5._dp*mono(19) - 16._dp/5._dp*mono(20) + 179._dp/5._dp*mono(28) - &
     &  792._dp/5._dp*mono(29) + 301*mono(30) - 303*mono(31) + 166*mono(32) - 228._dp/5._dp*mono(33) + 24._dp/5._dp* &
     & mono(34) - 62._dp/5._dp*mono(42) + 351._dp/5._dp*mono(43) - 160*mono(44) + 192*mono(45) - 128*mono(46) + &
     &  224._dp/5._dp*mono(47) - 32._dp/5._dp*mono(48)) + g3eval(21)*(47._dp/5._dp - 241._dp/5._dp*mono(1) + 81* &
     & mono(2) - 50*mono(3) - 2*mono(4) + 66._dp/5._dp*mono(5) - 18._dp/5._dp*mono(6) + 46._dp/5._dp*mono(14) - &
     &  418._dp/5._dp*mono(15) + 208*mono(16) - 233*mono(17) + 130*mono(18) - 172._dp/5._dp*mono(19) + 16._dp/5._dp* &
     & mono(20) - 179._dp/5._dp*mono(28) + 792._dp/5._dp*mono(29) - 301*mono(30) + 303*mono(31) - 166*mono(32) + &
     &  228._dp/5._dp*mono(33) - 24._dp/5._dp*mono(34) + 62._dp/5._dp*mono(42) - 351._dp/5._dp*mono(43) + 160* &
     & mono(44) - 192*mono(45) + 128*mono(46) - 224._dp/5._dp*mono(47) + 32._dp/5._dp*mono(48)) + g2eval(6)* &
     & logeval(6)*(47._dp/5._dp - 241._dp/5._dp*mono(1) + 81*mono(2) - 50*mono(3) - 2*mono(4) + 66._dp/5._dp* &
     & mono(5) - 18._dp/5._dp*mono(6) + 46._dp/5._dp*mono(14) - 418._dp/5._dp*mono(15) + 208*mono(16) - 233* &
     & mono(17) + 130*mono(18) - 172._dp/5._dp*mono(19) + 16._dp/5._dp*mono(20) - 179._dp/5._dp*mono(28) + &
     &  792._dp/5._dp*mono(29) - 301*mono(30) + 303*mono(31) - 166*mono(32) + 228._dp/5._dp*mono(33) - 24._dp/5._dp* &
     & mono(34) + 62._dp/5._dp*mono(42) - 351._dp/5._dp*mono(43) + 160*mono(44) - 192*mono(45) + 128*mono(46) - &
     &  224._dp/5._dp*mono(47) + 32._dp/5._dp*mono(48)) + 47._dp/20._dp*mastsqrt(1)*sqrteval(1) - 121._dp/20._dp* &
     & mastsqrt(1)*mono(1)*sqrteval(1) + 21._dp/4._dp*mastsqrt(1)*mono(2)*sqrteval(1) - 3._dp/2._dp*mastsqrt(1)* &
     & mono(3)*sqrteval(1) + 49._dp/10._dp*mastsqrt(1)*mono(14)*sqrteval(1) - 63._dp/5._dp*mastsqrt(1)*mono(15)* &
     & sqrteval(1) + 11*mastsqrt(1)*mono(16)*sqrteval(1) - 63._dp/20._dp*mastsqrt(1)*mono(17)*sqrteval(1) - &
     &  7._dp/20._dp*mastsqrt(1)*mono(28)*sqrteval(1) + 43._dp/10._dp*mastsqrt(1)*mono(29)*sqrteval(1) - &
     &  187._dp/20._dp*mastsqrt(1)*mono(30)*sqrteval(1) + 159._dp/20._dp*mastsqrt(1)*mono(31)*sqrteval(1) - &
     &  13._dp/5._dp*mastsqrt(1)*mono(32)*sqrteval(1) + 1._dp/5._dp*mastsqrt(1)*mono(33)*sqrteval(1) + 11._dp/10._dp* &
     & mastsqrt(1)*mono(42)*sqrteval(1) - 103._dp/20._dp*mastsqrt(1)*mono(43)*sqrteval(1) + 99._dp/10._dp* &
     & mastsqrt(1)*mono(44)*sqrteval(1) - 47._dp/5._dp*mastsqrt(1)*mono(45)*sqrteval(1) + 22._dp/5._dp*mastsqrt(1)* &
     & mono(46)*sqrteval(1) - 4._dp/5._dp*mastsqrt(1)*mono(47)*sqrteval(1)))))) + Ca_col*Cf_col*((g3eval(12) - 4*logeval(3))* &
     & mono(1) - logeval(3)*logeval(5)*mono(1) + logeval(3)*logeval(6)*mono(1) + LL*(logeval(1)*(2 - mono(1)) + 2* &
     & mono(1) + zeta2*inv(1)*(2 - 2*mono(1) + mono(2)) + inv(1)*(g3eval(4)*(-4 + 4*mono(1) - 2*mono(2)) + &
     &  logeval(1)*(logeval(2)*(4 - 4*mono(1) + 2*mono(2)) + logeval(1)*(-1 + mono(1) - 1._dp/2._dp*mono(2))))) + &
     &  g3eval(6)*(-4 + 2*mono(1) + inv(1)*(logeval(2)*(-8 + 8*mono(1) - 4*mono(2)) + inv(4)*(logeval(6)*(-142 + 182* &
     & mono(1) - 61*mono(2) - 42*mono(14) + 52*mono(15) - 21*mono(16)) + logeval(5)*(30 - 38*mono(1) + 13*mono(2) + &
     &  10*mono(14) - 12*mono(15) + 5*mono(16)) + logeval(1)*(140 - 180*mono(1) + 60*mono(2) + 40*mono(14) - 50* &
     & mono(15) + 20*mono(16))))) + inv(4)**2*(inv(2)*mono(1)*(-109._dp/20._dp + 149._dp/20._dp*mono(1) - &
     &  9._dp/5._dp*mono(2) - 17._dp/10._dp*mono(14) + 23._dp/10._dp*mono(15) - 1._dp/5._dp*mono(16) + 59._dp/20._dp* &
     & mono(28) - 71._dp/20._dp*mono(29) + 4._dp/5._dp*mono(30)) + inv(4)*(g2eval(4)*inv(2)*(-2*mono(1) + 2*mono(2) - &
     &  mono(14) - 43._dp/5._dp*mono(15) + 56._dp/5._dp*mono(16) - 9._dp/5._dp*mono(17) - 38._dp/5._dp*mono(28) + 2* &
     & mono(29) + 6*mono(30) - mono(31) - 31._dp/5._dp*mono(42) + 28._dp/5._dp*mono(43) + 4._dp/5._dp*mono(44) - &
     &  4._dp/5._dp*mono(45) - 6._dp/5._dp*mono(56) + 9._dp/5._dp*mono(57) - 4._dp/5._dp*mono(58)) + inv(2)* &
     & (logeval(5)*(13._dp/5._dp*mono(1)*mono(14) - 26._dp/5._dp*mono(2)*mono(14) + 9._dp/5._dp*mono(3)*mono(14) + &
     &  mono(14)*(1 + 38._dp/5._dp*mono(14) - 8*mono(15) + mono(17) + 31._dp/5._dp*mono(28) - 38._dp/5._dp*mono(29) + &
     &  6._dp/5._dp*mono(30) + 4._dp/5._dp*mono(31) + 6._dp/5._dp*mono(42) - 9._dp/5._dp*mono(43) + 4._dp/5._dp* &
     & mono(44))) + logeval(6)*(2*mono(1) - 2*mono(2) - mono(14) + 17._dp/5._dp*mono(15) - 4._dp/5._dp*mono(16) - &
     &  9._dp/5._dp*mono(17) - 38._dp/5._dp*mono(28) + 14*mono(29) - 6*mono(30) - mono(31) - 31._dp/5._dp*mono(42) + &
     &  48._dp/5._dp*mono(43) - 16._dp/5._dp*mono(44) - 4._dp/5._dp*mono(45) - 6._dp/5._dp*mono(56) + 9._dp/5._dp* &
     & mono(57) - 4._dp/5._dp*mono(58))) + inv(4)*(g3eval(18)*inv(2)**2*(5*mono(1) - 10*mono(2) + 4*mono(3) + 3* &
     & mono(4) - 9._dp/5._dp*mono(5) + 4*mono(14) + 13*mono(15) - 47*mono(16) + 41*mono(17) - 8*mono(18) - 2* &
     & mono(19) + 18*mono(28) - 23*mono(29) - 14*mono(30) + 32*mono(31) - 10*mono(32) - mono(33) + 18*mono(42) - 37* &
     & mono(43) + 23*mono(44) + mono(45) - 3*mono(46) + 5*mono(56) - 10*mono(57) + 8*mono(58) - 2*mono(59) + &
     &  1._dp/5._dp*mono(69)) + g2eval(4)*inv(2)**2*(logeval(5)*(-5*mono(1) + 10*mono(2) - 4*mono(3) - 3*mono(4) + &
     &  9._dp/5._dp*mono(5) - 4*mono(14) - 13*mono(15) + 47*mono(16) - 41*mono(17) + 8*mono(18) + 2*mono(19) - 18* &
     & mono(28) + 23*mono(29) + 14*mono(30) - 32*mono(31) + 10*mono(32) + mono(33) - 18*mono(42) + 37*mono(43) - 23* &
     & mono(44) - mono(45) + 3*mono(46) - 5*mono(56) + 10*mono(57) - 8*mono(58) + 2*mono(59) - 1._dp/5._dp* &
     & mono(69)) + logeval(6)*(5*mono(1) - 10*mono(2) + 4*mono(3) + 3*mono(4) - 9._dp/5._dp*mono(5) + 4*mono(14) + &
     &  13*mono(15) - 47*mono(16) + 41*mono(17) - 8*mono(18) - 2*mono(19) + 18*mono(28) - 23*mono(29) - 14*mono(30) + &
     &  32*mono(31) - 10*mono(32) - mono(33) + 18*mono(42) - 37*mono(43) + 23*mono(44) + mono(45) - 3*mono(46) + 5* &
     & mono(56) - 10*mono(57) + 8*mono(58) - 2*mono(59) + 1._dp/5._dp*mono(69)))))) + zeta2*inv(1)*(logeval(2)*(-6 + &
     &  6*mono(1) - 3*mono(2)) + inv(4)*(logeval(6)*(-51 + 65*mono(1) - 22*mono(2) - 16*mono(14) + 39._dp/2._dp* &
     & mono(15) - 8*mono(16)) + logeval(5)*(-21 + 27*mono(1) - 9*mono(2) - 6*mono(14) + 15._dp/2._dp*mono(15) - 3* &
     & mono(16)) + g2eval(4)*(-7 + 9*mono(1) - 3*mono(2) - 2*mono(14) + 5._dp/2._dp*mono(15) - mono(16)) + &
     &  logeval(1)*(86 - 110*mono(1) + 37*mono(2) + 26*mono(14) - 32*mono(15) + 13*mono(16)) + g2eval(3)*(168 - 216* &
     & mono(1) + 72*mono(2) + 48*mono(14) - 60*mono(15) + 24*mono(16)) + inv(2)**2*inv(4)**3*(129._dp/5._dp - &
     &  427._dp/5._dp*mono(1) + 211._dp/2._dp*mono(2) - 54*mono(3) + 7._dp/2._dp*mono(4) + 33._dp/5._dp*mono(5) - &
     &  9._dp/5._dp*mono(6) + 110*mono(14) - 375*mono(15) + 498*mono(16) - 314*mono(17) + 88*mono(18) - 4*mono(19) - &
     &  2*mono(20) + 146*mono(28) - 465*mono(29) + 560*mono(30) - 300*mono(31) + 61*mono(32) + mono(33) - mono(34) + &
     &  60*mono(42) - 128*mono(43) + 32*mono(44) + 114*mono(45) - 100*mono(46) + 24*mono(47) + 21*mono(56) - 76* &
     & mono(57) + 289._dp/2._dp*mono(58) - 182*mono(59) + 295._dp/2._dp*mono(60) - 66*mono(61) + 12*mono(62) + &
     &  98._dp/5._dp*mono(69) - 529._dp/5._dp*mono(70) + 240*mono(71) - 288*mono(72) + 192*mono(73) - 336._dp/5._dp* &
     & mono(74) + 48._dp/5._dp*mono(75)))) + inv(1)*(g4eval(8)*(-4 + 4*mono(1) - 2*mono(2)) + g4eval(3)*(-2 + 2* &
     & mono(1) - mono(2)) + g4eval(1)*(4 - 4*mono(1) + 2*mono(2)) + g4eval(2)*(4 - 4*mono(1) + 2*mono(2)) + &
     &  g4eval(10)*(8 - 8*mono(1) + 4*mono(2)) + g4eval(17)*(8 - 8*mono(1) + 4*mono(2)) + g3eval(5)*(logeval(2)*(-2 + &
     &  2*mono(1) - mono(2)) + logeval(1)*(2 - 2*mono(1) + mono(2))) + g3eval(1)*(logeval(6)*(-2 + 2*mono(1) - &
     &  mono(2)) + logeval(5)*(2 - 2*mono(1) + mono(2))) + logeval(1)*(logeval(2)*(logeval(6)*(-4 + 4*mono(1) - 2* &
     & mono(2)) + logeval(2)*(-2 + 2*mono(1) - mono(2))) + logeval(1)*logeval(2)*(4 - 4*mono(1) + 2*mono(2))) + &
     &  logeval(2)*(logeval(5)*logeval(6)*(2 - 2*mono(1) + mono(2)) + logeval(6)**2*(-1 + mono(1) - 1._dp/2._dp* &
     & mono(2))) + zeta3*inv(4)*(26 - 32*mono(1) + 23._dp/2._dp*mono(2) + 11*mono(14) - 25._dp/2._dp*mono(15) + &
     &  11._dp/2._dp*mono(16)) + g3eval(4)*(logeval(1)*(-4 + 4*mono(1) - 2*mono(2)) + logeval(2)*(4 - 4*mono(1) + 2* &
     & mono(2)) + logeval(6)*(4 - 4*mono(1) + 2*mono(2)) + inv(2)**2*inv(4)**2*(-107._dp/10._dp + 461._dp/10._dp* &
     & mono(1) - 143._dp/2._dp*mono(2) + 45*mono(3) - 4*mono(4) - 33._dp/5._dp*mono(5) + 9._dp/5._dp*mono(6) - &
     &  103._dp/5._dp*mono(14) + 499._dp/5._dp*mono(15) - 184*mono(16) + 333._dp/2._dp*mono(17) - 77*mono(18) + &
     &  86._dp/5._dp*mono(19) - 8._dp/5._dp*mono(20) + 39._dp/10._dp*mono(28) - 146._dp/5._dp*mono(29) + &
     &  167._dp/2._dp*mono(30) - 223._dp/2._dp*mono(31) + 74*mono(32) - 114._dp/5._dp*mono(33) + 12._dp/5._dp* &
     & mono(34) - 51._dp/5._dp*mono(42) + 491._dp/10._dp*mono(43) - 98*mono(44) + 106*mono(45) - 66*mono(46) + &
     &  112._dp/5._dp*mono(47) - 16._dp/5._dp*mono(48))) + inv(4)*(g3eval(5)*(logeval(6)*(-21 + 27*mono(1) - 9* &
     & mono(2) - 6*mono(14) + 15._dp/2._dp*mono(15) - 3*mono(16)) + logeval(5)*(-19 + 25*mono(1) - 8*mono(2) - 4* &
     & mono(14) + 11._dp/2._dp*mono(15) - 2*mono(16))) + g4eval(19)*(-224 + 288*mono(1) - 96*mono(2) - 64*mono(14) + &
     &  80*mono(15) - 32*mono(16)) + g4eval(33)*(-168 + 216*mono(1) - 72*mono(2) - 48*mono(14) + 60*mono(15) - 24* &
     & mono(16)) + g4eval(14)*(-136 + 176*mono(1) - 58*mono(2) - 36*mono(14) + 46*mono(15) - 18*mono(16)) + &
     &  g4eval(24)*(-84 + 108*mono(1) - 36*mono(2) - 24*mono(14) + 30*mono(15) - 12*mono(16)) + g4eval(37)*(-84 + &
     &  108*mono(1) - 36*mono(2) - 24*mono(14) + 30*mono(15) - 12*mono(16)) + g4eval(39)*(-84 + 108*mono(1) - 36* &
     & mono(2) - 24*mono(14) + 30*mono(15) - 12*mono(16)) + g4eval(47)*(-84 + 108*mono(1) - 36*mono(2) - 24* &
     & mono(14) + 30*mono(15) - 12*mono(16)) + g2eval(5)*logeval(6)**2*(-84 + 108*mono(1) - 36*mono(2) - 24* &
     & mono(14) + 30*mono(15) - 12*mono(16)) + g4eval(16)*(-72 + 92*mono(1) - 31*mono(2) - 22*mono(14) + 27* &
     & mono(15) - 11*mono(16)) + g4eval(41)*(-70 + 90*mono(1) - 30*mono(2) - 20*mono(14) + 25*mono(15) - 10* &
     & mono(16)) + g3eval(18)*logeval(6)*(-63 + 81*mono(1) - 27*mono(2) - 18*mono(14) + 45._dp/2._dp*mono(15) - 9* &
     & mono(16)) + g4eval(22)*(-32 + 40*mono(1) - 14*mono(2) - 12*mono(14) + 14*mono(15) - 6*mono(16)) + g4eval(43)* &
     & (-42 + 54*mono(1) - 18*mono(2) - 12*mono(14) + 15*mono(15) - 6*mono(16)) + g4eval(35)*(-21 + 27*mono(1) - 9* &
     & mono(2) - 6*mono(14) + 15._dp/2._dp*mono(15) - 3*mono(16)) + g3eval(14)*logeval(6)*(-21 + 27*mono(1) - 9* &
     & mono(2) - 6*mono(14) + 15._dp/2._dp*mono(15) - 3*mono(16)) + g4eval(45)*(-14 + 18*mono(1) - 6*mono(2) - 4* &
     & mono(14) + 5*mono(15) - 2*mono(16)) + g3eval(17)*logeval(6)*(-14 + 18*mono(1) - 6*mono(2) - 4*mono(14) + 5* &
     & mono(15) - 2*mono(16)) + g4eval(26)*(-19 + 25*mono(1) - 8*mono(2) - 4*mono(14) + 11._dp/2._dp*mono(15) - 2* &
     & mono(16)) + g3eval(15)*logeval(6)*(-7 + 9*mono(1) - 3*mono(2) - 2*mono(14) + 5._dp/2._dp*mono(15) - &
     &  mono(16)) + g4eval(23)*(16 - 20*mono(1) + 7*mono(2) + 6*mono(14) - 7*mono(15) + 3*mono(16)) + g3eval(9)* &
     & logeval(6)*(16 - 20*mono(1) + 7*mono(2) + 6*mono(14) - 7*mono(15) + 3*mono(16)) + g4eval(38)*(21 - 27* &
     & mono(1) + 9*mono(2) + 6*mono(14) - 15._dp/2._dp*mono(15) + 3*mono(16)) + g4eval(48)*(21 - 27*mono(1) + 9* &
     & mono(2) + 6*mono(14) - 15._dp/2._dp*mono(15) + 3*mono(16)) + g4eval(44)*(28 - 36*mono(1) + 12*mono(2) + 8* &
     & mono(14) - 10*mono(15) + 4*mono(16)) + g4eval(9)*(40 - 52*mono(1) + 17*mono(2) + 10*mono(14) - 13*mono(15) + &
     &  5*mono(16)) + g4eval(13)*(40 - 52*mono(1) + 17*mono(2) + 10*mono(14) - 13*mono(15) + 5*mono(16)) + &
     &  g4eval(36)*(63 - 81*mono(1) + 27*mono(2) + 18*mono(14) - 45._dp/2._dp*mono(15) + 9*mono(16)) + g4eval(46)* &
     & (63 - 81*mono(1) + 27*mono(2) + 18*mono(14) - 45._dp/2._dp*mono(15) + 9*mono(16)) + g3eval(16)*logeval(6)* &
     & (70 - 90*mono(1) + 30*mono(2) + 20*mono(14) - 25*mono(15) + 10*mono(16)) + g4eval(20)*(82 - 106*mono(1) + 35* &
     & mono(2) + 22*mono(14) - 28*mono(15) + 11*mono(16)) + g4eval(40)*(77 - 99*mono(1) + 33*mono(2) + 22*mono(14) - &
     &  55._dp/2._dp*mono(15) + 11*mono(16)) + g4eval(25)*(112 - 144*mono(1) + 48*mono(2) + 32*mono(14) - 40* &
     & mono(15) + 16*mono(16)) + g4eval(42)*(112 - 144*mono(1) + 48*mono(2) + 32*mono(14) - 40*mono(15) + 16* &
     & mono(16)) + g4eval(34)*(168 - 216*mono(1) + 72*mono(2) + 48*mono(14) - 60*mono(15) + 24*mono(16)) + &
     &  logeval(6)**3*(-8._dp/3._dp + 10._dp/3._dp*mono(1) - 7._dp/6._dp*mono(2) - mono(14) + 7._dp/6._dp*mono(15) - &
     &  1._dp/2._dp*mono(16)) + mastsqrt(5)*(-7._dp/4._dp + 9._dp/4._dp*mono(1) - 3._dp/4._dp*mono(2) - 1._dp/2._dp* &
     & mono(14) + 5._dp/8._dp*mono(15) - 1._dp/4._dp*mono(16)) + g3eval(20)*(logeval(6)*(-84 + 108*mono(1) - 36* &
     & mono(2) - 24*mono(14) + 30*mono(15) - 12*mono(16)) + logeval(5)*(42 - 54*mono(1) + 18*mono(2) + 12*mono(14) - &
     &  15*mono(15) + 6*mono(16))) + g3eval(10)*(logeval(5)*(-37 + 47*mono(1) - 16*mono(2) - 12*mono(14) + &
     &  29._dp/2._dp*mono(15) - 6*mono(16)) + logeval(6)*(93 - 119*mono(1) + 40*mono(2) + 28*mono(14) - 69._dp/2._dp* &
     & mono(15) + 14*mono(16))) + g3eval(19)*(logeval(5)*(-84 + 108*mono(1) - 36*mono(2) - 24*mono(14) + 30* &
     & mono(15) - 12*mono(16)) + logeval(6)*(168 - 216*mono(1) + 72*mono(2) + 48*mono(14) - 60*mono(15) + 24* &
     & mono(16))) + g2eval(3)*(logeval(6)**2*(42 - 54*mono(1) + 18*mono(2) + 12*mono(14) - 15*mono(15) + 6* &
     & mono(16)) + logeval(5)*(logeval(6)*(-84 + 108*mono(1) - 36*mono(2) - 24*mono(14) + 30*mono(15) - 12* &
     & mono(16)) + logeval(5)*(42 - 54*mono(1) + 18*mono(2) + 12*mono(14) - 15*mono(15) + 6*mono(16)))) + g2eval(4)* &
     & (g3eval(5)*(-42 + 54*mono(1) - 18*mono(2) - 12*mono(14) + 15*mono(15) - 6*mono(16)) + logeval(6)**2*(- &
     & 35._dp/2._dp + 45._dp/2._dp*mono(1) - 15._dp/2._dp*mono(2) - 5*mono(14) + 25._dp/4._dp*mono(15) - 5._dp/2._dp* &
     & mono(16)) + logeval(5)*(logeval(6)*(49 - 63*mono(1) + 21*mono(2) + 14*mono(14) - 35._dp/2._dp*mono(15) + 7* &
     & mono(16)) + logeval(5)*(7._dp/2._dp - 9._dp/2._dp*mono(1) + 3._dp/2._dp*mono(2) + mono(14) - 5._dp/4._dp* &
     & mono(15) + 1._dp/2._dp*mono(16)))) + logeval(5)*(g3eval(15)*(-35 + 45*mono(1) - 15*mono(2) - 10*mono(14) + &
     &  25._dp/2._dp*mono(15) - 5*mono(16)) + g3eval(9)*(-16 + 20*mono(1) - 7*mono(2) - 6*mono(14) + 7*mono(15) - 3* &
     & mono(16)) + g3eval(16)*(-14 + 18*mono(1) - 6*mono(2) - 4*mono(14) + 5*mono(15) - 2*mono(16)) + g3eval(17)* &
     & (14 - 18*mono(1) + 6*mono(2) + 4*mono(14) - 5*mono(15) + 2*mono(16)) + g3eval(14)*(21 - 27*mono(1) + 9* &
     & mono(2) + 6*mono(14) - 15._dp/2._dp*mono(15) + 3*mono(16)) + g3eval(18)*(21 - 27*mono(1) + 9*mono(2) + 6* &
     & mono(14) - 15._dp/2._dp*mono(15) + 3*mono(16)) + g2eval(5)*logeval(6)*(126 - 162*mono(1) + 54*mono(2) + 36* &
     & mono(14) - 45*mono(15) + 18*mono(16)) + logeval(6)**2*(15 - 19*mono(1) + 13._dp/2._dp*mono(2) + 5*mono(14) - &
     &  6*mono(15) + 5._dp/2._dp*mono(16)) + logeval(5)*(logeval(6)*(5._dp/2._dp - 7._dp/2._dp*mono(1) + mono(2) - &
     &  1._dp/4._dp*mono(15)) + g2eval(5)*(-42 + 54*mono(1) - 18*mono(2) - 12*mono(14) + 15*mono(15) - 6*mono(16)) + &
     &  logeval(5)*(-49._dp/6._dp + 21._dp/2._dp*mono(1) - 7._dp/2._dp*mono(2) - 7._dp/3._dp*mono(14) + &
     &  35._dp/12._dp*mono(15) - 7._dp/6._dp*mono(16)))) + logeval(1)*(logeval(6)**2*(-47._dp/2._dp + 61._dp/2._dp* &
     & mono(1) - 10*mono(2) - 6*mono(14) + 31._dp/4._dp*mono(15) - 3*mono(16)) + logeval(5)*(logeval(6)*(-9 + 11* &
     & mono(1) - 4*mono(2) - 4*mono(14) + 9._dp/2._dp*mono(15) - 2*mono(16)) + logeval(5)*(7._dp/2._dp - 9._dp/2._dp* &
     & mono(1) + 3._dp/2._dp*mono(2) + mono(14) - 5._dp/4._dp*mono(15) + 1._dp/2._dp*mono(16))) + logeval(1)* &
     & (logeval(6)*(36 - 46*mono(1) + 31._dp/2._dp*mono(2) + 11*mono(14) - 27._dp/2._dp*mono(15) + 11._dp/2._dp* &
     & mono(16)) + logeval(1)*(-40._dp/3._dp + 17*mono(1) - 23._dp/4._dp*mono(2) - 25._dp/6._dp*mono(14) + &
     &  61._dp/12._dp*mono(15) - 25._dp/12._dp*mono(16)))) + inv(4)*(g3eval(2)*inv(2)**2*(-47._dp/10._dp + &
     &  241._dp/10._dp*mono(1) - 81._dp/2._dp*mono(2) + 25*mono(3) + mono(4) - 33._dp/5._dp*mono(5) + 9._dp/5._dp* &
     & mono(6) - 23._dp/5._dp*mono(14) + 209._dp/5._dp*mono(15) - 104*mono(16) + 233._dp/2._dp*mono(17) - 65* &
     & mono(18) + 86._dp/5._dp*mono(19) - 8._dp/5._dp*mono(20) + 179._dp/10._dp*mono(28) - 396._dp/5._dp*mono(29) + &
     &  301._dp/2._dp*mono(30) - 303._dp/2._dp*mono(31) + 83*mono(32) - 114._dp/5._dp*mono(33) + 12._dp/5._dp* &
     & mono(34) - 31._dp/5._dp*mono(42) + 351._dp/10._dp*mono(43) - 80*mono(44) + 96*mono(45) - 64*mono(46) + &
     &  112._dp/5._dp*mono(47) - 16._dp/5._dp*mono(48)) + inv(4)*(inv(2)*logeval(1)*(27._dp/5._dp - 34._dp/5._dp* &
     & mono(1) - 39._dp/20._dp*mono(2) + 107._dp/20._dp*mono(3) - 9._dp/5._dp*mono(4) + 7*mono(14) - 46._dp/5._dp* &
     & mono(15) + 47._dp/20._dp*mono(16) + 13._dp/20._dp*mono(17) - 1._dp/5._dp*mono(18) - 63._dp/5._dp*mono(28) + &
     &  174._dp/5._dp*mono(29) - 109._dp/4._dp*mono(30) + 81._dp/20._dp*mono(31) + 8._dp/5._dp*mono(32) - 11* &
     & mono(42) + 26*mono(43) - 343._dp/20._dp*mono(44) + 3._dp/4._dp*mono(45) + 8._dp/5._dp*mono(46)) + inv(4)* &
     & (g3eval(5)*inv(2)**2*(2 - 17*mono(1) + 34*mono(2) - 23*mono(3) - mono(4) + 33._dp/5._dp*mono(5) - 9._dp/5._dp* &
     & mono(6) - 51*mono(15) + 145*mono(16) - 150*mono(17) + 61*mono(18) - 4*mono(19) - 2*mono(20) - 27*mono(28) + &
     &  31*mono(29) + 47*mono(30) - 99*mono(31) + 55*mono(32) - 8*mono(33) - mono(34) - 34*mono(42) + 85*mono(43) - &
     &  77*mono(44) + 22*mono(45) + 5*mono(46) - 3*mono(47) - 11*mono(56) + 29*mono(57) - 33*mono(58) + 18*mono(59) - &
     &  4*mono(60) - 2._dp/5._dp*mono(69) + 1._dp/5._dp*mono(70)) + inv(2)**2*(g3eval(20)*(-37._dp/5._dp + &
     &  96._dp/5._dp*mono(1) - 17*mono(2) + 5*mono(3) - 36*mono(14) + 99*mono(15) - 98*mono(16) + 38*mono(17) - 4* &
     & mono(18) - 53*mono(28) + 139*mono(29) - 126*mono(30) + 34*mono(31) + 7*mono(32) - 3*mono(33) - 20*mono(42) + &
     &  24*mono(43) + 31*mono(44) - 73*mono(45) + 45*mono(46) - 9*mono(47) - 2*mono(56) + 2*mono(57) - 15*mono(58) + &
     &  41*mono(59) - 45*mono(60) + 22*mono(61) - 4*mono(62) - 24._dp/5._dp*mono(69) + 142._dp/5._dp*mono(70) - 71* &
     & mono(71) + 91*mono(72) - 63*mono(73) + 112._dp/5._dp*mono(74) - 16._dp/5._dp*mono(75)) + g2eval(5)*logeval(6)* &
     & (-37._dp/5._dp + 96._dp/5._dp*mono(1) - 17*mono(2) + 5*mono(3) - 36*mono(14) + 99*mono(15) - 98*mono(16) + 38* &
     & mono(17) - 4*mono(18) - 53*mono(28) + 139*mono(29) - 126*mono(30) + 34*mono(31) + 7*mono(32) - 3*mono(33) - &
     &  20*mono(42) + 24*mono(43) + 31*mono(44) - 73*mono(45) + 45*mono(46) - 9*mono(47) - 2*mono(56) + 2*mono(57) - &
     &  15*mono(58) + 41*mono(59) - 45*mono(60) + 22*mono(61) - 4*mono(62) - 24._dp/5._dp*mono(69) + 142._dp/5._dp* &
     & mono(70) - 71*mono(71) + 91*mono(72) - 63*mono(73) + 112._dp/5._dp*mono(74) - 16._dp/5._dp*mono(75)) + &
     &  logeval(6)**2*(-27._dp/20._dp - 49._dp/20._dp*mono(1) + 47._dp/4._dp*mono(2) - 10*mono(3) - 1._dp/2._dp* &
     & mono(4) + 33._dp/10._dp*mono(5) - 9._dp/10._dp*mono(6) - 11*mono(14) + 9._dp/2._dp*mono(15) + 87._dp/2._dp* &
     & mono(16) - 257._dp/4._dp*mono(17) + 59._dp/2._dp*mono(18) - 2*mono(19) - mono(20) - 59._dp/2._dp*mono(28) + &
     &  223._dp/4._dp*mono(29) - 8*mono(30) - 189._dp/4._dp*mono(31) + 67._dp/2._dp*mono(32) - 11._dp/2._dp* &
     & mono(33) - 1._dp/2._dp*mono(34) - 45._dp/2._dp*mono(42) + 175._dp/4._dp*mono(43) - 23._dp/2._dp*mono(44) - &
     &  127._dp/4._dp*mono(45) + 53._dp/2._dp*mono(46) - 6*mono(47) - 31._dp/4._dp*mono(56) + 43._dp/2._dp*mono(57) - &
     &  127._dp/4._dp*mono(58) + 133._dp/4._dp*mono(59) - 25*mono(60) + 11*mono(61) - 2*mono(62) - 7._dp/2._dp* &
     & mono(69) + 71._dp/4._dp*mono(70) - 40*mono(71) + 48*mono(72) - 32*mono(73) + 56._dp/5._dp*mono(74) - &
     &  8._dp/5._dp*mono(75)) + g3eval(19)*(74._dp/5._dp - 192._dp/5._dp*mono(1) + 34*mono(2) - 10*mono(3) + 72* &
     & mono(14) - 198*mono(15) + 196*mono(16) - 76*mono(17) + 8*mono(18) + 106*mono(28) - 278*mono(29) + 252* &
     & mono(30) - 68*mono(31) - 14*mono(32) + 6*mono(33) + 40*mono(42) - 48*mono(43) - 62*mono(44) + 146*mono(45) - &
     &  90*mono(46) + 18*mono(47) + 4*mono(56) - 4*mono(57) + 30*mono(58) - 82*mono(59) + 90*mono(60) - 44*mono(61) + &
     &  8*mono(62) + 48._dp/5._dp*mono(69) - 284._dp/5._dp*mono(70) + 142*mono(71) - 182*mono(72) + 126*mono(73) - &
     &  224._dp/5._dp*mono(74) + 32._dp/5._dp*mono(75)) + g3eval(10)*(101._dp/10._dp - 243._dp/10._dp*mono(1) + &
     &  37._dp/2._dp*mono(2) - 3*mono(3) - mono(4) + 50*mono(14) - 130*mono(15) + 118*mono(16) - 77._dp/2._dp* &
     & mono(17) + 2*mono(18) + 76*mono(28) - 373._dp/2._dp*mono(29) + 147*mono(30) - 35._dp/2._dp*mono(31) - 22* &
     & mono(32) + 6*mono(33) + 29*mono(42) - 39._dp/2._dp*mono(43) - 91*mono(44) + 315._dp/2._dp*mono(45) - 91* &
     & mono(46) + 18*mono(47) + 15._dp/2._dp*mono(56) - 20*mono(57) + 105._dp/2._dp*mono(58) - 191._dp/2._dp* &
     & mono(59) + 93*mono(60) - 44*mono(61) + 8*mono(62) + 57._dp/5._dp*mono(69) - 637._dp/10._dp*mono(70) + 151* &
     & mono(71) - 187*mono(72) + 127*mono(73) - 224._dp/5._dp*mono(74) + 32._dp/5._dp*mono(75)) + logeval(5)* &
     & (logeval(5)*(-47._dp/20._dp + 121._dp/20._dp*mono(1) - 21._dp/4._dp*mono(2) + 3._dp/2._dp*mono(3) - 11* &
     & mono(14) + 30*mono(15) - 29*mono(16) + 43._dp/4._dp*mono(17) - mono(18) - 16*mono(28) + 161._dp/4._dp* &
     & mono(29) - 63._dp/2._dp*mono(30) + 9._dp/4._dp*mono(31) + 6*mono(32) - 3._dp/2._dp*mono(33) - 11._dp/2._dp* &
     & mono(42) + 5._dp/4._dp*mono(43) + 27*mono(44) - 171._dp/4._dp*mono(45) + 24*mono(46) - 9._dp/2._dp*mono(47) - &
     &  9._dp/4._dp*mono(56) + 7*mono(57) - 61._dp/4._dp*mono(58) + 97._dp/4._dp*mono(59) - 23*mono(60) + 11* &
     & mono(61) - 2*mono(62) - 33._dp/10._dp*mono(69) + 353._dp/20._dp*mono(70) - 40*mono(71) + 48*mono(72) - 32* &
     & mono(73) + 56._dp/5._dp*mono(74) - 8._dp/5._dp*mono(75)) + g2eval(5)*(37._dp/5._dp - 96._dp/5._dp*mono(1) + &
     &  17*mono(2) - 5*mono(3) + 36*mono(14) - 99*mono(15) + 98*mono(16) - 38*mono(17) + 4*mono(18) + 53*mono(28) - &
     &  139*mono(29) + 126*mono(30) - 34*mono(31) - 7*mono(32) + 3*mono(33) + 20*mono(42) - 24*mono(43) - 31* &
     & mono(44) + 73*mono(45) - 45*mono(46) + 9*mono(47) + 2*mono(56) - 2*mono(57) + 15*mono(58) - 41*mono(59) + 45* &
     & mono(60) - 22*mono(61) + 4*mono(62) + 24._dp/5._dp*mono(69) - 142._dp/5._dp*mono(70) + 71*mono(71) - 91* &
     & mono(72) + 63*mono(73) - 112._dp/5._dp*mono(74) + 16._dp/5._dp*mono(75)) + logeval(6)*(27._dp/10._dp + &
     &  49._dp/10._dp*mono(1) - 47._dp/2._dp*mono(2) + 20*mono(3) + mono(4) - 33._dp/5._dp*mono(5) + 9._dp/5._dp* &
     & mono(6) + 22*mono(14) - 9*mono(15) - 87*mono(16) + 257._dp/2._dp*mono(17) - 59*mono(18) + 4*mono(19) + 2* &
     & mono(20) + 59*mono(28) - 223._dp/2._dp*mono(29) + 16*mono(30) + 189._dp/2._dp*mono(31) - 67*mono(32) + 11* &
     & mono(33) + mono(34) + 45*mono(42) - 175._dp/2._dp*mono(43) + 23*mono(44) + 127._dp/2._dp*mono(45) - 53* &
     & mono(46) + 12*mono(47) + 31._dp/2._dp*mono(56) - 43*mono(57) + 127._dp/2._dp*mono(58) - 133._dp/2._dp* &
     & mono(59) + 50*mono(60) - 22*mono(61) + 4*mono(62) + 7*mono(69) - 71._dp/2._dp*mono(70) + 80*mono(71) - 96* &
     & mono(72) + 64*mono(73) - 112._dp/5._dp*mono(74) + 16._dp/5._dp*mono(75))) + logeval(1)*(logeval(5)*(- &
     & 141._dp/10._dp + 363._dp/10._dp*mono(1) - 63._dp/2._dp*mono(2) + 9*mono(3) - 66*mono(14) + 178*mono(15) - 170* &
     & mono(16) + 125._dp/2._dp*mono(17) - 6*mono(18) - 100*mono(28) + 517._dp/2._dp*mono(29) - 225*mono(30) + &
     &  107._dp/2._dp*mono(31) + 16*mono(32) - 6*mono(33) - 45*mono(42) + 135._dp/2._dp*mono(43) + 39*mono(44) - &
     &  267._dp/2._dp*mono(45) + 87*mono(46) - 18*mono(47) - 23._dp/2._dp*mono(56) + 32*mono(57) - 131._dp/2._dp* &
     & mono(58) + 203._dp/2._dp*mono(59) - 94*mono(60) + 44*mono(61) - 8*mono(62) - 57._dp/5._dp*mono(69) + &
     &  637._dp/10._dp*mono(70) - 151*mono(71) + 187*mono(72) - 127*mono(73) + 224._dp/5._dp*mono(74) - 32._dp/5._dp* &
     & mono(75)) + logeval(1)*(-65._dp/4._dp + 207._dp/4._dp*mono(1) - 245._dp/4._dp*mono(2) + 30*mono(3) - 2* &
     & mono(4) - 33._dp/10._dp*mono(5) + 9._dp/10._dp*mono(6) - 71*mono(14) + 465._dp/2._dp*mono(15) - 589._dp/2._dp* &
     & mono(16) + 703._dp/4._dp*mono(17) - 93._dp/2._dp*mono(18) + 2*mono(19) + mono(20) - 199._dp/2._dp*mono(28) + &
     &  1235._dp/4._dp*mono(29) - 361*mono(30) + 747._dp/4._dp*mono(31) - 73._dp/2._dp*mono(32) - 1._dp/2._dp* &
     & mono(33) + 1._dp/2._dp*mono(34) - 97._dp/2._dp*mono(42) + 471._dp/4._dp*mono(43) - 151._dp/2._dp*mono(44) - &
     &  111._dp/4._dp*mono(45) + 89._dp/2._dp*mono(46) - 12*mono(47) - 61._dp/4._dp*mono(56) + 103._dp/2._dp* &
     & mono(57) - 351._dp/4._dp*mono(58) + 397._dp/4._dp*mono(59) - 151._dp/2._dp*mono(60) + 33*mono(61) - 6* &
     & mono(62) - 99._dp/10._dp*mono(69) + 1059._dp/20._dp*mono(70) - 120*mono(71) + 144*mono(72) - 96*mono(73) + &
     &  168._dp/5._dp*mono(74) - 24._dp/5._dp*mono(75)) + logeval(6)*(181._dp/10._dp - 483._dp/10._dp*mono(1) + &
     &  89._dp/2._dp*mono(2) - 15*mono(3) + mono(4) + 82*mono(14) - 226*mono(15) + 222*mono(16) - 173._dp/2._dp* &
     & mono(17) + 10*mono(18) + 124*mono(28) - 661._dp/2._dp*mono(29) + 303*mono(30) - 179._dp/2._dp*mono(31) - 10* &
     & mono(32) + 6*mono(33) + 61*mono(42) - 231._dp/2._dp*mono(43) + 13*mono(44) + 219._dp/2._dp*mono(45) - 83* &
     & mono(46) + 18*mono(47) + 31._dp/2._dp*mono(56) - 44*mono(57) + 157._dp/2._dp*mono(58) - 215._dp/2._dp* &
     & mono(59) + 95*mono(60) - 44*mono(61) + 8*mono(62) + 57._dp/5._dp*mono(69) - 637._dp/10._dp*mono(70) + 151* &
     & mono(71) - 187*mono(72) + 127*mono(73) - 224._dp/5._dp*mono(74) + 32._dp/5._dp*mono(75)))))) + inv(2)**2* &
     & (g3eval(21)*(-47._dp/10._dp + 241._dp/10._dp*mono(1) - 81._dp/2._dp*mono(2) + 25*mono(3) + mono(4) - &
     &  33._dp/5._dp*mono(5) + 9._dp/5._dp*mono(6) - 23._dp/5._dp*mono(14) + 209._dp/5._dp*mono(15) - 104*mono(16) + &
     &  233._dp/2._dp*mono(17) - 65*mono(18) + 86._dp/5._dp*mono(19) - 8._dp/5._dp*mono(20) + 179._dp/10._dp* &
     & mono(28) - 396._dp/5._dp*mono(29) + 301._dp/2._dp*mono(30) - 303._dp/2._dp*mono(31) + 83*mono(32) - &
     &  114._dp/5._dp*mono(33) + 12._dp/5._dp*mono(34) - 31._dp/5._dp*mono(42) + 351._dp/10._dp*mono(43) - 80* &
     & mono(44) + 96*mono(45) - 64*mono(46) + 112._dp/5._dp*mono(47) - 16._dp/5._dp*mono(48)) + g2eval(6)*logeval(6)* &
     & (-47._dp/10._dp + 241._dp/10._dp*mono(1) - 81._dp/2._dp*mono(2) + 25*mono(3) + mono(4) - 33._dp/5._dp* &
     & mono(5) + 9._dp/5._dp*mono(6) - 23._dp/5._dp*mono(14) + 209._dp/5._dp*mono(15) - 104*mono(16) + 233._dp/2._dp* &
     & mono(17) - 65*mono(18) + 86._dp/5._dp*mono(19) - 8._dp/5._dp*mono(20) + 179._dp/10._dp*mono(28) - &
     &  396._dp/5._dp*mono(29) + 301._dp/2._dp*mono(30) - 303._dp/2._dp*mono(31) + 83*mono(32) - 114._dp/5._dp* &
     & mono(33) + 12._dp/5._dp*mono(34) - 31._dp/5._dp*mono(42) + 351._dp/10._dp*mono(43) - 80*mono(44) + 96* &
     & mono(45) - 64*mono(46) + 112._dp/5._dp*mono(47) - 16._dp/5._dp*mono(48)) + g3eval(3)*(47._dp/10._dp - &
     &  241._dp/10._dp*mono(1) + 81._dp/2._dp*mono(2) - 25*mono(3) - mono(4) + 33._dp/5._dp*mono(5) - 9._dp/5._dp* &
     & mono(6) + 23._dp/5._dp*mono(14) - 209._dp/5._dp*mono(15) + 104*mono(16) - 233._dp/2._dp*mono(17) + 65* &
     & mono(18) - 86._dp/5._dp*mono(19) + 8._dp/5._dp*mono(20) - 179._dp/10._dp*mono(28) + 396._dp/5._dp*mono(29) - &
     &  301._dp/2._dp*mono(30) + 303._dp/2._dp*mono(31) - 83*mono(32) + 114._dp/5._dp*mono(33) - 12._dp/5._dp* &
     & mono(34) + 31._dp/5._dp*mono(42) - 351._dp/10._dp*mono(43) + 80*mono(44) - 96*mono(45) + 64*mono(46) - &
     &  112._dp/5._dp*mono(47) + 16._dp/5._dp*mono(48)) + g2eval(6)*logeval(5)*(47._dp/10._dp - 241._dp/10._dp* &
     & mono(1) + 81._dp/2._dp*mono(2) - 25*mono(3) - mono(4) + 33._dp/5._dp*mono(5) - 9._dp/5._dp*mono(6) + &
     &  23._dp/5._dp*mono(14) - 209._dp/5._dp*mono(15) + 104*mono(16) - 233._dp/2._dp*mono(17) + 65*mono(18) - &
     &  86._dp/5._dp*mono(19) + 8._dp/5._dp*mono(20) - 179._dp/10._dp*mono(28) + 396._dp/5._dp*mono(29) - &
     &  301._dp/2._dp*mono(30) + 303._dp/2._dp*mono(31) - 83*mono(32) + 114._dp/5._dp*mono(33) - 12._dp/5._dp* &
     & mono(34) + 31._dp/5._dp*mono(42) - 351._dp/10._dp*mono(43) + 80*mono(44) - 96*mono(45) + 64*mono(46) - &
     &  112._dp/5._dp*mono(47) + 16._dp/5._dp*mono(48)) + logeval(1)*logeval(2)*(107._dp/10._dp - 461._dp/10._dp* &
     & mono(1) + 143._dp/2._dp*mono(2) - 45*mono(3) + 4*mono(4) + 33._dp/5._dp*mono(5) - 9._dp/5._dp*mono(6) + &
     &  103._dp/5._dp*mono(14) - 499._dp/5._dp*mono(15) + 184*mono(16) - 333._dp/2._dp*mono(17) + 77*mono(18) - &
     &  86._dp/5._dp*mono(19) + 8._dp/5._dp*mono(20) - 39._dp/10._dp*mono(28) + 146._dp/5._dp*mono(29) - &
     &  167._dp/2._dp*mono(30) + 223._dp/2._dp*mono(31) - 74*mono(32) + 114._dp/5._dp*mono(33) - 12._dp/5._dp* &
     & mono(34) + 51._dp/5._dp*mono(42) - 491._dp/10._dp*mono(43) + 98*mono(44) - 106*mono(45) + 66*mono(46) - &
     &  112._dp/5._dp*mono(47) + 16._dp/5._dp*mono(48)) - 47._dp/40._dp*mastsqrt(1)*sqrteval(1) + 121._dp/40._dp* &
     & mastsqrt(1)*mono(1)*sqrteval(1) - 21._dp/8._dp*mastsqrt(1)*mono(2)*sqrteval(1) + 3._dp/4._dp*mastsqrt(1)* &
     & mono(3)*sqrteval(1) - 49._dp/20._dp*mastsqrt(1)*mono(14)*sqrteval(1) + 63._dp/10._dp*mastsqrt(1)*mono(15)* &
     & sqrteval(1) - 11._dp/2._dp*mastsqrt(1)*mono(16)*sqrteval(1) + 63._dp/40._dp*mastsqrt(1)*mono(17)*sqrteval(1) + &
     &  7._dp/40._dp*mastsqrt(1)*mono(28)*sqrteval(1) - 43._dp/20._dp*mastsqrt(1)*mono(29)*sqrteval(1) + &
     &  187._dp/40._dp*mastsqrt(1)*mono(30)*sqrteval(1) - 159._dp/40._dp*mastsqrt(1)*mono(31)*sqrteval(1) + &
     &  13._dp/10._dp*mastsqrt(1)*mono(32)*sqrteval(1) - 1._dp/10._dp*mastsqrt(1)*mono(33)*sqrteval(1) - &
     &  11._dp/20._dp*mastsqrt(1)*mono(42)*sqrteval(1) + 103._dp/40._dp*mastsqrt(1)*mono(43)*sqrteval(1) - &
     &  99._dp/20._dp*mastsqrt(1)*mono(44)*sqrteval(1) + 47._dp/10._dp*mastsqrt(1)*mono(45)*sqrteval(1) - &
     &  11._dp/5._dp*mastsqrt(1)*mono(46)*sqrteval(1) + 2._dp/5._dp*mastsqrt(1)*mono(47)*sqrteval(1))))))

    cL_S_nnlo_Cb_ns(3,:) = Cf_col**2*(zeta3*inv(1)*inv(4)**2*(-24 + 36*mono(1) - 12*mono(2) - 40*mono(14) + 52*mono(15) - 20*mono(16) - 22* &
     & mono(28) + 25*mono(29) - 11*mono(30)) + inv(4)*((-4*LL - 2*g3eval(12) + 8*logeval(3))*mono(1)*mono(14) + 2* &
     & logeval(3)*logeval(5)*mono(1)*mono(14) - 2*logeval(3)*logeval(6)*mono(1)*mono(14) + g3eval(6)*(8*mono(14) - 4* &
     & mono(1)*mono(14)) + logeval(1)*(-4*LL*mono(14) + 2*LL*mono(1)*mono(14)) + inv(4)*(inv(2)*mono(1)* &
     & (48._dp/5._dp - 68._dp/5._dp*mono(1) + 12._dp/5._dp*mono(2) + 23._dp/30._dp*mono(14) - 127._dp/30._dp* &
     & mono(15) + 4._dp/15._dp*mono(16) - 233._dp/30._dp*mono(28) + 217._dp/30._dp*mono(29) - 16._dp/15._dp* &
     & mono(30)) + inv(4)*(g2eval(4)*inv(2)*(12._dp/5._dp*mono(2)*mono(14)**2 + mono(14)**2*(44._dp/5._dp + &
     &  164._dp/15._dp*mono(14) - 136._dp/15._dp*mono(15) + 4._dp/3._dp*mono(16) + 64._dp/15._dp*mono(28) - &
     &  56._dp/15._dp*mono(29) + 16._dp/15._dp*mono(30)) + mono(1)*(-48._dp/5._dp*mono(1)*mono(14) + 12._dp/5._dp* &
     & mono(2)*mono(14) + mono(14)*(44._dp/5._dp + 4._dp/3._dp*mono(14) - 136._dp/15._dp*mono(15) + 4._dp/3._dp* &
     & mono(16) + 64._dp/15._dp*mono(28) - 56._dp/15._dp*mono(29) + 16._dp/15._dp*mono(30)))) + inv(2)*(logeval(5)*(- &
     & 24._dp/5._dp*mono(1)*mono(14) + 28._dp/5._dp*mono(2)*mono(14) - 12._dp/5._dp*mono(3)*mono(14) + mono(14)*(- &
     & 44._dp/5._dp*mono(14) + 20._dp/3._dp*mono(15) - 4._dp/3._dp*mono(16) - 4._dp/3._dp*mono(17) - 164._dp/15._dp* &
     & mono(28) + 44._dp/5._dp*mono(29) - 8._dp/5._dp*mono(30) - 16._dp/15._dp*mono(31) - 64._dp/15._dp*mono(42) + &
     &  56._dp/15._dp*mono(43) - 16._dp/15._dp*mono(44))) + logeval(6)*(4._dp/5._dp*mono(1)*mono(14) - 8._dp/5._dp* &
     & mono(2)*mono(14) + 12._dp/5._dp*mono(3)*mono(14) + mono(14)*(44._dp/5._dp*mono(14) - 44._dp/3._dp*mono(15) + &
     &  28._dp/3._dp*mono(16) + 4._dp/3._dp*mono(17) + 164._dp/15._dp*mono(28) - 64._dp/5._dp*mono(29) + &
     &  28._dp/5._dp*mono(30) + 16._dp/15._dp*mono(31) + 64._dp/15._dp*mono(42) - 56._dp/15._dp*mono(43) + &
     &  16._dp/15._dp*mono(44)))) + inv(4)*(g3eval(18)*inv(2)**2*(-8*mono(2)*mono(14) - 4*mono(3)*mono(14) + &
     &  12._dp/5._dp*mono(4)*mono(14) + mono(14)*(-8 - 32*mono(14) + 68*mono(15) - 160._dp/3._dp*mono(16) + &
     &  124._dp/15._dp*mono(17) + 8._dp/3._dp*mono(18) - 38*mono(28) + 196._dp/3._dp*mono(29) - 734._dp/15._dp* &
     & mono(30) + 32._dp/3._dp*mono(31) + 4._dp/3._dp*mono(32) - 64._dp/3._dp*mono(42) + 344._dp/15._dp*mono(43) - &
     &  32._dp/3._dp*mono(44) + 8._dp/3._dp*mono(45) - 94._dp/15._dp*mono(56) + 16._dp/3._dp*mono(57) - 2._dp/3._dp* &
     & mono(58)) + mono(1)*(-8 + 16*mono(1) - 8*mono(2) - 4*mono(3) + 12._dp/5._dp*mono(4) - 16*mono(14) + 68* &
     & mono(15) - 160._dp/3._dp*mono(16) + 124._dp/15._dp*mono(17) + 8._dp/3._dp*mono(18) - 38*mono(28) + &
     &  196._dp/3._dp*mono(29) - 734._dp/15._dp*mono(30) + 32._dp/3._dp*mono(31) + 4._dp/3._dp*mono(32) - &
     &  64._dp/3._dp*mono(42) + 344._dp/15._dp*mono(43) - 32._dp/3._dp*mono(44) + 8._dp/3._dp*mono(45) - &
     &  94._dp/15._dp*mono(56) + 16._dp/3._dp*mono(57) - 2._dp/3._dp*mono(58))) + g2eval(4)*inv(2)**2*(logeval(6)*(- &
     & 8*mono(2)*mono(14) - 4*mono(3)*mono(14) + 12._dp/5._dp*mono(4)*mono(14) + mono(14)*(-8 - 32*mono(14) + 68* &
     & mono(15) - 160._dp/3._dp*mono(16) + 124._dp/15._dp*mono(17) + 8._dp/3._dp*mono(18) - 38*mono(28) + &
     &  196._dp/3._dp*mono(29) - 734._dp/15._dp*mono(30) + 32._dp/3._dp*mono(31) + 4._dp/3._dp*mono(32) - &
     &  64._dp/3._dp*mono(42) + 344._dp/15._dp*mono(43) - 32._dp/3._dp*mono(44) + 8._dp/3._dp*mono(45) - &
     &  94._dp/15._dp*mono(56) + 16._dp/3._dp*mono(57) - 2._dp/3._dp*mono(58)) + mono(1)*(-8 + 16*mono(1) - 8* &
     & mono(2) - 4*mono(3) + 12._dp/5._dp*mono(4) - 16*mono(14) + 68*mono(15) - 160._dp/3._dp*mono(16) + &
     &  124._dp/15._dp*mono(17) + 8._dp/3._dp*mono(18) - 38*mono(28) + 196._dp/3._dp*mono(29) - 734._dp/15._dp* &
     & mono(30) + 32._dp/3._dp*mono(31) + 4._dp/3._dp*mono(32) - 64._dp/3._dp*mono(42) + 344._dp/15._dp*mono(43) - &
     &  32._dp/3._dp*mono(44) + 8._dp/3._dp*mono(45) - 94._dp/15._dp*mono(56) + 16._dp/3._dp*mono(57) - 2._dp/3._dp* &
     & mono(58))) + logeval(5)*(8*mono(2)*mono(14) + 4*mono(3)*mono(14) - 12._dp/5._dp*mono(4)*mono(14) + mono(1)* &
     & (8 - 16*mono(1) + 8*mono(2) + 4*mono(3) - 12._dp/5._dp*mono(4) + 16*mono(14) - 68*mono(15) + 160._dp/3._dp* &
     & mono(16) - 124._dp/15._dp*mono(17) - 8._dp/3._dp*mono(18) + 38*mono(28) - 196._dp/3._dp*mono(29) + &
     &  734._dp/15._dp*mono(30) - 32._dp/3._dp*mono(31) - 4._dp/3._dp*mono(32) + 64._dp/3._dp*mono(42) - &
     &  344._dp/15._dp*mono(43) + 32._dp/3._dp*mono(44) - 8._dp/3._dp*mono(45) + 94._dp/15._dp*mono(56) - &
     &  16._dp/3._dp*mono(57) + 2._dp/3._dp*mono(58)) + mono(14)*(8 + 32*mono(14) - 68*mono(15) + 160._dp/3._dp* &
     & mono(16) - 124._dp/15._dp*mono(17) - 8._dp/3._dp*mono(18) + 38*mono(28) - 196._dp/3._dp*mono(29) + &
     &  734._dp/15._dp*mono(30) - 32._dp/3._dp*mono(31) - 4._dp/3._dp*mono(32) + 64._dp/3._dp*mono(42) - &
     &  344._dp/15._dp*mono(43) + 32._dp/3._dp*mono(44) - 8._dp/3._dp*mono(45) + 94._dp/15._dp*mono(56) - &
     &  16._dp/3._dp*mono(57) + 2._dp/3._dp*mono(58)))))))) + inv(1)*inv(4)*((-8*g4eval(1) - 8*g4eval(2) + 4* &
     & g4eval(3) + 8*g4eval(8) - 16*g4eval(10) - 16*g4eval(17))*mono(14) + (8*g4eval(1) + 8*g4eval(2) - 4*g4eval(3) - &
     &  8*g4eval(8) + 16*g4eval(10) + 16*g4eval(17))*mono(1)*mono(14) + (-4*g4eval(1) - 4*g4eval(2) + 2*g4eval(3) + &
     &  4*g4eval(8) - 8*g4eval(10) - 8*g4eval(17))*mono(2)*mono(14) + g3eval(6)*logeval(2)*(16*mono(14) - 16*mono(1)* &
     & mono(14) + 8*mono(2)*mono(14)) + logeval(5)*(-4*g3eval(1)*mono(14) + 4*g3eval(1)*mono(1)*mono(14) - 2* &
     & g3eval(1)*mono(2)*mono(14)) + logeval(6)*(4*g3eval(1)*mono(14) - 4*g3eval(1)*mono(1)*mono(14) + 2*g3eval(1)* &
     & mono(2)*mono(14)) + logeval(2)*(logeval(5)*logeval(6)*(-4*mono(14) + 4*mono(1)*mono(14) - 2*mono(2)* &
     & mono(14)) + logeval(6)**2*(2*mono(14) - 2*mono(1)*mono(14) + mono(2)*mono(14))) + g3eval(5)*(logeval(1)*(-4* &
     & mono(14) + 4*mono(1)*mono(14) - 2*mono(2)*mono(14)) + logeval(2)*(4*mono(14) - 4*mono(1)*mono(14) + 2*mono(2)* &
     & mono(14))) + g3eval(4)*(8*LL*mono(14) - 8*LL*mono(1)*mono(14) + 4*LL*mono(2)*mono(14) + logeval(2)*(-8* &
     & mono(14) + 8*mono(1)*mono(14) - 4*mono(2)*mono(14)) + logeval(6)*(-8*mono(14) + 8*mono(1)*mono(14) - 4* &
     & mono(2)*mono(14)) + logeval(1)*(8*mono(14) - 8*mono(1)*mono(14) + 4*mono(2)*mono(14))) + zeta2*(-4*LL* &
     & mono(14) + 4*LL*mono(1)*mono(14) - 2*LL*mono(2)*mono(14) + logeval(2)*(12*mono(14) - 12*mono(1)*mono(14) + 6* &
     & mono(2)*mono(14))) + logeval(1)*(logeval(1)*(2*LL*mono(14) - 2*LL*mono(1)*mono(14) + LL*mono(2)*mono(14) + &
     &  logeval(2)*(-8*mono(14) + 8*mono(1)*mono(14) - 4*mono(2)*mono(14))) + logeval(2)*(-8*LL*mono(14) + 8*LL* &
     & mono(1)*mono(14) - 4*LL*mono(2)*mono(14) + logeval(2)*(4*mono(14) - 4*mono(1)*mono(14) + 2*mono(2)*mono(14)) + &
     &  logeval(6)*(8*mono(14) - 8*mono(1)*mono(14) + 4*mono(2)*mono(14)))) + inv(4)*(g4eval(34)*(-192 + 288* &
     & mono(1) - 96*mono(2) - 240*mono(14) + 336*mono(15) - 120*mono(16) - 96*mono(28) + 120*mono(29) - 48* &
     & mono(30)) + g4eval(25)*(-128 + 192*mono(1) - 64*mono(2) - 160*mono(14) + 224*mono(15) - 80*mono(16) - 64* &
     & mono(28) + 80*mono(29) - 32*mono(30)) + g4eval(42)*(-128 + 192*mono(1) - 64*mono(2) - 160*mono(14) + 224* &
     & mono(15) - 80*mono(16) - 64*mono(28) + 80*mono(29) - 32*mono(30)) + g4eval(40)*(-88 + 132*mono(1) - 44* &
     & mono(2) - 110*mono(14) + 154*mono(15) - 55*mono(16) - 44*mono(28) + 55*mono(29) - 22*mono(30)) + g4eval(20)*(- &
     & 96 + 144*mono(1) - 48*mono(2) - 116*mono(14) + 164*mono(15) - 58*mono(16) - 44*mono(28) + 56*mono(29) - 22* &
     & mono(30)) + g3eval(16)*logeval(6)*(-80 + 120*mono(1) - 40*mono(2) - 100*mono(14) + 140*mono(15) - 50* &
     & mono(16) - 40*mono(28) + 50*mono(29) - 20*mono(30)) + g4eval(36)*(-72 + 108*mono(1) - 36*mono(2) - 90* &
     & mono(14) + 126*mono(15) - 45*mono(16) - 36*mono(28) + 45*mono(29) - 18*mono(30)) + g4eval(46)*(-72 + 108* &
     & mono(1) - 36*mono(2) - 90*mono(14) + 126*mono(15) - 45*mono(16) - 36*mono(28) + 45*mono(29) - 18*mono(30)) + &
     &  g4eval(9)*(-48 + 72*mono(1) - 24*mono(2) - 56*mono(14) + 80*mono(15) - 28*mono(16) - 20*mono(28) + 26* &
     & mono(29) - 10*mono(30)) + g4eval(13)*(-48 + 72*mono(1) - 24*mono(2) - 56*mono(14) + 80*mono(15) - 28* &
     & mono(16) - 20*mono(28) + 26*mono(29) - 10*mono(30)) + g4eval(44)*(-32 + 48*mono(1) - 16*mono(2) - 40* &
     & mono(14) + 56*mono(15) - 20*mono(16) - 16*mono(28) + 20*mono(29) - 8*mono(30)) + g4eval(23)*(-16 + 24* &
     & mono(1) - 8*mono(2) - 24*mono(14) + 32*mono(15) - 12*mono(16) - 12*mono(28) + 14*mono(29) - 6*mono(30)) + &
     &  g3eval(9)*logeval(6)*(-16 + 24*mono(1) - 8*mono(2) - 24*mono(14) + 32*mono(15) - 12*mono(16) - 12*mono(28) + &
     &  14*mono(29) - 6*mono(30)) + g4eval(38)*(-24 + 36*mono(1) - 12*mono(2) - 30*mono(14) + 42*mono(15) - 15* &
     & mono(16) - 12*mono(28) + 15*mono(29) - 6*mono(30)) + g4eval(48)*(-24 + 36*mono(1) - 12*mono(2) - 30*mono(14) + &
     &  42*mono(15) - 15*mono(16) - 12*mono(28) + 15*mono(29) - 6*mono(30)) + logeval(6)**3*(8._dp/3._dp - 4* &
     & mono(1) + 4._dp/3._dp*mono(2) + 4*mono(14) - 16._dp/3._dp*mono(15) + 2*mono(16) + 2*mono(28) - 7._dp/3._dp* &
     & mono(29) + mono(30)) + g3eval(15)*logeval(6)*(8 - 12*mono(1) + 4*mono(2) + 10*mono(14) - 14*mono(15) + 5* &
     & mono(16) + 4*mono(28) - 5*mono(29) + 2*mono(30)) + g4eval(26)*(24 - 36*mono(1) + 12*mono(2) + 26*mono(14) - &
     &  38*mono(15) + 13*mono(16) + 8*mono(28) - 11*mono(29) + 4*mono(30)) + g4eval(45)*(16 - 24*mono(1) + 8* &
     & mono(2) + 20*mono(14) - 28*mono(15) + 10*mono(16) + 8*mono(28) - 10*mono(29) + 4*mono(30)) + g3eval(17)* &
     & logeval(6)*(16 - 24*mono(1) + 8*mono(2) + 20*mono(14) - 28*mono(15) + 10*mono(16) + 8*mono(28) - 10*mono(29) + &
     &  4*mono(30)) + g4eval(35)*(24 - 36*mono(1) + 12*mono(2) + 30*mono(14) - 42*mono(15) + 15*mono(16) + 12* &
     & mono(28) - 15*mono(29) + 6*mono(30)) + g3eval(14)*logeval(6)*(24 - 36*mono(1) + 12*mono(2) + 30*mono(14) - 42* &
     & mono(15) + 15*mono(16) + 12*mono(28) - 15*mono(29) + 6*mono(30)) + g4eval(43)*(48 - 72*mono(1) + 24*mono(2) + &
     &  60*mono(14) - 84*mono(15) + 30*mono(16) + 24*mono(28) - 30*mono(29) + 12*mono(30)) + g4eval(22)*(32 - 48* &
     & mono(1) + 16*mono(2) + 48*mono(14) - 64*mono(15) + 24*mono(16) + 24*mono(28) - 28*mono(29) + 12*mono(30)) + &
     &  g3eval(18)*logeval(6)*(72 - 108*mono(1) + 36*mono(2) + 90*mono(14) - 126*mono(15) + 45*mono(16) + 36* &
     & mono(28) - 45*mono(29) + 18*mono(30)) + g4eval(41)*(80 - 120*mono(1) + 40*mono(2) + 100*mono(14) - 140* &
     & mono(15) + 50*mono(16) + 40*mono(28) - 50*mono(29) + 20*mono(30)) + g4eval(16)*(80 - 120*mono(1) + 40* &
     & mono(2) + 104*mono(14) - 144*mono(15) + 52*mono(16) + 44*mono(28) - 54*mono(29) + 22*mono(30)) + g4eval(24)* &
     & (96 - 144*mono(1) + 48*mono(2) + 120*mono(14) - 168*mono(15) + 60*mono(16) + 48*mono(28) - 60*mono(29) + 24* &
     & mono(30)) + g4eval(37)*(96 - 144*mono(1) + 48*mono(2) + 120*mono(14) - 168*mono(15) + 60*mono(16) + 48* &
     & mono(28) - 60*mono(29) + 24*mono(30)) + g4eval(39)*(96 - 144*mono(1) + 48*mono(2) + 120*mono(14) - 168* &
     & mono(15) + 60*mono(16) + 48*mono(28) - 60*mono(29) + 24*mono(30)) + g4eval(47)*(96 - 144*mono(1) + 48* &
     & mono(2) + 120*mono(14) - 168*mono(15) + 60*mono(16) + 48*mono(28) - 60*mono(29) + 24*mono(30)) + g2eval(5)* &
     & logeval(6)**2*(96 - 144*mono(1) + 48*mono(2) + 120*mono(14) - 168*mono(15) + 60*mono(16) + 48*mono(28) - 60* &
     & mono(29) + 24*mono(30)) + g4eval(14)*(160 - 240*mono(1) + 80*mono(2) + 192*mono(14) - 272*mono(15) + 96* &
     & mono(16) + 72*mono(28) - 92*mono(29) + 36*mono(30)) + g4eval(33)*(192 - 288*mono(1) + 96*mono(2) + 240* &
     & mono(14) - 336*mono(15) + 120*mono(16) + 96*mono(28) - 120*mono(29) + 48*mono(30)) + g4eval(19)*(256 - 384* &
     & mono(1) + 128*mono(2) + 320*mono(14) - 448*mono(15) + 160*mono(16) + 128*mono(28) - 160*mono(29) + 64* &
     & mono(30)) + mastsqrt(5)*(2 - 3*mono(1) + mono(2) + 5._dp/2._dp*mono(14) - 7._dp/2._dp*mono(15) + 5._dp/4._dp* &
     & mono(16) + mono(28) - 5._dp/4._dp*mono(29) + 1._dp/2._dp*mono(30)) + g3eval(5)*(logeval(5)*(24 - 36*mono(1) + &
     &  12*mono(2) + 26*mono(14) - 38*mono(15) + 13*mono(16) + 8*mono(28) - 11*mono(29) + 4*mono(30)) + logeval(6)* &
     & (24 - 36*mono(1) + 12*mono(2) + 30*mono(14) - 42*mono(15) + 15*mono(16) + 12*mono(28) - 15*mono(29) + 6* &
     & mono(30))) + g2eval(4)*(logeval(5)*(logeval(6)*(-56 + 84*mono(1) - 28*mono(2) - 70*mono(14) + 98*mono(15) - &
     &  35*mono(16) - 28*mono(28) + 35*mono(29) - 14*mono(30)) + logeval(5)*(-4 + 6*mono(1) - 2*mono(2) - 5* &
     & mono(14) + 7*mono(15) - 5._dp/2._dp*mono(16) - 2*mono(28) + 5._dp/2._dp*mono(29) - mono(30))) + logeval(6)**2* &
     & (20 - 30*mono(1) + 10*mono(2) + 25*mono(14) - 35*mono(15) + 25._dp/2._dp*mono(16) + 10*mono(28) - &
     &  25._dp/2._dp*mono(29) + 5*mono(30)) + g3eval(5)*(48 - 72*mono(1) + 24*mono(2) + 60*mono(14) - 84*mono(15) + &
     &  30*mono(16) + 24*mono(28) - 30*mono(29) + 12*mono(30))) + g3eval(10)*(logeval(6)*(-104 + 156*mono(1) - 52* &
     & mono(2) - 134*mono(14) + 186*mono(15) - 67*mono(16) - 56*mono(28) + 69*mono(29) - 28*mono(30)) + logeval(5)* &
     & (40 - 60*mono(1) + 20*mono(2) + 54*mono(14) - 74*mono(15) + 27*mono(16) + 24*mono(28) - 29*mono(29) + 12* &
     & mono(30))) + zeta2*(g2eval(3)*(-192 + 288*mono(1) - 96*mono(2) - 240*mono(14) + 336*mono(15) - 120*mono(16) - &
     &  96*mono(28) + 120*mono(29) - 48*mono(30)) + logeval(1)*(-96 + 144*mono(1) - 48*mono(2) - 124*mono(14) + 172* &
     & mono(15) - 62*mono(16) - 52*mono(28) + 64*mono(29) - 26*mono(30)) + g2eval(4)*(8 - 12*mono(1) + 4*mono(2) + &
     &  10*mono(14) - 14*mono(15) + 5*mono(16) + 4*mono(28) - 5*mono(29) + 2*mono(30)) + logeval(5)*(24 - 36* &
     & mono(1) + 12*mono(2) + 30*mono(14) - 42*mono(15) + 15*mono(16) + 12*mono(28) - 15*mono(29) + 6*mono(30)) + &
     &  logeval(6)*(56 - 84*mono(1) + 28*mono(2) + 74*mono(14) - 102*mono(15) + 37*mono(16) + 32*mono(28) - 39* &
     & mono(29) + 16*mono(30))) + g3eval(19)*(logeval(6)*(-192 + 288*mono(1) - 96*mono(2) - 240*mono(14) + 336* &
     & mono(15) - 120*mono(16) - 96*mono(28) + 120*mono(29) - 48*mono(30)) + logeval(5)*(96 - 144*mono(1) + 48* &
     & mono(2) + 120*mono(14) - 168*mono(15) + 60*mono(16) + 48*mono(28) - 60*mono(29) + 24*mono(30))) + g3eval(20)* &
     & (logeval(5)*(-48 + 72*mono(1) - 24*mono(2) - 60*mono(14) + 84*mono(15) - 30*mono(16) - 24*mono(28) + 30* &
     & mono(29) - 12*mono(30)) + logeval(6)*(96 - 144*mono(1) + 48*mono(2) + 120*mono(14) - 168*mono(15) + 60* &
     & mono(16) + 48*mono(28) - 60*mono(29) + 24*mono(30))) + g3eval(6)*(logeval(5)*(-32 + 48*mono(1) - 16*mono(2) - &
     &  44*mono(14) + 60*mono(15) - 22*mono(16) - 20*mono(28) + 24*mono(29) - 10*mono(30)) + logeval(6)*(160 - 240* &
     & mono(1) + 80*mono(2) + 204*mono(14) - 284*mono(15) + 102*mono(16) + 84*mono(28) - 104*mono(29) + 42* &
     & mono(30))) + g2eval(3)*(logeval(6)**2*(-48 + 72*mono(1) - 24*mono(2) - 60*mono(14) + 84*mono(15) - 30* &
     & mono(16) - 24*mono(28) + 30*mono(29) - 12*mono(30)) + logeval(5)*(logeval(5)*(-48 + 72*mono(1) - 24*mono(2) - &
     &  60*mono(14) + 84*mono(15) - 30*mono(16) - 24*mono(28) + 30*mono(29) - 12*mono(30)) + logeval(6)*(96 - 144* &
     & mono(1) + 48*mono(2) + 120*mono(14) - 168*mono(15) + 60*mono(16) + 48*mono(28) - 60*mono(29) + 24* &
     & mono(30)))) + logeval(5)*(g2eval(5)*logeval(6)*(-144 + 216*mono(1) - 72*mono(2) - 180*mono(14) + 252* &
     & mono(15) - 90*mono(16) - 72*mono(28) + 90*mono(29) - 36*mono(30)) + g3eval(14)*(-24 + 36*mono(1) - 12* &
     & mono(2) - 30*mono(14) + 42*mono(15) - 15*mono(16) - 12*mono(28) + 15*mono(29) - 6*mono(30)) + g3eval(18)*(- &
     & 24 + 36*mono(1) - 12*mono(2) - 30*mono(14) + 42*mono(15) - 15*mono(16) - 12*mono(28) + 15*mono(29) - 6* &
     & mono(30)) + logeval(6)**2*(-16 + 24*mono(1) - 8*mono(2) - 22*mono(14) + 30*mono(15) - 11*mono(16) - 10* &
     & mono(28) + 12*mono(29) - 5*mono(30)) + g3eval(17)*(-16 + 24*mono(1) - 8*mono(2) - 20*mono(14) + 28*mono(15) - &
     &  10*mono(16) - 8*mono(28) + 10*mono(29) - 4*mono(30)) + g3eval(16)*(16 - 24*mono(1) + 8*mono(2) + 20* &
     & mono(14) - 28*mono(15) + 10*mono(16) + 8*mono(28) - 10*mono(29) + 4*mono(30)) + g3eval(9)*(16 - 24*mono(1) + &
     &  8*mono(2) + 24*mono(14) - 32*mono(15) + 12*mono(16) + 12*mono(28) - 14*mono(29) + 6*mono(30)) + g3eval(15)* &
     & (40 - 60*mono(1) + 20*mono(2) + 50*mono(14) - 70*mono(15) + 25*mono(16) + 20*mono(28) - 25*mono(29) + 10* &
     & mono(30)) + logeval(5)*(logeval(6)*(-4 + 6*mono(1) - 2*mono(2) - 3*mono(14) + 5*mono(15) - 3._dp/2._dp* &
     & mono(16) + 1._dp/2._dp*mono(29)) + g2eval(5)*(48 - 72*mono(1) + 24*mono(2) + 60*mono(14) - 84*mono(15) + 30* &
     & mono(16) + 24*mono(28) - 30*mono(29) + 12*mono(30)) + logeval(5)*(28._dp/3._dp - 14*mono(1) + 14._dp/3._dp* &
     & mono(2) + 35._dp/3._dp*mono(14) - 49._dp/3._dp*mono(15) + 35._dp/6._dp*mono(16) + 14._dp/3._dp*mono(28) - &
     &  35._dp/6._dp*mono(29) + 7._dp/3._dp*mono(30)))) + logeval(1)*(g3eval(6)*(-160 + 240*mono(1) - 80*mono(2) - &
     &  200*mono(14) + 280*mono(15) - 100*mono(16) - 80*mono(28) + 100*mono(29) - 40*mono(30)) + logeval(6)**2*(28 - &
     &  42*mono(1) + 14*mono(2) + 33*mono(14) - 47*mono(15) + 33._dp/2._dp*mono(16) + 12*mono(28) - 31._dp/2._dp* &
     & mono(29) + 6*mono(30)) + logeval(5)*(logeval(5)*(-4 + 6*mono(1) - 2*mono(2) - 5*mono(14) + 7*mono(15) - &
     &  5._dp/2._dp*mono(16) - 2*mono(28) + 5._dp/2._dp*mono(29) - mono(30)) + logeval(6)*(8 - 12*mono(1) + 4* &
     & mono(2) + 14*mono(14) - 18*mono(15) + 7*mono(16) + 8*mono(28) - 9*mono(29) + 4*mono(30))) + logeval(1)* &
     & (logeval(6)*(-40 + 60*mono(1) - 20*mono(2) - 52*mono(14) + 72*mono(15) - 26*mono(16) - 22*mono(28) + 27* &
     & mono(29) - 11*mono(30)) + logeval(1)*(44._dp/3._dp - 22*mono(1) + 22._dp/3._dp*mono(2) + 58._dp/3._dp* &
     & mono(14) - 80._dp/3._dp*mono(15) + 29._dp/3._dp*mono(16) + 25._dp/3._dp*mono(28) - 61._dp/6._dp*mono(29) + &
     &  25._dp/6._dp*mono(30)))) + g3eval(2)*inv(2)**2*(28._dp/5._dp - 154._dp/5._dp*mono(1) + 54*mono(2) - 36* &
     & mono(3) + 44._dp/5._dp*mono(5) - 12._dp/5._dp*mono(6) + 32._dp/15._dp*mono(14) - 671._dp/15._dp*mono(15) + &
     &  362._dp/3._dp*mono(16) - 433._dp/3._dp*mono(17) + 254._dp/3._dp*mono(18) - 344._dp/15._dp*mono(19) + &
     &  32._dp/15._dp*mono(20) - 136._dp/5._dp*mono(28) + 503._dp/5._dp*mono(29) - 190*mono(30) + 197*mono(31) - 110* &
     & mono(32) + 152._dp/5._dp*mono(33) - 16._dp/5._dp*mono(34) + 4._dp/15._dp*mono(42) - 502._dp/15._dp*mono(43) + &
     &  298._dp/3._dp*mono(44) - 380._dp/3._dp*mono(45) + 256._dp/3._dp*mono(46) - 448._dp/15._dp*mono(47) + &
     &  64._dp/15._dp*mono(48)) + inv(4)*(inv(2)*logeval(1)*(-96._dp/5._dp + 192._dp/5._dp*mono(1) - 112._dp/5._dp* &
     & mono(2) - 4._dp/5._dp*mono(3) + 12._dp/5._dp*mono(4) - 70._dp/3._dp*mono(14) + 228._dp/5._dp*mono(15) - &
     &  1039._dp/30._dp*mono(16) + 73._dp/10._dp*mono(17) + 4._dp/15._dp*mono(18) + 332._dp/15._dp*mono(28) - &
     &  916._dp/15._dp*mono(29) + 43*mono(30) - 101._dp/15._dp*mono(31) - 32._dp/15._dp*mono(32) + 22*mono(42) - &
     &  160._dp/3._dp*mono(43) + 1081._dp/30._dp*mono(44) - 25._dp/6._dp*mono(45) - 32._dp/15._dp*mono(46)) + inv(4)* &
     & (g3eval(5)*inv(2)**2*(16*mono(1) - 40*mono(2) + 32*mono(3) - 44._dp/5._dp*mono(5) + 12._dp/5._dp*mono(6) + 12* &
     & mono(14) + 38*mono(15) - 154*mono(16) + 554._dp/3._dp*mono(17) - 242._dp/3._dp*mono(18) + 16._dp/3._dp* &
     & mono(19) + 8._dp/3._dp*mono(20) + 56*mono(28) - 64*mono(29) - 28*mono(30) + 328._dp/3._dp*mono(31) - &
     &  208._dp/3._dp*mono(32) + 32._dp/3._dp*mono(33) + 4._dp/3._dp*mono(34) + 76*mono(42) - 122*mono(43) + 90* &
     & mono(44) - 26*mono(45) - 6*mono(46) + 4*mono(47) + 152._dp/3._dp*mono(56) - 224._dp/3._dp*mono(57) + &
     &  136._dp/3._dp*mono(58) - 52._dp/3._dp*mono(59) + 4*mono(60) + 248._dp/15._dp*mono(69) - 404._dp/15._dp* &
     & mono(70) + 44._dp/3._dp*mono(71) - 8._dp/3._dp*mono(72)) + zeta2*inv(2)**2*(-152._dp/5._dp + 516._dp/5._dp* &
     & mono(1) - 132*mono(2) + 68*mono(3) - 4*mono(4) - 44._dp/5._dp*mono(5) + 12._dp/5._dp*mono(6) - 400._dp/3._dp* &
     & mono(14) + 1372._dp/3._dp*mono(15) - 1895._dp/3._dp*mono(16) + 1222._dp/3._dp*mono(17) - 347._dp/3._dp* &
     & mono(18) + 16._dp/3._dp*mono(19) + 8._dp/3._dp*mono(20) - 560._dp/3._dp*mono(28) + 1676._dp/3._dp*mono(29) - &
     &  2077._dp/3._dp*mono(30) + 1154._dp/3._dp*mono(31) - 241._dp/3._dp*mono(32) - 4._dp/3._dp*mono(33) + &
     &  4._dp/3._dp*mono(34) - 104*mono(42) + 160*mono(43) - 11*mono(44) - 162*mono(45) + 133*mono(46) - 32* &
     & mono(47) - 200._dp/3._dp*mono(56) + 440._dp/3._dp*mono(57) - 619._dp/3._dp*mono(58) + 730._dp/3._dp*mono(59) - &
     &  197*mono(60) + 88*mono(61) - 16*mono(62) - 632._dp/15._dp*mono(69) + 2516._dp/15._dp*mono(70) - &
     &  1004._dp/3._dp*mono(71) + 1160._dp/3._dp*mono(72) - 256*mono(73) + 448._dp/5._dp*mono(74) - 64._dp/5._dp* &
     & mono(75)) + inv(2)**2*(g3eval(10)*(-84._dp/5._dp + 222._dp/5._dp*mono(1) - 42*mono(2) + 12*mono(3) - 80* &
     & mono(14) + 211*mono(15) - 222*mono(16) + 89*mono(17) - 10*mono(18) - 124*mono(28) + 263*mono(29) - 234* &
     & mono(30) + 59*mono(31) + 20*mono(32) - 8*mono(33) - 76*mono(42) + 15*mono(43) + 162*mono(44) - 221*mono(45) + &
     &  120*mono(46) - 24*mono(47) - 160._dp/3._dp*mono(56) + 157._dp/3._dp*mono(57) - 140._dp/3._dp*mono(58) + 109* &
     & mono(59) - 364._dp/3._dp*mono(60) + 176._dp/3._dp*mono(61) - 32._dp/3._dp*mono(62) - 508._dp/15._dp*mono(69) + &
     &  1654._dp/15._dp*mono(70) - 628._dp/3._dp*mono(71) + 248*mono(72) - 506._dp/3._dp*mono(73) + 896._dp/15._dp* &
     & mono(74) - 128._dp/15._dp*mono(75)) + g3eval(19)*(-112._dp/5._dp + 296._dp/5._dp*mono(1) - 56*mono(2) + 16* &
     & mono(3) - 328._dp/3._dp*mono(14) + 880._dp/3._dp*mono(15) - 944._dp/3._dp*mono(16) + 392._dp/3._dp*mono(17) - &
     &  16*mono(18) - 512._dp/3._dp*mono(28) + 1148._dp/3._dp*mono(29) - 1120._dp/3._dp*mono(30) + 388._dp/3._dp* &
     & mono(31) + 8*mono(32) - 8*mono(33) - 104*mono(42) + 56*mono(43) + 124*mono(44) - 200*mono(45) + 116*mono(46) - &
     &  24*mono(47) - 176._dp/3._dp*mono(56) + 92._dp/3._dp*mono(57) - 16._dp/3._dp*mono(58) + 260._dp/3._dp* &
     & mono(59) - 352._dp/3._dp*mono(60) + 176._dp/3._dp*mono(61) - 32._dp/3._dp*mono(62) - 512._dp/15._dp*mono(69) + &
     &  1496._dp/15._dp*mono(70) - 572._dp/3._dp*mono(71) + 712._dp/3._dp*mono(72) - 500._dp/3._dp*mono(73) + &
     &  896._dp/15._dp*mono(74) - 128._dp/15._dp*mono(75)) + logeval(6)**2*(14._dp/5._dp + 3._dp/5._dp*mono(1) - 13* &
     & mono(2) + 14*mono(3) - 22._dp/5._dp*mono(5) + 6._dp/5._dp*mono(6) + 62._dp/3._dp*mono(14) - 121._dp/6._dp* &
     & mono(15) - 107._dp/3._dp*mono(16) + 151._dp/2._dp*mono(17) - 115._dp/3._dp*mono(18) + 8._dp/3._dp*mono(19) + &
     &  4._dp/3._dp*mono(20) + 154._dp/3._dp*mono(28) - 491._dp/6._dp*mono(29) + 80._dp/3._dp*mono(30) + &
     &  99._dp/2._dp*mono(31) - 125._dp/3._dp*mono(32) + 22._dp/3._dp*mono(33) + 2._dp/3._dp*mono(34) + 50*mono(42) - &
     &  113._dp/2._dp*mono(43) - 2*mono(44) + 95._dp/2._dp*mono(45) - 35*mono(46) + 8*mono(47) + 100._dp/3._dp* &
     & mono(56) - 275._dp/6._dp*mono(57) + 107._dp/3._dp*mono(58) - 75._dp/2._dp*mono(59) + 97._dp/3._dp*mono(60) - &
     &  44._dp/3._dp*mono(61) + 8._dp/3._dp*mono(62) + 44._dp/3._dp*mono(69) - 116._dp/3._dp*mono(70) + &
     &  181._dp/3._dp*mono(71) - 65*mono(72) + 128._dp/3._dp*mono(73) - 224._dp/15._dp*mono(74) + 32._dp/15._dp* &
     & mono(75)) + g3eval(20)*(56._dp/5._dp - 148._dp/5._dp*mono(1) + 28*mono(2) - 8*mono(3) + 164._dp/3._dp* &
     & mono(14) - 440._dp/3._dp*mono(15) + 472._dp/3._dp*mono(16) - 196._dp/3._dp*mono(17) + 8*mono(18) + &
     &  256._dp/3._dp*mono(28) - 574._dp/3._dp*mono(29) + 560._dp/3._dp*mono(30) - 194._dp/3._dp*mono(31) - 4* &
     & mono(32) + 4*mono(33) + 52*mono(42) - 28*mono(43) - 62*mono(44) + 100*mono(45) - 58*mono(46) + 12*mono(47) + &
     &  88._dp/3._dp*mono(56) - 46._dp/3._dp*mono(57) + 8._dp/3._dp*mono(58) - 130._dp/3._dp*mono(59) + &
     &  176._dp/3._dp*mono(60) - 88._dp/3._dp*mono(61) + 16._dp/3._dp*mono(62) + 256._dp/15._dp*mono(69) - &
     &  748._dp/15._dp*mono(70) + 286._dp/3._dp*mono(71) - 356._dp/3._dp*mono(72) + 250._dp/3._dp*mono(73) - &
     &  448._dp/15._dp*mono(74) + 64._dp/15._dp*mono(75)) + g2eval(5)*logeval(6)*(56._dp/5._dp - 148._dp/5._dp* &
     & mono(1) + 28*mono(2) - 8*mono(3) + 164._dp/3._dp*mono(14) - 440._dp/3._dp*mono(15) + 472._dp/3._dp*mono(16) - &
     &  196._dp/3._dp*mono(17) + 8*mono(18) + 256._dp/3._dp*mono(28) - 574._dp/3._dp*mono(29) + 560._dp/3._dp* &
     & mono(30) - 194._dp/3._dp*mono(31) - 4*mono(32) + 4*mono(33) + 52*mono(42) - 28*mono(43) - 62*mono(44) + 100* &
     & mono(45) - 58*mono(46) + 12*mono(47) + 88._dp/3._dp*mono(56) - 46._dp/3._dp*mono(57) + 8._dp/3._dp*mono(58) - &
     &  130._dp/3._dp*mono(59) + 176._dp/3._dp*mono(60) - 88._dp/3._dp*mono(61) + 16._dp/3._dp*mono(62) + &
     &  256._dp/15._dp*mono(69) - 748._dp/15._dp*mono(70) + 286._dp/3._dp*mono(71) - 356._dp/3._dp*mono(72) + &
     &  250._dp/3._dp*mono(73) - 448._dp/15._dp*mono(74) + 64._dp/15._dp*mono(75)) + logeval(5)*(logeval(6)*(- &
     & 28._dp/5._dp - 6._dp/5._dp*mono(1) + 26*mono(2) - 28*mono(3) + 44._dp/5._dp*mono(5) - 12._dp/5._dp*mono(6) - &
     &  124._dp/3._dp*mono(14) + 121._dp/3._dp*mono(15) + 214._dp/3._dp*mono(16) - 151*mono(17) + 230._dp/3._dp* &
     & mono(18) - 16._dp/3._dp*mono(19) - 8._dp/3._dp*mono(20) - 308._dp/3._dp*mono(28) + 491._dp/3._dp*mono(29) - &
     &  160._dp/3._dp*mono(30) - 99*mono(31) + 250._dp/3._dp*mono(32) - 44._dp/3._dp*mono(33) - 4._dp/3._dp* &
     & mono(34) - 100*mono(42) + 113*mono(43) + 4*mono(44) - 95*mono(45) + 70*mono(46) - 16*mono(47) - 200._dp/3._dp* &
     & mono(56) + 275._dp/3._dp*mono(57) - 214._dp/3._dp*mono(58) + 75*mono(59) - 194._dp/3._dp*mono(60) + &
     &  88._dp/3._dp*mono(61) - 16._dp/3._dp*mono(62) - 88._dp/3._dp*mono(69) + 232._dp/3._dp*mono(70) - &
     &  362._dp/3._dp*mono(71) + 130*mono(72) - 256._dp/3._dp*mono(73) + 448._dp/15._dp*mono(74) - 64._dp/15._dp* &
     & mono(75)) + g2eval(5)*(-56._dp/5._dp + 148._dp/5._dp*mono(1) - 28*mono(2) + 8*mono(3) - 164._dp/3._dp* &
     & mono(14) + 440._dp/3._dp*mono(15) - 472._dp/3._dp*mono(16) + 196._dp/3._dp*mono(17) - 8*mono(18) - &
     &  256._dp/3._dp*mono(28) + 574._dp/3._dp*mono(29) - 560._dp/3._dp*mono(30) + 194._dp/3._dp*mono(31) + 4* &
     & mono(32) - 4*mono(33) - 52*mono(42) + 28*mono(43) + 62*mono(44) - 100*mono(45) + 58*mono(46) - 12*mono(47) - &
     &  88._dp/3._dp*mono(56) + 46._dp/3._dp*mono(57) - 8._dp/3._dp*mono(58) + 130._dp/3._dp*mono(59) - &
     &  176._dp/3._dp*mono(60) + 88._dp/3._dp*mono(61) - 16._dp/3._dp*mono(62) - 256._dp/15._dp*mono(69) + &
     &  748._dp/15._dp*mono(70) - 286._dp/3._dp*mono(71) + 356._dp/3._dp*mono(72) - 250._dp/3._dp*mono(73) + &
     &  448._dp/15._dp*mono(74) - 64._dp/15._dp*mono(75)) + logeval(5)*(14._dp/5._dp - 37._dp/5._dp*mono(1) + 7* &
     & mono(2) - 2*mono(3) + 44._dp/3._dp*mono(14) - 235._dp/6._dp*mono(15) + 124._dp/3._dp*mono(16) - 101._dp/6._dp* &
     & mono(17) + 2*mono(18) + 70._dp/3._dp*mono(28) - 299._dp/6._dp*mono(29) + 122._dp/3._dp*mono(30) - &
     &  31._dp/6._dp*mono(31) - 7*mono(32) + 2*mono(33) + 12*mono(42) + 9._dp/2._dp*mono(43) - 47*mono(44) + &
     &  121._dp/2._dp*mono(45) - 32*mono(46) + 6*mono(47) + 8*mono(56) - 17._dp/2._dp*mono(57) + 13*mono(58) - &
     &  173._dp/6._dp*mono(59) + 91._dp/3._dp*mono(60) - 44._dp/3._dp*mono(61) + 8._dp/3._dp*mono(62) + 32._dp/5._dp* &
     & mono(69) - 126._dp/5._dp*mono(70) + 53*mono(71) - 191._dp/3._dp*mono(72) + 128._dp/3._dp*mono(73) - &
     &  224._dp/15._dp*mono(74) + 32._dp/15._dp*mono(75))) + logeval(1)*(logeval(1)*(18 - 59*mono(1) + 73*mono(2) - &
     &  36*mono(3) + 2*mono(4) + 22._dp/5._dp*mono(5) - 6._dp/5._dp*mono(6) + 250._dp/3._dp*mono(14) - &
     &  1643._dp/6._dp*mono(15) + 1091._dp/3._dp*mono(16) - 447._dp/2._dp*mono(17) + 181._dp/3._dp*mono(18) - &
     &  8._dp/3._dp*mono(19) - 4._dp/3._dp*mono(20) + 380._dp/3._dp*mono(28) - 2191._dp/6._dp*mono(29) + &
     &  1318._dp/3._dp*mono(30) - 473._dp/2._dp*mono(31) + 143._dp/3._dp*mono(32) + 2._dp/3._dp*mono(33) - &
     &  2._dp/3._dp*mono(34) + 84*mono(42) - 305._dp/2._dp*mono(43) + 80*mono(44) + 87._dp/2._dp*mono(45) - 59* &
     & mono(46) + 16*mono(47) + 50*mono(56) - 209._dp/2._dp*mono(57) + 129*mono(58) - 267._dp/2._dp*mono(59) + 101* &
     & mono(60) - 44*mono(61) + 8*mono(62) + 126._dp/5._dp*mono(69) - 453._dp/5._dp*mono(70) + 171*mono(71) - 194* &
     & mono(72) + 128*mono(73) - 224._dp/5._dp*mono(74) + 32._dp/5._dp*mono(75)) + logeval(6)*(-84._dp/5._dp + &
     &  222._dp/5._dp*mono(1) - 42*mono(2) + 12*mono(3) - 96*mono(14) + 259*mono(15) - 274*mono(16) + 113*mono(17) - &
     &  14*mono(18) - 172*mono(28) + 407*mono(29) - 390*mono(30) + 131*mono(31) + 8*mono(32) - 8*mono(33) - 124* &
     & mono(42) + 159*mono(43) + 6*mono(44) - 149*mono(45) + 108*mono(46) - 24*mono(47) - 208._dp/3._dp*mono(56) + &
     &  301._dp/3._dp*mono(57) - 296._dp/3._dp*mono(58) + 133*mono(59) - 376._dp/3._dp*mono(60) + 176._dp/3._dp* &
     & mono(61) - 32._dp/3._dp*mono(62) - 508._dp/15._dp*mono(69) + 1654._dp/15._dp*mono(70) - 628._dp/3._dp* &
     & mono(71) + 248*mono(72) - 506._dp/3._dp*mono(73) + 896._dp/15._dp*mono(74) - 128._dp/15._dp*mono(75)) + &
     &  logeval(5)*(84._dp/5._dp - 222._dp/5._dp*mono(1) + 42*mono(2) - 12*mono(3) + 88*mono(14) - 235*mono(15) + &
     &  248*mono(16) - 101*mono(17) + 12*mono(18) + 148*mono(28) - 335*mono(29) + 312*mono(30) - 95*mono(31) - 14* &
     & mono(32) + 8*mono(33) + 100*mono(42) - 87*mono(43) - 84*mono(44) + 185*mono(45) - 114*mono(46) + 24*mono(47) + &
     &  184._dp/3._dp*mono(56) - 229._dp/3._dp*mono(57) + 218._dp/3._dp*mono(58) - 121*mono(59) + 370._dp/3._dp* &
     & mono(60) - 176._dp/3._dp*mono(61) + 32._dp/3._dp*mono(62) + 508._dp/15._dp*mono(69) - 1654._dp/15._dp* &
     & mono(70) + 628._dp/3._dp*mono(71) - 248*mono(72) + 506._dp/3._dp*mono(73) - 896._dp/15._dp*mono(74) + &
     &  128._dp/15._dp*mono(75)))))) + inv(2)**2*(logeval(1)*logeval(2)*(-108._dp/5._dp + 434._dp/5._dp*mono(1) - &
     &  126*mono(2) + 76*mono(3) - 8*mono(4) - 44._dp/5._dp*mono(5) + 12._dp/5._dp*mono(6) - 272._dp/15._dp* &
     & mono(14) + 1631._dp/15._dp*mono(15) - 644._dp/3._dp*mono(16) + 613._dp/3._dp*mono(17) - 296._dp/3._dp* &
     & mono(18) + 344._dp/15._dp*mono(19) - 32._dp/15._dp*mono(20) + 56._dp/5._dp*mono(28) - 223._dp/5._dp*mono(29) + &
     &  116*mono(30) - 153*mono(31) + 100*mono(32) - 152._dp/5._dp*mono(33) + 16._dp/5._dp*mono(34) - 244._dp/15._dp* &
     & mono(42) + 1222._dp/15._dp*mono(43) - 454._dp/3._dp*mono(44) + 452._dp/3._dp*mono(45) - 268._dp/3._dp* &
     & mono(46) + 448._dp/15._dp*mono(47) - 64._dp/15._dp*mono(48)) + g3eval(3)*(-28._dp/5._dp + 154._dp/5._dp* &
     & mono(1) - 54*mono(2) + 36*mono(3) - 44._dp/5._dp*mono(5) + 12._dp/5._dp*mono(6) - 32._dp/15._dp*mono(14) + &
     &  671._dp/15._dp*mono(15) - 362._dp/3._dp*mono(16) + 433._dp/3._dp*mono(17) - 254._dp/3._dp*mono(18) + &
     &  344._dp/15._dp*mono(19) - 32._dp/15._dp*mono(20) + 136._dp/5._dp*mono(28) - 503._dp/5._dp*mono(29) + 190* &
     & mono(30) - 197*mono(31) + 110*mono(32) - 152._dp/5._dp*mono(33) + 16._dp/5._dp*mono(34) - 4._dp/15._dp* &
     & mono(42) + 502._dp/15._dp*mono(43) - 298._dp/3._dp*mono(44) + 380._dp/3._dp*mono(45) - 256._dp/3._dp* &
     & mono(46) + 448._dp/15._dp*mono(47) - 64._dp/15._dp*mono(48)) + g2eval(6)*logeval(5)*(-28._dp/5._dp + &
     &  154._dp/5._dp*mono(1) - 54*mono(2) + 36*mono(3) - 44._dp/5._dp*mono(5) + 12._dp/5._dp*mono(6) - &
     &  32._dp/15._dp*mono(14) + 671._dp/15._dp*mono(15) - 362._dp/3._dp*mono(16) + 433._dp/3._dp*mono(17) - &
     &  254._dp/3._dp*mono(18) + 344._dp/15._dp*mono(19) - 32._dp/15._dp*mono(20) + 136._dp/5._dp*mono(28) - &
     &  503._dp/5._dp*mono(29) + 190*mono(30) - 197*mono(31) + 110*mono(32) - 152._dp/5._dp*mono(33) + 16._dp/5._dp* &
     & mono(34) - 4._dp/15._dp*mono(42) + 502._dp/15._dp*mono(43) - 298._dp/3._dp*mono(44) + 380._dp/3._dp*mono(45) - &
     &  256._dp/3._dp*mono(46) + 448._dp/15._dp*mono(47) - 64._dp/15._dp*mono(48)) + g3eval(21)*(28._dp/5._dp - &
     &  154._dp/5._dp*mono(1) + 54*mono(2) - 36*mono(3) + 44._dp/5._dp*mono(5) - 12._dp/5._dp*mono(6) + &
     &  32._dp/15._dp*mono(14) - 671._dp/15._dp*mono(15) + 362._dp/3._dp*mono(16) - 433._dp/3._dp*mono(17) + &
     &  254._dp/3._dp*mono(18) - 344._dp/15._dp*mono(19) + 32._dp/15._dp*mono(20) - 136._dp/5._dp*mono(28) + &
     &  503._dp/5._dp*mono(29) - 190*mono(30) + 197*mono(31) - 110*mono(32) + 152._dp/5._dp*mono(33) - 16._dp/5._dp* &
     & mono(34) + 4._dp/15._dp*mono(42) - 502._dp/15._dp*mono(43) + 298._dp/3._dp*mono(44) - 380._dp/3._dp*mono(45) + &
     &  256._dp/3._dp*mono(46) - 448._dp/15._dp*mono(47) + 64._dp/15._dp*mono(48)) + g2eval(6)*logeval(6)* &
     & (28._dp/5._dp - 154._dp/5._dp*mono(1) + 54*mono(2) - 36*mono(3) + 44._dp/5._dp*mono(5) - 12._dp/5._dp* &
     & mono(6) + 32._dp/15._dp*mono(14) - 671._dp/15._dp*mono(15) + 362._dp/3._dp*mono(16) - 433._dp/3._dp*mono(17) + &
     &  254._dp/3._dp*mono(18) - 344._dp/15._dp*mono(19) + 32._dp/15._dp*mono(20) - 136._dp/5._dp*mono(28) + &
     &  503._dp/5._dp*mono(29) - 190*mono(30) + 197*mono(31) - 110*mono(32) + 152._dp/5._dp*mono(33) - 16._dp/5._dp* &
     & mono(34) + 4._dp/15._dp*mono(42) - 502._dp/15._dp*mono(43) + 298._dp/3._dp*mono(44) - 380._dp/3._dp*mono(45) + &
     &  256._dp/3._dp*mono(46) - 448._dp/15._dp*mono(47) + 64._dp/15._dp*mono(48)) + g3eval(4)*(108._dp/5._dp - &
     &  434._dp/5._dp*mono(1) + 126*mono(2) - 76*mono(3) + 8*mono(4) + 44._dp/5._dp*mono(5) - 12._dp/5._dp*mono(6) + &
     &  272._dp/15._dp*mono(14) - 1631._dp/15._dp*mono(15) + 644._dp/3._dp*mono(16) - 613._dp/3._dp*mono(17) + &
     &  296._dp/3._dp*mono(18) - 344._dp/15._dp*mono(19) + 32._dp/15._dp*mono(20) - 56._dp/5._dp*mono(28) + &
     &  223._dp/5._dp*mono(29) - 116*mono(30) + 153*mono(31) - 100*mono(32) + 152._dp/5._dp*mono(33) - 16._dp/5._dp* &
     & mono(34) + 244._dp/15._dp*mono(42) - 1222._dp/15._dp*mono(43) + 454._dp/3._dp*mono(44) - 452._dp/3._dp* &
     & mono(45) + 268._dp/3._dp*mono(46) - 448._dp/15._dp*mono(47) + 64._dp/15._dp*mono(48)) + 7._dp/5._dp* &
     & mastsqrt(1)*sqrteval(1) - 37._dp/10._dp*mastsqrt(1)*mono(1)*sqrteval(1) + 7._dp/2._dp*mastsqrt(1)*mono(2)* &
     & sqrteval(1) - mastsqrt(1)*mono(3)*sqrteval(1) + 44._dp/15._dp*mastsqrt(1)*mono(14)*sqrteval(1) - &
     &  419._dp/60._dp*mastsqrt(1)*mono(15)*sqrteval(1) + 20._dp/3._dp*mastsqrt(1)*mono(16)*sqrteval(1) - &
     &  121._dp/60._dp*mastsqrt(1)*mono(17)*sqrteval(1) + 4._dp/15._dp*mastsqrt(1)*mono(28)*sqrteval(1) + &
     &  197._dp/60._dp*mastsqrt(1)*mono(29)*sqrteval(1) - 101._dp/15._dp*mastsqrt(1)*mono(30)*sqrteval(1) + &
     &  323._dp/60._dp*mastsqrt(1)*mono(31)*sqrteval(1) - 26._dp/15._dp*mastsqrt(1)*mono(32)*sqrteval(1) + &
     &  2._dp/15._dp*mastsqrt(1)*mono(33)*sqrteval(1) + 7._dp/5._dp*mastsqrt(1)*mono(42)*sqrteval(1) - 41._dp/10._dp* &
     & mastsqrt(1)*mono(43)*sqrteval(1) + 203._dp/30._dp*mastsqrt(1)*mono(44)*sqrteval(1) - 94._dp/15._dp* &
     & mastsqrt(1)*mono(45)*sqrteval(1) + 44._dp/15._dp*mastsqrt(1)*mono(46)*sqrteval(1) - 8._dp/15._dp*mastsqrt(1)* &
     & mono(47)*sqrteval(1))))) + Ca_col*Cf_col*(zeta3*inv(1)*inv(4)**2*(12 - 18*mono(1) + 6*mono(2) + 20*mono(14) - 26* &
     & mono(15) + 10*mono(16) + 11*mono(28) - 25._dp/2._dp*mono(29) + 11._dp/2._dp*mono(30)) + inv(4)*((2*LL + &
     &  g3eval(12) - 4*logeval(3))*mono(1)*mono(14) - logeval(3)*logeval(5)*mono(1)*mono(14) + logeval(3)*logeval(6)* &
     & mono(1)*mono(14) + g3eval(6)*(-4*mono(14) + 2*mono(1)*mono(14)) + logeval(1)*(2*LL*mono(14) - LL*mono(1)* &
     & mono(14)) + inv(4)*(inv(2)*mono(1)*(-24._dp/5._dp + 34._dp/5._dp*mono(1) - 6._dp/5._dp*mono(2) - &
     &  23._dp/60._dp*mono(14) + 127._dp/60._dp*mono(15) - 2._dp/15._dp*mono(16) + 233._dp/60._dp*mono(28) - &
     &  217._dp/60._dp*mono(29) + 8._dp/15._dp*mono(30)) + inv(4)*(g2eval(4)*inv(2)*(-6._dp/5._dp*mono(2)*mono(14)** &
     & 2 + mono(14)**2*(-22._dp/5._dp - 82._dp/15._dp*mono(14) + 68._dp/15._dp*mono(15) - 2._dp/3._dp*mono(16) - &
     &  32._dp/15._dp*mono(28) + 28._dp/15._dp*mono(29) - 8._dp/15._dp*mono(30)) + mono(1)*(24._dp/5._dp*mono(1)* &
     & mono(14) - 6._dp/5._dp*mono(2)*mono(14) + mono(14)*(-22._dp/5._dp - 2._dp/3._dp*mono(14) + 68._dp/15._dp* &
     & mono(15) - 2._dp/3._dp*mono(16) - 32._dp/15._dp*mono(28) + 28._dp/15._dp*mono(29) - 8._dp/15._dp*mono(30)))) + &
     &  inv(2)*(logeval(6)*(-2._dp/5._dp*mono(1)*mono(14) + 4._dp/5._dp*mono(2)*mono(14) - 6._dp/5._dp*mono(3)* &
     & mono(14) + mono(14)*(-22._dp/5._dp*mono(14) + 22._dp/3._dp*mono(15) - 14._dp/3._dp*mono(16) - 2._dp/3._dp* &
     & mono(17) - 82._dp/15._dp*mono(28) + 32._dp/5._dp*mono(29) - 14._dp/5._dp*mono(30) - 8._dp/15._dp*mono(31) - &
     &  32._dp/15._dp*mono(42) + 28._dp/15._dp*mono(43) - 8._dp/15._dp*mono(44))) + logeval(5)*(12._dp/5._dp*mono(1)* &
     & mono(14) - 14._dp/5._dp*mono(2)*mono(14) + 6._dp/5._dp*mono(3)*mono(14) + mono(14)*(22._dp/5._dp*mono(14) - &
     &  10._dp/3._dp*mono(15) + 2._dp/3._dp*mono(16) + 2._dp/3._dp*mono(17) + 82._dp/15._dp*mono(28) - 22._dp/5._dp* &
     & mono(29) + 4._dp/5._dp*mono(30) + 8._dp/15._dp*mono(31) + 32._dp/15._dp*mono(42) - 28._dp/15._dp*mono(43) + &
     &  8._dp/15._dp*mono(44)))) + inv(4)*(g3eval(18)*inv(2)**2*(4*mono(2)*mono(14) + 2*mono(3)*mono(14) - &
     &  6._dp/5._dp*mono(4)*mono(14) + mono(1)*(4 - 8*mono(1) + 4*mono(2) + 2*mono(3) - 6._dp/5._dp*mono(4) + 8* &
     & mono(14) - 34*mono(15) + 80._dp/3._dp*mono(16) - 62._dp/15._dp*mono(17) - 4._dp/3._dp*mono(18) + 19*mono(28) - &
     &  98._dp/3._dp*mono(29) + 367._dp/15._dp*mono(30) - 16._dp/3._dp*mono(31) - 2._dp/3._dp*mono(32) + &
     &  32._dp/3._dp*mono(42) - 172._dp/15._dp*mono(43) + 16._dp/3._dp*mono(44) - 4._dp/3._dp*mono(45) + &
     &  47._dp/15._dp*mono(56) - 8._dp/3._dp*mono(57) + 1._dp/3._dp*mono(58)) + mono(14)*(4 + 16*mono(14) - 34* &
     & mono(15) + 80._dp/3._dp*mono(16) - 62._dp/15._dp*mono(17) - 4._dp/3._dp*mono(18) + 19*mono(28) - 98._dp/3._dp* &
     & mono(29) + 367._dp/15._dp*mono(30) - 16._dp/3._dp*mono(31) - 2._dp/3._dp*mono(32) + 32._dp/3._dp*mono(42) - &
     &  172._dp/15._dp*mono(43) + 16._dp/3._dp*mono(44) - 4._dp/3._dp*mono(45) + 47._dp/15._dp*mono(56) - &
     &  8._dp/3._dp*mono(57) + 1._dp/3._dp*mono(58))) + g2eval(4)*inv(2)**2*(logeval(5)*(-4*mono(2)*mono(14) - 2* &
     & mono(3)*mono(14) + 6._dp/5._dp*mono(4)*mono(14) + mono(14)*(-4 - 16*mono(14) + 34*mono(15) - 80._dp/3._dp* &
     & mono(16) + 62._dp/15._dp*mono(17) + 4._dp/3._dp*mono(18) - 19*mono(28) + 98._dp/3._dp*mono(29) - &
     &  367._dp/15._dp*mono(30) + 16._dp/3._dp*mono(31) + 2._dp/3._dp*mono(32) - 32._dp/3._dp*mono(42) + &
     &  172._dp/15._dp*mono(43) - 16._dp/3._dp*mono(44) + 4._dp/3._dp*mono(45) - 47._dp/15._dp*mono(56) + &
     &  8._dp/3._dp*mono(57) - 1._dp/3._dp*mono(58)) + mono(1)*(-4 + 8*mono(1) - 4*mono(2) - 2*mono(3) + 6._dp/5._dp* &
     & mono(4) - 8*mono(14) + 34*mono(15) - 80._dp/3._dp*mono(16) + 62._dp/15._dp*mono(17) + 4._dp/3._dp*mono(18) - &
     &  19*mono(28) + 98._dp/3._dp*mono(29) - 367._dp/15._dp*mono(30) + 16._dp/3._dp*mono(31) + 2._dp/3._dp* &
     & mono(32) - 32._dp/3._dp*mono(42) + 172._dp/15._dp*mono(43) - 16._dp/3._dp*mono(44) + 4._dp/3._dp*mono(45) - &
     &  47._dp/15._dp*mono(56) + 8._dp/3._dp*mono(57) - 1._dp/3._dp*mono(58))) + logeval(6)*(4*mono(2)*mono(14) + 2* &
     & mono(3)*mono(14) - 6._dp/5._dp*mono(4)*mono(14) + mono(1)*(4 - 8*mono(1) + 4*mono(2) + 2*mono(3) - &
     &  6._dp/5._dp*mono(4) + 8*mono(14) - 34*mono(15) + 80._dp/3._dp*mono(16) - 62._dp/15._dp*mono(17) - &
     &  4._dp/3._dp*mono(18) + 19*mono(28) - 98._dp/3._dp*mono(29) + 367._dp/15._dp*mono(30) - 16._dp/3._dp* &
     & mono(31) - 2._dp/3._dp*mono(32) + 32._dp/3._dp*mono(42) - 172._dp/15._dp*mono(43) + 16._dp/3._dp*mono(44) - &
     &  4._dp/3._dp*mono(45) + 47._dp/15._dp*mono(56) - 8._dp/3._dp*mono(57) + 1._dp/3._dp*mono(58)) + mono(14)*(4 + &
     &  16*mono(14) - 34*mono(15) + 80._dp/3._dp*mono(16) - 62._dp/15._dp*mono(17) - 4._dp/3._dp*mono(18) + 19* &
     & mono(28) - 98._dp/3._dp*mono(29) + 367._dp/15._dp*mono(30) - 16._dp/3._dp*mono(31) - 2._dp/3._dp*mono(32) + &
     &  32._dp/3._dp*mono(42) - 172._dp/15._dp*mono(43) + 16._dp/3._dp*mono(44) - 4._dp/3._dp*mono(45) + &
     &  47._dp/15._dp*mono(56) - 8._dp/3._dp*mono(57) + 1._dp/3._dp*mono(58)))))))) + inv(1)*inv(4)*((4*g4eval(1) + &
     &  4*g4eval(2) - 2*g4eval(3) - 4*g4eval(8) + 8*g4eval(10) + 8*g4eval(17))*mono(14) + (-4*g4eval(1) - 4* &
     & g4eval(2) + 2*g4eval(3) + 4*g4eval(8) - 8*g4eval(10) - 8*g4eval(17))*mono(1)*mono(14) + (2*g4eval(1) + 2* &
     & g4eval(2) - g4eval(3) - 2*g4eval(8) + 4*g4eval(10) + 4*g4eval(17))*mono(2)*mono(14) + g3eval(6)*logeval(2)*(- &
     & 8*mono(14) + 8*mono(1)*mono(14) - 4*mono(2)*mono(14)) + logeval(6)*(-2*g3eval(1)*mono(14) + 2*g3eval(1)* &
     & mono(1)*mono(14) - g3eval(1)*mono(2)*mono(14)) + logeval(5)*(2*g3eval(1)*mono(14) - 2*g3eval(1)*mono(1)* &
     & mono(14) + g3eval(1)*mono(2)*mono(14)) + zeta2*(2*LL*mono(14) - 2*LL*mono(1)*mono(14) + LL*mono(2)*mono(14) + &
     &  logeval(2)*(-6*mono(14) + 6*mono(1)*mono(14) - 3*mono(2)*mono(14))) + g3eval(5)*(logeval(2)*(-2*mono(14) + 2* &
     & mono(1)*mono(14) - mono(2)*mono(14)) + logeval(1)*(2*mono(14) - 2*mono(1)*mono(14) + mono(2)*mono(14))) + &
     &  g3eval(4)*(-4*LL*mono(14) + 4*LL*mono(1)*mono(14) - 2*LL*mono(2)*mono(14) + logeval(1)*(-4*mono(14) + 4* &
     & mono(1)*mono(14) - 2*mono(2)*mono(14)) + logeval(2)*(4*mono(14) - 4*mono(1)*mono(14) + 2*mono(2)*mono(14)) + &
     &  logeval(6)*(4*mono(14) - 4*mono(1)*mono(14) + 2*mono(2)*mono(14))) + logeval(2)*(logeval(5)*logeval(6)*(2* &
     & mono(14) - 2*mono(1)*mono(14) + mono(2)*mono(14)) + logeval(6)**2*(-mono(14) + mono(1)*mono(14) - 1._dp/2._dp* &
     & mono(2)*mono(14))) + logeval(1)*(logeval(2)*(4*LL*mono(14) - 4*LL*mono(1)*mono(14) + 2*LL*mono(2)*mono(14) + &
     &  logeval(6)*(-4*mono(14) + 4*mono(1)*mono(14) - 2*mono(2)*mono(14)) + logeval(2)*(-2*mono(14) + 2*mono(1)* &
     & mono(14) - mono(2)*mono(14))) + logeval(1)*(-(LL*mono(14)) + LL*mono(1)*mono(14) - 1._dp*LL/2._dp*mono(2)* &
     & mono(14) + logeval(2)*(4*mono(14) - 4*mono(1)*mono(14) + 2*mono(2)*mono(14)))) + inv(4)*(g3eval(5)* &
     & (logeval(6)*(-12 + 18*mono(1) - 6*mono(2) - 15*mono(14) + 21*mono(15) - 15._dp/2._dp*mono(16) - 6*mono(28) + &
     &  15._dp/2._dp*mono(29) - 3*mono(30)) + logeval(5)*(-12 + 18*mono(1) - 6*mono(2) - 13*mono(14) + 19*mono(15) - &
     &  13._dp/2._dp*mono(16) - 4*mono(28) + 11._dp/2._dp*mono(29) - 2*mono(30))) + g4eval(19)*(-128 + 192*mono(1) - &
     &  64*mono(2) - 160*mono(14) + 224*mono(15) - 80*mono(16) - 64*mono(28) + 80*mono(29) - 32*mono(30)) + &
     &  g4eval(33)*(-96 + 144*mono(1) - 48*mono(2) - 120*mono(14) + 168*mono(15) - 60*mono(16) - 48*mono(28) + 60* &
     & mono(29) - 24*mono(30)) + g4eval(14)*(-80 + 120*mono(1) - 40*mono(2) - 96*mono(14) + 136*mono(15) - 48* &
     & mono(16) - 36*mono(28) + 46*mono(29) - 18*mono(30)) + g4eval(24)*(-48 + 72*mono(1) - 24*mono(2) - 60* &
     & mono(14) + 84*mono(15) - 30*mono(16) - 24*mono(28) + 30*mono(29) - 12*mono(30)) + g4eval(37)*(-48 + 72* &
     & mono(1) - 24*mono(2) - 60*mono(14) + 84*mono(15) - 30*mono(16) - 24*mono(28) + 30*mono(29) - 12*mono(30)) + &
     &  g4eval(39)*(-48 + 72*mono(1) - 24*mono(2) - 60*mono(14) + 84*mono(15) - 30*mono(16) - 24*mono(28) + 30* &
     & mono(29) - 12*mono(30)) + g4eval(47)*(-48 + 72*mono(1) - 24*mono(2) - 60*mono(14) + 84*mono(15) - 30* &
     & mono(16) - 24*mono(28) + 30*mono(29) - 12*mono(30)) + g2eval(5)*logeval(6)**2*(-48 + 72*mono(1) - 24*mono(2) - &
     &  60*mono(14) + 84*mono(15) - 30*mono(16) - 24*mono(28) + 30*mono(29) - 12*mono(30)) + g4eval(16)*(-40 + 60* &
     & mono(1) - 20*mono(2) - 52*mono(14) + 72*mono(15) - 26*mono(16) - 22*mono(28) + 27*mono(29) - 11*mono(30)) + &
     &  g4eval(41)*(-40 + 60*mono(1) - 20*mono(2) - 50*mono(14) + 70*mono(15) - 25*mono(16) - 20*mono(28) + 25* &
     & mono(29) - 10*mono(30)) + g3eval(18)*logeval(6)*(-36 + 54*mono(1) - 18*mono(2) - 45*mono(14) + 63*mono(15) - &
     &  45._dp/2._dp*mono(16) - 18*mono(28) + 45._dp/2._dp*mono(29) - 9*mono(30)) + g4eval(22)*(-16 + 24*mono(1) - 8* &
     & mono(2) - 24*mono(14) + 32*mono(15) - 12*mono(16) - 12*mono(28) + 14*mono(29) - 6*mono(30)) + g4eval(43)*(- &
     & 24 + 36*mono(1) - 12*mono(2) - 30*mono(14) + 42*mono(15) - 15*mono(16) - 12*mono(28) + 15*mono(29) - 6* &
     & mono(30)) + g4eval(35)*(-12 + 18*mono(1) - 6*mono(2) - 15*mono(14) + 21*mono(15) - 15._dp/2._dp*mono(16) - 6* &
     & mono(28) + 15._dp/2._dp*mono(29) - 3*mono(30)) + g3eval(14)*logeval(6)*(-12 + 18*mono(1) - 6*mono(2) - 15* &
     & mono(14) + 21*mono(15) - 15._dp/2._dp*mono(16) - 6*mono(28) + 15._dp/2._dp*mono(29) - 3*mono(30)) + &
     &  g4eval(45)*(-8 + 12*mono(1) - 4*mono(2) - 10*mono(14) + 14*mono(15) - 5*mono(16) - 4*mono(28) + 5*mono(29) - &
     &  2*mono(30)) + g3eval(17)*logeval(6)*(-8 + 12*mono(1) - 4*mono(2) - 10*mono(14) + 14*mono(15) - 5*mono(16) - &
     &  4*mono(28) + 5*mono(29) - 2*mono(30)) + g4eval(26)*(-12 + 18*mono(1) - 6*mono(2) - 13*mono(14) + 19* &
     & mono(15) - 13._dp/2._dp*mono(16) - 4*mono(28) + 11._dp/2._dp*mono(29) - 2*mono(30)) + g3eval(15)*logeval(6)*(- &
     & 4 + 6*mono(1) - 2*mono(2) - 5*mono(14) + 7*mono(15) - 5._dp/2._dp*mono(16) - 2*mono(28) + 5._dp/2._dp* &
     & mono(29) - mono(30)) + g4eval(23)*(8 - 12*mono(1) + 4*mono(2) + 12*mono(14) - 16*mono(15) + 6*mono(16) + 6* &
     & mono(28) - 7*mono(29) + 3*mono(30)) + g3eval(9)*logeval(6)*(8 - 12*mono(1) + 4*mono(2) + 12*mono(14) - 16* &
     & mono(15) + 6*mono(16) + 6*mono(28) - 7*mono(29) + 3*mono(30)) + g4eval(38)*(12 - 18*mono(1) + 6*mono(2) + 15* &
     & mono(14) - 21*mono(15) + 15._dp/2._dp*mono(16) + 6*mono(28) - 15._dp/2._dp*mono(29) + 3*mono(30)) + &
     &  g4eval(48)*(12 - 18*mono(1) + 6*mono(2) + 15*mono(14) - 21*mono(15) + 15._dp/2._dp*mono(16) + 6*mono(28) - &
     &  15._dp/2._dp*mono(29) + 3*mono(30)) + g4eval(44)*(16 - 24*mono(1) + 8*mono(2) + 20*mono(14) - 28*mono(15) + &
     &  10*mono(16) + 8*mono(28) - 10*mono(29) + 4*mono(30)) + g4eval(9)*(24 - 36*mono(1) + 12*mono(2) + 28* &
     & mono(14) - 40*mono(15) + 14*mono(16) + 10*mono(28) - 13*mono(29) + 5*mono(30)) + g4eval(13)*(24 - 36*mono(1) + &
     &  12*mono(2) + 28*mono(14) - 40*mono(15) + 14*mono(16) + 10*mono(28) - 13*mono(29) + 5*mono(30)) + g4eval(36)* &
     & (36 - 54*mono(1) + 18*mono(2) + 45*mono(14) - 63*mono(15) + 45._dp/2._dp*mono(16) + 18*mono(28) - &
     &  45._dp/2._dp*mono(29) + 9*mono(30)) + g4eval(46)*(36 - 54*mono(1) + 18*mono(2) + 45*mono(14) - 63*mono(15) + &
     &  45._dp/2._dp*mono(16) + 18*mono(28) - 45._dp/2._dp*mono(29) + 9*mono(30)) + g3eval(16)*logeval(6)*(40 - 60* &
     & mono(1) + 20*mono(2) + 50*mono(14) - 70*mono(15) + 25*mono(16) + 20*mono(28) - 25*mono(29) + 10*mono(30)) + &
     &  g4eval(20)*(48 - 72*mono(1) + 24*mono(2) + 58*mono(14) - 82*mono(15) + 29*mono(16) + 22*mono(28) - 28* &
     & mono(29) + 11*mono(30)) + g4eval(40)*(44 - 66*mono(1) + 22*mono(2) + 55*mono(14) - 77*mono(15) + 55._dp/2._dp* &
     & mono(16) + 22*mono(28) - 55._dp/2._dp*mono(29) + 11*mono(30)) + g4eval(25)*(64 - 96*mono(1) + 32*mono(2) + 80* &
     & mono(14) - 112*mono(15) + 40*mono(16) + 32*mono(28) - 40*mono(29) + 16*mono(30)) + g4eval(42)*(64 - 96* &
     & mono(1) + 32*mono(2) + 80*mono(14) - 112*mono(15) + 40*mono(16) + 32*mono(28) - 40*mono(29) + 16*mono(30)) + &
     &  g4eval(34)*(96 - 144*mono(1) + 48*mono(2) + 120*mono(14) - 168*mono(15) + 60*mono(16) + 48*mono(28) - 60* &
     & mono(29) + 24*mono(30)) + logeval(6)**3*(-4._dp/3._dp + 2*mono(1) - 2._dp/3._dp*mono(2) - 2*mono(14) + &
     &  8._dp/3._dp*mono(15) - mono(16) - mono(28) + 7._dp/6._dp*mono(29) - 1._dp/2._dp*mono(30)) + mastsqrt(5)*(-1 + &
     &  3._dp/2._dp*mono(1) - 1._dp/2._dp*mono(2) - 5._dp/4._dp*mono(14) + 7._dp/4._dp*mono(15) - 5._dp/8._dp* &
     & mono(16) - 1._dp/2._dp*mono(28) + 5._dp/8._dp*mono(29) - 1._dp/4._dp*mono(30)) + g3eval(6)*(logeval(6)*(-80 + &
     &  120*mono(1) - 40*mono(2) - 102*mono(14) + 142*mono(15) - 51*mono(16) - 42*mono(28) + 52*mono(29) - 21* &
     & mono(30)) + logeval(5)*(16 - 24*mono(1) + 8*mono(2) + 22*mono(14) - 30*mono(15) + 11*mono(16) + 10*mono(28) - &
     &  12*mono(29) + 5*mono(30))) + g3eval(20)*(logeval(6)*(-48 + 72*mono(1) - 24*mono(2) - 60*mono(14) + 84* &
     & mono(15) - 30*mono(16) - 24*mono(28) + 30*mono(29) - 12*mono(30)) + logeval(5)*(24 - 36*mono(1) + 12*mono(2) + &
     &  30*mono(14) - 42*mono(15) + 15*mono(16) + 12*mono(28) - 15*mono(29) + 6*mono(30))) + g3eval(10)*(logeval(5)* &
     & (-20 + 30*mono(1) - 10*mono(2) - 27*mono(14) + 37*mono(15) - 27._dp/2._dp*mono(16) - 12*mono(28) + &
     &  29._dp/2._dp*mono(29) - 6*mono(30)) + logeval(6)*(52 - 78*mono(1) + 26*mono(2) + 67*mono(14) - 93*mono(15) + &
     &  67._dp/2._dp*mono(16) + 28*mono(28) - 69._dp/2._dp*mono(29) + 14*mono(30))) + zeta2*(logeval(6)*(-28 + 42* &
     & mono(1) - 14*mono(2) - 37*mono(14) + 51*mono(15) - 37._dp/2._dp*mono(16) - 16*mono(28) + 39._dp/2._dp* &
     & mono(29) - 8*mono(30)) + logeval(5)*(-12 + 18*mono(1) - 6*mono(2) - 15*mono(14) + 21*mono(15) - 15._dp/2._dp* &
     & mono(16) - 6*mono(28) + 15._dp/2._dp*mono(29) - 3*mono(30)) + g2eval(4)*(-4 + 6*mono(1) - 2*mono(2) - 5* &
     & mono(14) + 7*mono(15) - 5._dp/2._dp*mono(16) - 2*mono(28) + 5._dp/2._dp*mono(29) - mono(30)) + logeval(1)* &
     & (48 - 72*mono(1) + 24*mono(2) + 62*mono(14) - 86*mono(15) + 31*mono(16) + 26*mono(28) - 32*mono(29) + 13* &
     & mono(30)) + g2eval(3)*(96 - 144*mono(1) + 48*mono(2) + 120*mono(14) - 168*mono(15) + 60*mono(16) + 48* &
     & mono(28) - 60*mono(29) + 24*mono(30))) + g3eval(19)*(logeval(5)*(-48 + 72*mono(1) - 24*mono(2) - 60*mono(14) + &
     &  84*mono(15) - 30*mono(16) - 24*mono(28) + 30*mono(29) - 12*mono(30)) + logeval(6)*(96 - 144*mono(1) + 48* &
     & mono(2) + 120*mono(14) - 168*mono(15) + 60*mono(16) + 48*mono(28) - 60*mono(29) + 24*mono(30))) + g2eval(3)* &
     & (logeval(6)**2*(24 - 36*mono(1) + 12*mono(2) + 30*mono(14) - 42*mono(15) + 15*mono(16) + 12*mono(28) - 15* &
     & mono(29) + 6*mono(30)) + logeval(5)*(logeval(6)*(-48 + 72*mono(1) - 24*mono(2) - 60*mono(14) + 84*mono(15) - &
     &  30*mono(16) - 24*mono(28) + 30*mono(29) - 12*mono(30)) + logeval(5)*(24 - 36*mono(1) + 12*mono(2) + 30* &
     & mono(14) - 42*mono(15) + 15*mono(16) + 12*mono(28) - 15*mono(29) + 6*mono(30)))) + g2eval(4)*(g3eval(5)*(-24 + &
     &  36*mono(1) - 12*mono(2) - 30*mono(14) + 42*mono(15) - 15*mono(16) - 12*mono(28) + 15*mono(29) - 6*mono(30)) + &
     &  logeval(6)**2*(-10 + 15*mono(1) - 5*mono(2) - 25._dp/2._dp*mono(14) + 35._dp/2._dp*mono(15) - 25._dp/4._dp* &
     & mono(16) - 5*mono(28) + 25._dp/4._dp*mono(29) - 5._dp/2._dp*mono(30)) + logeval(5)*(logeval(6)*(28 - 42* &
     & mono(1) + 14*mono(2) + 35*mono(14) - 49*mono(15) + 35._dp/2._dp*mono(16) + 14*mono(28) - 35._dp/2._dp* &
     & mono(29) + 7*mono(30)) + logeval(5)*(2 - 3*mono(1) + mono(2) + 5._dp/2._dp*mono(14) - 7._dp/2._dp*mono(15) + &
     &  5._dp/4._dp*mono(16) + mono(28) - 5._dp/4._dp*mono(29) + 1._dp/2._dp*mono(30)))) + logeval(5)*(g3eval(15)*(- &
     & 20 + 30*mono(1) - 10*mono(2) - 25*mono(14) + 35*mono(15) - 25._dp/2._dp*mono(16) - 10*mono(28) + 25._dp/2._dp* &
     & mono(29) - 5*mono(30)) + g3eval(9)*(-8 + 12*mono(1) - 4*mono(2) - 12*mono(14) + 16*mono(15) - 6*mono(16) - 6* &
     & mono(28) + 7*mono(29) - 3*mono(30)) + g3eval(16)*(-8 + 12*mono(1) - 4*mono(2) - 10*mono(14) + 14*mono(15) - 5* &
     & mono(16) - 4*mono(28) + 5*mono(29) - 2*mono(30)) + g3eval(17)*(8 - 12*mono(1) + 4*mono(2) + 10*mono(14) - 14* &
     & mono(15) + 5*mono(16) + 4*mono(28) - 5*mono(29) + 2*mono(30)) + g3eval(14)*(12 - 18*mono(1) + 6*mono(2) + 15* &
     & mono(14) - 21*mono(15) + 15._dp/2._dp*mono(16) + 6*mono(28) - 15._dp/2._dp*mono(29) + 3*mono(30)) + &
     &  g3eval(18)*(12 - 18*mono(1) + 6*mono(2) + 15*mono(14) - 21*mono(15) + 15._dp/2._dp*mono(16) + 6*mono(28) - &
     &  15._dp/2._dp*mono(29) + 3*mono(30)) + g2eval(5)*logeval(6)*(72 - 108*mono(1) + 36*mono(2) + 90*mono(14) - &
     &  126*mono(15) + 45*mono(16) + 36*mono(28) - 45*mono(29) + 18*mono(30)) + logeval(6)**2*(8 - 12*mono(1) + 4* &
     & mono(2) + 11*mono(14) - 15*mono(15) + 11._dp/2._dp*mono(16) + 5*mono(28) - 6*mono(29) + 5._dp/2._dp* &
     & mono(30)) + logeval(5)*(logeval(6)*(2 - 3*mono(1) + mono(2) + 3._dp/2._dp*mono(14) - 5._dp/2._dp*mono(15) + &
     &  3._dp/4._dp*mono(16) - 1._dp/4._dp*mono(29)) + g2eval(5)*(-24 + 36*mono(1) - 12*mono(2) - 30*mono(14) + 42* &
     & mono(15) - 15*mono(16) - 12*mono(28) + 15*mono(29) - 6*mono(30)) + logeval(5)*(-14._dp/3._dp + 7*mono(1) - &
     &  7._dp/3._dp*mono(2) - 35._dp/6._dp*mono(14) + 49._dp/6._dp*mono(15) - 35._dp/12._dp*mono(16) - 7._dp/3._dp* &
     & mono(28) + 35._dp/12._dp*mono(29) - 7._dp/6._dp*mono(30)))) + logeval(1)*(logeval(6)**2*(-14 + 21*mono(1) - 7* &
     & mono(2) - 33._dp/2._dp*mono(14) + 47._dp/2._dp*mono(15) - 33._dp/4._dp*mono(16) - 6*mono(28) + 31._dp/4._dp* &
     & mono(29) - 3*mono(30)) + g3eval(6)*(80 - 120*mono(1) + 40*mono(2) + 100*mono(14) - 140*mono(15) + 50* &
     & mono(16) + 40*mono(28) - 50*mono(29) + 20*mono(30)) + logeval(5)*(logeval(6)*(-4 + 6*mono(1) - 2*mono(2) - 7* &
     & mono(14) + 9*mono(15) - 7._dp/2._dp*mono(16) - 4*mono(28) + 9._dp/2._dp*mono(29) - 2*mono(30)) + logeval(5)* &
     & (2 - 3*mono(1) + mono(2) + 5._dp/2._dp*mono(14) - 7._dp/2._dp*mono(15) + 5._dp/4._dp*mono(16) + mono(28) - &
     &  5._dp/4._dp*mono(29) + 1._dp/2._dp*mono(30))) + logeval(1)*(logeval(6)*(20 - 30*mono(1) + 10*mono(2) + 26* &
     & mono(14) - 36*mono(15) + 13*mono(16) + 11*mono(28) - 27._dp/2._dp*mono(29) + 11._dp/2._dp*mono(30)) + &
     &  logeval(1)*(-22._dp/3._dp + 11*mono(1) - 11._dp/3._dp*mono(2) - 29._dp/3._dp*mono(14) + 40._dp/3._dp* &
     & mono(15) - 29._dp/6._dp*mono(16) - 25._dp/6._dp*mono(28) + 61._dp/12._dp*mono(29) - 25._dp/12._dp* &
     & mono(30)))) + g3eval(2)*inv(2)**2*(-14._dp/5._dp + 77._dp/5._dp*mono(1) - 27*mono(2) + 18*mono(3) - &
     &  22._dp/5._dp*mono(5) + 6._dp/5._dp*mono(6) - 16._dp/15._dp*mono(14) + 671._dp/30._dp*mono(15) - &
     &  181._dp/3._dp*mono(16) + 433._dp/6._dp*mono(17) - 127._dp/3._dp*mono(18) + 172._dp/15._dp*mono(19) - &
     &  16._dp/15._dp*mono(20) + 68._dp/5._dp*mono(28) - 503._dp/10._dp*mono(29) + 95*mono(30) - 197._dp/2._dp* &
     & mono(31) + 55*mono(32) - 76._dp/5._dp*mono(33) + 8._dp/5._dp*mono(34) - 2._dp/15._dp*mono(42) + &
     &  251._dp/15._dp*mono(43) - 149._dp/3._dp*mono(44) + 190._dp/3._dp*mono(45) - 128._dp/3._dp*mono(46) + &
     &  224._dp/15._dp*mono(47) - 32._dp/15._dp*mono(48)) + inv(4)*(inv(2)*logeval(1)*(48._dp/5._dp - 96._dp/5._dp* &
     & mono(1) + 56._dp/5._dp*mono(2) + 2._dp/5._dp*mono(3) - 6._dp/5._dp*mono(4) + 35._dp/3._dp*mono(14) - &
     &  114._dp/5._dp*mono(15) + 1039._dp/60._dp*mono(16) - 73._dp/20._dp*mono(17) - 2._dp/15._dp*mono(18) - &
     &  166._dp/15._dp*mono(28) + 458._dp/15._dp*mono(29) - 43._dp/2._dp*mono(30) + 101._dp/30._dp*mono(31) + &
     &  16._dp/15._dp*mono(32) - 11*mono(42) + 80._dp/3._dp*mono(43) - 1081._dp/60._dp*mono(44) + 25._dp/12._dp* &
     & mono(45) + 16._dp/15._dp*mono(46)) + inv(4)*(g3eval(5)*inv(2)**2*(-8*mono(1) + 20*mono(2) - 16*mono(3) + &
     &  22._dp/5._dp*mono(5) - 6._dp/5._dp*mono(6) - 6*mono(14) - 19*mono(15) + 77*mono(16) - 277._dp/3._dp* &
     & mono(17) + 121._dp/3._dp*mono(18) - 8._dp/3._dp*mono(19) - 4._dp/3._dp*mono(20) - 28*mono(28) + 32*mono(29) + &
     &  14*mono(30) - 164._dp/3._dp*mono(31) + 104._dp/3._dp*mono(32) - 16._dp/3._dp*mono(33) - 2._dp/3._dp* &
     & mono(34) - 38*mono(42) + 61*mono(43) - 45*mono(44) + 13*mono(45) + 3*mono(46) - 2*mono(47) - 76._dp/3._dp* &
     & mono(56) + 112._dp/3._dp*mono(57) - 68._dp/3._dp*mono(58) + 26._dp/3._dp*mono(59) - 2*mono(60) - &
     &  124._dp/15._dp*mono(69) + 202._dp/15._dp*mono(70) - 22._dp/3._dp*mono(71) + 4._dp/3._dp*mono(72)) + zeta2* &
     & inv(2)**2*(76._dp/5._dp - 258._dp/5._dp*mono(1) + 66*mono(2) - 34*mono(3) + 2*mono(4) + 22._dp/5._dp*mono(5) - &
     &  6._dp/5._dp*mono(6) + 200._dp/3._dp*mono(14) - 686._dp/3._dp*mono(15) + 1895._dp/6._dp*mono(16) - &
     &  611._dp/3._dp*mono(17) + 347._dp/6._dp*mono(18) - 8._dp/3._dp*mono(19) - 4._dp/3._dp*mono(20) + &
     &  280._dp/3._dp*mono(28) - 838._dp/3._dp*mono(29) + 2077._dp/6._dp*mono(30) - 577._dp/3._dp*mono(31) + &
     &  241._dp/6._dp*mono(32) + 2._dp/3._dp*mono(33) - 2._dp/3._dp*mono(34) + 52*mono(42) - 80*mono(43) + &
     &  11._dp/2._dp*mono(44) + 81*mono(45) - 133._dp/2._dp*mono(46) + 16*mono(47) + 100._dp/3._dp*mono(56) - &
     &  220._dp/3._dp*mono(57) + 619._dp/6._dp*mono(58) - 365._dp/3._dp*mono(59) + 197._dp/2._dp*mono(60) - 44* &
     & mono(61) + 8*mono(62) + 316._dp/15._dp*mono(69) - 1258._dp/15._dp*mono(70) + 502._dp/3._dp*mono(71) - &
     &  580._dp/3._dp*mono(72) + 128*mono(73) - 224._dp/5._dp*mono(74) + 32._dp/5._dp*mono(75)) + inv(2)**2* &
     & (g3eval(20)*(-28._dp/5._dp + 74._dp/5._dp*mono(1) - 14*mono(2) + 4*mono(3) - 82._dp/3._dp*mono(14) + &
     &  220._dp/3._dp*mono(15) - 236._dp/3._dp*mono(16) + 98._dp/3._dp*mono(17) - 4*mono(18) - 128._dp/3._dp* &
     & mono(28) + 287._dp/3._dp*mono(29) - 280._dp/3._dp*mono(30) + 97._dp/3._dp*mono(31) + 2*mono(32) - 2*mono(33) - &
     &  26*mono(42) + 14*mono(43) + 31*mono(44) - 50*mono(45) + 29*mono(46) - 6*mono(47) - 44._dp/3._dp*mono(56) + &
     &  23._dp/3._dp*mono(57) - 4._dp/3._dp*mono(58) + 65._dp/3._dp*mono(59) - 88._dp/3._dp*mono(60) + 44._dp/3._dp* &
     & mono(61) - 8._dp/3._dp*mono(62) - 128._dp/15._dp*mono(69) + 374._dp/15._dp*mono(70) - 143._dp/3._dp*mono(71) + &
     &  178._dp/3._dp*mono(72) - 125._dp/3._dp*mono(73) + 224._dp/15._dp*mono(74) - 32._dp/15._dp*mono(75)) + &
     &  g2eval(5)*logeval(6)*(-28._dp/5._dp + 74._dp/5._dp*mono(1) - 14*mono(2) + 4*mono(3) - 82._dp/3._dp*mono(14) + &
     &  220._dp/3._dp*mono(15) - 236._dp/3._dp*mono(16) + 98._dp/3._dp*mono(17) - 4*mono(18) - 128._dp/3._dp* &
     & mono(28) + 287._dp/3._dp*mono(29) - 280._dp/3._dp*mono(30) + 97._dp/3._dp*mono(31) + 2*mono(32) - 2*mono(33) - &
     &  26*mono(42) + 14*mono(43) + 31*mono(44) - 50*mono(45) + 29*mono(46) - 6*mono(47) - 44._dp/3._dp*mono(56) + &
     &  23._dp/3._dp*mono(57) - 4._dp/3._dp*mono(58) + 65._dp/3._dp*mono(59) - 88._dp/3._dp*mono(60) + 44._dp/3._dp* &
     & mono(61) - 8._dp/3._dp*mono(62) - 128._dp/15._dp*mono(69) + 374._dp/15._dp*mono(70) - 143._dp/3._dp*mono(71) + &
     &  178._dp/3._dp*mono(72) - 125._dp/3._dp*mono(73) + 224._dp/15._dp*mono(74) - 32._dp/15._dp*mono(75)) + &
     &  logeval(6)**2*(-7._dp/5._dp - 3._dp/10._dp*mono(1) + 13._dp/2._dp*mono(2) - 7*mono(3) + 11._dp/5._dp* &
     & mono(5) - 3._dp/5._dp*mono(6) - 31._dp/3._dp*mono(14) + 121._dp/12._dp*mono(15) + 107._dp/6._dp*mono(16) - &
     &  151._dp/4._dp*mono(17) + 115._dp/6._dp*mono(18) - 4._dp/3._dp*mono(19) - 2._dp/3._dp*mono(20) - 77._dp/3._dp* &
     & mono(28) + 491._dp/12._dp*mono(29) - 40._dp/3._dp*mono(30) - 99._dp/4._dp*mono(31) + 125._dp/6._dp*mono(32) - &
     &  11._dp/3._dp*mono(33) - 1._dp/3._dp*mono(34) - 25*mono(42) + 113._dp/4._dp*mono(43) + mono(44) - &
     &  95._dp/4._dp*mono(45) + 35._dp/2._dp*mono(46) - 4*mono(47) - 50._dp/3._dp*mono(56) + 275._dp/12._dp* &
     & mono(57) - 107._dp/6._dp*mono(58) + 75._dp/4._dp*mono(59) - 97._dp/6._dp*mono(60) + 22._dp/3._dp*mono(61) - &
     &  4._dp/3._dp*mono(62) - 22._dp/3._dp*mono(69) + 58._dp/3._dp*mono(70) - 181._dp/6._dp*mono(71) + 65._dp/2._dp* &
     & mono(72) - 64._dp/3._dp*mono(73) + 112._dp/15._dp*mono(74) - 16._dp/15._dp*mono(75)) + g3eval(19)* &
     & (56._dp/5._dp - 148._dp/5._dp*mono(1) + 28*mono(2) - 8*mono(3) + 164._dp/3._dp*mono(14) - 440._dp/3._dp* &
     & mono(15) + 472._dp/3._dp*mono(16) - 196._dp/3._dp*mono(17) + 8*mono(18) + 256._dp/3._dp*mono(28) - &
     &  574._dp/3._dp*mono(29) + 560._dp/3._dp*mono(30) - 194._dp/3._dp*mono(31) - 4*mono(32) + 4*mono(33) + 52* &
     & mono(42) - 28*mono(43) - 62*mono(44) + 100*mono(45) - 58*mono(46) + 12*mono(47) + 88._dp/3._dp*mono(56) - &
     &  46._dp/3._dp*mono(57) + 8._dp/3._dp*mono(58) - 130._dp/3._dp*mono(59) + 176._dp/3._dp*mono(60) - &
     &  88._dp/3._dp*mono(61) + 16._dp/3._dp*mono(62) + 256._dp/15._dp*mono(69) - 748._dp/15._dp*mono(70) + &
     &  286._dp/3._dp*mono(71) - 356._dp/3._dp*mono(72) + 250._dp/3._dp*mono(73) - 448._dp/15._dp*mono(74) + &
     &  64._dp/15._dp*mono(75)) + g3eval(10)*(42._dp/5._dp - 111._dp/5._dp*mono(1) + 21*mono(2) - 6*mono(3) + 40* &
     & mono(14) - 211._dp/2._dp*mono(15) + 111*mono(16) - 89._dp/2._dp*mono(17) + 5*mono(18) + 62*mono(28) - &
     &  263._dp/2._dp*mono(29) + 117*mono(30) - 59._dp/2._dp*mono(31) - 10*mono(32) + 4*mono(33) + 38*mono(42) - &
     &  15._dp/2._dp*mono(43) - 81*mono(44) + 221._dp/2._dp*mono(45) - 60*mono(46) + 12*mono(47) + 80._dp/3._dp* &
     & mono(56) - 157._dp/6._dp*mono(57) + 70._dp/3._dp*mono(58) - 109._dp/2._dp*mono(59) + 182._dp/3._dp*mono(60) - &
     &  88._dp/3._dp*mono(61) + 16._dp/3._dp*mono(62) + 254._dp/15._dp*mono(69) - 827._dp/15._dp*mono(70) + &
     &  314._dp/3._dp*mono(71) - 124*mono(72) + 253._dp/3._dp*mono(73) - 448._dp/15._dp*mono(74) + 64._dp/15._dp* &
     & mono(75)) + logeval(5)*(logeval(5)*(-7._dp/5._dp + 37._dp/10._dp*mono(1) - 7._dp/2._dp*mono(2) + mono(3) - &
     &  22._dp/3._dp*mono(14) + 235._dp/12._dp*mono(15) - 62._dp/3._dp*mono(16) + 101._dp/12._dp*mono(17) - &
     &  mono(18) - 35._dp/3._dp*mono(28) + 299._dp/12._dp*mono(29) - 61._dp/3._dp*mono(30) + 31._dp/12._dp*mono(31) + &
     &  7._dp/2._dp*mono(32) - mono(33) - 6*mono(42) - 9._dp/4._dp*mono(43) + 47._dp/2._dp*mono(44) - 121._dp/4._dp* &
     & mono(45) + 16*mono(46) - 3*mono(47) - 4*mono(56) + 17._dp/4._dp*mono(57) - 13._dp/2._dp*mono(58) + &
     &  173._dp/12._dp*mono(59) - 91._dp/6._dp*mono(60) + 22._dp/3._dp*mono(61) - 4._dp/3._dp*mono(62) - &
     &  16._dp/5._dp*mono(69) + 63._dp/5._dp*mono(70) - 53._dp/2._dp*mono(71) + 191._dp/6._dp*mono(72) - &
     &  64._dp/3._dp*mono(73) + 112._dp/15._dp*mono(74) - 16._dp/15._dp*mono(75)) + g2eval(5)*(28._dp/5._dp - &
     &  74._dp/5._dp*mono(1) + 14*mono(2) - 4*mono(3) + 82._dp/3._dp*mono(14) - 220._dp/3._dp*mono(15) + &
     &  236._dp/3._dp*mono(16) - 98._dp/3._dp*mono(17) + 4*mono(18) + 128._dp/3._dp*mono(28) - 287._dp/3._dp* &
     & mono(29) + 280._dp/3._dp*mono(30) - 97._dp/3._dp*mono(31) - 2*mono(32) + 2*mono(33) + 26*mono(42) - 14* &
     & mono(43) - 31*mono(44) + 50*mono(45) - 29*mono(46) + 6*mono(47) + 44._dp/3._dp*mono(56) - 23._dp/3._dp* &
     & mono(57) + 4._dp/3._dp*mono(58) - 65._dp/3._dp*mono(59) + 88._dp/3._dp*mono(60) - 44._dp/3._dp*mono(61) + &
     &  8._dp/3._dp*mono(62) + 128._dp/15._dp*mono(69) - 374._dp/15._dp*mono(70) + 143._dp/3._dp*mono(71) - &
     &  178._dp/3._dp*mono(72) + 125._dp/3._dp*mono(73) - 224._dp/15._dp*mono(74) + 32._dp/15._dp*mono(75)) + &
     &  logeval(6)*(14._dp/5._dp + 3._dp/5._dp*mono(1) - 13*mono(2) + 14*mono(3) - 22._dp/5._dp*mono(5) + &
     &  6._dp/5._dp*mono(6) + 62._dp/3._dp*mono(14) - 121._dp/6._dp*mono(15) - 107._dp/3._dp*mono(16) + &
     &  151._dp/2._dp*mono(17) - 115._dp/3._dp*mono(18) + 8._dp/3._dp*mono(19) + 4._dp/3._dp*mono(20) + &
     &  154._dp/3._dp*mono(28) - 491._dp/6._dp*mono(29) + 80._dp/3._dp*mono(30) + 99._dp/2._dp*mono(31) - &
     &  125._dp/3._dp*mono(32) + 22._dp/3._dp*mono(33) + 2._dp/3._dp*mono(34) + 50*mono(42) - 113._dp/2._dp* &
     & mono(43) - 2*mono(44) + 95._dp/2._dp*mono(45) - 35*mono(46) + 8*mono(47) + 100._dp/3._dp*mono(56) - &
     &  275._dp/6._dp*mono(57) + 107._dp/3._dp*mono(58) - 75._dp/2._dp*mono(59) + 97._dp/3._dp*mono(60) - &
     &  44._dp/3._dp*mono(61) + 8._dp/3._dp*mono(62) + 44._dp/3._dp*mono(69) - 116._dp/3._dp*mono(70) + &
     &  181._dp/3._dp*mono(71) - 65*mono(72) + 128._dp/3._dp*mono(73) - 224._dp/15._dp*mono(74) + 32._dp/15._dp* &
     & mono(75))) + logeval(1)*(logeval(1)*(-9 + 59._dp/2._dp*mono(1) - 73._dp/2._dp*mono(2) + 18*mono(3) - mono(4) - &
     &  11._dp/5._dp*mono(5) + 3._dp/5._dp*mono(6) - 125._dp/3._dp*mono(14) + 1643._dp/12._dp*mono(15) - &
     &  1091._dp/6._dp*mono(16) + 447._dp/4._dp*mono(17) - 181._dp/6._dp*mono(18) + 4._dp/3._dp*mono(19) + &
     &  2._dp/3._dp*mono(20) - 190._dp/3._dp*mono(28) + 2191._dp/12._dp*mono(29) - 659._dp/3._dp*mono(30) + &
     &  473._dp/4._dp*mono(31) - 143._dp/6._dp*mono(32) - 1._dp/3._dp*mono(33) + 1._dp/3._dp*mono(34) - 42*mono(42) + &
     &  305._dp/4._dp*mono(43) - 40*mono(44) - 87._dp/4._dp*mono(45) + 59._dp/2._dp*mono(46) - 8*mono(47) - 25* &
     & mono(56) + 209._dp/4._dp*mono(57) - 129._dp/2._dp*mono(58) + 267._dp/4._dp*mono(59) - 101._dp/2._dp*mono(60) + &
     &  22*mono(61) - 4*mono(62) - 63._dp/5._dp*mono(69) + 453._dp/10._dp*mono(70) - 171._dp/2._dp*mono(71) + 97* &
     & mono(72) - 64*mono(73) + 112._dp/5._dp*mono(74) - 16._dp/5._dp*mono(75)) + logeval(5)*(-42._dp/5._dp + &
     &  111._dp/5._dp*mono(1) - 21*mono(2) + 6*mono(3) - 44*mono(14) + 235._dp/2._dp*mono(15) - 124*mono(16) + &
     &  101._dp/2._dp*mono(17) - 6*mono(18) - 74*mono(28) + 335._dp/2._dp*mono(29) - 156*mono(30) + 95._dp/2._dp* &
     & mono(31) + 7*mono(32) - 4*mono(33) - 50*mono(42) + 87._dp/2._dp*mono(43) + 42*mono(44) - 185._dp/2._dp* &
     & mono(45) + 57*mono(46) - 12*mono(47) - 92._dp/3._dp*mono(56) + 229._dp/6._dp*mono(57) - 109._dp/3._dp* &
     & mono(58) + 121._dp/2._dp*mono(59) - 185._dp/3._dp*mono(60) + 88._dp/3._dp*mono(61) - 16._dp/3._dp*mono(62) - &
     &  254._dp/15._dp*mono(69) + 827._dp/15._dp*mono(70) - 314._dp/3._dp*mono(71) + 124*mono(72) - 253._dp/3._dp* &
     & mono(73) + 448._dp/15._dp*mono(74) - 64._dp/15._dp*mono(75)) + logeval(6)*(42._dp/5._dp - 111._dp/5._dp* &
     & mono(1) + 21*mono(2) - 6*mono(3) + 48*mono(14) - 259._dp/2._dp*mono(15) + 137*mono(16) - 113._dp/2._dp* &
     & mono(17) + 7*mono(18) + 86*mono(28) - 407._dp/2._dp*mono(29) + 195*mono(30) - 131._dp/2._dp*mono(31) - 4* &
     & mono(32) + 4*mono(33) + 62*mono(42) - 159._dp/2._dp*mono(43) - 3*mono(44) + 149._dp/2._dp*mono(45) - 54* &
     & mono(46) + 12*mono(47) + 104._dp/3._dp*mono(56) - 301._dp/6._dp*mono(57) + 148._dp/3._dp*mono(58) - &
     &  133._dp/2._dp*mono(59) + 188._dp/3._dp*mono(60) - 88._dp/3._dp*mono(61) + 16._dp/3._dp*mono(62) + &
     &  254._dp/15._dp*mono(69) - 827._dp/15._dp*mono(70) + 314._dp/3._dp*mono(71) - 124*mono(72) + 253._dp/3._dp* &
     & mono(73) - 448._dp/15._dp*mono(74) + 64._dp/15._dp*mono(75)))))) + inv(2)**2*(g3eval(4)*(-54._dp/5._dp + &
     &  217._dp/5._dp*mono(1) - 63*mono(2) + 38*mono(3) - 4*mono(4) - 22._dp/5._dp*mono(5) + 6._dp/5._dp*mono(6) - &
     &  136._dp/15._dp*mono(14) + 1631._dp/30._dp*mono(15) - 322._dp/3._dp*mono(16) + 613._dp/6._dp*mono(17) - &
     &  148._dp/3._dp*mono(18) + 172._dp/15._dp*mono(19) - 16._dp/15._dp*mono(20) + 28._dp/5._dp*mono(28) - &
     &  223._dp/10._dp*mono(29) + 58*mono(30) - 153._dp/2._dp*mono(31) + 50*mono(32) - 76._dp/5._dp*mono(33) + &
     &  8._dp/5._dp*mono(34) - 122._dp/15._dp*mono(42) + 611._dp/15._dp*mono(43) - 227._dp/3._dp*mono(44) + &
     &  226._dp/3._dp*mono(45) - 134._dp/3._dp*mono(46) + 224._dp/15._dp*mono(47) - 32._dp/15._dp*mono(48)) + &
     &  g3eval(21)*(-14._dp/5._dp + 77._dp/5._dp*mono(1) - 27*mono(2) + 18*mono(3) - 22._dp/5._dp*mono(5) + &
     &  6._dp/5._dp*mono(6) - 16._dp/15._dp*mono(14) + 671._dp/30._dp*mono(15) - 181._dp/3._dp*mono(16) + &
     &  433._dp/6._dp*mono(17) - 127._dp/3._dp*mono(18) + 172._dp/15._dp*mono(19) - 16._dp/15._dp*mono(20) + &
     &  68._dp/5._dp*mono(28) - 503._dp/10._dp*mono(29) + 95*mono(30) - 197._dp/2._dp*mono(31) + 55*mono(32) - &
     &  76._dp/5._dp*mono(33) + 8._dp/5._dp*mono(34) - 2._dp/15._dp*mono(42) + 251._dp/15._dp*mono(43) - &
     &  149._dp/3._dp*mono(44) + 190._dp/3._dp*mono(45) - 128._dp/3._dp*mono(46) + 224._dp/15._dp*mono(47) - &
     &  32._dp/15._dp*mono(48)) + g2eval(6)*logeval(6)*(-14._dp/5._dp + 77._dp/5._dp*mono(1) - 27*mono(2) + 18* &
     & mono(3) - 22._dp/5._dp*mono(5) + 6._dp/5._dp*mono(6) - 16._dp/15._dp*mono(14) + 671._dp/30._dp*mono(15) - &
     &  181._dp/3._dp*mono(16) + 433._dp/6._dp*mono(17) - 127._dp/3._dp*mono(18) + 172._dp/15._dp*mono(19) - &
     &  16._dp/15._dp*mono(20) + 68._dp/5._dp*mono(28) - 503._dp/10._dp*mono(29) + 95*mono(30) - 197._dp/2._dp* &
     & mono(31) + 55*mono(32) - 76._dp/5._dp*mono(33) + 8._dp/5._dp*mono(34) - 2._dp/15._dp*mono(42) + &
     &  251._dp/15._dp*mono(43) - 149._dp/3._dp*mono(44) + 190._dp/3._dp*mono(45) - 128._dp/3._dp*mono(46) + &
     &  224._dp/15._dp*mono(47) - 32._dp/15._dp*mono(48)) + g3eval(3)*(14._dp/5._dp - 77._dp/5._dp*mono(1) + 27* &
     & mono(2) - 18*mono(3) + 22._dp/5._dp*mono(5) - 6._dp/5._dp*mono(6) + 16._dp/15._dp*mono(14) - 671._dp/30._dp* &
     & mono(15) + 181._dp/3._dp*mono(16) - 433._dp/6._dp*mono(17) + 127._dp/3._dp*mono(18) - 172._dp/15._dp* &
     & mono(19) + 16._dp/15._dp*mono(20) - 68._dp/5._dp*mono(28) + 503._dp/10._dp*mono(29) - 95*mono(30) + &
     &  197._dp/2._dp*mono(31) - 55*mono(32) + 76._dp/5._dp*mono(33) - 8._dp/5._dp*mono(34) + 2._dp/15._dp*mono(42) - &
     &  251._dp/15._dp*mono(43) + 149._dp/3._dp*mono(44) - 190._dp/3._dp*mono(45) + 128._dp/3._dp*mono(46) - &
     &  224._dp/15._dp*mono(47) + 32._dp/15._dp*mono(48)) + g2eval(6)*logeval(5)*(14._dp/5._dp - 77._dp/5._dp* &
     & mono(1) + 27*mono(2) - 18*mono(3) + 22._dp/5._dp*mono(5) - 6._dp/5._dp*mono(6) + 16._dp/15._dp*mono(14) - &
     &  671._dp/30._dp*mono(15) + 181._dp/3._dp*mono(16) - 433._dp/6._dp*mono(17) + 127._dp/3._dp*mono(18) - &
     &  172._dp/15._dp*mono(19) + 16._dp/15._dp*mono(20) - 68._dp/5._dp*mono(28) + 503._dp/10._dp*mono(29) - 95* &
     & mono(30) + 197._dp/2._dp*mono(31) - 55*mono(32) + 76._dp/5._dp*mono(33) - 8._dp/5._dp*mono(34) + 2._dp/15._dp* &
     & mono(42) - 251._dp/15._dp*mono(43) + 149._dp/3._dp*mono(44) - 190._dp/3._dp*mono(45) + 128._dp/3._dp* &
     & mono(46) - 224._dp/15._dp*mono(47) + 32._dp/15._dp*mono(48)) + logeval(1)*logeval(2)*(54._dp/5._dp - &
     &  217._dp/5._dp*mono(1) + 63*mono(2) - 38*mono(3) + 4*mono(4) + 22._dp/5._dp*mono(5) - 6._dp/5._dp*mono(6) + &
     &  136._dp/15._dp*mono(14) - 1631._dp/30._dp*mono(15) + 322._dp/3._dp*mono(16) - 613._dp/6._dp*mono(17) + &
     &  148._dp/3._dp*mono(18) - 172._dp/15._dp*mono(19) + 16._dp/15._dp*mono(20) - 28._dp/5._dp*mono(28) + &
     &  223._dp/10._dp*mono(29) - 58*mono(30) + 153._dp/2._dp*mono(31) - 50*mono(32) + 76._dp/5._dp*mono(33) - &
     &  8._dp/5._dp*mono(34) + 122._dp/15._dp*mono(42) - 611._dp/15._dp*mono(43) + 227._dp/3._dp*mono(44) - &
     &  226._dp/3._dp*mono(45) + 134._dp/3._dp*mono(46) - 224._dp/15._dp*mono(47) + 32._dp/15._dp*mono(48)) - &
     &  7._dp/10._dp*mastsqrt(1)*sqrteval(1) + 37._dp/20._dp*mastsqrt(1)*mono(1)*sqrteval(1) - 7._dp/4._dp* &
     & mastsqrt(1)*mono(2)*sqrteval(1) + 1._dp/2._dp*mastsqrt(1)*mono(3)*sqrteval(1) - 22._dp/15._dp*mastsqrt(1)* &
     & mono(14)*sqrteval(1) + 419._dp/120._dp*mastsqrt(1)*mono(15)*sqrteval(1) - 10._dp/3._dp*mastsqrt(1)*mono(16)* &
     & sqrteval(1) + 121._dp/120._dp*mastsqrt(1)*mono(17)*sqrteval(1) - 2._dp/15._dp*mastsqrt(1)*mono(28)* &
     & sqrteval(1) - 197._dp/120._dp*mastsqrt(1)*mono(29)*sqrteval(1) + 101._dp/30._dp*mastsqrt(1)*mono(30)* &
     & sqrteval(1) - 323._dp/120._dp*mastsqrt(1)*mono(31)*sqrteval(1) + 13._dp/15._dp*mastsqrt(1)*mono(32)* &
     & sqrteval(1) - 1._dp/15._dp*mastsqrt(1)*mono(33)*sqrteval(1) - 7._dp/10._dp*mastsqrt(1)*mono(42)*sqrteval(1) + &
     &  41._dp/20._dp*mastsqrt(1)*mono(43)*sqrteval(1) - 203._dp/60._dp*mastsqrt(1)*mono(44)*sqrteval(1) + &
     &  47._dp/15._dp*mastsqrt(1)*mono(45)*sqrteval(1) - 22._dp/15._dp*mastsqrt(1)*mono(46)*sqrteval(1) + &
     &  4._dp/15._dp*mastsqrt(1)*mono(47)*sqrteval(1)))))

    c3_S_nnlo_Cb_ns(3,:) = Cf_col**2*(g3eval(6)*inv(4)*(-8 + 4*mono(1) + inv(1)*logeval(2)*(-16 + 16*mono(1) - 8*mono(2)) + inv(1)*inv(4)* &
     & (logeval(1)*(-40 - 80*mono(14) + mono(1)*(40 + 80*mono(14) - 20*mono(15)) + 20*mono(15)) + logeval(5)*(-4 + 4* &
     & mono(1) + 2*mono(2) - 12*mono(14) + 16*mono(15) - 2*mono(16)) + logeval(6)*(36 - 36*mono(1) - 2*mono(2) + 76* &
     & mono(14) - 96*mono(15) + 18*mono(16)))) + inv(4)*((-15._dp/2._dp + 2*g3eval(12) - 8*logeval(3))*mono(1) - 2* &
     & logeval(3)*logeval(5)*mono(1) + 2*logeval(3)*logeval(6)*mono(1) + zeta2*inv(1)*logeval(2)*(-12 + 12*mono(1) - &
     &  6*mono(2)) + inv(1)*(g4eval(8)*(-8 + 8*mono(1) - 4*mono(2)) + g4eval(3)*(-4 + 4*mono(1) - 2*mono(2)) + &
     &  g4eval(1)*(8 - 8*mono(1) + 4*mono(2)) + g4eval(2)*(8 - 8*mono(1) + 4*mono(2)) + g4eval(10)*(16 - 16*mono(1) + &
     &  8*mono(2)) + g4eval(17)*(16 - 16*mono(1) + 8*mono(2)) + g3eval(5)*(logeval(2)*(-4 + 4*mono(1) - 2*mono(2)) + &
     &  logeval(1)*(4 - 4*mono(1) + 2*mono(2))) + g3eval(1)*(logeval(6)*(-4 + 4*mono(1) - 2*mono(2)) + logeval(5)* &
     & (4 - 4*mono(1) + 2*mono(2))) + logeval(2)*(logeval(6)**2*(-2 + 2*mono(1) - mono(2)) + logeval(5)*logeval(6)* &
     & (4 - 4*mono(1) + 2*mono(2))) + logeval(1)*(logeval(2)*(logeval(6)*(-8 + 8*mono(1) - 4*mono(2)) + logeval(2)*(- &
     & 4 + 4*mono(1) - 2*mono(2))) + logeval(1)*logeval(2)*(8 - 8*mono(1) + 4*mono(2))) + g3eval(4)*(logeval(1)*(-8 + &
     &  8*mono(1) - 4*mono(2)) + logeval(2)*(8 - 8*mono(1) + 4*mono(2)) + logeval(6)*(8 - 8*mono(1) + 4*mono(2)))) + &
     &  LL*(logeval(1)*(4 - 2*mono(1)) + 4*mono(1) + zeta2*inv(1)*(4 - 4*mono(1) + 2*mono(2)) + inv(1)*(g3eval(4)*(- &
     & 8 + 8*mono(1) - 4*mono(2)) + logeval(1)*(logeval(1)*(-2 + 2*mono(1) - mono(2)) + logeval(2)*(8 - 8*mono(1) + &
     &  4*mono(2))))) + inv(4)*(logeval(5)*(8*mono(1)*mono(14) + mono(14)*(-6 + 2*mono(14))) + zeta2*inv(1)* &
     & (g2eval(3)*(-48 - 96*mono(14) + mono(1)*(48 + 96*mono(14) - 24*mono(15)) + 24*mono(15)) + g2eval(4)*(2 + 4* &
     & mono(14) - mono(15) + mono(1)*(-2 - 4*mono(14) + mono(15))) + logeval(5)*(6 + 12*mono(14) - 3*mono(15) + &
     &  mono(1)*(-6 - 12*mono(14) + 3*mono(15))) + logeval(1)*(-20 + 20*mono(1) + 2*mono(2) - 44*mono(14) + 56* &
     & mono(15) - 10*mono(16)) + logeval(6)*(10 - 10*mono(1) - 2*mono(2) + 24*mono(14) - 31*mono(15) + 5*mono(16))) + &
     &  logeval(6)*(-4*mono(1) + 6*mono(14) - 12*mono(15) - 2*mono(28)) + g2eval(4)*(4*mono(1) + 6*mono(14) - 4* &
     & mono(15) - 2*mono(28)) + inv(4)*(g3eval(18)*inv(2)*(2*mono(1) - 2*mono(2) - 2*mono(3) + 8*mono(15) - 14* &
     & mono(16) + 4*mono(28) - 4*mono(29) - 6*mono(30) + 2*mono(42) - 4*mono(43)) + g2eval(4)*inv(2)*(logeval(6)*(2* &
     & mono(1) - 2*mono(2) - 2*mono(3) + 8*mono(15) - 14*mono(16) + 4*mono(28) - 4*mono(29) - 6*mono(30) + 2* &
     & mono(42) - 4*mono(43)) + logeval(5)*(-2*mono(1) + 2*mono(2) + 2*mono(3) - 8*mono(15) + 14*mono(16) - 4* &
     & mono(28) + 4*mono(29) + 6*mono(30) - 2*mono(42) + 4*mono(43))) + zeta2*inv(1)*inv(2)*(-10 + 24*mono(1) - 25* &
     & mono(2) + 11*mono(3) - 2*mono(4) - 6*mono(14) + 4*mono(15) - 6*mono(16) + 2*mono(17) + 2*mono(28) - 2* &
     & mono(29) - 25*mono(30) + 25*mono(31) - 6*mono(32) - 10*mono(42) + 46*mono(43) - 80*mono(44) + 54*mono(45) - &
     &  12*mono(46)) + inv(1)*(g3eval(5)*inv(2)*(-4 + 6*mono(1) - 2*mono(2) + 4*mono(3) - 2*mono(4) - 14*mono(15) + &
     &  34*mono(16) - 14*mono(17) - 2*mono(28) + 2*mono(29) + 14*mono(30) - 8*mono(31) - 2*mono(42) + 8*mono(43) - 4* &
     & mono(44)) + inv(2)*(g3eval(10)*(11 - 22*mono(1) + 10*mono(2) - 2*mono(3) + 27*mono(14) - 56*mono(15) + 22* &
     & mono(16) - 2*mono(17) + 17*mono(28) - 30*mono(29) - 10*mono(30) + 18*mono(31) - 4*mono(32) - 7*mono(42) + 32* &
     & mono(43) - 58*mono(44) + 38*mono(45) - 8*mono(46)) + g3eval(19)*(12 - 20*mono(1) + 4*mono(2) + 36*mono(14) - &
     &  68*mono(15) + 20*mono(16) + 24*mono(28) - 40*mono(29) - 12*mono(30) + 20*mono(31) - 4*mono(32) - 8*mono(42) + &
     &  36*mono(43) - 64*mono(44) + 40*mono(45) - 8*mono(46)) + logeval(6)**2*(-5._dp/2._dp + 4*mono(1) - mono(2) + &
     &  2*mono(3) - mono(4) - 9._dp/2._dp*mono(14) + 3*mono(15) + 12*mono(16) - 6*mono(17) - 13._dp/2._dp*mono(28) + &
     &  11*mono(29) + 6*mono(30) - 7*mono(31) + mono(32) - 1._dp/2._dp*mono(42) - 2*mono(43) + 11*mono(44) - 9* &
     & mono(45) + 2*mono(46)) + g3eval(20)*(-6 + 10*mono(1) - 2*mono(2) - 18*mono(14) + 34*mono(15) - 10*mono(16) - &
     &  12*mono(28) + 20*mono(29) + 6*mono(30) - 10*mono(31) + 2*mono(32) + 4*mono(42) - 18*mono(43) + 32*mono(44) - &
     &  20*mono(45) + 4*mono(46)) + g2eval(5)*logeval(6)*(-6 + 10*mono(1) - 2*mono(2) - 18*mono(14) + 34*mono(15) - &
     &  10*mono(16) - 12*mono(28) + 20*mono(29) + 6*mono(30) - 10*mono(31) + 2*mono(32) + 4*mono(42) - 18*mono(43) + &
     &  32*mono(44) - 20*mono(45) + 4*mono(46)) + logeval(5)*(logeval(6)*(5 - 8*mono(1) + 2*mono(2) - 4*mono(3) + 2* &
     & mono(4) + 9*mono(14) - 6*mono(15) - 24*mono(16) + 12*mono(17) + 13*mono(28) - 22*mono(29) - 12*mono(30) + 14* &
     & mono(31) - 2*mono(32) + mono(42) + 4*mono(43) - 22*mono(44) + 18*mono(45) - 4*mono(46)) + g2eval(5)*(6 - 10* &
     & mono(1) + 2*mono(2) + 18*mono(14) - 34*mono(15) + 10*mono(16) + 12*mono(28) - 20*mono(29) - 6*mono(30) + 10* &
     & mono(31) - 2*mono(32) - 4*mono(42) + 18*mono(43) - 32*mono(44) + 20*mono(45) - 4*mono(46)) + logeval(5)*(- &
     & 1._dp/2._dp + mono(1) - 9._dp/2._dp*mono(14) + 10*mono(15) - 5*mono(16) + mono(17) - 11._dp/2._dp*mono(28) + &
     &  10*mono(29) - mono(30) - 3*mono(31) + mono(32) + 1._dp/2._dp*mono(42) - 6*mono(43) + 13*mono(44) - 9* &
     & mono(45) + 2*mono(46))) + logeval(1)*(logeval(6)*(-5 + 10*mono(1) - 10*mono(2) + 2*mono(3) - 5*mono(14) + 8* &
     & mono(15) - 18*mono(16) + 6*mono(17) + mono(28) + 2*mono(29) - 30*mono(30) + 22*mono(31) - 4*mono(32) - 7* &
     & mono(42) + 32*mono(43) - 58*mono(44) + 38*mono(45) - 8*mono(46)) + logeval(1)*(13._dp/2._dp - 15*mono(1) + 15* &
     & mono(2) - 6*mono(3) + mono(4) + 9._dp/2._dp*mono(14) - 4*mono(15) + 6*mono(16) - 2*mono(17) - 3._dp/2._dp* &
     & mono(28) + 4*mono(29) + 12*mono(30) - 13*mono(31) + 3*mono(32) + 9._dp/2._dp*mono(42) - 21*mono(43) + 39* &
     & mono(44) - 27*mono(45) + 6*mono(46)) + logeval(5)*(-3 + 6*mono(1) - 11*mono(14) + 24*mono(15) - 2*mono(16) - &
     &  2*mono(17) - 9*mono(28) + 14*mono(29) + 20*mono(30) - 20*mono(31) + 4*mono(32) + 7*mono(42) - 32*mono(43) + &
     &  58*mono(44) - 38*mono(45) + 8*mono(46)))))) + inv(1)*((-4*g4eval(22) + 2*g4eval(23))*mono(2) + g4eval(22)*(8* &
     & mono(14) - 12*mono(15)) + g4eval(38)*(-6 - 12*mono(14) + mono(1)*(6 + 12*mono(14) - 3*mono(15)) + 3* &
     & mono(15)) + g4eval(48)*(-6 - 12*mono(14) + mono(1)*(6 + 12*mono(14) - 3*mono(15)) + 3*mono(15)) + g4eval(44)* &
     & (-8 - 16*mono(14) + mono(1)*(8 + 16*mono(14) - 4*mono(15)) + 4*mono(15)) + g4eval(23)*(-4*mono(14) + 6* &
     & mono(15)) + g4eval(36)*(-18 - 36*mono(14) + mono(1)*(18 + 36*mono(14) - 9*mono(15)) + 9*mono(15)) + &
     &  g4eval(46)*(-18 - 36*mono(14) + mono(1)*(18 + 36*mono(14) - 9*mono(15)) + 9*mono(15)) + g3eval(16)* &
     & logeval(6)*(-20 - 40*mono(14) + mono(1)*(20 + 40*mono(14) - 10*mono(15)) + 10*mono(15)) + g4eval(40)*(-22 - &
     &  44*mono(14) + mono(1)*(22 + 44*mono(14) - 11*mono(15)) + 11*mono(15)) + g4eval(25)*(-32 - 64*mono(14) + &
     &  mono(1)*(32 + 64*mono(14) - 16*mono(15)) + 16*mono(15)) + g4eval(42)*(-32 - 64*mono(14) + mono(1)*(32 + 64* &
     & mono(14) - 16*mono(15)) + 16*mono(15)) + g4eval(34)*(-48 - 96*mono(14) + mono(1)*(48 + 96*mono(14) - 24* &
     & mono(15)) + 24*mono(15)) + g3eval(15)*logeval(6)*(2 + 4*mono(14) - mono(15) + mono(1)*(-2 - 4*mono(14) + &
     &  mono(15))) + g4eval(45)*(4 + 8*mono(14) - 2*mono(15) + mono(1)*(-4 - 8*mono(14) + 2*mono(15))) + g3eval(17)* &
     & logeval(6)*(4 + 8*mono(14) - 2*mono(15) + mono(1)*(-4 - 8*mono(14) + 2*mono(15))) + g4eval(35)*(6 + 12* &
     & mono(14) - 3*mono(15) + mono(1)*(-6 - 12*mono(14) + 3*mono(15))) + g3eval(14)*logeval(6)*(6 + 12*mono(14) - 3* &
     & mono(15) + mono(1)*(-6 - 12*mono(14) + 3*mono(15))) + g4eval(43)*(12 + 24*mono(14) - 6*mono(15) + mono(1)*(- &
     & 12 - 24*mono(14) + 6*mono(15))) + logeval(6)*(2*g3eval(9)*mono(2) + logeval(6)**2*(-1._dp/3._dp*mono(2) + &
     &  2._dp/3._dp*mono(14) - mono(15)) + g3eval(9)*(-4*mono(14) + 6*mono(15))) + g3eval(18)*logeval(6)*(18 + 36* &
     & mono(14) - 9*mono(15) + mono(1)*(-18 - 36*mono(14) + 9*mono(15))) + g4eval(41)*(20 + 40*mono(14) - 10* &
     & mono(15) + mono(1)*(-20 - 40*mono(14) + 10*mono(15))) + g4eval(24)*(24 + 48*mono(14) - 12*mono(15) + mono(1)* &
     & (-24 - 48*mono(14) + 12*mono(15))) + g4eval(37)*(24 + 48*mono(14) - 12*mono(15) + mono(1)*(-24 - 48*mono(14) + &
     &  12*mono(15))) + g4eval(39)*(24 + 48*mono(14) - 12*mono(15) + mono(1)*(-24 - 48*mono(14) + 12*mono(15))) + &
     &  g4eval(47)*(24 + 48*mono(14) - 12*mono(15) + mono(1)*(-24 - 48*mono(14) + 12*mono(15))) + g2eval(5)* &
     & logeval(6)**2*(24 + 48*mono(14) - 12*mono(15) + mono(1)*(-24 - 48*mono(14) + 12*mono(15))) + g4eval(33)*(48 + &
     &  96*mono(14) - 24*mono(15) + mono(1)*(-48 - 96*mono(14) + 24*mono(15))) + g4eval(19)*(64 + 128*mono(14) - 32* &
     & mono(15) + mono(1)*(-64 - 128*mono(14) + 32*mono(15))) + mastsqrt(5)*(1._dp/2._dp + mono(14) - 1._dp/4._dp* &
     & mono(15) + mono(1)*(-1._dp/2._dp - mono(14) + 1._dp/4._dp*mono(15))) + g3eval(19)*(logeval(6)*(-48 - 96* &
     & mono(14) + mono(1)*(48 + 96*mono(14) - 24*mono(15)) + 24*mono(15)) + logeval(5)*(24 + 48*mono(14) - 12* &
     & mono(15) + mono(1)*(-24 - 48*mono(14) + 12*mono(15)))) + g3eval(20)*(logeval(5)*(-12 - 24*mono(14) + mono(1)* &
     & (12 + 24*mono(14) - 6*mono(15)) + 6*mono(15)) + logeval(6)*(24 + 48*mono(14) - 12*mono(15) + mono(1)*(-24 - &
     &  48*mono(14) + 12*mono(15)))) + g2eval(3)*(logeval(6)**2*(-12 - 24*mono(14) + mono(1)*(12 + 24*mono(14) - 6* &
     & mono(15)) + 6*mono(15)) + logeval(5)*(logeval(5)*(-12 - 24*mono(14) + mono(1)*(12 + 24*mono(14) - 6* &
     & mono(15)) + 6*mono(15)) + logeval(6)*(24 + 48*mono(14) - 12*mono(15) + mono(1)*(-24 - 48*mono(14) + 12* &
     & mono(15))))) + g2eval(4)*(g3eval(5)*(12 + 24*mono(14) - 6*mono(15) + mono(1)*(-12 - 24*mono(14) + 6* &
     & mono(15))) + logeval(6)**2*(5 + 10*mono(14) - 5._dp/2._dp*mono(15) + mono(1)*(-5 - 10*mono(14) + 5._dp/2._dp* &
     & mono(15))) + logeval(5)*(logeval(6)*(-14 - 28*mono(14) + mono(1)*(14 + 28*mono(14) - 7*mono(15)) + 7* &
     & mono(15)) + logeval(5)*(-1 - 2*mono(14) + 1._dp/2._dp*mono(15) + mono(1)*(1 + 2*mono(14) - 1._dp/2._dp* &
     & mono(15))))) + g4eval(20)*(-28 + 28*mono(1) - 2*mono(2) - 52*mono(14) + 64*mono(15) - 14*mono(16)) + &
     &  g4eval(9)*(-16 + 16*mono(1) - 2*mono(2) - 28*mono(14) + 34*mono(15) - 8*mono(16)) + g4eval(13)*(-16 + 16* &
     & mono(1) - 2*mono(2) - 28*mono(14) + 34*mono(15) - 8*mono(16)) + zeta3*(4 - 4*mono(1) + 5*mono(2) - 2* &
     & mono(14) + 5*mono(15) + 2*mono(16)) + g4eval(26)*(10 - 10*mono(1) + 2*mono(2) + 16*mono(14) - 19*mono(15) + 5* &
     & mono(16)) + g4eval(16)*(16 - 16*mono(1) - 2*mono(2) + 36*mono(14) - 46*mono(15) + 8*mono(16)) + g4eval(14)* &
     & (48 - 48*mono(1) + 4*mono(2) + 88*mono(14) - 108*mono(15) + 24*mono(16)) + g3eval(10)*(logeval(6)*(-22 + 22* &
     & mono(1) + 2*mono(2) - 48*mono(14) + 61*mono(15) - 11*mono(16)) + logeval(5)*(6 - 6*mono(1) - 2*mono(2) + 16* &
     & mono(14) - 21*mono(15) + 3*mono(16))) + g3eval(5)*(logeval(6)*(6 + 12*mono(14) - 3*mono(15) + mono(1)*(-6 - &
     &  12*mono(14) + 3*mono(15))) + logeval(5)*(10 - 10*mono(1) + 2*mono(2) + 16*mono(14) - 19*mono(15) + 5* &
     & mono(16))) + logeval(5)*(-2*g3eval(9)*mono(2) + g3eval(9)*(4*mono(14) - 6*mono(15)) + g3eval(17)*(-4 - 8* &
     & mono(14) + mono(1)*(4 + 8*mono(14) - 2*mono(15)) + 2*mono(15)) + g3eval(14)*(-6 - 12*mono(14) + mono(1)*(6 + &
     &  12*mono(14) - 3*mono(15)) + 3*mono(15)) + g3eval(18)*(-6 - 12*mono(14) + mono(1)*(6 + 12*mono(14) - 3* &
     & mono(15)) + 3*mono(15)) + g2eval(5)*logeval(6)*(-36 - 72*mono(14) + mono(1)*(36 + 72*mono(14) - 18*mono(15)) + &
     &  18*mono(15)) + g3eval(16)*(4 + 8*mono(14) - 2*mono(15) + mono(1)*(-4 - 8*mono(14) + 2*mono(15))) + &
     &  g3eval(15)*(10 + 20*mono(14) - 5*mono(15) + mono(1)*(-10 - 20*mono(14) + 5*mono(15))) + logeval(6)**2*(-2 + &
     &  2*mono(1) + mono(2) - 6*mono(14) + 8*mono(15) - mono(16)) + logeval(5)*(g2eval(5)*(12 + 24*mono(14) - 6* &
     & mono(15) + mono(1)*(-12 - 24*mono(14) + 6*mono(15))) + logeval(5)*(7._dp/3._dp + 14._dp/3._dp*mono(14) - &
     &  7._dp/6._dp*mono(15) + mono(1)*(-7._dp/3._dp - 14._dp/3._dp*mono(14) + 7._dp/6._dp*mono(15))) + logeval(6)*(- &
     & 3 + 3*mono(1) - mono(2) - 4*mono(14) + 9._dp/2._dp*mono(15) - 3._dp/2._dp*mono(16)))) + logeval(1)*(18 - 26* &
     & mono(1) + 15._dp/2._dp*mono(2) + 34*mono(14) - 50*mono(15) + logeval(5)*(logeval(5)*(-1 - 2*mono(14) + &
     &  1._dp/2._dp*mono(15) + mono(1)*(1 + 2*mono(14) - 1._dp/2._dp*mono(15))) + logeval(6)*(-2 + 2*mono(1) - 2* &
     & mono(2) - mono(15) - mono(16))) + 31._dp/2._dp*mono(16) + logeval(6)**2*(9 - 9*mono(1) + mono(2) + 16* &
     & mono(14) - 39._dp/2._dp*mono(15) + 9._dp/2._dp*mono(16)) + logeval(1)*(logeval(6)*(-8 + 8*mono(1) + mono(2) - &
     &  18*mono(14) + 23*mono(15) - 4*mono(16)) + logeval(1)*(8._dp/3._dp - 8._dp/3._dp*mono(1) - 1._dp/2._dp* &
     & mono(2) + 19._dp/3._dp*mono(14) - 49._dp/6._dp*mono(15) + 4._dp/3._dp*mono(16)))) + g3eval(2)*inv(2)*(-1 + 2* &
     & mono(1) - 4*mono(3) + 2*mono(4) - 8*mono(14) + 26*mono(15) - 34*mono(16) + 16*mono(17) - 2*mono(18) + 5* &
     & mono(28) - 22*mono(29) + 30*mono(30) - 18*mono(31) + 4*mono(32)) + g3eval(4)*inv(2)*(11 - 22*mono(1) + 18* &
     & mono(2) - 10*mono(3) + 2*mono(4) + 18*mono(15) - 32*mono(16) + 14*mono(17) - 2*mono(18) + mono(28) - 6* &
     & mono(29) + 14*mono(30) - 14*mono(31) + 4*mono(32)) + inv(2)*(logeval(1)*logeval(2)*(-11 + 22*mono(1) - 18* &
     & mono(2) + 10*mono(3) - 2*mono(4) - 18*mono(15) + 32*mono(16) - 14*mono(17) + 2*mono(18) - mono(28) + 6* &
     & mono(29) - 14*mono(30) + 14*mono(31) - 4*mono(32)) + g3eval(3)*(1 - 2*mono(1) + 4*mono(3) - 2*mono(4) + 8* &
     & mono(14) - 26*mono(15) + 34*mono(16) - 16*mono(17) + 2*mono(18) - 5*mono(28) + 22*mono(29) - 30*mono(30) + 18* &
     & mono(31) - 4*mono(32)) + g2eval(6)*logeval(5)*(1 - 2*mono(1) + 4*mono(3) - 2*mono(4) + 8*mono(14) - 26* &
     & mono(15) + 34*mono(16) - 16*mono(17) + 2*mono(18) - 5*mono(28) + 22*mono(29) - 30*mono(30) + 18*mono(31) - 4* &
     & mono(32)) + g3eval(21)*(-1 + 2*mono(1) - 4*mono(3) + 2*mono(4) - 8*mono(14) + 26*mono(15) - 34*mono(16) + 16* &
     & mono(17) - 2*mono(18) + 5*mono(28) - 22*mono(29) + 30*mono(30) - 18*mono(31) + 4*mono(32)) + g2eval(6)* &
     & logeval(6)*(-1 + 2*mono(1) - 4*mono(3) + 2*mono(4) - 8*mono(14) + 26*mono(15) - 34*mono(16) + 16*mono(17) - 2* &
     & mono(18) + 5*mono(28) - 22*mono(29) + 30*mono(30) - 18*mono(31) + 4*mono(32)) - 1._dp/4._dp*mastsqrt(1)* &
     & sqrteval(1) + 1._dp/2._dp*mastsqrt(1)*mono(1)*sqrteval(1) - mastsqrt(1)*mono(14)*sqrteval(1) + 2*mastsqrt(1)* &
     & mono(15)*sqrteval(1) - 1._dp/2._dp*mastsqrt(1)*mono(16)*sqrteval(1) + 1._dp/4._dp*mastsqrt(1)*mono(28)* &
     & sqrteval(1) - mastsqrt(1)*mono(29)*sqrteval(1) + 3._dp/2._dp*mastsqrt(1)*mono(30)*sqrteval(1) - 1._dp/2._dp* &
     & mastsqrt(1)*mono(31)*sqrteval(1)))))) + Ca_col*Cf_col*(g3eval(6)*inv(4)*(4 - 2*mono(1) + inv(1)*logeval(2)*(8 - 8* &
     & mono(1) + 4*mono(2)) + inv(1)*inv(4)*(logeval(1)*(20 + 40*mono(14) - 10*mono(15) + mono(1)*(-20 - 40* &
     & mono(14) + 10*mono(15))) + logeval(6)*(-18 + 18*mono(1) + mono(2) - 38*mono(14) + 48*mono(15) - 9*mono(16)) + &
     &  logeval(5)*(2 - 2*mono(1) - mono(2) + 6*mono(14) - 8*mono(15) + mono(16)))) + inv(4)*((15._dp/4._dp - &
     &  g3eval(12) + 4*logeval(3))*mono(1) + logeval(3)*logeval(5)*mono(1) - logeval(3)*logeval(6)*mono(1) + zeta2* &
     & inv(1)*logeval(2)*(6 - 6*mono(1) + 3*mono(2)) + inv(1)*(g4eval(10)*(-8 + 8*mono(1) - 4*mono(2)) + g4eval(17)* &
     & (-8 + 8*mono(1) - 4*mono(2)) + g4eval(1)*(-4 + 4*mono(1) - 2*mono(2)) + g4eval(2)*(-4 + 4*mono(1) - 2* &
     & mono(2)) + g4eval(3)*(2 - 2*mono(1) + mono(2)) + g4eval(8)*(4 - 4*mono(1) + 2*mono(2)) + g3eval(5)* &
     & (logeval(1)*(-2 + 2*mono(1) - mono(2)) + logeval(2)*(2 - 2*mono(1) + mono(2))) + g3eval(1)*(logeval(5)*(-2 + &
     &  2*mono(1) - mono(2)) + logeval(6)*(2 - 2*mono(1) + mono(2))) + g3eval(4)*(logeval(2)*(-4 + 4*mono(1) - 2* &
     & mono(2)) + logeval(6)*(-4 + 4*mono(1) - 2*mono(2)) + logeval(1)*(4 - 4*mono(1) + 2*mono(2))) + logeval(2)* &
     & (logeval(5)*logeval(6)*(-2 + 2*mono(1) - mono(2)) + logeval(6)**2*(1 - mono(1) + 1._dp/2._dp*mono(2))) + &
     &  logeval(1)*(logeval(1)*logeval(2)*(-4 + 4*mono(1) - 2*mono(2)) + logeval(2)*(logeval(2)*(2 - 2*mono(1) + &
     &  mono(2)) + logeval(6)*(4 - 4*mono(1) + 2*mono(2))))) + LL*(logeval(1)*(-2 + mono(1)) - 2*mono(1) + zeta2* &
     & inv(1)*(-2 + 2*mono(1) - mono(2)) + inv(1)*(g3eval(4)*(4 - 4*mono(1) + 2*mono(2)) + logeval(1)*(logeval(2)*(- &
     & 4 + 4*mono(1) - 2*mono(2)) + logeval(1)*(1 - mono(1) + 1._dp/2._dp*mono(2))))) + inv(4)*(logeval(5)*(-4* &
     & mono(1)*mono(14) + (3 - mono(14))*mono(14)) + zeta2*inv(1)*(g2eval(3)*(24 + 48*mono(14) - 12*mono(15) + &
     &  mono(1)*(-24 - 48*mono(14) + 12*mono(15))) + logeval(5)*(-3 - 6*mono(14) + 3._dp/2._dp*mono(15) + mono(1)* &
     & (3 + 6*mono(14) - 3._dp/2._dp*mono(15))) + g2eval(4)*(-1 - 2*mono(14) + 1._dp/2._dp*mono(15) + mono(1)*(1 + 2* &
     & mono(14) - 1._dp/2._dp*mono(15))) + logeval(1)*(10 - 10*mono(1) - mono(2) + 22*mono(14) - 28*mono(15) + 5* &
     & mono(16)) + logeval(6)*(-5 + 5*mono(1) + mono(2) - 12*mono(14) + 31._dp/2._dp*mono(15) - 5._dp/2._dp* &
     & mono(16))) + g2eval(4)*(-2*mono(1) - 3*mono(14) + 2*mono(15) + mono(28)) + logeval(6)*(2*mono(1) - 3* &
     & mono(14) + 6*mono(15) + mono(28)) + inv(4)*(g3eval(18)*inv(2)*(-mono(1) + mono(2) + mono(3) - 4*mono(15) + 7* &
     & mono(16) - 2*mono(28) + 2*mono(29) + 3*mono(30) - mono(42) + 2*mono(43)) + g2eval(4)*inv(2)*(logeval(5)* &
     & (mono(1) - mono(2) - mono(3) + 4*mono(15) - 7*mono(16) + 2*mono(28) - 2*mono(29) - 3*mono(30) + mono(42) - 2* &
     & mono(43)) + logeval(6)*(-mono(1) + mono(2) + mono(3) - 4*mono(15) + 7*mono(16) - 2*mono(28) + 2*mono(29) + 3* &
     & mono(30) - mono(42) + 2*mono(43))) + zeta2*inv(1)*inv(2)*(5 - 12*mono(1) + 25._dp/2._dp*mono(2) - &
     &  11._dp/2._dp*mono(3) + mono(4) + 3*mono(14) - 2*mono(15) + 3*mono(16) - mono(17) - mono(28) + mono(29) + &
     &  25._dp/2._dp*mono(30) - 25._dp/2._dp*mono(31) + 3*mono(32) + 5*mono(42) - 23*mono(43) + 40*mono(44) - 27* &
     & mono(45) + 6*mono(46)) + inv(1)*(g3eval(5)*inv(2)*(2 - 3*mono(1) + mono(2) - 2*mono(3) + mono(4) + 7* &
     & mono(15) - 17*mono(16) + 7*mono(17) + mono(28) - mono(29) - 7*mono(30) + 4*mono(31) + mono(42) - 4*mono(43) + &
     &  2*mono(44)) + inv(2)*(g3eval(20)*(3 - 5*mono(1) + mono(2) + 9*mono(14) - 17*mono(15) + 5*mono(16) + 6* &
     & mono(28) - 10*mono(29) - 3*mono(30) + 5*mono(31) - mono(32) - 2*mono(42) + 9*mono(43) - 16*mono(44) + 10* &
     & mono(45) - 2*mono(46)) + g2eval(5)*logeval(6)*(3 - 5*mono(1) + mono(2) + 9*mono(14) - 17*mono(15) + 5* &
     & mono(16) + 6*mono(28) - 10*mono(29) - 3*mono(30) + 5*mono(31) - mono(32) - 2*mono(42) + 9*mono(43) - 16* &
     & mono(44) + 10*mono(45) - 2*mono(46)) + logeval(6)**2*(5._dp/4._dp - 2*mono(1) + 1._dp/2._dp*mono(2) - &
     &  mono(3) + 1._dp/2._dp*mono(4) + 9._dp/4._dp*mono(14) - 3._dp/2._dp*mono(15) - 6*mono(16) + 3*mono(17) + &
     &  13._dp/4._dp*mono(28) - 11._dp/2._dp*mono(29) - 3*mono(30) + 7._dp/2._dp*mono(31) - 1._dp/2._dp*mono(32) + &
     &  1._dp/4._dp*mono(42) + mono(43) - 11._dp/2._dp*mono(44) + 9._dp/2._dp*mono(45) - mono(46)) + g3eval(19)*(-6 + &
     &  10*mono(1) - 2*mono(2) - 18*mono(14) + 34*mono(15) - 10*mono(16) - 12*mono(28) + 20*mono(29) + 6*mono(30) - &
     &  10*mono(31) + 2*mono(32) + 4*mono(42) - 18*mono(43) + 32*mono(44) - 20*mono(45) + 4*mono(46)) + g3eval(10)*(- &
     & 11._dp/2._dp + 11*mono(1) - 5*mono(2) + mono(3) - 27._dp/2._dp*mono(14) + 28*mono(15) - 11*mono(16) + &
     &  mono(17) - 17._dp/2._dp*mono(28) + 15*mono(29) + 5*mono(30) - 9*mono(31) + 2*mono(32) + 7._dp/2._dp* &
     & mono(42) - 16*mono(43) + 29*mono(44) - 19*mono(45) + 4*mono(46)) + logeval(5)*(logeval(5)*(1._dp/4._dp - &
     &  1._dp/2._dp*mono(1) + 9._dp/4._dp*mono(14) - 5*mono(15) + 5._dp/2._dp*mono(16) - 1._dp/2._dp*mono(17) + &
     &  11._dp/4._dp*mono(28) - 5*mono(29) + 1._dp/2._dp*mono(30) + 3._dp/2._dp*mono(31) - 1._dp/2._dp*mono(32) - &
     &  1._dp/4._dp*mono(42) + 3*mono(43) - 13._dp/2._dp*mono(44) + 9._dp/2._dp*mono(45) - mono(46)) + g2eval(5)*(- &
     & 3 + 5*mono(1) - mono(2) - 9*mono(14) + 17*mono(15) - 5*mono(16) - 6*mono(28) + 10*mono(29) + 3*mono(30) - 5* &
     & mono(31) + mono(32) + 2*mono(42) - 9*mono(43) + 16*mono(44) - 10*mono(45) + 2*mono(46)) + logeval(6)*(- &
     & 5._dp/2._dp + 4*mono(1) - mono(2) + 2*mono(3) - mono(4) - 9._dp/2._dp*mono(14) + 3*mono(15) + 12*mono(16) - 6* &
     & mono(17) - 13._dp/2._dp*mono(28) + 11*mono(29) + 6*mono(30) - 7*mono(31) + mono(32) - 1._dp/2._dp*mono(42) - &
     &  2*mono(43) + 11*mono(44) - 9*mono(45) + 2*mono(46))) + logeval(1)*(logeval(5)*(3._dp/2._dp - 3*mono(1) + &
     &  11._dp/2._dp*mono(14) - 12*mono(15) + mono(16) + mono(17) + 9._dp/2._dp*mono(28) - 7*mono(29) - 10*mono(30) + &
     &  10*mono(31) - 2*mono(32) - 7._dp/2._dp*mono(42) + 16*mono(43) - 29*mono(44) + 19*mono(45) - 4*mono(46)) + &
     &  logeval(1)*(-13._dp/4._dp + 15._dp/2._dp*mono(1) - 15._dp/2._dp*mono(2) + 3*mono(3) - 1._dp/2._dp*mono(4) - &
     &  9._dp/4._dp*mono(14) + 2*mono(15) - 3*mono(16) + mono(17) + 3._dp/4._dp*mono(28) - 2*mono(29) - 6*mono(30) + &
     &  13._dp/2._dp*mono(31) - 3._dp/2._dp*mono(32) - 9._dp/4._dp*mono(42) + 21._dp/2._dp*mono(43) - 39._dp/2._dp* &
     & mono(44) + 27._dp/2._dp*mono(45) - 3*mono(46)) + logeval(6)*(5._dp/2._dp - 5*mono(1) + 5*mono(2) - mono(3) + &
     &  5._dp/2._dp*mono(14) - 4*mono(15) + 9*mono(16) - 3*mono(17) - 1._dp/2._dp*mono(28) - mono(29) + 15*mono(30) - &
     &  11*mono(31) + 2*mono(32) + 7._dp/2._dp*mono(42) - 16*mono(43) + 29*mono(44) - 19*mono(45) + 4*mono(46)))))) + &
     &  inv(1)*((2*g4eval(22) - g4eval(23))*mono(2) + g4eval(23)*(2*mono(14) - 3*mono(15)) + g4eval(45)*(-2 - 4* &
     & mono(14) + mono(1)*(2 + 4*mono(14) - mono(15)) + mono(15)) + g3eval(17)*logeval(6)*(-2 - 4*mono(14) + mono(1)* &
     & (2 + 4*mono(14) - mono(15)) + mono(15)) + g4eval(43)*(-6 - 12*mono(14) + mono(1)*(6 + 12*mono(14) - 3* &
     & mono(15)) + 3*mono(15)) + g4eval(41)*(-10 - 20*mono(14) + mono(1)*(10 + 20*mono(14) - 5*mono(15)) + 5* &
     & mono(15)) + g4eval(22)*(-4*mono(14) + 6*mono(15)) + g4eval(24)*(-12 - 24*mono(14) + mono(1)*(12 + 24* &
     & mono(14) - 6*mono(15)) + 6*mono(15)) + g4eval(37)*(-12 - 24*mono(14) + mono(1)*(12 + 24*mono(14) - 6* &
     & mono(15)) + 6*mono(15)) + g4eval(39)*(-12 - 24*mono(14) + mono(1)*(12 + 24*mono(14) - 6*mono(15)) + 6* &
     & mono(15)) + g4eval(47)*(-12 - 24*mono(14) + mono(1)*(12 + 24*mono(14) - 6*mono(15)) + 6*mono(15)) + g2eval(5)* &
     & logeval(6)**2*(-12 - 24*mono(14) + mono(1)*(12 + 24*mono(14) - 6*mono(15)) + 6*mono(15)) + g4eval(33)*(-24 - &
     &  48*mono(14) + mono(1)*(24 + 48*mono(14) - 12*mono(15)) + 12*mono(15)) + g4eval(19)*(-32 - 64*mono(14) + &
     &  mono(1)*(32 + 64*mono(14) - 16*mono(15)) + 16*mono(15)) + g4eval(44)*(4 + 8*mono(14) - 2*mono(15) + mono(1)* &
     & (-4 - 8*mono(14) + 2*mono(15))) + g3eval(16)*logeval(6)*(10 + 20*mono(14) - 5*mono(15) + mono(1)*(-10 - 20* &
     & mono(14) + 5*mono(15))) + g4eval(25)*(16 + 32*mono(14) - 8*mono(15) + mono(1)*(-16 - 32*mono(14) + 8* &
     & mono(15))) + g4eval(42)*(16 + 32*mono(14) - 8*mono(15) + mono(1)*(-16 - 32*mono(14) + 8*mono(15))) + &
     &  g4eval(34)*(24 + 48*mono(14) - 12*mono(15) + mono(1)*(-24 - 48*mono(14) + 12*mono(15))) + g3eval(18)* &
     & logeval(6)*(-9 - 18*mono(14) + 9._dp/2._dp*mono(15) + mono(1)*(9 + 18*mono(14) - 9._dp/2._dp*mono(15))) + &
     &  g4eval(35)*(-3 - 6*mono(14) + 3._dp/2._dp*mono(15) + mono(1)*(3 + 6*mono(14) - 3._dp/2._dp*mono(15))) + &
     &  g3eval(14)*logeval(6)*(-3 - 6*mono(14) + 3._dp/2._dp*mono(15) + mono(1)*(3 + 6*mono(14) - 3._dp/2._dp* &
     & mono(15))) + g3eval(15)*logeval(6)*(-1 - 2*mono(14) + 1._dp/2._dp*mono(15) + mono(1)*(1 + 2*mono(14) - &
     &  1._dp/2._dp*mono(15))) + logeval(6)*(-(g3eval(9)*mono(2)) + g3eval(9)*(2*mono(14) - 3*mono(15)) + &
     &  logeval(6)**2*(1._dp/6._dp*mono(2) - 1._dp/3._dp*mono(14) + 1._dp/2._dp*mono(15))) + g4eval(38)*(3 + 6* &
     & mono(14) - 3._dp/2._dp*mono(15) + mono(1)*(-3 - 6*mono(14) + 3._dp/2._dp*mono(15))) + g4eval(48)*(3 + 6* &
     & mono(14) - 3._dp/2._dp*mono(15) + mono(1)*(-3 - 6*mono(14) + 3._dp/2._dp*mono(15))) + g4eval(36)*(9 + 18* &
     & mono(14) - 9._dp/2._dp*mono(15) + mono(1)*(-9 - 18*mono(14) + 9._dp/2._dp*mono(15))) + g4eval(46)*(9 + 18* &
     & mono(14) - 9._dp/2._dp*mono(15) + mono(1)*(-9 - 18*mono(14) + 9._dp/2._dp*mono(15))) + g4eval(40)*(11 + 22* &
     & mono(14) - 11._dp/2._dp*mono(15) + mono(1)*(-11 - 22*mono(14) + 11._dp/2._dp*mono(15))) + mastsqrt(5)*(- &
     & 1._dp/4._dp - 1._dp/2._dp*mono(14) + 1._dp/8._dp*mono(15) + mono(1)*(1._dp/4._dp + 1._dp/2._dp*mono(14) - &
     &  1._dp/8._dp*mono(15))) + g3eval(20)*(logeval(6)*(-12 - 24*mono(14) + mono(1)*(12 + 24*mono(14) - 6* &
     & mono(15)) + 6*mono(15)) + logeval(5)*(6 + 12*mono(14) - 3*mono(15) + mono(1)*(-6 - 12*mono(14) + 3* &
     & mono(15)))) + g3eval(19)*(logeval(5)*(-12 - 24*mono(14) + mono(1)*(12 + 24*mono(14) - 6*mono(15)) + 6* &
     & mono(15)) + logeval(6)*(24 + 48*mono(14) - 12*mono(15) + mono(1)*(-24 - 48*mono(14) + 12*mono(15)))) + &
     &  g2eval(3)*(logeval(6)**2*(6 + 12*mono(14) - 3*mono(15) + mono(1)*(-6 - 12*mono(14) + 3*mono(15))) + &
     &  logeval(5)*(logeval(6)*(-12 - 24*mono(14) + mono(1)*(12 + 24*mono(14) - 6*mono(15)) + 6*mono(15)) + &
     &  logeval(5)*(6 + 12*mono(14) - 3*mono(15) + mono(1)*(-6 - 12*mono(14) + 3*mono(15))))) + g2eval(4)*(g3eval(5)* &
     & (-6 - 12*mono(14) + mono(1)*(6 + 12*mono(14) - 3*mono(15)) + 3*mono(15)) + logeval(6)**2*(-5._dp/2._dp - 5* &
     & mono(14) + 5._dp/4._dp*mono(15) + mono(1)*(5._dp/2._dp + 5*mono(14) - 5._dp/4._dp*mono(15))) + logeval(5)* &
     & (logeval(6)*(7 + 14*mono(14) - 7._dp/2._dp*mono(15) + mono(1)*(-7 - 14*mono(14) + 7._dp/2._dp*mono(15))) + &
     &  logeval(5)*(1._dp/2._dp + mono(14) - 1._dp/4._dp*mono(15) + mono(1)*(-1._dp/2._dp - mono(14) + 1._dp/4._dp* &
     & mono(15))))) + g4eval(14)*(-24 + 24*mono(1) - 2*mono(2) - 44*mono(14) + 54*mono(15) - 12*mono(16)) + &
     &  g4eval(16)*(-8 + 8*mono(1) + mono(2) - 18*mono(14) + 23*mono(15) - 4*mono(16)) + zeta3*(-2 + 2*mono(1) - &
     &  5._dp/2._dp*mono(2) + mono(14) - 5._dp/2._dp*mono(15) - mono(16)) + g4eval(9)*(8 - 8*mono(1) + mono(2) + 14* &
     & mono(14) - 17*mono(15) + 4*mono(16)) + g4eval(13)*(8 - 8*mono(1) + mono(2) + 14*mono(14) - 17*mono(15) + 4* &
     & mono(16)) + g4eval(20)*(14 - 14*mono(1) + mono(2) + 26*mono(14) - 32*mono(15) + 7*mono(16)) + g4eval(26)*(-5 + &
     &  5*mono(1) - mono(2) - 8*mono(14) + 19._dp/2._dp*mono(15) - 5._dp/2._dp*mono(16)) + g3eval(5)*(logeval(6)*(- &
     & 3 - 6*mono(14) + 3._dp/2._dp*mono(15) + mono(1)*(3 + 6*mono(14) - 3._dp/2._dp*mono(15))) + logeval(5)*(-5 + 5* &
     & mono(1) - mono(2) - 8*mono(14) + 19._dp/2._dp*mono(15) - 5._dp/2._dp*mono(16))) + g3eval(10)*(logeval(5)*(-3 + &
     &  3*mono(1) + mono(2) - 8*mono(14) + 21._dp/2._dp*mono(15) - 3._dp/2._dp*mono(16)) + logeval(6)*(11 - 11* &
     & mono(1) - mono(2) + 24*mono(14) - 61._dp/2._dp*mono(15) + 11._dp/2._dp*mono(16))) + logeval(1)*(-9 + 13* &
     & mono(1) - 15._dp/4._dp*mono(2) - 17*mono(14) + 25*mono(15) - 31._dp/4._dp*mono(16) + logeval(6)**2*(- &
     & 9._dp/2._dp + 9._dp/2._dp*mono(1) - 1._dp/2._dp*mono(2) - 8*mono(14) + 39._dp/4._dp*mono(15) - 9._dp/4._dp* &
     & mono(16)) + logeval(5)*(logeval(5)*(1._dp/2._dp + mono(14) - 1._dp/4._dp*mono(15) + mono(1)*(-1._dp/2._dp - &
     &  mono(14) + 1._dp/4._dp*mono(15))) + logeval(6)*(1 - mono(1) + mono(2) + 1._dp/2._dp*mono(15) + 1._dp/2._dp* &
     & mono(16))) + logeval(1)*(logeval(6)*(4 - 4*mono(1) - 1._dp/2._dp*mono(2) + 9*mono(14) - 23._dp/2._dp* &
     & mono(15) + 2*mono(16)) + logeval(1)*(-4._dp/3._dp + 4._dp/3._dp*mono(1) + 1._dp/4._dp*mono(2) - 19._dp/6._dp* &
     & mono(14) + 49._dp/12._dp*mono(15) - 2._dp/3._dp*mono(16)))) + logeval(5)*(g3eval(9)*mono(2) + g3eval(16)*(-2 - &
     &  4*mono(14) + mono(1)*(2 + 4*mono(14) - mono(15)) + mono(15)) + g3eval(9)*(-2*mono(14) + 3*mono(15)) + &
     &  g3eval(17)*(2 + 4*mono(14) - mono(15) + mono(1)*(-2 - 4*mono(14) + mono(15))) + g2eval(5)*logeval(6)*(18 + &
     &  36*mono(14) - 9*mono(15) + mono(1)*(-18 - 36*mono(14) + 9*mono(15))) + g3eval(15)*(-5 - 10*mono(14) + &
     &  5._dp/2._dp*mono(15) + mono(1)*(5 + 10*mono(14) - 5._dp/2._dp*mono(15))) + g3eval(14)*(3 + 6*mono(14) - &
     &  3._dp/2._dp*mono(15) + mono(1)*(-3 - 6*mono(14) + 3._dp/2._dp*mono(15))) + g3eval(18)*(3 + 6*mono(14) - &
     &  3._dp/2._dp*mono(15) + mono(1)*(-3 - 6*mono(14) + 3._dp/2._dp*mono(15))) + logeval(6)**2*(1 - mono(1) - &
     &  1._dp/2._dp*mono(2) + 3*mono(14) - 4*mono(15) + 1._dp/2._dp*mono(16)) + logeval(5)*(g2eval(5)*(-6 - 12* &
     & mono(14) + mono(1)*(6 + 12*mono(14) - 3*mono(15)) + 3*mono(15)) + logeval(5)*(-7._dp/6._dp - 7._dp/3._dp* &
     & mono(14) + 7._dp/12._dp*mono(15) + mono(1)*(7._dp/6._dp + 7._dp/3._dp*mono(14) - 7._dp/12._dp*mono(15))) + &
     &  logeval(6)*(3._dp/2._dp - 3._dp/2._dp*mono(1) + 1._dp/2._dp*mono(2) + 2*mono(14) - 9._dp/4._dp*mono(15) + &
     &  3._dp/4._dp*mono(16)))) + g3eval(4)*inv(2)*(-11._dp/2._dp + 11*mono(1) - 9*mono(2) + 5*mono(3) - mono(4) - 9* &
     & mono(15) + 16*mono(16) - 7*mono(17) + mono(18) - 1._dp/2._dp*mono(28) + 3*mono(29) - 7*mono(30) + 7*mono(31) - &
     &  2*mono(32)) + g3eval(2)*inv(2)*(1._dp/2._dp - mono(1) + 2*mono(3) - mono(4) + 4*mono(14) - 13*mono(15) + 17* &
     & mono(16) - 8*mono(17) + mono(18) - 5._dp/2._dp*mono(28) + 11*mono(29) - 15*mono(30) + 9*mono(31) - 2* &
     & mono(32)) + inv(2)*(g3eval(21)*(1._dp/2._dp - mono(1) + 2*mono(3) - mono(4) + 4*mono(14) - 13*mono(15) + 17* &
     & mono(16) - 8*mono(17) + mono(18) - 5._dp/2._dp*mono(28) + 11*mono(29) - 15*mono(30) + 9*mono(31) - 2* &
     & mono(32)) + g2eval(6)*logeval(6)*(1._dp/2._dp - mono(1) + 2*mono(3) - mono(4) + 4*mono(14) - 13*mono(15) + 17* &
     & mono(16) - 8*mono(17) + mono(18) - 5._dp/2._dp*mono(28) + 11*mono(29) - 15*mono(30) + 9*mono(31) - 2* &
     & mono(32)) + g3eval(3)*(-1._dp/2._dp + mono(1) - 2*mono(3) + mono(4) - 4*mono(14) + 13*mono(15) - 17*mono(16) + &
     &  8*mono(17) - mono(18) + 5._dp/2._dp*mono(28) - 11*mono(29) + 15*mono(30) - 9*mono(31) + 2*mono(32)) + &
     &  g2eval(6)*logeval(5)*(-1._dp/2._dp + mono(1) - 2*mono(3) + mono(4) - 4*mono(14) + 13*mono(15) - 17*mono(16) + &
     &  8*mono(17) - mono(18) + 5._dp/2._dp*mono(28) - 11*mono(29) + 15*mono(30) - 9*mono(31) + 2*mono(32)) + &
     &  logeval(1)*logeval(2)*(11._dp/2._dp - 11*mono(1) + 9*mono(2) - 5*mono(3) + mono(4) + 9*mono(15) - 16* &
     & mono(16) + 7*mono(17) - mono(18) + 1._dp/2._dp*mono(28) - 3*mono(29) + 7*mono(30) - 7*mono(31) + 2*mono(32)) + &
     &  1._dp/8._dp*mastsqrt(1)*sqrteval(1) - 1._dp/4._dp*mastsqrt(1)*mono(1)*sqrteval(1) + 1._dp/2._dp*mastsqrt(1)* &
     & mono(14)*sqrteval(1) - mastsqrt(1)*mono(15)*sqrteval(1) + 1._dp/4._dp*mastsqrt(1)*mono(16)*sqrteval(1) - &
     &  1._dp/8._dp*mastsqrt(1)*mono(28)*sqrteval(1) + 1._dp/2._dp*mastsqrt(1)*mono(29)*sqrteval(1) - 3._dp/4._dp* &
     & mastsqrt(1)*mono(30)*sqrteval(1) + 1._dp/4._dp*mastsqrt(1)*mono(31)*sqrteval(1))))))

  end subroutine ci_q_1_nnlo_ns_Cb

  ! corresponding S -> Cb in ps channel is {1,1,-1} as usual

  subroutine ci_q_1_nnlo_ps_C(nmur,nn_f,nn_h,LL,GPLs,c2_S_nnlo_C_ps,cL_S_nnlo_C_ps,c3_S_nnlo_C_ps)
    real(dp):: mono(154),inv(9),sqrteval(3),logeval(6)
    real(dp) :: g2eval(6),g3eval(21),g4eval(48),g5eval(4)
    real(dp) :: mastsqrt(5)
    integer,  intent(in) :: nmur
    real(dp), intent(in) :: GPLs(nGPLs),LL(nmur)
    real(dp), intent(out) :: c2_S_nnlo_C_ps(3,nmur),cL_S_nnlo_C_ps(3,nmur),c3_S_nnlo_C_ps(3,nmur)
    real(dp), intent(in) :: nn_f,nn_h

    call unpack_GPL_1(GPLs, g2eval, g3eval, g4eval, g5eval, mono, inv, sqrteval, logeval, mastsqrt)  

    ! S -> C (pure singlet)
    c2_S_nnlo_C_ps(1,:) = zero
    cL_S_nnlo_C_ps(1,:) = zero
    c3_S_nnlo_C_ps(1,:) = zero

    c2_S_nnlo_C_ps(2,:) = zero
    cL_S_nnlo_C_ps(2,:) = zero
    c3_S_nnlo_C_ps(2,:) = zero

    c2_S_nnlo_C_ps(3,:) = Cf_col*(LL*(LL*tr_col*(logeval(1)*(2 - mono(1)) + inv(2)*mono(1)*(-5._dp/2._dp + 5._dp/2._dp*mono(1) - 2._dp/3._dp* &
     & mono(2))) + tr_col*(g3eval(6)*(-8 + 4*mono(1)) + zeta2*inv(4)**2*(-8 + 4*mono(1) - 4*mono(14) - 4*mono(15) - 8* &
     & mono(28) + 4*mono(29)) + inv(4)**2*(g3eval(10)*(12*mono(14) - 12*mono(1)*mono(14)) + logeval(5)*logeval(6)* &
     & (12*mono(14) - 12*mono(1)*mono(14)) + logeval(6)**2*(-6*mono(14) + 6*mono(1)*mono(14)) + g3eval(5)*(-12* &
     & mono(14) + 12*mono(1)*mono(14)) + logeval(1)*(logeval(1)*(6 - 3*mono(1) + 6*mono(14) + 6*mono(28) - 3* &
     & mono(29)) + logeval(5)*(4 - 2*mono(1) - 4*mono(14) + 8*mono(15) + 4*mono(28) - 2*mono(29)) + logeval(6)*(-8 + &
     &  4*mono(1) - 4*mono(14) - 4*mono(15) - 8*mono(28) + 4*mono(29))) + inv(4)*(22*g2eval(4)*mono(1)*mono(14) + &
     &  g2eval(4)*(-16*mono(2)*mono(14) + mono(14)*(-2 + 18*mono(14) - 10*mono(15) + 4*mono(28))) + logeval(1)* &
     & (2._dp/3._dp + 17._dp/3._dp*mono(1) - 16._dp/3._dp*mono(2) - 8*mono(14) + 7*mono(15) - 40*mono(28) + 51* &
     & mono(29) - 16*mono(30) - 46._dp/3._dp*mono(42) + 53._dp/3._dp*mono(43) - 16._dp/3._dp*mono(44)))) + inv(2)* &
     & (mono(1)*(-10*logeval(3)*mono(1) + logeval(3)*(10 + 8._dp/3._dp*mono(2))) + inv(4)**2*(mono(1)*(-38._dp/ &
     & 3._dp + 62._dp/3._dp*mono(1) - 40._dp/9._dp*mono(2) + 26._dp/3._dp*mono(14) - 50._dp/3._dp*mono(15) + 136._dp/ &
     & 9._dp*mono(16) + 16._dp/3._dp*mono(28) - 16._dp/3._dp*mono(29) + 32._dp/9._dp*mono(30)) + inv(4)*(logeval(5)* &
     & (-5*mono(1) + 5*mono(2) - 4._dp/3._dp*mono(3) - 2*mono(14) + 9*mono(15) - 23*mono(16) + 12*mono(17) + 18* &
     & mono(28) - 43*mono(29) + 25*mono(30) - 4*mono(31) + 4*mono(42) - 9*mono(43) + 5*mono(44) - 4._dp/3._dp* &
     & mono(45)) + logeval(6)*(10*mono(1) - 10*mono(2) + 8._dp/3._dp*mono(3) + 2*mono(14) + 6*mono(15) + 8*mono(16) - &
     &  8*mono(17) - 18*mono(28) + 58*mono(29) - 40*mono(30) + 8*mono(31) - 4*mono(42) + 14*mono(43) - 10*mono(44) + &
     &  8._dp/3._dp*mono(45))))))) + tr_col*(g4eval(19)*(16 - 8*mono(1)) + g4eval(16)*(8 - 4*mono(1)) + g3eval(10)* &
     & logeval(5)*(4 - 2*mono(1)) + g4eval(9)*(-4 + 2*mono(1)) + g4eval(20)*(-4 + 2*mono(1)) + logeval(3)*logeval(5)* &
     & mono(1)*(-5 - 2*mono(14) + 2*mono(15)) + g3eval(4)*inv(2)*(-64._dp/3._dp - 16._dp/3._dp*mono(2) + 8*mono(14) - &
     &  16*mono(15) + mono(1)*(32 - 32._dp/3._dp*mono(1) + 8._dp/3._dp*mono(2) - 4*mono(14) + 8*mono(15) - 4* &
     & mono(16)) + 8*mono(16)) + zeta2*inv(4)**2*(logeval(6)*(8 - 4*mono(1) - 8*mono(14) + 16*mono(15) + 8*mono(28) - &
     &  4*mono(29)) + logeval(1)*(-16 + 8*mono(1) - 8*mono(14) - 8*mono(15) - 16*mono(28) + 8*mono(29))) + g3eval(6)* &
     & (logeval(6)*(12 - 6*mono(1)) + logeval(5)*(-4 + 2*mono(1)) + logeval(1)*(-12 + 6*mono(1)) + inv(2)*inv(4)**3* &
     & (4._dp/3._dp - 5*mono(1) - 7*mono(2) + 20._dp/3._dp*mono(3) - 16*mono(14) - 15*mono(15) + 31*mono(16) - 12* &
     & mono(17) - 80*mono(28) + 137*mono(29) - 89*mono(30) + 20*mono(31) - 92._dp/3._dp*mono(42) + 51*mono(43) - 31* &
     & mono(44) + 20._dp/3._dp*mono(45))) + inv(4)**2*((-12*zeta3 + 24*g4eval(14) + 24*g4eval(24) - 24*g4eval(25))* &
     & mono(14) + (12*zeta3 - 24*g4eval(14) - 24*g4eval(24) + 24*g4eval(25))*mono(1)*mono(14) + g3eval(5)* &
     & (logeval(1)*(-12*mono(14) + 12*mono(1)*mono(14)) + logeval(6)*(4 - 2*mono(1) + 20*mono(14) - 16*mono(15) + 4* &
     & mono(28) - 2*mono(29))) + g4eval(22)*(8 - 4*mono(1) - 8*mono(14) + 16*mono(15) + 8*mono(28) - 4*mono(29)) + &
     &  g4eval(13)*(-4 + 2*mono(1) + 4*mono(14) - 8*mono(15) - 4*mono(28) + 2*mono(29)) + g4eval(23)*(-4 + 2* &
     & mono(1) + 4*mono(14) - 8*mono(15) - 4*mono(28) + 2*mono(29)) + g4eval(26)*(-4 + 2*mono(1) + 4*mono(14) - 8* &
     & mono(15) - 4*mono(28) + 2*mono(29)) + g3eval(9)*logeval(6)*(-4 + 2*mono(1) + 4*mono(14) - 8*mono(15) - 4* &
     & mono(28) + 2*mono(29)) + g3eval(10)*logeval(6)*(-4 + 2*mono(1) - 20*mono(14) + 16*mono(15) - 4*mono(28) + 2* &
     & mono(29)) + logeval(6)**3*(4._dp/3._dp - 2._dp/3._dp*mono(1) + 20._dp/3._dp*mono(14) - 16._dp/3._dp*mono(15) + &
     &  4._dp/3._dp*mono(28) - 2._dp/3._dp*mono(29)) + logeval(5)*(g3eval(9)*(4 - 2*mono(1) - 4*mono(14) + 8* &
     & mono(15) + 4*mono(28) - 2*mono(29)) + logeval(5)*logeval(6)*(2 - mono(1) - 2*mono(14) + 4*mono(15) + 2* &
     & mono(28) - mono(29)) + logeval(6)**2*(-4 + 2*mono(1) - 14*mono(14) + 10*mono(15) - 4*mono(28) + 2*mono(29))) + &
     &  logeval(1)*(logeval(6)**2*(4 - 2*mono(1) - 4*mono(14) + 8*mono(15) + 4*mono(28) - 2*mono(29)) + logeval(5)* &
     & (logeval(6)*(12*mono(14) - 12*mono(1)*mono(14)) + logeval(5)*(-2 + mono(1) + 2*mono(14) - 4*mono(15) - 2* &
     & mono(28) + mono(29))) + logeval(1)*(logeval(5)*(2 - mono(1) - 2*mono(14) + 4*mono(15) + 2*mono(28) - &
     &  mono(29)) + logeval(6)*(-8 + 4*mono(1) - 4*mono(14) - 4*mono(15) - 8*mono(28) + 4*mono(29)) + logeval(1)*(3 - &
     &  3._dp/2._dp*mono(1) + 2*mono(14) + mono(15) + 3*mono(28) - 3._dp/2._dp*mono(29)))) + inv(4)*((44*g3eval(15) - &
     &  44*g3eval(16))*mono(1)*mono(14) + (-32*g3eval(15) + 32*g3eval(16))*mono(2)*mono(14) + mono(14)*((36* &
     & g3eval(15) - 36*g3eval(16))*mono(14) + g3eval(16)*(4 + 20*mono(15) - 8*mono(28)) + g3eval(15)*(-4 - 20* &
     & mono(15) + 8*mono(28))) + inv(7)*logeval(1)*(6 - 45*mono(1) + 40._dp/3._dp*mono(2) - 14._dp/3._dp*mono(14) - &
     &  533._dp/3._dp*mono(15) + 103*mono(16) - 40._dp/3._dp*mono(17) - 134*mono(28) - 181._dp/3._dp*mono(29) + &
     &  311._dp/3._dp*mono(30) - 100._dp/3._dp*mono(31) - 668._dp/3._dp*mono(42) + 287*mono(43) - 539._dp/3._dp* &
     & mono(44) + 128._dp/3._dp*mono(45) - 122._dp/3._dp*mono(56) + 116._dp/3._dp*mono(57) - 53._dp/3._dp*mono(58) + &
     &  4*mono(59)) + inv(4)*(-5*g3eval(18)*mono(1) + g3eval(18)*(-6*mono(14) + 2*mono(15) - 14*mono(16) - 2* &
     & mono(28) - 2*mono(29) - 32*mono(30) + 12*mono(31) + 6*mono(42) - 38*mono(43) + 18*mono(44) - 10*mono(56) + 7* &
     & mono(57)) + logeval(6)*(-5*g2eval(4)*mono(1) + g2eval(4)*(-2*mono(14) - 42*mono(15) + 18*mono(16) - 34* &
     & mono(28) - 26*mono(29) + 12*mono(31) - 38*mono(42) - 18*mono(43) + 18*mono(44) - 18*mono(56) + 7*mono(57))) + &
     &  g3eval(10)*(28._dp/3._dp - 14._dp/3._dp*mono(1) - 8._dp/3._dp*mono(2) - 20._dp/3._dp*mono(14) + 88._dp/3._dp* &
     & mono(15) - 44._dp/3._dp*mono(16) - 48*mono(28) + 68*mono(29) + 16*mono(30) - 24*mono(31) - 176._dp/3._dp* &
     & mono(42) + 340._dp/3._dp*mono(43) - 140._dp/3._dp*mono(44) - 20._dp/3._dp*mono(56) + 34._dp/3._dp*mono(57) - &
     &  8._dp/3._dp*mono(58) - 4*mono(69) + 4*mono(70)) + logeval(1)*(logeval(1)*(23._dp/6._dp + 7._dp/12._dp* &
     & mono(1) - 14._dp/3._dp*mono(2) + 58._dp/3._dp*mono(14) - 71._dp/3._dp*mono(15) - 2._dp/3._dp*mono(16) - 3* &
     & mono(28) + 11._dp/2._dp*mono(29) - 28*mono(30) + 12*mono(31) - 74._dp/3._dp*mono(42) + 37._dp/3._dp*mono(43) - &
     &  2._dp/3._dp*mono(44) - 109._dp/6._dp*mono(56) + 223._dp/12._dp*mono(57) - 14._dp/3._dp*mono(58)) + &
     &  logeval(5)*(-26._dp/3._dp + 31._dp/3._dp*mono(1) - 8._dp/3._dp*mono(2) - 2._dp/3._dp*mono(14) - 50._dp/3._dp* &
     & mono(15) + 28._dp/3._dp*mono(16) - 10*mono(29) - 32*mono(30) + 24*mono(31) + 10._dp/3._dp*mono(42) - 134._dp/ &
     & 3._dp*mono(43) + 76._dp/3._dp*mono(44) - 26._dp/3._dp*mono(56) + 19._dp/3._dp*mono(57) - 8._dp/3._dp* &
     & mono(58) + 4*mono(69) - 4*mono(70)) + logeval(6)*(8 - 16*mono(1) + 8*mono(2) + 8*mono(14) + 4*mono(15) - 4* &
     & mono(16) + 48*mono(28) - 48*mono(29) + 48*mono(30) - 24*mono(31) + 52*mono(42) - 24*mono(43) - 4*mono(44) + &
     &  24*mono(56) - 24*mono(57) + 8*mono(58) - 4*mono(69) + 4*mono(70))) + logeval(5)*(5*g2eval(4)*mono(1) + &
     &  g2eval(4)*(4*mono(14) + 20*mono(15) - 2*mono(16) + 18*mono(28) + 14*mono(29) + 16*mono(30) - 12*mono(31) + &
     &  16*mono(42) + 28*mono(43) - 18*mono(44) + 14*mono(56) - 7*mono(57)) + g2eval(5)*(10 - 5*mono(1) + 30* &
     & mono(14) - 24*mono(15) + 12*mono(16) + 10*mono(28) + 2*mono(29) + 24*mono(30) - 12*mono(31) - 26*mono(42) + &
     &  70*mono(43) - 30*mono(44) - 8*mono(56) + 19*mono(57) - 8*mono(58) - 4*mono(69) + 6*mono(70) - 2*mono(71))) + &
     &  g3eval(19)*(20 - 10*mono(1) + 60*mono(14) - 48*mono(15) + 24*mono(16) + 20*mono(28) + 4*mono(29) + 48* &
     & mono(30) - 24*mono(31) - 52*mono(42) + 140*mono(43) - 60*mono(44) - 16*mono(56) + 38*mono(57) - 16*mono(58) - &
     &  8*mono(69) + 12*mono(70) - 4*mono(71)) + g3eval(20)*(-10 + 5*mono(1) - 30*mono(14) + 24*mono(15) - 12* &
     & mono(16) - 10*mono(28) - 2*mono(29) - 24*mono(30) + 12*mono(31) + 26*mono(42) - 70*mono(43) + 30*mono(44) + 8* &
     & mono(56) - 19*mono(57) + 8*mono(58) + 4*mono(69) - 6*mono(70) + 2*mono(71)) + g2eval(5)*logeval(6)*(-10 + 5* &
     & mono(1) - 30*mono(14) + 24*mono(15) - 12*mono(16) - 10*mono(28) - 2*mono(29) - 24*mono(30) + 12*mono(31) + 26* &
     & mono(42) - 70*mono(43) + 30*mono(44) + 8*mono(56) - 19*mono(57) + 8*mono(58) + 4*mono(69) - 6*mono(70) + 2* &
     & mono(71))))) + inv(2)*(logeval(6)*mono(1)*(15*logeval(3)*mono(1) + logeval(3)*(-15 - 8._dp/3._dp*mono(2) - 2* &
     & mono(14) + 4*mono(15) - 2*mono(16))) + mono(1)*((-5*g3eval(12) + 10*logeval(3)**2)*mono(1) + logeval(3)**2*(- &
     & 10 - 8._dp/3._dp*mono(2)) + g3eval(12)*(5 + 8._dp/3._dp*mono(2) - 2*mono(14) + 4*mono(15) - 2*mono(16))) + &
     &  logeval(1)*(mono(1)*(-15*logeval(3)*mono(1) + logeval(3)*(15 + 4*mono(2))) + logeval(2)*(64._dp/3._dp + &
     &  16._dp/3._dp*mono(2) - 8*mono(14) + 16*mono(15) - 8*mono(16) + mono(1)*(-32 + 32._dp/3._dp*mono(1) - 8._dp/ &
     & 3._dp*mono(2) + 4*mono(14) - 8*mono(15) + 4*mono(16)))) + zeta2*inv(4)**4*(8._dp/3._dp + 8*mono(1) - 16* &
     & mono(2) + 8*mono(3) + 92._dp/3._dp*mono(14) - 52*mono(15) + 36*mono(16) - 4*mono(17) + 32*mono(29) - 64* &
     & mono(30) + 72*mono(31) - 24*mono(32) - 100._dp/3._dp*mono(42) + 60*mono(43) - 12*mono(44) - 4*mono(45) - &
     &  88._dp/3._dp*mono(56) + 64*mono(57) - 40*mono(58) + 8*mono(59)) + inv(4)**2*(mono(1)*(-3._dp/2._dp + (- &
     & 37._dp/2._dp - 124._dp/3._dp*logeval(3))*mono(1) + 424._dp/27._dp*mono(2) - 187._dp/3._dp*mono(14) + 259._dp/ &
     & 3._dp*mono(15) - 880._dp/27._dp*mono(16) - 85._dp/6._dp*mono(28) + 23._dp/2._dp*mono(29) - 44._dp/27._dp* &
     & mono(30) + logeval(3)*(76._dp/3._dp + 80._dp/9._dp*mono(2) - 52._dp/3._dp*mono(14) + 100._dp/3._dp*mono(15) - &
     &  272._dp/9._dp*mono(16) - 32._dp/3._dp*mono(28) + 32._dp/3._dp*mono(29) - 64._dp/9._dp*mono(30))) + inv(4)* &
     & (inv(7)*(64._dp/3._dp*g2eval(4)*mono(1) + logeval(5)*(-26._dp/3._dp*mono(1) + 38._dp/3._dp*mono(2) - 56._dp/ &
     & 9._dp*mono(3) - 55._dp/3._dp*mono(14) + 137._dp/3._dp*mono(15) - 51*mono(16) + 77._dp/9._dp*mono(17) + 56._dp/ &
     & 9._dp*mono(18) + mono(28) + 133._dp/3._dp*mono(29) - 161*mono(30) + 137*mono(31) - 104._dp/3._dp*mono(32) + &
     &  233._dp/3._dp*mono(42) - 739._dp/3._dp*mono(43) + 755._dp/3._dp*mono(44) - 983._dp/9._dp*mono(45) + 52._dp/ &
     & 3._dp*mono(46) + 23._dp/3._dp*mono(56) - 65._dp/3._dp*mono(57) + 13*mono(58) - 7._dp/9._dp*mono(59) - 4._dp/ &
     & 9._dp*mono(60) + 8*mono(69) - 20*mono(70) + 16*mono(71) - 4*mono(72)) + g2eval(4)*(-100._dp/3._dp*mono(2) + &
     &  32._dp/3._dp*mono(3) + 55._dp/3._dp*mono(14) - 49._dp/3._dp*mono(15) - 7*mono(16) + 31._dp/3._dp*mono(17) - &
     &  32._dp/3._dp*mono(18) - mono(28) - 151._dp/3._dp*mono(29) + 171*mono(30) - 173*mono(31) + 136._dp/3._dp* &
     & mono(32) - 233._dp/3._dp*mono(42) + 213*mono(43) - 565._dp/3._dp*mono(44) + 139._dp/3._dp*mono(45) + 4._dp/ &
     & 3._dp*mono(46) - 23._dp/3._dp*mono(56) + 11*mono(57) + 3*mono(58) - 35._dp/3._dp*mono(59) + 4*mono(60) - 8* &
     & mono(69) + 20*mono(70) - 16*mono(71) + 4*mono(72)) + logeval(6)*(-4*mono(1) + 8*mono(2) + 16._dp/9._dp* &
     & mono(3) + 55._dp/3._dp*mono(14) - 75*mono(15) + 109*mono(16) - 247._dp/9._dp*mono(17) - 16._dp/9._dp* &
     & mono(18) - mono(28) - 115._dp/3._dp*mono(29) + 151*mono(30) - 101*mono(31) + 24*mono(32) - 233._dp/3._dp* &
     & mono(42) + 839._dp/3._dp*mono(43) - 315*mono(44) + 1549._dp/9._dp*mono(45) - 36*mono(46) - 23._dp/3._dp* &
     & mono(56) + 97._dp/3._dp*mono(57) - 29*mono(58) + 119._dp/9._dp*mono(59) - 28._dp/9._dp*mono(60) - 8*mono(69) + &
     &  20*mono(70) - 16*mono(71) + 4*mono(72))) + inv(4)*(g3eval(5)*(-2._dp/3._dp - 4*mono(1) + 2*mono(2) - 110._dp/ &
     & 3._dp*mono(14) + 72*mono(15) - 64*mono(16) + 18*mono(17) - 58*mono(28) + 102*mono(29) - 60*mono(30) - 12* &
     & mono(31) + 12*mono(32) - 98._dp/3._dp*mono(42) + 68*mono(43) - 64*mono(44) + 18*mono(45) + 4._dp/3._dp* &
     & mono(56) - 6*mono(57) + 2*mono(58)) + logeval(6)**2*(-1._dp/3._dp - 7*mono(1) + 6*mono(2) - 4._dp/3._dp* &
     & mono(3) - 52._dp/3._dp*mono(14) + 25*mono(15) - 30*mono(16) + 35._dp/3._dp*mono(17) - 12*mono(28) - 2* &
     & mono(29) + 10*mono(30) - 24*mono(31) + 12*mono(32) + 8._dp/3._dp*mono(42) - 12*mono(43) - 8*mono(44) + 20._dp/ &
     & 3._dp*mono(45) + 29._dp/3._dp*mono(56) - 27*mono(57) + 20*mono(58) - 16._dp/3._dp*mono(59) - mono(70) + 2* &
     & mono(71) - mono(72)) + logeval(5)*(logeval(5)*(5._dp/2._dp*mono(1) - 5._dp/2._dp*mono(2) + 2._dp/3._dp* &
     & mono(3) + 3*mono(14) - 5*mono(15) + 10*mono(16) - 16._dp/3._dp*mono(17) + mono(28) - 4*mono(29) + 23* &
     & mono(30) - 22*mono(31) + 6*mono(32) - 3*mono(42) + 16*mono(43) - 16*mono(44) + 17._dp/3._dp*mono(45) + 5* &
     & mono(56) - 25._dp/2._dp*mono(57) + 23._dp/2._dp*mono(58) - 10._dp/3._dp*mono(59) - mono(70) + 2*mono(71) - &
     &  mono(72)) + logeval(6)*(2._dp/3._dp + 4*mono(1) - 2*mono(2) + 98._dp/3._dp*mono(14) - 66*mono(15) + 62* &
     & mono(16) - 18*mono(17) + 40*mono(28) - 60*mono(29) + 12*mono(30) + 48*mono(31) - 24*mono(32) + 50._dp/3._dp* &
     & mono(42) - 48*mono(43) + 66*mono(44) - 24*mono(45) - 46._dp/3._dp*mono(56) + 40*mono(57) - 30*mono(58) + 8* &
     & mono(59) + 2*mono(70) - 4*mono(71) + 2*mono(72)))))))))

    cL_S_nnlo_C_ps(3,:) = Cf_col*tr_col*(g3eval(6)*(inv(4)*(logeval(6)*(12*mono(14) - 6*mono(1)*mono(14)) + logeval(5)*(-4*mono(14) + 2*mono(1)* &
     & mono(14)) + LL*(-8*mono(14) + 4*mono(1)*mono(14)) + logeval(1)*(-12*mono(14) + 6*mono(1)*mono(14))) + inv(2)* &
     & inv(4)**3*(16 - 32*mono(1) + 16*mono(2) + 20._dp/3._dp*mono(14) - 45*mono(15) + 49*mono(16) - 44._dp/3._dp* &
     & mono(17) - 184._dp/3._dp*mono(28) + 102*mono(29) - 62*mono(30) + 40._dp/3._dp*mono(31) - 92._dp/3._dp* &
     & mono(42) + 51*mono(43) - 31*mono(44) + 20._dp/3._dp*mono(45))) + inv(4)*((-4*g4eval(9) + 8*g4eval(16) + 16* &
     & g4eval(19) - 4*g4eval(20))*mono(14) + (2*g4eval(9) - 4*g4eval(16) - 8*g4eval(19) + 2*g4eval(20))*mono(1)* &
     & mono(14) + g3eval(10)*logeval(5)*(4*mono(14) - 2*mono(1)*mono(14)) + LL**2*logeval(1)*(2*mono(14) - mono(1)* &
     & mono(14)) + inv(4)*((8*zeta3 - 6*g4eval(13) - 16*g4eval(14) + 12*g4eval(22) - 6*g4eval(23) - 16*g4eval(24) + &
     &  16*g4eval(25) - 6*g4eval(26))*mono(1)*mono(14) + g3eval(5)*(LL*(-8*mono(14) + 8*mono(1)*mono(14)) + &
     &  logeval(1)*(-8*mono(14) + 8*mono(1)*mono(14)) + logeval(6)*(-10*mono(1)*mono(14) + mono(14)*(12 + 4* &
     & mono(14) - 2*mono(15)))) + mono(14)*(-8*zeta3 + 16*g4eval(14) + 16*g4eval(24) - 16*g4eval(25) + (-4* &
     & g4eval(13) + 8*g4eval(22) - 4*g4eval(23) - 4*g4eval(26))*mono(14) + g4eval(22)*(-8 - 4*mono(15)) + g4eval(13)* &
     & (4 + 2*mono(15)) + g4eval(23)*(4 + 2*mono(15)) + g4eval(26)*(4 + 2*mono(15))) + g3eval(10)*(LL*(8*mono(14) - &
     &  8*mono(1)*mono(14)) + logeval(6)*(10*mono(1)*mono(14) + mono(14)*(-12 - 4*mono(14) + 2*mono(15)))) + &
     &  logeval(5)*(6*g3eval(9)*mono(1)*mono(14) + mono(14)*(4*g3eval(9)*mono(14) + g3eval(9)*(-4 - 2*mono(15))) + &
     &  logeval(5)*logeval(6)*(3*mono(1)*mono(14) + mono(14)*(-2 + 2*mono(14) - mono(15))) + logeval(6)**2*(6* &
     & mono(1)*mono(14) + mono(14)*(-8 - 4*mono(14) + 2*mono(15)))) + zeta2*(logeval(6)*(12*mono(1)*mono(14) + &
     &  mono(14)*(-8 + 8*mono(14) - 4*mono(15))) + LL*(-4*mono(1)*mono(14) + mono(14)*(-8*mono(14) + 4*mono(15))) + &
     &  logeval(1)*(-8*mono(1)*mono(14) + mono(14)*(-16*mono(14) + 8*mono(15)))) + logeval(6)*(-6*g3eval(9)*mono(1)* &
     & mono(14) + mono(14)*(-4*g3eval(9)*mono(14) + g3eval(9)*(4 + 2*mono(15))) + logeval(6)**2*(-10._dp/3._dp* &
     & mono(1)*mono(14) + mono(14)*(4 + 4._dp/3._dp*mono(14) - 2._dp/3._dp*mono(15)))) + LL*(logeval(5)*logeval(6)* &
     & (8*mono(14) - 8*mono(1)*mono(14)) + logeval(6)**2*(-4*mono(14) + 4*mono(1)*mono(14)) + logeval(1)*(logeval(1)* &
     & (mono(1)*mono(14) + mono(14)*(2 + 6*mono(14) - 3*mono(15))) + logeval(5)*(6*mono(1)*mono(14) + mono(14)*(-4 + &
     &  4*mono(14) - 2*mono(15))) + logeval(6)*(-4*mono(1)*mono(14) + mono(14)*(-8*mono(14) + 4*mono(15))))) + &
     &  logeval(1)*(logeval(6)**2*(6*mono(1)*mono(14) + mono(14)*(-4 + 4*mono(14) - 2*mono(15))) + logeval(5)* &
     & (logeval(6)*(8*mono(14) - 8*mono(1)*mono(14)) + logeval(5)*(-3*mono(1)*mono(14) + mono(14)*(2 - 2*mono(14) + &
     &  mono(15)))) + logeval(1)*(logeval(5)*(3*mono(1)*mono(14) + mono(14)*(-2 + 2*mono(14) - mono(15))) + &
     &  logeval(6)*(-4*mono(1)*mono(14) + mono(14)*(-8*mono(14) + 4*mono(15))) + logeval(1)*(7._dp/6._dp*mono(1)* &
     & mono(14) + mono(14)*(1._dp/3._dp + 3*mono(14) - 3._dp/2._dp*mono(15))))) + inv(4)*(LL*logeval(1)*(8 - 8* &
     & mono(1) + 10._dp/3._dp*mono(14) - 35._dp/3._dp*mono(15) + 16._dp/3._dp*mono(16) - 92._dp/3._dp*mono(28) + &
     &  106._dp/3._dp*mono(29) - 32._dp/3._dp*mono(30) - 46._dp/3._dp*mono(42) + 53._dp/3._dp*mono(43) - 16._dp/ &
     & 3._dp*mono(44)) + inv(7)*logeval(1)*(16 - 40*mono(1) + 16*mono(2) + 298._dp/9._dp*mono(14) - 1463._dp/9._dp* &
     & mono(15) + 928._dp/9._dp*mono(16) - 16*mono(17) - 682._dp/9._dp*mono(28) - 626._dp/9._dp*mono(29) + 877._dp/ &
     & 9._dp*mono(30) - 280._dp/9._dp*mono(31) - 178*mono(42) + 643._dp/3._dp*mono(43) - 386._dp/3._dp*mono(44) + &
     &  88._dp/3._dp*mono(45) - 46*mono(56) + 44*mono(57) - 65._dp/3._dp*mono(58) + 16._dp/3._dp*mono(59)) + inv(4)* &
     & (g3eval(10)*(8 - 8*mono(1) - 28._dp/3._dp*mono(14) + 38._dp/3._dp*mono(15) - 16._dp/3._dp*mono(16) - 152._dp/ &
     & 3._dp*mono(28) + 142._dp/3._dp*mono(29) + 40._dp/3._dp*mono(30) - 16*mono(31) - 56*mono(42) + 82*mono(43) - &
     &  32*mono(44) - 32._dp/3._dp*mono(56) + 34._dp/3._dp*mono(57) - 8._dp/3._dp*mono(58) - 4*mono(69) + 4* &
     & mono(70)) + logeval(1)*(logeval(5)*(-97._dp/3._dp*mono(1)*mono(14) + 32._dp/3._dp*mono(2)*mono(14) + mono(14)* &
     & (62._dp/3._dp + 70._dp/3._dp*mono(14) - 71._dp/3._dp*mono(15) - 56._dp/3._dp*mono(16) + 16*mono(17) + 10* &
     & mono(28) - 29*mono(29) + 16*mono(30) - 14._dp/3._dp*mono(42) + 19._dp/3._dp*mono(43) - 8._dp/3._dp*mono(44) + &
     &  4*mono(56) - 4*mono(57))) + logeval(1)*(8 - 8*mono(1) + 155._dp/6._dp*mono(14) - 449._dp/12._dp*mono(15) + &
     &  22._dp/3._dp*mono(16) + 3._dp/2._dp*mono(28) - 33._dp/4._dp*mono(29) - 14*mono(30) + 8*mono(31) - 53._dp/ &
     & 2._dp*mono(42) + 63._dp/4._dp*mono(43) - 2*mono(44) - 109._dp/6._dp*mono(56) + 223._dp/12._dp*mono(57) - &
     &  14._dp/3._dp*mono(58)) + logeval(6)*(-8 + 8*mono(1) - 32*mono(14) + 52*mono(15) - 16*mono(16) + 4*mono(28) + &
     &  24*mono(30) - 16*mono(31) + 36*mono(42) - 24*mono(43) + 20*mono(56) - 24*mono(57) + 8*mono(58) - 4*mono(69) + &
     &  4*mono(70))))))) + inv(2)*inv(4)*(LL*(LL*mono(1)*(-5._dp/2._dp*mono(14) + 5._dp/2._dp*mono(1)*mono(14) - &
     &  2._dp/3._dp*mono(2)*mono(14)) + mono(1)*(-10*logeval(3)*mono(1)*mono(14) + logeval(3)*(10*mono(14) + 8._dp/ &
     & 3._dp*mono(2)*mono(14)))) + mono(14)*(40._dp/3._dp*g3eval(4)*mono(14) + g3eval(4)*(-8 - 40._dp/3._dp* &
     & mono(15) + 16._dp/3._dp*mono(16))) + mono(1)*(4._dp/3._dp*g3eval(12)*mono(2)*mono(14) + mono(1)*((-4* &
     & g3eval(4) - 3*g3eval(12))*mono(14) + 10*logeval(3)**2*mono(14)) + logeval(3)**2*(-10*mono(14) - 8._dp/3._dp* &
     & mono(2)*mono(14)) + mono(14)*((-20._dp/3._dp*g3eval(4) - 2*g3eval(12))*mono(14) + g3eval(4)*(12 + 20._dp/ &
     & 3._dp*mono(15) - 8._dp/3._dp*mono(16)) + g3eval(12)*(3 + 2*mono(15) - 4._dp/3._dp*mono(16)))) + logeval(6)* &
     & mono(1)*(17*logeval(3)*mono(1)*mono(14) + logeval(3)*(-4*mono(2)*mono(14) + mono(14)*(-17 - 2*mono(14) + 2* &
     & mono(15) - 4._dp/3._dp*mono(16)))) + logeval(5)*mono(1)*(-7*logeval(3)*mono(1)*mono(14) + logeval(3)*(4._dp/ &
     & 3._dp*mono(2)*mono(14) + mono(14)*(7 + 2*mono(14) - 2*mono(15) + 4._dp/3._dp*mono(16)))) + logeval(1)* &
     & (mono(14)*(-40._dp/3._dp*logeval(2)*mono(14) + logeval(2)*(8 + 40._dp/3._dp*mono(15) - 16._dp/3._dp* &
     & mono(16))) + mono(1)*(mono(1)*(4*logeval(2)*mono(14) - 15*logeval(3)*mono(14)) + logeval(3)*(15*mono(14) + 4* &
     & mono(2)*mono(14)) + mono(14)*(20._dp/3._dp*logeval(2)*mono(14) + logeval(2)*(-12 - 20._dp/3._dp*mono(15) + &
     &  8._dp/3._dp*mono(16))))) + inv(4)*(LL*mono(1)*(-8 + 16*mono(1) - 16._dp/3._dp*mono(2) + 32._dp/3._dp* &
     & mono(14) - 32._dp/3._dp*mono(15) + 80._dp/9._dp*mono(16) + 8*mono(28) - 16._dp/3._dp*mono(29) + 32._dp/9._dp* &
     & mono(30)) + mono(1)*(8 + (-16 - 32*logeval(3))*mono(1) + 80._dp/9._dp*mono(2) - 655._dp/18._dp*mono(14) + &
     &  991._dp/18._dp*mono(15) - 608._dp/27._dp*mono(16) - 239._dp/18._dp*mono(28) + 53._dp/6._dp*mono(29) - 8._dp/ &
     & 27._dp*mono(30) + logeval(3)*(16 + 32._dp/3._dp*mono(2) - 64._dp/3._dp*mono(14) + 64._dp/3._dp*mono(15) - &
     &  160._dp/9._dp*mono(16) - 16*mono(28) + 32._dp/3._dp*mono(29) - 64._dp/9._dp*mono(30))) + inv(4)*((-64._dp/ &
     & 3._dp*g3eval(15) + 64._dp/3._dp*g3eval(16))*mono(2)*mono(14)**2 + mono(14)**2*((-16*g3eval(15) + 16* &
     & g3eval(16))*mono(14) + g3eval(15)*(-32 + 16._dp/3._dp*mono(15) - 16._dp/3._dp*mono(28)) + g3eval(16)*(32 - &
     &  16._dp/3._dp*mono(15) + 16._dp/3._dp*mono(28))) + mono(1)*((48*g3eval(15) - 48*g3eval(16))*mono(1)*mono(14) + &
     &  (-64._dp/3._dp*g3eval(15) + 64._dp/3._dp*g3eval(16))*mono(2)*mono(14) + mono(14)*((32*g3eval(15) - 32* &
     & g3eval(16))*mono(14) + g3eval(15)*(-32 + 16._dp/3._dp*mono(15) - 16._dp/3._dp*mono(28)) + g3eval(16)*(32 - &
     &  16._dp/3._dp*mono(15) + 16._dp/3._dp*mono(28)))) + LL*(g2eval(4)*(-32._dp/3._dp*mono(2)*mono(14)**2 + &
     &  mono(14)**2*(-16 - 8*mono(14) + 8._dp/3._dp*mono(15) - 8._dp/3._dp*mono(28))) + mono(1)*(24*g2eval(4)* &
     & mono(1)*mono(14) + g2eval(4)*(-32._dp/3._dp*mono(2)*mono(14) + mono(14)*(-16 + 16*mono(14) + 8._dp/3._dp* &
     & mono(15) - 8._dp/3._dp*mono(28)))) + logeval(6)*(-6*mono(1)*mono(14) + 14*mono(2)*mono(14) - 8*mono(3)* &
     & mono(14) + mono(14)*(-16*mono(14) + 36*mono(15) - 28*mono(16) + 16._dp/3._dp*mono(17) - 8*mono(28) + 10* &
     & mono(29) - 10*mono(30) + 8._dp/3._dp*mono(31) - 8._dp/3._dp*mono(42))) + logeval(5)*(11*mono(1)*mono(14) - 19* &
     & mono(2)*mono(14) + 28._dp/3._dp*mono(3)*mono(14) + mono(14)*(16*mono(14) - 26*mono(15) + 18*mono(16) - 8._dp/ &
     & 3._dp*mono(17) + 8*mono(28) - 5*mono(29) + 5*mono(30) - 4._dp/3._dp*mono(31) + 8._dp/3._dp*mono(42)))) + &
     &  inv(7)*(8*g2eval(4)*mono(1) + logeval(5)*(134._dp/3._dp*mono(1)*mono(14) - 194._dp/3._dp*mono(2)*mono(14) + &
     &  248._dp/9._dp*mono(3)*mono(14) + mono(14)*(-8 + 55._dp/3._dp*mono(14) + 71._dp/3._dp*mono(15) - 119* &
     & mono(16) + 319._dp/3._dp*mono(17) - 248._dp/9._dp*mono(18) + 230._dp/3._dp*mono(28) - 184*mono(29) + 548._dp/ &
     & 3._dp*mono(30) - 718._dp/9._dp*mono(31) + 112._dp/9._dp*mono(32) + 205._dp/9._dp*mono(42) - 23*mono(43) + 13* &
     & mono(44) - 43._dp/9._dp*mono(45) + 8._dp/9._dp*mono(46) + 104._dp/9._dp*mono(56) - 148._dp/9._dp*mono(57) + &
     &  32._dp/3._dp*mono(58) - 8._dp/3._dp*mono(59))) + g2eval(4)*(-16*mono(2) + 16._dp/3._dp*mono(3) + 8*mono(14) - &
     &  94._dp/3._dp*mono(15) + 58._dp/3._dp*mono(16) - 40._dp/9._dp*mono(17) - 16._dp/3._dp*mono(18) - 55._dp/3._dp* &
     & mono(28) - 143._dp/3._dp*mono(29) + 127*mono(30) - 1085._dp/9._dp*mono(31) + 280._dp/9._dp*mono(32) - 230._dp/ &
     & 3._dp*mono(42) + 416._dp/3._dp*mono(43) - 380._dp/3._dp*mono(44) + 106._dp/3._dp*mono(45) - 205._dp/9._dp* &
     & mono(56) + 7*mono(57) + 17._dp/3._dp*mono(58) - 23._dp/3._dp*mono(59) + 8._dp/3._dp*mono(60) - 104._dp/9._dp* &
     & mono(69) + 148._dp/9._dp*mono(70) - 32._dp/3._dp*mono(71) + 8._dp/3._dp*mono(72)) + logeval(6)*(-8*mono(1) + &
     &  16*mono(2) - 16._dp/3._dp*mono(3) + 8*mono(14) - 58*mono(15) + 110*mono(16) - 152._dp/3._dp*mono(17) + &
     &  16._dp/3._dp*mono(18) - 55._dp/3._dp*mono(28) + 1._dp/3._dp*mono(29) + 111*mono(30) - 829._dp/9._dp* &
     & mono(31) + 24*mono(32) - 230._dp/3._dp*mono(42) + 688._dp/3._dp*mono(43) - 716._dp/3._dp*mono(44) + 1118._dp/ &
     & 9._dp*mono(45) - 224._dp/9._dp*mono(46) - 205._dp/9._dp*mono(56) + 39*mono(57) - 95._dp/3._dp*mono(58) + &
     &  155._dp/9._dp*mono(59) - 40._dp/9._dp*mono(60) - 104._dp/9._dp*mono(69) + 148._dp/9._dp*mono(70) - 32._dp/ &
     & 3._dp*mono(71) + 8._dp/3._dp*mono(72))) + inv(4)*(-9*g3eval(18)*mono(1)*mono(14) + 17*g3eval(18)*mono(2)* &
     & mono(14) - 28._dp/3._dp*g3eval(18)*mono(3)*mono(14) + mono(14)*(-8*g3eval(18)*mono(14) + g3eval(18)* &
     & (mono(15) + 23*mono(16) - 88._dp/3._dp*mono(17) + 8*mono(18) - 12*mono(28) + 29*mono(29) - 37*mono(30) + 12* &
     & mono(31) + 8._dp/3._dp*mono(42) - 13*mono(43) + 5*mono(44) - 4._dp/3._dp*mono(56))) + zeta2*(8 - 16*mono(1) + &
     &  8*mono(2) + 36*mono(14) - 92*mono(15) + 72*mono(16) - 16*mono(17) + 4._dp/3._dp*mono(28) - 12*mono(29) - 16* &
     & mono(30) + 40*mono(31) - 16*mono(32) - 44*mono(42) + 60*mono(43) - 24*mono(44) - 36*mono(56) + 60*mono(57) - &
     &  40*mono(58) + 8*mono(59) - 8._dp/3._dp*mono(69)) + g3eval(5)*(4 - 8*mono(1) + 4*mono(2) - 16*mono(14) + 42* &
     & mono(15) - 38*mono(16) + 12*mono(17) - 100._dp/3._dp*mono(28) + 74*mono(29) - 38*mono(30) - 8*mono(31) + 8* &
     & mono(32) - 16*mono(42) + 54*mono(43) - 42*mono(44) + 12*mono(45) + 8*mono(56) - 2*mono(57) + 2*mono(58) + &
     &  8._dp/3._dp*mono(69)) + g3eval(19)*(-8 + 16*mono(1) - 8*mono(2) - 40._dp/3._dp*mono(14) + 46*mono(15) - 46* &
     & mono(16) + 16*mono(17) + 104._dp/3._dp*mono(28) - 34*mono(29) - 22*mono(30) + 48*mono(31) - 16*mono(32) + 80* &
     & mono(42) - 162*mono(43) + 138*mono(44) - 40*mono(45) + 112._dp/3._dp*mono(56) - 54*mono(57) + 38*mono(58) - &
     &  32._dp/3._dp*mono(59) + 40._dp/3._dp*mono(69) - 20*mono(70) + 12*mono(71) - 8._dp/3._dp*mono(72)) + &
     &  g3eval(20)*(4 - 8*mono(1) + 4*mono(2) + 20._dp/3._dp*mono(14) - 23*mono(15) + 23*mono(16) - 8*mono(17) - &
     &  52._dp/3._dp*mono(28) + 17*mono(29) + 11*mono(30) - 24*mono(31) + 8*mono(32) - 40*mono(42) + 81*mono(43) - &
     &  69*mono(44) + 20*mono(45) - 56._dp/3._dp*mono(56) + 27*mono(57) - 19*mono(58) + 16._dp/3._dp*mono(59) - &
     &  20._dp/3._dp*mono(69) + 10*mono(70) - 6*mono(71) + 4._dp/3._dp*mono(72)) + logeval(6)*(23*g2eval(4)*mono(1)* &
     & mono(14) + g2eval(4)*(-31*mono(2)*mono(14) + 12*mono(3)*mono(14) + mono(14)*(24*mono(14) + mono(15) - 9* &
     & mono(16) - 8*mono(17) + 8*mono(18) + 36*mono(28) - 3*mono(29) - 21*mono(30) + 12*mono(31) + 24*mono(42) - 13* &
     & mono(43) + 5*mono(44) + 4*mono(56))) + logeval(6)*(2 - 4*mono(1) + 2*mono(2) - 8*mono(14) + 24*mono(15) - 26* &
     & mono(16) + 10*mono(17) - 14._dp/3._dp*mono(28) + 11*mono(29) + 3*mono(30) - 44._dp/3._dp*mono(31) + 8* &
     & mono(32) + 10*mono(42) - 3*mono(43) - 3*mono(44) + 4*mono(45) + 16*mono(56) - 19*mono(57) + 15*mono(58) - 4* &
     & mono(59) + 10._dp/3._dp*mono(69) - mono(70) + mono(71) - 2._dp/3._dp*mono(72))) + g2eval(5)*(logeval(5)*(-4 + &
     &  8*mono(1) - 4*mono(2) - 20._dp/3._dp*mono(14) + 23*mono(15) - 23*mono(16) + 8*mono(17) + 52._dp/3._dp* &
     & mono(28) - 17*mono(29) - 11*mono(30) + 24*mono(31) - 8*mono(32) + 40*mono(42) - 81*mono(43) + 69*mono(44) - &
     &  20*mono(45) + 56._dp/3._dp*mono(56) - 27*mono(57) + 19*mono(58) - 16._dp/3._dp*mono(59) + 20._dp/3._dp* &
     & mono(69) - 10*mono(70) + 6*mono(71) - 4._dp/3._dp*mono(72)) + logeval(6)*(4 - 8*mono(1) + 4*mono(2) + 20._dp/ &
     & 3._dp*mono(14) - 23*mono(15) + 23*mono(16) - 8*mono(17) - 52._dp/3._dp*mono(28) + 17*mono(29) + 11*mono(30) - &
     &  24*mono(31) + 8*mono(32) - 40*mono(42) + 81*mono(43) - 69*mono(44) + 20*mono(45) - 56._dp/3._dp*mono(56) + &
     &  27*mono(57) - 19*mono(58) + 16._dp/3._dp*mono(59) - 20._dp/3._dp*mono(69) + 10*mono(70) - 6*mono(71) + 4._dp/ &
     & 3._dp*mono(72))) + logeval(5)*(-7*g2eval(4)*mono(1)*mono(14) + g2eval(4)*(7*mono(2)*mono(14) - 4._dp/3._dp* &
     & mono(3)*mono(14) + mono(14)*(-8*mono(14) - mono(15) - 7*mono(16) + 56._dp/3._dp*mono(17) - 8*mono(18) - 12* &
     & mono(28) - 13*mono(29) + 29*mono(30) - 12*mono(31) - 40._dp/3._dp*mono(42) + 13*mono(43) - 5*mono(44) - 4._dp/ &
     & 3._dp*mono(56))) + logeval(5)*(-11._dp/2._dp*mono(1)*mono(14) + 19._dp/2._dp*mono(2)*mono(14) - 14._dp/3._dp* &
     & mono(3)*mono(14) + mono(14)*(-4*mono(14) - 7._dp/2._dp*mono(15) + 31._dp/2._dp*mono(16) - 46._dp/3._dp* &
     & mono(17) + 4*mono(18) - 6*mono(28) + 17._dp/2._dp*mono(29) - 25._dp/2._dp*mono(30) + 4*mono(31) + 4._dp/3._dp* &
     & mono(42) - 21._dp/2._dp*mono(43) + 13._dp/2._dp*mono(44) - 2*mono(45) - 2._dp/3._dp*mono(56) - mono(57) + &
     &  mono(58) - 2._dp/3._dp*mono(59))) + logeval(6)*(-4 + 8*mono(1) - 4*mono(2) + 16*mono(14) - 42*mono(15) + 38* &
     & mono(16) - 12*mono(17) + 76._dp/3._dp*mono(28) - 52*mono(29) + 8*mono(30) + 32*mono(31) - 16*mono(32) + 4* &
     & mono(42) - 40*mono(43) + 44*mono(44) - 16*mono(45) - 64._dp/3._dp*mono(56) + 28*mono(57) - 20*mono(58) + &
     &  16._dp/3._dp*mono(59) - 4*mono(69) + 2*mono(70) - 2*mono(71) + 4._dp/3._dp*mono(72))))))))

    c3_S_nnlo_C_ps(3,:) = Cf_col*(LL*(LL*tr_col*inv(4)*(logeval(1)*(2 - mono(1)) + inv(2)*mono(1)*(-5._dp/2._dp + 5._dp/2._dp*mono(1) - 2._dp/ &
     & 3._dp*mono(2))) + tr_col*(g3eval(6)*inv(4)*(-8 + 4*mono(1)) + inv(4)*(inv(2)*mono(1)*(-10*logeval(3)*mono(1) + &
     &  logeval(3)*(10 + 8._dp/3._dp*mono(2))) + inv(4)*(g3eval(5)*(-8 + 4*mono(1) - 4*mono(14)) + logeval(6)**2*(- &
     & 4 + 2*mono(1) - 2*mono(14)) + g3eval(10)*(8 - 4*mono(1) + 4*mono(14)) + logeval(5)*logeval(6)*(8 - 4*mono(1) + &
     &  4*mono(14)) + zeta2*(-4*mono(14) + 4*mono(1)*mono(14)) + logeval(1)*(logeval(6)*(-4*mono(14) + 4*mono(1)* &
     & mono(14)) + logeval(1)*(2 - mono(1) + 4*mono(14) - 3*mono(15)) + logeval(5)*(-4 + 2*mono(1) - 2*mono(15))) + &
     &  inv(2)*mono(1)*(26._dp/3._dp - 38._dp/3._dp*mono(1) + 56._dp/9._dp*mono(2) + 6*mono(14) - 22._dp/3._dp* &
     & mono(15) + 32._dp/9._dp*mono(16)) + inv(4)*(logeval(1)*(-26._dp/3._dp + 31._dp/3._dp*mono(1) - 8._dp/3._dp* &
     & mono(2) - 74._dp/3._dp*mono(14) + 100._dp/3._dp*mono(15) - 32._dp/3._dp*mono(16) - 40._dp/3._dp*mono(28) + &
     &  53._dp/3._dp*mono(29) - 16._dp/3._dp*mono(30)) + inv(2)*(mono(1)*(10*g2eval(4)*mono(1) + g2eval(4)*(-10 - &
     &  8._dp/3._dp*mono(2) + 14._dp/3._dp*mono(15) - 8._dp/3._dp*mono(28))) + g2eval(4)*(-8._dp/3._dp*mono(2)* &
     & mono(14) + mono(14)*(-10 - 10*mono(14) + 14._dp/3._dp*mono(15) - 8._dp/3._dp*mono(28))) + logeval(6)*(20* &
     & mono(1)*mono(14) - 18*mono(2)*mono(14) + 16._dp/3._dp*mono(3)*mono(14) + mono(14)*(-10 - 10*mono(14) + 12* &
     & mono(15) - 10*mono(16) + 8._dp/3._dp*mono(17) - 8._dp/3._dp*mono(28))) + logeval(5)*(5*mono(1) - 5*mono(2) + &
     &  4._dp/3._dp*mono(3) + 10*mono(14) - 10*mono(15) + 8*mono(16) - 8._dp/3._dp*mono(17) + 10*mono(28) - 7* &
     & mono(29) + 5*mono(30) - 4._dp/3._dp*mono(31) + 8._dp/3._dp*mono(42)))))))) + tr_col*(g3eval(6)*inv(4)*(logeval(6)* &
     & (12 - 6*mono(1)) + logeval(5)*(-4 + 2*mono(1)) + logeval(1)*(-12 + 6*mono(1)) + inv(2)*inv(4)**2*(-52._dp/ &
     & 3._dp + 23*mono(1) - 11*mono(2) + 4._dp/3._dp*mono(3) - 148._dp/3._dp*mono(14) + 86*mono(15) - 58*mono(16) + &
     &  40._dp/3._dp*mono(17) - 80._dp/3._dp*mono(28) + 47*mono(29) - 31*mono(30) + 20._dp/3._dp*mono(31))) + inv(4)* &
     & (g4eval(19)*(16 - 8*mono(1)) + g4eval(16)*(8 - 4*mono(1)) + g3eval(10)*logeval(5)*(4 - 2*mono(1)) + g4eval(9)* &
     & (-4 + 2*mono(1)) + g4eval(20)*(-4 + 2*mono(1)) + inv(2)*(16._dp/3._dp*g3eval(4)*mono(14) + 4._dp/3._dp* &
     & g3eval(4)*mono(2)*mono(14) + logeval(1)*(-16._dp/3._dp*logeval(2)*mono(14) - 4._dp/3._dp*logeval(2)*mono(2)* &
     & mono(14) + mono(1)*(logeval(3)*(15 + 4*mono(2)) - 4._dp/3._dp*logeval(2)*mono(2)*mono(14) + mono(1)*(-15* &
     & logeval(3) + 16._dp/3._dp*logeval(2)*mono(14)))) + logeval(5)*mono(1)*(-5*logeval(3)*mono(1) + logeval(3)*(5 + &
     &  4._dp/3._dp*mono(2) + 2*mono(15) - 2._dp/3._dp*mono(16))) + logeval(6)*mono(1)*(15*logeval(3)*mono(1) + &
     &  logeval(3)*(-15 - 4*mono(2) - 2*mono(15) + 2._dp/3._dp*mono(16))) + mono(1)*(logeval(3)**2*(-10 - 8._dp/ &
     & 3._dp*mono(2)) + 4._dp/3._dp*g3eval(4)*mono(2)*mono(14) + mono(1)*(-5*g3eval(12) + 10*logeval(3)**2 - 16._dp/ &
     & 3._dp*g3eval(4)*mono(14)) + g3eval(12)*(5 + 4._dp/3._dp*mono(2) - 2*mono(15) + 2._dp/3._dp*mono(16)))) + &
     &  inv(4)*(g4eval(25)*(-16 + 8*mono(1) - 8*mono(14)) + zeta3*(-8 + 4*mono(1) - 4*mono(14)) + g4eval(14)*(16 - 8* &
     & mono(1) + 8*mono(14)) + g4eval(24)*(16 - 8*mono(1) + 8*mono(14)) + g3eval(5)*(logeval(1)*(-8 + 4*mono(1) - 4* &
     & mono(14)) + logeval(6)*(12 - 6*mono(1) + 8*mono(14) - 2*mono(15))) + g4eval(22)*(-8 + 4*mono(1) - 4* &
     & mono(15)) + g4eval(13)*(4 - 2*mono(1) + 2*mono(15)) + g4eval(23)*(4 - 2*mono(1) + 2*mono(15)) + g4eval(26)* &
     & (4 - 2*mono(1) + 2*mono(15)) + g3eval(9)*logeval(6)*(4 - 2*mono(1) + 2*mono(15)) + g3eval(10)*logeval(6)*(- &
     & 12 + 6*mono(1) - 8*mono(14) + 2*mono(15)) + logeval(5)*(g3eval(9)*(-4 + 2*mono(1) - 2*mono(15)) + logeval(5)* &
     & logeval(6)*(-2 + mono(1) - mono(15)) + logeval(6)**2*(-8 + 4*mono(1) - 6*mono(14) + 2*mono(15))) + logeval(6)* &
     & (zeta2*(-8 + 4*mono(1) - 4*mono(15)) + logeval(6)**2*(4 - 2*mono(1) + 8._dp/3._dp*mono(14) - 2._dp/3._dp* &
     & mono(15))) + logeval(1)*(zeta2*(-8*mono(14) + 8*mono(1)*mono(14)) + logeval(6)**2*(-4 + 2*mono(1) - 2* &
     & mono(15)) + logeval(5)*(logeval(6)*(8 - 4*mono(1) + 4*mono(14)) + logeval(5)*(2 - mono(1) + mono(15))) + &
     &  logeval(1)*(logeval(6)*(-4*mono(14) + 4*mono(1)*mono(14)) + logeval(5)*(-2 + mono(1) - mono(15)) + &
     &  logeval(1)*(1._dp/3._dp - 1._dp/6._dp*mono(1) + 5._dp/3._dp*mono(14) - 3._dp/2._dp*mono(15)))) + inv(2)* &
     & mono(1)*(-211._dp/18._dp + (307._dp/18._dp + 76._dp/3._dp*logeval(3))*mono(1) - 200._dp/27._dp*mono(2) - &
     &  11._dp/18._dp*mono(14) - 31._dp/6._dp*mono(15) + 100._dp/27._dp*mono(16) + logeval(3)*(-52._dp/3._dp - &
     &  112._dp/9._dp*mono(2) - 12*mono(14) + 44._dp/3._dp*mono(15) - 64._dp/9._dp*mono(16))) + inv(4)*(g3eval(10)*(- &
     & 52._dp/3._dp + 62._dp/3._dp*mono(1) - 16._dp/3._dp*mono(2) - 88._dp/3._dp*mono(14) + 104._dp/3._dp*mono(15) - &
     &  28._dp/3._dp*mono(16) - 32._dp/3._dp*mono(28) + 34._dp/3._dp*mono(29) - 8._dp/3._dp*mono(30)) + g3eval(5)* &
     & inv(2)*(-10 + 24*mono(1) - 18*mono(2) + 4*mono(3) - 22._dp/3._dp*mono(14) + 22*mono(15) - 14*mono(16) + 2* &
     & mono(17) + 10._dp/3._dp*mono(28) + 4*mono(29) - 2*mono(30) + 8._dp/3._dp*mono(42)) + logeval(1)*(logeval(6)* &
     & (mono(14)*(20 + 16*mono(14) - 8*mono(15)) + mono(1)*(12*mono(1)*mono(14) + mono(14)*(-32 - 16*mono(14) + 8* &
     & mono(15)))) + logeval(1)*(-13._dp/6._dp + 31._dp/12._dp*mono(1) - 2._dp/3._dp*mono(2) - 43._dp/3._dp* &
     & mono(14) + 127._dp/6._dp*mono(15) - 22._dp/3._dp*mono(16) - 61._dp/6._dp*mono(28) + 175._dp/12._dp*mono(29) - &
     &  14._dp/3._dp*mono(30)) + logeval(5)*(26._dp/3._dp - 31._dp/3._dp*mono(1) + 8._dp/3._dp*mono(2) + 14._dp/ &
     & 3._dp*mono(14) - 4._dp/3._dp*mono(15) - 4._dp/3._dp*mono(16) - 8._dp/3._dp*mono(28) + 19._dp/3._dp*mono(29) - &
     &  8._dp/3._dp*mono(30)) + inv(7)*(-110._dp/9._dp + 145._dp/9._dp*mono(1) - 56._dp/9._dp*mono(2) - 520._dp/ &
     & 9._dp*mono(14) + 916._dp/9._dp*mono(15) - 515._dp/9._dp*mono(16) + 56._dp/9._dp*mono(17) - 224._dp/3._dp* &
     & mono(28) + 161*mono(29) - 120*mono(30) + 80._dp/3._dp*mono(31) - 18*mono(42) + 42*mono(43) - 107._dp/3._dp* &
     & mono(44) + 28._dp/3._dp*mono(45))) + inv(2)*(g3eval(15)*(-16._dp/3._dp*mono(2)*mono(14) + mono(14)*(-20 - 20* &
     & mono(14) + 28._dp/3._dp*mono(15) - 16._dp/3._dp*mono(28))) + zeta2*(52*mono(1)*mono(14) - 44*mono(2)* &
     & mono(14) + 12*mono(3)*mono(14) + mono(14)*(-68._dp/3._dp - 64._dp/3._dp*mono(14) + 40*mono(15) - 32*mono(16) + &
     &  8*mono(17) - 8._dp/3._dp*mono(28))) + mono(1)*(-5*g3eval(18) + (20*g3eval(15) - 20*g3eval(16))*mono(1) + &
     &  g3eval(15)*(-20 - 16._dp/3._dp*mono(2) + 28._dp/3._dp*mono(15) - 16._dp/3._dp*mono(28)) + g3eval(16)*(20 + &
     &  16._dp/3._dp*mono(2) - 28._dp/3._dp*mono(15) + 16._dp/3._dp*mono(28))) + g3eval(16)*(16._dp/3._dp*mono(2)* &
     & mono(14) + mono(14)*(20 + 20*mono(14) - 28._dp/3._dp*mono(15) + 16._dp/3._dp*mono(28))) + g3eval(18)*(5* &
     & mono(2) - 4._dp/3._dp*mono(3) - 6*mono(14) + 4*mono(15) - 4*mono(16) + 2*mono(17) - 4*mono(28) - mono(29) + &
     &  mono(30) - 4._dp/3._dp*mono(42)) + g3eval(20)*(-22._dp/3._dp + 9*mono(1) - 3*mono(2) - 22*mono(14) + 32* &
     & mono(15) - 18*mono(16) + 4*mono(17) - 14*mono(28) + 13*mono(29) - 3*mono(30) - 8._dp/3._dp*mono(42) + 2* &
     & mono(44) - 2._dp/3._dp*mono(45)) + g2eval(5)*logeval(6)*(-22._dp/3._dp + 9*mono(1) - 3*mono(2) - 22*mono(14) + &
     &  32*mono(15) - 18*mono(16) + 4*mono(17) - 14*mono(28) + 13*mono(29) - 3*mono(30) - 8._dp/3._dp*mono(42) + 2* &
     & mono(44) - 2._dp/3._dp*mono(45)) + g3eval(19)*(44._dp/3._dp - 18*mono(1) + 6*mono(2) + 44*mono(14) - 64* &
     & mono(15) + 36*mono(16) - 8*mono(17) + 28*mono(28) - 26*mono(29) + 6*mono(30) + 16._dp/3._dp*mono(42) - 4* &
     & mono(44) + 4._dp/3._dp*mono(45)) + logeval(6)*(15*g2eval(4)*mono(1) + g2eval(4)*(-15*mono(2) + 4*mono(3) + 14* &
     & mono(14) + 4*mono(15) - 8*mono(16) + 2*mono(17) + 16*mono(28) - 5*mono(29) + mono(30) + 4*mono(42)) + &
     &  logeval(6)*(-5 + 12*mono(1) - 9*mono(2) + 2*mono(3) + 10._dp/3._dp*mono(14) - 2*mono(15) + 3*mono(16) - &
     &  5._dp/3._dp*mono(17) + 29._dp/3._dp*mono(28) - 8*mono(29) + 5*mono(30) - 4._dp/3._dp*mono(31) + 10._dp/3._dp* &
     & mono(42) - mono(44) + 1._dp/3._dp*mono(45))) + logeval(5)*(-5*g2eval(4)*mono(1) + g2eval(4)*(5*mono(2) - &
     &  4._dp/3._dp*mono(3) - 4*mono(14) - 4*mono(15) + 6*mono(16) - 2*mono(17) - 6*mono(28) + 3*mono(29) - &
     &  mono(30) - 4._dp/3._dp*mono(42)) + logeval(6)*(10 - 24*mono(1) + 18*mono(2) - 4*mono(3) + 10._dp/3._dp* &
     & mono(14) - 16*mono(15) + 12*mono(16) - 2*mono(17) - 28._dp/3._dp*mono(28) + 4*mono(29) - 4*mono(42) + 2* &
     & mono(44) - 2._dp/3._dp*mono(45)) + logeval(5)*(-5._dp/2._dp*mono(1) + 5._dp/2._dp*mono(2) - 2._dp/3._dp* &
     & mono(3) - 3*mono(14) + 2*mono(15) - 3*mono(16) + 4._dp/3._dp*mono(17) - 2*mono(28) - 1._dp/2._dp*mono(29) - &
     &  3._dp/2._dp*mono(30) + 2._dp/3._dp*mono(31) - 2._dp/3._dp*mono(42) - mono(44) + 1._dp/3._dp*mono(45)) + &
     &  g2eval(5)*(22._dp/3._dp - 9*mono(1) + 3*mono(2) + 22*mono(14) - 32*mono(15) + 18*mono(16) - 4*mono(17) + 14* &
     & mono(28) - 13*mono(29) + 3*mono(30) + 8._dp/3._dp*mono(42) - 2*mono(44) + 2._dp/3._dp*mono(45))) + inv(7)*(- &
     & 52._dp/3._dp*g2eval(4)*mono(1) + logeval(6)*(133._dp/3._dp*mono(1)*mono(14) - 53*mono(2)*mono(14) + 185._dp/ &
     & 9._dp*mono(3)*mono(14) + mono(14)*(-49._dp/3._dp - 40*mono(14) + 328._dp/3._dp*mono(15) - 488._dp/3._dp* &
     & mono(16) + 896._dp/9._dp*mono(17) - 176._dp/9._dp*mono(18) - 169._dp/9._dp*mono(28) + 55._dp/3._dp*mono(29) - &
     &  113._dp/3._dp*mono(30) + 299._dp/9._dp*mono(31) - 76._dp/9._dp*mono(32) - 56._dp/9._dp*mono(42) - 20._dp/ &
     & 9._dp*mono(43) + 16._dp/3._dp*mono(44) - 4._dp/3._dp*mono(45))) + g2eval(4)*(76._dp/3._dp*mono(2) - 112._dp/ &
     & 9._dp*mono(3) - 49._dp/3._dp*mono(14) - 59._dp/3._dp*mono(15) + 55*mono(16) - 443._dp/9._dp*mono(17) + &
     &  112._dp/9._dp*mono(18) - 40*mono(28) + 116._dp/3._dp*mono(29) - 116._dp/3._dp*mono(30) + 40._dp/3._dp* &
     & mono(31) - 169._dp/9._dp*mono(42) - 17._dp/3._dp*mono(43) + 11._dp/3._dp*mono(44) + 13._dp/3._dp*mono(45) - &
     &  4._dp/3._dp*mono(46) - 56._dp/9._dp*mono(56) - 20._dp/9._dp*mono(57) + 16._dp/3._dp*mono(58) - 4._dp/3._dp* &
     & mono(59)) + logeval(5)*(26._dp/3._dp*mono(1) - 38._dp/3._dp*mono(2) + 56._dp/9._dp*mono(3) + 49._dp/3._dp* &
     & mono(14) - 37._dp/3._dp*mono(15) - mono(16) + 43._dp/3._dp*mono(17) - 56._dp/9._dp*mono(18) + 40*mono(28) - &
     &  74*mono(29) + 302._dp/3._dp*mono(30) - 508._dp/9._dp*mono(31) + 88._dp/9._dp*mono(32) + 169._dp/9._dp* &
     & mono(42) - 19._dp/3._dp*mono(43) + 17*mono(44) - 169._dp/9._dp*mono(45) + 44._dp/9._dp*mono(46) + 56._dp/ &
     & 9._dp*mono(56) + 20._dp/9._dp*mono(57) - 16._dp/3._dp*mono(58) + 4._dp/3._dp*mono(59)))))))))

  end subroutine ci_q_1_nnlo_ps_C

  ! note this is just C, Cb contribution is {1,1,-1} as usual

  subroutine ci_g_1_nnlo(nmur,nn_f,nn_h,ndoubl,LL,GPLs,c2_g_nnlo_C,cL_g_nnlo_C,c3_g_nnlo_C)
    real(dp), intent(in) :: LL(nmur),GPLs(nGPLs)
    integer, intent(in) :: nmur,ndoubl 
    real(dp) :: mono(154),inv(9),sqrteval(3),logeval(6)
    real(dp) :: g2eval(6),g3eval(21),g4eval(48),g5eval(4)
    real(dp) :: mastsqrt(5)
    real(dp), intent(out) :: c2_g_nnlo_C(3,nmur),cL_g_nnlo_C(3,nmur),c3_g_nnlo_C(3,nmur)
    real(dp), intent(in) :: nn_f,nn_h

    call unpack_GPL_1(GPLs, g2eval, g3eval, g4eval, g5eval, mono, inv, sqrteval, logeval, mastsqrt)  

    ! g -> C 
    c2_g_nnlo_C(1,:) = zero
    cL_g_nnlo_C(1,:) = zero
    c3_g_nnlo_C(1,:) = zero

    c2_g_nnlo_C(2,:) = zero
    cL_g_nnlo_C(2,:) = zero
    c3_g_nnlo_C(2,:) = zero

    c2_g_nnlo_C(3,:) = nn_h*(logeval(3)*logeval(5)*(1._dp/3._dp - 2._dp/3._dp*mono(1) + 2._dp/3._dp*mono(2)) + inv(4)**2*(logeval(5)* &
     & mono(1)*(8._dp/3._dp*inv(5)*mono(1) + inv(5)*(-1._dp/3._dp - 8._dp/3._dp*mono(2) + 2*mono(14) - 10._dp/3._dp* &
     & mono(15) + 2._dp/3._dp*mono(16) - mono(28) + 4._dp/3._dp*mono(29) - 2._dp/3._dp*mono(30) + 2._dp/3._dp* &
     & mono(42) - 2._dp/3._dp*mono(43))) + inv(4)*(g2eval(4)*logeval(5)*(mono(14)*(-2 + 2*mono(14)) + mono(1)*(-4* &
     & mono(1)*mono(14) + (6 - 2*mono(14))*mono(14))) + logeval(1)*logeval(5)*(-1._dp/3._dp + 2._dp/3._dp*mono(1) - &
     &  2._dp/3._dp*mono(2) + mono(14) - 4*mono(15) + 2*mono(16) - 3*mono(28) + 4*mono(29) - 2*mono(30) - 1._dp/ &
     & 3._dp*mono(42) + 2._dp/3._dp*mono(43) - 2._dp/3._dp*mono(44)) + logeval(5)*(logeval(5)*(-1._dp/6._dp + 1._dp/ &
     & 3._dp*mono(1) - 1._dp/3._dp*mono(2) + 3._dp/2._dp*mono(14) - 5*mono(15) + 3*mono(16) - 5._dp/2._dp*mono(28) + &
     &  3*mono(29) - mono(30) - 1._dp/6._dp*mono(42) + 1._dp/3._dp*mono(43) - 1._dp/3._dp*mono(44)) + logeval(6)* &
     & (1._dp/3._dp - 2._dp/3._dp*mono(1) + 2._dp/3._dp*mono(2) - mono(14) + 4*mono(15) - 2*mono(16) + 3*mono(28) - &
     &  4*mono(29) + 2*mono(30) + 1._dp/3._dp*mono(42) - 2._dp/3._dp*mono(43) + 2._dp/3._dp*mono(44)))))) + LL*(LL* &
     & (nn_h*(1._dp/6._dp - 1._dp/3._dp*mono(1) + 1._dp/3._dp*mono(2)) + Ca_col*(logeval(1)*(5._dp/2._dp - 2*mono(1)) + &
     &  logeval(3)*(1._dp/2._dp - mono(1) + mono(2)) + inv(2)*mono(1)*(-7._dp/2._dp + 23._dp/4._dp*mono(1) - 31._dp/ &
     & 12._dp*mono(2)))) + Ca_col*zeta2*inv(4)**3*(-6 - 6*mono(14) + 12*mono(15) + 18*mono(28) - 12*mono(29) - 6* &
     & mono(42) - 4*mono(43) + mono(1)*(2 + 4*mono(1) + 6*mono(14) - 12*mono(15) - 18*mono(28) + 12*mono(29) + 6* &
     & mono(42) + 4*mono(43))) + nn_h*(logeval(3)*(-1._dp/3._dp + 2._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2)) + inv(4)** &
     & 2*(mono(1)*(-8._dp/3._dp*inv(5)*mono(1) + inv(5)*(1._dp/3._dp + 8._dp/3._dp*mono(2) - 2*mono(14) + 10._dp/ &
     & 3._dp*mono(15) - 2._dp/3._dp*mono(16) + mono(28) - 4._dp/3._dp*mono(29) + 2._dp/3._dp*mono(30) - 2._dp/3._dp* &
     & mono(42) + 2._dp/3._dp*mono(43))) + inv(4)*(logeval(5)*(mono(14)*(-2 + 2*mono(14)) + mono(1)*(-4*mono(1)* &
     & mono(14) + (6 - 2*mono(14))*mono(14))) + g2eval(4)*((2 - 2*mono(14))*mono(14) + mono(1)*(4*mono(1)*mono(14) + &
     &  mono(14)*(-6 + 2*mono(14)))) + logeval(6)*(-1._dp/3._dp + 2._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2) + &
     &  mono(14) - 4*mono(15) + 2*mono(16) - 3*mono(28) + 4*mono(29) - 2*mono(30) - 1._dp/3._dp*mono(42) + 2._dp/ &
     & 3._dp*mono(43) - 2._dp/3._dp*mono(44)) + logeval(1)*(1._dp/3._dp - 2._dp/3._dp*mono(1) + 2._dp/3._dp*mono(2) - &
     &  mono(14) + 4*mono(15) - 2*mono(16) + 3*mono(28) - 4*mono(29) + 2*mono(30) + 1._dp/3._dp*mono(42) - 2._dp/ &
     & 3._dp*mono(43) + 2._dp/3._dp*mono(44))))) + Ca_col*(g3eval(4)*(-5 + 6*mono(1) - 2*mono(2)) + logeval(3)* &
     & (logeval(6)*(-2 + 4*mono(1) - 4*mono(2)) + logeval(3)*(-3._dp/2._dp + 3*mono(1) - 3*mono(2)) + logeval(5)*(1 - &
     &  2*mono(1) + 2*mono(2))) + logeval(1)*(logeval(2)*(5 - 6*mono(1) + 2*mono(2)) + logeval(3)*(2 - 4*mono(1) + 4* &
     & mono(2))) + g3eval(10)*inv(4)**2*(24*mono(14) - 24*mono(1)*mono(14)) + g3eval(5)*inv(4)**2*(-24*mono(14) + 24* &
     & mono(1)*mono(14)) + g3eval(6)*inv(4)**3*(-10 + 8*mono(1) - 42*mono(14) + 60*mono(15) - 24*mono(16) - 18* &
     & mono(28) + 12*mono(29) - 10*mono(42) + 8*mono(43)) + inv(4)**2*(logeval(5)*logeval(6)*(24*mono(14) - 24* &
     & mono(1)*mono(14)) + logeval(6)**2*(-12*mono(14) + 12*mono(1)*mono(14)) + logeval(1)*(logeval(1)*(13._dp/ &
     & 2._dp - 5*mono(1) + mono(14) + 2*mono(15) + 13._dp/2._dp*mono(28) - 5*mono(29)) + logeval(5)*(5 - 4*mono(1) - &
     &  14*mono(14) + 16*mono(15) + 5*mono(28) - 4*mono(29)) + logeval(6)*(-10 + 8*mono(1) + 4*mono(14) - 8* &
     & mono(15) - 10*mono(28) + 8*mono(29))) + inv(2)*(1._dp/2._dp - 121._dp/3._dp*mono(1) + 229._dp/3._dp*mono(2) - &
     &  625._dp/18._dp*mono(3) + mono(14) + 106._dp/3._dp*mono(15) - 223._dp/3._dp*mono(16) + 374._dp/9._dp* &
     & mono(17) + 1._dp/2._dp*mono(28) - 7._dp/3._dp*mono(29) + 16._dp/3._dp*mono(30) - 31._dp/18._dp*mono(31) + &
     &  logeval(3)*mono(1)*(30*inv(5)*mono(1) + inv(5)*(-2 - 51*mono(2) + 73._dp/3._dp*mono(3) + 24*mono(14) - 27* &
     & mono(15) - 17._dp/3._dp*mono(16) + 38._dp/3._dp*mono(17) + 18*mono(28) - 12*mono(29) - 43._dp/3._dp*mono(30) + &
     &  37._dp/3._dp*mono(31) + 16*mono(42) - 27*mono(43) + 37._dp/3._dp*mono(44)))) + inv(4)*(g3eval(15)*(mono(14)* &
     & (-12 + 12*mono(14)) + mono(1)*(-24*mono(1)*mono(14) + (36 - 12*mono(14))*mono(14))) + g3eval(16)*((12 - 12* &
     & mono(14))*mono(14) + mono(1)*(24*mono(1)*mono(14) + mono(14)*(-36 + 12*mono(14)))) + g3eval(18)*((12 - 12* &
     & mono(14))*mono(14) + mono(1)*(24*mono(1)*mono(14) + mono(14)*(-36 + 12*mono(14)))) + g2eval(4)*(2*inv(5)* &
     & mono(1)*mono(14) + logeval(5)*(mono(14)*(-12 + 12*mono(14)) + mono(1)*(-24*mono(1)*mono(14) + (36 - 12* &
     & mono(14))*mono(14))) + logeval(6)*((12 - 12*mono(14))*mono(14) + mono(1)*(24*mono(1)*mono(14) + mono(14)*(- &
     & 36 + 12*mono(14)))) + inv(5)*(56*mono(2)*mono(14) - 54*mono(3)*mono(14) + mono(14)*(-2 - 4*mono(14) + 116* &
     & mono(15) - 106*mono(16) + 54*mono(28) - 48*mono(29) + 2*mono(42)))) + logeval(1)*(65._dp/6._dp*inv(5)* &
     & mono(1) + inv(5)*(22._dp/3._dp*mono(2) - 53._dp/3._dp*mono(3) + 77._dp/6._dp*mono(14) + 83._dp/6._dp* &
     & mono(15) - 83._dp/3._dp*mono(16) + mono(17) + 25._dp/2._dp*mono(28) - 171._dp/2._dp*mono(29) + 123*mono(30) - &
     &  53*mono(31) - 139._dp/2._dp*mono(42) + 629._dp/6._dp*mono(43) - 65._dp/3._dp*mono(44) - 53._dp/3._dp* &
     & mono(45) - 91._dp/6._dp*mono(56) + 94._dp/3._dp*mono(57) - 53._dp/3._dp*mono(58))) + inv(2)*(inv(5)* &
     & logeval(6)*(14*mono(2) - 23*mono(3) + 31._dp/3._dp*mono(4) + 2*mono(14) + 10*mono(15) - 35*mono(16) + 154._dp/ &
     & 3._dp*mono(17) - 23*mono(18) + 4*mono(28) - 78*mono(29) + 195*mono(30) - 144*mono(31) + 31*mono(32) - 54* &
     & mono(42) + 144*mono(43) - 103*mono(44) + 8*mono(45) + 31._dp/3._dp*mono(46) - 2*mono(56) + 16*mono(57) - 23* &
     & mono(58) + 31._dp/3._dp*mono(59)) + inv(5)*logeval(5)*(-7*mono(2) + 23._dp/2._dp*mono(3) - 31._dp/6._dp* &
     & mono(4) - 2*mono(14) - 3*mono(15) + 89._dp/2._dp*mono(16) - 242._dp/3._dp*mono(17) + 77._dp/2._dp*mono(18) - &
     &  4*mono(28) + 99*mono(29) - 417._dp/2._dp*mono(30) + 125*mono(31) - 31._dp/2._dp*mono(32) + 54*mono(42) - 123* &
     & mono(43) + 151._dp/2._dp*mono(44) - 4*mono(45) - 31._dp/6._dp*mono(46) + 2*mono(56) - 9*mono(57) + 23._dp/ &
     & 2._dp*mono(58) - 31._dp/6._dp*mono(59))))))) + Ca_col*zeta2*inv(4)**2*(logeval(2)*(-31._dp/2._dp + 17*mono(1) - 5* &
     & mono(2) - 18*mono(14) + 16*mono(15) - 4*mono(16) - 23._dp/2._dp*mono(28) + 14*mono(29) - 5*mono(30)) + &
     &  logeval(3)*(-2 + 4*mono(1) - 2*mono(2) - 5*mono(14) + 14*mono(15) - 10*mono(16) + mono(29) - 2*mono(30)) + &
     &  inv(4)*(g2eval(4)*(1 - 2*mono(1) + 18*mono(14) - 56*mono(15) + 36*mono(16) - 16*mono(28) + 12*mono(29) + 3* &
     & mono(30)) + logeval(5)*(11._dp/2._dp - 5*mono(1) + 9*mono(14) - 2*mono(15) - 6*mono(16) + 61._dp/2._dp* &
     & mono(28) - 51*mono(29) + 21*mono(30)) + logeval(6)*(-1._dp/2._dp + 4*mono(1) - 4*mono(2) - 23*mono(14) - 2* &
     & mono(15) + 24*mono(16) - 92*mono(28) + 285._dp/2._dp*mono(29) - 51*mono(30) + 11._dp/2._dp*mono(42) - 3._dp/ &
     & 2._dp*mono(43) - 4*mono(44)) + logeval(1)*(-19._dp/2._dp + 4*mono(1) + 4*mono(2) - 7*mono(14) + 26*mono(15) - &
     &  24*mono(16) + 62*mono(28) - 237._dp/2._dp*mono(29) + 51*mono(30) - 31._dp/2._dp*mono(42) + 19._dp/2._dp* &
     & mono(43) + 4*mono(44)) + inv(2)*inv(4)*inv(5)*inv(8)*inv(9)*(-29._dp/3._dp*mono(3) + 536._dp/3._dp*mono(4) - &
     &  5669._dp/12._dp*mono(5) + 1961._dp/4._dp*mono(6) - 889._dp/4._dp*mono(7) + 147._dp/4._dp*mono(8) - 140._dp/ &
     & 3._dp*mono(15) + 2405._dp/3._dp*mono(16) - 2397*mono(17) + 37831._dp/12._dp*mono(18) - 8947._dp/4._dp* &
     & mono(19) + 3923._dp/4._dp*mono(20) - 1237._dp/4._dp*mono(21) + 64*mono(22) + 4._dp/3._dp*mono(28) + 3902._dp/ &
     & 3._dp*mono(29) - 15115._dp/3._dp*mono(30) + 24280._dp/3._dp*mono(31) - 6983*mono(32) + 3804*mono(33) - 1664* &
     & mono(34) + 670*mono(35) - 180*mono(36) + 24*mono(37) + 2656._dp/3._dp*mono(42) - 11372._dp/3._dp*mono(43) + &
     &  18202._dp/3._dp*mono(44) - 10162._dp/3._dp*mono(45) - 4949._dp/3._dp*mono(46) + 10574._dp/3._dp*mono(47) - &
     &  2351*mono(48) + 1006*mono(49) - 306*mono(50) + 48*mono(51) + 124*mono(56) - 9812._dp/3._dp*mono(57) + 13342* &
     & mono(58) - 73045._dp/3._dp*mono(59) + 74336._dp/3._dp*mono(60) - 60167._dp/4._dp*mono(61) + 21865._dp/4._dp* &
     & mono(62) - 4249._dp/4._dp*mono(63) + 139._dp/4._dp*mono(64) + 24*mono(65) - 5240._dp/3._dp*mono(69) + &
     &  22436._dp/3._dp*mono(70) - 38683._dp/3._dp*mono(71) + 31525._dp/3._dp*mono(72) - 8835._dp/4._dp*mono(73) - &
     &  12331._dp/4._dp*mono(74) + 11475._dp/4._dp*mono(75) - 4253._dp/4._dp*mono(76) + 168*mono(77) - 1808._dp/ &
     & 3._dp*mono(83) + 8758._dp/3._dp*mono(84) - 19223._dp/3._dp*mono(85) + 24394._dp/3._dp*mono(86) - 18397._dp/ &
     & 3._dp*mono(87) + 15101._dp/6._dp*mono(88) - 697._dp/2._dp*mono(89) - 203._dp/2._dp*mono(90) + 69._dp/2._dp* &
     & mono(91) - 4*mono(98) - 428._dp/3._dp*mono(99) + 1748._dp/3._dp*mono(100) - 5353._dp/6._dp*mono(101) + &
     &  1331._dp/2._dp*mono(102) - 485._dp/2._dp*mono(103) + 69._dp/2._dp*mono(104)))) + Cf_col*(g4eval(28)*(-1 + 2* &
     & mono(1) - 2*mono(2)) + logeval(1)*(logeval(3)**2*(-3._dp/2._dp + 3*mono(1) - 3*mono(2)) + logeval(1)* &
     & logeval(3)*(5._dp/4._dp - 5._dp/2._dp*mono(1) + 5._dp/2._dp*mono(2))) + logeval(3)**2*(logeval(5)*(-1 + 2* &
     & mono(1) - 2*mono(2)) + logeval(6)*(5._dp/2._dp - 5*mono(1) + 5*mono(2)) + logeval(3)*(11._dp/12._dp - 11._dp/ &
     & 6._dp*mono(1) + 11._dp/6._dp*mono(2))) + g4eval(1)*inv(4)**2*(16 - 16*mono(1) + 4*mono(2) + 6*mono(14) + 4* &
     & mono(15) - 4*mono(16) + 8*mono(28) - 10*mono(29) + 4*mono(30)) + LL*(g3eval(10)*(-3._dp/2._dp + 3*mono(1) - 2* &
     & mono(2)) + logeval(5)*logeval(6)*(-3._dp/2._dp + 3*mono(1) - 2*mono(2)) + logeval(6)**2*(3._dp/4._dp - 3._dp/ &
     & 2._dp*mono(1) + mono(2)) + g3eval(6)*(2 - 4*mono(1) + 2*mono(2)) + g3eval(5)*(3._dp/2._dp - 3*mono(1) + 2* &
     & mono(2)) + g3eval(12)*(1 - 2*mono(1) + 2*mono(2)) + zeta2*(5._dp/2._dp - 5*mono(1) + 4*mono(2)) + logeval(3)* &
     & (1 - 5*mono(1) + logeval(3)*(-3._dp/2._dp + 3*mono(1) - 3*mono(2)) + logeval(6)*(-1 + 2*mono(1) - 2*mono(2)) + &
     &  7*mono(2)) + LL*(3._dp/8._dp - 1._dp/2._dp*mono(1) + logeval(1)*(-3._dp/4._dp + 3._dp/2._dp*mono(1) - &
     &  mono(2)) + logeval(3)*(1._dp/2._dp - mono(1) + mono(2))) + logeval(1)*(logeval(1)*(-3._dp/2._dp + 3*mono(1) - &
     &  2*mono(2)) + logeval(6)*(3._dp/2._dp - 3*mono(1) + 2*mono(2)) + logeval(3)*(2 - 4*mono(1) + 4*mono(2))) + &
     &  inv(4)**2*(inv(5)*mono(1) + inv(5)*(-9._dp/4._dp*mono(2) - mono(3) + 3._dp/4._dp*mono(14) - 1._dp/2._dp* &
     & mono(16) - 8*mono(17) + 3._dp/2._dp*mono(28) + 2*mono(29) - 29._dp/4._dp*mono(30) - 5*mono(31) + 3._dp/4._dp* &
     & mono(42) + mono(43) - 5*mono(44)) + inv(4)*(logeval(5)*(9*mono(1)*mono(14) - 7*mono(2)*mono(14) + mono(14)*(- &
     & 3 - mono(14) + 6*mono(15) - 7*mono(16) + mono(29) - 2*mono(30))) + g2eval(4)*(-1._dp/4._dp + mono(1) - 2* &
     & mono(2) + 9._dp/4._dp*mono(14) - 6*mono(15) + mono(16) + 1._dp/4._dp*mono(28) - 3*mono(29) + mono(30) - 1._dp/ &
     & 4._dp*mono(42)) + logeval(1)*(-5._dp/2._dp + 7*mono(1) - 5*mono(2) - 21._dp/2._dp*mono(14) + 30*mono(15) - 22* &
     & mono(16) - 17._dp/2._dp*mono(28) + 27*mono(29) - 22*mono(30) - 5._dp/2._dp*mono(42) + 8*mono(43) - 7* &
     & mono(44)) + logeval(6)*(-3._dp/4._dp + mono(1) + 3._dp/4._dp*mono(14) - 6*mono(15) + 7*mono(16) - 5._dp/4._dp* &
     & mono(28) - 3*mono(29) + 7*mono(30) - 3._dp/4._dp*mono(42) + 2*mono(44))))) + g3eval(6)*inv(4)**2*(logeval(3)* &
     & (-2 + 4*mono(1) - 6*mono(2) - 3*mono(14) + 2*mono(15) - 6*mono(16) - 4*mono(28) + 7*mono(29) - 6*mono(30)) + &
     &  inv(4)*(logeval(1)*(2 - 4*mono(1) + mono(2) + 18*mono(14) - 48*mono(15) + 27*mono(16) - 4*mono(28) - 4* &
     & mono(29) + 5*mono(30) + 2*mono(42) - 4*mono(43) + mono(44)) + inv(4)*(logeval(5)*(1._dp/2._dp - mono(1) + 11* &
     & mono(14) - 22*mono(15) - 3*mono(16) + 12*mono(17) + 19*mono(28) - 63*mono(29) + 41*mono(30) - 4*mono(42) - 6* &
     & mono(43) + 8*mono(44) - 1._dp/2._dp*mono(56)) + logeval(6)*(-5._dp/2._dp + 5*mono(1) - 2*mono(2) - 19* &
     & mono(14) + 38*mono(15) - 5*mono(16) - 12*mono(17) - 31*mono(28) + 87*mono(29) - 53*mono(30) - 4*mono(42) + 22* &
     & mono(43) - 16*mono(44) - 3._dp/2._dp*mono(56) + 4*mono(57) - 2*mono(58))) + inv(5)*inv(9)**2*(33._dp/4._dp* &
     & mono(5) - 33*mono(6) + 37._dp/2._dp*mono(7) + 6*mono(8) + 117._dp/2._dp*mono(17) - 1253._dp/4._dp*mono(18) + &
     &  1617._dp/4._dp*mono(19) - 141*mono(20) - 33._dp/2._dp*mono(21) + 6*mono(22) + 120*mono(29) - 1559._dp/2._dp* &
     & mono(30) + 2909._dp/2._dp*mono(31) - 4353._dp/4._dp*mono(32) + 369*mono(33) - 89*mono(34) + 13*mono(35) - 6* &
     & mono(36) + 40*mono(42) - 438*mono(43) + 1145*mono(44) - 718*mono(45) - 515*mono(46) + 1461._dp/2._dp* &
     & mono(47) - 623._dp/2._dp*mono(48) + 63*mono(49) - 6*mono(50) - 8*mono(56) + 1066*mono(57) - 5847._dp/2._dp* &
     & mono(58) + 6473._dp/2._dp*mono(59) - 4009._dp/2._dp*mono(60) + 3207._dp/4._dp*mono(61) - 403._dp/2._dp* &
     & mono(62) + 49._dp/2._dp*mono(63) + 868*mono(69) - 2888*mono(70) + 3696*mono(71) - 4535._dp/2._dp*mono(72) + &
     &  2437._dp/4._dp*mono(73) + 89._dp/4._dp*mono(74) - 107._dp/2._dp*mono(75) + 19._dp/2._dp*mono(76) + 20* &
     & mono(83) - 224*mono(84) + 544*mono(85) - 578*mono(86) + 1255._dp/4._dp*mono(87) - 86*mono(88) + 19._dp/2._dp* &
     & mono(89)))) + g3eval(4)*inv(4)*(inv(4)*(logeval(6)*(-16 + 16*mono(1) - 4*mono(2) - 6*mono(14) - 4*mono(15) + &
     &  4*mono(16) - 8*mono(28) + 10*mono(29) - 4*mono(30)) + logeval(5)*(16 - 16*mono(1) + 4*mono(2) + 6*mono(14) + &
     &  4*mono(15) - 4*mono(16) + 8*mono(28) - 10*mono(29) + 4*mono(30)) + logeval(1)*(24 - 24*mono(1) + 6*mono(2) + &
     &  9*mono(14) + 6*mono(15) - 6*mono(16) + 12*mono(28) - 15*mono(29) + 6*mono(30))) + inv(2)**2*inv(8)**2* &
     & inv(9)**2*(-5344._dp/15._dp*mono(4) + 26048._dp/15._dp*mono(5) - 18992._dp/5._dp*mono(6) + 74992._dp/15._dp* &
     & mono(7) - 66734._dp/15._dp*mono(8) + 13984._dp/5._dp*mono(9) - 18484._dp/15._dp*mono(10) + 5408._dp/15._dp* &
     & mono(11) - 312._dp/5._dp*mono(12) + 24._dp/5._dp*mono(13) - 42752._dp/15._dp*mono(16) + 84032._dp/5._dp* &
     & mono(17) - 681848._dp/15._dp*mono(18) + 1.125376e6_dp/15._dp*mono(19) - 1.269734e6_dp/15._dp*mono(20) + &
     &  1.034998e6_dp/15._dp*mono(21) - 208004._dp/5._dp*mono(22) + 278944._dp/15._dp*mono(23) - 30466._dp/5._dp* &
     & mono(24) + 7114._dp/5._dp*mono(25) - 1092._dp/5._dp*mono(26) + 84._dp/5._dp*mono(27) - 85504._dp/15._dp* &
     & mono(28) + 588736._dp/15._dp*mono(29) - 1.890272e6_dp/15._dp*mono(30) + 249696*mono(31) - 1.023712e6_dp/3._dp* &
     & mono(32) + 5.115244e6_dp/15._dp*mono(33) - 774386._dp/3._dp*mono(34) + 757842._dp/5._dp*mono(35) - 70374* &
     & mono(36) + 78560._dp/3._dp*mono(37) - 38762._dp/5._dp*mono(38) + 8662._dp/5._dp*mono(39) - 260*mono(40) + 20* &
     & mono(41) - 38528._dp/15._dp*mono(42) + 223232._dp/15._dp*mono(43) - 39520*mono(44) + 319936._dp/5._dp* &
     & mono(45) - 1.078952e6_dp/15._dp*mono(46) + 931792._dp/15._dp*mono(47) - 678994._dp/15._dp*mono(48) + 29210* &
     & mono(49) - 243244._dp/15._dp*mono(50) + 36332._dp/5._dp*mono(51) - 37514._dp/15._dp*mono(52) + 9454._dp/ &
     & 15._dp*mono(53) - 104*mono(54) + 8*mono(55) - 4864._dp/15._dp*mono(56) + 32896._dp/15._dp*mono(57) - &
     &  128192._dp/15._dp*mono(58) + 21856*mono(59) - 110704._dp/3._dp*mono(60) + 623644._dp/15._dp*mono(61) - &
     &  94646._dp/3._dp*mono(62) + 80502._dp/5._dp*mono(63) - 5450*mono(64) + 3584._dp/3._dp*mono(65) - 822._dp/ &
     & 5._dp*mono(66) + 62._dp/5._dp*mono(67) - 6272._dp/15._dp*mono(71) + 13312._dp/5._dp*mono(72) - 119408._dp/ &
     & 15._dp*mono(73) + 217336._dp/15._dp*mono(74) - 262544._dp/15._dp*mono(75) + 216988._dp/15._dp*mono(76) - &
     &  40984._dp/5._dp*mono(77) + 46804._dp/15._dp*mono(78) - 3816._dp/5._dp*mono(79) + 564._dp/5._dp*mono(80) - &
     &  52._dp/5._dp*mono(81) + 4._dp/5._dp*mono(82) - 544._dp/15._dp*mono(87) + 3008._dp/15._dp*mono(88) - 2512._dp/ &
     & 5._dp*mono(89) + 11152._dp/15._dp*mono(90) - 10754._dp/15._dp*mono(91) + 2344._dp/5._dp*mono(92) - 3124._dp/ &
     & 15._dp*mono(93) + 908._dp/15._dp*mono(94) - 52._dp/5._dp*mono(95) + 4._dp/5._dp*mono(96))) + g3eval(12)* &
     & inv(4)**2*(logeval(5)*(2 - 4*mono(1) + 6*mono(14) - 20*mono(15) + 12*mono(16) - 2*mono(28) + 2*mono(29)) + &
     &  logeval(6)*(-3 + 6*mono(1) - 2*mono(2) - 8*mono(14) + 24*mono(15) - 16*mono(16) + mono(28) - 2*mono(30)) + &
     &  inv(2)**2*inv(4)*(36*inv(5)*inv(8)**2*mono(1) + inv(5)*inv(8)**2*(-512*mono(2) + 1922*mono(3) - 10202._dp/ &
     & 3._dp*mono(4) + 39619._dp/12._dp*mono(5) - 17919._dp/10._dp*mono(6) + 28553._dp/60._dp*mono(7) - 184._dp/ &
     & 15._dp*mono(8) - 223._dp/10._dp*mono(9) + 18._dp/5._dp*mono(10) + 20*mono(14) - 356*mono(15) + 714*mono(16) + &
     &  2698._dp/3._dp*mono(17) - 60529._dp/12._dp*mono(18) + 486761._dp/60._dp*mono(19) - 140341._dp/20._dp* &
     & mono(20) + 70787._dp/20._dp*mono(21) - 4957._dp/5._dp*mono(22) + 1251._dp/10._dp*mono(23) - 12._dp/5._dp* &
     & mono(24) + 12*mono(28) - 676*mono(29) + 2902*mono(30) - 16619._dp/3._dp*mono(31) + 67819._dp/12._dp*mono(32) - &
     &  38684._dp/15._dp*mono(33) - 42397._dp/60._dp*mono(34) + 49141._dp/30._dp*mono(35) - 4522._dp/5._dp*mono(36) + &
     &  1083._dp/5._dp*mono(37) - 16*mono(38) - 36*mono(42) - 122*mono(43) + 777*mono(44) - 1514*mono(45) + 4861._dp/ &
     & 3._dp*mono(46) - 10449._dp/10._dp*mono(47) + 9121._dp/30._dp*mono(48) + 3949._dp/30._dp*mono(49) - 5503._dp/ &
     & 30._dp*mono(50) + 75*mono(51) - 10*mono(52) - 28*mono(56) - 68*mono(57) + 608*mono(58) - 4187._dp/3._dp* &
     & mono(59) + 4751._dp/3._dp*mono(60) - 51961._dp/60._dp*mono(61) + 194._dp/5._dp*mono(62) + 13097._dp/60._dp* &
     & mono(63) - 1119._dp/10._dp*mono(64) + 37._dp/2._dp*mono(65) - 50*mono(70) + 227*mono(71) - 1562._dp/3._dp* &
     & mono(72) + 9049._dp/12._dp*mono(73) - 41459._dp/60._dp*mono(74) + 21053._dp/60._dp*mono(75) - 2899._dp/60._dp* &
     & mono(76) - 377._dp/10._dp*mono(77) + 147._dp/10._dp*mono(78) - 2._dp/5._dp*mono(79) - 12*mono(84) + 64* &
     & mono(85) - 154*mono(86) + 867._dp/4._dp*mono(87) - 1223._dp/6._dp*mono(88) + 1627._dp/12._dp*mono(89) - &
     &  291._dp/5._dp*mono(90) + 301._dp/30._dp*mono(91) + 8._dp/5._dp*mono(92) - 2._dp/5._dp*mono(93) + mono(101) - &
     &  4*mono(102) + 6*mono(103) - 14._dp/3._dp*mono(104) + 2*mono(105) - 2._dp/5._dp*mono(106)))) + g3eval(5)* &
     & inv(4)**2*(logeval(3)*(-2 + 4*mono(1) - 2*mono(2) - 5*mono(14) + 14*mono(15) - 10*mono(16) + mono(29) - 2* &
     & mono(30)) + logeval(2)*(-8 + 8*mono(1) - 2*mono(2) - 3*mono(14) - 2*mono(15) + 2*mono(16) - 4*mono(28) + 5* &
     & mono(29) - 2*mono(30)) + inv(4)*(g2eval(4)*(1 - 2*mono(1) - 6*mono(14) + 16*mono(15) - 12*mono(16) + 7* &
     & mono(28) - 10*mono(29) + 2*mono(30)) + logeval(6)*(-27._dp/2._dp + 15*mono(1) - 4*mono(2) - 35._dp/2._dp* &
     & mono(14) + 23*mono(15) - 12*mono(16) - 117._dp/2._dp*mono(28) + 111*mono(29) - 58*mono(30) - 17._dp/2._dp* &
     & mono(42) + 11*mono(43) - 4*mono(44)) + logeval(1)*(12 - 12*mono(1) + 2*mono(2) + 13*mono(14) - 14*mono(15) + &
     &  6*mono(16) + 54*mono(28) - 102*mono(29) + 52*mono(30) + 7*mono(42) - 8*mono(43) + 2*mono(44)) + inv(4)* &
     & (logeval(5)*(-3._dp/2._dp + 3*mono(1) - mono(2) - 15._dp/2._dp*mono(14) - 5*mono(15) + 26*mono(16) - 12* &
     & mono(17) + 17*mono(28) - 93._dp/2._dp*mono(29) + 31*mono(30) + 75._dp/2._dp*mono(42) - 76*mono(43) + 39* &
     & mono(44) + 5._dp/2._dp*mono(56) - 3._dp/2._dp*mono(57) - mono(58)) + inv(5)*inv(8)**2*inv(9)**2*(-1096._dp/ &
     & 15._dp*mono(5) + 176*mono(6) - 1028._dp/15._dp*mono(7) - 2668._dp/15._dp*mono(8) + 2469._dp/10._dp*mono(9) - &
     &  2024._dp/15._dp*mono(10) + 351._dp/10._dp*mono(11) - 18._dp/5._dp*mono(12) - 8768._dp/15._dp*mono(17) + &
     &  28792._dp/15._dp*mono(18) - 26156._dp/15._dp*mono(19) - 8656._dp/5._dp*mono(20) + 5365*mono(21) - 157721._dp/ &
     & 30._dp*mono(22) + 80789._dp/30._dp*mono(23) - 1543._dp/2._dp*mono(24) + 599._dp/5._dp*mono(25) - 42._dp/5._dp* &
     & mono(26) - 17536._dp/15._dp*mono(29) + 23408._dp/5._dp*mono(30) - 83944._dp/15._dp*mono(31) - 21460._dp/3._dp* &
     & mono(32) + 93512._dp/3._dp*mono(33) - 664421._dp/15._dp*mono(34) + 174862._dp/5._dp*mono(35) - 99823._dp/ &
     & 6._dp*mono(36) + 22862._dp/5._dp*mono(37) - 2288._dp/5._dp*mono(38) - 1153._dp/10._dp*mono(39) + 152._dp/ &
     & 5._dp*mono(40) - 13696._dp/15._dp*mono(42) + 34224._dp/5._dp*mono(43) - 430472._dp/15._dp*mono(44) + &
     &  1.020448e6_dp/15._dp*mono(45) - 1.477772e6_dp/15._dp*mono(46) + 92004*mono(47) - 55349*mono(48) + 276592._dp/ &
     & 15._dp*mono(49) + 14386._dp/15._dp*mono(50) - 49901._dp/10._dp*mono(51) + 17951._dp/6._dp*mono(52) - 4601._dp/ &
     & 5._dp*mono(53) + 668._dp/5._dp*mono(54) + 9728._dp/3._dp*mono(56) - 26096*mono(57) + 402424._dp/5._dp* &
     & mono(58) - 2.053192e6_dp/15._dp*mono(59) + 733088._dp/5._dp*mono(60) - 1.604756e6_dp/15._dp*mono(61) + &
     &  889298._dp/15._dp*mono(62) - 467827._dp/15._dp*mono(63) + 573091._dp/30._dp*mono(64) - 171268._dp/15._dp* &
     & mono(65) + 25134._dp/5._dp*mono(66) - 13563._dp/10._dp*mono(67) + 942._dp/5._dp*mono(68) - 3008._dp/3._dp* &
     & mono(69) + 30016._dp/3._dp*mono(70) - 43872*mono(71) + 321488._dp/3._dp*mono(72) - 2.502956e6_dp/15._dp* &
     & mono(73) + 529412._dp/3._dp*mono(74) - 642376._dp/5._dp*mono(75) + 311999._dp/5._dp*mono(76) - 262444._dp/ &
     & 15._dp*mono(77) + 5139._dp/10._dp*mono(78) + 18311._dp/10._dp*mono(79) - 3783._dp/5._dp*mono(80) + 118* &
     & mono(81) + 5248*mono(83) - 24032*mono(84) + 136496._dp/3._dp*mono(85) - 123368._dp/3._dp*mono(86) + 7004._dp/ &
     & 3._dp*mono(87) + 132368._dp/3._dp*mono(88) - 192349._dp/3._dp*mono(89) + 50532*mono(90) - 147169._dp/6._dp* &
     & mono(91) + 7028*mono(92) - 2680._dp/3._dp*mono(93) - 143._dp/2._dp*mono(94) + 28*mono(95) + 5696*mono(97) - &
     &  30928*mono(98) + 76056*mono(99) - 109840*mono(100) + 302620._dp/3._dp*mono(101) - 58756*mono(102) + &
     &  55289._dp/3._dp*mono(103) + 3598._dp/3._dp*mono(104) - 4508*mono(105) + 13747._dp/6._dp*mono(106) - 1105._dp/ &
     & 2._dp*mono(107) + 53*mono(108) - 560*mono(111) + 5096*mono(112) - 16120*mono(113) + 26472*mono(114) - 25732* &
     & mono(115) + 15420*mono(116) - 5553*mono(117) + 1995._dp/2._dp*mono(118) + 35._dp/2._dp*mono(119) - 38* &
     & mono(120) + 4*mono(121) - 96*mono(124) + 384*mono(125) - 704*mono(126) + 1132*mono(127) - 1688*mono(128) + &
     &  1706*mono(129) - 1026*mono(130) + 699._dp/2._dp*mono(131) - 61*mono(132) + 4*mono(133))))) + zeta2*inv(4)**2* &
     & (logeval(3)*(-4 + 8*mono(1) - 12*mono(2) - 6*mono(14) + 4*mono(15) - 12*mono(16) - 8*mono(28) + 14*mono(29) - &
     &  12*mono(30)) + logeval(2)*(16 - 16*mono(1) + 4*mono(2) + 6*mono(14) + 4*mono(15) - 4*mono(16) + 8*mono(28) - &
     &  10*mono(29) + 4*mono(30)) + inv(4)*(logeval(5)*(-27._dp/2._dp + 11*mono(1) + 2*mono(2) - 43._dp/2._dp* &
     & mono(14) + 33*mono(15) - 12*mono(16) - 85._dp/2._dp*mono(28) + 85*mono(29) - 42*mono(30) - 9._dp/2._dp* &
     & mono(42) + 3*mono(43) + 2*mono(44)) + inv(4)*(g2eval(4)*(-2 + 4*mono(1) + 23*mono(14) - 74*mono(15) + 69* &
     & mono(16) - 12*mono(17) - 11*mono(28) - 10*mono(29) + 27*mono(30) - 24*mono(42) + 32*mono(43) - 6*mono(44)) + &
     &  logeval(6)*(15 - 10*mono(1) - 6*mono(2) + 36*mono(14) - 62*mono(15) + 33*mono(16) - 12*mono(17) + 79* &
     & mono(28) - 163*mono(29) + 75*mono(30) + 77*mono(42) - 150*mono(43) + 66*mono(44) + 7*mono(56) - 3*mono(57) - &
     &  6*mono(58)) + logeval(1)*(-12 + 4*mono(1) + 10*mono(2) - 24*mono(14) + 38*mono(15) - 17*mono(16) + 12* &
     & mono(17) - 61*mono(28) + 127*mono(29) - 51*mono(30) - 65*mono(42) + 126*mono(43) - 50*mono(44) - 4*mono(56) - &
     &  3*mono(57) + 10*mono(58)) + inv(5)*inv(8)**2*inv(9)**2*(3872._dp/15._dp*mono(5) - 1184*mono(6) + 33976._dp/ &
     & 15._dp*mono(7) - 34384._dp/15._dp*mono(8) + 6586._dp/5._dp*mono(9) - 6422._dp/15._dp*mono(10) + 723._dp/ &
     & 10._dp*mono(11) - 24._dp/5._dp*mono(12) + 32176._dp/15._dp*mono(17) - 174464._dp/15._dp*mono(18) + 431632._dp/ &
     & 15._dp*mono(19) - 205788._dp/5._dp*mono(20) + 37301*mono(21) - 337669._dp/15._dp*mono(22) + 278597._dp/30._dp* &
     & mono(23) - 2574*mono(24) + 2147._dp/5._dp*mono(25) - 156._dp/5._dp*mono(26) + 63872._dp/15._dp*mono(29) - &
     &  128736._dp/5._dp*mono(30) + 1.199048e6_dp/15._dp*mono(31) - 461896._dp/3._dp*mono(32) + 605828._dp/3._dp* &
     & mono(33) - 2.902613e6_dp/15._dp*mono(34) + 709016._dp/5._dp*mono(35) - 478195._dp/6._dp*mono(36) + 164726._dp/ &
     & 5._dp*mono(37) - 46584._dp/5._dp*mono(38) + 16111._dp/10._dp*mono(39) - 634._dp/5._dp*mono(40) + 48512._dp/ &
     & 15._dp*mono(42) - 10288._dp/5._dp*mono(43) - 405896._dp/15._dp*mono(44) + 1.723744e6_dp/15._dp*mono(45) - &
     &  4.076936e6_dp/15._dp*mono(46) + 431680*mono(47) - 475707*mono(48) + 5.544286e6_dp/15._dp*mono(49) - &
     &  6.134389e6_dp/30._dp*mono(50) + 802597._dp/10._dp*mono(51) - 64913._dp/3._dp*mono(52) + 18207._dp/5._dp* &
     & mono(53) - 1456._dp/5._dp*mono(54) + 56000._dp/3._dp*mono(56) - 43344*mono(57) - 217528._dp/5._dp*mono(58) + &
     &  5.011544e6_dp/15._dp*mono(59) - 3.468896e6_dp/5._dp*mono(60) + 1.3102552e7_dp/15._dp*mono(61) - &
     &  1.1705896e7_dp/15._dp*mono(62) + 7.864589e6_dp/15._dp*mono(63) - 8.035307e6_dp/30._dp*mono(64) + &
     &  1.526741e6_dp/15._dp*mono(65) - 135843._dp/5._dp*mono(66) + 45221._dp/10._dp*mono(67) - 1764._dp/5._dp* &
     & mono(68) + 165760._dp/3._dp*mono(69) - 886976._dp/3._dp*mono(70) + 729024*mono(71) - 3.18928e6_dp/3._dp* &
     & mono(72) + 1.4751532e7_dp/15._dp*mono(73) - 1.659928e6_dp/3._dp*mono(74) + 590252._dp/5._dp*mono(75) + &
     &  463247._dp/5._dp*mono(76) - 3.189089e6_dp/30._dp*mono(77) + 542997._dp/10._dp*mono(78) - 82706._dp/5._dp* &
     & mono(79) + 14581._dp/5._dp*mono(80) - 212*mono(81) + 20160*mono(83) - 127264*mono(84) + 1.155392e6_dp/3._dp* &
     & mono(85) - 2.116376e6_dp/3._dp*mono(86) + 2.556008e6_dp/3._dp*mono(87) - 2.110492e6_dp/3._dp*mono(88) + &
     &  1.194095e6_dp/3._dp*mono(89) - 145322*mono(90) + 148055._dp/6._dp*mono(91) + 5008*mono(92) - 11770._dp/3._dp* &
     & mono(93) + 1713._dp/2._dp*mono(94) - 50*mono(95) - 8832*mono(97) + 45008*mono(98) - 87496*mono(99) + 63856* &
     & mono(100) + 122176._dp/3._dp*mono(101) - 130432*mono(102) + 387887._dp/3._dp*mono(103) - 215084._dp/3._dp* &
     & mono(104) + 47095._dp/2._dp*mono(105) - 23411._dp/6._dp*mono(106) - 7*mono(107) + 85*mono(108) - 128* &
     & mono(110) + 1392*mono(111) - 8520*mono(112) + 23272*mono(113) - 31328*mono(114) + 19616*mono(115) - 674* &
     & mono(116) - 6985*mono(117) + 8921._dp/2._dp*mono(118) - 1163*mono(119) + 87*mono(120) + 10*mono(121) + 96* &
     & mono(124) - 320*mono(125) + 448*mono(126) - 828*mono(127) + 1528*mono(128) - 1418*mono(129) + 538*mono(130) + &
     &  9._dp/2._dp*mono(131) - 54*mono(132) + 10*mono(133))))) + g3eval(10)*inv(4)**4*(logeval(5)*(-6 + 4*mono(1) - &
     &  25*mono(14) + 40*mono(15) - 9*mono(16) - 12*mono(17) - 65*mono(28) + 154*mono(29) - 95*mono(30) - 38* &
     & mono(42) + 86*mono(43) - 50*mono(44) - 4*mono(56) + 4*mono(57)) + logeval(6)*(15._dp/2._dp - 7*mono(1) + 2* &
     & mono(2) + 31*mono(14) - 52*mono(15) + 17*mono(16) + 12*mono(17) + 74*mono(28) - 172*mono(29) + 107*mono(30) + &
     &  44*mono(42) - 98*mono(43) + 58*mono(44) + 11._dp/2._dp*mono(56) - 7*mono(57) + 2*mono(58)) + inv(5)*inv(8)** &
     & 2*inv(9)**2*(-88*mono(5) + 352*mono(6) - 524*mono(7) + 292*mono(8) + 77._dp/2._dp*mono(9) - 113*mono(10) + &
     &  91._dp/2._dp*mono(11) - 6*mono(12) - 584*mono(17) + 3008*mono(18) - 5976*mono(19) + 6000*mono(20) - 6859._dp/ &
     & 2._dp*mono(21) + 1089*mono(22) + 5._dp/2._dp*mono(23) - 495._dp/2._dp*mono(24) + 134*mono(25) - 24*mono(26) - &
     &  1216*mono(29) + 7496*mono(30) - 16856*mono(31) + 21568*mono(32) - 22452*mono(33) + 41833._dp/2._dp*mono(34) - &
     &  13452*mono(35) + 7115._dp/2._dp*mono(36) + 2597._dp/2._dp*mono(37) - 1373*mono(38) + 945._dp/2._dp*mono(39) - &
     &  72*mono(40) - 1472*mono(42) + 13968*mono(43) - 35184*mono(44) + 38808*mono(45) - 28192*mono(46) + 113426._dp/ &
     & 3._dp*mono(47) - 125687._dp/2._dp*mono(48) + 199009._dp/3._dp*mono(49) - 133495._dp/3._dp*mono(50) + 20340* &
     & mono(51) - 39571._dp/6._dp*mono(52) + 1426*mono(53) - 168*mono(54) + 4224*mono(56) + 12688*mono(57) - 129504* &
     & mono(58) + 1.065568e6_dp/3._dp*mono(59) - 1.611056e6_dp/3._dp*mono(60) + 1.591048e6_dp/3._dp*mono(61) - &
     &  376809*mono(62) + 416449._dp/2._dp*mono(63) - 284467._dp/3._dp*mono(64) + 106855._dp/3._dp*mono(65) - 10375* &
     & mono(66) + 4103._dp/2._dp*mono(67) - 222*mono(68) + 23936*mono(69) - 425248._dp/3._dp*mono(70) + 382424* &
     & mono(71) - 1.842496e6_dp/3._dp*mono(72) + 1.930924e6_dp/3._dp*mono(73) - 6.821932e6_dp/15._dp*mono(74) + &
     &  632647._dp/3._dp*mono(75) - 522799._dp/10._dp*mono(76) - 162277._dp/30._dp*mono(77) + 110633._dp/10._dp* &
     & mono(78) - 50627._dp/10._dp*mono(79) + 6226._dp/5._dp*mono(80) - 716._dp/5._dp*mono(81) - 11392._dp/3._dp* &
     & mono(83) + 8032*mono(84) + 74320._dp/3._dp*mono(85) - 1.939216e6_dp/15._dp*mono(86) + 3.799184e6_dp/15._dp* &
     & mono(87) - 1.485324e6_dp/5._dp*mono(88) + 2.344281e6_dp/10._dp*mono(89) - 387221._dp/3._dp*mono(90) + &
     &  1.453153e6_dp/30._dp*mono(91) - 111719._dp/10._dp*mono(92) + 3179._dp/3._dp*mono(93) + 1311._dp/10._dp* &
     & mono(94) - 164._dp/5._dp*mono(95) - 34112._dp/3._dp*mono(97) + 312496._dp/5._dp*mono(98) - 765544._dp/5._dp* &
     & mono(99) + 3.200752e6_dp/15._dp*mono(100) - 177736*mono(101) + 234562._dp/3._dp*mono(102) + 20411._dp/30._dp* &
     & mono(103) - 371618._dp/15._dp*mono(104) + 52088._dp/3._dp*mono(105) - 97343._dp/15._dp*mono(106) + 13833._dp/ &
     & 10._dp*mono(107) - 718._dp/5._dp*mono(108) + 24._dp/5._dp*mono(109) - 4352._dp/15._dp*mono(110) + 47344._dp/ &
     & 15._dp*mono(111) - 84888._dp/5._dp*mono(112) + 688376._dp/15._dp*mono(113) - 1.062784e6_dp/15._dp*mono(114) + &
     &  199840._dp/3._dp*mono(115) - 38406*mono(116) + 125121._dp/10._dp*mono(117) - 19208._dp/15._dp*mono(118) - &
     &  6357._dp/10._dp*mono(119) + 280*mono(120) - 227._dp/5._dp*mono(121) + 16._dp/5._dp*mono(122) + 288* &
     & mono(124) - 23296._dp/15._dp*mono(125) + 58816._dp/15._dp*mono(126) - 102052._dp/15._dp*mono(127) + &
     &  130208._dp/15._dp*mono(128) - 114844._dp/15._dp*mono(129) + 21882._dp/5._dp*mono(130) - 45523._dp/30._dp* &
     & mono(131) + 1368._dp/5._dp*mono(132) - 121._dp/15._dp*mono(133) - 28._dp/5._dp*mono(134) + 4._dp/5._dp* &
     & mono(135) - 512._dp/15._dp*mono(139) + 128*mono(140) - 3136._dp/15._dp*mono(141) + 2944._dp/15._dp*mono(142) - &
     &  576._dp/5._dp*mono(143) + 632._dp/15._dp*mono(144) - 44._dp/5._dp*mono(145) + 4._dp/5._dp*mono(146))) + &
     &  inv(4)*(inv(2)**2*inv(8)**2*inv(9)**2*logeval(1)*logeval(2)*(5344._dp/15._dp*mono(4) - 26048._dp/15._dp* &
     & mono(5) + 18992._dp/5._dp*mono(6) - 74992._dp/15._dp*mono(7) + 66734._dp/15._dp*mono(8) - 13984._dp/5._dp* &
     & mono(9) + 18484._dp/15._dp*mono(10) - 5408._dp/15._dp*mono(11) + 312._dp/5._dp*mono(12) - 24._dp/5._dp* &
     & mono(13) + 42752._dp/15._dp*mono(16) - 84032._dp/5._dp*mono(17) + 681848._dp/15._dp*mono(18) - 1.125376e6_dp/ &
     & 15._dp*mono(19) + 1.269734e6_dp/15._dp*mono(20) - 1.034998e6_dp/15._dp*mono(21) + 208004._dp/5._dp*mono(22) - &
     &  278944._dp/15._dp*mono(23) + 30466._dp/5._dp*mono(24) - 7114._dp/5._dp*mono(25) + 1092._dp/5._dp*mono(26) - &
     &  84._dp/5._dp*mono(27) + 85504._dp/15._dp*mono(28) - 588736._dp/15._dp*mono(29) + 1.890272e6_dp/15._dp* &
     & mono(30) - 249696*mono(31) + 1.023712e6_dp/3._dp*mono(32) - 5.115244e6_dp/15._dp*mono(33) + 774386._dp/3._dp* &
     & mono(34) - 757842._dp/5._dp*mono(35) + 70374*mono(36) - 78560._dp/3._dp*mono(37) + 38762._dp/5._dp*mono(38) - &
     &  8662._dp/5._dp*mono(39) + 260*mono(40) - 20*mono(41) + 38528._dp/15._dp*mono(42) - 223232._dp/15._dp* &
     & mono(43) + 39520*mono(44) - 319936._dp/5._dp*mono(45) + 1.078952e6_dp/15._dp*mono(46) - 931792._dp/15._dp* &
     & mono(47) + 678994._dp/15._dp*mono(48) - 29210*mono(49) + 243244._dp/15._dp*mono(50) - 36332._dp/5._dp* &
     & mono(51) + 37514._dp/15._dp*mono(52) - 9454._dp/15._dp*mono(53) + 104*mono(54) - 8*mono(55) + 4864._dp/15._dp* &
     & mono(56) - 32896._dp/15._dp*mono(57) + 128192._dp/15._dp*mono(58) - 21856*mono(59) + 110704._dp/3._dp* &
     & mono(60) - 623644._dp/15._dp*mono(61) + 94646._dp/3._dp*mono(62) - 80502._dp/5._dp*mono(63) + 5450*mono(64) - &
     &  3584._dp/3._dp*mono(65) + 822._dp/5._dp*mono(66) - 62._dp/5._dp*mono(67) + 6272._dp/15._dp*mono(71) - &
     &  13312._dp/5._dp*mono(72) + 119408._dp/15._dp*mono(73) - 217336._dp/15._dp*mono(74) + 262544._dp/15._dp* &
     & mono(75) - 216988._dp/15._dp*mono(76) + 40984._dp/5._dp*mono(77) - 46804._dp/15._dp*mono(78) + 3816._dp/5._dp* &
     & mono(79) - 564._dp/5._dp*mono(80) + 52._dp/5._dp*mono(81) - 4._dp/5._dp*mono(82) + 544._dp/15._dp*mono(87) - &
     &  3008._dp/15._dp*mono(88) + 2512._dp/5._dp*mono(89) - 11152._dp/15._dp*mono(90) + 10754._dp/15._dp*mono(91) - &
     &  2344._dp/5._dp*mono(92) + 3124._dp/15._dp*mono(93) - 908._dp/15._dp*mono(94) + 52._dp/5._dp*mono(95) - 4._dp/ &
     & 5._dp*mono(96)) + inv(4)*(g4eval(27)*(1 - 2*mono(1) + 3*mono(14) - 10*mono(15) + 6*mono(16) - mono(28) + &
     &  mono(29)) + g4eval(12)*(-24 + 24*mono(1) - 6*mono(2) - 9*mono(14) - 6*mono(15) + 6*mono(16) - 12*mono(28) + &
     &  15*mono(29) - 6*mono(30)) + g4eval(31)*(-2 + 4*mono(1) - 2*mono(2) - 5*mono(14) + 14*mono(15) - 10*mono(16) + &
     &  mono(29) - 2*mono(30)) + g4eval(3)*(-8 + 8*mono(1) - 2*mono(2) - 3*mono(14) - 2*mono(15) + 2*mono(16) - 4* &
     & mono(28) + 5*mono(29) - 2*mono(30)) + g4eval(30)*(2 - 4*mono(1) + 2*mono(2) + 5*mono(14) - 14*mono(15) + 10* &
     & mono(16) - mono(29) + 2*mono(30)) + g4eval(2)*(16 - 16*mono(1) + 4*mono(2) + 6*mono(14) + 4*mono(15) - 4* &
     & mono(16) + 8*mono(28) - 10*mono(29) + 4*mono(30)) + g4eval(32)*(4*mono(2) - 2*mono(14) + 12*mono(15) - 4* &
     & mono(16) + 4*mono(28) - 6*mono(29) + 4*mono(30)) + g3eval(1)*(logeval(6)*(-8 + 8*mono(1) - 2*mono(2) - 3* &
     & mono(14) - 2*mono(15) + 2*mono(16) - 4*mono(28) + 5*mono(29) - 2*mono(30)) + logeval(5)*(8 - 8*mono(1) + 2* &
     & mono(2) + 3*mono(14) + 2*mono(15) - 2*mono(16) + 4*mono(28) - 5*mono(29) + 2*mono(30))) + logeval(2)* &
     & (logeval(6)**2*(-4 + 4*mono(1) - mono(2) - 3._dp/2._dp*mono(14) - mono(15) + mono(16) - 2*mono(28) + 5._dp/ &
     & 2._dp*mono(29) - mono(30)) + logeval(5)*logeval(6)*(8 - 8*mono(1) + 2*mono(2) + 3*mono(14) + 2*mono(15) - 2* &
     & mono(16) + 4*mono(28) - 5*mono(29) + 2*mono(30))) + logeval(1)*(logeval(1)*logeval(2)*(-12 + 12*mono(1) - 3* &
     & mono(2) - 9._dp/2._dp*mono(14) - 3*mono(15) + 3*mono(16) - 6*mono(28) + 15._dp/2._dp*mono(29) - 3*mono(30)) + &
     &  logeval(2)*(logeval(5)*(-16 + 16*mono(1) - 4*mono(2) - 6*mono(14) - 4*mono(15) + 4*mono(16) - 8*mono(28) + &
     &  10*mono(29) - 4*mono(30)) + logeval(6)*(16 - 16*mono(1) + 4*mono(2) + 6*mono(14) + 4*mono(15) - 4*mono(16) + &
     &  8*mono(28) - 10*mono(29) + 4*mono(30))) + logeval(3)*(13._dp/4._dp*inv(5)*mono(1) + logeval(6)*(-2 + 4* &
     & mono(1) - 6*mono(2) - 3*mono(14) + 2*mono(15) - 6*mono(16) - 4*mono(28) + 7*mono(29) - 6*mono(30)) + &
     &  logeval(5)*(2*mono(2) - mono(14) + 6*mono(15) - 2*mono(16) + 2*mono(28) - 3*mono(29) + 2*mono(30)) + inv(5)* &
     & (7._dp/2._dp*mono(3) + 21._dp/4._dp*mono(14) + 9._dp/2._dp*mono(15) - 57._dp/2._dp*mono(16) + 41*mono(17) + &
     &  21._dp/2._dp*mono(28) - 131._dp/4._dp*mono(29) + 31*mono(30) + 31._dp/2._dp*mono(31) + 21._dp/4._dp* &
     & mono(42) - 12*mono(43) + 31._dp/2._dp*mono(44)))) + inv(2)*(inv(5)*inv(7)*mono(1) + inv(5)*inv(7)*(-1691._dp/ &
     & 120._dp*mono(2) + 657._dp/40._dp*mono(3) - 16._dp/5._dp*mono(4) - 5._dp/4._dp*mono(14) - 911._dp/120._dp* &
     & mono(15) - 19121._dp/120._dp*mono(16) + 7495._dp/24._dp*mono(17) - 5871._dp/40._dp*mono(18) + 16._dp/5._dp* &
     & mono(19) - 5*mono(28) - 2374._dp/15._dp*mono(29) + 973._dp/30._dp*mono(30) + 5935._dp/12._dp*mono(31) - &
     &  9743._dp/20._dp*mono(32) + 621._dp/5._dp*mono(33) - 25._dp/4._dp*mono(42) - 31267._dp/120._dp*mono(43) + &
     &  26573._dp/40._dp*mono(44) - 70873._dp/120._dp*mono(45) + 8809._dp/40._dp*mono(46) - 133._dp/5._dp*mono(47) - &
     &  5._dp/2._dp*mono(56) + 2203._dp/60._dp*mono(57) - 12451._dp/120._dp*mono(58) + 3851._dp/40._dp*mono(59) - &
     &  133._dp/5._dp*mono(60))) + logeval(3)*(logeval(6)**2*(-1._dp/2._dp + mono(1) + mono(2) - 2*mono(14) + 8* &
     & mono(15) - 4*mono(16) + 3._dp/2._dp*mono(28) - 2*mono(29) + mono(30)) + logeval(5)*(logeval(6)*(2 - 4* &
     & mono(1) + 6*mono(14) - 20*mono(15) + 12*mono(16) - 2*mono(28) + 2*mono(29)) + logeval(5)*(mono(2) - 1._dp/ &
     & 2._dp*mono(14) + 3*mono(15) - mono(16) + mono(28) - 3._dp/2._dp*mono(29) + mono(30))) + inv(5)**2*inv(9)* &
     & (9._dp/4._dp*mono(4) - 107._dp/4._dp*mono(5) + 31*mono(6) + 7*mono(16) - 219._dp/2._dp*mono(17) + 729._dp/ &
     & 4._dp*mono(18) - 285._dp/4._dp*mono(19) + 25*mono(20) - 6*mono(29) - 651._dp/4._dp*mono(30) + 1805._dp/4._dp* &
     & mono(31) - 1213._dp/4._dp*mono(32) + 283._dp/4._dp*mono(33) + 19*mono(34) - 5*mono(42) - 95*mono(43) + &
     &  1601._dp/4._dp*mono(44) - 1753._dp/4._dp*mono(45) + 1067._dp/4._dp*mono(46) - 331._dp/4._dp*mono(47) + 25* &
     & mono(48) - 10*mono(56) + 97*mono(57) - 1021._dp/4._dp*mono(58) + 1487._dp/4._dp*mono(59) - 217*mono(60) + 50* &
     & mono(61) - 5*mono(69) - 62*mono(70) + 667._dp/4._dp*mono(71) - 469._dp/4._dp*mono(72) + 25*mono(73))) + &
     &  inv(4)*(mono(1)*((6*g4eval(21) - 24*g4eval(41))*mono(1)*mono(14) + mono(14)*((9*g4eval(21) - 10*g4eval(41))* &
     & mono(14) + g4eval(41)*(36 - 2*mono(15)) + g4eval(21)*(-8 - 6*mono(15) - mono(28)))) + mono(14)*((-9* &
     & g4eval(21) + 10*g4eval(41))*mono(14) + g4eval(41)*(-12 + 2*mono(15)) + g4eval(21)*(2 + 6*mono(15) + &
     &  mono(28))) + g4eval(38)*(2 - 4*mono(1) - 12*mono(14) + 32*mono(15) - 24*mono(16) + 16*mono(28) - 24* &
     & mono(29) + 6*mono(30)) + g2eval(4)*(logeval(6)**2*(1 - 2*mono(1) - 6*mono(14) + 16*mono(15) - 12*mono(16) + 8* &
     & mono(28) - 12*mono(29) + 3*mono(30)) + logeval(5)*(logeval(6)*(-2 + 4*mono(1) + 12*mono(14) - 32*mono(15) + &
     &  24*mono(16) - 16*mono(28) + 24*mono(29) - 6*mono(30)) + logeval(5)*(1._dp/2._dp - mono(1) - 3*mono(14) + 8* &
     & mono(15) - 6*mono(16) + 9._dp/2._dp*mono(28) - 7*mono(29) + 2*mono(30)))) + g4eval(22)*(-15 + 14*mono(1) - 2* &
     & mono(2) + 8*mono(14) - 40*mono(15) + 24*mono(16) - 108*mono(28) + 197*mono(29) - 96*mono(30) - 11*mono(42) + &
     &  11*mono(43) - 2*mono(44)) + g4eval(23)*(15._dp/2._dp - 7*mono(1) + mono(2) - 4*mono(14) + 20*mono(15) - 12* &
     & mono(16) + 54*mono(28) - 197._dp/2._dp*mono(29) + 48*mono(30) + 11._dp/2._dp*mono(42) - 11._dp/2._dp* &
     & mono(43) + mono(44)) + g3eval(9)*logeval(6)*(15._dp/2._dp - 7*mono(1) + mono(2) - 4*mono(14) + 20*mono(15) - &
     &  12*mono(16) + 54*mono(28) - 197._dp/2._dp*mono(29) + 48*mono(30) + 11._dp/2._dp*mono(42) - 11._dp/2._dp* &
     & mono(43) + mono(44)) + logeval(6)*(mono(14)*(9*g3eval(8)*mono(14) + g3eval(8)*(-2 - 6*mono(15) - mono(28))) + &
     &  mono(1)*(-6*g3eval(8)*mono(1)*mono(14) + mono(14)*(-9*g3eval(8)*mono(14) + g3eval(8)*(8 + 6*mono(15) + &
     &  mono(28)))) + logeval(6)**2*(-23._dp/6._dp + 13._dp/3._dp*mono(1) - 3._dp/2._dp*mono(2) - 53._dp/12._dp* &
     & mono(14) + 29._dp/6._dp*mono(15) - 3*mono(16) - 81._dp/4._dp*mono(28) + 457._dp/12._dp*mono(29) - 20* &
     & mono(30) - 8._dp/3._dp*mono(42) + 43._dp/12._dp*mono(43) - 3._dp/2._dp*mono(44))) + logeval(5)*(mono(1)*(6* &
     & g3eval(8)*mono(1)*mono(14) + mono(14)*(9*g3eval(8)*mono(14) + g3eval(8)*(-8 - 6*mono(15) - mono(28)))) + &
     &  mono(14)*(-9*g3eval(8)*mono(14) + g3eval(8)*(2 + 6*mono(15) + mono(28))) + g3eval(15)*(2 - 4*mono(1) - 12* &
     & mono(14) + 32*mono(15) - 24*mono(16) + 16*mono(28) - 24*mono(29) + 6*mono(30)) + g3eval(9)*(-15._dp/2._dp + 7* &
     & mono(1) - mono(2) + 4*mono(14) - 20*mono(15) + 12*mono(16) - 54*mono(28) + 197._dp/2._dp*mono(29) - 48* &
     & mono(30) - 11._dp/2._dp*mono(42) + 11._dp/2._dp*mono(43) - mono(44)) + logeval(5)*logeval(6)*(-13._dp/4._dp + &
     &  5._dp/2._dp*mono(1) - 1._dp/2._dp*mono(2) - 6*mono(15) + 3*mono(16) - 27*mono(28) + 199._dp/4._dp*mono(29) - &
     &  25*mono(30) - 9._dp/4._dp*mono(42) + 9._dp/4._dp*mono(43) - 1._dp/2._dp*mono(44)) + logeval(6)**2*(43._dp/ &
     & 4._dp - 23._dp/2._dp*mono(1) + 7._dp/2._dp*mono(2) + 11*mono(14) - 10*mono(15) + 6*mono(16) + 117._dp/2._dp* &
     & mono(28) - 439._dp/4._dp*mono(29) + 57*mono(30) + 29._dp/4._dp*mono(42) - 37._dp/4._dp*mono(43) + 7._dp/2._dp* &
     & mono(44))) + logeval(1)*(logeval(6)**2*(17._dp/2._dp - 7*mono(1) + 1._dp/2._dp*mono(2) + 17._dp/4._dp* &
     & mono(14) + 7._dp/2._dp*mono(15) - 3*mono(16) + 207._dp/4._dp*mono(28) - 385._dp/4._dp*mono(29) + 48*mono(30) + &
     &  5*mono(42) - 19._dp/4._dp*mono(43) + 1._dp/2._dp*mono(44)) + logeval(5)*(logeval(6)*(-37._dp/2._dp + 17* &
     & mono(1) - 3*mono(2) - 13*mono(14) + 2*mono(15) - 108*mono(28) + 403._dp/2._dp*mono(29) - 102*mono(30) - &
     &  23._dp/2._dp*mono(42) + 25._dp/2._dp*mono(43) - 3*mono(44)) + logeval(5)*(13._dp/4._dp - 5._dp/2._dp* &
     & mono(1) + 1._dp/2._dp*mono(2) + 6*mono(15) - 3*mono(16) + 27*mono(28) - 199._dp/4._dp*mono(29) + 25*mono(30) + &
     &  9._dp/4._dp*mono(42) - 9._dp/4._dp*mono(43) + 1._dp/2._dp*mono(44))) + logeval(1)*(logeval(5)*(17._dp/2._dp - &
     &  7*mono(1) + 1._dp/2._dp*mono(2) + 17._dp/4._dp*mono(14) + 7._dp/2._dp*mono(15) - 3*mono(16) + 207._dp/4._dp* &
     & mono(28) - 385._dp/4._dp*mono(29) + 48*mono(30) + 5*mono(42) - 19._dp/4._dp*mono(43) + 1._dp/2._dp*mono(44)) + &
     &  logeval(6)*(-7 + 4*mono(1) + 3._dp/2._dp*mono(2) + 1._dp/4._dp*mono(14) - 25._dp/2._dp*mono(15) + 9* &
     & mono(16) - 189._dp/4._dp*mono(28) + 349._dp/4._dp*mono(29) - 42*mono(30) - 7._dp/2._dp*mono(42) + 7._dp/4._dp* &
     & mono(43) + 3._dp/2._dp*mono(44)) + logeval(1)*(53._dp/24._dp - 13._dp/12._dp*mono(1) - 2._dp/3._dp*mono(2) - &
     &  11._dp/24._dp*mono(14) + 59._dp/12._dp*mono(15) - 7._dp/2._dp*mono(16) + 123._dp/8._dp*mono(28) - 85._dp/ &
     & 3._dp*mono(29) + 27._dp/2._dp*mono(30) + 25._dp/24._dp*mono(42) - 1._dp/3._dp*mono(43) - 2._dp/3._dp* &
     & mono(44)))) + g3eval(16)*inv(5)*inv(9)**2*(-3._dp/2._dp*mono(5) + 14*mono(6) - 12*mono(7) - 7*mono(17) + &
     &  235._dp/2._dp*mono(18) - 178*mono(19) + 39*mono(20) + 30*mono(21) - 16*mono(29) + 294*mono(30) - 987._dp/ &
     & 2._dp*mono(31) - 116*mono(32) + 1257._dp/2._dp*mono(33) - 391*mono(34) + 94*mono(35) + 32*mono(42) + 457* &
     & mono(43) - 4271._dp/2._dp*mono(44) + 3131*mono(45) - 4451._dp/2._dp*mono(46) + 995*mono(47) - 309*mono(48) + &
     &  50*mono(49) + 356*mono(56) - 2462*mono(57) + 5185*mono(58) - 10205._dp/2._dp*mono(59) + 2679*mono(60) - 758* &
     & mono(61) + 97*mono(62) - 2*mono(63) - 688*mono(69) + 2275*mono(70) - 5999._dp/2._dp*mono(71) + 2011*mono(72) - &
     &  729*mono(73) + 136*mono(74) - 10*mono(75) + 76*mono(83) - 230*mono(84) + 266*mono(85) - 149*mono(86) + 40* &
     & mono(87) - 4*mono(88)) + g3eval(15)*(logeval(6)*(-2 + 4*mono(1) + 12*mono(14) - 32*mono(15) + 24*mono(16) - &
     &  16*mono(28) + 24*mono(29) - 6*mono(30)) + inv(5)*inv(9)**2*(3._dp/2._dp*mono(5) - 14*mono(6) + 12*mono(7) + &
     &  7*mono(17) - 235._dp/2._dp*mono(18) + 178*mono(19) - 39*mono(20) - 30*mono(21) + 16*mono(29) - 294*mono(30) + &
     &  987._dp/2._dp*mono(31) + 116*mono(32) - 1257._dp/2._dp*mono(33) + 391*mono(34) - 94*mono(35) - 32*mono(42) - &
     &  457*mono(43) + 4271._dp/2._dp*mono(44) - 3131*mono(45) + 4451._dp/2._dp*mono(46) - 995*mono(47) + 309* &
     & mono(48) - 50*mono(49) - 356*mono(56) + 2462*mono(57) - 5185*mono(58) + 10205._dp/2._dp*mono(59) - 2679* &
     & mono(60) + 758*mono(61) - 97*mono(62) + 2*mono(63) + 688*mono(69) - 2275*mono(70) + 5999._dp/2._dp*mono(71) - &
     &  2011*mono(72) + 729*mono(73) - 136*mono(74) + 10*mono(75) - 76*mono(83) + 230*mono(84) - 266*mono(85) + 149* &
     & mono(86) - 40*mono(87) + 4*mono(88))) + inv(5)*inv(9)**2*logeval(3)**2*(-13._dp/4._dp*mono(5) + 13._dp/2._dp* &
     & mono(6) - 5*mono(7) - 3*mono(8) - 47._dp/2._dp*mono(17) + 279._dp/4._dp*mono(18) - 399._dp/4._dp*mono(19) + &
     &  215._dp/4._dp*mono(20) - 53._dp/2._dp*mono(21) - 3*mono(22) - 48*mono(29) + 365._dp/2._dp*mono(30) - 775._dp/ &
     & 2._dp*mono(31) + 2115._dp/4._dp*mono(32) - 1211._dp/2._dp*mono(33) + 1471._dp/4._dp*mono(34) - 116*mono(35) + &
     &  3*mono(36) - 56*mono(42) + 82*mono(43) + 297*mono(44) - 1262*mono(45) + 6989._dp/4._dp*mono(46) - 1406* &
     & mono(47) + 2517._dp/4._dp*mono(48) - 137*mono(49) + 3*mono(50) - 168*mono(56) + 690*mono(57) - 2439._dp/2._dp* &
     & mono(58) + 1489._dp/2._dp*mono(59) + 585._dp/4._dp*mono(60) - 1977._dp/4._dp*mono(61) + 1109._dp/4._dp* &
     & mono(62) - 55*mono(63) - 168*mono(69) + 744*mono(70) - 1472*mono(71) + 2717._dp/2._dp*mono(72) - 567* &
     & mono(73) + 131._dp/4._dp*mono(74) + 52*mono(75) - 25._dp/2._dp*mono(76) - 56*mono(83) + 280*mono(84) - 618* &
     & mono(85) + 676*mono(86) - 385*mono(87) + 110*mono(88) - 25._dp/2._dp*mono(89)) + inv(4)*(-12*g4eval(48)* &
     & mono(2)*mono(14) + mono(1)*(-33*g4eval(48)*mono(1)*mono(14) + 12*g4eval(48)*mono(2)*mono(14) + mono(14)*(-7* &
     & g4eval(48)*mono(14) + g4eval(48)*(46 - 9*mono(15) - 8*mono(28)))) + mono(14)*(7*g4eval(48)*mono(14) + &
     &  g4eval(48)*(-13 + 9*mono(15) + 8*mono(28))) + g4eval(42)*(1 - 2*mono(1) + 8*mono(14) - 32*mono(15) + 33* &
     & mono(16) - 12*mono(17) - 8*mono(28) + 8*mono(29) - 3*mono(30) - 3*mono(42) + 2*mono(43)) + g4eval(39)*(-3 + 6* &
     & mono(1) + 14*mono(14) - 32*mono(15) + 15*mono(16) + 12*mono(17) + 6*mono(28) - 44*mono(29) + 47*mono(30) - 23* &
     & mono(42) + 30*mono(43) - 4*mono(44)) + g4eval(46)*(-3 + 6*mono(1) + 14*mono(14) - 32*mono(15) + 15*mono(16) + &
     &  12*mono(17) + 6*mono(28) - 44*mono(29) + 47*mono(30) - 23*mono(42) + 30*mono(43) - 4*mono(44)) + g4eval(40)* &
     & (1 - 2*mono(1) + 9*mono(14) - 42*mono(15) + 54*mono(16) - 24*mono(17) - 17*mono(28) + 34*mono(29) - 20* &
     & mono(30) - mono(42) + 2*mono(43) - 2*mono(44)) + g4eval(43)*(-1 + 2*mono(1) + 4*mono(14) - 4*mono(15) - 9* &
     & mono(16) + 12*mono(17) + 10*mono(28) - 36*mono(29) + 29*mono(30) - 7*mono(42) + 6*mono(43) + 2*mono(44)) + &
     &  g3eval(16)*logeval(6)*(-1 + 2*mono(1) + 4*mono(14) - 4*mono(15) - 9*mono(16) + 12*mono(17) + 10*mono(28) - &
     &  36*mono(29) + 29*mono(30) - 7*mono(42) + 6*mono(43) + 2*mono(44)) + g4eval(47)*(3 - 6*mono(1) - 14*mono(14) + &
     &  32*mono(15) - 15*mono(16) - 12*mono(17) - 6*mono(28) + 44*mono(29) - 47*mono(30) + 23*mono(42) - 30* &
     & mono(43) + 4*mono(44)) + g3eval(18)*logeval(6)*(3 - 6*mono(1) - 14*mono(14) + 32*mono(15) - 15*mono(16) - 12* &
     & mono(17) - 6*mono(28) + 44*mono(29) - 47*mono(30) + 23*mono(42) - 30*mono(43) + 4*mono(44)) + g3eval(13)*(2 - &
     &  25._dp/2._dp*mono(14) + mono(15) - 29._dp/2._dp*mono(28) - 11._dp/2._dp*mono(29) - 6*mono(30) + 15._dp/2._dp* &
     & mono(42) - 17*mono(43) + 3._dp/2._dp*mono(56) + 3._dp/2._dp*mono(57) + mono(1)*(-2 + 25._dp/2._dp*mono(14) - &
     &  mono(15) + 29._dp/2._dp*mono(28) + 11._dp/2._dp*mono(29) + 6*mono(30) - 15._dp/2._dp*mono(42) + 17*mono(43) - &
     &  3._dp/2._dp*mono(56) - 3._dp/2._dp*mono(57))) + g2eval(2)*logeval(6)*(-2 + 25._dp/2._dp*mono(14) - mono(15) + &
     &  29._dp/2._dp*mono(28) + 11._dp/2._dp*mono(29) + 6*mono(30) - 15._dp/2._dp*mono(42) + 17*mono(43) - 3._dp/ &
     & 2._dp*mono(56) - 3._dp/2._dp*mono(57) + mono(1)*(2 - 25._dp/2._dp*mono(14) + mono(15) - 29._dp/2._dp* &
     & mono(28) - 11._dp/2._dp*mono(29) - 6*mono(30) + 15._dp/2._dp*mono(42) - 17*mono(43) + 3._dp/2._dp*mono(56) + &
     &  3._dp/2._dp*mono(57))) + g4eval(16)*(-23 + 26*mono(1) - 5*mono(2) - 81._dp/2._dp*mono(14) + 61*mono(15) - 53* &
     & mono(16) + 24*mono(17) - 103*mono(28) + 331._dp/2._dp*mono(29) - 76*mono(30) - 249._dp/2._dp*mono(42) + 220* &
     & mono(43) - 105*mono(44) - 15*mono(56) + 35._dp/2._dp*mono(57) - 5*mono(58)) + g4eval(26)*(15._dp/2._dp - 7* &
     & mono(1) - 2*mono(2) + 20*mono(14) - 50*mono(15) + 37*mono(16) - 12*mono(17) + 36*mono(28) - 87*mono(29) + 45* &
     & mono(30) + 39*mono(42) - 82*mono(43) + 40*mono(44) + 7._dp/2._dp*mono(56) - 2*mono(57) - 2*mono(58)) + &
     &  g4eval(24)*(-mono(2) - 55._dp/2._dp*mono(14) + 65*mono(15) - 28*mono(16) - 12*mono(17) - 24*mono(28) + &
     &  187._dp/2._dp*mono(29) - 71*mono(30) + 31._dp/2._dp*mono(42) - 6*mono(43) - 9*mono(44) + 3._dp/2._dp* &
     & mono(57) - mono(58)) + g4eval(25)*(mono(2) + 55._dp/2._dp*mono(14) - 65*mono(15) + 28*mono(16) + 12*mono(17) + &
     &  24*mono(28) - 187._dp/2._dp*mono(29) + 71*mono(30) - 31._dp/2._dp*mono(42) + 6*mono(43) + 9*mono(44) - 3._dp/ &
     & 2._dp*mono(57) + mono(58)) + g4eval(9)*(27._dp/2._dp - 15*mono(1) + 3*mono(2) + 65._dp/2._dp*mono(14) - 21* &
     & mono(15) - 18*mono(16) + 12*mono(17) + 50*mono(28) - 139._dp/2._dp*mono(29) + 27*mono(30) + 47._dp/2._dp* &
     & mono(42) - 34*mono(43) + 15*mono(44) + 9._dp/2._dp*mono(56) - 13._dp/2._dp*mono(57) + 3*mono(58)) + &
     &  g4eval(13)*(19._dp/2._dp - 11*mono(1) + 3*mono(2) + 43._dp/2._dp*mono(14) + 17*mono(15) - 57*mono(16) + 24* &
     & mono(17) + 20*mono(28) + 11._dp/2._dp*mono(29) - 18*mono(30) - 33._dp/2._dp*mono(42) + 48*mono(43) - 27* &
     & mono(44) - 1._dp/2._dp*mono(56) - 3._dp/2._dp*mono(57) + 3*mono(58)) + g4eval(20)*(7._dp/2._dp - 7*mono(1) + &
     &  4*mono(2) + 6*mono(14) - 16*mono(15) + 25*mono(16) - 12*mono(17) + 5*mono(28) + 6*mono(29) - 5*mono(30) + 17* &
     & mono(42) - 26*mono(43) + 14*mono(44) + 5._dp/2._dp*mono(56) - 5*mono(57) + 4*mono(58)) + g4eval(19)*(-5._dp/ &
     & 2._dp + 5*mono(1) + 5*mono(2) - 16*mono(14) + 56*mono(15) - 25*mono(16) + 12*mono(17) - mono(28) + 28* &
     & mono(29) + 9*mono(30) + 3*mono(42) + 10*mono(43) + 8*mono(44) + 5._dp/2._dp*mono(56) - 3*mono(57) + 5* &
     & mono(58)) + g4eval(14)*(9._dp/2._dp - 9*mono(1) + 8*mono(2) - 67._dp/2._dp*mono(14) + 101*mono(15) - 40* &
     & mono(16) - 12*mono(17) - mono(28) + 191._dp/2._dp*mono(29) - 69*mono(30) + 107._dp/2._dp*mono(42) - 58* &
     & mono(43) + 23*mono(44) + 9._dp/2._dp*mono(56) - 15._dp/2._dp*mono(57) + 8*mono(58)) + zeta3*(-17._dp/2._dp - &
     &  3*mono(1) + 10*mono(2) - 17._dp/2._dp*mono(14) - 21*mono(15) + 64*mono(16) - 36*mono(17) - 123*mono(28) + &
     &  573._dp/2._dp*mono(29) - 159*mono(30) - 191._dp/2._dp*mono(42) + 198*mono(43) - 95*mono(44) - 17._dp/2._dp* &
     & mono(56) + 3._dp/2._dp*mono(57) + 10*mono(58)) + inv(2)**2*(g2eval(4)*(inv(5)*logeval(5)*(-18*mono(2) + &
     &  87._dp/2._dp*mono(3) - 89._dp/3._dp*mono(4) + 1._dp/2._dp*mono(5) + 18._dp/5._dp*mono(6) - 3*mono(14) - &
     &  71._dp/2._dp*mono(15) + 273._dp/2._dp*mono(16) - 1153._dp/6._dp*mono(17) + 745._dp/6._dp*mono(18) - 122._dp/ &
     & 5._dp*mono(19) - 6*mono(20) - 63._dp/2._dp*mono(28) + 129*mono(29) - 445._dp/2._dp*mono(30) + 1069._dp/6._dp* &
     & mono(31) - 239._dp/3._dp*mono(32) + 107._dp/2._dp*mono(33) - 28*mono(34) + 15*mono(42) - 373._dp/6._dp* &
     & mono(43) + 157._dp/2._dp*mono(44) - 403._dp/6._dp*mono(45) + 133._dp/2._dp*mono(46) - 32*mono(47) - 13._dp/ &
     & 6._dp*mono(56) - 115._dp/3._dp*mono(57) + 209._dp/2._dp*mono(58) - 89*mono(59) + 24*mono(60) - 82._dp/3._dp* &
     & mono(69) + 1169._dp/15._dp*mono(70) - 75*mono(71) + 24*mono(72) - 1._dp/15._dp*mono(83)) + logeval(6)*(1._dp/ &
     & 4._dp*inv(5)*mono(1) + inv(5)*(33._dp/2._dp*mono(2) - 157._dp/4._dp*mono(3) + 74._dp/3._dp*mono(4) + 3._dp/ &
     & 2._dp*mono(5) - 18._dp/5._dp*mono(6) + 13._dp/4._dp*mono(14) + 32*mono(15) - 493._dp/4._dp*mono(16) + &
     &  1057._dp/6._dp*mono(17) - 715._dp/6._dp*mono(18) + 127._dp/5._dp*mono(19) + 6*mono(20) + 59._dp/2._dp* &
     & mono(28) - 245._dp/2._dp*mono(29) + 451._dp/2._dp*mono(30) - 593._dp/3._dp*mono(31) + 281._dp/3._dp*mono(32) - &
     &  111._dp/2._dp*mono(33) + 28*mono(34) - 35._dp/2._dp*mono(42) + 457._dp/6._dp*mono(43) - 98*mono(44) + &
     &  439._dp/6._dp*mono(45) - 127._dp/2._dp*mono(46) + 31*mono(47) + 13._dp/6._dp*mono(56) + 499._dp/12._dp* &
     & mono(57) - 112*mono(58) + 377._dp/4._dp*mono(59) - 25*mono(60) + 331._dp/12._dp*mono(69) - 2353._dp/30._dp* &
     & mono(70) + 301._dp/4._dp*mono(71) - 24*mono(72) + 1._dp/15._dp*mono(83)))) + g3eval(20)*inv(9)**2*(379._dp/ &
     & 60._dp*mono(4) - 23._dp/2._dp*mono(5) + 17._dp/4._dp*mono(6) + mono(7) + 1441._dp/30._dp*mono(16) - 4051._dp/ &
     & 30._dp*mono(17) + 3389._dp/30._dp*mono(18) + 51*mono(19) - 155*mono(20) + 189._dp/2._dp*mono(21) - 16* &
     & mono(22) + 1456._dp/15._dp*mono(28) - 5732._dp/15._dp*mono(29) + 13673._dp/30._dp*mono(30) + 2254._dp/5._dp* &
     & mono(31) - 38867._dp/20._dp*mono(32) + 4977._dp/2._dp*mono(33) - 6967._dp/4._dp*mono(34) + 728*mono(35) - &
     &  339._dp/2._dp*mono(36) + 18*mono(37) - 896._dp/3._dp*mono(42) + 6334._dp/3._dp*mono(43) - 38635._dp/6._dp* &
     & mono(44) + 11905*mono(45) - 14796*mono(46) + 12464*mono(47) - 13831._dp/2._dp*mono(48) + 7189._dp/3._dp* &
     & mono(49) - 461*mono(50) + 36*mono(51) - 3532._dp/3._dp*mono(56) + 23060._dp/3._dp*mono(57) - 127241._dp/6._dp* &
     & mono(58) + 33130*mono(59) - 130713._dp/4._dp*mono(60) + 126961._dp/6._dp*mono(61) - 107093._dp/12._dp* &
     & mono(62) + 6967._dp/3._dp*mono(63) - 328*mono(64) + 18*mono(65) - 440._dp/3._dp*mono(69) + 4222._dp/3._dp* &
     & mono(70) - 13223._dp/3._dp*mono(71) + 41273._dp/6._dp*mono(72) - 184271._dp/30._dp*mono(73) + 9871._dp/3._dp* &
     & mono(74) - 2099._dp/2._dp*mono(75) + 369._dp/2._dp*mono(76) - 13*mono(77) - 2._dp/5._dp*mono(78) + 1076._dp/ &
     & 3._dp*mono(83) - 5476._dp/3._dp*mono(84) + 60316._dp/15._dp*mono(85) - 74996._dp/15._dp*mono(86) + 76887._dp/ &
     & 20._dp*mono(87) - 11303._dp/6._dp*mono(88) + 2341._dp/4._dp*mono(89) - 1678._dp/15._dp*mono(90) + 127._dp/ &
     & 10._dp*mono(91) - 4._dp/5._dp*mono(92) + 272._dp/15._dp*mono(97) - 1504._dp/15._dp*mono(98) + 1256._dp/5._dp* &
     & mono(99) - 5576._dp/15._dp*mono(100) + 5377._dp/15._dp*mono(101) - 1172._dp/5._dp*mono(102) + 1562._dp/15._dp* &
     & mono(103) - 454._dp/15._dp*mono(104) + 26._dp/5._dp*mono(105) - 2._dp/5._dp*mono(106)) + g2eval(5)*inv(9)**2* &
     & logeval(6)*(379._dp/60._dp*mono(4) - 23._dp/2._dp*mono(5) + 17._dp/4._dp*mono(6) + mono(7) + 1441._dp/30._dp* &
     & mono(16) - 4051._dp/30._dp*mono(17) + 3389._dp/30._dp*mono(18) + 51*mono(19) - 155*mono(20) + 189._dp/2._dp* &
     & mono(21) - 16*mono(22) + 1456._dp/15._dp*mono(28) - 5732._dp/15._dp*mono(29) + 13673._dp/30._dp*mono(30) + &
     &  2254._dp/5._dp*mono(31) - 38867._dp/20._dp*mono(32) + 4977._dp/2._dp*mono(33) - 6967._dp/4._dp*mono(34) + &
     &  728*mono(35) - 339._dp/2._dp*mono(36) + 18*mono(37) - 896._dp/3._dp*mono(42) + 6334._dp/3._dp*mono(43) - &
     &  38635._dp/6._dp*mono(44) + 11905*mono(45) - 14796*mono(46) + 12464*mono(47) - 13831._dp/2._dp*mono(48) + &
     &  7189._dp/3._dp*mono(49) - 461*mono(50) + 36*mono(51) - 3532._dp/3._dp*mono(56) + 23060._dp/3._dp*mono(57) - &
     &  127241._dp/6._dp*mono(58) + 33130*mono(59) - 130713._dp/4._dp*mono(60) + 126961._dp/6._dp*mono(61) - &
     &  107093._dp/12._dp*mono(62) + 6967._dp/3._dp*mono(63) - 328*mono(64) + 18*mono(65) - 440._dp/3._dp*mono(69) + &
     &  4222._dp/3._dp*mono(70) - 13223._dp/3._dp*mono(71) + 41273._dp/6._dp*mono(72) - 184271._dp/30._dp*mono(73) + &
     &  9871._dp/3._dp*mono(74) - 2099._dp/2._dp*mono(75) + 369._dp/2._dp*mono(76) - 13*mono(77) - 2._dp/5._dp* &
     & mono(78) + 1076._dp/3._dp*mono(83) - 5476._dp/3._dp*mono(84) + 60316._dp/15._dp*mono(85) - 74996._dp/15._dp* &
     & mono(86) + 76887._dp/20._dp*mono(87) - 11303._dp/6._dp*mono(88) + 2341._dp/4._dp*mono(89) - 1678._dp/15._dp* &
     & mono(90) + 127._dp/10._dp*mono(91) - 4._dp/5._dp*mono(92) + 272._dp/15._dp*mono(97) - 1504._dp/15._dp* &
     & mono(98) + 1256._dp/5._dp*mono(99) - 5576._dp/15._dp*mono(100) + 5377._dp/15._dp*mono(101) - 1172._dp/5._dp* &
     & mono(102) + 1562._dp/15._dp*mono(103) - 454._dp/15._dp*mono(104) + 26._dp/5._dp*mono(105) - 2._dp/5._dp* &
     & mono(106)) + g2eval(5)*inv(9)**2*logeval(5)*(-379._dp/60._dp*mono(4) + 23._dp/2._dp*mono(5) - 17._dp/4._dp* &
     & mono(6) - mono(7) - 1441._dp/30._dp*mono(16) + 4051._dp/30._dp*mono(17) - 3389._dp/30._dp*mono(18) - 51* &
     & mono(19) + 155*mono(20) - 189._dp/2._dp*mono(21) + 16*mono(22) - 1456._dp/15._dp*mono(28) + 5732._dp/15._dp* &
     & mono(29) - 13673._dp/30._dp*mono(30) - 2254._dp/5._dp*mono(31) + 38867._dp/20._dp*mono(32) - 4977._dp/2._dp* &
     & mono(33) + 6967._dp/4._dp*mono(34) - 728*mono(35) + 339._dp/2._dp*mono(36) - 18*mono(37) + 896._dp/3._dp* &
     & mono(42) - 6334._dp/3._dp*mono(43) + 38635._dp/6._dp*mono(44) - 11905*mono(45) + 14796*mono(46) - 12464* &
     & mono(47) + 13831._dp/2._dp*mono(48) - 7189._dp/3._dp*mono(49) + 461*mono(50) - 36*mono(51) + 3532._dp/3._dp* &
     & mono(56) - 23060._dp/3._dp*mono(57) + 127241._dp/6._dp*mono(58) - 33130*mono(59) + 130713._dp/4._dp*mono(60) - &
     &  126961._dp/6._dp*mono(61) + 107093._dp/12._dp*mono(62) - 6967._dp/3._dp*mono(63) + 328*mono(64) - 18* &
     & mono(65) + 440._dp/3._dp*mono(69) - 4222._dp/3._dp*mono(70) + 13223._dp/3._dp*mono(71) - 41273._dp/6._dp* &
     & mono(72) + 184271._dp/30._dp*mono(73) - 9871._dp/3._dp*mono(74) + 2099._dp/2._dp*mono(75) - 369._dp/2._dp* &
     & mono(76) + 13*mono(77) + 2._dp/5._dp*mono(78) - 1076._dp/3._dp*mono(83) + 5476._dp/3._dp*mono(84) - 60316._dp/ &
     & 15._dp*mono(85) + 74996._dp/15._dp*mono(86) - 76887._dp/20._dp*mono(87) + 11303._dp/6._dp*mono(88) - 2341._dp/ &
     & 4._dp*mono(89) + 1678._dp/15._dp*mono(90) - 127._dp/10._dp*mono(91) + 4._dp/5._dp*mono(92) - 272._dp/15._dp* &
     & mono(97) + 1504._dp/15._dp*mono(98) - 1256._dp/5._dp*mono(99) + 5576._dp/15._dp*mono(100) - 5377._dp/15._dp* &
     & mono(101) + 1172._dp/5._dp*mono(102) - 1562._dp/15._dp*mono(103) + 454._dp/15._dp*mono(104) - 26._dp/5._dp* &
     & mono(105) + 2._dp/5._dp*mono(106)) + g3eval(19)*inv(9)**2*(-379._dp/30._dp*mono(4) + 23*mono(5) - 17._dp/ &
     & 2._dp*mono(6) - 2*mono(7) - 1441._dp/15._dp*mono(16) + 4051._dp/15._dp*mono(17) - 3389._dp/15._dp*mono(18) - &
     &  102*mono(19) + 310*mono(20) - 189*mono(21) + 32*mono(22) - 2912._dp/15._dp*mono(28) + 11464._dp/15._dp* &
     & mono(29) - 13673._dp/15._dp*mono(30) - 4508._dp/5._dp*mono(31) + 38867._dp/10._dp*mono(32) - 4977*mono(33) + &
     &  6967._dp/2._dp*mono(34) - 1456*mono(35) + 339*mono(36) - 36*mono(37) + 1792._dp/3._dp*mono(42) - 12668._dp/ &
     & 3._dp*mono(43) + 38635._dp/3._dp*mono(44) - 23810*mono(45) + 29592*mono(46) - 24928*mono(47) + 13831* &
     & mono(48) - 14378._dp/3._dp*mono(49) + 922*mono(50) - 72*mono(51) + 7064._dp/3._dp*mono(56) - 46120._dp/3._dp* &
     & mono(57) + 127241._dp/3._dp*mono(58) - 66260*mono(59) + 130713._dp/2._dp*mono(60) - 126961._dp/3._dp* &
     & mono(61) + 107093._dp/6._dp*mono(62) - 13934._dp/3._dp*mono(63) + 656*mono(64) - 36*mono(65) + 880._dp/3._dp* &
     & mono(69) - 8444._dp/3._dp*mono(70) + 26446._dp/3._dp*mono(71) - 41273._dp/3._dp*mono(72) + 184271._dp/15._dp* &
     & mono(73) - 19742._dp/3._dp*mono(74) + 2099*mono(75) - 369*mono(76) + 26*mono(77) + 4._dp/5._dp*mono(78) - &
     &  2152._dp/3._dp*mono(83) + 10952._dp/3._dp*mono(84) - 120632._dp/15._dp*mono(85) + 149992._dp/15._dp* &
     & mono(86) - 76887._dp/10._dp*mono(87) + 11303._dp/3._dp*mono(88) - 2341._dp/2._dp*mono(89) + 3356._dp/15._dp* &
     & mono(90) - 127._dp/5._dp*mono(91) + 8._dp/5._dp*mono(92) - 544._dp/15._dp*mono(97) + 3008._dp/15._dp* &
     & mono(98) - 2512._dp/5._dp*mono(99) + 11152._dp/15._dp*mono(100) - 10754._dp/15._dp*mono(101) + 2344._dp/5._dp* &
     & mono(102) - 3124._dp/15._dp*mono(103) + 908._dp/15._dp*mono(104) - 52._dp/5._dp*mono(105) + 4._dp/5._dp* &
     & mono(106)) + g3eval(18)*inv(5)*inv(9)**2*(5._dp/4._dp*mono(5) + 23._dp/2._dp*mono(6) - 151._dp/4._dp*mono(7) + &
     &  116._dp/3._dp*mono(8) - 16*mono(9) + 12._dp/5._dp*mono(10) + 485._dp/4._dp*mono(18) - 423*mono(19) + &
     &  7375._dp/12._dp*mono(20) - 2875._dp/6._dp*mono(21) + 3208._dp/15._dp*mono(22) - 289._dp/5._dp*mono(23) + &
     &  54._dp/5._dp*mono(24) + 4*mono(29) + 182*mono(30) - 731*mono(31) + 8041._dp/6._dp*mono(32) - 6017._dp/4._dp* &
     & mono(33) + 17936._dp/15._dp*mono(34) - 48611._dp/60._dp*mono(35) + 2417._dp/5._dp*mono(36) - 1002._dp/5._dp* &
     & mono(37) + 212._dp/5._dp*mono(38) + 36*mono(42) + 126*mono(43) - 943*mono(44) + 6737._dp/3._dp*mono(45) - &
     &  9725._dp/4._dp*mono(46) + 12407._dp/30._dp*mono(47) + 116237._dp/60._dp*mono(48) - 12182._dp/5._dp*mono(49) + &
     &  21712._dp/15._dp*mono(50) - 2268._dp/5._dp*mono(51) + 62*mono(52) + 216*mono(56) - 1150*mono(57) + 3621* &
     & mono(58) - 21259._dp/3._dp*mono(59) + 26896._dp/3._dp*mono(60) - 96511._dp/12._dp*mono(61) + 11005._dp/2._dp* &
     & mono(62) - 34583._dp/12._dp*mono(63) + 3284._dp/3._dp*mono(64) - 262*mono(65) + 28*mono(66) - 32*mono(69) + &
     &  4418._dp/3._dp*mono(70) - 6315*mono(71) + 12913*mono(72) - 194087._dp/12._dp*mono(73) + 66782._dp/5._dp* &
     & mono(74) - 86851._dp/12._dp*mono(75) + 14635._dp/6._dp*mono(76) - 452*mono(77) + 33*mono(78) + 1736._dp/3._dp* &
     & mono(83) - 2294*mono(84) + 3753*mono(85) - 47992._dp/15._dp*mono(86) + 13747._dp/10._dp*mono(87) - 4577._dp/ &
     & 60._dp*mono(88) - 226*mono(89) + 433._dp/4._dp*mono(90) - 17*mono(91) + 1204._dp/3._dp*mono(97) - 9588._dp/ &
     & 5._dp*mono(98) + 19422._dp/5._dp*mono(99) - 21568._dp/5._dp*mono(100) + 170171._dp/60._dp*mono(101) - &
     &  33193._dp/30._dp*mono(102) + 953._dp/4._dp*mono(103) - 22*mono(104) + 16._dp/15._dp*mono(110) - 32._dp/ &
     & 15._dp*mono(111) + 8._dp/5._dp*mono(112) - 8._dp/15._dp*mono(113) + 1._dp/15._dp*mono(114))) + logeval(6)**2* &
     & (-368._dp/15._dp*inv(5)*inv(8)**2*mono(1) + inv(5)*inv(8)**2*(48*mono(2) + 236._dp/15._dp*mono(3) - 1784._dp/ &
     & 15._dp*mono(4) + 661._dp/5._dp*mono(5) - 1027._dp/15._dp*mono(6) + 351._dp/20._dp*mono(7) - 9._dp/5._dp* &
     & mono(8) - 128._dp/15._dp*mono(14) + 766._dp/3._dp*mono(15) - 19654._dp/15._dp*mono(16) + 74279._dp/30._dp* &
     & mono(17) - 33881._dp/15._dp*mono(18) + 10767._dp/10._dp*mono(19) - 15631._dp/60._dp*mono(20) + 269._dp/10._dp* &
     & mono(21) - 3._dp/5._dp*mono(22) + 766._dp/3._dp*mono(28) - 4426._dp/3._dp*mono(29) + 14542._dp/5._dp* &
     & mono(30) - 183761._dp/60._dp*mono(31) + 2020*mono(32) - 14209._dp/15._dp*mono(33) + 2034._dp/5._dp*mono(34) - &
     &  1467._dp/10._dp*mono(35) + 121._dp/5._dp*mono(36) - 568._dp/3._dp*mono(42) + 5045._dp/6._dp*mono(43) - &
     &  7297._dp/4._dp*mono(44) + 22099._dp/12._dp*mono(45) - 13073._dp/15._dp*mono(46) + 487._dp/20._dp*mono(47) + &
     &  2699._dp/10._dp*mono(48) - 1733._dp/10._dp*mono(49) + 43*mono(50) + 454._dp/3._dp*mono(56) - 305._dp/6._dp* &
     & mono(57) - 4251._dp/4._dp*mono(58) + 25109._dp/12._dp*mono(59) - 22625._dp/12._dp*mono(60) + 3551._dp/4._dp* &
     & mono(61) - 389._dp/2._dp*mono(62) - 27._dp/4._dp*mono(63) + 20*mono(64) + 1076._dp/3._dp*mono(69) - 36239._dp/ &
     & 30._dp*mono(70) + 6445._dp/4._dp*mono(71) - 49939._dp/60._dp*mono(72) - 15599._dp/60._dp*mono(73) + 8901._dp/ &
     & 20._dp*mono(74) - 3279._dp/20._dp*mono(75) + 71._dp/5._dp*mono(76) - 1._dp/5._dp*mono(77) + 8._dp/15._dp* &
     & mono(83) - 97._dp/2._dp*mono(84) + 6107._dp/20._dp*mono(85) - 7867._dp/15._dp*mono(86) + 20569._dp/60._dp* &
     & mono(87) - 879._dp/20._dp*mono(88) - 1477._dp/30._dp*mono(89) + 41._dp/10._dp*mono(90) - 2._dp/5._dp* &
     & mono(91) - 9*mono(98) + 394._dp/15._dp*mono(99) - 1087._dp/30._dp*mono(100) + 213._dp/4._dp*mono(101) - &
     &  399._dp/10._dp*mono(102) + 101._dp/30._dp*mono(103) + 1._dp/5._dp*mono(104) - 1._dp/5._dp*mono(105) + 8._dp/ &
     & 15._dp*mono(114) - 14._dp/15._dp*mono(115) + 3._dp/5._dp*mono(116) - 1._dp/5._dp*mono(117))) + logeval(5)* &
     & (g3eval(18)*(-3 + 6*mono(1) + 14*mono(14) - 32*mono(15) + 15*mono(16) + 12*mono(17) + 6*mono(28) - 44* &
     & mono(29) + 47*mono(30) - 23*mono(42) + 30*mono(43) - 4*mono(44)) + g3eval(16)*(1 - 2*mono(1) - 4*mono(14) + 4* &
     & mono(15) + 9*mono(16) - 12*mono(17) - 10*mono(28) + 36*mono(29) - 29*mono(30) + 7*mono(42) - 6*mono(43) - 2* &
     & mono(44)) + g2eval(2)*(2 - 25._dp/2._dp*mono(14) + mono(15) - 29._dp/2._dp*mono(28) - 11._dp/2._dp*mono(29) - &
     &  6*mono(30) + 15._dp/2._dp*mono(42) - 17*mono(43) + 3._dp/2._dp*mono(56) + 3._dp/2._dp*mono(57) + mono(1)*(- &
     & 2 + 25._dp/2._dp*mono(14) - mono(15) + 29._dp/2._dp*mono(28) + 11._dp/2._dp*mono(29) + 6*mono(30) - 15._dp/ &
     & 2._dp*mono(42) + 17*mono(43) - 3._dp/2._dp*mono(56) - 3._dp/2._dp*mono(57))) + logeval(6)*(916._dp/15._dp* &
     & inv(5)*inv(8)**2*mono(1) + inv(5)*inv(8)**2*(-136*mono(2) + 278._dp/15._dp*mono(3) + 3118._dp/15._dp*mono(4) - &
     &  5113._dp/20._dp*mono(5) + 2039._dp/15._dp*mono(6) - 351._dp/10._dp*mono(7) + 18._dp/5._dp*mono(8) + 436._dp/ &
     & 15._dp*mono(14) - 1652._dp/3._dp*mono(15) + 41258._dp/15._dp*mono(16) - 78719._dp/15._dp*mono(17) + &
     &  291373._dp/60._dp*mono(18) - 23529._dp/10._dp*mono(19) + 17401._dp/30._dp*mono(20) - 304._dp/5._dp*mono(21) + &
     &  6._dp/5._dp*mono(22) - 1532._dp/3._dp*mono(28) + 9116._dp/3._dp*mono(29) - 29774._dp/5._dp*mono(30) + &
     &  178661._dp/30._dp*mono(31) - 7077._dp/2._dp*mono(32) + 87047._dp/60._dp*mono(33) - 3173._dp/5._dp*mono(34) + &
     &  1327._dp/5._dp*mono(35) - 242._dp/5._dp*mono(36) + 1160._dp/3._dp*mono(42) - 4565._dp/3._dp*mono(43) + &
     &  6265._dp/2._dp*mono(44) - 19027._dp/6._dp*mono(45) + 99139._dp/60._dp*mono(46) - 2837._dp/10._dp*mono(47) - &
     &  1789._dp/5._dp*mono(48) + 1513._dp/5._dp*mono(49) - 86*mono(50) - 812._dp/3._dp*mono(56) + 293._dp/3._dp* &
     & mono(57) + 3827._dp/2._dp*mono(58) - 22625._dp/6._dp*mono(59) + 20495._dp/6._dp*mono(60) - 6817._dp/4._dp* &
     & mono(61) + 448*mono(62) - 41._dp/2._dp*mono(63) - 40*mono(64) - 2116._dp/3._dp*mono(69) + 35879._dp/15._dp* &
     & mono(70) - 6441._dp/2._dp*mono(71) + 52099._dp/30._dp*mono(72) + 22513._dp/60._dp*mono(73) - 3998._dp/5._dp* &
     & mono(74) + 3129._dp/10._dp*mono(75) - 207._dp/5._dp*mono(76) + 2._dp/5._dp*mono(77) - 16._dp/15._dp*mono(83) + &
     &  97*mono(84) - 6047._dp/10._dp*mono(85) + 15644._dp/15._dp*mono(86) - 10472._dp/15._dp*mono(87) + 2153._dp/ &
     & 20._dp*mono(88) + 1282._dp/15._dp*mono(89) - 51._dp/5._dp*mono(90) + 4._dp/5._dp*mono(91) + 18*mono(98) - &
     &  788._dp/15._dp*mono(99) + 1087._dp/15._dp*mono(100) - 423._dp/4._dp*mono(101) + 399._dp/5._dp*mono(102) - &
     &  131._dp/15._dp*mono(103) - 2._dp/5._dp*mono(104) + 2._dp/5._dp*mono(105) - 16._dp/15._dp*mono(114) + 28._dp/ &
     & 15._dp*mono(115) - 6._dp/5._dp*mono(116) + 2._dp/5._dp*mono(117))) + inv(5)*inv(8)**2*inv(9)**2*logeval(5)*(6* &
     & mono(5) - 20*mono(6) + 25*mono(7) - 15*mono(8) + 35._dp/8._dp*mono(9) - 1._dp/2._dp*mono(10) + 48*mono(17) - &
     &  186*mono(18) + 492*mono(19) - 1251*mono(20) + 2013*mono(21) - 14445._dp/8._dp*mono(22) + 3565._dp/4._dp* &
     & mono(23) - 455._dp/2._dp*mono(24) + 47._dp/2._dp*mono(25) + 96*mono(29) - 392*mono(30) + 2252*mono(31) - &
     &  10020*mono(32) + 22822*mono(33) - 59009._dp/2._dp*mono(34) + 93785._dp/4._dp*mono(35) - 47563._dp/4._dp* &
     & mono(36) + 7701._dp/2._dp*mono(37) - 1447._dp/2._dp*mono(38) + 87._dp/2._dp*mono(39) + 6*mono(40) + 224* &
     & mono(42) + 1832*mono(43) - 17268*mono(44) + 51800*mono(45) - 85626*mono(46) + 549257._dp/6._dp*mono(47) - &
     &  274567._dp/4._dp*mono(48) + 451199._dp/12._dp*mono(49) - 89401._dp/6._dp*mono(50) + 7743._dp/2._dp*mono(51) - &
     &  1327._dp/3._dp*mono(52) - 123._dp/2._dp*mono(53) + 24*mono(54) + 2848*mono(56) - 21608*mono(57) + 65076* &
     & mono(58) - 324316._dp/3._dp*mono(59) + 330470._dp/3._dp*mono(60) - 425411._dp/6._dp*mono(61) + 110591._dp/ &
     & 4._dp*mono(62) - 5231*mono(63) + 178._dp/3._dp*mono(64) - 1093._dp/3._dp*mono(65) + 1021._dp/2._dp*mono(66) - &
     &  419._dp/2._dp*mono(67) + 36*mono(68) - 2080*mono(69) + 28552._dp/3._dp*mono(70) - 19124*mono(71) + 60436._dp/ &
     & 3._dp*mono(72) - 33586._dp/3._dp*mono(73) + 46978._dp/15._dp*mono(74) - 6143._dp/6._dp*mono(75) + 2983._dp/ &
     & 5._dp*mono(76) + 4769._dp/15._dp*mono(77) - 14729._dp/20._dp*mono(78) + 2484._dp/5._dp*mono(79) - 1733._dp/ &
     & 10._dp*mono(80) + 119._dp/5._dp*mono(81) - 992._dp/3._dp*mono(83) + 5496*mono(84) - 73996._dp/3._dp*mono(85) + &
     &  809464._dp/15._dp*mono(86) - 1.059896e6_dp/15._dp*mono(87) + 307621._dp/5._dp*mono(88) - 193257._dp/5._dp* &
     & mono(89) + 221987._dp/12._dp*mono(90) - 396509._dp/60._dp*mono(91) + 7468._dp/5._dp*mono(92) - 673._dp/6._dp* &
     & mono(93) - 349._dp/10._dp*mono(94) + 26._dp/5._dp*mono(95) + 8384._dp/3._dp*mono(97) - 75424._dp/5._dp* &
     & mono(98) + 176536._dp/5._dp*mono(99) - 674668._dp/15._dp*mono(100) + 30538*mono(101) - 33863._dp/6._dp* &
     & mono(102) - 500533._dp/60._dp*mono(103) + 509723._dp/60._dp*mono(104) - 12530._dp/3._dp*mono(105) + 18782._dp/ &
     & 15._dp*mono(106) - 1091._dp/5._dp*mono(107) + 179._dp/10._dp*mono(108) - 6._dp/5._dp*mono(109) + 128._dp/ &
     & 15._dp*mono(110) - 7696._dp/15._dp*mono(111) + 19272._dp/5._dp*mono(112) - 168944._dp/15._dp*mono(113) + &
     &  259366._dp/15._dp*mono(114) - 92171._dp/6._dp*mono(115) + 31095._dp/4._dp*mono(116) - 17789._dp/10._dp* &
     & mono(117) - 6521._dp/30._dp*mono(118) + 10197._dp/40._dp*mono(119) - 68*mono(120) + 91._dp/10._dp*mono(121) - &
     &  4._dp/5._dp*mono(122) - 96*mono(124) + 7744._dp/15._dp*mono(125) - 19264._dp/15._dp*mono(126) + 32128._dp/ &
     & 15._dp*mono(127) - 38747._dp/15._dp*mono(128) + 31726._dp/15._dp*mono(129) - 10961._dp/10._dp*mono(130) + &
     &  40063._dp/120._dp*mono(131) - 499._dp/10._dp*mono(132) - 7._dp/30._dp*mono(133) + 7._dp/5._dp*mono(134) - &
     &  1._dp/5._dp*mono(135) + 128._dp/15._dp*mono(139) - 32*mono(140) + 784._dp/15._dp*mono(141) - 736._dp/15._dp* &
     & mono(142) + 144._dp/5._dp*mono(143) - 158._dp/15._dp*mono(144) + 11._dp/5._dp*mono(145) - 1._dp/5._dp* &
     & mono(146))) + logeval(1)*(logeval(1)*(-2281._dp/15._dp*inv(5)*inv(8)**2*mono(1) + inv(5)*inv(8)**2*(650* &
     & mono(2) - 34771._dp/30._dp*mono(3) + 33349._dp/30._dp*mono(4) - 49443._dp/80._dp*mono(5) + 11929._dp/60._dp* &
     & mono(6) - 683._dp/20._dp*mono(7) + 12._dp/5._dp*mono(8) - 2041._dp/15._dp*mono(14) - 901._dp/3._dp*mono(15) + &
     &  63689._dp/30._dp*mono(16) - 232579._dp/60._dp*mono(17) + 885083._dp/240._dp*mono(18) - 83949._dp/40._dp* &
     & mono(19) + 21659._dp/30._dp*mono(20) - 686._dp/5._dp*mono(21) + 54._dp/5._dp*mono(22) - 2707._dp/3._dp* &
     & mono(28) + 2845._dp/3._dp*mono(29) + 73961._dp/20._dp*mono(30) - 301781._dp/30._dp*mono(31) + 88333._dp/8._dp* &
     & mono(32) - 1.597163e6_dp/240._dp*mono(33) + 46137._dp/20._dp*mono(34) - 4329._dp/10._dp*mono(35) + 167._dp/ &
     & 5._dp*mono(36) - 7121._dp/3._dp*mono(42) + 7913*mono(43) - 42733._dp/4._dp*mono(44) + 69931._dp/12._dp* &
     & mono(45) + 339529._dp/240._dp*mono(46) - 76281._dp/20._dp*mono(47) + 32197._dp/15._dp*mono(48) - 5201._dp/ &
     & 10._dp*mono(49) + 44*mono(50) - 1149*mono(56) + 4647*mono(57) - 108943._dp/12._dp*mono(58) + 117545._dp/ &
     & 12._dp*mono(59) - 10977._dp/2._dp*mono(60) + 14787._dp/16._dp*mono(61) + 6233._dp/12._dp*mono(62) - 977._dp/ &
     & 4._dp*mono(63) + 19*mono(64) + 222*mono(69) - 736*mono(70) + 1159._dp/4._dp*mono(71) + 1308*mono(72) - &
     &  99731._dp/48._dp*mono(73) + 28423._dp/24._dp*mono(74) - 174*mono(75) - 111._dp/2._dp*mono(76) + 10*mono(83) - &
     &  45*mono(84) + 151*mono(85) - 943._dp/4._dp*mono(86) + 467._dp/8._dp*mono(87) + 2137._dp/16._dp*mono(88) - &
     &  343._dp/4._dp*mono(89) - 3._dp/2._dp*mono(90) - 5*mono(99) + 10*mono(100) + 37._dp/16._dp*mono(101) - 33._dp/ &
     & 4._dp*mono(102) - 3._dp/2._dp*mono(103))) + inv(5)*inv(8)**2*inv(9)**2*logeval(5)*(-40*mono(5) + 192*mono(6) - &
     &  364*mono(7) + 348*mono(8) - 357._dp/2._dp*mono(9) + 47*mono(10) - 5*mono(11) - 280*mono(17) + 1680*mono(18) - &
     &  4248*mono(19) + 5208*mono(20) - 5969._dp/2._dp*mono(21) + 424*mono(22) + 635._dp/2._dp*mono(23) - 281._dp/ &
     & 2._dp*mono(24) + 16*mono(25) - 576*mono(29) + 4216*mono(30) - 13368*mono(31) + 18592*mono(32) - 8932* &
     & mono(33) - 9009._dp/2._dp*mono(34) + 6335*mono(35) - 2371._dp/2._dp*mono(36) - 2533._dp/2._dp*mono(37) + 862* &
     & mono(38) - 489._dp/2._dp*mono(39) + 30*mono(40) - 64*mono(42) + 400*mono(43) - 12160*mono(44) + 34600* &
     & mono(45) - 26336*mono(46) - 99716._dp/3._dp*mono(47) + 181097._dp/2._dp*mono(48) - 281044._dp/3._dp*mono(49) + &
     &  350273._dp/6._dp*mono(50) - 24401*mono(51) + 20939._dp/3._dp*mono(52) - 1272*mono(53) + 120*mono(54) - 1280* &
     & mono(56) - 31536*mono(57) + 176976*mono(58) - 1.291504e6_dp/3._dp*mono(59) + 1.9022e6_dp/3._dp*mono(60) - &
     &  1.93729e6_dp/3._dp*mono(61) + 491250*mono(62) - 582853._dp/2._dp*mono(63) + 408175._dp/3._dp*mono(64) - &
     &  146572._dp/3._dp*mono(65) + 12745*mono(66) - 4285._dp/2._dp*mono(67) + 180*mono(68) - 30848*mono(69) + &
     &  496384._dp/3._dp*mono(70) - 403048*mono(71) + 1.711792e6_dp/3._dp*mono(72) - 1.50358e6_dp/3._dp*mono(73) + &
     &  3.835732e6_dp/15._dp*mono(74) - 93865._dp/3._dp*mono(75) - 645581._dp/10._dp*mono(76) + 916316._dp/15._dp* &
     & mono(77) - 295633._dp/10._dp*mono(78) + 44081._dp/5._dp*mono(79) - 7856._dp/5._dp*mono(80) + 596._dp/5._dp* &
     & mono(81) - 35072._dp/3._dp*mono(83) + 81472*mono(84) - 790048._dp/3._dp*mono(85) + 7.535536e6_dp/15._dp* &
     & mono(86) - 9.325184e6_dp/15._dp*mono(87) + 2.613064e6_dp/5._dp*mono(88) - 3.039661e6_dp/10._dp*mono(89) + &
     &  359234._dp/3._dp*mono(90) - 833713._dp/30._dp*mono(91) + 9019._dp/10._dp*mono(92) + 4696._dp/3._dp*mono(93) - &
     &  4271._dp/10._dp*mono(94) + 134._dp/5._dp*mono(95) + 31040._dp/3._dp*mono(97) - 281456._dp/5._dp*mono(98) + &
     &  635944._dp/5._dp*mono(99) - 2.163712e6_dp/15._dp*mono(100) + 61704*mono(101) + 136748._dp/3._dp*mono(102) - &
     &  2.537141e6_dp/30._dp*mono(103) + 883583._dp/15._dp*mono(104) - 142471._dp/6._dp*mono(105) + 85748._dp/15._dp* &
     & mono(106) - 3619._dp/5._dp*mono(107) + 188._dp/5._dp*mono(108) - 24._dp/5._dp*mono(109) + 4352._dp/15._dp* &
     & mono(110) - 47344._dp/15._dp*mono(111) + 82328._dp/5._dp*mono(112) - 649496._dp/15._dp*mono(113) + 952744._dp/ &
     & 15._dp*mono(114) - 161722._dp/3._dp*mono(115) + 24627*mono(116) - 33201._dp/10._dp*mono(117) - 34552._dp/ &
     & 15._dp*mono(118) + 13247._dp/10._dp*mono(119) - 298*mono(120) + 359._dp/10._dp*mono(121) - 16._dp/5._dp* &
     & mono(122) - 288*mono(124) + 23296._dp/15._dp*mono(125) - 58816._dp/15._dp*mono(126) + 101092._dp/15._dp* &
     & mono(127) - 126308._dp/15._dp*mono(128) + 107044._dp/15._dp*mono(129) - 19152._dp/5._dp*mono(130) + 18179._dp/ &
     & 15._dp*mono(131) - 938._dp/5._dp*mono(132) - 43._dp/30._dp*mono(133) + 28._dp/5._dp*mono(134) - 4._dp/5._dp* &
     & mono(135) + 512._dp/15._dp*mono(139) - 128*mono(140) + 3136._dp/15._dp*mono(141) - 2944._dp/15._dp*mono(142) + &
     &  576._dp/5._dp*mono(143) - 632._dp/15._dp*mono(144) + 44._dp/5._dp*mono(145) - 4._dp/5._dp*mono(146)) + &
     &  inv(5)*inv(8)**2*inv(9)**2*logeval(6)*(80*mono(5) - 384*mono(6) + 728*mono(7) - 696*mono(8) + 357*mono(9) - &
     &  94*mono(10) + 10*mono(11) + 600*mono(17) - 3496*mono(18) + 8792*mono(19) - 11932*mono(20) + 19049._dp/2._dp* &
     & mono(21) - 9355._dp/2._dp*mono(22) + 2933._dp/2._dp*mono(23) - 591._dp/2._dp*mono(24) + 31*mono(25) + 1216* &
     & mono(29) - 8248*mono(30) + 26104*mono(31) - 45728*mono(32) + 50516*mono(33) - 82207._dp/2._dp*mono(34) + &
     &  29153*mono(35) - 36319._dp/2._dp*mono(36) + 16879._dp/2._dp*mono(37) - 2518*mono(38) + 853._dp/2._dp* &
     & mono(39) - 30*mono(40) + 704*mono(42) - 1424*mono(43) + 3968*mono(44) + 4376*mono(45) - 58688*mono(46) + &
     &  456500._dp/3._dp*mono(47) - 415273._dp/2._dp*mono(48) + 531268._dp/3._dp*mono(49) - 606317._dp/6._dp* &
     & mono(50) + 39561*mono(51) - 31220._dp/3._dp*mono(52) + 1659*mono(53) - 120*mono(54) + 4608*mono(56) + 13616* &
     & mono(57) - 140176*mono(58) + 1.210672e6_dp/3._dp*mono(59) - 1.986968e6_dp/3._dp*mono(60) + 2.215978e6_dp/ &
     & 3._dp*mono(61) - 608090*mono(62) + 767605._dp/2._dp*mono(63) - 557986._dp/3._dp*mono(64) + 201694._dp/3._dp* &
     & mono(65) - 17003*mono(66) + 5285._dp/2._dp*mono(67) - 180*mono(68) + 35712*mono(69) - 590080._dp/3._dp* &
     & mono(70) + 489576*mono(71) - 2.113648e6_dp/3._dp*mono(72) + 1.86718e6_dp/3._dp*mono(73) - 4.611172e6_dp/ &
     & 15._dp*mono(74) + 46609._dp/3._dp*mono(75) + 1.045021e6_dp/10._dp*mono(76) - 1.362011e6_dp/15._dp*mono(77) + &
     &  423473._dp/10._dp*mono(78) - 60316._dp/5._dp*mono(79) + 9881._dp/5._dp*mono(80) - 596._dp/5._dp*mono(81) + &
     &  43520._dp/3._dp*mono(83) - 101056*mono(84) + 973408._dp/3._dp*mono(85) - 9.228016e6_dp/15._dp*mono(86) + &
     &  1.1350784e7_dp/15._dp*mono(87) - 3.142264e6_dp/5._dp*mono(88) + 3.542781e6_dp/10._dp*mono(89) - 385538._dp/ &
     & 3._dp*mono(90) + 670903._dp/30._dp*mono(91) + 36131._dp/10._dp*mono(92) - 9064._dp/3._dp*mono(93) + 6291._dp/ &
     & 10._dp*mono(94) - 134._dp/5._dp*mono(95) - 29120._dp/3._dp*mono(97) + 258416._dp/5._dp*mono(98) - 556584._dp/ &
     & 5._dp*mono(99) + 1.648192e6_dp/15._dp*mono(100) - 11112*mono(101) - 290012._dp/3._dp*mono(102) + &
     &  3.577781e6_dp/30._dp*mono(103) - 1.105103e6_dp/15._dp*mono(104) + 160843._dp/6._dp*mono(105) - 81428._dp/ &
     & 15._dp*mono(106) + 2014._dp/5._dp*mono(107) + 97._dp/5._dp*mono(108) + 24._dp/5._dp*mono(109) - 4352._dp/ &
     & 15._dp*mono(110) + 47344._dp/15._dp*mono(111) - 80728._dp/5._dp*mono(112) + 619736._dp/15._dp*mono(113) - &
     &  872584._dp/15._dp*mono(114) + 137122._dp/3._dp*mono(115) - 16747*mono(116) - 14519._dp/10._dp*mono(117) + &
     &  60247._dp/15._dp*mono(118) - 8066._dp/5._dp*mono(119) + 291*mono(120) - 289._dp/10._dp*mono(121) + 16._dp/ &
     & 5._dp*mono(122) + 288*mono(124) - 23296._dp/15._dp*mono(125) + 58816._dp/15._dp*mono(126) - 100492._dp/15._dp* &
     & mono(127) + 123188._dp/15._dp*mono(128) - 100624._dp/15._dp*mono(129) + 16972._dp/5._dp*mono(130) - 29323._dp/ &
     & 30._dp*mono(131) + 618._dp/5._dp*mono(132) + 253._dp/30._dp*mono(133) - 28._dp/5._dp*mono(134) + 4._dp/5._dp* &
     & mono(135) - 512._dp/15._dp*mono(139) + 128*mono(140) - 3136._dp/15._dp*mono(141) + 2944._dp/15._dp*mono(142) - &
     &  576._dp/5._dp*mono(143) + 632._dp/15._dp*mono(144) - 44._dp/5._dp*mono(145) + 4._dp/5._dp*mono(146)))) + &
     &  inv(2)*(inv(2)*logeval(3)*(logeval(6)*(-28*inv(5)*inv(8)**2*mono(1) + inv(5)*inv(8)**2*(-32*mono(2) + 322* &
     & mono(3) - 1322._dp/3._dp*mono(4) + 403._dp/12._dp*mono(5) + 4061._dp/10._dp*mono(6) - 24367._dp/60._dp* &
     & mono(7) + 2726._dp/15._dp*mono(8) - 403._dp/10._dp*mono(9) + 18._dp/5._dp*mono(10) - 44*mono(14) - 68* &
     & mono(15) + 554*mono(16) - 2918._dp/3._dp*mono(17) + 9311._dp/12._dp*mono(18) - 4639._dp/60._dp*mono(19) - &
     &  9221._dp/20._dp*mono(20) + 8867._dp/20._dp*mono(21) - 917._dp/5._dp*mono(22) + 351._dp/10._dp*mono(23) - &
     &  12._dp/5._dp*mono(24) - 180*mono(28) + 572*mono(29) - 490*mono(30) - 4043._dp/3._dp*mono(31) + 57211._dp/ &
     & 12._dp*mono(32) - 100514._dp/15._dp*mono(33) + 309083._dp/60._dp*mono(34) - 64919._dp/30._dp*mono(35) + &
     &  1848._dp/5._dp*mono(36) + 183._dp/5._dp*mono(37) - 16*mono(38) - 228*mono(42) + 1254*mono(43) - 3639* &
     & mono(44) + 6294*mono(45) - 19067._dp/3._dp*mono(46) + 30711._dp/10._dp*mono(47) + 14161._dp/30._dp*mono(48) - &
     &  44051._dp/30._dp*mono(49) + 21377._dp/30._dp*mono(50) - 105*mono(51) - 10*mono(52) - 92*mono(56) + 412* &
     & mono(57) - 1088*mono(58) + 6469._dp/3._dp*mono(59) - 9721._dp/3._dp*mono(60) + 200039._dp/60._dp*mono(61) - &
     &  10076._dp/5._dp*mono(62) + 30017._dp/60._dp*mono(63) + 1021._dp/10._dp*mono(64) - 143._dp/2._dp*mono(65) - &
     &  50*mono(70) + 195*mono(71) - 938._dp/3._dp*mono(72) + 1897._dp/12._dp*mono(73) + 12901._dp/60._dp*mono(74) - &
     &  25267._dp/60._dp*mono(75) + 17741._dp/60._dp*mono(76) - 777._dp/10._dp*mono(77) - 33._dp/10._dp*mono(78) - &
     &  2._dp/5._dp*mono(79) - 12*mono(84) + 64*mono(85) - 154*mono(86) + 851._dp/4._dp*mono(87) - 1091._dp/6._dp* &
     & mono(88) + 1027._dp/12._dp*mono(89) - 41._dp/5._dp*mono(90) - 239._dp/30._dp*mono(91) + 8._dp/5._dp*mono(92) - &
     &  2._dp/5._dp*mono(93) + mono(101) - 4*mono(102) + 6*mono(103) - 14._dp/3._dp*mono(104) + 2*mono(105) - 2._dp/ &
     & 5._dp*mono(106))) + logeval(5)*(12*inv(5)*inv(8)**2*mono(1) + inv(5)*inv(8)**2*(176*mono(2) - 858*mono(3) + &
     &  4490._dp/3._dp*mono(4) - 14911._dp/12._dp*mono(5) + 4249._dp/10._dp*mono(6) + 4087._dp/60._dp*mono(7) - &
     &  1601._dp/15._dp*mono(8) + 333._dp/10._dp*mono(9) - 18._dp/5._dp*mono(10) + 28*mono(14) + 164*mono(15) - 658* &
     & mono(16) + 1238._dp/3._dp*mono(17) + 14965._dp/12._dp*mono(18) - 175241._dp/60._dp*mono(19) + 58521._dp/ &
     & 20._dp*mono(20) - 32527._dp/20._dp*mono(21) + 2477._dp/5._dp*mono(22) - 701._dp/10._dp*mono(23) + 12._dp/ &
     & 5._dp*mono(24) + 132*mono(28) - 188*mono(29) - 694*mono(30) + 8843._dp/3._dp*mono(31) - 62839._dp/12._dp* &
     & mono(32) + 79049._dp/15._dp*mono(33) - 178763._dp/60._dp*mono(34) + 21569._dp/30._dp*mono(35) + 607._dp/5._dp* &
     & mono(36) - 533._dp/5._dp*mono(37) + 16*mono(38) + 180*mono(42) - 838*mono(43) + 2151*mono(44) - 3494* &
     & mono(45) + 10109._dp/3._dp*mono(46) - 14591._dp/10._dp*mono(47) - 13621._dp/30._dp*mono(48) + 26111._dp/ &
     & 30._dp*mono(49) - 11057._dp/30._dp*mono(50) + 35*mono(51) + 10*mono(52) + 76*mono(56) - 268*mono(57) + 528* &
     & mono(58) - 2749._dp/3._dp*mono(59) + 4459._dp/3._dp*mono(60) - 105419._dp/60._dp*mono(61) + 6111._dp/5._dp* &
     & mono(62) - 23057._dp/60._dp*mono(63) - 211._dp/10._dp*mono(64) + 73._dp/2._dp*mono(65) + 50*mono(70) - 203* &
     & mono(71) + 1130._dp/3._dp*mono(72) - 4357._dp/12._dp*mono(73) + 6899._dp/60._dp*mono(74) + 7807._dp/60._dp* &
     & mono(75) - 9761._dp/60._dp*mono(76) + 617._dp/10._dp*mono(77) - 37._dp/10._dp*mono(78) + 2._dp/5._dp* &
     & mono(79) + 12*mono(84) - 64*mono(85) + 154*mono(86) - 855._dp/4._dp*mono(87) + 1133._dp/6._dp*mono(88) - &
     &  1243._dp/12._dp*mono(89) + 136._dp/5._dp*mono(90) + 29._dp/30._dp*mono(91) - 8._dp/5._dp*mono(92) + 2._dp/ &
     & 5._dp*mono(93) - mono(101) + 4*mono(102) - 6*mono(103) + 14._dp/3._dp*mono(104) - 2*mono(105) + 2._dp/5._dp* &
     & mono(106)))) + g2eval(4)*inv(5)*inv(7)**2*inv(8)*inv(9)*(12*mono(3) - 112*mono(4) + 279*mono(5) - 289* &
     & mono(6) + 132*mono(7) - 22*mono(8) + 40*mono(15) - 445*mono(16) + 1368*mono(17) - 153031._dp/60._dp*mono(18) + &
     &  42677._dp/12._dp*mono(19) - 198229._dp/60._dp*mono(20) + 35209._dp/20._dp*mono(21) - 2347._dp/5._dp* &
     & mono(22) + 44*mono(23) + 28*mono(28) - 530*mono(29) - 6016._dp/15._dp*mono(30) + 60697._dp/10._dp*mono(31) - &
     &  407009._dp/30._dp*mono(32) + 51016._dp/3._dp*mono(33) - 867541._dp/60._dp*mono(34) + 493391._dp/60._dp* &
     & mono(35) - 56003._dp/20._dp*mono(36) + 9081._dp/20._dp*mono(37) - 22*mono(38) - 200*mono(42) - 53282._dp/ &
     & 15._dp*mono(43) + 63219._dp/5._dp*mono(44) - 115581._dp/10._dp*mono(45) - 105911._dp/15._dp*mono(46) + &
     &  72364._dp/3._dp*mono(47) - 1.488929e6_dp/60._dp*mono(48) + 182969._dp/12._dp*mono(49) - 363859._dp/60._dp* &
     & mono(50) + 27167._dp/20._dp*mono(51) - 582._dp/5._dp*mono(52) - 34276._dp/15._dp*mono(56) + 7364._dp/15._dp* &
     & mono(57) + 129034._dp/5._dp*mono(58) - 1.986011e6_dp/30._dp*mono(59) + 894235._dp/12._dp*mono(60) - &
     &  851513._dp/20._dp*mono(61) + 188241._dp/20._dp*mono(62) + 56237._dp/20._dp*mono(63) - 83021._dp/30._dp* &
     & mono(64) + 9151._dp/10._dp*mono(65) - 602._dp/5._dp*mono(66) - 25252._dp/5._dp*mono(69) + 110266._dp/5._dp* &
     & mono(70) - 465352._dp/15._dp*mono(71) - 58753._dp/30._dp*mono(72) + 3.469151e6_dp/60._dp*mono(73) - &
     &  1.563877e6_dp/20._dp*mono(74) + 1.056531e6_dp/20._dp*mono(75) - 412259._dp/20._dp*mono(76) + 23413._dp/5._dp* &
     & mono(77) - 5531._dp/10._dp*mono(78) + 20*mono(79) - 21856._dp/15._dp*mono(83) + 47510._dp/3._dp*mono(84) - &
     &  850651._dp/15._dp*mono(85) + 1.547692e6_dp/15._dp*mono(86) - 3.243481e6_dp/30._dp*mono(87) + 1.989629e6_dp/ &
     & 30._dp*mono(88) - 1.296679e6_dp/60._dp*mono(89) + 103531._dp/60._dp*mono(90) + 73133._dp/60._dp*mono(91) - &
     &  8503._dp/20._dp*mono(92) + 228._dp/5._dp*mono(93) + 15532._dp/5._dp*mono(97) - 45704._dp/3._dp*mono(98) + &
     &  159718._dp/5._dp*mono(99) - 175434._dp/5._dp*mono(100) + 92159._dp/5._dp*mono(101) + 1463._dp/6._dp* &
     & mono(102) - 369211._dp/60._dp*mono(103) + 71427._dp/20._dp*mono(104) - 54709._dp/60._dp*mono(105) + 1879._dp/ &
     & 20._dp*mono(106) - 2._dp/5._dp*mono(107) + 224._dp/15._dp*mono(110) - 168._dp/5._dp*mono(111) + 4087._dp/ &
     & 5._dp*mono(112) - 15538._dp/5._dp*mono(113) + 19851._dp/4._dp*mono(114) - 49927._dp/12._dp*mono(115) + &
     &  38743._dp/20._dp*mono(116) - 28841._dp/60._dp*mono(117) + 521._dp/10._dp*mono(118) - 4._dp/5._dp*mono(119) + &
     &  16*mono(124) - 904._dp/15._dp*mono(125) + 292._dp/3._dp*mono(126) - 442._dp/5._dp*mono(127) + 752._dp/15._dp* &
     & mono(128) - 274._dp/15._dp*mono(129) + 4*mono(130) - 2._dp/5._dp*mono(131)) + inv(5)**2*inv(7)**2*inv(8)* &
     & inv(9)*logeval(1)*(1721._dp/30._dp*inv(6)*mono(4) + inv(6)*(-413._dp/2._dp*mono(5) + 12439._dp/40._dp* &
     & mono(6) - 14399._dp/60._dp*mono(7) + 3683._dp/40._dp*mono(8) - 69._dp/5._dp*mono(9) + 3382._dp/15._dp* &
     & mono(16) - 14051._dp/15._dp*mono(17) + 13879._dp/6._dp*mono(18) - 218053._dp/60._dp*mono(19) + 27715._dp/ &
     & 8._dp*mono(20) - 48461._dp/24._dp*mono(21) + 87751._dp/120._dp*mono(22) - 6263._dp/40._dp*mono(23) + 69._dp/ &
     & 5._dp*mono(24) + 5564._dp/15._dp*mono(29) + 19741._dp/30._dp*mono(30) - 51151._dp/10._dp*mono(31) + &
     &  482719._dp/40._dp*mono(32) - 87417._dp/5._dp*mono(33) + 627611._dp/40._dp*mono(34) - 322921._dp/40._dp* &
     & mono(35) + 79867._dp/40._dp*mono(36) - 4367._dp/120._dp*mono(37) - 3351._dp/40._dp*mono(38) + 69._dp/5._dp* &
     & mono(39) + 2662._dp/15._dp*mono(42) + 49556._dp/15._dp*mono(43) - 149503._dp/30._dp*mono(44) - 89737._dp/ &
     & 10._dp*mono(45) + 3.835757e6_dp/120._dp*mono(46) - 5.202523e6_dp/120._dp*mono(47) + 4.141871e6_dp/120._dp* &
     & mono(48) - 625807._dp/40._dp*mono(49) + 272371._dp/120._dp*mono(50) + 162979._dp/120._dp*mono(51) - 18335._dp/ &
     & 24._dp*mono(52) + 6443._dp/40._dp*mono(53) - 69._dp/5._dp*mono(54) + 10058._dp/5._dp*mono(56) + 47468._dp/ &
     & 5._dp*mono(57) - 574969._dp/15._dp*mono(58) + 550433._dp/15._dp*mono(59) + 265179._dp/20._dp*mono(60) - &
     &  6.532517e6_dp/120._dp*mono(61) + 275189._dp/6._dp*mono(62) - 1.607009e6_dp/120._dp*mono(63) - 16849._dp/ &
     & 3._dp*mono(64) + 762737._dp/120._dp*mono(65) - 43031._dp/20._dp*mono(66) + 11587._dp/40._dp*mono(67) - 69._dp/ &
     & 5._dp*mono(68) + 129994._dp/15._dp*mono(69) - 13038._dp/5._dp*mono(70) - 962023._dp/15._dp*mono(71) + &
     &  4.373683e6_dp/30._dp*mono(72) - 9.027913e6_dp/60._dp*mono(73) + 2.767501e6_dp/30._dp*mono(74) - 996081._dp/ &
     & 20._dp*mono(75) + 81659._dp/2._dp*mono(76) - 353693._dp/10._dp*mono(77) + 1.264273e6_dp/60._dp*mono(78) - &
     &  222689._dp/30._dp*mono(79) + 26223._dp/20._dp*mono(80) - 80*mono(81) + 80934._dp/5._dp*mono(83) - 707372._dp/ &
     & 15._dp*mono(84) + 1.209553e6_dp/30._dp*mono(85) + 294296._dp/15._dp*mono(86) - 3.031561e6_dp/40._dp*mono(87) + &
     &  6.011683e6_dp/60._dp*mono(88) - 4.460977e6_dp/40._dp*mono(89) + 533631._dp/5._dp*mono(90) - 1.822609e6_dp/ &
     & 24._dp*mono(91) + 375237._dp/10._dp*mono(92) - 1.477717e6_dp/120._dp*mono(93) + 47687._dp/20._dp*mono(94) - &
     &  198*mono(95) + 165088._dp/15._dp*mono(97) - 660062._dp/15._dp*mono(98) + 2.735977e6_dp/30._dp*mono(99) - &
     &  2.356513e6_dp/15._dp*mono(100) + 3.0425053e7_dp/120._dp*mono(101) - 1.3072613e7_dp/40._dp*mono(102) + &
     &  2.338117e6_dp/8._dp*mono(103) - 2.0065573e7_dp/120._dp*mono(104) + 6.474163e6_dp/120._dp*mono(105) - &
     &  566473._dp/120._dp*mono(106) - 126957._dp/40._dp*mono(107) + 48919._dp/40._dp*mono(108) - 711._dp/5._dp* &
     & mono(109) + 96*mono(110) + 48888._dp/5._dp*mono(111) - 790906._dp/15._dp*mono(112) + 3.774263e6_dp/30._dp* &
     & mono(113) - 503965._dp/3._dp*mono(114) + 1.4851007e7_dp/120._dp*mono(115) - 3.711731e6_dp/120._dp*mono(116) - &
     &  3.191267e6_dp/120._dp*mono(117) + 676157._dp/24._dp*mono(118) - 1.357559e6_dp/120._dp*mono(119) + 60319._dp/ &
     & 30._dp*mono(120) - 1641._dp/40._dp*mono(121) - 121._dp/5._dp*mono(122) + 240*mono(124) - 35344._dp/15._dp* &
     & mono(125) + 57154._dp/5._dp*mono(126) - 175325._dp/6._dp*mono(127) + 639676._dp/15._dp*mono(128) - &
     &  1.467403e6_dp/40._dp*mono(129) + 428819._dp/24._dp*mono(130) - 463537._dp/120._dp*mono(131) - 41719._dp/ &
     & 120._dp*mono(132) + 6781._dp/20._dp*mono(133) - 242._dp/5._dp*mono(134) + 48*mono(137) - 176*mono(138) - &
     &  976._dp/15._dp*mono(139) + 35281._dp/30._dp*mono(140) - 22471._dp/10._dp*mono(141) + 241909._dp/120._dp* &
     & mono(142) - 58039._dp/60._dp*mono(143) + 1919._dp/8._dp*mono(144) - 121._dp/5._dp*mono(145))) + inv(5)**2* &
     & inv(7)**2*inv(8)*inv(9)*logeval(6)*(8*inv(6)*mono(4) + inv(6)*(-34*mono(5) + 38*mono(6) - 17._dp/2._dp* &
     & mono(7) - 11._dp/2._dp*mono(8) + 2*mono(9) + 32*mono(16) - 137*mono(17) + 134*mono(18) - 12571._dp/60._dp* &
     & mono(19) + 6269._dp/12._dp*mono(20) - 31789._dp/60._dp*mono(21) + 4249._dp/20._dp*mono(22) - 112._dp/5._dp* &
     & mono(23) - 2*mono(24) + 116*mono(29) - 699*mono(30) + 7544._dp/15._dp*mono(31) + 52031._dp/60._dp*mono(32) - &
     &  35331._dp/20._dp*mono(33) + 4299._dp/2._dp*mono(34) - 41763._dp/20._dp*mono(35) + 18787._dp/15._dp*mono(36) - &
     &  1871._dp/5._dp*mono(37) + 863._dp/20._dp*mono(38) - 2*mono(39) + 52*mono(42) - 226*mono(43) - 20146._dp/ &
     & 5._dp*mono(44) + 25513._dp/2._dp*mono(45) - 464419._dp/30._dp*mono(46) + 575807._dp/60._dp*mono(47) - &
     &  98167._dp/30._dp*mono(48) + 49453._dp/60._dp*mono(49) - 2034._dp/5._dp*mono(50) + 19051._dp/60._dp*mono(51) - &
     &  729._dp/5._dp*mono(52) + 353._dp/20._dp*mono(53) + 2*mono(54) - 32*mono(56) - 21846._dp/5._dp*mono(57) + &
     &  102761._dp/15._dp*mono(58) + 22303._dp/2._dp*mono(59) - 206658._dp/5._dp*mono(60) + 1.059137e6_dp/20._dp* &
     & mono(61) - 1.189201e6_dp/30._dp*mono(62) + 1.228367e6_dp/60._dp*mono(63) - 248813._dp/30._dp*mono(64) + &
     &  12697._dp/4._dp*mono(65) - 18241._dp/15._dp*mono(66) + 6499._dp/20._dp*mono(67) - 162._dp/5._dp*mono(68) - &
     &  27436._dp/15._dp*mono(69) - 56872._dp/15._dp*mono(70) + 160244._dp/5._dp*mono(71) - 671211._dp/10._dp* &
     & mono(72) + 1.462977e6_dp/20._dp*mono(73) - 1.438427e6_dp/30._dp*mono(74) + 1.241137e6_dp/60._dp*mono(75) - &
     &  120446._dp/15._dp*mono(76) + 109963._dp/20._dp*mono(77) - 122453._dp/30._dp*mono(78) + 103739._dp/60._dp* &
     & mono(79) - 2833._dp/10._dp*mono(80) + 8._dp/5._dp*mono(81) - 22252._dp/5._dp*mono(83) + 256906._dp/15._dp* &
     & mono(84) - 338224._dp/15._dp*mono(85) - 9945._dp/2._dp*mono(86) + 3.636829e6_dp/60._dp*mono(87) - &
     &  1.635851e6_dp/15._dp*mono(88) + 2.442831e6_dp/20._dp*mono(89) - 1.461016e6_dp/15._dp*mono(90) + &
     &  3.378871e6_dp/60._dp*mono(91) - 354158._dp/15._dp*mono(92) + 143081._dp/20._dp*mono(93) - 13999._dp/10._dp* &
     & mono(94) + 122*mono(95) - 16096._dp/15._dp*mono(97) + 37694._dp/3._dp*mono(98) - 250753._dp/5._dp*mono(99) + &
     &  1.747054e6_dp/15._dp*mono(100) - 1.154099e6_dp/6._dp*mono(101) + 2.822333e6_dp/12._dp*mono(102) - &
     &  6.154811e6_dp/30._dp*mono(103) + 7.208791e6_dp/60._dp*mono(104) - 640973._dp/15._dp*mono(105) + 131383._dp/ &
     & 20._dp*mono(106) + 3517._dp/3._dp*mono(107) - 14471._dp/20._dp*mono(108) + 498._dp/5._dp*mono(109) + &
     &  16012._dp/5._dp*mono(110) - 84184._dp/5._dp*mono(111) + 756196._dp/15._dp*mono(112) - 1.590512e6_dp/15._dp* &
     & mono(113) + 2.279209e6_dp/15._dp*mono(114) - 557837._dp/4._dp*mono(115) + 434647._dp/6._dp*mono(116) - &
     &  619829._dp/60._dp*mono(117) - 10908*mono(118) + 432017._dp/60._dp*mono(119) - 5243._dp/3._dp*mono(120) + &
     &  2291._dp/20._dp*mono(121) + 68._dp/5._dp*mono(122) + 224._dp/15._dp*mono(123) + 15364._dp/5._dp*mono(124) - &
     &  41935._dp/3._dp*mono(125) + 394412._dp/15._dp*mono(126) - 1.391839e6_dp/60._dp*mono(127) + 156193._dp/60._dp* &
     & mono(128) + 433541._dp/30._dp*mono(129) - 282101._dp/20._dp*mono(130) + 28998._dp/5._dp*mono(131) - 9137._dp/ &
     & 10._dp*mono(132) - 1249._dp/20._dp*mono(133) + 134._dp/5._dp*mono(134) + 464._dp/15._dp*mono(136) - 1408._dp/ &
     & 15._dp*mono(137) + 13961._dp/15._dp*mono(138) - 47404._dp/15._dp*mono(139) + 275893._dp/60._dp*mono(140) - &
     &  13045._dp/4._dp*mono(141) + 61157._dp/60._dp*mono(142) + 3._dp/20._dp*mono(143) - 377._dp/5._dp*mono(144) + &
     &  64._dp/5._dp*mono(145) + 16*mono(147) - 904._dp/15._dp*mono(148) + 292._dp/3._dp*mono(149) - 442._dp/5._dp* &
     & mono(150) + 752._dp/15._dp*mono(151) - 274._dp/15._dp*mono(152) + 4*mono(153) - 2._dp/5._dp*mono(154))) + &
     &  inv(5)**2*inv(7)**2*inv(8)*inv(9)*logeval(5)*(-4*inv(6)*mono(4) + inv(6)*(17*mono(5) - 19*mono(6) + 17._dp/ &
     & 4._dp*mono(7) + 11._dp/4._dp*mono(8) - mono(9) - 16*mono(16) + 60*mono(17) + 11*mono(18) + 469._dp/15._dp* &
     & mono(19) - 5009._dp/12._dp*mono(20) + 33349._dp/60._dp*mono(21) - 5319._dp/20._dp*mono(22) + 803._dp/20._dp* &
     & mono(23) + mono(24) - 88*mono(29) + 662*mono(30) - 10829._dp/15._dp*mono(31) - 11083._dp/30._dp*mono(32) + &
     &  27231._dp/20._dp*mono(33) - 8917._dp/4._dp*mono(34) + 25939._dp/10._dp*mono(35) - 49949._dp/30._dp*mono(36) + &
     &  2526._dp/5._dp*mono(37) - 257._dp/5._dp*mono(38) + mono(39) - 40*mono(42) + 354*mono(43) + 17721._dp/5._dp* &
     & mono(44) - 25223._dp/2._dp*mono(45) + 949643._dp/60._dp*mono(46) - 554927._dp/60._dp*mono(47) + 48007._dp/ &
     & 30._dp*mono(48) + 38581._dp/30._dp*mono(49) - 16869._dp/20._dp*mono(50) - 541._dp/60._dp*mono(51) + 1713._dp/ &
     & 10._dp*mono(52) - 177._dp/5._dp*mono(53) - mono(54) + 116*mono(56) + 22466._dp/5._dp*mono(57) - 118211._dp/ &
     & 15._dp*mono(58) - 21713._dp/2._dp*mono(59) + 429341._dp/10._dp*mono(60) - 269553._dp/5._dp*mono(61) + &
     &  571673._dp/15._dp*mono(62) - 272273._dp/15._dp*mono(63) + 220463._dp/30._dp*mono(64) - 6837._dp/2._dp* &
     & mono(65) + 48077._dp/30._dp*mono(66) - 4477._dp/10._dp*mono(67) + 217._dp/5._dp*mono(68) + 30856._dp/15._dp* &
     & mono(69) + 54172._dp/15._dp*mono(70) - 165834._dp/5._dp*mono(71) + 669501._dp/10._dp*mono(72) - 1.364927e6_dp/ &
     & 20._dp*mono(73) + 2.470219e6_dp/60._dp*mono(74) - 491081._dp/30._dp*mono(75) + 88406._dp/15._dp*mono(76) - &
     &  69843._dp/20._dp*mono(77) + 134071._dp/60._dp*mono(78) - 10241._dp/15._dp*mono(79) - 91._dp/5._dp*mono(80) + &
     &  152._dp/5._dp*mono(81) + 23752._dp/5._dp*mono(83) - 262306._dp/15._dp*mono(84) + 315649._dp/15._dp*mono(85) + &
     &  14039._dp/2._dp*mono(86) - 896146._dp/15._dp*mono(87) + 3.205027e6_dp/30._dp*mono(88) - 1.219423e6_dp/10._dp* &
     & mono(89) + 1.474771e6_dp/15._dp*mono(90) - 1.677923e6_dp/30._dp*mono(91) + 668851._dp/30._dp*mono(92) - &
     &  61883._dp/10._dp*mono(93) + 5397._dp/5._dp*mono(94) - 82*mono(95) + 18976._dp/15._dp*mono(97) - 38114._dp/ &
     & 3._dp*mono(98) + 243188._dp/5._dp*mono(99) - 1.703749e6_dp/15._dp*mono(100) + 2.280667e6_dp/12._dp*mono(101) - &
     &  2.789855e6_dp/12._dp*mono(102) + 2.998273e6_dp/15._dp*mono(103) - 1.708354e6_dp/15._dp*mono(104) + &
     &  2.335157e6_dp/60._dp*mono(105) - 111723._dp/20._dp*mono(106) - 3151._dp/3._dp*mono(107) + 2944._dp/5._dp* &
     & mono(108) - 383._dp/5._dp*mono(109) - 15772._dp/5._dp*mono(110) + 84504._dp/5._dp*mono(111) - 765856._dp/ &
     & 15._dp*mono(112) + 1.596887e6_dp/15._dp*mono(113) - 2.258074e6_dp/15._dp*mono(114) + 273591._dp/2._dp* &
     & mono(115) - 427483._dp/6._dp*mono(116) + 701519._dp/60._dp*mono(117) + 35521._dp/4._dp*mono(118) - 92198._dp/ &
     & 15._dp*mono(119) + 4568._dp/3._dp*mono(120) - 1143._dp/10._dp*mono(121) - 43._dp/5._dp*mono(122) - 224._dp/ &
     & 15._dp*mono(123) - 15124._dp/5._dp*mono(124) + 41587._dp/3._dp*mono(125) - 397772._dp/15._dp*mono(126) + &
     &  1.467679e6_dp/60._dp*mono(127) - 303013._dp/60._dp*mono(128) - 710947._dp/60._dp*mono(129) + 252891._dp/ &
     & 20._dp*mono(130) - 27628._dp/5._dp*mono(131) + 10317._dp/10._dp*mono(132) - 63._dp/10._dp*mono(133) - 84._dp/ &
     & 5._dp*mono(134) - 464._dp/15._dp*mono(136) + 1408._dp/15._dp*mono(137) - 13781._dp/15._dp*mono(138) + &
     &  47104._dp/15._dp*mono(139) - 281053._dp/60._dp*mono(140) + 14133._dp/4._dp*mono(141) - 19868._dp/15._dp* &
     & mono(142) + 1681._dp/10._dp*mono(143) + 147._dp/5._dp*mono(144) - 39._dp/5._dp*mono(145) - 16*mono(147) + &
     &  904._dp/15._dp*mono(148) - 292._dp/3._dp*mono(149) + 442._dp/5._dp*mono(150) - 752._dp/15._dp*mono(151) + &
     &  274._dp/15._dp*mono(152) - 4*mono(153) + 2._dp/5._dp*mono(154))))) + 224*inv(8)**3*mastsqrt(2)*mono(1)* &
     & sqrteval(2) + inv(8)**3*(-64*mastsqrt(2)*sqrteval(2) - 336*mastsqrt(2)*mono(2)*sqrteval(2) + 280*mastsqrt(2)* &
     & mono(3)*sqrteval(2) - 140*mastsqrt(2)*mono(4)*sqrteval(2) + 42*mastsqrt(2)*mono(5)*sqrteval(2) - 7* &
     & mastsqrt(2)*mono(6)*sqrteval(2) + 1._dp/2._dp*mastsqrt(2)*mono(7)*sqrteval(2) - 60*mastsqrt(2)*mono(14)* &
     & sqrteval(2) + 166*mastsqrt(2)*mono(15)*sqrteval(2) - 221*mastsqrt(2)*mono(16)*sqrteval(2) + 387._dp/2._dp* &
     & mastsqrt(2)*mono(17)*sqrteval(2) - 118*mastsqrt(2)*mono(18)*sqrteval(2) + 187._dp/4._dp*mastsqrt(2)*mono(19)* &
     & sqrteval(2) - 21._dp/2._dp*mastsqrt(2)*mono(20)*sqrteval(2) + mastsqrt(2)*mono(21)*sqrteval(2) - 63* &
     & mastsqrt(2)*mono(28)*sqrteval(2) + 407._dp/2._dp*mastsqrt(2)*mono(29)*sqrteval(2) - 312*mastsqrt(2)*mono(30)* &
     & sqrteval(2) + 266*mastsqrt(2)*mono(31)*sqrteval(2) - 129*mastsqrt(2)*mono(32)*sqrteval(2) + 143._dp/4._dp* &
     & mastsqrt(2)*mono(33)*sqrteval(2) - 23._dp/4._dp*mastsqrt(2)*mono(34)*sqrteval(2) + 1._dp/2._dp*mastsqrt(2)* &
     & mono(35)*sqrteval(2) + mastsqrt(2)*mono(42)*sqrteval(2) - 25._dp/2._dp*mastsqrt(2)*mono(43)*sqrteval(2) - &
     &  29._dp/2._dp*mastsqrt(2)*mono(44)*sqrteval(2) + 149._dp/2._dp*mastsqrt(2)*mono(45)*sqrteval(2) - 175._dp/ &
     & 2._dp*mastsqrt(2)*mono(46)*sqrteval(2) + 177._dp/4._dp*mastsqrt(2)*mono(47)*sqrteval(2) - 37._dp/4._dp* &
     & mastsqrt(2)*mono(48)*sqrteval(2) + 1._dp/2._dp*mastsqrt(2)*mono(49)*sqrteval(2) + 2*mastsqrt(2)*mono(56)* &
     & sqrteval(2) - 10*mastsqrt(2)*mono(57)*sqrteval(2) + 31._dp/2._dp*mastsqrt(2)*mono(58)*sqrteval(2) - 23._dp/ &
     & 2._dp*mastsqrt(2)*mono(59)*sqrteval(2) - 11._dp/2._dp*mastsqrt(2)*mono(60)*sqrteval(2) + 61._dp/4._dp* &
     & mastsqrt(2)*mono(61)*sqrteval(2) - 33._dp/4._dp*mastsqrt(2)*mono(62)*sqrteval(2) + mastsqrt(2)*mono(63)* &
     & sqrteval(2) - mastsqrt(2)*mono(71)*sqrteval(2) + 5._dp/2._dp*mastsqrt(2)*mono(72)*sqrteval(2) - 3*mastsqrt(2)* &
     & mono(73)*sqrteval(2) + 2*mastsqrt(2)*mono(74)*sqrteval(2) - 5._dp/4._dp*mastsqrt(2)*mono(75)*sqrteval(2) + &
     &  1._dp/2._dp*mastsqrt(2)*mono(76)*sqrteval(2)) + inv(9)**3*(mono(59)*(411._dp/2._dp*mastsqrt(3)*sqrteval(3) - &
     &  411*mastsqrt(4)*sqrteval(3)) + mono(57)*(178*mastsqrt(3)*sqrteval(3) - 356*mastsqrt(4)*sqrteval(3)) + &
     &  mono(71)*(138*mastsqrt(3)*sqrteval(3) - 276*mastsqrt(4)*sqrteval(3)) + mono(73)*(82*mastsqrt(3)*sqrteval(3) - &
     &  164*mastsqrt(4)*sqrteval(3)) + mono(45)*(111._dp/2._dp*mastsqrt(3)*sqrteval(3) - 111*mastsqrt(4)* &
     & sqrteval(3)) + mono(32)*(47._dp/2._dp*mastsqrt(3)*sqrteval(3) - 47*mastsqrt(4)*sqrteval(3)) + mono(69)*(16* &
     & mastsqrt(3)*sqrteval(3) - 32*mastsqrt(4)*sqrteval(3)) + mono(30)*(4*mastsqrt(3)*sqrteval(3) - 8*mastsqrt(4)* &
     & sqrteval(3)) + mono(20)*(7._dp/2._dp*mastsqrt(3)*sqrteval(3) - 7*mastsqrt(4)*sqrteval(3)) + mono(42)*(2* &
     & mastsqrt(3)*sqrteval(3) - 4*mastsqrt(4)*sqrteval(3)) + mono(17)*(1._dp/2._dp*mastsqrt(3)*sqrteval(3) - &
     &  mastsqrt(4)*sqrteval(3)) + mono(29)*(1._dp/2._dp*mastsqrt(3)*sqrteval(3) - mastsqrt(4)*sqrteval(3)) + &
     &  mono(7)*(-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + mastsqrt(4)*sqrteval(3)) + mono(18)*(-1._dp/2._dp* &
     & mastsqrt(3)*sqrteval(3) + mastsqrt(4)*sqrteval(3)) + mono(35)*(-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + &
     &  mastsqrt(4)*sqrteval(3)) + mono(49)*(-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + mastsqrt(4)*sqrteval(3)) + &
     &  mono(76)*(-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + mastsqrt(4)*sqrteval(3)) + mono(21)*(-(mastsqrt(3)* &
     & sqrteval(3)) + 2*mastsqrt(4)*sqrteval(3)) + mono(63)*(-(mastsqrt(3)*sqrteval(3)) + 2*mastsqrt(4)* &
     & sqrteval(3)) + mono(43)*(-23._dp/2._dp*mastsqrt(3)*sqrteval(3) + 23*mastsqrt(4)*sqrteval(3)) + mono(44)*(- &
     & 23._dp/2._dp*mastsqrt(3)*sqrteval(3) + 23*mastsqrt(4)*sqrteval(3)) + mono(31)*(-24*mastsqrt(3)*sqrteval(3) + &
     &  48*mastsqrt(4)*sqrteval(3)) + mono(74)*(-29*mastsqrt(3)*sqrteval(3) + 58*mastsqrt(4)*sqrteval(3)) + mono(56)* &
     & (-48*mastsqrt(3)*sqrteval(3) + 96*mastsqrt(4)*sqrteval(3)) + mono(46)*(-60*mastsqrt(3)*sqrteval(3) + 120* &
     & mastsqrt(4)*sqrteval(3)) + mono(60)*(-68*mastsqrt(3)*sqrteval(3) + 136*mastsqrt(4)*sqrteval(3)) + mono(70)*(- &
     & 74*mastsqrt(3)*sqrteval(3) + 148*mastsqrt(4)*sqrteval(3)) + mono(72)*(-277._dp/2._dp*mastsqrt(3)*sqrteval(3) + &
     &  277*mastsqrt(4)*sqrteval(3)) + mono(58)*(-547._dp/2._dp*mastsqrt(3)*sqrteval(3) + 547*mastsqrt(4)* &
     & sqrteval(3)) + mono(47)*(99._dp/4._dp*mastsqrt(3)*sqrteval(3) - 99._dp/2._dp*mastsqrt(4)*sqrteval(3)) + &
     &  mono(62)*(23._dp/4._dp*mastsqrt(3)*sqrteval(3) - 23._dp/2._dp*mastsqrt(4)*sqrteval(3)) + mono(75)*(23._dp/ &
     & 4._dp*mastsqrt(3)*sqrteval(3) - 23._dp/2._dp*mastsqrt(4)*sqrteval(3)) + mono(34)*(5._dp/4._dp*mastsqrt(3)* &
     & sqrteval(3) - 5._dp/2._dp*mastsqrt(4)*sqrteval(3)) + mono(61)*(-1._dp/4._dp*mastsqrt(3)*sqrteval(3) + 1._dp/ &
     & 2._dp*mastsqrt(4)*sqrteval(3)) + mono(48)*(-9._dp/4._dp*mastsqrt(3)*sqrteval(3) + 9._dp/2._dp*mastsqrt(4)* &
     & sqrteval(3)) + mono(19)*(-19._dp/4._dp*mastsqrt(3)*sqrteval(3) + 19._dp/2._dp*mastsqrt(4)*sqrteval(3)) + &
     &  mono(33)*(-35._dp/4._dp*mastsqrt(3)*sqrteval(3) + 35._dp/2._dp*mastsqrt(4)*sqrteval(3)))))) + Ca_col*(g4eval(28)* &
     & (-2 + 4*mono(1) - 4*mono(2)) + g4eval(8)*(-5 + 6*mono(1) - 2*mono(2)) + g4eval(10)*(10 - 12*mono(1) + 4* &
     & mono(2)) + g4eval(17)*(10 - 12*mono(1) + 4*mono(2)) + logeval(1)*(logeval(2)**2*(-5._dp/2._dp + 3*mono(1) - &
     &  mono(2)) + logeval(1)*logeval(3)*(1 - 2*mono(1) + 2*mono(2)) + logeval(3)**2*(-11._dp/4._dp + 11._dp/2._dp* &
     & mono(1) - 11._dp/2._dp*mono(2))) + logeval(3)**2*(logeval(5)*(-1._dp/2._dp + mono(1) - mono(2)) + logeval(6)* &
     & (2 - 4*mono(1) + 4*mono(2)) + logeval(3)*(13._dp/12._dp - 13._dp/6._dp*mono(1) + 13._dp/6._dp*mono(2))) + &
     &  g4eval(1)*inv(4)**2*(-3 + 2*mono(1) + 7*mono(14) - 14*mono(15) + 6*mono(16) + mono(28) - mono(29)) + &
     &  g3eval(4)*(logeval(2)*(5 - 6*mono(1) + 2*mono(2)) + inv(4)*(inv(4)*(logeval(1)*(-16 + 16*mono(1) - 3* &
     & mono(2) - 25._dp/2._dp*mono(14) + 5*mono(15) + 3*mono(16) - 10*mono(28) + 23._dp/2._dp*mono(29) - 3* &
     & mono(30)) + logeval(5)*(-8 + 8*mono(1) - 2*mono(2) - 3*mono(14) - 2*mono(15) + 2*mono(16) - 4*mono(28) + 5* &
     & mono(29) - 2*mono(30)) + logeval(6)*(13 - 14*mono(1) + 4*mono(2) + 13*mono(14) - 10*mono(15) + 2*mono(16) + 9* &
     & mono(28) - 11*mono(29) + 4*mono(30))) + inv(2)*inv(8)*(16._dp/3._dp*inv(9)*mono(2) + inv(9)*(-244._dp/3._dp* &
     & mono(3) + 520._dp/3._dp*mono(4) - 437._dp/3._dp*mono(5) + 164._dp/3._dp*mono(6) - 23._dp/3._dp*mono(7) + &
     &  64._dp/3._dp*mono(14) - 1064._dp/3._dp*mono(15) + 3076._dp/3._dp*mono(16) - 4022._dp/3._dp*mono(17) + &
     &  2866._dp/3._dp*mono(18) - 1193._dp/3._dp*mono(19) + 100*mono(20) - 13*mono(21) - 512._dp/3._dp*mono(28) + &
     &  1840._dp/3._dp*mono(29) - 2876._dp/3._dp*mono(30) + 2350._dp/3._dp*mono(31) - 938._dp/3._dp*mono(32) + &
     &  73._dp/3._dp*mono(33) + 22*mono(34) - 5*mono(35) + 64*mono(42) - 288*mono(43) + 1528._dp/3._dp*mono(44) - &
     &  1432._dp/3._dp*mono(45) + 784._dp/3._dp*mono(46) - 257._dp/3._dp*mono(47) + 50._dp/3._dp*mono(48) - 5._dp/ &
     & 3._dp*mono(49) + 16*mono(58) - 56*mono(59) + 76*mono(60) - 50*mono(61) + 16*mono(62) - 2*mono(63))))) + &
     &  g3eval(12)*inv(4)**2*(logeval(6)*(-1 + 2*mono(1) - 4*mono(2) - mono(14) - 2*mono(15) - 2*mono(16) - 3* &
     & mono(28) + 5*mono(29) - 4*mono(30)) + logeval(5)*(1 - 2*mono(1) + 4*mono(2) + mono(14) + 2*mono(15) + 2* &
     & mono(16) + 3*mono(28) - 5*mono(29) + 4*mono(30)) + inv(2)*inv(5)*inv(8)*(30*mono(2) - 89*mono(3) + 605._dp/ &
     & 6._dp*mono(4) - 589._dp/12._dp*mono(5) + 103._dp/12._dp*mono(6) + 2*mono(14) + 24*mono(15) - 139._dp/2._dp* &
     & mono(16) + 208._dp/3._dp*mono(17) - 113._dp/12._dp*mono(18) - 137._dp/6._dp*mono(19) + 47._dp/4._dp*mono(20) - &
     &  2*mono(28) + 19*mono(29) - 15._dp/2._dp*mono(30) - 91._dp/3._dp*mono(31) + 557._dp/12._dp*mono(32) - 82._dp/ &
     & 3._dp*mono(33) + 39._dp/4._dp*mono(34) - 4*mono(42) + 39*mono(43) - 87*mono(44) + 545._dp/6._dp*mono(45) - &
     &  481._dp/12._dp*mono(46) + mono(47) + 67._dp/12._dp*mono(48) - 2*mono(57) + 5*mono(58) + 5._dp/2._dp* &
     & mono(59) - 43._dp/4._dp*mono(60) + 91._dp/12._dp*mono(61) - mono(62) - mono(72) + 2*mono(73) - mono(74))) + &
     &  g3eval(6)*(logeval(2)*(-10 + 12*mono(1) - 4*mono(2)) + inv(4)**2*(logeval(3)*(3._dp/2._dp - 3*mono(1) + 4* &
     & mono(2) + 5._dp/2._dp*mono(14) - 3*mono(15) + 5*mono(16) + 5._dp/2._dp*mono(28) - 9._dp/2._dp*mono(29) + 4* &
     & mono(30)) + inv(4)*(logeval(6)*(11 - 6*mono(1) - 4*mono(2) + 56*mono(14) - 86*mono(15) + 33*mono(16) + 29._dp/ &
     & 2._dp*mono(28) - 7._dp/2._dp*mono(29) - 8*mono(30) + 21._dp/2._dp*mono(42) - 11._dp/2._dp*mono(43) - 4* &
     & mono(44)) + logeval(1)*(-13 + 8*mono(1) + 4*mono(2) - 63*mono(14) + 96*mono(15) - 36*mono(16) - 16*mono(28) + &
     &  2*mono(29) + 11*mono(30) - 13*mono(42) + 8*mono(43) + 4*mono(44)) + logeval(5)*(-1 - 2*mono(1) + 4*mono(2) - &
     &  14*mono(14) + 26*mono(15) - 9*mono(16) + 7._dp/2._dp*mono(28) - 17._dp/2._dp*mono(29) + 8*mono(30) - 1._dp/ &
     & 2._dp*mono(42) - 5._dp/2._dp*mono(43) + 4*mono(44)) + inv(2)*inv(5)*inv(9)*(71._dp/3._dp*mono(3) - 93._dp/ &
     & 2._dp*mono(4) + 69._dp/4._dp*mono(5) + 43._dp/12._dp*mono(6) + 293._dp/3._dp*mono(15) - 545._dp/2._dp* &
     & mono(16) + 860._dp/3._dp*mono(17) - 2747._dp/12._dp*mono(18) + 639._dp/4._dp*mono(19) - 158._dp/3._dp* &
     & mono(20) + 287._dp/3._dp*mono(28) - 542._dp/3._dp*mono(29) - 859._dp/3._dp*mono(30) + 2269._dp/3._dp* &
     & mono(31) - 1504._dp/3._dp*mono(32) + 581._dp/6._dp*mono(33) - 1._dp/2._dp*mono(34) + 109*mono(42) - 1126* &
     & mono(43) + 5375._dp/2._dp*mono(44) - 17435._dp/6._dp*mono(45) + 1660*mono(46) - 520*mono(47) + 226._dp/3._dp* &
     & mono(48) - 508*mono(56) + 4583._dp/3._dp*mono(57) - 1758*mono(58) + 2597._dp/3._dp*mono(59) - 517._dp/6._dp* &
     & mono(60) - 283._dp/4._dp*mono(61) + 235._dp/12._dp*mono(62) - 412._dp/3._dp*mono(69) + 1366._dp/3._dp* &
     & mono(70) - 1858._dp/3._dp*mono(71) + 2549._dp/6._dp*mono(72) - 1741._dp/12._dp*mono(73) + 235._dp/12._dp* &
     & mono(74))))) + g3eval(5)*inv(4)**2*(logeval(2)*(3._dp/2._dp - mono(1) - 7._dp/2._dp*mono(14) + 7*mono(15) - 3* &
     & mono(16) - 1._dp/2._dp*mono(28) + 1._dp/2._dp*mono(29)) + logeval(3)*(1._dp/2._dp - mono(1) + 3._dp/2._dp* &
     & mono(14) - 5*mono(15) + 3*mono(16) - 1._dp/2._dp*mono(28) + 1._dp/2._dp*mono(29)) + inv(4)*(g2eval(4)*(-1._dp/ &
     & 2._dp + mono(1) + 3*mono(14) - 8*mono(15) + 6*mono(16) - 7._dp/2._dp*mono(28) + 5*mono(29) - mono(30)) + &
     &  logeval(6)*(19._dp/2._dp - 8*mono(1) + 49*mono(14) - 48*mono(15) + 3*mono(16) + 113._dp/2._dp*mono(28) - 67* &
     & mono(29) + 14*mono(30) + 6*mono(42) - 5*mono(43)) + logeval(1)*(-5._dp/2._dp + 2*mono(1) - 28*mono(14) + 30* &
     & mono(15) - 3*mono(16) - 71._dp/2._dp*mono(28) + 49*mono(29) - 14*mono(30) + mono(42) - mono(43)) + logeval(5)* &
     & (17._dp/4._dp - 9._dp/2._dp*mono(1) + 12*mono(14) - 20*mono(15) + 15._dp/2._dp*mono(16) - 18*mono(28) + &
     &  157._dp/4._dp*mono(29) - 43._dp/2._dp*mono(30) + 13._dp/4._dp*mono(42) - 13._dp/4._dp*mono(43)) + inv(2)* &
     & inv(4)*inv(5)*inv(8)*inv(9)*(119._dp/3._dp*mono(3) - 368._dp/3._dp*mono(4) + 1487._dp/12._dp*mono(5) - &
     &  179._dp/4._dp*mono(6) + 3._dp/4._dp*mono(7) + 7._dp/4._dp*mono(8) + 476._dp/3._dp*mono(15) - 1817._dp/3._dp* &
     & mono(16) + 901*mono(17) - 7219._dp/12._dp*mono(18) - 113._dp/4._dp*mono(19) + 1253._dp/4._dp*mono(20) - &
     &  731._dp/4._dp*mono(21) + 36*mono(22) + 500._dp/3._dp*mono(28) - 1862._dp/3._dp*mono(29) + 3595._dp/3._dp* &
     & mono(30) - 6166._dp/3._dp*mono(31) + 2875*mono(32) - 5843._dp/2._dp*mono(33) + 4025._dp/2._dp*mono(34) - &
     &  1745._dp/2._dp*mono(35) + 403._dp/2._dp*mono(36) - 12*mono(37) + 200._dp/3._dp*mono(42) - 292._dp/3._dp* &
     & mono(43) + 776._dp/3._dp*mono(44) - 5762._dp/3._dp*mono(45) + 26245._dp/6._dp*mono(46) - 29617._dp/6._dp* &
     & mono(47) + 6443._dp/2._dp*mono(48) - 2575._dp/2._dp*mono(49) + 298*mono(50) - 24*mono(51) - 204*mono(56) + &
     &  5180._dp/3._dp*mono(57) - 5466*mono(58) + 25351._dp/3._dp*mono(59) - 21530._dp/3._dp*mono(60) + 12545._dp/ &
     & 4._dp*mono(61) - 1319._dp/4._dp*mono(62) - 1193._dp/4._dp*mono(63) + 507._dp/4._dp*mono(64) - 12*mono(65) + &
     &  320._dp/3._dp*mono(69) - 1172._dp/3._dp*mono(70) + 847._dp/3._dp*mono(71) + 1703._dp/3._dp*mono(72) - &
     &  5797._dp/4._dp*mono(73) + 5379._dp/4._dp*mono(74) - 2415._dp/4._dp*mono(75) + 473._dp/4._dp*mono(76) - 4* &
     & mono(77) + 56._dp/3._dp*mono(83) - 262._dp/3._dp*mono(84) + 491._dp/3._dp*mono(85) - 520._dp/3._dp*mono(86) + &
     &  127._dp/3._dp*mono(87) + 200._dp/3._dp*mono(88) - 50*mono(89) + 10*mono(90) + 4*mono(98) - 22._dp/3._dp* &
     & mono(99) - 20._dp/3._dp*mono(100) + 44._dp/3._dp*mono(101) - 7*mono(102) + mono(103)))) + g3eval(10)*inv(4)** &
     & 3*(logeval(5)*(2 + 2*mono(1) - 4*mono(2) + 15*mono(14) - 16*mono(15) + 23*mono(28) - 35*mono(29) + 10* &
     & mono(30) + 3*mono(43) - 4*mono(44)) + logeval(6)*(-2 - 2*mono(1) + 4*mono(2) - 39*mono(14) + 40*mono(15) - 47* &
     & mono(28) + 59*mono(29) - 10*mono(30) - 3*mono(43) + 4*mono(44)) + inv(4)*inv(5)*inv(8)*inv(9)*(269._dp/3._dp* &
     & mono(3) - 133*mono(4) + 281._dp/12._dp*mono(5) + 63._dp/2._dp*mono(6) - 127._dp/12._dp*mono(7) + 1112._dp/ &
     & 3._dp*mono(15) - 853*mono(16) + 653*mono(17) + 569._dp/4._dp*mono(18) - 3497._dp/6._dp*mono(19) + 4307._dp/ &
     & 12._dp*mono(20) - 82*mono(21) + 1136._dp/3._dp*mono(28) - 982*mono(29) + 5536._dp/3._dp*mono(30) - 9494._dp/ &
     & 3._dp*mono(31) + 4056*mono(32) - 9997._dp/3._dp*mono(33) + 1598*mono(34) - 402*mono(35) + 24*mono(36) - &
     &  16._dp/3._dp*mono(42) - 1580._dp/3._dp*mono(43) + 3791*mono(44) - 25516._dp/3._dp*mono(45) + 29252._dp/3._dp* &
     & mono(46) - 19718._dp/3._dp*mono(47) + 2688*mono(48) - 1898._dp/3._dp*mono(49) + 48*mono(50) - 1552*mono(56) + &
     &  19244._dp/3._dp*mono(57) - 30691._dp/3._dp*mono(58) + 7925*mono(59) - 6877._dp/3._dp*mono(60) - 11719._dp/ &
     & 12._dp*mono(61) + 6371._dp/6._dp*mono(62) - 1357._dp/4._dp*mono(63) + 24*mono(64) - 2176._dp/3._dp*mono(69) + &
     &  3184*mono(70) - 17246._dp/3._dp*mono(71) + 17185._dp/3._dp*mono(72) - 12951._dp/4._dp*mono(73) + 5203._dp/ &
     & 6._dp*mono(74) - 19._dp/4._dp*mono(75) - 42*mono(76) + 80._dp/3._dp*mono(83) + 22._dp/3._dp*mono(84) - 315* &
     & mono(85) + 790*mono(86) - 2344._dp/3._dp*mono(87) + 1921._dp/6._dp*mono(88) - 36*mono(89) - 29._dp/6._dp* &
     & mono(90) - 32*mono(97) + 108*mono(98) - 412._dp/3._dp*mono(99) + 100*mono(100) - 335._dp/6._dp*mono(101) + 21* &
     & mono(102) - 17._dp/6._dp*mono(103) - 8*mono(112) + 16*mono(113) - 10*mono(114) + 2*mono(115))) + inv(4)* &
     & (inv(2)*inv(8)*logeval(1)*logeval(2)*(-16._dp/3._dp*inv(9)*mono(2) + inv(9)*(244._dp/3._dp*mono(3) - 520._dp/ &
     & 3._dp*mono(4) + 437._dp/3._dp*mono(5) - 164._dp/3._dp*mono(6) + 23._dp/3._dp*mono(7) - 64._dp/3._dp*mono(14) + &
     &  1064._dp/3._dp*mono(15) - 3076._dp/3._dp*mono(16) + 4022._dp/3._dp*mono(17) - 2866._dp/3._dp*mono(18) + &
     &  1193._dp/3._dp*mono(19) - 100*mono(20) + 13*mono(21) + 512._dp/3._dp*mono(28) - 1840._dp/3._dp*mono(29) + &
     &  2876._dp/3._dp*mono(30) - 2350._dp/3._dp*mono(31) + 938._dp/3._dp*mono(32) - 73._dp/3._dp*mono(33) - 22* &
     & mono(34) + 5*mono(35) - 64*mono(42) + 288*mono(43) - 1528._dp/3._dp*mono(44) + 1432._dp/3._dp*mono(45) - &
     &  784._dp/3._dp*mono(46) + 257._dp/3._dp*mono(47) - 50._dp/3._dp*mono(48) + 5._dp/3._dp*mono(49) - 16* &
     & mono(58) + 56*mono(59) - 76*mono(60) + 50*mono(61) - 16*mono(62) + 2*mono(63))) + inv(4)*(g4eval(2)*(-3 + 2* &
     & mono(1) + 7*mono(14) - 14*mono(15) + 6*mono(16) + mono(28) - mono(29)) + g4eval(3)*(3._dp/2._dp - mono(1) - &
     &  7._dp/2._dp*mono(14) + 7*mono(15) - 3*mono(16) - 1._dp/2._dp*mono(28) + 1._dp/2._dp*mono(29)) + g3eval(1)* &
     & (logeval(5)*(-3._dp/2._dp + mono(1) + 7._dp/2._dp*mono(14) - 7*mono(15) + 3*mono(16) + 1._dp/2._dp*mono(28) - &
     &  1._dp/2._dp*mono(29)) + logeval(6)*(3._dp/2._dp - mono(1) - 7._dp/2._dp*mono(14) + 7*mono(15) - 3*mono(16) - &
     &  1._dp/2._dp*mono(28) + 1._dp/2._dp*mono(29))) + logeval(2)*(logeval(5)*logeval(6)*(-3._dp/2._dp + mono(1) + &
     &  7._dp/2._dp*mono(14) - 7*mono(15) + 3*mono(16) + 1._dp/2._dp*mono(28) - 1._dp/2._dp*mono(29)) + logeval(6)** &
     & 2*(3._dp/4._dp - 1._dp/2._dp*mono(1) - 7._dp/4._dp*mono(14) + 7._dp/2._dp*mono(15) - 3._dp/2._dp*mono(16) - &
     &  1._dp/4._dp*mono(28) + 1._dp/4._dp*mono(29))) + g4eval(32)*(-1 + 2*mono(1) - 4*mono(2) - mono(14) - 2* &
     & mono(15) - 2*mono(16) - 3*mono(28) + 5*mono(29) - 4*mono(30)) + g4eval(31)*(-3._dp/2._dp + 3*mono(1) - 4* &
     & mono(2) - 5._dp/2._dp*mono(14) + 3*mono(15) - 5*mono(16) - 5._dp/2._dp*mono(28) + 9._dp/2._dp*mono(29) - 4* &
     & mono(30)) + g4eval(12)*(10 - 8*mono(1) - mono(2) + 1._dp/2._dp*mono(14) + 11*mono(15) - 11*mono(16) + 4* &
     & mono(28) - 7._dp/2._dp*mono(29) - mono(30)) + g4eval(27)*(3._dp/2._dp - 3*mono(1) + 4*mono(2) + 5._dp/2._dp* &
     & mono(14) - 3*mono(15) + 5*mono(16) + 5._dp/2._dp*mono(28) - 9._dp/2._dp*mono(29) + 4*mono(30)) + g4eval(30)* &
     & (3._dp/2._dp - 3*mono(1) + 4*mono(2) + 5._dp/2._dp*mono(14) - 3*mono(15) + 5*mono(16) + 5._dp/2._dp*mono(28) - &
     &  9._dp/2._dp*mono(29) + 4*mono(30)) + logeval(1)*(logeval(3)*(logeval(5)*(1._dp/2._dp - mono(1) + 3._dp/2._dp* &
     & mono(14) - 5*mono(15) + 3*mono(16) - 1._dp/2._dp*mono(28) + 1._dp/2._dp*mono(29)) + logeval(6)*(-5._dp/2._dp + &
     &  5*mono(1) - 4*mono(2) - 11._dp/2._dp*mono(14) + 13*mono(15) - 11*mono(16) - 3._dp/2._dp*mono(28) + 7._dp/ &
     & 2._dp*mono(29) - 4*mono(30))) + logeval(1)*logeval(2)*(11 - 12*mono(1) + 7._dp/2._dp*mono(2) + 49._dp/4._dp* &
     & mono(14) - 21._dp/2._dp*mono(15) + 5._dp/2._dp*mono(16) + 8*mono(28) - 39._dp/4._dp*mono(29) + 7._dp/2._dp* &
     & mono(30)) + logeval(2)*(logeval(6)*(-13 + 14*mono(1) - 4*mono(2) - 13*mono(14) + 10*mono(15) - 2*mono(16) - 9* &
     & mono(28) + 11*mono(29) - 4*mono(30)) + logeval(5)*(8 - 8*mono(1) + 2*mono(2) + 3*mono(14) + 2*mono(15) - 2* &
     & mono(16) + 4*mono(28) - 5*mono(29) + 2*mono(30)))) + logeval(3)*(logeval(6)**2*(3._dp/2._dp - 3*mono(1) + 2* &
     & mono(2) + 7._dp/2._dp*mono(14) - 9*mono(15) + 7*mono(16) + 1._dp/2._dp*mono(28) - 3._dp/2._dp*mono(29) + 2* &
     & mono(30)) + logeval(5)*(8*inv(5)*inv(8)*mono(1) + logeval(6)*(-1 + 2*mono(1) - 3*mono(14) + 10*mono(15) - 6* &
     & mono(16) + mono(28) - mono(29)) + logeval(5)*(-1._dp/4._dp + 1._dp/2._dp*mono(1) - mono(2) - 1._dp/4._dp* &
     & mono(14) - 1._dp/2._dp*mono(15) - 1._dp/2._dp*mono(16) - 3._dp/4._dp*mono(28) + 5._dp/4._dp*mono(29) - &
     &  mono(30)) + inv(5)*inv(8)*(-90*mono(2) + 147*mono(3) - 167._dp/2._dp*mono(4) + 63._dp/4._dp*mono(5) + 2* &
     & mono(14) - 70*mono(15) + 129._dp/2._dp*mono(16) + 53._dp/2._dp*mono(17) - 237._dp/4._dp*mono(18) + 101._dp/ &
     & 4._dp*mono(19) - 2*mono(28) - 55*mono(29) + 115._dp/2._dp*mono(30) - 11._dp/2._dp*mono(31) - 107._dp/4._dp* &
     & mono(32) + 61._dp/4._dp*mono(33) - 4*mono(42) - 29*mono(43) + 56*mono(44) - 89._dp/2._dp*mono(45) + 15._dp/ &
     & 4._dp*mono(46) + 27._dp/4._dp*mono(47) - 2*mono(57) + 3*mono(58) - 21._dp/2._dp*mono(59) + 23._dp/4._dp* &
     & mono(60) + mono(61) - mono(72) + mono(73)))) + inv(2)*(3._dp/2._dp*inv(5)*mono(1) + logeval(1)*logeval(3)* &
     & mono(1)*(107._dp/2._dp*inv(5)*mono(1) + inv(5)*(-4 - 365._dp/4._dp*mono(2) + 175._dp/4._dp*mono(3) + 81._dp/ &
     & 2._dp*mono(14) - 213._dp/4._dp*mono(15) + 9._dp/4._dp*mono(16) + 33._dp/2._dp*mono(17) + 23*mono(28) - 9* &
     & mono(29) - 111._dp/4._dp*mono(30) + 79._dp/4._dp*mono(31) + 51._dp/2._dp*mono(42) - 173._dp/4._dp*mono(43) + &
     &  79._dp/4._dp*mono(44))) + inv(5)*(-163._dp/4._dp*mono(2) + 64*mono(3) - 2905._dp/108._dp*mono(4) + 1._dp/ &
     & 2._dp*mono(14) - 147._dp/4._dp*mono(15) - 77._dp/3._dp*mono(16) + 13097._dp/108._dp*mono(17) - 3553._dp/ &
     & 54._dp*mono(18) + mono(28) - 517._dp/6._dp*mono(29) + 1723._dp/12._dp*mono(30) - 1898._dp/27._dp*mono(31) + &
     &  587._dp/108._dp*mono(32) + 1._dp/2._dp*mono(42) - 43._dp/12._dp*mono(43) - 9._dp/2._dp*mono(44) + 587._dp/ &
     & 108._dp*mono(45)) + logeval(3)*(inv(5)**2*(-15._dp/4._dp*mono(2) + 613._dp/6._dp*mono(3) - 2297._dp/12._dp* &
     & mono(4) + 805._dp/9._dp*mono(5) - 11._dp/2._dp*mono(15) + 1187._dp/6._dp*mono(16) - 899._dp/2._dp*mono(17) + &
     &  5779._dp/18._dp*mono(18) - 703._dp/9._dp*mono(19) - 3._dp/4._dp*mono(28) + 541._dp/6._dp*mono(29) - 645._dp/ &
     & 2._dp*mono(30) + 6659._dp/18._dp*mono(31) - 5711._dp/36._dp*mono(32) + 4._dp/9._dp*mono(33) - 3._dp/2._dp* &
     & mono(42) - 427._dp/6._dp*mono(43) + 287._dp/2._dp*mono(44) - 1547._dp/18._dp*mono(45) + 8._dp/9._dp*mono(46) - &
     &  3._dp/4._dp*mono(56) + 7._dp/6._dp*mono(57) - 53._dp/12._dp*mono(58) + 4._dp/9._dp*mono(59)) + inv(5)* &
     & logeval(3)*mono(1)*(3*inv(9)*mono(2) + inv(9)*(-75._dp/2._dp*mono(3) + 64*mono(4) - 185._dp/6._dp*mono(5) + &
     &  11*mono(14) - 627._dp/4._dp*mono(15) + 1483._dp/4._dp*mono(16) - 4393._dp/12._dp*mono(17) + 697._dp/4._dp* &
     & mono(18) - 77._dp/2._dp*mono(19) - 113*mono(28) + 1129._dp/4._dp*mono(29) - 3007._dp/12._dp*mono(30) + &
     &  635._dp/12._dp*mono(31) + 491._dp/12._dp*mono(32) - 41._dp/2._dp*mono(33) - 49*mono(42) + 53*mono(43) + &
     &  287._dp/6._dp*mono(44) - 619._dp/6._dp*mono(45) + 353._dp/6._dp*mono(46) - 77._dp/6._dp*mono(47) - 66* &
     & mono(56) + 178*mono(57) - 1079._dp/6._dp*mono(58) + 238._dp/3._dp*mono(59) - 77._dp/6._dp*mono(60))) + &
     &  logeval(6)*(16*inv(5)*inv(8)*mono(1) + inv(5)*inv(8)*(-226*mono(2) + 563*mono(3) - 3371._dp/6._dp*mono(4) + &
     &  2971._dp/12._dp*mono(5) - 481._dp/12._dp*mono(6) + 2*mono(14) - 168*mono(15) + 677._dp/2._dp*mono(16) - &
     &  436._dp/3._dp*mono(17) - 1945._dp/12._dp*mono(18) + 1151._dp/6._dp*mono(19) - 249._dp/4._dp*mono(20) - 2* &
     & mono(28) - 125*mono(29) + 465._dp/2._dp*mono(30) - 287._dp/3._dp*mono(31) - 1067._dp/12._dp*mono(32) + &
     &  334._dp/3._dp*mono(33) - 161._dp/4._dp*mono(34) - 4*mono(42) - 89*mono(43) + 257*mono(44) - 1751._dp/6._dp* &
     & mono(45) + 1639._dp/12._dp*mono(46) + 5*mono(47) - 229._dp/12._dp*mono(48) - 2*mono(57) + 5*mono(58) - 59._dp/ &
     & 2._dp*mono(59) + 173._dp/4._dp*mono(60) - 205._dp/12._dp*mono(61) - mono(62) - mono(72) + 2*mono(73) - &
     &  mono(74))))) + inv(4)*(g4eval(42)*(-1._dp/2._dp + mono(1)*(1 + 67*mono(14) - 66*mono(15)) + mono(14)*(-33 + &
     &  67._dp/2._dp*mono(14) - 33*mono(15)) + 33*mono(15)) + mono(14)*(18*g4eval(48) + (-3._dp/2._dp*g4eval(21) - &
     &  23*g4eval(41) - 18*g4eval(48))*mono(14) + g4eval(41)*(24 - mono(15)) + g4eval(21)*(5 + 3*mono(15) - 1._dp/ &
     & 2._dp*mono(28))) + mono(1)*((3*g4eval(21) + 48*g4eval(41) + 36*g4eval(48))*mono(1)*mono(14) + mono(14)*(-54* &
     & g4eval(48) + (3._dp/2._dp*g4eval(21) + 23*g4eval(41) + 18*g4eval(48))*mono(14) + g4eval(41)*(-72 + mono(15)) + &
     &  g4eval(21)*(-8 - 3*mono(15) + 1._dp/2._dp*mono(28)))) + g4eval(38)*(-1 + 2*mono(1) - 12*mono(14) + 38* &
     & mono(15) - 24*mono(16) + 10*mono(28) - 6*mono(29) - 3*mono(30)) + g4eval(47)*(-3._dp/2._dp + 3*mono(1) + 3* &
     & mono(14) - 6*mono(15) + 6*mono(16) - 7._dp/2._dp*mono(28) + 7*mono(29) - 2*mono(30)) + g3eval(18)*logeval(6)* &
     & (-3._dp/2._dp + 3*mono(1) + 3*mono(14) - 6*mono(15) + 6*mono(16) - 7._dp/2._dp*mono(28) + 7*mono(29) - 2* &
     & mono(30)) + g4eval(43)*(1._dp/2._dp - mono(1) + 3*mono(14) - 10*mono(15) + 6*mono(16) - 9._dp/2._dp*mono(28) + &
     &  5*mono(29) - mono(30)) + g4eval(40)*(-1._dp/2._dp + mono(1) - 3*mono(14) + 10*mono(15) - 6*mono(16) + 9._dp/ &
     & 2._dp*mono(28) - 5*mono(29) + mono(30)) + g4eval(46)*(3._dp/2._dp - 3*mono(1) - 3*mono(14) + 6*mono(15) - 6* &
     & mono(16) + 7._dp/2._dp*mono(28) - 7*mono(29) + 2*mono(30)) + g4eval(39)*(3._dp/2._dp - 3*mono(1) + 21* &
     & mono(14) - 66*mono(15) + 42*mono(16) - 41._dp/2._dp*mono(28) + 17*mono(29) + 2*mono(30)) + g2eval(4)* &
     & (logeval(6)**2*(-1._dp/2._dp + mono(1) - 6*mono(14) + 19*mono(15) - 12*mono(16) + 5*mono(28) - 3*mono(29) - &
     &  3._dp/2._dp*mono(30)) + logeval(5)*(logeval(5)*(-1._dp/4._dp + 1._dp/2._dp*mono(1) + 9._dp/2._dp*mono(14) - &
     &  13*mono(15) + 9*mono(16) - 21._dp/4._dp*mono(28) + 13._dp/2._dp*mono(29) - mono(30)) + logeval(6)*(1 - 2* &
     & mono(1) - 2*mono(15) + 2*mono(28) - 6*mono(29) + 3*mono(30)))) + g4eval(20)*(-15._dp/2._dp + 7*mono(1) - 24* &
     & mono(14) + 28*mono(15) - 6*mono(16) - 33._dp/2._dp*mono(28) + 13*mono(29) + mono(30) - 7*mono(42) + 6* &
     & mono(43)) + g4eval(22)*(19._dp/2._dp - 7*mono(1) - 42*mono(14) + 88*mono(15) - 39*mono(16) + 38*mono(28) - &
     &  153._dp/2._dp*mono(29) + 45*mono(30) + 11._dp/2._dp*mono(42) - 7._dp/2._dp*mono(43)) + g4eval(16)*(61._dp/ &
     & 4._dp - 27._dp/2._dp*mono(1) + 23*mono(14) + 2*mono(15) - 39._dp/2._dp*mono(16) + 76*mono(28) - 439._dp/4._dp* &
     & mono(29) + 79._dp/2._dp*mono(30) + 37._dp/4._dp*mono(42) - 29._dp/4._dp*mono(43)) + g4eval(23)*(-19._dp/ &
     & 4._dp + 7._dp/2._dp*mono(1) + 21*mono(14) - 44*mono(15) + 39._dp/2._dp*mono(16) - 19*mono(28) + 153._dp/4._dp* &
     & mono(29) - 45._dp/2._dp*mono(30) - 11._dp/4._dp*mono(42) + 7._dp/4._dp*mono(43)) + g3eval(9)*logeval(6)*(- &
     & 19._dp/4._dp + 7._dp/2._dp*mono(1) + 21*mono(14) - 44*mono(15) + 39._dp/2._dp*mono(16) - 19*mono(28) + &
     &  153._dp/4._dp*mono(29) - 45._dp/2._dp*mono(30) - 11._dp/4._dp*mono(42) + 7._dp/4._dp*mono(43)) + g4eval(13)* &
     & (-51._dp/4._dp + 23._dp/2._dp*mono(1) - 17*mono(14) + 30*mono(15) - 33._dp/2._dp*mono(16) + 29*mono(28) - &
     &  231._dp/4._dp*mono(29) + 51._dp/2._dp*mono(30) - 35._dp/4._dp*mono(42) + 31._dp/4._dp*mono(43)) + g4eval(9)* &
     & (-55._dp/4._dp + 25._dp/2._dp*mono(1) - 37*mono(14) + 44*mono(15) - 21._dp/2._dp*mono(16) - 29._dp/2._dp* &
     & mono(28) + 15._dp/4._dp*mono(29) + 15._dp/2._dp*mono(30) - 37._dp/4._dp*mono(42) + 33._dp/4._dp*mono(43)) + &
     &  logeval(6)*(mono(14)*(3._dp/2._dp*g3eval(8)*mono(14) + g3eval(8)*(-5 - 3*mono(15) + 1._dp/2._dp*mono(28))) + &
     &  mono(1)*(-3*g3eval(8)*mono(1)*mono(14) + mono(14)*(-3._dp/2._dp*g3eval(8)*mono(14) + g3eval(8)*(8 + 3* &
     & mono(15) - 1._dp/2._dp*mono(28)))) + logeval(6)**2*(55._dp/24._dp - 7._dp/4._dp*mono(1) + 15*mono(14) - &
     &  43._dp/3._dp*mono(15) + 3._dp/4._dp*mono(16) + 223._dp/12._dp*mono(28) - 181._dp/8._dp*mono(29) + 21._dp/ &
     & 4._dp*mono(30) + 11._dp/8._dp*mono(42) - 25._dp/24._dp*mono(43))) + g4eval(19)*(17 - 10*mono(1) - 9*mono(2) + &
     &  167._dp/2._dp*mono(14) - 133*mono(15) + 45*mono(16) + 15*mono(28) + 3*mono(29) - 21*mono(30) + 29._dp/2._dp* &
     & mono(42) - 6*mono(43) - 9*mono(44)) + g4eval(14)*(-3._dp/4._dp + 11._dp/2._dp*mono(1) - 8*mono(2) + 90* &
     & mono(14) - 156*mono(15) + 111._dp/2._dp*mono(16) + 12*mono(28) - 3._dp/4._dp*mono(29) - 45._dp/2._dp* &
     & mono(30) - 3._dp/4._dp*mono(42) + 19._dp/4._dp*mono(43) - 8*mono(44)) + g4eval(24)*(-11._dp/4._dp + 11._dp/ &
     & 2._dp*mono(1) - 4*mono(2) + 60*mono(14) - 84*mono(15) + 39._dp/2._dp*mono(16) + 28*mono(28) - 83._dp/4._dp* &
     & mono(29) - 25._dp/2._dp*mono(30) - 11._dp/4._dp*mono(42) + 19._dp/4._dp*mono(43) - 4*mono(44)) + g4eval(26)*(- &
     & 7._dp/2._dp + mono(1) + 4*mono(2) + 23*mono(14) - 40*mono(15) + 21*mono(16) - 10*mono(28) + 57._dp/2._dp* &
     & mono(29) - 15*mono(30) - 1._dp/2._dp*mono(42) - 5._dp/2._dp*mono(43) + 4*mono(44)) + g4eval(25)*(11._dp/ &
     & 4._dp - 11._dp/2._dp*mono(1) + 4*mono(2) - 60*mono(14) + 84*mono(15) - 39._dp/2._dp*mono(16) - 28*mono(28) + &
     &  83._dp/4._dp*mono(29) + 25._dp/2._dp*mono(30) + 11._dp/4._dp*mono(42) - 19._dp/4._dp*mono(43) + 4*mono(44)) + &
     &  zeta3*(43._dp/4._dp - 23._dp/2._dp*mono(1) + 6*mono(2) - 15*mono(14) + 51*mono(15) - 45._dp/2._dp*mono(16) + &
     &  90*mono(28) - 657._dp/4._dp*mono(29) + 171._dp/2._dp*mono(30) + 31._dp/4._dp*mono(42) - 43._dp/4._dp* &
     & mono(43) + 6*mono(44)) + g3eval(13)*(1._dp/4._dp + 21._dp/4._dp*mono(14) - 7*mono(15) + 5._dp/2._dp*mono(16) + &
     &  2*mono(28) - 1._dp/2._dp*mono(29) - 3._dp/4._dp*mono(30) + 1._dp/2._dp*mono(43) - 1._dp/4._dp*mono(44)) + &
     &  g2eval(2)*logeval(6)*(-1._dp/4._dp - 21._dp/4._dp*mono(14) + 7*mono(15) - 5._dp/2._dp*mono(16) - 2*mono(28) + &
     &  1._dp/2._dp*mono(29) + 3._dp/4._dp*mono(30) - 1._dp/2._dp*mono(43) + 1._dp/4._dp*mono(44)) + logeval(5)* &
     & (mono(14)*(-3._dp/2._dp*g3eval(8)*mono(14) + g3eval(8)*(5 + 3*mono(15) - 1._dp/2._dp*mono(28))) + mono(1)*(3* &
     & g3eval(8)*mono(1)*mono(14) + mono(14)*(3._dp/2._dp*g3eval(8)*mono(14) + g3eval(8)*(-8 - 3*mono(15) + 1._dp/ &
     & 2._dp*mono(28)))) + g3eval(15)*(-1 + 2*mono(1) + 2*mono(15) - 2*mono(28) + 6*mono(29) - 3*mono(30)) + &
     &  g3eval(16)*(-1._dp/2._dp + mono(1) + 9*mono(14) - 26*mono(15) + 18*mono(16) - 15._dp/2._dp*mono(28) + 7* &
     & mono(29) + mono(30)) + g3eval(18)*(3._dp/2._dp - 3*mono(1) - 15*mono(14) + 42*mono(15) - 30*mono(16) + 31._dp/ &
     & 2._dp*mono(28) - 19*mono(29) + 2*mono(30)) + g3eval(9)*(19._dp/4._dp - 7._dp/2._dp*mono(1) - 21*mono(14) + 44* &
     & mono(15) - 39._dp/2._dp*mono(16) + 19*mono(28) - 153._dp/4._dp*mono(29) + 45._dp/2._dp*mono(30) + 11._dp/ &
     & 4._dp*mono(42) - 7._dp/4._dp*mono(43)) + logeval(5)*logeval(6)*(17._dp/8._dp - 5._dp/4._dp*mono(1) - 7._dp/ &
     & 2._dp*mono(14) + 5*mono(15) + 3._dp/4._dp*mono(16) + 7._dp/2._dp*mono(28) - 83._dp/8._dp*mono(29) + 35._dp/ &
     & 4._dp*mono(30) + 9._dp/8._dp*mono(42) - 5._dp/8._dp*mono(43)) + logeval(6)**2*(-55._dp/8._dp + 21._dp/4._dp* &
     & mono(1) - 33*mono(14) + 31*mono(15) - 9._dp/4._dp*mono(16) - 175._dp/4._dp*mono(28) + 447._dp/8._dp*mono(29) - &
     &  63._dp/4._dp*mono(30) - 33._dp/8._dp*mono(42) + 25._dp/8._dp*mono(43)) + g2eval(2)*(1._dp/4._dp + 21._dp/ &
     & 4._dp*mono(14) - 7*mono(15) + 5._dp/2._dp*mono(16) + 2*mono(28) - 1._dp/2._dp*mono(29) - 3._dp/4._dp* &
     & mono(30) + 1._dp/2._dp*mono(43) - 1._dp/4._dp*mono(44))) + g3eval(15)*(logeval(6)*(1 - 2*mono(1) + 12* &
     & mono(14) - 38*mono(15) + 24*mono(16) - 10*mono(28) + 6*mono(29) + 3*mono(30)) + inv(5)*inv(9)*(-2*mono(3) + &
     &  16*mono(4) - 16*mono(5) - 10*mono(15) + 78*mono(16) - 133*mono(17) + 191*mono(18) - 130*mono(19) - 8* &
     & mono(28) + 65._dp/2._dp*mono(29) + 398*mono(30) - 1331._dp/2._dp*mono(31) + 363*mono(32) - 116*mono(33) - 47* &
     & mono(42) + 942*mono(43) - 1629*mono(44) + 956*mono(45) - 204*mono(46) - 2*mono(47) + 375*mono(56) - 1363._dp/ &
     & 2._dp*mono(57) + 378*mono(58) - 99._dp/2._dp*mono(59) - 8*mono(60) + 30*mono(69) - 45*mono(70) + 23*mono(71) - &
     &  4*mono(72))) + g3eval(16)*(logeval(6)*(1._dp/2._dp - mono(1) - 21*mono(14) + 62*mono(15) - 42*mono(16) + &
     &  39._dp/2._dp*mono(28) - 19*mono(29) - mono(30)) + inv(5)*inv(9)*(2*mono(3) - 16*mono(4) + 16*mono(5) + 10* &
     & mono(15) - 78*mono(16) + 133*mono(17) - 191*mono(18) + 130*mono(19) + 8*mono(28) - 65._dp/2._dp*mono(29) - &
     &  398*mono(30) + 1331._dp/2._dp*mono(31) - 363*mono(32) + 116*mono(33) + 47*mono(42) - 942*mono(43) + 1629* &
     & mono(44) - 956*mono(45) + 204*mono(46) + 2*mono(47) - 375*mono(56) + 1363._dp/2._dp*mono(57) - 378*mono(58) + &
     &  99._dp/2._dp*mono(59) + 8*mono(60) - 30*mono(69) + 45*mono(70) - 23*mono(71) + 4*mono(72))) + logeval(1)* &
     & (logeval(6)**2*(25._dp/8._dp - 11._dp/4._dp*mono(1) - 15*mono(14) + 19*mono(15) - 9._dp/4._dp*mono(16) - &
     &  103._dp/4._dp*mono(28) + 351._dp/8._dp*mono(29) - 63._dp/4._dp*mono(30) + 47._dp/8._dp*mono(42) - 39._dp/ &
     & 8._dp*mono(43)) + logeval(5)*(logeval(6)*(15._dp/4._dp - 5._dp/2._dp*mono(1) + 36*mono(14) - 38*mono(15) + &
     &  9._dp/2._dp*mono(16) + 115._dp/2._dp*mono(28) - 351._dp/4._dp*mono(29) + 63._dp/2._dp*mono(30) - 7._dp/4._dp* &
     & mono(42) + 7._dp/4._dp*mono(43)) + logeval(5)*(-25._dp/8._dp + 9._dp/4._dp*mono(1) + 1._dp/2._dp*mono(14) - 2* &
     & mono(15) - 3._dp/4._dp*mono(16) - 13._dp/2._dp*mono(28) + 107._dp/8._dp*mono(29) - 35._dp/4._dp*mono(30) - &
     &  17._dp/8._dp*mono(42) + 13._dp/8._dp*mono(43))) + logeval(1)*(logeval(5)*(-3._dp/8._dp + 1._dp/4._dp* &
     & mono(1) - 27._dp/2._dp*mono(14) + 16*mono(15) - 9._dp/4._dp*mono(16) - 97._dp/4._dp*mono(28) + 327._dp/8._dp* &
     & mono(29) - 63._dp/4._dp*mono(30) + 19._dp/8._dp*mono(42) - 15._dp/8._dp*mono(43)) + logeval(6)*(-49._dp/ &
     & 8._dp + 19._dp/4._dp*mono(1) + 6*mono(14) - 13*mono(15) + 9._dp/4._dp*mono(16) + 67._dp/4._dp*mono(28) - &
     &  303._dp/8._dp*mono(29) + 63._dp/4._dp*mono(30) - 71._dp/8._dp*mono(42) + 55._dp/8._dp*mono(43)) + logeval(1)* &
     & (55._dp/24._dp - 7._dp/4._dp*mono(1) - 5._dp/4._dp*mono(14) + 23._dp/6._dp*mono(15) - 3._dp/4._dp*mono(16) - &
     &  29._dp/6._dp*mono(28) + 97._dp/8._dp*mono(29) - 21._dp/4._dp*mono(30) + 77._dp/24._dp*mono(42) - 59._dp/ &
     & 24._dp*mono(43))) + inv(5)**2*inv(7)*(43._dp/4._dp*mono(2) - 373._dp/4._dp*mono(3) + 415._dp/6._dp*mono(4) + &
     &  39._dp/2._dp*mono(15) - 1181._dp/6._dp*mono(16) - 469._dp/4._dp*mono(17) + 1155._dp/4._dp*mono(18) - 415._dp/ &
     & 6._dp*mono(19) + 31._dp/4._dp*mono(28) - 1439._dp/12._dp*mono(29) - 2687._dp/4._dp*mono(30) + 9097._dp/12._dp* &
     & mono(31) - 91*mono(32) - 349._dp/6._dp*mono(33) - 67._dp/3._dp*mono(42) - 8569._dp/12._dp*mono(43) + 3727._dp/ &
     & 12._dp*mono(44) + 2841._dp/4._dp*mono(45) - 7529._dp/12._dp*mono(46) + 379._dp/3._dp*mono(47) - 975._dp/4._dp* &
     & mono(56) - 5689._dp/12._dp*mono(57) + 2797._dp/2._dp*mono(58) - 2217._dp/2._dp*mono(59) + 1721._dp/6._dp* &
     & mono(60) - 9*mono(61) - 1006._dp/3._dp*mono(69) + 8209._dp/12._dp*mono(70) - 7001._dp/12._dp*mono(71) + &
     &  593._dp/3._dp*mono(72) - 18*mono(73) + 8._dp/3._dp*mono(83) - 229._dp/6._dp*mono(84) + 217._dp/6._dp* &
     & mono(85) - 9*mono(86))) + inv(2)*(g2eval(4)*inv(5)*inv(7)*(635._dp/12._dp*mono(2) - 1205._dp/12._dp*mono(3) + &
     &  281._dp/6._dp*mono(4) - 4*mono(14) + 337._dp/3._dp*mono(15) - 905._dp/6._dp*mono(16) - 545._dp/12._dp* &
     & mono(17) + 1577._dp/12._dp*mono(18) - 281._dp/6._dp*mono(19) + 425._dp/12._dp*mono(28) + 427._dp/12._dp* &
     & mono(29) - 4055._dp/12._dp*mono(30) + 6233._dp/12._dp*mono(31) - 967._dp/3._dp*mono(32) + 379._dp/6._dp* &
     & mono(33) + 26*mono(42) - 1095._dp/4._dp*mono(43) + 2585._dp/4._dp*mono(44) - 6857._dp/12._dp*mono(45) + &
     &  2143._dp/12._dp*mono(46) - 37._dp/3._dp*mono(47) - 1297._dp/12._dp*mono(56) + 4127._dp/12._dp*mono(57) - &
     &  1160._dp/3._dp*mono(58) + 533._dp/3._dp*mono(59) - 193._dp/6._dp*mono(60) + 2*mono(61) + 77._dp/3._dp* &
     & mono(69) - 283._dp/4._dp*mono(70) + 273._dp/4._dp*mono(71) - 167._dp/6._dp*mono(72) + 4*mono(73) - 4* &
     & mono(83) + 10*mono(84) - 8*mono(85) + 2*mono(86)) + inv(5)**2*inv(7)*logeval(5)*(-1._dp/2._dp*mono(2) - &
     &  37._dp/3._dp*mono(3) + 143._dp/6._dp*mono(4) - 109._dp/9._dp*mono(5) + 2*mono(15) - 1003._dp/12._dp* &
     & mono(16) + 365._dp/2._dp*mono(17) - 4589._dp/36._dp*mono(18) + 70._dp/9._dp*mono(19) + 109._dp/9._dp* &
     & mono(20) + 7._dp/2._dp*mono(28) - 697._dp/6._dp*mono(29) + 222*mono(30) - 331._dp/36._dp*mono(31) - 2776._dp/ &
     & 9._dp*mono(32) + 8927._dp/36._dp*mono(33) - 169._dp/3._dp*mono(34) - 455._dp/12._dp*mono(42) + 71._dp/6._dp* &
     & mono(43) + 2341._dp/6._dp*mono(44) - 8945._dp/9._dp*mono(45) + 33541._dp/36._dp*mono(46) - 6773._dp/18._dp* &
     & mono(47) + 313._dp/6._dp*mono(48) - 61._dp/2._dp*mono(56) + 4243._dp/12._dp*mono(57) - 1048*mono(58) + &
     &  3691._dp/3._dp*mono(59) - 5855._dp/9._dp*mono(60) + 4759._dp/36._dp*mono(61) - 67._dp/18._dp*mono(62) + &
     &  1255._dp/12._dp*mono(69) - 432*mono(70) + 7583._dp/12._dp*mono(71) - 7553._dp/18._dp*mono(72) + 1061._dp/ &
     & 9._dp*mono(73) - 85._dp/9._dp*mono(74) - 80._dp/3._dp*mono(83) + 965._dp/12._dp*mono(84) - 92*mono(85) + &
     &  1615._dp/36._dp*mono(86) - 139._dp/18._dp*mono(87) + 4*mono(97) - 10*mono(98) + 8*mono(99) - 2*mono(100)) + &
     &  inv(5)**2*inv(7)*logeval(6)*(mono(2) - 28*mono(3) + 105._dp/2._dp*mono(4) - 407._dp/18._dp*mono(5) - &
     &  mono(15) + 65._dp/12._dp*mono(16) - 116*mono(17) + 9109._dp/36._dp*mono(18) - 2641._dp/18._dp*mono(19) + &
     &  407._dp/18._dp*mono(20) - 3*mono(28) + 485._dp/6._dp*mono(29) - 627._dp/2._dp*mono(30) + 13895._dp/36._dp* &
     & mono(31) - 265._dp/9._dp*mono(32) - 4573._dp/36._dp*mono(33) + 99._dp/2._dp*mono(34) + 485._dp/12._dp* &
     & mono(42) - 89*mono(43) - 446._dp/3._dp*mono(44) + 7174._dp/9._dp*mono(45) - 34547._dp/36._dp*mono(46) + &
     &  4586._dp/9._dp*mono(47) - 92*mono(48) + 35*mono(56) - 3901._dp/12._dp*mono(57) + 3340._dp/3._dp*mono(58) - &
     &  4546._dp/3._dp*mono(59) + 17111._dp/18._dp*mono(60) - 7943._dp/36._dp*mono(61) + 49._dp/9._dp*mono(62) - &
     &  1213._dp/12._dp*mono(69) + 2977._dp/6._dp*mono(70) - 9695._dp/12._dp*mono(71) + 5333._dp/9._dp*mono(72) - &
     &  3155._dp/18._dp*mono(73) + 116._dp/9._dp*mono(74) + 83._dp/3._dp*mono(83) - 1027._dp/12._dp*mono(84) + 105* &
     & mono(85) - 1931._dp/36._dp*mono(86) + 85._dp/9._dp*mono(87) - 4*mono(97) + 10*mono(98) - 8*mono(99) + 2* &
     & mono(100))) + inv(4)*((51._dp/2._dp*g3eval(19)*inv(9) - 51._dp/4._dp*g3eval(20)*inv(9))*mono(2) + g2eval(4)* &
     & (logeval(5)*(-2*inv(5)*mono(1) + inv(5)*(45._dp/2._dp*mono(2) - 71._dp/4._dp*mono(3) + 1._dp/2._dp*mono(14) + &
     &  13*mono(15) + 191._dp/4._dp*mono(16) - 93._dp/2._dp*mono(17) - 3._dp/2._dp*mono(28) + 279._dp/4._dp* &
     & mono(29) + 16*mono(30) - 259._dp/4._dp*mono(31) + 12*mono(32) + 45._dp/4._dp*mono(42) + 213._dp/2._dp* &
     & mono(43) - 385._dp/4._dp*mono(44) + 12*mono(45) + 42*mono(56) - 37._dp/4._dp*mono(57) - 15*mono(58) + 67._dp/ &
     & 4._dp*mono(69) - 13*mono(70))) + logeval(6)*(2*inv(5)*mono(1) + inv(5)*(-45._dp/2._dp*mono(2) + 71._dp/4._dp* &
     & mono(3) + 3._dp/2._dp*mono(14) - 15*mono(15) - 415._dp/4._dp*mono(16) + 201._dp/2._dp*mono(17) + 15._dp/2._dp* &
     & mono(28) - 751._dp/4._dp*mono(29) + 34*mono(30) + 475._dp/4._dp*mono(31) - 12*mono(32) - 245._dp/4._dp* &
     & mono(42) - 349._dp/2._dp*mono(43) + 809._dp/4._dp*mono(44) - 12*mono(45) - 98*mono(56) + 229._dp/4._dp* &
     & mono(57) + 15*mono(58) - 75._dp/4._dp*mono(69) + 13*mono(70)))) + g3eval(18)*inv(5)*inv(9)*(2*mono(3) - 23* &
     & mono(4) + 18*mono(5) + 4*mono(15) - 86*mono(16) + 137*mono(17) - 87*mono(18) + 15*mono(19) - 8*mono(28) - 39* &
     & mono(29) + 70*mono(30) - 21*mono(31) - 43*mono(32) + 13*mono(33) - 12*mono(34) - 14*mono(42) + 185*mono(43) - &
     &  407*mono(44) + 328*mono(45) - 183*mono(46) + 53*mono(47) - 12*mono(48) + 140*mono(56) - 307*mono(57) + 183* &
     & mono(58) - 90*mono(59) + 50*mono(60) - 11*mono(61) + 34*mono(69) - 177*mono(70) + 197*mono(71) - 81*mono(72) + &
     &  14*mono(73) - 64*mono(83) + 118*mono(84) - 69*mono(85) + 13*mono(86)) + logeval(5)*(51._dp/4._dp*g2eval(5)* &
     & inv(9)*mono(2) + g2eval(5)*inv(9)*(-8*mono(3) + 52*mono(14) - 86*mono(15) + 185._dp/4._dp*mono(16) + 12* &
     & mono(17) - 7._dp/2._dp*mono(18) + 2*mono(28) + 70*mono(29) - 645._dp/4._dp*mono(30) + 377._dp/2._dp*mono(31) - &
     &  303._dp/4._dp*mono(32) + 12*mono(33) - 302*mono(42) + 920*mono(43) - 4115._dp/4._dp*mono(44) + 1161._dp/ &
     & 2._dp*mono(45) - 609._dp/4._dp*mono(46) + 12*mono(47) - 190*mono(56) + 550*mono(57) - 1069._dp/2._dp* &
     & mono(58) + 437._dp/2._dp*mono(59) - 129._dp/4._dp*mono(60) + 6*mono(69) - 2*mono(70) - 13._dp/2._dp*mono(71) + &
     &  11._dp/2._dp*mono(72) - 5._dp/4._dp*mono(73) - 8*mono(83) + 20*mono(84) - 18*mono(85) + 7*mono(86) - &
     &  mono(87))) + g3eval(19)*inv(9)*(-16*mono(3) + 104*mono(14) - 172*mono(15) + 185._dp/2._dp*mono(16) + 24* &
     & mono(17) - 7*mono(18) + 4*mono(28) + 140*mono(29) - 645._dp/2._dp*mono(30) + 377*mono(31) - 303._dp/2._dp* &
     & mono(32) + 24*mono(33) - 604*mono(42) + 1840*mono(43) - 4115._dp/2._dp*mono(44) + 1161*mono(45) - 609._dp/ &
     & 2._dp*mono(46) + 24*mono(47) - 380*mono(56) + 1100*mono(57) - 1069*mono(58) + 437*mono(59) - 129._dp/2._dp* &
     & mono(60) + 12*mono(69) - 4*mono(70) - 13*mono(71) + 11*mono(72) - 5._dp/2._dp*mono(73) - 16*mono(83) + 40* &
     & mono(84) - 36*mono(85) + 14*mono(86) - 2*mono(87)) + g3eval(20)*inv(9)*(8*mono(3) - 52*mono(14) + 86* &
     & mono(15) - 185._dp/4._dp*mono(16) - 12*mono(17) + 7._dp/2._dp*mono(18) - 2*mono(28) - 70*mono(29) + 645._dp/ &
     & 4._dp*mono(30) - 377._dp/2._dp*mono(31) + 303._dp/4._dp*mono(32) - 12*mono(33) + 302*mono(42) - 920*mono(43) + &
     &  4115._dp/4._dp*mono(44) - 1161._dp/2._dp*mono(45) + 609._dp/4._dp*mono(46) - 12*mono(47) + 190*mono(56) - &
     &  550*mono(57) + 1069._dp/2._dp*mono(58) - 437._dp/2._dp*mono(59) + 129._dp/4._dp*mono(60) - 6*mono(69) + 2* &
     & mono(70) + 13._dp/2._dp*mono(71) - 11._dp/2._dp*mono(72) + 5._dp/4._dp*mono(73) + 8*mono(83) - 20*mono(84) + &
     &  18*mono(85) - 7*mono(86) + mono(87)) + logeval(6)*(-51._dp/4._dp*g2eval(5)*inv(9)*mono(2) + g2eval(5)*inv(9)* &
     & (8*mono(3) - 52*mono(14) + 86*mono(15) - 185._dp/4._dp*mono(16) - 12*mono(17) + 7._dp/2._dp*mono(18) - 2* &
     & mono(28) - 70*mono(29) + 645._dp/4._dp*mono(30) - 377._dp/2._dp*mono(31) + 303._dp/4._dp*mono(32) - 12* &
     & mono(33) + 302*mono(42) - 920*mono(43) + 4115._dp/4._dp*mono(44) - 1161._dp/2._dp*mono(45) + 609._dp/4._dp* &
     & mono(46) - 12*mono(47) + 190*mono(56) - 550*mono(57) + 1069._dp/2._dp*mono(58) - 437._dp/2._dp*mono(59) + &
     &  129._dp/4._dp*mono(60) - 6*mono(69) + 2*mono(70) + 13._dp/2._dp*mono(71) - 11._dp/2._dp*mono(72) + 5._dp/ &
     & 4._dp*mono(73) + 8*mono(83) - 20*mono(84) + 18*mono(85) - 7*mono(86) + mono(87))) + logeval(1)*(logeval(1)* &
     & (86._dp/3._dp*inv(5)*inv(8)*mono(1) + inv(5)*inv(8)*(3*mono(2) - 256._dp/3._dp*mono(3) + 275._dp/4._dp* &
     & mono(4) - 365._dp/24._dp*mono(5) + 98._dp/3._dp*mono(14) + 1183._dp/6._dp*mono(15) - 1624._dp/3._dp*mono(16) + &
     &  2597._dp/6._dp*mono(17) - 2923._dp/24._dp*mono(18) - 55._dp/24._dp*mono(19) + 1321._dp/6._dp*mono(28) - &
     &  823._dp/2._dp*mono(29) + 979._dp/12._dp*mono(30) + 8225._dp/24._dp*mono(31) - 2679._dp/8._dp*mono(32) + &
     &  2449._dp/24._dp*mono(33) - 12*mono(34) + 231._dp/2._dp*mono(42) - 3563._dp/6._dp*mono(43) + 26203._dp/24._dp* &
     & mono(44) - 21925._dp/24._dp*mono(45) + 7255._dp/24._dp*mono(46) - 305._dp/24._dp*mono(47) - 12*mono(48) - &
     &  1229._dp/6._dp*mono(56) + 2761._dp/6._dp*mono(57) - 6911._dp/24._dp*mono(58) - 2929._dp/24._dp*mono(59) + &
     &  4931._dp/24._dp*mono(60) - 218._dp/3._dp*mono(61) - 509._dp/6._dp*mono(69) + 234*mono(70) - 7111._dp/24._dp* &
     & mono(71) + 4205._dp/24._dp*mono(72) - 20*mono(73) - 113._dp/6._dp*mono(74) - 539._dp/24._dp*mono(85) + &
     &  235._dp/6._dp*mono(86) - 113._dp/6._dp*mono(87))) + inv(5)*inv(8)*inv(9)*logeval(5)*(-142._dp/3._dp*mono(3) + &
     &  122*mono(4) - 695._dp/6._dp*mono(5) + 48*mono(6) - 22._dp/3._dp*mono(7) - 556._dp/3._dp*mono(15) + 608* &
     & mono(16) - 768*mono(17) + 659._dp/2._dp*mono(18) + 637._dp/6._dp*mono(19) - 355._dp/3._dp*mono(20) + 45._dp/ &
     & 2._dp*mono(21) - 556._dp/3._dp*mono(28) + 914*mono(29) - 6938._dp/3._dp*mono(30) + 9928._dp/3._dp*mono(31) - &
     &  6259._dp/2._dp*mono(32) + 25799._dp/12._dp*mono(33) - 1022*mono(34) + 1111._dp/4._dp*mono(35) - 24*mono(36) + &
     &  920._dp/3._dp*mono(42) - 3416._dp/3._dp*mono(43) + 212*mono(44) + 8945._dp/3._dp*mono(45) - 57553._dp/12._dp* &
     & mono(46) + 21443._dp/6._dp*mono(47) - 6237._dp/4._dp*mono(48) + 1261._dp/3._dp*mono(49) - 48*mono(50) + 584* &
     & mono(56) - 12088._dp/3._dp*mono(57) + 27533._dp/3._dp*mono(58) - 10492*mono(59) + 19421._dp/3._dp*mono(60) - &
     &  5800._dp/3._dp*mono(61) + 193._dp/3._dp*mono(62) + 243._dp/2._dp*mono(63) - 24*mono(64) - 1720._dp/3._dp* &
     & mono(69) + 1544*mono(70) - 4157._dp/3._dp*mono(71) - 1160._dp/3._dp*mono(72) + 1652*mono(73) - 7553._dp/6._dp* &
     & mono(74) + 863._dp/2._dp*mono(75) - 127._dp/2._dp*mono(76) - 748._dp/3._dp*mono(83) + 2770._dp/3._dp* &
     & mono(84) - 1597*mono(85) + 1470*mono(86) - 4085._dp/6._dp*mono(87) + 1175._dp/12._dp*mono(88) + 33*mono(89) - &
     &  151._dp/12._dp*mono(90) + 32*mono(97) - 108*mono(98) + 245._dp/3._dp*mono(99) + 77*mono(100) - 1801._dp/ &
     & 12._dp*mono(101) + 159._dp/2._dp*mono(102) - 175._dp/12._dp*mono(103) + 8*mono(112) - 16*mono(113) + 10* &
     & mono(114) - 2*mono(115)) + inv(5)*inv(8)*inv(9)*logeval(6)*(4*mono(3) - 108*mono(4) + 205*mono(5) - 126* &
     & mono(6) + 25*mono(7) + 12*mono(15) - 430*mono(16) + 978*mono(17) - 817*mono(18) + 631._dp/2._dp*mono(19) - 84* &
     & mono(20) + 59._dp/2._dp*mono(21) - 20*mono(28) - 898*mono(29) + 3018*mono(30) - 3838*mono(31) + 5153._dp/ &
     & 2._dp*mono(32) - 4847._dp/4._dp*mono(33) + 548*mono(34) - 699._dp/4._dp*mono(35) + 24*mono(36) - 712* &
     & mono(42) + 3096*mono(43) - 4462*mono(44) + 2471*mono(45) + 465._dp/4._dp*mono(46) - 1581._dp/2._dp*mono(47) + &
     &  2089._dp/4._dp*mono(48) - 229*mono(49) + 48*mono(50) + 328*mono(56) + 1896*mono(57) - 8575*mono(58) + 13450* &
     & mono(59) - 10805*mono(60) + 9679._dp/2._dp*mono(61) - 1167*mono(62) + 179._dp/2._dp*mono(63) + 24*mono(64) + &
     &  1928*mono(69) - 6432*mono(70) + 8693*mono(71) - 5026*mono(72) - 149._dp/2._dp*mono(73) + 3325._dp/2._dp* &
     & mono(74) - 1721._dp/2._dp*mono(75) + 339._dp/2._dp*mono(76) + 492*mono(83) - 1910*mono(84) + 3585*mono(85) - &
     &  3792*mono(86) + 4345._dp/2._dp*mono(87) - 2099._dp/4._dp*mono(88) - 29*mono(89) + 121._dp/4._dp*mono(90) - &
     &  32*mono(97) + 108*mono(98) - 21*mono(99) - 263*mono(100) + 1445._dp/4._dp*mono(101) - 363._dp/2._dp* &
     & mono(102) + 129._dp/4._dp*mono(103) - 8*mono(112) + 16*mono(113) - 10*mono(114) + 2*mono(115))) + inv(2)* &
     & (logeval(6)**2*(119._dp/6._dp*inv(5)*inv(8)*mono(1) + inv(5)*inv(8)*(-268._dp/3._dp*mono(2) + 3263._dp/24._dp* &
     & mono(3) - 2305._dp/24._dp*mono(4) + 781._dp/24._dp*mono(5) - 103._dp/24._dp*mono(6) + 95._dp/6._dp*mono(14) - &
     &  119._dp/2._dp*mono(15) + 943._dp/8._dp*mono(16) - 947._dp/4._dp*mono(17) + 505._dp/2._dp*mono(18) - 467._dp/ &
     & 4._dp*mono(19) + 451._dp/24._dp*mono(20) - 1._dp/6._dp*mono(28) + 2417._dp/12._dp*mono(29) - 14519._dp/24._dp* &
     & mono(30) + 2647._dp/6._dp*mono(31) + 1559._dp/12._dp*mono(32) - 3589._dp/12._dp*mono(33) + 2969._dp/24._dp* &
     & mono(34) - 12*mono(35) + 245._dp/2._dp*mono(42) - 863._dp/12._dp*mono(43) - 6167._dp/8._dp*mono(44) + &
     &  9065._dp/6._dp*mono(45) - 13889._dp/12._dp*mono(46) + 1367._dp/4._dp*mono(47) + 251._dp/24._dp*mono(48) - 12* &
     & mono(49) + 1289._dp/6._dp*mono(56) - 3039._dp/4._dp*mono(57) + 7939._dp/8._dp*mono(58) - 4111._dp/8._dp* &
     & mono(59) - 817._dp/8._dp*mono(60) + 1589._dp/8._dp*mono(61) - 601._dp/12._dp*mono(62) + 85._dp/3._dp* &
     & mono(69) - 1435._dp/12._dp*mono(70) + 1441._dp/6._dp*mono(71) - 3319._dp/12._dp*mono(72) + 1679._dp/12._dp* &
     & mono(73) - 71._dp/6._dp*mono(74) - 101._dp/12._dp*mono(75) - 1._dp/2._dp*mono(84) + 109._dp/12._dp*mono(85) - &
     &  105._dp/4._dp*mono(86) + 97._dp/4._dp*mono(87) - 89._dp/12._dp*mono(88) - 1._dp/2._dp*mono(89) - 1._dp/2._dp* &
     & mono(100) + mono(101) - 1._dp/2._dp*mono(102))) + logeval(5)*(logeval(6)*(-119._dp/3._dp*inv(5)*inv(8)* &
     & mono(1) + inv(5)*inv(8)*(368._dp/3._dp*mono(2) - 1487._dp/12._dp*mono(3) + 179._dp/4._dp*mono(4) - 3._dp/ &
     & 4._dp*mono(5) - 7._dp/4._dp*mono(6) - 119._dp/3._dp*mono(14) + 87*mono(15) - 455._dp/4._dp*mono(16) + &
     &  1597._dp/6._dp*mono(17) - 334*mono(18) + 355._dp/2._dp*mono(19) - 141._dp/4._dp*mono(20) - 71._dp/3._dp* &
     & mono(28) - 641._dp/6._dp*mono(29) + 3479._dp/12._dp*mono(30) + 559._dp/3._dp*mono(31) - 1603._dp/2._dp* &
     & mono(32) + 1389._dp/2._dp*mono(33) - 971._dp/4._dp*mono(34) + 24*mono(35) - 45*mono(42) - 1921._dp/6._dp* &
     & mono(43) + 5927._dp/4._dp*mono(44) - 6323._dp/3._dp*mono(45) + 2707._dp/2._dp*mono(46) - 579._dp/2._dp* &
     & mono(47) - 281._dp/4._dp*mono(48) + 24*mono(49) - 617._dp/3._dp*mono(56) + 1311._dp/2._dp*mono(57) - 2939._dp/ &
     & 4._dp*mono(58) + 2693._dp/12._dp*mono(59) + 1081._dp/4._dp*mono(60) - 953._dp/4._dp*mono(61) + 97._dp/2._dp* &
     & mono(62) - 146._dp/3._dp*mono(69) + 1003._dp/6._dp*mono(70) - 799._dp/3._dp*mono(71) + 1463._dp/6._dp* &
     & mono(72) - 179._dp/2._dp*mono(73) - 5*mono(74) + 13._dp/2._dp*mono(75) + mono(84) - 97._dp/6._dp*mono(85) + &
     &  73._dp/2._dp*mono(86) - 51._dp/2._dp*mono(87) + 9._dp/2._dp*mono(88) + mono(89) + mono(100) - 2*mono(101) + &
     &  mono(102))) + inv(5)*inv(8)*inv(9)*logeval(5)*(14*mono(4) - 37*mono(5) + 221._dp/6._dp*mono(6) - 193._dp/ &
     & 12._dp*mono(7) + 31._dp/12._dp*mono(8) + 58*mono(16) - 183*mono(17) + 565._dp/3._dp*mono(18) + 1._dp/6._dp* &
     & mono(19) - 475._dp/4._dp*mono(20) + 823._dp/12._dp*mono(21) - 11*mono(22) + 12*mono(28) + 49*mono(29) - 478* &
     & mono(30) + 15061._dp/12._dp*mono(31) - 19459._dp/12._dp*mono(32) + 7357._dp/6._dp*mono(33) - 1697._dp/3._dp* &
     & mono(34) + 140*mono(35) - 4*mono(36) - 6*mono(37) + 62*mono(42) - 649*mono(43) + 3871._dp/2._dp*mono(44) - &
     &  7871._dp/3._dp*mono(45) + 22789._dp/12._dp*mono(46) - 9125._dp/12._dp*mono(47) + 1075._dp/6._dp*mono(48) - &
     &  271._dp/6._dp*mono(49) + 157._dp/6._dp*mono(50) - 12*mono(51) - 208*mono(56) + 679*mono(57) - 1531._dp/2._dp* &
     & mono(58) + 350*mono(59) - 595._dp/6._dp*mono(60) + 325._dp/2._dp*mono(61) - 442._dp/3._dp*mono(62) + 467._dp/ &
     & 12._dp*mono(63) + 29._dp/4._dp*mono(64) - 6*mono(65) - 90*mono(69) + 425*mono(70) - 1635._dp/2._dp*mono(71) + &
     &  4979._dp/6._dp*mono(72) - 2693._dp/6._dp*mono(73) + 479._dp/3._dp*mono(74) - 1079._dp/12._dp*mono(75) + &
     &  195._dp/4._dp*mono(76) - 10*mono(77) + 72*mono(83) - 284*mono(84) + 875._dp/2._dp*mono(85) - 3605._dp/12._dp* &
     & mono(86) + 745._dp/12._dp*mono(87) + 197._dp/6._dp*mono(88) - 145._dp/6._dp*mono(89) + 23._dp/3._dp*mono(90) - &
     &  7._dp/6._dp*mono(91) - 4*mono(98) + 34*mono(99) - 161._dp/2._dp*mono(100) + 331._dp/4._dp*mono(101) - &
     &  449._dp/12._dp*mono(102) + 25._dp/6._dp*mono(103) + 11._dp/6._dp*mono(104) - 1._dp/2._dp*mono(105) - 2* &
     & mono(113) + 6*mono(114) - 13._dp/2._dp*mono(115) + 3*mono(116) - 1._dp/2._dp*mono(117)))))) - 13._dp/2._dp* &
     & inv(8)**2*mastsqrt(2)*mono(1)*sqrteval(2) + inv(8)**2*(3*mastsqrt(2)*sqrteval(2) + 21._dp/4._dp*mastsqrt(2)* &
     & mono(2)*sqrteval(2) - 15._dp/8._dp*mastsqrt(2)*mono(3)*sqrteval(2) + 1._dp/4._dp*mastsqrt(2)*mono(4)* &
     & sqrteval(2) + 35._dp/2._dp*mastsqrt(2)*mono(14)*sqrteval(2) - 197._dp/4._dp*mastsqrt(2)*mono(15)*sqrteval(2) + &
     &  55*mastsqrt(2)*mono(16)*sqrteval(2) - 239._dp/8._dp*mastsqrt(2)*mono(17)*sqrteval(2) + 31._dp/4._dp* &
     & mastsqrt(2)*mono(18)*sqrteval(2) - 3._dp/4._dp*mastsqrt(2)*mono(19)*sqrteval(2) + 11._dp/2._dp*mastsqrt(2)* &
     & mono(28)*sqrteval(2) - 65._dp/4._dp*mastsqrt(2)*mono(29)*sqrteval(2) + 51._dp/2._dp*mastsqrt(2)*mono(30)* &
     & sqrteval(2) - 23*mastsqrt(2)*mono(31)*sqrteval(2) + 81._dp/8._dp*mastsqrt(2)*mono(32)*sqrteval(2) - 3._dp/ &
     & 2._dp*mastsqrt(2)*mono(33)*sqrteval(2) - 1._dp/2._dp*mastsqrt(2)*mono(43)*sqrteval(2) + 5._dp/2._dp* &
     & mastsqrt(2)*mono(44)*sqrteval(2) - 29._dp/8._dp*mastsqrt(2)*mono(45)*sqrteval(2) + 5._dp/2._dp*mastsqrt(2)* &
     & mono(46)*sqrteval(2) - 3._dp/4._dp*mastsqrt(2)*mono(47)*sqrteval(2) - 1._dp/4._dp*mastsqrt(2)*mono(58)* &
     & sqrteval(2) + 3._dp/8._dp*mastsqrt(2)*mono(59)*sqrteval(2) - 1._dp/8._dp*mastsqrt(2)*mono(60)*sqrteval(2)) + &
     &  inv(9)**2*(mono(43)*(14*mastsqrt(3)*sqrteval(3) - 28*mastsqrt(4)*sqrteval(3)) + mono(30)*(21._dp/2._dp* &
     & mastsqrt(3)*sqrteval(3) - 21*mastsqrt(4)*sqrteval(3)) + mono(28)*(5*mastsqrt(3)*sqrteval(3) - 10*mastsqrt(4)* &
     & sqrteval(3)) + mono(31)*(2*mastsqrt(3)*sqrteval(3) - 4*mastsqrt(4)*sqrteval(3)) + mono(33)*(3._dp/2._dp* &
     & mastsqrt(3)*sqrteval(3) - 3*mastsqrt(4)*sqrteval(3)) + mono(57)*(1._dp/2._dp*mastsqrt(3)*sqrteval(3) - &
     &  mastsqrt(4)*sqrteval(3)) + mono(58)*(-(mastsqrt(3)*sqrteval(3)) + 2*mastsqrt(4)*sqrteval(3)) + mono(42)*(-4* &
     & mastsqrt(3)*sqrteval(3) + 8*mastsqrt(4)*sqrteval(3)) + mono(46)*(-5*mastsqrt(3)*sqrteval(3) + 10*mastsqrt(4)* &
     & sqrteval(3)) + mono(16)*(7._dp/4._dp*mastsqrt(3)*sqrteval(3) - 7._dp/2._dp*mastsqrt(4)*sqrteval(3)) + &
     &  mono(19)*(3._dp/4._dp*mastsqrt(3)*sqrteval(3) - 3._dp/2._dp*mastsqrt(4)*sqrteval(3)) + mono(47)*(3._dp/4._dp* &
     & mastsqrt(3)*sqrteval(3) - 3._dp/2._dp*mastsqrt(4)*sqrteval(3)) + mono(4)*(1._dp/4._dp*mastsqrt(3)* &
     & sqrteval(3) - 1._dp/2._dp*mastsqrt(4)*sqrteval(3)) + mono(18)*(1._dp/4._dp*mastsqrt(3)*sqrteval(3) - 1._dp/ &
     & 2._dp*mastsqrt(4)*sqrteval(3)) + mono(15)*(-1._dp/4._dp*mastsqrt(3)*sqrteval(3) + 1._dp/2._dp*mastsqrt(4)* &
     & sqrteval(3)) + mono(29)*(-55._dp/4._dp*mastsqrt(3)*sqrteval(3) + 55._dp/2._dp*mastsqrt(4)*sqrteval(3)) + &
     &  mono(44)*(-77._dp/4._dp*mastsqrt(3)*sqrteval(3) + 77._dp/2._dp*mastsqrt(4)*sqrteval(3)) + mono(45)*(109._dp/ &
     & 8._dp*mastsqrt(3)*sqrteval(3) - 109._dp/4._dp*mastsqrt(4)*sqrteval(3)) + mono(59)*(5._dp/8._dp*mastsqrt(3)* &
     & sqrteval(3) - 5._dp/4._dp*mastsqrt(4)*sqrteval(3)) + mono(3)*(-1._dp/8._dp*mastsqrt(3)*sqrteval(3) + 1._dp/ &
     & 4._dp*mastsqrt(4)*sqrteval(3)) + mono(60)*(-1._dp/8._dp*mastsqrt(3)*sqrteval(3) + 1._dp/4._dp*mastsqrt(4)* &
     & sqrteval(3)) + mono(17)*(-17._dp/8._dp*mastsqrt(3)*sqrteval(3) + 17._dp/4._dp*mastsqrt(4)*sqrteval(3)) + &
     &  mono(32)*(-39._dp/8._dp*mastsqrt(3)*sqrteval(3) + 39._dp/4._dp*mastsqrt(4)*sqrteval(3))))))

    cL_g_nnlo_C(3,:) = LL*(LL*inv(4)*(Ca_col*logeval(1)*(5._dp/2._dp*mono(14) - 2*mono(1)*mono(14)) + nn_h*(1._dp/6._dp*mono(14) - 1._dp/ &
     & 3._dp*mono(1)*mono(14) + 1._dp/3._dp*mono(2)*mono(14)) + Ca_col*(-(logeval(3)*mono(1)*mono(14)) + logeval(3)* &
     & (1._dp/2._dp*mono(14) + mono(2)*mono(14)) + inv(2)*mono(1)*(-7._dp/2._dp*mono(14) + 23._dp/4._dp*mono(1)* &
     & mono(14) - 31._dp/12._dp*mono(2)*mono(14)))) + inv(4)*(Ca_col*logeval(1)*(5*logeval(2)*mono(14) + 2*logeval(2)* &
     & mono(2)*mono(14) + mono(1)*(-6*logeval(2)*mono(14) - 4*logeval(3)*mono(14)) + logeval(3)*(2*mono(14) + 4* &
     & mono(2)*mono(14))) + nn_h*(2._dp/3._dp*logeval(3)*mono(1)*mono(14) + logeval(3)*(-1._dp/3._dp*mono(14) - 2._dp/ &
     & 3._dp*mono(2)*mono(14))) + Ca_col*(-5*g3eval(4)*mono(14) - 2*g3eval(4)*mono(2)*mono(14) + mono(1)*(6*g3eval(4)* &
     & mono(14) + 3*logeval(3)**2*mono(14)) + logeval(3)**2*(-3._dp/2._dp*mono(14) - 3*mono(2)*mono(14)) + &
     &  logeval(6)*(4*logeval(3)*mono(1)*mono(14) + logeval(3)*(-2*mono(14) - 4*mono(2)*mono(14))) + logeval(5)*(-2* &
     & logeval(3)*mono(1)*mono(14) + logeval(3)*(mono(14) + 2*mono(2)*mono(14)))) + inv(4)*(logeval(1)*(Ca_col* &
     & logeval(1)*(3*mono(1)*mono(14) + mono(14)*(-3._dp/2._dp + 13._dp/2._dp*mono(14) - 5*mono(15))) + Ca_col* &
     & (logeval(5)*(12*mono(1)*mono(14) + mono(14)*(-11 + 5*mono(14) - 4*mono(15))) + logeval(6)*(-8*mono(1)* &
     & mono(14) + mono(14)*(6 - 10*mono(14) + 8*mono(15))))) + nn_h*mono(1)*(-4._dp/3._dp + 2._dp/3._dp*mono(14) - &
     &  2._dp/3._dp*mono(28) + mono(1)*(4._dp/3._dp - 2._dp/3._dp*mono(14) + 2._dp/3._dp*mono(28))) + Ca_col*(-16* &
     & g3eval(5)*mono(14) + 16*g3eval(10)*mono(14) + mono(1)*(16*g3eval(5)*mono(14) - 16*g3eval(10)*mono(14)) + &
     &  logeval(5)*logeval(6)*(16*mono(14) - 16*mono(1)*mono(14)) + logeval(6)**2*(-8*mono(14) + 8*mono(1)* &
     & mono(14)) + inv(2)*(48*mono(2) - 68._dp/3._dp*mono(3) + 1._dp/2._dp*mono(14) + 85._dp/3._dp*mono(15) - &
     &  160._dp/3._dp*mono(16) + 521._dp/18._dp*mono(17) + 1._dp/2._dp*mono(28) - mono(29) + 16._dp/3._dp*mono(30) + &
     &  mono(1)*(-24 - 16*logeval(3)*mono(1) + logeval(3)*(8 + 8*mono(2) + 8*mono(14) - 11*mono(15) + 13._dp/3._dp* &
     & mono(16) + 16*mono(28) - 27*mono(29) + 37._dp/3._dp*mono(30))) - 31._dp/18._dp*mono(31))) + inv(4)*(nn_h* &
     & logeval(5)*(mono(14)*(-4._dp/3._dp + 4._dp/3._dp*mono(14)) + mono(1)*(-8._dp/3._dp*mono(1)*mono(14) + &
     &  mono(14)*(4 - 4._dp/3._dp*mono(14)))) + nn_h*(g2eval(4)*mono(14)*(4._dp/3._dp - 4._dp/3._dp*mono(14)) + &
     &  mono(1)*(8._dp/3._dp*g2eval(4)*mono(1)*mono(14) + g2eval(4)*mono(14)*(-4 + 4._dp/3._dp*mono(14)))) + nn_h* &
     & logeval(6)*(-10._dp/3._dp*mono(1)*mono(14) + 2*mono(2)*mono(14) + mono(14)*(1 - 2*mono(14) + 8._dp/3._dp* &
     & mono(15) - 4._dp/3._dp*mono(16) - 1._dp/3._dp*mono(28) + 2._dp/3._dp*mono(29) - 2._dp/3._dp*mono(30))) + Ca_col*(- &
     & 16*g3eval(6)*mono(2)*mono(14) + g3eval(16)*(8 - 8*mono(14))*mono(14) + g3eval(18)*(8 - 8*mono(14))*mono(14) + &
     &  g3eval(15)*mono(14)*(-8 + 8*mono(14)) + logeval(5)*(g2eval(4)*mono(14)*(-8 + 8*mono(14)) + mono(1)*(-16* &
     & g2eval(4)*mono(1)*mono(14) + g2eval(4)*(24 - 8*mono(14))*mono(14))) + logeval(6)*(g2eval(4)*(8 - 8*mono(14))* &
     & mono(14) + mono(1)*(16*g2eval(4)*mono(1)*mono(14) + g2eval(4)*mono(14)*(-24 + 8*mono(14)))) + zeta2*mono(14)* &
     & (2 + 12*mono(14) - 8*mono(15) - 6*mono(28) - 4*mono(29)) + g3eval(6)*mono(14)*(-18 - 12*mono(14) + 8* &
     & mono(15) - 10*mono(28) + 8*mono(29)) + mono(1)*(32*g3eval(6)*mono(14) + g3eval(15)*(24 - 8*mono(14))* &
     & mono(14) + g3eval(16)*mono(14)*(-24 + 8*mono(14)) + g3eval(18)*mono(14)*(-24 + 8*mono(14)) + mono(1)*(-12* &
     & zeta2*mono(14) - 16*g3eval(15)*mono(14) + 16*g3eval(16)*mono(14) + 16*g3eval(18)*mono(14)) + zeta2*mono(14)* &
     & (10 - 12*mono(14) + 8*mono(15) + 6*mono(28) + 4*mono(29))) + inv(2)*(g2eval(4)*(-112._dp/3._dp*mono(2)* &
     & mono(14)**2 + mono(14)**2*(-40 - 4*mono(14) + 4._dp/3._dp*mono(15) - 4._dp/3._dp*mono(28))) + mono(1)*(76* &
     & g2eval(4)*mono(1)*mono(14) + g2eval(4)*(-112._dp/3._dp*mono(2)*mono(14) + mono(14)*(-40 + 72*mono(14) + 4._dp/ &
     & 3._dp*mono(15) - 4._dp/3._dp*mono(28)))) + logeval(6)*(-26*mono(1)*mono(14) + 53*mono(2)*mono(14) - 27* &
     & mono(3)*mono(14) + mono(14)*(-40*mono(14) + 100*mono(15) - 82*mono(16) + 62._dp/3._dp*mono(17) - 4*mono(28) + &
     &  14*mono(29) - 23*mono(30) + 31._dp/3._dp*mono(31) - 4._dp/3._dp*mono(42))) + logeval(5)*(33*mono(1)* &
     & mono(14) - 129._dp/2._dp*mono(2)*mono(14) + 193._dp/6._dp*mono(3)*mono(14) + mono(14)*(40*mono(14) - 86* &
     & mono(15) + 59*mono(16) - 31._dp/3._dp*mono(17) + 4*mono(28) - 7*mono(29) + 23._dp/2._dp*mono(30) - 31._dp/ &
     & 6._dp*mono(31) + 4._dp/3._dp*mono(42))))) + logeval(1)*(nn_h*(10._dp/3._dp*mono(1)*mono(14) - 2*mono(2)* &
     & mono(14) + mono(14)*(-1 + 2*mono(14) - 8._dp/3._dp*mono(15) + 4._dp/3._dp*mono(16) + 1._dp/3._dp*mono(28) - &
     &  2._dp/3._dp*mono(29) + 2._dp/3._dp*mono(30))) + Ca_col*(16 - 16*mono(1) + 109._dp/6._dp*mono(14) - 118._dp/3._dp* &
     & mono(15) + 59._dp/3._dp*mono(16) - 151._dp/3._dp*mono(28) + 248._dp/3._dp*mono(29) - 106._dp/3._dp*mono(30) - &
     &  91._dp/6._dp*mono(42) + 94._dp/3._dp*mono(43) - 53._dp/3._dp*mono(44))))))) + Cf_col*(LL*(LL*inv(4)*(3._dp/8._dp* &
     & mono(14) + mono(1)*(-1._dp/2._dp*mono(14) - logeval(3)*mono(14)) + logeval(1)*(-3._dp/4._dp*mono(14) + 3._dp/ &
     & 2._dp*mono(1)*mono(14) - mono(2)*mono(14)) + logeval(3)*(1._dp/2._dp*mono(14) + mono(2)*mono(14))) + inv(4)* &
     & (5._dp*zeta2/2._dp*mono(14) + 3._dp/2._dp*g3eval(5)*mono(14) + 2*g3eval(6)*mono(14) - 3._dp/2._dp*g3eval(10)* &
     & mono(14) + g2eval(4)*mono(14)*(3._dp/4._dp - 1._dp/2._dp*mono(14)) + mono(2)*(-3*inv(5) + 4*zeta2*mono(14) + &
     &  2*g3eval(5)*mono(14) + 2*g3eval(6)*mono(14) - 2*g3eval(10)*mono(14)) + g3eval(12)*(mono(14) + 2*mono(2)* &
     & mono(14)) + mono(1)*(-5*zeta2*mono(14) - g2eval(4)*mono(14) - 3*g3eval(5)*mono(14) - 4*g3eval(6)*mono(14) + 3* &
     & g3eval(10)*mono(14) - 2*g3eval(12)*mono(14) + logeval(3)*(-5*mono(14) + 3*logeval(3)*mono(14))) + logeval(3)* &
     & (mono(14) + 7*mono(2)*mono(14) + logeval(3)*(-3._dp/2._dp*mono(14) - 3*mono(2)*mono(14))) + logeval(5)*(3* &
     & mono(1)*mono(14) - 3*mono(2)*mono(14) + mono(14)*(-3._dp/2._dp + 1._dp/2._dp*mono(14)) + logeval(6)*(-3._dp/ &
     & 2._dp*mono(14) + 3*mono(1)*mono(14) - 2*mono(2)*mono(14))) + logeval(6)*(3*mono(2)*mono(14) + mono(14)*(3._dp/ &
     & 4._dp - 1._dp/2._dp*mono(14)) + mono(1)*(-2*mono(14) + 2*logeval(3)*mono(14)) + logeval(3)*(-mono(14) - 2* &
     & mono(2)*mono(14)) + logeval(6)*(3._dp/4._dp*mono(14) - 3._dp/2._dp*mono(1)*mono(14) + mono(2)*mono(14))) + &
     &  logeval(1)*(-2 - 5._dp/2._dp*mono(14) + mono(1)*(2 - 4*logeval(3)*mono(14)) + logeval(1)*(-3._dp/2._dp* &
     & mono(14) + 3*mono(1)*mono(14) - 2*mono(2)*mono(14)) + logeval(6)*(3._dp/2._dp*mono(14) - 3*mono(1)*mono(14) + &
     &  2*mono(2)*mono(14)) + logeval(3)*(2*mono(14) + 4*mono(2)*mono(14)) + 8*mono(15) - 7*mono(16)) + inv(5)*(2* &
     & mono(3) - 2*mono(15) + 13._dp/4._dp*mono(16) - 5*mono(17) + 3._dp/4._dp*mono(28) + 3._dp/2._dp*mono(29) - 5* &
     & mono(30)))) + inv(4)*(-(g4eval(28)*mono(14)) - 2*g4eval(28)*mono(2)*mono(14) + mono(1)*(2*g4eval(28)* &
     & mono(14) - 11._dp/6._dp*logeval(3)**3*mono(14)) + logeval(3)**3*(11._dp/12._dp*mono(14) + 11._dp/6._dp* &
     & mono(2)*mono(14)) + logeval(5)*(2*logeval(3)**2*mono(1)*mono(14) + logeval(3)**2*(-mono(14) - 2*mono(2)* &
     & mono(14))) + logeval(6)*(-5*logeval(3)**2*mono(1)*mono(14) + logeval(3)**2*(5._dp/2._dp*mono(14) + 5*mono(2)* &
     & mono(14))) + g3eval(4)*inv(2)**2*inv(8)**2*inv(9)**2*(-256._dp/15._dp*mono(4) + 2432._dp/15._dp*mono(5) - &
     &  3328._dp/5._dp*mono(6) + 21568._dp/15._dp*mono(7) - 27536._dp/15._dp*mono(8) + 7336._dp/5._dp*mono(9) - &
     &  11176._dp/15._dp*mono(10) + 3512._dp/15._dp*mono(11) - 208._dp/5._dp*mono(12) + 16._dp/5._dp*mono(13) - &
     &  2048._dp/15._dp*mono(16) + 7168._dp/5._dp*mono(17) - 100352._dp/15._dp*mono(18) + 257344._dp/15._dp* &
     & mono(19) - 407936._dp/15._dp*mono(20) + 427552._dp/15._dp*mono(21) - 102656._dp/5._dp*mono(22) + 155716._dp/ &
     & 15._dp*mono(23) - 18544._dp/5._dp*mono(24) + 4596._dp/5._dp*mono(25) - 728._dp/5._dp*mono(26) + 56._dp/5._dp* &
     & mono(27) - 4096._dp/15._dp*mono(28) + 47104._dp/15._dp*mono(29) - 243968._dp/15._dp*mono(30) + 47104* &
     & mono(31) - 86160*mono(32) + 1.607936e6_dp/15._dp*mono(33) - 95564*mono(34) + 319168._dp/5._dp*mono(35) - &
     &  99872._dp/3._dp*mono(36) + 13892*mono(37) - 22828._dp/5._dp*mono(38) + 16564._dp/15._dp*mono(39) - 520._dp/ &
     & 3._dp*mono(40) + 40._dp/3._dp*mono(41) - 15872._dp/15._dp*mono(42) + 76928._dp/15._dp*mono(43) - 29248._dp/ &
     & 3._dp*mono(44) + 98752._dp/15._dp*mono(45) + 86432._dp/15._dp*mono(46) - 228392._dp/15._dp*mono(47) + &
     &  63708._dp/5._dp*mono(48) - 4048*mono(49) - 7672._dp/5._dp*mono(50) + 34384._dp/15._dp*mono(51) - 18316._dp/ &
     & 15._dp*mono(52) + 1912._dp/5._dp*mono(53) - 208._dp/3._dp*mono(54) + 16._dp/3._dp*mono(55) - 10496._dp/15._dp* &
     & mono(56) + 66304._dp/15._dp*mono(57) - 69696._dp/5._dp*mono(58) + 27840*mono(59) - 113264._dp/3._dp*mono(60) + &
     &  530096._dp/15._dp*mono(61) - 22596*mono(62) + 47488._dp/5._dp*mono(63) - 7192._dp/3._dp*mono(64) + 848._dp/ &
     & 3._dp*mono(65) - 4._dp/15._dp*mono(66) - 16._dp/15._dp*mono(67) - 9088._dp/15._dp*mono(71) + 50944._dp/15._dp* &
     & mono(72) - 133312._dp/15._dp*mono(73) + 212824._dp/15._dp*mono(74) - 228676._dp/15._dp*mono(75) + 171952._dp/ &
     & 15._dp*mono(76) - 90968._dp/15._dp*mono(77) + 33116._dp/15._dp*mono(78) - 7892._dp/15._dp*mono(79) + 1148._dp/ &
     & 15._dp*mono(80) - 104._dp/15._dp*mono(81) + 8._dp/15._dp*mono(82) - 896._dp/15._dp*mono(87) + 1344._dp/5._dp* &
     & mono(88) - 8384._dp/15._dp*mono(89) + 10528._dp/15._dp*mono(90) - 2952._dp/5._dp*mono(91) + 5228._dp/15._dp* &
     & mono(92) - 2176._dp/15._dp*mono(93) + 204._dp/5._dp*mono(94) - 104._dp/15._dp*mono(95) + 8._dp/15._dp* &
     & mono(96)) + logeval(1)*(3*logeval(3)**2*mono(1)*mono(14) + logeval(3)**2*(-3._dp/2._dp*mono(14) - 3*mono(2)* &
     & mono(14)) + logeval(1)*(-5._dp/2._dp*logeval(3)*mono(1)*mono(14) + logeval(3)*(5._dp/4._dp*mono(14) + 5._dp/ &
     & 2._dp*mono(2)*mono(14))) + inv(2)**2*inv(8)**2*inv(9)**2*logeval(2)*(256._dp/15._dp*mono(4) - 2432._dp/15._dp* &
     & mono(5) + 3328._dp/5._dp*mono(6) - 21568._dp/15._dp*mono(7) + 27536._dp/15._dp*mono(8) - 7336._dp/5._dp* &
     & mono(9) + 11176._dp/15._dp*mono(10) - 3512._dp/15._dp*mono(11) + 208._dp/5._dp*mono(12) - 16._dp/5._dp* &
     & mono(13) + 2048._dp/15._dp*mono(16) - 7168._dp/5._dp*mono(17) + 100352._dp/15._dp*mono(18) - 257344._dp/ &
     & 15._dp*mono(19) + 407936._dp/15._dp*mono(20) - 427552._dp/15._dp*mono(21) + 102656._dp/5._dp*mono(22) - &
     &  155716._dp/15._dp*mono(23) + 18544._dp/5._dp*mono(24) - 4596._dp/5._dp*mono(25) + 728._dp/5._dp*mono(26) - &
     &  56._dp/5._dp*mono(27) + 4096._dp/15._dp*mono(28) - 47104._dp/15._dp*mono(29) + 243968._dp/15._dp*mono(30) - &
     &  47104*mono(31) + 86160*mono(32) - 1.607936e6_dp/15._dp*mono(33) + 95564*mono(34) - 319168._dp/5._dp* &
     & mono(35) + 99872._dp/3._dp*mono(36) - 13892*mono(37) + 22828._dp/5._dp*mono(38) - 16564._dp/15._dp*mono(39) + &
     &  520._dp/3._dp*mono(40) - 40._dp/3._dp*mono(41) + 15872._dp/15._dp*mono(42) - 76928._dp/15._dp*mono(43) + &
     &  29248._dp/3._dp*mono(44) - 98752._dp/15._dp*mono(45) - 86432._dp/15._dp*mono(46) + 228392._dp/15._dp* &
     & mono(47) - 63708._dp/5._dp*mono(48) + 4048*mono(49) + 7672._dp/5._dp*mono(50) - 34384._dp/15._dp*mono(51) + &
     &  18316._dp/15._dp*mono(52) - 1912._dp/5._dp*mono(53) + 208._dp/3._dp*mono(54) - 16._dp/3._dp*mono(55) + &
     &  10496._dp/15._dp*mono(56) - 66304._dp/15._dp*mono(57) + 69696._dp/5._dp*mono(58) - 27840*mono(59) + &
     &  113264._dp/3._dp*mono(60) - 530096._dp/15._dp*mono(61) + 22596*mono(62) - 47488._dp/5._dp*mono(63) + &
     &  7192._dp/3._dp*mono(64) - 848._dp/3._dp*mono(65) + 4._dp/15._dp*mono(66) + 16._dp/15._dp*mono(67) + 9088._dp/ &
     & 15._dp*mono(71) - 50944._dp/15._dp*mono(72) + 133312._dp/15._dp*mono(73) - 212824._dp/15._dp*mono(74) + &
     &  228676._dp/15._dp*mono(75) - 171952._dp/15._dp*mono(76) + 90968._dp/15._dp*mono(77) - 33116._dp/15._dp* &
     & mono(78) + 7892._dp/15._dp*mono(79) - 1148._dp/15._dp*mono(80) + 104._dp/15._dp*mono(81) - 8._dp/15._dp* &
     & mono(82) + 896._dp/15._dp*mono(87) - 1344._dp/5._dp*mono(88) + 8384._dp/15._dp*mono(89) - 10528._dp/15._dp* &
     & mono(90) + 2952._dp/5._dp*mono(91) - 5228._dp/15._dp*mono(92) + 2176._dp/15._dp*mono(93) - 204._dp/5._dp* &
     & mono(94) + 104._dp/15._dp*mono(95) - 8._dp/15._dp*mono(96))) + inv(4)*(mono(2)*((-4*g4eval(1) - 4*g4eval(2) + &
     &  2*g4eval(3) + 6*g4eval(12) + 6*g4eval(30) - 6*g4eval(31) - 4*g4eval(32))*mono(14) - 4*zeta2*logeval(2)* &
     & mono(14) + 2*g3eval(5)*logeval(2)*mono(14)) + mono(1)*(8*zeta2*logeval(2)*mono(14) - 4*g3eval(5)*logeval(2)* &
     & mono(14) + 8*g3eval(5)*logeval(3)*mono(14) + 4*g4eval(27)*mono(1)*mono(14) + mono(14)*(8*g4eval(1) + 8* &
     & g4eval(2) - 4*g4eval(3) - 12*g4eval(12) - 6*g4eval(27) - 8*g4eval(30) + 8*g4eval(31) + 8*g4eval(32) + &
     &  g4eval(27)*mono(14))) + g3eval(5)*logeval(2)*mono(14)*(1 - 4*mono(14) + 5*mono(15) - 2*mono(16)) + zeta2* &
     & logeval(2)*mono(14)*(-2 + 8*mono(14) - 10*mono(15) + 4*mono(16)) + mono(14)*(2*g4eval(27) + (8*g4eval(1) + 8* &
     & g4eval(2) - 4*g4eval(3) - 12*g4eval(12) - g4eval(27) + 4*g4eval(32))*mono(14) + g4eval(12)*(3 + 15*mono(15) - &
     &  6*mono(16)) + g4eval(31)*(-3 + mono(15) - 2*mono(16)) + g4eval(3)*(1 + 5*mono(15) - 2*mono(16)) + g4eval(30)* &
     & (3 - mono(15) + 2*mono(16)) + g4eval(1)*(-2 - 10*mono(15) + 4*mono(16)) + g4eval(2)*(-2 - 10*mono(15) + 4* &
     & mono(16)) + g4eval(32)*(-2 - 6*mono(15) + 4*mono(16))) + logeval(6)*(mono(2)*(2*g3eval(1)*mono(14) + 4* &
     & g3eval(4)*mono(14)) + mono(1)*(-4*g3eval(1)*mono(14) - 8*g3eval(4)*mono(14) + 14*g3eval(12)*mono(14)) + &
     &  g3eval(12)*(-10*mono(2)*mono(14) + mono(14)*(-5 + mono(14) - 2*mono(16))) + mono(14)*(-4*g3eval(1)*mono(14) + &
     &  g3eval(1)*(1 + 5*mono(15) - 2*mono(16))) + g3eval(4)*mono(14)*(2 - 8*mono(14) + 10*mono(15) - 4*mono(16)) + &
     &  logeval(6)*(logeval(2)*mono(2)*mono(14) + mono(1)*(-2*logeval(2)*mono(14) + 5*logeval(3)*mono(14)) + &
     &  logeval(2)*mono(14)*(1._dp/2._dp - 2*mono(14) + 5._dp/2._dp*mono(15) - mono(16)) + logeval(3)*(-3*mono(2)* &
     & mono(14) + mono(14)*(-3._dp/2._dp + 3._dp/2._dp*mono(14) - 2*mono(15) + mono(16))))) + logeval(5)*(g3eval(12)* &
     & (4 - 2*mono(14))*mono(14) + mono(2)*(-2*g3eval(1)*mono(14) - 4*g3eval(4)*mono(14)) + mono(1)*(4*g3eval(1)* &
     & mono(14) + 8*g3eval(4)*mono(14) + 8*g3eval(12)*mono(1)*mono(14) + g3eval(12)*mono(14)*(-12 + 2*mono(14))) + &
     &  g3eval(4)*mono(14)*(-2 + 8*mono(14) - 10*mono(15) + 4*mono(16)) + mono(14)*(4*g3eval(1)*mono(14) + g3eval(1)* &
     & (-1 - 5*mono(15) + 2*mono(16))) + logeval(6)*(-2*logeval(2)*mono(2)*mono(14) + logeval(3)*(4 - 2*mono(14))* &
     & mono(14) + mono(1)*(4*logeval(2)*mono(14) + 8*logeval(3)*mono(1)*mono(14) + logeval(3)*mono(14)*(-12 + 2* &
     & mono(14))) + logeval(2)*mono(14)*(-1 + 4*mono(14) - 5*mono(15) + 2*mono(16))) + logeval(5)*(2*logeval(3)* &
     & mono(1)*mono(14) + logeval(3)*(-(mono(2)*mono(14)) + mono(14)*(-1._dp/2._dp + mono(14) - 3._dp/2._dp* &
     & mono(15) + mono(16))))) + logeval(1)*(-6*g3eval(4)*mono(2)*mono(14) + mono(1)*(8*logeval(3) + 12*g3eval(4)* &
     & mono(14)) + logeval(1)*(-6*logeval(2)*mono(1)*mono(14) + 3*logeval(2)*mono(2)*mono(14) + logeval(2)*mono(14)* &
     & (3._dp/2._dp - 6*mono(14) + 15._dp/2._dp*mono(15) - 3*mono(16))) + g3eval(4)*mono(14)*(-3 + 12*mono(14) - 15* &
     & mono(15) + 6*mono(16)) + logeval(6)*(8*logeval(2)*mono(1)*mono(14) - 4*logeval(2)*mono(2)*mono(14) + &
     &  logeval(3)*(-2*mono(2)*mono(14) + mono(14)*(-1 - 4*mono(14) + 7*mono(15) - 6*mono(16))) + logeval(2)* &
     & mono(14)*(-2 + 8*mono(14) - 10*mono(15) + 4*mono(16))) + logeval(5)*(4*logeval(2)*mono(2)*mono(14) + mono(1)* &
     & (-8*logeval(2)*mono(14) + 4*logeval(3)*mono(14)) + logeval(2)*mono(14)*(2 - 8*mono(14) + 10*mono(15) - 4* &
     & mono(16)) + logeval(3)*(-2*mono(2)*mono(14) + mono(14)*(-1 + 2*mono(14) - 3*mono(15) + 2*mono(16)))) + &
     &  logeval(3)*(-8*mono(2) + 21._dp/4._dp*mono(14) - 20*mono(15) + 47._dp/2._dp*mono(16) + 21._dp/4._dp* &
     & mono(28) - 12*mono(29) + 31._dp/2._dp*mono(30))) + logeval(3)*(mono(2)*(-4*zeta2*mono(14) - 6*g3eval(5)* &
     & mono(14) - 2*g3eval(6)*mono(14)) + zeta2*mono(14)*(-2 - 8*mono(14) + 14*mono(15) - 12*mono(16)) + g3eval(6)* &
     & mono(14)*(-1 - 4*mono(14) + 7*mono(15) - 6*mono(16)) + g3eval(5)*mono(14)*(-3 + mono(15) - 2*mono(16)) + &
     &  inv(5)*inv(9)*(-2*mono(4) + 4*mono(5) - 4*mono(16) + 61._dp/4._dp*mono(17) + 49._dp/4._dp*mono(18) - 11* &
     & mono(19) - 11*mono(29) + 511._dp/4._dp*mono(30) - 635._dp/4._dp*mono(31) + 115._dp/2._dp*mono(32) + 10* &
     & mono(33) - 5*mono(42) + 99*mono(43) - 451._dp/2._dp*mono(44) + 943._dp/4._dp*mono(45) - 431._dp/4._dp* &
     & mono(46) + 25*mono(47) - 5*mono(56) - 66*mono(57) + 683._dp/4._dp*mono(58) - 473._dp/4._dp*mono(59) + 25* &
     & mono(60))) + inv(2)*inv(7)*(-268._dp/15._dp*inv(5)*mono(2) + inv(5)*(176._dp/5._dp*mono(3) - 84._dp/5._dp* &
     & mono(4) - 283._dp/15._dp*mono(15) - 12539._dp/120._dp*mono(16) + 6511._dp/24._dp*mono(17) - 813._dp/5._dp* &
     & mono(18) + 84._dp/5._dp*mono(19) - 5._dp/4._dp*mono(28) - 17063._dp/120._dp*mono(29) + 5929._dp/60._dp* &
     & mono(30) + 893._dp/3._dp*mono(31) - 41237._dp/120._dp*mono(32) + 469._dp/5._dp*mono(33) - 15._dp/4._dp* &
     & mono(42) - 7571._dp/40._dp*mono(43) + 9911._dp/20._dp*mono(44) - 27841._dp/60._dp*mono(45) + 22843._dp/ &
     & 120._dp*mono(46) - 401._dp/15._dp*mono(47) - 5._dp/2._dp*mono(56) + 2267._dp/60._dp*mono(57) - 4193._dp/ &
     & 40._dp*mono(58) + 11617._dp/120._dp*mono(59) - 401._dp/15._dp*mono(60))) + inv(4)*((18*g4eval(22) - 9* &
     & g4eval(23))*mono(2)*mono(14) + g2eval(4)*g3eval(5)*mono(14)*(-4 + 4*mono(14)) + mono(1)*(g2eval(4)*g3eval(5)* &
     & (12 - 4*mono(14))*mono(14) + mono(1)*(-8*g2eval(4)*g3eval(5)*mono(14) + (4*g4eval(21) - 16*g4eval(38) - 16* &
     & g4eval(41))*mono(14)) + mono(14)*(-42*g4eval(22) + 21*g4eval(23) + 24*g4eval(38) + 24*g4eval(41) + (5* &
     & g4eval(21) - 8*g4eval(38) - 8*g4eval(41))*mono(14) + g4eval(21)*(-6 - 4*mono(15) - mono(28)))) + mono(14)*(-8* &
     & g4eval(38) - 8*g4eval(41) + (-5*g4eval(21) - 69*g4eval(22) + 69._dp/2._dp*g4eval(23) + 8*g4eval(38) + 8* &
     & g4eval(41))*mono(14) + g4eval(21)*(2 + 4*mono(15) + mono(28)) + g4eval(22)*(22 + 129*mono(15) - 64*mono(16) - &
     &  11*mono(28) + 11*mono(29) - 2*mono(30)) + g4eval(23)*(-11 - 129._dp/2._dp*mono(15) + 32*mono(16) + 11._dp/ &
     & 2._dp*mono(28) - 11._dp/2._dp*mono(29) + mono(30))) + logeval(6)*(g3eval(15)*(8 - 8*mono(14))*mono(14) + &
     &  mono(2)*(-4*g3eval(5)*mono(14) - 9*g3eval(9)*mono(14)) + mono(1)*(-(g3eval(5)*mono(14)) + g3eval(15)* &
     & mono(14)*(-24 + 8*mono(14)) + mono(1)*(-4*g3eval(8)*mono(14) + 16*g3eval(15)*mono(14)) + mono(14)*(21* &
     & g3eval(9) - 5*g3eval(8)*mono(14) + g3eval(8)*(6 + 4*mono(15) + mono(28)))) + g3eval(5)*mono(14)*(7._dp/2._dp - &
     &  37*mono(14) + 74*mono(15) - 40*mono(16) - 17._dp/2._dp*mono(28) + 11*mono(29) - 4*mono(30)) + mono(14)*((5* &
     & g3eval(8) + 69._dp/2._dp*g3eval(9))*mono(14) + g3eval(8)*(-2 - 4*mono(15) - mono(28)) + g3eval(9)*(-11 - &
     &  129._dp/2._dp*mono(15) + 32*mono(16) + 11._dp/2._dp*mono(28) - 11._dp/2._dp*mono(29) + mono(30))) + &
     &  logeval(6)*(g2eval(4)*mono(14)*(-4 + 4*mono(14)) + mono(1)*(-8*g2eval(4)*mono(1)*mono(14) + g2eval(4)*(12 - &
     &  4*mono(14))*mono(14)) + logeval(6)*(-5._dp/3._dp*mono(1)*mono(14) - 1._dp/2._dp*mono(2)*mono(14) + mono(14)* &
     & (19._dp/12._dp - 157._dp/12._dp*mono(14) + 311._dp/12._dp*mono(15) - 14*mono(16) - 8._dp/3._dp*mono(28) + &
     &  43._dp/12._dp*mono(29) - 3._dp/2._dp*mono(30))))) + logeval(5)*(g3eval(15)*mono(14)*(-8 + 8*mono(14)) + &
     &  mono(2)*(-10*zeta2*mono(14) + 9*g3eval(9)*mono(14)) + mono(1)*(9*zeta2*mono(14) + g3eval(15)*(24 - 8* &
     & mono(14))*mono(14) + mono(1)*(4*g3eval(8)*mono(14) - 16*g3eval(15)*mono(14)) + mono(14)*(-21*g3eval(9) + 5* &
     & g3eval(8)*mono(14) + g3eval(8)*(-6 - 4*mono(15) - mono(28)))) + mono(14)*((-5*g3eval(8) - 69._dp/2._dp* &
     & g3eval(9))*mono(14) + g3eval(8)*(2 + 4*mono(15) + mono(28)) + g3eval(9)*(11 + 129._dp/2._dp*mono(15) - 32* &
     & mono(16) - 11._dp/2._dp*mono(28) + 11._dp/2._dp*mono(29) - mono(30))) + zeta2*mono(14)*(3._dp/2._dp - 27* &
     & mono(14) + 60*mono(15) - 32*mono(16) - 9._dp/2._dp*mono(28) + 3*mono(29) + 2*mono(30)) + logeval(5)* &
     & (g2eval(4)*mono(14)*(-2 + 2*mono(14)) + mono(1)*(-4*g2eval(4)*mono(1)*mono(14) + g2eval(4)*(6 - 2*mono(14))* &
     & mono(14)) + logeval(6)*(-15._dp/2._dp*mono(1)*mono(14) + 5._dp/2._dp*mono(2)*mono(14) + mono(14)*(9._dp/ &
     & 2._dp - 71._dp/4._dp*mono(14) + 139._dp/4._dp*mono(15) - 18*mono(16) - 9._dp/4._dp*mono(28) + 9._dp/4._dp* &
     & mono(29) - 1._dp/2._dp*mono(30)))) + logeval(6)*(g2eval(4)*(8 - 8*mono(14))*mono(14) + mono(1)*(16*g2eval(4)* &
     & mono(1)*mono(14) + g2eval(4)*mono(14)*(-24 + 8*mono(14))) + logeval(6)*(13._dp/2._dp*mono(1)*mono(14) + 1._dp/ &
     & 2._dp*mono(2)*mono(14) + mono(14)*(-11._dp/2._dp + 151._dp/4._dp*mono(14) - 299._dp/4._dp*mono(15) + 40* &
     & mono(16) + 29._dp/4._dp*mono(28) - 37._dp/4._dp*mono(29) + 7._dp/2._dp*mono(30))))) + inv(9)**2*logeval(3)**2* &
     & (-3*mono(5) + 5*mono(6) - 2*mono(7) - 24*mono(17) + 60*mono(18) - 53*mono(19) + 27._dp/2._dp*mono(20) - 2* &
     & mono(21) - 36*mono(29) + 113*mono(30) - 130*mono(31) + 6*mono(32) + 65*mono(33) - 42*mono(34) + 2*mono(35) - &
     &  56*mono(42) + 276*mono(43) - 692*mono(44) + 948*mono(45) - 813*mono(46) + 387*mono(47) - 85*mono(48) + 2* &
     & mono(49) - 112*mono(56) + 528*mono(57) - 1167*mono(58) + 1346*mono(59) - 888*mono(60) + 318*mono(61) - 47* &
     & mono(62) - 56*mono(69) + 280*mono(70) - 618*mono(71) + 676*mono(72) - 385*mono(73) + 110*mono(74) - 25._dp/ &
     & 2._dp*mono(75)) + g3eval(6)*inv(9)**2*(4*mono(4) - 14*mono(5) + 6*mono(6) + 4*mono(7) + 32*mono(16) - 144* &
     & mono(17) + 695._dp/4._dp*mono(18) - 28*mono(19) - 77._dp/2._dp*mono(20) + 4*mono(21) + 64*mono(28) - 388* &
     & mono(29) + 779*mono(30) - 504*mono(31) - 46*mono(32) + 118*mono(33) - 22*mono(34) - 4*mono(35) + 68*mono(42) + &
     &  60*mono(43) - 182*mono(44) - 86*mono(45) + 481._dp/2._dp*mono(46) - 142*mono(47) + 41*mono(48) - 4*mono(49) + &
     &  664*mono(56) - 2208*mono(57) + 2943*mono(58) - 2096*mono(59) + 898*mono(60) - 232*mono(61) + 28*mono(62) + &
     &  20*mono(69) - 224*mono(70) + 544*mono(71) - 578*mono(72) + 1255._dp/4._dp*mono(73) - 86*mono(74) + 19._dp/ &
     & 2._dp*mono(75)) + inv(9)**2*(g3eval(15)*(-8*mono(5) + 8*mono(6) - 64*mono(17) + 233._dp/2._dp*mono(18) - 32* &
     & mono(19) - 20*mono(20) - 152*mono(29) + 350*mono(30) - 24*mono(31) - 383*mono(32) + 270*mono(33) - 60* &
     & mono(34) - 192*mono(42) + 1098*mono(43) - 1999*mono(44) + 1712*mono(45) - 814*mono(46) + 222*mono(47) - 28* &
     & mono(48) + 520*mono(56) - 1672*mono(57) + 2092*mono(58) - 1308*mono(59) + 430*mono(60) - 70*mono(61) + 4* &
     & mono(62) - 72*mono(69) + 182*mono(70) - 191*mono(71) + 100*mono(72) - 49._dp/2._dp*mono(73) + 2*mono(74) - 16* &
     & mono(83) + 32*mono(84) - 24*mono(85) + 8*mono(86) - mono(87)) + g3eval(16)*(8*mono(5) - 8*mono(6) + 64* &
     & mono(17) - 233._dp/2._dp*mono(18) + 32*mono(19) + 20*mono(20) + 152*mono(29) - 350*mono(30) + 24*mono(31) + &
     &  383*mono(32) - 270*mono(33) + 60*mono(34) + 192*mono(42) - 1098*mono(43) + 1999*mono(44) - 1712*mono(45) + &
     &  814*mono(46) - 222*mono(47) + 28*mono(48) - 520*mono(56) + 1672*mono(57) - 2092*mono(58) + 1308*mono(59) - &
     &  430*mono(60) + 70*mono(61) - 4*mono(62) + 72*mono(69) - 182*mono(70) + 191*mono(71) - 100*mono(72) + 49._dp/ &
     & 2._dp*mono(73) - 2*mono(74) + 16*mono(83) - 32*mono(84) + 24*mono(85) - 8*mono(86) + mono(87))) + inv(2)**2* &
     & inv(8)**2*(-96*g3eval(12)*mono(1) + g3eval(12)*(416*mono(2) - 2192._dp/3._dp*mono(3) + 1888._dp/3._dp* &
     & mono(4) - 1118._dp/5._dp*mono(5) - 622._dp/15._dp*mono(6) + 974._dp/15._dp*mono(7) - 106._dp/5._dp*mono(8) + &
     &  12._dp/5._dp*mono(9) - 20*mono(14) - 112*mono(15) + 854*mono(16) - 6662._dp/3._dp*mono(17) + 37993._dp/ &
     & 12._dp*mono(18) - 81937._dp/30._dp*mono(19) + 85663._dp/60._dp*mono(20) - 2107._dp/5._dp*mono(21) + 115._dp/ &
     & 2._dp*mono(22) - 8._dp/5._dp*mono(23) - 40*mono(28) + 32*mono(29) + 250*mono(30) - 2450._dp/3._dp*mono(31) + &
     &  3953._dp/3._dp*mono(32) - 21004._dp/15._dp*mono(33) + 5071._dp/5._dp*mono(34) - 7004._dp/15._dp*mono(35) + &
     &  350._dp/3._dp*mono(36) - 32._dp/3._dp*mono(37) - 20*mono(42) - 132*mono(43) + 784*mono(44) - 1678*mono(45) + &
     &  11851._dp/6._dp*mono(46) - 7237._dp/5._dp*mono(47) + 20789._dp/30._dp*mono(48) - 3356._dp/15._dp*mono(49) + &
     &  151._dp/3._dp*mono(50) - 20._dp/3._dp*mono(51) - 64*mono(57) + 258*mono(58) - 1654._dp/3._dp*mono(59) + 795* &
     & mono(60) - 11744._dp/15._dp*mono(61) + 7223._dp/15._dp*mono(62) - 2464._dp/15._dp*mono(63) + 24*mono(64) - 12* &
     & mono(70) + 54*mono(71) - 120*mono(72) + 643._dp/4._dp*mono(73) - 901._dp/6._dp*mono(74) + 1267._dp/12._dp* &
     & mono(75) - 787._dp/15._dp*mono(76) + 389._dp/30._dp*mono(77) - 4._dp/15._dp*mono(78) - 2*mono(88) + 4* &
     & mono(89) - 10._dp/3._dp*mono(90) + 4._dp/3._dp*mono(91) - 4._dp/15._dp*mono(92)) + logeval(6)*(-96*logeval(3)* &
     & mono(1) + logeval(3)*(416*mono(2) - 2192._dp/3._dp*mono(3) + 1888._dp/3._dp*mono(4) - 1118._dp/5._dp*mono(5) - &
     &  622._dp/15._dp*mono(6) + 974._dp/15._dp*mono(7) - 106._dp/5._dp*mono(8) + 12._dp/5._dp*mono(9) - 100* &
     & mono(14) + 464*mono(15) - 1010*mono(16) + 3490._dp/3._dp*mono(17) - 6323._dp/12._dp*mono(18) - 7957._dp/ &
     & 30._dp*mono(19) + 26563._dp/60._dp*mono(20) - 1027._dp/5._dp*mono(21) + 75._dp/2._dp*mono(22) - 8._dp/5._dp* &
     & mono(23) - 200*mono(28) + 1184*mono(29) - 3518*mono(30) + 18598._dp/3._dp*mono(31) - 20227._dp/3._dp* &
     & mono(32) + 67316._dp/15._dp*mono(33) - 8389._dp/5._dp*mono(34) + 3556._dp/15._dp*mono(35) + 110._dp/3._dp* &
     & mono(36) - 32._dp/3._dp*mono(37) - 100*mono(42) + 444*mono(43) - 1160*mono(44) + 2202*mono(45) - 18425._dp/ &
     & 6._dp*mono(46) + 14783._dp/5._dp*mono(47) - 53791._dp/30._dp*mono(48) + 8884._dp/15._dp*mono(49) - 209._dp/ &
     & 3._dp*mono(50) - 20._dp/3._dp*mono(51) - 64*mono(57) + 218*mono(58) - 910._dp/3._dp*mono(59) + 111*mono(60) + &
     &  3376._dp/15._dp*mono(61) - 5317._dp/15._dp*mono(62) + 3296._dp/15._dp*mono(63) - 56*mono(64) - 12*mono(70) + &
     &  54*mono(71) - 120*mono(72) + 623._dp/4._dp*mono(73) - 745._dp/6._dp*mono(74) + 583._dp/12._dp*mono(75) + &
     &  53._dp/15._dp*mono(76) - 211._dp/30._dp*mono(77) - 4._dp/15._dp*mono(78) - 2*mono(88) + 4*mono(89) - 10._dp/ &
     & 3._dp*mono(90) + 4._dp/3._dp*mono(91) - 4._dp/15._dp*mono(92))) + logeval(5)*(96*logeval(3)*mono(1) + &
     &  logeval(3)*(-416*mono(2) + 2192._dp/3._dp*mono(3) - 1888._dp/3._dp*mono(4) + 1118._dp/5._dp*mono(5) + &
     &  622._dp/15._dp*mono(6) - 974._dp/15._dp*mono(7) + 106._dp/5._dp*mono(8) - 12._dp/5._dp*mono(9) + 84* &
     & mono(14) - 320*mono(15) + 474*mono(16) - 322._dp/3._dp*mono(17) - 8185._dp/12._dp*mono(18) + 32887._dp/30._dp* &
     & mono(19) - 46843._dp/60._dp*mono(20) + 1402._dp/5._dp*mono(21) - 89._dp/2._dp*mono(22) + 8._dp/5._dp* &
     & mono(23) + 168*mono(28) - 896*mono(29) + 2438*mono(30) - 12070._dp/3._dp*mono(31) + 12367._dp/3._dp*mono(32) - &
     &  37736._dp/15._dp*mono(33) + 3789._dp/5._dp*mono(34) + 104._dp/15._dp*mono(35) - 194._dp/3._dp*mono(36) + &
     &  32._dp/3._dp*mono(37) + 84*mono(42) - 300*mono(43) + 608*mono(44) - 1018*mono(45) + 8741._dp/6._dp*mono(46) - &
     &  7493._dp/5._dp*mono(47) + 28471._dp/30._dp*mono(48) - 4654._dp/15._dp*mono(49) + 83._dp/3._dp*mono(50) + &
     &  20._dp/3._dp*mono(51) + 64*mono(57) - 226*mono(58) + 1102._dp/3._dp*mono(59) - 315*mono(60) + 1484._dp/ &
     & 15._dp*mono(61) + 1117._dp/15._dp*mono(62) - 1316._dp/15._dp*mono(63) + 28*mono(64) + 12*mono(70) - 54* &
     & mono(71) + 120*mono(72) - 627._dp/4._dp*mono(73) + 787._dp/6._dp*mono(74) - 799._dp/12._dp*mono(75) + 232._dp/ &
     & 15._dp*mono(76) + 1._dp/30._dp*mono(77) + 4._dp/15._dp*mono(78) + 2*mono(88) - 4*mono(89) + 10._dp/3._dp* &
     & mono(90) - 4._dp/3._dp*mono(91) + 4._dp/15._dp*mono(92)))) + logeval(1)*(mono(1)*(4*g3eval(5)*mono(14) - 28* &
     & g3eval(6)*mono(14)) + mono(2)*(2*g3eval(5)*mono(14) + 17*g3eval(6)*mono(14)) + g3eval(6)*mono(14)*(10 - 4* &
     & mono(14) + 2*mono(16) + 2*mono(28) - 4*mono(29) + mono(30)) + g3eval(5)*mono(14)*(-5 + 34*mono(14) - 68* &
     & mono(15) + 36*mono(16) + 7*mono(28) - 8*mono(29) + 2*mono(30)) + logeval(6)**2*(11*mono(1)*mono(14) - 5._dp/ &
     & 2._dp*mono(2)*mono(14) + mono(14)*(-31._dp/4._dp + 133._dp/4._dp*mono(14) - 263._dp/4._dp*mono(15) + 34* &
     & mono(16) + 5*mono(28) - 19._dp/4._dp*mono(29) + 1._dp/2._dp*mono(30))) + logeval(5)*(logeval(6)*(-19*mono(1)* &
     & mono(14) + 3*mono(2)*mono(14) + mono(14)*(14 - 139._dp/2._dp*mono(14) + 275._dp/2._dp*mono(15) - 72*mono(16) - &
     &  23._dp/2._dp*mono(28) + 25._dp/2._dp*mono(29) - 3*mono(30))) + logeval(5)*(15._dp/2._dp*mono(1)*mono(14) - &
     &  5._dp/2._dp*mono(2)*mono(14) + mono(14)*(-9._dp/2._dp + 71._dp/4._dp*mono(14) - 139._dp/4._dp*mono(15) + 18* &
     & mono(16) + 9._dp/4._dp*mono(28) - 9._dp/4._dp*mono(29) + 1._dp/2._dp*mono(30)))) + logeval(1)*(logeval(5)*(11* &
     & mono(1)*mono(14) - 5._dp/2._dp*mono(2)*mono(14) + mono(14)*(-31._dp/4._dp + 133._dp/4._dp*mono(14) - 263._dp/ &
     & 4._dp*mono(15) + 34*mono(16) + 5*mono(28) - 19._dp/4._dp*mono(29) + 1._dp/2._dp*mono(30))) + logeval(6)*(-14* &
     & mono(1)*mono(14) + 9._dp/2._dp*mono(2)*mono(14) + mono(14)*(37._dp/4._dp - 121._dp/4._dp*mono(14) + 239._dp/ &
     & 4._dp*mono(15) - 30*mono(16) - 7._dp/2._dp*mono(28) + 7._dp/4._dp*mono(29) + 3._dp/2._dp*mono(30))) + &
     &  logeval(1)*(59._dp/12._dp*mono(1)*mono(14) - 5._dp/3._dp*mono(2)*mono(14) + mono(14)*(-77._dp/24._dp + &
     &  59._dp/6._dp*mono(14) - 233._dp/12._dp*mono(15) + 29._dp/3._dp*mono(16) + 25._dp/24._dp*mono(28) - 1._dp/ &
     & 3._dp*mono(29) - 2._dp/3._dp*mono(30)))) + inv(2)*inv(5)*inv(7)**2*inv(8)*inv(9)*(472._dp/15._dp*inv(6)* &
     & mono(3) + inv(6)*(-64*mono(4) + 122._dp/5._dp*mono(5) + 406._dp/15._dp*mono(6) - 116._dp/5._dp*mono(7) + &
     &  24._dp/5._dp*mono(8) + 1888._dp/15._dp*mono(15) - 1712._dp/5._dp*mono(16) + 3709._dp/6._dp*mono(17) - &
     &  20003._dp/30._dp*mono(18) + 7597._dp/120._dp*mono(19) + 29437._dp/60._dp*mono(20) - 44807._dp/120._dp* &
     & mono(21) + 471._dp/5._dp*mono(22) - 24._dp/5._dp*mono(23) + 1888._dp/15._dp*mono(28) + 14018._dp/15._dp* &
     & mono(29) - 98867._dp/30._dp*mono(30) + 27041._dp/6._dp*mono(31) - 409139._dp/120._dp*mono(32) + 12293._dp/ &
     & 20._dp*mono(33) + 9503._dp/6._dp*mono(34) - 17929._dp/12._dp*mono(35) + 19441._dp/40._dp*mono(36) - 143._dp/ &
     & 5._dp*mono(37) - 24._dp/5._dp*mono(38) + 6582._dp/5._dp*mono(42) + 1540*mono(43) - 72334._dp/5._dp*mono(44) + &
     &  259181._dp/10._dp*mono(45) - 46315._dp/2._dp*mono(46) + 460883._dp/40._dp*mono(47) - 53779._dp/20._dp* &
     & mono(48) + 314._dp/5._dp*mono(49) - 4767._dp/20._dp*mono(50) + 12897._dp/40._dp*mono(51) - 451._dp/5._dp* &
     & mono(52) + 24._dp/5._dp*mono(53) + 83996._dp/15._dp*mono(56) - 141404._dp/15._dp*mono(57) - 193807._dp/15._dp* &
     & mono(58) + 783932._dp/15._dp*mono(59) - 1.343767e6_dp/20._dp*mono(60) + 716003._dp/15._dp*mono(61) - &
     &  2.541257e6_dp/120._dp*mono(62) + 411091._dp/60._dp*mono(63) - 53013._dp/20._dp*mono(64) + 16505._dp/12._dp* &
     & mono(65) - 52727._dp/120._dp*mono(66) + 239._dp/5._dp*mono(67) + 159178._dp/15._dp*mono(69) - 107588._dp/ &
     & 3._dp*mono(70) + 710344._dp/15._dp*mono(71) - 827363._dp/30._dp*mono(72) + 140363._dp/30._dp*mono(73) - &
     &  124439._dp/40._dp*mono(74) + 215663._dp/20._dp*mono(75) - 690883._dp/60._dp*mono(76) + 377807._dp/60._dp* &
     & mono(77) - 208957._dp/120._dp*mono(78) + 1892._dp/15._dp*mono(79) + 68._dp/3._dp*mono(80) + 111152._dp/15._dp* &
     & mono(83) - 148346._dp/5._dp*mono(84) + 1.704601e6_dp/30._dp*mono(85) - 2.351401e6_dp/30._dp*mono(86) + &
     &  1.2038521e7_dp/120._dp*mono(87) - 2.351507e6_dp/20._dp*mono(88) + 6.421421e6_dp/60._dp*mono(89) - &
     &  4.106507e6_dp/60._dp*mono(90) + 1.185581e6_dp/40._dp*mono(91) - 252541._dp/30._dp*mono(92) + 28363._dp/ &
     & 20._dp*mono(93) - 310._dp/3._dp*mono(94) + 128*mono(97) + 30112._dp/5._dp*mono(98) - 166518._dp/5._dp* &
     & mono(99) + 2.428219e6_dp/30._dp*mono(100) - 1.122047e6_dp/10._dp*mono(101) + 3.679961e6_dp/40._dp*mono(102) - &
     &  2.342059e6_dp/60._dp*mono(103) + 6178._dp/15._dp*mono(104) + 173247._dp/20._dp*mono(105) - 551167._dp/ &
     & 120._dp*mono(106) + 16471._dp/15._dp*mono(107) - 1612._dp/15._dp*mono(108) + 272*mono(111) - 36776._dp/15._dp* &
     & mono(112) + 159878._dp/15._dp*mono(113) - 50359._dp/2._dp*mono(114) + 350237._dp/10._dp*mono(115) - &
     &  1.185399e6_dp/40._dp*mono(116) + 895589._dp/60._dp*mono(117) - 118181._dp/30._dp*mono(118) + 4371._dp/20._dp* &
     & mono(119) + 5423._dp/40._dp*mono(120) - 367._dp/15._dp*mono(121) + 48*mono(125) - 144*mono(126) - 2744._dp/ &
     & 15._dp*mono(127) + 13603._dp/10._dp*mono(128) - 72097._dp/30._dp*mono(129) + 83727._dp/40._dp*mono(130) - &
     &  19797._dp/20._dp*mono(131) + 5845._dp/24._dp*mono(132) - 367._dp/15._dp*mono(133)))) + inv(4)*((-24*zeta3 + &
     &  8*g4eval(9) + 16*g4eval(13) - 8*g4eval(14) + 16*g4eval(16) + 8*g4eval(19) - 8*g4eval(20) - 8*g4eval(24) + 8* &
     & g4eval(25) - 8*g4eval(26))*mono(3)*mono(14) + mono(2)*mono(14)*(26*zeta3 - 17*g4eval(9) - 43*g4eval(13) - 40* &
     & g4eval(14) - 27*g4eval(16) - 25*g4eval(19) + 10*g4eval(20) - 17*g4eval(24) + 17*g4eval(25) + 28*g4eval(26) - &
     &  8*g4eval(39) + 4*g4eval(40) + 8*g4eval(42) - 8*g4eval(43) - 8*g4eval(46) + 8*g4eval(47) - 8*g4eval(48) - 12* &
     & g4eval(40)*mono(14)) + g2eval(4)*(8*zeta2*mono(2)*mono(14) + zeta2*mono(14)*(16 - 6*mono(14) - 22*mono(15) - &
     &  14*mono(28))) + mono(1)*((8*g4eval(39) - 16*g4eval(40) - 8*g4eval(42) + 8*g4eval(43) + 8*g4eval(46) - 8* &
     & g4eval(47) + 8*g4eval(48))*mono(2)*mono(14) + mono(1)*(38*zeta2*g2eval(4)*mono(14) + (18*g4eval(39) + 32* &
     & g4eval(40) + 14*g4eval(42) + 2*g4eval(43) + 18*g4eval(46) - 18*g4eval(47) - 22*g4eval(48))*mono(14)) + &
     &  g2eval(4)*(-8*zeta2*mono(2)*mono(14) + zeta2*mono(14)*(-54 + 6*mono(14) + 22*mono(15) + 14*mono(28))) + &
     &  mono(14)*(-11*zeta3 + 11*g4eval(9) + 29*g4eval(13) + 81*g4eval(14) - 4*g4eval(16) + 29*g4eval(19) + &
     &  g4eval(20) + 42*g4eval(24) - 42*g4eval(25) - 21*g4eval(26) - 24*g4eval(40) + (10*g3eval(13) - 6*g4eval(39) + &
     &  24*g4eval(40) + 6*g4eval(42) - 6*g4eval(43) - 6*g4eval(46) + 6*g4eval(47) - 6*g4eval(48))*mono(14) + &
     &  g4eval(47)*(30 - 34*mono(15) - 14*mono(28)) + g4eval(48)*(30 - 6*mono(15) - 6*mono(28)) + g4eval(42)*(-18 - &
     &  2*mono(15) + 2*mono(28)) + g4eval(43)*(-6 + 18*mono(15) + 6*mono(28)) + g4eval(39)*(-30 + 34*mono(15) + 14* &
     & mono(28)) + g4eval(46)*(-30 + 34*mono(15) + 14*mono(28)) + g3eval(13)*(11 + 5*mono(15) + 4*mono(16) - 13._dp/ &
     & 2._dp*mono(28) + 23._dp/2._dp*mono(29) - 3._dp/2._dp*mono(42) - 3._dp/2._dp*mono(43)))) + logeval(5)*(mono(2)* &
     & (8*g3eval(5)*mono(14) - 2*g3eval(6)*mono(14) + 8*g3eval(10)*mono(14) + 8*g3eval(16)*mono(14) - 8*g3eval(18)* &
     & mono(14)) + g3eval(18)*mono(14)*(12 + 6*mono(14) - 34*mono(15) - 14*mono(28)) + g3eval(16)*mono(14)*(-4 - 6* &
     & mono(14) + 18*mono(15) + 6*mono(28)) + g3eval(10)*mono(14)*(-4 - 34*mono(14) + 66*mono(15) - 26*mono(28) + 36* &
     & mono(29) - 4*mono(42)) + g3eval(6)*(8*mono(3)*mono(14) + mono(14)*(13._dp/2._dp + 21._dp/2._dp*mono(14) - 38* &
     & mono(15) + 26*mono(16) - 9._dp/2._dp*mono(28) - mono(29) + 4*mono(30) - 1._dp/2._dp*mono(42))) + g3eval(5)* &
     & mono(14)*(-4 + 25._dp/2._dp*mono(14) - 23*mono(15) + 27*mono(28) - 27*mono(29) + 5._dp/2._dp*mono(42) + &
     &  mono(43)) + mono(14)*(-10*g2eval(2)*mono(14) + g2eval(2)*(-11 - 5*mono(15) - 4*mono(16) + 13._dp/2._dp* &
     & mono(28) - 23._dp/2._dp*mono(29) + 3._dp/2._dp*mono(42) + 3._dp/2._dp*mono(43))) + mono(1)*(-13*g3eval(6)* &
     & mono(14) + mono(2)*(-8*g3eval(5)*mono(14) - 8*g3eval(10)*mono(14) - 8*g3eval(16)*mono(14) + 8*g3eval(18)* &
     & mono(14)) + mono(1)*(11*g3eval(5)*mono(14) - 14*g3eval(10)*mono(14) - 2*g3eval(16)*mono(14) + 18*g3eval(18)* &
     & mono(14)) + g3eval(16)*mono(14)*(6 + 6*mono(14) - 18*mono(15) - 6*mono(28)) + g3eval(18)*mono(14)*(-30 - 6* &
     & mono(14) + 34*mono(15) + 14*mono(28)) + g3eval(10)*mono(14)*(18 + 34*mono(14) - 66*mono(15) + 26*mono(28) - &
     &  36*mono(29) + 4*mono(42)) + g3eval(5)*mono(14)*(-7 - 25._dp/2._dp*mono(14) + 23*mono(15) - 27*mono(28) + 27* &
     & mono(29) - 5._dp/2._dp*mono(42) - mono(43)) + mono(14)*(10*g2eval(2)*mono(14) + g2eval(2)*(11 + 5*mono(15) + &
     &  4*mono(16) - 13._dp/2._dp*mono(28) + 23._dp/2._dp*mono(29) - 3._dp/2._dp*mono(42) - 3._dp/2._dp* &
     & mono(43))))) + mono(14)*(4*g4eval(40) + (-133._dp*zeta3/2._dp - 10*g3eval(13) + 33._dp/2._dp*g4eval(9) + &
     &  3._dp/2._dp*g4eval(13) - 3._dp/2._dp*g4eval(14) - 42*g4eval(16) + 3._dp/2._dp*g4eval(19) + 3._dp/2._dp* &
     & g4eval(20) - 15*g4eval(24) + 15*g4eval(25) + 29._dp/2._dp*g4eval(26) + 6*g4eval(39) - 12*g4eval(40) - 6* &
     & g4eval(42) + 6*g4eval(43) + 6*g4eval(46) - 6*g4eval(47) + 6*g4eval(48))*mono(14) + g4eval(39)*(12 - 34* &
     & mono(15) - 14*mono(28)) + g4eval(46)*(12 - 34*mono(15) - 14*mono(28)) + g4eval(43)*(4 - 18*mono(15) - 6* &
     & mono(28)) + g4eval(42)*(4 + 2*mono(15) - 2*mono(28)) + g4eval(48)*(-8 + 6*mono(15) + 6*mono(28)) + g4eval(47)* &
     & (-12 + 34*mono(15) + 14*mono(28)) + g3eval(13)*(-11 - 5*mono(15) - 4*mono(16) + 13._dp/2._dp*mono(28) - &
     &  23._dp/2._dp*mono(29) + 3._dp/2._dp*mono(42) + 3._dp/2._dp*mono(43)) + g4eval(16)*(25._dp/2._dp + 163._dp/ &
     & 2._dp*mono(15) - 47*mono(16) - 171._dp/2._dp*mono(28) + 151*mono(29) - 73*mono(30) - 15*mono(42) + 35._dp/ &
     & 2._dp*mono(43) - 5*mono(44)) + g4eval(26)*(1._dp/2._dp - 48*mono(15) + 32*mono(16) + 51._dp/2._dp*mono(28) - &
     &  53*mono(29) + 26*mono(30) + 7._dp/2._dp*mono(42) - 2*mono(43) - 2*mono(44)) + g4eval(24)*(-33._dp/2._dp + &
     &  131._dp/2._dp*mono(15) - 49*mono(16) + 19._dp/2._dp*mono(28) + mono(29) - 9*mono(30) + 3._dp/2._dp*mono(43) - &
     &  mono(44)) + g4eval(25)*(33._dp/2._dp - 131._dp/2._dp*mono(15) + 49*mono(16) - 19._dp/2._dp*mono(28) - &
     &  mono(29) + 9*mono(30) - 3._dp/2._dp*mono(43) + mono(44)) + g4eval(9)*(-1 - 57._dp/2._dp*mono(15) + 15* &
     & mono(16) + 14*mono(28) - 22*mono(29) + 11*mono(30) + 9._dp/2._dp*mono(42) - 13._dp/2._dp*mono(43) + 3* &
     & mono(44)) + g4eval(13)*(-1 + 33._dp/2._dp*mono(15) - 15*mono(16) - 14*mono(28) + 34*mono(29) - 17*mono(30) - &
     &  1._dp/2._dp*mono(42) - 3._dp/2._dp*mono(43) + 3*mono(44)) + g4eval(20)*(-3._dp/2._dp + 9*mono(15) - 6* &
     & mono(16) + 27._dp/2._dp*mono(28) - 21*mono(29) + 12*mono(30) + 5._dp/2._dp*mono(42) - 5*mono(43) + 4* &
     & mono(44)) + g4eval(19)*(-15._dp/2._dp + 11*mono(15) + mono(16) + 7._dp/2._dp*mono(28) + 3*mono(29) + 7* &
     & mono(30) + 5._dp/2._dp*mono(42) - 3*mono(43) + 5*mono(44)) + g4eval(14)*(-28 + 141._dp/2._dp*mono(15) - 54* &
     & mono(16) + 39*mono(28) - 42*mono(29) + 18*mono(30) + 9._dp/2._dp*mono(42) - 15._dp/2._dp*mono(43) + 8* &
     & mono(44)) + zeta3*(12 + 383._dp/2._dp*mono(15) - 116*mono(16) - 63*mono(28) + 132*mono(29) - 60*mono(30) - &
     &  17._dp/2._dp*mono(42) + 3._dp/2._dp*mono(43) + 10*mono(44))) + logeval(6)*(mono(2)*(32*zeta2*mono(14) + 8* &
     & g3eval(10)*mono(14) - 8*g3eval(16)*mono(14) + 8*g3eval(18)*mono(14)) + g3eval(16)*mono(14)*(4 + 6*mono(14) - &
     &  18*mono(15) - 6*mono(28)) + g3eval(18)*mono(14)*(-12 - 6*mono(14) + 34*mono(15) + 14*mono(28)) + mono(14)* &
     & (10*g2eval(2)*mono(14) + g2eval(2)*(11 + 5*mono(15) + 4*mono(16) - 13._dp/2._dp*mono(28) + 23._dp/2._dp* &
     & mono(29) - 3._dp/2._dp*mono(42) - 3._dp/2._dp*mono(43))) + mono(1)*(-22*zeta2*mono(14) + 17*g3eval(6)* &
     & mono(14) - 21*g3eval(10)*mono(14) + mono(1)*(2*g3eval(16)*mono(14) - 18*g3eval(18)*mono(14)) + mono(2)*(8* &
     & g3eval(16)*mono(14) - 8*g3eval(18)*mono(14)) + g3eval(18)*mono(14)*(30 + 6*mono(14) - 34*mono(15) - 14* &
     & mono(28)) + g3eval(16)*mono(14)*(-6 - 6*mono(14) + 18*mono(15) + 6*mono(28)) + mono(14)*(-10*g2eval(2)* &
     & mono(14) + g2eval(2)*(-11 - 5*mono(15) - 4*mono(16) + 13._dp/2._dp*mono(28) - 23._dp/2._dp*mono(29) + 3._dp/ &
     & 2._dp*mono(42) + 3._dp/2._dp*mono(43)))) + zeta2*(-8*mono(3)*mono(14) + mono(14)*(-4 + 33*mono(14) - 99* &
     & mono(15) + 60*mono(16) + 52*mono(28) - 104*mono(29) + 46*mono(30) + 7*mono(42) - 3*mono(43) - 6*mono(44))) + &
     &  g3eval(6)*(-8*mono(3)*mono(14) + mono(14)*(-17._dp/2._dp - 33._dp/2._dp*mono(14) + 50*mono(15) - 32* &
     & mono(16) - 3._dp/2._dp*mono(28) + 13*mono(29) - 10*mono(30) - 3._dp/2._dp*mono(42) + 4*mono(43) - 2* &
     & mono(44))) + g3eval(10)*(8*mono(3)*mono(14) + mono(14)*(11._dp/2._dp + 77._dp/2._dp*mono(14) - 109*mono(15) + &
     &  72*mono(16) + 61._dp/2._dp*mono(28) - 71*mono(29) + 42*mono(30) + 11._dp/2._dp*mono(42) - 7*mono(43) + 2* &
     & mono(44)))) + inv(2)**2*(logeval(6)*(6*g2eval(4)*mono(1) + g2eval(4)*(-14*mono(2) + 26._dp/3._dp*mono(3) + 2* &
     & mono(4) - 12._dp/5._dp*mono(5) + 39._dp/4._dp*mono(14) - 121._dp/2._dp*mono(15) + 513._dp/4._dp*mono(16) - &
     &  314._dp/3._dp*mono(17) + 49._dp/2._dp*mono(18) + 4*mono(19) - 117._dp/4._dp*mono(28) + 169._dp/2._dp* &
     & mono(29) - 303._dp/4._dp*mono(30) + 133._dp/3._dp*mono(31) - 239._dp/6._dp*mono(32) + 56._dp/3._dp*mono(33) - &
     &  61._dp/12._dp*mono(42) + 63._dp/2._dp*mono(43) - 163._dp/4._dp*mono(44) + 18*mono(45) - mono(46) + 277._dp/ &
     & 12._dp*mono(56) - 121._dp/2._dp*mono(57) + 223._dp/4._dp*mono(58) - 17*mono(59) + 43._dp/30._dp*mono(69) - &
     &  7._dp/3._dp*mono(70) + 7._dp/6._dp*mono(71)) + g2eval(5)*inv(9)**2*(-26._dp/15._dp*mono(4) + 6*mono(5) - 6* &
     & mono(6) + 2*mono(7) - 208._dp/15._dp*mono(16) + 928._dp/15._dp*mono(17) - 8213._dp/60._dp*mono(18) + 413._dp/ &
     & 2._dp*mono(19) - 739._dp/4._dp*mono(20) + 81*mono(21) - 12*mono(22) - 416._dp/15._dp*mono(28) + 2092._dp/ &
     & 15._dp*mono(29) - 8729._dp/15._dp*mono(30) + 8266._dp/5._dp*mono(31) - 159509._dp/60._dp*mono(32) + 15205._dp/ &
     & 6._dp*mono(33) - 18061._dp/12._dp*mono(34) + 560*mono(35) - 120*mono(36) + 12*mono(37) - 1772._dp/3._dp* &
     & mono(42) + 9580._dp/3._dp*mono(43) - 23833._dp/3._dp*mono(44) + 12472*mono(45) - 40772._dp/3._dp*mono(46) + &
     &  10337*mono(47) - 31825._dp/6._dp*mono(48) + 5194._dp/3._dp*mono(49) - 637._dp/2._dp*mono(50) + 24*mono(51) - &
     &  3860._dp/3._dp*mono(56) + 7552*mono(57) - 19119*mono(58) + 83704._dp/3._dp*mono(59) - 78107._dp/3._dp* &
     & mono(60) + 16087*mono(61) - 13023._dp/2._dp*mono(62) + 4900._dp/3._dp*mono(63) - 447._dp/2._dp*mono(64) + 12* &
     & mono(65) - 668._dp/3._dp*mono(69) + 4828._dp/3._dp*mono(70) - 12923._dp/3._dp*mono(71) + 18112._dp/3._dp* &
     & mono(72) - 296723._dp/60._dp*mono(73) + 14623._dp/6._dp*mono(74) - 8453._dp/12._dp*mono(75) + 325._dp/3._dp* &
     & mono(76) - 37._dp/6._dp*mono(77) - 4._dp/15._dp*mono(78) + 1004._dp/3._dp*mono(83) - 4948._dp/3._dp*mono(84) + &
     &  53894._dp/15._dp*mono(85) - 66974._dp/15._dp*mono(86) + 206929._dp/60._dp*mono(87) - 10195._dp/6._dp* &
     & mono(88) + 6335._dp/12._dp*mono(89) - 494._dp/5._dp*mono(90) + 103._dp/10._dp*mono(91) - 8._dp/15._dp* &
     & mono(92) + 448._dp/15._dp*mono(97) - 672._dp/5._dp*mono(98) + 4192._dp/15._dp*mono(99) - 5264._dp/15._dp* &
     & mono(100) + 1476._dp/5._dp*mono(101) - 2614._dp/15._dp*mono(102) + 1088._dp/15._dp*mono(103) - 102._dp/5._dp* &
     & mono(104) + 52._dp/15._dp*mono(105) - 4._dp/15._dp*mono(106))) + logeval(5)*(-6*g2eval(4)*mono(1) + g2eval(4)* &
     & (14*mono(2) - 26._dp/3._dp*mono(3) - 2*mono(4) + 12._dp/5._dp*mono(5) - 21._dp/2._dp*mono(14) + 63*mono(15) - &
     &  131*mono(16) + 317._dp/3._dp*mono(17) - 49._dp/2._dp*mono(18) - 4*mono(19) + 55._dp/2._dp*mono(28) - 78* &
     & mono(29) + 68*mono(30) - 124._dp/3._dp*mono(31) + 239._dp/6._dp*mono(32) - 56._dp/3._dp*mono(33) + 13._dp/ &
     & 3._dp*mono(42) - 27*mono(43) + 34*mono(44) - 15*mono(45) + mono(46) - 67._dp/3._dp*mono(56) + 60*mono(57) - &
     &  57*mono(58) + 18*mono(59) - 14._dp/15._dp*mono(69) + 4._dp/3._dp*mono(70) - 2._dp/3._dp*mono(71)) + &
     &  g2eval(5)*inv(9)**2*(26._dp/15._dp*mono(4) - 6*mono(5) + 6*mono(6) - 2*mono(7) + 208._dp/15._dp*mono(16) - &
     &  928._dp/15._dp*mono(17) + 8213._dp/60._dp*mono(18) - 413._dp/2._dp*mono(19) + 739._dp/4._dp*mono(20) - 81* &
     & mono(21) + 12*mono(22) + 416._dp/15._dp*mono(28) - 2092._dp/15._dp*mono(29) + 8729._dp/15._dp*mono(30) - &
     &  8266._dp/5._dp*mono(31) + 159509._dp/60._dp*mono(32) - 15205._dp/6._dp*mono(33) + 18061._dp/12._dp*mono(34) - &
     &  560*mono(35) + 120*mono(36) - 12*mono(37) + 1772._dp/3._dp*mono(42) - 9580._dp/3._dp*mono(43) + 23833._dp/ &
     & 3._dp*mono(44) - 12472*mono(45) + 40772._dp/3._dp*mono(46) - 10337*mono(47) + 31825._dp/6._dp*mono(48) - &
     &  5194._dp/3._dp*mono(49) + 637._dp/2._dp*mono(50) - 24*mono(51) + 3860._dp/3._dp*mono(56) - 7552*mono(57) + &
     &  19119*mono(58) - 83704._dp/3._dp*mono(59) + 78107._dp/3._dp*mono(60) - 16087*mono(61) + 13023._dp/2._dp* &
     & mono(62) - 4900._dp/3._dp*mono(63) + 447._dp/2._dp*mono(64) - 12*mono(65) + 668._dp/3._dp*mono(69) - 4828._dp/ &
     & 3._dp*mono(70) + 12923._dp/3._dp*mono(71) - 18112._dp/3._dp*mono(72) + 296723._dp/60._dp*mono(73) - 14623._dp/ &
     & 6._dp*mono(74) + 8453._dp/12._dp*mono(75) - 325._dp/3._dp*mono(76) + 37._dp/6._dp*mono(77) + 4._dp/15._dp* &
     & mono(78) - 1004._dp/3._dp*mono(83) + 4948._dp/3._dp*mono(84) - 53894._dp/15._dp*mono(85) + 66974._dp/15._dp* &
     & mono(86) - 206929._dp/60._dp*mono(87) + 10195._dp/6._dp*mono(88) - 6335._dp/12._dp*mono(89) + 494._dp/5._dp* &
     & mono(90) - 103._dp/10._dp*mono(91) + 8._dp/15._dp*mono(92) - 448._dp/15._dp*mono(97) + 672._dp/5._dp* &
     & mono(98) - 4192._dp/15._dp*mono(99) + 5264._dp/15._dp*mono(100) - 1476._dp/5._dp*mono(101) + 2614._dp/15._dp* &
     & mono(102) - 1088._dp/15._dp*mono(103) + 102._dp/5._dp*mono(104) - 52._dp/15._dp*mono(105) + 4._dp/15._dp* &
     & mono(106))) + inv(9)**2*(g3eval(18)*(4*mono(5) - 12*mono(6) + 44._dp/3._dp*mono(7) - 8*mono(8) + 8._dp/5._dp* &
     & mono(9) + 32*mono(17) - 515._dp/4._dp*mono(18) + 1313._dp/6._dp*mono(19) - 2233._dp/12._dp*mono(20) + &
     &  1312._dp/15._dp*mono(21) - 144._dp/5._dp*mono(22) + 36._dp/5._dp*mono(23) + 16*mono(29) - 114*mono(30) + &
     &  950._dp/3._dp*mono(31) - 4699._dp/12._dp*mono(32) + 9113._dp/30._dp*mono(33) - 5289._dp/20._dp*mono(34) + &
     &  3541._dp/15._dp*mono(35) - 1877._dp/15._dp*mono(36) + 424._dp/15._dp*mono(37) - 28*mono(42) - 108*mono(43) + &
     &  834*mono(44) - 4100._dp/3._dp*mono(45) + 451*mono(46) + 3380._dp/3._dp*mono(47) - 1648*mono(48) + 1032* &
     & mono(49) - 325*mono(50) + 124._dp/3._dp*mono(51) - 300*mono(56) + 1828*mono(57) - 13910._dp/3._dp*mono(58) + &
     &  7076*mono(59) - 45053._dp/6._dp*mono(60) + 17269._dp/3._dp*mono(61) - 6173._dp/2._dp*mono(62) + 1082* &
     & mono(63) - 659._dp/3._dp*mono(64) + 56._dp/3._dp*mono(65) + 908._dp/3._dp*mono(69) - 4060._dp/3._dp*mono(70) + &
     &  8654._dp/3._dp*mono(71) - 3728*mono(72) + 185551._dp/60._dp*mono(73) - 9647._dp/6._dp*mono(74) + 5735._dp/ &
     & 12._dp*mono(75) - 64*mono(76) + mono(77) + 964._dp/3._dp*mono(83) - 4508._dp/3._dp*mono(84) + 45412._dp/ &
     & 15._dp*mono(85) - 16814._dp/5._dp*mono(86) + 44259._dp/20._dp*mono(87) - 1725._dp/2._dp*mono(88) + 2221._dp/ &
     & 12._dp*mono(89) - 17*mono(90) + 104._dp/15._dp*mono(97) - 96._dp/5._dp*mono(98) + 356._dp/15._dp*mono(99) - &
     &  84._dp/5._dp*mono(100) + 71._dp/10._dp*mono(101) - 5._dp/3._dp*mono(102) + 1._dp/6._dp*mono(103)) + &
     &  g3eval(20)*(-26._dp/15._dp*mono(4) + 6*mono(5) - 6*mono(6) + 2*mono(7) - 208._dp/15._dp*mono(16) + 928._dp/ &
     & 15._dp*mono(17) - 8213._dp/60._dp*mono(18) + 413._dp/2._dp*mono(19) - 739._dp/4._dp*mono(20) + 81*mono(21) - &
     &  12*mono(22) - 416._dp/15._dp*mono(28) + 2092._dp/15._dp*mono(29) - 8729._dp/15._dp*mono(30) + 8266._dp/5._dp* &
     & mono(31) - 159509._dp/60._dp*mono(32) + 15205._dp/6._dp*mono(33) - 18061._dp/12._dp*mono(34) + 560*mono(35) - &
     &  120*mono(36) + 12*mono(37) - 1772._dp/3._dp*mono(42) + 9580._dp/3._dp*mono(43) - 23833._dp/3._dp*mono(44) + &
     &  12472*mono(45) - 40772._dp/3._dp*mono(46) + 10337*mono(47) - 31825._dp/6._dp*mono(48) + 5194._dp/3._dp* &
     & mono(49) - 637._dp/2._dp*mono(50) + 24*mono(51) - 3860._dp/3._dp*mono(56) + 7552*mono(57) - 19119*mono(58) + &
     &  83704._dp/3._dp*mono(59) - 78107._dp/3._dp*mono(60) + 16087*mono(61) - 13023._dp/2._dp*mono(62) + 4900._dp/ &
     & 3._dp*mono(63) - 447._dp/2._dp*mono(64) + 12*mono(65) - 668._dp/3._dp*mono(69) + 4828._dp/3._dp*mono(70) - &
     &  12923._dp/3._dp*mono(71) + 18112._dp/3._dp*mono(72) - 296723._dp/60._dp*mono(73) + 14623._dp/6._dp*mono(74) - &
     &  8453._dp/12._dp*mono(75) + 325._dp/3._dp*mono(76) - 37._dp/6._dp*mono(77) - 4._dp/15._dp*mono(78) + 1004._dp/ &
     & 3._dp*mono(83) - 4948._dp/3._dp*mono(84) + 53894._dp/15._dp*mono(85) - 66974._dp/15._dp*mono(86) + 206929._dp/ &
     & 60._dp*mono(87) - 10195._dp/6._dp*mono(88) + 6335._dp/12._dp*mono(89) - 494._dp/5._dp*mono(90) + 103._dp/ &
     & 10._dp*mono(91) - 8._dp/15._dp*mono(92) + 448._dp/15._dp*mono(97) - 672._dp/5._dp*mono(98) + 4192._dp/15._dp* &
     & mono(99) - 5264._dp/15._dp*mono(100) + 1476._dp/5._dp*mono(101) - 2614._dp/15._dp*mono(102) + 1088._dp/15._dp* &
     & mono(103) - 102._dp/5._dp*mono(104) + 52._dp/15._dp*mono(105) - 4._dp/15._dp*mono(106)) + g3eval(19)*(52._dp/ &
     & 15._dp*mono(4) - 12*mono(5) + 12*mono(6) - 4*mono(7) + 416._dp/15._dp*mono(16) - 1856._dp/15._dp*mono(17) + &
     &  8213._dp/30._dp*mono(18) - 413*mono(19) + 739._dp/2._dp*mono(20) - 162*mono(21) + 24*mono(22) + 832._dp/ &
     & 15._dp*mono(28) - 4184._dp/15._dp*mono(29) + 17458._dp/15._dp*mono(30) - 16532._dp/5._dp*mono(31) + &
     &  159509._dp/30._dp*mono(32) - 15205._dp/3._dp*mono(33) + 18061._dp/6._dp*mono(34) - 1120*mono(35) + 240* &
     & mono(36) - 24*mono(37) + 3544._dp/3._dp*mono(42) - 19160._dp/3._dp*mono(43) + 47666._dp/3._dp*mono(44) - &
     &  24944*mono(45) + 81544._dp/3._dp*mono(46) - 20674*mono(47) + 31825._dp/3._dp*mono(48) - 10388._dp/3._dp* &
     & mono(49) + 637*mono(50) - 48*mono(51) + 7720._dp/3._dp*mono(56) - 15104*mono(57) + 38238*mono(58) - &
     &  167408._dp/3._dp*mono(59) + 156214._dp/3._dp*mono(60) - 32174*mono(61) + 13023*mono(62) - 9800._dp/3._dp* &
     & mono(63) + 447*mono(64) - 24*mono(65) + 1336._dp/3._dp*mono(69) - 9656._dp/3._dp*mono(70) + 25846._dp/3._dp* &
     & mono(71) - 36224._dp/3._dp*mono(72) + 296723._dp/30._dp*mono(73) - 14623._dp/3._dp*mono(74) + 8453._dp/6._dp* &
     & mono(75) - 650._dp/3._dp*mono(76) + 37._dp/3._dp*mono(77) + 8._dp/15._dp*mono(78) - 2008._dp/3._dp*mono(83) + &
     &  9896._dp/3._dp*mono(84) - 107788._dp/15._dp*mono(85) + 133948._dp/15._dp*mono(86) - 206929._dp/30._dp* &
     & mono(87) + 10195._dp/3._dp*mono(88) - 6335._dp/6._dp*mono(89) + 988._dp/5._dp*mono(90) - 103._dp/5._dp* &
     & mono(91) + 16._dp/15._dp*mono(92) - 896._dp/15._dp*mono(97) + 1344._dp/5._dp*mono(98) - 8384._dp/15._dp* &
     & mono(99) + 10528._dp/15._dp*mono(100) - 2952._dp/5._dp*mono(101) + 5228._dp/15._dp*mono(102) - 2176._dp/ &
     & 15._dp*mono(103) + 204._dp/5._dp*mono(104) - 104._dp/15._dp*mono(105) + 8._dp/15._dp*mono(106)))) + inv(8)**2* &
     & (logeval(6)**2*(208._dp/15._dp - 64*mono(1) + 2024._dp/15._dp*mono(2) - 2456._dp/15._dp*mono(3) + 599._dp/ &
     & 5._dp*mono(4) - 778._dp/15._dp*mono(5) + 61._dp/5._dp*mono(6) - 6._dp/5._dp*mono(7) + 436._dp/3._dp*mono(14) - &
     &  880*mono(15) + 8798._dp/5._dp*mono(16) - 24926._dp/15._dp*mono(17) + 9773._dp/12._dp*mono(18) - 6053._dp/ &
     & 30._dp*mono(19) + 421._dp/20._dp*mono(20) - 2._dp/5._dp*mono(21) - 932._dp/3._dp*mono(28) + 2888._dp/3._dp* &
     & mono(29) - 1491*mono(30) + 4024._dp/3._dp*mono(31) - 7433._dp/10._dp*mono(32) + 3089._dp/10._dp*mono(33) - &
     &  6079._dp/60._dp*mono(34) + 242._dp/15._dp*mono(35) - 56._dp/3._dp*mono(42) + 125*mono(43) - 3679._dp/6._dp* &
     & mono(44) + 2914._dp/3._dp*mono(45) - 2462._dp/3._dp*mono(46) + 2671._dp/6._dp*mono(47) - 1817._dp/12._dp* &
     & mono(48) + 86._dp/3._dp*mono(49) + 824._dp/3._dp*mono(56) - 903*mono(57) + 2197._dp/2._dp*mono(58) - 1766._dp/ &
     & 3._dp*mono(59) - 55._dp/12._dp*mono(60) + 269._dp/2._dp*mono(61) - 229._dp/4._dp*mono(62) + 40._dp/3._dp* &
     & mono(63) + 232._dp/15._dp*mono(69) - 239._dp/3._dp*mono(70) + 2649._dp/10._dp*mono(71) - 5924._dp/15._dp* &
     & mono(72) + 1186._dp/5._dp*mono(73) - 214._dp/5._dp*mono(74) - 451._dp/30._dp*mono(75) - 2._dp/15._dp* &
     & mono(76) - 9*mono(84) + 787._dp/30._dp*mono(85) - 158._dp/5._dp*mono(86) + 461._dp/12._dp*mono(87) - 137._dp/ &
     & 5._dp*mono(88) + 41._dp/30._dp*mono(89) - 4._dp/15._dp*mono(90) + 43._dp/60._dp*mono(101) - 11._dp/15._dp* &
     & mono(102) + 2._dp/5._dp*mono(103) - 2._dp/15._dp*mono(104)) + logeval(5)*(logeval(6)*(-416._dp/15._dp + 128* &
     & mono(1) - 4048._dp/15._dp*mono(2) + 4912._dp/15._dp*mono(3) - 1198._dp/5._dp*mono(4) + 1556._dp/15._dp* &
     & mono(5) - 122._dp/5._dp*mono(6) + 12._dp/5._dp*mono(7) - 908._dp/3._dp*mono(14) + 1816*mono(15) - 18246._dp/ &
     & 5._dp*mono(16) + 52102._dp/15._dp*mono(17) - 20611._dp/12._dp*mono(18) + 6443._dp/15._dp*mono(19) - 451._dp/ &
     & 10._dp*mono(20) + 4._dp/5._dp*mono(21) + 1780._dp/3._dp*mono(28) - 5320._dp/3._dp*mono(29) + 2598*mono(30) - &
     &  6644._dp/3._dp*mono(31) + 23587._dp/20._dp*mono(32) - 2559._dp/5._dp*mono(33) + 5629._dp/30._dp*mono(34) - &
     &  484._dp/15._dp*mono(35) + 76._dp/3._dp*mono(42) - 130*mono(43) + 2575._dp/3._dp*mono(44) - 4328._dp/3._dp* &
     & mono(45) + 3757._dp/3._dp*mono(46) - 2179._dp/3._dp*mono(47) + 1637._dp/6._dp*mono(48) - 172._dp/3._dp* &
     & mono(49) - 1612._dp/3._dp*mono(56) + 1814*mono(57) - 2297*mono(58) + 4108._dp/3._dp*mono(59) - 604._dp/3._dp* &
     & mono(60) - 153*mono(61) + 169._dp/2._dp*mono(62) - 80._dp/3._dp*mono(63) - 344._dp/15._dp*mono(69) + 430._dp/ &
     & 3._dp*mono(70) - 2559._dp/5._dp*mono(71) + 11938._dp/15._dp*mono(72) - 10263._dp/20._dp*mono(73) + 598._dp/ &
     & 5._dp*mono(74) + 226._dp/15._dp*mono(75) + 4._dp/15._dp*mono(76) + 18*mono(84) - 727._dp/15._dp*mono(85) + &
     &  296._dp/5._dp*mono(86) - 901._dp/12._dp*mono(87) + 284._dp/5._dp*mono(88) - 86._dp/15._dp*mono(89) + 8._dp/ &
     & 15._dp*mono(90) - 14._dp/15._dp*mono(101) + 22._dp/15._dp*mono(102) - 4._dp/5._dp*mono(103) + 4._dp/15._dp* &
     & mono(104)) + inv(9)**2*logeval(5)*(62*mono(4)*mono(14) - 452*mono(5)*mono(14) + 989*mono(6)*mono(14) - 1003* &
     & mono(7)*mono(14) + 4223._dp/8._dp*mono(8)*mono(14) - 281._dp/2._dp*mono(9)*mono(14) + 15*mono(10)*mono(14) + &
     &  mono(14)*(528*mono(16) - 4240*mono(17) + 11674*mono(18) - 16516*mono(19) + 13711*mono(20) - 7035*mono(21) + &
     &  18023._dp/8._dp*mono(22) - 413*mono(23) + 45._dp/2._dp*mono(24) + 4*mono(25) + 928*mono(28) - 8848*mono(29) + &
     &  29384*mono(30) - 52280*mono(31) + 172858._dp/3._dp*mono(32) - 42235*mono(33) + 128353._dp/6._dp*mono(34) - &
     &  22385._dp/3._dp*mono(35) + 12537._dp/8._dp*mono(36) - 299._dp/6._dp*mono(37) - 68*mono(38) + 16*mono(39) - &
     &  3360*mono(42) + 16048*mono(43) - 106408._dp/3._dp*mono(44) + 140992._dp/3._dp*mono(45) - 125446._dp/3._dp* &
     & mono(46) + 81085._dp/3._dp*mono(47) - 82823._dp/6._dp*mono(48) + 18403._dp/3._dp*mono(49) - 19977._dp/8._dp* &
     & mono(50) + 848*mono(51) - 393._dp/2._dp*mono(52) + 24*mono(53) - 3872._dp/3._dp*mono(56) + 21328._dp/3._dp* &
     & mono(57) - 19656*mono(58) + 33056*mono(59) - 553238._dp/15._dp*mono(60) + 87754._dp/3._dp*mono(61) - &
     &  266174._dp/15._dp*mono(62) + 129191._dp/15._dp*mono(63) - 131277._dp/40._dp*mono(64) + 9247._dp/10._dp* &
     & mono(65) - 2693._dp/15._dp*mono(66) + 238._dp/15._dp*mono(67) + 5984._dp/3._dp*mono(69) - 33136._dp/3._dp* &
     & mono(70) + 386696._dp/15._dp*mono(71) - 501856._dp/15._dp*mono(72) + 130574._dp/5._dp*mono(73) - 12126* &
     & mono(74) + 13298._dp/5._dp*mono(75) + 2451._dp/5._dp*mono(76) - 27567._dp/40._dp*mono(77) + 4393._dp/15._dp* &
     & mono(78) - 1819._dp/30._dp*mono(79) + 52._dp/15._dp*mono(80) + 832._dp/15._dp*mono(83) - 3808._dp/5._dp* &
     & mono(84) + 56864._dp/15._dp*mono(85) - 143512._dp/15._dp*mono(86) + 41542._dp/3._dp*mono(87) - 183977._dp/ &
     & 15._dp*mono(88) + 40865._dp/6._dp*mono(89) - 35483._dp/15._dp*mono(90) + 3883._dp/8._dp*mono(91) - 293._dp/ &
     & 6._dp*mono(92) + 14._dp/5._dp*mono(93) - 4._dp/5._dp*mono(94) - 96*mono(98) + 6896._dp/15._dp*mono(99) - &
     &  15856._dp/15._dp*mono(100) + 24622._dp/15._dp*mono(101) - 1885*mono(102) + 45253._dp/30._dp*mono(103) - &
     &  11747._dp/15._dp*mono(104) + 10073._dp/40._dp*mono(105) - 742._dp/15._dp*mono(106) + 191._dp/30._dp* &
     & mono(107) - 8._dp/15._dp*mono(108) + 52._dp/15._dp*mono(114) - 56._dp/3._dp*mono(115) + 526._dp/15._dp* &
     & mono(116) - 514._dp/15._dp*mono(117) + 399._dp/20._dp*mono(118) - 107._dp/15._dp*mono(119) + 22._dp/15._dp* &
     & mono(120) - 2._dp/15._dp*mono(121)))) + inv(9)**2*(g3eval(5)*(416._dp/15._dp*mono(4) - 128*mono(5) + 4048._dp/ &
     & 15._dp*mono(6) - 4912._dp/15._dp*mono(7) + 1198._dp/5._dp*mono(8) - 1556._dp/15._dp*mono(9) + 122._dp/5._dp* &
     & mono(10) - 12._dp/5._dp*mono(11) + 3328._dp/15._dp*mono(16) - 18688._dp/15._dp*mono(17) + 51616._dp/15._dp* &
     & mono(18) - 18128._dp/3._dp*mono(19) + 103912._dp/15._dp*mono(20) - 75736._dp/15._dp*mono(21) + 11318._dp/ &
     & 5._dp*mono(22) - 2987._dp/5._dp*mono(23) + 861._dp/10._dp*mono(24) - 28._dp/5._dp*mono(25) + 6656._dp/15._dp* &
     & mono(28) - 44032._dp/15._dp*mono(29) + 53184._dp/5._dp*mono(30) - 132992._dp/5._dp*mono(31) + 133640._dp/ &
     & 3._dp*mono(32) - 729376._dp/15._dp*mono(33) + 102830._dp/3._dp*mono(34) - 229804._dp/15._dp*mono(35) + 4057* &
     & mono(36) - 434*mono(37) - 2143._dp/30._dp*mono(38) + 304._dp/15._dp*mono(39) + 10112._dp/3._dp*mono(42) - &
     &  70048._dp/3._dp*mono(43) + 1.009328e6_dp/15._dp*mono(44) - 1.630288e6_dp/15._dp*mono(45) + 543632._dp/5._dp* &
     & mono(46) - 68648*mono(47) + 124714._dp/5._dp*mono(48) - 8832._dp/5._dp*mono(49) - 35549._dp/10._dp*mono(50) + &
     &  33484._dp/15._dp*mono(51) - 9836._dp/15._dp*mono(52) + 1336._dp/15._dp*mono(53) - 5248._dp/3._dp*mono(56) + &
     &  8864*mono(57) - 67664._dp/3._dp*mono(58) + 112048._dp/3._dp*mono(59) - 680464._dp/15._dp*mono(60) + &
     &  130472._dp/3._dp*mono(61) - 515692._dp/15._dp*mono(62) + 338908._dp/15._dp*mono(63) - 117499._dp/10._dp* &
     & mono(64) + 65899._dp/15._dp*mono(65) - 5183._dp/5._dp*mono(66) + 628._dp/5._dp*mono(67) + 2944*mono(69) - &
     &  16704*mono(70) + 127552._dp/3._dp*mono(71) - 194528._dp/3._dp*mono(72) + 191312._dp/3._dp*mono(73) - 38528* &
     & mono(74) + 29524._dp/3._dp*mono(75) + 13544._dp/3._dp*mono(76) - 5511*mono(77) + 7699._dp/3._dp*mono(78) - &
     &  3989._dp/6._dp*mono(79) + 236._dp/3._dp*mono(80) + 4608*mono(83) - 24896*mono(84) + 60480*mono(85) - 88224* &
     & mono(86) + 260696._dp/3._dp*mono(87) - 184016._dp/3._dp*mono(88) + 94166._dp/3._dp*mono(89) - 32612._dp/3._dp* &
     & mono(90) + 1922*mono(91) + 416._dp/3._dp*mono(92) - 815._dp/6._dp*mono(93) + 56._dp/3._dp*mono(94) + 128* &
     & mono(97) - 992*mono(98) + 4848*mono(99) - 13232*mono(100) + 20960*mono(101) - 20584*mono(102) + 13130* &
     & mono(103) - 5584*mono(104) + 3131._dp/2._dp*mono(105) - 262*mono(106) + 19*mono(107) - 96*mono(111) + 368* &
     & mono(112) - 624*mono(113) + 880*mono(114) - 1256*mono(115) + 1304*mono(116) - 820*mono(117) + 589._dp/2._dp* &
     & mono(118) - 55*mono(119) + 4*mono(120)) + zeta2*(1088._dp/15._dp*mono(4) - 320*mono(5) + 9184._dp/15._dp* &
     & mono(6) - 9856._dp/15._dp*mono(7) + 2124._dp/5._dp*mono(8) - 2468._dp/15._dp*mono(9) + 176._dp/5._dp* &
     & mono(10) - 16._dp/5._dp*mono(11) + 8704._dp/15._dp*mono(16) - 47104._dp/15._dp*mono(17) + 125968._dp/15._dp* &
     & mono(18) - 39056._dp/3._dp*mono(19) + 186496._dp/15._dp*mono(20) - 116128._dp/15._dp*mono(21) + 16639._dp/ &
     & 5._dp*mono(22) - 5101._dp/5._dp*mono(23) + 2083._dp/10._dp*mono(24) - 104._dp/5._dp*mono(25) + 17408._dp/ &
     & 15._dp*mono(28) - 105856._dp/15._dp*mono(29) + 132192._dp/5._dp*mono(30) - 296256._dp/5._dp*mono(31) + &
     &  251792._dp/3._dp*mono(32) - 1.237768e6_dp/15._dp*mono(33) + 184082._dp/3._dp*mono(34) - 535372._dp/15._dp* &
     & mono(35) + 15552*mono(36) - 4695*mono(37) + 26801._dp/30._dp*mono(38) - 1268._dp/15._dp*mono(39) + 38528._dp/ &
     & 3._dp*mono(42) - 180832._dp/3._dp*mono(43) + 2.206064e6_dp/15._dp*mono(44) - 3.801904e6_dp/15._dp*mono(45) + &
     &  1.675336e6_dp/5._dp*mono(46) - 335936*mono(47) + 1.240942e6_dp/5._dp*mono(48) - 663416._dp/5._dp*mono(49) + &
     &  506753._dp/10._dp*mono(50) - 201728._dp/15._dp*mono(51) + 34057._dp/15._dp*mono(52) - 2912._dp/15._dp* &
     & mono(53) + 124928._dp/3._dp*mono(56) - 230688*mono(57) + 1.795024e6_dp/3._dp*mono(58) - 2.867504e6_dp/3._dp* &
     & mono(59) + 1.5758288e7_dp/15._dp*mono(60) - 2.527576e6_dp/3._dp*mono(61) + 7.633724e6_dp/15._dp*mono(62) - &
     &  3.506996e6_dp/15._dp*mono(63) + 805063._dp/10._dp*mono(64) - 296618._dp/15._dp*mono(65) + 15461._dp/5._dp* &
     & mono(66) - 1176._dp/5._dp*mono(67) + 15360*mono(69) - 90432*mono(70) + 779008._dp/3._dp*mono(71) - &
     &  1.399328e6_dp/3._dp*mono(72) + 1.731152e6_dp/3._dp*mono(73) - 516656*mono(74) + 1.029316e6_dp/3._dp* &
     & mono(75) - 507280._dp/3._dp*mono(76) + 60268*mono(77) - 44123._dp/3._dp*mono(78) + 13273._dp/6._dp*mono(79) - &
     &  424._dp/3._dp*mono(80) - 7552*mono(83) + 37440*mono(84) - 71072*mono(85) + 54240*mono(86) + 56288._dp/3._dp* &
     & mono(87) - 242264._dp/3._dp*mono(88) + 254474._dp/3._dp*mono(89) - 156260._dp/3._dp*mono(90) + 21011* &
     & mono(91) - 16321._dp/3._dp*mono(92) + 4657._dp/6._dp*mono(93) - 100._dp/3._dp*mono(94) - 256*mono(97) + 1632* &
     & mono(98) - 7312*mono(99) + 18224*mono(100) - 23432*mono(101) + 13984*mono(102) - 162*mono(103) - 5080* &
     & mono(104) + 6565._dp/2._dp*mono(105) - 958*mono(106) + 116*mono(107) + 96*mono(111) - 304*mono(112) + 368* &
     & mono(113) - 576*mono(114) + 1096*mono(115) - 1016*mono(116) + 332*mono(117) + 119._dp/2._dp*mono(118) - 60* &
     & mono(119) + 10*mono(120)) + g3eval(10)*(32*mono(5) - 32*mono(6) - 80*mono(7) + 160*mono(8) - 110*mono(9) + 34* &
     & mono(10) - 4*mono(11) + 256*mono(17) + 64*mono(18) - 1840*mono(19) + 3208*mono(20) - 2648*mono(21) + 1320* &
     & mono(22) - 467*mono(23) + 241._dp/2._dp*mono(24) - 16*mono(25) + 1088*mono(29) + 624*mono(30) - 11744* &
     & mono(31) + 25088*mono(32) - 27764*mono(33) + 20721*mono(34) - 12178*mono(35) + 5704*mono(36) - 1927*mono(37) + &
     &  837._dp/2._dp*mono(38) - 48*mono(39) + 9216*mono(42) - 40544*mono(43) + 87616*mono(44) - 132240*mono(45) + &
     &  480536._dp/3._dp*mono(46) - 155824*mono(47) + 344809._dp/3._dp*mono(48) - 185002._dp/3._dp*mono(49) + &
     &  47289._dp/2._dp*mono(50) - 19226._dp/3._dp*mono(51) + 1152*mono(52) - 112*mono(53) + 25856*mono(56) - 143392* &
     & mono(57) + 1.09888e6_dp/3._dp*mono(58) - 1.701616e6_dp/3._dp*mono(59) + 1.782136e6_dp/3._dp*mono(60) - &
     &  1.345432e6_dp/3._dp*mono(61) + 764764._dp/3._dp*mono(62) - 336244._dp/3._dp*mono(63) + 76197._dp/2._dp* &
     & mono(64) - 9626*mono(65) + 1628*mono(66) - 148*mono(67) - 256._dp/3._dp*mono(69) + 1472._dp/3._dp*mono(70) + &
     &  7120*mono(71) - 36480*mono(72) + 1.172672e6_dp/15._dp*mono(73) - 298816._dp/3._dp*mono(74) + 1.261346e6_dp/ &
     & 15._dp*mono(75) - 737564._dp/15._dp*mono(76) + 100581._dp/5._dp*mono(77) - 28439._dp/5._dp*mono(78) + &
     &  31279._dp/30._dp*mono(79) - 1432._dp/15._dp*mono(80) - 30080._dp/3._dp*mono(83) + 165568._dp/3._dp*mono(84) - &
     &  2.021024e6_dp/15._dp*mono(85) + 2.897824e6_dp/15._dp*mono(86) - 909536._dp/5._dp*mono(87) + 118764*mono(88) - &
     &  272787._dp/5._dp*mono(89) + 82846._dp/5._dp*mono(90) - 12079._dp/5._dp*mono(91) - 4117._dp/15._dp*mono(92) + &
     &  5251._dp/30._dp*mono(93) - 328._dp/15._dp*mono(94) - 9088._dp/15._dp*mono(97) + 21792._dp/5._dp*mono(98) - &
     &  261296._dp/15._dp*mono(99) + 627568._dp/15._dp*mono(100) - 187288._dp/3._dp*mono(101) + 899648._dp/15._dp* &
     & mono(102) - 114667._dp/3._dp*mono(103) + 247382._dp/15._dp*mono(104) - 9651._dp/2._dp*mono(105) + 2728._dp/ &
     & 3._dp*mono(106) - 461._dp/5._dp*mono(107) + 16._dp/5._dp*mono(108) + 288*mono(111) - 22064._dp/15._dp* &
     & mono(112) + 52144._dp/15._dp*mono(113) - 84088._dp/15._dp*mono(114) + 6864*mono(115) - 91106._dp/15._dp* &
     & mono(116) + 54248._dp/15._dp*mono(117) - 13723._dp/10._dp*mono(118) + 4678._dp/15._dp*mono(119) - 577._dp/ &
     & 15._dp*mono(120) + 32._dp/15._dp*mono(121) - 448._dp/15._dp*mono(127) + 320._dp/3._dp*mono(128) - 2464._dp/ &
     & 15._dp*mono(129) + 2176._dp/15._dp*mono(130) - 404._dp/5._dp*mono(131) + 428._dp/15._dp*mono(132) - 88._dp/ &
     & 15._dp*mono(133) + 8._dp/15._dp*mono(134)))) + logeval(1)*(16*zeta2*mono(1)*mono(14) - 28*zeta2*mono(2)* &
     & mono(14) + zeta2*(8*mono(3)*mono(14) + mono(14)*(7 - 24*mono(14) + 81*mono(15) - 48*mono(16) - 43*mono(28) + &
     &  86*mono(29) - 34*mono(30) - 4*mono(42) - 3*mono(43) + 10*mono(44))) + inv(8)**2*logeval(1)*(-1024._dp/ &
     & 15._dp + 256*mono(1) - 6272._dp/15._dp*mono(2) + 5888._dp/15._dp*mono(3) - 1152._dp/5._dp*mono(4) + 1264._dp/ &
     & 15._dp*mono(5) - 88._dp/5._dp*mono(6) + 8._dp/5._dp*mono(7) - 1933._dp/3._dp*mono(14) + 2114*mono(15) - &
     &  29353._dp/10._dp*mono(16) + 68581._dp/30._dp*mono(17) - 53453._dp/48._dp*mono(18) + 21343._dp/60._dp* &
     & mono(19) - 1443._dp/20._dp*mono(20) + 36._dp/5._dp*mono(21) - 5293._dp/3._dp*mono(28) + 19486._dp/3._dp* &
     & mono(29) - 20853._dp/2._dp*mono(30) + 27941._dp/3._dp*mono(31) - 393463._dp/80._dp*mono(32) + 30701._dp/ &
     & 20._dp*mono(33) - 16163._dp/60._dp*mono(34) + 334._dp/15._dp*mono(35) - 827*mono(42) + 3200*mono(43) - &
     &  36409._dp/6._dp*mono(44) + 6790*mono(45) - 110147._dp/24._dp*mono(46) + 1805*mono(47) - 4369._dp/12._dp* &
     & mono(48) + 88._dp/3._dp*mono(49) + 207*mono(56) - 646*mono(57) + 619._dp/2._dp*mono(58) + 823*mono(59) - &
     &  31991._dp/24._dp*mono(60) + 2420._dp/3._dp*mono(61) - 817._dp/4._dp*mono(62) + 38._dp/3._dp*mono(63) + 10* &
     & mono(69) - 30*mono(70) + 106*mono(71) - 359._dp/2._dp*mono(72) + 721._dp/16._dp*mono(73) + 371._dp/4._dp* &
     & mono(74) - 113._dp/2._dp*mono(75) - 5*mono(85) + 10*mono(86) + 37._dp/16._dp*mono(87) - 33._dp/4._dp* &
     & mono(88) - 3._dp/2._dp*mono(89)) + inv(8)**2*(inv(9)**2*logeval(5)*(-32*mono(4) + 96*mono(5) - 112*mono(6) + &
     &  64*mono(7) - 18*mono(8) + 2*mono(9) - 256*mono(16) + 1024*mono(17) - 2120*mono(18) + 2272*mono(19) - 828* &
     & mono(20) - 516*mono(21) + 1215._dp/2._dp*mono(22) - 215*mono(23) + 27*mono(24) - 512*mono(28) + 2752* &
     & mono(29) - 9712*mono(30) + 17696*mono(31) - 16008*mono(32) + 6388*mono(33) - 705*mono(34) + 678*mono(35) - &
     &  2011._dp/2._dp*mono(36) + 521*mono(37) - 144*mono(38) + 20*mono(39) - 6016*mono(42) + 22560*mono(43) - 45792* &
     & mono(44) + 77744*mono(45) - 347888._dp/3._dp*mono(46) + 131116*mono(47) - 310015._dp/3._dp*mono(48) + &
     &  167998._dp/3._dp*mono(49) - 21028*mono(50) + 16334._dp/3._dp*mono(51) - 1803._dp/2._dp*mono(52) + 80* &
     & mono(53) - 30848*mono(56) + 169440*mono(57) - 1.30096e6_dp/3._dp*mono(58) + 2.035504e6_dp/3._dp*mono(59) - &
     &  2.173072e6_dp/3._dp*mono(60) + 1.67938e6_dp/3._dp*mono(61) - 971014._dp/3._dp*mono(62) + 425008._dp/3._dp* &
     & mono(63) - 46371*mono(64) + 10842*mono(65) - 3245._dp/2._dp*mono(66) + 120*mono(67) - 36224._dp/3._dp* &
     & mono(69) + 210688._dp/3._dp*mono(70) - 197872*mono(71) + 346240*mono(72) - 6.223112e6_dp/15._dp*mono(73) + &
     &  1.075768e6_dp/3._dp*mono(74) - 3.446426e6_dp/15._dp*mono(75) + 1.640384e6_dp/15._dp*mono(76) - 376477._dp/ &
     & 10._dp*mono(77) + 44349._dp/5._dp*mono(78) - 19412._dp/15._dp*mono(79) + 1192._dp/15._dp*mono(80) + 25856._dp/ &
     & 3._dp*mono(83) - 140032._dp/3._dp*mono(84) + 1.564544e6_dp/15._dp*mono(85) - 1.830304e6_dp/15._dp*mono(86) + &
     &  355976._dp/5._dp*mono(87) - 2980*mono(88) - 139433._dp/5._dp*mono(89) + 117454._dp/5._dp*mono(90) - &
     &  106587._dp/10._dp*mono(91) + 43987._dp/15._dp*mono(92) - 6443._dp/15._dp*mono(93) + 268._dp/15._dp*mono(94) + &
     &  9088._dp/15._dp*mono(97) - 21792._dp/5._dp*mono(98) + 250736._dp/15._dp*mono(99) - 574288._dp/15._dp* &
     & mono(100) + 159664._dp/3._dp*mono(101) - 682028._dp/15._dp*mono(102) + 70741._dp/3._dp*mono(103) - 104762._dp/ &
     & 15._dp*mono(104) + 933*mono(105) + 56._dp/3._dp*mono(106) - 63._dp/10._dp*mono(107) - 16._dp/5._dp*mono(108) - &
     &  288*mono(111) + 22064._dp/15._dp*mono(112) - 52144._dp/15._dp*mono(113) + 82768._dp/15._dp*mono(114) - 6508* &
     & mono(115) + 80936._dp/15._dp*mono(116) - 43988._dp/15._dp*mono(117) + 4994._dp/5._dp*mono(118) - 3118._dp/ &
     & 15._dp*mono(119) + 809._dp/30._dp*mono(120) - 32._dp/15._dp*mono(121) + 448._dp/15._dp*mono(127) - 320._dp/ &
     & 3._dp*mono(128) + 2464._dp/15._dp*mono(129) - 2176._dp/15._dp*mono(130) + 404._dp/5._dp*mono(131) - 428._dp/ &
     & 15._dp*mono(132) + 88._dp/15._dp*mono(133) - 8._dp/15._dp*mono(134)) + inv(9)**2*logeval(6)*(64*mono(4) - 192* &
     & mono(5) + 224*mono(6) - 128*mono(7) + 36*mono(8) - 4*mono(9) + 512*mono(16) - 2048*mono(17) + 3984*mono(18) - &
     &  4368*mono(19) + 2488*mono(20) - 432*mono(21) - 247*mono(22) + 137*mono(23) - 20*mono(24) + 1024*mono(28) - &
     &  5312*mono(29) + 16432*mono(30) - 29920*mono(31) + 32528*mono(32) - 22948*mono(33) + 12821*mono(34) - 6994* &
     & mono(35) + 3249*mono(36) - 1011*mono(37) + 193*mono(38) - 20*mono(39) + 8192*mono(42) - 34848*mono(43) + &
     &  79136*mono(44) - 135280*mono(45) + 558680._dp/3._dp*mono(46) - 194236*mono(47) + 435475._dp/3._dp*mono(48) - &
     &  228106._dp/3._dp*mono(49) + 55405._dp/2._dp*mono(50) - 20576._dp/3._dp*mono(51) + 2097._dp/2._dp*mono(52) - &
     &  80*mono(53) + 34304*mono(56) - 190944*mono(57) + 1.488736e6_dp/3._dp*mono(58) - 2.369968e6_dp/3._dp* &
     & mono(59) + 2.578168e6_dp/3._dp*mono(60) - 2.030212e6_dp/3._dp*mono(61) + 1.193122e6_dp/3._dp*mono(62) - &
     &  527428._dp/3._dp*mono(63) + 114897._dp/2._dp*mono(64) - 13152*mono(65) + 3735._dp/2._dp*mono(66) - 120* &
     & mono(67) + 43520._dp/3._dp*mono(69) - 259840._dp/3._dp*mono(70) + 248944*mono(71) - 442368*mono(72) + &
     &  8.045072e6_dp/15._dp*mono(73) - 1.401256e6_dp/3._dp*mono(74) + 4.499846e6_dp/15._dp*mono(75) - 2.134244e6_dp/ &
     & 15._dp*mono(76) + 242366._dp/5._dp*mono(77) - 55759._dp/5._dp*mono(78) + 23087._dp/15._dp*mono(79) - 1192._dp/ &
     & 15._dp*mono(80) - 23936._dp/3._dp*mono(83) + 126208._dp/3._dp*mono(84) - 1.329344e6_dp/15._dp*mono(85) + &
     &  1.335904e6_dp/15._dp*mono(86) - 119536._dp/5._dp*mono(87) - 44972*mono(88) + 312693._dp/5._dp*mono(89) - &
     &  205794._dp/5._dp*mono(90) + 84146._dp/5._dp*mono(91) - 64357._dp/15._dp*mono(92) + 8648._dp/15._dp*mono(93) - &
     &  268._dp/15._dp*mono(94) - 9088._dp/15._dp*mono(97) + 21792._dp/5._dp*mono(98) - 245936._dp/15._dp*mono(99) + &
     &  544528._dp/15._dp*mono(100) - 143704._dp/3._dp*mono(101) + 561308._dp/15._dp*mono(102) - 47833._dp/3._dp* &
     & mono(103) + 34022._dp/15._dp*mono(104) + 1901._dp/2._dp*mono(105) - 1406._dp/3._dp*mono(106) + 553._dp/10._dp* &
     & mono(107) + 16._dp/5._dp*mono(108) + 288*mono(111) - 22064._dp/15._dp*mono(112) + 52144._dp/15._dp*mono(113) - &
     &  82168._dp/15._dp*mono(114) + 6300*mono(115) - 74516._dp/15._dp*mono(116) + 37448._dp/15._dp*mono(117) - &
     &  7643._dp/10._dp*mono(118) + 2158._dp/15._dp*mono(119) - 599._dp/30._dp*mono(120) + 32._dp/15._dp*mono(121) - &
     &  448._dp/15._dp*mono(127) + 320._dp/3._dp*mono(128) - 2464._dp/15._dp*mono(129) + 2176._dp/15._dp*mono(130) - &
     &  404._dp/5._dp*mono(131) + 428._dp/15._dp*mono(132) - 88._dp/15._dp*mono(133) + 8._dp/15._dp*mono(134))))) + &
     &  inv(2)*inv(7)**2*inv(8)*(g2eval(4)*inv(5)*inv(9)*(-48*mono(4) + 144*mono(5) - 156*mono(6) + 72*mono(7) - 12* &
     & mono(8) - 176*mono(16) + 628*mono(17) - 19456._dp/15._dp*mono(18) + 5939._dp/3._dp*mono(19) - 28684._dp/ &
     & 15._dp*mono(20) + 5104._dp/5._dp*mono(21) - 1333._dp/5._dp*mono(22) + 24*mono(23) - 352*mono(29) - 919._dp/ &
     & 15._dp*mono(30) + 16594._dp/5._dp*mono(31) - 468007._dp/60._dp*mono(32) + 121147._dp/12._dp*mono(33) - &
     &  528319._dp/60._dp*mono(34) + 303629._dp/60._dp*mono(35) - 17081._dp/10._dp*mono(36) + 1341._dp/5._dp* &
     & mono(37) - 12*mono(38) - 180*mono(42) - 33008._dp/15._dp*mono(43) + 39831._dp/5._dp*mono(44) - 34507._dp/ &
     & 5._dp*mono(45) - 106757._dp/20._dp*mono(46) + 193873._dp/12._dp*mono(47) - 163071._dp/10._dp*mono(48) + &
     &  59779._dp/6._dp*mono(49) - 236711._dp/60._dp*mono(50) + 17503._dp/20._dp*mono(51) - 368._dp/5._dp*mono(52) - &
     &  22564._dp/15._dp*mono(56) + 1016._dp/15._dp*mono(57) + 265163._dp/15._dp*mono(58) - 653567._dp/15._dp* &
     & mono(59) + 566461._dp/12._dp*mono(60) - 1.510931e6_dp/60._dp*mono(61) + 243017._dp/60._dp*mono(62) + &
     &  56263._dp/20._dp*mono(63) - 62639._dp/30._dp*mono(64) + 19297._dp/30._dp*mono(65) - 408._dp/5._dp*mono(66) - &
     &  16648._dp/5._dp*mono(69) + 211552._dp/15._dp*mono(70) - 271738._dp/15._dp*mono(71) - 89651._dp/15._dp* &
     & mono(72) + 644896._dp/15._dp*mono(73) - 813851._dp/15._dp*mono(74) + 531238._dp/15._dp*mono(75) - 201257._dp/ &
     & 15._dp*mono(76) + 44051._dp/15._dp*mono(77) - 4876._dp/15._dp*mono(78) + 28._dp/3._dp*mono(79) - 16124._dp/ &
     & 15._dp*mono(83) + 11072*mono(84) - 575069._dp/15._dp*mono(85) + 341391._dp/5._dp*mono(86) - 4.219643e6_dp/ &
     & 60._dp*mono(87) + 2.541827e6_dp/60._dp*mono(88) - 268067._dp/20._dp*mono(89) + 52319._dp/60._dp*mono(90) + &
     &  4176._dp/5._dp*mono(91) - 8303._dp/30._dp*mono(92) + 436._dp/15._dp*mono(93) + 30404._dp/15._dp*mono(97) - &
     &  9784*mono(98) + 305821._dp/15._dp*mono(99) - 333448._dp/15._dp*mono(100) + 229469._dp/20._dp*mono(101) + &
     &  4735._dp/12._dp*mono(102) - 121027._dp/30._dp*mono(103) + 23049._dp/10._dp*mono(104) - 35081._dp/60._dp* &
     & mono(105) + 1201._dp/20._dp*mono(106) - 4._dp/15._dp*mono(107) + 256._dp/15._dp*mono(110) - 256._dp/15._dp* &
     & mono(111) + 7609._dp/15._dp*mono(112) - 29696._dp/15._dp*mono(113) + 38093._dp/12._dp*mono(114) - 10649._dp/ &
     & 4._dp*mono(115) + 74351._dp/60._dp*mono(116) - 18449._dp/60._dp*mono(117) + 167._dp/5._dp*mono(118) - 8._dp/ &
     & 15._dp*mono(119) + 16*mono(124) - 776._dp/15._dp*mono(125) + 76*mono(126) - 974._dp/15._dp*mono(127) + &
     &  176._dp/5._dp*mono(128) - 62._dp/5._dp*mono(129) + 8._dp/3._dp*mono(130) - 4._dp/15._dp*mono(131)) + inv(5)* &
     & inv(6)*inv(9)*logeval(6)*(-24*mono(4) + 64*mono(5) - 62*mono(6) + 26*mono(7) - 4*mono(8) - 96*mono(16) + 288* &
     & mono(17) - 9526._dp/15._dp*mono(18) + 3176._dp/3._dp*mono(19) - 29543._dp/30._dp*mono(20) + 4563._dp/10._dp* &
     & mono(21) - 453._dp/5._dp*mono(22) + 4*mono(23) - 240*mono(29) - 4369._dp/15._dp*mono(30) + 12874._dp/5._dp* &
     & mono(31) - 299977._dp/60._dp*mono(32) + 343621._dp/60._dp*mono(33) - 87023._dp/20._dp*mono(34) + 122503._dp/ &
     & 60._dp*mono(35) - 4843._dp/10._dp*mono(36) + 118._dp/5._dp*mono(37) + 4*mono(38) - 156*mono(42) - 27608._dp/ &
     & 15._dp*mono(43) + 27371._dp/5._dp*mono(44) - 11216._dp/3._dp*mono(45) - 65941._dp/20._dp*mono(46) + &
     &  209999._dp/30._dp*mono(47) - 274321._dp/60._dp*mono(48) + 19287._dp/20._dp*mono(49) + 2479._dp/5._dp* &
     & mono(50) - 7869._dp/20._dp*mono(51) + 433._dp/5._dp*mono(52) - 4*mono(53) - 20404._dp/15._dp*mono(56) - &
     &  3844._dp/15._dp*mono(57) + 12981*mono(58) - 442694._dp/15._dp*mono(59) + 2.057201e6_dp/60._dp*mono(60) - &
     &  802951._dp/30._dp*mono(61) + 256078._dp/15._dp*mono(62) - 197669._dp/20._dp*mono(63) + 50227._dp/10._dp* &
     & mono(64) - 39429._dp/20._dp*mono(65) + 9551._dp/20._dp*mono(66) - 228._dp/5._dp*mono(67) - 15088._dp/5._dp* &
     & mono(69) + 56476._dp/5._dp*mono(70) - 259262._dp/15._dp*mono(71) + 58584._dp/5._dp*mono(72) + 24749._dp/ &
     & 15._dp*mono(73) - 215813._dp/20._dp*mono(74) + 652331._dp/60._dp*mono(75) - 118787._dp/20._dp*mono(76) + &
     &  110663._dp/60._dp*mono(77) - 5618._dp/15._dp*mono(78) + 3737._dp/30._dp*mono(79) - 148._dp/5._dp*mono(80) - &
     &  11804._dp/15._dp*mono(83) + 33832._dp/5._dp*mono(84) - 362107._dp/15._dp*mono(85) + 154099._dp/3._dp* &
     & mono(86) - 4.593097e6_dp/60._dp*mono(87) + 1.704507e6_dp/20._dp*mono(88) - 844063._dp/12._dp*mono(89) + &
     &  835407._dp/20._dp*mono(90) - 261629._dp/15._dp*mono(91) + 151469._dp/30._dp*mono(92) - 928*mono(93) + &
     &  232._dp/3._dp*mono(94) + 31844._dp/15._dp*mono(97) - 163844._dp/15._dp*mono(98) + 460381._dp/15._dp* &
     & mono(99) - 299739._dp/5._dp*mono(100) + 1.630873e6_dp/20._dp*mono(101) - 366024._dp/5._dp*mono(102) + &
     &  792161._dp/20._dp*mono(103) - 185739._dp/20._dp*mono(104) - 11626._dp/5._dp*mono(105) + 9591._dp/4._dp* &
     & mono(106) - 21391._dp/30._dp*mono(107) + 1216._dp/15._dp*mono(108) + 256._dp/15._dp*mono(110) + 30148._dp/ &
     & 15._dp*mono(111) - 130631._dp/15._dp*mono(112) + 45601._dp/3._dp*mono(113) - 228949._dp/20._dp*mono(114) - &
     &  7844._dp/5._dp*mono(115) + 157054._dp/15._dp*mono(116) - 529093._dp/60._dp*mono(117) + 16979._dp/5._dp* &
     & mono(118) - 30403._dp/60._dp*mono(119) - 799._dp/20._dp*mono(120) + 236._dp/15._dp*mono(121) + 496._dp/15._dp* &
     & mono(124) - 344._dp/5._dp*mono(125) + 8749._dp/15._dp*mono(126) - 5726._dp/3._dp*mono(127) + 152497._dp/ &
     & 60._dp*mono(128) - 28453._dp/20._dp*mono(129) + 1377._dp/20._dp*mono(130) + 1127._dp/4._dp*mono(131) - &
     &  1191._dp/10._dp*mono(132) + 232._dp/15._dp*mono(133) + 16*mono(137) - 776._dp/15._dp*mono(138) + 76* &
     & mono(139) - 974._dp/15._dp*mono(140) + 176._dp/5._dp*mono(141) - 62._dp/5._dp*mono(142) + 8._dp/3._dp* &
     & mono(143) - 4._dp/15._dp*mono(144)) + inv(5)*inv(6)*inv(9)*logeval(5)*(12*mono(4) - 32*mono(5) + 31*mono(6) - &
     &  13*mono(7) + 2*mono(8) + 48*mono(16) - 120*mono(17) + 4921._dp/15._dp*mono(18) - 2108._dp/3._dp*mono(19) + &
     &  43861._dp/60._dp*mono(20) - 6991._dp/20._dp*mono(21) + 333._dp/5._dp*mono(22) - 2*mono(23) + 208*mono(29) + &
     &  2314._dp/15._dp*mono(30) - 9334._dp/5._dp*mono(31) + 111341._dp/30._dp*mono(32) - 66979._dp/15._dp*mono(33) + &
     &  73373._dp/20._dp*mono(34) - 55769._dp/30._dp*mono(35) + 9591._dp/20._dp*mono(36) - 168._dp/5._dp*mono(37) - &
     &  2*mono(38) + 168*mono(42) + 24548._dp/15._dp*mono(43) - 26351._dp/5._dp*mono(44) + 12215._dp/3._dp*mono(45) + &
     &  50821._dp/20._dp*mono(46) - 399223._dp/60._dp*mono(47) + 149963._dp/30._dp*mono(48) - 32067._dp/20._dp* &
     & mono(49) - 2361._dp/20._dp*mono(50) + 2707._dp/10._dp*mono(51) - 313._dp/5._dp*mono(52) + 2*mono(53) + &
     &  21484._dp/15._dp*mono(56) - 3656._dp/15._dp*mono(57) - 12175*mono(58) + 426794._dp/15._dp*mono(59) - &
     &  1.925531e6_dp/60._dp*mono(60) + 346973._dp/15._dp*mono(61) - 799657._dp/60._dp*mono(62) + 37656._dp/5._dp* &
     & mono(63) - 41217._dp/10._dp*mono(64) + 17747._dp/10._dp*mono(65) - 2249._dp/5._dp*mono(66) + 213._dp/5._dp* &
     & mono(67) + 15868._dp/5._dp*mono(69) - 59296._dp/5._dp*mono(70) + 261122._dp/15._dp*mono(71) - 54674._dp/5._dp* &
     & mono(72) - 28199._dp/15._dp*mono(73) + 193263._dp/20._dp*mono(74) - 287503._dp/30._dp*mono(75) + 111717._dp/ &
     & 20._dp*mono(76) - 31682._dp/15._dp*mono(77) + 9638._dp/15._dp*mono(78) - 6257._dp/30._dp*mono(79) + 188._dp/ &
     & 5._dp*mono(80) + 13964._dp/15._dp*mono(83) - 35012._dp/5._dp*mono(84) + 346492._dp/15._dp*mono(85) - &
     &  144607._dp/3._dp*mono(86) + 2.179421e6_dp/30._dp*mono(87) - 409243._dp/5._dp*mono(88) + 808171._dp/12._dp* &
     & mono(89) - 391081._dp/10._dp*mono(90) + 939491._dp/60._dp*mono(91) - 63877._dp/15._dp*mono(92) + 1449._dp/ &
     & 2._dp*mono(93) - 166._dp/3._dp*mono(94) - 31124._dp/15._dp*mono(97) + 164564._dp/15._dp*mono(98) - 471421._dp/ &
     & 15._dp*mono(99) + 305544._dp/5._dp*mono(100) - 1.635853e6_dp/20._dp*mono(101) + 1.446001e6_dp/20._dp* &
     & mono(102) - 194399._dp/5._dp*mono(103) + 191799._dp/20._dp*mono(104) + 31449._dp/20._dp*mono(105) - 3829._dp/ &
     & 2._dp*mono(106) + 16981._dp/30._dp*mono(107) - 946._dp/15._dp*mono(108) - 256._dp/15._dp*mono(110) - &
     &  29428._dp/15._dp*mono(111) + 129371._dp/15._dp*mono(112) - 46669._dp/3._dp*mono(113) + 258069._dp/20._dp* &
     & mono(114) - 4541._dp/5._dp*mono(115) - 481201._dp/60._dp*mono(116) + 111127._dp/15._dp*mono(117) - 30003._dp/ &
     & 10._dp*mono(118) + 15209._dp/30._dp*mono(119) + 117._dp/10._dp*mono(120) - 161._dp/15._dp*mono(121) - 496._dp/ &
     & 15._dp*mono(124) + 344._dp/5._dp*mono(125) - 8569._dp/15._dp*mono(126) + 5690._dp/3._dp*mono(127) - &
     &  159097._dp/60._dp*mono(128) + 34453._dp/20._dp*mono(129) - 3901._dp/10._dp*mono(130) - 109*mono(131) + &
     &  363._dp/5._dp*mono(132) - 157._dp/15._dp*mono(133) - 16*mono(137) + 776._dp/15._dp*mono(138) - 76*mono(139) + &
     &  974._dp/15._dp*mono(140) - 176._dp/5._dp*mono(141) + 62._dp/5._dp*mono(142) - 8._dp/3._dp*mono(143) + 4._dp/ &
     & 15._dp*mono(144)))) + inv(8)**3*(-52*mastsqrt(2)*mono(1)*mono(14)*sqrteval(2) + 116*mastsqrt(2)*mono(2)* &
     & mono(14)*sqrteval(2) - 130*mastsqrt(2)*mono(3)*mono(14)*sqrteval(2) + 165._dp/2._dp*mastsqrt(2)*mono(4)* &
     & mono(14)*sqrteval(2) - 121._dp/4._dp*mastsqrt(2)*mono(5)*mono(14)*sqrteval(2) + 6*mastsqrt(2)*mono(6)* &
     & mono(14)*sqrteval(2) - 1._dp/2._dp*mastsqrt(2)*mono(7)*mono(14)*sqrteval(2) + mono(14)*(8*mastsqrt(2)* &
     & sqrteval(2) - 40*mastsqrt(2)*mono(14)*sqrteval(2) + 136*mastsqrt(2)*mono(15)*sqrteval(2) - 192*mastsqrt(2)* &
     & mono(16)*sqrteval(2) + 129*mastsqrt(2)*mono(17)*sqrteval(2) - 59._dp/2._dp*mastsqrt(2)*mono(18)*sqrteval(2) - &
     &  41._dp/4._dp*mastsqrt(2)*mono(19)*sqrteval(2) + 27._dp/4._dp*mastsqrt(2)*mono(20)*sqrteval(2) - mastsqrt(2)* &
     & mono(21)*sqrteval(2) - 2*mastsqrt(2)*mono(28)*sqrteval(2) + 5*mastsqrt(2)*mono(29)*sqrteval(2) - 38* &
     & mastsqrt(2)*mono(30)*sqrteval(2) + 167._dp/2._dp*mastsqrt(2)*mono(31)*sqrteval(2) - 157._dp/2._dp*mastsqrt(2)* &
     & mono(32)*sqrteval(2) + 137._dp/4._dp*mastsqrt(2)*mono(33)*sqrteval(2) - 23._dp/4._dp*mastsqrt(2)*mono(34)* &
     & sqrteval(2) + 2*mastsqrt(2)*mono(42)*sqrteval(2) - 7*mastsqrt(2)*mono(43)*sqrteval(2) + 5*mastsqrt(2)* &
     & mono(44)*sqrteval(2) + 3*mastsqrt(2)*mono(45)*sqrteval(2) - 27._dp/2._dp*mastsqrt(2)*mono(46)*sqrteval(2) + &
     &  65._dp/4._dp*mastsqrt(2)*mono(47)*sqrteval(2) - 31._dp/4._dp*mastsqrt(2)*mono(48)*sqrteval(2) + mastsqrt(2)* &
     & mono(49)*sqrteval(2) - mastsqrt(2)*mono(58)*sqrteval(2) + 5._dp/2._dp*mastsqrt(2)*mono(59)*sqrteval(2) - 3* &
     & mastsqrt(2)*mono(60)*sqrteval(2) + 2*mastsqrt(2)*mono(61)*sqrteval(2) - 5._dp/4._dp*mastsqrt(2)*mono(62)* &
     & sqrteval(2) + 1._dp/2._dp*mastsqrt(2)*mono(63)*sqrteval(2))) + inv(9)**3*(mono(7)*mono(14)*(1._dp/2._dp* &
     & mastsqrt(3)*sqrteval(3) - mastsqrt(4)*sqrteval(3)) + mono(6)*mono(14)*(-(mastsqrt(3)*sqrteval(3)) + 2* &
     & mastsqrt(4)*sqrteval(3)) + mono(5)*mono(14)*(1._dp/4._dp*mastsqrt(3)*sqrteval(3) - 1._dp/2._dp*mastsqrt(4)* &
     & sqrteval(3)) + mono(14)*(mono(58)*(138*mastsqrt(3)*sqrteval(3) - 276*mastsqrt(4)*sqrteval(3)) + mono(45)*(135* &
     & mastsqrt(3)*sqrteval(3) - 270*mastsqrt(4)*sqrteval(3)) + mono(43)*(123*mastsqrt(3)*sqrteval(3) - 246* &
     & mastsqrt(4)*sqrteval(3)) + mono(31)*(189._dp/2._dp*mastsqrt(3)*sqrteval(3) - 189*mastsqrt(4)*sqrteval(3)) + &
     &  mono(60)*(82*mastsqrt(3)*sqrteval(3) - 164*mastsqrt(4)*sqrteval(3)) + mono(29)*(21*mastsqrt(3)*sqrteval(3) - &
     &  42*mastsqrt(4)*sqrteval(3)) + mono(56)*(16*mastsqrt(3)*sqrteval(3) - 32*mastsqrt(4)*sqrteval(3)) + mono(16)* &
     & (2*mastsqrt(3)*sqrteval(3) - 4*mastsqrt(4)*sqrteval(3)) + mono(21)*(mastsqrt(3)*sqrteval(3) - 2*mastsqrt(4)* &
     & sqrteval(3)) + mono(63)*(-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + mastsqrt(4)*sqrteval(3)) + mono(49)*(- &
     & (mastsqrt(3)*sqrteval(3)) + 2*mastsqrt(4)*sqrteval(3)) + mono(17)*(-3*mastsqrt(3)*sqrteval(3) + 6*mastsqrt(4)* &
     & sqrteval(3)) + mono(28)*(-4*mastsqrt(3)*sqrteval(3) + 8*mastsqrt(4)*sqrteval(3)) + mono(18)*(-7*mastsqrt(3)* &
     & sqrteval(3) + 14*mastsqrt(4)*sqrteval(3)) + mono(61)*(-29*mastsqrt(3)*sqrteval(3) + 58*mastsqrt(4)* &
     & sqrteval(3)) + mono(42)*(-32*mastsqrt(3)*sqrteval(3) + 64*mastsqrt(4)*sqrteval(3)) + mono(46)*(-36* &
     & mastsqrt(3)*sqrteval(3) + 72*mastsqrt(4)*sqrteval(3)) + mono(30)*(-61*mastsqrt(3)*sqrteval(3) + 122* &
     & mastsqrt(4)*sqrteval(3)) + mono(57)*(-74*mastsqrt(3)*sqrteval(3) + 148*mastsqrt(4)*sqrteval(3)) + mono(32)*(- &
     & 81*mastsqrt(3)*sqrteval(3) + 162*mastsqrt(4)*sqrteval(3)) + mono(59)*(-277._dp/2._dp*mastsqrt(3)*sqrteval(3) + &
     &  277*mastsqrt(4)*sqrteval(3)) + mono(44)*(-189*mastsqrt(3)*sqrteval(3) + 378*mastsqrt(4)*sqrteval(3)) + &
     &  mono(33)*(139._dp/4._dp*mastsqrt(3)*sqrteval(3) - 139._dp/2._dp*mastsqrt(4)*sqrteval(3)) + mono(19)*(53._dp/ &
     & 4._dp*mastsqrt(3)*sqrteval(3) - 53._dp/2._dp*mastsqrt(4)*sqrteval(3)) + mono(48)*(25._dp/4._dp*mastsqrt(3)* &
     & sqrteval(3) - 25._dp/2._dp*mastsqrt(4)*sqrteval(3)) + mono(62)*(23._dp/4._dp*mastsqrt(3)*sqrteval(3) - 23._dp/ &
     & 2._dp*mastsqrt(4)*sqrteval(3)) + mono(34)*(-23._dp/4._dp*mastsqrt(3)*sqrteval(3) + 23._dp/2._dp*mastsqrt(4)* &
     & sqrteval(3)) + mono(20)*(-29._dp/4._dp*mastsqrt(3)*sqrteval(3) + 29._dp/2._dp*mastsqrt(4)*sqrteval(3)) + &
     &  mono(47)*(-29._dp/4._dp*mastsqrt(3)*sqrteval(3) + 29._dp/2._dp*mastsqrt(4)*sqrteval(3))))))) + inv(4)*(nn_h* &
     & logeval(5)*(-2._dp/3._dp*logeval(3)*mono(1)*mono(14) + logeval(3)*(1._dp/3._dp*mono(14) + 2._dp/3._dp*mono(2)* &
     & mono(14))) + Ca_col*((-5*g4eval(8) + 10*g4eval(10) + 10*g4eval(17) - 2*g4eval(28))*mono(14) + 5*g3eval(4)* &
     & logeval(2)*mono(14) - 10*g3eval(6)*logeval(2)*mono(14) + mono(2)*((-2*g4eval(8) + 4*g4eval(10) + 4* &
     & g4eval(17) - 4*g4eval(28))*mono(14) + 2*g3eval(4)*logeval(2)*mono(14) - 4*g3eval(6)*logeval(2)*mono(14)) + &
     &  mono(1)*((6*g4eval(8) - 12*g4eval(10) - 12*g4eval(17) + 4*g4eval(28))*mono(14) - 6*g3eval(4)*logeval(2)* &
     & mono(14) + 12*g3eval(6)*logeval(2)*mono(14) - 13._dp/6._dp*logeval(3)**3*mono(14)) + logeval(3)**3*(13._dp/ &
     & 12._dp*mono(14) + 13._dp/6._dp*mono(2)*mono(14)) + logeval(5)*(logeval(3)**2*mono(1)*mono(14) + logeval(3)**2* &
     & (-1._dp/2._dp*mono(14) - mono(2)*mono(14))) + logeval(6)*(-4*logeval(3)**2*mono(1)*mono(14) + logeval(3)**2* &
     & (2*mono(14) + 4*mono(2)*mono(14))) + inv(2)*inv(8)*(64*g3eval(4)*inv(9)*mono(2) + g3eval(4)*inv(9)*(-224* &
     & mono(3) + 304*mono(4) - 200*mono(5) + 64*mono(6) - 8*mono(7) + 256*mono(14) - 1152*mono(15) + 2152*mono(16) - &
     &  2172*mono(17) + 1298*mono(18) - 479*mono(19) + 110*mono(20) - 13*mono(21) - 160*mono(28) + 640*mono(29) - &
     &  3016._dp/3._dp*mono(30) + 2308._dp/3._dp*mono(31) - 796._dp/3._dp*mono(32) + 20._dp/3._dp*mono(33) + 58._dp/ &
     & 3._dp*mono(34) - 10._dp/3._dp*mono(35) + 320._dp/3._dp*mono(42) - 1120._dp/3._dp*mono(43) + 544*mono(44) - &
     &  1232._dp/3._dp*mono(45) + 166*mono(46) - 31*mono(47) + 2._dp/3._dp*mono(48) + 1._dp/3._dp*mono(49) + 80._dp/ &
     & 3._dp*mono(58) - 200._dp/3._dp*mono(59) + 212._dp/3._dp*mono(60) - 118._dp/3._dp*mono(61) + 34._dp/3._dp* &
     & mono(62) - 4._dp/3._dp*mono(63)))) + logeval(1)*(Ca_col*logeval(1)*(-2*logeval(3)*mono(1)*mono(14) + logeval(3)* &
     & (mono(14) + 2*mono(2)*mono(14))) + Ca_col*(-5._dp/2._dp*logeval(2)**2*mono(14) - logeval(2)**2*mono(2)*mono(14) + &
     &  mono(1)*(3*logeval(2)**2*mono(14) + 11._dp/2._dp*logeval(3)**2*mono(14)) + logeval(3)**2*(-11._dp/4._dp* &
     & mono(14) - 11._dp/2._dp*mono(2)*mono(14)) + inv(2)*inv(8)*(-64*inv(9)*logeval(2)*mono(2) + inv(9)*logeval(2)* &
     & (224*mono(3) - 304*mono(4) + 200*mono(5) - 64*mono(6) + 8*mono(7) - 256*mono(14) + 1152*mono(15) - 2152* &
     & mono(16) + 2172*mono(17) - 1298*mono(18) + 479*mono(19) - 110*mono(20) + 13*mono(21) + 160*mono(28) - 640* &
     & mono(29) + 3016._dp/3._dp*mono(30) - 2308._dp/3._dp*mono(31) + 796._dp/3._dp*mono(32) - 20._dp/3._dp* &
     & mono(33) - 58._dp/3._dp*mono(34) + 10._dp/3._dp*mono(35) - 320._dp/3._dp*mono(42) + 1120._dp/3._dp*mono(43) - &
     &  544*mono(44) + 1232._dp/3._dp*mono(45) - 166*mono(46) + 31*mono(47) - 2._dp/3._dp*mono(48) - 1._dp/3._dp* &
     & mono(49) - 80._dp/3._dp*mono(58) + 200._dp/3._dp*mono(59) - 212._dp/3._dp*mono(60) + 118._dp/3._dp*mono(61) - &
     &  34._dp/3._dp*mono(62) + 4._dp/3._dp*mono(63))))) + inv(4)*(nn_h*logeval(5)*mono(1)*(4._dp/3._dp - 2._dp/3._dp* &
     & mono(14) + 2._dp/3._dp*mono(28) + mono(1)*(-4._dp/3._dp + 2._dp/3._dp*mono(14) - 2._dp/3._dp*mono(28))) + &
     &  logeval(1)*(Ca_col*logeval(1)*(-3*logeval(2)*mono(1)*mono(14) + 1._dp/2._dp*logeval(2)*mono(2)*mono(14) + &
     &  logeval(2)*mono(14)*(17._dp/4._dp + 8*mono(14) - 39._dp/4._dp*mono(15) + 7._dp/2._dp*mono(16))) + Ca_col*(-2* &
     & g3eval(4)*mono(1)*mono(14) + 3*g3eval(4)*mono(2)*mono(14) + logeval(6)*(mono(1)*(2*logeval(2)*mono(14) + 7* &
     & logeval(3)*mono(14)) + logeval(3)*(-6*mono(2)*mono(14) + mono(14)*(-3 - 3._dp/2._dp*mono(14) + 7._dp/2._dp* &
     & mono(15) - 4*mono(16))) + logeval(2)*mono(14)*(-4 - 9*mono(14) + 11*mono(15) - 4*mono(16))) + g3eval(4)* &
     & mono(14)*(-5._dp/2._dp - 10*mono(14) + 23._dp/2._dp*mono(15) - 3*mono(16)) + logeval(5)*(-2*logeval(2)* &
     & mono(2)*mono(14) + logeval(3)*mono(14)*(1 - 1._dp/2._dp*mono(14)) + mono(1)*(4*logeval(2)*mono(14) + 2* &
     & logeval(3)*mono(1)*mono(14) + logeval(3)*mono(14)*(-3 + 1._dp/2._dp*mono(14))) + logeval(2)*mono(14)*(-1 + 4* &
     & mono(14) - 5*mono(15) + 2*mono(16))) + inv(2)*mono(1)*(-32*logeval(3)*mono(1) + logeval(3)*(16 + 16*mono(2) + &
     &  19._dp/2._dp*mono(14) - 45._dp/4._dp*mono(15) + 15._dp/4._dp*mono(16) + 51._dp/2._dp*mono(28) - 173._dp/ &
     & 4._dp*mono(29) + 79._dp/4._dp*mono(30))))) + inv(4)*(logeval(5)*(nn_h*(g2eval(4)*mono(14)*(-4._dp/3._dp + 4._dp/ &
     & 3._dp*mono(14)) + mono(1)*(-8._dp/3._dp*g2eval(4)*mono(1)*mono(14) + g2eval(4)*mono(14)*(4 - 4._dp/3._dp* &
     & mono(14)))) + nn_h*logeval(5)*(-11._dp/3._dp*mono(1)*mono(14) + 7._dp/3._dp*mono(2)*mono(14) + mono(14)*(7._dp/ &
     & 6._dp - 5._dp/3._dp*mono(14) + 2*mono(15) - 2._dp/3._dp*mono(16) - 1._dp/6._dp*mono(28) + 1._dp/3._dp* &
     & mono(29) - 1._dp/3._dp*mono(30))) + nn_h*logeval(6)*(10._dp/3._dp*mono(1)*mono(14) - 2*mono(2)*mono(14) + &
     &  mono(14)*(-1 + 2*mono(14) - 8._dp/3._dp*mono(15) + 4._dp/3._dp*mono(16) + 1._dp/3._dp*mono(28) - 2._dp/3._dp* &
     & mono(29) + 2._dp/3._dp*mono(30)))) + logeval(1)*(logeval(1)*(Ca_col*logeval(1)*(17._dp/4._dp*mono(1)*mono(14) - &
     &  1._dp/2._dp*mono(2)*mono(14) + mono(14)*(-3 - 25._dp/8._dp*mono(14) + 203._dp/24._dp*mono(15) - 23._dp/6._dp* &
     & mono(16) + 77._dp/24._dp*mono(28) - 59._dp/24._dp*mono(29))) + Ca_col*(logeval(5)*(41._dp/4._dp*mono(1)*mono(14) - &
     &  3._dp/2._dp*mono(2)*mono(14) + mono(14)*(-33._dp/4._dp - 127._dp/8._dp*mono(14) + 227._dp/8._dp*mono(15) - &
     &  23._dp/2._dp*mono(16) + 19._dp/8._dp*mono(28) - 15._dp/8._dp*mono(29))) + logeval(6)*(-53._dp/4._dp*mono(1)* &
     & mono(14) + 3._dp/2._dp*mono(2)*mono(14) + mono(14)*(39._dp/4._dp + 87._dp/8._dp*mono(14) - 211._dp/8._dp* &
     & mono(15) + 23._dp/2._dp*mono(16) - 71._dp/8._dp*mono(28) + 55._dp/8._dp*mono(29))))) + nn_h*logeval(5)*(-10._dp/ &
     & 3._dp*mono(1)*mono(14) + 2*mono(2)*mono(14) + mono(14)*(1 - 2*mono(14) + 8._dp/3._dp*mono(15) - 4._dp/3._dp* &
     & mono(16) - 1._dp/3._dp*mono(28) + 2._dp/3._dp*mono(29) - 2._dp/3._dp*mono(30))) + Ca_col*(mono(2)*(-20*zeta2* &
     & mono(14) - 28*g3eval(6)*mono(14)) + mono(1)*(13*zeta2*mono(14) + 56*g3eval(6)*mono(14) - 2*g3eval(5)*mono(1)* &
     & mono(14) + g3eval(5)*mono(14)*(18 + 23*mono(14) - 10*mono(15) - mono(28))) + g3eval(5)*mono(14)*(-16 - 23* &
     & mono(14) + 10*mono(15) + mono(28)) + logeval(6)**2*(61._dp/4._dp*mono(1)*mono(14) - 3._dp/2._dp*mono(2)* &
     & mono(14) + mono(14)*(-51._dp/4._dp - 135._dp/8._dp*mono(14) + 243._dp/8._dp*mono(15) - 23._dp/2._dp*mono(16) + &
     &  47._dp/8._dp*mono(28) - 39._dp/8._dp*mono(29))) + logeval(5)*(logeval(6)*(mono(14)*(39._dp/2._dp + 151._dp/ &
     & 4._dp*mono(14) - 23*mono(15) - 7._dp/4._dp*mono(28)) + mono(1)*(3*mono(1)*mono(14) + mono(14)*(-45._dp/2._dp - &
     &  151._dp/4._dp*mono(14) + 23*mono(15) + 7._dp/4._dp*mono(28)))) + logeval(5)*(-15._dp/4._dp*mono(1)*mono(14) - &
     &  1._dp/2._dp*mono(2)*mono(14) + mono(14)*(15._dp/4._dp - 35._dp/8._dp*mono(14) + 79._dp/8._dp*mono(15) - &
     &  13._dp/2._dp*mono(16) - 17._dp/8._dp*mono(28) + 13._dp/8._dp*mono(29)))) + g3eval(6)*mono(14)*(-29 - 10* &
     & mono(14) + 8*mono(16) - 13*mono(28) + 8*mono(29) + 4*mono(30)) + zeta2*mono(14)*(5 + 83._dp/2._dp*mono(14) - &
     &  163._dp/2._dp*mono(15) + 36*mono(16) - 31._dp/2._dp*mono(28) + 19._dp/2._dp*mono(29) + 4*mono(30)) + inv(7)* &
     & (16 - 72*mono(1) + 52*mono(2) + 479._dp/36._dp*mono(14) - 7093._dp/36._dp*mono(15) + 3853._dp/18._dp* &
     & mono(16) - 52*mono(17) - 5639._dp/36._dp*mono(28) + 1181._dp/9._dp*mono(29) + 809._dp/36._dp*mono(30) - &
     &  685._dp/18._dp*mono(31) - 238*mono(42) + 5675._dp/12._dp*mono(43) - 4291._dp/12._dp*mono(44) + 269._dp/3._dp* &
     & mono(45) - 71._dp/2._dp*mono(57) + 205._dp/6._dp*mono(58) - 25._dp/3._dp*mono(59)))) + Ca_col*((-21*zeta3 + 2* &
     & g3eval(13) - 7*g4eval(9) - 11*g4eval(13) + 45*g4eval(14) - 13*g4eval(16) + 39*g4eval(19) - 4*g4eval(20) - 26* &
     & g4eval(22) + 13*g4eval(23) + 17*g4eval(24) - 17*g4eval(25) + 10*g4eval(26))*mono(2)*mono(14) + g2eval(4)* &
     & (zeta2*(12 - 12*mono(14))*mono(14) + g3eval(5)*(2 - 2*mono(14))*mono(14)) + mono(1)*(g2eval(4)*(g3eval(5)* &
     & mono(14)*(-6 + 2*mono(14)) + zeta2*mono(14)*(-36 + 12*mono(14))) + mono(1)*((2*g4eval(21) - 16*g4eval(38) + &
     &  28*g4eval(39) - 4*g4eval(40) + 32*g4eval(41) - 44*g4eval(42) + 4*g4eval(43) - 4*g4eval(46) + 4*g4eval(47) + &
     &  24*g4eval(48))*mono(14) + g2eval(4)*(24*zeta2*mono(14) + 4*g3eval(5)*mono(14))) + mono(14)*(91._dp*zeta3/ &
     & 2._dp - 6*g3eval(13) + 33._dp/2._dp*g4eval(9) + 15._dp/2._dp*g4eval(13) - 217._dp/2._dp*g4eval(14) + 27._dp/ &
     & 2._dp*g4eval(16) - 79*g4eval(19) + 12*g4eval(20) + 65*g4eval(22) - 65._dp/2._dp*g4eval(23) - 121._dp/2._dp* &
     & g4eval(24) + 121._dp/2._dp*g4eval(25) - 27*g4eval(26) + 24*g4eval(38) - 42*g4eval(39) + 6*g4eval(40) - 48* &
     & g4eval(41) + 66*g4eval(42) - 6*g4eval(43) + 6*g4eval(46) - 6*g4eval(47) - 36*g4eval(48) + (3._dp/2._dp* &
     & g4eval(21) - 8*g4eval(38) + 14*g4eval(39) - 2*g4eval(40) + 16*g4eval(41) - 22*g4eval(42) + 2*g4eval(43) - 2* &
     & g4eval(46) + 2*g4eval(47) + 12*g4eval(48))*mono(14) + g4eval(21)*(-5 - 2*mono(15) + 1._dp/2._dp*mono(28)))) + &
     &  mono(14)*(-8*g4eval(38) + 14*g4eval(39) - 2*g4eval(40) + 16*g4eval(41) - 22*g4eval(42) + 2*g4eval(43) - 2* &
     & g4eval(46) + 2*g4eval(47) + 12*g4eval(48) + (233._dp*zeta3/4._dp + 2*g3eval(13) - 31._dp/4._dp*g4eval(9) + &
     &  87._dp/4._dp*g4eval(13) + 27._dp/4._dp*g4eval(14) + 203._dp/4._dp*g4eval(16) + 10*g4eval(19) - 12* &
     & g4eval(20) - 3._dp/2._dp*g4eval(21) + 49._dp/2._dp*g4eval(22) - 49._dp/4._dp*g4eval(23) + 75._dp/4._dp* &
     & g4eval(24) - 75._dp/4._dp*g4eval(25) - 13._dp/2._dp*g4eval(26) + 8*g4eval(38) - 14*g4eval(39) + 2*g4eval(40) - &
     &  16*g4eval(41) + 22*g4eval(42) - 2*g4eval(43) + 2*g4eval(46) - 2*g4eval(47) - 12*g4eval(48))*mono(14) + &
     &  g4eval(21)*(3 + 2*mono(15) - 1._dp/2._dp*mono(28)) + g4eval(20)*(-9 + 10*mono(15) - 7*mono(28) + 6* &
     & mono(29)) + g4eval(22)*(-37 - 101._dp/2._dp*mono(15) + 30*mono(16) + 11._dp/2._dp*mono(28) - 7._dp/2._dp* &
     & mono(29)) + g4eval(16)*(3._dp/2._dp - 295._dp/4._dp*mono(15) + 27*mono(16) + 37._dp/4._dp*mono(28) - 29._dp/ &
     & 4._dp*mono(29)) + g4eval(23)*(37._dp/2._dp + 101._dp/4._dp*mono(15) - 15*mono(16) - 11._dp/4._dp*mono(28) + &
     &  7._dp/4._dp*mono(29)) + g4eval(13)*(5._dp/2._dp - 163._dp/4._dp*mono(15) + 17*mono(16) - 35._dp/4._dp* &
     & mono(28) + 31._dp/4._dp*mono(29)) + g4eval(9)*(-21._dp/2._dp + 3._dp/4._dp*mono(15) + 5*mono(16) - 37._dp/ &
     & 4._dp*mono(28) + 33._dp/4._dp*mono(29)) + g4eval(19)*(79._dp/2._dp + 3*mono(15) - 14*mono(16) + 29._dp/2._dp* &
     & mono(28) - 6*mono(29) - 9*mono(30)) + g4eval(14)*(119._dp/2._dp + 1._dp/4._dp*mono(15) - 15*mono(16) - 3._dp/ &
     & 4._dp*mono(28) + 19._dp/4._dp*mono(29) - 8*mono(30)) + g4eval(24)*(83._dp/2._dp - 63._dp/4._dp*mono(15) - 7* &
     & mono(16) - 11._dp/4._dp*mono(28) + 19._dp/4._dp*mono(29) - 4*mono(30)) + g4eval(26)*(18 + 37._dp/2._dp* &
     & mono(15) - 10*mono(16) - 1._dp/2._dp*mono(28) - 5._dp/2._dp*mono(29) + 4*mono(30)) + g4eval(25)*(-83._dp/ &
     & 2._dp + 63._dp/4._dp*mono(15) + 7*mono(16) + 11._dp/4._dp*mono(28) - 19._dp/4._dp*mono(29) + 4*mono(30)) + &
     &  zeta3*(-43._dp/2._dp - 437._dp/4._dp*mono(15) + 57*mono(16) + 31._dp/4._dp*mono(28) - 43._dp/4._dp*mono(29) + &
     &  6*mono(30)) + g3eval(13)*(17._dp/4._dp - mono(15) - 1._dp/2._dp*mono(16) + 1._dp/2._dp*mono(29) - 1._dp/ &
     & 4._dp*mono(30))) + logeval(5)*(g3eval(16)*(6 - 6*mono(14))*mono(14) + g3eval(18)*mono(14)*(-10 + 10* &
     & mono(14)) + mono(2)*(-10*g3eval(6)*mono(14) + (2*g2eval(2) - 13*g3eval(9))*mono(14) + 4*g3eval(10)*mono(14)) + &
     &  zeta2*mono(14)*(20*mono(14) - 16*mono(15)) + g3eval(5)*mono(14)*(7._dp/2._dp - 53._dp/4._dp*mono(14) + 15* &
     & mono(15) + 13._dp/4._dp*mono(28)) + mono(1)*(19*g3eval(6)*mono(14) - 12*g3eval(10)*mono(14) + g3eval(18)*(30 - &
     &  10*mono(14))*mono(14) + g3eval(16)*mono(14)*(-18 + 6*mono(14)) + mono(1)*(-4*zeta2*mono(14) + 5*g3eval(5)* &
     & mono(14) + 2*g3eval(8)*mono(14) + 12*g3eval(16)*mono(14) - 20*g3eval(18)*mono(14)) + zeta2*mono(14)*(4 - 20* &
     & mono(14) + 16*mono(15)) + g3eval(5)*mono(14)*(-17._dp/2._dp + 53._dp/4._dp*mono(14) - 15*mono(15) - 13._dp/ &
     & 4._dp*mono(28)) + mono(14)*(-6*g2eval(2) + 65._dp/2._dp*g3eval(9) + 3._dp/2._dp*g3eval(8)*mono(14) + &
     &  g3eval(8)*(-5 - 2*mono(15) + 1._dp/2._dp*mono(28)))) + logeval(6)**2*(61._dp/4._dp*mono(1)*mono(14) - 3._dp/ &
     & 2._dp*mono(2)*mono(14) + mono(14)*(-59._dp/4._dp - 231._dp/8._dp*mono(14) + 307._dp/8._dp*mono(15) - 23._dp/ &
     & 2._dp*mono(16) - 33._dp/8._dp*mono(28) + 25._dp/8._dp*mono(29))) + logeval(5)*(g2eval(4)*(3 - 3*mono(14))* &
     & mono(14) + mono(1)*(6*g2eval(4)*mono(1)*mono(14) + g2eval(4)*mono(14)*(-9 + 3*mono(14))) + logeval(6)*(19._dp/ &
     & 4._dp*mono(1)*mono(14) + 1._dp/2._dp*mono(2)*mono(14) + mono(14)*(-19._dp/4._dp + 19._dp/8._dp*mono(14) - &
     &  63._dp/8._dp*mono(15) + 13._dp/2._dp*mono(16) + 9._dp/8._dp*mono(28) - 5._dp/8._dp*mono(29)))) + g3eval(10)* &
     & mono(14)*(7 + 15*mono(14) - 25*mono(15) + 8*mono(16) + 3*mono(29) - 4*mono(30)) + g3eval(6)*mono(14)*(-8 + &
     &  7._dp/2._dp*mono(14) - 15._dp/2._dp*mono(15) + 6*mono(16) - 1._dp/2._dp*mono(28) - 5._dp/2._dp*mono(29) + 4* &
     & mono(30)) + mono(14)*((2*g2eval(2) - 3._dp/2._dp*g3eval(8) + 49._dp/4._dp*g3eval(9))*mono(14) + g3eval(8)*(3 + &
     &  2*mono(15) - 1._dp/2._dp*mono(28)) + g3eval(9)*(-37._dp/2._dp - 101._dp/4._dp*mono(15) + 15*mono(16) + &
     &  11._dp/4._dp*mono(28) - 7._dp/4._dp*mono(29)) + g2eval(2)*(17._dp/4._dp - mono(15) - 1._dp/2._dp*mono(16) + &
     &  1._dp/2._dp*mono(29) - 1._dp/4._dp*mono(30)))) + logeval(6)*(g3eval(15)*(8 - 8*mono(14))*mono(14) + &
     &  g3eval(18)*(2 - 2*mono(14))*mono(14) + g3eval(16)*mono(14)*(-14 + 14*mono(14)) + mono(2)*(2*g3eval(5)* &
     & mono(14) + 26*g3eval(6)*mono(14) + (-2*g2eval(2) + 13*g3eval(9))*mono(14) - 4*g3eval(10)*mono(14)) + mono(1)* &
     & (-24*g3eval(5)*mono(14) - 51*g3eval(6)*mono(14) + 28*g3eval(10)*mono(14) + g3eval(16)*(42 - 14*mono(14))* &
     & mono(14) + g3eval(18)*mono(14)*(-6 + 2*mono(14)) + g3eval(15)*mono(14)*(-24 + 8*mono(14)) + mono(1)*(20*zeta2* &
     & mono(14) - 2*g3eval(8)*mono(14) + 16*g3eval(15)*mono(14) - 28*g3eval(16)*mono(14) + 4*g3eval(18)*mono(14)) + &
     &  mono(14)*(6*g2eval(2) - 65._dp/2._dp*g3eval(9) - 3._dp/2._dp*g3eval(8)*mono(14) + g3eval(8)*(5 + 2*mono(15) - &
     &  1._dp/2._dp*mono(28))) + zeta2*mono(14)*(-5 + 123._dp/2._dp*mono(14) - 36*mono(15) - 11._dp/2._dp*mono(28) - &
     &  4*mono(29))) + g3eval(5)*mono(14)*(23 + 37*mono(14) - 45*mono(15) + 10*mono(16) + 6*mono(28) - 5*mono(29)) + &
     &  zeta2*mono(14)*(-15 - 123._dp/2._dp*mono(14) + 36*mono(15) + 11._dp/2._dp*mono(28) + 4*mono(29)) + &
     &  logeval(6)*(g2eval(4)*mono(14)*(-4 + 4*mono(14)) + mono(1)*(-8*g2eval(4)*mono(1)*mono(14) + g2eval(4)*(12 - &
     &  4*mono(14))*mono(14)) + logeval(6)*(-31._dp/4._dp*mono(1)*mono(14) + 1._dp/2._dp*mono(2)*mono(14) + mono(14)* &
     & (91._dp/12._dp + 295._dp/24._dp*mono(14) - 371._dp/24._dp*mono(15) + 23._dp/6._dp*mono(16) + 11._dp/8._dp* &
     & mono(28) - 25._dp/24._dp*mono(29)))) + g3eval(6)*mono(14)*(26 + 17._dp/2._dp*mono(14) - 1._dp/2._dp*mono(15) - &
     &  6*mono(16) + 21._dp/2._dp*mono(28) - 11._dp/2._dp*mono(29) - 4*mono(30)) + g3eval(10)*mono(14)*(-23 - 31* &
     & mono(14) + 41*mono(15) - 8*mono(16) - 3*mono(29) + 4*mono(30)) + mono(14)*((-2*g2eval(2) + 3._dp/2._dp* &
     & g3eval(8) - 49._dp/4._dp*g3eval(9))*mono(14) + g3eval(8)*(-3 - 2*mono(15) + 1._dp/2._dp*mono(28)) + g3eval(9)* &
     & (37._dp/2._dp + 101._dp/4._dp*mono(15) - 15*mono(16) - 11._dp/4._dp*mono(28) + 7._dp/4._dp*mono(29)) + &
     &  g2eval(2)*(-17._dp/4._dp + mono(15) + 1._dp/2._dp*mono(16) - 1._dp/2._dp*mono(29) + 1._dp/4._dp*mono(30)))) + &
     &  inv(2)*(32*g3eval(6)*inv(9)*mono(2) + g3eval(6)*inv(9)*(-72*mono(3) + 48*mono(4) - 8*mono(5) + 128*mono(14) - &
     &  422*mono(15) + 1714._dp/3._dp*mono(16) - 929._dp/2._dp*mono(17) + 1009._dp/4._dp*mono(18) - 805._dp/12._dp* &
     & mono(19) + 514._dp/3._dp*mono(28) - 2374._dp/3._dp*mono(29) + 3758._dp/3._dp*mono(30) - 5249._dp/6._dp* &
     & mono(31) + 3121._dp/12._dp*mono(32) - 287._dp/12._dp*mono(33) - 1082._dp/3._dp*mono(42) + 3458._dp/3._dp* &
     & mono(43) - 1506*mono(44) + 6055._dp/6._dp*mono(45) - 4271._dp/12._dp*mono(46) + 219._dp/4._dp*mono(47) - &
     &  412._dp/3._dp*mono(56) + 1366._dp/3._dp*mono(57) - 1858._dp/3._dp*mono(58) + 2549._dp/6._dp*mono(59) - &
     &  1741._dp/12._dp*mono(60) + 235._dp/12._dp*mono(61)) + inv(9)*((-8*g3eval(15) + 8*g3eval(16))*mono(3) + &
     &  g3eval(15)*(16*mono(4) - 8*mono(5) - 36*mono(15) + 114*mono(16) - 212*mono(17) + 218*mono(18) - 260._dp/ &
     & 3._dp*mono(19) + 32*mono(28) - 437*mono(29) + 1024*mono(30) - 2939._dp/3._dp*mono(31) + 1298._dp/3._dp* &
     & mono(32) - 248._dp/3._dp*mono(33) - 270*mono(42) + 730*mono(43) - 746*mono(44) + 314*mono(45) - 40*mono(46) - &
     &  4*mono(47) - 46*mono(56) + 75*mono(57) - 176._dp/3._dp*mono(58) + 23*mono(59) - 4*mono(60) - 32._dp/3._dp* &
     & mono(69) + 32._dp/3._dp*mono(70) - 8._dp/3._dp*mono(71)) + g3eval(16)*(-16*mono(4) + 8*mono(5) + 36*mono(15) - &
     &  114*mono(16) + 212*mono(17) - 218*mono(18) + 260._dp/3._dp*mono(19) - 32*mono(28) + 437*mono(29) - 1024* &
     & mono(30) + 2939._dp/3._dp*mono(31) - 1298._dp/3._dp*mono(32) + 248._dp/3._dp*mono(33) + 270*mono(42) - 730* &
     & mono(43) + 746*mono(44) - 314*mono(45) + 40*mono(46) + 4*mono(47) + 46*mono(56) - 75*mono(57) + 176._dp/3._dp* &
     & mono(58) - 23*mono(59) + 4*mono(60) + 32._dp/3._dp*mono(69) - 32._dp/3._dp*mono(70) + 8._dp/3._dp* &
     & mono(71)))) + inv(2)*inv(7)*(24*g2eval(4)*mono(1) + logeval(5)*(271._dp/3._dp*mono(1)*mono(14) - 641._dp/ &
     & 6._dp*mono(2)*mono(14) + 367._dp/9._dp*mono(3)*mono(14) + mono(14)*(-49._dp/2._dp - 37._dp/12._dp*mono(14) + &
     &  461._dp/6._dp*mono(15) - 719._dp/4._dp*mono(16) + 443._dp/3._dp*mono(17) - 367._dp/9._dp*mono(18) + 967._dp/ &
     & 12._dp*mono(28) - 1079._dp/4._dp*mono(29) + 4249._dp/12._dp*mono(30) - 7241._dp/36._dp*mono(31) + 362._dp/ &
     & 9._dp*mono(32) - 172._dp/9._dp*mono(42) + 287._dp/4._dp*mono(43) - 72*mono(44) + 967._dp/36._dp*mono(45) - &
     &  55._dp/18._dp*mono(46) + 52._dp/9._dp*mono(56) - 74._dp/9._dp*mono(57) + 16._dp/3._dp*mono(58) - 4._dp/3._dp* &
     & mono(59))) + g2eval(4)*(-48*mono(2) + 68._dp/3._dp*mono(3) + 24*mono(14) - 557._dp/12._dp*mono(15) - 97._dp/ &
     & 12._dp*mono(16) + 833._dp/18._dp*mono(17) - 68._dp/3._dp*mono(18) + 13._dp/12._dp*mono(28) - 334._dp/3._dp* &
     & mono(29) + 483._dp/2._dp*mono(30) - 6931._dp/36._dp*mono(31) + 847._dp/18._dp*mono(32) - 997._dp/12._dp* &
     & mono(42) + 655._dp/3._dp*mono(43) - 1427._dp/6._dp*mono(44) + 1211._dp/12._dp*mono(45) - 13*mono(46) + &
     &  163._dp/9._dp*mono(56) - 275._dp/4._dp*mono(57) + 715._dp/12._dp*mono(58) - 107._dp/6._dp*mono(59) + 4._dp/ &
     & 3._dp*mono(60) - 52._dp/9._dp*mono(69) + 74._dp/9._dp*mono(70) - 16._dp/3._dp*mono(71) + 4._dp/3._dp* &
     & mono(72)) + logeval(6)*(-24*mono(1) + 48*mono(2) - 68._dp/3._dp*mono(3) + 25*mono(14) - 134*mono(15) + &
     &  443._dp/2._dp*mono(16) - 767._dp/6._dp*mono(17) + 68._dp/3._dp*mono(18) + 61._dp/12._dp*mono(28) - 124._dp/ &
     & 3._dp*mono(29) + 467._dp/4._dp*mono(30) - 923._dp/9._dp*mono(31) + 69._dp/2._dp*mono(32) - 937._dp/12._dp* &
     & mono(42) + 3869._dp/12._dp*mono(43) - 5665._dp/12._dp*mono(44) + 10867._dp/36._dp*mono(45) - 607._dp/9._dp* &
     & mono(46) + 181._dp/9._dp*mono(56) - 297._dp/4._dp*mono(57) + 251._dp/3._dp*mono(58) - 1283._dp/36._dp* &
     & mono(59) + 43._dp/9._dp*mono(60) - 52._dp/9._dp*mono(69) + 74._dp/9._dp*mono(70) - 16._dp/3._dp*mono(71) + &
     &  4._dp/3._dp*mono(72)))) + inv(4)*(Ca_col*(inv(2)*((-8*g3eval(19) + 4*g3eval(20))*inv(9)*mono(2) + logeval(5)*(-8* &
     & g2eval(4)*mono(1) - 4*g2eval(5)*inv(9)*mono(2) + g2eval(4)*(16*mono(2) - 8*mono(3) + 9*mono(14) - 95._dp/ &
     & 2._dp*mono(15) + 257._dp/4._dp*mono(16) - 317._dp/12._dp*mono(17) + 9._dp/2._dp*mono(28) - 57*mono(29) + &
     &  381._dp/4._dp*mono(30) - 641._dp/12._dp*mono(31) + 8*mono(32) - 109._dp/4._dp*mono(42) + 153._dp/4._dp* &
     & mono(43) - 12*mono(44) - 3*mono(45) - 185._dp/12._dp*mono(56) + 95._dp/4._dp*mono(57) - 11*mono(58) - 2._dp/ &
     & 3._dp*mono(69)) + g2eval(5)*inv(9)*(8*mono(3) - 4*mono(4) - 16*mono(14) + 50*mono(15) - 433._dp/12._dp* &
     & mono(16) - 69._dp/4._dp*mono(17) + 24*mono(18) - 4*mono(19) + 233._dp/3._dp*mono(28) - 722._dp/3._dp* &
     & mono(29) + 2183._dp/6._dp*mono(30) - 713._dp/2._dp*mono(31) + 429._dp/2._dp*mono(32) - 127._dp/2._dp* &
     & mono(33) + 8*mono(34) + 923._dp/3._dp*mono(42) - 3230._dp/3._dp*mono(43) + 18833._dp/12._dp*mono(44) - &
     &  4853._dp/4._dp*mono(45) + 2099._dp/4._dp*mono(46) - 453._dp/4._dp*mono(47) + 8*mono(48) + 180*mono(56) - 594* &
     & mono(57) + 2401._dp/3._dp*mono(58) - 527*mono(59) + 168*mono(60) - 62._dp/3._dp*mono(61) + 34._dp/3._dp* &
     & mono(69) - 4._dp/3._dp*mono(70) - 107._dp/6._dp*mono(71) + 46._dp/3._dp*mono(72) - 55._dp/12._dp*mono(73) + &
     &  5._dp/12._dp*mono(74) + 40._dp/3._dp*mono(83) - 100._dp/3._dp*mono(84) + 106._dp/3._dp*mono(85) - 59._dp/ &
     & 3._dp*mono(86) + 17._dp/3._dp*mono(87) - 2._dp/3._dp*mono(88))) + inv(9)*(8*g3eval(18)*mono(3) + g3eval(18)*(- &
     & 16*mono(4) + 8*mono(5) + 24*mono(15) - 86*mono(16) + 100*mono(17) - 38*mono(18) - 2._dp/3._dp*mono(19) - 40* &
     & mono(28) + 70*mono(29) - 34*mono(30) + 31._dp/3._dp*mono(31) - 34._dp/3._dp*mono(32) + 29._dp/3._dp*mono(33) - &
     &  8*mono(34) - 172*mono(42) + 518*mono(43) - 627*mono(44) + 1240._dp/3._dp*mono(45) - 553._dp/3._dp*mono(46) + &
     &  160._dp/3._dp*mono(47) - 8*mono(48) - 52*mono(56) + 162*mono(57) - 602._dp/3._dp*mono(58) + 105*mono(59) - &
     &  24*mono(60) + 3*mono(61) + 136._dp/3._dp*mono(69) - 442._dp/3._dp*mono(70) + 473._dp/3._dp*mono(71) - 70* &
     & mono(72) + 11*mono(73) - 8._dp/3._dp*mono(83) + 8._dp/3._dp*mono(84) - 2._dp/3._dp*mono(85)) + g3eval(19)*(16* &
     & mono(3) - 8*mono(4) - 32*mono(14) + 100*mono(15) - 433._dp/6._dp*mono(16) - 69._dp/2._dp*mono(17) + 48* &
     & mono(18) - 8*mono(19) + 466._dp/3._dp*mono(28) - 1444._dp/3._dp*mono(29) + 2183._dp/3._dp*mono(30) - 713* &
     & mono(31) + 429*mono(32) - 127*mono(33) + 16*mono(34) + 1846._dp/3._dp*mono(42) - 6460._dp/3._dp*mono(43) + &
     &  18833._dp/6._dp*mono(44) - 4853._dp/2._dp*mono(45) + 2099._dp/2._dp*mono(46) - 453._dp/2._dp*mono(47) + 16* &
     & mono(48) + 360*mono(56) - 1188*mono(57) + 4802._dp/3._dp*mono(58) - 1054*mono(59) + 336*mono(60) - 124._dp/ &
     & 3._dp*mono(61) + 68._dp/3._dp*mono(69) - 8._dp/3._dp*mono(70) - 107._dp/3._dp*mono(71) + 92._dp/3._dp* &
     & mono(72) - 55._dp/6._dp*mono(73) + 5._dp/6._dp*mono(74) + 80._dp/3._dp*mono(83) - 200._dp/3._dp*mono(84) + &
     &  212._dp/3._dp*mono(85) - 118._dp/3._dp*mono(86) + 34._dp/3._dp*mono(87) - 4._dp/3._dp*mono(88)) + g3eval(20)* &
     & (-8*mono(3) + 4*mono(4) + 16*mono(14) - 50*mono(15) + 433._dp/12._dp*mono(16) + 69._dp/4._dp*mono(17) - 24* &
     & mono(18) + 4*mono(19) - 233._dp/3._dp*mono(28) + 722._dp/3._dp*mono(29) - 2183._dp/6._dp*mono(30) + 713._dp/ &
     & 2._dp*mono(31) - 429._dp/2._dp*mono(32) + 127._dp/2._dp*mono(33) - 8*mono(34) - 923._dp/3._dp*mono(42) + &
     &  3230._dp/3._dp*mono(43) - 18833._dp/12._dp*mono(44) + 4853._dp/4._dp*mono(45) - 2099._dp/4._dp*mono(46) + &
     &  453._dp/4._dp*mono(47) - 8*mono(48) - 180*mono(56) + 594*mono(57) - 2401._dp/3._dp*mono(58) + 527*mono(59) - &
     &  168*mono(60) + 62._dp/3._dp*mono(61) - 34._dp/3._dp*mono(69) + 4._dp/3._dp*mono(70) + 107._dp/6._dp* &
     & mono(71) - 46._dp/3._dp*mono(72) + 55._dp/12._dp*mono(73) - 5._dp/12._dp*mono(74) - 40._dp/3._dp*mono(83) + &
     &  100._dp/3._dp*mono(84) - 106._dp/3._dp*mono(85) + 59._dp/3._dp*mono(86) - 17._dp/3._dp*mono(87) + 2._dp/ &
     & 3._dp*mono(88))) + logeval(6)*(8*g2eval(4)*mono(1) + 4*g2eval(5)*inv(9)*mono(2) + g2eval(4)*(-16*mono(2) + 8* &
     & mono(3) - 9*mono(14) + 175._dp/2._dp*mono(15) - 561._dp/4._dp*mono(16) + 255._dp/4._dp*mono(17) + 71._dp/ &
     & 2._dp*mono(28) + 25*mono(29) - 541._dp/4._dp*mono(30) + 363._dp/4._dp*mono(31) - 8*mono(32) + 285._dp/4._dp* &
     & mono(42) - 441._dp/4._dp*mono(43) + 48*mono(44) + 3*mono(45) + 83._dp/4._dp*mono(56) - 95._dp/4._dp*mono(57) + &
     &  11*mono(58) + 2*mono(69)) + g2eval(5)*inv(9)*(-8*mono(3) + 4*mono(4) + 16*mono(14) - 50*mono(15) + 433._dp/ &
     & 12._dp*mono(16) + 69._dp/4._dp*mono(17) - 24*mono(18) + 4*mono(19) - 233._dp/3._dp*mono(28) + 722._dp/3._dp* &
     & mono(29) - 2183._dp/6._dp*mono(30) + 713._dp/2._dp*mono(31) - 429._dp/2._dp*mono(32) + 127._dp/2._dp* &
     & mono(33) - 8*mono(34) - 923._dp/3._dp*mono(42) + 3230._dp/3._dp*mono(43) - 18833._dp/12._dp*mono(44) + &
     &  4853._dp/4._dp*mono(45) - 2099._dp/4._dp*mono(46) + 453._dp/4._dp*mono(47) - 8*mono(48) - 180*mono(56) + 594* &
     & mono(57) - 2401._dp/3._dp*mono(58) + 527*mono(59) - 168*mono(60) + 62._dp/3._dp*mono(61) - 34._dp/3._dp* &
     & mono(69) + 4._dp/3._dp*mono(70) + 107._dp/6._dp*mono(71) - 46._dp/3._dp*mono(72) + 55._dp/12._dp*mono(73) - &
     &  5._dp/12._dp*mono(74) - 40._dp/3._dp*mono(83) + 100._dp/3._dp*mono(84) - 106._dp/3._dp*mono(85) + 59._dp/ &
     & 3._dp*mono(86) - 17._dp/3._dp*mono(87) + 2._dp/3._dp*mono(88)))) + inv(8)*(64*g3eval(10)*inv(9)*mono(2) + &
     &  inv(2)*((32*zeta2 + 48*g3eval(5))*inv(9)*mono(2) + logeval(6)**2*(24 - 72*mono(1) + 78*mono(2) - 36*mono(3) + &
     &  6*mono(4) + 41._dp/2._dp*mono(14) + 30*mono(15) - 1655._dp/8._dp*mono(16) + 2121._dp/8._dp*mono(17) - &
     &  1065._dp/8._dp*mono(18) + 195._dp/8._dp*mono(19) + 529._dp/6._dp*mono(28) - 979._dp/6._dp*mono(29) - 481._dp/ &
     & 12._dp*mono(30) + 3653._dp/12._dp*mono(31) - 3347._dp/12._dp*mono(32) + 1187._dp/12._dp*mono(33) - 8* &
     & mono(34) + 155*mono(42) - 1051._dp/2._dp*mono(43) + 18001._dp/24._dp*mono(44) - 4121._dp/8._dp*mono(45) + &
     &  1017._dp/8._dp*mono(46) + 523._dp/24._dp*mono(47) - 8*mono(48) + 38*mono(56) - 215._dp/2._dp*mono(57) + &
     &  391._dp/2._dp*mono(58) - 435._dp/2._dp*mono(59) + 255._dp/2._dp*mono(60) - 28*mono(61) + 20._dp/3._dp* &
     & mono(69) - 43._dp/6._dp*mono(70) + 143._dp/12._dp*mono(71) - 235._dp/12._dp*mono(72) + 253._dp/12._dp* &
     & mono(73) - 91._dp/12._dp*mono(74) + 5._dp/3._dp*mono(85) - 1._dp/2._dp*mono(86) + 1._dp/2._dp*mono(87) - &
     &  1._dp/3._dp*mono(88)) + logeval(5)*(logeval(6)*(-48 + 144*mono(1) - 156*mono(2) + 72*mono(3) - 12*mono(4) - &
     &  41*mono(14) + 44*mono(15) + 391._dp/4._dp*mono(16) - 737._dp/4._dp*mono(17) + 421._dp/4._dp*mono(18) - &
     &  87._dp/4._dp*mono(19) - 49._dp/3._dp*mono(28) - 389._dp/3._dp*mono(29) + 3193._dp/6._dp*mono(30) - 1495._dp/ &
     & 2._dp*mono(31) + 1017._dp/2._dp*mono(32) - 329._dp/2._dp*mono(33) + 16*mono(34) - 134*mono(42) + 419* &
     & mono(43) - 6481._dp/12._dp*mono(44) + 1193._dp/4._dp*mono(45) + 15._dp/4._dp*mono(46) - 273._dp/4._dp* &
     & mono(47) + 16*mono(48) - 164._dp/3._dp*mono(56) + 413._dp/3._dp*mono(57) - 581._dp/3._dp*mono(58) + 521._dp/ &
     & 3._dp*mono(59) - 257._dp/3._dp*mono(60) + 44._dp/3._dp*mono(61) - 8*mono(69) + 9*mono(70) - 103._dp/6._dp* &
     & mono(71) + 151._dp/6._dp*mono(72) - 115._dp/6._dp*mono(73) + 29._dp/6._dp*mono(74) - 2*mono(85) + mono(86) - &
     &  mono(87) + 2._dp/3._dp*mono(88)) + inv(9)*logeval(5)*(-62*mono(3)*mono(14) + 183*mono(4)*mono(14) - 1181._dp/ &
     & 6._dp*mono(5)*mono(14) + 1087._dp/12._dp*mono(6)*mono(14) - 181._dp/12._dp*mono(7)*mono(14) + mono(14)*(-8* &
     & mono(14) - 214*mono(15) + 868*mono(16) - 8483._dp/6._dp*mono(17) + 7429._dp/6._dp*mono(18) - 3745._dp/6._dp* &
     & mono(19) + 2047._dp/12._dp*mono(20) - 181._dp/12._dp*mono(21) - 4*mono(22) - 228*mono(28) + 734*mono(29) - &
     &  920*mono(30) + 1510._dp/3._dp*mono(31) - 731._dp/12._dp*mono(32) - 565._dp/12._dp*mono(33) + 71._dp/12._dp* &
     & mono(34) + 169._dp/12._dp*mono(35) - 8*mono(36) - 116*mono(42) + 382*mono(43) - 1732._dp/3._dp*mono(44) + &
     &  1381._dp/3._dp*mono(45) - 2089._dp/12._dp*mono(46) + 187._dp/12._dp*mono(47) - 121._dp/12._dp*mono(48) + &
     &  163._dp/12._dp*mono(49) - 4*mono(50) + 104._dp/3._dp*mono(56) - 526._dp/3._dp*mono(57) + 788._dp/3._dp* &
     & mono(58) - 162*mono(59) + 117._dp/4._dp*mono(60) + 17._dp/12._dp*mono(61) + 4._dp/3._dp*mono(62) - 1._dp/ &
     & 3._dp*mono(63) - 16._dp/3._dp*mono(69) + 20._dp/3._dp*mono(70) + 32._dp/3._dp*mono(71) - 287._dp/6._dp* &
     & mono(72) + 611._dp/12._dp*mono(73) - 87._dp/4._dp*mono(74) + 19._dp/6._dp*mono(75) - 1._dp/6._dp*mono(76) - &
     &  4._dp/3._dp*mono(85) - 2._dp/3._dp*mono(86) + 11._dp/3._dp*mono(87) - 23._dp/6._dp*mono(88) + 11._dp/6._dp* &
     & mono(89) - 1._dp/3._dp*mono(90)))) + inv(9)*(zeta2*(-64*mono(3) + 8*mono(4) + 56*mono(5) - 40*mono(6) + 8* &
     & mono(7) + 128*mono(14) - 368*mono(15) + 537*mono(16) - 844*mono(17) + 4609._dp/4._dp*mono(18) - 3567._dp/ &
     & 4._dp*mono(19) + 1311._dp/4._dp*mono(20) - 165._dp/4._dp*mono(21) + 1092*mono(28) - 5248*mono(29) + 32339._dp/ &
     & 3._dp*mono(30) - 37544._dp/3._dp*mono(31) + 110045._dp/12._dp*mono(32) - 17969._dp/4._dp*mono(33) + 5897._dp/ &
     & 4._dp*mono(34) - 1115._dp/4._dp*mono(35) + 16*mono(36) + 1484._dp/3._dp*mono(42) - 9748._dp/3._dp*mono(43) + &
     &  8385*mono(44) - 34780._dp/3._dp*mono(45) + 114715._dp/12._dp*mono(46) - 19771._dp/4._dp*mono(47) + 6615._dp/ &
     & 4._dp*mono(48) - 1385._dp/4._dp*mono(49) + 32*mono(50) - 1352*mono(56) + 6104*mono(57) - 35635._dp/3._dp* &
     & mono(58) + 37708._dp/3._dp*mono(59) - 91327._dp/12._dp*mono(60) + 10095._dp/4._dp*mono(61) - 1435._dp/4._dp* &
     & mono(62) - 107._dp/4._dp*mono(63) + 16*mono(64) - 648*mono(69) + 2976*mono(70) - 18994._dp/3._dp*mono(71) + &
     &  23704._dp/3._dp*mono(72) - 37157._dp/6._dp*mono(73) + 6099._dp/2._dp*mono(74) - 1785._dp/2._dp*mono(75) + &
     &  249._dp/2._dp*mono(76) - 64._dp/3._dp*mono(83) + 116._dp/3._dp*mono(84) - 188*mono(85) + 1796._dp/3._dp* &
     & mono(86) - 5341._dp/6._dp*mono(87) + 1327._dp/2._dp*mono(88) - 485._dp/2._dp*mono(89) + 69._dp/2._dp* &
     & mono(90) - 16._dp/3._dp*mono(99) + 16._dp/3._dp*mono(100) - 4._dp/3._dp*mono(101)) + g3eval(5)*(-144*mono(3) + &
     &  156*mono(4) - 72*mono(5) + 12*mono(6) + 192*mono(14) - 768*mono(15) + 1289*mono(16) - 1108*mono(17) + &
     &  1673._dp/4._dp*mono(18) + 153._dp/4._dp*mono(19) - 325._dp/4._dp*mono(20) + 79._dp/4._dp*mono(21) + 180* &
     & mono(28) - 440*mono(29) + 103._dp/3._dp*mono(30) + 3128._dp/3._dp*mono(31) - 19835._dp/12._dp*mono(32) + &
     &  5111._dp/4._dp*mono(33) - 2251._dp/4._dp*mono(34) + 521._dp/4._dp*mono(35) - 8*mono(36) - 356._dp/3._dp* &
     & mono(42) + 3340._dp/3._dp*mono(43) - 3401*mono(44) + 15916._dp/3._dp*mono(45) - 58507._dp/12._dp*mono(46) + &
     &  11163._dp/4._dp*mono(47) - 3999._dp/4._dp*mono(48) + 833._dp/4._dp*mono(49) - 16*mono(50) + 64*mono(56) - 80* &
     & mono(57) - 485._dp/3._dp*mono(58) + 2036._dp/3._dp*mono(59) - 12833._dp/12._dp*mono(60) + 3697._dp/4._dp* &
     & mono(61) - 1757._dp/4._dp*mono(62) + 419._dp/4._dp*mono(63) - 8*mono(64) + 64*mono(69) - 136*mono(70) + &
     &  436._dp/3._dp*mono(71) - 232._dp/3._dp*mono(72) - 53._dp/3._dp*mono(73) + 64*mono(74) - 36*mono(75) + 7* &
     & mono(76) + 64._dp/3._dp*mono(83) - 116._dp/3._dp*mono(84) + 38*mono(85) - 68._dp/3._dp*mono(86) + 38._dp/ &
     & 3._dp*mono(87) - 5*mono(88) + mono(89) + 16._dp/3._dp*mono(99) - 16._dp/3._dp*mono(100) + 4._dp/3._dp* &
     & mono(101)))) + g3eval(10)*inv(9)*(-128*mono(3) + 80*mono(4) - 16*mono(5) + 256*mono(14) - 792*mono(15) + &
     &  2689._dp/3._dp*mono(16) - 351*mono(17) - 1091._dp/12._dp*mono(18) + 213._dp/2._dp*mono(19) - 311._dp/12._dp* &
     & mono(20) - 644._dp/3._dp*mono(28) + 2900._dp/3._dp*mono(29) - 6305._dp/3._dp*mono(30) + 8087._dp/3._dp* &
     & mono(31) - 25081._dp/12._dp*mono(32) + 1901._dp/2._dp*mono(33) - 2729._dp/12._dp*mono(34) + 16*mono(35) - &
     &  4492._dp/3._dp*mono(42) + 17680._dp/3._dp*mono(43) - 30109._dp/3._dp*mono(44) + 28783._dp/3._dp*mono(45) - &
     &  67247._dp/12._dp*mono(46) + 4055._dp/2._dp*mono(47) - 5035._dp/12._dp*mono(48) + 32*mono(49) - 736*mono(56) + &
     &  2824*mono(57) - 14519._dp/3._dp*mono(58) + 4843*mono(59) - 36893._dp/12._dp*mono(60) + 2445._dp/2._dp* &
     & mono(61) - 3185._dp/12._dp*mono(62) + 16*mono(63) + 8._dp/3._dp*mono(69) + 232._dp/3._dp*mono(70) - 1280._dp/ &
     & 3._dp*mono(71) + 2434._dp/3._dp*mono(72) - 1447._dp/2._dp*mono(73) + 306*mono(74) - 313._dp/6._dp*mono(75) - &
     &  32*mono(83) + 108*mono(84) - 412._dp/3._dp*mono(85) + 100*mono(86) - 383._dp/6._dp*mono(87) + 29*mono(88) - &
     &  29._dp/6._dp*mono(89) - 8*mono(99) + 16*mono(100) - 10*mono(101) + 2*mono(102)))) + logeval(1)*(Ca_col*inv(8)* &
     & logeval(1)*(48 - 96*mono(1) + 60*mono(2) - 12*mono(3) + 680._dp/3._dp*mono(14) - 608*mono(15) + 1796._dp/ &
     & 3._dp*mono(16) - 1029._dp/4._dp*mono(17) + 907._dp/24._dp*mono(18) + 130*mono(28) - 440*mono(29) + 7103._dp/ &
     & 12._dp*mono(30) - 1204._dp/3._dp*mono(31) + 1427._dp/12._dp*mono(32) - 8*mono(33) - 331._dp/2._dp*mono(42) + &
     &  873._dp/2._dp*mono(43) - 3257._dp/8._dp*mono(44) + 455._dp/4._dp*mono(45) + 141._dp/8._dp*mono(46) - 8* &
     & mono(47) - 509._dp/6._dp*mono(56) + 473._dp/2._dp*mono(57) - 1745._dp/6._dp*mono(58) + 181*mono(59) - 151._dp/ &
     & 3._dp*mono(60) - 539._dp/24._dp*mono(71) + 235._dp/6._dp*mono(72) - 113._dp/6._dp*mono(73)) + Ca_col*inv(8)* &
     & (logeval(5)*(-8*inv(9)*mono(1)*mono(14) + 586._dp/3._dp*inv(9)*mono(2)*mono(14) + inv(9)*(-532*mono(3)* &
     & mono(14) + 3317._dp/6._dp*mono(4)*mono(14) - 250*mono(5)*mono(14) + 124._dp/3._dp*mono(6)*mono(14) + mono(14)* &
     & (2032._dp/3._dp*mono(14) - 8092._dp/3._dp*mono(15) + 13792._dp/3._dp*mono(16) - 13342._dp/3._dp*mono(17) + &
     &  8123._dp/3._dp*mono(18) - 1063*mono(19) + 1433._dp/6._dp*mono(20) - 16*mono(21) + 2720._dp/3._dp*mono(28) - &
     &  11768._dp/3._dp*mono(29) + 21377._dp/3._dp*mono(30) - 21323._dp/3._dp*mono(31) + 50935._dp/12._dp*mono(32) - &
     &  3127._dp/2._dp*mono(33) + 4127._dp/12._dp*mono(34) - 32*mono(35) - 284*mono(42) + 1008*mono(43) - 3977._dp/ &
     & 3._dp*mono(44) + 569*mono(45) + 3241._dp/12._dp*mono(46) - 701._dp/2._dp*mono(47) + 1489._dp/12._dp*mono(48) - &
     &  16*mono(49) - 676._dp/3._dp*mono(56) + 2560._dp/3._dp*mono(57) - 4247._dp/3._dp*mono(58) + 3883._dp/3._dp* &
     & mono(59) - 2767._dp/4._dp*mono(60) + 435._dp/2._dp*mono(61) - 419._dp/12._dp*mono(62) + 32*mono(69) - 108* &
     & mono(70) + 245._dp/3._dp*mono(71) + 77*mono(72) - 1705._dp/12._dp*mono(73) + 143._dp/2._dp*mono(74) - 151._dp/ &
     & 12._dp*mono(75) + 8*mono(85) - 16*mono(86) + 10*mono(87) - 2*mono(88)))) + logeval(6)*(-64*inv(9)*mono(2) + &
     &  inv(9)*(128*mono(3) - 80*mono(4) + 16*mono(5) - 256*mono(14) + 776*mono(15) - 1228*mono(16) + 1402*mono(17) - &
     &  1047*mono(18) + 416*mono(19) - 61*mono(20) - 1224*mono(28) + 4676*mono(29) - 7438*mono(30) + 6504*mono(31) - &
     &  7005._dp/2._dp*mono(32) + 1241*mono(33) - 525._dp/2._dp*mono(34) + 16*mono(35) - 392*mono(42) + 2200* &
     & mono(43) - 4591*mono(44) + 4949*mono(45) - 12233._dp/4._dp*mono(46) + 2319._dp/2._dp*mono(47) - 1117._dp/ &
     & 4._dp*mono(48) + 32*mono(49) + 1332*mono(56) - 4928*mono(57) + 7583*mono(58) - 6013*mono(59) + 10097._dp/ &
     & 4._dp*mono(60) - 1019._dp/2._dp*mono(61) + 61._dp/4._dp*mono(62) + 16*mono(63) + 468*mono(69) - 1840* &
     & mono(70) + 3327*mono(71) - 3451*mono(72) + 8521._dp/4._dp*mono(73) - 1495._dp/2._dp*mono(74) + 493._dp/4._dp* &
     & mono(75) - 32*mono(83) + 108*mono(84) - 21*mono(85) - 263*mono(86) + 1413._dp/4._dp*mono(87) - 347._dp/2._dp* &
     & mono(88) + 121._dp/4._dp*mono(89) - 8*mono(99) + 16*mono(100) - 10*mono(101) + 2*mono(102))))))) + Ca_col* &
     & (g3eval(5)*logeval(2)*mono(14)*(-3 - 1._dp/2._dp*mono(14)) + mono(2)*((-7*g4eval(12) + 2*g4eval(27) + 2* &
     & g4eval(30) - 2*g4eval(31))*mono(14) - zeta2*logeval(2)*mono(14)) + zeta2*logeval(2)*mono(14)*(-13._dp/2._dp - &
     &  23._dp/2._dp*mono(14) + 14*mono(15) - 5*mono(16)) + logeval(5)*(2*g3eval(4)*mono(2)*mono(14) + mono(14)*(3* &
     & g3eval(1) + 1._dp/2._dp*g3eval(1)*mono(14)) + mono(1)*(-4*g3eval(4)*mono(14) + 2*g3eval(12)*mono(14) + 2* &
     & g3eval(1)*mono(1)*mono(14) + mono(14)*(-5*g3eval(1) - 1._dp/2._dp*g3eval(1)*mono(14))) + logeval(6)* &
     & (logeval(3)*(-2 + mono(14))*mono(14) + logeval(2)*mono(14)*(3 + 1._dp/2._dp*mono(14)) + mono(1)*(logeval(3)* &
     & (6 - mono(14))*mono(14) + logeval(2)*mono(14)*(-5 - 1._dp/2._dp*mono(14)) + mono(1)*(2*logeval(2)*mono(14) - &
     &  4*logeval(3)*mono(14)))) + logeval(5)*(-1._dp/2._dp*logeval(3)*mono(1)*mono(14) + logeval(3)*mono(14)*(- &
     & 3._dp/4._dp*mono(14) + 5._dp/4._dp*mono(15) - mono(16))) + g3eval(4)*mono(14)*(1 - 4*mono(14) + 5*mono(15) - &
     &  2*mono(16)) + g3eval(12)*mono(14)*(3*mono(14) - 5*mono(15) + 4*mono(16))) + mono(14)*(6*g4eval(1) + 6* &
     & g4eval(2) - 3*g4eval(3) + (g4eval(1) + g4eval(2) - 1._dp/2._dp*g4eval(3) + 4*g4eval(12) + 5._dp/2._dp* &
     & g4eval(27) + 5._dp/2._dp*g4eval(30) - 5._dp/2._dp*g4eval(31) - 3*g4eval(32))*mono(14) + g4eval(32)*(5* &
     & mono(15) - 4*mono(16)) + g4eval(31)*(-1 + 9._dp/2._dp*mono(15) - 4*mono(16)) + g4eval(12)*(-7._dp/2._dp - &
     &  7._dp/2._dp*mono(15) - mono(16)) + g4eval(27)*(1 - 9._dp/2._dp*mono(15) + 4*mono(16)) + g4eval(30)*(1 - &
     &  9._dp/2._dp*mono(15) + 4*mono(16))) + logeval(3)*(g3eval(5)*mono(14)*(1 - 1._dp/2._dp*mono(14)) + mono(2)*(- &
     & 6*zeta2*mono(14) + 2*g3eval(6)*mono(14)) + zeta2*mono(14)*(-3 + mono(15) - 2*mono(16)) + g3eval(6)*mono(14)* &
     & (1 + 5._dp/2._dp*mono(14) - 9._dp/2._dp*mono(15) + 4*mono(16))) + logeval(6)*(mono(14)*(-3*g3eval(1) - 1._dp/ &
     & 2._dp*g3eval(1)*mono(14)) + mono(1)*(-2*g3eval(4)*mono(14) - 2*g3eval(12)*mono(14) - 2*g3eval(1)*mono(1)* &
     & mono(14) + mono(14)*(5*g3eval(1) + 1._dp/2._dp*g3eval(1)*mono(14))) + g3eval(12)*mono(14)*(-3*mono(14) + 5* &
     & mono(15) - 4*mono(16)) + g3eval(4)*mono(14)*(4 + 9*mono(14) - 11*mono(15) + 4*mono(16)) + logeval(6)* &
     & (logeval(2)*mono(14)*(-3._dp/2._dp - 1._dp/4._dp*mono(14)) + mono(1)*(-5*logeval(3)*mono(14) - logeval(2)* &
     & mono(1)*mono(14) + logeval(2)*mono(14)*(5._dp/2._dp + 1._dp/4._dp*mono(14))) + logeval(3)*(4*mono(2)* &
     & mono(14) + mono(14)*(2 + 1._dp/2._dp*mono(14) - 3._dp/2._dp*mono(15) + 2*mono(16))))) + inv(2)*(48*mono(2) - &
     &  212._dp/9._dp*mono(3) + 1._dp/2._dp*mono(14) - 1987._dp/36._dp*mono(15) + 1769._dp/18._dp*mono(16) - &
     &  4915._dp/108._dp*mono(17) + 1._dp/2._dp*mono(28) - 113._dp/36._dp*mono(29) - 35._dp/6._dp*mono(30) + 659._dp/ &
     & 108._dp*mono(31) + logeval(3)*(-128*mono(2) + 184._dp/3._dp*mono(3) - 3._dp/4._dp*mono(14) - 313._dp/6._dp* &
     & mono(15) + 1163._dp/12._dp*mono(16) - 476._dp/9._dp*mono(17) - 3._dp/4._dp*mono(28) - 3._dp/2._dp*mono(29) - &
     &  53._dp/12._dp*mono(30) + 4._dp/9._dp*mono(31)) + mono(1)*(-24 + logeval(3)*(64 + logeval(3)*(-12*inv(9)* &
     & mono(2) + inv(9)*(24*mono(3) - 12*mono(4) - 46*mono(14) + 277._dp/2._dp*mono(15) - 311._dp/2._dp*mono(16) + &
     &  149._dp/2._dp*mono(17) - 77._dp/6._dp*mono(18) - 18*mono(28) + 69._dp/2._dp*mono(29) - 124._dp/3._dp* &
     & mono(30) + 215._dp/6._dp*mono(31) - 41._dp/3._dp*mono(32) - 66*mono(42) + 178*mono(43) - 1079._dp/6._dp* &
     & mono(44) + 238._dp/3._dp*mono(45) - 77._dp/6._dp*mono(46)))))) + inv(8)*(inv(2)*(14*g3eval(12)*mono(1)* &
     & mono(14) + g3eval(12)*(-14*mono(2)*mono(14) + 31._dp/6._dp*mono(3)*mono(14) - 5._dp/12._dp*mono(4)*mono(14) - &
     &  1._dp/12._dp*mono(5)*mono(14) + mono(14)*(-4 - 4*mono(14) + 40*mono(15) - 96*mono(16) + 96*mono(17) - 85._dp/ &
     & 2._dp*mono(18) + 43._dp/6._dp*mono(19) - 2*mono(29) + 2*mono(30) + 35._dp/6._dp*mono(31) - 157._dp/12._dp* &
     & mono(32) + 79._dp/12._dp*mono(33) - mono(45) + mono(46) - 2._dp/3._dp*mono(47))) + logeval(6)*(-64*logeval(3)* &
     & mono(1) + logeval(3)*(192*mono(2) - 208*mono(3) + 96*mono(4) - 16*mono(5) - 4*mono(14) - 50*mono(15) + 138* &
     & mono(16) - 299._dp/2._dp*mono(17) + 353._dp/4._dp*mono(18) - 99._dp/4._dp*mono(19) - 4*mono(28) - 88* &
     & mono(29) + 248*mono(30) - 800._dp/3._dp*mono(31) + 793._dp/6._dp*mono(32) - 157._dp/6._dp*mono(33) - 2* &
     & mono(43) + 2*mono(44) - 157._dp/6._dp*mono(45) + 491._dp/12._dp*mono(46) - 217._dp/12._dp*mono(47) - &
     &  mono(59) + mono(60) - 2._dp/3._dp*mono(61))) + logeval(5)*(32*logeval(3)*mono(1) + logeval(3)*(-96*mono(2) + &
     &  104*mono(3) - 48*mono(4) + 8*mono(5) + 4*mono(14) + 18*mono(15) - 62*mono(16) + 433._dp/6._dp*mono(17) - &
     &  527._dp/12._dp*mono(18) + 149._dp/12._dp*mono(19) + 4*mono(28) + 24*mono(29) - 76*mono(30) + 256._dp/3._dp* &
     & mono(31) - 269._dp/6._dp*mono(32) + 19._dp/2._dp*mono(33) + 2*mono(43) - 2*mono(44) + 61._dp/6._dp*mono(45) - &
     &  167._dp/12._dp*mono(46) + 23._dp/4._dp*mono(47) + mono(59) - mono(60) + 2._dp/3._dp*mono(61)))) + inv(8)* &
     & (27._dp/2._dp*mastsqrt(2)*mono(2)*mono(14)*sqrteval(2) - 17._dp/4._dp*mastsqrt(2)*mono(3)*mono(14)* &
     & sqrteval(2) + 1._dp/2._dp*mastsqrt(2)*mono(4)*mono(14)*sqrteval(2) + mono(14)*(10*mastsqrt(2)*sqrteval(2) + 4* &
     & mastsqrt(2)*mono(14)*sqrteval(2) - 7*mastsqrt(2)*mono(15)*sqrteval(2) + 35._dp/4._dp*mastsqrt(2)*mono(16)* &
     & sqrteval(2) - 43._dp/8._dp*mastsqrt(2)*mono(17)*sqrteval(2) + mastsqrt(2)*mono(18)*sqrteval(2) + mastsqrt(2)* &
     & mono(30)*sqrteval(2) - mastsqrt(2)*mono(31)*sqrteval(2) + 1._dp/2._dp*mastsqrt(2)*mono(32)*sqrteval(2) - &
     &  1._dp/4._dp*mastsqrt(2)*mono(44)*sqrteval(2) + 1._dp/8._dp*mastsqrt(2)*mono(45)*sqrteval(2)) + mono(1)*(19* &
     & mastsqrt(2)*mono(1)*mono(14)*sqrteval(2) - 27._dp/2._dp*mastsqrt(2)*mono(2)*mono(14)*sqrteval(2) + 17._dp/ &
     & 4._dp*mastsqrt(2)*mono(3)*mono(14)*sqrteval(2) - 1._dp/2._dp*mastsqrt(2)*mono(4)*mono(14)*sqrteval(2) + &
     &  mono(14)*(-29*mastsqrt(2)*sqrteval(2) - 4*mastsqrt(2)*mono(14)*sqrteval(2) + 7*mastsqrt(2)*mono(15)* &
     & sqrteval(2) - 35._dp/4._dp*mastsqrt(2)*mono(16)*sqrteval(2) + 43._dp/8._dp*mastsqrt(2)*mono(17)*sqrteval(2) - &
     &  mastsqrt(2)*mono(18)*sqrteval(2) - mastsqrt(2)*mono(30)*sqrteval(2) + mastsqrt(2)*mono(31)*sqrteval(2) - &
     &  1._dp/2._dp*mastsqrt(2)*mono(32)*sqrteval(2) + 1._dp/4._dp*mastsqrt(2)*mono(44)*sqrteval(2) - 1._dp/8._dp* &
     & mastsqrt(2)*mono(45)*sqrteval(2))))) + inv(9)**2*(mono(4)*mono(14)*(-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + &
     &  mastsqrt(4)*sqrteval(3)) + mono(3)*mono(14)*(-1._dp/4._dp*mastsqrt(3)*sqrteval(3) + 1._dp/2._dp*mastsqrt(4)* &
     & sqrteval(3)) + mono(14)*(mono(29)*(8*mastsqrt(3)*sqrteval(3) - 16*mastsqrt(4)*sqrteval(3)) + mono(31)*(3* &
     & mastsqrt(3)*sqrteval(3) - 6*mastsqrt(4)*sqrteval(3)) + mono(14)*(2*mastsqrt(3)*sqrteval(3) - 4*mastsqrt(4)* &
     & sqrteval(3)) + mono(43)*(1._dp/2._dp*mastsqrt(3)*sqrteval(3) - mastsqrt(4)*sqrteval(3)) + mono(16)*(-1._dp/ &
     & 2._dp*mastsqrt(3)*sqrteval(3) + mastsqrt(4)*sqrteval(3)) + mono(32)*(-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + &
     &  mastsqrt(4)*sqrteval(3)) + mono(44)*(-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + mastsqrt(4)*sqrteval(3)) + &
     &  mono(18)*(-(mastsqrt(3)*sqrteval(3)) + 2*mastsqrt(4)*sqrteval(3)) + mono(28)*(-4*mastsqrt(3)*sqrteval(3) + 8* &
     & mastsqrt(4)*sqrteval(3)) + mono(15)*(-9._dp/2._dp*mastsqrt(3)*sqrteval(3) + 9*mastsqrt(4)*sqrteval(3)) + &
     &  mono(30)*(-7*mastsqrt(3)*sqrteval(3) + 14*mastsqrt(4)*sqrteval(3)) + mono(17)*(21._dp/8._dp*mastsqrt(3)* &
     & sqrteval(3) - 21._dp/4._dp*mastsqrt(4)*sqrteval(3)) + mono(45)*(1._dp/8._dp*mastsqrt(3)*sqrteval(3) - 1._dp/ &
     & 4._dp*mastsqrt(4)*sqrteval(3)))) + mono(1)*(5*zeta2*logeval(2)*mono(14) + g3eval(5)*logeval(2)*mono(14)*(5 + &
     &  1._dp/2._dp*mono(14)) + mono(14)*(-10*g4eval(1) - 10*g4eval(2) + 5*g4eval(3) + 10*g4eval(12) - g4eval(27) - &
     &  g4eval(30) + g4eval(31) - 2*g4eval(32) + (-g4eval(1) - g4eval(2) + 1._dp/2._dp*g4eval(3))*mono(14)) + &
     &  mono(1)*((4*g4eval(1) + 4*g4eval(2) - 2*g4eval(3))*mono(14) - 2*g3eval(5)*logeval(2)*mono(14) + 2*g3eval(5)* &
     & logeval(3)*mono(14)) + logeval(3)*(8*zeta2*mono(14) - g3eval(6)*mono(14) + g3eval(5)*mono(14)*(-3 + 1._dp/ &
     & 2._dp*mono(14))) + inv(9)**2*(mono(4)*mono(14)*(1._dp/2._dp*mastsqrt(3)*sqrteval(3) - mastsqrt(4)* &
     & sqrteval(3)) + mono(3)*mono(14)*(1._dp/4._dp*mastsqrt(3)*sqrteval(3) - 1._dp/2._dp*mastsqrt(4)*sqrteval(3)) + &
     &  mono(14)*(mono(30)*(7*mastsqrt(3)*sqrteval(3) - 14*mastsqrt(4)*sqrteval(3)) + mono(15)*(9._dp/2._dp* &
     & mastsqrt(3)*sqrteval(3) - 9*mastsqrt(4)*sqrteval(3)) + mono(28)*(4*mastsqrt(3)*sqrteval(3) - 8*mastsqrt(4)* &
     & sqrteval(3)) + mono(18)*(mastsqrt(3)*sqrteval(3) - 2*mastsqrt(4)*sqrteval(3)) + mono(16)*(1._dp/2._dp* &
     & mastsqrt(3)*sqrteval(3) - mastsqrt(4)*sqrteval(3)) + mono(32)*(1._dp/2._dp*mastsqrt(3)*sqrteval(3) - &
     &  mastsqrt(4)*sqrteval(3)) + mono(44)*(1._dp/2._dp*mastsqrt(3)*sqrteval(3) - mastsqrt(4)*sqrteval(3)) + &
     &  mono(43)*(-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + mastsqrt(4)*sqrteval(3)) + mono(14)*(-2*mastsqrt(3)* &
     & sqrteval(3) + 4*mastsqrt(4)*sqrteval(3)) + mono(31)*(-3*mastsqrt(3)*sqrteval(3) + 6*mastsqrt(4)*sqrteval(3)) + &
     &  mono(29)*(-8*mastsqrt(3)*sqrteval(3) + 16*mastsqrt(4)*sqrteval(3)) + mono(45)*(-1._dp/8._dp*mastsqrt(3)* &
     & sqrteval(3) + 1._dp/4._dp*mastsqrt(4)*sqrteval(3)) + mono(17)*(-21._dp/8._dp*mastsqrt(3)*sqrteval(3) + 21._dp/ &
     & 4._dp*mastsqrt(4)*sqrteval(3))))))))

    c3_g_nnlo_C(3,:) = LL*(LL*inv(4)*(nn_h*(1._dp/6._dp - 1._dp/3._dp*mono(1) + 1._dp/3._dp*mono(2)) + Ca_col*(logeval(1)*(5._dp/2._dp - 2* &
     & mono(1)) + logeval(3)*(1._dp/2._dp - mono(1) + mono(2)) + inv(2)*mono(1)*(-7._dp/2._dp + 23._dp/4._dp* &
     & mono(1) - 31._dp/12._dp*mono(2)))) + inv(4)*(nn_h*logeval(3)*(-1._dp/3._dp + 2._dp/3._dp*mono(1) - 2._dp/3._dp* &
     & mono(2)) + Ca_col*(g3eval(4)*(-5 + 6*mono(1) - 2*mono(2)) + logeval(3)*(logeval(6)*(-2 + 4*mono(1) - 4*mono(2)) + &
     &  logeval(3)*(-3._dp/2._dp + 3*mono(1) - 3*mono(2)) + logeval(5)*(1 - 2*mono(1) + 2*mono(2))) + logeval(1)* &
     & (logeval(2)*(5 - 6*mono(1) + 2*mono(2)) + logeval(3)*(2 - 4*mono(1) + 4*mono(2)))) + inv(4)*(nn_h*mono(1)*(- &
     & 2._dp/3._dp*mono(14) + 2._dp/3._dp*mono(1)*mono(14)) + Ca_col*(g3eval(5)*(-10 + 8*mono(1) - 2*mono(14)) + &
     &  logeval(6)**2*(-5 + 4*mono(1) - mono(14)) + g3eval(10)*(10 - 8*mono(1) + 2*mono(14)) + logeval(5)*logeval(6)* &
     & (10 - 8*mono(1) + 2*mono(14)) + logeval(1)*(logeval(6)*(-8*mono(14) + 8*mono(1)*mono(14)) + logeval(1)*(3._dp/ &
     & 2._dp - mono(1) + 11._dp/2._dp*mono(14) - 5*mono(15)) + logeval(5)*(-5 + 4*mono(1) + 3*mono(14) - 4* &
     & mono(15))) + inv(2)*(1._dp/2._dp + 37._dp/3._dp*mono(1) - 143._dp/6._dp*mono(2) + 109._dp/9._dp*mono(3) + &
     &  1._dp/2._dp*mono(14) - 2*mono(15) + 29._dp/6._dp*mono(16) + logeval(3)*mono(1)*(12 - 19*mono(1) + 25._dp/ &
     & 3._dp*mono(2) + 16*mono(14) - 27*mono(15) + 37._dp/3._dp*mono(16)) - 20._dp/9._dp*mono(17))) + inv(4)*(nn_h* &
     & (logeval(6)*(mono(14)*(-2._dp/3._dp + 2._dp/3._dp*mono(15)) + mono(1)*(-4._dp/3._dp*mono(1)*mono(14) + &
     &  mono(14)*(2 - 2._dp/3._dp*mono(15)))) + logeval(1)*(mono(14)*(2._dp/3._dp - 2._dp/3._dp*mono(15)) + mono(1)* &
     & (4._dp/3._dp*mono(1)*mono(14) + mono(14)*(-2 + 2._dp/3._dp*mono(15)))) + logeval(5)*(-1._dp/3._dp + 2._dp/ &
     & 3._dp*mono(1) - 2._dp/3._dp*mono(2) - 2._dp/3._dp*mono(15) - 1._dp/3._dp*mono(28)) + g2eval(4)*(1._dp/3._dp - &
     &  2._dp/3._dp*mono(1) + 2._dp/3._dp*mono(2) + 2._dp/3._dp*mono(15) + 1._dp/3._dp*mono(28))) + Ca_col*zeta2*(2 - 8* &
     & mono(15) - 6*mono(28) - 4*mono(29) + mono(1)*(-2 + 8*mono(15) + 6*mono(28) + 4*mono(29))) + Ca_col*(g3eval(15)*(- &
     & 2 + 4*mono(1) - 4*mono(2) - 4*mono(15) - 2*mono(28)) + g3eval(16)*(2 - 4*mono(1) + 4*mono(2) + 4*mono(15) + 2* &
     & mono(28)) + g3eval(18)*(2 - 4*mono(1) + 4*mono(2) + 4*mono(15) + 2*mono(28)) + g2eval(4)*(logeval(5)*(-2 + 4* &
     & mono(1) - 4*mono(2) - 4*mono(15) - 2*mono(28)) + logeval(6)*(2 - 4*mono(1) + 4*mono(2) + 4*mono(15) + 2* &
     & mono(28))) + g3eval(6)*(-12 + 12*mono(1) - 4*mono(2) - 20*mono(14) + 12*mono(15) - 12*mono(28) + 8*mono(29)) + &
     &  logeval(1)*(-71._dp/6._dp + 56._dp/3._dp*mono(1) - 22._dp/3._dp*mono(2) - 109._dp/3._dp*mono(14) + 212._dp/ &
     & 3._dp*mono(15) - 106._dp/3._dp*mono(16) - 85._dp/6._dp*mono(28) + 94._dp/3._dp*mono(29) - 53._dp/3._dp* &
     & mono(30)) + inv(2)*(g2eval(4)*(-31._dp/3._dp*mono(2)*mono(14) + mono(14)*(-14 - 5*mono(14) + 7._dp/3._dp* &
     & mono(15) - 4._dp/3._dp*mono(28)) + mono(1)*(-14 + 23*mono(1) - 31._dp/3._dp*mono(2) + 18*mono(14) + 7._dp/ &
     & 3._dp*mono(15) - 4._dp/3._dp*mono(28))) + logeval(6)*(46*mono(1)*mono(14) - 54*mono(2)*mono(14) + 62._dp/ &
     & 3._dp*mono(3)*mono(14) + mono(14)*(-14 - 5*mono(14) + 15*mono(15) - 23*mono(16) + 31._dp/3._dp*mono(17) - &
     &  4._dp/3._dp*mono(28))) + logeval(5)*(7*mono(1) - 23._dp/2._dp*mono(2) + 31._dp/6._dp*mono(3) + 14*mono(14) - &
     &  32*mono(15) + 31*mono(16) - 31._dp/3._dp*mono(17) + 5*mono(28) - 8*mono(29) + 23._dp/2._dp*mono(30) - 31._dp/ &
     & 6._dp*mono(31) + 4._dp/3._dp*mono(42)))))))) + inv(4)*(nn_h*logeval(3)*logeval(5)*(1._dp/3._dp - 2._dp/3._dp* &
     & mono(1) + 2._dp/3._dp*mono(2)) + Ca_col*(g4eval(28)*(-2 + 4*mono(1) - 4*mono(2)) + g3eval(6)*logeval(2)*(-10 + 12* &
     & mono(1) - 4*mono(2)) + g4eval(8)*(-5 + 6*mono(1) - 2*mono(2)) + g4eval(10)*(10 - 12*mono(1) + 4*mono(2)) + &
     &  g4eval(17)*(10 - 12*mono(1) + 4*mono(2)) + logeval(1)*(logeval(2)**2*(-5._dp/2._dp + 3*mono(1) - mono(2)) + &
     &  logeval(1)*logeval(3)*(1 - 2*mono(1) + 2*mono(2)) + logeval(3)**2*(-11._dp/4._dp + 11._dp/2._dp*mono(1) - &
     &  11._dp/2._dp*mono(2))) + logeval(3)**2*(logeval(5)*(-1._dp/2._dp + mono(1) - mono(2)) + logeval(6)*(2 - 4* &
     & mono(1) + 4*mono(2)) + logeval(3)*(13._dp/12._dp - 13._dp/6._dp*mono(1) + 13._dp/6._dp*mono(2))) + inv(2)* &
     & inv(8)*logeval(1)*logeval(2)*(8*inv(9)*mono(2) + inv(9)*(-28*mono(3) + 38*mono(4) - 25*mono(5) + 8*mono(6) - &
     &  mono(7) + 32*mono(14) - 152*mono(15) + 916._dp/3._dp*mono(16) - 1042._dp/3._dp*mono(17) + 718._dp/3._dp* &
     & mono(18) - 302._dp/3._dp*mono(19) + 74._dp/3._dp*mono(20) - 8._dp/3._dp*mono(21) + 64._dp/3._dp*mono(28) - &
     &  416._dp/3._dp*mono(29) + 300*mono(30) - 1006._dp/3._dp*mono(31) + 224*mono(32) - 95*mono(33) + 70._dp/3._dp* &
     & mono(34) - 7._dp/3._dp*mono(35) + 16._dp/3._dp*mono(44) - 88._dp/3._dp*mono(45) + 124._dp/3._dp*mono(46) - &
     &  74._dp/3._dp*mono(47) + 20._dp/3._dp*mono(48) - 2._dp/3._dp*mono(49))) + g3eval(4)*(logeval(2)*(5 - 6* &
     & mono(1) + 2*mono(2)) + inv(2)*inv(8)*(-8*inv(9)*mono(2) + inv(9)*(28*mono(3) - 38*mono(4) + 25*mono(5) - 8* &
     & mono(6) + mono(7) - 32*mono(14) + 152*mono(15) - 916._dp/3._dp*mono(16) + 1042._dp/3._dp*mono(17) - 718._dp/ &
     & 3._dp*mono(18) + 302._dp/3._dp*mono(19) - 74._dp/3._dp*mono(20) + 8._dp/3._dp*mono(21) - 64._dp/3._dp* &
     & mono(28) + 416._dp/3._dp*mono(29) - 300*mono(30) + 1006._dp/3._dp*mono(31) - 224*mono(32) + 95*mono(33) - &
     &  70._dp/3._dp*mono(34) + 7._dp/3._dp*mono(35) - 16._dp/3._dp*mono(44) + 88._dp/3._dp*mono(45) - 124._dp/3._dp* &
     & mono(46) + 74._dp/3._dp*mono(47) - 20._dp/3._dp*mono(48) + 2._dp/3._dp*mono(49))))) + inv(4)*(nn_h*logeval(5)* &
     & mono(1)*(2._dp/3._dp*mono(14) - 2._dp/3._dp*mono(1)*mono(14)) + Ca_col*zeta2*(logeval(2)*(-15._dp/2._dp + 9* &
     & mono(1) - 3*mono(2) - 23._dp/2._dp*mono(14) + 15*mono(15) - 5*mono(16)) + logeval(3)*(-2 + 4*mono(1) - 4* &
     & mono(2) - 2*mono(14) + 2*mono(15) - 2*mono(16))) + inv(4)*(nn_h*(logeval(1)*logeval(5)*(mono(14)*(-2._dp/3._dp + &
     &  2._dp/3._dp*mono(15)) + mono(1)*(-4._dp/3._dp*mono(1)*mono(14) + mono(14)*(2 - 2._dp/3._dp*mono(15)))) + &
     &  g2eval(4)*logeval(5)*(-1._dp/3._dp + 2._dp/3._dp*mono(1) - 2._dp/3._dp*mono(2) - 2._dp/3._dp*mono(15) - &
     &  1._dp/3._dp*mono(28)) + logeval(5)*(logeval(6)*(mono(14)*(2._dp/3._dp - 2._dp/3._dp*mono(15)) + mono(1)* &
     & (4._dp/3._dp*mono(1)*mono(14) + mono(14)*(-2 + 2._dp/3._dp*mono(15)))) + logeval(5)*(1._dp/6._dp - 1._dp/ &
     & 3._dp*mono(1) + 1._dp/3._dp*mono(2) - 1._dp/3._dp*mono(14) + 4._dp/3._dp*mono(15) - 2._dp/3._dp*mono(16) + &
     &  1._dp/6._dp*mono(28) + 1._dp/3._dp*mono(29) - 1._dp/3._dp*mono(30)))) + Ca_col*zeta2*(g2eval(4)*(3 - 6*mono(1) + &
     &  6*mono(2) + 2*mono(14) + 4*mono(15) + 5*mono(28) - 2*mono(29)) + logeval(5)*(5._dp/2._dp - 3*mono(1) + &
     &  mono(2) + 7*mono(14) - 10*mono(15) + 4*mono(16) + 3._dp/2._dp*mono(28) - mono(29)) + logeval(6)*(-31._dp/ &
     & 2._dp + 14*mono(1) - mono(2) - 24*mono(14) + 33*mono(15) - 14*mono(16) + 1._dp/2._dp*mono(28) + mono(29) - 4* &
     & mono(30)) + logeval(1)*(11._dp/2._dp - 6*mono(1) + mono(2) + 4*mono(14) - 17*mono(15) + 14*mono(16) - 21._dp/ &
     & 2._dp*mono(28) + 7*mono(29) + 4*mono(30)) + inv(2)*inv(5)*inv(8)*inv(9)*(3*mono(3) - 8*mono(4) + 27._dp/4._dp* &
     & mono(5) - 5._dp/4._dp*mono(6) - 3._dp/4._dp*mono(7) + 1._dp/4._dp*mono(8) + 20*mono(15) - 67*mono(16) - &
     &  115._dp/3._dp*mono(17) + 5509._dp/12._dp*mono(18) - 9829._dp/12._dp*mono(19) + 2635._dp/4._dp*mono(20) - &
     &  1009._dp/4._dp*mono(21) + 75._dp/2._dp*mono(22) + 36*mono(28) - 1870._dp/3._dp*mono(29) + 7771._dp/3._dp* &
     & mono(30) - 15676._dp/3._dp*mono(31) + 12323._dp/2._dp*mono(32) - 55495._dp/12._dp*mono(33) + 9079._dp/4._dp* &
     & mono(34) - 2799._dp/4._dp*mono(35) + 435._dp/4._dp*mono(36) - 1360._dp/3._dp*mono(42) + 1878*mono(43) - &
     &  8704._dp/3._dp*mono(44) + 4145._dp/3._dp*mono(45) + 17243._dp/12._dp*mono(46) - 10219._dp/4._dp*mono(47) + &
     &  6819._dp/4._dp*mono(48) - 2445._dp/4._dp*mono(49) + 106*mono(50) - 1424._dp/3._dp*mono(56) + 2350*mono(57) - &
     &  5167*mono(58) + 18949._dp/3._dp*mono(59) - 13427._dp/3._dp*mono(60) + 9805._dp/6._dp*mono(61) - 205._dp/ &
     & 2._dp*mono(62) - 257._dp/2._dp*mono(63) + 69._dp/2._dp*mono(64) - 64._dp/3._dp*mono(69) + 134._dp/3._dp* &
     & mono(70) - 461._dp/3._dp*mono(71) + 476*mono(72) - 1519._dp/2._dp*mono(73) + 3637._dp/6._dp*mono(74) - &
     &  467._dp/2._dp*mono(75) + 69._dp/2._dp*mono(76) - 16._dp/3._dp*mono(85) + 16._dp/3._dp*mono(86) - 4._dp/3._dp* &
     & mono(87))) + Ca_col*(mono(14)*(-2*g4eval(21) - g4eval(21)*mono(14)) + mono(1)*(-(g4eval(21)*mono(1)*mono(14)) + &
     &  mono(14)*(3*g4eval(21) + g4eval(21)*mono(14))) + g4eval(48)*(3 - 6*mono(1) + 6*mono(2) + 6*mono(15) + 3* &
     & mono(28)) + g4eval(41)*(4 - 8*mono(1) + 8*mono(2) + 8*mono(15) + 4*mono(28)) + g4eval(16)*(43._dp/4._dp - &
     &  17._dp/2._dp*mono(1) - 1._dp/2._dp*mono(2) + 61._dp/2._dp*mono(14) - 65._dp/2._dp*mono(15) + 11._dp/2._dp* &
     & mono(16) + 55._dp/4._dp*mono(28) - 12*mono(29)) + g4eval(22)*(-23._dp/2._dp + 11*mono(1) - 3*mono(2) + &
     &  mono(14) - 15*mono(15) + 7*mono(16) + 5._dp/2._dp*mono(28) - 6*mono(29)) + g4eval(46)*(-1._dp/2._dp + &
     &  mono(1) - mono(2) + 3*mono(14) - 4*mono(15) + 5._dp/2._dp*mono(28) - 3*mono(29)) + g4eval(39)*(7._dp/2._dp - &
     &  7*mono(1) + 7*mono(2) + 3*mono(14) + 4*mono(15) + 13._dp/2._dp*mono(28) - 3*mono(29)) + g3eval(15)* &
     & logeval(6)*(2 - 4*mono(1) + 4*mono(2) + 2*mono(14) + 2*mono(15) + 4*mono(28) - 2*mono(29)) + g4eval(43)* &
     & (1._dp/2._dp - mono(1) + mono(2) + mono(14) + 3._dp/2._dp*mono(28) - mono(29)) + g4eval(42)*(-11._dp/2._dp + &
     &  11*mono(1) - 11*mono(2) - mono(14) - 10*mono(15) - 13._dp/2._dp*mono(28) + mono(29)) + g4eval(40)*(-1._dp/ &
     & 2._dp + mono(1) - mono(2) - mono(14) - 3._dp/2._dp*mono(28) + mono(29)) + g4eval(38)*(-2 + 4*mono(1) - 4* &
     & mono(2) - 2*mono(14) - 2*mono(15) - 4*mono(28) + 2*mono(29)) + g4eval(47)*(1._dp/2._dp - mono(1) + mono(2) - &
     &  3*mono(14) + 4*mono(15) - 5._dp/2._dp*mono(28) + 3*mono(29)) + g4eval(23)*(23._dp/4._dp - 11._dp/2._dp* &
     & mono(1) + 3._dp/2._dp*mono(2) - 1._dp/2._dp*mono(14) + 15._dp/2._dp*mono(15) - 7._dp/2._dp*mono(16) - 5._dp/ &
     & 4._dp*mono(28) + 3*mono(29)) + g3eval(9)*logeval(6)*(23._dp/4._dp - 11._dp/2._dp*mono(1) + 3._dp/2._dp* &
     & mono(2) - 1._dp/2._dp*mono(14) + 15._dp/2._dp*mono(15) - 7._dp/2._dp*mono(16) - 5._dp/4._dp*mono(28) + 3* &
     & mono(29)) + g4eval(20)*(-15._dp/2._dp + 7*mono(1) - mono(2) - 15*mono(14) + 12*mono(15) - 17._dp/2._dp* &
     & mono(28) + 7*mono(29)) + g4eval(13)*(19._dp/4._dp - 7._dp/2._dp*mono(1) - 1._dp/2._dp*mono(2) + 7._dp/2._dp* &
     & mono(14) - 13._dp/2._dp*mono(15) + 9._dp/2._dp*mono(16) - 25._dp/4._dp*mono(28) + 7*mono(29)) + g4eval(9)*(- &
     & 25._dp/4._dp + 11._dp/2._dp*mono(1) - 1._dp/2._dp*mono(2) - 27._dp/2._dp*mono(14) + 17._dp/2._dp*mono(15) + &
     &  5._dp/2._dp*mono(16) - 41._dp/4._dp*mono(28) + 9*mono(29)) + g3eval(16)*(logeval(6)*(-7._dp/2._dp + 7* &
     & mono(1) - 7*mono(2) + mono(14) - 8*mono(15) - 5._dp/2._dp*mono(28) - mono(29)) + logeval(5)*(3._dp/2._dp - 3* &
     & mono(1) + 3*mono(2) - mono(14) + 4*mono(15) + 1._dp/2._dp*mono(28) + mono(29))) + g3eval(18)*(logeval(5)*(- &
     & 5._dp/2._dp + 5*mono(1) - 5*mono(2) + 3*mono(14) - 8*mono(15) + 1._dp/2._dp*mono(28) - 3*mono(29)) + &
     &  logeval(6)*(1._dp/2._dp - mono(1) + mono(2) - 3*mono(14) + 4*mono(15) - 5._dp/2._dp*mono(28) + 3*mono(29))) + &
     &  g2eval(4)*(logeval(6)**2*(-1 + 2*mono(1) - 2*mono(2) - mono(14) - mono(15) - 2*mono(28) + mono(29)) + &
     &  logeval(5)**2*(3._dp/4._dp - 3._dp/2._dp*mono(1) + 3._dp/2._dp*mono(2) - 1._dp/2._dp*mono(14) + 2*mono(15) + &
     &  1._dp/4._dp*mono(28) + 1._dp/2._dp*mono(29))) + logeval(6)*(mono(14)*(2*g3eval(8) + g3eval(8)*mono(14)) + &
     &  mono(1)*(g3eval(8)*mono(1)*mono(14) + mono(14)*(-3*g3eval(8) - g3eval(8)*mono(14))) + logeval(6)**2*(43._dp/ &
     & 8._dp - 55._dp/12._dp*mono(1) + 5._dp/12._dp*mono(2) + 95._dp/12._dp*mono(14) - 73._dp/12._dp*mono(15) + &
     &  7._dp/12._dp*mono(16) + 19._dp/8._dp*mono(28) - 7._dp/6._dp*mono(29))) + g4eval(19)*(22 - 20*mono(1) + 4* &
     & mono(2) + 34*mono(14) - 6*mono(15) - 16*mono(16) + 23*mono(28) - 8*mono(29) - 9*mono(30)) + g4eval(14)* &
     & (107._dp/4._dp - 51._dp/2._dp*mono(1) + 11._dp/2._dp*mono(2) + 43._dp/2._dp*mono(14) + 15._dp/2._dp*mono(15) - &
     &  31._dp/2._dp*mono(16) + 31._dp/4._dp*mono(28) + 7*mono(29) - 8*mono(30)) + g4eval(24)*(83._dp/4._dp - 35._dp/ &
     & 2._dp*mono(1) + 3._dp/2._dp*mono(2) + 35._dp/2._dp*mono(14) - 1._dp/2._dp*mono(15) - 15._dp/2._dp*mono(16) + &
     &  7._dp/4._dp*mono(28) + 7*mono(29) - 4*mono(30)) + g4eval(26)*(13._dp/2._dp - 7*mono(1) + 3*mono(2) + &
     &  mono(14) + mono(15) + 3*mono(16) - 3._dp/2._dp*mono(28) + 4*mono(30)) + g4eval(25)*(-83._dp/4._dp + 35._dp/ &
     & 2._dp*mono(1) - 3._dp/2._dp*mono(2) - 35._dp/2._dp*mono(14) + 1._dp/2._dp*mono(15) + 15._dp/2._dp*mono(16) - &
     &  7._dp/4._dp*mono(28) - 7*mono(29) + 4*mono(30)) + zeta3*(9._dp/4._dp - 13._dp/2._dp*mono(1) + 9._dp/2._dp* &
     & mono(2) + 39._dp/2._dp*mono(14) - 83._dp/2._dp*mono(15) + 45._dp/2._dp*mono(16) + 21._dp/4._dp*mono(28) - 11* &
     & mono(29) + 6*mono(30)) + g2eval(2)*logeval(6)*(1._dp/4._dp + mono(15) - 1._dp/2._dp*mono(16) + 1._dp/2._dp* &
     & mono(29) - 1._dp/4._dp*mono(30)) + g3eval(13)*(-1._dp/4._dp - mono(15) + 1._dp/2._dp*mono(16) - 1._dp/2._dp* &
     & mono(29) + 1._dp/4._dp*mono(30)) + logeval(5)*(mono(14)*(-2*g3eval(8) - g3eval(8)*mono(14)) + mono(1)*(- &
     & (g3eval(8)*mono(1)*mono(14)) + mono(14)*(3*g3eval(8) + g3eval(8)*mono(14))) + g3eval(9)*(-23._dp/4._dp + &
     &  11._dp/2._dp*mono(1) - 3._dp/2._dp*mono(2) + 1._dp/2._dp*mono(14) - 15._dp/2._dp*mono(15) + 7._dp/2._dp* &
     & mono(16) + 5._dp/4._dp*mono(28) - 3*mono(29)) + logeval(5)*logeval(6)*(-17._dp/8._dp + 5._dp/4._dp*mono(1) + &
     &  3._dp/4._dp*mono(2) - 5._dp/4._dp*mono(14) - 1._dp/4._dp*mono(15) + 5._dp/4._dp*mono(16) + 3._dp/8._dp* &
     & mono(28) - 1._dp/2._dp*mono(29)) + logeval(6)**2*(-89._dp/8._dp + 39._dp/4._dp*mono(1) - 5._dp/4._dp*mono(2) - &
     &  71._dp/4._dp*mono(14) + 57._dp/4._dp*mono(15) - 7._dp/4._dp*mono(16) - 49._dp/8._dp*mono(28) + 7._dp/2._dp* &
     & mono(29)) + g2eval(2)*(-1._dp/4._dp - mono(15) + 1._dp/2._dp*mono(16) - 1._dp/2._dp*mono(29) + 1._dp/4._dp* &
     & mono(30))) + inv(7)*logeval(1)*(-571._dp/36._dp + 929._dp/36._dp*mono(1) - 100._dp/9._dp*mono(2) - 2633._dp/ &
     & 36._dp*mono(14) + 1304._dp/9._dp*mono(15) - 3109._dp/36._dp*mono(16) + 100._dp/9._dp*mono(17) - 443._dp/6._dp* &
     & mono(28) + 711._dp/4._dp*mono(29) - 579._dp/4._dp*mono(30) + 112._dp/3._dp*mono(31) + 17*mono(42) - 42* &
     & mono(43) + 187._dp/6._dp*mono(44) - 22._dp/3._dp*mono(45)) + g3eval(6)*(logeval(6)*(15 - 14*mono(1) + 4* &
     & mono(2) + 22*mono(14) - 5*mono(15) - 7*mono(16) + 14*mono(28) - 5*mono(29) - 4*mono(30)) + logeval(5)*(-3 + 2* &
     & mono(1) - 2*mono(14) - 7*mono(15) + 7*mono(16) - 2*mono(28) - 3*mono(29) + 4*mono(30)) + logeval(1)*(-17 + 16* &
     & mono(1) - 4*mono(2) - 26*mono(14) + 8*mono(15) + 8*mono(16) - 17*mono(28) + 8*mono(29) + 4*mono(30)) + inv(2)* &
     & inv(5)*inv(9)*(-71._dp/3._dp*mono(3) + 89._dp/2._dp*mono(4) - 105._dp/4._dp*mono(5) + 41._dp/12._dp*mono(6) - &
     &  293._dp/3._dp*mono(15) + 519._dp/2._dp*mono(16) - 1033._dp/3._dp*mono(17) + 3665._dp/12._dp*mono(18) - &
     &  341._dp/2._dp*mono(19) + 475._dp/12._dp*mono(20) - 275._dp/3._dp*mono(28) - 20*mono(29) + 1747._dp/3._dp* &
     & mono(30) - 5939._dp/6._dp*mono(31) + 3039._dp/4._dp*mono(32) - 1853._dp/6._dp*mono(33) + 225._dp/4._dp* &
     & mono(34) - 815._dp/3._dp*mono(42) + 2323._dp/3._dp*mono(43) - 4819._dp/6._dp*mono(44) + 808._dp/3._dp* &
     & mono(45) + 1163._dp/12._dp*mono(46) - 563._dp/6._dp*mono(47) + 241._dp/12._dp*mono(48) - 388._dp/3._dp* &
     & mono(56) + 1330._dp/3._dp*mono(57) - 1858._dp/3._dp*mono(58) + 2591._dp/6._dp*mono(59) - 1783._dp/12._dp* &
     & mono(60) + 241._dp/12._dp*mono(61))) + g3eval(5)*(logeval(5)*(-1._dp/4._dp + 1._dp/2._dp*mono(1) - 1._dp/ &
     & 2._dp*mono(2) - 1._dp/2._dp*mono(14) + 7._dp/2._dp*mono(15) - 7._dp/2._dp*mono(16) + 11._dp/4._dp*mono(28) - &
     &  3*mono(29)) + g2eval(4)*(1._dp/2._dp - mono(1) + mono(2) - mono(14) + 2*mono(15) - 1._dp/2._dp*mono(28) + &
     &  mono(29)) + inv(2)*inv(5)*inv(8)*inv(9)*(-53*mono(3) + 196*mono(4) - 1133._dp/4._dp*mono(5) + 799._dp/4._dp* &
     & mono(6) - 275._dp/4._dp*mono(7) + 37._dp/4._dp*mono(8) - 212*mono(15) + 939*mono(16) - 5453._dp/3._dp* &
     & mono(17) + 24539._dp/12._dp*mono(18) - 17627._dp/12._dp*mono(19) + 2745._dp/4._dp*mono(20) - 791._dp/4._dp* &
     & mono(21) + 55._dp/2._dp*mono(22) - 220*mono(28) + 2398._dp/3._dp*mono(29) - 2965._dp/3._dp*mono(30) + 604._dp/ &
     & 3._dp*mono(31) + 775*mono(32) - 11651._dp/12._dp*mono(33) + 2263._dp/4._dp*mono(34) - 731._dp/4._dp*mono(35) + &
     &  109._dp/4._dp*mono(36) - 728._dp/3._dp*mono(42) + 1154*mono(43) - 6686._dp/3._dp*mono(44) + 7051._dp/3._dp* &
     & mono(45) - 16817._dp/12._dp*mono(46) + 1581._dp/4._dp*mono(47) + 99._dp/4._dp*mono(48) - 189._dp/4._dp* &
     & mono(49) + 9*mono(50) - 16._dp/3._dp*mono(56) + 122*mono(57) - 331*mono(58) + 1457._dp/3._dp*mono(59) - &
     &  2561._dp/6._dp*mono(60) + 1343._dp/6._dp*mono(61) - 123._dp/2._dp*mono(62) + 13._dp/2._dp*mono(63) + 64._dp/ &
     & 3._dp*mono(69) - 134._dp/3._dp*mono(70) + 107._dp/3._dp*mono(71) + 16*mono(72) - 38*mono(73) + 58._dp/3._dp* &
     & mono(74) - 3*mono(75) + 16._dp/3._dp*mono(85) - 16._dp/3._dp*mono(86) + 4._dp/3._dp*mono(87))) + g3eval(10)* &
     & inv(5)*inv(8)*inv(9)*(-281._dp/3._dp*mono(3) + 241*mono(4) - 2741._dp/12._dp*mono(5) + 189._dp/2._dp*mono(6) - &
     &  173._dp/12._dp*mono(7) - 1160._dp/3._dp*mono(15) + 1277*mono(16) - 1903*mono(17) + 6839._dp/4._dp*mono(18) - &
     &  2999._dp/3._dp*mono(19) + 4273._dp/12._dp*mono(20) - 117._dp/2._dp*mono(21) - 1136._dp/3._dp*mono(28) + 754* &
     & mono(29) + 266._dp/3._dp*mono(30) - 4703._dp/3._dp*mono(31) + 1929*mono(32) - 4713._dp/4._dp*mono(33) + &
     &  843._dp/2._dp*mono(34) - 943._dp/12._dp*mono(35) - 1724._dp/3._dp*mono(42) + 6430._dp/3._dp*mono(43) - 3360* &
     & mono(44) + 7966._dp/3._dp*mono(45) - 11057._dp/12._dp*mono(46) - 355._dp/6._dp*mono(47) + 1751._dp/12._dp* &
     & mono(48) - 118._dp/3._dp*mono(49) + 8._dp/3._dp*mono(56) + 202._dp/3._dp*mono(57) - 1162._dp/3._dp*mono(58) + &
     &  710*mono(59) - 3499._dp/6._dp*mono(60) + 1267._dp/6._dp*mono(61) - 125._dp/6._dp*mono(62) - 29._dp/6._dp* &
     & mono(63) + 32*mono(69) - 102*mono(70) + 377._dp/3._dp*mono(71) - 53*mono(72) - 149._dp/6._dp*mono(73) + 28* &
     & mono(74) - 41._dp/6._dp*mono(75) + 8*mono(85) - 16*mono(86) + 10*mono(87) - 2*mono(88)) + logeval(1)* &
     & (logeval(1)*(-19._dp/3._dp*inv(5)*inv(8)*mono(1) + logeval(5)*(-37._dp/8._dp + 19._dp/4._dp*mono(1) - 5._dp/ &
     & 4._dp*mono(2) - 19._dp/4._dp*mono(14) + 17._dp/4._dp*mono(15) - 7._dp/4._dp*mono(16) + 3._dp/8._dp*mono(28) - &
     &  3._dp/2._dp*mono(29)) + logeval(6)*(25._dp/8._dp - 15._dp/4._dp*mono(1) + 5._dp/4._dp*mono(2) - 9._dp/4._dp* &
     & mono(14) + 7._dp/4._dp*mono(15) + 7._dp/4._dp*mono(16) - 47._dp/8._dp*mono(28) + 13._dp/2._dp*mono(29)) + &
     &  logeval(1)*(-19._dp/24._dp + 13._dp/12._dp*mono(1) - 5._dp/12._dp*mono(2) + 5._dp/4._dp*mono(14) - 11._dp/ &
     & 12._dp*mono(15) - 7._dp/12._dp*mono(16) + 53._dp/24._dp*mono(28) - 7._dp/3._dp*mono(29)) + inv(5)*inv(8)*(16* &
     & mono(2) - 181._dp/12._dp*mono(3) + 25._dp/4._dp*mono(4) - 23._dp/24._dp*mono(5) - 13._dp/3._dp*mono(14) - &
     &  505._dp/6._dp*mono(15) + 3377._dp/12._dp*mono(16) - 1279._dp/4._dp*mono(17) + 3671._dp/24._dp*mono(18) - &
     &  213._dp/8._dp*mono(19) - 553._dp/6._dp*mono(28) + 653._dp/3._dp*mono(29) - 213._dp/2._dp*mono(30) - 2639._dp/ &
     & 24._dp*mono(31) + 3245._dp/24._dp*mono(32) - 45*mono(33) - 199._dp/3._dp*mono(42) + 419._dp/2._dp*mono(43) - &
     &  2071._dp/8._dp*mono(44) + 1151._dp/8._dp*mono(45) - 28._dp/3._dp*mono(46) - 58._dp/3._dp*mono(47) - 383._dp/ &
     & 24._dp*mono(58) + 211._dp/6._dp*mono(59) - 58._dp/3._dp*mono(60))) + logeval(6)*(logeval(6)*(-49._dp/8._dp + &
     &  23._dp/4._dp*mono(1) - 5._dp/4._dp*mono(2) - 15._dp/4._dp*mono(14) + 9._dp/4._dp*mono(15) - 7._dp/4._dp* &
     & mono(16) + 23._dp/8._dp*mono(28) - 9._dp/2._dp*mono(29)) + mono(1)*(-4*inv(5)*inv(8)*inv(9)*mono(1)*mono(14) + &
     &  inv(5)*inv(8)*(14*inv(9)*mono(2)*mono(14) + inv(9)*(-164*mono(3)*mono(14) + 323*mono(4)*mono(14) - 409._dp/ &
     & 2._dp*mono(5)*mono(14) + 83._dp/2._dp*mono(6)*mono(14) + mono(14)*(4 + 12*mono(14) - 634*mono(15) + 1770* &
     & mono(16) - 2070*mono(17) + 2701._dp/2._dp*mono(18) - 2081._dp/4._dp*mono(19) + 455._dp/4._dp*mono(20) - 580* &
     & mono(28) + 1366*mono(29) - 878*mono(30) - 337*mono(31) + 3009._dp/4._dp*mono(32) - 1593._dp/4._dp*mono(33) + &
     &  103*mono(34) - 452*mono(42) + 1378*mono(43) - 1762*mono(44) + 1120*mono(45) - 249*mono(46) - 215._dp/4._dp* &
     & mono(47) + 123._dp/4._dp*mono(48) - 32*mono(56) + 70*mono(57) - 168*mono(58) + 247*mono(59) - 591._dp/4._dp* &
     & mono(60) + 115._dp/4._dp*mono(61) - 8*mono(71) + 8*mono(72) - 2*mono(73))))) + inv(5)*inv(8)*(-14*inv(9)* &
     & mono(2)*mono(14) + inv(9)*(164*mono(3)*mono(14) - 323*mono(4)*mono(14) + 409._dp/2._dp*mono(5)*mono(14) - &
     &  83._dp/2._dp*mono(6)*mono(14) + mono(14)*(-12*mono(14) + 634*mono(15) - 1770*mono(16) + 2070*mono(17) - &
     &  2701._dp/2._dp*mono(18) + 2081._dp/4._dp*mono(19) - 455._dp/4._dp*mono(20) + 580*mono(28) - 1366*mono(29) + &
     &  878*mono(30) + 337*mono(31) - 3009._dp/4._dp*mono(32) + 1593._dp/4._dp*mono(33) - 103*mono(34) + 452* &
     & mono(42) - 1378*mono(43) + 1762*mono(44) - 1120*mono(45) + 249*mono(46) + 215._dp/4._dp*mono(47) - 123._dp/ &
     & 4._dp*mono(48) + 32*mono(56) - 70*mono(57) + 168*mono(58) - 247*mono(59) + 591._dp/4._dp*mono(60) - 115._dp/ &
     & 4._dp*mono(61) + 8*mono(71) - 8*mono(72) + 2*mono(73))))) + logeval(5)*(logeval(6)*(49._dp/4._dp - 23._dp/ &
     & 2._dp*mono(1) + 5._dp/2._dp*mono(2) + 31._dp/2._dp*mono(14) - 25._dp/2._dp*mono(15) + 7._dp/2._dp*mono(16) + &
     &  9._dp/4._dp*mono(28) + mono(29)) + logeval(5)*(9._dp/8._dp - 1._dp/4._dp*mono(1) - 3._dp/4._dp*mono(2) - &
     &  3._dp/4._dp*mono(14) + 9._dp/4._dp*mono(15) - 5._dp/4._dp*mono(16) - 11._dp/8._dp*mono(28) + 3._dp/2._dp* &
     & mono(29)) + inv(5)*inv(8)*inv(9)*(142._dp/3._dp*mono(3) - 122*mono(4) + 695._dp/6._dp*mono(5) - 48*mono(6) + &
     &  22._dp/3._dp*mono(7) + 556._dp/3._dp*mono(15) - 612*mono(16) + 844*mono(17) - 1205._dp/2._dp*mono(18) + &
     &  1403._dp/6._dp*mono(19) - 164._dp/3._dp*mono(20) + 17._dp/2._dp*mono(21) + 604._dp/3._dp*mono(28) - 742* &
     & mono(29) + 3764._dp/3._dp*mono(30) - 3728._dp/3._dp*mono(31) + 1617._dp/2._dp*mono(32) - 1467._dp/4._dp* &
     & mono(33) + 110*mono(34) - 217._dp/12._dp*mono(35) + 4._dp/3._dp*mono(42) - 362._dp/3._dp*mono(43) + 604* &
     & mono(44) - 3329._dp/3._dp*mono(45) + 12511._dp/12._dp*mono(46) - 3367._dp/6._dp*mono(47) + 2171._dp/12._dp* &
     & mono(48) - 97._dp/3._dp*mono(49) - 676._dp/3._dp*mono(56) + 2626._dp/3._dp*mono(57) - 4108._dp/3._dp* &
     & mono(58) + 1080*mono(59) - 1163._dp/3._dp*mono(60) - 127._dp/12._dp*mono(61) + 319._dp/6._dp*mono(62) - &
     &  157._dp/12._dp*mono(63) - 32*mono(69) + 102*mono(70) - 544._dp/3._dp*mono(71) + 233*mono(72) - 2215._dp/ &
     & 12._dp*mono(73) + 149._dp/2._dp*mono(74) - 133._dp/12._dp*mono(75) - 8*mono(85) + 16*mono(86) - 10*mono(87) + &
     &  2*mono(88)))) + inv(2)*((125._dp/6._dp*g3eval(19)*inv(9) - 125._dp/12._dp*g3eval(20)*inv(9))*mono(2) + &
     &  g3eval(18)*inv(9)*(-12*mono(3) + 21*mono(4) - 29._dp/3._dp*mono(5) - 4*mono(14) - 37*mono(15) + 109* &
     & mono(16) - 305._dp/3._dp*mono(17) + 95._dp/3._dp*mono(18) - 2._dp/3._dp*mono(19) - 58*mono(28) + 188* &
     & mono(29) - 253*mono(30) + 167*mono(31) - 57*mono(32) + 9*mono(33) + 22*mono(42) - 79*mono(43) + 271._dp/3._dp* &
     & mono(44) - 43*mono(45) + 7*mono(46) + 4._dp/3._dp*mono(56) - 16._dp/3._dp*mono(57) + 13._dp/3._dp*mono(58) - &
     &  mono(59)) + g2eval(4)*(inv(5)*logeval(6)*(33._dp/2._dp*mono(2) - 103._dp/4._dp*mono(3) + 45._dp/4._dp* &
     & mono(4) - 3._dp/2._dp*mono(14) + 71._dp/2._dp*mono(15) - 139._dp/4._dp*mono(16) - 1._dp/4._dp*mono(17) + 9* &
     & mono(18) + 13*mono(28) + 61._dp/4._dp*mono(29) - 131._dp/4._dp*mono(30) + 33._dp/2._dp*mono(31) + 61._dp/ &
     & 4._dp*mono(42) - 49._dp/4._dp*mono(43) + 5*mono(44) + 3*mono(56) - mono(57)) + inv(5)*logeval(5)*(-5._dp/ &
     & 2._dp*mono(2) + 11._dp/4._dp*mono(3) - 11._dp/12._dp*mono(4) + 3._dp/2._dp*mono(14) - 15._dp/2._dp*mono(15) - &
     &  25._dp/4._dp*mono(16) + 223._dp/12._dp*mono(17) - 9*mono(18) + mono(28) - 113._dp/4._dp*mono(29) + 159._dp/ &
     & 4._dp*mono(30) - 33._dp/2._dp*mono(31) - 41._dp/4._dp*mono(42) + 151._dp/12._dp*mono(43) - 5*mono(44) - 5._dp/ &
     & 3._dp*mono(56) + mono(57)) + inv(7)*(-1 - 299._dp/12._dp*mono(1) + 575._dp/12._dp*mono(2) - 218._dp/9._dp* &
     & mono(3) - 353._dp/12._dp*mono(14) + 20._dp/3._dp*mono(15) + 151._dp/2._dp*mono(16) - 3091._dp/36._dp* &
     & mono(17) + 218._dp/9._dp*mono(18) - 195._dp/4._dp*mono(28) + 689._dp/6._dp*mono(29) - 809._dp/6._dp*mono(30) + &
     &  785._dp/12._dp*mono(31) - 10*mono(32) + 91._dp/9._dp*mono(42) - 625._dp/12._dp*mono(43) + 499._dp/12._dp* &
     & mono(44) - 47._dp/6._dp*mono(45) - 2._dp/3._dp*mono(46) - 28._dp/9._dp*mono(56) - 10._dp/9._dp*mono(57) + &
     &  8._dp/3._dp*mono(58) - 2._dp/3._dp*mono(59))) + inv(7)*(logeval(6)*(230._dp/3._dp*mono(1)*mono(14) - 335._dp/ &
     & 4._dp*mono(2)*mono(14) + 545._dp/18._dp*mono(3)*mono(14) + mono(14)*(-305._dp/12._dp - 175._dp/4._dp* &
     & mono(14) + 1817._dp/12._dp*mono(15) - 2683._dp/12._dp*mono(16) + 5005._dp/36._dp*mono(17) - 268._dp/9._dp* &
     & mono(18) + 109._dp/9._dp*mono(28) - 727._dp/12._dp*mono(29) + 385._dp/6._dp*mono(30) - 941._dp/36._dp* &
     & mono(31) + 34._dp/9._dp*mono(32) - 28._dp/9._dp*mono(42) - 10._dp/9._dp*mono(43) + 8._dp/3._dp*mono(44) - &
     &  2._dp/3._dp*mono(45))) + logeval(5)*(1._dp/2._dp + 37._dp/3._dp*mono(1) - 143._dp/6._dp*mono(2) + 109._dp/ &
     & 9._dp*mono(3) + 329._dp/12._dp*mono(14) - 253._dp/6._dp*mono(15) + 19._dp/4._dp*mono(16) + 83._dp/3._dp* &
     & mono(17) - 109._dp/9._dp*mono(18) + 185._dp/4._dp*mono(28) - 535._dp/4._dp*mono(29) + 2161._dp/12._dp* &
     & mono(30) - 3689._dp/36._dp*mono(31) + 179._dp/9._dp*mono(32) - 100._dp/9._dp*mono(42) + 673._dp/12._dp* &
     & mono(43) - 105._dp/2._dp*mono(44) + 607._dp/36._dp*mono(45) - 14._dp/9._dp*mono(46) + 28._dp/9._dp*mono(56) + &
     &  10._dp/9._dp*mono(57) - 8._dp/3._dp*mono(58) + 2._dp/3._dp*mono(59))) + g3eval(20)*inv(9)*(71._dp/4._dp* &
     & mono(3) - 8*mono(4) - 128._dp/3._dp*mono(14) + 344._dp/3._dp*mono(15) - 1625._dp/12._dp*mono(16) + 367._dp/ &
     & 4._dp*mono(17) - 77._dp/2._dp*mono(18) + 15._dp/2._dp*mono(19) - 87*mono(28) + 259*mono(29) - 631._dp/2._dp* &
     & mono(30) + 185*mono(31) - 199._dp/4._dp*mono(32) + 17._dp/4._dp*mono(33) - 37*mono(43) + 481._dp/6._dp* &
     & mono(44) - 68*mono(45) + 103._dp/4._dp*mono(46) - 43._dp/12._dp*mono(47) + 8._dp/3._dp*mono(56) - 44._dp/ &
     & 3._dp*mono(57) + 62._dp/3._dp*mono(58) - 37._dp/3._dp*mono(59) + 10._dp/3._dp*mono(60) - 1._dp/3._dp* &
     & mono(61)) + g3eval(19)*inv(9)*(-71._dp/2._dp*mono(3) + 16*mono(4) + 256._dp/3._dp*mono(14) - 688._dp/3._dp* &
     & mono(15) + 1625._dp/6._dp*mono(16) - 367._dp/2._dp*mono(17) + 77*mono(18) - 15*mono(19) + 174*mono(28) - 518* &
     & mono(29) + 631*mono(30) - 370*mono(31) + 199._dp/2._dp*mono(32) - 17._dp/2._dp*mono(33) + 74*mono(43) - &
     &  481._dp/3._dp*mono(44) + 136*mono(45) - 103._dp/2._dp*mono(46) + 43._dp/6._dp*mono(47) - 16._dp/3._dp* &
     & mono(56) + 88._dp/3._dp*mono(57) - 124._dp/3._dp*mono(58) + 74._dp/3._dp*mono(59) - 20._dp/3._dp*mono(60) + &
     &  2._dp/3._dp*mono(61)) + g3eval(15)*inv(5)*inv(9)*(-24*mono(4) + 38*mono(5) - 50._dp/3._dp*mono(6) - 2* &
     & mono(15) - 89*mono(16) + 191*mono(17) - 527._dp/3._dp*mono(18) + 83*mono(19) - 62._dp/3._dp*mono(20) + 4* &
     & mono(28) - 423._dp/2._dp*mono(29) + 905._dp/2._dp*mono(30) - 2407._dp/6._dp*mono(31) + 889._dp/6._dp* &
     & mono(32) - 44._dp/3._dp*mono(33) - 4*mono(34) - 91*mono(42) + 115*mono(43) - 20*mono(44) - 194._dp/3._dp* &
     & mono(45) + 43*mono(46) - 9*mono(47) - 55*mono(56) + 491._dp/6._dp*mono(57) - 115._dp/2._dp*mono(58) + 125._dp/ &
     & 6._dp*mono(59) - 7._dp/2._dp*mono(60) - 32._dp/3._dp*mono(69) + 32._dp/3._dp*mono(70) - 8._dp/3._dp* &
     & mono(71)) + g3eval(16)*inv(5)*inv(9)*(24*mono(4) - 38*mono(5) + 50._dp/3._dp*mono(6) + 2*mono(15) + 89* &
     & mono(16) - 191*mono(17) + 527._dp/3._dp*mono(18) - 83*mono(19) + 62._dp/3._dp*mono(20) - 4*mono(28) + 423._dp/ &
     & 2._dp*mono(29) - 905._dp/2._dp*mono(30) + 2407._dp/6._dp*mono(31) - 889._dp/6._dp*mono(32) + 44._dp/3._dp* &
     & mono(33) + 4*mono(34) + 91*mono(42) - 115*mono(43) + 20*mono(44) + 194._dp/3._dp*mono(45) - 43*mono(46) + 9* &
     & mono(47) + 55*mono(56) - 491._dp/6._dp*mono(57) + 115._dp/2._dp*mono(58) - 125._dp/6._dp*mono(59) + 7._dp/ &
     & 2._dp*mono(60) + 32._dp/3._dp*mono(69) - 32._dp/3._dp*mono(70) + 8._dp/3._dp*mono(71)) + logeval(6)*(-125._dp/ &
     & 12._dp*g2eval(5)*inv(9)*mono(2) + g2eval(5)*inv(9)*(71._dp/4._dp*mono(3) - 8*mono(4) - 128._dp/3._dp* &
     & mono(14) + 344._dp/3._dp*mono(15) - 1625._dp/12._dp*mono(16) + 367._dp/4._dp*mono(17) - 77._dp/2._dp* &
     & mono(18) + 15._dp/2._dp*mono(19) - 87*mono(28) + 259*mono(29) - 631._dp/2._dp*mono(30) + 185*mono(31) - &
     &  199._dp/4._dp*mono(32) + 17._dp/4._dp*mono(33) - 37*mono(43) + 481._dp/6._dp*mono(44) - 68*mono(45) + &
     &  103._dp/4._dp*mono(46) - 43._dp/12._dp*mono(47) + 8._dp/3._dp*mono(56) - 44._dp/3._dp*mono(57) + 62._dp/ &
     & 3._dp*mono(58) - 37._dp/3._dp*mono(59) + 10._dp/3._dp*mono(60) - 1._dp/3._dp*mono(61)) + logeval(6)*(-53._dp/ &
     & 2._dp*inv(5)*inv(8)*mono(1) + inv(5)*inv(8)*(98*mono(2) - 1133._dp/8._dp*mono(3) + 799._dp/8._dp*mono(4) - &
     &  275._dp/8._dp*mono(5) + 37._dp/8._dp*mono(6) - 57._dp/2._dp*mono(14) + 691._dp/6._dp*mono(15) - 4777._dp/ &
     & 24._dp*mono(16) + 1213._dp/6._dp*mono(17) - 1435._dp/12._dp*mono(18) + 203._dp/6._dp*mono(19) - 65._dp/24._dp* &
     & mono(20) + 43._dp/6._dp*mono(28) - 169._dp/12._dp*mono(29) + 227._dp/24._dp*mono(30) + 1105._dp/24._dp* &
     & mono(31) - 2009._dp/24._dp*mono(32) + 1301._dp/24._dp*mono(33) - 55._dp/4._dp*mono(34) + 137._dp/6._dp* &
     & mono(42) - 185._dp/3._dp*mono(43) + 617._dp/6._dp*mono(44) - 1109._dp/12._dp*mono(45) + 499._dp/12._dp* &
     & mono(46) + 13._dp/12._dp*mono(47) - 25._dp/4._dp*mono(48) + 26._dp/3._dp*mono(56) - 161._dp/12._dp*mono(57) + &
     &  27._dp/2._dp*mono(58) - 32._dp/3._dp*mono(59) + 40._dp/3._dp*mono(60) - 25._dp/4._dp*mono(61) + 1._dp/6._dp* &
     & mono(62) + 13._dp/6._dp*mono(71) - mono(72) + 1._dp/6._dp*mono(74)))) + logeval(5)*(125._dp/12._dp*g2eval(5)* &
     & inv(9)*mono(2) + g2eval(5)*inv(9)*(-71._dp/4._dp*mono(3) + 8*mono(4) + 128._dp/3._dp*mono(14) - 344._dp/3._dp* &
     & mono(15) + 1625._dp/12._dp*mono(16) - 367._dp/4._dp*mono(17) + 77._dp/2._dp*mono(18) - 15._dp/2._dp*mono(19) + &
     &  87*mono(28) - 259*mono(29) + 631._dp/2._dp*mono(30) - 185*mono(31) + 199._dp/4._dp*mono(32) - 17._dp/4._dp* &
     & mono(33) + 37*mono(43) - 481._dp/6._dp*mono(44) + 68*mono(45) - 103._dp/4._dp*mono(46) + 43._dp/12._dp* &
     & mono(47) - 8._dp/3._dp*mono(56) + 44._dp/3._dp*mono(57) - 62._dp/3._dp*mono(58) + 37._dp/3._dp*mono(59) - &
     &  10._dp/3._dp*mono(60) + 1._dp/3._dp*mono(61)) + logeval(6)*(53*inv(5)*inv(8)*mono(1) + inv(5)*inv(8)*(-196* &
     & mono(2) + 1133._dp/4._dp*mono(3) - 799._dp/4._dp*mono(4) + 275._dp/4._dp*mono(5) - 37._dp/4._dp*mono(6) + 57* &
     & mono(14) - 523._dp/3._dp*mono(15) + 1897._dp/12._dp*mono(16) + 29._dp/3._dp*mono(17) - 211._dp/2._dp* &
     & mono(18) + 69*mono(19) - 61._dp/4._dp*mono(20) + 125._dp/3._dp*mono(28) - 1151._dp/6._dp*mono(29) + 3781._dp/ &
     & 12._dp*mono(30) - 1063._dp/4._dp*mono(31) + 439._dp/4._dp*mono(32) - 43._dp/4._dp*mono(33) - 7._dp/2._dp* &
     & mono(34) - 77._dp/3._dp*mono(42) + 146._dp/3._dp*mono(43) - 40*mono(44) - 19._dp/6._dp*mono(45) + 121._dp/ &
     & 6._dp*mono(46) - 61._dp/6._dp*mono(47) + 13._dp/6._dp*mono(48) - 12*mono(56) + 43._dp/2._dp*mono(57) - 62._dp/ &
     & 3._dp*mono(58) + 23._dp/3._dp*mono(59) - 11._dp/3._dp*mono(60) + 13._dp/6._dp*mono(61) - 1._dp/3._dp* &
     & mono(62) - 3*mono(71) + 2*mono(72) - 1._dp/3._dp*mono(74))) + inv(5)*inv(8)*inv(9)*logeval(5)*(-14*mono(4) + &
     &  37*mono(5) - 221._dp/6._dp*mono(6) + 193._dp/12._dp*mono(7) - 31._dp/12._dp*mono(8) - 56*mono(16) + 173* &
     & mono(17) - 1307._dp/6._dp*mono(18) + 779._dp/6._dp*mono(19) - 139._dp/4._dp*mono(20) + 59._dp/12._dp* &
     & mono(21) - 3._dp/2._dp*mono(22) - 4*mono(28) - 105*mono(29) + 436*mono(30) - 9313._dp/12._dp*mono(31) + &
     &  9031._dp/12._dp*mono(32) - 1307._dp/3._dp*mono(33) + 160*mono(34) - 487._dp/12._dp*mono(35) + 73._dp/12._dp* &
     & mono(36) - 74*mono(42) + 330*mono(43) - 1403._dp/2._dp*mono(44) + 9337._dp/12._dp*mono(45) - 1307._dp/3._dp* &
     & mono(46) + 67*mono(47) + 101._dp/2._dp*mono(48) - 371._dp/12._dp*mono(49) + 13._dp/2._dp*mono(50) + 14* &
     & mono(56) - 229._dp/3._dp*mono(57) + 217._dp/3._dp*mono(58) + 701._dp/12._dp*mono(59) - 1955._dp/12._dp* &
     & mono(60) + 355._dp/3._dp*mono(61) - 199._dp/6._dp*mono(62) - 2._dp/3._dp*mono(63) + 5._dp/3._dp*mono(64) + &
     &  8._dp/3._dp*mono(69) - 70._dp/3._dp*mono(70) + 93._dp/2._dp*mono(71) - 187._dp/4._dp*mono(72) + 40._dp/3._dp* &
     & mono(73) + 21._dp/2._dp*mono(74) - 31._dp/4._dp*mono(75) + mono(76) + 1._dp/6._dp*mono(77) + 2._dp/3._dp* &
     & mono(85) - 14._dp/3._dp*mono(86) + 25._dp/6._dp*mono(87) - 1._dp/3._dp*mono(88) - 2._dp/3._dp*mono(89) + &
     &  1._dp/6._dp*mono(90)))))) + Ca_col*(g4eval(1)*(5 - 6*mono(1) + 2*mono(2) + mono(14)) + g4eval(2)*(5 - 6*mono(1) + &
     &  2*mono(2) + mono(14)) + g4eval(3)*(-5._dp/2._dp + 3*mono(1) - mono(2) - 1._dp/2._dp*mono(14)) + g3eval(1)* &
     & logeval(6)*(-5._dp/2._dp + 3*mono(1) - mono(2) - 1._dp/2._dp*mono(14)) + g3eval(1)*logeval(5)*(5._dp/2._dp - &
     &  3*mono(1) + mono(2) + 1._dp/2._dp*mono(14)) + g2eval(4)*logeval(5)*logeval(6)*(2*mono(14) - 2*mono(1)* &
     & mono(14)) + g3eval(15)*logeval(5)*(-2*mono(14) + 2*mono(1)*mono(14)) + logeval(2)*(logeval(5)*logeval(6)* &
     & (5._dp/2._dp - 3*mono(1) + mono(2) + 1._dp/2._dp*mono(14)) + logeval(6)**2*(-5._dp/4._dp + 3._dp/2._dp* &
     & mono(1) - 1._dp/2._dp*mono(2) - 1._dp/4._dp*mono(14))) + g3eval(5)*(logeval(1)*(-19._dp/2._dp + 8*mono(1) - &
     &  mono(2) - 5._dp/2._dp*mono(14)) + logeval(2)*(-5._dp/2._dp + 3*mono(1) - mono(2) - 1._dp/2._dp*mono(14)) + &
     &  logeval(3)*(1._dp/2._dp - mono(1) + mono(2) + 1._dp/2._dp*mono(14)) + logeval(6)*(33._dp/2._dp - 14*mono(1) + &
     &  mono(2) + 19._dp/2._dp*mono(14) - 6*mono(15))) + g4eval(32)*(-1 + 2*mono(1) - 2*mono(2) - mono(14) + 4* &
     & mono(15) - 4*mono(16)) + g4eval(31)*(-3._dp/2._dp + 3*mono(1) - 3*mono(2) - 3._dp/2._dp*mono(14) + 4* &
     & mono(15) - 4*mono(16)) + g4eval(12)*(-2 + 4*mono(1) - 4*mono(2) + 4*mono(14) - 5*mono(15) - mono(16)) + &
     &  g4eval(27)*(3._dp/2._dp - 3*mono(1) + 3*mono(2) + 3._dp/2._dp*mono(14) - 4*mono(15) + 4*mono(16)) + &
     &  g4eval(30)*(3._dp/2._dp - 3*mono(1) + 3*mono(2) + 3._dp/2._dp*mono(14) - 4*mono(15) + 4*mono(16)) + &
     &  g3eval(6)*logeval(3)*(3._dp/2._dp - 3*mono(1) + 3*mono(2) + 3._dp/2._dp*mono(14) - 4*mono(15) + 4*mono(16)) + &
     &  logeval(3)*(logeval(5)*(logeval(6)*(-1 + 2*mono(1) - 2*mono(2) - mono(14)) + logeval(5)*(-1._dp/4._dp + &
     &  1._dp/2._dp*mono(1) - 1._dp/2._dp*mono(2) - 1._dp/4._dp*mono(14) + mono(15) - mono(16))) + logeval(6)**2* &
     & (3._dp/2._dp - 3*mono(1) + 3*mono(2) + 3._dp/2._dp*mono(14) - 2*mono(15) + 2*mono(16))) + g3eval(4)* &
     & (logeval(5)*(-4*mono(14) + mono(1)*(6*mono(14) - 2*mono(1)*mono(14))) + logeval(1)*(-4 - 10*mono(14) + &
     &  mono(1)*(4 + 10*mono(14) - 3*mono(15)) + 3*mono(15)) + logeval(6)*(5 - 6*mono(1) + 2*mono(2) + 9*mono(14) - &
     &  12*mono(15) + 4*mono(16))) + g3eval(10)*(logeval(5)*(5 - 4*mono(1) + mono(14) + 4*mono(15) - 4*mono(16)) + &
     &  logeval(6)*(-15 + 12*mono(1) - 3*mono(14) - 4*mono(15) + 4*mono(16))) + logeval(1)*(logeval(3)*(logeval(5)* &
     & (1._dp/2._dp - mono(1) + mono(2) + 1._dp/2._dp*mono(14)) + logeval(6)*(-5._dp/2._dp + 5*mono(1) - 5*mono(2) - &
     &  5._dp/2._dp*mono(14) + 4*mono(15) - 4*mono(16))) + logeval(2)*(logeval(5)*(4*mono(14) + mono(1)*(-6* &
     & mono(14) + 2*mono(1)*mono(14))) + logeval(6)*(-5 + 6*mono(1) - 2*mono(2) - 9*mono(14) + 12*mono(15) - 4* &
     & mono(16))) + logeval(1)*logeval(2)*(5 - 6*mono(1) + 2*mono(2) + 8*mono(14) - 21._dp/2._dp*mono(15) + 7._dp/ &
     & 2._dp*mono(16))) + g3eval(12)*(logeval(6)*(-1 + 2*mono(1) - 2*mono(2) - mono(14) + 4*mono(15) - 4*mono(16)) + &
     &  logeval(5)*(1 - 2*mono(1) + 2*mono(2) + mono(14) - 4*mono(15) + 4*mono(16)) + inv(2)*inv(5)*inv(8)*(30* &
     & mono(2) - 79*mono(3) + 469._dp/6._dp*mono(4) - 407._dp/12._dp*mono(5) + 65._dp/12._dp*mono(6) + 2*mono(14) + &
     &  24*mono(15) - 79._dp/2._dp*mono(16) - 64._dp/3._dp*mono(17) + 919._dp/12._dp*mono(18) - 643._dp/12._dp* &
     & mono(19) + 79._dp/6._dp*mono(20) + 2*mono(28) + 27*mono(29) - 189._dp/2._dp*mono(30) + 225._dp/2._dp* &
     & mono(31) - 307._dp/6._dp*mono(32) - 47._dp/12._dp*mono(33) + 97._dp/12._dp*mono(34) - 5*mono(43) + 7* &
     & mono(44) + 35._dp/6._dp*mono(45) - 211._dp/12._dp*mono(46) + 97._dp/12._dp*mono(47) + 1._dp/3._dp*mono(48) - &
     &  mono(59) + 1._dp/3._dp*mono(61))) + inv(2)*(1._dp/2._dp - 643._dp/36._dp*mono(1) + 1117._dp/36._dp*mono(2) - &
     &  397._dp/27._dp*mono(3) + 1._dp/2._dp*mono(14) + 205._dp/36._dp*mono(15) - 193._dp/12._dp*mono(16) + &
     &  logeval(1)*logeval(3)*mono(1)*(33._dp/2._dp - 103._dp/4._dp*mono(1) + 45._dp/4._dp*mono(2) + 49._dp/2._dp* &
     & mono(14) - 167._dp/4._dp*mono(15) + 77._dp/4._dp*mono(16)) + 239._dp/27._dp*mono(17) + logeval(3)*(-3._dp/ &
     & 4._dp - 145._dp/6._dp*mono(1) + 551._dp/12._dp*mono(2) - 209._dp/9._dp*mono(3) - 3._dp/4._dp*mono(14) + 1._dp/ &
     & 2._dp*mono(15) - 41._dp/12._dp*mono(16) + 13._dp/9._dp*mono(17) + inv(5)*inv(9)*logeval(3)*mono(1)*(-21._dp/ &
     & 2._dp*mono(3) + 16*mono(4) - 41._dp/6._dp*mono(5) + mono(14) - 181._dp/4._dp*mono(15) + 397._dp/4._dp* &
     & mono(16) - 1249._dp/12._dp*mono(17) + 259._dp/4._dp*mono(18) - 59._dp/3._dp*mono(19) - 41*mono(28) + 147._dp/ &
     & 4._dp*mono(29) + 761._dp/12._dp*mono(30) - 441._dp/4._dp*mono(31) + 719._dp/12._dp*mono(32) - 77._dp/6._dp* &
     & mono(33) - 66*mono(42) + 178*mono(43) - 1079._dp/6._dp*mono(44) + 238._dp/3._dp*mono(45) - 77._dp/6._dp* &
     & mono(46)) + inv(5)*inv(8)*logeval(5)*(18*mono(2) - 45*mono(3) + 259._dp/6._dp*mono(4) - 221._dp/12._dp* &
     & mono(5) + 35._dp/12._dp*mono(6) - 2*mono(14) + 24*mono(15) - 41._dp/2._dp*mono(16) - 88._dp/3._dp*mono(17) + &
     &  677._dp/12._dp*mono(18) - 401._dp/12._dp*mono(19) + 15._dp/2._dp*mono(20) - 2*mono(28) + 37*mono(29) - &
     &  155._dp/2._dp*mono(30) + 437._dp/6._dp*mono(31) - 169._dp/6._dp*mono(32) - 29._dp/12._dp*mono(33) + 17._dp/ &
     & 4._dp*mono(34) + 5*mono(43) - 7*mono(44) + 61._dp/6._dp*mono(45) - 113._dp/12._dp*mono(46) + 17._dp/4._dp* &
     & mono(47) - 1._dp/3._dp*mono(48) + mono(59) - 1._dp/3._dp*mono(61)) + inv(5)*inv(8)*logeval(6)*(-66*mono(2) + &
     &  169*mono(3) - 329._dp/2._dp*mono(4) + 283._dp/4._dp*mono(5) - 45._dp/4._dp*mono(6) + 2*mono(14) - 72* &
     & mono(15) + 161._dp/2._dp*mono(16) + 80*mono(17) - 2273._dp/12._dp*mono(18) + 1445._dp/12._dp*mono(19) - &
     &  169._dp/6._dp*mono(20) + 2*mono(28) - 101*mono(29) + 499._dp/2._dp*mono(30) - 1549._dp/6._dp*mono(31) + &
     &  215._dp/2._dp*mono(32) + 35._dp/4._dp*mono(33) - 199._dp/12._dp*mono(34) - 5*mono(43) + 7*mono(44) - 157._dp/ &
     & 6._dp*mono(45) + 437._dp/12._dp*mono(46) - 199._dp/12._dp*mono(47) + 1._dp/3._dp*mono(48) - mono(59) + 1._dp/ &
     & 3._dp*mono(61)))) - 27._dp/2._dp*inv(8)**2*mastsqrt(2)*mono(1)*sqrteval(2) + inv(8)**2*(5*mastsqrt(2)* &
     & sqrteval(2) + 59._dp/4._dp*mastsqrt(2)*mono(2)*sqrteval(2) - 65._dp/8._dp*mastsqrt(2)*mono(3)*sqrteval(2) + &
     &  9._dp/4._dp*mastsqrt(2)*mono(4)*sqrteval(2) - 1._dp/4._dp*mastsqrt(2)*mono(5)*sqrteval(2) + 9._dp/2._dp* &
     & mastsqrt(2)*mono(14)*sqrteval(2) - 39._dp/4._dp*mastsqrt(2)*mono(15)*sqrteval(2) + 21._dp/2._dp*mastsqrt(2)* &
     & mono(16)*sqrteval(2) - 59._dp/8._dp*mastsqrt(2)*mono(17)*sqrteval(2) + 3*mastsqrt(2)*mono(18)*sqrteval(2) - &
     &  1._dp/2._dp*mastsqrt(2)*mono(19)*sqrteval(2) + 3._dp/2._dp*mastsqrt(2)*mono(28)*sqrteval(2) - 9._dp/4._dp* &
     & mastsqrt(2)*mono(29)*sqrteval(2) + 9._dp/4._dp*mastsqrt(2)*mono(30)*sqrteval(2) - 13._dp/8._dp*mastsqrt(2)* &
     & mono(31)*sqrteval(2) + 3._dp/4._dp*mastsqrt(2)*mono(32)*sqrteval(2) - 1._dp/4._dp*mastsqrt(2)*mono(33)* &
     & sqrteval(2) + 1._dp/2._dp*mastsqrt(2)*mono(44)*sqrteval(2) - 3._dp/8._dp*mastsqrt(2)*mono(45)*sqrteval(2)) + &
     &  inv(9)**2*(mono(43)*(5._dp/2._dp*mastsqrt(3)*sqrteval(3) - 5*mastsqrt(4)*sqrteval(3)) + mono(19)*(1._dp/ &
     & 2._dp*mastsqrt(3)*sqrteval(3) - mastsqrt(4)*sqrteval(3)) + mono(42)*(-(mastsqrt(3)*sqrteval(3)) + 2* &
     & mastsqrt(4)*sqrteval(3)) + mono(18)*(-2*mastsqrt(3)*sqrteval(3) + 4*mastsqrt(4)*sqrteval(3)) + mono(28)*(-3* &
     & mastsqrt(3)*sqrteval(3) + 6*mastsqrt(4)*sqrteval(3)) + mono(30)*(-19._dp/2._dp*mastsqrt(3)*sqrteval(3) + 19* &
     & mastsqrt(4)*sqrteval(3)) + mono(29)*(35._dp/4._dp*mastsqrt(3)*sqrteval(3) - 35._dp/2._dp*mastsqrt(4)* &
     & sqrteval(3)) + mono(5)*(1._dp/4._dp*mastsqrt(3)*sqrteval(3) - 1._dp/2._dp*mastsqrt(4)*sqrteval(3)) + mono(15)* &
     & (1._dp/4._dp*mastsqrt(3)*sqrteval(3) - 1._dp/2._dp*mastsqrt(4)*sqrteval(3)) + mono(33)*(1._dp/4._dp* &
     & mastsqrt(3)*sqrteval(3) - 1._dp/2._dp*mastsqrt(4)*sqrteval(3)) + mono(4)*(-1._dp/4._dp*mastsqrt(3)* &
     & sqrteval(3) + 1._dp/2._dp*mastsqrt(4)*sqrteval(3)) + mono(16)*(-7._dp/4._dp*mastsqrt(3)*sqrteval(3) + 7._dp/ &
     & 2._dp*mastsqrt(4)*sqrteval(3)) + mono(32)*(-7._dp/4._dp*mastsqrt(3)*sqrteval(3) + 7._dp/2._dp*mastsqrt(4)* &
     & sqrteval(3)) + mono(44)*(-7._dp/4._dp*mastsqrt(3)*sqrteval(3) + 7._dp/2._dp*mastsqrt(4)*sqrteval(3)) + &
     &  mono(31)*(45._dp/8._dp*mastsqrt(3)*sqrteval(3) - 45._dp/4._dp*mastsqrt(4)*sqrteval(3)) + mono(17)*(27._dp/ &
     & 8._dp*mastsqrt(3)*sqrteval(3) - 27._dp/4._dp*mastsqrt(4)*sqrteval(3)) + mono(45)*(3._dp/8._dp*mastsqrt(3)* &
     & sqrteval(3) - 3._dp/4._dp*mastsqrt(4)*sqrteval(3)) + mono(3)*(1._dp/8._dp*mastsqrt(3)*sqrteval(3) - 1._dp/ &
     & 4._dp*mastsqrt(4)*sqrteval(3)))))) + Cf_col*(LL*(LL*inv(4)*(3._dp/8._dp - 1._dp/2._dp*mono(1) + logeval(1)*(- &
     & 3._dp/4._dp + 3._dp/2._dp*mono(1) - mono(2)) + logeval(3)*(1._dp/2._dp - mono(1) + mono(2))) + inv(4)* &
     & (g3eval(10)*(-3._dp/2._dp + 3*mono(1) - 2*mono(2)) + logeval(5)*logeval(6)*(-3._dp/2._dp + 3*mono(1) - 2* &
     & mono(2)) + logeval(6)**2*(3._dp/4._dp - 3._dp/2._dp*mono(1) + mono(2)) + g3eval(6)*(2 - 4*mono(1) + 2* &
     & mono(2)) + g3eval(5)*(3._dp/2._dp - 3*mono(1) + 2*mono(2)) + g3eval(12)*(1 - 2*mono(1) + 2*mono(2)) + zeta2* &
     & (5._dp/2._dp - 5*mono(1) + 4*mono(2)) + logeval(3)*(1 - 5*mono(1) + logeval(3)*(-3._dp/2._dp + 3*mono(1) - 3* &
     & mono(2)) + logeval(6)*(-1 + 2*mono(1) - 2*mono(2)) + 7*mono(2)) + logeval(1)*(logeval(1)*(-3._dp/2._dp + 3* &
     & mono(1) - 2*mono(2)) + logeval(6)*(3._dp/2._dp - 3*mono(1) + 2*mono(2)) + logeval(3)*(2 - 4*mono(1) + 4* &
     & mono(2))) + inv(4)*(inv(5)*mono(1) + inv(5)*(-3._dp/4._dp*mono(2) - 5._dp/2._dp*mono(3) + 3._dp/4._dp* &
     & mono(14) + 1._dp/2._dp*mono(15) - 1._dp/4._dp*mono(16) - 11._dp/2._dp*mono(17) + 3._dp/4._dp*mono(28) + 5._dp/ &
     & 2._dp*mono(29) - 11._dp/2._dp*mono(30)) + inv(4)*(g2eval(4)*(-1._dp/4._dp + mono(1) - 2*mono(2) + 3._dp/2._dp* &
     & mono(14) - 5*mono(15) + mono(16) - 5._dp/4._dp*mono(28)) + logeval(1)*(-2 + 6*mono(1) - 5*mono(2) - 6* &
     & mono(14) + 19*mono(15) - 15*mono(16) - mono(28) + 7*mono(29) - 7*mono(30)) + logeval(5)*(6*mono(1)*mono(14) - &
     &  4*mono(2)*mono(14) + mono(14)*(-3._dp/2._dp + 2*mono(14) - mono(15) + 1._dp/2._dp*mono(28) - mono(29) + &
     &  mono(30))) + logeval(6)*(-3._dp/4._dp + mono(1) - 4*mono(15) + 4*mono(16) - 11._dp/4._dp*mono(28) + 2* &
     & mono(29) - 1._dp/2._dp*mono(42) + mono(43) - mono(44)))))) + inv(4)*(g4eval(28)*(-1 + 2*mono(1) - 2*mono(2)) + &
     &  logeval(3)**2*(logeval(5)*(-1 + 2*mono(1) - 2*mono(2)) + logeval(6)*(5._dp/2._dp - 5*mono(1) + 5*mono(2)) + &
     &  logeval(3)*(11._dp/12._dp - 11._dp/6._dp*mono(1) + 11._dp/6._dp*mono(2))) + logeval(1)*(logeval(3)**2*(- &
     & 3._dp/2._dp + 3*mono(1) - 3*mono(2)) + logeval(1)*logeval(3)*(5._dp/4._dp - 5._dp/2._dp*mono(1) + 5._dp/2._dp* &
     & mono(2)) + inv(8)**2*inv(9)**2*logeval(2)*(64*mono(3)*mono(14) - 200*mono(4)*mono(14) + 304*mono(5)*mono(14) - &
     &  274*mono(6)*mono(14) + 150*mono(7)*mono(14) - 46*mono(8)*mono(14) + 6*mono(9)*mono(14) + mono(14)*(64* &
     & mono(15) - 160*mono(16) + 352*mono(17) - 576*mono(18) + 548*mono(19) - 270*mono(20) + 66*mono(21) - 10* &
     & mono(22) + 2*mono(23) + 128*mono(28) - 512*mono(29) + 1440*mono(30) - 2944*mono(31) + 4024*mono(32) - 3448* &
     & mono(33) + 1810*mono(34) - 578*mono(35) + 118*mono(36) - 14*mono(37) + 64*mono(44) - 32*mono(45) - 48* &
     & mono(46) - 92*mono(47) + 294*mono(48) - 242*mono(49) + 82*mono(50) - 10*mono(51) + 32*mono(60) - 48*mono(61) + &
     &  24*mono(62) - 4*mono(63)))) + g3eval(4)*inv(8)**2*inv(9)**2*(-64*mono(3)*mono(14) + 200*mono(4)*mono(14) - &
     &  304*mono(5)*mono(14) + 274*mono(6)*mono(14) - 150*mono(7)*mono(14) + 46*mono(8)*mono(14) - 6*mono(9)* &
     & mono(14) + mono(14)*(-64*mono(15) + 160*mono(16) - 352*mono(17) + 576*mono(18) - 548*mono(19) + 270*mono(20) - &
     &  66*mono(21) + 10*mono(22) - 2*mono(23) - 128*mono(28) + 512*mono(29) - 1440*mono(30) + 2944*mono(31) - 4024* &
     & mono(32) + 3448*mono(33) - 1810*mono(34) + 578*mono(35) - 118*mono(36) + 14*mono(37) - 64*mono(44) + 32* &
     & mono(45) + 48*mono(46) + 92*mono(47) - 294*mono(48) + 242*mono(49) - 82*mono(50) + 10*mono(51) - 32*mono(60) + &
     &  48*mono(61) - 24*mono(62) + 4*mono(63))) + inv(4)*(g4eval(27)*(1 - 2*mono(1) + 2*mono(2) + mono(14)) + &
     &  g4eval(32)*mono(1)*(-4*mono(14) + 4*mono(1)*mono(14)) + g4eval(12)*(-12*mono(14) + mono(1)*(18*mono(14) - 6* &
     & mono(1)*mono(14))) + g4eval(3)*(-4*mono(14) + mono(1)*(6*mono(14) - 2*mono(1)*mono(14))) + g3eval(1)* &
     & logeval(6)*(-4*mono(14) + mono(1)*(6*mono(14) - 2*mono(1)*mono(14))) + g3eval(1)*logeval(5)*(4*mono(14) + &
     &  mono(1)*(-6*mono(14) + 2*mono(1)*mono(14))) + g4eval(1)*(8*mono(14) + mono(1)*(-12*mono(14) + 4*mono(1)* &
     & mono(14))) + g4eval(2)*(8*mono(14) + mono(1)*(-12*mono(14) + 4*mono(1)*mono(14))) + logeval(2)*(logeval(6)**2* &
     & (-2*mono(14) + mono(1)*(3*mono(14) - mono(1)*mono(14))) + logeval(5)*logeval(6)*(4*mono(14) + mono(1)*(-6* &
     & mono(14) + 2*mono(1)*mono(14)))) + g3eval(4)*(logeval(6)*(-8*mono(14) + mono(1)*(12*mono(14) - 4*mono(1)* &
     & mono(14))) + logeval(5)*(8*mono(14) + mono(1)*(-12*mono(14) + 4*mono(1)*mono(14))) + logeval(1)*(12*mono(14) + &
     &  mono(1)*(-18*mono(14) + 6*mono(1)*mono(14)))) + g3eval(5)*(logeval(2)*(-4*mono(14) + mono(1)*(6*mono(14) - 2* &
     & mono(1)*mono(14))) + logeval(3)*(-2 + 4*mono(1) - 4*mono(2) - 2*mono(14) + 2*mono(15) - 2*mono(16))) + &
     &  g3eval(6)*logeval(3)*(-2 + 4*mono(1) - 4*mono(2) - 2*mono(14) + 6*mono(15) - 6*mono(16)) + g4eval(31)*(-2 + &
     &  4*mono(1) - 4*mono(2) - 2*mono(14) + 2*mono(15) - 2*mono(16)) + g4eval(30)*(2 - 4*mono(1) + 4*mono(2) + 2* &
     & mono(14) - 2*mono(15) + 2*mono(16)) + zeta2*(logeval(2)*(8*mono(14) + mono(1)*(-12*mono(14) + 4*mono(1)* &
     & mono(14))) + logeval(3)*(-4 + 8*mono(1) - 8*mono(2) - 4*mono(14) + 12*mono(15) - 12*mono(16)) + logeval(5)*(- &
     & 5._dp/2._dp + 5*mono(1) - 4*mono(2) - 13._dp/2._dp*mono(14) + 3*mono(15) + 2*mono(16))) + logeval(1)* &
     & (logeval(1)*logeval(2)*(-6*mono(14) + mono(1)*(9*mono(14) - 3*mono(1)*mono(14))) + logeval(2)*(logeval(5)*(-8* &
     & mono(14) + mono(1)*(12*mono(14) - 4*mono(1)*mono(14))) + logeval(6)*(8*mono(14) + mono(1)*(-12*mono(14) + 4* &
     & mono(1)*mono(14)))) + logeval(3)*(21._dp/4._dp - 18*mono(1) + 41._dp/2._dp*mono(2) + 21._dp/4._dp*mono(14) + &
     &  logeval(5)*mono(1)*(-2*mono(14) + 2*mono(1)*mono(14)) - 14*mono(15) + logeval(6)*(-2 + 4*mono(1) - 4* &
     & mono(2) - 2*mono(14) + 6*mono(15) - 6*mono(16)) + 33._dp/2._dp*mono(16))) + inv(7)*(3._dp/2._dp*inv(5)* &
     & mono(1) + inv(5)*(-39._dp/8._dp*mono(2) + 5*mono(3) + 5._dp/4._dp*mono(14) - 1._dp/8._dp*mono(15) - 307._dp/ &
     & 8._dp*mono(16) + 377._dp/8._dp*mono(17) - 5*mono(18) + 15._dp/4._dp*mono(28) - 315._dp/8._dp*mono(29) - &
     &  149._dp/8._dp*mono(30) + 729._dp/8._dp*mono(31) - 32*mono(32) + 5._dp/2._dp*mono(42) - 259._dp/4._dp* &
     & mono(43) + 767._dp/8._dp*mono(44) - 32*mono(45))) + g3eval(12)*(4*inv(5)*inv(8)**2*mono(1) + logeval(5)*(2 - &
     &  4*mono(1) + 4*mono(2) + 2*mono(14)) + logeval(6)*(-3 + 6*mono(1) - 6*mono(2) - 3*mono(14) + 2*mono(15) - 2* &
     & mono(16)) + inv(5)*inv(8)**2*(8*mono(2) - 18*mono(3) + 6*mono(4) + 17._dp/4._dp*mono(5) - 3*mono(6) + 1._dp/ &
     & 2._dp*mono(7) + 20*mono(14) - 44*mono(15) - 98*mono(16) + 406*mono(17) - 1971._dp/4._dp*mono(18) + 1157._dp/ &
     & 4._dp*mono(19) - 86*mono(20) + 21._dp/2._dp*mono(21) + 12*mono(28) - 192*mono(29) + 478*mono(30) - 497* &
     & mono(31) + 753._dp/4._dp*mono(32) + 317._dp/4._dp*mono(33) - 171._dp/2._dp*mono(34) + 39._dp/2._dp*mono(35) - &
     &  8*mono(42) - 18*mono(43) + 63*mono(44) - 149*mono(45) + 727._dp/4._dp*mono(46) - 365._dp/4._dp*mono(47) + 7* &
     & mono(48) + 19._dp/2._dp*mono(49) - 2*mono(57) - 9*mono(58) + 2*mono(59) + 27._dp/4._dp*mono(60) - 27._dp/ &
     & 2._dp*mono(61) + 19._dp/2._dp*mono(62) - 2*mono(72))) + logeval(3)*(inv(5)*inv(9)*(-3._dp/4._dp*mono(3) + &
     &  9._dp/4._dp*mono(4) + 2*mono(5) - mono(15) + 29._dp/4._dp*mono(16) + 7._dp/4._dp*mono(17) - 51._dp/2._dp* &
     & mono(18) + 28*mono(19) - 5*mono(28) + 16*mono(29) - 189._dp/2._dp*mono(30) + 663._dp/4._dp*mono(31) - 391._dp/ &
     & 4._dp*mono(32) + 26*mono(33) - 5*mono(42) - 79*mono(43) + 745._dp/4._dp*mono(44) - 499._dp/4._dp*mono(45) + &
     &  26*mono(46)) + inv(5)*inv(9)**2*logeval(3)*(-11._dp/4._dp*mono(5) + 17._dp/2._dp*mono(6) - 21._dp/2._dp* &
     & mono(7) - 49._dp/2._dp*mono(17) + 365._dp/4._dp*mono(18) - 155*mono(19) + 413._dp/4._dp*mono(20) - 34* &
     & mono(21) - 48*mono(29) + 411._dp/2._dp*mono(30) - 444*mono(31) + 1045._dp/2._dp*mono(32) - 414*mono(33) + 186* &
     & mono(34) - 73._dp/2._dp*mono(35) - 56*mono(42) + 210*mono(43) - 625._dp/2._dp*mono(44) + 98*mono(45) + &
     &  619._dp/4._dp*mono(46) - 357._dp/2._dp*mono(47) + 313._dp/4._dp*mono(48) - 13*mono(49) - 56*mono(56) + 290* &
     & mono(57) - 646*mono(58) + 1419._dp/2._dp*mono(59) - 809._dp/2._dp*mono(60) + 461._dp/4._dp*mono(61) - 13* &
     & mono(62)) + logeval(5)*(44*inv(5)*inv(8)**2*mono(1) + logeval(6)*(2 - 4*mono(1) + 4*mono(2) + 2*mono(14)) + &
     &  logeval(5)*mono(1)*(-mono(14) + mono(1)*mono(14)) + inv(5)*inv(8)**2*(-248*mono(2) + 554*mono(3) - 598* &
     & mono(4) + 1339._dp/4._dp*mono(5) - 94*mono(6) + 21._dp/2._dp*mono(7) + 28*mono(14) - 164*mono(15) + 458* &
     & mono(16) - 558*mono(17) + 1055._dp/4._dp*mono(18) + 215._dp/4._dp*mono(19) - 88*mono(20) + 41._dp/2._dp* &
     & mono(21) + 20*mono(28) + 26*mono(30) - 175*mono(31) + 1199._dp/4._dp*mono(32) - 777._dp/4._dp*mono(33) + &
     &  79._dp/2._dp*mono(34) + 15._dp/2._dp*mono(35) - 8*mono(42) + 82*mono(43) - 167*mono(44) + 189*mono(45) - &
     &  351._dp/4._dp*mono(46) - 71._dp/4._dp*mono(47) + 33*mono(48) - 9._dp/2._dp*mono(49) + 2*mono(57) + mono(58) + &
     &  22*mono(59) - 155._dp/4._dp*mono(60) + 51._dp/2._dp*mono(61) - 5._dp/2._dp*mono(62) - 2*mono(63) + 2* &
     & mono(72) - mono(73) + 2*mono(74) - 2*mono(75))) + logeval(6)*(-60*inv(5)*inv(8)**2*mono(1) + logeval(6)*(- &
     & 1._dp/2._dp + mono(1) - mono(2) - 1._dp/2._dp*mono(14) - mono(15) + mono(16)) + inv(5)*inv(8)**2*(360* &
     & mono(2) - 850*mono(3) + 950*mono(4) - 2175._dp/4._dp*mono(5) + 155*mono(6) - 35._dp/2._dp*mono(7) - 44* &
     & mono(14) + 260*mono(15) - 642*mono(16) + 606*mono(17) - 291._dp/4._dp*mono(18) - 1199._dp/4._dp*mono(19) + &
     &  208*mono(20) - 83._dp/2._dp*mono(21) - 36*mono(28) + 112*mono(29) - 330*mono(30) + 567*mono(31) - 2235._dp/ &
     & 4._dp*mono(32) + 889._dp/4._dp*mono(33) + 21._dp/2._dp*mono(34) - 57._dp/2._dp*mono(35) + 8*mono(42) - 82* &
     & mono(43) + 159*mono(44) - 141*mono(45) - 45._dp/4._dp*mono(46) + 351._dp/4._dp*mono(47) - 49*mono(48) - 5._dp/ &
     & 2._dp*mono(49) - 2*mono(57) - mono(58) - 22*mono(59) + 151._dp/4._dp*mono(60) - 41._dp/2._dp*mono(61) - 9._dp/ &
     & 2._dp*mono(62) + 2*mono(63) - 2*mono(72) + mono(73) - 2*mono(74) + 2*mono(75)))) + inv(4)*(2*g4eval(21)* &
     & mono(14)**2 + mono(1)*(-2*g4eval(21)*mono(1)*mono(14) + mono(14)*(2*g4eval(21) - 2*g4eval(21)*mono(14))) + &
     &  g4eval(41)*(-2 + 4*mono(1) - 4*mono(2) - 4*mono(15) - 2*mono(28)) + g4eval(43)*(1 - 2*mono(1) + 2*mono(2) - &
     &  3*mono(14) + 8*mono(15) - 3*mono(16) + mono(28)) + g4eval(42)*(1 - 2*mono(1) + 2*mono(2) + 3*mono(14) - 4* &
     & mono(15) + 3*mono(16) + mono(28)) + g4eval(47)*(-3 + 6*mono(1) - 6*mono(2) + 7*mono(14) - 16*mono(15) + 3* &
     & mono(16) + mono(28) - 4*mono(29)) + g4eval(38)*(-2 + 4*mono(1) - 4*mono(2) + 4*mono(14) - 8*mono(15) + 2* &
     & mono(28) - 4*mono(29)) + g4eval(48)*(-2 + 4*mono(1) - 4*mono(2) - mono(14) - 3*mono(16) - 2*mono(29)) + &
     &  g4eval(40)*(1 - 2*mono(1) + 2*mono(2) + 4*mono(14) - 8*mono(15) + 6*mono(16) - mono(28) + 2*mono(29)) + &
     &  g4eval(39)*(3 - 6*mono(1) + 6*mono(2) - 7*mono(14) + 16*mono(15) - 3*mono(16) - mono(28) + 4*mono(29)) + &
     &  g4eval(46)*(3 - 6*mono(1) + 6*mono(2) - 7*mono(14) + 16*mono(15) - 3*mono(16) - mono(28) + 4*mono(29)) + &
     &  g3eval(13)*(-2 + 11._dp/2._dp*mono(14) - 3*mono(15) + mono(28) + 7._dp/2._dp*mono(29) + mono(1)*(2 - 11._dp/ &
     & 2._dp*mono(14) + 3*mono(15) - mono(28) - 7._dp/2._dp*mono(29))) + g2eval(2)*logeval(6)*(2 - 11._dp/2._dp* &
     & mono(14) + 3*mono(15) - mono(28) - 7._dp/2._dp*mono(29) + mono(1)*(-2 + 11._dp/2._dp*mono(14) - 3*mono(15) + &
     &  mono(28) + 7._dp/2._dp*mono(29))) + g4eval(16)*(-5 + 10*mono(1) - 6*mono(2) - 30*mono(14) + 49*mono(15) - 21* &
     & mono(16) - 15*mono(28) + 19*mono(29) - 5*mono(30)) + g4eval(26)*(5._dp/2._dp - 5*mono(1) + 4*mono(2) + 10* &
     & mono(14) - 10*mono(15) + 3*mono(16) + 13._dp/2._dp*mono(28) - 3*mono(29) - 2*mono(30)) + g4eval(22)*(-1 + 2* &
     & mono(1) - 18*mono(14) + 30*mono(15) - 10*mono(16) - 9*mono(28) + 12*mono(29) - 2*mono(30)) + g4eval(24)*(-6 + &
     &  12*mono(1) - 10*mono(2) + mono(14) - 7*mono(15) - 2*mono(16) - 2*mono(28) - mono(29) - mono(30)) + &
     &  g4eval(23)*(1._dp/2._dp - mono(1) + 9*mono(14) - 15*mono(15) + 5*mono(16) + 9._dp/2._dp*mono(28) - 6* &
     & mono(29) + mono(30)) + g3eval(9)*logeval(6)*(1._dp/2._dp - mono(1) + 9*mono(14) - 15*mono(15) + 5*mono(16) + &
     &  9._dp/2._dp*mono(28) - 6*mono(29) + mono(30)) + g4eval(25)*(6 - 12*mono(1) + 10*mono(2) - mono(14) + 7* &
     & mono(15) + 2*mono(16) + 2*mono(28) + mono(29) + mono(30)) + g4eval(9)*(3._dp/2._dp - 3*mono(1) + 2*mono(2) + &
     &  8*mono(14) - 11*mono(15) + 4*mono(16) + 15._dp/2._dp*mono(28) - 10*mono(29) + 3*mono(30)) + g4eval(13)*(- &
     & 3._dp/2._dp + 3*mono(1) - 2*mono(2) - mono(14) + mono(15) - mono(16) + 5._dp/2._dp*mono(28) - 6*mono(29) + 3* &
     & mono(30)) + g4eval(20)*(3._dp/2._dp - 3*mono(1) + 2*mono(2) + 8*mono(14) - 18*mono(15) + 11*mono(16) + 3._dp/ &
     & 2._dp*mono(28) - 5*mono(29) + 4*mono(30)) + g4eval(19)*(-5._dp/2._dp + 5*mono(1) - mono(2) - 6*mono(14) + 6* &
     & mono(15) + 3*mono(16) - 5._dp/2._dp*mono(28) - mono(29) + 5*mono(30)) + g4eval(14)*(-11._dp/2._dp + 11* &
     & mono(1) - 9*mono(2) + 10*mono(14) - 33*mono(15) + 16*mono(16) - 3._dp/2._dp*mono(28) - 10*mono(29) + 8* &
     & mono(30)) + zeta3*(-3._dp/2._dp + 3*mono(1) - mono(2) - 2*mono(14) - 17*mono(15) + 20*mono(16) - 23._dp/2._dp* &
     & mono(28) + 2*mono(29) + 10*mono(30)) + g3eval(18)*(logeval(6)*(-3 + 6*mono(1) - 6*mono(2) + 7*mono(14) - 16* &
     & mono(15) + 3*mono(16) + mono(28) - 4*mono(29)) + logeval(5)*(3 - 6*mono(1) + 6*mono(2) - 7*mono(14) + 16* &
     & mono(15) - 3*mono(16) - mono(28) + 4*mono(29)) + inv(9)**2*(-1._dp/4._dp*mono(4) - 4*mono(5) + 4*mono(6) + 8* &
     & mono(16) - 46*mono(17) + 70*mono(18) - 30*mono(19) - mono(20) + 12*mono(28) - 94*mono(29) + 219*mono(30) - &
     &  140*mono(31) - 49._dp/2._dp*mono(32) + 48*mono(33) - 14*mono(34) - 64*mono(42) + 388*mono(43) - 646* &
     & mono(44) + 512*mono(45) - 236*mono(46) + 66*mono(47) - 9*mono(48) + 148*mono(56) - 374*mono(57) + 403* &
     & mono(58) - 228*mono(59) + 267._dp/4._dp*mono(60) - 8*mono(61) + 16*mono(69) - 24*mono(70) + 12*mono(71) - 2* &
     & mono(72))) + g3eval(20)*inv(9)**2*(-3._dp/4._dp*mono(4) - 7._dp/2._dp*mono(16) + 7._dp/2._dp*mono(17) + 9._dp/ &
     & 2._dp*mono(18) - 11._dp/2._dp*mono(19) - 8*mono(28) + 16*mono(29) + 38*mono(30) - 181._dp/2._dp*mono(31) + 74* &
     & mono(32) - 67._dp/2._dp*mono(33) + 15._dp/2._dp*mono(34) + 84*mono(42) - 252*mono(43) + 869._dp/2._dp* &
     & mono(44) - 963._dp/2._dp*mono(45) + 639._dp/2._dp*mono(46) - 221._dp/2._dp*mono(47) + 15*mono(48) + 228* &
     & mono(56) - 772*mono(57) + 1125*mono(58) - 1739._dp/2._dp*mono(59) + 1483._dp/4._dp*mono(60) - 165._dp/2._dp* &
     & mono(61) + 15._dp/2._dp*mono(62) + 16*mono(69) - 24*mono(70) + 12*mono(71) - 2*mono(72)) + g3eval(19)*inv(9)** &
     & 2*(3._dp/2._dp*mono(4) + 7*mono(16) - 7*mono(17) - 9*mono(18) + 11*mono(19) + 16*mono(28) - 32*mono(29) - 76* &
     & mono(30) + 181*mono(31) - 148*mono(32) + 67*mono(33) - 15*mono(34) - 168*mono(42) + 504*mono(43) - 869* &
     & mono(44) + 963*mono(45) - 639*mono(46) + 221*mono(47) - 30*mono(48) - 456*mono(56) + 1544*mono(57) - 2250* &
     & mono(58) + 1739*mono(59) - 1483._dp/2._dp*mono(60) + 165*mono(61) - 15*mono(62) - 32*mono(69) + 48*mono(70) - &
     &  24*mono(71) + 4*mono(72)) + g3eval(6)*(logeval(5)*(5._dp/2._dp - 5*mono(1) + 4*mono(2) + 4*mono(15) - &
     &  mono(16) + 5._dp/2._dp*mono(28) - mono(29)) + logeval(6)*(-9._dp/2._dp + 9*mono(1) - 6*mono(2) - 4*mono(14) + &
     &  4*mono(15) - 3*mono(16) - 9._dp/2._dp*mono(28) + 5*mono(29) - 2*mono(30)) + logeval(1)*(4 - 8*mono(1) + 5* &
     & mono(2) + 4*mono(14) - 4*mono(15) + 2*mono(16) + 4*mono(28) - 4*mono(29) + mono(30)) + inv(5)*inv(9)**2*(- &
     & 11._dp/4._dp*mono(5) + 13*mono(6) - 35._dp/2._dp*mono(7) - 29._dp/2._dp*mono(17) + 451._dp/4._dp*mono(18) - &
     &  435._dp/2._dp*mono(19) + 102*mono(20) - 19*mono(21) - 32*mono(29) + 551._dp/2._dp*mono(30) - 1097._dp/2._dp* &
     & mono(31) + 213*mono(32) + 88*mono(33) - 185._dp/2._dp*mono(34) + 24*mono(35) + 16*mono(42) + 318*mono(43) - &
     &  1437*mono(44) + 1994*mono(45) - 1518*mono(46) + 757*mono(47) - 475._dp/2._dp*mono(48) + 35*mono(49) + 292* &
     & mono(56) - 1484*mono(57) + 4743._dp/2._dp*mono(58) - 3505._dp/2._dp*mono(59) + 588*mono(60) - 57._dp/4._dp* &
     & mono(61) - 93._dp/2._dp*mono(62) + 19._dp/2._dp*mono(63) - 108*mono(69) + 86*mono(70) + 244*mono(71) - &
     &  881._dp/2._dp*mono(72) + 1145._dp/4._dp*mono(73) - 169._dp/2._dp*mono(74) + 19._dp/2._dp*mono(75))) + &
     &  g3eval(15)*(logeval(5)*(-2 + 4*mono(1) - 4*mono(2) + 4*mono(14) - 8*mono(15) + 2*mono(28) - 4*mono(29)) + &
     &  logeval(6)*(2 - 4*mono(1) + 4*mono(2) - 4*mono(14) + 8*mono(15) - 2*mono(28) + 4*mono(29)) + inv(5)*inv(9)** &
     & 2*(-11._dp/2._dp*mono(5) + 16*mono(6) - 18*mono(7) - 39*mono(17) + 323._dp/2._dp*mono(18) - 525._dp/2._dp* &
     & mono(19) + 133*mono(20) - 30*mono(21) - 80*mono(29) + 398*mono(30) - 1531._dp/2._dp*mono(31) + 1063._dp/2._dp* &
     & mono(32) - 383._dp/2._dp*mono(33) + 41*mono(34) - 6*mono(35) - 32*mono(42) + 305*mono(43) - 2175._dp/2._dp* &
     & mono(44) + 1315*mono(45) - 1599._dp/2._dp*mono(46) + 284*mono(47) - 61*mono(48) + 6*mono(49) + 132*mono(56) - &
     &  978*mono(57) + 1801*mono(58) - 3061._dp/2._dp*mono(59) + 688*mono(60) - 160*mono(61) + 15*mono(62) - 220* &
     & mono(69) + 561*mono(70) - 1119._dp/2._dp*mono(71) + 271*mono(72) - 63*mono(73) + 11._dp/2._dp*mono(74) + 4* &
     & mono(84) - 6*mono(85) + 3*mono(86) - 1._dp/2._dp*mono(87))) + g3eval(16)*(logeval(5)*(-1 + 2*mono(1) - 2* &
     & mono(2) + 3*mono(14) - 8*mono(15) + 3*mono(16) - mono(28)) + logeval(6)*(1 - 2*mono(1) + 2*mono(2) - 3* &
     & mono(14) + 8*mono(15) - 3*mono(16) + mono(28)) + inv(5)*inv(9)**2*(11._dp/2._dp*mono(5) - 16*mono(6) + 18* &
     & mono(7) + 39*mono(17) - 323._dp/2._dp*mono(18) + 525._dp/2._dp*mono(19) - 133*mono(20) + 30*mono(21) + 80* &
     & mono(29) - 398*mono(30) + 1531._dp/2._dp*mono(31) - 1063._dp/2._dp*mono(32) + 383._dp/2._dp*mono(33) - 41* &
     & mono(34) + 6*mono(35) + 32*mono(42) - 305*mono(43) + 2175._dp/2._dp*mono(44) - 1315*mono(45) + 1599._dp/2._dp* &
     & mono(46) - 284*mono(47) + 61*mono(48) - 6*mono(49) - 132*mono(56) + 978*mono(57) - 1801*mono(58) + 3061._dp/ &
     & 2._dp*mono(59) - 688*mono(60) + 160*mono(61) - 15*mono(62) + 220*mono(69) - 561*mono(70) + 1119._dp/2._dp* &
     & mono(71) - 271*mono(72) + 63*mono(73) - 11._dp/2._dp*mono(74) - 4*mono(84) + 6*mono(85) - 3*mono(86) + 1._dp/ &
     & 2._dp*mono(87))) + logeval(6)*(-2*g3eval(8)*mono(14)**2 + mono(1)*(2*g3eval(8)*mono(1)*mono(14) + mono(14)*(- &
     & 2*g3eval(8) + 2*g3eval(8)*mono(14))) + g2eval(5)*inv(9)**2*(-3._dp/4._dp*mono(4) - 7._dp/2._dp*mono(16) + &
     &  7._dp/2._dp*mono(17) + 9._dp/2._dp*mono(18) - 11._dp/2._dp*mono(19) - 8*mono(28) + 16*mono(29) + 38* &
     & mono(30) - 181._dp/2._dp*mono(31) + 74*mono(32) - 67._dp/2._dp*mono(33) + 15._dp/2._dp*mono(34) + 84* &
     & mono(42) - 252*mono(43) + 869._dp/2._dp*mono(44) - 963._dp/2._dp*mono(45) + 639._dp/2._dp*mono(46) - 221._dp/ &
     & 2._dp*mono(47) + 15*mono(48) + 228*mono(56) - 772*mono(57) + 1125*mono(58) - 1739._dp/2._dp*mono(59) + &
     &  1483._dp/4._dp*mono(60) - 165._dp/2._dp*mono(61) + 15._dp/2._dp*mono(62) + 16*mono(69) - 24*mono(70) + 12* &
     & mono(71) - 2*mono(72)) + logeval(6)*(36*inv(5)*inv(8)**2*mono(1) + logeval(6)*(-3._dp/2._dp + 3*mono(1) - 2* &
     & mono(2) - 14._dp/3._dp*mono(14) + 49._dp/6._dp*mono(15) - 9._dp/2._dp*mono(16) - 13._dp/6._dp*mono(28) + &
     &  19._dp/6._dp*mono(29) - 3._dp/2._dp*mono(30)) + inv(5)*inv(8)**2*(-176*mono(2) + 338*mono(3) - 326*mono(4) + &
     &  673._dp/4._dp*mono(5) - 89._dp/2._dp*mono(6) + 19._dp/4._dp*mono(7) + 20*mono(14) - 238*mono(15) + 856* &
     & mono(16) - 2733._dp/2._dp*mono(17) + 4433._dp/4._dp*mono(18) - 1827._dp/4._dp*mono(19) + 335._dp/4._dp* &
     & mono(20) - 4*mono(21) - 142*mono(28) + 916*mono(29) - 2008*mono(30) + 8353._dp/4._dp*mono(31) - 4079._dp/ &
     & 4._dp*mono(32) + 118*mono(33) + 139._dp/2._dp*mono(34) - 63._dp/4._dp*mono(35) + 230*mono(42) - 1479._dp/ &
     & 2._dp*mono(43) + 3505._dp/4._dp*mono(44) - 437._dp/2._dp*mono(45) - 849._dp/2._dp*mono(46) + 386*mono(47) - &
     &  415._dp/4._dp*mono(48) + 3._dp/2._dp*mono(49) + 28*mono(56) - 111*mono(57) + 573._dp/2._dp*mono(58) - &
     &  1613._dp/4._dp*mono(59) + 261*mono(60) - 113._dp/4._dp*mono(61) - 77._dp/2._dp*mono(62) + 21._dp/2._dp* &
     & mono(63) - 3._dp/2._dp*mono(70) + 41._dp/4._dp*mono(71) - 67._dp/2._dp*mono(72) + 213._dp/4._dp*mono(73) - &
     &  149._dp/4._dp*mono(74) + 17._dp/2._dp*mono(75) + 2*mono(76) - 3._dp/2._dp*mono(86) + 7._dp/4._dp*mono(87) - &
     &  2*mono(88) + 2*mono(89)))) + g2eval(4)*(logeval(5)*(-7._dp/2._dp*inv(5)*mono(1) + logeval(5)*(-1._dp/2._dp + &
     &  mono(1) - mono(2) + mono(14) - 2*mono(15) + 1._dp/2._dp*mono(28) - mono(29)) + logeval(6)*(2 - 4*mono(1) + 4* &
     & mono(2) - 4*mono(14) + 8*mono(15) - 2*mono(28) + 4*mono(29)) + inv(5)*(14*mono(2) - 31._dp/2._dp*mono(3) - &
     &  1._dp/2._dp*mono(14) + 16*mono(15) - 89._dp/2._dp*mono(16) + 13*mono(17) + 11*mono(28) - 56*mono(29) + 27* &
     & mono(30) - 18*mono(42) + 10*mono(43) - mono(56))) + logeval(6)*(15._dp/4._dp*inv(5)*mono(1) + logeval(6)*(-1 + &
     &  2*mono(1) - 2*mono(2) + 2*mono(14) - 4*mono(15) + mono(28) - 2*mono(29)) + inv(5)*(-15*mono(2) + 35._dp/ &
     & 2._dp*mono(3) + 3._dp/4._dp*mono(14) - 37._dp/2._dp*mono(15) + 103._dp/2._dp*mono(16) - 14*mono(17) - 25._dp/ &
     & 2._dp*mono(28) + 249._dp/4._dp*mono(29) - 28*mono(30) + 77._dp/4._dp*mono(42) - 10*mono(43) + mono(56))) + &
     &  inv(5)*inv(7)**2*inv(8)*inv(9)*(4*mono(3) - 2*mono(4) - 21*mono(5) + 41._dp/2._dp*mono(6) - 5*mono(7) + 8* &
     & mono(15) - mono(16) - 65*mono(17) + 183._dp/4._dp*mono(18) - 123._dp/2._dp*mono(19) + 401._dp/4._dp*mono(20) - &
     &  61*mono(21) + 10*mono(22) + 12*mono(28) + 42*mono(29) - 451*mono(30) + 1083._dp/2._dp*mono(31) - 1269._dp/ &
     & 4._dp*mono(32) + 177*mono(33) - 51*mono(34) - 125._dp/2._dp*mono(35) + 163._dp/4._dp*mono(36) - 5*mono(37) + &
     &  84*mono(42) - 574*mono(43) - 340*mono(44) + 5035._dp/2._dp*mono(45) - 13187._dp/4._dp*mono(46) + 4521._dp/ &
     & 2._dp*mono(47) - 4295._dp/4._dp*mono(48) + 705._dp/2._dp*mono(49) - 105._dp/2._dp*mono(50) - 32*mono(56) - &
     &  1936*mono(57) + 4505*mono(58) - 6091._dp/2._dp*mono(59) - 1322*mono(60) + 3238*mono(61) - 4355._dp/2._dp* &
     & mono(62) + 1599._dp/2._dp*mono(63) - 167*mono(64) + 15*mono(65) - 740*mono(69) + 250*mono(70) + 4312* &
     & mono(71) - 19079._dp/2._dp*mono(72) + 37007._dp/4._dp*mono(73) - 9303._dp/2._dp*mono(74) + 4323._dp/4._dp* &
     & mono(75) + 33._dp/2._dp*mono(76) - 127._dp/2._dp*mono(77) + 10*mono(78) - 876*mono(83) + 3266*mono(84) - 5342* &
     & mono(85) + 4380*mono(86) - 5479._dp/4._dp*mono(87) - 473*mono(88) + 544*mono(89) - 174*mono(90) + 81._dp/ &
     & 4._dp*mono(91) + 16*mono(98) - 239*mono(99) + 585*mono(100) - 2475._dp/4._dp*mono(101) + 669._dp/2._dp* &
     & mono(102) - 365._dp/4._dp*mono(103) + 10*mono(104) + 8*mono(111) - 20*mono(112) + 18*mono(113) - 7*mono(114) + &
     &  mono(115))) + g3eval(10)*(logeval(5)*(-5 + 10*mono(1) - 8*mono(2) - 5*mono(14) + 2*mono(15) - 3*mono(16) - 5* &
     & mono(28) + 2*mono(29)) + logeval(6)*(13._dp/2._dp - 13*mono(1) + 10*mono(2) + 8*mono(14) - 8*mono(15) + 7* &
     & mono(16) + 13._dp/2._dp*mono(28) - 5*mono(29) + 2*mono(30)) + inv(5)*inv(8)**2*inv(9)**2*(-8*mono(5) + 88* &
     & mono(6) - 156*mono(7) + 112*mono(8) - 73._dp/2._dp*mono(9) + 9._dp/2._dp*mono(10) - 184*mono(17) + 1032* &
     & mono(18) - 2232*mono(19) + 2488*mono(20) - 3181._dp/2._dp*mono(21) + 1257._dp/2._dp*mono(22) - 311._dp/2._dp* &
     & mono(23) + 19*mono(24) - 320*mono(29) + 1976*mono(30) - 5816*mono(31) + 9288*mono(32) - 9604*mono(33) + &
     &  14695._dp/2._dp*mono(34) - 4290*mono(35) + 3491._dp/2._dp*mono(36) - 420*mono(37) + 48*mono(38) - 576* &
     & mono(42) + 2352*mono(43) - 5560*mono(44) + 4032*mono(45) + 6816*mono(46) - 17686*mono(47) + 17640*mono(48) - &
     &  20251._dp/2._dp*mono(49) + 3692*mono(50) - 838*mono(51) + 92*mono(52) - 1472*mono(56) - 480*mono(57) + 14824* &
     & mono(58) - 36032*mono(59) + 45536*mono(60) - 38468*mono(61) + 24647*mono(62) - 12288*mono(63) + 4387* &
     & mono(64) - 1969._dp/2._dp*mono(65) + 221._dp/2._dp*mono(66) - 6528*mono(69) + 29984*mono(70) - 62368* &
     & mono(71) + 73544*mono(72) - 51280*mono(73) + 18708*mono(74) - 38*mono(75) - 7419._dp/2._dp*mono(76) + &
     &  4089._dp/2._dp*mono(77) - 1119._dp/2._dp*mono(78) + 69*mono(79) - 384*mono(83) + 1696*mono(84) - 6128* &
     & mono(85) + 14536*mono(86) - 20224*mono(87) + 16636*mono(88) - 15937._dp/2._dp*mono(89) + 1942*mono(90) - &
     &  89._dp/2._dp*mono(91) - 95*mono(92) + 17*mono(93) + 48*mono(98) - 120*mono(99) + 304*mono(100) - 760* &
     & mono(101) + 1290*mono(102) - 1230*mono(103) + 1267._dp/2._dp*mono(104) - 165*mono(105) + 17*mono(106) + 48* &
     & mono(113) - 72*mono(114) + 36*mono(115) - 6*mono(116)) + inv(5)*inv(8)**2*inv(9)**2*mono(1)*(8*mono(5) - 88* &
     & mono(6) + 156*mono(7) - 112*mono(8) + 73._dp/2._dp*mono(9) - 9._dp/2._dp*mono(10) + 184*mono(17) - 1032* &
     & mono(18) + 2232*mono(19) - 2488*mono(20) + 3181._dp/2._dp*mono(21) - 1257._dp/2._dp*mono(22) + 311._dp/2._dp* &
     & mono(23) - 19*mono(24) + 320*mono(29) - 1976*mono(30) + 5816*mono(31) - 9288*mono(32) + 9604*mono(33) - &
     &  14695._dp/2._dp*mono(34) + 4290*mono(35) - 3491._dp/2._dp*mono(36) + 420*mono(37) - 48*mono(38) + 576* &
     & mono(42) - 2352*mono(43) + 5560*mono(44) - 4032*mono(45) - 6816*mono(46) + 17686*mono(47) - 17640*mono(48) + &
     &  20251._dp/2._dp*mono(49) - 3692*mono(50) + 838*mono(51) - 92*mono(52) + 1472*mono(56) + 480*mono(57) - 14824* &
     & mono(58) + 36032*mono(59) - 45536*mono(60) + 38468*mono(61) - 24647*mono(62) + 12288*mono(63) - 4387* &
     & mono(64) + 1969._dp/2._dp*mono(65) - 221._dp/2._dp*mono(66) + 6528*mono(69) - 29984*mono(70) + 62368* &
     & mono(71) - 73544*mono(72) + 51280*mono(73) - 18708*mono(74) + 38*mono(75) + 7419._dp/2._dp*mono(76) - &
     &  4089._dp/2._dp*mono(77) + 1119._dp/2._dp*mono(78) - 69*mono(79) + 384*mono(83) - 1696*mono(84) + 6128* &
     & mono(85) - 14536*mono(86) + 20224*mono(87) - 16636*mono(88) + 15937._dp/2._dp*mono(89) - 1942*mono(90) + &
     &  89._dp/2._dp*mono(91) + 95*mono(92) - 17*mono(93) - 48*mono(98) + 120*mono(99) - 304*mono(100) + 760* &
     & mono(101) - 1290*mono(102) + 1230*mono(103) - 1267._dp/2._dp*mono(104) + 165*mono(105) - 17*mono(106) - 48* &
     & mono(113) + 72*mono(114) - 36*mono(115) + 6*mono(116))) + g3eval(5)*(g2eval(4)*(-1 + 2*mono(1) - 2*mono(2) + &
     &  2*mono(14) - 4*mono(15) + mono(28) - 2*mono(29)) + logeval(6)*(-9._dp/2._dp + 9*mono(1) - 6*mono(2) - 15* &
     & mono(14) + 24*mono(15) - 12*mono(16) - 17._dp/2._dp*mono(28) + 11*mono(29) - 4*mono(30)) + logeval(5)*(3._dp/ &
     & 2._dp - 3*mono(1) + 2*mono(2) + 4*mono(14) - 7*mono(15) + 4*mono(16) - 1._dp/2._dp*mono(28) + 2*mono(29) - &
     &  mono(30)) + logeval(1)*(3 - 6*mono(1) + 4*mono(2) + 12*mono(14) - 18*mono(15) + 8*mono(16) + 7*mono(28) - 8* &
     & mono(29) + 2*mono(30)) + inv(5)*inv(8)**2*inv(9)**2*(72*mono(5) - 352*mono(6) + 676*mono(7) - 652*mono(8) + &
     &  673._dp/2._dp*mono(9) - 89*mono(10) + 19._dp/2._dp*mono(11) + 576*mono(17) - 3320*mono(18) + 7932*mono(19) - &
     &  10264*mono(20) + 7983*mono(21) - 7903._dp/2._dp*mono(22) + 1305*mono(23) - 571._dp/2._dp*mono(24) + 32* &
     & mono(25) + 1152*mono(29) - 7472*mono(30) + 20248*mono(31) - 30028*mono(32) + 27484*mono(33) - 17253*mono(34) + &
     &  8647*mono(35) - 3836*mono(36) + 1345*mono(37) - 303*mono(38) + 37*mono(39) + 896*mono(42) - 7920*mono(43) + &
     &  28456*mono(44) - 54264*mono(45) + 60928*mono(46) - 41360*mono(47) + 16282*mono(48) - 2895*mono(49) - 397* &
     & mono(50) + 424*mono(51) - 133*mono(52) + 18*mono(53) - 1792*mono(56) + 13792*mono(57) - 42112*mono(58) + &
     &  70448*mono(59) - 72192*mono(60) + 47724*mono(61) - 21336*mono(62) + 7148*mono(63) - 2094*mono(64) + 1073._dp/ &
     & 2._dp*mono(65) - 97*mono(66) + 19._dp/2._dp*mono(67) + 2560*mono(69) - 13184*mono(70) + 29888*mono(71) - &
     &  37072*mono(72) + 24872*mono(73) - 5364*mono(74) - 5008*mono(75) + 5093*mono(76) - 4591._dp/2._dp*mono(77) + &
     &  631*mono(78) - 219._dp/2._dp*mono(79) + 10*mono(80) + 256*mono(83) - 1120*mono(84) + 3216*mono(85) - 7064* &
     & mono(86) + 10532*mono(87) - 9964*mono(88) + 5735*mono(89) - 1789*mono(90) + 138*mono(91) + 98*mono(92) - 35* &
     & mono(93) + 4*mono(94) - 16*mono(98) + 120*mono(99) - 344*mono(100) + 592*mono(101) - 760*mono(102) + 742* &
     & mono(103) - 493*mono(104) + 200*mono(105) - 44*mono(106) + 4*mono(107) - 16*mono(113) + 40*mono(114) - 36* &
     & mono(115) + 14*mono(116) - 2*mono(117))) + zeta2*(logeval(1)*(mono(14)*(-7 - 6*mono(14) - 10*mono(15)) + &
     &  mono(1)*(9*mono(1)*mono(14) + mono(14)*(-2 + 6*mono(14) + 10*mono(15)))) + g2eval(4)*(4 - 8*mono(1) + 8* &
     & mono(2) - 3*mono(14) + 8*mono(15) + 3*mono(16) - 2*mono(28) + 6*mono(29)) + logeval(6)*(3 - 6*mono(1) + 4* &
     & mono(2) + 13*mono(14) - 10*mono(15) - mono(16) + 9*mono(28) - 2*mono(29) - 6*mono(30)) + inv(5)*inv(8)**2* &
     & inv(9)**2*(32*mono(5) - 64*mono(6) + 24*mono(7) + 32*mono(8) - 34*mono(9) + 12*mono(10) - 3._dp/2._dp* &
     & mono(11) + 176*mono(17) - 416*mono(18) + 432*mono(19) - 1172*mono(20) + 2715*mono(21) - 2959*mono(22) + &
     &  3233._dp/2._dp*mono(23) - 435*mono(24) + 46*mono(25) + 384*mono(29) - 1056*mono(30) + 2648*mono(31) - 13288* &
     & mono(32) + 35620*mono(33) - 50409*mono(34) + 42401*mono(35) - 45529._dp/2._dp*mono(36) + 16263._dp/2._dp* &
     & mono(37) - 3729._dp/2._dp*mono(38) + 208*mono(39) + 896*mono(42) + 496*mono(43) - 25896*mono(44) + 88264* &
     & mono(45) - 148080*mono(46) + 156580*mono(47) - 119572*mono(48) + 72437*mono(49) - 35045*mono(50) + 24909._dp/ &
     & 2._dp*mono(51) - 2859*mono(52) + 342*mono(53) + 5568*mono(56) - 48992*mono(57) + 160320*mono(58) - 280528* &
     & mono(59) + 294584*mono(60) - 189092*mono(61) + 66540*mono(62) - 2128*mono(63) - 11219*mono(64) + 6615* &
     & mono(65) - 1911*mono(66) + 521._dp/2._dp*mono(67) - 7168*mono(69) + 32384*mono(70) - 60000*mono(71) + 45920* &
     & mono(72) + 14816*mono(73) - 63192*mono(74) + 59408*mono(75) - 28559*mono(76) + 6713*mono(77) + 95._dp/2._dp* &
     & mono(78) - 447*mono(79) + 88*mono(80) - 448*mono(83) + 1760*mono(84) - 6144*mono(85) + 14152*mono(86) - 17416* &
     & mono(87) + 9468*mono(88) + 1363*mono(89) - 4867*mono(90) + 5495._dp/2._dp*mono(91) - 1305._dp/2._dp*mono(92) + &
     &  63._dp/2._dp*mono(93) + 9*mono(94) + 16*mono(98) - 216*mono(99) + 648*mono(100) - 1200*mono(101) + 1476* &
     & mono(102) - 992*mono(103) + 231*mono(104) + 87*mono(105) - 117._dp/2._dp*mono(106) + 9*mono(107) + 16* &
     & mono(113) - 40*mono(114) + 36*mono(115) - 14*mono(116) + 2*mono(117))) + logeval(5)*(2*g3eval(8)*mono(14)**2 + &
     &  mono(1)*(-2*g3eval(8)*mono(1)*mono(14) + mono(14)*(2*g3eval(8) - 2*g3eval(8)*mono(14))) + g2eval(2)*(-2 + &
     &  11._dp/2._dp*mono(14) - 3*mono(15) + mono(28) + 7._dp/2._dp*mono(29) + mono(1)*(2 - 11._dp/2._dp*mono(14) + &
     &  3*mono(15) - mono(28) - 7._dp/2._dp*mono(29))) + g3eval(9)*(-1._dp/2._dp + mono(1) - 9*mono(14) + 15* &
     & mono(15) - 5*mono(16) - 9._dp/2._dp*mono(28) + 6*mono(29) - mono(30)) + g2eval(5)*inv(9)**2*(3._dp/4._dp* &
     & mono(4) + 7._dp/2._dp*mono(16) - 7._dp/2._dp*mono(17) - 9._dp/2._dp*mono(18) + 11._dp/2._dp*mono(19) + 8* &
     & mono(28) - 16*mono(29) - 38*mono(30) + 181._dp/2._dp*mono(31) - 74*mono(32) + 67._dp/2._dp*mono(33) - 15._dp/ &
     & 2._dp*mono(34) - 84*mono(42) + 252*mono(43) - 869._dp/2._dp*mono(44) + 963._dp/2._dp*mono(45) - 639._dp/2._dp* &
     & mono(46) + 221._dp/2._dp*mono(47) - 15*mono(48) - 228*mono(56) + 772*mono(57) - 1125*mono(58) + 1739._dp/ &
     & 2._dp*mono(59) - 1483._dp/4._dp*mono(60) + 165._dp/2._dp*mono(61) - 15._dp/2._dp*mono(62) - 16*mono(69) + 24* &
     & mono(70) - 12*mono(71) + 2*mono(72)) + logeval(6)*(-60*inv(5)*inv(8)**2*mono(1) + logeval(6)*(15._dp/4._dp - &
     &  15._dp/2._dp*mono(1) + 5*mono(2) + 25._dp/2._dp*mono(14) - 43._dp/2._dp*mono(15) + 23._dp/2._dp*mono(16) + &
     &  23._dp/4._dp*mono(28) - 8*mono(29) + 7._dp/2._dp*mono(30)) + inv(5)*inv(8)**2*(312*mono(2) - 626*mono(3) + &
     &  622*mono(4) - 1311._dp/4._dp*mono(5) + 88*mono(6) - 19._dp/2._dp*mono(7) - 28*mono(14) + 436*mono(15) - 1598* &
     & mono(16) + 2517*mono(17) - 7991._dp/4._dp*mono(18) + 794*mono(19) - 267._dp/2._dp*mono(20) + 4*mono(21) + 284* &
     & mono(28) - 1724*mono(29) + 3710*mono(30) - 7673._dp/2._dp*mono(31) + 1883*mono(32) - 493._dp/2._dp*mono(33) - &
     &  106*mono(34) + 47._dp/2._dp*mono(35) - 416*mono(42) + 1367*mono(43) - 3309._dp/2._dp*mono(44) + 481* &
     & mono(45) + 1413._dp/2._dp*mono(46) - 681*mono(47) + 381._dp/2._dp*mono(48) - 6*mono(49) - 48*mono(56) + 190* &
     & mono(57) - 491*mono(58) + 1425._dp/2._dp*mono(59) - 480*mono(60) + 269._dp/4._dp*mono(61) + 62*mono(62) - 19* &
     & mono(63) + 3*mono(70) - 33._dp/2._dp*mono(71) + 55*mono(72) - 347._dp/4._dp*mono(73) + 63*mono(74) - 16* &
     & mono(75) - 3*mono(76) + 3*mono(86) - 3*mono(87) + 3*mono(88) - 3*mono(89))) + logeval(5)*(logeval(6)*(-3._dp/ &
     & 4._dp + 3._dp/2._dp*mono(1) - mono(2) - 7._dp/2._dp*mono(14) + 13._dp/2._dp*mono(15) - 7._dp/2._dp*mono(16) - &
     &  3._dp/4._dp*mono(28) + mono(29) - 1._dp/2._dp*mono(30)) + inv(5)*inv(8)**2*inv(9)**2*(-6*mono(5) + 20* &
     & mono(6) - 25*mono(7) + 15*mono(8) - 35._dp/8._dp*mono(9) + 1._dp/2._dp*mono(10) - 48*mono(17) + 186*mono(18) - &
     &  360*mono(19) + 555*mono(20) - 679*mono(21) + 4381._dp/8._dp*mono(22) - 259*mono(23) + 129._dp/2._dp* &
     & mono(24) - 13._dp/2._dp*mono(25) - 96*mono(29) + 392*mono(30) - 1164*mono(31) + 3400*mono(32) - 6732* &
     & mono(33) + 16189._dp/2._dp*mono(34) - 24149._dp/4._dp*mono(35) + 2899*mono(36) - 7459._dp/8._dp*mono(37) + &
     &  397._dp/2._dp*mono(38) - 43._dp/2._dp*mono(39) - 224*mono(42) + 216*mono(43) + 3292*mono(44) - 11756* &
     & mono(45) + 18344*mono(46) - 32919._dp/2._dp*mono(47) + 38777._dp/4._dp*mono(48) - 4478*mono(49) + 15241._dp/ &
     & 8._dp*mono(50) - 2677._dp/4._dp*mono(51) + 309._dp/2._dp*mono(52) - 20*mono(53) - 1184*mono(56) + 9648* &
     & mono(57) - 32000*mono(58) + 58960*mono(59) - 68036*mono(60) + 52294*mono(61) - 28061*mono(62) + 11065* &
     & mono(63) - 13283._dp/4._dp*mono(64) + 5751._dp/8._dp*mono(65) - 187._dp/2._dp*mono(66) + 5*mono(67) + 1792* &
     & mono(69) - 9912*mono(70) + 23492*mono(71) - 29844*mono(72) + 19526*mono(73) - 2161*mono(74) - 14331._dp/2._dp* &
     & mono(75) + 6640*mono(76) - 25321._dp/8._dp*mono(77) + 1905._dp/2._dp*mono(78) - 357._dp/2._dp*mono(79) + &
     &  35._dp/2._dp*mono(80) + 192*mono(83) - 1344*mono(84) + 4720*mono(85) - 10236*mono(86) + 14140*mono(87) - &
     &  12406*mono(88) + 13259._dp/2._dp*mono(89) - 7257._dp/4._dp*mono(90) - 57._dp/2._dp*mono(91) + 1607._dp/8._dp* &
     & mono(92) - 133._dp/2._dp*mono(93) + 17._dp/2._dp*mono(94) - 16*mono(98) + 88*mono(99) - 408*mono(100) + 1096* &
     & mono(101) - 3407._dp/2._dp*mono(102) + 6409._dp/4._dp*mono(103) - 921*mono(104) + 2483._dp/8._dp*mono(105) - &
     &  201._dp/4._dp*mono(106) - 1._dp/2._dp*mono(107) + mono(108) - 16*mono(113) + 48*mono(114) - 74*mono(115) + &
     &  83*mono(116) - 133._dp/2._dp*mono(117) + 133._dp/4._dp*mono(118) - 9*mono(119) + mono(120)))) + logeval(1)* &
     & (logeval(1)*(-7*inv(5)*inv(8)**2*mono(1) + logeval(6)*(mono(14)*(-5 - 2*mono(14) - 3._dp/2._dp*mono(15)) + &
     &  mono(1)*(-3._dp/2._dp*mono(1)*mono(14) + mono(14)*(13._dp/2._dp + 2*mono(14) + 3._dp/2._dp*mono(15)))) + &
     &  logeval(5)*(3._dp/2._dp - 3*mono(1) + 2*mono(2) + 8*mono(14) - 25._dp/2._dp*mono(15) + 11._dp/2._dp* &
     & mono(16) + 7._dp/2._dp*mono(28) - 7._dp/2._dp*mono(29) + 1._dp/2._dp*mono(30)) + logeval(1)*(-1._dp/8._dp + &
     &  1._dp/4._dp*mono(1) - 1._dp/6._dp*mono(2) + 17._dp/12._dp*mono(14) - 5._dp/3._dp*mono(15) + 1._dp/6._dp* &
     & mono(16) + 13._dp/24._dp*mono(28) + 1._dp/12._dp*mono(29) - 2._dp/3._dp*mono(30)) + inv(5)*inv(8)**2*(42* &
     & mono(2) - 173._dp/2._dp*mono(3) + 171._dp/2._dp*mono(4) - 711._dp/16._dp*mono(5) + 47._dp/4._dp*mono(6) - &
     &  5._dp/4._dp*mono(7) - 23*mono(14) - 23*mono(15) + 1143._dp/2._dp*mono(16) - 5583._dp/4._dp*mono(17) + &
     &  23677._dp/16._dp*mono(18) - 3237._dp/4._dp*mono(19) + 451._dp/2._dp*mono(20) - 51._dp/2._dp*mono(21) - 145* &
     & mono(28) + 1083*mono(29) - 9749._dp/4._dp*mono(30) + 9943._dp/4._dp*mono(31) - 4355._dp/4._dp*mono(32) - &
     &  389._dp/8._dp*mono(33) + 791._dp/4._dp*mono(34) - 185._dp/4._dp*mono(35) + 257*mono(42) - 741*mono(43) + &
     &  1561._dp/2._dp*mono(44) - 52*mono(45) - 4389._dp/8._dp*mono(46) + 1507._dp/4._dp*mono(47) - 51*mono(48) - 21* &
     & mono(49) + 15*mono(56) - 20*mono(57) + 459._dp/4._dp*mono(58) - 863._dp/4._dp*mono(59) + 507._dp/4._dp* &
     & mono(60) + 201._dp/16._dp*mono(61) - 34*mono(62) + mono(63) + 15._dp/2._dp*mono(71) - 35._dp/4._dp*mono(72) + &
     &  197._dp/16._dp*mono(73) - 12*mono(74) + mono(75))) + logeval(6)*(logeval(6)*(3._dp/2._dp - 3*mono(1) + 2* &
     & mono(2) + 8*mono(14) - 25._dp/2._dp*mono(15) + 11._dp/2._dp*mono(16) + 7._dp/2._dp*mono(28) - 7._dp/2._dp* &
     & mono(29) + 1._dp/2._dp*mono(30)) + inv(5)*inv(8)**2*inv(9)**2*mono(1)*(-40*mono(3)*mono(14) + 96*mono(4)* &
     & mono(14) - 376*mono(5)*mono(14) + 1284*mono(6)*mono(14) - 3535._dp/2._dp*mono(7)*mono(14) + 1134*mono(8)* &
     & mono(14) - 693._dp/2._dp*mono(9)*mono(14) + 41*mono(10)*mono(14) + mono(14)*(-64*mono(15) - 56*mono(16) - &
     &  1688*mono(17) + 10800*mono(18) - 21732*mono(19) + 44297._dp/2._dp*mono(20) - 13223*mono(21) + 5061*mono(22) - &
     &  1260*mono(23) + 315._dp/2._dp*mono(24) - 576*mono(28) - 1872*mono(29) + 20360*mono(30) - 49312*mono(31) + &
     &  60984*mono(32) - 47996*mono(33) + 29181*mono(34) - 30391._dp/2._dp*mono(35) + 6113*mono(36) - 3131._dp/2._dp* &
     & mono(37) + 218*mono(38) - 5184*mono(42) + 39328*mono(43) - 108872*mono(44) + 160320*mono(45) - 140672* &
     & mono(46) + 76636*mono(47) - 25375*mono(48) + 3888*mono(49) + 818*mono(50) - 594*mono(51) + 117*mono(52) + &
     &  7680*mono(56) - 31808*mono(57) + 55280*mono(58) - 43720*mono(59) + 3528*mono(60) + 22816*mono(61) - 20480* &
     & mono(62) + 17627._dp/2._dp*mono(63) - 2064*mono(64) + 413._dp/2._dp*mono(65) + 3*mono(66) + 640*mono(69) - &
     &  3104*mono(70) + 10096*mono(71) - 19576*mono(72) + 21592*mono(73) - 12860*mono(74) + 6217._dp/2._dp*mono(75) + &
     &  641*mono(76) - 615*mono(77) + 152*mono(78) - 29._dp/2._dp*mono(79) - 48*mono(84) + 248*mono(85) - 880* &
     & mono(86) + 1920*mono(87) - 2380*mono(88) + 1627*mono(89) - 1189._dp/2._dp*mono(90) + 97*mono(91) + 3._dp/ &
     & 2._dp*mono(92) - 2*mono(93) - 48*mono(100) + 88*mono(101) - 92*mono(102) + 82*mono(103) - 50*mono(104) + 16* &
     & mono(105) - 2*mono(106))) + inv(5)*inv(8)**2*inv(9)**2*(40*mono(3)*mono(14) - 96*mono(4)*mono(14) + 376* &
     & mono(5)*mono(14) - 1284*mono(6)*mono(14) + 3535._dp/2._dp*mono(7)*mono(14) - 1134*mono(8)*mono(14) + 693._dp/ &
     & 2._dp*mono(9)*mono(14) - 41*mono(10)*mono(14) + mono(14)*(64*mono(15) + 56*mono(16) + 1688*mono(17) - 10800* &
     & mono(18) + 21732*mono(19) - 44297._dp/2._dp*mono(20) + 13223*mono(21) - 5061*mono(22) + 1260*mono(23) - &
     &  315._dp/2._dp*mono(24) + 576*mono(28) + 1872*mono(29) - 20360*mono(30) + 49312*mono(31) - 60984*mono(32) + &
     &  47996*mono(33) - 29181*mono(34) + 30391._dp/2._dp*mono(35) - 6113*mono(36) + 3131._dp/2._dp*mono(37) - 218* &
     & mono(38) + 5184*mono(42) - 39328*mono(43) + 108872*mono(44) - 160320*mono(45) + 140672*mono(46) - 76636* &
     & mono(47) + 25375*mono(48) - 3888*mono(49) - 818*mono(50) + 594*mono(51) - 117*mono(52) - 7680*mono(56) + &
     &  31808*mono(57) - 55280*mono(58) + 43720*mono(59) - 3528*mono(60) - 22816*mono(61) + 20480*mono(62) - &
     &  17627._dp/2._dp*mono(63) + 2064*mono(64) - 413._dp/2._dp*mono(65) - 3*mono(66) - 640*mono(69) + 3104* &
     & mono(70) - 10096*mono(71) + 19576*mono(72) - 21592*mono(73) + 12860*mono(74) - 6217._dp/2._dp*mono(75) - 641* &
     & mono(76) + 615*mono(77) - 152*mono(78) + 29._dp/2._dp*mono(79) + 48*mono(84) - 248*mono(85) + 880*mono(86) - &
     &  1920*mono(87) + 2380*mono(88) - 1627*mono(89) + 1189._dp/2._dp*mono(90) - 97*mono(91) - 3._dp/2._dp* &
     & mono(92) + 2*mono(93) + 48*mono(100) - 88*mono(101) + 92*mono(102) - 82*mono(103) + 50*mono(104) - 16* &
     & mono(105) + 2*mono(106)))) + logeval(5)*(logeval(6)*(-9._dp/2._dp + 9*mono(1) - 6*mono(2) - 19*mono(14) + 31* &
     & mono(15) - 15*mono(16) - 17._dp/2._dp*mono(28) + 10*mono(29) - 3*mono(30)) + logeval(5)*(3._dp/4._dp - 3._dp/ &
     & 2._dp*mono(1) + mono(2) + 7._dp/2._dp*mono(14) - 13._dp/2._dp*mono(15) + 7._dp/2._dp*mono(16) + 3._dp/4._dp* &
     & mono(28) - mono(29) + 1._dp/2._dp*mono(30)) + inv(5)*inv(8)**2*inv(9)**2*(32*mono(5) - 160*mono(6) + 320* &
     & mono(7) - 320*mono(8) + 170*mono(9) - 46*mono(10) + 5*mono(11) + 216*mono(17) - 1368*mono(18) + 3368* &
     & mono(19) - 3956*mono(20) + 4393._dp/2._dp*mono(21) - 689._dp/2._dp*mono(22) - 337._dp/2._dp*mono(23) + &
     &  139._dp/2._dp*mono(24) - 6*mono(25) + 448*mono(29) - 3320*mono(30) + 8608*mono(31) - 7704*mono(32) - 4276* &
     & mono(33) + 30577._dp/2._dp*mono(34) - 29175._dp/2._dp*mono(35) + 7594*mono(36) - 2527*mono(37) + 1115._dp/ &
     & 2._dp*mono(38) - 121._dp/2._dp*mono(39) - 64*mono(42) - 3344*mono(43) + 23000*mono(44) - 59432*mono(45) + &
     &  81512*mono(46) - 67140*mono(47) + 36737*mono(48) - 32337._dp/2._dp*mono(49) + 13891._dp/2._dp*mono(50) - &
     &  5083._dp/2._dp*mono(51) + 1221._dp/2._dp*mono(52) - 80*mono(53) - 3648*mono(56) + 33760*mono(57) - 116584* &
     & mono(58) + 217736*mono(59) - 251232*mono(60) + 191068*mono(61) - 100123*mono(62) + 37679*mono(63) - 10318* &
     & mono(64) + 1838*mono(65) - 131*mono(66) - 10*mono(67) + 7936*mono(69) - 42304*mono(70) + 98608*mono(71) - &
     &  125112*mono(72) + 84368*mono(73) - 14920*mono(74) - 23264*mono(75) + 45467._dp/2._dp*mono(76) - 21019._dp/ &
     & 2._dp*mono(77) + 5865._dp/2._dp*mono(78) - 975._dp/2._dp*mono(79) + 40*mono(80) + 640*mono(83) - 3744* &
     & mono(84) + 13328*mono(85) - 30952*mono(86) + 45328*mono(87) - 41300*mono(88) + 45089._dp/2._dp*mono(89) - &
     &  12519._dp/2._dp*mono(90) - 14*mono(91) + 601*mono(92) - 373._dp/2._dp*mono(93) + 43._dp/2._dp*mono(94) - 48* &
     & mono(98) + 296*mono(99) - 1128*mono(100) + 2816*mono(101) - 4444*mono(102) + 4367*mono(103) - 5243._dp/2._dp* &
     & mono(104) + 1833._dp/2._dp*mono(105) - 317._dp/2._dp*mono(106) + 7._dp/2._dp*mono(107) + 2*mono(108) - 48* &
     & mono(113) + 136*mono(114) - 180*mono(115) + 174*mono(116) - 132*mono(117) + 66*mono(118) - 18*mono(119) + 2* &
     & mono(120)))) + inv(7)**2*(logeval(6)*(inv(5)*inv(8)*mono(1)*(inv(6)*inv(9)*mono(2)*mono(14) + inv(9)*(-2* &
     & inv(6)*mono(3)*mono(14) + inv(6)*(481._dp/4._dp*mono(4)*mono(14) - 475._dp/4._dp*mono(5)*mono(14) + 59._dp/ &
     & 2._dp*mono(6)*mono(14) + mono(14)*(12*mono(14) - 38*mono(15) + 523*mono(16) - 1599._dp/2._dp*mono(17) + &
     &  4259._dp/4._dp*mono(18) - 1661._dp/2._dp*mono(19) + 304*mono(20) - 115._dp/4._dp*mono(21) + 60*mono(28) + &
     &  518*mono(29) + 970*mono(30) - 6021._dp/2._dp*mono(31) + 14347._dp/4._dp*mono(32) - 4183._dp/2._dp*mono(33) + &
     &  2205._dp/4._dp*mono(34) + 221._dp/4._dp*mono(35) - 121._dp/4._dp*mono(36) + 344*mono(42) + 2236*mono(43) - &
     &  3173*mono(44) + 2061._dp/2._dp*mono(45) + 889*mono(46) + 111._dp/4._dp*mono(47) - 4075._dp/4._dp*mono(48) + &
     &  936*mono(49) - 629._dp/2._dp*mono(50) + 30*mono(51) + 1028*mono(56) + 1258*mono(57) - 4424*mono(58) + &
     &  11377._dp/2._dp*mono(59) - 22311._dp/4._dp*mono(60) + 22285._dp/4._dp*mono(61) - 4086*mono(62) + 2010* &
     & mono(63) - 596*mono(64) + 73*mono(65) + 972*mono(69) - 1298*mono(70) + 2858*mono(71) - 5850*mono(72) + &
     &  27445._dp/4._dp*mono(73) - 3666*mono(74) + 489._dp/2._dp*mono(75) + 2759._dp/4._dp*mono(76) - 681._dp/2._dp* &
     & mono(77) + 54*mono(78) + 796*mono(84) - 1503*mono(85) + 678*mono(86) + 6507._dp/4._dp*mono(87) - 2636* &
     & mono(88) + 6101._dp/4._dp*mono(89) - 1389._dp/4._dp*mono(90) - 7._dp/4._dp*mono(91) + 9*mono(92) - 8* &
     & mono(98) - 132*mono(99) + 585*mono(100) - 697*mono(101) + 875._dp/4._dp*mono(102) + 489._dp/4._dp*mono(103) - &
     &  103*mono(104) + 25*mono(105) - 2*mono(106) - 8*mono(112) + 12*mono(113) - 38*mono(114) + 65*mono(115) - 48* &
     & mono(116) + 16*mono(117) - 2*mono(118))))) + inv(5)*inv(8)*(-(inv(6)*inv(9)*mono(2)*mono(14)) + inv(9)*(2* &
     & inv(6)*mono(3)*mono(14) + inv(6)*(-481._dp/4._dp*mono(4)*mono(14) + 475._dp/4._dp*mono(5)*mono(14) - 59._dp/ &
     & 2._dp*mono(6)*mono(14) + mono(14)*(-12*mono(14) + 38*mono(15) - 523*mono(16) + 1599._dp/2._dp*mono(17) - &
     &  4259._dp/4._dp*mono(18) + 1661._dp/2._dp*mono(19) - 304*mono(20) + 115._dp/4._dp*mono(21) - 60*mono(28) - &
     &  518*mono(29) - 970*mono(30) + 6021._dp/2._dp*mono(31) - 14347._dp/4._dp*mono(32) + 4183._dp/2._dp*mono(33) - &
     &  2205._dp/4._dp*mono(34) - 221._dp/4._dp*mono(35) + 121._dp/4._dp*mono(36) - 344*mono(42) - 2236*mono(43) + &
     &  3173*mono(44) - 2061._dp/2._dp*mono(45) - 889*mono(46) - 111._dp/4._dp*mono(47) + 4075._dp/4._dp*mono(48) - &
     &  936*mono(49) + 629._dp/2._dp*mono(50) - 30*mono(51) - 1028*mono(56) - 1258*mono(57) + 4424*mono(58) - &
     &  11377._dp/2._dp*mono(59) + 22311._dp/4._dp*mono(60) - 22285._dp/4._dp*mono(61) + 4086*mono(62) - 2010* &
     & mono(63) + 596*mono(64) - 73*mono(65) - 972*mono(69) + 1298*mono(70) - 2858*mono(71) + 5850*mono(72) - &
     &  27445._dp/4._dp*mono(73) + 3666*mono(74) - 489._dp/2._dp*mono(75) - 2759._dp/4._dp*mono(76) + 681._dp/2._dp* &
     & mono(77) - 54*mono(78) - 796*mono(84) + 1503*mono(85) - 678*mono(86) - 6507._dp/4._dp*mono(87) + 2636* &
     & mono(88) - 6101._dp/4._dp*mono(89) + 1389._dp/4._dp*mono(90) + 7._dp/4._dp*mono(91) - 9*mono(92) + 8* &
     & mono(98) + 132*mono(99) - 585*mono(100) + 697*mono(101) - 875._dp/4._dp*mono(102) - 489._dp/4._dp*mono(103) + &
     &  103*mono(104) - 25*mono(105) + 2*mono(106) + 8*mono(112) - 12*mono(113) + 38*mono(114) - 65*mono(115) + 48* &
     & mono(116) - 16*mono(117) + 2*mono(118)))))) + inv(5)*inv(8)*inv(9)*logeval(1)*(41._dp/2._dp*inv(6)*mono(3) + &
     &  inv(6)*(-49*mono(4) + 365._dp/8._dp*mono(5) - 153._dp/8._dp*mono(6) + 3*mono(7) + 78*mono(15) - 483._dp/ &
     & 2._dp*mono(16) + 401*mono(17) - 2307._dp/8._dp*mono(18) + 219._dp/8._dp*mono(19) + 279._dp/8._dp*mono(20) - &
     &  3._dp/8._dp*mono(21) - 3*mono(22) + 94*mono(28) - 54*mono(29) + 190*mono(30) - 574*mono(31) + 1276*mono(32) - &
     &  14275._dp/8._dp*mono(33) + 9927._dp/8._dp*mono(34) - 3257._dp/8._dp*mono(35) + 397._dp/8._dp*mono(36) - 3* &
     & mono(37) + 356*mono(42) - 422*mono(43) + 2479*mono(44) - 14627._dp/2._dp*mono(45) + 41873._dp/4._dp*mono(46) - &
     &  35343._dp/4._dp*mono(47) + 35017._dp/8._dp*mono(48) - 8989._dp/8._dp*mono(49) + 533._dp/8._dp*mono(50) + &
     &  7._dp/8._dp*mono(51) + 3*mono(52) + 438*mono(56) + 1806*mono(57) - 3646*mono(58) - 1124*mono(59) + 14253._dp/ &
     & 2._dp*mono(60) - 51093._dp/8._dp*mono(61) + 10097._dp/8._dp*mono(62) + 12763._dp/8._dp*mono(63) - 10843._dp/ &
     & 8._dp*mono(64) + 386*mono(65) - 32*mono(66) + 464*mono(69) + 3536*mono(70) - 24003._dp/2._dp*mono(71) + &
     &  33993._dp/2._dp*mono(72) - 140051._dp/8._dp*mono(73) + 136455._dp/8._dp*mono(74) - 116991._dp/8._dp* &
     & mono(75) + 72751._dp/8._dp*mono(76) - 15229._dp/4._dp*mono(77) + 3787._dp/4._dp*mono(78) - 99*mono(79) + 528* &
     & mono(83) + 40*mono(84) + 244*mono(85) - 10265._dp/2._dp*mono(86) + 19011._dp/2._dp*mono(87) - 51185._dp/8._dp* &
     & mono(88) - 4827._dp/8._dp*mono(89) + 28673._dp/8._dp*mono(90) - 19021._dp/8._dp*mono(91) + 728*mono(92) - 90* &
     & mono(93) + 520*mono(98) - 144*mono(99) - 3406*mono(100) + 17075._dp/2._dp*mono(101) - 20455._dp/2._dp* &
     & mono(102) + 52895._dp/8._dp*mono(103) - 16335._dp/8._dp*mono(104) + 373._dp/8._dp*mono(105) + 1099._dp/8._dp* &
     & mono(106) - 26*mono(107) + 24*mono(112) + 48*mono(113) + 152*mono(114) - 1791._dp/2._dp*mono(115) + 2479._dp/ &
     & 2._dp*mono(116) - 6139._dp/8._dp*mono(117) + 1811._dp/8._dp*mono(118) - 26*mono(119))) + inv(5)*inv(8)*inv(9)* &
     & logeval(5)*(-4*inv(6)*mono(3) + inv(6)*(7*mono(4) + 6*mono(5) - 37._dp/4._dp*mono(6) + 5._dp/2._dp*mono(7) - &
     &  16*mono(15) + 42*mono(16) - 30*mono(17) + 219._dp/2._dp*mono(18) - 287._dp/2._dp*mono(19) + 223._dp/4._dp* &
     & mono(20) + 11._dp/4._dp*mono(21) - 5._dp/2._dp*mono(22) - 114*mono(29) + 781*mono(30) - 2735._dp/2._dp* &
     & mono(31) + 6173._dp/4._dp*mono(32) - 2651._dp/2._dp*mono(33) + 1453._dp/2._dp*mono(34) - 813._dp/4._dp* &
     & mono(35) + 25*mono(36) - 5._dp/2._dp*mono(37) - 12*mono(42) + 406*mono(43) + 922*mono(44) - 7981._dp/2._dp* &
     & mono(45) + 22419._dp/4._dp*mono(46) - 17257._dp/4._dp*mono(47) + 3781._dp/2._dp*mono(48) - 374*mono(49) - 7* &
     & mono(50) - 2*mono(51) + 5._dp/2._dp*mono(52) + 188*mono(56) + 1900*mono(57) - 4573*mono(58) + 7219._dp/2._dp* &
     & mono(59) - 1371._dp/2._dp*mono(60) - 111._dp/4._dp*mono(61) - 4211._dp/4._dp*mono(62) + 2901._dp/2._dp* &
     & mono(63) - 1707._dp/2._dp*mono(64) + 219*mono(65) - 17*mono(66) + 884*mono(69) + 130*mono(70) - 4437* &
     & mono(71) + 17003._dp/2._dp*mono(72) - 10251*mono(73) + 20629._dp/2._dp*mono(74) - 33453._dp/4._dp*mono(75) + &
     &  19417._dp/4._dp*mono(76) - 3849._dp/2._dp*mono(77) + 933._dp/2._dp*mono(78) - 49*mono(79) + 924*mono(83) - &
     &  2430*mono(84) + 4828*mono(85) - 9101*mono(86) + 48749._dp/4._dp*mono(87) - 19457._dp/2._dp*mono(88) + 3820* &
     & mono(89) - 87._dp/4._dp*mono(90) - 635*mono(91) + 255*mono(92) - 35*mono(93) + 748*mono(98) - 2327*mono(99) + &
     &  2781*mono(100) - 1837._dp/4._dp*mono(101) - 10119._dp/4._dp*mono(102) + 2968*mono(103) - 1473*mono(104) + &
     &  330*mono(105) - 33._dp/2._dp*mono(106) - 7._dp/2._dp*mono(107) - 8*mono(111) - 124*mono(112) + 705* &
     & mono(113) - 1298*mono(114) + 4263._dp/4._dp*mono(115) - 653._dp/2._dp*mono(116) - 74*mono(117) + 163._dp/ &
     & 2._dp*mono(118) - 43._dp/2._dp*mono(119) + 2*mono(120) - 8*mono(125) + 20*mono(126) - 50*mono(127) + 103* &
     & mono(128) - 113*mono(129) + 64*mono(130) - 18*mono(131) + 2*mono(132))))) + inv(8)**3*(49._dp/2._dp* &
     & mastsqrt(2)*mono(3)*mono(14)*sqrteval(2) - 11._dp/2._dp*mastsqrt(2)*mono(4)*mono(14)*sqrteval(2) + 1._dp/ &
     & 2._dp*mastsqrt(2)*mono(5)*mono(14)*sqrteval(2) + mono(14)*(-28*mastsqrt(2)*sqrteval(2) - mastsqrt(2)*mono(14)* &
     & sqrteval(2) + 29._dp/2._dp*mastsqrt(2)*mono(15)*sqrteval(2) - 36*mastsqrt(2)*mono(16)*sqrteval(2) + 63._dp/ &
     & 2._dp*mastsqrt(2)*mono(17)*sqrteval(2) - 23._dp/2._dp*mastsqrt(2)*mono(18)*sqrteval(2) + 3._dp/2._dp* &
     & mastsqrt(2)*mono(19)*sqrteval(2) + 3*mastsqrt(2)*mono(28)*sqrteval(2) + 1._dp/2._dp*mastsqrt(2)*mono(29)* &
     & sqrteval(2) - 7._dp/2._dp*mastsqrt(2)*mono(30)*sqrteval(2) + 15._dp/2._dp*mastsqrt(2)*mono(31)*sqrteval(2) - &
     &  13._dp/2._dp*mastsqrt(2)*mono(32)*sqrteval(2) + 3._dp/2._dp*mastsqrt(2)*mono(33)*sqrteval(2) + 3._dp/2._dp* &
     & mastsqrt(2)*mono(44)*sqrteval(2) + 1._dp/2._dp*mastsqrt(2)*mono(45)*sqrteval(2) - 1._dp/2._dp*mastsqrt(2)* &
     & mono(46)*sqrteval(2) + 1._dp/2._dp*mastsqrt(2)*mono(47)*sqrteval(2)) + mono(2)*(-55*mastsqrt(2)*mono(2)* &
     & mono(14)*sqrteval(2) + 49._dp/2._dp*mastsqrt(2)*mono(3)*mono(14)*sqrteval(2) - 11._dp/2._dp*mastsqrt(2)* &
     & mono(4)*mono(14)*sqrteval(2) + 1._dp/2._dp*mastsqrt(2)*mono(5)*mono(14)*sqrteval(2) + mono(14)*(-83* &
     & mastsqrt(2)*sqrteval(2) - mastsqrt(2)*mono(14)*sqrteval(2) + 29._dp/2._dp*mastsqrt(2)*mono(15)*sqrteval(2) - &
     &  36*mastsqrt(2)*mono(16)*sqrteval(2) + 63._dp/2._dp*mastsqrt(2)*mono(17)*sqrteval(2) - 23._dp/2._dp* &
     & mastsqrt(2)*mono(18)*sqrteval(2) + 3._dp/2._dp*mastsqrt(2)*mono(19)*sqrteval(2) + 3*mastsqrt(2)*mono(28)* &
     & sqrteval(2) + 1._dp/2._dp*mastsqrt(2)*mono(29)*sqrteval(2) - 7._dp/2._dp*mastsqrt(2)*mono(30)*sqrteval(2) + &
     &  15._dp/2._dp*mastsqrt(2)*mono(31)*sqrteval(2) - 13._dp/2._dp*mastsqrt(2)*mono(32)*sqrteval(2) + 3._dp/2._dp* &
     & mastsqrt(2)*mono(33)*sqrteval(2) + 3._dp/2._dp*mastsqrt(2)*mono(44)*sqrteval(2) + 1._dp/2._dp*mastsqrt(2)* &
     & mono(45)*sqrteval(2) - 1._dp/2._dp*mastsqrt(2)*mono(46)*sqrteval(2) + 1._dp/2._dp*mastsqrt(2)*mono(47)* &
     & sqrteval(2)))) + inv(9)**3*(mono(3)*mono(14)*(-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + mastsqrt(4)* &
     & sqrteval(3)) + mono(4)*mono(14)*(-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + mastsqrt(4)*sqrteval(3)) + mono(5)* &
     & mono(14)*(-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + mastsqrt(4)*sqrteval(3)) + mono(14)*(mono(44)*(65._dp/2._dp* &
     & mastsqrt(3)*sqrteval(3) - 65*mastsqrt(4)*sqrteval(3)) + mono(42)*(18*mastsqrt(3)*sqrteval(3) - 36*mastsqrt(4)* &
     & sqrteval(3)) + mono(29)*(23._dp/2._dp*mastsqrt(3)*sqrteval(3) - 23*mastsqrt(4)*sqrteval(3)) + mono(32)* &
     & (17._dp/2._dp*mastsqrt(3)*sqrteval(3) - 17*mastsqrt(4)*sqrteval(3)) + mono(30)*(11._dp/2._dp*mastsqrt(3)* &
     & sqrteval(3) - 11*mastsqrt(4)*sqrteval(3)) + mono(46)*(9._dp/2._dp*mastsqrt(3)*sqrteval(3) - 9*mastsqrt(4)* &
     & sqrteval(3)) + mono(18)*(7._dp/2._dp*mastsqrt(3)*sqrteval(3) - 7*mastsqrt(4)*sqrteval(3)) + mono(17)*(1._dp/ &
     & 2._dp*mastsqrt(3)*sqrteval(3) - mastsqrt(4)*sqrteval(3)) + mono(15)*(-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + &
     &  mastsqrt(4)*sqrteval(3)) + mono(47)*(-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + mastsqrt(4)*sqrteval(3)) + &
     &  mono(19)*(-3._dp/2._dp*mastsqrt(3)*sqrteval(3) + 3*mastsqrt(4)*sqrteval(3)) + mono(33)*(-3._dp/2._dp* &
     & mastsqrt(3)*sqrteval(3) + 3*mastsqrt(4)*sqrteval(3)) + mono(16)*(-3*mastsqrt(3)*sqrteval(3) + 6*mastsqrt(4)* &
     & sqrteval(3)) + mono(28)*(-6*mastsqrt(3)*sqrteval(3) + 12*mastsqrt(4)*sqrteval(3)) + mono(31)*(-31._dp/2._dp* &
     & mastsqrt(3)*sqrteval(3) + 31*mastsqrt(4)*sqrteval(3)) + mono(45)*(-33._dp/2._dp*mastsqrt(3)*sqrteval(3) + 33* &
     & mastsqrt(4)*sqrteval(3)) + mono(43)*(-36*mastsqrt(3)*sqrteval(3) + 72*mastsqrt(4)*sqrteval(3)))) + inv(9)**3* &
     & mono(2)*(mono(3)*mono(14)*(-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + mastsqrt(4)*sqrteval(3)) + mono(4)*mono(14)* &
     & (-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + mastsqrt(4)*sqrteval(3)) + mono(5)*mono(14)*(-1._dp/2._dp*mastsqrt(3)* &
     & sqrteval(3) + mastsqrt(4)*sqrteval(3)) + mono(14)*(mono(44)*(65._dp/2._dp*mastsqrt(3)*sqrteval(3) - 65* &
     & mastsqrt(4)*sqrteval(3)) + mono(42)*(18*mastsqrt(3)*sqrteval(3) - 36*mastsqrt(4)*sqrteval(3)) + mono(29)* &
     & (23._dp/2._dp*mastsqrt(3)*sqrteval(3) - 23*mastsqrt(4)*sqrteval(3)) + mono(32)*(17._dp/2._dp*mastsqrt(3)* &
     & sqrteval(3) - 17*mastsqrt(4)*sqrteval(3)) + mono(30)*(11._dp/2._dp*mastsqrt(3)*sqrteval(3) - 11*mastsqrt(4)* &
     & sqrteval(3)) + mono(46)*(9._dp/2._dp*mastsqrt(3)*sqrteval(3) - 9*mastsqrt(4)*sqrteval(3)) + mono(18)*(7._dp/ &
     & 2._dp*mastsqrt(3)*sqrteval(3) - 7*mastsqrt(4)*sqrteval(3)) + mono(17)*(1._dp/2._dp*mastsqrt(3)*sqrteval(3) - &
     &  mastsqrt(4)*sqrteval(3)) + mono(15)*(-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + mastsqrt(4)*sqrteval(3)) + &
     &  mono(47)*(-1._dp/2._dp*mastsqrt(3)*sqrteval(3) + mastsqrt(4)*sqrteval(3)) + mono(19)*(-3._dp/2._dp* &
     & mastsqrt(3)*sqrteval(3) + 3*mastsqrt(4)*sqrteval(3)) + mono(33)*(-3._dp/2._dp*mastsqrt(3)*sqrteval(3) + 3* &
     & mastsqrt(4)*sqrteval(3)) + mono(16)*(-3*mastsqrt(3)*sqrteval(3) + 6*mastsqrt(4)*sqrteval(3)) + mono(28)*(-6* &
     & mastsqrt(3)*sqrteval(3) + 12*mastsqrt(4)*sqrteval(3)) + mono(31)*(-31._dp/2._dp*mastsqrt(3)*sqrteval(3) + 31* &
     & mastsqrt(4)*sqrteval(3)) + mono(45)*(-33._dp/2._dp*mastsqrt(3)*sqrteval(3) + 33*mastsqrt(4)*sqrteval(3)) + &
     &  mono(43)*(-36*mastsqrt(3)*sqrteval(3) + 72*mastsqrt(4)*sqrteval(3)))) + mono(1)*(-124*inv(8)**3*mastsqrt(2)* &
     & mono(1)*mono(14)*sqrteval(2) + inv(8)**3*(172*mastsqrt(2)*mono(2)*mono(14)*sqrteval(2) - 49*mastsqrt(2)* &
     & mono(3)*mono(14)*sqrteval(2) + 11*mastsqrt(2)*mono(4)*mono(14)*sqrteval(2) - mastsqrt(2)*mono(5)*mono(14)* &
     & sqrteval(2) + mono(14)*(118*mastsqrt(2)*sqrteval(2) + 2*mastsqrt(2)*mono(14)*sqrteval(2) - 29*mastsqrt(2)* &
     & mono(15)*sqrteval(2) + 72*mastsqrt(2)*mono(16)*sqrteval(2) - 63*mastsqrt(2)*mono(17)*sqrteval(2) + 23* &
     & mastsqrt(2)*mono(18)*sqrteval(2) - 3*mastsqrt(2)*mono(19)*sqrteval(2) - 6*mastsqrt(2)*mono(28)*sqrteval(2) - &
     &  mastsqrt(2)*mono(29)*sqrteval(2) + 7*mastsqrt(2)*mono(30)*sqrteval(2) - 15*mastsqrt(2)*mono(31)*sqrteval(2) + &
     &  13*mastsqrt(2)*mono(32)*sqrteval(2) - 3*mastsqrt(2)*mono(33)*sqrteval(2) - 3*mastsqrt(2)*mono(44)* &
     & sqrteval(2) - mastsqrt(2)*mono(45)*sqrteval(2) + mastsqrt(2)*mono(46)*sqrteval(2) - mastsqrt(2)*mono(47)* &
     & sqrteval(2))) + inv(9)**3*(mono(3)*mono(14)*(mastsqrt(3)*sqrteval(3) - 2*mastsqrt(4)*sqrteval(3)) + mono(4)* &
     & mono(14)*(mastsqrt(3)*sqrteval(3) - 2*mastsqrt(4)*sqrteval(3)) + mono(5)*mono(14)*(mastsqrt(3)*sqrteval(3) - &
     &  2*mastsqrt(4)*sqrteval(3)) + mono(14)*(mono(43)*(72*mastsqrt(3)*sqrteval(3) - 144*mastsqrt(4)*sqrteval(3)) + &
     &  mono(45)*(33*mastsqrt(3)*sqrteval(3) - 66*mastsqrt(4)*sqrteval(3)) + mono(31)*(31*mastsqrt(3)*sqrteval(3) - &
     &  62*mastsqrt(4)*sqrteval(3)) + mono(28)*(12*mastsqrt(3)*sqrteval(3) - 24*mastsqrt(4)*sqrteval(3)) + mono(16)* &
     & (6*mastsqrt(3)*sqrteval(3) - 12*mastsqrt(4)*sqrteval(3)) + mono(19)*(3*mastsqrt(3)*sqrteval(3) - 6* &
     & mastsqrt(4)*sqrteval(3)) + mono(33)*(3*mastsqrt(3)*sqrteval(3) - 6*mastsqrt(4)*sqrteval(3)) + mono(15)* &
     & (mastsqrt(3)*sqrteval(3) - 2*mastsqrt(4)*sqrteval(3)) + mono(47)*(mastsqrt(3)*sqrteval(3) - 2*mastsqrt(4)* &
     & sqrteval(3)) + mono(17)*(-(mastsqrt(3)*sqrteval(3)) + 2*mastsqrt(4)*sqrteval(3)) + mono(18)*(-7*mastsqrt(3)* &
     & sqrteval(3) + 14*mastsqrt(4)*sqrteval(3)) + mono(46)*(-9*mastsqrt(3)*sqrteval(3) + 18*mastsqrt(4)* &
     & sqrteval(3)) + mono(30)*(-11*mastsqrt(3)*sqrteval(3) + 22*mastsqrt(4)*sqrteval(3)) + mono(32)*(-17* &
     & mastsqrt(3)*sqrteval(3) + 34*mastsqrt(4)*sqrteval(3)) + mono(29)*(-23*mastsqrt(3)*sqrteval(3) + 46* &
     & mastsqrt(4)*sqrteval(3)) + mono(42)*(-36*mastsqrt(3)*sqrteval(3) + 72*mastsqrt(4)*sqrteval(3)) + mono(44)*(- &
     & 65*mastsqrt(3)*sqrteval(3) + 130*mastsqrt(4)*sqrteval(3))))))))

    c2_g_nnlo_C = ndoubl*c2_g_nnlo_C
    cL_g_nnlo_C = ndoubl*cL_g_nnlo_C
    c3_g_nnlo_C = ndoubl*c3_g_nnlo_C
  
  end subroutine ci_g_1_nnlo

end module mod_cis_nnlo_1
