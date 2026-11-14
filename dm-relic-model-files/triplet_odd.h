/* ==========================================================================
   triplet_odd.h  --  Z2-odd triplet (Case 2) -> real-singlet DMEFT matching
   for the micrOMEGAs model SM_RealSingletDMEFT (same CalcHEP files as Case 1).

   Expressions: tree-level + one-loop matching (Matchete), Z2-odd column of the
   online tables, auto-generated from the notebooks (do not edit by hand).
     Q1 = 1/(16 pi^2),  L = log(mubar^2/M^2),  mu_T = mu'_T = 0 (forbidden by Z2)
   Tree level: F2 = c kappa^2/M^2,  c = 1/8 (real), 1/2 (complex), 3/8 (GM).
   Units: M in TeV -> F_i in TeV^-2  (= model f_i for LamEFT = 1000 GeV).
   SM couplings: lam = lambda_SM (V > lam (H^dag H)^2), gL = gw, gY = g1, yt.
   rphi = rho_phi: the CalcHEP model has no phi^4 term, keep rphi = 0.
   ========================================================================== */
#ifndef TRIPLET_ODD_H
#define TRIPLET_ODD_H
#include <math.h>
#include <stdio.h>

enum { TRIP_REAL = 1, TRIP_COMPLEX = 2, TRIP_GM = 3 };   /* REAL, COMPLEX are CalcHEP macros */

typedef struct {          /* UV parameters (M in TeV)                                  */
  double M;               /* triplet mass M_Sigma / M_Delta / M_GM                     */
  double kap;             /* kappa_Sigma / kappa_Delta / kappa_GM  (phi-H-H-T coupling) */
  double kapp;            /* kappa'_GM (GM only, else ignored)                         */
  double eta;             /* DM-triplet portal eta                                     */
  double lT, lTp;         /* lambda_T, lambda'_T  (lTp ignored for real)               */
  double rT, rTp;         /* rho_T, rho'_T        (rTp ignored for real)               */
  double rphi;            /* rho_phi (keep 0: not in the CalcHEP model)                */
} OddUV;

typedef struct { double F2, F3, FW, FB, Fu, CHbox, CHD; } OddCoeffs;

static void oddTripletCoeffs(int model, OddUV p, double lphi, double mubar,
                             double lam, double gL, double gY, double yt, OddCoeffs *c)
{
  const double Q1 = 1.0/(16.0*M_PI*M_PI);
  double M = p.M, kap = p.kap, kapp = p.kapp, eta = p.eta;
  double lT = p.lT, lTp = p.lTp, rT = p.rT, rTp = p.rTp, rphi = p.rphi;
  double L = log(mubar*mubar/(M*M));
  (void)kapp; (void)lTp; (void)rTp; (void)L; (void)lam; (void)gY;
  c->F2 = c->F3 = c->FW = c->FB = c->Fu = c->CHbox = c->CHD = 0.0;
  switch (model) {
    case TRIP_REAL: /* real triplet, Z2-odd */
      c->F2 = -(1.0/4.0)*L*Q1*eta*pow(kap, 2)/pow(M, 2) - (1.0/2.0)*L*Q1*pow(kap, 2)*lT/pow(M, 2) + (5.0/2.0)*L*Q1*pow(kap, 2)*lam/pow(M, 2) + (1.0/2.0)*L*Q1*pow(kap, 2)*lphi/pow(M, 2) + (5.0/8.0)*L*Q1*pow(kap, 2)*rT/pow(M, 2) + (3.0/8.0)*L*Q1*pow(kap, 2)*rphi/pow(M, 2) - (5.0/16.0)*Q1*eta*pow(kap, 2)/pow(M, 2) - (3.0/8.0)*Q1*eta*pow(lT, 2)/pow(M, 2) - (1.0/120.0)*Q1*pow(gL, 4)*lphi/pow(M, 2) - (5.0/4.0)*Q1*pow(kap, 2)*lT/pow(M, 2) + (13.0/4.0)*Q1*pow(kap, 2)*lam/pow(M, 2) + Q1*pow(kap, 2)*lphi/pow(M, 2) + (5.0/8.0)*Q1*pow(kap, 2)*rT/pow(M, 2) + (3.0/8.0)*Q1*pow(kap, 2)*rphi/pow(M, 2) + (1.0/8.0)*pow(kap, 2)/pow(M, 2);
      c->F3 = -(1.0/8.0)*Q1*eta*lT/pow(M, 2) + (3.0/16.0)*Q1*pow(kap, 2)/pow(M, 2);
      c->FW = (1.0/24.0)*Q1*eta*pow(gL, 2)/pow(M, 2);
      c->FB = 0.0;
      c->Fu = (3.0/16.0)*Q1*pow(kap, 2)*yt/pow(M, 2);
      c->CHbox = -(1.0/80.0)*Q1*pow(gL, 4)/pow(M, 2) + (1.0/16.0)*Q1*pow(kap, 2)/pow(M, 2) - (1.0/8.0)*Q1*pow(lT, 2)/pow(M, 2);
      c->CHD = -(1.0/4.0)*Q1*pow(kap, 2)/pow(M, 2);
      break;
    case TRIP_COMPLEX: /* complex triplet, Z2-odd */
      c->F2 = -L*Q1*eta*pow(kap, 2)/pow(M, 2) - 2*L*Q1*pow(kap, 2)*lT/pow(M, 2) - 2*L*Q1*pow(kap, 2)*lTp/pow(M, 2) + 10*L*Q1*pow(kap, 2)*lam/pow(M, 2) + 2*L*Q1*pow(kap, 2)*lphi/pow(M, 2) + 4*L*Q1*pow(kap, 2)*rT/pow(M, 2) + 2*L*Q1*pow(kap, 2)*rTp/pow(M, 2) + (3.0/2.0)*L*Q1*pow(kap, 2)*rphi/pow(M, 2) - (5.0/4.0)*Q1*eta*pow(kap, 2)/pow(M, 2) - (3.0/4.0)*Q1*eta*pow(lT, 2)/pow(M, 2) - (1.0/8.0)*Q1*eta*pow(lTp, 2)/pow(M, 2) - (1.0/60.0)*Q1*pow(gL, 4)*lphi/pow(M, 2) - 5*Q1*pow(kap, 2)*lT/pow(M, 2) - 3*Q1*pow(kap, 2)*lTp/pow(M, 2) + 13*Q1*pow(kap, 2)*lam/pow(M, 2) + (15.0/4.0)*Q1*pow(kap, 2)*lphi/pow(M, 2) + 4*Q1*pow(kap, 2)*rT/pow(M, 2) + 2*Q1*pow(kap, 2)*rTp/pow(M, 2) + (3.0/2.0)*Q1*pow(kap, 2)*rphi/pow(M, 2) + (1.0/12.0)*Q1*pow(lTp, 2)*lphi/pow(M, 2) + (1.0/2.0)*pow(kap, 2)/pow(M, 2);
      c->F3 = -(1.0/4.0)*Q1*eta*lT/pow(M, 2) + (3.0/4.0)*Q1*pow(kap, 2)/pow(M, 2);
      c->FW = (1.0/12.0)*Q1*eta*pow(gL, 2)/pow(M, 2);
      c->FB = (1.0/8.0)*Q1*eta*pow(gY, 2)/pow(M, 2);
      c->Fu = (3.0/4.0)*Q1*pow(kap, 2)*yt/pow(M, 2);
      c->CHbox = -(1.0/40.0)*Q1*pow(gL, 4)/pow(M, 2) - (1.0/80.0)*Q1*pow(gY, 4)/pow(M, 2) + (1.0/4.0)*Q1*pow(kap, 2)/pow(M, 2) - (1.0/4.0)*Q1*pow(lT, 2)/pow(M, 2) + (1.0/24.0)*Q1*pow(lTp, 2)/pow(M, 2);
      c->CHD = -(1.0/20.0)*Q1*pow(gY, 4)/pow(M, 2) + (1.0/2.0)*Q1*pow(kap, 2)/pow(M, 2) - (1.0/6.0)*Q1*pow(lTp, 2)/pow(M, 2);
      break;
    case TRIP_GM: /* gm triplet, Z2-odd */
      c->F2 = -(3.0/4.0)*L*Q1*eta*pow(kap, 2)/pow(M, 2) - (3.0/2.0)*L*Q1*pow(kap, 2)*lT/pow(M, 2) - 3*L*Q1*pow(kap, 2)*lTp/pow(M, 2) + (15.0/2.0)*L*Q1*pow(kap, 2)*lam/pow(M, 2) + (3.0/2.0)*L*Q1*pow(kap, 2)*lphi/pow(M, 2) + (33.0/8.0)*L*Q1*pow(kap, 2)*rT/pow(M, 2) + 3*L*Q1*pow(kap, 2)*rTp/pow(M, 2) + (9.0/8.0)*L*Q1*pow(kap, 2)*rphi/pow(M, 2) - (3.0/2.0)*L*Q1*kap*kapp*lTp/pow(M, 2) - (15.0/16.0)*Q1*eta*pow(kap, 2)/pow(M, 2) - (9.0/8.0)*Q1*eta*pow(lT, 2)/pow(M, 2) - (3.0/8.0)*Q1*eta*pow(lTp, 2)/pow(M, 2) - (1.0/40.0)*Q1*pow(gL, 4)*lphi/pow(M, 2) - (15.0/4.0)*Q1*pow(kap, 2)*lT/pow(M, 2) - (9.0/2.0)*Q1*pow(kap, 2)*lTp/pow(M, 2) + (39.0/4.0)*Q1*pow(kap, 2)*lam/pow(M, 2) + (23.0/8.0)*Q1*pow(kap, 2)*lphi/pow(M, 2) + (33.0/8.0)*Q1*pow(kap, 2)*rT/pow(M, 2) + 3*Q1*pow(kap, 2)*rTp/pow(M, 2) + (9.0/8.0)*Q1*pow(kap, 2)*rphi/pow(M, 2) + (1.0/6.0)*Q1*pow(lTp, 2)*lphi/pow(M, 2) + (3.0/8.0)*pow(kap, 2)/pow(M, 2);
      c->F3 = -(3.0/8.0)*Q1*eta*lT/pow(M, 2) + (9.0/16.0)*Q1*pow(kap, 2)/pow(M, 2);
      c->FW = (1.0/8.0)*Q1*eta*pow(gL, 2)/pow(M, 2);
      c->FB = (1.0/8.0)*Q1*eta*pow(gY, 2)/pow(M, 2);
      c->Fu = (9.0/16.0)*Q1*pow(kap, 2)*yt/pow(M, 2);
      c->CHbox = -(3.0/80.0)*Q1*pow(gL, 4)/pow(M, 2) - (1.0/80.0)*Q1*pow(gY, 4)/pow(M, 2) + (3.0/16.0)*Q1*pow(kap, 2)/pow(M, 2) - (3.0/8.0)*Q1*pow(lT, 2)/pow(M, 2) + (1.0/8.0)*Q1*pow(lTp, 2)/pow(M, 2);
      c->CHD = -(1.0/20.0)*Q1*pow(gY, 4)/pow(M, 2);
      break;
    default: printf("oddTripletCoeffs: unknown model %d\n", model);
  }
}

/* Higgs wave-function factor 1+c, c = v^2 (C_HBox - C_HD/4)  (v in TeV) */
static double oddHiggsNorm(OddCoeffs *c, double vTeV)
{ return 1.0 + vTeV*vTeV*(c->CHbox - 0.25*c->CHD); }

#endif
