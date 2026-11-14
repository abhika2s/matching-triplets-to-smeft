/* ==========================================================================
   triplet_even.h  --  Z2-even triplet (Case 1) -> real-singlet DMEFT matching
   for the micrOMEGAs model SM_RealSingletDMEFT (FeynRules / CalcHEP files).

   Expressions: tree-level + one-loop matching (Matchete), Z2-even column of the
   online tables, auto-generated from the notebooks (do not edit by hand).
     x_n = mu^(n-2)/M^n ,  Q1 = 1/(16 pi^2) ,  L = log(mubar^2/M^2)
   Units: M, mu, mup in TeV  ->  F_i in TeV^-2.
   With LamEFT = 1000 GeV in the model, f_i (model) = F_i (TeV^-2) numerically.
   SM couplings: lam = lambda_SM (V > lam (H^dag H)^2), gL = gw, gY = g1, yt.
   [F_uphi]_33 = Fu (its Y_u factor is replaced by yt).
   ========================================================================== */
#ifndef TRIPLET_EVEN_H
#define TRIPLET_EVEN_H
#include <math.h>
#include <stdio.h>

enum { TRIP_REAL = 1, TRIP_COMPLEX = 2, TRIP_GM = 3 };   /* REAL, COMPLEX are CalcHEP macros */

typedef struct {          /* UV parameters (TeV for dimensionful ones)          */
  double M;               /* triplet mass M_Sigma / M_Delta / M_GM              */
  double mu;              /* trilinear mu_Sigma / mu_Delta / mu_GM              */
  double mup;             /* mu'_GM (GM only, else ignored)                     */
  double eta;             /* DM-triplet portal eta_Sigma / eta_Delta / eta_GM   */
  double lT, lTp;         /* lambda_T, lambda'_T  (lTp ignored for real)        */
  double rT, rTp;         /* rho_T, rho'_T        (rTp ignored for real)        */
} EvenUV;

typedef struct { double F2, F3, FW, FB, Fu, CHbox, CHD; } EvenCoeffs;

/* lphi: Higgs portal (EFT input); mubar: matching/evaluation scale in TeV */
static void evenTripletCoeffs(int model, EvenUV p, double lphi, double mubar,
                              double lam, double gL, double gY, double yt, EvenCoeffs *c)
{
  const double Q1 = 1.0/(16.0*M_PI*M_PI);
  double M = p.M, mu = p.mu, mup = p.mup, eta = p.eta;
  double lT = p.lT, lTp = p.lTp, rT = p.rT, rTp = p.rTp;
  double L = log(mubar*mubar/(M*M));
  (void)mup; (void)lTp; (void)rTp;
  c->F2 = c->F3 = c->FW = c->FB = c->Fu = c->CHbox = c->CHD = 0.0;
  switch (model) {
    case TRIP_REAL: /* real triplet, Z2-even */
      c->F2 = (1.0/8.0)*L*Q1*pow(eta, 2)*pow(mu, 2)/pow(M, 4) - (1.0/8.0)*L*Q1*eta*lT*pow(mu, 2)/pow(M, 4) - (5.0/4.0)*L*Q1*eta*lam*pow(mu, 2)/pow(M, 4) - (1.0/2.0)*L*Q1*eta*lphi*pow(mu, 2)/pow(M, 4) - (5.0/16.0)*L*Q1*eta*pow(mu, 2)*rT/pow(M, 4) - (17.0/48.0)*L*Q1*pow(gL, 2)*lphi*pow(mu, 2)/pow(M, 4) - (3.0/16.0)*L*Q1*pow(gY, 2)*lphi*pow(mu, 2)/pow(M, 4) - (13.0/8.0)*L*Q1*lT*lphi*pow(mu, 2)/pow(M, 4) + (9.0/2.0)*L*Q1*lam*lphi*pow(mu, 2)/pow(M, 4) + (1.0/2.0)*L*Q1*pow(lphi, 2)*pow(mu, 2)/pow(M, 4) + (5.0/2.0)*L*Q1*lphi*pow(mu, 2)*rT/pow(M, 4) + (1.0/8.0)*L*Q1*eta*pow(mu, 4)/pow(M, 6) - (5.0/8.0)*L*Q1*lphi*pow(mu, 4)/pow(M, 6) - (3.0/8.0)*Q1*eta*pow(lT, 2)/pow(M, 2) - (1.0/120.0)*Q1*pow(gL, 4)*lphi/pow(M, 2) + (1.0/8.0)*Q1*pow(eta, 2)*pow(mu, 2)/pow(M, 4) + (7.0/8.0)*Q1*eta*lT*pow(mu, 2)/pow(M, 4) - (23.0/8.0)*Q1*eta*lam*pow(mu, 2)/pow(M, 4) - (1.0/2.0)*Q1*eta*lphi*pow(mu, 2)/pow(M, 4) - (5.0/8.0)*Q1*eta*pow(mu, 2)*rT/pow(M, 4) - (23.0/96.0)*Q1*pow(gL, 2)*lphi*pow(mu, 2)/pow(M, 4) - (5.0/32.0)*Q1*pow(gY, 2)*lphi*pow(mu, 2)/pow(M, 4) - (37.0/16.0)*Q1*lT*lphi*pow(mu, 2)/pow(M, 4) + (31.0/4.0)*Q1*lam*lphi*pow(mu, 2)/pow(M, 4) + (1.0/2.0)*Q1*pow(lphi, 2)*pow(mu, 2)/pow(M, 4) + (5.0/2.0)*Q1*lphi*pow(mu, 2)*rT/pow(M, 4) - (1.0/16.0)*eta*pow(mu, 2)/pow(M, 4) + (1.0/4.0)*lphi*pow(mu, 2)/pow(M, 4) + (21.0/32.0)*Q1*eta*pow(mu, 4)/pow(M, 6) - (25.0/16.0)*Q1*lphi*pow(mu, 4)/pow(M, 6);
      c->F3 = (3.0/16.0)*L*Q1*lphi*pow(mu, 2)/pow(M, 4) - (1.0/8.0)*Q1*eta*lT/pow(M, 2) + (1.0/32.0)*Q1*eta*pow(mu, 2)/pow(M, 4) + (9.0/32.0)*Q1*lphi*pow(mu, 2)/pow(M, 4);
      c->FW = (1.0/24.0)*Q1*eta*pow(gL, 2)/pow(M, 2);
      c->FB = 0.0;
      c->Fu = (3.0/16.0)*L*Q1*lphi*pow(mu, 2)*yt/pow(M, 4) - (3.0/32.0)*Q1*eta*pow(mu, 2)*yt/pow(M, 4) + (17.0/32.0)*Q1*lphi*pow(mu, 2)*yt/pow(M, 4);
      c->CHbox = -(7.0/16.0)*L*Q1*pow(gL, 2)*pow(mu, 2)/pow(M, 4) - (5.0/16.0)*L*Q1*pow(gY, 2)*pow(mu, 2)/pow(M, 4) - (1.0/2.0)*L*Q1*lT*pow(mu, 2)/pow(M, 4) + L*Q1*lam*pow(mu, 2)/pow(M, 4) + (5.0/4.0)*L*Q1*pow(mu, 2)*rT/pow(M, 4) - (1.0/16.0)*L*Q1*pow(mu, 4)/pow(M, 6) - (1.0/80.0)*Q1*pow(gL, 4)/pow(M, 2) - (1.0/8.0)*Q1*pow(lT, 2)/pow(M, 2) - (9.0/32.0)*Q1*pow(gL, 2)*pow(mu, 2)/pow(M, 4) - (31.0/96.0)*Q1*pow(gY, 2)*pow(mu, 2)/pow(M, 4) - (7.0/16.0)*Q1*lT*pow(mu, 2)/pow(M, 4) + (3.0/2.0)*Q1*lam*pow(mu, 2)/pow(M, 4) + (5.0/4.0)*Q1*pow(mu, 2)*rT/pow(M, 4) + (1.0/8.0)*pow(mu, 2)/pow(M, 4) - (19.0/64.0)*Q1*pow(mu, 4)/pow(M, 6);
      c->CHD = -(3.0/8.0)*L*Q1*pow(gL, 2)*pow(mu, 2)/pow(M, 4) - (1.0/8.0)*L*Q1*pow(gY, 2)*pow(mu, 2)/pow(M, 4) + 2*L*Q1*lT*pow(mu, 2)/pow(M, 4) - L*Q1*lam*pow(mu, 2)/pow(M, 4) - 5*L*Q1*pow(mu, 2)*rT/pow(M, 4) - (1.0/8.0)*L*Q1*pow(mu, 4)/pow(M, 6) - (5.0/16.0)*Q1*pow(gL, 2)*pow(mu, 2)/pow(M, 4) - (17.0/48.0)*Q1*pow(gY, 2)*pow(mu, 2)/pow(M, 4) + 2*Q1*lT*pow(mu, 2)/pow(M, 4) - (3.0/2.0)*Q1*lam*pow(mu, 2)/pow(M, 4) - 5*Q1*pow(mu, 2)*rT/pow(M, 4) - (1.0/2.0)*pow(mu, 2)/pow(M, 4) + (5.0/16.0)*Q1*pow(mu, 4)/pow(M, 6);
      break;
    case TRIP_COMPLEX: /* complex triplet, Z2-even */
      c->F2 = (1.0/2.0)*L*Q1*pow(eta, 2)*pow(mu, 2)/pow(M, 4) - (1.0/2.0)*L*Q1*eta*lT*pow(mu, 2)/pow(M, 4) + L*Q1*eta*lTp*pow(mu, 2)/pow(M, 4) - 5*L*Q1*eta*lam*pow(mu, 2)/pow(M, 4) - 2*L*Q1*eta*lphi*pow(mu, 2)/pow(M, 4) - 2*L*Q1*eta*pow(mu, 2)*rT/pow(M, 4) - L*Q1*eta*pow(mu, 2)*rTp/pow(M, 4) - (43.0/24.0)*L*Q1*pow(gL, 2)*lphi*pow(mu, 2)/pow(M, 4) - (3.0/8.0)*L*Q1*pow(gY, 2)*lphi*pow(mu, 2)/pow(M, 4) - (9.0/2.0)*L*Q1*lT*lphi*pow(mu, 2)/pow(M, 4) - (7.0/2.0)*L*Q1*lTp*lphi*pow(mu, 2)/pow(M, 4) + 17*L*Q1*lam*lphi*pow(mu, 2)/pow(M, 4) + 2*L*Q1*pow(lphi, 2)*pow(mu, 2)/pow(M, 4) + 8*L*Q1*lphi*pow(mu, 2)*rT/pow(M, 4) + 4*L*Q1*lphi*pow(mu, 2)*rTp/pow(M, 4) + (5.0/2.0)*L*Q1*eta*pow(mu, 4)/pow(M, 6) - 10*L*Q1*lphi*pow(mu, 4)/pow(M, 6) - (3.0/4.0)*Q1*eta*pow(lT, 2)/pow(M, 2) - (1.0/8.0)*Q1*eta*pow(lTp, 2)/pow(M, 2) - (1.0/60.0)*Q1*pow(gL, 4)*lphi/pow(M, 2) + (1.0/12.0)*Q1*pow(lTp, 2)*lphi/pow(M, 2) + (1.0/2.0)*Q1*pow(eta, 2)*pow(mu, 2)/pow(M, 4) + (7.0/2.0)*Q1*eta*lT*pow(mu, 2)/pow(M, 4) + (5.0/2.0)*Q1*eta*lTp*pow(mu, 2)/pow(M, 4) - (23.0/2.0)*Q1*eta*lam*pow(mu, 2)/pow(M, 4) - 2*Q1*eta*lphi*pow(mu, 2)/pow(M, 4) - 4*Q1*eta*pow(mu, 2)*rT/pow(M, 4) - 2*Q1*eta*pow(mu, 2)*rTp/pow(M, 4) - (61.0/48.0)*Q1*pow(gL, 2)*lphi*pow(mu, 2)/pow(M, 4) - (5.0/16.0)*Q1*pow(gY, 2)*lphi*pow(mu, 2)/pow(M, 4) - (29.0/4.0)*Q1*lT*lphi*pow(mu, 2)/pow(M, 4) - (59.0/12.0)*Q1*lTp*lphi*pow(mu, 2)/pow(M, 4) + (59.0/2.0)*Q1*lam*lphi*pow(mu, 2)/pow(M, 4) + 2*Q1*pow(lphi, 2)*pow(mu, 2)/pow(M, 4) + 8*Q1*lphi*pow(mu, 2)*rT/pow(M, 4) + 4*Q1*lphi*pow(mu, 2)*rTp/pow(M, 4) - (1.0/4.0)*eta*pow(mu, 2)/pow(M, 4) + (1.0/2.0)*lphi*pow(mu, 2)/pow(M, 4) + (37.0/4.0)*Q1*eta*pow(mu, 4)/pow(M, 6) - (65.0/3.0)*Q1*lphi*pow(mu, 4)/pow(M, 6);
      c->F3 = (3.0/4.0)*L*Q1*lphi*pow(mu, 2)/pow(M, 4) - (1.0/4.0)*Q1*eta*lT/pow(M, 2) + (1.0/8.0)*Q1*eta*pow(mu, 2)/pow(M, 4) + (9.0/8.0)*Q1*lphi*pow(mu, 2)/pow(M, 4);
      c->FW = (1.0/12.0)*Q1*eta*pow(gL, 2)/pow(M, 2);
      c->FB = (1.0/8.0)*Q1*eta*pow(gY, 2)/pow(M, 2);
      c->Fu = (3.0/4.0)*L*Q1*lphi*pow(mu, 2)*yt/pow(M, 4) - (3.0/8.0)*Q1*eta*pow(mu, 2)*yt/pow(M, 4) + (17.0/8.0)*Q1*lphi*pow(mu, 2)*yt/pow(M, 4);
      c->CHbox = -(7.0/4.0)*L*Q1*pow(gL, 2)*pow(mu, 2)/pow(M, 4) - (1.0/4.0)*L*Q1*pow(gY, 2)*pow(mu, 2)/pow(M, 4) - 2*L*Q1*lT*pow(mu, 2)/pow(M, 4) - 2*L*Q1*lTp*pow(mu, 2)/pow(M, 4) + 4*L*Q1*lam*pow(mu, 2)/pow(M, 4) + 8*L*Q1*pow(mu, 2)*rT/pow(M, 4) + 4*L*Q1*pow(mu, 2)*rTp/pow(M, 4) - 2*L*Q1*pow(mu, 4)/pow(M, 6) - (1.0/40.0)*Q1*pow(gL, 4)/pow(M, 2) - (1.0/80.0)*Q1*pow(gY, 4)/pow(M, 2) - (1.0/4.0)*Q1*pow(lT, 2)/pow(M, 2) + (1.0/24.0)*Q1*pow(lTp, 2)/pow(M, 2) - (9.0/8.0)*Q1*pow(gL, 2)*pow(mu, 2)/pow(M, 4) + (1.0/12.0)*Q1*pow(gY, 2)*pow(mu, 2)/pow(M, 4) - (7.0/4.0)*Q1*lT*pow(mu, 2)/pow(M, 4) - (25.0/12.0)*Q1*lTp*pow(mu, 2)/pow(M, 4) + 6*Q1*lam*pow(mu, 2)/pow(M, 4) + 8*Q1*pow(mu, 2)*rT/pow(M, 4) + 4*Q1*pow(mu, 2)*rTp/pow(M, 4) + (1.0/2.0)*pow(mu, 2)/pow(M, 4) - (67.0/12.0)*Q1*pow(mu, 4)/pow(M, 6);
      c->CHD = (3.0/4.0)*L*Q1*pow(gL, 2)*pow(mu, 2)/pow(M, 4) - (1.0/4.0)*L*Q1*pow(gY, 2)*pow(mu, 2)/pow(M, 4) - 4*L*Q1*lT*pow(mu, 2)/pow(M, 4) - 4*L*Q1*lTp*pow(mu, 2)/pow(M, 4) + 2*L*Q1*lam*pow(mu, 2)/pow(M, 4) + 16*L*Q1*pow(mu, 2)*rT/pow(M, 4) + 8*L*Q1*pow(mu, 2)*rTp/pow(M, 4) - L*Q1*pow(mu, 4)/pow(M, 6) - (1.0/20.0)*Q1*pow(gY, 4)/pow(M, 2) - (1.0/6.0)*Q1*pow(lTp, 2)/pow(M, 2) + (5.0/8.0)*Q1*pow(gL, 2)*pow(mu, 2)/pow(M, 4) + (23.0/24.0)*Q1*pow(gY, 2)*pow(mu, 2)/pow(M, 4) - 4*Q1*lT*pow(mu, 2)/pow(M, 4) - (11.0/3.0)*Q1*lTp*pow(mu, 2)/pow(M, 4) + 3*Q1*lam*pow(mu, 2)/pow(M, 4) + 16*Q1*pow(mu, 2)*rT/pow(M, 4) + 8*Q1*pow(mu, 2)*rTp/pow(M, 4) + pow(mu, 2)/pow(M, 4) - (17.0/3.0)*Q1*pow(mu, 4)/pow(M, 6);
      break;
    case TRIP_GM: /* gm triplet, Z2-even */
      c->F2 = (3.0/8.0)*L*Q1*pow(eta, 2)*pow(mu, 2)/pow(M, 4) - (3.0/2.0)*L*Q1*eta*lT*pow(mu, 2)/pow(M, 4) + (3.0/2.0)*L*Q1*eta*lTp*pow(mu, 2)/pow(M, 4) + (3.0/4.0)*L*Q1*eta*lTp*mu*mup/pow(M, 4) - (15.0/4.0)*L*Q1*eta*lam*pow(mu, 2)/pow(M, 4) - (3.0/2.0)*L*Q1*eta*lphi*pow(mu, 2)/pow(M, 4) - (33.0/16.0)*L*Q1*eta*pow(mu, 2)*rT/pow(M, 4) - (3.0/2.0)*L*Q1*eta*pow(mu, 2)*rTp/pow(M, 4) - (5.0/4.0)*L*Q1*pow(gL, 2)*lphi*pow(mu, 2)/pow(M, 4) - (3.0/8.0)*L*Q1*pow(gY, 2)*lphi*pow(mu, 2)/pow(M, 4) - (31.0/8.0)*L*Q1*lT*lphi*pow(mu, 2)/pow(M, 4) - (25.0/4.0)*L*Q1*lTp*lphi*pow(mu, 2)/pow(M, 4) - 2*L*Q1*lTp*lphi*mu*mup/pow(M, 4) + 13*L*Q1*lam*lphi*pow(mu, 2)/pow(M, 4) + (3.0/2.0)*L*Q1*pow(lphi, 2)*pow(mu, 2)/pow(M, 4) + 11*L*Q1*lphi*pow(mu, 2)*rT/pow(M, 4) + 8*L*Q1*lphi*pow(mu, 2)*rTp/pow(M, 4) + (3.0/2.0)*L*Q1*eta*pow(mu, 4)/pow(M, 6) - (3.0/4.0)*L*Q1*eta*pow(mu, 2)*pow(mup, 2)/pow(M, 6) - (25.0/4.0)*L*Q1*lphi*pow(mu, 4)/pow(M, 6) + (3.0/4.0)*L*Q1*lphi*pow(mu, 3)*mup/pow(M, 6) + 2*L*Q1*lphi*pow(mu, 2)*pow(mup, 2)/pow(M, 6) - (9.0/8.0)*Q1*eta*pow(lT, 2)/pow(M, 2) - (3.0/8.0)*Q1*eta*pow(lTp, 2)/pow(M, 2) - (1.0/40.0)*Q1*pow(gL, 4)*lphi/pow(M, 2) + (1.0/6.0)*Q1*pow(lTp, 2)*lphi/pow(M, 2) + (3.0/8.0)*Q1*pow(eta, 2)*pow(mu, 2)/pow(M, 4) + (21.0/8.0)*Q1*eta*lT*pow(mu, 2)/pow(M, 4) + (15.0/4.0)*Q1*eta*lTp*pow(mu, 2)/pow(M, 4) + (3.0/4.0)*Q1*eta*lTp*mu*mup/pow(M, 4) - (69.0/8.0)*Q1*eta*lam*pow(mu, 2)/pow(M, 4) - (3.0/2.0)*Q1*eta*lphi*pow(mu, 2)/pow(M, 4) - (33.0/8.0)*Q1*eta*pow(mu, 2)*rT/pow(M, 4) - 3*Q1*eta*pow(mu, 2)*rTp/pow(M, 4) - (7.0/8.0)*Q1*pow(gL, 2)*lphi*pow(mu, 2)/pow(M, 4) - (5.0/16.0)*Q1*pow(gY, 2)*lphi*pow(mu, 2)/pow(M, 4) - (95.0/16.0)*Q1*lT*lphi*pow(mu, 2)/pow(M, 4) - (199.0/24.0)*Q1*lTp*lphi*pow(mu, 2)/pow(M, 4) - (1.0/3.0)*Q1*lTp*lphi*mu*mup/pow(M, 4) + (45.0/2.0)*Q1*lam*lphi*pow(mu, 2)/pow(M, 4) + (3.0/2.0)*Q1*pow(lphi, 2)*pow(mu, 2)/pow(M, 4) + 11*Q1*lphi*pow(mu, 2)*rT/pow(M, 4) + 8*Q1*lphi*pow(mu, 2)*rTp/pow(M, 4) - (3.0/16.0)*eta*pow(mu, 2)/pow(M, 4) + (1.0/2.0)*lphi*pow(mu, 2)/pow(M, 4) + (177.0/32.0)*Q1*eta*pow(mu, 4)/pow(M, 6) - (3.0/2.0)*Q1*eta*pow(mu, 3)*mup/pow(M, 6) - (3.0/8.0)*Q1*eta*pow(mu, 2)*pow(mup, 2)/pow(M, 6) - (637.0/48.0)*Q1*lphi*pow(mu, 4)/pow(M, 6) + (97.0/24.0)*Q1*lphi*pow(mu, 3)*mup/pow(M, 6) + (1.0/6.0)*Q1*lphi*pow(mu, 2)*pow(mup, 2)/pow(M, 6);
      c->F3 = (9.0/16.0)*L*Q1*lphi*pow(mu, 2)/pow(M, 4) - (3.0/8.0)*Q1*eta*lT/pow(M, 2) + (3.0/32.0)*Q1*eta*pow(mu, 2)/pow(M, 4) + (27.0/32.0)*Q1*lphi*pow(mu, 2)/pow(M, 4);
      c->FW = (1.0/8.0)*Q1*eta*pow(gL, 2)/pow(M, 2);
      c->FB = (1.0/8.0)*Q1*eta*pow(gY, 2)/pow(M, 2);
      c->Fu = (9.0/16.0)*L*Q1*lphi*pow(mu, 2)*yt/pow(M, 4) - (9.0/32.0)*Q1*eta*pow(mu, 2)*yt/pow(M, 4) + (51.0/32.0)*Q1*lphi*pow(mu, 2)*yt/pow(M, 4);
      c->CHbox = -(21.0/16.0)*L*Q1*pow(gL, 2)*pow(mu, 2)/pow(M, 4) - (7.0/16.0)*L*Q1*pow(gY, 2)*pow(mu, 2)/pow(M, 4) - (3.0/2.0)*L*Q1*lT*pow(mu, 2)/pow(M, 4) - 3*L*Q1*lTp*pow(mu, 2)/pow(M, 4) - (3.0/2.0)*L*Q1*lTp*mu*mup/pow(M, 4) + 3*L*Q1*lam*pow(mu, 2)/pow(M, 4) + (33.0/4.0)*L*Q1*pow(mu, 2)*rT/pow(M, 4) + 6*L*Q1*pow(mu, 2)*rTp/pow(M, 4) - (21.0/16.0)*L*Q1*pow(mu, 4)/pow(M, 6) + (3.0/2.0)*L*Q1*pow(mu, 2)*pow(mup, 2)/pow(M, 6) - (3.0/80.0)*Q1*pow(gL, 4)/pow(M, 2) - (1.0/80.0)*Q1*pow(gY, 4)/pow(M, 2) - (3.0/8.0)*Q1*pow(lT, 2)/pow(M, 2) + (1.0/8.0)*Q1*pow(lTp, 2)/pow(M, 2) - (27.0/32.0)*Q1*pow(gL, 2)*pow(mu, 2)/pow(M, 4) - (9.0/32.0)*Q1*pow(gY, 2)*pow(mu, 2)/pow(M, 4) - (21.0/16.0)*Q1*lT*pow(mu, 2)/pow(M, 4) - (25.0/8.0)*Q1*lTp*pow(mu, 2)/pow(M, 4) - (1.0/4.0)*Q1*lTp*mu*mup/pow(M, 4) + (9.0/2.0)*Q1*lam*pow(mu, 2)/pow(M, 4) + (33.0/4.0)*Q1*pow(mu, 2)*rT/pow(M, 4) + 6*Q1*pow(mu, 2)*rTp/pow(M, 4) + (3.0/8.0)*pow(mu, 2)/pow(M, 4) - (211.0/64.0)*Q1*pow(mu, 4)/pow(M, 6) + (13.0/8.0)*Q1*pow(mu, 3)*mup/pow(M, 6) + (1.0/8.0)*Q1*pow(mu, 2)*pow(mup, 2)/pow(M, 6);
      c->CHD = -(1.0/4.0)*L*Q1*pow(gY, 2)*pow(mu, 2)/pow(M, 4) - (1.0/20.0)*Q1*pow(gY, 4)/pow(M, 2) + (1.0/8.0)*Q1*pow(gY, 2)*pow(mu, 2)/pow(M, 4);
      break;
    default: printf("evenTripletCoeffs: unknown model %d\n", model);
  }
}

/* Higgs wave-function factor 1+c, c = v^2 (C_HBox - C_HD/4)  (v in TeV) */
static double evenHiggsNorm(EvenCoeffs *c, double vTeV)
{ return 1.0 + vTeV*vTeV*(c->CHbox - 0.25*c->CHD); }

#endif
