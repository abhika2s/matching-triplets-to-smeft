"""
One-loop matching of the real scalar triplet Sigma ~ (1,3,0) onto the SMEFT (Warsaw basis).

AUTO-GENERATED from the Matchete output (RealTripletOnly_V1.nb), identical to the paper tables
(tab:re-tri-*): C_{H^2} replaced by its UV expression with 1/eps -> 0, truncated at O(Q_1),
Y_d = Y_e = 0, standard Higgs quartic V > lam (H^dag H)^2, t^a = sigma^a/2.

UV couplings: muS = mu_Sigma [TeV], lamS = lambda_Sigma, rhoS = rho_Sigma
              (as in the paper's real-triplet Lagrangian)
Notation as in the paper:  x(n) = muS^(n-2)/M^n,  Q1 = 1/(16 pi^2),  L = log(mubar^2/M^2).
All right-hand-side couplings are UV-theory MSbar parameters at mubar.
Conventions are MATCHETE's (D_mu = d_mu - i g A_mu); conversion to WCxf is done in make_runcard.py.
Flavour: Yu is a 3x3 sympy Matrix, indices i,j,k,l run over 0,1,2.  Coefficients not listed vanish.
"""
from sympy import symbols, Rational as R, KroneckerDelta as KD, conjugate

gL, gY, gs, lam, mu2 = symbols('g_L g_Y g_s lambda mu2')
M, muS, lamS, rhoS = symbols('M mu_Sigma lambda_Sigma rho_Sigma')
Q1, L = symbols('Q1 L')


def x(n):
    return muS**(n - 2) / M**n


def wilson_coefficients(Yu):
    """Return {name: callable(flavour indices) -> sympy expression}."""
    return {
    'gL': lambda: (
        gL + R(-1,6)*gL**3*Q1*L),
    'Yu': lambda i, j: (
        Yu[i,j] + R(-3,16)*x(4)*M**2*Q1*Yu[i,j]
         + R(17,16)*x(4)*mu2*Q1*Yu[i,j] + R(3,8)*x(4)*mu2*Q1*L*Yu[i,j]),
    'lam': lambda: (
        lam + R(-1,8)*x(4)*M**2
         + R(1,2)*x(4)*mu2 + R(-23,48)*gL**2*x(4)*mu2*Q1
         + R(-1,60)*gL**4*x(2)*mu2*Q1 + R(-5,16)*gY**2*x(4)*mu2*Q1
         + R(-13,4)*lam*x(4)*M**2*Q1 + R(31,2)*lam*x(4)*mu2*Q1
         + 2*lamS*x(4)*M**2*Q1 + R(-37,8)*lamS*x(4)*mu2*Q1
         + R(-5,8)*rhoS*x(4)*M**2*Q1 + 5*rhoS*x(4)*mu2*Q1
         + R(3,8)*x(6)*M**(-2)*mu2**2*Q1 + R(25,32)*x(6)*M**2*Q1
         + R(-25,8)*x(6)*mu2*Q1 + R(-17,24)*gL**2*x(4)*mu2*Q1*L
         + R(-3,8)*gY**2*x(4)*mu2*Q1*L + R(-5,2)*lam*x(4)*M**2*Q1*L
         + 9*lam*x(4)*mu2*Q1*L + R(-3,4)*lamS**2*Q1*L
         + R(5,4)*lamS*x(4)*M**2*Q1*L + R(-13,4)*lamS*x(4)*mu2*Q1*L
         + R(-5,8)*rhoS*x(4)*M**2*Q1*L + 5*rhoS*x(4)*mu2*Q1*L
         + R(3,8)*x(6)*M**(-2)*mu2**2*Q1*L + R(1,2)*x(6)*M**2*Q1*L
         + R(-5,4)*x(6)*mu2*Q1*L),
    'mu2': lambda: (
        mu2 + R(3,2)*lamS*M**2*Q1
         + R(-9,8)*x(4)*M**2*mu2*Q1 + R(3,4)*x(4)*M**4*Q1
         + R(11,4)*x(4)*mu2**2*Q1 + R(3,2)*lamS*M**2*Q1*L
         + R(-3,4)*x(4)*M**2*mu2*Q1*L + R(3,4)*x(4)*M**4*Q1*L
         + R(3,2)*x(4)*mu2**2*Q1*L),
    'CH': lambda: (
        lam*x(4) + R(-1,8)*lamS*x(4)
         + R(-1,8)*x(6) + R(-23,24)*gL**2*lam*x(4)*Q1
         + R(23,192)*gL**2*x(6)*Q1 + R(-1,30)*gL**4*lam*x(2)*Q1
         + R(1,240)*gL**4*x(4)*Q1 + R(-5,8)*gY**2*lam*x(4)*Q1
         + R(5,64)*gY**2*x(6)*Q1 + 24*lam**2*x(4)*Q1
         - 11*lam*x(6)*Q1 + R(13,8)*lamS**2*x(4)*Q1
         + R(-1,4)*lamS**3*x(2)*Q1 + R(-53,4)*lamS*lam*x(4)*Q1
         + R(-5,4)*lamS*rhoS*x(4)*Q1 + R(225,64)*lamS*x(6)*Q1
         + 10*rhoS*lam*x(4)*Q1 + R(-35,16)*rhoS*x(6)*Q1
         + R(31,32)*x(8)*Q1 + R(-17,12)*gL**2*lam*x(4)*Q1*L
         + R(17,96)*gL**2*x(6)*Q1*L + R(-3,4)*gY**2*lam*x(4)*Q1*L
         + R(3,32)*gY**2*x(6)*Q1*L + 16*lam**2*x(4)*Q1*L
         - 6*lam*x(6)*Q1*L + R(-19,2)*lamS*lam*x(4)*Q1*L
         + R(-5,8)*lamS*rhoS*x(4)*Q1*L + R(55,32)*lamS*x(6)*Q1*L
         + 10*rhoS*lam*x(4)*Q1*L + R(-15,8)*rhoS*x(6)*Q1*L
         + R(5,16)*x(8)*Q1*L),
    'CHB': lambda: (
        R(1,16)*gY**2*x(4)*Q1),
    'CHBox': lambda: (
        R(1,8)*x(4) + R(-9,32)*gL**2*x(4)*Q1
         + R(-1,80)*gL**4*x(2)*Q1 + R(-31,96)*gY**2*x(4)*Q1
         + R(3,2)*lam*x(4)*Q1 + R(-1,8)*lamS**2*x(2)*Q1
         + R(-7,16)*lamS*x(4)*Q1 + R(5,4)*rhoS*x(4)*Q1
         + R(-19,64)*x(6)*Q1 + R(-7,16)*gL**2*x(4)*Q1*L
         + R(-5,16)*gY**2*x(4)*Q1*L + lam*x(4)*Q1*L
         + R(-1,2)*lamS*x(4)*Q1*L + R(5,4)*rhoS*x(4)*Q1*L
         + R(-1,16)*x(6)*Q1*L),
    'CHd': lambda i, j: (
        R(17,288)*gY**2*x(4)*Q1*KD(i,j) + R(1,48)*gY**2*x(4)*Q1*L*KD(i,j)),
    'CHD': lambda: (
        R(-1,2)*x(4) + R(-5,16)*gL**2*x(4)*Q1
         + R(-17,48)*gY**2*x(4)*Q1 + R(-3,2)*lam*x(4)*Q1
         + 2*lamS*x(4)*Q1 - 5*rhoS*x(4)*Q1
         + R(5,16)*x(6)*Q1 + R(-3,8)*gL**2*x(4)*Q1*L
         + R(-1,8)*gY**2*x(4)*Q1*L - lam*x(4)*Q1*L
         + 2*lamS*x(4)*Q1*L - 5*rhoS*x(4)*Q1*L
         + R(-1,8)*x(6)*Q1*L),
    'CHe': lambda i, j: (
        R(17,96)*gY**2*x(4)*Q1*KD(i,j) + R(1,16)*gY**2*x(4)*Q1*L*KD(i,j)),
    'CHl1': lambda i, j: (
        R(17,192)*gY**2*x(4)*Q1*KD(i,j) + R(1,32)*gY**2*x(4)*Q1*L*KD(i,j)),
    'CHl3': lambda i, j: (
        R(7,192)*gL**2*x(4)*Q1*KD(i,j) + R(-1,120)*gL**4*x(2)*Q1*KD(i,j)
         + R(1,96)*gL**2*x(4)*Q1*L*KD(i,j)),
    'CHq1': lambda i, j: (
        R(-17,576)*gY**2*x(4)*Q1*KD(i,j) + R(-15,64)*x(4)*Q1*(Yu*Yu.H)[i,j]
         + R(-1,96)*gY**2*x(4)*Q1*L*KD(i,j) + R(-3,32)*x(4)*Q1*L*(Yu*Yu.H)[i,j]),
    'CHq3': lambda i, j: (
        R(7,192)*gL**2*x(4)*Q1*KD(i,j) + R(-1,120)*gL**4*x(2)*Q1*KD(i,j)
         + R(-5,64)*x(4)*Q1*(Yu*Yu.H)[i,j] + R(1,96)*gL**2*x(4)*Q1*L*KD(i,j)
         + R(-1,32)*x(4)*Q1*L*(Yu*Yu.H)[i,j]),
    'CHu': lambda i, j: (
        R(-17,144)*gY**2*x(4)*Q1*KD(i,j) + R(15,32)*x(4)*Q1*(Yu.H*Yu)[i,j]
         + R(-1,24)*gY**2*x(4)*Q1*L*KD(i,j) + R(3,16)*x(4)*Q1*L*(Yu.H*Yu)[i,j]),
    'CHW': lambda: (
        R(-1,48)*gL**2*x(4)*Q1 + R(1,12)*lamS*gL**2*x(2)*Q1),
    'Cll': lambda i, j, k, l: (
        R(1,240)*gL**4*x(2)*Q1*KD(i,j)*KD(k,l) + R(-1,120)*gL**4*x(2)*Q1*KD(i,l)*KD(j,k)),
    'Clq3': lambda i, j, k, l: (
        R(-1,120)*gL**4*x(2)*Q1*KD(i,j)*KD(k,l)),
    'Cqq3': lambda i, j, k, l: (
        R(-1,240)*gL**4*x(2)*Q1*KD(i,j)*KD(k,l)),
    'Cqu1': lambda i, j, k, l: (
        R(-1,48)*x(4)*Q1*Yu[i,l]*conjugate(Yu[j,k])),
    'Cqu8': lambda i, j, k, l: (
        R(-1,8)*x(4)*Q1*Yu[i,l]*conjugate(Yu[j,k])),
    'CuH': lambda i, j: (
        R(1,4)*x(4)*Yu[i,j] + R(-23,96)*gL**2*x(4)*Q1*Yu[i,j]
         + R(-1,120)*gL**4*x(2)*Q1*Yu[i,j] + R(-5,32)*gY**2*x(4)*Q1*Yu[i,j]
         + R(27,8)*lam*x(4)*Q1*Yu[i,j] + R(-21,16)*lamS*x(4)*Q1*Yu[i,j]
         + R(5,2)*rhoS*x(4)*Q1*Yu[i,j] + R(3,8)*x(4)*Q1*(Yu*Yu.H*Yu)[i,j]
         + R(-19,32)*x(6)*Q1*Yu[i,j] + R(-17,48)*gL**2*x(4)*Q1*L*Yu[i,j]
         + R(-3,16)*gY**2*x(4)*Q1*L*Yu[i,j] + R(5,4)*lam*x(4)*Q1*L*Yu[i,j]
         - lamS*x(4)*Q1*L*Yu[i,j] + R(5,2)*rhoS*x(4)*Q1*L*Yu[i,j]
         + R(1,2)*x(4)*Q1*L*(Yu*Yu.H*Yu)[i,j] + R(-1,32)*x(6)*Q1*L*Yu[i,j]),
    'CW': lambda: (
        R(-1,180)*gL**3*x(2)*Q1),
    }
