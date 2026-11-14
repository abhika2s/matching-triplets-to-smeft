"""
One-loop matching of the complex scalar triplet Delta ~ (1,3,1) onto the SMEFT (Warsaw basis).

AUTO-GENERATED from the Matchete output (ComplexTripletOnly_V1.nb), identical to the paper tables
(tab:co-tri-*): C_{H^2} replaced by its UV expression with 1/eps -> 0, truncated at O(Q_1),
Y_d = Y_e = 0, standard Higgs quartic V > lam (H^dag H)^2, t^a = sigma^a/2.

UV couplings: muD = mu_Delta [TeV], lamD = lambda_Delta, lamDp = lambda'_Delta,
              rhoD = rho_Delta, rhoDp = rho'_Delta  (as in the paper's complex-triplet Lagrangian)
Notation as in the paper:  y(n) = muD^(n-2)/M^n,  Q1 = 1/(16 pi^2),  L = log(mubar^2/M^2).
All right-hand-side couplings are UV-theory MSbar parameters at mubar.
Conventions are MATCHETE's (D_mu = d_mu - i g A_mu); conversion to WCxf is done in make_runcard.py.
Flavour: Yu is a 3x3 sympy Matrix, indices i,j,k,l run over 0,1,2.  Coefficients not listed vanish.
"""
from sympy import symbols, Rational as R, KroneckerDelta as KD, conjugate

gL, gY, gs, lam, mu2 = symbols('g_L g_Y g_s lambda mu2')
M, muD = symbols('M mu_Delta')
lamD, lamDp, rhoD, rhoDp = symbols("lambda_Delta lambda'_Delta rho_Delta rho'_Delta")
Q1, L = symbols('Q1 L')


def y(n):
    return muD**(n - 2) / M**n


def wilson_coefficients(Yu):
    """Return {name: callable(flavour indices) -> sympy expression}."""
    return {
    'gL': lambda: (
        gL + R(-1,3)*gL**3*Q1*L),
    'gY': lambda: (
        gY + R(-1,2)*gY**3*Q1*L),
    'Yu': lambda i, j: (
        Yu[i,j] + R(-3,4)*y(4)*M**2*Q1*Yu[i,j]
         + R(17,4)*y(4)*mu2*Q1*Yu[i,j] + R(3,2)*y(4)*mu2*Q1*L*Yu[i,j]),
    'lam': lambda: (
        lam + R(-1,2)*y(4)*M**2
         + y(4)*mu2 + R(-61,24)*gL**2*y(4)*mu2*Q1
         + R(-1,30)*gL**4*y(2)*mu2*Q1 + R(-5,8)*gY**2*y(4)*mu2*Q1
         - 13*lam*y(4)*M**2*Q1 + 59*lam*y(4)*mu2*Q1
         + 8*lamD*y(4)*M**2*Q1 + R(-29,2)*lamD*y(4)*mu2*Q1
         + R(1,6)*lamDp**2*y(2)*mu2*Q1 + 3*lamDp*y(4)*M**2*Q1
         + R(-59,6)*lamDp*y(4)*mu2*Q1 - 4*rhoD*y(4)*M**2*Q1
         + 16*rhoD*y(4)*mu2*Q1 - 2*rhoDp*y(4)*M**2*Q1
         + 8*rhoDp*y(4)*mu2*Q1 + 3*y(6)*M**(-2)*mu2**2*Q1
         + R(19,2)*y(6)*M**2*Q1 + R(-130,3)*y(6)*mu2*Q1
         + R(-43,12)*gL**2*y(4)*mu2*Q1*L + R(-3,4)*gY**2*y(4)*mu2*Q1*L
         - 10*lam*y(4)*M**2*Q1*L + 34*lam*y(4)*mu2*Q1*L
         + R(-3,2)*lamD**2*Q1*L + 5*lamD*y(4)*M**2*Q1*L
         - 9*lamD*y(4)*mu2*Q1*L + R(-1,4)*lamDp**2*Q1*L
         + 2*lamDp*y(4)*M**2*Q1*L - 7*lamDp*y(4)*mu2*Q1*L
         - 4*rhoD*y(4)*M**2*Q1*L + 16*rhoD*y(4)*mu2*Q1*L
         - 2*rhoDp*y(4)*M**2*Q1*L + 8*rhoDp*y(4)*mu2*Q1*L
         + 3*y(6)*M**(-2)*mu2**2*Q1*L + R(11,2)*y(6)*M**2*Q1*L
         - 20*y(6)*mu2*Q1*L),
    'mu2': lambda: (
        mu2 + 3*lamD*M**2*Q1
         + R(-9,2)*y(4)*M**2*mu2*Q1 + 3*y(4)*M**4*Q1
         + 11*y(4)*mu2**2*Q1 + 3*lamD*M**2*Q1*L
         - 3*y(4)*M**2*mu2*Q1*L + 3*y(4)*M**4*Q1*L
         + 6*y(4)*mu2**2*Q1*L),
    'Cdd': lambda i, j, k, l: (
        R(-1,180)*gY**4*y(2)*Q1*KD(i,j)*KD(k,l)),
    'Ced': lambda i, j, k, l: (
        R(-1,30)*gY**4*y(2)*Q1*KD(i,j)*KD(k,l)),
    'Cee': lambda i, j, k, l: (
        R(-1,40)*gY**4*y(2)*Q1*KD(i,j)*KD(k,l) + R(-1,40)*gY**4*y(2)*Q1*KD(i,l)*KD(j,k)),
    'Ceu': lambda i, j, k, l: (
        R(1,15)*gY**4*y(2)*Q1*KD(i,j)*KD(k,l)),
    'CH': lambda: (
        2*lam*y(4) + R(-1,2)*lamD*y(4)
         + R(-1,4)*lamDp*y(4) - y(6)
         + R(-61,12)*gL**2*lam*y(4)*Q1 + R(61,24)*gL**2*y(6)*Q1
         + R(-1,15)*gL**4*lam*y(2)*Q1 + R(1,30)*gL**4*y(4)*Q1
         + R(-5,4)*gY**2*lam*y(4)*Q1 + R(5,8)*gY**2*y(6)*Q1
         + 90*lam**2*y(4)*Q1 + R(-428,3)*lam*y(6)*Q1
         + R(13,2)*lamD**2*y(4)*Q1 + R(-1,2)*lamD**3*y(2)*Q1
         - 45*lamD*lam*y(4)*Q1 + R(-1,4)*lamD*lamDp**2*y(2)*Q1
         + 8*lamD*lamDp*y(4)*Q1 - 8*lamD*rhoD*y(4)*Q1
         - 4*lamD*rhoDp*y(4)*Q1 + R(171,4)*lamD*y(6)*Q1
         + R(1,3)*lamDp**2*lam*y(2)*Q1 + R(25,12)*lamDp**2*y(4)*Q1
         + R(-83,3)*lamDp*lam*y(4)*Q1 - 4*lamDp*rhoD*y(4)*Q1
         - 2*lamDp*rhoDp*y(4)*Q1 + R(605,24)*lamDp*y(6)*Q1
         + 32*rhoD*lam*y(4)*Q1 - 29*rhoD*y(6)*Q1
         + 16*rhoDp*lam*y(4)*Q1 - 17*rhoDp*y(6)*Q1
         + R(142,3)*y(8)*Q1 + R(-43,6)*gL**2*lam*y(4)*Q1*L
         + R(43,12)*gL**2*y(6)*Q1*L + R(-3,2)*gY**2*lam*y(4)*Q1*L
         + R(3,4)*gY**2*y(6)*Q1*L + 60*lam**2*y(4)*Q1*L
         - 80*lam*y(6)*Q1*L - 30*lamD*lam*y(4)*Q1*L
         + 4*lamD*lamDp*y(4)*Q1*L - 4*lamD*rhoD*y(4)*Q1*L
         - 2*lamD*rhoDp*y(4)*Q1*L + R(41,2)*lamD*y(6)*Q1*L
         + lamDp**2*y(4)*Q1*L - 20*lamDp*lam*y(4)*Q1*L
         + R(-7,2)*lamDp*rhoD*y(4)*Q1*L + R(-1,2)*lamDp*rhoDp*y(4)*Q1*L
         + R(57,4)*lamDp*y(6)*Q1*L + 32*rhoD*lam*y(4)*Q1*L
         - 24*rhoD*y(6)*Q1*L + 16*rhoDp*lam*y(4)*Q1*L
         - 12*rhoDp*y(6)*Q1*L + 20*y(8)*Q1*L),
    'CHB': lambda: (
        R(-1,4)*gY**2*y(4)*Q1 + R(1,4)*lamD*gY**2*y(2)*Q1),
    'CHBox': lambda: (
        R(1,2)*y(4) + R(-9,8)*gL**2*y(4)*Q1
         + R(-1,40)*gL**4*y(2)*Q1 + R(1,12)*gY**2*y(4)*Q1
         + R(-1,80)*gY**4*y(2)*Q1 + 6*lam*y(4)*Q1
         + R(-1,4)*lamD**2*y(2)*Q1 + R(-7,4)*lamD*y(4)*Q1
         + R(1,24)*lamDp**2*y(2)*Q1 + R(-25,12)*lamDp*y(4)*Q1
         + 8*rhoD*y(4)*Q1 + 4*rhoDp*y(4)*Q1
         + R(-67,12)*y(6)*Q1 + R(-7,4)*gL**2*y(4)*Q1*L
         + R(-1,4)*gY**2*y(4)*Q1*L + 4*lam*y(4)*Q1*L
         - 2*lamD*y(4)*Q1*L - 2*lamDp*y(4)*Q1*L
         + 8*rhoD*y(4)*Q1*L + 4*rhoDp*y(4)*Q1*L
         - 2*y(6)*Q1*L),
    'CHd': lambda i, j: (
        R(-19,72)*gY**2*y(4)*Q1*KD(i,j) + R(1,60)*gY**4*y(2)*Q1*KD(i,j)
         + R(-1,12)*gY**2*y(4)*Q1*L*KD(i,j)),
    'CHD': lambda: (
        y(4) + R(5,8)*gL**2*y(4)*Q1
         + R(23,24)*gY**2*y(4)*Q1 + R(-1,20)*gY**4*y(2)*Q1
         + 3*lam*y(4)*Q1 - 4*lamD*y(4)*Q1
         + R(-1,6)*lamDp**2*y(2)*Q1 + R(-11,3)*lamDp*y(4)*Q1
         + 16*rhoD*y(4)*Q1 + 8*rhoDp*y(4)*Q1
         + R(-17,3)*y(6)*Q1 + R(3,4)*gL**2*y(4)*Q1*L
         + R(-1,4)*gY**2*y(4)*Q1*L + 2*lam*y(4)*Q1*L
         - 4*lamD*y(4)*Q1*L - 4*lamDp*y(4)*Q1*L
         + 16*rhoD*y(4)*Q1*L + 8*rhoDp*y(4)*Q1*L
         - y(6)*Q1*L),
    'CHe': lambda i, j: (
        R(-19,24)*gY**2*y(4)*Q1*KD(i,j) + R(1,20)*gY**4*y(2)*Q1*KD(i,j)
         + R(-1,4)*gY**2*y(4)*Q1*L*KD(i,j)),
    'CHl1': lambda i, j: (
        R(-19,48)*gY**2*y(4)*Q1*KD(i,j) + R(1,40)*gY**4*y(2)*Q1*KD(i,j)
         + R(-1,8)*gY**2*y(4)*Q1*L*KD(i,j)),
    'CHl3': lambda i, j: (
        R(7,48)*gL**2*y(4)*Q1*KD(i,j) + R(-1,60)*gL**4*y(2)*Q1*KD(i,j)
         + R(1,24)*gL**2*y(4)*Q1*L*KD(i,j)),
    'CHq1': lambda i, j: (
        R(19,144)*gY**2*y(4)*Q1*KD(i,j) + R(-1,120)*gY**4*y(2)*Q1*KD(i,j)
         + R(15,16)*y(4)*Q1*(Yu*Yu.H)[i,j] + R(1,24)*gY**2*y(4)*Q1*L*KD(i,j)
         + R(3,8)*y(4)*Q1*L*(Yu*Yu.H)[i,j]),
    'CHq3': lambda i, j: (
        R(7,48)*gL**2*y(4)*Q1*KD(i,j) + R(-1,60)*gL**4*y(2)*Q1*KD(i,j)
         + R(-5,16)*y(4)*Q1*(Yu*Yu.H)[i,j] + R(1,24)*gL**2*y(4)*Q1*L*KD(i,j)
         + R(-1,8)*y(4)*Q1*L*(Yu*Yu.H)[i,j]),
    'CHu': lambda i, j: (
        R(19,36)*gY**2*y(4)*Q1*KD(i,j) + R(-1,30)*gY**4*y(2)*Q1*KD(i,j)
         + R(-15,8)*y(4)*Q1*(Yu.H*Yu)[i,j] + R(1,6)*gY**2*y(4)*Q1*L*KD(i,j)
         + R(-3,4)*y(4)*Q1*L*(Yu.H*Yu)[i,j]),
    'CHW': lambda: (
        R(-1,12)*gL**2*y(4)*Q1 + R(1,6)*lamD*gL**2*y(2)*Q1),
    'CHWB': lambda: (
        R(-5,12)*gL*gY*y(4)*Q1 + R(1,6)*lamDp*gL*gY*y(2)*Q1),
    'Cld': lambda i, j, k, l: (
        R(-1,60)*gY**4*y(2)*Q1*KD(i,j)*KD(k,l)),
    'Cle': lambda i, j, k, l: (
        R(-1,20)*gY**4*y(2)*Q1*KD(i,j)*KD(k,l)),
    'Cll': lambda i, j, k, l: (
        R(1,120)*gL**4*y(2)*Q1*KD(i,j)*KD(k,l) + R(-1,60)*gL**4*y(2)*Q1*KD(i,l)*KD(j,k)
         + R(-1,80)*gY**4*y(2)*Q1*KD(i,j)*KD(k,l)),
    'Clq1': lambda i, j, k, l: (
        R(1,120)*gY**4*y(2)*Q1*KD(i,j)*KD(k,l)),
    'Clq3': lambda i, j, k, l: (
        R(-1,60)*gL**4*y(2)*Q1*KD(i,j)*KD(k,l)),
    'Clu': lambda i, j, k, l: (
        R(1,30)*gY**4*y(2)*Q1*KD(i,j)*KD(k,l)),
    'Cqd1': lambda i, j, k, l: (
        R(1,180)*gY**4*y(2)*Q1*KD(i,j)*KD(k,l)),
    'Cqe': lambda i, j, k, l: (
        R(1,60)*gY**4*y(2)*Q1*KD(i,j)*KD(k,l)),
    'Cqq1': lambda i, j, k, l: (
        R(-1,720)*gY**4*y(2)*Q1*KD(i,j)*KD(k,l)),
    'Cqq3': lambda i, j, k, l: (
        R(-1,120)*gL**4*y(2)*Q1*KD(i,j)*KD(k,l)),
    'Cqu1': lambda i, j, k, l: (
        R(-1,90)*gY**4*y(2)*Q1*KD(i,j)*KD(k,l) + R(-1,12)*y(4)*Q1*Yu[i,l]*conjugate(Yu[j,k])),
    'Cqu8': lambda i, j, k, l: (
        R(-1,2)*y(4)*Q1*Yu[i,l]*conjugate(Yu[j,k])),
    'Cud1': lambda i, j, k, l: (
        R(1,45)*gY**4*y(2)*Q1*KD(i,j)*KD(k,l)),
    'CuH': lambda i, j: (
        R(1,2)*y(4)*Yu[i,j] + R(-61,48)*gL**2*y(4)*Q1*Yu[i,j]
         + R(-1,60)*gL**4*y(2)*Q1*Yu[i,j] + R(-5,16)*gY**2*y(4)*Q1*Yu[i,j]
         + 12*lam*y(4)*Q1*Yu[i,j] + R(-13,4)*lamD*y(4)*Q1*Yu[i,j]
         + R(1,12)*lamDp**2*y(2)*Q1*Yu[i,j] + R(-35,12)*lamDp*y(4)*Q1*Yu[i,j]
         + 8*rhoD*y(4)*Q1*Yu[i,j] + 4*rhoDp*y(4)*Q1*Yu[i,j]
         + R(5,8)*y(4)*Q1*(Yu*Yu.H*Yu)[i,j] + R(-205,24)*y(6)*Q1*Yu[i,j]
         + R(-43,24)*gL**2*y(4)*Q1*L*Yu[i,j] + R(-3,8)*gY**2*y(4)*Q1*L*Yu[i,j]
         + 4*lam*y(4)*Q1*L*Yu[i,j] - 2*lamD*y(4)*Q1*L*Yu[i,j]
         - 2*lamDp*y(4)*Q1*L*Yu[i,j] + 8*rhoD*y(4)*Q1*L*Yu[i,j]
         + 4*rhoDp*y(4)*Q1*L*Yu[i,j] + R(5,4)*y(4)*Q1*L*(Yu*Yu.H*Yu)[i,j]
         - 2*y(6)*Q1*L*Yu[i,j]),
    'Cuu': lambda i, j, k, l: (
        R(-1,45)*gY**4*y(2)*Q1*KD(i,j)*KD(k,l)),
    'CW': lambda: (
        R(-1,90)*gL**3*y(2)*Q1),
    }
