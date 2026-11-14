"""
One-loop matching of the custodial Georgi-Machacek model (real triplet Sigma ~ (1,3,0) + complex
triplet Delta ~ (1,3,1), common mass M) onto the SMEFT (Warsaw basis).

AUTO-GENERATED from the Matchete output (Georgi-Machacek_V1.nb, custodial version), identical to the
paper tables (tab:gm-*): C_{H^2} replaced by its UV expression with 1/eps -> 0, truncated at O(Q_1),
Y_d = Y_e = 0, standard Higgs quartic V > lam (H^dag H)^2, t^a = sigma^a/2.

UV couplings: muGM = mu_GM [TeV], muGMp = mu'_GM [TeV], lamGM = lambda_GM, lamGMp = lambda'_GM,
              rhoGM = rho_GM, rhoGMp = rho'_GM  (as in the paper's GM Lagrangian)
Notation as in the paper:  x(n) = muGM^(n-2)/M^n,  y = muGMp/M,  Q1 = 1/(16 pi^2),  L = log(mubar^2/M^2).
All right-hand-side couplings are UV-theory MSbar parameters at mubar.
Conventions are MATCHETE's (D_mu = d_mu - i g A_mu); conversion to WCxf is done in make_runcard.py.
Flavour: Yu is a 3x3 sympy Matrix, indices i,j,k,l run over 0,1,2.  Coefficients not listed vanish.
"""
from sympy import symbols, Rational as R, KroneckerDelta as KD, conjugate

gL, gY, gs, lam, mu2 = symbols('g_L g_Y g_s lambda mu2')
M, muGM, muGMp = symbols("M mu_GM mu'_GM")
lamGM, lamGMp, rhoGM, rhoGMp = symbols("lambda_GM lambda'_GM rho_GM rho'_GM")
Q1, L = symbols('Q1 L')


def x(n):
    return muGM**(n - 2) / M**n


y = muGMp / M


def wilson_coefficients(Yu):
    """Return {name: callable(flavour indices) -> sympy expression}."""
    return {
    'gL': lambda: (
        gL + R(-1,2)*gL**3*Q1*L),
    'gY': lambda: (
        gY + R(-1,2)*gY**3*Q1*L),
    'Yu': lambda i, j: (
        Yu[i,j] + R(-9,16)*x(4)*M**2*Q1*Yu[i,j]
         + R(51,16)*x(4)*mu2*Q1*Yu[i,j] + R(9,8)*x(4)*mu2*Q1*L*Yu[i,j]),
    'lam': lambda: (
        lam + R(-3,8)*x(4)*M**2
         + x(4)*mu2 + R(-7,4)*gL**2*x(4)*mu2*Q1
         + R(-1,20)*gL**4*x(2)*mu2*Q1 + R(-5,8)*gY**2*x(4)*mu2*Q1
         + R(-39,4)*lam*x(4)*M**2*Q1 + 45*lam*x(4)*mu2*Q1
         + R(33,4)*lamGM*x(4)*M**2*Q1 + R(-95,8)*lamGM*x(4)*mu2*Q1
         + R(1,3)*lamGMp**2*x(2)*mu2*Q1 + R(-2,3)*lamGMp*x(3)*y*mu2*Q1
         + R(9,2)*lamGMp*x(4)*M**2*Q1 + R(-199,12)*lamGMp*x(4)*mu2*Q1
         + R(-33,8)*rhoGM*x(4)*M**2*Q1 + 22*rhoGM*x(4)*mu2*Q1
         - 3*rhoGMp*x(4)*M**2*Q1 + 16*rhoGMp*x(4)*mu2*Q1
         + R(1,3)*x(4)*y**2*mu2*Q1 + R(-3,2)*x(5)*M**2*y*Q1
         + R(97,12)*x(5)*y*mu2*Q1 + R(9,4)*x(6)*M**(-2)*mu2**2*Q1
         + R(189,32)*x(6)*M**2*Q1 + R(-637,24)*x(6)*mu2*Q1
         + R(-5,2)*gL**2*x(4)*mu2*Q1*L + R(-3,4)*gY**2*x(4)*mu2*Q1*L
         + R(-15,2)*lam*x(4)*M**2*Q1*L + 26*lam*x(4)*mu2*Q1*L
         + R(-9,4)*lamGM**2*Q1*L + 6*lamGM*x(4)*M**2*Q1*L
         + R(-31,4)*lamGM*x(4)*mu2*Q1*L + R(-3,4)*lamGMp**2*Q1*L
         + R(3,2)*lamGMp*x(3)*M**2*y*Q1*L - 4*lamGMp*x(3)*y*mu2*Q1*L
         + 3*lamGMp*x(4)*M**2*Q1*L + R(-25,2)*lamGMp*x(4)*mu2*Q1*L
         + R(-33,8)*rhoGM*x(4)*M**2*Q1*L + 22*rhoGM*x(4)*mu2*Q1*L
         - 3*rhoGMp*x(4)*M**2*Q1*L + 16*rhoGMp*x(4)*mu2*Q1*L
         + R(-3,4)*x(4)*M**2*y**2*Q1*L + 4*x(4)*y**2*mu2*Q1*L
         + R(3,2)*x(5)*y*mu2*Q1*L + R(9,4)*x(6)*M**(-2)*mu2**2*Q1*L
         + R(15,4)*x(6)*M**2*Q1*L + R(-25,2)*x(6)*mu2*Q1*L),
    'mu2': lambda: (
        mu2 + R(9,2)*lamGM*M**2*Q1
         + R(-27,8)*x(4)*M**2*mu2*Q1 + R(9,4)*x(4)*M**4*Q1
         + R(33,4)*x(4)*mu2**2*Q1 + R(9,2)*lamGM*M**2*Q1*L
         + R(-9,4)*x(4)*M**2*mu2*Q1*L + R(9,4)*x(4)*M**4*Q1*L
         + R(9,2)*x(4)*mu2**2*Q1*L),
    'Cdd': lambda i, j, k, l: (
        R(-1,180)*gY**4*x(2)*Q1*KD(i,j)*KD(k,l)),
    'Ced': lambda i, j, k, l: (
        R(-1,30)*gY**4*x(2)*Q1*KD(i,j)*KD(k,l)),
    'Cee': lambda i, j, k, l: (
        R(-1,40)*gY**4*x(2)*Q1*KD(i,j)*KD(k,l) + R(-1,40)*gY**4*x(2)*Q1*KD(i,l)*KD(j,k)),
    'Ceu': lambda i, j, k, l: (
        R(1,15)*gY**4*x(2)*Q1*KD(i,j)*KD(k,l)),
    'CH': lambda: (
        2*lam*x(4) + R(-3,8)*lamGM*x(4)
         + R(-3,8)*lamGMp*x(4) + R(1,8)*x(5)*y
         + R(-3,4)*x(6) + R(-7,2)*gL**2*lam*x(4)*Q1
         + R(21,16)*gL**2*x(6)*Q1 + R(-1,10)*gL**4*lam*x(2)*Q1
         + R(3,80)*gL**4*x(4)*Q1 + R(-5,4)*gY**2*lam*x(4)*Q1
         + R(15,32)*gY**2*x(6)*Q1 + 69*lam**2*x(4)*Q1
         + R(2,3)*lam*x(4)*y**2*Q1 + R(133,6)*lam*x(5)*y*Q1
         + R(-265,3)*lam*x(6)*Q1 + R(39,8)*lamGM**2*x(4)*Q1
         + R(-3,4)*lamGM**3*x(2)*Q1 + R(-143,4)*lamGM*lam*x(4)*Q1
         + R(-3,4)*lamGM*lamGMp**2*x(2)*Q1 + R(3,2)*lamGM*lamGMp*x(3)*y*Q1
         + 12*lamGM*lamGMp*x(4)*Q1 + R(-33,4)*lamGM*rhoGM*x(4)*Q1
         - 6*lamGM*rhoGMp*x(4)*Q1 + R(-3,4)*lamGM*x(4)*y**2*Q1
         + R(-21,4)*lamGM*x(5)*y*Q1 + R(1713,64)*lamGM*x(6)*Q1
         + R(2,3)*lamGMp**2*lam*x(2)*Q1 + R(3,16)*lamGMp**2*x(3)*y*Q1
         + R(107,16)*lamGMp**2*x(4)*Q1 + R(-1,16)*lamGMp**3*x(2)*Q1
         + R(-4,3)*lamGMp*lam*x(3)*y*Q1 + R(-271,6)*lamGMp*lam*x(4)*Q1
         + R(-33,4)*lamGMp*rhoGM*x(4)*Q1 - 6*lamGMp*rhoGMp*x(4)*Q1
         + R(-3,16)*lamGMp*x(4)*y**2*Q1 + R(-47,8)*lamGMp*x(5)*y*Q1
         + R(2059,64)*lamGMp*x(6)*Q1 + 44*rhoGM*lam*x(4)*Q1
         + R(33,8)*rhoGM*x(5)*y*Q1 + R(-441,16)*rhoGM*x(6)*Q1
         + 32*rhoGMp*lam*x(4)*Q1 + 3*rhoGMp*x(5)*y*Q1
         + R(-87,4)*rhoGMp*x(6)*Q1 + R(1,16)*x(5)*y**3*Q1
         + R(17,16)*x(6)*y**2*Q1 + R(-817,64)*x(7)*y*Q1
         + R(1465,64)*x(8)*Q1 - 5*gL**2*lam*x(4)*Q1*L
         + R(15,8)*gL**2*x(6)*Q1*L + R(-3,2)*gY**2*lam*x(4)*Q1*L
         + R(9,16)*gY**2*x(6)*Q1*L + 46*lam**2*x(4)*Q1*L
         + 8*lam*x(4)*y**2*Q1*L + 6*lam*x(5)*y*Q1*L
         + R(-101,2)*lam*x(6)*Q1*L + R(-9,4)*lamGM**2*x(4)*Q1*L
         + R(-49,2)*lamGM*lam*x(4)*Q1*L + R(3,2)*lamGM*lamGMp*x(3)*y*Q1*L
         + 6*lamGM*lamGMp*x(4)*Q1*L + R(-33,8)*lamGM*rhoGM*x(4)*Q1*L
         - 3*lamGM*rhoGMp*x(4)*Q1*L + R(-3,2)*lamGM*x(4)*y**2*Q1*L
         + R(-3,4)*lamGM*x(5)*y*Q1*L + R(423,32)*lamGM*x(6)*Q1*L
         + R(3,2)*lamGMp**2*x(3)*y*Q1*L + R(21,8)*lamGMp**2*x(4)*Q1*L
         - 8*lamGMp*lam*x(3)*y*Q1*L - 34*lamGMp*lam*x(4)*Q1*L
         + R(-15,2)*lamGMp*rhoGM*x(4)*Q1*L + R(-15,4)*lamGMp*rhoGMp*x(4)*Q1*L
         + R(-9,4)*lamGMp*x(4)*y**2*Q1*L + R(9,2)*lamGMp*x(5)*y*Q1*L
         + R(609,32)*lamGMp*x(6)*Q1*L + 44*rhoGM*lam*x(4)*Q1*L
         + R(27,8)*rhoGM*x(5)*y*Q1*L + R(-99,4)*rhoGM*x(6)*Q1*L
         + 32*rhoGMp*lam*x(4)*Q1*L + R(3,4)*rhoGMp*x(5)*y*Q1*L
         - 18*rhoGMp*x(6)*Q1*L + R(3,4)*x(5)*y**3*Q1*L
         + R(-9,2)*x(6)*y**2*Q1*L + R(-75,32)*x(7)*y*Q1*L
         + R(315,32)*x(8)*Q1*L),
    'CHB': lambda: (
        R(-1,16)*gY**2*x(4)*Q1 + R(1,4)*lamGM*gY**2*x(2)*Q1),
    'CHBox': lambda: (
        R(3,8)*x(4) + R(-27,32)*gL**2*x(4)*Q1
         + R(-3,80)*gL**4*x(2)*Q1 + R(-9,32)*gY**2*x(4)*Q1
         + R(-1,80)*gY**4*x(2)*Q1 + R(9,2)*lam*x(4)*Q1
         + R(-3,8)*lamGM**2*x(2)*Q1 + R(-21,16)*lamGM*x(4)*Q1
         + R(1,8)*lamGMp**2*x(2)*Q1 + R(-1,4)*lamGMp*x(3)*y*Q1
         + R(-25,8)*lamGMp*x(4)*Q1 + R(33,4)*rhoGM*x(4)*Q1
         + 6*rhoGMp*x(4)*Q1 + R(1,8)*x(4)*y**2*Q1
         + R(13,8)*x(5)*y*Q1 + R(-211,64)*x(6)*Q1
         + R(-21,16)*gL**2*x(4)*Q1*L + R(-7,16)*gY**2*x(4)*Q1*L
         + 3*lam*x(4)*Q1*L + R(-3,2)*lamGM*x(4)*Q1*L
         + R(-3,2)*lamGMp*x(3)*y*Q1*L - 3*lamGMp*x(4)*Q1*L
         + R(33,4)*rhoGM*x(4)*Q1*L + 6*rhoGMp*x(4)*Q1*L
         + R(3,2)*x(4)*y**2*Q1*L + R(-21,16)*x(6)*Q1*L),
    'CHd': lambda i, j: (
        R(-7,96)*gY**2*x(4)*Q1*KD(i,j) + R(1,60)*gY**4*x(2)*Q1*KD(i,j)
         + R(-1,48)*gY**2*x(4)*Q1*L*KD(i,j)),
    'CHD': lambda: (
        R(1,8)*gY**2*x(4)*Q1 + R(-1,20)*gY**4*x(2)*Q1
         + R(-1,4)*gY**2*x(4)*Q1*L),
    'CHe': lambda i, j: (
        R(-7,32)*gY**2*x(4)*Q1*KD(i,j) + R(1,20)*gY**4*x(2)*Q1*KD(i,j)
         + R(-1,16)*gY**2*x(4)*Q1*L*KD(i,j)),
    'CHl1': lambda i, j: (
        R(-7,64)*gY**2*x(4)*Q1*KD(i,j) + R(1,40)*gY**4*x(2)*Q1*KD(i,j)
         + R(-1,32)*gY**2*x(4)*Q1*L*KD(i,j)),
    'CHl3': lambda i, j: (
        R(7,64)*gL**2*x(4)*Q1*KD(i,j) + R(-1,40)*gL**4*x(2)*Q1*KD(i,j)
         + R(1,32)*gL**2*x(4)*Q1*L*KD(i,j)),
    'CHq1': lambda i, j: (
        R(7,192)*gY**2*x(4)*Q1*KD(i,j) + R(-1,120)*gY**4*x(2)*Q1*KD(i,j)
         + R(15,64)*x(4)*Q1*(Yu*Yu.H)[i,j] + R(1,96)*gY**2*x(4)*Q1*L*KD(i,j)
         + R(3,32)*x(4)*Q1*L*(Yu*Yu.H)[i,j]),
    'CHq3': lambda i, j: (
        R(7,64)*gL**2*x(4)*Q1*KD(i,j) + R(-1,40)*gL**4*x(2)*Q1*KD(i,j)
         + R(-15,64)*x(4)*Q1*(Yu*Yu.H)[i,j] + R(1,32)*gL**2*x(4)*Q1*L*KD(i,j)
         + R(-3,32)*x(4)*Q1*L*(Yu*Yu.H)[i,j]),
    'CHu': lambda i, j: (
        R(7,48)*gY**2*x(4)*Q1*KD(i,j) + R(-1,30)*gY**4*x(2)*Q1*KD(i,j)
         + R(-15,32)*x(4)*Q1*(Yu.H*Yu)[i,j] + R(1,24)*gY**2*x(4)*Q1*L*KD(i,j)
         + R(-3,16)*x(4)*Q1*L*(Yu.H*Yu)[i,j]),
    'CHW': lambda: (
        R(-1,16)*gL**2*x(4)*Q1 + R(1,4)*lamGM*gL**2*x(2)*Q1),
    'CHWB': lambda: (
        R(-1,6)*gL*gY*x(3)*y*Q1 + R(-5,24)*gL*gY*x(4)*Q1
         + R(1,6)*lamGMp*gL*gY*x(2)*Q1),
    'Cld': lambda i, j, k, l: (
        R(-1,60)*gY**4*x(2)*Q1*KD(i,j)*KD(k,l)),
    'Cle': lambda i, j, k, l: (
        R(-1,20)*gY**4*x(2)*Q1*KD(i,j)*KD(k,l)),
    'Cll': lambda i, j, k, l: (
        R(1,80)*gL**4*x(2)*Q1*KD(i,j)*KD(k,l) + R(-1,40)*gL**4*x(2)*Q1*KD(i,l)*KD(j,k)
         + R(-1,80)*gY**4*x(2)*Q1*KD(i,j)*KD(k,l)),
    'Clq1': lambda i, j, k, l: (
        R(1,120)*gY**4*x(2)*Q1*KD(i,j)*KD(k,l)),
    'Clq3': lambda i, j, k, l: (
        R(-1,40)*gL**4*x(2)*Q1*KD(i,j)*KD(k,l)),
    'Clu': lambda i, j, k, l: (
        R(1,30)*gY**4*x(2)*Q1*KD(i,j)*KD(k,l)),
    'Cqd1': lambda i, j, k, l: (
        R(1,180)*gY**4*x(2)*Q1*KD(i,j)*KD(k,l)),
    'Cqe': lambda i, j, k, l: (
        R(1,60)*gY**4*x(2)*Q1*KD(i,j)*KD(k,l)),
    'Cqq1': lambda i, j, k, l: (
        R(-1,720)*gY**4*x(2)*Q1*KD(i,j)*KD(k,l)),
    'Cqq3': lambda i, j, k, l: (
        R(-1,80)*gL**4*x(2)*Q1*KD(i,j)*KD(k,l)),
    'Cqu1': lambda i, j, k, l: (
        R(-1,90)*gY**4*x(2)*Q1*KD(i,j)*KD(k,l) + R(-1,16)*x(4)*Q1*Yu[i,l]*conjugate(Yu[j,k])),
    'Cqu8': lambda i, j, k, l: (
        R(-3,8)*x(4)*Q1*Yu[i,l]*conjugate(Yu[j,k])),
    'Cud1': lambda i, j, k, l: (
        R(1,45)*gY**4*x(2)*Q1*KD(i,j)*KD(k,l)),
    'CuH': lambda i, j: (
        R(1,2)*x(4)*Yu[i,j] + R(-7,8)*gL**2*x(4)*Q1*Yu[i,j]
         + R(-1,40)*gL**4*x(2)*Q1*Yu[i,j] + R(-5,16)*gY**2*x(4)*Q1*Yu[i,j]
         + R(75,8)*lam*x(4)*Q1*Yu[i,j] + R(-47,16)*lamGM*x(4)*Q1*Yu[i,j]
         + R(1,6)*lamGMp**2*x(2)*Q1*Yu[i,j] + R(-1,3)*lamGMp*x(3)*y*Q1*Yu[i,j]
         + R(-127,24)*lamGMp*x(4)*Q1*Yu[i,j] + 11*rhoGM*x(4)*Q1*Yu[i,j]
         + 8*rhoGMp*x(4)*Q1*Yu[i,j] + R(11,16)*x(4)*Q1*(Yu*Yu.H*Yu)[i,j]
         + R(1,6)*x(4)*y**2*Q1*Yu[i,j] + R(61,24)*x(5)*y*Q1*Yu[i,j]
         + R(-1081,192)*x(6)*Q1*Yu[i,j] + R(-5,4)*gL**2*x(4)*Q1*L*Yu[i,j]
         + R(-3,8)*gY**2*x(4)*Q1*L*Yu[i,j] + R(13,4)*lam*x(4)*Q1*L*Yu[i,j]
         - 2*lamGM*x(4)*Q1*L*Yu[i,j] - 2*lamGMp*x(3)*y*Q1*L*Yu[i,j]
         - 4*lamGMp*x(4)*Q1*L*Yu[i,j] + 11*rhoGM*x(4)*Q1*L*Yu[i,j]
         + 8*rhoGMp*x(4)*Q1*L*Yu[i,j] + R(9,8)*x(4)*Q1*L*(Yu*Yu.H*Yu)[i,j]
         + 2*x(4)*y**2*Q1*L*Yu[i,j] + R(-47,32)*x(6)*Q1*L*Yu[i,j]),
    'Cuu': lambda i, j, k, l: (
        R(-1,45)*gY**4*x(2)*Q1*KD(i,j)*KD(k,l)),
    'CW': lambda: (
        R(-1,60)*gL**3*x(2)*Q1),
    }
