"""
Build a SMEFiT UV-coupling runcard for the Georgi-Machacek model (custodial Sigma ~ (1,3,0) + Delta ~ (1,3,1), common mass M), using the ONE-LOOP matching
(gm_matching.py = the paper tables, tab:gm-*), or its TREE-LEVEL part only (Q1 -> 0).

Pipeline
  1. Matching expressions (Matchete conventions, Warsaw basis) with M, mubar = M (L = 0),
     Q1 = 1/16pi^2 and the SM couplings at mubar = M inserted -> each Wilson coefficient becomes
     a polynomial in the UV couplings (muGM [TeV], muGMp [TeV], lamGM, lamGMp, rhoGM, rhoGMp).
  2. Matchete -> WCxf Warsaw conventions (sign of D_mu, flavour-symmetry factors).
  3. WCxf -> SMEFiT basis, using SMEFiT's own dictionary (smefit/rge/wcxf.py: inverse_wcxf_translate)
     and its flavour assumptions (U(2)_q x U(2)_u x U(3)_d light quarks, top singled out).
  4. Write each SMEFiT coefficient as a 'constrain' = sum of monomials in the UV couplings.
  5. Write the runcard (datasets, RGE from M down to the data scales, nested-sampling settings).

Usage
  python make_runcard.py [M_TeV] [1L|tree]    # writes runcards/<RESULT_ID>.yaml and <RESULT_ID>_wcs.txt
                                              # defaults: M = 1 TeV, 1L;  RESULT_ID = <MODEL>_M<M>TeV_<1L|tree>
  smefit NS runcards/<RESULT_ID>.yaml         # results in ./<RESULT_ID>/
"""
import importlib.util
import json
import math
import sys
import pathlib

import sympy as sp
import yaml

import gm_matching as rtm

# =====================================================================================
# 0. USER SETTINGS
# =====================================================================================
HERE = pathlib.Path(__file__).resolve().parent
M_TEV = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0   # heavy mass in TeV (Lambda = 1 TeV in SMEFiT)
ORDER = sys.argv[2] if len(sys.argv) > 2 else '1L'          # '1L' = tree + one loop,  'tree' = tree only
assert ORDER in ('1L', 'tree'), ORDER
LOG_L = 0.0                       # L = log(mubar^2/M^2); mubar = M -> L = 0

# MSbar SM couplings at Q = M (SMDR v1.3, calc_RGrun Q; standard V > lam (H^dag H)^2;
# mu2 = -m2 in TeV^2). Add a new mass here after running SMDR.
SM_INPUTS = {
    0.5: dict(gL=0.642071, gY=0.360780, gs=1.093774, lam=0.107525, mu2=0.0088884,
              yt=0.879056, yb=0.014396, ytau=0.01007315),
    1.0: dict(gL=0.638541, gY=0.362221, gs=1.054698, lam=0.097165, mu2=0.0090399,
              yt=0.849833, yb=0.013779, ytau=0.01011436),
    5.0: dict(gL=0.630538, gY=0.365631, gs=0.978224, lam=0.077255, mu2=0.0093412,
              yt=0.792217, yb=0.012583, ytau=0.01018654),
}
SM_AT_M = SM_INPUTS[M_TEV]

# The matching has Y_d = Y_e = 0. If True, the TREE-LEVEL C_dH, C_eH (same universal form as
# C_uH, i.e. C_psiH/Y_psi = C_uH/Y_u at tree level) are added for b and tau.
ADD_TREE_B_TAU = False

# ---------------------------------------------------------------- MODEL-SPECIFIC BLOCK
MODEL = 'GeorgiMachacek'
# Fitted UV couplings: name -> (min, max). Only mu^2 enters, so mu >= 0 loses nothing.
UV_PRIORS = {
    'muGM': (0.0, 3.0),                     # mu_GM in TeV  (only muGM^2 and muGM*muGMp enter);
                                            # no T-parameter bound (custodial), so the bound is weak
    'muGMp': (-3.0, 3.0),                   # mu'_GM in TeV (its sign relative to mu_GM is physical)
    'lamGM': (-4 * math.pi, 4 * math.pi),   # lambda_GM
    'lamGMp': (-4 * math.pi, 4 * math.pi),  # lambda'_GM
    'rhoGM': (0.0, 4 * math.pi),            # rho_GM
    'rhoGMp': (-4 * math.pi, 4 * math.pi),  # rho'_GM
}
FIX_UV = {}                       # e.g. {'rhoS': 0.0} to remove a coupling from the fit
UV_SYMBOLS = {'muGM': rtm.muGM, 'muGMp': rtm.muGMp, 'lamGM': rtm.lamGM, 'lamGMp': rtm.lamGMp,
              'rhoGM': rtm.rhoGM, 'rhoGMp': rtm.rhoGMp}
# --------------------------------------------------------------------------------------

TAG = f'M{M_TEV:g}TeV'.replace('.', 'p')            # M1TeV, M0p5TeV, M5TeV
RESULT_ID = f'{MODEL}_{TAG}_{ORDER}'
RESULT_PATH = str(HERE)                             # results go to ./<RESULT_ID>/
DATABASE = '/home/abhik/SMEFiT/smefit_database'
USE_RGE = True                    # run C(M) down to the data scales with SMEFiT's RGE (wilson)
RG_MATRIX = HERE / 'rge_cache' / f'rge_{TAG}.pkl'   # reused if it exists, else computed
RG_MATRIX = str(RG_MATRIX) if RG_MATRIX.exists() else None
CUT_ABOVE_M = True               # True: drop data points with scale above M (EFT validity)
USE_QUAD = False                  # dimension-6 linear (consistent with one-loop dim-6 matching)
NS_SETTINGS = dict(nlive=5000, lepsilon=0.05, target_evidence_unc=0.5, target_post_unc=0.5,
                   frac_remain=0.01, store_raw=False, n_samples=20000)

# SMEFiT 3.0 global dataset list (smefit_database/runcards/A_LHC_NLO_LIN_IND.yaml)
DATASETS = 'smefit3_global'       # or an explicit list of {'name':..., 'order':...}

# =====================================================================================
# 1. Matching expressions -> polynomials in the UV couplings
# =====================================================================================
NUMERIC = {
    rtm.M: sp.Float(M_TEV), rtm.L: sp.Float(LOG_L), rtm.Q1: (1 / (16 * sp.pi**2)) if ORDER == '1L' else 0,
    rtm.gL: SM_AT_M['gL'], rtm.gY: SM_AT_M['gY'], rtm.gs: SM_AT_M['gs'],
    rtm.lam: SM_AT_M['lam'], rtm.mu2: SM_AT_M['mu2'],
}
Yu = sp.diag(0, 0, SM_AT_M['yt'])            # up-quark Yukawa: top only (SMEFiT 'top' scheme)
WC = rtm.wilson_coefficients(Yu)

def numeric(expr):
    """Insert M, L, Q1 and SM couplings; return an expanded polynomial in the UV couplings."""
    return sp.expand(sp.sympify(expr).subs(NUMERIC))

# =====================================================================================
# 2. Matchete -> WCxf Warsaw
# =====================================================================================
# (a) Covariant derivative: Matchete D = d - i g A (arXiv:2212.04510); WCxf/DsixTools/wilson
#     D = d + i g A. A -> -A maps one to the other and flips X_{mu nu}, so operators odd in field
#     strengths flip sign: here only C_W (W^3).
# (b) Flavour: Matchete sums over ALL flavour indices; WCxf stores a non-redundant set and sums each
#     stored entry once. Index tuples giving the same operator are therefore added (see orbit()).
WCXF_FROM_MATCHETE = {   # wcxf base -> (key in the matching module, sign)
    'phi': ('CH', 1), 'phiBox': ('CHBox', 1), 'phiD': ('CHD', 1), 'phiW': ('CHW', 1),
    'phiB': ('CHB', 1), 'phiWB': ('CHWB', 1), 'W': ('CW', -1),
    'phil1': ('CHl1', 1), 'phil3': ('CHl3', 1), 'phie': ('CHe', 1),
    'phiq1': ('CHq1', 1), 'phiq3': ('CHq3', 1), 'phiu': ('CHu', 1), 'phid': ('CHd', 1),
    'uphi': ('CuH', 1),
    'll': ('Cll', 1), 'ee': ('Cee', 1), 'uu': ('Cuu', 1), 'dd': ('Cdd', 1),
    'qq1': ('Cqq1', 1), 'qq3': ('Cqq3', 1), 'lq1': ('Clq1', 1), 'lq3': ('Clq3', 1),
    'le': ('Cle', 1), 'lu': ('Clu', 1), 'ld': ('Cld', 1), 'qe': ('Cqe', 1),
    'eu': ('Ceu', 1), 'ed': ('Ced', 1), 'ud1': ('Cud1', 1), 'qd1': ('Cqd1', 1),
    'qu1': ('Cqu1', 1), 'qu8': ('Cqu8', 1),
}

def orbit(base, ix):
    """Index tuples that give the SAME operator: same-field currents (prst) = (stpr);
    for ee also the Fierz identity (prst) = (ptsr)."""
    p, r, s, t = ix
    tuples = {(p, r, s, t)}
    if base in ('ll', 'qq1', 'qq3', 'uu', 'dd', 'ee'):
        tuples.add((s, t, p, r))
    if base == 'ee':
        tuples |= {(p, t, s, r), (s, r, p, t)}
    return tuples

TREE_B_TAU = {'dphi_33': 'yb', 'ephi_33': 'ytau'}

def wcxf_value(name):
    """Return the WCxf Warsaw coefficient `name` (e.g. 'phiq3_11', 'll_1122') as a sympy expr."""
    if ADD_TREE_B_TAU and name in TREE_B_TAU:
        c_tree = sp.expand(WC['CuH'](2, 2).subs(rtm.Q1, 0) / SM_AT_M['yt'])   # C_uH/Y_u at tree level
        return numeric(c_tree * SM_AT_M[TREE_B_TAU[name]])
    base, _, idx = name.partition('_')
    if base not in WCXF_FROM_MATCHETE or WCXF_FROM_MATCHETE[base][0] not in WC:
        return sp.Integer(0)                                 # not generated by this model
    key, sign = WCXF_FROM_MATCHETE[base]
    ix = tuple(int(c) - 1 for c in idx)                      # WCxf indices are 1-based
    if len(ix) == 4:
        val = sum(WC[key](*t) for t in orbit(base, ix))
    else:
        val = WC[key](*ix)
    val = sp.sympify(val)
    return numeric(sign * (sp.re(val) if val.has(sp.I) else val))

# =====================================================================================
# 3. WCxf -> SMEFiT (SMEFiT's own dictionary)
# =====================================================================================
def load_smefit_dictionary():
    spec = importlib.util.find_spec('smefit')
    if spec is None:
        raise ImportError('smefit not installed: pip install smefit')
    path = pathlib.Path(spec.origin).parent / 'rge' / 'wcxf.py'
    s = importlib.util.spec_from_file_location('smefit_wcxf', path)
    mod = importlib.util.module_from_spec(s)
    s.loader.exec_module(mod)                     # only needs numpy; avoids importing jax etc.
    return mod.inverse_wcxf_translate

def smefit_coefficients(inv):
    out = {}
    for op, entry in inv.items():
        coeffs = entry.get('coeff', [1.0] * len(entry['wc']))
        tot = sp.Integer(0)
        for wc, c in zip(entry['wc'], coeffs):
            v = wcxf_value(wc)
            if v == 0:
                continue
            if isinstance(c, str):        # only OtG ('-1/gs'); never generated here
                raise ValueError(f'{op}: symbolic coefficient {c} with nonzero {wc}')
            tot += sp.Float(c) * v
        tot = sp.expand(tot)
        if tot != 0:
            out[op] = tot
    return out

# =====================================================================================
# 4. Polynomials -> SMEFiT 'constrain' blocks
#    c_op = sum_terms prod_j a_j * g_j^{n_j}   (smefit.coefficients.Coefficient)
#    A coupling-independent term is written as {g: [a, 0]}.
# =====================================================================================
def constrain_block(expr, cut=1e-14):
    free = [n for n in UV_SYMBOLS if n not in FIX_UV]
    expr = sp.expand(expr.subs({UV_SYMBOLS[n]: v for n, v in FIX_UV.items()}))
    poly = sp.Poly(expr, *[UV_SYMBOLS[n] for n in free])
    terms = []
    for exps, c in poly.terms():
        c = float(c)
        if abs(c) < cut:
            continue
        nz = [(n, e) for n, e in zip(free, exps) if e]
        if not nz:                                       # constant term
            terms.append({free[0]: [c, 0]})
            continue
        t = {nz[0][0]: [c, int(nz[0][1])]}
        for n, e in nz[1:]:
            t[n] = [1.0, int(e)]
        terms.append(t)
    return terms

# =====================================================================================
# 5. Runcard
# =====================================================================================
ORDER_FALLBACK = ['NLO_QCD', 'LO_QCD_EW', 'LO']

def dataset_list():
    """Requested datasets, checked against the theory tables actually present in the database.
    (The database example runcard asks NLO_QCD for tttt sets that only have LO/LO_QCD_EW, and
    lists LEP_alphaEW which has no theory file.)"""
    if DATASETS == 'smefit3_global':
        card = pathlib.Path(DATABASE) / 'runcards' / 'A_LHC_NLO_LIN_IND.yaml'
        requested = yaml.safe_load(card.read_text())['datasets']
    else:
        requested = DATASETS
    out = []
    for d in requested:
        th = pathlib.Path(DATABASE) / 'theory' / f"{d['name']}.json"
        if not th.exists():
            print(f"  dropping {d['name']}: no theory table")
            continue
        orders = [k for k, v in json.loads(th.read_text()).items() if isinstance(v, dict)]
        if d['order'] not in orders:
            new = next(o for o in [d['order']] + ORDER_FALLBACK if o in orders)
            print(f"  {d['name']}: order {d['order']} not available, using {new}")
            d = {**d, 'order': new}
        out.append(d)
    return out

def build_runcard(smefit_polys):
    coeffs = {}
    for op in sorted(smefit_polys):
        block = constrain_block(smefit_polys[op])
        if block:
            coeffs[op] = {'constrain': block, 'min': -100.0, 'max': 100.0}
    used = set().union(*(sp.sympify(p).free_symbols for p in smefit_polys.values()))
    for n, (lo, hi) in UV_PRIORS.items():
        if n in FIX_UV:
            continue
        if UV_SYMBOLS[n] not in used:      # e.g. the quartics at tree level: not fitted (pure prior)
            print(f'  {n} does not enter any coefficient at this order: not fitted')
            continue
        coeffs[n] = {'min': float(lo), 'max': float(hi)}
    card = {
        'result_ID': RESULT_ID,
        'result_path': RESULT_PATH,
        'data_path': f'{DATABASE}/commondata',
        'theory_path': f'{DATABASE}/theory',
        'use_theory_covmat': True,
        'use_t0': True,
        'use_quad': USE_QUAD,
        'uv_couplings': True,
        **NS_SETTINGS,
        'datasets': dataset_list(),
        'coefficients': coeffs,
    }
    if CUT_ABOVE_M:
        card['cutoff_scale'] = 1000.0 * M_TEV
    if USE_RGE:
        card['rge'] = {'init_scale': 1000.0 * M_TEV, 'obs_scale': 'dynamic',
                       'smeft_accuracy': 'integrate', 'yukawa': 'top', 'adm_QCD': False}
        if RG_MATRIX:
            card['rge']['rg_matrix'] = RG_MATRIX
    return card

def main():
    inv = load_smefit_dictionary()
    polys = smefit_coefficients(inv)
    out = HERE / 'runcards'
    out.mkdir(exist_ok=True)
    card = build_runcard(polys)
    with open(out / f'{RESULT_ID}.yaml', 'w') as f:
        yaml.safe_dump(card, f, sort_keys=False, default_flow_style=None, width=120)
    with open(out / f'{RESULT_ID}_wcs.txt', 'w') as f:      # human-readable table of the fit input
        f.write(f'# SMEFiT coefficients [TeV^-2], M = {M_TEV} TeV, L = {LOG_L}\n')
        for op in sorted(polys):
            f.write(f'{op:9s} = {sp.N(polys[op], 6)}\n')
    print(f'wrote {out}/{RESULT_ID}.yaml with {len(polys)} constrained coefficients')
    return polys

if __name__ == '__main__':
    main()
