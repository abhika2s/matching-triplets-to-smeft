"""
Build a SMEFiT UV-coupling runcard for the Georgi-Machacek model (custodial Sigma ~ (1,3,0) + Delta ~ (1,3,1),
common mass M), using the ONE-LOOP matching (gm_matching.py = the paper tables), or its TREE-LEVEL part
only (Q1 -> 0).

Pipeline
  1. Matching expressions (Matchete conventions, Warsaw basis) with M, mubar = M (L = 0),
     Q1 = 1/16pi^2 and the SM couplings at mubar = M inserted -> each Wilson coefficient becomes
     a polynomial in the UV couplings (muGM [TeV], muGMp [TeV], lamGM, lamGMp, rhoGM, rhoGMp).
  2. Matchete -> WCxf Warsaw conventions (sign of D_mu, flavour-symmetry factors).
  3. WCxf -> SMEFiT basis, using SMEFiT's own dictionary (smefit/rge/wcxf.py: inverse_wcxf_translate)
     and its flavour assumptions (U(2)_q x U(2)_u x U(3)_d light quarks, top singled out).
  4. Write each SMEFiT coefficient as a 'constrain' = sum of monomials in the UV couplings.
  5. Write the runcard (datasets, energy cutoff, RGE from M down to the data scales, nested sampling).

Datasets: the SMEFiT 3.0 global list (smefit_database/runcards/A_LHC_NLO_LIN_IND.yaml), split by name:
  LEP = names starting with 'LEP' (LEP1 Z-pole EWPOs incl. alpha_EW(mZ), Bhabha, BR(W), ee->WW).
  LHC = names starting with 'ATLAS' or 'CMS' (incl. the ATLAS + CMS combinations). ALL = LEP + LHC.
  LEP_alphaEW has no theory table and is dropped (alpha_EW(mZ) is already the last LEP1_EWPOs point).

Energy cutoff: cutoff_scale = CUT * M. SMEFiT drops the data points whose scale (the 'scales' entry of
each theory table) is above it. However, LEP points (<= 209 GeV) are never removed due to low scales.

Usage
  python make_runcard_gm.py M ORDER [--data ALL|LEP|LHC] [--cut 1.0] [--rg-matrix FILE]
    M      heavy mass in TeV (a key of SM_INPUTS: 0.5, 1, 3, 5) ORDER  1L (tree + one loop) or tree
  -> runcards/<RESULT_ID>.yaml and runcards/<RESULT_ID>_wcs.txt,
     RESULT_ID = GeorgiMachacek_M<M>TeV_<ORDER>_<DATA>_cut<CUT>, e.g. GeorgiMachacek_M1TeV_1L_LEP_cut1p00
  smefit NS runcards/<RESULT_ID>.yaml        # results in ./<RESULT_ID>/
"""
import argparse
import importlib.util
import json
import math
import os
import pathlib

import sympy as sp
import yaml

import gm_matching as gmm

# =====================================================================================
# 0. USER SETTINGS
# =====================================================================================
HERE = pathlib.Path(__file__).resolve().parent

ap = argparse.ArgumentParser(description='SMEFiT runcard for the Georgi-Machacek model')
ap.add_argument('M', type=float, nargs='?', default=1.0, help='heavy mass in TeV')
ap.add_argument('order', nargs='?', default='1L', choices=['1L', 'tree'])
ap.add_argument('--data', default='ALL', choices=['ALL', 'LEP', 'LHC'])
ap.add_argument('--cut', type=float, default=1.0, help='cutoff_scale = cut * M')
ap.add_argument('--rg-matrix', default=None,
                help='existing RG matrix (.pkl) to reuse; default: rge_cache/rge_<RESULT_ID>.pkl if present')
ARGS = ap.parse_args()

M_TEV = ARGS.M                    # heavy mass in TeV (Lambda = 1 TeV in SMEFiT)
ORDER = ARGS.order                # '1L' = tree + one loop,  'tree' = tree only
DATA = ARGS.data
CUT = ARGS.cut
LOG_L = 0.0                       # L = log(mubar^2/M^2); mubar = M -> L = 0

# MSbar SM couplings at Q = M (SMDR v1.3, calc_RGrun Q; standard V > lam (H^dag H)^2;
# mu2 = -m2 in TeV^2). Add a new mass here after running SMDR.
SM_INPUTS = {
    0.5: dict(gL=0.642071, gY=0.360780, gs=1.093774, lam=0.107525, mu2=0.0088884,
              yt=0.879056, yb=0.014396, ytau=0.01007315),
    1.0: dict(gL=0.638541, gY=0.362221, gs=1.054698, lam=0.097165, mu2=0.0090399,
              yt=0.849833, yb=0.013779, ytau=0.01011436),
    3.0: dict(gL=0.633049, gY=0.364539, gs=1.000641, lam=0.083036, mu2=0.009252571276,
              yt=0.809176, yb=0.012932, ytau=0.01016681),
    5.0: dict(gL=0.630538, gY=0.365631, gs=0.978224, lam=0.077255, mu2=0.0093412,
              yt=0.792217, yb=0.012583, ytau=0.01018654),
}
if M_TEV not in SM_INPUTS:
    raise SystemExit(f'no SM inputs for M = {M_TEV} TeV: run SMDR at Q = M and add them to SM_INPUTS')
SM_AT_M = SM_INPUTS[M_TEV]

# The matching has Y_d = Y_e = 0. If True, the TREE-LEVEL C_dH, C_eH (same universal form as
# C_uH, i.e. C_psiH/Y_psi = C_uH/Y_u at tree level) are added for b and tau.
ADD_TREE_B_TAU = False

# ---------------------------------------------------------------- MODEL-SPECIFIC BLOCK
MODEL = 'GeorgiMachacek'
# Fitted UV couplings: name -> (min, max). mu_GM enters as mu_GM^2 or together with mu'_GM, so only the
# relative sign of mu_GM and mu'_GM is physical: mu_GM >= 0 loses nothing.
# Custodial symmetry removes the tree-level C_HD (no T-parameter bound), so the mu priors are 3x wider
# than for the single triplets.
UV_PRIORS = {
    'muGM': (0.0, 3 * M_TEV),               # mu_GM in TeV: [0, 3] * M
    'muGMp': (-3 * M_TEV, 3 * M_TEV),       # mu'_GM in TeV: [-3, 3] * M
    'lamGM': (-8 * math.pi, 8 * math.pi),   # lambda_GM
    'lamGMp': (-8 * math.pi, 8 * math.pi),  # lambda'_GM
    'rhoGM': (0.0, 4 * math.pi),            # rho_GM
    'rhoGMp': (-4 * math.pi, 4 * math.pi),  # rho'_GM
}
FIX_UV = {}                       # e.g. {'rhoGMp': 0.0} to remove a coupling from the fit
UV_SYMBOLS = {'muGM': gmm.muGM, 'muGMp': gmm.muGMp, 'lamGM': gmm.lamGM, 'lamGMp': gmm.lamGMp,
              'rhoGM': gmm.rhoGM, 'rhoGMp': gmm.rhoGMp}
# --------------------------------------------------------------------------------------

TAG = f'M{M_TEV:g}TeV'.replace('.', 'p')            # M1TeV, M3TeV
CUTTAG = f'cut{CUT:.2f}'.replace('.', 'p')          # cut1p00, cut0p75, cut0p50
RESULT_ID = f'{MODEL}_{TAG}_{ORDER}_{DATA}_{CUTTAG}'
RESULT_PATH = str(HERE)                             # results go to ./<RESULT_ID>/
DATABASE = os.environ.get('SMEFIT_DATABASE', '/home/abhik/SMEFiT/smefit_database')
USE_RGE = True                    # run C(M) down to the data scales with SMEFiT's RGE (wilson)
# RG matrix: reused only if given, or if a file for exactly this run exists. A matrix built for
# another mass, dataset group or cutoff may not match this run's data points.
RG_MATRIX = ARGS.rg_matrix or HERE / 'rge_cache' / f'rge_{RESULT_ID}.pkl'
RG_MATRIX = str(RG_MATRIX) if pathlib.Path(RG_MATRIX).exists() else None
if ARGS.rg_matrix and RG_MATRIX is None:
    raise SystemExit(f'--rg-matrix {ARGS.rg_matrix} not found')
CUTOFF_GEV = 1000.0 * M_TEV * CUT
USE_QUAD = False                  # dimension-6 linear (consistent with one-loop dim-6 matching)
NS_SETTINGS = dict(nlive=5000, lepsilon=0.05, target_evidence_unc=0.5, target_post_unc=0.5,
                   frac_remain=0.01, store_raw=False, n_samples=20000)

GLOBAL_CARD = 'A_LHC_NLO_LIN_IND.yaml'               # SMEFiT 3.0 global dataset list
DATA_GROUPS = {'LEP': ('LEP',), 'LHC': ('ATLAS', 'CMS')}   # name prefixes

# =====================================================================================
# 1. Matching expressions -> polynomials in the UV couplings
# =====================================================================================
NUMERIC = {
    gmm.M: sp.Float(M_TEV), gmm.L: sp.Float(LOG_L), gmm.Q1: (1 / (16 * sp.pi**2)) if ORDER == '1L' else 0,
    gmm.gL: SM_AT_M['gL'], gmm.gY: SM_AT_M['gY'], gmm.gs: SM_AT_M['gs'],
    gmm.lam: SM_AT_M['lam'], gmm.mu2: SM_AT_M['mu2'],
}
Yu = sp.diag(0, 0, SM_AT_M['yt'])            # up-quark Yukawa: top only (SMEFiT 'top' scheme)
WC = gmm.wilson_coefficients(Yu)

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
        c_tree = sp.expand(WC['CuH'](2, 2).subs(gmm.Q1, 0) / SM_AT_M['yt'])   # C_uH/Y_u at tree level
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
# 5. Datasets and runcard
# =====================================================================================
ORDER_FALLBACK = ['NLO_QCD', 'LO_QCD_EW', 'LO']

def in_group(name, group):
    if group == 'ALL':
        return any(name.startswith(p) for ps in DATA_GROUPS.values() for p in ps)
    return name.startswith(DATA_GROUPS[group])

def dataset_list(group):
    """Datasets of the global list in `group`, checked against the theory tables in the database.
    (The database runcard asks NLO_QCD for tttt sets that only have LO/LO_QCD_EW, and lists
    LEP_alphaEW which has no theory file.) Also counts the data points kept by the cutoff."""
    card = pathlib.Path(DATABASE) / 'runcards' / GLOBAL_CARD
    requested = yaml.safe_load(card.read_text())['datasets']
    unknown = [d['name'] for d in requested if not in_group(d['name'], 'ALL')]
    if unknown:
        raise SystemExit(f'datasets in no group (extend DATA_GROUPS): {unknown}')
    out, n_all, n_kept = [], 0, 0
    for d in requested:
        if not in_group(d['name'], group):
            continue
        th = pathlib.Path(DATABASE) / 'theory' / f"{d['name']}.json"
        if not th.exists():
            print(f"  dropping {d['name']}: no theory table")
            continue
        table = json.loads(th.read_text())
        orders = [k for k, v in table.items() if isinstance(v, dict)]
        if d['order'] not in orders:
            new = next(o for o in [d['order']] + ORDER_FALLBACK if o in orders)
            print(f"  {d['name']}: order {d['order']} not available, using {new}")
            d = {**d, 'order': new}
        scales = table.get('scales', [])
        n_all += len(scales)
        n_kept += sum(s <= CUTOFF_GEV for s in scales)
        out.append(d)
    print(f'  {group}: {len(out)} datasets, {n_kept} of {n_all} data points with scale <= '
          f'{CUTOFF_GEV:g} GeV')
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
        if UV_SYMBOLS[n] not in used:      # e.g. rho_GM, rho'_GM at tree level: not fitted (pure prior)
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
        'datasets': dataset_list(DATA),
        'coefficients': coeffs,
        'cutoff_scale': CUTOFF_GEV,
    }
    if USE_RGE:
        card['rge'] = {'init_scale': 1000.0 * M_TEV, 'obs_scale': 'dynamic',
                       'smeft_accuracy': 'integrate', 'yukawa': 'top', 'adm_QCD': False}
        if RG_MATRIX:
            card['rge']['rg_matrix'] = RG_MATRIX
            print(f'  reusing RG matrix {RG_MATRIX}')
    return card

def main():
    print(f'{RESULT_ID}:  M = {M_TEV} TeV, {ORDER}, data = {DATA}, cutoff = {CUTOFF_GEV:g} GeV')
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
