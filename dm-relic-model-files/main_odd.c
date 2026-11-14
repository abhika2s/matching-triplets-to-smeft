/* =====================================================================
   main.c  --  grid scan for real-singlet DMEFT with Z2-odd triplets (Case 2)
   (model SM_RealSingletDMEFT; matching in triplet_odd.h)

   Usage:   ./main scan.in
   Output:  one line per grid point in the file given by 'output':
     inputs | F2 F3 FW FB Fu [TeV^-2] | mphi2 [GeV^2] | Oh2 xi=Oh2/0.12 |
     sigSI_p sigSI_n [cm^2] | sv_tot sv_bb sv_WW sv_ZZ sv_hh sv_tt sv_aa sv_aZ [cm^3/s] |
     lamphiLag (Lagrangian lambda_phi) | lam_hhpp (physical hh-phi-phi coupling)
   (sigma_SI is NOT rescaled by xi; sigma v is for v -> 0, today)
   ===================================================================== */
#include"../include/micromegas.h"
#include"../include/micromegas_aux.h"
#include"lib/pmodel.h"
#include"triplet_odd.h"

/* channel-resolved sigma v from the array filled by calcSpectrum (vSigmaCh).
   If compilation fails with "vSigmaCh undeclared", set this to 0: the channel
   columns are then 0 and only sv_tot is written.                              */
#define USE_VSIGMACH 1

/* ---------------------------------------------------------------- scan set-up */
#define NPAR 11
static const char *PNAME[NPAR] = {"MDM","lamphi","M","kap","eta","lamT","lamTp","rhoT","rhoTp","kapp","rhophi"};
typedef struct { double min, max; int n, logscale; } Axis;   /* n = 1 -> fixed at min */

static Axis ax[NPAR];
static int  model = 1, hnorm = 1, vvstar = 1, physportal = 1;   /* Case 2: physical portal by default */
static char outname[200] = "scan.dat";

static double axisValue(Axis a, int i)
{ if(a.n <= 1) return a.min;
  double t = (double)i/(a.n-1);
  return a.logscale ? a.min*pow(a.max/a.min, t) : a.min + t*(a.max-a.min); }

/* config file:  name value              -> fixed
                 name min max n lin|log  -> scanned
                 model / hnorm / vvstar / output  -> options
                 any other name value    -> passed to the model (assignValW), e.g. MH 125 */
static void readConfig(const char *fname)
{ FILE *f = fopen(fname,"r"); char line[300], name[100], s5[20];
  double a, b; int n, k;
  if(!f) { printf("Cannot open %s\n", fname); exit(1); }
  for(k=0;k<NPAR;k++) { ax[k].min = ax[k].max = 0; ax[k].n = 1; ax[k].logscale = 0; }
  ax[2].min = 1.0; ax[5].min = ax[6].min = 1.0;                      /* M = 1 TeV, lamT = lamTp = 1 */
  ax[7].min = ax[8].min = 0.5;                                       /* rhoT = rhoTp = 0.5 */
  while(fgets(line,300,f))
  { char *c = strchr(line,'#'); if(c) *c = 0;
    int nr = sscanf(line,"%99s %lf %lf %d %19s", name, &a, &b, &n, s5);
    if(sscanf(line," output %199s", outname) == 1) continue;   /* output file name */
    if(nr < 2) continue;                                        /* blank / comment line */
    if(!strcmp(name,"model"))  { model  = (int)a; continue; }
    if(!strcmp(name,"hnorm"))  { hnorm  = (int)a; continue; }
    if(!strcmp(name,"vvstar")) { vvstar = (int)a; continue; }
    if(!strcmp(name,"portal")) { physportal = (int)a; continue; }   /* 1: 'lamphi' = physical lambda_hphiphi */
    for(k=0;k<NPAR;k++) if(!strcmp(name,PNAME[k])) break;
    if(k == NPAR) { assignValW(name, a); continue; }                 /* model parameter */
    ax[k].min = a;
    if(nr >= 4) { ax[k].max = b; ax[k].n = n; ax[k].logscale = (nr==5 && !strcmp(s5,"log")); }
  }
  fclose(f);
}

/* ---------------------------------------------------------------- one point */
static int runPoint(double *v, FILE *out)
{ char cdmName[10]; int err;
  double MDM=v[0], lphi=v[1];
  OddUV p = {0};
  p.M=v[2]; p.kap=v[3]; p.eta=v[4]; p.lT=v[5]; p.lTp=v[6]; p.rT=v[7]; p.rTp=v[8]; p.kapp=v[9]; p.rphi=v[10];

  /* SM couplings from free parameters (same formulas as func1.mdl) */
  double aEW = 1./findValW("aEWM1"), Gf = findValW("Gf"), MZ = findValW("MZ");
  double MH = findValW("MH"), ymt = findValW("ymt"), Lam = findValW("LamEFT");
  double MW = sqrt(MZ*MZ/2. + sqrt(pow(MZ,4)/4. - aEW*M_PI/sqrt(2.)/Gf*MZ*MZ));
  double sw = sqrt(1. - MW*MW/(MZ*MZ)), cw = sqrt(1. - sw*sw), EE = sqrt(4.*M_PI*aEW);
  double gL = EE/sw, gY = EE/cw, vev = 2.*MW*sw/EE, lam = MH*MH/(2.*vev*vev), yt = sqrt(2.)*ymt/vev;
  double vT = vev/1000., sc = pow(Lam/1000.,2);

  OddCoeffs c;
  double lin = lphi;                      /* the scanned value */
  if(physportal)                          /* solve lambda_phi - 2 F2(lambda_phi) v^2 = lin (F2 depends weakly on lambda_phi) */
  { lphi = lin;
    for(int it=0; it<20; it++)
    { oddTripletCoeffs(model, p, lphi, MDM/1000., lam, gL, gY, yt, &c);
      lphi = lin + 2*c.F2*vT*vT; }
  }
  oddTripletCoeffs(model, p, lphi, MDM/1000., lam, gL, gY, yt, &c);
  double lphiEff = lphi, knorm = hnorm ? oddHiggsNorm(&c, vT) : 1.0;
  if(hnorm) lphiEff = knorm*knorm*(lphi - 2*c.F2*vT*vT) + 2*c.F2*vT*vT;
  double lhh = knorm*knorm*(lphi - 2*c.F2*vT*vT) - 4*c.F2*vT*vT;     /* physical hh-phi-phi coupling */
  double mphi2 = MDM*MDM - 0.5*lphi*vev*vev + 0.5*c.F2*1E-6*pow(vev,4);

  assignValW("MDM", MDM);    assignValW("lamphi", lphiEff);
  assignValW("f2", c.F2*sc); assignValW("f3", c.F3*sc);
  assignValW("fW", c.FW*sc); assignValW("fB", c.FB*sc); assignValW("fu", c.Fu*sc);

  for(int k=0;k<NPAR;k++) fprintf(out,"%12.5E ", v[k]);
  fprintf(out,"%12.5E %12.5E %12.5E %12.5E %12.5E %12.5E ", c.F2,c.F3,c.FW,c.FB,c.Fu, mphi2);

  err = sortOddParticles(cdmName);
  if(err || mphi2 <= 0) { fprintf(out," NaN %12.5E %12.5E\n", lphi, lhh); return 1; }

  /* relic density */
  double Xf, Oh2 = darkOmega(&Xf, 1, 1.E-4, &err);

  /* SI direct detection (pb -> cm^2) */
  double pA0[2],pA5[2],nA0[2],nA5[2], Nm = 0.939;
  nucleonAmplitudes(CDM[1], pA0,pA5,nA0,nA5);
  double SC = 4/M_PI*3.8937966E8*pow(Nm*Mcdm/(Nm+Mcdm),2.)*1E-36;
  double sSIp = SC*pA0[0]*pA0[0], sSIn = SC*nA0[0]*nA0[0];

  /* indirect detection: sigma v (cm^3/s) and channels */
  double SpA[NZ], SpE[NZ], SpP[NZ];
  double sv = calcSpectrum(1, SpA, SpE, SpP, NULL, NULL, NULL, &err);
  const char *fs[7][2] = {{"b","b~"},{"W+","W-"},{"Z","Z"},{"H","H"},{"t","t~"},{"a","a"},{"a","Z"}};
  double svc[7] = {0};
#if USE_VSIGMACH
  for(int i=0; vSigmaCh && vSigmaCh[i].weight>0; i++)
    for(int j=0;j<7;j++)
    { char *x = vSigmaCh[i].prtcl[2], *y = vSigmaCh[i].prtcl[3];
      if((!strcmp(x,fs[j][0]) && !strcmp(y,fs[j][1])) || (!strcmp(x,fs[j][1]) && !strcmp(y,fs[j][0])))
        svc[j] += sv*vSigmaCh[i].weight; }
#endif

  fprintf(out,"%12.5E %12.5E %12.5E %12.5E %12.5E", Oh2, Oh2/0.12, sSIp, sSIn, sv);
  for(int j=0;j<7;j++) fprintf(out," %12.5E", svc[j]);
  fprintf(out," %12.5E %12.5E\n", lphi, lhh); fflush(out);   /* Lagrangian lambda_phi, physical lambda_hhphiphi */
  return 0;
}

/* ---------------------------------------------------------------- main */
int main(int argc, char **argv)
{ if(argc < 2) { printf("Usage: ./main scan.in\n"); exit(1); }
  ForceUG = 0;
  readConfig(argv[1]);
  VZdecay = VWdecay = vvstar;              /* 1: include off-shell W*, Z* (needed below m_W) */

  FILE *out = fopen(outname,"w");
  fprintf(out,"# model=%d hnorm=%d vvstar=%d portal=%d (1: column lamphi is the physical lambda_hphiphi)\n# ", model, hnorm, vvstar, physportal);
  for(int k=0;k<NPAR;k++) fprintf(out,"%s ", PNAME[k]);
  fprintf(out,"F2 F3 FW FB Fu mphi2 Oh2 xi sigSIp_cm2 sigSIn_cm2 sv_tot sv_bb sv_WW sv_ZZ sv_hh sv_tt sv_aa sv_aZ lamphiLag lam_hhpp\n");

  int idx[NPAR] = {0}, total = 1;
  for(int k=0;k<NPAR;k++) total *= (ax[k].n > 1 ? ax[k].n : 1);
  printf("model %d, %d grid points -> %s\n", model, total, outname);

  for(int it=0; it<total; it++)
  { double v[NPAR]; int r = it;
    for(int k=0;k<NPAR;k++) { int n = ax[k].n > 1 ? ax[k].n : 1; idx[k] = r % n; r /= n; v[k] = axisValue(ax[k], idx[k]); }
    runPoint(v, out);
    if((it+1) % 50 == 0) printf("  %d / %d\n", it+1, total);
  }
  fclose(out);
  return 0;
}
