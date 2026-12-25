/* Independent general model prover (own design; interval arithmetic from iv.h of the earlier independent verifier).
   MODEL(g; m_1..m_nc) on z in R^d, integer data, g_x >= sum_y |m_yx| (checked), every coordinate in the support of some column.
   t = z^2 (coordinatewise), P_y = m_y.t, Q_y = m_y.z, R = g.t, S = R - sum_y |P_y| = min_s (g - sum_y s_y m_y).t >= 0.
   STATEMENT MI(rho):  sum_y sqrt(P_y^2 + sigma Q_y^2) <= R + sigma*rho/2   for all z in R^d and all sigma >= 0.
   Pointwise sufficient conditions (each proves MI(rho) at the point z for every sigma>=0):
   (i)  shares: theta_y>=0, sum theta_y = 1, a_y = |P_y| + theta_y S:  rho >= sum_y Q_y^2/(a_y + sqrt(a_y^2-P_y^2))
        [one column: sqrt(P^2+sigma Q^2) <= a + sigma b for all sigma>=0 if a>=|P| and Q^2 <= 2b(a+sqrt(a^2-P^2))]
   (ii) nesting: O = proper nonempty subset of columns with P_y != 0, s_y = sign P_y; Z = complement;
        rho >= sum_{y in O} Q_y^2/|P_y| + rho', where MI(rho') holds for MODEL(g - sum_O s_y m_y restricted to supp(Z); Z).
   MI is invariant under z -> lambda z (sigma -> lambda^2 sigma) and z -> -z, so z ranges over the faces z_f = 1, other |z_x| <= 1.
   Branch and bound (bisection) with outward-rounded intervals; a box is a leaf when the bound is <= target.
   usage: modelprove d nc g_1..g_d  m_11..m_1d ... m_nc1..m_ncd      (prints proved rho for the top model)  */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "iv.h"
#define MAXD 4
#define MAXC 4
#define K 16           /* shares grid: theta = k/K */
typedef struct { int d,nc; int g[MAXD]; int m[MAXC][MAXD]; } model_t;
typedef struct { model_t M; double rho; } memo_t;
static memo_t memo[4096]; static int nmemo;
static int verbose=1;
static int cmpcol(const int*a,const int*b,int d){ for(int i=0;i<d;i++){ if(a[i]!=b[i]) return a[i]<b[i]?-1:1; } return 0; }
static void normalise(model_t*M){ /* column signs (first nonzero > 0), sort columns; then choose lexicographically smallest over coordinate perms */
  int d=M->d,nc=M->nc; int perm[MAXD]; for(int i=0;i<d;i++) perm[i]=i;
  model_t best; int have=0;
  /* iterate all permutations by Heap-free simple recursion replaced with counting */
  int idx[MAXD]; int total=1; for(int i=2;i<=d;i++) total*=i;
  for(int p=0;p<total;p++){
    int avail[MAXD],na=d,q=p; for(int i=0;i<d;i++) avail[i]=i;
    for(int i=0;i<d;i++){ int f=1; for(int j=2;j<d-i;j++) f*=j; int k=q/f; q%=f; idx[i]=avail[k]; for(int j=k;j<na-1;j++) avail[j]=avail[j+1]; na--; }
    model_t C; C.d=d; C.nc=nc; for(int i=0;i<d;i++) C.g[i]=M->g[idx[i]];
    for(int y=0;y<nc;y++){ int sg=0; for(int i=0;i<d;i++){ int v=M->m[y][idx[i]]; if(!sg&&v) sg=v>0?1:-1; C.m[y][i]=sg*v; } }
    for(int a=0;a<nc;a++) for(int b=a+1;b<nc;b++) if(cmpcol(C.m[b],C.m[a],d)<0){ int tmp[MAXD]; memcpy(tmp,C.m[a],sizeof tmp); memcpy(C.m[a],C.m[b],sizeof tmp); memcpy(C.m[b],tmp,sizeof tmp); }
    int c=0; if(have){ c=cmpcol(C.g,best.g,d); for(int y=0;y<nc&&!c;y++) c=cmpcol(C.m[y],best.m[y],d); }
    if(!have||c<0){ best=C; have=1; }
  }
  *M=best;
}
static int same(const model_t*a,const model_t*b){ if(a->d!=b->d||a->nc!=b->nc) return 0; if(cmpcol(a->g,b->g,a->d)) return 0; for(int y=0;y<a->nc;y++) if(cmpcol(a->m[y],b->m[y],a->d)) return 0; return 1; }
static void pr(const model_t*M){ printf("g=("); for(int i=0;i<M->d;i++) printf("%s%d",i?",":"",M->g[i]); printf(") cols="); for(int y=0;y<M->nc;y++){ printf("("); for(int i=0;i<M->d;i++) printf("%s%d",i?",":"",M->m[y][i]); printf(")"); } }
typedef struct { model_t M; double sub[1<<MAXC][1<<MAXC]; char have[1<<MAXC][1<<MAXC]; int level; long nbox,nleaf,nshare,nnest; double worst; double T; int stuck; int maxdepth; } ctx_t;
static double prove(model_t M,int level);
static double subrho(ctx_t*c,int Omask,int sbits){
  if(c->have[Omask][sbits]) return c->sub[Omask][sbits];
  model_t*M=&c->M; model_t S; int d=M->d,nc=M->nc; int gp[MAXD];
  for(int x=0;x<d;x++){ gp[x]=M->g[x]; for(int y=0;y<nc;y++) if(Omask>>y&1) gp[x]-= ((sbits>>y&1)?-1:1)*M->m[y][x]; }
  int map[MAXD],dd=0; for(int x=0;x<d;x++){ int in=0; for(int y=0;y<nc;y++) if(!(Omask>>y&1)&&M->m[y][x]) in=1; if(in) map[dd++]=x; else if(gp[x]<0){ fprintf(stderr,"internal: negative g'\n"); exit(2);} }
  S.d=dd; S.nc=0; for(int i=0;i<dd;i++) S.g[i]=gp[map[i]];
  for(int y=0;y<nc;y++) if(!(Omask>>y&1)){ for(int i=0;i<dd;i++) S.m[S.nc][i]=M->m[y][map[i]]; S.nc++; }
  double r=prove(S,c->level+1);
  c->have[Omask][sbits]=1; c->sub[Omask][sbits]=r; return r;
}
/* rigorous upper bound, valid at every z of the box, of the best certificate value; nest only tried if shares > T */
static double bound(ctx_t*c,const iv*z,double T,int allow_nest,int*kind){
  model_t*M=&c->M; int d=M->d,nc=M->nc;
  iv t[MAXD]; for(int x=0;x<d;x++) t[x]=isqr(z[x]);
  double Pmn[MAXC],q2[MAXC]; int sg[MAXC];
  for(int y=0;y<nc;y++){ iv P=mk(0,0),Q=mk(0,0);
    for(int x=0;x<d;x++){ int v=M->m[y][x]; if(v){ P=iadd(P,imul(mk(v,v),t[x])); Q=iadd(Q,imul(mk(v,v),z[x])); } }
    Pmn[y]=mig(P); sg[y]=P.lo>0?1:(P.hi<0?-1:0); double q=mag(Q); q2[y]=mulU(q,q); }
  double Slo=INFINITY;
  for(int s=0;s<(1<<nc);s++){ int ok=1; for(int y=0;y<nc;y++){ int sy=(s>>y&1)?-1:1; if(sg[y]&&sg[y]!=sy) ok=0; } if(!ok) continue;
    double v=0; for(int x=0;x<d;x++){ int cx=M->g[x]; for(int y=0;y<nc;y++) cx-=((s>>y&1)?-1:1)*M->m[y][x];
      /* cx >= 0 because g_x >= sum|m| (validated) */ v=addD(v,mulD((double)cx,t[x].lo)); }
    if(v<Slo) Slo=v; }
  if(Slo<0) Slo=0;
  /* shares: DP over columns */
  double dp[K+1],nd[K+1]; for(int r=0;r<=K;r++) dp[r]=(r==0)?0:INFINITY;
  for(int y=0;y<nc;y++){ double term[K+1];
    for(int k=0;k<=K;k++){ if(q2[y]==0){ term[k]=0; continue; }
      double th=(double)k/K; double tS=mulD(th,Slo); if(tS<0)tS=0;
      double D=addD(addD(Pmn[y],tS),sqrtD(mulD(tS,addD(2.0*Pmn[y],tS))));
      term[k]=(D>0)?divU(q2[y],D):INFINITY; }
    for(int r=0;r<=K;r++){ double b=INFINITY; for(int k=0;k<=r;k++){ if(dp[r-k]==INFINITY||term[k]==INFINITY) continue; double v=addU(dp[r-k],term[k]); if(v<b) b=v; } nd[r]=b; }
    memcpy(dp,nd,sizeof dp); }
  double best=INFINITY; for(int r=0;r<=K;r++) if(dp[r]<best) best=dp[r];
  *kind=1;
  if(best<=T||!allow_nest) return best;
  for(int O=1;O<(1<<nc)-1;O++){ int ok=1,sb=0; double outer=0;
    for(int y=0;y<nc&&ok;y++) if(O>>y&1){ if(!sg[y]||!(Pmn[y]>0)) ok=0; else { outer=addU(outer,divU(q2[y],Pmn[y])); if(sg[y]<0) sb|=1<<y; } }
    if(!ok||outer>=T||outer>=best) continue;
    double rs=subrho(c,O,sb); double v=addU(outer,rs);
    if(v<best){ best=v; *kind=2; } }
  return best;
}
static void rec(ctx_t*c,iv*z,int fixed,int depth){
  if(c->stuck) return;
  c->nbox++; if(depth>c->maxdepth) c->maxdepth=depth;
  int kind; double b=bound(c,z,c->T,1,&kind);
  if(b<=c->T){ c->nleaf++; if(kind==1)c->nshare++; else c->nnest++; if(b>c->worst)c->worst=b; return; }
  int d=c->M.d,w=-1; double wd=0; for(int x=0;x<d;x++) if(x!=fixed&&z[x].hi-z[x].lo>wd){ wd=z[x].hi-z[x].lo; w=x; }
  if(w<0||wd<1.0/(1<<22)){ c->stuck=1; if(verbose>1){ printf("   stuck at"); for(int x=0;x<d;x++) printf(" [%.9g,%.9g]",z[x].lo,z[x].hi); printf(" bound %.6f target %.6f\n",b,c->T);} return; }
  double mid=0.5*(z[w].lo+z[w].hi); iv s=z[w];
  z[w]=mk(s.lo,mid); rec(c,z,fixed,depth+1);
  z[w]=mk(mid,s.hi); rec(c,z,fixed,depth+1);
  z[w]=s;
}
static unsigned long long rng=88172645463325252ULL;
static double urand(void){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return (rng>>11)*(1.0/9007199254740992.0); }
static double estimate(ctx_t*c){ /* floating-point guess of sup_z min_theta (shares only), multi-scale sampling; NOT part of the proof */
  int d=c->M.d; double est=0; int kind;
  for(int it=0;it<60000;it++){ iv z[MAXD]; double mx=0,v[MAXD];
    int mode=it%3;
    for(int x=0;x<d;x++){ double mag_= mode==0?urand(): pow(10.0,-urand()*(mode==1?3:7)); v[x]=(urand()<0.5?-1:1)*mag_; if(fabs(v[x])>mx)mx=fabs(v[x]); }
    for(int x=0;x<d;x++){ v[x]/=mx; z[x]=mk(v[x],v[x]); }
    double b=bound(c,z,INFINITY,0,&kind); if(b<1e6&&b>est) est=b; }
  return est;
}
static double prove(model_t M,int level){
  normalise(&M);
  for(int i=0;i<nmemo;i++) if(same(&memo[i].M,&M)) return memo[i].rho;
  int d=M.d,nc=M.nc;
  for(int x=0;x<d;x++){ int s=0; for(int y=0;y<nc;y++) s+=abs(M.m[y][x]); if(M.g[x]<s||s==0){ fprintf(stderr,"invalid model (g_x < sum|m| or unsupported coordinate)\n"); exit(2);} }
  ctx_t*c=calloc(1,sizeof(ctx_t)); c->M=M; c->level=level;
  double est=estimate(c); double T=est+(level==0?0.04:0.03); double result=INFINITY; int tries=0;
  /* targets are multiples of 1/1024 (exact doubles) */
  T=ceil(T*1024)/1024;
  for(tries=0;tries<12;tries++){
    c->T=T; c->nbox=c->nleaf=c->nshare=c->nnest=0; c->worst=0; c->stuck=0; c->maxdepth=0;
    for(int f=0;f<d&&!c->stuck;f++){ iv z[MAXD]; for(int x=0;x<d;x++) z[x]=mk(-1,1); z[f]=mk(1,1); rec(c,z,f,0); }
    if(!c->stuck){ result=T; break; }
    T+=0.03125;
  }
  if(verbose){ printf("%*sMODEL level %d ",2*level,"",level); pr(&M);
    if(result<INFINITY) printf(" : PROVED rho <= %.17g (float estimate %.5f, retries %d) boxes %ld leaves %ld (shares %ld, nest %ld) maxdepth %d worst leaf %.6f\n",result,est,tries,c->nbox,c->nleaf,c->nshare,c->nnest,c->maxdepth,c->worst);
    else printf(" : FAILED (estimate %.5f)\n",est); fflush(stdout); }
  memo[nmemo].M=M; memo[nmemo].rho=result; nmemo++;
  free(c); return result;
}
int main(int argc,char**argv){
  model_t M; int k=1; M.d=atoi(argv[k++]); M.nc=atoi(argv[k++]);
  if(M.d>MAXD||M.nc>MAXC||argc!=3+M.d+M.d*M.nc){ fprintf(stderr,"bad args\n"); return 2; }
  for(int x=0;x<M.d;x++) M.g[x]=atoi(argv[k++]);
  for(int y=0;y<M.nc;y++) for(int x=0;x<M.d;x++) M.m[y][x]=atoi(argv[k++]);
  double r=prove(M,0);
  printf("RESULT %.17g\n",r);
  return r<INFINITY?0:1;
}
