/* Independent rigorous proof of model inequalities (NOTES 11.3), own design.
   Model: for all z in R^d:  sum_c Q_c^2/(a_c+sqrt((a_c-P_c)(a_c+P_c))) <= rho
   for SOME split a_c = sum_x g_cx z_x^2 with sum_c g_cx = gamma_x and a_c >= |P_c|  (P_c = m_c.z^2, Q_c = m_c.z).
   This implies  sum_c sqrt(P_c^2+sigma Q_c^2) <= sum gamma z^2 + sigma rho/2  for all sigma>=0
   (one-column criterion with a=a_c, b=b_c, sum 2 b_c <= rho).
   Split family: single column: g=gamma. Pair models: pair column gets k on its two coords, k = 1+j/16, j=0..32;
   k is chosen per box (constant on the box), admissibility a_c -/+ P_c >= 0 verified on the whole box.
   Homogeneity degree 0 => normalise max|z_x| = 1; z -> -z symmetry => faces z_f = +1, others in [-1,1].
   For the pair column also the hand bound ratio <= 1/k is used (min of both). */
#include <stdio.h>
#include <stdlib.h>
#include "iv.h"
#define D 4
static int d, ncol, pairc, pi_, pj_; static double gam[D], m[2][D], rho;
static long nbox, nleaf; static double worst;
static int maxdepth;
/* returns 1 and upper bound of ratio for column c with intercept coefs g, else 0 (inadmissible / unbounded) */
static int colratio(const iv*z,const iv*u,const double*g,int c,double*out){
  double amlo=0, aplo=0; int nnm=1, nnp=1;
  for(int x=0;x<d;x++){
    double cm=g[x]-m[c][x], cp=g[x]+m[c][x]; /* exact: small dyadic numbers */
    if(cm<0) nnm=0; if(cp<0) nnp=0;
    amlo=addD(amlo, cm>=0? mulD(cm,u[x].lo): mulD(cm,u[x].hi));
    aplo=addD(aplo, cp>=0? mulD(cp,u[x].lo): mulD(cp,u[x].hi));
  }
  if(amlo<0){ if(nnm) amlo=0; else return 0; }
  if(aplo<0){ if(nnp) aplo=0; else return 0; }
  /* a = (am+ap)/2 >= (amlo+aplo)/2 */
  double alo=0.5*addD(amlo,aplo); if(alo<0) alo=0;
  double Dlo=addD(alo, sqrtD(mulD(amlo,aplo)));
  iv Q=mk(0,0); for(int x=0;x<d;x++){ if(m[c][x]!=0) Q=iadd(Q, imul(mk(m[c][x],m[c][x]),z[x])); }
  double q=mag(Q), q2=mulU(q,q);
  if(q2==0){ *out=0; return 1; }
  if(Dlo<=0) return 0;
  *out=divU(q2,Dlo); return 1;
}
static double boxbound(const iv*z){ /* rigorous upper bound of min over k of sum of ratios; INF if none */
  iv u[D]; for(int x=0;x<d;x++) u[x]=isqr(z[x]);
  double best=INFINITY;
  if(pairc<0){ double r; if(colratio(z,u,gam,0,&r)) best=r; return best; }
  int oc=1-pairc;
  for(int j=0;j<=32;j++){
    double k=1.0+j/16.0, gp[D], go[D];
    for(int x=0;x<d;x++){ gp[x]=(x==pi_||x==pj_)?k:0.0; go[x]=gam[x]-gp[x]; }
    double ro, rp;
    if(!colratio(z,u,go,oc,&ro)) continue;
    double invk=divU(1.0,k);
    if(!colratio(z,u,gp,pairc,&rp)) rp=invk; else if(rp>invk) rp=invk;
    double t=addU(ro,rp); if(t<best) best=t;
  }
  return best;
}
static void rec(iv*z,int fixed,int depth){
  nbox++; if(depth>maxdepth) maxdepth=depth;
  double b=boxbound(z);
  if(b<=rho){ nleaf++; if(b>worst) worst=b; return; }
  if(depth>200){ printf("STUCK box:"); for(int x=0;x<d;x++) printf(" [%.17g,%.17g]",z[x].lo,z[x].hi); printf(" bound %g\n",b); exit(1); }
  int w=-1; double wd=0; for(int x=0;x<d;x++) if(x!=fixed && z[x].hi-z[x].lo>wd){ wd=z[x].hi-z[x].lo; w=x; }
  double mid=0.5*(z[w].lo+z[w].hi); iv s=z[w];
  z[w]=mk(s.lo,mid); rec(z,fixed,depth+1);
  z[w]=mk(mid,s.hi); rec(z,fixed,depth+1);
  z[w]=s;
}
static void run(const char*name){
  nbox=nleaf=0; worst=0; maxdepth=0;
  for(int f=0;f<d;f++){ iv z[D]; for(int x=0;x<d;x++) z[x]=mk(-1,1); z[f]=mk(1,1); rec(z,f,0); }
  printf("%s: PROVED rho <= %.10g ; boxes examined %ld, leaves %ld, max depth %d, largest leaf bound %.10g\n",name,rho,nbox,nleaf,maxdepth,worst);
  fflush(stdout);
}
int main(void){
  /* model 1: gamma=(3,3), m=(-1,1) */
  d=2; ncol=1; pairc=-1; gam[0]=3;gam[1]=3; m[0][0]=-1;m[0][1]=1; rho=0.375; run("M1 single g=(3,3) m=(-1,1)");
  /* model 2: gamma=(3,1,1,1), m=(1,1,-1,-1) */
  d=4; ncol=1; pairc=-1; gam[0]=3;gam[1]=1;gam[2]=1;gam[3]=1; m[0][0]=1;m[0][1]=1;m[0][2]=-1;m[0][3]=-1; rho=2.0625; run("M2 single g=(3,1,1,1) m=(1,1,-1,-1)");
  /* model 3: gamma=(2,2,2), m=(2,-1,-1), pair (0,1,-1) */
  d=3; ncol=2; pairc=1; pi_=1;pj_=2; gam[0]=2;gam[1]=2;gam[2]=2; m[0][0]=2;m[0][1]=-1;m[0][2]=-1; m[1][0]=0;m[1][1]=1;m[1][2]=-1; rho=2.375; run("M3 pair g=(2,2,2) m=(2,-1,-1)+(0,1,-1)");
  /* model 4: gamma=(1,2,2,1), m=(1,-1,-1,1), pair (0,-1,1,0) */
  d=4; ncol=2; pairc=1; pi_=1;pj_=2; gam[0]=1;gam[1]=2;gam[2]=2;gam[3]=1; m[0][0]=1;m[0][1]=-1;m[0][2]=-1;m[0][3]=1; m[1][0]=0;m[1][1]=-1;m[1][2]=1;m[1][3]=0; rho=2.375; run("M4 pair g=(1,2,2,1) m=(1,-1,-1,1)+(0,-1,1,0)");
  return 0;
}
