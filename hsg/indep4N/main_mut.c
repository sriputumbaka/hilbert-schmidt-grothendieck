/* Independent rigorous proof of the main region for a 4xN integer matrix M:
     G(a,tau) = sum_y sqrt(tau P_y^2 + (1-tau) Q_y^2) <= beta   for all angles a and all tau in [TLO, THI]   (P = M^T cos a, Q = M^T sin a).
   usage: mainN classfile chart(0..7) TLO THI      (only N, beta, M are read from the class file; beta is re-computed)
   Chart as in thinN: unit vector p_x(z) = e_x(1-2z^2, 2z sqrt(1-z^2)), z in [-0.7072,0.7072]; 16 charts cover the circle^4, G(a+pi)=G(a) => e_1=+1.
   Bound for a box z in prod [l_x,h_x], tau in [t1,t2]  (device described in NOTES 10.2, own implementation):
   (1) for fixed tau, G = sum_y || D sum_x M_xy p_x ||, D = diag(sqrt tau, sqrt(1-tau)), is convex in (p_1..p_4) in (R^2)^4;
       the arc {p_x(z)} lies in the triangle with vertices p_x(l), p_x(h), (p_x(l)+p_x(h))/(1+p_x(l).p_x(h))  (meeting point of the two tangents;
       arc length < pi), so  max over the box <= max over the 81 vertex combinations v of g_v(tau) := sum_y sqrt(tau P~^2 + (1-tau) Q~^2).
   (2) for a fixed combination each term is concave in tau. Columns with f_y(tm) > 0: sum f_y(tau) <= sum f_y(tm) + |sum f_y'(tm)| * h, h >= max|tau-tm|;
       other columns: f_y(tau) <= sqrt(max(t1 P^2+(1-t1)Q^2, t2 P^2+(1-t2)Q^2)).  Also the second bound for all columns; the smaller total is used.
   All quantities are outward-rounded intervals (vertex points are intervals containing the exact vertices). */
#include <stdio.h>
#include <stdlib.h>
#include "iv.h"
#define MAXN 8
static int N,BETA,M[4][MAXN]; static int eps[4]; static double OFF;
static long nbox,nleaf,nsplA,nsplT,nstuck; static int maxdepth; static double minwz=2,minwt=2;
static void pt(double z,int e,iv*X,iv*Y){ iv zz=mk(z,z),u=isqr(zz); iv x=isub(mk(1,1),iscale_exact(u,2.0)); iv y=iscale_exact(imul(zz,isqrt(isub(mk(1,1),u))),2.0);
  if(e>0){*X=x;*Y=y;} else {*X=ineg(x);*Y=ineg(y);} }
static iv idiv(iv a,iv b){ /* b > 0 */ double c[4]={a.lo/b.lo,a.lo/b.hi,a.hi/b.lo,a.hi/b.hi}; double lo=c[0],hi=c[0]; for(int i=1;i<4;i++){ if(c[i]<lo)lo=c[i]; if(c[i]>hi)hi=c[i]; } return mk(dn(lo),up(hi)); }
/* returns 0 if certified; 1 if not and the midpoint-in-tau value already exceeds beta (split an angle); 2 if not (split tau) */
static int certify(const iv*z,double t1,double t2){
  iv VX[4][3],VY[4][3];
  for(int x=0;x<4;x++){ pt(z[x].lo,eps[x],&VX[x][0],&VY[x][0]); pt(z[x].hi,eps[x],&VX[x][1],&VY[x][1]);
    iv den=iadd(mk(1,1),iadd(imul(VX[x][0],VX[x][1]),imul(VY[x][0],VY[x][1])));
    if(!(den.lo>0.5)) return 1; /* arc too long for the tangent construction: split (the widest coordinate is such an arc) */
    VX[x][2]=idiv(iadd(VX[x][0],VX[x][1]),den); VY[x][2]=idiv(iadd(VY[x][0],VY[x][1]),den); }
  double tm=0.5*(t1+t2); double h=fmax(subU(t2,tm),subU(tm,t1)); if(h<0)h=0;
  iv T1=mk(t1,t1),T2=mk(t2,t2),TM=mk(tm,tm); iv S1=isub(mk(1,1),T1),S2=isub(mk(1,1),T2),SM=isub(mk(1,1),TM);
  int res=0;
  iv Pa[MAXN],Qa[MAXN],Pb[MAXN],Qb[MAXN],Pc[MAXN],Qc[MAXN],P[MAXN],Q[MAXN];
  for(int k0=0;k0<3;k0++){ for(int y=0;y<N;y++){ Pa[y]=imul(mk(M[0][y],M[0][y]),VX[0][k0]); Qa[y]=imul(mk(M[0][y],M[0][y]),VY[0][k0]); }
   for(int k1=0;k1<3;k1++){ for(int y=0;y<N;y++){ Pb[y]=M[1][y]?iadd(Pa[y],imul(mk(M[1][y],M[1][y]),VX[1][k1])):Pa[y]; Qb[y]=M[1][y]?iadd(Qa[y],imul(mk(M[1][y],M[1][y]),VY[1][k1])):Qa[y]; }
    for(int k2=0;k2<3;k2++){ for(int y=0;y<N;y++){ Pc[y]=M[2][y]?iadd(Pb[y],imul(mk(M[2][y],M[2][y]),VX[2][k2])):Pb[y]; Qc[y]=M[2][y]?iadd(Qb[y],imul(mk(M[2][y],M[2][y]),VY[2][k2])):Qb[y]; }
     for(int k3=0;k3<3;k3++){
       double mono=0,tang=0,gm=0; iv ds=mk(0,0);
       for(int y=0;y<N;y++){ P[y]=M[3][y]?iadd(Pc[y],imul(mk(M[3][y],M[3][y]),VX[3][k3])):Pc[y]; Q[y]=M[3][y]?iadd(Qc[y],imul(mk(M[3][y],M[3][y]),VY[3][k3])):Qc[y];
         iv P2=isqr(P[y]),Q2=isqr(Q[y]);
         double e1=iadd(imul(T1,P2),imul(S1,Q2)).hi, e2=iadd(imul(T2,P2),imul(S2,Q2)).hi; double mb=sqrtU(fmax(e1,e2)); mono=addU(mono,mb);
         iv f=isqrt(iadd(imul(TM,P2),imul(SM,Q2))); gm=addU(gm,f.hi);
         if(f.lo>0){ tang=addU(tang,f.hi); ds=iadd(ds,idiv(isub(P2,Q2),iscale_exact(f,2.0))); } else tang=addU(tang,mb); }
       tang=addU(tang,mulU(h,mag(ds)));
       double ub=mono<tang?mono:tang;
       if(ub>(double)BETA-OFF){ if(gm>(double)BETA-OFF) return 1; res=2; }
     } } } }
  return res;
}
static void rec(iv*z,double t1,double t2,int depth){
  nbox++; if(depth>maxdepth)maxdepth=depth;
  int c=certify(z,t1,t2);
  if(c==0){ nleaf++; return; }
  int w=0; double wd=0; for(int x=0;x<4;x++) if(z[x].hi-z[x].lo>wd){wd=z[x].hi-z[x].lo;w=x;}
  if(c==2 || wd<1e-7){
    if(t2-t1<minwt)minwt=t2-t1;
    if(t2-t1<1e-9||nstuck>100){ nstuck++; printf("first stuck box after %ld boxes -> NOT PROVED\n",nbox); exit(1); if(nstuck<=3){ printf("STUCK:"); for(int x=0;x<4;x++) printf(" [%.9g,%.9g]",z[x].lo,z[x].hi); printf(" tau [%.12g,%.12g]\n",t1,t2);} return; }
    nsplT++; double tm=0.5*(t1+t2); rec(z,t1,tm,depth+1); rec(z,tm,t2,depth+1); return; }
  if(wd<minwz)minwz=wd;
  nsplA++; double mid=0.5*(z[w].lo+z[w].hi); iv s=z[w];
  z[w]=mk(s.lo,mid); rec(z,t1,t2,depth+1);
  z[w]=mk(mid,s.hi); rec(z,t1,t2,depth+1);
  z[w]=s;
}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); if(!f) return 2;
  if(fscanf(f,"%d %d",&N,&BETA)!=2) return 2;
  for(int x=0;x<4;x++) for(int y=0;y<N;y++) if(fscanf(f,"%d",&M[x][y])!=1) return 2;
  { int b=0; for(int s=0;s<16;s++){ int tot=0; for(int y=0;y<N;y++){ int p=0; for(int x=0;x<4;x++) p+=((s>>x&1)?-1:1)*M[x][y]; tot+=abs(p);} if(tot>b)b=tot; }
    if(b!=BETA){ fprintf(stderr,"beta mismatch\n"); return 2; } }
  int chart=atoi(argv[2]); OFF=atof(argv[5]); double TLO=atof(argv[3]),THI=atof(argv[4]);
  eps[0]=1; for(int x=1;x<4;x++) eps[x]=((chart>>(x-1))&1)?-1:1;
  iv z[4]; for(int x=0;x<4;x++) z[x]=mk(-0.7072,0.7072);
  rec(z,TLO,THI,0);
  printf("%s chart %d tau in [%.17g,%.17g] : %s ; boxes %ld leaves %ld angle-splits %ld tau-splits %ld stuck %ld maxdepth %d min z-width %.3g min tau-width %.3g\n",
    argv[1],chart,TLO,THI,nstuck?"NOT PROVED":"PROVED",nbox,nleaf,nsplA,nsplT,nstuck,maxdepth,minwz,minwt);
  return nstuck!=0;
}
