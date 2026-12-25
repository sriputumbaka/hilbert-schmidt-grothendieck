/* Independent rigorous proof of the Gisin II thin region: G(a,sigma) <= 6 for all a, sigma in [0, SIG1], SIG1 >= 2e-5.
   Chart (per coordinate x, sign e_x): X = e(1-2z^2), Y = e*2z*sqrt(1-z^2), z = sin(theta/2) in [-Z0,Z0], Z0=0.7072 > sin(pi/4);
   16 sign charts cover all angles; a -> a+pi symmetry (G even) => e_1 = +1: 8 charts.  usage: thin <chart 0..7>
   Certificates for a box (all pointwise inequalities evaluated with outward-rounded intervals):
   A   : sum_y sqrt( maxP_y^2 + SIG1*max(0, maxQ_y^2 - minP_y^2) ) <= 6      [f_y^2 = P^2 + sigma(Q^2-P^2)]
   FACE: tight face F compatible with chart; all type-I columns have strict sign sig_y on box;
         sum_{y in I} (minP/2 - maxQ^2/(2 minP)) >= rho_F                      [NOTES 11.2 + model constant]
   C1  : column c set aside; others nonzero; R0lo = 6 - sum_{y!=c} maxP_y >= 0; R1lo = sum_{y!=c}(minP/2 - maxQ^2/(2minP)) >= 0;
         maxQ_c^2 <= 2 R1lo (R0lo + sqrt(max(0,R0lo^2 - maxP_c^2)))
*/
#include <stdio.h>
#include <stdlib.h>
#include "iv.h"
#include "faces_gen.h"
static const int M[4][4]={{2,1,1,0},{1,-1,-1,-1},{1,-1,-1,1},{0,-1,1,0}};
static double SIG1; static int eps[4];
static int nf; static int fidx[NFACES];
static long nbox,nsplit,nA,nF,nC,nstuck; static int maxdepth; static double minwidth=1;
static long nFbyrho[4];
static iv lin(const iv*v,int y){ /* sum_x M[x][y]*eps[x]*v[x] */
  iv s=mk(0,0); for(int x=0;x<4;x++){ int c=M[x][y]*eps[x]; if(c) s=iadd(s,iscale_exact(v[x],(double)c)); } return s; }
static int certify(const iv*z){
  iv X[4],W[4],P[4],Q[4];
  for(int x=0;x<4;x++){ iv u=isqr(z[x]); X[x]=isub(mk(1,1),iscale_exact(u,2.0));
    iv r=isqrt(isub(mk(1,1),u)); W[x]=iscale_exact(imul(z[x],r),2.0); }
  double Pmx[4],Pmn[4],Qmx[4],Q2[4];
  for(int y=0;y<4;y++){ P[y]=lin(X,y); Q[y]=lin(W,y); Pmx[y]=mag(P[y]); Pmn[y]=mig(P[y]); Qmx[y]=mag(Q[y]); Q2[y]=mulU(Qmx[y],Qmx[y]); }
  /* A */
  double tot=0;
  for(int y=0;y<4;y++){ double e=subU(Q2[y],mulD(Pmn[y],Pmn[y])); if(e<0)e=0;
    tot=addU(tot, sqrtU(addU(mulU(Pmx[y],Pmx[y]), mulU(SIG1,e)))); }
  if(tot<=6.0) return 1;
  /* per-column lower bound of |P|/2 - Q^2/(2|P|) */
  double t[4]; int ok[4];
  for(int y=0;y<4;y++){ ok[y]=Pmn[y]>0; if(ok[y]) t[y]=subD(0.5*Pmn[y], divU(Q2[y], 2.0*Pmn[y])); }
  /* FACE */
  for(int k=0;k<nf;k++){ const face_t*F=&FACES[fidx[k]]; int good=1; double R1=0;
    for(int y=0;y<4&&good;y++) if(F->isI[y]){
      if(!ok[y]) good=0; else if(F->sig[y]>0? !(P[y].lo>0) : !(P[y].hi<0)) good=0; else R1=addD(R1,t[y]); }
    if(good && R1>=F->rho){ nFbyrho[F->rho==0?0:F->rho==0.375?1:F->rho==2.0625?2:3]++; return 2; } }
  /* C1 */
  for(int c=0;c<4;c++){ int good=1; double S=0,R1=0;
    for(int y=0;y<4;y++) if(y!=c){ if(!ok[y]){good=0;break;} S=addU(S,Pmx[y]); R1=addD(R1,t[y]); }
    if(!good) continue; double R0=subD(6.0,S); if(R0<0||R1<0) continue;
    double dsc=subD(mulD(R0,R0),mulU(Pmx[c],Pmx[c]));
    double rhs=mulD(2.0*R1, addD(R0, sqrtD(dsc)));
    if(Q2[c]<=rhs) return 3; }
  return 0;
}
static void rec(iv*z,int depth){
  nbox++; if(depth>maxdepth)maxdepth=depth;
  int c=certify(z);
  if(c==1){nA++;return;} if(c==2){nF++;return;} if(c==3){nC++;return;}
  int w=0; double wd=0; for(int x=0;x<4;x++) if(z[x].hi-z[x].lo>wd){wd=z[x].hi-z[x].lo;w=x;}
  if(wd<minwidth)minwidth=wd;
  if(wd<1e-9){ nstuck++; if(nstuck<=20){ printf("STUCK box:"); for(int x=0;x<4;x++) printf(" [%.17g,%.17g]",z[x].lo,z[x].hi); printf("\n"); } return; }
  nsplit++;
  double mid=0.5*(z[w].lo+z[w].hi); iv s=z[w];
  z[w]=mk(s.lo,mid); rec(z,depth+1);
  z[w]=mk(mid,s.hi); rec(z,depth+1);
  z[w]=s;
}
int main(int argc,char**argv){
  int chart=atoi(argv[1]);
  SIG1=up(argc>2?atof(argv[2]):2e-5);
  eps[0]=1; for(int x=1;x<4;x++) eps[x]=((chart>>(x-1))&1)?-1:1;
  nf=0; for(int k=0;k<NFACES;k++){ int okc=1; for(int x=0;x<4;x++) if(FACES[k].pat[x]!=0 && FACES[k].pat[x]!=eps[x]) okc=0; if(okc) fidx[nf++]=k; }
  iv z[4]; for(int x=0;x<4;x++) z[x]=mk(-0.7072,0.7072);
  rec(z,0);
  printf("chart %d eps=(%d,%d,%d,%d) SIG1=%.17g compatible faces %d : %s ; boxes examined %ld, split %ld, cert A %ld, FACE %ld (rho=0:%ld, .375:%ld, 2.0625:%ld, 2.375:%ld), C1 %ld, stuck %ld, max depth %d, min split width %.3g\n",
    chart,eps[0],eps[1],eps[2],eps[3],SIG1,nf,nstuck?"NOT PROVED":"PROVED",nbox,nsplit,nA,nF,nFbyrho[0],nFbyrho[1],nFbyrho[2],nFbyrho[3],nC,nstuck,maxdepth,minwidth);
  return nstuck!=0;
}
