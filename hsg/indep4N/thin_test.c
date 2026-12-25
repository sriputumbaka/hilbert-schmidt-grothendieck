/* Independent rigorous proof of the thin region for a 4xN integer matrix M:
     G(a,sigma) = sum_y sqrt((1-sigma) P_y^2 + sigma Q_y^2) <= beta  for all angles a and all sigma in [0,SIG1],
   P = M^T cos a, Q = M^T sin a.
   Chart (per coordinate x, sign e_x): X = e(1-2u), Y = e*w, u = z^2, w = 2z*sqrt(1-z^2), z = sin(theta/2) in [-Z0,Z0], Z0 = 0.7072 > sin(pi/4).
   (angle a_x = theta for e=+1, theta+pi for e=-1, theta in [-pi/2,pi/2]); 16 charts cover all a; G(a+pi)=G(a) => e_1=+1: 8 charts.
   usage: thinN classfile chart(0..7) SIG1
   Per box, with f_y = sqrt(P^2 + sigma(Q^2-P^2)), ex_y >= f_y - |P_y| on the box for all sigma in [0,SIG1]:
       ex_y = min( sqrt(SIG1)*max|Q| , SIG1*max(0,maxQ^2 - minP^2)/(2 minP) )   [second: concavity in sigma; needs minP>0]
   A   : sum_y min( max|P_y| + ex_y , sqrt(maxP^2 + SIG1*max(0,maxQ^2-minP^2)) ) <= beta
   For a tight face F (pattern pat in {+1,-1,0}^4, pinned set T, type-I columns with signs sig_y, type-II columns, gamma) with
   pat_x = e_x on T and every type-I column of strict sign sig_y on the box:
   FACE: sum_{y in I} (minP/2 - maxQ^2/(2 minP)) >= rho_F                  (NOTES 11.2; rho_F proved by modelprove; all sigma in [0,1])
   FA  : 2*min_box( gamma.u - sum_{y in II} |m_y.u| ) >= sum_y ex_y         (N = beta - R0 + sum_II |P_y| exactly; G <= N + sum ex)
   C1  : column c set aside, other columns nonzero on box: R0lo = beta - sum_{y!=c} max|P_y| >= 0,
         R1lo = sum_{y!=c}(minP/2 - maxQ^2/(2minP)) >= 0, maxQ_c^2 <= 2 R1lo (R0lo + sqrt(max(0,R0lo^2 - maxP_c^2)))
         (uses N(X) <= beta pointwise: a := beta - sum_{y!=c}|P_y| >= |P_c|, a >= R0lo)                       */
#include <stdio.h>
#include <stdlib.h>
#include "iv.h"
#define MAXN 8
#define MAXF 81
typedef struct{ int pat[4]; int typ[MAXN]; int gam[4]; double rho; int nII; int II[MAXN]; } face_t;
static int N, BETA, M[4][MAXN]; static int NF; static face_t FACES[MAXF];
static double SIG1,S1; static int eps[4];
static int nf; static int fidx[MAXF];
static long nbox,nsplit,nA,nF,nFA,nC,nstuck; static int maxdepth; static double minwidth=2;
static long nFbyII[5];
static iv lin(const iv*v,int y){ iv s=mk(0,0); for(int x=0;x<4;x++){ int c=M[x][y]*eps[x]; if(c) s=iadd(s,imul(mk(c,c),v[x])); } return s; }
static double g_fmax[MAXN],g_ex[MAXN],g_t[MAXN],g_L,g_R1,g_R0lo,g_R1lo,g_extot; static int g_ok[MAXN],g_face,g_c;
static int certify(const iv*z){
  iv U[4],X[4],W[4],P[MAXN],Q[MAXN];
  for(int x=0;x<4;x++){ U[x]=isqr(z[x]); X[x]=isub(mk(1,1),iscale_exact(U[x],2.0));
    iv r=isqrt(isub(mk(1,1),U[x])); W[x]=iscale_exact(imul(z[x],r),2.0); }
  double Pmx[MAXN],Pmn[MAXN],Q2[MAXN],ex[MAXN],t[MAXN]; int ok[MAXN];
  double tot=0,extot=0;
  for(int y=0;y<N;y++){ P[y]=lin(X,y); Q[y]=lin(W,y); Pmx[y]=mag(P[y]); Pmn[y]=mig(P[y]); double q=mag(Q[y]); Q2[y]=mulU(q,q);
    double e=subU(Q2[y],mulD(Pmn[y],Pmn[y])); if(e<0)e=0;
    double e1=mulU(S1,q), e2=INFINITY;
    ok[y]=Pmn[y]>0;
    if(ok[y]){ e2=divU(mulU(SIG1,e),2.0*Pmn[y]); t[y]=subD(0.5*Pmn[y],divU(Q2[y],2.0*Pmn[y])); }
    ex[y]=e1<e2?e1:e2; extot=addU(extot,ex[y]);
    double f1=addU(Pmx[y],ex[y]), f2=sqrtU(addU(mulU(Pmx[y],Pmx[y]),mulU(SIG1,e)));
    tot=addU(tot,f1<f2?f1:f2); g_fmax[y]=f1<f2?f1:f2; g_ex[y]=ex[y]; g_ok[y]=ok[y]; g_t[y]=ok[y]?t[y]:0; } g_extot=extot;
  if(tot<=(double)BETA) return 1;
  for(int k=0;k<nf;k++){ const face_t*F=&FACES[fidx[k]]; int good=1; double R1=0;
    for(int y=0;y<N&&good;y++) if(F->typ[y]){
      if(!ok[y]) good=0; else if(F->typ[y]>0? !(P[y].lo>0) : !(P[y].hi<0)) good=0; else R1=addD(R1,t[y]); }
    if(!good) continue;
    if(R1>=F->rho){ nFbyII[F->nII]++; g_face=fidx[k]; g_R1=R1; return 2; }
    /* FA: lower bound of gamma.u - sum_II |m_y.u| = min over sign vectors s of sum_x (gam_x - sum_y s_y m_xy) u_x, coefficients >= 0 */
    double L=INFINITY;
    for(int s=0;s<(1<<F->nII);s++){ double v=0;
      for(int x=0;x<4;x++) if(F->pat[x]){ int c=F->gam[x]; for(int j=0;j<F->nII;j++) c-=((s>>j&1)?-1:1)*M[x][F->II[j]]*F->pat[x];
        if(c<0){ fprintf(stderr,"internal: negative coefficient\n"); exit(2); }
        v=addD(v,mulD((double)c,U[x].lo)); }
      if(v<L) L=v; }
    if(2.0*L>=extot){ g_face=fidx[k]; g_L=L; return 4; }
  }
  for(int c=0;c<N;c++){ int good=1; double S=0,R1=0;
    for(int y=0;y<N;y++) if(y!=c){ if(!ok[y]){good=0;break;} S=addU(S,Pmx[y]); R1=addD(R1,t[y]); }
    if(!good) continue; double R0=subD((double)BETA,S); if(R0<0||R1<0) continue;
    double dsc=subD(mulD(R0,R0),mulU(Pmx[c],Pmx[c]));
    double rhs=mulD(2.0*R1,addD(R0,sqrtD(dsc)));
    if(Q2[c]<=rhs){ g_c=c; g_R0lo=R0; g_R1lo=R1; return 3; } }
  return 0;
}
static void rec(iv*z,int depth){
  nbox++; if(depth>maxdepth)maxdepth=depth;
  int c=certify(z);
  if(c==1){nA++;return;} if(c==2){nF++;return;} if(c==3){nC++;return;} if(c==4){nFA++;return;}
  int w=0; double wd=0; for(int x=0;x<4;x++) if(z[x].hi-z[x].lo>wd){wd=z[x].hi-z[x].lo;w=x;}
  if(wd<minwidth)minwidth=wd;
  if(wd<1e-7||nstuck>1000){ nstuck++; if(nstuck<=5){ printf("STUCK box:"); for(int x=0;x<4;x++) printf(" [%.12g,%.12g]",z[x].lo,z[x].hi); printf("\n"); } return; }
  nsplit++;
  double mid=0.5*(z[w].lo+z[w].hi); iv s=z[w];
  z[w]=mk(s.lo,mid); rec(z,depth+1);
  z[w]=mk(mid,s.hi); rec(z,depth+1);
  z[w]=s;
}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); if(!f) return 2;
  if(fscanf(f,"%d %d",&N,&BETA)!=2) return 2;
  for(int x=0;x<4;x++) for(int y=0;y<N;y++) if(fscanf(f,"%d",&M[x][y])!=1) return 2;
  if(fscanf(f,"%d",&NF)!=1) return 2;
  for(int k=0;k<NF;k++){ face_t*F=&FACES[k]; for(int x=0;x<4;x++) if(fscanf(f,"%d",&F->pat[x])!=1) return 2;
    F->nII=0; for(int y=0;y<N;y++){ if(fscanf(f,"%d",&F->typ[y])!=1) return 2; if(!F->typ[y]) F->II[F->nII++]=y; }
    for(int x=0;x<4;x++) if(fscanf(f,"%d",&F->gam[x])!=1) return 2;
    char buf[64]; if(fscanf(f,"%63s",buf)!=1) return 2; F->rho=atof(buf); /* "inf" -> FACE certificate unusable */
    if(F->nII==0 && F->rho!=0.0) return 2; }
  /* exact integer checks of everything the certificates assume about the data */
  { int b=0; for(int s=0;s<16;s++){ int tot=0; for(int y=0;y<N;y++){ int p=0; for(int x=0;x<4;x++) p+=((s>>x&1)?-1:1)*M[x][y]; tot+=abs(p);} if(tot>b)b=tot; }
    if(b!=BETA){ fprintf(stderr,"beta mismatch\n"); return 2; } }
  for(int k=0;k<NF;k++){ face_t*F=&FACES[k]; int sg=0;
    for(int x=0;x<4;x++){ int c=0,a=0; for(int y=0;y<N;y++){ if(F->typ[y]){ if(abs(F->typ[y])!=1) return 2; c+=F->typ[y]*M[x][y]; } else a+=abs(M[x][y]); }
      if(F->pat[x]==0){ if(c!=0||a!=0||F->gam[x]!=0){ fprintf(stderr,"face %d: free-coordinate identity fails\n",k); return 2; } }
      else { if(abs(F->pat[x])!=1||F->gam[x]!=F->pat[x]*c||F->gam[x]<a){ fprintf(stderr,"face %d: gamma check fails\n",k); return 2; } sg+=F->gam[x]; } }
    if(sg!=BETA){ fprintf(stderr,"face %d: sum gamma != beta\n",k); return 2; }
    for(int j=0;j<F->nII;j++){ int s=0; for(int x=0;x<4;x++) s+=M[x][F->II[j]]*F->pat[x]; if(s!=0){ fprintf(stderr,"face %d: type-II column sum\n",k); return 2; } }
    if(!(F->rho>=0)) return 2; }
  int chart=atoi(argv[2]);
  SIG1=up(atof(argv[3])); S1=sqrtU(SIG1);
  eps[0]=1; for(int x=1;x<4;x++) eps[x]=((chart>>(x-1))&1)?-1:1;
  nf=0; for(int k=0;k<NF;k++){ int okc=1; for(int x=0;x<4;x++) if(FACES[k].pat[x]!=0 && FACES[k].pat[x]!=eps[x]) okc=0; if(okc) fidx[nf++]=k; }

  /* TEST HARNESS: random boxes; for certified boxes check every intermediate inequality of the certificate at sample points (long double) */
  unsigned long long r=88172645463325252ULL^(unsigned long long)(chart*7919+1);
  #define UR ( r^=r<<13, r^=r>>7, r^=r<<17, (double)(r>>11)*(1.0/9007199254740992.0) )
  long cnt[5]={0,0,0,0,0}, npts=0, bad=0; long double worst=-1e30L;
  for(long it=0;it<3000000;it++){ iv z[4]; double cz[4],hw[4];
    for(int x=0;x<4;x++){ double u=UR; double c= u<0.5? (UR<0.5?-1:1)*pow(10.0,-6*UR)*0.7 : (2*UR-1)*0.7; double h=pow(10.0,-1-5*UR)*0.5; 
      double lo=c-h,hi=c+h; if(lo<-0.7072)lo=-0.7072; if(hi>0.7072)hi=0.7072; z[x]=mk(lo,hi); cz[x]=c; hw[x]=h; }
    int k=certify(z); cnt[k]++; if(!k) continue;
    for(int s=0;s<12;s++){ long double zz[4],X[4],Y[4],U[4],P[MAXN],Q[MAXN],f[MAXN],G=0,Nn=0;
      for(int x=0;x<4;x++){ double a=UR; zz[x]= s<4? ((s>>(x%2)&1)? z[x].hi:z[x].lo) : z[x].lo+a*(z[x].hi-z[x].lo); U[x]=zz[x]*zz[x]; X[x]=eps[x]*(1-2*U[x]); Y[x]=eps[x]*2*zz[x]*sqrtl(1-U[x]); }
      long double smax=(k==2)?1.0L:SIG1; long double sg= s%3==0? smax : (s%3==1? smax*UR : smax*powl(10.0L,-8*UR));
      for(int y=0;y<N;y++){ P[y]=Q[y]=0; for(int x=0;x<4;x++){ P[y]+=M[x][y]*X[x]; Q[y]+=M[x][y]*Y[x]; } f[y]=sqrtl((1-sg)*P[y]*P[y]+sg*Q[y]*Q[y]); G+=f[y]; Nn+=fabsl(P[y]); }
      npts++; long double tol=1e-13L; long double v;
      #define CHK(expr) { v=(expr); if(v>worst)worst=v; if(v>tol){ bad++; if(bad<10) printf("VIOLATION kind %d line %d value %Lg\n",k,__LINE__,v); } }
      CHK(G-BETA) CHK(Nn-BETA)
      if(k==1){ for(int y=0;y<N;y++) CHK(f[y]-g_fmax[y]) }
      if(k==1||k==4){ for(int y=0;y<N;y++) CHK(f[y]-fabsl(P[y])-g_ex[y]) }
      if(k==2||k==4){ const face_t*F=&FACES[g_face]; long double R0=0,sI=0,sII=0,R1=0,m2=0,absII=0;
        for(int x=0;x<4;x++) if(F->pat[x]){ CHK((long double)(F->pat[x]!=eps[x])) R0+=2*F->gam[x]*U[x]; }
        for(int y=0;y<N;y++){ if(F->typ[y]){ CHK(-(F->typ[y]*P[y])) sI+=f[y]; R1+=fabsl(P[y])/2-Q[y]*Q[y]/(2*fabsl(P[y])); CHK(g_t[y]-(fabsl(P[y])/2-Q[y]*Q[y]/(2*fabsl(P[y])))) }
          else { sII+=f[y]; m2+=sqrtl(P[y]*P[y]+sg*Q[y]*Q[y]); absII+=fabsl(P[y]); } }
        CHK(fabsl(Nn-(BETA-R0+absII))-1e-12L)
        if(k==2){ CHK(g_R1-R1) CHK(F->rho-g_R1) CHK(sI-(BETA-R0-sg*R1)) CHK(m2-(R0+sg*F->rho)) CHK(sII-m2) }
        else { CHK(2*g_L-(R0-absII)) CHK(g_extot-2*g_L) } }
      if(k==3){ long double so=0,sP=0; for(int y=0;y<N;y++) if(y!=g_c){ so+=f[y]; sP+=fabsl(P[y]); }
        CHK(so-(sP-sg*g_R1lo)) CHK(g_R0lo-(BETA-sP)) CHK(f[g_c]-((BETA-sP)+sg*g_R1lo)) CHK(-g_R0lo) CHK(-g_R1lo) }
    } }
  printf("TEST %s chart %d: boxes none %ld A %ld FACE %ld C1 %ld FA %ld ; points checked %ld ; violations %ld ; largest lhs-rhs %Lg\n",argv[1],chart,cnt[0],cnt[1],cnt[2],cnt[3],cnt[4],npts,bad,worst);
  return bad!=0;
}
