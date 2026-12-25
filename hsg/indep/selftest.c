/* enclosure self-test of the interval evaluation used in thin.c: random boxes, random points, trig evaluation */
#define main thin_main
#include "thin.c"
#undef main
static double rnd(void){ return rand()/(double)RAND_MAX; }
int main(void){
  long bad=0,tests=0; srand(4242);
  for(int it=0;it<2000000;it++){
    for(int x=0;x<4;x++) eps[x]=rand()%2?1:-1;
    iv z[4]; double p[4];
    double sc=pow(10.0,-8*rnd());
    for(int x=0;x<4;x++){ double c=(2*rnd()-1)*0.7072*(it%2?sc:1), w=rnd()*pow(10.0,-10*rnd());
      double lo=fmax(-0.7072,c-w), hi=fmin(0.7072,c+w); z[x]=mk(lo,hi); p[x]=lo+(hi-lo)*rnd(); if(it%5==0) p[x]=rand()%2?lo:hi; }
    iv X[4],W[4];
    for(int x=0;x<4;x++){ iv u=isqr(z[x]); X[x]=isub(mk(1,1),iscale_exact(u,2.0)); iv r=isqrt(isub(mk(1,1),u)); W[x]=iscale_exact(imul(z[x],r),2.0); }
    for(int y=0;y<4;y++){ iv P=lin(X,y),Q=lin(W,y); long double Pp=0,Qp=0;
      for(int x=0;x<4;x++){ long double th=2*asinl((long double)p[x]); Pp+=M[x][y]*eps[x]*cosl(th); Qp+=M[x][y]*eps[x]*sinl(th); }
      tests++; long double tol=4e-16L; /* trig evaluation error of the reference */
      if(Pp<P.lo-tol||Pp>P.hi+tol||Qp<Q.lo-tol||Qp>Q.hi+tol){ bad++; if(bad<5) printf("BAD %Lg in [%g,%g] / %Lg in [%g,%g]\n",Pp,P.lo,P.hi,Qp,Q.lo,Q.hi);} }
  }
  printf("selftest: %ld enclosure tests, %ld failures\n",tests,bad); return bad!=0;
}
