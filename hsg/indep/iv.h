/* Minimal outward-rounded interval arithmetic.
   Rigor: IEEE-754 binary64, round-to-nearest. Each of + - * / sqrt returns the
   correctly rounded result r, so exact in [nextafter(r,-inf), nextafter(r,+inf)].
   Every endpoint computed below is pushed one ulp outward (dn/up).
   Multiplication by 2, 0.5 or -1 is exact and not widened. */
#include <math.h>
typedef struct { double lo, hi; } iv;
static inline double dn(double x){ return nextafter(x,-INFINITY); }
static inline double up(double x){ return nextafter(x, INFINITY); }
static inline iv mk(double a,double b){ iv r={a,b}; return r; }
static inline iv iadd(iv a,iv b){ return mk(dn(a.lo+b.lo),up(a.hi+b.hi)); }
static inline iv isub(iv a,iv b){ return mk(dn(a.lo-b.hi),up(a.hi-b.lo)); }
static inline iv ineg(iv a){ return mk(-a.hi,-a.lo); }
static inline iv imul(iv a,iv b){
  double p1=a.lo*b.lo,p2=a.lo*b.hi,p3=a.hi*b.lo,p4=a.hi*b.hi;
  double lo=fmin(fmin(p1,p2),fmin(p3,p4)), hi=fmax(fmax(p1,p2),fmax(p3,p4));
  return mk(dn(lo),up(hi)); }
static inline iv isqr(iv a){
  double l=fabs(a.lo),h=fabs(a.hi); double mx=fmax(l,h), mn=(a.lo<=0&&a.hi>=0)?0.0:fmin(l,h);
  double lo=dn(mn*mn); if(lo<0) lo=0; return mk(lo,up(mx*mx)); }
/* sqrt of an interval known (mathematically) to be >=0: clamp lo at 0 */
static inline iv isqrt(iv a){ double lo=a.lo>0?dn(sqrt(a.lo)):0.0; if(lo<0)lo=0; return mk(lo,up(sqrt(a.hi))); }
static inline iv iscale_exact(iv a,double c){ /* c in {0,+-1,+-2,+-0.5}: exact */
  if(c>=0) return mk(c*a.lo,c*a.hi); return mk(c*a.hi,c*a.lo); }
static inline double mag(iv a){ return fmax(fabs(a.lo),fabs(a.hi)); }
static inline double mig(iv a){ if(a.lo<=0&&a.hi>=0) return 0.0; return fmin(fabs(a.lo),fabs(a.hi)); }
/* directed scalar helpers on nonnegative-or-any doubles */
static inline double addU(double a,double b){ return up(a+b); }
static inline double addD(double a,double b){ return dn(a+b); }
static inline double subU(double a,double b){ return up(a-b); }
static inline double subD(double a,double b){ return dn(a-b); }
static inline double mulU(double a,double b){ return up(a*b); }
static inline double mulD(double a,double b){ return dn(a*b); }
static inline double divU(double a,double b){ return up(a/b); }
static inline double divD(double a,double b){ return dn(a/b); }
static inline double sqrtU(double a){ return up(sqrt(a)); }
/* argument is a lower bound of a quantity known >=0: negative input (rounding) is treated as 0 */
static inline double sqrtD(double a){ if(!(a>0)) return 0.0; double r=dn(sqrt(a)); return r<0?0:r; }
