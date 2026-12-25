/* bnb_ivm.c -- same as bnb_iv.c but for 4 x NC matrices (NC <= 8 columns), used for the 4 x N reduction (NOTES section 12).
 * usage: bnb_ivm NC m11 ... m4NC (row by row) beta sigma0 [threads]
 *
 * original header: bnb_iv.c -- rigorous (interval arithmetic) branch-and-bound for
 *      G(a,tau) = sum_y sqrt(tau P_y^2 + (1-tau) Q_y^2) <= beta,  P = M^T cos a, Q = M^T sin a,
 * for ALL angles a_1..a_4 and ALL tau in [1/2, 1 - sigma0]  (tau = c^2, W = diag(c,s); tau < 1/2 follows by the
 * symmetry (c,s,a) -> (s,c,a+90deg), and a -> a+180deg lets a_1 range over a half circle).
 *
 * No trigonometric functions are used.  Unit vectors are e(k,q) = R^k ((1-q^2)/(1+q^2), 2q/(1+q^2)), R = rotation by
 * 90 degrees, k in {0,1,2,3}, q in [-1/2,1/2] (each k covers an arc of 106 degrees, so the four cover the circle).
 * Box endpoints q are doubles (exact dyadic rationals).
 *
 * Bound on a box: the arc between e(ql) and e(qh) lies in the triangle e(ql), e(qh), apex = (e1+e2)/(1+e1.e2)
 * (intersection of the two tangents).  For fixed tau, G is a sum of norms of linear maps of (e_1..e_4), hence jointly convex,
 * so its maximum over the product of triangles is attained at one of the 3^4 vertex combinations.  For a fixed vertex
 * combination each term r_y(tau) = sqrt(tau P^2 + (1-tau) Q^2) is concave in tau, so
 *      r_y(tau) <= r_y(tm) + r_y'(tm) (tau - tm);  summing,  G <= G(tm) + |sum_y r_y'(tm)| * h,  h = half width.
 * Columns where r_y(tm) may vanish are instead bounded by direct interval evaluation over the tau interval.
 *
 * Interval arithmetic: every operation is done in round-to-nearest IEEE double and then widened outward by one ulp
 * (nextafter); +,-,*,/,sqrt are correctly rounded, so the true result lies in the widened interval.
 * Compile WITHOUT fast-math and WITHOUT fused multiply-add:  cc -O2 -ffp-contract=off -pthread bnb_iv.c -o bnb_iv -lm
 *
 * usage: bnb_iv  m11 ... m44  beta  sigma0  [threads]      (M row by row; beta is checked by enumeration)
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <pthread.h>
#include <string.h>

typedef struct { double lo, hi; } iv;
static inline double dn(double x) { return nextafter(x, -INFINITY); }
static inline double up(double x) { return nextafter(x, INFINITY); }
static inline iv mk(double a, double b) { iv r = {a, b}; return r; }
static inline iv pt(double a) { return mk(a, a); }
static inline iv add(iv a, iv b) { return mk(dn(a.lo + b.lo), up(a.hi + b.hi)); }
static inline iv sub(iv a, iv b) { return mk(dn(a.lo - b.hi), up(a.hi - b.lo)); }
static inline iv neg(iv a) { return mk(-a.hi, -a.lo); }
static inline iv mul(iv a, iv b) {
    double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
    double lo = fmin(fmin(p1, p2), fmin(p3, p4)), hi = fmax(fmax(p1, p2), fmax(p3, p4));
    return mk(dn(lo), up(hi));
}
static inline iv sqr(iv a) {
    double l = fabs(a.lo), h = fabs(a.hi), mx = fmax(l, h), mn = (a.lo <= 0 && a.hi >= 0) ? 0 : fmin(l, h);
    double lo = dn(mn * mn); if (lo < 0) lo = 0;
    return mk(lo, up(mx * mx));
}
static inline iv divp(iv a, iv b) {   /* requires b.lo > 0 */
    double p1 = a.lo / b.lo, p2 = a.lo / b.hi, p3 = a.hi / b.lo, p4 = a.hi / b.hi;
    return mk(dn(fmin(fmin(p1, p2), fmin(p3, p4))), up(fmax(fmax(p1, p2), fmax(p3, p4))));
}
static inline iv isqrt(iv a) {        /* requires a.hi >= 0; negative part clipped (argument is a true nonnegative real) */
    double lo = a.lo <= 0 ? 0 : dn(sqrt(a.lo)); if (lo < 0) lo = 0;
    return mk(lo, up(sqrt(a.hi)));
}
static inline iv smul(double s, iv a) { return mul(pt(s), a); }

#define N 4
#define MAXC 8
static int NC;
static double M[N][MAXC], BETA, SIGMA0;
static int NCOMB, COMB[81][N];

typedef struct { int k[N]; double ql[N], qh[N], tl, th; } box;

/* exact-point enclosure of e(k,q) */
static void epoint(int k, double q, iv *x, iv *y) {
    iv Q = pt(q), q2 = sqr(Q), den = add(pt(1), q2);
    iv cx = divp(sub(pt(1), q2), den), cy = divp(smul(2, Q), den), t;
    for (int i = 0; i < k; i++) { t = cx; cx = neg(cy); cy = t; }
    *x = cx; *y = cy;
}

/* rigorous upper bound of max G over the box; also returns heuristic blame per dimension for splitting */
static double bound(const box *b, double *blame) {
    iv VX[N][3], VY[N][3];
    for (int x = 0; x < N; x++) {
        epoint(b->k[x], b->ql[x], &VX[x][0], &VY[x][0]);
        epoint(b->k[x], b->qh[x], &VX[x][1], &VY[x][1]);
        iv dot = add(mul(VX[x][0], VX[x][1]), mul(VY[x][0], VY[x][1]));
        iv den = add(pt(1), dot);                      /* > 0 since the arc is shorter than 180 degrees */
        if (den.lo <= 0) { fprintf(stderr, "arc too long\n"); exit(2); }
        VX[x][2] = divp(add(VX[x][0], VX[x][1]), den);
        VY[x][2] = divp(add(VY[x][0], VY[x][1]), den);
    }
    double tmid = 0.5 * (b->tl + b->th);               /* any point of the interval works; taken as a double */
    iv TM = pt(tmid), OM = sub(pt(1), TM);
    double h = up(fmax(up(b->th - tmid), up(tmid - b->tl)));
    iv TT = mk(b->tl, b->th), OT = sub(pt(1), TT);
    double best = -INFINITY, bestD = 0;
    for (int c = 0; c < NCOMB; c++) {
        iv Gs = pt(0), D = pt(0); double direct = 0;
        for (int y = 0; y < NC; y++) {
            iv P = pt(0), Q = pt(0);
            for (int x = 0; x < N; x++) if (M[x][y] != 0) {
                P = add(P, smul(M[x][y], VX[x][COMB[c][x]]));
                Q = add(Q, smul(M[x][y], VY[x][COMB[c][x]]));
            }
            iv P2 = sqr(P), Q2 = sqr(Q);
            iv r = isqrt(add(mul(TM, P2), mul(OM, Q2)));
            if (r.lo > 1e-6) {                          /* tangent-line bound in tau */
                Gs = add(Gs, r);
                D = add(D, divp(sub(P2, Q2), smul(2, r)));
            } else {                                    /* direct interval evaluation over the tau interval */
                iv rr = isqrt(add(mul(TT, P2), mul(OT, Q2)));
                direct = up(direct + rr.hi);
            }
        }
        double absD = fmax(fabs(D.lo), fabs(D.hi));
        double tb = up(absD * h);
        double tot = up(up(Gs.hi + tb) + direct);
        if (tot > best) { best = tot; bestD = tb; }
    }
    if (blame) {
        for (int x = 0; x < N; x++) {
            double w = b->qh[x] - b->ql[x], rw = 0;
            for (int y = 0; y < NC; y++) rw += fabs(M[x][y]);
            blame[x] = rw * w * w * 0.5;
        }
        blame[N] = bestD;
    }
    return best;
}

static box *INIT; static int NINIT, NEXT = 0; static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static unsigned long long TOT_BOX = 0, TOT_LEAF = 0; static int FAILED = 0; static double MINW = 1e9, MAXLEAF = -1e9;

static void *worker(void *arg) {
    (void)arg;
    size_t cap = 1 << 16; box *st = malloc(cap * sizeof(box));
    unsigned long long nb = 0, nl = 0; double minw = 1e9, maxleaf = -1e9;
    for (;;) {
        pthread_mutex_lock(&mu); int i = NEXT < NINIT ? NEXT++ : -1; pthread_mutex_unlock(&mu);
        if (i < 0) break;
        size_t sp = 0; st[sp++] = INIT[i];
        while (sp) {
            box b = st[--sp]; double blame[N + 1]; nb++;
            double ub = bound(&b, blame);
            if (ub <= BETA) { nl++; if (ub > maxleaf) maxleaf = ub; continue; }
            int j = 0; for (int d = 1; d <= N; d++) if (blame[d] > blame[j]) j = d;
            box b1 = b, b2 = b; double w;
            if (j < N) { double mid = 0.5 * (b.ql[j] + b.qh[j]); b1.qh[j] = mid; b2.ql[j] = mid; w = b.qh[j] - b.ql[j]; }
            else { double mid = 0.5 * (b.tl + b.th); b1.th = mid; b2.tl = mid; w = b.th - b.tl; }
            if (w < minw) minw = w;
            if (w < 1e-12) { pthread_mutex_lock(&mu); if (!FAILED) { FAILED = 1;
                fprintf(stderr, "STUCK: bound %.17g > beta on a box of width %.3g (k=%d%d%d%d q=%.6f %.6f %.6f %.6f tau=%.9f)\n",
                        ub, w, b.k[0], b.k[1], b.k[2], b.k[3], b.ql[0], b.ql[1], b.ql[2], b.ql[3], b.tl); }
                pthread_mutex_unlock(&mu); free(st); return NULL; }
            if (sp + 2 > cap) { cap *= 2; st = realloc(st, cap * sizeof(box)); }
            st[sp++] = b1; st[sp++] = b2;
        }
    }
    pthread_mutex_lock(&mu); TOT_BOX += nb; TOT_LEAF += nl; if (minw < MINW) MINW = minw; if (maxleaf > MAXLEAF) MAXLEAF = maxleaf;
    pthread_mutex_unlock(&mu); free(st); return NULL;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: bnb_ivm NC m11.. beta sigma0 [threads]\n"); return 1; }
    NC = atoi(argv[1]); if (NC < 1 || NC > MAXC || argc < 2 + 4 * NC + 2) { fprintf(stderr, "bad arguments\n"); return 1; }
    for (int i = 0; i < 4 * NC; i++) M[i / NC][i % NC] = atof(argv[2 + i]);
    BETA = atof(argv[2 + 4 * NC]); SIGMA0 = atof(argv[3 + 4 * NC]); int nt = argc > 4 + 4 * NC ? atoi(argv[4 + 4 * NC]) : 8;
    if (nt < 1 || nt > 64) { fprintf(stderr, "threads must be 1..64\n"); return 1; }
    /* check beta = max_{s,t} s^T M t exactly (small integers) */
    double bmax = 0;
    for (int s = 0; s < 16; s++) { double v = 0;
        for (int y = 0; y < NC; y++) { double col = 0; for (int x = 0; x < N; x++) col += ((s >> x) & 1 ? -1 : 1) * M[x][y]; v += fabs(col); }
        if (v > bmax) bmax = v; }
    if (bmax != BETA) { fprintf(stderr, "beta mismatch: enumeration gives %g\n", bmax); return 1; }
    NCOMB = 81; for (int c = 0; c < 81; c++) { int t = c; for (int x = 0; x < N; x++) { COMB[c][x] = t % 3; t /= 3; } }
    /* initial boxes: k_1 in {0,1} (covers [-53,143] degrees, a half circle), k_x in {0..3}; each q range split in 2 */
    NINIT = 2 * 2 * 8 * 8 * 8; INIT = malloc(NINIT * sizeof(box)); int n = 0;
    double th = 1.0 - SIGMA0;
    for (int i0 = 0; i0 < 4; i0++) for (int i1 = 0; i1 < 8; i1++) for (int i2 = 0; i2 < 8; i2++) for (int i3 = 0; i3 < 8; i3++) {
        int idx[N] = {i0, i1, i2, i3}; box b;
        for (int x = 0; x < N; x++) { b.k[x] = idx[x] / 2; b.ql[x] = (idx[x] % 2) ? 0.0 : -0.5; b.qh[x] = (idx[x] % 2) ? 0.5 : 0.0; }
        b.tl = 0.5; b.th = th; INIT[n++] = b;
    }
    pthread_t tid[64]; for (int i = 0; i < nt; i++) if (pthread_create(&tid[i], NULL, worker, NULL)) { fprintf(stderr, "thread creation failed\n"); return 1; }
    for (int i = 0; i < nt; i++) pthread_join(tid[i], NULL);
    if (FAILED || NEXT != NINIT) { printf("FAILED (not proved)\n"); return 3; }
    printf("PROVED: G <= %g for all angles and all tau in [0.5, %.17g] (sigma0 = %g).  boxes examined %llu, leaves %llu, "
           "smallest split width %.3g, largest leaf bound %.17g\n", BETA, th, SIGMA0, TOT_BOX, TOT_LEAF, MINW, MAXLEAF);
    return 0;
}
