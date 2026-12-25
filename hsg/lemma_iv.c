/* lemma_iv.c -- rigorous (interval arithmetic) proof that G(a,sigma) <= beta for ALL angles a and ALL sigma in [0, sigma0],
 *   G = sum_y sqrt((1-sigma) P_y^2 + sigma Q_y^2),  P = M^T cos a,  Q = M^T sin a      (thin-ellipse region, W = diag(c,s), sigma = s^2).
 * Charts: a_x = (0 if eps_x=+1, pi if eps_x=-1) + 2 atan q_x, q_x in [-1,1]; then
 *   cos a_x = eps_x (1 - 2u_x), u_x = q_x^2/(1+q_x^2);   sin a_x = eps_x w_x, w_x = 2 q_x/(1+q_x^2).
 * So P_y = p_y - 2 sum_x M_xy eps_x u_x with the INTEGER p_y = sum_x M_xy eps_x, and Q_y = sum_x M_xy eps_x w_x.  No trig functions.
 * The 16 charts cover the torus; a -> a+pi (eps -> -eps) leaves G invariant, so eps_1 = +1 suffices.
 * A box of q's is certified by one of (c0 := 1 - sigma0 <= sqrt(1-sigma0), s0 >= sqrt(sigma0)):
 *  A  N + s0 sum|Q_y| <= beta                                  [G <= sum (c|P| + s|Q|)]
 *  B  all P_y != 0 on the box and R1 >= 0, R1 = 1/2 sum|P_y| - sum Q_y^2/(2 c0 |P_y|)
 *        [sqrt(c^2P^2+sQ^2) <= c|P| + sigma Q^2/(2c|P|), c <= 1 - sigma/2  =>  G <= N - sigma R1 <= beta]
 *  C' one column z set aside, the others nonzero on the box, R0 = beta - sum_{y!=z}|P_y| > 0, and R1 >= Q_z^2/(2 R0)
 *        [need sqrt(P_z^2 + sigma Q_z^2) <= R0 + sigma R1; true since R0 >= |P_z| (because N <= beta) and 2 R0 R1 >= Q_z^2]
 *  C  as C' in the chart of a tight sign vector eps with p_z = 0 and the other columns keeping the sign of p_y on the box:
 *        then R0 = 2 sum_x gamma_x u_x, gamma_x = eps_x sum_{y!=z} sign(p_y) M_xy, and by Cauchy-Schwarz
 *        Q_z^2 <= 2 S R0,  S = sum_x m_x^2/(gamma_x (1+q_x^2)), m_x = M_xz eps_x (needs gamma_x > 0 whenever m_x != 0),
 *        so it suffices that R1 >= S.   This covers whole neighbourhoods of the classical maximisers, where R0 -> 0.
 * Interval arithmetic as in bnb_iv.c (round-to-nearest, widened by one ulp).  cc -O2 -ffp-contract=off -pthread
 * usage: lemma_iv m11..m44 beta sigma0 s0 [threads]     (s0 must satisfy s0*s0 >= sigma0; checked)
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <pthread.h>
typedef struct { double lo, hi; } iv;
static inline double dn(double x) { return nextafter(x, -INFINITY); }
static inline double up(double x) { return nextafter(x, INFINITY); }
static inline iv mk(double a, double b) { iv r = {a, b}; return r; }
static inline iv pt(double a) { return mk(a, a); }
static inline iv add(iv a, iv b) { return mk(dn(a.lo + b.lo), up(a.hi + b.hi)); }
static inline iv sub(iv a, iv b) { return mk(dn(a.lo - b.hi), up(a.hi - b.lo)); }
static inline iv mul(iv a, iv b) {
    double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
    return mk(dn(fmin(fmin(p1, p2), fmin(p3, p4))), up(fmax(fmax(p1, p2), fmax(p3, p4))));
}
static inline iv divp(iv a, iv b) {   /* b.lo > 0 */
    double p1 = a.lo / b.lo, p2 = a.lo / b.hi, p3 = a.hi / b.lo, p4 = a.hi / b.hi;
    return mk(dn(fmin(fmin(p1, p2), fmin(p3, p4))), up(fmax(fmax(p1, p2), fmax(p3, p4))));
}
static inline iv sqr(iv a) {
    double l = fabs(a.lo), h = fabs(a.hi), mx = fmax(l, h), mn = (a.lo <= 0 && a.hi >= 0) ? 0 : fmin(l, h);
    double lo = dn(mn * mn); if (lo < 0) lo = 0; return mk(lo, up(mx * mx));
}
static inline iv iabs(iv a) { if (a.lo >= 0) return a; if (a.hi <= 0) return mk(-a.hi, -a.lo); return mk(0, fmax(-a.lo, a.hi)); }
#define N 4
static double M[N][N], BETA, SIGMA0, S0, C0;
typedef struct { int eps[N]; double ql[N], qh[N]; } box;
static unsigned long long CNT[5]; static int FAILED = 0; static double MINW = 1e9;
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;

static iv ufun(double q) { iv Q = pt(q), q2 = sqr(Q); return divp(q2, add(pt(1), q2)); }             /* q^2/(1+q^2) */
static iv wfun(double q) { iv Q = pt(q), q2 = sqr(Q); return divp(mul(pt(2), Q), add(pt(1), q2)); }  /* 2q/(1+q^2), increasing on [-1,1] */

/* returns 1..4 for certificate A, B, C, C' ; 0 if none */
static int certify(const box *b) {
    iv U[N], W[N], I1[N];   /* I1 = 1/(1+q^2) */
    for (int x = 0; x < N; x++) {
        double ql = b->ql[x], qh = b->qh[x];
        double amin = (ql <= 0 && qh >= 0) ? 0 : fmin(fabs(ql), fabs(qh)), amax = fmax(fabs(ql), fabs(qh));
        iv ua = ufun(amin), ub = ufun(amax); U[x] = mk(ua.lo, ub.hi);                 /* u increasing in |q| */
        iv wa = wfun(ql), wb = wfun(qh); W[x] = mk(wa.lo, wb.hi);
        iv d1 = add(pt(1), sqr(pt(amax))), d2 = add(pt(1), sqr(pt(amin)));
        I1[x] = mk(divp(pt(1), d1).lo, divp(pt(1), d2).hi);
    }
    iv P[N], Q[N], AP[N]; int p[N];
    for (int y = 0; y < N; y++) {
        int py = 0; iv acc = pt(0), q = pt(0);
        for (int x = 0; x < N; x++) if (M[x][y] != 0) {
            double me = M[x][y] * b->eps[x]; py += (int)me;
            acc = add(acc, mul(pt(me), U[x])); q = add(q, mul(pt(me), W[x]));
        }
        p[y] = py; P[y] = sub(pt((double)py), mul(pt(2), acc)); Q[y] = q; AP[y] = iabs(P[y]);
    }
    /* A */
    double nub = 0, qub = 0;
    for (int y = 0; y < N; y++) { nub = up(nub + AP[y].hi); iv aq = iabs(Q[y]); qub = up(qub + aq.hi); }
    if (up(nub + up(S0 * qub)) <= BETA) return 1;
    /* helper: R1 lower bound over the columns other than z (z = -1: all columns); returns -inf if some |P| may vanish */
    for (int z = -1; z < N; z++) {
        double r1 = 0, nlo = 0, nhi = 0; int ok = 1;
        for (int y = 0; y < N && ok; y++) if (y != z) {
            if (AP[y].lo <= 0) { ok = 0; break; }
            iv t = divp(sqr(Q[y]), mul(pt(2 * C0), AP[y]));           /* Q^2/(2 c0 |P|) */
            r1 = dn(dn(r1 + dn(0.5 * AP[y].lo)) - t.hi);
            nlo = dn(nlo + AP[y].lo); nhi = up(nhi + AP[y].hi);
        }
        if (!ok) continue;
        if (z < 0) { if (r1 >= 0) return 2; continue; }
        /* C: tight vertex chart */
        int tight = (p[z] == 0); double sumabs = 0;
        for (int y = 0; y < N; y++) if (y != z) { sumabs += abs(p[y]); if (p[y] == 0 || (p[y] > 0 ? P[y].lo <= 0 : P[y].hi >= 0)) tight = 0; }
        if (tight && sumabs == BETA) {
            double S = 0; int good = 1;
            for (int x = 0; x < N && good; x++) {
                double mx = M[x][z] * b->eps[x]; if (mx == 0) continue;
                double g = 0; for (int y = 0; y < N; y++) if (y != z) g += b->eps[x] * (p[y] > 0 ? 1 : -1) * M[x][y];
                if (g <= 0) { good = 0; break; }
                iv t = mul(pt(mx * mx / g), I1[x]);                   /* mx*mx/g: tiny rounding absorbed by the widening below */
                S = up(S + up(t.hi * (1 + 1e-15)));
            }
            if (good && r1 >= S) return 3;
        }
        /* C': generic */
        double r0 = dn(BETA - nhi);
        if (r0 > 0) { iv q2 = sqr(Q[z]); double need = up(q2.hi / dn(2 * r0)); if (r1 >= need) return 4; }
    }
    return 0;
}
static box *INIT; static int NINIT, NEXT = 0;
static void *worker(void *arg) {
    (void)arg; size_t cap = 1 << 16; box *st = malloc(cap * sizeof(box)); unsigned long long cnt[5] = {0}; double minw = 1e9;
    for (;;) {
        pthread_mutex_lock(&mu); int i = NEXT < NINIT ? NEXT++ : -1; pthread_mutex_unlock(&mu);
        if (i < 0) break;
        size_t sp = 0; st[sp++] = INIT[i];
        while (sp) {
            box b = st[--sp]; int c = certify(&b); cnt[c]++;
            if (c) continue;
            int j = 0; for (int x = 1; x < N; x++) if (b.qh[x] - b.ql[x] > b.qh[j] - b.ql[j]) j = x;
            double w = b.qh[j] - b.ql[j], mid = 0.5 * (b.ql[j] + b.qh[j]); if (w < minw) minw = w;
            if (w < 1e-13) { pthread_mutex_lock(&mu); if (!FAILED) { FAILED = 1;
                fprintf(stderr, "STUCK at eps=%d %d %d %d  q=[%.12g %.12g %.12g %.12g] width %.3g\n", b.eps[0], b.eps[1], b.eps[2], b.eps[3], b.ql[0], b.ql[1], b.ql[2], b.ql[3], w); }
                pthread_mutex_unlock(&mu); free(st); return NULL; }
            box b1 = b, b2 = b; b1.qh[j] = mid; b2.ql[j] = mid;
            if (sp + 2 > cap) { cap *= 2; st = realloc(st, cap * sizeof(box)); }
            st[sp++] = b1; st[sp++] = b2;
        }
    }
    pthread_mutex_lock(&mu); for (int k = 0; k < 5; k++) CNT[k] += cnt[k]; if (minw < MINW) MINW = minw; pthread_mutex_unlock(&mu);
    free(st); return NULL;
}
int main(int argc, char **argv) {
    if (argc < 20) { fprintf(stderr, "usage\n"); return 1; }
    for (int i = 0; i < 16; i++) M[i / 4][i % 4] = atof(argv[1 + i]);
    BETA = atof(argv[17]); SIGMA0 = atof(argv[18]); S0 = atof(argv[19]); int nt = argc > 20 ? atoi(argv[20]) : 8;
    if (dn(S0 * S0) < SIGMA0) { fprintf(stderr, "need s0^2 >= sigma0\n"); return 1; }
    C0 = dn(1.0 - SIGMA0);
    double bmax = 0;
    for (int s = 0; s < 16; s++) { double v = 0;
        for (int y = 0; y < N; y++) { double col = 0; for (int x = 0; x < N; x++) col += ((s >> x) & 1 ? -1 : 1) * M[x][y]; v += fabs(col); }
        if (v > bmax) bmax = v; }
    if (bmax != BETA) { fprintf(stderr, "beta mismatch\n"); return 1; }
    /* initial boxes: 8 charts (eps_1 = +1), each q range [-1,1] cut in 4 */
    NINIT = 8 * 256; INIT = malloc(NINIT * sizeof(box)); int n = 0;
    for (int e = 0; e < 8; e++) for (int i = 0; i < 256; i++) { box b; int t = i;
        b.eps[0] = 1; for (int x = 1; x < N; x++) b.eps[x] = (e >> (x - 1)) & 1 ? -1 : 1;
        for (int x = 0; x < N; x++) { int k = t % 4; t /= 4; b.ql[x] = -1 + 0.5 * k; b.qh[x] = -0.5 + 0.5 * k; }
        INIT[n++] = b; }
    pthread_t tid[64]; for (int i = 0; i < nt; i++) pthread_create(&tid[i], NULL, worker, NULL);
    for (int i = 0; i < nt; i++) pthread_join(tid[i], NULL);
    if (FAILED) { printf("FAILED (not proved)\n"); return 3; }
    printf("PROVED: G <= %g for all angles and all sigma in [0, %g].  boxes: split %llu, certified A %llu, B %llu, C %llu, C' %llu; smallest split width %.3g\n",
           BETA, SIGMA0, CNT[0], CNT[1], CNT[2], CNT[3], CNT[4], MINW);
    return 0;
}
