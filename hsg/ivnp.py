"""ivnp.py -- minimal rigorous interval arithmetic on numpy arrays.
IEEE doubles, round-to-nearest; every result of + - * / sqrt is widened outward by one ulp (np.nextafter).
Those five operations are correctly rounded, so the exact result lies within the widened interval."""
import numpy as np
DN = lambda x: np.nextafter(x, -np.inf)
UP = lambda x: np.nextafter(x, np.inf)
class I:
    __slots__ = ("lo", "hi")
    def __init__(s, lo, hi=None):
        s.lo = np.asarray(lo, float); s.hi = s.lo if hi is None else np.asarray(hi, float)
    def __add__(s, o): o = o if isinstance(o, I) else I(o); return I(DN(s.lo + o.lo), UP(s.hi + o.hi))
    def __sub__(s, o): o = o if isinstance(o, I) else I(o); return I(DN(s.lo - o.hi), UP(s.hi - o.lo))
    def __neg__(s): return I(-s.hi, -s.lo)
    def __mul__(s, o):
        o = o if isinstance(o, I) else I(o); p = [s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi]
        return I(DN(np.minimum(np.minimum(p[0], p[1]), np.minimum(p[2], p[3]))), UP(np.maximum(np.maximum(p[0], p[1]), np.maximum(p[2], p[3]))))
    def sqr(s):
        l, h = np.abs(s.lo), np.abs(s.hi); mx = np.maximum(l, h); mn = np.where((s.lo <= 0) & (s.hi >= 0), 0.0, np.minimum(l, h))
        return I(np.maximum(DN(mn * mn), 0.0), UP(mx * mx))
    def divpos(s, o):
        assert np.all(o.lo > 0); p = [s.lo / o.lo, s.lo / o.hi, s.hi / o.lo, s.hi / o.hi]
        return I(DN(np.minimum(np.minimum(p[0], p[1]), np.minimum(p[2], p[3]))), UP(np.maximum(np.maximum(p[0], p[1]), np.maximum(p[2], p[3]))))
    def sqrt(s): return I(np.maximum(DN(np.sqrt(np.maximum(s.lo, 0.0))), 0.0), UP(np.sqrt(np.maximum(s.hi, 0.0))))
    def abs(s): return I(np.where(s.lo >= 0, s.lo, np.where(s.hi <= 0, -s.hi, 0.0)), np.maximum(np.abs(s.lo), np.abs(s.hi)))
def linlo(coef, T):
    """rigorous lower bound of sum_i coef[i]*t_i for t_i in T[i] (intervals with T[i].lo >= 0), coef exact doubles."""
    acc = np.zeros_like(T[0].lo)
    for c, t in zip(coef, T):
        if c > 0: acc = DN(acc + DN(c * t.lo))
        elif c < 0: acc = DN(acc + DN(c * t.hi))
    if all(c >= 0 for c in coef): acc = np.maximum(acc, 0.0)     # exact value is >= 0 (all terms nonnegative)
    return acc
