# Number of modes in boxes |Re omega| <= S, -0.3 kappa_+ <= -Im omega <= G kappa_+, from the change of the argument of the Wronskian along the boundary
# (ordinary floating point numbers, not a proof). S is above the frequency of the photon sphere, S = 1.3 sqrt(max V) + 0.8, and many times kappa_+.
# Expected close to extremality: one zero for each number (lambda + n) kappa_- below G kappa_+, and no other.
import cmath, math
import mpmath as mp
from hole import Hole, Report
T = Report()
def winding(f, c, kmin):
    tot = 0.0
    for a, b in zip(c, c[1:] + c[:1]):
        st = [(a, b, f(a), f(b), 0)]
        while st:
            p, q, fp, fq, k = st.pop(); m = (p + q)/2; fm = f(m); d1 = cmath.phase(fm/fp); d2 = cmath.phase(fq/fm)
            if k >= kmin and abs(d1) < .8 and abs(d2) < .8 and .25 < abs(fm/fp) < 4 and .25 < abs(fq/fm) < 4: tot += d1 + d2
            elif k > 40: return None
            else: st += [(m, q, fm, fq, k + 1), (p, m, fp, fm, k + 1)]
    return tot/(2*math.pi)
def zeros(rp, d, l, t, G, kmin=6):
    b = Hole(rp, d, float); S = 1.3*math.sqrt(max(b.V(b.rp + (b.rc - b.rp)*i/400, l, t) for i in range(1, 400))) + .8
    c = [complex(x*S + .01*b.kp*(x == 0), y*b.kp) for x, y in ((-1, -G), (0, -G), (1, -G), (1, .3), (0, .3), (-1, .3))]
    w = winding(lambda o: b.W(o, l, t, scaled=True, N=44, step=0.4), c, kmin)                         # this function has a pole at each -i n kappa_+, 1 <= n < G
    return None if w is None else w + math.floor(G), S/b.kp, [float(b.rate(l, t, n)/b.kp) for n in range(4)]
for rp, d, l, t, G, want, name in (('0.3', '0.006', 1, '+', 3.4, 0, ''), ('0.3', '0.006', 2, '-', 3.4, 1, ''), ('0.3', '0.006', 2, '+', 3.4, 0, ''), ('0.3', '0.006', 3, '-', 3.4, 0, ''),
                                   ('0.15', '0.003', 1, '+', 2.6, 0, ''), ('0.15', '0.003', 2, '-', 2.6, 1, ''), ('0.3', '0.006', 1, '+', 4.4, 1, ''), ('0.3', '0.006', 2, '-', 4.4, 2, ''),
                                   ('0.3', '0.02', 1, '+', 3.4, 2, 'control, not close enough to extremality: ')):
    n, S, e = zeros(rp, d, l, t, G); pred = sum(x < G for x in e)
    T.check(n is not None and abs(n - want) < .01 and (pred == want) == (name == ''), "%sr_+ = %s, d = %s, l = %d, Phi_%s, G = %s, S = %.0f kappa_+: %s zeros, expected %d" % (name, rp, d, l, t, G, S, n if n is None else round(n, 3), want))
T.end()
