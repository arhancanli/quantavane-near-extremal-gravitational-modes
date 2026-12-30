# The inequalities that exclude modes, evaluated on the two kinds of paths of the paper (ordinary floating point numbers, not a proof).
# On a path z(s), |z'| = 1, z' = e^(i phi):  K = sin(phi-beta), P = Im(e^(i(phi+beta))(omega^2-V)), and
#   K > 0,  K(P+eta') > (|eta|+|beta'|/2)^2   is needed everywhere.  Units Lambda = 3, V = F B, B = L - q/r + 4Q^2/r^2.
import cmath, math
from hole import Report
T = Report()

class H:
    def __init__(s, rp, d, l, t):
        rm = rp - d; b = rm + rp; c = rm*rm + rp*rp + rm*rp - 1; rc = (-b + math.sqrt(b*b - 4*c))/2; s.rm, s.rp, s.rc, s.s0, s.d = rm, rp, rc, b + rc, d
        s.Q2 = rm*rp*rc*s.s0; s.M = b*(rm + rc)*(rp + rc)/2; s.L = l*(l + 1); D = math.sqrt(9*s.M**2 + 4*s.Q2*(s.L - 2)); s.q = 3*s.M - D if t == '+' else 3*s.M + D
        s.g = lambda r: (rc - r)*(r + s.s0)/r**2; s.kp = d*s.g(rp)/2
    def f(s, r): return (r - s.rm)*(r - s.rp)*s.g(r)
    def V(s, r): return s.f(r)/r**2*(s.L - s.q/r + 4*s.Q2/r**2)
    def Vx(s, x): r = s.rp + x; return x*(x + s.d)*s.g(r)/r**2*(s.L - s.q/r + 4*s.Q2/r**2)
    def top(s):
        a, b = s.rp + s.d, s.rc
        for _ in range(200):
            u, v = a + (b - a)/3, b - (b - a)/3
            if s.V(u) < s.V(v): a = u
            else: b = v
        return (a + b)/2

def rotated(rp, d, th, l, t, sig2fac, zero_point=1.0, wrong=False):
    """straight path z = s e^(i theta) through the maximum of V; sigma^2 = sig2fac*max V, gamma = kappa_+. Returns the minimum of (K(P+eta')-(|eta|+|beta'|/2)^2)/theta^2"""
    b = H(rp, d, l, t); r0 = b.top(); f, V = b.f, b.V; sig2 = sig2fac*V(r0); w2 = complex(math.sqrt(sig2), -b.kp)**2; e = cmath.exp(1j*th); c1 = 1e99
    def rk(r, hs, k, sgn):
        R = lambda r: sgn*k*f(r); k1 = R(r); k2 = R(r + hs*k1/2); k3 = R(r + hs*k2/2); k4 = R(r + hs*k3); return r + hs*(k1 + 2*k2 + 2*k3 + k4)/6
    for sgn in (-1, 1):
        r = complex(r0); s = 0.0
        while s < 2: r = rk(r, .01, e, sgn); s += .01; c1 = min(c1, -V(r).imag/b.L/th/s**2)
    m = zero_point*math.sqrt(c1*b.L)/4; worst = math.sin(-2*th if wrong else 2*th)*(w2.imag + th*m)/th**2                                    # the point s = 0
    for sgn in (-1, 1):
        r = complex(r0); s = 0.0; rr = r0; ramp = None
        while min(abs(r - b.rp), abs(r - b.rc)) > 1e-9:
            hs = .02*min(1.0, max(.02, abs(s))) if abs(s) < 1 else .02*abs(s); hs = min(hs, .05*abs(r - b.rp)/abs(f(r)), .05*abs(r - b.rc)/abs(f(r)))
            r = rk(r, hs, e, sgn); rr = rk(rr, hs, 1, sgn).real; s += sgn*hs
            if ramp is None and V(rr) <= sig2/4: ramp = max(2.0, abs(s))
            chi = 0 if ramp is None else th*min(1, max(0, abs(s) - ramp)); bp = 0 if ramp is None or not 0 < abs(s) - ramp < 1 else sgn*th
            K = math.sin(-2*th - chi if wrong else 2*th - chi); P = (cmath.exp(1j*chi)*(w2 - V(r))).imag
            if abs(s) <= 1: h = th*m*s; hp = th*m
            elif abs(s) <= 2: h = th*m*sgn*(2 - abs(s)); hp = -th*m
            else: h = hp = 0
            worst = min(worst, (K*(P + hp) - (abs(h) + abs(bp)/2)**2)/th**2)
    return worst

def broken(rp, d, p1, siglam, t, beta0=.1, wrong=False):
    """broken path at the event horizon, p1 = kappa_+ rho_1, siglam = sigma/kappa_+, gamma = kappa_+; l so large that V = 40 sigma^2 at y = -rho_1.
    Returns the minimum of (4KP-beta'^2)/sigma^2 and of K"""
    k = H(rp, d, 2, t).kp; X = lambda y: d/(cmath.exp(-2*k*y) - 1) if -2*k*y.real < 600 else 0j; sig = siglam*k; r1 = p1/k; l = 10.0
    for _ in range(60): b = H(rp, d, l, t); l *= math.sqrt(40*sig*sig/b.Vx(X(complex(-r1))).real)
    b = H(rp, d, l, t); w2 = complex(sig, -k)**2; gp = b.g(rp)
    t1 = math.tan(beta0/2); t2 = math.tan(1.25*beta0)*(-1 if wrong else 1); l1 = min(r1, 1/k); lb = min(r1/2, 1/k); worst = 1e99
    def point(y, yp, be, bedot):
        nonlocal worst
        x = X(y); dz = gp/b.g(rp + x); phi = cmath.phase(yp) + cmath.phase(dz); sp = abs(yp*dz)
        K = math.sin(phi - be); P = (cmath.exp(1j*(phi + be))*(w2 - b.Vx(x))).imag; worst = min(worst, (4*K*P - (bedot/sp)**2)/sig**2, K)
    for i in range(4001):
        u = i/4000; be = -math.pi/2 + (math.pi/2 - beta0)*u; point(complex(-(r1 - lb + lb*u), 0), 1, be, (math.pi/2 - beta0)/lb)
        rho = r1 + l1*u; point(complex(-rho, -t1*(rho - r1)), complex(1, t1), -beta0, 0)
        rho = r1 + l1 + (400/k + 100*r1)*u**3; point(complex(-rho, -(t1*l1 + t2*(rho - r1 - l1))), complex(1, t2), -beta0, 0)
    return worst, l

print("1. Rotated path: (r_+, d, theta, l, type, sigma^2/max V): minimum")
for a in ((.25, 1e-7, .05, 1000, '-', 1.0), (.25, 1e-7, .05, 1000, '+', 1.0), (.25, 1e-7, .05, 1000, '-', .3), (.25, 1e-7, .05, 1000, '-', 3.), (.1, 1e-7, .05, 1000, '-', 1.0), (.1, 1e-7, .05, 1000, '+', 1.0),
          (.38, 1e-7, .05, 3000, '-', 1.0), (.25, 1e-7, .05, 1000, '+', .1)):
    q = rotated(*a); T.check(q > 0, "%s: %.3g" % (a, q))
q = rotated(.25, 1e-7, .05, 1000, '-', 1.0, zero_point=0.0); T.check(q < 0, "control: without the function eta the condition fails at the photon sphere (%.3g)" % q)
q = rotated(.25, 1e-7, .05, 1000, '-', 1.0, wrong=True); T.check(q < 0, "control: wrong sign of the angle (%.3g)" % q)
print("2. Broken path: (r_+, d, kappa_+ rho_1, sigma/kappa_+, type): minimum")
for a in ((.25, 1e-8, 1e-4, 1e7, '-'), (.25, 1e-8, .1, 1e4, '-'), (.25, 1e-8, 1., 1e4, '+'), (.25, 1e-8, 5., 1e4, '-'), (.1, 1e-9, 1e-3, 1e6, '-'), (.1, 1e-9, 1e-3, 1e6, '+'), (.38, 1e-8, .3, 1e4, '-')):
    q, l = broken(*a); T.check(q > 0, "%s, l = %.3g: %.3g" % (a, l, q))
q, l = broken(.25, 1e-8, .1, 1e4, '-', wrong=True); T.check(q < 0, "control: last segment bent the wrong way (%.3g)" % q)
T.end()
