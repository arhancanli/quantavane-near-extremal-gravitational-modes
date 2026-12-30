# Coupled gravitational and electromagnetic perturbations of a Reissner-Nordstrom-de Sitter black hole, units Lambda = 3.
# psi_zz + (omega^2 - V) psi = 0, dz = dr/f; axial potentials V = (f/r^2)(L - q/r + 4Q^2/r^2), L = l(l+1), q = -(L-2)a, (L-2)a^2 + 6Ma = 4Q^2,
# type '+': the root a > 0, l >= 1; type '-': the root a < 0, l >= 2; polar partners V + 2W_z with W = -a f/(r(r-a)) - L/(2a).
# A hole is given by r_+ and d = r_+ - r_-. Power series at the horizons, Taylor steps between them. Numerical, not a proof.
import math
import mpmath as mp
mp.mp.dps = 24

def horizons(rp, d):
    """r_-, r_+, r_c and minus the negative root of f, from r_-^2+r_+^2+r_c^2+r_-r_++r_-r_c+r_+r_c = 1"""
    rm = rp - d; b = rm + rp; c = rm*rm + rp*rp + rm*rp - 1
    rc = (-b + mp.sqrt(b*b - 4*c))/2
    return rm, rp, rc, rm + rp + rc
def pmul(a, b):
    o = [0]*(len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): o[i + j] += x*y
    return o
def padd(*ps):
    o = [0]*max(len(p) for p in ps)
    for p in ps:
        for i, x in enumerate(p): o[i] += x
    return o
def pscale(p, k): return [k*x for x in p]
def lam(h, l, typ, n=0):
    """the scaling dimension lambda + n of Dias, Reall and Santos"""
    L = l*(l + 1); S = mp.sqrt(h*h + 2*L*(1 + h)); return mp.mpf(1)/2 + mp.sqrt(mp.mpf(1)/4 + (L + h + (S if typ == '+' else -S))/h) + n

class Hole:
    def __init__(s, rp, d, num=mp.mpf):
        s.num = num; hz = horizons(mp.mpf(rp), mp.mpf(d)); s.rm, s.rp, s.rc, s.s = [num(v) for v in hz]
        s.d = num(mp.mpf(d)); g = lambda r: (s.rc - r)*(r + s.s)/r**2
        s.kp = s.d*g(s.rp)/2; s.km = s.d*g(s.rm)/2; s.kc = (s.rc - s.rm)*(s.rc - s.rp)*(s.rc + s.s)/s.rc**2/2
        s.Q2 = s.rm*s.rp*s.rc*s.s; s.M = (s.rm + s.rp)*(s.rm + s.rc)*(s.rp + s.rc)/2
        s.roots = [s.rm, s.rp, s.rc, -s.s]; s.hmid = 1 - 6*((s.rm + s.rp)/2)**2
    def a(s, l, typ):
        m = l*(l + 1) - 2; D = (9*s.M**2 + 4*s.Q2*m)**(s.num(1)/2)
        return 4*s.Q2/(3*s.M + D) if typ == '+' else -(3*s.M + D)/m
    def B(s, r, l, typ): L = l*(l + 1); return L + (L - 2)*s.a(l, typ)/r + 4*s.Q2/r**2
    def V(s, r, l, typ): return (r - s.rm)*(r - s.rp)*(s.rc - r)*(r + s.s)/r**4*s.B(r, l, typ)
    def rate(s, l, typ, n=0): return lam(s.hmid, l, typ, n)*2*s.kp*s.km/(s.kp + s.km)                 # the formula of the theorem on the first correction
    def ode(s, r0, w, l, typ, polar=False):
        """polynomials A, B, C in r - r0 with A psi'' + B psi' + C psi = 0"""
        r = [r0, 1]; r2 = pmul(r, r); r6 = pmul(r2, pmul(r2, r2)); L = l*(l + 1); a = s.a(l, typ); K = [-1]
        for x in s.roots: K = pmul(K, [0 if x == r0 else r0 - x, 1])                                  # K = r^2 f
        dK = [i*K[i] for i in range(1, 5)]
        A = pmul(r2, pmul(K, K)); B = padd(pmul(r2, pmul(K, dK)), pscale(pmul(r, pmul(K, K)), -2))
        C = padd(pscale(r6, w*w), pscale(pmul(K, padd(pscale(r2, L), pscale(r, (L - 2)*a), [4*s.Q2])), -1))
        if polar:                                                                                      # V + 2W_z; everything is multiplied by (r-a)^2
            D = [r0 - a, 1]; D2 = pmul(D, D); A = pmul(A, D2); B = pmul(B, D2)
            C = padd(pmul(C, D2), pscale(pmul(K, padd(pmul(dK, pmul(r, D)), pscale(pmul(K, padd(pscale(D, 3), r)), -1))), 2*a))
        return A, B, C
    def taylor(s, r0, u, v, r1, w, l, typ, N, polar=False):
        """psi, psi' at r0 -> psi, psi' at r1"""
        h = r1 - r0; A, B, C = s.ode(r0, w, l, typ, polar)
        A = [x*h**j for j, x in enumerate(A)]; B = [x*h**(j + 1) for j, x in enumerate(B)]; C = [x*h**(j + 2) for j, x in enumerate(C)]; c = [u, v*h]
        for n in range(N):
            S = 0
            for j in range(1, min(n, len(A) - 1) + 1): S += A[j]*(n - j + 2)*(n - j + 1)*c[n - j + 2]
            for j in range(0, min(n, len(B) - 1) + 1): S += B[j]*(n - j + 1)*c[n - j + 1]
            for j in range(0, min(n, len(C) - 1) + 1): S += C[j]*c[n - j]
            c.append(-S/(A[0]*(n + 2)*(n + 1)))
        return sum(c), sum(k*c[k] for k in range(1, len(c)))/h
    def frobenius(s, r0, rho, x, w, l, typ, N, polar=False):
        """|x|^(-rho) times the solution (r-r0)^rho (1+...) at the horizon r0, and its derivative in r, at r = r0 + x"""
        A, B, C = s.ode(r0, w, l, typ, polar); A = [y*x**j for j, y in enumerate(A[2:])]; B = [y*x**j for j, y in enumerate(B[1:])]; C = [y*x**j for j, y in enumerate(C)]
        J = max(len(A), len(B), len(C)); A += [0]*(J - len(A)); B += [0]*(J - len(B)); C += [0]*(J - len(C)); a = [1]
        for n in range(1, N):
            S = 0
            for j in range(1, min(n, J - 1) + 1): e = n - j + rho; S += (A[j]*e*(e - 1) + B[j]*e + C[j])*a[n - j]
            e = n + rho; a.append(-S/(A[0]*e*(e - 1) + B[0]*e + C[0]))
        return sum(a), sum((j + rho)*a[j] for j in range(N))/x
    def W(s, w, l, typ, polar=False, N=64, step=0.42, scaled=False):
        """psi_+' psi_c - psi_+ psi_c' at the middle, times a factor without zeros or poles, divided by Gamma(1-i omega/k_+) unless scaled. The zeros are the modes.
        Without 'scaled' the solutions are normalised (coefficient 1 of the first term at the horizon, in powers of |r - r_h|)."""
        mid = (s.rp + s.rc)/2; pts = s.roots + ([s.a(l, typ)] if polar else []) + [0]
        near = lambda r: min(abs(r - q) for q in pts if q != r)
        def h(r):
            R = step*near(r)
            if not scaled: return R
            F = abs((r - s.rm)*(r - s.rp)*(s.rc - r)*(r + s.s))/r**2; return min(R, 4*F/(abs(w) + 1e-9), 4*math.sqrt(F)*r/math.sqrt(l*(l + 1)))
        def go(r0, k, sgn):
            x = s.num(step)*near(r0)
            if scaled: x = min(x, x/step*5/(abs(w)/(2*k) + 1e-9))
            u, v = s.frobenius(r0, -1j*w/(2*k), sgn*x, w, l, typ, N, polar); r = r0 + sgn*x
            while (mid - r)*sgn > 0:
                r1 = r + sgn*s.num(h(r)); r1 = mid if (mid - r1)*sgn < 0 else r1; u, v = s.taylor(r, u, v, r1, w, l, typ, N, polar); r = r1
                if scaled: m = max(abs(u), abs(v)); u /= m; v /= m
            return u, v
        u, v = go(s.rp, s.kp, 1); U, V = go(s.rc, s.kc, -1); D = v*U - u*V
        if scaled: return D/math.sqrt((abs(u)**2 + abs(v)**2)*(abs(U)**2 + abs(V)**2))
        return D*mp.rgamma(1 - 1j*mp.mpc(w)/s.kp)
    def top(s, l, typ):
        """approximate mode of the photon sphere: omega^2 = V - i(-V_zz/2)^(1/2) at the maximum of V"""
        r = max((s.rp + (s.rc - s.rp)*i/400 for i in range(1, 400)), key=lambda r: s.V(r, l, typ)); e = (s.rc - s.rp)/1000
        for _ in range(6): p, q, t = [s.V(r + k*e, l, typ) for k in (-1, 0, 1)]; r = r - e*(t - p)/2/(t - 2*q + p)
        f = (r - s.rm)*(r - s.rp)*(s.rc - r)*(r + s.s)/r**2; return mp.sqrt(q - 1j*mp.sqrt(-(t - 2*q + p)/e**2*f*f/2))
    def singular_part(s, g, l, typ, N=130):
        """omega = -ig: the solution smooth across r_+, at the Cauchy horizon: psi = A_r x^(-g/2k_-)(1+..) + A_s x^(g/2k_-)(1+..), x = (r-r_-)/d. Returns A_s/A_r"""
        t = s.d/2; w = -1j*g; k = g/(2*s.km); u, v = s.frobenius(s.rp, -g/(2*s.kp), -t, w, l, typ, N)
        a, b = s.frobenius(s.rm, -k, t, w, l, typ, N); c, e = s.frobenius(s.rm, k, t, w, l, typ, N)
        return mp.re((v*a - u*b)/(u*e - v*c)*mp.mpf(4)**k)

def secant(f, x0, x1, n=40):
    f0, f1 = f(x0), f(x1)
    for _ in range(n):
        if f1 == f0: break
        x2 = x1 - f1*(x1 - x0)/(f1 - f0); x0, f0, x1 = x1, f1, x2; f1 = f(x1)
        if abs(x1 - x0) < mp.mpf(10)**(-18)*abs(x1): break
    return x1

class Report:
    def __init__(s): s.bad = 0
    def check(s, ok, text): s.bad += not ok; print(("ok      " if ok else "FAILED  ") + text, flush=True)
    def end(s): print("RESULT ALL CHECKS PASSED" if not s.bad else "RESULT %d FAILED" % s.bad)
