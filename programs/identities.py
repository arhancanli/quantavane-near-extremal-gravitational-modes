# The algebraic identities of the paper, checked exactly as identities between rational functions (integers and fractions only, standard library).
# A polynomial is a dictionary {exponents: coefficient}; an identity of fractions is checked after multiplication with the denominators.
from fractions import Fraction as Fr
VARS = ('r', 'L', 'M', 'a', 'x', 'p', 'e'); N = len(VARS)
class P:                                                                             # polynomial with rational coefficients in the variables VARS
    def __init__(s, t=None): s.t = {k: v for k, v in (t or {}).items() if v != 0}
    def __add__(s, o):
        if isinstance(o, R): return NotImplemented
        o = c(o); t = dict(s.t)
        for k, v in o.t.items(): t[k] = t.get(k, 0) + v
        return P(t)
    def __mul__(s, o):
        if isinstance(o, R): return NotImplemented
        o = c(o); t = {}
        for k, v in s.t.items():
            for l, w in o.t.items(): m = tuple(i + j for i, j in zip(k, l)); t[m] = t.get(m, 0) + v*w
        return P(t)
    __radd__ = __add__; __rmul__ = __mul__
    def __neg__(s): return s*-1
    def __sub__(s, o): return s + c(o)*-1
    def __rsub__(s, o): return c(o) - s
    def __pow__(s, n):
        q = c(1)
        for _ in range(n): q = q*s
        return q
    def d(s, i=0):                                                                   # derivative in the variable number i
        t = {}
        for k, v in s.t.items():
            if k[i]: m = list(k); m[i] -= 1; t[tuple(m)] = v*k[i]
        return P(t)
def c(v): return v if isinstance(v, P) else P({(0,)*N: Fr(v)})
r, L, M, a, x, p, e = [P({tuple(int(i == j) for j in range(N)): Fr(1)}) for i in range(N)]
class R:                                                                             # quotient of two polynomials
    def __init__(s, n, d=1): s.n, s.d = c(n), c(d)
    def __add__(s, o): o = q(o); return R(s.n*o.d + o.n*s.d, s.d*o.d)
    def __mul__(s, o): o = q(o); return R(s.n*o.n, s.d*o.d)
    def __sub__(s, o): return s + q(o)*-1
    def __truediv__(s, o): o = q(o); return R(s.n*o.d, s.d*o.n)
    __radd__ = __add__; __rmul__ = __mul__
    def diff(s): return R(s.n.d()*s.d - s.n*s.d.d(), s.d*s.d)
    def __eq__(s, o): o = q(o); return not (s.n*o.d - o.n*s.d).t
def q(v): return v if isinstance(v, R) else R(v)
bad = 0
def check(ok, text):
    global bad
    bad += not ok; print(("ok      " if ok else "FAILED  ") + text)

# x stands for Lambda/3. The relation (L-2)a^2 + 6Ma = 4Q^2 is used to eliminate Q^2, so L, M, a, r, Lambda are free: every case of the paper is included.
Q2 = ((L - 2)*a**2 + 6*M*a)*Fr(1, 4)
f = R(1) - R(2*M, r) + R(Q2, r*r) - R(x*r*r)
F = f/(r*r); qq = (L - 2)*a*-1                                                       # q = -(L-2)a
axial = F*(R(L) - R(qq, r) + R(4*Q2, r*r))
W = R(-1)*f*a/(r*(r - a)) - R(L, 2*a); C2 = R(L*L, 4*a*a); Wz = f*W.diff()
check(W*W - Wz - C2 == axial, "V_axial = W^2 - W_z - L^2/(4a^2), for all r, L, M, Lambda and both roots a")
check(not W*W + Wz - C2 == axial, "control: with the other sign of W_z the identity is false")
check(not W*W - Wz - C2 == F*(R(L) + R(qq, r) + R(4*Q2, r*r)), "control: with -q in place of q the identity is false")
check(2*f - r*f.diff() == R(2) - R(6*M, r) + R(4*Q2, r*r), "2f - r f' = 2 - 6M/r + 4Q^2/r^2 (Lambda drops out)")
A = R(1, r)                                                                # l = 1: the function 1/r (rotation) solves the equation with q = 0 with a static source
check(f*(f*A.diff()).diff() - F*(R(2) + R(4*Q2, r*r))*A == R(-6)*M*f/(r**4), "l = 1, q = 0: f(f A')' - V A = -6M f/r^4 for A = 1/r")
check(f*(f*A.diff()).diff() - F*(R(2) - R(6*M, r) + R(4*Q2, r*r))*A == R(0), "l = 1, q = 6M: the same function solves the equation without source")

# The polar potentials of Kodama and Ishibashi, hep-th/0308128, (5.60)-(5.63), for n = 2, K = 1. There lambda = Lambda/3, m = L-2, Q^2 = 9M^2 e(1+me), e = delta.
m = L - 2; Q2k = 9*M*M*e*(1 + m*e); fk = R(1) - R(2*M, r) + R(Q2k, r*r) - R(x*r*r); X = R(2*M, r); Y = R(x*r*r); n = 2
one = 1 + m*e; X2, X3, X4 = X*X, X*X*X, X*X*X*X
Up = Y*X2*(-4*n**3*(n + 2)*(n + 1)**2)*(e*e) - X4*(n**3*(3*n - 2)*(n + 1)**4)*(e**3*one) + X3*(4*n*n*(n + 1)**2)*(e*e*((n + 1)*(3*n - 2)*m*e + 4*n*n + n - 2)) \
    + X2*(4*(n + 1))*(e*(-7*n**3 + 7*n*n - 14*n + 8)) + X*((16*(n + 1))*(-4*m)*e) + R(64*m + 16*n*(n + 2))
Um = Y*X2*(-4*n**3*(n + 2)*(n + 1)**2)*(one*one) - X4*(n**3*(3*n - 2)*(n + 1)**4)*(e*one**3) - X3*(4*n*n*(n + 1)**2)*(one*one*((n + 1)*(3*n - 2)*m*e - n*n)) \
    + X2*(4*(n + 1))*(one*(4*n*(2*n*n - 3*n + 4)*m)) - X*(16*m*((n + 1)*m*(-4*m)*e + 3*n*(n - 4)*m)) + R(64*m**3 + 16*n*(n + 2)*m*m)
Hp = R(1) - X*(3*e); Hm = R(m) + X*(3*one)
for name, U, H, a_ in (("+", Up, Hp, 6*M*e), ("-", Um, Hm, None)):
    if a_ is not None: G = fk*a_/(r*(r - a_)); W_ = R(-1)*G - R(L, 2*a_); C_ = R(L*L, 4*a_*a_)
    else: al = R(-6*M*one, m); W_ = R(-1)*fk*al/(R(r)*(R(r) - al)) - R(L)/(al*2); C_ = R(L*L)/(al*al*4)
    V = fk*U/(R(64*r*r)*H*H); P_ = W_*W_ + fk*W_.diff() - C_
    check(V == P_, "the polar potential V_S%s of Kodama and Ishibashi equals W^2 + W_z - L^2/(4a^2)" % name)
    if name == '-': check(not V*Fr(1) == W_*W_ - fk*W_.diff() - C_, "control: it is not the axial potential")
check(not (4*Q2k - m*(6*M*e)**2 - 36*M*M*e).t, "a = 6M delta is a root of (L-2)a^2 + 6Ma - 4Q^2")

# l = 1, polar, trace-free gauge (Hintz, arXiv:1612.04489, Section 5.3), image of a gauge function r*phi with Box phi = 0; k^2 = 2 and all fields are multiplied by k.
# The letters p and e stand for phi and phi'. Z/(i sigma) = 2f r^2 phi' + 2f r phi - f' r^2 phi, X + Y = 4J = 4 phi + 4 r f phi', H = 6M/r - 4Q^2/r^2.
fp = f.diff(); Z_ = 2*f*(r*r)*e + 2*f*r*p - fp*(r*r)*p; XY = R(4*p) + 4*f*r*e; H1 = R(6*M, r) - R(4*Q2, r*r); Ph = (2*Z_ - r*XY)/H1; Ac = -1*R(p)     # Ac times Q is the field A
check(Ph == R(-2*r*p), "l = 1, polar: Phi = -(2/k) r phi")
check(2*f*e*R(1, r) - R(2, r*r)*Ac - R(2, r*r)*(XY*Fr(1, 4)) == R(0), "l = 1, polar: A = -(Q/k) phi solves (5.36) there, where Box^ phi = -(2/r) f phi'")
check(Ac - R(1, 2*r)*Ph == R(0), "l = 1, polar: Psi_+ = A - (Q/2r) Phi = 0 on pure gauge solutions")
check((R(1) - R(2*Q2, 3*M*r))*Ph + R(4*Q2, 3*M)*Ac == R(-2*r*p), "l = 1, polar: Psi_- = -(2/k) r phi on pure gauge solutions")
check(not Ac + R(1, 2*r)*Ph == R(0), "control: with the other sign Psi_+ would not vanish")

# Extremal holes, Lambda = 3, r_0^2 = p, h = 1-6p, M/r_0 = 1-2p, Q^2/r_0^2 = 1-3p: the value of B = L - q/r + 4Q^2/r^2 at the horizon is L + h -+ S
h = 1 - 6*p
check(not (9*(1 - 2*p)**2 + 4*(1 - 3*p)*(L - 2) - (h*h + 2*L*(1 + h))).t, "S^2 = 9(1-2p)^2 + 4(1-3p)(L-2) = h^2 + 2L(1+h)")
check(not (4*(1 - 3*p) - 3*(1 - 2*p) - h).t, "4(1-3p) - 3(1-2p) = h")
check(not ((h + L)**2 - (h*h + 2*L*(1 + h)) - L*(L - 2)).t, "(h+L)^2 - S^2 = L(L-2), the form of Dias, Reall and Santos, (5.19)")
hh = p                                                                               # for the last identities the letter p stands for h itself
check(not (hh*hh + 12*(1 + hh) - (2 + 3*hh)**2 - 8*(1 - hh*hh)).t, "L = 6: S^2 - (2+3h)^2 = 8(1-h^2)")
check(not ((hh*hh + 4*(1 + hh)) - (hh + 2)**2).t, "L = 2: S = h + 2")
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT %d FAILED" % bad)
