# The smallest scaling dimensions lambda = 1/2 + sqrt(1/4 + (L+h-+S)/h), L = l(l+1), S = sqrt(h^2+2L(1+h)), h = 1 - 2 Lambda r_0^2, for the extremal holes
# 0 < Lambda M^2 < 2/9 (units Lambda = 3: M = r_0 - 2r_0^3). Formula of Dias, Reall and Santos, (5.19), (5.26), in another notation. Standard library only.
import math
bad = 0
def check(ok, text):
    global bad
    bad += not ok; print(("ok      " if ok else "FAILED  ") + text)
def lam(h, l, t): L = l*(l + 1); S = math.sqrt(h*h + 2*L*(1 + h)); return .5 + math.sqrt(.25 + (L + h + (S if t == '+' else -S))/h)
def r0(q):                                                                           # q = Lambda M^2 = 3M^2, bisection on the increasing function r - 2r^3
    M = math.sqrt(q/3); a, b = 0.0, 1/math.sqrt(6)
    for _ in range(200):
        c = (a + b)/2
        if c - 2*c**3 < M: a = c
        else: b = c
    return (a + b)/2
print("Lambda M^2   r_+/r_c     h     lambda(2,-) lambda(1,+) lambda(3,-) lambda(2,+)")
for q in (.005, .02, .05, .1, .15, .2, .22, .222):
    r = r0(q); h = 1 - 6*r*r; rc = -r + math.sqrt(1 - 2*r*r)
    print("%.3f        %.4f    %.4f  %9.4f  %9.4f  %9.4f  %9.4f" % (q, r/rc, h, lam(h, 2, '-'), lam(h, 1, '+'), lam(h, 3, '-'), lam(h, 2, '+')))
grid = [2/9*(i + .5)/2000 for i in range(2000)]; H = [1 - 6*r0(q)**2 for q in grid]
check(all(lam(h, 2, '-') > 2 for h in H), "lambda(2,-) > 2 at 2000 values of Lambda M^2 between 0 and 2/9 (smallest value %.6f)" % min(lam(h, 2, '-') for h in H))
check(all(lam(a, 2, '-') < lam(b, 2, '-') for a, b in zip(H, H[1:])), "lambda(2,-) increases with Lambda M^2")
check(all(lam(h, 2, '-') < min(lam(h, l, t) for l in range(1, 40) for t in '+-' if (l, t) not in ((1, '-'), (2, '-'))) for h in H[::20]), "lambda(2,-) is the smallest of all numbers with l < 40")
check(all(abs(lam(1, l, '-') - l) < 1e-12 and abs(lam(1, l, '+') - l - 2) < 1e-12 for l in range(2, 40)), "Lambda = 0: lambda = l and l + 2")
q = 1e-5; check(abs((lam(1 - 6*r0(q)**2, 2, '-') - 2)/q - 1.6) < 1e-3, "lambda(2,-) = 2 + (8/5) Lambda M^2 + ... (coefficient found %.5f)" % ((lam(1 - 6*r0(q)**2, 2, '-') - 2)/q))
h = 1e-8; check(abs(lam(h, 2, '-')*math.sqrt(h) - math.sqrt(6 - 2*math.sqrt(3))) < 1e-3, "h -> 0: lambda(2,-) = ((6-2 sqrt 3)/h)^(1/2) (1+o(1))")
check(not all(lam(h, 1, '-') > 2 for h in H), "control: the branch l = 1, q = 6M would give lambda = 1 (%.4f), it does not belong to a field" % lam(H[1000], 1, '-'))
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT %d FAILED" % bad)
