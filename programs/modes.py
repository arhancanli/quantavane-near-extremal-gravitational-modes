# Numerical illustration of the theorems on the coupled modes. gamma = -Im omega; units Lambda = 3; d = r_+ - r_-.
# Each part contains a control: a wrong statement that the program must reject.
import mpmath as mp
from hole import Hole, lam, secant, Report
T = Report(); mpf = mp.mpf; st = lambda x, n=7: mp.nstr(x, n)

print("1. Comparison with printed values: Dias, Reall, Santos, arXiv:1808.02895, Table 1, r_+/r_c = 0.2, Q/Q_ext = 0.98; the numbers are omega r_c")
Q2 = lambda v: v*(v + mpf(6)/5)/(v*v + mpf(6)/5*v + mpf(31)/25)/5                       # r_c = 1, v = r_-, r_+ = 0.2
mp.mp.dps = 50; v = mp.findroot(lambda v: Q2(v) - mpf('0.9604')*Q2(mpf(1)/5), mpf('0.16')); sc = 1/mp.sqrt(v*v + mpf(6)/5*v + mpf(31)/25); b = Hole(sc/5, sc/5 - v*sc); mp.mp.dps = 24
T.check(abs(b.km*b.rc - mpf('0.098005')) < 1e-6, "kappa_- r_c: printed 0.098005, found %s" % st(b.km*b.rc))
table = ((1, '+', -.294455j, 1.90727 - .34830j, -1.62849j), (2, '+', -.397250j, 3.10274 - .35888j, -2.44384j), (2, '-', -.200374j, 1.85991 - .36246j, -2.49383j),
         (3, '+', -.499491j, 4.24555 - .36316j, -3.25871j), (3, '-', -.303216j, 3.05802 - .36729j, -3.28702j), (4, '+', -.601530j, 5.36805 - .36530j, -4.07350j), (4, '-', -.405476j, 4.20146 - .36923j, -4.09286j))
for l, t, *vals in table:
    out = []
    for x, N, dps in zip(vals, (64, 64, 150), (24, 24, 50)):                                            # the third solution is recessive by many orders: more digits
        with mp.workdps(dps): z = secant(lambda o: b.W(o/b.rc, l, t, N=N), mp.mpc(x)*mpf('1.0002'), mp.mpc(x)*mpf('0.9998'), 12); out.append((abs(z - x), z))
    T.check(all(e < 1.1e-5 for e, _ in out), "l = %d, Phi_%s: near-extremal %s, photon sphere %s, de Sitter %s" % (l, t, st(out[0][1], 7), st(out[1][1], 7), st(out[2][1], 7)))
g = b.rate(2, '-'); print("   the corrected formula gives %s for the slowest mode (printed: mode 0.200374, formula for the near-horizon region 0.191033)" % st(g*b.rc, 6))
T.check(abs(g*b.rc - mpf('0.200374')) < abs(mpf('0.191033') - mpf('0.200374')), "the corrected formula is closer to the mode")

print("2. The first correction: gamma = (lambda(h') + n) 2 kappa_+ kappa_-/(kappa_+ + kappa_-) (1 + O(d^2)), h' = 1 - 6r'^2, r' = (r_+ + r_-)/2")
for rp in ('0.15', '0.3', '0.38'):
    for l, t, n in ((2, '-', 0), (1, '+', 0), (3, '-', 0), (2, '-', 1)):
        dev = []; raw = []; q = []
        for d in ('0.01', '0.005', '0.0025'):
            b = Hole(rp, d); F = b.rate(l, t, n)/b.km; x = secant(lambda y: b.W(-1j*y*b.km, l, t), F*(1 + 15*b.d**2), F*(1 + 30*b.d**2)); q.append(mp.re(x))
            dev.append(mp.re(x) - F); raw.append(mp.re(x) - lam(1 - 6*mpf(rp)**2, l, t, n)); im = abs(mp.im(x))
        T.check(all(3 < dev[i]/dev[i + 1] < 5 for i in (0, 1)) and im < 1e-12, "r_+ = %s, l = %d, Phi_%s, n = %d, lambda + n = %s: gamma/kappa_- = %s, %s, %s; distance from the formula %s, %s, %s"
                % (rp, l, t, n, st(lam(1 - 6*mpf(rp)**2, l, t, n), 6), st(q[0], 7), st(q[1], 7), st(q[2], 7), *[st(x, 3) for x in dev]))
T.check(not 3 < raw[1]/raw[2] < 5, "control: the distance from lambda + n itself is of order d, not d^2 (quotient %s)" % st(raw[1]/raw[2], 4))

print("3. The polar equations, integrated independently: the normalised Wronskians of the axial and the polar equation are the same function of omega")
for l, t in ((1, '+'), (2, '+'), (2, '-')):
    b = Hole('0.3', '0.02'); x = b.rate(l, t); e = max(abs(b.W(o, l, t, True)/b.W(o, l, t) - 1) for o in (mp.mpc(1, -.1), mp.mpc(.3, .2), mp.mpc(0, -.9)*x, mp.mpc(.1, -1.7)*x))
    z = secant(lambda o: b.W(o, l, t, True), -1j*x*mpf('1.01'), -1j*x*mpf('1.02')); s = b.top(l, t); y = secant(lambda o: b.W(o, l, t, True), s, s*mpf('1.001'))
    T.check(e < 1e-12 and abs(b.W(z, l, t)/b.W(z*mpf('1.001'), l, t)) < 1e-10 and abs(y - s) < .1*abs(s), "r_+ = 0.3, d = 0.02, l = %d, Phi_%s: largest relative difference at four frequencies %s; polar modes omega/kappa_- = %s, %s" % (l, t, st(e, 2), st(z/b.km, 9), st(y/b.km, 9)))
e = abs(b.W(mp.mpc(1, -.1), 2, '-', True)/b.W(mp.mpc(1, -.1), 2, '+') - 1); T.check(e > 1e-3, "control: the Wronskians of Phi_- and Phi_+ differ (%s)" % st(e, 3))

print("4. The part of the mode that is not smooth at the Cauchy horizon: psi = A_r x^(-gamma/2k_-)(1+..) + A_s x^(gamma/2k_-)(1+..), x = (r-r_-)/d")
for rp, l, t in (('0.3', 2, '-'), ('0.15', 2, '-'), ('0.3', 1, '+')):
    out = []; e = 2*lam(1 - 6*mpf(rp)**2, l, t) - 1
    for d in ('0.01', '0.005', '0.0025'):
        b = Hole(rp, d); F = b.rate(l, t); x = mp.re(1j*secant(lambda o: b.W(o, l, t), -1j*F*(1 + 15*b.d**2), -1j*F*(1 + 30*b.d**2))); out.append(b.singular_part(x, l, t))
    T.check(all(abs(y) < mpf(z)**(e - 1) for y, z in zip(out, ('0.01', '0.005', '0.0025'))), "r_+ = %s, l = %d, Phi_%s, 2 lambda - 1 = %s: A_s/A_r = %s, %s, %s" % (rp, l, t, st(e, 5), *[st(y, 3) for y in out]))
y = b.singular_part(x*mpf('1.02'), l, t); T.check(abs(y) > 1e-4, "control: for a rate that is 2 percent larger and not a mode the coefficient is not small (%s)" % st(y, 3))
T.end()
