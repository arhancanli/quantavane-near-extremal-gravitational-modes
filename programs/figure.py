# Draws Figure 1, the two kinds of paths (standard library only; the same picture as in the companion paper on scalar waves). The picture is TikZ code in ../paper/figure.tex.
# python3 figure.py write   computes the picture and writes the file;   python3 figure.py   computes it again and compares with the file.
import math, re, sys
bad = 0
def check(ok, text):
    global bad
    bad += not ok; print(("ok      " if ok else "FAILED  ") + text)

b0 = .1; t1 = math.tan(b0/2); t2 = math.tan(1.25*b0)
def T(rho, p1):
    """height of the broken path, everything in units of 1/kappa: rho_1 = p1, l_1 = min(p1, 1)"""
    l1 = min(p1, 1); return 0.0 if rho <= p1 else t1*(rho - p1) if rho <= p1 + l1 else t1*l1 + t2*(rho - p1 - l1)
def chi(p, q): return 2*math.atan2(math.cosh(p)*math.sin(q), math.sinh(p)*math.cos(q))                  # minus the argument of 1/sinh^2(p+iq)

out = ["% written by programs/figure.py", r"\begin{tikzpicture}[font=\small]"]; put = out.append
# left: the rotated axis, angle enlarged to 0.35
th = .35; R = 3.0; e = (math.cos(th), math.sin(th))
put(r"\draw[->] (-3.4,0) -- (3.5,0) node[below] {$\re z$};"); put(r"\draw[->] (0,-1.5) -- (0,1.7) node[left] {$\im z$};")
put(r"\draw[very thick] (%.3f,%.3f) -- (%.3f,%.3f);" % (-R*e[0], -R*e[1], R*e[0], R*e[1]))
put(r"\draw (1.5,0) arc (0:%.2f:1.5);" % math.degrees(th)); put(r"\node at (1.75,0.3) {$\theta$};"); put(r"\fill (0,0) circle (1.6pt);")
put(r"\node[anchor=west] at (0.05,-0.3) {maximum of $V$};"); put(r"\node[align=center] at (-2.9,0.5) {event\\horizon};"); put(r"\node[align=center] at (2.6,-1.05) {cosmological\\horizon};")
put(r"\node at (%.3f,%.3f) {$z=se^{i\theta}$};" % (2.0*e[0] - .3, 2.0*e[1] + .45))
# right: the broken path for kappa rho_1 = 1; horizontal unit 1.0 cm, vertical unit 5 cm
p1 = 1.0; ox = 11.0; hx, hy = 1.05, 5.0; P = lambda rho, h: (ox - hx*rho, -hy*h)
put(r"\draw[->] (%.3f,0) -- (%.3f,0) node[below] {$\re\kappa y$};" % (P(6.2, 0)[0], ox + .35)); put(r"\draw[->] (%.3f,-2.7) -- (%.3f,0.7) node[left] {$\im\kappa y$};" % (ox, ox))
pts = [(p1/2, 0.0), (p1, 0.0), (2*p1, T(2*p1, p1)), (5.6, T(5.6, p1))]
put(r"\draw[very thick] %s;" % " -- ".join("(%.3f,%.3f)" % P(*q) for q in pts))
for q in pts[:3]: put(r"\fill (%.3f,%.3f) circle (1.6pt);" % P(*q))
put(r"\node[above] at (%.3f,0) {$\kappa y_b$};" % P(p1/2, 0)[0]); put(r"\node[above left] at (%.3f,0) {$-\kappa\rho_1$};" % (P(p1, 0)[0] + .1))
for n, rho in (("1", .75*p1), ("2", 1.5*p1), ("3", 3.8)): x, y = P(rho, T(rho, p1)); put(r"\node[below] at (%.3f,%.3f) {%s};" % (x + (.15 if n == "3" else 0), y - (.12 if n != "1" else .02), n))
put(r"\node[align=left,anchor=west] at (%.3f,0.35) {to the event horizon};" % P(6.2, 0)[0]); put(r"\end{tikzpicture}")
text = "\n".join(out) + "\n"; path = "../paper/figure.tex"
if sys.argv[1:] == ["write"]: open(path, "w").write(text); print("written: " + path)
old = open(path).read(); num = lambda t: [float(v) for v in re.findall(r"-?\d+\.?\d*", t)]
check(re.sub(r"\d", "0", old) == re.sub(r"\d", "0", text) and max(abs(u - v) for u, v in zip(num(old), num(text))) < .002, "the file figure.tex agrees with the computed picture")
# the two facts about chi that are used on the broken path, on a grid
grid = [(p1, p1 + min(p1, 1)*(1 + .02*j) + .02*j*j) for p1 in (1e-4, .01, .3, .9999, 1.0001, 2., 6.) for j in range(0, 60)]
low = min(chi(rho, T(rho, p)) for p, rho in grid if T(rho, p) <= math.pi/2); check(low >= .05, "segment 3: chi >= 0.05 as long as q <= pi/2 (smallest value found %.5f)" % low)
top = max(chi(p + min(p, 1)*j/50, t1*min(p, 1)*j/50) for p in (1e-4, .01, .3, .9999, 1.0001, 2., 6.) for j in range(51)); check(top <= .14, "segment 2: chi <= 0.14 (largest value found %.5f)" % top)
check((math.pi/2 - t1)/t2 >= 12, "q = pi/2 is reached only for p - p_1 >= 12 (%.3f)" % ((math.pi/2 - t1)/t2))
check(not min(chi(rho, .2*T(rho, p)) for p, rho in grid if T(rho, p) <= math.pi/2) >= .05, "control: with slopes five times smaller the first bound fails")
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT %d FAILED" % bad)
