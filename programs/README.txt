Programs for "Slowly decaying gravitational and electromagnetic modes of near-extremal Reissner-Nordstroem-de Sitter black holes".

Python 3.9 or newer. identities.py, table.py and figure.py need only the standard library; modes.py, count.py and paths.py use hole.py, which needs
mpmath (tested with 1.4.1). Each program prints its checks, contains wrong statements that it must reject (controls), and ends with one line
"RESULT ALL CHECKS PASSED". run_and_check.sh is used by the workflow. Units: Lambda = 3. A black hole is given by r_+ and d = r_+ - r_-.
The proofs in the paper do not depend on these programs, except for the comparison of the polar potentials with Kodama and Ishibashi (identities.py).

identities.py        Exact arithmetic with polynomials and quotients of polynomials. The axial potential in the form W^2-W_z-c^2; the polar potentials of
                     Kodama and Ishibashi, (5.60)-(5.63) for n = 2, in the form W^2+W_z-c^2; l = 1, axial and polar; the values at an extremal horizon.
table.py             The numbers lambda of Dias, Reall and Santos for several values of Lambda M^2, and the statements on the smallest one.
modes.py             Modes from power series at the horizons. (1) The 21 frequencies printed by Dias, Reall and Santos (arXiv:1808.02895, Table 1).
                     (2) The formula for the first correction. (3) The polar equations integrated independently. (4) The part of a mode that is not
                     smooth at the Cauchy horizon. About one minute and a half.
count.py             Counts the zeros of the Wronskian in boxes from the change of its argument along the boundary. About one minute.
paths.py             The condition K(P+eta') > (|eta|+|beta'|/2)^2 on the rotated path and on the broken path at the event horizon, for 15 choices.
figure.py [write]    Draws Figure 1. With "write" it writes ../paper/figure.tex, without it compares with this file. It also checks two bounds for the
                     angle chi on the broken path.
hole.py              Common parts: the black hole, the equations, power series, Wronskian.
All numbers of modes.py, count.py and paths.py are floating point numbers without error bounds.
