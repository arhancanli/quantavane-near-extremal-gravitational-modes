# Slowly decaying gravitational and electromagnetic modes of near-extremal Reissner-Nordström-de Sitter black holes

**Arhan Canli** (Quantavane). Preprint, version 1.0, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

**Credit.** This work proves a prediction of Óscar J. C. Dias, Harvey S. Reall and Jorge E. Santos, *Strong cosmic censorship: taking the rough with the smooth* ([arXiv:1808.02895](https://arxiv.org/abs/1808.02895), 2018). They derived the frequencies of the slowly decaying modes from the geometry near the horizon and concluded, with numerical calculations, that close to extremality these are the slowest modes. The numbers λ below and the conclusion α/κ₋ > 2 near extremality are theirs. What is added here is a proof that there are no other slowly decaying modes, and what follows from it.

A charged black hole has a second horizon inside, the Cauchy horizon, beyond which the past no longer determines what happens. Strong cosmic censorship says that small generic disturbances destroy it. In a universe with a positive cosmological constant Λ disturbances outside the black hole die out exponentially fast. If they die out fast enough, too little reaches the inside. The rate is given by the quasinormal modes, the damped oscillations of the black hole. This paper treats the coupled gravitational and electromagnetic modes for black holes whose charge is close to the largest possible value, where the surface gravity κ₋ of the Cauchy horizon tends to zero. Our companion paper treats scalar waves ([quantavane-near-extremal-censorship](https://github.com/arhancanli/quantavane-near-extremal-censorship)).

## Results
Black hole with mass M, charge Q and horizons r₋ < r₊ < r_c, perturbed by the linearised Einstein-Maxwell equations. A mode is a complex frequency ω; it decays at the rate −Im ω. α is the smallest decay rate. There are two fields, Φ₋ (gravitational for Q = 0, ℓ ≥ 2) and Φ₊ (electromagnetic for Q = 0, ℓ ≥ 1), each for both parities.

**Theorem 1.** For every C there is N such that, close to extremality, every mode with −Im ω ≤ C κ₋ satisfies |Re ω| ≤ N κ₋. This holds for all angular momenta together, both fields and both parities, uniformly as long as ΛM² stays away from 0 and 2/9.

**Theorem 2.** Fix Λ and M with 0 < ΛM² < 2/9, and let |Q| increase to its extremal value. Divided by κ₋, the modes with −Im ω < C κ₋ converge to the numbers −i(λ + n), n = 0, 1, 2, ..., where λ runs through the scaling dimensions of the fields in the region near the horizon (C itself must not be one of these numbers). Close to extremality they are purely imaginary.

**Corollary 3.** The smallest of these numbers, λ\* = λ(ℓ = 2, Φ₋), is larger than 2 for every ΛM² between 0 and 2/9, and α/κ₋ → λ\*.

**Theorem 4.** The first correction: with d = r₊ − r₋, α/κ₋ = λ\*(1 − (d/2)[2/r₀ + 1/(r_c − r₀) − 1/(3r₀ + r_c)] + O(d²)), where r₀ is the radius of the double horizon. For small Λ, Z. Stuchlík and A. Zhidenko ([arXiv:2506.09829](https://arxiv.org/abs/2506.09829)) had found this correction numerically.

**Theorems 5 and 6.** Let k be an integer below λ\*, for example k = 2. Close enough to extremality and for smooth initial data:
- finite sums of master fields, and axial perturbations of the metric with finitely many angular momenta in a suitable gauge, are k times continuously differentiable up to the Cauchy horizon (Theorem 5, elementary proof);
- the same is true for every solution of the linearised Einstein-Maxwell equations, with all angular momenta and both parities, after subtraction of a linearised Kerr-Newman-de Sitter solution, in one gauge (Theorem 6). This proof uses published theorems of Hintz, Hintz and Vasy, and Dyatlov on the exterior of the black hole.

## What it means
"In one gauge" means: there is a choice of coordinates in which the perturbation has this regularity. The transformation that leads to it may be singular at the Cauchy horizon. The statement is about late times, away from the bifurcation sphere. So at the linear level even the C² form of strong cosmic censorship fails for these black holes and smooth data, as Dias, Reall and Santos found.

## Limits
- Linearised equations on a fixed black hole without rotation. Nothing is said about the nonlinear equations, rotation, charged matter or higher dimensions. For the nonlinear equations see the preprint of I. D'Ambrosio below.
- Smooth data only. For data that are not smooth the conclusion is different; see Dias, Reall and Santos, and for scalar waves Dafermos and Shlapentokh-Rothman ([arXiv:1805.08764](https://arxiv.org/abs/1805.08764)).
- How close to the extremal value the charge has to be is not known explicitly. It has to be closer and closer as ΛM² tends to 0, and we do not study the limit 2/9, where the three horizons meet.
- We do not show that the regularity is optimal. Dias, Reall and Santos also state that the C^r form of the conjecture is respected if α/κ₋ < r. This is not proved here.
- We have not found an earlier proof. The search was limited; it is described in Section 1.4 of the paper. We make no claim of priority.

## Earlier work
See the top of this page and Section 1.4 of the paper. F. Mellor and I. Moss (Phys. Rev. D 41 (1990) 403; Class. Quantum Grav. 9 (1992) L43) studied these waves at the Cauchy horizon already in 1990 and 1992, numerically. The equations are due to Zerilli, Moncrief, Chandrasekhar, Mellor and Moss, and in the form used here to Kodama and Ishibashi ([arXiv:hep-th/0308128](https://arxiv.org/abs/hep-th/0308128)). P. Hintz ([arXiv:1612.04489](https://arxiv.org/abs/1612.04489)) proved that there are no growing modes, and nonlinear stability of the slowly rotating charged black holes. For scalar waves P. Hintz ([arXiv:2504.01734](https://arxiv.org/abs/2504.01734)) determined all modes of size κ₋. M. Perreault ([record](https://doi.org/10.5281/zenodo.25643737), 26 December 2026, version 1.1 of 29 December) proved, with computer assistance, that the coupled modes with ℓ ≥ 2 decay faster than (3/5) κ₋ for all black holes in an explicit box close to extremality, and that slow modes exist in two other boxes. That result holds for explicit black holes; ours holds in the limit of extremal charge, without an explicit distance. Neither contains the other.

I. D'Ambrosio ([record](https://doi.org/10.5281/zenodo.25663791), 26 December 2026) gives a proof that strong cosmic censorship fails for the full nonlinear Einstein-Maxwell equations and an open set of smooth data. The data are close to a black hole whose three horizons nearly coincide, so ΛM² is close to 2/9. Our theorems concern the linearised equations. They hold in the limit of extremal charge for every fixed ΛM² between 0 and 2/9, and determine the slow modes. Neither contains the other. D. Coates ([record](https://doi.org/10.5281/zenodo.20788538), June 2026, and [record](https://doi.org/10.5281/zenodo.24734159), December 2026) studied the coupled modes in the limit of three equal horizons.

## Programs
The proofs do not depend on a computer, except that the agreement of our form of the polar potentials with the formula printed by Kodama and Ishibashi was checked by a program. Details are in `programs/README.txt`.

| Program | What it does |
|---|---|
| `identities.py` | exact check of the algebraic identities, with integers and fractions |
| `table.py` | the numbers λ for several values of ΛM² |
| `modes.py` | computed modes compared with the table of Dias, Reall and Santos and with Theorem 4; polar and axial modes agree |
| `count.py` | counts modes in boxes, for comparison with Theorem 2 |
| `paths.py` | the inequalities of the proof along the two kinds of paths |
| `figure.py` | draws Figure 1 |

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
