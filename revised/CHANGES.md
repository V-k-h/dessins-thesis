# Changes from the 2006/2010 text

## Mathematical corrections (old numbering)
- 2.2(4): the bound [C^V:C^U] <= [U:V] holds for every U; proofs of all four facts added.
- 2.3(1): Riemann-Hurwitz read 2(g-2)=...; now 2g_X-2 = d(2g_Y-2) + sum(e_P-1).
- 2.4.1: the proof assumed that a finite triangle group acts on P^1; this is now proved. Delta(2,3,4) is S_4 and Delta(2,3,5) is A_5 (they were listed as A_5 and S_5).
- 3.1.2 cor.: "defined over C" -> "defined over Qbar".
- 3.1.3 lemma: the polynomial q is now shown to be in Q[z]; the proof of 6.2.1 needs this.
- 4.2: polygon has type (2,2,n), not (2,n,n). Icosahedron: missing factor 1728, and -228x^15 should be -228x^5.
- 5.2.1 theorem: arbitrary finite-index subgroups of C_2^+ correspond to PRE-CLEAN dessins; clean dessins correspond to the torsion-free ones.
- 5.2.1 diagram: vertices and open cells were interchanged.
- 5.3.1: phi maps to the quotient of pi_1 by l_1^2; full proof given.
- 5.1: "invariant under conjugation" was not correct for the generators of Gamma; replaced by a proof via Gamma(2) in PSL_2(Z).
- 6.1: action of SL_2(Z), sign in the Weierstrass equation, Delta = -64 (not -16) for y^2=x^3+x; sign problem in Case III of the j-invariant theorem.
- 6.2.1: "alpha=1" -> "a=1"; choice of f made precise.
- 6.2.1 remark: the field of definition in genus 1 is not always Q(j); the moduli field only contains Q(j).
- 7.1: sides of polygons must be glued with opposite orientation.
- 7.2.1: A-B=B^2 -> A-C = const*B^2. The derivative condition is replaced by Euler's formula, which implies it.
- 7.3: Euler's formula was 2e=sum u+sum v-2; correct is e+2=sum u+sum v. Normalisation simplified. Degenerate solutions must be excluded, otherwise (i) and (iii) can fail. (i) had A/B for A/C.

## Additions
- Uniqueness of models over Qbar (3.4.5); derivation of the cubic 25t^3-12t^2-24t-16 (4.3) and its Galois orbit (6.1.3); Galois invariants (6.1.1).
- Worked examples: genus 1, beta=x^2 on y^2=x^3-x (7.1.1); algorithm of 7.3 (7.3.3).
- All figures redrawn; those of Belyi functions are computed preimages (figures/make_figures.py).
- References to Belyi, Schneps and Couveignes-Granboulan; explicit statement of sources in the Introduction.

Build: latexmk -pdf main.tex
