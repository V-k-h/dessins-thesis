#!/usr/bin/env python3
"""Compute the dessins beta^{-1}([0,1]) shown in the thesis and write TikZ files.

beta = N/D.  From every point over 1 we follow the preimage of the segment
[0,1] down to the points over 0, using Newton's method along
s = cos^2(theta).  Edges running to a vertex at infinity end in an arrow.
Run:  python3 make_figures.py      (needs numpy)
"""
import os
import numpy as np
from numpy.polynomial import polynomial as P

HERE = os.path.dirname(os.path.abspath(__file__))

def poly(*pairs):                       # (coefficient, exponent) pairs
    c = np.zeros(max(e for _, e in pairs) + 1, complex)
    for a, e in pairs:
        c[e] += a
    return c

def power(p, n):
    r = np.array([1 + 0j])
    for _ in range(n):
        r = P.polymul(r, p)
    return r

def trace(fval, white, double, R):
    """fval(z) -> (beta, beta'); returns list of (points, escaped)."""
    out = []
    for w in white:
        h = 1e-4
        if double:                      # beta-1 ~ c (z-w)^2
            c = ((fval(w + h)[0] - 1) + (fval(w - h)[0] - 1)) / (2 * h * h)
            r = 0.02 / np.sqrt(-c)
            starts = [w + r, w - r]
        else:
            starts = [w]
        for z in starts:
            th0 = np.arccos(np.sqrt(min(1, fval(z)[0].real)))
            pts, esc = [w, z], False
            for th in np.linspace(th0, np.pi / 2 - 1e-4, 6000)[1:]:
                s = np.cos(th) ** 2
                for _ in range(4):
                    b, db = fval(z)
                    z = z - (b - s) / db
                if abs(z) > R:
                    esc = True
                    break
                pts.append(z)
            out.append((np.array(pts), esc))
    return out

def rational(N, D):
    dN, dD = P.polyder(N), P.polyder(D)
    def f(z):
        n, d = P.polyval(z, N), P.polyval(z, D)
        return n / d, (P.polyval(z, dN) * d - n * P.polyval(z, dD)) / d ** 2
    return f

def polish(B, zs):
    dB = P.polyder(B)
    for _ in range(20):
        zs = zs - P.polyval(zs, B) / P.polyval(zs, dB)
    return zs

def fmt(z):
    return "(%.4f,%.4f)" % (z.real, z.imag)

def thin(pts, n=16):                    # equally spaced in arc length
    s = np.r_[0, np.cumsum(abs(np.diff(pts)))]
    t = np.linspace(0, s[-1], n)
    return np.interp(t, s, pts.real) + 1j * np.interp(t, s, pts.imag)

def write(name, paths, black, white, scale, extra=()):
    L = ["\\begin{tikzpicture}[scale=%g]" % scale]
    for pts, esc in paths:
        q = thin(pts)
        style = "dessin edge,-{Stealth[length=2.2mm]}" if esc else "dessin edge"
        L.append("\\draw[%s] plot[smooth] coordinates {%s};" % (style, " ".join(map(fmt, q))))
    L += ["\\node[wv] at %s {};" % fmt(w) for w in white]
    L += ["\\node[bv] at %s {};" % fmt(b) for b in black]
    L += list(extra) + ["\\end{tikzpicture}"]
    open(os.path.join(HERE, name + ".tex"), "w").write("\n".join(L) + "\n")
    ends = [min(abs(p[-1] - b) for b in black) for p, e in paths if not e]
    val = [sum(abs(p[-1] - b) < 0.12 for p, e in paths if not e) for b in black]
    print("%-12s edges %3d  escaping %2d  max end gap %.3f  valencies %s"
          % (name, len(paths), sum(e for _, e in paths), max(ends), sorted(val)))

# star and polygon
n = 6
f = rational(poly((1, n)), poly((1, 0)))
W = np.exp(2j * np.pi * np.arange(n) / n)
write("star", trace(f, W, False, 9), [0j], W, 1.7)
f = rational(-power(poly((1, n), (-1, 0)), 2), poly((4, n)))
Wh = W * np.exp(1j * np.pi / n)
write("polygon", trace(f, Wh, True, 9), W, Wh, 1.7)

# tetrahedron, octahedron, icosahedron
f = rational(64 * power(poly((1, 3), (-1, 0)), 3), P.polymul(poly((1, 3)), power(poly((1, 3), (8, 0)), 3)))
B = poly((1, 6), (-20, 3), (-8, 0))
Wt = polish(B, P.polyroots(B))
write("tetrahedron", trace(f, Wt, True, 4.4), np.exp(2j * np.pi * np.arange(3) / 3), Wt[abs(Wt) < 4.4], 0.55)

f = rational(108 * P.polymul(poly((1, 4)), power(poly((1, 4), (-1, 0)), 4)),
             power(poly((1, 8), (14, 4), (1, 0)), 3))
B = poly((1, 12), (-33, 8), (-33, 4), (1, 0))
Wo = polish(B, P.polyroots(B))
write("octahedron", trace(f, Wo, True, 3.3), [0, 1, 1j, -1, -1j], Wo, 0.85)

f5 = poly((1, 10), (-11, 5), (-1, 0))
f = rational(1728 * P.polymul(poly((1, 5)), power(f5, 5)),
             power(poly((1, 20), (228, 15), (494, 10), (-228, 5), (1, 0)), 3))
B = poly((1, 30), (-522, 25), (-10005, 20), (-10005, 10), (522, 5), (1, 0))
Wi = polish(B, P.polyroots(B))
Bi = [0j] + list(polish(f5, P.polyroots(f5)))
write("icosahedron", trace(f, Wi, True, 4.0), Bi, Wi, 1.15)

# the cubic Galois orbit  P_t = z^3 (z-1)^2 (z-t)
for name, t in zip(("treeminus", "treeplus", "treereal"),
                   sorted(P.polyroots([-16, -24, -12, 25]), key=lambda r: (r.real > 0, r.imag))):
    N = P.polymul(P.polymul(poly((1, 3)), power(poly((1, 1), (-1, 0)), 2)), np.array([-t, 1]))
    crit = P.polyroots([3 * t, -(5 * t + 4), 6])
    c = P.polyval(crit, N)
    assert abs(c[0] - c[1]) < 1e-9
    N = N / c[0]
    ones = P.polyroots(P.polysub(N, [1]))
    simple = [w for w in ones if min(abs(w - crit)) > 1e-3]
    assert len(simple) == 2
    f = rational(N, poly((1, 0)))
    paths = trace(f, crit, True, 9) + trace(f, simple, False, 9)
    write(name, paths, [0j, 1 + 0j, t], list(crit) + simple, 2.0,
          ["\\node[lab,below] at (0,-0.08) {$0$};", "\\node[lab,below] at (1,-0.08) {$1$};",
           "\\node[lab,%s] at %s {$t$};" % ("above" if t.imag >= 0 else "below", fmt(t + (0.08j if t.imag >= 0 else -0.08j)))])

# worked example of Chapter 7: beta = -64 z^3 (z-1)/(8z+1)
f = rational(poly((-64, 4), (64, 3)), poly((8, 1), (1, 0)))
Wl = P.polyroots([-1 / 8, -1 / 2, 1])
write("balloon", trace(f, Wl, True, 9), [0j, 1 + 0j], Wl, 4.2,
      ["\\node[cross out,draw,inner sep=1.6pt] at (-0.125,0) {};",
       "\\node[lab,below right] at (0,-0.01) {$0$};", "\\node[lab,below] at (1,-0.03) {$1$};",
       "\\node[lab,left] at (-0.21,0) {$b_-$};", "\\node[lab,below] at (0.683,-0.03) {$b_+$};",
       "\\node[lab] at (-0.45,0.22) {$-\\frac18$};", "\\draw[thin] (-0.38,0.17)--(-0.145,0.02);"])
