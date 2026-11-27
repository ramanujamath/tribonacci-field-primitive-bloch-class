"""Shared helpers (Python standard library only).

* exact arithmetic in a number field Q[x]/(f) with Fraction coefficients
  (multiplication, inversion via the extended Euclidean algorithm);
* the Bloch-Wigner dilogarithm D(z) for complex z (double precision);
* small utilities (primes, Legendre symbols).
"""

import cmath
import math
import sys
from fractions import Fraction

_results = {"pass": 0, "fail": 0}


def check(cond, msg):
    if cond:
        _results["pass"] += 1
        print("  [ok]  " + msg)
    else:
        _results["fail"] += 1
        print("  [FAIL] " + msg)


def finish(name):
    p, f = _results["pass"], _results["fail"]
    print(f"{name}: {p} passed, {f} failed")
    sys.exit(0 if f == 0 else 1)


# ----------------------------------------------------------------------
# polynomials over Q (lists of Fractions, index = degree)
# ----------------------------------------------------------------------

def ptrim(a):
    a = [Fraction(x) for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def padd(a, b):
    n = max(len(a), len(b))
    return ptrim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def psub(a, b):
    return padd(a, [-x for x in b])


def pmul(a, b):
    c = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                c[i + j] += x * y
    return ptrim(c)


def pdivmod(a, b):
    a = ptrim(a)
    b = ptrim(b)
    q = [Fraction(0)] * max(1, len(a) - len(b) + 1)
    r = a[:]
    while len(r) >= len(b) and any(r):
        k = len(r) - len(b)
        t = r[-1] / b[-1]
        q[k] = t
        for i, y in enumerate(b):
            r[i + k] -= t * y
        r = ptrim(r[:-1]) if len(r) > 1 else [Fraction(0)]
        if len(r) < len(b):
            break
    return ptrim(q), ptrim(r)


def peval(a, x):
    s = 0
    for c in reversed(a):
        s = s * x + c
    return s


class NF:
    """number field Q[x]/(f), f monic irreducible over Q."""

    def __init__(self, f):
        self.f = ptrim(f)
        self.n = len(self.f) - 1

    def red(self, a):
        return pdivmod(a, self.f)[1] + [Fraction(0)] * 0

    def __call__(self, coeffs):
        return E(self, self.red(ptrim(coeffs)))

    def gen(self):
        return self([0, 1])


class E:
    def __init__(self, F, c):
        self.F = F
        self.c = ptrim(c)

    def _co(self, o):
        return o if isinstance(o, E) else E(self.F, [Fraction(o)])

    def __add__(self, o):
        return E(self.F, padd(self.c, self._co(o).c))

    __radd__ = __add__

    def __sub__(self, o):
        return E(self.F, psub(self.c, self._co(o).c))

    def __rsub__(self, o):
        return self._co(o) - self

    def __neg__(self):
        return E(self.F, [-x for x in self.c])

    def __mul__(self, o):
        return E(self.F, self.F.red(pmul(self.c, self._co(o).c)))

    __rmul__ = __mul__

    def inv(self):
        # extended Euclid: s*a + t*f = 1
        a, b = self.c, self.F.f
        s0, s1 = [Fraction(1)], [Fraction(0)]
        while any(b) and not (len(b) == 1 and b[0] == 0):
            q, r = pdivmod(a, b)
            a, b = b, r
            s0, s1 = s1, psub(s0, pmul(q, s1))
            if len(b) == 1 and b[0] == 0:
                break
        # a is a nonzero constant gcd
        assert len(a) == 1 and a[0] != 0, "not invertible"
        return E(self.F, self.F.red([x / a[0] for x in s0]))

    def __truediv__(self, o):
        return self * self._co(o).inv()

    def __rtruediv__(self, o):
        return self._co(o) * self.inv()

    def __pow__(self, k):
        if k < 0:
            return self.inv() ** (-k)
        r = E(self.F, [Fraction(1)])
        b = self
        while k:
            if k & 1:
                r = r * b
            b = b * b
            k >>= 1
        return r

    def __eq__(self, o):
        return ptrim(self.c) == ptrim(self._co(o).c)

    def is_zero(self):
        return all(x == 0 for x in self.c)

    def value(self, root):
        return peval([float(x) for x in self.c], root) if not isinstance(root, complex) else \
            sum(complex(float(x)) * root ** i for i, x in enumerate(self.c))

    def __repr__(self):
        return "E(" + ", ".join(str(x) for x in self.c) + ")"


def poly_roots_complex(f, iters=500):
    """all complex roots of a polynomial (Durand-Kerner), f as list of Fractions/ints."""
    f = [complex(float(x)) for x in ptrim(f)]
    n = len(f) - 1
    lead = f[-1]
    f = [x / lead for x in f]
    roots = [complex(0.4, 0.9) ** k for k in range(n)]
    for _ in range(iters):
        new = []
        for i, z in enumerate(roots):
            num = sum(c * z ** k for k, c in enumerate(f))
            den = 1
            for j, w in enumerate(roots):
                if i != j:
                    den *= (z - w)
            new.append(z - num / den)
        roots = new
    # Newton polish
    df = [k * f[k] for k in range(1, len(f))]
    out = []
    for z in roots:
        for _ in range(20):
            fz = sum(c * z ** k for k, c in enumerate(f))
            dz = sum(c * z ** k for k, c in enumerate(df))
            if dz == 0:
                break
            z = z - fz / dz
        out.append(z)
    return out


# ----------------------------------------------------------------------
# Bloch-Wigner dilogarithm
# ----------------------------------------------------------------------

_BERN = None


def _bernoulli(n):
    B = [Fraction(0)] * (n + 1)
    B[0] = Fraction(1)
    for m in range(1, n + 1):
        B[m] = -sum(Fraction(math.comb(m + 1, k)) * B[k] for k in range(m)) / (m + 1)
    return B


def li2(z):
    """principal dilogarithm Li_2(z), z complex, via standard reductions."""
    global _BERN
    if _BERN is None:
        _BERN = [float(x) for x in _bernoulli(40)]
    z = complex(z)
    if z == 0:
        return 0j
    if z == 1:
        return complex(math.pi ** 2 / 6)
    if abs(z) > 1:
        # Li2(z) = -Li2(1/z) - pi^2/6 - log(-z)^2/2
        return -li2(1 / z) - math.pi ** 2 / 6 - cmath.log(-z) ** 2 / 2
    if z.real > 0.5:
        # Li2(z) = -Li2(1-z) + pi^2/6 - log z log(1-z)
        return -li2(1 - z) + math.pi ** 2 / 6 - cmath.log(z) * cmath.log(1 - z)
    # Bernoulli series: Li2(z) = sum_{k>=0} B_k u^{k+1}/(k+1)!,  u = -log(1-z), |u| < 2 pi
    u = -cmath.log(1 - z)
    s = 0j
    term = u          # u^{k+1}/(k+1)! for k = 0
    for k in range(0, 40):
        s += _BERN[k] * term
        term = term * u / (k + 2)
    return s


def li2_series(z, N=4000):
    return sum(z ** n / n ** 2 for n in range(1, N + 1))


def D(z):
    """Bloch-Wigner dilogarithm D(z) = Im Li2(z) + arg(1 - z) log|z|."""
    z = complex(z)
    if z == 0 or z == 1:
        return 0.0
    return li2(z).imag + cmath.phase(1 - z) * math.log(abs(z))


# ----------------------------------------------------------------------
# misc
# ----------------------------------------------------------------------

def sieve(N):
    s = bytearray([1]) * (N + 1)
    s[0] = s[1] = 0
    for i in range(2, int(N ** 0.5) + 1):
        if s[i]:
            s[i * i:: i] = bytearray(len(range(i * i, N + 1, i)))
    return [i for i in range(N + 1) if s[i]]


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1
