#!/usr/bin/env python3
"""Independent verification of the blocks reported in the paper.

Pure Python 3 (no third-party packages).  For every reported block
f(n) = a n^2 + b n + c, n = s..e, it checks by exact trial division that

  * every value is a positive prime,
  * the values are pairwise distinct,
  * both neighbours f(s-1) and f(e+1) are NOT prime (the block is maximal),
  * the discriminant D = b^2 - 4ac is not of the form -163 t^2 (non-Euler),

and prints D, the smallest prime q* dividing some value of f, the class
number h(D) (D < 0, |D| <= 10^7, by counting reduced forms), and
L(1, chi_D) = pi h / sqrt|D| when available.  If sympy is installed, each
value is additionally re-checked with sympy.isprime as a second opinion.

Usage:  python3 verify_blocks.py            (records and Type I list)
        python3 verify_blocks.py a b c s e  (any single block)
Exit code 0 if every check passes.
"""
import sys
from math import isqrt, gcd, pi, sqrt

try:
    import sympy  # optional second opinion
except ImportError:
    sympy = None


def is_prime(n):
    """Exact deterministic test by trial division (values here are < 10^9)."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    r = isqrt(n)
    d = 3
    while d <= r:
        if n % d == 0:
            return False
        d += 2
    return True


def factor(n):
    n, f, d = abs(n), [], 2
    while d * d <= n:
        while n % d == 0:
            f.append(d)
            n //= d
        d += 1 if d == 2 else 2
    return f + ([n] if n > 1 else [])


def is_euler(D):
    if D >= 0 or (-D) % 163:
        return False
    t = (-D) // 163
    return isqrt(t) ** 2 == t


def has_root_mod(a, b, c, p):
    return any((a * n * n + b * n + c) % p == 0 for n in range(p))


def qstar(a, b, c):
    """Smallest prime dividing at least one value of f."""
    p = 2
    while True:
        if is_prime(p) and has_root_mod(a, b, c, p):
            return p
        p += 1


def class_number(D):
    """h(D) for D < 0 by counting reduced primitive forms; None if |D| too large."""
    if D >= 0 or -D > 10**7:
        return None
    h, A = 0, isqrt(-D // 3) + 1
    for a in range(1, A + 1):
        for b in range(-a + 1, a + 1):
            if (b - D) % 2:
                continue
            num = b * b - D
            if num % (4 * a):
                continue
            c = num // (4 * a)
            if c < a or (c == a and b < 0):
                continue
            if gcd(gcd(a, b), c) == 1:
                h += 1
    return h


def check(a, b, c, s, e, label=""):
    f = lambda n: a * n * n + b * n + c
    vals = [f(n) for n in range(s, e + 1)]
    D = b * b - 4 * a * c
    ok_pos = min(vals) > 0
    ok_prime = all(is_prime(v) for v in vals)
    ok_dist = len(set(vals)) == len(vals)
    left, right = f(s - 1), f(e + 1)
    ok_max = not (is_prime(left) and left not in vals) and not (is_prime(right) and right not in vals)
    ok_noneuler = not is_euler(D)
    second = "n/a"
    if sympy is not None:
        second = "ok" if all(sympy.isprime(v) for v in vals) else "MISMATCH"
    q = qstar(a, b, c)
    h = class_number(D)
    L1 = f"{pi * h / sqrt(-D):.6f}" if h else "-"
    ok = ok_pos and ok_prime and ok_dist and ok_max and (second != "MISMATCH")
    print(f"{label}f(n) = {a}n^2 {b:+}n {c:+}, n = {s}..{e}: L = {len(vals)}, "
          f"min = {min(vals)}, max = {max(vals)}, D = {D}, Euler family: {'YES' if not ok_noneuler else 'no'}")
    print(f"    positive: {ok_pos}  prime: {ok_prime}  distinct: {ok_dist}  maximal: {ok_max}  "
          f"sympy: {second}  q* = {q}  values < q*^2: {sum(v < q * q for v in vals)}  h(D) = {h if h else '-'}  L(1,chi) = {L1}")
    print(f"    neighbours: f({s-1}) = {left} = {'*'.join(map(str, factor(left)))};  "
          f"f({e+1}) = {right} = {'*'.join(map(str, factor(right)))}")
    return ok, ok_noneuler


# Non-Euler records found in this project (a, b, c, s, e)
RECORDS = [
    (32502, 27120, 1048129, -27, 11),   # L = 39, found 28 Nov 2026
    (193, 75, 1291, -20, 16),           # L = 37
    (43, 21, 1297, -28, 6),             # L = 35, = 43n^2-537n+2971 (J. Brox, 2006) under n -> 6-n
    (557, 451, 263023, -5, 29),         # L = 35
    (514, 322, 257, -11, 22),           # L = 34
    (-3, 3, 675299, -466, -433),        # L = 34 (positive discriminant, "slope")
    (32502, -1727988, 24009847, 0, 38), # the 39-block shifted to start at n = 0
    (193, -7645, 76991, 0, 36),         # the 37-block shifted to start at n = 0
]
# Guaranteed (Type I) blocks of length >= 16 with |D| <= 6e9 (all values < q*^2); s, e = block
TYPE_I = [
    (1, 1, 41, 0, 39), (4, 2, 41, -20, 19), (9, 3, 41, -13, 13), (9, 3, 367, -12, 11),
    (2, 0, 29, -20, 0), (24, 18, 131, -10, 10), (4, 0, 163, -19, 0), (16, 4, 41, -10, 9),
    (16, 12, 43, -10, 9), (-8, 6, 661, -8, 9), (2, 0, -199, -27, -11), (1, 1, 17, 0, 15),
    (4, 2, 17, -8, 7), (25, 5, 41, -8, 7), (25, 15, 43, -8, 7), (4, 4, 653, -16, -1), (16, 8, 653, -8, 7),
]


def main():
    if len(sys.argv) == 6:
        a, b, c, s, e = map(int, sys.argv[1:])
        ok, _ = check(a, b, c, s, e)
        sys.exit(0 if ok else 1)
    allok = True
    print("== Non-Euler records ==")
    for r in RECORDS:
        ok, ne = check(*r)
        allok &= ok and ne
    print("\n== Type I (guaranteed) blocks: every value must be below q*^2 ==")
    for a, b, c, s, e in TYPE_I:
        vals = [a * n * n + b * n + c for n in range(s, e + 1)]
        q = qstar(a, b, c)
        guaranteed = all(1 < v < q * q for v in vals)
        ok = (all(is_prime(v) for v in vals) and len(set(vals)) == len(vals) and guaranteed)
        D = b * b - 4 * a * c
        print(f"  {a}n^2 {b:+}n {c:+}, n = {s}..{e}: G = {len(vals)}, D = {D}, q* = {q}, "
              f"max = {max(vals)}, Euler family: {'yes' if is_euler(D) else 'no'}, OK = {ok}")
        allok &= ok
    print("\nALL CHECKS PASSED" if allok else "\nSOME CHECK FAILED")
    sys.exit(0 if allok else 1)


if __name__ == "__main__":
    main()
