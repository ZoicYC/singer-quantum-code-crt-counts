"""Exact CRT counts for the Singer projective-plane code (Python 3.8+).

Run: python verify_singer.py [odd-prime ...]
The input columns are built from traces. Orbit evaluation and polynomial gcds
measure the same table in different ways before the closed forms are consulted.
"""

import argparse
from dataclasses import dataclass
from math import gcd, isqrt


DEFAULT_PRIMES = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)


def check(condition, message):
    """Verification is part of the program, even under python -O."""
    if not condition:
        raise ArithmeticError(message)


def odd_prime(p):
    if p < 3 or p % 2 == 0 or any(p % k == 0 for k in range(3, isqrt(p) + 1, 2)):
        raise ValueError("p must be an odd prime")
    return p


def prime_divisors(m):
    primes = []
    k = 2
    while k * k <= m:
        if m % k == 0:
            primes.append(k)
            while m % k == 0:
                m //= k
        k += 1
    return primes + ([m] if m > 1 else [])


def field_table(p):
    """Powers of X modulo a primitive cubic X^3 + a X^2 + b X + c."""
    order = p**3 - 1
    factors = prime_divisors(order)
    one, gen = (1, 0, 0), (0, 1, 0)
    for a in range(p):
        for b in range(p):
            for c in range(1, p):
                if any((((x + a)*x + b)*x + c) % p == 0 for x in range(p)):
                    continue  # A cubic is irreducible iff it has no root.

                def mul(s, t):
                    v = [0]*5
                    for i, si in enumerate(s):
                        for j, tj in enumerate(t):
                            v[i+j] += si*tj
                    for k in (4, 3):
                        v[k-1] -= a*v[k]
                        v[k-2] -= b*v[k]
                        v[k-3] -= c*v[k]
                    return tuple(y % p for y in v[:3])

                def power(k):
                    s, t = one, gen
                    while k:
                        if k & 1:
                            s = mul(s, t)
                        t = mul(t, t)
                        k >>= 1
                    return s

                if any(power(order // ell) == one for ell in factors):
                    continue
                values = []
                u, v, w = one
                for _ in range(order):
                    values.append((u, v, w))
                    u, v, w = -c*w % p, (u-b*w) % p, (v-a*w) % p
                check((u, v, w) == one and len(set(values)) == order,
                      f"p={p}: invalid primitive power table")
                return (a, b, c), values
    raise ArithmeticError(f"No primitive cubic for p={p}")


@dataclass
class Instance:
    p: int
    n: int
    cubic: tuple
    roots: list  # coordinates of zeta^t, 0 <= t < n
    e: list      # dense ascending coefficients, reduced modulo p
    q: list
    u: list


def build_instance(p):
    odd_prime(p)
    n = p*p + p + 1
    cubic, powers = field_table(p)
    m = len(powers)

    def trace(k):
        terms = [powers[k*mult % m] for mult in (1, p, p*p)]
        coords = tuple(sum(t[i] for t in terms) % p for i in range(3))
        check(coords[1:] == (0, 0), f"p={p}: trace outside the prime field")
        return coords[0]

    e = [int(trace(j) == 0) for j in range(n)]
    q = [int(trace(2*j) == 0) for j in range(n)]
    u = [0]*n
    es = [i for i, value in enumerate(e) if value]
    qs = [j for j, value in enumerate(q) if value]
    for i in es:
        for j in qs:
            u[(i+j) % n] += 1
    check((sum(e), sum(q), sum(u)) == (p+1, p+1, (p+1)**2),
          f"p={p}: wrong integer column sums")
    u = [v % p for v in u]
    check((sum(e) % p, sum(q) % p, sum(u) % p) == (1, 1, 1),
          f"p={p}: wrong values at X=1")
    return Instance(p, n, cubic, powers[::p-1], e, q, u)


def orbit_measure(instance):
    """One record per factor: (root exponents, E nonzero, U nonzero)."""
    p, n, roots = instance.p, instance.n, instance.roots
    et = [(i, x) for i, x in enumerate(instance.e) if x]
    ut = [(i, x) for i, x in enumerate(instance.u) if x]

    def nonzero_at(terms, t):
        a = b = c = 0
        for i, x in terms:
            v0, v1, v2 = roots[i*t % n]
            a, b, c = a + x*v0, b + x*v1, c + x*v2
        return any(z % p for z in (a, b, c))

    seen, records = set(), []
    for t in range(n):
        if t in seen:
            continue
        orbit = tuple(sorted({t, p*t % n, p*p*t % n}))
        check(not seen.intersection(orbit), f"p={p}: overlapping orbits")
        seen.update(orbit)
        records.append((orbit, nonzero_at(et, t), nonzero_at(ut, t)))
    check(len(seen) == n, f"p={p}: orbit partition incomplete")
    return records


def polynomial_gcd(f, g, p):
    """Monic gcd over F_p; ascending coefficients, [] denotes zero."""
    def trim(v):
        while v and not v[-1]:
            v.pop()
        return v

    f = trim([x % p for x in f])
    g = trim([x % p for x in g])
    while g:
        inv = pow(g[-1], -1, p)
        while len(f) >= len(g):
            shift = len(f) - len(g)
            scale = f[-1] * inv % p
            for j, x in enumerate(g):
                f[shift+j] = (f[shift+j] - scale*x) % p
            trim(f)
        f, g = g, f
    if not f:
        return []
    inv = pow(f[-1], -1, p)
    return [x * inv % p for x in f]


def gcd_measure(p, n, e, u):
    """Count all four cells in F_p[X], without constructing root orbits.

    Assumes n divides p^3-1. Divisors of X^n-1 are square-free with
    linear and cubic factors only. X^p-X isolates their linear factors.
    """
    modulus = [-1] + [0]*(n-1) + [1]
    prime_field = [0, -1] + [0]*(p-2) + [1]
    ze = polynomial_gcd(modulus, e, p)
    zu = polynomial_gcd(modulus, u, p)
    both = polynomial_gcd(ze, zu, p)

    def factor_count(d):
        degree = len(d) - 1
        linear = len(polynomial_gcd(d, prime_field, p)) - 1
        check((degree-linear) % 3 == 0, "Unexpected factor degree")
        return linear + (degree-linear)//3

    all_f, e0, u0, both0 = map(factor_count, (modulus, ze, zu, both))
    return [both0, e0-both0, u0-both0, all_f-e0-u0+both0], n-(len(zu)-1)


def verify(p):
    instance = build_instance(p)
    counts = [0]*4
    rank = 0
    for orbit, en, un in orbit_measure(instance):
        counts[2*en + un] += 1
        rank += len(orbit) * un
    other = gcd_measure(p, instance.n, instance.e, instance.u)
    check((counts, rank) == other,
          f"p={p}: orbits {(counts, rank)} disagree with polynomial gcds {other}")

    # The formulas enter only after both measurements.
    t = (instance.n + 2*gcd(3, p-1) - 3)//6
    b = (p*p-1)//8
    expected = ([t, 0, t-b, 1+b], 1+3*b)
    check((counts, rank) == expected,
          f"p={p}: measured {(counts, rank)}, predicted {expected}")
    return instance.cubic, instance.n, counts, rank


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    def argument(text):
        try:
            return odd_prime(int(text))
        except ValueError:
            raise argparse.ArgumentTypeError(f"{text!r} is not an odd prime") from None
    parser.add_argument("primes", nargs="*", type=argument,
                        metavar="P", help="odd prime(s); default: 3 through 31")
    primes = parser.parse_args().primes or DEFAULT_PRIMES
    print("p | (a,b,c) for primitive cubic | n | N00 N01 N10 N11 | rank(Hx)")
    for p in primes:
        poly, n, counts, rank = verify(p)
        print(f"{p} | {poly} | {n} | {' '.join(map(str, counts))} | {rank}")


if __name__ == "__main__":
    main()
