"""Exact, standard-library cross-check for the odd-prime Singer plane code.

Run: python verify_singer.py [odd-prime ...]
No rank or support formula is used to build the matrices or count the factors.
"""

import argparse
from math import gcd, isqrt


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
    """Return powers of a primitive root of x^3+a*x^2+b*x+c over F_p."""
    order = p**3 - 1
    factors = prime_divisors(order)
    one = (1, 0, 0)
    gen = (0, 1, 0)
    for a in range(p):
        for b in range(p):
            for c in range(1, p):
                if any((((x+a)*x+b)*x+c) % p == 0 for x in range(p)):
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
                assert (u, v, w) == one and len(set(values)) == order
                return (a, b, c), values
    raise ValueError(f"No primitive cubic for p={p}")


def polynomial_gcd_degree(f, g, p):
    """Euclidean algorithm over F_p; coefficients are in ascending order."""
    def trim(v):
        while v and v[-1] == 0:
            v.pop()
        return v

    f, g = trim(f[:]), trim(g[:])
    while g:
        inv = pow(g[-1], -1, p)
        while len(f) >= len(g):
            shift = len(f) - len(g)
            scale = f[-1] * inv % p
            for j, x in enumerate(g):
                f[shift+j] = (f[shift+j] - scale*x) % p
            trim(f)
        f, g = g, f
    return len(f) - 1


def verify(p):
    if p < 3 or p % 2 == 0 or any(p % k == 0 for k in range(2, isqrt(p)+1)):
        raise ValueError("p must be an odd prime")
    n = p*p + p + 1
    poly, powers = field_table(p)
    M = len(powers)

    def trace(k):
        terms = [powers[k*mult % M] for mult in (1, p, p*p)]
        coords = tuple(sum(t[i] for t in terms) % p for i in range(3))
        assert coords[1:] == (0, 0)
        return coords[0]

    E = [j for j in range(n) if trace(j) == 0]
    Q = [j for j in range(n) if trace(2*j) == 0]
    assert len(E) == len(Q) == p+1
    # Multiply circulants by their first columns, without Fourier shortcuts.
    u = [0]*n
    for i in E:
        for j in Q:
            u[(i+j) % n] += 1
    integer_sums = (len(E), len(Q), sum(u))
    if integer_sums != (p+1, p+1, (p+1)**2):
        raise ArithmeticError(("integer trivial frequency", p, integer_sums))
    u = [x % p for x in u]
    field_sums = (len(E) % p, len(Q) % p, sum(u) % p)
    if field_sums != (1, 1, 1):
        raise ArithmeticError(("field trivial frequency", p, field_sums))
    E_poly = [(i, 1) for i in E]
    u_poly = [(i, x) for i, x in enumerate(u) if x]
    roots = powers[::p-1]

    def nonzero_at(poly_terms, t):
        v0 = v1 = v2 = 0
        for i, x in poly_terms:
            a, b, c = roots[i*t % n]
            v0, v1, v2 = v0+x*a, v1+x*b, v2+x*c
        return any(z % p for z in (v0, v1, v2))

    # One irreducible factor per orbit; columns are (tau != 0, u != 0)
    # in lexicographic order 00, 01, 10, 11.
    counts = [0, 0, 0, 0]
    seen = set()
    rank_from_roots = 0
    for t in range(n):
        if t in seen:
            continue
        orbit = {t, p*t % n, p*p*t % n}
        assert not seen.intersection(orbit)
        seen.update(orbit)
        e_nonzero = nonzero_at(E_poly, t)
        u_nonzero = nonzero_at(u_poly, t)
        counts[2*e_nonzero + u_nonzero] += 1
        rank_from_roots += len(orbit) * u_nonzero
    assert len(seen) == n
    rank_from_gcd = n-polynomial_gcd_degree([p-1] + [0]*(n-1) + [1], u, p)
    assert rank_from_roots == rank_from_gcd

    # Use the claimed closed forms only now, to check the independently computed result.
    A = (n+2*gcd(n, p-1)-3)//6
    B = (p*p-1)//8
    expected = [A, 0, A-B, 1+B]
    if counts != expected or rank_from_gcd != 1+3*B:
        raise ArithmeticError((p, counts, expected, rank_from_gcd, 1+3*B))
    return poly, n, counts, rank_from_gcd


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("primes", nargs="*", type=int,
                        default=[3, 5, 7, 11, 13, 17, 19, 23, 29, 31])
    print("p | (a,b,c) for primitive cubic | n | N00 N01 N10 N11 | rank(Hx)")
    for p in parser.parse_args().primes:
        poly, n, counts, rank = verify(p)
        print(f"{p} | {poly} | {n} | {' '.join(map(str, counts))} | {rank}")
