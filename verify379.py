#!/usr/bin/env python3
"""Independent verification for the Erdos #379 census (numpy).

S(n) = min_{0<k<n} max_p v_p(C(n,k)).

Checks, all from the definition:
1. Exact binomials (math.comb, factorised by trial division) give the
   same S(n) as the Legendre-formula implementation for n <= 120.
2. The Legendre implementation reproduces the census counts for
   n <= 1000: S=1: 812, S=2: 184, S=3: 3 (first S=3 at n=256).
3. Every n <= 2000000 claimed with S(n) >= 5 is checked directly:
   no k has max_p v_p(C(n,k)) <= 4 (for S=5) resp. <= 5 (for S=6),
   and an explicit witness k shows S(n) <= 5 resp. <= 6.
   Only primes p with p^(t+1) <= n can have v_p >= t+1, since
   p^{v_p(C(n,k))} <= n.  v_p is computed by Kummer's digit-sum
   formula v_p = (s_p(k) + s_p(n-k) - s_p(n)) / (p-1), a different
   route from the census program's Legendre sums for p >= 7.
4. Negative controls: S(177152) >= 6 and S(531456) >= 7 are false
   (explicit witnesses); also S(2000000) <= 4 (witness k=800),
   so 2000000 is correctly absent from the S>=5 lists.
"""
from math import comb, isqrt

S5 = [177152, 354304, 524288, 1048576, 1179648, 1449984, 1594323,
      1653376, 1771561, 1835008, 1990656]
S6 = [531456]
NMAX = 2000000


def primes_upto(n):
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    return [i for i in range(n + 1) if sieve[i]]


def vp(n, k, p):
    v, q = 0, p
    while q <= n:
        v += n // q - k // q - (n - k) // q
        if q > n // p:
            break
        q *= p
    return v


def max_exp_legendre(n, k, primes):
    # max_p v_p(C(n,k)); v_p >= 2 needs p^2 <= n, and some p divides
    # C(n,k) > 1, so the max is max(1, max over p <= sqrt(n)).
    return max([1] + [vp(n, k, p) for p in primes if p * p <= n])


def S_legendre(n, primes):
    best = 99
    for k in range(1, n // 2 + 1):
        best = min(best, max_exp_legendre(n, k, primes))
        if best == 1:
            break
    return best


def max_exp_exact(m):
    best, d = 0, 2
    while d * d <= m:
        c = 0
        while m % d == 0:
            m //= d
            c += 1
        best = max(best, c)
        d += 1 if d == 2 else 2
    return max(best, 1 if m > 1 else 0)


# digit-sum tables s_p(x) for the small primes that can occur below
import numpy as np

DIGITSUM = {}
for _p in (2, 3, 5, 7, 11, 13, 17):
    _x = np.arange(NMAX + 1, dtype=np.int64)
    _tab = np.zeros(NMAX + 1, dtype=np.int64)
    while _x.any():
        _tab += _x % _p
        _x //= _p
    DIGITSUM[_p] = _tab


def witness_at_most(n, t):
    """Return k with max_p v_p(C(n,k)) <= t, or None if there is none.

    Only used for t >= 4 and n <= 2000000, where p^(t+1) <= n forces
    p <= 17 (17^5 = 1419857 <= 2000000 < 19^5); DIGITSUM therefore
    includes 17, so the witness test is exact, not an approximation
    omitting p = 17.
    """
    ok = np.ones(n // 2, dtype=bool)  # index k-1
    for p, tab in DIGITSUM.items():
        if p ** (t + 1) <= n:
            # v_p <= t  iff  s_p(k) + s_p(n-k) <= s_p(n) + t*(p-1)
            ok &= tab[1:n // 2 + 1] + tab[n - 1:n - n // 2 - 1:-1] <= tab[n] + t * (p - 1)
    idx = np.flatnonzero(ok)
    return int(idx[0]) + 1 if len(idx) else None


def main():
    primes = primes_upto(2000)
    # 1. exact binomials vs Legendre
    for n in range(2, 121):
        exact = min(max_exp_exact(comb(n, k)) for k in range(1, n))
        assert exact == S_legendre(n, primes), n
    print("exact binomials n<=120: OK")
    # 2. census counts to 1000
    counts = {}
    for n in range(2, 1001):
        s = S_legendre(n, primes)
        counts[s] = counts.get(s, 0) + 1
    assert counts == {1: 812, 2: 184, 3: 3}, counts
    print("counts n<=1000:", counts, "OK")
    # 3. claimed S>=5 values, directly
    for n in S5:
        assert witness_at_most(n, 4) is None, n          # S(n) >= 5
        assert witness_at_most(n, 5) is not None, n      # S(n) <= 5
    print("S=5 list (11 values): OK")
    for n in S6:
        assert witness_at_most(n, 5) is None, n          # S(n) >= 6
        assert witness_at_most(n, 6) is not None, n      # S(n) <= 6
    print("S=6 list (531456): OK")
    # 4. negative controls
    assert witness_at_most(177152, 5) is not None        # not S>=6
    assert witness_at_most(531456, 6) is not None        # not S>=7
    assert witness_at_most(2000000, 4) == 800
    print("negative controls: OK")
    print("PASS")


if __name__ == "__main__":
    main()
