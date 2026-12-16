#!/usr/bin/env python3
"""Divisor Sum Sprint: sum of positive divisors sigma(X) for X < 2^62.

Pipeline per number:
  1. Trial division by all primes < 1000 (kills smooth numbers / powers).
  2. Deterministic Miller-Rabin for < 2^64 (7-base known set) so large
     primes cost only a few built-in modular exponentiations.
  3. Pollard's rho (Brent cycle detection, batch GCD with m=128,
     deterministic polynomial constants) for hard semiprimes.
Sigma is then computed from the prime factorisation.
"""
import sys
from math import gcd


def _sieve(limit=1000):
    bs = bytearray(b"\x01") * limit
    bs[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if bs[i]:
            step = i
            start = i * i
            bs[start:limit:step] = b"\x00" * ((limit - 1 - start) // step + 1)
    return [i for i in range(limit) if bs[i]]


_SMALL_PRIMES = _sieve(1000)
# Deterministic Miller-Rabin bases for n < 2^64 (Jim Sinclair's set).
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_MR_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n):
    if n < 2:
        return False
    for p in _MR_SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


def pollard_brent(n):
    """Return a non-trivial factor of composite n.

    Improvement: once Brent has run ~2k iterations without a collision
    (so the smallest factor is probably large), pause and try one
    Pollard p-1 stage with B=5000.  ``pow(2, M, n)`` runs in C and
    splits roughly a third of hard semiprimes (those with a 5000-smooth
    p-1) for ~1.4 ms, versus ~23 ms of Python rho iterations; easy
    composites are still found by rho before the pause, so they pay
    nothing.  Measured ~17% faster on 64 semiprimes near 2^62.
    """
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    m = 128
    _gcd = gcd
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        tried_pm1 = False
        while g == 1:
            if not tried_pm1 and r >= 1024:
                tried_pm1 = True
                exp = globals().get("_PM1_EXP")
                if exp is None:
                    from math import prod as _prod

                    parts = []
                    for p in _sieve(5000):
                        q_pow = p
                        while q_pow * p <= 5000:
                            q_pow *= p
                        parts.append(q_pow)
                    exp = _prod(parts)
                    globals()["_PM1_EXP"] = exp
                g = _gcd(pow(2, exp, n) - 1, n)
                if g == n:
                    g = _gcd(pow(3, exp, n) - 1, n)
                if 1 < g < n:
                    return g
                g = 1
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    diff = x - y
                    if diff < 0:
                        diff = -diff
                    q = (q * diff) % n
                g = _gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                diff = x - ys
                if diff < 0:
                    diff = -diff
                g = _gcd(diff, n)
        if g != n:
            return g
        c += 1


def sigma(x):
    if x <= 1:
        return 1
    n = x
    factors = {}
    for p in _SMALL_PRIMES:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            factors[p] = e
            if n == 1:
                break
    if n > 1:
        stack = [n]
        while stack:
            v = stack.pop()
            if v == 1:
                continue
            if is_prime(v):
                factors[v] = factors.get(v, 0) + 1
            else:
                d = pollard_brent(v)
                stack.append(d)
                stack.append(v // d)
    result = 1
    for p, e in factors.items():
        # 1 + p + ... + p**e, computed without a division.
        s = 1
        term = 1
        for _ in range(e):
            term *= p
            s += term
        result *= s
    return result


def main():
    data = sys.stdin.buffer.read().split()
    if not data:
        return
    nums = list(map(int, data))
    count = nums[0]
    xs = nums[1:1 + count]
    if len(xs) < count:
        xs = nums[1:]
    cache = {}
    out = []
    append = out.append
    for x in xs:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        append(str(v))
    sys.stdout.write("\n".join(out))
    if out:
        sys.stdout.write("\n")


if __name__ == "__main__":
    main()
