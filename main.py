#!/usr/bin/env python3
"""Divisor Sum Sprint v2: sigma(X) for X < 2^62, optimised for CPU time.

Pipeline:
  1. Small factors (< 1000) stripped with ONE gcd against the primorial
     (C implementation) instead of 168 Python trial divisions; the gcd
     result says exactly which small primes to extract.
  2. Perfect squares / cubes detected with isqrt / float cube root, so
     prime powers never reach Pollard rho.
  3. Deterministic Miller-Rabin, tiered by size (4 bases below
     3215031751, 7 prime bases below 341550071728321, Sinclair's 7-base
     set for the rest of < 2^64), using built-in pow(a, d, n).
  4. Remaining composites are factored FOUR AT A TIME with a packed
     Pollard-Brent: the four residues live in one integer modulo
     M = n1*n2*n3*n4 (CRT packing), so each rho iteration
     y = (y*y + c) % M, q = q*(x - y) % M advances all four walks with
     C big-int arithmetic.  gcd(q, M) every 128 steps resolves which
     component split; survivors keep their Brent phase with M reduced.
  5. After ~2048 rho iterations without a split (smallest factor is
     probably large), one packed Pollard p-1 stage (B = 5000,
     pow(2, lcm(1..5000), M) in C) splits the share of semiprimes whose
     p - 1 is 5000-smooth; rho then resumes for the rest.
Sigma is computed from the prime factorisation; duplicates are cached.
Reads /input/<id>.in and writes /output/<id>.out when present (the
make.fun harness), otherwise stdin/stdout.
"""
import os
import sys
from math import gcd, isqrt, prod

def _sieve(limit=1000):
    # Generated, not a 168-element literal: compiling that tuple cost
    # ~0.4 ms on every run, this sieve costs ~0.05 ms.
    bs = bytearray(b"\x01") * limit
    bs[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if bs[i]:
            bs[i * i:limit:i] = b"\x00" * ((limit - 1 - i * i) // i + 1)
    return tuple(i for i in range(limit) if bs[i])


_PRIMES = _sieve()
_PRIMORIAL = prod(_PRIMES)
# lcm(1..5000) as an integer literal: Pollard p-1 stage-1 exponent.
_PM1_EXP = 0x5c849d3f7b1301f3e296b1bb6a844d60f114eee385099da9af2d61e32d75c44a920d599cdc08aad7a1481607f536e2ab1014f359f5199795da3274e43417f5b4c1984d9103f3d09a67cc314cfab8a1e75638abf100798891aa51e5fe72ee6ed5edb88c342a4bf95c71664c03b3fcdca6f420f08e17d1faa77c86a0ee4f07e04beb764ccf291e4bc12f750fc16f2c3b61697548e3747c415ed48288eea44518360daa8728baaf1d83137e2f65aa395cd85d8297e10cfdaea779b900717f420277b23874b6beb69d5d505ff66674237b5f9915d9cc3af0f2b442adad1cd3eb6a9e6168b505308634ce72f7b45fc2ca72735ac6a4ef800a267df69f0b3c4320cfc4587114f2f5883d63727ab6710cd0316c16ceef4f95a13647c64f0415ef49c285b6186334ba8e93ea60006e3acf340a7ad63fdc0dfb47a8e85ccfb5995e96cdc74337e71196d3fd2b684a97db6a9ea4c400259b3c8a4e8e2fd673487755e71671f861a806c610a9bce94aa01cbc474823d0466bf54dd3d65a98015e56365c90358c3900dde06b61f6d4a44d3b50805f2be8b43baa4106388415e2da65ff9efab77c44e0ef6abec7cefcba297e46128c0247c0497c6152b8ac300293693d1e9a10b0491362eb4e4b88a031aff1c7d20d31e600186d99760d4d918fd754a93db2a465bbb52a3f9dd4c3d3a73e4279845ac34e11e45472abb868c80f14191a9ab4cde8b828ecb53659e300db665887fa40675d5ec26907bd56b9261efaf43b31a19e279eb57b03a9e8f4b328f1ca697554b0d38dc8c7125265e28ffbdff7c5f12653dc30a1ab8da7933590a19b916a4a5d7617cb200aad1785d338b15de6dc4c58a776545ced8162da674760dcdda408c08b8d0a2a54ffff2c2da6701165763849d39ea4b9c38d119fe876896e04646977dc45921f8606f69ae957b6e431b04953b93c802c1937cb514e3cd3670e7ba4fa2ed700edf413359846cb59bee237b1abbbf8fd6b190a840f3b9ee1d3f1ccf8a2facfe9e1e0774e02425a85d39b85b42ad6d5100e9fd8da3f3f79973e1e5a2c542a863f23f15428da17d92cf4bb5826e7859f7e4780c7c221b645ed522428c914ad5c94888d856b8dc6c0bc95aa8cf07cff16a0720458bec5d40ec93d2af8b480f02e9c30e7a2eca80f54d46d863bbcf64e2097391f8950528a43cbf93520a5ae9a0a9aa6bf0640b1db147f5414f13e30120f6a18a5fc7ccfeded6e95301d31e500ef5ad5cf66f4fb70548ccac5537a7b2474ea38bf000


def is_prime(n):
    """Deterministic Miller-Rabin; caller guarantees gcd(n, primorial)=1
    and n > 1 (so n is odd and not divisible by any prime < 1000)."""
    if n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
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


def _backtrack(n, x, ys, steps, c):
    """Redo one batch step by step; return a proper factor or None."""
    y = ys
    for _ in range(steps):
        y = (y * y + c) % n
        d = gcd(x - y, n)
        if 1 < d < n:
            return d
        if d == n:
            return None
    return None


def _split_one(n, c):
    """Pollard-Brent for a single composite n, trying c, c+1, ..."""
    if n % 2 == 0:
        return 2
    while True:
        y = 2
        r = 1
        failed = False
        while not failed:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            q = 1
            while k < r:
                ys = y
                lim = 128 if r - k > 128 else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                k += lim
                g = gcd(q, n)
                if g > 1:
                    if g < n:
                        return g
                    d = _backtrack(n, x, ys, lim, c)
                    if d is not None:
                        return d
                    failed = True
                    break
            r <<= 1
            if r > 1 << 20:
                failed = True
        c += 1


def _packed_chunk(chunk, result):
    """Split every (pos, n) in chunk; store one proper factor per pos."""
    ns = chunk
    modulus = prod(n for _, n in ns)
    y = 2
    c = 1
    r = 1
    pm1_done = False
    while ns:
        x = y
        for _ in range(r):
            y = (y * y + c) % modulus
        k = 0
        q = 1
        while k < r and ns:
            ys = y
            lim = 128 if r - k > 128 else r - k
            for _ in range(lim):
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            k += lim
            if gcd(q, modulus) > 1:
                keep = []
                for pos, n in ns:
                    gn = gcd(q, n)
                    if gn == 1:
                        keep.append((pos, n))
                    elif gn == n:
                        d = _backtrack(n, x % n, ys % n, lim, c)
                        result[pos] = d if d is not None else _split_one(n, 2)
                    else:
                        result[pos] = gn
                ns = keep
                q = 1
                if not ns:
                    return
                modulus = prod(n for _, n in ns)
                y %= modulus
                x %= modulus
        r <<= 1
        if r == 2048 and not pm1_done:
            pm1_done = True
            a = pow(2, _PM1_EXP, modulus) - 1
            keep = []
            for pos, n in ns:
                gn = gcd(a, n)
                if 1 < gn < n:
                    result[pos] = gn
                elif gn == n:
                    g3 = gcd(pow(3, _PM1_EXP, n) - 1, n)
                    if 1 < g3 < n:
                        result[pos] = g3
                    else:
                        keep.append((pos, n))
                else:
                    keep.append((pos, n))
            if len(keep) < len(ns):
                ns = keep
                if not ns:
                    return
                modulus = prod(n for _, n in ns)
                y %= modulus
        if r > 1 << 19:
            for pos, n in ns:
                result[pos] = _split_one(n, 2)
            return


def _packed_split(values):
    result = [None] * len(values)
    for start in range(0, len(values), 4):
        chunk = [(i, values[i]) for i in range(start, min(start + 4, len(values)))]
        _packed_chunk(chunk, result)
    return result


def solve(xs):
    """Return [sigma(x) for x in xs]; xs are distinct ints >= 2."""
    all_factors = [dict() for _ in xs]
    pending = []  # (value, multiplicity, index) composites to split

    def classify(v, mult, idx):
        while v > 1:
            s = isqrt(v)
            if s * s == v:
                v = s
                mult *= 2
                continue
            if is_prime(v):
                f = all_factors[idx]
                f[v] = f.get(v, 0) + mult
                return
            t = round(v ** (1.0 / 3.0))
            for cand in (t - 1, t, t + 1):
                if cand > 1 and cand * cand * cand == v:
                    v = cand
                    mult *= 3
                    break
            else:
                pending.append((v, mult, idx))
                return

    for idx, x in enumerate(xs):
        n = x
        g = gcd(n, _PRIMORIAL)
        if g > 1:
            factors = all_factors[idx]
            for p in _PRIMES:
                if g == 1:
                    break
                if p * p > g:
                    # Remaining g is prime.
                    e = 0
                    while n % g == 0:
                        n //= g
                        e += 1
                    factors[g] = e
                    g = 1
                    break
                if g % p == 0:
                    e = 0
                    while n % p == 0:
                        n //= p
                        e += 1
                    while g % p == 0:
                        g //= p
                    factors[p] = e
        classify(n, 1, idx)

    while pending:
        batch = pending
        pending = []
        batch.sort(key=lambda item: -item[0])
        splits = _packed_split([v for v, _, _ in batch])
        for (v, mult, idx), d in zip(batch, splits):
            classify(d, mult, idx)
            classify(v // d, mult, idx)

    out = []
    for factors in all_factors:
        result = 1
        for p, e in factors.items():
            s = 1
            term = 1
            for _ in range(e):
                term *= p
                s += term
            result *= s
        out.append(result)
    return out


def main():
    in_path = None
    try:
        for name in os.listdir("/input"):
            if name.endswith(".in"):
                in_path = "/input/" + name
                break
    except OSError:
        pass
    if in_path is not None:
        with open(in_path, "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    xs = nums[1:1 + nums[0]]
    cache = {}
    uniq = []
    for x in xs:
        if x not in cache:
            cache[x] = None
            uniq.append(x)
    for x, v in zip(uniq, solve(uniq)):
        cache[x] = v
    text = "\n".join(str(cache[x]) for x in xs) + "\n"
    if in_path is not None:
        out_path = "/output/" + os.path.basename(in_path)[:-3] + ".out"
        with open(out_path, "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
