#!/usr/bin/env python3
"""Divisor Sum Sprint: sigma(X) for up to 128 values of X < 2^62.

Pipeline per distinct X:
  strip small prime factors (<=100 directly, 101..1000 via one primorial gcd),
  deterministic Miller-Rabin for <2^64, perfect square/cube detection.
Remaining hard composites are factored in batches of four packed into a
single modulus (CRT packing), so one C-level pow() runs Pollard p-1 stage 1
for four numbers at once.  Pollard p-1 stage 2 (primes up to B2) uses a
baby-step/giant-step split so each stage-2 prime costs one packed modular
multiplication.  A Williams p+1 (Lucas ladder) pass follows, and any
survivors go to an unrolled Pollard-Brent search.
"""
import os
import sys
from math import gcd, isqrt, prod


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


_SMALL_PRIMES = _primes_upto(100)
_MID_PRIMES = [p for p in _primes_upto(1000) if p > 100]
_MID_PRIMORIAL = prod(_MID_PRIMES)

# Deterministic Miller-Rabin bases for n < 2^64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in _SMALL_PRIMES:
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _perfect_power(n):
    """Return (root, exponent) for square/cube n, else None."""
    r = isqrt(n)
    if r * r == n:
        return r, 2
    r = round(n ** (1.0 / 3.0))
    for cand in (r - 2, r - 1, r, r + 1, r + 2):
        if cand > 1 and cand * cand * cand == n:
            return cand, 3
    return None


def _brent_attempt(n, c, y0):
    """One Pollard-Brent attempt; return a proper factor or None."""
    y = y0
    r = 1
    g = 1
    q = 1
    block = 128
    ys = y
    x = y
    while g == 1:
        x = y
        if r >= 8:
            for _ in range(r >> 3):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
        else:
            for _ in range(r):
                y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            lim = block if block < r - k else r - k
            for _ in range(lim >> 2):
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                q %= n
            for _ in range(lim & 3):
                y = (y * y + c) % n
                q *= x - y
            q %= n
            g = gcd(q, n)
            k += block
        r <<= 1
        if r > (1 << 24):
            return None
    if g == n:
        yy = ys
        for _ in range(block + 2):
            yy = (yy * yy + c) % n
            g = gcd(x - yy, n)
            if 1 < g < n:
                return g
        return None
    return g


def brent_factor(n):
    if n % 2 == 0:
        return 2
    for c, y0 in ((1, 2), (2, 3), (3, 2), (5, 2), (7, 3), (11, 2), (13, 5)):
        f = _brent_attempt(n, c, y0)
        if f is not None and 1 < f < n and n % f == 0:
            return f
    # Extremely defensive fallback: trial division (unreachable in practice
    # for the contest range, but guarantees termination).
    p = 3
    while p * p <= n:
        if n % p == 0:
            return p
        p += 2
    return n


def _smooth_exponent(primes, bound):
    """lcm(1..bound) built from prime powers <= bound."""
    result = 1
    for p in primes:
        if p > bound:
            break
        pe = p
        while pe * p <= bound:
            pe *= p
        result *= pe
    return result


def _lucas_v(p_param, exponent, mod):
    """Lucas sequence V_exponent(P, 1) modulo mod, binary ladder."""
    vk = p_param
    vk1 = (p_param * p_param - 2) % mod
    for bit in bin(exponent)[3:]:
        if bit == "0":
            vk1 = (vk * vk1 - p_param) % mod
            vk = (vk * vk - 2) % mod
        else:
            vk = (vk * vk1 - p_param) % mod
            vk1 = (vk1 * vk1 - 2) % mod
    return vk


class Factorizer:
    def __init__(self):
        # Hard composite work items: [value, multiplier, factors_dict, factor]
        self.hard = []

    def process(self, value, multiplier, factors):
        """Easy factorization; appends hard composites to self.hard."""
        stack = [(value, multiplier)]
        while stack:
            v, mult = stack.pop()
            for p in _SMALL_PRIMES:
                if v % p == 0:
                    exp = 0
                    while v % p == 0:
                        v //= p
                        exp += 1
                    factors[p] = factors.get(p, 0) + exp * mult
                    if v == 1:
                        break
            if v == 1:
                continue
            if is_prime(v):
                factors[v] = factors.get(v, 0) + mult
                continue
            power = _perfect_power(v)
            if power is not None:
                root, exp = power
                stack.append((root, mult * exp))
                continue
            if gcd(v, _MID_PRIMORIAL) > 1:
                for p in _MID_PRIMES:
                    if v % p == 0:
                        exp = 0
                        while v % p == 0:
                            v //= p
                            exp += 1
                        factors[p] = factors.get(p, 0) + exp * mult
                        if v == 1:
                            break
                if v == 1:
                    continue
                stack.append((v, mult))
                continue
            self.hard.append([v, mult, factors, None])

    def _split(self, item, factor):
        value, mult, factors, _ = item
        self.process(factor, mult, factors)
        self.process(value // factor, mult, factors)

    def _pollard_pm1_batch(self, items):
        """Packed Pollard p-1 stage1+stage2. Sets item[3] when factored."""
        eligible = [it for it in items if it[0].bit_length() >= 44]
        if not eligible:
            return
        b1 = 5000
        if len(eligible) >= 16:
            b2 = 80000
        elif len(eligible) >= 4:
            b2 = 60000
        else:
            b2 = 50000
        primes = _primes_upto(b2)
        exponent = _smooth_exponent(primes, b1)
        # Baby-step/giant-step grouping of stage-2 primes q = i*D - j.
        d_step = 320
        groups = {}
        for q in primes:
            if q <= b1:
                continue
            i = (q + d_step - 1) // d_step
            groups.setdefault(i, []).append(i * d_step - q)
        max_i = max(groups) if groups else 0
        for start in range(0, len(eligible), 4):
            chunk = eligible[start:start + 4]
            mod = prod(it[0] for it in chunk)
            a = pow(2, exponent, mod)
            alive = []
            for it in chunk:
                g = gcd(a - 1, it[0])
                if 1 < g < it[0]:
                    it[3] = g
                else:
                    alive.append(it)
            if not alive or not groups:
                continue
            baby = [1] * d_step
            cur = 1
            for j in range(1, d_step):
                cur = cur * a % mod
                baby[j] = cur
            a_step = pow(a, d_step, mod)
            giant = 1
            qacc = 1
            count = 0
            for i in range(1, max_i + 1):
                giant = giant * a_step % mod
                js = groups.get(i)
                if not js:
                    continue
                for j in js:
                    qacc = qacc * (giant - baby[j]) % mod
                    count += 1
                    if count >= 256:
                        gg = gcd(qacc, mod)
                        qacc = 1
                        count = 0
                        if gg > 1:
                            still = []
                            for it in alive:
                                g = gcd(gg, it[0])
                                if 1 < g < it[0]:
                                    it[3] = g
                                else:
                                    still.append(it)
                            alive = still
                            if not alive:
                                break
                if not alive:
                    break
            if alive:
                gg = gcd(qacc, mod)
                if gg > 1:
                    for it in alive:
                        g = gcd(gg, it[0])
                        if 1 < g < it[0]:
                            it[3] = g

    def _williams_pp1_batch(self, items):
        """Packed Williams p+1 (P=3, B=1000) on still-unfactored items."""
        eligible = [it for it in items
                    if it[3] is None and it[0].bit_length() >= 44]
        if len(eligible) < 2:
            return
        exponent = _smooth_exponent(_primes_upto(1000), 1000)
        for start in range(0, len(eligible), 4):
            chunk = eligible[start:start + 4]
            mod = prod(it[0] for it in chunk)
            v = _lucas_v(3, exponent, mod)
            for it in chunk:
                g = gcd(v - 2, it[0])
                if 1 < g < it[0]:
                    it[3] = g

    def finish_hard(self):
        while self.hard:
            items = self.hard
            self.hard = []
            self._pollard_pm1_batch(items)
            self._williams_pp1_batch(items)
            for it in items:
                factor = it[3]
                if factor is None:
                    factor = brent_factor(it[0])
                self._split(it, factor)


def solve_values(values):
    # Factor all distinct values together so hard composites from every
    # input share the packed Pollard p-1 / Williams p+1 batches (four
    # numbers per packed modulus) instead of running them one by one.
    distinct = list(dict.fromkeys(values))
    factorizer = Factorizer()
    factors_by_x = {}
    for x in distinct:
        factors = {}
        factors_by_x[x] = factors
        if x > 1:
            factorizer.process(x, 1, factors)
    # Only large composites justify the batch stages: for smaller ones
    # Pollard-Brent is already cheaper than a stage-2 sweep, so send
    # those straight to Brent and batch the rest.
    batch = [it for it in factorizer.hard if it[0].bit_length() >= 59]
    direct = [it for it in factorizer.hard if it[0].bit_length() < 59]
    factorizer.hard = batch
    factorizer.finish_hard()
    for it in direct:
        factorizer._split(it, brent_factor(it[0]))
    factorizer.finish_hard()
    cache = {}
    for x in distinct:
        result = 1
        for p, exp in factors_by_x[x].items():
            result *= (pow(p, exp + 1) - 1) // (p - 1)
        cache[x] = result
    return [cache[x] for x in values]


def parse_values(text):
    nums = [int(tok) for tok in text.split()]
    if not nums:
        return []
    if 1 <= nums[0] <= 128 and len(nums) - 1 >= nums[0]:
        return nums[1:1 + nums[0]]
    return nums


def main():
    input_dir = "/input"
    if os.path.isdir(input_dir):
        names = sorted(name for name in os.listdir(input_dir)
                       if name.endswith(".in"))
        if names:
            os.makedirs("/output", exist_ok=True)
            for name in names:
                with open(os.path.join(input_dir, name)) as fh:
                    values = parse_values(fh.read())
                out = "\n".join(str(v) for v in solve_values(values))
                out_path = os.path.join("/output", name[:-3] + ".out")
                with open(out_path, "w") as fh:
                    fh.write(out + ("\n" if out else ""))
            return
    values = parse_values(sys.stdin.read())
    out = "\n".join(str(v) for v in solve_values(values))
    if out:
        sys.stdout.write(out + "\n")


if __name__ == "__main__":
    main()
