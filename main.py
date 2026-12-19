#!/usr/bin/env python3
"""Divisor Sum Sprint v3: sigma(X) for X < 2^62, optimised for CPU time.

Changes from v2 (all measured, see README):
  * Packed Pollard-Brent now packs SIX composites per CRT modulus
    (v2: four) with gcd batches of 128; on hard semiprimes the extra
    packing amortises the Python loop better than the larger modulus
    costs, and the modulus shrinks as components split.
  * Pollard p-1 stage retuned: B = 3000 (v2: 5000) triggered when the
    Brent phase reaches r = 2048, i.e. after ~4096 rho steps, so
    unbalanced semiprimes with a small factor split by rho first and
    never pay for the exponentiation, while balanced survivors still
    get the ~15% p-1 hit rate at lower pow() cost.
  * Perfect cubes are tested before Miller-Rabin (a float cube root
    costs ~0.2 us, one MR base ~10 us), and the MR base tiers use the
    5-base set below 2152302898747.
  * The small-prime sieve is built lazily, only if some input actually
    has a factor below 1000; the primorial and the p-1 exponent are
    hex literals converted with int(..., 16) (C speed), so prime-only
    and hard-semiprime runs skip sieve construction entirely.
  * Duplicate pending composites (shared cofactors) are split once.
  * Sigma uses p + 1 for exponent 1 (the common case).

Pipeline otherwise as v2: primorial-gcd stripping of factors < 1000,
perfect squares/cubes, deterministic Miller-Rabin, packed
Pollard-Brent (advance r steps, then check r steps against the phase
snapshot, so an interval [r, 2r] of step differences is tested),
packed Pollard p-1 for survivors.
Reads /input/<id>.in and writes /output/<id>.out when present (the
make.fun harness), otherwise stdin/stdout.
"""
import os
import sys
from math import gcd, isqrt, prod

# Product of the primes below 1000, and lcm(1..3000) (the Pollard p-1
# stage-1 exponent), as hex for fast C conversion at import.
_PRIMORIAL = int(
    "be0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152c"
    "ce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a322"
    "86bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448"
    "cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f"
    "659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772e"
    "d42696", 16
)
_PM1_EXP = int(
    "32b74b50b58e58aa3dc94360366cb7907db8851a75566aaaf3c80507e6f0a8ca35f"
    "0be21703da7b2ce0753a3635d50e9e3b8b8101f407f3778c51db6a852ae8ffabb00"
    "b8df51e3d635b29236d83da54b6d874fd886a83cd16593ea46d3a1ede815b9d1e378"
    "bcba478c4e96e315dac3252c9cd474a58f0c007f620c9269aaccee71661f3445659"
    "0987bd21894d05406fffec3768c03c47543df7a0f2d8b99016c391aaa2d02f2c6bd3"
    "17bf207eb84314dcecf4beabaa06a2968d143bc091731cfb678f87554d9cc601da5d"
    "44ef13a9e0c97469340067cab775ee93dc8cab14d8eaa36f2dc900b92f0ef021944"
    "ead145c363fcdc757c0f0dcadce0771c533b39529b584b9ea3d15a8724e724e75fac"
    "304b12474479db1f3ef296a4865653f17f439f09476b0518beadfd46d3d0f012dd0"
    "845299c00e1ecdfbe0d5a1af2ab39fe6420fe1d9e56e7485473726a93e964205c558"
    "a13637b693d914223b844bc75f4fa91bb41fcd796e8d973b417ab986b5a212c9be33"
    "c49233888dc12184fdc70d91b3f23a9bd9e836fc2a1cd414245ad08500745910807a"
    "c62afdda844da8d69c06a4f8192e9bc128f02a17b01b2e37e043620467f7ee03dfab"
    "04720c8e83209ec83dfcd2a877d3476bdaf70d83056c29311cd596f522085967dffb"
    "95ee63b6b6243088a446e732d80ae685e0033ed61cf44e7e86895b27b198b1512836"
    "6b37879732658633f9a7921bc655974430c8c616f05489fbb0146d846e2a9c4c6800", 16
)
_PRIMES = None  # built lazily, only if a small factor is present


def _small_primes():
    global _PRIMES
    if _PRIMES is None:
        limit = 1000
        bs = bytearray(b"\x01") * limit
        bs[0:2] = b"\x00\x00"
        for i in range(2, 32):
            if bs[i]:
                bs[i * i:limit:i] = b"\x00" * ((limit - 1 - i * i) // i + 1)
        _PRIMES = tuple(i for i in range(limit) if bs[i])
    return _PRIMES


def is_prime(n):
    """Deterministic Miller-Rabin; caller guarantees gcd(n, primorial)=1
    and n > 1 (so n is odd and not divisible by any prime < 1000)."""
    if n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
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


def _backtrack(n, x, ys, steps):
    """Redo one batch step by step; return a proper factor or None."""
    y = ys
    for _ in range(steps):
        y = y * y % n + 1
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
                    d = _backtrack(n, x, ys, lim) if c == 1 else None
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
    r = 1
    pm1_done = False
    while ns:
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
        x = y
        for _ in range(r):
            y = y * y % modulus + 1
        k = 0
        q = 1
        while k < r and ns:
            ys = y
            lim = 128 if r - k > 128 else r - k
            for _ in range(lim):
                y = y * y % modulus + 1
                q = q * (x - y) % modulus
            k += lim
            if gcd(q, modulus) > 1:
                keep = []
                for pos, n in ns:
                    gn = gcd(q, n)
                    if gn == 1:
                        keep.append((pos, n))
                    elif gn == n:
                        d = _backtrack(n, x % n, ys % n, lim)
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
        if r > 1 << 19:
            for pos, n in ns:
                result[pos] = _split_one(n, 2)
            return


def _packed_split(values):
    result = [None] * len(values)
    for start in range(0, len(values), 6):
        chunk = [(i, values[i]) for i in range(start, min(start + 6, len(values)))]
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
            # Cubes are 0, 1 or 8 mod 9; skip the float cube root
            # for the other residues (most values).
            if v % 9 in (0, 1, 8):
                t = round(v ** (1.0 / 3.0))
                if t > 1 and t * t * t == v:
                    v = t
                    mult *= 3
                    continue
                if t > 2 and (t - 1) * (t - 1) * (t - 1) == v:
                    v = t - 1
                    mult *= 3
                    continue
                if (t + 1) * (t + 1) * (t + 1) == v:
                    v = t + 1
                    mult *= 3
                    continue
            if is_prime(v):
                f = all_factors[idx]
                f[v] = f.get(v, 0) + mult
                return
            pending.append((v, mult, idx))
            return

    for idx, x in enumerate(xs):
        n = x
        g = gcd(n, _PRIMORIAL)
        if g > 1:
            factors = all_factors[idx]
            for p in _small_primes():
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
        # Split each distinct composite once, however many inputs or
        # cofactors share it.
        entries = {}
        for v, mult, idx in batch:
            entries.setdefault(v, []).append((mult, idx))
        values = sorted(entries, reverse=True)
        splits = _packed_split(values)
        for v, d in zip(values, splits):
            other = v // d
            for mult, idx in entries[v]:
                classify(d, mult, idx)
                classify(other, mult, idx)

    out = []
    for factors in all_factors:
        result = 1
        for p, e in factors.items():
            if e == 1:
                result *= p + 1
            else:
                result *= (pow(p, e + 1) - 1) // (p - 1)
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
