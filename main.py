#!/usr/bin/env python3
"""Divisor-sum solver for batches of integers below 2**62.

Pipeline: strip small prime factors with primorial gcd chunks, settle
primes with a deterministic Miller-Rabin test for 64-bit inputs, peel off
perfect powers, try staged Pollard p-1 on the largest remaining composite
components (the exponentiations run in C through built-in pow), and split
whatever is left with Pollard-Brent runs that advance several moduli at
once through their product (CRT packing), so one Python loop iteration
does the work of a whole group.
"""

import os
import sys
from math import gcd, isqrt, prod

# --------------------------------------------------------------------------
# Small primes, built once at start-up with a bytearray sieve.
# --------------------------------------------------------------------------

def _sieve(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for cand in range(2, isqrt(limit) + 1):
        if flags[cand]:
            start = cand * cand
            flags[start::cand] = b"\x00" * ((limit - start) // cand + 1)
    return [value for value in range(limit + 1) if flags[value]]


PRIMES = _sieve(10000)
_SMALL = [p for p in PRIMES if p <= 2000]

# Primorial chunks over the primes up to 2000: sixteen primes per chunk
# keeps each gcd cheap while making it easy to name the factors a chunk
# turns up.
STRIP_CHUNKS = []
for _begin in range(0, len(_SMALL), 16):
    _group = tuple(_SMALL[_begin:_begin + 16])
    STRIP_CHUNKS.append((prod(_group), _group))

# Deterministic Miller-Rabin bases for every integer below 2**64.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

# Pollard p-1 stage bounds; components at least this many bits are worth
# an exponentiation attempt before resorting to rho.
P1_BOUNDS = (2000, 6000, 10000)
P1_MIN_BITS = 52
GROUP_SIZE = 4
RHO_BATCH = 128


def is_prime(n):
    """Deterministic primality for n < 2**64 (n odd, no tiny factors)."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    odd_part = n - 1
    twos = (odd_part & -odd_part).bit_length() - 1
    odd_part >>= twos
    for base in MR_BASES:
        base %= n
        if base == 0:
            continue
        value = pow(base, odd_part, n)
        if value == 1 or value == n - 1:
            continue
        for _ in range(twos - 1):
            value = value * value % n
            if value == n - 1:
                break
        else:
            return False
    return True


def strip_small_factors(n, exponents):
    """Remove every prime factor <= 2000 from n, recording exponents."""
    rest = n
    for chunk_product, chunk_primes in STRIP_CHUNKS:
        if rest == 1:
            break
        shared = gcd(rest, chunk_product)
        if shared == 1:
            continue
        for prime in chunk_primes:
            if shared == 1:
                break
            if prime * prime > shared:
                prime = shared  # the leftover shared part is itself prime
            elif shared % prime:
                continue
            count = 0
            while rest % prime == 0:
                rest //= prime
                count += 1
            exponents[prime] = count
            while shared % prime == 0:
                shared //= prime
    return rest


def perfect_power(n):
    """Return (root, exponent) if n is a cube or fifth power, else None.

    Squares are handled by the caller with isqrt; higher prime exponents
    cannot occur once small factors are stripped, because the root would
    be at most 2000 and its prime factors would already be gone.
    """
    for exponent in (3, 5):
        root = round(n ** (1.0 / exponent))
        while (root + 1) ** exponent <= n:
            root += 1
        while root ** exponent > n:
            root -= 1
        if root > 1 and root ** exponent == n:
            return root, exponent
    return None


_RATIOS = None


def _stage_ratios():
    """Exponent ratios between successive lcm(1..bound) stage exponents.

    Computed once and cached: split components re-enter the p-1 round in
    later passes, and rebuilding the stage exponents each time would cost
    a few milliseconds of big-integer work per pass.
    """
    global _RATIOS
    if _RATIOS is not None:
        return _RATIOS
    ratios = []
    previous = 1
    for bound in P1_BOUNDS:
        stage = 1
        for prime in PRIMES:
            if prime > bound:
                break
            power = prime
            while power * prime <= bound:
                power *= prime
            stage *= power
        ratios.append(stage // previous)
        previous = stage
    _RATIOS = ratios
    return ratios


def p_minus_one_round(members):
    """Staged Pollard p-1 over packed groups.

    members: list of component tuples (owner, value, scale, tries).
    Returns (splits, unsolved) where splits maps a member position to a
    proper factor.  The running base 2**lcm(1..bound) mod value is carried
    between stages and recombined across each group with CRT, so every
    stage is a single built-in pow per group of four.
    """
    ratios = _stage_ratios()
    # Each entry: [position, value, current base]
    alive = [[pos, member[1], 2] for pos, member in enumerate(members)]
    splits = {}
    unsolved = []
    for ratio in ratios:
        if not alive:
            break
        alive.sort(key=lambda entry: entry[1], reverse=True)
        carried = []
        for begin in range(0, len(alive), GROUP_SIZE):
            group = alive[begin:begin + GROUP_SIZE]
            combined = group[0][2] % group[0][1]
            modulus = group[0][1]
            for _, value, base in group[1:]:
                step = ((base - combined) * pow(modulus, -1, value)) % value
                combined += modulus * step
                modulus *= value
            raised = pow(combined, ratio, modulus)
            for pos, value, _ in group:
                new_base = raised % value
                factor = gcd(new_base - 1, value)
                if factor == 1:
                    carried.append([pos, value, new_base])
                elif factor == value:
                    unsolved.append(pos)  # both sides smooth; rho decides
                else:
                    splits[pos] = factor
        alive = carried
    unsolved.extend(entry[0] for entry in alive)
    return splits, unsolved


def _backtrack(start, anchor, modulus, width, curve):
    """Replay one batch modulo a single component to isolate its factor."""
    point = start % modulus
    fixed = anchor % modulus
    for _ in range(width):
        point = (point * point + curve) % modulus
        factor = gcd(fixed - point, modulus)
        if factor > 1:
            return factor if factor < modulus else None
    return None


def packed_brent(values, variant):
    """Pollard-Brent on several moduli simultaneously via their product.

    The polynomial sequence modulo the product projects onto the sequence
    modulo each component, so collisions modulo any hidden prime factor
    surface in the batch gcd.  When a component splits it is removed and
    the run continues for the rest with the projected state, preserving
    the progress already made.  Returns a list of proper factors or None
    per input value.
    """
    answers = [None] * len(values)
    alive = list(range(len(values)))
    modulus = prod(values)
    curve = 1 + variant
    point = (2 + variant) % modulus
    span = 1
    while alive and span <= 1 << 19:
        anchor = point
        left = span
        while left >= 4:
            point = (point * point + curve) % modulus
            point = (point * point + curve) % modulus
            point = (point * point + curve) % modulus
            point = (point * point + curve) % modulus
            left -= 4
        while left:
            point = (point * point + curve) % modulus
            left -= 1
        offset = 0
        while offset < span and alive:
            width = RHO_BATCH if span - offset > RHO_BATCH else span - offset
            offset += width
            batch_start = point
            acc = 1
            left = width
            while left >= 4:
                point = (point * point + curve) % modulus
                acc = acc * (anchor - point) % modulus
                point = (point * point + curve) % modulus
                acc = acc * (anchor - point) % modulus
                point = (point * point + curve) % modulus
                acc = acc * (anchor - point) % modulus
                point = (point * point + curve) % modulus
                acc = acc * (anchor - point) % modulus
                left -= 4
            while left:
                point = (point * point + curve) % modulus
                acc = acc * (anchor - point) % modulus
                left -= 1
            common = gcd(acc, modulus)
            if common == 1:
                continue
            survivors = []
            for pos in alive:
                value = values[pos]
                if gcd(common, value) == 1:
                    survivors.append(pos)
                    continue
                factor = _backtrack(batch_start, anchor, value, width, curve)
                if factor is not None:
                    answers[pos] = factor
                # A full-modulus collision drops the component from this
                # run; the caller retries it with a different curve.
            alive = survivors
            if alive:
                modulus = prod(values[pos] for pos in alive)
                anchor %= modulus
                point %= modulus
        span *= 2
    return answers


def solve(values):
    """Return the divisor sum of each value in the list."""
    exponents = [dict() for _ in values]
    # Pending components: (owner index, value, exponent scale, rho tries)
    pending = []
    for owner, value in enumerate(values):
        rest = strip_small_factors(value, exponents[owner])
        if rest > 1:
            pending.append((owner, rest, 1, 0))

    while pending:
        hard = []
        # Entries appended to pending during this pass are classified in
        # the same pass; they are strictly smaller than their parent, so
        # the pass always terminates.
        for owner, value, scale, tries in pending:
            root = isqrt(value)
            if root * root == value:
                pending.append((owner, root, scale * 2, tries))
                continue
            if is_prime(value):
                book = exponents[owner]
                book[value] = book.get(value, 0) + scale
                continue
            power = perfect_power(value)
            if power is not None:
                base, exponent = power
                pending.append((owner, base, scale * exponent, tries))
                continue
            hard.append((owner, value, scale, tries))
        pending = []
        if not hard:
            break

        large = [member for member in hard if member[1].bit_length() >= P1_MIN_BITS]
        small = [member for member in hard if member[1].bit_length() < P1_MIN_BITS]
        rho_queue = list(small)
        if large:
            splits, unsolved = p_minus_one_round(large)
            for pos, factor in splits.items():
                owner, value, scale, tries = large[pos]
                pending.append((owner, factor, scale, tries))
                pending.append((owner, value // factor, scale, tries))
            rho_queue.extend(large[pos] for pos in unsolved)

        rho_queue.sort(key=lambda member: member[1], reverse=True)
        for begin in range(0, len(rho_queue), GROUP_SIZE):
            group = rho_queue[begin:begin + GROUP_SIZE]
            variant = max(member[3] for member in group)
            factors = packed_brent([member[1] for member in group], variant)
            for member, factor in zip(group, factors):
                owner, value, scale, tries = member
                if factor is None:
                    pending.append((owner, value, scale, tries + 1))
                else:
                    pending.append((owner, factor, scale, tries))
                    pending.append((owner, value // factor, scale, tries))

    return [
        prod((prime ** (count + 1) - 1) // (prime - 1)
             for prime, count in book.items())
        for book in exponents
    ]


def parse_values(text):
    numbers = [int(token) for token in text.split()]
    if not numbers:
        return []
    count = numbers[0]
    if 0 <= count <= len(numbers) - 1:
        return numbers[1:1 + count]
    return numbers[1:] if len(numbers) > 1 else numbers


def main():
    input_dir = "/input"
    if os.path.isdir(input_dir):
        names = sorted(name for name in os.listdir(input_dir)
                       if name.endswith(".in"))
        if names:
            os.makedirs("/output", exist_ok=True)
            for name in names:
                with open(os.path.join(input_dir, name)) as handle:
                    values = parse_values(handle.read())
                answers = solve(values)
                out_path = os.path.join("/output", name[:-3] + ".out")
                with open(out_path, "w") as handle:
                    handle.write("\n".join(map(str, answers)))
                    if answers:
                        handle.write("\n")
            return
    values = parse_values(sys.stdin.read())
    answers = solve(values)
    sys.stdout.write("\n".join(map(str, answers)))
    if answers:
        sys.stdout.write("\n")


if __name__ == "__main__":
    main()
