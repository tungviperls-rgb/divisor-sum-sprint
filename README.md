[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/tungviperls-rgb/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/tungviperls-rgb/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

# Divisor Sum Sprint: Fastest Python (v3)

Reads `N` (1..128) followed by `N` integers `X` (2..4611686018427387903)
and prints, for each `X`, the sum of all its positive divisors. Under the
make.fun harness it reads `/input/<id>.in` and writes `/output/<id>.out`;
otherwise it uses stdin/stdout.

Bounty: https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3

## Algorithm (v3, faster than v2)

Pure Python 3, optimised for CPU time:

1. **Primorial-gcd stripping** — small factors (< 1000) are found with one
   C-implemented `gcd(X, primorial)` instead of 168 Python trial divisions.
   The primorial is a hex literal; the small-prime sieve is built lazily,
   only if some input actually has a factor below 1000.
2. **Perfect powers** — squares via `isqrt`, cubes via a float cube root
   (guarded by the cube residues 0/1/8 mod 9, verified exactly), tested
   before Miller-Rabin so prime powers never pay for a primality base.
3. **Deterministic Miller-Rabin**, tiered by size (4 bases below
   3215031751, 5 below 2152302898747, 7 prime bases below
   341550071728321, Sinclair's 7-base set for the rest of < 2^64) with
   built-in `pow(a, d, n)`.
4. **Packed Pollard-Brent, six at a time** — six composite remainders are
   factored at once: their residues live in one integer modulo
   `M = n1*...*n6` (CRT packing), so each rho iteration advances all six
   walks with C big-int arithmetic. Each phase advances `r` steps, then
   checks `r` steps against the phase snapshot (step differences in
   `[r, 2r]`), with `gcd(q, M)` every 128 steps; the modulus shrinks as
   components split. Duplicate pending composites are split once.
5. **Packed Pollard p-1, retuned** — when the Brent phase reaches
   `r = 2048` (~4096 rho steps, so unbalanced semiprimes split by rho
   first), one `pow(2, lcm(1..3000), M)` stage splits survivors whose
   `p - 1` is 3000-smooth; rho then resumes for the rest.

Sigma is computed from the prime factorisation (`p + 1` for exponent 1);
duplicate inputs are cached; I/O is a single buffered read and a single
joined write.

## Benchmark vs v2

Median of interleaved in-process runs, same machine, identical inputs
(hard semiprimes are products of two 31-bit primes; mixed is
32 hard semiprimes + 32 large primes + 68 prime powers/smooth):

| Case                  | v2       | v3       | Speedup |
|-----------------------|----------|----------|---------|
| Hard semiprimes x128  | 1851.8ms | 1756.5ms | 1.05x   |
| Hard semiprimes x64   |  876.4ms |  812.7ms | 1.08x   |
| Mixed x128            |  449.7ms |  436.1ms | 1.03x   |
| Unbalanced 26/36-bit x64 | 254.9ms | 223.3ms | 1.14x |
| Random x128           |   52.5ms |   46.4ms | 1.13x   |
| Large primes x64      |    7.2ms |    7.3ms | 1.00x   |
| Prime powers x34      |    0.7ms |    0.5ms | 1.34x   |
| Smooth composites x32 |    0.8ms |    0.6ms | 1.37x   |

Subprocess runs (startup included) agree: hard semiprimes x128
1875.2ms vs 1821.3ms, mixed x128 476.1ms vs 461.8ms.

Correctness: brute-force check for every X in 2..2999; edge cases
(2, 2^61, 2^62-1, 3^38, prime squares/cubes, 2^61-1, pseudoprimes
including 3825123056546413051) and 128 random values match v2 exactly.

## Run

```bash
python3 main.py < input
```

Example input:

```text
3
2
12
4611686018427387903
```

<sub>Entered on [make.fun](https://make.fun/?ref=hvyk3bng&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
