[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/tungviperls-rgb/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/tungviperls-rgb/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

# Divisor Sum Sprint: Fastest Python (v2)

Reads `N` (1..128) followed by `N` integers `X` (2..4611686018427387903)
and prints, for each `X`, the sum of all its positive divisors. Under the
make.fun harness it reads `/input/<id>.in` and writes `/output/<id>.out`;
otherwise it uses stdin/stdout.

Bounty: https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3

## Algorithm (v2, faster than v1)

Pure Python 3, optimised for CPU time:

1. **Primorial-gcd stripping** — small factors (< 1000) are found with one
   C-implemented `gcd(X, primorial)` instead of 168 Python trial divisions;
   the gcd says exactly which small primes to extract.
2. **Perfect powers** — squares via `isqrt`, cubes via a float cube root
   (verified exactly), so prime powers never reach Pollard rho.
3. **Deterministic Miller-Rabin**, tiered by size (4 bases below
   3215031751, 7 prime bases below 341550071728321, Sinclair's 7-base set
   for the rest of < 2^64) with built-in `pow(a, d, n)`.
4. **Packed Pollard-Brent** — four composite remainders are factored at
   once: their residues live in one integer modulo `M = n1*n2*n3*n4`
   (CRT packing), so each rho iteration advances all four walks with C
   big-int arithmetic. `gcd(q, M)` every 128 steps resolves which
   component split; survivors keep their Brent phase with `M` reduced.
5. **Packed Pollard p-1** — after ~2048 rho iterations without a split,
   one `pow(2, lcm(1..5000), M)` stage splits semiprimes whose `p - 1`
   is 5000-smooth; rho then resumes for the rest.

Sigma is computed from the prime factorisation; duplicate inputs are
cached; I/O is a single buffered read and a single joined write.

## Benchmark vs v1

Median of interleaved subprocess runs (startup included), same machine:

| Case (128 numbers)        | v1       | v2       | Speedup |
|---------------------------|----------|----------|---------|
| Hard semiprimes ~2^62     | 2282.8ms | 1697.5ms | 1.34x   |
| Mixed (hidden-test-like)  |  209.9ms |  185.9ms | 1.13x   |
| Public example p2-full    |  137.9ms |  120.3ms | 1.15x   |
| Prime powers / squares    | 1091.7ms |   61.7ms | 17.69x  |
| Large primes              |   45.5ms |   46.8ms | 0.97x   |
| Smooth composites         |   28.9ms |   31.8ms | 0.91x   |

Correctness: all 4 public kit examples match exactly; brute-force check
for every X in 2..1999; edge cases (2, 2^62-1, pseudoprimes, prime
powers) and 128 random values match v1.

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
