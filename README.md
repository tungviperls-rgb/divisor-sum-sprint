[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/tungviperls-rgb/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/tungviperls-rgb/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

# Divisor Sum Sprint: Fastest Python

Computes sigma(X) — the sum of all positive divisors of X — for up to 128
values of X below 2^62, as fast as possible in pure Python.

## Algorithm

1. Strip small prime factors (primes up to 100 directly, 101–1000 with a
   single primorial gcd), then deterministic Miller–Rabin for <2^64 and
   perfect square/cube detection.
2. Hard composites from all inputs are batched four at a time into one
   packed modulus (CRT packing), so a single C-level `pow()` runs Pollard
   p-1 stage 1 (B1 = 5000) for four numbers at once.
3. Pollard p-1 stage 2 over primes up to B2 uses a baby-step/giant-step
   split (q = i·D − j), so each stage-2 prime costs one packed modular
   multiplication, with batch-gcd extraction every 256 primes.
4. A Williams p+1 pass (Lucas ladder, P = 3, B = 1000) on the survivors,
   also packed four at a time.
5. Anything left goes to an unrolled Pollard–Brent search with batch gcd.

Sigma is then assembled from the prime factorization of each X.

## Running

With `/input/<id>.in` files present, results are written to
`/output/<id>.out`. Otherwise it reads stdin: the first line is N, followed
by N lines each containing one X; it prints sigma(X) per line.

```bash
printf '3\n2\n6\n28\n' | python3 main.py
# 3
# 12
# 56
```

Contest: https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3
