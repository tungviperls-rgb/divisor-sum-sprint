[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/tungviperls-rgb/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/tungviperls-rgb/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

# Divisor Sum Sprint: Fastest Python

Reads `N` (1..128) followed by `N` integers `X` (2..4611686018427387903) from
stdin and prints, for each `X`, the sum of all its positive divisors.

## Algorithm

Pure Python 3, optimised for CPU time:

1. **Trial division** by all primes below 1000 — smooth composites and prime
   powers are stripped immediately, with repeated factors counted.
2. **Deterministic Miller-Rabin** for `n < 2^64` using the known 7-base set
   `(2, 325, 9375, 28178, 450775, 9780504, 1795265022)` with built-in
   `pow(a, d, n)`, so large primes are confirmed in microseconds.
3. **Pollard's rho (Brent variant)** with batch GCD (`m = 128`) and
   deterministic polynomial constants for hard semiprimes — no recursion,
   local-variable binding in the hot loop.
4. Sigma is computed from the prime factorisation; duplicate inputs are
   cached; I/O is a single buffered read and a single joined write.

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
