[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/tungviperls-rgb/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/tungviperls-rgb/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

# divisor-sum-sprint

Fast divisor sums σ(X) for batches of up to 128 integers below 2^62, in
pure Python 3 with no dependencies.

Input is either files in `/input` (`<id>.in`, answered in
`/output/<id>.out`) or stdin; in both cases the first integer is the
count N followed by N values, and each answer is printed on its own line.

## Run it

```sh
python3 main.py < input.txt
```

## How it works

1. **Small factors first.** Prime factors up to 2000 are stripped with
   primorial-gcd chunks (sixteen primes per chunk), which settles smooth
   inputs almost entirely in C-implemented gcd calls.
2. **Primes.** Remaining components are tested with the deterministic
   seven-base Miller–Rabin set for integers below 2^64.
3. **Perfect powers.** Squares are peeled with `isqrt`, cubes and fifth
   powers with float-root estimates corrected exactly; the exponent scale
   is carried along so σ is computed from the true prime exponents.
4. **Staged Pollard p−1.** Composite components of at least 52 bits go
   through p−1 stages at bounds 2000, 6000 and 10000
   (exponent lcm(1..bound)). The running base is carried between stages
   and recombined across groups of four components with CRT, so each
   stage is a single built-in `pow` per group — the heavy arithmetic runs in
   C. Staging also separates the case where both prime factors are
   smooth at the final bound. On random 31-bit prime factors this stage
   alone splits roughly a third of hard semiprimes.
5. **Packed Pollard–Brent.** Whatever survives is split by Brent rho runs
   that advance four moduli at once through their product: the sequence
   modulo the product projects onto each component, batch gcds reveal
   collisions modulo any hidden prime factor, split components are
   removed and the run continues with the projected state instead of
   restarting. Inner loops are unrolled four steps at a time.

## Verification and local benchmarks

Correctness checked against brute force for every X in [2, 3000), edge
cases (2, 2^61−1, 2^62−1, the strong pseudoprime 3215031751, prime
squares/cubes/fifth powers, 2^61, 3^39), and 128 random 62-bit values.

Median wall times for 128 values per batch (local machine, Python 3.12,
process start included), against the previous version of this entry:

| batch | this version | previous | speedup |
|---|---|---|---|
| hard semiprimes (~2^62) | 1.62 s | 1.83 s | 1.13x |
| mixed primes/semiprimes/powers/smooth | 0.40 s | 0.46 s | 1.14x |
| random 62-bit | 0.11 s | 0.10 s | 0.87x |
| 62-bit primes | 0.047 s | 0.045 s | 0.94x |

The p−1 stage is deliberately tuned for the hard semiprime case, which
dominates total CPU time; on random inputs, where rho usually finds a
modest factor quickly, it costs a few milliseconds.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
