# Divisor Sum Sprint: Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/WaterRainCat/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/WaterRainCat/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![repo](https://img.shields.io/badge/GitHub-WaterRainCat%2Fdivisor--sum--sprint-black)](https://github.com/WaterRainCat/divisor-sum-sprint)
[![license](https://img.shields.io/badge/license-MIT-green)](LICENSE)

Entry for the make.fun bounty
`u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3`:
given N (1..128) integers X with 2 <= X < 2^62, write sigma(X), the sum of
all positive divisors of X, one per line. The program reads
`/input/<id>.in` and writes `/output/<id>.out` (honouring
`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` when set), runs as
`python3 -P -s main.py`, standard library only.

## Algorithm

All numbers are processed together; duplicates are factored once.

1. **Small factors by one gcd.** `gcd(X, P)` where `P` is the product of the
   primes below 1000 (the primorial, embedded as a hex literal) replaces 168
   Python trial divisions with one C-level gcd (~1.6 us vs ~22 us measured).
   Factoring that gcd (squarefree, primes < 1000) reveals exactly which
   small primes divide X; exponents are then counted in X (bit trick for 2).
2. **Perfect powers.** Squares are reduced via `math.isqrt`; cubes via a
   float cube root that is adjusted and verified exactly, so prime squares
   and cubes (a whole hidden-test family) never reach Pollard's rho. A miss
   in the cube check could only cost speed, never correctness.
3. **Deterministic Miller-Rabin.** Leftovers below 10^6 are prime (no factor
   below 1000). Above that, first-prime bases are used below their published
   strong-pseudoprime bounds (2,3,5 below 25,326,001; up to 2..17 below
   341,550,071,728,321) and Sinclair's seven bases
   (2, 325, 9375, 28178, 450775, 9780504, 1795265022), deterministic below
   2^64, above them — so the strong pseudoprimes and Carmichael numbers in
   the tests are all judged composite.
4. **Packed Pollard-Brent.** Remaining composites are grouped by similar
   size (packed modulus near 248 bits) and split simultaneously modulo the
   product of the group: by CRT one big-int step `y = (y*y + c) % N`
   advances every member's rho sequence at once, and a batch gcd against N
   reveals whichever members collided; finished members drop out and N
   shrinks. Inner loops are unrolled four-wide and the batch-gcd
   accumulator is reduced mod N only every four steps. If a polynomial
   closes a cycle mod n without a factor (the `x^2 + 1` traps), the batch
   is replayed for that n to look for a proper factor inside it, and the
   number is retried alone with another constant. Split parts re-enter the
   pipeline (square/cube/Miller-Rabin checks), so prime powers and
   multi-prime products are handled uniformly.
5. **Sigma** is assembled exactly in Python integers from the prime
   exponents, `prod (p^(e+1) - 1) / (p - 1)`, so sums past 2^64 are exact.

## Benchmarks

Measured locally (Python 3.12, shared VM; grader runs Python 3.13) against a
reference-style implementation (trial division by primes < 1000, Sinclair
Miller-Rabin, per-number Pollard-Brent with gcd every 128 steps), best of 3,
in-process factoring time excluding interpreter start:

| case | n | this entry | reference-style | speedup |
|---|---|---|---|---|
| public ex1 (short) | 7 | 27.1 ms | 30.5 ms | 1.12x |
| public ex2 (edges) | 23 | 54.5 ms | 86.8 ms | 1.59x |
| public p1 (practice) | 49 | 26.6 ms | 89.7 ms | 3.37x |
| public p2 (full) | 128 | 60.8 ms | 99.6 ms | 1.64x |
| 7 hard semiprimes + 121 primes near 2^62 | 128 | 116.0 ms | 213.6 ms | 1.84x |
| 128 primes near 2^62 | 128 | 14.7 ms | 16.6 ms | 1.13x |
| 128 smooth numbers | 128 | 0.9 ms | 1.3 ms | 1.40x |
| 128 prime squares near 2^62 | 128 | 3.2 ms | 4703.8 ms | (no square check in ref-style) |
| 128 semiprimes, factors near 2^20 | 128 | 25.3 ms | 44.3 ms | 1.75x |
| 128 uniform random below 2^62 | 128 | 52.1 ms | 64.1 ms | 1.23x |

End-to-end through the file-IO entry point (wall time including interpreter
start): the four public examples pass in 76-130 ms each, and a synthetic
worst case at the stated hardness bound (7 semiprimes with both factors
near 2^31 plus 121 primes near 2^62, N = 128) in about 212 ms — well inside
the 1.4 s per-case cap.

## Tests

`python3 test_main.py` checks: brute force for 2..1999, known large values
(including 2^62 - 1, the largest prime below 2^62, Carmichael 561, strong
pseudoprimes 2047 and 3215031751, the `x^2 + 1` rho trap 2789*1277, prime
squares and 3^39), the four public examples through the real file-IO path,
and the synthetic worst case above. During development the entry was also
verified on 454 randomly constructed numbers with known factorisations
(hard semiprimes, prime powers, smooth numbers, medium prime products,
small-times-large, large primes) and on published strong pseudoprimes /
Carmichael numbers against an independent factoriser.
