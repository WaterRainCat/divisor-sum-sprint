# Idea notes

## Where the time goes

Per the rules, a hidden test holds at most ~7 numbers with two prime factors
above 2^28 and ~11 above 2^24; the rest is primes, smooth numbers, prime
powers, squares, medium prime products and primality traps. Profiling a
reference-style implementation (trial division < 1000, Sinclair Miller-Rabin,
per-number Pollard-Brent) on this machine showed three costs, in order:

1. Pollard's rho on the hard semiprimes — ~25 ms per product of two primes
   near 2^31, dominated by the Python loop: two 62-bit mulmods per compare
   step (`y = (y*y+c) % n` and the batch-gcd accumulator `q = q*(x-y) % n`),
   ~650 ns/step.
2. Miller-Rabin on large primes — 7 bases x `pow(a, d, n)` at ~11-14 us per
   base, ~126 us per prime near 2^62; 128 primes is ~16 ms.
3. Trial division by the 168 primes below 1000 — ~22 us per large prime.

## Approaches considered

- **Primorial gcd for small factors (adopted).** One `gcd(X, primorial_1000)`
  costs ~1.6 us, 13x cheaper than the trial-division loop, and factoring the
  gcd tells us which small primes divide X. Larger primorials were measured
  and rejected: primes < 5000 costs ~6.4 us/number and < 10000 ~12 us/number
  in gcd time for every input, while only saving a short rho run on the few
  numbers whose smallest factor lands in that range. Explicitly reducing
  `P % X` first was no faster than `gcd(X, P)`.
- **CRT-packed Pollard-Brent (adopted).** Packing a group of composites into
  one modulus N = product of the group makes one big-int step advance all
  their rho sequences at once (congruences mod each member are preserved).
  Measured step cost grows with packed size (62-bit: ~650 ns for both
  mulmods; 248-bit: ~1.5 us; 434-bit: ~2.8 us), and a group runs until its
  slowest member collides, so groups are formed from similar-sized numbers
  with the packed modulus near 248 bits (four 62-bit numbers). On 7 hard
  semiprimes this took ~104 ms vs ~160 ms per-number. Members drop out of N
  as they split, which keeps the modulus shrinking. Batch-gcd accumulator
  reduced mod N every 4 steps (not every step, not deferred 8+) and
  four-wide loop unrolling each gave ~10% . Brent's advance/compare phases
  at the standard 1:1 ratio beat anchor-only blocks (every step pays the
  accumulator) and skewed ratios (2:1, 1:2, 3:1 all slower). Accumulating
  differences into a list and using `math.prod` was much slower (sequential
  big-int multiplication is quadratic in the batch size). `abs(x-y)` was
  slower than letting the accumulator go negative.
- **Perfect square/cube reduction (adopted).** `math.isqrt` is ~0.12 us and
  removes the whole squares family (a prime square near 2^62 would otherwise
  cost a full rho run to find its root). A float cube root (~0.26 us),
  adjusted and verified exactly, does the same for prime cubes; it can only
  ever miss, never misfire, and a miss just falls through to rho.
- **Miller-Rabin base selection (adopted).** Sinclair's 7 bases are needed
  near 2^62, but below the published strong-pseudoprime bounds fewer
  first-prime bases suffice (3 bases below 25,326,001, ..., 7 below
  341,550,071,728,321), which helps the small/medium test. Bases are skipped
  when `a % m == 0` so a prime equal to a factor of a Sinclair base is not
  misjudged. BPSW (base-2 MR + strong Lucas) was considered: the Lucas
  ladder is ~62 Python-level steps with several mulmods each, measured
  slower than the extra `pow` calls it would replace, and it adds delicate
  code. Batching Miller-Rabin through a packed modulus does not work
  directly because each number needs its own exponent `d = (m-1)/2^r`.
- **Pollard p-1 / ECM with built-in `pow` (rejected).** `pow(a, M, n)` runs
  in C, but for p near 2^31 the smoothness probability of p-1 at any
  affordable bound is a few percent; expected time is worse than rho and the
  tail is bad. ECM in Python pays many mulmods per curve step.
- **Polynomial choice.** The tests plant numbers where `x^2 + 1` from 2
  closes without a factor, so the entry uses `x^2 + 3` from 2 and, on any
  failure, replays the batch for that number (a proper factor may hide
  inside a batch whose product covered both primes at different steps)
  before retrying alone with other constants. No fixed constant is
  systematically faster — step counts varied 400k-580k over the same 7
  semiprimes for different c — so robustness, not the constant, is the point.
- **Duplicates** are factored once; the same X may repeat in a test.

## Profiling notes

- Interpreter start is excluded from the CPU score (null-entry control), so
  imports are kept to `math` and `os` and constants are embedded literals
  (primorial as hex, prime table as a tuple) rather than sieved at runtime.
- Sorting composites descending before grouping keeps hard numbers together;
  mixing a hard semiprime with medium ones makes the medium ones wait at
  packed-step prices and inflates the modulus for the hard one.
- The compare-phase batch size (128) barely matters between 64 and 256;
  128 keeps backtracking cheap when a batch must be replayed.

## Measured results (local, Python 3.12, best of 3, in-process)

Against the reference-style implementation above: public examples
1.12x / 1.59x / 3.37x / 1.64x; 7 hard semiprimes + 121 large primes
116.0 ms vs 213.6 ms (1.84x); 128 primes near 2^62 14.7 vs 16.6 ms;
128 medium semiprimes (factors near 2^20) 25.3 vs 44.3 ms;
128 uniform random 52.1 vs 64.1 ms; 128 smooth 0.9 vs 1.3 ms;
128 prime squares near 2^62 3.2 ms (the reference-style code has no
square check and needs ~4.7 s of rho runs there). Group-size sweep on
7 hard semiprimes: packed target 124 bits 109 ms, 186 bits 107 ms,
248 bits 100 ms, 310 bits 103 ms, 372 bits 110 ms, all-in-one 113 ms —
hence the ~248-bit grouping target with at most 6 members. End-to-end
file-IO wall time including interpreter start: public examples
76-130 ms, synthetic worst case (7 hard + 121 primes) ~212 ms, both far
inside the 1.4 s cap.
