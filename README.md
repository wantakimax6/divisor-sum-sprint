# Divisor Sum Sprint: Fastest Python

[![make.fun bounty](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/wantakimax6/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/wantakimax6/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the make.fun bounty
[Divisor Sum Sprint: Fastest Python](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3):
given N (1 to 128) and N integers X with 2 <= X <= 2^62 - 1, print
sigma(X), the sum of all positive divisors of X, one per line. Entries
that pass every hidden test are ranked by CPU time, least wins.

## How it runs

`main.py` at the repository root is the whole program, Python 3.13,
standard library only. As the competition requires, it reads the single
file in `/input` (`/input/<id>.in`) and writes `/output/<id>.out`. With
no `/input` directory it falls back to standard input and output, as the
original brief describes:

```sh
printf '3\n2\n12\n999999937\n' | python3 -P -s main.py
# 3
# 28
# 999999938
```

## Algorithm

sigma is multiplicative, so the job is factoring each X fast and
multiplying the geometric sums `1 + p + ... + p^e` over its prime
powers. The factoriser is layered so each kind of input meets the
cheapest test that can settle it:

1. **Small factors.** The factor 2 is stripped with bit tricks. One gcd
   against the primorial (the product of the odd primes up to 1000,
   reduced modulo X in C) tells whether any small odd prime divides X
   at all; only then are chunk products of those primes probed, and
   only the primes in a hit chunk are trial-divided. Smooth numbers
   finish here, and a large prime pays one modular reduction and one
   gcd instead of 167 trial divisions.
2. **Squares.** A perfect square is caught by the C integer square
   root, so p^2 with p near 2^31 never reaches Pollard's rho.
3. **Primality.** Deterministic Miller-Rabin: small prime bases below
   341,550,071,728,321 (the smallest strong pseudoprime to the first
   seven prime bases, with fewer bases for smaller X by the
   Sorenson-Webster thresholds), and the seven bases
   2, 325, 9375, 28178, 450775, 9780504, 1795265022 above it, which
   decide every integer below 2^64. Every base is a C modular
   exponentiation, so planted strong pseudoprimes and Carmichael
   numbers are judged correctly.
4. **Prime powers.** Cubes and fifth powers are caught by a
   floating-point root estimate verified with exact integer powers.
5. **Hard composites.** Pollard's rho with Brent's cycle search and
   batched gcd (a gcd every 128 steps) runs first and settles any
   factor up to a few million almost immediately. Interleaved with it,
   Pollard's p-1 method is tried in two stages: one C modular
   exponentiation `2^lcm(1..2000) mod X`, later extended to
   `lcm(1..6000)`, splits X whenever p-1 or q-1 is smooth at that
   bound, which holds for a substantial share of hard semiprimes and
   costs far less than the rho search it replaces. Each stage waits
   until Brent's search has run long enough that a cheap factor would
   already have appeared, so the exponentiations are not wasted on
   easy composites. Brent resumes where it left off after each stage
   and retries with the next polynomial constant if a cycle ever
   closes without a factor, so inputs built to defeat `x^2 + 1` from 2
   are still factored.

Results are cached per distinct X, input is parsed in one split, and
the output is joined once. There is no randomness, so repeated runs
write identical bytes.

## Verification

- All four public examples from the competition kit (short example,
  edge numbers, practice, and the full 128-number test) match the
  reference outputs exactly, including in `/input` to `/output` mode
  run from a different working directory with standard input closed.
- sigma agrees with brute-force divisor enumeration for every X from
  2 to 5000 and for random X below 10^7.
- sigma agrees with an independent reference factoriser (trial
  division, Miller-Rabin to the first 12 prime bases, Floyd's rho) on
  the known trap cases (strong pseudoprimes 2047, 3215031751,
  341550071728321, 3825123056546413051, 585226005592931977, Carmichael
  number 561, prime powers 2^61, 3^39, squares of primes near 2^31,
  2^62 - 1, the largest prime below 2^62), on 400 constructed products
  of prime powers whose sigma is known from the construction, and on
  200 uniform random 62-bit integers.

`test_sigma.py` runs a self-contained subset of these checks:

```sh
python3 test_sigma.py
```

## Benchmarks

Local machine, Python 3.12, in-process `sigma` over 128 numbers of each
kind (interpreter start excluded). The hard-semiprime rows are stress
tests, not test shapes: the competition caps each hidden test at about
seven numbers with both prime factors above 2^28, so a single hard
semiprime at roughly 18 ms here is the unit that matters.

| Input (128 numbers) | Time |
| --- | ---: |
| Hard semiprimes, factors near 2^31 | 2321 ms |
| Semiprimes, factors near 2^28 and 2^34 | 1321 ms |
| Primes near 2^62 | 14 ms |
| Primes near 2^31 | 3 ms |
| Uniform draws below 2^62 | 73 ms |
| Prime squares, primes near 2^31 | 3 ms |
| Numbers p^2 q, p near 2^20, q near 2^22 | 143 ms |
| Products, prime near 2^20 by prime near 2^42 | 103 ms |

Against a reference-style baseline built from the competition's own
description (trial division by the primes below 1000, Miller-Rabin to
the seven 64-bit bases, Pollard-Brent with a gcd every 128 steps) on
the same generated inputs, this program was about 1.2x faster on hard
semiprimes, 1.1x on primes near 2^62, 2.4x on primes near 2^31, 1.2x
on uniform draws, and orders of magnitude faster on prime squares,
while staying within a few percent on smooth numbers.

## License

MIT, see [LICENSE](LICENSE).
