# Changelog of `qgen`

## v8.1 (25 December 2026)

Without the new option `--rkey`, the output is identical to v7 and v8 (`tests/compare_v7_v8.sh`,
including `full`).

**Joint selection of discriminants by score and |D| (`--rkey G`).** Let r = |D|(L−1)²/(4X²), the
size of |D| relative to the largest discriminant that can carry a block of length L with values
up to X (r ≤ 1 for D < 0, r ≤ 4 for D > 0). With `--rkey G` the modes `top` and `deep` rank
discriminants by

    key(D) = score(D) − G·ln(r + E),   E = 0.001 (option --reps),

and `--score`/`--top` refer to the key. G = 0 (the default) is the old ranking.

Reason: a case–control study at L = 24, 28 and 30 (all blocks found by complete searches against
a uniform sample of admissible D) gives a chance of a block that grows like exp(0.8·score) and
falls like r^(−1.2 … −1.5). Blocks are therefore spread roughly evenly over ln|D|, while each
decade of |D| costs ten times more to search. Half of all blocks lie at r ≤ 0.01. G = 1.5 is
the ratio of the two fitted coefficients at L = 24.

**New mode `plan`.** `qgen plan --L 41 --X 4000000000 --rkey 1.5` estimates, from an
importance-weighted sample of admissible D:
- the number of admissible D;
- the cost of `processD` on this machine, timed on a subsample stratified by sign, score and r;
- the cost of scanning the wheel.

For a range of budgets it then prints the best bound `--dhi` with its key threshold, and the best
score-only rule for comparison. The yield it reports is a model estimate (chance ∝ exp(0.8·key)),
not a guarantee.

Measured with real runs (2 threads), at about equal time:

| L, X (all blocks) | plain `--top 1` | score + best \|D\| bound | `--rkey 1.5`, threshold from `plan` |
|---|---|---|---|
| 30, 3·10^6 (46) | 29 blocks, 224 s | 41 blocks, 227 s | **43 blocks, 245 s** (plan predicted 93.8 % = 43.1) |
| 28, 10^6 (61) | 44 blocks, 47 s | 57 blocks, 39 s | **60 blocks, 41 s** (plan predicted 95.5 % = 58.3) |

The known records also rank much higher by the key than by the score at their own heights:
- L = 37: top 1.4 % by score, top 0.014 % by key;
- L = 39: top 0.27 % by score, top 0.05 % by key.

**Smaller changes.**
- `form()` starts the sieve at the first prime above L. It used to skip the primes ≤ L one by one
  for every form; this saves 5.6 % of the instructions in `processD` at L = 41 (callgrind).
- `info D --X N` prints r and the key.
- The selftest has a new case: top 1 % with `--rkey 1.5` at L = 34, X = 3·10^5 finds all 5 runs of
  the complete search, while plain top 1 % finds 4.

**Input checks (no effect on valid runs).**
- The limit `Umax < 2^31` is checked before the tables are allocated, so an oversized `--X` stops
  with the message instead of running out of memory.
- `--T` with more than 32 primes in (L, T] is rejected in every mode. It used to overflow a
  32-entry buffer in `processD` (in v7 as well); the default T = 2L + 1 was never affected.
- `plan` checks `--T` like the search modes (T ≥ L + 1 and X > T), stops with a message when
  there is no admissible D instead of sampling forever, and prints non-default `--reps` and `--T`
  in the command it suggests.

## v8 (25 December 2026)

Speed-up only. The output of v8 (every reported run and every counter of the `STATS` line) is
identical to v7; `tests/compare_v7_v8.sh` checks this on 15 configurations (17 with `full`),
including the searches that find the known blocks of lengths 37 and 39. Version 7, which produced all
results in the paper, is kept unchanged in `src/archive/qgen_v7.cpp`.

Measured on `qgen top --L 41`, top 1 % of discriminants (Intel Xeon, 2 threads; time without the
2.5–4 s table initialisation, which is negligible in real portions):

| portion | v7 | v8 | speed-up |
|---|---|---|---|
| X = 6·10^8, \|D\| in (4·10^13, 4·10^13 + 10^9] | 36.9 s | 12.9 s | 2.9× |
| X = 10^9, \|D\| in (7·10^12, 7·10^12 + 2·10^8] | 13.6 s | 4.4 s | 3.1× |

Changes, in order of effect:

1. **Memory access in `roots()`.** The prime-power components of u were stored in four separate
   arrays of 8-byte values (about 110 MB); the first access to them was the hottest line of the
   profile. They are now packed in one 16-byte record per component (about 62 MB), and the
   candidates u that pass the cheap filters are processed in batches of 16 whose records are
   prefetched first.
2. **Square roots in `roots()`.**
   - Modulo 2^k and modulo powers of ramified primes, v7 tried every x < m. v8 computes all roots
     explicitly (`sqrtPP`: valuation of N, Hensel lifting, the four roots modulo 2^k).
   - Modulo primes 2^16 < q < 2^26 (the large prime factor of u), one Montgomery exponentiation gives
     both the residuosity test and the root: the (p+1)/4 formula for p ≡ 3 (mod 4), Atkin's formula
     for p ≡ 5 (mod 8), Tonelli–Shanks only for p ≡ 1 (mod 8).
   - sqrt(N) mod q is memoised per thread for the current discriminant.
   - The Euler criterion is replaced by the Jacobi symbol, and 128-bit divisions by 64-bit ones.
3. **`intervals()`.** The ends of the value interval are found from the real roots, with an exact
   integer correction, instead of walking from the middle one step at a time. The libm calls
   `floorl` and `ceill` are replaced by exact inline versions.
4. **`form()` sieve.** D mod p and sqrt(D) mod p are cached per discriminant; residues of a, b, c
   modulo p use a double-precision reciprocal (exact for |x| < 2^52, with a fallback).
5. **Search loop.** Blocks of discriminants with |D| ≤ `--dlo` are no longer visited (v7 visited
   and skipped them one by one, which was noticeable only for high portions on few threads).

New requirement: `Umax = 4X/(L−1)²` must be below 2^31. This always holds in practice (larger
values would need more than 8 GB for the tables), and `qgen` stops with a message otherwise.

Memory: about 5 % less than v7, plus about 1.5 MB per thread for the memo at X = 10^9.

## v7 (November 2026)

Version used for the paper; see `REVIEW.md`.
