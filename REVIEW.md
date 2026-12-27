# Code review of `qgen` v7 (December 2026)

Scope: `src/qgen.cpp` (v7, SHA-256 `f0a8a293…36b0f9`) and `src/bf.cpp`.
The source is published **exactly as it produced the results in the paper**; the findings below are
documented rather than fixed, so that every number in the paper can be reproduced with the same code.

## 1. What was checked

| Check | Result |
|---|---|
| Build with `g++ -O3 -march=native -std=c++17 -pthread -Wall -Wextra` (GCC, Linux) | builds; only `-Wmisleading-indentation` warnings (see 3.2) |
| `qgen selftest` (10 regression tests) | all passed, 3.9 s on 2 threads |
| `search` vs independent brute force `bf` (no number theory), L=16, X=10^4 | 614 = 614 blocks |
| `search` vs `bf`, L=8, X=3000 (covers positive discriminants with fractional vertices) | 19 032 = 19 032 (part of selftest) |
| `search` vs `census` (two independent algorithms) at (L, X) = (8, 3000), (16, 10^4), (24, 10^5) | identical sets of windows |
| `census` for L = 34, 35, 36, 37 | H(L) = 32077, 34421, 69539, 76991 |
| Records 35, 37, 39 with `verify/verify_blocks.py` (pure Python trial division + SymPy) | all pass |
| Positive discriminants for L ≥ 38, X = 10^7, recomputed with v7; anchor mode for the same region | 3.19·10^9 forms, no block; anchor: 16 runs, all Euler family (`results/recheck_1e7.txt`) |

## 2. Correctness arguments reviewed

* **Primality.** Values in a sieved segment are ≤ X and have no prime factor ≤ √X: primes ≤ L are excluded
  by the admissibility conditions (no root mod p), primes in (L, √X] are sieved explicitly. Values outside
  (T, X] (block extension) use Miller–Rabin with the bases {2, 325, 9375, 28178, 450775, 9780504, 1795265022},
  which is deterministic for n < 2^64, after trial division by primes ≤ 37.
* **Admissibility.** Primes 3…19 are handled by the wheel, primes 23…L by `chi(D,p) != 1`; ramified small
  primes are forced into `a` through the decomposition u = s·m (s = product of ramified small primes,
  m free of primes ≤ L), and gcd(a, b, c) = 1 is enforced, so a ramified p divides a and b but not c.
* **Distinctness.** If −b/a is an integer k, segments are split at the axis (⌊k/2⌋, ⌈k/2⌉), so no
  segment contains two arguments with i + j = k (Lemma 4.6 of the paper).
* **Search region.** `Umax` uses the discrete bound |a|·⌊k²/4⌋ ≤ X − T − 1; `DposMax` includes
  4·Umax·X + Umax², which dominates the bound Δ < 4|a|X + max(a², X²/k²) proved in the paper
  (Lemma 4.4); for Δ < 0 the bound |Δ| ≤ 4X²/k² is used. The per-discriminant intervals of `u` in
  `processD` were validated against brute force (above) rather than proved line by line.
* **Integer ranges.** Values are computed in `__int128` and cast to 64 bits; in all supported modes
  (X ≤ ~10^10, |n| ≤ a few hundred) no overflow is possible.
* **Threads.** Results are collected under a mutex; per-thread scratch buffers are `thread_local`
  pointers that are intentionally never freed (this avoids a crash in MinGW's TLS destructors).

No error affecting the published results was found.

## 3. Findings (non-blocking)

1. **Stale comments.** The header says “v6” while the binary reports “v7”; comment (4) at the top still
   lists the old continuous bounds |a| ≤ 4X/(L−1)², D ≤ 16X²/(L−1)², which are wrong for D > 0.
   The code itself uses the corrected discrete bounds.
2. **Style.** The compact one-line style triggers 17 `-Wmisleading-indentation` warnings. All were
   inspected: they are of the form `if(cond) return x; return y;` on one line and are intentional.
3. **Language.** Help text and comments are in Russian. An English translation is recommended for an
   international audience; it was not done here so that the published binary stays identical.
4. **Reproducibility of `top`.** The score threshold is estimated from a random sample (seed 12345).
   For portions of a long run, pass the threshold explicitly with `--score` (the scripts do this).
5. **`anchor` window.** Runs anchored at n = 0 are extended at most 4L positions in each direction;
   longer runs would be reported truncated (none exist in the ranges searched).
6. **Checkpointing.** There is no checkpoint inside a portion; long runs are split into portions by
   `--dlo/--dhi`, and the scripts skip portions whose output already contains a `STATS` line.
7. **Performance.** `form()` uses a `std::set` per surviving segment; negligible because surviving
   segments are rare. The profile is dominated by the (D, u) loop (≈43%), root computation (≈33%)
   and the sieve (≈18%); primality testing is a small fraction.

## 4. History of real bugs (fixed before the published version)

* v3: wrong geometric bounds for D > 0 (vertex of a hump, or the gap between real roots, between two
  integers). Counterexamples found by ChatGPT: −98231n²+98189n+1179323 and 7309n²+7301n+233 (L = 8).
  v3 lost 74 of 19 032 blocks at L = 8. Fixed in v4; the negative-discriminant part of earlier
  results is unaffected, the positive part of the 10^7 search was recomputed.
* Windows/MinGW: `%zu` in `printf` (fixed with `%llu`), a crash in thread-local destructors (fixed with
  heap pointers), and a crash from 32-byte AVX stores on the 16-byte-aligned Windows stack (fixed by
  Devin with `prefer-vector-width=128`).

## 5. Addendum: version 8 (25 December 2026)

Version 8 changes only the speed; see `CHANGELOG.md`. Verification:

* `qgen selftest`: all checks pass (10 in v8, 11 in v8.1).
* `tests/test_arith.cpp`: the new square-root routine agrees with exhaustive search for every N
  modulo every prime power 2^k, 3^k, …, 13^k up to 2·10^5 (1.1 million cases); the Jacobi symbol
  agrees with the Euler criterion on 2·10^6 random primes; the Montgomery/Atkin square root is
  correct on 3·10^5 random primes in (2^16, 2^26).
* `tests/compare_v7_v8.sh full`: all output lines of v7 and v8 are identical on 17 configurations
  (search, all, anchor, top with both rankings and with `--score-max`, both signs of D, ranges with
  `--dlo/--dhi`, and two real L = 41 portions), including the searches that find the blocks of
  lengths 37 and 39.
* The Windows build (MinGW-w64, `-mprefer-vector-width=128`) compiles without warnings; it was
  not run in this review.

Updates to the findings of section 3: finding 1 (stale header) is fixed in v8. Finding 7 is
superseded: at L = 41, X = 6·10^8 the v7 profile was dominated by cache misses on the component
tables and by square roots modulo large primes in `roots()` (about two thirds of the time), not by
the (D, u) loop. In v8 the time is spread roughly evenly over `form()`, `roots()`, the square
roots modulo large primes, and the (D, u) loop.

Version 8.1 adds the option `--rkey` and the mode `plan` (see `CHANGELOG.md`). Without `--rkey` its
output is identical to v7 on the same 17 configurations. With `--rkey` the selection of
discriminants is a heuristic, as in `top`: every reported run is still verified exactly, but the
search is not complete.
