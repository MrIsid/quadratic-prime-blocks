# Long runs of distinct positive primes from non-Euler quadratic polynomials

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24885443.svg)](https://doi.org/10.5281/zenodo.24885443)

Igor Sidorenko — Independent researcher, Yerevan, Armenia — isidmymail@gmail.com — December 2026

Euler's polynomial n² − n + 41 gives 40 distinct prime values on 40 consecutive integers.
All quadratic polynomials known to do at least as well **with positive values** belong to Euler's
own family (discriminant −163t²). This repository contains the code, data and paper of a project that
searches for long runs outside that family.

## Main results

| Length | Polynomial | n | Discriminant | Height |
|---:|---|---|---:|---:|
| **39** | 32502n² + 27120n + 1048129 | −27 … 11 | −135529660632 | 24 009 847 |
| | = 32502n² − 1727988n + 24009847 | 0 … 38 | | |
| **37** | 193n² + 75n + 1291 | −20 … 16 | −991027 | 76 991 |
| | = 193n² − 7645n + 76991 | 0 … 36 | | |
| 35 | 43n² + 21n + 1297 (= 43n² − 537n + 2971 of J. Brox, 2006, under n → 6 − n) | −28 … 6 | −222643 | 34 421 |

* All values are pairwise distinct positive primes; the blocks are maximal.
* Minimal heights: H(34) = 32077, H(35) = 34421, H(36) = 69539, H(37) = 76991 (two independent algorithms).
* No non-Euler block of length ≥ 38 has all its values ≤ 10^7.
* The 17 guaranteed blocks (all values below q*²) of length ≥ 16 with |Δ| ≤ 6·10^9; outside the Euler family the longest has length 21.

To my knowledge the blocks of lengths 37 and 39 had not been published before (see Section 3 of the paper).
A non-Euler block of length 41 exists by the Green–Tao–Ziegler theorem but has not been found yet;
Section 9 of the paper explains why.

## Check the records yourself (seconds)

```sh
python3 verify/verify_blocks.py          # pure Python; uses SymPy as a second opinion if installed
```

Expected output: `verify/expected_output.txt`.

## Build and run the search program

```sh
cd src && ./build.sh                     # Linux/macOS (g++), runs the self-test
# Windows (MinGW-w64): src\build_windows.bat
./qgen help
./qgen check 32502 27120 1048129         # longest runs of a given polynomial
./qgen census --L 37 --X 100000          # H(37) = 76991
./qgen compare --L 24 --X 100000         # two independent algorithms must agree
./qgen all --L 38 --X 10000000           # exhaustive: no block >= 38 below 1e7 (hours)
./qgen top --L 41 --X 300000000 --top 1  # targeted search used for L = 41
```

## Repository layout

| Path | Contents |
|---|---|
| `paper/` | LaTeX source, bibliography, figure and compiled `paper.pdf` |
| `src/qgen.cpp` | search program, version 8.1: about 3× faster than v7 with identical output; optional selection of discriminants by score and \|D\| (`--rkey`) and the planning mode `plan` (see `CHANGELOG.md`) |
| `src/archive/qgen_v7.cpp` | version 7, used for all results in the paper (unchanged, SHA-256 `f0a8a293…36b0f9`) |
| `tests/` | unit tests of the v8 arithmetic and a script that compares the outputs of v7 and v8 |
| `src/bf.cpp` | brute-force checker without number theory, for validation on small heights |
| `verify/` | independent verification script and its expected output |
| `results/` | records, values of the blocks, minimal heights, search campaigns, and the 10^7 recheck (`recheck_1e7.txt`) |
| `logs/` | final STATS lines of the server runs for L = 41, and the log of the independent census of H(34…37) |
| `scripts/` | exact commands of all campaigns (`COMMANDS.md`) and a script for running long campaigns in portions |
| `REVIEW.md` | code review of `qgen` |
| `CHANGELOG.md` | changes between versions of `qgen` |

## The story of the project

I started with a naive question, discussed at length with ChatGPT: is there a general family of
polynomials, a kind of "metagenerator", that produces long runs of primes? It soon became clear that
the interesting objects are single polynomials, and that the real question is how far one can get
outside Euler's family. Later I brought in Claude for the theory and for writing and reviewing the
search program, and Devin to fix a crash of the Windows build.

Everything began on my laptop (Intel Core i5-12450H, 8 threads). An exhaustive search at height
3·10^5 produced the block of length 37. The full search for length ≥ 38 up to 10^7 found nothing,
which was disappointing, but it became my first real theorem. Then the targeted mode paid off: on
the night of 28 November 2026 a 65-minute run found the block of length 39. The line `run core=39`
looked like a typo.

With 39 in hand, 41, one more than Euler, looked within reach. My friend Roman, who is building a
cloud gaming start-up, rented servers for me at his own expense: first 90 threads, then 180 threads.
They sieved hundreds of billions of quadratic forms without finding 41. Renting servers costs money,
so I paused in December 2026, checked the literature, and wrote the paper. Section 9 of the paper
explains why not finding 41 so far is the most likely outcome, and what it would cost to continue.
If you would like to help, with computing time, a GPU port, or mathematics, please write to me.

## Use of AI assistants

The project was carried out with the help of ChatGPT, Claude and Devin; see Section 11 of the paper.
All results are computational and can be checked independently with the code in this repository.

## License and citation

Code and data: MIT License (`LICENSE`). Please cite as described in `CITATION.cff`:

> Igor Sidorenko, *Long runs of distinct positive primes from non-Euler quadratic polynomials*, 2026. Code and data: https://github.com/MrIsid/quadratic-prime-blocks, doi:10.5281/zenodo.24885443.
