# Crack 128 Big Numbers — Fastest Python Factorer

[![make.fun competition](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/pasukangaming/fast-factorer-20261215/rank.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/pasukangaming/fast-factorer-20261215/reward.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb):
factor up to 128 integers, each below 2^62, as fast as possible.

## How it works

`main.py` (Python 3.13, standard library only) reads the single case
file in `$MAKEFUN_INPUT_DIR` (fallback `/input`) and writes the matching
`.out` file in `$MAKEFUN_OUTPUT_DIR` (fallback `/output`), one line per
input holding its prime factors in non-decreasing order with multiplicity,
separated by single spaces.

Per number, cheapest test first:

1. Trial division by every prime below 1000 (a literal table, no sieve
   at startup), stopping as soon as p² passes what is left.
2. A perfect-square check (`math.isqrt`) and, for composites, a
   perfect-cube check, so prime powers split instantly.
3. Deterministic Miller–Rabin for n < 2⁶⁴ using Sinclair's seven bases
   (2, 325, 9375, 28178, 450775, 9780504, 1795265022) — exact on the
   whole input range, so strong pseudoprimes and Carmichael numbers
   are judged correctly.
4. Pollard's rho with Brent's cycle search and a gcd only every 128
   steps for whatever composite remains, recursing on both halves.

Repeated inputs are answered from a cache. Everything is deterministic:
fixed rho start and polynomial, no randomness, no clock, no network.

## Local check

All four public examples from the competition kit reproduce their
reference outputs byte for byte. On this machine (Python 3.12, startup
included) the 89-number practice case takes about 83 ms and the
128-number full case about 77–109 ms, against a 750 ms cap.
