# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/0xsolsepatu/makefun-crack128/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/0xsolsepatu/makefun-crack128/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

An entry for the make.fun competition linked above. The program is
`main.py`, written in pure Python 3 with only the standard library.

## Task

Each run handles one test case. The input file holds a count `N`
(1 to 128) followed by `N` integers, each between 2 and
4611686018427387903 (2^62 - 1). The output holds one line per integer:
its prime factors in non-decreasing order, each repeated as often as
it divides the number, separated by single spaces.

The program reads the single `.in` file in the directory named by
`MAKEFUN_INPUT_DIR` (falling back to `/input`) and writes the matching
`.out` file in `MAKEFUN_OUTPUT_DIR` (falling back to `/output`). With
neither present it reads standard input and writes standard output, so
the public sample can be tried directly:

```text
$ printf '3\n360\n999999937\n1000000016000000063\n' | python3 -P -s main.py
2 2 2 3 3 5
999999937
1000000007 1000000009
```

## Approach

The work is ordered from cheapest to most expensive:

1. A single gcd against the product of the primes below 1000 strips
   every small prime factor at once.
2. Perfect squares and cubes are recognised directly, so prime powers
   never reach the general splitter.
3. Primality is decided by deterministic Miller-Rabin, using small
   base sets whose proven range covers the number and the seven bases
   known to decide every integer below 2^64 for the largest inputs.
4. Remaining composites are split with Pollard's rho using Brent's
   cycle search, batching differences into one product per 128 steps
   so the gcd is amortised. A number that survives the first few rho
   phases probably has a large smallest factor, so one Pollard p-1
   attempt is tried before rho resumes.

Repeated input values are factored once and reused.

The output is deterministic: two runs on the same input write
byte-identical answers, with no clock, randomness or network involved.

## License

MIT. See `LICENSE`.
