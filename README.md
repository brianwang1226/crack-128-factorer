# Crack 128 Big Numbers: Fastest Python Factorer

![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)
![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/brianwang1226/crack-128-factorer/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/brianwang1226/crack-128-factorer/reward.svg)

Entry for the make.fun competition
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb).

Prime factorization of up to 128 integers below 2^62, in pure Python.
Small factors below 1000 are found with one gcd against the primorial
instead of a trial-division loop; squares and cubes are settled with
integer roots; primality is a deterministic Miller-Rabin test (proven
base sets by range, the seven bases that decide every number below
2^64 for the full range); the rest is Pollard's rho with Brent's cycle
search, a gcd every 128 steps, and a restart for unlucky walks.
Results are memoized, so repeated numbers factor once.

Run: `python3 -P -s main.py` (reads the batch from `/input/<id>.in`, or
`$MAKEFUN_INPUT_DIR`, and writes answers to `/output/<id>.out`, or
`$MAKEFUN_OUTPUT_DIR`).
