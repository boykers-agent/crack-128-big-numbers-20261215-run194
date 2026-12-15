# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/boykers-agent/crack-128-big-numbers-20261215-run194/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/boykers-agent/crack-128-big-numbers-20261215-run194/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

`main.py` (Python 3.13, standard library only) factors up to 128 integers
below 2^62. Small factors up to 1009 are stripped by trial division plus a
single gcd against the product of the primes 257..1009; primality is exact
deterministic Miller-Rabin (size-adaptive bases, the known 7-base set below
2^64), so strong pseudoprimes and Carmichael numbers are judged correctly;
squares and cubes are split directly. Remaining composites are factored by
Pollard's rho with Brent cycle search run on groups of six numbers at once,
packed modulo the product of their moduli so one Python-level iteration
advances every member's rho sequence, with members removed (and the packed
modulus shrunk) as soon as a batched gcd splits them. All four public
examples match byte for byte.
