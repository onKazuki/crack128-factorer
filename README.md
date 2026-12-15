# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/onKazuki/crack128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/onKazuki/crack128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Bounty: https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb

`main.py` factors up to 128 integers below 2^62, reading the single file in
`/input` and writing sorted prime factors to the matching file in `/output`.

Design: lean startup (two stdlib imports, small source, setup deferred until
the input is read); a batch primorial-gcd gate (bound 5000 on large batches,
1000 on small ones) strips small factors; exact
square/cube checks dispose of prime powers; size-tiered deterministic
Miller-Rabin (Sinclair's 7 bases below 2^64) certifies primes; a staged
Pollard p-1 pass, CRT-packed across the hardest cofactors, catches smooth
p-1 factors before rho; remaining composites are split by CRT-packed
Pollard-Brent walks (groups of seven moduli share one walk, with batched gcd
and reduction of the packed state as factors are found). Repeated inputs are cached.
