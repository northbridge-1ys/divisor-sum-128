# 128 Big Numbers Divisor Sum: Fastest Python

Entry for the make.fun bounty: https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063

## Method

`solution.py` exposes `solve(ns)` returning the divisor sum sigma(n) for
each n (up to 128 integers below 2^62).

- Small prime factors are stripped by trial division.
- Primality uses deterministic Miller-Rabin bases valid below 2^64.
- Composite remainders are split with Pollard's rho (Brent cycle
  detection, batched gcd) using fixed seeds, so the run is fully
  deterministic: no randomness, no clock, no I/O, standard library only.
- sigma is computed from the prime factorization via
  product over p^e of (p^(e+1) - 1) / (p - 1).
