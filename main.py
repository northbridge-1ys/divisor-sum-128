"""Fast divisor-sum sigma(n) for up to 128 integers below 2^62.

Method: deterministic Miller-Rabin for 64-bit integers, Pollard's rho
factorization with fixed seeds (fully deterministic, no randomness or
clock), then sigma from the prime factorization.
"""
from math import gcd

# Deterministic Miller-Rabin bases for n < 2^64.
_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
_SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)


def _is_prime(n):
    if n < 2:
        return False
    for p in _SMALL_PRIMES:
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in _BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard_rho(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    # Brent's cycle detection with batched gcd; fixed seeds keep it
    # fully deterministic (no randomness, no clock).
    seed = 2
    while True:
        y = seed % n
        c = seed
        m = 128
        g = 1
        r = 1
        q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        seed += 1


def _factor(n, out):
    if n == 1:
        return
    if _is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    d = _pollard_rho(n)
    _factor(d, out)
    _factor(n // d, out)


def _sigma(n):
    if n <= 1:
        return 1
    factors = {}
    m = n
    for p in _SMALL_PRIMES:
        if p * p > m:
            break
        while m % p == 0:
            factors[p] = factors.get(p, 0) + 1
            m //= p
    if m > 1:
        _factor(m, factors)
    result = 1
    for p, e in factors.items():
        result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def solve(ns):
    # Memoize within this single call only (allowed by the bounty rules).
    cache = {}
    out = []
    for n in ns:
        v = cache.get(n)
        if v is None:
            v = _sigma(n)
            cache[n] = v
        out.append(v)
    return out


def _main():
    import sys
    data = sys.stdin.read().split()
    if not data:
        return
    n = int(data[0])
    ns = [int(x) for x in data[1:1 + n]]
    sys.stdout.write("\n".join(str(v) for v in solve(ns)) + "\n")


if __name__ == "__main__":
    _main()
