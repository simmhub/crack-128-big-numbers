#!/usr/bin/env python3
"""Crack 128 Big Numbers: fastest pure-Python factorer (make.fun entry).

Reads a batch: first integer N, then N integers X (2 <= X < 2**62).
Writes N lines, each the prime factors of X in non-decreasing order,
space-separated.

Grader mode: input files (<id>.in) are read from $MAKEFUN_INPUT_DIR
(default /input) and answers written to $MAKEFUN_OUTPUT_DIR
(default /output) as <id>.out. With no input files present it falls
back to stdin/stdout, matching the public sample checker.

Method: trial division by small primes, deterministic Miller-Rabin
for 64-bit integers, and Brent's variant of Pollard's rho with batched
gcd. Fully deterministic (fixed rho constants), standard library only.
"""

import os
import sys
from math import gcd

# Deterministic Miller-Rabin bases for n < 2**64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i, v in enumerate(sieve) if v]


_SMALL = _small_primes()


def _is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard_brent(n):
    """Return a nontrivial factor of composite odd n (deterministic)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    y, c, m = 2, 1, 128
    while True:
        g = r = q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                steps = min(m, r - k)
                for i in range(steps):
                    y = (y * y + c) % n
                    q = q * (x - y)
                    if i & 7 == 7:
                        q %= n
                q %= n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Rare failure: retry with the next deterministic constant.
        c += 1
        y = 2


def _factor(n, out):
    if n == 1:
        return
    if _is_prime(n):
        out.append(n)
        return
    d = _pollard_brent(n)
    _factor(d, out)
    _factor(n // d, out)


_cache = {}


def factor_line(n):
    cached = _cache.get(n)
    if cached is not None:
        return cached
    original = n
    factors = []
    for p in _SMALL:
        if p * p > n:
            break
        while n % p == 0:
            factors.append(p)
            n //= p
        if n == 1:
            break
    if n > 1:
        rest = []
        _factor(n, rest)
        factors.extend(rest)
        factors.sort()
    line = " ".join(map(str, factors))
    _cache[original] = line
    return line


def solve_text(text):
    data = text.split()
    if not data:
        return ""
    n = int(data[0])
    values = data[1 : 1 + n]
    return "\n".join(factor_line(int(v)) for v in values) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = []
    try:
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    except OSError:
        names = []
    if names:
        os.makedirs(out_dir, exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name), "r") as fh:
                result = solve_text(fh.read())
            out_path = os.path.join(out_dir, name[:-3] + ".out")
            with open(out_path, "w") as fh:
                fh.write(result)
            os.chmod(out_path, 0o644)
    else:
        sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()
