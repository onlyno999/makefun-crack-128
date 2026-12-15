"""Prime-factor up to 128 integers below 2^62, fastest.

Reads the only .in file in $MAKEFUN_INPUT_DIR (default /input) and
writes the matching .out in $MAKEFUN_OUTPUT_DIR (default /output):
one line per integer, prime factors non-decreasing, space separated.

Method: trial-divide by the primes under 100, deterministic
Miller-Rabin for 64-bit integers, then Brent's Pollard rho for the
composite remainder. Randomness is seeded fixed so both graded runs
write identical bytes.
"""
import os
import random
from math import gcd

SMALL = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
         59, 61, 67, 71, 73, 79, 83, 89, 97]
# Deterministic Miller-Rabin bases for n < 2^64.
BASES = [2, 325, 9375, 28178, 450775, 9780504, 1795265022]
rng = random.Random(20261215)


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in BASES:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n):
    if n % 2 == 0:
        return 2
    while True:
        y = rng.randrange(1, n)
        c = rng.randrange(1, n)
        m = 128
        g = r = q = 1
        x = ys = 0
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
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


_cache = {}


def solve_one(n):
    hit = _cache.get(n)
    if hit is not None:
        return hit
    out = []
    original = n
    for p in SMALL:
        while n % p == 0:
            out.append(p)
            n //= p
    if n > 1:
        factor(n, out)
    out.sort()
    line = " ".join(map(str, out))
    _cache[original] = line
    return line


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    with open(os.path.join(in_dir, name), encoding="utf-8") as fh:
        nums = [int(t) for t in fh.read().split()]
    count, values = nums[0], nums[1:1 + nums[0]]
    assert len(values) == count
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(solve_one(v) for v in values) + "\n")


if __name__ == "__main__":
    main()
