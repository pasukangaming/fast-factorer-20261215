"""Fastest Python factorer: trial division, deterministic Miller-Rabin
for < 2^64, and Pollard-Brent rho with batched gcd.

Reads the single case in $MAKEFUN_INPUT_DIR (fallback /input) and writes
the matching .out file in $MAKEFUN_OUTPUT_DIR (fallback /output).
Each output line holds the prime factors of one input, non-decreasing,
with multiplicity, separated by single spaces.
"""

import os
from math import gcd, isqrt

# All primes below 1000, for trial division.
SMALL = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211,
    223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283,
    293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379,
    383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461,
    463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563,
    569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643,
    647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739,
    743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829,
    839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937,
    941, 947, 953, 967, 971, 977, 983, 991, 997,
)

# Deterministic Miller-Rabin bases for every n < 2^64 (Sinclair's set).
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic primality for n < 2^64; n is odd and > 997 here,
    with no prime factor below 1000 (trial division ran first)."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in BASES:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def pollard(n):
    """A nontrivial factor of composite n, by Brent's rho variant with
    a gcd only every 128 steps. Deterministic: fixed start, and the
    polynomial constant only advances if a run collapses to n."""
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            q = 1
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g != n:
            return g
        # The batch caught both factors at once: replay its last block
        # one step at a time to isolate a single factor.
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor_line(x):
    """Prime factors of x as one output line, sorted, with multiplicity."""
    out = []
    append = out.append
    n = x
    for p in SMALL:
        if p * p > n:
            if n > 1:
                append(n)
            n = 1
            break
        while n % p == 0:
            append(p)
            n //= p
        if n == 1:
            break
    if n > 1:
        stack = [n]
        while stack:
            m = stack.pop()
            if m == 1:
                continue
            r = isqrt(m)
            if r * r == m:
                stack.append(r)
                stack.append(r)
                continue
            if is_prime(m):
                out.append(m)
                continue
            # A perfect cube splits at once instead of by rho; the float
            # root only seeds the check, the cube itself decides.
            r = round(m ** (1.0 / 3.0))
            if r * r * r == m:
                stack.append(r)
                stack.append(r)
                stack.append(r)
                continue
            d = pollard(m)
            stack.append(d)
            stack.append(m // d)
        out.sort()
    return " ".join(map(str, out))


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    xs = nums[1:1 + nums[0]] if nums else []
    cache = {}
    lines = []
    for x in xs:
        line = cache.get(x)
        if line is None:
            line = factor_line(x)
            cache[x] = line
        lines.append(line)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines))
        if lines:
            fh.write("\n")


if __name__ == "__main__":
    main()
