#!/usr/bin/env python3
"""Exact divisor-sum sigma(X) for X < 2^62, up to 128 values per test.

Strategy
--------
1. Strip prime factors <= 100 with a few primorial gcds (one gcd per
   chunk of small primes instead of 25 trial divisions).
2. Deterministic Miller-Rabin (tiered base sets, Sinclair's 7 bases
   cover all of < 2^64) to recognise prime remainders immediately.
3. Perfect-power checks (square via isqrt; cube/5th/7th via float root
   plus exact verification), so p**2 with p ~ 2^31 is O(1) instead of
   a Pollard-rho search.
4. Pollard-Brent rho with batched gcd and an unrolled inner loop for
   everything else (hard semiprimes with both factors > 2^28 are the
   worst case, ~30 ms each).
5. sigma from the prime factorisation; duplicate inputs and repeated
   remainders/cofactors are cached.

I/O: the grader drops /input/<id>.in and expects /output/<id>.out
(MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR override those directories).
With no input files present, read stdin and write stdout instead.
"""

import os
import sys
from math import gcd, isqrt

# Primes up to 100, packed into primorial chunks (product < 2^62) so
# stripping small factors costs one gcd per chunk.
_SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
    53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
)


def _make_chunks():
    chunks = []
    product = 1
    group = []
    for p in _SMALL_PRIMES:
        if product * p >= 1 << 62:
            chunks.append((product, tuple(group)))
            product = 1
            group = []
        product *= p
        group.append(p)
    chunks.append((product, tuple(group)))
    return tuple(chunks)


_STRIP_CHUNKS = _make_chunks()

# Deterministic Miller-Rabin base sets by size:
#   n < 4,759,123,141          -> bases 2, 7, 61
#   n < 2,152,302,898,747      -> bases 2, 3, 5, 7, 11
#   n < 2^64                   -> Sinclair's 7 bases
_MR_TIER1 = (2, 7, 61)
_MR_TIER2 = (2, 3, 5, 7, 11)
_MR_TIER3 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic primality test for n < 2^64."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    if n % 3 == 0:
        return n == 3
    if n < 4759123141:
        bases = _MR_TIER1
    elif n < 2152302898747:
        bases = _MR_TIER2
    else:
        bases = _MR_TIER3
    d = n - 1
    s = (d & -d).bit_length() - 1  # exponent of 2 in n-1
    d >>= s
    for a in bases:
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


def _brent_attempt(n, y, c):
    """One Pollard-Brent search; return a nontrivial factor or None."""
    m = 128
    g = 1
    r = 1
    q = 1
    x = ys = 0
    while g == 1:
        x = y
        for _ in range(r >> 2):
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
        for _ in range(r & 3):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            lim = m if m < r - k else r - k
            for _ in range(lim >> 2):
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                q %= n
            for _ in range(lim & 3):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += m
        r <<= 1
    if g == n:
        # Batch overshot both factors; replay the last block slowly.
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
        if g == n:
            return None
    return g


def _pollard_brent(n):
    """Return a nontrivial factor of composite n (deterministic)."""
    if n % 2 == 0:
        return 2
    # Deterministic pseudo-random start/polynomial derived from n
    # (splitmix64), so runs are reproducible but c varies per input.
    z = (n + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    z ^= z >> 31
    y = z % n
    c = (z >> 32) % (n - 1) + 1
    while True:
        d = _brent_attempt(n, y, c)
        if d is not None:
            return d
        # Extremely unlucky polynomial; try the next one.
        y = 2
        c += 1


# Odd perfect powers worth checking once small factors are stripped:
# a prime power p**e with p > 100 and p**e < 2^62 has e <= 9, and
# even exponents are caught by the square check.  Thresholds are
# 101**e, below which the root would have a prime factor <= 100.
_ODD_POWERS = (
    (7, 1.0 / 7.0, 101 ** 7),
    (5, 1.0 / 5.0, 101 ** 5),
    (3, 1.0 / 3.0, 101 ** 3),
)


def _odd_perfect_power(n):
    """Return (root, exponent) if n is a perfect 3rd/5th/7th power."""
    for e, inv, threshold in _ODD_POWERS:
        if n < threshold:
            continue
        r = round(n ** inv)
        if r < 2:
            continue
        v = pow(r, e)
        if v == n:
            return r, e
        if v < n:
            if pow(r + 1, e) == n:
                return r + 1, e
        elif r > 2 and pow(r - 1, e) == n:
            return r - 1, e
    return None


_FACTOR_CACHE = {}


def _factor_into(n, factors):
    """Add the prime factorisation of n (>1, no prime factor <= 100
    unless n itself is such a prime) into the dict `factors`."""
    if n == 1:
        return
    cached = _FACTOR_CACHE.get(n)
    if cached is not None:
        for p, e in cached:
            factors[p] = factors.get(p, 0) + e
        return
    sub = {}
    if n < 10201 or is_prime(n):
        # n < 101**2 with no factor <= 100 must be prime.
        sub[n] = 1
    else:
        root = isqrt(n)
        if root * root == n:
            _factor_into(root, sub)
            sub = {p: 2 * e for p, e in sub.items()}
        else:
            power = _odd_perfect_power(n)
            if power is not None:
                root, e = power
                _factor_into(root, sub)
                sub = {p: e * exp for p, exp in sub.items()}
            else:
                d = _pollard_brent(n)
                _factor_into(d, sub)
                _factor_into(n // d, sub)
    _FACTOR_CACHE[n] = tuple(sub.items())
    for p, e in sub.items():
        factors[p] = factors.get(p, 0) + e


def sigma(x):
    """Exact sum of all positive divisors of x (x >= 1)."""
    if x == 1:
        return 1
    factors = {}
    n = x
    for product, primes in _STRIP_CHUNKS:
        if n == 1:
            break
        if gcd(n, product) == 1:
            continue
        for p in primes:
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                factors[p] = e
                if n == 1:
                    break
    if n > 1:
        _factor_into(n, factors)
    result = 1
    for p, e in factors.items():
        # (p**(e+1) - 1) // (p - 1), computed without big pow for e=1.
        if e == 1:
            result *= p + 1
        else:
            result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def solve_values(values):
    cache = {}
    out = []
    for x in values:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        out.append(str(v))
    return "\n".join(out) + ("\n" if out else "")


def parse_values(text):
    nums = list(map(int, text.split()))
    if not nums:
        return []
    n = nums[0]
    if len(nums) - 1 == n:
        return nums[1:]
    if 1 <= n <= 128 and len(nums) - 1 > n:
        return nums[1:1 + n]
    return nums


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = sorted(name for name in os.listdir(in_dir)
                       if name.endswith(".in"))
    except OSError:
        names = []
    if names:
        os.makedirs(out_dir, exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name), "r",
                      encoding="utf-8") as fh:
                values = parse_values(fh.read())
            out_path = os.path.join(out_dir, name[:-3] + ".out")
            with open(out_path, "w", encoding="utf-8") as fh:
                fh.write(solve_values(values))
            os.chmod(out_path, 0o644)
    else:
        values = parse_values(sys.stdin.read())
        sys.stdout.write(solve_values(values))


if __name__ == "__main__":
    main()
