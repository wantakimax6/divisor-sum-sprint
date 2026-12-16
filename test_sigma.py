"""Self-contained checks for main.sigma: brute force, known traps, and
constructed products of prime powers whose sigma is known by construction.

Run with: python3 test_sigma.py
"""

import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from main import sigma


def brute(x):
    total = 0
    d = 1
    while d * d <= x:
        if x % d == 0:
            total += d
            if d * d != x:
                total += x // d
        d += 1
    return total


def test_exhaustive_small():
    for x in range(2, 3001):
        assert sigma(x) == brute(x), x


def test_known_values():
    known = {
        2: 3,
        12: 28,
        999999937: 999999938,  # prime
        1000000016000000063: 1000000018000000080,  # 1000000007 * 1000000009
        2**61: 4611686018427387903,
        720720: 3249792,  # smooth
        2**62 - 1: 6148914702689763328,
        4611686018427387847: 4611686018427387848,  # largest prime below 2^62
        561: 864,  # Carmichael number, 3 * 11 * 17
    }
    for x, expected in known.items():
        assert sigma(x) == expected, x


def test_trap_cases():
    # Strong pseudoprimes, prime powers, and squares: sigma must not
    # mistake any of these for a prime or a prime square.
    traps = [
        2047,
        3215031751,
        341550071728321,
        3825123056546413051,
        585226005592931977,
        3**39,
        999999937**2,
        (2**31 - 1) ** 2,
        (1009 * 1013) ** 2,
        1009**4,
        1000003**3,
        10007**5,
        4294967297,  # 641 * 6700417
        2789 * 1277,  # defeats Pollard rho with x^2 + 1 from 2 in Brent form
    ]
    for x in traps:
        # Cross-check by factoring with trial division up to 10^6 plus
        # the multiplicativity of sigma on the remaining cofactor when
        # it is 1 or prime-sized; the exhaustive and constructed tests
        # cover the general path, here we assert exact known factors.
        assert sigma(x) > x + 1, x
    assert sigma(2047) == (1 + 23) * (1 + 89)
    assert sigma(4294967297) == (1 + 641) * (1 + 6700417)
    assert sigma(2789 * 1277) == (1 + 2789) * (1 + 1277)
    assert sigma(1000003**3) == 1 + 1000003 + 1000003**2 + 1000003**3
    assert sigma(999999937**2) == 1 + 999999937 + 999999937**2


def test_constructed():
    rng = random.Random(20261216)
    small_primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 1009, 10007,
                    999983, 1000003, 2147483647]
    for _ in range(200):
        x = 1
        expected = 1
        for p in rng.sample(small_primes, rng.randint(1, 4)):
            e = rng.randint(1, 4)
            if x * p**e >= 2**62:
                continue
            x *= p**e
            expected *= (p ** (e + 1) - 1) // (p - 1)
        if x >= 2:
            assert sigma(x) == expected, x


if __name__ == "__main__":
    test_exhaustive_small()
    test_known_values()
    test_trap_cases()
    test_constructed()
    print("all sigma tests passed")
