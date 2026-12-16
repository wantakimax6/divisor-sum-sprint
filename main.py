"""Divisor Sum Sprint: exact sigma(X) for up to 128 integers below 2^62.

sigma(X), the sum of the positive divisors of X, is multiplicative, so the
whole job is factoring each X fast and multiplying the geometric sums
(1 + p + ... + p^e) over its prime powers.  The factoriser is layered so
that each kind of input meets the cheapest test that can settle it:

1.  The factor 2 is stripped with bit tricks, then one gcd against the
    primorial (the product of the odd primes up to 1000, reduced modulo X
    in C) tells whether any small odd prime divides X at all.  Only when
    it does are the chunk products of those primes probed, and only the
    primes in a hit chunk are trial-divided.  Smooth numbers and numbers
    with a small factor are finished here; a large prime pays one modular
    reduction and one gcd instead of 167 trial divisions.
2.  A perfect square is caught by the C integer square root, so p^2 with
    p near 2^31 never reaches Pollard's rho.
3.  Primality is decided by deterministic Miller-Rabin.  Below
    341,550,071,728,321 (the smallest strong pseudoprime to the first
    seven prime bases) small prime bases suffice, fewer for smaller X by
    the Sorenson-Webster thresholds; above it the seven bases
    2, 325, 9375, 28178, 450775, 9780504, 1795265022 decide every
    integer below 2^64.  Every base is a C modular exponentiation.
4.  Prime cubes and fifth powers are caught by a floating-point root
    estimate verified with exact integer powers.
5.  What is left is a composite with no factor up to 1000.  Pollard's rho
    with Brent's cycle search and batched gcd runs first, which settles
    any factor up to a few million almost immediately.  Interleaved with
    it, Pollard's p-1 method is tried in two stages: a single C modular
    exponentiation 2^lcm(1..2000) mod X, later extended to lcm(1..6000),
    splits X whenever p-1 or q-1 is smooth at that bound, which happens
    for a substantial share of hard semiprimes and costs far less than
    the rho search it replaces.  Each stage waits until Brent's search
    has run long enough that a cheap factor would already have appeared,
    so the exponentiations are not wasted on easy composites.  Brent's
    search resumes where it left off after each stage, retrying with the
    next polynomial constant if a cycle ever closes without a factor.

Results are cached per distinct X.  Input is read from the single file in
/input and answers written to the matching file in /output, as the
competition requires; with no /input directory the program falls back to
standard input and output, as the original brief describes.
"""

import os
import sys
from math import gcd, isqrt, prod

# Odd primes up to 1000, for small-factor extraction.
_ODD_PRIMES = (
    3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
    61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227,
    229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313,
    317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419,
    421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509,
    521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617,
    619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727,
    733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829,
    839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947,
    953, 967, 971, 977, 983, 991, 997,
)

_PRIMORIAL = prod(_ODD_PRIMES)


def _make_chunks():
    """Group the odd primes into chunks whose products stay below 2^180.

    Probing a chunk is one gcd, so extraction costs a handful of gcds plus
    trial division by the primes of the chunks that actually divide X.
    """
    chunks = []
    product = 1
    primes = []
    for p in _ODD_PRIMES:
        if product.bit_length() + p.bit_length() > 180:
            chunks.append((product, tuple(primes)))
            product = p
            primes = [p]
        else:
            product *= p
            primes.append(p)
    chunks.append((product, tuple(primes)))
    return tuple(chunks)


_CHUNKS = _make_chunks()

# Deterministic Miller-Rabin base sets (see the module docstring).
_BASES_SMALL = (2, 3, 5, 7, 11, 13, 17)
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

# Pollard p-1 exponents, built lazily on the first hard composite:
# (lcm(1..500), lcm(1..2000), lcm(1..6000) // lcm(1..2000)).
_PM1_EXPONENTS = None


def _is_prime(n):
    """Deterministic Miller-Rabin for n below 2^64, n odd and > 1000."""
    if n < 341550071728321:
        if n < 2152302898747:
            if n < 3215031751:
                bases = (2, 3, 5, 7) if n >= 25326001 else (2, 3, 5)
            else:
                bases = (2, 3, 5, 7, 11)
        elif n < 3474749660383:
            bases = (2, 3, 5, 7, 11, 13)
        else:
            bases = _BASES_SMALL
    else:
        bases = _BASES_64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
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


def _extract_small(n, factors):
    """Divide out every prime factor up to 1000; return what is left.

    The returned remainder is 1, prime, or a composite whose prime
    factors all exceed 1000 (so a remainder below 10^6 is prime).
    """
    if gcd(n, _PRIMORIAL % n) == 1:
        return n
    for chunk_product, chunk_primes in _CHUNKS:
        if gcd(n, chunk_product) == 1:
            continue
        for p in chunk_primes:
            if p * p > n:
                return n
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                factors[p] = factors.get(p, 0) + e
                if n == 1:
                    return 1
    return n


def _pm1_exponents():
    global _PM1_EXPONENTS
    if _PM1_EXPONENTS is None:
        limit = 6000
        sieve = bytearray(b"\x01") * (limit + 1)
        sieve[0:2] = b"\x00\x00"
        for i in range(2, isqrt(limit) + 1):
            if sieve[i]:
                sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
        exponents = []
        for bound in (500, 2000, 6000):
            prime_powers = []
            for p in range(2, bound + 1):
                if sieve[p]:
                    q = p
                    while q * p <= bound:
                        q *= p
                    prime_powers.append(q)
            exponents.append(prod(prime_powers))
        _PM1_EXPONENTS = (exponents[0], exponents[1], exponents[2] // exponents[1])
    return _PM1_EXPONENTS


def _pollard_pm1_stage(n, a, ratio):
    """One Pollard p-1 stage: raise `a` to `ratio` modulo n and probe.

    Returns (a, factor), where factor is a proper factor of n or None.
    A gcd of n itself means every prime factor's p-1 is smooth at this
    bound; a smaller exponent then often still splits them.  Failure is
    fine: Brent's search resumes.
    """
    a = pow(a, ratio, n)
    g = gcd(a - 1, n)
    if g == n:
        # Both p-1 and q-1 are smooth here, so a larger bound would
        # also give n; signal that with a=None after trying smaller.
        g = gcd(pow(2, _pm1_exponents()[0], n) - 1, n)
        return None, g if 1 < g < n else None
    return a, g if g > 1 else None


def _pollard_brent(n):
    """Return a proper factor of composite n with no factor up to 1000."""
    # Pollard p-1 stages, as (Brent range at which to try, exponent
    # ratio from the previous stage).  The first stage computes
    # 2^lcm(1..2000) mod n; the second extends it to lcm(1..6000).
    pm1_stages = [(2048, None), (8192, None)]
    pm1_a = 2
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        while g == 1:
            while pm1_stages and r >= pm1_stages[0][0]:
                _, ratio = pm1_stages.pop(0)
                if ratio is None:
                    _, ratio, ratio_to_6000 = _pm1_exponents()
                    pm1_stages = [(8192, ratio_to_6000)]
                pm1_a, d = _pollard_pm1_stage(n, pm1_a, ratio)
                if d is not None:
                    return d
                if pm1_a is None:
                    pm1_stages = []
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            q = 1
            while k < r:
                ys = y
                block = 128 if r - k > 128 else r - k
                for _ in range(block):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                if g != 1:
                    break
                k += 128
            r <<= 1
        if g == n:
            # The batched product closed the cycle; walk it again singly.
            while True:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if g < n:
            return g
        # This polynomial cycled without a factor; try the next constant.
        c += 1


def _factor_into(n, factors, small_checked):
    """Add the prime factorisation of n > 1 into the dict `factors`.

    `small_checked` says n is already known to have no prime factor up
    to 1000 (true for Pollard splits and square roots of a remainder),
    so the small-factor extraction can be skipped.
    """
    if not small_checked:
        n = _extract_small(n, factors)
        if n == 1:
            return
    if n < 1000000:
        # No factor up to 1000, and a composite would have one below its
        # square root, so n is prime.
        factors[n] = factors.get(n, 0) + 1
        return
    root = isqrt(n)
    if root * root == n:
        sub = {}
        _factor_into(root, sub, True)
        for p, e in sub.items():
            factors[p] = factors.get(p, 0) + 2 * e
        return
    if _is_prime(n):
        factors[n] = factors.get(n, 0) + 1
        return
    # Prime cubes and fifth powers (even powers are squares, handled
    # above; a cube root up to 1000 would already have been extracted).
    if n > 1000000000:
        r = round(n ** (1 / 3))
        for cand in (r - 1, r, r + 1):
            if cand > 1 and cand * cand * cand == n:
                sub = {}
                _factor_into(cand, sub, True)
                for p, e in sub.items():
                    factors[p] = factors.get(p, 0) + 3 * e
                return
        if n > 1000000000000000:
            r = round(n ** 0.2)
            for cand in (r - 1, r, r + 1):
                if cand > 1 and cand ** 5 == n:
                    sub = {}
                    _factor_into(cand, sub, True)
                    for p, e in sub.items():
                        factors[p] = factors.get(p, 0) + 5 * e
                    return
    d = _pollard_brent(n)
    _factor_into(d, factors, True)
    _factor_into(n // d, factors, True)


def sigma(x):
    """Sum of all positive divisors of x, for 2 <= x < 2^62."""
    factors = {}
    twos = (x & -x).bit_length() - 1
    if twos:
        factors[2] = twos
        x >>= twos
    if x > 1:
        _factor_into(x, factors, False)
    result = 1
    for p, e in factors.items():
        if e == 1:
            result *= p + 1
        else:
            result *= (p ** (e + 1) - 1) // (p - 1)
    return result


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    data = None
    out_path = None
    for name in names:
        if name.endswith(".in"):
            with open("/input/" + name, "rb") as handle:
                data = handle.read()
            out_path = "/output/" + name[:-3] + ".out"
            break
    if data is None:
        data = sys.stdin.buffer.read()
    fields = data.split()
    if not fields:
        return
    count = int(fields[0])
    cache = {}
    answers = []
    for field in fields[1 : 1 + count]:
        x = int(field)
        answer = cache.get(x)
        if answer is None:
            answer = sigma(x)
            cache[x] = answer
        answers.append(str(answer))
    text = "\n".join(answers) + "\n"
    if out_path is None:
        sys.stdout.write(text)
    else:
        try:
            handle = open(out_path, "w")
        except OSError:
            os.makedirs("/output", exist_ok=True)
            handle = open(out_path, "w")
        with handle:
            handle.write(text)


if __name__ == "__main__":
    main()
