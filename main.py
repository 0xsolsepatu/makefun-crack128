"""Factor up to 128 integers below 2**62 into primes, quickly.

Strategy, in order of increasing cost:

1. One gcd against the product of the primes below 1000 strips every
   small prime factor at once (the gcd itself runs in C).
2. Perfect squares and cubes are recognised directly, so prime powers
   never reach the general splitter.
3. Primality is decided by deterministic Miller-Rabin: small base sets
   whose proven range covers the number, and the seven bases known to
   decide every integer below 2**64 for the largest inputs.
4. Remaining composites are split with Pollard's rho using Brent's
   cycle search and a gcd every 128 steps.  If a number survives the
   first few rho phases its smallest factor is probably large, so one
   Pollard p-1 attempt (a single C-implemented modular exponentiation)
   is tried before rho resumes; that catches factors p for which
   p - 1 is 3000-smooth at a fraction of the remaining rho cost.

The program reads the single ``.in`` file in ``MAKEFUN_INPUT_DIR``
(falling back to ``/input``) and writes the matching ``.out`` file in
``MAKEFUN_OUTPUT_DIR`` (falling back to ``/output``).  With neither
present it reads standard input and writes standard output, which is
handy for trying the public sample locally.
"""

import os
import sys
from math import gcd, isqrt, prod


def _primes_upto(limit):
    """All primes up to ``limit`` by a bytearray sieve."""
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            start = i * i
            flags[start:limit + 1:i] = b"\x00" * ((limit - start) // i + 1)
    return [i for i in range(2, limit + 1) if flags[i]]


# Primes up to 3000 serve both the small-factor product below and the
# Pollard p-1 exponent; building them costs well under a millisecond.
_PRIMES = _primes_upto(3000)
_SMALL_PRODUCT = prod(p for p in _PRIMES if p < 1000)
_P_MINUS_1_EXPONENT = None


def _p_minus_1_exponent():
    """lcm(1..3000), built once on first use.

    It is the product over primes q <= 3000 of the largest power of q
    that does not exceed 3000.
    """
    global _P_MINUS_1_EXPONENT
    if _P_MINUS_1_EXPONENT is None:
        exponent = 1
        for q in _PRIMES:
            power = q
            while power * q <= 3000:
                power *= q
            exponent *= power
        _P_MINUS_1_EXPONENT = exponent
    return _P_MINUS_1_EXPONENT


def _is_prime(n):
    """Deterministic Miller-Rabin for n below 2**62.

    The caller guarantees n is odd, above a million, and free of prime
    factors below 1000.  Each base set below is proven sufficient for
    numbers under the bound it is paired with; the last set decides
    every integer below 2**64.
    """
    if n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    # Write n - 1 as d * 2**s with d odd.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        a %= n
        if a == 0:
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


def _brent_phases(n, y, c, r, r_limit):
    """Run Brent rho phases of length r, 2r, ... while r <= r_limit.

    The sequence is y -> y*y + c (mod n); each phase anchors at its
    starting value and compares the next r values against the anchor,
    batching the differences into one product per 128 steps so the
    gcd is amortised.  Returns ``(factor, y, r)`` where ``factor`` is
    a proper divisor of n or ``None``.  When no factor is found, ``y``
    and ``r`` are the state from which the search can resume with a
    larger limit; ``r`` is ``None`` instead when the batch that
    collided did so modulo every factor at once, which means this
    polynomial should be abandoned for a different c.
    """
    while r <= r_limit:
        anchor = y
        done = 0
        while done < r:
            step = 128 if r - done > 128 else r - done
            batch_start = y
            q = 1
            for _ in range(step):
                y = (y * y + c) % n
                q = q * (anchor - y) % n
            g = gcd(q, n)
            if g > 1:
                if g < n:
                    return g, y, r
                # The batch collided modulo all of n; replay it one
                # step at a time to isolate a single factor.
                replay = batch_start
                for _ in range(step):
                    replay = (replay * replay + c) % n
                    g = gcd(anchor - replay, n)
                    if 1 < g < n:
                        return g, y, r
                    if g == n:
                        break
                return None, y, None
            done += step
        r *= 2
    return None, y, r


def _p_minus_1(n):
    """One Pollard p-1 attempt; a proper divisor of n or ``None``.

    Finds a factor p when the order of the base modulo p divides
    lcm(1..3000), in particular whenever p - 1 is 3000-smooth.  A
    second base is tried only when the first collided modulo all of
    n, since that is the case a different base can separate.
    """
    exponent = _p_minus_1_exponent()
    for base in (2, 3):
        g = gcd(pow(base, exponent, n) - 1, n)
        if 1 < g < n:
            return g
        if g == 1:
            return None
    return None


def _split(n):
    """A proper divisor of the composite n, which has no factor < 1000."""
    c = 1
    while True:
        if c == 1:
            # Cheap phases first: most composites split here.  A
            # survivor likely has a large smallest factor, which is
            # when the p-1 attempt earns its exponentiation.
            factor, y, r = _brent_phases(n, 2, c, 1, 2048)
            if factor is not None:
                return factor
            if r is not None:
                factor = _p_minus_1(n)
                if factor is not None:
                    return factor
                factor, y, r = _brent_phases(n, y, c, r, 262144)
                if factor is not None:
                    return factor
        else:
            factor, y, r = _brent_phases(n, 2, c, 1, 262144)
            if factor is not None:
                return factor
        c += 1


def _factor_remainder(n, out):
    """Append the prime factors of n to ``out``.

    n has no prime factor below 1000, and neither does anything split
    or rooted out of it, so a remainder below a million is prime.
    """
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if m < 1000000:
            out.append(m)
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        approx = round(m ** (1.0 / 3.0))
        for cand in range(approx - 2, approx + 3):
            if cand > 1 and cand * cand * cand == m:
                stack.extend((cand, cand, cand))
                break
        else:
            if _is_prime(m):
                out.append(m)
            else:
                divisor = _split(m)
                stack.append(divisor)
                stack.append(m // divisor)


def factor(n):
    """The prime factors of n in non-decreasing order, with repeats."""
    out = []
    # One gcd reveals every distinct prime factor below 1000 at once.
    common = gcd(n, _SMALL_PRODUCT)
    if common > 1:
        rest = common
        for p in _PRIMES:
            if p * p > rest:
                break
            if rest % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                while rest % p == 0:
                    rest //= p
                if rest == 1:
                    break
        if rest > 1:
            # Trial division up to its square root found nothing, so
            # what remains of the gcd is a single prime factor.
            while n % rest == 0:
                out.append(rest)
                n //= rest
    if n > 1:
        _factor_remainder(n, out)
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR")
    out_path = None
    if in_dir:
        name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
        with open(os.path.join(in_dir, name), "rb") as handle:
            data = handle.read()
        out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
        out_path = os.path.join(out_dir, name[:-3] + ".out")
    elif os.path.isdir("/input") and os.listdir("/input"):
        name = next(f for f in os.listdir("/input") if f.endswith(".in"))
        with open(os.path.join("/input", name), "rb") as handle:
            data = handle.read()
        out_path = os.path.join("/output", name[:-3] + ".out")
    else:
        data = sys.stdin.buffer.read()

    numbers = list(map(int, data.split()))
    if not numbers:
        return
    values = numbers[1:numbers[0] + 1]

    cache = {}
    lines = []
    for value in values:
        line = cache.get(value)
        if line is None:
            line = " ".join(map(str, factor(value)))
            cache[value] = line
        lines.append(line)
    text = "\n".join(lines) + "\n" if lines else ""

    if out_path is not None:
        with open(out_path, "wb") as handle:
            handle.write(text.encode("ascii"))
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
