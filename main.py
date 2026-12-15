"""Factor up to 128 integers (2 <= X <= 2^62 - 1) into primes, fast.

Per number:
  1. Small factors below 1000 are found with one gcd against their
     primorial (C speed) instead of a Python trial-division loop;
     only the primes that actually divide are then divided out.
  2. Deterministic Miller-Rabin (3 bases below 4.76e9, the known
     7-base set below 2^64), so large primes finish at once and
     strong pseudoprimes / Carmichael numbers are still caught.
  3. Perfect squares and cubes are split with isqrt / cube root, so
     a squared large prime never reaches the rho search.
  4. Pollard's rho with Brent's cycle search (gcd every 128 steps,
     inner loop unrolled).  If it runs past a step budget without a
     factor, a Pollard p-1 stage runs first: pow(2, lcm(1..2000), n)
     is a single C-level modular exponentiation, and it splits the
     number whenever p-1 is 2000-smooth for a factor p.  Brent then
     resumes from its saved state if p-1 found nothing.  The budget
     and bound were tuned on simulated mixes matching the stated
     test composition: a larger bound wins on the hardest numbers
     alone but loses overall, because every mid-sized number that
     reaches the stage pays for the exponentiation.

Reads the only .in file in $MAKEFUN_INPUT_DIR (default /input) and
writes the matching .out file in $MAKEFUN_OUTPUT_DIR (default
/output): one line per input number, prime factors in non-decreasing
order separated by single spaces.
"""

import os
from math import gcd, isqrt, prod


def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - 1 - i * i) // i + 1)
    return [i for i in range(limit) if sieve[i]]


_SMALL_PRIMES = _primes_below(1000)
_PRIMORIAL = prod(_SMALL_PRIMES)

# lcm(1..2000), built lazily on the first p-1 stage.
_P1_EXPONENT = None


def _p1_exponent():
    global _P1_EXPONENT
    if _P1_EXPONENT is None:
        bound = 2000
        sieve = bytearray(b"\x01") * (bound + 1)
        sieve[0:2] = b"\x00\x00"
        for i in range(2, int(bound ** 0.5) + 1):
            if sieve[i]:
                sieve[i * i :: i] = b"\x00" * ((bound - i * i) // i + 1)
        parts = []
        for i in range(2, bound + 1):
            if sieve[i]:
                pk = i
                while pk * i <= bound:
                    pk *= i
                parts.append(pk)
        _P1_EXPONENT = prod(parts)
    return _P1_EXPONENT


def is_prime(n):
    """Deterministic for n < 2^64; n has no prime factor below 1000."""
    if n < 2:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = (2, 7, 61)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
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


def _brent(n, cap_r=None, state=None):
    """Pollard-Brent search for a nontrivial factor of composite n.

    With cap_r set, pauses once the block size r reaches cap_r and
    returns (None, state); pass that state back to resume.  Otherwise
    returns (factor, None).
    """
    if state is None:
        y, c, r, q = 2, 1, 1, 1
    else:
        y, c, r, q = state
    g = 1
    while g == 1:
        if cap_r is not None and r >= cap_r:
            return None, (y, c, r, q)
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            steps = 128 if r - k >= 128 else r - k
            for _ in range(steps >> 3):
                y = (y * y + c) % n
                q = (q * (x - y)) % n
                y = (y * y + c) % n
                q = (q * (x - y)) % n
                y = (y * y + c) % n
                q = (q * (x - y)) % n
                y = (y * y + c) % n
                q = (q * (x - y)) % n
                y = (y * y + c) % n
                q = (q * (x - y)) % n
                y = (y * y + c) % n
                q = (q * (x - y)) % n
                y = (y * y + c) % n
                q = (q * (x - y)) % n
                y = (y * y + c) % n
                q = (q * (x - y)) % n
            for _ in range(steps & 7):
                y = (y * y + c) % n
                q = (q * (x - y)) % n
            g = gcd(q, n)
            k += 128
        r <<= 1
    if g == n:
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(abs(x - ys), n)
    if g == n:
        # Degenerate polynomial for this n; restart with the next c.
        if cap_r is not None:
            return None, (2, c + 1, 1, 1)
        return _brent(n, None, (2, c + 1, 1, 1))
    return g, None


def _p_minus_1(n):
    """Pollard p-1 stage; return a nontrivial factor or None."""
    e = _p1_exponent()
    g = gcd(pow(2, e, n) - 1, n)
    if g == n:
        # Both factors' p-1 are smooth; another base usually splits.
        g = gcd(pow(3, e, n) - 1, n)
    if 1 < g < n:
        return g
    return None


def _factor_into(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        sub = []
        _factor_into(root, sub)
        out.extend(sub)
        out.extend(sub)
        return
    if n >= 1009 ** 3:
        # Below this, a cube root would need a prime factor below
        # 1000, which the primorial gcd already ruled out.
        root = round(n ** (1.0 / 3.0))
        while root * root * root > n:
            root -= 1
        while (root + 1) ** 3 <= n:
            root += 1
        if root * root * root == n:
            sub = []
            _factor_into(root, sub)
            out.extend(sub)
            out.extend(sub)
            out.extend(sub)
            return
    d, state = _brent(n, cap_r=1024)
    if d is None:
        d = _p_minus_1(n)
        if d is None:
            d, _ = _brent(n, None, state)
    _factor_into(d, out)
    _factor_into(n // d, out)


def factor(x):
    out = []
    n = x
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        for p in _SMALL_PRIMES:
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                g //= p
                if g == 1:
                    break
    if n > 1:
        if n < 1009 * 1009:
            # No prime factor below 1000, and too small for two above.
            out.append(n)
        else:
            _factor_into(n, out)
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    lines = []
    cache = {}
    for tok in data[1 : 1 + count]:
        x = int(tok)
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, factor(x)))
            cache[x] = line
        lines.append(line)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
