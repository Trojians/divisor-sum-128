"""Sigma(X) for up to 128 integers below 2^62: primorial-gcd small
factors, isqrt squares, deterministic Miller-Rabin (Sinclair bases,
proven below 2^64), Pollard-Brent rho for the rest.  Stdlib only."""
import os
import sys
from math import gcd, isqrt, prod


def _primes(limit=10000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytes(len(sieve[i * i::i]))
    return [i for i in range(limit + 1) if sieve[i]]


PRIMES = _primes()
PRIMORIAL = prod(PRIMES)
_cache = {}


def is_prime(n):
    if n < 2:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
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


def rho(n):
    """A nontrivial factor of composite n (Brent's Pollard rho)."""
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(256, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 256
            r *= 2
        if g == n:  # batched gcd caught both factors
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # polynomial failed; next constant


def sigma(x):
    if x <= 1:  # sigma(1) = 1; bounds say X >= 2, stay safe anyway
        return 1
    if x in _cache:
        return _cache[x]
    m, fac = x, {}
    g = gcd(m, PRIMORIAL)
    for p in PRIMES:
        if p * p > g:
            break
        if g % p == 0:
            g //= p
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            fac[p] = e
    if g > 1:  # the rest of g is one prime
        e = 0
        while m % g == 0:
            m //= g
            e += 1
        fac[g] = e
    stack = [m] if m > 1 else []
    while stack:
        n = stack.pop()
        r = isqrt(n)
        if r * r == n:
            stack += [r, r]
        elif is_prime(n):
            fac[n] = fac.get(n, 0) + 1
        else:
            d = rho(n)
            stack += [d, n // d]
    ans = 1
    for p, e in fac.items():
        term = total = 1
        for _ in range(e):
            term *= p
            total += term
        ans *= total
    _cache[x] = ans
    return ans


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    except OSError:
        names = []
    if names:
        with open(os.path.join(in_dir, names[0]), "rb") as fh:
            data = fh.read().split()
    else:  # no file mounted: stdin sample route
        data = sys.stdin.buffer.read().split()
    nums = list(map(int, data))
    out = "\n".join(str(sigma(x)) for x in nums[1:1 + nums[0]]) + "\n"
    if names:
        path = os.path.join(out_dir, names[0][:-3] + ".out")
        with open(path, "w") as fh:
            fh.write(out)
        os.chmod(path, 0o644)  # file only, never /output
    else:
        sys.stdout.write(out)


if __name__ == "__main__":
    main()
