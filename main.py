# Sum of divisors sigma(X) for up to 128 integers X < 2^62.
# Strategy: batch-gcd strip of primes below 1000, deterministic
# Miller-Rabin for < 2^64 (Sinclair's 7 bases), Pollard-Brent rho
# with restarts for hard composites, perfect-square shortcut,
# then sigma from the prime factorization. Stdlib only.
import os
from math import gcd, isqrt

# Sieve primes below 1000 and their primorial for batch gcd.
_s = bytearray(b"\x01") * 1000
_s[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _s[_i]:
        _s[_i * _i :: _i] = b"\x00" * len(_s[_i * _i :: _i])
PRIMES = [i for i in range(1000) if _s[i]]
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64."""
    d = n - 1
    r = (d & -d).bit_length() - 1
    d >>= r
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n):
    """Pollard-Brent: return a nontrivial factor of composite n."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        m = 256
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # Backtrack one step at a time to isolate the factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def factor(n, out):
    """Add prime factorization of n (>1, no factor <1000) to out dict."""
    stack = [n]
    while stack:
        n = stack.pop()
        if n == 1:
            continue
        s = isqrt(n)
        if s * s == n and s > 1:
            # Factor the root once, double its exponents.
            sub = {}
            factor(s, sub)
            for p, e in sub.items():
                out[p] = out.get(p, 0) + 2 * e
            continue
        if is_prime(n):
            out[n] = out.get(n, 0) + 1
            continue
        d = rho(n)
        stack.append(d)
        stack.append(n // d)


def sigma(x):
    n = x
    fac = {}
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in PRIMES:
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                fac[p] = e
                if n == 1:
                    break
    if n > 1:
        factor(n, fac)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    nums = [int(t) for t in data[1 : 1 + int(data[0])]]
    cache = {}
    lines = []
    for x in nums:
        v = cache.get(x)
        if v is None:
            v = cache[x] = sigma(x)
        lines.append(str(v))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
