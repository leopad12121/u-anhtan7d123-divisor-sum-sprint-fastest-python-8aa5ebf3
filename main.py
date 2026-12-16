import os
from math import gcd, isqrt

# Small primes for trial division, sieved once at start-up.
def _primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i, v in enumerate(sieve) if v]

SMALL = _primes(1000)
# Product of the small odd primes, in two chunks, for a fast gcd screen:
# one gcd tells whether any small prime divides n at all.
_CHUNK = 1
for _p in SMALL[1:]:
    _CHUNK *= _p

# Deterministic Miller-Rabin bases for n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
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


def pollard(n):
    """Brent's Pollard rho; returns a nontrivial factor of composite n."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        m = 128
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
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
        c += 1  # this polynomial cycled without a factor; try the next


def factor(n, out):
    """Append the prime factors of n (with multiplicity) to out."""
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        factor(r, out)
        factor(r, out)
        return
    d = pollard(n)
    factor(d, out)
    factor(n // d, out)


def sigma(n):
    """Sum of all positive divisors of n."""
    result = 1
    # Strip small factors. The gcd screen skips the per-prime loop
    # entirely when no small odd prime divides what is left.
    if n % 2 == 0:
        e = (n & -n).bit_length() - 1
        n >>= e
        result *= (1 << (e + 1)) - 1
    if n > 1 and gcd(n, _CHUNK) > 1:
        for p in SMALL[1:]:
            if p * p > n:
                break
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                result *= (pow(p, e + 1) - 1) // (p - 1)
                if n == 1:
                    break
    if n == 1:
        return result
    if is_prime(n):
        return result * (n + 1)
    facs = []
    factor(n, facs)
    facs.sort()
    i = 0
    while i < len(facs):
        p = facs[i]
        e = 1
        i += 1
        while i < len(facs) and facs[i] == p:
            e += 1
            i += 1
        result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def main():
    names = os.listdir("/input")
    name = names[0]
    with open("/input/" + name, "rb") as f:
        data = f.read().split()
    nums = [int(tok) for tok in data[1:]]
    cache = {}
    lines = []
    for x in nums:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        lines.append(str(v))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    os.makedirs("/output", exist_ok=True)
    with open("/output/" + out_name, "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
