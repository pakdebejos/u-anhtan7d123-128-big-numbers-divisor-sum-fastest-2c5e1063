# Divisor sum sigma(X) for up to 128 integers below 2**62.
# Reference-style variant: plain trial division by the sieved primes
# below 1000, Miller-Rabin to the seven bases proven below 2**64,
# isqrt split for perfect squares, Pollard-Brent with a gcd every
# 64 steps and the next polynomial constant on a failed run.
# Pure standard library, deterministic, reads /input, writes /output.
import os
from collections import Counter
from math import gcd, isqrt

_sieve = bytearray(b"\x01") * 1000
PRIMES = []
for _i in range(2, 1000):
    if _sieve[_i]:
        PRIMES.append(_i)
        _sieve[_i * _i:: _i] = b"\x00" * len(_sieve[_i * _i:: _i])
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    # n is coprime to every prime below 1000 (trial division ran first,
    # and rho factors of such an n are coprime to them too).
    if n < 1018081:
        return True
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


def rho(n):
    # Brent's cycle search; retry with the next polynomial on failure.
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(64, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 64
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def sigma(n):
    out = []
    for p in PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            out.append(p)
            n //= p
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        d = rho(m)
        stack.append(d)
        stack.append(m // d)
    total = 1
    for p, e in Counter(out).items():
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    # The grader puts one case in /input/<id>.in; answer in /output,
    # with stdin/stdout as the local-testing fallback.
    if os.path.isdir("/input") and os.listdir("/input"):
        name = os.listdir("/input")[0]
        data = open("/input/" + name, "rb").read().split()
        os.makedirs("/output", exist_ok=True)
        out = open("/output/" + name.rsplit(".", 1)[0] + ".out", "w")
    else:
        import sys
        data = sys.stdin.buffer.read().split()
        out = sys.stdout
    nums = list(map(int, data))
    out.write("\n".join(str(sigma(n)) for n in nums[1:1 + nums[0]]) + "\n")


if __name__ == "__main__":
    main()
