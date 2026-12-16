#!/usr/bin/env python3
"""128 Big Numbers Divisor Sum: Fastest Python — make.fun program/v1 entry.

sigma(X) = sum of all positive divisors of X, for up to 128 integers
X in [2, 2^62-1]. Trial division by a sieved small-prime table, then
Brent-Pollard rho with a deterministic Miller-Rabin primality test for
the cofactor. Exact Python integers throughout (sums pass 2^64).

I/O: reads /input/<id>.in, writes /output/<id>.out (MAKEFUN_INPUT_DIR /
MAKEFUN_OUTPUT_DIR override for local grading). With no input directory,
runs the brief's example and writes entry.txt.
"""
import os
import pathlib
from math import gcd, isqrt


def _primes(limit):
    s = bytearray([1]) * (limit + 1)
    s[0] = s[1] = 0
    for i in range(2, isqrt(limit) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(2, limit + 1) if s[i]]


SMALL = _primes(10000)
_MR = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)


def _prime(n):
    # Miller-Rabin, deterministic for n < 3.3e24, so exact for 2^62-1.
    d = n - 1
    r = (d & -d).bit_length() - 1
    d >>= r
    for a in _MR:
        if a % n == 0:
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


def _rho(n):
    # Brent's variant of Pollard's rho: returns a nontrivial factor of n.
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        m = 128
        g = r = q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # A whole segment collided at once: replay to find the first
            # single-prime collision; if that too is n, retry with c + 1
            # (a different polynomial), else the same run would repeat.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def _split(n, fs):
    # n > 1 with no prime factor <= 10^4: split it into prime powers.
    if _prime(n):
        fs[n] = fs.get(n, 0) + 1
        return
    s = isqrt(n)
    if s * s == n:
        sub = {}
        _split(s, sub)
        for p, e in sub.items():
            fs[p] = fs.get(p, 0) + 2 * e
        return
    k = round(n ** (1 / 3))
    for k in (k - 1, k, k + 1):  # a prime cube splits at once, not by rho
        if k > 1 and k * k * k == n:
            sub = {}
            _split(k, sub)
            for p, e in sub.items():
                fs[p] = fs.get(p, 0) + 3 * e
            return
    d = _rho(n)
    _split(d, fs)
    _split(n // d, fs)


def sigma(x):
    s = 1
    n = x
    for p in SMALL:
        if p * p > n:
            break
        if n % p == 0:
            pk = ps = 1
            while n % p == 0:
                n //= p
                pk *= p
                ps += pk
            s *= ps
    if n > 1:
        if n < 100000000:  # no factor <= 10^4 and n < (10^4)^2: prime
            s *= n + 1
        else:
            fs = {}
            _split(n, fs)
            for p, e in fs.items():
                s *= (pow(p, e + 1) - 1) // (p - 1)
    return s


EXAMPLE = """3
12
999999937
1000000016000000063
"""


def _answers(text):
    tok = text.split()
    n = int(tok[0])
    cache = {}
    out = []
    for t in tok[1:1 + n]:
        x = int(t)
        r = cache.get(x)
        if r is None:
            r = cache[x] = sigma(x)
        out.append(str(r))
    return '\n'.join(out) + '\n'


def main():
    indir = os.environ.get('MAKEFUN_INPUT_DIR')
    outdir = os.environ.get('MAKEFUN_OUTPUT_DIR')
    if indir is None:
        indir = '/input' if os.path.isdir('/input') else None
    if outdir is None:
        outdir = '/output' if os.path.isdir('/output') else '.'
    if indir is not None:
        for name in os.listdir(indir):
            if name.endswith('.in'):
                cid = name[:-3]
                data = pathlib.Path(indir, name).read_text()
                pathlib.Path(outdir, cid + '.out').write_text(_answers(data))
    else:
        text = _answers(EXAMPLE)
        pathlib.Path(outdir, 'entry.txt').write_text(text)
        print(text, end='')


main()
