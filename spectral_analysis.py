#!/usr/bin/env python3
"""spectral_analysis.py — DFT analysis of the Tusk Series.

Reproduces Tables 6–8 of the paper: dominant spectral peaks in the
first N terms of T(n) = sopfr(n) - sopfr(n-1).

Usage:
    python3 spectral_analysis.py          # N=10000
    python3 spectral_analysis.py 50000    # custom N
"""

import sys
from math import isqrt, sqrt, pi, cos, sin, log


def sopfr(n: int) -> int:
    if n <= 1:
        return 0
    s, p = 0, 2
    while p * p <= n:
        while n % p == 0:
            s += p
            n //= p
        p += 1
    if n > 1:
        s += n
    return s


def T(n: int) -> int:
    return sopfr(n) - sopfr(n - 1)


def dft_magnitude(vals, top_k=20):
    """Compute DFT magnitudes and return top-k frequencies."""
    N = len(vals)
    mean = sum(vals) / N
    centred = [v - mean for v in vals]
    results = []
    for k in range(1, N // 2):
        f = k / N
        re = sum(centred[n] * cos(2 * pi * k * n / N) for n in range(N))
        im = sum(centred[n] * sin(2 * pi * k * n / N) for n in range(N))
        mag = (re * re + im * im) ** 0.5
        results.append((mag, f, k))
    results.sort(reverse=True)
    return results[:top_k]


if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 10_000
    print(f"Tusk Series spectral analysis, N={N}")
    vals = [T(n) for n in range(2, N + 2)]
    top = dft_magnitude(vals)
    print(f"{'Rank':>4}  {'Freq':>10}  {'Period':>10}  {'Magnitude':>14}")
    for rank, (mag, f, k) in enumerate(top, 1):
        period = 1 / f if f > 0 else float('inf')
        print(f"{rank:>4}  {f:>10.6f}  {period:>10.3f}  {mag:>14.1f}")
