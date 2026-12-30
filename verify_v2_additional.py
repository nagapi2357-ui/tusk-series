#!/usr/bin/env python3
"""Checks for the later v2 corrections: Remark 4 (safe primes), Section 2.4
(cumulative mean), Remark 4 / Sections 5.1 and 5.4 (typical size of sopfr and T)."""
import math
import numpy as np

N = 500_000
spf = np.zeros(N + 1, dtype=np.int64)
for i in range(2, int(N**0.5) + 1):
    if spf[i] == 0:
        m = np.arange(i * i, N + 1, i)
        spf[m[spf[m] == 0]] = i
is_prime = spf == 0
is_prime[:2] = False
sopfr = np.zeros(N + 1, dtype=np.int64)
for n in range(2, N + 1):
    p = n if spf[n] == 0 else spf[n]
    sopfr[n] = p + sopfr[n // p]
T = np.zeros(N + 1, dtype=np.int64)
T[2:] = sopfr[2:] - sopfr[1:-1]

ok = True
def check(label, cond):
    global ok
    ok = ok and bool(cond)
    print(f"[{'PASS' if cond else 'FAIL'}] {label}")

# Remark 4: T(p) = (p-3)/2 exactly for safe primes p = 2q+1
safe = [p for p in range(5, N + 1) if is_prime[p] and is_prime[(p - 1) // 2]]
check(f"T(p) = (p-3)/2 for all {len(safe)} safe primes p <= {N}",
      all(T[p] == (p - 3) // 2 for p in safe))
check("13, 17, 29, 31 are not safe primes", not any(p in set(safe) for p in (13, 17, 29, 31)))
for L in (50_000, N):
    P = np.nonzero(is_prime[:L + 1])[0][1:]
    r = T[P] / P
    print(f"  odd primes <= {L}: {len(P)}, median T(p)/p = {np.median(r):.4f}, "
          f"mean = {r.mean():.4f}, share >= 0.993 = {(r >= 0.993).mean():.3f}")

# Table 7: top 3 distinct DFT peaks of T(n), n = 2..L (adjacent bins merged)
for L in (50_000, 100_000, 200_000, 500_000):
    x = T[2:L + 1].astype(float); x -= x.mean()
    P2 = np.abs(np.fft.rfft(x))**2; f = np.fft.rfftfreq(len(x))
    order = np.argsort(P2[1:])[::-1] + 1
    top = []
    for i in order:
        if all(abs(f[i] - g) > 2 / len(x) for g in top):
            top.append(f[i])
        if len(top) == 3: break
    print(f"  Table 7, N = {L}: " + ", ".join(f"{g:.4f}" for g in top))

# Section 2.4: sum_{n=2}^{M} T(n) = sopfr(M); mean = sopfr(M)/(M-1) <= M/(M-1),
# equality iff M prime or M = 4
cs = np.cumsum(T)
check("telescoping sum equals sopfr(M) for all M <= N", np.array_equal(cs[2:], sopfr[2:]))
eq = [M for M in range(2, N + 1) if sopfr[M] == M]
check("sopfr(M) = M only for primes and M = 4",
      all(is_prime[M] or M == 4 for M in eq) and 4 in eq)
for M in (4, 99_991, 100_000, 500_000):
    print(f"  cumulative mean at N = {M}: {sopfr[M] / (M - 1):.5f}")

# Sections 5.1 / 5.4: typical size
n = np.arange(2, N + 1)
print(f"  median |T(n)|, 2 <= n <= {N}: {np.median(np.abs(T[2:])):.0f}")
print(f"  median |T(n)|/n: {np.median(np.abs(T[2:]) / n):.3f}")
print(f"  median sopfr(n)/n: {np.median(sopfr[2:] / n):.3f}")
print(f"  mean sopfr(n) / (pi^2 N / (12 log N)): "
      f"{sopfr[2:].mean() / (math.pi**2 * N / (12 * math.log(N))):.3f}")

print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
