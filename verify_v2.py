#!/usr/bin/env python3
"""Independent verification of every number touched by, or depending on, the
Theorem 6 correction in Tusk Series v2. Uses a smallest-prime-factor sieve."""
import numpy as np

NMAX = 1_000_000
spf = np.zeros(NMAX + 1, dtype=np.int64)
for i in range(2, int(NMAX**0.5) + 1):
    if spf[i] == 0:
        m = np.arange(i * i, NMAX + 1, i)
        unset = spf[m] == 0
        spf[m[unset]] = i
primes_mask = spf == 0
primes_mask[:2] = False

sopfr = np.zeros(NMAX + 1, dtype=np.int64)  # sopfr(1) = 0
for n in range(2, NMAX + 1):
    p = n if spf[n] == 0 else spf[n]
    sopfr[n] = p + sopfr[n // p]

def T(n):
    return int(sopfr[n] - sopfr[n - 1])

ok = True
def check(label, cond):
    global ok
    ok = ok and bool(cond)
    print(f"[{'PASS' if cond else 'FAIL'}] {label}")

def sopfr_direct(n):
    s, m, d = 0, n, 2
    while d * d <= m:
        while m % d == 0:
            s += d; m //= d
        d += 1
    if m > 1:
        s += m
    return s
check("sieve sopfr matches direct factorisation for n=1..5000 and random n up to 1e6",
      all(sopfr[n] == sopfr_direct(n) for n in range(1, 5001)) and
      all(sopfr[n] == sopfr_direct(int(n)) for n in np.random.default_rng(1).integers(2, NMAX, 300)))

print("\n== Table 1 (original printed values, n = 2..31) ==")
orig_table = {2:1, 3:1, 4:1, 5:1, 6:0, 7:2, 8:-1, 9:0, 10:1, 11:4, 12:-4, 13:6, 14:-4, 15:-1, 16:0,
              17:9, 18:-9, 19:11, 20:-10, 21:1, 22:3, 23:10, 24:-14, 25:1, 26:5, 27:-6, 28:2, 29:18, 30:-19, 31:21}
computed = {n: T(n) for n in range(2, 32)}
print("computed:", " ".join(f"{n}:{computed[n]}" for n in range(2, 32)))
diffs = [n for n in orig_table if orig_table[n] != computed[n]]
print("entries differing from original Table 1:", diffs)
check("only T(2) differs, and T(2) = 2 = sopfr(2)-sopfr(1) = %d-%d" % (sopfr[2], sopfr[1]),
      diffs == [2] and computed[2] == 2 and len(orig_table) == 30)

print("\n== Counterexample to original Theorem 6 ==")
print(f"T(2)={T(2)}, T(4)={T(4)} = sopfr(4)-sopfr(3) = {sopfr[4]}-{sopfr[3]}")
check("T(4) != T(2)", T(4) != T(2))
viol = sum(1 for k in range(2, 11) for n in range(2, 1001) if T(k * n) != T(n))
tot = 9 * 999
print(f"T(kn) = T(n) fails in {viol} of {tot} pairs (k=2..10, n=2..1000)")

print("\n== Example in replacement Section 3 ==")
print(f"T(11)={T(11)}, T(21)={T(21)}, T(22)={T(22)}, sum={T(21)+T(22)}")
check("T(11)=4 and T(21)+T(22)=1+3=4", T(11) == 4 and T(21) == 1 and T(22) == 3 and T(21) + T(22) == 4)

print("\n== Generalised Theorem 6: sum_{j=k(n-1)+1}^{kn} T(j) = T(n) ==")
allgood = True
for k in range(2, 11):
    nmax = min(100_000, NMAX // k)
    n = np.arange(2, nmax + 1)
    block = sopfr[k * n] - sopfr[k * (n - 1)]
    good = np.array_equal(block, sopfr[n] - sopfr[n - 1])
    allgood &= good
    print(f"  k={k:2d}: n=2..{nmax}: {'holds for all n' if good else 'FAILS'}")
check("generalised Theorem 6 holds for k=2..10 and n up to 1e5 (k*n <= 1e6)", allgood)

print("\n== Octave iteration: sum over 2^r(n-1) < j <= 2^r n equals T(n) ==")
g = True
for r in range(1, 8):
    k = 2 ** r
    n = np.arange(2, NMAX // k + 1)
    g &= np.array_equal(sopfr[k * n] - sopfr[k * (n - 1)], sopfr[n] - sopfr[n - 1])
check("r = 1..7 octave steps", g)

print("\n== Corollary: sum_{j=n+1}^{kn} T(j) = sopfr(k) ==")
c = True
for k in range(1, 11):
    nmax = min(100_000, NMAX // k)
    n = np.arange(1, nmax + 1)
    good = np.array_equal(sopfr[k * n] - sopfr[n], np.full(len(n), sopfr[k]))
    c &= good
    print(f"  k={k:2d}: n=1..{nmax}: {'holds' if good else 'FAILS'} (sopfr(k)={sopfr[k]})")
check("corollary holds for k=1..10, n up to 1e5", c)
n = np.arange(1, 500_001)
check("sum of T from n+1 through 2n equals 2 for all n=1..500000", np.all(sopfr[2 * n] - sopfr[n] == 2))

print("\n== Proposition 3 ==")
P = np.nonzero(primes_mask[:NMAX + 1])[0]
P3 = P[P >= 3]
check(f"sopfr(m) <= m for all m = 1..{NMAX}", np.all(sopfr[1:] <= np.arange(1, NMAX + 1)))
check(f"sopfr(p-1) < p for every prime p, 2 <= p <= {NMAX} ({len(P)} primes)", np.all(sopfr[P - 1] < P))
check("T(p) = p - sopfr(p-1) > 0 for every prime 3 <= p <= 1e6", np.all(P3 - sopfr[P3 - 1] > 0))
print(f"  p=3: p-1=2 is prime, sopfr(2)={sopfr[2]} < 3, T(3)={T(3)}  (original proof's 'p-1 is composite' fails here)")
comp_fail = [int(p) for p in P3 if primes_mask[p - 1]]
print(f"  primes p<=1e6 with p-1 prime (so original proof's premise fails): {len(comp_fail)}; first few {comp_fail[:8]}")
eq = [int(m) for m in range(2, 50) if sopfr[m] == m]
print(f"  sopfr(m) = m for m in 2..49: {eq} (the primes)")

print("\n== Proposition 5 side values quoted in text ==")
print(f"  T(18)={T(18)}, sopfr(18)={sopfr[18]}; T(30)={T(30)}, sopfr(30)={sopfr[30]}")
check("T(18) = 8-17 = -9 and T(30) = 10-29 = -19", T(18) == -9 and sopfr[18] == 8 and T(30) == -19 and sopfr[30] == 10)

print("\n== Remark 10 side check: first differences of Omega ==")
Omega = np.zeros(NMAX + 1, dtype=np.int64)
for n in range(2, NMAX + 1):
    Omega[n] = 1 + Omega[n // (n if spf[n] == 0 else spf[n])]
dO = lambda n: int(Omega[n] - Omega[n - 1])
print(f"  DeltaOmega(2)={dO(2)}, DeltaOmega(4)={dO(4)}")
g = all(sum(dO(j) for j in range(k*(n-1)+1, k*n+1)) == dO(n) for k in range(2, 8) for n in range(2, 500))
check("aggregated relation also holds for Delta Omega (illustrates 'not unique to sopfr')", g)

print("\nOVERALL:", "ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
