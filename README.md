# The Tusk Series

Code accompanying *The Tusk Series: First Differences of the Sum-of-Prime-Factors Function* by Adrian Tusk and Nagaπ.

- Version 1 (April 2026): [10.5281/zenodo.19852116](https://doi.org/10.5281/zenodo.19852116)
- All versions (concept DOI): [10.5281/zenodo.19852115](https://doi.org/10.5281/zenodo.19852115)

The Tusk Series is \(T(n) = \mathrm{sopfr}(n) - \mathrm{sopfr}(n-1)\) for \(n \ge 2\), where sopfr is the sum of prime factors with multiplicity and sopfr(1) = 0.

## Version 2 verification

| File | What it checks |
|---|---|
| `verify_v2.py` | Table 1 (all 30 entries); the withdrawal of T(kn) = T(n); the replacement Theorem 6 (the sum of T(j) over k(n−1) < j ≤ kn equals T(n)) for k = 2..10, n ≤ 100,000; the octave case T(2n−1) + T(2n) = T(n); the Corollary (the sum of T(j) from n+1 to kn equals sopfr(k)); Proposition 3 for all primes up to 10^6 |
| `verify_v2_additional.py` | Remark 4 (safe primes give T(p) = (p−3)/2); Section 2.4 (cumulative mean sopfr(N)/(N−1)); the typical-size statistics used in Remark 4 and Sections 5.1 and 5.4; the distinct top frequencies in Table 7 |

The `*_output.txt` files hold the output of each script.

```
pip install -r requirements.txt
python verify_v2.py
python verify_v2_additional.py
```

## Licence

MIT (see `LICENSE`).
