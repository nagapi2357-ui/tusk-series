# The Tusk Series

**Paper:** Balisimo & Nagaπ (2026). *The Tusk Series: First Differences of the Sum-of-Prime-Factors Function.*
**DOI:** [10.5281/zenodo.19852116](https://doi.org/10.5281/zenodo.19852116) (cite v2 or later)

## Definition

For every integer n ≥ 2, define T(n) = sopfr(n) − sopfr(n−1), where sopfr(n) is the sum of prime factors of n counted with multiplicity (sopfr(1) = 0).

## Key results (v2)

**Theorem 6 (corrected).** For all positive integers k and n,

    Σ T(j)  for j = k(n-1)+1 to kn  =  T(n)

The sum of k consecutive Tusk-series terms spanning the block (k(n−1), kn] always equals T(n). For k=2 this gives the octave relation:

    T(2n − 1) + T(2n) = T(n)   for all n ≥ 2

**Corollary.** For all positive integers k and n,

    Σ T(j)  for j = n+1 to kn  =  sopfr(k)

In particular, the terms from n+1 through 2n always sum to 2.

**Note:** Individual terms are not scale-invariant. T(2) = 2, T(4) = 1. The scale-invariance claim from v1 Theorem 6 (T(kn) = T(n)) is false and has been corrected in v2.

## Code

- **`verify_v2.py`** — verifies Theorem 6, Corollary, and all errata against computed sopfr values
- **`spectral_analysis.py`** — DFT analysis of the first N terms; reproduces Tables 6–8 of the paper

## Citing

If you use this code, cite the paper:

    @software{tusk_series_2026,
      author = {Balisimo, Tusk and {Nagaπ}},
      title  = {The Tusk Series — verification code},
      year   = {2026},
      url    = {https://github.com/nagapi2357-ui/tusk-series},
      doi    = {10.5281/zenodo.19852116}
    }

## Licence

MIT © 2026 Tusk Balisimo
