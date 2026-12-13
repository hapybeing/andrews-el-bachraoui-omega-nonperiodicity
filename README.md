# Non-Eventual Periodicity of Ramanujan's Mock Theta Function $q\omega(q)$ Modulo Every Integer $m \ge 2$

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25150413.svg)](https://doi.org/10.5281/zenodo.25150413)
[![Verify & Build PDF](https://github.com/hapybeing/andrews-el-bachraoui-omega-nonperiodicity/actions/workflows/verify.yml/badge.svg)](https://github.com/hapybeing/andrews-el-bachraoui-omega-nonperiodicity/actions/workflows/verify.yml)

**Author:** Gaurang Kumar  
**Date:** December 13, 2026  
**Zenodo DOI:** [`10.5281/zenodo.25150413`](https://doi.org/10.5281/zenodo.25150413)  
**Target Open Problem:** Conjecture 1 of George E. Andrews and Mohamed El Bachraoui, *Periodicity of two-color partitions and their limits*, [`arXiv:2612.08279v1`](https://arxiv.org/abs/2612.08279) [math.NT] (December 4, 2026).

## Main Result

- **Theorem 1:** For every odd prime $p$, the Fourier coefficient sequence $\{a(n)\}_{n \ge 1}$ of $q\omega(q)$, where $\omega(q) = \sum_{n=0}^\infty \frac{q^{2n(n+1)}}{(q;q^2)_{n+1}^2}$ is Ramanujan's third-order mock theta function, is **not eventually periodic modulo $p$**.
- **Corollary 2:** Combined with Corollary 3 of Andrews and El Bachraoui ($p = 2$), the coefficient sequence $\{a(n)\}_{n \ge 1}$ of $q\omega(q)$ is **not eventually periodic modulo any integer $m \ge 2$**.

## Proof Overview

1. **Euler Pentagonal Gaps (Lemma 3):** Eventual periodicity of $q\omega(q)$ modulo $p$ with period $T \ge 1$ forces $(1-q^T)q\omega(q) \equiv P(q) \pmod{p}$ with $D = \deg P \ge 1$. Multiplying by $(q^2;q^2)_\infty = \sum_{k \in \mathbb{Z}} (-1)^k q^{k(3k-1)}$ forces the coefficients $\ell(m)$ of $L(q) := (q^2;q^2)_\infty\,q\omega(q)$ to be locally constant modulo $p$ along residue classes mod $T$ inside every quadratic gap interval $I_n = [3n^2+n+D+1,\, 3n^2+5n+1]$.
2. **Watson's Appell–Lerch Identity & Signed Divisor Sum (Lemmas 4–5):** Watson's (1936) representation yields the exact formula
   $$\ell(m) = \sum_{\substack{d \mid (4m-1) \\ 3d^2 = 4m-1}} \chi_{-4}(d) + 2 \sum_{\substack{d \mid (4m-1) \\ 1 \le d < \sqrt{(4m-1)/3}}} \chi_{-4}(d),$$
   which evaluates to $\ell(m) = 2$ whenever $4m-1 = P_1 > 3$ is prime and to $\ell(m) = 0$ whenever $4m-1 = q_0 P_2$ is a semiprime with $q_0 \equiv 3 \pmod{4}$ prime and $P_2 > 3q_0$ prime.
3. **Primes in Almost All Short Intervals in Arithmetic Progressions:** Since $|I_n| \asymp n \asymp \sqrt{m}$ exceeds the $X^{1/6+\varepsilon}$ threshold of Koukoulopoulos (2015, Theorem 1.1), almost every interval $I_n$ contains both a prime witness $m_1$ and a semiprime witness $m_2$ in the same residue class modulo $T$, forcing $2 = \ell(m_1) \equiv \ell(m_2) = 0 \pmod{p}$, contradicting $p$ odd.

## Repository Contents

| File | Description |
| --- | --- |
| `andrews_el_bachraoui_conj1_proof.tex` | Complete publication-ready LaTeX manuscript (compiles cleanly with `lualatex` or `pdflatex`). |
| `verify_andrews_el_bachraoui_conj1.py` | Standalone, standard-library-only exact-arithmetic Python 3 verification suite (5/5 test suites, 0 mismatches). |
| `.github/workflows/verify.yml` | GitHub Actions CI workflow that runs the verification suite and builds the PDF artifact on every push. |
| `.zenodo.json` | Zenodo archival metadata for automated DOI minting on GitHub release. |
| `CITATION.cff` | Citation File Format metadata. |
| `LICENSE` | MIT License (code) and CC-BY-4.0 (manuscript). |

## Reproducing the Verification & PDF

```bash
python3 verify_andrews_el_bachraoui_conj1.py
```

Expected result: **ALL 5 VERIFICATION SUITES PASSED (100% PASS, 0 MISMATCHES)** in under 1 second:
- Dual definitions of $q\omega(q)$ verified identically up to $q^{2000}$.
- Direct convolution $(q^2;q^2)_\infty\,q\omega(q)$, Watson's Appell–Lerch series, and the exact divisor-sum formula verified identically up to $m = 2000$.
- 506 prime cases ($\ell(m) = 2$) and 413 semiprime cases ($\ell(m) = 0$) verified with 0 failures.
- 36/36 explicit contradiction witnesses constructed across $T \in \{1,2,3,4,5,6,12,30,60\} \times D \in \{0,10,50,200\}$.

To compile the manuscript locally:

```bash
lualatex andrews_el_bachraoui_conj1_proof.tex
lualatex andrews_el_bachraoui_conj1_proof.tex
```
