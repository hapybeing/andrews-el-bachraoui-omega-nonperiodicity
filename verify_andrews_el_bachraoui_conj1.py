#!/usr/bin/env python3
"""
Independent Computational Verification of Conjecture 1 of
Andrews & El Bachraoui (arXiv:2612.08279v1, December 4, 2026).

This standalone, standard-library-only Python 3 script verifies all algebraic
and numerical components of the proof of Conjecture 1 using exact arbitrary-
precision integer arithmetic (zero floating-point approximations):

  1. Exact coefficientwise equality up to q^2000 between both definitions of
     q * omega(q):
       (a) sum_{n>=0} q^{n+1} / (q; q^2)_{n+1}
       (b) q * sum_{n>=0} q^{2n(n+1)} / (q; q^2)_{n+1}^2
  2. Exact equality up to q^2000 between:
       - L(q) = (q^2; q^2)_inf * q * omega(q) computed directly (with
         (q^2; q^2)_inf verified against both the finite product and Euler's
         Pentagonal Number Theorem), and
       - Watson's (1936) Appell-Lerch identity:
         sum_{n>=0} (-1)^n q^{3n^2+3n+1} (1 + q^{2n+1}) / (1 - q^{2n+1}).
  3. Exact divisor-sum formula for l(m) = [q^m] L(q) for all 1 <= m <= 2000:
       l(m) = sum_{d|(4m-1), 3d^2 = 4m-1} chi_{-4}(d)
              + 2 * sum_{d|(4m-1), 1 <= d < sqrt((4m-1)/3)} chi_{-4}(d).
  4. Prime Evaluation (4m-1 = P_1 > 3 prime => l(m) = 2) and Semiprime
     Evaluation (4m-1 = q_0 * P_2, q_0 == 3 mod 4 prime, P_2 > 3*q_0 prime
     => l(m) = 0) across all qualifying 1 <= m <= 2000.
  5. Euler's Pentagonal Number Theorem gap intervals
       I_n = [3n^2 + n + D + 1, 3n^2 + 5n + 1]
     and explicit contradiction witnesses (n, m_1, m_2) with m_1, m_2 in I_n,
     m_1 == m_2 (mod T), l(m_1) = 2, and l(m_2) = 0 across all 36 (T, D) pairs
     for T in {1, 2, 3, 4, 5, 6, 12, 30, 60} and D in {0, 10, 50, 200}.

Usage:
    python3 verify_andrews_el_bachraoui_conj1.py
"""

from __future__ import annotations

import math
import time
from typing import Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# Number-theoretic utilities (exact integer arithmetic)
# ---------------------------------------------------------------------------

def chi_neg4(d: int) -> int:
    """Primitive Dirichlet character modulo 4."""
    r = d & 3
    if r == 1:
        return 1
    if r == 3:
        return -1
    return 0


def is_prime(n: int) -> bool:
    """Deterministic Miller-Rabin primality test (exact for all n < 3.3e24)."""
    if n < 2:
        return False
    small_primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small_primes:
        if n == p:
            return True
        if n % p == 0:
            return False

    # Write n - 1 = d * 2^s with d odd
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1

    for a in small_primes:
        if a >= n:
            break
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def smallest_prime_factor(n: int) -> int:
    """Return the smallest prime factor of an odd integer n >= 3."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    f = 5
    limit = math.isqrt(n)
    while f <= limit:
        if n % f == 0:
            return f
        if n % (f + 2) == 0:
            return f + 2
        f += 6
    return n


def qualifying_semiprime_factors(M: int) -> Optional[Tuple[int, int]]:
    """
    If M = q_0 * P_2 with q_0 == 3 (mod 4) prime and P_2 > 3 * q_0 prime,
    return (q_0, P_2); otherwise return None.

    Note: Since q_0 < 3 * q_0 < P_2, q_0 is uniquely the smallest prime factor
    of M, and P_2 = M // q_0.
    """
    if M < 33 or (M & 3) != 3:
        return None
    if is_prime(M):
        return None
    q0 = smallest_prime_factor(M)
    if (q0 & 3) != 3:
        return None
    p2 = M // q0
    if p2 > 3 * q0 and is_prime(p2):
        return (q0, p2)
    return None


def all_divisors(M: int) -> List[int]:
    """Return all positive divisors of M."""
    small: List[int] = []
    large: List[int] = []
    limit = math.isqrt(M)
    for d in range(1, limit + 1):
        if M % d == 0:
            small.append(d)
            q = M // d
            if q != d:
                large.append(q)
    large.reverse()
    return small + large


def l_divisor_sum_exact(m: int) -> int:
    """
    Evaluate the exact divisor-sum formula over all divisors of 4m - 1:
      l(m) = sum_{d|(4m-1), 3d^2 = 4m-1} chi_{-4}(d)
             + 2 * sum_{d|(4m-1), 1 <= d < sqrt((4m-1)/3)} chi_{-4}(d)
    using exact integer inequalities 3*d^2 == 4m-1 and 3*d^2 < 4m-1.
    """
    M = 4 * m - 1
    divs = all_divisors(M)
    eq_sum = 0
    lt_sum = 0
    for d in divs:
        lhs = 3 * d * d
        if lhs == M:
            eq_sum += chi_neg4(d)
        elif lhs < M:
            lt_sum += chi_neg4(d)
    return eq_sum + 2 * lt_sum


def l_divisor_sum_bounded(m: int) -> int:
    """
    Fast exact evaluation of the same divisor-sum formula by scanning only
    1 <= d <= isqrt((4m - 1) // 3). Equivalent since 3*d^2 <= M iff
    d^2 <= M // 3 iff d <= isqrt(M // 3).
    """
    M = 4 * m - 1
    limit = math.isqrt(M // 3)
    eq_sum = 0
    lt_sum = 0
    for d in range(1, limit + 1):
        if M % d == 0:
            lhs = 3 * d * d
            if lhs == M:
                eq_sum += chi_neg4(d)
            else:
                lt_sum += chi_neg4(d)
    return eq_sum + 2 * lt_sum


# ---------------------------------------------------------------------------
# Component 1: q * omega(q) via both definitions
# ---------------------------------------------------------------------------

def compute_q_omega_def_a(N: int) -> List[int]:
    """
    Compute [q^0 .. q^N] of
      sum_{n >= 0} q^{n+1} / (q; q^2)_{n+1}
    via incremental exact series division by (1 - q^{2n+1}).
    """
    series = [0] * (N + 1)
    denom_inv = [0] * (N + 1)
    denom_inv[0] = 1

    for n in range(N):
        step = 2 * n + 1
        for k in range(step, N + 1):
            denom_inv[k] += denom_inv[k - step]
        shift = n + 1
        for k in range(shift, N + 1):
            series[k] += denom_inv[k - shift]

    return series


def compute_q_omega_def_b(N: int) -> List[int]:
    """
    Compute [q^0 .. q^N] of
      q * sum_{n >= 0} q^{2n(n+1)} / (q; q^2)_{n+1}^2
    via incremental exact series division by (1 - q^{2n+1})^2.
    """
    series = [0] * (N + 1)
    denom_inv_sq = [0] * (N + 1)
    denom_inv_sq[0] = 1

    n = 0
    while True:
        shift = 2 * n * (n + 1) + 1
        if shift > N:
            break
        step = 2 * n + 1
        for _ in range(2):
            for k in range(step, N + 1):
                denom_inv_sq[k] += denom_inv_sq[k - step]
        for k in range(shift, N + 1):
            series[k] += denom_inv_sq[k - shift]
        n += 1

    return series


# ---------------------------------------------------------------------------
# Component 2: (q^2; q^2)_inf, L(q) direct, and Watson's Appell-Lerch sum
# ---------------------------------------------------------------------------

def compute_euler_q2_product(N: int) -> List[int]:
    """Compute (q^2; q^2)_inf mod q^{N+1} directly as prod_{k>=1} (1 - q^{2k})."""
    poly = [0] * (N + 1)
    poly[0] = 1
    for k in range(1, N // 2 + 1):
        step = 2 * k
        for i in range(N, step - 1, -1):
            poly[i] -= poly[i - step]
    return poly


def compute_euler_q2_pnt(N: int) -> List[int]:
    """
    Compute (q^2; q^2)_inf mod q^{N+1} via Euler's Pentagonal Number Theorem:
      (q^2; q^2)_inf = sum_{k in Z} (-1)^k q^{k(3k-1)}.
    """
    poly = [0] * (N + 1)
    poly[0] = 1
    k = 1
    while True:
        sign = -1 if (k & 1) else 1
        e_pos = k * (3 * k - 1)
        e_neg = k * (3 * k + 1)
        if e_pos > N and e_neg > N:
            break
        if e_pos <= N:
            poly[e_pos] += sign
        if e_neg <= N:
            poly[e_neg] += sign
        k += 1
    return poly


def multiply_series_sparse_left(sparse_left: List[int], right: List[int], N: int) -> List[int]:
    """Exact truncated Cauchy product up to q^N exploiting sparsity of left factor."""
    nz = [(i, c) for i, c in enumerate(sparse_left) if c != 0]
    out = [0] * (N + 1)
    for i, c in nz:
        if c == 1:
            for j in range(0, N - i + 1):
                out[i + j] += right[j]
        elif c == -1:
            for j in range(0, N - i + 1):
                out[i + j] -= right[j]
        else:
            for j in range(0, N - i + 1):
                out[i + j] += c * right[j]
    return out


def compute_L_watson(N: int) -> List[int]:
    """
    Compute Watson's (1936) Appell-Lerch series mod q^{N+1}:
      sum_{n >= 0} (-1)^n q^{3n^2 + 3n + 1} (1 + q^{2n+1}) / (1 - q^{2n+1}).
    """
    L = [0] * (N + 1)
    n = 0
    while True:
        s = 3 * n * n + 3 * n + 1
        if s > N:
            break
        sign = 1 if (n % 2 == 0) else -1
        step = 2 * n + 1
        L[s] += sign
        for m in range(s + step, N + 1, step):
            L[m] += 2 * sign
        n += 1
    return L


# ---------------------------------------------------------------------------
# Component 5: Gap intervals and explicit contradiction witnesses
# ---------------------------------------------------------------------------

def verify_pnt_gap_intervals(max_n: int = 50) -> int:
    """
    Verify directly on the expansion of (q^2; q^2)_inf up to
    3*max_n^2 + 5*max_n + 2 that for every 1 <= n <= max_n:
      - [q^{3n^2 + n}] (q^2; q^2)_inf == (-1)^n
      - [q^{3n^2 + 5n + 2}] (q^2; q^2)_inf == (-1)^{n+1}
      - [q^r] (q^2; q^2)_inf == 0 for all 3n^2 + n < r < 3n^2 + 5n + 2.
    """
    max_deg = 3 * max_n * max_n + 5 * max_n + 2
    euler_prod = compute_euler_q2_product(max_deg)
    euler_pnt = compute_euler_q2_pnt(max_deg)
    assert euler_prod == euler_pnt, "Product vs PNT mismatch on extended range!"

    for n in range(1, max_n + 1):
        left_exp = 3 * n * n + n
        right_exp = 3 * n * n + 5 * n + 2
        expected_left = -1 if (n & 1) else 1
        expected_right = -expected_left
        assert euler_prod[left_exp] == expected_left
        assert euler_prod[right_exp] == expected_right
        for r in range(left_exp + 1, right_exp):
            assert euler_prod[r] == 0, f"Non-zero coefficient inside gap at n={n}, r={r}"

    return max_deg


def find_contradiction_witness(
    T: int, D: int, L_table: List[int]
) -> Tuple[int, int, int, int, Tuple[int, int], int, int]:
    """
    Find the smallest n >= 1 and explicit contradiction witness (m_1, m_2) in
      I_n = [3n^2 + n + D + 1, 3n^2 + 5n + 1]
    such that:
      - m_1 == m_2 (mod T), m_1 != m_2
      - 4*m_1 - 1 = P_1 > 3 is prime          (so l(m_1) = 2)
      - 4*m_2 - 1 = q_0 * P_2 with q_0 == 3 (mod 4) prime, P_2 > 3*q_0 prime
                                              (so l(m_2) = 0)
    Returns (n, m_1, m_2, P_1, (q_0, P_2), l(m_1), l(m_2)).
    """
    # Need |I_n| = 4n - D >= T + 1 so at least two integers in I_n share a residue mod T
    n_start = max(1, (D + T + 4) // 4)
    n = n_start
    while True:
        lo = 3 * n * n + n + D + 1
        hi = 3 * n * n + 5 * n + 1
        if lo <= hi:
            prime_by_res: Dict[int, Tuple[int, int]] = {}
            semi_by_res: Dict[int, Tuple[int, Tuple[int, int]]] = {}

            for m in range(lo, hi + 1):
                r = m % T
                M = 4 * m - 1

                if r not in prime_by_res and M > 3 and is_prime(M):
                    prime_by_res[r] = (m, M)
                elif r not in semi_by_res:
                    fac = qualifying_semiprime_factors(M)
                    if fac is not None:
                        semi_by_res[r] = (m, fac)

                if r in prime_by_res and r in semi_by_res:
                    m1, p1 = prime_by_res[r]
                    m2, (q0, p2) = semi_by_res[r]
                    # Independent exact verification of all witness conditions
                    assert lo <= m1 <= hi and lo <= m2 <= hi
                    assert m1 != m2 and (m1 - m2) % T == 0
                    assert m1 - (3 * n * n + n) >= D + 1
                    assert m2 - (3 * n * n + n) >= D + 1
                    assert 4 * m1 - 1 == p1 and p1 > 3 and is_prime(p1)
                    assert 4 * m2 - 1 == q0 * p2 and (q0 & 3) == 3
                    assert is_prime(q0) and is_prime(p2) and p2 > 3 * q0

                    l_m1 = l_divisor_sum_bounded(m1)
                    l_m2 = l_divisor_sum_bounded(m2)
                    assert l_m1 == 2, f"Expected l({m1})=2, got {l_m1}"
                    assert l_m2 == 0, f"Expected l({m2})=0, got {l_m2}"
                    if m1 < len(L_table):
                        assert L_table[m1] == 2
                    if m2 < len(L_table):
                        assert L_table[m2] == 0
                    return (n, m1, m2, p1, (q0, p2), l_m1, l_m2)
        n += 1


# ---------------------------------------------------------------------------
# Main verification suite
# ---------------------------------------------------------------------------

def main() -> None:
    t_global = time.perf_counter()
    N = 2000

    print("=" * 78)
    print("COMPUTATIONAL VERIFICATION: ANDREWS & EL BACHRAOUI (arXiv:2612.08279v1)")
    print("Conjecture 1 — Non-periodicity of Ramanujan's Mock Theta Function omega(q)")
    print("=" * 78)

    # -----------------------------------------------------------------------
    # 1. q * omega(q) via Definition (a) and Definition (b)
    # -----------------------------------------------------------------------
    t0 = time.perf_counter()
    q_omega_a = compute_q_omega_def_a(N)
    q_omega_b = compute_q_omega_def_b(N)
    assert len(q_omega_a) == N + 1 and len(q_omega_b) == N + 1
    mismatches_1 = sum(1 for m in range(N + 1) if q_omega_a[m] != q_omega_b[m])
    assert mismatches_1 == 0, f"q*omega(q) mismatch count: {mismatches_1}"
    dt1 = time.perf_counter() - t0

    print(f"\n[1/5] q*omega(q) Dual-Definition Verification (0 <= m <= {N})")
    print(f"      Def (a): sum_{{n>=0}} q^{{n+1}} / (q; q^2)_{{n+1}}")
    print(f"      Def (b): q * sum_{{n>=0}} q^{{2n(n+1)}} / (q; q^2)_{{n+1}}^2")
    print(f"      First 12 coeffs (m=1..12): {q_omega_a[1:13]}")
    print(f"      [q^{N}] q*omega(q) has {len(str(q_omega_a[N]))} decimal digits")
    print(f"      Mismatches: {mismatches_1} / {N + 1}  -->  PASS ({dt1:.3f}s)")

    # -----------------------------------------------------------------------
    # 2. L(q) = (q^2; q^2)_inf * q*omega(q) vs Watson's (1936) Appell-Lerch
    # -----------------------------------------------------------------------
    t0 = time.perf_counter()
    euler_prod = compute_euler_q2_product(N)
    euler_pnt = compute_euler_q2_pnt(N)
    assert euler_prod == euler_pnt, "(q^2; q^2)_inf product vs PNT mismatch!"
    L_direct = multiply_series_sparse_left(euler_prod, q_omega_a, N)
    L_watson = compute_L_watson(N)
    assert L_direct[0] == 0 and L_watson[0] == 0
    mismatches_2 = sum(1 for m in range(1, N + 1) if L_direct[m] != L_watson[m])
    assert mismatches_2 == 0, f"L(q) mismatch count: {mismatches_2}"
    dt2 = time.perf_counter() - t0

    print(f"\n[2/5] L(q) Direct Convolution vs Watson's (1936) Appell-Lerch (1 <= m <= {N})")
    print(f"      (q^2; q^2)_inf direct product vs PNT: EXACT MATCH")
    print(f"      First 15 values l(1..15): {L_direct[1:16]}")
    print(f"      Range of l(m) on 1..{N}: [{min(L_direct[1:])}, {max(L_direct[1:])}]")
    print(f"      Mismatches: {mismatches_2} / {N}  -->  PASS ({dt2:.3f}s)")

    # -----------------------------------------------------------------------
    # 3. Exact divisor-sum formula for l(m)
    # -----------------------------------------------------------------------
    t0 = time.perf_counter()
    mismatches_3 = 0
    for m in range(1, N + 1):
        val_exact = l_divisor_sum_exact(m)
        val_bounded = l_divisor_sum_bounded(m)
        if val_exact != L_direct[m] or val_bounded != L_direct[m]:
            mismatches_3 += 1
    assert mismatches_3 == 0, f"Divisor-sum mismatch count: {mismatches_3}"
    dt3 = time.perf_counter() - t0

    print(f"\n[3/5] Exact Divisor-Sum Formula for l(m) (1 <= m <= {N})")
    print(f"      Checked full-divisor & bounded-divisor sums against L(q)")
    print(f"      Mismatches: {mismatches_3} / {N}  -->  PASS ({dt3:.3f}s)")

    # -----------------------------------------------------------------------
    # 4. Prime Evaluation and Semiprime Evaluation across 1 <= m <= 2000
    # -----------------------------------------------------------------------
    t0 = time.perf_counter()
    prime_count = 0
    prime_failures = 0
    semiprime_count = 0
    semiprime_failures = 0

    for m in range(1, N + 1):
        M = 4 * m - 1
        if M > 3 and is_prime(M):
            prime_count += 1
            if L_direct[m] != 2:
                prime_failures += 1
        else:
            fac = qualifying_semiprime_factors(M)
            if fac is not None:
                semiprime_count += 1
                if L_direct[m] != 0:
                    semiprime_failures += 1

    assert prime_count > 0 and prime_failures == 0
    assert semiprime_count > 0 and semiprime_failures == 0
    dt4 = time.perf_counter() - t0

    print(f"\n[4/5] Prime & Semiprime Evaluations (1 <= m <= {N})")
    print(f"      Prime cases (4m-1 = P_1 > 3 prime):             {prime_count:4d} tested, "
          f"{prime_failures} failures (all l(m) = 2)")
    print(f"      Semiprime cases (4m-1 = q_0*P_2, P_2 > 3*q_0):  {semiprime_count:4d} tested, "
          f"{semiprime_failures} failures (all l(m) = 0)")
    print(f"      Status: PASS ({dt4:.3f}s)")

    # -----------------------------------------------------------------------
    # 5. Euler PNT gap intervals & explicit contradiction witnesses
    # -----------------------------------------------------------------------
    t0 = time.perf_counter()
    max_gap_n = 50
    max_gap_deg = verify_pnt_gap_intervals(max_gap_n)

    T_suite = [1, 2, 3, 4, 5, 6, 12, 30, 60]
    D_suite = [0, 10, 50, 200]

    witnesses = []
    for T in T_suite:
        for D in D_suite:
            w = find_contradiction_witness(T, D, L_direct)
            witnesses.append((T, D, *w))
    dt5 = time.perf_counter() - t0

    print(f"\n[5/5] Euler PNT Gap Intervals & Contradiction Witnesses")
    print(f"      Verified zero-coefficient PNT gaps (3n^2+n, 3n^2+5n+2) for 1 <= n <= {max_gap_n} "
          f"(degree <= {max_gap_deg})")
    print(f"      Constructed & verified {len(witnesses)} explicit witnesses across "
          f"T in {T_suite} x D in {D_suite}:\n")

    header = (
        f"      {'T':>3} {'D':>4} {'n':>4} | {'m_1':>7} {'4m_1-1 (P_1)':>13} | "
        f"{'m_2':>7} {'4m_2-1 = q_0*P_2':>18} | {'l(m_1)':>6} {'l(m_2)':>6}"
    )
    print(header)
    print("      " + "-" * (len(header) - 6))
    for T, D, n, m1, m2, p1, (q0, p2), lm1, lm2 in witnesses:
        semi_str = f"{q0}*{p2}"
        print(
            f"      {T:>3} {D:>4} {n:>4} | {m1:>7} {p1:>13} | "
            f"{m2:>7} {semi_str:>18} | {lm1:>6} {lm2:>6}"
        )
    print(f"\n      All {len(witnesses)} / {len(witnesses)} contradiction witnesses verified  -->  PASS ({dt5:.3f}s)")

    # -----------------------------------------------------------------------
    # Final summary
    # -----------------------------------------------------------------------
    dt_total = time.perf_counter() - t_global
    print("\n" + "=" * 78)
    print(f"ALL 5 VERIFICATION SUITES PASSED (100% PASS, 0 MISMATCHES) in {dt_total:.3f}s")
    print("=" * 78)


if __name__ == "__main__":
    main()
