#!/usr/bin/env python3
"""
Zero-dependency exact verifier for the new Hadamard maximal determinant
lower bound at order n = 49: |det(M)| = 105 * 12^23 * 2^48.

Usage:
    python verify_d49.py
"""
import os
import time

CERT_PATH = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "certificates",
    "hadamard-maxdet",
    "hadamard-maxdet-49-lower-105x12pow23x2pow48.yml",
)


def load_matrix_from_yaml(path):
    declared_value = None
    in_data = False
    rows = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if s.startswith("value:"):
                declared_value = int(s.split(":", 1)[1].strip())
            elif s.startswith("data:"):
                in_data = True
            elif in_data:
                if not s or ":" in s:
                    if rows:
                        break
                    continue
                row = []
                for ch in s:
                    if ch == "+":
                        row.append(1)
                    elif ch == "-":
                        row.append(-1)
                    else:
                        raise ValueError(f"Invalid matrix character: {ch!r}")
                rows.append(row)
    return declared_value, rows


def bareiss_det_abs(matrix):
    """Exact fraction-free Bareiss integer determinant (no floating point)."""
    n = len(matrix)
    A = [row[:] for row in matrix]
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            for r in range(k + 1, n):
                if A[r][k] != 0:
                    A[k], A[r] = A[r], A[k]
                    break
            else:
                return 0
        piv = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = piv * A[i][j] - A[i][k] * A[k][j]
                assert num % prev == 0, "Exact division failed in Bareiss"
                A[i][j] = num // prev
        prev = piv
    return abs(A[n - 1][n - 1])


def main():
    t0 = time.perf_counter()
    declared, M = load_matrix_from_yaml(CERT_PATH)
    n = len(M)
    assert n == 49 and all(len(r) == 49 for r in M), "Expected 49x49 matrix"
    assert all(x in (-1, 1) for r in M for x in r), "Entries must be in {-1, +1}"

    det_exact = bareiss_det_abs(M)
    elapsed_ms = (time.perf_counter() - t0) * 1000.0

    prev_record = 102 * (12 ** 23) * (2 ** 48)
    expected_new = 105 * (12 ** 23) * (2 ** 48)
    upper_bound = 114 * (12 ** 23) * (2 ** 48)

    assert det_exact == declared, "Determinant mismatch against YAML value"
    assert det_exact == expected_new, "Determinant does not equal 105 * 12^23 * 2^48"
    assert det_exact > prev_record, "Not strictly greater than previous record"

    print(f"Matrix shape       : {n} x {n} (all entries strictly +1/-1)")
    print(f"Exact |det(M)|     : {det_exact}")
    print(f"Factored form      : 105 * 12^23 * 2^48")
    print(f"Previous record    : {prev_record} (102 * 12^23 * 2^48)")
    print(f"Exact gain         : +{det_exact - prev_record} (+{(det_exact / prev_record - 1) * 100:.6f}%, ratio 35/34)")
    print(f"Share of UB (114)  : {det_exact / upper_bound * 100:.4f}% (previous: {prev_record / upper_bound * 100:.4f}%)")
    print(f"Verification time  : {elapsed_ms:.1f} ms (exact integer Bareiss, stdlib only)")
    print("STATUS             : PASS")


if __name__ == "__main__":
    main()
