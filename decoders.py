import itertools
import galois
import numpy as np
from rs_core import encode, hamming_distance, inject_errors


def _solve_linear_gf(A, b, GF):
    """
    פותר מערכת לינארית A @ x = b מעל השדה הסופי GF באמצעות גאוס-ג'ורדן.
    מחזיר וקטור פתרון x אם קיים פתרון, אחרת None.
    """
    m_rows, n_cols = A.shape
    aug = GF.Zeros((m_rows, n_cols + 1))
    aug[:, :n_cols] = A
    aug[:, n_cols] = b

    rref = aug.row_reduce()

    # בדיקה שאין שורת סתירה [0, 0, ..., 0 | c] כאשר c != 0
    for r in range(m_rows):
        if np.all(rref[r, :n_cols] == GF(0)) and rref[r, n_cols] != GF(0):
            return None

    x = GF.Zeros(n_cols)
    used_rows = set()

    for c in range(n_cols):
        piv_rows = [
            r for r in range(m_rows)
            if r not in used_rows
            and rref[r, c] == GF(1)
            and int(np.sum(rref[:, c] != GF(0))) == 1
        ]
        if len(piv_rows) == 1:
            pr = piv_rows[0]
            used_rows.add(pr)
            x[c] = rref[pr, n_cols]

    # וידוא שכל המשוואות מתקיימות עבור x
    if not np.all(A @ x == b):
        return None

    return x


def _nullspace_basis_gf(A, GF):
    """
    מחזיר בסיס למרחב האפס {x : A @ x = 0} מעל השדה הסופי GF.
    """
    m_rows, n_cols = A.shape
    if n_cols == 0:
        return []

    aug = GF.Zeros((m_rows, n_cols))
    aug[:, :] = A
    rref = aug.row_reduce()

    pivot_cols = []
    for r in range(m_rows):
        nonzero = np.flatnonzero(rref[r, :] != GF(0))
        if len(nonzero) > 0:
            pivot_cols.append(int(nonzero[0]))

    pivot_set = set(pivot_cols)
    free_cols = [c for c in range(n_cols) if c not in pivot_set]

    basis = []
    for fc in free_cols:
        vec = GF.Zeros(n_cols)
        vec[fc] = GF(1)
        for r, pc in enumerate(pivot_cols):
            if r < m_rows:
                vec[pc] = -rref[r, fc]
        basis.append(vec)

    return basis


def berlekamp_welch_decode(received, alpha, k: int, GF, t: int):
    """
    מפענח יחיד (Berlekamp-Welch) עבור תקציב שגיאות t.
    מחזיר (True, f_poly) אם נמצא פולינום מדרגה < k במרחק <= t מ-received,
    או (False, None) אם אין פתרון תקף.
    """
    n = len(alpha)
    if t < 0 or 2 * t >= n - k + 1:
        raise ValueError("t חורג מטווח הפענוח היחיד המובטח (נדרש 2t < n - k + 1)")

    num_n = k + t
    num_e = t

    rows = []
    rhs = []

    for i in range(n):
        a_i = alpha[i]
        y_i = received[i]

        n_terms = [a_i ** j for j in range(num_n)]
        e_terms = [-(y_i * (a_i ** m)) for m in range(num_e)]
        rows.append(n_terms + e_terms)
        rhs.append(y_i * (a_i ** t))

    A = GF(rows)
    b = GF(rhs)

    sol = _solve_linear_gf(A, b, GF)
    if sol is None:
        return False, None

    n_coeffs = sol[:num_n]
    e_coeffs = np.concatenate([sol[num_n:], np.array([GF(1)])])

    N_poly = galois.Poly(n_coeffs, field=GF, order="asc")
    E_poly = galois.Poly(e_coeffs, field=GF, order="asc")

    if E_poly == galois.Poly([0], field=GF):
        return False, None

    q_poly, rem_poly = divmod(N_poly, E_poly)
    if rem_poly != galois.Poly([0], field=GF):
        return False, None
    if q_poly.degree >= k:
        return False, None

    if hamming_distance(q_poly(alpha), received) <= t:
        return True, q_poly

    return False, None


def sudan_list_decode(received, alpha, k: int, GF, max_y_deg: int, D: int, max_distance: int):
    """
    מפענח רשימה (Sudan) מהיר:
    בונה Q(x, y) = sum_{a + b*(k-1) <= D, b <= max_y_deg} c_{a,b} x^a y^b
    כך ש-Q(alpha_i, received_i) = 0 לכל i=0..n-1, ואז מחזיר פולינומים f מדרגה < k
    שמאפסים את Q(x, f(x)) ונמצאים במרחק <= max_distance מ-received.
    """
    n = len(alpha)
    monomials = []
    for b in range(max_y_deg + 1):
        for a in range(D + 1):
            if a + b * (k - 1) <= D:
                monomials.append((a, b))

    if not monomials:
        return []

    rows = []
    for i in range(n):
        a_i = alpha[i]
        y_i = received[i]
        row = [(a_i ** a) * (y_i ** b) for (a, b) in monomials]
        rows.append(row)

    A = GF(rows)
    basis = _nullspace_basis_gf(A, GF)
    if not basis:
        return []

    # צמצום כמות הווקטורים לבדיקה כדי לשמור על מהירות
    candidates_vecs = list(basis[:8])
    for idx in range(min(len(basis), 6)):
        candidates_vecs.append(basis[idx] * GF(2))
        for jdx in range(idx + 1, min(len(basis), 6)):
            candidates_vecs.append(basis[idx] + basis[jdx])
            candidates_vecs.append(basis[idx] + basis[jdx] * GF(2))

    candidates_vecs = candidates_vecs[:40]

    found_polys = []
    seen_repr = set()
    tested_f_repr = set()

    for vec in candidates_vecs:
        if np.all(vec == GF(0)):
            continue

        q_by_b = {b: galois.Poly([0], field=GF) for b in range(max_y_deg + 1)}
        for coeff_val, (a, b) in zip(vec, monomials):
            if coeff_val != GF(0):
                term_coeffs = [GF(0)] * (a + 1)
                term_coeffs[a] = coeff_val
                q_by_b[b] = q_by_b[b] + galois.Poly(term_coeffs, field=GF, order="asc")

        if all(poly == galois.Poly([0], field=GF) for poly in q_by_b.values()):
            continue

        matching_points = []
        for i in range(n):
            x_val = alpha[i]
            coeffs_y = [q_by_b[b](x_val) for b in range(max_y_deg + 1)]
            while len(coeffs_y) > 1 and coeffs_y[-1] == GF(0):
                coeffs_y.pop()

            if len(coeffs_y) == 1 and coeffs_y[0] == GF(0):
                matching_points.append((x_val, received[i]))
                continue

            if len(coeffs_y) > 1:
                poly_y = galois.Poly(coeffs_y, field=GF, order="asc")
                for r in poly_y.roots():
                    if r == received[i]:
                        matching_points.append((x_val, r))

        unique_by_x = {}
        for x_val, y_val in matching_points:
            unique_by_x[int(x_val)] = (x_val, y_val)
        pts = list(unique_by_x.values())

        if len(pts) < k:
            continue

        for comb in itertools.combinations(pts[: min(len(pts), 8)], k):
            xs = GF([pt[0] for pt in comb])
            ys = GF([pt[1] for pt in comb])
            try:
                f_cand = galois.lagrange_poly(xs, ys)
            except Exception:
                continue

            if f_cand.degree >= k:
                continue

            f_rep = tuple(int(c) for c in f_cand.coefficients(order="asc"))
            if f_rep in tested_f_repr:
                continue
            tested_f_repr.add(f_rep)

            eval_poly = galois.Poly([0], field=GF)
            for b, qx in q_by_b.items():
                if qx != galois.Poly([0], field=GF):
                    eval_poly = eval_poly + qx * (f_cand ** b)

            if eval_poly == galois.Poly([0], field=GF):
                if hamming_distance(f_cand(alpha), received) <= max_distance:
                    if f_rep not in seen_repr:
                        seen_repr.add(f_rep)
                        found_polys.append(f_cand)

    return found_polys


if __name__ == "__main__":
    q, n, k = 11, 7, 2
    t = (n - k) // 2  # עבור n=7, k=2 -> t=2
    GF = galois.GF(q)
    alpha = GF(list(range(n)))

    msg = [3, 2]  # f(x) = 3 + 2x
    codeword = encode(msg, alpha, GF)

    # 1. בדיקה עם t שגיאות (אמור להצליח ולשחזר [3, 2])
    corrupted_ok, pos_ok = inject_errors(codeword, num_errors=t, GF=GF, seed=7)
    ok, recovered = berlekamp_welch_decode(corrupted_ok, alpha, k=k, GF=GF, t=t)
    print(f"With {t} errors -> success={ok}, coeffs={recovered.coefficients(order='asc') if ok else None}, pos={pos_ok}")

    # 2. בדיקה עם t+1 שגיאות (חורג מטווח הפענוח היחיד -> אמור להחזיר False, None)
    corrupted_bad, pos_bad = inject_errors(codeword, num_errors=t + 1, GF=GF, seed=7)
    ok_bad, recovered_bad = berlekamp_welch_decode(corrupted_bad, alpha, k=k, GF=GF, t=t)
    print(f"With {t+1} errors -> success={ok_bad}, result={recovered_bad}, pos={pos_bad}")

    # 3. בדיקת מפענח Sudan על אותו מקרה של 3 שגיאות
    candidates = sudan_list_decode(
        corrupted_bad,
        alpha=alpha,
        k=k,
        GF=GF,
        max_y_deg=2,
        D=4,
        max_distance=3,
    )
    print("Sudan candidates for 3 errors:", [p.coefficients(order="asc") for p in candidates])