"""Reed-Solomon unique (Berlekamp-Welch) and list (Sudan) decoders over prime field F_q
using pure Python (no external libraries).

Polynomials are represented as lists of coefficients in ascending power order:
[c_0, c_1, ..., c_d] means c_0 + c_1*x + ... + c_d*x^d (mod q).
Trailing zeros are removed when normalizing a polynomial; [] represents the zero polynomial.
"""

from rs_core import (
    check_code_params,
    check_symbols,
    encode_message,
    hamming_distance,
)


# =====================================================================
# 1. Prime Field F_q Arithmetic and Linear Algebra
# =====================================================================


def mod_norm(a, q):
    """Map any integer `a` into the canonical field range {0, 1, ..., q - 1}."""
    return a % q


def mod_inv(a, q):
    """Compute multiplicative inverse of `a` mod prime `q` (a * inv % q == 1).

    Uses the Extended Euclidean Algorithm. Since `q` is prime and `a % q != 0`,
    gcd(a, q) = 1, so there is always a unique inverse in 1..q-1.
    """
    a = mod_norm(a, q)
    if a == 0:
        raise ZeroDivisionError("0 has no multiplicative inverse in F_q")

    old_r, r = a, q
    old_s, s = 1, 0
    while r != 0:
        quotient = old_r // r
        old_r, r = r, old_r - quotient * r
        old_s, s = s, old_s - quotient * s
    return old_s % q


def mod_div(a, b, q):
    """Compute (a / b) mod q over prime field F_q."""
    return (mod_norm(a, q) * mod_inv(b, q)) % q


def _rref_mod_q(matrix, q, extra_cols=None):
    """Convert `matrix` (and optional `extra_cols` appended on the right) to
    Reduced Row Echelon Form (RREF) modulo prime `q`.

    Returns (rref_matrix, pivot_positions) where `pivot_positions` is a list of
    (row_idx, col_idx) pairs for the original `num_cols` columns.
    """
    num_rows = len(matrix)
    num_cols = len(matrix[0]) if num_rows > 0 else 0
    extra_width = len(extra_cols[0]) if extra_cols else 0

    # Build working matrix over F_q so all arithmetic stays exact modulo q.
    aug = []
    for r in range(num_rows):
        row = [mod_norm(matrix[r][c], q) for c in range(num_cols)]
        if extra_cols is not None:
            row.extend(mod_norm(val, q) for val in extra_cols[r])
        aug.append(row)

    pivots = []
    pivot_row = 0

    # Gauss-Jordan elimination over F_q:
    # We only pivot on the first `num_cols` columns (not on augmented RHS columns).
    for col in range(num_cols):
        if pivot_row >= num_rows:
            break

        pivot_idx = None
        for r in range(pivot_row, num_rows):
            if aug[r][col] != 0:
                pivot_idx = r
                break

        if pivot_idx is None:
            # Column `col` has no pivot; it corresponds to a free variable.
            continue

        if pivot_idx != pivot_row:
            aug[pivot_row], aug[pivot_idx] = aug[pivot_idx], aug[pivot_row]

        # Scale pivot row so the leading entry becomes 1 mod q.
        inv_pivot = mod_inv(aug[pivot_row][col], q)
        aug[pivot_row] = [(val * inv_pivot) % q for val in aug[pivot_row]]

        # Eliminate entries above and below the pivot in column `col`.
        total_width = num_cols + extra_width
        for r in range(num_rows):
            if r != pivot_row and aug[r][col] != 0:
                factor = aug[r][col]
                aug[r] = [
                    (aug[r][c] - factor * aug[pivot_row][c]) % q
                    for c in range(total_width)
                ]

        pivots.append((pivot_row, col))
        pivot_row += 1

    return aug, pivots


def solve_linear_system_gf(matrix, rhs, q):
    """Solve `matrix * x = rhs (mod q)` for one vector `x` in F_q^m.

    Returns a list of length m if consistent, or None if no solution exists.
    Free variables (if any) are set to 0 to obtain one particular solution.
    """
    num_rows = len(matrix)
    num_cols = len(matrix[0]) if num_rows > 0 else 0
    extra = [[mod_norm(rhs[r], q)] for r in range(num_rows)]

    rref, pivots = _rref_mod_q(matrix, q, extra_cols=extra)

    # If any row has all zeros in the coefficient part but a non-zero RHS,
    # the system is inconsistent (0 = non-zero).
    for r in range(num_rows):
        all_zero_lhs = all(rref[r][c] == 0 for c in range(num_cols))
        if all_zero_lhs and rref[r][num_cols] != 0:
            return None

    sol = [0] * num_cols
    for r, c in pivots:
        # With free variables set to 0, pivot variable x_c equals the reduced RHS entry.
        sol[c] = rref[r][num_cols]
    return sol


def nullspace_basis_gf(matrix, q):
    """Return a list of basis vectors spanning {v in F_q^m : matrix * v = 0 (mod q)}."""
    num_rows = len(matrix)
    num_cols = len(matrix[0]) if num_rows > 0 else 0
    if num_cols == 0:
        return []
    if num_rows == 0:
        return [[1 if i == j else 0 for j in range(num_cols)] for i in range(num_cols)]

    rref, pivots = _rref_mod_q(matrix, q)
    pivot_col_set = {c for _, c in pivots}
    free_cols = [c for c in range(num_cols) if c not in pivot_col_set]

    basis = []
    # Construct one basis vector per free variable: set that free variable to 1,
    # other free variables to 0, and solve each pivot row for its pivot variable.
    for free_c in free_cols:
        vec = [0] * num_cols
        vec[free_c] = 1
        for r, p_col in pivots:
            # In RREF, row `r` has 1 at `p_col` and `rref[r][free_c]` at `free_c`.
            # For the dot product with `vec` to be 0 (mod q):
            # vec[p_col] + rref[r][free_c] * 1 == 0 => vec[p_col] = -rref[r][free_c] mod q.
            vec[p_col] = (-rref[r][free_c]) % q
        basis.append(vec)

    return basis


# =====================================================================
# 2. Polynomial Helpers over F_q
# =====================================================================


def trim_poly(coeffs, q):
    """Normalize coefficients mod q and strip trailing zeros so leading coeff != 0."""
    normed = [mod_norm(c, q) for c in coeffs]
    while normed and normed[-1] == 0:
        normed.pop()
    return normed


def poly_deg(coeffs):
    """Return polynomial degree, or -1 for the zero polynomial []."""
    return len(coeffs) - 1


def poly_add(p, q_poly, q):
    """Return p(x) + q_poly(x) over F_q."""
    size = max(len(p), len(q_poly))
    res = [
        ((p[i] if i < len(p) else 0) + (q_poly[i] if i < len(q_poly) else 0)) % q
        for i in range(size)
    ]
    return trim_poly(res, q)


def poly_mul(p, q_poly, q):
    """Return p(x) * q_poly(x) over F_q."""
    p = trim_poly(p, q)
    q_poly = trim_poly(q_poly, q)
    if not p or not q_poly:
        return []

    prod = [0] * (len(p) + len(q_poly) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q_poly):
            prod[i + j] = (prod[i + j] + a * b) % q
    return trim_poly(prod, q)


def poly_divmod(dividend, divisor, q):
    """Divide `dividend` by `divisor` over F_q; return (quotient, remainder)."""
    rem = trim_poly(dividend, q)
    div = trim_poly(divisor, q)
    if not div:
        raise ZeroDivisionError("Division by zero polynomial")

    deg_div = poly_deg(div)
    if not rem or poly_deg(rem) < deg_div:
        return [], rem

    lead_inv = mod_inv(div[-1], q)
    quot = [0] * (poly_deg(rem) - deg_div + 1)

    while rem and poly_deg(rem) >= deg_div:
        shift = poly_deg(rem) - deg_div
        scale = (rem[-1] * lead_inv) % q
        quot[shift] = scale

        for j, c in enumerate(div):
            idx = j + shift
            rem[idx] = (rem[idx] - scale * c) % q
        rem = trim_poly(rem, q)

    return trim_poly(quot, q), rem


def _to_message_of_length_k(coeffs, k):
    """Pad polynomial coefficients with zeros up to length `k`, or return None if deg >= k."""
    if len(coeffs) > k:
        return None
    return list(coeffs) + [0] * (k - len(coeffs))


# =====================================================================
# 3. Berlekamp-Welch Unique Decoder
# =====================================================================


def berlekamp_welch_decode(received, points, k, q, radius=None):
    """Decode `received` using Berlekamp-Welch over prime field F_q.

    Returns a message list of length `k` if a codeword within `radius`
    (default: t = floor((n - k) / 2)) is recovered, or None otherwise.
    """
    check_code_params(points, k, q)
    check_symbols(received, q)
    n = len(points)
    if len(received) != n:
        raise ValueError("received must have the same length as points")

    if radius is None:
        t = (n - k) // 2
    else:
        if not isinstance(radius, int) or isinstance(radius, bool) or radius < 0:
            raise ValueError("radius must be a non-negative integer")
        t = radius

    # Try error locator degree `e` from `t` down to 0.
    # Idea: E(x) = e_0 + e_1*x + ... + e_{e-1}*x^{e-1} + 1*x^e vanishes at error positions,
    # and N(x) = f(x) * E(x) satisfies N(x_i) - y_i * E(x_i) = 0 at every point (x_i, y_i).
    for e in range(min(t, n - 1), -1, -1):
        num_n = k + e
        total_vars = num_n + e  # unknowns: [n_0..n_{k+e-1}, e_0..e_{e-1}]

        matrix = []
        rhs = []
        for x_i, y_i in zip(points, received):
            row = [0] * total_vars
            x_pow = 1
            for j in range(num_n):
                row[j] = x_pow
                x_pow = (x_pow * x_i) % q

            e_pow = 1
            for j in range(e):
                row[num_n + j] = (-y_i * e_pow) % q
                e_pow = (e_pow * x_i) % q

            # Move known monic term y_i * x_i^e to the right-hand side.
            rhs_val = (y_i * pow(x_i, e, q)) % q
            matrix.append(row)
            rhs.append(rhs_val)

        sol = solve_linear_system_gf(matrix, rhs, q)
        if sol is None:
            continue

        n_poly = trim_poly(sol[:num_n], q)
        e_poly = trim_poly(list(sol[num_n:]) + ([1] if e > 0 else []), q)
        if not e_poly:
            continue

        quot, rem = poly_divmod(n_poly, e_poly, q)
        # Require exact division (no remainder) and deg(f) < k.
        if rem or poly_deg(quot) >= k:
            continue

        msg = _to_message_of_length_k(quot, k)
        if msg is not None and hamming_distance(encode_message(msg, points, q), received) <= t:
            return msg

    return None


# =====================================================================
# 4. Sudan List Decoder (Multiplicity m = 1)
# =====================================================================


def sudan_monomials(k, max_weighted_deg):
    """Return (a, b) exponent pairs with a >= 0, b >= 0, and a + b*(k - 1) <= max_weighted_deg.

    Bounding weighted degree by D ensures that when f(x) has degree < k,
    the univariate composition Q(x, f(x)) has degree at most D.
    """
    if max_weighted_deg < 0:
        return []
    monomials = []
    max_b = max_weighted_deg // max(1, k - 1)
    for b in range(max_b + 1):
        for a in range(max_weighted_deg - b * (k - 1) + 1):
            monomials.append((a, b))
    return monomials


def _substitute_q_into_poly(q_coeffs, monomials, f_coeffs, q):
    """Evaluate Q(x, f(x)) as a univariate polynomial over F_q."""
    f_trimmed = trim_poly(f_coeffs, q)
    max_b = max((b for _, b in monomials), default=0)

    # Precompute powers f(x)^0, f(x)^1, ..., f(x)^max_b.
    f_powers = [[1]]
    for _ in range(1, max_b + 1):
        f_powers.append(poly_mul(f_powers[-1], f_trimmed, q))

    total = []
    for coeff, (a, b) in zip(q_coeffs, monomials):
        coeff_mod = mod_norm(coeff, q)
        if coeff_mod == 0:
            continue
        f_b = f_powers[b]
        if not f_b:
            continue
        # Multiplying by x^a shifts coefficients up by `a` indices.
        shifted = ([0] * a) + [(coeff_mod * c) % q for c in f_b]
        total = poly_add(total, shifted, q)

    return total


def _find_roots_from_q(q_coeffs, monomials, k, q):
    """Find all polynomials f(x) of degree < k over F_q such that Q(x, f(x)) == 0.

    Lifts coefficients one power at a time (c_0, then c_1, ..., up to c_{k-1}):
    at step `r`, any extra terms of degree > r vanish at x = 0 after dividing out x^r,
    so the coefficient of x^r in Q(x, f_r(x)) must already be 0 for any valid extension.
    """
    candidates = [[]]

    for step in range(k):
        next_candidates = []
        for base_poly in candidates:
            for c in range(q):
                cand_poly = poly_add(base_poly, trim_poly(([0] * step) + [c], q), q)
                composed = _substitute_q_into_poly(q_coeffs, monomials, cand_poly, q)
                coeff_at_step = composed[step] if step < len(composed) else 0
                if coeff_at_step == 0:
                    next_candidates.append(cand_poly)
        candidates = next_candidates
        if not candidates:
            break

    valid = []
    for cand in candidates:
        # Confirm that Q(x, cand(x)) vanishes identically (empty list == zero polynomial).
        if not _substitute_q_into_poly(q_coeffs, monomials, cand, q):
            msg = _to_message_of_length_k(cand, k)
            if msg is not None and msg not in valid:
                valid.append(msg)
    return valid


def sudan_list_decode(received, points, k, q, radius, max_d=None):
    """Sudan list decoder (multiplicity m = 1) over F_q.

    Returns all messages of length `k` whose codewords are within Hamming distance
    `<= radius` from `received`.
    """
    check_code_params(points, k, q)
    check_symbols(received, q)
    n = len(points)
    if len(received) != n:
        raise ValueError("received must have the same length as points")
    if not isinstance(radius, int) or isinstance(radius, bool) or radius < 0:
        raise ValueError("radius must be a non-negative integer")

    if max_d is None:
        d_val = 1
        while len(sudan_monomials(k, d_val)) <= n and d_val < n + k:
            d_val += 1
    else:
        if not isinstance(max_d, int) or isinstance(max_d, bool) or max_d < 0:
            raise ValueError("max_d must be a non-negative integer")
        d_val = max_d

    monomials = sudan_monomials(k, d_val)
    if not monomials:
        return []

    # Homogeneous interpolation constraints: Q(x_i, y_i) = 0 for every received pair (x_i, y_i).
    interp_matrix = []
    for x_i, y_i in zip(points, received):
        row = [
            (pow(x_i, a, q) * pow(y_i, b, q)) % q
            for (a, b) in monomials
        ]
        interp_matrix.append(row)

    basis = nullspace_basis_gf(interp_matrix, q)
    if not basis:
        return []

    found = []
    for q_vec in basis:
        for msg in _find_roots_from_q(q_vec, monomials, k, q):
            if hamming_distance(encode_message(msg, points, q), received) <= radius:
                if msg not in found:
                    found.append(msg)
    return found