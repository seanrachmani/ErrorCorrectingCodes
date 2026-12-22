"""Berlekamp–Welch. Coefficients always start with the constant term."""

from algebra import solve, divide_exact
from encoder import check_input, encode, hamming


def berlekamp_welch(received, points, k, q, t):
    """Return k coefficients or None (FAIL). Raise ValueError outside the bound."""
    #to make sure we can uniquely decode the Polynomial
    check_input(received, points, k, q, t)
    if 2 * t > len(points) - k:
        raise ValueError("Unsupported unique radius: need 2*t <= n-k")

    # Unknowns: k+t coefficients of N, then t coefficients of E.
    # The last coefficient of E is already known: E is monic.
    matrix = []
    rhs = []
    for x, y in zip(points, received):
        # N(x) - y*(e0 + e1*x + ... + e_{t-1}*x**(t-1)) = y*x**t
        n_terms = [pow(x, i, q) for i in range(k + t)]
        e_terms = [(-y * pow(x, i, q)) % q for i in range(t)]
        matrix.append(n_terms + e_terms)
        rhs.append((y * pow(x, t, q)) % q)

    solution = solve(matrix, rhs, q)
    if solution is None:
        return None

    N = solution[:k + t]
    E = solution[k + t:] + [1]
    message = divide_exact(N, E, q)
    # Our division keeps exactly k slots, so degree < k even with leading zeros.
    if message is None or len(message) != k:
        return None
    if hamming(encode(message, points, q), received) > t:
        return None
    return message
