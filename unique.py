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
    #in AX = b, matrix is A, rhs is B
    matrix = []
    rhs = []
    #zip creates iterator of tuples (xi,yi)
    for x, y in zip(points, received):
        # N(x) - y*(e0 + e1*x + ... + e_{t-1}*x**(t-1)) = y*x**t
        # Similar to Az = b, where z contains the unknown coefficients of N and E
        # A is built from the known x and y values
        # We switched positions and now were trying to find N,E
        n_terms = [pow(x, i, q) for i in range(k + t)]
        e_terms = [(-y * pow(x, i, q)) % q for i in range(t)]
        # create A from N&E coefficients
        matrix.append(n_terms + e_terms)
        # b = yi*xi
        rhs.append((y * pow(x, t, q)) % q)
    # Solve the linear equations
    # if there are more than 1 solution, one of them will return.
    solution = solve(matrix, rhs, q)
    if solution is None:
        return None
    #first k+t are N coefficients
    N = solution[:k + t]
    #last are E coeeficents and adding 1 bc E is monic
    E = solution[k + t:] + [1]

    # fx = Nx/Ex, we keep zero coefficients
    message = divide_exact(N, E, q)

    # Our division keeps exactly k slots, so degree < k even with leading zeros.
    if message is None or len(message) != k:
        return None
    if hamming(encode(message, points, q), received) > t:
        return None
    return message
