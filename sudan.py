"""Sudan list decoding, multiplicity 1. No third-party packages.

Q is a dictionary: (a, b) -> coefficient of X**a * Y**b.
For example {(0, 1): 1, (1, 0): 4} means Y - X over F_5.
"""

from math import comb

from algebra import solve
from encoder import check_input, encode, hamming


def parameters(n, k):
    """Choose the smallest weighted degree D that gives > n monomials.
    At that D, stop at the first sufficient Y-degree L.
    Return D, L, maximum certified radius.
    """
    for D in range(n + 1):
        count = 0
        for b in range(D // (k - 1) + 1):
            count += D - (k - 1) * b + 1
            if count > n:
                return D, b, n - D - 1


def interpolate(received, points, k, q, D, L):
    """Find nonzero Q with Q(x, y) = 0 at every received pair."""
    terms = []
    for b in range(L + 1):
        for a in range(D - (k - 1) * b + 1):
            terms.append((a, b))

    matrix = []
    for x, y in zip(points, received):
        row = []
        for a, b in terms:
            row.append((pow(x, a, q) * pow(y, b, q)) % q)
        matrix.append(row)

    coefficients = solve(matrix, [0] * len(points), q, nonzero=True)
    if coefficients is None:
        raise ArithmeticError("Expected a nonzero solution: more columns than rows")
    Q = {}
    for term, coefficient in zip(terms, coefficients):
        if coefficient != 0:
            Q[term] = coefficient
    return Q


def substitute(Q, c, q):
    """Return Q(X, c + X*Y) using the binomial formula."""
    result = {}
    for (a, b), coefficient in Q.items():
        # X**a * (c + X*Y)**b contributes b+1 terms.
        for j in range(b + 1):
            term = (a + j, j)
            value = coefficient * comb(b, j) * pow(c, b - j, q)
            result[term] = (result.get(term, 0) + value) % q
    return {term: value for term, value in result.items() if value != 0}


def polynomial_roots(Q, k, q):
    """Extract all f of degree < k with Q(X, f(X)) identically zero.

    Build f one coefficient at a time. A prefix can survive only if
    the next coefficient is a root of the lowest X coefficient of Q.
    """
    if k == 0:
        # No more coefficients: substitute Y=0. Check the entire polynomial in X.
        if any(b == 0 for a, b in Q):
            return []
        return [[]]

    lowest = min(a for a, b in Q)
    roots = []
    for c in range(q):
        value = 0
        for (a, b), coefficient in Q.items():
            if a == lowest:
                value += coefficient * pow(c, b, q)
        if value % q != 0:
            continue
        # Every remaining polynomial with constant c is c + X*g(X).
        next_Q = substitute(Q, c, q)
        for tail in polynomial_roots(next_Q, k - 1, q):
            roots.append([c] + tail)
    return roots


def sudan(received, points, k, q, t):
    """Return the complete list within t. Unsupported radii raise ValueError."""
    check_input(received, points, k, q, t)
    D, L, maximum = parameters(len(points), k)
    if t > maximum:
        raise ValueError(f"Unsupported Sudan radius: maximum is {maximum}")

    Q = interpolate(received, points, k, q, D, L)
    candidates = polynomial_roots(Q, k, q)
    result = []
    for message in candidates:
        word = encode(message, points, q)
        if hamming(word, received) <= t and message not in result:
            result.append(message)
    return sorted(result)
