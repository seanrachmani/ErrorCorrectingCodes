"""Reed-Solomon core over a prime field F_q using pure Python.

Polynomial coefficients [a_0, a_1, ..., a_{k-1}] represent:
f(x) = a_0 + a_1*x + ... + a_{k-1}*x^{k-1} (mod q),
where index i is the degree of x (lowest degree comes first).
"""

from math import isqrt
import random


def is_prime(q):
    """Return True if q is a prime integer."""
    # In Python, bool is a subclass of int (True == 1, False == 0), so we explicitly
    # reject bools and numbers < 2 before testing divisibility.
    if not isinstance(q, int) or isinstance(q, bool) or q < 2:
        return False

    # Any composite number q has at least one factor <= floor(sqrt(q)).
    # Checking up to isqrt(q) avoids redundant work while staying exact.
    for d in range(2, isqrt(q) + 1):
        if q % d == 0:
            return False
    return True


def check_symbols(values, q):
    """Ensure all elements are integers in [0, q - 1]."""
    # Each element must be a plain int (not a bool) inside the canonical
    # representatives {0, 1, ..., q - 1} of the prime field F_q.
    for v in values:
        if not isinstance(v, int) or isinstance(v, bool) or not (0 <= v < q):
            raise ValueError(f"Expected integer in range [0, {q - 1}], got {v}")


def check_code_params(points, k, q):
    """Validate prime field q, message length k, and distinct evaluation points."""
    if not is_prime(q):
        raise ValueError("q must be a prime number")

    # n is the codeword length (number of evaluation points).
    # Requiring 1 <= k < n <= q ensures a non-empty message polynomial,
    # strictly more evaluation points than message symbols (redundancy exists),
    # and enough distinct field elements to choose n evaluation points from.
    n = len(points)
    if not isinstance(k, int) or isinstance(k, bool) or not (1 <= k < n <= q):
        raise ValueError("Require 1 <= k < n <= q")

    check_symbols(points, q)

    # Converting points to a set drops duplicates; if the lengths differ,
    # at least one evaluation point was repeated, which would give duplicate coordinates.
    if len(set(points)) != n:
        raise ValueError("Evaluation points must be distinct")


def eval_poly(coeffs, x, q):
    """Evaluate polynomial at point x modulo q using Horner's method."""
    check_symbols(coeffs, q)
    check_symbols([x], q)

    # Horner's method rewrites a_0 + a_1*x + a_2*x^2 + a_3*x^3 as:
    # (((a_3 * x + a_2) * x + a_1) * x + a_0) mod q.
    # Iterating from the highest degree to lowest and taking % q at every step
    # avoids computing large powers x**power and keeps intermediate values small.
    acc = 0
    for c in reversed(coeffs):
        acc = (acc * x + c) % q
    return acc


def encode_message(message, points, q):
    """Encode message of length k into a codeword of length n over GF(q)."""
    # Message length k determines the maximum polynomial degree (at most k - 1).
    k = len(message)
    check_code_params(points, k, q)
    check_symbols(message, q)

    # The Reed-Solomon codeword is simply the sequence of polynomial evaluations
    # (f(x_0), f(x_1), ..., f(x_{n-1})) in the order of `points`.
    return [eval_poly(message, x, q) for x in points]


def hamming_distance(u, v):
    """Count positions where two equal-length sequences differ."""
    # Hamming distance is only defined between two words of the exact same length.
    if len(u) != len(v):
        raise ValueError("Sequences must have the same length")

    # zip pairs up (u[0], v[0]), (u[1], v[1]), ...; we count 1 for every mismatch.
    return sum(1 for a, b in zip(u, v) if a != b)


def inject_errors(codeword, num_errors, q, seed=None):
    """Return a copy of codeword with exact num_errors distinct positions modified."""
    check_symbols(codeword, q)
    n = len(codeword)

    # num_errors must be an integer between 0 and n inclusive (0 means no errors).
    if not isinstance(num_errors, int) or isinstance(num_errors, bool) or not (0 <= num_errors <= n):
        raise ValueError("num_errors must be an integer between 0 and len(codeword)")

    # Using a local random.Random(seed) instance makes error injection reproducible
    # for a given seed without altering Python's global random state.
    rng = random.Random(seed)

    # Copy codeword so the original transmitted codeword is never mutated in place.
    corrupted = list(codeword)

    # rng.sample picks `num_errors` distinct indices from 0..n-1 (no repeated positions).
    positions = rng.sample(range(n), num_errors)
    for pos in positions:
        # delta is chosen in [1, q - 1] (never 0 mod q). Because adding a nonzero
        # offset modulo q is a bijection on Z_q with no fixed points,
        # (corrupted[pos] + delta) % q is guaranteed to differ from the original symbol.
        # Therefore, the actual Hamming distance equals `num_errors`.
        delta = rng.randrange(1, q)
        corrupted[pos] = (corrupted[pos] + delta) % q
    return corrupted