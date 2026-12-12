"""Reed–Solomon over a prime field. [a, b, c] means a + b*x + c*x**2."""

import random
from math import isqrt


def evaluate(coefficients, x, q):
    """Evaluate one polynomial at one point, modulo q."""
    value = 0
    for power, coefficient in enumerate(coefficients):
        value += coefficient * (x ** power)
    return value % q


def encode(message, points, q):
    """One symbol for each point, in the given order."""
    check_code(points, len(message), q)
    check_symbols(message, q)
    word = []
    for x in points:
        word.append(evaluate(message, x, q))
    return word


def hamming(u, v):
    """Number of positions that differ."""
    if len(u) != len(v):
        raise ValueError("Words must have the same length")
    distance = 0
    for i in range(len(u)):
        if u[i] != v[i]:
            distance += 1
    return distance


def corrupt(word, errors, q, seed):
    """Change exactly 'errors' distinct positions, leaving word intact."""
    check_symbols(word, q)
    if not isinstance(errors, int) or not 0 <= errors <= len(word):
        raise ValueError("Invalid number of errors")
    rng = random.Random(seed)
    received = list(word)
    positions = rng.sample(range(len(word)), errors)
    for i in positions:
        change = rng.randrange(1, q)  # Nonzero, so the symbol must change.
        received[i] = (received[i] + change) % q
    return received


def check_symbols(values, q):
    for value in values:
        if not isinstance(value, int) or not 0 <= value < q:
            raise ValueError("Use integers from 0 through q-1")


def check_code(points, k, q):
    if not isinstance(q, int) or q < 2:
        raise ValueError("q must be prime")
    for divisor in range(2, isqrt(q) + 1):
        if q % divisor == 0:
            raise ValueError("q must be prime")
    if not isinstance(k, int) or not 2 <= k < len(points) <= q:
        raise ValueError("Require 2 <= k < n <= q")
    check_symbols(points, q)
    if len(set(points)) != len(points):
        raise ValueError("Use distinct evaluation points")


def check_input(received, points, k, q, t):
    check_code(points, k, q)
    check_symbols(received, q)
    if len(received) != len(points):
        raise ValueError("Each point needs one received symbol")
    if not isinstance(t, int) or t < 0:
        raise ValueError("The radius must be a nonnegative integer")
