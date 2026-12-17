"""Brute-force reference decoder and validation helpers over a prime field F_q.

This module uses pure Python and standard-library `itertools.product` so that
every step is transparent and easy to follow without external dependencies.
It serves as a small-scale ground-truth oracle to verify decoders against all
possible message polynomials of degree < k.
"""

from itertools import product

from rs_core import (
    check_code_params,
    check_symbols,
    encode_message,
    hamming_distance,
)


def iter_all_messages(k, q):
    """Yield every possible message list of length k with entries in [0, q - 1].

    Each message [a_0, a_1, ..., a_{k-1}] represents a polynomial
    f(x) = a_0 + a_1*x + ... + a_{k-1}*x^{k-1} (mod q) of degree at most k - 1.
    Total number of messages is q**k, so this brute-force enumeration is only
    practical for small (q, k).
    """
    check_symbols([q - 1], q)
    if not isinstance(k, int) or isinstance(k, bool) or k < 1:
        raise ValueError("k must be a positive integer")

    # itertools.product(range(q), repeat=k) generates all k-tuples over 0..q-1
    # in lexicographical order, e.g., for q=2, k=2: (0,0), (0,1), (1,0), (1,1).
    for tup in product(range(q), repeat=k):
        yield list(tup)


def brute_force_decode(received, points, k, q, max_errors):
    """Return all message polynomials within Hamming distance <= max_errors.

    Parameters:
    - received: received word of length n over F_q.
    - points: n distinct evaluation points in F_q.
    - k: message length (polynomial degree < k).
    - q: prime field size.
    - max_errors: non-negative integer radius for candidate matching.

    Returns a list of matching message lists (in enumeration order).
    """
    check_code_params(points, k, q)
    check_symbols(received, q)
    if len(received) != len(points):
        raise ValueError("received must have the same length as points")
    if not isinstance(max_errors, int) or isinstance(max_errors, bool) or max_errors < 0:
        raise ValueError("max_errors must be a non-negative integer")

    matches = []
    for msg in iter_all_messages(k, q):
        # Re-encode the candidate message to obtain its codeword over `points`,
        # then check whether it differs from `received` in at most `max_errors` positions.
        codeword = encode_message(msg, points, q)
        if hamming_distance(codeword, received) <= max_errors:
            matches.append(msg)
    return matches


def compare_unique_decoder(unique_decode_fn, received, points, k, q, t):
    """Compare a unique decoder (expected to return a message list or None)
    against brute-force search within radius `t`.

    Returns a dict describing whether the decoder matches brute-force ground truth.
    """
    bf_matches = brute_force_decode(received, points, k, q, t)
    decoded = unique_decode_fn(received, points, k, q, t)

    # When there is at most one match within radius t (which is guaranteed for
    # Reed-Solomon whenever 2*t < n - k + 1), the expected unique output is that
    # single message, or None if no message lies within distance t.
    if len(bf_matches) == 0:
        expected = None
    elif len(bf_matches) == 1:
        expected = bf_matches[0]
    else:
        # If multiple codewords fall inside radius t (only possible when t is
        # larger than the unique decoding radius), any of those valid matches
        # is still within radius t, though unique decoding is ambiguous.
        expected = bf_matches

    is_match = (decoded == expected) if isinstance(expected, list) or expected is None else (decoded == expected)
    return {
        "ok": is_match,
        "decoded": decoded,
        "expected": expected,
        "bf_matches": bf_matches,
    }


def compare_list_decoder(list_decode_fn, received, points, k, q, radius):
    """Compare a list decoder (expected to return a list of message lists)
    against all brute-force matches within `radius`.

    Order of returned candidates does not change the mathematical set of decoded
    polynomials, so we compare canonical tuples sorted deterministically.
    """
    bf_matches = brute_force_decode(received, points, k, q, radius)
    list_matches = list_decode_fn(received, points, k, q, radius)

    # Convert inner lists to tuples so they are hashable and can be sorted/compared
    # as sets/multisets without depending on list ordering.
    bf_set = sorted(tuple(m) for m in bf_matches)
    got_set = sorted(tuple(m) for m in list_matches)

    return {
        "ok": bf_set == got_set,
        "got": [list(t) for t in got_set],
        "expected": [list(t) for t in bf_set],
    }