"""Run with python -m unittest -v. Only the tiny reference enumerates messages."""

import random
import unittest
from itertools import product

from encoder import encode, corrupt, hamming
from unique import berlekamp_welch
from sudan import sudan, parameters, polynomial_roots


def exhaustive(received, points, k, q, t):
    """Independent tiny-code oracle: try all q**k coefficient vectors."""
    result = []
    for coefficients in product(range(q), repeat=k):
        # Horner's rule, independent of encoder.evaluate.
        distance = 0
        for x, y in zip(points, received):
            value = 0
            for c in reversed(coefficients):
                value = (value * x + c) % q
            if value != y:
                distance += 1
        if distance <= t:
            result.append(list(coefficients))
    return result


class DecoderTests(unittest.TestCase):
    def test_encoding_and_controlled_errors(self):
        points = [0, 1, 2, 3, 4]
        word = encode([2, 3], points, 7)
        self.assertEqual(word, [2, 5, 1, 4, 0])
        for errors in range(6):
            received = corrupt(word, errors, 7, seed=123)
            self.assertEqual(hamming(word, received), errors)
            self.assertEqual(word, [2, 5, 1, 4, 0])

    def test_every_word_over_F5(self):
        points = [0, 1, 2, 3]
        for y in product(range(5), repeat=4):
            expected = exhaustive(y, points, 2, 5, 1)
            self.assertEqual(sudan(y, points, 2, 5, 1), expected)
            unique = berlekamp_welch(y, points, 2, 5, 1)
            self.assertEqual(unique, expected[0] if expected else None)

    def test_course_example(self):
        y = [0, 1, 2, 3, 0, 0, 0]
        points = list(range(7))
        for t in (0, 1, 2, 3):
            self.assertEqual(sudan(y, points, 2, 11, t), exhaustive(y, points, 2, 11, t))
        self.assertEqual(sudan(y, points, 2, 11, 3), [[0, 0], [0, 1]])
        self.assertEqual(sudan(y, points, 2, 11, 2), [])
        self.assertIsNone(berlekamp_welch(y, points, 2, 11, 2))

    def test_random_words_and_nonconsecutive_points(self):
        rng = random.Random(2026)
        points = [8, 0, 5, 1, 10, 7, 9, 2]
        for i in range(40):
            y = [rng.randrange(11) for _ in points]
            if i % 2 == 0:
                message = [rng.randrange(11) for _ in range(3)]
                y = corrupt(encode(message, points, 11), i % 5, 11, seed=i)
            self.assertEqual(sudan(y, points, 3, 11, 3), exhaustive(y, points, 3, 11, 3))
            expected = exhaustive(y, points, 3, 11, 2)
            answer = berlekamp_welch(y, points, 3, 11, 2)
            self.assertEqual(answer, expected[0] if expected else None)

    def test_zero_and_fewer_errors_than_budget(self):
        points = list(range(31))
        for f in ([0, 0, 0, 0], [3, 0, 0, 0], [1, 2, 3, 4]):
            word = encode(f, points, 37)
            for errors in (0, 1, 12, 13, 14, 18):
                y = corrupt(word, errors, 37, seed=777)
                if errors <= 13:
                    self.assertEqual(berlekamp_welch(y, points, 4, 37, 13), f)
                self.assertIn(f, sudan(y, points, 4, 37, 18))
            self.assertEqual(berlekamp_welch(word, points, 4, 37, 0), f)
            self.assertEqual(sudan(word, points, 4, 37, 0), [f])

    def test_shared_benchmark_ambiguity(self):
        self.assertEqual(parameters(31, 4), (12, 3, 18))
        points = list(range(31))
        g = [0, 2, 34, 1]  # X*(X-1)*(X-2) modulo 37
        word = encode(g, points, 37)
        y = word[:17] + [0] * 14
        self.assertEqual(hamming(y, word), 14)
        self.assertEqual(hamming(y, [0] * 31), 14)
        self.assertEqual(sudan(y, points, 4, 37, 18), [[0, 0, 0, 0], g])
        self.assertIsNone(berlekamp_welch(y, points, 4, 37, 13))

    def test_repeated_root_with_zero_constant(self):
        # X^2 * (Y-X)^2 over F_5 should give X exactly once.
        Q = {(2, 2): 1, (3, 1): 3, (4, 0): 1}
        self.assertEqual(polynomial_roots(Q, 3, 5), [[0, 1, 0]])

    def test_unsupported_or_invalid_inputs(self):
        points = list(range(31))
        with self.assertRaises(ValueError):
            sudan([0]*31, points, 4, 37, 19)
        with self.assertRaises(ValueError):
            berlekamp_welch([0]*31, points, 4, 37, 14)
        with self.assertRaises(ValueError):
            encode([1, 2], [0, 1, 1], 5)
        with self.assertRaises(ValueError):
            encode([1, 2], [0, 1, 2], 6)
        with self.assertRaises(ValueError):
            corrupt([1, 2], 3, 5, seed=0)


if __name__ == "__main__":
    unittest.main()
