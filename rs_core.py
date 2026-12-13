import galois
import numpy as np


def encode(message_coeffs: list[int], alpha, GF):
    """
    מקודד הודעה (מקדמים בסדר עולה: [a_0, a_1, ..., a_{k-1}], deg < k)
    למילת קוד באורך n באמצעות הערכה בנקודות alpha מעל GF.
    """
    poly = galois.Poly(message_coeffs, field=GF, order="asc")
    return poly(alpha)


def hamming_distance(u, v) -> int:
    """מחזיר את מספר הקואורדינטות השונות בין שני וקטורי שדה באותו אורך."""
    return int(np.sum(u != v))


def inject_errors(codeword, num_errors: int, GF, seed: int | None = None):
    """מכניס בדיוק num_errors שגיאות כך שכל מיקום שנבחר משתנה בפועל."""
    n = len(codeword)
    if not (0 <= num_errors <= n):
        raise ValueError("num_errors must be between 0 and n")

    rng = np.random.default_rng(seed)
    corrupted = codeword.copy()
    positions = rng.choice(n, size=num_errors, replace=False)

    for pos in positions:
        delta = GF(int(rng.integers(1, GF.order)))
        corrupted[pos] += delta

    return corrupted, sorted(positions.tolist())


if __name__ == "__main__":
    # בדיקה מהירה מעל F_11 עם n=7, k=2
    q, n, k = 11, 7, 2
    GF = galois.GF(q)
    alpha = GF(list(range(n)))

    msg = [3, 2]  # f(x) = 3 + 2x (דרגה 1 < 2)
    codeword = encode(msg, alpha, GF)
    corrupted, err_pos = inject_errors(codeword, num_errors=1, GF=GF, seed=7)

    print("Original codeword :", codeword)
    print("Corrupted codeword:", corrupted)
    print("Error positions   :", err_pos)
    print("Hamming distance  :", hamming_distance(codeword, corrupted))