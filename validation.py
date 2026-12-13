import itertools
import time
import galois
from rs_core import encode, hamming_distance, inject_errors
from decoders import berlekamp_welch_decode, sudan_list_decode


def brute_force_decode(received, alpha, k: int, GF, max_distance: int):
    """
    מפענח ייחוס (Brute-Force): סורק את כל הפולינומים האפשריים מדרגה < k
    מעל GF ומחזיר את כל אלה שמרחק המינג שלהם מ-received הוא <= max_distance.
    """
    q = int(GF.order)
    matches = []

    for coeffs in itertools.product(range(q), repeat=k):
        poly = galois.Poly(list(coeffs), field=GF, order="asc")
        if hamming_distance(poly(alpha), received) <= max_distance:
            matches.append(poly)

    return matches


def validate_on_small_code(
    q: int = 7,
    n: int = 5,
    k: int = 2,
    trials_per_msg: int = 1,
    max_msgs: int = 10,
):
    """
    מריץ בדיקת אימות מהירה על קוד קטן מול Brute-Force.
    """
    start_t = time.time()
    GF = galois.GF(q)
    alpha = GF(list(range(n)))
    t = (n - k) // 2

    bw_ok_count = 0
    bw_total_count = 0

    sudan_found_orig_count = 0
    sudan_total_count = 0

    all_msgs = list(itertools.product(range(q), repeat=k))[:max_msgs]

    for seed_idx, msg in enumerate(all_msgs):
        msg_list = list(msg)
        orig_poly = galois.Poly(msg_list, field=GF, order="asc")
        codeword = encode(msg_list, alpha, GF)

        # 1. בדיקת Berlekamp-Welch עבור עד t שגיאות
        for err_cnt in range(t + 1):
            for rep in range(trials_per_msg):
                bw_total_count += 1
                corrupted, _ = inject_errors(
                    codeword, num_errors=err_cnt, GF=GF, seed=1000 + seed_idx * 10 + rep
                )
                ok, rec = berlekamp_welch_decode(corrupted, alpha, k=k, GF=GF, t=t)
                if ok and rec == orig_poly:
                    bw_ok_count += 1

        # 2. בדיקת Sudan עבור t + 1 שגיאות מול Brute-Force
        for rep in range(trials_per_msg):
            sudan_total_count += 1
            corrupted, _ = inject_errors(
                codeword, num_errors=t + 1, GF=GF, seed=5000 + seed_idx * 10 + rep
            )
            bf_matches = brute_force_decode(corrupted, alpha, k=k, GF=GF, max_distance=t + 1)
            sudan_cands = sudan_list_decode(
                corrupted,
                alpha=alpha,
                k=k,
                GF=GF,
                max_y_deg=2,
                D=2,
                max_distance=t + 1,
            )

            bf_set = {tuple(int(c) for c in p.coefficients(order="asc")) for p in bf_matches}
            sudan_set = {tuple(int(c) for c in p.coefficients(order="asc")) for p in sudan_cands}

            if tuple(msg_list) in sudan_set and sudan_set.issubset(bf_set):
                sudan_found_orig_count += 1

    elapsed = time.time() - start_t
    print(f"Code: GF({q}), n={n}, k={k}, t={t} | tested {len(all_msgs)} msgs in {elapsed:.2f}s")
    print(f"Berlekamp-Welch (<= {t} errors): {bw_ok_count}/{bw_total_count} passed")
    print(f"Sudan list decoder ({t + 1} errors): {sudan_found_orig_count}/{sudan_total_count} passed")


if __name__ == "__main__":
    validate_on_small_code(q=7, n=5, k=2, trials_per_msg=1, max_msgs=10)