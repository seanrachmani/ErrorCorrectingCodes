import csv
import time
import galois
from rs_core import encode, inject_errors
from decoders import berlekamp_welch_decode, sudan_list_decode


def run_single_config(
    name: str,
    q: int,
    n: int,
    k: int,
    trials: int = 20,
    max_errors: int = 4,
    sudan_max_y_deg: int = 2,
    sudan_D: int = 3,
):
    """מריץ סריקת שגיאות עבור תצורה אחת ומחזיר שורות תוצאה."""
    start_t = time.time()
    GF = galois.GF(q)
    alpha = GF(list(range(n)))
    t = (n - k) // 2

    rows = []
    for num_err in range(max_errors + 1):
        bw_success = 0
        sudan_contains_orig = 0
        total_list_size = 0

        for trial in range(trials):
            msg = [((trial * (i + 1) + 3) % q) for i in range(k)]
            orig_poly = galois.Poly(msg, field=GF, order="asc")
            codeword = encode(msg, alpha, GF)

            corrupted, _ = inject_errors(
                codeword, num_errors=num_err, GF=GF, seed=3000 + num_err * 100 + trial
            )

            if t > 0 and 2 * t < n - k + 1 and num_err <= t:
                ok_bw, rec_bw = berlekamp_welch_decode(corrupted, alpha, k=k, GF=GF, t=t)
                if ok_bw and rec_bw == orig_poly:
                    bw_success += 1
            elif num_err == 0 and t == 0:
                if list(corrupted) == list(codeword):
                    bw_success += 1

            cands = sudan_list_decode(
                corrupted,
                alpha=alpha,
                k=k,
                GF=GF,
                max_y_deg=sudan_max_y_deg,
                D=sudan_D,
                max_distance=max(t + 1, num_err),
            )
            total_list_size += len(cands)
            if orig_poly in cands:
                sudan_contains_orig += 1

        rows.append({
            "config": name,
            "q": q,
            "n": n,
            "k": k,
            "t": t,
            "sudan_y_deg": sudan_max_y_deg,
            "sudan_D": sudan_D,
            "num_errors": num_err,
            "bw_rate": round(bw_success / trials, 4),
            "sudan_rate": round(sudan_contains_orig / trials, 4),
            "avg_list_size": round(total_list_size / trials, 2),
        })

    elapsed = time.time() - start_t
    print(f"[{name}] finished in {elapsed:.2f}s (t={t})")
    for r in rows:
        print(
            f"  err={r['num_errors']} | BW={r['bw_rate']:.0%} | "
            f"Sudan={r['sudan_rate']:.0%} | avg_list={r['avg_list_size']}"
        )
    return rows


def run_configs_sweep():
    """מריץ סדרת תצורות להשוואה ושומר ל-CSV."""
    configs = [
        {"name": "GF11_n7_k2_D3", "q": 11, "n": 7, "k": 2, "trials": 15, "max_errors": 4, "sudan_max_y_deg": 2, "sudan_D": 3},
        {"name": "GF11_n7_k2_D4", "q": 11, "n": 7, "k": 2, "trials": 15, "max_errors": 4, "sudan_max_y_deg": 2, "sudan_D": 4},
        {"name": "GF11_n7_k4_D3", "q": 11, "n": 7, "k": 4, "trials": 15, "max_errors": 3, "sudan_max_y_deg": 2, "sudan_D": 3},
        {"name": "GF13_n8_k3_D4", "q": 13, "n": 8, "k": 3, "trials": 15, "max_errors": 4, "sudan_max_y_deg": 2, "sudan_D": 4},
    ]

    all_rows = []
    for cfg in configs:
        all_rows.extend(run_single_config(**cfg))

    fieldnames = [
        "config", "q", "n", "k", "t", "sudan_y_deg", "sudan_D",
        "num_errors", "bw_rate", "sudan_rate", "avg_list_size",
    ]
    with open("multi_config_results.csv", mode="w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(all_rows)

    print("Saved multi_config_results.csv")


if __name__ == "__main__":
    run_configs_sweep()