"""Experiment runner and CSV exporter for Reed-Solomon decoding comparisons.

This module uses pure Python and the standard library (`csv`, `random`, `time`)
without external data-science libraries, keeping all experiment logic transparent
and easy to explain.
"""

import csv
import random
import time

from rs_core import (
    check_code_params,
    check_symbols,
    encode_message,
    inject_errors,
)


def unique_decoding_radius(n, k):
    """Return the guaranteed unique decoding radius t = floor((n - k) / 2).

    Any two distinct degree-<k polynomials over F_q agree in at most k - 1
    positions, so their codewords differ in at least d = n - k + 1 positions.
    Balls of radius t around codewords are pairwise disjoint whenever 2*t < d,
    i.e., t <= floor((d - 1) / 2) = floor((n - k) / 2).
    """
    if n <= k or k < 1:
        raise ValueError("Require 1 <= k < n")
    return (n - k) // 2


def random_message(k, q, rng):
    """Sample a uniformly random message of length k over F_q using `rng`."""
    check_symbols([q - 1], q)
    # Each coefficient in [a_0, ..., a_{k-1}] is chosen independently and uniformly
    # from {0, 1, ..., q - 1}.
    return [rng.randrange(q) for _ in range(k)]


def run_single_error_level(
    *,
    q,
    points,
    k,
    num_errors,
    list_radius,
    trials=20,
    seed=42,
    unique_decode_fn=None,
    list_decode_fn=None,
):
    """Run `trials` independent noisy transmissions for a fixed `num_errors`.

    Parameters:
    - q: prime field size.
    - points: list of n distinct evaluation points in F_q.
    - k: message length (polynomial degree < k).
    - num_errors: exact number of corrupted positions injected per trial.
    - list_radius: error radius passed to the list decoder.
    - trials: number of Monte Carlo trials at this error level.
    - seed: base seed for deterministic reproducibility across runs.
    - unique_decode_fn: optional callable(received, points, k, q, t) -> msg or None.
    - list_decode_fn: optional callable(received, points, k, q, radius) -> list[msg].

    Returns a summary dictionary ready to be written as a row in a CSV file.
    """
    check_code_params(points, k, q)
    n = len(points)
    t = unique_decoding_radius(n, k)

    # Use a dedicated Random instance derived from `seed` so running this function
    # does not mutate global random state and always produces the same trials.
    rng = random.Random(seed)

    bw_exact_hits = 0
    bw_wrong_hits = 0
    bw_total_time_sec = 0.0

    list_exact_hits = 0
    list_total_time_sec = 0.0
    list_sizes_sum = 0

    for trial_idx in range(trials):
        msg = random_message(k, q, rng)
        codeword = encode_message(msg, points, q)

        # Pass a per-trial integer seed so each trial is reproducible yet distinct.
        trial_seed = rng.randrange(10**9)
        received = inject_errors(codeword, num_errors, q, seed=trial_seed)

        # --- Unique decoder (e.g., Berlekamp-Welch within radius t) ---
        if unique_decode_fn is not None:
            start = time.perf_counter()
            bw_pred = unique_decode_fn(received, points, k, q, t)
            bw_total_time_sec += time.perf_counter() - start

            # Exact hit means the decoder recovered the exact original message `msg`.
            # A non-None prediction that differs from `msg` is a misdecoding (wrong hit).
            if bw_pred == msg:
                bw_exact_hits += 1
            elif bw_pred is not None:
                bw_wrong_hits += 1

        # --- List decoder (e.g., Sudan within `list_radius`) ---
        if list_decode_fn is not None:
            start = time.perf_counter()
            candidates = list_decode_fn(received, points, k, q, list_radius)
            list_total_time_sec += time.perf_counter() - start

            list_sizes_sum += len(candidates)
            # In list decoding, success is counted when the true transmitted
            # message appears anywhere inside the returned candidate list.
            if any(cand == msg for cand in candidates):
                list_exact_hits += 1

    return {
        "q": q,
        "n": n,
        "k": k,
        "min_distance": n - k + 1,
        "unique_radius_t": t,
        "list_radius": list_radius,
        "num_errors": num_errors,
        "trials": trials,
        "bw_success_rate": round(bw_exact_hits / trials, 4) if unique_decode_fn else None,
        "bw_misdecode_rate": round(bw_wrong_hits / trials, 4) if unique_decode_fn else None,
        "bw_avg_ms": round((bw_total_time_sec / trials) * 1000, 4) if unique_decode_fn else None,
        "list_recall_rate": round(list_exact_hits / trials, 4) if list_decode_fn else None,
        "list_avg_size": round(list_sizes_sum / trials, 4) if list_decode_fn else None,
        "list_avg_ms": round((list_total_time_sec / trials) * 1000, 4) if list_decode_fn else None,
    }


def save_rows_to_csv(rows, filepath):
    """Write a non-empty list of flat dictionaries to `filepath` as UTF-8 CSV."""
    if not rows:
        raise ValueError("Cannot write an empty list of rows to CSV")

    # Collect fieldnames preserving insertion order across all rows.
    fieldnames = list(rows[0].keys())
    with open(filepath, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def run_sweep(
    *,
    q,
    points,
    k,
    error_levels,
    list_radius,
    trials=20,
    seed=42,
    unique_decode_fn=None,
    list_decode_fn=None,
):
    """Evaluate decoders across every error count in `error_levels`."""
    rows = []
    # Offset the seed per error level so different error counts do not reuse
    # the exact same trial seed sequence.
    for idx, err in enumerate(error_levels):
        row = run_single_error_level(
            q=q,
            points=points,
            k=k,
            num_errors=err,
            list_radius=list_radius,
            trials=trials,
            seed=seed + idx * 1000,
            unique_decode_fn=unique_decode_fn,
            list_decode_fn=list_decode_fn,
        )
        rows.append(row)
    return rows


def run_multi_config_experiments(
    configs,
    *,
    trials=20,
    seed=100,
    unique_decode_fn=None,
    list_decode_fn=None,
):
    """Run error sweeps over multiple `(q, points, k, error_levels, list_radius)` configs.

    Each item in `configs` is a dict describing one parameter setup.
    Returns all result rows combined so they can be saved to `multi_config_results.csv`.
    """
    all_rows = []
    for cfg_idx, cfg in enumerate(configs):
        config_name = cfg.get("name", f"config_{cfg_idx}")
        rows = run_sweep(
            q=cfg["q"],
            points=cfg["points"],
            k=cfg["k"],
            error_levels=cfg["error_levels"],
            list_radius=cfg["list_radius"],
            trials=trials,
            seed=seed + cfg_idx * 100_000,
            unique_decode_fn=unique_decode_fn,
            list_decode_fn=list_decode_fn,
        )
        for r in rows:
            # Place `config_name` first for easier reading in spreadsheets.
            ordered = {"config": config_name}
            ordered.update(r)
            all_rows.append(ordered)
    return all_rows


if __name__ == "__main__":
    # Example sweep on a small field GF(11) with n=7 points and message length k=2.
    # Here minimum distance d = 7 - 2 + 1 = 6, so unique decoding guarantees up to
    # t = floor((7 - 2) / 2) = 2 errors, while list decoding is tested up to radius 3.
    default_points = [0, 1, 2, 3, 4, 5, 6]
    single_sweep_rows = run_sweep(
        q=11,
        points=default_points,
        k=2,
        error_levels=[0, 1, 2, 3, 4],
        list_radius=3,
        trials=15,
        seed=42,
        unique_decode_fn=None,
        list_decode_fn=None,
    )
    save_rows_to_csv(single_sweep_rows, "experiment_results.csv")

    sample_configs = [
        {
            "name": "GF11_n7_k2_r3",
            "q": 11,
            "points": [0, 1, 2, 3, 4, 5, 6],
            "k": 2,
            "error_levels": [0, 1, 2, 3],
            "list_radius": 3,
        },
        {
            "name": "GF11_n7_k4_r2",
            "q": 11,
            "points": [0, 1, 2, 3, 4, 5, 6],
            "k": 4,
            "error_levels": [0, 1, 2, 3],
            "list_radius": 2,
        },
        {
            "name": "GF13_n8_k3_r3",
            "q": 13,
            "points": [0, 1, 2, 3, 4, 5, 6, 7],
            "k": 3,
            "error_levels": [0, 1, 2, 3],
            "list_radius": 3,
        },
    ]
    multi_rows = run_multi_config_experiments(
        sample_configs,
        trials=15,
        seed=100,
        unique_decode_fn=None,
        list_decode_fn=None,
    )
    save_rows_to_csv(multi_rows, "multi_config_results.csv")
    print("Saved experiment_results.csv and multi_config_results.csv")