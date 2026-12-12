"""A starting experiment for the course benchmark. Run: python benchmark.py"""

import json
import random
from pathlib import Path
from time import perf_counter

from encoder import encode, corrupt, hamming
from unique import berlekamp_welch
from sudan import parameters, sudan

q = 37
k = 4
points = list(range(31))
unique_t = (len(points) - k) // 2
D, L, list_t = parameters(len(points), k)


def compare(message, received, kind, seed):
    # Both decoders receive the same word. Neither sees message or error count.
    start = perf_counter()
    unique = berlekamp_welch(received, points, k, q, unique_t)
    middle = perf_counter()
    candidates = sudan(received, points, k, q, list_t)
    end = perf_counter()

    if unique is None:
        status = "FAIL"
    elif unique == message:
        status = "correct"
    else:
        status = "miscorrection"

    word = encode(message, points, q)
    return {
        "kind": kind, "seed": seed, "sent_coefficients": message,
        "received": received, "errors": hamming(word, received),
        "unique": unique, "status": status, "list": candidates,
        "original_in_list": message in candidates, "size": len(candidates),
        "unique_ms": round(1000 * (middle - start), 4),
        "sudan_ms": round(1000 * (end - middle), 4),
    }


def main():
    print(f"Unique radius {unique_t}. Sudan radius {list_t}, D={D}, L={L}.")
    print("errors | unique correct / FAIL / wrong | original in list")
    results = []
    for errors in [0, 12, 13, 14, 15, 17, 18, 19, 20]:
        group = []
        for trial in range(10):
            seed = 1000 * errors + trial
            rng = random.Random(seed)
            message = [rng.randrange(q) for _ in range(k)]
            word = encode(message, points, q)
            received = corrupt(word, errors, q, seed=seed + 100000)
            group.append(compare(message, received, "random", seed))
        results.extend(group)
        counts = [sum(row["status"] == s for row in group)
                  for s in ("correct", "FAIL", "miscorrection")]
        included = sum(row["original_in_list"] for row in group)
        print(f"{errors:6} | {counts!s:29} | {included}/10")

    # f=0 and g=X*(X-1)*(X-2) agree on 0,1,2. Copy 14 or 15 of
    # their 28 differing coordinates from g to make a controlled example.
    word_g = encode([0, 2, 34, 1], points, q)
    for errors in (14, 15):
        received = word_g[:3 + errors] + [0] * (28 - errors)
        row = compare([0] * k, received, "constructed", None)
        results.append(row)
        print("Constructed:", errors, "errors,", row["status"], row["list"])

    data = {"q": q, "k": k, "points": points, "unique_t": unique_t,
            "sudan_t": list_t, "D": D, "L": L, "trials": results}
    path = Path(__file__).with_name("results.json")
    path.write_text(json.dumps(data, indent=2), encoding="utf-8")
    print("Saved", path.name)


if __name__ == "__main__":
    main()
