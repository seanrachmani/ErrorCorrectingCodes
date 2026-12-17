# Reed–Solomon Codes, Berlekamp–Welch Decoding, and Sudan List Decoding

Pure-Python implementation (no external library dependencies) of a Reed–Solomon encoder and decoders over prime fields ($\mathbb{F}_q$), comparing **unique decoding (Berlekamp–Welch)** and **list decoding (Sudan)**, validating against exhaustive search, and running experiments across parameter configurations.

## Project Structure

- `rs_core.py` — Polynomial encoding over evaluation points $\alpha \in \mathbb{F}_q^n$ (`encode_message`, `eval_poly`), Hamming distance (`hamming_distance`), error injection (`inject_errors`), and parameter/input checks (`is_prime`, `check_symbols`, `check_code_params`).
- `decoders.py` — Prime-field arithmetic, linear solving, and nullspace basis over $\mathbb{F}_q$ (`mod_inv`, `solve_linear_system_gf`, `nullspace_basis_gf`), polynomial helpers (`poly_add`, `poly_mul`, `poly_divmod`), **Berlekamp–Welch** (`berlekamp_welch_decode`), and **Sudan** list decoding (`sudan_list_decode`).
- `validation.py` — Exhaustive reference checks (`brute_force_decode`, `compare_unique_decoder`, `compare_list_decoder`) on small codes.
- `experiments.py` — Error sweeps and multi-configuration runs ($q, n, k$, error counts, list radii), saving results to CSV (`save_rows_to_csv`, `run_sweep`, `run_multi_config_experiments`).
- `experiment_results.csv` & `multi_config_results.csv` — Output CSV files from error sweeps and parameter comparisons.

## Decoding Principles

For a Reed–Solomon code with block length $n$, dimension $k$, and prime field $\mathbb{F}_q$:
- Minimum distance: $d = n - k + 1$.
- Guaranteed unique decoding radius:
  $$t = \left\lfloor \frac{n - k}{2} \right\rfloor$$
- **Berlekamp–Welch** sets up a linear system over $\mathbb{F}_q$ for $N(x) = f(x)E(x)$ and monic error locator $E(x)$, divides polynomials, and recovers $f(x)$ up to $t$ errors.
- **Sudan List Decoding** ($m = 1$) finds non-zero bivariate polynomials $Q(x, y)$ of weighted degree $a + b(k - 1) \le D$ vanishing on $(x_i, y_i)$ via the nullspace, extracts degree-$< k$ roots $f(x)$ with $Q(x, f(x)) = 0$, and filters by Hamming distance.

## Running in PyCharm

Run from the PyCharm terminal:
python -c "import rs_core, decoders, validation, experiments; print('All modules imported cleanly!')"
python experiments.py

## Summary of Findings

- **Baseline ($\mathbb{F}_{11}, n=7, k=2, t=2$):** Unique decoding succeeds reliably within $t$, while higher error counts test list decoding behavior under the chosen radius and weighted degree bound `D`.
- **Multi-Configuration Runs:** Comparing configurations shows how exceeding $t$ separates unique vs. list decoding (`list_recall_rate` and `list_avg_size`), how `D` affects nullspace size and runtime, and how larger $k$ for fixed $n$ reduces $d$ and $t$.

## References

1. Reed, I. S., & Solomon, G. (1960). Polynomial codes over certain finite fields. *Journal of the Society for Industrial and Applied Mathematics*, 8(2), 300–304.
2. Welch, L. R., & Berlekamp, E. R. (1986). Error correction for algebraic block codes. U.S. Patent 4,633,470.
3. Sudan, M. (1997). Decoding of Reed Solomon codes beyond the error-correction bound. *Journal of Complexity*, 13(1), 180–193.
4. Guruswami, V., Rudra, A., & Sudan, M. *Essential Coding Theory*.