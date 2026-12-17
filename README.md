# Mini-Project: Reed–Solomon Codes, Berlekamp–Welch Decoding, and Sudan List Decoding

A pure-Python implementation (with no external library dependencies) of a Reed–Solomon encoder and decoders over prime fields ($\mathbb{F}_q$), comparing **unique decoding (Berlekamp–Welch)** and **list decoding (Sudan)**, validating against exhaustive search, and running experiments across parameter configurations.

---

## Project Structure

- **`rs_core.py`** — Encoding polynomial messages of degree less than $k$ over evaluation points $\alpha \in \mathbb{F}_q^n$ (`encode_message`, `eval_poly`), computing Hamming distance (`hamming_distance`), injecting controlled errors (`inject_errors`), and input validation (`is_prime`, `check_symbols`, `check_code_params`).
- **`decoders.py`** — Modular arithmetic, linear system solving, and nullspace computation over $\mathbb{F}_q$ (`mod_inv`, `solve_linear_system_gf`, `nullspace_basis_gf`), polynomial operations (`poly_add`, `poly_mul`, `poly_divmod`), **Berlekamp–Welch** unique decoder (`berlekamp_welch_decode`), and **Sudan** list decoder (`sudan_list_decode`).
- **`validation.py`** — Validation helpers comparing decoders against a brute-force reference decoder (`brute_force_decode`, `compare_unique_decoder`, `compare_list_decoder`) on small code parameters.
- **`experiments.py`** — Error-level sweeps and multi-configuration comparisons ($q, n, k$, error counts, and list radii), exporting summary metrics to CSV (`save_rows_to_csv`, `run_sweep`, `run_multi_config_experiments`).
- **`experiment_results.csv` and `multi_config_results.csv`** — Result tables from single-configuration error sweeps and multi-configuration comparisons.

---

## Decoding Principles

For a Reed–Solomon code with block length $n$, dimension $k$, and prime field $\mathbb{F}_q$:
- The minimum distance of the code is $d = n - k + 1$.
- The guaranteed unique decoding radius for Berlekamp–Welch is:
  $$t = \left\lfloor \frac{n - k}{2} \right\rfloor$$
- **Berlekamp–Welch** solves a linear system over $\mathbb{F}_q$ for a numerator polynomial $N(x) = f(x)E(x)$ and an error-locator polynomial $E(x)$, divides the polynomials, and recovers $f(x)$ when the number of errors is at most $t$.
- **Sudan List Decoding** (with multiplicity $m = 1$) constructs a non-zero bivariate polynomial $Q(x, y)$ with weighted monomial degree $a + b(k - 1) \le D$ vanishing at all received pairs $(x_i, y_i)$ from the nullspace, finds candidate polynomials $f(x)$ of degree $< k$ satisfying $Q(x, f(x)) = 0$ identically, and filters candidates by Hamming distance to the received word.

---

## Running the Code

Verify module imports and run the baseline experiment script from the PyCharm terminal:

```bash
python -c "import rs_core, decoders, validation, experiments; print('All modules imported cleanly!')"
python experiments.py