# Reed–Solomon | Python learning project

Start with **Guide_HE.html** in a browser, then open **demo.py** and **encoder.py**.
This is an implementation and validation starting point. Your group's investigation, analysis, report and oral preparation are still separate work.

## Run

Python 3.10+ recommended (tested with CPython 3.12.16). Only the standard library is used. No pip install or network is required. Extract the ZIP and open a terminal in the folder containing demo.py. On Windows you can use py instead of python, on Linux python3.

    python demo.py
    python -m unittest -v
    python benchmark.py

The last command writes results.json next to benchmark.py, replacing the previous run. Keep a separate copy if you want to preserve old timings. The bundled JSON is a sample run. Each trial stores the input, answers, status, list size and elapsed milliseconds. Seeds reproduce inputs on the tested Python version, not hardware-dependent times.

## Representation and contract

- q is prime, 2 <= k < n <= q, with n distinct evaluation points. Use ordinary Python integers 0 through q-1. All algebra uses exact modular arithmetic. Floats are used only to report elapsed time.
- [a0, a1, ..., a_(k-1)] means a0 + a1 X + ... + a_(k-1) X^(k-1). Keep all k slots even for zero coefficients. The all-zero message is valid.
- encoder.py: encode(message, points, q), hamming(u, v), corrupt(word, errors, q, seed). Use a valid prime q throughout. Corruption picks positions uniformly without replacement and adds a uniform nonzero offset modulo q to each.
- unique.py: berlekamp_welch(received, points, k, q, t) returns one list of k coefficients or None (FAIL).
- sudan.py: sudan(received, points, k, q, t) returns a sorted list of different coefficient lists, possibly []. parameters(n, k) returns D, L, and the largest radius certified by this choice. This is Sudan without multiplicities (m=1).
- For both, t is a nonnegative integer. A request outside the implemented guarantee raises ValueError. This is distinct from FAIL or an empty list. If the channel made more than t substitutions, a returned candidate may differ from the original.
- algebra.py contains modular Gauss–Jordan elimination, using pow(pivot, -1, q) for field inversion, and exact division by a monic polynomial. It is shared code for learning, not an optimized algebra package.

## Why the formulas work

1. Distance. Two different messages agree at most k-1 times because their nonzero difference has degree at most k-1. Zero and the product of X-alpha over the first k-1 evaluation points attain this, so d_min = n-k+1. Balls are disjoint for 2t < d_min. At the next integer radius, split the differing coordinates of these two codewords as evenly as possible to exhibit ambiguity.
2. Berlekamp–Welch. Solve N(alpha_i) = y_i E(alpha_i), deg N < k+t, E monic of degree t. There are k+2t unknowns. If the true f has e <= t errors, multiply the product of the e error factors by X^(t-e) to get a valid E and set N=fE. For ANY solution, N-fE has at least n-t roots and degree < k+t. Since n-t >= k+t, it is identically zero. Thus an arbitrary solution works even when the matrix has free variables. The code rejects inconsistent systems, inexact division and excessive distance. The quotient has k coefficient slots by construction.
3. Sudan. Include X^a Y^b for 0 <= b <= L and a+(k-1)b <= D. Choose the smallest D and then the smallest L with sum_b (D-(k-1)b+1) > n. One homogeneous constraint per point leaves a nonzero Q. A candidate f within t has at least n-t > D agreements, hence Q(X,f(X)) has more roots than its degree bound D. It vanishes identically. Each such f gives a factor Y-f(X), so there are at most L distinct candidates. Filter the extracted roots by distance.
4. Root extraction. For nonzero Q take the coefficient of its lowest occurring X power as a nonzero polynomial in Y. If f=c+Xg is a root then c must be a field root of that coefficient. Try every such c and recurse on Q(X,c+XY) with one fewer coefficient. Substitution is injective (inspect the highest Y power), so Q stays nonzero. At depth k, setting the remaining Y to zero must give the zero polynomial, not merely zero at some points. Every valid root follows one path. No enumeration of all messages is used by Sudan.
5. Full-list validation. test_decoders.py uses independent Horner evaluation and exhaustive coefficient enumeration only on tiny codes. Tests include all 625 received words for q=5, n=4, k=2, t=1, shuffled points, repeated roots, zero messages, failures, ambiguous lists and unsupported radii.

## Shared benchmark and limits

Over F_37 at points 0..30 with k=4, d_min=28 and unique radius 13. For Sudan, D=11 allows 12+9+6+3=30 terms. At D=12 and L=3 there are 13+10+7+4=34 > 31 terms, so 13 agreements suffice, t=31-13=18, list size <= 3. This is the implemented guarantee, not an optimality claim about all list algorithms.

benchmark.py runs 10 trials per error count. Message coefficients are drawn uniformly with Python Random(seed), seed = 1000 * errors + trial (trial 0..9), and corruption uses seed + 100000. A second experiment sends f=0 and copies values of g=X(X-1)(X-2) at x=3..16 or 3..17. At 14 substitutions the distances are 14/14, at 15 they are 15/13. Both decoders keep their radii fixed. These constructed cases explain ambiguity and miscorrection. The data are a small demonstration, not a statistical study.

Gauss–Jordan takes O(n*m*min(n,m)) field operations for n rows and m unknowns (counting a field inversion as one operation). Benchmark matrices are 31 by 30 for unique and 31 by 34 for Sudan, excluding the right-hand side. Root extraction scans all q field elements at each surviving prefix, and expands polynomials in Python. Designed for the course sizes, not large fields or deep recursion. Timings cover whole decoders only. Profile stages separately when preparing the final analysis.

## Sources and use of AI

- [BGU project requirements](https://www.cs.bgu.ac.il/~klim/teaching/reed-solomon/index.html) and first lecture, slides 12–19.
- [Course AI and library policy](https://www.cs.bgu.ac.il/~klim/teaching/reed-solomon/ai-policy.html).
- [M. Sudan, MIT, lecture 6, sections 4.2–4.3](https://people.csail.mit.edu/madhu/FT04/scribe/lect06.pdf) for the unique decoder.
- [V. Guruswami, CMU, notes 10, section 1](https://www.cs.cmu.edu/~venkatg/teaching/codingtheory/notes/notes10.pdf) for Sudan interpolation. Their maximum degree k corresponds to k-1 here. The coefficient recursion above is our implementation of the root step.
- AI assistance: ChatGPT generated this starter code, tests, explanatory guide and sample experiment, and ran the included checks. Document any further changes and independent verification truthfully in your report. Every member must understand and verify the work.
