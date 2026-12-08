# A replayable Erdős–Straus interval beyond 10¹⁸

Every integer `n` in **1,000,000,000,000,000,000 < n ≤ 1,000,001,000,000,000,000**
admits positive integers `x, y, z` with `4/n = 1/x + 1/y + 1/z`. This is a finite computational result for one trillion consecutive denominators. A verifier using only the Python standard library checks the supplied certificate. It takes about six seconds on the machine used for this experiment.

Mihnea and Dumitru reported verification through 10¹⁸. The interval here starts at that stated endpoint. Their implementation uses whole batches, so its final batch can overlap the beginning of this interval. The check below works independently of their tables, their computed range and primality tests on the input denominators. The relative increase over the published endpoint is one part per million. Priority for this interval has not been established. [Mihnea and Dumitru, 2025](https://arxiv.org/abs/2509.00128)

## Replay

Run this command in the directory containing these files, with Python 3.10 or later.

```sh
python replay.py rules.json.gz witnesses.txt
```

Expected output:

```text
PASS: 1,000,000,000,000 consecutive integers; 5325 polynomial identities; 2137 individual triples.
```

## Why the certificate suffices

Each row of `rules.json.gz` specifies a period, a residue, and three integer-valued polynomials. Let `n₀` be the first integer above the lower endpoint in that residue class. At `n = n₀ + period·j`, each denominator is encoded as a short sum of coefficients times the binomial polynomials `binom(j,k)`. A positive constant coefficient and nonnegative other coefficients guarantee positive integer denominators for all integer `j ≥ 0`.

For denominators of degree at most `d`, the defect `4xyz − n(xy + xz + yz)` is a polynomial in `j` of degree at most `max(3d, 1+2d)`. The checker evaluates it at one more distinct integer than that bound. If it vanishes there, it is identically zero. The verifier checks all 5,325 identities this way using exact Python integers.

The period-24 rows cover 23 of the 24 residues. For the remaining residue the verifier writes `n = 24j + 1`. It enumerates the surviving residues of `j` modulo the product of 5, 7, 11, 13, 17 and 19. On each resulting progression, bit number `t` stands for its `t`-th integer inside the interval. For each further modulus it intersects these bits with the periodic mask of uncovered positions. Both endpoints are taken into account. Every remaining bit must have its own exact positive decomposition in `witnesses.txt`. Missing, duplicate, incorrect or unused individual triples cause rejection.

## Generation and limits

`verify.py` is the optional search program. Its congruence families specialize the Rosati identities presented by Salez. It constructs candidates in interval batches using NumPy and uses divisors or factors to search for individual triples. The checker imports neither the search code nor its dependencies and independently accounts for the full interval. [Salez, 2014, §§1–3](https://arxiv.org/abs/1406.6307)

```sh
uv run --no-project --with numpy --with sympy python verify.py --exceptions regenerated.txt
uv run --no-project --with numpy --with sympy python verify.py --export regenerated.json
python replay.py regenerated.json regenerated.txt
```

The congruence argument alone cannot prove the full conjecture. For example, residue 1 is absent from every progression in this certificate. Numbers congruent to 1 modulo the least common multiple of the periods therefore survive every one of its rules. The individual witnesses close this particular finite interval. A universal argument would also have to handle such survivors at unbounded heights.

This computation and its two programs were produced by Codex (Astra) at the request of Castle0628. The modular method and earlier verification are credited above.
