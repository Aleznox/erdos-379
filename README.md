# Erdős #379 — exact census of S(n) for n ≤ 2,000,000

**Finite partial result only.** For Erdős problem #379, let S(n) be
the largest s such that every binomial coefficient C(n,k),
0 < k < n, is divisible by p^s for some prime p (depending on k);
equivalently S(n) = min_{0<k<n} max_p v_p(C(n,k)). The problem
itself is solved: Cambie, Kovač and Tao showed limsup S(n) = ∞
(with a Lean formalisation linked from Formal Conjectures).
Nothing here touches that; this package extends the exact finite
table 100-fold.

## Prior work / credit

- David Balsa, submission `qqo30x` (VERIFIED 2026-12-26, repo
  davidbp87-droid/erdos-379-binomial-prime-power-s-20000):
  S(n) for all n ≤ 20,000; values 1/2/3/4 occur
  16,257 / 3,571 / 163 / 8 times, first S(n) = 4 at n = 4375.
  This package builds directly on that frontier and reproduces it
  exactly as a control.
- Cambie–Kovač–Tao for the theorem that S(n) is unbounded.
- OEIS A400962 tabulates S(n) for n up to 10,000.
- Searches on 2026-12-29 (erdosproblemaday #379 submissions, web,
  GitHub) located no table of S(n) beyond n = 20,000.

## Result

Exact S(n) for every 2 ≤ n ≤ 2,000,000 (`results.txt`):

| S | count | first n |
|---|------:|--------:|
| 1 | 1,629,432 | 2 |
| 2 | 353,235 | 9 |
| 3 | 16,759 | 256 |
| 4 | 561 | 4,375 |
| 5 | 11 | 177,152 |
| 6 | 1 | 531,456 |

The eleven n with S(n) = 5 are 177152, 354304, 524288, 1048576,
1179648, 1449984, 1594323, 1653376, 1771561, 1835008, 1990656;
the unique n ≤ 2,000,000 with S(n) = 6 is 531456. No n in range
has S(n) ≥ 7. Standard 64-bit FNV-1a hash of the full table
(n = 2..2,000,000, offset basis 14695981039346656037):
`2a887fe0bf7f9465`. (Correction 2026-12-30: an earlier version used
a truncated offset basis, one digit short, and reported
`d4781c737ca1fd7b`; the census was re-run in full with the standard
offset and every count, list and checkpoint reproduced exactly --
only the hash changed.)

## Method

S(n) ≤ max prime exponent of n (the k = 1 term), so squarefree n
have S(n) = 1 immediately. For t ≥ 1, S(n) > t iff every
1 ≤ k ≤ n/2 has a prime p with v_p(C(n,k)) ≥ t+1, and then
p^(t+1) ≤ n (since p^{v_p(C(n,k))} ≤ n). `census379.c` tests
t = 1, 2, … in order, computing v_2, v_3, v_5 by Kummer digit sums
and v_p for p ≥ 7 by Legendre's formula, stopping at the first
witness k with max_p v_p ≤ t.

## Verification

```
gcc -O3 -fopenmp -o census379 census379.c
./census379 20000     # control: Balsa's counts, <1 s
OMP_NUM_THREADS=4 ./census379 2000000   # full census, ~2 min
pip install numpy
python3 verify379.py  # independent checks, ~2 s, prints PASS
```

`verify379.py` is independent of the census program: exact
binomials factorised by trial division agree with a Legendre
implementation for n ≤ 120; that implementation reproduces the
counts for n ≤ 1000 (812 / 184 / 3); every claimed S(n) ≥ 5 value
is checked directly for all k via Kummer digit sums (both
S(n) ≥ 5 resp. ≥ 6 and a witness for S(n) ≤ 5 resp. ≤ 6); and
negative controls reject S(177152) ≥ 6, S(531456) ≥ 7 and confirm
S(2000000) ≤ 4 (witness k = 800).

## AI assistance

The search, computation and code were produced with AI assistance
(Muse, Meta), declared here and in the submission.
