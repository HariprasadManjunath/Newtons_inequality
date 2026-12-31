# Certificates for the main theorem (Newton's inequality in the sector |arg z| <= pi/4)

Requirements: Python 3, python-flint (0.9), mpmath.

| Script | Proves | Command | Result (log) |
|---|---|---|---|
| fastcheck.py | Theorem 10.2: (W),(C1),(C2) for all 1 <= n <= 150, all c^2 in [1/2,1] (exact integer arithmetic) | `python3 fastcheck.py 1 150` | all OK (fastcheck_1_150.log, ~3 min) |
| fixedk.py | Prop. 10.1: (C1),(C2) at every k <= 40 for all n (polynomials in (m,t) with nonnegative coefficients) | `python3 fixedk.py 2 40` | all True (fixedk_2_40.log); also k <= 74 (fixedk_41_74.log) |
| lemmaE.py | Prop. 10.8(1): Psi_j >= 0 for all 2 <= j <= L, n >= 151 (interval arithmetic) | `python3 lemmaE.py` | 66 boxes, 0 failures (lemmaE.log) |
| engine.py + bnb.py | Prop. 10.8(2) for y = k/L >= 0.01, k >= 41, n >= 151 | `python3 bnb.py 40 0.01` | 44,052 boxes, 0 failures (main_bnb.log) |
| corner.py | Prop. 10.8(2) for y <= 0.01 (interval forward-mode AD + mean-value form, exact limit 2-1/c^2) | `python3 corner.py 0.01 40` | 222 boxes, 0 failures (corner.log) |

Interval arithmetic: mpmath.iv (outward rounding), 30 significant digits.
Substitution in the exact certificates: c^2 = (1+2t)/(2+2t), t in [0, oo); c = 1 by continuity.
Scaled variables in the interval certificates: y = k/L, eps = 1/L, L = n+1, s = eps/y = 1/k.
