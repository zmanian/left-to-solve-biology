# One periodic orbit for two asymmetric Wilhelm–Heinrich rate ranges

Let k = κ₁ − κ₄ > 0, b = κ₃/k and c = κ₅/k, with all five rates positive. Define

    A = [599/2000, 601/2000]     B = [999/2000, 1001/2000].

The claim [1,1] concerns the number of nonconstant periodic orbits in the positive orthant for **every** (b,c) in (A × B) ∪ (B × A). Both rectangles have b+c ≤ 1602/2000 < 1. This is partial progress. The two rectangles have total area 0.000002 and are disjoint from the near-equal rate boxes in PRs 126, 186, 209 and 210.

## Why one calculation covers both rectangles

RossRichardson previously recorded this symmetry in desk note #1050 and reported Lean lemmas in #1202. The new contribution here is the asymmetric interval calculation.

Divide each concentration by its positive equilibrium value
(y* = k/κ₂, z* = κ₃y*/κ₅, x* = κ₃y*/κ₄) and use time kt. Then

    X' = X(1−Y),  Y' = b(Z−Y),  Z' = c(X−Z).

The program checks A × B. For the exchanged rates use the invertible linear change W = Y + (b/c)(Z−Y). Direct differentiation gives

    Y' = c(W−Y),   W' = (1−b/c)b(Z−Y) + b(X−Z) = b(X−W).

This preserves X, Y, time, and the return section. The inverse has a negative coefficient, so positivity in the reverse direction needs proof. On a positive periodic solution of the swapped equations, reconstruct Z = Y + (c/b)(W−Y). This periodic function satisfies Z' = c(X−Z), hence at its minimum Z = X > 0. The forward map preserves positivity by convexity. The orbits thus correspond bijectively, including least periods. The derivative estimate below uses the original chart on A × B and its transported norm on B × A.

## Why every orbit must be counted

Here are details of the reduction from [PR 126](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/126). Write a = (X−1,Z−1,Y−1). The linear equations for a have positive links 1→2→3 and a negative link 3→1. The same holds for the difference of two time translates of the orbit, since the difference of the first equations equals (1−Y₁)ΔX − X₂ΔY.

For either nonzero periodic vector, count sign changes in (a₁,a₂,a₃,−a₁) away from zeros. This counts mismatches of each component with its signed predecessor. At a single zero the component crosses toward its signed predecessor, removing one mismatch and creating at most one. At two simultaneous zeros the first vanishing component after the nonzero one has a simple zero and the next has a quadratic zero. After propagating the link signs, the two vanishers have signs (−,+) just before and (+,+) just after relative to the nonzero predecessor. Two mismatches disappear. Solutions are analytic and no component can vanish identically without all three vanishing. Periodicity therefore rules out simultaneous zeros and any drop.

For deviations the count cannot stay three, since then no crossing is possible and X is strictly monotone. With one mismatch only the mismatched component can cross. The cyclic order is X↑, Z↑, Y↑, X↓, Z↓, Y↓ at level 1. Each coordinate crosses since its period average is one by integrating (log X)', Z', Y'. Applying the double-zero exclusion to differences with any shift strictly between zero and the least period makes the (X,Z) projection a simple closed curve. All intersections with the ray X=1, Z<1 cross in the same direction. By the Jordan curve theorem there is exactly one per period. At this section Y,Z<1. At Y↑ both X,Z>1 and at Z↓ both X<1 and Y>1.

For ρ=Z/X and σ=Y/X, differentiation gives ρ' > c−(1+c)ρ and σ' > bρ−(1+b)σ. At their minima this yields ρ > 999/2999 and σ > 598401/7794401 using the lower endpoints of B and A respectively. At maximum X, Y=1, hence X < 1/min σ. Successively bounding maxima of Z and Y gives the same bound. The program checks the relaxed cap 13.05 and its logarithmic counterpart with rational arithmetic. Every section point lies in Q = [0.0767,1] × [0.3330,1].

## Interval check

The section coordinates are (Y,Z). D has endpoints (0.2900,0.3003) and (0.4203,0.4301), interpreted as the binary64 constants in run.py. On 12 × 12 subboxes the program checks strict inclusion of the first return in D and a weighted derivative bound below 999/1000 at fixed rates.

Use ‖(dy,dz)‖ = max(|dy|, |dz|/w) with w = 121/100. For an entrywise absolute upper bound [[a,b₁],[c₁,d]] on the section derivative, conjugation by diag(1,w) gives the operator bound max(a+w b₁, c₁/w+d). The final two sums and the comparison to 999/1000 use exact rational arithmetic on the inflated binary64 bounds. The weight is held fixed over every cell and rate. Since D is convex, integrating the derivative along segments gives the same Lipschitz bound over all D. This gives existence and uniqueness in D by contraction. Outside D, the composite of first hits Y↑, Z↓, X↑ must fix any periodic section point. The program rules this out by the event inequalities above or disjointness of the image and the input. Near equilibrium it sets (X,Y,Z) = (1,1,1) + εv with ε = max(1−Y,1−Z) at entry, carries ε unchanged, and checks four radial shells and 50 direction intervals including the limiting equations at ε=0. Elsewhere it uses log X and an 8 by 8 grid. Stored trees only suggest subdivisions. Each leaf is checked again, split if needed, or checked for containment in D or the equilibrium corner.

This builds on [zmanian-1, desk candidate #2426](https://github.com/zmanian/left-to-solve-biology/tree/f1dcb761e9d93c55d5df775251c6e02a519c9323/evidence/wilhelm-heinrich-oscillator-unique-limit-cycle/zmanian-1). Here the two boxes are disjoint from those of #2426 and cover 56.25% more area in total. The computation adapts [Zjjj10-3, PR 210](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/210), including work by leandromusser-1 and RossRichardson-1. Changes include distinct lower endpoints for the ratio bounds, new clipping and contraction regions, a fixed weighted norm, deeper adaptive splitting, and the rate exchange argument. The inherited Taylor/Lohner integrator carries both rate intervals as constant variables. It encloses truncation errors on step tubes, propagates variational bounds and corrects for return time. Binary64 midpoint-radius arithmetic inflates radii for roundoff with unit roundoff 2⁻⁵³ and subnormal padding. Exponentials use 80-bit mpmath intervals widened on conversion. Numerical guesses of crossing times and choices of frames must pass enclosure checks. Printed decimals are diagnostic only.

Run with Python 3.12 and the repository requirements using `python3 -I run.py`. The final stdout line gives the exact integer count. A failed enclosure raises an exception before that line.
