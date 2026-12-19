# Addendum (2026-12-18): §5g — A bound with the average conjugate count λ_g as first-order constant (Theorem 1⁗) and re-search of the certificates [A-cert] + [N]

This section keeps the certificate framework of `progress_addendum_5f.md` (c(g,h) = number of relator conjugates) and replaces only the first-order term, from the RMS a_g to the average λ_g.

## 5g.0 The bound (following the docstring of `code/rms_cert_v2.py`)

- Certificate numbers: a_g=√(mean_h c²), λ_g=mean_h c, b=mean_g a_g, A₂=mean_g a_g².
- α ≤ A₂ε², β ≤ bε, r=√(β²+α²)/(1−α), x=r² (conditions: α<1/2, x<1).

 ‖u(g)−π(g)‖_F ≤ (1−x)^{-1/2} λ_g ε + x[φ(x)+γ(x)+2(1−x)^{-1/2}]

- Since λ_g ≤ a_g (Jensen), the first-order coefficient is always smaller than or equal to the previous one. The key assumption of this bound is that λ_g is available through the triangle inequality only when the first-order term appears as the operator-level average ‖mean_h (u(g)u(h)−u(gh))u(h)\*‖ over h.
- **[Open]** The proof of this bound is not in the present material. The numbers below are the result of inserting the certificate values into this formula; they are not a proof check.

## 5g.1 Re-search results [A-cert] (`rms_cert_v2.py`, ≤4 conjugates, representative-word length ≤4)

For all representatives the identities (16/36/64) were explicitly reconstructed as products of conjugates and verified.

| Group | λ_gen (ε→0 constant) | b | √A₂ | proved radius | bound/ε (ε=0.1) | bound/ε (ε=0.2) |
|---|---|---|---|---|---|---|
| C₂×C₂ | **1.000** | 0.919 | 1.061 | **0.569** | **1.268** | **1.620** |
| S₃ | **1.000** | 1.294 | 1.463 | **0.410** | **1.553** | **2.443** |
| D₄ | **1.250** | 1.704 | 1.854 | **0.320** | **2.259** | **4.393** |

Compared with 5f/5e (ε=0.1, generators): C₂×C₂ 1.450→1.268, S₃ 1.944→1.553, D₄ 2.722→2.259. Radius: 0.385→0.569, 0.270→0.410, 0.207→0.320. (The radius improvement comes not from λ_g but from the gap condition in the form (α, β). Only the ε→0 constant is a pure λ_g effect.)

Bound/ε for all g (ε=0.1): C₂×C₂ 1.268, S₃ 2.394, D₄ 3.276. λ_max is 1.000, 1.833, 2.250.

### New S₃ representatives {e: ∅, (021): BA, a: a, b: b, (201): B, (210): AB}

c(g,h) (row g, column h; order e, BA, a, b, B, AB):

| g \ h | e | BA | a | b | B | AB | a_g | λ_g |
|---|---|---|---|---|---|---|---|---|
| e | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| BA | 0 | 1 | 0 | 3 | 1 | 2 | 1.581 | 1.167 |
| **a** | 0 | 2 | 1 | 1 | 1 | 0 | 1.080 | **0.833** |
| **b** | 0 | 1 | 1 | 1 | 0 | 3 | 1.414 | **1.000** |
| B | 0 | 3 | 1 | 0 | 1 | 1 | 1.414 | 1.000 |
| AB | 0 | 4 | 2 | 1 | 3 | 1 | 2.273 | 1.833 |

The ε→0 constant is determined by row b (1.000). The 5e representatives are better for all g (2.31 vs. 2.394, in terms of the old bound), and the new representatives are better for the generators. If the generator bound is the goal, use the new representatives.

C₂×C₂ is optimal with the 5f table as it is (λ=1,1,1), and D₄ is also optimal with the 5f representatives as they are (λ_a=λ_b=1.25).

## 5g.2 The search is saturated within this family of certificates [N]

| Extension | Result |
|---|---|
| objective ε = 0.01, 0.1, 0.2, 0.3 | same optimum for all three groups (only for D₄ at ε=0.3 a different solution with λ_gen=1.5, radius 0.328) |
| conjugate length \|v\|≤4 (S₃, D₄) | no change |
| representative-word length ≤5 (three groups) | no change |

So within the structure "≤4 conjugates, representatives fixed as words", λ_gen does not decrease further. Five or more conjugates were not implemented.

## 5g.3 Numerical check [N]

- In the permutation representation of each group (d=n) the generators were perturbed randomly and by rank 1 (scale 10^{-2.5}–10^{-1.3}, 400 trials), and the actual a-posteriori value λ̂_g=mean_h‖u(g)u(h)−u(gh)‖_F/ε was computed.
- Maximal observed λ̂_gen/ε: C₂×C₂ **0.845**, S₃ **0.718**, D₄ **0.993** (certificate λ_gen=1.000, 1.000, 1.250). **0 violations.**
- This is a random sample, not an adversarial maximum. The slack of the a-posteriori version is expected to be about 30% for S₃ and about 20% for D₄, but this check supports no claim beyond that.
- The final 5g bound (on ‖u−π‖ itself) was not re-checked this time. The adversarial-search values of 5e·5f (S₃ 0.77, D₄ 0.76, C₂×C₂ 0.71) are smaller than the lower limit 1.0ε of the new bound, so there is no contradiction.

## 5g.4 Remaining tasks

- **[Open]** Proof check of the 5g bound. In particular whether the right factor u(h)\* matters for the inequality when the first-order term is averaged at operator level, and the origin of the (1−x)^{-1/2} factor.
- **[Open]** Relator-weighted certificate. As long as ε is defined as a maximum, the a-priori constant does not change (same sum of c). A gain arises only when the actual ε_i are unequal (e.g. U_b chosen as an exact reflection, ε_b=0), so the right form is to state that case explicitly as an instance of the theorem.
- **[Open]** Sign-cancellation (linearized) certificate: using the sign cancellation of the same (relator, conjugate) terms in the h-average might reduce λ_g further, but an O(ε²) remainder is added to the bound, so the theorem needs modification.
- **[Open]** Theoretical floor: with generator words fixed, λ_a+λ_b ≥ (N+1)/N (nonzero entries ≥N+1, each c≥1; zero-cost entries form a forest). The values are C₂×C₂ 1.25, S₃ 1.17, D₄ 1.13, and the current values are 2.00, 1.83, 2.50. This argument has not been checked.
- **[Open]** Radius: removing the conditions α<1/2 and x<1 by a sinΘ-type argument.

## Files

| File | Content |
|---|---|
| `code/rms_cert_v2.py` | λ_g bound, radius bisection, certificate re-search (`python3 rms_cert_v2.py S3\|C2xC2\|D4`) |
| `code/rms_cert_general.py` | certificate base (same as 5f) |
