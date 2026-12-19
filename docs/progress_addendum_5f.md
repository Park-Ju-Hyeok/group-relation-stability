# Addendum (2026-12-18): §5f — Applying the RMS theorem (Theorem 1‴) to C₂×C₂ and D₄ [A-cert] + [N]

The theorem of `progress_addendum_5e.md` (5e.2) is used unchanged; only the **representative-word certificate** (the table c(g,h)) is built anew for each group. The statement, the proof and the radius condition η=√2·b·ε<1/2 are the same as in 5e.

 ‖u(g)−π(g)‖_F ≤ δ₁(g) + Φ(η), δ₁(g) ≤ a_g·ε, δ̄ ≤ b·ε, η = √2·b·ε,
 a_g=√(mean_h c(g,h)²), b=mean_g a_g, ε=max(Frobenius defects of the relators).

## 5f.0 Setting and method

| Group | Presentation | Relators | Order |
|---|---|---|---|
| C₂×C₂ | ⟨a,b ∣ a², b², (ab)²⟩ | aa, bb, abab | 4 |
| D₄ | ⟨a,b ∣ a⁴, b², (ab)²⟩ (a = 90° rotation, b = reflection) | aaaa, bb, abab | 8 |

- Certificate: w_g w_h w_{gh}⁻¹ is explicitly reconstructed as a product of **at most 4** relator conjugates v r^{±1} v⁻¹ (|v|≤3) and re-checked by free reduction (`code/rms_cert_general.py`). If the number of conjugates is limited to ≤3, D₄ has no certifiable combination of representatives at all (a⁴ has length 4, so some pairs need 4), hence up to 4 were allowed.
- Choice of representative words: exhaustive search over candidates of length ≤3 + coordinate-wise improvement for length ≤4. The objective is the generator bound at ε=0.1 (a_gen·ε+Φ).
- In terms of the generators: a_gen=max(a_a, a_b).

## 5f.1 C₂×C₂ [A-cert]

Representatives: {e: ∅, a: a, b: b, ab: AB}. All 16 identities explicitly reconstructed and verified. At most 2 conjugates.

c(g,h) (row g, column h; order e, b, a, ab):

| g \ h | e | b | a | ab | a_g |
|---|---|---|---|---|---|
| e | 0 | 0 | 0 | 0 | 0 |
| b | 0 | 1 | 1 | 2 | 1.2247 |
| a | 0 | 2 | 1 | 1 | 1.2247 |
| ab | 0 | 1 | 2 | 1 | 1.2247 |

a_gen=√(3/2)=**1.2247**, b=**0.9186**, proved radius **ε<0.3849**.

| ε | 0.01 | 0.05 | 0.10 | 0.15 | 0.20 |
|---|---|---|---|---|---|
| generator bound/ε | 1.242 | 1.321 | 1.450 | 1.627 | 1.883 |

Simple statement: **for ε≤0.2 the generator distance is ≤1.89ε**; the constant as ε→0 is √(3/2).

## 5f.2 D₄ [A-cert]

Representatives: {e: ∅, b: b, (BA), a: a, (abA), a²: AA, a³: aaa, (AB)}. All 64 identities explicitly reconstructed and verified. At most 4 conjugates, and only 5 pairs need 4.

c(g,h) (row g, column h; order e, b, BA, a, abA, AA, aaa, AB):

| g \ h | e | b | BA | a | abA | AA | aaa | AB | a_g |
|---|---|---|---|---|---|---|---|---|---|
| e | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| **b** | 0 | 1 | 1 | 1 | 1 | 2 | 2 | 2 | **1.414** |
| BA | 0 | 2 | 1 | 1 | 1 | 3 | 2 | 4 | 2.121 |
| **a** | 0 | 1 | 1 | 1 | 4 | 1 | 1 | 1 | **1.658** |
| abA | 0 | 4 | 2 | 1 | 1 | 3 | 3 | 4 | 2.646 |
| AA | 0 | 3 | 2 | 1 | 2 | 1 | 0 | 3 | 1.871 |
| aaa | 0 | 2 | 2 | 1 | 2 | 0 | 2 | 3 | 1.803 |
| AB | 0 | 1 | 1 | 4 | 3 | 2 | 2 | 1 | 2.121 |

a_gen=max(1.658, 1.414)=**1.658**, a_max=2.646(=√7), b=**1.7043**, proved radius **ε<0.2074**.

| ε | 0.01 | 0.05 | 0.10 | 0.15 | 0.20 |
|---|---|---|---|---|---|
| generator bound/ε | 1.719 | 2.037 | 2.722 | 4.252 | 13.50 |
| all-g bound/ε | 2.707 | 3.025 | 3.709 | 5.239 | — |

Simple statement: **for ε≤0.05 the generator distance is ≤2.04ε, for ε≤0.1 it is ≤2.72ε.** The constant as ε→0 is 1.658 (generators) and 2.646 (all g). (If the radius is prioritized, there is a combination with b=1.667 and radius 0.2120, but its a_gen=1.732 is worse.)

## 5f.3 S₃ update (up to 4 conjugates allowed)

Searching again in the same way with up to 4 conjugates gives slightly better representatives than 5e: {e, a, b, BA, **B**, ba}. a_gen=**1.354** (row a; row b gives 1.000), a_max=2.273, b=**1.2914**, radius **0.2738** (5e: 1.414, 1.309, 0.2701).

| ε | 0.01 | 0.05 | 0.10 | 0.15 | 0.20 |
|---|---|---|---|---|---|
| generator bound/ε (5f) | 1.389 | 1.557 | 1.866 | 2.379 | 3.379 |
| generator bound/ε (5e) | 1.450 | 1.623 | 1.944 | 2.482 | 3.551 |

## 5f.4 Comparison of the three groups

| Group | Order | a_gen (ε→0 constant) | b | proved radius | bound/ε at ε=0.1 | d=1 ghost level D\* (reference) | radius vs. D\* |
|---|---|---|---|---|---|---|---|
| C₂×C₂ | 4 | **1.225** | 0.919 | **0.385** | **1.45** | 1.732 | 4.5× |
| S₃ | 6 | 1.354 | 1.291 | 0.274 | 1.87 | 0.765 (jump) | 2.8× |
| D₄ | 8 | 1.658 | 1.704 | 0.207 | 2.72 | 1.176 (by formula) | 5.7× |

- The constant and the radius get worse as the order and the relator length (a⁴ in D₄) grow. On the certificate side, the factors are that the maximum of c(g,h) rises to 4 and that the RMS grows.
- The "d=1 ghost level" is a reference value computed from the formulas of Theorems 4/5 (S₃ 0.7654, C₂×C₂ √3=1.7321, D₄: single relation c=(1,2,−2), ‖c‖₁=5, τ\*=2π/5, D\*=2 sin(π/5)=1.1756). **Only for S₃ is the jump a confirmed upper bound of the radius**; C₂×C₂ has no jump even with the ghost (§4). Whether D₄ has a jump has not been computed, so this column is a yardstick for comparison, not an upper bound of the stability radius. The D₄ value was not re-confirmed numerically this time.

## 5f.5 Numerical check [N] (`code/check_rms_general.py`)

For each group the certificate is computed anew and the generators U_a, U_b are perturbed near the exact representation (random and rank-1, ε<0.98·radius). Checked: δ₁(g)≤a_g ε, δ̄≤bε, the step1=δ₁(g) identity, η≤√2δ̄, r≤η/(1−η), ‖S‖_F≤r², the per-g final ‖u−π‖≤δ₁(g)+Φ, the generator / all-g bounds, and exact representability of J\*ρJ (<1e-8). **0 violations for all three groups.**

| Group | Representation (trials) | max observed generator dist/ε | Adversarial search (<20 restarts) |
|---|---|---|---|
| C₂×C₂ | d=1 (37), d=2 (21), d=3 (7) | 0.50 / 0.64 / 0.60 | d=1: **0.500**, d=2: **0.707** (ε=0.05, 0.15) |
| D₄ | std d=2 (8), d=1 (15), 1⊕std, sign⊕std, 1-dim⊕ (1–5) | 0.58 / 0.50 / 0.44 / 0.54 / 0.51 | std d=2: **0.746** (ε=0.05), **0.759** (ε=0.15) |
| S₃ (new representatives) | std d=2 (13) | 0.61 | std d=2: 0.766 (ε=0.05), 0.772 (ε=0.15) |

(For D₄ the d=3 representations are caught by the ε filter, so the number of trials is small.)

**Note on interpretation.** The adversarial-search values are distances to a particular π, hence **upper bounds** of the true distance. They are therefore not lower bounds of the local constant. (They are not used as lower bounds, to avoid the same type of logical error as the "C₂×C₂ d=2 global constant ≥0.7423" of original §6-1.) The values serve as a consistency check: the proved bound does not contradict the observed distance and agrees with it within a factor of roughly 2–3.

## 5f.6 Remaining tasks

- **[Open]** The **true local constant K** (lower bound) of C₂×C₂ and D₄ has not been computed. For S₃ there is K(std)=0.587 (§5), so a 2.4× gap can be stated, but the two other groups need the corresponding `local_constants` computation (linearized SOCP). Until then, no "proved constant vs. lower bound" gap is claimed for these two groups.
- **[Open]** D₄ has a large constant because the maximum of c(g,h) is 4. It might be reduced by extending the conjugate length to |v|≤4, or by a weighted certificate that keeps the relator defects separate (ε_a⁴, ε_b², ε_{(ab)²}). The five pairs with 4 conjugates are the main cause of a_max=2.646 and of the radius 0.207.
- **[Open]** The η<1/2 limit of the radius (the Weyl gap of P): can it be extended by a sinΘ-type argument for all three groups?
- Independent re-check of the proofs of 5d.3 and 5e.2 (not done).

## Files

| File | Content |
|---|---|
| `code/rms_cert_general.py` | general RMS-certificate search for two-generator groups (S3, C2xC2, D4). `python3 rms_cert_general.py D4 4` (argument 4: maximal number of conjugates) |
| `code/check_rms_general.py` | numerical check of the theorem chain based on the above certificates, and adversarial search. `python3 check_rms_general.py D4 8` (argument: number of adversarial restarts; about 1 min per group) |
