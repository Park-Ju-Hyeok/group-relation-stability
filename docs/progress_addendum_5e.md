# Addendum (2026-12-18): §5e — Mean-square (RMS) version of the theorem and a further improvement of the S₃ constant [A] + [N]

This section continues `progress_addendum_5d` (Theorem 1″). After 5d the bottlenecks were **L=3** (the triangle inequality applied to the worst pair) and the **radius 1/12**. Both turned out to have the same cause: the proof used the **worst-pair defect δ=max**, which it does not actually need.

## 5e.1 Observation

In the proof of Theorem 1″, δ is used in only two places.

1. η=‖P−P₀‖_F ≤ √2·avg_g‖ρ(g)T−Tu(g)‖_F (5d.3 (a))
2. ‖J\*(ρ(g)T−Tu(g))‖_F ≤ ‖ρ(g)T−Tu(g)‖_F (5d.3 (e)-2)

Moreover, ‖ρ(g)T−Tu(g)‖_F satisfies the **exact identity**

 δ₁(g)² := ‖ρ(g)T−Tu(g)‖_F² = (1/N) Σ_{h∈G} ‖u(g)u(h)−u(gh)‖_F²

(put y=gh; the block difference of §5b, improvement 1, is u(gh)−u(g)u(h)). So all that is needed is the **mean square** over h and the **mean** over g. If many pairs have h=e or g=e, or have 0–1 conjugates, the quantity is much smaller than in the worst case.

## 5e.2 Theorem (Theorem 1‴)

Let u:G→U(d) with u(e)=I. Define δ₁(g) as above and δ̄:=(1/N)Σ_g δ₁(g). If η:=√2·δ̄ <1/2, then there is an exact representation π of the same dimension d such that for **every g**

 ‖u(g)−π(g)‖_F ≤ δ₁(g) + Φ(η), Φ(η) := x(φ(x)+γ(x)), x = (η/(1−η))²,

φ(x)=((1−x)^{-1/2}−1)/x, γ(x)=1/(1+√(1−x)).

**Proof.** Same as 5d.3; only the two places where δ is used change.
- (a′) η ≤ avg_g ‖ρ(g)P₀ρ(g)\*−P₀‖_F ≤ √2·avg_g ‖ρ(g)T−Tu(g)‖_F = √2·δ̄. (Apply the inequality ‖AA\*−BB\*‖ ≤ √2‖A−B‖ of 5d.3 (a) for each g and average.)
- (e′) In 5d.3 (e)-2, for each g, ‖J\*(ρ(g)T−Tu(g))‖ ≤ δ₁(g).

Steps (b), (c), (d), (e)-1, (e)-3 do not depend on δ and depend only on η. Summing gives δ₁(g)+Φ(η). □

Theorem 1″ is the special case δ₁(g)≤δ, δ̄≤δ. (This form is closer to the averaged hypothesis of Gowers–Hatami while keeping dimension preservation and the per-g bound. The relation to prior work has not been checked yet.)

## 5e.3 S₃ certificate [A-cert] (`code/s3_rms_certificate.py`)

c(g,h):=an upper bound of ‖u(g)u(h)−u(gh)‖_F/ε = the number of relator conjugates when w_g w_h w_{gh}⁻¹ is written as a product of relator conjugates. (ε=max(‖U_a²−I‖, ‖U_b³−I‖, ‖(U_aU_b)²−I‖)_F; conjugation and inversion preserve the norm, and ‖X₁…X_k−I‖ ≤ Σ‖X_i−I‖.)

The representative words were searched again with the **RMS objective** (minimize max_g √(mean_h c²)), exhaustively over length ≤4 among combinations certifiable with ≤3 conjugates. The optimal representatives:

 {e: ∅, a: a, b: b, (0 2 1): BA, b²: bb, (2 1 0): AB} (all 36 identities were explicitly reconstructed as products and re-checked by free reduction)

Table of c(g,h) (row g, column h; element order e, (021), a, b, b², (210)):

| g \ h | e | (021) | a | b | b² | (210) | a_g=√mean c² |
|---|---|---|---|---|---|---|---|
| e | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| (021) | 0 | 1 | 1 | 3 | 2 | 2 | 1.780 |
| **a** | 0 | 2 | 1 | 1 | 2 | 1 | **1.354** |
| **b** | 0 | 1 | 1 | 0 | 1 | 3 | **1.414** |
| b² | 0 | 2 | 2 | 1 | 1 | 2 | 1.528 |
| (210) | 0 | 3 | 2 | 1 | 2 | 1 | 1.780 |

Hence δ₁(g) ≤ a_g·ε and δ̄ ≤ b·ε with b = mean a_g = **1.3091**. (The maximal conjugate count is still 3, but the worst pairs enter the mean square only once or twice instead of always costing 3. The previous L=3 effectively corresponded to a_max=3.)

## 5e.4 S₃ result (in terms of the generators a, b) [A]

η = √2·b·ε = **1.8514 ε**. It suffices that η<1/2, so the **proved radius is ε<0.2701**. For the generators,

 ‖U_a−π(a)‖_F ≤ 1.354ε + Φ(η), ‖U_b−π(b)‖_F ≤ **1.414ε** + Φ(η).

| ε | 0.01 | 0.05 | 1/12 | 0.10 | 0.15 | 0.20 | 0.25 |
|---|---|---|---|---|---|---|---|
| generator bound/ε | 1.45 | 1.62 | 1.82 | 1.94 | 2.48 | 3.55 | 7.27 |
| all-g bound/ε | 1.82 | 1.99 | 2.19 | 2.31 | 2.85 | 3.92 | 7.63 |

Simple statement: **ε ≤ 0.1 ⇒ generator distance ≤ 1.95ε; ε ≤ 0.15 ⇒ ≤ 2.5ε.** As ε→0 the constant is √2 (generators) / 1.78 (all g).

| Item | draft | 5b (L=4) | 5c | 5d (1″, L=3) | **5e (1‴, RMS)** |
|---|---|---|---|---|---|
| proved radius | 1/64 | 1/16 | 1/12 | 1/12 | **0.2701** |
| constant at the radius | — | — | — | 7.5 (ε=1/12) | **7.3** (ε=0.25) / 1.82 (ε=1/12) |
| constant as ε→0 | 92 | 20 | 15 | 3 | **1.414** |
| radius vs. jump 0.7654 | 49× | 12× | 9× | 9× | **about 2.8×** |
| ε→0 constant vs. lower bound 0.587 | 157× | 43× | 32× | 5.1× | **2.4×** |

(The "draft/5b/5c" entries of the constant row follow the original notation; the 7.5 of 5d is 3ε(1+18ε) at ε≤1/12.)

## 5e.5 Numerical check [N] (`code/check_s3_rms_theorem.py`)

- For the S₃ representations std, perm (d=3), triv⊕sign and triv⊕std, the **generators U_a, U_b** were perturbed near the exact representation (random and rank-1 perturbations, ε≤0.26) and u(g) was built as the value of the representative word. 60 trials each.
- Inequalities checked: δ₁(g)≤a_g ε, δ̄≤bε, step1=exact identity for δ₁(g), η≤√2δ̄, r≤η/(1−η), ‖S‖_F≤r², the final ‖u−π‖≤δ₁(g)+Φ(η) (generators and all g), and exact representability of J\*ρJ (<1e-8). **0 violations.**
- Maximal observed generator dist/ε: random 0.47–0.62, all g 0.76–0.78.
- Adversarial search on S₃ std (Nelder–Mead, 20 restarts, size fixed to ε=0.05 or 0.2 by bisection): maximal generator dist/ε **0.668 (ε=0.05)**, **0.674 (ε=0.2)**. The proved bounds are 1.62 and 3.55. These values are distances to a particular π, hence upper bounds of the true distance, and do not contradict K≥0.587.
- This check is a counterexample search, not a proof.

## 5e.6 Remaining gaps and next steps

- **Constant** (ε→0): proved 1.414 vs. lower bound 0.587 (observed adversarial 0.67). Two main factors remain. (i) The first-order term δ₁(g) comes from ‖J\*(ρT−Tu)‖≤δ₁ in 5d.3 (e)-2 (whether it is close to equality is unchecked). (ii) The certificate c(g,h) does not distinguish the defects of the individual relators and sums them under one maximum ε. For (ii), keeping the three relator defects ε₁,ε₂,ε₃ separate (a vector c_i(g,h) of conjugate counts per relator) may reduce the constant further. Since the numerical maximizer has all three defects equal (1:1:1), the gain may be limited.
- **Radius**: 0.2701 from the η<1/2 limit. This limit comes from the Weyl gap (μ≤‖E‖_op≤η). It may be extendable by a sinΘ argument using the eigenvalue distribution of P. About 2.8× remains up to the jump 0.7654.
- **Generalizing the certificate**: search representative words for C₂×C₂, D₄, A₄ with the same RMS objective.
- **[Open]** The proofs of 5d.3 and 5e.2 have not been independently checked. A line-by-line re-check is recommended, in particular of the (I−P)⁻¹ argument in (b), the identity J\*ρR=0 in (d), and the per-g application in (a′).

## 6″ Updated list of corrections to the original text

- Replace the S₃ result by: **for ε<0.27, generator distance ≤ (√2 ε + Φ(1.851ε)); for ε≤0.1, ≤1.95ε.** Use the values of this section instead of the 7.5ε / radius 1/12 of 5d.
- State Theorem 1 in the form of 5e.2 (δ₁(g), δ̄), and replace L of Theorem 2 (product structure of the representative words) by the S₃ table (5e.3). For general groups, describe the procedure of computing the RMS of ‖u(g)u(h)−u(gh)‖ by a certificate.

## Files

| File | Content |
|---|---|
| `code/s3_rms_certificate.py` | search of representative words under the RMS objective, explicit reconstruction and verification of the 36 identities, prints a_g and b |
| `code/check_s3_rms_theorem.py` | numerical check of the S₃ chain of 5e.2 + adversarial search in terms of the generators (about 2 min) |
| `code/check_theorem1_v2.py` | (modified) π added to the return value |
