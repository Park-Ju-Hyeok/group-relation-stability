# Frobenius Stability of Group Relations: Addenda 5e–5g (RMS and Averaged-Conjugate Certificates)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25388326.svg)](https://doi.org/10.5281/zenodo.25388326)

**Author:** Park JuHyeok ([ORCID 0009-0003-7180-273X](https://orcid.org/0009-0003-7180-273X))  
**Status:** working notes (AI-assisted, not peer reviewed) · 2026-12-18  
**Paper:** [`paper/main.pdf`](paper/main.pdf) (source: [`paper/main.tex`](paper/main.tex))  
**Notes:** [`docs/progress_addendum_5e.md`](docs/progress_addendum_5e.md) · [`5f`](docs/progress_addendum_5f.md) · [`5g`](docs/progress_addendum_5g.md)

## Abstract

These notes continue the main paper repository `group-relation-stability`. Theorem 1 (the corrective construction) is rewritten with the **mean-square (RMS) defect** in place of the **worst-pair defect δ=max**, and the constants and radii are reduced by **representative-word certificates**, where c(g,h) is the number of relator conjugates needed to write w_g w_h w_{gh}⁻¹.

## Summary

| Section | Content | Status |
|---|---|---|
| 5e | Theorem 1‴ (RMS version): `‖u(g)−π(g)‖_F ≤ δ₁(g)+Φ(η)`, η=√2·δ̄<1/2. S₃ certificate: generator constant √2, radius 0.2701 | proof [A] (not independently checked), numerics [N] |
| 5f | The same theorem applied to C₂×C₂ and D₄. Per-group certificate tables. Radii 0.385 / 0.207, bound/ε = 1.45 / 2.72 at ε=0.1 | certificates [A-cert], checks [N] |
| 5g | First-order constant replaced by the average conjugate count λ_g (Theorem 1⁗). Radii 0.569 / 0.410 / 0.320 (C₂×C₂ / S₃ / D₄) | **no proof [Open]**, certificate numbers [A-cert] |

## Proof status — read this first

| Tag | Meaning |
|---|---|
| **[A]** | an analytic proof is written in the note; it has received no machine verification or independent check |
| **[A-cert]** | the identity w_g w_h w_{gh}⁻¹ of a representative word was explicitly reconstructed as a product of relator conjugates and re-checked by free reduction (`code/`) |
| **[N]** | floating-point numerical experiment. An adversarial-search value is the distance to a particular π, hence an **upper bound** of the true distance |
| **[Open]** | not established |

**Caution (5g).** The inequality of Theorem 1⁗ has **no proof in this repository.** The numbers in `docs/progress_addendum_5g.md` come from inserting certificate values into this formula; they are not a proof check. The improved constants and radii of 5g must therefore be read as "values under an assumption"; the provable results are those up to 5e/5f (Theorem 1‴).

## Reproduction status

Every script was run with Python 3.12.3, NumPy 2.5.4, SciPy 1.18.1, each with the same command line as in `run_all.sh`; all exit codes are 0. Logs are in `logs/`. The certificate searches (`rms_cert_*`, `s3_rms_certificate`) take about 1.5 min, and the numerical checks and adversarial searches about 5 min together. `run_all.sh` itself was **not** executed in one go from start to finish (the same commands were run individually). The numbers in the notes were compared by hand with the logs:

| Item | Value in notes | Log |
|---|---|---|
| 5e S3 certificate a_a, a_b, b | 1.354, 1.414, 1.3091 | agrees |
| 5f certificates (C₂×C₂ / S₃ / D₄) a_gen, b, radius | 1.2247/0.9186/0.3849, 1.3540/1.2914/0.2738, 1.6583/1.7043/0.2074 | agrees |
| 5g λ_gen, radius | 1.000/0.5685, 1.000/0.4099, 1.250/0.3198 | agrees |
| 5e.5 S3 adversarial search (ε=0.05, 0.2) | 0.668, 0.674 | 0.6683, 0.6740 |
| 5f.5 number of violations | 0 for all three groups | 0 |
| 5f.5 adversarial search (ε=0.05, 0.15) | C₂×C₂ d=2 0.707, D₄ 0.746/0.759, S₃ 0.766/0.772 | 0.7071/0.7073, 0.7460/0.7594, 0.7661/0.7721 |

The random and adversarial searches use fixed seeds and depend on the SciPy optimizer, so the last digits may differ between versions. The table was compared by hand; there is no automatic comparison script. The console messages of the scripts were translated into English for this release (v0.1.0); the numerical output of every script is identical to that of the earlier Korean-language logs.

**Limitations.** The `check_*` scripts only check the chain of the theorem of 5e/5f (Theorem 1‴). The script performing the a-posteriori λ̂_g check of 5g.3 (400 perturbations, 0 violations) is not among the material, so that check is not reproduced. The 5g bound itself has no proof.

**One modification of the uploaded copy.** The uploaded `check_theorem1_v2.py` lacked `pi` in its returned dict, so `check_s3_rms_theorem.py` and `check_rms_general.py` stopped with `KeyError: 'pi'`. This corresponds to the change that note 5e describes as "(modified) π added to the return value"; only one item `pi=pi` was added to the return value of `chain()` (line 74). No other logic was changed.

## Repository layout

```
paper/main.tex                    LaTeX source of the paper (English)
paper/main.pdf                    compiled paper
index.html                        citation meta tags and PDF link
docs/progress_addendum_5e.md      5e: RMS theorem (Theorem 1‴), S3 certificate
docs/progress_addendum_5f.md      5f: C2xC2 and D4 certificates, comparison of three groups
docs/progress_addendum_5g.md      5g: λ_g bound (Theorem 1⁗), certificate re-search
code/rms_cert_general.py          RMS-certificate search for two-generator groups (S3, C2xC2, D4) (5f)
code/rms_cert_v2.py               λ_g bound, radius bisection, re-search (5g); imports rms_cert_general.py
code/s3_rms_certificate.py        S3 RMS representative search, reconstruction of 36 identities (5e)
code/check_theorem1_v2.py         numerical check module for the theorem chain (chain function, pi return added); runs standalone
code/check_s3_rms_theorem.py      S3 RMS theorem check + adversarial search (5e.5)
code/check_rms_general.py         theorem-chain check for the three groups + adversarial search (5f.5, part of 5g.3)
logs/                             run logs and environment
run_all.sh                        re-run all of the above scripts
requirements.txt                  numpy, scipy
CHECKSUMS.sha256                  SHA-256 digests of notes and code
```

## Not included

- The script for the a-posteriori λ̂_g check of 5g.3 (random and rank-1 perturbations, 400 runs)
- The main text (5d and earlier, `check_theorem1_chain.py`, etc.) is in the `group-relation-stability` repository and not here. References such as "5d" or "original §6" in the notes point there.

## Reproduce

```bash
pip install -r requirements.txt
bash run_all.sh          # logs are written to logs/
# build the paper
cd paper && latexmk -pdf main.tex && cd ..
# one at a time
cd code
python3 rms_cert_general.py D4 4   # argument 4: maximal number of conjugates
python3 rms_cert_v2.py S3          # S3 | C2xC2 | D4
python3 check_rms_general.py D4 8  # argument 8: number of adversarial restarts (about 1 min)
```

## Open items (excerpt from the notes)

- Proof check of the 5g bound (the operator-level average, and the origin of the (1−x)^{-1/2} factor)
- Independent check of the proofs of 5d.3 and 5e.2
- Lower bounds for the true local constants of C₂×C₂ and D₄
- Relator-weighted certificates, sign-cancellation certificates, a sinΘ-type extension of the radius limit η<1/2

## Citation

See [`CITATION.cff`](CITATION.cff) (GitHub's *Cite this repository* button), or cite the archived version:

> Park JuHyeok. *Addenda 5e–5g: RMS and averaged-conjugate certificates for Frobenius stability of finite-group relations* (v0.1.0, AI-assisted working notes, not peer reviewed). Zenodo, 2026. https://doi.org/10.5281/zenodo.25388326

## AI-assistance statement

This work was produced with substantial AI assistance. The derivations, numerical experiments and code were prepared with Claude (Anthropic), and the English translation of the notes and scripts' console output was prepared with Claude as well. The author takes responsibility for the contents. The notes have **not been peer reviewed**; please re-check the proofs and numbers yourself. The numerical parts are floating-point experiments, not formal verification. Errors are possible — please open an issue if you find one.

## License

- **Code** (`code/`): MIT — see [`LICENSE`](LICENSE).
- **Paper and notes** (`paper/`, `docs/`): CC BY 4.0 — https://creativecommons.org/licenses/by/4.0/ (you may share and adapt with attribution to Park JuHyeok).

## Integrity

`CHECKSUMS.sha256` lists SHA-256 digests of the paper, the notes and the code. Verify with `sha256sum -c CHECKSUMS.sha256` (Linux/macOS) or `Get-FileHash docs\progress_addendum_5e.md -Algorithm SHA256` (PowerShell). The archived, citable version with a DOI is on Zenodo: https://doi.org/10.5281/zenodo.25388326
