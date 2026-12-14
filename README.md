# Constrained Right Inverse and Spectral Gap for Ordered Double Collisions on Flat Magnetic Tori (v10.25)

[![DOI](https://zenodo.org/badge/github/1496295285.svg)](https://doi.org/10.5281/zenodo.25191636)

- **Concept DOI (all versions)**: https://doi.org/10.5281/zenodo.25191636
- **Version 10.25.0 DOI**: https://doi.org/10.5281/zenodo.25191637

Analytic research manuscript (`Laughlin-10.25.pdf` / `Laughlin-10.25.tex`) and zero-dependency exact integer/rational verification certificates for:
1. A strengthened **single-contact lower bound (S)** on arbitrary positively oriented flat magnetic tori ($\min_{\lambda \ne 0} |\lambda| \ge 10$), arbitrary magnetic twist phases $|\alpha| = |\beta| = 1$, and arbitrary excess magnetic flux $M = 2n + p$ ($p \in \mathbb{Z}_{\ge 0}$):
   $$\|A_j^* u\|^2 \ge 0.483\,\|u\|^2 + 0.039\,Q(u)$$
2. Exact range characterization and uniform spectral gap for the **ordered double-collision operator** $\mathcal{D} = R A$ ($\|\mathcal{D}\psi\|^2$ proportional to the two-pair contact integral of $|\psi(x, x, z, z, Z)|^2$):
   $$\|\mathcal{D}\psi\|^2 \ge \frac{1}{50}\,\|\psi - P_{\ker \mathcal{D}}\psi\|^2$$
   strengthened to **$0.02011166775$** with the re-collision term $\gamma$, and to **$0.02137614759$** via a second joint-square certificate (`check/angle.json`, retaining $> 9\%$ relative projection), together with exact spectral-window counting (§22, $t \ge 446$ at $E = 10$) and conditional transfer to the full plane and bi-infinite cylinders of circumference $L \ge 10$ (§23).

> **中文入口**：完整 29 页解析研究稿与源码位于 [`Laughlin-10.25/Laughlin-10.25.pdf`](Laughlin-10.25/Laughlin-10.25.pdf) 与 [`Laughlin-10.25/Laughlin-10.25.tex`](Laughlin-10.25/Laughlin-10.25.tex)，说明见 [`Laughlin-10.25/README.md`](Laughlin-10.25/README.md) 与 [`Laughlin-10.25/Sources.md`](Laughlin-10.25/Sources.md)。

---

## Relation to the Lean 4 Formalization (Separate Track)

This repository is kept **strictly separate** from our machine-checked Lean 4 repository so that verification boundaries remain completely transparent:

- **Lean 4 kernel-verified single-contact proof (square torus, half-filling $M = 2N$, all $N \ge 2$)**:
  - Repository: https://github.com/spqlife/laughlin-torus-gap-lean
  - Concept DOI: https://doi.org/10.5281/zenodo.25147273 (v8.3.0: https://doi.org/10.5281/zenodo.25147274)
- **This repository (`v10.25`, analytic manuscript + exact rational certificates)**:
  - **Not** formalized in Lean 4; does not modify the Lean project.
  - All finite matrix inequalities, polynomial expansions, and Taylor/Gaussian numerical constants are verified using **exact integer and rational arithmetic only** (Python standard library, no floating-point decisions, no numerical optimizer).
  - Continuous analytic derivations (infinite sums, Fubini/exchange justifications, periodic-image phase shifts, isometric dilation multiplicities, and four-body ball bounds; see §27 of the manuscript for priority audit points) require independent human mathematical peer review.

---

## Key Verified Constants

| Parameter / Lower Bound | Single-field (`single.json`) | First joint (`joint.json`) | Second joint (`angle.json`, §28) |
| :--- | :---: | :---: | :---: |
| Creation-mode order $I$ / four-body cutoff $L$ | $8$ / $21$ | $6$ / $16$ | $7$ / $18$ |
| Mass coefficient ($g$ or $\sigma$) | $0.483$ ($0.483256999$) | $0.0308$ ($0.030820999$) | $0.0007$ ($0.000724999$) |
| Re-collision coefficient $\gamma$ | $0.039$ ($0.03927$) | — | — |
| Cross coefficient $\chi$ | — | $1.0036$ | $1.03946$ |
| Constrained background bound $\lambda$ | — | $0.0415$ | $0.0441$ |
| Ordered double-collision bound $\lambda g$ | — | $0.0200445 > 1/50$ | $0.0213003$ |
| Strengthened bound $\lambda(g + \gamma\lambda)$ | — | **$0.02011166775$** | **$0.02137614759$** |
| Spectral window $E = 10$ coupling ($n_{(-\infty,10)}(H+tQ)=\dim\ker Q$) | — | $t \ge 474$ ($476$ for $1/50$) | $t \ge 446$ |

---

## Independent Rational Verification (~35 seconds)

All 21 files under [`Laughlin-10.25/`](Laughlin-10.25/) are preserved byte-for-byte with [`Laughlin-10.25/SHA256SUMS`](Laughlin-10.25/SHA256SUMS).

Requires only **Python 3.10+** standard library (no third-party packages):

```bash
cd Laughlin-10.25
sha256sum -c SHA256SUMS
python3 -I -B -S check/run.py
```

Expected final line: `PASS all 10.25 finite checks` (verifying 138 local blocks / 2109 pivots, 442 angular pivots, 360 three-body & 232,300 four-body independent polynomial expansions, and exact fraction-free positive-definiteness of `single.json`, `joint.json`, and `angle.json`).

---

## Repository Layout

- [`Laughlin-10.25/Laughlin-10.25.pdf`](Laughlin-10.25/Laughlin-10.25.pdf) — 29-page analytic research manuscript (Chinese)
- [`Laughlin-10.25/Laughlin-10.25.tex`](Laughlin-10.25/Laughlin-10.25.tex) — Full LaTeX source of the manuscript
- [`Laughlin-10.25/README.md`](Laughlin-10.25/README.md) & [`Laughlin-10.25/Sources.md`](Laughlin-10.25/Sources.md) — Reading guide and provenance notes (note: internal draft nicknames listed in §25 / `Sources.md` denote earlier working notes)
- [`Laughlin-10.25/base/`](Laughlin-10.25/base/) — Insertion-side exact certificate (`complete.json`) and pure-stdlib verifier modules
- [`Laughlin-10.25/check/`](Laughlin-10.25/check/) — Single-field & two joint-field exact certificates (`single.json`, `joint.json`, `angle.json`), verifier (`run.py`, `blocks.py`, `cross.py`), and reference output (`results.txt`)
- [`Laughlin-10.25/SHA256SUMS`](Laughlin-10.25/SHA256SUMS) — SHA-256 manifest for all 21 shipped files

---

## License

- Verification scripts and certificate data: **Apache License 2.0** (see [`LICENSE`](LICENSE)).
- Research manuscript (`Laughlin-10.25.pdf`, `Laughlin-10.25.tex`, and notes): **CC-BY-4.0**.