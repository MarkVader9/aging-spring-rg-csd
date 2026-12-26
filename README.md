# Generalized Aging Spring: Goldenfeld RG, Universal Bessel Crossover, and the Scheffer CSD Caveat

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB.svg)](pyproject.toml)
[![Verify Analysis & Tests](https://github.com/MarkVader9/aging-spring-rg-csd/actions/workflows/ci.yml/badge.svg)](https://github.com/MarkVader9/aging-spring-rg-csd/actions/workflows/ci.yml)

Reproducible analytical and numerical study of the generalized aging spring equation (Krisner & Troy, *DCDS* 2026), posed as a renormalization-group challenge by Steven Strogatz on December 25, 2026:

$$x'' + e^{-\varepsilon t^p} x = 0, \qquad t \ge 0,\; \varepsilon > 0,\; p > 0.$$

This repository combines **(1) a closed-form Goldenfeld RG + Lambert-W + universal Bessel crossover analysis** for arbitrary $p > 0$ with **(2) a direct dynamical and statistical refutation** of the popular claim that the aging spring is a deterministic counterpart to Scheffer et al.'s (2009) critical slowing down (CSD) and abrupt tipping.

---

## Core Results

1. **Goldenfeld Perturbative RG (Adiabatic Regime):**
   Removing secular terms via the envelope condition yields the adiabatic amplitude law $A(t) = C\,k(t)^{-1/4}$ and exact accumulated phase
   $$\Phi(t) = \frac{1}{p}\left(\frac{2}{\varepsilon}\right)^{1/p}\gamma\!\left(\frac{1}{p}, \frac{1}{2}\varepsilon t^p\right), \qquad \Phi_\infty(\varepsilon, p) = \Gamma\!\left(1 + \frac{1}{p}\right)\left(\frac{2}{\varepsilon}\right)^{1/p}.$$
2. **Exact Lambert-W Breakdown Scale $t^\ast(\varepsilon, p)$:**
   Solving the adiabatic breakdown criterion $|\dot{\omega}(t^\ast)|/\omega(t^\ast)^2 = 1$ gives exact closed-form solutions via $W_0$ ($p > 1$) and $W_{-1}$ ($0 < p < 1$, where $W_0$ captures the $t \to 0^+$ singular-slope boundary layer), strictly separating finite-time scale collision from Kneser's asymptotic non-oscillation condition $\limsup_{t\to\infty} t^2 k(t) < 1/4$.
3. **Universal Local Bessel Crossover and Phase Selection:**
   Near $t^\ast$, the quadratic exponent remainder scales as $O(1/\ln(2/\varepsilon)) \ll 1$, reducing every $p > 0$ locally to $x(t) \approx c_J J_0(z) + c_Y Y_0(z)$ with $z(t) = e^{-\frac{1}{2}\alpha(t - t^\ast)}$ and $\alpha = \varepsilon p (t^\ast)^{p-1}$. Matched asymptotics directly predict:
   * Asymptotic ballistic drift velocity $v_{\mathrm{RG-B}} = -C\sqrt{\alpha/\pi}\sin(\Phi_\infty - \phi_0 - \pi/4)$ (Krisner & Troy Theorem (ii)).
   * Phase-selection condition $\Phi_\infty - \phi_0 - \pi/4 \equiv 0 \pmod{\pi}$ for special bounded freezing states (Krisner & Troy Theorem (iii), recovering exact $J_0$ for $p = 1$).
4. **Quantitative Refutation of the Naive Scheffer (2009) Parallel:**
   Driving both the conservative aging spring $x'' + k(t)x = 0$ and the dissipative stochastic fold-bifurcation model $x'' + \gamma x' + k(t)x - \beta x^2 = \sigma\xi(t)$ with the exact same decaying stiffness $k(t) = e^{-\varepsilon t^p}$ ($p = 1.5$, $\varepsilon = 0.0025$) separates geometric curve-flattening ($\cos(\omega\Delta t) \to 1$) from genuine dissipative critical slowing down ($\mathrm{Re}(\lambda_+) \to 0^-$) and abrupt barrier escape (median $t_{\mathrm{tip}} \approx 140.59$ vs. adiabatic breakdown $t^\ast = 203.25$).

---

## Quantitative Verification (DOP853 vs. Matched RG-Bessel Theory)

| Exponent $p$ | $\varepsilon$ | $t^\ast(\varepsilon, p)$ | Local rate $\alpha$ | $\Delta t_{\mathrm{tr}}/t^\ast$ | $v_{\mathrm{num}}$ (DOP853) | $v_{\mathrm{RG-B}}$ (Theory) | Rel. Error |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.5` | `0.2500` | `2927.75` | `0.0023` | `0.148` | `-0.02513` | `-0.02640` | **5.05%** |
| `1.0` | `0.0500` | `147.56` | `0.0500` | `0.136` | `-0.12648` | `-0.12609` | **0.30%** |
| `2.0` | `0.0020` | `48.34` | `0.1933` | `0.107` | `-0.20991` | `-0.21257` | **1.27%** |

Machine-readable outputs: [`results/verification_table.csv`](results/verification_table.csv) and [`results/verification_summary.json`](results/verification_summary.json).

---

## Figures

### 1. Goldenfeld RG, Universal Bessel Crossover, and Lambert-W Scaling
![Goldenfeld RG and Bessel Crossover](figures/fig1_rg_bessel_crossover.png)

### 2. Identical Decaying Stiffness, Different Physics: Aging Spring vs. Stochastic CSD
![Aging Spring vs Stochastic CSD](figures/fig2_aging_spring_vs_csd.png)

### 3. Executive Comparison Card (Krisner & Troy vs. Scheffer et al.)
![Aging Spring vs CSD Comparison Card](figures/path1_x_comparison_card.png)

---

## Quickstart & Reproducibility

```bash
pip install -r requirements.txt
python aging_spring_rg_analysis.py
```

Run the automated numerical and analytical verification suite (covering Lambert-W exactness, Kneser non-oscillation, exact $p = 1$ Bessel $J_0$ benchmark to $< 10^{-8}$, Theorem (iii) unit-energy bounded states, and RG-Bessel velocity error bounds):

```bash
python -m unittest discover -s tests -v
```
(Also compatible with `pytest -v`.)

---

## Repository Structure

```text
aging-spring-rg-csd/
├── README.md                              # Project overview, equations, verification table, figures
├── aging_spring_rg_analysis.py            # Reproducible analytical + numerical script (CLI-ready)
├── CITATION.cff                           # GitHub native citation metadata
├── LICENSE                                # MIT License
├── pyproject.toml                         # Modern Python project configuration
├── requirements.txt                       # Core runtime dependencies
├── .gitignore                             # Clean Python/OS ignore rules
├── .github/workflows/ci.yml               # GitHub Actions CI (Python 3.11 & 3.12)
├── docs/
│   └── TECHNICAL_NOTE.md                  # Full technical note (Markdown with LaTeX math)
├── figures/
│   ├── fig1_rg_bessel_crossover.png       # 220 DPI RG/WKB + Bessel crossover + Lambert-W scaling
│   ├── fig2_aging_spring_vs_csd.png       # 220 DPI 120-run stochastic CSD vs. aging spring
│   └── path1_x_comparison_card.png        # 220 DPI comparison summary card for X / social sharing
├── results/
│   ├── verification_table.csv             # Tabulated verification metrics
│   └── verification_summary.json          # Full JSON summary of analytical + ensemble runs
├── scripts/
│   └── publish_to_github.ps1              # Interactive Windows PowerShell publish helper
└── tests/
    └── test_aging_spring.py               # Automated unittest/pytest verification suite
```

Full narrative technical note: [`docs/TECHNICAL_NOTE.md`](docs/TECHNICAL_NOTE.md).

---

## References

* Krisner, E. V., & Troy, W. C. (2026). New insights into the behavior of the classic aging spring problem. *Discrete and Continuous Dynamical Systems*, 46, 331-347. [doi:10.3934/dcds.2025102](https://doi.org/10.3934/dcds.2025102)
* Scheffer, M., Bascompte, J., Brock, W. A., Brovkin, V., Carpenter, S. R., Dakos, V., Held, H., van Nes, E. H., Rietkerk, M., & Sugihara, G. (2009). Early-warning signals for critical transitions. *Nature*, 461(7260), 53-59. [doi:10.1038/nature08227](https://doi.org/10.1038/nature08227)
* Kneser, A. (1893). Untersuchungen ueber die reellen Nullstellen der Integrale linearer Differentialgleichungen. *Mathematische Annalen*, 42, 409-435.
* Chen, L.-Y., Goldenfeld, N., & Oono, Y. (1996). Renormalization group and singular perturbations: Multiple scales, boundary layers, and reductive perturbation theory. *Physical Review E*, 54(1), 376-394.
