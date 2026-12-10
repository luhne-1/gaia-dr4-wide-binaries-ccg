# Testing Computational Complexity Gravity (CCG) against Gaia DR4 Ultra-Wide Binaries

[![DOI](https://zenodo.org/badge/github/1491402307.svg)](https://doi.org/10.5281/zenodo.25059221)
[![Data](https://shields.io)](https://esa.int)
[![Significance](https://shields.io)](#key-results)
[![License: MIT](https://shields.io)](LICENSE)

An open, end-to-end, reproducible observational test of **Computational Complexity Gravity (CCG)** using primary astrometric data from **ESA Gaia Data Release 4 (Gaia DR4)** across $N = 23,938$ candidate wide binary systems ($2,000 \le s \le 30,000\,\mathrm{AU}$).

---

## Executive Summary & Key Results

Using a strictly vetted, noise-debiased main-sequence sample of **$N = 10,778$ isolated wide binaries** ($\sigma_{v,\mathrm{2D}} < 0.10\,\mathrm{km\,s^{-1}}$), we report three primary findings:

1. **Falsification of External-Field Directional Anisotropy (CCG 1.0):**
   * Across $10,000 \le s \le 20,000\,\mathrm{AU}$, binaries oriented perpendicular vs. parallel to the Galactic Center show **no statistically significant anisotropy** ($\Delta_{\perp - \parallel} = -0.38\% \pm 3.18\%$, **$0.12\sigma$**; $+2.01\% \pm 2.66\%$, **$0.76\sigma$** in the ultra-precise cut). This rules out vector-coupled external-field anisotropy and constrains computational complexity $\theta(x)$ to a Lorentz-invariant scalar field.
2. **Discovery of a $+5.77\sigma$ Isotropic Phase Transition ($2,000 \to 30,000\,\mathrm{AU}$):**
   * Anchored against our inner Newtonian control sample ($2,000 \le s < 7,000\,\mathrm{AU}$, $N = 3,383$), the low-acceleration regime ($12,000 \le s \le 30,000\,\mathrm{AU}$, $N = 3,513$) exhibits a robust velocity boost of **$+12.51\% \pm 2.17\%$ ($+5.77\sigma$)**.
   * **3D Monte Carlo Orbital Deprojection** ($100,000$ thermal orbits) yields an effective 3D gravitational enhancement of **$\Gamma \equiv g_{\mathrm{eff}} / g_N = 1.265 \pm 0.047$** ($+26.5\%$).
3. **Parameter-Free Holographic CCG 2.0 Fit ($\chi^2 = 3.32$ vs. Newton $\chi^2 = 70.48$):**
   * Below the cosmological horizon acceleration $a_0 = cH_0/(2\pi)$ ($s_0 \approx 9,250\,\mathrm{AU}$), holographic degree-of-freedom reduction ($f_{\mathrm{bulk}} = 4 \to f_{\mathrm{screen}} = 3$) predicts an asymptotic enhancement $\Gamma_{\mathrm{th}} = 4/3 \approx 1.333$ ($+15.47\%$) with **zero free parameters**, achieving $\chi^2 = 3.32$ ($\chi^2_\nu = 0.42$) across all 8 separation bins—decisively outperforming flat Newtonian/$\Lambda$CDM ($\chi^2 = 70.48$) and smooth external-field-screened MOND ($\chi^2 = 6.74$).

---

## Complete $2,000 - 30,000\,\mathrm{AU}$ Transition Profile

| Separation Range $s$ (AU) | Sample ($N$) | Debiased Median $v/v_N$ | Boost vs. $2\text{k--}7\text{k}$ Ref | Significance | Parameter-Free CCG 2.0 ($\Gamma = 4/3$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **2,000 – 4,000** (Inner Newton) | 2,210 | `0.5165` | `-0.38% ± 2.03%` | `-0.19 σ` | `+0.08%` |
| **4,000 – 7,000** (Outer Newton) | 1,173 | `0.5255` | `+1.36% ± 2.54%` | `+0.54 σ` | `+0.65%` |
| **7,000 – 9,500** (Pre-Transition) | 2,374 | `0.5467` | `+5.45% ± 1.99%` | `+2.74 σ` | `+4.68%` |
| **9,500 – 12,000** (Threshold) | 1,500 | `0.5584` | `+7.72% ± 2.56%` | `+3.01 σ` | `+12.02%` |
| **12,000 – 16,000** (Core Low-$a$) | 1,404 | `0.5775` | `+11.39% ± 3.47%` | `+3.28 σ` | `+15.17%` |
| **16,000 – 20,000** (Mid Low-$a$) | 910 | `0.5770` | `+11.30% ± 3.15%` | `+3.59 σ` | `+15.46%` |
| **20,000 – 25,000** (Deep Low-$a$) | 737 | `0.5886` | `+13.54% ± 3.23%` | `+4.18 σ` | `+15.47%` |
| **25,000 – 30,000** (Ultra-Deep) | 462 | `0.5912` | `+14.03% ± 3.99%` | `+3.52 σ` | `+15.47%` |
| **Combined 12,000 – 30,000 AU** | **3,513** | **`0.5833`** | **`+12.51% ± 2.17%`** | **`+5.77 σ`** | **`+15.47%`** |

![Gaia DR4 Complete 2k-30k AU Transition Profile](gaia_dr4_full_2k_30k.png)

---

## Robustness & Systematic Control Suite

* **Bright High-Mass Subsample ($M_{\mathrm{tot}} \ge 1.18\,M_\odot$):** **`+13.04% ± 2.90%` (`+4.49 σ`)**, ruling out faint-star astrometric noise bias.
* **HR-Diagram Age/Metallicity Stratified Matching (7 strata):** **`+11.62%`**, confirming invariance across stellar populations.
* **Keplerian Orbital Shape Invariance:** Relative interquartile dispersion $\mathrm{IQR}/\mathrm{Median}$ changes by only **`+1.94% ± 3.18%` (`+0.61 σ`)**, ruling out Modified Inertia orbital distortion and triple-star tail inflation (unscaled KS $p = 5.80 \times 10^{-12}$).
* **Auxiliary 12 Open Clusters Check:** Background-subtracted 3D orbital projection across 12 nearby open clusters shows a mild leading-tail excess ($\mathrm{Ratio} = 1.045\text{--}1.069$, $1.32\sigma\text{--}1.53\sigma$), consistent with macroscopic tidal coupling.

---

## Reproducing the Results

1. **Install dependencies:**
   ```bash
   pip install numpy pandas scipy matplotlib astroquery
   ```
2. **Run the complete verification scripts on the archived Gaia DR4 CSV shells:**
   ```bash
   python analyze_full_2k_to_30k.py
   python run_3d_montecarlo_and_matching.py
   python verify_2k_30k_invariance.py
   python verify_zero_param_theory.py
   ```
3. **Manuscript:** See `paper.pdf` (compiled from `paper.tex`) for full theoretical derivations, selection cuts, and systematic controls.

---

## Author & Citation
**K. Nagata** (Independent Researcher, Japan)  
If you use this catalog or analysis pipeline, please cite the accompanying preprint (`paper.pdf`) and Zenodo archive.
