# CCG 2.0 Paper I: Testing Computational Complexity Gravity against Gaia DR4 Ultra-Wide Binaries [v1.3.0]

Official reproducibility repository for Paper I (v1.3.0) (K. Nagata, January 2027).
Official Zenodo Concept DOI: 10.5281/zenodo.25059221

## Overview & Key Empirical Findings

This repository archives the astrometric pipeline and statistical audit scripts testing bounded scalar Computational Complexity Gravity 2.0 (CCG 2.0) against isolated Gaia DR4 ultra-wide binary stars.
- **Sample Construction:** Cross-matched Gaia DR4 astrometric slices yielding 78,934 unique candidate pairs, reduced via strict isolation and main-sequence ridge cuts to $N = 12,179$ vetted isolated binaries ($2,000 \le s \le 30,000\;\mathrm{AU}$).
- **Isotropic Phase Transition ($\Gamma_{\mathrm{th}} = 4/3$):** Across the low-acceleration regime ($12\text{--}30\;\mathrm{kAU}$ vs. $2\text{--}7\;\mathrm{kAU}$), orbital velocities exhibit an isotropic boost of $+12.57\% \pm 1.93\%$ ($+6.50\sigma$; anisotropy $\Delta_{\perp-\parallel} = -0.38\% \pm 3.18\%$). Among parameter-free ($k=0$) models, the exact holographic transition law $\mu(z) = (3+4z)/[4(1+z)]$ achieves $\chi^2 = 10.56$ ($p = 0.23$), decisively outperforming Pure Newton ($\chi^2 = 90.04$), Standard MOND with Milky Way external-field effect $g_{\mathrm{ext}} = 1.8\,a_0$ ($\chi^2 = 68.47$), and Unscreened MOND ($\chi^2 = 1162.97$).
- **Same-Volume Distance Control ($50\text{--}150\;\mathrm{pc}$):** Within a volume-limited shell ($N = 4,567$ total; $N_{\mathrm{low}} = 629$), the velocity boost persists at $+9.84\% \pm 3.86\%$ ($+2.55\sigma$, KS $p = 0.268$), achieving $\chi^2 = 8.74$ compared to $22.65$ for Pure Newton, $20.83$ for Standard MOND w/ EFE, and $334.31$ for Unscreened MOND.
- **Direct Gaia DR4 Epoch-Level NSS, IPD, and RV Time-Series Audit [New in v1.3.0]:** Cross-matching all $26,484$ unique stars against the full Gaia DR4 Non-Single-Star tables (`nss_two_body_orbit`, `nss_acceleration_astro`, `nss_non_linear_spectro`, `nss_multiple_orbits`, `nss_multiplicity`, `nss_resolved_pair`, `nss_vim_fl`), double-lined spectroscopic binary flags (`rv_assumed_sb2`), 66-month RV time-series goodness-of-fit (`rv_renormalised_gof < 4.0`), astrometric excess noise ($< 0.5\;\mathrm{mas}$, $\mathrm{RUWE} < 1.15$), and IPD multi-peak/harmonic distortion cuts isolates $N = 4,232$ ultra-pure single-star pairs ($N_{\mathrm{low}} = 1,519$). Removing residual multiples brings the low-acceleration median boost onto the zero-parameter CCG 2.0 curve at $+9.21\% \pm 3.90\%$ ($2.36\sigma$), yielding $\chi^2 = 2.36$ ($k=0$) vs. $22.07$ for Pure Newton, $16.75$ for Standard MOND w/ EFE, and $2.91$ for one-parameter phenomenological screened MOND ($k=1$). Quantile shift audits confirm a uniform global shift ($50\mathrm{th}$ percentile $+9.21\% \pm 3.96\%$, $90\mathrm{th}$ percentile $+13.17\% \pm 3.52\%$) with no high-velocity triple-star tail, reducing the two-sample KS distance by $35.5\%$ ($D = 0.1197 \to 0.0772$).
- **Systematic & Forward-Modeling Audits:** Full velocity-distribution shape audits (PDF/CDF) and 3D Kepler forward modeling reject unresolved hierarchical triples ($f_{\mathrm{triple}} = 11.5\%$) by $\Delta\ln\mathcal{L} = +106.84$, free orbital eccentricity power laws $f(e) \propto e^\alpha$ ($k=1$) by $\Delta\ln\mathcal{L} = +141.85$, and joint $(\alpha, f_{\mathrm{triple}})$ fits ($k=2$) by $\Delta\ln\mathcal{L} = +67.21$. Photometric metallicity ($\Delta M_G$), Galactic kinematic age ($V_{\mathrm{tan}}$), 3D radial velocity (RV), and parallax consistency controls confirm robustness.

## Visual Verification

![Full Sample Velocity Ratio](gaia_dr4_full_2k_30k_updated.png)
- **Figure 1:** Parameter-free ($k=0$) normalized orbital velocity boost profile across projected separations from $2,000$ to $30,000\;\mathrm{AU}$.

![Full Sample Distribution Duel](paper1_distribution_duel.png)
- **Figure 2:** Full sample ($N_{\mathrm{low}} = 4,200$) normalized velocity $\tilde{v}$ PDF and CDF shape comparison against Pure Newton, Newton + $11.5\%$ triples, and CCG 2.0.

![Same-Volume Distribution Duel](paper1_distribution_duel_50_150pc.png)
- **Figure 3:** Same-volume ($50\text{--}150\;\mathrm{pc}$, $N_{\mathrm{low}} = 629$) velocity distribution duel confirming KS agreement for CCG 2.0 ($p = 0.268$).

![Same-Volume Distance Control](gaia_dr4_same_volume_50_150pc.png)
- **Figure 4:** Same-volume ($50\text{--}150\;\mathrm{pc}$) comparison confirming distance-independent gravitational enhancement.

![DR4 Strict Multiplicity Audit Profile](gaia_dr4_exact_mu_profile_v130.png)
![DR4 Strict Multiplicity Distribution Shift](gaia_dr4_distribution_shift_v130.png)
- **Figure 5 [v1.3.0]:** Direct Gaia DR4 NSS/SB2/IPD/RV strict multiplicity audit ($N = 4,232$ ultra-pure binaries). **Top:** Parameter-free ($k=0$) boost profile achieving $\chi^2 = 2.36$ for exact CCG 2.0 $\mu(z)$ vs. $22.07$ for Pure Newton and $16.75$ for Standard MOND w/ EFE. **Bottom:** Empirical CDF and quantile shift test ($25\mathrm{th}\text{--}90\mathrm{th}$ percentiles) confirming a uniform global shift with no triple-star tail.

## Reproducibility

1. Install required packages: `pip install numpy pandas scipy matplotlib astropy astroquery`
2. Run the primary verification script: `python reproduce_paper1.py`
3. Run the v1.3.0 Gaia DR4 strict NSS/SB2/IPD/RV multiplicity and quantile shift audits (using archived `gaia_dr4_tap_audit_detail.csv` or querying ESA Gaia Archive directly via `audit_dr4_tap_full.py`):
   - `python verify_exact_mu_curve_v130.py`
   - `python verify_distribution_shift_v130.py`

## The CCG 2.0 Pentalogy

* **Paper I (*Gaia* DR4 Wide Binaries):** https://github.com/luhne-1/gaia-dr4-wide-binaries-ccg | Concept DOI: `10.5281/zenodo.25059221`
* **Paper II (JWST High-$z$ Early Galaxies):** https://github.com/luhne-1/ccg-jwst-early-universe | Concept DOI: `10.5281/zenodo.25097900`
* **Paper III (Unified SPARC Halos, KiDS-1000 & DESI DR1):** https://github.com/luhne-1/ccg-unified-sparc-halos | Concept DOI: `10.5281/zenodo.25293043`
* **Paper IV (Statistical-Mechanical & Edge-Mode Origin — This Repo):** https://github.com/luhne-1/ccg-statistical-mechanics-universality | Concept DOI: `10.5281/zenodo.25332628`
* **Paper V (Full-Sky CMB Boltzmann Verification in `CLASS`):** https://github.com/luhne-1/ccg2-cmb-boltzmann-paper5 | Concept DOI: `10.5281/zenodo.25412850`

## AI Assistance & Transparency Disclosure

This research series, including the theoretical formulations, LaTeX manuscripts, and Python/C verification pipelines, was developed through an iterative human–AI collaborative workflow using Large Language Models (LLMs). The human author conceived the core conceptual direction, guided the multi-scale verification strategy, and executed the data analysis pipelines, while AI tools assisted in mathematical derivation, CLASS Boltzmann code implementation, and manuscript drafting. All data, scripts, and reproduction pipelines are openly provided here for independent verification and exploration by the community.
