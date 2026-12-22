# CCG 2.0 Paper I: Testing Computational Complexity Gravity against Gaia DR4 Ultra-Wide Binaries [v1.1.0]

Official reproducibility repository for Paper I (v1.1.0) (K. Nagata, 2026).
Official Zenodo DOI: 10.5281/zenodo.25240680

## Overview & Key Empirical Findings

This repository archives the astrometric pipeline and statistical audit scripts testing bounded scalar Computational Complexity Gravity 2.0 (CCG 2.0) against isolated Gaia DR4 ultra-wide binary stars.
• Sample Construction: Combined 399 raw catalog slices (163,266 initial pairs reduced to 81,480 unique candidates, yielding 12,194 vetted isolated binaries).
• Isotropic Phase Transition ($\Gamma_{\mathrm{th}} = 4/3$): Across the full vetted sample, orbital velocities exhibit an isotropic boost of $+12.90\% \pm 2.07\%$ ($+6.24\sigma$) below $a_{0}$, strongly favoring CCG 2.0 ($\chi^2 = 6.22$) and MOND ($\chi^2 = 7.97$) over Newtonian gravity ($\chi^2 = 96.37$).
• Same-Volume Distance Control ($50\text{--}150\;\mathrm{pc}$): Within a volume-limited shell ($N = 4,582$ total; $686$ low-acceleration pairs), the velocity boost persists at $+11.86\% \pm 3.74\%$ ($+3.17\sigma$, KS $p = 0.579$), achieving $\chi^2 = 8.51$ compared to $24.24$ for Newton.
• Systematic Audits: Controls for unresolved 5.5-year triples, orbital eccentricity, background subtraction, and main-sequence ridge selection confirm the robustness of the low-acceleration excess.

## Visual Verification

![Full Sample Velocity Ratio](gaia_dr4_full_2k_30k_updated.png)• Figure 1: Normalized orbital velocity ratio across projected separations from $2,000$ to $30,000\;\mathrm{AU}$.
![Same-Volume Distance Control](gaia_dr4_same_volume_50_150pc.png)• Figure 2: Same-volume ($50\text{--}150\;\mathrm{pc}$) comparison confirming distance-independent gravitational enhancement.

## Reproducibility

1. Install required packages: pip install numpy pandas scipy matplotlib
2. Run the primary verification script: python reproduce_paper1.py

## CCG 2.0 Series Overview

1. Paper I (Gaia DR4, v1.1.0): 10.5281/zenodo.25240680
2. Paper II (JWST High-$z$, v1.1.0): 10.5281/zenodo.25129480
3. Paper III (SPARC Halos, v1.2.0): 10.5281/zenodo.25446297
4. Paper IV (Statistical Mechanics, v1.3.0): 10.5281/zenodo.25523350
5. Paper V (CMB Boltzmann, v1.1.0): 10.5281/zenodo.25436594

## AI Assistance & Transparency Disclosure

This research series, including the theoretical formulations, LaTeX manuscripts, and Python/C verification pipelines, was developed through an iterative human–AI collaborative workflow using Large Language Models (LLMs). The human author conceived the core conceptual direction, guided the multi-scale verification strategy, and executed the data analysis pipelines, while AI tools assisted in mathematical derivation, CLASS Boltzmann code implementation, and manuscript drafting. All data, scripts, and reproduction pipelines are openly provided here for independent verification and exploration by the community.
