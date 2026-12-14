# Paper I (v1.1.0): Gaia DR4 Ultra-Wide Binaries & Scalar CCG 2.0

Author: K. Nagata | Zenodo Concept DOI: 10.5281/zenodo.25059222

## Revision Note (v1.0.0 -> v1.1.0)
- Completed all 102 download chunks (79,295 raw rows -> 78,346 deduplicated pairs after removing 796/800 cross-file duplicates; N = 12,010 vetted pairs).
- Full sample (2k-30k AU): 12k-30k boost = +12.28% +- 1.95% (+6.31 sigma); Chi2: Newton = 85.72, Screened MOND = 7.60, CCG 2.0 = 7.66.
- Same-volume control (50-150 pc, N = 4,568, N_low = 629): boost = +9.84% +- 3.86% (+2.55 sigma).
- Added systematic audits: 5.5-yr Gaia baseline-averaged triples (-1.92% to +1.51% under Newton), eccentricity gradients (-0.96% to -4.86%), isotropic background subtraction (+9.89%), and empirical main-sequence ridge (+10.83%).

Run: `python reproduce_paper1.py`
