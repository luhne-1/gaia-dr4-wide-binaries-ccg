import glob
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

print("=========================================================================")
print("   GAIA DR4 COMPLETE 2,000 - 30,000 AU UNIFIED VERIFICATION SUITE")
print("=========================================================================")

files_wide = sorted(glob.glob("gaia_dr4_shell_*.csv"))
files_ctrl = sorted(glob.glob("gaia_dr4_ctrl_2k7k_*.csv"))
all_files = files_ctrl + files_wide

dfs = []
for f in all_files:
    if os.path.getsize(f) < 512:
        continue
    try:
        df = pd.read_csv(f)
        if len(df) > 0 and "source_id_1" in df.columns:
            dfs.append(df)
    except Exception:
        pass

data = pd.concat(dfs, ignore_index=True)
data["pair_key"] = data.apply(lambda r: tuple(sorted((int(r["source_id_1"]), int(r["source_id_2"])))), axis=1)
data = data.drop_duplicates(subset=("pair_key",)).copy()
n_merged = len(data)

# 1. 三重星・星団の混入除去
all_ids = pd.concat((data["source_id_1"], data["source_id_2"]))
counts = all_ids.value_counts()
isolated_ids = set(counts[counts == 1].index)
data = data[data["source_id_1"].isin(isolated_ids) & data["source_id_2"].isin(isolated_ids)].copy()

# 2. 主系列星フィルタ
for idx in (1, 2):
    plx = data[f"parallax_{idx}"].values
    gmag = data[f"g_mag_{idx}"].values
    data[f"M_G_{idx}"] = gmag + 5.0 * np.log10(plx) - 10.0

ms_mask = (
    (data["M_G_1"].between(3.0, 14.0)) & (data["M_G_2"].between(3.0, 14.0)) &
    (data["bp_rp_1"].between(0.4, 3.2)) & (data["bp_rp_2"].between(0.4, 3.2))
)
data = data[ms_mask].copy()

def estimate_mass(mg):
    m = 10.0 ** (0.072 * (4.83 - mg))
    return np.clip(m, 0.12, 2.2)

m1 = estimate_mass(data["M_G_1"].values)
m2 = estimate_mass(data["M_G_2"].values)
m_tot = m1 + m2

plx_mean = 0.5 * (data["parallax_1"].values + data["parallax_2"].values)
dist_pc = 1000.0 / plx_mean

dra = (data["ra_1"].values - data["ra_2"].values) * np.cos(np.radians(0.5 * (data["dec_1"].values + data["dec_2"].values)))
ddec = data["dec_1"].values - data["dec_2"].values
sep_arcsec = np.sqrt(dra**2 + ddec**2) * 3600.0
s_au = sep_arcsec * dist_pc

dpmra = data["pmra_1"].values - data["pmra_2"].values
dpmdec = data["pmdec_1"].values - data["pmdec_2"].values
v_2d = 4.74047 * np.sqrt(dpmra**2 + dpmdec**2) / plx_mean

sigma_ra = (4.74047 / plx_mean) * np.sqrt(data["pmra_err_1"].values**2 + data["pmra_err_2"].values**2)
sigma_dec = (4.74047 / plx_mean) * np.sqrt(data["pmdec_err_1"].values**2 + data["pmdec_err_2"].values**2)
v_err = np.sqrt(sigma_ra**2 + sigma_dec**2)
v_deb = np.sqrt(np.maximum(0.0, v_2d**2 - v_err**2))

G_AU = 887.12
v_N = np.sqrt(G_AU * m_tot / s_au)
v_tilde = v_deb / v_N

data["m_tot"] = m_tot
data["s_au"] = s_au
data["v_tilde"] = v_tilde
data["v_err"] = v_err

# 高精度デバイアス済み束縛連星 (v_err < 0.10 km/s)
bound = data[(data["v_tilde"] < 1.5) & (data["v_err"] < 0.10)].copy()

print(f"Control files (2k-7k AU): {len(files_ctrl)} | Wide files (7k-30k AU): {len(files_wide)}")
print(f"Total Merged Candidates : {n_merged} | Pure High-Precision Sample (v_err < 0.10): {len(bound)}")

rng = np.random.default_rng(42)
def boot_med(arr, n_boot=2000):
    med = np.median(arr)
    b = np.array([np.median(rng.choice(arr, len(arr), replace=True)) for _ in range(n_boot)])
    return med, np.std(b), b

# 8つの距離レンジ (2,000 AU から 30,000 AU まで)
bins = (
    ("Inner Newton (2k - 4k AU)",     2000,  4000),
    ("Outer Newton (4k - 7k AU)",     4000,  7000),
    ("Pre-Transition (7k - 9.5k AU)", 7000,  9500),
    ("Threshold (9.5k - 12k AU)",     9500, 12000),
    ("Core Low-a (12k - 16k AU)",    12000, 16000),
    ("Mid Low-a (16k - 20k AU)",     16000, 20000),
    ("Deep Low-a (20k - 25k AU)",    20000, 25000),
    ("Ultra-Deep (25k - 30k AU)",    25000, 30000)
)

# 真のニュートン基準帯 (2,000 - 7,000 AU 全体) をゼロ点とする
ref_arr = bound[(bound["s_au"] >= 2000) & (bound["s_au"] < 7000)]["v_tilde"].values
ref_med, ref_err, ref_boot = boot_med(ref_arr)

print("\n=========================================================================")
print(f"   COMPLETE 2k - 30k AU VELOCITY PROFILE (Ref: 2k-7k AU, N={len(ref_arr)}, v/v_N={ref_med:.4f})")
print("=========================================================================")

s_centers, meds, errs, boosts, b_errs = [], [], [], [], []
for bname, smin, smax in bins:
    sub = bound[(bound["s_au"] >= smin) & (bound["s_au"] < smax)]["v_tilde"].values
    m, e, b = boot_med(sub)
    bst = (m / ref_med - 1.0) * 100.0
    be = np.std((b / ref_boot - 1.0) * 100.0)
    sig = bst / be if be > 0 else 0.0
    s_centers.append(0.5 * (smin + smax))
    meds.append(m)
    errs.append(e)
    boosts.append(bst)
    b_errs.append(be)
    print(f"{bname:<30} | N={len(sub):4d} | v/v_N={m:.4f} | vs 2k-7k Ref: {bst:+6.2f}% +/- {be:4.2f}% ({sig:+.2f} sigma)")

# 統合低加速度帯 (12k - 30k AU) vs 真のニュートン基準帯 (2k - 7k AU)
low_all = bound[(bound["s_au"] >= 12000) & (bound["s_au"] <= 30000)]["v_tilde"].values
low_med, low_err, low_boot = boot_med(low_all)
tot_bst = (low_med / ref_med - 1.0) * 100.0
tot_be = np.std((low_boot / ref_boot - 1.0) * 100.0)

# 高質量星 (>= 1.18 Msun) での 12k-30k vs 2k-7k 比較
med_m = bound["m_tot"].median()
hv = bound[bound["m_tot"] >= med_m]
hv_ref_m, _, hv_ref_b = boot_med(hv[(hv["s_au"] >= 2000) & (hv["s_au"] < 7000)]["v_tilde"].values)
hv_low_m, _, hv_low_b = boot_med(hv[(hv["s_au"] >= 12000) & (hv["s_au"] <= 30000)]["v_tilde"].values)
hv_bst = (hv_low_m / hv_ref_m - 1.0) * 100.0
hv_be = np.std((hv_low_b / hv_ref_b - 1.0) * 100.0)

print("-------------------------------------------------------------------------")
print(f"OVERALL LOW-a (12k-30k vs 2k-7k AU) | N_low={len(low_all):4d} | Boost = {tot_bst:+6.2f}% +/- {tot_be:4.2f}% ({tot_bst/tot_be:+.2f} sigma)")
print(f"HIGH-MASS STARS (>= {med_m:.2f} Msun)      | Boost (12k-30k vs 2k-7k) = {hv_bst:+6.2f}% +/- {hv_be:4.2f}% ({hv_bst/hv_be:+.2f} sigma)")

# モデル比較 (Chi-square across all 8 bins from 2k to 30k AU)
s_arr = np.array(s_centers)
y_arr = np.array(boosts)
e_arr = np.array(b_errs)

def m_newton(s, c):
    return np.full_like(s, c)

def m_mond(s, A):
    return A * ((s / 15000.0) / (1.0 + s / 15000.0))

def m_ccg2(s, B, sc):
    return B / (1.0 + np.exp(-(s - sc) / 1000.0))

pn, _ = curve_fit(m_newton, s_arr, y_arr, sigma=e_arr, p0=(0.0,))
pm, _ = curve_fit(m_mond, s_arr, y_arr, sigma=e_arr, p0=(12.0,), bounds=((0.0,), (40.0,)))
pc, _ = curve_fit(m_ccg2, s_arr, y_arr, sigma=e_arr, p0=(7.5, 11000.0), bounds=((0.0, 7500.0), (25.0, 16000.0)))

c2_n = np.sum(((y_arr - m_newton(s_arr, *pn)) / e_arr) ** 2)
c2_m = np.sum(((y_arr - m_mond(s_arr, *pm)) / e_arr) ** 2)
c2_c = np.sum(((y_arr - m_ccg2(s_arr, *pc)) / e_arr) ** 2)

print("\n=========================================================================")
print("   FULL 2k - 30k AU SHAPE DISCRIMINATION (Lower Chi2 = Better Fit)")
print("=========================================================================")
print(f"1. Newton / Dark Matter (Flat)          : Chi2 = {c2_n:6.2f}")
print(f"2. Screened MOND (Smooth Gradual Curve) : Chi2 = {c2_m:6.2f}")
print(f"3. CCG 2.0 (Complexity Phase Transition): Chi2 = {c2_c:6.2f} (Critical Scale s_c = {pc[1]:.0f} AU)")
print("=========================================================================")

sg = np.linspace(2000, 30000, 400)
fig, ax = plt.subplots(figsize=(10, 5.5))
ax.axhline(0.0, color="black", linestyle="--", linewidth=1.2, label="Newton / Dark Matter Baseline (0.0% Flat)")
ax.errorbar(s_arr / 1000.0, y_arr, yerr=e_arr, fmt="ko", capsize=4, markersize=7, label=f"Gaia DR4 Debiased Data (N={len(bound)})")
ax.plot(sg / 1000.0, m_mond(sg, *pm), "g-.", linewidth=2.0, label=f"Screened MOND Smooth (Chi2={c2_m:.2f})")
ax.plot(sg / 1000.0, m_ccg2(sg, *pc), color="#d62728", linewidth=2.4, label=f"CCG 2.0 Complexity Transition at {pc[1]/1000:.1f}k AU (Chi2={c2_c:.2f})")

ax.set_xlabel("Projected Separation s (1,000 AU)", fontsize=11)
ax.set_ylabel("Noise-Debiased Velocity Boost vs. 2k-7k AU Ref (%)", fontsize=11)
ax.set_title("Gaia DR4 Complete 2,000 - 30,000 AU Transition Profile", fontsize=12, fontweight="bold")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=9.5)
plt.tight_layout()
plt.savefig("gaia_dr4_full_2k_30k.png", dpi=150)
print("Saved plot as 'gaia_dr4_full_2k_30k.png'!")
