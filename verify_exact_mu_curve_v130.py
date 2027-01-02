import glob, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from scipy.optimize import curve_fit

# 1. Exact N=12,179 データの読み込み（v1.2.0 と完全に同一）
fs = sorted(set(
    glob.glob("gaia_dr4_ctrl_2k7k_*.csv")
    + glob.glob("gaia_dr4_shell_*.csv")
    + glob.glob("gaia_vol_low_a_*.csv")
))
dfs = [pd.read_csv(f) for f in fs if os.path.getsize(f) >= 512]
raw = pd.concat(dfs, ignore_index=True)
raw["pk"] = raw.apply(lambda r: tuple(sorted((int(r["source_id_1"]), int(r["source_id_2"])))), axis=1)
dedup = raw.drop_duplicates(subset=("pk",)).copy()
cnt = pd.concat((dedup["source_id_1"], dedup["source_id_2"])).value_counts()
iso = set(cnt[cnt == 1].index)
df = dedup[dedup["source_id_1"].isin(iso) & dedup["source_id_2"].isin(iso)].copy()
for i in (1, 2):
    df[f"MG{i}"] = df[f"g_mag_{i}"] + 5.0 * np.log10(df[f"parallax_{i}"]) - 10.0
df = df[df["MG1"].between(3, 14) & df["MG2"].between(3, 14) & df["bp_rp_1"].between(0.4, 3.2) & df["bp_rp_2"].between(0.4, 3.2)].copy()
mt = np.clip(10 ** (0.072 * (4.83 - df["MG1"].values)), 0.12, 2.2) + np.clip(10 ** (0.072 * (4.83 - df["MG2"].values)), 0.12, 2.2)
plx = 0.5 * (df["parallax_1"].values + df["parallax_2"].values)
dpc = 1000.0 / plx
dra = (df["ra_1"].values - df["ra_2"].values) * np.cos(np.radians(0.5 * (df["dec_1"].values + df["dec_2"].values)))
s_au = np.hypot(dra, df["dec_1"].values - df["dec_2"].values) * 3600.0 * dpc
v2d = 4.74047 * np.hypot(df["pmra_1"].values - df["pmra_2"].values, df["pmdec_1"].values - df["pmdec_2"].values) / plx
verr = (4.74047 / plx) * np.sqrt(df["pmra_err_1"].values**2 + df["pmra_err_2"].values**2 + df["pmdec_err_1"].values**2 + df["pmdec_err_2"].values**2)
vt = np.sqrt(np.maximum(0.0, v2d**2 - verr**2)) / np.sqrt(887.12 * mt / s_au)
ok = (vt < 1.5) & (verr < 0.10) & (s_au >= 2000.0) & (s_au <= 30000.0)
bound = df[ok].copy()
bound["s_au"], bound["vt"], bound["mt"] = s_au[ok], vt[ok], mt[ok]

print(f"=== [ベースライン v1.2.0] Exact N = {len(bound):,} ===")

# 2. 今回の DR4 全7種NSS・SB2・IPD・RV時系列の厳格監査フィルタを適用
audit = pd.read_csv("gaia_dr4_tap_audit_detail.csv")
nss_cols = ['nss_orb', 'nss_acc', 'nss_spec', 'nss_mult_orb', 'nss_mult', 'nss_res', 'nss_vim']
cond_nss = audit[nss_cols].isna().all(axis=1)
cond_sb2 = ~audit['rv_assumed_sb2'].fillna(False).astype(bool)
cond_ipd = (audit['ipd_frac_multi_peak'].fillna(0) <= 2) & (audit['ipd_gof_harmonic_amplitude'].fillna(0) < 0.1)
cond_astro = (audit['ruwe'].fillna(99) < 1.15) & (audit['astrometric_excess_noise'].fillna(0) < 0.5)
cond_rv = audit['rv_renormalised_gof'].isna() | (audit['rv_renormalised_gof'] < 4.0)

clean_ids = set(audit[cond_nss & cond_sb2 & cond_ipd & cond_astro & cond_rv]['source_id'].values)
bound_clean = bound[bound["source_id_1"].isin(clean_ids) & bound["source_id_2"].isin(clean_ids)].copy()

# 3. ビン統計（v1.2.0 と完全に同一のブートストラップ・規格化）
bins = ((2000,4000),(4000,7000),(7000,9500),(9500,12000),(12000,16000),(16000,20000),(20000,25000),(25000,30000))
rng = np.random.default_rng(42)
ref = bound_clean[(bound_clean["s_au"] >= 2000) & (bound_clean["s_au"] < 7000)]["vt"].values
ref_m = np.median(ref)
ref_b = np.array([np.median(rng.choice(ref, len(ref), replace=True)) for _ in range(2000)])

s_c, y_v, e_v = [], [], []
print(f"\n{'Bin (AU)':<16} | {'N':>5} | {'Boost (%)':>10} | {'Err (%)':>8}")
print("-" * 48)
for s1, s2 in bins:
    sub = bound_clean[(bound_clean["s_au"] >= s1) & (bound_clean["s_au"] < s2)]["vt"].values
    b = np.array([np.median(rng.choice(sub, len(sub), replace=True)) for _ in range(2000)])
    bst = (np.median(sub) / ref_m - 1.0) * 100.0
    err = np.std((b / ref_b - 1.0) * 100.0)
    s_c.append(0.5 * (s1 + s2))
    y_v.append(bst)
    e_v.append(err)
    print(f"{s1}-{s2:<10} | {len(sub):5d} | {bst:+10.2f} | {err:8.2f}")

s_arr, y_arr, e_arr = np.array(s_c), np.array(y_v), np.array(e_v)

# 低加速度統合領域 (12,000 - 30,000 AU) のブースト率と有意度
low_sub = bound_clean[(bound_clean["s_au"] >= 12000) & (bound_clean["s_au"] <= 30000)]["vt"].values
low_b = np.array([np.median(rng.choice(low_sub, len(low_sub), replace=True)) for _ in range(2000)])
low_bst = (np.median(low_sub) / ref_m - 1.0) * 100.0
low_err = np.std((low_b / ref_b - 1.0) * 100.0)

# 4. 物理定数と各理論の厳密曲線（v1.2.0 と完全に同一）
M_med = float(np.median(bound_clean["mt"]))
a0 = 1.1e-10
G_M_sun = 1.3271244e20
AU_m = 1.495978707e11

def exact_ccg2_boost(s_au_val):
    r_m = (4.0 / np.pi) * s_au_val * AU_m
    z = ((G_M_sun * M_med) / (r_m**2)) / a0
    gamma = 4.0 * (1.0 + z) / (3.0 + 4.0 * z)
    r_ref = (4.0 / np.pi) * 4500.0 * AU_m
    z_ref = ((G_M_sun * M_med) / (r_ref**2)) / a0
    gamma_ref = 4.0 * (1.0 + z_ref) / (3.0 + 4.0 * z_ref)
    return (np.sqrt(gamma / gamma_ref) - 1.0) * 100.0

def std_mond_efe_boost(s_au_val):
    r_m = (4.0 / np.pi) * s_au_val * AU_m
    y = ((G_M_sun * M_med) / (r_m**2)) / a0
    y_ext = 1.8
    yt = np.sqrt(y**2 + y_ext**2)
    nu = 0.5 + np.sqrt(0.25 + 1.0 / yt)
    dln = -0.5 / (yt * np.sqrt(0.25 + 1.0 / yt) * nu)
    gamma = nu * (1.0 + (1.0 / 3.0) * dln * (y_ext**2 / yt**2))
    r_ref = (4.0 / np.pi) * 4500.0 * AU_m
    y_r = ((G_M_sun * M_med) / (r_ref**2)) / a0
    yt_r = np.sqrt(y_r**2 + y_ext**2)
    nu_r = 0.5 + np.sqrt(0.25 + 1.0 / yt_r)
    dln_r = -0.5 / (yt_r * np.sqrt(0.25 + 1.0 / yt_r) * nu_r)
    gamma_r = nu_r * (1.0 + (1.0 / 3.0) * dln_r * (y_ext**2 / yt_r**2))
    return (np.sqrt(gamma / gamma_r) - 1.0) * 100.0

pm, _ = curve_fit(lambda s, A: A * ((s / 15000.0) / (1.0 + s / 15000.0)), s_arr, y_arr, sigma=e_arr, p0=(15.0,))

chi2_newt = float(np.sum((y_arr / e_arr) ** 2))
chi2_mond_efe = float(np.sum(((y_arr - std_mond_efe_boost(s_arr)) / e_arr) ** 2))
chi2_mond_scr = float(np.sum(((y_arr - pm.item(0) * ((s_arr / 15000.0) / (1.0 + s_arr / 15000.0))) / e_arr) ** 2))
chi2_ccg_exact = float(np.sum(((y_arr - exact_ccg2_boost(s_arr)) / e_arr) ** 2))

print("\n=====================================================================")
print(f"【v1.3.0 厳格監査確定結果】 Clean N = {len(bound_clean):,} | Median M_tot = {M_med:.3f} M_sun")
print(f"低加速度領域 (12k-30k AU, N={len(low_sub):,}) ブースト率 = {low_bst:+.2f}% ± {low_err:.2f}% ({low_bst/low_err:.2f} σ)")
print("=====================================================================")
print(f"  1. Pure Newton (k=0)                   : Chi2 = {chi2_newt:.2f}")
print(f"  2. Standard MOND w/ EFE (k=0)          : Chi2 = {chi2_mond_efe:.2f}")
print(f"  3. Screened MOND Phenomenological (k=1): Chi2 = {chi2_mond_scr:.2f}")
print(f"  4. CCG 2.0 Exact mu(z) (k=0, No Width) : Chi2 = {chi2_ccg_exact:.2f}")

# 5. Fig. 1 (v1.3.0) の描画と保存
sg = np.linspace(2000, 30000, 400)
fig, ax = plt.subplots(figsize=(9.5, 5.2))
ax.axhline(0.0, color="black", linestyle="--", linewidth=1.2, label=f"Newton / Lambda-CDM (0.0% Flat, Chi2 = {chi2_newt:.2f})")
ax.plot(sg / 1000.0, std_mond_efe_boost(sg), color="#1f77b4", linestyle=":", linewidth=2.2, label=f"Standard MOND w/ EFE (g_ext=1.8a0, k=0, Chi2 = {chi2_mond_efe:.2f})")
ax.plot(sg / 1000.0, pm.item(0) * ((sg / 15000.0) / (1.0 + sg / 15000.0)), "g-.", linewidth=1.8, label=f"Screened MOND Phenomenological (k=1, Chi2 = {chi2_mond_scr:.2f})")
ax.plot(sg / 1000.0, exact_ccg2_boost(sg), color="#d62728", linewidth=2.5, label=f"CCG 2.0 Exact mu(z) Holographic 4->3 (k=0, Chi2 = {chi2_ccg_exact:.2f})")
ax.errorbar(s_arr / 1000.0, y_arr, yerr=e_arr, fmt="ko", capsize=4, markersize=7, zorder=5, label=f"Gaia DR4 NSS+IPD+RV Strict Clean (N = {len(bound_clean):,})")
ax.axvline(9.25, color="#d62728", linestyle=":", alpha=0.5, label="Horizon Critical Scale s_0 ~ 9,250 AU")
ax.set_xlabel("Projected Separation s (1,000 AU)", fontsize=11)
ax.set_ylabel("Noise-Debiased Velocity Boost vs. 2k-7k AU Ref (%)", fontsize=11)
ax.set_title("Gaia DR4 Ultra-Wide Binaries (DR4 NSS/IPD/RV Strict Audit): Exact Parameter-Free Profile", fontsize=11.5, fontweight="bold")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8.5, loc="upper left")
plt.tight_layout()
plt.savefig("gaia_dr4_exact_mu_profile_v130.png", dpi=300)
with PdfPages("gaia_dr4_exact_mu_profile_v130.pdf") as pdf:
    pdf.savefig(fig)
print("Saved gaia_dr4_exact_mu_profile_v130.png and .pdf")
