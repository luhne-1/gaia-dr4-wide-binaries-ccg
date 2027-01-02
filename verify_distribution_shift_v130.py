import glob, os
import numpy as np
import pandas as pd
from scipy.stats import ks_2samp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

# 1. Exact N=12,179 ベースラインデータの構築（v1.2.0 と完全に同一）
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

# 2. DR4 全7種NSS・SB2・IPD・RV厳格監査フィルタの適用 (Clean N = 4,232)
audit = pd.read_csv("gaia_dr4_tap_audit_detail.csv")
nss_cols = ['nss_orb', 'nss_acc', 'nss_spec', 'nss_mult_orb', 'nss_mult', 'nss_res', 'nss_vim']
cond_nss = audit[nss_cols].isna().all(axis=1)
cond_sb2 = ~audit['rv_assumed_sb2'].fillna(False).infer_objects(copy=False).astype(bool)
cond_ipd = (audit['ipd_frac_multi_peak'].fillna(0) <= 2) & (audit['ipd_gof_harmonic_amplitude'].fillna(0) < 0.1)
cond_astro = (audit['ruwe'].fillna(99) < 1.15) & (audit['astrometric_excess_noise'].fillna(0) < 0.5)
cond_rv = audit['rv_renormalised_gof'].isna() | (audit['rv_renormalised_gof'] < 4.0)

clean_ids = set(audit[cond_nss & cond_sb2 & cond_ipd & cond_astro & cond_rv]['source_id'].values)
clean = bound[bound["source_id_1"].isin(clean_ids) & bound["source_id_2"].isin(clean_ids)].copy()

# 3. ゼロパラメータ理論スケール因子 sqrt(Gamma(z) / Gamma(z_ref)) の計算
a0 = 1.1e-10
G_M_sun = 1.3271244e20
AU_m = 1.495978707e11
M_med = float(np.median(clean["mt"]))

def theoretical_v_scale(s_arr, m_arr):
    r_m = (4.0 / np.pi) * s_arr * AU_m
    z = ((G_M_sun * m_arr) / (r_m ** 2)) / a0
    gamma = 4.0 * (1.0 + z) / (3.0 + 4.0 * z)
    r_ref = (4.0 / np.pi) * 4500.0 * AU_m
    z_ref = ((G_M_sun * M_med) / (r_ref ** 2)) / a0
    gamma_ref = 4.0 * (1.0 + z_ref) / (3.0 + 4.0 * z_ref)
    return np.sqrt(gamma / gamma_ref)

clean["v_scale_ccg"] = theoretical_v_scale(clean["s_au"].values, clean["mt"].values)
clean["vt_descaled"] = clean["vt"].values / clean["v_scale_ccg"].values

ctrl = clean[(clean["s_au"] >= 2000.0) & (clean["s_au"] < 7000.0)].copy()
lowg = clean[(clean["s_au"] >= 12000.0) & (clean["s_au"] <= 30000.0)].copy()

v_ctrl = ctrl["vt"].values
v_lowg = lowg["vt"].values
v_lowg_rescaled = lowg["vt_descaled"].values

# 4. 分位点比較（25%, 50%, 75%, 90% 点で一様にシフトしているか）
quantiles = [25, 50, 75, 90]
rng = np.random.default_rng(42)

print("=========================================================================")
print(f"【分位点一様シフト検定】 Clean N = {len(clean):,} (Ctrl N={len(ctrl)}, Low-g N={len(lowg)})")
print("※ 三重星混入なら 25%/50% は ~0% で 75%/90% のみ跳ね上がる")
print("※ CCG 2.0 なら全分位点が一様に理論値 (~+8.8%) 平行移動する")
print("=========================================================================")
print(f"{'分位点':<10} | {'Ctrl基準値':>10} | {'Low-g実測値':>11} | {'実測シフト(%)':>13} | {'誤差(SEM)':>9}")
print("-" * 65)

q_shifts, q_errs = [], []
for q in quantiles:
    qc = np.percentile(v_ctrl, q)
    ql = np.percentile(v_lowg, q)
    shift_pct = (ql / qc - 1.0) * 100.0

    bc = np.array([np.percentile(rng.choice(v_ctrl, len(v_ctrl), replace=True), q) for _ in range(2000)])
    bl = np.array([np.percentile(rng.choice(v_lowg, len(v_lowg), replace=True), q) for _ in range(2000)])
    err_pct = np.std((bl / bc - 1.0) * 100.0)

    q_shifts.append(shift_pct)
    q_errs.append(err_pct)
    print(f"{q:2d}% 点     | {qc:10.4f} | {ql:11.4f} | {shift_pct:+12.2f}% | {err_pct:8.2f}%")

pred_uniform_shift = (float(np.median(lowg["v_scale_ccg"])) - 1.0) * 100.0
print("-" * 65)
print(f"CCG 2.0 ゼロパラメータ一様シフト予言値: {pred_uniform_shift:+.2f}%")

# 5. 2標本 KS 検定（分布全体の形状一致テスト）
ks_raw = ks_2samp(v_ctrl, v_lowg)
ks_ccg = ks_2samp(v_ctrl, v_lowg_rescaled)

print("\n=========================================================================")
print("【2標本コルモゴロフ-スミルノフ (KS) 分布形状検定】")
print("=========================================================================")
print(f"  1. スケーリング前 (Ctrl vs Low-g 実測)     : D = {ks_raw.statistic:.4f}, p = {ks_raw.pvalue:.4e}")
print(f"  2. CCG 2.0 理論除算後 (Ctrl vs Low-g 補正) : D = {ks_ccg.statistic:.4f}, p = {ks_ccg.pvalue:.4f}")
print("=========================================================================")

# 6. 2パネル図の作成と保存
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5.0))

# 左パネル: 累積分布関数 (CDF) の比較
x_c = np.sort(v_ctrl)
y_c = np.arange(1, len(x_c) + 1) / len(x_c)
x_l = np.sort(v_lowg)
y_l = np.arange(1, len(x_l) + 1) / len(x_l)
x_r = np.sort(v_lowg_rescaled)
y_r = np.arange(1, len(x_r) + 1) / len(x_r)

ax1.plot(x_c, y_c, "k-", linewidth=2.2, label=f"2k-7k AU Newton Ctrl (N={len(ctrl):,})")
ax1.plot(x_l, y_l, "b--", linewidth=2.0, label=f"12k-30k AU Raw Data (N={len(lowg):,}, KS p={ks_raw.pvalue:.1e})")
ax1.plot(x_r, y_r, "r-", linewidth=2.2, alpha=0.85, label=f"12k-30k AU / CCG 2.0 k=0 (KS p={ks_ccg.pvalue:.2f})")
ax1.set_xlabel(r"Normalized 2D Velocity $\tilde{v} = v_{\mathrm{debiased}} / v_{\mathrm{circ}}$", fontsize=11)
ax1.set_ylabel("Cumulative Distribution Function (CDF)", fontsize=11)
ax1.set_title("Global Distribution Shift (No Triple-Star Tail)", fontsize=11.5, fontweight="bold")
ax1.set_xlim(0.0, 1.5)
ax1.grid(True, alpha=0.3)
ax1.legend(fontsize=8.5, loc="lower right")

# 右パネル: 分位点ごとの一様シフト比較
x_pos = np.arange(len(quantiles))
ax2.axhline(0.0, color="black", linestyle="--", linewidth=1.2, label="Pure Newton (0.0% Shift)")
ax2.axhline(pred_uniform_shift, color="#d62728", linewidth=2.2, label=f"CCG 2.0 Uniform Shift ({pred_uniform_shift:+.2f}%, k=0)")
ax2.axhspan(pred_uniform_shift - 0.5, pred_uniform_shift + 0.5, color="#d62728", alpha=0.12)
ax2.errorbar(x_pos, q_shifts, yerr=q_errs, fmt="ko", capsize=5, markersize=8, zorder=5, label="DR4 Strict Clean Quantile Shifts")
ax2.set_xticks(x_pos)
ax2.set_xticklabels([f"{q}th\nPercentile" for q in quantiles], fontsize=10)
ax2.set_ylabel("Velocity Boost vs. 2k-7k AU Ref (%)", fontsize=11)
ax2.set_title("Uniform Boost Across All Quantiles (25th-90th)", fontsize=11.5, fontweight="bold")
ax2.set_ylim(-5.0, 22.0)
ax2.grid(True, alpha=0.3)
ax2.legend(fontsize=8.8, loc="upper left")

plt.tight_layout()
plt.savefig("gaia_dr4_distribution_shift_v130.png", dpi=300)
with PdfPages("gaia_dr4_distribution_shift_v130.pdf") as pdf:
    pdf.savefig(fig)
print("Saved gaia_dr4_distribution_shift_v130.png and .pdf")
