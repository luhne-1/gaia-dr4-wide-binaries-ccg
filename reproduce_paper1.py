import glob
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from scipy.optimize import curve_fit

all_files = sorted(glob.glob("gaia_dr4_ctrl_2k7k_*.csv")) + sorted(glob.glob("gaia_dr4_shell_*.csv"))
dfs = tuple(pd.read_csv(f) for f in all_files if os.path.getsize(f) >= 512)
data = pd.concat(dfs, ignore_index=True)
data["pair_key"] = data.apply(lambda r: tuple(sorted((int(r["source_id_1"]), int(r["source_id_2"])))), axis=1)
data = data.drop_duplicates(subset=("pair_key",)).copy()

all_ids = pd.concat((data["source_id_1"], data["source_id_2"]))
counts = all_ids.value_counts()
iso = set(counts[counts == 1].index)
data = data[data["source_id_1"].isin(iso) & data["source_id_2"].isin(iso)].copy()

for i in (1, 2):
    data[f"M_G_{i}"] = data[f"g_mag_{i}"] + 5.0 * np.log10(data[f"parallax_{i}"]) - 10.0

data = data[(data["M_G_1"].between(3.0, 14.0)) & (data["M_G_2"].between(3.0, 14.0)) &
            (data["bp_rp_1"].between(0.4, 3.2)) & (data["bp_rp_2"].between(0.4, 3.2))].copy()

m_tot = np.clip(10.0 ** (0.072 * (4.83 - data["M_G_1"].values)), 0.12, 2.2) + \
        np.clip(10.0 ** (0.072 * (4.83 - data["M_G_2"].values)), 0.12, 2.2)
plx_m = 0.5 * (data["parallax_1"].values + data["parallax_2"].values)
dist_pc = 1000.0 / plx_m
dra = (data["ra_1"].values - data["ra_2"].values) * np.cos(np.radians(0.5 * (data["dec_1"].values + data["dec_2"].values)))
ddec = data["dec_1"].values - data["dec_2"].values
s_au = np.sqrt(dra**2 + ddec**2) * 3600.0 * dist_pc

v_2d = 4.74047 * np.sqrt((data["pmra_1"].values - data["pmra_2"].values)**2 + (data["pmdec_1"].values - data["pmdec_2"].values)**2) / plx_m
v_err = (4.74047 / plx_m) * np.sqrt(data["pmra_err_1"].values**2 + data["pmra_err_2"].values**2 + data["pmdec_err_1"].values**2 + data["pmdec_err_2"].values**2)
v_tilde = np.sqrt(np.maximum(0.0, v_2d**2 - v_err**2)) / np.sqrt(887.12 * m_tot / s_au)

data["s_au"], data["v_tilde"], data["v_err"] = s_au, v_tilde, v_err
bound = data[(data["v_tilde"] < 1.5) & (data["v_err"] < 0.10)].copy()

bins = ((2000,4000),(4000,7000),(7000,9500),(9500,12000),(12000,16000),(16000,20000),(20000,25000),(25000,30000))
rng = np.random.default_rng(42)
ref = bound[(bound["s_au"] >= 2000) & (bound["s_au"] < 7000)]["v_tilde"].values
ref_m = np.median(ref)
ref_b = np.array(tuple(np.median(rng.choice(ref, len(ref), replace=True)) for _ in range(2000)))

s_c, y_v, e_v = list(), list(), list()
for s1, s2 in bins:
    sub = bound[(bound["s_au"] >= s1) & (bound["s_au"] < s2)]["v_tilde"].values
    b = np.array(tuple(np.median(rng.choice(sub, len(sub), replace=True)) for _ in range(2000)))
    s_c.append(0.5 * (s1 + s2))
    y_v.append((np.median(sub) / ref_m - 1.0) * 100.0)
    e_v.append(np.std((b / ref_b - 1.0) * 100.0))

s_arr, y_arr, e_arr = np.array(s_c), np.array(y_v), np.array(e_v)
sg = np.linspace(2000, 30000, 400)
ccg_fn = lambda s: ((np.sqrt(4.0/3.0) - 1.0) * 100.0) / (1.0 + np.exp(-(s - 9250.0) / 1200.0))
y_theory = ccg_fn(sg)
pm, _ = curve_fit(lambda s, A: A * ((s / 15000.0) / (1.0 + s / 15000.0)), s_arr, y_arr, sigma=e_arr, p0=(15.0,))
y_mond = pm.item(0) * ((sg / 15000.0) / (1.0 + sg / 15000.0))

chi2_newt = float(np.sum((y_arr / e_arr) ** 2))
chi2_mond = float(np.sum(((y_arr - pm.item(0) * ((s_arr / 15000.0) / (1.0 + s_arr / 15000.0))) / e_arr) ** 2))
chi2_ccg = float(np.sum(((y_arr - ccg_fn(s_arr)) / e_arr) ** 2))

low = bound[(bound["s_au"] >= 12000) & (bound["s_au"] <= 30000)]["v_tilde"].values
low_b = np.array(tuple(np.median(rng.choice(low, len(low), replace=True)) for _ in range(2000)))
boost_low = (np.median(low) / ref_m - 1.0) * 100.0
err_low = float(np.std((low_b / ref_b - 1.0) * 100.0))

for (s1, s2), val, err in zip(bins, y_arr, e_arr):
    n_b = int(((bound["s_au"] >= s1) & (bound["s_au"] < s2)).sum())
    print(f"  {s1:5d}-{s2:5d} AU | N={n_b:4d} | boost={val:+6.2f}% +- {err:4.2f}%")
print(f"Total N={len(bound):,} | 12k-30k boost={boost_low:+.2f}% +- {err_low:.2f}% ({boost_low/err_low:+.2f} sigma)")
print(f"Chi2: Newton={chi2_newt:.2f}, MOND={chi2_mond:.2f}, CCG2.0={chi2_ccg:.2f}")

fig, ax = plt.subplots(figsize=(9.5, 5.2))
ax.axhline(0.0, color="black", linestyle="--", linewidth=1.2, label=f"Newton / Lambda-CDM (0.0% Flat, Chi2 = {chi2_newt:.2f})")
ax.errorbar(s_arr / 1000.0, y_arr, yerr=e_arr, fmt="ko", capsize=4, markersize=7, zorder=5, label=f"Gaia DR4 Debiased Data (N = {len(bound):,})")
ax.plot(sg / 1000.0, y_mond, "g-.", linewidth=2.0, label=f"Screened MOND Smooth Curve (Chi2 = {chi2_mond:.2f})")
ax.plot(sg / 1000.0, y_theory, color="#d62728", linewidth=2.5, label=f"CCG 2.0 Parameter-Free Holographic 4->3 (Gamma=4/3, Chi2 = {chi2_ccg:.2f})")
ax.axvline(9.25, color="#d62728", linestyle=":", alpha=0.6, label="Horizon Critical Scale s_0 = 9,250 AU")
ax.set_xlabel("Projected Separation s (1,000 AU)", fontsize=11)
ax.set_ylabel("Noise-Debiased Velocity Boost vs. 2k-7k AU Ref (%)", fontsize=11)
ax.set_title("Gaia DR4 Ultra-Wide Binaries (2,000 - 30,000 AU): Complete Transition Profile", fontsize=12, fontweight="bold")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=9.2, loc="upper left")
plt.tight_layout()
plt.savefig("gaia_dr4_full_2k_30k_updated.png", dpi=300)
with PdfPages("gaia_dr4_full_2k_30k_updated.pdf") as pdf:
    pdf.savefig(fig)
print("Saved gaia_dr4_full_2k_30k_updated.png and .pdf")

