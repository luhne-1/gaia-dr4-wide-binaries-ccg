import glob, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = r"."
BINS = ((2000,4000),(4000,7000),(7000,9500),(9500,12000),(12000,16000),(16000,20000),(20000,25000),(25000,30000))
A0_SI, GM_SUN_SI, AU_SI = 1.1e-10, 1.3271244e20, 1.495978707e11

def load_all():
    pats = ("**/gaia_dr4_ctrl_2k7k_*.csv", "**/gaia_dr4_shell_*.csv", "**/gaia_vol_low_a_*.csv")
    fs = sorted(set(f for p in pats for f in glob.glob(p, recursive=True) if "release" not in f))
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
    return pd.DataFrame({"dpc": dpc[ok], "s_au": s_au[ok], "vt": vt[ok], "mt": mt[ok]})

def run_plot(sub, out_png, title_suffix, ylim):
    rng = np.random.default_rng(42)
    ref = sub[(sub["s_au"] >= 2000) & (sub["s_au"] < 7000)]["vt"].values
    rm0, m_med = float(np.median(ref)), float(np.median(sub["mt"]))
    ref_b = np.array([np.median(rng.choice(ref, len(ref))) for _ in range(2000)])
    s_c, y_v, e_v = [], [], []
    for s1, s2 in BINS:
        vb = sub[(sub["s_au"] >= s1) & (sub["s_au"] < s2)]["vt"].values
        bb = np.array([np.median(rng.choice(vb, len(vb))) for _ in range(2000)])
        s_c.append(0.5 * (s1 + s2))
        y_v.append((float(np.median(vb)) / rm0 - 1.0) * 100.0)
        e_v.append(float(np.std((bb / ref_b - 1.0) * 100.0)))
    sa, ya, ea = np.array(s_c), np.array(y_v), np.array(e_v)

    def ccg(s):
        z = ((GM_SUN_SI * m_med) / (((4.0 / np.pi) * s * AU_SI)**2)) / A0_SI
        zr = ((GM_SUN_SI * m_med) / (((4.0 / np.pi) * 4500.0 * AU_SI)**2)) / A0_SI
        return (np.sqrt((4*(1+z)/(3+4*z)) / (4*(1+zr)/(3+4*zr))) - 1.0) * 100.0

    def efe(s, ye=1.8):
        y = ((GM_SUN_SI * m_med) / (((4.0 / np.pi) * s * AU_SI)**2)) / A0_SI
        yt = np.sqrt(y**2 + ye**2)
        nu = 0.5 + np.sqrt(0.25 + 1.0 / yt)
        g = nu * (1.0 + (1.0/3.0) * (-0.5 / (yt * np.sqrt(0.25 + 1.0/yt) * nu)) * (ye**2 / yt**2))
        yr = ((GM_SUN_SI * m_med) / (((4.0 / np.pi) * 4500.0 * AU_SI)**2)) / A0_SI
        ytr = np.sqrt(yr**2 + ye**2)
        nur = 0.5 + np.sqrt(0.25 + 1.0 / ytr)
        gr = nur * (1.0 + (1.0/3.0) * (-0.5 / (ytr * np.sqrt(0.25 + 1.0/ytr) * nur)) * (ye**2 / ytr**2))
        return (np.sqrt(g / gr) - 1.0) * 100.0

    def unscr(s):
        y = ((GM_SUN_SI * m_med) / (((4.0 / np.pi) * s * AU_SI)**2)) / A0_SI
        yr = ((GM_SUN_SI * m_med) / (((4.0 / np.pi) * 4500.0 * AU_SI)**2)) / A0_SI
        return (np.sqrt((0.5 + np.sqrt(0.25 + 1.0/y)) / (0.5 + np.sqrt(0.25 + 1.0/yr))) - 1.0) * 100.0

    cn, cefe, cun, cc = np.sum((ya/ea)**2), np.sum(((ya-efe(sa))/ea)**2), np.sum(((ya-unscr(sa))/ea)**2), np.sum(((ya-ccg(sa))/ea)**2)
    sg = np.linspace(2000, 30000, 400)
    fig, ax = plt.subplots(figsize=(9.5, 5.2))
    ax.axhline(0.0, color="black", ls="--", lw=1.2, label=f"Pure Newton / Lambda-CDM (k=0, Chi2 = {cn:.2f})")
    ax.plot(sg/1000.0, efe(sg), color="#1f77b4", ls=":", lw=2.2, label=f"Standard MOND w/ EFE g_ext=1.8a0 (k=0, Chi2 = {cefe:.2f})")
    ax.plot(sg/1000.0, unscr(sg), color="#9467bd", ls="-.", lw=1.8, label=f"Unscreened MOND g_ext=0 (k=0, Chi2 = {cun:.2f})")
    ax.plot(sg/1000.0, ccg(sg), color="#d62728", lw=2.6, label=f"CCG 2.0 Exact mu(z) Holographic 4->3 (k=0, Chi2 = {cc:.2f})")
    ax.errorbar(sa/1000.0, ya, yerr=ea, fmt="ko", capsize=4, ms=7, zorder=5, label=f"Gaia DR4 Debiased Data (N = {len(sub):,})")
    ax.axvline(9.25, color="#d62728", ls=":", alpha=0.5, label="Horizon Critical Scale s_0 ~ 9,250 AU")
    ax.set_ylim(*ylim)
    ax.set(xlabel="Projected Separation s (1,000 AU)", ylabel="Noise-Debiased Velocity Boost vs. 2k-7k AU Ref (%)", title=f"Gaia DR4 Ultra-Wide Binaries (2,000 - 30,000 AU): {title_suffix}")
    ax.grid(True, alpha=0.3); ax.legend(fontsize=8.5, loc="upper left")
    plt.tight_layout(); plt.savefig(out_png, dpi=300); plt.close(fig)
    print(f"Saved {out_png} | Chi2: Newton={cn:.2f}, EFE={cefe:.2f}, Unscr={cun:.2f}, CCG2={cc:.2f}")

os.makedirs(OUT_DIR, exist_ok=True)
df = load_all()
run_plot(df, os.path.join(OUT_DIR, "gaia_dr4_full_2k_30k_updated.png"), "Parameter-Free Model Comparison", (-8, 30))
run_plot(df[df["dpc"].between(50.0, 150.0)], os.path.join(OUT_DIR, "gaia_dr4_same_volume_50_150pc.png"), "Symmetric Same-Volume Control (50 - 150 pc)", (-8, 34))
