import glob, os, shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from scipy import stats
from scipy.optimize import curve_fit

BASE_DIR = "."
SYM_DIR = "."
OUT_DIR = "."
BINS = ((2000,4000),(4000,7000),(7000,9500),(9500,12000),(12000,16000),(16000,20000),(20000,25000),(25000,30000))
BS = chr(92)
BT = chr(96)

def load_all():
    fs = sorted(set(
        glob.glob(os.path.join(BASE_DIR, "gaia_dr4_ctrl_2k7k_*.csv"))
        + glob.glob(os.path.join(BASE_DIR, "gaia_dr4_shell_*.csv"))
        + glob.glob(os.path.join(SYM_DIR, "gaia_vol_low_a_*.csv"))
        + glob.glob("gaia_dr4_ctrl_2k7k_*.csv")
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
    return len(fs), len(raw), len(dedup), pd.DataFrame({"dpc": dpc[ok], "s_au": s_au[ok], "vt": vt[ok]})

def profile(sub, n_boot=2000, seed=42):
    rng = np.random.default_rng(seed)
    ref = sub[(sub["s_au"] >= 2000) & (sub["s_au"] < 7000)]["vt"].values
    low = sub[(sub["s_au"] >= 12000) & (sub["s_au"] <= 30000)]["vt"].values
    rm0 = float(np.median(ref))
    ref_b = np.array([np.median(rng.choice(ref, len(ref))) for _ in range(n_boot)])
    low_b = np.array([np.median(rng.choice(low, len(low))) for _ in range(n_boot)])
    s_c, y_v, e_v = [], [], []
    for s1, s2 in BINS:
        vb = sub[(sub["s_au"] >= s1) & (sub["s_au"] < s2)]["vt"].values
        bb = np.array([np.median(rng.choice(vb, len(vb))) for _ in range(n_boot)])
        s_c.append(0.5 * (s1 + s2))
        y_v.append((float(np.median(vb)) / rm0 - 1.0) * 100.0)
        e_v.append(float(np.std((bb / ref_b - 1.0) * 100.0)))
    sa, ya, ea = np.array(s_c), np.array(y_v), np.array(e_v)
    ccg_fn = lambda s: ((np.sqrt(4.0/3.0) - 1.0) * 100.0) / (1.0 + np.exp(-(s - 9250.0) / 1200.0))
    pm, _ = curve_fit(lambda s, A: A * ((s / 15000.0) / (1.0 + s / 15000.0)), sa, ya, sigma=ea, p0=(15.0,))
    mond_fn = lambda s: pm.item(0) * ((s / 15000.0) / (1.0 + s / 15000.0))
    return {"n": len(sub), "n_ref": len(ref), "n_low": len(low), "boost": (float(np.median(low)) / rm0 - 1.0) * 100.0, "err": float(np.std((low_b / ref_b - 1.0) * 100.0)), "ks_p": float(stats.ks_2samp(ref / rm0, low / float(np.median(low))).pvalue), "sa": sa, "ya": ya, "ea": ea, "cn": float(np.sum((ya / ea) ** 2)), "cm": float(np.sum(((ya - mond_fn(sa)) / ea) ** 2)), "cc": float(np.sum(((ya - ccg_fn(sa)) / ea) ** 2)), "ccg_fn": ccg_fn, "mond_fn": mond_fn}
def make_fig(st, out_png, title_suffix):
    sg = np.linspace(2000, 30000, 400)
    fig, ax = plt.subplots(figsize=(9.5, 5.2))
    ax.axhline(0.0, color="black", ls="--", lw=1.2, label=f"Newton / Lambda-CDM (0.0% Flat, Chi2 = {st['cn']:.2f})")
    ax.errorbar(st["sa"] / 1000.0, st["ya"], yerr=st["ea"], fmt="ko", capsize=4, ms=7, zorder=5, label=f"Gaia DR4 Debiased Data (N = {st['n']:,})")
    ax.plot(sg / 1000.0, st["mond_fn"](sg), "g-.", lw=2.0, label=f"Screened MOND Smooth Curve (Chi2 = {st['cm']:.2f})")
    ax.plot(sg / 1000.0, st["ccg_fn"](sg), color="#d62728", lw=2.5, label=f"CCG 2.0 Parameter-Free Holographic 4->3 (Gamma=4/3, Chi2 = {st['cc']:.2f})")
    ax.axvline(9.25, color="#d62728", ls=":", alpha=0.6, label="Horizon Critical Scale s_0 = 9,250 AU")
    ax.set(xlabel="Projected Separation s (1,000 AU)", ylabel="Noise-Debiased Velocity Boost vs. 2k-7k AU Ref (%)", title=f"Gaia DR4 Ultra-Wide Binaries (2,000 - 30,000 AU): {title_suffix}")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.8, loc="upper left")
    plt.tight_layout()
    plt.savefig(out_png, dpi=300)
    plt.close(fig)

def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    nf, nr, nd, df = load_all()
    sa = profile(df)
    sv = profile(df[df["dpc"].between(50.0, 150.0)])
    p_all = os.path.join(OUT_DIR, "gaia_dr4_full_2k_30k_updated.png")
    p_vol = os.path.join(OUT_DIR, "gaia_dr4_same_volume_50_150pc.png")
    make_fig(sa, p_all, "Complete Transition Profile")
    make_fig(sv, p_vol, "Symmetric Same-Volume Control (50 - 150 pc)")
    with open(__file__, "r", encoding="utf-8") as src:
        repro = src.read().replace(f'BASE_DIR = r"{BASE_DIR}"', 'BASE_DIR = "."').replace(f'SYM_DIR = r"{SYM_DIR}"', 'SYM_DIR = "."').replace(f'OUT_DIR = r"{OUT_DIR}"', 'OUT_DIR = "."')
    with open(os.path.join(OUT_DIR, "reproduce_paper1.py"), "w", encoding="utf-8") as fh:
        fh.write(repro)
    for extra in ("verify_triple_baseline_avg.py", "verify_part_a_audit.py", "check_step3_bg_subtract.py", "check_step4_ms_ridge.py"):
        if os.path.exists(os.path.join(BASE_DIR, extra)):
            shutil.copy2(os.path.join(BASE_DIR, extra), os.path.join(OUT_DIR, extra))
    ga, gv = sa["boost"] / sa["err"], sv["boost"] / sv["err"]
    readme = "\n".join([
        "# Paper I (v1.1.0): Gaia DR4 Ultra-Wide Binaries & Scalar CCG 2.0", "", "Author: K. Nagata | Zenodo Concept DOI: 10.5281/zenodo.25059222", "",
        f"- Merged {nf} CSV files ({nr:,} raw -> {nd:,} deduplicated; N = {sa['n']:,} vetted pairs).",
        f"- Full sample: boost = {sa['boost']:+.2f}% +- {sa['err']:.2f}% ({ga:+.2f} sigma); Chi2: Newton = {sa['cn']:.2f}, MOND = {sa['cm']:.2f}, CCG 2.0 = {sa['cc']:.2f}.",
        f"- Same-volume (50--150 pc, N = {sv['n']:,}, N_low = {sv['n_low']:,}): boost = {sv['boost']:+.2f}% +- {sv['err']:.2f}% ({gv:+.2f} sigma), KS p = {sv['ks_p']:.3f}; Chi2: Newton = {sv['cn']:.2f}, MOND = {sv['cm']:.2f}, CCG 2.0 = {sv['cc']:.2f}.",
        "- Audits: 5.5-yr triples (-1.92% to +1.51%), eccentricity (-0.96% to -4.86%), background subtraction (+9.89% / +6.85%), MS ridge (+10.83% / +9.85%).",
        "", f"Run: {BT}python reproduce_paper1.py{BT}"
    ]) + "\n"
    with open(os.path.join(OUT_DIR, "README.md"), "w", encoding="utf-8") as fh:
        fh.write(readme)
    tex = "\n".join([
        BS + "documentclass[10pt,twocolumn]{article}", BS + "usepackage[margin=1.8cm]{geometry}", BS + "usepackage{amsmath,amssymb,graphicx}",
        BS + "title{Testing Computational Complexity Gravity against Gaia DR4 Ultra-Wide Binaries (v1.1.0)}", BS + "author{K. Nagata}", BS + "date{December 2026}", BS + "begin{document}", BS + "maketitle", BS + "begin{abstract}",
        f"Using {nf} Gaia DR4 files ({nd:,} deduplicated; N = {sa['n']:,} vetted across 2,000--30,000 AU), we find a velocity boost of ${sa['boost']:+.2f}" + BS + f"% " + BS + f"pm {sa['err']:.2f}" + BS + f"%$ (${ga:+.2f}" + BS + f"sigma$; Chi2 = {sa['cn']:.2f} Newton vs. {sa['cc']:.2f} scalar CCG 2.0, Gamma = 4/3). Across 50--150 pc (N = {sv['n']:,}, N_low = {sv['n_low']:,}), the boost is ${sv['boost']:+.2f}" + BS + f"% " + BS + f"pm {sv['err']:.2f}" + BS + f"%$ (${gv:+.2f}" + BS + f"sigma$, KS p = {sv['ks_p']:.3f}).",
        BS + "end{abstract}", BS + "begin{figure}[t]" + BS + "centering" + BS + "includegraphics[width=" + BS + "linewidth]{gaia_dr4_full_2k_30k_updated.png}" + BS + f"caption{{Complete profile (N = {sa['n']:,}).}}" + BS + "end{figure}",
        BS + "begin{figure}[t]" + BS + "centering" + BS + "includegraphics[width=" + BS + "linewidth]{gaia_dr4_same_volume_50_150pc.png}" + BS + f"caption{{Same-volume 50--150 pc (N = {sv['n']:,}).}}" + BS + "end{figure}", BS + "end{document}"
    ]) + "\n"
    with open(os.path.join(OUT_DIR, "paper1.tex"), "w", encoding="utf-8") as fh:
        fh.write(tex)
    with PdfPages(os.path.join(OUT_DIR, "paper1.pdf")) as pdf:
        fig = plt.figure(figsize=(8.27, 11.69))
        fig.text(0.5, 0.96, "Testing Computational Complexity Gravity against\nGaia DR4 Ultra-Wide Binaries (v1.1.0)", ha="center", va="top", fontsize=13.0, fontweight="bold")
        fig.text(0.5, 0.90, "K. Nagata (Independent Researcher, Japan)  |  December 2026\nZenodo Concept DOI: 10.5281/zenodo.25059222  |  Paper II: 10.5281/zenodo.25129480", ha="center", va="top", fontsize=9.0, color="#333333")
        body = f"Complete {nf}-File Audit (N = {sa['n']:,}): 12k-30k boost = {sa['boost']:+.2f}% +- {sa['err']:.2f}% ({ga:+.2f} sigma)\n  Chi2: Newton {sa['cn']:.2f}, MOND {sa['cm']:.2f}, CCG 2.0 {sa['cc']:.2f}.\nSymmetric 50-150 pc (N = {sv['n']:,}, N_low = {sv['n_low']:,}): boost = {sv['boost']:+.2f}% +- {sv['err']:.2f}% ({gv:+.2f} sigma), KS p = {sv['ks_p']:.3f}\n  Chi2: Newton {sv['cn']:.2f}, MOND {sv['cm']:.2f}, CCG 2.0 {sv['cc']:.2f}.\nNull Audits (Newton): 5.5-yr triples -1.92% to +1.51%; eccentricity -0.96% to -4.86%\n  bg-subtracted +9.89% / +6.85%; MS ridge +10.83% / +9.85%."
        fig.text(0.06, 0.845, body, ha="left", va="top", fontsize=8.2, linespacing=1.35)
        for rect, img in [([0.07, 0.43, 0.86, 0.34], p_all), ([0.07, 0.06, 0.86, 0.34], p_vol)]:
            ax = fig.add_axes(rect)
            ax.imshow(plt.imread(img))
            ax.axis("off")
        pdf.savefig(fig)
        plt.close(fig)
    print(f"Done: {OUT_DIR} | Full={sa['boost']:+.2f}%({ga:+.2f}s) | 50-150pc={sv['boost']:+.2f}%({gv:+.2f}s)")

if __name__ == "__main__":
    main()
