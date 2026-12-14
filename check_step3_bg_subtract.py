import glob
import numpy as np
import pandas as pd

G = 887.12819
K = 4.74047

def load_isolated():
    fs = sorted(glob.glob("gaia_dr4_shell_*.csv") + glob.glob("gaia_dr4_ctrl_2k7k_*.csv"))
    need = ["source_id_1", "source_id_2", "ra_1", "dec_1", "parallax_1", "parallax_err_1", "pmra_1", "pmra_err_1", "pmdec_1", "pmdec_err_1", "ra_2", "dec_2", "parallax_2", "parallax_err_2", "pmra_2", "pmra_err_2", "pmdec_2", "pmdec_err_2", "g_mag_1", "g_mag_2", "bp_rp_1", "bp_rp_2"]
    dfs = []
    for f in fs:
        d = pd.read_csv(f)
        if all(c in d.columns for c in need):
            s = d[need].copy()
            for c in need[2:]:
                s[c] = pd.to_numeric(s[c], errors="coerce")
            s["source_id_1"] = s["source_id_1"].astype(str)
            s["source_id_2"] = s["source_id_2"].astype(str)
            dfs.append(s.dropna())
    raw = pd.concat(dfs, ignore_index=True)
    key = np.minimum(raw["source_id_1"], raw["source_id_2"]) + "_" + np.maximum(raw["source_id_1"], raw["source_id_2"])
    dedup = raw.assign(k=key).drop_duplicates("k").reset_index(drop=True)
    cnt = pd.concat([dedup["source_id_1"], dedup["source_id_2"]]).value_counts()
    cat = dedup[(dedup["source_id_1"].map(cnt) == 1) & (dedup["source_id_2"].map(cnt) == 1)].copy()
    p1, p2 = cat["parallax_1"].to_numpy(), cat["parallax_2"].to_numpy()
    pe1, pe2 = cat["parallax_err_1"].to_numpy(), cat["parallax_err_2"].to_numpy()
    plx = 0.5 * (p1 + p2)
    r1, d1 = np.deg2rad(cat["ra_1"].to_numpy()), np.deg2rad(cat["dec_1"].to_numpy())
    r2, d2 = np.deg2rad(cat["ra_2"].to_numpy()), np.deg2rad(cat["dec_2"].to_numpy())
    a = np.clip(np.sin(0.5 * (d2 - d1)) ** 2 + np.cos(d1) * np.cos(d2) * np.sin(0.5 * (r2 - r1)) ** 2, 0.0, 1.0)
    s_au = 2.0 * np.arcsin(np.sqrt(a)) * 206264.806247 * (1000.0 / plx)
    dra = (cat["pmra_2"].to_numpy() - cat["pmra_1"].to_numpy()) * np.cos(0.5 * (d1 + d2))
    ddec = cat["pmdec_2"].to_numpy() - cat["pmdec_1"].to_numpy()
    v2d = K * np.hypot(dra, ddec) / plx
    sig = K * np.sqrt(cat["pmra_err_1"]**2 + cat["pmdec_err_1"]**2 + cat["pmra_err_2"]**2 + cat["pmdec_err_2"]**2).to_numpy() / plx
    vdeb = np.sqrt(np.maximum(0.0, v2d**2 - sig**2))
    mg1 = cat["g_mag_1"].to_numpy() + 5.0 * np.log10(p1 / 100.0)
    mg2 = cat["g_mag_2"].to_numpy() + 5.0 * np.log10(p2 / 100.0)
    c1, c2 = cat["bp_rp_1"].to_numpy(), cat["bp_rp_2"].to_numpy()
    mt = 10.0 ** (0.072 * (4.83 - mg1)) + 10.0 ** (0.072 * (4.83 - mg2))
    vt = vdeb / np.sqrt(G * mt / np.maximum(s_au, 1.0))
    ok = (p1 > 0) & (p2 > 0) & (p1 / pe1 > 20) & (p2 / pe2 > 8) & (np.abs(p1 - p2) < 3 * np.hypot(pe1, pe2) + 0.05) & (mg1 >= 3) & (mg1 <= 14) & (mg2 >= 3) & (mg2 <= 14) & (c1 >= 0.4) & (c1 <= 3.2) & (c2 >= 0.4) & (c2 <= 3.2) & (s_au >= 2000) & (s_au <= 30000) & (sig < 0.10)
    return pd.DataFrame({"d_pc": 1000.0 / plx[ok], "s": s_au[ok], "vt": vt[ok]})

def decontam_median(vt_all, n_bg_in_core, v_cut=1.5):
    core = vt_all[vt_all < v_cut]
    grid = np.linspace(0.0, v_cut, 600)
    # 2D isotropic chance-alignment density in speed: P(vt < x) ~ (x / v_cut)^2
    cdf_obs = np.array([np.sum(core <= x) for x in grid], dtype=float)
    cdf_net = np.maximum(0.0, cdf_obs - n_bg_in_core * (grid / v_cut) ** 2)
    return float(np.interp(0.5 * cdf_net[-1], cdf_net, grid))

def main():
    df = load_isolated()
    for lbl, sub in [("All distances", df), ("Same-volume d < 150 pc", df[df["d_pc"] < 150.0])]:
        r = sub[sub["s"] < 7000]["vt"].to_numpy()
        l = sub[sub["s"] >= 12000]["vt"].to_numpy()
        # 2D velocity-space scaling: N(vt < 1.5) = N(2.0 <= vt < 5.0) * 1.5^2 / (5.0^2 - 2.0^2)
        scale = (1.5 ** 2) / (5.0 ** 2 - 2.0 ** 2)
        bg_r = np.sum((r >= 2.0) & (r < 5.0)) * scale
        bg_l = np.sum((l >= 2.0) & (l < 5.0)) * scale
        mr_raw, ml_raw = np.median(r[r < 1.5]), np.median(l[l < 1.5])
        mr_net, ml_net = decontam_median(r, bg_r), decontam_median(l, bg_l)
        print(f"[{lbl}]")
        print(f"  bg_in_core (vt<1.5): ref={bg_r:.1f}/{np.sum(r<1.5)} ({100*bg_r/np.sum(r<1.5):.2f}%) | low={bg_l:.1f}/{np.sum(l<1.5)} ({100*bg_l/np.sum(l<1.5):.2f}%)")
        print(f"  raw boost={100*(ml_raw/mr_raw-1):+6.2f}% -> bg-subtracted boost={100*(ml_net/mr_net-1):+6.2f}%")

if __name__ == "__main__":
    main()
