import glob
import numpy as np
import pandas as pd

G = 887.12819
K = 4.74047

def m_paper(mg):
    return 10.0 ** (0.072 * (4.83 - mg))

def m_piece(mg):
    return np.clip(10.0 ** np.where(mg < 8.5, 0.095 * (4.83 - mg), -0.34865 + 0.058 * (8.5 - mg)), 0.08, 2.5)

def m_color(mg, c):
    return np.clip(10.0 ** (0.072 * (4.83 - mg) - 0.03 * (c - 0.82)), 0.08, 2.5)

def load_cat():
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
    ok = (p1 > 0) & (p2 > 0) & (p1 / pe1 > 20) & (p2 / pe2 > 8) & (np.abs(p1 - p2) < 3 * np.hypot(pe1, pe2) + 0.05) & (mg1 >= 3) & (mg1 <= 14) & (mg2 >= 3) & (mg2 <= 14) & (c1 >= 0.4) & (c1 <= 3.2) & (c2 >= 0.4) & (c2 <= 3.2) & (s_au >= 2000) & (s_au <= 30000) & (sig < 0.10)
    print(f"[7] raw={len(raw):,} dedup={len(dedup):,} iso={len(cat):,} vet={int(ok.sum()):,}")
    return pd.DataFrame({"s": s_au[ok], "plx": plx[ok], "v2d": v2d[ok], "vdeb": vdeb[ok], "sig": sig[ok], "mg1": mg1[ok], "mg2": mg2[ok], "c1": c1[ok], "c2": c2[ok]})

def boost(df, col, vmax=1.5):
    u = df[df[col] < vmax]
    r = u[(u["s"] >= 2000) & (u["s"] < 7000)][col].to_numpy()
    l = u[(u["s"] >= 12000) & (u["s"] <= 30000)][col].to_numpy()
    return 100.0 * (np.median(l) / np.median(r) - 1.0), r.size, l.size

def wmed(v, w):
    o = np.argsort(v)
    cdf = np.cumsum(w[o]) - 0.5 * w[o]
    return float(np.interp(0.5, cdf / w.sum(), v[o]))

def ecc_mock(df, n=250000):
    print("[4-5] Eccentricity mock (Newton):")
    rng = np.random.default_rng(42)
    mp = m_paper(df["mg1"].to_numpy()) + m_paper(df["mg2"].to_numpy())
    sp = df["sig"].to_numpy()
    for lbl, a0, a1 in [("a_e=0.0", 0.0, 0.0), ("a_e=1.0", 1.0, 1.0), ("a_e=1.5", 1.5, 1.5), ("1.0->1.4", 1.0, 1.4), ("1.0->1.8", 1.0, 1.8)]:
        idx = rng.integers(0, mp.size, n)
        mt, sg = mp[idx], sp[idx]
        a = 1000.0 * (200.0 ** rng.random(n))
        t = np.clip((np.log10(a) - np.log10(2000.0)) / (np.log10(30000.0) - np.log10(2000.0)), 0.0, 1.0)
        e = np.clip(rng.random(n) ** (1.0 / (a0 + (a1 - a0) * t + 1.0)), 0.0, 0.995)
        M = rng.uniform(0.0, 2.0 * np.pi, n)
        E = M.copy()
        for _ in range(10):
            E -= (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
        ce, se, sq = np.cos(E), np.sin(E), np.sqrt(1.0 - e * e)
        x, y = a * (ce - e), a * sq * se
        vs = np.sqrt(G * mt / a) / (1.0 - e * ce)
        vx, vy = -vs * se, vs * sq * ce
        w, O, ci = rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n), rng.uniform(-1, 1, n)
        cw, sw, cO, sO = np.cos(w), np.sin(w), np.cos(O), np.sin(O)
        px, py = cO * cw - sO * sw * ci, sO * cw + cO * sw * ci
        qx, qy = -cO * sw - sO * cw * ci, -sO * sw + cO * cw * ci
        ss = np.hypot(px * x + qx * y, py * x + qy * y)
        vv = np.hypot(px * vx + qx * vy, py * vx + qy * vy)
        vd = np.sqrt(np.maximum(0.0, (vv + rng.normal(0, sg / np.sqrt(2))) ** 2 + rng.normal(0, sg / np.sqrt(2)) ** 2 - sg ** 2))
        vt = vd / np.sqrt(G * mt / np.maximum(ss, 1.0))
        k = (ss >= 2000) & (ss <= 30000) & (vt < 1.5)
        r = vt[k & (ss < 7000)]
        l = vt[k & (ss >= 12000)]
        print(f"  {lbl:<10s}: {100.0 * (np.median(l) / np.median(r) - 1.0):+6.2f}%")

def main():
    df = load_cat()
    mt = m_paper(df["mg1"].to_numpy()) + m_paper(df["mg2"].to_numpy())
    vc = np.sqrt(G * mt / df["s"].to_numpy())
    df["vd"] = df["vdeb"].to_numpy() / vc
    df["vr"] = df["v2d"].to_numpy() / vc
    bd, nr, nl = boost(df, "vd", 1.5)
    br, _, _ = boost(df, "vr", 1.5)
    print(f"[1] debiased={bd:+6.2f}% | raw_v2d={br:+6.2f}% (N_ref={nr}, N_low={nl})")
    print("[2] vt_max:", " | ".join(f"{vm}:{boost(df, 'vd', vm)[0]:+.2f}%" for vm in (1.2, 1.5, 2.0, 3.0, 5.0)))
    sub = df[df["vd"] < 1.5]
    lo = ((sub["s"] >= 12000) & (sub["s"] <= 30000)).to_numpy()
    re = ((sub["s"] >= 2000) & (sub["s"] < 7000)).to_numpy()
    u = lo | re
    X = np.column_stack([np.log10(sub.loc[u, "plx"]), sub.loc[u, "mg1"], np.log10(np.maximum(sub.loc[u, "sig"], 1e-4))])
    Xd = np.column_stack([np.ones(X.shape[0]), (X - X.mean(0)) / X.std(0)])
    y, wf = lo[u].astype(float), np.zeros(4)
    for _ in range(25):
        p = 1.0 / (1.0 + np.exp(-np.clip(Xd @ wf, -30, 30)))
        wf -= np.linalg.solve((Xd.T * (p * (1 - p))) @ Xd + 0.01 * np.eye(4), Xd.T @ (p - y) + 0.01 * wf)
    p = np.clip(1.0 / (1.0 + np.exp(-(Xd @ wf))), 0.02, 0.98)
    vt = sub.loc[u, "vd"].to_numpy()
    rm = float(np.median(vt[y == 0]))
    print(f"[3] unweighted={100*(np.median(vt[y==1])/rm-1):+6.2f}% | matched={100*(wmed(vt[y==1], (1-p[y==1])/p[y==1])/rm-1):+6.2f}%")
    ecc_mock(df)
    for lbl, m in [("paper", mt), ("piecewise", m_piece(df["mg1"].to_numpy()) + m_piece(df["mg2"].to_numpy())), ("color", m_color(df["mg1"].to_numpy(), df["c1"].to_numpy()) + m_color(df["mg2"].to_numpy(), df["c2"].to_numpy()))]:
        df["tmp"] = df["vdeb"].to_numpy() / np.sqrt(G * m / df["s"].to_numpy())
        print(f"[6] {lbl:<10s}: {boost(df, 'tmp', 1.5)[0]:+6.2f}%")

if __name__ == "__main__":
    main()
