import glob
import numpy as np
import pandas as pd
from scipy import stats

G_AU_KMS2_MSUN = 887.12819
K_MAS_YR_TO_KMS = 4.74047
AU_YR_TO_KMS = 4.74047
A_OUT_MIN_AU = 1000.0
A_OUT_MAX_AU = 200000.0


def load_empirical_pairs():
    files = sorted(glob.glob("gaia_dr4_shell_*.csv") + glob.glob("gaia_dr4_ctrl_2k7k_*.csv"))
    need = [
        "parallax_1", "parallax_2",
        "pmra_err_1", "pmdec_err_1",
        "pmra_err_2", "pmdec_err_2",
        "g_mag_1", "g_mag_2",
    ]
    chunks = []
    for path in files:
        df = pd.read_csv(path)
        if not all(c in df.columns for c in need):
            continue
        sub = df[need].apply(pd.to_numeric, errors="coerce").dropna()
        sub = sub[(sub["parallax_1"] > 1.0) & (sub["parallax_2"] > 1.0)]
        if len(sub):
            chunks.append(sub)
    emp = pd.concat(chunks, ignore_index=True)
    plx = 0.5 * (emp["parallax_1"].to_numpy() + emp["parallax_2"].to_numpy())
    sig_pm = np.sqrt(
        emp["pmra_err_1"].to_numpy() ** 2
        + emp["pmdec_err_1"].to_numpy() ** 2
        + emp["pmra_err_2"].to_numpy() ** 2
        + emp["pmdec_err_2"].to_numpy() ** 2
    )
    sigma_pair = K_MAS_YR_TO_KMS * sig_pm / plx
    mg1 = emp["g_mag_1"].to_numpy() + 5.0 * np.log10(emp["parallax_1"].to_numpy() / 100.0)
    mg2 = emp["g_mag_2"].to_numpy() + 5.0 * np.log10(emp["parallax_2"].to_numpy() / 100.0)
    m1 = 10.0 ** (0.072 * (4.83 - mg1))
    m2 = 10.0 ** (0.072 * (4.83 - mg2))
    ok = (
        (sigma_pair > 0.002)
        & (sigma_pair < 0.25)
        & (mg1 >= 3.0) & (mg1 <= 14.0)
        & (mg2 >= 3.0) & (mg2 <= 14.0)
    )
    return sigma_pair[ok], m1[ok], m2[ok]


def solve_kepler(m, e):
    E = m.copy()
    for _ in range(10):
        E -= (E - e * np.sin(E) - m) / (1.0 - e * np.cos(E))
    return E


def euler_basis(rng, n):
    w = rng.uniform(0.0, 2.0 * np.pi, n)
    O = rng.uniform(0.0, 2.0 * np.pi, n)
    ci = rng.uniform(-1.0, 1.0, n)
    cw, sw, cO, sO = np.cos(w), np.sin(w), np.cos(O), np.sin(O)
    px, py = cO * cw - sO * sw * ci, sO * cw + cO * sw * ci
    qx, qy = -cO * so_val(sw) - sO * cw * ci, -sO * so_val(sw) + cO * cw * ci
    return px, py, qx, qy


def so_val(x):
    return x


def project_outer(rng, a, mtot, ecc_power=1.0):
    n = a.size
    e = np.clip(rng.random(n) ** (1.0 / (ecc_power + 1.0)), 0.0, 0.995)
    E = solve_kepler(rng.uniform(0.0, 2.0 * np.pi, n), e)
    ce, se = np.cos(E), np.sin(E)
    sq = np.sqrt(1.0 - e * e)
    x = a * (ce - e)
    y = a * sq * se
    vs = np.sqrt(G_AU_KMS2_MSUN * mtot / a) / (1.0 - e * ce)
    vx, vy = -vs * se, vs * sq * ce
    px, py, qx, qy = euler_basis(rng, n)
    return (
        np.hypot(px * x + qx * y, py * x + qy * y),
        np.hypot(px * vx + qx * vy, py * vx + qy * vy),
    )


def inner_baseline_pm_velocity(rng, a_in, m_in_tot, t_obs_yr, n_epochs=11):
    """Linear-fit proper-motion velocity (km/s) over t_obs_yr (None = instantaneous)."""
    n = a_in.size
    e = np.clip(rng.random(n) ** (1.0 / 1.5), 0.0, 0.995)
    m0 = rng.uniform(0.0, 2.0 * np.pi, n)
    px, py, qx, qy = euler_basis(rng, n)
    sq = np.sqrt(1.0 - e * e)

    if t_obs_yr is None:
        E = solve_kepler(m0, e)
        ce, se = np.cos(E), np.sin(E)
        vs = np.sqrt(G_AU_KMS2_MSUN * m_in_tot / a_in) / (1.0 - e * ce)
        vx, vy = -vs * se, vs * sq * ce
        return np.hypot(px * vx + qx * vy, py * vx + qy * vy)

    period_yr = np.sqrt(a_in ** 3 / m_in_tot)
    mean_motion = 2.0 * np.pi / period_yr
    t_grid = np.linspace(-0.5 * t_obs_yr, 0.5 * t_obs_yr, n_epochs)
    denom = float(np.sum(t_grid ** 2))
    num_x = np.zeros(n)
    num_y = np.zeros(n)
    for tk in t_grid:
        E = solve_kepler(m0 + mean_motion * tk, e)
        x = a_in * (np.cos(E) - e)
        y = a_in * sq * np.sin(E)
        num_x += tk * (px * x + qx * y)
        num_y += tk * (py * x + qy * y)
    return AU_YR_TO_KMS * np.hypot(num_x / denom, num_y / denom)


def run_case(sig_pool, m1_pool, m2_pool, label, t_obs_yr, f_in, f_out, alpha_l=5.556, n=250000, seed=42):
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, sig_pool.size, size=n)
    sig = sig_pool[idx]
    m1 = m1_pool[idx]
    m2 = m2_pool[idx]
    a_out = A_OUT_MIN_AU * (A_OUT_MAX_AU / A_OUT_MIN_AU) ** rng.random(n)
    t = (np.log10(np.clip(a_out, 2000.0, 30000.0)) - np.log10(2000.0)) / (
        np.log10(30000.0) - np.log10(2000.0)
    )
    is_tri = rng.random(n) < (f_in + (f_out - f_in) * t)
    q = rng.uniform(0.05, 1.00, size=n)
    m_in = np.where(is_tri, q * m1, 0.0)
    lum_ratio = q ** alpha_l
    f_pc = np.where(is_tri, np.abs(q / (1.0 + q) - lum_ratio / (1.0 + lum_ratio)), 0.0)

    s_au, v_out = project_outer(rng, a_out, m1 + m2 + m_in, ecc_power=1.0)
    a_in = 10.0 ** rng.uniform(0.0, np.log10(80.0), n)
    v_rel_in = inner_baseline_pm_velocity(rng, a_in, m1 + m_in, t_obs_yr=t_obs_yr)
    dv_pc = f_pc * v_rel_in
    phi = rng.uniform(0.0, 2.0 * np.pi, n)

    vx = v_out + dv_pc * np.cos(phi) + rng.normal(0.0, sig / np.sqrt(2.0), n)
    vy = dv_pc * np.sin(phi) + rng.normal(0.0, sig / np.sqrt(2.0), n)
    v_deb = np.sqrt(np.maximum(0.0, vx * vx + vy * vy - sig * sig))
    v_tilde = v_deb / np.sqrt(G_AU_KMS2_MSUN * (m1 + m2) / np.maximum(s_au, 1.0))

    ruwe_ok = (~is_tri) | (rng.random(n) < 0.45)
    keep = ruwe_ok & (s_au >= 2000.0) & (s_au <= 30000.0) & (sig < 0.10) & (v_tilde < 1.5)
    s_k, v_k = s_au[keep], v_tilde[keep]
    ref = v_k[(s_k >= 2000.0) & (s_k < 7000.0)]
    low = v_k[(s_k >= 12000.0) & (s_k <= 30000.0)]
    ref_med, low_med = float(np.median(ref)), float(np.median(low))
    boost = 100.0 * (low_med / ref_med - 1.0)
    d_iqr = 100.0 * (stats.iqr(low) / low_med - stats.iqr(ref) / ref_med)
    med_dv = float(np.median(dv_pc[is_tri]))
    print(f"{label:<36s} | med_dv={med_dv:.3f} km/s | boost={boost:+6.2f}% | d(IQR/Med)={d_iqr:+6.2f}%")


if __name__ == "__main__":
    sig_pool, m1_pool, m2_pool = load_empirical_pairs()
    cases = [
        ("Instantaneous, flat 25%", None, 0.25, 0.25),
        ("Gaia DR4 (5.5 yr), flat 25%", 5.5, 0.25, 0.25),
        ("Gaia DR4 (5.5 yr), ramp 15->45%", 5.5, 0.15, 0.45),
        ("Gaia DR4 (5.5 yr), ramp 10->70%", 5.5, 0.10, 0.70),
    ]
    for args in cases:
        run_case(sig_pool, m1_pool, m2_pool, *args)
