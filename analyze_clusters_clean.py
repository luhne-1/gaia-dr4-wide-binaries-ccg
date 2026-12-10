import os
import glob
import numpy as np
import pandas as pd

print("=========================================================================")
print("   CLEANED OPEN CLUSTERS TIDAL TAIL ASYMMETRY (BACKGROUND-SUBTRACTED)")
print("   Removing Galactic Field-Star Gradient & Non-Member Contamination")
print("=========================================================================")

clusters_12 = (
    ("Hyades (Melotte 25)",          "*hyades*.csv",    650,  66.75,  15.87, 21.05, 101.0, -28.5,  39.5),
    ("Praesepe (M44)",               "*praesepe*.csv",  650, 130.10,  19.67,  5.37, -36.0, -12.9,  34.5),
    ("Coma Berenices (Melotte 111)", "*coma*.csv",      500, 186.25,  26.00, 11.60, -12.1,  -9.0,   0.0),
    ("NGC 752",                      "*ngc752*.csv",   1300,  29.42,  37.78,  2.25,   9.8, -11.7,   5.5),
    ("NGC 3532",                     "*ngc3532*.csv",   300, 166.40, -58.73,  2.07, -10.4,   5.2,   4.8),
    ("Stock 2",                      "*stock2*.csv",    300,  33.75,  59.27,  2.65,  15.9, -13.7,   1.5),
    ("NGC 2516",                     "*ngc2516*.csv",   150, 119.52, -60.75,  2.42,  -4.7,  11.2,  24.2),
    ("Blanco 1",                     "*blanco1*.csv",   150,   1.05, -29.93,  4.22,  18.7,   2.6,   5.8),
    ("Pleiades (M45)",               "*pleiades*.csv",  115,  56.75,  24.12,  7.35,  20.0, -45.5,   5.6),
    ("Alpha Persei (Mel 20)",        "*alphaper*.csv",   85,  51.60,  49.00,  5.72,  22.8, -25.4,  -1.0),
    ("IC 2391 (Omicron Vel)",        "*ic2391*.csv",     50, 130.13, -53.03,  6.58, -24.6,  23.3,  14.5),
    ("IC 2602 (Theta Car)",          "*ic2602*.csv",     45, 160.60, -64.40,  6.56, -17.8,  10.7,  17.4)
)

R_ICRS_GAL = np.array((
    (-0.0548755604, -0.8734370902, -0.4838350155),
    ( 0.4941094279, -0.4448296300,  0.7469822445),
    (-0.8676661490, -0.1980763734,  0.4559837762)
))

def get_gal_pos_vel(ra_deg, dec_deg, plx_mas, pmra, pmdec, rv):
    d = 1000.0 / plx_mas
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    cos_a, sin_a = np.cos(ra), np.sin(ra)
    cos_d, sin_d = np.cos(dec), np.sin(dec)
    pos_icrs = np.vstack((d * cos_d * cos_a, d * cos_d * sin_a, d * sin_d))
    pos_gal = R_ICRS_GAL @ pos_icrs
    k = 4.74047
    v_ra = k * pmra / plx_mas
    v_dec = k * pmdec / plx_mas
    vx = rv * cos_d * cos_a - v_ra * sin_a - v_dec * sin_d * cos_a
    vy = rv * cos_d * sin_a + v_ra * cos_a - v_dec * sin_d * sin_a
    vz = rv * sin_d + v_dec * cos_d
    vel_gal = R_ICRS_GAL @ np.vstack((vx, vy, vz))
    return pos_gal, vel_gal

tot_lead_net, tot_trail_net, tot_var = 0.0, 0.0, 0.0
mat_lead_net, mat_trail_net, mat_var = 0.0, 0.0, 0.0
clean_lead_net, clean_trail_net, clean_var = 0.0, 0.0, 0.0

for cname, pat, age, ra0, dec0, plx0, pmra0, pmdec0, rv0 in clusters_12:
    matched = sorted(glob.glob(pat))
    if not matched:
        continue
    target_f = max(matched, key=os.path.getsize)
    df = pd.read_csv(target_f)
    if len(df) == 0:
        continue

    if "phot_g_mean_mag" in df.columns and "g_mag" not in df.columns:
        df["g_mag"] = df["phot_g_mean_mag"]

    m_g = df["g_mag"].values + 5.0 * np.log10(df["parallax"].values) - 10.0
    bp_rp = df["bp_rp"].fillna(1.2).values
    ms_line = 2.0 + 3.6 * bp_rp
    hr_ok = (np.abs(m_g - ms_line) < 1.8) & (m_g > 1.0) & (m_g < 13.5)

    p0, v0 = get_gal_pos_vel(np.array((ra0,)), np.array((dec0,)), np.array((plx0,)),
                             np.array((pmra0,)), np.array((pmdec0,)), np.array((rv0,)))
    p0 = p0[:, 0]
    gal_b_mean = np.degrees(np.arcsin(np.abs(p0[2]) / np.linalg.norm(p0)))
    v_lsr = v0[:, 0] + np.array((11.1, 12.24, 7.25))
    v_hat = v_lsr / np.linalg.norm(v_lsr)

    rv_arr = df["radial_velocity"].fillna(rv0).values if "radial_velocity" in df.columns else np.full(len(df), rv0)
    ps, vs = get_gal_pos_vel(df["ra"].values, df["dec"].values, df["parallax"].values,
                             df["pmra"].values, df["pmdec"].values, rv_arr)

    dv = np.linalg.norm(vs - v0, axis=0)
    dpos = ps - p0[:, None]
    r_3d = np.linalg.norm(dpos, axis=0)
    s_along = np.dot(v_hat, dpos)

    kin_ok = hr_ok & (dv < 2.5)
    vol_scale = (80.0**3 - 8.0**3) / (150.0**3 - 80.0**3)

    n_lead_raw = np.sum(kin_ok & (r_3d >= 8.0) & (r_3d < 80.0) & (s_along > 0))
    n_trail_raw = np.sum(kin_ok & (r_3d >= 8.0) & (r_3d < 80.0) & (s_along < 0))

    bg_lead = np.sum(kin_ok & (r_3d >= 80.0) & (r_3d <= 150.0) & (s_along > 0)) * vol_scale
    bg_trail = np.sum(kin_ok & (r_3d >= 80.0) & (r_3d <= 150.0) & (s_along < 0)) * vol_scale

    net_l = max(0.0, n_lead_raw - bg_lead)
    net_t = max(0.0, n_trail_raw - bg_trail)
    var_diff = n_lead_raw + n_trail_raw + (vol_scale**2) * (bg_lead / vol_scale + bg_trail / vol_scale)

    if (net_l + net_t) > 5:
        ratio = net_l / max(1.0, net_t)
        sig = abs(net_l - net_t) / np.sqrt(max(1.0, var_diff))
        tot_lead_net += net_l
        tot_trail_net += net_t
        tot_var += var_diff

        if age >= 250:
            mat_lead_net += net_l
            mat_trail_net += net_t
            mat_var += var_diff
        if gal_b_mean >= 15.0:
            clean_lead_net += net_l
            clean_trail_net += net_t
            clean_var += var_diff

        tag = "[HIGH-LAT]" if gal_b_mean >= 15.0 else "[DISK-BG ]"
        print(f"{tag} {cname:<24} | Net Lead={net_l:5.1f}, Net Trail={net_t:5.1f} | Ratio={ratio:.3f} | Clean Asym={sig:4.2f} sigma")

print("-------------------------------------------------------------------------")
if (clean_lead_net + clean_trail_net) > 0:
    cr = clean_lead_net / max(1.0, clean_trail_net)
    cs = abs(clean_lead_net - clean_trail_net) / np.sqrt(clean_var)
    print(f"HIGH-LATITUDE CLEAN CLUSTERS  | Net Lead={clean_lead_net:5.1f}, Net Trail={clean_trail_net:5.1f} | Ratio={cr:.3f} | Asym={cs:5.2f} sigma")
if (mat_lead_net + mat_trail_net) > 0:
    mr = mat_lead_net / max(1.0, mat_trail_net)
    ms = abs(mat_lead_net - mat_trail_net) / np.sqrt(mat_var)
    print(f"MATURE CLUSTERS (>=250 Myr)   | Net Lead={mat_lead_net:5.1f}, Net Trail={mat_trail_net:5.1f} | Ratio={mr:.3f} | Asym={ms:5.2f} sigma")
if (tot_lead_net + tot_trail_net) > 0:
    ar = tot_lead_net / max(1.0, tot_trail_net)
    asig = abs(tot_lead_net - tot_trail_net) / np.sqrt(tot_var)
    print(f"ALL CLUSTERS (BG-SUBTRACTED)  | Net Lead={tot_lead_net:5.1f}, Net Trail={tot_trail_net:5.1f} | Ratio={ar:.3f} | Asym={asig:5.2f} sigma")
print("=========================================================================")
