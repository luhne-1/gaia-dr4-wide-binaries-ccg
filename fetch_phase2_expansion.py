# ESA Gaia Archive TAP Login (Phase 2: Direct TAP-Only Login Bypassing 503 Data Server)
import os, sys, getpass, time
from astroquery.gaia import Gaia
from astroquery.utils.tap.core import TapPlus

def safe_login(u, p):
    try:
        # 落ちている data server を経由せず、TAP サーバーだけに直接ログインする
        TapPlus.login(Gaia, user=u, password=p)
        print("Direct TAP Server Login OK!")
        return True
    except Exception as e:
        print(f"TAP Login Error ({e})")
        return False

def is_valid_csv(f):
    if not os.path.exists(f) or os.path.getsize(f) < 512: return False
    try:
        with open(f, "r", encoding="utf-8", errors="ignore") as fp:
            return "source_id_1" in fp.readline().lower()
    except OSError: return False

user = input("ESA Username: "); password = getpass.getpass("ESA Password: ")
if not safe_login(user, password):
    sys.exit(1)

base_query = """
SELECT a.source_id AS source_id_1, b.source_id AS source_id_2,
    a.ra AS ra_1, a.dec AS dec_1, a.parallax AS parallax_1, a.parallax_error AS parallax_err_1,
    a.pmra AS pmra_1, a.pmra_error AS pmra_err_1, a.pmdec AS pmdec_1, a.pmdec_error AS pmdec_err_1,
    b.ra AS ra_2, b.dec AS dec_2, b.parallax AS parallax_2, b.parallax_error AS parallax_err_2,
    b.pmra AS pmra_2, b.pmra_error AS pmra_err_2, b.pmdec AS pmdec_2, b.pmdec_error AS pmdec_err_2,
    a.phot_g_mean_mag AS g_mag_1, b.phot_g_mean_mag AS g_mag_2,
    a.bp_rp AS bp_rp_1, b.bp_rp AS bp_rp_2, a.l AS gal_l, a.b AS gal_b
FROM gaiadr4.gaia_source AS a JOIN gaiadr4.gaia_source AS b
    ON b.dec BETWEEN a.dec - 0.15 AND a.dec + 0.15 AND b.ra BETWEEN a.ra - 0.45 AND a.ra + 0.45
WHERE {region_cond} AND ABS(a.dec) < 70.0 AND a.parallax BETWEEN {p_min} AND {p_max}
  AND b.parallax BETWEEN {pb_min} AND {pb_max} AND a.parallax_over_error > 20.0 AND b.parallax_over_error > 8.0
  AND a.ruwe < 1.15 AND b.ruwe < 1.25 AND a.phot_g_mean_mag < b.phot_g_mean_mag
  AND ABS(a.parallax - b.parallax) < (3.0 * SQRT(POWER(a.parallax_error, 2) + POWER(b.parallax_error, 2)) + 0.05)
  AND (206264806.0 / a.parallax) * RADIANS(SQRT(POWER((a.ra - b.ra) * COS(RADIANS(a.dec)), 2) + POWER(a.dec - b.dec, 2))) BETWEEN 7000.0 AND 30000.0
  AND (4.74047 / a.parallax) * SQRT(POWER(a.pmra_error, 2) + POWER(a.pmdec_error, 2) + POWER(b.pmra_error, 2) + POWER(b.pmdec_error, 2)) < 0.45
  AND (4.74047 / a.parallax) * SQRT(POWER(a.pmra - b.pmra, 2) + POWER(a.pmdec - b.pmdec, 2)) < (0.95 + 3.0 * (4.74047 / a.parallax) * SQRT(POWER(a.pmra_error, 2) + POWER(a.pmdec_error, 2) + POWER(b.pmra_error, 2) + POWER(b.pmdec_error, 2)))
"""

tasks = []
idx = 1

for hemi_name, b_cond in [("N", "a.b BETWEEN 0.0 AND 25.0"), ("S", "a.b BETWEEN -25.0 AND -0.0001")]:
    for lon in range(0, 360, 15):
        l_min, l_max = float(lon), float(lon + 15)
        cond = f"{b_cond} AND a.l >= {l_min} AND a.l < {l_max}"
        tasks.append((f"C{idx:03d}_Disk_{hemi_name}_L{lon:03d}", cond, "4.50", "7.50", "3.00", "9.00", f"gaia_dr4_shell_p2_c{idx:03d}.csv"))
        idx += 1

deep_shells = [
    ("D1", "3.50", "4.50", "2.00", "6.00"),
    ("D2", "2.85", "3.50", "1.50", "5.00")
]
lat_bands = [
    ("NorthHigh", "a.b > 35.0"),
    ("SouthHigh", "a.b < -35.0"),
    ("MidLat",    "ABS(a.b) BETWEEN 15.0 AND 35.0")
]
for d_tag, p_min, p_max, pb_min, pb_max in deep_shells:
    for b_tag, b_cond in lat_bands:
        for lon in range(0, 360, 40):
            l_min, l_max = float(lon), float(lon + 40)
            cond = f"{b_cond} AND a.l >= {l_min} AND a.l < {l_max}"
            tasks.append((f"C{idx:03d}_{d_tag}_{b_tag}_L{lon:03d}", cond, p_min, p_max, pb_min, pb_max, f"gaia_dr4_shell_p2_c{idx:03d}.csv"))
            idx += 1

print(f"Total micro-chunks scheduled: {len(tasks)}")

try:
    for name, r_cond, p_min, p_max, pb_min, pb_max, out_csv in tasks:
        if is_valid_csv(out_csv):
            print(f"[{name}] Already exists ({os.path.getsize(out_csv)} bytes). Skipping.")
            continue
        if os.path.exists(out_csv):
            try: os.remove(out_csv)
            except OSError: pass
        q = base_query.format(region_cond=r_cond, p_min=p_min, p_max=p_max, pb_min=pb_min, pb_max=pb_max)
        succ = False
        for att in range(1, 7):
            try:
                print(f"\n[{name}] Attempt {att}/6: Submitting micro-chunk...")
                Gaia.launch_job_async(q, dump_to_file=True, output_format="csv", output_file=out_csv)
                if is_valid_csv(out_csv):
                    print(f"[{name}] Completed! Saved '{out_csv}' ({os.path.getsize(out_csv)} bytes).")
                    succ = True
                    break
            except Exception as e:
                wait_sec = 15 * att
                print(f"[{name}] Error ({str(e).splitlines()[0]}). Waiting {wait_sec}s & re-authenticating...")
                time.sleep(wait_sec)
                safe_login(user, password)
        if not succ:
            print(f"[{name}] Skipped after 6 attempts.")

    print("\nAll 102 micro-chunks finished!")
except KeyboardInterrupt:
    print("\nInterrupted by user. Exiting cleanly.")
    sys.exit(0)
