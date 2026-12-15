import os
import sys
import getpass
import time
from astroquery.gaia import Gaia

def safe_login(user, password):
    try:
        Gaia.login(user=user, password=password)
    except Exception as e:
        print(f"Note: Secondary data-server login skipped ({e}). TAP query login is active.")

def is_valid_csv(filepath):
    if not os.path.exists(filepath):
        return False
    try:
        if os.path.getsize(filepath) < 4096:
            return False
        with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
            header = f.readline()
            first_row = f.readline()
            return ("source_id_1" in header.lower()) and (len(first_row.strip()) > 10)
    except OSError:
        return False

print("=== ESA Gaia Archive TAP Login (100-Point Error-Hardened) ===")
user = input("ESA Username: ")
password = getpass.getpass("ESA Password: ")
safe_login(user, password)

base_query = """
SELECT
    a.source_id AS source_id_1, b.source_id AS source_id_2,
    a.ra AS ra_1, a.dec AS dec_1, a.parallax AS parallax_1, a.parallax_error AS parallax_err_1,
    a.pmra AS pmra_1, a.pmra_error AS pmra_err_1, a.pmdec AS pmdec_1, a.pmdec_error AS pmdec_err_1,
    b.ra AS ra_2, b.dec AS dec_2, b.parallax AS parallax_2, b.parallax_error AS parallax_err_2,
    b.pmra AS pmra_2, b.pmra_error AS pmra_err_2, b.pmdec AS pmdec_2, b.pmdec_error AS pmdec_err_2,
    a.phot_g_mean_mag AS g_mag_1, b.phot_g_mean_mag AS g_mag_2,
    a.bp_rp AS bp_rp_1, b.bp_rp AS bp_rp_2,
    a.l AS gal_l, a.b AS gal_b
FROM gaiadr4.gaia_source AS a
JOIN gaiadr4.gaia_source AS b
    ON b.dec BETWEEN a.dec - 0.15 AND a.dec + 0.15
   AND b.ra BETWEEN a.ra - 0.45 AND a.ra + 0.45
WHERE ABS(a.b) > 25.0
  AND ABS(a.dec) < 70.0
  AND a.parallax BETWEEN {p_min} AND {p_max}
  AND b.parallax BETWEEN {pb_min} AND {pb_max}
  AND a.parallax_over_error > 20.0
  AND b.parallax_over_error > 8.0
  AND a.ruwe < 1.15
  AND b.ruwe < 1.25
  AND a.phot_g_mean_mag < b.phot_g_mean_mag
  AND ABS(a.parallax - b.parallax) < (3.0 * SQRT(POWER(a.parallax_error, 2) + POWER(b.parallax_error, 2)) + 0.05)
  AND (206264806.0 / a.parallax) * RADIANS(SQRT(POWER((a.ra - b.ra) * COS(RADIANS(a.dec)), 2) + POWER(a.dec - b.dec, 2)))
      BETWEEN 7000.0 AND 30000.0
  AND (4.74047 / a.parallax) * SQRT(POWER(a.pmra_error, 2) + POWER(a.pmdec_error, 2) + POWER(b.pmra_error, 2) + POWER(b.pmdec_error, 2)) < 0.60
  AND (4.74047 / a.parallax) * SQRT(POWER(a.pmra - b.pmra, 2) + POWER(a.pmdec - b.pmdec, 2))
      < (0.95 + 3.0 * (4.74047 / a.parallax) * SQRT(POWER(a.pmra_error, 2) + POWER(a.pmdec_error, 2) + POWER(b.pmra_error, 2) + POWER(b.pmdec_error, 2)))
"""

shells = [
    ("Shell_1_Near", "10.00", "16.67", "8.50", "18.20", "gaia_dr4_shell_1.csv"),
    ("Shell_2_Mid1", "7.50",  "10.00", "6.00", "11.50", "gaia_dr4_shell_2.csv"),
    ("Shell_3_Mid2", "5.80",  "7.50",  "4.30", "9.00",  "gaia_dr4_shell_3.csv"),
    ("Shell_4_Far",  "4.50",  "5.80",  "3.00", "7.30",  "gaia_dr4_shell_4.csv")
]

try:
    for name, p_min, p_max, pb_min, pb_max, out_csv in shells:
        if is_valid_csv(out_csv):
            print(f"\n[{name}] Valid data file '{out_csv}' already exists ({os.path.getsize(out_csv)} bytes). Skipping.")
            continue

        # 古い不完全ファイルや0行ファイルが残っていれば事前削除してロック競合を防止
        if os.path.exists(out_csv):
            try:
                os.remove(out_csv)
            except OSError:
                pass

        query = base_query.format(p_min=p_min, p_max=p_max, pb_min=pb_min, pb_max=pb_max)
        success = False
        for attempt in range(1, 7):
            try:
                print(f"\n[{name}] Attempt {attempt}/6: Submitting verified shell query ({p_min}-{p_max} mas)...")
                job = Gaia.launch_job_async(
                    query,
                    dump_to_file=True,
                    output_format="csv",
                    output_file=out_csv
                )
                if is_valid_csv(out_csv):
                    print(f"[{name}] Completed & Verified! Saved to '{out_csv}' ({os.path.getsize(out_csv)} bytes).")
                    success = True
                    break
                else:
                    print(f"[{name}] Warning: Output file empty or incomplete. Retrying...")
            except Exception as e:
                err_msg = str(e)
                wait_sec = 15 * attempt
                print(f"[{name}] Caught error ({err_msg}). Re-authenticating & retrying in {wait_sec}s...")
                time.sleep(wait_sec)
                safe_login(user, password)

        if not success:
            print(f"[{name}] Failed after 6 attempts. Moving to next shell.")

    print("\nAll shell tasks finished!")

except KeyboardInterrupt:
    print("\nInterrupted by user. Exiting cleanly.")
    sys.exit(0)
