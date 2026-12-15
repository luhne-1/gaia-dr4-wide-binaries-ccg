import os
import time
import getpass
from astroquery.gaia import Gaia
from astroquery.utils.tap.core import TapPlus

def is_valid_csv(f):
    if not os.path.exists(f) or os.path.getsize(f) < 512:
        return False
    try:
        with open(f, "r", encoding="utf-8", errors="ignore") as fp:
            return "source_id_1" in fp.readline().lower()
    except OSError:
        return False

user = input("ESA Username: ")
password = getpass.getpass("ESA Password: ")
TapPlus.login(Gaia, user=user, password=password)
print("Direct TAP Server Login OK!")

base_query = """
SELECT a.source_id AS source_id_1, b.source_id AS source_id_2,
    a.ra AS ra_1, a.dec AS dec_1, a.parallax AS parallax_1, a.parallax_error AS parallax_err_1,
    a.pmra AS pmra_1, a.pmra_error AS pmra_err_1, a.pmdec AS pmdec_1, a.pmdec_error AS pmdec_err_1,
    b.ra AS ra_2, b.dec AS dec_2, b.parallax AS parallax_2, b.parallax_error AS parallax_err_2,
    b.pmra AS pmra_2, b.pmra_error AS pmra_err_2, b.pmdec AS pmdec_2, b.pmdec_error AS pmdec_err_2,
    a.phot_g_mean_mag AS g_mag_1, b.phot_g_mean_mag AS g_mag_2,
    a.bp_rp AS bp_rp_1, b.bp_rp AS bp_rp_2, a.l AS gal_l, a.b AS gal_b
FROM gaiadr4.gaia_source AS a JOIN gaiadr4.gaia_source AS b
    ON b.dec BETWEEN a.dec - 0.035 AND a.dec + 0.035
   AND b.ra BETWEEN a.ra - 0.110 AND a.ra + 0.110
WHERE a.l >= {l_min} AND a.l < {l_max}
  AND ABS(a.dec) < 70.0
  AND a.parallax BETWEEN 6.67 AND 30.0
  AND b.parallax BETWEEN 5.50 AND 32.0
  AND a.parallax_over_error > 20.0
  AND b.parallax_over_error > 10.0
  AND a.ruwe < 1.15
  AND b.ruwe < 1.25
  AND a.phot_g_mean_mag < b.phot_g_mean_mag
  AND ABS(a.parallax - b.parallax) < (3.0 * SQRT(POWER(a.parallax_error, 2) + POWER(b.parallax_error, 2)) + 0.05)
  AND (206264806.0 / a.parallax) * RADIANS(SQRT(POWER((a.ra - b.ra) * COS(RADIANS(a.dec)), 2) + POWER(a.dec - b.dec, 2))) BETWEEN 2000.0 AND 7000.0
  AND (4.74047 / a.parallax) * SQRT(POWER(a.pmra_error, 2) + POWER(a.pmdec_error, 2) + POWER(b.pmra_error, 2) + POWER(b.pmdec_error, 2)) < 0.45
  AND (4.74047 / a.parallax) * SQRT(POWER(a.pmra - b.pmra, 2) + POWER(a.pmdec - b.pmdec, 2)) < (1.60 + 3.0 * (4.74047 / a.parallax) * SQRT(POWER(a.pmra_error, 2) + POWER(a.pmdec_error, 2) + POWER(b.pmra_error, 2) + POWER(b.pmdec_error, 2)))
"""

for idx in range(8):
    l_min = float(idx * 45)
    l_max = float((idx + 1) * 45)
    name = f"CTRL_2k7k_0{idx+1}_L{int(l_min):03d}-{int(l_max):03d}"
    out_csv = f"gaia_dr4_ctrl_2k7k_0{idx+1}.csv"

    if is_valid_csv(out_csv):
        print(f"[{name}] Already exists ({os.path.getsize(out_csv)} bytes). Skipping.")
        continue

    q = base_query.format(l_min=l_min, l_max=l_max)
    print(f"\n[{name}] Launching job...")
    job = Gaia.launch_job_async(q, background=True, dump_to_file=True, output_format="csv", output_file=out_csv)
    print(f"[{name}] Job ID: {job.jobid} -> Fresh server polling every 10s...")
    t0 = time.time()
    while True:
        time.sleep(10)
        try:
            job._phase = None
            phase = job.get_phase(update=True)
        except Exception:
            TapPlus.login(Gaia, user=user, password=password)
            job._phase = None
            phase = job.get_phase(update=True)
        elapsed = int(time.time() - t0)
        if phase == "COMPLETED":
            job.save_results(verbose=False)
            if is_valid_csv(out_csv):
                print(f"[{name}] SUCCESS in {elapsed}s! Saved {out_csv} ({os.path.getsize(out_csv)} bytes).")
            break
        elif phase in ("ERROR", "ABORTED"):
            print(f"[{name}] Server status: {phase}")
            break

print("\nALL 8 CONTROL CHUNKS (2,000 - 7,000 AU) COMPLETED!")
