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
    ON b.dec BETWEEN a.dec - 0.15 AND a.dec + 0.15 AND b.ra BETWEEN a.ra - 0.45 AND a.ra + 0.45
WHERE {region_cond} AND ABS(a.dec) < 70.0 AND a.parallax BETWEEN {p_min} AND {p_max}
  AND b.parallax BETWEEN {pb_min} AND {pb_max} AND a.parallax_over_error > 20.0 AND b.parallax_over_error > 8.0
  AND a.ruwe < 1.15 AND b.ruwe < 1.25 AND a.phot_g_mean_mag < b.phot_g_mean_mag
  AND ABS(a.parallax - b.parallax) < (3.0 * SQRT(POWER(a.parallax_error, 2) + POWER(b.parallax_error, 2)) + 0.05)
  AND (206264806.0 / a.parallax) * RADIANS(SQRT(POWER((a.ra - b.ra) * COS(RADIANS(a.dec)), 2) + POWER(a.dec - b.dec, 2))) BETWEEN 7000.0 AND 30000.0
  AND (4.74047 / a.parallax) * SQRT(POWER(a.pmra_error, 2) + POWER(a.pmdec_error, 2) + POWER(b.pmra_error, 2) + POWER(b.pmdec_error, 2)) < 0.45
  AND (4.74047 / a.parallax) * SQRT(POWER(a.pmra - b.pmra, 2) + POWER(a.pmdec - b.pmdec, 2)) < (0.95 + 3.0 * (4.74047 / a.parallax) * SQRT(POWER(a.pmra_error, 2) + POWER(a.pmdec_error, 2) + POWER(b.pmra_error, 2) + POWER(b.pmdec_error, 2)))
"""

fine_tasks = []
idx = 85
lat_bands = (("SouthHigh", "a.b < -35.0"), ("MidLat", "ABS(a.b) BETWEEN 15.0 AND 35.0"))
sub_tags = ("a", "b", "c", "d", "e")

for b_tag, b_cond in lat_bands:
    for lon in range(0, 360, 40):
        orig_csv = f"gaia_dr4_shell_p2_c{idx:03d}.csv"
        if is_valid_csv(orig_csv):
            idx += 1
            continue
        for k, s_tag in enumerate(sub_tags):
            l_start = lon + k * 8
            l_end = l_start + 8
            cond = f"{b_cond} AND a.l >= {float(l_start)} AND a.l < {float(l_end)}"
            name = f"C{idx:03d}{s_tag}_D2_{b_tag}_L{l_start:03d}-{l_end:03d}"
            out_csv = f"gaia_dr4_shell_p2_c{idx:03d}{s_tag}.csv"
            fine_tasks.append((name, cond, "2.85", "3.50", "1.50", "5.00", out_csv))
        idx += 1

print(f"Total 5-split polling micro-chunks scheduled (240-min timeout): {len(fine_tasks)}")

for name, r_cond, p_min, p_max, pb_min, pb_max, out_csv in fine_tasks:
    if is_valid_csv(out_csv):
        print(f"[{name}] Already exists ({os.path.getsize(out_csv)} bytes). Skipping.")
        continue

    q = base_query.format(region_cond=r_cond, p_min=p_min, p_max=p_max, pb_min=pb_min, pb_max=pb_max)
    for attempt in range(1, 5):
        try:
            print(f"\n[{name}] Attempt {attempt}/4: Launching background job...")
            job = Gaia.launch_job_async(q, background=True, dump_to_file=True, output_format="csv", output_file=out_csv)
            print(f"[{name}] Job ID: {job.jobid} -> Fresh server polling every 15s (max 240 min)...")
            start_t = time.time()
            while True:
                time.sleep(15)
                try:
                    job._phase = None
                    phase = job.get_phase(update=True)
                except Exception:
                    TapPlus.login(Gaia, user=user, password=password)
                    job._phase = None
                    phase = job.get_phase(update=True)
                elapsed = int(time.time() - start_t)
                if phase == "COMPLETED":
                    job.save_results(verbose=False)
                    if is_valid_csv(out_csv):
                        print(f"[{name}] SUCCESS in {elapsed}s! Saved {out_csv} ({os.path.getsize(out_csv)} bytes).")
                    break
                elif phase in ("ERROR", "ABORTED"):
                    raise RuntimeError(f"Server job {phase}")
                elif elapsed > 14400:
                    raise TimeoutError("Exceeded 240 min limit")
            if is_valid_csv(out_csv):
                break
        except Exception as e:
            print(f"[{name}] Retry needed ({e}). Waiting 15s & re-authenticating...")
            time.sleep(15)
            try:
                TapPlus.login(Gaia, user=user, password=password)
            except Exception:
                pass
    time.sleep(2)

print("\nALL 5-SPLIT REMAINING CHUNKS COMPLETED!")
