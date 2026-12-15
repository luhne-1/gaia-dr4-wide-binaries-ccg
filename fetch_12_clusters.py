import os
import time
import getpass
from astroquery.gaia import Gaia
from astroquery.utils.tap.core import TapPlus

user = input("ESA Username: ")
password = getpass.getpass("ESA Password: ")
TapPlus.login(Gaia, user=user, password=password)
print("Direct TAP Server Login OK!")

# (Name, CSV filename, RA_deg, Dec_deg, Radius_deg, Plx_min, Plx_max, pmra0, pmdec0, pm_rad2)
extra_clusters = (
    ("Praesepe (M44)",        "gaia_dr4_praesepe_tails.csv",  130.10,  19.67, 15.0, 4.0,  7.0, -36.0, -12.9, 36.0),
    ("Blanco 1",              "gaia_dr4_blanco1_tails.csv",     1.05, -29.93, 14.0, 3.2,  5.5,  18.7,   2.6, 25.0),
    ("Alpha Persei (Mel 20)", "gaia_dr4_alphaper_tails.csv",   51.60,  49.00, 16.0, 4.5,  7.5,  22.8, -25.4, 36.0),
    ("IC 2391 (Omicron Vel)", "gaia_dr4_ic2391_tails.csv",    130.13, -53.03, 15.0, 5.5,  8.5, -24.6,  23.3, 36.0),
    ("IC 2602 (Theta Car)",   "gaia_dr4_ic2602_tails.csv",    160.60, -64.40, 15.0, 5.5,  8.5, -17.8,  10.7, 36.0),
    ("NGC 2516",              "gaia_dr4_ngc2516_tails.csv",   119.52, -60.75, 11.0, 1.9,  3.1,  -4.7,  11.2, 16.0),
    ("NGC 3532",              "gaia_dr4_ngc3532_tails.csv",   166.40, -58.73, 10.0, 1.6,  2.7, -10.4,   5.2, 16.0),
    ("Stock 2",               "gaia_dr4_stock2_tails.csv",     33.75,  59.27, 12.0, 2.0,  3.5,  15.9, -13.7, 16.0),
    ("NGC 752",               "gaia_dr4_ngc752_tails.csv",     29.42,  37.78, 10.0, 1.7,  2.9,   9.8, -11.7, 12.0)
)

for cname, out_csv, ra0, dec0, rad, pmin, pmax, pmr0, pmd0, pmr2 in extra_clusters:
    if os.path.exists(out_csv) and os.path.getsize(out_csv) > 512:
        print(f"[{cname}] Already exists. Skipping.")
        continue

    query = f"""
    SELECT source_id, ra, dec, parallax, parallax_error,
           pmra, pmra_error, pmdec, pmdec_error,
           radial_velocity, radial_velocity_error,
           phot_g_mean_mag AS g_mag, bp_rp, l AS gal_l, b AS gal_b
    FROM gaiadr4.gaia_source
    WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra0}, {dec0}, {rad})) = 1
      AND parallax BETWEEN {pmin} AND {pmax}
      AND parallax_over_error > 15.0
      AND ruwe < 1.25
      AND POWER(pmra - ({pmr0}), 2) + POWER(pmdec - ({pmd0}), 2) < {pmr2}
    """
    print(f"\n[{cname}] Submitting Gaia DR4 cluster query...")
    job = Gaia.launch_job_async(query, background=True, dump_to_file=True, output_format="csv", output_file=out_csv)
    print(f"[{cname}] Job ID: {job.jobid} -> Polling every 10s...")
    t0 = time.time()
    while True:
        time.sleep(10)
        phase = job.get_phase(update=True)
        if phase == "COMPLETED":
            job.save_results(verbose=False)
            print(f"[{cname}] SUCCESS in {int(time.time() - t0)}s! Saved {out_csv} ({os.path.getsize(out_csv)} bytes).")
            break
        elif phase in ("ERROR", "ABORTED"):
            print(f"[{cname}] Failed with status {phase}.")
            break

print("\nALL 12 OPEN CLUSTERS DATASET READY!")
