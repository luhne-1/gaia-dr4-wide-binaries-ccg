import getpass
import os
import time
from astroquery.gaia import Gaia

OUT_DIR = "."
MAX_RETRIES = 6
EDGES = [
    6.67, 6.90, 7.15, 7.40, 7.65, 7.90, 8.15, 8.40, 8.65, 8.90,
    9.15, 9.40, 9.70, 10.00, 11.50, 13.50, 16.50, 20.00,
]
SHELLS = list(zip(EDGES[:-1], EDGES[1:]))

QUERY_TMPL = """
SELECT
    a.source_id AS source_id_1, b.source_id AS source_id_2,
    a.ra AS ra_1, a.dec AS dec_1,
    a.parallax AS parallax_1, a.parallax_error AS parallax_err_1,
    a.pmra AS pmra_1, a.pmra_error AS pmra_err_1,
    a.pmdec AS pmdec_1, a.pmdec_error AS pmdec_err_1,
    a.ruwe AS ruwe_1,
    b.ra AS ra_2, b.dec AS dec_2,
    b.parallax AS parallax_2, b.parallax_error AS parallax_err_2,
    b.pmra AS pmra_2, b.pmra_error AS pmra_err_2,
    b.pmdec AS pmdec_2, b.pmdec_error AS pmdec_err_2,
    b.ruwe AS ruwe_2,
    a.phot_g_mean_mag AS g_mag_1, b.phot_g_mean_mag AS g_mag_2,
    a.bp_rp AS bp_rp_1, b.bp_rp AS bp_rp_2,
    a.l AS gal_l, a.b AS gal_b
FROM gaiadr4.gaia_source AS a
JOIN gaiadr4.gaia_source AS b
  ON 1 = CONTAINS(
      POINT('ICRS', b.ra, b.dec),
      CIRCLE('ICRS', a.ra, a.dec, {rad_deg:.6f})
  )
WHERE a.parallax >= {p_lo}
  AND a.parallax < {p_hi}
  AND b.parallax >= {b_lo}
  AND b.parallax <= {b_hi}
  AND a.source_id < b.source_id
  AND a.parallax_over_error > 20.0
  AND b.parallax_over_error > 8.0
  AND a.ruwe < 1.15
  AND b.ruwe < 1.25
  AND a.bp_rp BETWEEN 0.4 AND 3.2
  AND b.bp_rp BETWEEN 0.4 AND 3.2
  AND (a.phot_g_mean_mag + 5.0 * LOG10(a.parallax / 100.0)) BETWEEN 3.0 AND 14.0
  AND (b.phot_g_mean_mag + 5.0 * LOG10(b.parallax / 100.0)) BETWEEN 3.0 AND 14.0
  AND ABS(a.parallax - b.parallax)
      < 3.0 * SQRT(POWER(a.parallax_error, 2) + POWER(b.parallax_error, 2))
  AND (3600.0 * DISTANCE(POINT('ICRS', a.ra, a.dec), POINT('ICRS', b.ra, b.dec)))
      * (1000.0 / (0.5 * (a.parallax + b.parallax))) BETWEEN 12000.0 AND 30000.0
"""

def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    user = input("Gaia Archive User (Enter to skip login): ").strip()
    if user:
        pwd = getpass.getpass("Gaia Archive Password: ")
        Gaia.login(user=user, password=pwd)
    Gaia.ROW_LIMIT = -1

    for i, (p_lo, p_hi) in enumerate(SHELLS, start=1):
        out = os.path.join(OUT_DIR, f"gaia_vol_low_a_{i:02d}.csv")
        if os.path.exists(out) and os.path.getsize(out) > 64:
            print(f"[skip {i:02d}/{len(SHELLS)}] {out}")
            continue
        rad_deg = (30000.0 * p_hi) / (3600.0 * 1000.0)
        q = QUERY_TMPL.format(
            p_lo=p_lo, p_hi=p_hi,
            b_lo=round(p_lo - 0.5, 3), b_hi=round(p_hi + 0.5, 3),
            rad_deg=rad_deg,
        )
        for attempt in range(1, MAX_RETRIES + 1):
            t0 = time.time()
            print(f"[run  {i:02d}/{len(SHELLS)} try {attempt}/{MAX_RETRIES}] parallax [{p_lo:.2f}, {p_hi:.2f}) ...", flush=True)
            try:
                job = Gaia.launch_job_async(q, dump_to_file=True, output_format="csv", output_file=out)
                print(f"[done {i:02d}/{len(SHELLS)}] saved in {time.time() - t0:.1f}s (job={job.jobid})", flush=True)
                time.sleep(3.0)
                break
            except Exception as exc:
                if os.path.exists(out):
                    os.remove(out)
                print(f"[fail {i:02d}/{len(SHELLS)} try {attempt}/{MAX_RETRIES}] {exc}", flush=True)
                if attempt < MAX_RETRIES:
                    time.sleep(15.0 * attempt)

if __name__ == "__main__":
    main()
