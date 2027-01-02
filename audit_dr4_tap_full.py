import os, time, getpass
import numpy as np
import pandas as pd
from astroquery.gaia import Gaia

INPUT_CSV = "gaia_dr4_n12179_with_rv.csv"
OUT_CLEAN_CSV = "gaia_dr4_tap_strict_clean_pairs.csv"
OUT_AUDIT_CSV = "gaia_dr4_tap_audit_detail.csv"

def query_batch_forever(adql):
    attempt = 0
    while True:
        attempt += 1
        try:
            job = Gaia.launch_job(adql)
            return job.get_results().to_pandas()
        except Exception:
            wait = min(15, 3 * attempt)
            print(f" [混雑待機 {wait}s]", end="", flush=True)
            time.sleep(wait)

def main():
    pairs = pd.read_csv(INPUT_CSV)
    id_cols = [c for c in pairs.columns if 'source_id' in c.lower()][:2]
    c1, c2 = id_cols[0], id_cols[1]
    all_ids = np.unique(np.concatenate([pairs[c1].values, pairs[c2].values]))

    user = input("Gaia User ID: ")
    pw = getpass.getpass("Gaia Password: ")
    Gaia.login(user=user, password=pw)

    done_ids = set()
    if os.path.exists(OUT_AUDIT_CSV):
        done_ids = set(pd.read_csv(OUT_AUDIT_CSV)['source_id'].values)

    rem_ids = [sid for sid in all_ids if sid not in done_ids]
    batch_size = 500
    total_batches = (len(rem_ids) + batch_size - 1) // batch_size
    print(f"未取得 {len(rem_ids)} 天体を {total_batches} バッチで取得します...\n")

    for i in range(total_batches):
        batch = rem_ids[i * batch_size : (i + 1) * batch_size]
        id_str = ",".join(map(str, batch))
        print(f"[バッチ {i+1}/{total_batches}] 取得中...", end="", flush=True)

        adql = f"""
        SELECT g.source_id,
               g.ruwe, g.astrometric_excess_noise,
               g.ipd_frac_multi_peak, g.ipd_gof_harmonic_amplitude,
               g.rv_renormalised_gof, g.rv_assumed_sb2,
               n1.source_id AS nss_orb, n2.source_id AS nss_acc, n3.source_id AS nss_spec,
               n4.source_id AS nss_mult_orb, n5.source_id AS nss_mult,
               n6.source_id AS nss_res, n7.source_id AS nss_vim
        FROM gaiadr4.gaia_source AS g
        LEFT JOIN gaiadr4.nss_two_body_orbit AS n1 ON g.source_id = n1.source_id
        LEFT JOIN gaiadr4.nss_acceleration_astro AS n2 ON g.source_id = n2.source_id
        LEFT JOIN gaiadr4.nss_non_linear_spectro AS n3 ON g.source_id = n3.source_id
        LEFT JOIN gaiadr4.nss_multiple_orbits AS n4 ON g.source_id = n4.source_id
        LEFT JOIN gaiadr4.nss_multiplicity AS n5 ON g.source_id = n5.source_id
        LEFT JOIN gaiadr4.nss_resolved_pair AS n6 ON g.source_id = n6.source_id
        LEFT JOIN gaiadr4.nss_vim_fl AS n7 ON g.source_id = n7.source_id
        WHERE g.source_id IN ({id_str})
        """
        df_b = query_batch_forever(adql)
        df_b.to_csv(OUT_AUDIT_CSV, mode='a', header=not os.path.exists(OUT_AUDIT_CSV), index=False)
        print(f" 完了 ({len(df_b)} 件)")
        time.sleep(0.5)

    df = pd.read_csv(OUT_AUDIT_CSV).drop_duplicates(subset=['source_id'])
    df.to_csv(OUT_AUDIT_CSV, index=False)

    nss_cols = ['nss_orb', 'nss_acc', 'nss_spec', 'nss_mult_orb', 'nss_mult', 'nss_res', 'nss_vim']
    cond_nss = df[nss_cols].isna().all(axis=1)
    cond_sb2 = ~df['rv_assumed_sb2'].fillna(False).astype(bool)
    cond_ipd = (df['ipd_frac_multi_peak'].fillna(0) <= 2) & (df['ipd_gof_harmonic_amplitude'].fillna(0) < 0.1)
    cond_astro = (df['ruwe'].fillna(99) < 1.15) & (df['astrometric_excess_noise'].fillna(0) < 0.5)
    cond_rv = df['rv_renormalised_gof'].isna() | (df['rv_renormalised_gof'] < 4.0)

    df['is_strict_clean'] = cond_nss & cond_sb2 & cond_ipd & cond_astro & cond_rv
    clean_ids = set(df[df['is_strict_clean']]['source_id'].values)

    clean_pairs = pairs[pairs[c1].isin(clean_ids) & pairs[c2].isin(clean_ids)].copy()
    clean_pairs.to_csv(OUT_CLEAN_CSV, index=False)
    print(f"\n完了！ 元のペア: {len(pairs)} 組 -> 厳格監査クリーンペア: {len(clean_pairs)} 組 ({OUT_CLEAN_CSV})")

if __name__ == "__main__":
    main()

