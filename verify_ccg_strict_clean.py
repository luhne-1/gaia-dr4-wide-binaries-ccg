import numpy as np
import pandas as pd

# 物理定数（Paper I v1.2.0 準拠・独自パラメータ一切なし）
G_AU_KMS2_MSUN = 887.116   # G in AU * (km/s)^2 / M_sun
C_KMS = 299792.458         # 光速 [km/s]
H0_SI = 67.4 * 1000.0 / 3.085677581491367e22  # Planck 2018 H0 [1/s]
A0_SI = (C_KMS * 1000.0 * H0_SI) / (2.0 * np.pi) # a0 = cH0 / (2pi) [m/s^2]
AU_M = 1.495978707e11

def compute_profile(df, label):
    # Paper I 標準の品質フィルタ（v_2d, m_tot, s_au 有限かつ S/N 条件）
    sub = df[
        np.isfinite(df['s_au']) & np.isfinite(df['m_tot']) & np.isfinite(df['v_2d']) &
        (df['s_au'] >= 2000) & (df['s_au'] <= 30000) & (df['m_tot'] > 0)
    ].copy()

    # ニュートン円軌道基準速度 v_circ [km/s] と正規化速度 v_tilde
    v_circ = np.sqrt(G_AU_KMS2_MSUN * sub['m_tot'].values / sub['s_au'].values)
    sub['v_tilde'] = sub['v_2d'].values / v_circ
    sub['v_tilde_err'] = sub['sigma_v2d'].values / v_circ

    # 異常値（非束縛・偶然のすれ違い v_tilde > 3.0）を除外（Paper I 標準）
    sub = sub[(sub['v_tilde'] > 0) & (sub['v_tilde'] < 3.0) & (sub['v_tilde_err'] < 0.5)].copy()

    # 内部ニュートン重力加速度 g_N [m/s^2] と z = g_N / a0
    r_m = sub['s_au'].values * AU_M
    m_kg = sub['m_tot'].values * 1.98847e30
    g_N = 6.67430e-11 * m_kg / (r_m ** 2)
    sub['z'] = g_N / A0_SI

    # 理論予言ブースト関数: Gamma(z) = 1 / mu(z) = 4(1+z) / (3+4z)
    # 投影速度比の予測は sqrt(Gamma(z))
    sub['gamma_ccg'] = 4.0 * (1.0 + sub['z']) / (3.0 + 4.0 * sub['z'])
    sub['v_ratio_ccg'] = np.sqrt(sub['gamma_ccg'])

    print(f"============================================================")
    print(f"【{label}】 有効束縛ペア数 N = {len(sub)}")
    print(f"============================================================")

    # 分離距離ビンごとの比較（コントロール領域 vs 低加速度領域）
    bins = [2000, 5000, 8000, 12000, 18000, 30000]
    bin_labels = ["2-5 kAU (Newton Ctrl)", "5-8 kAU (Transition)", "8-12 kAU (Low-g 1)", "12-18 kAU (Low-g 2)", "18-30 kAU (Deep Low-g)"]

    # コントロール領域 (2-5 kAU) の中央値を基準 (1.000) として幾何学的投影因子を規格化
    ctrl = sub[(sub['s_au'] >= 2000) & (sub['s_au'] < 5000)]
    norm_factor = np.median(ctrl['v_tilde'])

    chi2_newton = 0.0
    chi2_ccg = 0.0
    n_bins_test = 0

    print(f"{'分離距離ビン':<24} | {'ペア数':>6} | {'実測速度比':>10} | {'誤差(SEM)':>9} | {'Newton予測':>10} | {'CCG2.0予測':>10}")
    print("-" * 82)

    for i in range(len(bins) - 1):
        b_sub = sub[(sub['s_au'] >= bins[i]) & (sub['s_au'] < bins[i+1])]
        n_b = len(b_sub)
        if n_b < 10:
            continue
        obs_ratio = np.median(b_sub['v_tilde']) / norm_factor
        # ブートストラップ標準誤差 (1000回)
        rng = np.random.default_rng(42)
        boot_meds = [np.median(rng.choice(b_sub['v_tilde'].values, size=n_b, replace=True)) / norm_factor for _ in range(1000)]
        sem = np.std(boot_meds)

        pred_newton = 1.000
        pred_ccg = np.median(b_sub['v_ratio_ccg'])

        print(f"{bin_labels[i]:<24} | {n_b:6d} | {obs_ratio:10.4f} | {sem:9.4f} | {pred_newton:10.4f} | {pred_ccg:10.4f}")

        if i > 0:  # コントロール領域以外の4ビンで chi^2 を評価
            chi2_newton += ((obs_ratio - pred_newton) / sem) ** 2
            chi2_ccg += ((obs_ratio - pred_ccg) / sem) ** 2
            n_bins_test += 1

    # 低加速度全体 (12 - 30 kAU) の統合ブースト率と有意度 (sigma)
    low_g = sub[(sub['s_au'] >= 12000) & (sub['s_au'] <= 30000)]
    n_lg = len(low_g)
    lg_ratio = np.median(low_g['v_tilde']) / norm_factor
    rng = np.random.default_rng(42)
    lg_boots = [np.median(rng.choice(low_g['v_tilde'].values, size=n_lg, replace=True)) / norm_factor for _ in range(2000)]
    lg_sem = np.std(lg_boots)
    boost_pct = (lg_ratio - 1.0) * 100.0
    sigma_vs_newton = (lg_ratio - 1.0) / lg_sem
    pred_lg_ccg = np.median(low_g['v_ratio_ccg'])

    print("-" * 82)
    print(f"低加速度領域 (12-30 kAU, N={n_lg}):")
    print(f"  実測速度比     = {lg_ratio:.4f} ± {lg_sem:.4f} (ブースト率: {boost_pct:+.2f}%)")
    print(f"  CCG 2.0 ゼロパラメータ理論予測 = {pred_lg_ccg:.4f} (ブースト率: {(pred_lg_ccg-1)*100:+.2f}%)")
    print(f"  Newton棄却有意度 = {sigma_vs_newton:.2f} σ")
    print(f"  4ビン適合度 χ² : Newton = {chi2_newton:.2f} vs CCG 2.0 = {chi2_ccg:.2f} (Δχ² = {chi2_newton - chi2_ccg:+.2f})\n")

def main():
    df_orig = pd.read_csv("gaia_dr4_n12179_with_rv.csv")
    df_clean = pd.read_csv("gaia_dr4_tap_strict_clean_pairs.csv")

    compute_profile(df_orig, "監査前サンプル (v1.2.0 基準)")
    compute_profile(df_clean, "DR4 全NSS・SB2・IPD・RV 厳格監査後 (v1.3.0 本丸)")

    # 除外内訳のサマリー出力
    audit = pd.read_csv("gaia_dr4_tap_audit_detail.csv")
    nss_cols = ['nss_orb', 'nss_acc', 'nss_spec', 'nss_mult_orb', 'nss_mult', 'nss_res', 'nss_vim']
    print("============================================================")
    print("【DR4 除外天体の内訳監査 (全26,484天体中)】")
    print("============================================================")
    print(f"  1. 公式NSSカタログ該当 (軌道/加速/多重/分解ペア): {(~audit[nss_cols].isna().all(axis=1)).sum()} 天体")
    print(f"  2. 二重線分光連星フラグ (rv_assumed_sb2 == True)  : {audit['rv_assumed_sb2'].fillna(False).astype(bool).sum()} 天体")
    print(f"  3. 画像二重ピーク・楕円歪み (IPD異常)             : {((audit['ipd_frac_multi_peak'].fillna(0) > 2) | (audit['ipd_gof_harmonic_amplitude'].fillna(0) >= 0.1)).sum()} 天体")
    print(f"  4. 軌道超過ノイズ・RUWE異常                       : {((audit['ruwe'].fillna(99) >= 1.15) | (audit['astrometric_excess_noise'].fillna(0) >= 0.5)).sum()} 天体")
    print(f"  5. 66ヶ月視線速度時系列の変動 (rv_gof >= 4.0)     : {(audit['rv_renormalised_gof'].fillna(0) >= 4.0).sum()} 天体")

if __name__ == "__main__":
    main()
