# CCG 2.0 論文 I：Gaia DR4 超広角連星による計算複雑性重力（CCG 2.0）の検証 [v1.2.0]

論文 I（v1.2.0）（K. Nagata, 2026）の公式再現リポジトリおよび研究レジュメです。
公式 Zenodo Concept DOI: 10.5281/zenodo.25059221

## 概要と主要な実証結果

本リポジトリは、孤立した Gaia DR4 超広角連星を用いて、有界スカラー計算複雑性重力 2.0（CCG 2.0）を検証するための位置天文学パイプラインおよび統計監査スクリプトを収録しています。
- **サンプル構築:** Gaia DR4 の位置天文学カタログスライスを統合し、重複除去（78,934組）および厳格な孤立条件・主系列リッジカットを経て、$N = 12,179$ 組の精査済み孤立連星（投影分離距離 $2,000 \le s \le 30,000\;\mathrm{AU}$）を抽出しました。
- **等方的な相転移（$\Gamma_{\mathrm{th}} = 4/3$）:** 低加速度領域（$12\text{--}30\;\mathrm{kAU}$ 対 $2\text{--}7\;\mathrm{kAU}$）において、軌道速度は $a_0$ 以下で $+12.57\% \pm 1.93\%$（$+6.50\sigma$）の等方的なブーストを示します（異方性 $\Delta_{\perp-\parallel} = -0.38\% \pm 3.18\%$）。自由パラメータゼロ（$k=0$）のモデル間比較では、厳密なホログラフィック遷移則 $\mu(z) = (3+4z)/[4(1+z)]$ が $\chi^2 = 10.56$（$p = 0.23$）を達成し、純粋ニュートン重力（$\chi^2 = 90.04$）、天の川銀河の外部場効果 $g_{\mathrm{ext}} = 1.8\,a_0$ を含む標準 MOND（$\chi^2 = 68.47$）、および外部場効果なし MOND（$\chi^2 = 1162.97$）を圧倒しました。
- **同体積距離コントロール（$50\text{--}150\;\mathrm{pc}$）:** 体積制限シェル内（総数 $N = 4,567$、低加速度ペア $N_{\mathrm{low}} = 629$）でも速度ブーストは $+9.84\% \pm 3.86\%$（$+2.55\sigma$、KS検定 $p = 0.268$）として持続し、純粋ニュートン重力（$\chi^2 = 22.65$）や標準 MOND（$\chi^2 = 20.83$）に対し $\chi^2 = 8.74$ を達成しました。
- **系統誤差および順方向モデリング監査:** 速度分布の全体形状監査（PDF/CDF）および3次元ケプラー順方向モデリングにより、未解決階層三重星仮説（$f_{\mathrm{triple}} = 11.5\%$）を $\Delta\ln\mathcal{L} = +106.84$、自由な軌道離心率べき乗則 $f(e) \propto e^\alpha$（$k=1$）を $\Delta\ln\mathcal{L} = +141.85$、両者の同時最適化（$k=2$）を $\Delta\ln\mathcal{L} = +67.21$ で棄却しました。さらに、測光金属量（$\Delta M_G$）、銀河運動学的年齢（$V_{\mathrm{tan}}$）、3次元視線速度（RV）、および視差整合性の各コントロールにより、結果の堅牢性を確認しました。

## 視覚的検証（図表一覧）

![Full Sample Velocity Ratio](gaia_dr4_full_2k_30k_updated.png)
- **Figure 1:** 投影分離距離 $2,000 \sim 30,000\;\mathrm{AU}$ にわたる、無パラメータ（$k=0$）4モデルの正規化軌道速度ブースト比較プロファイル。

![Full Sample Distribution Duel](paper1_distribution_duel.png)
- **Figure 2:** 全サンプル（$N_{\mathrm{low}} = 4,200$）における正規化速度 $\tilde{v}$ の PDF および CDF 形状比較（純粋ニュートン、ニュートン＋11.5%三重星、CCG 2.0）。

![Same-Volume Distribution Duel](paper1_distribution_duel_50_150pc.png)
- **Figure 3:** 同体積サンプル（$50\text{--}150\;\mathrm{pc}$, $N_{\mathrm{low}} = 629$）における速度分布対決（CCG 2.0 のみ KS 検定 $p = 0.268$ で整合）。

![Same-Volume Distance Control](gaia_dr4_same_volume_50_150pc.png)
- **Figure 4:** 同体積コントロール（$50\text{--}150\;\mathrm{pc}$）における距離非依存の重力増強の確認。

## 再現手順

1. 必要パッケージのインストール: `pip install numpy pandas scipy matplotlib`
2. メイン検証スクリプトの実行: `python reproduce_paper1.py`

## CCG 2.0 シリーズ全体構成（Concept DOIs）

1. Paper I (Gaia DR4): 10.5281/zenodo.25059221
2. Paper II (JWST High-$z$): 10.5281/zenodo.25097900
3. Paper III (SPARC Halos): 10.5281/zenodo.25293043
4. Paper IV (Statistical Mechanics): 10.5281/zenodo.25332628
5. Paper V (CMB Boltzmann): 10.5281/zenodo.25412850

## AI支援および透明性に関する開示（AI Assistance & Transparency Disclosure）

本研究シリーズ（理論定式化、LaTeX原稿、および Python/C 検証パイプラインを含む）は、大規模言語モデル（LLM）を用いた人間とAIの反復的な協働ワークフローを通じて開発されました。人間の著者が中核的な概念の方向性を着想し、マルチスケール検証戦略を主導してデータ解析パイプラインを実行し、AIツールが数式導出、CLASSボルツマンコードの実装、および原稿執筆を支援しました。すべてのデータ、スクリプト、および再現パイプラインは、コミュニティによる独立した検証と探究のためにここで公開されています。
