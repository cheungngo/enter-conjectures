# v1.0 → v2.0 Methodological Audit & Remediation Ledger (`108BvA`–`108BvL`)

All 9 audit findings surfaced during v1.0 review were remediated and verified on live public data in v2.0.0:

| # | Study | v1.0 Audit Finding | v2.0 Remediation Implemented | Empirical Impact |
| :-: | :--- | :--- | :--- | :--- |
| 1 | `108BvA` | `S01_SRL_transcript_architecture.csv` queried `NRG3` (chr10) instead of `SRL` (chr16) | Queried `ENSG00000185739` (`SRL`, `chr16:4,189,369-4,242,283`) | 21/21 true `SRL` transcripts overlap `rs58255304` (`chr16:4239660`) |
| 2 | `108BvB` | `Xenopus_laevis_NCBI` returned `0` for all 15 genes due to `.L`/`.S` suffixes | Stripped `.L`/`.S` allotetraploid suffixes before symbol matching | Recovered `12/15` genes in *X. laevis* (`brca1.L`, `bard1.L`, `nbr1.L`, etc.) |
| 3 | `108BvA` | `GSE257558` `I*`/`A*` polarity uncertain (assumed `I*` = Elderly) | Verified `GSE257558_series_matrix.txt.gz`: `I*` = Infant (7–28m), `A*` = Adult (30–56y) | Fixed sign flip: `SRL` Adult vs Infant $g=-1.516$ ($p=0.0438$), concordant with `GSE97084` |
| 4 | `108BvA`, `108BvF`, `108BvG` | Unpaired Welch tests on paired longitudinal biopsies (`GSE97084`, `GSE330697`) | Implemented `paired_cohens_dz` + paired $t$-tests matched by subject ID (`n=14` older, `16` young, `46` acute pairs) | Older-muscle `SRL` training drop now passes BH-FDR ($d_z=-0.987, p=0.00174, q=0.0116$) |
| 5 | `108BvK` | Pooled all `GSE268218` differentiation timepoints + Tissue into one unpaired test | Stratified `Tissue`, `0h`, and fit timepoint-adjusted OLS (`beta ~ is_aged + C(timepoint)`) | Exposed `Tissue_Aged=10` vs `Tissue_Young=0` confounding: FDR hits dropped `258 -> 0` |
| 6 | `108BvE` | Synthetic Wald `delta_log2FC` mislabeled as `Hedges' g` on CSV & Fig 5 | Relabeled column & plot axis to `delta_log2FC_sen_vs_qui` | Clean statistical provenance |
| 7 | `108BvJ` | Averaged Spearman $r$ (`GSE113957`) with Hedges' $g$ (`GSE97084`) | Converted muscle $g$ to $r_{\text{eq}} = g/\sqrt{g^2+4}$ and plotted separate tissue axes | Revealed clean mitotic-fibroblast (DOWN) vs post-mitotic-muscle (UP) inversion |
| 8 | `108BvD`, `108BvF` | Unadjusted PBMC DNAm; `GSE268487` gene-level vs sample-level test conflation | Added Sex + leukocyte PC1–PC2 adjustment in `108BvD` (`3 -> 0` FDR); verified `TNF=0` raw counts; typed `test_level` in `108BvF` | Prevented composition-driven false positives & cross-level conflation |
| 9 | `108BvH`, `108BvI`, `108BvL` | No CIs/perms in `108BvH`; no `1–5 Mb` TPE-OLD test in `108BvI`; pre-CV Z-scaling in `108BvL` | Added 1,000-iter bootstrap CIs & perm $p$ (`0.840`) in `108BvH`; 1,000-iter `1–5 Mb` TPE-OLD perm (`p=0.001`) + `logCPM` strata in `108BvI`; strictly inside-fold Z-scaler in `108BvL` ($R^2=0.2425$, MAE `20.43y`) | Honest uncertainty calibration + novel TPE-OLD finding + leakage-free CV |
