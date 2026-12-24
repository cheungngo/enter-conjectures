import hashlib, json, re, sys, unittest
from pathlib import Path
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))
from enter_conjectures.pipeline_108B import (
    GOVERNANCE, bh_fdr, hedges_g, hedges_g_to_r, paired_cohens_dz, score_module_z, ols_coef_p
)
from enter_conjectures.suite_108cv import core_108cv as C108


class TestEnterConjecturesV2(unittest.TestCase):
    def test_governance_locks(self):
        self.assertEqual(GOVERNANCE["framework"], "ENTER-SIS 4.0")
        self.assertEqual(GOVERNANCE["bar_increment"], 0)
        self.assertIn("bot_MISS != 0.0", GOVERNANCE["bot_miss_policy"])

    def test_bh_fdr_monotonic(self):
        q = bh_fdr([0.001, 0.01, 0.04, 0.5, np.nan])
        self.assertTrue(q[0] <= q[1] <= q[2] <= q[3])
        self.assertTrue(np.isnan(q[4]))

    def test_paired_cohens_dz_detects_shift(self):
        pre = np.array([10.0, 11.0, 12.0, 13.0, 14.0, 15.0])
        post = pre - np.array([1.2, 1.0, 1.3, 1.1, 1.2, 1.0])
        dz, se, p, n = paired_cohens_dz(post, pre)
        self.assertEqual(n, 6)
        self.assertLess(dz, -5.0)
        self.assertLess(p, 1e-4)

    def test_hedges_g_to_r_bounds(self):
        self.assertAlmostEqual(hedges_g_to_r(0.0), 0.0)
        self.assertGreater(hedges_g_to_r(2.0), 0.7)
        self.assertLess(hedges_g_to_r(-2.0), -0.7)

    def test_xenopus_laevis_homoeolog_strip(self):
        raw = ["brca1.L", "bard1.L", "rad51.L", "rad51.S", "tp53bp1.S"]
        stripped = [re.sub(r"\.[LS]$", "", s, flags=re.I).upper() for s in raw]
        self.assertEqual(stripped, ["BRCA1", "BARD1", "RAD51", "RAD51", "TP53BP1"])

    def test_leakage_free_module_z(self):
        df = pd.DataFrame({
            "tr1": [1.0, 10.0], "tr2": [2.0, 20.0], "tr3": [3.0, 30.0],
            "te1": [100.0, 1000.0],
        }, index=["G1", "G2"])
        z_fit = score_module_z(df, ["G1", "G2"], fit_cols=["tr1", "tr2", "tr3"])
        self.assertAlmostEqual(float(z_fit[["tr1", "tr2", "tr3"]].mean()), 0.0, places=6)
        self.assertGreater(float(z_fit["te1"]), 50.0)

    def test_ols_coef_p_confounder_adjustment(self):
        rng = np.random.default_rng(7)
        tp = np.array([0]*10 + [1]*10, dtype=float)
        age = np.array([0]*8 + [1]*2 + [0]*2 + [1]*8, dtype=float)
        y = 5.0 * tp + rng.normal(0, 0.1, size=20)
        X = np.column_stack([np.ones(20), age, tp])
        beta, se, p = ols_coef_p(X, y, coef_idx=1)
        self.assertGreater(p, 0.05)


class TestSuite108CvV21AuditFixes(unittest.TestCase):
    RES_108CV = REPO_ROOT / "results" / "108Cv"

    def test_fix1_108cvO_verified_centenarian_split(self):
        meta = pd.read_csv(self.RES_108CV / "108CvO_Exceptional_Longevity_Immune/108CvO_GSE276957_metadata.csv")
        self.assertIn("verified_el_100plus", meta.columns)
        self.assertEqual(int(meta["verified_el_100plus"].sum()), 16)
        self.assertEqual(int((~meta["verified_el_100plus"]).sum()), 9)
        df = pd.read_csv(self.RES_108CV / "108CvO_Exceptional_Longevity_Immune/108CvO_GSE276957_290cpg_diffmeth.csv")
        self.assertIn("fdr_sex_adj", df.columns)
        nfkb_old = df[df["Probe_ID"] == "cg13727808"]
        self.assertGreater(float(nfkb_old["p_val"].iloc[0]), 0.5)
        self.assertEqual(df.iloc[0]["Probe_ID"], "cg07281781")
        self.assertEqual(df.iloc[0]["gene"], "PDCD1")

    def test_fix2_108cvS_pediatric_calibration_and_zstd_transfer(self):
        df = pd.read_csv(self.RES_108CV / "108CvS_LeakageFree_BioAge_Clock/108CvS_external_validation_GSE226189_and_HGPS.csv")
        for col in ("Zstd_Transfer_MAE", "Zstd_Transfer_Pearson_r", "HGPS_pediatric_calibrated_accel_yrs", "HGPS_vs_PedCtrl_p"):
            self.assertIn(col, df.columns)
        m3 = df[df["model"] == "M3_Combined_Mean_Disp_Ridge"].iloc[0]
        self.assertLess(float(m3["Zstd_Transfer_MAE"]), 25.0)
        self.assertLess(float(m3["HGPS_pediatric_calibrated_accel_yrs"]), float(m3["HGPS_mean_age_accel_yrs"]))

    def test_fix3_108cvB_atp_synthase_alias_recovery(self):
        legacy_idx = pd.Index(["ATP5A1", "ATP5B", "ATP5C1", "ATP5D", "ATP5E", "ATP5F1", "ATP5G1", "ATP5H", "ATP5J", "ATP5O"])
        resolved = C108.resolve_genes(legacy_idx, C108.PROTEIN_COMPLEXES_15["ATP_Synthase"])
        self.assertEqual(len(resolved), 10)
        df = pd.read_csv(self.RES_108CV / "108CvB_Complex_Ageing/108CvB_15complex_coordination_atlas.csv")
        atp = df[df["complex"] == "ATP_Synthase"]
        self.assertTrue((atp["n_subunits"] == 10).all())
        self.assertTrue(atp["imbalance_p"].notna().all())

    def test_fix4_108cvP_a24_no_self_collinearity(self):
        df = pd.read_csv(self.RES_108CV / "108CvP_Familial_Longevity/108CvP_leiden_familial_longevity_30modules.csv")
        a24 = df[df["module"] == "A24_Immune_Differentiation"].iloc[0]
        self.assertEqual(a24["model_covariates"], "age+sex")
        self.assertGreater(abs(float(a24["offspring_adj_beta"])), 1e-4)
        self.assertGreater(float(a24["offspring_adj_se"]), 1e-3)

    def test_fix5_108cvT_true_exercise_reversal_gate(self):
        df = pd.read_csv(self.RES_108CV / "108CvT_30Module_Resilience_Atlas/108CvT_30Module_Resilience_Atlas.csv")
        self.assertIn("is_true_exercise_reversal", df.columns)
        a28 = df[df["module"] == "A28_Cellular_Senescence"].iloc[0]
        self.assertFalse(bool(a28["is_true_exercise_reversal"]))
        true_mods = set(df.loc[df["is_true_exercise_reversal"], "module"])
        self.assertTrue({"A16_OXPHOS", "A27_Cellular_Proliferation", "A08_Nuclear_Lamina"}.issubset(true_mods))

    def test_fix6_108cvE_clean_strata_schema(self):
        df = pd.read_csv(self.RES_108CV / "108CvE_Calcium_Epigenetics/108CvE_epigenetic_memory_classification.csv")
        self.assertNotIn("db_Tissue", df.columns)
        self.assertNotIn("db_10d", df.columns)
        for col in ("db_0h", "q_0h", "db_72h", "q_72h", "db_7d", "q_7d"):
            self.assertIn(col, df.columns)
            self.assertFalse(df[col].isna().all())

    def test_108cv_sha256_manifest_integrity(self):
        mp = self.RES_108CV / "SHA256_MANIFEST.json"
        manifest = json.loads(mp.read_text())
        self.assertGreaterEqual(len(manifest), 71)
        for rel, meta in manifest.items():
            fp = self.RES_108CV / rel
            self.assertTrue(fp.exists(), f"Missing {rel}")
            self.assertEqual(hashlib.sha256(fp.read_bytes()).hexdigest(), meta["sha256"], f"Hash mismatch: {rel}")



class TestSuite108DvAnd108Fv3Audit(unittest.TestCase):
    ROOT = Path(__file__).resolve().parents[1]
    RES_108DV = ROOT / "results" / "108Dv"
    RES_108F = ROOT / "results" / "108F"
    SRC_108DV = ROOT / "src" / "enter_conjectures" / "suite_108dv"
    SRC_108F = ROOT / "src" / "enter_conjectures" / "suite_108f"

    def test_fix_d1_d2_108dv_notebook_and_modules_compile(self):
        nb = json.loads((self.ROOT / "notebooks" / "Programme_108Dv_20Studies.ipynb").read_text())
        for i, cell in enumerate(nb["cells"]):
            if cell["cell_type"] == "code":
                src = "".join(cell["source"])
                clean = "\n".join(l for l in src.splitlines() if not l.lstrip().startswith(("!", "%")))
                compile(clean, f"108dv_cell_{i}.py", "exec")
        for fn in ("core_108dv.py", "run_part1_108dv.py", "run_part2_108dv.py", "finalize_108dv.py"):
            code = (self.SRC_108DV / fn).read_text()
            compile(code, fn, "exec")
            self.assertNotIn("/working_dir/", code, f"Hardcoded container path in {fn}")

    def test_108dv_verified_ledger_and_boundaries(self):
        summary = json.loads((self.RES_108DV / "EC2026_108Dv_VERIFIED_SUMMARY.json").read_text())
        expected_ids = [f"108Dv{chr(ord('A') + i)}" for i in range(20)]
        for sid in expected_ids:
            self.assertIn(sid, summary)
        bounds = pd.read_csv(self.RES_108DV / "EC2026_108Dv_BOUNDARY_LEDGER.csv")
        self.assertEqual(len(bounds), 5)

    def test_fix_f1_108fvH_and_108fvN_gse268487_live_populated(self):
        dfH = pd.read_csv(self.RES_108F / "108FvH_repeat_rna_senescence/108FvH_GSE109700_lamina_ifn_progression.csv")
        self.assertTrue(dfH["GSE268487_Sen_vs_Qui_g"].notna().all())
        self.assertTrue(dfH["GSE268487_Sen_vs_Qui_fdr"].notna().all())
        lam = dfH[dfH["module"] == "A08_Nuclear_Lamina"].iloc[0]
        self.assertLess(float(lam["GSE268487_Sen_vs_Qui_g"]), -2.0)

        dfN = pd.read_csv(self.RES_108F / "108FvN_polyamine_trigger_heterogeneity/108FvN_polyamine_cross_trigger.csv")
        g268 = dfN[dfN["context"].str.startswith("GSE268487")]
        self.assertEqual(len(g268), 20)
        self.assertTrue((g268["n_genes"] >= 1).all())
        self.assertTrue(g268["g"].notna().all())

        het = pd.read_csv(self.RES_108F / "108FvN_polyamine_trigger_heterogeneity/108FvN_polyamine_heterogeneity.csv")
        self.assertTrue((het["n_contexts"] == 6).all())
        cat = het[het["module"] == "Catabolism"].iloc[0]
        self.assertFalse(bool(cat["sign_consistent"]))

    def test_fix_f2_108fvQ_paired_gse8479_batch_flag_and_gse5086_clean(self):
        dfQ = pd.read_csv(self.RES_108F / "108FvQ_exercise_module_replication/108FvQ_exercise_age_replication.csv")
        self.assertNotIn("GSE5086_age_r", dfQ.columns)
        self.assertIn("GSE8479_ex_paired_dz_n14", dfQ.columns)
        self.assertTrue((dfQ["GSE8479_ex_batch_flag"] == "BATCH_CONFOUNDED_CHIP_COLLINEAR").all())
        self.assertTrue(dfQ["GSE8479_ex_paired_dz_n14"].notna().all())

    def test_fix_f3_108fvA_effect_metric_schema(self):
        dfA = pd.read_csv(self.RES_108F / "108FvA_atp_synthase_proteomics/108FvA_mito_complex_proteomics.csv")
        self.assertIn("effect_metric", dfA.columns)
        self.assertIn("abund_effect", dfA.columns)
        self.assertNotIn("abund_spearman_r", dfA.columns)
        sp = dfA[dfA["effect_metric"] == "spearman_r"]
        self.assertTrue((sp["abund_effect"].abs() <= 1.0).all())
        hg = dfA[dfA["effect_metric"] == "hedges_g"]
        self.assertGreater(len(hg), 0)

    def test_fix_f4_108fvR_baseline_note_and_portable_code(self):
        dfR = pd.read_csv(self.RES_108F / "108FvR_physical_function_benchmark/108FvR_physical_function_cv.csv")
        self.assertIn("baseline_note", dfR.columns)
        base = dfR[dfR["model"] == "Baseline_BatchOnly"].iloc[0]
        self.assertIn("SMALL_N_FOLD_PRIOR_ARTIFACT", str(base["baseline_note"]))
        p4_code = (self.SRC_108F / "run_phase4_and_package.py").read_text()
        self.assertIn("mean_fold_auc", p4_code)
        self.assertNotIn("/working_dir/", p4_code)

    def test_108f_sha256_manifest_integrity(self):
        mp = self.RES_108F / "SHA256_MANIFEST_108F.json"
        data = json.loads(mp.read_text())
        files = data["files"]
        self.assertGreaterEqual(len(files), 50)
        for rel, meta in files.items():
            fp = self.RES_108F / rel
            self.assertTrue(fp.exists(), f"Missing {rel}")
            self.assertEqual(hashlib.sha256(fp.read_bytes()).hexdigest(), meta["sha256"], f"Hash mismatch: {rel}")




class TestSuite108DvV31FullIncorporationAndFixes(unittest.TestCase):
    """Regression & SHA-256 verification for v3.1.0 Suite 108Dv full incorporation (D3-D7)."""

    ROOT = Path(__file__).resolve().parents[1]
    RES_108DV = ROOT / "results" / "108Dv"
    SRC_108DV = ROOT / "src" / "enter_conjectures" / "suite_108dv"

    def test_d3_108dvQ_all_290_cpgs_gene_annotated_and_nfkb1_resolved(self):
        df = pd.read_csv(self.RES_108DV / "studies/108DvQ_centennial_methylation_validation/108DvQ_corrected_290cpg_results.csv")
        self.assertEqual(len(df), 290)
        self.assertEqual(int((df["gene"] == "Unknown").sum()), 0)
        fdr_hits = df[df["q_welch"] < 0.05]
        self.assertEqual(len(fdr_hits), 5)
        self.assertTrue({"PDCD1", "NFKB1", "TCF7", "CD28", "LAG3"}.issubset(set(fdr_hits["gene"])))

    def test_d4_108dvI_balanced_young_old_strata_and_stim1_fdr(self):
        st = pd.read_csv(self.RES_108DV / "studies/108DvI_calcium_epigenetic_trajectory/108DvI_strata_audit.csv")
        self.assertIn("Young", st.columns)
        self.assertIn("Old", st.columns)
        self.assertEqual(int(st["Young"].sum()), 22)
        self.assertEqual(int(st["Old"].sum()), 20)
        df = pd.read_csv(self.RES_108DV / "studies/108DvI_calcium_epigenetic_trajectory/108DvI_cpg_age_x_time_interaction.csv")
        self.assertEqual(len(df), 660)
        self.assertEqual(int((df["gene"] == "Unknown").sum()), 0)
        top = df.sort_values("p_age_x_time").iloc[0]
        self.assertEqual(top["gene"], "STIM1")
        self.assertLess(float(top["q_age_x_time"]), 0.01)

    def test_d5_108dv_sha256_manifest_and_figures_integrity(self):
        mp = self.RES_108DV / "SHA256_MANIFEST_108Dv.json"
        data = json.loads(mp.read_text())
        files = data["files"]
        self.assertGreaterEqual(len(files), 60)
        for rel, meta in files.items():
            fp = self.RES_108DV / rel
            self.assertTrue(fp.exists(), f"Missing 108Dv file: {rel}")
            self.assertEqual(hashlib.sha256(fp.read_bytes()).hexdigest(), meta["sha256"], f"Hash mismatch: {rel}")
        figs = list((self.RES_108DV / "figures").glob("Fig*.png"))
        self.assertEqual(len(figs), 4)

    def test_d6_suite_108dv_main_entrypoints_and_zero_hardcoded_paths(self):
        for fname in ["core_108dv.py", "run_part1_108dv.py", "run_part2_108dv.py", "finalize_108dv.py"]:
            code = (self.SRC_108DV / fname).read_text()
            self.assertNotIn("/working_dir/", code)
            if fname != "core_108dv.py":
                self.assertIn("def main(", code)
        cli = (self.ROOT / "studies/108Dv_run_suite.py").read_text()
        self.assertIn("run_part1_108dv.main()", cli)
        self.assertIn("run_part2_108dv.main()", cli)
        self.assertIn("finalize_108dv.main()", cli)

    def test_d7_readme_relative_links_exist(self):
        import re
        readme = (self.ROOT / "README.md").read_text()
        for target in re.findall(r"\]\(([^)#]+)\)", readme):
            if target.startswith(("http://", "https://")):
                continue
            self.assertTrue((self.ROOT / target).exists(), f"Broken README link: {target}")




class TestSuite108Fv32HardeningAndSync(unittest.TestCase):
    """Regression, CLI, portability, prose-sync & integrity tests for v3.2.0 (F5-F10)."""

    ROOT = Path(__file__).resolve().parents[1]
    RES_108F = ROOT / "results" / "108F"
    SRC_108F = ROOT / "src" / "enter_conjectures" / "suite_108f"

    def test_f5_108f_cli_summary_and_phase_dispatch(self):
        import subprocess
        proc = subprocess.run(
            [sys.executable, str(self.ROOT / "studies/108F_run_suite.py"), "--summary"],
            capture_output=True, text=True, check=False,
        )
        self.assertEqual(proc.returncode, 0, f"108F CLI --summary failed: {proc.stderr}")
        self.assertIn("Nuclear lamina & nuclear pore ageing", proc.stdout)
        self.assertIn("A+", proc.stdout)
        cli = (self.ROOT / "studies/108F_run_suite.py").read_text()
        self.assertNotIn("run_phase3", cli)
        self.assertIn("run_phase1.main()", cli)
        self.assertIn("run_phase2.main()", cli)
        self.assertIn("run_phase4_and_package.main()", cli)

    def test_f6_108fvH_and_108fvT_f1_quiescence_prose_synced(self):
        h_json = json.loads((self.RES_108F / "108FvH_repeat_rna_senescence/108FvH_summary.json").read_text())
        self.assertIn("whereas cGAS-STING/IFN", h_json["mechanistic_ceiling"])
        self.assertIn("do not", h_json["mechanistic_ceiling"])
        dfT = pd.read_csv(self.RES_108F / "108FvT_final_evidence_ranking/108FvT_final_adjudication.csv")
        l1 = dfT[dfT["hypothesis"].str.contains("LINE-1", case=False)].iloc[0]
        self.assertIn("whereas cGAS-STING/IFN", str(l1["evidence_summary"]))

    def test_f7_zero_working_dir_paths_and_108fvR_mean_fold_auc(self):
        for py in (self.ROOT / "src").rglob("*.py"):
            self.assertNotIn("/working_dir/", py.read_text(), f"Hardcoded /working_dir/ in {py}")
        for fn in ("core_108f.py", "download_108F_public.py", "probe_manifest.py", "run_phase1.py", "run_phase2.py", "run_phase4_and_package.py"):
            code = (self.SRC_108F / fn).read_text()
            compile(code, fn, "exec")
        dfR = pd.read_csv(self.RES_108F / "108FvR_physical_function_benchmark/108FvR_physical_function_cv.csv")
        self.assertIn("mean_fold_auc", dfR.columns)
        self.assertTrue(dfR["mean_fold_auc"].notna().all())
        nuc = dfR[dfR["model"] == "Nuclear_Lamina_Pore"].iloc[0]
        self.assertGreater(float(nuc["mean_fold_auc"]), 0.80)

    def test_f8_108f_notebook_compiles_and_portable(self):
        nb = json.loads((self.ROOT / "notebooks/Programme_108F_20Studies.ipynb").read_text())
        self.assertEqual(len(nb["cells"]), 11)
        for i, cell in enumerate(nb["cells"]):
            if cell["cell_type"] == "code":
                src = "".join(cell["source"])
                compile(src, f"108f_cell_{i}.py", "exec")
                self.assertNotIn("/working_dir/", src, f"Hardcoded /working_dir/ in 108F notebook cell {i}")

    def test_f9_readme_miles_accession_and_108f_figures(self):
        readme = (self.ROOT / "README.md").read_text()
        self.assertNotIn("GSE104815 (MILES)", readme); self.assertNotIn("MILES (`GSE104815`", readme)
        self.assertIn("GSE107894", readme)
        for fig in (
            "results/108F/figures/Fig01_108FvB_G_Proteomics_Validation.png",
            "results/108F/figures/Fig02_108FvE_F_Metformin_RCT_Falsification.png",
            "results/108F/figures/Fig03_108FvM_R_RiboSeq_and_PhysicalFunctionCV.png",
        ):
            self.assertIn(fig, readme)
            self.assertTrue((self.ROOT / fig).exists(), f"Missing figure: {fig}")




class TestSuite108EvV4(unittest.TestCase):
    """Verification suite for v4.0.0 (Suite 108Ev, Molecular Resilience Atlas 4.0, 92 studies)."""

    ROOT = Path(__file__).resolve().parents[1]
    RES_108EV = ROOT / "results" / "108Ev"
    SRC_108EV = ROOT / "src" / "enter_conjectures" / "suite_108ev"

    def test_v4_01_version_and_suites_registry(self):
        import enter_conjectures
        self.assertEqual(enter_conjectures.__version__, "92.0.0")
        self.assertEqual(enter_conjectures.__suites__, ("108B", "108Cv", "108Dv", "108F", "108Ev", "108Hv", "108G", "083D", "ENTERGENO", "CROSSWALK_ENTERGENO", "108I", "083E", "083F", "083G", "083H", "109A", "109B", "109C", "109D", "ENTERGENO3", "110A", "110C", "110B", "110D", "111A", "111B", "111C", "111D", "106A", "105A", "105B", "106B", "086S", "103B", "103E", "082A", "074D", "104A", "084C", "087G", "094I", "107A", "104B", "011C", "091J", "104C", "091L", "091K", "104D", "102B", "102C", "107B", "102D", "084D", "102E", "110E", "108J", "110G", "110H", "112A", "110F", "112B", "112C", "011D", "112D", "011E", "113A", "084E", "109E", "113B", "113C", "REV001", "CONN01", "CONN02", "REV001B", "CONN03", "REV002A", "CONN04", "CONN05", "REV002B", "CONN06", "REV001C"))

    def test_v4_02_cli_summary_runs_cleanly(self):
        import subprocess
        out = subprocess.check_output(
            [sys.executable, str(self.ROOT / "studies" / "108Ev_run_suite.py"), "--summary"],
            text=True,
        )
        self.assertIn("Suite 108Ev v4.0.0", out)
        self.assertIn("Total Programme: 92", out)
        for sid in ("108EvA", "108EvI", "108EvK", "108EvM", "108EvN", "108EvP", "108EvS", "108EvT"):
            self.assertIn(sid, out)

    def test_v4_03_all_20_studies_and_atlas_matrix(self):
        master = json.loads((self.RES_108EV / "MASTER_SUMMARY_108Ev.json").read_text())
        self.assertEqual(master["n_studies_108Ev"], 20)
        self.assertEqual(master["n_total_programme_studies"], 92)
        self.assertEqual(len(master["studies"]), 20)
        # Key empirical adjudications
        self.assertEqual(master["studies"]["108EvM"]["grade"], "D")
        self.assertEqual(master["studies"]["108EvN"]["grade"], "A")
        self.assertEqual(master["studies"]["108EvL"]["grade"], "A")
        self.assertEqual(master["studies"]["108EvI"]["grade"], "U")
        self.assertEqual(master["studies"]["108EvP"]["grade"], "B")
        # Atlas 4.0 evidence matrix (12 targets x 16 dimensions)
        df_atlas = pd.read_csv(self.RES_108EV / "evidence_matrix.csv")
        self.assertEqual(len(df_atlas), 12)
        for dim in ("E01_cross_age", "E08_spatial", "E13_chromatin_3d", "E15_ext_pred", "E16_negctrl_equiv"):
            self.assertIn(dim, df_atlas.columns)

    def test_v4_04_tpe_old_falsification_and_prediction_transportability(self):
        df_m = pd.read_csv(self.RES_108EV / "studies" / "108EvM" / "108EvM_tpe_old_models.csv")
        s_row = df_m[df_m["contrast"] == "S_vs_G_EarlySen"].iloc[0]
        self.assertLess(float(s_row["beta_1_5Mb"]), 0.0)
        self.assertLess(float(s_row["p_block_perm_1_5Mb"]), 0.05)
        df_s = pd.read_csv(self.RES_108EV / "studies" / "108EvS" / "108EvS_model_ranking.csv")
        best = df_s.iloc[0]
        self.assertEqual(best["model"], "E2_OXPHOS")
        self.assertGreater(float(best["mean_ext_auroc"]), 0.70)

    def test_v4_05_zero_hardcoded_paths_and_notebook_compiles(self):
        for py in self.SRC_108EV.glob("*.py"):
            code = py.read_text()
            self.assertNotIn("/working_dir/", code, f"Hardcoded /working_dir/ in {py}")
            self.assertNotIn("/tmp/suite_108Ev", code, f"Hardcoded /tmp/suite_108Ev in {py}")
            compile(code, py.name, "exec")
        nb = json.loads((self.ROOT / "notebooks" / "Programme_108Ev_20Studies.ipynb").read_text())
        self.assertGreaterEqual(len(nb["cells"]), 10)
        for i, cell in enumerate(nb["cells"]):
            if cell["cell_type"] == "code":
                src = "".join(cell["source"])
                compile(src, f"108ev_cell_{i}.py", "exec")
                self.assertNotIn("/working_dir/", src)

    def test_v4_06_readme_figures_and_sha256_manifest(self):
        readme = (self.ROOT / "README.md").read_text()
        self.assertIn("Molecular Resilience Atlas 4.0", readme)
        self.assertIn("92 studies across 5 suites", readme)
        for fig in (
            "results/108Ev/figures/Fig1_Nuclear_Envelope_Bulk_Cellular_Spatial.png",
            "results/108Ev/figures/Fig2_Ageing_Disuse_Exercise_Triangulation.png",
            "results/108Ev/figures/Fig3_Calcium_Methylation_Epigenetic_Memory.png",
            "results/108Ev/figures/Fig4_Senescence_Heterogeneity_3D_Chromatin.png",
            "results/108Ev/figures/Fig5_Longitudinal_Composition_Proteostasis.png",
            "results/108Ev/figures/Fig6_Resilience_Prediction_Atlas_v4.png",
        ):
            self.assertIn(fig, readme)
            self.assertTrue((self.ROOT / fig).exists(), f"Missing 108Ev figure: {fig}")
        sha = json.loads((self.RES_108EV / "SHA256_MANIFEST_108Ev.json").read_text())
        self.assertGreaterEqual(sha["n_files"], 71)
        bm = json.loads((self.RES_108EV / "bot_MISS_ledger.json").read_text())
        self.assertGreaterEqual(bm["n_entries"], 10)



class TestSuite108HvV5(unittest.TestCase):
    """v5.0.0 verification suite for Suite 108Hv (26 studies, 118 total studies, ENTER-SIS 4.2)."""

    ROOT = Path(__file__).resolve().parents[1]
    RES_108HV = ROOT / "results" / "108Hv"
    SRC_108HV = ROOT / "src" / "enter_conjectures" / "suite_108hv"

    def test_v5_01_version_and_26_study_artifacts(self):
        import enter_conjectures
        self.assertEqual(enter_conjectures.__version__, "92.0.0")
        pp = (self.ROOT / "pyproject.toml").read_text()
        self.assertIn('version = "92.0.0"', pp)
        summary = json.loads((self.RES_108HV / "MASTER_SUMMARY_108Hv.json").read_text())
        self.assertEqual(summary["n_studies_executed"], 26)
        self.assertEqual(summary["governance"], "ENTER-SIS 4.2")
        self.assertTrue(summary["public_data_only"])
        self.assertFalse(summary["synthetic_biological_observations"])
        expected_ids = [f"108Hv{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]
        for sid in expected_ids:
            self.assertIn(sid, summary["study_verdicts"], f"Missing verdict for {sid}")
            matches = list((self.RES_108HV / "studies").glob(f"{sid}_*.json"))
            self.assertGreaterEqual(len(matches), 1, f"Missing JSON artifact for {sid}")

    def test_v5_02_key_empirical_anchors(self):
        hvj = json.loads((self.RES_108HV / "studies" / "108HvJ_lamina_multiomics_triangulation.json").read_text())
        self.assertGreater(hvj["proteome_PXD011967_age"]["modules"]["A08_Nuclear_Lamina_NPC"]["spearman_r"], 0.5)
        hvm = json.loads((self.RES_108HV / "studies" / "108HvM_physical_function_endpoints.json").read_text())
        self.assertGreater(hvm["PXD021652_MasterAthletes_vs_Sedentary"]["A16_OXPHOS_Mito"]["mean_log2FC"], 0.1)
        hvn = json.loads((self.RES_108HV / "studies" / "108HvN_hypusine_riboseq_te.json").read_text())
        self.assertGreater(hvn["n_genes_analyzed"], 5000)
        hvy = json.loads((self.RES_108HV / "studies" / "108HvY_opentargets_drug_tractability.json").read_text())
        self.assertGreaterEqual(hvy["module_summaries"]["A16_OXPHOS_Mito"]["n_sm_tractable"], 5)

    def test_v5_03_portability_and_notebook_validity(self):
        for py in self.SRC_108HV.glob("*.py"):
            code = py.read_text()
            self.assertNotIn("/working_dir/", code, f"Hardcoded /working_dir/ in {py}")
            self.assertNotIn("/tmp/suite_108Hv", code, f"Hardcoded /tmp/suite_108Hv in {py}")
            compile(code, py.name, "exec")
        nb = json.loads((self.ROOT / "notebooks" / "Programme_108Hv_26Studies.ipynb").read_text())
        self.assertGreaterEqual(len(nb["cells"]), 10)
        for i, cell in enumerate(nb["cells"]):
            if cell["cell_type"] == "code":
                src = "".join(cell["source"])
                compile(src, f"108hv_cell_{i}.py", "exec")
                self.assertNotIn("/working_dir/", src)

    def test_v5_04_readme_figures_manifest_and_bot_miss(self):
        readme = (self.ROOT / "README.md").read_text()
        self.assertIn("Molecular Resilience Atlas 5.0", readme)
        self.assertIn("118 studies across 6 suites", readme)
        for fig in (
            "results/108Hv/figures/Fig1_108Hv_Muscle_Proteome_RNA_Concordance.png",
            "results/108Hv/figures/Fig2_108Hv_Sarcopenia_5Cohort_And_MasterAthletes.png",
            "results/108Hv/figures/Fig3_108Hv_Senescence_TPEOLD_HiC_And_RiboSeq.png",
            "results/108Hv/figures/Fig4_108Hv_Clocks_Longitudinal_And_MetforminTOST.png",
            "results/108Hv/figures/Fig5_108Hv_SingleCell_CrossSpecies_And_OpenTargets.png",
            "results/108Hv/figures/Fig6_108Hv_Programme_EC2026_118Study_Atlas.png",
        ):
            self.assertIn(fig, readme)
            self.assertTrue((self.ROOT / fig).exists(), f"Missing 108Hv figure: {fig}")
        sha = json.loads((self.RES_108HV / "SHA256_MANIFEST_108Hv.json").read_text())
        self.assertGreaterEqual(sha["n_files"], 35)
        bm = json.loads((self.RES_108HV / "bot_MISS_ledger.json").read_text())
        self.assertGreaterEqual(bm["count"], 8)



class TestSuite108Gv6(unittest.TestCase):
    """v6.0.0 verification suite for Suite 108G (20 studies, 138 total studies, Fixes G1-G6, ENTER-SIS 4.2)."""

    ROOT = Path(__file__).resolve().parents[1]
    RES_108G = ROOT / "results" / "108G"
    SRC_108G = ROOT / "src" / "enter_conjectures" / "suite_108g"

    def test_v6_01_version_strict_json_and_20_study_artifacts(self):
        import enter_conjectures
        self.assertEqual(enter_conjectures.__version__, "92.0.0")
        self.assertIn("108G", enter_conjectures.__suites__)
        pp = (self.ROOT / "pyproject.toml").read_text()
        self.assertIn('version = "92.0.0"', pp)
        for c in range(ord("A"), ord("T") + 1):
            sid = f"108Gv{chr(c)}"
            jp = self.RES_108G / f"{sid}_summary.json"
            self.assertTrue(jp.exists(), f"Missing {jp}")
            raw = jp.read_text()
            self.assertNotIn(": NaN", raw, f"Fix G5 violation: bare NaN in {jp.name}")
            d = json.loads(raw)
            self.assertEqual(d["study"], sid)
        sha = json.loads((self.RES_108G / "SHA256_MANIFEST_108G.json").read_text())
        self.assertGreaterEqual(sha["n_files"], 50)

    def test_v6_02_forensic_fixes_g1_g2_g3_g4(self):
        # Fix G1: 108GvA GTEx-49 RNA concordance populated
        gva = json.loads((self.RES_108G / "108GvA_summary.json").read_text())
        self.assertIsNotNone(gva["protein_vs_gtex49_rna_spearman_rho"])
        self.assertGreater(gva["protein_vs_gtex49_rna_spearman_rho"], 0.4)
        self.assertGreaterEqual(gva["n_panels_matched_gtex49"], 15)

        # Fix G2: 108GvN 3-layer SOCE populated & 108GvD UniProt->HGNC muscle proteome
        gvn = json.loads((self.RES_108G / "108GvN_summary.json").read_text())
        self.assertGreaterEqual(gvn["genes_with_108DvI_dnam"], 10)
        self.assertGreaterEqual(gvn["genes_with_GSE167186_rna"], 10)
        self.assertGreaterEqual(gvn["genes_with_PXD011967_prot"], 10)
        self.assertGreaterEqual(gvn["rna_sarc_vs_young_fdr_lt_005"], 4)
        gvd = json.loads((self.RES_108G / "108GvD_summary.json").read_text())
        self.assertGreaterEqual(gvd["key_genes_in_skel_muscle"], 18)

        # Fix G3: 108GvS cohort-calibrated pooled LOCO-CV OOF AUC
        gvs = json.loads((self.RES_108G / "108GvS_summary.json").read_text())
        a08_row = next(r for r in gvs["loco_results"] if r["feature_set"] == "A08_Lamina_Only")
        self.assertGreater(a08_row["cohort_calibrated_pooled_loco_oof_auc"], 0.58)
        self.assertGreater(a08_row["mean_cohort_auc"], 0.60)

        # Fix G4: 108G_MASTER_SUMMARY.md has zero literal tab corruptions
        ms = (self.RES_108G / "108G_MASTER_SUMMARY.md").read_text()
        self.assertNotIn("\t", ms)
        self.assertIn("\\times", ms)

    def test_v6_03_fix_g6_portability_and_notebook_validity(self):
        py_files = list(self.SRC_108G.glob("*.py"))
        self.assertGreaterEqual(len(py_files), 7)
        for py in py_files:
            code = py.read_text()
            self.assertNotIn("/working_dir/", code, f"Hardcoded /working_dir/ in {py}")
            self.assertNotIn("/tmp/suite_108g", code, f"Hardcoded /tmp/suite_108g in {py}")
            compile(code, py.name, "exec")
        nb = json.loads((self.ROOT / "notebooks" / "Programme_108G_20Studies.ipynb").read_text())
        self.assertGreaterEqual(len(nb["cells"]), 6)
        for i, cell in enumerate(nb["cells"]):
            if cell["cell_type"] == "code":
                src = "".join(cell["source"])
                compile(src, f"108g_cell_{i}.py", "exec")
                self.assertNotIn("%%writefile", src)
                self.assertNotIn("/working_dir/", src)

    def test_v6_04_readme_figures_and_audit_doc(self):
        readme = (self.ROOT / "README.md").read_text()
        self.assertIn("Molecular Resilience Atlas 6.0", readme)
        self.assertIn("138 studies across 7 suites", readme)
        for fig in (
            "results/108G/figures/Fig1_108G_Proteomics_and_MACA_A08_Resolution.png",
            "results/108G/figures/Fig2_108G_Causal_Genetics_MR_and_Coloc.png",
            "results/108G/figures/Fig3_108G_Interventions_NMN_Metformin_RT_CR.png",
            "results/108G/figures/Fig4_108G_Clocks_and_Vertebrate_Conservation.png",
        ):
            self.assertIn(fig, readme)
            self.assertTrue((self.ROOT / fig).exists(), f"Missing 108G figure: {fig}")
        self.assertTrue((self.ROOT / "docs" / "AUDIT_108G_v6.md").exists())


class TestSuite083Dv7(unittest.TestCase):
    """v7.0.0 verification suite for Suite 083D (8 studies, 146 total studies, Fixes D1-D6, ENTER-SIS 4.2)."""

    ROOT = Path(__file__).resolve().parents[1]
    RES_083D = ROOT / "results" / "083D"
    SRC_083D = ROOT / "src" / "enter_conjectures" / "suite_083d"

    def test_v7_01_version_strict_json_and_manifest(self):
        import enter_conjectures
        self.assertEqual(enter_conjectures.__version__, "92.0.0")
        self.assertIn("083D", enter_conjectures.__suites__)
        pp = (self.ROOT / "pyproject.toml").read_text()
        self.assertIn('version = "92.0.0"', pp)
        # Fix D1: Every JSON in results/083D is strict RFC 8259 (no bare NaN/Infinity)
        jfiles = list(self.RES_083D.rglob("*.json"))
        self.assertGreaterEqual(len(jfiles), 6)
        for jp in jfiles:
            raw = jp.read_text()
            self.assertNotIn(": NaN", raw, f"Fix D1 violation: bare NaN in {jp}")
            json.loads(raw, parse_constant=lambda x: (_ for _ in ()).throw(ValueError(x)))
        sha = json.loads((self.RES_083D / "SHA256_MANIFEST_083D.json").read_text())
        self.assertGreaterEqual(sha["n_files"], 60)

    def test_v7_02_forensic_fixes_d2_d3_d4(self):
        # Fix D2: 083DvF ridge-stabilized CNS_Brain min_samples & T37 present
        f_code = (self.SRC_083D / "study_083DvF.py").read_text()
        self.assertIn("min_samples: Optional[int] = None", f_code)
        self.assertIn("N_CNS_Tissues_Meta", f_code)
        self.assertIn("T37 (v7.0.0 Fix D2)", f_code)

        # Fix D3: 083DvG reconciled summary & 429 Retry-After backoff
        rec_g = json.loads((self.RES_083D / "083DvG_v5_reconciled_summary.json").read_text())
        self.assertEqual(rec_g["drive_baseline_v5_0_true_ps_audit"]["ledgers_passed"], "10/10")
        self.assertEqual(rec_g["live_vm_rerun_v5_1_ctgov_upgrade"]["arm2_nmn_recovered_nct"], "NCT04571008")
        self.assertEqual(rec_g["live_vm_rerun_v5_1_ctgov_upgrade"]["unique_num_at_risk_after"], 21865)

        # Fix D4: Zero personal Dr Uccello paths & strict JSON helper in all 8 pipelines
        for c in "ABCDEFGH":
            py = self.SRC_083D / f"study_083Dv{c}.py"
            self.assertTrue(py.exists(), f"Missing {py}")
            code = py.read_text()
            self.assertNotIn("Dr Uccello", code, f"Personal path leaked in {py.name}")
            self.assertIn("_enter_json_dump_strict", code)
            self.assertIn("_enter_safe_tar_extract", code)
            compile(code, py.name, "exec")

    def test_v7_03_fix_d6_notebook_and_cli_runner(self):
        import subprocess
        nb = json.loads((self.ROOT / "notebooks" / "Programme_083D_8Studies.ipynb").read_text())
        self.assertGreaterEqual(len(nb["cells"]), 6)
        for i, cell in enumerate(nb["cells"]):
            if cell["cell_type"] == "code":
                src = "".join(cell["source"])
                compile(src, f"083d_cell_{i}.py", "exec")
                self.assertNotIn("Dr Uccello", src)
                self.assertNotIn("/working_dir/", src)
        proc = subprocess.run(
            [sys.executable, str(self.ROOT / "studies" / "083D_run_suite.py"), "summary"],
            capture_output=True, text=True, check=True,
        )
        self.assertIn("Suite 083D v7.0.0", proc.stdout)
        self.assertIn("291 unit tests", proc.stdout)

    def test_v7_04_readme_figures_and_audit_doc(self):
        readme = (self.ROOT / "README.md").read_text()
        self.assertIn("Molecular Resilience Atlas 7.0", readme)
        self.assertIn("146 studies across 8 suites", readme)
        for fig in (
            "results/083D/figures/Fig1_083DvF_MitoCarta_SenMayo_Flux_And_Pareto.png",
            "results/083D/figures/Fig2_083DvG_Pharmacovigilance_DDI_And_CTgov_Safety.png",
        ):
            self.assertIn(fig, readme)
            self.assertTrue((self.ROOT / fig).exists(), f"Missing 083D figure: {fig}")
        self.assertTrue((self.ROOT / "docs" / "AUDIT_083D_v7.md").exists())



class TestEnterGenoV8(unittest.TestCase):
    """v8.0.0 Suite ENTERGENO verification (34 -entergeno studies, 146 legacy preserved)."""

    ROOT = Path(__file__).resolve().parents[1]

    def test_v8_01_all_34_entergeno_studies_present_and_rfc8259_strict(self):
        eg_dir = self.ROOT / "results" / "entergeno"
        master = json.loads((eg_dir / "MASTER_SUMMARY_entergeno.json").read_text(encoding="utf-8"))
        self.assertEqual(master["enter_conjectures_version"], "8.0.0")
        self.assertEqual(master["enter_genomics_version"], "0.5.0")
        self.assertEqual(master["bar_increment"], 0)
        self.assertEqual(master["legacy_studies_preserved"], 146)
        self.assertEqual(master["entergeno_studies_added"], 34)
        self.assertEqual(master["total_studies_in_repo"], 180)
        for s in master["studies"]:
            sid = s["study_id"]
            self.assertTrue(sid.endswith("-entergeno"))
            p = eg_dir / sid / f"{sid}_result.json"
            self.assertTrue(p.exists(), f"Missing {p}")
            # Strict RFC 8259 round-trip
            data = json.loads(p.read_text(encoding="utf-8"))
            json.dumps(data, allow_nan=False)

    def test_v8_02_manifest_lockfile_figures_and_readme(self):
        eg_dir = self.ROOT / "results" / "entergeno"
        manifest = json.loads((eg_dir / "SHA256_MANIFEST_entergeno.json").read_text(encoding="utf-8"))
        self.assertGreaterEqual(manifest["n_files"], 40)
        lock = json.loads((self.ROOT / "integration" / "enter_ec.lock.json").read_text(encoding="utf-8"))
        self.assertIn(lock["enter_genomics_version"], ("0.5.0", "0.6.0"))
        self.assertIn(lock["enter_conjectures_version"], ("8.0.0", "9.0.0", "10.0.0", "11.0.0", "12.0.0", "13.0.0", "14.0.0", "16.0.0", "16.1.0", "17.0.0", "18.0.0", "92.0.0"))
        readme = (self.ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("Molecular Resilience Atlas 8.0", readme)
        self.assertIn("180 studies across 9 suites", readme)
        for fig in (
            "results/entergeno/figures/Fig_EG01_108B_Resilience_Audit_Matrix.png",
            "results/entergeno/figures/Fig_EG02_SignPath_ComplexGeometry_Quadrant.png",
            "results/entergeno/figures/Fig_EG03_CrossSuite_Pillar1_Upgrades.png",
            "results/entergeno/figures/Fig_EG04_ReuseBudget_and_Atlas_v8.png",
        ):
            self.assertIn(fig, readme)
            self.assertTrue((self.ROOT / fig).exists())
        self.assertTrue((self.ROOT / "docs" / "AUDIT_entergeno_v8.md").exists())

    def test_v8_03_notebook_compiles_cleanly_without_hardcoded_paths(self):
        nb = json.loads((self.ROOT / "notebooks" / "Programme_EC2026_entergeno_Upgrades.ipynb").read_text(encoding="utf-8"))
        self.assertGreaterEqual(len(nb["cells"]), 5)
        for i, c in enumerate(nb["cells"]):
            if c["cell_type"] == "code":
                src = "".join(c["source"])
                compile(src, f"entergeno_cell_{i}.py", "exec")
                self.assertNotIn("/working_dir/", src)
                self.assertNotIn("/tmp/", src)




class TestCrosswalkEnterGenoV9(unittest.TestCase):
    """v9.0.0 Suite CROSSWALK_ENTERGENO verification (59 new -entergeno studies, 180 prior preserved, 239 total)."""

    ROOT = Path(__file__).resolve().parents[1]

    def test_v9_01_all_59_crosswalk_studies_present_and_rfc8259_strict(self):
        cw_dir = self.ROOT / "results" / "crosswalk_entergeno"
        master = json.loads((cw_dir / "MASTER_SUMMARY_crosswalk_entergeno.json").read_text(encoding="utf-8"))
        self.assertEqual(master["enter_conjectures_version"], "9.0.0")
        self.assertEqual(master["enter_genomics_version"], "0.6.0")
        self.assertEqual(master["bar_increment"], 0)
        self.assertEqual(master["legacy_studies_preserved"], 146)
        self.assertEqual(master["v8_entergeno_studies_preserved"], 34)
        self.assertEqual(master["v9_crosswalk_entergeno_studies_added"], 59)
        self.assertEqual(master["total_studies_in_repo"], 239)
        self.assertEqual(len(master["studies"]), 59)
        for s in master["studies"]:
            sid = s["study_id"]
            self.assertTrue(sid.endswith("-entergeno"))
            p = cw_dir / sid / f"{sid}_result.json"
            self.assertTrue(p.exists(), f"Missing {p}")
            data = json.loads(p.read_text(encoding="utf-8"))
            json.dumps(data, allow_nan=False)

    def test_v9_02_manifest_lockfile_figures_and_readme_count_fixes(self):
        cw_dir = self.ROOT / "results" / "crosswalk_entergeno"
        manifest = json.loads((cw_dir / "SHA256_MANIFEST_crosswalk_entergeno.json").read_text(encoding="utf-8"))
        self.assertGreaterEqual(manifest["n_files"], 65)
        for rel, meta in manifest["files"].items():
            fp = cw_dir / rel
            self.assertTrue(fp.exists(), f"Missing {rel}")
            self.assertEqual(hashlib.sha256(fp.read_bytes()).hexdigest(), meta["sha256"])

        lock = json.loads((self.ROOT / "integration" / "enter_ec.lock.json").read_text(encoding="utf-8"))
        self.assertEqual(lock["enter_genomics_version"], "0.6.0")
        self.assertIn(lock["enter_conjectures_version"], ("9.0.0", "10.0.0", "11.0.0", "12.0.0", "13.0.0", "14.0.0", "16.0.0", "16.1.0", "17.0.0", "18.0.0", "92.0.0"))

        readme = (self.ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("Molecular Resilience Atlas 9.0", readme)
        self.assertIn("239 studies across 10 suites", readme)
        # Verify architecture-table count fixes
        self.assertIn("| **108B** (`108BvA`–`108BvL`) | 12 |", readme)
        self.assertIn("| **108Cv** (`108CvA`–`108CvT`) | 20 |", readme)
        self.assertIn("| **108Dv** (`108DvA`–`108DvT`) | 20 |", readme)
        for fig in (
            "results/crosswalk_entergeno/figures/Fig_CW01_Crosswalk_59Study_Algorithm_Matrix.png",
            "results/crosswalk_entergeno/figures/Fig_CW02_083DvH_CFA_Cholesky_and_LINCS_Backfire.png",
            "results/crosswalk_entergeno/figures/Fig_CW03_ClockTransport_TOST_and_CrossModal.png",
            "results/crosswalk_entergeno/figures/Fig_CW04_Atlas_v9_EightAxis_and_Suite_Growth.png",
        ):
            self.assertIn(fig, readme)
            self.assertTrue((self.ROOT / fig).exists())
        self.assertTrue((self.ROOT / "docs" / "AUDIT_crosswalk_entergeno_v9.md").exists())

    def test_v9_03_notebook_compiles_cleanly_without_hardcoded_paths(self):
        nb = json.loads((self.ROOT / "notebooks" / "Programme_EC2026_Crosswalk_entergeno_Upgrades.ipynb").read_text(encoding="utf-8"))
        self.assertGreaterEqual(len(nb["cells"]), 5)
        for i, c in enumerate(nb["cells"]):
            if c["cell_type"] == "code":
                src = "".join(c["source"])
                compile(src, f"cw_entergeno_cell_{i}.py", "exec")
                self.assertNotIn("/working_dir/", src)
                self.assertNotIn("/tmp/", src)




class TestSuite108Iv10(unittest.TestCase):
    """v10.0.0 Suite 108I incorporation and forensic upgrades (I1-I5) verification."""

    ROOT = Path(__file__).resolve().parents[1]
    RES_108I = ROOT / "results" / "108I"

    def test_v10_01_fix_i1_108ivg_coloc_and_ar_populated(self):
        df = pd.read_csv(self.RES_108I / "tables" / "108IvG_enter_mr_causal_adjudication.csv")
        self.assertEqual(len(df), 170)
        self.assertGreater(int(df["coloc_PP_H3"].notna().sum()), 150)
        self.assertGreater(int(df["coloc_PP_H4"].notna().sum()), 150)
        self.assertEqual(int(df["enter_mr_ar_p"].notna().sum()), 170)
        s = json.loads((self.RES_108I / "108IvG_summary.json").read_text(encoding="utf-8"))
        self.assertGreater(s["n_pph3_traps_flagged"], 0)

    def test_v10_02_fix_i2_108ivh_and_i3_108ivl_no_all_na_columns(self):
        df_h = pd.read_csv(self.RES_108I / "tables" / "108IvH_ec2026_targets_di_dp_architecture_map.csv")
        self.assertEqual(len(df_h), 25)
        self.assertEqual(int(df_h["atlas_v6_grade"].isna().sum()), 0)
        self.assertEqual(int(df_h["priority_score_v6"].isna().sum()), 0)
        df_l = pd.read_csv(self.RES_108I / "tables" / "108IvL_tissue_to_blood_proteome_bridge.csv")
        self.assertNotIn("muscle_rna_GSE164471_r", df_l.columns)
        self.assertIn("muscle_rna_GSE164471_status", df_l.columns)
        self.assertTrue((df_l["muscle_rna_GSE164471_status"] == "bot_MISS[not_assayed_in_108GvP]").all())

    def test_v10_03_fix_i4_i5_notebook_readme_figures_and_manifest(self):
        nb = json.loads((self.ROOT / "notebooks" / "Programme_108I_20Studies.ipynb").read_text(encoding="utf-8"))
        for i, c in enumerate(nb["cells"]):
            if c["cell_type"] == "code":
                src = "".join(c["source"])
                clean = "\n".join(l for l in src.splitlines() if not l.lstrip().startswith(("!", "%")))
                compile(clean, f"108i_cell_{i}.py", "exec")
                self.assertNotIn("/content/drive", src)
                self.assertNotIn("/working_dir/", src)
                self.assertNotIn("/tmp/", src)
        readme = (self.ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("Molecular Resilience Atlas 10.0", readme)
        self.assertIn("259 studies across 11 suites", readme)
        self.assertTrue((self.ROOT / "docs" / "AUDIT_108I_v10.md").exists())
        manifest = json.loads((self.RES_108I / "SHA256_MANIFEST_108I.json").read_text(encoding="utf-8"))
        self.assertGreaterEqual(manifest["n_files"], 40)
        for entry in manifest["files"]:
            fp = self.RES_108I / entry["rel_path"]
            self.assertTrue(fp.exists(), f"Missing {entry['rel_path']}")
            self.assertEqual(hashlib.sha256(fp.read_bytes()).hexdigest(), entry["sha256"])




class TestSuite083Ev11(unittest.TestCase):
    """v11.0.0 Suite 083E incorporation and forensic upgrades (E1-E4) verification."""

    ROOT = Path(__file__).resolve().parents[1]
    RES_083E = ROOT / "results" / "083E"

    def test_v11_01_fix_e1_e2_scripts_compile_and_zero_personal_paths(self):
        pkg = self.ROOT / "src" / "enter_conjectures" / "suite_083e"
        scripts = sorted(pkg.glob("study_083Ev*.py"))
        self.assertEqual(len(scripts), 12)
        for py in scripts:
            code = py.read_text(encoding="utf-8")
            compile(code, py.name, "exec")
            self.assertNotIn("Dr Uccello", code)
            self.assertNotIn("/content/drive", code)
            self.assertIn("_enter_sanitize_json", code)

    def test_v11_02_fix_e3_all_083e_csvs_parseable_and_jsons_strict_rfc8259(self):
        for csv_p in sorted(self.RES_083E.rglob("*.csv")):
            df = pd.read_csv(csv_p)
            self.assertGreaterEqual(len(df.columns), 2, f"Malformed CSV: {csv_p.name}")
        for jp in sorted(self.RES_083E.rglob("*.json")):
            raw = jp.read_text(encoding="utf-8")
            self.assertNotIn("Dr Uccello", raw)
            data = json.loads(raw)
            json.dumps(data, allow_nan=False)

    def test_v11_03_fix_e4_cli_notebook_readme_figures_and_manifest(self):
        import subprocess
        proc = subprocess.run(
            [sys.executable, str(self.ROOT / "studies" / "083E_run_suite.py"), "verify"],
            capture_output=True, text=True, check=True,
        )
        self.assertIn("Suite 083E v11.0.0", proc.stdout)
        self.assertIn("verified cleanly", proc.stdout)

        nb = json.loads((self.ROOT / "notebooks" / "Programme_083E_12Studies.ipynb").read_text(encoding="utf-8"))
        for i, c in enumerate(nb["cells"]):
            if c["cell_type"] == "code":
                src = "".join(c["source"])
                compile(src, f"083e_cell_{i}.py", "exec")
                self.assertNotIn("Dr Uccello", src)
                self.assertNotIn("/content/drive", src)
                self.assertNotIn("/working_dir/", src)

        readme = (self.ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("Molecular Resilience Atlas 11.0", readme)
        self.assertIn("271 studies across 12 suites", readme)
        for fig in (
            "results/083E/figures/Fig_083EvD_Confounding_Attenuation_Atlas.png",
            "results/083E/figures/Fig_083EvF_Calibrated_HedgesG_TOST.png",
            "results/083E/figures/Fig_083EvG_CrossBatch_SharedRef_Audit.png",
            "results/083E/figures/Fig_083EvI_Visium_AD_vs_Control_Laminar.png",
        ):
            self.assertIn(fig, readme)
            self.assertTrue((self.ROOT / fig).exists())
        self.assertTrue((self.ROOT / "docs" / "AUDIT_083E_v11.md").exists())




class TestSuite083Fv12(unittest.TestCase):
    """v12.0.0 Suite 083F incorporation and forensic upgrades (F1-F5) verification."""

    ROOT = Path(__file__).resolve().parents[1]
    RES_083F = ROOT / "results" / "083F"

    def test_v12_01_fix_f1_f2_package_compiles_and_paths_discover(self):
        pkg = self.ROOT / "src" / "enter_conjectures" / "suite_083f"
        scripts = sorted(pkg.glob("*.py"))
        self.assertEqual(len(scripts), 5)
        for py in scripts:
            code = py.read_text(encoding="utf-8")
            compile(code, py.name, "exec")
            self.assertNotIn("/content/drive", code)
            self.assertNotIn("Dr Uccello", code)
        from enter_conjectures.suite_083f.core_083f import Paths083F
        p = Paths083F.discover(create_dirs=False)
        self.assertEqual(p.out_dir.resolve(), self.RES_083F.resolve())

    def test_v12_02_fix_f3_portable_notebook_ast_and_zero_hardcoded_paths(self):
        nb = json.loads((self.ROOT / "notebooks" / "Programme_083F_20Studies.ipynb").read_text(encoding="utf-8"))
        for i, c in enumerate(nb["cells"]):
            if c["cell_type"] == "code":
                src = "".join(c["source"])
                compile(src, f"083f_cell_{i}.py", "exec")
                self.assertNotIn("/content/drive", src)
                self.assertNotIn("MyDrive", src)
                self.assertNotIn("/working_dir/", src)
                self.assertNotIn("assert ", src)

    def test_v12_03_fix_f4_f5_cli_lock_readme_figures_and_audit_doc(self):
        import subprocess
        proc = subprocess.run(
            [sys.executable, str(self.ROOT / "studies" / "083F_run_suite.py"), "verify"],
            capture_output=True, text=True, check=True,
        )
        self.assertIn("Suite 083F v12.0.0", proc.stdout)
        self.assertIn("verified cleanly", proc.stdout)

        lock = json.loads((self.ROOT / "integration" / "enter_ec.lock.json").read_text(encoding="utf-8"))
        self.assertIn(lock["enter_conjectures_version"], ("12.0.0", "13.0.0", "14.0.0", "16.0.0", "16.1.0", "17.0.0", "18.0.0", "92.0.0"))
        self.assertGreaterEqual(lock["total_studies"], 291)
        self.assertEqual(lock["suite_083F_studies_added"], 20)

        readme = (self.ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("Molecular Resilience Atlas 12.0", readme)
        self.assertIn("291 studies across 13 suites", readme)
        for fig in (
            "results/083F/figures/fig1_083FvE_nad_paradox_nr_nmn.png",
            "results/083F/figures/fig2_083FvF_mitorna_oxphos_m0_m1_m2.png",
            "results/083F/figures/fig3_083FvI_gtex_49tissue_heatmap.png",
            "results/083F/figures/fig4_083FvG_cct_tric_coordination.png",
            "results/083F/figures/fig5_083FvK_nested_cv_transfer.png",
            "results/083F/figures/fig6_083FvT_5vector_resilience_orthogonality.png",
            "results/083F/figures/fig7_083FvS_quercetin_exact_randomization.png",
        ):
            self.assertIn(fig, readme)
            self.assertTrue((self.ROOT / fig).exists())
        self.assertTrue((self.ROOT / "docs" / "AUDIT_083F_v12.md").exists())




class TestSuite083Gv13(unittest.TestCase):
    """v13.0.0 Suite 083G incorporation and forensic upgrades (G1-G5) verification."""

    ROOT = Path(__file__).resolve().parents[1]
    RES_083G = ROOT / "results" / "083G"

    def test_v13_01_fix_g1_g2_package_compiles_and_paths_discover(self):
        pkg = self.ROOT / "src" / "enter_conjectures" / "suite_083g"
        scripts = sorted(pkg.glob("*.py"))
        self.assertEqual(len(scripts), 5)
        for py in scripts:
            code = py.read_text(encoding="utf-8")
            compile(code, py.name, "exec")
            self.assertNotIn("/content/drive", code)
            self.assertNotIn("Dr Uccello", code)
        from enter_conjectures.suite_083g.core_083g import Paths083G
        p = Paths083G.discover(create_dirs=False)
        self.assertEqual(p.out_dir.resolve(), self.RES_083G.resolve())

    def test_v13_02_fix_g3_portable_notebook_ast_and_zero_hardcoded_paths(self):
        nb = json.loads((self.ROOT / "notebooks" / "Programme_083G_20Studies.ipynb").read_text(encoding="utf-8"))
        for i, c in enumerate(nb["cells"]):
            if c["cell_type"] == "code":
                src = "".join(c["source"])
                compile(src, f"083g_cell_{i}.py", "exec")
                self.assertNotIn("/content/drive", src)
                self.assertNotIn("MyDrive", src)
                self.assertNotIn("/working_dir/", src)
                self.assertNotIn("assert ", src)

    def test_v13_03_fix_g4_g5_cli_lock_readme_figures_and_audit_doc(self):
        import subprocess
        proc = subprocess.run(
            [sys.executable, str(self.ROOT / "studies" / "083G_run_suite.py"), "verify"],
            capture_output=True, text=True, check=True,
        )
        self.assertIn("Suite 083G v13.0.0", proc.stdout)
        self.assertIn("verified cleanly", proc.stdout)

        lock = json.loads((self.ROOT / "integration" / "enter_ec.lock.json").read_text(encoding="utf-8"))
        self.assertIn(lock["enter_conjectures_version"], ("13.0.0", "14.0.0", "16.0.0", "16.1.0", "17.0.0", "18.0.0", "92.0.0"))
        self.assertGreaterEqual(lock["total_studies"], 311)
        self.assertEqual(lock["suite_083G_studies_added"], 20)

        readme = (self.ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("Molecular Resilience Atlas 13.0", readme)
        self.assertIn("311 studies across 14 suites", readme)
        for fig in (
            "results/083G/figures/fig01_083GvA_repeated_disuse_trajectories.png",
            "results/083G/figures/fig02_083GvB_recovery_memory_taxonomy.png",
            "results/083G/figures/fig03_083GvC_chronological_vs_biological_aging.png",
            "results/083G/figures/fig04_083GvD_cross_population_sarcopenia.png",
            "results/083G/figures/fig05_083GvI_nad_metabolic_state_interaction.png",
            "results/083G/figures/fig06_083GvJ_mitochondrial_redox_coordination.png",
            "results/083G/figures/fig07_083GvK_brain_composition_decomposition.png",
            "results/083G/figures/fig08_083GvQ_evolutionary_conservation.png",
            "results/083G/figures/fig09_083GvR_human_intervention_specificity.png",
            "results/083G/figures/fig10_083GvT_12vector_dynamic_resilience_atlas.png",
        ):
            self.assertIn(fig, readme)
            self.assertTrue((self.ROOT / fig).exists())
        self.assertTrue((self.ROOT / "docs" / "AUDIT_083G_v13.md").exists())
        self.assertTrue((self.ROOT / "docs" / "Programme_083G_Master_Results_Summary.md").exists())




class TestSuite083Hv14(unittest.TestCase):
    """v14.0.0 Suite 083H incorporation and forensic upgrades (H1-H5) verification."""

    ROOT = Path(__file__).resolve().parents[1]
    RES_083H = ROOT / "results" / "083H"

    def test_v14_01_fix_h1_h3_h4_package_compiles_and_no_tmp_or_bare_assert(self):
        pkg = self.ROOT / "src" / "enter_conjectures" / "suite_083h"
        scripts = sorted(pkg.glob("*.py"))
        self.assertEqual(len(scripts), 11)
        for py in scripts:
            code = py.read_text(encoding="utf-8")
            compile(code, py.name, "exec")
            self.assertNotIn("/content/drive", code)
            self.assertNotIn("Dr Uccello", code)
            self.assertNotIn("/tmp/", code)
        core_code = (pkg / "core_083h.py").read_text(encoding="utf-8")
        self.assertNotIn("assert ", core_code)

    def test_v14_02_fix_h1_portable_notebook_ast_and_zero_hardcoded_paths(self):
        nb = json.loads((self.ROOT / "notebooks" / "Programme_083H_24Studies.ipynb").read_text(encoding="utf-8"))
        for i, c in enumerate(nb["cells"]):
            if c["cell_type"] == "code":
                src = "".join(c["source"])
                compile(src, f"083h_cell_{i}.py", "exec")
                self.assertNotIn("Dr Uccello", src)
                self.assertNotIn("/content/drive", src)
                self.assertNotIn("MyDrive", src)
                self.assertNotIn("/working_dir/", src)
                self.assertNotIn("/tmp/", src)
                self.assertNotIn("assert ", src)

    def test_v14_03_fix_h2_h4_h5_cli_lock_readme_figures_and_docs(self):
        import subprocess
        proc = subprocess.run(
            [sys.executable, str(self.ROOT / "studies" / "083H_run_suite.py"), "verify"],
            capture_output=True, text=True, check=True,
        )
        self.assertIn("Suite 083H v14.0.0", proc.stdout)
        self.assertIn("verified cleanly", proc.stdout)

        lock = json.loads((self.ROOT / "integration" / "enter_ec.lock.json").read_text(encoding="utf-8"))
        self.assertIn(lock["enter_conjectures_version"], ("14.0.0", "16.0.0", "16.1.0", "17.0.0", "18.0.0", "92.0.0"))
        self.assertGreaterEqual(lock["total_studies"], 335)
        self.assertEqual(lock["suite_083H_studies_added"], 24)

        readme = (self.ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("Molecular Resilience Atlas 14.0", readme)
        self.assertIn("335 studies across 15 suites", readme)
        for fig in (
            "results/083H/figures/Fig1_083HvA_HvC_Glial_Redox_Circadian.png",
            "results/083H/figures/Fig2_083HvD_HvF_Translational_Buffering_Stoichiometry.png",
            "results/083H/figures/Fig3_083HvI_HvJ_Subtelomeric_Senescence_Specificity.png",
            "results/083H/figures/Fig4_083HvM_Evolutionary_Aging_Longevity_Opposition.png",
            "results/083H/figures/Fig5_083HvQ_HvR_Locked_MRS_Validation_and_RNA_Protein.png",
            "results/083H/figures/Fig6_083HvV_HvW_Coordination_Breakdown_and_Latent_States.png",
        ):
            self.assertIn(fig, readme)
            self.assertTrue((self.ROOT / fig).exists())
        self.assertTrue((self.ROOT / "docs" / "AUDIT_083H_v14.md").exists())
        self.assertTrue((self.ROOT / "docs" / "Programme_083H_Master_Summary.md").exists())




class TestSuite109Av15(unittest.TestCase):
    """v15.1.0 Suite 109A incorporation and forensic upgrades (A1-A5) verification."""

    ROOT = Path(__file__).resolve().parents[1]
    RES_109A = ROOT / "results" / "109A"

    def test_v15_01_fix_a1_a3_package_compiles_and_paths_discover(self):
        pkg = self.ROOT / "src" / "enter_conjectures" / "suite_109a"
        scripts = sorted(pkg.glob("*.py"))
        self.assertEqual(len(scripts), 8)
        for py in scripts:
            code = py.read_text(encoding="utf-8")
            compile(code, py.name, "exec")
            self.assertNotIn("/content/drive", code)
            self.assertNotIn("MyDrive", code)
            self.assertNotIn("Dr Uccello", code)
        from enter_conjectures.suite_109a.core_109a import Paths109A
        p = Paths109A.discover(create_dirs=False)
        self.assertEqual(p.out_dir.resolve(), self.RES_109A.resolve())

    def test_v15_02_fix_a1_portable_notebook_ast_and_zero_hardcoded_paths(self):
        nb = json.loads((self.ROOT / "notebooks" / "Programme_109A_24Studies.ipynb").read_text(encoding="utf-8"))
        for i, c in enumerate(nb["cells"]):
            if c["cell_type"] == "code":
                src = "".join(c["source"])
                compile(src, f"109a_cell_{i}.py", "exec")
                self.assertNotIn("/content/drive", src)
                self.assertNotIn("MyDrive", src)
                self.assertNotIn("/working_dir/", src)
                self.assertNotIn("/tmp/", src)
                self.assertNotIn("assert ", src)

    def test_v15_03_fix_a4_a5_cli_lock_readme_figures_and_docs(self):
        import subprocess
        proc = subprocess.run(
            [sys.executable, str(self.ROOT / "studies" / "109A_run_suite.py"), "verify"],
            capture_output=True, text=True, check=True,
        )
        self.assertIn("Suite 109A v15.1.0", proc.stdout)
        self.assertIn("verified cleanly", proc.stdout)

        lock = json.loads((self.ROOT / "integration" / "enter_ec.lock.json").read_text(encoding="utf-8"))
        self.assertEqual(lock["enter_conjectures_version"], "92.0.0")
        self.assertEqual(lock["total_studies"], 1737)
        self.assertEqual(lock["suite_109A_studies_added"], 24)

        readme = (self.ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("Molecular Resilience Atlas 15.1", readme)
        self.assertIn("359 studies across 16 suites", readme)
        for fig in (
            "results/109A/figures/fig01_109AvA_mc38_provenance_census.png",
            "results/109A/figures/fig02_109AvBC_mc38_tme_effects.png",
            "results/109A/figures/fig03_109AvDE_amphibian_brca1_bard1.png",
            "results/109A/figures/fig04_109AvF_brca1_dependencies.png",
            "results/109A/figures/fig05_109AvG_hrd_genomic_memory.png",
            "results/109A/figures/fig06_109AvH_pole_vs_mmr.png",
            "results/109A/figures/fig07_109AvN_b2m_discordance.png",
            "results/109A/figures/fig08_109AvO_cross_disease_meta.png",
            "results/109A/figures/fig09_109AvT_linc01278_sex_cancer.png",
            "results/109A/figures/fig10_109AvX_programme_evidence_atlas.png",
        ):
            self.assertIn(fig, readme)
            self.assertTrue((self.ROOT / fig).exists())
        self.assertTrue((self.ROOT / "docs" / "AUDIT_109A_v15.md").exists())
        self.assertTrue((self.ROOT / "docs" / "Programme_109A_Master_Summary.md").exists())


if __name__ == "__main__":
    unittest.main()


class TestSuite109Bv16(unittest.TestCase):
    ROOT = Path(__file__).resolve().parents[1]

    def test_v16_01_package_and_paths_discover(self):
        import ast
        pkg = self.ROOT / "src" / "enter_conjectures" / "suite_109b"
        scripts = sorted(pkg.glob("*.py"))
        self.assertEqual(len(scripts), 6)
        for sp in scripts:
            ast.parse(sp.read_text(encoding="utf-8"))
        from enter_conjectures.suite_109b.core_109b import Paths109B
        p = Paths109B.discover(create_dirs=False)
        self.assertTrue((p.results / "SHA256_MANIFEST_109B.json").exists())

    def test_v16_02_version_and_cli_verify(self):
        import subprocess
        import enter_conjectures
        self.assertEqual(enter_conjectures.__version__, "92.0.0")
        self.assertIn("109B", enter_conjectures.__suites__)
        self.assertTrue((self.ROOT / "docs" / "AUDIT_109B_v16.md").exists())
        self.assertTrue((self.ROOT / "docs" / "Programme_109B_Master_Summary.md").exists())
        r = subprocess.run(
            [sys.executable, str(self.ROOT / "studies" / "109B_run_suite.py"), "verify"],
            cwd=str(self.ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(r.returncode, 0, r.stderr)


class TestIntegratedGraderV161(unittest.TestCase):
    """v16.1.0 tests verifying native integration of enter-conjectures-grader v2.0.0."""

    def test_v161_01_package_and_lockfile_metadata(self):
        import enter_conjectures
        import enter_conjectures_grader

        self.assertEqual(enter_conjectures.__version__, "92.0.0")
        self.assertEqual(enter_conjectures.__grader_version__, "2.76.0")
        self.assertEqual(enter_conjectures_grader.__version__, "2.76.0")

        lock = json.loads((REPO_ROOT / "integration" / "enter_ec.lock.json").read_text(encoding="utf-8"))
        self.assertEqual(lock["enter_conjectures_version"], "92.0.0")
        ig = lock.get("integrated_grader", {})
        self.assertEqual(ig.get("package"), "enter_conjectures_grader")
        self.assertEqual(ig.get("version"), "2.76.0")
        self.assertEqual(ig.get("results_dir"), "results/grader")
        self.assertEqual(ig.get("outputs_files"), 14)

    def test_v161_02_docs_and_cli_wrapper(self):
        import ast

        self.assertTrue((REPO_ROOT / "docs" / "GRADER_v2.md").is_file())
        wrapper = REPO_ROOT / "studies" / "run_grader.py"
        self.assertTrue(wrapper.is_file())
        ast.parse(wrapper.read_text(encoding="utf-8"), filename=str(wrapper))

        pp = (REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8")
        self.assertIn('enter-grade = "enter_conjectures_grader.cli:main"', pp)

    def test_v161_03_live_audit_cli_runs_cleanly(self):
        import subprocess

        res = subprocess.run(
            [sys.executable, str(REPO_ROOT / "studies" / "run_grader.py"), "audit"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=True,
        )
        self.assertIn("DRIFT-01", res.stdout)
        self.assertIn("DRIFT-10", res.stdout)

    def test_v161_04_readme_agent_spec_and_grader_integration(self):
        readme = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("LLM & Autonomous Agent Specification", readme)
        self.assertIn("src/enter_conjectures_grader/", readme)
        self.assertIn("results/grader/study_grades_1541.json", readme)
        self.assertIn("studies/run_grader.py", readme)
        self.assertNotIn("www.google.com/search?q=", readme)


class TestSuite109Cv17(unittest.TestCase):
    """v17.0.0 tests verifying Suite 109C (24 studies), C1-C6 fixes, and Grader v2.1.0 (395 studies)."""

    def test_v17_01_version_suites_and_lockfile(self):
        import enter_conjectures
        import enter_conjectures_grader

        self.assertEqual(enter_conjectures.__version__, "92.0.0")
        self.assertEqual(enter_conjectures.__grader_version__, "2.76.0")
        self.assertEqual(enter_conjectures_grader.__version__, "2.76.0")
        self.assertEqual(len(enter_conjectures.__suites__), 82)
        self.assertIn("109C", enter_conjectures.__suites__)

        lock = json.loads((REPO_ROOT / "integration" / "enter_ec.lock.json").read_text(encoding="utf-8"))
        self.assertEqual(lock["enter_conjectures_version"], "92.0.0")
        self.assertEqual(lock["total_studies"], 1737)
        self.assertEqual(lock["suite_109c"]["studies"], 24)
        self.assertEqual(lock["integrated_grader"]["graded_studies"], 659)
        self.assertEqual(lock["integrated_grader"]["graded_conjectures"], 342)

    def test_v17_02_notebook_valid_json_and_portable(self):
        import ast

        nb_path = REPO_ROOT / "notebooks" / "Programme_109C_24Studies.ipynb"
        self.assertTrue(nb_path.is_file())
        raw = nb_path.read_text(encoding="utf-8")
        self.assertNotIn("/content/drive", raw)
        self.assertNotIn("MyDrive", raw)
        nb = json.loads(raw)
        self.assertGreaterEqual(len(nb.get("cells", [])), 4)
        for c in nb["cells"]:
            if c.get("cell_type") == "code":
                ast.parse("".join(c.get("source", [])))

    def test_v17_03_cli_verify_and_audit_drift_11(self):
        import subprocess

        r1 = subprocess.run(
            [sys.executable, str(REPO_ROOT / "studies" / "109C_run_suite.py"), "verify"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=True,
        )
        self.assertIn("PASS", r1.stdout)

        r2 = subprocess.run(
            [sys.executable, str(REPO_ROOT / "studies" / "run_grader.py"), "audit"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=True,
        )
        self.assertIn("DRIFT-11", r2.stdout)

    def test_v17_04_docs_and_readme_updated(self):
        self.assertTrue((REPO_ROOT / "docs" / "AUDIT_109C_v17.md").is_file())
        self.assertTrue((REPO_ROOT / "docs" / "Programme_109C_Master_Summary.md").is_file())
        readme = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("v17.0.0", readme)
        self.assertIn("395", readme)
        self.assertIn("109C_run_suite.py", readme)
        self.assertIn("AUDIT_109C_v17.md", readme)
