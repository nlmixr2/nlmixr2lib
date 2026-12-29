Nagase_2020_gefitinib_nsclc_tgi <- function() {
  description <- paste(
    "Bayesian hierarchical tumor growth and treatment resistance dynamics (TGI)",
    "model comparing gefitinib versus carboplatin/paclitaxel chemotherapy in",
    "EGFR-mutation-positive and EGFR-mutation-negative East Asian adults with",
    "advanced non-small cell lung cancer from the IPASS phase III trial",
    "(NCT00322452; Nagase 2020). Volumetric tumor burden tumor_vol (cm^3,",
    "approximated as a sphere of diameter equal to the RECIST sum of longest",
    "diameters in cm) follows the closed-form solution of the Claret-type",
    "differential equation dy/dt = (kgr - Delta_lambda * exp(-alpha * t)) * y,",
    "with no pharmacokinetics: y(t) = Y0 * exp(kgr * t - (Delta_lambda / alpha)",
    "* (1 - exp(-alpha * t))), matching the authors' Stan implementation.",
    "Typical values of kgr, Delta_lambda and alpha are stratified across the",
    "four treatment-by-EGFR groups (TRT_GEFITINIB x TUM_EGFR_MUT), and baseline",
    "tumor volume is stratified by EGFR mutation status. Shared log-normal",
    "inter-individual variability acts on all four parameters with log-normal",
    "residual error. Time is in weeks.",
    sep = " "
  )
  reference <- paste(
    "Nagase M, Aksenov S, Yan H, Dunyak J, Al-Huniti N.",
    "Modeling Tumor Growth and Treatment Resistance Dynamics Characterizes",
    "Different Response to Gefitinib or Chemotherapy in Non-Small Cell Lung",
    "Cancer. CPT Pharmacometrics Syst Pharmacol. 2020;9(3):143-152.",
    "doi:10.1002/psp4.12490. PMID: 31920008. PMCID: PMC7080537.",
    "Structural equations and Stan/R code from Supporting Information",
    "(psp412490-sup-0016-Supinfo.docx); typical values from Table 1;",
    "inter-individual and residual standard deviations from Supplementary",
    "Table S4. Tumor dynamics form follows Claret et al. J Clin Oncol.",
    "2009;27(25):4103-4108.",
    sep = " "
  )
  vignette <- "Nagase_2020_gefitinib_nsclc_tgi"

  paper_specific_parameters <- c(
    "lres_chemo_egfr_neg",
    "lres_chemo_egfr_pos",
    "lres_gefi_egfr_neg",
    "lres_gefi_egfr_pos"
  )
  units <- list(
    time = "week",
    dosing = "none (no drug input; treatment arm enters via the binary TRT_GEFITINIB indicator)",
    concentration = "cm^3 (the observed variable tumor_vol is spherical tumor volume derived from RECIST SLD, not a drug concentration)"
  )

  covariateData <- list(
    TUM_EGFR_MUT = list(
      description = "Tumor EGFR-activating mutation status determined by biopsy",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (EGFR mutation negative / wild type)",
      notes = paste(
        "Time-fixed per subject. 1 = EGFR-mutation positive (n = 219 in IPASS",
        "analysis set: 111 gefitinib, 108 chemotherapy); 0 = EGFR-mutation",
        "negative (n = 125: 59 gefitinib, 66 chemotherapy). In the published R",
        "and Stan script (psp412490-sup-0016-Supinfo.docx), EFGR = 1 for",
        "Positive and 0 for Negative, and the Stan index EGFR = EFGR + 1 maps",
        "index 1 to EGFR-negative (lTV_Y0[1], Table S4 TV_Y0_0) and index 2 to",
        "EGFR-positive (lTV_Y0[2], Table S4 TV_Y0_egfr). Selects baseline tumor",
        "volume and, jointly with TRT_GEFITINIB, the four group-specific",
        "typical values of kgr, Delta_lambda and alpha.",
        sep = " "
      ),
      source_name = "EGFRMUT / EFGR"
    ),
    TRT_GEFITINIB = list(
      description = "Randomized first-line treatment arm indicator (gefitinib vs carboplatin/paclitaxel chemotherapy)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (carboplatin plus paclitaxel chemotherapy)",
      notes = paste(
        "Time-fixed per subject. 1 = gefitinib arm (n = 170: 111 EGFR+,",
        "59 EGFR-); 0 = carboplatin/paclitaxel chemotherapy arm (n = 174:",
        "108 EGFR+, 66 EGFR-). Matches the published R script encoding",
        "GEFI = ifelse(TRT01P == 'Gefitinib', 1, 0). Jointly with TUM_EGFR_MUT",
        "defines the four Stan groups: GR=1 (TRT_GEFITINIB=1, TUM_EGFR_MUT=1),",
        "GR=2 (0, 1), GR=3 (1, 0), GR=4 (0, 0).",
        sep = " "
      ),
      source_name = "TRT01P / GEFI"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 344L,
    n_studies = 1L,
    n_observations = 1837L,
    age_range = "27-82 years (IQR 51-67)",
    age_median = "59 years",
    race_ethnicity = c(
      Chinese = 36.0,
      Japanese = 26.5,
      Asian_other = 37.2,
      Other = 0.3
    ),
    disease_state = "locally advanced or metastatic non-small cell lung cancer (NSCLC), first-line therapy",
    dose_range = "gefitinib (Iressa) or carboplatin plus paclitaxel chemotherapy (IPASS phase III protocol; dose and PK are not model inputs)",
    regions = "East Asia (IPASS multicenter study, NCT00322452; China sites excluded in the modeling script)",
    notes = paste(
      "Methods ('Clinical data', p. 144) and Supporting Information R script:",
      "344 NSCLC patients with 1,837 RECIST target-lesion SLD measurements",
      "(mean 5.34 measurements/patient, max 17; mean follow-up 25.94 weeks,",
      "max 96.86 weeks). Subgroup counts: 111 Gefi/EGFR+, 108 Chemo/EGFR+,",
      "59 Gefi/EGFR-, 66 Chemo/EGFR-. Ethnicity counts: 124 Chinese descent,",
      "91 Japanese, 128 other Asian, 1 other. Sex and body weight were not",
      "reported in Nagase 2020. Fitted in Stan (rstan 2.17.3, R 3.4.1; 4",
      "chains x 1,000 thinned post-warmup MCMC samples).",
      sep = " "
    )
  )

  ini({
    # Baseline spherical tumor volume Y0 (cm^3). Table 1 prints the unit as
    # mm^3 and swaps the EGFR+/EGFR- labels relative to the Stan fit; the
    # published R/Stan script (Supinfo.docx) converts SLD from mm to cm before
    # computing (4/3)*pi*(SLD/2)^3 (so volume is in cm^3) and maps TV_Y0[1]
    # (292.70) to EGFR-negative (EGFR=1) and TV_Y0[2] (133.94) to EGFR-positive
    # (EGFR=2), matching Table S2, Table S4, and Figure 2.
    lrbase_egfr_neg <- log(292.70)
    label("Typical baseline tumor volume Y0 in EGFR-negative patients (cm^3)") # Table 1 mean 292.70 (Stan TV_Y0[1], EGFR- per Supinfo.docx and Table S4 TV_Y0_0 = 5.664)
    lrbase_egfr_pos <- log(133.94)
    label("Typical baseline tumor volume Y0 in EGFR-positive patients (cm^3)") # Table 1 mean 133.94 (Stan TV_Y0[2], EGFR+ per Supinfo.docx and Table S4 TV_Y0_egfr = 4.889)

    # Net exponential growth rate of fully resistant tumors kgr (1/week); Table 1 means.
    lkgrow_gefi_egfr_pos <- log(0.0092)
    label("Net tumor growth rate kgr for gefitinib in EGFR-positive NSCLC (1/week)") # Table 1 'TV_kgr' Gefi+ mean 0.0092 (SD 0.0020; median 0.0090)
    lkgrow_chemo_egfr_pos <- log(0.0101)
    label("Net tumor growth rate kgr for chemotherapy in EGFR-positive NSCLC (1/week)") # Table 1 'TV_kgr' Ch+ mean 0.0101 (SD 0.0022; median 0.0098)
    lkgrow_gefi_egfr_neg <- log(0.0227)
    label("Net tumor growth rate kgr for gefitinib in EGFR-negative NSCLC (1/week)") # Table 1 'TV_kgr' Gefi- mean 0.0227 (SD 0.0081; median 0.0217)
    lkgrow_chemo_egfr_neg <- log(0.0176)
    label("Net tumor growth rate kgr for chemotherapy in EGFR-negative NSCLC (1/week)") # Table 1 'TV_kgr' Ch- mean 0.0176 (SD 0.0058; median 0.0167)

    # Maximum initial drug effect on net tumor growth rate Delta_lambda (1/week); Table 1 means.
    lkkill_gefi_egfr_pos <- log(0.3099)
    label("Maximum initial drug effect Delta_lambda for gefitinib in EGFR-positive NSCLC (1/week)") # Table 1 'TV_Delta_lambda' Gefi+ mean 0.3099 (SD 0.0335; median 0.3088)
    lkkill_chemo_egfr_pos <- log(0.2325)
    label("Maximum initial drug effect Delta_lambda for chemotherapy in EGFR-positive NSCLC (1/week)") # Table 1 'TV_Delta_lambda' Ch+ mean 0.2325 (SD 0.0303; median 0.2307)
    lkkill_gefi_egfr_neg <- log(0.0410)
    label("Maximum initial drug effect Delta_lambda for gefitinib in EGFR-negative NSCLC (1/week)") # Table 1 'TV_Delta_lambda' Gefi- mean 0.0410 (SD 0.0248; median 0.0355)
    lkkill_chemo_egfr_neg <- log(0.1758)
    label("Maximum initial drug effect Delta_lambda for chemotherapy in EGFR-negative NSCLC (1/week)") # Table 1 'TV_Delta_lambda' Ch- mean 0.1758 (SD 0.0391; median 0.1713)

    # Rate of resistance emergence alpha (1/week); Table 1 means.
    lres_gefi_egfr_pos <- log(0.1356)
    label("Rate of resistance emergence alpha for gefitinib in EGFR-positive NSCLC (1/week)") # Table 1 'TV_alpha' Gefi+ mean 0.1356 (SD 0.0183; median 0.1341)
    lres_chemo_egfr_pos <- log(0.1956)
    label("Rate of resistance emergence alpha for chemotherapy in EGFR-positive NSCLC (1/week)") # Table 1 'TV_alpha' Ch+ mean 0.1956 (SD 0.0340; median 0.1922)
    lres_gefi_egfr_neg <- log(0.1810)
    label("Rate of resistance emergence alpha for gefitinib in EGFR-negative NSCLC (1/week)") # Table 1 'TV_alpha' Gefi- mean 0.1810 (SD 0.2728; median 0.1031)
    lres_chemo_egfr_neg <- log(0.1838)
    label("Rate of resistance emergence alpha for chemotherapy in EGFR-negative NSCLC (1/week)") # Table 1 'TV_alpha' Ch- mean 0.1838 (SD 0.0628; median 0.1733)

    # Shared inter-individual variability (diagonal; Supplementary Table S4
    # reports standard deviations omega on the natural-log scale, so
    # variance = omega^2).
    etalrbase ~ 1.902^2 # Table S4 'omega_K0' (Stan 'omega_Y0') mean 1.902 (SD 0.076) -> 1.902^2 = 3.617604
    etalkgrow ~ 1.057^2 # Table S4 'omega_kgr' mean 1.057 (SD 0.077) -> 1.057^2 = 1.117249
    etalkkill ~ 0.788^2 # Table S4 'omega_Delta' mean 0.788 (SD 0.060) -> 0.788^2 = 0.620944
    etalres ~ 0.903^2 # Table S4 'omega_alpha' mean 0.903 (SD 0.090) -> 0.903^2 = 0.815409

    # Log-normal measurement error (Methods: m ~ logN(log(y_t), sigma);
    # Stan: ly[i] ~ normal(lhat_y[i], sigma)).
    expSd <- 0.400
    label("Log-normal residual error SD on tumor volume (unitless)") # Table S4 'sigma' mean 0.400 (SD 0.010; 95% CrI 0.381-0.420)
  })

  model({
    # 1. Group indicators matching Stan GR = 1..4 (Supinfo.docx):
    #    GR=1: Gefi / EGFR+; GR=2: Chemo / EGFR+;
    #    GR=3: Gefi / EGFR-; GR=4: Chemo / EGFR-.
    g1 <- TRT_GEFITINIB * TUM_EGFR_MUT
    g2 <- (1 - TRT_GEFITINIB) * TUM_EGFR_MUT
    g3 <- TRT_GEFITINIB * (1 - TUM_EGFR_MUT)
    g4 <- (1 - TRT_GEFITINIB) * (1 - TUM_EGFR_MUT)

    # 2. Group-specific log typical values and individual parameters.
    lrbase_tv <- (1 - TUM_EGFR_MUT) * lrbase_egfr_neg +
      TUM_EGFR_MUT * lrbase_egfr_pos
    lkgrow_tv <- g1 * lkgrow_gefi_egfr_pos +
      g2 * lkgrow_chemo_egfr_pos +
      g3 * lkgrow_gefi_egfr_neg +
      g4 * lkgrow_chemo_egfr_neg
    lkkill_tv <- g1 * lkkill_gefi_egfr_pos +
      g2 * lkkill_chemo_egfr_pos +
      g3 * lkkill_gefi_egfr_neg +
      g4 * lkkill_chemo_egfr_neg
    lres_tv <- g1 * lres_gefi_egfr_pos +
      g2 * lres_chemo_egfr_pos +
      g3 * lres_gefi_egfr_neg +
      g4 * lres_chemo_egfr_neg

    lrbase_i <- lrbase_tv + etalrbase
    kgrow <- exp(lkgrow_tv + etalkgrow)
    kkill <- exp(lkkill_tv + etalkkill)
    res <- exp(lres_tv + etalres)

    # 3. Closed-form solution of Eq. 1 (Eq. 2 and Stan transformed parameters
    #    'lhat_y[i] = lY0 + kgr * time - Delta / alpha * (1 - exp(-alpha * time))').
    #    Bounded on the log scale at [-500, 500] only to prevent IEEE-754
    #    underflow/overflow on extreme tail random-effect draws.
    log_tumor_vol <- lrbase_i + kgrow * t - (kkill / res) * (1 - exp(-res * t))
    tumor_vol <- exp(min(max(log_tumor_vol, -500), 500))

    # 4. Log-normal residual error on volumetric tumor burden (cm^3).
    tumor_vol ~ lnorm(expSd)
  })
}
