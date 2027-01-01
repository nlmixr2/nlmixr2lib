FDA_2011_ruxolitinib_spleen <- function() {
  description <- paste(
    "Indirect-response exposure-response PK/PD model for spleen volume (cm^3)",
    "during oral ruxolitinib (INCB018424; Jakafi) treatment in adults with",
    "myelofibrosis (sponsor's final model as summarised in the FDA Clinical",
    "Pharmacology and Biopharmaceutics Review of NDA 202192, Section 3.1.2",
    "Table 3, and used by the FDA reviewer for Figure 7 simulations; pooled",
    "Studies 251, 351 and 352). Individual average steady-state plasma",
    "ruxolitinib concentration (CSS_RUXOLITINIB, nmol/L) inhibits the",
    "zero-order spleen volume production rate kin (= kout * ORGVOL_SPLEEN) via",
    "an inhibitory Emax term with an additive fractional placebo growth term",
    "Eplc = 0.0505. JAK2 V617F mutation status and female sex reduce IC50",
    "(414 nM for JAK2 V617F-negative males, 206 nM for JAK2 V617F-positive or",
    "unknown males, and a 41% proportional reduction in females). Additive IIV",
    "on Eplc, log-normal IIV on kout and IC50, and proportional residual error",
    "(9.18% CV)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Jakafi (ruxolitinib phosphate) tablets, NDA 202192 (ORIG-1; Incyte",
    "Corporation), myelofibrosis: Clinical Pharmacology and Biopharmaceutics",
    "Review, Section 4.3.2 Pharmacometrics Review (primary reviewers S. Brar",
    "and J. Wang; secondary reviewer C. Garnett), Section 3.1.2 Table 3",
    "'Parameters of the Final Indirect Response PK/PD Model for Changes in",
    "Spleen Volume' (PM Review p. 9, PDF p. 525; citing Sponsor Report",
    "dmb-11-05-1 Table 30, p. 159) and Section 4.3.2 Figure 7 (PM Review",
    "pp. 19-20, PDF pp. 535-536). Decision date 2011-11-16.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2024/202192Orig1s000.pdf.",
    sep = " "
  )
  vignette <- "FDA_2011_ruxolitinib"
  units <- list(
    time = "h",
    dosing = "n/a (exposure-response model driven by CSS_RUXOLITINIB in nmol/L)",
    concentration = "cm^3 (spleen volume)"
  )

  compartmentData <- list(
    spleen = list(
      analyte = "spleen volume",
      units = "cm^3",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CSS_RUXOLITINIB = list(
      description = "Individual average daily steady-state plasma concentration of ruxolitinib",
      units = "nmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Computed as average daily free-base dose / (24 h * CL/F) * (1e6 /",
        "306.37) from the upstream population PK model",
        "(FDA_2011_ruxolitinib_sponsor or FDA_2011_ruxolitinib_reviewer). Set to",
        "0 for placebo arms. Drives the inhibitory Emax term on spleen volume",
        "production rate kin."
      ),
      source_name = "Css(ave)"
    ),
    ORGVOL_SPLEEN = list(
      description = "Baseline spleen volume measured by MRI or CT",
      units = "cm^3",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "1 cm^3 = 1 mL. Sets both the initial condition spleen(0) and the",
        "pre-treatment zero-order production rate kin = kout * ORGVOL_SPLEEN.",
        "FDA Figure 7 simulations use 2500 cm^3; Study 351 median baseline",
        "spleen volume was 2595 cm^3 (range 478-8881 cm^3)."
      ),
      source_name = "SV_0"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Proportional shift of -0.410 on IC50: IC50_j = IC50_male * (1 - 0.410 * SEXF_j), a 41% reduction in females (Section 3.1.2, PM Review p. 9 / PDF p. 525).",
      source_name = "SEXF"
    ),
    TUM_JAK2_V617F_MUT = list(
      description = "Somatic JAK2 V617F mutation status indicator (1 = positive or unknown, 0 = negative)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (JAK2 V617F mutation negative)",
      notes = paste(
        "Source equation (PM Review p. 9 / PDF p. 525): IC50_j = (414 * (1 -",
        "JAK_j) + 206 * JAK_j) * (1 - 0.41 * SEXF_j). Unknown mutation status is",
        "pooled with positive per Table 3 row label 'positive (or unknown)'."
      ),
      source_name = "JAK"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 682L,
    n_studies = 3L,
    age_range = "Study 351 median 68 (range 40-91) years; Study 352 median 66 (range 35-85) years",
    sex_female_pct = 45.0,
    disease_state = "Primary myelofibrosis (PMF), post-polycythemia vera myelofibrosis (PPV-MF), or post-essential thrombocythemia myelofibrosis (PET-MF)",
    dose_range = "Placebo / best available therapy, or oral ruxolitinib 10-50 mg BID or 25-200 mg QD across Studies 251 (N=154), 351 (N=309) and 352 (N=219)",
    baseline_spleen_volume = "Study 351 median 2595 cm^3 (range 478-8881); Study 352 median 2381 cm^3 (range 451-7765)",
    jak2_v617f_positive_pct = "Study 351 ~73-80%; Study 352 ~66-74%",
    notes = paste(
      "Pooled Studies INCB 18424-251 (N=154), 351 (N=309) and 352 (N=219)",
      "(Section 3.1.1; total enrolled N=682, exact evaluable spleen-volume PD",
      "count not separately printed in the FDA review; datasets pd2votc.xpt and",
      "pd2votw.xpt in Table 8). Fitted by the sponsor (Report dmb-11-05-1 Table",
      "30, p. 159) and verified by the FDA reviewer."
    )
  )

  ini({
    # Note: Table 3 prints 'Eplc (cm^3)' in the row label, which is a source
    # typo; the printed equation I(Css_ave) = 1 + Eplc - Imax*Css/(IC50 + Css)
    # shows Eplc is a dimensionless fractional shift on kin.
    pmax <- 0.0505; label("Placebo fractional effect on spleen volume production Eplc (fraction)") # Table 3 (PM Review p. 9, PDF p. 525): Eplc = 0.0505 (%SEM 32.9)
    lkout <- log(0.00145); label("First-order spleen volume removal rate constant kout (1/h)") # Table 3: kout = 0.00145 hr^-1 (%SEM 16.2)
    limax <- log(0.765); label("Maximum fractional inhibition of spleen volume production Imax (fraction)") # Table 3: Imax = 0.765 (%SEM 9.14), IIV NE
    lic50 <- log(414); label("Ruxolitinib Css(ave) for half-maximal inhibition in JAK2 V617F-negative males (nmol/L)") # Table 3: IC50 negative JAK2V617F = 414 nM (%SEM 17.0)
    cov_tum_jak2_v617f_mut_ic50 <- log(206 / 414); label("Log-ratio shift in IC50 for JAK2 V617F-positive or unknown subjects (unitless)") # Table 3: IC50 positive/unknown = 206 nM (%SEM 14.5) vs negative 414 nM
    cov_sexf_ic50 <- -0.410; label("Proportional shift in IC50 for female subjects (fraction)") # Table 3: Proportional shift in IC50 for female subjects = -0.410 (%SEM 25.9)

    # IIV: additive SD on Eplc; log-normal %CV on kout and IC50 (omega^2 = log(1 + CV^2))
    etapmax ~ 0.012321 # Table 3: Eplc IIV = 0.111 SD (%SEM 23.0); additive variance = 0.111^2
    etalkout ~ 0.34058 # Table 3: kout IIV = 63.7 %CV (%SEM 34.0); log(1 + 0.637^2)
    etalic50 ~ 0.25840 # Table 3: IC50 IIV = 54.3 %CV (%SEM 43.7), shared across subgroups; log(1 + 0.543^2)

    propSd_spleen <- 0.0918; label("Proportional residual error SD on spleen volume (fraction)") # Table 3: RV (%CV) = 9.18 (%SEM 17.1)
  })

  model({
    eplc <- pmax + etapmax
    kout <- exp(lkout + etalkout)
    imax <- exp(limax)
    # Exact reproduction of: IC50_j = (414*(1 - JAK_j) + 206*JAK_j) * (1 - 0.410*SEXF_j) * exp(eta)
    ic50 <- exp(lic50 + cov_tum_jak2_v617f_mut_ic50 * TUM_JAK2_V617F_MUT + etalic50) *
      (1 + cov_sexf_ic50 * SEXF)

    kin <- kout * ORGVOL_SPLEEN
    inh <- 1 + eplc - (imax * CSS_RUXOLITINIB) / (ic50 + CSS_RUXOLITINIB)

    d/dt(spleen) <- kin * inh - kout * spleen
    spleen(0) <- ORGVOL_SPLEEN

    spleen ~ prop(propSd_spleen)
  })
}
