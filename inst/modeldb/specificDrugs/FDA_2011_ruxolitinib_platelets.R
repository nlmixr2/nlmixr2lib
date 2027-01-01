FDA_2011_ruxolitinib_platelets <- function() {
  description <- paste(
    "Indirect-response exposure-response PK/PD model for platelet count",
    "(10^9/L) during oral ruxolitinib (INCB018424; Jakafi) treatment in adults",
    "with myelofibrosis (sponsor's final per-protocol Model A as summarised in",
    "the FDA Clinical Pharmacology and Biopharmaceutics Review of NDA 202192,",
    "Section 3.2.2 Table 5, and used by the FDA reviewer for Figures 3, 4 and 5;",
    "pooled Studies 251, 351 and 352). Individual average steady-state plasma",
    "ruxolitinib concentration (CSS_RUXOLITINIB, nmol/L) inhibits the",
    "zero-order platelet formation rate kin (= kout * PLT0) via an inhibitory",
    "Emax function with Imax fixed to 1.00 and IC50 = 204 nM. No placebo effect",
    "and no statistically significant covariates. Log-normal IIV on baseline",
    "platelet count (276 x 10^9/L, 56.7% CV), kout (0.00130/h, 112% CV) and",
    "IC50 (98.2% CV), with log-normal residual error (SD = 0.239 on log_e scale)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Jakafi (ruxolitinib phosphate) tablets, NDA 202192 (ORIG-1; Incyte",
    "Corporation), myelofibrosis: Clinical Pharmacology and Biopharmaceutics",
    "Review, Section 4.3.2 Pharmacometrics Review (primary reviewers S. Brar",
    "and J. Wang; secondary reviewer C. Garnett), Section 3.2.2 Table 5",
    "'Parameters of the Final Indirect Response PK/PD Model for Platelet Count",
    "(Per-protocol)' (PM Review pp. 12-13, PDF pp. 528-529; citing Sponsor",
    "Report dmb-11-05-1 Table 43, p. 173), Section 1.1.2 Figure 3 (PM Review",
    "p. 5), Section 1.1.3 Figure 4 (PM Review p. 7) and Section 4.3.1 Figure 5",
    "(PM Review p. 18). Decision date 2011-11-16.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2024/202192Orig1s000.pdf.",
    sep = " "
  )
  vignette <- "FDA_2011_ruxolitinib"
  units <- list(
    time = "h",
    dosing = "n/a (exposure-response model driven by CSS_RUXOLITINIB in nmol/L)",
    concentration = "10^9/L (platelet count)"
  )

  compartmentData <- list(
    PLT = list(
      analyte = "platelets",
      units = "10^9/L",
      specimen = "whole blood",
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
        "0 for placebo arms. Drives the inhibitory Emax term on zero-order",
        "platelet formation rate kin."
      ),
      source_name = "Css(ave)"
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
    baseline_platelets = "Study 351 median 251 x 10^9/L; Study 352 median 236 x 10^9/L; model population baseline 276 x 10^9/L",
    notes = paste(
      "Per-protocol population (Model A, majority of study participants",
      "regardless of dose changes and blood transfusions) pooled across Studies",
      "INCB 18424-251 (N=154), 351 (N=309) and 352 (N=219) (Section 3.2.1;",
      "total enrolled N=682, exact per-protocol count not separately printed in",
      "the FDA review; dataset pd2plta.xpt in Table 8). Fitted by the sponsor",
      "(Report dmb-11-05-1 Table 43, p. 173) and used by the FDA reviewer for",
      "dosing-regimen simulations (Figures 3, 4 and 5)."
    )
  )

  ini({
    lrbase <- log(276); label("Baseline platelet count PLT0 (10^9/L)") # Table 5 (PM Review p. 13, PDF p. 529): Baseline Platelet Count = 276 x 10^9/L (%SEM 3.95)
    lkout <- log(0.00130); label("First-order platelet removal rate constant kout (1/h)") # Table 5: kout = 0.00130 hr^-1 (%SEM 10.3)
    limax <- fixed(log(1.00)); label("Maximum fractional inhibition of platelet production Imax (fraction)") # Table 5: Imax = 1.00 FIXED, IIV NE
    lic50 <- log(204); label("Ruxolitinib Css(ave) for half-maximal inhibition IC50 (nmol/L)") # Table 5: IC50 = 204 nM (%SEM 7.60)

    # Log-normal IIV: Table 5 prints %CV; omega^2 = log(1 + CV^2)
    etalrbase ~ 0.27876 # Table 5: Baseline Platelet Count IIV = 56.7 %CV (%SEM 7.80); log(1 + 0.567^2)
    etalkout ~ 0.81288 # Table 5: kout IIV = 112 %CV (%SEM 11.2); log(1 + 1.12^2)
    etalic50 ~ 0.67515 # Table 5: IC50 IIV = 98.2 %CV (%SEM 18.9); log(1 + 0.982^2)

    expSd_PLT <- 0.239; label("Log-scale residual error SD on platelet count (unitless)") # Table 5: RV (SD, log_e units) = 0.239 (%SEM 5.95)
  })

  model({
    rbase <- exp(lrbase + etalrbase)
    kout <- exp(lkout + etalkout)
    imax <- exp(limax)
    ic50 <- exp(lic50 + etalic50)

    kin <- kout * rbase
    inh <- 1 - (imax * CSS_RUXOLITINIB) / (ic50 + CSS_RUXOLITINIB)

    d/dt(PLT) <- kin * inh - kout * PLT
    PLT(0) <- rbase

    PLT ~ lnorm(expSd_PLT)
  })
}
