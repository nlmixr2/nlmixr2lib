vanMaanen_2025_amyloid_page11724 <- function() {
  description <- paste(
    "Joint exposure-response indirect-response (turnover) model of brain",
    "amyloid plaque burden (Centiloid, CL) in Alzheimer's disease patients",
    "from PAGE 33 (2025) Abstr 11724 and its accompanying poster.",
    "Zero-order plaque formation (Kin) is inhibited by the BACE1 inhibitor",
    "verubecestat via an Imax function of steady-state plasma AUC (Imax",
    "fixed at 1; AUC50 = 0.402 uM*h), and first-order plaque elimination",
    "(Kout) is linearly stimulated by four anti-amyloid monoclonal antibodies",
    "(aducanumab, donanemab, gantenerumab, lecanemab) via",
    "slope_mAb * (AUC_mAb / MW_mAb) with distinct slopes per mAb.",
    "Individual observed baseline PET (PLAQUE_BL) serves as the initial",
    "condition at t = 0; no inter-individual variability (IIV) parameters",
    "are reported in the poster or abstract. Fitted in NONMEM to individual",
    "verubecestat APECS Phase 3 data (n = 188; 65 placebo, 123 verubecestat)",
    "pooled with summary-level PET data from literature for the four mAbs,",
    "and externally validated on ADNI natural progression data (n = 521).",
    "Earlier conference fit distinct from the later journal-article fit in",
    "vanMaanen_2025_amyloid (notably donanemab slope 907 vs 1120 1/(mM*day)).",
    sep = " "
  )
  reference <- paste(
    "Van Maanen E, Rodney S, Bennacef I, Duffull S, Stone J.",
    "Joint Exposure-Response Analysis of PET Amyloid Plaque Data from the",
    "BACE1 Inhibitor Verubecestat and Amyloid mAbs Trials Enhances the",
    "Understanding of Drug Effects.",
    "PAGE 33 (2025) Abstr 11724 [www.page-meeting.org/?abstract=11724].",
    sep = " "
  )
  vignette <- "vanMaanen_2025_amyloid_page11724"

  paper_specific_compartments <- c("plaque")

  units <- list(
    time = "day",
    dosing = paste(
      "none (no dosing events; drug exposure enters via the time-varying",
      "steady-state AUC covariates AUC_VERUB, AUC_ADU, AUC_DON, AUC_GAN,",
      "AUC_LEC; see covariateData for units)",
      sep = " "
    ),
    concentration = paste(
      "Amyloid plaque burden 'plaque' in Centiloid units (CL);",
      "additive residual error on plaque.",
      sep = " "
    )
  )

  compartmentData <- list(
    plaque = list(
      analyte = "amyloid-beta plaque (amyloid PET, Centiloid scale)",
      units = "CL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    PLAQUE_BL = list(
      description = paste(
        "Per-subject observed baseline brain amyloid plaque burden on the",
        "Centiloid (CL) scale, used as the initial condition plaque(0) at",
        "t = 0 before drug exposure (Poster Methods: 'Observed individual",
        "baseline PET data was used as starting condition').",
        sep = " "
      ),
      units = "CL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Required per-subject baseline covariate. Typical natural-progression",
        "simulations in Poster Figure 4 start at 10 CL (reaching ~85 CL",
        "before 2-year treatment); dose-titration simulations in Poster",
        "Figure 5 start at 100 CL.",
        sep = " "
      ),
      source_name = "Observed individual baseline PET (Poster Methods)"
    ),
    AUC_VERUB = list(
      description = paste(
        "Verubecestat plasma steady-state AUC over 24 h driving inhibition",
        "of zero-order plaque formation Kin via",
        "INH_verub = Imax * AUC_VERUB / (AUC_VERUB + AUC50) (Poster Figure 1).",
        "Set to 0 when verubecestat is not administered.",
        sep = " "
      ),
      units = "uM*h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying step-wise exposure input (supplied from an external",
        "PK model; poster does not embed a PK layer). Must be in uM*h to",
        "match AUC50 (0.402 uM*h). Back-computing from the poster Results",
        "statement of 91.8% inhibition at a typical 40 mg QD exposure gives",
        "AUC_VERUB ~= 4.50 uM*h.",
        sep = " "
      ),
      source_name = "AUC_verub (Poster Figure 1)"
    ),
    AUC_ADU = list(
      description = paste(
        "Aducanumab serum steady-state 4-week AUC driving linear stimulation",
        "of plaque elimination Kout via Stim_adu = slope_adu * (AUC_ADU /",
        "MW_ADU) (Poster Figure 1). Set to 0 when aducanumab is not",
        "administered.",
        sep = " "
      ),
      units = "mg*day/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying step-wise exposure input in mg*day/L so that",
        "AUC_ADU / MW_ADU (with MW_ADU = 145912 g/mol) yields mmol*day/L",
        "(= mM*day), matching slope_adu in 1/(mM*day). Poster Table 2",
        "reports a 9.3-fold increase in Kout at 10 mg/kg Q4W (corresponding",
        "to AUC_ADU ~= 1694 mg*day/L).",
        sep = " "
      ),
      source_name = "AUC_mAb for aducanumab (Poster Figure 1)"
    ),
    AUC_DON = list(
      description = paste(
        "Donanemab serum steady-state 4-week AUC driving linear stimulation",
        "of plaque elimination Kout via Stim_don = slope_don * (AUC_DON /",
        "MW_DON) (Poster Figure 1). Set to 0 when donanemab is not",
        "administered.",
        sep = " "
      ),
      units = "mg*day/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying step-wise exposure input in mg*day/L; divided in",
        "model() by MW_DON = 145087 g/mol. Poster Table 2 reports a",
        "15.2-fold increase in Kout at 1400 mg Q4W (corresponding to",
        "AUC_DON ~= 2271 mg*day/L).",
        sep = " "
      ),
      source_name = "AUC_mAb for donanemab (Poster Figure 1)"
    ),
    AUC_GAN = list(
      description = paste(
        "Gantenerumab serum steady-state 4-week AUC driving linear",
        "stimulation of plaque elimination Kout via",
        "Stim_gan = slope_gan * (AUC_GAN / MW_GAN) (Poster Figure 1).",
        "Set to 0 when gantenerumab is not administered.",
        sep = " "
      ),
      units = "mg*day/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying step-wise exposure input in mg*day/L; divided in",
        "model() by MW_GAN = 146300 g/mol. Poster Table 2 reports a",
        "5.3-fold increase in Kout at 1200 mg Q4W (corresponding to",
        "AUC_GAN ~= 1593 mg*day/L).",
        sep = " "
      ),
      source_name = "AUC_mAb for gantenerumab (Poster Figure 1)"
    ),
    AUC_LEC = list(
      description = paste(
        "Lecanemab serum steady-state 4-week AUC driving linear stimulation",
        "of plaque elimination Kout via Stim_lec = slope_lec * (AUC_LEC /",
        "MW_LEC) (Poster Figure 1). Set to 0 when lecanemab is not",
        "administered.",
        sep = " "
      ),
      units = "mg*day/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying step-wise exposure input in mg*day/L (4-week",
        "equivalent AUC for Q2W dosing); divided in model() by",
        "MW_LEC = 150000 g/mol. Poster Table 2 reports a 13.7-fold increase",
        "in Kout at 10 mg/kg Q2W (corresponding to AUC_LEC ~= 3164 mg*day/L).",
        sep = " "
      ),
      source_name = "AUC_mAb for lecanemab (Poster Figure 1)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 188L,
    disease_state = paste(
      "Alzheimer's disease (AD) patients (Phase 3 APECS individual data:",
      "n = 188, 65 placebo and 123 verubecestat, plus summary-level PET",
      "data from literature for four anti-amyloid mAbs); external validation",
      "in amyloid-positive individuals from ADNI (n = 521).",
      sep = " "
    ),
    dose_range = paste(
      "Model inputs are steady-state AUC covariates rather than doses;",
      "reference clinical regimens reported in the abstract and poster are",
      "verubecestat 40 mg QD (APECS), aducanumab 10 mg/kg Q4W (6-month",
      "titration), donanemab 1400 mg Q4W (3-month 10 mg/kg titration),",
      "gantenerumab 1200 mg Q4W (~15 mg/kg after 9-month titration), and",
      "lecanemab 10 mg/kg Q2W (20 mg/kg monthly).",
      sep = " "
    ),
    notes = paste(
      "Conference abstract and poster (PAGE 33, 2025, Abstr 11724). The",
      "n_subjects = 188 count reflects the individual-level APECS trial;",
      "the four anti-amyloid mAb trial programmes were included as",
      "summary-level amyloid PET and literature serum exposure data.",
      "Baseline age, body weight, sex, and race/ethnicity summaries are not",
      "tabulated in the abstract or poster. External validation evaluated",
      "6-year natural progression in n = 521 amyloid-positive ADNI subjects.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Structural amyloid plaque turnover parameters -- Poster Table 1.
    # Kin and Kout were estimated on the natural-log scale in NONMEM.
    # Back-transformed typical values: Kin = exp(-3.58) = 0.02788 CL/day;
    # Kout = exp(-8.13) = 0.0002946 1/day (half-life ln(2)/Kout = 6.45 y,
    # matching Poster Results '0.00029/day ... half-life of ~6.4 years').
    # Note: the PAGE web abstract text gives Kout = 0.00028/day (t1/2 ~6.8 y)
    # and AUC50 = 0.313 uM*h; Poster Table 1 values are used here (see
    # vignette Errata).
    # =====================================================================
    lkin  <- -3.58 ; label("Zero-order amyloid plaque formation rate Kin, Centiloid scale (1/day)")   # Poster Table 1 'Log(Kin)' = -3.58 CL/day (RSE 2.4%, bootstrap -3.56 [-3.73, -3.41])
    lkout <- -8.13 ; label("First-order amyloid plaque elimination rate Kout (1/day)") # Poster Table 1 'Log(Kout)' = -8.13 1/day (RSE 1.4%, bootstrap -8.11 [-8.31, -7.92])

    # =====================================================================
    # Verubecestat inhibitory Imax parameters on Kin -- Poster Table 1.
    # IMAX is fixed at 1 (Table 1 footnote '* fixed'). AUC50 was estimated
    # at 0.402 uM*h (RSE 59%, bootstrap 0.433 [0.0755, 0.897]); stored on
    # the log scale to enforce positivity and align with vanMaanen_2025_amyloid.
    # =====================================================================
    limax  <- fixed(log(1)) ; label("Maximum verubecestat inhibition of plaque formation Imax (unitless)")    # Poster Table 1 'IMAX' = 1* (* fixed)
    lauc50 <- log(0.402)    ; label("Verubecestat steady-state AUC for 50% inhibition of Kin (uM*h)")        # Poster Table 1 'AUC50 verubecestat' = 0.402 uM*h (RSE 59%, bootstrap 0.433 [0.0755, 0.897])

    # =====================================================================
    # Anti-amyloid mAb linear stimulation slopes on Kout -- Poster Table 1.
    # Estimated on linear scale in mM^-1 day^-1; log-transformed here to
    # enforce positivity and align parameter names with vanMaanen_2025_amyloid.
    # =====================================================================
    lslope_adu <- log(715) ; label("Linear stimulation slope on Kout for aducanumab (1/(mM*day))")    # Poster Table 1 'slope aducanumab' = 715 mM^-1 day^-1 (RSE 11.9%, bootstrap 705 [566, 900])
    lslope_don <- log(907) ; label("Linear stimulation slope on Kout for donanemab (1/(mM*day))")     # Poster Table 1 'slope donanemab' = 907 mM^-1 day^-1 (RSE 14.1%, bootstrap 914 [672, 1330])
    lslope_gan <- log(395) ; label("Linear stimulation slope on Kout for gantenerumab (1/(mM*day))")  # Poster Table 1 'slope gantenerumab' = 395 mM^-1 day^-1 (RSE 24.3%, bootstrap 395 [245, 759])
    lslope_lec <- log(602) ; label("Linear stimulation slope on Kout for lecanemab (1/(mM*day))")     # Poster Table 1 'slope lecanemab' = 602 mM^-1 day^-1 (RSE 12.9%, bootstrap 598 [477, 760])

    # =====================================================================
    # Inter-individual variability (IIV) and residual unexplained variability.
    # No IIV parameters are reported in the PAGE 2025 abstract or poster
    # (individual heterogeneity enters via observed baseline PET PLAQUE_BL;
    # the companion full publication vanMaanen_2025_amyloid confirms no
    # additional IIV was included in the fit). Additive residual error SD
    # on plaque (CL) is taken directly from Poster Table 1.
    # =====================================================================
    addSd <- 6.43 ; label("Additive residual error SD on amyloid plaque, Centiloid scale (unitless)")  # Poster Table 1 'Additive residual error (SD)' = 6.43 (RSE 11.2%, bootstrap 6.16 [4.88, 7.48])
  })

  model({
    # ---------------------------------------------------------------------
    # 1. Antibody molecular weights (g/mol). Poster Figure 1 writes
    #    Stim_mAb = slope * (AUC_mAb / MW_mAb) with slope in mM^-1 day^-1
    #    but does not print the four MW constants; values are taken from
    #    the authors' companion publication (vanMaanen_2025_amyloid) so
    #    that AUC_mAb (mg*day/L) / MW_mAb (g/mol) yields mmol*day/L
    #    (= mM*day) and matches the canonical covariate units.
    # ---------------------------------------------------------------------
    MW_ADU <- 145912
    MW_DON <- 145087
    MW_GAN <- 146300
    MW_LEC <- 150000

    # ---------------------------------------------------------------------
    # 2. Back-transformed structural parameters.
    # ---------------------------------------------------------------------
    kin       <- exp(lkin)
    kout      <- exp(lkout)
    imax      <- exp(limax)
    auc50     <- exp(lauc50)
    slope_adu <- exp(lslope_adu)
    slope_don <- exp(lslope_don)
    slope_gan <- exp(lslope_gan)
    slope_lec <- exp(lslope_lec)

    # ---------------------------------------------------------------------
    # 3. Drug-effect terms (Poster Figure 1):
    #    INH_verub = Imax * AUC_verub / (AUC_verub + AUC50)
    #    K_verub   = 1 - INH_verub
    #    Stim_mAb  = slope_mAb * (AUC_mAb / MW_mAb)
    #    K_mAb     = 1 + Stim_mAb
    # ---------------------------------------------------------------------
    Inh_verub <- imax * AUC_VERUB / (AUC_VERUB + auc50)
    K_verub   <- 1 - Inh_verub

    Stim_adu <- slope_adu * (AUC_ADU / MW_ADU)
    Stim_don <- slope_don * (AUC_DON / MW_DON)
    Stim_gan <- slope_gan * (AUC_GAN / MW_GAN)
    Stim_lec <- slope_lec * (AUC_LEC / MW_LEC)
    Stim_mAb <- Stim_adu + Stim_don + Stim_gan + Stim_lec
    K_mAb    <- 1 + Stim_mAb

    # ---------------------------------------------------------------------
    # 4. Amyloid plaque turnover ODE (Poster Figure 1):
    #    dP/dt = Kin * K_verub - P * Kout * K_mAb
    #    Initial condition: observed individual baseline PET (Poster Methods).
    # ---------------------------------------------------------------------
    d/dt(plaque) <- kin * K_verub - plaque * kout * K_mAb
    plaque(0)    <- PLAQUE_BL

    # ---------------------------------------------------------------------
    # 5. Observation and additive residual error (Poster Table 1).
    # ---------------------------------------------------------------------
    plaque ~ add(addSd)
  })
}
