Abdelwahab_2020_clofazimine <- function() {
  description <- paste(
    "Three-compartment population PK model for oral clofazimine in South",
    "African adults with pulmonary tuberculosis (Abdelwahab 2020). Savic",
    "transit absorption (mean transit time 1.41 h, 4.75 transit",
    "compartments) into a depot with first-order absorption (ka 0.209 1/h);",
    "clearance 11.5 L/h and intercompartmental clearances 56.3 and 86 L/h",
    "scaled on total body weight (exponent 0.75), central volume 262 L",
    "scaled on fat-free mass, deep peripheral volume 10500 L scaled on fat",
    "mass and shallow peripheral volume 889 L scaled on total body weight",
    "(exponent 1), at 55 kg, 42 kg fat-free mass and 13 kg fat mass.",
    "Bioavailability rises from 68.5% of its steady-state value at the",
    "start of treatment with a half-life of 1.44 days (putative",
    "P-glycoprotein autoinhibition). Between-subject variability on CL, Vc,",
    "both peripheral volumes and F; between-occasion variability on F, ka",
    "and mean transit time; combined residual error with a separate",
    "additive SD for sparse, self-reported-dose samples."
  )
  reference <- paste(
    "Abdelwahab MT, Wasserman S, Brust JCM, Gandhi NR, Meintjes G,",
    "Everitt D, Diacon A, Dawson R, Wiesner L, Svensson EM, Maartens G,",
    "Denti P (2020). Clofazimine pharmacokinetics in patients with TB:",
    "dosing implications. J Antimicrob Chemother 75(11):3269-3277.",
    "doi:10.1093/jac/dkaa310"
  )
  vignette <- "Abdelwahab_2020_clofazimine"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "clofazimine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "clofazimine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "clofazimine",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "clofazimine",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric descriptor for clearance and both intercompartmental",
        "clearances (fixed exponent 0.75) and the shallow peripheral volume",
        "Vp2 (fixed exponent 1); control stream TVCL, TVQ, TVQ2 x ALLMCL_WT",
        "and TVV4 x ALLMV_WT. Reference 55 kg, the cohort median (Table 2",
        "footnote b). Also enters the fat mass FM = WT - FFM."
      ),
      source_name = "WT"
    ),
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric descriptor for the central volume (fixed exponent 1;",
        "control stream TVV = THETA(9) x ALLMV_FFM). Reference 42 kg, the",
        "cohort median (Table 2 footnote b). Derived by the Janmahasatian",
        "formula FFM = WHSMAX * HT^2 * WT / (WHS50 * HT^2 + WT), HT in",
        "metres, WHSMAX / WHS50 = 42.92 / 30.93 for men and 37.99 / 35.98",
        "for women (Supplementary data). The fat mass that scales the deep",
        "peripheral volume is computed inside the model as WT - FFM",
        "(control stream FAT = WT - FFM), so FFM must be below WT."
      ),
      source_name = "FFM"
    ),
    T_FIRSTDOSE = list(
      description = "Time since the first clofazimine dose of the treatment course",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the rise in bioavailability over the first days of",
        "treatment. The control stream uses DELTA_DUR = DUR_CFZ - B_DUR,",
        "the days on clofazimine since the subject's first record, so",
        "T_FIRSTDOSE = 24 * DELTA_DUR. The source data carry a day count,",
        "so every record of a dosing day holds the time of that day's dose;",
        "set T_FIRSTDOSE to the time of the dose that opened the interval",
        "to reproduce that. In the source the time course was applied only",
        "to the Phase 2A trial, whose participants started clofazimine at",
        "study entry; the PROBeX participants, on clofazimine for a median",
        "of 100 days, were given the steady-state value. A large",
        "T_FIRSTDOSE (any value above about 15 days) gives the same."
      ),
      source_name = "DUR_CFZ"
    ),
    OCC = list(
      description = "Dosing occasion for between-occasion variability",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Between-occasion variability on bioavailability, ka and mean",
        "transit time. The source uses study-specific occasion codes (nine",
        "codes across the two studies, one per sampling visit); five",
        "occasion slots, OCC = 1 to 5, are encoded here. Any other OCC value",
        "(for example 0) switches the between-occasion variability off."
      ),
      source_name = "OCC"
    ),
    SAMPLE_INTENSIVE = list(
      description = "Per-observation indicator of samples outside the PROBeX sparse dataset",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Selects the additive residual SD: 1 = intensive PROBeX profiles",
        "and every Phase 2A trial sample (additive SD 0.00156 mg/L, fixed);",
        "0 = sparse PROBeX samples after a self-reported dose (additive SD",
        "0.0905 mg/L, reflecting uncertain dosing times and adherence). The",
        "control stream switches on its DAT_TYPE data item. Set 1 for",
        "simulation of observed-dose profiles."
      ),
      source_name = "DAT_TYPE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 139L,
    n_studies = 2L,
    age_range = "Median 31.0 years (IQR 24.0-39.5); adults",
    weight_range = "Median 55.3 kg (IQR 48.1-61.5); men 56.0, women 53.9",
    sex_female_pct = 49,
    race_ethnicity = "Black 60%, mixed race 39%, white 1%",
    disease_state = paste(
      "Pulmonary tuberculosis: 79 participants with pre-XDR or XDR TB",
      "(PROBeX observational cohort) and 60 with drug-susceptible TB",
      "(Phase 2A early bactericidal activity trial). 39% HIV positive; 11",
      "participants on lopinavir/ritonavir."
    ),
    dose_range = paste(
      "PROBeX: clofazimine 100 mg once daily (local standard of care),",
      "sampled at about 1, 2 and 6 months. Phase 2A: 300 mg once daily on",
      "Days 1-3 then 100 mg once daily on Days 4-14, alone or combined with",
      "bedaquiline, pretomanid and pyrazinamide."
    ),
    regions = "South Africa",
    body_composition = paste(
      "Fat-free mass median 42.0 kg (men 48.0, women 35.4); fat mass median",
      "11.2 kg (men 7.74, women 18.5); body fat 14.0% in men and 33.8% in",
      "women (Table 1)."
    ),
    notes = paste(
      "1570 plasma concentrations: 367 from PROBeX (22 participants with an",
      "intensive Month-2 profile, the rest sparse pre-dose samples after a",
      "self-reported dose) and 1203 from the 14-day Phase 2A trial. LLOQ",
      "0.00781 mg/L (PROBeX) and 0.004 mg/L (Phase 2A); 6 BLQ samples and",
      "25 samples from participants with poor adherence or missing dosing",
      "history were excluded. NONMEM 7.4.3; 95% CI by sampling importance",
      "resampling. Baseline demographics are Table 1."
    )
  )

  paper_specific_parameters <- c("t_half_fdepot")

  ini({
    # --- Structural parameters, Table 2 typical values at the median
    # weight 55 kg, FFM 42 kg and fat mass 13 kg (Table 2 footnote b).
    lcl <- log(11.5)
    label("Apparent clearance CL/F at WT = 55 kg (L/h)") # Table 2 Clearance 11.5 (10.5-12.5)
    lvc <- log(262)
    label("Apparent central volume Vc/F at FFM = 42 kg (L)") # Table 2 Vc 262 (178-375)
    lq <- log(56.3)
    label("Intercompartmental clearance Q1 to the deep peripheral compartment at WT = 55 kg (L/h)") # Table 2 Q1 56.3 (49.6-62.6)
    lvp <- log(10500)
    label("Deep peripheral volume Vp1 at fat mass = 13 kg (L)") # Table 2 Vp1 10 500 (9320-11 600)
    lq2 <- log(86)
    label("Intercompartmental clearance Q2 to the shallow peripheral compartment at WT = 55 kg (L/h)") # Table 2 Q2 86 (74.6-99.5)
    lvp2 <- log(889)
    label("Shallow peripheral volume Vp2 at WT = 55 kg (L)") # Table 2 Vp2 889 (696-1070)
    lka <- log(0.209)
    label("First-order absorption rate constant from depot to central (1/h)") # Table 2 Ka 0.209 (0.175-0.261)
    lmtt <- log(1.41)
    label("Mean absorption transit time (h)") # Table 2 MTT 1.41 (1.10-1.67)
    lntr <- log(4.75)
    label("Number of absorption transit compartments (unitless)") # Table 2 NN 4.75 (3.01-7.65)

    # --- Bioavailability. Control stream TVBIO = BIOBS + (BIOSS - BIOBS) *
    # (1 - EXP(-LOG(2) * DELTA_DUR / IND50)), DELTA_DUR in days.
    lfdepot <- fixed(log(1))
    label("Steady-state relative bioavailability (fraction)") # Table 2 'Bioavailability, F 1 [FIXED]'; control stream BIOSS = THETA(16)
    fdepot_bl <- 0.685
    label("Relative bioavailability at the start of treatment (fraction)") # Table 2 'Relative bioavailability baseline' 0.685 (0.615-0.771); control stream BIOBS = THETA(4)
    t_half_fdepot <- 1.44
    label("Half-life of the rise in bioavailability (day)") # Table 2 'P-glycoprotein inhibition half-life (days)' 1.44 (0.683-2.85); control stream IND50 = THETA(17)

    # --- Allometric exponents (Supplementary data: 'theta was fixed to
    # 0.75 for clearance parameters (CL, Q1, Q2) and to 1 for volume
    # parameters (Vc, Vp1, Vp2)').
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of total body weight on clearance (unitless)") # Supplementary data; ALLMCL_WT = (WT/TVWT)**0.75
    cov_wt_q <- fixed(0.75)
    label("Allometric exponent of total body weight on Q1 (unitless)") # Supplementary data; TVQ = THETA(2)*ALLMCL_WT
    cov_wt_q2 <- fixed(0.75)
    label("Allometric exponent of total body weight on Q2 (unitless)") # Supplementary data; TVQ2 = THETA(14)*ALLMCL_WT
    cov_wt_vp2 <- fixed(1)
    label("Allometric exponent of total body weight on the shallow peripheral volume (unitless)") # Supplementary data; TVV4 = THETA(15)*ALLMV_WT
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on central volume (unitless)") # Supplementary data; TVV = THETA(9)*ALLMV_FFM
    cov_fm_vp <- fixed(1)
    label("Allometric exponent of fat mass on the deep peripheral volume (unitless)") # Supplementary data; TVV3 = THETA(1)*ALLMV_FAT

    # --- Between-subject variability. Table 2 footnote e: 'reported as
    # approximate %CV', the square root of the log-scale variance, so each
    # variance is (percentage / 100)^2.
    etalcl ~ 0.065536 # Table 2 BSV clearance 25.6% (17-33.5); 0.256^2
    etalvc ~ 0.055225 # Table 2 BSV central volume 23.5% (8.39-35.1); 0.235^2
    etalvp ~ 0.087616 # Table 2 BSV peripheral volume 1 29.6% (20.4-38.1); 0.296^2
    etalvp2 ~ 0.298116 # Table 2 BSV peripheral volume 2 54.6% (42.3-73.9); 0.546^2
    etalfdepot ~ 0.090601 # Table 2 BSV bioavailability 30.1% (25.2-35.5); 0.301^2

    # --- Between-occasion variability, one eta per occasion slot with a
    # common variance (Table 2 footnote e, as above).
    etaiov_fdepot_1 ~ 0.125316 # Table 2 BOV bioavailability 35.4% (31.8-39.6); 0.354^2
    etaiov_fdepot_2 ~ 0.125316 # same variance on every occasion
    etaiov_fdepot_3 ~ 0.125316 # same variance on every occasion
    etaiov_fdepot_4 ~ 0.125316 # same variance on every occasion
    etaiov_fdepot_5 ~ 0.125316 # same variance on every occasion
    etaiov_ka_1 ~ 0.106276 # Table 2 BOV absorption rate constant 32.6% (27.1-38); 0.326^2
    etaiov_ka_2 ~ 0.106276 # same variance on every occasion
    etaiov_ka_3 ~ 0.106276 # same variance on every occasion
    etaiov_ka_4 ~ 0.106276 # same variance on every occasion
    etaiov_ka_5 ~ 0.106276 # same variance on every occasion
    etaiov_mtt_1 ~ 0.217156 # Table 2 BOV absorption mean transit time 46.6% (38.1-56.9); 0.466^2
    etaiov_mtt_2 ~ 0.217156 # same variance on every occasion
    etaiov_mtt_3 ~ 0.217156 # same variance on every occasion
    etaiov_mtt_4 ~ 0.217156 # same variance on every occasion
    etaiov_mtt_5 ~ 0.217156 # same variance on every occasion

    # --- Residual error, W = SQRT(ADD**2 + PROP**2) with PROP = IPRED *
    # THETA(5) and $SIGMA 1 FIX (control stream $ERROR).
    propSd <- 0.114
    label("Proportional residual error (fraction)") # Table 2 Proportional error 11.4% (10.8-12.1)
    addSd <- fixed(0.00156)
    label("Additive residual error, intensive PROBeX and Phase 2A samples (mg/L)") # Table 2 Additive error 0.00156 [FIXED], footnote c
    addSd_sparse <- 0.0905
    label("Additive residual error, sparse PROBeX samples (mg/L)") # Table 2 'Additive error (PROBeX sparse data)' 0.0905 (0.077-0.107)
  })

  model({
    # 1. Occasion indicators for the between-occasion variability.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 + oc3 * etaiov_fdepot_3 +
      oc4 * etaiov_fdepot_4 + oc5 * etaiov_fdepot_5
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 + oc3 * etaiov_ka_3 +
      oc4 * etaiov_ka_4 + oc5 * etaiov_ka_5
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2 + oc3 * etaiov_mtt_3 +
      oc4 * etaiov_mtt_4 + oc5 * etaiov_mtt_5

    # 2. Body composition (control stream FAT = WT - FFM).
    fm <- WT - FFM

    # 3. Individual parameters (control stream $PK).
    cl <- exp(lcl + etalcl) * (WT / 55)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (FFM / 42)^cov_ffm_vc
    q <- exp(lq) * (WT / 55)^cov_wt_q
    vp <- exp(lvp + etalvp) * (fm / 13)^cov_fm_vp
    q2 <- exp(lq2) * (WT / 55)^cov_wt_q2
    vp2 <- exp(lvp2 + etalvp2) * (WT / 55)^cov_wt_vp2
    ka <- exp(lka + iov_ka)
    mtt <- exp(lmtt + iov_mtt)
    ntr <- exp(lntr)

    # Bioavailability rises from fdepot_bl toward exp(lfdepot) with a
    # half-life in days; T_FIRSTDOSE is carried in hours.
    fdepot_ss <- exp(lfdepot)
    fdepot_typ <- fdepot_bl + (fdepot_ss - fdepot_bl) *
      (1 - exp(-log(2) * (T_FIRSTDOSE / 24) / t_half_fdepot))
    fdepot <- fdepot_typ * exp(etalfdepot + iov_fdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 4. ODE system. Savic transit input into the depot; the dose itself is
    # not added to the depot (control stream F1 = 0).
    d/dt(depot) <- transit(ntr, mtt, fdepot) - ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    f(depot) <- 0

    # 5. Observation. Additive SD switched per record by SAMPLE_INTENSIVE.
    Cc <- central / vc
    addSd_obs <- addSd * SAMPLE_INTENSIVE + addSd_sparse * (1 - SAMPLE_INTENSIVE)
    Cc ~ add(addSd_obs) + prop(propSd) + combined2()
  })
}
