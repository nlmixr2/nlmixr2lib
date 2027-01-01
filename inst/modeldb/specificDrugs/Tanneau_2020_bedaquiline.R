Tanneau_2020_bedaquiline <- function() {
  description <- "Bedaquiline exposure-response model for the mycobacterial load in adults with drug-resistant pulmonary tuberculosis (Tanneau 2020), an update of the Svensson 2017 model re-estimated with C209 phase IIb data using C208 priors. Three linked components: (i) the bacterial load in the patient (mbl, bacteria per sputum inoculum) declines mono-exponentially from a baseline set by the pre-treatment MGIT time-to-positivity (power exponent -3.65), with a half-life of 0.90 weeks that bedaquiline weekly-average concentration shortens through an Emax function (maximum fixed at 100% inhibition, EC50 1.57 mg/L) and that is 21.6% longer in pre-XDR, 85.6% longer in XDR and 27.6% longer in TB-pretreated patients; Box-Cox-transformed IIV on the half-life and inter-occasion variability per sputum-sampling visit on the load; (ii) the probability that a sputum sample yields a positive culture is an Emax function of the inoculated load (Pmax 0.969 and Bpatient50 0.5 bacteria fixed); (iii) bacterial growth in the MGIT tube is logistic (growth rate 3.37e-6 1/(day*bacteria), carrying capacity 1.68e5 bacteria) and the hazard of a positive signal is proportional to the bacteria in the tube (scaling 2.63e-6), which gives the time-to-positivity distribution in closed form. Bedaquiline exposure enters as the time-varying weekly-average concentration covariate CAV; the upstream PK model is modellib('Svensson_2016_bedaquiline')."
  reference <- paste(
    "Tanneau L, Karlsson MO, Svensson EM. (2020).",
    "Understanding the drug exposure-response relationship of bedaquiline to",
    "predict efficacy for novel dosing regimens in the treatment of",
    "multidrug-resistant tuberculosis.",
    "Br J Clin Pharmacol 86(5):913. doi:10.1111/bcp.14199.",
    "Reference model: Svensson EM, Karlsson MO. (2017). Modelling of",
    "mycobacterial load reveals bedaquiline's exposure-response relationship",
    "in patients with drug-resistant TB. J Antimicrob Chemother",
    "72(12):3398-3405. doi:10.1093/jac/dkx317;",
    "see modellib('Svensson_2017_bedaquiline').",
    "Weekly-average bedaquiline concentrations come from the population PK",
    "model of Svensson EM, Dosne AG, Karlsson MO. (2016). CPT Pharmacometrics",
    "Syst Pharmacol 5(12):682-691. doi:10.1002/psp4.12147;",
    "see modellib('Svensson_2016_bedaquiline').",
    sep = " "
  )
  vignette <- "Tanneau_2020_bedaquiline"
  units <- list(
    time = "week",
    dosing = "mg (no dosing compartment; bedaquiline enters through the CAV covariate)",
    concentration = "mg/L (CAV covariate)"
  )

  # The bacterial load mbl = mbl0 * exp(-cum_kel) is computed from the
  # integrated decline rate, which keeps it positive at the very small loads
  # reached after a few months of treatment (an ODE on mbl itself drifts
  # below zero there).
  paper_specific_compartments <- c("cum_kel")
  paper_specific_parameters <- c(
    "b50_pos",
    "lscale_haz"
  )

  compartmentData <- list(
    cum_kel = list(
      analyte = "Integrated first-order decline rate of the Mycobacterium tuberculosis load in the patient",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CAV = list(
      description = "Bedaquiline weekly-average plasma concentration (wCav in the source). Time-varying.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Emax effect on the half-life of the bacterial load, `hl * (1 - emax_bdq * CAV / (ec50_bdq + CAV))` with the maximum fixed at 1 (100% inhibition) and EC50 1.57 mg/L (Tanneau 2020 Equation 2, Table 2). The authors' NONMEM code works with the weekly AUC (`AUCW`, mg*h/L per 168 h) and an EC50 of THETA(6)*100 = 264 mg*h/L, which is 264/168 = 1.571 mg/L as a weekly-average concentration. The source derived individual values from the Svensson 2016 popPK model (modellib('Svensson_2016_bedaquiline')); in the estimation data, visits without an individual value took the cohort median for that visit and pre-treatment records took 0. Set to 0 when no bedaquiline is given.",
      source_name = "wCav (AUCW / 168 in the NONMEM code)"
    ),
    TTP_MGIT_BASE = list(
      description = "Baseline (pre-treatment) mean time-to-positivity of the triplicate sputum samples in MGIT liquid culture, in days. Time-fixed.",
      units = "days",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on the baseline bacterial load: `mbl0 = exp(lmbl0) * (TTP_MGIT_BASE / (163.7/24))^cov_ttp_mbl0` with exponent -3.65 (Table 2 'Baseline TTP effect on N0 Bpatient'). The reference 163.7 h = 6.82 days is the C208 cohort median baseline TTP carried over from the Svensson 2017 reference model (NONMEM code `(MTTP2/163.7)**MTTPEFF`; Table 1 C208 median 6.8 days). The source dataset column MTTP is in hours; missing values were imputed to the 163.7 h reference.",
      source_name = "MTTP"
    ),
    DIS_TB_XDR = list(
      description = "Pre-XDR or XDR tuberculosis indicator (1 = pre-XDR or XDR; 0 = MDR, drug-sensitive or missing). Time-fixed.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (MDR; drug-sensitive and missing resistance type were assigned to the MDR group, Tanneau 2020 Results 'Covariate analysis').",
      notes = "Used together with DIS_TB_XDR_STRICT to separate the two strata: the pre-XDR indicator is `DIS_TB_XDR - DIS_TB_XDR_STRICT` (NONMEM `PXDR = 1` when `TBTYPE == 3`). Pre-XDR patients have a 21.6% longer half-life of the bacterial load than MDR patients (Table 2).",
      source_name = "TBTYPE (3 = pre-XDR, 4 = XDR)"
    ),
    DIS_TB_XDR_STRICT = list(
      description = "XDR tuberculosis indicator (1 = XDR; 0 = pre-XDR, MDR, drug-sensitive or missing). Time-fixed.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-XDR).",
      notes = "XDR patients have an 85.6% longer half-life of the bacterial load than MDR patients (Table 2; NONMEM `XDR = 1` when `TBTYPE == 4`). An XDR patient carries DIS_TB_XDR = 1 and DIS_TB_XDR_STRICT = 1, which makes the derived pre-XDR indicator 0, so the XDR effect replaces rather than adds to the pre-XDR effect.",
      source_name = "TBTYPE (4 = XDR)"
    ),
    PRIOR_ANTITUBERCULOSIS = list(
      description = "Tuberculosis treatment received within 1 month before the start of bedaquiline (1 = pretreated, 0 = treatment-naive). Time-fixed.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (treatment-naive).",
      notes = "Pretreated patients have a 27.6% longer half-life of the bacterial load than treatment-naive patients (Tanneau 2020 Results 'Covariate analysis', Table 2 'p_preT effect on HL Bpatient'). 91% of the C209 patients were pretreated (Table 1); all C208 patients were treatment-naive.",
      source_name = "p_preT (BG in the NONMEM code)"
    ),
    OCC = list(
      description = "Sputum-sampling visit occasion for the inter-occasion variability on the bacterial load: 1..7 = the week 2, 4, 8, 12, 16, 20 and 24 visits; 0 = no IOV (start of treatment).",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "The three replicate sputum samples of one visit share the occasion's random effect (NONMEM `IF(WEEKP.EQ.2) IOV = ETA(2)` ... `IF(WEEKP.EQ.24) IOV = ETA(8)`, otherwise 0). Visits are the nominal protocol weeks to which each sample was rounded (NONMEM column WEEKP).",
      source_name = "WEEKP"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 206L,
    n_studies = 1L,
    age_range = "18-68 years (Appendix A.5; medians 30, 34.5 and 35.5 years in the MDR, pre-XDR and XDR groups)",
    weight_range = "30-113 kg (Appendix A.5; medians 56-59 kg)",
    sex_female_pct = 35,
    race_ethnicity = "Caucasian/White 26%, Black 32%, Asian 38%, Other 4% of the 233 enrolled (Appendix A.5)",
    disease_state = "Newly diagnosed or treatment-experienced adults with drug-resistant pulmonary tuberculosis: MDR 40%, pre-XDR 19%, XDR 16%, drug-sensitive 1%, resistance type missing 24% (Table 1); 91% had received TB treatment within 1 month before bedaquiline.",
    dose_range = "Bedaquiline 400 mg once daily for 2 weeks, then 200 mg three times weekly for 22 weeks, on top of an individualised background regimen.",
    regions = "Multinational (TMC207-C209, NCT00910871).",
    notes = "Single-arm open-label phase IIb study C209; 206 of 233 patients analysed with 3628 MGIT time-to-positivity observations (1077 positive). Triplicate spot sputum samples on the day before treatment, at week 2 and every fourth week from week 4 to week 24. Parameters estimated with the NONMEM NWPRI prior from the C208 reference model (Svensson 2017)."
  )

  ini({
    # --- (i) Bacterial load in the patient (Table 2) ---
    lrbase_mbl <- log(522); label("Baseline bacterial load N0 at the reference baseline TTP; bacteria per inoculum (organisms)") # Table 2 'N0 Bpatient' 522 [391; 684]; NONMEM THETA(3)*10000 = 0.0522*10000
    cov_ttp_rbase_mbl <- -3.65; label("Power exponent of baseline TTP on N0 (unitless)") # Table 2 'Baseline TTP effect on N0 Bpatient' -3.65 [-3.95; -3.37]
    lthalf_mbl <- log(0.90); label("Half-life of the bacterial load decline without bedaquiline (week)") # Table 2 'HL Bpatient [weeks]' 0.90 [0.81; 0.97]
    boxcox_lhl <- 0.57; label("Box-Cox shape parameter of the IIV on the half-life (unitless)") # Table 2 'BoxCox transformation IIV HL Bpatient' 0.57 [0.38; 0.83]
    lec50_bdq <- log(1.57); label("Bedaquiline weekly-average concentration giving half of the maximal effect on the half-life (mg/L)") # Table 2 'EC50 BDQ effect on HL Bpatient [mg/L]' 1.57 [1.26; 1.98]
    emax_bdq <- fixed(1); label("Maximal fractional bedaquiline effect on the half-life (unitless)") # Methods 'Exposure-response relationship evaluation': maximum effect fixed to 100% inhibition
    cov_prexdr_thalf_mbl <- 0.216; label("Fractional increase in half-life for pre-XDR TB (unitless)") # Table 2 'pre-XDR effect on HL Bpatient' 21.6 [5.7; 39.9] percent
    cov_xdr_thalf_mbl <- 0.856; label("Fractional increase in half-life for XDR TB (unitless)") # Table 2 'XDR effect on HL Bpatient' 85.6 [38.3; 156.5] percent
    cov_prior_antituberculosis_thalf_mbl <- 0.276; label("Fractional increase in half-life for TB pretreatment (unitless)") # Table 2 'p_preT effect on HL Bpatient' 27.6 [10.7; 51.0] percent

    # --- (ii) Probability of bacterial presence (Table 2, fixed to C208 values) ---
    pmax_pos <- fixed(0.969); label("Maximal probability of a positive sample (unitless)") # Table 2 'Pmax bacterial presence' 0.969 FIX
    b50_pos <- fixed(0.5); label("Inoculated load giving half of Pmax; bacteria per inoculum (organisms)") # Table 2 'Bpatient50' 0.5 FIX

    # --- (iii) Growth in the MGIT tube (Table 2) ---
    lkgrow_mgit <- log(3.37e-6); label("Logistic growth rate constant in the MGIT tube (1/(day*organisms))") # Table 2 'Kgrowth' 3.37e-6 [3.06e-6; 3.73e-6]
    lbmax_mgit <- log(1.68e5); label("Maximum bacterial carrying capacity in the MGIT tube (organisms)") # Table 2 'Bsputummax' 1.68e5 [1.47e5; 1.89e5]
    lscale_haz <- log(2.63e-6); label("Hazard of a positive signal per bacterium in the tube (1/(day*organisms))") # Table 2 'Scaling of hazard' 2.63e-6 [2.24e-6; 3.15e-6]

    # --- Random effects ---
    etalthalf_mbl ~ 0.57 # Table 2 'IIV HL Bpatient (variance)' 0.57 [0.46; 0.73]; Box-Cox transformed in model()
    etaiov_mbl_1 ~ fixed(3.71) # Table 2 'IOV sputum sampling Bpatient (variance)' 3.71, held at the C208 value; week 2 visit
    etaiov_mbl_2 ~ fixed(3.71) # same variance (NONMEM BLOCK(1) SAME); week 4 visit
    etaiov_mbl_3 ~ fixed(3.71) # same variance; week 8 visit
    etaiov_mbl_4 ~ fixed(3.71) # same variance; week 12 visit
    etaiov_mbl_5 ~ fixed(3.71) # same variance; week 16 visit
    etaiov_mbl_6 ~ fixed(3.71) # same variance; week 20 visit
    etaiov_mbl_7 ~ fixed(3.71) # same variance; week 24 visit

    # Placeholder so the probability output can be declared as an endpoint;
    # the source likelihood is Bernoulli and has no residual error.
    addSd_prob_culture_pos <- fixed(0.001); label("Placeholder additive residual on the positive-culture probability; not from the source (fraction)")
  })

  model({
    # (i) Bacterial load in the patient. Supplement A.2 NONMEM code:
    # HL = THETA(4)*(1+BDQEFF)*(1+XDREFF*XDR+PXDREFF*PXDR)*(1+BGEFF*BG2)*EXP(ETATR)
    # with the Box-Cox eta ETATR = (EXP(ETA(1))**BXPAR - 1)/BXPAR.
    phi_lhl <- (exp(etalthalf_mbl)^boxcox_lhl - 1) / boxcox_lhl
    ec50_bdq <- exp(lec50_bdq)
    bdq_factor <- 1 - emax_bdq * CAV / (ec50_bdq + CAV)
    prexdr <- DIS_TB_XDR - DIS_TB_XDR_STRICT
    tbtype_factor <- 1 + cov_prexdr_thalf_mbl * prexdr + cov_xdr_thalf_mbl * DIS_TB_XDR_STRICT
    pretx_factor <- 1 + cov_prior_antituberculosis_thalf_mbl * PRIOR_ANTITUBERCULOSIS
    thalf_mbl <- exp(lthalf_mbl) * bdq_factor * tbtype_factor * pretx_factor * exp(phi_lhl)
    kel_mbl <- log(2) / thalf_mbl

    # Baseline load; 163.7 h = 6.82 days is the reference baseline TTP.
    rbase_mbl <- exp(lrbase_mbl) * (TTP_MGIT_BASE / (163.7 / 24))^cov_ttp_rbase_mbl

    # Supplement Eq. A.1 (mono-exponential decline); the NONMEM code steps
    # MBL = OMBL*EXP(-KD*DTAST) record to record, i.e. KD piecewise constant
    # between records. mbl is bacteria per inoculum.
    d/dt(cum_kel) <- kel_mbl
    cum_kel(0) <- 0
    mbl <- rbase_mbl * exp(-cum_kel)

    # Inter-occasion variability per sputum-sampling visit (NONMEM ETA(2..8)
    # by WEEKP 2..24); 0 at OCC = 0.
    iov_mbl <- (OCC == 1) * etaiov_mbl_1 + (OCC == 2) * etaiov_mbl_2 +
      (OCC == 3) * etaiov_mbl_3 + (OCC == 4) * etaiov_mbl_4 +
      (OCC == 5) * etaiov_mbl_5 + (OCC == 6) * etaiov_mbl_6 +
      (OCC == 7) * etaiov_mbl_7

    # Bacteria inoculated into the MGIT tube, capped at the tube carrying
    # capacity (NONMEM `IF(N0.GT.NMAX) N0 = NMAX`).
    kgrow_mgit <- exp(lkgrow_mgit)
    bmax_mgit <- exp(lbmax_mgit)
    scale_haz <- exp(lscale_haz)
    b_inoc <- min(mbl * exp(iov_mbl), bmax_mgit)

    # (ii) Probability that the sample is positive (Eq. A.4).
    prob_culture_pos <- pmax_pos * b_inoc / (b50_pos + b_inoc)

    # (iii) MGIT tube, on its own time scale tau (days since inoculation).
    # Logistic growth dB/dtau = kg*B*(bmax - B), B(0) = b_inoc (Eq. A.5-A.6)
    # and hazard h = scale_haz*B (Eq. A.7) integrate in closed form to the
    # cumulative hazard
    #   H(tau) = (scale_haz/kg) * log(1 + b_inoc*(exp(kg*bmax*tau) - 1)/bmax),
    # so a positive sample's time-to-positivity has survival exp(-H(tau)).
    # ttp_med_mgit is its median, tau at H = log(2).
    ttp_med_mgit <- log(1 + bmax_mgit * (exp(log(2) * kgrow_mgit / scale_haz) - 1) / b_inoc) /
      (kgrow_mgit * bmax_mgit)

    prob_culture_pos ~ add(addSd_prob_culture_pos)
  })
}
