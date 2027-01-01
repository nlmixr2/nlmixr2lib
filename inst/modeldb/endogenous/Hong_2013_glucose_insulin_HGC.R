Hong_2013_glucose_insulin_HGC <- function() {
  description <- paste(
    "Integrated glucose-insulin population pharmacodynamic model for the",
    "hyperglycemic glucose clamp (HGC) test in adults with type 2 diabetes",
    "mellitus (Hong 2013). Built on the Silber 2007 glucose-insulin framework",
    "with two modifications: (1) endogenous glucose production GP is constant",
    "and derived at steady state from baseline glucose (GCss) and insulin",
    "(ICss) so that feedback control of GP is suppressed in DIS_DIAB (Silber's",
    "GP-feedback estimate was close to zero in DIS_DIAB); (2) the first-phase",
    "insulin response is captured by an empirical Gaussian secretion pulse",
    "(amplitude Amplitude, peak time Tsec fixed at 3.54 min, width Tdur fixed",
    "at 1.76 min) rather than a NONMEM bolus. The second-phase insulin",
    "response rises linearly with time through a constant gamma multiplied by",
    "the elevation of glucose above its steady state (rectified at zero).",
    "Glucose is eliminated via insulin-independent clearance (CLG) and",
    "insulin-dependent clearance (CLGI_HGC) gated by an effect-compartment",
    "insulin concentration ICE (rate constant kIE). Insulin follows",
    "first-order elimination (CLI / VI). Palosuran 125 mg b.i.d. was the",
    "investigational drug; the paper concludes it has no clinically",
    "meaningful effect on insulin secretion or sensitivity, so the published",
    "final estimates set the palosuran treatment effect to zero -- the",
    "structural model below is the drug-free glucose-insulin homeostasis",
    "model in DIS_DIAB. VI is fixed at 6.09 L (Silber 2007 DIS_DIAB literature",
    "value) because the within-study estimate (0.52 L) was not",
    "physiologically meaningful and biased CLI."
  )
  reference <- paste(
    "Hong Y, Dingemanse J, Sidharta P, Mager DE. Population pharmacodynamic",
    "modeling of hyperglycemic clamp and meal tolerance tests in patients with",
    "type 2 diabetes mellitus. AAPS J. 2013;15(4):1051-1063.",
    "doi:10.1208/s12248-013-9512-4. PMID 23904152; PMCID PMC3787242.",
    sep = " "
  )
  vignette <- "Hong_2013_glucose_insulin"

  units <- list(
    time = "min",
    dosing = "mg of glucose (intravenous loading dose plus Biostator-controlled GIR into the glucose compartment)",
    concentration = "mg/L for glucose (G / VG) and mU/L for insulin (I / VI); convert to mg/dL via /10 and to mmol/L via /18.02 for glucose"
  )
  dosing <- "glucose"

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  paper_specific_parameters <- c("lamplitude", "ltpeak_insulin_phase1", "lsd_time_insulin_phase1")

  compartmentData <- list(
    glucose = list(analyte = "Glucose", units = NA_character_, specimen = "blood cell", verified = FALSE),
    insulin = list(analyte = "Insulin", units = NA_character_, specimen = "blood cell", verified = FALSE),
    effect = list(analyte = "Effect", units = NA_character_, specimen = "not applicable", verified = FALSE)
  )

  covariateData <- list(
    FPG = list(
      description = "Baseline fasting plasma glucose concentration (GCss in the paper notation). Used to derive the constant endogenous glucose production rate GP at steady state via GP = GCss * (CLG + CLGI_HGC * ICss). Time-fixed per subject.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Default reference value 1300 mg/L (= 130 mg/dL, mid-range for the Hong 2013 cohort of DIS_DIAB patients with fasting plasma glucose 110-180 mg/dL). Supply per-subject baseline glucose via this column to anchor each subject's drug-free steady state. Units: paper reports baseline glucose in mg/dL with range 110-180 mg/dL across the DIS_DIAB cohort; multiply by 10 to convert to the mg/L scale used internally by the ODEs.",
      source_name = "GCss"
    ),
    INS_BL = list(
      description = "Baseline fasting plasma insulin concentration (ICss in the paper notation). Used to derive the constant endogenous glucose production rate GP and the baseline insulin secretion ICss*CLI at steady state. Time-fixed per subject.",
      units = "mU/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Default reference value 13 mU/L (representative DIS_DIAB fasting insulin; paper does not report a single typical value because subject-level baseline insulin was used as a per-subject covariate). Companion canonical to FPG. NA_NA_paracetamol's INS_BL is in pmol/L with a 1/6.945 rescale; Hong 2013 uses mU/L directly so no rescaling is applied here. Units: paper internal units.",
      source_name = "ICss"
    ),
    OCC = list(
      description = "Occasion index for inter-occasion variability: 1 and 2 are the two hyperglycaemic-clamp occasions, one per treatment period of the crossover.",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Hong 2013 Table I reports IOV on CLG (31.8% CV) and VG (9.22% CV) across the two HGC occasions. Decomposed inside model() into the binary indicators oc1 / oc2 that select the per-occasion eta slots, following the occasion-indicator expansion registered in data-raw/registers/parameters/ as `etaiov_<param>_<occ>`. Supply an integer 1 or 2 per record; a single-occasion simulation can set OCC = 1 throughout.",
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "40-65 years (mean 53.7, SD 7.3)",
    weight_range = NA_character_,
    sex_female_pct = 20,
    disease_state = "Type 2 diabetes mellitus (DIS_DIAB) managed by diet only. Fasting blood glucose 110-180 mg/dL; HbA1c 5.4-8.3% (mean 6.4%, SD 0.8%). Patients excluded if treated with an antidiabetic drug in the 2 months prior to screening or with severe diabetes complications.",
    dose_range = "Hyperglycemic clamp procedure: intravenous glucose loading dose 150 mg/kg followed by a Biostator-controlled 20% glucose infusion regulated to clamp blood glucose at 240 mg/dL for 120 min. Palosuran 125 mg b.i.d. (or placebo) was administered orally twice daily for 4 weeks and the HGC was performed 1 h after drug administration on day 29 of each treatment period; palosuran had no clinically meaningful effect and is set to zero in the published final model.",
    regions = "Germany (Ethikkommission der Aerztekammer Nordrhein, Germany).",
    notes = "Subject demographics from Hong 2013 Methods 'Patients and Study Design'. Two-way crossover design (palosuran vs placebo) with 4-week treatment periods and 4-week washout; MTT performed on day 28 and HGC on day 29 of each period. Subject-level palosuran treatment effects (theta_pal in Eqs 8-9) were estimated as -0.122 with 95% CI including zero and -7.44% on glucose elimination (not clinically relevant), so the published final estimates fix the palosuran effect to zero. Glucose volume of distribution VI was fixed to 6.09 L from the Silber 2007 DIS_DIAB literature value because the within-study estimate (0.52 L) was not physiologically meaningful."
  )

  ini({
    # ---------------------------------------------------------------------
    # Structural parameters (Hong 2013 Table I, Original-data Estimate
    # column). VI is fixed to the Silber 2007 DIS_DIAB literature value
    # (6.09 L) because the within-study estimate was not physiologically
    # meaningful; Tsec and Tdur are fixed to literature values from
    # reference 16 (Lima 2010 / Mari 2003 first-phase secretion-pulse
    # parameters) because the within-study estimates (3.27 and 0.98 min)
    # were too narrow relative to the 120-min HGC time-span and
    # destabilised the variance-covariance matrix.
    # ---------------------------------------------------------------------
    lcl_glucose_insulin_independent       <- log(0.164)            ; label("Insulin-independent glucose clearance CLG (L/min)")                          # Hong 2013 Table I: CL_G = 0.164
    lcl_glucose_insulin_dependent_hgc  <- log(0.0111)           ; label("Insulin-dependent glucose clearance for HGC CLGI_HGC (L/min/(mU/L))")        # Hong 2013 Table I: CL_GI_HGC = 0.0111
    lvc_glucose        <- log(23.7)             ; label("Glucose volume of distribution VG (L)")                                       # Hong 2013 Table I: V_G = 23.7
    lslope_secretion_phase2     <- log(0.000431)         ; label("Second-phase insulin-secretion slope gamma (mU/(min^2*(mg/L)))")             # Hong 2013 Table I: gamma = 0.000431
    lamplitude <- log(32.2)             ; label("Amplitude of the Gaussian first-phase insulin pulse (mU)")                    # Hong 2013 Table I: Amplitude = 32.2
    lcl_insulin       <- log(1.54)             ; label("Insulin clearance CLI (L/min)")                                              # Hong 2013 Table I: CL_I = 1.54
    lvc_insulin        <- fixed(log(6.09))      ; label("Insulin volume of distribution VI; Silber 2007 DIS_DIAB (L)")           # Hong 2013 Table I: V_I = 6.09 (FIXED, footnote a)
    lke0_insulin       <- log(0.00291)          ; label("Insulin effect-compartment equilibration rate kIE (1/min)")                  # Hong 2013 Table I: k_IE = 0.00291
    ltpeak_insulin_phase1      <- fixed(log(3.54))      ; label("Time of peak first-phase insulin secretion Tsec; lit value (min)")  # Hong 2013 Results: Tsec FIXED at 3.54 (ref 16)
    lsd_time_insulin_phase1      <- fixed(log(1.76))      ; label("Width of the Gaussian first-phase pulse Tdur; lit value (min)")     # Hong 2013 Results: Tdur FIXED at 1.76 (ref 16)

    # ---------------------------------------------------------------------
    # Inter-individual variability (Table I "Random effects model IIV"
    # column). Reported as %CV.
    # Hong 2013 Eq. 11 prints "%CV(IIV) = sqrt(omega^2) * 100%;
    # %CV(IOV) = sqrt(phi^2) * 100%", so each variance is (CV / 100)^2,
    # written below as the squared CV.
    # Hong 2013 fixed IIV to zero on Tsec, Tdur, gamma, and CLGI_HGC.
    # ---------------------------------------------------------------------
    etalcl_glucose_insulin_independent       ~ 0.0957^2    # CLG IIV 9.57% CV  -> var = 0.00916
    etalvc_glucose        ~ 0.158^2     # VG  IIV 15.8% CV  -> var = 0.0250
    etalamplitude ~ 1.97^2      # Amplitude IIV 197% CV -> var = 3.88
    etalcl_insulin       ~ 0.857^2     # CLI IIV 85.7% CV  -> var = 0.734
    etalvc_insulin        ~ 0.776^2     # VI  IIV 77.6% CV  -> var = 0.602
    etalke0_insulin       ~ 0.902^2     # kIE IIV 90.2% CV  -> var = 0.814

    # ---------------------------------------------------------------------
    # Inter-occasion variability (Table I "IOV" column). Hong 2013 reports
    # IOV on CLG and VG across the two HGC occasions, one per treatment
    # period of the crossover. Encoded as the occasion-indicator expansion:
    # one eta slot per occasion, selected by the oc1 / oc2 indicators built
    # from the OCC column in model(). That is the IOV convention used
    # throughout this library and registered in
    # data-raw/registers/parameters/ as `etaiov_<param>_<occ>`; the
    # second occasion's variance is fixed() to the first, which is what
    # NONMEM writes as $OMEGA BLOCK(1) SAME. Eq. 11 gives the variance as
    # (CV / 100)^2, as for the IIV block above.
    # ---------------------------------------------------------------------
    etaiov_cl_glucose_insulin_independent_1 ~ 0.318^2           # CLG IOV 31.8% CV -> var = 0.101
    etaiov_cl_glucose_insulin_independent_2 ~ fixed(0.318^2)    # SAME-equivalent: equal to the occasion-1 variance
    etaiov_vc_glucose_1  ~ 0.0922^2          # VG  IOV 9.22% CV -> var = 0.00850
    etaiov_vc_glucose_2  ~ fixed(0.0922^2)   # SAME-equivalent: equal to the occasion-1 variance

    # ---------------------------------------------------------------------
    # Residual error (Table I "Residual proportional error" column).
    # Hong 2013 fits an additive error on log-transformed observations,
    # i.e. a lognormal residual. Separate parameters per output.
    # ---------------------------------------------------------------------
    expSd_Gc <- 0.103                  ; label("Residual SD on the log scale, HGC glucose concentration (unitless)")  # Hong 2013 Table I: sigma_G_HGC = 10.3%
    expSd_Ic <- 0.257                  ; label("Residual SD on the log scale, HGC insulin concentration (unitless)")  # Hong 2013 Table I: sigma_I_HGC = 25.7%
  })

  model({
    # Occasion indicators for the two-occasion IOV on CLG and VG (see the
    # ini() comment); mutually exclusive, so exactly one eta slot is active
    # per record.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_cl_glucose_insulin_independent <- oc1 * etaiov_cl_glucose_insulin_independent_1 + oc2 * etaiov_cl_glucose_insulin_independent_2
    iov_vc_glucose  <- oc1 * etaiov_vc_glucose_1  + oc2 * etaiov_vc_glucose_2

    # Individual structural parameters. IIV-bearing parameters use the
    # standard mu-reference form `exp(lX + etalX)`; CLG and VG additionally
    # carry the per-occasion IOV term.
    cl_glucose_insulin_independent       <- exp(lcl_glucose_insulin_independent       + etalcl_glucose_insulin_independent + iov_cl_glucose_insulin_independent)
    cl_glucose_insulin_dependent_hgc  <- exp(lcl_glucose_insulin_dependent_hgc)
    vc_glucose        <- exp(lvc_glucose        + etalvc_glucose + iov_vc_glucose)
    slope_secretion_phase2     <- exp(lslope_secretion_phase2)
    amplitude <- exp(lamplitude + etalamplitude)
    cl_insulin       <- exp(lcl_insulin       + etalcl_insulin)
    vc_insulin        <- exp(lvc_insulin        + etalvc_insulin)
    ke0_insulin       <- exp(lke0_insulin       + etalke0_insulin)
    tpeak_insulin_phase1      <- exp(ltpeak_insulin_phase1)
    sd_time_insulin_phase1      <- exp(lsd_time_insulin_phase1)

    # Per-subject baseline glucose (mg/L) and insulin (mU/L) from the
    # covariate columns FPG (= GCss) and INS_BL (= ICss).
    gcss <- FPG
    icss <- INS_BL

    # Endogenous glucose production (constant, derived at steady state
    # from baseline glucose and insulin per paper Methods "The
    # endogenous glucose production was expressed as a function of
    # glucose concentrations at steady-state (GCss) and the elimination
    # rate of glucose at baseline"). At baseline, dG/dt = 0 and ICE =
    # ICss, so GP balances total elimination: GP = GCss*CLG +
    # CLGI_HGC*GCss*ICss (mg/min). The factor VG cancels because
    # CLG/VG*G_ss = CLG*GCss when G_ss = GCss*VG.
    gp <- gcss * (cl_glucose_insulin_independent + cl_glucose_insulin_dependent_hgc * icss)

    # Insulin-secretion components (paper Methods, "Model for
    # Hyperglycemia Glucose Clamp Test"). Baseline insulin secretion is
    # the steady-state product ICss*CLI. The first-phase Gaussian pulse
    # uses literature-fixed Tsec / Tdur; small epsilon avoids division
    # by zero when Tdur is at its lower bound.
    ir_base  <- icss * cl_insulin
    ir_first <- amplitude / (sd_time_insulin_phase1 * sqrt(2 * 3.14159265358979) + 1e-12) *
                exp(-(t - tpeak_insulin_phase1)^2 / (2 * sd_time_insulin_phase1^2 + 1e-12))

    # Second-phase rate: gamma * t * elevation_above_baseline,
    # rectified at zero so the term vanishes whenever G/VG <= GCss
    # (matches the paper's "set to zero when the glucose concentration
    # was equal to GCss"). Glucose concentration is G/VG (mg/L).
    glucose_conc <- glucose / vc_glucose
    delta_g      <- glucose_conc - gcss
    ir_second    <- slope_secretion_phase2 * t * delta_g * (delta_g > 0)

    # ODE system (paper Eqs 1-3 with constant GP). Glucose is
    # eliminated insulin-independent (CLG / VG) and insulin-dependent
    # (CLGI_HGC / VG * ICE); ICE is the effect-compartment insulin
    # concentration in mU/L. The Biostator-controlled glucose infusion
    # rate (GIR) enters the glucose compartment as a dose / infusion via
    # the dataset (amt + rate columns on cmt = glucose); no infusion
    # term is hard-coded in the ODE so downstream users can supply any
    # GIR profile.
    d/dt(glucose) <- gp - (cl_glucose_insulin_independent / vc_glucose) * glucose - (cl_glucose_insulin_dependent_hgc / vc_glucose) * glucose * effect
    d/dt(insulin) <- ir_base + ir_first + ir_second - (cl_insulin / vc_insulin) * insulin
    d/dt(effect)  <- ke0_insulin * (insulin / vc_insulin - effect)

    # Initial conditions at steady state. Glucose amount G_ss = GCss *
    # VG; insulin amount I_ss = ICss * VI; effect-compartment insulin
    # concentration ICE_ss = ICss.
    glucose(0) <- gcss * vc_glucose
    insulin(0) <- icss * vc_insulin
    effect(0)  <- icss

    # Observation variables: glucose concentration (mg/L) and insulin
    # concentration (mU/L) in plasma. Convert glucose to mg/dL by
    # dividing by 10 in downstream analyses if desired.
    Gc <- glucose_conc
    Ic <- insulin / vc_insulin

    Gc ~ lnorm(expSd_Gc)
    Ic ~ lnorm(expSd_Ic)
  })
}
