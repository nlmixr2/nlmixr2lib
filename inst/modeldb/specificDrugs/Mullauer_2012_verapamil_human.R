Mullauer_2012_verapamil_human <- function() {
  description <- paste(
    "Population mixed-effects PK model for (R)-[11C]verapamil in",
    "metabolite-corrected plasma and whole-brain gray matter PET tissue",
    "in healthy male volunteers (n = 5) undergoing paired PET scans",
    "before, during, and after intravenous tariquidar (2 mg/kg over",
    "30 min) administration (Mullauer et al. 2012, EJNMMI Res).",
    "Three-compartment plasma disposition (central + 2 peripherals;",
    "estimated in step 1 and held constant during step 2 brain fitting)",
    "is coupled to a two-compartment brain model (brain_csf = central",
    "brain compartment Vbr1 exchanging with plasma via Qin in and Qout",
    "out; brain_deep = slow-equilibrating peripheral brain compartment",
    "Vbr2 estimated freely in humans, exchanging with brain_csf via Qbr).",
    "Tariquidar inhibits BBB efflux Qout by 0.483 during and immediately",
    "after infusion, with full restoration to baseline on the post-",
    "inhibition scan 2 h 50 min later (Effscan = 2.28). No inter-",
    "individual variability parameters were reported due to small sample",
    "size (n = 5).",
    sep = " "
  )
  reference <- paste(
    "Mullauer J, Kuntner C, Bauer M, Bankstahl JP, Muller M,",
    "Voskuyl RA, Langer O, Syvanen S.",
    "Pharmacokinetic modeling of P-glycoprotein function at the rat",
    "and human blood-brain barriers studied with (R)-[11C]verapamil",
    "positron emission tomography.",
    "EJNMMI Res. 2012;2(3):58. doi:10.1186/2191-219X-2-58.",
    sep = " "
  )
  vignette <- "Mullauer_2012_verapamil"

  paper_specific_residual_sds <- c("propSd_Cbrain")

  units <- list(
    time = "min",
    dosing = "kBq",
    concentration = "kBq/mL"
  )

  compartmentData <- list(
    central = list(analyte = "(R)-[11C]verapamil", units = "kBq", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "(R)-[11C]verapamil", units = "kBq", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "(R)-[11C]verapamil", units = "kBq", specimen = "plasma", verified = TRUE),
    brain_csf = list(analyte = "(R)-[11C]verapamil", units = "kBq", specimen = "tissue", verified = TRUE),
    brain_deep = list(analyte = "(R)-[11C]verapamil", units = "kBq", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    CONMED_TARIQUIDAR = list(
      description = paste(
        "Time-varying indicator for intravenous tariquidar (P-gp inhibitor)",
        "exposure: 0 = before tariquidar administration (0-40 min of the",
        "baseline PET scan); 1 = during and after tariquidar administration",
        "(2 mg/kg IV over 30 min starting at t = 40 min, covering 40-120 min",
        "of scan 1 and the 240-280 min post-inhibition scan 2)."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pre-tariquidar baseline)",
      notes = paste(
        "Time-varying within subject across the paired-scan clinical",
        "protocol (Figure 1B; clinical dataset originally from Wagner et al.",
        "2009 [30]). Multiplies Qout by Efftariquidar = 0.483 (Table 4",
        "human WB all-data column; Equations 3 and 5a)."
      ),
      source_name = "Efftariquidar covariate (cov = 0 or 1)"
    ),
    OCC = list(
      description = paste(
        "Integer scan occasion indicator: 1 = baseline PET scan (0-120 min,",
        "spanning pre-tariquidar 0-40 min and during/after tariquidar",
        "40-120 min); 2 = post-inhibition PET scan (240-280 min, started",
        "2 h 50 min after the end of the 30-min tariquidar infusion)."
      ),
      units = "(count)",
      type = "categorical",
      reference_category = "1 (baseline scan; scan2 indicator = 0)",
      notes = paste(
        "Time-varying within subject (Figure 1B). Mapped inside model() to",
        "scan2 = (OCC == 2), applying Effscan = 2.28 on Qout during scan 2",
        "(Table 4 human WB). Combined with Efftariquidar = 0.483, the net",
        "scan-2 factor on Qout is 0.483 * 2.28 = 1.101, reflecting full",
        "recovery of BBB P-gp efflux by the second scan."
      ),
      source_name = "Effscan covariate (baseline scan = 0, post-inhibition scan = 1)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 5L,
    n_studies = 1L,
    age_range = "32 +/- 8 years (mean +/- SD; Methods)",
    weight_range = "74 +/- 5 kg (mean +/- SD; Table 2 / Methods)",
    sex_female_pct = 0,
    race_ethnicity = NA,
    disease_state = "Healthy male volunteers",
    dose_range = paste(
      "Paired IV injections of (R)-[11C]verapamil: baseline scan",
      "379 +/- 11 MBq (379,000 +/- 11,000 kBq) over 51 +/- 10 s; post-",
      "inhibition scan (t = 240 min, 2 h 50 min after end of tariquidar",
      "infusion) 389 +/- 15 MBq (389,000 +/- 15,000 kBq) over 43 +/- 11 s.",
      "Tariquidar 2 mg/kg IV infused over 30 min starting at t = 40 min",
      "(Table 2)."
    ),
    regions = "Medical University of Vienna, Austria",
    notes = paste(
      "Clinical dataset originally published by Wagner et al. (2009) [30],",
      "scanned on a GE Advance PET scanner. Whole-brain gray matter",
      "time-activity curves and metabolite-corrected arterial plasma curves",
      "were modeled simultaneously in NONMEM VI (ADVAN9, FOCE-I). Due to",
      "the small sample size (n = 5), reliable estimates of inter-individual",
      "variability and parameter RSEs could not be obtained (Results, Table 3,",
      "Table 4). Implements the primary WB (all data, 0-120 and 240-280 min)",
      "column of Table 4."
    )
  )

  ini({
    # Plasma 3-compartment parameters (Table 3, Human estimates column).
    # Estimated in Step 1 and held constant during Step 2 combined brain fit
    # (Figure 2 '*' markers, Results p. 5, and Table 4 footnote).
    lvc  <- fixed(log(2580));  label("Plasma central volume Vc, from step-1 plasma fit (mL)")                                 # Table 3 human: Vc = 2580 mL, held constant in step 2 (Figure 2)
    lvp  <- fixed(log(57900)); label("Plasma peripheral 1 volume Vp1, from step-1 plasma fit (mL)")                           # Table 3 human: Vp1 = 57900 mL, held constant in step 2 (Figure 2)
    lvp2 <- fixed(log(41100)); label("Plasma peripheral 2 volume Vp2, from step-1 plasma fit (mL)")                           # Table 3 human: Vp2 = 41100 mL, held constant in step 2 (Figure 2)
    lcl  <- fixed(log(538));   label("Plasma systemic clearance CL, from step-1 plasma fit (mL/min)")                         # Table 3 human: CL = 538 mL/min, held constant in step 2 (Figure 2)
    lq   <- fixed(log(6550));  label("Inter-compartmental clearance central to peripheral1 Q1, from step-1 plasma fit (mL/min)") # Table 3 human: Q1 = 6550 mL/min, held constant in step 2 (Figure 2)
    lq2  <- fixed(log(5880));  label("Inter-compartmental clearance central to peripheral2 Q2, from step-1 plasma fit (mL/min)") # Table 3 human: Q2 = 5880 mL/min, held constant in step 2 (Figure 2)

    # Brain 2-compartment parameters (Table 4, Human WB all-data column).
    # Unlike rats, Vbr2 was estimated freely in humans (Figure 2 caption).
    lv_brain_csf <- log(3.17);        label("Central brain compartment (brain_csf) volume Vbr1 (mL)")                                # Table 4 human WB: Vbr1 = 3.17 mL
    lv_brain_deep <- log(18.4);        label("Peripheral brain compartment (brain_deep) volume Vbr2 (mL)")                            # Table 4 human WB: Vbr2 = 18.4 mL (estimated freely in humans per Figure 2 caption)
    lcl_brain_influx  <- log(588);         label("BBB influx clearance central to brain_csf Qin (mL/min)")                                # Table 4 human WB: Qin = 588 mL/min
    lcl_brain_efflux <- log(1080);        label("BBB efflux clearance brain_csf to central Qout (mL/min)")                               # Table 4 human WB: Qout = 1080 mL/min
    lq_brain_csf_deep  <- log(1.71);        label("Inter-compartmental brain clearance brain_csf to brain_deep Qbr (mL/min)")              # Table 4 human WB: Qbr = 1.71 mL/min

    # Covariate effects on Qout (Table 4, Human WB all-data column)
    cov_conmed_tariquidar_cl_brain_efflux <- log(0.483)
    label("Log fractional change in Qout with 2 mg/kg tariquidar; theta = 0.483 (unitless)")                                  # Table 4 human WB: Efftariquidar (2 mg/kg) = 0.483
    cov_occ_cl_brain_efflux <- log(2.28)
    label("Log fractional change in tariquidar-inhibited Qout on post-inhibition scan 2; theta = 2.28 (unitless)")            # Table 4 human WB: Effscan = 2.28

    # No IIV terms: reliable IIV estimates could not be obtained in humans
    # due to small sample size (n = 5; Results, Table 3, Table 4).

    # Residual error (proportional error models; Table 3 plasma & Table 4 WB brain)
    propSd        <- 0.654
    label("Proportional residual SD on metabolite-corrected plasma concentration Cc (fraction)")                              # Table 3 human: residual error plasma = 0.654
    propSd_Cbrain <- 0.27
    label("Proportional residual SD on whole-brain gray matter concentration Cbrain (fraction)")                              # Table 4 human WB: residual error brain = 0.27
  })

  model({
    # 1. Derived scan indicator
    scan2 <- (OCC == 2)

    # 2. Structural PK parameters (no IIV reported for human cohort, n = 5)
    vc   <- exp(lvc)
    vp   <- exp(lvp)
    vp2  <- exp(lvp2)
    cl   <- exp(lcl)
    q    <- exp(lq)
    q2   <- exp(lq2)

    v_brain_csf <- exp(lv_brain_csf)
    v_brain_deep <- exp(lv_brain_deep)
    cl_brain_influx  <- exp(lcl_brain_influx)
    cl_brain_efflux <- exp(lcl_brain_efflux +
                cov_conmed_tariquidar_cl_brain_efflux * CONMED_TARIQUIDAR +
                cov_occ_cl_brain_efflux * CONMED_TARIQUIDAR * scan2)
    qbr  <- exp(lq_brain_csf_deep)

    # 3. Concentrations driving ODE mass-transfer fluxes (kBq/mL)
    cpl  <- central    / vc
    cbr1 <- brain_csf  / v_brain_csf
    cbr2 <- brain_deep / v_brain_deep

    # 4. ODE system (Figure 2, Equations 3 and 4; amounts in kBq, time in min)
    d/dt(central)     <- -cl   * cpl -
                          q    * (cpl - peripheral1 / vp) -
                          q2   * (cpl - peripheral2 / vp2) -
                          cl_brain_influx  * cpl +
                          cl_brain_efflux * cbr1
    d/dt(peripheral1) <-  q    * (cpl - peripheral1 / vp)
    d/dt(peripheral2) <-  q2   * (cpl - peripheral2 / vp2)
    d/dt(brain_csf)   <-  cl_brain_influx  * cpl -
                          cl_brain_efflux * cbr1 -
                          qbr  * (cbr1 - cbr2)
    d/dt(brain_deep)  <-  qbr  * (cbr1 - cbr2)

    # 5. Observations and proportional residual error
    Cc     <- cpl
    Cbrain <- (brain_csf + brain_deep) / (v_brain_csf + v_brain_deep)

    Cc     ~ prop(propSd)
    Cbrain ~ prop(propSd_Cbrain)
  })
}
