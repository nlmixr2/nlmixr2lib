Eissing_2027_finerenone_cvrtte <- function() {
  description <- paste(
    "Parametric repeated time-to-event (RTTE) exposure-response model for the",
    "cardiovascular composite outcome (total heart-failure events and",
    "cardiovascular death) under oral finerenone in adults with heart failure",
    "and mildly reduced or preserved ejection fraction (FINEARTS-HF; Eissing",
    "2027). Gompertz hazard per day, h(t) = lambda * PF * DOSEEFF(t) * TRT *",
    "exp(gamma * t) * exp(eta) + POSTEV(t). PF multiplies baseline serum",
    "potassium, UACR, NT-proBNP and systolic blood pressure power effects with",
    "smoking, timing of the last pre-randomisation heart-failure event, SGLT2",
    "inhibitor use, NYHA class III-IV and type 2 diabetes. DOSEEFF is the",
    "Goulooze de-confounding term, a sigmoid function of the cross-arm",
    "percentile-rank of the average study-drug amount received (both arms) that",
    "decays slowly with time. TRT = 1 + Emax * AUC / (AUC + EC50) is the",
    "finerenone exposure effect (Emax -0.310, EC50 545 ug*h/L, Hill fixed 1).",
    "POSTEV is an additive hazard that steps up after each event and decays",
    "exponentially. Log-normal frailty (variance 1.90). The finerenone PK layer",
    "is reduced to the typical apparent clearance 23.3 L/h",
    "(Eissing_2027_finerenone)."
  )
  reference <- paste(
    "Eissing T, Mc Causland FR, Vaduganathan M, Goulooze SC, Marostica E,",
    "Berkhout J, van den Berg P, Snelder N, Claggett BL, McMurray JJV,",
    "Solomon SD, Garmann D, Lippert J, Brinker M. Dose-Exposure-Response",
    "Analysis of Finerenone on Serum Potassium and Cardiovascular Outcomes",
    "Among Patients With Heart Failure: Insights From FINEARTS-HF. Diabetes",
    "Obes Metab. 2027. doi:10.1111/dom.71493.",
    "RTTE parameter values are Supplementary Table S4 (final RTTE model) and",
    "the FINEARTS-HF RTTE NONMEM control stream in the Supporting Information;",
    "the exposure-response curve is Figure 3D.",
    sep = " "
  )
  vignette <- "Eissing_2027_finerenone"
  paper_specific_parameters <- c("gam_haz", "gam_haz_hf270", "lhaz_postev")
  units <- list(
    time = "day",
    dosing = "(oral finerenone average daily dose, mg)",
    concentration = "(hazard per day; the exposure driver is the average daily AUC in ug*h/L)"
  )

  # The frailty multiplies the whole Gompertz hazard; it has no ini()
  # typical value of its own (the log baseline hazard llam_haz carries it).
  paper_specific_etas <- "etallam_haz"

  compartmentData <- list(
    depot = list(analyte = "finerenone", units = "mg", specimen = "administration site", verified = TRUE),
    cumhaz = list(
      analyte = "Cumulative hazard of the cardiovascular composite outcome (heart-failure event or cardiovascular death)",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    POT = list(
      description = "Baseline serum potassium",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (POT / 4.4)^-1.16 on the baseline hazard (NONMEM CV1 = EXP(THETA(2) * (LOG(K0) - LOG(4.4)))). Time-fixed baseline value.",
      source_name = "K0"
    ),
    UACR = list(
      description = "Baseline urine albumin-to-creatinine ratio",
      units = "mg/g",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (UACR / 18)^0.117 on the baseline hazard (NONMEM CV2). Time-fixed baseline value.",
      source_name = "UACR0"
    ),
    NTPROBNP = list(
      description = "Baseline serum NT-proBNP",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (NTPROBNP / 1.0414)^0.487 on the baseline hazard. The source column NTBNP0 is in pg/mL with reference 1041.4 pg/mL (NONMEM CV3); divide pg/mL by 1000 to supply ng/mL. The power form makes the ratio unit-free, so the effect is unchanged.",
      source_name = "NTBNP0 / 1000"
    ),
    SBP = list(
      description = "Baseline systolic blood pressure",
      units = "mmHg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (SBP / 130)^-0.975 on the baseline hazard (NONMEM CV4). Time-fixed baseline value.",
      source_name = "SBP0"
    ),
    SMOKE_NEVER = list(
      description = "Never-smoker indicator (1 = never smoked, 0 = former or current smoker)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (never smoker) is the source reference",
      notes = "Former or current smokers have a hazard multiplied by 1 + 0.323 (NONMEM SMOK 2-3, CV5). The source has three levels (1 never, 2 former, 3 current) and applies one effect to levels 2 and 3, so SMOKE_NEVER = (SMOK == 1).",
      source_name = "(SMOK == 1)"
    ),
    T_LAST_HF = list(
      description = "Time since the last heart-failure event prior to randomization",
      units = "days",
      type = "continuous",
      reference_category = NULL,
      notes = "Banded in the source (NONMEM HFE codes 1-7 for <= 7, 7-90, 90-180, 180-270, 270-365, 365-730 and > 730 days; -0.999 = no prior event or no information). An event <= 270 days before randomization (HFE 1-4) multiplies the hazard by 1 + 1.59 and switches the Gompertz shape to -0.000436 per day; an event > 270 days before randomization (HFE 5-7) multiplies it by 1 + 0.510. Because the > 270-day band is open-ended, this model reads T_LAST_HF >= 9999 as 'no prior heart-failure event' (the reference); supply exactly 9999 for subjects with no prior event.",
      source_name = "HFE"
    ),
    CONMED_SGLT2I = list(
      description = "Concomitant SGLT2 inhibitor use (time-varying)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no SGLT2 inhibitor)",
      notes = "Multiplies the hazard by 1 + 0.239 while the subject is on an SGLT2 inhibitor (NONMEM FLAGSGLT, time-varying, CV7).",
      source_name = "FLAGSGLT"
    ),
    DIS_CHF_NYHA3 = list(
      description = "NYHA class III heart-failure indicator at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NYHA class I-II)",
      notes = "NYHA class III or IV multiplies the hazard by 1 + 0.371 (NONMEM NYHA >= 3, CV8). The source pools classes III and IV into one effect, so the model uses DIS_CHF_NYHA3 + DIS_CHF_NYHA4.",
      source_name = "(NYHA == 3)"
    ),
    DIS_CHF_NYHA4 = list(
      description = "NYHA class IV heart-failure indicator at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NYHA class I-II)",
      notes = "Pooled with NYHA class III in the source (NONMEM NYHA >= 3; 41 of 6001 subjects were class IV); same 1 + 0.371 hazard multiplier.",
      source_name = "(NYHA == 4)"
    ),
    DIS_DIAB = list(
      description = "Type 2 diabetes at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no type 2 diabetes)",
      notes = "Multiplies the hazard by 1 + 0.227 (NONMEM DIABS = 1, CV9). The source flag is baseline type 2 diabetes status.",
      source_name = "(DIABS == 1)"
    ),
    CRCL_BASE = list(
      description = "Baseline estimated glomerular filtration rate (eGFR), time-fixed",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Used only as the starting-dose stratum: CRCL_BASE <= 60 marks the 10 mg (or matching placebo) starting-dose stratum, which adds 0.000530 per day to the Gompertz shape and takes the 0.663 (rather than 0.519) EC50 of the dose-percentile term. The source codes the stratum by randomised treatment group (TREA 1 or 3 = starting dose 10 mg); Table S4 labels the Gompertz effect 'local eGFR <= 60', and the protocol assigned the starting dose by local-laboratory eGFR <= 60 at screening or baseline.",
      source_name = "(TREA == 1 | TREA == 3)"
    ),
    DOSE_AVG_PCTRANK = list(
      description = "Percentile-rank (0-1) of the average amount of blinded study treatment received, ranked across both arms",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Goulooze de-confounding covariate, defined for placebo and finerenone subjects alike. Enters the hazard as 1 + exp(-0.000447 * t) * (-0.99999) * P^7.77 / (P^7.77 + EC50^7.77), EC50 0.663 in the 10 mg starting-dose stratum and 0.519 in the 20 mg stratum (NONMEM CV12DES). Subjects who received more of their assigned study treatment have a lower hazard in both arms, which absorbs the bias from event-driven treatment discontinuation.",
      source_name = "AVDOSE5"
    ),
    T_STATE_ENTRY = list(
      description = "Study time of the subject's most recent on-study cardiovascular composite event (0 before the first event)",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = "The RTTE stratum clock (NONMEM TSTART with STRAT > 1). After an event, an additive hazard exp(-5.49 - 0.0195 * (t - T_STATE_ENTRY)) per day is added to the frailty-scaled hazard; it is absent before the first event (T_STATE_ENTRY = 0). Steps to the event time at each event and is carried forward until the next one.",
      source_name = "TSTART"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened for the RTTE model (Supporting Information, Evaluated covariates per analysis) but not retained."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened for the RTTE model but not retained."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened for the RTTE model but not retained."
    ),
    SEXF = list(
      description = "Female-sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened for the RTTE model but not retained."
    ),
    LVEF_BL = list(
      description = "Baseline left-ventricular ejection fraction",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened for the RTTE model but not retained."
    ),
    DIS_AF = list(
      description = "Atrial fibrillation at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = "Screened for the RTTE model but not retained."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened for the RTTE model but not retained."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened for the RTTE model but not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 6001L,
    n_studies = 1L,
    age_range = "40 years or older (eligibility); median 73 years",
    disease_state = "Symptomatic heart failure with mildly reduced or preserved ejection fraction (HFmrEF/HFpEF; LVEF >= 40%) with elevated natriuretic peptides. Baseline NYHA class II 4146, III 1813, IV 41 subjects; type 2 diabetes 2439 subjects (NONMEM control stream comments).",
    dose_range = "Oral finerenone or placebo once daily. Starting dose 10 mg (target 20 mg) when eGFR <= 60 mL/min/1.73 m^2, otherwise 20 mg (target 40 mg), titrated by serum potassium and eGFR.",
    regions = "Global multinational phase 3 trial (FINEARTS-HF).",
    notes = "Full analysis set of FINEARTS-HF. Outcome: total heart-failure events and cardiovascular death (the trial's primary composite), analysed as repeated events with data after treatment discontinuation included. Dropout was rare (19 subjects) and treated as uninformative censoring. The exposure effect was not statistically significant (p = 0.55)."
  )

  ini({
    # Finerenone apparent clearance reduced to the typical value from the
    # FINEARTS-HF popPK fit (Eissing_2027_finerenone); the exposure driver is
    # the average daily AUC = F * DOSE / CL.
    lcl <- fixed(log(23.3)); label("Typical finerenone apparent clearance CL/F (L/h)") # Eissing 2027 Table S1 'CL/F (L/h)' = 23.3; Figure 3 legend 'typical drug clearance of 23.3 L per hour'
    lfdepot <- fixed(log(1)); label("Relative bioavailability anchor (fraction)") # Eissing 2027 Table S1 'Relative bioavailability (fixed)' = 1

    # Baseline hazard and covariates on it: Supplementary Table S4.
    llam_haz <- -9.33; label("Baseline hazard of the CV composite outcome, log-transformed (1/day)") # Table S4 'Base hazard loglambda (log(/day))' = -9.33; code TH1
    cov_pot_lam <- -1.16; label("Power exponent of (POT / 4.4) on the hazard (unitless)") # Table S4 'Effect of logK0 on loglambda' = -1.16; code TH2
    cov_uacr_lam <- 0.117; label("Power exponent of (UACR / 18) on the hazard (unitless)") # Table S4 'Effect of logUACR0 on loglambda' = 0.117; code TH3
    cov_ntprobnp_lam <- 0.487; label("Power exponent of (NT-proBNP / 1041.4 pg/mL) on the hazard (unitless)") # Table S4 'Effect of logNTBNP0 on loglambda' = 0.487; code TH4
    cov_sbp_lam <- -0.975; label("Power exponent of (SBP / 130) on the hazard (unitless)") # Table S4 'Effect of SBP0 on loglambda' = -0.975; code TH5
    cov_smoke_lam <- 0.323; label("Fractional hazard increase for former or current smokers (unitless)") # Table S4 'Effect of smoking (Former or Current) on lambda' = 0.323; code TH6
    cov_hf270_lam <- 1.59; label("Fractional hazard increase for a HF event <= 270 days before randomisation (unitless)") # Table S4 'Effect of HFE (<=270 days before randomisation) on lambda' = 1.59; code TH7
    cov_hfgt270_lam <- 0.510; label("Fractional hazard increase for a HF event > 270 days before randomisation (unitless)") # Table S4 'Effect of HFE (>270 days before randomisation) on lambda' = 0.510; code TH8
    cov_sglt2i_lam <- 0.239; label("Fractional hazard increase on SGLT2 inhibitor comedication (unitless)") # Table S4 'Effect of SGLT2i comedication use on lambda' = 0.239; code TH9
    cov_nyha34_lam <- 0.371; label("Fractional hazard increase for NYHA class III-IV (unitless)") # Table S4 'Effect of NYHA class 3-4 on lambda' = 0.371; code TH10
    cov_diab_lam <- 0.227; label("Fractional hazard increase for baseline type 2 diabetes (unitless)") # Table S4 'Effect of baseline type 2 diabetes on lambda' = 0.227; code TH24

    # Goulooze dose-percentile de-confounding term (AVDOSE5).
    emax_dosepct <- fixed(-0.99999); label("Maximum fractional hazard change with the average-dose percentile-rank (unitless)") # Table S4 'EMAX AVDOSE5 effect' = -1.000 (no SE); code TH11 '-0.99999 FIX'
    kdec_dosepct <- -0.000447; label("Exponential time-decay rate of the dose-percentile effect (1/day)") # Table S4 'Decay rate AVDOSE5 effect (/day)' = -0.000447; code TH12
    hill_dosepct <- 7.77; label("Hill coefficient of the dose-percentile effect (unitless)") # Table S4 'HILL AVDOSE5 effect' = 7.77; code TH13
    ec50_dosepct_start10 <- 0.663; label("Dose-percentile EC50, 10 mg starting-dose stratum (fraction)") # Table S4 'EC50 AVDOSE5 effect (starting (placebo) dose 10 mg)' = 0.663; code TH14
    ec50_dosepct_start20 <- 0.519; label("Dose-percentile EC50, 20 mg starting-dose stratum (fraction)") # Table S4 'EC50 AVDOSE5 effect (starting (placebo) dose 20 mg)' = 0.519; code TH15

    # Additive post-event hazard (stratum STRAT > 1).
    lhaz_postev <- -5.49; label("Hazard added immediately after an event, log-transformed (1/day)") # Table S4 'Increased log(hazard) after event' = -5.49; code TH16
    kdec_postev <- -0.0195; label("Exponential decay rate of the post-event added hazard (1/day)") # Table S4 'Decay rate increased hazard after event (/day)' = -0.0195; code TH17

    # Gompertz shape (time in days since randomisation).
    gam_haz <- 0.000125; label("Gompertz shape, no HF event <= 270 days before randomisation (1/day)") # Table S4 'Gompertz shape (no HFE <=270 days before randomisation) (/day)' = 0.000125; code TH18
    gam_haz_hf270 <- -0.000436; label("Gompertz shape, HF event <= 270 days before randomisation (1/day)") # Table S4 'Gompertz shape (HFE <=270 days before randomisation) (/day)' = -0.000436; code TH19
    cov_start10_gam <- 0.000530; label("Additive Gompertz-shape shift in the 10 mg starting-dose stratum (1/day)") # Table S4 'Effect of local eGFR <=60 on Gompertz shape' = 0.000530; code TH23 (TREA 1/3)

    # Finerenone exposure-response (Figure 3D).
    logitemax_er <- -0.800; label("Logit of the maximum fractional hazard reduction by finerenone exposure (unitless)") # Table S4 'logitEMAX exposure-response' = -0.800; code TH20 (EMAX = -exp(TH20)/(1+exp(TH20)))
    lec50_er <- 6.30; label("Average daily AUC giving half the maximum hazard reduction, log-transformed (ug*h/L)") # Table S4 'logEC50 exposure-response (log(ug*h/L))' = 6.30; code TH21
    hill_er <- fixed(1); label("Hill coefficient of the exposure-response (unitless)") # code TH22 '(0.1,1) FIX'; not listed in Table S4 because fixed

    # Frailty on the log hazard.
    etallam_haz ~ 1.90 # Table S4 'frailty' variance = 1.90 (%CV 239 = 100*sqrt(exp(1.90)-1)); code $OMEGA 1

    addSd <- 0.001; label("Placeholder additive residual error on the survivor-function output `sur`; not from the source (unitless)")
  })
  model({
    cl <- exp(lcl)

    # Average daily finerenone AUC (ug*h/L) from the depot dose amount (mg),
    # the typical CL/F (L/h) and mg -> ug (NONMEM AVAUC2).
    auc_avg <- 1000 * exp(lfdepot) * podo(depot) / cl
    emax_er <- -expit(logitemax_er)
    ec50_er <- exp(lec50_er)
    trt <- 1 + emax_er * auc_avg^hill_er / (auc_avg^hill_er + ec50_er^hill_er)

    # Covariate multiplier on the baseline hazard (NONMEM PF = CV1*...*CV9).
    hf_none <- T_LAST_HF >= 9999
    hf270 <- T_LAST_HF <= 270
    hfgt270 <- (1 - hf270) * (1 - hf_none)
    pf <- (POT / 4.4)^cov_pot_lam *
      (UACR / 18)^cov_uacr_lam *
      (NTPROBNP / 1.0414)^cov_ntprobnp_lam *
      (SBP / 130)^cov_sbp_lam *
      (1 + cov_smoke_lam * (1 - SMOKE_NEVER)) *
      (1 + cov_hf270_lam * hf270 + cov_hfgt270_lam * hfgt270) *
      (1 + cov_sglt2i_lam * CONMED_SGLT2I) *
      (1 + cov_nyha34_lam * (DIS_CHF_NYHA3 + DIS_CHF_NYHA4)) *
      (1 + cov_diab_lam * DIS_DIAB)
    lam <- exp(llam_haz + etallam_haz) * pf

    # Starting-dose stratum (TREA 1/3 = 10 mg) selects the dose-percentile
    # EC50 and shifts the Gompertz shape.
    start10 <- CRCL_BASE <= 60
    ec50_dosepct <- start10 * ec50_dosepct_start10 + (1 - start10) * ec50_dosepct_start20
    gam <- (1 - hf270) * gam_haz + hf270 * gam_haz_hf270 + start10 * cov_start10_gam

    doseeff <- 1 + exp(kdec_dosepct * t) * emax_dosepct *
      DOSE_AVG_PCTRANK^hill_dosepct /
      (DOSE_AVG_PCTRANK^hill_dosepct + ec50_dosepct^hill_dosepct)

    # Additive post-event hazard, outside the frailty (NONMEM STRATDES).
    postev <- 0
    if (T_STATE_ENTRY > 0) postev <- exp(lhaz_postev + kdec_postev * (t - T_STATE_ENTRY))

    hazard <- lam * doseeff * trt * exp(gam * t) + postev

    d/dt(depot) <- 0
    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0

    # Probability of no event since the start of the integration window.
    sur <- exp(-cumhaz)
    sur ~ add(addSd)
  })
}
