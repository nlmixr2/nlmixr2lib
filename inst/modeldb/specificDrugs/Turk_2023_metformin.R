Turk_2023_metformin <- function() {
  description <- paste(
    "Two-compartment population PK model of oral metformin with a 24-hour",
    "(time-of-day) rhythm on clearance in healthy adults (Turk 2023,",
    "Diabetologia), fitted in NONMEM to plasma and urine data from five",
    "studies of immediate-release (IR) and extended-release (ER) tablets.",
    "IR doses enter the absorption compartment as a bolus; ER doses enter it",
    "by a zero-order release whose duration is estimated separately for the",
    "Timmins 2005 study (5.12 h) and for the two fixed-dose-combination",
    "studies (1.18 h fasted, 5.10-fold longer fed), followed by first-order",
    "absorption. Relative bioavailability rises 1.91-fold with food and",
    "1.09-fold for the ER tablet and falls with dose as (DOSE/1000)^-0.117;",
    "food slows absorption 0.631-fold. Clearance (28.9 L/h) is multiplied by",
    "1 + 0.21 * cos(2 * pi / 24 * (clock - 17.7)), the published sine",
    "function rewritten with its acrophase, so clearance peaks at 17:42 and",
    "troughs at 05:42. All clearance is renal and fills a urine compartment.",
    "IIV on CL, Vc and F; proportional residual error stratified by study",
    "for plasma and a separate one for urine. The covariate TCLOCK carries",
    "the wall-clock hour at model time zero. The paper's PBPK layer (PK-Sim /",
    "MoBi, rhythmic GFR, renal plasma flow and OCT2) is not reproduced here."
  )
  reference <- paste(
    "Turk D, Scherer N, Selzer D, Dings C, Hanke N, Dallmann R, Schwab M,",
    "Timmins P, Nock V, Lehr T. Significant impact of time-of-day variation",
    "on metformin pharmacokinetics. Diabetologia. 2023;66(6):1024-1034.",
    "doi:10.1007/s00125-023-05898-4. Parameter estimates from Electronic",
    "Supplementary Material (ESM) Table 7 ('With time-of-day variation'",
    "column); structure from ESM Fig 8; dose covariate from ESM Equation 3.",
    sep = " "
  )
  vignette <- "Turk_2023_metformin"
  units <- list(
    time = "h",
    dosing = "mg (metformin hydrochloride)",
    concentration = "umol/L"
  )
  dosing <- c("depot")

  covariateData <- list(
    TCLOCK = list(
      description = "Wall-clock time of day at model time zero, in decimal hours",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Anchors the integration axis to the wall clock so the 24-hour",
        "clearance rhythm can be evaluated: the model computes",
        "tod = TCLOCK + t inside model(), so the rhythm advances",
        "continuously through the ODE solve. Supply it time-FIXED (one value",
        "per subject); a 0-24 column that wraps at midnight would be",
        "interpolated backwards across the wrap. Turk 2023 Equation 1 writes",
        "the rhythm as f(t) = AMP * sin(2 * pi / 24 * (t + TDEL)) + 1 with t",
        "the time of day (ESM Fig 8 and the Fig 1b insert show the peak at",
        "17:43), the same convention as vanRongen_2015_midazolam_circadian.R.",
        "Set TCLOCK = 0 to make model time equal hours after midnight of day 1."
      ),
      source_name = "t (clock time, Equation 1)"
    ),
    FED = list(
      description = "Fed state at the metformin dose (1 = fed, 0 = fasted)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = paste(
        "Acts on three parameters: relative bioavailability x 1.91, the",
        "absorption rate constant x 0.631, and the ER release duration of",
        "the fixed-dose-combination studies (IV and V) x 5.10. Per ESM Fig 8",
        "the food effect on release duration applies to the studies IV/V",
        "release duration only; study I (Timmins 2005) was entirely fed and",
        "has its own estimated duration. Study I and study III were fed, study",
        "II fasted, studies IV and V had fed and fasted arms (ESM Tables 1-5)."
      ),
      source_name = "food intake"
    ),
    FORM_METFORMIN_ER = list(
      description = "Metformin extended-release tablet indicator (1 = ER, 0 = IR)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (immediate-release tablet)",
      notes = paste(
        "Multiplies relative bioavailability by 1.09. The ER/IR switch also",
        "selects the input: an ER dose must be given with rate = -2 so that",
        "dur(depot) applies (zero-order release); an IR dose is a bolus into",
        "depot (no rate column). Keep FORM_METFORMIN_ER consistent with the",
        "dose record's rate."
      ),
      source_name = "formulation"
    ),
    STUDY_TIMMINS2005 = list(
      description = "Study I (Timmins 2005 ER steady-state bioavailability study) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Boehringer Ingelheim phase I studies II-V)",
      notes = paste(
        "Selects the ER release duration (5.12 h for study I, an ER metformin",
        "once-daily tablet; 1.18 h fasted for the linagliptin- and",
        "empagliflozin-metformin ER fixed-dose-combination studies IV and V)",
        "and the plasma proportional residual error (30.1 percent for study I",
        "versus 31.6 percent for studies II-V). For a new simulation of a",
        "generic ER tablet the choice between the two release durations is",
        "the user's; see the vignette."
      ),
      source_name = "D1_bioequivalence / D1_phase_I and the PRV rows of ESM Table 7"
    ),
    DOSE = list(
      description = "Metformin hydrochloride dose of the current administration",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Use case (a) of the DOSE register entry: the per-administration dose",
        "drives relative bioavailability as (DOSE / 1000)^-0.117 (ESM",
        "Equation 3), so 500 mg has 8.4 percent higher and 2000 mg 7.8 percent",
        "lower bioavailability than 1000 mg. Doses studied: 500-2000 mg per",
        "administration. Supply the dose of the record's own administration;",
        "for a schedule mixing dose sizes, change DOSE at each dose record."
      ),
      source_name = "dose (ESM Equation 3)"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "metformin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "metformin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "metformin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    urine = list(
      analyte = "metformin",
      units = "mg",
      specimen = "urine",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 191L,
    n_studies = 5L,
    age_range = "18-50 years",
    weight_range = "47-115 kg (study ranges, ESM Tables 1-5)",
    sex_female_pct = 35,
    race_ethnicity = "Not reported",
    disease_state = "Healthy adult volunteers",
    dose_range = paste(
      "Oral metformin hydrochloride 500-2000 mg per administration as IR or",
      "ER tablets, single dose or once, twice or three times daily: study I",
      "ER 500-2000 mg once daily and IR 1000 mg twice daily (fed); study II",
      "IR 1000 mg twice daily (fasted); study III IR 850 mg three times daily",
      "(fed); studies IV and V single ER 1000 mg (fasted and fed) and 1500 mg",
      "(fasted) doses as free combination or fixed-dose combination."
    ),
    regions = "Not reported (Boehringer Ingelheim phase I units and the Timmins 2005 study)",
    notes = paste(
      "191 healthy adults (65 percent men, 18-50 years) contributing 7476",
      "plasma and 316 urine metformin measurements; urine only in studies II",
      "and III. Study sizes 16, 16, 16, 72 and 72 (ESM Tables 1-5). Actual",
      "clock times of dosing and sampling were used in the fit."
    )
  )

  ini({
    # ESM Table 7, 'With time-of-day variation' column (Value (RSE)).

    # ---- Disposition ----
    lcl <- log(28.9)
    label("Clearance at the mesor of the 24-hour rhythm, all renal (L/h)") # ESM Table 7 CL = 28.9 L/h (RSE 10%)
    lvc <- log(41.1)
    label("Central volume of distribution V2 (L)") # ESM Table 7 V2 = 41.1 L (RSE 9%)
    lvp <- log(129)
    label("Peripheral volume of distribution V3 (L)") # ESM Table 7 V3 = 129 L (RSE 12%)
    lq <- log(6.01)
    label("Intercompartmental clearance Q (L/h)") # ESM Table 7 Q = 6.01 L/h (RSE 11%)

    # ---- 24-hour rhythm on clearance ----
    # Equation 1: f(t) = AMP * sin(2*pi/24 * (t + TDEL)) + 1. Since
    # sin(x) = cos(x - pi/2), f(t) = 1 + AMP * cos(2*pi/24 * (t - tacro)) with
    # tacro = 6 - TDEL (mod 24) = 6 - 12.3 + 24 = 17.7 h, i.e. 17:42; the
    # main text and Fig 1b quote 17:43, the unrounded TDEL.
    cl_circ_famp <- 0.21
    label("Fractional amplitude of the 24-hour rhythm on clearance (unitless)") # ESM Table 7 AMP = 0.21 (RSE 7%); main text 'amplitude of 21%'
    ltacro <- log(17.7)
    label("Acrophase of the clearance rhythm, h after midnight (h)") # ESM Table 7 TDEL = 12.3 h (RSE 1%); acrophase 6 - 12.3 + 24 = 17.7 h; Results 'acrophase at 17:43 hours'

    # ---- Absorption ----
    lka <- log(0.280)
    label("First-order absorption rate constant, fasted (1/h)") # ESM Table 7 ka = 0.280 1/h (RSE 4%)
    cov_fed_ka <- 0.631
    label("Multiplicative factor on ka when fed (unitless)") # ESM Table 7 Factor_ka_fed = 0.631 (RSE 5%); ESM 2.2 '0.63-fold lower absorption rate constant'
    ld1_timmins2005 <- log(5.12)
    label("ER zero-order release duration, study I (Timmins 2005) (h)") # ESM Table 7 D1_bioequivalence = 5.12 h (RSE 3%)
    ld1_phase1 <- log(1.18)
    label("ER zero-order release duration, studies IV and V, fasted (h)") # ESM Table 7 D1_phase_I = 1.18 h (RSE 6%)
    # ESM Table 7 prints Factor_D1_fed as '5.12 (3%)', an exact copy of the
    # D1_bioequivalence row above it; ESM Section 2.2 states '5.10-fold
    # increased release duration' and quotes every other factor at its table
    # value (1.09, 0.63), so the prose value is used.
    cov_fed_d1 <- 5.10
    label("Multiplicative factor on the studies IV/V ER release duration when fed (unitless)") # ESM 2.2 '5.10-fold increased release duration'; main text '5.1-fold'; ESM Table 7 Factor_D1_fed printed 5.12 (3%)

    # ---- Relative bioavailability ----
    lfdepot <- log(0.191)
    label("Bioavailability, fasted IR tablet at 1000 mg (fraction)") # ESM Table 7 F1 = 0.191 (RSE 19%)
    # Factor_F1_fed is not a row of ESM Table 7; the value is printed in ESM
    # Section 2.2 ('1.91-fold higher bioavailability') and the main text
    # ('1.9-fold higher relative bioavailability').
    cov_fed_fdepot <- 1.91
    label("Multiplicative factor on bioavailability when fed (unitless)") # ESM 2.2 '1.91-fold higher bioavailability'
    cov_form_metformin_er_fdepot <- 1.09
    label("Multiplicative factor on bioavailability for the ER tablet (unitless)") # ESM Table 7 Factor_F1_ER = 1.09 (RSE 3%)
    cov_dose_fdepot <- -0.117
    label("Power exponent of (DOSE/1000) on bioavailability (unitless)") # ESM Table 7 Exponent_F1_dose = -0.117 (RSE 17%); ESM Equation 3

    # ---- Inter-individual variability ----
    # %CV converted as omega^2 = log(1 + CV^2), the Lehr-group convention.
    etalcl ~ 0.3297490 # ESM Table 7 IIV CL = 62.5 %CV (RSE 8%); log(1 + 0.625^2)
    etalvc ~ 0.6040097 # ESM Table 7 IIV V2 = 91 %CV (RSE 11%); log(1 + 0.91^2)
    etalfdepot ~ 0.3362124 # ESM Table 7 IIV F1 = 63.3 %CV (RSE 15%); log(1 + 0.633^2)

    # ---- Residual error ----
    propSd_Cc_timmins2005 <- 0.301
    label("Proportional residual SD, plasma, study I (fraction)") # ESM Table 7 PRV bioequivalence study (plasma) = 30.1% (RSE 9%)
    propSd_Cc_phase1 <- 0.316
    label("Proportional residual SD, plasma, studies II-V (fraction)") # ESM Table 7 PRV phase I trials (plasma) = 31.6% (RSE 2%)
    propSd_Aurine <- 0.55
    label("Proportional residual SD, urine amount (fraction)") # ESM Table 7 PRV phase I trials (urine) = 55% (RSE 11%)
  })

  model({
    # Molecular weight of metformin hydrochloride (g/mol): doses are labelled
    # as the hydrochloride salt and concentrations are reported in umol/L.
    mw_metformin_hcl <- 165.62

    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq)
    ka <- exp(lka) * cov_fed_ka^FED
    tacro <- exp(ltacro)

    # 24-hour rhythm on clearance (Equation 1); tod = wall-clock hours.
    tod <- TCLOCK + t
    fcirc <- 1 + cl_circ_famp * cos(2 * pi / 24 * (tod - tacro))
    clt <- cl * fcirc

    kel <- clt / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(urine) <- kel * central

    # ER doses (rate = -2) release over d1; IR doses are a bolus.
    d1 <- STUDY_TIMMINS2005 * exp(ld1_timmins2005) +
      (1 - STUDY_TIMMINS2005) * exp(ld1_phase1) * cov_fed_d1^FED
    dur(depot) <- d1

    fdepot <- exp(lfdepot + etalfdepot) * cov_fed_fdepot^FED *
      cov_form_metformin_er_fdepot^FORM_METFORMIN_ER * (DOSE / 1000)^cov_dose_fdepot
    f(depot) <- fdepot

    # mg / L -> umol / L and mg -> umol of metformin.
    Cc <- central / vc * 1000 / mw_metformin_hcl
    Aurine <- urine * 1000 / mw_metformin_hcl

    propSd <- propSd_Cc_timmins2005 * STUDY_TIMMINS2005 +
      propSd_Cc_phase1 * (1 - STUDY_TIMMINS2005)

    Cc ~ prop(propSd)
    Aurine ~ prop(propSd_Aurine)
  })
}
