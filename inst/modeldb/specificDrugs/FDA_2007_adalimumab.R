FDA_2007_adalimumab <- function() {
  description <- "One-compartment population PK model with first-order subcutaneous absorption and a linear body-weight effect on apparent volume, linked to an indirect-response model of the Crohn's Disease Activity Index (CDAI) in which adalimumab inhibits the CDAI production rate (Imax fixed to 1) with a log baseline C-reactive protein effect on IC50, for adalimumab in adults with moderately to severely active Crohn's disease (sponsor analysis of study M02-403, FDA 2007 clinical pharmacology review)"
  reference <- "U.S. Food and Drug Administration, Center for Drug Evaluation and Research. Humira (adalimumab) BLA 125057/S-0089 approval package (Crohn's disease, approved 2007-02-27): Clinical Pharmacology and Biopharmaceutics Review, Pharmacometrics Review (Humira PM review, pp. 83-99). https://www.accessdata.fda.gov/drugsatfda_docs/bla/2007/125057_S0089.pdf"
  vignette <- "FDA_2007_adalimumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- "depot"

  # The CDAI turnover state is the efficacy endpoint. It is not a registered
  # canonical compartment; declared here as in Zhang_2023_brazikumab_crp.R.
  paper_specific_compartments <- c("cdai")

  compartmentData <- list(
    depot = list(analyte = "adalimumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "adalimumab", units = "mg", specimen = "serum", verified = TRUE),
    cdai = list(
      analyte = "Crohn's Disease Activity Index",
      units = "(score)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear additive effect on V/F: V/F = 9.39 + 0.126 * (WT - 72) L (Humira PM review Table 1, p. 87). Baseline value, time-fixed per subject. Simulation distribution in the review: log(WT) normal with mean 4.295 and SD 0.233 (Table 3, p. 90).",
      source_name = "WT"
    ),
    CRP = list(
      description = "Baseline C-reactive protein, standard assay",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Carried in the source unit mg/dL (not the register's mg/L). Enters IC50 additively on the natural-log scale: IC50 = 45.6 - 5.74 * (ln CRP + 3.82) ug/mL (Humira PM review Table 2, p. 88). The review prints no unit beside 'Ln CRP'; mg/dL is the unit used for CRP throughout the BLA, and the simulation distribution of log baseline CRP (Table 3, p. 90: mean -0.278, SD 1.418) gives an arithmetic mean of exp(-0.278 + 1.418^2 / 2) = 2.07, matching the stated M02-403 adalimumab-arm baseline mean CRP of 2.0 mg/dL (medical review, PDF p. 126). Baseline value, time-fixed per subject.",
      source_name = "CRP"
    ),
    SCORE_CDAI = list(
      description = "Baseline Crohn's Disease Activity Index score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Observed baseline CDAI (BL_CDAI in the review). Sets the initial value of the CDAI state and scales its production rate, so the model predicts CDAI(t) = R(t) * BL_CDAI with R(0) = 1 (Humira PM review Equations 1-2, p. 86). Simulation distribution: log(BL_CDAI) normal with mean 5.683 and SD 0.184 (Table 3, p. 90).",
      source_name = "BL_CDAI"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 211L,
    n_studies = 1L,
    age_range = "18-74 years (all adalimumab arms of M02-403)",
    age_median = "38 years",
    weight_range = "41-126 kg",
    weight_median = "about 73 kg (geometric mean exp(4.295) = 73.3 kg)",
    sex_female_pct = 56,
    race_ethnicity = c(White = 88, Black = 5, Hispanic = 3, Asian = 1, Other = 2),
    disease_state = "Moderately to severely active Crohn's disease, infliximab-naive (CLASSIC I induction study M02-403)",
    dose_range = "Adalimumab SC induction 40/20 mg, 80/40 mg or 160/80 mg at weeks 0/2",
    regions = "Multicentre (North America and Europe)",
    crp_baseline = "geometric mean exp(-0.278) = 0.76 mg/dL; arithmetic mean 2.0 mg/dL in the adalimumab arms",
    cdai_baseline = "geometric mean exp(5.683) = 294",
    notes = "Population PK fit to the 211 adalimumab-treated subjects of M02-403 (299 randomized; Humira PM review p. 84); PK sampling mainly at trough. The PK/PD fit used the individual post-hoc CL/F and V/F with the population Ka fixed (p. 86). Demographics from the medical review Table 3 (Study M02-403, all adalimumab arms, N = 225 randomized; PDF p. 96). Covariate distributions from Humira PM review Table 3 (p. 90)."
  )

  ini({
    # ---- PK (Humira PM review Table 1, p. 87) ----
    lka <- fixed(log(0.648)); label("First-order SC absorption rate constant Ka (1/day)") # Table 1 Ka = 0.648 1/day, fixed (from the RA population PK analysis, p. 87)
    lcl <- log(12.7 * 24 / 1000); label("Apparent clearance CL/F (L/day)") # Table 1 CL/F = 12.7 mL/h (= 0.3048 L/day)
    lvc <- log(9.39); label("Apparent volume V/F for a 72 kg subject (L)") # Table 1 V/F intercept = 9.39 L
    cov_wt_vc <- 0.126; label("Linear change in V/F per kg of body weight from 72 kg (L/kg)") # Table 1 V/F row '+ 0.126 * (WT - 72)'

    etalcl ~ 0.227 # Table 1 'Intersubject variance (omega^2 for eta) for CL/F' = 0.227
    etalvc ~ 0.123 # Table 1 'Intersubject variance (omega^2 for eta) for V/F' = 0.123

    # ---- PD: indirect response on CDAI (Humira PM review Table 2, p. 88) ----
    lkin <- log(0.175); label("CDAI production rate constant Kin, equal to Kout (1/day)") # Table 2 Kin = 0.175 1/day; Kout = Kin per p. 86
    lic50 <- log(45.6); label("IC50 at ln CRP = -3.82, CRP in mg/dL (ug/mL)") # Table 2 IC50 intercept = 45.6 ug/mL
    cov_crp_ic50 <- -5.74; label("Linear change in IC50 per unit of (ln CRP + 3.82), CRP in mg/dL (ug/mL)") # Table 2 IC50 row '-5.74 * (Ln CRP + 3.82)'
    limax <- fixed(log(1)); label("Maximum fractional inhibition of CDAI production Imax (fraction)") # Table 2 Imax = 1, fixed

    etalic50 ~ 2.29 # Table 2 'Intersubject variance (omega^2 for eta) for IC50' = 2.29

    # ---- Residual error: forms stated, magnitudes not reported ----
    propSd <- fixed(0); label("Proportional residual error on adalimumab concentration; magnitude not reported (fraction)") # p. 87: 'a proportional residual error term'; no estimate printed
    addSd_cdai <- fixed(0); label("Additive residual error on CDAI; magnitude not reported (unitless)") # p. 88: 'an additive residual error term'; no estimate printed
  })

  model({
    # Individual PK parameters; V/F is linear in body weight (Table 1)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- (exp(lvc) + cov_wt_vc * (WT - 72)) * exp(etalvc)
    kel <- cl / vc

    # Individual PD parameters; IC50 is linear in ln CRP (Table 2)
    kin <- exp(lkin)
    kout <- kin
    imax <- exp(limax)
    ic50 <- (exp(lic50) + cov_crp_ic50 * (log(CRP) + 3.82)) * exp(etalic50)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc

    # Equation 1 (p. 86) is written for R = CDAI / BL_CDAI with R(0) = 1;
    # multiplying through by BL_CDAI gives the same model on the CDAI scale
    # (Equation 2).
    inh <- imax * Cc / (ic50 + Cc)
    d/dt(cdai) <- kin * SCORE_CDAI * (1 - inh) - kout * cdai
    cdai(0) <- SCORE_CDAI

    Cc ~ prop(propSd)
    cdai ~ add(addSd_cdai)
  })
}
