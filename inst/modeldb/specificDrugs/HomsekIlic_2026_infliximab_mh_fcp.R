HomsekIlic_2026_infliximab_mh_fcp <- function() {
  description <- paste(
    "Landmark logistic regression for the probability of endoscopic",
    "mucosal healing (SES-CD < 3 in Crohn's disease, Mayo endoscopic",
    "subscore 0-1 in ulcerative colitis; output prob_endorem) in adults with inflammatory bowel",
    "disease on intravenous infliximab, driven by individual infliximab",
    "clearance and faecal calprotectin category (0: < 50, 1: 50-250, 2: > 250 ug/g; entered as a two-level factor against category 0).",
    "Fitted on 73 patients with the predictor available; one of six",
    "multivariable models (Table 6). Coefficients digitised from Figure 2a (not printed",
    "in the paper). Clearance comes from the embedded two-compartment PK",
    "model (HomsekIlic_2026_infliximab). Bernoulli likelihood in the",
    "source; no between-subject variability on the logit."
  )
  reference <- paste(
    "Homsek Ilic A, Jovanovic M, Markovic S, Vezmar Kovacevic S,",
    "Knezevic Ivanovski T, Svorcan P, Savic R, Vucicevic K.",
    "Connecting the Dots Between Pharmacokinetics, Inflammatory Biomarkers,",
    "and Mucosal Healing in Patients on Infliximab with Inflammatory Bowel",
    "Disease. Pharmaceutics. 2026;18(9):1146.",
    "doi:10.3390/pharmaceutics18091146.",
    "PK from Table 1 and Supplementary File S1; logistic coefficients",
    "digitised by the maintainers from Figure 2a; categories from Table 6.",
    sep = " "
  )
  vignette <- "HomsekIlic_2026_infliximab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    SCORE_CALPRO = list(
      description = "Faecal calprotectin",
      units = "ug/g",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Measured closest to the mucosal-healing assessment (Table 3);",
        "1 ug/g = 1 mg/kg stool, the register unit.",
        "Enters only through the Table 6 categories: < 50 (category 0,",
        "reference), 50-250 (category 1) and > 250 ug/g (category 2), coded",
        "as a factor (Table 6 reports one p-value per non-reference",
        "category). A value of exactly 50 is assigned to category 1 and",
        "exactly 250 to category 1 (the printed bounds are inclusive",
        "reading 50-250)."
      ),
      source_name = "FCP"
    )
  )

  compartmentData <- list(
    central = list(analyte = "infliximab", units = "mg", specimen = "serum", verified = FALSE),
    peripheral1 = list(analyte = "infliximab", units = "mg", specimen = "serum", verified = FALSE)
  )

  population <- list(
    species = "human",
    n_subjects = 73L,
    n_studies = 1L,
    age_range = "Adults; median 36.5 years (IQR 27.0-45.0) in the 248-patient outcome cohort",
    weight_range = "Mean 73.5 kg (SD 12.8) in the 248-patient outcome cohort",
    sex_female_pct = 41.5,
    race_ethnicity = "Not reported (single centre in Belgrade, Serbia)",
    disease_state = "Inflammatory bowel disease (58.5% Crohn's disease, 41.5% ulcerative colitis) on infliximab with an endoscopic assessment",
    dose_range = "5-10 mg/kg IV infusion (median 400 mg), every 4, 6 or 8 weeks in maintenance",
    regions = "Serbia",
    notes = paste(
      "Outcome cohort of 248 patients with an endoscopic assessment",
      "(Tables 2-4; 171 achieved mucosal healing); this model used the",
      "73 with the predictor recorded (complete-case). Endoscopy was",
      "mostly at week 52 (IQR 52-82 weeks). Table 6 AIC 79.518, p = Category 1: 0.0866, Category 2: 0.1127."
    )
  )

  ini({
    # ---- PK (identical to HomsekIlic_2026_infliximab) ----
    lcl <- log(0.422); label("Clearance (L/day)") # Table 1 CL = 0.422 L/day (RSE 1.9%)
    lvc <- log(2.86); label("Central volume of distribution (L)") # Table 1 Vc = 2.86 L (RSE 3.4%)
    lq <- log(1.92); label("Intercompartmental clearance (L/day)") # Table 1 Q = 1.92 L/day (RSE 3.3%)
    lvp <- log(4.58); label("Peripheral volume of distribution (L)") # Table 1 Vp = 4.58 L (RSE 1%)
    etalcl ~ 0.055225 # Table 1 IIVCL 23.5% approximate CV; 0.235^2
    etalvc ~ 0.075076 # Table 1 IIVVc 27.4% approximate CV; 0.274^2
    propSd <- 0.593; label("Proportional residual error (fraction)") # Table 1 proportional residual error 0.593 (RSE 2.6%)

    # ---- Landmark logistic model of mucosal healing (Table 6) ----
    logit_ref <- 4.76; label("Logit of the probability of mucosal healing at CL = 0 for faecal calprotectin < 50 ug/g (unitless)") # Digitised from Figure 2a, category 0 curve; intercept not printed
    cov_cl_logit <- -6.62; label("Log-odds of mucosal healing per 1 L/day increase in individual infliximab clearance (unitless)") # Digitised from Figure 2a, slope shared by the three category curves; not printed
    cov_calpro_50to250_logit <- -1.27; label("Log-odds shift for faecal calprotectin 50-250 ug/g vs < 50 ug/g (unitless)") # Digitised from Figure 2a, category 1 vs 0; Table 6 p = 0.0866
    cov_calpro_gt250_logit <- -1.15; label("Log-odds shift for faecal calprotectin > 250 ug/g vs < 50 ug/g (unitless)") # Digitised from Figure 2a, category 2 vs 0; Table 6 p = 0.1127

    # The source maximises a Bernoulli likelihood on a 0/1 outcome; this
    # placeholder residual only lets nlmixr2 accept the model for simulation.
    addSd_prob_endorem <- fixed(0.001); label("Placeholder additive residual SD on prob_endorem; not from the source (unitless)")
  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = ug/mL
    Cc <- central / vc

    Cc ~ prop(propSd)

    # Individual (post hoc) clearance in L/day enters the logit linearly.
    calpro_50to250 <- 0
    calpro_gt250 <- 0
    if (SCORE_CALPRO >= 50) calpro_50to250 <- 1
    if (SCORE_CALPRO > 250) {
      calpro_50to250 <- 0
      calpro_gt250 <- 1
    }
    logit_mh <- logit_ref + cov_cl_logit * cl +
      cov_calpro_50to250_logit * calpro_50to250 +
      cov_calpro_gt250_logit * calpro_gt250
    prob_endorem <- expit(logit_mh)
    prob_endorem ~ add(addSd_prob_endorem)
  })
}
