HomsekIlic_2026_infliximab_mh_leu <- function() {
  description <- paste(
    "Landmark logistic regression for the probability of endoscopic",
    "mucosal healing (SES-CD < 3 in Crohn's disease, Mayo endoscopic",
    "subscore 0-1 in ulcerative colitis; output prob_endorem) in adults with inflammatory bowel",
    "disease on intravenous infliximab, driven by individual infliximab",
    "clearance and leukocyte count category (1: < 4.5, 2: 4.5-11, 3: > 11 x 10^9/L; entered as a linear category score).",
    "Fitted on 139 patients with the predictor available; one of six",
    "multivariable models (Table 6). Coefficients digitised from Figure 2c (not printed",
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
    "digitised by the maintainers from Figure 2c; categories from Table 6.",
    sep = " "
  )
  vignette <- "HomsekIlic_2026_infliximab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WBC = list(
      description = "Leukocyte (white blood cell) count",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Measured closest to the mucosal-healing assessment (Table 3, LEU).",
        "Enters only through the Table 6 category score: 1 (< 4.5),",
        "2 (4.5-11), 3 (> 11 x 10^9/L). Table 6 prints one p-value for the",
        "variable and the Figure 2c logit offsets are equally spaced, so the",
        "score enters linearly. 4.5 is assigned to category 2 and 11 stays",
        "in category 2."
      ),
      source_name = "LEU"
    )
  )

  compartmentData <- list(
    central = list(analyte = "infliximab", units = "mg", specimen = "serum", verified = FALSE),
    peripheral1 = list(analyte = "infliximab", units = "mg", specimen = "serum", verified = FALSE)
  )

  population <- list(
    species = "human",
    n_subjects = 139L,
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
      "139 with the predictor recorded (complete-case). Endoscopy was",
      "mostly at week 52 (IQR 52-82 weeks). Table 6 AIC 147.5, p = 0.0672."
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
    logit_ref <- 6.12; label("Logit of the probability of mucosal healing at CL = 0 for leukocyte category 1 (< 4.5 x 10^9/L) (unitless)") # Digitised from Figure 2c; intercept not printed
    cov_cl_logit <- -9.22; label("Log-odds of mucosal healing per 1 L/day increase in individual infliximab clearance (unitless)") # Digitised from Figure 2c, slope shared by the three category curves; not printed
    cov_wbc_logit <- -1.13; label("Log-odds shift per one-step increase in leukocyte category score (unitless)") # Digitised from Figure 2c, equal spacing of categories 1-3; Table 6 p = 0.0672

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
    wbc_cat <- 1
    if (WBC >= 4.5) wbc_cat <- 2
    if (WBC > 11) wbc_cat <- 3
    logit_mh <- logit_ref + cov_cl_logit * cl + cov_wbc_logit * (wbc_cat - 1)
    prob_endorem <- expit(logit_mh)
    prob_endorem ~ add(addSd_prob_endorem)
  })
}
