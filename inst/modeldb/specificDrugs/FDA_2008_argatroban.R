FDA_2008_argatroban <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model with a direct-effect",
    "Emax model on activated partial thromboplastin time (aPTT) for",
    "argatroban in healthy adults and seriously ill pediatric patients with",
    "heparin-induced thrombocytopenia, fitted sequentially (PK, then PK/PD)",
    "by the FDA reviewer and reported in the FDA Pharmacometrics Review of",
    "NDA 20-883 S8-014 (2008). Clearance, central and peripheral volumes and",
    "intercompartmental clearance scale linearly with body weight (reference",
    "20 kg); separate typical clearances are estimated for healthy adults and",
    "pediatric patients, and pediatric clearance is reduced by 77% when",
    "serum bilirubin is significantly elevated. Log-normal IIV on CL, Vc, Vp,",
    "Q, E0, Emax and EC50; additive residual error on log concentrations and",
    "proportional residual error on aPTT.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Pharmacometrics Review",
    "(Pediatric Clinical Pharmacology Review, PREA), Argatroban Injection,",
    "NDA 20-883 S8-014, applicant Encysive Pharmaceuticals Inc., submission",
    "date August 16, 2007, addendum to the OCP review of May 2, 2005;",
    "reviewer Rajanikanth Madabushi, team leader Joga Gobburu; review signed",
    "February 13-14, 2008. Reviewer's analysis: PK Model and PD Model",
    "(pp. 8-9), Table 1 (p. 16), Table 3 (p. 21).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020883se8-014_Argatroban_Clinpharm_PREA.pdf .",
    "Drugs@FDA application NDA020883 (original approval June 30, 2000).",
    sep = " "
  )
  vignette <- "FDA_2008_argatroban"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")
  dosing <- c("central")

  compartmentData <- list(
    central = list(
      analyte = "argatroban",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "argatroban",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear scaling (WT / 20) on CL (review p. 9 equations) and, per the",
        "'L/20kg' and 'L/hr/20kg' units of Table 1, on Vc, Vp and Q. The",
        "review states that body weight predicted clearance and the volumes",
        "of distribution in adults and pediatric patients (p. 9)."
      ),
      source_name = "WT"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-participant indicator (1 = healthy adult volunteer, 0 = pediatric patient)",
      units = "(binary)",
      type = "binary",
      reference_category = NULL,
      notes = paste(
        "Selects the healthy-adult (lcl_hv) or pediatric-patient",
        "(lcl_patient) typical clearance of Table 1. In this analysis the",
        "split is simultaneously healthy-vs-ill and adult-vs-pediatric: every",
        "healthy volunteer was an adult (five studies, n = 52) and every",
        "patient was a seriously ill child with HIT (Study 013, n = 15). The",
        "review attributes the lower pediatric clearance to illness and",
        "co-morbidities (p. 4)."
      ),
      source_name = "Adults / Pediatrics (Table 1)"
    ),
    HEPIMP = list(
      description = "Significantly elevated serum bilirubin status (1 = elevated, 0 = not clinically significant)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Review BILStatus (p. 9): 0 = not clinically significant, 1 =",
        "significantly elevated secondary to cardiac complications; the",
        "proposed label text describes it as elevated bilirubin 'secondary to",
        "cardiac complications or hepatic impairment' (p. 2). Four pediatric",
        "patients were coded 1. Enters pediatric clearance as",
        "(1 + cov_hepimp_cl * HEPIMP); the review applies it only in pediatric",
        "patients, so the model gates it by (1 - DIS_HEALTHY). No bilirubin",
        "threshold is printed."
      ),
      source_name = "BILStatus"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Not a predictor of pediatric clearance after adjusting for elevated",
        "bilirubin status (review p. 4); not retained."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 67L,
    n_studies = 6L,
    age_range = "Healthy adults; pediatric patients (age range not printed in the review)",
    weight_range = "Not tabulated; pediatric weights described by the simulation age-weight relationship (review p. 22)",
    disease_state = paste(
      "Healthy adult volunteers (n = 52, five studies) and seriously ill",
      "pediatric patients with heparin-induced thrombocytopenia (HIT/HITTS)",
      "receiving argatroban for prophylaxis or treatment of thrombosis",
      "(Study 013, n = 15 analysed); 4 pediatric patients had significantly",
      "elevated serum bilirubin secondary to cardiac complications"
    ),
    dose_range = paste(
      "Healthy adults: continuous IV infusion 1 to 40 ug/kg/min. Pediatric",
      "patients: continuous IV infusion over a range of doses with",
      "steady-state sampling (Study 013 starting dose 1 ug/kg/min)"
    ),
    regions = "Not stated",
    notes = paste(
      "Pooled healthy-adult PK/PD data (1223 PK and PD observations) and",
      "pediatric data (166 concentrations and 329 aPTT measurements in 15",
      "patients). Of the 16 pediatric patients with PK/PD data, patient 102",
      "(single IV bolus, two samples) was excluded as an outlier. Sequential",
      "analysis: PK model first (log-transformed concentrations), then a",
      "direct Emax model of aPTT. Fitted by the FDA reviewer, not the sponsor."
    )
  )

  ini({
    # PK -- Table 1 (review p. 16); typical values at WT = 20 kg
    lcl_hv <- log(6.29)
    label("Clearance in healthy adults at 20 kg (L/h)") # Table 1 CL Adults 6.29 L/hr/20kg (RSE 3.7%)
    lcl_patient <- log(3.13)
    label("Clearance in pediatric patients at 20 kg, normal bilirubin (L/h)") # Table 1 CL Pediatrics 3.13 L/hr/20kg (RSE 15.6%)
    cov_hepimp_cl <- -0.77
    label("Fractional change in pediatric clearance with elevated bilirubin (unitless)") # Table 1 'Bilirubin Factor' -0.77 (RSE 9.8%); p. 9 CL_Ped equation
    lvc <- log(2.92)
    label("Central volume of distribution at 20 kg (L)") # Table 1 V 2.92 L/20kg (RSE 9.6%)
    lvp <- log(1.57)
    label("Peripheral volume of distribution at 20 kg (L)") # Table 1 Vp 1.57 L/20kg (RSE 8.7%)
    lq <- log(1.0)
    label("Intercompartmental clearance at 20 kg (L/h)") # Table 1 CLic 1.0 L/hr/20kg (RSE 18.5%)

    # PD -- Table 3 (review p. 21); direct Emax on aPTT (p. 9)
    le0 <- log(31.8)
    label("Baseline aPTT E0 (s)") # Table 3 E0 31.8 s (RSE 2.7%)
    lemax <- log(84.4)
    label("Maximal increase in aPTT from baseline (s)") # Table 3 Emax 84.4 s (RSE 13.75%)
    lec50 <- log(959)
    label("Argatroban concentration giving half of Emax (ng/mL)") # Table 3 EC50 959 ng/mL (RSE 22.5%)

    # IIV: the review's %CV is 100*sqrt(omega^2) (p. 22: variance 0.0361 = CV 19%)
    etalcl ~ 0.08833 # Table 1 CL BSV 29.72 %CV -> 0.2972^2
    etalvc ~ 0.17901 # Table 1 V BSV 42.31 %CV -> 0.4231^2
    etalvp ~ 0.03748 # Table 1 Vp BSV 19.36 %CV -> 0.1936^2
    etalq ~ 0.15500 # Table 1 CLic BSV 39.37 %CV -> 0.3937^2
    etale0 ~ 0.04351 # Table 3 E0 BSV 20.86 %CV -> 0.2086^2
    etalemax ~ 0.06381 # Table 3 Emax BSV 25.26 %CV -> 0.2526^2
    etalec50 ~ 0.32206 # Table 3 EC50 BSV 56.75 %CV -> 0.5675^2

    # Residual error
    expSd <- 0.3347
    label("Additive residual SD on log argatroban concentration (unitless)") # Table 1 Residual Error 33.47 %CV (RSE 60.9%); additive on log-transformed data (p. 8)
    propSd_aPTT <- 0.1375
    label("Proportional residual SD on aPTT (fraction)") # Table 3 Residual Error 13.75 %CV (RSE 12.9%); CCV model (p. 9)
  })
  model({
    wtratio <- WT / 20

    # Bilirubin factor applies to pediatric patients only (p. 9 CL_Ped equation)
    lcltv <- lcl_hv * DIS_HEALTHY + lcl_patient * (1 - DIS_HEALTHY)
    bilfactor <- 1 + cov_hepimp_cl * HEPIMP * (1 - DIS_HEALTHY)

    cl <- exp(lcltv + etalcl) * wtratio * bilfactor
    vc <- exp(lvc + etalvc) * wtratio
    vp <- exp(lvp + etalvp) * wtratio
    q <- exp(lq + etalq) * wtratio

    e0 <- exp(le0 + etale0)
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50 + etalec50)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # ug / L = ng/mL
    Cc <- central / vc
    aPTT <- e0 + emax * Cc / (ec50 + Cc)

    Cc ~ lnorm(expSd)
    aPTT ~ prop(propSd_aPTT)
  })
}
