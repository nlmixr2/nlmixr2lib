FDA_2018_sargramostim_revised <- function() {
  description <- "One-compartment population PK model with first-order subcutaneous absorption, absorption lag time, linear elimination, and power-function body weight effects on apparent clearance and apparent volume for sargramostim (Leukine) in healthy adult males (applicant's FDA-requested revised model fitted to Study 309404 alone, FDA BLA 103362/S-5240 Multi-Disciplinary Review)."
  reference <- "U.S. Food and Drug Administration, Center for Drug Evaluation and Research. Leukine (sargramostim) BLA 103362/S-5240 approval package (H-ARS, approved 2018-03-29): Multi-Disciplinary Review and Evaluation, Section 6 Clinical Pharmacology and Section 17 Clinical Pharmacology Appendix (Table 39, p. 117; PDF p. 170). https://www.accessdata.fda.gov/drugsatfda_docs/nda/2018/103362Orig1s5240.pdf"
  vignette <- "FDA_2018_sargramostim"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "sargramostim",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "sargramostim",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline body weight; power-function covariate on CL/F and V/F centered at 76.8 kg: (WT / 76.8)^cov_wt_cl and (WT / 76.8)^cov_wt_vc (Table 39, p. 117). For pediatric bridging simulations (Section 6.2.3, p. 94; Figure 14), the applicant replaced the estimated adult exponents with fixed allometric exponents of 0.75 on CL/F and 1.0 on V/F.",
      source_name = "WT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 1L,
    weight_range = "62-115 kg",
    weight_median = "77 kg (model reference weight 76.8 kg retained from pooled dataset)",
    sex_female_pct = 0,
    disease_state = "Healthy adult males",
    dose_range = "Single SC dose of 6 ug/kg lyophilized sargramostim (Study 309404; USPI Table 4 states 6.5 ug/kg)",
    n_observations = 599L,
    notes = "Single-dose intensive SC PK data from healthy adult male Study 309404 (2005, N = 39, 599 samples); Table 26 (p. 93) and Table 39 (p. 117). Age range and race/ethnicity were not printed in the FDA review. Re-estimated by the applicant upon FDA request after excluding Study 15367 due to bioanalytical assay validation failures; accepted by FDA as the primary basis for H-ARS human dose selection (Executive Summary, p. 81; Section 6.2.2-6.2.3, pp. 90-95)."
  )

  ini({
    # Structural PK parameters at reference weight 76.8 kg (Table 39, col 3, p. 117; PDF p. 170)
    lcl <- log(22.0); label("Apparent clearance CL/F at 76.8 kg (L/h)") # Table 39 col 3 (p. 117, PDF p. 170): CL/F = 22.0 L/h
    lvc <- log(64.3); label("Apparent central volume of distribution V/F at 76.8 kg (L)") # Table 39 col 3 (p. 117, PDF p. 170): V/F = 64.3 L
    lka <- log(0.322); label("First-order SC absorption rate constant Ka (1/h)") # Table 39 col 3 (p. 117, PDF p. 170): KA = 0.322 /h
    ltlag <- log(0.088); label("SC absorption lag time ALAG1 (h)") # Table 39 col 3 (p. 117, PDF p. 170): ALAG1 = 0.088 h

    # Body weight covariate exponents (Table 39, col 3, p. 117; PDF p. 170)
    cov_wt_cl <- 0.597; label("Body weight power exponent on CL/F (unitless)") # Table 39 col 3 (p. 117, PDF p. 170): (WT/76.8)^COV, CL/F = 0.597
    cov_wt_vc <- 1.77; label("Body weight power exponent on V/F (unitless)") # Table 39 col 3 (p. 117, PDF p. 170): (WT/76.8)^COV, V/F = 1.77

    # Inter-individual variability, omega^2 = log(CV^2 + 1) (Table 39, col 3, p. 117; PDF p. 170)
    etalcl ~ 0.0689 # Table 39 col 3: IIV (CL/F) = 26.7% CV; log(0.267^2 + 1) = 0.0689
    etalvc ~ 0.1512 # Table 39 col 3: IIV (V/F) = 40.4% CV; log(0.404^2 + 1) = 0.1512
    etalka ~ 0.0895 # Table 39 col 3: IIV (KA) = 30.6% CV; log(0.306^2 + 1) = 0.0895
    etaltlag ~ 0.0744 # Table 39 col 3: IIV (ALAG1) = 27.8% CV; log(0.278^2 + 1) = 0.0744

    # Residual variability (Table 39, col 3, p. 117; PDF p. 170)
    propSd <- 0.188; label("Proportional residual error SD (fraction)") # Table 39 col 3 (p. 117, PDF p. 170): sigma1 (proportional) = 18.8%
    addSd <- 0.201; label("Additive residual error SD (ng/mL)") # Table 39 col 3 (p. 117, PDF p. 170): sigma2 (additive) = 0.201 ng/mL
  })

  model({
    # Individual PK parameters (Table 39, col 3)
    cl <- exp(lcl + etalcl) * (WT / 76.8)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 76.8)^cov_wt_vc
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag)

    # Elimination micro-constant
    kel <- cl / vc

    # One-compartment ODE with first-order SC absorption and lag time
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Absorption lag time into depot
    alag(depot) <- tlag

    # Serum sargramostim concentration (ug / L = ng/mL) and combined residual error
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
