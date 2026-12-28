FDA_2018_sargramostim_final <- function() {
  description <- "One-compartment population PK model with first-order subcutaneous absorption, absorption lag time, linear elimination, and power-function body weight effects on apparent clearance and apparent volume for sargramostim (Leukine) in healthy adults (applicant's final model fitted to Studies 15367 and 309404, FDA BLA 103362/S-5240 Multi-Disciplinary Review)."
  reference <- "U.S. Food and Drug Administration, Center for Drug Evaluation and Research. Leukine (sargramostim) BLA 103362/S-5240 approval package (H-ARS, approved 2018-03-29): Multi-Disciplinary Review and Evaluation, Section 6 Clinical Pharmacology and Section 17 Clinical Pharmacology Appendix (Table 37, p. 115; PDF p. 168). https://www.accessdata.fda.gov/drugsatfda_docs/nda/2018/103362Orig1s5240.pdf"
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
      notes = "Baseline body weight; power-function covariate on CL/F and V/F centered at 76.8 kg: (WT / 76.8)^cov_wt_cl and (WT / 76.8)^cov_wt_vc (Table 37, p. 115). For pediatric bridging simulations (Section 6.2.3, p. 94; Tables 28-29), the applicant replaced the estimated adult exponents with fixed allometric exponents of 0.75 on CL/F (sensitivity 0.5 and 1.0) and 1.0 on V/F.",
      source_name = "WT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 99L,
    n_studies = 2L,
    weight_range = "51-115 kg",
    weight_median = "77 kg (Study 309404: 77 [62-115] kg; Study 15367: 74 [53-108] kg lyophilized, 80 [51-98] kg liquid; model reference weight 76.8 kg)",
    disease_state = "Healthy adults",
    dose_range = "Single SC dose: 6 ug/kg lyophilized (Study 309404, N = 39) and 125 or 250 ug/m^2 lyophilized or liquid (Study 15367, N = 60)",
    n_observations = 2346L,
    notes = "Pooled single-dose intensive SC PK data from healthy adult Studies 309404 (2005, N = 39 males, 599 samples) and 15367 (2011, N = 60 males and females, 1747 samples); Table 26 (p. 93) and Section 17 (pp. 113-115). Age range, sex percentage for Study 15367, and race/ethnicity were not printed in the FDA review. Used in USPI Table 4 and Review Appendix Table 40 / Figures 19, 22, 23; FDA reviewers deemed this pooled model unacceptable overall due to bioanalytical assay validation failures in Study 15367 and based regulatory acceptance on the revised model fitted to Study 309404 alone (FDA_2018_sargramostim_revised)."
  )

  ini({
    # Structural PK parameters at reference weight 76.8 kg (Table 37, p. 115; PDF p. 168)
    lcl <- log(26.6); label("Apparent clearance CL/F at 76.8 kg (L/h)") # Table 37 (p. 115, PDF p. 168): CL/F = 26.6 L/h (RSE 3.84%, bootstrap 26.6 [25.2, 28.8])
    lvc <- log(66.0); label("Apparent central volume of distribution V/F at 76.8 kg (L)") # Table 37 (p. 115, PDF p. 168): V/F = 66.0 L (RSE 3.87%, bootstrap 65.9 [61.8, 72.1])
    lka <- log(0.395); label("First-order SC absorption rate constant Ka (1/h)") # Table 37 (p. 115, PDF p. 168): KA = 0.395 /h (RSE 3.02%, bootstrap 0.395 [0.372, 0.423])
    ltlag <- log(0.083); label("SC absorption lag time ALAG1 (h)") # Table 37 (p. 115, PDF p. 168): ALAG1 = 0.083 h (RSE 10.5%, bootstrap 0.084 [0.067, 0.102])

    # Body weight covariate exponents (Table 37, p. 115; PDF p. 168)
    cov_wt_cl <- 1.11; label("Body weight power exponent on CL/F (unitless)") # Table 37 (p. 115, PDF p. 168): (WT/76.8)^COV, CL/F = 1.11 (RSE 15.4%, bootstrap 1.14 [0.755, 1.50])
    cov_wt_vc <- 1.90; label("Body weight power exponent on V/F (unitless)") # Table 37 (p. 115, PDF p. 168): (WT/76.8)^COV, V/F = 1.90 (RSE 11.2%, bootstrap 1.91 [1.44, 2.43])

    # Inter-individual variability, omega^2 = log(CV^2 + 1) (Table 37, p. 115; PDF p. 168)
    etalcl ~ 0.1010 # Table 37: IIV (CL/F) = 32.6% CV (RSE 14.4%, shrinkage 2.28%); log(0.326^2 + 1) = 0.1010
    etalvc ~ 0.1582 # Table 37: IIV (V/F) = 41.4% CV (RSE 16.3%, shrinkage 23.4%); log(0.414^2 + 1) = 0.1582
    etalka ~ 0.1112 # Table 37: IIV (KA) = 34.3% CV (RSE 14.8%, shrinkage 34.2%); log(0.343^2 + 1) = 0.1112
    etaltlag ~ 0.2402 # Table 37: IIV (ALAG1) = 52.1% CV (RSE 30.4%, shrinkage 29.2%); log(0.521^2 + 1) = 0.2402

    # Residual variability (Table 37, p. 115; PDF p. 168)
    propSd <- 0.272; label("Proportional residual error SD (fraction)") # Table 37 (p. 115, PDF p. 168): sigma1 (proportional) = 27.2% (RSE 12.1%, shrinkage 5.07%)
    addSd <- 0.046; label("Additive residual error SD (ng/mL)") # Table 37 (p. 115, PDF p. 168): sigma2 (additive) = 0.046 ng/mL (RSE 46.5%, shrinkage 5.07%)
  })

  model({
    # Individual PK parameters (Table 37)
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
