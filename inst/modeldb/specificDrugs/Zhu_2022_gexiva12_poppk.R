Zhu_2022_gexiva12_poppk <- function() {
  description <- paste(
    "Preclinical (rat + dog) with allometric human projection.",
    "One-compartment intramuscular population PK model with first-order absorption,",
    "linear elimination, body-weight power scaling on apparent clearance (CL/F) and",
    "apparent central volume (V/F) referenced to 5 kg, exponential inter-individual",
    "variability on Ka, CL/F, and V/F, and log-additive residual error for",
    "alphaO-conotoxin GeXIVA[1,2] (Zhu 2022). Fit to pooled Sprague-Dawley rat and",
    "beagle dog IM profiles in Phoenix NLME and used to project 70 kg human PK and",
    "efficacious doses.",
    sep = " "
  )
  reference <- paste(
    "Zhu X, Yuan M, Wang H, Zhangsun D, Yu G, Che J, Luo S.",
    "Novel alphaO-conotoxin GeXIVA[1,2] Nonaddictive Analgesic with",
    "Pharmacokinetic Modelling-Based Mechanistic Assessment.",
    "Pharmaceutics. 2022;14(9):1789.",
    "doi:10.3390/pharmaceutics14091789.",
    "Companion rat PK-PD model: modellib('Zhu_2022_gexiva12_rat_pkpd').",
    sep = " "
  )
  vignette <- "Zhu_2022_gexiva12"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on CL/F and V/F referenced to 5 kg:",
        "CL = CLtv * (WT / 5)^0.52 and V = Vtv * (WT / 5)^1.10",
        "(Zhu 2022 Section 3.3.1 and Table 4). Fitted across Sprague-Dawley rats",
        "(0.24-0.26 kg) and beagle dogs (8-12 kg) and extrapolated to 70 kg humans."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "GeXIVA[1,2]",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "GeXIVA[1,2]",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley) + dog (beagle)",
    n_subjects = 24L,
    n_studies = 2L,
    weight_range = "rats 0.24-0.26 kg (typical 0.25 kg); beagle dogs 8-12 kg (typical 10 kg); projected to 70 kg healthy humans",
    sex_female_pct = 50,
    disease_state = "healthy experimental animals (preclinical PK); human projection in healthy 70 kg adults",
    dose_range = "rats: 0.22, 0.44, 0.88 mg/kg single IM; beagle dogs: 0.035, 0.07, 0.14, 0.28 mg/kg single IM (4-period crossover); human projection: 11.92 and 30.85 ug/kg single IM",
    regions = "China (Beijing Institute of Pharmacology and Toxicology)",
    notes = paste(
      "Demographics and sampling schemes from Zhu 2022 Sections 2.2, 2.3 and Table 1.",
      "PopPK estimation used IM plasma concentration-time profiles from 18 Sprague-Dawley",
      "rats (3 IM groups of 3 M + 3 F each; 6 additional rats received 0.44 mg/kg IV for",
      "NCA/bioavailability only) and 6 beagle dogs (3 M + 3 F across 4 IM crossover periods",
      "with >= 1-week washout; 1 female omitted in the 0.28 mg/kg period, giving 23 dog IM",
      "profiles and 41 total IM profiles). Plasma GeXIVA[1,2] assayed by sandwich ELISA.",
      "Model fit in Phoenix NLME (FOCE ELS)."
    )
  )

  ini({
    # Structural PK parameters at the 5 kg reference weight (Zhu 2022 Table 4)
    lka <- log(7.55); label("First-order intramuscular absorption rate constant Ka (1/h)") # Table 4, 'Katv' = 7.55 1/h (SE 0.48, RSE 6.35%, bootstrap median 7.54)
    lvc <- log(15.87); label("Apparent central volume of distribution V/F at 5 kg (L)") # Table 4, 'Vtv' = 15.87 L (SE 1.30, RSE 8.22%, bootstrap median 15.80)
    lcl <- log(113.71); label("Apparent clearance CL/F at 5 kg (L/h)") # Table 4, 'CLtv' = 113.71 L/h (SE 5.01, RSE 4.40%, bootstrap median 113.48)

    # Allometric body-weight exponents referenced to 5 kg (Zhu 2022 Section 3.3.1 & Table 4)
    cov_wt_cl <- 0.52; label("Power exponent of body weight on CL/F (unitless)") # Table 4, 'dCLdwt' = 0.52 (SE 0.02, RSE 3.75%, bootstrap 95% CI 0.48-0.56)
    cov_wt_vc <- 1.10; label("Power exponent of body weight on V/F (unitless)") # Table 4, 'dVdwt' = 1.10 (SE 0.05, RSE 4.50%, bootstrap 95% CI 1.01-1.21; Discussion prose prints 1.00 by typo, refuted by Section 3.3.1 70 kg human Vz/F = 4244 mL/kg)

    # Exponential inter-individual variability variances (Zhu 2022 Table 4)
    etalka ~ 0.10 # Table 4, 'omega^2 Ka' = 0.10 (SE 0.05, RSE 47.46%, shrinkage 0.25)
    etalvc ~ 0.04 # Table 4, 'omega^2 V' = 0.04 (SE 0.02, RSE 36.00%, shrinkage 0.25)
    etalcl ~ 0.04 # Table 4, 'omega^2 Cl' = 0.04 (SE 0.01, RSE 18.26%, shrinkage 0.04)

    # Log-additive residual error: Cobs = Cpred * exp(eps), eps ~ N(0, sigma^2) (Section 2.6.1 & Table 4)
    expSd <- 0.16; label("Log-additive residual error SD on plasma concentration (unitless)") # Table 4, 'sigma' = 0.16 (SE 0.01, RSE 8.23%, bootstrap median 0.16, 95% CI 0.13-0.18)
  })

  model({
    # Individual PK parameters (Zhu 2022 Section 3.3.1)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 5)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 5)^cov_wt_vc

    kel <- cl / vc

    # One-compartment IM absorption model; dose in ug and vc in L give Cc in ug/L = ng/mL
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
