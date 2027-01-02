Radohery_2022_dihydroartemisinin_human <- function() {
  description <- paste(
    "One-compartment population PK model of dihydroartemisinin (DHA, active",
    "metabolite of oral sodium artesunate) with first-order absorption and",
    "absorption lag time in healthy adult volunteers experimentally infected",
    "with Plasmodium falciparum 3D7 (Radohery 2022, Tables 1 and S1). Oral",
    "sodium artesunate doses in mg entering depot are scaled to DHA mass by",
    "the molecular-weight ratio 0.7397 via f(depot). Between-subject",
    "variability on CL/F, ka, and tlag is encoded as log-normal variances",
    "converted from the linear-scale BSV standard deviations in Table S1 via",
    "omega^2 = log(1 + (SD/mean)^2); Vd/F has no random effect. Residual",
    "unexplained variability is not reported in the source and is held at",
    "fixed(0). The companion age-structured PDE pharmacodynamic model is",
    "omitted because required parameters (PMF, initial age distributions, and",
    "residual SDs) are unreported; see vignette Assumptions and deviations."
  )
  reference <- paste(
    "Radohery GFR, Walz A, Gumpp C, Cherkaoui-Rbati MH, Gobeau N, Gower J,",
    "Davenport MP, Rottmann M, McCarthy JS, Mohrle JJ, Rebelo M,",
    "Demarta-Gatsi C, Khoury DS. (2022). Parasite Viability as a Measure of",
    "In Vivo Drug Activity in Preclinical and Early Clinical Antimalarial",
    "Drug Assessment. Antimicrob Agents Chemother 66(7):e00114-22.",
    "doi:10.1128/aac.00114-22."
  )
  vignette <- "Radohery_2022_dihydroartemisinin"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "artesunate",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "dihydroartemisinin",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 5L,
    n_studies = 1L,
    disease_state = paste(
      "Experimentally induced blood-stage Plasmodium falciparum 3D7 malaria",
      "in healthy volunteers (volunteer infection study; data from Watts et al.",
      "2020 and Rebelo et al. 2021)."
    ),
    dose_range = "Single oral dose of 2 mg/kg sodium artesunate administered 8 days post-infection",
    trial_registration = "ACTRN12617001394336",
    sampling = "Whole blood sampled at 0.25, 0.5, 1, 1.5, 2, 2.5, 3, 4, 6, 8, 10, and 12 h post-dose (LOD 10 ng/mL)",
    regions = "Australia",
    notes = paste(
      "Results, Methods, Table 1 footnote, and Figure S4 report n = 5 ART-S",
      "(3D7) volunteers from ACTRN12617001394336 (Watts et al. 2020, PLoS Med",
      "17:e1003203) in whom parasite viability was assessed (Rebelo et al.",
      "2021). Table S1 footnotes note that the one-compartment PK fit pooled",
      "both ART-R and ART-S viability volunteers (n = 10 for the bootstrapped",
      "dose-normalised AUC0-inf average). Baseline age, body weight, and sex",
      "distributions are not tabulated in Radohery 2022. Companion mouse DHA",
      "PK model: modellib('Radohery_2022_dihydroartemisinin_mouse')."
    )
  )

  ini({
    # Structural PK parameters (Table 1 and Table S1; Eq. 2)
    lka <- log(2.29)
    label("Oral absorption rate constant of DHA (1/h)") # Table S1: ka = 2.29 (95% CI 1.17, 3.42) 1/h
    lcl <- log(254.5)
    label("Apparent clearance of DHA, CL/F (L/h)") # Table 1 & Table S1: CL/F = 254.5 (95% CI 144.5, 364.5) L/h
    lvc <- log(165.9)
    label("Apparent volume of distribution of DHA, Vd/F (L)") # Table 1 & Table S1: Vd/F = 165.9 (95% CI 132.7, 199.2) L
    ltlag <- log(0.62)
    label("Absorption lag time of DHA (h)") # Table S1: tlag = 0.62 (95% CI 0.4, 0.83) h

    # Molecular-weight conversion scaling factor from sodium artesunate to DHA
    # (Methods, 'Pharmacokinetic model': D_DHA = 0.7397 * sodium artesunate mass).
    # Override to lfdepot = log(1) if dosing DHA-equivalent mass directly.
    lfdepot <- fixed(log(0.7397))
    label("Molar conversion scaling factor from sodium artesunate dose to DHA (fraction)") # Methods: scaling factor 0.7397 (MW_DHA / MW_artesunate)

    # Between-subject variability (Table S1: linear-scale BSV SD on CL/F, ka,
    # and tlag; no random effect on Vd/F per Methods and Table S1). The random-
    # effect distribution is not stated in the source; converted to log-normal
    # variances via omega^2 = log(1 + (SD / mean)^2).
    etalcl ~ log(1 + (167 / 254.5)^2) # Table S1: BSV SD on CL/F = 167 L/h on 254.5 L/h (CV = 65.6%)
    etalka ~ log(1 + (0.94 / 2.29)^2) # Table S1: BSV SD on ka = 0.94 1/h on 2.29 1/h (CV = 41.0%)
    etaltlag ~ log(1 + (0.33 / 0.62)^2) # Table S1: BSV SD on tlag = 0.33 h on 0.62 h (CV = 53.2%)

    # Residual unexplained variability was not reported in Radohery 2022
    # (Tables 1 and S1; PK LOD = 10 ng/mL in Supplement B).
    propSd <- fixed(0)
    label("Proportional residual SD; not published in source (fraction)") # Not reported in Radohery 2022
  })

  model({
    # Individual PK parameters
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    tlag <- exp(ltlag + etaltlag)
    fdepot <- exp(lfdepot)

    # Elimination rate constant
    kel <- cl / vc

    # One-compartment oral model with absorption lag (Eq. 2)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Molar artesunate-to-DHA dose conversion and absorption lag time
    f(depot) <- fdepot
    alag(depot) <- tlag

    # Whole-blood DHA concentration (mg / L * 1000 = ng/mL = ug/L)
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
