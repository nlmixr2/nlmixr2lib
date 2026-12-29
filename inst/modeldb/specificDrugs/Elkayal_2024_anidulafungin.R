Elkayal_2024_anidulafungin <- function() {
  description <- "Two-compartment population PK model for intravenous anidulafungin in critically ill adults with invasive candidiasis in the intensive care unit, with power covariate effects of baseline bodyweight on clearance and serum albumin on central volume of distribution."
  reference <- "Elkayal O, Mertens B, Van Daele R, Lagrou K, Wauters J, Spriet I, Dreesen E. Anidulafungin exposure and population pharmacokinetics in critically ill patients with invasive candidiasis. PAGE 32 (2024) Abstr 10784 [www.page-meeting.org/?abstract=10784]."
  vignette <- "Elkayal_2024_anidulafungin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "anidulafungin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "anidulafungin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline bodyweight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline bodyweight at ICU admission (median 66 kg, range 50-134 kg; Poster Table 1). Enters CL via power model (WT / 66)^cov_wt_cl; typical 66 kg patient stated in Abstract Results and verified against Poster Figure 2.",
      source_name = "Bodyweight"
    ),
    ALB = list(
      description = "Serum albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Evaluated as a time-varying covariate in stepwise covariate modelling (Abstract Methods); baseline cohort median 29.3 g/L (range 20.2-39.1 g/L; Poster Table 1). Enters Vc via power model (ALB / 29.3)^cov_alb_vc; reference centering at 29.3 g/L is not printed explicitly in Poster Table 3 but equals the cohort median and reproduces Poster Figure 2 PTA contours.",
      source_name = "Serum albumin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    n_observations = 188L,
    n_occasions = 26L,
    age_range = "adult (numeric range not reported)",
    weight_range = "50-134 kg",
    weight_median = "66 kg",
    sex_female_pct = 65,
    disease_state = "Critically ill ICU adults with invasive candidiasis (55% candidemia; Candida albicans 40%, C. albicans + C. glabrata 35%, C. glabrata 5%, C. tropicalis 5%, C. albicans + C. glabrata + C. tropicalis 5%, Saccharomyces cerevisiae 5%, no culture results 5%)",
    dose_range = "200 mg IV loading dose on day 1, followed by 100 mg IV q24h from day 2",
    regions = "Belgium (UZ Leuven Medical Intensive Care Unit; NCT04045366)",
    apache_ii_median = "22 (range 11-34)",
    sofa_median = "10 (range 1-23)",
    albumin_median = "29.3 g/L (range 20.2-39.1 g/L)",
    creatinine_median = "1.32 mg/dL (range 0.39-3.27 mg/dL)",
    egfr_ckdepi_median = "52 mL/min/1.73 m^2 (range 13-114 mL/min/1.73 m^2)",
    crp_median = "67.1 mg/L (range 6.6-267.0 mg/L)",
    mortality_28d_pct = 10,
    mortality_6m_pct = 50,
    notes = paste(
      "Baseline demographics and clinical characteristics from Poster Table 1 (n = 20 critically ill ICU adults; 188 total anidulafungin plasma concentrations, median 8 [range 3-17] per patient, across 26 rich sampling occasions on early [day 2 +/- 1] and/or late [day 5 +/- 1] treatment days; NCT04045366).",
      "Other covariates screened in two-way stepwise covariate modelling (alpha_fwd = 0.010, alpha_bwd = 0.001) and not retained: sex, baseline lean body mass, and time-varying SOFA score, serum creatinine, eGFR (CKD-EPI), AST, and ALT.",
      "Inter-occasion variability (early vs late day) is mentioned in Abstract Methods as quantified during model development, but no IOV parameter or estimate appears in Abstract Results or Poster Table 3."
    )
  )

  ini({
    # Structural PK parameters (Poster Table 3, Final model estimates; typical 66 kg, 29.3 g/L albumin patient)
    lcl <- log(0.98);  label("Typical clearance for a 66 kg patient (L/h)")                                # Poster Table 3 Final model: CL = 0.98 L/h (5.2% RSE; bootstrap 0.97 [0.80-1.12])
    lvc <- log(5.81);  label("Typical central volume of distribution at 29.3 g/L serum albumin (L)")       # Poster Table 3 Final model: Vc = 5.81 L (23.1% RSE; bootstrap 6.72 [3.02-19.29]; abstract: 5.85 L)
    lq  <- log(20.90); label("Inter-compartmental clearance (L/h)")                                        # Poster Table 3 Final model: Q = 20.90 L/h (19.9% RSE; bootstrap 19.76 [7.87-29.88]; abstract: 20.9 L/h)
    lvp <- log(27.60); label("Peripheral volume of distribution (L)")                                      # Poster Table 3 Final model: Vp = 27.60 L (12.5% RSE; bootstrap 26.67 [14.93-34.51]; abstract: 27.9 L)

    # Covariate effects (Poster Table 3, Final model estimates)
    cov_wt_cl  <-  1.34; label("Power exponent of baseline bodyweight on CL (unitless)")                     # Poster Table 3 Final model: Bodyweight on CL = 1.34 (26.6% RSE; bootstrap 1.33 [0.06-1.95])
    cov_alb_vc <- -5.32; label("Power exponent of serum albumin on Vc (unitless)")                           # Poster Table 3 Final model: Serum albumin on Vc = -5.32 (21.8% RSE; bootstrap -5.09 [-7.78 to -1.50])

    # Inter-individual variability (Poster Table 3, Final model estimates; omega^2 = log(1 + CV^2))
    # IIV on Q was not included in Table 3; IOV is not reported in Abstract Results or Poster Table 3.
    etalcl ~ log(1 + 0.354^2)  # Poster Table 3 Final model: IIV on CL = 35.4% CV (11.6% RSE, 7% shrinkage)
    etalvc ~ log(1 + 2.207^2)  # Poster Table 3 Final model: IIV on Vc = 220.7% CV (32.2% RSE, 22% shrinkage; abstract: 223.4% CV)
    etalvp ~ log(1 + 0.534^2)  # Poster Table 3 Final model: IIV on Vp = 53.4% CV (23.5% RSE, 16% shrinkage; abstract: 54.7% CV)

    # Residual unexplained variability (Poster Table 3, Final model estimates)
    propSd <- 0.198; label("Proportional residual error SD (fraction)")                                    # Poster Table 3 Final model: Proportional error = 19.8% CV (10.7% RSE, 11% shrinkage; abstract: 19.7% CV)
  })

  model({
    # Individual PK parameters
    cl <- exp(lcl + etalcl) * (WT / 66)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (ALB / 29.3)^cov_alb_vc
    q  <- exp(lq)
    vp <- exp(lvp + etalvp)

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment IV linear PK ODE system
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                  k12 * central - k21 * peripheral1

    # Observation: total anidulafungin plasma concentration (mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
