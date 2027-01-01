Conner_2020_M616_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Two-compartment full target-mediated drug disposition (TMDD)",
    "model with explicit reversible drug-target binding for M616, a rat IgG2a surrogate",
    "anti-mouse IL-36R monoclonal antibody antagonist, after single intravenous bolus",
    "dosing (0.04, 0.4, and 4 mg/kg) in female C57BL/6 mice (Conner 2020).",
    "Deterministic typical-value fit (no IIV or residual error reported)."
  )
  reference <- paste(
    "Conner KP, Pastuskovas CV, Soto M, Thomas VA, Wagner M, Rock DA.",
    "Preclinical characterization of the ADME properties of a surrogate anti-IL-36R",
    "monoclonal antibody antagonist in mouse serum and tissues.",
    "MAbs. 2020;12(1):1746520. doi:10.1080/19420862.2020.1746520"
  )
  vignette <- "Conner_2020_M616_mouse"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/L")

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "M616 (free)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "M616",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    target = list(
      analyte = "IL-36R (free)",
      units = "nmol/L",
      specimen = "serum",
      verified = TRUE
    ),
    complex = list(
      analyte = "M616-IL-36R complex",
      units = "nmol/L",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (C57BL/6, female)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "6-8 weeks",
    sex_female_pct = 100,
    disease_state = "Healthy (wild-type C57BL/6 mice)",
    dose_range = paste(
      "Single intravenous bolus dose of M616 0.04, 0.4, or 4 mg/kg",
      "(n = 3 mice/group/time point, sparse serial sampling up to 840 h)"
    ),
    notes = paste(
      "Materials and methods, M616 dose-ranging PK study. Female C57BL/6 mice (6-8 weeks",
      "old, Charles River Laboratories). Free M616 serum concentrations quantified by",
      "IL-36R-capture ELISA (LLOQ 6.26 ng/mL, approximately 0.0417 nmol/L assuming MW",
      "150 kDa). Fitted simultaneously across the three IV arms using Ubiquity in R.",
      "Body weight for the dose-ranging cohort was not reported (central volume was",
      "fixed to the 0.000944 L physiological mouse plasma volume of Shah and Betts 2012,",
      "corresponding to a 28 g mouse; the separate tissue-distribution study in 6-8 week",
      "male mice reported 22-26 g). Deterministic fit (no IIV or residual error reported)."
    )
  )

  ini({
    # Estimated structural and target-turnover parameters (Table 2, Ubiquity fit)
    lk12 <- log(0.0880); label("Central-to-peripheral distribution rate constant (1/h)") # Table 2, row 'k12 (h-1)' = 0.0880 (CV% 11.1, Estimated); k21 = k12 per Figure 3 and Methods
    lkel <- log(0.01); label("Linear elimination rate constant (1/h)") # Table 2, row 'kel (h-1)' = 0.01 (CV% 9.02, Estimated)
    lkint <- log(5.15); label("M616-IL-36R complex internalization rate constant (1/h)") # Table 2, row 'kint (h-1)' = 5.15 (CV% 10.1, Estimated)
    lkdeg <- log(1.27); label("Free IL-36R degradation rate constant (1/h)") # Table 2, row 'kdeg (h-1)' = 1.27 (CV% 7.86, Estimated)

    # Fixed physiological, literature, and experimental parameters (Table 2)
    lvc <- fixed(log(0.000944)); label("Central volume of distribution, mouse plasma volume from Shah and Betts 2012 (L)") # Table 2, row 'V (L)' = 0.000944 (Fixed; footnote a: Shah and Betts 2012)
    lrbase_target <- fixed(log(0.794)); label("Baseline free IL-36R concentration R0, taken from Ahlberg 2019 (nmol/L)") # Table 2, row 'Ro (M)' = 7.94e-10 M = 0.794 nmol/L (Fixed; footnote b: Ahlberg et al. 2019)
    lkoff <- fixed(log(0.00127)); label("M616-IL-36R complex dissociation rate constant koff, average mAb literature value (1/h)") # Table 2, row 'koff(h-1)' = 0.00127 (Fixed; footnote c: average mAb value)
    lkd <- fixed(log(0.0063)); label("Equilibrium dissociation constant KD, M616 to mouse IL-36R by KinExA (nmol/L)") # Table 2, row 'KD (M)' = 6.3e-12 M = 0.0063 nmol/L (Fixed; footnote d: experimentally determined, 6.3 +/- 0.1 pM)
  })

  model({
    # Deterministic typical-value TMDD model (no IIV or residual error reported)
    k12 <- exp(lk12)
    k21 <- k12 # Figure 3 and Methods: 'assuming k12 = k21'
    kel <- exp(lkel)
    kint <- exp(lkint)
    kdeg <- exp(lkdeg)
    vc <- exp(lvc)
    rbase_target <- exp(lrbase_target)
    koff <- exp(lkoff)
    kd <- exp(lkd)

    # Derived second-order association rate kon = koff / KD (L/(nmol*h))
    # and zero-order target synthesis rate ksyn = R0 * kdeg (nmol/(L*h))
    k1 <- koff / kd
    ksyn <- kdeg * rbase_target

    # Free M616 serum concentration in central compartment (nmol/L = nM)
    Cc <- central / vc

    # Full Mager and Jusko (2001) TMDD equations (Methods Equations 1-4).
    # The paper shifts free receptor by R0 (R_free = R + R0 with R(0) = 0);
    # encoding free receptor directly as target with target(0) = rbase_target is
    # algebraically identical. Two printing errors in Equation 3 are corrected
    # for mass conservation: the leading minus sign on -(kel + k12) * central
    # and using total free receptor (target = R + R0) in the binding term.
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1 -
      k1 * central * target + koff * complex * vc
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(target) <- ksyn - kdeg * target - k1 * Cc * target + koff * complex
    d/dt(complex) <- k1 * Cc * target - (koff + kint) * complex

    target(0) <- rbase_target
  })
}
