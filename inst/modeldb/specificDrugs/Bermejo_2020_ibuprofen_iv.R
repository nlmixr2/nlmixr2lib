Bermejo_2020_ibuprofen_iv <- function() {
  description <- paste(
    "Two-compartment intravenous disposition model for ibuprofen in healthy",
    "adults, fitted by Bermejo 2020 in the GastroPlus PKPlus module to the",
    "mean plasma profile after an 800 mg intravenous infusion over about",
    "6 minutes (Pavliv 2011). Used as the systemic disposition of the",
    "paper's GastroPlus ACAT simulations (Table 1)."
  )
  reference <- paste(
    "Bermejo M, Hens B, Dickens J, Mudie D, Paixao P, Tsume Y, Shedden K,",
    "Amidon GL (2020). A Mechanistic Physiologically-Based Biopharmaceutics",
    "Modeling (PBBM) Approach to Assess the In Vivo Performance of an Orally",
    "Administered Drug Product: From IVIVC to IVIVP. Pharmaceutics 12(1):74.",
    "doi:10.3390/pharmaceutics12010074.",
    "Intravenous data: Pavliv L, Voss B, Rock A (2011). Pharmacokinetics,",
    "safety, and tolerability of a rapid infusion of i.v. ibuprofen in",
    "healthy adults. Am J Health Syst Pharm 68(1):47-51.",
    "doi:10.2146/ajhp100120."
  )
  vignette <- "Bermejo_2020_ibuprofen"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "ibuprofen", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ibuprofen", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "18-65 years",
    disease_state = "Healthy volunteers.",
    dose_range = "Single 800 mg intravenous ibuprofen infused over about 6 minutes (5-7 min).",
    notes = paste(
      "Not a population fit. One-, two- and three-compartment models were",
      "fitted in PKPlus to the mean intravenous profile of Pavliv 2011",
      "(Section 3.2.2, Figure 8); the two-compartment model was selected by",
      "AIC and R-squared."
    )
  )

  ini({
    lcl <- log(4.05); label("Clearance (L/h)") # Table 1 'Clearance (L/h) 4.05' (PKPlus fit to Pavliv 2011)
    lkel <- log(1.16); label("Elimination rate constant from central, K10 (1/h)") # Table 1 'K10 (1/h) 1.16'
    lk12 <- log(4.55); label("Central -> peripheral rate constant, K12 (1/h)") # Table 1 'K12 (1/h) 4.55'
    lk21 <- log(3.46); label("Peripheral -> central rate constant, K21 (1/h)") # Table 1 'K21 (1/h) 3.46'

    # No residual-error model is reported for the PKPlus fit.
    propSd <- fixed(0); label("Proportional residual error, not reported (fraction)")
  })

  model({
    cl <- exp(lcl)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    # Table 1 prints CL and K10; the central volume is their ratio.
    vc <- cl / kel

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
