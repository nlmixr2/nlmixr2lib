Knych_2023_lidocaine_horse <- function() {
  description <- paste(
    "Veterinary (Thoroughbred horse). Two-compartment population PK model for",
    "lidocaine in serum after a single 1 mL subcutaneous injection of 2%",
    "lidocaine HCl (20 mg/horse) with epinephrine 1:100,000 over the palmar",
    "digital nerve in 12 healthy Thoroughbred research horses, fitted by",
    "nonlinear mixed-effects modelling in Phoenix NLME. First-order absorption",
    "from the injection site without a lag time, linear elimination from the",
    "central compartment and one peripheral compartment, parameterised with",
    "clearances; multiplicative (proportional) residual error. Bioavailability",
    "was not estimable without an intravenous reference, so clearances and",
    "volumes are apparent values (CL/F, V/F). The paper reports typical values",
    "and the residual SD only (Table 4; its CV% column is the precision of each",
    "estimate, not between-subject variability), so the model is typical-value",
    "only. The metabolites (3-hydroxylidocaine, MEGX, GX) could not be added to",
    "the model and are not part of it."
  )
  reference <- paste(
    "Knych HK, Katzman S, McKemie DS, Arthur RM, Blea J. (2023).",
    "Pharmacokinetics and metabolism of lidocaine HCl 2% with epinephrine in",
    "horses following a palmar digital nerve block.",
    "BMC Veterinary Research 19:225.",
    "doi:10.1186/s12917-023-03787-x.",
    sep = " "
  )
  vignette <- "Knych_2023_lidocaine_horse"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "lidocaine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lidocaine", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "lidocaine", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "horse (Thoroughbred)",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "4-7 years",
    weight_range = "457-576 kg",
    sex_female_pct = 41.7,
    disease_state = "healthy, university-owned, treadmill-exercised research horses (physical examination, CBC and serum biochemistry before inclusion)",
    dose_range = paste(
      "single subcutaneous injection of 1 mL 2% lidocaine HCl (20 mg/horse) with",
      "epinephrine 1:100,000 over the palmar digital nerve, immediately proximal to",
      "the ungular cartilages of the distal phalanx",
      sep = " "
    ),
    sampling = paste(
      "serum at 0 (pre-dose), 15, 30 and 45 min and 1, 1.5, 2, 3, 4, 5, 6, 8, 12, 18,",
      "24 and 30 h; LC-MS/MS with a serum LOQ of 0.005 ng/mL for lidocaine; urine at",
      "4, 24 and 48 h (not modelled)",
      sep = " "
    ),
    regions = "USA (University of California, Davis)",
    notes = paste(
      "Methods 'Animals': 12 Thoroughbreds, 5 mares and 7 geldings (41.7% female).",
      "No medications for at least two weeks before dosing. The dose is a fixed",
      "20 mg per horse, not weight-based, and no covariate was tested.",
      sep = " "
    )
  )

  ini({
    # Knych 2023 Table 4 ('Estimated pharmacokinetic parameters ... generated
    # using non-linear mixed-effect modeling'). The CV (%) column is
    # SE / estimate (e.g. tvKa 0.43 / 1.92 = 22.4%), the precision of the
    # typical value, NOT between-subject variability. Phoenix reports tvCl and
    # tvCl2 in mL/min; they are carried here in mL/min and converted to L/h in
    # model() so the ini() values match the table.
    lka <- log(1.92); label("First-order absorption rate constant from the injection site (1/h)") # Table 4: tvKa = 1.92 1/h (SE 0.43, CV 22.6%)
    lvc <- log(410.4); label("Apparent central volume of distribution V/F (L)") # Table 4: tvV = 410.4 L (SE 106.8, CV 26.0%)
    lvp <- log(1579.7); label("Apparent peripheral volume of distribution V2/F (L)") # Table 4: tvV2 = 1579.7 L (SE 201.8, CV 12.8%)
    lcl <- log(15090.8); label("Apparent clearance CL/F (mL/min)") # Table 4: tvCl = 15,090.8 mL/min (SE 2057.8, CV 13.6%)
    lq <- log(8452.6); label("Apparent intercompartmental clearance Cl2/F (mL/min)") # Table 4: tvCl2 = 8452.6 mL/min (SE 1805.2, CV 21.4%)

    # Results: 'A multiplicative residual error model was used.' Phoenix
    # multiplicative error is C * (1 + eps), eps ~ N(0, stdev0^2).
    propSd <- 0.378; label("Proportional residual error (fraction)") # Table 4: stdev0 = 0.378 (SE 0.071, CV 18.8%)
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    vp <- exp(lvp)
    # mL/min -> L/h: x 60 min/h / 1000 mL/L
    cl <- exp(lcl) * 60 / 1000
    q <- exp(lq) * 60 / 1000

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = ug/mL; x 1000 gives ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
