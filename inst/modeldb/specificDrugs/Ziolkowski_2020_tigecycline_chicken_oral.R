Ziolkowski_2020_tigecycline_chicken_oral <- function() {
  description <- paste(
    "Preclinical (broiler chicken).",
    "One-compartment oral pharmacokinetic model for tigecycline in",
    "healthy 4-week-old Ross broiler chickens given a single 10 mg/kg oral",
    "gavage dose (Ziolkowski 2020). Individual profiles (n = 12) were fitted",
    "in ThothPro and summarised as arithmetic mean +/- SD (Table 3).",
    "Typical values use Table 3 mean kab and beta (= k10), with apparent",
    "volume V/F back-solved from Dose / (AUC0-inf x beta) because V/F was",
    "not printed. Dose is in ug/kg and Cc is in ng/mL. No between-animal",
    "variability or residual error was reported, so no etas are carried and",
    "propSd is held at zero.",
    sep = " "
  )
  reference <- paste(
    "Ziolkowski H, Jasiecka-Mikolajczyk A, Madej-Smiechowska H, Janiuk J,",
    "Zygmuntowicz A, Dabrowski M.",
    "Comparative pharmacokinetics of chlortetracycline, tetracycline,",
    "minocycline, and tigecycline in broiler chickens.",
    "Poult Sci. 2020;99(10):4750-4757.",
    "doi:10.1016/j.psj.2020.06.038.",
    sep = " "
  )
  vignette <- "Ziolkowski_2020_tetracyclines_chicken"

  # Dose is 10 mg/kg = 10000 ug/kg into depot; V/F is in L/kg, so
  # central / vc is in ug/L = ng/mL (matching Figure 1 and Supp. Table 3).
  units <- list(time = "h", dosing = "ug/kg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "tigecycline",
      units = "ug/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "tigecycline",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "chicken (Ross broiler, Gallus gallus domesticus)",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "4 weeks on day 1 of experiment (3 weeks at arrival plus 1-week acclimatization)",
    weight_mean = "1.75 +/- 0.19 kg (overall study cohort, n = 54)",
    sex = "male and female (proportion not reported)",
    disease_state = "Healthy commercial Ross broiler chickens",
    dose_range = "Tigecycline (Tygacil) 10 mg/kg (10000 ug/kg) single oral gavage via gastric tube",
    regions = "Poland (Olsztyn; commercial farm in Stawiguda)",
    notes = paste(
      "Commercial Tygacil (Pfizer) reconstituted for administration; group",
      "size doubled to n = 12 because of very low oral bioavailability.",
      "Feed withheld 6 h before to 3 h after dosing; water withheld 1 h",
      "before to 1 h after dosing. Plasma sampled from right brachial vein",
      "(mean tlast 13.5 +/- 5.05 h) and assayed by LC-MS/MS (PO calibration",
      "range 0.01-10.0 ug/mL). NCA bioavailability F = 1.55 +/- 0.82% (Table 3).",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Absorption and disposition. Table 3, 'Mean (+/-SD) value of selected
    # pharmacokinetic parameters (one- and non-compartmental analysis) of
    # tetracyclines after oral administration to broiler chickens
    # (tigecycline n = 12, others n = 6) at a dose of 10 mg/kg', column
    # 'Tigecycline'. V/F is not printed in Table 3 and is back-solved from
    # Dose / (AUC0-inf x beta) = 10000 / (534.11 x 0.054) = 346.72 L/kg
    # (Table 3 AUC unit is misprinted as ug x hour/mL; values are ng*h/mL).
    # ------------------------------------------------------------------------
    lka <- fixed(log(1.59))
    label("Absorption rate constant kab (1/h)")
    # Table 3, row 'kab' = 1.59 1/h (SD 1.77)

    lkel <- fixed(log(0.054))
    label("Elimination rate constant beta (1/h)")
    # Table 3, row 'beta' = 0.054 1/h (SD 0.03; footnote: beta = k10)

    lvc <- fixed(log(346.72))
    label("Apparent volume of distribution V/F; derived from AUC0-inf and beta (L/kg)")
    # Derived: Dose 10000 ug/kg / (Table 3 'AUC0-inf' 534.11 ng*h/mL x 'beta' 0.054 1/h)

    # Residual error not estimated by the two-stage analysis; held at 0.
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    vc <- exp(lvc)

    # One-compartment oral model with first-order absorption into central
    # (Methods 'Pharmacokinetic Analysis').
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # (ug/kg) / (L/kg) = ug/L = ng/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
