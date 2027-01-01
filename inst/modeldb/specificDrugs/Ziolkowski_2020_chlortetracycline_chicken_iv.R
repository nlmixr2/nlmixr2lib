Ziolkowski_2020_chlortetracycline_chicken_iv <- function() {
  description <- paste(
    "Preclinical (broiler chicken).",
    "Two-compartment intravenous pharmacokinetic model for chlortetracycline",
    "in healthy 4-week-old Ross broiler chickens given a single 10 mg/kg",
    "intravenous bolus (Ziolkowski 2020). Individual profiles (n = 6) were",
    "fitted in ThothPro and summarised as arithmetic mean +/- SD (Table 2).",
    "Typical values use the Table 2 means of Vdc, ClB and Vdperipheral, with",
    "intercompartmental clearance Q = mean k12 x mean Vdc. Volumes and",
    "clearances are per kg body weight (dose in ug/kg, Cc in ng/mL). No",
    "between-animal variability or residual error was reported, so no etas",
    "are carried and propSd is held at zero.",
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

  # Table 2 reports volumes in L/kg and clearance in L/h/kg, so dosing in ug/kg
  # (10 mg/kg = 10000 ug/kg) yields central / vc in ug/L = ng/mL, matching the
  # LC-MS/MS concentrations in Figure 1 and Supplementary Table 1.
  units <- list(time = "h", dosing = "ug/kg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(
      analyte = "chlortetracycline",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "chlortetracycline",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "chicken (Ross broiler, Gallus gallus domesticus)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "4 weeks on day 1 of experiment (3 weeks at arrival plus 1-week acclimatization)",
    weight_mean = "1.75 +/- 0.19 kg (overall study cohort, n = 54)",
    sex = "male and female (proportion not reported)",
    disease_state = "Healthy commercial Ross broiler chickens",
    dose_range = "Chlortetracycline HCl 10 mg/kg (10000 ug/kg) single IV bolus into left brachial vein",
    regions = "Poland (Olsztyn; commercial farm in Stawiguda)",
    notes = paste(
      "Analytical standard chlortetracycline hydrochloride dissolved in",
      "deionized water. Feed withheld 6 h before to 3 h after dosing; water",
      "withheld 1 h before to 1 h after dosing. Plasma sampled from right",
      "brachial vein from 0.083 to 120 h (detectable to 96 h) and assayed by",
      "LC-MS/MS (IV calibration range 0.05-50.0 ug/mL).",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition. Table 2, 'Mean (+/-SD) value of selected pharmacokinetic
    # parameters (2- and non-compartmental analysis) of tetracyclines after
    # intravenous administration to broiler chickens (n = 6) at a dose of
    # 10 mg/kg', column 'Chlortetracycline'. Arithmetic means of individual
    # ThothPro two-compartment fits (no population layer). Q is derived as
    # mean k12 x mean Vdc (1.37 x 0.31 = 0.4247 L/h/kg).
    # ------------------------------------------------------------------------
    lvc <- fixed(log(0.31))
    label("Central volume of distribution Vdc (L/kg)")
    # Table 2, row 'Vdc' = 0.31 L/kg (SD 0.09)

    lcl <- fixed(log(0.25))
    label("Body clearance ClB (L/h/kg)")
    # Table 2, row 'ClB' = 0.25 L/h/kg (SD 0.05)

    lvp <- fixed(log(17.43))
    label("Peripheral volume of distribution Vdperipheral (L/kg)")
    # Table 2, row 'Vdperipheral' = 17.43 L/kg (SD 5.40)

    lq <- fixed(log(0.4247))
    label("Intercompartmental clearance (L/h/kg)")
    # Derived: Table 2 'k12' 1.37 1/h x 'Vdc' 0.31 L/kg = 0.4247 L/h/kg

    # Residual error not estimated by the two-stage analysis; held at 0.
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    vc <- exp(lvc)
    cl <- exp(lcl)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Classical two-compartment model with IV bolus into central
    # (Methods 'Pharmacokinetic Analysis').
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # (ug/kg) / (L/kg) = ug/L = ng/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
