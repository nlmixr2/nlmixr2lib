Fux_2022_metamizole_calf <- function() {
  description <- paste(
    "Preclinical (calf). Two-compartment intravenous-bolus model for",
    "4-methylaminoantipyrine (4-MAA), the main active metabolite of",
    "metamizole (dipyrone), in Simmental calves given a single 40 mg/kg",
    "intravenous dose of metamizole before umbilical hernia surgery under",
    "xylazine/ketamine/isoflurane anaesthesia with meloxicam (Fux 2022).",
    "The authors fitted one two-compartment curve to the mean 4-MAA profile",
    "of eight calves in PKSolver 2.0, treating the metamizole dose as an",
    "instantaneous 4-MAA input; the volumes and clearances are therefore",
    "apparent values relative to the metamizole dose. They are given per kg",
    "body weight, rescaled from the PKSolver output (computed with a dose",
    "entry of 825 mg) to the 40 mg/kg administered dose, so the dose is",
    "entered in mg/kg of metamizole and Cc is 4-MAA in ug/mL. No",
    "between-animal variability was estimated.",
    sep = " "
  )
  reference <- paste(
    "Fux D, Metzner M, Brandl J, Feist M, Behrendt-Wippermann M,",
    "von Thaden A, Baumgartner C.",
    "Pharmacokinetics of metamizole (dipyrone) as an add-on in calves",
    "undergoing umbilical surgery.",
    "PLoS One. 2022;17(3):e0265305.",
    "doi:10.1371/journal.pone.0265305.",
    sep = " "
  )
  vignette <- "Fux_2022_metamizole"

  # Table 1 reports volumes in mg/(ug/mL) and clearances in mg/(ug/mL)/h for
  # the dose PKSolver was given (825 mg; peer-review response to the R1
  # decision letter, PKSolver output for '4_MAA_Auswertung'). Multiplying by
  # 40/825 expresses them per kg for the 40 mg/kg metamizole dose, so dose /
  # vc stays equal to the fitted C0 and every concentration is unchanged.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "4-methylaminoantipyrine (4-MAA)",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "4-methylaminoantipyrine (4-MAA)",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "cattle (Simmental calves)",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "5.3-8.3 weeks (Discussion)",
    age_mean = "47.6 +/- 10.4 days",
    weight_mean = "90 +/- 10.8 kg",
    sex_female_pct = 12.5,
    disease_state = paste(
      "Otherwise healthy calves with an uncomplicated umbilical hernia,",
      "undergoing surgical extirpation of the hernia",
      sep = " "
    ),
    dose_range = paste(
      "Metamizole 40 mg/kg single intravenous dose through a jugular",
      "catheter, one hour before surgery (10 minutes before xylazine",
      "sedation)",
      sep = " "
    ),
    regions = "Germany (Munich)",
    co_medication = paste(
      "Meloxicam 0.5 mg/kg IV 2.5 h before and 20.5 h after surgery;",
      "xylazine 0.2 mg/kg IM; ketamine 2 mg/kg IV; isoflurane in oxygen",
      "(1.2-1.6% end-tidal) with intermittent positive-pressure ventilation",
      sep = " "
    ),
    notes = paste(
      "Plasma 4-MAA and 4-AA were measured by LC-MS/MS (LOQ 0.1 ug/mL)",
      "before and 0.25, 0.5, 1, 1.5, 2, 3.5, 6.5, 9.5 and 24 h after",
      "metamizole. Only 4-MAA was modelled; 4-AA (five 'fast' and three",
      "'slow' metabolizers) was summarised by NCA only. The eight calves",
      "were the metamizole arm of a 26-calf study of intraoperative",
      "nociception.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition of 4-MAA. Table 1, column '4-MAA (n = 8)'. PKSolver 'CA, IV
    # bolus, 2 compartment' fitted to the mean concentration profile (Methods
    # 'Pharmacokinetic analysis'; the PKSolver output in the peer-review
    # response shows one fit to the nine mean concentrations). Table 1 values
    # are in mg/(ug/mL) for a PKSolver dose entry of 825 mg; each is
    # multiplied here by 40/825 = 0.048485 to give L/kg and L/h/kg for a
    # 40 mg/kg metamizole dose.
    # Check: 40 / 0.08 = 500 ug/mL = Table 1 'C0' 500.64; cl/vc = 0.879,
    # q/vc = 6.39, q/vp = 0.655 match Table 1 K10 0.88, K12 6.40, K21 0.65.
    # ------------------------------------------------------------------------
    lvc <- log(0.08)
    label("Apparent central volume of 4-MAA per kg of metamizole dose (L/kg)")
    # Table 1, row 'V1' = 1.65 mg/(ug/mL) x 40/825 = 0.0800 L/kg

    lcl <- log(0.07030)
    label("Apparent clearance of 4-MAA per kg of metamizole dose (L/h/kg)")
    # Table 1, row 'CL1' = 1.45 mg/(ug/mL)/h x 40/825 = 0.07030 L/h/kg

    lvp <- log(0.7811)
    label("Apparent peripheral volume of 4-MAA (L/kg)")
    # Table 1, row 'V2' = 16.11 mg/(ug/mL) x 40/825 = 0.7811 L/kg

    lq <- log(0.5115)
    label("Apparent intercompartmental clearance of 4-MAA (L/h/kg)")
    # Table 1, row 'CL2' = 10.55 mg/(ug/mL)/h x 40/825 = 0.5115 L/h/kg

    # ------------------------------------------------------------------------
    # Residual error. The PKSolver output (peer-review response) lists weight
    # 1 for every point (unweighted least squares, WSS = SS = 43.66) and a
    # standard error of the fit of 2.955 mg/L = sqrt(SS / (9 - 4)). This is
    # the residual of the fit to the MEAN profile, not an individual-level
    # residual.
    # ------------------------------------------------------------------------
    addSd <- 2.955
    label("Additive residual SD of the mean-profile fit (ug/mL)")
    # PKSolver output 'SE' = 2.954990442 mg/L (peer-review response, R1)
  })

  model({
    vc <- exp(lvc)
    cl <- exp(lcl)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment model, IV bolus into central (PKSolver 'CA, IV bolus,
    # 2 compartment'). The metamizole dose enters as if it were 4-MAA formed
    # instantaneously, which is how the authors fitted it.
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/kg over L/kg gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
