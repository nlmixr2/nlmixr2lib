Correia_2021_fluorouracil_itraconazole <- function() {
  description <- paste(
    "In silico (STELLA) PK/PD. In vitro (A549 human lung carcinoma cell line)",
    "cell-growth-inhibition PD coupled to human two-compartment IV plasma PK.",
    "5-Fluorouracil (5-FU, the anticancer drug, parent) and co-administered",
    "itraconazole each follow an independent two-compartment IV model fitted in",
    "Phoenix WinNonlin from published human Cp-time data (Correia 2021 Tables 4",
    "and 5). The percentage of A549 cell-growth inhibition is a Hill function of",
    "5-FU tissue concentration (Correia 2021 Equation 3) whose lower asymptote",
    "(Bottom) is a quadratic polynomial in itraconazole tissue concentration",
    "(Equation 5). Deterministic simulation model; no population variability or",
    "residual error was reported. Companion model:",
    "Correia_2021_gemcitabine_itraconazole."
  )
  reference <- paste(
    "Correia AS, Gartner F, Vale N. New In Vitro-In Silico Approach for the",
    "Prediction of In Vivo Performance of Drug Combinations. Molecules.",
    "2021;26(14):4257. doi:10.3390/molecules26144257. PMCID: PMC8304213.",
    "5-FU PK from Table 4 (Cp-time data of English cancer patients);",
    "itraconazole PK from Table 5 (Cp-time data of healthy subjects);",
    "cell-growth-inhibition PD from Equations 3, 5, 7 and Table 2."
  )
  vignette <- "Correia_2021_anticancer_itraconazole_combinations"
  units <- list(time = "min", dosing = "mg", concentration = "ug/mL")

  # Two independent drugs, each dosed into its own central compartment.
  dosing <- c("central", "central_itraconazole")

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "fluorouracil", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fluorouracil", units = "mg", specimen = "tissue", verified = TRUE),
    central_itraconazole = list(analyte = "itraconazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_itraconazole = list(analyte = "itraconazole", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human (plasma PK) + in vitro (A549 human lung carcinoma cell line, PD)",
    n_subjects = 1L,
    n_studies = 3L,
    disease_state = "non-small-cell lung carcinoma (A549 cell line)",
    dose_range = paste(
      "5-FU 900 mg IV bolus;",
      "itraconazole 100, 300 or 500 mg IV infusion over 60 min"
    ),
    notes = paste(
      "Deterministic in-silico model built in STELLA 10.0.3. 5-FU and",
      "itraconazole PK parameters were each obtained in Phoenix WinNonlin from a",
      "separate published human Cp-time dataset (Correia 2021 Section 2.4.1):",
      "5-FU from cancer patients, itraconazole from healthy subjects. The PD",
      "dose-response curves were measured in the A549 cell line by MTT assay",
      "(Correia 2021 Table 2). n_subjects = 1 (a single typical-value profile);",
      "the three studies are the three literature PK sources."
    )
  )

  paper_specific_compartments <- c("cell_growth_inhibition")

  paper_specific_parameters <- c("quad_drug_itraconazole")

  ini({
    # 5-FU (anticancer drug, parent) two-compartment IV PK.
    # WinNonlin point estimates held as fixed constants in STELLA (Correia 2021
    # Table 4); deterministic model, so no IIV.
    lcl <- fixed(log(850.01))
    label("5-FU clearance (mL/min)") # Table 4 CL = 850.01 mL/min
    lvc <- fixed(log(9265.14))
    label("5-FU central volume Vd1 (mL)") # Table 4 Vd1 = 9265.14 mL
    lvp <- fixed(log(2791.84))
    label("5-FU tissue volume Vd2 (mL)") # Table 4 Vd2 = 2791.84 mL
    lk12 <- fixed(log(3.21e-2))
    label("5-FU central-to-tissue rate constant k12 (1/min)") # Table 4 k12 = 3.21e-2 /min
    lk21 <- fixed(log(1.07e-1))
    label("5-FU tissue-to-central rate constant k21 (1/min)") # Table 4 k21 = 1.07e-1 /min

    # Co-administered itraconazole two-compartment IV PK (Correia 2021 Table 5).
    lcl_itraconazole <- fixed(log(228.45))
    label("Itraconazole clearance (mL/min)") # Table 5 CL = 228.45 mL/min
    lvc_itraconazole <- fixed(log(8145.37))
    label("Itraconazole central volume Vd1 (mL)") # Table 5 Vd1 = 8145.37 mL
    lvp_itraconazole <- fixed(log(82776.88))
    label("Itraconazole tissue volume Vd2 (mL)") # Table 5 Vd2 = 82,776.88 mL
    lk12_itraconazole <- fixed(log(2.38e-2))
    label("Itraconazole central-to-tissue rate constant k12 (1/min)") # Table 5 k12 = 2.38e-2 /min
    lk21_itraconazole <- fixed(log(2.34e-3))
    label("Itraconazole tissue-to-central rate constant k21 (1/min)") # Table 5 k21 = 2.34e-3 /min

    # Cell-growth-inhibition Hill PD, 5-FU + itraconazole (Correia 2021
    # Equation 3 with the averaged dose-response parameters of Table 2 and the
    # as-run Equation 7 drive term).
    emax <- fixed(58.65)
    label("Maximum cell-growth inhibition, Top (%)") # Table 2 'Average' Top = 58.65%
    hill <- fixed(2.62)
    label("Hill steepness factor (unitless)") # Eq 7 (x/0.28)^-2.62 exponent; Table 2 'Average' prints 2.39
    lec50 <- fixed(log(0.28))
    label("5-FU tissue EC50 (ug/mL)") # Eq 7 and Table 2 'Average' EC50 = 0.28 ug/mL
    e0 <- fixed(-0.47)
    label("Drug-free baseline inhibition, Bottom at itraconazole 0 (%)") # Eq 5 constant term; Table 2 I=0 Bottom = -0.47%
    slope_drug_itraconazole <- fixed(-1.15)
    label("Linear itraconazole-tissue-concentration coefficient on Bottom (%/(ug/mL))") # Eq 5 linear term -1.15
    quad_drug_itraconazole <- fixed(2.15)
    label("Quadratic itraconazole-tissue-concentration coefficient on Bottom (%/(ug/mL)^2)") # Eq 5 quadratic term 2.15

    # Deterministic STELLA simulation; no residual error reported.
    addSd <- fixed(0)
    label("Additive residual SD; not reported (%)") # Correia 2021 reports a deterministic simulation only
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    cl_itraconazole <- exp(lcl_itraconazole)
    vc_itraconazole <- exp(lvc_itraconazole)
    vp_itraconazole <- exp(lvp_itraconazole)
    k12_itraconazole <- exp(lk12_itraconazole)
    k21_itraconazole <- exp(lk21_itraconazole)
    ec50 <- exp(lec50)

    # 5-FU two-compartment PK (amounts in mg); elimination CL * Cplasma =
    # (cl / vc) * central, as in the STELLA model (Correia 2021 Figure 3).
    d/dt(central) <- -k12 * central + k21 * peripheral1 - (cl / vc) * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Itraconazole two-compartment PK (amounts in mg) (Correia 2021 Figure 5).
    d/dt(central_itraconazole) <- -k12_itraconazole * central_itraconazole +
      k21_itraconazole * peripheral1_itraconazole -
      (cl_itraconazole / vc_itraconazole) * central_itraconazole
    d/dt(peripheral1_itraconazole) <- k12_itraconazole * central_itraconazole -
      k21_itraconazole * peripheral1_itraconazole

    # Concentrations in ug/mL: amount(mg) / volume(mL) = mg/mL, times 1000.
    Cc <- 1000 * central / vc
    Cc_itraconazole <- 1000 * central_itraconazole / vc_itraconazole
    Ctissue <- 1000 * peripheral1 / vp
    Ctissue_itraconazole <- 1000 * peripheral1_itraconazole / vp_itraconazole

    # Itraconazole-dependent lower asymptote, Bottom (Correia 2021 Equation 5).
    bottom <- e0 + slope_drug_itraconazole * Ctissue_itraconazole +
      quad_drug_itraconazole * Ctissue_itraconazole^2

    # Hill cell-growth inhibition driven by 5-FU tissue concentration (Correia
    # 2021 Equation 3, written as Ctissue^hill / (Ctissue^hill + ec50^hill) so
    # the drive is finite at Ctissue = 0).
    cell_growth_inhibition <- bottom +
      (emax - bottom) * Ctissue^hill / (Ctissue^hill + ec50^hill)
    cell_growth_inhibition ~ add(addSd)
  })
}
