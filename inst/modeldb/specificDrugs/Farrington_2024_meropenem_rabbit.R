Farrington_2024_meropenem_rabbit <- function() {
  description <- "QSP. Preclinical (rabbit). Semi-mechanistic PK/PD model of meropenem bacterial killing and emergent resistance in a neutropenic rabbit model of Pseudomonas aeruginosa hospital-acquired pneumonia: a two-compartment meropenem PK model with subcutaneous absorption drives, via free-of-lag central concentration, the sigmoidal Emax killing of two logistically growing bacterial subpopulations (meropenem-susceptible and meropenem-resistant) that share one lung carrying capacity"
  reference <- "Farrington N, Dubey V, Johnson A, Horner I, Stevenson A, Unsworth J, Jimenez-Valverde A, Schwartz J, Das S, Ramos-Martin V, Hope W, Darlow CA. Molecular pharmacodynamics of meropenem for nosocomial pneumonia caused by Pseudomonas aeruginosa. mBio. 2024 Feb 14;15(2):e03165-23. doi:10.1128/mbio.03165-23. Structural model: Materials and Methods 'PK-PD modeling', Eqs for XP(1)-XP(5) and outputs Y(1)-Y(3). Parameter estimates: Table 1 (median of the Pmetrics non-parametric posterior)."
  vignette <- "Farrington_2024_meropenem_rabbit"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Two logistically growing bacterial subpopulations in rabbit lung
  # (CFU/g); not canonical PK compartments.
  paper_specific_compartments <- c("bact_susceptible", "bact_resistant")
  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed from the model description;
  # units derived from the units block. verified = FALSE means NOT checked
  # against the source paper.
  compartmentData <- list(
    depot = list(analyte = "meropenem", units = NA_character_, specimen = "administration site", verified = FALSE),
    central = list(analyte = "meropenem", units = NA_character_, specimen = "plasma", verified = FALSE),
    peripheral1 = list(analyte = "meropenem", units = NA_character_, specimen = "plasma", verified = FALSE),
    bact_susceptible = list(
      analyte = "Pseudomonas aeruginosa ATCC 27853 (meropenem-susceptible subpopulation)",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    bact_resistant = list(
      analyte = "Pseudomonas aeruginosa ATCC 27853 (meropenem-resistant subpopulation)",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    )
  )

  covariateData <- list()

  population <- list(
    species = "rabbit (male New Zealand White, neutropenic)",
    n_subjects = 38L,
    n_studies = 1L,
    weight_range = "2.55-3.12 kg at the time of experimentation",
    disease_state = "Neutropenic (cytarabine) rabbit model of hospital-acquired pneumonia; endobronchial inoculation of 1x10^8 CFU Pseudomonas aeruginosa ATCC 27853 (meropenem MIC 1 mg/L); 96-h experiment, treatment started 24 h after inoculation",
    model_system = "Endobronchial P. aeruginosa lung infection; serial sacrifice; bacterial density quantified per gram of lung on drug-free and 3 mg/L-meropenem agar",
    dose_range = "Meropenem 5 or 30 mg/kg subcutaneously q8h (monotherapy arms used for the PK-PD fit); n=14 control, n=14 at 5 mg/kg, n=10 at 30 mg/kg",
    notes = paste(
      "Fit with the non-parametric adaptive grid algorithm in Pmetrics to the pooled meropenem-monotherapy data;",
      "Table 1 reports the median and 95% credible interval of each parameter's non-parametric posterior (no omega/sigma block).",
      "Only the two meropenem-monotherapy arms were used for the PK-PD fit; the amikacin-combination arms informed the resistance-suppression narrative but not this model.",
      "A separate human bridging simulation (not packaged here) linked this PD model to a published 3-compartment human meropenem PK model (Lodise 2011, not on disk) with a species protein-binding scalar."
    )
  )

  ini({
    # --- Meropenem PK (two-compartment, subcutaneous absorption; Table 1) ---
    # Non-parametric posterior medians. Structural rate constants log-transformed
    # (strictly positive); the paper's KCP/KPC micro-constants map to the
    # canonical k12 (central->peripheral) / k21 (peripheral->central).
    lka <- log(11.72)
    label("Subcutaneous absorption rate constant Ka (1/h)") # Table 1: Ka 11.72 (95% CrI 6.10-17.41)
    lcl <- log(3.18)
    label("Clearance of meropenem from the central compartment (L/h)") # Table 1: CL 3.18 (95% CrI 2.78-4.14)
    lvc <- log(2.15)
    label("Central volume of distribution V (L)") # Table 1: V 2.15 (95% CrI 1.51-2.31)
    lk12 <- log(2.69)
    label("Central-to-peripheral rate constant (paper KCP) (1/h)") # Table 1: KCP 2.69 (95% CrI 1.44-7.15)
    lk21 <- log(72.60)
    label("Peripheral-to-central rate constant (paper KPC) (1/h)") # Table 1: KPC 72.60 (95% CrI 45.381-89.03)

    # --- Bacterial pharmacodynamics (two subpopulations; Table 1) ---
    # Mechanistic growth/kill constants on the natural scale, matching Table 1
    # so the file reads directly against the published posterior medians.
    kgrow_susceptible <- 0.22
    label("Net growth rate constant, meropenem-susceptible subpopulation (1/h)") # Table 1: Kgs 0.22 (95% CrI 0.22-0.56)
    kgrow_resistant <- 0.11
    label("Net growth rate constant, meropenem-resistant subpopulation (1/h)") # Table 1: Kgr 0.11 (95% CrI 0.11-0.20)
    kkill_susceptible <- 10.25
    label("Maximum kill rate constant, meropenem-susceptible subpopulation (1/h)") # Table 1: Kks 10.25 (95% CrI 9.00-10.51)
    kkill_resistant <- 17.71
    label("Maximum kill rate constant, meropenem-resistant subpopulation (1/h)") # Table 1: Kkr 17.71 (95% CrI 14.57-19.53); see Errata on the XP(5) kill-constant symbol
    ec50_kill_susceptible <- 17.45
    label("Meropenem concentration for 50% maximal kill, susceptible subpopulation (mg/L)") # Table 1: E50s 17.45 (95% CrI 17.18-20.34)
    ec50_kill_resistant <- 64.19
    label("Meropenem concentration for 50% maximal kill, resistant subpopulation (mg/L)") # Table 1: E50r 64.19 (95% CrI 37.08-90.19)
    hill_kill_susceptible <- 1.23
    label("Hill coefficient for killing of the susceptible subpopulation (unitless)") # Table 1: Hs 1.23 (95% CrI 1.23-1.23)
    hill_kill_resistant <- 3.04
    label("Hill coefficient for killing of the resistant subpopulation (unitless)") # Table 1: Hr 3.04 (95% CrI 1.67-3.10)
    popmax <- 40e9
    label("Maximum bacterial density of the rabbit lung POPmax (CFU/g)") # Table 1: POPmax 40x10^9 (95% CrI 35x10^9-41x10^9)
    rbase_bact_susceptible <- 8340
    label("Initial density of the susceptible subpopulation at t=0 (CFU/g)") # Table 1: ICs 8340 (95% CrI 4619-18320)
    rbase_bact_resistant <- 1.61
    label("Initial density of the resistant subpopulation at t=0 (CFU/g)") # Table 1: ICr 1.61 (95% CrI 1.11-2.37)

    # --- Residual error (not reported) ---
    # The Pmetrics non-parametric fit reports no residual-error (assay) model
    # in Table 1 or the supplement. These are simulation placeholders so the
    # model is a valid nlmixr2 object; they are not paper-derived. See Errata.
    propSd <- fixed(0.1)
    label("Proportional residual SD, meropenem concentration; placeholder, not reported (fraction)")
    propSd_CFU_total <- fixed(0.1)
    label("Proportional residual SD, total bacterial density; placeholder, not reported (fraction)")
    propSd_CFUresistant <- fixed(0.1)
    label("Proportional residual SD, resistant bacterial density; placeholder, not reported (fraction)")
  })

  model({
    # --- PK micro-constants (back-transform) ---
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- cl / vc

    # --- Meropenem disposition (Eqs XP(1)-XP(3)) ---
    # X(1) absorption (SC depot), X(2) central, X(3) peripheral.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Effect-driving meropenem concentration (Y(1) = X(2)/V, mg/L). max(.,0)
    # keeps the non-integer Hill power finite if integration noise takes the
    # concentration slightly negative past washout.
    Cc <- central / vc
    Ceff <- max(Cc, 0.0)

    # --- Bacterial dynamics (Eqs XP(4)-XP(5)) ---
    # Shared logistic carrying capacity across both subpopulations; sigmoidal
    # Emax killing driven by Ceff. The resistant kill term uses kkr (Table 1's
    # resistant kill constant); the printed XP(5) shows the symbol 'Kks' but
    # Table 1 defines a distinct Kkr as the resistant kill constant (which the
    # equation otherwise never uses) and its footnote assigns Kkr to the
    # resistant subpopulation -- see Errata.
    logistic <- 1.0 - (bact_susceptible + bact_resistant) / popmax
    kill_s <- kkill_susceptible * Ceff^hill_kill_susceptible / (ec50_kill_susceptible^hill_kill_susceptible + Ceff^hill_kill_susceptible)
    kill_r <- kkill_resistant * Ceff^hill_kill_resistant / (ec50_kill_resistant^hill_kill_resistant + Ceff^hill_kill_resistant)
    d/dt(bact_susceptible) <- kgrow_susceptible * bact_susceptible * logistic - kill_s * bact_susceptible
    d/dt(bact_resistant) <- kgrow_resistant * bact_resistant * logistic - kill_r * bact_resistant

    # --- Initial bacterial densities at t = 0 (inoculation) ---
    bact_susceptible(0) <- rbase_bact_susceptible
    bact_resistant(0) <- rbase_bact_resistant

    # --- Outputs (Y(1)-Y(3)) ---
    CFU_total <- bact_susceptible + bact_resistant # Y(2) total bacterial density (CFU/g)
    CFUresistant <- bact_resistant # Y(3) resistant subpopulation density (CFU/g)
    Cc ~ prop(propSd) # Y(1) meropenem concentration (mg/L)
    CFU_total ~ prop(propSd_CFU_total)
    CFUresistant ~ prop(propSd_CFUresistant)
  })
}
