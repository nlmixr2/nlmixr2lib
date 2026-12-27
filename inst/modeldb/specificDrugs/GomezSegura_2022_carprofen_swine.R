GomezSegura_2022_carprofen_swine <- function() {
  description <- paste(
    "Preclinical (swine).",
    "Two-compartment population pharmacokinetic model for racemic carprofen",
    "(Rimadyl) after simultaneous intravenous and intramuscular administration",
    "(4 mg/kg) in anesthetized Yorkshire-Landrace swine, with first-order IM",
    "absorption, linear central elimination, diagonal log-normal IIV",
    "(estimated on CL, Vc, and Ka; held at 15% CV on Q, Vp, and F for SAEM",
    "MU-referencing), and proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Gomez-Segura L, Boix-Montanes A, Mallandrich M, Parra-Coca A,",
    "Soriano-Ruiz JL, Calpena AC, Gimeno A, Bellido D, Colom H, Healy AM.",
    "Swine as the Animal Model for Testing New Formulations of",
    "Anti-Inflammatory Drugs: Carprofen Pharmacokinetics and Bioavailability",
    "of the Intramuscular Route.",
    "Pharmaceutics. 2022;14(5):1045.",
    "doi:10.3390/pharmaceutics14051045",
    sep = " "
  )
  vignette <- "GomezSegura_2022_carprofen_swine"
  units <- list(
    time          = "h",
    dosing        = "mg",
    concentration = "ug/mL"
  )

  # State amounts are in mg and volumes in L, so central / vc is in
  # mg/L == ug/mL (matching the assay and Table 4 / Figures 1-4).
  compartmentData <- list(
    depot       = list(analyte = "carprofen", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "carprofen", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "carprofen", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Evaluated as a power covariate (either estimated exponent or fixed",
        "allometric exponents 0.75 on CL/CLD and 1 on Vc/Vp standardized to",
        "70 kg; Section 2.6.3) but not retained in the final model because",
        "the small sample size (n = 4) did not support it (Section 3.4.2)."
      ),
      source_name        = "bodyweight"
    )
  )

  population <- list(
    species        = "swine (Yorkshire-Landrace)",
    n_subjects     = 4L,
    n_studies      = 1L,
    weight_range   = "25-50 kg",
    weight_mean    = "31.5 kg",
    sex_female_pct = 50,
    disease_state  = "Healthy anesthetized swine (two-period IV/IM crossover study)",
    dose_range     = "4 mg/kg single-dose IV and 4 mg/kg single-dose IM (Rimadyl 50 mg/mL) separated by a 7-day washout",
    regions        = "Spain (Bellvitge animal facility, University of Barcelona)",
    n_observations = 73L,
    notes          = paste(
      "Two-period crossover design in 4 Yorkshire-Landrace swine (2 males,",
      "2 females; body weight 25-50 kg, mean 31.5 kg; one animal approximately",
      "50% heavier than the sample mean). Simultaneous NONMEM 7.4 (SAEM/IMP)",
      "fit to 73 plasma concentrations (34 IV through 24 h, 39 IM through 48 h;",
      "no BLQ; LC-MS/MS LOQ 0.064 ug/L). Animals received IM midazolam, xylazine,",
      "and ketamine sedation, IV propofol induction, and inhaled isoflurane for",
      "8 h, with 24 h and 48 h samples under light IM xylazine sedation. Liver",
      "and kidney concentrations at 48 h (Table 3) were not included in the popPK",
      "model. See Gomez-Segura 2022 Sections 2.1, 2.2, 3.4.2, and 4."
    )
  )

  ini({
    # Structural PK parameters -- Gomez-Segura 2022 Table 5 (final model,
    # NONMEM 7.4 SAEM followed by IMP; lag time not statistically significant).
    lcl     <- log(0.255); label("Plasma clearance (L/h)")                         # Table 5, CL = 0.255 L/h (RSE 20.75%)
    lvc     <- log(7.11);  label("Central volume of distribution (L)")             # Table 5, VC = 7.11 L (RSE 25.60%)
    lq      <- log(127);   label("Intercompartmental clearance (L/h)")             # Table 5, CLD = 127.00 L/h (RSE 21.50%)
    lvp     <- log(2.51);  label("Peripheral volume of distribution (L)")          # Table 5, VP = 2.51 L (RSE 92.43%)
    lfdepot <- log(0.908); label("Intramuscular bioavailability (fraction)")       # Table 5, F = 90.80% (RSE 11.89%)
    lka     <- log(0.471); label("First-order IM absorption rate constant (1/h)")  # Table 5, Ka = 0.471 1/h (RSE 49.26%)

    # Inter-individual variability -- diagonal OMEGA (off-diagonals dropped for
    # stability; Section 3.4.2). Section 2.6.3 explicitly relates omega^2 = 0.0225
    # to 15% CV, confirming the authors used CV% = 100 * sqrt(omega^2). Under
    # this convention, Table 5 CVs map to exact 3-significant-figure NONMEM
    # variances (0.110 -> 33.17%, 0.112 -> 33.47%, 0.919 -> 95.86%) and match
    # the published Figure 3 VPC spread (see vignette Assumptions and deviations).
    etalcl     ~ 0.110025       # Table 5, IIVCL = 33.17% (RSE 110.00%); omega^2 = 0.3317^2 (exact log-normal log(CV^2+1) = 0.1044)
    etalvc     ~ 0.112024       # Table 5, IIVVc = 33.47% (RSE 220.00%); omega^2 = 0.3347^2 (exact log-normal log(CV^2+1) = 0.1062)
    etalka     ~ 0.918914       # Table 5, IIVKa = 95.86% (RSE 54.00%); omega^2 = 0.9586^2 (exact log-normal log(CV^2+1) = 0.6518)
    # Remaining PK parameters (CLD, VP, F) carried constant 15% CV
    # (omega^2 = 0.0225) for SAEM MU-referencing (Sections 2.6.3 and 3.4.2).
    etalq      ~ fixed(0.0225)  # Sections 2.6.3 and 3.4.2, remaining PK IIV omega^2 = 0.0225 (15% CV)
    etalvp     ~ fixed(0.0225)  # Sections 2.6.3 and 3.4.2, remaining PK IIV omega^2 = 0.0225 (15% CV)
    etalfdepot ~ fixed(0.0225)  # Sections 2.6.3 and 3.4.2, remaining PK IIV omega^2 = 0.0225 (15% CV)

    # Residual variability -- proportional error model (Section 3.4.2, Table 5).
    propSd <- 0.2423; label("Proportional residual error (fraction)")              # Table 5, Proportional = 24.23% (RSE 21.47%)
  })

  model({
    # Individual PK parameters (exponential IIV / linear MU-referencing; Section 2.6.3).
    cl     <- exp(lcl     + etalcl)
    vc     <- exp(lvc     + etalvc)
    q      <- exp(lq      + etalq)
    vp     <- exp(lvp     + etalvp)
    fdepot <- exp(lfdepot + etalfdepot)
    ka     <- exp(lka     + etalka)

    # Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # Two-compartment ODE system with first-order IM absorption and linear
    # elimination from central (Sections 2.6.3 and 3.4.2).
    # Dose IV into 'central' (cmt = 'central') and IM into 'depot' (cmt = 'depot').
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Intramuscular bioavailability on depot compartment (Table 5).
    f(depot) <- fdepot

    # Plasma concentration (mg / L == ug / mL) and proportional residual error.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
