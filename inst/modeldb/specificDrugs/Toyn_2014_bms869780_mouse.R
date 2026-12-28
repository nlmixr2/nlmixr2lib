Toyn_2014_bms869780_mouse <- function() {
  description <- paste(
    "Preclinical (3xTg transgenic mouse). Sequential WinNonlin PK/PD model of",
    "the gamma-secretase modulator BMS-869780: a one-compartment oral PK model",
    "with first-order absorption and elimination drives an indirect-response",
    "(inhibition-of-synthesis, Dayneka-Garg-Jusko model I) model of brain",
    "Abeta1-42 lowering. Plasma BMS-869780 inhibits the zero-order production of",
    "brain Abeta1-42, which is expressed as a percentage of the drug-free",
    "baseline (R0 = 100%). The absorption rate constant is dose-dependent",
    "(0.11 1/h at 30 mg/kg, 0.046 1/h at 100 mg/kg). Naive-pooled mean-profile",
    "fit; no between-animal variability or residual error was reported.",
    "Note: Table 2 prints V/F = 1.94 L/kg, but reproducing the authors' own",
    "Figure 8 and Table 3 requires V = 1.94 L/kg with F = 0.50 (effective",
    "V/F = 3.88 L/kg); see the vignette Errata.",
    sep = " "
  )
  reference <- paste(
    "Toyn JH, Thompson LA, Lentz KA, Meredith JE, Burton CR, Sankaranarayanan S,",
    "Guss V, Hall T, Iben LG, Krause CM, Krause R, Lin XA, Pierdomenico M,",
    "Polson C, Robertson AS, Denton RR, Grace JE, Morrison J, Raybon J, Zhuo X,",
    "Snow K, Padmanabha R, Agler M, Esposito K, Harden D, Prack M, Varma S,",
    "Wong V, Zhu Y, Zvyaga T, Gerritz S, Marcin LR, Higgins MA, Shi J, Wei C,",
    "Cantone JL, Drexler DM, Macor JE, Olson RE, Ahlijanian MK, Albright CF.",
    "Identification and Preclinical Pharmacology of the gamma-Secretase",
    "Modulator BMS-869780. Int J Alzheimers Dis. 2014;2014:431858.",
    "doi:10.1155/2014/431858",
    sep = " "
  )
  vignette <- "Toyn_2014_bms869780"

  units <- list(time = "h", dosing = "mg/kg", concentration = "nM")

  # Molecular weight is used only to convert the per-kg plasma amount into the
  # nM concentration scale on which the figures and IC50 are reported.
  paper_specific_parameters <- character(0)

  # Brain Abeta1-42, as a percentage of the drug-free baseline, is a turnover
  # state that is not a canonical compartment.
  paper_specific_compartments <- c("abeta42")

  covariateData <- list(
    DOSE_HIGH = list(
      description = paste(
        "High-dose indicator selecting the dose-dependent absorption rate",
        "constant. 1 = 100 mg/kg (Ka2 = 0.046 1/h); 0 = 30 mg/kg",
        "(Ka1 = 0.11 1/h)."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Table 2 reports two absorption rate constants for the mouse, one per",
        "oral dose level: Ka1 (30 mg/kg) = 0.11 1/h and Ka2 (100 mg/kg) =",
        "0.046 1/h. Set DOSE_HIGH = 1 for the 100 mg/kg cohort and 0 for the",
        "30 mg/kg cohort. Time-fixed per animal."
      ),
      source_name = "dose"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "BMS-869780", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "BMS-869780", units = "mg/kg", specimen = "plasma", verified = TRUE),
    abeta42 = list(
      analyte = "amyloid-beta 1-42",
      units = "% of baseline",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (3xTg transgenic, female)",
    disease_state = "triple-transgenic amyloid deposition (3xTg; human APP Swedish, presenilin-1 M146V, tau P301L)",
    age_median = "3 months",
    dose_range = "30 and 100 mg/kg BMS-869780, single oral gavage dose",
    regions = "Bristol-Myers Squibb",
    notes = paste(
      "Naive-pooled mean-profile PK/PD fit in WinNonlin (Pharsight). Brain and",
      "plasma were sampled from groups of animals at 3, 5, 8, 16 and 24 h after",
      "a single oral dose. Table 2 'CV (%)' is the parameter-estimate",
      "coefficient of variation (%RSE), not between-animal variability; no IIV",
      "or residual SD was reported. In vivo plasma IC50 for brain Abeta1-42 was",
      "3979 nM (4.0 uM in the text)."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # BMS-869780 pharmacokinetics (Table 2). One-compartment oral model
    # parameterised directly as an elimination rate constant Kel and an
    # apparent volume. Table 2 labels the volume 'V/F = 1.94 L/kg', but
    # reproducing the authors' own Figure 8 plasma curve and Table 3 AUC
    # requires V = 1.94 L/kg with a fixed F = 0.50 (effective V/F = 3.88
    # L/kg, consistent with the Table 4 rat IV Vss = 1.8 L/kg and PO
    # F = 54%). See the vignette Errata.
    # ------------------------------------------------------------------
    lkel <- log(0.28); label("Elimination rate constant Kel (1/h)") # Table 2 mouse 'Kel' = 0.28 1/h (CV 44.1% RSE)
    lvc <- log(1.94); label("Apparent volume of distribution V (L/kg)") # Table 2 mouse 'V/F' = 1.94 L/kg (CV 48.3% RSE); see Errata: encoded as V with F = 0.50
    lka <- log(0.11); label("Absorption rate constant Ka, 30 mg/kg (1/h)") # Table 2 mouse 'Ka1 (30 mg/kg)' = 0.11 1/h (CV 29.8% RSE)
    lka_highdose <- log(0.046); label("Absorption rate constant Ka, 100 mg/kg (1/h)") # Table 2 mouse 'Ka2 (100 mg/kg)' = 0.046 1/h (CV 30.0% RSE)

    # F fixed at 0.50, inferred from the 2.00x Figure 8 / Table 3 mismatch and
    # consistent with Table 4 (rat IV Vss = 1.8 L/kg, PO F = 54%). Non-paper
    # value; see Errata.
    lfdepot <- fixed(log(0.5)); label("Oral bioavailability F (fraction)") # inferred from Fig. 8 / Table 3 (2.00x) and Table 4; not printed in Table 2

    mw <- fixed(452.92); label("BMS-869780 molecular weight (g/mol)") # C23H22ClFN6O; LC-MS/MS [M+H]+ = m/z 453 (Section 2.13)

    # ------------------------------------------------------------------
    # Brain Abeta1-42 indirect response (Table 2). Inhibition of synthesis
    # (Dayneka-Garg-Jusko model I). Baseline R0 = 100% and the zero-order
    # production rate Kin = Kout * R0 (reported as 'Calculated').
    # ------------------------------------------------------------------
    lkout <- log(0.72); label("Brain Abeta1-42 loss rate constant Kout (1/h)") # Table 2 mouse 'KOUT' = 0.72 1/h (CV 24.9% RSE)
    lic50 <- log(3979); label("Plasma IC50 for brain Abeta1-42 production (nM)") # Table 2 mouse 'IC50' = 3979 nM (CV 9.16% RSE)
    imax <- fixed(1); label("Maximum fractional inhibition of Abeta1-42 production (fraction)") # Table 2 mouse 'Imax' = 1 (Fixed)
    rbase <- fixed(100); label("Baseline brain Abeta1-42 level R0 (%)") # Table 2 mouse 'R0' = 100 (Fixed)

    # Naive-pooled mean-profile fit; no residual error reported (see Errata).
    propSd <- fixed(0); label("Proportional residual SD on plasma BMS-869780; 0 -- not reported (fraction)")
    propSd_abeta42 <- fixed(0); label("Proportional residual SD on brain Abeta1-42; 0 -- not reported (fraction)")
  })

  model({
    kel <- exp(lkel)
    vc <- exp(lvc)
    fdepot <- exp(lfdepot)
    # Dose-dependent absorption: Ka1 at 30 mg/kg, Ka2 at 100 mg/kg.
    ka <- exp(lka + (lka_highdose - lka) * DOSE_HIGH)

    kout <- exp(lkout)
    ic50 <- exp(lic50)
    # Kin = Kout * R0 ('Calculated' in Table 2): 0.72 * 100 = 72 %/h.
    kin <- kout * rbase

    # Plasma concentration in nM: amount (mg/kg) / V (L/kg) = mg/L, then
    # /MW (g/mol) * 1e6 -> nM.
    Cc <- central / vc / mw * 1e6

    # Inhibition of synthesis (Imax = 1).
    inh <- imax * Cc / (ic50 + Cc)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    d/dt(abeta42) <- kin * (1 - inh) - kout * abeta42
    abeta42(0) <- rbase

    f(depot) <- fdepot

    Cc ~ prop(propSd)
    abeta42 ~ prop(propSd_abeta42)
  })
}
