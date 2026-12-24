Darlow_2025_posaconazole_olorofim_nih4215_mouse <- function() {
  description <- "Preclinical (mouse, CD-1). QSP semi-mechanistic PK-PD interaction model of the antifungal combination posaconazole (oral) and olorofim (intravenous) against invasive pulmonary aspergillosis in neutropenic mice, challenge strain NIH4215 (triazole wild type) (posaconazole MIC 0.125 mg/L, olorofim MIC 0.03 mg/L). Serum galactomannan index is the pharmacodynamic endpoint. Two linear two-compartment PK submodels (posaconazole: first-order oral absorption into the central compartment; olorofim: IV into central_olorofim) drive a logistic galactomannan growth state with a maximum-effect kill term. The drug interaction follows Greco's universal-response-surface model (Eqs 6a-6d): the composite effect term XM is the root of an unclosed Greco equation (the authors solved it by Nelder-Mead; here it is solved by a fixed-iteration bracketed bisection on the bounded effect fraction effFrac = XM/(1+XM)), and the fungal kill rate is kkill*effFrac. The interaction parameter greco_int is negative for this strain, i.e. the combination is pharmacodynamically antagonistic. Its predicted galactomannan under combination is higher (less suppression) than the olorofim monotherapy arm, yet both agents are active against this strain so the combination still suppresses more than either monotherapy (Figure 5). All parameters are the Table 1 Pmetrics NPAG population mean estimates; no inter-individual or residual variability model is reported, so the galactomannan residual SD is fixed to zero (deterministic typical-value predictions)."
  reference <- paste(
    "Darlow CA, Johnson A, McEntee L, Kolamunnage-Dona R, Rex JH, Hope WW.",
    "Antagonistic interaction between posaconazole and olorofim in a murine",
    "model of invasive pulmonary aspergillosis.",
    "J Antimicrob Chemother. 2025;80(11):3150-3159. doi:10.1093/jac/dkaf355.",
    "Structural equations 1-6d (Materials and methods) and Table 1 Pmetrics",
    "NPAG population means, challenge strain NIH4215 (triazole wild type).",
    sep = " "
  )
  vignette <- "Darlow_2025_posaconazole_olorofim_aspergillosis"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Six paper-mechanistic states: two linear PK submodels plus the
  # galactomannan growth state. depot/central/peripheral1 carry posaconazole
  # (X1-X3); central_olorofim/peripheral1_olorofim carry olorofim (X4-X5);
  # galactomannan is the serum GM index (X6), a dimensionless ELISA readout.
  dosing <- c("depot", "central_olorofim")

  compartmentData <- list(
    depot = list(analyte = "posaconazole", units = "mg", specimen = "not applicable", verified = TRUE),
    central = list(analyte = "posaconazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "posaconazole", units = "mg", specimen = "tissue", verified = TRUE),
    central_olorofim = list(analyte = "olorofim", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_olorofim = list(analyte = "olorofim", units = "mg", specimen = "tissue", verified = TRUE),
    galactomannan = list(
      analyte = "serum galactomannan index (fungal-burden proxy)",
      units = "index (unitless)",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (CD-1, neutropenic)",
    n_subjects = NA_integer_,
    disease_state = paste(
      "Neutropenic male CD-1 mice (25-30 g) with invasive pulmonary aspergillosis,",
      "challenged intranasally with Aspergillus fumigatus NIH4215 (triazole wild type).",
      "Immunosuppression by cyclophosphamide and cortisone acetate; treatment 6-78 h",
      "post-inoculation."
    ),
    dose_range = paste(
      "PD arms: olorofim 4 or 8 mg/kg q8h IV and posaconazole 10 mg/kg q24h p.o.,",
      "alone and in combination (PK study also 12-15 mg/kg olorofim, 5-15 mg/kg posaconazole)."
    ),
    notes = paste(
      "Combined PK and PD data fitted in Pmetrics (NPAG) to a Greco interaction model;",
      "independent fits per challenge strain. Parameters are Table 1 population means.",
      "Monte Carlo simulations of humanised regimens (posaconazole 400 mg q24h,",
      "olorofim 90 mg q12h) used the same murine PK parameters with an exposure-matched",
      "dosing schedule that the paper does not tabulate; see the vignette Errata."
    )
  )

  ini({
    # ---- Posaconazole PK (Table 1, Eqs 1-3) -----------------------------
    lka <- fixed(log(0.515))
    label("Posaconazole first-order oral absorption rate (1/h)") # Table 1 Ka
    lcl <- fixed(log(0.0037))
    label("Posaconazole central clearance (L/h)") # Table 1 CL1
    lvc <- fixed(log(0.016))
    label("Posaconazole central volume of distribution (L)") # Table 1 V1
    lk12 <- fixed(log(6.34))
    label("Posaconazole central-to-peripheral rate constant (1/h)") # Table 1 KCP1
    lk21 <- fixed(log(3.16))
    label("Posaconazole peripheral-to-central rate constant (1/h)") # Table 1 KPC1

    # ---- Olorofim PK (Table 1, Eqs 4-5) ---------------------------------
    lcl_olorofim <- fixed(log(0.0062))
    label("Olorofim central clearance (L/h)") # Table 1 CL2
    lvc_olorofim <- fixed(log(0.026))
    label("Olorofim central volume of distribution (L)") # Table 1 V2
    lk12_olorofim <- fixed(log(1.13))
    label("Olorofim central-to-peripheral rate constant (1/h)") # Table 1 KCP2
    lk21_olorofim <- fixed(log(0.534))
    label("Olorofim peripheral-to-central rate constant (1/h)") # Table 1 KPC2

    # ---- Fungal growth / kill (Table 1, Eq 6a) --------------------------
    lkgrow <- fixed(log(0.199))
    label("Fungal (galactomannan) growth rate constant (1/h)") # Table 1 Kg
    lpopmax <- fixed(log(7.49))
    label("Logistic carrying-capacity galactomannan index (unitless)") # Table 1 POPmax
    lkkill <- fixed(log(0.38))
    label("Maximal drug-induced fungal kill rate (1/h)") # Table 1 Kk
    lrbase <- fixed(log(0.217))
    label("Baseline galactomannan index at inoculation (unitless)") # Table 1 IC

    # ---- Greco interaction (Table 1, Eqs 6b-6d) -------------------------
    lec50 <- fixed(log(24.42))
    label("Posaconazole concentration for 50% of maximal effect (mg/L)") # Table 1 E501
    lec50_olorofim <- fixed(log(16.21))
    label("Olorofim concentration for 50% of maximal effect (mg/L)") # Table 1 E502
    hill <- fixed(0.281)
    label("Posaconazole Hill coefficient (unitless)") # Table 1 H1
    hill_olorofim <- fixed(0.162)
    label("Olorofim Hill coefficient (unitless)") # Table 1 H2
    greco_int <- fixed(-11.87)
    label("Greco interaction term; negative = antagonism (unitless)") # Table 1 alpha

    # ---- Residual error --------------------------------------------------
    addSd <- fixed(0)
    label("Additive residual SD on the galactomannan index (unitless)") # no residual model reported; see vignette Errata
  })

  model({
    # Back-transform the log-scale structural parameters.
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    cl_olorofim <- exp(lcl_olorofim)
    vc_olorofim <- exp(lvc_olorofim)
    k12_olorofim <- exp(lk12_olorofim)
    k21_olorofim <- exp(lk21_olorofim)
    kgrow <- exp(lkgrow)
    popmax <- exp(lpopmax)
    kkill <- exp(lkkill)
    rbase <- exp(lrbase)
    ec50 <- exp(lec50)
    ec50_olorofim <- exp(lec50_olorofim)

    # Plasma concentrations driving the pharmacodynamic effect.
    Cc <- central / vc
    Cc_olorofim <- central_olorofim / vc_olorofim
    u1 <- Cc / ec50
    u2 <- Cc_olorofim / ec50_olorofim

    # Greco universal-response-surface exponents (Eq 6d): XM enters each term
    # as XM^(-1/hill); the single-drug limits (Eqs 6b/6c) are XM = (C/EC50)^hill.
    p1 <- -1 / hill
    p2 <- -1 / hill_olorofim
    p3 <- -(1 / hill + 1 / hill_olorofim) / 2

    # Solve the unclosed Greco response-surface equation (Eq 6d) for the
    # bounded effect fraction effFrac = XM / (1 + XM) in (0, 1) by a
    # fixed-iteration bracketed bisection (the authors used Nelder-Mead).
    # G(effFrac) = u1*XM^p1 + u2*XM^p2 + greco_int*u1*u2*XM^p3 - 1 falls from
    # +Inf at effFrac -> 0 (a drug present) to -1 at effFrac -> 1, so it has a
    # single root; with no drug every G < 0 and effFrac collapses to ~0 (pure
    # logistic growth, no kill). The single-drug limits (Eqs 6b/6c) are
    # recovered because the surviving term gives XM = (C/EC50)^hill.
    flo <- 1e-6
    fhi <- 0.999999
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    fm <- 0.5 * (flo + fhi)
    xm <- fm / (1 - fm)
    gint <- u1 * xm^p1 + u2 * xm^p2 + greco_int * u1 * u2 * xm^p3 - 1
    flo <- ifelse(gint > 0, fm, flo)
    fhi <- ifelse(gint > 0, fhi, fm)
    effFrac <- 0.5 * (flo + fhi)

    # Posaconazole two-compartment PK with first-order oral absorption.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot -
      (cl / vc + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Olorofim two-compartment PK (IV into the central compartment).
    d/dt(central_olorofim) <- -(cl_olorofim / vc_olorofim + k12_olorofim) *
      central_olorofim + k21_olorofim * peripheral1_olorofim
    d/dt(peripheral1_olorofim) <- k12_olorofim * central_olorofim -
      k21_olorofim * peripheral1_olorofim

    # Galactomannan index: logistic growth suppressed by the combined kill.
    d/dt(galactomannan) <- galactomannan *
      (kgrow * (1 - galactomannan / popmax) - kkill * effFrac)
    galactomannan(0) <- rbase

    # Observables: the two plasma concentrations (Figure 3) and the
    # galactomannan-index state (Figures 1, 2, 5, 6), which carries the
    # residual error.
    galactomannan ~ add(addSd)
  })
}
