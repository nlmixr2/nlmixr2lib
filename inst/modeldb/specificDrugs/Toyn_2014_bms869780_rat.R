Toyn_2014_bms869780_rat <- function() {
  description <- paste(
    "Preclinical (Sprague-Dawley rat). Sequential WinNonlin PK/PD model of the",
    "gamma-secretase modulator BMS-869780: a one-compartment oral PK model with",
    "first-order absorption and elimination drives an indirect-response",
    "(inhibition-of-synthesis, Dayneka-Garg-Jusko model I) model of brain",
    "Abeta1-42 lowering. Plasma BMS-869780 inhibits the zero-order production of",
    "brain Abeta1-42, which is expressed as a percentage of the drug-free",
    "baseline (R0 = 100%). Naive-pooled mean-profile fit at 10 mg/kg oral; no",
    "between-animal variability or residual error was reported.",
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

  # Brain Abeta1-42, as a percentage of the drug-free baseline, is a turnover
  # state that is not a canonical compartment.
  paper_specific_compartments <- c("abeta42")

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
    species = "rat (Sprague-Dawley, female)",
    disease_state = "wild-type (endogenous rat brain Abeta1-42)",
    age_range = "8-12 weeks",
    dose_range = "10 mg/kg BMS-869780, single oral gavage dose",
    regions = "Bristol-Myers Squibb",
    notes = paste(
      "Naive-pooled mean-profile PK/PD fit in WinNonlin (Pharsight). Brain and",
      "plasma were sampled from groups of animals at 3, 5, 8, 16 and 24 h after",
      "a single 10 mg/kg oral dose. Table 2 'CV (%)' is the parameter-estimate",
      "coefficient of variation (%RSE), not between-animal variability; no IIV",
      "or residual SD was reported. In vivo plasma IC50 for brain Abeta1-42 was",
      "1892 nM (1.9 uM in the text). The 3 mg/kg once-daily steady-state",
      "prediction in Table 3 uses these same parameters."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # BMS-869780 pharmacokinetics (Table 2). One-compartment oral model
    # parameterised directly as Kel and an apparent volume. Table 2 labels
    # the volume 'V/F = 1.94 L/kg', but reproducing the authors' own
    # Figure 8 plasma curve and Table 3 AUC requires V = 1.94 L/kg with a
    # fixed F = 0.50 (effective V/F = 3.88 L/kg, consistent with the
    # Table 4 rat IV Vss = 1.8 L/kg and PO F = 54%). See the vignette Errata.
    # ------------------------------------------------------------------
    lkel <- log(0.10); label("Elimination rate constant Kel (1/h)") # Table 2 rat 'Kel' = 0.10 1/h (CV 48.4% RSE)
    lvc <- log(1.94); label("Apparent volume of distribution V (L/kg)") # Table 2 rat 'V/F' = 1.94 L/kg (CV 43.8% RSE); see Errata: encoded as V with F = 0.50
    lka <- log(0.19); label("Absorption rate constant Ka, 10 mg/kg (1/h)") # Table 2 rat 'Ka1 (10 mg/kg)' = 0.19 1/h (CV 56.0% RSE)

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
    lkout <- log(0.48); label("Brain Abeta1-42 loss rate constant Kout (1/h)") # Table 2 rat 'KOUT' = 0.48 1/h (CV 51.4% RSE)
    lic50 <- log(1892); label("Plasma IC50 for brain Abeta1-42 production (nM)") # Table 2 rat 'IC50' = 1892 nM (CV 26.4% RSE)
    imax <- fixed(1); label("Maximum fractional inhibition of Abeta1-42 production (fraction)") # Table 2 rat 'Imax' = 1 (Fixed)
    rbase <- fixed(100); label("Baseline brain Abeta1-42 level R0 (%)") # Table 2 rat 'R0' = 100 (Fixed)

    # Naive-pooled mean-profile fit; no residual error reported (see Errata).
    propSd <- fixed(0); label("Proportional residual SD on plasma BMS-869780; 0 -- not reported (fraction)")
    propSd_abeta42 <- fixed(0); label("Proportional residual SD on brain Abeta1-42; 0 -- not reported (fraction)")
  })

  model({
    kel <- exp(lkel)
    vc <- exp(lvc)
    fdepot <- exp(lfdepot)
    ka <- exp(lka)

    kout <- exp(lkout)
    ic50 <- exp(lic50)
    # Kin = Kout * R0 ('Calculated' in Table 2): 0.48 * 100 = 48 %/h.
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
