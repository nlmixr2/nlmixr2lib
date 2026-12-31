Dickinson_2025_ibuprofen <- function() {
  description <- "Two-compartment intravenous disposition PK model for racemic ibuprofen, used as the systemic PK layer of a Surge Dose physiologically based biopharmaceutics model (Dickinson 2025). Linear elimination from the central compartment with one peripheral compartment. Structural parameters were fitted by the authors to digitised summed R/S-ibuprofen intravenous concentrations (Chassard 2004) using R, and are reported in Dickinson 2025 Table 6 with 95% confidence intervals. Deterministic single-subject model: no between-subject variability or residual error is reported. The GastroPlus absorption (ACAT) layer that predicts oral Surge Dose food effects is a modelling-platform output and is NOT part of this model; see the vignette."
  reference <- paste(
    "Dickinson H, Jiang Z, Dickinson PA, Wilding IR, Elliott GA.",
    "Surge Dose Formulations of NSAIDs Provide for Ultra-Rapid and Consistent Drug Absorption",
    "in Both the Fasted and Fed State as Predicted by Physiologically Based Biopharmaceutics Modelling.",
    "Pharmaceutics. 2025;17(6):708. doi:10.3390/pharmaceutics17060708.",
    "Intravenous data digitised from",
    "Chassard D, Geneteau A, Gualano V, Brault M.",
    "Bioequivalence Study of Two Ibuprofen Formulations Administered Intravenously in Healthy Male Volunteers.",
    "Clin Drug Investig. 2004;24(12):739-747. doi:10.2165/00044011-200424120-00005.",
    sep = " "
  )
  vignette <- "Dickinson_2025_NSAID_surgedose"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("central")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. central holds the ibuprofen amount in plasma; the
  # peripheral compartment holds the tissue-distributed amount. verified
  # against the supplement differential equations (Eqs S2, S4).
  compartmentData <- list(
    central = list(analyte = "ibuprofen", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ibuprofen", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "Healthy adult volunteers",
    weight_range = "71.8 kg reference body weight (Dickinson 2025 Table 2, from Chassard 2004)",
    dose_range = "Fitted to a 2.5 mg/kg R/S-ibuprofen intravenous dose (Chassard 2004); the simulated Surge Dose oral dose is 400 mg",
    notes = paste(
      "Systemic IV disposition layer of an ibuprofen Surge Dose PBBM.",
      "One- and two-compartment models were fitted in R to the digitised sum of",
      "R- and S-ibuprofen intravenous concentrations (Chassard 2004); the",
      "two-compartment fit is reported in Dickinson 2025 Table 6 with 95% CIs.",
      "Clearance and volume are reported per kg; absolute values use the 71.8 kg",
      "reference body weight (Table 2). No between-subject variability or",
      "residual error was reported for this deterministic single-subject model.",
      sep = " "
    )
  )

  ini({
    # Structural IV disposition parameters. Dickinson 2025 Table 6 ('Ibuprofen
    # two-compartment human PK model parameters estimate with 95% CI'), fitted
    # by the authors to digitised Chassard 2004 intravenous data. Clearance and
    # volume are reported per kg and converted to absolute values with the
    # 71.8 kg reference body weight (Table 2). Peripheral volume and
    # intercompartmental clearance are back-calculated from the reported
    # micro-constants (Q = K12 * Vc; Vp = Q / K21), reproducing the supplement
    # differential equations (Eqs S2, S4) exactly.
    # Deterministic single-subject model: no IIV / RUV reported.
    lcl <- log(0.0466 * 71.8)
    label("Clearance; CL (L/h)") # Table 6: CL = 0.0466 L/h/kg * 71.8 kg = 3.346 L/h
    lvc <- log(0.0742 * 71.8)
    label("Central volume of distribution; Vc (L)") # Table 6: V = 0.0742 L/kg * 71.8 kg = 5.328 L
    lvp <- log((0.813 * 0.0742 * 71.8) / 1.23)
    label("Peripheral volume of distribution; Vp (L)") # Table 6: Vp = Q/K21 = (K12*Vc)/K21 = (0.813*5.328)/1.23 = 3.521 L
    lq <- log(0.813 * 0.0742 * 71.8)
    label("Intercompartmental clearance; Q (L/h)") # Table 6: Q = K12*Vc = 0.813*5.328 = 4.331 L/h

    # Residual error not reported: Dickinson 2025 uses this disposition model
    # deterministically as a PBBM input (Figure S2 overlays the fit on the
    # digitised data). Encoded as fixed(0) so provenance of the missing RUV is
    # preserved.
    propSd <- fixed(0)
    label("Proportional residual SD; 0 -- not reported in the source (fraction)")
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Supplement Eqs S2, S4 (central holds amount; Concentration = central/V,
    # Eq S9). Dose enters central (Eq S6).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
