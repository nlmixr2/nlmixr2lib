Dickinson_2025_diclofenac <- function() {
  description <- "Three-compartment intravenous disposition PK model for diclofenac, used as the systemic PK layer of a Surge Dose physiologically based biopharmaceutics model (Dickinson 2025). Linear elimination from the central compartment with two peripheral compartments. Structural parameters are the diclofenac IV disposition estimates of Willis 1979 as reproduced and applied in Dickinson 2025 Table 1. Deterministic single-subject model: no between-subject variability or residual error is reported. The GastroPlus absorption (ACAT) layer that predicts oral Surge Dose food effects is a modelling-platform output and is NOT part of this model; see the vignette."
  reference <- paste(
    "Dickinson H, Jiang Z, Dickinson PA, Wilding IR, Elliott GA.",
    "Surge Dose Formulations of NSAIDs Provide for Ultra-Rapid and Consistent Drug Absorption",
    "in Both the Fasted and Fed State as Predicted by Physiologically Based Biopharmaceutics Modelling.",
    "Pharmaceutics. 2025;17(6):708. doi:10.3390/pharmaceutics17060708.",
    "Structural IV disposition parameters from",
    "Willis JV, Kendall MJ, Flinn RM, Thornhill DP, Welling PG.",
    "The pharmacokinetics of diclofenac sodium following intravenous and oral administration.",
    "Eur J Clin Pharmacol. 1979;16(6):405-410. doi:10.1007/BF00568201.",
    sep = " "
  )
  vignette <- "Dickinson_2025_NSAID_surgedose"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("central")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. central holds the diclofenac amount in plasma; the two
  # peripheral compartments hold tissue-distributed amounts. verified against
  # the supplement differential equations (Eqs S3, S4, S5).
  compartmentData <- list(
    central = list(analyte = "diclofenac", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "diclofenac", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "Healthy adult volunteers",
    weight_range = "63.4 kg reference body weight (Dickinson 2025 Table 1, from Willis 1979)",
    dose_range = "50 mg diclofenac (the simulated intravenous dose)",
    notes = paste(
      "Systemic IV disposition layer of a diclofenac Surge Dose PBBM.",
      "Structural parameters are the Willis 1979 intravenous diclofenac",
      "disposition estimates as reproduced in Dickinson 2025 Table 1 and used",
      "as the GastroPlus IV PK input. The absolute central volume is derived",
      "from the reported Vc = 0.039 L/kg and the 63.4 kg reference body weight",
      "(0.039 * 63.4 = 2.473 L); clearance 21.02 L/h is reported directly and",
      "is consistent with the reported Ke = 8.5 1/h (21.02 / 2.473 = 8.50).",
      "No between-subject variability or residual error was reported for this",
      "deterministic single-subject disposition model.",
      sep = " "
    )
  )

  ini({
    # Structural IV disposition parameters. Dickinson 2025 Table 1 ('Initial
    # settings of the diclofenac PBBM model'), reference [15] = Willis 1979.
    # Micro-constants K12/K21/K13/K31 and clearance are reported directly;
    # the central volume is reported per kg and converted to the absolute
    # value with the 63.4 kg reference body weight (Table 1). Peripheral
    # volumes and intercompartmental clearances are back-calculated from the
    # reported micro-constants (Q = k * Vc; Vp = Q / k_out), which reproduces
    # the supplement differential equations (Eqs S3-S5) exactly.
    # Deterministic single-subject model: no IIV / RUV reported.
    lcl <- log(21.02)
    label("Clearance; CL (L/h)") # Table 1: CL = 21.02 L/h
    lvc <- log(0.039 * 63.4)
    label("Central volume of distribution; Vc (L)") # Table 1: Vc = 0.039 L/kg * 63.4 kg = 2.473 L; consistent with Ke = CL/Vc = 8.5 1/h
    lvp <- log((5.5 * 0.039 * 63.4) / 5.2)
    label("First peripheral volume of distribution; Vp (L)") # Table 1: Vp1 = Q1/K21 = (K12*Vc)/K21 = (5.5*2.473)/5.2 = 2.615 L
    lvp2 <- log((2.6 * 0.039 * 63.4) / 0.8)
    label("Second peripheral volume of distribution; Vp2 (L)") # Table 1: Vp2 = Q2/K31 = (K13*Vc)/K31 = (2.6*2.473)/0.8 = 8.036 L
    lq <- log(5.5 * 0.039 * 63.4)
    label("First intercompartmental clearance; Q (L/h)") # Table 1: Q1 = K12*Vc = 5.5*2.473 = 13.60 L/h
    lq2 <- log(2.6 * 0.039 * 63.4)
    label("Second intercompartmental clearance; Q2 (L/h)") # Table 1: Q2 = K13*Vc = 2.6*2.473 = 6.429 L/h

    # Residual error not reported: Dickinson 2025 uses this disposition model
    # deterministically as a PBBM input (Figure 2 overlays the simulated
    # profile on digitised data). Encoded as fixed(0) so provenance of the
    # missing RUV is preserved.
    propSd <- fixed(0)
    label("Proportional residual SD; 0 -- not reported in the source (fraction)")
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    vp2 <- exp(lvp2)
    q <- exp(lq)
    q2 <- exp(lq2)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # Supplement Eqs S3-S5 (central holds amount; Concentration = central/Vc,
    # Eq S9). Dose enters central (Eq S6).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
