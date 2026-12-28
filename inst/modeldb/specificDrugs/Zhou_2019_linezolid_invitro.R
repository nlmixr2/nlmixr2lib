Zhou_2019_linezolid_invitro <- function() {
  description <- paste0(
    "In vitro (methicillin-resistant Staphylococcus aureus, MRSA). ",
    "Static sigmoidal (Hill) concentration-effect model of linezolid ",
    "potency against ten well-characterized MRSA clinical/animal ",
    "isolates, six carrying the oxazolidinone-resistance gene cfr and ",
    "four cfr-negative, tested with and without a fixed 0.5 x MIC ",
    "concentration of rifampicin (Zhou 2019). Bacterial growth after ",
    "16 h of exposure, normalised to the no-drug control, follows the ",
    "inhibitory Hill equation growth = E0 / (1 + (C/EC50)^N) where C is ",
    "the linezolid concentration (mg/L), E0 = 100% is the no-drug ",
    "control (the normalisation anchor), EC50 is the concentration ",
    "giving 50% of the maximal killing effect, and N is the Hill slope. ",
    "The maximal killing plateau is full growth inhibition (0%), so no ",
    "separate Emax parameter is estimated. EC50 and N are switched ",
    "per strain by BACT and per condition (linezolid alone vs linezolid ",
    "+ 0.5 x MIC rifampicin) by CONMED_RIFAMPICIN, reproducing the ",
    "20 per-strain GraphPad Prism fits of Supplementary Table S1; the ",
    "cfr-positive vs cfr-negative group means of Table 2 are the ",
    "per-group averages of these values. There is no pharmacokinetic ",
    "layer, no ODE dynamics (the linezolid state is a static bath ",
    "concentration) and no IIV: the between-strain SD reported in ",
    "Table 2 is the descriptive spread of independent per-strain fits, ",
    "not a fitted random effect. Combining rifampicin lowered the ",
    "linezolid EC50 roughly 3-6 fold irrespective of cfr status."
  )
  reference <- paste(
    "Zhou W, Niu D, Gao S, Zhong Q, Liu C, Liao X, Cao X, Zhang Z, Zhang Y,",
    "Shen H. Linezolid and Rifampicin Combination to Combat cfr-Positive",
    "Multidrug-Resistant MRSA in Murine Models of Bacteremia and Skin and",
    "Skin Structure Infection. Front Microbiol. 2019;10:3080.",
    "doi:10.3389/fmicb.2019.03080. PMID: 31993042. PMCID: PMC6971047.",
    "Hill concentration-effect equation: Materials and Methods, 'In vitro",
    "Concentration-Effect Relationship'. Per-strain EC50 and Hill slope N:",
    "Supplementary Table S1. cfr-positive / cfr-negative group means:",
    "Table 2. Group concentration-effect curves: Figure 1B (cfr-negative)",
    "and Figure 1C (cfr-positive).",
    sep = " "
  )
  vignette <- "Zhou_2019_linezolid"
  paper_specific_parameters <- c(
    "ec50Alone1",
    "ec50Alone10",
    "ec50Alone2",
    "ec50Alone3",
    "ec50Alone4",
    "ec50Alone5",
    "ec50Alone6",
    "ec50Alone7",
    "ec50Alone8",
    "ec50Alone9",
    "ec50Combo1",
    "ec50Combo10",
    "ec50Combo2",
    "ec50Combo3",
    "ec50Combo4",
    "ec50Combo5",
    "ec50Combo6",
    "ec50Combo7",
    "ec50Combo8",
    "ec50Combo9",
    "hillAlone1",
    "hillAlone10",
    "hillAlone2",
    "hillAlone3",
    "hillAlone4",
    "hillAlone5",
    "hillAlone6",
    "hillAlone7",
    "hillAlone8",
    "hillAlone9",
    "hillCombo1",
    "hillCombo10",
    "hillCombo2",
    "hillCombo3",
    "hillCombo4",
    "hillCombo5",
    "hillCombo6",
    "hillCombo7",
    "hillCombo8",
    "hillCombo9"
  )
  units <- list(
    time = "n/a (static 16 h endpoint concentration-effect assay; no time dimension)",
    dosing = "mg/L (static in vitro linezolid bath concentration placed in the linezolid state at time 0)",
    concentration = "growth (normalised bacterial growth, % of the no-drug control)"
  )

  # `linezolid` holds the static in vitro bath concentration (mg/L) placed
  # into the state at time 0; d/dt = 0 keeps it constant, following the
  # in-vitro convention of HernandezLozano_2025_apramycin_invitro.R
  # (Nielsen-lineage static bath concentration in a named state). It is the
  # only state and carries no dynamics: the model is an algebraic
  # concentration-effect readout, not a time-kill ODE.
  paper_specific_compartments <- c("linezolid")

  # The dose target is the static-concentration state rather than `depot` or
  # `central`.
  dosing <- c("linezolid")

  compartmentData <- list(
    linezolid = list(
      analyte = "linezolid",
      units = "mg/L",
      specimen = "administration site",
      verified = TRUE
    )
  )

  covariateData <- list(
    BACT = list(
      description = paste(
        "Bacterial-strain indicator selecting the linezolid EC50 and Hill",
        "slope N of the per-strain concentration-effect fit (Supplementary",
        "Table S1)."
      ),
      units = "(categorical)",
      type = "categorical",
      source_name = "MRSA strain (Supplementary Table S1 row label)",
      reference_category = NULL,
      notes = paste(
        "Integer codes assigned in Supplementary Table S1 row order; there",
        "is no reference level (each level selects its own EC50 / N pair",
        "rather than contributing a contrast). cfr-positive strains:",
        "1 = 161402 (ST764, t1084), 2 = 161494 (ST764, t1084),",
        "3 = N50 (ST764, t899), 4 = 6Y2C (ST398, t7829),",
        "5 = HYP6 (ST9, t899), 6 = N4-2 (ST9, t899).",
        "cfr-negative strains: 7 = 161400 (ST764, t1084),",
        "8 = 161813 (ST764, t1084), 9 = HYXC4 (ST398, t7880),",
        "10 = 2B3 (ST9, t899).",
        "The cfr gene is carried by codes 1-6 and absent from 7-10; the cfr",
        "status is a property of each strain, not a separately-varied",
        "experimental factor, so it is documented here rather than carried",
        "as its own column (the cfr-positive / cfr-negative group means of",
        "Table 2 are the averages of the corresponding per-strain values).",
        "Human clinical isolates (pulmonary infections): 161402, 161494,",
        "161400, 161813. Animal-origin isolates: N50, 6Y2C, HYP6, N4-2,",
        "HYXC4, 2B3."
      )
    ),
    CONMED_RIFAMPICIN = list(
      description = paste(
        "Concomitant rifampicin indicator: 1 = linezolid tested in the",
        "presence of a fixed 0.5 x MIC concentration of rifampicin,",
        "0 = linezolid alone."
      ),
      units = "(binary)",
      type = "binary",
      source_name = "Linezolid + 0.5 x MIC rifampicin (Supplementary Table S1 column group)",
      reference_category = "0 (linezolid alone)",
      notes = paste(
        "Here rifampicin is a pharmacodynamic combination partner tested in",
        "vitro at 0.5 x MIC of each strain (not an enzyme-induction DDI as",
        "in the register's clinical examples); it potentiates linezolid,",
        "lowering the EC50 by roughly 3-6 fold. The 0.5 x MIC rifampicin",
        "concentration differs per strain because each strain's rifampicin",
        "MIC differs (Table 1). The paired-condition design is switched",
        "jointly with BACT, following the BACT-plus-condition convention of",
        "HernandezLozano_2025_apramycin_invitro.R (BACT + PH_MEDIUM)."
      )
    )
  )

  population <- list(
    species = "in vitro (methicillin-resistant Staphylococcus aureus)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = paste(
      "Ten methicillin-resistant Staphylococcus aureus isolates: six",
      "cfr-positive (161402, 161494, N50, 6Y2C, HYP6, N4-2) and four",
      "cfr-negative (161400, 161813, HYXC4, 2B3), spanning MLST types ST764,",
      "ST398 and ST9. Four were human clinical pulmonary-infection isolates",
      "and six were of animal origin."
    ),
    system = paste(
      "Static concentration-effect assay: cation-adjusted Mueller Hinton",
      "broth inoculated to 10^6 CFU/mL, exposed to two-fold increasing",
      "linezolid concentrations from 0.015 to 32 mg/L with or without",
      "0.5 x MIC rifampicin, incubated 16 h at 37 C; growth read as",
      "absorbance at OD600 and normalised to the no-drug control."
    ),
    medium = "cation-adjusted Mueller Hinton broth",
    temperature = "37 C",
    duration = "16 h",
    starting_inoculum = "10^6 CFU/mL",
    concentration_range = "linezolid 0.015 to 32 mg/L (two-fold dilution series)",
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "The concentration-effect curves were fitted in GraphPad Prism 8 with",
      "the sigmoidal (variable-slope) Hill equation. R-squared of the",
      "per-strain fits ranged 0.91-0.99 (Supplementary Table S1). The",
      "rifampicin concentration used in the combination arm is strain",
      "specific (0.5 x each strain's rifampicin MIC, Table 1); it is not",
      "carried as a model input because the fitted EC50 / N already embed",
      "the potentiation. No residual-error magnitude and no between-strain",
      "random effect were reported, so the model carries typical values",
      "only."
    )
  )

  ini({
    # E0 is the no-drug control growth. Normalised to 100% by construction
    # (Methods: absorbance "normalized with the no drug control"), so it is
    # a structural anchor, not an estimated quantity.
    e0 <- fixed(100)
    label("Bacterial growth of the no-drug control, normalisation anchor (%)")

    # Residual error on the normalised-growth readout. No value is reported
    # in the paper or supplement, so held at 0 rather than invented; see the
    # vignette Assumptions and deviations.
    addSd_growth <- fixed(0)
    label("Additive residual SD on normalised growth; not reported (%)")

    # ---- Per-strain EC50 (mg/L) and Hill slope N (unitless) -------------
    # Supplementary Table S1, in row order. For each strain code 1-10 the
    # "Alone" pair is linezolid alone and the "Combo" pair is linezolid +
    # 0.5 x MIC rifampicin. EC50 is the linezolid concentration giving 50%
    # of the maximal killing effect; N is the Hill coefficient. Stored as
    # read (point estimates of independent GraphPad fits), not log-
    # transformed, because they are a fixed lookup rather than estimated
    # parameters carrying IIV. The group means of Table 2 are the per-group
    # averages of these values (verified: cfr+ alone mean 2.01, cfr+ combo
    # 0.34, cfr- alone 0.71, cfr- combo 0.21).

    # cfr-positive strains (codes 1-6)
    ec50Alone1 <- 3.35; label("Linezolid EC50, strain 161402 (cfr+), alone (mg/L)")              # Table S1, 161402, EC50 alone
    hillAlone1 <- 2.00; label("Hill slope N, strain 161402 (cfr+), alone (unitless)")            # Table S1, 161402, N alone
    ec50Combo1 <- 0.53; label("Linezolid EC50, strain 161402 (cfr+), + 0.5xMIC rifampicin (mg/L)")   # Table S1, 161402, EC50 combo
    hillCombo1 <- 4.22; label("Hill slope N, strain 161402 (cfr+), + 0.5xMIC rifampicin (unitless)") # Table S1, 161402, N combo

    ec50Alone2 <- 3.22; label("Linezolid EC50, strain 161494 (cfr+), alone (mg/L)")              # Table S1, 161494, EC50 alone
    hillAlone2 <- 6.26; label("Hill slope N, strain 161494 (cfr+), alone (unitless)")            # Table S1, 161494, N alone
    ec50Combo2 <- 0.52; label("Linezolid EC50, strain 161494 (cfr+), + 0.5xMIC rifampicin (mg/L)")   # Table S1, 161494, EC50 combo
    hillCombo2 <- 4.49; label("Hill slope N, strain 161494 (cfr+), + 0.5xMIC rifampicin (unitless)") # Table S1, 161494, N combo

    ec50Alone3 <- 1.43; label("Linezolid EC50, strain N50 (cfr+), alone (mg/L)")                 # Table S1, N50, EC50 alone
    hillAlone3 <- 3.53; label("Hill slope N, strain N50 (cfr+), alone (unitless)")               # Table S1, N50, N alone
    ec50Combo3 <- 0.21; label("Linezolid EC50, strain N50 (cfr+), + 0.5xMIC rifampicin (mg/L)")      # Table S1, N50, EC50 combo
    hillCombo3 <- 4.78; label("Hill slope N, strain N50 (cfr+), + 0.5xMIC rifampicin (unitless)")    # Table S1, N50, N combo

    ec50Alone4 <- 2.22; label("Linezolid EC50, strain 6Y2C (cfr+), alone (mg/L)")                # Table S1, 6Y2C, EC50 alone
    hillAlone4 <- 3.91; label("Hill slope N, strain 6Y2C (cfr+), alone (unitless)")              # Table S1, 6Y2C, N alone
    ec50Combo4 <- 0.39; label("Linezolid EC50, strain 6Y2C (cfr+), + 0.5xMIC rifampicin (mg/L)")     # Table S1, 6Y2C, EC50 combo
    hillCombo4 <- 4.70; label("Hill slope N, strain 6Y2C (cfr+), + 0.5xMIC rifampicin (unitless)")   # Table S1, 6Y2C, N combo

    ec50Alone5 <- 0.94; label("Linezolid EC50, strain HYP6 (cfr+), alone (mg/L)")                # Table S1, HYP6, EC50 alone
    hillAlone5 <- 4.57; label("Hill slope N, strain HYP6 (cfr+), alone (unitless)")              # Table S1, HYP6, N alone
    ec50Combo5 <- 0.21; label("Linezolid EC50, strain HYP6 (cfr+), + 0.5xMIC rifampicin (mg/L)")     # Table S1, HYP6, EC50 combo
    hillCombo5 <- 3.93; label("Hill slope N, strain HYP6 (cfr+), + 0.5xMIC rifampicin (unitless)")   # Table S1, HYP6, N combo

    ec50Alone6 <- 0.92; label("Linezolid EC50, strain N4-2 (cfr+), alone (mg/L)")                # Table S1, N4-2, EC50 alone
    hillAlone6 <- 3.40; label("Hill slope N, strain N4-2 (cfr+), alone (unitless)")              # Table S1, N4-2, N alone
    ec50Combo6 <- 0.14; label("Linezolid EC50, strain N4-2 (cfr+), + 0.5xMIC rifampicin (mg/L)")     # Table S1, N4-2, EC50 combo
    hillCombo6 <- 3.21; label("Hill slope N, strain N4-2 (cfr+), + 0.5xMIC rifampicin (unitless)")   # Table S1, N4-2, N combo

    # cfr-negative strains (codes 7-10)
    ec50Alone7 <- 0.61; label("Linezolid EC50, strain 161400 (cfr-), alone (mg/L)")             # Table S1, 161400, EC50 alone
    hillAlone7 <- 2.46; label("Hill slope N, strain 161400 (cfr-), alone (unitless)")           # Table S1, 161400, N alone
    ec50Combo7 <- 0.21; label("Linezolid EC50, strain 161400 (cfr-), + 0.5xMIC rifampicin (mg/L)")  # Table S1, 161400, EC50 combo
    hillCombo7 <- 2.92; label("Hill slope N, strain 161400 (cfr-), + 0.5xMIC rifampicin (unitless)") # Table S1, 161400, N combo

    ec50Alone8 <- 0.49; label("Linezolid EC50, strain 161813 (cfr-), alone (mg/L)")             # Table S1, 161813, EC50 alone
    hillAlone8 <- 4.51; label("Hill slope N, strain 161813 (cfr-), alone (unitless)")           # Table S1, 161813, N alone
    ec50Combo8 <- 0.13; label("Linezolid EC50, strain 161813 (cfr-), + 0.5xMIC rifampicin (mg/L)")  # Table S1, 161813, EC50 combo
    hillCombo8 <- 4.86; label("Hill slope N, strain 161813 (cfr-), + 0.5xMIC rifampicin (unitless)") # Table S1, 161813, N combo

    ec50Alone9 <- 0.78; label("Linezolid EC50, strain HYXC4 (cfr-), alone (mg/L)")              # Table S1, HYXC4, EC50 alone
    hillAlone9 <- 2.89; label("Hill slope N, strain HYXC4 (cfr-), alone (unitless)")            # Table S1, HYXC4, N alone
    ec50Combo9 <- 0.21; label("Linezolid EC50, strain HYXC4 (cfr-), + 0.5xMIC rifampicin (mg/L)")   # Table S1, HYXC4, EC50 combo
    hillCombo9 <- 4.47; label("Hill slope N, strain HYXC4 (cfr-), + 0.5xMIC rifampicin (unitless)")  # Table S1, HYXC4, N combo

    ec50Alone10 <- 0.96; label("Linezolid EC50, strain 2B3 (cfr-), alone (mg/L)")               # Table S1, 2B3, EC50 alone
    hillAlone10 <- 4.27; label("Hill slope N, strain 2B3 (cfr-), alone (unitless)")             # Table S1, 2B3, N alone
    ec50Combo10 <- 0.28; label("Linezolid EC50, strain 2B3 (cfr-), + 0.5xMIC rifampicin (mg/L)")    # Table S1, 2B3, EC50 combo
    hillCombo10 <- 2.39; label("Hill slope N, strain 2B3 (cfr-), + 0.5xMIC rifampicin (unitless)")  # Table S1, 2B3, N combo
  })

  model({
    # ---- Select the strain's two parameter pairs by BACT -----------------
    # Each strain code 1-10 selects an (alone, combo) pair of EC50 and N.
    if (BACT == 1) {
      ec50alone <- ec50Alone1; nalone <- hillAlone1; ec50combo <- ec50Combo1; ncombo <- hillCombo1
    } else if (BACT == 2) {
      ec50alone <- ec50Alone2; nalone <- hillAlone2; ec50combo <- ec50Combo2; ncombo <- hillCombo2
    } else if (BACT == 3) {
      ec50alone <- ec50Alone3; nalone <- hillAlone3; ec50combo <- ec50Combo3; ncombo <- hillCombo3
    } else if (BACT == 4) {
      ec50alone <- ec50Alone4; nalone <- hillAlone4; ec50combo <- ec50Combo4; ncombo <- hillCombo4
    } else if (BACT == 5) {
      ec50alone <- ec50Alone5; nalone <- hillAlone5; ec50combo <- ec50Combo5; ncombo <- hillCombo5
    } else if (BACT == 6) {
      ec50alone <- ec50Alone6; nalone <- hillAlone6; ec50combo <- ec50Combo6; ncombo <- hillCombo6
    } else if (BACT == 7) {
      ec50alone <- ec50Alone7; nalone <- hillAlone7; ec50combo <- ec50Combo7; ncombo <- hillCombo7
    } else if (BACT == 8) {
      ec50alone <- ec50Alone8; nalone <- hillAlone8; ec50combo <- ec50Combo8; ncombo <- hillCombo8
    } else if (BACT == 9) {
      ec50alone <- ec50Alone9; nalone <- hillAlone9; ec50combo <- ec50Combo9; ncombo <- hillCombo9
    } else {
      ec50alone <- ec50Alone10; nalone <- hillAlone10; ec50combo <- ec50Combo10; ncombo <- hillCombo10
    }

    # ---- Pick the alone vs combination pair by CONMED_RIFAMPICIN ---------
    if (CONMED_RIFAMPICIN == 1) {
      ec50 <- ec50combo
      hill <- ncombo
    } else {
      ec50 <- ec50alone
      hill <- nalone
    }

    # ---- Static linezolid bath concentration (mg/L) ----------------------
    # Placed in the state at time 0 and held constant; the model is an
    # algebraic concentration-effect readout, not a time-kill ODE.
    d/dt(linezolid) <- 0

    # ---- Inhibitory Hill concentration-effect readout --------------------
    # growth = E0 / (1 + (C/EC50)^N). Equivalent to the paper's
    # E = Emax + (E0 - Emax)/(1 + 10^((logEC50 - log10 C) * N)) with the
    # no-drug top = 100% and the full-kill plateau = 0%, so growth = 50% at
    # C = EC50. See the vignette source trace.
    growth <- e0 / (1 + (linezolid / ec50)^hill)

    growth ~ add(addSd_growth)
  })
}
