Elazab_2020_tiamulin_duck <- function() {
  description <- "Preclinical (duck, Muscovy, healthy; ex vivo plasma time-kill). Inhibitory sigmoid Emax PK/PD-index model for the ex vivo anti-mycoplasma effect of tiamulin against Mycoplasma anatis strain 1340 in duck plasma, driven by the AUC24h/MIC index. E is the SIGNED change in M. anatis count (log10 CFU/mL) after 24 h of incubation in plasma harvested from ducks dosed orally with 60 mg/kg tiamulin (negative = reduction). Parameters from Elazab 2020 Table 4 (mean of the per-duck fits): E0 = -0.16 log10 CFU/mL, Emax = 6.00 log10 CFU/mL (the maximal reduction, a positive amplitude), EC50 = 278.66 h; MIC = 0.06 ug/mL. The paper prints the Hill coefficient in its equation but does not report its value; Hill = 1 was back-solved from the paper's own Table 4 index targets, which it reproduces to within 0.011 log10 (E = -1.989 at AUC24h/MIC = 122.2 h and -3.009 at 251.9 h, against the stated -2 and -3). There is NO PK component: exposure enters as the externally supplied covariate AUC_TIAMULIN divided by the parameter mic. In this ex vivo design the paper formed AUC24h as each plasma sample's tiamulin concentration multiplied by the 24 h incubation, so AUC_TIAMULIN is total (protein-bound plus free) drug. Elazab 2020 analysed plasma concentrations non-compartmentally (Table 3) and reports neither between-animal variability nor a residual error magnitude, so no eta parameters are present and addSd is FIXED at 0 for deterministic typical-value simulation."
  reference <- paste(
    "Elazab ST, Elshater N, Hashem YH, Park S, Hsu WH. (2020).",
    "Tissue Residues and Pharmacokinetic/Pharmacodynamic Modeling of",
    "Tiamulin Against Mycoplasma anatis in Ducks.",
    "Frontiers in Veterinary Science 7:603950.",
    "doi:10.3389/fvets.2020.603950. PMCID: PMC7728665.",
    "Model equation and index definition: Materials and Methods, 'PK/PD",
    "Modeling and Dose Determination'. Parameter estimates and index targets:",
    "Table 4. Fitted curve: Figure 4. MIC: Results, 'Tiamulin PD'.",
    "Ex vivo sample concentrations: Figure 3 legend.",
    "Non-compartmental plasma PK: Table 3.",
    sep = " "
  )
  vignette <- "Elazab_2020_tiamulin_duck"
  units <- list(
    time = "h",
    dosing = "ug*h/mL (tiamulin plasma AUC24h, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation; the signed change in M. anatis count over 24 h of incubation)"
  )

  depends <- c("AUC_TIAMULIN")

  covariateData <- list(
    AUC_TIAMULIN = list(
      description = "Tiamulin area under the plasma concentration-time curve over 24 h, used as the numerator of the AUC24h/MIC PK/PD index driving the effect",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Elazab 2020 incubated M. anatis for 24 h in plasma harvested at 0, 0.5, 1, 2, 4, 6, 8, 10, 12 and 24 h after a 60 mg/kg oral dose and formed AUC24h as the sample's measured tiamulin concentration multiplied by the 24 h incubation (Materials and Methods, 'PK/PD Modeling and Dose Determination'). It is TOTAL drug: no free fraction enters the index, and Figure 4 is consistent with that (see the vignette). For an in vivo exposure, supply the plasma AUC over 24 h. Set to 0 for drug-free controls so the sigmoid term vanishes and the predicted change equals e0. Because the paper published no structural PK model, this covariate is the model's only route for drug exposure.",
      source_name = "AUC24h (Elazab 2020 Materials and Methods, 'PK/PD Modeling and Dose Determination'; Table 4; Figure 4 x axis 'AUC_MIC')"
    )
  )

  population <- list(
    species = "duck (Muscovy, healthy)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "10 +/- 1 weeks",
    weight_range = "2.0-2.5 kg",
    sex_female_pct = 50,
    organism = "Mycoplasma anatis standard strain 1340 (Animal Health Research Institute, Giza, Egypt); tiamulin MIC = 0.06 ug/mL by colour-change broth dilution",
    system = "Ex vivo time-kill: M. anatis at about 10^7 CFU/mL incubated at 37 C (5% CO2) in plasma harvested from ducks given tiamulin 60 mg/kg by crop gavage; viable counts after 24 h of incubation",
    disease_state = "Healthy ducks (plasma donors); the effect is measured on M. anatis in vitro",
    dose_range = "PK/PD: single oral (crop gavage) dose of 60 mg/kg tiamulin hydrogen fumarate (Denagard 12.5%). PK: single oral doses of 30 and 60 mg/kg (6 ducks each). Residues: 40 mg/kg/day orally for 3 days (30 ducks)",
    design = "Plasma PK by HPLC analysed non-compartmentally in WinNonlin 8.3 (Table 3); ex vivo kill in the plasma samples of the 60 mg/kg group; sigmoid Emax fitted in WinNonlin 8.3 to the 24 h change against AUC24h/MIC",
    sampling = "Plasma at 0, 0.5, 1, 2, 4, 6, 8, 10, 12 and 24 h after the single oral dose; ex vivo counts at 0, 2, 12, 15, 18, 24, 26, 36, 38, 40 and 48 h of incubation (the model uses the 24 h count)",
    regions = "Egypt (Faculty of Veterinary Medicine, Mansoura University)",
    notes = "42 ducks were used in total (12 in the PK study, 30 in the residue study); n_subjects counts the six 60 mg/kg ducks whose plasma fed the ex vivo kill study. Table 4 parameters are reported as mean +/- SEM (n = 6). Ethics approval R/44 (Mansoura University). The paper recommends 35 mg/kg/day orally and a 6-day withdrawal period at 40 mg/kg/day for 3 days."
  )

  ini({
    # =================================================================
    # Elazab 2020 Table 4 (sigmoid inhibitory Emax fit against AUC24h/MIC)
    # =================================================================
    # Materials and Methods prints E = E0 - Emax * C^g / (C^g + EC50^g),
    # with E the change in log10 CFU/mL over 24 h of incubation and E0
    # the change in the drug-free control. Table 4 prints E0, Emax and
    # EC50 but not g.
    e0 <- -0.16
    label("Change in M. anatis count in drug-free plasma over 24 h of incubation E0 (log10 CFU/mL)") # Elazab 2020 Table 4, E0 = -0.16 +/- 0.19 (SEM)
    lemax <- log(6.00)
    label("Log maximal reduction in M. anatis count Emax; positive amplitude (log10 CFU/mL)") # Elazab 2020 Table 4, Emax = 6.00 +/- 1.42 (SEM)
    lec50 <- log(278.66)
    label("Log AUC24h/MIC producing 50% of the maximal effect EC50 (h)") # Elazab 2020 Table 4, EC50 = 278.66 +/- 122.55 h (SEM)
    # Not reported. Back-solved from Table 4's own targets with the three
    # printed parameters: E = -2 at 122.2 h needs g = 0.990 and E = -3 at
    # 251.9 h needs g = 1.058; g = 1 returns -1.989 and -3.009. See the
    # vignette, 'Recovering the Hill coefficient'.
    lhill <- log(1)
    label("Log Hill coefficient gamma of the index-effect curve (unitless)") # Not printed in Elazab 2020; back-solved from Table 4 targets 122.2 h (E = -2) and 251.9 h (E = -3)

    # =================================================================
    # Minimum inhibitory concentration
    # =================================================================
    # FIXED: a measured property of the challenge strain, not an
    # estimated parameter. Change it to apply the model to an isolate of
    # different susceptibility.
    mic <- fixed(0.06)
    label("Tiamulin MIC against M. anatis strain 1340 (ug/mL)") # Elazab 2020 Results, 'Tiamulin PD': MIC = 0.06 ug/mL

    # =================================================================
    # Residual error
    # =================================================================
    # Elazab 2020 reports no residual standard deviation for the fit, so
    # the residual SD is held at zero for deterministic typical-value
    # simulation.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change; not reported in Elazab 2020 (log10 CFU/mL)") # Elazab 2020 reports no residual SD
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index: total tiamulin AUC24h divided by the MIC of the
    # challenge strain (Elazab 2020 Materials and Methods). Units: h.
    aucmic <- AUC_TIAMULIN / mic

    # Inhibitory sigmoid Emax. Cc is the SIGNED change in M. anatis count
    # over 24 h of incubation in log10 CFU/mL; it equals e0 at zero
    # exposure and approaches e0 - emax at saturating exposure.
    Cc <- e0 - emax * aucmic^hill / (ec50^hill + aucmic^hill)
    Cc ~ add(addSd)
  })
}
