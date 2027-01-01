Budda_2026_d2_receptor_binding <- function() {
  description <- paste(
    "QSP. Dopamine D2 receptor binding-kinetics / receptor-occupancy",
    "layer of the Budda 2026 integrated mechanistic framework. Given an",
    "unbound brain ligand concentration as an exogenous time-varying",
    "covariate (L_D2LIGAND_nM; in the paper supplied by the LeiCNS-PK3.0",
    "CNS-PBPK platform as brain extracellular-fluid, brain cell-membrane,",
    "or combined concentration -- see modellib('Saleh_2021_*') for that",
    "platform), the model tracks free D2 receptor, drug-bound receptor,",
    "endogenous-dopamine-bound receptor, free dopamine, and the",
    "internalized unbound and dopamine-bound receptor pools, and returns",
    "the drug D2 receptor occupancy ro = 100*LR/(R+LR+DR) (Supplement S3",
    "Eq 10) and the dopamine occupancy ro_dopamine (Eq 9). The integer",
    "covariate D2_LIGAND_ID (1..8) selects which of the eight study",
    "drugs' association/dissociation constants (Table 2) drive the",
    "drug-binding ODE, so one compiled model simulates any of the panel",
    "without re-instantiation (sulpiride, remoxipride, risperidone,",
    "raclopride, haloperidol, cariprazine, aripiprazole, brexpiprazole).",
    "All binding-kinetic, receptor-density and receptor-dynamics",
    "parameters are fixed literature point estimates; the layer is a",
    "deterministic typical-value mechanism with no IIV and no residual",
    "error (the paper's between-subject spread came from the upstream",
    "plasma-PK layer, which is not part of this model)."
  )
  reference <- paste(
    "Budda D, Gulave B, Tibben MM, Smit AF, de Lange ECM, van Hasselt JGC.",
    "Do Brain Extracellular Fluid Concentrations Predict PET-Inferred",
    "Receptor Occupancy in Human CNS? A Mechanistic Model-Based Analysis",
    "of Dopamine D2 Receptor Ligands.",
    "Clin Pharmacol Ther. 2026. doi:10.1002/cpt.70453. PMID 42642789.",
    "Binding-kinetics / receptor-occupancy ODEs are Supplement S3",
    "Eqs 1-10. Drug and dopamine association (kon) / dissociation (koff)",
    "constants are Table 2, converted to nM and per-minute in",
    "Supplementary S1 ('Binding Kinetic parameters conversion into nM').",
    "Receptor density Bmax is Table S2 / Supplementary S1 (pmol/g",
    "converted to nM). Internalization and recycling rate constants are",
    "derived in Supplementary S1 from the Table 2 trafficking data.",
    "The upstream CNS-PBPK platform (LeiCNS-PK3.0) that supplies the",
    "driving brain concentration is Saleh et al. (2021)",
    "J Pharmacokinet Pharmacodyn 48(5):725-741, doi:10.1007/s10928-021-09768-7;",
    "see modellib('Saleh_2021_acetaminophen_pbpk') and its siblings."
  )
  vignette <- "Budda_2026_d2_receptor_occupancy"
  units <- list(
    time = "min",
    dosing = "(not applicable; the ligand concentration is a time-varying covariate)",
    concentration = "nM"
  )

  # All six ODE states are receptor / ligand pools expressed as molar
  # concentrations (nM) in human striatal brain tissue, not assayed drug
  # concentrations. target and complex are canonical; the remaining four
  # are declared mechanism-local below.
  paper_specific_compartments <- c(
    "complex_dopamine",
    "dopamine",
    "target_int",
    "complex_dopamine_int",
    "ro_dopamine"
  )

  # Drug- and dopamine-specific binding-kinetic constants and the
  # receptor-dynamics rate constants are specific to this publication's
  # D2 panel; lbmax is the registered log-transformed canonical and is not
  # redeclared here.
  paper_specific_parameters <- c(
    "kon_sulpiride",
    "koff_sulpiride",
    "kon_remoxipride",
    "koff_remoxipride",
    "kon_risperidone",
    "koff_risperidone",
    "kon_raclopride",
    "koff_raclopride",
    "kon_haloperidol",
    "koff_haloperidol",
    "kon_cariprazine",
    "koff_cariprazine",
    "kon_aripiprazole",
    "koff_aripiprazole",
    "kon_brexpiprazole",
    "koff_brexpiprazole",
    "kon_dopamine",
    "koff_dopamine",
    "kint_r",
    "kint_dr",
    "krec_r",
    "krec_dr",
    "dopamine_baseline"
  )

  compartmentData <- list(
    target = list(
      analyte = "free (unbound) dopamine D2 receptor",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    complex = list(
      analyte = "drug-bound dopamine D2 receptor complex (LR)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    complex_dopamine = list(
      analyte = "endogenous-dopamine-bound dopamine D2 receptor complex (DR)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    dopamine = list(
      analyte = "free endogenous dopamine",
      units = "nM",
      specimen = "brain ISF",
      verified = TRUE
    ),
    target_int = list(
      analyte = "internalized free dopamine D2 receptor (R_int)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    complex_dopamine_int = list(
      analyte = "internalized dopamine-bound D2 receptor complex (DR_int)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    D2_LIGAND_ID = list(
      description = paste(
        "Integer 1..8 selecting which study drug's binding-kinetic",
        "constants drive the drug-binding ODE. Mapping (Table 1 order,",
        "preserved verbatim in ini()): 1 = sulpiride; 2 = remoxipride;",
        "3 = risperidone; 4 = raclopride; 5 = haloperidol;",
        "6 = cariprazine; 7 = aripiprazole; 8 = brexpiprazole.",
        "Out-of-range values zero every dispatch indicator, so the",
        "drug-binding rate is zero rather than an error."
      ),
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = "Ligand-panel selector, following OPIOID_ID of Mann_2022_mu_receptor_binding.",
      source_name = "(none; selector covariate for the dispatch model)"
    ),
    L_D2LIGAND_nM = list(
      description = paste(
        "Unbound brain concentration (nM) of the selected D2 ligand,",
        "driving the drug-binding ODE. In the paper this is the",
        "LeiCNS-PK3.0 brain extracellular-fluid (brainECF), brain",
        "cell-membrane (brainM), or combined (brainC) concentration;",
        "standalone, supply it as a time-varying data column."
      ),
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = "Generic ligand-slot concentration driver, following L_OPIOID_pM of Mann_2022_mu_receptor_binding.",
      source_name = "(none; exogenous concentration driver)"
    )
  )

  population <- list(
    species = "human (D2 receptor-binding parameters: human recombinant D2 receptor in vitro, except raclopride from rat)",
    n_subjects = 66L,
    n_studies = 8L,
    age_median = "33 years",
    age_range = "28-38 years",
    disease_state = "46 participants with schizophrenia, 20 healthy individuals",
    dose_range = "see the eight source studies (Table 1): sulpiride 600 mg, remoxipride 100 mg, risperidone 1 mg, raclopride 4 mg, haloperidol 6 and 30-50 mg, cariprazine multiple, aripiprazole 10 mg, brexpiprazole 0.25-6 mg",
    notes = paste(
      "The receptor-occupancy layer itself has no fitted population:",
      "binding-kinetic, receptor-density and trafficking constants are",
      "fixed literature point estimates (Table 2, Table S2,",
      "Supplementary S1). The 66 participants and the schizophrenia /",
      "healthy split describe the eight PET studies whose plasma PK fed",
      "the upstream LeiCNS-PK3.0 driver; see Table 1 and the vignette."
    )
  )

  ini({
    # --- Drug association (kon, nM^-1 min^-1) and dissociation (koff,
    # min^-1) constants. Table 2 raw values, converted to nM and per
    # minute in Supplementary S1 ('Binding Kinetic parameters conversion
    # into nM'). Kd = koff/kon reproduces the paper's reported Kd (nM).

    kon_sulpiride <- fixed(0.0262)
    label("Sulpiride D2 association rate kon (1/(nM*min))") # Suppl S1; Table 2 kon 436686 M^-1 s^-1; Kd 1.62/0.0262 = 61.8 nM
    koff_sulpiride <- fixed(1.62)
    label("Sulpiride D2 dissociation rate koff (min^-1)") # Suppl S1; Table 2 koff 0.027 s^-1

    kon_remoxipride <- fixed(0.063)
    label("Remoxipride D2 association rate kon (1/(nM*min))") # Suppl S1; Table 2 kon 1050692 M^-1 s^-1; Kd 192.4 nM
    koff_remoxipride <- fixed(12.12)
    label("Remoxipride D2 dissociation rate koff (min^-1)") # Suppl S1; Table 2 koff 0.202 s^-1

    kon_risperidone <- fixed(0.0424)
    label("Risperidone D2 association rate kon (1/(nM*min))") # Suppl S1; Table 2 kon 706857 M^-1 s^-1; Kd 7.08 nM
    koff_risperidone <- fixed(0.3)
    label("Risperidone D2 dissociation rate koff (min^-1)") # Suppl S1; Table 2 koff 0.005 s^-1

    kon_raclopride <- fixed(66.9)
    label("Raclopride D2 association rate kon (1/(nM*min))") # Suppl S1; Table 2 kon 66.9 nM.L^-1.min^-1 (rat); Kd 0.0215 nM
    koff_raclopride <- fixed(1.44)
    label("Raclopride D2 dissociation rate koff (min^-1)") # Suppl S1; Table 2 koff 0.024 s^-1 (rat)

    kon_haloperidol <- fixed(0.062)
    label("Haloperidol D2 association rate kon (1/(nM*min))") # Suppl S1; Table 2 kon 1034030 M^-1 s^-1; Kd 6.77 nM
    koff_haloperidol <- fixed(0.42)
    label("Haloperidol D2 dissociation rate koff (min^-1)") # Suppl S1; Table 2 koff 0.007 s^-1

    kon_cariprazine <- fixed(0.127)
    label("Cariprazine D2 association rate kon (1/(nM*min))") # Suppl S1; Table 2 kon 127000000 M^-1 min^-1; Kd 2.76 nM
    koff_cariprazine <- fixed(0.35)
    label("Cariprazine D2 dissociation rate koff (min^-1)") # Suppl S1; Table 2 koff 0.35 min^-1

    kon_aripiprazole <- fixed(1.01)
    label("Aripiprazole D2 association rate kon (1/(nM*min))") # Suppl S1; Table 2 kon 1010000000 M^-1 min^-1; Kd 0.208 nM
    koff_aripiprazole <- fixed(0.21)
    label("Aripiprazole D2 dissociation rate koff (min^-1)") # Suppl S1; Table 2 koff 0.21 min^-1

    kon_brexpiprazole <- fixed(1.6)
    label("Brexpiprazole D2 association rate kon (1/(nM*min))") # Suppl S1; Table 2 kon 1600000000 M^-1 min^-1; Kd 0.0563 nM
    koff_brexpiprazole <- fixed(0.09)
    label("Brexpiprazole D2 dissociation rate koff (min^-1)") # Suppl S1; Table 2 koff 0.09 min^-1

    # --- Endogenous dopamine binding (Table 2; Suppl S1). Kd = 6369 nM
    # (very weak), so dopamine competition is small at tonic levels.
    kon_dopamine <- fixed(3.14e-4)
    label("Dopamine D2 association rate kon (1/(nM*min))") # Suppl S1; Table 2 kon 314000 M^-1 min^-1
    koff_dopamine <- fixed(2.0)
    label("Dopamine D2 dissociation rate koff (min^-1)") # Suppl S1; Table 2 koff 2 min^-1

    # --- Receptor-dynamics rate constants (first-order), derived in
    # Supplementary S1 from the Table 2 trafficking data. Internalization
    # and recycling apply only to unbound (R) and dopamine-bound (DR)
    # receptor; drug-bound (LR) receptor does not internalize (the paper
    # set drug-induced internalization to zero for every study compound,
    # all antagonists or partial agonists).
    kint_r <- fixed(0.0554)
    label("Unbound D2R internalization rate (min^-1)") # Suppl S1: -ln(0.19)/30, from Chun 2018 0.81 fraction
    krec_r <- fixed(0.0281)
    label("Unbound D2R recycling rate (min^-1)") # Suppl S1: -ln(0.43)/30, from Vickery 1999 57% per 30 min
    kint_dr <- fixed(1.75e-4)
    label("Dopamine-bound D2R internalization rate (min^-1)") # Suppl S1: -ln(0.91)/540, healthy 9% in 9 h (Weinstein 2018)
    krec_dr <- fixed(0.16017)
    label("Dopamine-bound D2R recycling rate (min^-1)") # Suppl S1: 5.7 x krec_r (Chun 2018 relative recycling)

    # --- Total D2 receptor density, initial free-receptor pool. Default
    # is human putamen (the most common PET region in Table 1);
    # caudate = 15.94 nM, whole striatum = 13.94 nM (Table S2 /
    # Suppl S1, pmol/g converted to nM). Override for other regions.
    lbmax <- fixed(log(14.4))
    label("Total D2 receptor density, putamen (nM)") # Table S2 / Suppl S1: putamen 13.3 pmol/g -> 14.4 nM

    # --- Tonic endogenous dopamine concentration, initial free-dopamine
    # pool. Default human putamen; caudate = 14 nM, whole striatum =
    # 13.4 nM (Table 2 / Suppl S1, D2-selective corrected). Set to 0 to
    # switch dopamine competition off.
    dopamine_baseline <- fixed(13.0)
    label("Tonic endogenous dopamine concentration, putamen (nM)") # Table 2 / Suppl S1: putamen 8.57 nM x 1.525 D2 correction = 13 nM
  })

  model({
    # Dispatch the selected drug's binding constants by the integer
    # D2_LIGAND_ID covariate (Table 1 order). An out-of-range id makes
    # every indicator 0, so kon_L = koff_L = 0 and the drug slot is inert.
    kon_L <-
      (D2_LIGAND_ID == 1) * kon_sulpiride +
      (D2_LIGAND_ID == 2) * kon_remoxipride +
      (D2_LIGAND_ID == 3) * kon_risperidone +
      (D2_LIGAND_ID == 4) * kon_raclopride +
      (D2_LIGAND_ID == 5) * kon_haloperidol +
      (D2_LIGAND_ID == 6) * kon_cariprazine +
      (D2_LIGAND_ID == 7) * kon_aripiprazole +
      (D2_LIGAND_ID == 8) * kon_brexpiprazole
    koff_L <-
      (D2_LIGAND_ID == 1) * koff_sulpiride +
      (D2_LIGAND_ID == 2) * koff_remoxipride +
      (D2_LIGAND_ID == 3) * koff_risperidone +
      (D2_LIGAND_ID == 4) * koff_raclopride +
      (D2_LIGAND_ID == 5) * koff_haloperidol +
      (D2_LIGAND_ID == 6) * koff_cariprazine +
      (D2_LIGAND_ID == 7) * koff_aripiprazole +
      (D2_LIGAND_ID == 8) * koff_brexpiprazole

    # Total receptor density on the natural scale.
    bmax <- exp(lbmax)

    # Initial pools: all receptor free at baseline, dopamine at its tonic
    # level. (Dopamine binds very weakly, Kd = 6369 nM, so negligible DR
    # has formed by t = 0.)
    target(0) <- bmax
    dopamine(0) <- dopamine_baseline

    # Binding-kinetics / receptor-occupancy ODEs, Supplement S3 Eqs 1-10.
    # L_D2LIGAND_nM is the exogenous unbound brain ligand concentration.
    d/dt(complex_dopamine_int) <- kint_dr * complex_dopamine - krec_dr * complex_dopamine_int # Eq 1
    d/dt(target_int) <- kint_r * target - krec_r * target_int # Eq 2
    d/dt(target) <- -(kon_L * L_D2LIGAND_nM * target - koff_L * complex) -
      (kon_dopamine * dopamine * target - koff_dopamine * complex_dopamine) -
      (kint_r * target - krec_r * target_int) +
      krec_dr * complex_dopamine_int # Eq 3
    d/dt(dopamine) <- -(kon_dopamine * dopamine * target - koff_dopamine * complex_dopamine) # Eq 4
    d/dt(complex_dopamine) <- kon_dopamine * dopamine * target - koff_dopamine * complex_dopamine # Eq 5 (printed Eq 6)
    d/dt(complex) <- kon_L * L_D2LIGAND_nM * target - koff_L * complex # Eq 7

    # Surface receptor total excludes the internalized pools (Eq 8).
    r_total <- target + complex + complex_dopamine
    ro <- 100 * complex / r_total # Eq 10: drug D2 receptor occupancy RO_L (percent)
    ro_dopamine <- 100 * complex_dopamine / r_total # Eq 9: dopamine occupancy RO_D (percent)
  })
}
