deWitte_2018_dopamineD2_qsp <- function() {
  description <- paste(
    "QSP. In vitro (CHO cells stably transfected with the long isoform of the",
    "human dopamine D2 receptor, CHO/hD2, room temperature). Mechanistic",
    "competitive target-binding and intracellular cyclic AMP (cAMP)",
    "signal-transduction model with active phosphodiesterase (PDE) negative",
    "feedback (Model 1 of de Witte et al. 2018), simultaneously fitted in",
    "NONMEM v7.3 (ADVAN9) to real-time pGloSensor-22F cAMP luminescence time",
    "courses for 17 D2 receptor antagonists across 10 concentrations",
    "(0.0381-10000 nM) after 3 uM forskolin activation and 15 nM dopamine",
    "pre-incubation. Six ODE states track free antagonist, free dopamine,",
    "receptor-antagonist complex (rl), receptor-dopamine complex (rda) with",
    "receptor recycling (rr), intracellular cAMP (cyclic_amp), and active PDE",
    "(pde), coupled to total receptor conservation R = rtot - rl - rda. All",
    "antagonists act as inverse agonists stimulating cAMP synthesis via rl",
    "while dopamine inhibits total cAMP synthesis via rda; both Hill",
    "relationships share the exponent hill. Antagonist dissociation rates",
    "(koff) and dopamine koff were fixed to homogeneous TR-FRET kinetic probe",
    "competition assay (kPCA, PPHT red tracer, room temperature)",
    "measurements, while KD and inverse-agonism potency (LFR50) were",
    "estimated per antagonist alongside 10 shared system parameters (k4",
    "constrained equal to k3; k5 fixed at 0.0005 1/min) and proportional",
    "residual error (no inter-experiment random effects). Default antagonist",
    "parameters are set to sertindole (Table S3: koff = 0.141 1/min,",
    "KD = 6.89 nM, LFR50 = 1.02); override koff_ant, kd_ant, and lfr50_ant",
    "via rxSolve(..., params = ...) to simulate any of the other 16 Table S3",
    "antagonists or hypothetical ligands for frequency-response analysis.",
    sep = " "
  )
  reference <- paste(
    "de Witte WEA, Versfelt JW, Kuzikov M, Rolland S, Georgi V, Gribbon P,",
    "Gul S, Huntjens D, van der Graaf PH, Danhof M, Fernandez-Montalvan A,",
    "Witt G, de Lange ECM. In vitro and in silico analysis of the effects of",
    "D2 receptor antagonist target binding kinetics on the cellular response",
    "to fluctuating dopamine concentrations. Br J Pharmacol.",
    "2018;175(21):4121-4136. doi:10.1111/bph.14456. PMID: 30051456.",
    "PMCID: PMC6177617. System parameters: Table 3; Model 1 ODE equations",
    "(Eqs. 1-7) and full 17-antagonist parameter estimates: Supporting",
    "Information Data S3 (Table S3); equilibrium and kinetic binding assays:",
    "Table 1 and Supporting Information Data S1 (Tables S1-S2); steady-state",
    "approximations and sensitivity analysis: Supporting Information Data S5.",
    sep = " "
  )
  vignette <- "deWitte_2018_dopamineD2_qsp"

  paper_specific_parameters <- c(
    "dafr50",
    "krecycle_d2",
    "ksyn_cyclic_amp_antagonist_max",
    "kdeg_cyclic_amp_pde",
    "lfr50_ant"
  )

  units <- list(
    time = "min",
    dosing = "nM",
    concentration = "AU"
  )

  # Dopamine (15 nM at t = 40 min) and D2 antagonist (0.0381-10000 nM at
  # t = 60 min) are added directly into the incubation wells as concentration
  # steps (bolus additions to unit-volume concentration states).
  dosing <- c("antagonist", "dopamine")

  # Paper-mechanistic QSP receptor-binding and enzyme states (Supplement S3
  # Eqs. 1-4 and 7: [L], [DA], [RL], [RDA], [PDE]); cyclic_amp is registered
  # as a canonical PD state/output in data-raw/registers/compartments/.
  paper_specific_compartments <- c(
    "antagonist",
    "dopamine",
    "rl",
    "rda",
    "pde"
  )

  compartmentData <- list(
    antagonist = list(
      analyte = "free dopamine D2 receptor antagonist (default: sertindole)",
      units = "nM",
      specimen = "culture medium",
      verified = TRUE
    ),
    dopamine = list(
      analyte = "free dopamine",
      units = "nM",
      specimen = "culture medium",
      verified = TRUE
    ),
    rl = list(
      analyte = "D2 receptor-antagonist complex",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    rda = list(
      analyte = "D2 receptor-dopamine complex",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    cyclic_amp = list(
      analyte = "intracellular cyclic AMP (cAMP; pGloSensor-22F luminescence signal)",
      units = "AU",
      specimen = "not applicable",
      verified = TRUE
    ),
    pde = list(
      analyte = "active phosphodiesterase (PDE)",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (CHO cells stably transfected with human D2 long-isoform receptor, CHO/hD2)",
    n_subjects = 170L,
    n_studies = 1L,
    disease_state = "not applicable (in vitro transfected CHO/hD2 cell line)",
    dose_range = paste(
      "Forskolin 3 uM pre-treatment, followed by 15 nM dopamine pre-incubation",
      "(20 min) and 10-point 1:4 serial dilution (0.0381-10000 nM) of each of",
      "17 D2 receptor antagonists measured in triplicate every 2 min for 60 min",
      "at room temperature (17 antagonists x 10 concentrations = 170 conditions).",
      sep = " "
    ),
    notes = paste(
      "CHO/hD2 cells (RRID:CVCL_VL22; Janssen Pharmaceutica) transiently",
      "transfected with pGloSensor-22F cAMP biosensor plasmid (15,000 cells",
      "per 50 uL well in 384-well plates). Real-time cAMP luminescence was",
      "normalized to the average baseline before antagonist addition. The 17",
      "D2 receptor antagonists fitted simultaneously in Model 1 (Table 1 and",
      "Table S3) are: (-)-nemonapride, bromperidol, clozapine, domperidone,",
      "JNJ-37822681, JNJ-39269646, haloperidol, olanzapine, paliperidone,",
      "pimozide, quetiapine, remoxipride, risperidone, sertindole, spiperone,",
      "S-(+)-raclopride, and ziprasidone. Target binding kinetics (koff, kon,",
      "KD) were measured independently by TR-FRET ePCA/kPCA (PPHT red tracer,",
      "N = 2, n = 2) at room temperature and 37 C (Table 1, Tables S1-S2);",
      "room-temperature kPCA koff values were used as fixed inputs to the",
      "room-temperature cAMP signal-transduction model.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------
    # System-specific parameters shared across all 17 antagonists
    # (Table 3 and Supporting Information Table S3)
    # ------------------------------------------------------------------
    kd_da <- 10.3
    label("Dopamine equilibrium dissociation constant KD at D2 receptor (nM)") # Table 3: 10.3 nM (RSE 4.0%); Table S3: 10.3 nM (RSE 3.90%)

    koff_da <- fixed(1.69)
    label("Dopamine dissociation rate constant koff from D2 receptor; kPCA input (1/min)") # Table 3 and Table S3: 1.69 min^-1 ('Input parameter' / asterisk; from Table 1 kPCA 2.82e-2 s^-1 * 60)

    dafr50 <- 2.25
    label("Ratio of total D2 receptor to dopamine-bound receptor at 50% cAMP synthesis inhibition (unitless)") # Table 3: 2.25 (RSE 2.4%); Table S3: 2.25 (RSE 2.40%)

    target_total <- 1.74
    label("Total dopamine D2 receptor concentration Rtot (nM)") # Table 3: 1.74 nM (RSE 1.3%); Table S3: 1.74 nM (RSE 1.30%)

    krecycle_d2 <- 0.238
    label("Dopamine-bound D2 receptor recycling rate constant RR (1/min)") # Table 3: 0.238 min^-1 (RSE 2.2%); Table S3 'Receptor Turnover': 0.238 min^-1 (RSE 2.20%)

    ksyn_cyclic_amp_antagonist_max <- 20.5
    label("Maximum cAMP synthesis rate induced by antagonist inverse agonism k0max; AU/min (not stated)") # Table 3 and Table S3: 20.5 AU/min (RSE 0.50%)

    ksyn_cyclic_amp_basal <- 4.12
    label("Baseline forskolin-stimulated cAMP synthesis rate k1; AU/min (not stated)") # Table 3 and Table S3: 4.12 AU/min (RSE 0.80%)

    kdeg_cyclic_amp_basal <- 0.0334
    label("Active-PDE-independent first-order cAMP degradation rate constant k2 (1/min)") # Table 3: 0.0334 min^-1 (RSE 11%); Table S3: 0.0334 min^-1 (RSE 10.80%)

    kdeg_cyclic_amp_pde <- 0.00882
    label("Active-PDE-dependent second-order cAMP degradation rate constant k3 (1/(nM*min))") # Table 3: 0.00882 (printed nM*min^-1, typo for nM^-1*min^-1 as in Table S3; RSE 0.20%); k4 defined identical to k3

    kdeg_pde <- fixed(0.0005)
    label("Active PDE first-order degradation rate constant k5; chosen physiological/numerical input (1/min)") # Table 3 and Table S3: 0.0005 min^-1 ('Input parameter' / asterisk; Results 'Model selection')

    hill <- 1.77
    label("Hill coefficient for nonlinear D2 receptor occupancy-cAMP synthesis relationships (unitless)") # Table 3 and Table S3: 1.77 (RSE 0.40%)

    # ------------------------------------------------------------------
    # Antagonist-specific parameters -- default set to sertindole
    # (Supporting Information Table S3; close to the FRA reference
    # compound KD = 6.9 nM, LFR50 = 1.03 in Methods and Fig. 7).
    # Override via rxSolve(..., params = ...) for the other 16 Table S3
    # antagonists or hypothetical ligands.
    # ------------------------------------------------------------------
    koff_ant <- fixed(0.141)
    label("Antagonist dissociation rate constant koff from D2 receptor; default sertindole kPCA input (1/min)") # Table S3 'koff Sertindole': 0.141* min^-1 (from Table 1 kPCA 2.35e-3 s^-1 * 60)

    kd_ant <- 6.89
    label("Antagonist equilibrium dissociation constant KD at D2 receptor; default sertindole (nM)") # Table S3 'KD Sertindole': 6.89 nM (RSE 2%)

    lfr50_ant <- 1.02
    label("Ratio of total D2 receptor to antagonist-bound receptor at 50% inverse agonism; default sertindole (unitless)") # Table S3 'LFR50 Sertindole': 1.02 (RSE 0.50%)

    # ------------------------------------------------------------------
    # Residual error (Supporting Information Table S3)
    # Table S3 reports 'Proportional error = 0.01' (RSE 0.30%), which is
    # the NONMEM $SIGMA variance (SD = sqrt(0.01) = 0.10, i.e. 10% CV),
    # consistent with both the observed replicate scatter in Fig. 4 and
    # the reported Model 1 OFV = 62,404 across ~15,810 observations.
    # ------------------------------------------------------------------
    propSd <- sqrt(0.01)
    label("Proportional residual error SD on cyclic_amp signal (fraction)") # Table S3 'Proportional error' = 0.01 (RSE 0.30%; NONMEM $SIGMA variance -> SD = 0.10)
  })

  model({
    # Second-order association rate constants derived from koff and KD (1/(nM*min))
    kon_da <- koff_da / kd_da
    kon_ant <- koff_ant / kd_ant

    # Half-maximal receptor-complex concentrations (nM) from DAFR50 and LFR50
    # Table 3 / Table S3 definitions: DAFR50 = Rtot / IC50_RDA; LFR50 = Rtot / EC50_RL
    ic50_rda <- target_total / dafr50
    ec50_rl <- target_total / lfr50_ant

    # Active PDE synthesis rate constant constrained identical to k3 (Table 3 / Table S3 footnote a)
    ksyn_pde <- kdeg_cyclic_amp_pde

    # Receptor conservation (Supplement S3 Eq. 5)
    target_unbound <- target_total - rl - rda

    # Guard non-negative complex concentrations before non-integer Hill exponentiation
    rl_pos <- max(rl, 0)
    rda_pos <- max(rda, 0)

    # Competitive D2 receptor binding and recycling (Supplement S3 Eqs. 1-4)
    d/dt(antagonist) <- -kon_ant * target_unbound * antagonist + koff_ant * rl
    d/dt(dopamine) <- -kon_da * target_unbound * dopamine + koff_da * rda + krecycle_d2 * rda
    d/dt(rl) <- kon_ant * target_unbound * antagonist - koff_ant * rl
    d/dt(rda) <- kon_da * target_unbound * dopamine - koff_da * rda - krecycle_d2 * rda

    # Intracellular cAMP turnover with antagonist inverse agonism, dopamine
    # inhibition, and active-PDE-mediated negative feedback (Supplement S3 Eq. 6)
    syn_camp <- (ksyn_cyclic_amp_basal + ksyn_cyclic_amp_antagonist_max * rl_pos^hill / (ec50_rl^hill + rl_pos^hill)) *
      (1 - rda_pos^hill / (ic50_rda^hill + rda_pos^hill))
    d/dt(cyclic_amp) <- syn_camp - kdeg_cyclic_amp_basal * cyclic_amp - kdeg_cyclic_amp_pde * cyclic_amp * pde

    # Active PDE turnover driven by cAMP (Supplement S3 Eq. 7)
    d/dt(pde) <- ksyn_pde * cyclic_amp - kdeg_pde * pde

    # Derived receptor-occupancy fractions for reporting
    occ_ant <- rl / target_total
    occ_da <- rda / target_total

    # Observation and residual error model
    cyclic_amp ~ prop(propSd)
  })
}
