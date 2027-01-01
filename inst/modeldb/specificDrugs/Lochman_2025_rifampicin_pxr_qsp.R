Lochman_2025_rifampicin_pxr_qsp <- function() {
  description <- paste(
    "QSP, in vitro (3D primary human hepatocyte spheroids, three donors).",
    "Long-term activation of the pregnane X receptor (PXR) by rifampicin and",
    "the resulting expression kinetics and metabolic activity of four",
    "PXR-regulated drug-handling genes. Eleven states: a single pool of",
    "activated PXR held as the fraction of total PXR that is ligand-activated",
    "(Eq 6); fold mRNA expression of CYP3A4, CYP2C9, CYP2B6 and MDR1 relative",
    "to the time-matched vehicle control, each a first-order turnover driven",
    "by activated PXR (Eqs 7-10); and a substrate / metabolite pair for each",
    "of the three CYP-specific probe reactions, midazolam to",
    "1-hydroxymidazolam (CYP3A4), diclofenac to 4-hydroxydiclofenac (CYP2C9)",
    "and bupropion to hydroxybupropion (CYP2B6), each a second-order",
    "conversion proportional to the fold mRNA level of its enzyme",
    "(Eqs 13-14). The defining mechanism is that the PXR activation rate",
    "constant DECAYS with time, kpxr(t) = kpxr,max * exp(-kr * t), which the",
    "authors introduced so that the fold mRNA levels return towards baseline",
    "after their 48-72 h peak while the rifampicin concentration stays",
    "constant; with kr = 0 the system settles above baseline, which the data",
    "contradict (S1 Text Fig J and Table A).",
    "Rifampicin enters as the CONC_RIFAMPICIN_UM covariate rather than as a",
    "PK state: the paper assumes its concentration is constant because the",
    "medium was refreshed every 48-72 h and no rifampicin metabolism was",
    "detectable in 3D spheroids. The probe substrates enter as doses on their",
    "substrate compartments (800 pmol/well midazolam, 800 pmol/well",
    "diclofenac, 3200 pmol/well bupropion), so the same file reproduces both",
    "the 4 h probe incubations at 24, 48, 72 and 120 h and the continuous",
    "240 h metabolite-accumulation predictions.",
    "TRT_SUBSTRATE_MIXTURE selects which of the two CYP3A4 metabolic rate",
    "constants applies: the paper fitted midazolam given alone and midazolam",
    "given in the three-probe cocktail separately and found them to differ.",
    "Deterministic: parameters are MCMC maximum-likelihood estimates fitted",
    "to donor-mean data with the donor standard deviation used as the",
    "likelihood sigma, so no between-donor random effects and no residual",
    "error model are reported; all residual standard deviations are fixed at",
    "zero.",
    sep = " "
  )

  reference <- paste(
    "Lochman L, Tanaka Kahiya E, Saade B, Smutny T, Duintjer Tebbens J,",
    "Pavek P, Bernhauerova V (2025).",
    "Quantifying expression and metabolic activity of genes regulated by",
    "pregnane X receptor in primary human hepatocyte spheroids.",
    "PLoS Comput Biol 21(4):e1012886. doi:10.1371/journal.pcbi.1012886.",
    "PMID: 40233301. PMCID: PMC11999711.",
    "Gene expression model: Materials and methods, 'Gene expression model',",
    "Eqs (6)-(10); parameter estimates in Table 1. Metabolic activity model:",
    "Materials and methods, 'Metabolic activity model', Eqs (13)-(14), closed",
    "form Eqs (17)-(18); parameter estimates in Table 2. Initial substrate",
    "amounts from the Fig 4J caption and the Fig D / Fig E / Fig F captions of",
    "S1 Text. Underlying expression data are S2 Data and reference 9 of the",
    "paper, Smutny T, Bernhauerova V, Smutna L, Tebbens JD, Pavek P.",
    "Expression dynamics of pregnane X receptor-controlled genes in 3D primary",
    "human hepatocyte spheroids. Arch Toxicol. 2022;96:195-210.",
    "doi:10.1007/s00204-021-03177-y.",
    sep = " "
  )

  vignette <- "Lochman_2025_rifampicin_pxr_qsp"

  units <- list(
    time = "h",
    dosing = "pmol",
    concentration = paste(
      "pmol/well for the probe substrate and metabolite states; the PXR and",
      "mRNA states are dimensionless (fraction of total PXR, and fold change",
      "over the time-matched vehicle control)"
    )
  )

  paper_specific_compartments <- c(
    "pxr_active",
    "mrna_cyp3a4",
    "mrna_cyp2c9",
    "mrna_cyp2b6",
    "mrna_mdr1",
    "substrate_midazolam",
    "metabolite_hydroxymidazolam",
    "substrate_diclofenac",
    "metabolite_hydroxydiclofenac",
    "substrate_bupropion",
    "metabolite_hydroxybupropion"
  )

  paper_specific_parameters <- c(
    "k_pxr_activation_max",
    "k_pxr_activation_decay",
    "kdeg_pxr",
    "ksyn_mrna_cyp3a4",
    "kdeg_mrna_cyp3a4",
    "ksyn_mrna_cyp2c9",
    "kdeg_mrna_cyp2c9",
    "ksyn_mrna_cyp2b6",
    "kdeg_mrna_cyp2b6",
    "ksyn_mrna_mdr1",
    "kdeg_mrna_mdr1",
    "kmet_cyp3a4_single",
    "kmet_cyp3a4_mixture",
    "kmet_cyp2c9_mixture",
    "kmet_cyp2b6_mixture"
  )

  paper_specific_residual_sds <- c(
    "addSd_mrna_cyp3a4",
    "addSd_mrna_cyp2c9",
    "addSd_mrna_cyp2b6",
    "addSd_mrna_mdr1",
    "addSd_metabolite_hydroxymidazolam",
    "addSd_metabolite_hydroxydiclofenac",
    "addSd_metabolite_hydroxybupropion"
  )

  # The three substrate states are entry states with no inflow; the probe
  # substrate is pipetted into the well, so it arrives as a dose.
  dosing <- c(
    "substrate_midazolam",
    "substrate_diclofenac",
    "substrate_bupropion"
  )

  covariateData <- list(
    CONC_RIFAMPICIN_UM = list(
      description = paste(
        "Total rifampicin concentration bathing the spheroids (the paper's",
        "Lpxr), supplied as an exogenous covariate rather than as a PK state.",
        sep = " "
      ),
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Lochman 2025 Materials and methods, 'Gene expression model': Lpxr is",
        "the aggregate of the intracellular and the extracellular rifampicin",
        "concentration and is assumed FIXED over time. The Discussion",
        "justifies that assumption with measured medium concentrations of",
        "7.9 +/- 0.4 uM (medium) and 9.1 +/- 1.7 uM (medium plus spheroid",
        "lysate) at 24 h and 7.0 +/- 0.6 uM and 8.7 +/- 0.7 uM at 72 h after a",
        "nominal 10 uM dose, the shortfall being made up by rifampicin quinone,",
        "which activates PXR comparably. The fitted data use 1 uM (low) and",
        "10 uM (high); Fig 5 sweeps 0.01-10 uM and the donor-4 validation",
        "(S1 Text Fig I) uses 0.1, 1, 10 and 30 uM. Set to 0 for the vehicle",
        "(0.1 percent dimethyl sulfoxide) control, at which the model holds",
        "every fold mRNA state at 1 by construction. The column may be made",
        "time-varying to represent a medium change that removes rifampicin;",
        "the paper itself keeps it constant throughout, including across the",
        "probe-substrate incubations.",
        sep = " "
      ),
      source_name = "Lpxr"
    ),
    TRT_SUBSTRATE_MIXTURE = list(
      description = paste(
        "Probe-substrate regimen: 1 = the three-probe cocktail of midazolam,",
        "diclofenac and bupropion ('substrate mixture', sm); 0 = midazolam",
        "alone ('single substrate', ss).",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (midazolam alone)",
      notes = paste(
        "Lochman 2025 Materials and methods, 'CYP activity': 80 uL of medium",
        "was replaced with medium enriched with midazolam (10 uM) alone, or",
        "with midazolam (10 uM) together with diclofenac (10 uM) and",
        "bupropion (40 uM). The covariate selects the CYP3A4 metabolic rate",
        "constant only (Table 2: 2.18e-3 /h alone versus 3.02e-3 /h in the",
        "cocktail, a difference the authors report as statistically",
        "significant although the posteriors partly overlap). CYP2C9 and",
        "CYP2B6 were measured only in the cocktail, so their rate constants",
        "do not depend on this column; dose their substrate compartments only",
        "when it is 1. Encoded as a covariate rather than as two model files",
        "because the two regimens share the whole gene-expression layer and",
        "differ in one constant.",
        sep = " "
      ),
      source_name = "ss / sm"
    )
  )

  compartmentData <- list(
    pxr_active = list(
      analyte = "ligand-activated pregnane X receptor",
      units = "fraction of total PXR",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_cyp3a4 = list(
      analyte = "CYP3A4 mRNA",
      units = "fold change over time-matched vehicle control",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_cyp2c9 = list(
      analyte = "CYP2C9 mRNA",
      units = "fold change over time-matched vehicle control",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_cyp2b6 = list(
      analyte = "CYP2B6 mRNA",
      units = "fold change over time-matched vehicle control",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_mdr1 = list(
      analyte = "MDR1 (ABCB1) mRNA",
      units = "fold change over time-matched vehicle control",
      specimen = "tissue",
      verified = TRUE
    ),
    substrate_midazolam = list(
      analyte = "midazolam",
      units = "pmol/well",
      specimen = "culture medium",
      verified = TRUE
    ),
    metabolite_hydroxymidazolam = list(
      analyte = "1-hydroxymidazolam",
      units = "pmol/well",
      specimen = "culture medium",
      verified = TRUE
    ),
    substrate_diclofenac = list(
      analyte = "diclofenac",
      units = "pmol/well",
      specimen = "culture medium",
      verified = TRUE
    ),
    metabolite_hydroxydiclofenac = list(
      analyte = "4-hydroxydiclofenac",
      units = "pmol/well",
      specimen = "culture medium",
      verified = TRUE
    ),
    substrate_bupropion = list(
      analyte = "bupropion",
      units = "pmol/well",
      specimen = "culture medium",
      verified = TRUE
    ),
    metabolite_hydroxybupropion = list(
      analyte = "hydroxybupropion",
      units = "pmol/well",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (3D spheroids of primary human hepatocytes, BioIVT; three donors fitted, a fourth used for prediction validation)",
    n_subjects = 4L,
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = NA_character_,
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "Not applicable -- primary human hepatocytes in 3D spheroid culture.",
    dose_range = paste(
      "Rifampicin 1 uM (low) and 10 uM (high) for the fitted data, held",
      "constant with medium changes at 72 and 120 h; 0.1, 1, 10 and 30 uM for",
      "the donor-4 prediction check; 0.01-10 uM for the Fig 5 concentration",
      "sweep. Probe substrates midazolam 10 uM, diclofenac 10 uM and",
      "bupropion 40 uM in 80 uL of medium, i.e. 800, 800 and 3200 pmol per",
      "well, incubated for 4 h. PXR antagonist SPA70 10 uM for the mRNA",
      "degradation arm.",
      sep = " "
    ),
    regions = NA_character_,
    notes = paste(
      "Primary human hepatocytes were seeded at 1500 cells / 100 uL / well on",
      "ultra-low-attachment 96-well plates to form 3D spheroids (Materials and",
      "methods, 'Cell culture'); three donors were supplied by BioIVT",
      "(Westbury, New York). Spheroids were harvested at 4, 8, 12, 24, 48, 72,",
      "120 and 168 h (and at 240 h for the 10 uM arm) and CYP3A4, CYP2C9,",
      "CYP2B6 and MDR1 mRNA quantified by RT-qPCR as the fold change over the",
      "time-matched 0.1 percent dimethyl sulfoxide control. mRNA degradation",
      "was measured separately by adding the PXR antagonist SPA70 (10 uM) at",
      "72 h and sampling 12, 24, 36 and 48 h later.",
      "The expression data are those of Smutny et al. (Arch Toxicol 2022;",
      "reference [9] of the paper), re-presented per donor, with the 240 h",
      "time point and the CYP2B6 degradation arm newly measured here.",
      "DONOR 4, used only to check predictions, is a 58-year-old African",
      "American male (Materials and methods, 'Validation of CYP3A4 fold mRNA",
      "predictions by mathematical model'); his CYP3A4 fold mRNA was measured",
      "at 24 and 72 h after 0.1, 1, 10 and 30 uM rifampicin.",
      "Parameters were estimated by MCMC (Matlab slicesample) against the",
      "DONOR-MEAN fold change at each time, using the between-donor standard",
      "deviation at that time as the likelihood sigma (Eqs 19-21), with",
      "uniform priors. There is therefore no between-donor random-effect model",
      "and no residual-error model to carry over.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Every parameter is FIXED. Lochman 2025 reports MCMC maximum-likelihood
    # point estimates with 95% credible intervals (Tables 1 and 2) for a
    # deterministic ODE model fitted to donor-mean data; nothing in the
    # paper is an individual-level random effect.
    #
    # Time is in HOURS throughout. The PXR state is a FRACTION of total PXR
    # (Eq 6 is Eq 1 divided by PXRtot); the mRNA states are FOLD CHANGE over
    # the time-matched vehicle control (Eqs 7-10 are Eqs 2-5 divided by the
    # rifampicin-free steady state mRNA*gene = pmRNAgene,back / kmRNAgene,deg).
    # Substrate and metabolite states are in pmol per well.
    # =====================================================================

    # --- PXR activation and loss (Eq 6; Table 1 rows 1-3) ----------------
    k_pxr_activation_max <- fixed(0.143)
    label("Maximum PXR activation rate constant kpxr,max (1/(uM*h))")
    # Table 1 'maximum PXR activation rate constant, kpxr,max' = 0.143
    # [0.107; 0.208] uM^-1 h^-1.

    k_pxr_activation_decay <- fixed(0.049)
    label("Rate constant for the time-dependent decay of the PXR activation rate kr (1/h)")
    # Table 1 'rate constant controling reduction in PXR activation rate, kr'
    # = 0.049 [0.033; 0.088] /h. Enters only as kpxr(t) = kpxr,max*exp(-kr*t)
    # (Materials and methods, 'Gene expression model'). Mechanistically
    # distinct from kdeg_pxr: kr slows the FORMATION of activated PXR
    # (exhaustion of transcriptional co-factors, or PXR phosphorylation via
    # cell-signalling cross-talk), while kdeg_pxr removes PXR already
    # activated (Results, 'Quantitative description of PXR activation ...').

    kdeg_pxr <- fixed(0.011)
    label("Activated PXR degradation rate constant kpxr,deg (1/h)")
    # Table 1 'activated PXR degradation rate constant, kpxrdeg' = 0.011
    # [0.007; 0.017] /h.

    # --- PXR-dependent fold transcription and mRNA loss ------------------
    # Eqs 7-10. ksyn_mrna_<gene> is the paper's kfold,mRNA,gene, the
    # PXR-DEPENDENT fold transcription rate constant, which the Methods give
    # as kmRNAgene * PXRtot / mRNA*gene -- so it is already expressed on the
    # fold scale and is not comparable with a raw transcription rate.
    # kdeg_mrna_<gene> is the paper's kmRNAgene,deg; it appears twice in each
    # equation, as the zero-order baseline production AND as the first-order
    # loss, because the baseline fold level is 1 by construction.
    ksyn_mrna_cyp3a4 <- fixed(0.083)
    label("PXR-dependent CYP3A4 fold mRNA transcription rate constant (1/h)")
    # Table 1 'PXR-dependent CYP3A4 mRNA fold transcription rate constant,
    # kfold mRNAcyp3a4' = 0.083 [0.069; 0.093] /h.

    kdeg_mrna_cyp3a4 <- fixed(0.044)
    label("CYP3A4 mRNA degradation rate constant (1/h)")
    # Table 1 'CYP3A4 mRNA degradation rate constant, kmRNAcyp3a4,deg' =
    # 0.044 [0.040; 0.048] /h, estimated from the SPA70 degradation arm
    # (Fig 1A) through Eq 23.

    ksyn_mrna_cyp2c9 <- fixed(0.040)
    label("PXR-dependent CYP2C9 fold mRNA transcription rate constant (1/h)")
    # Table 1 'PXR-dependent CYP2C9 mRNA fold transcription rate constant,
    # kfold mRNAcyp2c9' = 0.040 [0.035; 0.047] /h.

    kdeg_mrna_cyp2c9 <- fixed(0.036)
    label("CYP2C9 mRNA degradation rate constant (1/h)")
    # Table 1 'CYP2C9 mRNA degradation rate constant, kmRNAcyp2c9,deg' =
    # 0.036 [0.034; 0.037] /h (SPA70 degradation arm, Fig 1B).

    ksyn_mrna_cyp2b6 <- fixed(0.139)
    label("PXR-dependent CYP2B6 fold mRNA transcription rate constant (1/h)")
    # Table 1 'PXR-dependent CYP2B6 mRNA fold transcription rate constant,
    # kfold mRNAcyp2b6' = 0.139 [0.123; 0.168] /h -- the largest of the four,
    # although CYP2B6 turns out to be the least efficient metaboliser.

    kdeg_mrna_cyp2b6 <- fixed(0.034)
    label("CYP2B6 mRNA degradation rate constant (1/h)")
    # Table 1 'CYP2B6 mRNA degradation rate constant, kmRNAcyp2b6,deg' =
    # 0.034 [0.029; 0.041] /h (SPA70 degradation arm, Fig 1C; newly measured
    # in this paper).

    ksyn_mrna_mdr1 <- fixed(0.026)
    label("PXR-dependent MDR1 fold mRNA transcription rate constant (1/h)")
    # Table 1 'PXR-dependent MDR1 mRNA fold transcription rate constant,
    # kfold mRNAmdr1' = 0.026 [0.023; 0.033] /h.

    kdeg_mrna_mdr1 <- fixed(0.023)
    label("MDR1 mRNA degradation rate constant (1/h)")
    # Table 1 'MDR1 mRNA degradation rate constant, kmRNAmdr1,deg' = 0.023
    # [0.018; 0.034] /h. NOT comparable with the three CYP degradation
    # constants: SPA70 produced no spontaneous fall in MDR1 mRNA (S1 Text
    # Fig A), because MDR1 basal transcription is maintained largely by the
    # constitutive androstane receptor rather than by PXR, so this constant
    # was estimated from the long-term expression profile (Fig 2H and 2M)
    # instead of from a degradation arm (Results and Discussion).

    # --- CYP-specific metabolic rate constants (Eqs 13-14; Table 2) ------
    # kmet_<cyp>_<regimen> is the paper's kfold,met,cyp: the raw constant
    # kmet,cyp multiplied by the rifampicin-free steady-state mRNA level
    # mRNA*cyp, so that it multiplies the FOLD mRNA state. Units are 1/h
    # because the fold mRNA level is dimensionless.
    kmet_cyp3a4_single <- fixed(2.18e-3)
    label("CYP3A4 metabolic rate constant, midazolam given alone (1/h)")
    # Table 2 'CYP3A4 metabolic rate constant, kfold metcyp3a4,ss' =
    # 2.18 [1.75; 2.18] x 10^-3 /h. Applies when TRT_SUBSTRATE_MIXTURE = 0.

    kmet_cyp3a4_mixture <- fixed(3.02e-3)
    label("CYP3A4 metabolic rate constant, midazolam in the three-probe cocktail (1/h)")
    # Table 2 'CYP3A4 metabolic rate constant, kfold metcyp3a4,sm' =
    # 3.02 [2.76; 3.28] x 10^-3 /h. Applies when TRT_SUBSTRATE_MIXTURE = 1.

    kmet_cyp2c9_mixture <- fixed(1.41e-3)
    label("CYP2C9 metabolic rate constant, diclofenac in the three-probe cocktail (1/h)")
    # Table 2 'CYP2C9 metabolic rate constant, kfold metcyp2c9,sm' =
    # 1.41 [1.30; 1.51] x 10^-3 /h. Measured only in the cocktail.

    kmet_cyp2b6_mixture <- fixed(0.85e-4)
    label("CYP2B6 metabolic rate constant, bupropion in the three-probe cocktail (1/h)")
    # Table 2 'CYP2B6 metabolic rate constant, kfold metcyp2b6,sm' =
    # 0.85 [0.60; 1.11] x 10^-4 /h, i.e. 8.5e-5 /h. Measured only in the
    # cocktail. More than an order of magnitude below CYP3A4 and CYP2C9,
    # which is why CYP2B6 accumulates the least metabolite despite carrying
    # the largest fold mRNA induction.

    # --- Residual error --------------------------------------------------
    # NOT REPORTED. The likelihood (Eqs 19-21 and 25) uses the measured
    # between-donor standard deviation at each time point as a KNOWN sigma;
    # no residual-error parameter was estimated and none is tabulated. Per
    # the standing policy on unreported residual error every standard
    # deviation is fixed at zero, so the model returns the deterministic
    # maximum-likelihood trajectory. Flagged in the vignette Errata.
    addSd_mrna_cyp3a4 <- fixed(0)
    label("Additive residual SD on CYP3A4 fold mRNA; ZERO - not reported in source (unitless)")
    addSd_mrna_cyp2c9 <- fixed(0)
    label("Additive residual SD on CYP2C9 fold mRNA; ZERO - not reported in source (unitless)")
    addSd_mrna_cyp2b6 <- fixed(0)
    label("Additive residual SD on CYP2B6 fold mRNA; ZERO - not reported in source (unitless)")
    addSd_mrna_mdr1 <- fixed(0)
    label("Additive residual SD on MDR1 fold mRNA; ZERO - not reported in source (unitless)")
    addSd_metabolite_hydroxymidazolam <- fixed(0)
    label("Additive residual SD on 1-hydroxymidazolam, per well; ZERO - not reported in source (pmol)")
    addSd_metabolite_hydroxydiclofenac <- fixed(0)
    label("Additive residual SD on 4-hydroxydiclofenac, per well; ZERO - not reported in source (pmol)")
    addSd_metabolite_hydroxybupropion <- fixed(0)
    label("Additive residual SD on hydroxybupropion, per well; ZERO - not reported in source (pmol)")
  })

  model({
    # ===================================================================
    # Gene expression model -- Lochman 2025 Eqs (6)-(10).
    #
    # `t` is time since the start of rifampicin treatment, so a simulation
    # must put the rifampicin exposure at t = 0; the decaying activation
    # rate constant is written against that origin.
    # ===================================================================
    k_pxr_activation <- k_pxr_activation_max * exp(-k_pxr_activation_decay * t) # kpxr(t) = kpxr,max*exp(-kr*t)

    # Eq 6: free PXR (the complement of the activated fraction) is activated
    # by rifampicin at kpxr(t) per uM, and activated PXR degrades at kpxr,deg.
    d/dt(pxr_active) <- k_pxr_activation * (1 - pxr_active) * CONC_RIFAMPICIN_UM -
      kdeg_pxr * pxr_active

    # Eqs 7-10: each fold mRNA level is produced by activated PXR at
    # kfold,mRNA,gene and relaxes towards its vehicle-control baseline of 1
    # at kmRNA,gene,deg.
    d/dt(mrna_cyp3a4) <- ksyn_mrna_cyp3a4 * pxr_active + kdeg_mrna_cyp3a4 * (1 - mrna_cyp3a4)
    d/dt(mrna_cyp2c9) <- ksyn_mrna_cyp2c9 * pxr_active + kdeg_mrna_cyp2c9 * (1 - mrna_cyp2c9)
    d/dt(mrna_cyp2b6) <- ksyn_mrna_cyp2b6 * pxr_active + kdeg_mrna_cyp2b6 * (1 - mrna_cyp2b6)
    d/dt(mrna_mdr1) <- ksyn_mrna_mdr1 * pxr_active + kdeg_mrna_mdr1 * (1 - mrna_mdr1)

    # ===================================================================
    # Metabolic activity model -- Lochman 2025 Eqs (13)-(14).
    #
    # Each probe substrate is converted to its metabolite in proportion to
    # the remaining substrate and to the FOLD mRNA level of the responsible
    # enzyme. Substrate and metabolite degradation are assumed negligible
    # over the experiment, so substrate + metabolite is conserved.
    # ===================================================================
    # Table 2 fitted midazolam alone and midazolam in the cocktail as two
    # separate constants (Results, 'Quantitative description of metabolic
    # activity of PXR-regulated genes').
    kmet_cyp3a4 <- kmet_cyp3a4_single * (1 - TRT_SUBSTRATE_MIXTURE) +
      kmet_cyp3a4_mixture * TRT_SUBSTRATE_MIXTURE

    rate_hydroxymidazolam <- kmet_cyp3a4 * substrate_midazolam * mrna_cyp3a4
    rate_hydroxydiclofenac <- kmet_cyp2c9_mixture * substrate_diclofenac * mrna_cyp2c9
    rate_hydroxybupropion <- kmet_cyp2b6_mixture * substrate_bupropion * mrna_cyp2b6

    d/dt(substrate_midazolam) <- -rate_hydroxymidazolam
    d/dt(metabolite_hydroxymidazolam) <- rate_hydroxymidazolam
    d/dt(substrate_diclofenac) <- -rate_hydroxydiclofenac
    d/dt(metabolite_hydroxydiclofenac) <- rate_hydroxydiclofenac
    d/dt(substrate_bupropion) <- -rate_hydroxybupropion
    d/dt(metabolite_hydroxybupropion) <- rate_hydroxybupropion

    # Initial conditions. The fold mRNA levels start at the vehicle-control
    # baseline of 1; activated PXR and all substrate / metabolite states
    # start at 0, the substrates being filled by a dosing event.
    mrna_cyp3a4(0) <- 1
    mrna_cyp2c9(0) <- 1
    mrna_cyp2b6(0) <- 1
    mrna_mdr1(0) <- 1

    # ===================================================================
    # Observations. The measured quantities ARE the states: fold mRNA by
    # RT-qPCR (Fig 1D-1K) and metabolite amount per well by LC-MS/MS
    # (Fig 4A-4D, and S1 Text Figs D-F panels A-D). Activated PXR is a
    # predicted, unmeasured state and carries no endpoint.
    # ===================================================================
    mrna_cyp3a4 ~ add(addSd_mrna_cyp3a4)
    mrna_cyp2c9 ~ add(addSd_mrna_cyp2c9)
    mrna_cyp2b6 ~ add(addSd_mrna_cyp2b6)
    mrna_mdr1 ~ add(addSd_mrna_mdr1)
    metabolite_hydroxymidazolam ~ add(addSd_metabolite_hydroxymidazolam)
    metabolite_hydroxydiclofenac ~ add(addSd_metabolite_hydroxydiclofenac)
    metabolite_hydroxybupropion ~ add(addSd_metabolite_hydroxybupropion)
  })
}
