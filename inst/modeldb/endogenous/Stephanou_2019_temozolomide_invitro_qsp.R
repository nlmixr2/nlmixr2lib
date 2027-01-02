Stephanou_2019_temozolomide_invitro_qsp <- function() {
  description <- paste(
    "In vitro (U87 glioma / generic normal cell). QSP. Non-spatial cellular",
    "PK-PD model of temozolomide (TMZ) pH-dependent activation and DNA-adduct",
    "formation. Five ODE states for one cell bathed in a constant-pH medium:",
    "extracellular TMZ, intracellular TMZ, intracellular MTIC, the",
    "methyldiazonium cation and DNA adducts. TMZ crosses the membrane by passive",
    "diffusion, is converted pH-dependently to MTIC (fast at alkaline pH, stable",
    "at acidic pH), MTIC degrades pH-dependently to the cation, and the cation",
    "forms DNA adducts (the efficacy marker) in competition with its own rapid",
    "degradation. Extracellular pH is the experimental covariate PH_MEDIUM;",
    "intracellular pH is derived from it by a cell-type-specific linear law",
    "(tumor cells hold a less acidic intracellular pH than normal cells), so the",
    "binary covariate CELL_TUMOR selects the tumor-versus-normal behaviour and",
    "reproduces the differential TMZ sensitivity of Figure 4. Deterministic: the",
    "source reports no inter-individual variability and no residual-error model.",
    "The structural PK-PD model and its parameters are from Ballesta 2014; this",
    "extraction is the non-spatial intracellular layer only. The 2D spatial",
    "diffusion PDE plus cellular automaton of the full paper cannot be expressed",
    "in rxode2 and is omitted (see the vignette).",
    sep = " "
  )
  reference <- paste(
    "Stephanou A, Ballesta A (2019). pH as a potential therapeutic target to",
    "improve temozolomide antitumor efficacy: A mechanistic modeling study.",
    "Pharmacol Res Perspect 7(1):e00454. doi:10.1002/prp2.454. PMCID:",
    "PMC6349072. Model equations Eqs 1-7 and 12, Table 1 and Figures 3-4.",
    "Structural PK-PD model and transport / metabolism / PD parameters from the",
    "original experimentally validated model: Ballesta A, Zhou Q, Zhang X, Lv H,",
    "Gallo JM (2014). Multiscale Design of Cell-Type-Specific",
    "Pharmacokinetic/Pharmacodynamic Models for Personalized Medicine:",
    "Application to Temozolomide in Brain Tumors. CPT Pharmacometrics Syst",
    "Pharmacol 3:e112. doi:10.1038/psp.2014.9. PMCID: PMC4017092 (cell-culture",
    "column of Table 1).",
    sep = " "
  )
  vignette <- "Stephanou_2019_temozolomide_invitro_qsp"

  units <- list(
    time = "h",
    concentration = paste(
      "umol/L for the TMZ, MTIC and cation states; the adduct state accumulates",
      "in umol/L and is reported as nmol/L (x 1000) in the source figures",
      sep = " "
    )
  )

  # The five states are paper-mechanistic reaction species; none maps onto a
  # canonical PK compartment role. Names spell out the molecule and location
  # (the source uses To, Ti, Mi, Ci, Add).
  paper_specific_compartments <- c(
    "tmz_extra",
    "tmz_intra",
    "mtic",
    "cation",
    "adduct"
  )

  # All structural constants are mechanistic reaction / transport / volume
  # parameters specific to this TMZ model; none is a canonical popPK stem. They
  # are held fixed (deterministic model calibrated in Ballesta 2014, not fitted
  # here).
  paper_specific_parameters <- c(
    "pT",
    "pT2",
    "kT0",
    "ph_coef_tmz",
    "kM0",
    "ph_coef_mtic",
    "kcat",
    "kadd",
    "vi_cell",
    "vo_medium",
    "tmz0",
    "aphi_tumor",
    "bphi_tumor",
    "aphi_normal",
    "bphi_normal"
  )

  # PH_MEDIUM: extracellular pH of the culture medium, the experimental
  # condition the study varies (canonical, general scope). CELL_TUMOR: a
  # single-paper binary selector for the intracellular-pH regulation law (1 =
  # tumor cell, holding a less acidic intracellular pH; 0 = normal healthy
  # cell, whose intracellular pH follows the extracellular one with an acidic
  # shift). Defined fully here; not added to the shared covariate register.
  covariateData <- list(
    PH_MEDIUM = list(
      description = paste(
        "Extracellular pH of the culture medium, assumed constant and uniform",
        "(the medium is a buffer solution). Drives TMZ extracellular metabolism",
        "and, through CELL_TUMOR, intracellular pH.",
        sep = " "
      ),
      units = "pH units",
      type = "continuous",
      reference_category = NULL,
      source_name = "pHe",
      notes = paste(
        "Studied over pHe 5.8-9 (Figure 4). Enters as a selector on the",
        "pH-dependent rate constants rather than a continuous slope.",
        sep = " "
      )
    ),
    CELL_TUMOR = list(
      description = paste(
        "Cell-type indicator selecting the intracellular-pH regulation law.",
        "1 = tumor cell: intracellular pH pHi = 0.4928 * pHe + 3.9226 (Eq 12,",
        "linear regression over SCK, CC139, PANC-1 and general tumor cell data,",
        "Figure 3 f(x)); 0 = normal healthy cell: pHi = pHe - 0.4 (Figure 3",
        "g(x), physiological status point pHe = pHi = 7.4). Tumor cells maintain",
        "a less acidic intracellular pH in an acidic medium, giving greater TMZ",
        "activation and DNA damage than normal cells at the same pHe.",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal healthy cell)",
      source_name = "cell type (tumor vs normal), Figure 3",
      notes = paste(
        "Single-paper column, defined by this entry; not added to the shared",
        "covariate register (operator ruling, sidecar request-001 q3). The",
        "normal-cell law g(x) is stated valid only for pHe >= 7 (below it the",
        "medium acidity is lethal to normal cells); the model computes it",
        "linearly at any pHe, matching the normal-cell curves of Figure 4C.",
        sep = " "
      )
    )
  )

  compartmentData <- list(
    tmz_extra = list(
      analyte = "temozolomide (TMZ)",
      units = "umol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    tmz_intra = list(
      analyte = "temozolomide (TMZ)",
      units = "umol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    mtic = list(
      analyte = "MTIC (5-(3-methyltriazen-1-yl)imidazole-4-carboxamide)",
      units = "umol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    cation = list(
      analyte = "methyldiazonium cation",
      units = "umol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    adduct = list(
      analyte = "DNA adducts",
      units = "umol/L (reported as nmol/L in the source)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (U87 human glioma cell line; generic normal cell)",
    n_subjects = NA_integer_,
    disease_state = "glioblastoma (U87 glioma cells) versus normal healthy cells",
    dose_range = paste(
      "single in vitro TMZ exposure; extracellular TMZ set to 62 umol/L as the",
      "initial condition (the Results text states 60 umol/L; Table 1 TMZ0 = 62",
      "reproduces Figure 4)",
      sep = " "
    ),
    notes = paste(
      "Non-spatial cellular PK-PD for a single cell in a constant-pH medium.",
      "Transport and metabolism parameters were estimated in Ballesta 2014 from",
      "TMZ / MTIC / AIC concentration-time data in buffer solutions (four pH",
      "values) and U87 glioma cell culture; kadd was estimated from the U87 PD",
      "data (800 umol/L TMZ for 1 h giving 70 nmol/L adducts with no DNA",
      "repair). The volumes pT, pT2, Vi and Vo here are the Stephanou 2019",
      "Appendix A rescaling to a single cellular-automaton cell (Vi = 8 pL,",
      "Vo = 25 uL); the unscaled ratios reproduce the same intracellular",
      "kinetics.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Deterministic mechanistic model: all parameters are held fixed (the
    # structure and values are the calibrated Ballesta 2014 model; nothing is
    # re-fitted here). Time is in hours.
    #
    # DNA-adduct formation rate kadd: encoded at 1.81 h-1, the value in
    # Ballesta 2014 Table 1 (cell-culture column, 0.33% CV) and the value that
    # reproduces Stephanou 2019 Figure 4B-E to <1%. Stephanou 2019 Table 1
    # prints kadd = 0.005 h-1, which is contradicted both by that paper's own
    # Figure 4 and by the upstream source it cites; the printed 0.005 instead
    # matches Appendix Figure B1D. See the vignette Errata (sidecar
    # request-001 q1).
    #
    # Transport volumes (*) are the Stephanou 2019 Appendix A single-cell
    # rescaling (Eqs A2-A3): pT = 4.34e-9, pT2 = 9.14e-9 L/h, Vi = 8 pL,
    # Vo = 25 uL. Metabolism / PD constants (kT0, lambdaT, kM0, lambdaM, kcat,
    # kadd) are the Ballesta 2014 cell-culture estimates.
    # =====================================================================
    pT <- fixed(4.34e-9)
    label("TMZ cellular influx rate constant (L/h)") # Table 1 pT*, Appendix A Eq A2
    pT2 <- fixed(9.14e-9)
    label("TMZ cellular efflux rate constant (L/h)") # Table 1 pT2*, Appendix A Eq A3
    kT0 <- fixed(1.1e-7)
    label("TMZ-to-MTIC conversion base rate (1/h)") # Table 1 kT0; Ballesta 2014 buffer study
    ph_coef_tmz <- fixed(2.09)
    label("pH coefficient lambdaT of TMZ-to-MTIC conversion (unitless)") # Table 1 lambdaT; Ballesta 2014 cell culture
    kM0 <- fixed(292)
    label("MTIC-to-cation degradation base rate (1/h)") # Table 1 kM0; Ballesta 2014 buffer study
    ph_coef_mtic <- fixed(0.31)
    label("pH coefficient lambdaM of MTIC degradation (unitless)") # Table 1 lambdaM; Ballesta 2014 cell culture
    kcat <- fixed(6000)
    label("methyldiazonium cation degradation rate (1/h)") # Table 1 kcat; half-life 0.4 s
    kadd <- fixed(1.81)
    label("DNA-adduct formation rate (1/h)") # Ballesta 2014 Table 1 (cell culture); see Errata re Stephanou Table 1 printed 0.005
    vi_cell <- fixed(8e-12)
    label("Intracellular (single cell) volume (L)") # Table 1 Vi*, Appendix A
    vo_medium <- fixed(25e-6)
    label("Extracellular medium volume (L)") # Table 1 Vo*, Appendix A
    tmz0 <- fixed(62)
    label("Initial extracellular TMZ concentration (umol/L)") # Table 1 TMZ0
    aphi_tumor <- fixed(0.4928)
    label("Tumor-cell intracellular-pH slope on pHe (unitless)") # Eq 12, Figure 3 f(x)
    bphi_tumor <- fixed(3.9226)
    label("Tumor-cell intracellular-pH intercept (unitless)") # Eq 12, Figure 3 f(x)
    aphi_normal <- fixed(1.0)
    label("Normal-cell intracellular-pH slope on pHe (unitless)") # Figure 3 g(x); pHi = pHe - 0.4
    bphi_normal <- fixed(-0.4)
    label("Normal-cell intracellular-pH intercept (unitless)") # Figure 3 g(x); pHi = pHe - 0.4
  })

  model({
    # Stephanou 2019 Eqs 1-7 and 12 (non-spatial cellular PK-PD). Extracellular
    # pH is the covariate; intracellular pH is derived per cell type (Eq 12 for
    # tumor cells, Figure 3 g(x) for normal cells).
    pHe <- PH_MEDIUM
    pHi <- CELL_TUMOR * (aphi_tumor * pHe + bphi_tumor) +
      (1 - CELL_TUMOR) * (aphi_normal * pHe + bphi_normal)

    # pH-dependent rate constants (Eqs 6-7). TMZ conversion uses extracellular
    # pH outside the cell and intracellular pH inside; MTIC degradation is
    # intracellular only.
    kTe <- kT0 * exp(ph_coef_tmz * pHe)
    kTi <- kT0 * exp(ph_coef_tmz * pHi)
    kMi <- kM0 * exp(-ph_coef_mtic * pHi)

    # Eq 1 (corrected): the printed Eq 1 places the conversion and decay terms
    # on the wrong states and makes To diverge; the physically consistent form
    # (matching Eq 9, Figure 2C and Appendix B, and reproducing Figure 4A) is
    # used here. See the vignette Errata (sidecar request-001 q2).
    d/dt(tmz_extra) <- (pT2 / vo_medium) * tmz_intra -
      (pT / vo_medium) * tmz_extra - kTe * tmz_extra
    # Eq 2: intracellular TMZ.
    d/dt(tmz_intra) <- (pT / vi_cell) * tmz_extra -
      (pT2 / vi_cell) * tmz_intra - kTi * tmz_intra
    # Eq 3: intracellular MTIC.
    d/dt(mtic) <- kTi * tmz_intra - kMi * mtic
    # Eq 4: methyldiazonium cation (forms adducts in competition with its own
    # rapid degradation).
    d/dt(cation) <- kMi * mtic - (kcat + kadd) * cation
    # Eq 5: DNA adducts, the efficacy marker.
    d/dt(adduct) <- kadd * cation

    # Initial condition: TMZ is applied to the extracellular medium; the cell
    # starts clean (all intracellular states at 0).
    tmz_extra(0) <- tmz0

    # No residual-error or IIV model: the source is a deterministic mechanistic
    # model and reports neither a residual-error magnitude nor between-cell
    # variance for this non-spatial layer.
  })
}
