Kahiya_2026_25desacetylrifampicin_qsp <- function() {
  description <- paste(
    "QSP. In vitro (3D primary human hepatocyte spheroids). Mechanistic ODE",
    "model of pregnane X receptor (PXR) activation by 25-desacetyl rifampicin",
    "(25-DRIF, the primary metabolite of rifampicin) and the downstream",
    "induction of CYP3A4, CYP2C9 and CYP2B6 mRNA (Kahiya 2026). A single PXR",
    "activation state is driven by a constant 25-DRIF medium concentration at a",
    "time-decaying activation rate kpxr(t) = kpxrmax * exp(-kr * t); activated",
    "PXR then drives fold-change transcription of three CYP mRNA states, each",
    "with first-order turnover toward the vehicle-control baseline of 1. States",
    "are expressed relative to the vehicle (DMSO) control: PXR is the fraction",
    "of total PXR activated and the CYP states are mRNA fold-change. Parameter",
    "values are the maximum-likelihood best-fit of model configuration MC2 (the",
    "BIC-selected configuration), in which kpxrmax, the CYP3A4 and the CYP2B6",
    "transcription rate constants are 25-DRIF-specific estimates while the PXR",
    "and mRNA degradation constants, kr, and the CYP2C9 transcription constant",
    "are fixed to the rifampicin values of Lochman et al. (2025). Deterministic:",
    "no IIV or residual error.",
    sep = " "
  )
  reference <- paste(
    "Kahiya N, Smutny T, Pavek P, Duintjer Tebbens J (2026). In Silico",
    "Comparison of Rifampicin and 25-desacetyl Rifampicin-Induced PXR-Mediated",
    "CYP450 Transcriptional Response in 3D Primary Human Hepatocytes.",
    "Bull Math Biol 88:XX. doi:10.1007/s11538-026-01619-1. PMID: 41787130;",
    "PMCID: PMC12963181.",
    "Model equations (5)-(8) and parameter estimates for configuration MC2 from",
    "Table 1. Fixed PXR and CYP mRNA degradation constants, kr, and the CYP2C9",
    "transcription constant are reiterated from Lochman J, Smutny T, Pavek P,",
    "Duintjer Tebbens J (2025). PLoS Comput Biol 21(4):e1012886.",
    "doi:10.1371/journal.pcbi.1012886. CYP mRNA expression data previously in",
    "Smutny T et al. (2024).",
    sep = " "
  )
  vignette <- "Kahiya_2026_25desacetylrifampicin_qsp"

  # Each ODE state is a mechanistic quantity relative to the vehicle control
  # (Kahiya 2026 Equations (5)-(8), Figure 2); none maps onto a canonical PK
  # compartment role. 'pxr' is the fraction of total PXR activated; the three
  # 'cyp*' states are mRNA fold-change relative to the DMSO control (baseline 1).
  paper_specific_compartments <- c(
    "pxr",
    "cyp3a4",
    "cyp2c9",
    "cyp2b6"
  )

  paper_specific_parameters <- c(
    "kpxrmax",
    "kpxrdecay",
    "kpxrdeg",
    "kcyp3a4",
    "kcyp2c9",
    "kcyp2b6",
    "kdegcyp3a4",
    "kdegcyp2c9",
    "kdegcyp2b6",
    "conc_25drif"
  )

  units <- list(
    time = "h",
    concentration = "fold-change relative to vehicle (DMSO) control"
  )

  covariateData <- list()

  compartmentData <- list(
    pxr = list(
      analyte = "activated pregnane X receptor (fraction of total PXR)",
      units = "fraction",
      specimen = "tissue",
      verified = TRUE
    ),
    cyp3a4 = list(
      analyte = "CYP3A4 mRNA (fold-change vs vehicle control)",
      units = "fold-change",
      specimen = "tissue",
      verified = TRUE
    ),
    cyp2c9 = list(
      analyte = "CYP2C9 mRNA (fold-change vs vehicle control)",
      units = "fold-change",
      specimen = "tissue",
      verified = TRUE
    ),
    cyp2b6 = list(
      analyte = "CYP2B6 mRNA (fold-change vs vehicle control)",
      units = "fold-change",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (3D primary human hepatocyte spheroids)",
    n_subjects = 3L,
    n_studies = 1L,
    disease_state = paste(
      "Cryopreserved primary human hepatocytes from three donors (all female:",
      "27 y African American, 30 y Hispanic, 39 y Caucasian) self-aggregated",
      "into 3D spheroids (1,500 cells/well) and, on day 8, exposed to 25-DRIF",
      "at 10 uM for 12, 24, 48, 72 and 120 h; CYP3A4, CYP2C9 and CYP2B6 mRNA",
      "by qPCR normalized to TBP, as fold change vs the DMSO control at the",
      "same time point.",
      sep = " "
    ),
    dose_range = paste(
      "Constant 25-DRIF medium concentration applied via conc_25drif (uM);",
      "fitted at 10 uM. Concentration-response predictions in the paper span",
      "0.001-100 uM.",
      sep = " "
    ),
    notes = paste(
      "Deterministic mechanistic (QSP) model; no between-subject or residual",
      "variability. Parameters fitted collectively across the three donors by",
      "MCMC (Matlab slicesample, uniform priors). Values are the MC2",
      "best-fit (BIC-selected). PXR is normalized by total PXR and the CYP",
      "states by their basal steady state, so the model carries no absolute",
      "PXRtot or basal-transcription value.",
      sep = " "
    )
  )

  ini({
    # =========================================================================
    # Deterministic QSP constants (Kahiya 2026 Table 1, configuration MC2).
    # Time in hours (h); conc_25drif in micromolar (uM); kpxrmax in uM^-1 h^-1;
    # all other rate constants in h^-1. States are dimensionless: pxr is the
    # activated fraction of total PXR, the cyp* states are mRNA fold-change.
    # 'fixed()' marks constants carried over from Lochman et al. (2025) (the
    # ligand-independent PXR and mRNA turnover processes and the CYP2C9
    # transcription constant) and the experimental 25-DRIF concentration;
    # the three un-fixed constants are the 25-DRIF-specific MC2 estimates.
    # =========================================================================

    # --- 25-DRIF-specific estimated constants (MC2) --------------------------
    kpxrmax <- 7.35e-3; label("Maximum PXR activation rate constant for 25-DRIF (uM^-1*h^-1)") # Kahiya 2026 Table 1 MC2 'kpxr,max' = 7.35e-3 uM^-1 h^-1 (95% CI [5.80, 9.05]e-3)
    kcyp3a4 <- 0.101; label("PXR-dependent CYP3A4 mRNA fold transcription rate constant (h^-1)") # Kahiya 2026 Table 1 MC2 'kmRNA_cyp3a4_fold' = 0.101 h^-1 (95% CI [0.085, 0.121])
    kcyp2b6 <- 0.062; label("PXR-dependent CYP2B6 mRNA fold transcription rate constant (h^-1)") # Kahiya 2026 Table 1 MC2 'kmRNA_cyp2b6_fold' = 0.062 h^-1 (95% CI [0.041, 0.086])

    # --- Constants fixed from Lochman et al. (2025) (rifampicin fit) ----------
    kcyp2c9 <- fixed(0.040); label("PXR-dependent CYP2C9 mRNA fold transcription rate constant (h^-1)") # Kahiya 2026 Table 1 MC2 'kmRNA_cyp2c9_fold' fixed from Lochman 2025 = 0.040 h^-1
    kpxrdecay <- fixed(0.049); label("Rate constant for the time-dependent decrease in PXR activation rate (h^-1)") # Kahiya 2026 Table 1 'kr' fixed from Lochman 2025 = 0.049 h^-1
    kpxrdeg <- fixed(0.011); label("Activated PXR degradation rate constant (h^-1)") # Kahiya 2026 Table 1 'kpxr,deg' fixed from Lochman 2025 = 0.011 h^-1
    kdegcyp3a4 <- fixed(0.044); label("CYP3A4 mRNA degradation rate constant (h^-1)") # Kahiya 2026 Table 1 'kmRNA_cyp3a4,deg' fixed from Lochman 2025 = 0.044 h^-1
    kdegcyp2c9 <- fixed(0.036); label("CYP2C9 mRNA degradation rate constant (h^-1)") # Kahiya 2026 Table 1 'kmRNA_cyp2c9,deg' fixed from Lochman 2025 = 0.036 h^-1
    kdegcyp2b6 <- fixed(0.034); label("CYP2B6 mRNA degradation rate constant (h^-1)") # Kahiya 2026 Table 1 'kmRNA_cyp2b6,deg' fixed from Lochman 2025 = 0.034 h^-1

    # --- Experimental 25-DRIF concentration (held constant in medium) ---------
    conc_25drif <- fixed(10); label("25-DRIF medium concentration, held constant (uM)") # Kahiya 2026 Methods: 25-DRIF 10 uM, medium changed every 2-3 days so assumed constant; override for concentration-response
  })

  model({
    # =========================================================================
    # Kahiya 2026 Equations (5)-(8). The PXR activation rate decays with time,
    # kpxr(t) = kpxrmax * exp(-kr * t); activated PXR drives fold-change
    # transcription of each CYP mRNA, which relaxes back to the baseline of 1
    # at its own degradation rate. 't' is time since treatment start (h).
    # =========================================================================
    kpxr <- kpxrmax * exp(-kpxrdecay * t)

    # Eq (5): activated PXR fraction
    d/dt(pxr) <- kpxr * (1 - pxr) * conc_25drif - kpxrdeg * pxr
    # Eq (6): CYP3A4 mRNA fold-change
    d/dt(cyp3a4) <- kcyp3a4 * pxr + kdegcyp3a4 * (1 - cyp3a4)
    # Eq (7): CYP2C9 mRNA fold-change
    d/dt(cyp2c9) <- kcyp2c9 * pxr + kdegcyp2c9 * (1 - cyp2c9)
    # Eq (8): CYP2B6 mRNA fold-change
    d/dt(cyp2b6) <- kcyp2b6 * pxr + kdegcyp2b6 * (1 - cyp2b6)

    # Initial conditions (Kahiya 2026 Equations (5)-(8)): no activated PXR and
    # all CYP mRNA at the vehicle-control baseline of 1.
    pxr(0) <- 0
    cyp3a4(0) <- 1
    cyp2c9(0) <- 1
    cyp2b6(0) <- 1
  })
}
