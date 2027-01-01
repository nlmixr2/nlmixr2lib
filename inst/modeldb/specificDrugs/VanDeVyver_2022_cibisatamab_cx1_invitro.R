VanDeVyver_2022_cibisatamab_cx1_invitro <- function() {
  description <- "In vitro (CX1 CEA-low colon-carcinoma cells co-cultured with human PBMCs at E:T 10:1). Delayed tumor-kill PK/PD model of the CEA x CD3 T-cell bispecific cibisatamab (CEA-TCB, RO6958688): a static drug concentration drives a sigmoidal Emax killing rate that is passed through three transit compartments (signal-transduction delay, transit time tau) before acting on a logistically growing tumor-cell pool (carrying capacity K). Fit in Monolix 2019R2 (Van De Vyver 2022 Eqs 4-8, Supplemental Table S1, Figure S4)."
  reference <- paste(
    "Van De Vyver A, Eigenmann M, Ovacik M, Pohl C, Herter S, Weinzierl T,",
    "Fauti T, Klein C, Lehmann S, Walz AC, Bacac M, Schumacher F.",
    "A Novel Approach for Quantifying the Pharmacological Activity of T-Cell",
    "Engagers Utilizing In Vitro Time Course Experiments and Streamlined Data",
    "Analysis. AAPS J. 2022;24(1):7. doi:10.1208/s12248-021-00637-2",
    sep = " "
  )
  vignette <- "VanDeVyver_2022_cibisatamab_ceacam5tcb"
  # Time is hours. The drug concentration is a static (time-invariant) covariate
  # CONC_CIBISATAMAB_NM (nM), converted to pM inside model() so that lec50 keeps
  # Table S1's exact pM value. Cell states hold tumor-cell concentration
  # (cells/uL); the three effect compartments carry the delayed killing-rate
  # signal (1/h).
  units <- list(time = "h", concentration = "cells/uL")

  covariateData <- list(
    CONC_CIBISATAMAB_NM = list(
      description = "Static in-vitro cibisatamab concentration applied to the co-culture",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-invariant applied drug concentration. Converted to pM inside model()",
        "(* 1000) because Table S1 reports EC50 in pM. Tested levels (Methods, p. 3):",
        "0, 6, 32, 160, 800, 4000, 20000 and 100000 pM = 0, 0.006, 0.032, 0.16, 0.8,",
        "4, 20 and 100 nM. Set to 0 for the drug-free control well, where the tumor",
        "pool grows logistically to K with no killing."
      ),
      source_name = "TCB"
    )
  )

  compartmentData <- list(
    effect1 = list(
      analyte = "delayed cibisatamab killing-rate signal, transit stage 1",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect2 = list(
      analyte = "delayed cibisatamab killing-rate signal, transit stage 2",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect3 = list(
      analyte = "delayed cibisatamab killing-rate signal, transit stage 3",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor = list(
      analyte = "CEA+ CX1 tumor cells",
      units = "cells/uL",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (CX1 CEA-low colon-carcinoma cell line co-cultured with human PBMCs)",
    n_subjects = NA_integer_,
    n_studies = 1,
    disease_state = "CEA-expressing tumor cell line (CX1, low CEA copy number 2000-11000 per cell)",
    dose_range = "Cibisatamab 0, 6, 32, 160, 800, 4000, 20000 and 100000 pM (0 to 100 nM)",
    notes = paste(
      "T-cell-dependent cellular cytotoxicity (TDCC) assay: 30000 target cells per",
      "well in 200 uL at an effector-to-target ratio of 10:1 with human PBMCs",
      "(Methods, p. 3, and Table S2). Tumor cell counts measured by FACS at 24, 48,",
      "72, 96 and 168 h. Delayed tumor-kill model fit in Monolix 2019R2 with a",
      "combined error model; the standard errors of the random effects were fixed to",
      "10% (Methods, p. 4). Table S1 reports the fixed-effect estimates with %RSE."
    )
  )

  ini({
    # Structural parameters (Supplemental Table S1, row 'Cibi CX1 (low-low)';
    # all fixed effects, no distributional parameters reported, so all fixed()).
    lec50 <- fixed(log(2400))
    label("Killing-rate EC50 (pM)") # Table S1 Cibi CX1: EC50 = 2400 pM (RSE 64.7%)
    lkkill <- fixed(log(0.0895))
    label("Maximum killing rate kmax (1/h)") # Table S1 Cibi CX1: kmax = 0.0895 1/h (RSE 13.2%)
    lmtt_effect <- fixed(log(15))
    label("Transit time of the killing-signal delay tau (h)") # Table S1 Cibi CX1: tau = 15 h (RSE 13.2%)
    lkgrow <- fixed(log(0.128))
    label("Logistic tumor growth rate kg (1/h)") # Table S1 Cibi CX1: kg = 0.128 1/h (RSE 3.9%)
    ltsmax <- fixed(log(295))
    label("Tumor carrying capacity K (cells/uL)") # Table S1 Cibi CX1: K = 295 cells/uL (RSE 6.1%)

    # Initial tumor-cell concentration Tumor(0): not reported in Eq. 8, Methods,
    # or Table S1. Back-derived by the maintainers from the paper's own
    # supplement (MOESM2 FACS tumor-cell counts at 24/48/72/168 h) and Figure
    # S4, fitting only Tumor(0) with the Table S1 parameters fixed (least
    # squares on the cell-count scale). See the vignette Assumptions section.
    lrbase <- fixed(log(1.03))
    label("Initial tumor-cell concentration Tumor(0) (cells/uL)") # maintainer-derived from MOESM2 + Figure S4 (not printed)
  })

  model({
    ec50 <- exp(lec50)
    kmax <- exp(lkkill)
    mtt_effect <- exp(lmtt_effect)
    kgrow <- exp(lkgrow)
    tsmax <- exp(ltsmax)
    rbase <- exp(lrbase)

    # Static applied drug concentration, nM -> pM (Table S1 EC50 is in pM).
    conc <- CONC_CIBISATAMAB_NM * 1000

    # Eq. 4: sigmoidal killing rate driven by the actual drug concentration.
    kel <- kmax * conc / (ec50 + conc)

    # Eqs. 5-7: three transit compartments give the delayed drug effect;
    # k1(0) = k2(0) = k3(0) = 0 (Methods, p. 4).
    d/dt(effect1) <- (kel - effect1) / mtt_effect
    d/dt(effect2) <- (effect1 - effect2) / mtt_effect
    d/dt(effect3) <- (effect2 - effect3) / mtt_effect

    # Eq. 8: logistic tumor growth minus delayed killing. The printed Eq. 8
    # drops the '* Tumor' factor on the growth term; the Table S1 units (kg in
    # 1/h) and Figure S4 (S-shaped growth, drug-free plateau at K and treated
    # plateaus at K * (1 - k3/kg), e.g. 295 * (1 - 0.0895/0.128) = 88.7 against
    # the figure's ~90) confirm standard logistic growth kg * Tumor * (1 - Tumor/K).
    d/dt(tumor) <- kgrow * (1 - tumor / tsmax) * tumor - effect3 * tumor
    tumor(0) <- rbase
  })
}
