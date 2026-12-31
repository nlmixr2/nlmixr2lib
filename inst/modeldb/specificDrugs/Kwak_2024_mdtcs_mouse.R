Kwak_2024_mdtcs_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). QSP / mechanistic kinetic model of the plasma PK of MDTCS, a",
    "recombinant fragment of human ADAMTS13 (metalloprotease, disintegrin, thrombospondin-1,",
    "cysteine-rich and spacer domains), after a single IV dose to C57BL/6 mice. Four",
    "compartments (plasma, a lumped endosomal space, interstitial fluid and lymph): MDTCS is",
    "taken up into the endosome from plasma and from interstitial fluid at the same rate",
    "constant kup, leaves the endosome either by recycling (krec) -- a fraction fr_recycle to",
    "plasma and the rest to interstitial fluid -- or by transfer to the lysosome (kdeg), moves",
    "directly from plasma to interstitial fluid (k_central_isf), and returns to plasma through",
    "the lymph flow. Volumes, lymph flow and the two endosomal rate constants are fixed at",
    "literature values for a mouse; kup, k_central_isf and fr_recycle are the rank-1 CGNM",
    "estimates. Amounts in nmol per mouse; concentrations in nM. Sibling Fc-fusion model:",
    "modellib('Kwak_2024_mdtcsFc_mouse')."
  )
  reference <- paste(
    "Kwak H, Kim M-S, Kim S, Kim J, Aoki Y, Chung S-J, Nam H-J, Lee W. Kinetic modeling of the plasma",
    "pharmacokinetic profiles of ADAMTS13 fragment and its Fc-fusion counterpart in mice.",
    "Front Pharmacol. 2024;15:1352842. doi:10.3389/fphar.2024.1352842.",
    "Equations: Supplementary Method; fixed parameters: Table 1; estimates: Table 3 (rank 1)."
  )
  vignette <- "Kwak_2024_adamts13_mdtcs"
  units <- list(time = "h", dosing = "nmol", concentration = "nM")
  dosing <- "central"

  paper_specific_parameters <- c("lk_recycling_fcrn", "f_recycling_vascular")

  compartmentData <- list(
    central = list(analyte = "MDTCS", units = "nmol", specimen = "plasma", verified = TRUE),
    endosome = list(analyte = "MDTCS", units = "nmol", specimen = "endosome", verified = TRUE),
    isf = list(analyte = "MDTCS", units = "nmol", specimen = "tissue", verified = TRUE),
    lymph = list(analyte = "MDTCS", units = "nmol", specimen = "lymph", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "mouse (C57BL/6)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "7 weeks",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    disease_state = "Healthy mice",
    dose_range = "Single IV dose of 160 or 320 IU/kg (0.39 or 0.78 nmol/kg; specific activity 410.4 IU/nmol)",
    regions = "Republic of Korea",
    notes = paste(
      "Mice of either sex; destructive sampling by cardiac puncture, n = 3-4 per time",
      "point at 0.083-168 h. The model was fitted to the mean concentration at each time",
      "(naive pooled) by the Cluster Gauss-Newton method, minimising the sum of squared",
      "log10 residuals, so it has no between-animal variability. The paper does not report",
      "the mouse body weight; the fixed volumes and lymph flow are those of a mouse in",
      "Zhao et al. (2015), and a 25 g mouse reproduces the paper's model-predicted AUC0-24h."
    )
  )

  ini({
    # Fixed system parameters (Table 1, 'Fixed parameter' block). Volumes and lymph
    # flow are per mouse as printed (mL and mL/h); model() converts them to L.
    lvc <- fixed(log(0.85)); label("Plasma volume V1 (mL)") # Table 1 V1 = 0.85 mL (Zhao 2015)
    lvendosome <- fixed(log(0.1)); label("Endosomal volume V2 (mL)") # Table 1 V2 = 0.1 mL (Garg and Balthasar 2007)
    lvisf <- fixed(log(4.35)); label("Interstitial fluid volume V3 (mL)") # Table 1 V3 = 4.35 mL (Zhao 2015)
    lv_lymph <- fixed(log(1.6)); label("Lymph volume V4 (mL)") # Table 1 V4 = 1.6 mL (Zhao 2015)
    lq_lymph <- fixed(log(0.12)); label("Lymph flow L (mL/h)") # Table 1 L = 0.12 mL/h (Zhao 2015)
    lk_recycling_fcrn <- fixed(log(5.1975)); label("Endosomal recycling rate constant krc (1/h)") # Table 1 krc = 5.1975 1/h (Yuan 2018)
    lkdeg <- fixed(log(0.5396)); label("Endosome-to-lysosome transfer rate constant ke (1/h)") # Table 1 ke = 0.5396 1/h (Yuan 2018)

    # Protein-dependent parameters: rank-1 (lowest SSR) accepted CGNM set.
    lkup <- log(4.012); label("Uptake rate constant into the endosome from plasma and ISF kup,MDTCS (1/h)") # Table 3 MDTCS kup rank 1 = 4.012 1/h
    lk_central_isf <- log(2.126e-9); label("Plasma-to-ISF transfer rate constant kpi,MDTCS (1/h)") # Table 3 MDTCS kpi rank 1 = 2.126e-9 1/h
    f_recycling_vascular <- 0.3061; label("Fraction of endosomal recycling returned to plasma FR,MDTCS (fraction)") # Table 3 MDTCS FR rank 1 = 0.3061

    # The fit minimised the sum of squared log10 residuals of mean concentrations;
    # no residual variance is reported.
    expSd <- fixed(0); label("Log-scale residual error; not reported (unitless)") # Methods 'Parameter optimization by the CGNM': SSR on log10 scale, no SD reported
  })

  model({
    # mL -> L so that nmol / L gives nM
    vc <- exp(lvc) / 1000
    vendosome <- exp(lvendosome) / 1000
    visf <- exp(lvisf) / 1000
    v_lymph <- exp(lv_lymph) / 1000
    q_lymph <- exp(lq_lymph) / 1000
    k_recycling_fcrn <- exp(lk_recycling_fcrn)
    kdeg <- exp(lkdeg)
    kup <- exp(lkup)
    k_central_isf <- exp(lk_central_isf)

    # Supplementary Method [MDTCS] equations, written in amounts (C x V). The
    # printed dC3/dt has kup,MDTCS x V1 x C1 as the plasma-to-ISF inflow; dC1/dt
    # removes plasma drug at (kup + kpi) and dC2/dt already receives the kup part,
    # so the ISF inflow is kpi x V1 x C1, as printed for MDTCS-Fc.
    d/dt(central) <- f_recycling_vascular * k_recycling_fcrn * endosome + q_lymph * lymph / v_lymph -
      (kup + k_central_isf) * central
    d/dt(endosome) <- kup * central + kup * isf - f_recycling_vascular * k_recycling_fcrn * endosome -
      (1 - f_recycling_vascular) * k_recycling_fcrn * endosome - kdeg * endosome
    d/dt(isf) <- k_central_isf * central + (1 - f_recycling_vascular) * k_recycling_fcrn * endosome -
      kup * isf - q_lymph * isf / visf
    d/dt(lymph) <- q_lymph * isf / visf - q_lymph * lymph / v_lymph

    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
