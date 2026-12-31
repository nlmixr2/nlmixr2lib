Kwak_2024_mdtcsFc_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). QSP / mechanistic kinetic model of the plasma PK of MDTCS-Fc, the",
    "Fc-fusion protein of the recombinant ADAMTS13 fragment MDTCS, after a single IV dose to",
    "C57BL/6 mice. Plasma, lumped endosomal space, interstitial fluid and lymph as in the",
    "MDTCS model, plus FcRn binding in the endosome: free MDTCS-Fc taken up into the endosome",
    "(kup, from plasma and interstitial fluid) binds free FcRn (kon_fcrn; koff_fcrn = KD x",
    "kon_fcrn, with KD measured in vitro at pH 6.0) or moves to the lysosome (kdeg); the",
    "MDTCS-Fc-FcRn complex is recycled (krec), a fraction fr_recycle to plasma and the rest",
    "to interstitial fluid. Free FcRn is a state that starts at 40 uM and changes only by",
    "binding and dissociation. Volumes, lymph flow, krec, kdeg, KD and total FcRn are fixed;",
    "kup, k_central_isf, kon_fcrn and fr_recycle are the rank-1 CGNM estimates. Amounts in",
    "nmol per mouse; concentrations in nM. Sibling unfused model:",
    "modellib('Kwak_2024_mdtcs_mouse')."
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
  # Free endosomal FcRn is an ODE state here because the complex leaves the
  # endosome by recycling without returning its FcRn to the free pool, so free
  # FcRn is not total minus bound.
  paper_specific_compartments <- c("fcrn")
  paper_specific_parameters <- c("lc_fcrn_t", "lk_recycling_fcrn", "f_recycling_vascular")

  compartmentData <- list(
    central = list(analyte = "MDTCS-Fc", units = "nmol", specimen = "plasma", verified = TRUE),
    complex_fcrn = list(analyte = "MDTCS-Fc-FcRn complex", units = "nmol", specimen = "endosome", verified = TRUE),
    endosome = list(analyte = "MDTCS-Fc (free)", units = "nmol", specimen = "endosome", verified = TRUE),
    isf = list(analyte = "MDTCS-Fc", units = "nmol", specimen = "tissue", verified = TRUE),
    lymph = list(analyte = "MDTCS-Fc", units = "nmol", specimen = "lymph", verified = TRUE),
    fcrn = list(analyte = "FcRn (free)", units = "nmol", specimen = "endosome", verified = TRUE)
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
    dose_range = "Single IV dose of 160 or 320 IU/kg (0.0394 or 0.0788 nmol/kg; specific activity 4054.4 IU/nmol)",
    regions = "Republic of Korea",
    notes = paste(
      "Mice of either sex; destructive sampling by cardiac puncture, n = 3-4 per time",
      "point at 0.083-168 h. The model was fitted to the mean concentration at each time",
      "(naive pooled) by the Cluster Gauss-Newton method, minimising the sum of squared",
      "log10 residuals, so it has no between-animal variability. The paper does not report",
      "the mouse body weight; the fixed volumes and lymph flow are those of a mouse in",
      "Zhao et al. (2015)."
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
    lkd_fcrn <- fixed(log(0.144)); label("MDTCS-Fc-mouse FcRn equilibrium dissociation constant KD at pH 6.0 (nM)") # Table 1 KD = 0.144 nM (measured by BLI); Results 0.144 +/- 0.022 nM
    lc_fcrn_t <- fixed(log(40000)); label("Total endosomal FcRn concentration, initial free FcRn (nM)") # Table 1 FcRn_total = 40 uM (Ferl 2005)

    # Protein-dependent parameters: rank-1 (lowest SSR) accepted CGNM set.
    lkup <- log(0.5296); label("Uptake rate constant into the endosome from plasma and ISF kup,MDTCS-Fc (1/h)") # Table 3 MDTCS-Fc kup rank 1 = 0.5296 1/h
    lk_central_isf <- log(1.191); label("Plasma-to-ISF transfer rate constant kpi,MDTCS-Fc (1/h)") # Table 3 MDTCS-Fc kpi rank 1 = 1.191 1/h
    lkon_fcrn <- log(6.729e-5); label("MDTCS-Fc-FcRn association rate constant kon in vivo (1/nM/h)") # Table 3 MDTCS-Fc kon rank 1 = 6.729e-5 1/nM/h
    f_recycling_vascular <- 0.8497; label("Fraction of complex recycling returned to plasma FR,complex (fraction)") # Table 3 MDTCS-Fc FRcomplex rank 1 = 0.8497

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
    kon_fcrn <- exp(lkon_fcrn)
    # Table 3 footnote a: koff = KD x kon (9.690e-6 1/h at rank 1)
    koff_fcrn <- exp(lkd_fcrn) * kon_fcrn

    # Free FcRn amount at time zero: 40 uM in the 0.1 mL endosome
    fcrn(0) <- exp(lc_fcrn_t) * vendosome

    # Supplementary Method [MDTCS-Fc] equations, written in amounts (C x V2 for
    # the endosomal species); kon x V2 x C2 x FcRn_free = kon x endosome x fcrn / V2.
    binding <- kon_fcrn * endosome * fcrn / vendosome
    d/dt(central) <- f_recycling_vascular * k_recycling_fcrn * complex_fcrn + q_lymph * lymph / v_lymph -
      (kup + k_central_isf) * central
    d/dt(complex_fcrn) <- binding - f_recycling_vascular * k_recycling_fcrn * complex_fcrn -
      (1 - f_recycling_vascular) * k_recycling_fcrn * complex_fcrn - koff_fcrn * complex_fcrn
    d/dt(endosome) <- kup * central + kup * isf + koff_fcrn * complex_fcrn - binding -
      kdeg * endosome
    d/dt(isf) <- (1 - f_recycling_vascular) * k_recycling_fcrn * complex_fcrn + k_central_isf * central -
      kup * isf - q_lymph * isf / visf
    d/dt(lymph) <- q_lymph * isf / visf - q_lymph * lymph / v_lymph
    d/dt(fcrn) <- koff_fcrn * complex_fcrn - binding

    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
