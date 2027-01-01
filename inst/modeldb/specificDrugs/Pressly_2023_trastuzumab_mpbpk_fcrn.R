Pressly_2023_trastuzumab_mpbpk_fcrn <- function() {
  description <- paste(
    "PBPK (minimal, TMDD). Model 3 of a four-model tutorial hierarchy for",
    "trastuzumab: Model 2 (plasma, vascular, endothelial, interstitial and",
    "lymph spaces, after Li et al. 2014) with FcRn-mediated recycling added",
    "in the endothelium. Antibody in the endothelium binds a constant pool of",
    "FcRn at quasi-steady state; only the FcRn-unbound fraction is cleared,",
    "and the FcRn-bound fraction is recycled, a fraction FR to the vascular",
    "space and the rest to the interstitium. Target binding, target turnover",
    "and complex internalisation are confined to plasma. Parameter values",
    "are the authors' trastuzumab set, mostly from Li et al. (2014), not",
    "fitted. Deterministic: no between-subject or residual variability.",
    "Siblings: modellib('Pressly_2023_trastuzumab_tmdd'),",
    "modellib('Pressly_2023_trastuzumab_mpbpk') and",
    "modellib('Pressly_2023_trastuzumab_mpbpk_shedding').",
    sep = " "
  )
  reference <- paste(
    "Pressly MA, Peletier LA, Zheng S, Sharma VD, Lien YTK, Wang W, Zhou H,",
    "Schmidt S. The quest for balance between capturing data and model",
    "complexity: A quantitative clinical pharmacology approach applied to",
    "monoclonal antibodies. CPT Pharmacometrics Syst Pharmacol.",
    "2023;12(5):639-652. doi:10.1002/psp4.12927.",
    "Equations 16-22 (main text) and Supplementary Material S4; parameter",
    "values Supplementary Material S2 Table S2; deposited MATLAB code Data S1",
    "(tmdd3.m, tmdd3_data_impulse.m).",
    sep = " "
  )
  vignette <- "Pressly_2023_trastuzumab_tmdd_tutorial"

  # The ODEs are written in concentrations (nM) in the source. Here the five
  # antibody states hold amounts (nmol) so that a dose is given as an amount;
  # the target and complex states keep the source's plasma concentrations (nM).
  units <- list(time = "h", dosing = "nmol", concentration = "ug/mL")

  covariateData <- list()

  paper_specific_parameters <- c("lc_fcrn_t", "lk_recycling_fcrn", "f_recycling_vascular", "sf_kup_isf")

  compartmentData <- list(
    central = list(analyte = "trastuzumab (free)", units = "nmol", specimen = "plasma", verified = TRUE),
    tissue_vasc = list(analyte = "trastuzumab (free)", units = "nmol", specimen = "plasma", verified = TRUE),
    endosome = list(
      analyte = "trastuzumab (total: free + FcRn-bound)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    tissue_isf = list(analyte = "trastuzumab (free)", units = "nmol", specimen = "tissue", verified = TRUE),
    lymph = list(analyte = "trastuzumab (free)", units = "nmol", specimen = "lymph", verified = TRUE),
    target = list(analyte = "target (free)", units = "nM", specimen = "plasma", verified = TRUE),
    complex = list(analyte = "trastuzumab-target complex", units = "nM", specimen = "plasma", verified = TRUE)
  )

  dosing <- "central"

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "HER2-positive metastatic breast cancer (comparison data); the model itself is a parameterised tutorial, not a fit",
    dose_range = "1, 2, 4 and 8 mg/kg single 90-min i.v. infusion (Tokuda 1999 comparison data); 650 nM i.v. bolus in the didactic simulations",
    weight_median = "70 kg (reference body weight used by the authors to convert mg/kg doses)",
    notes = paste(
      "TUTORIAL model. Parameter values are the authors' trastuzumab set",
      "(Supplementary Table S2, mostly from Li et al. 2014 CPT PSP), shared",
      "by all four models; nothing was estimated. The authors overlaid the",
      "simulations on mean concentrations digitised from Tokuda et al.",
      "1999 (18 Japanese patients with HER2-overexpressing metastatic",
      "breast cancer, single 1-8 mg/kg 90-min i.v. infusions). Figure 9f",
      "shows an adjusted variant with krc = 1.7 1/h. There is no",
      "inter-individual variability and no residual error; propSd is fixed(0)."
    )
  )

  ini({
    lvc <- fixed(log(3)); label("Plasma volume Vp (L)") # Table S2 'Vp' = 3 L
    lv_tissue_vasc <- fixed(log(1.61)); label("Vascular-space volume Vv (L)") # Table S2 'Vv' = 1.61 L
    lv_endosome <- fixed(log(0.08)); label("Endothelial-space volume Ve (L)") # Table S2 'Ve' = 0.08 L
    lv_tissue_isf <- fixed(log(11.2)); label("Interstitial-space volume Vi (L)") # Table S2 'Vi' = 11.2 L
    lv_lymph <- fixed(log(0.2702)); label("Lymph volume Vs (L)") # Table S2 'Vs' = 0.2702 L
    lqc <- fixed(log(300)); label("Cardiac output Q (L/h)") # Table S2 'Q' = 300 L/h
    lq_lymph <- fixed(log(0.119)); label("Lymph flow S (L/h)") # Table S2 'S' = 0.119 L/h
    reflection_vascular <- fixed(0.9); label("Vascular reflection coefficient sigma_v (unitless)") # Table S2 'sigma_v' = 0.9
    reflection_lymph <- fixed(0.2); label("Interstitial (lymphatic) reflection coefficient sigma_i (unitless)") # Table S2 'sigma_i' = 0.2
    lkup <- fixed(log(0.0298)); label("Endothelial uptake rate constant from the vascular space kup (1/h)") # Table S2 'kup' = 0.0298 1/h
    sf_kup_isf <- fixed(1); label("Multiplier on kup for uptake from the interstitial space delta (unitless)") # Table S2 'delta' = 1
    lclint <- fixed(log(0.01751)); label("Clearance of FcRn-unbound antibody from the endothelial space CLint (L/h)") # Table S2 'CLint' = 0.01751 L/h
    kel <- fixed(0); label("First-order elimination rate constant of free antibody from plasma kel,p (1/h)") # Table S2 'kel,p' = 0; tmdd3.m 'k10=0'

    lc_fcrn_t <- fixed(log(40000)); label("Total FcRn concentration in the endothelial space R_FcRn (nM)") # Table S2 'FcRn' = 40000 nM
    lkon_fcrn <- fixed(log(1)); label("Association rate constant of antibody and FcRn kon,F (1/(nM*h))") # Table S2 'kon,F' = 1
    lkoff_fcrn <- fixed(log(774)); label("Dissociation rate constant of the antibody-FcRn complex koff,F (1/h)") # Table S2 'koff,F' = 774
    f_recycling_vascular <- fixed(0.715); label("Fraction of recycled FcRn-bound antibody returned to the vascular space FR (unitless)") # Table S2 'FR' = 0.715 (Simcyp V21)
    lk_recycling_fcrn <- fixed(log(16.7)); label("Recycling rate constant of FcRn-bound antibody krc (1/h)") # Table S2 'krc' = 16.7 1/h (Simcyp V21)

    lkon <- fixed(log(2.52)); label("Association rate constant of antibody and target kon,p (1/(nM*h))") # Table S2 'kon,p' = 2.52
    lkoff <- fixed(log(1.26)); label("Dissociation rate constant of the antibody-target complex koff,p (1/h)") # Table S2 'koff,p' = 1.26
    lksyn <- fixed(log(0.83)); label("Zero-order synthesis rate of plasma target ksyn,p (nM/h)") # Table S2 'ksyn,p' = 0.83
    lkdeg <- fixed(log(0.1)); label("First-order degradation rate constant of free target kdeg,p (1/h)") # Table S2 'kdeg,p' = 0.1
    lkint <- fixed(log(0.01)); label("Internalisation rate constant of the antibody-target complex kint,p (1/h)") # Table S2 'kint,p' = 0.01

    mw <- fixed(145532); label("Molecular weight of trastuzumab (g/mol)") # Table S2 'MW' = 145,532 Da

    # The source is a deterministic simulation with no residual error;
    # fixed(0) keeps the model simulable without inventing a value.
    propSd <- fixed(0); label("Proportional residual error; zero - none in the source (fraction)")
  })

  model({
    vc <- exp(lvc)
    v_tissue_vasc <- exp(lv_tissue_vasc)
    v_endosome <- exp(lv_endosome)
    v_tissue_isf <- exp(lv_tissue_isf)
    v_lymph <- exp(lv_lymph)
    qc <- exp(lqc)
    q_lymph <- exp(lq_lymph)
    kup <- exp(lkup)
    clint <- exp(lclint)
    kon <- exp(lkon)
    koff <- exp(lkoff)
    ksyn <- exp(lksyn)
    kdeg <- exp(lkdeg)
    kint <- exp(lkint)
    c_fcrn_t <- exp(lc_fcrn_t)
    kd_fcrn <- exp(lkoff_fcrn) / exp(lkon_fcrn) # KD,F = koff,F / kon,F
    k_recycling_fcrn <- exp(lk_recycling_fcrn)

    # Equations 5 and 22: target at its antibody-free baseline at time zero.
    target(0) <- ksyn / kdeg

    lig_p <- central / vc # Lp (nM)
    lig_v <- tissue_vasc / v_tissue_vasc # Lv (nM)
    lig_e <- endosome / v_endosome # Le (nM)
    lig_i <- tissue_isf / v_tissue_isf # Li (nM)
    lig_s <- lymph / v_lymph # Ls (nM)

    # Equation 18 (QSS FcRn binding): FcRn-bound antibody in the endothelium,
    # (1 - fu) * Le, as the smaller root of the binding quadratic.
    sum_fcrn <- lig_e + c_fcrn_t + kd_fcrn
    lig_e_bound <- 0.5 * (sum_fcrn - sqrt(sum_fcrn^2 - 4 * lig_e * c_fcrn_t))
    lig_e_unbound <- lig_e - lig_e_bound # fu * Le

    # Equations 16, 17, 19, 20 and 21, each antibody equation multiplied
    # through by its volume. Equation 20 prints '(1 - sigma_v) L * Lv'; the
    # lymph flow S is meant, as in Equations 10 and 28.
    d/dt(central) <- (qc - q_lymph) * lig_v + q_lymph * lig_s - qc * lig_p +
      vc * (-kon * lig_p * target + koff * complex - kel * lig_p)
    d/dt(target) <- ksyn - kdeg * target - kon * lig_p * target + koff * complex
    d/dt(complex) <- kon * lig_p * target - (koff + kint) * complex
    d/dt(tissue_vasc) <- qc * lig_p - (qc - q_lymph) * lig_v - (1 - reflection_vascular) * q_lymph * lig_v -
      kup * tissue_vasc + f_recycling_vascular * k_recycling_fcrn * lig_e_bound * v_endosome
    d/dt(endosome) <- kup * tissue_vasc + sf_kup_isf * kup * tissue_isf - clint * lig_e_unbound -
      k_recycling_fcrn * lig_e_bound * v_endosome
    d/dt(tissue_isf) <- -sf_kup_isf * kup * tissue_isf + (1 - reflection_vascular) * q_lymph * lig_v -
      (1 - reflection_lymph) * q_lymph * lig_i + (1 - f_recycling_vascular) * k_recycling_fcrn * lig_e_bound * v_endosome
    d/dt(lymph) <- (1 - reflection_lymph) * q_lymph * lig_i - q_lymph * lig_s

    # Free trastuzumab in plasma: nM * g/mol = ng/L, / 1e6 = ug/mL.
    Cc <- lig_p * mw / 1e6
    Cc ~ prop(propSd)
  })
}
