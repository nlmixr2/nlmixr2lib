Zheng_2020_CNTO5048_mouse_mpbpk <- function() {
  description <- "Preclinical (mouse, CD45RB-high T-cell transfer colitis). mPBPK. Minimal PBPK model with quasi-equilibrium TMDD in serum and in a two-segment colon interstitium for CNTO 5048, an anti-murine TNF surrogate mAb of golimumab, and its soluble TNF target in IBD and non-IBD SCID mice (Zheng 2020 mPBPK/TE model)"
  reference <- "Zheng S, Niu J, Geist B, Fink D, Xu Z, Zhou H, Wang W. A minimal physiologically based pharmacokinetic model to characterize colon TNF suppression and treatment effects of an anti-TNF monoclonal antibody in a mouse inflammatory bowel disease model. mAbs. 2020;12(1):1813962. doi:10.1080/19420862.2020.1813962"
  vignette <- "Zheng_2020_CNTO5048_mouse_mpbpk"
  units <- list(
    time = "h",
    dosing = "pmol (convert mg via dose_pmol = dose_mg * 1e9 / 150000; 150 kDa IgG)",
    concentration = "nM"
  )
  dosing <- c("depot", "plasma")

  # The two colon interstitial-fluid segments and their total-TNF pools are
  # paper-anatomical states of this model (Zheng 2020 Figure 3(b)-(d)). They
  # are deliberately not the luminal GI-transit `colon` compartment.
  paper_specific_compartments <- c(
    "colon1",
    "colon2",
    "target_colon1_total",
    "target_colon2_total"
  )

  compartmentData <- list(
    depot = list(analyte = "CNTO 5048", units = "pmol", specimen = "administration site", verified = TRUE),
    plasma = list(analyte = "CNTO 5048 (total)", units = "pmol", specimen = "serum", verified = TRUE),
    tight = list(analyte = "CNTO 5048", units = "pmol", specimen = "tissue", verified = TRUE),
    leaky = list(analyte = "CNTO 5048", units = "pmol", specimen = "tissue", verified = TRUE),
    lymph = list(analyte = "CNTO 5048", units = "pmol", specimen = "lymph", verified = TRUE),
    colon1 = list(analyte = "CNTO 5048 (total)", units = "pmol", specimen = "tissue", verified = TRUE),
    colon2 = list(analyte = "CNTO 5048 (total)", units = "pmol", specimen = "tissue", verified = TRUE),
    target_total = list(
      analyte = "TNF (total: free + CNTO 5048-bound)",
      units = "nM",
      specimen = "serum",
      verified = TRUE
    ),
    target_colon1_total = list(
      analyte = "TNF (total: free + CNTO 5048-bound)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    target_colon2_total = list(
      analyte = "TNF (total: free + CNTO 5048-bound)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    DIS_TCT_COLITIS = list(
      description = "T-cell-transfer colitis (mouse IBD model) indicator: 1 = IBD mouse, 0 = non-IBD control mouse",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-IBD SCID control mouse that did not receive the CD45RB-high T-cell transfer)",
      notes = paste(
        "Zheng 2020 Table 2 estimates Vmax, sigma_colon and CL_colon separately for non-IBD and",
        "IBD mice, and fixes V_colon and L_colon at separate physiological values for each (eq. 6",
        "and 7). The leaky-tissue ISF volume and lymph flow are reduced by the colon values, so",
        "they also switch with disease status. Soluble TNF was below the assay limit in every",
        "non-IBD mouse, and TMDD was evaluated only in IBD mice ('TMDD was only evaluated for the",
        "IBD animals', Discussion); the model therefore sets the serum and colon TNF baselines to",
        "zero when DIS_TCT_COLITIS = 0, which makes every binding term vanish."
      ),
      source_name = "IBD vs non-IBD group (Table 1)"
    )
  )

  population <- list(
    species = "mouse (female SCID, Fox Chase C.B-17)",
    n_subjects = 144L,
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = "about 20 g (mean body weight used by the authors for per-kg conversions; Discussion)",
    sex_female_pct = 100,
    race_ethnicity = NA_character_,
    disease_state = paste(
      "114 SCID mice given an intraperitoneal injection of CD45RB-high T cells from female Balb/C",
      "donors on study day 0 to induce colitis ('IBD mice', Groups 2-6) and 30 non-IBD SCID controls",
      "(Group 1) that did not receive the T-cell transfer."
    ),
    dose_range = paste(
      "First dose on study day 21 (model time 0). Group 1 (non-IBD) and Group 3: single 10 mg/kg IV;",
      "Group 4: 10 mg/kg IV + 9 x 0.3 mg/kg IP every 3 days (study days 24-48); Group 5: 1.4 mg/kg IV +",
      "9 x 1.4 mg/kg IP Q3D; Group 6: 0.3 mg/kg IV + 9 x 0.3 mg/kg IP Q3D; Group 2: isotype control",
      "CNTO 1322 10 mg/kg IV + 9 x 0.3 mg/kg IP Q3D (Table 1)."
    ),
    regions = "Bolder BioPATH, Boulder, CO, USA",
    notes = paste(
      "Sparse destructive sampling (serum by retro-orbital or cardiac puncture, colon homogenate at",
      "necropsy). Naive-pooled fit in Monolix 2019R1 with the omega matrix fixed to zero, so the model",
      "has no between-animal variability. Serum CNTO 5048 had a proportional residual error and the",
      "colon CNTO 5048, serum TNF and colon TNF outputs additive residual errors, but the paper does not",
      "report their magnitudes."
    )
  )

  paper_specific_parameters <- c("ratio_isf", "ratio_serum", "lr0_colon")

  ini({
    # ---- Physiological constants (Table 2, footnote a: from Cao 2013, Chen 2018, Shah 2012) ----
    lvc <- fixed(log(0.85)); label("Serum volume Vs (mL)") # Table 2: Vs = 0.85 mL (fixed)
    lvisf <- fixed(log(4.35)); label("Total interstitial fluid volume ISF (mL)") # Table 2: ISF = 4.35 mL (fixed)
    lv_lymph <- fixed(log(1.60)); label("Lymph volume Vlymph (mL)") # Table 2: Vlymph = 1.60 mL (fixed)
    lq_lymph <- fixed(log(0.12)); label("Total lymph flow rate L (mL/h)") # Table 2: L = 0.12 mL/hr (fixed)
    reflection_lymph <- fixed(0.20); label("Lymphatic capillary reflection coefficient sigma_L (unitless)") # Table 2: sigma_L = 0.20 (fixed)
    f_isf_available <- fixed(0.8); label("Available fraction of ISF for IgG distribution Kp (unitless)") # Methods Step I text: Kp = .8

    # ---- Serum mAb elimination and distribution (Table 2) ----
    lvmax_healthy <- log(3.39); label("Serum mAb elimination capacity Vmax, non-IBD mice (pmol/h)") # Table 2: Vmax,nonIBD = 3.39 pmol/hr (RSE 13.5%)
    lvmax_ibd <- log(4.53); label("Serum mAb elimination capacity Vmax, IBD mice (pmol/h)") # Table 2: Vmax,IBD = 4.53 pmol/hr (RSE 43.7%)
    lkm <- log(221); label("Apparent affinity for mAb elimination Km (nM)") # Table 2: Km = 221 nM (RSE 18.9%)
    reflection_vascular_tight <- 0.955; label("Vascular reflection coefficient for tight tissues (unitless)") # Table 2: sigma_tight = 0.955 (RSE 1.37%)
    reflection_vascular_leaky <- 0.201; label("Vascular reflection coefficient for leaky tissues (unitless)") # Table 2: sigma_leaky = 0.201 (RSE 21.5%)
    lka <- log(0.104); label("First-order intraperitoneal absorption rate constant ka (1/h)") # Table 2: ka = 0.104 hr-1 (RSE 71.8%)

    # ---- Colon distribution (Table 2; eq. 6-7 for the fixed physiological values) ----
    reflection_vascular_colon_healthy <- 0.978; label("Reflection coefficient for colon, non-IBD mice (unitless)") # Table 2: sigma_colon,nonIBD = 0.978 (RSE 1.57%)
    reflection_vascular_colon_ibd <- 0.391; label("Reflection coefficient for colon, IBD mice (unitless)") # Table 2: sigma_colon,IBD = 0.391 (RSE 16.9%)
    lcl_colon_healthy <- log(0.000106); label("Clearance of mAb from colon ISF, non-IBD mice (mL/h)") # Table 2: CL_colon,nonIBD = 0.000106 mL/hr (RSE 59.6%)
    lcl_colon_ibd <- log(0.00217); label("Clearance of mAb from colon ISF, IBD mice (mL/h)") # Table 2: CL_colon,IBD = 0.00217 mL/hr (RSE 20.1%)
    lv_colon_interstitial_healthy <- fixed(log(0.026)); label("Colon ISF volume, non-IBD mice (mL)") # Table 2 / eq. 6: V_colon,nonIBD = 0.026 mL (fixed)
    lv_colon_interstitial_ibd <- fixed(log(0.039)); label("Colon ISF volume, IBD mice (mL)") # Table 2 / eq. 6: V_colon,IBD = 0.039 mL (fixed)
    lq_lymph_colon_healthy <- fixed(log(0.00137)); label("Colon lymph flow rate, non-IBD mice (mL/h)") # Table 2 / eq. 7: L_colon,nonIBD = 0.00137 mL/hr (fixed)
    lq_lymph_colon_ibd <- fixed(log(0.00205)); label("Colon lymph flow rate, IBD mice (mL/h)") # Table 2 / eq. 7: L_colon,IBD = 0.00205 mL/hr (fixed)
    ratio_isf <- fixed(0.175); label("Colon ISF volume per total colon tissue weight (mL/g)") # Methods Step II: ISF-to-tissue ratio in mouse large intestine = 17.5% (Shah 2012)
    ratio_serum <- fixed(0.0159); label("Residual serum volume per total colon tissue weight (mL/g)") # Methods Step II: residual serum-to-tissue ratio = 1.59% (Shah 2012)

    # ---- Serum TNF target engagement (Table 2; eq. 16-21) ----
    lkdeg <- log(12.8); label("Degradation rate constant of free TNF in serum kdeg (1/h)") # Table 2: kdeg = 12.8 hr-1 (RSE 17.9%)
    lkint <- log(0.866); label("Elimination rate constant of CNTO 5048-TNF complex in serum kint (1/h)") # Table 2: kint = 0.866 hr-1 (RSE 0.554%)
    lrbase_target <- fixed(log(0.00222)); label("Baseline TNF concentration in serum of IBD mice R0 (nM)") # Table 2: R0 = 2.22 pM (fixed) = 0.00222 nM
    lkss <- log(1.88); label("Quasi-equilibrium binding constant of CNTO 5048 and TNF in serum Kss (nM)") # Table 2: Kss = 1.88 nM (RSE 34.1%)

    # ---- Colon TNF target engagement (Table 2; eq. 22-35) ----
    lkdeg_colon <- log(1.17); label("Degradation rate constant of free TNF in colon ISF (1/h)") # Table 2: kdeg,colon = 1.17 hr-1 (RSE 33.1%)
    lkint_colon <- log(0.0492); label("Elimination rate constant of CNTO 5048-TNF complex in colon ISF (1/h)") # Table 2: kint,colon = 0.0492 hr-1 (RSE 50.8%)
    lr0_colon <- fixed(log(0.420)); label("Baseline TNF concentration in colon ISF of IBD mice (nM)") # Table 2: R0,colon = 420 pM (fixed) = 0.420 nM
    lkss_colon <- log(1.32); label("Quasi-equilibrium binding constant of CNTO 5048 and TNF in colon ISF (nM)") # Table 2: Kss,colon = 1.32 nM (RSE 0.09%)

    # ---- Residual error (Methods, Model fitting): forms stated, magnitudes not reported ----
    propSd <- fixed(0); label("Proportional residual error, serum total CNTO 5048; not reported (fraction)") # Methods: proportional error for serum CNTO 5048; magnitude not reported
    addSd_Ccolon <- fixed(0); label("Additive residual error, colon homogenate CNTO 5048; not reported (nM)") # Methods: constant error for colon CNTO 5048; magnitude not reported
    addSd_tnf_unbound <- fixed(0); label("Additive residual error, serum free TNF; not reported (nM)") # Methods: constant error for serum TNF; magnitude not reported
    addSd_tnf_colon_unbound <- fixed(0); label("Additive residual error, colon homogenate free TNF; not reported (nM)") # Methods: constant error for colon TNF; magnitude not reported
  })

  model({
    # Disease-status switches (Table 2 non-IBD / IBD parameter pairs)
    vmax <- DIS_TCT_COLITIS * exp(lvmax_ibd) + (1 - DIS_TCT_COLITIS) * exp(lvmax_healthy)
    sigma_colon <- DIS_TCT_COLITIS * reflection_vascular_colon_ibd + (1 - DIS_TCT_COLITIS) * reflection_vascular_colon_healthy
    cl_colon <- DIS_TCT_COLITIS * exp(lcl_colon_ibd) + (1 - DIS_TCT_COLITIS) * exp(lcl_colon_healthy)
    vcolon <- DIS_TCT_COLITIS * exp(lv_colon_interstitial_ibd) + (1 - DIS_TCT_COLITIS) * exp(lv_colon_interstitial_healthy)
    lymphflow_colon <- DIS_TCT_COLITIS * exp(lq_lymph_colon_ibd) + (1 - DIS_TCT_COLITIS) * exp(lq_lymph_colon_healthy)

    vc <- exp(lvc)
    visf <- exp(lvisf)
    v_lymph <- exp(lv_lymph)
    q_lymph <- exp(lq_lymph)
    km <- exp(lkm)
    ka <- exp(lka)

    # Tissue volumes and lymph flows (Methods Step I-II): the colon is carved
    # out of the leaky tissue, Vleaky = 0.35*ISF*Kp - Vcolon, Lleaky = 2/3*L - Lcolon.
    vtight <- 0.65 * visf * f_isf_available
    vleaky <- 0.35 * visf * f_isf_available - vcolon
    lymphflow_tight <- q_lymph / 3
    lymphflow_leaky <- 2 * q_lymph / 3 - lymphflow_colon
    vcolon_seg <- 0.5 * vcolon

    # TNF turnover (eq. 17 and 28); no measurable TNF in non-IBD mice
    kdeg <- exp(lkdeg)
    kint <- exp(lkint)
    kss <- exp(lkss)
    rbase_target <- DIS_TCT_COLITIS * exp(lrbase_target)
    ksyn <- kdeg * rbase_target
    kdeg_colon <- exp(lkdeg_colon)
    kint_colon <- exp(lkint_colon)
    kss_colon <- exp(lkss_colon)
    r0_colon <- DIS_TCT_COLITIS * exp(lr0_colon)
    ksyn_colon <- kdeg_colon * r0_colon

    target_total(0) <- rbase_target
    target_colon1_total(0) <- r0_colon
    target_colon2_total(0) <- r0_colon

    # Total drug concentrations (nM = pmol/mL)
    cs <- plasma / vc
    ctight <- tight / vtight
    cleaky <- leaky / vleaky
    clymph <- lymph / v_lymph
    ccolon1 <- colon1 / vcolon_seg
    ccolon2 <- colon2 / vcolon_seg

    # Quasi-equilibrium free drug and complex in serum (eq. 18, 20, 21)
    ds <- cs - kss - target_total
    cs_unbound <- 0.5 * (ds + sqrt(ds * ds + 4 * kss * cs))
    ar <- target_total * cs_unbound / (cs_unbound + kss)
    target_s_unbound <- target_total * kss / (cs_unbound + kss)

    # Quasi-equilibrium free drug and complex in each colon segment (eq. 22-23, 30-31, 33-34)
    d1 <- ccolon1 - kss_colon - target_colon1_total
    ccolon1_unbound <- 0.5 * (d1 + sqrt(d1 * d1 + 4 * kss_colon * ccolon1))
    ar_colon1 <- target_colon1_total * ccolon1_unbound / (ccolon1_unbound + kss_colon)
    target_colon1_unbound <- target_colon1_total * kss_colon / (ccolon1_unbound + kss_colon)
    d2 <- ccolon2 - kss_colon - target_colon2_total
    ccolon2_unbound <- 0.5 * (d2 + sqrt(d2 * d2 + 4 * kss_colon * ccolon2))
    ar_colon2 <- target_colon2_total * ccolon2_unbound / (ccolon2_unbound + kss_colon)
    target_colon2_unbound <- target_colon2_total * kss_colon / (ccolon2_unbound + kss_colon)

    # ODEs in amount form (pmol): each printed concentration equation multiplied by its volume.
    # Eq. 15: intraperitoneal absorption site
    d/dt(depot) <- -ka * depot
    # Eq. 11: serum (Michaelis-Menten elimination of free drug with total drug in the denominator, as printed)
    d/dt(plasma) <- clymph * q_lymph -
      cs_unbound * lymphflow_tight * (1 - reflection_vascular_tight) -
      cs_unbound * lymphflow_leaky * (1 - reflection_vascular_leaky) -
      cs_unbound * vmax / (km + cs) -
      kint * ar * vc
    # Eq. 12-13: tight and leaky tissue ISF
    d/dt(tight) <- cs_unbound * lymphflow_tight * (1 - reflection_vascular_tight) - ctight * lymphflow_tight * (1 - reflection_lymph)
    d/dt(leaky) <- cs_unbound * lymphflow_leaky * (1 - reflection_vascular_leaky) - cleaky * lymphflow_leaky * (1 - reflection_lymph)
    # Eq. 14: lymph
    d/dt(lymph) <- ctight * lymphflow_tight * (1 - reflection_lymph) +
      cleaky * lymphflow_leaky * (1 - reflection_lymph) -
      clymph * q_lymph +
      ka * depot
    # Eq. 24-25: two sequential colon ISF segments
    d/dt(colon1) <- cs_unbound * lymphflow_colon * (1 - sigma_colon) -
      ccolon1_unbound * lymphflow_colon * (1 - sigma_colon) -
      ccolon1_unbound * cl_colon -
      kint_colon * ar_colon1 * vcolon_seg
    d/dt(colon2) <- ccolon1_unbound * lymphflow_colon * (1 - sigma_colon) -
      ccolon2_unbound * lymphflow_colon * (1 - reflection_lymph) -
      ccolon2_unbound * cl_colon -
      kint_colon * ar_colon2 * vcolon_seg
    # Eq. 16, 26-27: total TNF (nM)
    d/dt(target_total) <- ksyn - kdeg * (target_total - ar) - kint * ar
    d/dt(target_colon1_total) <- ksyn_colon - kdeg_colon * (target_colon1_total - ar_colon1) - kint_colon * ar_colon1
    d/dt(target_colon2_total) <- ksyn_colon - kdeg_colon * (target_colon2_total - ar_colon2) - kint_colon * ar_colon2

    # Observations (nM). Colon values are per gram of wet colon tissue (density 1 g/mL),
    # i.e. homogenate results divided by the 0.2 g/mL homogenisation ratio (Methods).
    Cc <- cs
    Ccolon <- ratio_isf * (ccolon1 + ccolon2) / 2 + ratio_serum * cs # eq. 10 (total CNTO 5048)
    Ccolon_unbound <- ratio_isf * (ccolon1_unbound + ccolon2_unbound) / 2 + ratio_serum * cs_unbound # eq. 32
    tnf_unbound <- target_s_unbound # eq. 21
    tnf_colon_unbound <- ratio_isf * (target_colon1_unbound + target_colon2_unbound) / 2 + ratio_serum * target_s_unbound # eq. 35

    Cc ~ prop(propSd)
    Ccolon ~ add(addSd_Ccolon)
    tnf_unbound ~ add(addSd_tnf_unbound)
    tnf_colon_unbound ~ add(addSd_tnf_colon_unbound)
  })
}
