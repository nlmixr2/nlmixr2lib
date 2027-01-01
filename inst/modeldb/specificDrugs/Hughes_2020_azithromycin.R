Hughes_2020_azithromycin <- function() {
  description <- "Semi-mechanistic tissue-distribution population PK model for oral azithromycin predicting systemic, intracellular (white-blood-cell and alveolar-macrophage), and lung concentrations across the dosing regimens used in COVID-19 clinical trials (Hughes 2020). Assembled from the literature rather than estimated here: three-compartment systemic disposition with first-order absorption taken from Zhao 2014, and the Zheng 2014 tissue-distribution machinery (muscle interstitial fluid, subcutis/adipose interstitial fluid, white-blood-cell cytosol, each with a deep nonspecific-binding pool, driven by free unbound (or free unionized) plasma drug through shared kin/kout and tissue-specific distribution factors). Extended with a lung interstitial-fluid compartment (fed from plasma like muscle) and an alveolar-macrophage cytosol compartment (fed from the unionized lung drug), each with its own deep pool, so the model predicts total lung and intracellular alveolar-macrophage concentrations relevant to antiviral site of action. Concentration-dependent plasma fraction unbound (Zheng 2014 equation 1) and fixed unionized fractions (azithromycin diprotic base, pKa1 8.1 / pKa2 8.8) convert between total, unbound, and unionized drug. Allometric weight scaling with reference 70 kg."
  reference <- "Hughes JH, Sweeney K, Ahadieh S, Ouellet D. Predictions of Systemic, Intracellular, and Lung Concentrations of Azithromycin With Different Dosing Regimens Used in COVID-19 Clinical Trials. CPT Pharmacometrics Syst Pharmacol. 2020 Aug;9(8):435-443. doi:10.1002/psp4.12537"
  vignette <- "Hughes_2020_azithromycin"
  paper_specific_parameters <- c(
    "f_unionized_cell_cyto",
    "ldf_lung",
    "ldf_am",
    "rat_cell_cyto",
    "rat_cell_lyso",
    "f_unionized_plasma",
    "lk_plasma_tissue",
    "lk_tissue_plasma"
  )

  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Derived from the authors' mrgsolve model code
  # (https://github.com/jhhughes256/azithro_pk,
  # manuscript/14_ModelSimulation/mod25.R, $INIT compartment comments) and the
  # paper's Figure 1 structural schematic. verified = TRUE because every state
  # maps to a named compartment in that code.
  compartmentData <- list(
    depot = list(analyte = "azithromycin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "azithromycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "azithromycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "azithromycin", units = "mg", specimen = "plasma", verified = TRUE),
    muscle = list(analyte = "azithromycin", units = "mg", specimen = "tissue", verified = TRUE),
    muscle_deep = list(analyte = "azithromycin", units = "mg", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "azithromycin", units = "mg", specimen = "tissue", verified = TRUE),
    adipose_deep = list(analyte = "azithromycin", units = "mg", specimen = "tissue", verified = TRUE),
    pmn = list(analyte = "azithromycin", units = "mg", specimen = "tissue", verified = TRUE),
    pmn_deep = list(analyte = "azithromycin", units = "mg", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "azithromycin", units = "mg", specimen = "tissue", verified = TRUE),
    lung_deep = list(analyte = "azithromycin", units = "mg", specimen = "tissue", verified = TRUE),
    alveolar_macrophage = list(analyte = "azithromycin", units = "mg", specimen = "tissue", verified = TRUE),
    alveolar_macrophage_deep = list(analyte = "azithromycin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      notes = "Allometric scaling on CL/F and Qp1/F (exponent 0.75) and on Vc/F and Vp1/F (exponent 1); reference weight 70 kg. Carried over from the Zhao 2014 systemic PK model. All figures were simulated at 79 kg (the typical body weight used throughout Hughes 2020).",
      source_name = "WT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA,
    n_studies = 8,
    disease_state = "Healthy adults and non-infected patients undergoing lung resection; the assembled model was validated against digitized aggregate tissue data from eight published studies and individual clinical plasma/white-blood-cell data from two published phase I studies.",
    dose_range = "Oral azithromycin: 250, 500, 1,000, or 2,000 mg single dose; 500 mg or 1,000 mg once daily for 3 days; 500 mg on day 1 then 250 mg once daily on days 2-5; and the COVID-19 trial regimens simulated (including 500 mg once daily for 10 days).",
    notes = "This is a literature-assembled simulation model, not a new estimation. Systemic three-compartment disposition is taken from Zhao et al. 2014 (ref. 14; 219 subjects including 179 pediatric); tissue-distribution kinetics (kin, kout, kon, koff, muscle/subcutis/PML distribution factors) are from Zheng et al. 2014 (ref. 5), which was itself built on the Matzneller et al. 2013 healthy-volunteer microdialysis dataset (ref. 6). The white-blood-cell distribution factor was increased from 52 to 77 and lung/alveolar-macrophage distribution factors (140 and 730) were set by visual comparison with digitized tissue data (Lucchi 2008, Danesi 2003, DiPaolo 2002, Olsen 1996). Simulations in the paper used 1,000 virtual individuals. The antiviral comparison target was the in vitro EC90 of azithromycin against SARS-CoV-2 (8.65 uM, ~6,500 ng/mL)."
  )

  # Deep nonspecific-binding pools. The bare organ compartments (muscle,
  # adipose, pmn, lung, alveolar_macrophage) are canonical; each paired
  # <organ>_deep validates via the registered `deep` suffix. They are listed
  # here to mirror the sibling Zheng_2014_azithromycin.R model.
  paper_specific_compartments <- c(
    "muscle_deep",
    "adipose_deep",
    "pmn_deep",
    "lung_deep",
    "alveolar_macrophage_deep"
  )

  ini({
    # ------------------------------------------------------------------
    # Systemic three-compartment PK (Zhao et al. 2014, ref. 14).
    # The whole systemic layer was fixed from Zhao 2014 rather than
    # estimated in Hughes 2020, so every value is wrapped in fixed().
    # Values are Table 2 'Final model' column. Vp1/F was reduced from the
    # Zhao value of 2890 L to 2290 L to account for the ~600 L displaced
    # by adding the muscle, subcutis, and lung compartments (Results;
    # mod25.R POPVP1F = 2290).
    # ------------------------------------------------------------------
    lka <- fixed(log(0.259))
    label("First-order absorption rate constant ka (1/h)") # Table 2 final: 0.259 1/h

    lcl <- fixed(log(100))
    label("Apparent oral clearance CL/F (L/h)") # Table 2 final: 100 L/h

    lvc <- fixed(log(186))
    label("Apparent central volume Vc/F (L)") # Table 2 final: 186 L

    lvp <- fixed(log(2290))
    label("Apparent fast peripheral volume Vp1/F (L)") # Table 2 final: 2290 L

    lq <- fixed(log(180))
    label("Apparent fast inter-compartmental clearance Qp1/F (L/h)") # Table 2 final: 180 L/h

    lvp2 <- fixed(log(2610))
    label("Apparent slow peripheral volume Vp2/F (L)") # Table 2 final: 2610 L

    lq2 <- fixed(log(10.6))
    label("Apparent slow inter-compartmental clearance Qp2/F (L/h)") # Table 2 final: 10.6 L/h

    # Allometric weight exponents (fixed theory-based values; Table 2
    # 'Normalization for body weight' rows). Reference weight 70 kg.
    # Qp2/F and Vp2/F are not weight-scaled in the authors' code.
    cov_wt_cl_q <- fixed(0.75)
    label("Allometric weight exponent on CL/F and Qp1/F (unitless)") # Table 2: 0.75

    cov_wt_vc_vp1 <- fixed(1)
    label("Allometric weight exponent on Vc/F and Vp1/F (unitless)") # Table 2: 1.00

    # ------------------------------------------------------------------
    # Saturable plasma protein binding (Zheng 2014 equation 1).
    #   fu(Cp) = fu_base + fu_emax * Cp / (fu_ec50 + Cp)
    # fu increases from 0.4984 at low Cp toward ~0.8 near 300 ng/mL as the
    # high-affinity binding sites saturate. Cp is in ng/mL. Fixed inputs.
    # ------------------------------------------------------------------
    fu_base <- fixed(0.4984)
    label("Baseline fraction unbound in plasma at low Cp (unitless)") # Zheng 2014 Eq 1 / Hughes Eq 1

    fu_emax <- fixed(0.5339)
    label("Maximum incremental fraction unbound at high Cp (unitless)") # Zheng 2014 Eq 1 / Hughes Eq 1

    fu_ec50 <- fixed(230.9)
    label("Cp at which fu_emax is half-saturated (ng/mL)") # Zheng 2014 Eq 1 / Hughes Eq 1

    # ------------------------------------------------------------------
    # Unionized fractions (azithromycin diprotic base, pKa1 8.1, pKa2 8.8,
    # physiologic pH). funi_plasma is used both in plasma and, under the
    # authors' assumption that plasma and tissue pH are similar, as the
    # lung-tissue unionized fraction driving uptake into alveolar
    # macrophages. funi_cell_cyto is the unionized fraction inside the
    # white-blood-cell / alveolar-macrophage cytosol. Values from
    # mod25.R (FUP, FUWBCC); the paper rounds funi_plasma to 0.0076.
    # ------------------------------------------------------------------
    f_unionized_plasma <- fixed(0.007581)
    label("Fraction unionized in plasma and lung tissue (unitless)") # mod25.R FUP = 0.007581

    f_unionized_cell_cyto <- fixed(0.0012)
    label("Fraction unionized in WBC / alveolar-macrophage cytosol (unitless)") # mod25.R FUWBCC = 0.0012

    # ------------------------------------------------------------------
    # Tissue-distribution rate constants (Zheng 2014). kin/kout and the
    # nonspecific deep-binding kon/koff are shared across all tissue
    # compartments. Fixed from Zheng 2014 / mod25.R.
    # ------------------------------------------------------------------
    lk_plasma_tissue <- fixed(log(0.16))
    label("Plasma-to-tissue first-order distribution rate constant (1/h)") # Table 2 final: 0.16 1/h

    lk_tissue_plasma <- fixed(log(0.15))
    label("Tissue-to-plasma first-order distribution rate constant (1/h)") # Table 2 final: 0.15 1/h

    lkon <- fixed(log(0.56))
    label("Nonspecific deep-binding on rate, shared across tissues (1/h)") # Table 2 final: 0.56 1/h

    lkoff <- fixed(log(0.05))
    label("Nonspecific deep-binding off rate, shared across tissues (1/h)") # Table 2 final: 0.05 1/h

    # ------------------------------------------------------------------
    # Tissue distribution factors. df = tissue:plasma free (free-unionized
    # for the intracellular compartments) concentration ratio, modulo the
    # kin/kout ratio. Muscle and subcutis fixed from Zheng 2014; the WBC
    # cytosol factor was increased 52 -> 77 (within the Zheng bootstrap
    # 95% CI 39-423) and the lung (140) and alveolar-macrophage (730)
    # factors set by visual comparison with digitized tissue data.
    # ------------------------------------------------------------------
    ldf_muscle <- fixed(log(0.55))
    label("Distribution factor, muscle interstitial fluid (unitless)") # Table 2 final: 0.55

    ldf_adipose <- fixed(log(0.25))
    label("Distribution factor, subcutis (adipose) interstitial fluid (unitless)") # Table 2 final: 0.25

    ldf_pmn <- fixed(log(77))
    label("Distribution factor, WBC cytosol unionized (unitless)") # Table 2 final: 77

    ldf_lung <- fixed(log(140))
    label("Distribution factor, lung tissue (unitless)") # Table 2 final: 140

    ldf_am <- fixed(log(730))
    label("Distribution factor, alveolar-macrophage cytosol unionized (unitless)") # Table 2 final: 730

    # ------------------------------------------------------------------
    # Cytosol/total and lysosome/total intracellular concentration ratios
    # (Zheng 2014). The same ratios are applied to the WBC and to the
    # alveolar macrophage (authors' assumption of a shared intracellular
    # partitioning). Fixed derived values from mod25.R.
    # ------------------------------------------------------------------
    rat_cell_cyto <- fixed(0.351)
    label("Ratio of cytosol to total cell concentration (unitless)") # mod25.R RATWBCC = 0.351

    rat_cell_lyso <- fixed(13.33)
    label("Ratio of lysosome to total cell concentration (unitless)") # mod25.R RATWBCL = 13.33

    # ------------------------------------------------------------------
    # Interindividual variability (mod25.R $OMEGA, full covariance). Stored
    # as variance on the exponential (log) scale; the authors encode
    # omega^2 = CV^2 directly (e.g. 0.097969 = 0.313^2 for 31.3% CV CL/F,
    # Table 2). CL/F and Vc/F are correlated (off-diagonal 0.28). The two
    # ~0 variances (4.84e-6 = 0.0022^2) are the boundary 0.22% CV estimates
    # Zheng 2014 reported for kin and the WBC distribution factor.
    # ------------------------------------------------------------------
    etalcl + etalvc ~ c(
      0.097969,
      0.28, 1.2769
    ) # Table 2 final: CL/F 31.3% CV, Vc/F 113% CV, with covariance 0.28

    etalk_plasma_tissue ~ 4.84e-06 # kin 0.22% CV (Table 2: 0.22)
    etaldf_muscle ~ 0.072361 # DF_muscle 26.9% CV (Table 2: 26.9)
    etaldf_adipose ~ 0.099225 # DF_subcutis 31.5% CV (Table 2: 31.5)
    etaldf_pmn ~ 4.84e-06 # DF_WBC cytosol 0.22% CV (Table 2: 0.22)

    # ------------------------------------------------------------------
    # Residual error. The two visual-predictive-check endpoints in the
    # paper (Figure 2) are free plasma and total white-blood-cell
    # concentration. Plasma proportional SD = 0.406 (mod25.R POPRUVPRO,
    # applied as POPRUVPRO * EPS with SIGMA = 1). WBC proportional SD =
    # sqrt(0.23) = 0.480 (mod25.R $SIGMA RUVWBCCPRO = 0.23, a variance).
    # The remaining tissue outputs (muscle, subcutis, lung, alveolar
    # macrophage) are deterministic predictions compared against digitized
    # means in Figure 3 and carry no fitted residual error.
    # ------------------------------------------------------------------
    propSd <- 0.406
    label("Proportional residual error on free plasma Cc (fraction)") # mod25.R POPRUVPRO = 0.406

    propSd_Cwbc_total <- 0.4796
    label("Proportional residual error on total WBC concentration (fraction)") # mod25.R RUVWBCCPRO = 0.23 (variance); SD = sqrt(0.23) = 0.4796
  })

  model({
    # ----------------------------------------------------------------
    # Individual structural parameters with allometric weight scaling
    # (reference 70 kg). Qp2/F and Vp2/F are not weight-scaled.
    # ----------------------------------------------------------------
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp1
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc_vp1
    q <- exp(lq) * (WT / 70)^cov_wt_cl_q
    vp2 <- exp(lvp2)
    q2 <- exp(lq2)

    k_plasma_tissue <- exp(lk_plasma_tissue + etalk_plasma_tissue)
    k_tissue_plasma <- exp(lk_tissue_plasma)
    kon <- exp(lkon)
    koff <- exp(lkoff)

    df_muscle <- exp(ldf_muscle + etaldf_muscle)
    df_adipose <- exp(ldf_adipose + etaldf_adipose)
    df_pmn <- exp(ldf_pmn + etaldf_pmn)
    df_lung <- exp(ldf_lung)
    df_am <- exp(ldf_am)

    # Apparent tissue volumes absorbed into df via the steady-state
    # algebra: V_tissue = Vc * (kin / kout) / df_tissue, so the tissue ODE
    # can be written in amounts and the observed concentration is
    # A_tissue / V_tissue (mirrors Zheng_2014_azithromycin.R).
    v_muscle <- vc * (k_plasma_tissue / k_tissue_plasma) / df_muscle
    v_adipose <- vc * (k_plasma_tissue / k_tissue_plasma) / df_adipose
    v_pmn <- vc * (k_plasma_tissue / k_tissue_plasma) / df_pmn
    v_lung <- vc * (k_plasma_tissue / k_tissue_plasma) / df_lung
    v_am <- vc * (k_plasma_tissue / k_tissue_plasma) / df_am

    # ----------------------------------------------------------------
    # Saturable plasma protein binding (equation 1). Cp is total plasma
    # concentration in ng/mL; central/vc is in mg/L, so convert.
    # ----------------------------------------------------------------
    cp_ngml <- 1000 * central / vc
    fu_plasma <- fu_base + fu_emax * cp_ngml / (fu_ec50 + cp_ngml)

    # ----------------------------------------------------------------
    # Systemic three-compartment disposition (amounts, mg). Unlike the
    # sibling Zheng model, the authors' mod25.R couples the tissue
    # exchange back into plasma mass balance: plasma loses kin * fu_p *
    # central to muscle, subcutis, and lung (and kin * funi_plasma * fu_p
    # * central to the WBC cytosol) and regains kout * A_tissue from each.
    # ----------------------------------------------------------------
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12 + k13) * central +
      k21 * peripheral1 + k31 * peripheral2 -
      k_plasma_tissue * fu_plasma * central + k_tissue_plasma * muscle -
      k_plasma_tissue * fu_plasma * central + k_tissue_plasma * adipose -
      k_plasma_tissue * f_unionized_plasma * fu_plasma * central + k_tissue_plasma * pmn -
      k_plasma_tissue * fu_plasma * central + k_tissue_plasma * lung
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # ----------------------------------------------------------------
    # Tissue compartments (Hughes equation 2 for muscle/subcutis/WBC;
    # equations 3-4 for lung and alveolar macrophage). Each organ exchanges
    # with a deep nonspecific-binding pool via shared kon/koff.
    # ----------------------------------------------------------------
    d/dt(muscle) <- k_plasma_tissue * fu_plasma * central - k_tissue_plasma * muscle + koff * muscle_deep - kon * muscle
    d/dt(muscle_deep) <- kon * muscle - koff * muscle_deep

    d/dt(adipose) <- k_plasma_tissue * fu_plasma * central - k_tissue_plasma * adipose + koff * adipose_deep - kon * adipose
    d/dt(adipose_deep) <- kon * adipose - koff * adipose_deep

    d/dt(pmn) <- k_plasma_tissue * f_unionized_plasma * fu_plasma * central - k_tissue_plasma * pmn + koff * pmn_deep - kon * pmn
    d/dt(pmn_deep) <- kon * pmn - koff * pmn_deep

    # Lung interstitial fluid (equation 3): fed from unbound plasma like
    # muscle, loses drug to the alveolar macrophage driven by the unionized
    # lung fraction, and regains it from the macrophage.
    d/dt(lung) <- k_plasma_tissue * fu_plasma * central - k_tissue_plasma * lung - kon * lung + koff * lung_deep -
      k_plasma_tissue * f_unionized_plasma * lung + k_tissue_plasma * alveolar_macrophage
    d/dt(lung_deep) <- kon * lung - koff * lung_deep

    # Alveolar-macrophage cytosol (equation 4): fed from the unionized lung
    # drug, with its own deep nonspecific-binding pool.
    d/dt(alveolar_macrophage) <- k_plasma_tissue * f_unionized_plasma * lung - k_tissue_plasma * alveolar_macrophage -
      kon * alveolar_macrophage + koff * alveolar_macrophage_deep
    d/dt(alveolar_macrophage_deep) <- kon * alveolar_macrophage - koff * alveolar_macrophage_deep

    # ----------------------------------------------------------------
    # Observation and derived concentrations (mg/L).
    # ----------------------------------------------------------------
    Cplasma_total <- central / vc # total plasma
    Cc <- Cplasma_total * fu_plasma # free unbound plasma (primary observation; Figure 2a)

    Cmuscle <- muscle / v_muscle # muscle ISF (unbound)
    Cadipose <- adipose / v_adipose # subcutis ISF (unbound)
    Clung <- lung / v_lung # total lung tissue

    # White blood cell: the state holds unionized cytosol drug; recover
    # total cytosol (divide by cytosol unionized fraction), total cell
    # (divide by cytosol:total ratio), and lysosome (multiply by
    # lysosome:total ratio).
    Cpmncyto <- pmn / v_pmn # WBC cytosol (unionized)
    Cwbc_cyto_total <- Cpmncyto / f_unionized_cell_cyto # WBC cytosol (total)
    Cwbc_total <- Cwbc_cyto_total / rat_cell_cyto # WBC (total; Figure 2b observation)
    Cwbc_lyso_total <- rat_cell_lyso * Cwbc_total # WBC lysosome (total)

    # Alveolar macrophage: same intracellular partitioning as the WBC.
    Calma_cyto <- alveolar_macrophage / v_am # AM cytosol (unionized)
    Calma_cyto_total <- Calma_cyto / f_unionized_cell_cyto # AM cytosol (total)
    Calma_total <- Calma_cyto_total / rat_cell_cyto # AM (total)
    Calma_lyso_total <- rat_cell_lyso * Calma_total # AM lysosome (total)

    Cc ~ prop(propSd)
    Cwbc_total ~ prop(propSd_Cwbc_total)
  })
}
