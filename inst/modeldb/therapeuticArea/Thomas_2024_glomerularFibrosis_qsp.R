Thomas_2024_glomerularFibrosis_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse db/db and rodent in vitro mesangial cells).",
    "Mechanistic ordinary differential equation model of diabetic glomerular",
    "fibrosis in diabetic kidney disease, adapted from the Hao et al. (2014)",
    "interstitial fibrosis model. Eight ODE states track glomerular",
    "concentrations (g/mL) of advanced glycation end products (AGE, based on",
    "N-epsilon-(carboxymethyl)lysine), monocyte chemoattractant protein-1",
    "(MCP), recruited macrophages (MAC), transforming growth factor-beta",
    "(TGF-beta), activated mesangial cells (AMC), matrix metalloproteinase",
    "(MMP), tissue inhibitor of metalloproteinase (TIMP), and collagen IV",
    "(COL), driven by a piecewise-linear blood glucose ramp from healthy",
    "(1.044e-3 g/mL, 5.8 mmol/L) to diabetic (5.094e-3 g/mL, 28.3 mmol/L)",
    "between weeks 6 and 16 (days 42 to 112). All states start at the",
    "exact analytical healthy steady state. Deterministic systems model",
    "with no IIV, no residual error, and no pharmacokinetic dosing events;",
    "three therapeutic intervention scenarios applied after t_treat (default",
    "168 days = 24 weeks) are controlled by fixed switch parameters",
    "(f_glu_ctrl for blood glucose control, f_age_inhib for AGE formation",
    "inhibition such as aminoguanidine, and f_age_deg for enhanced AGE",
    "degradation such as alagebrium).",
    sep = " "
  )
  reference <- paste(
    "Thomas HY, Ford Versypt AN (2024). A mathematical model of glomerular",
    "fibrosis in diabetic kidney disease to predict therapeutic efficacy.",
    "Front Pharmacol 15:1481768. doi:10.3389/fphar.2024.1481768.",
    "PMID: 39525640; PMCID: PMC11543426.",
    "Model equations: Section 2.2 (Equations 1-14); parameters: Table 1;",
    "healthy steady-state initial values: Table 2; data gathering and local",
    "sensitivity analysis: Supplementary Material Sections S1-S2.",
    "Structure and full-precision fitted values follow the authors' deposited",
    "MATLAB implementation (https://github.com/ashleefv/GlomerularFibrosis,",
    "doi:10.5281/zenodo.7971796; GlomerularFibrosis.m, GlucoseInputFunc.m,",
    "parameter_vals.m, and ModelFitResultsFinal.mat). Core fibrosis reaction",
    "structure adapted from Hao W, Rovin BH, Friedman A (2014) Proc Natl",
    "Acad Sci USA 111(40):14547-14552.",
    sep = " "
  )
  vignette <- "Thomas_2024_glomerularFibrosis_qsp"

  # Paper-mechanistic glomerular tissue biomarker and cell-population states
  # (all concentrations in g/mL). None maps onto a canonical PK compartment.
  paper_specific_compartments <- c(
    "age",
    "mcp",
    "mac",
    "tgfb",
    "amc",
    "mmp",
    "timp",
    "collagen"
  )
  paper_specific_parameters <- c(
    "f_age_deg",
    "f_age_inhib",
    "f_diabetic",
    "f_glu_ctrl",
    "f_timp_mmp",
    "gamma_col",
    "gamma_mmp",
    "gamma_timp",
    "glu_base",
    "glu_diab",
    "k_age",
    "k_glu",
    "k_mcp",
    "k_tgf",
    "ki_treat",
    "lambda_age",
    "lambda_amc",
    "lambda_col",
    "lambda_cola",
    "lambda_mac",
    "lambda_mcp",
    "lambda_mmp",
    "lambda_tgf",
    "mac0",
    "mc_const",
    "mu_age",
    "mu_amc",
    "mu_col",
    "mu_mac",
    "mu_mcp",
    "mu_mmp",
    "mu_tgf",
    "mu_timp",
    "n_glu",
    "n_mcp",
    "n_tgf",
    "s_amc",
    "s_mcp",
    "ksyn_tgfb",
    "t_glu_end",
    "t_glu_start",
    "t_intervention"
  )

  units <- list(
    time = "day",
    dosing = "(no dosing events; therapeutic scenarios enter via switch parameters)",
    concentration = "g/mL"
  )

  compartmentData <- list(
    age = list(
      analyte = "advanced glycation end products (CML)",
      units = "g/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    mcp = list(
      analyte = "monocyte chemoattractant protein-1 (MCP-1)",
      units = "g/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    mac = list(
      analyte = "macrophages",
      units = "g/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    tgfb = list(
      analyte = "transforming growth factor-beta (TGF-beta)",
      units = "g/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    amc = list(
      analyte = "activated mesangial cells",
      units = "g/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    mmp = list(
      analyte = "matrix metalloproteinase (MMP)",
      units = "g/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    timp = list(
      analyte = "tissue inhibitor of metalloproteinase (TIMP)",
      units = "g/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    collagen = list(
      analyte = "collagen IV",
      units = "g/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (db/db) + rat (in vitro mesangial cells)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "0-24 weeks (db/db mice; hyperglycemia onset at 4-6 weeks)",
    disease_state = "diabetic kidney disease (type 2 diabetes glomerular fibrosis in db/db mice)",
    dose_range = paste(
      "No PK dosing events. Therapeutic interventions applied at week 24",
      "(day 168) via switch parameters: blood glucose control (return to",
      "baseline 5.8 mmol/L), AGE formation inhibition (1/(1 + KI)), or",
      "enhanced AGE degradation ((1 + KI)) with KI = 1e5.",
      sep = " "
    ),
    notes = paste(
      "Parameterized sequentially from pooled published db/db mouse in vivo",
      "glomerular time-series data (blood glucose from 6 studies; AGE fold",
      "change from Sohn 2013; F4/80+ macrophage fold change from 7 studies;",
      "TGF-beta1 area fold change from 4 studies; alpha-SMA fold change from",
      "Wang 2016; collagen IV area fold change from 9 studies) and rodent",
      "in vitro mesangial cell culture dose-response data (murine AGE-MCP",
      "from Lu 2004; rat TGF-beta to alpha-SMA from Fu 2013), supplemented",
      "with literature degradation and binding constants from Hao 2014,",
      "Gineyts 2000, Brings 2017, and Vempati 2007 (Supplementary Section S1).",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Disease initiation: Glucose -> AGE (Equation 2; Table 1)
    # Full-precision fitted values from ModelFitResultsFinal.mat match
    # Table 1 when rounded to 3 significant figures.
    # ------------------------------------------------------------------
    lambda_age <- 1.539684716e-5; label("AGE formation rate constant (g/(mL*day))")  # Table 1 lambda_AGE = 1.54e-5; ModelFitResultsFinal.mat L_AGE
    k_glu <- 3.37e-2; label("Glucose half-saturation constant for AGE formation (g/mL)")  # Table 1 K_GLU = 3.37e-2; ModelFitResultsFinal.mat K_GLU
    n_glu <- 2.6985705; label("Hill exponent for glucose-driven AGE formation (unitless)")  # Table 1 n_GLU = 2.7; ModelFitResultsFinal.mat n_GLU
    mu_age <- fixed(8.7e-3); label("AGE first-order degradation rate constant, literature value from Gineyts 2000 and Brings 2017 (1/day)")  # Table 1 mu_AGE = 8.7e-3 (= ln(2)/80 day)

    # ------------------------------------------------------------------
    # Disease initiation: AGE -> MCP (Equation 3; Table 1)
    # ------------------------------------------------------------------
    s_mcp <- 2.768e-10; label("Baseline MCP production rate (g/(mL*day))")  # Table 1 S_MCP = 2.77e-10; Eq 12 mu_MCP * MCP_vitro = 1.73 * 1.60e-10
    lambda_mcp <- 4.0869e-10; label("AGE-induced MCP production rate by mesangial cells (1/day)")  # Table 1 lambda_MCP = 4.09e-10; parameter_vals.m L_MCP = 408.69e-12
    k_age <- 1.1437e-6; label("AGE half-saturation constant for MCP production (g/mL)")  # Table 1 K_AGE = 1.14e-6; parameter_vals.m K_AGE = 1.1437e-6
    mu_mcp <- fixed(1.73); label("MCP first-order degradation rate constant, literature value from Hao 2014 (1/day)")  # Table 1 mu_MCP = 1.73

    # ------------------------------------------------------------------
    # Immune cell recruitment: MCP -> MAC (Equation 4; Table 1)
    # ------------------------------------------------------------------
    lambda_mac <- 0.06224582053; label("Maximum macrophage recruitment rate constant (1/day)")  # Table 1 lambda_MAC = 6.2e-2; ModelFitResultsFinal.mat L_MAC
    k_mcp <- fixed(5.00e-9); label("MCP half-saturation constant for macrophage recruitment, literature value from Hao 2014 (g/mL)")  # Table 1 K_MCP = 5.00e-9
    n_mcp <- 5.38072076; label("Hill exponent for MCP-driven macrophage recruitment (unitless)")  # Table 1 n_MCP = 5.38; ModelFitResultsFinal.mat n_MCP
    mac0 <- fixed(5.00e-5); label("Constant blood macrophage density, literature value from Hao 2014 (g/mL)")  # Table 1 MAC_0 = 5.00e-5
    mu_mac <- 0.149999785; label("Macrophage death and removal rate constant (1/day)")  # Table 1 mu_MAC = 1.5e-1; ModelFitResultsFinal.mat mu_MAC

    # ------------------------------------------------------------------
    # Mesangial cell activation: MAC -> TGF-beta -> AMC (Equations 5-6; Table 1)
    # ------------------------------------------------------------------
    ksyn_tgfb <- 2.848606379e-7; label("Baseline TGF-beta production rate (g/(mL*day))")  # Table 1 S_TGF = 2.85e-7; ModelFitResultsFinal.mat S_TGF
    lambda_tgf <- 133958.1242; label("Macrophage-mediated TGF-beta production rate constant (1/day)")  # Table 1 lambda_TGF = 1.34e5; ModelFitResultsFinal.mat L_TGF
    mu_tgf <- fixed(333); label("TGF-beta first-order degradation rate constant, literature value from Hao 2014 (1/day)")  # Table 1 mu_TGF = 3.33e2
    s_amc <- 2.609093543e-4; label("Baseline activated mesangial cell activation rate (g/(mL*day))")  # Table 1 S_AMC = 2.6e-4; ModelFitResultsFinal.mat S_AMC
    lambda_amc <- 4e-3; label("TGF-beta-mediated mesangial cell activation rate constant (1/day)")  # Table 1 lambda_AMC = 4e-3; parameter_vals.m L_AMC
    k_tgf <- 2.5e-9; label("TGF-beta half-saturation constant for mesangial cell activation (g/mL)")  # Table 1 K_TGF = 2.5e-9; parameter_vals.m K_TGF
    n_tgf <- 4.142292157; label("Hill exponent for TGF-beta-driven mesangial cell activation (unitless)")  # Table 1 n_TGF = 4.14; ModelFitResultsFinal.mat n_TGF
    mu_amc <- 0.5; label("Activated mesangial cell death rate constant (1/day)")  # Table 1 mu_AMC = 5e-1; parameter_vals.m mu_AMC
    mc_const <- fixed(0.67); label("Constant resident mesangial cell density, from published code (g/mL)")  # Section 2.2.1; parameter_vals.m MC = 0.67 (omitted from Table 1)

    # ------------------------------------------------------------------
    # Matrix remodeling: MMP, TIMP, and Collagen (Equations 7-9; Table 1)
    # Note: ModelFitResultsFinal.mat holds gamma_mmp = 4.98e8 and
    # gamma_timp = 1.04e9 (reproducing Table 2 MMP_ss and TIMP_ss), and
    # GlomerularFibrosis.m sets L_TIMP = (1/5) * L_MMP per Section 2.3.6.
    # ------------------------------------------------------------------
    lambda_mmp <- 20645118.55; label("Macrophage-mediated MMP production rate constant (1/day)")  # Table 1 lambda_MMP = 2.06e7; ModelFitResultsFinal.mat L_MMP
    f_timp_mmp <- fixed(0.2); label("Ratio of TIMP to MMP macrophage production rate, from Hao 2014 (unitless)")  # Section 2.3.6; GlomerularFibrosis.m line 50 L_TIMP = (1/5)*L_MMP
    gamma_mmp <- fixed(4.98e8); label("MMP-to-TIMP second-order binding rate constant, from published code (mL/(g*day))")  # ModelFitResultsFinal.mat G_MMP = 4.98e8 (Table 1 prints 1.46e8)
    mu_mmp <- fixed(4.32); label("MMP first-order degradation rate constant, literature value from Hao 2014 (1/day)")  # Table 1 mu_MMP = 4.32
    gamma_timp <- fixed(1.04e9); label("TIMP-to-MMP second-order binding rate constant, from published code (mL/(g*day))")  # ModelFitResultsFinal.mat G_TIMP = 1.04e9 (Table 1 prints 6.9e8)
    mu_timp <- fixed(21.6); label("TIMP first-order degradation rate constant, literature value from Hao 2014 (1/day)")  # Table 1 mu_TIMP = 21.60
    lambda_col <- fixed(3.00e-3); label("Collagen production rate constant by mesangial cells, literature value from Hao 2014 (1/day)")  # Table 1 lambda_COL = 3.00e-3
    lambda_cola <- 1834.815257; label("Collagen production rate constant by activated mesangial cells (1/day)")  # Table 1 lambda_COLA = 1.83e3; ModelFitResultsFinal.mat L_COLA
    mu_col <- fixed(0.37); label("Collagen natural degradation rate constant, literature value from Hao 2014 (1/day)")  # Table 1 mu_COL = 3.70e-1
    gamma_col <- 18357.97524; label("MMP-mediated enzymatic collagen lysis rate constant (mL/(g*day))")  # Table 1 gamma_COL = 1.84e4; ModelFitResultsFinal.mat G_COL (GlomerularFibrosis.m uses G_COL*MMP*COL)

    # ------------------------------------------------------------------
    # Blood glucose forcing function and treatment scenario controls
    # (Equations 10-11, 13-14; Table 1; GlucoseInputFunc.m; GlomerularFibrosis.m)
    # ------------------------------------------------------------------
    glu_base <- fixed(0.001044); label("Baseline healthy blood glucose concentration, 5.8 mmol/L from published code (g/mL)")  # GlucoseInputFunc.m 5.8*180e-6 (Table 1 G1 = 1e-3)
    glu_diab <- fixed(0.005094); label("Diabetic plateau blood glucose concentration, 28.3 mmol/L from published code (g/mL)")  # GlucoseInputFunc.m 28.3*180e-6 (Table 1 G2 = 5e-3)
    t_glu_start <- fixed(42); label("Start time of blood glucose linear ramp, 6 weeks (day)")  # Table 1 t1 = 6 weeks; GlucoseInputFunc.m 6*7
    t_glu_end <- fixed(112); label("End time of blood glucose linear ramp, 16 weeks (day)")  # Table 1 t2 = 16 weeks; GlucoseInputFunc.m 16*7
    t_intervention <- fixed(168); label("Treatment initiation time, 24 weeks (day)")  # Results 3.2-3.4; MainParamEstimGlomerularFibrosis.m TreatmentTime = 24 weeks
    ki_treat <- fixed(1e5); label("Treatment inhibition or degradation enhancement factor (unitless)")  # Table 1 KI = 1e5 ('Set value')
    f_diabetic <- fixed(1); label("Diabetic glucose ramp indicator, 1 diabetic or 0 healthy steady state (unitless)")  # GlomerularFibrosis.m scenario switch
    f_glu_ctrl <- fixed(0); label("Blood glucose control indicator after t_treat, 1 on or 0 off (unitless)")  # Results 3.2; GlomerularFibrosis.m YesGlucoseCtrl switch
    f_age_inhib <- fixed(0); label("AGE formation inhibition indicator after t_treat, 1 on or 0 off (unitless)")  # Results 3.3 Eq 13; GlomerularFibrosis.m AGEInhibition switch
    f_age_deg <- fixed(0); label("Enhanced AGE degradation indicator after t_treat, 1 on or 0 off (unitless)")  # Results 3.4 Eq 14; GlomerularFibrosis.m AGEDegradation switch
  })

  model({
    # ------------------------------------------------------------------
    # 1. Analytical healthy steady-state initial conditions (glu = glu_base)
    #    Reproduces runGlomerularFibrosis.m 3000-day healthy run and Table 2.
    # ------------------------------------------------------------------
    age_ss <- (lambda_age / mu_age) * (glu_base^n_glu) / (k_glu^n_glu + glu_base^n_glu)
    mcp_ss <- (s_mcp + lambda_mcp * mc_const * age_ss / (k_age + age_ss)) / mu_mcp
    mac_ss <- (lambda_mac / mu_mac) * mac0 * (mcp_ss^n_mcp) / (k_mcp^n_mcp + mcp_ss^n_mcp)
    tgfb_ss <- (ksyn_tgfb + lambda_tgf * mac_ss) / mu_tgf
    amc_ss <- (s_amc + lambda_amc * mc_const * (tgfb_ss^n_tgf) / (k_tgf^n_tgf + tgfb_ss^n_tgf)) / mu_amc

    lambda_timp <- f_timp_mmp * lambda_mmp
    qa_mmp <- mu_mmp * gamma_timp
    qb_mmp <- mu_mmp * mu_timp + (gamma_mmp * lambda_timp - gamma_timp * lambda_mmp) * mac_ss
    qc_mmp <- lambda_mmp * mac_ss * mu_timp
    mmp_ss <- (-qb_mmp + sqrt(qb_mmp^2 + 4 * qa_mmp * qc_mmp)) / (2 * qa_mmp)
    timp_ss <- (lambda_timp * mac_ss) / (gamma_timp * mmp_ss + mu_timp)
    collagen_ss <- (lambda_col * mc_const + lambda_cola * amc_ss) / (mu_col + gamma_col * mmp_ss)

    age(0) <- age_ss
    mcp(0) <- mcp_ss
    mac(0) <- mac_ss
    tgfb(0) <- tgfb_ss
    amc(0) <- amc_ss
    mmp(0) <- mmp_ss
    timp(0) <- timp_ss
    collagen(0) <- collagen_ss

    # ------------------------------------------------------------------
    # 2. Blood glucose input forcing function (Equations 10-11; GlucoseInputFunc.m)
    # ------------------------------------------------------------------
    if (f_diabetic <= 0.5) {
      glu <- glu_base
    } else if (time <= t_glu_start) {
      glu <- glu_base
    } else if (time <= t_glu_end) {
      glu <- ((glu_diab - glu_base) / (t_glu_end - t_glu_start)) * (time - t_glu_start) + glu_base
    } else if (time <= t_intervention) {
      glu <- glu_diab
    } else if (f_glu_ctrl > 0.5) {
      glu <- glu_base
    } else {
      glu <- glu_diab
    }

    # ------------------------------------------------------------------
    # 3. Treatment intervention modifiers after t_treat (Equations 13-14)
    # ------------------------------------------------------------------
    if (time > t_intervention) {
      k_age_i <- f_age_inhib * ki_treat
      k_age_deg <- f_age_deg * ki_treat
    } else {
      k_age_i <- 0
      k_age_deg <- 0
    }

    # ------------------------------------------------------------------
    # 4. Non-negative state guards for non-integer Hill exponents
    # ------------------------------------------------------------------
    glu_pos <- max(glu, 0)
    age_pos <- max(age, 0)
    mcp_pos <- max(mcp, 0)
    tgfb_pos <- max(tgfb, 0)

    pi_glu <- (glu_pos^n_glu) / (k_glu^n_glu + glu_pos^n_glu)
    pi_mcp <- (mcp_pos^n_mcp) / (k_mcp^n_mcp + mcp_pos^n_mcp)
    pi_tgfb <- (tgfb_pos^n_tgf) / (k_tgf^n_tgf + tgfb_pos^n_tgf)

    # ------------------------------------------------------------------
    # 5. ODE system (Equations 2-9, 13-14; GlomerularFibrosis.m)
    # ------------------------------------------------------------------
    d/dt(age) <- (lambda_age * pi_glu) / (1 + k_age_i) - mu_age * age * (1 + k_age_deg)
    d/dt(mcp) <- s_mcp + lambda_mcp * age_pos * mc_const / (k_age + age_pos) - mu_mcp * mcp
    d/dt(mac) <- lambda_mac * pi_mcp * mac0 - mu_mac * mac
    d/dt(tgfb) <- ksyn_tgfb + lambda_tgf * mac - mu_tgf * tgfb
    d/dt(amc) <- s_amc + lambda_amc * pi_tgfb * mc_const - mu_amc * amc
    d/dt(mmp) <- lambda_mmp * mac - gamma_mmp * mmp * timp - mu_mmp * mmp
    d/dt(timp) <- lambda_timp * mac - gamma_timp * mmp * timp - mu_timp * timp
    d/dt(collagen) <- lambda_col * mc_const + lambda_cola * amc - gamma_col * mmp * collagen - mu_col * collagen

    # ------------------------------------------------------------------
    # 6. Fold-change observables relative to healthy steady state
    # ------------------------------------------------------------------
    age_fc <- age / age_ss
    mcp_fc <- mcp / mcp_ss
    mac_fc <- mac / mac_ss
    tgfb_fc <- tgfb / tgfb_ss
    amc_fc <- amc / amc_ss
    mmp_fc <- mmp / mmp_ss
    timp_fc <- timp / timp_ss
    collagen_fc <- collagen / collagen_ss
  })
}
