Li_2012_tgi_hybrid <- function() {
  description <- paste(
    "Theoretical (illustrative; no data fitted). Hybrid-systems tumor growth",
    "inhibition model of Li, Qian, Bittner and Dougherty (2012): a Simeoni-type",
    "model (one proliferating and three damaged-cell compartments) whose",
    "unperturbed growth switches by a hard step from exponential to linear at",
    "a tumor-weight threshold, driven by an exponentially decaying effect-site",
    "drug concentration through a piecewise-linear (thresholded and",
    "saturating) approximation of a sigmoidal Emax drug-effect coefficient.",
    "Generic drug; all quantities in arbitrary units. Used by the authors to",
    "show that, for a fixed dose intensity, the dosing interval has an",
    "optimum (Figures 5-9)."
  )
  reference <- paste(
    "Li X, Qian L, Bittner ML, Dougherty ER. A Systems Biology Approach in",
    "Therapeutic Response",
    "Study for Different Dosing Regimens - a Modeling Study of Drug Effects on",
    "Tumor Growth using Hybrid Systems. Cancer Inform. 2012;11:41-60.",
    "doi:10.4137/CIN.S8185."
  )
  vignette <- "Li_2012_tgi_hybrid"
  # theta_w is the hard tumor-weight switch between exponential and linear
  # growth (Eq. 2-3), a mechanism of this paper only; the smooth Simeoni
  # switch of sibling models is the unitless `psi`.
  paper_specific_parameters <- c("ltumor_switch", "lcsat")
  units <- list(
    time = "time_unit",
    dosing = "conc_unit",
    concentration = paste(
      "conc_unit (arbitrary effect-site drug concentration; a dose is the",
      "concentration it produces at the moment of intake); tumor weight in",
      "arbitrary weight units (amount_unit)"
    )
  )

  covariateData <- list(
    tumor_vol0 = list(
      description = "Tumor weight at time zero (w0), the initial value of the proliferating-cell state",
      units = "amount_unit",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Paper Eq. 9: x1(0) = w0, x2(0) = ... = xn(0) = 0 (Eq. 10). The value",
        "used for the illustrative simulations (Figures 5-9) is not reported,",
        "so it is a required input in the model's arbitrary weight units,",
        "following oncology_xenograft_simeoni_2004."
      ),
      source_name = "w0"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "Drug (generic) concentration at the effect site (u)",
      units = "conc_unit",
      specimen = "not applicable",
      verified = FALSE
    ),
    cycling_cells = list(
      analyte = "proliferating tumor cells (x1)",
      units = "amount_unit",
      specimen = "tumor",
      verified = FALSE
    ),
    damaged_cells1 = list(
      analyte = "drug-damaged tumor cells, stage 1 (x2)",
      units = "amount_unit",
      specimen = "tumor",
      verified = FALSE
    ),
    damaged_cells2 = list(
      analyte = "drug-damaged tumor cells, stage 2 (x3)",
      units = "amount_unit",
      specimen = "tumor",
      verified = FALSE
    ),
    damaged_cells3 = list(
      analyte = "drug-damaged tumor cells, stage 3 (x4)",
      units = "amount_unit",
      specimen = "tumor",
      verified = FALSE
    )
  )

  population <- list(
    species = "not applicable (theoretical illustration; no subjects, no data fitted)",
    n_subjects = 0,
    n_studies = 0,
    disease_state = "solid tumor (generic; xenograft-type tumor weight dynamics after Magni 2006 / Simeoni 2004)",
    dose_range = paste(
      "illustrative periodic doses zeta every tau: (zeta, tau) = (15, 5),",
      "(24, 8) and (45, 15) at dose intensity alpha = zeta/tau = 3.0",
      "(Figures 5-7); tau swept at alpha = 2.8-3.2 (Figure 8) and at",
      "lambda_d = 0.42-0.50 (Figure 9)"
    ),
    notes = paste(
      "Li 2012 is a theoretical / proof-of-concept paper. The parameter set",
      "packaged here is the 'predefined' set the authors used for the",
      "MATLAB/SIMULINK simulations of Figures 5-9 (Results, 'Simulations using",
      "predefined parameters'); no data were fitted to it, so there is no",
      "inter-individual variability and no residual-error model, and every",
      "parameter is encoded with fixed(). The paper's second simulation study",
      "(synthetic data generated from the Magni 2006 / Simeoni 2004 xenograft",
      "model, Figures 10-19) reports only the true and re-estimated beta1",
      "and k1 and is not a separate model; see the vignette."
    )
  )

  ini({
    # ---- Unperturbed / proliferating-cell growth (Eqs. 1-3) --------------
    ltumor_exp_growth <- fixed(log(1.0)); label("Exponential tumor growth rate beta1 (1/time_unit)")                 # Results, 'Simulations using predefined parameters': beta1 = 1.0 (repeated in the Figures 5-7 paragraph)
    ltumor_lin_growth <- fixed(log(0.2)); label("Linear tumor growth rate beta0 (amount_unit/time_unit)")            # Results, 'Simulations using predefined parameters': beta0 = 0.2
    ltumor_switch    <- fixed(log(40));  label("Tumor weight at which growth switches from exponential to linear theta_w (amount_unit)")  # Results, 'Simulations using predefined parameters': theta_w = 40 (see vignette: not equal to beta0/beta1)

    # ---- Damaged-cell transit (Eqs. 4-7; n = 4 stages in the simulations) -
    ldamage_transit <- fixed(log(1.0)); label("Transit rate through the damaged-cell stages k1 (1/time_unit)")    # Results, 'Simulations using predefined parameters': k1 = 1.0

    # ---- Piecewise-linear drug-effect coefficient gamma1u (Eq. 12) --------
    ldrug_slope <- fixed(log(0.21)); label("Slope of the drug-effect coefficient on concentration q1u (1/(conc_unit*time_unit))")  # Results, 'Simulations using predefined parameters': q1u = 0.21
    lcthres    <- fixed(log(1.0));  label("Lower concentration threshold (MinED) below which the drug has no effect (conc_unit)")    # Results, 'Simulations using predefined parameters': lower theta = 1.0
    lcsat      <- fixed(log(21));   label("Upper concentration threshold (MaxED) above which the drug effect saturates (conc_unit)")  # Results, 'Simulations using predefined parameters': upper theta = 21

    # ---- Effect-site drug concentration (Eq. 15) --------------------------
    lkel <- fixed(log(0.5)); label("First-order decay rate of the effect-site concentration lambda_d (1/time_unit)")  # Results, 'Simulations using predefined parameters': lambda_d = 0.5 (Figure 9 sweeps 0.42-0.50)
  })

  model({
    tumorExpGrowth <- exp(ltumor_exp_growth)
    tumorLinGrowth <- exp(ltumor_lin_growth)
    tumorSwitch    <- exp(ltumor_switch)
    damageTransit  <- exp(ldamage_transit)
    drugSlope      <- exp(ldrug_slope)
    cthres         <- exp(lcthres)
    csat           <- exp(lcsat)
    kel            <- exp(lkel)

    # Eq. 15: u(t) = zeta * exp(-lambda_d * (t - k*tau)). A dose is the
    # effect-site concentration it produces, so the state is the
    # concentration itself (unit volume). Ordinary bolus doses superpose
    # leftover drug from earlier doses; replace-type dose events (evid = 5)
    # reproduce the paper's per-period reset exactly (see the vignette).
    d/dt(central) <- -kel * central
    Cc <- central

    # Eq. 12: gamma1u = 0 below the lower threshold, q1u * (u - lower) in the
    # linear range, and q1u * (upper - lower) above the upper threshold.
    drugEffect <- 0
    if (Cc >= cthres) drugEffect <- drugSlope * (Cc - cthres)
    if (Cc > csat) drugEffect <- drugSlope * (csat - cthres)

    # Eq. 8: total tumor weight wp is the sum over the n = 4 stages used in
    # the published simulations (x1 proliferating; x2-x4 damaged).
    tumor_vol <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3

    # Eq. 3: exponential growth beta1 * x1 while wp < theta_w (s- = 1), and
    # linear growth beta0 * x1 / wp once wp >= theta_w (s+ = 1).
    growth <- tumorExpGrowth * cycling_cells
    if (tumor_vol >= tumorSwitch) growth <- tumorLinGrowth * cycling_cells / tumor_vol

    # Eqs. 9-10: x1(0) = w0, damaged stages start empty.
    cycling_cells(0) <- tumor_vol0

    # Eqs. 3-7.
    d/dt(cycling_cells)  <- growth - drugEffect * cycling_cells
    d/dt(damaged_cells1) <- drugEffect * cycling_cells - damageTransit * damaged_cells1
    d/dt(damaged_cells2) <- damageTransit * (damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3) <- damageTransit * (damaged_cells2 - damaged_cells3)
  })
}
