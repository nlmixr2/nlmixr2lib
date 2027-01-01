Notario_2026_mitragynine <- function() {
  description <- "Integrated parent + active-metabolite population PK model for oral mitragynine (the major alkaloid of kratom) and its pharmacologically active metabolite 7-hydroxymitragynine (Notario 2026). Two-compartment model for mitragynine with first-order absorption, linked to a two-compartment model for 7-hydroxymitragynine via a fraction-metabolised term (fm times the parent elimination flux). All clearances and volumes are APPARENT (oral; bioavailability F folded in), and fm is likewise apparent (it absorbs the molar-mass ratio and the unknown parent bioavailability), so the metabolite amount is carried on the same apparent mg scale as the parent. The model was fit by Bayesian inference (Hamiltonian Monte Carlo) to a single pooled mean concentration-time curve digitised from Mongar et al.; there is therefore NO inter-individual variability (only a log-scale residual). Typical-value parameters are the posterior medians of Table 2. Concentrations are reported in ng/mL. Verified against the single-dose median Cmax (158 ng/mL mitragynine, 15 ng/mL 7-hydroxymitragynine) in Tables 3-4."
  reference <- "Notario D, Istiqomah NA, Rahma A, Agustina D, Sunjaya DK, Sahputra RE, Hidayat AF, Suhandono HT, Barliana MI. Bayesian inference for integrated pharmacokinetic modelling of mitragynine and 7-hydroxymitragynine. ADMET DMPK. 2026;14(3):3170. doi:10.5599/admet.3170"
  vignette <- "Notario_2026_mitragynine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. The ODE states carry APPARENT amounts in mg (Notario 2026
  # Equations 1-5 and the "where ..." symbol list after Equation 5). verified =
  # TRUE: analyte/specimen read from that symbol list.
  compartmentData <- list(
    depot = list(analyte = "mitragynine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "mitragynine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "mitragynine", units = "mg", specimen = "tissue", verified = TRUE),
    central_7oh = list(analyte = "7-hydroxymitragynine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_7oh = list(analyte = "7-hydroxymitragynine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  # The paper explicitly states it could not estimate covariate effects: it was
  # built on secondary, pooled mean data with no individual-level concentrations
  # (Section "Results and discussion", limitations paragraph). No covariates.

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "healthy adults",
    dose_range = "secondary (digitised) single-dose mitragynine data from Mongar et al.; simulation used 25 mg oral every 24 h",
    notes = "Model fit to a single pooled mean mitragynine / 7-hydroxymitragynine plasma concentration-time curve digitised with WebPlotDigitizer from Mongar et al. (CC BY-NC-ND 4.0), not to individual subjects; the 7-hydroxymitragynine value at hour 35 was excluded as a visual outlier. Because only mean data were available, no inter-individual variability or covariate effects could be estimated (paper limitations)."
  )

  ini({
    # Structural PK parameters: posterior MEDIANS from Notario 2026 Table 2
    # ("Estimated pharmacokinetic parameters", Median column). All parameters are
    # log-transformed (the paper's priors and posteriors are log-normal). All
    # clearances and volumes are APPARENT (oral administration; bioavailability
    # not separately identifiable). No IIV: the model was fit to a single pooled
    # mean curve.

    # Mitragynine (parent).
    lka <- log(1.99)
    label("Absorption rate constant of mitragynine ka (1/h)") # Table 2: ka median = 1.99 1/h
    lcl <- log(17.85)
    label("Apparent total clearance of mitragynine CLapp/F (L/h)") # Table 2: CLapp median = 17.85 L/h
    lvc <- log(115.71)
    label("Apparent central volume of mitragynine Vcapp/F (L)") # Table 2: Vcapp median = 115.71 L
    lq <- log(10.76)
    label("Apparent intercompartmental clearance of mitragynine Qapp/F (L/h)") # Table 2: Qapp median = 10.76 L/h
    lvp <- log(355.64)
    label("Apparent peripheral volume of mitragynine Vpapp/F (L)") # Table 2: Vpapp median = 355.64 L

    # 7-hydroxymitragynine (active metabolite).
    lcl_7oh <- log(106.29)
    label("Apparent total clearance of 7-hydroxymitragynine CLmet_app/F (L/h)") # Table 2: CLmet_app median = 106.29 L/h
    lvc_7oh <- log(50.61)
    label("Apparent central volume of 7-hydroxymitragynine Vcmet_app/F (L)") # Table 2: Vcmet_app median = 50.61 L
    lq_7oh <- log(8.52)
    label("Apparent intercompartmental clearance of 7-hydroxymitragynine Qmet_app/F (L/h)") # Table 2: Qmet_app median = 8.52 L/h
    lvp_7oh <- log(71.76)
    label("Apparent peripheral volume of 7-hydroxymitragynine Vpmet_app/F (L)") # Table 2: Vpmet_app median = 71.76 L

    lfm <- log(0.65)
    label("Apparent fraction of mitragynine converted to 7-hydroxymitragynine fm (fraction)") # Table 2: Fmet median = 0.65

    # Residual variability: observations are log-normal about the prediction
    # (Equation 12) with log-scale SD sqrt(sigma_prop^2 + (sigma_obs / Cpred)^2)
    # (Equations 11-12). sigma_obs is the observed SD of each mean data point,
    # not a model parameter, so only sigma_prop enters the model.
    expSd <- 0.14
    label("Residual SD on the log scale, mitragynine (unitless)") # Table 2: sigma_prop_parent median = 0.14
    expSd_7oh <- 0.11
    label("Residual SD on the log scale, 7-hydroxymitragynine (unitless)") # Table 2: sigma_prop_met median = 0.11
  })

  model({
    # Apparent disposition parameters (all oral-apparent; F folded in).
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    cl_7oh <- exp(lcl_7oh)
    vc_7oh <- exp(lvc_7oh)
    q_7oh <- exp(lq_7oh)
    vp_7oh <- exp(lvp_7oh)
    fm <- exp(lfm)

    # ODE system, Notario 2026 Equations 1-5 (amounts in mg). The parent central
    # compartment loses the full apparent clearance cl (Equation 2); a fraction
    # fm of that elimination flux forms 7-hydroxymitragynine in its central
    # compartment (Equation 4, fm * cl/vc * central), the remaining (1-fm)
    # leaving the system. Both parent and metabolite have a peripheral
    # compartment exchanged via the apparent intercompartmental clearance.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (cl / vc) * central -
      (q / vc) * central + (q / vp) * peripheral1
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1
    d/dt(central_7oh) <- fm * (cl / vc) * central - (cl_7oh / vc_7oh) * central_7oh -
      (q_7oh / vc_7oh) * central_7oh + (q_7oh / vp_7oh) * peripheral1_7oh
    d/dt(peripheral1_7oh) <- (q_7oh / vc_7oh) * central_7oh - (q_7oh / vp_7oh) * peripheral1_7oh

    # Observations. Amount (mg) / volume (L) = mg/L; multiply by 1000 to report
    # ng/mL, the concentration scale of Notario 2026 (Tables 2-4, Figures 5-6).
    Cc <- 1000 * central / vc
    Cc_7oh <- 1000 * central_7oh / vc_7oh

    Cc ~ lnorm(expSd)
    Cc_7oh ~ lnorm(expSd_7oh)
  })
}
