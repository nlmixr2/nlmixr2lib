Mezochow_2019_rifampicin <- function() {
  description <- paste(
    "Semi-mechanistic population PK model of rifampicin in serum and",
    "cerebrospinal fluid (CSF) of adults with tuberculous meningitis",
    "(Mezochow 2019). First-order oral absorption into a liver compartment",
    "(first-pass extraction), recirculation between the liver and a single",
    "central (serum) compartment with hepatic blood flow, and elimination by",
    "a well-stirred liver whose intrinsic clearance saturates with the liver",
    "concentration (Michaelis-Menten) and rises over treatment by",
    "autoinduction, CLint,max(t) = CLint,max0 + (CLint,maxss - CLint,max0) *",
    "(1 - exp(-log(2) / t1/2 * t)). CSF is a partitioned effect compartment,",
    "dCcsf/dt = ke0 * (PC * Cserum - Ccsf). Volumes and clearances are",
    "allometrically scaled to a 55 kg adult. Between-subject variability on",
    "clearance, central volume and the CSF penetration coefficient; combined",
    "additive plus proportional error in serum and proportional error in CSF.",
    "Serum disposition other than V and CLint,max was fixed from",
    "Chirehwa et al. (2016); V, the two CLint,max values, ke0 and PC were",
    "estimated from digitised serum and CSF data of 10 patients."
  )
  reference <- paste(
    "Mezochow A., Thakur K. T., Zentner I., Subbian S., Kagan L.,",
    "Vinnard C. (2019).",
    "Attainment of target rifampicin concentrations in cerebrospinal fluid",
    "during treatment of tuberculous meningitis.",
    "International Journal of Infectious Diseases 84:15-21.",
    "doi:10.1016/j.ijid.2019.04.026.",
    "Parameter values from Table 2; model structure from Figure 1 and the",
    "equations of the Methods.",
    "The serum backbone (saturable hepatic extraction with autoinduction) and",
    "its fixed values are from Chirehwa M. T., Rustomjee R., Mthiyane T.,",
    "Onyebujoh P., Smith P., McIlleron H., Denti P. (2016) Antimicrob Agents",
    "Chemother 60(1):487-494 doi:10.1128/AAC.01830-15, cited in the source",
    "as Chirehwa et al. 2015.",
    "The CSF effect compartment follows Savic R. M. et al. (2015)",
    "Clin Pharmacol Ther 98(6):622-629 doi:10.1002/cpt.202.",
    sep = " "
  )
  vignette <- "Mezochow_2019_rifampicin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  covariateData <- list(
    WT = list(
      description = "Total body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling to a 55 kg adult (Table 2 heading 'Typical value",
        "for a 55 kg adult'): exponent 1 on the central volume V and the",
        "liver volume VH (Table 2 footnote a) and 0.75 on CLint,max0,",
        "CLint,maxss and the hepatic blood flow QH (footnote b). No other",
        "covariates were tested (Results, 'Given the sparse nature of the",
        "pharmacokinetic data ... it was not possible to include covariate",
        "effects ... aside from allometric scaling'). The Monte Carlo",
        "simulations drew body weight from a normal distribution with mean",
        "55 kg and SD 8 kg (Methods)."
      ),
      source_name = "weight"
    )
  )

  # The `csf` state is a concentration, not an amount: the source integrates
  # the CSF concentration directly (Methods, dCCSF/dt = Ke0 * (PC * Cserum -
  # CCSF)) and Figure 1 draws the serum-to-CSF link as a dashed arrow, i.e.
  # with no mass transfer out of the central compartment. Its units are
  # therefore mg/L, as in the sibling Abdelgawad_2025_rifampicin.R.
  compartmentData <- list(
    depot = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    liver = list(analyte = "rifampicin", units = "mg", specimen = "tissue", verified = TRUE),
    central = list(analyte = "rifampicin", units = "mg", specimen = "serum", verified = TRUE),
    csf = list(analyte = "rifampicin", units = "mg/L", specimen = "CSF", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "adults (not reported further)",
    weight_range = "not reported; the model is referenced to a 55 kg adult",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = "Tuberculous meningitis, first 3 days of treatment",
    dose_range = "Estimation: oral rifampicin 300 mg twice daily (approximately 10 mg/kg/day). Simulation: WHO weight bands 300/450/600/750 mg once daily (about 10 mg/kg) and doubled bands 600/900/1200/1500 mg (about 20 mg/kg), Table 1",
    regions = "not reported for the estimation cohort; external validation cohorts from Indonesia and Thailand",
    notes = paste(
      "The CSF and serum parameters were estimated from the published",
      "individual data of D'Oliveira (1972), 10 patients with tuberculous",
      "meningitis on oral rifampicin 300 mg every 12 h with 80 serum and 80",
      "CSF concentrations over the first 3 days of treatment, digitised from",
      "the published figures with WebPlotDigitizer. All other serum",
      "parameters were fixed at the Chirehwa et al. population estimates from",
      "61 South African patients with pulmonary tuberculosis sampled on days",
      "1, 8, 15 and 29 of treatment. External validation used the Indonesian",
      "cohort of Dian et al. (2018; 60 adults, 10, 20 or 30 mg/kg oral), the",
      "Thai cohort of Kaojarern et al. (1991; 8 patients, 600 mg oral) and 7",
      "patients with intraventricular shunts given 600 mg intravenously (Nau",
      "et al. 1992). Fitted in Phoenix NLME 7.0."
    )
  )

  ini({
    # ----- Parameters estimated from the D'Oliveira (1972) data ------------
    # (Table 2 footnote c 'Estimated from rifampicin pharmacokinetic data in
    # TB meningitis patients').
    lvc <- log(51.1)
    label("Central (serum) volume of distribution V for a 55 kg adult (L)") # Table 2 'Volume of the central compartment (V, liters)' = 51.1, footnotes a, c

    # Autoinduction, Methods equation: CLint,max = CLint,max0 + (CLint,maxss -
    # CLint,max0) * (1 - exp(-ln(2)/t1/2 * t)). Encoded with the `_exp_`
    # family of a time-varying clearance: the bare lclint_max is the value at
    # t = 0, lclint_max_exp_inf the steady-state asymptote and
    # lclint_max_exp_thalf the half-life of the transition.
    lclint_max <- log(53.9)
    label("Baseline maximum intrinsic hepatic clearance CLint,max0 at the start of treatment, for a 55 kg adult (L/h)") # Table 2 'Baseline value of intrinsic maximum clearance (CLint,max0, liters/hour)' = 53.9, footnotes b, c
    lclint_max_exp_inf <- log(149.5)
    label("Steady-state (fully induced) maximum intrinsic hepatic clearance CLint,maxss, for a 55 kg adult (L/h)") # Table 2 'Steady-state value of intrinsic maximum clearance (CLint,maxss, liters/hour)' = 149.5, footnotes b, c

    lke0 <- log(0.081)
    label("Serum-to-CSF equilibration rate constant Ke0 (1/h)") # Table 2 'Rate constant for rifampicin transfer between serum and CSF (Ke0, hour-1)' = 0.081, footnote c
    lkp_csf <- log(0.18)
    label("CSF penetration coefficient PC, the steady-state CSF-to-serum concentration ratio (fraction)") # Table 2 'Penetration coefficient' = 0.18, footnote c

    # ----- Parameters fixed at the Chirehwa et al. estimates ---------------
    # (Results: 'while fixing other pharmacokinetic parameters at previously
    # reported population values (Chirehwa et al., 2015)').
    lclint_max_exp_thalf <- fixed(log(4.5 * 24))
    label("Half-life of the autoinduction of CLint,max (h)") # Table 2 'Half-life of the rifampicin clearance induction process (t1/2, days)' = 4.5 days = 108 h
    lkm <- fixed(log(3.35))
    label("Michaelis-Menten constant for saturation of the intrinsic hepatic clearance by the liver concentration (mg/L)") # Table 2 'Michaelis-Menten constant ... (Km, mg/l)' = 3.35
    lq_liver <- fixed(log(50))
    label("Hepatic blood flow QH for a 55 kg adult (L/h)") # Table 2 'Hepatic flow rate (QH, liters/hour)' = 50, footnote b
    lv_liver <- fixed(log(1))
    label("Liver compartment volume VH for a 55 kg adult (L)") # Table 2 'Volume of hepatic compartment (VH, liters)' = 1, footnote a
    lka <- fixed(log(1.15))
    label("First-order absorption rate constant from the gut into the liver (1/h)") # Table 2 'Absorption rate constant (Ka, hour-1)' = 1.15
    lfdepot <- fixed(log(1))
    label("Prehepatic oral bioavailability (fraction)") # Table 2 'Bioavailability (F, %)' = 100
    fu <- fixed(0.2)
    label("Fraction of rifampicin unbound (fraction)") # Table 2 'Fraction of unbound rifampicin (fu)' = 0.2

    # ----- Allometric exponents (Table 2 footnotes a and b) ----------------
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V (unitless)") # Table 2 footnote a 'Allometrically scaled according to (weight/55 kg)'
    cov_wt_v_liver <- fixed(1)
    label("Allometric exponent of body weight on VH (unitless)") # Table 2 footnote a on VH
    cov_wt_clint_max <- fixed(0.75)
    label("Allometric exponent of body weight on CLint,max0 and CLint,maxss (unitless)") # Table 2 footnote b 'Allometrically scaled according to (weight/55 kg)0.75'
    cov_wt_q_liver <- fixed(0.75)
    label("Allometric exponent of body weight on QH (unitless)") # Table 2 footnote b on QH

    # ----- Between-subject variability --------------------------------------
    # Set, not estimated (Methods: 'Reasonable levels were set for
    # between-subject variability in the central volume of distribution (20%),
    # systemic clearance (20%), and the penetration coefficient PC (30%)').
    # Log-normal variances omega^2 = log(1 + CV^2).
    etalclint_max ~ fixed(0.0392207) # Table 2 'Between-subject variability in clearance (%)' = 20%; log(1 + 0.2^2)
    etalvc ~ fixed(0.0392207) # Table 2 'Between-subject variability in volume of central compartment (%)' = 20%; log(1 + 0.2^2)
    etalkp_csf ~ fixed(0.0861777) # Table 2 'Between-subject variability in the partition coefficient (%)' = 30%; log(1 + 0.3^2)

    # ----- Residual error ----------------------------------------------------
    # Not among the footnote-c estimated parameters; held at the tabulated
    # values.
    addSd <- fixed(0.2)
    label("Additive residual error, serum (mg/L)") # Table 2 'Additive error in serum' = 0.2
    propSd <- fixed(0.5)
    label("Proportional residual error, serum (fraction)") # Table 2 'Proportional error in serum' = 0.5
    propSd_Ccsf <- fixed(0.5)
    label("Proportional residual error, CSF (fraction)") # Table 2 'Proportional error in CSF' = 0.5
  })

  model({
    # Allometric scaling to a 55 kg adult (Table 2 footnotes a and b).
    allm_v <- (WT / 55)^cov_wt_vc
    allm_vh <- (WT / 55)^cov_wt_v_liver
    allm_cl <- (WT / 55)^cov_wt_clint_max
    allm_qh <- (WT / 55)^cov_wt_q_liver

    vc <- exp(lvc + etalvc) * allm_v
    v_liver <- exp(lv_liver) * allm_vh
    q_liver <- exp(lq_liver) * allm_qh
    ka <- exp(lka)
    km <- exp(lkm)
    ke0 <- exp(lke0)
    kp_csf <- exp(lkp_csf + etalkp_csf)

    # Autoinduction of the maximum intrinsic clearance. `time` is the time
    # since the start of rifampicin treatment, so an event table must start
    # at the first dose. The single clearance random effect scales the whole
    # time course (baseline and induced value alike).
    clint_max_exp_thalf <- exp(lclint_max_exp_thalf)
    clint_max0 <- exp(lclint_max) * allm_cl
    clint_max_exp_inf <- exp(lclint_max_exp_inf) * allm_cl
    clint_max <- (clint_max0 + (clint_max_exp_inf - clint_max0) *
      (1 - exp(-log(2) / clint_max_exp_thalf * time))) * exp(etalclint_max)

    # Well-stirred liver with saturable intrinsic clearance (Methods):
    #   CLint = CLint,max * Km / (CH + Km)
    #   EH    = CLint * fu / (CLint * fu + QH)
    #   CLH   = QH * EH
    # with CH the liver-compartment concentration (Figure 1).
    c_liver <- liver / v_liver
    clint <- clint_max * km / (c_liver + km)
    eh <- clint * fu / (clint * fu + q_liver)

    # Figure 1 rate constants: liver -> eliminated CLH/VH, liver -> central
    # QH*(1-EH)/VH, central -> liver QH/V.
    d/dt(depot) <- -ka * depot
    d/dt(liver) <- ka * depot - q_liver * eh / v_liver * liver - q_liver * (1 - eh) / v_liver * liver + q_liver / vc * central
    d/dt(central) <- q_liver * (1 - eh) / v_liver * liver - q_liver / vc * central
    f(depot) <- exp(lfdepot)

    Cc <- central / vc

    # CSF effect compartment holding a concentration (Methods equation,
    # Savic et al. 2015).
    d/dt(csf) <- ke0 * (kp_csf * Cc - csf)
    Ccsf <- csf

    Cc ~ add(addSd) + prop(propSd)
    Ccsf ~ prop(propSd_Ccsf)
  })
}
