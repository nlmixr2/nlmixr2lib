Han_2017_hepatitisBImmunoglobulin <- function() {
  description <- "One-compartment population PK model for intravenous anti-hepatitis B immunoglobulin (HBIG, Hepabig) in adult liver-transplant recipients with hepatitis B during the first 6 months after transplantation, with clearance decreasing over time from the first dose as the sum of a rapidly and a slowly declining exponential arm, and the fraction of each dose detected in plasma reduced by the time-varying plasma HBV DNA titer through a sigmoid (Hill) function (Han 2017)."
  reference <- "Han S, Na GH, Kim DG. A 6-month mixed-effect pharmacokinetic model for post-transplant intravenous anti-hepatitis B immunoglobulin prophylaxis. Drug Des Devel Ther. 2017;11:2099-2107. doi:10.2147/DDDT.S134711"
  vignette <- "Han_2017_hepatitisBImmunoglobulin"
  units <- list(time = "h", dosing = "IU", concentration = "IU/L")
  # HBV DNA half-point on the fraction of dose detected: the `<cov>50_<param>`
  # grammar of the registered `vload50_cl`, applied to this paper's own
  # antigen-neutralisation mechanism on F.
  paper_specific_parameters <- c("lvload50_fcentral")

  covariateData <- list(
    HBV_VLOAD = list(
      description = "Plasma hepatitis B virus DNA titer at the record (time-varying)",
      units = "copies/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying record value ('DNA, DNA titer at the visit', Han 2017 Table 2 notes), measured before and immediately after transplantation and on post-operative days 1, 7, 28, 84 and 168. Enters the fraction of each HBIG dose detected in plasma, F = 1 - HBV_VLOAD^hill / (vload50_fcentral^hill + HBV_VLOAD^hill), so F = 1 when DNA is undetectable (HBV_VLOAD = 0) and F = 0.5 at 1,050 copies/mL. The value on each dose record sets F for that dose. Observed range: pre-transplant median 1,711 (17 to 515,898) copies/mL, immediately after the first dose median 233 (0 to 16,032) copies/mL, median below 20 copies/mL from post-operative day 1 (Han 2017 Results, 'Final PK model'). Linear scale, not log10.",
      source_name = "DNA"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "hepatitis B immunoglobulin (anti-HBs activity)",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    n_observations = 208L,
    age_mean_sd = "53.6 +/- 9.48 years",
    weight_mean_sd = "72.51 +/- 9.94 kg",
    bmi_mean_sd = "24.7 +/- 3.04 kg/m^2",
    sex_female_pct = 10,
    race_ethnicity = "Korean (single centre in Seoul; race not tabulated)",
    disease_state = "HBsAg-positive adults with hepatitis B receiving a liver transplant (95% living donor; 50% hepatocellular carcinoma; Child-Pugh 9.0 +/- 3.48; MELD 15.9 +/- 8.12) followed by HBIG prophylaxis combined with nucleos(t)ide antivirals",
    hbv_status = "Pre-transplant HBeAg positive 25%; HBV DNA positive 70%; HBV mutant positive 20%",
    dose_range = "10,000 IU HBIG (Hepabig) IV over 1 h: first dose intraoperatively after removal of the infected liver, then daily to post-operative day 7, weekly to day 28, and monthly thereafter",
    regions = "South Korea",
    notes = "Prospective PK study NCT02125071 (The Catholic University of Korea Seoul St Mary's Hospital). Demographics from Han 2017 Table 1 and Results; 18 of 20 completed 6 months. Peak-trough sampling on post-operative days 1, 7, 28, 84 and 168; the final model was fitted to the CMIA (Architect anti-HBs) titer."
  )

  ini({
    # Time-varying clearance, Table 2:
    # CL = RC * exp(-kRC * TIME) + (SC - DC * (1 - exp(-kDC * TIME)))
    lcl_exp_component <- log(0.440); label("Initial value of the rapidly decreasing clearance arm, RC (L/h)") # Table 2 theta1 RC = 0.440 L/h
    lcl_exp_kdes <- log(0.0350); label("Rate constant of the rapid clearance decrease, kRC (1/h)") # Table 2 theta4 kRC = 0.0350 1/h; Results 'half-life of 19.8 h'
    lcl <- log(0.0350); label("Initial value of the slowly decreasing clearance arm, SC (L/h)") # Table 2 theta2 SC = 0.0350 L/h
    lcl_exp_component_slow <- log(0.0286); label("Decline of the slow clearance arm from SC to its final value, DC (L/h)") # Table 2 theta3 DC = 0.0286 L/h; final CL = SC - DC = 0.0064 L/h (Results)
    lcl_exp_kdes_slow <- log(0.00402); label("Rate constant of the slow clearance decrease, kDC (1/h)") # Table 2 theta5 kDC = 0.00402 1/h
    lvc <- log(3.20); label("Volume of distribution, Vd (L)") # Table 2 theta6 Vd = 3.20 L

    # Fraction of dose detected: F = 1 - DNA^gamma / (DT50^gamma + DNA^gamma)
    lvload50_fcentral <- log(1050); label("HBV DNA titer halving the fraction of dose detected, DT50 (copies/mL)") # Table 2 DT50 = 1,050 copies/mL (printed as a second theta6)
    hill <- 0.445; label("Shape factor of the HBV DNA effect on the fraction of dose detected, gamma (unitless)") # Table 2 theta7 shape factor = 0.445

    # IIV: Table 2 reports CV%; omega^2 = log(CV^2 + 1)
    etalcl_exp_component + etalcl_exp_kdes ~ c(0.560580, 0.388408, 0.629193) # Table 2 BSV RC 86.7% CV, BSV kRC 93.6% CV, correlation rho13 = 0.654
    etalcl ~ 0.0018905 # Table 2 BSV SC 4.35% CV
    etalvc ~ 0.019410 # Table 2 BSV Vd 14.0% CV

    # Residual error: proportional until POD2; combined additive + proportional after POD2
    propSd_Cc_early <- 0.5630275; label("Proportional residual SD for observations until post-operative day 2 (fraction)") # Table 2 sigma_pe^2 = 0.317; sqrt(0.317)
    addSd_Cc_late <- 18.81489; label("Additive residual SD for observations after post-operative day 2 (IU/L)") # Table 2 sigma_al^2 = 354; sqrt(354)
    propSd_Cc_late <- 0.2569047; label("Proportional residual SD for observations after post-operative day 2 (fraction)") # Table 2 sigma_pl^2 = 0.0660; sqrt(0.0660)
  })

  model({
    # Individual parameters
    cl_exp_component <- exp(lcl_exp_component + etalcl_exp_component)
    cl_exp_kdes <- exp(lcl_exp_kdes + etalcl_exp_kdes)
    cl_base <- exp(lcl + etalcl)
    cl_exp_component_slow <- exp(lcl_exp_component_slow)
    cl_exp_kdes_slow <- exp(lcl_exp_kdes_slow)
    vc <- exp(lvc + etalvc)
    vload50_fcentral <- exp(lvload50_fcentral)

    # Clearance as a function of time from the first HBIG administration (t = 0
    # must be the first dose). The slow arm falls from SC to SC - DC.
    cl <- cl_exp_component * exp(-cl_exp_kdes * t) +
      (cl_base - cl_exp_component_slow * (1 - exp(-cl_exp_kdes_slow * t)))
    kel <- cl / vc

    d / dt(central) <- -kel * central

    # Fraction of each dose detected in plasma (antigen-antibody binding by HBV)
    fcentral <- 1 - HBV_VLOAD^hill / (vload50_fcentral^hill + HBV_VLOAD^hill)
    f(central) <- fcentral

    Cc <- central / vc

    # Residual error switches at post-operative day 2 (48 h after the first dose)
    if (t <= 48) {
      early <- 1
    } else {
      early <- 0
    }
    Cc_propSd_eff <- propSd_Cc_early * early + propSd_Cc_late * (1 - early)
    Cc_addSd_eff <- addSd_Cc_late * (1 - early)
    Cc ~ add(Cc_addSd_eff) + prop(Cc_propSd_eff)
  })
}
