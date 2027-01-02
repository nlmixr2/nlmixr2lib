Gu_2017_SN30000_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Temperature-dependent multi-metabolite toxicokinetic",
    "model for the hypoxia-activated benzotriazine di-oxide anticancer prodrug",
    "SN30000 and its reductive metabolites in female NIH-III nude mice (Gu 2017).",
    "SN30000 is a two-compartment disposition dosed i.v. into the central",
    "compartment or i.p. via a dosing depot with first-order absorption (ka) and",
    "a competing first-pass loss (kel_depot) so that i.p. bioavailability is",
    "ka/(ka+kel_depot). Clearance of SN30000 occurs ONLY by reduction to the 1-oxide",
    "M14 (fm = 1). M14 is itself two-compartment (with its own i.p. dosing depot",
    "for experiments where M14 is dosed directly), eliminates, and forms the",
    "nor-oxide M13 (two-compartment) and the 1-oxide acid M18 (one-compartment)",
    "via distinct formation clearances. 3H-mannitol is a co-administered",
    "one-compartment renal tracer. Drug-induced hypothermia (the measured core",
    "temperature drop from baseline, carried as the signed covariate BODYTEMP_CFB)",
    "reduces six clearance/volume terms to (1+dT)^(-N) of their maximal value,",
    "which reproduces the non-linear, dose-dependent PK of SN30000. Fitted in",
    "Phoenix NLME; the model works on a per-kg basis (clearances L/h/kg, volumes",
    "L/kg, amounts umol/kg, concentrations umol/L = uM) based on total (free +",
    "bound) plasma concentrations."
  )
  reference <- "Gu Y, Chang TT-A, Wang J, Jaiswal JK, Edwards D, Downes NJ, Liyanage HDS, Hickey AJR, Hay MP, Wilson WR, Hicks KO. Reductive Metabolism Influences the Toxicity and Pharmacokinetics of the Hypoxia-Targeted Benzotriazine Di-Oxide Anticancer Agent SN30000 in Mice. Front Pharmacol. 2017;8:531. doi:10.3389/fphar.2017.00531"
  vignette <- "Gu_2017_SN30000"
  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "umol/L"
  )

  covariateData <- list(
    BODYTEMP_CFB = list(
      description = "Signed change in core body temperature from the pre-dose baseline (36.6 degC), BODYTEMP_CFB = BODYTEMP(t) - baseline. Negative during the drug-induced hypothermia. Time-varying; supplied as a stepwise covariate column from the measured temperature profile (Figure 4A), held constant between temperature measurements as in the source fit.",
      units = "degC",
      type = "continuous",
      reference_category = NULL,
      notes = "The model uses the MAGNITUDE of the drop, dT = max(0, -BODYTEMP_CFB); dT reduces each affected clearance/volume to (1+dT)^(-N) of its maximal value (Gu 2017, Results 'Dose Dependence of SN30000 Pharmacokinetics'). Doses <= 18.6 mg/kg were assumed to cause no temperature drop (BODYTEMP_CFB = 0); for 78.3 mg/kg i.p. the drop was scaled linearly from the 92.8 mg/kg measurement. A drop of ~8 degC follows an MTD (186 mg/kg) dose.",
      source_name = "BODYTEMP_CFB"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "SN30000", units = "umol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "SN30000", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "SN30000", units = "umol", specimen = "plasma", verified = TRUE),
    depot_m14 = list(
      analyte = "SN30000 1-oxide (M14)",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    central_m14 = list(analyte = "SN30000 1-oxide (M14)", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1_m14 = list(analyte = "SN30000 1-oxide (M14)", units = "umol", specimen = "plasma", verified = TRUE),
    central_m13 = list(analyte = "SN30000 nor-oxide (M13)", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1_m13 = list(analyte = "SN30000 nor-oxide (M13)", units = "umol", specimen = "plasma", verified = TRUE),
    central_m18 = list(analyte = "SN30000 1-oxide acid (M18)", units = "umol", specimen = "plasma", verified = TRUE),
    central_mannitol = list(analyte = "mannitol", units = "umol", specimen = "plasma", verified = TRUE)
  )

  # Dose-entry states: SN30000 i.v. (central) or i.p. (depot); M14 i.p.
  # (depot_m14); 3H-mannitol i.p. straight into central_mannitol.
  dosing <- c("depot", "central", "depot_m14", "central_mannitol")

  population <- list(
    species = "mouse (female NIH-III nude, Crl:NIH-Lystbg Foxn1nu Btkxid)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "20-25 g",
    sex_female_pct = 100,
    disease_state = "Tumour-free mice and mice bearing subcutaneous HT29 human colon-carcinoma xenografts (~2% of body weight); HT29 tumours had no effect on SN30000 or metabolite PK, so the model pools both.",
    dose_range = "SN30000 1.86-186 mg/kg i.p. (five levels) and 1.86-78.3 mg/kg i.v. (three levels); M14 135 mg/kg i.p.; 3H-mannitol 25 umol/kg i.p. co-administered. MTD of SN30000 = 186 mg/kg i.p. (562 umol/kg; MW 331).",
    regions = "University of Auckland, New Zealand.",
    notes = "Compartmental parameters jointly fitted in Phoenix NLME v1.3 to all datasets (SN30000 i.p. and i.v., M14 i.p.) simultaneously, with random effects on the metabolite volumes of distribution and temperature effects based on observed body temperature. Values are Supplementary Table 13. Concentration-time data are means of 3 animals per time point (Figures 2, 3, 7)."
  )

  ini({
    # Structural parameters (Gu 2017 Supplementary Table 13). The model is per-kg:
    # clearances L/h/kg, volumes L/kg, rate constants 1/h. See description for the
    # units basis. Supplementary Table 13 labels ka/Kloss in 'L/hr'; they are
    # implemented as first-order rate constants (the standard depot
    # parameterisation) -- see vignette Errata.

    # SN30000 absorption and first-pass loss from the i.p. dosing depot.
    lka <- fixed(log(60))
    label("SN30000 i.p. first-order absorption rate constant (1/h)")  # Suppl Table 13 'Ka SN30000' = 60 (Fixed)
    lkel_depot <- log(67.48)
    label("SN30000 i.p. dosing-depot first-pass loss rate constant (1/h)")  # Suppl Table 13 'Kloss for i.p. SN30000' = 67.48 (SE 19.00%)
    lka_m14 <- log(4.43)
    label("M14 i.p. first-order absorption rate constant (1/h)")  # Suppl Table 13 'Ka 1-Oxide' = 4.43 (SE 18.26%)

    # Clearances.
    lcl <- log(11.32)
    label("SN30000 clearance by reduction to M14 (= total parent clearance, fm=1) (L/h/kg)")  # Suppl Table 13 'CL SN30000 to 1-oxide' = 11.32 (SE 7.38%)
    lcl_m14 <- log(61.14)
    label("M14 elimination clearance (L/h/kg)")  # Suppl Table 13 'CL 1-Oxide' = 61.14 (SE 15.99%)
    lcl_form_m13 <- log(15.03)
    label("M14 -> M13 (nor-oxide) formation clearance (L/h/kg)")  # Suppl Table 13 'CL 1-Oxide to nor-oxide' = 15.03 (SE 21.40%)
    lcl_form_m18 <- log(3.89)
    label("M14 -> M18 (1-oxide acid) formation clearance (L/h/kg)")  # Suppl Table 13 'CL 1-Oxide to M18' = 3.89 (SE 97.58%)
    lcl_m13 <- log(76.65)
    label("M13 elimination clearance (L/h/kg)")  # Suppl Table 13 'CL Nor-oxide' = 76.65 (SE 24.77%)
    lcl_m18 <- log(0.23)
    label("M18 elimination clearance (L/h/kg)")  # Suppl Table 13 'CL M18' = 0.23 (SE 96.60%)
    lcl_mannitol <- log(1.17)
    label("Mannitol elimination clearance (L/h/kg)")  # Suppl Table 13 'CL Mannitol' = 1.17 (SE 3.81%)

    # Inter-compartmental clearances.
    lq <- log(1.12)
    label("SN30000 inter-compartmental clearance (L/h/kg)")  # Suppl Table 13 'Clic SN30000' = 1.12 (SE 33.47%)
    lq_m14 <- log(4.64)
    label("M14 inter-compartmental clearance (L/h/kg)")  # Suppl Table 13 'Clic 1-Oxide' = 4.64 (SE 41.75%)
    lq_m13 <- log(9.84)
    label("M13 inter-compartmental clearance (L/h/kg)")  # Suppl Table 13 'Clic Nor-oxide' = 9.84 (SE 53.48%)

    # Central-compartment volumes.
    lvc <- log(1.95)
    label("SN30000 central volume of distribution V1 (L/kg)")  # Suppl Table 13 'V1 SN30000' = 1.95 (SE 10.9%)
    lvc_m14 <- fixed(log(2.2))
    label("M14 central volume of distribution V1 (L/kg)")  # Suppl Table 13 'V1 1-Oxide' = 2.2 (Fixed)
    lvc_m13 <- fixed(log(2.2))
    label("M13 central volume of distribution V1 (L/kg)")  # Suppl Table 13 'V1 Nor-oxide' = 2.2 (Fixed)
    lvc_m18 <- log(0.43)
    label("M18 central volume of distribution V1 (L/kg)")  # Suppl Table 13 'V1 M18' = 0.43 (SE 97.64%)
    lvc_mannitol <- log(0.39)
    label("Mannitol central volume of distribution V1 (L/kg)")  # Suppl Table 13 'V1 Mannitol' = 0.39 (SE 4.82%)

    # Peripheral-compartment volumes.
    lvp <- log(0.64)
    label("SN30000 peripheral volume of distribution V2 (L/kg)")  # Suppl Table 13 'V2 SN30000' = 0.64 (SE 21.10%)
    lvp_m14 <- log(3.51)
    label("M14 peripheral volume of distribution V2 (L/kg)")  # Suppl Table 13 'V2 1-Oxide' = 3.51 (SE 26.0%)
    lvp_m13 <- log(9.38)
    label("M13 peripheral volume of distribution V2 (L/kg)")  # Suppl Table 13 'V2 Nor-oxide' = 9.38 (SE 38.33%)

    # Temperature-suppression exponents N (Gu 2017 Suppl Table 13 'Temperature
    # effects (N)'). Each is applied as a multiplicative factor (1 + dT)^(-N) on
    # the named parameter, where dT = max(0, -BODYTEMP_CFB) is the magnitude of the
    # core-temperature drop; the stored value is the paper's N (positive), the
    # minus sign is in the model() equation. These are covariate effects of
    # BODYTEMP_CFB on their respective parameters.
    cov_bodytemp_cfb_cl <- 0.64
    label("Temperature-suppression exponent N on SN30000->M14 clearance, applied as (1+dT)^(-N) (unitless)")  # Suppl Table 13 temp effect 'CL SN30000 to 1-oxide' N = 0.64 (SE 4.81%)
    cov_bodytemp_cfb_kel_depot <- 2.80
    label("Temperature-suppression exponent N on i.p. depot first-pass loss, applied as (1+dT)^(-N) (unitless)")  # Suppl Table 13 temp effect 'Kloss for i.p. SN30000' N = 2.80 (SE 41.98%)
    cov_bodytemp_cfb_cl_m14 <- 2.48
    label("Temperature-suppression exponent N on M14 elimination clearance, applied as (1+dT)^(-N) (unitless)")  # Suppl Table 13 temp effect 'CL 1-Oxide' N = 2.48 (SE 34.98%)
    cov_bodytemp_cfb_cl_m13 <- 0.38
    label("Temperature-suppression exponent N on M13 elimination clearance, applied as (1+dT)^(-N) (unitless)")  # Suppl Table 13 temp effect 'CL Nor-oxide' N = 0.38 (SE 22.89%)
    cov_bodytemp_cfb_cl_mannitol <- 0.40
    label("Temperature-suppression exponent N on mannitol clearance, applied as (1+dT)^(-N) (unitless)")  # Suppl Table 13 temp effect 'CL Mannitol' N = 0.40 (SE 5.03%)
    cov_bodytemp_cfb_vc_m14 <- 0.48
    label("Temperature-suppression exponent N on M14 central volume, applied as (1+dT)^(-N) (unitless)")  # Suppl Table 13 temp effect 'V1 1-Oxide' N = 0.48 (SE 18.25%)

    # Inter-individual variability. Gu 2017 states the fit carried random effects
    # on the metabolite volumes of distribution, but Supplementary Table 13 does
    # not report the variance magnitudes. The etas are retained on the metabolite
    # central volumes with the variance FIXED to 0 to preserve that provenance; a
    # downstream user who obtains the omegas can relax them. See vignette Errata.
    etalvc_m14 ~ fixed(0)
    etalvc_m13 ~ fixed(0)
    etalvc_m18 ~ fixed(0)
    etalvc_mannitol ~ fixed(0)

    # Residual error. Gu 2017 does not report a residual-error model (the fit was
    # to mean concentration-time profiles). Proportional placeholders are supplied
    # per output so the model is complete for simulation; they are NOT paper-derived.
    propSd <- 0.2
    label("SN30000 proportional residual error; placeholder, not reported (fraction)")  # not reported in Gu 2017
    propSd_m14 <- 0.2
    label("M14 proportional residual error; placeholder, not reported (fraction)")  # not reported in Gu 2017
    propSd_m13 <- 0.2
    label("M13 proportional residual error; placeholder, not reported (fraction)")  # not reported in Gu 2017
    propSd_m18 <- 0.2
    label("M18 proportional residual error; placeholder, not reported (fraction)")  # not reported in Gu 2017
    propSd_mannitol <- 0.2
    label("Mannitol proportional residual error; placeholder, not reported (fraction)")  # not reported in Gu 2017
  })

  model({
    # 1. Temperature driver. BODYTEMP_CFB is the signed change from baseline; the
    # model responds to the magnitude of the drop only.
    tdrop <- max(0, -BODYTEMP_CFB)

    # 2. Individual parameters with the (1+dT)^(-N) temperature suppression on the
    # six affected terms (Suppl Table 13 'Temperature effects').
    ka <- exp(lka)
    ka_m14 <- exp(lka_m14)
    kel_depot <- exp(lkel_depot) * (1 + tdrop)^(-cov_bodytemp_cfb_kel_depot)

    cl <- exp(lcl) * (1 + tdrop)^(-cov_bodytemp_cfb_cl)
    cl_m14 <- exp(lcl_m14) * (1 + tdrop)^(-cov_bodytemp_cfb_cl_m14)
    cl_form_m13 <- exp(lcl_form_m13)
    cl_form_m18 <- exp(lcl_form_m18)
    cl_m13 <- exp(lcl_m13) * (1 + tdrop)^(-cov_bodytemp_cfb_cl_m13)
    cl_m18 <- exp(lcl_m18)
    cl_mannitol <- exp(lcl_mannitol) * (1 + tdrop)^(-cov_bodytemp_cfb_cl_mannitol)

    q <- exp(lq)
    q_m14 <- exp(lq_m14)
    q_m13 <- exp(lq_m13)

    vc <- exp(lvc)
    vc_m14 <- exp(lvc_m14 + etalvc_m14) * (1 + tdrop)^(-cov_bodytemp_cfb_vc_m14)
    vc_m13 <- exp(lvc_m13 + etalvc_m13)
    vc_m18 <- exp(lvc_m18 + etalvc_m18)
    vc_mannitol <- exp(lvc_mannitol + etalvc_mannitol)
    vp <- exp(lvp)
    vp_m14 <- exp(lvp_m14)
    vp_m13 <- exp(lvp_m13)

    # 3. Concentrations (amount / volume).
    Cc <- central / vc
    Cp <- peripheral1 / vp
    Cc_m14 <- central_m14 / vc_m14
    Cp_m14 <- peripheral1_m14 / vp_m14
    Cc_m13 <- central_m13 / vc_m13
    Cp_m13 <- peripheral1_m13 / vp_m13
    Cc_m18 <- central_m18 / vc_m18
    Cc_mannitol <- central_mannitol / vc_mannitol

    # 4. ODE system (Gu 2017 Figure 9). SN30000 clears only to M14 (fm=1);
    # M14 eliminates and forms M13 and M18; mannitol is an independent tracer.
    d/dt(depot) <- -(ka + kel_depot) * depot
    d/dt(central) <- ka * depot - cl * Cc - q * Cc + q * Cp
    d/dt(peripheral1) <- q * Cc - q * Cp

    d/dt(depot_m14) <- -ka_m14 * depot_m14
    d/dt(central_m14) <- cl * Cc + ka_m14 * depot_m14 -
      cl_m14 * Cc_m14 - cl_form_m13 * Cc_m14 - cl_form_m18 * Cc_m14 -
      q_m14 * Cc_m14 + q_m14 * Cp_m14
    d/dt(peripheral1_m14) <- q_m14 * Cc_m14 - q_m14 * Cp_m14

    d/dt(central_m13) <- cl_form_m13 * Cc_m14 - cl_m13 * Cc_m13 -
      q_m13 * Cc_m13 + q_m13 * Cp_m13
    d/dt(peripheral1_m13) <- q_m13 * Cc_m13 - q_m13 * Cp_m13

    d/dt(central_m18) <- cl_form_m18 * Cc_m14 - cl_m18 * Cc_m18

    d/dt(central_mannitol) <- -cl_mannitol * Cc_mannitol

    # 5. Observations (total plasma concentrations, umol/L = uM).
    Cc ~ prop(propSd)
    Cc_m14 ~ prop(propSd_m14)
    Cc_m13 ~ prop(propSd_m13)
    Cc_m18 ~ prop(propSd_m18)
    Cc_mannitol ~ prop(propSd_mannitol)
  })
}
