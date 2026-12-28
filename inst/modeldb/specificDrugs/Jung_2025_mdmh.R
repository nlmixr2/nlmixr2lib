Jung_2025_mdmh <- function() {
  description <- paste(
    "Preclinical (rat). Population toxicokinetic model for the",
    "formaldehyde-releasing cosmetic preservative MDM hydantoin (MDMH,",
    "1-(hydroxymethyl)-5,5-dimethylhydantoin) and its stable primary",
    "metabolite DMH (5,5-dimethylhydantoin) in male Sprague-Dawley rats",
    "(Jung 2025), fit simultaneously to intravenous and transdermal data",
    "for both compounds. MDMH disposition is one-compartment with very",
    "rapid clearance (cl), and its systemic elimination is assumed to",
    "convert entirely (molecular-weight-corrected) to DMH. DMH disposition",
    "is two-compartment. After transdermal MDMH application, MDMH in the",
    "skin depot is absorbed-and-metabolized with first-order rate ka_met;",
    "a fraction famet of that flux forms DMH (and, 1:1 stoichiometrically,",
    "formaldehyde) within the skin, the formed DMH reaching plasma through",
    "a three-transit-compartment delay at rate ka_dmh. Direct absorption",
    "of intact MDMH from skin to the systemic circulation was not included",
    "(after transdermal MDMH, parent plasma concentrations were below the",
    "quantification limit). The bookkeeping state a_formaldehyde integrates",
    "the cumulative formaldehyde formed in skin for exposure prediction",
    "(Figure 8). Structural parameters are normalized per kilogram body",
    "weight: doses are entered as mg/kg, volumes are L/kg and clearances",
    "L/h/kg (written 'L' and 'L/h' in the paper's Table 6), so plasma",
    "concentrations come out in ug/mL. Residual error was not reported in",
    "the source and is set to fixed(0)."
  )
  reference <- paste(
    "Jung E, Kim H, Lee J, Kim S, Yoon S, Jung Y, Maeng HJ, Kim DD,",
    "Kang HE. (2025). Toxicokinetic Characterization of MDM Hydantoin via",
    "Stable Metabolite DMH: Population Modeling for Predicting Dermal",
    "Formaldehyde Formation. Toxics 13(11):917.",
    "doi:10.3390/toxics13110917."
  )
  vignette <- "Jung_2025_mdmh"

  # Non-standard eta on the logit-scale skin absorption-metabolism
  # fraction famet; declared so checkModelConventions() does not flag it.
  paper_specific_etas <- "etalogitfamet"

  # a_formaldehyde is a cumulative-formation bookkeeping accumulator (the
  # amount of formaldehyde formed in skin, integrated for Figure 8). It has
  # no assay, no residual error and never drains, so it is not one of the
  # canonical compartments; whitelisted here as a paper-specific state.
  paper_specific_compartments <- c("a_formaldehyde")
  paper_specific_parameters <- c("logitfamet")

  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. State amounts are per kg body weight (mg/kg), matching
  # the per-kg normalization of the volumes and clearances (see description).
  compartmentData <- list(
    depot = list(analyte = "MDMH", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "MDMH", units = "mg/kg", specimen = "plasma", verified = TRUE),
    depot_dmh = list(analyte = "DMH", units = "mg/kg", specimen = "administration site", verified = TRUE),
    transit1_dmh = list(analyte = "DMH", units = "mg/kg", specimen = "administration site", verified = TRUE),
    transit2_dmh = list(analyte = "DMH", units = "mg/kg", specimen = "administration site", verified = TRUE),
    transit3_dmh = list(analyte = "DMH", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central_dmh = list(analyte = "DMH", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1_dmh = list(analyte = "DMH", units = "mg/kg", specimen = "plasma", verified = TRUE),
    a_formaldehyde = list(analyte = "formaldehyde", units = "mg/kg", specimen = "not applicable", verified = TRUE)
  )

  # States that receive a dose event (IV into central / central_dmh;
  # transdermal into the skin depots depot / depot_dmh). Declared so the
  # dead-state check does not flag the dose-only-entry states depot and
  # central (whose d/dt() has no inflow term).
  dosing <- c("central", "depot", "central_dmh", "depot_dmh")

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "9 weeks",
    weight_range = "260-310 g",
    sex_female_pct = 0,
    disease_state = "healthy male Sprague-Dawley rats (toxicokinetic study)",
    dose_range = paste(
      "Four single-dose arms, n = 5 rats each (Jung 2025 Methods 2.3):",
      "intravenous MDMH 50 mg/kg, intravenous DMH 10 mg/kg, transdermal",
      "2% MDMH gel 10.9 mg/kg (5 x 5 cm area), transdermal 2% DMH gel 10.7",
      "mg/kg. Plasma sampled to 24 h."
    ),
    regions = "Republic of Korea (Daegu Catholic University; CUD-2019-020)",
    notes = paste(
      "Jugular-vein-cannulated male Sprague-Dawley rats. All concentration",
      "data from the four arms were pooled for a single simultaneous",
      "population fit in Monolix 2023R1 (SAEM). The transdermal regulatory",
      "limit for MDMH in cosmetics is 0.2%; a higher 2% gel was used to",
      "ensure quantifiable plasma exposure. Molecular weights (Jung 2025",
      "Equation 1): MDMH 158.16 g/mol, DMH 128.13 g/mol; formaldehyde",
      "30.03 g/mol (CH2O, standard). The number of subjects is 4 arms x 5",
      "rats; sampling schedules differ by arm."
    )
  )

  ini({
    # Structural parameters from Jung 2025 Table 6 ('Population
    # toxicokinetic parameter estimates'). Values are per kg body weight:
    # clearances L/h/kg, volumes L/kg, rate constants 1/h (see the model
    # description). `l<base>` stored as the natural log of the typical
    # value; famet stored on the logit scale.

    # MDMH (parent) disposition -- one compartment, very rapid clearance.
    lcl <- log(147.63)
    label("MDMH clearance; CL_MDMH (L/h/kg)") # Table 6 'Clearance for MDMH' CL_MDMH = 147.63
    lvc <- log(1.18)
    label("MDMH central volume of distribution; Vc_MDMH (L/kg)") # Table 6 'Central volume of distribution for MDMH' Vc_MDMH = 1.18

    # MDMH skin absorption-metabolism rate (Jung 2025 Equation 2, where it
    # is written km; it is the Table 6 ka_met and the rate that feeds the
    # skin DMH and formaldehyde formation terms in Equations 3 and 10).
    lka <- log(0.31)
    label("MDMH skin absorption-metabolism rate; ka_met (1/h)") # Table 6 'Absorption-metabolism rate constant for MDMH in skin' Ka,met = 0.31

    # DMH (metabolite) disposition -- two compartments.
    lcl_dmh <- log(0.19)
    label("DMH clearance; CL_DMH (L/h/kg)") # Table 6 'Clearance for DMH' CL_DMH = 0.19
    lq_dmh <- log(5.73)
    label("DMH distribution clearance; CLD_DMH (L/h/kg)") # Table 6 'Distribution clearance for DMH' CLD_DMH = 5.73
    lvc_dmh <- log(0.32)
    label("DMH central volume of distribution; Vc_DMH (L/kg)") # Table 6 'Central volume of distribution for DMH' Vc_DMH = 0.32
    lvp_dmh <- log(0.43)
    label("DMH peripheral volume of distribution; Vp_DMH (L/kg)") # Table 6 'Peripheral volume of distribution for DMH' Vp_DMH = 0.43

    # DMH absorption rate from the skin depot into the central compartment
    # (via the three-transit-compartment chain); applies to both directly
    # applied DMH and DMH formed from skin MDMH metabolism.
    lka_dmh <- log(8.03)
    label("DMH skin-to-central absorption rate; ka_DMH (1/h)") # Table 6 'Absorption rate constant for DMH into the central compartment from skin' ka,DMH = 8.03

    # Fraction of applied transdermal MDMH that penetrates the skin and is
    # metabolized to DMH + formaldehyde; held on the logit scale so it
    # stays in (0, 1). logit(0.84) = log(0.84 / 0.16).
    logitfamet <- log(0.84 / (1 - 0.84))
    label("Skin absorption-metabolism fraction of MDMH (logit scale); Fa_met (fraction)") # Table 6 'Fraction of applied MDMH absorbed and metabolized in skin' Fa,met = 0.84

    # Between-subject variability. Jung 2025 Table 6 reports one BSV per
    # parameter as a percent coefficient of variation; for the log-normal
    # parameters below this is converted to the log-scale variance via
    # omega^2 = log(1 + (CV/100)^2). Diagonal (no correlations reported).
    etalcl ~ 0.001567 # Table 6 CL_MDMH BSV 3.96% CV -> log(1 + 0.0396^2)
    etalvc ~ 0.019936 # Table 6 Vc_MDMH BSV 14.19% CV -> log(1 + 0.1419^2)
    etalka ~ 0.004139 # Table 6 'Ka,met' BSV 6.44% CV -> log(1 + 0.0644^2)
    etalcl_dmh ~ 0.178525 # Table 6 CL_DMH BSV 44.21% CV -> log(1 + 0.4421^2)
    etalq_dmh ~ 0.415761 # Table 6 CLD_DMH BSV 71.8% CV -> log(1 + 0.718^2)
    etalvc_dmh ~ 1.142570 # Table 6 Vc_DMH BSV 146.11% CV -> log(1 + 1.4611^2)
    etalvp_dmh ~ 0.120973 # Table 6 Vp_DMH BSV 35.86% CV -> log(1 + 0.3586^2)
    etalka_dmh ~ 0.137079 # Table 6 'ka,DMH' BSV 38.33% CV -> log(1 + 0.3833^2)

    # famet IIV on the logit scale. Table 6 reports Fa,met BSV as 16.28%
    # CV; because famet is a bounded fraction near 0.84, the logit-scale
    # variance that reproduces a ~16% between-subject CV on the natural
    # scale is omega^2 = (CV / (1 - famet))^2 = (0.1628 / 0.16)^2 ~ 1.035
    # (first-order delta method). See the vignette 'Assumptions and
    # deviations' for the alternative readings of this single BSV number.
    etalogitfamet ~ 1.0353 # Table 6 Fa,met BSV 16.28% CV (logit-scale omega reproducing a ~16% natural-scale CV)

    # Residual error was NOT reported in Jung 2025 (Table 6 lists only
    # structural parameters and BSV). Set to fixed(0) for both analytes so
    # no residual magnitude is invented; see vignette 'Assumptions and
    # deviations'.
    propSd <- fixed(0)
    label("MDMH proportional residual error; not reported (fraction)")
    propSd_dmh <- fixed(0)
    label("DMH proportional residual error; not reported (fraction)")
  })

  model({
    # Molecular weights (Jung 2025 Equation 1; formaldehyde CH2O standard).
    # Used for the stoichiometric 1:1 mass conversion of MDMH to DMH and to
    # formaldehyde.
    mw_mdmh <- 158.16
    mw_dmh <- 128.13
    mw_fald <- 30.03

    # Individual parameters.
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    ka_met <- exp(lka + etalka)
    cl_dmh <- exp(lcl_dmh + etalcl_dmh)
    q_dmh <- exp(lq_dmh + etalq_dmh)
    vc_dmh <- exp(lvc_dmh + etalvc_dmh)
    vp_dmh <- exp(lvp_dmh + etalvp_dmh)
    ka_dmh <- exp(lka_dmh + etalka_dmh)
    famet <- expit(logitfamet + etalogitfamet)

    # Concentrations (ug/mL). Cc and Cc_dmh are also the observation
    # outputs; cp_dmh is the DMH peripheral concentration used in the
    # clearance-form distribution terms (Jung 2025 Equations 8-9).
    Cc <- central / vc
    Cc_dmh <- central_dmh / vc_dmh
    cp_dmh <- peripheral1_dmh / vp_dmh

    # ODE system (Jung 2025 Equations 2-10). Amounts in mg/kg.
    # Skin MDMH depot: transdermal dose site, depletes at ka_met (Eq 2).
    d/dt(depot) <- -ka_met * depot
    # MDMH central: IV dose site; eliminated by cl, all converted to DMH
    # (no inflow from skin -- intact MDMH does not reach plasma) (Eq 7).
    d/dt(central) <- -cl * Cc
    # Skin DMH depot: transdermal DMH dose site, plus DMH formed from skin
    # MDMH metabolism (mass-corrected); drains to the transit chain (Eq 3).
    d/dt(depot_dmh) <- -ka_dmh * depot_dmh +
      famet * (mw_dmh / mw_mdmh) * ka_met * depot
    # DMH skin-to-plasma transit chain at ka_dmh (Eqs 4-6).
    d/dt(transit1_dmh) <- ka_dmh * depot_dmh - ka_dmh * transit1_dmh
    d/dt(transit2_dmh) <- ka_dmh * transit1_dmh - ka_dmh * transit2_dmh
    d/dt(transit3_dmh) <- ka_dmh * transit2_dmh - ka_dmh * transit3_dmh
    # DMH central: IV dose site; elimination (cl_dmh), two-compartment
    # distribution (q_dmh), transit inflow, and systemic MDMH-to-DMH
    # conversion from the parent central compartment (Eq 8).
    d/dt(central_dmh) <- -cl_dmh * Cc_dmh - q_dmh * Cc_dmh + q_dmh * cp_dmh +
      ka_dmh * transit3_dmh + (mw_dmh / mw_mdmh) * cl * Cc
    # DMH peripheral (Eq 9).
    d/dt(peripheral1_dmh) <- q_dmh * Cc_dmh - q_dmh * cp_dmh
    # Cumulative formaldehyde formed in skin, 1:1 with MDMH metabolized
    # (mass-corrected); a non-draining accumulator (Eq 10).
    d/dt(a_formaldehyde) <- famet * (mw_fald / mw_mdmh) * ka_met * depot

    # Observations. Residual error not reported (fixed(0)).
    Cc ~ prop(propSd)
    Cc_dmh ~ prop(propSd_dmh)
  })
}
