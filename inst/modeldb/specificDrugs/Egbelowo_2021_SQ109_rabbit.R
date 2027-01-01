Egbelowo_2021_SQ109_rabbit <- function() {
  description <- "Preclinical (rabbit, New Zealand White, female; Mycobacterium tuberculosis HN878-infected and uninfected). SQ109 plasma and lung-lesion population PK: a two-compartment plasma model with first-order oral absorption and linear elimination (allometric weight scaling to a 3.5 kg rabbit, between-subject variability on clearance, between-occasion variability on bioavailability and the absorption rate) driving four non-depleting effect-type site compartments -- cellular lesions, whole caseous (necrotic) lesions, uninvolved lung, and caseum -- each equilibrating with plasma as d/dt(C_site) = ke0_site * (ppc_site * Cc - C_site). Tissue concentrations are on the homogenate scale; laser-capture-microdissection (LCM) measurements are predicted by applying the estimated LCM-to-homogenate scaling factors."
  reference <- paste(
    "Egbelowo O, Sarathy JP, Gausi K, Zimmerman MD, Wang H, Wijnant GJ, Kaya F, Gengenbacher M, Van N, Degefu Y, Nacy C, Aldridge BB, Carter CL, Denti P, Dartois V.",
    "Pharmacokinetics and target attainment of SQ109 in plasma and human-like tuberculosis lesions in rabbits.",
    "Antimicrob Agents Chemother. 2021;65(9):e00024-21. doi:10.1128/AAC.00024-21. PMCID: PMC8370215.",
    "Parameter values: Table 4. Model structure: Figure 3 and Materials and Methods, 'PK data analysis and modeling' (equation 1).",
    sep = " "
  )
  vignette <- "Egbelowo_2021_SQ109_rabbit"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  # Oral gavage doses go to `depot`; the 5 mg/kg intravenous bolus of the
  # uninfected IV study goes to `central`.
  dosing <- c("depot", "central")

  # The whole caseous (necrotic) lesion homogenate is a different matrix from
  # both `lesion` (cellular lesion) and `caseum` (the necrotic core alone,
  # sampled by LCM); no canonical compartment covers it.
  paper_specific_compartments <- c("lesion_caseous")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of CL and Q (exponent 0.75, fixed) and of Vc and Vp (exponent 1, fixed), reference 3.5 kg -- the mean weight of all study animals (Table 4 footnote a; Methods 'PK data analysis and modeling').",
      source_name = "WT"
    ),
    OCC = list(
      description = "Integer occasion index for between-occasion variability on oral bioavailability and on the absorption rate constant. 1-7 = the dose number of a once-daily regimen (one occasion per oral dose); 0 = no between-occasion contribution.",
      units = "(count)",
      type = "count",
      reference_category = NULL,
      notes = "Egbelowo 2021 reports BOV on F and Ka (Table 4) without defining an occasion. One occasion per dose is assumed, with seven slots covering the longest regimen in the study (7 daily doses). Records with OCC = 0, or IV-only subjects, carry no between-occasion variability.",
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "SQ109", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "SQ109", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "SQ109", units = "mg", specimen = "plasma", verified = TRUE),
    lesion = list(analyte = "SQ109", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion_caseous = list(analyte = "SQ109", units = "mg/L", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "SQ109", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum = list(analyte = "SQ109", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, female)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_median = "3.5 kg (mean of all study animals; Table 4 footnote a)",
    sex_female_pct = 100,
    disease_state = "Uninfected rabbits (IV and oral dose-finding studies) and rabbits with pulmonary tuberculosis 14-20 weeks after nose-only aerosol infection with Mycobacterium tuberculosis HN878, with mature cellular and necrotic lung lesions at the time of dosing",
    dose_range = "Uninfected: single 5 mg/kg IV bolus (marginal ear vein); single oral 22 or 40 mg/kg (gavage). Infected: oral 25 mg/kg once daily for 1 or 7 days, necropsy 2, 6 or 24 h after the last dose.",
    regions = "Center for Discovery and Innovation, Hackensack Meridian Health, Nutley, NJ, USA",
    notes = paste(
      "The number of animals is not stated as a total. Uninfected PK used groups of three rabbits per route / dose (Figure S1, n = 3);",
      "infected rabbits were euthanised in groups of 4 to 5 at 2, 6 and 24 h after one or seven daily doses.",
      "132 plasma samples and 402 lung / lesion samples (95 uninvolved lung, 50 cellular lesion and 112 caseous lesion homogenates;",
      "50 uninvolved lung areas, 47 cellular rims and 48 caseous foci dissected by LCM); 3 plasma and 30 tissue samples were removed as outliers (Methods).",
      "Fitted in NONMEM 7.4.4 with FOCE-I."
    )
  )

  ini({
    # ---- Plasma PK (Table 4), typical values for a 3.5 kg rabbit ----
    lcl <- log(7.77); label("Clearance (L/h)") # Table 4: CL = 7.77 liters/h (SIR 95% CI 5.04-10.9)
    lvc <- log(6.04); label("Central volume of distribution (L)") # Table 4: Vc = 6.04 liters (3.69-8.82)
    lka <- log(0.187); label("First-order absorption rate constant (1/h)") # Table 4: Ka = 0.187 (printed 'liters/h'; a rate constant, 1/h) (0.106-0.284)
    lfdepot <- log(0.026); label("Oral bioavailability (fraction)") # Table 4: F = 2.60% (1.79-3.76)
    lvp <- log(81.8); label("Peripheral volume of distribution (L)") # Table 4: Vp = 81.8 liters (49.8-122)
    lq <- log(28.1); label("Intercompartmental clearance (L/h)") # Table 4: Q = 28.1 liters/h

    # Allometric exponents fixed (Methods 'PK data analysis and modeling':
    # 'allometric exponents fixed to 0.75 for clearance parameters and 1 for
    # volumes of distribution').
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent on CL and Q (unitless)") # Methods, allometric exponent 0.75
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on Vc and Vp (unitless)") # Methods, allometric exponent 1

    # ---- Site compartments (Table 4; Figure 3; equation 1) ----
    # Table 4 reports the estimated rate constants K as equilibration
    # half-lives, t1/2 = ln(2) / K (footnote a and equation 1 text).
    lke0_lesion <- log(log(2) / 16.9); label("Plasma-to-cellular-lesion equilibration rate constant (1/h)") # Table 4: Cellular lesion equilibration t1/2 = 16.9 h (11.7-25.7)
    lke0_lesion_caseous <- log(log(2) / 8.25); label("Plasma-to-caseous-lesion equilibration rate constant (1/h)") # Table 4: Caseous lesion equilibration t1/2 = 8.25 h (5.68-11.9)
    lke0_lung <- log(log(2) / 4.65); label("Plasma-to-uninvolved-lung equilibration rate constant (1/h)") # Table 4: Lung equilibration t1/2 = 4.65 h (3.09-7.07)
    lke0_caseum <- log(log(2) / 25.7); label("Plasma-to-caseum equilibration rate constant (1/h)") # Table 4: Caseum equilibration t1/2 = 25.7 h (15.8-46.2)
    lppc_lesion <- log(4270); label("Cellular-lesion pseudopartition coefficient (unitless)") # Table 4: RCLH = 4,270 (3,189-5,522)
    lppc_lesion_caseous <- log(3130); label("Caseous-lesion pseudopartition coefficient (unitless)") # Table 4: RCAH = 3,130 (2,370-4,108)
    lppc_lung <- log(3456); label("Uninvolved-lung pseudopartition coefficient (unitless)") # Table 4: RLUH = 3,456 (2,664-4,523)
    lppc_caseum <- log(138); label("Caseum pseudopartition coefficient (unitless)") # Table 4: RCAL = 138 (92.6-204.1)

    # ---- LCM-to-homogenate scaling factors (Table 4 footnotes c and d) ----
    # An LCM measurement equals the factor times the homogenate-scale
    # prediction (Methods 'Laser-capture microdissection': LCM concentrations
    # about 10-fold lower in cellular rims and 2.5-fold lower in lung).
    cal_slope_lcm_lesion <- 0.095; label("LCM-to-homogenate scaling factor, cellular lesion and caseum (fraction)") # Table 4: Scaling factor cellular lesion = 9.5% (7-12)
    cal_slope_lcm_lung <- 0.40; label("LCM-to-homogenate scaling factor, uninvolved lung (fraction)") # Table 4: Scaling factor lung tissue = 40% (31-49)

    # ---- Between-subject variability (Table 4) ----
    # Log-normal; the CV definition is not stated, so omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.197^2) # Table 4: BSV CL 19.7%

    # ---- Between-occasion variability (Table 4) ----
    # One occasion per oral dose (see covariateData$OCC); the variance of
    # occasions 2-7 is fixed to occasion 1, the NONMEM $OMEGA BLOCK(1) SAME
    # idiom.
    etaiov_fdepot_1 ~ log(1 + 0.198^2) # Table 4: BOV F 19.8%
    etaiov_fdepot_2 ~ fixed(log(1 + 0.198^2)) # same magnitude as occasion 1
    etaiov_fdepot_3 ~ fixed(log(1 + 0.198^2)) # same magnitude as occasion 1
    etaiov_fdepot_4 ~ fixed(log(1 + 0.198^2)) # same magnitude as occasion 1
    etaiov_fdepot_5 ~ fixed(log(1 + 0.198^2)) # same magnitude as occasion 1
    etaiov_fdepot_6 ~ fixed(log(1 + 0.198^2)) # same magnitude as occasion 1
    etaiov_fdepot_7 ~ fixed(log(1 + 0.198^2)) # same magnitude as occasion 1
    etaiov_ka_1 ~ log(1 + 0.92^2) # Table 4: BOV Ka 92%
    etaiov_ka_2 ~ fixed(log(1 + 0.92^2)) # same magnitude as occasion 1
    etaiov_ka_3 ~ fixed(log(1 + 0.92^2)) # same magnitude as occasion 1
    etaiov_ka_4 ~ fixed(log(1 + 0.92^2)) # same magnitude as occasion 1
    etaiov_ka_5 ~ fixed(log(1 + 0.92^2)) # same magnitude as occasion 1
    etaiov_ka_6 ~ fixed(log(1 + 0.92^2)) # same magnitude as occasion 1
    etaiov_ka_7 ~ fixed(log(1 + 0.92^2)) # same magnitude as occasion 1

    # ---- Residual error (Table 4) ----
    addSd <- 0.0029; label("Additive residual error, plasma (mg/L)") # Table 4: Additive error plasma = 0.0029 mg/liter
    propSd <- 0.40; label("Proportional residual error, plasma (fraction)") # Table 4: Proportional error plasma = 40%
    propSd_Clesion <- 0.40; label("Proportional residual error, cellular lesion (fraction)") # Table 4: Proportional error cellular = 40%
    propSd_Clesion_caseous <- 0.39; label("Proportional residual error, caseous lesion (fraction)") # Table 4: Proportional error caseous = 39%
    propSd_Clung <- 0.39; label("Proportional residual error, uninvolved lung (fraction)") # Table 4: Proportional error lung = 39%
    addSd_Ccaseum <- 0.0043; label("Additive residual error, caseum (mg/L)") # Table 4: Additive error caseum = 0.0043 mg/liter
    propSd_Ccaseum <- 0.49; label("Proportional residual error, caseum (fraction)") # Table 4: Proportional error caseum = 49%
  })

  model({
    # ---- Occasion indicators and between-occasion variability ----
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    oc7 <- (OCC == 7)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 + oc3 * etaiov_fdepot_3 +
      oc4 * etaiov_fdepot_4 + oc5 * etaiov_fdepot_5 + oc6 * etaiov_fdepot_6 + oc7 * etaiov_fdepot_7
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 + oc3 * etaiov_ka_3 +
      oc4 * etaiov_ka_4 + oc5 * etaiov_ka_5 + oc6 * etaiov_ka_6 + oc7 * etaiov_ka_7

    # ---- Individual plasma PK parameters, allometric reference 3.5 kg ----
    wt_cl_q <- (WT / 3.5)^cov_wt_cl_q
    wt_vc_vp <- (WT / 3.5)^cov_wt_vc_vp
    cl <- exp(lcl + etalcl) * wt_cl_q
    vc <- exp(lvc) * wt_vc_vp
    q <- exp(lq) * wt_cl_q
    vp <- exp(lvp) * wt_vc_vp
    ka <- exp(lka + iov_ka)
    fdepot <- exp(lfdepot + iov_fdepot)

    # ---- Site-compartment parameters ----
    ke0_lesion <- exp(lke0_lesion)
    ke0_lesion_caseous <- exp(lke0_lesion_caseous)
    ke0_lung <- exp(lke0_lung)
    ke0_caseum <- exp(lke0_caseum)
    ppc_lesion <- exp(lppc_lesion)
    ppc_lesion_caseous <- exp(lppc_lesion_caseous)
    ppc_lung <- exp(lppc_lung)
    ppc_caseum <- exp(lppc_caseum)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ---- Plasma: two-compartment model, first-order absorption (Figure 3) ----
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- fdepot

    Cc <- central / vc

    # ---- Site compartments (equation 1) ----
    # States hold homogenate-scale CONCENTRATIONS (mg/L) driven by the plasma
    # concentration; they have no volume and return no drug to plasma.
    d/dt(lesion) <- ke0_lesion * (ppc_lesion * Cc - lesion)
    d/dt(lesion_caseous) <- ke0_lesion_caseous * (ppc_lesion_caseous * Cc - lesion_caseous)
    d/dt(lung) <- ke0_lung * (ppc_lung * Cc - lung)
    d/dt(caseum) <- ke0_caseum * (ppc_caseum * Cc - caseum)

    Clesion <- lesion
    Clesion_caseous <- lesion_caseous
    Clung <- lung
    Ccaseum <- caseum

    # LCM-scale predictions. Caseum was sampled only by LCM and takes the
    # cellular-lesion factor (Methods 'PK data analysis and modeling').
    Clesion_lcm <- cal_slope_lcm_lesion * Clesion
    Clung_lcm <- cal_slope_lcm_lung * Clung
    Ccaseum_lcm <- cal_slope_lcm_lesion * Ccaseum

    Cc ~ add(addSd) + prop(propSd)
    Clesion ~ prop(propSd_Clesion)
    Clesion_caseous ~ prop(propSd_Clesion_caseous)
    Clung ~ prop(propSd_Clung)
    Ccaseum ~ add(addSd_Ccaseum) + prop(propSd_Ccaseum)
  })
}
