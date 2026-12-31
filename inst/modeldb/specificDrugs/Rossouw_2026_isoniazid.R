Rossouw_2026_isoniazid <- function() {
  description <- paste(
    "Two-compartment population PK model for oral isoniazid at steady state",
    "in South African adults with HIV-associated pulmonary tuberculosis and",
    "without diabetes, randomised to adjunctive metformin or not (METHOD",
    "trial, Rossouw 2026). First-order absorption (ka 3.14 1/h) and",
    "elimination by a well-stirred liver without a liver volume: the",
    "extraction ratio EH = CLint * fu / (CLint * fu + QH), with fu fixed at",
    "0.95 and hepatic blood flow 90 L/h at a 56.1 kg fat-free mass, both",
    "removes drug from the central compartment at QH * EH / Vc and scales the",
    "absorbed dose by the first-pass fraction FH = 1 - EH. A two-class",
    "mixture model on CLint (MIX_FAST_ELIM) separates slow acetylators",
    "(10.5 L/h, 30.5% of the cohort) from fast/intermediate acetylators",
    "(28.8 L/h). Central volume 41.3 L, peripheral volume 30.2 L and",
    "intercompartmental clearance 2.97 L/h, all allometrically scaled on",
    "fat-free mass (reference 45 kg, exponents 0.75 / 1). Concomitant",
    "metformin lowers prehepatic bioavailability by 15.6%. Between-subject",
    "variability on CLint and two-occasion between-occasion variability on",
    "bioavailability and ka; combined proportional (17.9%) and additive",
    "(0.021 mg/L) residual error."
  )
  reference <- paste(
    "Rossouw J, Wallis R, Kornfeld H, Singhal A, Maartens G, Wiesner L,",
    "Denti P, Wasmann RE. The effect of metformin on the pharmacokinetics of",
    "rifampicin, isoniazid, and pyrazinamide in adults with tuberculosis.",
    "Antimicrob Agents Chemother. 2026. doi:10.1128/aac.00748-26.",
    "Parameter estimates from Table 3; model equations from the isoniazid",
    "NONMEM control stream in supplementary section S2.",
    sep = " "
  )
  vignette <- "Rossouw_2026_metformin_first_line_tb_drugs"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass, computed from sex, total body weight and height by the Janmahasatian (2005) formula",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size descriptor on CLint, Vc, Vp and Q with exponents",
        "0.75 / 1, normalised to TVFFM = 45 kg as in the control stream",
        "(Table 3 footnote a, 'the typical individual in the cohort with a",
        "fat-free mass of 45 kg'); hepatic blood flow is normalised to",
        "56.1 kg. Fat-free mass fitted better than total body weight",
        "(dOFV -10.7). Cohort median 46.7 kg (IQR 41.1-51.8), Table 1."
      ),
      source_name = "FFM_KG"
    ),
    MIX_FAST_ELIM = list(
      description = paste(
        "Mixture-model class indicator for isoniazid acetylator status:",
        "1 = fast or intermediate acetylator (typical CLint 28.8 L/h at",
        "45 kg FFM), 0 = slow acetylator (typical CLint 10.5 L/h)"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (slow acetylator)",
      notes = paste(
        "Not a measured covariate: NAT2 genotype was not available, and the",
        "class is the latent subpopulation of the NONMEM $MIX block",
        "(NSPOP = 2; P(1) = THETA(10) is the probability of being a",
        "fast/intermediate acetylator, MIXNUM = 1). The estimated",
        "probabilities are 0.695 fast/intermediate and 0.305 slow (Table 3).",
        "For a virtual cohort draw MIX_FAST_ELIM ~ Bernoulli(0.695) per",
        "subject; for typical-value work simulate each class separately, as",
        "Table 2 and Figure 2 do. Splitting fast from intermediate was not",
        "supported by the data (Results)."
      ),
      source_name = "MIXNUM"
    ),
    CONMED_METFORMIN = list(
      description = "Concomitant metformin: 1 = randomised to the adjunctive metformin arm, 0 = control arm",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no metformin)",
      notes = paste(
        "Metformin hydrochloride 500 mg once daily for the first week, then",
        "twice daily to week 12, taken together with the fixed-dose TB",
        "combination; all PK sampling was at week 5, so the indicator is",
        "time-fixed within the modelled period. Multiplies the prehepatic",
        "bioavailability by (1 + cov_conmed_metformin_fdepot) (control stream",
        "MET_BIO = 1 + THETA(13)). dOFV -6.76."
      ),
      source_name = "METFORMIN"
    ),
    OCC = list(
      description = "Occasion index (1 or 2) for the between-occasion variability on bioavailability and ka",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Each dose and the observations that follow it are one occasion",
        "(Methods); the control stream multiplexes the etas over OCC 1 and",
        "2, each pair sharing one variance. On the week-5 PK visit occasion",
        "1 is the dose before the visit with its pre-dose sample and",
        "occasion 2 the observed dose. Any other OCC value switches the",
        "between-occasion variability off."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested in the stepwise covariate search (Methods) and not retained."
    ),
    ALCOHOL_USE = list(
      description = "Alcohol consumption above 5 g/day",
      units = "(binary)",
      type = "binary",
      notes = "Tested in the stepwise covariate search (Methods) and not retained; 34.6% of participants (Table 1)."
    ),
    ART_STATUS = list(
      description = "Antiretroviral therapy status at the week-5 PK visit: not on ART, recently initiated, or ART-experienced at study entry",
      units = "(category)",
      type = "categorical",
      notes = "Tested in the stepwise covariate search (Methods) and not retained; dolutegravir-based ART in 79.5% at the PK visit."
    ),
    LIVER_FUNCTION = list(
      description = "Liver function markers (bilirubin, AST, ALT)",
      units = "(various)",
      type = "continuous",
      notes = "Tested in the stepwise covariate search (Methods) and not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 78L,
    n_studies = 1L,
    age_range = "median 43 years (IQR 35-49); 18-65 years eligible",
    weight_range = "median 60.8 kg (IQR 53.9-67.8)",
    ffm_range = "median 46.7 kg (IQR 41.1-51.8)",
    height_range = "median 166 cm (IQR 160-172)",
    sex_female_pct = 37.2,
    race_ethnicity = "Not reported; participants were enrolled in South Africa",
    disease_state = paste(
      "HIV-associated, rifampicin-susceptible pulmonary tuberculosis without",
      "diabetes; 79.5% on dolutegravir-based ART at the PK visit"
    ),
    dose_range = paste(
      "Fixed-dose combination tablets once daily (isoniazid 75 mg per",
      "tablet, with rifampicin 150 mg, pyrazinamide 400 mg and ethambutol",
      "275 mg) by South African weight band: 3 tablets at 38-54 kg, 4 at",
      "55-70 kg, 5 at 71 kg or more (225, 300 or 375 mg isoniazid);",
      "sampled at steady state at week 5 after an overnight fast."
    ),
    regions = "South Africa (Johannesburg and Gqeberha)",
    co_medication = paste(
      "Metformin 500 mg twice daily in 43 of 78 participants (Results;",
      "Table 1 lists 41); dolutegravir-based ART."
    ),
    notes = paste(
      "Pharmacokinetic substudy of the METHOD phase IIa randomised trial",
      "(NCT04930744). Intensive sampling (pre-dose, 1, 2, 4, 6, 8, 10 h) in",
      "19 and semi-intensive (pre-dose, 2, 6 h) in 59 participants; 68",
      "(21.5%) isoniazid concentrations below the LLOQ were handled by the",
      "M7+ method."
    )
  )

  ini({
    # Structural values are Table 3 and match the supplementary S2 control
    # stream's $THETA (28.8, 10.5, 41.3, 3.14, 30.2, 2.97). The control stream
    # multiplies THETA(1)/THETA(2) by FU = 0.95 inside EH, so the printed
    # clearances are CLint itself; the Table 3 footnote describing them as
    # CLint * fu is discussed in the vignette.
    lclint <- log(10.5)
    label("Intrinsic clearance CLint in slow acetylators at the reference fat-free mass of 45 kg (L/h)") # Table 3 'Slow acetylator (L/h)' = 10.5 (8.97-11.3); control stream THETA(2)
    cov_mix_fast_elim_clint <- log(28.8 / 10.5)
    label("Log ratio of fast/intermediate- to slow-acetylator CLint (unitless)") # Table 3 'Fast/intermediate acetylator (L/h)' = 28.8 (24.3-29.5) over slow 10.5; control stream THETA(1) / THETA(2)
    lvc <- log(41.3)
    label("Central volume of distribution at the reference fat-free mass of 45 kg (L)") # Table 3 central volume = 41.3 L (37.7-45.0); control stream THETA(3)
    lvp <- log(30.2)
    label("Peripheral volume of distribution at the reference fat-free mass of 45 kg (L)") # Table 3 peripheral volume = 30.2 L (22.1-43.1); control stream THETA(8)
    lq <- log(2.97)
    label("Intercompartmental clearance at the reference fat-free mass of 45 kg (L/h)") # Table 3 intercompartmental clearance = 2.97 L/h (2.13-3.65); control stream THETA(9)
    lka <- log(3.14)
    label("First-order absorption rate constant (1/h)") # Table 3 ka = 3.14 1/h (2.55-5.16); control stream THETA(4)
    lfdepot <- fixed(log(1))
    label("Prehepatic oral bioavailability without metformin (unitless)") # Table 3 bioavailability = 1 fixed; control stream THETA(5) = 1 FIX
    lq_liver <- fixed(log(90))
    label("Hepatic plasma flow at the reference fat-free mass of 56.1 kg (L/h)") # Methods 'Qh fixed to 90 L/h for a standard 70 kg male'; control stream THETA(11) = 90 FIX with (FFM/56.1)^0.75; Table 3 76.3 L/h fixed at 45 kg
    fu <- fixed(0.95)
    label("Fraction of isoniazid unbound in plasma (unitless)") # Methods 'unbound fraction at 95%'; control stream THETA(12) = 0.95 FIX
    cov_conmed_metformin_fdepot <- -0.156
    label("Fractional change in prehepatic bioavailability with concomitant metformin (unitless)") # Table 3 metformin effect on bioavailability = -15.6% (-4.45 to -26.4); control stream THETA(13) initial value is -0.143

    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on clearance terms (unitless)") # Methods 'fixed allometric exponents (0.75 for clearances and 1 for volumes)'; control stream ALLMCL_FFM
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on volume terms (unitless)") # Methods; control stream ALLMV_FFM

    # Table 3 percentages are sqrt(exp(omega^2) - 1) of the control stream
    # $OMEGA variances: 0.0282 -> 16.9%, 0.0464 -> 21.8%, 1.24 -> 156%.
    etalclint ~ 0.0282
    label("Between-subject variability in CLint (log-scale variance)") # Table 3 BSV clearance = 16.9%; control stream $OMEGA 0.0282
    etaiov_fdepot_1 ~ 0.0464
    label("Between-occasion variability in bioavailability, occasion 1 (log-scale variance)") # Table 3 BOV F = 21.8%; control stream $OMEGA 0.0464
    etaiov_fdepot_2 ~ fix(0.0464) # control stream $OMEGA BLOCK(1) SAME
    etaiov_ka_1 ~ 1.24
    label("Between-occasion variability in ka, occasion 1 (log-scale variance)") # Table 3 BOV Ka = 156%; control stream $OMEGA 1.24
    etaiov_ka_2 ~ fix(1.24) # control stream $OMEGA BLOCK(1) SAME

    # Control stream $ERROR: W = SQRT(ADD^2 + PROP^2) with ADD = THETA(7) +
    # 0.2 * LLOQ, THETA(7) = 0 FIX and LLOQ = 0.105 mg/L.
    propSd <- 0.179
    label("Proportional residual error (fraction)") # Table 3 proportional error = 17.9% (15.7-21.2); control stream THETA(6) = 0.179
    addSd <- fixed(0.021)
    label("Additive residual error (mg/L)") # Table 3 additive error 0.02 mg/L fixed; control stream ADD = 0 + 0.2 * 0.105 = 0.021
  })
  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2

    # Mixture class selects the typical CLint (control stream IMP_NAT).
    clint <- exp(lclint + cov_mix_fast_elim_clint * MIX_FAST_ELIM + etalclint) *
      (FFM / 45)^cov_ffm_cl
    vc <- exp(lvc) * (FFM / 45)^cov_ffm_vc
    vp <- exp(lvp) * (FFM / 45)^cov_ffm_vc
    q <- exp(lq) * (FFM / 45)^cov_ffm_cl
    q_liver <- exp(lq_liver) * (FFM / 56.1)^cov_ffm_cl
    ka <- exp(lka + iov_ka)
    fdepot <- exp(lfdepot + iov_fdepot) *
      (1 + cov_conmed_metformin_fdepot * CONMED_METFORMIN)

    # Well-stirred liver without a liver compartment (control stream $PK):
    # EH = CLINT*FU/(CLINT*FU + QH); FH = 1 - EH; K = QH*EH/V; F1 = FH*BIO.
    eh <- clint * fu / (clint * fu + q_liver)
    fh <- 1 - eh
    kel <- q_liver * eh / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fh * fdepot

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
