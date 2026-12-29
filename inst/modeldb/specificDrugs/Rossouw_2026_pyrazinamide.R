Rossouw_2026_pyrazinamide <- function() {
  description <- paste(
    "One-compartment population PK model for oral pyrazinamide at steady",
    "state in South African adults with HIV-associated pulmonary",
    "tuberculosis and without diabetes, randomised to adjunctive metformin",
    "or not (METHOD trial, Rossouw 2026). Absorption runs through four",
    "transit compartments (rate (NN + 1) / MTT with NN = 4 and MTT",
    "0.424 h) into a first-order absorption compartment (ka 3.45 1/h);",
    "linear elimination (CL 3.88 L/h, V 40.1 L at a 45 kg fat-free mass,",
    "allometric exponents 0.75 / 1). Metformin had no retained effect.",
    "Between-subject variability on CL and two-occasion between-occasion",
    "variability on bioavailability, ka and MTT; combined proportional",
    "(7.40%) and additive (0.935 mg/L) residual error."
  )
  reference <- paste(
    "Rossouw J, Wallis R, Kornfeld H, Singhal A, Maartens G, Wiesner L,",
    "Denti P, Wasmann RE. The effect of metformin on the pharmacokinetics of",
    "rifampicin, isoniazid, and pyrazinamide in adults with tuberculosis.",
    "Antimicrob Agents Chemother. 2026. doi:10.1128/aac.00748-26.",
    "Parameter estimates from Table 3; model equations from the",
    "pyrazinamide NONMEM control stream in supplementary section S4.",
    sep = " "
  )
  vignette <- "Rossouw_2026_metformin_first_line_tb_drugs"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "transit1"

  compartmentData <- list(
    transit1 = list(
      analyte = "pyrazinamide",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "pyrazinamide",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "pyrazinamide",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit4 = list(
      analyte = "pyrazinamide",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    depot = list(
      analyte = "pyrazinamide",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "pyrazinamide",
      units = "mg",
      specimen = "plasma",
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
        "Allometric size descriptor on CL and V with exponents 0.75 / 1,",
        "normalised to TVFFM = 45 kg as in the control stream. Fat-free",
        "mass fitted better than total body weight (dOFV -28.5). Cohort",
        "median 46.7 kg (IQR 41.1-51.8), Table 1."
      ),
      source_name = "FFM_KG"
    ),
    OCC = list(
      description = "Occasion index (1 or 2) for the between-occasion variability on bioavailability, ka and mean transit time",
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
    CONMED_METFORMIN = list(
      description = "Concomitant metformin: 1 = randomised to the adjunctive metformin arm, 0 = control arm",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "No effect on bioavailability was found. A metformin effect slowing",
        "ka improved the fit in forward inclusion (dOFV -6.12, P = 0.013)",
        "but failed the P < 0.01 backward-elimination criterion and is not",
        "in the final model (Results); its estimate is not reported."
      )
    ),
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
      "Fixed-dose combination tablets once daily (pyrazinamide 400 mg per",
      "tablet, with isoniazid 75 mg, rifampicin 150 mg and ethambutol",
      "275 mg) by South African weight band: 3 tablets at 38-54 kg, 4 at",
      "55-70 kg, 5 at 71 kg or more (1200, 1600 or 2000 mg pyrazinamide);",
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
      "19 and semi-intensive (pre-dose, 2, 6 h) in 59 participants; 5",
      "(1.6%) pyrazinamide concentrations below the LLOQ were handled by",
      "the M7+ method."
    )
  )

  ini({
    # Structural values are Table 3 and match the supplementary S4 control
    # stream's $THETA (3.88, 40.1, 3.45, 0.074, 0.424, 4 FIX).
    lcl <- log(3.88)
    label("Clearance at the reference fat-free mass of 45 kg (L/h)") # Table 3 clearance = 3.88 L/h (3.54-4.08); control stream THETA(1)
    lvc <- log(40.1)
    label("Volume of distribution at the reference fat-free mass of 45 kg (L)") # Table 3 central volume = 40.1 L (37.7-41.6); control stream THETA(2)
    lka <- log(3.45)
    label("First-order absorption rate constant from the absorption compartment (1/h)") # Table 3 ka = 3.45 1/h (2.56-4.15); control stream THETA(3)
    lmtt <- log(0.424)
    label("Mean transit time of the absorption transit chain (h)") # Table 3 'Mean transit time' = 0.424 (0.0638-0.511), unit printed as h-1; control stream THETA(7) = 0.424
    lntr <- fixed(log(4))
    label("Number of absorption transit compartments (unitless)") # Table 3 'Number of absorption transit compartments' = 4 fixed; control stream THETA(8) = 4 FIX
    lfdepot <- fixed(log(1))
    label("Oral bioavailability (unitless)") # Table 3 bioavailability = 1 fixed; control stream THETA(4) = 1 FIX

    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on clearance (unitless)") # Methods 'fixed allometric exponents (0.75 for clearances and 1 for volumes)'; control stream ALLMCL_FFM
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on volume (unitless)") # Methods; control stream ALLMV_FFM

    # Table 3 percentages are sqrt(exp(omega^2) - 1) of the control stream
    # $OMEGA variances: 0.0940 -> 31.4%, 0.0282 -> 16.9%, 0.653 -> 96.1%,
    # 2.10 -> 267%.
    etalcl ~ 0.0940
    label("Between-subject variability in CL (log-scale variance)") # Table 3 BSV clearance = 31.4%; control stream $OMEGA 0.0940
    etaiov_fdepot_1 ~ 0.0282
    label("Between-occasion variability in bioavailability, occasion 1 (log-scale variance)") # Table 3 BOV F = 16.9%; control stream $OMEGA 0.0282
    etaiov_fdepot_2 ~ fix(0.0282) # control stream $OMEGA BLOCK(1) SAME
    etaiov_ka_1 ~ 0.653
    label("Between-occasion variability in ka, occasion 1 (log-scale variance)") # Table 3 BOV Ka = 96.1%; control stream $OMEGA 0.653
    etaiov_ka_2 ~ fix(0.653) # control stream $OMEGA BLOCK(1) SAME
    etaiov_mtt_1 ~ 2.10
    label("Between-occasion variability in mean transit time, occasion 1 (log-scale variance)") # Table 3 BOV mean transit time = 267%; control stream $OMEGA 2.10
    etaiov_mtt_2 ~ fix(2.10) # control stream $OMEGA BLOCK(1) SAME

    # Control stream $ERROR: W = SQRT(ADD^2 + PROP^2) with ADD = THETA(6) +
    # 0.2 * LLOQ and LLOQ = 0.2 mg/L; Table 3 prints the sum.
    propSd <- 0.0740
    label("Proportional residual error (fraction)") # Table 3 proportional error = 7.40% (5.72-8.90); control stream THETA(5) = 0.074
    addSd <- 0.935
    label("Additive residual error (mg/L)") # Table 3 additive error = 0.935 mg/L (0.608-1.34); control stream THETA(6) = 0.895 plus 0.2 * 0.2
  })
  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2

    cl <- exp(lcl + etalcl) * (FFM / 45)^cov_ffm_cl
    vc <- exp(lvc) * (FFM / 45)^cov_ffm_vc
    ka <- exp(lka + iov_ka)
    mtt <- exp(lmtt + iov_mtt)
    ntr <- exp(lntr)
    fdepot <- exp(lfdepot + iov_fdepot)

    # Control stream ADVAN5: TRANSIT1 (dose) -> TRANSIT2 -> TRANSIT3 ->
    # TRANSIT4 -> ABS at KTR = (NN + 1) / MTT, then ABS -> CENTRAL at KA.
    ktr <- (ntr + 1) / mtt
    kel <- cl / vc

    d/dt(transit1) <- -ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(depot) <- ktr * transit4 - ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(transit1) <- fdepot

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
