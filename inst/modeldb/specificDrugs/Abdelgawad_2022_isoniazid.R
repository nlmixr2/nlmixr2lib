Abdelgawad_2022_isoniazid <- function() {
  description <- paste(
    "Two-compartment population PK model for oral isoniazid on the third day",
    "of standard first-line tuberculosis treatment (rifampicin / isoniazid /",
    "pyrazinamide / ethambutol fixed-dose combination tablets, weight-banded)",
    "in South African adults hospitalized with HIV-associated tuberculosis",
    "and in tuberculosis outpatients with or without HIV (Abdelgawad 2022).",
    "Absorption passes through a chain of 8 compartments (the dosing",
    "compartment plus 7 transit compartments at ktr = 8 / MTT, mean transit",
    "time 0.442 h) and leaves the last one at first-order ka 2.43 1/h;",
    "bioavailability is fixed to 1. NAT2 genotype was not available, so",
    "apparent clearance is a two-class mixture: 25.5 L/h in fast metabolizers",
    "(estimated proportion 64.5%) and 9.76 L/h in slow metabolizers. Central",
    "volume is 59.0 L, intercompartmental clearance 1.43 L/h and peripheral",
    "volume 30.7 L (from an estimated Vc/Vp ratio of 1.92). CL, Q and Vc are",
    "allometrically scaled on fat-free mass with fixed 0.75 / 1 exponents",
    "referenced to 43.5 kg; the deposited control stream applies the volume",
    "factor to Vp twice, so Vp scales with (FFM / 43.5)^2. No difference was",
    "found between hospitalized patients and outpatients. Random effects are",
    "between-subject variability on CL (25.3%) and between-occasion",
    "variability on bioavailability (34.9%), ka (122%) and MTT (99.7%),",
    "reported as log-scale omega standard deviations. Residual error is",
    "combined proportional (13.9%) plus additive (0.021 mg/L, fixed to 20% of",
    "the LLOQ)."
  )
  reference <- paste(
    "Abdelgawad N, Chirehwa M, Schutz C, Barr D, Ward A, Janssen S,",
    "Burton R, Wilkinson RJ, Shey M, Wiesner L, McIlleron H, Maartens G,",
    "Meintjes G, Denti P. Pharmacokinetics of antitubercular drugs in",
    "patients hospitalized with HIV-associated tuberculosis: a population",
    "modeling analysis. Wellcome Open Res. 2022;7:72 (version 3, published",
    "1 March 2024). doi:10.12688/wellcomeopenres.17660.3.",
    "Parameter estimates from Table 3; structure from the final NONMEM",
    "control stream INH.mod deposited by the authors at",
    "https://github.com/noha-abdelgawad/PMX-TB-Models",
    "(Project.KDHTB.Hospitalized).",
    "Fat-free mass follows Janmahasatian et al. (2005)",
    "Clin Pharmacokinet 44(10):1051-1065 doi:10.2165/00003088-200544100-00004.",
    sep = " "
  )
  vignette <- "Abdelgawad_2022_antitubercular_hospitalized"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    transit6 = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    transit7 = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "isoniazid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "isoniazid", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    OCC = list(
      description = "Occasion: 1 = doses before the PK day and the predose sample; 2 = the observed PK-day dose and its samples",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Selects the between-occasion etas on bioavailability, ka and MTT.",
        "Methods: 'There were two occasions per patient.' Control stream",
        "$ABBREVIATED REPLACE ETA(OCC_BIO)=ETA(,7 to 8 by 1) etc."
      ),
      source_name = "OCC"
    ),
    FFM = list(
      description = "Fat-free mass (Janmahasatian et al. 2005), from body weight, height and sex",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling referenced to 43.5 kg (control stream",
        "TVFFM = 43.5): CL and Q with exponent 0.75, Vc with exponent 1, and",
        "Vp with exponent 2 because the control stream writes",
        "TVV3 = (TVV/TVVRATIO)*ALLMVFFM with TVV already scaled by ALLMVFFM.",
        "FFM was preferred over total body weight (dOFV -24.9 versus -15.5)."
      ),
      source_name = "FFM"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 108,
    n_studies = 1,
    age_range = "19-77 years (median 37)",
    weight_range = "35-88 kg (median 56)",
    ffm_median = "43 kg (IQR 38-49)",
    sex_female_pct = 40,
    race_ethnicity = "Not reported; South African cohort",
    disease_state = paste(
      "Pulmonary or extrapulmonary tuberculosis. 60 adults hospitalized with",
      "HIV-associated tuberculosis at Khayelitsha Hospital (49 survived and",
      "11 died within 12 weeks) and 48 tuberculosis outpatients (29",
      "HIV-positive) from the same catchment area."
    ),
    dose_range = paste(
      "Weight-banded fixed-dose combination tablets (150 / 75 / 400 / 275 mg",
      "rifampicin / isoniazid / pyrazinamide / ethambutol): 2 tablets for",
      "30-37 kg, 3 for 38-54 kg, 4 for 55-70 kg and 5 above 70 kg, once",
      "daily (225-375 mg isoniazid)."
    ),
    regions = "South Africa (Cape Town)",
    nat2_phenotype = "Not genotyped; mixture model estimated 64.5% fast metabolizers",
    notes = paste(
      "Plasma sampled on the third day of treatment, predose and 1, 2.5, 4,",
      "6 and 8 h post-dose, after an overnight fast; 632 isoniazid",
      "concentrations, 13.9% below the LLOQ of 0.105 mg/L. Baseline",
      "characteristics in Table 2."
    )
  )

  ini({
    # Point estimates are Table 3 (95% CI from a 500-sample bootstrap); the
    # deposited control stream INH.mod carries the same values to more
    # significant figures.
    lcl_mix1 <- log(25.5)
    label("Apparent clearance CL/F of fast metabolizers (mixture class 1) at 43.5 kg fat-free mass (L/h)") # Table 3 'Clearance of fast metabolizers' = 25.5 L/h (22.7-28.7); control stream $THETA 25.5488 ; 4 CL_FAST
    lcl_mix2 <- log(9.76)
    label("Apparent clearance CL/F of slow metabolizers (mixture class 2) at 43.5 kg fat-free mass (L/h)") # Table 3 'Clearance of slow metabolizers' = 9.76 L/h (8.28-11.2); control stream $THETA 9.76422 ; 5 CL_SLOW
    p_cohort1 <- 0.645
    label("Probability of belonging to the fast-metabolizer class (fraction)") # Table 3 'Proportion of fast NAT2 metabolizers' = 64.5% (54.4-75.8); control stream $MIX P(1) = THETA(3) = 0.645125
    lvc <- log(59.0)
    label("Apparent central volume Vc/F at 43.5 kg fat-free mass (L)") # Table 3 isoniazid V = 59.0 L (54.7-64.2); control stream $THETA 59.0219 ; 6 V
    lq <- log(1.43)
    label("Apparent intercompartmental clearance Q/F at 43.5 kg fat-free mass (L/h)") # Table 3 Q = 1.43 L/h (0.874-2.14); control stream TVQ = EXP(THETA(2)) with $THETA 0.35836 ; 2 Q [LOG], exp(0.35836) = 1.431
    lvp <- log(30.7)
    label("Apparent peripheral volume Vp/F at 43.5 kg fat-free mass (L)") # Table 3 Vp = 30.7 L (25.9-37.1), footnote c 'calculated from the estimated Vratio (Vc/Vp) and Vc'; control stream $THETA 0.653065 ; 1 VRATIO [LOG], 59.0219 / exp(0.653065) = 30.72
    lka <- log(2.43)
    label("Absorption rate constant ka (1/h)") # Table 3 isoniazid ka = 2.43 1/h (1.80-6.50); control stream $THETA 2.42706 ; 8 KA
    lmtt <- log(0.442)
    label("Mean transit time MTT, defined by ktr = 8 / MTT (h)") # Table 3 isoniazid MTT = 0.442 h (0.266-0.781); control stream $THETA 0.441855 ; 9 MTT
    lfdepot <- fixed(log(1))
    label("Oral bioavailability F (fraction)") # Table 3 'Bioavailability, F (%)' = 100 fixed; control stream $THETA 1 FIX ; 7 BIO

    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on CL (unitless)") # control stream ALLMCLFFM = (FFM/TVFFM)**0.75
    cov_ffm_q <- fixed(0.75)
    label("Allometric exponent of fat-free mass on Q (unitless)") # control stream TVQ = EXP(THETA(2))*ALLMCLFFM
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on Vc (unitless)") # control stream TVV = THETA(6) *ALLMVFFM
    cov_ffm_vp <- fixed(2)
    label("Allometric exponent of fat-free mass on Vp (unitless)") # control stream TVV3 = (TVV/TVVRATIO)*ALLMVFFM, with TVV already multiplied by ALLMVFFM

    # Random effects. Table 3 percentages are log-scale omega SDs:
    # sqrt(0.0642373) = 0.253, sqrt(0.122052) = 0.349, sqrt(1.48417) = 1.218,
    # sqrt(0.994496) = 0.997. Between-subject variability on V, Q, Vp,
    # bioavailability, ka and MTT is $OMEGA 0 FIX and is omitted.
    etalcl ~ 0.0642373 # Table 3 BSV CL = 25.3% (17.2-33.4); control stream $OMEGA 0.0642373 ; 1 BSV CL

    etaiov_fdepot_1 ~ 0.122052 # Table 3 BOV bioavailability = 34.9% (26.6-40.3); control stream $OMEGA BLOCK(1) 0.122052 ; 7,8 BOVBIO
    etaiov_fdepot_2 ~ fix(0.122052) # control stream $OMEGA BLOCK(1) SAME
    etaiov_ka_1 ~ 1.48417 # Table 3 BOV ka = 122% (84.0-186); control stream $OMEGA BLOCK(1) 1.48417 ; 9,10 BOVKA
    etaiov_ka_2 ~ fix(1.48417) # control stream $OMEGA BLOCK(1) SAME
    etaiov_mtt_1 ~ 0.994496 # Table 3 BOV MTT = 99.7% (45.9-172); control stream $OMEGA BLOCK(1) 0.994496 ; 12,13 BOVMTT
    etaiov_mtt_2 ~ fix(0.994496) # control stream $OMEGA BLOCK(1) SAME

    propSd <- 0.139
    label("Proportional residual error (fraction)") # Table 3 isoniazid proportional error = 13.9% (12.0-16.4); control stream $THETA 0.138966 ; 13 PROP
    addSd <- fixed(0.021)
    label("Additive residual error (mg/L)") # Table 3 additive error = 0.021 fixed, footnote g; control stream ADD = 0.2*LLOQ + THETA(14) with LLOQ = 0.105 and THETA(14) = 0 FIX
  })
  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2

    allm_cl <- (FFM / 43.5)^cov_ffm_cl
    allm_q <- (FFM / 43.5)^cov_ffm_q
    allm_vc <- (FFM / 43.5)^cov_ffm_vc
    allm_vp <- (FFM / 43.5)^cov_ffm_vp

    # Control stream $MIX: P(1) = THETA(3) fast, P(2) = 1 - THETA(3) slow,
    # with one shared BSV eta on CL. mix() draws the class per subject; a
    # 'mixest' data column (1 = fast, 2 = slow) pins it.
    cl <- mix(
      exp(lcl_mix1 + etalcl) * allm_cl, p_cohort1,
      exp(lcl_mix2 + etalcl) * allm_cl
    )
    vc <- exp(lvc) * allm_vc
    q <- exp(lq) * allm_q
    vp <- exp(lvp) * allm_vp
    ka <- exp(lka + iov_ka)
    mtt <- exp(lmtt + iov_mtt)
    fdepot <- exp(lfdepot + iov_fdepot)

    # Control stream KTR = (NN+1)/MTT with NN = 7 FIX: 7 transfers at ktr,
    # then the 8th compartment (the control stream's ABS) empties into
    # central at ka. Table 3 reports the chain as '8 fixed'.
    ktr <- (7 + 1) / mtt
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(transit5) <- ktr * transit4 - ktr * transit5
    d/dt(transit6) <- ktr * transit5 - ktr * transit6
    d/dt(transit7) <- ktr * transit6 - ka * transit7
    d/dt(central) <- ka * transit7 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
