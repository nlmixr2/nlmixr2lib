Kawuma_2022_dolutegravir <- function() {
  description <- "Two-compartment population PK model for dolutegravir with lagged first-order absorption in healthy volunteers, quantifying the drug-drug interaction with rifampicin (+144% on clearance), with allometric weight scaling, a male-sex effect on ka and a fed-versus-fasted absorption lag time"
  reference <- paste(
    "Kawuma AN, Wasmann RE, Dooley KE, Boffito M, Maartens G, Denti P.",
    "Population pharmacokinetic model and alternative dosing regimens for",
    "dolutegravir coadministered with rifampicin. Antimicrob Agents",
    "Chemother. 2022;66(6):e00215-22. doi:10.1128/aac.00215-22.",
    "Model structure follows the NONMEM control stream in the paper's",
    "Supplemental File 1; parameter values are the final estimates of",
    "Table 2.",
    sep = " "
  )
  vignette <- "Kawuma_2022_dolutegravir"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling on CL, Q, Vc and Vp with a reference weight of 70 kg (Table 2 footnote b); exponents fixed at 0.75 for the clearances and 1 for the volumes (Methods, 'Pharmacokinetic analysis'). Total body weight was retained over fat-free mass, which did not describe the data any better (Results). The supplementary control stream does not contain the allometric terms, but the text, Table 2 and the weight-stratified simulations of Table 3 all require them; see the vignette.",
      source_name = "WT"
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male) in the canonical register; the SOURCE paper's reference category is FEMALE",
      notes = "The control stream multiplies ka by THETA(12) when SEX = 1, and Table 2 labels the effect 'Male sex on ka (%)' = -43.0, so the source reference category is female and the printed typical ka of 1.61 /h belongs to women. The effect is applied to the complement, ka * (1 + cov_sexf_ka * (1 - SEXF)), as in Kawuma_2023_dolutegravir.R.",
      source_name = "SEX (1 = male)"
    ),
    CONMED_RIFAMPICIN = list(
      description = "Concomitant rifampicin coadministration indicator, 1 = dolutegravir taken with rifampicin 600 mg once daily, 0 = dolutegravir alone",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no rifampicin)",
      notes = "Control-stream column RIFAMPICIN; CL is multiplied by THETA(10) when RIFAMPICIN = 1. Rifampicin 600 mg once daily was given for at least 7 days before each sampling visit (RADIO: 14 days of rifampicin alone first), so the estimate describes steady-state induction of UGT1A1, CYP3A4, P-glycoprotein and BCRP. No rifampicin effect on bioavailability was found.",
      source_name = "RIFAMPICIN"
    ),
    FED = list(
      description = "Fed-versus-fasted dose-record indicator, 1 = dose taken after a meal, 0 = dose taken fasted",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = "The control stream selects the lag time by study (STUDY 1 = NCT01231542 -> THETA(7); STUDY 2 = RADIO -> THETA(11)). The two studies are perfectly confounded with prandial state (NCT01231542 dosed after an overnight fast, RADIO after a standard breakfast), and the authors attribute the difference to food (Results and Discussion) and simulate fasted dosing with the NCT01231542 lag time (Figure 3 caption), so the lag time is indexed by FED as in Kawuma_2023_dolutegravir.R.",
      source_name = "STUDY (2 = RADIO = fed, 1 = NCT01231542 = fasted)"
    ),
    STUDY_RADIO = list(
      description = "RADIO study indicator, 1 = record from the RADIO healthy-volunteer study, 0 = record from NCT01231542",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NCT01231542)",
      notes = "Selects the study-specific assay LLOQ that sets the floor of the additive residual error: the control stream computes ADD = THETA(6) + 0.2 * LLOQ with LLOQ = 0.02 mg/L for STUDY 1 (NCT01231542, LC-MS/MS) and 0.05 mg/L for STUDY 2 (RADIO, UHPLC-UV), matching Table 2 footnote d. Perfectly confounded with FED in the source data; kept separate because it carries a bioanalytical, not a physiological, contrast.",
      source_name = "STUDY (2 = RADIO)"
    ),
    OCC = list(
      description = "Integer-valued occasion indicator for between-occasion-variability multiplexing",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "An occasion is 'a dosing event leading to at least one observation'; each pharmacokinetic sampling visit has a predose occasion and a postdose occasion (Methods). The control stream carries two occasion slots, OCC = 1 and OCC = 2, with a common variance per absorption parameter ($OMEGA BLOCK(1) SAME); records with any other OCC value get no between-occasion deviation, as in the control stream.",
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "dolutegravir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "dolutegravir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dolutegravir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 41L,
    n_studies = 2L,
    n_observations = 817L,
    age_median = "43 years",
    age_range = "31-50 years (interquartile range)",
    weight_median = "81.5 kg",
    weight_range = "69.5-88.6 kg (interquartile range)",
    sex_female_pct = 32,
    disease_state = "healthy HIV-negative volunteers",
    dose_range = "dolutegravir 50 mg once daily, 50 mg twice daily and 100 mg once daily, alone or with rifampicin 600 mg once daily",
    regions = "United Kingdom (RADIO, London) and United States (NCT01231542, Baltimore MD)",
    notes = "Results: 41 volunteers (68% male), 16 in RADIO and 25 in NCT01231542 (12 in arm A, 13 in arm B), contributing 817 dolutegravir plasma concentrations, none below the LLOQ. Concentrations taken during rifabutin coadministration (arm B, weeks 2-3) were excluded; they were modelled later in Kawuma_2023_dolutegravir.R. Per-study demographics in Table 1. The 63 INSPIRING participants with HIV-associated tuberculosis were used only for external validation (Figure 2), where the model slightly under-predicted trough concentrations."
  )

  ini({
    # =========================================================================
    # Structural parameters: apparent (oral) values for a typical 70 kg woman,
    # from Table 2 'Typical value (95% CI)' (non-parametric bootstrap, n = 500).
    # =========================================================================
    lcl <- log(1.03)
    label("Apparent clearance CL/F (L/h)")
    # Table 2 row 'CL (L/h)' = 1.03 (0.922, 1.15); control stream THETA(1)

    lvc <- log(12.7)
    label("Apparent central volume of distribution Vc/F (L)")
    # Table 2 row 'Vc (L)' = 12.7 (10.6, 14.4); control stream THETA(2)

    lq <- log(0.883)
    label("Apparent inter-compartmental clearance Q/F (L/h)")
    # Table 2 row 'Q (L/h)' = 0.883 (0.467, 1.64); control stream THETA(9)

    lvp <- log(3.85)
    label("Apparent peripheral volume of distribution Vp/F (L)")
    # Table 2 row 'Vp (L)' = 3.85 (2.89, 5.72); control stream THETA(8)

    lka <- log(1.61)
    label("Absorption rate constant ka in women (1/h)")
    # Table 2 row 'ka (h-1)' = 1.61 (1.04, 2.87); control stream THETA(3).
    # The sex effect (THETA(12)) applies when SEX = 1 (male), so this is the
    # typical value for a woman.

    lfdepot <- fixed(log(1))
    label("Relative bioavailability (unitless)")
    # Table 2 row 'Relative bioavailability' = 1 fixed; control stream
    # '$THETA 1 FIX ; 4 BIOAVAILABILITY'

    ltlag <- log(0.185)
    label("Absorption lag time under fasted dosing (h)")
    # Table 2 row 'Absorption lag time in NCT01231542 study (h)' = 0.185
    # (0.00185, 0.406); control stream THETA(7), STUDY = 1. NCT01231542 dosed
    # after an overnight fast (Methods).

    # =========================================================================
    # Covariate effects.
    # =========================================================================
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent on the clearance parameters (unitless)")
    # Methods 'Pharmacokinetic analysis': 'The allometric exponents for
    # clearance and volume parameters were fixed at 0.75 and 1, respectively';
    # Table 2 footnote b (70 kg reference, on CL, Q, Vc and Vp).

    cov_wt_vc <- fixed(1)
    label("Allometric exponent on the volume parameters (unitless)")
    # Methods (fixed at 1 for volume parameters); Table 2 footnote b.

    cov_fed_tlag <- log(0.984 / 0.185)
    label("Log-ratio of the fed to the fasted absorption lag time (unitless)")
    # Table 2 rows 'Absorption lag time in RADIO study (h)' = 0.984 (0.579,
    # 1.44) and 'Absorption lag time in NCT01231542 study (h)' = 0.185;
    # control stream THETA(11) for STUDY = 2. RADIO dosed after a standard
    # breakfast (Methods). exp(ltlag + cov_fed_tlag) = 0.984 h exactly.

    cov_rifampicin_cl <- 1.44
    label("Fractional increase in CL/F with rifampicin coadministration (unitless)")
    # Table 2 row 'Rifampicin coadministration on CL (%)' = +144 (+126, +161);
    # Results 'Rifampicin coadministration increased dolutegravir clearance by
    # 144%'. Control stream multiplies CL by THETA(10) = 1 + 1.44 = 2.44.

    cov_sexf_ka <- -0.43
    label("Fractional change in ka in men relative to the female reference (unitless)")
    # Table 2 row 'Male sex on ka (%)' = -43.0 (-23.5, -60.1); Results 'Males
    # had a 43% lower absorption rate constant'. Control stream multiplies KA
    # by THETA(12) = 0.57 when SEX = 1; applied here to (1 - SEXF).

    # =========================================================================
    # Random effects. Table 2 footnote c: log-normal, '%CV = sqrt(omega^2) x
    # 100', so the variance is (CV% / 100)^2.
    # =========================================================================
    etalcl ~ 0.063504
    # Table 2 row 'CL' BSV = 25.2 (14.5, 36.0) %CV; 0.252^2 = 0.063504

    # Between-occasion variability on the three absorption parameters. The
    # control stream has two occasion slots per parameter with
    # $OMEGA BLOCK(1) SAME; occasion 2 is fixed to the occasion-1 variance.
    etaiov_fdepot_1 ~ 0.186624
    # Table 2 row 'Relative bioavailability' BOV = 43.2 (35.9, 51.0) %CV;
    # 0.432^2 = 0.186624
    etaiov_fdepot_2 ~ fix(0.186624) # SAME-equivalent: equal to the occasion-1 variance

    etaiov_tlag_1 ~ 0.209764
    # Table 2 row 'Absorption lag time in NCT01231542 study' BOV = 45.8 (14.4,
    # 83.7) %CV; 0.458^2 = 0.209764. One BOVLAG eta is shared by both studies
    # in the control stream.
    etaiov_tlag_2 ~ fix(0.209764) # SAME-equivalent: equal to the occasion-1 variance

    etaiov_ka_1 ~ 0.303601
    # Table 2 row 'ka' BOV = 55.1 (33.4, 71.7) %CV; 0.551^2 = 0.303601
    etaiov_ka_2 ~ fix(0.303601) # SAME-equivalent: equal to the occasion-1 variance

    # =========================================================================
    # Residual error. Control stream: W = SQRT(ADD**2 + PROP**2) with
    # PROP = IPRED * THETA(5) and ADD = THETA(6) + 0.2 * LLOQ.
    # =========================================================================
    propSd <- 0.0883
    label("Proportional residual error (fraction)")
    # Table 2 row 'Proportional error (%)' = 8.83 (7.43, 9.91); THETA(5)

    addSd <- 0.0318
    label("Additive residual error above the 20% LLOQ floor (mg/L)")
    # Table 2 row 'Additive error (mg/L)' = 0.0318 (0.000318, 0.0742) + 20%
    # LLOQ; THETA(6). The study-specific 0.2 x LLOQ term is added in model().
  })

  model({
    # 1. Multiplex the between-occasion etas onto the absorption parameters.
    #    Only OCC = 1 and OCC = 2 carry a deviation, as in the control stream.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2
    iov_tlag <- oc1 * etaiov_tlag_1 + oc2 * etaiov_tlag_2
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2

    # 2. Individual parameters. Allometric scaling on all four disposition
    #    parameters with a 70 kg reference.
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl *
      (1 + cov_rifampicin_cl * CONMED_RIFAMPICIN)
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_cl
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc
    ka <- exp(lka + iov_ka) * (1 + cov_sexf_ka * (1 - SEXF))
    tlag <- exp(ltlag + cov_fed_tlag * FED + iov_tlag)
    fdepot <- exp(lfdepot + iov_fdepot)

    # 3. Micro-constants (ADVAN4 TRANS1: K, K23, K32).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment disposition with first-order absorption.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central -
      k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot
    alag(depot) <- tlag

    # 5. Observation: dose in mg over volume in L gives mg/L.
    Cc <- central / vc

    # Assay LLOQ: 0.02 mg/L for NCT01231542 and 0.05 mg/L for RADIO (control
    # stream $ERROR; Table 2 footnote d). The additive SD is THETA(6) plus 20%
    # of the study LLOQ, combined with the proportional SD as
    # sqrt(add^2 + prop^2), which is nlmixr2's default combined2 form.
    lloq <- 0.02 * (1 - STUDY_RADIO) + 0.05 * STUDY_RADIO
    addSd_study <- addSd + 0.2 * lloq
    Cc ~ add(addSd_study) + prop(propSd)
  })
}
