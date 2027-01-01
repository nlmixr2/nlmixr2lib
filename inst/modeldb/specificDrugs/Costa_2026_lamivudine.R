Costa_2026_lamivudine <- function() {
  description <- "One-compartment population PK model with first-order absorption, an absorption lag time, formulation-specific absolute bioavailability, estimated allometric weight exponents and a sigmoid postmenstrual-age maturation function on clearance for oral and intravenous lamivudine in term neonates, infants, children and adolescents (HIV-exposed neonates and children living with HIV-1; IMPAACT 2019, PETITE and five earlier paediatric studies) (Costa 2026)"
  reference <- paste(
    "Costa ACC, Lin YW, Chandasana H, Collins J, Bekker A, Cressey TR,",
    "Brooks KM, Deprez I, Cheung SYA, Bush M, Mehta R; IMPAACT 2019 Team and",
    "PETITE study Team. Population pharmacokinetic analysis of lamivudine (3TC)",
    "in HIV-exposed neonates and pediatric participants living with HIV-1 from",
    "the IMPAACT 2019 and PETITE studies.",
    "Antimicrob Agents Chemother. 2026. doi:10.1128/aac.00701-26.",
    "Final NONMEM control stream in the supplemental material (aac.00701-26-s0001.docx).",
    sep = " "
  )
  vignette <- "Costa_2026_lamivudine"
  dosing <- c("depot", "central")
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects on CL (estimated exponent 0.701) and V (estimated exponent 0.818) normalised to 18.2 kg (Costa 2026 Table 3 and Supplementary Methods; control stream CLW = (WGHT/18.2)**THETA(6), VWT = (WGHT/18.2)**THETA(7)). Pooled range 2.27-65.7 kg (Table 2).",
      source_name = "WGHT"
    ),
    AGE = list(
      description = "Postnatal age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Drives the sigmoid maturation of CL through postmenstrual age computed as PMA (weeks) = AGE * 52 + 40 (control stream 'PMA = AGE*52 + 40'; Supplementary Methods 'postnatal age x 52 + 40'), i.e. every participant is treated as born at 40 weeks gestation; the GA column in the dataset is not used by the model. Pooled range 0.0137 (about 5 days) to 19.1 years (Table 2).",
      source_name = "AGE"
    ),
    FORM_SOLUTION = list(
      description = "Oral-solution formulation indicator (1 = lamivudine oral solution, 0 = solid oral dosage form: film-coated or scored tablet, capsule or dispersible tablet)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (solid oral dosage form; absolute bioavailability 0.642)",
      notes = "The control stream column FORM is coded 0 = solution, 1 = tablet ('F1 = (1-FORM)*FSOL + FTAB*FORM'), so FORM_SOLUTION = 1 - FORM. Absolute bioavailability is 0.493 for the oral solution and 0.642 for tablets, capsules and dispersible tablets (Costa 2026 Table 3). Applies to oral doses into depot only; intravenous doses go into central with F = 1 (control stream 'IF (ROUTE.EQ.0) F1 = 1').",
      source_name = "FORM"
    ),
    OCC = list(
      description = "Integer-valued occasion indicator (1, 2 or 3) for inter-occasion variability on CL, V and Ka",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Occasions are distinct PK sampling visits (for example the two intensive sampling periods 10 to 14 days apart in PETITE), capped at three per participant (Costa 2026 Methods). The control stream decodes OCC into OCC1-OCC3 and applies $OMEGA BLOCK(1) SAME, so the three occasions share one variance per parameter. Records with OCC outside 1-3 receive no IOV.",
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "lamivudine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lamivudine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 289L,
    n_studies = 7L,
    n_observations = 3786L,
    age_range = "0.0137 (about 5 days) to 19.1 years (median 5.42 years)",
    weight_range = "2.27-65.7 kg (median 17.2 kg)",
    sex_female_pct = 49.1,
    disease_state = "Children and adolescents living with HIV-1 (ARROW, PENTA13, PENTA15, NUCA2002, NUCA2005, IMPAACT 2019) and term HIV-exposed neonates (PETITE)",
    dose_range = "Oral solution (4 mg/kg twice daily or 8 mg/kg once daily), scored or film-coated tablets and capsules (75-300 mg/day by weight band), the ABC/DTG/3TC dispersible tablet or tablet (90-300 mg once daily by weight band, IMPAACT 2019), the generic ABC-3TC dispersible tablet in neonates (15 mg single dose or once daily, PETITE), and 1-h intravenous infusions (0.5-10 mg/kg, NUCA2002)",
    notes = "Pooled analysis of the five studies of the earlier paediatric lamivudine model (210 participants, 4 months to 19 years) with IMPAACT 2019 (n = 55, 1 to <12 years, 8.15-39.3 kg) and PETITE (n = 24 term neonates, 2.27-4.00 kg, 5-14 days at first dose) (Costa 2026 Table 2 and Table S1). 24 neonates (8.3%) were younger than 1 month. 460 below-LOQ concentrations (10.8%) were excluded."
  )

  ini({
    # Structural parameters for a reference individual weighing 18.2 kg
    # (Costa 2026 Table 3 footnote a). FMAT at 18.2 kg (about 5 years,
    # PMA about 300 weeks) is effectively 1, so lcl is the mature value.
    lcl <- log(8.90)
    label("Clearance CL at WT = 18.2 kg, fully mature (L/h)") # Table 3 CL = 8.90 L/h (%RSE 4.25)
    lvc <- log(23.0)
    label("Volume of distribution V at WT = 18.2 kg (L)") # Table 3 V = 23.0 L (%RSE 4.33)
    lka <- log(1.60)
    label("Absorption rate constant Ka (1/h)") # Table 3 KA = 1.60 1/h (%RSE 7.76)
    ltlag <- log(0.290)
    label("Absorption lag time (h)") # Table 3 ALAG = 0.290 h (%RSE 3.48)

    # Absolute bioavailability relative to intravenous administration.
    lfdepot <- log(0.642)
    label("Absolute bioavailability, tablet / capsule / dispersible tablet (fraction)") # Table 3 'F, FCT or DT' = 0.642 (%RSE 3.91)
    lfdepot_sol <- log(0.493)
    label("Absolute bioavailability, oral solution (fraction)") # Table 3 'F, solution' = 0.493 (%RSE 3.78)

    # Estimated allometric exponents (Results 'Estimation of allometric exponents ... retained').
    cov_wt_cl <- 0.701
    label("Power exponent of body weight on CL, reference 18.2 kg (unitless)") # Table 3 'WT effect on CL (exponent)' = 0.701 (%RSE 8.46)
    cov_wt_vc <- 0.818
    label("Power exponent of body weight on V, reference 18.2 kg (unitless)") # Table 3 'WT effect on V (exponent)' = 0.818 (%RSE 5.62)

    # Sigmoid Emax maturation of CL on postmenstrual age in weeks.
    ltmat50 <- log(51.4)
    label("Postmenstrual age at 50% CL maturation, TM50 (week)") # Table 3 TM50 = 51.4 weeks (%RSE 6.83)
    lhill_cl <- log(4.81)
    label("Hill coefficient of the CL maturation function (unitless)") # Table 3 Hill = 4.81 (%RSE 28.2)

    # Inter-individual variability; Table 3 reports variances (omega^2) with
    # the CV% = sqrt(exp(omega^2) - 1) in parentheses. Diagonal $OMEGA.
    etalcl ~ 0.0771 # Table 3 'IIV on CL' = 0.0771 (28.3% CV)
    etalvc ~ 0.0983 # Table 3 'IIV on V' = 0.0983 (32.1% CV)
    etalka ~ 0.609 # Table 3 'IIV on KA' = 0.609 (91.6% CV)

    # Inter-occasion variability, one variance per parameter shared across the
    # three occasions (control stream $OMEGA BLOCK(1) SAME; Table 3 footnote).
    etaiov_cl_1 ~ 0.0634 # Table 3 'IOV on CL' = 0.0634 (25.6% CV)
    etaiov_cl_2 ~ fixed(0.0634) # same variance as occasion 1 (BLOCK(1) SAME)
    etaiov_cl_3 ~ fixed(0.0634) # same variance as occasion 1 (BLOCK(1) SAME)
    etaiov_ka_1 ~ 0.284 # Table 3 'IOV on KA' = 0.284 (57.3% CV)
    etaiov_ka_2 ~ fixed(0.284) # same variance as occasion 1 (BLOCK(1) SAME)
    etaiov_ka_3 ~ fixed(0.284) # same variance as occasion 1 (BLOCK(1) SAME)
    etaiov_vc_1 ~ 0.0351 # Table 3 'IOV on V' = 0.0351 (18.9% CV)
    etaiov_vc_2 ~ fixed(0.0351) # same variance as occasion 1 (BLOCK(1) SAME)
    etaiov_vc_3 ~ fixed(0.0351) # same variance as occasion 1 (BLOCK(1) SAME)

    # Residual error: W = SQRT(THETA(12)**2 + (IPRED*THETA(5))**2) with
    # $SIGMA 1 FIX, so both thetas are standard deviations combined in quadrature.
    addSd <- 0.0563
    label("Additive residual error SD (mg/L)") # Table 3 'Additive error (mg/L)' = 0.0563 (%RSE 2.60)
    propSd <- 0.278
    label("Proportional residual error SD (fraction)") # Table 3 'Proportional error' = 0.278 (%RSE 1.02)
  })

  model({
    # Occasion indicators (control stream OCC1-OCC3).
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 + oc3 * etaiov_ka_3
    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2 + oc3 * etaiov_vc_3

    # Maturation on postmenstrual age in weeks; postnatal age in years plus a
    # fixed 40-week gestation (control stream PMA = AGE*52 + 40).
    pma <- AGE * 52 + 40
    tm50_cl <- exp(ltmat50)
    hill_cl <- exp(lhill_cl)
    fmat <- pma^hill_cl / (pma^hill_cl + tm50_cl^hill_cl)

    # Individual parameters; allometric reference 18.2 kg.
    cl <- exp(lcl + etalcl + iov_cl) * (WT / 18.2)^cov_wt_cl * fmat
    vc <- exp(lvc + etalvc + iov_vc) * (WT / 18.2)^cov_wt_vc
    ka <- exp(lka + etalka + iov_ka)
    tlag <- exp(ltlag)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Oral doses go into depot; intravenous doses go into central with F = 1.
    f(depot) <- exp(lfdepot * (1 - FORM_SOLUTION) + lfdepot_sol * FORM_SOLUTION)
    alag(depot) <- tlag

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
