Kang_2026_abacavir <- function() {
  description <- "Two-compartment oral population PK model with first-order absorption and elimination for abacavir in term neonates, infants and children (0.0137-13.3 years) with or exposed to HIV-1 (Kang 2026): estimated allometric weight exponents shared by CL/F and Q/F and by Vc/F and Vp/F, a sigmoid postmenstrual-age maturation of CL/F with fixed TM50 and Hill, an exponential rise-to-maximum of the absorption rate constant with postnatal age, ARROW PK Substudy Part 2 relative bioavailability by formulation, and inter-occasion variability on CL/F"
  reference <- paste(
    "Kang W, Lin YW, Chandasana H, Collins J, Bekker A, Cressey TR, Brooks KM,",
    "Deprez I, Cheung SYA, Bush M, Mehta R; IMPAACT 2019 Team and PETITE Team.",
    "Population pharmacokinetic modeling of abacavir in HIV-exposed neonates and",
    "children with HIV-1 using data from the IMPAACT 2019 and PETITE studies.",
    "Antimicrob Agents Chemother. 2026. doi:10.1128/aac.00702-26.",
    "PMID 42975412; PMCID PMC13826003.",
    sep = " "
  )
  vignette <- "Kang_2026_abacavir"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects with reference weight 15.7 kg (Kang 2026 Table 4 footnote 'WTref is the reference body weight (15.7 kg)'). One estimated exponent (0.859) is shared by CL/F and Q/F and a second (1.29) by Vc/F and Vp/F. Analysis range 2.27-60.5 kg (Table 3).",
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational age at birth plus postnatal age)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Drives the sigmoid maturation of CL/F, FMAT = PMA^Hill / (PMA^Hill + TM50^Hill) with TM50 = 56.5 weeks and Hill = 4.44 (Kang 2026 'Model development and covariate evaluation' and Table 4). Declared in WEEKS here, as the source equation is written in weeks (see the PAGE register entry). Kang 2026 does not say how PMA was assigned to the older children, whose gestational age is not reported; the vignette uses postnatal age + 40 weeks. FMAT exceeds 0.99 by about 2.5 years of postnatal age, so the choice matters only in neonates and young infants. Time-varying.",
      source_name = "PMA"
    ),
    PNA = list(
      description = "Postnatal age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = "Drives the absorption rate constant KA = KAbase + KAmax * (1 - exp(-KAtau * AGEWEEK)), where AGEWEEK is postnatal age in weeks (Kang 2026 'Model development and covariate evaluation' and Table 4 footnote). Supplied in the canonical months; model() recovers weeks with PNA * 30.4375 / 7. Time-varying.",
      source_name = "AGEWEEK"
    ),
    STUDY_ARROW_PART2 = list(
      description = "ARROW PK Substudy Part 2 study indicator (1 = record from ARROW PK Substudy Part 2, 0 = any other pooled study, including IMPAACT 2019 and PETITE)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all pooled studies other than ARROW PK Substudy Part 2; relative bioavailability 1)",
      notes = "Study-specific relative bioavailability retained from the predecessor model to account for unusually high abacavir exposures after both the oral solution and the tablet in ARROW PK Substudy Part 2 (Kang 2026 Table 4 footnote a). Applied jointly with FORM_SOLUTION: 1.43 for the film-coated / dispersible tablet and 1.52 for the oral solution (Table 4).",
      source_name = "F1 study term"
    ),
    FORM_SOLUTION = list(
      description = "Oral-solution formulation indicator (1 = abacavir oral solution, 0 = film-coated or dispersible tablet)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (solid oral dosage form)",
      notes = "Used only together with STUDY_ARROW_PART2 to select between the two ARROW PK Substudy Part 2 relative-bioavailability estimates (Kang 2026 Table 4). Outside that substudy the model applies no formulation effect, so this covariate has no effect when STUDY_ARROW_PART2 = 0.",
      source_name = "F1 formulation term"
    ),
    OCC = list(
      description = "Integer-valued occasion indicator for inter-occasion variability on CL/F",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Kang 2026 Table 4 lists three occasions sharing one IOV variance on CL/F (the NONMEM $OMEGA BLOCK(1) SAME idiom): OCC1 = intensive PK, OCC2 = sparse PK Week 4, OCC3 = sparse PK Week 12. Records with OCC outside 1-3 receive no IOV. Set OCC = 1 for every record to simulate a single occasion.",
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "abacavir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "abacavir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "abacavir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 248L,
    n_studies = 7L,
    n_observations = 2929L,
    age_range = "0.0137-13.3 years (term neonates to adolescents); median 4.00 years",
    weight_range = "2.27-60.5 kg; median 15.0 kg",
    sex_female_pct = 50.8,
    disease_state = "Children living with HIV-1 (ARROW Parts 1 and 2, PENTA-13, PENTA-15, CNAA1001, ACTG330/CNAA1013, IMPAACT 2019) and HIV-exposed term neonates (PETITE)",
    dose_range = "Oral abacavir as oral solution (4-8 mg/kg BID or 16 mg/kg QD), scored tablet, film-coated tablet (600 mg QD in IMPAACT 2019 >= 25 kg) or dispersible tablet (180-360 mg QD by weight band in IMPAACT 2019; 30 mg in PETITE neonates)",
    age_groups = "24 neonates (<1 month, all PETITE), 34 infants (1 month to <2 years), 95 children 2 to <6 years, 86 children 6 to <12 years, 9 adolescents 12 to <18 years (Table 3)",
    formulations = "Solution 126 (50.8%), tablet 54 (21.8%), dispersible tablet 68 (27.4%) (Table 3)",
    regions = "Africa (ARROW, PETITE) and international multicentre studies (IMPAACT 2019, PENTA, ACTG)",
    notes = "Baseline demographics from Kang 2026 Table 3; study contributions from Table 2. The model is a re-estimation of the earlier pooled six-study (five parent studies) pediatric abacavir model (Kang 2026 reference 15; see Chandasana_2024b_abacavir) with IMPAACT 2019 and PETITE added, a maturation function on CL/F and a postnatal-age effect on KA."
  )

  ini({
    # Structural parameters at the reference weight of 15.7 kg (Kang 2026
    # Table 4 footnote), at full maturation (FMAT = 1), with relative
    # bioavailability 1 (every study other than ARROW PK Substudy Part 2).
    lcl <- log(15.6); label("Apparent clearance CL/F at WT = 15.7 kg, fully mature (L/h)")   # Table 4: CL/F = 15.6 L/h (%RSE 3.14)
    lvc <- log(11.6); label("Apparent central volume Vc/F at WT = 15.7 kg (L)")               # Table 4: Vc/F = 11.6 L (%RSE 5.81)
    lq <- log(1.77); label("Apparent intercompartmental clearance Q/F at WT = 15.7 kg (L/h)") # Table 4: Q/F = 1.77 L/h (%RSE 5.13)
    lvp <- log(13.1); label("Apparent peripheral volume Vp/F at WT = 15.7 kg (L)")            # Table 4: Vp/F = 13.1 L (%RSE 6.63)

    # Absorption rate constant rising with postnatal age:
    # KA = KAbase + KAmax * (1 - exp(-KAtau * AGEWEEK)).
    lka_pna0 <- log(0.211); label("Absorption rate constant at birth, KAbase (1/h)")                                  # Table 4: KAbase = 0.211 1/h (%RSE 27.3)
    lka_matspan <- log(0.702); label("Maximum increase of the absorption rate constant above KAbase, KAmax (1/h)")    # Table 4: KAmax = 0.702 1/h (%RSE 7.86)
    lka_pna_kdes <- log(0.104); label("Rate constant of the postnatal-age rise of KA, KAtau, per week of postnatal age (1/week)") # Table 4: KAtau = 0.104 1/week (%RSE 29.4)

    # Allometric exponents; each is shared by a clearance pair or a volume pair
    # (Table 4 rows 'CL/F and Q/F ~ WT' and 'Vc/F and Vp/F ~ WT').
    cov_wt_cl <- 0.859; label("Power exponent of body weight on CL/F and Q/F, reference 15.7 kg (unitless)")   # Table 4: 0.859 (%RSE 4.82)
    cov_wt_vc <- 1.29; label("Power exponent of body weight on Vc/F and Vp/F, reference 15.7 kg (unitless)")   # Table 4: 1.29 (%RSE 5.92)

    # Sigmoid postmenstrual-age maturation of CL/F, both parameters fixed to
    # previously estimated values (Table 4 footnote b).
    tmat50 <- fixed(56.5); label("Postmenstrual age at 50% maturation of CL/F, TM50 (week)") # Table 4: TM50 = 56.5 week FIX
    hill_mat <- fixed(4.44); label("Hill coefficient of the CL/F maturation (unitless)")      # Table 4: Hill = 4.44 FIX

    # ARROW PK Substudy Part 2 relative bioavailability, on the log scale.
    cov_arrow_tab_fdepot <- log(1.43); label("log relative bioavailability of the ARROW PK Substudy Part 2 film-coated/dispersible tablet; exp = 1.43 (unitless)") # Table 4: F1 ~ FCT/DT ARROW PK Substudy Part 2 = 1.43 (%RSE 11.1)
    cov_arrow_sol_fdepot <- log(1.52); label("log relative bioavailability of the ARROW PK Substudy Part 2 oral solution; exp = 1.52 (unitless)")                # Table 4: F1 ~ Solution ARROW PK Substudy Part 2 = 1.52 (%RSE 10.0)

    # IIV on the log scale (exponential random effects, Table 4 footnote
    # equations). Table 4 prints NONMEM OMEGA variances.
    etalcl ~ 0.0923 # Table 4: IIV on CL/F = 0.0923 (%RSE 16.5; shrinkage 22.0%)
    etalvc ~ 0.142  # Table 4: IIV on Vc/F = 0.142 (%RSE 20.1; shrinkage 33.8%)
    etalq ~ 0.174   # Table 4: IIV on Q/F = 0.174 (%RSE 24.5; shrinkage 42.9%)
    etalvp ~ 0.445  # Table 4: IIV on Vp/F = 0.445 (%RSE 16.9; shrinkage 28.5%)

    # IOV on CL/F: one variance shared by the three occasions.
    etaiov_lcl_1 ~ 0.0953      # Table 4: IOV (OCC1, intensive PK) on CL/F = 0.0953 (%RSE 8.48)
    etaiov_lcl_2 ~ fix(0.0953) # Table 4: IOV (OCC2, sparse PK Week 4) on CL/F = 0.0953, same variance
    etaiov_lcl_3 ~ fix(0.0953) # Table 4: IOV (OCC3, sparse PK Week 12) on CL/F = 0.0953, same variance

    # Proportional residual error. Table 4 prints the NONMEM SIGMA variance
    # 0.146, so the SD is sqrt(0.146) = 0.3821.
    propSd <- 0.3821; label("Proportional residual error (fraction)") # Table 4: proportional error = 0.146 (variance; %RSE 2.39); sqrt(0.146) = 0.3821
  })

  model({
    # Inter-occasion variability on CL/F, multiplexed by the occasion indicator.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_cl <- oc1 * etaiov_lcl_1 + oc2 * etaiov_lcl_2 + oc3 * etaiov_lcl_3

    # Study- and formulation-specific relative bioavailability; both
    # indicators are 0 outside ARROW PK Substudy Part 2, giving F1 = 1.
    frel <- exp(cov_arrow_tab_fdepot * STUDY_ARROW_PART2 * (1 - FORM_SOLUTION) +
                cov_arrow_sol_fdepot * STUDY_ARROW_PART2 * FORM_SOLUTION)

    # Postnatal age in weeks from the canonical months.
    pna_weeks <- PNA * 30.4375 / 7

    # Sigmoid postmenstrual-age maturation of CL/F (PAGE in weeks).
    fmat <- PAGE^hill_mat / (PAGE^hill_mat + tmat50^hill_mat)

    ka <- exp(lka_pna0) + exp(lka_matspan) * (1 - exp(-exp(lka_pna_kdes) * pna_weeks))
    cl <- exp(lcl + etalcl + iov_cl) * (WT / 15.7)^cov_wt_cl * fmat
    q <- exp(lq + etalq) * (WT / 15.7)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 15.7)^cov_wt_vc
    vp <- exp(lvp + etalvp) * (WT / 15.7)^cov_wt_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- frel

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
