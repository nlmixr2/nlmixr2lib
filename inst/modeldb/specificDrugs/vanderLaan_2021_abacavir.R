vanderLaan_2021_abacavir <- function() {
  description <- "Two-compartment population PK model for oral abacavir in HIV-positive children with and without multidrug-resistant tuberculosis treatment (van der Laan 2021), with Savic transit-compartment absorption feeding a first-order absorption depot, allometric body-weight scaling of disposition (reference 15 kg), sigmoidal maturation of CL on postmenstrual age, a faster absorption mean transit time for the oral suspension than for tablets, and between-occasion variability on ka, MTT and relative bioavailability."
  reference <- paste(
    "van der Laan LE, Garcia-Prats AJ, Schaaf HS, Winckler J, Draper H,",
    "Norman J, Wiesner L, McIlleron H, Denti P, Hesseling AC. Pharmacokinetics and",
    "Drug-Drug Interactions of Abacavir and Lamuvudine Co-administered With",
    "Antituberculosis Drugs in HIV-Positive Children Treated for",
    "Multidrug-Resistant Tuberculosis. Front Pharmacol. 2021;12:722204.",
    "doi:10.3389/fphar.2021.722204."
  )
  vignette <- "vanderLaan_2021_lamivudine_abacavir"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of CL and Q (exponent 0.75) and Vc and Vp (exponent 1) with reference weight 15 kg, the cohort median (van der Laan 2021 Table 2 footnote b).",
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age (postnatal age plus gestational age)",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = "Drives the sigmoidal maturation of CL (van der Laan 2021 Eq. 1); TM50 is reported in 'months from conception'. The paper does not print the gestational ages it used; the reported half-maturation at about 3 months after birth for TM50 = 11.9 months implies a term gestation of about 9 months, so supply PAGE = postnatal age in months + 9 when the gestational age is unknown.",
      source_name = "PMAGE"
    ),
    FORM_TABLET = list(
      description = "Abacavir tablet formulation indicator (1 = tablet, whole or crushed; 0 = oral suspension)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral suspension); the paper's typical MTT is the tablet value",
      notes = "The paper estimates MTT for tablets and a fractional change of -81.6% for the suspension (van der Laan 2021 Table 2), so model() applies mtt * (1 + cov_susp_mtt * (1 - FORM_TABLET)). Crushed tablets are grouped with tablets: the paper tested formulation as 'suspension/whole tablets' and tablet crushing separately as an administration method that was not retained.",
      source_name = "FORM"
    ),
    OCC = list(
      description = "Pharmacokinetic occasion (1 = the unobserved pre-sampling dose whose trough samples are drawn before the observed dose; 2 = the observed dose and its post-dose samples)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "van der Laan 2021 Methods: 'The pharmacokinetic samples collected pre-dose were treated as a separate occasion in the model, to allow estimation of both inter-individual (IIV) and inter-occasion variability (IOV).' OCC multiplexes the between-occasion etas on ka, MTT and F; for a single-occasion simulation pass OCC = 1.",
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    TB_POS = list(
      description = "MDR-TB group indicator (on multidrug-resistant tuberculosis treatment), tested as one combined variable and as single drugs (terizidone, ethambutol, ethionamide, high-dose isoniazid, pyrazinamide, amikacin)",
      units = "(binary)",
      type = "binary",
      notes = "Tested on CL, F, ka and MTT; no significant effect (van der Laan 2021 Results). The study's primary question; not retained."
    ),
    SEXF = list(
      description = "Female sex",
      units = "(binary)",
      type = "binary",
      notes = "Tested; not significant (van der Laan 2021 Results)."
    ),
    ROUTE_NGT = list(
      description = "Nasogastric-tube administration on the sampling day",
      units = "(binary)",
      type = "binary",
      notes = "Tested; not significant (van der Laan 2021 Results)."
    ),
    CONMED_EFV = list(
      description = "Efavirenz-based versus lopinavir/ritonavir-based (including super-boosted) ART",
      units = "(binary)",
      type = "binary",
      notes = "Tested; not significant (van der Laan 2021 Results)."
    ),
    FFM = list(
      description = "Fat-free mass as the allometric size descriptor",
      units = "kg",
      type = "continuous",
      notes = "Tested as an alternative to total body weight; no improvement (van der Laan 2021 Results)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "abacavir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "abacavir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "abacavir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 50L,
    n_studies = 1L,
    age_range = "0 to <15 years (enrolment criterion); IQR 1.4-9.4 years (MDR-TB group) and 2.7-9.6 years (controls)",
    age_median = "2.9 years (MDR-TB group), 5.8 years (controls)",
    weight_median = "13.2 kg (MDR-TB group), 16.3 kg (controls); allometric reference 15 kg",
    weight_range = "IQR 9.0-21.1 kg (MDR-TB group) and 11.5-23.3 kg (controls)",
    sex_female_pct = 54.0,
    race_ethnicity = c(Black = 68.0, Other = 32.0),
    disease_state = "HIV-positive children on abacavir-containing ART: 25 treated for multidrug-resistant tuberculosis and 25 HIV-positive controls without TB, matched roughly for age and ART backbone.",
    dose_range = "Abacavir 8 mg/kg twice daily or 16 mg/kg once daily, as oral suspension or tablets (whole or crushed); some children under 2 years dosed by nasogastric tube.",
    regions = "Cape Town, South Africa (MDR-PK1 study)",
    co_medication = "LPV/r-based (58%) or EFV-based (42%) ART; MDR-TB group on combinations of pyrazinamide, terizidone, ethambutol, ethionamide, high-dose isoniazid, amikacin and fluoroquinolones (Table 1).",
    notes = "Demographics from van der Laan 2021 Table 1 (abacavir columns). 299 abacavir samples, 36 below the LLOQ. Of the 54 children in the study, two controls on zidovudine and two MDR-TB cases on stavudine did not receive abacavir. Female percentage = (50 - 11 - 12) / 50; Black percentage = (22 + 12) / 50."
  )

  ini({
    # Structural parameters for a 15-kg child (Table 2 footnote b)
    lcl <- log(16.3); label("Apparent oral clearance CL/F at 15 kg, fully mature (L/h)") # Table 2 CL = 16.3 L/h
    lvc <- log(21.7); label("Apparent central volume Vc/F at 15 kg (L)") # Table 2 Vc = 21.7 L
    lq <- log(1.42); label("Apparent intercompartmental clearance Q/F at 15 kg (L/h)") # Table 2 Q = 1.42 L/h
    lvp <- log(12.0); label("Apparent peripheral volume Vp/F at 15 kg (L)") # Table 2 Vp = 12.0 L
    lka <- log(1.77); label("First-order absorption rate constant ka (1/h)") # Table 2 ka = 1.77 1/h
    lmtt <- log(0.458); label("Absorption mean transit time MTT for tablets (h)") # Table 2 'MTT-tablet' = 0.458 h
    lntr <- log(3.70); label("Number of absorption transit compartments NN (unitless)") # Table 2 NN = 3.70
    lfdepot <- fixed(log(1)); label("Relative bioavailability F, typical value (fraction)") # Table 2 F = 1 (fixed)

    # Formulation effect on MTT
    cov_susp_mtt <- -0.816; label("Fractional change in MTT for the oral suspension relative to tablets (fraction)") # Table 2 'Effect of suspension on MTT' = -81.6%

    # Allometric exponents (Anderson and Holford 2008 values; Methods)
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent on CL and Q (unitless)") # Methods 'Allometric scaling' (Anderson and Holford, 2008)
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on Vc and Vp (unitless)") # Methods 'Allometric scaling' (Anderson and Holford, 2008)

    # Maturation of CL on postmenstrual age (Eq. 1)
    tmat50 <- 11.9; label("Postmenstrual age at 50% of mature CL (month)") # Table 2 PMAGE50 = 11.9 months from conception
    hill_mat <- 3.94; label("Hill coefficient of the CL maturation function (unitless)") # Table 2 gamma = 3.94

    # Between-subject variability
    etalcl ~ log(1 + 0.177^2) # Table 2 BSV CL = 17.7%

    # Between-occasion variability (two occasions; second slot SAME as the first)
    etaiov_ka_1 ~ log(1 + 0.749^2) # Table 2 BOV ka = 74.9%
    etaiov_ka_2 ~ fixed(log(1 + 0.749^2)) # same variance as occasion 1
    etaiov_mtt_1 ~ log(1 + 1.19^2) # Table 2 BOV MTT = 119%
    etaiov_mtt_2 ~ fixed(log(1 + 1.19^2)) # same variance as occasion 1
    etaiov_fdepot_1 ~ log(1 + 0.489^2) # Table 2 BOV F = 48.9%
    etaiov_fdepot_2 ~ fixed(log(1 + 0.489^2)) # same variance as occasion 1

    # Residual error
    addSd <- fixed(0.0048); label("Additive residual error (mg/L)") # Table 2 additive error = 0.0048 mg/L (fixed, 20% of the LLOQ)
    propSd <- 0.192; label("Proportional residual error (fraction)") # Table 2 proportional error = 19.2%
  })

  model({
    # 1. Maturation of CL (van der Laan 2021 Eq. 1); fraction of the mature value
    maturation_cl <- PAGE^hill_mat / (tmat50^hill_mat + PAGE^hill_mat)

    # 2. Occasion multiplexing of the between-occasion etas
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2

    # 3. Individual parameters
    cl <- exp(lcl + etalcl) * (WT / 15)^cov_wt_cl_q * maturation_cl
    vc <- exp(lvc) * (WT / 15)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 15)^cov_wt_cl_q
    vp <- exp(lvp) * (WT / 15)^cov_wt_vc_vp
    ka <- exp(lka + iov_ka)
    mtt <- exp(lmtt + iov_mtt) * (1 + cov_susp_mtt * (1 - FORM_TABLET))
    ntr <- exp(lntr)
    fdepot <- exp(lfdepot + iov_fdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Savic transit chain (ktr = (nn + 1) / mtt) into the absorption depot.
    #    transit() reads the dose from podo(depot) and scales it by fdepot;
    #    f(depot) <- 0 stops the dose also entering the depot as a bolus.
    d/dt(depot) <- transit(ntr, mtt, fdepot) - ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- 0

    # 5. Observation: mg / L
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
