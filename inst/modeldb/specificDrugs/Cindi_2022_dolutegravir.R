Cindi_2022_dolutegravir <- function() {
  description <- paste(
    "Two-compartment population PK model for once-daily oral dolutegravir in",
    "472 Black Southern African adults living with HIV from the ADVANCE phase 3",
    "trial (Cindi 2022), quantifying the pharmacogenetic effect of UGT1A1",
    "rs887829 genotype on apparent clearance (-10.8% for C/T heterozygotes and",
    "-25.9% for T/T homozygotes relative to C/C wild-type homozygotes).",
    "Absorption uses a Savic Erlang transit chain (5 fixed transit compartments,",
    "mean transit time 0.180 h) feeding a first-order depot (ka 1.67 /h) into a",
    "two-compartment disposition model scaled allometrically on fat-free mass",
    "(reference 47 kg, fixed exponents 0.75 on CL and Q, 1 on Vc and Vp).",
    "Between-subject variability is carried on clearance (27.9% CV),",
    "between-occasion variability on bioavailability (38.7% CV), mean transit",
    "time (184% CV), and ka (60.7% CV), and residual unexplained variability is",
    "combined proportional (7.52%) plus additive (0.180 mg/L).",
    sep = " "
  )
  reference <- paste(
    "Cindi Z, Kawuma AN, Maartens G, Bradford Y, Venter F, Sokhela S,",
    "Chandiwana N, Wasmann RE, Denti P, Wiesner L, Ritchie MD, Haas DW,",
    "Sinxadi P. Pharmacogenetics of dolutegravir plasma exposure among Southern",
    "Africans living with HIV. J Infect Dis. 2022;226(9):1616-1625.",
    "doi:10.1093/infdis/jiac174. PMID:35512135. PMCID:PMC9624457.",
    "Final model parameter values are from Supplementary Data Table S1",
    "(intensive and sparse n = 472 participants, with genetic information",
    "included).",
    sep = " "
  )
  vignette <- "Cindi_2022_dolutegravir"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass calculated according to Janmahasatian et al. (2005)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size descriptor on all four disposition parameters (CL, Q,",
        "Vc, Vp), referenced to 47 kg with exponents fixed at 0.75 for",
        "clearances (CL, Q) and 1 for volumes (Vc, Vp) (Methods, 'Population",
        "pharmacokinetic modelling (without genetics)'; Supplementary Table S1",
        "footnote c). FFM fitted better than total body weight and was retained.",
        "Janmahasatian formula: FFM = (9.27e3 * WT) / (6.68e3 + 216 * BMI) for",
        "males and (9.27e3 * WT) / (8.78e3 + 244 * BMI) for females.",
        sep = " "
      ),
      source_name = "FFM"
    ),
    SNP_UGT1A1_RS887829_HET = list(
      description = "UGT1A1 rs887829 C/T heterozygous genotype indicator (1 = C/T, 0 = C/C or T/T)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (C/C wild-type homozygote when paired with SNP_UGT1A1_RS887829_HOM = 0)",
      notes = paste(
        "Time-fixed per subject (germline genotype; MAF = 0.41 in the",
        "genotyped ADVANCE cohort of n = 284). Reduces dolutegravir CL/F by",
        "10.8% (95% CI: -18.4% to -2.09%) relative to C/C (Results and",
        "Supplementary Table S1). Mutually exclusive with",
        "SNP_UGT1A1_RS887829_HOM. During estimation in NONMEM, the 188",
        "participants without genotype data were assigned probabilistically to",
        "C/C, C/T, or T/T via mixture modelling (Keizer et al. 2012);",
        "for forward simulation supply known genotype indicators directly.",
        sep = " "
      ),
      source_name = "UGT1A1 rs887829 (Heterozygous C/T)"
    ),
    SNP_UGT1A1_RS887829_HOM = list(
      description = "UGT1A1 rs887829 T/T homozygous-variant genotype indicator (1 = T/T, 0 = C/C or C/T)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (C/C wild-type homozygote when paired with SNP_UGT1A1_RS887829_HET = 0)",
      notes = paste(
        "Time-fixed per subject (germline genotype; in strong LD with UGT1A1*28",
        "rs8175347). Reduces dolutegravir CL/F by 25.9% (95% CI: -33.8% to",
        "-16.7%) relative to C/C (Results and Supplementary Table S1). Mutually",
        "exclusive with SNP_UGT1A1_RS887829_HET.",
        sep = " "
      ),
      source_name = "UGT1A1 rs887829 (Homozygous T/T)"
    ),
    OCC = list(
      description = "Integer-valued dosing-occasion indicator for between-occasion variability",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Multiplexes between-occasion variability (BOV) onto relative",
        "bioavailability (F), mean transit time (MTT), and absorption rate",
        "constant (ka) across four occasion slots (OCC = 1..4), with a shared",
        "variance per parameter (NONMEM $OMEGA BLOCK(1) SAME idiom: occasion 1",
        "is estimated and occasions 2-4 are fixed to the same variance).",
        "Covers predose and postdose occasions on an intensive visit as well",
        "as week-48 and week-96 sparse visits. Set OCC = 0 to switch BOV off",
        "(e.g. steady-state BSV-only genotype simulations matching Figure 4);",
        "set OCC = 1 for a single active occasion.",
        sep = " "
      ),
      source_name = "OCC"
    )
  )

  # Covariates screened in the popPK model development but not retained in the
  # final model (Methods 'Population pharmacokinetic modelling (without
  # genetics)' and Results 'Including genotype in the population
  # pharmacokinetic model'). Documented for provenance only; not used in model().
  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Tested alongside fat-free mass as the allometric body-size descriptor",
        "with exponents fixed at 0.75 (CL, Q) and 1 (Vc, Vp); FFM fitted",
        "better and was retained (Methods and Results). Median (IQR) weight",
        "in the intensive PK subset (n = 41) was 73.1 (67.2-85.2) kg.",
        sep = " "
      )
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Investigated by stepwise inclusion and backward elimination",
        "(retention threshold P < 0.01) after allometric FFM scaling; not",
        "retained (Methods). 62% female (176/284) in the genotyped cohort",
        "(Table 1).",
        sep = " "
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Investigated by stepwise inclusion and backward elimination",
        "(retention threshold P < 0.01) after allometric FFM scaling; not",
        "retained (Methods). Median (IQR) age 33 (27-38) years in the",
        "genotyped cohort (Table 1) and 31 (29-36) years in the intensive PK",
        "subset (Results).",
        sep = " "
      )
    ),
    CONMED_TAF = list(
      description = "Tenofovir alafenamide / emtricitabine (TAF/FTC) ART backbone indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "TAF- versus TDF-containing antiretroviral therapy was investigated",
        "by stepwise inclusion and backward elimination (P < 0.01) after FFM",
        "scaling; not retained (Methods). Intensive sampling was equally",
        "divided between TDF- and TAF-containing arms.",
        sep = " "
      )
    ),
    CONMED_TDF = list(
      description = "Tenofovir disoproxil fumarate / emtricitabine (TDF/FTC) ART backbone indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Comparator backbone to TAF/FTC in the ADVANCE dolutegravir arms;",
        "tested in covariate screening and not retained (Methods).",
        sep = " "
      )
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "dolutegravir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "dolutegravir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "dolutegravir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 472L,
    n_studies = 1L,
    n_observations = 742L,
    age_median = "33 years (genotyped n = 284); 31 years (intensive n = 41)",
    age_range = "27-38 years IQR (genotyped n = 284); 29-36 years IQR (intensive n = 41)",
    weight_median = "73.1 kg (intensive n = 41)",
    weight_range = "67.2-85.2 kg IQR (intensive n = 41); BMI median 23.2 (IQR 20.4-26.9) kg/m2 (genotyped n = 284)",
    sex_female_pct = 62,
    race_ethnicity = c(Black = 100),
    disease_state = paste(
      "HIV-1-positive, ART-naive Southern African adults initiating",
      "dolutegravir-based antiretroviral therapy in the ADVANCE phase 3 trial",
      "(NCT03122262). Baseline median (IQR) CD4 count 292 (163-459) cells/mm3",
      "and HIV-1 RNA 26,003 (6,044-74,037) copies/mL (Table 1, n = 284).",
      sep = " "
    ),
    dose_range = "Dolutegravir 50 mg orally once daily with FTC/TAF or FTC/TDF; intensive PK doses observed after a standard meal",
    regions = "South Africa",
    notes = paste(
      "Final popPK model included 472 participants (41 intensively sampled",
      "providing 276 concentrations pre-dose and at 1, 2, 4, 6, 8, and 24 h",
      "post-dose at steady state; 431 sparsely sampled at week 48 or 96 after",
      "excluding 64 sparse participants for sample time > 36 h, |CWRES| > 4,",
      "or BLQ) contributing 742 plasma concentrations (Results and Figure 1).",
      "Of the 472 participants, 284 had UGT1A1 rs887829 genotype data",
      "(MAF = 0.41) and 188 had missing genotype handled via mixture modelling",
      "during NONMEM estimation. Note: Supplementary Table S1 footnote *",
      "prints '384 were genotyped', an editorial typo for 284 (284 + 188 =",
      "472; Abstract, Table 1, Results, and Figure 1 all report 284).",
      "Baseline demographics are in Table 1.",
      sep = " "
    )
  )

  ini({
    # =========================================================================
    # Structural parameters (apparent oral values at FFM = 47 kg and UGT1A1
    # rs887829 C/C reference) from Supplementary Table S1 right column
    # ('Intensive and sparse n=472 participants*, With genetic information
    # included'; 95% CIs from sampling importance resampling).
    # =========================================================================
    lcl <- log(0.786)
    label("Apparent oral clearance CL/F at FFM 47 kg and UGT1A1 rs887829 C/C (L/h)")
    # Table S1 row 'Clearance (CL) (L/h)' = 0.786 (0.730-0.846); Results prose rounds to 0.78 L/h

    lvc <- log(10.5)
    label("Apparent central volume of distribution Vc/F at FFM 47 kg (L)")
    # Table S1 row 'Central volume (L)' = 10.5 (8.44-12.3)

    lq <- log(1.29)
    label("Apparent inter-compartmental clearance Q/F at FFM 47 kg (L/h)")
    # Table S1 row 'Inter-compartmental clearance (L/h)' = 1.29 (0.524-2.81)

    lvp <- log(3.77)
    label("Apparent peripheral volume of distribution Vp/F at FFM 47 kg (L)")
    # Table S1 row 'Peripheral volume (L)' = 3.77 (2.40-5.36)

    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability F (fraction)")
    # Table S1 row 'Relative bioavailability (F)' = 1 Fixed

    lmtt <- log(0.180)
    label("Absorption mean transit time MTT (h)")
    # Table S1 row 'Absorption mean transit time (MTT) (h)' = 0.180 (0.086-0.292)

    lntr <- fixed(log(5))
    label("Number of absorption transit compartments in the Savic chain (unitless)")
    # Table S1 row 'Number of Transit compartments (n)' = 5 Fixed

    lka <- log(1.67)
    label("First-order absorption rate constant ka from depot to central (1/h)")
    # Table S1 row 'Absorption rate constant (ka) (/h)' = 1.67 (1.17-2.30)

    # =========================================================================
    # Covariate effects: allometric FFM scaling (fixed) and UGT1A1 rs887829
    # genotype effects on clearance (estimated).
    # =========================================================================
    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on CL and Q (unitless)")
    # Methods and Table S1 footnote c: allometric exponent 0.75 for clearance parameters (FFM ref 47 kg)

    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on Vc and Vp (unitless)")
    # Methods and Table S1 footnote c: allometric exponent 1 for volume parameters (FFM ref 47 kg)

    cov_ugt1a1_het_cl <- -0.108
    label("Fractional change in CL/F for UGT1A1 rs887829 C/T heterozygotes vs C/C (unitless)")
    # Table S1 row 'Effect of Heterozygous for UGT1A1 rs887829 on CL (%)' = -10.8% (-18.4 to -2.09)

    cov_ugt1a1_hom_cl <- -0.259
    label("Fractional change in CL/F for UGT1A1 rs887829 T/T homozygotes vs C/C (unitless)")
    # Table S1 row 'Effect of Homozygous for UGT1A1 rs887829 on CL (%)' = -25.9% (-33.8 to -16.7)

    # =========================================================================
    # Random effects. Table S1 footnote b: 'Calculated by %CV = sqrt(omega) .
    # 100%', matching the UCT/NONMEM convention where reported %CV is 100 times
    # the log-scale SD, so variance = (CV% / 100)^2.
    # =========================================================================
    etalcl ~ 0.077841
    # Table S1 row 'Between-subject variability in CL' = 27.9% (24.6-31.6); 0.279^2 = 0.077841

    # Between-occasion variability on F, MTT, and ka across four occasion slots
    # with shared variance ($OMEGA BLOCK(1) SAME idiom: occasion 1 estimated,
    # occasions 2-4 fixed to the same variance).
    etaiov_fdepot_1 ~ 0.149769
    # Table S1 row 'Between-occasion variability in F' = 38.7% (31.9-45.1); 0.387^2 = 0.149769
    etaiov_fdepot_2 ~ fixed(0.149769) # SAME-equivalent: equal to occasion-1 BOV variance on F
    etaiov_fdepot_3 ~ fixed(0.149769) # SAME-equivalent: equal to occasion-1 BOV variance on F
    etaiov_fdepot_4 ~ fixed(0.149769) # SAME-equivalent: equal to occasion-1 BOV variance on F

    etaiov_mtt_1 ~ 3.3856
    # Table S1 row 'Between-occasion variability in MTT' = 184% (130-251); 1.84^2 = 3.3856
    etaiov_mtt_2 ~ fixed(3.3856) # SAME-equivalent: equal to occasion-1 BOV variance on MTT
    etaiov_mtt_3 ~ fixed(3.3856) # SAME-equivalent: equal to occasion-1 BOV variance on MTT
    etaiov_mtt_4 ~ fixed(3.3856) # SAME-equivalent: equal to occasion-1 BOV variance on MTT

    etaiov_ka_1 ~ 0.368449
    # Table S1 row 'Between-occasion variability in ka' = 60.7% (43.8-78.6); 0.607^2 = 0.368449
    etaiov_ka_2 ~ fixed(0.368449) # SAME-equivalent: equal to occasion-1 BOV variance on ka
    etaiov_ka_3 ~ fixed(0.368449) # SAME-equivalent: equal to occasion-1 BOV variance on ka
    etaiov_ka_4 ~ fixed(0.368449) # SAME-equivalent: equal to occasion-1 BOV variance on ka

    # =========================================================================
    # Residual unexplained variability (combined proportional + additive on
    # linear mg/L scale). Methods constrained the additive floor to >= 20% of
    # LLOQ (0.030 mg/L -> 0.006 mg/L); Table S1 reports the total additive SD.
    # =========================================================================
    propSd <- 0.0752
    label("Proportional residual error (fraction)")
    # Table S1 row 'Proportional error (%)' = 7.52 (5.89-9.35)

    addSd <- 0.180
    label("Additive residual error (mg/L)")
    # Table S1 row 'Additive error (mg/L)' = 0.180 (0.127-0.232)
  })

  model({
    # 1. Occasion multiplexing for between-occasion variability on F, MTT, ka.
    #    Records with OCC = 0 (or outside 1..4) carry no BOV deviation.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)

    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 +
      oc3 * etaiov_fdepot_3 + oc4 * etaiov_fdepot_4
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2 +
      oc3 * etaiov_mtt_3 + oc4 * etaiov_mtt_4
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 +
      oc3 * etaiov_ka_3 + oc4 * etaiov_ka_4

    # 2. Individual PK parameters. Allometric scaling on FFM (reference 47 kg)
    #    for all four disposition parameters; UGT1A1 rs887829 genotype reduces
    #    CL/F by 10.8% (C/T) and 25.9% (T/T) relative to C/C.
    ugt1a1_cl <- 1 + cov_ugt1a1_het_cl * SNP_UGT1A1_RS887829_HET +
      cov_ugt1a1_hom_cl * SNP_UGT1A1_RS887829_HOM

    cl <- exp(lcl + etalcl) * (FFM / 47)^cov_ffm_cl * ugt1a1_cl
    vc <- exp(lvc) * (FFM / 47)^cov_ffm_vc
    q <- exp(lq) * (FFM / 47)^cov_ffm_cl
    vp <- exp(lvp) * (FFM / 47)^cov_ffm_vc

    ka <- exp(lka + iov_ka)
    mtt <- exp(lmtt + iov_mtt)
    ntr <- exp(lntr)
    fdepot <- exp(lfdepot + iov_fdepot)

    # 3. Micro-constants.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system: Savic analytical transit-compartment absorption (Figure S3)
    #    feeding the depot compartment, which empties at first-order rate ka
    #    into a two-compartment linear disposition model.
    d/dt(depot) <- transit(ntr, mtt, fdepot) - ka * depot
    d/dt(central) <- ka * depot - kel * central -
      k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Suppress bolus accumulation on depot so the Savic transit() input is
    #    the sole absorption pathway (NONMEM F1 = 0 convention).
    f(depot) <- 0

    # 6. Observation and residual error: dose in mg and volume in L give mg/L.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
