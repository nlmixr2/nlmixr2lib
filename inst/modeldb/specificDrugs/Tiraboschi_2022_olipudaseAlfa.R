Tiraboschi_2022_olipudaseAlfa <- function() {
  description <- "Three-compartment population PK model for intravenous olipudase alfa in adult and pediatric patients with acid sphingomyelinase deficiency (ASMD; Niemann-Pick disease types A/B and B) (Tiraboschi 2022, PAGE 30 Abstr 9977), with linear elimination from the central compartment, time-varying body-weight allometric scaling on CL, V1, V2, and V3, and manufacturing-process (PROD) effects on CL, V1, and V2."
  reference <- "Tiraboschi G, Martinez JM, Kumar M, Macha S, Fabre D, Li J. Population Pharmacokinetic and Pharmacodynamic Analyses of Olipudase alfa in Adult and Pediatric Patients with the rare Acid Sphingomyelinase Deficiency (Niemann-Pick) lysosomal storage disease. PAGE 30 (2022) Abstr 9977 [www.page-meeting.org/?abstract=9977]."
  vignette <- "Tiraboschi_2022_olipudaseAlfa"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central     = list(analyte = "olipudase alfa", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "olipudase alfa", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "olipudase alfa", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Time-varying body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-varying body weight applied as power (allometric) scaling normalized to 63.9 kg on CL, V1 (= Vc), V2 (= Vp), and V3 (= Vp2): (WT / 63.9)^theta (Tiraboschi 2022 PAGE 30 poster PK table footnotes). Q2 and Q3 carry no body-weight effect.",
      source_name        = "WT"
    ),
    FORM_OLIPUDASE_PROCESS1 = list(
      description        = "Olipudase alfa manufacturing process indicator (0 = reference manufacturing process, 1 = alternate manufacturing process)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (reference manufacturing process; multipliers on CL, V1, and V2 evaluate to 1)",
      notes              = "Multiplicative factor theta^PROD applied to CL (1.33), V1 (1.22), and V2 (1.26) per Tiraboschi 2022 PAGE 30 poster PK table footnotes ('PROD is the manufacturing process (0 or 1)'). The poster does not name the two processes beyond 0 and 1; setting FORM_OLIPUDASE_PROCESS1 = 0 reproduces the poster's typical adult and pediatric PK simulation curves. Member of the canonical FORM_<formulation> family.",
      source_name        = "PROD"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 69L,
    n_observations = 3079L,
    n_studies      = 5L,
    age_range      = "not reported in abstract or poster (adult and pediatric patients pooled)",
    weight_range   = "not reported in abstract or poster",
    weight_median  = "63.9 kg (PK model reference weight; lyso-SM dataset reference weight 60.5 kg and reference age 25.83 years)",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract or poster",
    disease_state  = "Acid sphingomyelinase deficiency (ASMD; historically Niemann-Pick disease types A and B), non-central nervous system manifestations, in adult and pediatric patients.",
    dose_range     = "Single IV infusions of 0.03, 0.1, 0.3, 0.6, or 1.0 mg/kg (NCT00410566), or every-2-week (Q2W) IV infusions with intra-patient dose escalation from 0.1 mg/kg (adults) or 0.03 mg/kg (pediatrics) up to a 3.0 mg/kg maintenance dose (NCT01722526, NCT02292654, NCT02004704, NCT02004691).",
    regions        = "not reported in abstract or poster",
    notes          = paste(
      "Pooled from five clinical studies listed in the Tiraboschi 2022 PAGE 30 poster Clinical Studies table:",
      "NCT00410566 (Phase 1a, adult, n = 11, single dose 0.03-1.0 mg/kg),",
      "NCT01722526 (Phase 1b, adult, n = 5; 4 patients also in NCT00410566 treated as distinct individuals in popPK, Q2W up to 26 weeks, 0.1 to 3.0 mg/kg),",
      "NCT02292654 (Phase 1/2, pediatric, n = 20, Q2W up to 64 weeks, 0.03 to 3.0 mg/kg),",
      "NCT02004704 (Phase 2 extension, pediatric and adult, n = 25 rolled over from NCT01722526 and NCT02292654, Q2W 3.0 mg/kg up to 9 years or marketing approval),",
      "and NCT02004691 (Phase 2/3, adult, n = 36, Q2W up to 4 years and 3 months ETP, 0.1 to 3.0 mg/kg).",
      "The PK dataset comprised 69 patients and 3,079 plasma concentration time points (poster PK schematic box).",
      "Models were developed in NONMEM 7.4.1 with FOCEI.",
      "The same poster also presents sequential turnover PD sub-models for plasma lyso-SM (58 patients / 2,739 points),",
      "spleen volume (54 patients / 274 points), and DLco (46 patients / 222 points), which are not packaged because required baseline and covariate-form parameters are unprinted (see vignette Errata).",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters at the reference body weight of 63.9 kg and
    # reference manufacturing process (PROD = 0).
    # Source: Tiraboschi 2022 PAGE 30 poster, 'Olipudase alfa PK model parameters' table.
    lcl  <- log(0.303);  label("Typical linear elimination clearance CL (L/h)")                          # Poster PK table: Typical value of CL = 0.303 L/h (RSE 2.70%)
    lvc  <- log(4.30);   label("Typical central volume of distribution V1 (L)")                          # Poster PK table: Typical value of V1 = 4.30 L (RSE 3.69%)
    lvp  <- log(3.88);   label("Typical first peripheral volume of distribution V2 (L)")                 # Poster PK table: Typical value of V2 = 3.88 L (RSE 4.28%)
    lvp2 <- log(4.26);   label("Typical second peripheral volume of distribution V3 (L)")                # Poster PK table: Typical value of V3 = 4.26 L (RSE 3.89%)
    lq   <- log(0.586);  label("Typical inter-compartmental clearance Q2, central <-> peripheral1 (L/h)") # Poster PK table: Typical value of Q2 = 0.586 L/h (RSE 4.62%)
    lq2  <- log(0.0695); label("Typical inter-compartmental clearance Q3, central <-> peripheral2 (L/h)") # Poster PK table: Typical value of Q3 = 0.0695 L/h (RSE 6.01%)

    # Covariate effects on CL, V1, V2, and V3.
    # Source: Tiraboschi 2022 PAGE 30 poster, PK table and footnotes:
    #   CL = TVCL * COV1^PROD * (WT/63.9)^COV2
    #   V1 = TVV1 * (WT/63.9)^theta7 * COV3^PROD
    #   V2 = TVV2 * (WT/63.9)^theta8 * COV4^PROD
    #   V3 = TVV3 * (WT/63.9)^theta9
    cov_wt_cl   <- 0.545; label("Allometric power exponent of WT/63.9 on CL (unitless)")                   # Poster PK table: Effect of WT on CL = 0.545 (RSE 7.72%)
    cov_wt_vc   <- 0.993; label("Allometric power exponent of WT/63.9 on V1 (unitless)")                   # Poster PK table: Effect of WT on V1 = 0.993 (RSE 6.61%)
    cov_wt_vp   <- 0.938; label("Allometric power exponent of WT/63.9 on V2 (unitless)")                   # Poster PK table: Effect of WT on V2 = 0.938 (RSE 6.62%)
    cov_wt_vp2  <- 0.519; label("Allometric power exponent of WT/63.9 on V3 (unitless)")                   # Poster PK table: Effect of WT on V3 = 0.519 (RSE 11.1%)
    cov_prod_cl <- 1.33;  label("Multiplicative factor of manufacturing process PROD=1 on CL (unitless)")  # Poster PK table: Effect of PROD on CL = 1.33 (RSE 1.36%)
    cov_prod_vc <- 1.22;  label("Multiplicative factor of manufacturing process PROD=1 on V1 (unitless)")  # Poster PK table: Effect of PROD on V1 = 1.22 (RSE 3.32%)
    cov_prod_vp <- 1.26;  label("Multiplicative factor of manufacturing process PROD=1 on V2 (unitless)")  # Poster PK table: Effect of PROD on V2 = 1.26 (RSE 4.46%)

    # Inter-individual variability (log-normal variances omega^2).
    # Poster footnote confirms CV = sqrt(exp(omega^2) - 1):
    #   CL: 0.0409 -> 20.4% CV; V1: 0.0567 -> 24.2% CV; V2: 0.0275 -> 16.7% CV; V3: 0.0204 -> 14.4% CV.
    # The off-diagonal entry 0.0393 (RSE 24.2%) is labeled 'Correlation etaCL-etaV1' in the
    # poster table, but with n = 69 patients its RSE (24.2%) and magnitude are consistent with
    # a NONMEM $OMEGA BLOCK(2) covariance (implied correlation r = 0.0393 / sqrt(0.0409 * 0.0567)
    # = 0.816), not a correlation of 0.0393 (whose sampling RSE at n = 69 would exceed 300%).
    # Encoded as covariance 0.0393; see vignette Errata.
    etalcl + etalvc ~ c(0.0409, 0.0393, 0.0567) # Poster PK table: omega^2 CL 0.0409 (20.4%, RSE 22.7%, shrink 2.56%), off-diag 0.0393 (RSE 24.2%), omega^2 V1 0.0567 (24.2%, RSE 23.2%, shrink 6.63%)
    etalvp          ~ 0.0275                    # Poster PK table: omega^2 V2 0.0275 (16.7%, RSE 38.3%, shrink 30.4%)
    etalvp2         ~ 0.0204                    # Poster PK table: omega^2 V3 0.0204 (14.4%, RSE 34.4%, shrink 32.1%)

    # Residual variability: poster PK table prints 'Proportional term = 0.0409 (20.4%), RSE 22.7%'.
    # Note that this cell duplicates the 'omega^2 CL' row identically (20.4% = sqrt(exp(0.0409)-1)
    # rather than sqrt(0.0409) = 20.2%, and RSE 22.7% is anomalously high for 3,079 observations),
    # indicating a likely copy-paste typo in the poster. Retained verbatim as proportional variance
    # 0.0409 -> SD = sqrt(0.0409) = 0.2022; see vignette Errata.
    propSd <- 0.2022; label("Proportional residual error SD (fraction)") # Poster PK table: Proportional term = 0.0409 (20.4%), RSE 22.7%; SD = sqrt(0.0409) = 0.2022
  })

  model({
    # Individual PK parameters (Tiraboschi 2022 PAGE 30 poster PK table footnotes)
    cl  <- exp(lcl  + etalcl)  * (cov_prod_cl^FORM_OLIPUDASE_PROCESS1) * (WT / 63.9)^cov_wt_cl
    vc  <- exp(lvc  + etalvc)  * (WT / 63.9)^cov_wt_vc * (cov_prod_vc^FORM_OLIPUDASE_PROCESS1)
    vp  <- exp(lvp  + etalvp)  * (WT / 63.9)^cov_wt_vp * (cov_prod_vp^FORM_OLIPUDASE_PROCESS1)
    vp2 <- exp(lvp2 + etalvp2) * (WT / 63.9)^cov_wt_vp2
    q   <- exp(lq)
    q2  <- exp(lq2)

    # Micro-constants (poster PK schematic red box)
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # Three-compartment IV infusion system with linear elimination from central
    # Amounts in mg, volumes in L -> central / vc in mg/L = ug/mL.
    d/dt(central)     <- -k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2 - kel * central
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1
    d/dt(peripheral2) <-  k13 * central - k31 * peripheral2

    # Observation and proportional residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
