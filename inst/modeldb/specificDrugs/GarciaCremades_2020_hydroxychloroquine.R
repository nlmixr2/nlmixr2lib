GarciaCremades_2020_hydroxychloroquine <- function() {
  description <- paste(
    "Two-compartment oral population PK model for hydroxychloroquine (Lim 2009,",
    "fixed inline) coupled to a clinical SARS-CoV-2 nasopharyngeal viral-kinetics",
    "PD model (logistic growth, natural death, linear plasma-concentration kill)",
    "and a linear plasma-concentration QTc-prolongation safety model in adults",
    "with COVID-19 (Garcia-Cremades 2020)."
  )
  reference <- c(
    paste(
      "Garcia-Cremades M, Solans BP, Hughes E, Ernest JP, Wallender E,",
      "Aweeka F, Luetkemeyer AF, Savic RM. Optimizing Hydroxychloroquine",
      "Dosing for Patients With COVID-19: An Integrative Modeling Approach",
      "for Effective Drug Repurposing. Clin Pharmacol Ther.",
      "2020;108(2):253-263. doi:10.1002/cpt.1856."
    ),
    paste(
      "Correction to 'Optimizing Hydroxychloroquine Dosing for Patients With",
      "COVID-19: An Integrative Modeling Approach for Effective Drug",
      "Repurposing'. Clin Pharmacol Ther. 2025;118(3):744-745.",
      "doi:10.1002/cpt.3755."
    ),
    paste(
      "Upstream population PK fixed inline: Lim HS, Im JS, Cho JY, Bae KS,",
      "Klein TA, Yeom JS, Kim TS, Choi JS, Jang IJ, Park JW. Pharmacokinetics",
      "of hydroxychloroquine and its clinical implications in chemoprophylaxis",
      "against malaria caused by Plasmodium vivax. Antimicrob Agents",
      "Chemother. 2009;53(4):1468-1475. doi:10.1128/AAC.00339-08."
    ),
    paste(
      "Upstream PK-QTc slope fixed inline: Ursing J, Rombo L, Eksborg S,",
      "Larson L, Bruvoll A, Tarning J, Rodrigues A, Kofoed PE. High-dose",
      "chloroquine for uncomplicated Plasmodium falciparum malaria is well",
      "tolerated and causes similar QT interval prolongation as standard-dose",
      "chloroquine in children. Antimicrob Agents Chemother.",
      "2020;64(3):e01846-19. doi:10.1128/AAC.01846-19."
    )
  )
  vignette <- "GarciaCremades_2020_hydroxychloroquine"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L",
    viral_load = "1/log2(CT)",
    QTc = "ms"
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a potential covariate on viral-kinetics parameters in the clinical COVID-19 cohort and not retained in the final model (Methods p. 255).",
      source_name = "age"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "unitless",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened as a potential covariate on viral-kinetics parameters in the clinical COVID-19 cohort and not retained in the final model (Methods p. 255).",
      source_name = "sex"
    ),
    CONMED_AZITHROMYCIN = list(
      description = "Concomitant azithromycin administration indicator (1 = yes, 0 = no)",
      units = "unitless",
      type = "binary",
      reference_category = "0 (no azithromycin)",
      notes = "Tested on viral load decline in the 6 patients receiving HCQ + azithromycin vs 14 receiving HCQ alone; effect was not significant and not retained (Methods p. 255; Results p. 257).",
      source_name = "concomitant azithromycin"
    ),
    SARS_VLOAD = list(
      description = "Baseline SARS-CoV-2 viral load",
      units = "1/log2(CT)",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a potential covariate on viral-kinetics parameters; not retained in the final model (two asymptomatic patients had lower baseline viral load and cleared virus by day 2; Results p. 257). Clinical status and time between symptom onset and inclusion were also tested and not retained.",
      source_name = "baseline viral load"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "hydroxychloroquine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "hydroxychloroquine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "hydroxychloroquine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    viral_load = list(
      analyte = "SARS-CoV-2",
      units = "1/log2(CT)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 116L,
    n_studies = 2L,
    disease_state = paste(
      "PCR-confirmed SARS-CoV-2 infection (COVID-19): 36 patients in the",
      "clinical PK/PD development cohort (16 supportive-care controls with 69",
      "swabs, 14 HCQ 200 mg TID with 93 swabs, 6 HCQ + azithromycin with 40",
      "swabs) and 80 patients in the external validation cohort (HCQ 200 mg",
      "TID + azithromycin for 10 days). Upstream HCQ popPK from healthy and",
      "Plasmodium vivax malaria-infected subjects (Lim 2009); upstream PK-QTc",
      "slope from children with P. falciparum malaria (Ursing 2020), validated",
      "in healthy adults (Mzayek 2007)."
    ),
    dose_range = paste(
      "Clinical cohort: oral hydroxychloroquine sulfate 200 mg TID (600 mg/day)",
      "for 6-10 days. Simulations: 200-800 mg BID for 5, 7, or 10 days with",
      "and without loading doses (400 mg HCQ sulfate = 310 mg HCQ free base)."
    ),
    regions = "France (clinical COVID-19 cohorts); South Korea (Lim 2009 PK); Guinea-Bissau (Ursing 2020 QTc)",
    baseline_viral_load = "Simulation median baseline CT = 27.13 (2.5-97.5%: 15.00-34.35), corresponding to viral load 1/log2(CT) = 0.2100 (0.1960-0.2560); assay LLOQ CT = 35 (0.1950).",
    baseline_qtc = "Assumed 394 +/- 30 ms SD for QTc prolongation simulations (Methods p. 255).",
    notes = paste(
      "The clinical development cohort (Gautret et al. 2020, Int J Antimicrob",
      "Agents 56:105949, ref 6) was retracted in December 2024 (PMC11718083,",
      "doi:10.1016/j.ijantimicag.2024.107416). Garcia-Cremades et al. published",
      "a June 2025 Correction (Clin Pharmacol Ther 118(3):744-745,",
      "doi:10.1002/cpt.3755, PMC12587333) confirming their article remains",
      "published without altering Table S1 parameter estimates. This packaged",
      "model implements the clinical PK/PD-viral (Eqs. 1-2) and linear QTc",
      "layers; the delayed immune-response term (Eq. 3, parameter IE) is",
      "omitted because IE is not reported in the publication or supplement."
    )
  )

  ini({
    # Upstream two-compartment oral HCQ plasma popPK (Lim et al. 2009 Table 3;
    # verified against Garcia-Cremades 2020 Fig 5a and Fig 6d). Doses are
    # entered as hydroxychloroquine sulfate (mg); lfdepot applies the
    # 310/400 = 0.775 sulfate-to-free-base salt conversion factor.
    lfdepot <- fixed(log(310 / 400)); label("Hydroxychloroquine sulfate-to-free-base salt factor (fraction)") # 400 mg HCQ sulfate = 310 mg HCQ free base (0.775); verified against Garcia-Cremades 2020 Fig 5a/6d
    lka     <- fixed(log(1.15));      label("First-order absorption rate constant from Lim 2009 (1/h)") # Lim 2009 Table 3 ka = 1.15 h^-1
    ltlag   <- fixed(log(0.389));     label("Absorption lag time from Lim 2009 (h)") # Lim 2009 Table 3 ALAG = 0.389 h
    lcl     <- fixed(log(10.9));      label("Apparent oral clearance from Lim 2009 (L/h)") # Lim 2009 Table 3 CL/F = 10.9 L/h
    lvc     <- fixed(log(437));       label("Apparent central volume of distribution from Lim 2009 (L)") # Lim 2009 Table 3 Vc/F = 437 L
    lq      <- fixed(log(45.1));      label("Apparent intercompartmental clearance from Lim 2009 (L/h)") # Lim 2009 Table 3 Q/F = 45.1 L/h
    lvp     <- fixed(log(1390));      label("Apparent peripheral volume of distribution from Lim 2009 (L)") # Lim 2009 Table 3 Vp/F = 1390 L

    # Clinical SARS-CoV-2 viral-kinetics PD parameters (Garcia-Cremades 2020
    # Table S1, Eqs. 1-2). Table S1 prints '(d-1)' for kg, kd, and sl with no
    # concentration unit on sl; timescale and VPC replication of Fig 3c confirm
    # the native units are 1/h for kg and kd and L/(mg*h) on total plasma Cc
    # for sl (see vignette Errata and author_queries/GarciaCremades_2020_hydroxychloroquine.yaml item q2).
    lpopmax     <- fixed(log(0.256));          label("Saturated maximal viral load MAXvirus on 1/log2(CT) scale (unitless)") # Garcia-Cremades 2020 Table S1 MAXvirus = 0.256 (FIX); corresponds to CT = 15.0
    lvirus0     <- fixed(log(1 / log2(27.13))); label("Typical baseline viral load at median CT 27.13 on 1/log2(CT) scale (unitless)") # Garcia-Cremades 2020 Results p. 259 median baseline CT = 27.13 (1/log2(27.13) = 0.2100)
    lkgrow      <- log(0.018);                 label("First-order viral growth rate constant kg (1/h)") # Garcia-Cremades 2020 Table S1 kg = 0.018 (RSE 41.29%); printed '(d-1)', verified as 1/h
    lkdeath     <- log(0.00305);               label("First-order natural viral death rate constant kd (1/h)") # Garcia-Cremades 2020 Table S1 kd = 0.00305 (RSE 29.58%); printed '(d-1)', verified as 1/h
    ldrug_slope <- log(0.00434);               label("Linear plasma hydroxychloroquine viral-kill slope sl (L/(mg*h))") # Garcia-Cremades 2020 Table S1 sl = 0.00434 (RSE 56.58%); printed '(d-1)', verified as L/(mg*h) on total Cc

    # Linear plasma concentration-QTc prolongation safety model
    # (Garcia-Cremades 2020 Methods p. 255; conservative upper 95% CI from
    # Ursing et al. 2020 ref 19).
    e0    <- fixed(394);   label("Typical baseline QTc interval (ms)") # Garcia-Cremades 2020 Methods p. 255 baseline QTc = 394 +/- 30 ms SD
    slope <- fixed(0.009); label("Linear plasma concentration-QTc prolongation slope from Ursing 2020 (ms/nM)") # Garcia-Cremades 2020 Methods p. 255 upper 95% CI from Ursing 2020 = 0.009 ms/nM

    # Inter-individual variability (Lim 2009 Table 3 PK variances,
    # Garcia-Cremades 2020 Table S1 viral growth IIV, and Methods p. 255
    # baseline QTc SD = 30 ms).
    etaltlag  ~ fixed(0.0359)          # Lim 2009 Table 3 ALAG IIV omega^2 = 0.0359
    etalcl    ~ fixed(0.161)           # Lim 2009 Table 3 CL/F IIV omega^2 = 0.161
    etalvc    ~ fixed(0.232)           # Lim 2009 Table 3 Vc/F IIV omega^2 = 0.232
    etalvp    ~ fixed(0.715)           # Lim 2009 Table 3 Vp/F IIV omega^2 = 0.715
    etalkgrow ~ log(0.5975^2 + 1)      # Garcia-Cremades 2020 Table S1 IIV Kg = 59.75% CV (RSE 47.71%); omega^2 = log(0.5975^2 + 1) = 0.3053
    etae0     ~ fixed(30^2)            # Garcia-Cremades 2020 Methods p. 255 baseline QTc SD = 30 ms; variance = 900 ms^2

    # Residual error on viral load (Garcia-Cremades 2020 Table S1).
    propSd <- 0.0435; label("Proportional residual error on viral load (fraction)") # Garcia-Cremades 2020 Table S1 Proportional error = 4.35% (RSE 13.81%)
  })

  model({
    # 1. Individual PK parameters (Lim 2009 Table 3)
    fdepot <- exp(lfdepot)
    ka     <- exp(lka)
    tlag   <- exp(ltlag + etaltlag)
    cl     <- exp(lcl + etalcl)
    vc     <- exp(lvc + etalvc)
    q      <- exp(lq)
    vp     <- exp(lvp + etalvp)

    # 2. Individual PD parameters (Garcia-Cremades 2020 Table S1 and Methods)
    popmax     <- exp(lpopmax)
    virus0     <- exp(lvirus0)
    kgrow      <- exp(lkgrow + etalkgrow)
    kdeath     <- exp(lkdeath)
    drug_slope <- exp(ldrug_slope)

    # 3. PK micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. PK ODEs (two-compartment oral with absorption lag)
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    alag(depot) <- tlag
    f(depot)    <- fdepot

    # Plasma hydroxychloroquine concentration: mg/L (= ug/mL), uM, and nM
    # (HCQ free-base molecular weight = 335.87 g/mol).
    Cc    <- central / vc
    Cc_uM <- Cc * 1000 / 335.87
    Cc_nM <- Cc * 1e6 / 335.87

    # 5. Clinical SARS-CoV-2 viral-kinetics ODE (Garcia-Cremades 2020 Eqs. 1-2;
    # Eq. 3 delayed immune term IR omitted because IE is unreported).
    edrug <- drug_slope * max(Cc, 0)
    d/dt(viral_load) <- kgrow * viral_load * (1 - viral_load / popmax) -
      kdeath * viral_load - edrug * viral_load
    viral_load(0) <- virus0

    # 6. Linear plasma concentration-QTc prolongation safety model
    # (Garcia-Cremades 2020 Methods p. 255; Ursing 2020 upper 95% CI).
    dQTc <- slope * max(Cc_nM, 0)
    QTc  <- (e0 + etae0) + dQTc

    # 7. Observation error model (viral load fitted with proportional error)
    viral_load ~ prop(propSd)
  })
}
