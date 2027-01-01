Helfer_2021_ceftaroline <- function() {
  description <- paste(
    "Four-compartment population PK model for intravenous ceftaroline",
    "(following ceftaroline fosamil infusion) in healthy male volunteers,",
    "fitted jointly to total plasma concentrations and free skeletal muscle",
    "and subcutaneous adipose tissue microdialysate concentrations (Helfer",
    "2021, PAGE 29 Abstr 9704). Unbound two-compartment plasma disposition",
    "(CL, Vc, Q, Vp; 100% conversion of ceftaroline fosamil to ceftaroline",
    "and 20% plasma protein binding, fu = 0.8, relating unbound plasma Cu to",
    "total plasma Cc = Cu / fu) linked to muscle and subcutaneous tissue",
    "(adipose) compartments with fixed apparent volumes and asymmetric",
    "bidirectional transport clearances (CLin, CLout). Exponential IIV on",
    "CL, Vc, CLin,muscle, and CLin,subcutaneous; no covariates retained;",
    "residual error magnitudes were not reported in the conference abstract",
    "and are encoded as fixed(0).",
    sep = " "
  )
  reference <- paste(
    "Helfer VE, Zeitlinger M, de Araujo BV, Dalla Costa T.",
    "Population pharmacokinetic modeling of ceftaroline characterizing tissue distribution following different ceftaroline fosamil infusion regimens to volunteers undergoing muscle and subcutaneous tissue microdialysis.",
    "PAGE 29 (2021) Abstr 9704 [www.page-meeting.org/?abstract=9704].",
    sep = " "
  )
  vignette <- "Helfer_2021_ceftaroline"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "ceftaroline (unbound)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "ceftaroline (unbound)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    muscle = list(
      analyte = "ceftaroline (unbound, skeletal muscle interstitial fluid)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    adipose = list(
      analyte = "ceftaroline (unbound, subcutaneous adipose tissue interstitial fluid)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  # Covariates screened in Helfer 2021 (PAGE 29 Abstr 9704 Results) but not
  # retained: "None of the covariates tested (weight, age, serum creatinine,
  # and creatinine clearance) had substantial effects on CPT exposure."
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested during covariate screening and not retained (no substantial effect on ceftaroline exposure). Cohort median 74.5 kg, range 63-106 kg (PAGE 29 Abstr 9704 Methods/Results).",
      source_name = "weight"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested during covariate screening and not retained (no substantial effect on ceftaroline exposure). Cohort median 28 years, range 24-50 years (PAGE 29 Abstr 9704 Methods/Results).",
      source_name = "age"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Tested during covariate screening and not retained (no substantial effect on ceftaroline exposure). Distribution and units not reported in the PAGE 29 abstract.",
      source_name = "serum creatinine"
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = "Tested during covariate screening and not retained (no substantial effect on ceftaroline exposure). Estimation formula, distribution, and units not reported in the PAGE 29 abstract.",
      source_name = "creatinine clearance"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    n_observations = 844L,
    age_range = "24-50 years",
    age_median = "28 years",
    weight_range = "63-106 kg",
    weight_median = "74.5 kg",
    sex_female_pct = 0,
    disease_state = "Healthy male volunteers undergoing skeletal muscle and subcutaneous tissue microdialysis.",
    dose_range = "Ceftaroline fosamil 600 mg IV q8h as 2-h infusion (n = 6, 4 doses) or 600 mg IV q12h as 1-h infusion (n = 6, 3 doses).",
    regions = "Austria (Medical University of Vienna; clinical dataset of Matzneller et al. 2016, Antimicrob Agents Chemother 60:3617-3625).",
    notes = paste(
      "Source is PAGE 29 (2021) conference abstract 9704 (Poster: Drug/Disease Modelling - Infection).",
      "Total plasma and free microdialysate ceftaroline concentrations in muscle and subcutaneous tissue",
      "following the first and last doses (steady-state), totalizing 844 data points from 12 healthy males.",
      "Estimated in NONMEM 7.4 with FOCEI; parameter estimates reported as nonparametric bootstrap (n = 1000) mean [95% CI].",
      "100% conversion of ceftaroline fosamil (CPT-F) to ceftaroline (CPT) and 20% plasma protein binding (fu = 0.8) assumed.",
      "Residual error magnitudes are not reported in the abstract (encoded as fixed(0)).",
      "A later full paper extending this work to soft-tissue and CSF popPK was published by Helfer VE et al.,",
      "Antimicrob Agents Chemother 2022;66(9):e00741-22 (doi:10.1128/aac.00741-22); this model encodes only the PAGE 2021 abstract.",
      sep = " "
    )
  )

  ini({
    # Structural plasma PK parameters (unbound scale, bootstrap mean [95% CI]
    # from Helfer 2021 PAGE 29 Abstr 9704 Results).
    lcl <- log(13.88); label("Unbound elimination clearance CL (L/h)")                    # PAGE 29 Abstr 9704 Results: CL 13.88 L/h [12.65-15.21]
    lvc <- log(18.38); label("Unbound central volume of distribution Vc (L)")           # PAGE 29 Abstr 9704 Results: Vc 18.38 L [16.56-20.22]
    lq  <- log(5.16);  label("Unbound intercompartmental clearance Q (L/h)")            # PAGE 29 Abstr 9704 Results: Q 5.16 L/h [4.10-6.61]
    lvp <- log(8.73);  label("Unbound peripheral volume of distribution Vp (L)")        # PAGE 29 Abstr 9704 Results: Vp 8.73 L [7.16-10.60]

    # Muscle microdialysis tissue compartment (Results): bidirectional
    # transport clearances CLin and CLout and apparent volume fixed at 2.48 L.
    lcl_muscle_influx <- log(3.89);  label("Influx clearance central to muscle CLin,muscle (L/h)")   # PAGE 29 Abstr 9704 Results: CLin muscle 3.89 L/h [3.04-5.16]
    lcl_muscle_efflux <- log(7.34);  label("Efflux clearance muscle to central CLout,muscle (L/h)")  # PAGE 29 Abstr 9704 Results: CLout muscle 7.34 L/h [6.01-9.27]
    lv_muscle <- fixed(log(2.48));   label("Apparent volume of muscle compartment (L)")              # PAGE 29 Abstr 9704 Results: apparent volume muscle 2.48 L (fixed)

    # Subcutaneous adipose tissue microdialysis compartment (Results):
    # bidirectional transport clearances CLin and CLout and apparent volume
    # fixed at 2.31 L. Mapped to canonical compartment name adipose.
    lcl_adipose_influx <- log(3.44); label("Influx clearance central to subcutaneous tissue CLin,sc (L/h)")  # PAGE 29 Abstr 9704 Results: CLin subcutaneous 3.44 L/h [2.47-4.90]
    lcl_adipose_efflux <- log(5.85); label("Efflux clearance subcutaneous tissue to central CLout,sc (L/h)") # PAGE 29 Abstr 9704 Results: CLout subcutaneous 5.85 L/h [4.44-7.62]
    lv_adipose <- fixed(log(2.31));  label("Apparent volume of subcutaneous tissue compartment (L)")         # PAGE 29 Abstr 9704 Results: apparent volume subcutaneous 2.31 L (fixed)

    # Plasma protein binding: 20% bound assumed -> unbound fraction fu = 0.8.
    fu <- fixed(0.8); label("Fraction unbound in plasma, assumed from 20% protein binding (fraction)") # PAGE 29 Abstr 9704 Results: 20% plasma protein binding -> fu = 0.8

    # Inter-individual variability (CV%, exponential model; PAGE 29 Abstr 9704
    # Results). Converted to log-scale variance omega^2 = log(1 + CV^2).
    etalcl                ~ log(1 + 0.146^2) # PAGE 29 Abstr 9704 Results: IIV CL 14.6% CV
    etalvc                ~ log(1 + 0.156^2) # PAGE 29 Abstr 9704 Results: IIV Vc 15.6% CV
    etalcl_muscle_influx  ~ log(1 + 0.281^2) # PAGE 29 Abstr 9704 Results: IIV CLin,muscle 28.1% CV
    etalcl_adipose_influx ~ log(1 + 0.316^2) # PAGE 29 Abstr 9704 Results: IIV CLin,subcutaneous 31.6% CV

    # Residual unexplained variability is not reported in the PAGE 29 abstract.
    # Encoded as fixed(0) rather than substituting class-typical placeholders;
    # documented in the vignette Assumptions and deviations section.
    propSd          <- fixed(0); label("Proportional residual error, total plasma; not published in abstract (fraction)")              # Not reported in PAGE 29 Abstr 9704
    propSd_Cmuscle  <- fixed(0); label("Proportional residual error, muscle microdialysate; not published in abstract (fraction)")     # Not reported in PAGE 29 Abstr 9704
    propSd_Cadipose <- fixed(0); label("Proportional residual error, subcutaneous microdialysate; not published in abstract (fraction)") # Not reported in PAGE 29 Abstr 9704
  })

  model({
    # Individual structural parameters (exponential IIV; no retained covariates).
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q  <- exp(lq)
    vp <- exp(lvp)

    cl_muscle_influx  <- exp(lcl_muscle_influx + etalcl_muscle_influx)
    cl_muscle_efflux  <- exp(lcl_muscle_efflux)
    v_muscle          <- exp(lv_muscle)

    cl_adipose_influx <- exp(lcl_adipose_influx + etalcl_adipose_influx)
    cl_adipose_efflux <- exp(lcl_adipose_efflux)
    v_adipose         <- exp(lv_adipose)

    # Four-compartment disposition on the unbound scale (central, peripheral1,
    # muscle, and subcutaneous adipose tissue). Doses enter central directly
    # (100% conversion of ceftaroline fosamil to ceftaroline assumed).
    d/dt(central) <- -(cl / vc + q / vc + cl_muscle_influx / vc + cl_adipose_influx / vc) * central +
      q / vp * peripheral1 +
      cl_muscle_efflux / v_muscle * muscle +
      cl_adipose_efflux / v_adipose * adipose
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(muscle)      <- cl_muscle_influx / vc * central - cl_muscle_efflux / v_muscle * muscle
    d/dt(adipose)     <- cl_adipose_influx / vc * central - cl_adipose_efflux / v_adipose * adipose

    # Unbound plasma (Cu), total plasma (Cc = Cu / fu), and free tissue
    # microdialysate concentrations (mg/L).
    Cc_unbound       <- central / vc
    Cc       <- Cc_unbound / fu
    Cmuscle  <- muscle / v_muscle
    Cadipose <- adipose / v_adipose

    Cc       ~ prop(propSd)
    Cmuscle  ~ prop(propSd_Cmuscle)
    Cadipose ~ prop(propSd_Cadipose)
  })
}
