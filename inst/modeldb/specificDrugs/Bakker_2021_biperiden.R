Bakker_2021_biperiden <- function() {
  description <- paste(
    "Two-compartment oral population PK model with absorption lag time and one",
    "transit compartment for biperiden hydrochloride in healthy elderly",
    "subjects, coupled with six direct concentration-effect pharmacodynamic",
    "models describing change from baseline in adaptive tracking (linear),",
    "0-back reaction time (sigmoid Emax), 1-back and 2-back reaction time",
    "(linear), and 1-back and 2-back accuracy (linear). Includes correlated",
    "IIV on Vc/F and CL/F, between-occasion variability on lag time, ka, and",
    "CL/F, and IIV on adaptive tracking slope, 0-back Emax, and 2-back",
    "accuracy slope."
  )
  reference <- paste(
    "Bakker C, van Esdonk MJ, Stuurman RFE, Borghans LGJM, de Kam ML,",
    "van Gerven JMA, Groeneveld GJ. Biperiden Challenge Model in Healthy",
    "Elderly as Proof-of-Pharmacology Tool: A Randomized, Placebo-Controlled",
    "Trial. J Clin Pharmacol. 2021;61(11):1466-1478.",
    "doi:10.1002/jcph.1913."
  )
  vignette <- "Bakker_2021_biperiden"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    OCC = list(
      description = "Integer active dosing-occasion index (1 or 2) for between-occasion variability on lag time, ka, and CL/F",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Each subject received biperiden on two active occasions (2 mg and",
        "4 mg) in a 3-way crossover study with placebo separated by a 1-week",
        "washout (Bakker 2021 Methods 'Trial Design and Subjects'). OCC = 1",
        "and OCC = 2 select the two shared-variance occasion random effects",
        "(NONMEM $OMEGA BLOCK(1) SAME); single-occasion simulations may set",
        "OCC = 1 throughout."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in stepwise covariate search (forward P < 0.01, backward P < 0.001) on PK and PD parameters with IIV; not retained ('No covariates were identified', Bakker 2021 Results p. 1471).",
      source_name = "Age"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened in stepwise covariate search (forward P < 0.01, backward P < 0.001) on PK and PD parameters with IIV; not retained ('No covariates were identified', Bakker 2021 Results p. 1471).",
      source_name = "Sex"
    ),
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in stepwise covariate search (forward P < 0.01, backward P < 0.001) on PK and PD parameters with IIV; not retained ('No covariates were identified', Bakker 2021 Results p. 1471).",
      source_name = "Body weight"
    ),
    BMI = list(
      description = "Body mass index at baseline",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in stepwise covariate search (forward P < 0.01, backward P < 0.001) on PK and PD parameters with IIV; not retained ('No covariates were identified', Bakker 2021 Results p. 1471).",
      source_name = "BMI"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "biperiden hydrochloride",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "biperiden hydrochloride",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "biperiden hydrochloride",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "biperiden hydrochloride",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "69-78 years",
    age_mean = "71.6 years",
    weight_range = "56.2-88.7 kg",
    weight_mean = "76.2 kg",
    bmi_range = "20.5-31.1 kg/m^2",
    bmi_mean = "26.2 kg/m^2",
    sex_female_pct = 41.7,
    race_ethnicity = "Not reported",
    disease_state = "Healthy elderly volunteers (Mini-Mental State Examination >= 28)",
    dose_range = "Single oral doses of 2 mg and 4 mg biperiden hydrochloride (overencapsulated Akineton 2-mg tablets) and placebo in a 3-way crossover with 1-week washout",
    regions = "The Netherlands (Centre for Human Drug Research / Leiden University Medical Centre, Leiden)",
    notes = paste(
      "Demographics from Results 'Subjects' (p. 1469; 5 women, 7 men; inclusion",
      "age 65-80 years). PK samples collected predose and 0.5, 1, 1.5, 2, 2.5,",
      "4, 7, 10, and 22 h postdose; NeuroCart PD tests performed twice predose",
      "and 1, 2.5, 4, 7, and 22 h postdose. Netherlands Trial Register NL7146."
    )
  )

  ini({
    # ==================================================================
    # Pharmacokinetic structural parameters (Table 1, p. 1471)
    # Modeled as biperiden hydrochloride; relative bioavailability F = 1.
    # ==================================================================
    ltlag <- log(0.54)
    label("Absorption lag time (h)")
    # Table 1: 'Lag time, hours' = 0.54

    lka <- log(2.73)
    label("Absorption and transit rate constant (1/h)")
    # Table 1: 'Absorption rate constant, /hour' = 2.73

    lvc <- log(491.40)
    label("Apparent central volume of distribution Vc/F (L)")
    # Table 1: 'Volume of distribution-central, L/F' = 491.40

    lvp <- log(1537.00)
    label("Apparent peripheral volume of distribution Vp/F (L)")
    # Table 1: 'Volume of distribution-peripheral, L/F' = 1537.00

    lq <- log(79.03)
    label("Apparent inter-compartmental clearance Q/F (L/h)")
    # Table 1: 'Intercompartmental clearance, L/h/F' = 79.03

    lcl <- log(78.06)
    label("Apparent clearance CL/F (L/h)")
    # Table 1: 'Clearance, L/h/F' = 78.06

    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability; assumed (fraction)")
    # Table 1 footnote: 'A relative bioavailability of 1 was assumed.'

    # ==================================================================
    # PK inter-individual and between-occasion variability (Table 1)
    # Footnote: 'CV% calculated by sqrt(e^omega^2 - 1)' -> omega^2 = log(CV^2 + 1).
    # Covariance IIV Vd-central versus clearance = 0.74 (r = 0.9014).
    # ==================================================================
    etalvc + etalcl ~ c(
      0.489821,
      0.74, 1.375840
    ) # Table 1: IIV Vc = 79.5% (log(1+0.795^2)=0.489821), IIV CL = 172% (log(1+1.72^2)=1.375840), cov = 0.74

    # Between-occasion variability across the two active occasions (NONMEM SAME)
    etaiov_ltlag_1 ~ 0.446287        # Table 1: Lag time BOV = 75% (log(1+0.75^2)=0.446287)
    etaiov_ltlag_2 ~ fixed(0.446287) # Table 1: Lag time BOV shared variance, occasion 2

    etaiov_lka_1 ~ 0.670149        # Table 1: ka BOV = 97.7% (log(1+0.977^2)=0.670149)
    etaiov_lka_2 ~ fixed(0.670149) # Table 1: ka BOV shared variance, occasion 2

    etaiov_lcl_1 ~ 0.014297        # Table 1: CL BOV = 12% (log(1+0.12^2)=0.014297)
    etaiov_lcl_2 ~ fixed(0.014297) # Table 1: CL BOV shared variance, occasion 2

    # PK proportional residual error: sigma^2 = 0.03 -> SD = sqrt(0.03) = 0.173205
    propSd <- 0.173205
    label("Proportional residual error on plasma biperiden concentration (fraction)")
    # Table 1: 'Proportional residual error (sigma^2)' = 0.03

    # ==================================================================
    # Pharmacodynamic structural parameters (Results, p. 1471-1472; Figure 4)
    # All six significant PD models describe direct concentration-effect
    # change from baseline (no baseline or placebo/learning effect reported).
    # ==================================================================

    # 1. Adaptive tracking (% change from baseline; direct linear inhibitory)
    slope_adtrack <- -0.98
    label("Linear concentration-effect slope on adaptive tracking (%/(ng/mL))")
    # Results p. 1471: adaptive tracking slope = -0.98 percentage point/ng/mL (RSE 12.3%)

    etaslope_adtrack ~ 0.099824 # Results p. 1471: adaptive tracking slope IIV = 32.4% (log(1+0.324^2)=0.099824)

    addSd_adtrack <- fixed(0)
    label("Additive residual SD on adaptive tracking change; not reported (%)")
    # Not reported in Bakker 2021; set to 0

    # 2. N-back 0-back reaction time (ms change from baseline; direct sigmoid Emax)
    lec50 <- log(6.72)
    label("EC50 for 0-back reaction time sigmoid Emax model (ng/mL)")
    # Results p. 1471: 0-back RT EC50 = 6.72 ng/mL (RSE 23.2%)

    lemax <- log(288.5)
    label("Emax for 0-back reaction time sigmoid Emax model (ms)")
    # Results p. 1471: 0-back RT Emax = 288.5 milliseconds (RSE 24.1%)

    hill <- 2.25
    label("Hill coefficient for 0-back reaction time sigmoid Emax model (unitless)")
    # Results p. 1471: 0-back RT Hill coefficient = 2.25 (RSE 18.9%)

    etalemax ~ 0.128305 # Results p. 1471: 0-back RT Emax IIV = 37.0% (log(1+0.37^2)=0.128305)

    addSd_nb0rt <- fixed(0)
    label("Additive residual SD on 0-back reaction time change; not reported (ms)")
    # Not reported in Bakker 2021; set to 0

    # 3. N-back 1-back reaction time (ms change from baseline; direct linear)
    slope_nb1rt <- 16.18
    label("Linear concentration-effect slope on 1-back reaction time (ms/(ng/mL))")
    # Results p. 1472: 1-back RT slope = 16.18 ms/ng/mL (RSE 16.5%; no IIV)

    addSd_nb1rt <- fixed(0)
    label("Additive residual SD on 1-back reaction time change; not reported (ms)")
    # Not reported in Bakker 2021; set to 0

    # 4. N-back 2-back reaction time (ms change from baseline; direct linear)
    slope_nb2rt <- 11.08
    label("Linear concentration-effect slope on 2-back reaction time (ms/(ng/mL))")
    # Results p. 1472: 2-back RT slope = 11.08 ms/ng/mL (RSE 28.6%; no IIV)

    addSd_nb2rt <- fixed(0)
    label("Additive residual SD on 2-back reaction time change; not reported (ms)")
    # Not reported in Bakker 2021; set to 0

    # 5. N-back 1-back accuracy (change from baseline; direct linear)
    slope_nb1acc <- -0.011
    label("Linear concentration-effect slope on 1-back accuracy (1/(ng/mL))")
    # Results p. 1472: 1-back accuracy slope = -0.011 /ng/mL (RSE 46.7%; no IIV)

    addSd_nb1acc <- fixed(0)
    label("Additive residual SD on 1-back accuracy change; not reported (unitless)")
    # Not reported in Bakker 2021; set to 0

    # 6. N-back 2-back accuracy (change from baseline; direct linear)
    # Note: Results text on p. 1472 prints '-0.2/ng/mL' (decimal typo),
    # whereas Figure 4A middle plots -0.40 at 20 ug/L (slope = -0.02 /(ng/mL)),
    # consistent with Figure 2 observed peak change (-0.13 after 4 mg).
    slope_nb2acc <- -0.02
    label("Linear concentration-effect slope on 2-back accuracy (1/(ng/mL))")
    # Figure 4A middle (-0.40 at 20 ug/L -> -0.02 /(ng/mL)); text typo '-0.2/ng/mL' (RSE 31.0%)

    etaslope_nb2acc ~ 0.459767 # Results p. 1472: 2-back accuracy slope IIV = 76.4% (log(1+0.764^2)=0.459767)

    addSd_nb2acc <- fixed(0)
    label("Additive residual SD on 2-back accuracy change; not reported (unitless)")
    # Not reported in Bakker 2021; set to 0
  })

  model({
    # 1. Occasion indicators for between-occasion variability
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_tlag <- oc1 * etaiov_ltlag_1 + oc2 * etaiov_ltlag_2
    iov_ka   <- oc1 * etaiov_lka_1   + oc2 * etaiov_lka_2
    iov_cl   <- oc1 * etaiov_lcl_1   + oc2 * etaiov_lcl_2

    # 2. Individual PK parameters
    tlag <- exp(ltlag + iov_tlag)
    ka   <- exp(lka   + iov_ka)
    vc   <- exp(lvc   + etalvc)
    vp   <- exp(lvp)
    q    <- exp(lq)
    cl   <- exp(lcl   + etalcl + iov_cl)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 4. PK ODE system: depot -> transit1 -> central <-> peripheral1
    d/dt(depot)       <- -ka * depot
    d/dt(transit1)    <-  ka * depot - ka * transit1
    d/dt(central)     <-  ka * transit1 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Bioavailability and absorption lag time
    f(depot)    <- exp(lfdepot)
    alag(depot) <- tlag

    # 6. Plasma concentration (mg / L = ug/mL; multiply by 1000 -> ng/mL = ug/L)
    Cc <- 1000 * central / vc

    # 7. Direct concentration-effect PD outputs (change from baseline)
    slope_adtrack_i <- slope_adtrack * exp(etaslope_adtrack)
    emax_i          <- exp(lemax + etalemax)
    ec50            <- exp(lec50)
    slope_nb2acc_i  <- slope_nb2acc * exp(etaslope_nb2acc)

    adtrack <- slope_adtrack_i * Cc
    nb0rt   <- emax_i * (Cc^hill) / (ec50^hill + Cc^hill)
    nb1rt   <- slope_nb1rt * Cc
    nb2rt   <- slope_nb2rt * Cc
    nb1acc  <- slope_nb1acc * Cc
    nb2acc  <- slope_nb2acc_i * Cc

    # 8. Observation error models
    Cc      ~ prop(propSd)
    adtrack ~ add(addSd_adtrack)
    nb0rt   ~ add(addSd_nb0rt)
    nb1rt   ~ add(addSd_nb1rt)
    nb2rt   ~ add(addSd_nb2rt)
    nb1acc  ~ add(addSd_nb1acc)
    nb2acc  ~ add(addSd_nb2acc)
  })
}
