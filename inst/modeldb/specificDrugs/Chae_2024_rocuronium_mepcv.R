Chae_2024_rocuronium_mepcv <- function() {
  description <- paste(
    "Bi-exponential nonlinear mixed-effects regression relating",
    "within-subject motor-evoked potential (MEP) standard deviation and",
    "coefficient of variation (CV = sigma / mu) to mean MEP amplitude",
    "(MEP_MEAN, uV) across four skeletal muscles (deltoid, abductor",
    "pollicis brevis, tibialis anterior, and abductor hallucis) in 100",
    "adults undergoing brain tumor removal surgery under rocuronium",
    "neuromuscular blockade (Chae 2024, Table 3). Encodes the Equation S9",
    "form without log(2) (cv = cvamp_fast * exp(-MEP_MEAN / amp50_fast) +",
    "cvamp_slow * exp(-MEP_MEAN / amp50_slow); sd = cv * MEP_MEAN), which",
    "reproduces Table 3 target-CV amplitudes for APB, TA, and AH and",
    "tracks the Figure 3A loess smooths across all four muscles (see",
    "vignette for comparison against printed Equation S8). Companion to",
    "the rocuronium PKPD model Chae_2024_rocuronium.R.",
    sep = " "
  )
  reference <- paste(
    "Chae D, Kim HC, Park HH, Yoo J, Park YG, Kwak KW, Kim D, Park J,",
    "Han DW. Quantitative Analysis of the Effect of Neuromuscular",
    "Blockade on Motor-Evoked Potentials in Patients Undergoing Brain",
    "Tumor Removal Surgery: A Prospective, Single-Arm, Open-Label",
    "Observational Study. J Clin Med. 2024;13(15):4281.",
    "doi:10.3390/jcm13154281. PMID: 39124548. PMCID: PMC11312558.",
    sep = " "
  )
  vignette <- "Chae_2024_rocuronium"
  units <- list(
    time = "min",
    dosing = "(none; algebraic within-subject MEP variability regression driven by MEP_MEAN)",
    concentration = "(outputs sd_mep_<muscle> in uV and cv_mep_<muscle> as dimensionless fraction; driving covariate MEP_MEAN in uV)"
  )

  covariateData <- list(
    MEP_MEAN = list(
      description = "Mean peak-to-peak intraoperative motor-evoked potential (MEP) amplitude driving the bi-exponential CV and SD regression",
      units = "uV",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Positive mean MEP amplitude (mu, uV), supplied as a continuous",
        "input covariate (e.g., from observed replicate MEP recordings",
        "or from Chae_2024_rocuronium.R predictions). Note that Table 3's",
        "sub-heading prints '(mV)' by typographical error; Section 3.4,",
        "Figure 3A, Table 2, and Table S2 confirm all MEP amplitudes are",
        "in microvolts (uV).",
        sep = " "
      ),
      source_name = "mu"
    )
  )

  paper_specific_parameters <- c(
    "lamp50_fast_mep_abductor_hallucis",
    "lamp50_fast_mep_abductor_pollicis_brevis",
    "lamp50_fast_mep_deltoid",
    "lamp50_fast_mep_tibialis_anterior",
    "lamp50_slow_mep_abductor_hallucis",
    "lamp50_slow_mep_abductor_pollicis_brevis",
    "lamp50_slow_mep_deltoid",
    "lamp50_slow_mep_tibialis_anterior",
    "lcvamp_fast_mep_abductor_hallucis",
    "lcvamp_fast_mep_abductor_pollicis_brevis",
    "lcvamp_fast_mep_deltoid",
    "lcvamp_fast_mep_tibialis_anterior",
    "lcvamp_slow_mep_abductor_hallucis",
    "lcvamp_slow_mep_abductor_pollicis_brevis",
    "lcvamp_slow_mep_deltoid",
    "lcvamp_slow_mep_tibialis_anterior"
  )

  population <- list(
    species = "human",
    n_subjects = 100L,
    n_studies = 1L,
    age_range = ">= 19 years (adult inclusion criterion; summary statistics not reported in Table 1)",
    weight_range = "mean 64 +/- 12 kg (Table 1)",
    sex_female_pct = 59.0,
    race_ethnicity = "Not reported (single-centre Korean surgical cohort, Seoul)",
    disease_state = "Adults (ASA Physical Status I-III) undergoing brain tumor removal surgery under propofol/remifentanil total intravenous anesthesia with intraoperative MEP monitoring",
    dose_range = "Single intubating IV bolus of rocuronium bromide 0.6 mg/kg",
    regions = "South Korea (Yonsei University Gangnam Severance Hospital, Seoul; NCT04768400)",
    notes = paste(
      "Same 100-patient cohort as Chae_2024_rocuronium.R (Table 1).",
      "Replicate MEP amplitudes were summarized by mean (mu) and",
      "within-subject standard deviation (sigma), and sigma was regressed",
      "on mu per muscle via nonlinear mixed-effects modeling in Monolix",
      "2023R1 (Section 3.4, Table 3, Figure 3).",
      sep = " "
    )
  )

  ini({
    # Deltoid bi-exponential CV parameters (Table 3)
    lcvamp_fast_mep_deltoid <- log(0.211); label("Fast-component zero-amplitude CV intercept alpha1 in deltoid muscle (fraction)")       # Table 3: Del alpha1 = 0.211 (RSE 16.1%)
    lcvamp_slow_mep_deltoid <- log(0.195); label("Slow-component zero-amplitude CV intercept alpha2 in deltoid muscle (fraction)")       # Table 3: Del alpha2 = 0.195 (RSE 12.1%)
    lamp50_fast_mep_deltoid <- log(290);   label("Fast-component characteristic decay MEP amplitude mu50,1 in deltoid muscle (uV)")      # Table 3: Del mu50,1 = 290 uV (RSE 33.5%)
    lamp50_slow_mep_deltoid <- log(4588);  label("Slow-component characteristic decay MEP amplitude mu50,2 in deltoid muscle (uV)")      # Table 3: Del mu50,2 = 4588 uV (RSE 18.6%)

    # Abductor pollicis brevis (APB) bi-exponential CV parameters (Table 3)
    lcvamp_fast_mep_abductor_pollicis_brevis <- log(0.281); label("Fast-component zero-amplitude CV intercept alpha1 in abductor pollicis brevis muscle (fraction)")  # Table 3: APB alpha1 = 0.281 (RSE 11.2%)
    lcvamp_slow_mep_abductor_pollicis_brevis <- log(0.197); label("Slow-component zero-amplitude CV intercept alpha2 in abductor pollicis brevis muscle (fraction)")  # Table 3: APB alpha2 = 0.197 (RSE 6.52%)
    lamp50_fast_mep_abductor_pollicis_brevis <- log(596);   label("Fast-component characteristic decay MEP amplitude mu50,1 in abductor pollicis brevis muscle (uV)") # Table 3: APB mu50,1 = 596 uV (RSE 17.0%)
    lamp50_slow_mep_abductor_pollicis_brevis <- log(94800); label("Slow-component characteristic decay MEP amplitude mu50,2 in abductor pollicis brevis muscle (uV)") # Table 3: APB mu50,2 = 94800 uV (RSE 48.8%)

    # Tibialis anterior (TA) bi-exponential CV parameters (Table 3)
    lcvamp_fast_mep_tibialis_anterior <- log(0.300); label("Fast-component zero-amplitude CV intercept alpha1 in tibialis anterior muscle (fraction)")  # Table 3: TA alpha1 = 0.3 (RSE 16.2%)
    lcvamp_slow_mep_tibialis_anterior <- log(0.213); label("Slow-component zero-amplitude CV intercept alpha2 in tibialis anterior muscle (fraction)")  # Table 3: TA alpha2 = 0.213 (RSE 10.1%)
    lamp50_fast_mep_tibialis_anterior <- log(410);   label("Fast-component characteristic decay MEP amplitude mu50,1 in tibialis anterior muscle (uV)") # Table 3: TA mu50,1 = 410 uV (RSE 21.7%)
    lamp50_slow_mep_tibialis_anterior <- log(15200); label("Slow-component characteristic decay MEP amplitude mu50,2 in tibialis anterior muscle (uV)") # Table 3: TA mu50,2 = 15200 uV (RSE 112%)

    # Abductor hallucis (AH) bi-exponential CV parameters (Table 3)
    lcvamp_fast_mep_abductor_hallucis <- log(0.272); label("Fast-component zero-amplitude CV intercept alpha1 in abductor hallucis muscle (fraction)")  # Table 3: AH alpha1 = 0.272 (RSE 9.56%)
    lcvamp_slow_mep_abductor_hallucis <- log(0.275); label("Slow-component zero-amplitude CV intercept alpha2 in abductor hallucis muscle (fraction)")  # Table 3: AH alpha2 = 0.275 (RSE 7.84%)
    lamp50_fast_mep_abductor_hallucis <- log(122);   label("Fast-component characteristic decay MEP amplitude mu50,1 in abductor hallucis muscle (uV)") # Table 3: AH mu50,1 = 122 uV (RSE 57.8%)
    lamp50_slow_mep_abductor_hallucis <- log(13300); label("Slow-component characteristic decay MEP amplitude mu50,2 in abductor hallucis muscle (uV)") # Table 3: AH mu50,2 = 13300 uV (RSE 55.8%)

    # Between-subject variability (Table 3 'Random effect'; Monolix log-normal SD squared to variance)
    etalcvamp_fast_mep_deltoid ~ 0.531^2 # Table 3: Del random effect alpha1 = 0.531 (RSE 26.1%)
    etalcvamp_slow_mep_deltoid ~ 0.139^2 # Table 3: Del random effect alpha2 = 0.139 (RSE 47.3%)
    etalamp50_fast_mep_deltoid ~ 0.958^2 # Table 3: Del random effect mu50,1 = 0.958 (RSE 25.0%)
    etalamp50_slow_mep_deltoid ~ 0.552^2 # Table 3: Del random effect mu50,2 = 0.552 (RSE 35.0%)

    etalcvamp_fast_mep_abductor_pollicis_brevis ~ 0.437^2 # Table 3: APB random effect alpha1 = 0.437 (RSE 32.0%)
    etalcvamp_slow_mep_abductor_pollicis_brevis ~ 0.167^2 # Table 3: APB random effect alpha2 = 0.167 (RSE 30.1%)
    etalamp50_fast_mep_abductor_pollicis_brevis ~ 0.822^2 # Table 3: APB random effect mu50,1 = 0.822 (RSE 19.3%)
    etalamp50_slow_mep_abductor_pollicis_brevis ~ 1.04^2  # Table 3: APB random effect mu50,2 = 1.04 (RSE 80.9%)

    etalcvamp_fast_mep_tibialis_anterior ~ 0.553^2 # Table 3: TA random effect alpha1 = 0.553 (RSE 22.1%)
    etalcvamp_slow_mep_tibialis_anterior ~ 0.159^2 # Table 3: TA random effect alpha2 = 0.159 (RSE 29.0%)
    etalamp50_fast_mep_tibialis_anterior ~ 1.02^2  # Table 3: TA random effect mu50,1 = 1.02 (RSE 19.0%)
    etalamp50_slow_mep_tibialis_anterior ~ 0.862^2 # Table 3: TA random effect mu50,2 = 0.862 (RSE 69.0%)

    etalcvamp_fast_mep_abductor_hallucis ~ 0.269^2 # Table 3: AH random effect alpha1 = 0.269 (RSE 47.1%)
    etalcvamp_slow_mep_abductor_hallucis ~ 0.135^2 # Table 3: AH random effect alpha2 = 0.135 (RSE 31.0%)
    etalamp50_fast_mep_abductor_hallucis ~ 2.03^2  # Table 3: AH random effect mu50,1 = 2.03 (RSE 33.5%)
    etalamp50_slow_mep_abductor_hallucis ~ 0.925^2 # Table 3: AH random effect mu50,2 = 0.925 (RSE 32.7%)

    # Residual error on fitted SD (sigma): not reported in Chae 2024; held at 0.
    addSd_sd_mep_deltoid                  <- fixed(0); label("Additive residual SD on deltoid MEP SD; not reported in source (uV)")                  # Not reported in Chae 2024
    addSd_sd_mep_abductor_pollicis_brevis <- fixed(0); label("Additive residual SD on abductor pollicis brevis MEP SD; not reported in source (uV)") # Not reported in Chae 2024
    addSd_sd_mep_tibialis_anterior        <- fixed(0); label("Additive residual SD on tibialis anterior MEP SD; not reported in source (uV)")        # Not reported in Chae 2024
    addSd_sd_mep_abductor_hallucis        <- fixed(0); label("Additive residual SD on abductor hallucis MEP SD; not reported in source (uV)")        # Not reported in Chae 2024
  })

  model({
    # Individual bi-exponential parameters (Table 3)
    cvamp_fast_mep_deltoid <- exp(lcvamp_fast_mep_deltoid + etalcvamp_fast_mep_deltoid)
    cvamp_slow_mep_deltoid <- exp(lcvamp_slow_mep_deltoid + etalcvamp_slow_mep_deltoid)
    amp50_fast_mep_deltoid <- exp(lamp50_fast_mep_deltoid + etalamp50_fast_mep_deltoid)
    amp50_slow_mep_deltoid <- exp(lamp50_slow_mep_deltoid + etalamp50_slow_mep_deltoid)

    cvamp_fast_mep_abductor_pollicis_brevis <- exp(lcvamp_fast_mep_abductor_pollicis_brevis + etalcvamp_fast_mep_abductor_pollicis_brevis)
    cvamp_slow_mep_abductor_pollicis_brevis <- exp(lcvamp_slow_mep_abductor_pollicis_brevis + etalcvamp_slow_mep_abductor_pollicis_brevis)
    amp50_fast_mep_abductor_pollicis_brevis <- exp(lamp50_fast_mep_abductor_pollicis_brevis + etalamp50_fast_mep_abductor_pollicis_brevis)
    amp50_slow_mep_abductor_pollicis_brevis <- exp(lamp50_slow_mep_abductor_pollicis_brevis + etalamp50_slow_mep_abductor_pollicis_brevis)

    cvamp_fast_mep_tibialis_anterior <- exp(lcvamp_fast_mep_tibialis_anterior + etalcvamp_fast_mep_tibialis_anterior)
    cvamp_slow_mep_tibialis_anterior <- exp(lcvamp_slow_mep_tibialis_anterior + etalcvamp_slow_mep_tibialis_anterior)
    amp50_fast_mep_tibialis_anterior <- exp(lamp50_fast_mep_tibialis_anterior + etalamp50_fast_mep_tibialis_anterior)
    amp50_slow_mep_tibialis_anterior <- exp(lamp50_slow_mep_tibialis_anterior + etalamp50_slow_mep_tibialis_anterior)

    cvamp_fast_mep_abductor_hallucis <- exp(lcvamp_fast_mep_abductor_hallucis + etalcvamp_fast_mep_abductor_hallucis)
    cvamp_slow_mep_abductor_hallucis <- exp(lcvamp_slow_mep_abductor_hallucis + etalcvamp_slow_mep_abductor_hallucis)
    amp50_fast_mep_abductor_hallucis <- exp(lamp50_fast_mep_abductor_hallucis + etalamp50_fast_mep_abductor_hallucis)
    amp50_slow_mep_abductor_hallucis <- exp(lamp50_slow_mep_abductor_hallucis + etalamp50_slow_mep_abductor_hallucis)

    # Bi-exponential CV and within-subject SD outputs (Supplement Eq. S9,
    # verified against Figure 3A loess smooths and Table 3 target-CV amplitudes)
    cv_mep_deltoid <- cvamp_fast_mep_deltoid * exp(-MEP_MEAN / amp50_fast_mep_deltoid) +
      cvamp_slow_mep_deltoid * exp(-MEP_MEAN / amp50_slow_mep_deltoid)
    sd_mep_deltoid <- cv_mep_deltoid * MEP_MEAN

    cv_mep_abductor_pollicis_brevis <- cvamp_fast_mep_abductor_pollicis_brevis * exp(-MEP_MEAN / amp50_fast_mep_abductor_pollicis_brevis) +
      cvamp_slow_mep_abductor_pollicis_brevis * exp(-MEP_MEAN / amp50_slow_mep_abductor_pollicis_brevis)
    sd_mep_abductor_pollicis_brevis <- cv_mep_abductor_pollicis_brevis * MEP_MEAN

    cv_mep_tibialis_anterior <- cvamp_fast_mep_tibialis_anterior * exp(-MEP_MEAN / amp50_fast_mep_tibialis_anterior) +
      cvamp_slow_mep_tibialis_anterior * exp(-MEP_MEAN / amp50_slow_mep_tibialis_anterior)
    sd_mep_tibialis_anterior <- cv_mep_tibialis_anterior * MEP_MEAN

    cv_mep_abductor_hallucis <- cvamp_fast_mep_abductor_hallucis * exp(-MEP_MEAN / amp50_fast_mep_abductor_hallucis) +
      cvamp_slow_mep_abductor_hallucis * exp(-MEP_MEAN / amp50_slow_mep_abductor_hallucis)
    sd_mep_abductor_hallucis <- cv_mep_abductor_hallucis * MEP_MEAN

    sd_mep_deltoid                  ~ add(addSd_sd_mep_deltoid)
    sd_mep_abductor_pollicis_brevis ~ add(addSd_sd_mep_abductor_pollicis_brevis)
    sd_mep_tibialis_anterior        ~ add(addSd_sd_mep_tibialis_anterior)
    sd_mep_abductor_hallucis        ~ add(addSd_sd_mep_abductor_hallucis)
  })
}
