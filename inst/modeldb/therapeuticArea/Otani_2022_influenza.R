Otani_2022_influenza <- function() {
  description <- paste(
    "Susceptible-infectious-removed plus vaccination (SIR+V) pharmacometric",
    "epidemic model of weekly seasonal influenza symptomatic cases per",
    "sentinel (SIP CPS) in Tokyo, Japan across the 2010/2011 to 2018/2019",
    "influenza seasons (Otani 2022; Phoenix NLME 8.1 FOCE-ELS).",
    "Two ODE states represent the potential symptomatic influenza population",
    "cases per sentinel ('susceptible', A(t), initialised at",
    "rbase_susceptible = 540.91) and observed symptomatic influenza cases per",
    "sentinel ('infectious', B(t), observed as Cinfectious with combined",
    "additive-proportional residual error).",
    "Epidemic onset is realised as a 0.01 cases/sentinel seed bolus into",
    "'infectious' at t = 0 lagged by tlag = 16.51 weeks (alag(infectious) <-",
    "tlag), matching Phoenix NLME sequence{A = A0; sleep(Tlag); B = Basepop}.",
    "Transmission rate Kin = beta_trans * infectious * preventive_effect",
    "incorporates four circulating influenza strains (A/H1pdm09, A/H3N2,",
    "B/Victoria, B/Yamagata) via their seasonal strain fractions and",
    "preseasonal HI antibody seropositivity fractions.",
    "IMPORTANT ERRATUM / UNUSABLE FOR PREDICTION AS PRINTED: Table 1 reports",
    "theta_Slope = 0.5475 (and Supplementary Material 1 code prints",
    "tvSlope = 9.145, a copy of omega2_Slope), together with extreme",
    "log-scale inter-seasonal variances omega2 = 4.364 to 11.30 (e.g.",
    "omega2_Tlag = 11.30 on exp(eta), whereas text cites sqrt(11.30) = 3.36",
    "weeks). With Table 1 values as printed, the paper's own R0 formula",
    "Slope * A0 / Kout gives 1658 (vs Table 4 seasonal R0 1.29-3.87, mean",
    "2.12), and a typical-value solve peaks at ~529 cases/sentinel within",
    "0.35 weeks of onset (vs Figure S1 observed peaks of 30-65 over ~10",
    "weeks). Values are encoded verbatim from Table 1 per library policy;",
    "see the Otani_2022_influenza vignette for full diagnostic details."
  )
  reference <- paste(
    "Otani Y, Kasai H, Tanigawara Y.",
    "Pharmacometric analysis of seasonal influenza epidemics and the effect",
    "of vaccination using sentinel surveillance data.",
    "CPT Pharmacometrics Syst Pharmacol. 2022;11(1):44-54.",
    "doi:10.1002/psp4.12732. PMID:34676676. PMCID:PMC8752114.",
    "Final parameter estimates from Table 1; structural equations from",
    "Methods, Figure 1, and Supplementary Material 1 (Phoenix NLME model",
    "text, Otani_2022_PMC8752114_supplement5.docx).",
    sep = " "
  )
  vignette <- "Otani_2022_influenza"

  units <- list(
    time = "week",
    dosing = paste(
      "cases/sentinel (seed bolus of amt = 0.01 into compartment 'infectious'",
      "at time = 0, lagged by tlag via alag(infectious), realising Phoenix",
      "NLME sequence{A = A0; sleep(Tlag); B = Basepop} with Basepop = 0.01)"
    ),
    concentration = "cases/sentinel (weekly symptomatic influenza population cases per sentinel, SIP CPS)"
  )
  dosing <- "infectious"

  compartmentData <- list(
    susceptible = list(
      analyte = "potential symptomatic influenza cases per sentinel (PSIP CPS)",
      units = "cases/sentinel",
      specimen = "not applicable",
      verified = TRUE
    ),
    infectious = list(
      analyte = "symptomatic influenza cases per sentinel (SIP CPS)",
      units = "cases/sentinel",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    INFLUENZA_STRAIN_FRACTION_H1N1PDM09 = list(
      description = "Seasonal circulating fraction of isolated influenza A/H1pdm09 virus (0 to 1)",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per influenza season. The four strain fractions sum to 1.",
      source_name = "VirusFrac_1 (BacFraction_1 in Supplementary Material 1)"
    ),
    INFLUENZA_STRAIN_FRACTION_H3N2 = list(
      description = "Seasonal circulating fraction of isolated influenza A/H3N2 virus (0 to 1)",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per influenza season. The four strain fractions sum to 1. Commented with typo 'A/H2N3' in Supplementary Material 1.",
      source_name = "VirusFrac_2 (BacFraction_2 in Supplementary Material 1)"
    ),
    INFLUENZA_STRAIN_FRACTION_BVICTORIA = list(
      description = "Seasonal circulating fraction of isolated influenza B/Victoria lineage virus (0 to 1)",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per influenza season. The four strain fractions sum to 1.",
      source_name = "VirusFrac_3 (BacFraction_3 in Supplementary Material 1)"
    ),
    INFLUENZA_STRAIN_FRACTION_BYAMAGATA = list(
      description = "Seasonal circulating fraction of isolated influenza B/Yamagata lineage virus (0 to 1)",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per influenza season. The four strain fractions sum to 1.",
      source_name = "VirusFrac_4 (BacFraction_4 in Supplementary Material 1)"
    ),
    INFLUENZA_SEROPOSITIVE_FRACTION_H1N1PDM09 = list(
      description = "Preseasonal population fraction seropositive for HI antibody titer against influenza A/H1pdm09 (0 to 1)",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per season (and age stratum when stratified). Printed as 'H1 antibody titer' in the source.",
      source_name = "PositiveAb_1"
    ),
    INFLUENZA_SEROPOSITIVE_FRACTION_H3N2 = list(
      description = "Preseasonal population fraction seropositive for HI antibody titer against influenza A/H3N2 (0 to 1)",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per season (and age stratum when stratified). Commented with typo 'A/H2N3' in Supplementary Material 1.",
      source_name = "PositiveAb_2"
    ),
    INFLUENZA_SEROPOSITIVE_FRACTION_BVICTORIA = list(
      description = "Preseasonal population fraction seropositive for HI antibody titer against influenza B/Victoria lineage (0 to 1)",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per season (and age stratum when stratified).",
      source_name = "PositiveAb_3"
    ),
    INFLUENZA_SEROPOSITIVE_FRACTION_BYAMAGATA = list(
      description = "Preseasonal population fraction seropositive for HI antibody titer against influenza B/Yamagata lineage (0 to 1)",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per season (and age stratum when stratified).",
      source_name = "PositiveAb_4"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 9L,
    n_studies = 1L,
    age_range = "All ages, stratified into four groups: <=4 years, 5-14 years, 15-69 years, and >=70 years (Methods, Figure 2, Figure S2)",
    weight_range = "Not applicable (ecological sentinel surveillance population).",
    sex_female_pct = NA_real_,
    race_ethnicity = "Japanese general population (Tokyo and Hokkaido prefectures; ethnicity not separately tabulated).",
    disease_state = "Seasonal influenza epidemics (symptomatic influenza cases diagnosed via rapid influenza diagnostic test [RIDT] at sentinel sites).",
    dose_range = "No drug dosing; seasonal influenza vaccination is represented via preseasonal HI antibody seropositivity fractions per strain. A model-seeding bolus of Basepop = 0.01 cases/sentinel enters 'infectious' at t = tlag.",
    regions = "Japan (Tokyo prefecture, >400 sentinel sites covering ~10,000,000 population, for model development; Hokkaido prefecture for external validation).",
    notes = paste(
      "Weekly symptomatic influenza population cases per sentinel (SIP CPS)",
      "from Japan's National Epidemiological Surveillance of Infectious",
      "Diseases (NESID / NIID) covering week 36 of 2010 through week 35 of",
      "2019 (9 seasons: 2010/2011 through 2018/2019 in Table 4 and Figure S1;",
      "referred to as '10 influenza seasons' in the article text). Each season",
      "(and age stratum in Supplementary Material 1) acts as an observational",
      "unit in Phoenix NLME; AgeGroup1 and Season are declared as unused",
      "stratification covariates in Supplementary Material 1."
    )
  )

  paper_specific_parameters <- c(
    "lvacc_pow_h1n1pdm09",
    "lvacc_pow_h3n2",
    "lvacc_pow_bvictoria",
    "lvacc_pow_byamagata",
    "lktransmission"
  )

  ini({
    # Structural parameters (Table 1 final estimates; Supplementary Material 1 fixef() block)
    lkout <- log(0.1786)
    label("First-order removal rate constant of symptomatic influenza cases (1/week)") # Table 1 'thetaKout (/week)' = 0.1786; Supplement 5 'fixef(tvKout = c(0, 0.1786, ))'
    ltlag <- log(16.51)
    label("Interval time from season week 36 until epidemic onset (week)") # Table 1 'thetaTlag (week)' = 16.51; Supplement 5 'fixef(tvTlag = c(0, 16.51, ))'
    lvacc_pow_h1n1pdm09 <- log(1.794)
    label("Vaccination preventive-effect exponent for influenza A/H1pdm09 (unitless)") # Table 1 'thetaVirus A/H1pdm09' = 1.794; Supplement 5 'fixef(tvthetabac1 = c(, 1.794, ))'
    lvacc_pow_h3n2 <- log(1.797)
    label("Vaccination preventive-effect exponent for influenza A/H3N2 (unitless)") # Table 1 'thetaVirus A/H3N2' = 1.797; Supplement 5 'fixef(tvthetabac2 = c(, 1.797, ))'
    lvacc_pow_bvictoria <- log(1.921)
    label("Vaccination preventive-effect exponent for influenza B/Victoria (unitless)") # Table 1 'thetaVirus B/Victoria' = 1.921; Supplement 5 'fixef(tvthetabac3 = c(, 1.921, ))'
    lvacc_pow_byamagata <- log(1.917)
    label("Vaccination preventive-effect exponent for influenza B/Yamagata (unitless)") # Table 1 'thetaVirus B/Yamagata' = 1.917; Supplement 5 'fixef(tvthetabac4 = c(, 1.917, ))'
    lrbase_susceptible <- log(540.91)
    label("Initial potential symptomatic influenza pool A0; cases per sentinel (count)") # Table 1 'thetaA0 (PSIP CPS baseline)' = 540.91; Supplement 5 'fixef(tvA0 = c(0, 540.91, ))'
    lktransmission <- log(0.5475)
    label("Transmission slope coefficient; Table 1 value printed without unit or scale factor (not stated)") # Table 1 'thetaSlope' = 0.5475 (BS mean 0.5659, 95% CI 0.4208-0.7855); Supplement 5 has typo tvSlope = 9.145 copying omega2_Slope

    # Inter-seasonal variability (Table 1 omega^2 and Supplement 5 ranef(diag(...))).
    # Exponential model in Supplement 5 stparm(); B/Victoria and B/Yamagata exponents carry no random effect.
    # Encoded verbatim as printed in Table 1 and Supplement 5; note these variances are extreme on exp(eta).
    etalkout ~ 9.291 # Table 1 'omega2Kout' = 9.291; Supplement 5 'ranef(diag(etaKout) = c(9.291))'
    etaltlag ~ 11.30 # Table 1 'omega2Tlag' = 11.30; Supplement 5 'ranef(diag(etaTlag) = c(11.30))'
    etalvacc_pow_h1n1pdm09 ~ 4.401 # Table 1 'omega2thetaVirus A/H1pdm09' = 4.401; Supplement 5 'ranef(diag(etathetabac1) = c(4.401))'
    etalvacc_pow_h3n2 ~ 4.364 # Table 1 'omega2thetaVirus A/H3N2' = 4.364; Supplement 5 'ranef(diag(etathetabac2) = c(4.364))'
    etalrbase_susceptible ~ 10.65 # Table 1 'omega2A0' = 10.65; Supplement 5 'ranef(diag(etaA0) = c(10.65))'
    etalktransmission ~ 9.145 # Table 1 'omega2Slope' = 9.145; Supplement 5 'ranef(diag(etaSlope) = c(9.145))'

    # Combined additive-proportional residual error (Table 1 and Supplement 5 error()/observe() block)
    propSd <- 0.6244
    label("Proportional residual error SD on symptomatic cases per sentinel (fraction)") # Table 1 'sigmaprop' = 0.6244; Supplement 5 'fixef(CMultStdev = c(0, 0.6244, ))'
    addSd <- 0.1317
    label("Additive residual error SD on symptomatic cases per sentinel; cases per sentinel (count)") # Table 1 'sigmaadd' = 0.1317; Supplement 5 'error(CEps = 0.1317)'
  })

  model({
    # 1. Individual season parameters (Supplement 5 stparm() block)
    kout <- exp(lkout + etalkout)
    tlag <- exp(ltlag + etaltlag)
    vacc_pow_h1n1pdm09 <- exp(lvacc_pow_h1n1pdm09 + etalvacc_pow_h1n1pdm09)
    vacc_pow_h3n2 <- exp(lvacc_pow_h3n2 + etalvacc_pow_h3n2)
    vacc_pow_bvictoria <- exp(lvacc_pow_bvictoria)
    vacc_pow_byamagata <- exp(lvacc_pow_byamagata)
    rbase_susceptible <- exp(lrbase_susceptible + etalrbase_susceptible)
    ktransmission <- exp(lktransmission + etalktransmission)

    # 2. Strain-weighted vaccination preventive-effect factor (Figure 1, Table 1, Supplement 5 VacEffect)
    preventive_effect <-
      (INFLUENZA_STRAIN_FRACTION_H1N1PDM09 * (1 - INFLUENZA_SEROPOSITIVE_FRACTION_H1N1PDM09))^vacc_pow_h1n1pdm09 +
      (INFLUENZA_STRAIN_FRACTION_H3N2 * (1 - INFLUENZA_SEROPOSITIVE_FRACTION_H3N2))^vacc_pow_h3n2 +
      (INFLUENZA_STRAIN_FRACTION_BVICTORIA * (1 - INFLUENZA_SEROPOSITIVE_FRACTION_BVICTORIA))^vacc_pow_bvictoria +
      (INFLUENZA_STRAIN_FRACTION_BYAMAGATA * (1 - INFLUENZA_SEROPOSITIVE_FRACTION_BYAMAGATA))^vacc_pow_byamagata

    # 3. Time-varying infection transmission rate Kin (1/week)
    kin <- ktransmission * infectious * preventive_effect

    # 4. SIR+V ODE system (Methods, Figure 1, Table 1, Supplement 5 deriv() block)
    d/dt(susceptible) <- -kin * susceptible
    d/dt(infectious) <- kin * susceptible - kout * infectious

    # 5. Initial conditions and lagged epidemic onset (Supplement 5 sequence{A = A0; sleep(Tlag); B = Basepop})
    #    Supply a bolus dose of amt = 0.01 (Basepop) to cmt = 'infectious' at time = 0.
    susceptible(0) <- rbase_susceptible
    infectious(0) <- 0
    alag(infectious) <- tlag

    # 6. Observation variable and combined residual error (Supplement 5 observe() block)
    Cinfectious <- infectious
    Cinfectious ~ add(addSd) + prop(propSd)
  })
}
