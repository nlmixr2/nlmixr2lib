Dam_2025_pegasparaginase <- function() {
  description <- "Ten-compartment de-PEGylation transit population PK model for intramuscular peg-asparaginase activity (AEA) in children and young adults (1-45 years) with acute lymphoblastic leukaemia treated on the Nordic/Baltic NOPHO ALL2008 protocol (Dam 2025). It is the Dam 2024 ALLTogether-pilot model (Dam_2024_pegasparaginase) with the intramuscular absorption parameters re-estimated on the NOPHO ALL2008 data: bioavailability 0.844 and absorption rate constant 0.323 1/day; every other parameter is fixed at its Dam 2024 value. Asparaginase activity is carried by a chain of ten serial compartments sharing one plasma volume; drug steps down the chain with the transit clearance Qtr, every compartment is eliminated with the initial clearance CLinitial, and the last compartment additionally loses the clearance CLlast. A two-class mixture model separates patients with constant Qtr from patients whose Qtr rises over time on treatment through a Hill function of time since the first peg-asparaginase dose; the rising class is selected by the MIX_INCREASING_CLEARANCE indicator and held 87.6% of the NOPHO patients who went on to inactivate the drug. Allometric weight scaling (exponent 0.75 on clearances, 1 on volume) at 70 kg, log-normal IIV on V, CLinitial, T50 and the Hill coefficient, and additive residual error on log-transformed activity with a separate SD per mixture class."
  reference <- "Dam M, Centanni M, Centanni D, Friberg LE, Karlsson MO, Lynggaard LS, Johannsdottir IM, Lepik K, Vaitkeviciene GE, Griskevicius L, Poyhonen T, Pyorala M, Jonsson OG, Quist-Paulsen P, Schmiegelow K, Christoforaki T, Overgaard U, Hansen SN, Albertsen BK. Early prediction of subsequent peg-asparaginase inactivation in acute lymphoblastic leukaemia patients - A NOPHO ALL2008 study. Br J Haematol. 2025;207:1920-1929. doi:10.1111/bjh.70145. Structure and all parameters other than ka and F from: Dam M, Centanni M, Friberg LE, Centanni D, Karlsson MO, Stensig Lynggaard L, Johannsdottir IM, Wik HS, Malmros J, Vaitkeviciene GE, Griskevicius L, Hallbook H, Jonsson OG, Overgaard U, Schmiegelow K, Hansen SN, Heyman M, Albertsen BK. Increase in peg-asparaginase clearance as a predictor for inactivation in patients with acute lymphoblastic leukemia. Leukemia. 2024;38(4):712-719. doi:10.1038/s41375-024-02153-6"
  vignette <- "Dam_2025_pegasparaginase"
  units <- list(time = "day", dosing = "IU", concentration = "IU/L")
  dosing <- c("depot", "central")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling at a 70 kg reference with FIXED exponents, 0.75 on clearance and 1 on distribution volume (Dam 2025 Supporting Information S1, 'Pharmacokinetic Model'; Dam 2024 Supplementary 2, 'Covariate component', Table S1 'Values scaled to a 70 kg patient'). The 0.75 exponent is applied to all three clearances (CLinitial, CLlast and the transit clearance Qtr) and not to ka. Six patients without a recorded weight were excluded from the PK analysis (Results, 'Pharmacokinetic model'); weights are not tabulated.",
      source_name = "WT"
    ),
    MIX_INCREASING_CLEARANCE = list(
      description = "Latent mixture-model class indicator: 1 = patient belongs to the subpopulation whose transit clearance Qtr increases over time on treatment (mixture group 2), 0 = patient belongs to the subpopulation with constant Qtr (mixture group 1)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (constant transit clearance, mixture group 1)",
      notes = "Not a measured patient covariate -- the per-patient class of the NONMEM mixture model (Dam 2024 Supplementary 2, Eq. 1: HF_mix1 = 1, HF_mix2 = 1 + Emax*T^HILL/(T50^HILL + T^HILL)). Dam 2025 re-estimated only ka and F, so the mixture probability keeps its Dam 2024 value P_mix1,constant = 0.755 (Dam 2024 Table S1); for population simulation draw MIX_INCREASING_CLEARANCE ~ Bernoulli(0.245) per patient, and for a typical-value simulation set it to 0. In the NOPHO ALL2008 post-hoc classification 56.2% of patients had stable and 43.8% increased clearance, with 87.6% sensitivity and 67.4% specificity for detecting increased clearance in patients who inactivated (Results, 'Pharmacokinetic model'; the abstract and Discussion quote 87.8% and 65.5%). The class also selects the residual error SD.",
      source_name = "MIXNUM (mixture subpopulation 1 = constant Qtr, 2 = increased Qtr)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested in Dam 2024 on the initial clearance and on the increase in clearance and not retained (Dam 2024 Supplementary 2, Stochastic component results); Dam 2025 did not re-test covariates. NOPHO ALL2008 cohort median 7.9 years, range 1-45 (Table 1)."
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "peg-asparaginase (intramuscular injection site)",
      units = "IU",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "peg-asparaginase, de-PEGylation step 1 (first transit compartment)",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "peg-asparaginase, de-PEGylation step 2",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "peg-asparaginase, de-PEGylation step 3",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "peg-asparaginase, de-PEGylation step 4",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    transit4 = list(
      analyte = "peg-asparaginase, de-PEGylation step 5",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    transit5 = list(
      analyte = "peg-asparaginase, de-PEGylation step 6",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    transit6 = list(
      analyte = "peg-asparaginase, de-PEGylation step 7",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    transit7 = list(
      analyte = "peg-asparaginase, de-PEGylation step 8",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    transit8 = list(
      analyte = "peg-asparaginase, de-PEGylation step 9",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    transit9 = list(
      analyte = "peg-asparaginase, de-PEGylation step 10 (last transit compartment, extra clearance CLlast)",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 689L,
    n_studies = 1L,
    age_range = "1-45 years; median 7.9 (Table 1, 644 patients in the statistical analyses): 75.2% aged 1-9, 14.7% aged 10-17 and 10.1% aged 18-45 years.",
    weight_range = "Not reported.",
    sex_female_pct = 40.0,
    race_ethnicity = "Not reported (Nordic and Baltic countries).",
    disease_state = "De novo Philadelphia-chromosome-negative acute lymphoblastic leukaemia treated on the NOPHO ALL2008 protocol (NCT00819351) from February 2017 to December 2022 with real-time therapeutic drug monitoring. Risk groups SR 50.0%, IR 36.0%, HR 12.1%, missing 1.9% (Table 1). 98 of the 689 PK-analysis patients (14.2%) inactivated the drug.",
    dose_range = "Intramuscular peg-asparaginase 1000 IU/m^2 from day 30 after diagnosis; SR and IR patients received eight doses, the first five every 14 days and then three at six-week intervals; HR patients up to 11 doses (Supporting Information S1).",
    regions = "Nordic and Baltic countries.",
    bioanalytic_methods = "Asparaginase enzyme activity by the aspartic acid beta-hydroxamate (AHA) assay at Aarhus University Hospital; LLOQ 5 IU/L (Results, Figure 5).",
    notes = "PK dataset: 763 patients with AEA samples, less 6 without weight and 68 with incomplete dose information = 689 patients (Results, 'Pharmacokinetic model'). AEA was sampled 14 days after each dose, plus days 1, 4, 7 and 11 after the first dose. Samples taken after a switch to Erwinia asparaginase were excluded. NONMEM 7.4.4; only ka and F were re-estimated, every other parameter was fixed at the Dam 2024 estimate (Supporting Information S1). The model time origin is the first peg-asparaginase dose."
  )

  ini({
    # Only ka and F were re-estimated on the NOPHO ALL2008 data (Dam 2025
    # Methods and Results, 'Pharmacokinetic model'). Every other value is
    # fixed at its Dam 2024 final estimate (Dam 2024 Supplementary 2, Table S1,
    # typical values scaled to a 70 kg patient), as in Dam_2024_pegasparaginase.
    # They were held fixed in this analysis and are wrapped in fixed().
    lvc <- fixed(log(4.94)); label("Plasma volume shared by all ten transit compartments at 70 kg (L)") # Dam 2024 Table S1 'V [L]' = 4.94 (RSE 5.4%)
    lcl <- fixed(log(0.202)); label("Initial clearance out of every transit compartment at 70 kg (L/day)") # Dam 2024 Table S1 'CLinitial [L/day]' = 0.202 (RSE 4.3%)
    lcl_last <- fixed(log(198)); label("Additional clearance out of the last transit compartment at 70 kg (L/day)") # Dam 2024 Table S1 'CLlast [L/day]' = 198 (RSE 60.6%)
    lq <- fixed(log(1.34)); label("Transit clearance between consecutive compartments at 70 kg (L/day)") # Dam 2024 Table S1 'Qtr [L/day]' = 1.34 (RSE 3.4%)
    lka <- log(0.323); label("First-order absorption rate constant after intramuscular dosing (1/day)") # Dam 2025 Results, 'Pharmacokinetic model': 'absorption rate constant of 0.323 (1/day)' (RSE 2%)
    lfdepot <- log(0.844); label("Bioavailability of intramuscular doses (fraction)") # Dam 2025 Results, 'Pharmacokinetic model': 'bioavailability of 0.844 (RSE 1%)'

    # Time-dependent increase of Qtr in mixture group 2 (Dam 2024 Supplementary 2, Eq. 1)
    q_time_max <- fixed(58.1); label("Maximum relative increase in transit clearance over time, increasing-clearance class (unitless)") # Dam 2024 Table S1 'Emax' = 58.1 (RSE 22.9%)
    lq_t50 <- fixed(log(49.6)); label("Time since the first dose at half of the maximum increase in transit clearance (day)") # Dam 2024 Table S1 'T50 [days]' = 49.6 (RSE 7.7%)
    q_time_hill <- fixed(13.1); label("Hill coefficient of the time-dependent increase in transit clearance (unitless)") # Dam 2024 Table S1 'HILL' = 13.1 (RSE 17.3%)

    # Allometric exponents fixed by the authors (Dam 2024 Supplementary 2, Covariate component)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on the clearances (unitless)") # Dam 2024 Supplementary 2: 'fixed exponents 0.75 and 1 for the clearance and V parameters'
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on volume (unitless)") # Dam 2024 Supplementary 2: 'fixed exponents 0.75 and 1 for the clearance and V parameters'

    # IIV: Dam 2024 Table S1 reports CV = sqrt(exp(omega^2) - 1), so omega^2 = log(1 + CV^2)
    etalvc ~ fixed(0.161745) # Dam 2024 Table S1 'IIV V' = 41.9% CV (RSE 8.1%)
    etalcl ~ fixed(0.106966) # Dam 2024 Table S1 'IIV CLinitial' = 33.6% CV (RSE 7.5%)
    etalq_t50 ~ fixed(0.422404) # Dam 2024 Table S1 'IIV T50' = 72.5% CV (RSE 9.8%)
    etaq_time_hill ~ fixed(0.891014) # Dam 2024 Table S1 'IIV HILL' = 119.9% CV (RSE 17.2%)

    # Residual error: additive on log-transformed AEA, one SD per mixture class
    expSd_Cc_mix1 <- fixed(0.279); label("Additive residual SD on log AEA, constant-clearance class (unitless)") # Dam 2024 Table S1 'Additive error mix 1 [sigma]' = 0.279 (RSE 1.2%)
    expSd_Cc_mix2 <- fixed(2.06); label("Additive residual SD on log AEA, increasing-clearance class (unitless)") # Dam 2024 Table S1 'Additive error mix 2 [sigma]' = 2.06 (RSE 0.5%)
  })

  model({
    # Individual parameters with allometric weight scaling at 70 kg
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    cl_last <- exp(lcl_last) * (WT / 70)^cov_wt_cl
    q <- exp(lq) * (WT / 70)^cov_wt_cl
    ka <- exp(lka)

    # Hill increase of Qtr with time since the first peg-asparaginase dose
    # (Dam 2024 Supplementary 2, Eq. 1 and Figure S1). HF = 1 in mixture group 1.
    # Eq. 1 prints T^HILL / (T50^HILL + T^HILL); it is written here as the
    # identical 1 / (1 + (T50 / T)^HILL) because the IIV on HILL (119.9% CV)
    # draws exponents large enough for T^HILL to overflow to Inf / Inf = NaN.
    # At T = 0 the term is 1 / (1 + Inf) = 0.
    q_t50 <- exp(lq_t50 + etalq_t50)
    q_time_hill_i <- q_time_hill * exp(etaq_time_hill)
    hf <- 1 +
      MIX_INCREASING_CLEARANCE *
        q_time_max /
        (1 + (q_t50 / t)^q_time_hill_i)

    kel <- cl / vc
    ktr <- q * hf / vc
    klast <- cl_last / vc

    # Dam 2024 Figure S1: intramuscular doses pass the muscle depot (ka); intravenous
    # doses enter compartment 1 (central). Compartments 1-10 share V, lose
    # CLinitial each, and step down the chain at Qtr*HF; compartment 10
    # (transit9) has no onward transit and loses CLinitial + CLlast.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + ktr) * central
    d/dt(transit1) <- ktr * central - (kel + ktr) * transit1
    d/dt(transit2) <- ktr * transit1 - (kel + ktr) * transit2
    d/dt(transit3) <- ktr * transit2 - (kel + ktr) * transit3
    d/dt(transit4) <- ktr * transit3 - (kel + ktr) * transit4
    d/dt(transit5) <- ktr * transit4 - (kel + ktr) * transit5
    d/dt(transit6) <- ktr * transit5 - (kel + ktr) * transit6
    d/dt(transit7) <- ktr * transit6 - (kel + ktr) * transit7
    d/dt(transit8) <- ktr * transit7 - (kel + ktr) * transit8
    d/dt(transit9) <- ktr * transit8 - (kel + klast) * transit9

    f(depot) <- exp(lfdepot)

    # Dam 2024 Figure S1 legend: 'The model-predicted AEA level is the total amount in
    # compartments 1-10 / V' (IU/L).
    Cc <- (central + transit1 + transit2 + transit3 + transit4 + transit5 +
      transit6 + transit7 + transit8 + transit9) / vc

    expSdMix <- expSd_Cc_mix1 * (1 - MIX_INCREASING_CLEARANCE) + expSd_Cc_mix2 * MIX_INCREASING_CLEARANCE
    Cc ~ lnorm(expSdMix)
  })
}
