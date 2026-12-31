Dam_2024_pegasparaginase <- function() {
  description <- "Ten-compartment de-PEGylation transit population PK model for peg-asparaginase activity (AEA) in children and young adults (1-45 years) with acute lymphoblastic leukemia treated on the Nordic/Baltic ALLTogether pilot protocol (Dam 2024). Asparaginase activity is carried by a chain of ten serial compartments sharing one plasma volume; drug steps down the chain with the transit clearance Qtr, every compartment is eliminated with the initial clearance CLinitial, and the last compartment additionally loses the clearance CLlast. Intramuscular doses enter the first compartment through a first-order absorption depot with bioavailability 0.518; intravenous doses enter the first compartment directly. A two-class mixture model separates patients with constant Qtr from patients whose Qtr rises over time on treatment through a Hill function of time since the first peg-asparaginase dose (Emax 58.1, T50 49.6 days, Hill 13.1); the rising class, selected by the MIX_INCREASING_CLEARANCE indicator, captured 93% of the patients who went on to inactivate the drug. Allometric weight scaling (exponent 0.75 on clearances, 1 on volume) at 70 kg, log-normal IIV on V, CLinitial, T50 and the Hill coefficient, and additive residual error on log-transformed activity with a separate SD per mixture class."
  reference <- "Dam M, Centanni M, Friberg LE, Centanni D, Karlsson MO, Stensig Lynggaard L, Johannsdottir IM, Wik HS, Malmros J, Vaitkeviciene GE, Griskevicius L, Hallbook H, Jonsson OG, Overgaard U, Schmiegelow K, Hansen SN, Heyman M, Albertsen BK. Increase in peg-asparaginase clearance as a predictor for inactivation in patients with acute lymphoblastic leukemia. Leukemia. 2024;38(4):712-719. doi:10.1038/s41375-024-02153-6"
  vignette <- "Dam_2024_pegasparaginase"
  units <- list(time = "day", dosing = "IU", concentration = "IU/L")
  dosing <- c("depot", "central")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling at a 70 kg reference with FIXED exponents, 0.75 on the clearance parameters and 1 on the volume (Supplementary 2, 'Covariate component'). Table S1 footnote: 'Values scaled to a 70 kg patient.' The paper names only 'the clearance and V parameters'; the 0.75 exponent is applied here to all three clearances (CLinitial, CLlast and the transit clearance Qtr) and not to ka. Weights are not tabulated in the paper.",
      source_name = "WT"
    ),
    MIX_INCREASING_CLEARANCE = list(
      description = "Latent mixture-model class indicator: 1 = patient belongs to the subpopulation whose transit clearance Qtr increases over time on treatment (mixture group 2), 0 = patient belongs to the subpopulation with constant Qtr (mixture group 1)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (constant transit clearance, mixture group 1)",
      notes = "Not a measured patient covariate -- the per-patient class of the NONMEM mixture model (Supplementary 2, Eq. 1: HF_mix1 = 1, HF_mix2 = 1 + Emax*T^HILL/(T50^HILL + T^HILL)). The estimated probability of the constant class is P_mix1,constant = 0.755 (Table S1, RSE 4.5%), so for population simulation draw MIX_INCREASING_CLEARANCE ~ Bernoulli(0.245) per patient; for a typical-value simulation set it to 0. The fit was not told which patients inactivated: in the post-hoc assignment 28% of patients were classified to the increasing class, which held 93% of the patients with clinical inactivation, while 86% of patients without inactivation were classified to the constant class (main text Results, 'Pharmacokinetic model'). The class also selects the residual error SD.",
      source_name = "MIXNUM (mixture subpopulation 1 = constant Qtr, 2 = increased Qtr)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested on the initial clearance and on the increase in clearance and not retained: 'None of the evaluated covariates and covariances improved model fit' (Supplementary 2, Stochastic component results). Cohort median 5.88 years, range 1-45 (Table 1)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "peg-asparaginase", units = "IU", specimen = "administration site", verified = TRUE),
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
    n_subjects = 253L,
    n_studies = 1L,
    n_observations = 1631L,
    age_range = "1-45 years; median 5.88 (Table 1). 219 children 1-17 years (86.6%) and 34 young adults 18-45 years (13.4%).",
    weight_range = "Not reported.",
    sex_female_pct = 38.7,
    race_ethnicity = "Not reported (Denmark, Iceland, Lithuania, Norway and Sweden).",
    disease_state = "De novo Philadelphia-chromosome-negative B-cell precursor or T-cell acute lymphoblastic leukemia treated on the ALLTogether pilot protocol (NCT03911128, EudraCT 2018-001795-38). Risk groups SR 35.6%, IR-low 24.9%, IR-high 31.6%, HR 7.5% (Table 1). 46 patients (18.2%) inactivated the drug: 23 severe allergy, 13 mild allergy, 10 silent inactivation.",
    dose_range = "Peg-asparaginase 1500 IU/m^2 (<16 years, 80.5% of patients) or 1000 IU/m^2 (>=16 years) every two weeks from treatment day 4, 4 (SR), 5 (IR-low), 8 (IR-high) or up to 10 (HR) doses. 229/253 patients (90.5%) received it intravenously over one hour; intramuscular administration was used in 3/219 children and 22/34 adults.",
    regions = "Nordic and Baltic countries (Denmark, Iceland, Lithuania, Norway, Sweden), November 2018 to February 2022.",
    bioanalytic_methods = "Asparaginase enzyme activity by the L-aspartic beta-hydroxamate (AHA) assay, centralised at Aarhus University Hospital. The model treated readings <= 5 IU/L (LLOQ) and >= 1000 IU/L (ULOQ) with the M3 likelihood (Supplementary 2).",
    notes = "NONMEM 7.4.4, Laplacian estimation with interaction (Supplementary 2). Sampling was planned at baseline, days 1, 4, 7, 11 and 14 after the first dose and 14 days after each subsequent dose; every sample was used in the PK analysis (Methods, 'AEA sampling and TDM'). The model time origin is the first peg-asparaginase dose."
  )

  ini({
    # Structural parameters: Supplementary 2, Table S1 (typical values scaled
    # to a 70 kg patient). The main-text Results quote V as 4.81 L/70 kg, which
    # disagrees with Table S1; Table S1 is used (see the vignette).
    lvc <- log(4.94); label("Plasma volume shared by all ten transit compartments at 70 kg (L)") # Table S1 'V [L]' = 4.94 (RSE 5.4%)
    lcl <- log(0.202); label("Initial clearance out of every transit compartment at 70 kg (L/day)") # Table S1 'CLinitial [L/day]' = 0.202 (RSE 4.3%)
    lcl_last <- log(198); label("Additional clearance out of the last transit compartment at 70 kg (L/day)") # Table S1 'CLlast [L/day]' = 198 (RSE 60.6%)
    lq <- log(1.34); label("Transit clearance between consecutive compartments at 70 kg (L/day)") # Table S1 'Qtr [L/day]' = 1.34 (RSE 3.4%)
    lka <- log(0.233); label("First-order absorption rate constant after intramuscular dosing (1/day)") # Table S1 'ka [1/day]' = 0.233 (RSE 9.2%)
    lfdepot <- log(0.518); label("Bioavailability of intramuscular doses (fraction)") # Table S1 'F' = 0.518 (RSE 4.3%)

    # Time-dependent increase of Qtr in mixture group 2 (Supplementary 2, Eq. 1)
    q_time_max <- 58.1; label("Maximum relative increase in transit clearance over time, increasing-clearance class (unitless)") # Table S1 'Emax' = 58.1 (RSE 22.9%)
    lq_t50 <- log(49.6); label("Time since the first dose at half of the maximum increase in transit clearance (day)") # Table S1 'T50 [days]' = 49.6 (RSE 7.7%)
    q_time_hill <- 13.1; label("Hill coefficient of the time-dependent increase in transit clearance (unitless)") # Table S1 'HILL' = 13.1 (RSE 17.3%)

    # Allometric exponents fixed by the authors (Supplementary 2, Covariate component)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on the clearances (unitless)") # Supplementary 2: 'fixed exponents 0.75 and 1 for the clearance and V parameters'
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on volume (unitless)") # Supplementary 2: 'fixed exponents 0.75 and 1 for the clearance and V parameters'

    # IIV: Table S1 reports CV = sqrt(exp(omega^2) - 1), so omega^2 = log(1 + CV^2)
    etalvc ~ 0.161745 # Table S1 'IIV V' = 41.9% CV (RSE 8.1%)
    etalcl ~ 0.106966 # Table S1 'IIV CLinitial' = 33.6% CV (RSE 7.5%)
    etalq_t50 ~ 0.422404 # Table S1 'IIV T50' = 72.5% CV (RSE 9.8%)
    etaq_time_hill ~ 0.891014 # Table S1 'IIV HILL' = 119.9% CV (RSE 17.2%)

    # Residual error: additive on log-transformed AEA, one SD per mixture class
    expSd_Cc_mix1 <- 0.279; label("Additive residual SD on log AEA, constant-clearance class (unitless)") # Table S1 'Additive error mix 1 [sigma]' = 0.279 (RSE 1.2%)
    expSd_Cc_mix2 <- 2.06; label("Additive residual SD on log AEA, increasing-clearance class (unitless)") # Table S1 'Additive error mix 2 [sigma]' = 2.06 (RSE 0.5%)
  })

  model({
    # Individual parameters with allometric weight scaling at 70 kg
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    cl_last <- exp(lcl_last) * (WT / 70)^cov_wt_cl
    q <- exp(lq) * (WT / 70)^cov_wt_cl
    ka <- exp(lka)

    # Hill increase of Qtr with time since the first peg-asparaginase dose
    # (Supplementary 2, Eq. 1 and Figure S1). HF = 1 in mixture group 1.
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

    # Figure S1: intramuscular doses pass the muscle depot (ka); intravenous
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

    # Figure S1 legend: 'The model-predicted AEA level is the total amount in
    # compartments 1-10 / V' (IU/L).
    Cc <- (central + transit1 + transit2 + transit3 + transit4 + transit5 +
      transit6 + transit7 + transit8 + transit9) / vc

    expSdMix <- expSd_Cc_mix1 * (1 - MIX_INCREASING_CLEARANCE) + expSd_Cc_mix2 * MIX_INCREASING_CLEARANCE
    Cc ~ lnorm(expSdMix)
  })
}
