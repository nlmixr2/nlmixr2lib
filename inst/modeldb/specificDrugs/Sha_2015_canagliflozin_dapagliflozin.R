Sha_2015_canagliflozin_dapagliflozin <- function() {
  description <- paste(
    "Pooled exposure-response Emax model of the renal threshold for glucose",
    "excretion (RTG, mmol/L) on IC50-normalised unbound plasma concentration",
    "of the SGLT2 inhibitors canagliflozin and dapagliflozin in healthy adults",
    "after 4 days of once-daily dosing (Sha 2015). The total plasma",
    "concentration is converted to an unbound concentration with a",
    "drug-specific free fraction (1% canagliflozin, 9% dapagliflozin) and",
    "divided by the drug's in vitro SGLT2 IC50 (4.4 nmol/L canagliflozin,",
    "1.1 nmol/L dapagliflozin); RTG then falls from an untreated value fixed",
    "at 10 mmol/L toward RTGmin along a hyperbolic Emax curve whose EC50 is a",
    "multiple of the IC50. RTGmin and EC50 were fitted jointly to both drugs",
    "by naive pooled nonlinear regression, so the model has no IIV, and no",
    "residual error was reported (addSd is a zero placeholder)."
  )
  reference <- paste(
    "Sha S, Polidori D, Farrell K, Ghosh A, Natarajan J, Vaccaro N,",
    "Pinheiro J, Rothenberg P, Plum-Morschel L. Pharmacodynamic differences",
    "between canagliflozin and dapagliflozin: results of a randomized,",
    "double-blind, crossover study. Diabetes Obes Metab. 2015;17(2):188-197.",
    "doi:10.1111/dom.12418"
  )
  vignette <- "Sha_2015_canagliflozin_dapagliflozin"
  units <- list(
    time = "h",
    dosing = "n/a (no dose events; the total plasma SGLT2-inhibitor concentration enters as the CINH covariate column)",
    concentration = "nmol/L (CINH, total plasma drug); mmol/L (renal_threshold_glucose)"
  )

  covariateData <- list(
    CINH = list(
      description = paste(
        "Total (bound plus unbound) plasma concentration of the SGLT2",
        "inhibitor named by TRT_CANAGLIFLOZIN, in nmol/L."
      ),
      units = "nmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sha 2015 Methods 'Pharmacokinetics/Pharmacodynamics': the",
        "regressor was the mean concentration over each urine-collection",
        "interval in which RTG was calculated (AUC over the interval divided",
        "by its duration). Supplying the interval-mean concentration",
        "reproduces the paper's analysis; supplying an instantaneous",
        "concentration returns the instantaneous RTG. 0 when no drug is",
        "present, which returns the untreated RTG whatever TRT_CANAGLIFLOZIN",
        "holds. Convert from ng/mL with 1000 / MW (canagliflozin 444.5 g/mol,",
        "dapagliflozin 408.9 g/mol)."
      ),
      source_name = "AUCplasma drug/time"
    ),
    TRT_CANAGLIFLOZIN = list(
      description = paste(
        "Which SGLT2 inhibitor CINH measures: 1 = canagliflozin,",
        "0 = dapagliflozin."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (dapagliflozin period of the crossover)",
      notes = paste(
        "Selects the free fraction and the in vitro IC50 used to normalise",
        "CINH. The crossover had no placebo period; with CINH = 0 the",
        "indicator has no effect, so a drug-free record may carry either",
        "value."
      ),
      source_name = "treatment (A = dapagliflozin 10 mg, B = canagliflozin 300 mg)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 54L,
    n_studies = 1L,
    age_range = "18-55 years (eligibility)",
    age_mean = "36.1 years (SD 8.1)",
    weight_mean = "78.9 kg (SD 8.5)",
    bmi_mean = "24.5 kg/m^2 (SD 1.6)",
    egfr_mean = "96.8 mL/min/1.73 m^2 (SD 14.7)",
    sex_female_pct = 13.0,
    race_ethnicity = c(White = 100),
    disease_state = "Healthy adult volunteers (no diabetes).",
    dose_range = paste(
      "Canagliflozin 300 mg and dapagliflozin 10 mg orally once daily for",
      "4 days in each period of a randomised, double-blind, two-period",
      "crossover with a 12-14 day washout; tablets over-encapsulated."
    ),
    regions = "Germany (single participating centre)",
    notes = paste(
      "Sha 2015 Table 1 (demographics) and Methods 'Study design'. RTG was",
      "computed on day 4 for the urine-collection intervals 0-2, 2-4, 4-10,",
      "10-14 and 14-24 h after the start of a mixed-meal tolerance test",
      "given 20 min after the dose. Each subject contributed one RTG and one",
      "interval-mean concentration per interval and drug to the pooled Emax",
      "fit (Figure 4)."
    )
  )

  ini({
    # Sha 2015 Methods 'Pharmacokinetics/Pharmacodynamics' equation:
    # RTG = 10 - (10 - RTGmin) * Drug / (Drug + EC50); Results
    # 'Pharmacokinetics/Pharmacodynamics' for the estimates (MATLAB nlinfit,
    # both drugs pooled).
    rbase <- fixed(10)
    label("Untreated renal threshold for glucose excretion, RTG0 (mmol/L)") # Methods 'The untreated value of 10 mmol/l ... was based on commonly reported values of RTG in healthy subjects'
    lrmax_renal_threshold_glucose <- log(3.20)
    label("Minimum renal threshold for glucose excretion at saturating SGLT2 inhibition, RTGmin (mmol/L)") # Results 'RTG,min of 3.20 mmol/l (3.08-3.32 mmol/l)'
    lec50 <- log(0.33)
    label("IC50-normalised unbound concentration at half-maximal RTG lowering, EC50 (unitless)") # Results 'EC50 of 0.33 (0.28-0.39 ...) calculated as a multiple of the in vitro IC50 values'

    fu_canagliflozin <- fixed(0.01)
    label("Canagliflozin unbound fraction in plasma (fraction)") # Methods 'estimated to be ... 1% for canagliflozin' (citing Devineni 2013, ref 12)
    fu_dapagliflozin <- fixed(0.09)
    label("Dapagliflozin unbound fraction in plasma (fraction)") # Methods 'estimated to be 9% for dapagliflozin' (citing Kasichayanula 2014, ref 7)
    ic50_canagliflozin <- fixed(4.4)
    label("Canagliflozin in vitro SGLT2 IC50 (nmol/L)") # Methods '4.4 nmol/l for canagliflozin' (citing Liang 2012, ref 11)
    ic50_dapagliflozin <- fixed(1.1)
    label("Dapagliflozin in vitro SGLT2 IC50 (nmol/L)") # Methods '1.1 nmol/l for dapagliflozin' (citing Meng 2008, ref 13)

    addSd <- fixed(0)
    label("Additive residual SD on RTG; 0, not reported (mmol/L)") # naive pooled nlinfit fit; Sha 2015 reports only the estimates and their 95% CIs
  })
  model({
    # Drug-specific unbound fraction and in vitro potency.
    fu <- fu_dapagliflozin * (1 - TRT_CANAGLIFLOZIN) + fu_canagliflozin * TRT_CANAGLIFLOZIN
    ic50 <- ic50_dapagliflozin * (1 - TRT_CANAGLIFLOZIN) + ic50_canagliflozin * TRT_CANAGLIFLOZIN

    # Methods: 'IC50-normalized unbound concentration = free fraction x
    # AUC(plasma drug)/time / IC50'; CINH carries AUC/time (nmol/L).
    conc_norm <- fu * CINH / ic50

    rmax_renal_threshold_glucose <- exp(lrmax_renal_threshold_glucose)
    ec50 <- exp(lec50)

    # Methods Emax equation: RTG falls from the untreated value toward RTGmin.
    renal_threshold_glucose <- rbase -
      (rbase - rmax_renal_threshold_glucose) * conc_norm / (conc_norm + ec50)
    renal_threshold_glucose ~ add(addSd)
  })
}
