RorickKehn_2014_aticaprant_maxcpd <- function() {
  description <- paste(
    "Static exposure-response model for the blockade of fentanyl-induced",
    "miosis by the kappa opioid receptor antagonist aticaprant (LY2456302)",
    "in healthy adults (Rorick-Kehn 2014, Study B): the maximum change in",
    "pupil diameter (MaxCPD) ratio, aticaprant plus fentanyl over placebo",
    "plus fentanyl, as an Emax function of the individual single-dose",
    "aticaprant plasma AUC0-inf, MaxCPD ratio = E0 + Emax * AUC / (EC50 +",
    "AUC) with E0 = 1 fixed and Emax negative. There is no PK layer and no",
    "ODE: the noncompartmental AUC0-inf enters as the AUC_ATICAPRANT",
    "covariate column. A ratio of 1 means no blockade of the mu-opioid",
    "agonist effect and 0 full blockade. One of three models in the",
    "RorickKehn_2014_aticaprant_* family (human MaxCPD ratio and pupil",
    "AUEC, rat MaxCPD ratio)."
  )
  reference <- paste(
    "Rorick-Kehn LM, Witcher JW, Lowe SL, Gonzales CR, Weller MA, Bell RL,",
    "Hart JC, Need AB, McKinzie JH, Statnick MA, Suico JG, McKinzie DL,",
    "Tauscher-Wisniewski S, Mitch CH, Stoltz RR, Wong CJ. Determining",
    "pharmacological selectivity of the kappa opioid receptor antagonist",
    "LY2456302 using pupillometry as a translational biomarker in rat and",
    "human. Int J Neuropsychopharmacol. 2014;18(2):pyu036.",
    "doi:10.1093/ijnp/pyu036. PMID: 25637376. PMCID: PMC4368892.",
    "Parameter values are the Results 'Pupillometry' paragraph and the",
    "Figure 4b legend."
  )
  vignette <- "RorickKehn_2014_aticaprant"
  units <- list(
    time = "n/a (static exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_ATICAPRANT covariate column)",
    concentration = "maxcpd_ratio (unitless ratio of the maximum change in pupil diameter, aticaprant over placebo; not a drug concentration)"
  )

  covariateData <- list(
    AUC_ATICAPRANT = list(
      description = "Individual aticaprant (LY2456302) plasma AUC from time zero to infinity after a single oral dose.",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Noncompartmental (WinNonlin 5.3, log-linear trapezoidal) AUC0-inf of",
        "each Study B subject after a single fasted oral dose of 4, 10, 25 or",
        "60 mg, with fentanyl 2 ug/kg IV about 2 h post-dose. Geometric means",
        "91.4, 268, 561 and 1700 ng*h/mL (Table 1, 'LY2456302 plus Fentanyl').",
        "0 for the placebo period. Enters the Emax term untransformed."
      ),
      source_name = "AUC(0-inf) / AUCinf"
    )
  )

  paper_specific_compartments <- c("maxcpd_ratio")

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "21-52 years (Study B, all 11 enrolled)",
    age_mean = "39.8 years (Study B, all 11 enrolled)",
    weight_range = "49.8-95.7 kg (Study B)",
    weight_mean = "72.3 kg (Study B)",
    bmi_range = "19.9-27.3 kg/m^2 (Study B; mean 24.6)",
    sex_female_pct = 45.5,
    race_ethnicity = "Study B: 9 White, 2 Black; 1 Hispanic or Latino (Supplementary Table S2)",
    disease_state = "Healthy volunteers",
    dose_range = paste(
      "Single fasted oral doses of aticaprant 4, 10, 25 and 60 mg (one per",
      "period) or placebo, each followed about 2 h later by an IV bolus of",
      "fentanyl 2.0 ug/kg (maximum 200 ug)."
    ),
    regions = "Not stated (Eli Lilly-sponsored phase 1 study)",
    notes = paste(
      "Study B: placebo-controlled, subject-blind, fixed-sequence, adaptive",
      "5-period crossover; 11 enrolled (6 male), 10 received aticaprant, 7",
      "completed. Pupil diameter by infrared pupillography under scotopic",
      "light (0.04 lux), before fentanyl and every 20 min for 180 min after",
      "it. Emax model fitted in NONMEM 7."
    )
  )

  ini({
    e0 <- fixed(1)
    label("MaxCPD ratio at zero aticaprant exposure E0 (unitless)") # Methods Eq. 1: 'E0 is the baseline ratio and is fixed to a value of 1'; Results and Figure 4b legend 'E0 = 1.00 (fixed)'
    emax <- -0.918
    label("Maximum change in the MaxCPD ratio Emax (unitless)") # Results 'Pupillometry' and Figure 4b legend: 'Emax = -0.918 [36.1%]'
    lec50 <- log(1270)
    label("Log of the aticaprant AUC0-inf giving half of Emax, EC50 (ng*h/mL)") # Results 'Pupillometry' and Figure 4b legend: 'EC50 = 1270 ng*h/mL [72.8%]'

    addSd <- fixed(0)
    label("Additive residual SD on the MaxCPD ratio; not reported (unitless)") # Not reported anywhere in the paper or supplement; no between-subject variability was described for this model
  })

  model({
    ec50 <- exp(lec50)

    maxcpd_ratio <- e0 + emax * AUC_ATICAPRANT / (ec50 + AUC_ATICAPRANT)
    maxcpd_ratio ~ add(addSd)
  })
}
