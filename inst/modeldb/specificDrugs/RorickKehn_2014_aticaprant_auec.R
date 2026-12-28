RorickKehn_2014_aticaprant_auec <- function() {
  description <- paste(
    "Static exposure-response model for the blockade of fentanyl-induced",
    "miosis by the kappa opioid receptor antagonist aticaprant (LY2456302)",
    "in healthy adults (Rorick-Kehn 2014, Study B): the area under the",
    "pupil-diameter change-from-baseline curve over 180 min after fentanyl",
    "(AUEC, negative for constriction) as an Emax function of the individual",
    "single-dose aticaprant plasma AUC0-inf, AUEC = E0 + Emax * AUC / (EC50",
    "+ AUC). There is no PK layer and no ODE: the noncompartmental AUC0-inf",
    "enters as the AUC_ATICAPRANT covariate column. E0 is digitised from",
    "the fitted curve of Supplementary Figure S1 and Emax and EC50 are",
    "back-solved from the two AUEC values printed in its legend. One of",
    "three models in the RorickKehn_2014_aticaprant_* family (human MaxCPD",
    "ratio and pupil AUEC, rat MaxCPD ratio)."
  )
  reference <- paste(
    "Rorick-Kehn LM, Witcher JW, Lowe SL, Gonzales CR, Weller MA, Bell RL,",
    "Hart JC, Need AB, McKinzie JH, Statnick MA, Suico JG, McKinzie DL,",
    "Tauscher-Wisniewski S, Mitch CH, Stoltz RR, Wong CJ. Determining",
    "pharmacological selectivity of the kappa opioid receptor antagonist",
    "LY2456302 using pupillometry as a translational biomarker in rat and",
    "human. Int J Neuropsychopharmacol. 2014;18(2):pyu036.",
    "doi:10.1093/ijnp/pyu036. PMID: 25637376. PMCID: PMC4368892.",
    "Model form is Methods Equation 2; parameter values come from",
    "Supplementary Figure S1 and its legend."
  )
  vignette <- "RorickKehn_2014_aticaprant"
  units <- list(
    time = "n/a (static exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_ATICAPRANT covariate column)",
    concentration = "auec_pupil (mm*min; area of the pupil-diameter change from baseline over 0-180 min after fentanyl, negative for constriction; not a drug concentration)"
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

  paper_specific_compartments <- c("auec_pupil")

  population <- list(
    species = "human",
    n_subjects = 11L,
    n_studies = 1L,
    age_range = "21-52 years (Study B)",
    age_mean = "39.8 years (Study B)",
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
      "completed. Supplementary Figure S1 plots 11 placebo and 39 aticaprant",
      "AUEC values. Pupil diameter by infrared pupillography under scotopic",
      "light (0.04 lux), before fentanyl and every 20 min for 180 min after",
      "it; AUEC by the trapezoidal rule on the change from baseline. Emax",
      "model fitted in NONMEM 7."
    )
  )

  ini({
    # Methods Eq. 2: AUEC = E0 + Emax * AUC / (EC50 + AUC). None of the three
    # values is printed. The Figure S1 legend gives two points on the fitted
    # curve: AUEC at Emax (E0 + Emax) = -67 mm*min and AUEC at the 60-mg mean
    # AUC of 1700 ng*h/mL = 108 mm*min in magnitude (-108 on the figure's
    # axis). E0 is read from the fitted curve at AUC = 0; Emax and EC50
    # then follow from the two printed values.
    e0 <- -254
    label("Pupil AUEC after fentanyl at zero aticaprant exposure E0 (mm*min)") # Supplementary Figure S1, fitted curve digitised at 12 points (least-squares E0 -254.1, with E0 + Emax and the AUC 1700 value held to the legend)
    emax <- 187
    label("Maximum change in pupil AUEC Emax (mm*min)") # Supplementary Figure S1 legend: 'AUEC value at the Emax is estimated to be -67 mm*min', so Emax = -67 - E0 = 187
    lec50 <- log(477)
    label("Log of the aticaprant AUC0-inf giving half of Emax, EC50 (ng*h/mL)") # Supplementary Figure S1 legend: '1700 ng*hr/mL corresponds to an AUEC estimate of 108 mm*min', so EC50 = Emax * 1700 / (-108 - E0) - 1700 = 477

    # Methods: 'Intersubject variability was utilized for the E0 parameter',
    # but its magnitude is not reported. The eta is omitted rather than
    # written as a zero-variance diagonal, which would make OMEGA singular.
    addSd <- fixed(0)
    label("Additive residual SD on the pupil AUEC; not reported (mm*min)") # Not reported anywhere in the paper or supplement
  })

  model({
    ec50 <- exp(lec50)

    auec_pupil <- e0 + emax * AUC_ATICAPRANT / (ec50 + AUC_ATICAPRANT)
    auec_pupil ~ add(addSd)
  })
}
