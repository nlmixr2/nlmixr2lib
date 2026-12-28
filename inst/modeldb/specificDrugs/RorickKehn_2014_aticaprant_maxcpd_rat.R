RorickKehn_2014_aticaprant_maxcpd_rat <- function() {
  description <- paste(
    "Preclinical (rat). Static exposure-response model for the blockade of",
    "morphine-induced mydriasis by the kappa opioid receptor antagonist",
    "aticaprant (LY2456302) in male Sprague-Dawley rats (Rorick-Kehn 2014):",
    "a simple linear regression of the dose-group maximum change in pupil",
    "diameter (MaxCPD) ratio, aticaprant over vehicle, on the dose-group",
    "mean aticaprant brain (striatum) concentration 60 min after an oral",
    "dose. There is no PK layer and no ODE: the brain concentration enters",
    "as the CONC_ATICAPRANT_BRAIN_NGG covariate column. Intercept and slope",
    "are digitised from the fitted line of Figure 4a. One of three models",
    "in the RorickKehn_2014_aticaprant_* family (human MaxCPD ratio and",
    "pupil AUEC, rat MaxCPD ratio)."
  )
  reference <- paste(
    "Rorick-Kehn LM, Witcher JW, Lowe SL, Gonzales CR, Weller MA, Bell RL,",
    "Hart JC, Need AB, McKinzie JH, Statnick MA, Suico JG, McKinzie DL,",
    "Tauscher-Wisniewski S, Mitch CH, Stoltz RR, Wong CJ. Determining",
    "pharmacological selectivity of the kappa opioid receptor antagonist",
    "LY2456302 using pupillometry as a translational biomarker in rat and",
    "human. Int J Neuropsychopharmacol. 2014;18(2):pyu036.",
    "doi:10.1093/ijnp/pyu036. PMID: 25637376. PMCID: PMC4368892.",
    "Parameter values are digitised from Figure 4a."
  )
  vignette <- "RorickKehn_2014_aticaprant"
  units <- list(
    time = "n/a (static exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CONC_ATICAPRANT_BRAIN_NGG covariate column)",
    concentration = "maxcpd_ratio (unitless ratio of the peak change in pupil diameter, aticaprant over vehicle; not a drug concentration)"
  )

  covariateData <- list(
    CONC_ATICAPRANT_BRAIN_NGG = list(
      description = "Dose-group mean aticaprant (LY2456302) concentration in rat brain (striatum) 60 min after a single oral dose.",
      units = "ng/g",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "LC-MS/MS in striatal tissue of a separate receptor-occupancy cohort",
        "(n = 3 per dose) 60 min after oral aticaprant 3, 10, 30, 100 or 300",
        "mg/kg: 18.3, 60.7, 164.3, 472.7 and 1388.7 ng/g (Supplementary Table",
        "S1). The pupillometry rats received the same doses and were given",
        "morphine 60 min after dosing, so each pupillometry dose group is",
        "paired with that group mean. Enters the regression untransformed."
      ),
      source_name = "Mean LY2456302 Brain Concentration (ng/g)"
    )
  )

  paper_specific_compartments <- c("maxcpd_ratio")

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 60L,
    n_studies = 1L,
    weight_range = "225-300 g",
    sex_female_pct = 0,
    disease_state = "Healthy, drug-naive male rats",
    dose_range = paste(
      "Single oral aticaprant 0 (vehicle), 3, 10, 30, 100 or 300 mg/kg, then",
      "morphine 10 mg/kg intraperitoneally 60 min later; n = 10 per dose."
    ),
    regions = "Lilly Research Laboratories, Indianapolis, IN, USA",
    notes = paste(
      "Pupil diameter photographed under 30 lux ambient light before",
      "aticaprant, 60 min after it, and 10, 20, 30, 50, 70 and 90 min after",
      "morphine. Brain concentrations come from the separate",
      "receptor-occupancy cohort (n = 3 per dose, Supplementary Table S1).",
      "The regression is fitted to five dose-group means (GraphPad)."
    )
  )

  ini({
    # Methods 'Statistics': 'simple linear regression (rat data)'. No
    # coefficient is printed. The line of Figure 4a was digitised at five
    # x positions (0.8426 at 139.8 ng/g, 0.6865 at 1356.9 ng/g, linear in
    # between); an ordinary least-squares refit of the five digitised group
    # means against the Supplementary Table S1 brain concentrations gives
    # 0.8607 and -1.288e-4, confirming the line is that regression.
    e0 <- 0.861
    label("MaxCPD ratio intercept at zero brain concentration E0 (unitless)") # Figure 4a, fitted line digitised: 0.8605
    slope <- -1.28e-4
    label("Change in MaxCPD ratio per ng/g brain aticaprant (g/ng)") # Figure 4a, fitted line digitised: -1.283e-4 per ng/g

    addSd <- fixed(0)
    label("Additive residual SD on the MaxCPD ratio; not reported (unitless)") # Not reported anywhere in the paper or supplement
  })

  model({
    maxcpd_ratio <- e0 + slope * CONC_ATICAPRANT_BRAIN_NGG
    maxcpd_ratio ~ add(addSd)
  })
}
