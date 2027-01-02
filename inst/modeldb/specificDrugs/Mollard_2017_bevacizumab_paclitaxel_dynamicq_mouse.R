Mollard_2017_bevacizumab_paclitaxel_dynamicq_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, orthotopic MDA-MB-231-luc breast cancer xenograft).",
    "Semi-mechanistic tumor growth inhibition model of bevacizumab plus",
    "paclitaxel with a dynamic quality of the vasculature (Mollard 2017",
    "model 2). Gompertz tumor growth towards the stable (mature) vasculature",
    "S; tumor-driven angiogenesis feeds an unstable (immature) vasculature U",
    "that matures into S (Hahnfeldt-type stimulation b*V and inhibition",
    "d*V^(2/3)*U). The quality of the vasculature Q = S/(S+U) scales drug",
    "delivery: paclitaxel moves proliferating cells into three damaged-cell",
    "transit compartments (Simeoni-type) at rate e_TXL*S*Q*C, and bevacizumab",
    "prunes U at rate e_BEVA*S*Q*A. Both drugs follow one-compartment",
    "intraperitoneal-absorption PK fixed from the literature. The output is",
    "the fold increase of the total tumor cell number (bioluminescence)",
    "relative to the first observation.",
    sep = " "
  )
  reference <- paste(
    "Mollard S, Ciccolini J, Imbs DC, El Cheikh R, Barbolosi D, Benzekry S.",
    "Model driven optimization of antiangiogenics + cytotoxics combination:",
    "application to breast cancer mice treated with bevacizumab + paclitaxel",
    "doublet leads to reduced tumor growth and fewer metastasis. Oncotarget.",
    "2017;8(14):23087-23098. doi:10.18632/oncotarget.15484. Structure from",
    "Materials and Methods equation (2); parameter values from Supplementary",
    "Table 1; PK equations from the Supplementary Materials.",
    sep = " "
  )
  vignette <- "Mollard_2017_bevacizumab_paclitaxel_mouse"

  units <- list(
    time = "day (time zero is the first bioluminescence observation, day 7 after xenografting)",
    dosing = paste(
      "mg per mouse, intraperitoneal, into depot_bevacizumab or",
      "depot_paclitaxel (the paper's 20 mg/kg doses are 0.48 mg for a",
      "0.024 kg mouse; see the vignette)"
    ),
    concentration = paste(
      "Cc_bevacizumab and Cc_paclitaxel in mg/mL; tumor and vasculature",
      "states are dimensionless (normalised by the initial bioluminescence",
      "signal); tumor is the fold increase of the tumor cell number"
    )
  )
  dosing <- c("depot_bevacizumab", "depot_paclitaxel")

  paper_specific_compartments <- c("vessel_unstable", "vessel_stable")

  paper_specific_parameters <- c(
    "lk_growth_gompertz",
    "lk_angio_stim",
    "lk_angio_inhib",
    "lk_vessel_maturation",
    "k_vessel_regression",
    "vessel_unstable0",
    "vessel_stable0",
    "ldrug_slope_paclitaxel",
    "ldrug_slope_bevacizumab",
    "drug_slope_paclitaxel_vessel",
    "ratio_sens_endothelial",
    "lka_bevacizumab",
    "lkel_bevacizumab",
    "lvc_bevacizumab",
    "lka_paclitaxel",
    "lkel_paclitaxel",
    "lvc_paclitaxel"
  )

  compartmentData <- list(
    depot_bevacizumab = list(analyte = "bevacizumab", units = "mg", specimen = "administration site", verified = TRUE),
    central_bevacizumab = list(analyte = "bevacizumab", units = "mg", specimen = "plasma", verified = TRUE),
    depot_paclitaxel = list(analyte = "paclitaxel", units = "mg", specimen = "administration site", verified = TRUE),
    central_paclitaxel = list(analyte = "paclitaxel", units = "mg", specimen = "plasma", verified = TRUE),
    cycling_cells = list(
      analyte = "proliferating tumor cells (V)",
      units = "(relative)",
      specimen = "tumor",
      verified = TRUE
    ),
    vessel_unstable = list(
      analyte = "unstable (immature) tumor vasculature (U)",
      units = "(relative)",
      specimen = "tumor",
      verified = TRUE
    ),
    vessel_stable = list(
      analyte = "stable (mature) tumor vasculature (S)",
      units = "(relative)",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells1 = list(
      analyte = "paclitaxel-damaged tumor cells, stage 1 (Z1)",
      units = "(relative)",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells2 = list(
      analyte = "paclitaxel-damaged tumor cells, stage 2 (Z2)",
      units = "(relative)",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells3 = list(
      analyte = "paclitaxel-damaged tumor cells, stage 3 (Z3)",
      units = "(relative)",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (female NOD scid gamma (NSG), orthotopic MDA-MB-231-luc-D3H2LN xenograft)",
    n_subjects = 36L,
    n_studies = 1L,
    age_range = "6 weeks at reception, 2 weeks of acclimatisation before grafting",
    weight_range = "not reported",
    sex_female_pct = 100,
    race_ethnicity = NA,
    disease_state = paste(
      "Orthotopic xenograft of 120,000 triple-negative human breast cancer",
      "MDA-MB-231-luc-D3H2LN cells into the right inguinal mammary fat pad;",
      "tumor burden measured by 2D bioluminescence imaging."
    ),
    dose_range = paste(
      "Experiment 2: saline control, bevacizumab 20 mg/kg plus paclitaxel 20",
      "mg/kg given concomitantly (BEVA-TXL), or bevacizumab followed 3 days",
      "later by paclitaxel (BEVA/TXL); three cycles every 10 days (bevacizumab",
      "on days 11, 21, 31 after grafting); all doses intraperitoneal."
    ),
    regions = "preclinical (Aix Marseille University, France)",
    notes = paste(
      "The model was fitted to the group-mean tumor fold increase of the three",
      "Experiment-2 groups (n = 12 mice per group) by pooled unweighted least",
      "squares (Matlab fminsearch, ode15s); the parameters are shared by all",
      "groups and only the schedule differs. No inter-animal variability or",
      "residual-error model was estimated."
    )
  )

  ini({
    # Tumor and vasculature parameters -- Supplementary Table 1, 'Model (2)' rows.
    # The SE (%) column is quoted as printed.
    lk_growth_gompertz <- log(0.0703)
    label("Gompertz tumor growth rate a (1/day)") # Supplementary Table 1, Model (2): a = 0.0703 day-1 (SE 0.0328%)
    lk_angio_stim <- log(86.8)
    label("Tumor-driven angiogenic stimulation rate b (1/day)") # Supplementary Table 1, Model (2): b = 86.8 day-1 (SE 463%)
    lk_angio_inhib <- log(0.0745)
    label("Endogenous angiogenesis inhibition rate d (1/day)") # Supplementary Table 1, Model (2): d = 0.0745 day-1 (SE 0.508%; Ref. column cites Simeoni 2004)
    lk_vessel_maturation <- log(0.00203)
    label("Maturation rate of unstable into stable vasculature chi (1/day)") # Supplementary Table 1, Model (2): chi = 0.00203 day-1 (SE 0.0164%)
    k_vessel_regression <- fixed(0)
    label("Regression rate of the stable vasculature tau (1/day)") # Supplementary Table 1, Model (2): tau = 0 (see text); Parameters estimation: estimated < 1e-10 and fixed to zero
    vessel_unstable0 <- 5
    label("Initial unstable vasculature U0 (unitless)") # Supplementary Table 1, Model (2): U0 = 5 (SE 50.5%)
    vessel_stable0 <- 82.4
    label("Initial stable vasculature S0 (unitless)") # Supplementary Table 1, Model (2): S0 = 82.4 (SE 116%)
    ldrug_slope_paclitaxel <- log(13.9)
    label("Paclitaxel efficacy on tumor cells e_TXL (mL/(mg*day))") # Supplementary Table 1, Model (2): e_TXL = 13.9 ml.mg-1.day-1 (SE 84.3%)
    ldamage_transit <- log(8.45e-9)
    label("Transit rate through the damaged-cell compartments k (1/day)") # Supplementary Table 1, Model (2): k = 8.45x10-9 day-1 (SE 0.552%)
    ldrug_slope_bevacizumab <- log(0.494)
    label("Bevacizumab efficacy on the unstable vasculature e_BEVA (mL/(mg*day))") # Supplementary Table 1, Model (2): e_BEVA = 0.494 ml.mg-1.day-1 (SE 2.73%)
    drug_slope_paclitaxel_vessel <- fixed(0)
    label("Paclitaxel efficacy on the unstable vasculature e_CT (mL/(mg*day))") # equation (2) prints '(e_BEVA + 5 e_CT)'; e_CT is not in Supplementary Table 1; 0 reproduces Figures 3B, 3D and 4B (see vignette)
    ratio_sens_endothelial <- fixed(5)
    label("Endothelial-to-tumor cell sensitivity ratio to paclitaxel (unitless)") # Pharmacodynamics modeling: 'vascular endothelial cells ... approximately 5 times more sensitive to paclitaxel than tumor cells'; factor 5 in equation (2)

    # Pharmacokinetics -- Supplementary Table 1 'PK TXL' / 'PK BEVA' rows (literature, not fitted)
    lka_bevacizumab <- fixed(log(2.69))
    label("Bevacizumab intraperitoneal absorption rate k01 (1/day)") # Supplementary Table 1, PK BEVA: k01 = 2.69 day-1 (from Lin 1999)
    lkel_bevacizumab <- fixed(log(0.114))
    label("Bevacizumab elimination rate k10 (1/day)") # Supplementary Table 1, PK BEVA: k10 = 0.114 day-1 (from Lin 1999)
    lvc_bevacizumab <- fixed(log(2.38))
    label("Bevacizumab volume of distribution V (mL)") # Supplementary Table 1, PK BEVA: V = 2.38 ml (from Lin 1999)
    lka_paclitaxel <- fixed(log(23.8))
    label("Paclitaxel intraperitoneal absorption rate k01 (1/day)") # Supplementary Table 1, PK TXL: k01 = 23.8 day-1 (from Innocenti 1995)
    lkel_paclitaxel <- fixed(log(5.55))
    label("Paclitaxel elimination rate k10 (1/day)") # Supplementary Table 1, PK TXL: k10 = 5.55 day-1 (from Innocenti 1995)
    lvc_paclitaxel <- fixed(log(18.5))
    label("Paclitaxel volume of distribution V (mL)") # Supplementary Table 1, PK TXL: V = 18.5 ml (from Innocenti 1995)

    # Residual error -- not reported. The fit minimised the unweighted sum of
    # squared residuals of the group means (Parameters estimation, J(theta)),
    # which corresponds to an additive error whose SD was not reported.
    addSd <- fixed(0)
    label("Additive residual SD on the tumor fold increase; not reported (unitless)") # Parameters estimation: least-squares objective J(theta); no error magnitude reported
  })
  model({
    k_growth_gompertz <- exp(lk_growth_gompertz)
    k_angio_stim <- exp(lk_angio_stim)
    k_angio_inhib <- exp(lk_angio_inhib)
    k_vessel_maturation <- exp(lk_vessel_maturation)
    drug_slope_paclitaxel <- exp(ldrug_slope_paclitaxel)
    damage_transit <- exp(ldamage_transit)
    drug_slope_bevacizumab <- exp(ldrug_slope_bevacizumab)

    ka_bevacizumab <- exp(lka_bevacizumab)
    kel_bevacizumab <- exp(lkel_bevacizumab)
    vc_bevacizumab <- exp(lvc_bevacizumab)
    ka_paclitaxel <- exp(lka_paclitaxel)
    kel_paclitaxel <- exp(lkel_paclitaxel)
    vc_paclitaxel <- exp(lvc_paclitaxel)

    # One-compartment PK with first-order absorption from the intraperitoneal
    # dose (Supplementary Materials, 'PK of paclitaxel' and 'PK of bevacizumab').
    d/dt(depot_bevacizumab) <- -ka_bevacizumab * depot_bevacizumab
    d/dt(central_bevacizumab) <- ka_bevacizumab * depot_bevacizumab - kel_bevacizumab * central_bevacizumab
    d/dt(depot_paclitaxel) <- -ka_paclitaxel * depot_paclitaxel
    d/dt(central_paclitaxel) <- ka_paclitaxel * depot_paclitaxel - kel_paclitaxel * central_paclitaxel
    Cc_bevacizumab <- central_bevacizumab / vc_bevacizumab
    Cc_paclitaxel <- central_paclitaxel / vc_paclitaxel

    # Equation (2). Q is the quality of the vasculature; S * Q scales the drug
    # delivered to the tumor.
    qual_vasc <- vessel_stable / (vessel_stable + vessel_unstable)
    delivery <- vessel_stable * qual_vasc
    kill_paclitaxel <- drug_slope_paclitaxel * delivery * Cc_paclitaxel
    prune_vessel <- (drug_slope_bevacizumab * Cc_bevacizumab +
      ratio_sens_endothelial * drug_slope_paclitaxel_vessel * Cc_paclitaxel) * delivery

    cycling_cells(0) <- 1
    vessel_unstable(0) <- vessel_unstable0
    vessel_stable(0) <- vessel_stable0
    d/dt(cycling_cells) <- k_growth_gompertz * cycling_cells * log(vessel_stable / cycling_cells) -
      kill_paclitaxel * cycling_cells
    d/dt(vessel_unstable) <- k_angio_stim * cycling_cells -
      k_angio_inhib * cycling_cells^(2 / 3) * vessel_unstable -
      k_vessel_maturation * vessel_unstable - prune_vessel * vessel_unstable
    d/dt(vessel_stable) <- k_vessel_maturation * vessel_unstable - k_vessel_regression * vessel_stable
    d/dt(damaged_cells1) <- kill_paclitaxel * cycling_cells - damage_transit * damaged_cells1
    d/dt(damaged_cells2) <- damage_transit * damaged_cells1 - damage_transit * damaged_cells2
    d/dt(damaged_cells3) <- damage_transit * damaged_cells2 - damage_transit * damaged_cells3

    # N: fold increase of the total number of tumor cells from the first observation.
    tumor <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3
    tumor ~ add(addSd)
  })
}
