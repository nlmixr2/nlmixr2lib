Pedder_2019_osteoarthritis_womacpain_mbma <- function() {
  description <- paste0(
    "MBMA. Time-course model-based network meta-analysis (MBNMA) of the ",
    "study-arm mean WOMAC pain score (0-10 normalised scale) in adults with ",
    "osteoarthritis, fitted in JAGS to 23 randomized placebo-controlled trials ",
    "(341 arm-mean observations up to 24 weeks, last observation carried ",
    "forward) comparing 29 treatments: placebo and 28 agent-dose combinations ",
    "of celecoxib, duloxetine, etoricoxib, lumiracoxib, naproxcinod, naproxen, ",
    "oxycodone, rofecoxib, tramadol and valdecoxib. The selected 'Emax model 4' ",
    "is an Emax function of time, womacpain = E0 + Emax * t / (ET50 + t), with ",
    "a fixed relative treatment effect on Emax for every agent-dose ",
    "combination versus placebo and a single relative effect on log ET50 ",
    "shared by all active treatments (active ET50 about 0.62 week versus 1.20 ",
    "week for placebo). The placebo reference curve (E0, placebo Emax, placebo ",
    "ET50) is the one the paper uses for its predictions (Figure 4 and Figure ",
    "S2); in the fitting model those quantities are study-specific nuisance ",
    "parameters, so set e0 and emax to the study of interest when simulating ",
    "a specific trial. The only random effect is the between-study SD (0.64) ",
    "of the placebo log ET50. The residual SD of each arm mean is its ",
    "observed standard error (SE_ARM). Treatment is selected by per-agent ",
    "daily-dose columns (DOSE_<agent>_MGD); a dose that was not studied, or ",
    "more than one active agent in one arm, returns NaN rather than a silent ",
    "placebo response. The source prints no parameter table: the relative ",
    "Emax effects were digitised from Figure S1, the common ET50 effect from ",
    "its posterior density in the convergence-diagnostics supplement, and the ",
    "placebo reference curve from Figure S2. Simulation scope is study-arm-mean ",
    "trajectories, NOT individual patients."
  )

  reference <- paste(
    "Pedder H, Dias S, Bennetts M, Boucher M, Welton NJ.",
    "Modelling time-course relationships with multiple treatments:",
    "Model-based network meta-analysis for continuous summary outcomes.",
    "Res Synth Methods. 2019;10(2):267-286. doi:10.1002/jrsm.1351.",
    "PMC6563489. Model equations: Methods Equations 4, 7 and 12 and the",
    "authors' JAGS code for the selected Emax model 4 (Data S4). Model fit:",
    "Table 1 and Table 2. Relative Emax effects: Figure S1 (univariate",
    "likelihood). Common ET50 effect (m.ET50) and placebo ET50 mean (m.mu):",
    "posterior densities in the convergence-diagnostics supplement for the",
    "final model (Data S1). Placebo reference curve: Figure S2 (and Figure 4).",
    "Data: OsteoarthritisData.csv (23 trials) in the Supporting Information.",
    sep = " "
  )
  vignette <- "Pedder_2019_osteoarthritis_womacpain_mbma"

  # Algebraic arm-level MBMA: no rxode2 dose events are consumed. The units
  # entries follow the placeholder convention of the arm-level MBMA siblings
  # (Wen_2022_osteoarthritis_womacpain_placebo_mbma, Boucher_2018_naproxen_mbma)
  # so checkModelConventions() sees a parseable dosing / concentration pair.
  units <- list(
    time = "week (weeks since randomization; the Emax is a function of time, not of dose or concentration; data span 0-24 weeks)",
    dosing = "n/a (MBMA summary-level time-course model; treatment is selected by the DOSE_<agent>_MGD and TRT_LUMIRACOXIB_DOSENR study-arm covariates, NOT by rxode2 dose events)",
    concentration = "points/arm (womacpain is the STUDY-ARM mean WOMAC pain score on the 0-10 normalised scale used by the source dataset, i.e. the 0-50 five-item total divided by 5; it is NOT a drug concentration)"
  )

  covariateData <- list(
    DOSE_CELECOXIB_MGD = list(
      description = "Study-arm total daily celecoxib dose.",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Member of the shape-reserved DOSE_<DRUG>_<UNITS> family (no register entry). Arm-level: 0 on any arm that did not receive celecoxib. Only the studied levels 100, 200 and 400 mg/day carry an effect (the network treats each agent-dose combination as its own treatment; there is no dose-response function), and any other non-zero value returns NaN. The source labels the agent by its brand name, Celebrex.",
      source_name = "treatname 'Celebrex_<dose>' (OsteoarthritisData.csv); 'Celebrex 100/200/400 mg/d' (Figure S1, Table 3)"
    ),
    DOSE_DULOXETINE_MGD = list(
      description = "Study-arm total daily duloxetine dose.",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "DOSE_<DRUG>_<UNITS> family member (no register entry). 0 or 90 mg/day; any other non-zero value returns NaN. Duloxetine 90 mg/d was studied in a single trial with one follow-up visit, so its time course is extrapolated from the other treatments (Results, Step 1; Discussion).",
      source_name = "treatname 'Duloxetine_90'"
    ),
    DOSE_ETORICOXIB_MGD = list(
      description = "Study-arm total daily etoricoxib dose.",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "DOSE_<DRUG>_<UNITS> family member (no register entry). Studied levels 5, 10, 30, 60 and 90 mg/day; any other non-zero value returns NaN.",
      source_name = "treatname 'Etoricoxib_<dose>'"
    ),
    DOSE_LUMIRACOXIB_MGD = list(
      description = "Study-arm total daily lumiracoxib dose, for arms whose dose was reported.",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "DOSE_<DRUG>_<UNITS> family member (no register entry). Studied levels 100, 200 and 400 mg/day; any other non-zero value returns NaN. The one lumiracoxib arm whose dose the trial did not report is selected with TRT_LUMIRACOXIB_DOSENR instead, with this column left at 0.",
      source_name = "treatname 'Lumiracoxib_<dose>'"
    ),
    TRT_LUMIRACOXIB_DOSENR = list(
      description = "Study-arm indicator for the lumiracoxib arm whose dose was not reported: 1 = that arm, 0 = any other arm.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any other arm)",
      notes = "Member of the shape-reserved TRT_<INN> MBMA arm-indicator family, with a qualifier because the network carries this arm as a treatment separate from the dosed lumiracoxib arms. It comes from one two-arm trial against placebo with a single follow-up visit (Results, Step 1). Set DOSE_LUMIRACOXIB_MGD to 0 on this arm; setting both returns NaN.",
      source_name = "treatname 'Lumiracoxib_NA' (dataset); 'Lumiracoxib NR' (Figure S1)"
    ),
    DOSE_NAPROXCINOD_MGD = list(
      description = "Study-arm total daily naproxcinod dose.",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "DOSE_<DRUG>_<UNITS> family member (no register entry). Studied levels 250, 750 and 1500 mg/day; any other non-zero value returns NaN.",
      source_name = "treatname 'Naproxcinod_<dose>'"
    ),
    DOSE_NAPROXEN_MGD = list(
      description = "Study-arm total daily naproxen dose.",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "DOSE_<DRUG>_<UNITS> family member (no register entry). 0 or 1000 mg/day; any other non-zero value returns NaN. Distinct from the NAPROXEN arm indicator of Boucher_2018_naproxen_mbma, which pools naproxen doses.",
      source_name = "treatname 'Naproxen_1000'"
    ),
    DOSE_OXYCODONE_MGD = list(
      description = "Study-arm total daily oxycodone dose.",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "DOSE_<DRUG>_<UNITS> family member (no register entry). 0 or 44 mg/day (the arm-level dose recorded in the dataset); any other non-zero value returns NaN.",
      source_name = "treatname 'Oxycodone_44'"
    ),
    DOSE_ROFECOXIB_MGD = list(
      description = "Study-arm total daily rofecoxib dose.",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "DOSE_<DRUG>_<UNITS> family member (no register entry). Studied levels 12.5, 25 and 125 mg/day; any other non-zero value returns NaN. The dataset and Figure S1 label the lowest dose '12'; both 12 and 12.5 select it.",
      source_name = "treatname 'Rofecoxib_<dose>'"
    ),
    DOSE_TRAMADOL_MGD = list(
      description = "Study-arm total daily tramadol dose.",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "DOSE_<DRUG>_<UNITS> family member (no register entry). Studied levels 100, 200, 300 and 400 mg/day; any other non-zero value returns NaN. Distinct from the TRAMADOL arm indicator of Mercier_2014_tramadol_tapentadol_mbma.",
      source_name = "treatname 'Tramadol_<dose>'"
    ),
    DOSE_VALDECOXIB_MGD = list(
      description = "Study-arm total daily valdecoxib dose.",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "DOSE_<DRUG>_<UNITS> family member (no register entry). Studied levels 5, 10 and 20 mg/day; any other non-zero value returns NaN.",
      source_name = "treatname 'Valdecoxib_<dose>'"
    ),
    SE_ARM = list(
      description = "Standard error of the study-arm mean WOMAC pain score at the observation time, on the 0-10 normalised scale.",
      units = "(unitless)",
      type = "continuous",
      reference_category = NULL,
      notes = "Study-design precision quantity supplied per observation row; must be strictly positive. The JAGS likelihood is y ~ N(theta, se^2) with se the observed standard error of the arm mean, so the residual SD of a record equals SE_ARM. In the source dataset SE_ARM ranges 0.073-0.310 (median 0.140); most standard deviations were imputed with the method of Boucher (Methods, 'Illustrative example'). It does not affect the typical-value prediction.",
      source_name = "se (OsteoarthritisData.csv; JAGS 'prec <- pow(se, -2)')"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 19372L,
    n_studies = 23L,
    disease_state = "Adults with osteoarthritis pain enrolled in randomized controlled trials reporting the WOMAC pain subscale with last-observation-carried-forward imputation; study-arm mean baseline WOMAC pain 4.7-7.4 on the 0-10 normalised scale (median 5.7).",
    dose_range = "Placebo and 28 agent-dose combinations: celecoxib 100/200/400, duloxetine 90, etoricoxib 5/10/30/60/90, lumiracoxib 100/200/400 and dose not reported, naproxcinod 250/750/1500, naproxen 1000, oxycodone 44, rofecoxib 12.5/25/125, tramadol 100/200/300/400 and valdecoxib 5/10/20 mg/day.",
    regions = "International published trials (1999-2011).",
    notes = "MBMA at the STUDY-ARM level: 23 trials, 29 treatments, 341 arm-mean observations up to 24 weeks (median 3.5, range 2-7, follow-up measurements per study); every trial had a placebo arm, taken as the study reference. n_subjects is the sum of the baseline arm sizes in OsteoarthritisData.csv. Standard deviations were missing for 269 of 345 observations and were imputed (Methods), and the authors state the example is meant to illustrate the method rather than to give clinically useful treatment estimates. An augmented 30-trial dataset used only for the inconsistency checks is not the basis of this model."
  )

  ini({
    # ========================================================================
    # Emax model 4 (Methods Eq 4; JAGS code, Data S4):
    #   theta[i,k,m] = exp(l.E0[i,k]) + Emax[i,k] * time / (exp(l.ET50[i,k]) + time)
    #   Emax[i,k]    = mu.Emax[i] + d.Emax[t[i,k]] - d.Emax[t[i,1]]
    #   l.ET50[i,k]  = mu.ET50[i] + d.ET50[t[i,k]] - d.ET50[t[i,1]]
    #   d.ET50[k]    = m.ET50 for every active treatment, 0 for placebo
    #   mu.ET50[i]   ~ N(m.mu, sd.mu^2)            (Eq 12)
    # l.E0 and mu.Emax are unconstrained study nuisance parameters. The
    # placebo reference below is the curve the paper draws as the placebo
    # response in its predictions (Figure 4 / Figure S2, 'calculated from the
    # data'), back-solved by least squares from that curve digitised at weeks
    # 1-24 in all 28 Figure S2 panels (residual SD 0.004 points).
    # ========================================================================
    e0 <- 5.83
    label("Placebo reference baseline WOMAC pain; E0; 0-10 normalised scale (unitless)") # Figure S2 red placebo curve, least-squares back-solve = 5.832 (study nuisance l.E0 in the fit)
    emax <- -1.70
    label("Placebo reference maximal change from baseline; Emax of the reference arm; negative = pain reduction (unitless)") # Figure S2 red placebo curve, least-squares back-solve = -1.699 (study nuisance mu.Emax in the fit)
    let50 <- log(1.20)
    label("Log placebo reference time to half-maximal change; ET50 = 1.20 week (week)") # Figure S2 red placebo curve, least-squares back-solve ET50 = 1.204 week

    # Common relative effect of every active treatment on log ET50
    # (JAGS d.ET50[k] <- m.ET50). Posterior mean read from the m.ET50 density
    # in the final-model convergence diagnostics (Data S1 p16; median -0.664,
    # 95% interval about -0.94 to -0.38). Active ET50 = 1.20 * exp(-0.66)
    # = 0.62 week, the 'approximately 0.6 weeks' of the Discussion.
    cov_active_et50 <- -0.66
    label("Relative effect of any active treatment vs placebo on log ET50; m.ET50 (unitless)") # Data S1 p16 m.ET50 posterior density, mean -0.667

    # ---- Relative treatment effects on Emax vs placebo (d.Emax[k]) ---------
    # Univariate-likelihood points of Figure S1, digitised at 413 px per unit
    # from the 3500 x 3500 px supplementary image (placebo reads -0.001).
    cov_celecoxib_100_emax <- -0.33
    label("Emax effect, celecoxib 100 mg/day vs placebo (unitless)") # Figure S1 'Celebrex 100' univariate = -0.327
    cov_celecoxib_200_emax <- -0.58
    label("Emax effect, celecoxib 200 mg/day vs placebo (unitless)") # Figure S1 'Celebrex 200' univariate = -0.576
    cov_celecoxib_400_emax <- -0.77
    label("Emax effect, celecoxib 400 mg/day vs placebo (unitless)") # Figure S1 'Celebrex 400' univariate = -0.769
    cov_duloxetine_90_emax <- -0.47
    label("Emax effect, duloxetine 90 mg/day vs placebo (unitless)") # Figure S1 'Duloxetine 90' univariate = -0.473
    cov_etoricoxib_5_emax <- -0.70
    label("Emax effect, etoricoxib 5 mg/day vs placebo (unitless)") # Figure S1 'Etoricoxib 5' univariate = -0.698
    cov_etoricoxib_10_emax <- -0.79
    label("Emax effect, etoricoxib 10 mg/day vs placebo (unitless)") # Figure S1 'Etoricoxib 10' univariate = -0.786
    cov_etoricoxib_30_emax <- -1.45
    label("Emax effect, etoricoxib 30 mg/day vs placebo (unitless)") # Figure S1 'Etoricoxib 30' univariate = -1.451
    cov_etoricoxib_60_emax <- -2.28
    label("Emax effect, etoricoxib 60 mg/day vs placebo (unitless)") # Figure S1 'Etoricoxib 60' univariate = -2.275
    cov_etoricoxib_90_emax <- -2.04
    label("Emax effect, etoricoxib 90 mg/day vs placebo (unitless)") # Figure S1 'Etoricoxib 90' univariate = -2.036
    cov_lumiracoxib_100_emax <- -0.61
    label("Emax effect, lumiracoxib 100 mg/day vs placebo (unitless)") # Figure S1 'Lumiracoxib 100' univariate = -0.605
    cov_lumiracoxib_200_emax <- -0.56
    label("Emax effect, lumiracoxib 200 mg/day vs placebo (unitless)") # Figure S1 'Lumiracoxib 200' univariate = -0.560
    cov_lumiracoxib_400_emax <- -0.61
    label("Emax effect, lumiracoxib 400 mg/day vs placebo (unitless)") # Figure S1 'Lumiracoxib 400' univariate = -0.605
    cov_lumiracoxib_dosenr_emax <- -0.69
    label("Emax effect, lumiracoxib dose not reported vs placebo (unitless)") # Figure S1 'Lumiracoxib NR' univariate = -0.690
    cov_naproxcinod_250_emax <- 0.22
    label("Emax effect, naproxcinod 250 mg/day vs placebo (unitless)") # Figure S1 'Naproxcinod 250' univariate = 0.223
    cov_naproxcinod_750_emax <- -0.72
    label("Emax effect, naproxcinod 750 mg/day vs placebo (unitless)") # Figure S1 'Naproxcinod 750' univariate = -0.725
    cov_naproxcinod_1500_emax <- -1.01
    label("Emax effect, naproxcinod 1500 mg/day vs placebo (unitless)") # Figure S1 'Naproxcinod 1500' univariate = -1.008
    cov_naproxen_1000_emax <- -0.84
    label("Emax effect, naproxen 1000 mg/day vs placebo (unitless)") # Figure S1 'Naproxen 1000' univariate = -0.842
    cov_oxycodone_44_emax <- -1.33
    label("Emax effect, oxycodone 44 mg/day vs placebo (unitless)") # Figure S1 'Oxycodone 44' univariate = -1.331
    cov_rofecoxib_12_emax <- -0.62
    label("Emax effect, rofecoxib 12.5 mg/day vs placebo (unitless)") # Figure S1 'Rofecoxib 12' univariate = -0.620
    cov_rofecoxib_25_emax <- -1.07
    label("Emax effect, rofecoxib 25 mg/day vs placebo (unitless)") # Figure S1 'Rofecoxib 25' univariate = -1.067
    cov_rofecoxib_125_emax <- -1.76
    label("Emax effect, rofecoxib 125 mg/day vs placebo (unitless)") # Figure S1 'Rofecoxib 125' univariate = -1.765
    cov_tramadol_100_emax <- -0.18
    label("Emax effect, tramadol 100 mg/day vs placebo (unitless)") # Figure S1 'Tramadol 100' univariate = -0.182
    cov_tramadol_200_emax <- -0.33
    label("Emax effect, tramadol 200 mg/day vs placebo (unitless)") # Figure S1 'Tramadol 200' univariate = -0.335
    cov_tramadol_300_emax <- -0.61
    label("Emax effect, tramadol 300 mg/day vs placebo (unitless)") # Figure S1 'Tramadol 300' univariate = -0.614
    cov_tramadol_400_emax <- -0.53
    label("Emax effect, tramadol 400 mg/day vs placebo (unitless)") # Figure S1 'Tramadol 400' univariate = -0.532
    cov_valdecoxib_5_emax <- -0.56
    label("Emax effect, valdecoxib 5 mg/day vs placebo (unitless)") # Figure S1 'Valdecoxib 5' univariate = -0.561
    cov_valdecoxib_10_emax <- -0.61
    label("Emax effect, valdecoxib 10 mg/day vs placebo (unitless)") # Figure S1 'Valdecoxib 10' univariate = -0.611
    cov_valdecoxib_20_emax <- -0.66
    label("Emax effect, valdecoxib 20 mg/day vs placebo (unitless)") # Figure S1 'Valdecoxib 20' univariate = -0.664

    # Between-study SD of the placebo log ET50 (Eq 12; JAGS sd.mu), a
    # STUDY-level random effect shared by all arms of a trial, not
    # between-subject variability. Variance = 0.64^2.
    eta_study_let50 ~ 0.4096 # Table 1 / Table 2 Emax model 4 'Exchangeable (Equation 12), SD = 0.64 (0.39, 1.15)'

    # Residual: y ~ N(theta, se^2) with the observed arm SE (JAGS prec <- pow(se, -2)),
    # so sigma is 1 and the per-record SD is SE_ARM.
    addSd <- fixed(1)
    label("Residual SD multiplier; per-record residual SD = addSd * SE_ARM (unitless)") # JAGS Data S4 'y ~ dnorm(theta, prec); prec <- pow(se, -2)'
  })

  model({
    # Relative Emax effect of the arm's treatment vs placebo (d.Emax). Each
    # agent-dose combination is its own treatment in the network.
    d_celecoxib <- cov_celecoxib_100_emax * (DOSE_CELECOXIB_MGD == 100) +
      cov_celecoxib_200_emax * (DOSE_CELECOXIB_MGD == 200) +
      cov_celecoxib_400_emax * (DOSE_CELECOXIB_MGD == 400)
    d_duloxetine <- cov_duloxetine_90_emax * (DOSE_DULOXETINE_MGD == 90)
    d_etoricoxib <- cov_etoricoxib_5_emax * (DOSE_ETORICOXIB_MGD == 5) +
      cov_etoricoxib_10_emax * (DOSE_ETORICOXIB_MGD == 10) +
      cov_etoricoxib_30_emax * (DOSE_ETORICOXIB_MGD == 30) +
      cov_etoricoxib_60_emax * (DOSE_ETORICOXIB_MGD == 60) +
      cov_etoricoxib_90_emax * (DOSE_ETORICOXIB_MGD == 90)
    d_lumiracoxib <- cov_lumiracoxib_100_emax * (DOSE_LUMIRACOXIB_MGD == 100) +
      cov_lumiracoxib_200_emax * (DOSE_LUMIRACOXIB_MGD == 200) +
      cov_lumiracoxib_400_emax * (DOSE_LUMIRACOXIB_MGD == 400) +
      cov_lumiracoxib_dosenr_emax * TRT_LUMIRACOXIB_DOSENR
    d_naproxcinod <- cov_naproxcinod_250_emax * (DOSE_NAPROXCINOD_MGD == 250) +
      cov_naproxcinod_750_emax * (DOSE_NAPROXCINOD_MGD == 750) +
      cov_naproxcinod_1500_emax * (DOSE_NAPROXCINOD_MGD == 1500)
    d_naproxen <- cov_naproxen_1000_emax * (DOSE_NAPROXEN_MGD == 1000)
    d_oxycodone <- cov_oxycodone_44_emax * (DOSE_OXYCODONE_MGD == 44)
    rof12 <- (DOSE_ROFECOXIB_MGD == 12) + (DOSE_ROFECOXIB_MGD == 12.5)
    d_rofecoxib <- cov_rofecoxib_12_emax * rof12 +
      cov_rofecoxib_25_emax * (DOSE_ROFECOXIB_MGD == 25) +
      cov_rofecoxib_125_emax * (DOSE_ROFECOXIB_MGD == 125)
    d_tramadol <- cov_tramadol_100_emax * (DOSE_TRAMADOL_MGD == 100) +
      cov_tramadol_200_emax * (DOSE_TRAMADOL_MGD == 200) +
      cov_tramadol_300_emax * (DOSE_TRAMADOL_MGD == 300) +
      cov_tramadol_400_emax * (DOSE_TRAMADOL_MGD == 400)
    d_valdecoxib <- cov_valdecoxib_5_emax * (DOSE_VALDECOXIB_MGD == 5) +
      cov_valdecoxib_10_emax * (DOSE_VALDECOXIB_MGD == 10) +
      cov_valdecoxib_20_emax * (DOSE_VALDECOXIB_MGD == 20)

    # Fail loud outside the network: every dose column must hold 0 or a
    # studied level, and at most one active treatment may be set per arm
    # (the network has no combination arms). Otherwise guard is 0 and
    # sqrt(guard - 1) makes the output NaN instead of a silent placebo
    # response (a division by zero would not: rxode2 guards it).
    ok_celecoxib <- (DOSE_CELECOXIB_MGD == 0) + (DOSE_CELECOXIB_MGD == 100) +
      (DOSE_CELECOXIB_MGD == 200) + (DOSE_CELECOXIB_MGD == 400)
    ok_duloxetine <- (DOSE_DULOXETINE_MGD == 0) + (DOSE_DULOXETINE_MGD == 90)
    ok_etoricoxib <- (DOSE_ETORICOXIB_MGD == 0) + (DOSE_ETORICOXIB_MGD == 5) +
      (DOSE_ETORICOXIB_MGD == 10) + (DOSE_ETORICOXIB_MGD == 30) +
      (DOSE_ETORICOXIB_MGD == 60) + (DOSE_ETORICOXIB_MGD == 90)
    ok_lumiracoxib <- (DOSE_LUMIRACOXIB_MGD == 0) + (DOSE_LUMIRACOXIB_MGD == 100) +
      (DOSE_LUMIRACOXIB_MGD == 200) + (DOSE_LUMIRACOXIB_MGD == 400)
    ok_lumiracoxib_dosenr <- (TRT_LUMIRACOXIB_DOSENR == 0) + (TRT_LUMIRACOXIB_DOSENR == 1)
    ok_naproxcinod <- (DOSE_NAPROXCINOD_MGD == 0) + (DOSE_NAPROXCINOD_MGD == 250) +
      (DOSE_NAPROXCINOD_MGD == 750) + (DOSE_NAPROXCINOD_MGD == 1500)
    ok_naproxen <- (DOSE_NAPROXEN_MGD == 0) + (DOSE_NAPROXEN_MGD == 1000)
    ok_oxycodone <- (DOSE_OXYCODONE_MGD == 0) + (DOSE_OXYCODONE_MGD == 44)
    ok_rofecoxib <- (DOSE_ROFECOXIB_MGD == 0) + rof12 +
      (DOSE_ROFECOXIB_MGD == 25) + (DOSE_ROFECOXIB_MGD == 125)
    ok_tramadol <- (DOSE_TRAMADOL_MGD == 0) + (DOSE_TRAMADOL_MGD == 100) +
      (DOSE_TRAMADOL_MGD == 200) + (DOSE_TRAMADOL_MGD == 300) +
      (DOSE_TRAMADOL_MGD == 400)
    ok_valdecoxib <- (DOSE_VALDECOXIB_MGD == 0) + (DOSE_VALDECOXIB_MGD == 5) +
      (DOSE_VALDECOXIB_MGD == 10) + (DOSE_VALDECOXIB_MGD == 20)
    n_active <- (DOSE_CELECOXIB_MGD != 0) + (DOSE_DULOXETINE_MGD != 0) +
      (DOSE_ETORICOXIB_MGD != 0) + (DOSE_LUMIRACOXIB_MGD != 0) +
      (TRT_LUMIRACOXIB_DOSENR != 0) + (DOSE_NAPROXCINOD_MGD != 0) +
      (DOSE_NAPROXEN_MGD != 0) + (DOSE_OXYCODONE_MGD != 0) +
      (DOSE_ROFECOXIB_MGD != 0) + (DOSE_TRAMADOL_MGD != 0) +
      (DOSE_VALDECOXIB_MGD != 0)
    guard <- ok_celecoxib * ok_duloxetine * ok_etoricoxib * ok_lumiracoxib *
      ok_lumiracoxib_dosenr * ok_naproxcinod * ok_naproxen * ok_oxycodone *
      ok_rofecoxib * ok_tramadol * ok_valdecoxib * (n_active <= 1)
    invalid <- sqrt(guard - 1)

    # Emax of the arm: reference (placebo) Emax plus the relative effect.
    emax_arm <- emax + d_celecoxib + d_duloxetine + d_etoricoxib +
      d_lumiracoxib + d_naproxcinod + d_naproxen + d_oxycodone +
      d_rofecoxib + d_tramadol + d_valdecoxib

    # log ET50: study-level placebo log ET50 (Eq 12) plus the common active
    # effect (d.ET50 = m.ET50 for every active treatment; n_active is 0 on a
    # placebo arm and 1 on an active arm whenever guard is 1).
    et50 <- exp(let50 + eta_study_let50 + cov_active_et50 * n_active)

    # Emax-in-time (Eq 4).
    womacpain <- e0 + emax_arm * time / (et50 + time) + invalid

    sdArm <- addSd * SE_ARM
    womacpain ~ add(sdArm)
  })
}
