Breedveld_2018_etanercept_mmp3 <- function() {
  description <- paste(
    "Static exposure-response sigmoid Emax model relating the observed",
    "steady-state serum etanercept concentration (CSS_ETANERCEPT) to the",
    "day-29 percent reduction from baseline in the serum matrix",
    "metalloproteinase-3 (MMP-3) concentration, in adults with active",
    "rheumatoid arthritis given 4 weeks of subcutaneous etanercept (10 mg",
    "once weekly to 50 mg twice weekly) or placebo (Breedveld 2018). The",
    "authors added 30 to every percent change before fitting an",
    "intercept-free sigmoid Emax model, to avoid negative values (Table 4",
    "footnote d), and report the fitted Emax back on the original scale",
    "(Table 5: 27.88 percent, so 57.88 on the shifted scale). On the",
    "original scale the model is therefore",
    "mmp3cfb = e0 + emax * CSS_ETANERCEPT^hill /",
    "(ec50^hill + CSS_ETANERCEPT^hill), with e0 = -30 percent (fixed, the",
    "shift), emax = 27.88 + 30 = 57.88 percentage points (the increment),",
    "ec50 = 159 ng/mL and hill = 1.39 (Table 5), so the plateau is the",
    "reported 27.88 percent. The output is positive for an improvement (a",
    "lower MMP-3 than at baseline); at very low concentrations (placebo) the",
    "model returns about -30 percent, the mean MMP-3 rise of the lowest",
    "concentration interval (Table 4: -28.61 percent). There is no structural",
    "PK model in the source (individual PK was characterised by per-patient",
    "WinNonlin fits and noncompartmental analysis only), so exposure enters",
    "as a covariate rather than through dose events. The authors fitted",
    "the curve by naive pooling, to the means of six concentration intervals",
    "(Table 4), and report no inter-individual variability and no residual",
    "error, so the model returns the deterministic curve. Companion files from",
    "the same paper: Breedveld_2018_etanercept_swollen_joints,",
    "Breedveld_2018_etanercept_painful_joints, Breedveld_2018_etanercept_esr and",
    "Breedveld_2018_etanercept_il6.",
    sep = " "
  )

  reference <- paste(
    "Breedveld FC, Jones HE, Peifer K, Korth-Bradley J.",
    "A Pilot Dose-Finding Study of Etanercept in Rheumatoid Arthritis.",
    "Clin Transl Sci. 2018;11(1):38-45. doi:10.1111/cts.12502.",
    "PMID 28892591; PMCID PMC5759732.",
    "Model form in Methods 'Data analysis'; interval means in Table 4;",
    "parameter estimates in Table 5; no fitted-curve figure for this endpoint.",
    sep = " "
  )

  vignette <- "Breedveld_2018_etanercept"

  units <- list(
    time = "day",
    dosing = "not applicable (static exposure-response model; etanercept exposure enters through the covariate CSS_ETANERCEPT rather than through rxode2 dose events)",
    concentration = "percent (the modelled output mmp3cfb is the percent reduction from baseline in the serum matrix metalloproteinase-3 (MMP-3) concentration, NOT a drug concentration; the driving covariate CSS_ETANERCEPT is in ng/mL)"
  )

  covariateData <- list(
    CSS_ETANERCEPT = list(
      description = "Observed steady-state serum etanercept concentration (Css), carried as the per-subject exposure metric that drives the sigmoid Emax term.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Methods 'Data analysis': the Css used for each patient is the measured serum concentration on day 29, except in the 50 mg once-every-2-weeks arm, where the day-22 value was used. Placebo patients carry the low (cross-reactive) concentrations measured in their day-29 samples (Table 4 Group 1 mean 20.0 ng/mL, range 0.96-90.2 ng/mL).",
        "The published fit was to interval means, not to individual pairs: the observed Css range was split into six intervals of at least five patients each (Table 4), and the mean Css of each interval was paired with the mean percent change of its patients. Interval mean Css values 20.0, 296, 710, 1214, 2429 and 4510 ng/mL.",
        "Dose-group mean Css (Table 3): 300, 806, 915, 1170 and 3888 ng/mL at 10 mg once weekly, 10 mg twice weekly, 50 mg every 2 weeks, 50 mg once weekly and 50 mg twice weekly. Total serum concentration by ELISA (LLOQ 0.781 ng/mL)."
      ),
      source_name = "Css"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight at baseline.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 2: arm means 64.3-78.7 kg. Not used in the PK/PD model; no covariate analysis was performed.",
      source_name = "Weight, kg"
    ),
    AGE = list(
      description = "Age at baseline.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 2: arm means 49.3-55.6 years; inclusion 18-75 years. Not used in the PK/PD model.",
      source_name = "Age, y"
    ),
    SEXF = list(
      description = "Female sex indicator (0 = male, 1 = female).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Table 2: 52 of 61 (85%) female. Not used in the PK/PD model.",
      source_name = "Female, n (%)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 48L,
    n_studies = 1L,
    age_range = "18-75 years by protocol; arm means 49.3-55.6 years",
    weight_range = "arm means 64.3-78.7 kg",
    sex_female_pct = 85,
    disease_state = "Active rheumatoid arthritis (1987 ARA criteria, functional class I-III, disease duration under 10 years, at least 6 swollen and 12 tender joints), after failure of at least one DMARD; DMARDs washed out for at least 4 weeks; no prior anti-TNF therapy",
    dose_range = "Etanercept 10 mg once weekly, 10 mg twice weekly, 50 mg once every 2 weeks, 50 mg once weekly or 50 mg twice weekly subcutaneously for 4 weeks, or placebo (Methods 'Study design': randomised in blocks of 5 in a 2:2:1 ratio, 'two for each active group, one for placebo')",
    regions = "Not reported",
    endpoint = "Percent reduction from baseline to day 29 in the serum matrix metalloproteinase-3 (MMP-3) concentration (positive = improvement).",
    notes = paste(
      "61 patients were enrolled (49 etanercept, 12 placebo; Table 2). The exposure-response analysis pooled 48 concentration-effect pairs, placebo included, across six Css intervals (Table 4 n = 7, 14, 7, 9, 5, 6).",
      "Study conducted September 1997 to August 1998. Missing data imputed by last observation carried forward.",
      "Table 4 footnote e: one patient in the highest concentration interval was removed from the MMP-3 analysis as an outlier (percent change from baseline -248 percent)."
    )
  )

  paper_specific_compartments <- c("mmp3cfb")

  ini({
    # Sigmoid Emax fitted to shifted data (Methods 'Data analysis'; Table 4
    # footnote d: 'Values were scaled prior to analysis by adding 30 to
    # score to avoid negative numbers'). On the shifted scale the authors'
    # intercept-free model is
    #   y + 30 = Emax_shifted * C^hill / (ec50^hill + C^hill),
    # and Table 5 reports Emax back on the original scale, Emax_shifted - 30.
    # Refitting the shifted Table 4 interval means by unweighted least
    # squares returns Emax_shifted 57.88, EC50 159 ng/mL and sigmoidicity
    # 1.39, confirming that 27.88 = 57.88 - 30.
    # On the original scale this is
    #   mmp3cfb = e0 + emax * C^hill / (ec50^hill + C^hill)
    # with e0 = -30 and emax = Table 5 Emax + 30 (the increment).
    e0 <- fixed(-30)
    label("Percent change from baseline in MMP-3 at zero etanercept concentration, the negative of the pre-fit shift (%)") # Table 4 footnote d: shift of 30 added before fitting; fixed by construction
    lemax <- log(27.88 + 30)
    label("Log of the maximal increment above e0 in the percent reduction from baseline in MMP-3 (%)") # Table 5, row 'MMP-3', Emax (%) = 27.88, plus the Table 4 footnote d shift of 30
    lec50 <- log(159)
    label("Log of the steady-state etanercept concentration producing half of the Emax increment (ng/mL)") # Table 5, row 'MMP-3', EC50 (ng/mL) = 159; also Abstract
    hill <- 1.39
    label("Sigmoidicity factor of the Emax function (unitless)") # Table 5, row 'MMP-3', sigmoidicity factor = 1.39

    # Naive pooled fit to six interval means; no IIV and no residual error are
    # reported, so the residual SD is fixed at zero.
    addSd <- fixed(0)
    label("Additive residual error on the percent reduction in MMP-3; ZERO - not reported in source (%)")
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    mmp3cfb <- e0 +
      emax *
      CSS_ETANERCEPT^hill /
      (ec50^hill + CSS_ETANERCEPT^hill)

    mmp3cfb ~ add(addSd)
  })
}
