Adoke_2021_ferroquine_artefenomel_acpr28 <- function() {
  description <- paste0(
    "Logistic-regression exposure-response model for the PCR-adjusted ",
    "adequate clinical and parasitological response at day 28 (ACPR28) ",
    "after a single oral dose of ferroquine (400-1200 mg adult-equivalent) ",
    "combined with artefenomel 800 mg in adults and children with ",
    "uncomplicated Plasmodium falciparum malaria (Adoke 2021, phase 2b; ",
    "298 patients from six African countries and Vietnam). The log-odds of ",
    "cure is linear in the individual day 7 concentrations of ferroquine ",
    "(whole blood) and artefenomel (plasma), each centred near its median, ",
    "in log10 baseline parasitaemia, and in two study-site group ",
    "indicators: Asian (Vietnamese) sites and three African sites flagged ",
    "for microscopy slide-reading quality issues, both against the other ",
    "African sites. The day 7 concentrations are covariates, not ",
    "observations: Adoke 2021 derived them from Bayesian individual fits ",
    "of historical population PK models; for ferroquine that model is ",
    "modellib('Adoke_2021_ferroquine'). No interaction between the two ",
    "drugs was retained, so the two exposures add on the logit scale."
  )
  reference <- paste(
    "Adoke Y, Zoleko-Manego R, Ouoba S, Tiono AB, Kaguthi G, Bonzela JE,",
    "Duong TT, Nahum A, Bouyou-Akotet M, Ogutu B, et al.",
    "A randomized, double-blind, phase 2b study to investigate the efficacy,",
    "safety, tolerability and pharmacokinetics of a single-dose regimen of",
    "ferroquine with artefenomel in adults and children with uncomplicated",
    "Plasmodium falciparum malaria.",
    "Malar J. 2021;20:222. doi:10.1186/s12936-021-03749-4.",
    "Final estimates: Additional file 4 (S4 Exposure Response Analysis",
    "Details), Table 3; odds ratios restated in the main-text Results",
    "('Efficacy exposure-response analysis') and Fig. 10.",
    sep = " "
  )
  vignette <- "Adoke_2021_ferroquine_artefenomel"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    CONC_FERROQUINE_168H = list(
      description = "Individual whole-blood ferroquine concentration at day 7 (168 h) after the single dose.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "NOT an observation: the post-hoc day 7 concentration from a ",
        "Bayesian fit of the historical ferroquine population PK model ",
        "(modellib('Adoke_2021_ferroquine')) to each patient's dried-blood-",
        "spot samples (Adoke 2021 Additional file 3). Enters as ",
        "(CONC_FERROQUINE_168H - 60) / 10, i.e. centred at 60 ng/mL and ",
        "scaled per 10 ng/mL (Additional file 4). Exposure-response data ",
        "set mean 65.5 (SD 46.6, range 7.04-293) ng/mL (Additional file 4 ",
        "Table 2). Serves as a proxy for the combined ferroquine + SSR97213 ",
        "exposure: the metabolite day 7 concentration was too highly ",
        "correlated with it to be retained separately."
      ),
      source_name = "FQDay7"
    ),
    CONC_ARTEFENOMEL_168H = list(
      description = "Individual plasma artefenomel concentration at day 7 (168 h) after the single dose.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "NOT an observation: the post-hoc day 7 concentration from a ",
        "Bayesian fit of the historical artefenomel population PK model ",
        "(Macintyre 2017, doi:10.1186/s12916-017-0940-3) to each patient's ",
        "plasma samples (Adoke 2021 Additional file 3). Enters as ",
        "(CONC_ARTEFENOMEL_168H - 6), centred at 6 ng/mL, per 1 ng/mL ",
        "(Additional file 4). Exposure-response data set mean 6.00 (SD ",
        "5.27, range 0.0519-28.9) ng/mL (Additional file 4 Table 2)."
      ),
      source_name = "OZDay7"
    ),
    PARA = list(
      description = "Baseline asexual Plasmodium falciparum parasitaemia.",
      units = "parasites/uL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Time-fixed, one value per patient (baseline / pre-dose count by ",
        "microscopy). Enters as log10(PARA) - 4, i.e. centred at 10,000 ",
        "parasites/uL (Additional file 4). Exposure-response data set ",
        "mean log10 4.26 (SD 0.641, range 1.26-5.26) (Additional file 4 ",
        "Table 2)."
      ),
      source_name = "log10BPar"
    ),
    REGION_ASIA = list(
      description = "1 = patient enrolled at an Asian study site (Vietnam), 0 = African site.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (African sites not flagged for microscopy quality issues, together with SITE_MICROSCOPY_FLAGGED = 0)",
      notes = paste0(
        "Level 'Asia' of the three-level study-centre grouping SCGRP ",
        "(Africa, Africa Flagged, Asia; reference Africa). All 18 Asian ",
        "patients of the exposure-response data set were treated at two ",
        "Vietnamese sites (6.04%; Additional file 4 Table 1). Kelch-13 ",
        "artemisinin-resistance genotypes occurred only in these patients, ",
        "so region and kelch-13 genotype could not be separated and ",
        "region was retained."
      ),
      source_name = "SCGRP = Asia"
    ),
    SITE_MICROSCOPY_FLAGGED = list(
      description = "1 = patient enrolled at one of the three African study sites flagged for data-quality issues in the microscopy reading of blood slides, 0 = any other site.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (other African sites, together with REGION_ASIA = 0)",
      notes = paste0(
        "Level 'Africa Flagged' of the study-centre grouping SCGRP. The ",
        "flagged sites are USS-Libreville, CERC and CERMEL (Additional ",
        "file 4 Table 1 footnote); 59 of 298 patients (19.8%). Mutually ",
        "exclusive with REGION_ASIA."
      ),
      source_name = "SCGRP = Africa Flagged"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age, continuous or as the group <= 5 years versus > 5 years.",
      units = "years",
      type = "continuous",
      notes = "Age group (<= 5 vs > 5 years) entered the full model after the univariate step and was the only covariate removed in backward elimination (Additional file 4); continuous age was also screened. Age and baseline parasitaemia were negatively correlated and parasitaemia was preferred.",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Sex indicator; 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      notes = "Screened and not retained (Adoke 2021 Results). 144 of 298 patients female (48.3%; Additional file 4 Table 1).",
      source_name = "SEX"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 298L,
    n_studies = 1L,
    age_range = "0.635-61.9 years (mean 7.3)",
    age_group_pct = c(le5y = 77.5, gt5y = 22.5),
    sex_female_pct = 48.3,
    disease_state = "uncomplicated Plasmodium falciparum malaria (1,000-100,000 asexual parasites/uL with fever or history of fever)",
    dose_range = paste0(
      "single oral dose of artefenomel 800 mg with ferroquine 400 (n = 67), ",
      "600 (n = 77), 900 (n = 76) or 1200 mg (n = 78), adult-equivalent; ",
      "patients under 35 kg received weight-band doses"
    ),
    regions = "Africa 94% (Benin, Burkina Faso, Gabon, Kenya, Mozambique, Uganda); Asia 6% (Vietnam)",
    site_group_pct = c(Africa = 74.2, Africa_flagged = 19.8, Asia = 6.04),
    endpoint = paste0(
      "PCR-adjusted ACPR at day 28 (cure = 1, non-cure = 0); observed ",
      "cure 247 of 298 (82.9%): 73.1%, 83.1%, 86.8% and 87.2% in the 400, ",
      "600, 900 and 1200 mg ferroquine arms (Additional file 4 Table 1)."
    ),
    notes = paste0(
      "All patients with a valid PCR-adjusted ACPR28 and estimated ",
      "exposures to both drugs (Adoke 2021 Methods). Demographics from ",
      "Additional file 4 Tables 1-2. Also screened and not retained: the ",
      "SSR97213 day 7 concentration (collinear with ferroquine), region ",
      "as a two-level factor (superseded by the centre grouping) and ",
      "kelch-13 genotype at screening (confounded with region). No ",
      "interaction between covariates was retained."
    )
  )

  ini({
    # Final estimates of Adoke 2021 Additional file 4 Table 3 ('Final
    # Logistic Regression Model Parameter Estimates'), fitted with R glm()
    # (binomial family) to one record per patient:
    #   ACPR28 ~ (FQDay7 - 60)/10 + (OZDay7 - 6) + (log10BPar - 4) + SCGRP
    # with reference category SCGRP = Africa. The main-text odds ratios
    # (1.4 per 10 ng/mL ferroquine, 1.2 per 1 ng/mL artefenomel, 1/2.9 per
    # log10 unit of parasitaemia, 0.02 for Asia) are exp() of these.
    logit_ref <- 3.21
    label("Logit of PCR-adjusted ACPR28 at ferroquine 60 ng/mL, artefenomel 6 ng/mL, 10,000 parasites/uL, non-flagged African site (unitless)") # Add. file 4 Table 3, Intercept 3.21 (95% CI 2.491, 4.073)
    cov_conc_ferroquine_168h_logit <- 0.3388
    label("Change in ACPR28 log-odds per 10 ng/mL day 7 ferroquine concentration (unitless)") # Add. file 4 Table 3, '(FQ Day7 - 60) / 10' 0.3388 (0.188, 0.5115)
    cov_conc_artefenomel_168h_logit <- 0.1494
    label("Change in ACPR28 log-odds per 1 ng/mL day 7 artefenomel concentration (unitless)") # Add. file 4 Table 3, '(OZ Day7 - 6)' 0.1494 (0.04568, 0.2732)
    cov_para_logit <- -1.04
    label("Change in ACPR28 log-odds per log10 unit of baseline parasitaemia (unitless)") # Add. file 4 Table 3, '(log 10 Baseline Parasitaemia - 4)' -1.04 (-1.815, -0.357)
    cov_site_microscopy_flagged_logit <- -1.228
    label("Shift in ACPR28 log-odds at the three microscopy-flagged African sites (unitless)") # Add. file 4 Table 3, 'Study Center Group = Africa Flagged' -1.228 (-2.202, -0.2668)
    cov_region_asia_logit <- -3.918
    label("Shift in ACPR28 log-odds at Asian (Vietnamese) sites (unitless)") # Add. file 4 Table 3, 'Study Center Group = Asia' -3.918 (-5.556, -2.527)

    # The source likelihood is Bernoulli and estimates no residual error;
    # rxode2 needs an observation declaration, so the probability carries
    # a tiny placeholder additive residual (Fukae_2024_valemetostat_*
    # precedent).
    addSd_prob_acpr28 <- fixed(0.001)
    label("Placeholder additive residual SD on the ACPR28 probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Centred and scaled covariates exactly as in Additional file 4
    z_fq <- (CONC_FERROQUINE_168H - 60) / 10
    z_oz <- CONC_ARTEFENOMEL_168H - 6
    z_para <- log10(PARA) - 4

    logit_acpr28 <- logit_ref +
      cov_conc_ferroquine_168h_logit * z_fq +
      cov_conc_artefenomel_168h_logit * z_oz +
      cov_para_logit * z_para +
      cov_site_microscopy_flagged_logit * SITE_MICROSCOPY_FLAGGED +
      cov_region_asia_logit * REGION_ASIA

    prob_acpr28 <- expit(logit_acpr28)
    prob_acpr28 ~ add(addSd_prob_acpr28)
  })
}
