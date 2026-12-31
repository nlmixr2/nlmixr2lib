Hofmann_2022_moxidectin_cmax <- function() {
  description <- paste0(
    "Alternative exposure-efficacy (cure-rate) model for a single oral dose of ",
    "moxidectin in Strongyloides stercoralis-infected adults in Laos, driven by ",
    "the individual peak whole-blood concentration (Cmax). Logistic regression ",
    "of parasitological cure at day 28 (larvae-negative on quantitative ",
    "Baermann) with an Emax function of Cmax on the logit scale and a logit ",
    "shift for moderate-to-high baseline infection intensity (> 1 larva per ",
    "gram of stool). Cmax is tracked from the published two-compartment ",
    "population PK model of the same trial (Smit 2022; first-order absorption ",
    "after a lag time, allometric body-weight scaling and an age effect on the ",
    "central volume) that the authors used to generate individual exposures. ",
    "Alternative final model of Hofmann 2022 (Table S4); the final ",
    "AUC0-24h-driven model is Hofmann_2022_moxidectin."
  )
  reference <- paste(
    "Hofmann D, Smit C, Sayasone S, Pfister M, Keiser J (2022).",
    "Optimizing moxidectin dosing for Strongyloides stercoralis infections:",
    "Insights from pharmacometric modeling. Clin Transl Sci 15(3):700-708.",
    "doi:10.1111/cts.13189. PK layer: Smit C, Hofmann D, Sayasone S, Keiser J,",
    "Pfister M (2022). Characterization of the Population Pharmacokinetics of",
    "Moxidectin in Adults Infected with Strongyloides Stercoralis: Support for",
    "a Fixed-Dose Treatment Regimen. Clin Pharmacokinet 61:123-132.",
    "doi:10.1007/s40262-021-01048-4",
    sep = " "
  )
  vignette <- "Hofmann_2022_moxidectin"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "Cc in ng/mL (capillary whole blood); prob_parasitological_cure is a probability (0-1)"
  )

  paper_specific_compartments <- c("cmax_central")

  compartmentData <- list(
    depot = list(analyte = "moxidectin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "moxidectin", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "moxidectin", units = "mg", specimen = "tissue", verified = TRUE),
    cmax_central = list(
      analyte = "moxidectin",
      units = "ng/mL",
      specimen = "whole blood",
      verified = TRUE,
      notes = paste0(
        "Integrates the positive part of dCc/dt over the first 24 h after the ",
        "FIRST dose (nominal dose time to 24 h). A single-dose whole-blood curve rises once ",
        "and then falls, so the integral equals the peak concentration Cmax, ",
        "the exposure metric of the Hofmann 2022 alternative model, which the ",
        "authors simulated for each subject's single study dose. It holds its ",
        "value after the peak, so prob_parasitological_cure is final from the ",
        "peak onward; the cure itself was assessed at day 28. Later doses do ",
        "not enter it."
      )
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "PK layer only (Smit 2022). Allometric scaling with fixed exponents ",
        "0.75 on CL/F and Q/F and 1 on V1/F and V2/F, centred on 70 kg. Body ",
        "weight was also screened on the logit of cure and not retained ",
        "(Hofmann 2022 Table S3, BICc 864.7 vs 857.7 without it). Cohort mean ",
        "56.8 kg (SD 8.8) in the 209-subject efficacy dataset (Table S1)."
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "PK layer only (Smit 2022): power effect on V1/F centred on 44.2517 ",
        "years. Age was also screened on the logit of cure and not retained ",
        "(Hofmann 2022 Table S3, BICc 864.5 vs 857.7 without it). Cohort mean 43.8 years (SD 11.8, ",
        "Table S1); adults only."
      ),
      source_name = "AGE"
    ),
    STRONGYLOIDES_LARVAE_PER_GRAM_GT1 = list(
      description = paste0(
        "Moderate-to-high baseline Strongyloides stercoralis infection ",
        "intensity: 1 = more than 1 larva per gram of stool at baseline, ",
        "0 = light infection (0.4 to 1 larva per gram)"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (light infection, 0.4-1 larvae per gram of stool)",
      notes = paste0(
        "Hofmann 2022 Methods: intensity strata light >= 0.4-1, moderate > 1-10 ",
        "and heavy > 10 larvae per gram (LPG) by quantitative Baermann on ",
        "sextuplicate stool samples; the model pools moderate and heavy ",
        "(Results: 'binary categorical covariate (low versus moderate-to-high ",
        "infection intensity)'; Table 1 footnote a: apply INT only if ",
        "infection intensity is moderate-to-high; Table S4 footnote a ",
        "likewise). Baseline, time-fixed. 178 ",
        "of 209 (85%) subjects were moderate or heavy (Table S1)."
      ),
      source_name = "INT"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste0(
        "Gender screened on the logit of cure and not retained (Hofmann 2022 ",
        "Table S3, BICc 864.7 vs 857.7 without it). 34% female (Table S1)."
      ),
      source_name = "gender"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 209L,
    n_studies = 1L,
    age_range = "adults; mean 43.8 years (SD 11.8)",
    weight_range = "mean 56.8 kg (SD 8.8)",
    sex_female_pct = 34,
    race_ethnicity = "not reported; residents of four villages in Nambak District, northern Laos",
    disease_state = paste0(
      "Strongyloides stercoralis-infected adults; baseline intensity light ",
      "(0.4-1 LPG) 15%, moderate (> 1-10 LPG) 43%, heavy (> 10 LPG) 43%"
    ),
    dose_range = paste0(
      "single oral dose of 0 (placebo), 2, 4, 6, 8, 10 or 12 mg moxidectin ",
      "(2 mg tablets) after an oily meat soup; n = 29, 30, 29, 32, 29, 29, 31"
    ),
    regions = "Laos",
    n_observations = paste0(
      "209 binary cure outcomes at day 28 (larvae-negative on sextuplicate ",
      "quantitative Baermann); PK layer fitted to 762 capillary whole-blood ",
      "concentrations from the first 96 moxidectin-treated subjects"
    ),
    notes = paste0(
      "Phase IIa randomized, placebo-controlled dose-finding trial ",
      "NCT04056325 (November 2019 - March 2020). Exposure-efficacy model ",
      "fitted by SAEM in Monolix 2019R2, with individual exposures simulated ",
      "from the Smit 2022 population PK model (five resampled PK parameter ",
      "sets per subject). Observed cure rates 14% on placebo and 73-97% on ",
      "moxidectin (Table S2). Baseline characteristics are Hofmann 2022 Table ",
      "S1; estimates of this alternative model Table S4."
    )
  )

  ini({
    # ---- PK layer: Smit 2022 population PK model (Hofmann 2022 Methods,
    # 'the previously published population PK model', reference 17).
    # Values are Smit 2022 Table 2, as in the registry model
    # Smit_2022_moxidectin (typical values for 70 kg and 44.25 years).
    ltlag <- log(1.64)
    label("Absorption lag time Tlag (h)") # Smit 2022 Table 2: Tlag = 1.64 h (RSE 1.6%)
    lka <- log(3.38)
    label("First-order absorption rate constant Ka (1/h)") # Smit 2022 Table 2: Ka = 3.38 /h (RSE 11%)
    lcl <- log(4.47)
    label("Apparent clearance CL/F at 70 kg (L/h)") # Smit 2022 Table 2: CL/F = 4.47 L/h (RSE 7.6%)
    lvc <- log(136)
    label("Apparent central volume V1/F at 70 kg and 44.25 years (L)") # Smit 2022 Table 2: V1/F = 136 L (RSE 3.4%)
    lq <- log(10.0)
    label("Apparent intercompartmental clearance Q/F at 70 kg (L/h)") # Smit 2022 Table 2: Q/F = 10.0 L/h (RSE 4.5%)
    lvp <- log(1172)
    label("Apparent peripheral volume V2/F at 70 kg (L)") # Smit 2022 Table 2: V2/F = 1172 L (RSE 11%)

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL/F (unitless)") # Smit 2022 Table 2: WT on CL/F = 0.75 FIX
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V1/F (unitless)") # Smit 2022 Table 2: WT on V1/F = 1 FIX
    cov_wt_q <- fixed(0.75)
    label("Allometric exponent of body weight on Q/F (unitless)") # Smit 2022 Table 2: WT on Q/F = 0.75 FIX
    cov_wt_vp <- fixed(1)
    label("Allometric exponent of body weight on V2/F (unitless)") # Smit 2022 Table 2: WT on V2/F = 1 FIX
    cov_age_vc <- -0.422
    label("Power exponent of age on V1/F (unitless)") # Smit 2022 Results 3.2: -0.422 (Table 2 rounds to -0.42)

    # ---- Exposure-efficacy layer: Hofmann 2022 Table S4 (alternative final
    # model), logit(Pcured) = BL + Emax * Cmax / (E50 + Cmax) - INT.
    logit_ref <- -0.72
    label("Logit of the probability of cure at day 28 with no moxidectin exposure, light infection, logit scale (unitless)") # Hofmann 2022 Table S4: BL logit(Pcured) = -0.72 (RSE 48%); bootstrap printed 0.74 (-1.56 to 0.01), minus sign lost
    lemax <- log(4.54)
    label("Maximal increase in the logit of cure produced by moxidectin exposure, Emax, logit scale (unitless)") # Hofmann 2022 Table S4: Emax = 4.54 (RSE 7.4%); bootstrap 4.61 (3.98-5.29)
    lec50 <- log(7.09)
    label("Peak whole-blood concentration producing half of Emax on the logit of cure, E50 (ng/mL)") # Hofmann 2022 Table S4: E50 = 7.09 (RSE 30%); bootstrap 7.19 (3.42-12.5)
    cov_strongyloides_larvae_per_gram_gt1_logit <- 1.39
    label("Decrease in the logit of cure for moderate-to-high baseline infection intensity, INT, logit scale (unitless)") # Hofmann 2022 Table S4: INT = 1.39 (RSE 24%); bootstrap 1.41 (0.72-2.21); subtracted

    # ---- IIV of the PK layer (Smit 2022 Table 2, Monolix omega SDs squared).
    # The exposure-efficacy model has no random effect of its own.
    etaltlag ~ fixed(0.01) # Smit 2022 Table 2: omega Tlag = 0.1 FIX (SD)
    etalka ~ 0.451584 # Smit 2022 Table 2: omega Ka = 0.672 (SD)
    etalcl ~ 0.390625 # Smit 2022 Table 2: omega CL/F = 0.625 (SD)
    etalvc ~ 0.088209 # Smit 2022 Table 2: omega V1/F = 0.297 (SD)
    etalq ~ 0.117649 # Smit 2022 Table 2: omega Q/F = 0.343 (SD)
    etalvp ~ 0.606841 # Smit 2022 Table 2: omega V2/F = 0.779 (SD)

    propSd <- 0.165
    label("Proportional residual error on whole-blood moxidectin (fraction)") # Smit 2022 Table 2: proportional error b = 0.165 (SD)

    # The cure likelihood is Bernoulli; this placeholder only lets rxode2
    # emit the probability as an observation.
    addSd_prob_parasitological_cure <- fixed(0.001)
    label("Placeholder additive residual SD on the cure probability, the source likelihood is Bernoulli and reports no residual (unitless)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Smit 2022 MLXTRAN covariate centring: log(WT/70), log(AGE/44.2517).
    wtref <- 70
    ageref <- 44.2517

    tlag <- exp(ltlag + etaltlag)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / wtref)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / wtref)^cov_wt_vc * (AGE / ageref)^cov_age_vc
    q <- exp(lq + etalq) * (WT / wtref)^cov_wt_q
    vp <- exp(lvp + etalvp) * (WT / wtref)^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    dcentral <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(central) <- dcentral
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # Dose in mg, volume in L: mg/L * 1000 = ng/mL.
    Cc <- 1000 * central / vc

    # Peak whole-blood concentration after the first dose (ng/mL): the
    # positive part of dCc/dt integrated over the first 24 h. rxode2 measures
    # tafd() from the lag-shifted dose, so adding tlag puts the window at
    # nominal dose time to 24 h. tafd() is NA before the first dose, so the
    # gate is 0 there.
    d/dt(cmax_central) <- max(1000 * dcentral / vc, 0) * (tafd() + tlag < 24)

    # Hofmann 2022 Equations 1 and 3 with the Table S4 covariate term: INT is
    # subtracted for moderate-to-high intensity, as in the final model.
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    logit_parasitological_cure <- logit_ref + emax * cmax_central / (ec50 + cmax_central) -
      cov_strongyloides_larvae_per_gram_gt1_logit * STRONGYLOIDES_LARVAE_PER_GRAM_GT1
    prob_parasitological_cure <- expit(logit_parasitological_cure)

    Cc ~ prop(propSd)
    prob_parasitological_cure ~ add(addSd_prob_parasitological_cure)
  })
}
