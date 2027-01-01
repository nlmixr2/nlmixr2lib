Laffont_2022_buprenorphine_opioidUse <- function() {
  description <- paste(
    "Mixed-effects logistic exposure-response model of weekly opioid",
    "abstinence (negative central urine drug screen AND negative self-report",
    "for past-week illicit opioid use) under monthly subcutaneous",
    "extended-release buprenorphine (BUP-XR, SUBLOCADE) in adults with",
    "moderate-to-severe opioid use disorder, from the pivotal phase 3",
    "double-blind placebo-controlled study NCT02357901 (489 participants).",
    "logit P(abstinent) = alpha + Emax * C / (EC50 + C) + eta. The intercept",
    "alpha carries a 300/100-mg arm factor and fractional OPRD1 rs678849",
    "TC/TT (delta-opioid receptor) effects; Emax carries fractional",
    "employment and Black/African American effects; EC50 carries fractional",
    "injection-route, OPRD1 rs678849 TC/TT and Black/African American",
    "effects. The model has no PK ODE: the buprenorphine plasma",
    "concentration CP_BPN_NGML is a required time-varying input (the authors",
    "used individual predictions from the Jones 2021 BUP-XR popPK model,",
    "packaged as modellib('Jones_2021_buprenorphine'))."
  )
  reference <- paste(
    "Laffont CM, Ngaimisi E, Gopalakrishnan M, Ivaturi V, Young M,",
    "Greenwald MK, Heidbreder C (2022). Buprenorphine exposure levels to",
    "optimize treatment outcomes in opioid use disorder. Front Pharmacol.",
    "13:1052113. doi:10.3389/fphar.2022.1052113.",
    "Parameter estimates from Table 2; model equations from the",
    "Supplementary Material ('Modeling of opioid use (Phase 3 study)').",
    "Sister models from the same paper:",
    "modellib('Laffont_2022_buprenorphine_craving'),",
    "modellib('Laffont_2022_buprenorphine_dropout'),",
    "modellib('Laffont_2022_buprenorphine_hydromorphoneReinforcement')."
  )
  vignette <- "Laffont_2022_buprenorphine"

  depends <- c("CP_BPN_NGML")

  units <- list(
    time = "h",
    dosing = "N/A (PD-only; buprenorphine plasma concentration is a required input covariate)",
    concentration = "ng/mL (CP_BPN_NGML input covariate); the observation is a binary weekly opioid-use status"
  )

  covariateData <- list(
    CP_BPN_NGML = list(
      description = "Buprenorphine plasma concentration driving the Emax effect on the logit of abstinence. Time-varying; supplied per record.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Methods 2.4: individual predicted concentrations from the Jones 2021 BUP-XR / transmucosal popPK model (EBEs). Set to 0 for placebo.",
      source_name = "C_p,ij (Supplementary Material, fd = Emax model of BUP exposure)"
    ),
    REGIMEN_MAINT_100MG = list(
      description = "Randomised to the 300/100-mg BUP-XR regimen (two 300-mg injections followed by four 100-mg monthly maintenance doses); 0 = 300/300-mg regimen or placebo.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (300/300-mg regimen or placebo)",
      notes = "Multiplies the intercept alpha by 0.794 (Table 2 'relative intercept for 300/100 mg compared to 300/300 mg and PBO'); alpha is negative, so this raises the drug-free probability of abstinence from 3.6% to 6.8% (Results), attributed to chance.",
      source_name = "300/100 mg"
    ),
    EMPLOYED = list(
      description = "Employed at baseline (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not employed)",
      notes = "Fractional increase in Emax of 0.427 (+43%; Table 2, Results).",
      source_name = "EMPLY"
    ),
    RACE_BLACK = list(
      description = "Self-identified Black / African American race (1 = yes, 0 = otherwise).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White or other race)",
      notes = "Fractional decrease in Emax of 0.311 (-31%) and in EC50 of 0.113 (-11%, large uncertainty) for African Americans (Table 2, Results).",
      source_name = "RACE (African Americans)"
    ),
    OPIOID_ROUTE_INJECTION = list(
      description = "Injection reported as the main route of opioid use at baseline (1 = yes, 0 = non-injection route).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-injection main route)",
      notes = "Fractional increase in EC50 of 2.57: injecting users had a 3.6-fold higher EC50 (4.3 vs 1.2 ng/mL; Table 2, Results).",
      source_name = "INJUSE"
    ),
    SNP_OPRD1_RS678849_HET = list(
      description = "Heterozygous (TC) genotype of OPRD1 rs678849, the delta-opioid receptor gene variant (1 = TC, 0 = otherwise).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CC wild-type homozygote, when paired with SNP_OPRD1_RS678849_HOM = 0)",
      notes = "Fractional change in alpha of 0.133 and fractional decrease in EC50 of 0.713 (71% lower EC50) for the TC genotype (Table 2, Results). Paired with SNP_OPRD1_RS678849_HOM; both 0 = CC reference.",
      source_name = "OPRD1 TC (rs678849)"
    ),
    SNP_OPRD1_RS678849_HOM = list(
      description = "Homozygous-variant (TT) genotype of OPRD1 rs678849, the delta-opioid receptor gene variant (1 = TT, 0 = otherwise).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CC wild-type homozygote, when paired with SNP_OPRD1_RS678849_HET = 0)",
      notes = "Fractional change in alpha of 0.309 and fractional decrease in EC50 of 0.937 (94% lower EC50) for the TT genotype (Table 2, Results). Paired with SNP_OPRD1_RS678849_HET; both 0 = CC reference.",
      source_name = "OPRD1 TT (rs678849)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 489L,
    n_studies = 1L,
    age_range = "18-65 years",
    disease_state = "Treatment-seeking adults with moderate-to-severe opioid use disorder (DSM-5); average reported opioid use 11-12 years.",
    sex_female_pct = 33.6,
    race_ethnicity = c(White = 71.3, `Black/African American` = 26.1, Other = 2.0),
    dose_range = "BUP-XR 300/300 mg (six 300-mg injections), 300/100 mg (two 300-mg then four 100-mg), or placebo, every 4 weeks for 24 weeks, after a 1-2 week transmucosal buprenorphine run-in (8-24 mg/day).",
    regions = "USA",
    biomarkers = "Weekly opioid-use status (0 = abstinent when urine drug screen and self-report both negative, 1 = opioid use).",
    notes = "Phase 3 study NCT02357901 (Haight 2019). 489 of 504 enrolled were included in the concentration-response analyses (one site, 15 participants, excluded for compliance). 8,860 paired concentration/opioid-use observations (Figure 4). Baseline characteristics in Supplementary Table S3."
  )

  ini({
    # Intercept on the logit of P(no opioid use)
    logite0 <- -3.30; label("Intercept alpha on the logit of abstinence (unitless)") # Table 2 'alpha' = -3.30 (RSE 16%)
    cov_regimen_maint_100mg_logite0 <- 0.794; label("Multiplicative factor on alpha for the 300/100-mg arm (unitless)") # Table 2 'relative intercept 300/100 mg' = 0.794 (RSE 10%)
    cov_oprd1_rs678849_het_logite0 <- 0.133; label("Fractional change in alpha for OPRD1 rs678849 TC genotype (unitless)") # Table 2 'beta_alpha OPRD1 TC' = 0.133 (RSE 150%)
    cov_oprd1_rs678849_hom_logite0 <- 0.309; label("Fractional change in alpha for OPRD1 rs678849 TT genotype (unitless)") # Table 2 'beta_alpha OPRD1 TT' = 0.309 (RSE 92%)

    # Emax relationship on the logit scale
    lemax <- log(4.86); label("Maximal buprenorphine effect Emax on the logit of abstinence (unitless)") # Table 2 'Emax' = 4.86 (RSE 9.7%)
    cov_employed_emax <- 0.427; label("Fractional increase in Emax for employment at baseline (unitless)") # Table 2 'beta_Emax EMPLY' = 0.427 (RSE 37%)
    cov_race_black_emax <- -0.311; label("Fractional change in Emax for African Americans (unitless)") # Table 2 'beta_Emax RACE' = -0.311 (RSE 31%)

    # EC50 and its fractional covariate effects
    lec50 <- log(1.21); label("Buprenorphine concentration giving half of Emax (ng/mL)") # Table 2 'EC50' = 1.21 ng/mL (RSE 44%)
    cov_opioid_route_injection_ec50 <- 2.57; label("Fractional increase in EC50 for injection as the main route of opioid use (unitless)") # Table 2 'beta_EC50 INJUSE' = 2.57 (RSE 47%)
    cov_oprd1_rs678849_het_ec50 <- -0.713; label("Fractional change in EC50 for OPRD1 rs678849 TC genotype (unitless)") # Table 2 'beta_EC50 OPRD1 TC' = -0.713 (RSE 19%)
    cov_oprd1_rs678849_hom_ec50 <- -0.937; label("Fractional change in EC50 for OPRD1 rs678849 TT genotype (unitless)") # Table 2 'beta_EC50 OPRD1 TT' = -0.937 (RSE 4.0%)
    cov_race_black_ec50 <- -0.113; label("Fractional change in EC50 for African Americans (unitless)") # Table 2 'beta_EC50 RACE' = -0.113 (RSE 910%)

    # IIV: additive (normal) on the intercept, log-normal on Emax and EC50.
    # Log-normal CV% converted as omega^2 = log(1 + CV^2) (Table 2 footnote).
    etalogite0 ~ 6.9696 # Table 2 'IIV alpha' SD = 2.64 (RSE 6.0%); variance 2.64^2
    etalemax ~ 0.13962 # Table 2 'IIV Emax' = 38.7 CV% (RSE 32%); log(1 + 0.387^2)
    etalec50 ~ 1.18788 # Table 2 'IIV EC50' = 151 CV% (RSE 0.39%); log(1 + 1.51^2)
  })

  model({
    # Intercept: 300/100-mg arm multiplier (power form, like the 300/300 vs
    # 300/100 relative intercept) and fractional OPRD1 effects. TC and TT are
    # mutually exclusive, so the sum picks the right genotype factor.
    alpha <- logite0 *
      cov_regimen_maint_100mg_logite0^REGIMEN_MAINT_100MG *
      (1 + cov_oprd1_rs678849_het_logite0 * SNP_OPRD1_RS678849_HET +
        cov_oprd1_rs678849_hom_logite0 * SNP_OPRD1_RS678849_HOM)

    # Fractional covariate effects theta*(1 + beta*COV), the form the paper
    # reports ('fractional change/increase/decrease in ...'); identical to a
    # power multiplier for these binary covariates.
    emax <- exp(lemax + etalemax) *
      (1 + cov_employed_emax * EMPLOYED) *
      (1 + cov_race_black_emax * RACE_BLACK)
    ec50 <- exp(lec50 + etalec50) *
      (1 + cov_opioid_route_injection_ec50 * OPIOID_ROUTE_INJECTION) *
      (1 + cov_oprd1_rs678849_het_ec50 * SNP_OPRD1_RS678849_HET +
        cov_oprd1_rs678849_hom_ec50 * SNP_OPRD1_RS678849_HOM) *
      (1 + cov_race_black_ec50 * RACE_BLACK)

    fc <- emax * CP_BPN_NGML / (ec50 + CP_BPN_NGML)
    logit_opioid_abstinence <- alpha + fc + etalogite0
    prob_opioid_abstinence <- expit(logit_opioid_abstinence)

    # Binary endpoint: rxode2 category 1 is no opioid use (paper Y = 0) and
    # category 2 is opioid use (Y = 1), so the category index is Y + 1.
    opioid_use ~ c(prob_opioid_abstinence)
  })
}
