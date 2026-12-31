Takahashi_2012_dacomitinib <- function() {
  description <- paste(
    "Empirical longitudinal tumor-size model (sum of longest dimensions of target lesions, cm)",
    "for Japanese adults with advanced solid tumors receiving oral dacomitinib (PF-00299804)",
    "15, 30, or 45 mg once daily in a phase I dose-escalation study (NCT00783328).",
    "Closed-form profile TS(t) = BASE * exp(-SR * t) + TPR * t (Wang 2009 form) with time t",
    "in weeks (Table 5 prints day units, which are treated as a misprint for weeks based on",
    "observed times to progression and Figure 3 population predictions).",
    "Baseline tumor size is supplied via canonical TUM_SLD (mm, converted to cm internally);",
    "EGFR mutation status (TUM_EGFR_MUT, with untested patients pooled with wild type per Figure 4)",
    "reduces shrinkage rate by 85% in EGFR wild-type/untested versus EGFR-mutant tumors.",
    "Diagonal log-normal IIV on shrinkage and progression rates; exponential residual error.",
    sep = " "
  )
  reference <- paste(
    "Takahashi T, Boku N, Murakami H, Naito T, Tsuya A, Nakamura Y, Ono A, Machida N,",
    "Yamazaki K, Watanabe J, Ruiz-Garcia A, Imai K, Ohki E, Yamamoto N.",
    "Phase I and pharmacokinetic study of dacomitinib (PF-00299804), an oral irreversible,",
    "small molecule inhibitor of human epidermal growth factor receptor-1, -2, and -4",
    "tyrosine kinases, in Japanese patients with advanced solid tumors.",
    "Invest New Drugs. 2012;30(6):2352-2363.",
    "doi:10.1007/s10637-011-9789-z",
    sep = " "
  )
  vignette <- "Takahashi_2012_dacomitinib"
  units <- list(time = "week", dosing = "mg", concentration = "cm (tumor size)")

  covariateData <- list(
    TUM_SLD = list(
      description = "Observed baseline sum of longest dimensions of target lesions per RECIST version 1.0, time-fixed.",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Canonical TUM_SLD is supplied in mm and divided by 10 inside model() to convert to cm, matching the cm scale of TPR (Table 5) and tumor size (Figure 3).",
      source_name = "BASE"
    ),
    TUM_EGFR_MUT = list(
      description = "Tumor EGFR mutation status indicator: 1 = EGFR-mutant tumor, 0 = EGFR wild-type or untested tumor.",
      units = "(binary)",
      type = "binary",
      reference_category = "1 in this model (EGFR-mutant is the theta_0 reference with SR = 0.063 /week; wild-type or untested applies 1 + cov_tum_egfr_mut_kse = 0.15, giving SR = 0.00945 /week).",
      notes = "Time-fixed. In Table 1, 3 patients were EGFR-positive, 3 were EGFR wild-type, and 7 were not tested; Figure 4 displays two groups (EGFR+ with n = 3 vs EGFR-), indicating untested patients were pooled with wild-type as TUM_EGFR_MUT = 0.",
      source_name = "EGFR mutation status"
    )
  )

  covariatesDataExcluded <- list(
    DOSE = list(
      description = "Oral dacomitinib daily dose cohort (15, 30, or 45 mg QD).",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the full-model covariate evaluation on SR and TPR (Methods and Figure 4) and not retained in the final model.",
      source_name = "Dose cohort"
    ),
    SEXF = list(
      description = "Sex indicator: 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened in the full-model covariate evaluation on SR and TPR (Methods and Figure 4) and not retained in the final model.",
      source_name = "Gender"
    ),
    ECOG_GE1 = list(
      description = "Baseline Eastern Cooperative Oncology Group performance status indicator: 1 = ECOG PS >= 1 (all non-zero patients had ECOG PS 1), 0 = ECOG PS 0.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG PS 0)",
      notes = "Screened in the full-model covariate evaluation on SR and TPR (Methods and Figure 4) and not retained in the final model.",
      source_name = "Baseline ECOG PS"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 13L,
    n_studies = 1L,
    age_range = "36-71 years",
    sex_female_pct = 61.5,
    race_ethnicity = c(Japanese = 100),
    disease_state = "Advanced solid tumors (lung n = 9 [8 NSCLC, 1 SCLC], colon n = 2, breast n = 1, metastatic neoplasm n = 1); EGFR mutation positive n = 3, wild-type n = 3, not done n = 7; ECOG PS 0 (n = 5) or 1 (n = 8).",
    dose_range = "Dacomitinib 15 mg (n = 3), 30 mg (n = 3), or 45 mg (n = 7) oral single dose (Day -9), followed after 9 days by continuous QD dosing in 21-day cycles.",
    regions = "Japan (single center: Shizuoka Cancer Center, Shizuoka; NCT00783328).",
    sampling_window = "Tumor assessments at baseline, cycle 2, cycle 4, and every 6 weeks thereafter.",
    assay = "Sum of longest dimensions of target lesions by spiral CT or MRI per RECIST version 1.0 (cm).",
    notes = "Baseline demographics from Takahashi 2012 Table 1 (N = 13 Japanese patients; cohort median ages 56.0, 66.0, and 65.0 years for 15, 30, and 45 mg QD; baseline body weight not reported). Results text states NSCLC n = 9, whereas Table 1 footnote a and Table 4 distinguish 8 NSCLC plus 1 SCLC."
  )

  ini({
    # Structural typical values (Takahashi 2012 Table 5).
    # Time unit is weeks: Table 5 prints 'day-1' and 'cm/day', which contradict
    # Table 4 times to progression and Figure 3 population predictions (see vignette).
    lkse <- log(0.063) ; label("Typical exponential tumor-shrinkage rate constant SR in EGFR-mutant patients (1/week)") # Table 5: theta_SR = 0.063 (RSE 52.3%); printed 'day-1' treated as 1/week
    lkgrow_linear   <- log(0.187) ; label("Typical linear tumor-progression rate TPR (cm/week)") # Table 5: theta_TPR = 0.187 (RSE 41.3%); printed 'cm/day' treated as cm/week

    # Dichotomous covariate effect (Methods Eq 4, Results text, Table 5):
    # theta = theta_0 * (1 + theta_x * x), with x = 1 for EGFR wild-type/untested.
    cov_tum_egfr_mut_kse <- -0.85 ; label("Fractional change in SR for EGFR wild-type or untested vs EGFR-mutant (unitless)") # Table 5: theta_mutation.on.SR = -0.85 (RSE 9%); Results: '85% less in EGFR wild type versus EGFR mutant'

    # Inter-individual variability (Methods Eq 2, Table 5):
    # Methods states IIV estimates are presented as SD = sqrt(omega^2); Table 5
    # reports 76 and 58 (percent SD = 0.76 and 0.58), so omega^2 = SD^2.
    etalkse ~ 0.5776 # Table 5: IIV on SR = 76 (shrinkage 5.48%); omega^2 = 0.76^2 = 0.5776
    etalkgrow_linear   ~ 0.3364 # Table 5: IIV on TPR = 58 (shrinkage 5.49%); omega^2 = 0.58^2 = 0.3364

    # Residual variability (Methods Eq 3, Table 5):
    # Y_ij = F_ij * exp(eps_ij), eps_ij ~ N(0, sigma^2), sigma = 0.084.
    expSd <- 0.084 ; label("Exponential residual error SD on the log scale (unitless)") # Table 5: sigma = 0.084 (RSE 13%, shrinkage 9.08%)
  })

  model({
    # Convert canonical baseline sum of longest diameters from mm to cm
    rbase <- TUM_SLD / 10

    # Individual tumor shrinkage rate (SR) and linear progression rate (TPR)
    # Methods Eq 2 and Eq 4: x = 1 - TUM_EGFR_MUT (0 = mutant, 1 = wild-type/untested)
    kse <- exp(lkse + etalkse) * (1 + cov_tum_egfr_mut_kse * (1 - TUM_EGFR_MUT))
    kgrow_linear   <- exp(lkgrow_linear + etalkgrow_linear)

    # Methods Eq 1 (Wang 2009 form): TS_i(t) = BASE_i * exp(-SR_i * t) + TPR_i * t
    # Time t is in weeks from treatment start; tumor_size is in cm
    tumor_size <- rbase * exp(-kse * t) + kgrow_linear * t

    # Methods Eq 3: homoscedastic exponential residual error
    tumor_size ~ lnorm(expSd)
  })
}
