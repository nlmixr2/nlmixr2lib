Wang_2025_emtricitabine <- function() {
  description <- paste(
    "Two-compartment population PK model for oral emtricitabine (FTC) in",
    "children and adolescents aged 2 to <18 years with HIV-1 (Wang 2025,",
    "PAGE 33 Abstract 11742), pooled from six Phase 2/3 studies (437",
    "participants, 4597 observations). Absorption is modeled by a chain of",
    "five transit compartments (dosing depot, five transit states, and an",
    "absorption depot; ktr = (5 + 1) / MTT) followed by first-order",
    "absorption (ka) into the central compartment, with first-order",
    "elimination. Body weight enters via fixed allometric scaling (0.75 on",
    "CL/F and Q/F; 1 on Vc/F and Vp/F; reference 40 kg). Proportional",
    "categorical effects on CL/F relative to E/C/F/TAF are included for",
    "B/F/TAF, E/C/F/TDF, boosted ATV + F/TAF, boosted DRV + F/TAF,",
    "LPV/r + F/TAF, and F/TAF with other unboosted regimens."
  )
  reference <- "Wang X, Kawakatsu S, Wen A, Vieira VA, Zheng Y. Population Pharmacokinetic Analysis of Emtricitabine  in Adolescents and Children with HIV-1. PAGE 33 (2025) Abstr 11742 [www.page-meeting.org/?abstract=11742]."
  vignette <- "Wang_2025_emtricitabine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline or time-varying body weight used for fixed allometric scaling on CL/F and Q/F (exponent 0.75) and on Vc/F and Vp/F (exponent 1), centered at a 40 kg reference subject (abstract Results; poster Table 2 footnote and Figure 1).",
      source_name = "Body weight"
    ),
    TRT_BFTAF = list(
      description = "Combination regimen indicator: 1 = B/F/TAF (bictegravir/emtricitabine/tenofovir alafenamide), 0 = other",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (E/C/F/TAF when all six TRT_* indicators are 0)",
      notes = "Mutually exclusive binary indicator among the six non-reference combination regimens in poster Table 2. Multiplies CL/F by 1.14 relative to the reference treatment E/C/F/TAF.",
      source_name = "B/F/TAF"
    ),
    TRT_ECFTDF = list(
      description = "Combination regimen indicator: 1 = E/C/F/TDF (elvitegravir/cobicistat/emtricitabine/tenofovir disoproxil fumarate), 0 = other",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (E/C/F/TAF when all six TRT_* indicators are 0)",
      notes = "Mutually exclusive binary indicator among the six non-reference combination regimens in poster Table 2. Multiplies CL/F by 0.934 relative to the reference treatment E/C/F/TAF.",
      source_name = "E/C/F/TDF"
    ),
    TRT_BOOSTED_ATV_FTAF = list(
      description = "Combination regimen indicator: 1 = boosted atazanavir (ATV/co or ATV/r) + F/TAF, 0 = other",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (E/C/F/TAF when all six TRT_* indicators are 0)",
      notes = "Mutually exclusive binary indicator pooling ATV/co + F/TAF (n = 29) and ATV/r + F/TAF (n = 1) per poster Table 2. Multiplies CL/F by 0.945 relative to E/C/F/TAF.",
      source_name = "boosted ATV + F/TAF"
    ),
    TRT_BOOSTED_DRV_FTAF = list(
      description = "Combination regimen indicator: 1 = boosted darunavir (DRV/co or DRV/r) + F/TAF, 0 = other",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (E/C/F/TAF when all six TRT_* indicators are 0)",
      notes = "Mutually exclusive binary indicator pooling DRV/co + F/TAF (n = 22) and DRV/r + F/TAF (n = 1) per poster Table 2. Multiplies CL/F by 0.879 relative to E/C/F/TAF.",
      source_name = "boosted DRV + F/TAF"
    ),
    TRT_LPVR_FTAF = list(
      description = "Combination regimen indicator: 1 = lopinavir/ritonavir (LPV/r) + F/TAF, 0 = other",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (E/C/F/TAF when all six TRT_* indicators are 0)",
      notes = "Mutually exclusive binary indicator among the six non-reference combination regimens in poster Table 2. Multiplies CL/F by 1.28 relative to E/C/F/TAF.",
      source_name = "LPV/r + F/TAF"
    ),
    TRT_OTHER_FTAF = list(
      description = "Combination regimen indicator: 1 = F/TAF with other (unboosted) antiretroviral treatment, 0 = other",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (E/C/F/TAF when all six TRT_* indicators are 0)",
      notes = "Mutually exclusive binary indicator among the six non-reference combination regimens in poster Table 2. Multiplies CL/F by 1.12 relative to E/C/F/TAF.",
      source_name = "other treatment + F/TAF"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age at baseline",
      units = "years",
      type = "continuous",
      notes = "Summarized in poster Table 1 (mean 11.6, SD 3.83, median 12.0, range 3-17 years; study inclusion 2 to <18 years) and screened in the full covariate model; not retained in poster Table 2."
    ),
    SEXF = list(
      description = "Biological sex indicator: 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      notes = "Summarized in poster Table 1 (238 female [54.5%], 199 male [45.5%]) and screened in the full covariate model; not retained in poster Table 2."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (Schwartz equation)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Summarized in poster Table 1 (Schwartz eGFR mean 155, SD 28.3, median 152, range 89.0-283 mL/min/1.73 m^2) and screened in the full covariate model; not retained in poster Table 2."
    ),
    TREATMENT_NAIVE = list(
      description = "HIV treatment-naive indicator: 1 = HIV treatment naive, 0 = HIV treatment experienced and virologically suppressed",
      units = "(binary)",
      type = "binary",
      notes = "Summarized in poster Table 1 (337 naive [77.1%], 100 experienced/virologically suppressed [22.9%]) and screened in the full covariate model; not retained in poster Table 2."
    ),
    RACE_BLACK = list(
      description = "Black or African American race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Summarized in poster Table 1 (Black or African American 333 [76.2%], Asian 66 [15.1%], Other 29 [6.6%], White 9 [2.1%]) and screened in the full covariate model; not retained in poster Table 2."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "emtricitabine", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "emtricitabine", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "emtricitabine", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "emtricitabine", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "emtricitabine", units = "mg", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "emtricitabine", units = "mg", specimen = "administration site", verified = TRUE),
    transit6 = list(
      analyte = "emtricitabine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE,
      notes = "Absorption compartment receiving the last transit transfer (ktr) and emptying into central at first-order rate ka."
    ),
    central = list(analyte = "emtricitabine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "emtricitabine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 437L,
    n_observations = 4597L,
    n_studies = 6L,
    age_range = "3-17 years (protocol inclusion 2 to <18 years)",
    age_median = "12.0 years (mean 11.6, SD 3.83 years)",
    weight_range = "14.1-123 kg",
    weight_median = "37.6 kg (mean 40.2, SD 17.5 kg)",
    sex_female_pct = 54.5,
    race_ethnicity = c(Black = 76.2, Asian = 15.1, Other = 6.6, White = 2.1),
    disease_state = "Children and adolescents aged 2 to <18 years with HIV-1 (337 [77.1%] HIV treatment naive; 100 [22.9%] HIV treatment experienced and virologically suppressed)",
    dose_range = "Oral FTC 120 mg QD (14 to <25 kg) or 200 mg QD (>=25 kg) in FTC-containing combination antiretroviral regimens",
    renal_function = "Schwartz eGFR mean 155 (SD 28.3), median 152 (range 89.0-283) mL/min/1.73 m^2",
    co_medication = paste(
      "E/C/F/TAF 176 (40.3%), B/F/TAF 122 (27.9%), E/C/F/TDF 50 (11.4%),",
      "ATV/co + F/TAF 29 (6.6%), LPV/r + F/TAF 23 (5.3%), DRV/co + F/TAF 22",
      "(5.0%), F/TAF + other (unboosted) 13 (3.0%), ATV/r + F/TAF 1 (0.2%),",
      "DRV/r + F/TAF 1 (0.2%)"
    ),
    studies = "Six Phase 2/3 studies: GS-US-216-0128, GS-US-292-0106, GS-US-292-1515, GS-US-311-1269, GS-US-380-1474, GS-US-236-0112",
    notes = paste(
      "Baseline demographics from poster Table 1 (N = 437 subjects, 4597 PK",
      "observations). Weight bands: >=35 kg n = 252 (57.7%), 25 to <35 kg",
      "n = 106 (24.3%), 14 to <25 kg n = 79 (18.1%). Estimated in NONMEM v7.5",
      "using SAEM followed by Monte Carlo importance sampling."
    )
  )

  ini({
    # Structural PK parameters (poster Table 2; CL/F, Vc/F, and MTT also in
    # abstract Results). Reference subject: 40 kg receiving E/C/F/TAF with
    # FTC 200 mg. Apparent parameters (oral administration, F not estimated).
    lcl <- log(12.1); label("Apparent clearance CL/F for a 40 kg subject on E/C/F/TAF (L/h)") # Poster Table 2 'CL/F' = 12.1 L/hr (95% CI 11.6, 12.7); abstract Results
    lvc <- log(64.4); label("Apparent central volume Vc/F for a 40 kg subject (L)") # Poster Table 2 'Vc/F' = 64.4 L (95% CI 61.4, 67.5); abstract Results
    lq <- log(1.80); label("Apparent intercompartmental clearance Q/F for a 40 kg subject (L/h)") # Poster Table 2 'Q/F' = 1.80 L/hr (95% CI 1.63, 1.98)
    lvp <- log(133); label("Apparent peripheral volume Vp/F for a 40 kg subject (L)") # Poster Table 2 'Vp/F' = 133 L (95% CI 102, 173)
    lmtt <- log(0.696); label("Mean transit time MTT of the five-compartment absorption chain (h)") # Poster Table 2 'MTT' = 0.696 hr (95% CI 0.586, 0.826); abstract Results
    lka <- log(3.75); label("First-order absorption rate constant KA (1/h)") # Poster Table 2 'KA' = 3.75 1/hr (95% CI 2.76, 5.11)
    ntr <- fixed(5); label("Number of transit compartments in the absorption chain (count)") # Abstract Results and poster Model Development: 'five transit compartments'

    # Allometric body-weight scaling exponents (fixed at theoretical values,
    # centered at 40 kg; abstract Results and poster Table 2 footnote).
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent of body weight on CL/F and Q/F (unitless)") # Abstract Results and poster Table 2 footnote: 'fixed exponents (0.75 for clearances and 1 for volumes)'
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent of body weight on Vc/F and Vp/F (unitless)") # Abstract Results and poster Table 2 footnote: 'fixed exponents (0.75 for clearances and 1 for volumes)'

    # Proportional categorical treatment-regimen multipliers on CL/F relative to
    # E/C/F/TAF (poster Table 2: 'Categorical covariate effects were modeled as
    # proportional'; estimated in the log-domain and reported back-transformed).
    cov_trt_bftaf_cl <- 1.14; label("Proportional multiplier on CL/F for B/F/TAF vs E/C/F/TAF (unitless)") # Poster Table 2 'CL/F ~ B/F/TAF' = 1.14 (95% CI 1.07, 1.22)
    cov_trt_ecftdf_cl <- 0.934; label("Proportional multiplier on CL/F for E/C/F/TDF vs E/C/F/TAF (unitless)") # Poster Table 2 'CL/F ~ E/C/F/TDF' = 0.934 (95% CI 0.859, 1.01)
    cov_trt_boosted_atv_ftaf_cl <- 0.945; label("Proportional multiplier on CL/F for boosted ATV + F/TAF vs E/C/F/TAF (unitless)") # Poster Table 2 'CL/F ~ boosted ATV + F/TAF' = 0.945 (95% CI 0.865, 1.03)
    cov_trt_boosted_drv_ftaf_cl <- 0.879; label("Proportional multiplier on CL/F for boosted DRV + F/TAF vs E/C/F/TAF (unitless)") # Poster Table 2 'CL/F ~ boosted DRV + F/TAF' = 0.879 (95% CI 0.787, 0.982)
    cov_trt_lpvr_ftaf_cl <- 1.28; label("Proportional multiplier on CL/F for LPV/r + F/TAF vs E/C/F/TAF (unitless)") # Poster Table 2 'CL/F ~ LPV/r + F/TAF' = 1.28 (95% CI 1.15, 1.42)
    cov_trt_other_ftaf_cl <- 1.12; label("Proportional multiplier on CL/F for F/TAF with other unboosted treatment vs E/C/F/TAF (unitless)") # Poster Table 2 'CL/F ~ other treatment + F/TAF' = 1.12 (95% CI 0.958, 1.32)

    # Inter-individual variability (poster Table 2). The Random Effect column
    # header prints 'SD' but the numerical entries are log-normal OMEGA
    # variances: sqrt(exp(0.0464)-1) = 21.8%, sqrt(exp(0.0496)-1) = 22.5%,
    # sqrt(exp(1.36)-1) = 170.2%, matching the printed CV% column and Figure 3
    # percentile spread. No IIV is reported on Q/F, Vp/F, or KA.
    etalcl ~ 0.0464 # Poster Table 2 'CL/F' random effect = 0.0464 (CV% = 21.8%, 95% CI 0.0367-0.0561, shrinkage 9.25%)
    etalvc ~ 0.0496 # Poster Table 2 'Vc/F' random effect = 0.0496 (CV% = 22.5%, 95% CI 0.0222-0.0770, shrinkage 37.4%)
    etalmtt ~ 1.36 # Poster Table 2 'MTT' random effect = 1.36 (CV% = 170%, 95% CI 1.07-1.64, shrinkage 16.1%)

    # Residual error: proportional residual SD (poster Table 2 row 'sigma';
    # verified as linear proportional SD = 0.458 against Figure 2 pcVPCs).
    propSd <- 0.458; label("Proportional residual error (fraction)") # Poster Table 2 'sigma' = 0.458 (95% CI 0.436, 0.480)
  })

  model({
    # 1. Proportional categorical regimen multiplier on CL/F (reference:
    #    E/C/F/TAF when all six indicators equal 0) and allometric weight
    #    scaling (reference weight 40 kg).
    trt_cl <- cov_trt_bftaf_cl^TRT_BFTAF *
      cov_trt_ecftdf_cl^TRT_ECFTDF *
      cov_trt_boosted_atv_ftaf_cl^TRT_BOOSTED_ATV_FTAF *
      cov_trt_boosted_drv_ftaf_cl^TRT_BOOSTED_DRV_FTAF *
      cov_trt_lpvr_ftaf_cl^TRT_LPVR_FTAF *
      cov_trt_other_ftaf_cl^TRT_OTHER_FTAF

    allom_cl <- (WT / 40)^cov_wt_cl_q
    allom_v <- (WT / 40)^cov_wt_vc_vp

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl) * allom_cl * trt_cl
    vc <- exp(lvc + etalvc) * allom_v
    q <- exp(lq) * allom_cl
    vp <- exp(lvp) * allom_v
    mtt <- exp(lmtt + etalmtt)
    ka <- exp(lka)
    ktr <- (ntr + 1) / mtt

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system: dosing depot -> five transit compartments -> absorption
    #    compartment (transit6) -> central (at rate ka) <-> peripheral1.
    #    Six ktr transfers give MTT = (ntr + 1) / ktr, matching the Savic
    #    5-transit-compartment chain while preserving mass across repeat doses.
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(transit5) <- ktr * transit4 - ktr * transit5
    d/dt(transit6) <- ktr * transit5 - ka * transit6
    d/dt(central) <- ka * transit6 - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observation and residual error: dose in mg, volume in L -> mg/L x 1000 = ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
