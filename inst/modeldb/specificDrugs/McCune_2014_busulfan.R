McCune_2014_busulfan <- function() {
  description <- "Two-compartment IV population PK model for busulfan in infant to adult hematopoietic cell transplant recipients, with allometric scaling on parameter-specific normal fat mass (NFM), postmenstrual-age maturation of clearance, a female effect on both volumes, a stepwise decline in clearance after 6 h and 36 h, and correlated between-subject and between-occasion variability (McCune 2014)."
  reference <- paste(
    "McCune JS, Bemer MJ, Barrett JS, Baker KS, Gamis AS, Holford NHG.",
    "Busulfan in infant to adult hematopoietic cell transplant recipients:",
    "a population pharmacokinetic model for initial and Bayesian dose",
    "personalization. Clin Cancer Res. 2014;20(3):754-763.",
    "doi:10.1158/1078-0432.CCR-13-1960."
  )
  vignette <- "McCune_2014_busulfan"
  paper_specific_parameters <- c("tm50_mat")
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Total (actual) body weight, TBW",
      units = "kg",
      type = "continuous",
      no_reference = paste(
        "A body-size input to an expression that combines two size covariates and normalises",
        "neither of them, so this covariate carries no reference of its own."
      ),
      reference_category = NULL,
      notes = paste(
        "Time-fixed. Enters the model through fat-free mass (Equation 1) and",
        "parameter-specific normal fat mass NFM = FFM + Ffat * (WT - FFM)",
        "(Equation 2). In the source, actual body weight was used as TBW",
        "where it was recorded (133 patients); for the other 1,477 patients",
        "TBW was predicted from the institution's dosing weight DWT as",
        "TBW = DWT * FDW * FFEMDW (Equation 3; FDW fixed to 1, FFEMDW = 1.08",
        "in females, Table 2) with proportional between-subject variability",
        "of 16.6% (Equation 8). That imputation step is not part of this",
        "model: supply the actual body weight, as Supplemental Table 7 does",
        "when predicting an initial dose."
      ),
      source_name = "TBW (ABW)"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      no_reference = paste(
        "A body-size input to an expression that combines two size covariates and normalises",
        "neither of them, so this covariate carries no reference of its own."
      ),
      reference_category = NULL,
      notes = "Time-fixed. Converted to metres inside the model for the Janmahasatian fat-free-mass equation (Equation 1), which takes HT in m.",
      source_name = "HT"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Selects the sex-specific WHSmax / WHS50 constants of Equation 1 and applies FFEMV = 1.07 to both V1 and V2 in females (Table 2; Results 'Female sex was associated with a 7% higher volume of distribution (central and peripheral volume)'). No sex effect on clearance.",
      source_name = "SEX"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Drives the sigmoid maturation of clearance (Equation 5; TM50 in weeks). The source had no gestational ages and computed PMA = postnatal age + 40 weeks for every patient (Methods after Equation 5; Results 'Patient characteristics'). Declared in weeks, the scale of the source equation.",
      source_name = "PMA"
    ),
    OCC = list(
      description = "Occasion index for between-occasion variability (1, 2 or 3)",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Selects one of three per-occasion eta blocks on CL, V1, Q and V2",
        "(Equation 7, P_ij = P_pop * exp(eta_i + kappa_j)). McCune 2014 does",
        "not say how an occasion was delimited; up to three steady-state",
        "concentration (Css) estimates were made per patient (Table 1), one",
        "per monitored dose, so an occasion is taken here to be one",
        "pharmacokinetically monitored dose. OCC = 0 (or any value outside",
        "1-3) carries no between-occasion variability."
      ),
      source_name = "occasion (j)"
    )
  )

  covariatesDataExcluded <- list(
    DIS_MALIGNANT = list(
      description = "Primary diagnosis malignant (1) vs non-malignant (0)",
      units = "(binary)",
      type = "binary",
      notes = "Tested on clearance and volume; no difference (Results 'There was no difference in clearance or volume of distribution in patients who had malignancy as their primary diagnosis (N=778) compared with patients with non-malignant diseases (N=632)')."
    )
  )

  compartmentData <- list(
    central = list(analyte = "busulfan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "busulfan", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 1610,
    n_studies = 1,
    n_centers = 51,
    age_range = "0.1-65.8 years",
    age_mean = "9.8 years (SD 13.0)",
    weight_range = "dosing weight under 10 kg to over 120 kg (Supplemental Table 2)",
    weight_mean = "dosing weight 30.2 kg (SD 24.1)",
    sex_female_pct = 42.8,
    disease_state = "Hematopoietic cell transplant recipients receiving IV busulfan conditioning with therapeutic drug monitoring; 978 (61%) malignant, 632 (39%) non-malignant primary diagnosis",
    dose_range = "IV busulfan infusions with physician-chosen initial doses and dosing frequency (Q6h 88%, Q8h 1%, Q12h 1%, Q24h 11%), personalized by TDM",
    regions = "United States and Canada (51 institutions using the Fred Hutchinson / Seattle Cancer Care Alliance busulfan pharmacokinetics laboratory)",
    notes = "McCune 2014 Table 1 and Supplemental Tables 2-3. 12,380 concentrations, 1999-2011. 92% of patients were younger than 20 years; 701 (43%) were 4 years or younger and 466 younger than 2 years. Actual body weight was available for 133 patients (108 adults, 25 children) treated on Seattle-based protocols; only the institution's dosing weight was available for the rest. Sex not reported for 17 patients."
  )

  ini({
    # Structural parameters, as printed in Table 2: CL and Q per 62 kg of the
    # clearance NFM, V1 and V2 per 59 kg of the volume NFM (Table 2 units and
    # footnote 'The NFM of 62 kg for CL and 59 kg for V correspond to
    # allometrically scaled total body weights of 70 kg'), for a male, mature,
    # in the first 6 h after the first dose.
    lcl <- log(11.4)
    label("Clearance at 62 kg clearance-NFM, mature, 0-6 h after the first dose (L/h)") # Table 2 CL = 11.4 L/h/62kg NFM CL (RSE 1.1%)
    lvc <- log(13.9)
    label("Central volume of distribution at 59 kg volume-NFM, male (L)") # Table 2 V1 = 13.9 L/59kg NFM V (RSE 6.6%)
    lq <- log(135.2)
    label("Intercompartmental clearance at 62 kg clearance-NFM (L/h)") # Table 2 Q = 135.2 L/h/62kg NFM CL (RSE 7.2%)
    lvp <- log(29.9)
    label("Peripheral volume of distribution at 59 kg volume-NFM, male (L)") # Table 2 V2 = 29.9 L/59kg NFM V (RSE 3.0%)

    # Fat fractions defining the parameter-specific NFM (Equation 2). Estimated
    # in the 133-patient actual-weight cohort, then fixed for the full-cohort
    # fit (Methods 'Group parameter model'; Table 2 footnote b).
    ffat_cl <- fixed(0.509)
    label("Fraction of fat mass contributing to NFM for CL and Q (unitless)") # Table 2 FFATCL = 0.509 (RSE 42.8%)
    ffat_vc <- fixed(0.203)
    label("Fraction of fat mass contributing to NFM for V1 and V2 (unitless)") # Table 2 FFATV = 0.203 (RSE 51.6%)

    # Sigmoid maturation of clearance on postmenstrual age (Equation 5).
    tm50_mat <- 45.7
    label("Postmenstrual age at 50% of adult clearance (week)") # Table 2 TM50CL = 45.7 (RSE 4.3%); Results '50% of adult values at 46 weeks PMA'
    hill_mat <- 2.3
    label("Hill coefficient of the clearance maturation function (unitless)") # Table 2 HILLCL = 2.3 (RSE 9.7%)

    # Female effect on total volume, applied to V1 and V2.
    cov_sexf_vc_vp <- 1.07
    label("Multiplicative factor on V1 and V2 in females (unitless)") # Table 2 FFEMV = 1.07 (RSE 1.2%)

    # Stepwise decline in clearance over the course: relative to the 0-6 h
    # clearance, CL is FT1_CL between 6 and 36 h and FT2_CL from 36 h onward
    # (Results 'Compared to the clearance from 0-6 h, the clearance from
    # 6-36h was 6.8% lower and from 36h-83h was 8.1% lower').
    ltclchange <- fixed(log(6))
    label("Time after the first dose at which clearance takes its first step down (h)") # Table 2 FT1_CL row label 'Fraction of 0-6 h clearance >6 and <36 h'; a period boundary, not estimated
    ltclchange2 <- fixed(log(36))
    label("Time after the first dose at which clearance takes its second step down (h)") # Table 2 FT2_CL row label 'Fraction of 0-6 h clearance >=36 h'; a period boundary, not estimated
    cov_time_cl <- 0.932
    label("Clearance after 6 h and before 36 h as a fraction of the 0-6 h clearance (unitless)") # Table 2 FT1_CL = 0.932 (RSE 1.2%)
    cov_time2_cl <- 0.919
    label("Clearance from 36 h onward as a fraction of the 0-6 h clearance (unitless)") # Table 2 FT2_CL = 0.919 (RSE 1.4%)

    # Between-subject variability. Table 2 footnote: 'Random effects are
    # expressed as the square root of the estimated variance', so
    # omega^2 = value^2. Correlations from Supplemental Table 5; this block is
    # positive definite as printed (smallest eigenvalue of the correlation
    # matrix 0.035). Order CL, V1, Q, V2; covariance = r * sd_i * sd_j.
    etalcl + etalvc + etalq + etalvp ~ c(
      0.046225,
      0.0148092, 0.1681,
      0.0695787, 0.0914808, 0.850084,
      0.0125388, -0.0143664, 0.0862992, 0.0144
    ) # Table 2 BSV CL 0.215, V1 0.410, Q 0.922, V2 0.120; Supplemental Table 5 BSV r: CL-V1 0.168, CL-Q 0.351, CL-V2 0.486, V1-Q 0.242, V1-V2 -0.292, Q-V2 0.780

    # Between-occasion variability, one block per occasion (Equation 7 kappa_j),
    # occasions 2 and 3 sharing occasion 1's matrix. Variances from Table 2
    # (BOV CL 0.113, V1 0.244, Q 0.577, V2 0.212; omega^2 = value^2).
    # The six BOV correlations of Supplemental Table 5 (CL-V1 -0.414,
    # CL-Q 0.739, CL-V2 -0.565, V1-Q 0.665, V1-V2 -0.891, Q-V2 0.841) are
    # bootstrap medians taken element by element and do not form a valid
    # correlation matrix (smallest eigenvalue -1.08). The off-diagonals below
    # come from the nearest positive-definite correlation matrix
    # (Matrix::nearPD, corr = TRUE, keepDiag = TRUE, posd.tol = 0.01), whose
    # correlations are CL-V1 -0.1206, CL-Q 0.4120, CL-V2 -0.2272, V1-Q 0.2823,
    # V1-V2 -0.4940, Q-V2 0.4005: every sign is kept, but each value moves by
    # 0.29-0.44. The variances are exactly as published. The vignette
    # re-derives the repair and asserts it.
    etaiov_lcl_1 + etaiov_lvc_1 + etaiov_lq_1 + etaiov_lvp_1 ~ c(
      0.012769,
      -0.00332382, 0.059536,
      0.0268639, 0.0397454, 0.332929,
      -0.00544351, -0.0255552, 0.0489909, 0.044944
    ) # Table 2 BOV; Supplemental Table 5 BOV correlations after nearest positive-definite repair
    etaiov_lcl_2 + etaiov_lvc_2 + etaiov_lq_2 + etaiov_lvp_2 ~ fixed(c(
      0.012769,
      -0.00332382, 0.059536,
      0.0268639, 0.0397454, 0.332929,
      -0.00544351, -0.0255552, 0.0489909, 0.044944
    )) # same matrix as occasion 1
    etaiov_lcl_3 + etaiov_lvc_3 + etaiov_lq_3 + etaiov_lvp_3 ~ fixed(c(
      0.012769,
      -0.00332382, 0.059536,
      0.0268639, 0.0397454, 0.332929,
      -0.00544351, -0.0255552, 0.0489909, 0.044944
    )) # same matrix as occasion 1

    # Residual error: SD = sqrt((C * RUVPROP)^2 + RUVADD^2) (Equation 9), the
    # combined2 form. The between-subject variability on the residual SD
    # (eta_PPV_RUV, Equation 9) was estimated but its value is not reported,
    # so it is omitted.
    propSd <- 0.0387
    label("Proportional residual error (fraction)") # Table 2 RUVPROP = 0.0387 (RSE 12.8%)
    addSd <- 26.2
    label("Additive residual error (ng/mL)") # Table 2 RUVADD = 26.2 ng/mL (RSE 13.7%)
  })

  model({
    # Fat-free mass (Equation 1, Janmahasatian 2005) with HT in metres.
    # WHSmax = 42.92 / 37.99 kg/m^2 and WHS50 = 30.93 / 35.98 kg/m^2 for
    # males / females (Methods after Equation 1).
    ht_m <- HT / 100
    whsmax <- 42.92 * (1 - SEXF) + 37.99 * SEXF
    whs50 <- 30.93 * (1 - SEXF) + 35.98 * SEXF
    ffm <- whsmax * ht_m^2 * WT / (whs50 * ht_m^2 + WT)

    # Parameter-specific normal fat mass (Equation 2). Q shares the clearance
    # NFM (Table 2 units 'L/h/62kg NFM CL'); V2 shares the volume NFM.
    nfm_cl <- ffm + ffat_cl * (WT - ffm)
    nfm_v <- ffm + ffat_vc * (WT - ffm)

    # Allometric size (Equation 4), theory-based exponents fixed to 3/4 for CL
    # and Q and 1 for V1 and V2 (Methods before Equation 4), referenced to the
    # Table 2 NFMs of 62 kg (CL, Q) and 59 kg (V1, V2).
    size_cl <- (nfm_cl / 62)^0.75
    size_v <- nfm_v / 59

    # Maturation of clearance on postmenstrual age in weeks (Equation 5).
    fmat <- 1 / (1 + (PAGE / tm50_mat)^(-hill_mat))

    # Female factor on both volumes.
    fsex_v <- cov_sexf_vc_vp^SEXF

    # Clearance period after the first dose; t must be time since the start of
    # the first infusion.
    tclchange <- exp(ltclchange)
    tclchange2 <- exp(ltclchange2)
    clStep1 <- (t >= tclchange) * (t < tclchange2)
    clStep2 <- (t >= tclchange2)
    ftime_cl <- 1 + clStep1 * (cov_time_cl - 1) + clStep2 * (cov_time2_cl - 1)

    # Between-occasion random effects.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_cl <- oc1 * etaiov_lcl_1 + oc2 * etaiov_lcl_2 + oc3 * etaiov_lcl_3
    iov_vc <- oc1 * etaiov_lvc_1 + oc2 * etaiov_lvc_2 + oc3 * etaiov_lvc_3
    iov_q <- oc1 * etaiov_lq_1 + oc2 * etaiov_lq_2 + oc3 * etaiov_lq_3
    iov_vp <- oc1 * etaiov_lvp_1 + oc2 * etaiov_lvp_2 + oc3 * etaiov_lvp_3

    # Individual parameters (Equations 6 and 7). Maturation acts on CL only;
    # sex acts on V1 and V2 only.
    cl <- exp(lcl + etalcl + iov_cl) * size_cl * fmat * ftime_cl
    vc <- exp(lvc + etalvc + iov_vc) * size_v * fsex_v
    q <- exp(lq + etalq + iov_q) * size_cl
    vp <- exp(lvp + etalvp + iov_vp) * size_v * fsex_v

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/L -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
