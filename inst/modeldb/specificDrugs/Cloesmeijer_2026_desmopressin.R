Cloesmeijer_2026_desmopressin <- function() {
  description <- "One-compartment apparent population PK model of endogenous factor VIII coagulant activity (FVIII:C) released by desmopressin (DDAVP) in people with nonsevere haemophilia A (Cloesmeijer 2026; RISE cohort). The DDAVP-triggered FVIII release is a unit-dose first-order input whose relative amount (F) depends on body weight, route (IV reference, SC, intranasal) and ten F8 missense variants; the measured pre-DDAVP FVIII:C is added as a fixed baseline."
  reference <- paste(
    "Cloesmeijer ME, del Castillo J, Janssen A, Loomans J, van Hest RM,",
    "Cnossen MH, Meijer AB, Mathot RAA, Fijnvandraat K; SYMPHONY consortium;",
    "RISE consortium. The effect of F8 missense variants on desmopressin",
    "response in people with nonsevere hemophilia A investigated using machine",
    "learning. Res Pract Thromb Haemost. 2026:106823.",
    "doi:10.1016/j.rpth.2026.106823.",
    sep = " "
  )
  vignette <- "Cloesmeijer_2026_desmopressin"
  units <- list(
    time = "h",
    dosing = "unit (DDAVP-triggered FVIII release; arbitrary, dose fixed to 1)",
    concentration = "IU/mL"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling with reference 70 kg: exponent 0.75 (fixed) on CL/F, 1 (fixed) on V/F, and an estimated exponent 1.23 on the relative amount of FVIII released (F) (Cloesmeijer 2026 Eqs. 2-4, Table 3).",
      source_name = "Bodyweight"
    ),
    FVIIIRECENT = list(
      description = "FVIII:C measured before the desmopressin administration (pre-DDAVP, time 0), used as the fixed endogenous baseline added to the model prediction.",
      units = "IU/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Additive offset in the observation equation, Cc = FVIIIRECENT + central / vc; the source fixed the baseline to the level measured before DDAVP rather than estimating it (Methods 'PK modeling and ML'; Results 'PK analysis'). Study median 0.16 IU/mL (IQR 0.10-0.25, Table 1); the paper's typical-patient simulations use 0.16 IU/mL or the observed median of the variant group.",
      source_name = "FVIII baseline (T0)"
    ),
    ROUTE_SC = list(
      description = "Subcutaneous desmopressin administration indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intravenous or intranasal administration; intravenous is the structural reference with F = 100% when ROUTE_SC = ROUTE_INTRANASAL = 0)",
      notes = "F multiplied by 0.882 (Table 3 '88.2% vs intravenous'); SC doses use the pooled extravascular ka. 35% of the cohort (510 / 1441, Table 1).",
      source_name = "subcutaneous"
    ),
    ROUTE_INTRANASAL = list(
      description = "Intranasal desmopressin administration indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intravenous or subcutaneous administration; intravenous is the structural reference when ROUTE_SC = ROUTE_INTRANASAL = 0)",
      notes = "F multiplied by 0.734 (Table 3 '73.4% vs intravenous'); intranasal doses use the pooled extravascular ka. 3% of the cohort (40 / 1441, Table 1).",
      source_name = "intranasal"
    ),
    SNP_F8_T74M = list(
      description = "F8 p.Thr74Met missense variant (HGVS numbering) indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any other or unknown F8 variant: the paper's reference population)",
      notes = "F multiplied by 2.96 (Table 3 '296%'); n = 5.",
      source_name = "Thr74Met"
    ),
    SNP_F8_E132D = list(
      description = "F8 p.Glu132Asp missense variant (HGVS numbering) indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any other or unknown F8 variant: the paper's reference population)",
      notes = "F multiplied by 2.31 (Table 3 '231%'); n = 6. Eq. 4 prints 'Glu131Asp', a typo for Glu132Asp (Tables 2-3, Supplementary Table S1).",
      source_name = "Glu132Asp"
    ),
    SNP_F8_P149R = list(
      description = "F8 p.Pro149Arg missense variant (HGVS numbering) indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any other or unknown F8 variant: the paper's reference population)",
      notes = "F multiplied by 0.560 (Table 3 '56.0%'); n = 13.",
      source_name = "Pro149Arg"
    ),
    SNP_F8_Y450N = list(
      description = "F8 p.Tyr450Asn missense variant (HGVS numbering) indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any other or unknown F8 variant: the paper's reference population)",
      notes = "F multiplied by 0.242 (Table 3 '24.2%'); n = 4.",
      source_name = "Tyr450Asn"
    ),
    SNP_F8_G477V = list(
      description = "F8 p.Gly477Val missense variant (HGVS numbering) indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any other or unknown F8 variant: the paper's reference population)",
      notes = "F multiplied by 0.251 (Table 3 '25.1%'); n = 4.",
      source_name = "Gly477Val"
    ),
    SNP_F8_R550H = list(
      description = "F8 p.Arg550His missense variant (HGVS numbering) indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any other or unknown F8 variant: the paper's reference population)",
      notes = "F multiplied by 2.52 (Table 3 '252%'); n = 11. Distinct from p.Arg550Cys, which is in the reference population.",
      source_name = "Arg550His"
    ),
    SNP_F8_N637S = list(
      description = "F8 p.Asn637Ser missense variant (HGVS numbering) indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any other or unknown F8 variant: the paper's reference population)",
      notes = "F multiplied by 1.99 (Table 3 '199%'); n = 113, the most frequent retained variant. Eq. 4 prints 'Asn637Set', a typo.",
      source_name = "Asn637Ser"
    ),
    SNP_F8_R717L = list(
      description = "F8 p.Arg717Leu missense variant (HGVS numbering) indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any other or unknown F8 variant: the paper's reference population)",
      notes = "F multiplied by 3.36 (Table 3 '336%'); n = 3, which the paper calls a preliminary estimate. Distinct from p.Arg717Trp, which is in the reference population.",
      source_name = "Arg717Leu"
    ),
    SNP_F8_S2030N = list(
      description = "F8 p.Ser2030Asn missense variant (HGVS numbering) indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any other or unknown F8 variant: the paper's reference population)",
      notes = "F multiplied by 2.65 (Table 3 '265%'); n = 7.",
      source_name = "Ser2030Asn"
    ),
    SNP_F8_F2146S = list(
      description = "F8 p.Phe2146Ser missense variant (HGVS numbering) indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any other or unknown F8 variant: the paper's reference population)",
      notes = "F multiplied by 2.19 (Table 3 '219%'); n = 5, which the paper calls a preliminary estimate.",
      source_name = "Phe2146Ser"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Evaluated in the covariate analysis (Methods 'PK modeling and ML') but not retained in the final model."
    ),
    VWF = list(
      description = "von Willebrand factor antigen (VWF:Ag) and activity (VWF:Act) before DDAVP, and VWF:Act after DDAVP",
      units = "IU/mL",
      type = "continuous",
      notes = "Evaluated in the covariate analysis but not retained; the Discussion reports no significant additional effect of increased VWF on F."
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "factor VIII (DDAVP-releasable store)",
      units = "unit (arbitrary)",
      specimen = "not applicable",
      verified = TRUE
    ),
    central = list(analyte = "factor VIII", units = "unit (arbitrary)", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 1441L,
    n_observations = 4086L,
    n_studies = 1L,
    n_centres = 24L,
    age_range = "0.08-87 years",
    age_median = "24 years (IQR 11-42)",
    weight_range = "4-143 kg",
    weight_median = "72 kg (IQR 41-82)",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = "Nonsevere haemophilia A: mild 1351 (94%), moderate 90 (6%); patients with an inhibitor or other haemostatic medication within 72 h excluded. Pre-DDAVP FVIII:C median 0.16 IU/mL (IQR 0.10-0.25).",
    dose_range = "Desmopressin 0.3 ug/kg IV (891 patients, 62%) or SC (510, 35%); 150-300 ug intranasal (40, 3%).",
    regions = "Europe, Canada and Australia (9 countries; RISE cohort).",
    genotype = "55 F8 variants evaluated (Supplementary Table S1); 10 missense variants retained, all others and unknown variants form the reference population.",
    notes = "Sex distribution not reported (haemophilia A is X-linked, so the cohort is predominantly male). FVIII:C by one-stage clotting assay, sampled before and at least 1 h after DDAVP, in some patients also at 4 and 24 h (Methods 'Data collection')."
  )

  ini({
    # Absorption (FVIII release) rate constants. The structural model estimated
    # them; they were then fixed and the SC and intranasal values pooled.
    lkrel_iv <- fixed(log(53.1)); label("First-order FVIII release rate after IV DDAVP (1/h)") # Table 3 'Intravenous Ka' = 53.1 FIX
    lkrel_extravascular <- fixed(log(2.89)); label("First-order FVIII release rate after SC or intranasal DDAVP (1/h)") # Table 3 'Subcutaneous and intranasal Ka', final model = 2.89 FIX

    lcl <- log(0.299); label("Apparent clearance CL/F at 70 kg (L/h)") # Table 3 'CL/F (L/h/70 kg)' final = 0.299 (RSE 6%)
    lvc <- log(2.48); label("Apparent volume V/F at 70 kg (L)") # Table 3 'V/F (L/70 kg)' final = 2.48 (RSE 3%)
    lfdepot <- fixed(log(1)); label("Relative amount of FVIII released after IV DDAVP, reference population, 70 kg (fraction)") # Table 3 'Intravenous relative amount ... (F), %' = 100 FIX; Eq. 4 theta_FVIIIr

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Eq. 2; Supplementary Methods Eq. 1 'fixed at 0.75 for CL'
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V/F (unitless)") # Eq. 3; Supplementary Methods Eq. 1 'fixed at ... 1 for V'
    cov_wt_fdepot <- 1.23; label("Power exponent of body weight on F (unitless)") # Table 3 'Exponent body weight' = 1.23 (RSE 3%); Eq. 4

    # Route effects on F, as fractional change vs IV (Eq. 4; Table 3 % vs IV).
    cov_route_sc_fdepot <- -0.118; label("Fractional change in F for SC vs IV DDAVP (fraction)") # Eq. 4 '-0.118 subcutaneous'; Table 3 'Subcutaneous' = 88.2% (RSE 45%)
    cov_route_intranasal_fdepot <- -0.266; label("Fractional change in F for intranasal vs IV DDAVP (fraction)") # Eq. 4 '-0.266 intranasal'; Table 3 'Intranasal' = 73.4% (RSE 42%)

    # F8 missense-variant effects on F, as fractional change vs the reference
    # population (Eq. 4; Table 3 % vs reference population).
    cov_snp_f8_p149r_fdepot <- -0.440; label("Fractional change in F for F8 p.Pro149Arg (fraction)") # Eq. 4 '-0.440 Pro149Arg'; Table 3 'Pro149Arg' = 56.0% (RSE 27%)
    cov_snp_f8_g477v_fdepot <- -0.749; label("Fractional change in F for F8 p.Gly477Val (fraction)") # Eq. 4 '-0.749 Gly477Val'; Table 3 'Gly477Val' = 25.1% (RSE 4%)
    cov_snp_f8_y450n_fdepot <- -0.758; label("Fractional change in F for F8 p.Tyr450Asn (fraction)") # Eq. 4 '-0.758 Tyr450Asn'; Table 3 'Tyr450Asn' = 24.2% (RSE 5%)
    cov_snp_f8_r717l_fdepot <- 2.36; label("Fractional change in F for F8 p.Arg717Leu (fraction)") # Eq. 4 '2.36 Arg717Leu'; Table 3 'Arg717Leu' = 336% (RSE 30%)
    cov_snp_f8_t74m_fdepot <- 1.96; label("Fractional change in F for F8 p.Thr74Met (fraction)") # Eq. 4 '1.96 Thr74Met'; Table 3 'Thr74Met' = 296% (RSE 17%)
    cov_snp_f8_s2030n_fdepot <- 1.65; label("Fractional change in F for F8 p.Ser2030Asn (fraction)") # Eq. 4 '1.65 Ser2030Asn'; Table 3 'Ser2030Asn' = 265% (RSE 20%)
    cov_snp_f8_r550h_fdepot <- 1.52; label("Fractional change in F for F8 p.Arg550His (fraction)") # Eq. 4 '1.52 Arg550His'; Table 3 'Arg550His' = 252% (RSE 20%)
    cov_snp_f8_e132d_fdepot <- 1.31; label("Fractional change in F for F8 p.Glu132Asp (fraction)") # Eq. 4 '1.31 Glu131Asp' (typo); Table 3 'Glu132Asp' = 231% (RSE 23%)
    cov_snp_f8_f2146s_fdepot <- 1.19; label("Fractional change in F for F8 p.Phe2146Ser (fraction)") # Eq. 4 '1.19 Phe2146Ser'; Table 3 'Phe2146Ser' = 219% (RSE 43%)
    cov_snp_f8_n637s_fdepot <- 0.990; label("Fractional change in F for F8 p.Asn637Ser (fraction)") # Eq. 4 '0.990 Asn637Set' (typo); Table 3 'Asn637Ser' = 199% (RSE 10%)

    # IIV on F only. Table 3 reports CV% = sqrt(exp(omega^2) - 1) * 100, so
    # omega^2 = log(1 + 0.781^2).
    etalfdepot ~ 0.476218 # Table 3 'Interindividual variability ... (F)' final = 78.1% CV

    propSd <- 0.145; label("Proportional residual error (fraction)") # Table 3 'Proportional error (%)' final = 14.5
  })
  model({
    # Pooled extravascular route indicator (SC or intranasal); IV when both are 0.
    extravascular <- ROUTE_SC + ROUTE_INTRANASAL
    ka <- exp(lkrel_iv) * (1 - extravascular) + exp(lkrel_extravascular) * extravascular

    cl <- exp(lcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    kel <- cl / vc

    # Eq. 4: relative amount of FVIII released. For binary indicators the
    # printed (1 + theta)^IND form equals 1 + theta * IND.
    fdepot <- exp(lfdepot + etalfdepot) *
      (WT / 70)^cov_wt_fdepot *
      (1 + cov_route_sc_fdepot * ROUTE_SC) *
      (1 + cov_route_intranasal_fdepot * ROUTE_INTRANASAL) *
      (1 + cov_snp_f8_p149r_fdepot * SNP_F8_P149R) *
      (1 + cov_snp_f8_g477v_fdepot * SNP_F8_G477V) *
      (1 + cov_snp_f8_y450n_fdepot * SNP_F8_Y450N) *
      (1 + cov_snp_f8_r717l_fdepot * SNP_F8_R717L) *
      (1 + cov_snp_f8_t74m_fdepot * SNP_F8_T74M) *
      (1 + cov_snp_f8_s2030n_fdepot * SNP_F8_S2030N) *
      (1 + cov_snp_f8_r550h_fdepot * SNP_F8_R550H) *
      (1 + cov_snp_f8_e132d_fdepot * SNP_F8_E132D) *
      (1 + cov_snp_f8_f2146s_fdepot * SNP_F8_F2146S) *
      (1 + cov_snp_f8_n637s_fdepot * SNP_F8_N637S)

    # DDAVP is a unit dose (amt = 1) into the depot for every route.
    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central
    f(depot) <- fdepot

    # Observed FVIII:C = measured pre-DDAVP baseline + DDAVP-released FVIII.
    Cc <- FVIIIRECENT + central / vc
    Cc ~ prop(propSd)
  })
}
