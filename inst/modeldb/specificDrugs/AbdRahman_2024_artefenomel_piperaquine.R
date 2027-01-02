AbdRahman_2024_artefenomel_piperaquine <- function() {
  description <- paste(
    "Population PK/PD model of the antimalarial combination artefenomel (OZ439)",
    "plus piperaquine in healthy adult volunteers with induced blood-stage",
    "Plasmodium falciparum malaria (volunteer infection study; Abd-Rahman 2024).",
    "Each drug has a two-compartment PK model with first-order absorption after",
    "a lag time and linear elimination, allometrically scaled on body weight;",
    "artefenomel absorption rate and apparent clearance also decrease with the",
    "artefenomel dose per kg^0.75. No PK drug-drug interaction. Parasitaemia",
    "grows first-order and is killed by a sigmoid-Emax term for each drug; the",
    "two kill rates combine under Bliss independence with a general",
    "pharmacodynamic interaction (GPDI) in which each drug mutually lowers the",
    "other's EC50 (synergy of potency) and Emax (antagonism of efficacy).",
    "Parasitaemia is integrated from the first record of the subject",
    "(inoculation, day 0); the combination was dosed on day 8."
  )
  reference <- paste(
    "Abd-Rahman AN, Kaschek D, Kummel A, Webster R, Potter AJ, Odedra A,",
    "et al. Characterizing the pharmacological interaction of the antimalarial",
    "combination artefenomel-piperaquine in healthy volunteers with induced",
    "blood-stage Plasmodium falciparum to predict efficacy in patients with",
    "malaria. BMC Med. 2024;22:563. doi:10.1186/s12916-024-03787-0."
  )
  vignette <- "AbdRahman_2024_artefenomel_piperaquine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot_artefenomel", "depot_piperaquine")

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of every clearance (exponent 0.75, fixed) and",
        "every volume (exponent 1, fixed) of both drugs (Additional file 2,",
        "Table S6), normalised to 71.2 kg. The reference weight is not printed;",
        "71.2 kg is the median baseline weight of the 72 volunteers in the PK",
        "dataset (Additional file 5) and reproduces the published individual",
        "Q1x1 estimates (Additional file 4) to within 0.2%. Also enters the",
        "artefenomel dose-per-kg^0.75 covariate."
      ),
      source_name = "WT0"
    ),
    DOSE_ARTEFENOMEL_MG = list(
      description = "Administered single oral artefenomel dose",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject. Enters the model as the dose per metabolic",
        "body size DOSE_ARTEFENOMEL_MG / WT^0.75 (mg/kg^0.75; the source",
        "column 'AUC1', described in Table S6 as 'AUC of artefenomel in",
        "mg/kg^0.75'), normalised to 7.37 mg/kg^0.75, as a power covariate on",
        "the artefenomel absorption rate and apparent clearance. Populate it",
        "with the same nominal dose as the dose record (0 uses the source",
        "sentinel 0.1 for piperaquine monotherapy). The reference value is",
        "not printed; 7.37 is the median of the source 'AUC1' column across the",
        "72 subjects of the PK dataset (Additional file 5) and reproduces the",
        "published individual kax1 estimates (Additional file 4)."
      ),
      source_name = "AUC1 (= DOSELEVEL1 / WT0^0.75)"
    )
  )

  paper_specific_parameters <- c(
    "ec50int_artefenomel",
    "ec50int_piperaquine",
    "hillint_artefenomel",
    "hillint_piperaquine",
    "int_ec50",
    "int_emax"
  )

  compartmentData <- list(
    depot_artefenomel = list(analyte = "artefenomel", units = "mg", specimen = "administration site", verified = TRUE),
    central_artefenomel = list(analyte = "artefenomel", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_artefenomel = list(analyte = "artefenomel", units = "mg", specimen = "tissue", verified = TRUE),
    depot_piperaquine = list(analyte = "piperaquine", units = "mg", specimen = "administration site", verified = TRUE),
    central_piperaquine = list(analyte = "piperaquine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_piperaquine = list(analyte = "piperaquine", units = "mg", specimen = "tissue", verified = TRUE),
    parasites = list(
      analyte = "Plasmodium falciparum 3D7 blood-stage parasites (qPCR of the 18S rRNA gene, all stages)",
      units = "parasites/mL",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 72L,
    n_studies = 3L,
    age_range = "18-53 years across all 72 PK subjects (median 23, mean 24.5); combination cohort mean 25.0 years (SD 7.9)",
    weight_range = "51.1-99.8 kg across all 72 PK subjects (median 71.2, mean 71.4); combination cohort mean 72.8 kg (SD 9.7)",
    sex_female_pct = 37.5,
    race_ethnicity = c(White = 79.2, Asian = 16.7, Multiple = 4.2),
    disease_state = paste(
      "Healthy malaria-naive adults inoculated intravenously with about 2800",
      "viable P. falciparum 3D7-infected erythrocytes (induced blood-stage",
      "malaria volunteer infection study)"
    ),
    dose_range = paste(
      "Combination study: single oral artefenomel 200-800 mg plus piperaquine",
      "phosphate 320-960 mg on day 8 (seven dose groups). Monotherapy studies:",
      "artefenomel 100, 200 or 500 mg; piperaquine 480, 640 or 960 mg."
    ),
    regions = "Australia (Q-Pharm, Brisbane)",
    notes = paste(
      "PK was fitted to 72 volunteers from three volunteer infection studies",
      "(artefenomel monotherapy n = 24, piperaquine monotherapy n = 24,",
      "combination n = 24; Additional file 2 Table S2 and Additional file 5,",
      "27/72 = 37.5% female overall; 6/24 = 25.0% female in combination cohort).",
      "The single-drug Emax parameters were estimated from the monotherapy",
      "studies and fixed; parasite growth, baseline and the GPDI interaction",
      "parameters were estimated from the 24 combination participants (Monolix",
      "2018R2 / MLX2019R1 via IQRtools, SAEM), with individual PK estimates as",
      "regressors. Combination-cohort demographics and race from Table 1 (75%",
      "male, mean BMI 23.3 kg/m^2)."
    )
  )

  ini({
    # ---- Artefenomel PK: Additional file 2, Table S6 ('x1') ----------------
    lka_artefenomel <- log(0.216); label("Artefenomel absorption rate constant kax1 at the reference dose/WT^0.75 (1/h)") # Table S6: kax1 = 0.216 (RSE 4.05%)
    lcl_artefenomel <- log(68); label("Artefenomel apparent clearance CLx1 at 71.2 kg and the reference dose/WT^0.75 (L/h)") # Table S6: CLx1 = 68 (RSE 5.97%)
    lvc_artefenomel <- log(81.5); label("Artefenomel apparent central volume Vcx1 at 71.2 kg (L)") # Table S6: Vcx1 = 81.5 (RSE 12.2%)
    lq_artefenomel <- log(10.6); label("Artefenomel apparent intercompartmental clearance Q1x1 at 71.2 kg (L/h)") # Table S6: Q1x1 = 10.6 (RSE 4.32%)
    lvp_artefenomel <- log(1070); label("Artefenomel apparent peripheral volume Vp1x1 at 71.2 kg (L)") # Table S6: Vp1x1 = 1070 (RSE 7.61%)
    ltlag_artefenomel <- log(0.409); label("Artefenomel absorption lag time Tlag1 (h)") # Table S6: Tlag1 = 0.409 (RSE 2.18%)
    cov_dose_ka_artefenomel <- -0.377; label("Power exponent of artefenomel dose/WT^0.75 on kax1 (unitless)") # Table S6: beta_kax1(AUC1) = -0.377 (RSE 11.6%)
    cov_dose_cl_artefenomel <- -0.383; label("Power exponent of artefenomel dose/WT^0.75 on CLx1 (unitless)") # Table S6: beta_CLx1(AUC1) = -0.383 (RSE 16.7%)

    # ---- Piperaquine PK: Additional file 2, Table S6 ('x2') ----------------
    lka_piperaquine <- log(0.0794); label("Piperaquine absorption rate constant kax2 (1/h)") # Table S6: kax2 = 0.0794 (RSE 9.32%)
    lcl_piperaquine <- log(72.3); label("Piperaquine apparent clearance CLx2 at 71.2 kg (L/h)") # Table S6: CLx2 = 72.3 (RSE 7.28%)
    lvc_piperaquine <- log(582); label("Piperaquine apparent central volume Vcx2 at 71.2 kg (L)") # Table S6: Vcx2 = 582 (RSE 11.8%)
    lq_piperaquine <- log(334); label("Piperaquine apparent intercompartmental clearance Q1x2 at 71.2 kg (L/h)") # Table S6: Q1x2 = 334 (RSE 7.38%)
    lvp_piperaquine <- log(30800); label("Piperaquine apparent peripheral volume Vp1x2 at 71.2 kg (L)") # Table S6: Vp1x2 = 30800 (RSE 8.11%)
    ltlag_piperaquine <- log(0.39); label("Piperaquine absorption lag time Tlag2 (h)") # Table S6: Tlag2 = 0.39 (RSE 2.8%)

    # ---- Allometric exponents (both drugs): Table S6, all FIX ---------------
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent of weight on CL and Q of both drugs (unitless)") # Table S6: beta_CLx1/Q1x1/CLx2/Q1x2(WT0) = 0.75 (FIX)
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent of weight on Vc and Vp of both drugs (unitless)") # Table S6: beta_Vcx1/Vp1x1/Vcx2/Vp1x2(WT0) = 1 (FIX)

    # ---- Natural parasite growth: Additional file 2, Table S7 --------------
    lrbase <- -3.64; label("Baseline parasitaemia at the start of integration PLbase (parasites/mL)") # Table S7: PLbase (ln parasites) = -3.64 (RSE 19%)
    lkgrow <- log(0.0709); label("First-order parasite growth rate constant kgrow (1/h)") # Table S7: kgrow = 0.0709 /h (RSE 6.22%)

    # ---- Single-drug kill (monotherapy fits, FIXED in the combination fit) -
    # Table S7 estimates; Additional file 9 (MLXTRAN) <PARAMETER>: method=FIXED.
    lemax_artefenomel <- fixed(log(0.194)); label("Maximum parasite killing rate of artefenomel EMAXx1 (1/h)") # Table S7: EMAXx1 = 0.194 /h (RSE 10.3%); MLXTRAN EMAXx1_pop FIXED
    lec50_artefenomel <- fixed(log(2.89)); label("Artefenomel concentration giving half of EMAXx1, EC50x1 (ng/mL)") # Table S7: EC50x1 = 2.89 ng/mL (RSE 26.7%); MLXTRAN EC50x1_pop = 0.00289 ug/mL FIXED
    hill_artefenomel <- fixed(3.09); label("Hill coefficient of the artefenomel concentration-kill relationship hillx1 (unitless)") # Table S7: hillx1 = 3.09 (RSE 6.35%); MLXTRAN hillx1_pop FIXED
    lemax_piperaquine <- fixed(log(0.262)); label("Maximum parasite killing rate of piperaquine EMAXx2 (1/h)") # Table S7: EMAXx2 = 0.262 /h (RSE 3.82%); MLXTRAN EMAXx2_pop FIXED
    lec50_piperaquine <- fixed(log(6.26)); label("Piperaquine concentration giving half of EMAXx2, EC50x2 (ng/mL)") # Table S7: EC50x2 = 6.26 ng/mL (RSE 17.9%); MLXTRAN EC50x2_pop = 0.00626 ug/mL FIXED
    hill_piperaquine <- fixed(5.24); label("Hill coefficient of the piperaquine concentration-kill relationship hillx2 (unitless)") # Table S7: hillx2 = 5.24 (RSE 5.32%); MLXTRAN hillx2_pop FIXED

    # ---- GPDI interaction: Table S7 and Additional file 9 -------------------
    int_ec50 <- -0.117; label("Maximal fractional change of each drug's EC50 caused by the other drug, INT_EC50 / Alpha (fraction)") # Table S7: INT_EC50 = -0.117 (RSE 7.12%); MLXTRAN Alpha
    int_emax <- -0.406; label("Maximal fractional change of each drug's Emax caused by the other drug, INT_Emax / Beta (fraction)") # Table S7: INT_Emax = -0.406 (RSE 8.19%); MLXTRAN Beta
    ec50int_piperaquine <- fixed(6.26); label("Piperaquine concentration giving half of the interaction on artefenomel EC50 and Emax (ng/mL)") # Table S7: EC50_INT12,EC50 = EC50_INT12,Emax = 6.26 ng/mL (fixed); MLXTRAN EC50ax12 = EC50bx12 = 0.00626 ug/mL
    ec50int_artefenomel <- fixed(0.196); label("Artefenomel concentration giving half of the interaction on piperaquine EC50 and Emax (ng/mL)") # Table S7: EC50_INT21,EC50 = EC50_INT21,Emax = 0.196 ng/mL (fixed); MLXTRAN EC50ax21 = EC50bx21 = 0.000196 ug/mL
    hillint_piperaquine <- fixed(5.24); label("Hill coefficient of the piperaquine-mediated interaction on artefenomel (unitless)") # MLXTRAN hillax12_pop = hillbx12_pop = 5.24 FIXED (not printed in Table S7)
    hillint_artefenomel <- fixed(3.09); label("Hill coefficient of the artefenomel-mediated interaction on piperaquine (unitless)") # MLXTRAN hillax21_pop = hillbx21_pop = 3.09 FIXED (not printed in Table S7)

    # ---- IIV: Table S6 / S7 report omega as SD; variance = SD^2 -------------
    etalka_artefenomel ~ 0.00804609 # Table S6: omega(kax1) = 0.0897 (SD)
    etalcl_artefenomel + etalvc_artefenomel ~ c(0.121104, -0.03538325, 0.471969) # Table S6: omega(CLx1) = 0.348, omega(Vcx1) = 0.687 (SD); corr = -0.148
    etalq_artefenomel ~ fixed(0.0025) # Table S6: omega(Q1x1) = 0.05 (FIX, SD)
    etalvp_artefenomel ~ 0.327184 # Table S6: omega(Vp1x1) = 0.572 (SD)
    etaltlag_artefenomel ~ 0.010816 # Table S6: omega(Tlag1) = 0.104 (SD)
    etalka_piperaquine ~ 0.245025 # Table S6: omega(kax2) = 0.495 (SD)
    etalcl_piperaquine + etalvc_piperaquine ~ c(0.212521, 0.1231566, 0.214369) # Table S6: omega(CLx2) = 0.461, omega(Vcx2) = 0.463 (SD); corr = 0.577
    etalq_piperaquine ~ 0.167281 # Table S6: omega(Q1x2) = 0.409 (SD)
    etalvp_piperaquine ~ 0.255025 # Table S6: omega(Vp1x2) = 0.505 (SD)
    etaltlag_piperaquine ~ 0.020736 # Table S6: omega(Tlag2) = 0.144 (SD)
    etalrbase ~ 6.25 # Table S7: IIV PLbase = 2.5 (SD; normal, additive on the log scale)
    etalkgrow ~ 0.048841 # Table S7: IIV kgrow = 0.221 (SD; log-normal)

    # ---- Residual error ------------------------------------------------------
    propSd_artefenomel <- 0.354; label("Proportional residual error, artefenomel concentration (fraction)") # Table S6: error_PROP1 = 0.354 (RSE 2.67%)
    propSd_piperaquine <- 0.366; label("Proportional residual error, piperaquine concentration (fraction)") # Table S6: error_PROP2 = 0.366 (RSE 2.68%)
    expSd_parasites <- 1.29; label("Additive log-scale residual SD, parasitaemia (fraction)") # Table S7: 'Proportional error' = 1.29 (RSE 3.4%); MLXTRAN errorModel=constant(a) on PL (ln parasites)
  })

  model({
    # ---- Covariates ----------------------------------------------------------
    # Source column 'AUC1' = artefenomel dose / WT0^0.75 (mg/kg^0.75), with
    # sentinel 0.1 when artefenomel is not dosed (Additional file 5); IQRtools
    # centres log-transformed continuous covariates on the dataset median
    # (7.37 mg/kg^0.75 and 71.2 kg here; see covariateData notes).
    dose_wt_artefenomel <- ifelse(DOSE_ARTEFENOMEL_MG > 0, DOSE_ARTEFENOMEL_MG / WT^0.75, 0.1)

    # ---- Artefenomel PK --------------------------------------------------------
    ka_artefenomel <- exp(lka_artefenomel + etalka_artefenomel) *
      (dose_wt_artefenomel / 7.37)^cov_dose_ka_artefenomel
    cl_artefenomel <- exp(lcl_artefenomel + etalcl_artefenomel) *
      (WT / 71.2)^cov_wt_cl_q * (dose_wt_artefenomel / 7.37)^cov_dose_cl_artefenomel
    vc_artefenomel <- exp(lvc_artefenomel + etalvc_artefenomel) * (WT / 71.2)^cov_wt_vc_vp
    q_artefenomel <- exp(lq_artefenomel + etalq_artefenomel) * (WT / 71.2)^cov_wt_cl_q
    vp_artefenomel <- exp(lvp_artefenomel + etalvp_artefenomel) * (WT / 71.2)^cov_wt_vc_vp
    tlag_artefenomel <- exp(ltlag_artefenomel + etaltlag_artefenomel)

    # ---- Piperaquine PK --------------------------------------------------------
    ka_piperaquine <- exp(lka_piperaquine + etalka_piperaquine)
    cl_piperaquine <- exp(lcl_piperaquine + etalcl_piperaquine) * (WT / 71.2)^cov_wt_cl_q
    vc_piperaquine <- exp(lvc_piperaquine + etalvc_piperaquine) * (WT / 71.2)^cov_wt_vc_vp
    q_piperaquine <- exp(lq_piperaquine + etalq_piperaquine) * (WT / 71.2)^cov_wt_cl_q
    vp_piperaquine <- exp(lvp_piperaquine + etalvp_piperaquine) * (WT / 71.2)^cov_wt_vc_vp
    tlag_piperaquine <- exp(ltlag_piperaquine + etaltlag_piperaquine)

    # ---- PD parameters ---------------------------------------------------------
    rbase <- exp(lrbase + etalrbase)
    kgrow <- exp(lkgrow + etalkgrow)
    emax_artefenomel <- exp(lemax_artefenomel)
    ec50_artefenomel <- exp(lec50_artefenomel)
    emax_piperaquine <- exp(lemax_piperaquine)
    ec50_piperaquine <- exp(lec50_piperaquine)

    # ---- Micro-constants -------------------------------------------------------
    kel_artefenomel <- cl_artefenomel / vc_artefenomel
    k12_artefenomel <- q_artefenomel / vc_artefenomel
    k21_artefenomel <- q_artefenomel / vp_artefenomel
    kel_piperaquine <- cl_piperaquine / vc_piperaquine
    k12_piperaquine <- q_piperaquine / vc_piperaquine
    k21_piperaquine <- q_piperaquine / vp_piperaquine

    # ---- PK ODEs (Additional file 8, with VMAX = Q2 = 0 and Ki = 1e100, i.e.
    # two-compartment linear PK without a PK interaction) ----------------------
    d/dt(depot_artefenomel) <- -ka_artefenomel * depot_artefenomel
    d/dt(central_artefenomel) <- ka_artefenomel * depot_artefenomel -
      kel_artefenomel * central_artefenomel -
      k12_artefenomel * central_artefenomel + k21_artefenomel * peripheral1_artefenomel
    d/dt(peripheral1_artefenomel) <- k12_artefenomel * central_artefenomel -
      k21_artefenomel * peripheral1_artefenomel
    alag(depot_artefenomel) <- tlag_artefenomel

    d/dt(depot_piperaquine) <- -ka_piperaquine * depot_piperaquine
    d/dt(central_piperaquine) <- ka_piperaquine * depot_piperaquine -
      kel_piperaquine * central_piperaquine -
      k12_piperaquine * central_piperaquine + k21_piperaquine * peripheral1_piperaquine
    d/dt(peripheral1_piperaquine) <- k12_piperaquine * central_piperaquine -
      k21_piperaquine * peripheral1_piperaquine
    alag(depot_piperaquine) <- tlag_piperaquine

    # Dose in mg and volume in L give mg/L; x 1000 gives ng/mL.
    Cc_artefenomel <- 1000 * central_artefenomel / vc_artefenomel
    Cc_piperaquine <- 1000 * central_piperaquine / vc_piperaquine

    # ---- GPDI / Bliss-independence kill (Additional file 8, EQUATION) -------
    # yps = 1e-9 ug/mL in the source code (= 1e-6 ng/mL) keeps the Hill terms
    # finite at zero concentration.
    c_art <- max(Cc_artefenomel, 0) + 1e-6
    c_pip <- max(Cc_piperaquine, 0) + 1e-6
    # Piperaquine modulates artefenomel (x1) EC50 and Emax; artefenomel
    # modulates piperaquine (x2). Alpha (int_ec50) and Beta (int_emax) are
    # shared by both directions.
    f_int_pip <- c_pip^hillint_piperaquine /
      (ec50int_piperaquine^hillint_piperaquine + c_pip^hillint_piperaquine)
    f_int_art <- c_art^hillint_artefenomel /
      (ec50int_artefenomel^hillint_artefenomel + c_art^hillint_artefenomel)
    ec50_int_artefenomel <- ec50_artefenomel * (1 + int_ec50 * f_int_pip)
    ec50_int_piperaquine <- ec50_piperaquine * (1 + int_ec50 * f_int_art)
    emax_int_artefenomel <- emax_artefenomel * (1 + int_emax * f_int_pip)
    emax_int_piperaquine <- emax_piperaquine * (1 + int_emax * f_int_art)
    kkill_artefenomel <- emax_int_artefenomel * c_art^hill_artefenomel /
      (ec50_int_artefenomel^hill_artefenomel + c_art^hill_artefenomel)
    kkill_piperaquine <- emax_int_piperaquine * c_pip^hill_piperaquine /
      (ec50_int_piperaquine^hill_piperaquine + c_pip^hill_piperaquine)
    # Bliss independence on kill rates, normalised by the larger monotherapy Emax
    kkill <- kkill_artefenomel + kkill_piperaquine -
      kkill_artefenomel * kkill_piperaquine / max(emax_artefenomel, emax_piperaquine)

    # Source: ddt_PL = GR - Kkill on PL = ln(parasites/mL); written here on
    # the linear scale, which is the same ODE.
    d/dt(parasites) <- (kgrow - kkill) * parasites
    parasites(0) <- rbase

    Cc_artefenomel ~ prop(propSd_artefenomel)
    Cc_piperaquine ~ prop(propSd_piperaquine)
    parasites ~ lnorm(expSd_parasites)
  })
}
