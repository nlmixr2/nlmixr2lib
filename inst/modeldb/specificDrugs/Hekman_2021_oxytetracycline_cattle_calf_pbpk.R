Hekman_2021_oxytetracycline_cattle_calf_pbpk <- function() {
  description <- paste(
    "Veterinary (cattle). PBPK (whole-body, flow-limited, Multisim) for",
    "oxytetracycline (OTC) in young beef steer calves (100-200 kg body weight,",
    "simulated at 100 kg / 12 weeks old; Hekman et al. 2021, Front Vet Sci).",
    "Venous blood, arterial blood, kidney, muscle, liver, fat, bone-forming",
    "tissue and a lumped rest-of-body compartment are perfused in parallel.",
    "The bone-forming tissue compartment (P = 400) reproduces the prolonged",
    "terminal plasma half-life (~95 h). Intramuscular and subcutaneous doses",
    "enter `depot` and are absorbed first-order into `muscle`; intravenous",
    "doses enter `venous`. Elimination is purely renal (hepatic clearance",
    "Kel2 = 0), driven by arterial blood concentration with a body-weight-",
    "dependent per-kg renal clearance Kel1 = 1.188 * WT^-0.47 L/h/kg derived",
    "from bovine glomerular filtration rate. Fixed between-animal variability",
    "reproduces the authors' Monte Carlo parameter distributions (clamped at",
    "2.5th/97.5th percentiles); propSd is a placeholder. Companion model for",
    "older steers (>200 kg BW): Hekman_2021_oxytetracycline_cattle_steer_pbpk."
  )
  reference <- paste(
    "Hekman P, Schefferlie J, Gehring R. Modelling Shows the Negative Impact",
    "of Age Dependent Pharmacokinetics on the Efficacy of Oxytetracycline in",
    "Young Steers. Front Vet Sci. 2021;8:821005. doi:10.3389/fvets.2021.821005.",
    "Companion >200 kg steer parameterisation:",
    "modellib('Hekman_2021_oxytetracycline_cattle_steer_pbpk').",
    sep = " "
  )
  vignette <- "Hekman_2021_oxytetracycline_pbpk"

  # Time in h, doses in mg (dose_mg_kg * WT), concentrations in mg/L (ug/mL).
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  # Intramuscular / subcutaneous -> depot (absorbs into muscle); IV -> venous.
  dosing <- c("depot", "venous")

  compartmentData <- list(
    depot = list(analyte = "oxytetracycline", units = "mg", specimen = "administration site", verified = TRUE),
    kidney = list(analyte = "oxytetracycline", units = "mg", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "oxytetracycline", units = "mg", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "oxytetracycline", units = "mg", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "oxytetracycline", units = "mg", specimen = "tissue", verified = TRUE),
    bone = list(analyte = "oxytetracycline", units = "mg", specimen = "tissue", verified = TRUE),
    other = list(analyte = "oxytetracycline", units = "mg", specimen = "tissue", verified = TRUE),
    venous = list(analyte = "oxytetracycline", units = "mg", specimen = "whole blood", verified = TRUE),
    arterial = list(analyte = "oxytetracycline", units = "mg", specimen = "whole blood", verified = TRUE),
    urine = list(analyte = "oxytetracycline", units = "mg", specimen = "urine", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales total cardiac output (Q_co = qc * WT), every compartment",
        "volume (V_i = fvol_i * WT, assuming tissue density 1 kg/L), and the",
        "body-weight-dependent renal clearance Kel1 = 1.188 * WT^-0.47 L/h/kg",
        "(total renal clearance = Kel1 * WT = 1.188 * WT^0.53 L/h). This file",
        "carries the Table 6 physiological parameter set for young steer calves",
        "weighing 100-200 kg (simulated at 100 kg / 12 weeks old in Figures",
        "5-8 and Table 7; calibrated to 106 kg calves in Meyer et al. 1978).",
        "Reference value: 100 kg."
      ),
      source_name = "BW"
    )
  )

  population <- list(
    species = "cattle (Bos taurus; beef steer calves, 100-200 kg BW)",
    n_subjects = 114L,
    n_studies = 13L,
    age_range = "calves (~12-14 weeks; 58-200 kg BW across calf datasets, simulated at 100 kg / 12 weeks)",
    weight_range = "58-580 kg across all 13 pooled literature studies (Table 1); 100-200 kg for this physiological parameter set (calibrated to 106 kg calves)",
    sex_female_pct = NA_real_,
    disease_state = "healthy beef steer calves (and dairy cows in two urinary-excretion studies used for renal clearance scaling); applied to Bovine Respiratory Disease (BRD) PK/PD target attainment",
    dose_range = "5-40 mg/kg IV, IM, or SC across literature studies (Table 1); simulated at 10 mg/kg IM q24h x 4 days and 20 mg/kg IM q48h x 2 doses",
    regions = "published cattle PK studies compiled from international literature (Table 1)",
    notes = paste(
      "Model developed, calibrated, and validated from 13 published cattle",
      "studies (17 treatment arms, 114 animals total; Hekman 2021 Table 1).",
      "Physiological parameters for 100-200 kg steer calves come from Lin et",
      "al. (2020) and Lautz (2020) and apply to common cattle breeds",
      "(Friesian, Jersey, Angus, Hereford, Holstein). Renal clearance scaling",
      "used 9 cohorts (58-580 kg, Table 3); bone flow and rest-of-body",
      "partition were calibrated to Meyer et al. (1978) 106 kg calves (40",
      "mg/kg IV and 20 mg/kg IM, n = 5 each; Table 4); Rabs was estimated",
      "across 6 IM studies (Table 5). Companion >200 kg steer model:",
      "Hekman_2021_oxytetracycline_cattle_steer_pbpk."
    )
  )

  ini({
    # ---------------------------------------------------------------
    # Physiology for 100-200 kg steer calves (Hekman 2021 Table 6, top
    # panel; Table 2). Literature physiology values are fixed(); bone-
    # forming tissue blood flow (marked ** in Table 6) was model-fitted.
    # Blood flows are encoded on the log scale so Monte Carlo draws stay
    # strictly positive (consistent with the Lin 2020 / Chou 2022 cattle
    # physiology convention; see vignette Assumptions and deviations).
    # ---------------------------------------------------------------
    lqc <- fixed(log(9.1))
    label("Cardiac output per kg body weight COtot (L/h/kg)")                                # Table 2 & Table 6 (100-200 kg) COtot = 9.1 L/h/kg (CV 30%)
    lfq_kidney <- fixed(log(0.1))
    label("Fraction of cardiac output to kidney fCO_kidney (fraction)")                      # Table 2 & Table 6 (100-200 kg) kidney fCO = 0.1 (CV 30%)
    lfq_liver <- fixed(log(0.3))
    label("Fraction of cardiac output to liver fCO_liver (fraction)")                        # Table 2 & Table 6 (100-200 kg) liver fCO = 0.3 (CV 37%)
    lfq_adipose <- fixed(log(0.068))
    label("Fraction of cardiac output to fat fCO_fat (fraction)")                            # Table 2 & Table 6 (100-200 kg) fat fCO = 0.068 (CV 24%)
    lfq_muscle <- fixed(log(0.28))
    label("Fraction of cardiac output to muscle fCO_muscle (fraction)")                      # Table 2 & Table 6 (100-200 kg) muscle fCO = 0.28 (CV 32%)
    lfq_bone <- log(0.003)
    label("Fraction of cardiac output to bone-forming tissue fCO_bone (fraction)")           # Table 4 & Table 6 (100-200 kg) bone fCO = 0.003** (model-fitted, CV 20%)
    lfq_other <- fixed(log(0.249))
    label("Fraction of cardiac output to rest of body fCO_rest (fraction)")                  # Table 6 (100-200 kg) rest of body fCO = 0.249 (= 1 - sum other fCO; CV 20%)

    # Organ volume fractions of body weight (Table 6, top panel; normal
    # distributions, clamped at +/-1.96 SD and renormalized to 1 in model()).
    fvol_blood <- fixed(0.07)
    label("Blood volume as a fraction of body weight fVol_blood (fraction)")                 # Table 2 & Table 6 (100-200 kg) blood fVol = 0.07 (CV 5%)
    fvol_kidney <- fixed(0.004)
    label("Kidney volume as a fraction of body weight fVol_kidney (fraction)")               # Table 2 & Table 6 (100-200 kg) kidney fVol = 0.004 (CV 18%)
    fvol_liver <- fixed(0.003)
    label("Liver volume as a fraction of body weight fVol_liver (fraction)")                 # Table 2 & Table 6 (100-200 kg) liver fVol = 0.003 (CV 12%)
    fvol_adipose <- fixed(0.07)
    label("Fat volume as a fraction of body weight fVol_fat (fraction)")                     # Table 2 & Table 6 (100-200 kg) fat fVol = 0.07 (CV 28%)
    fvol_muscle <- fixed(0.34)
    label("Muscle volume as a fraction of body weight fVol_muscle (fraction)")               # Table 2 & Table 6 (100-200 kg) muscle fVol = 0.34 (CV 5%)
    fvol_bone <- fixed(0.01)
    label("Bone-forming tissue volume as a fraction of body weight fVol_bone (fraction)")    # Methods & Table 6 (100-200 kg) bone fVol = 0.01 (assumed 10% of total bone; CV 20%)
    fvol_other <- fixed(0.503)
    label("Rest-of-body volume as a fraction of body weight fVol_rest (fraction)")           # Table 6 (100-200 kg) rest of body fVol = 0.503 (= 1 - sum other fVol; CV 20%)

    # ---------------------------------------------------------------
    # Drug-specific parameters (Hekman 2021 Table 2, Table 4, Table 5,
    # Table 6). Kidney, liver, fat, and muscle partition coefficients were
    # calculated from literature day-4 tissue/plasma ratios (Achenbach 2000,
    # ref 13) and held fixed; bone and rest-of-body partition coefficients
    # (marked ** in Table 6) and Rabs (marked **) were model-fitted.
    # ---------------------------------------------------------------
    lkp_kidney <- fixed(log(7))
    label("Kidney:blood partition coefficient P_kidney (unitless)")                          # Table 2 & Table 6 kidney P = 7 (from ref 13; CV 20% lognormal)
    lkp_liver <- fixed(log(3.5))
    label("Liver:blood partition coefficient P_liver (unitless)")                            # Table 2 & Table 6 liver P = 3.5 (from ref 13; CV 20% lognormal)
    lkp_adipose <- fixed(log(0.12))
    label("Fat:blood partition coefficient P_fat (unitless)")                                # Table 2 & Table 6 fat P = 0.12 (from ref 13; CV 20% lognormal)
    lkp_muscle <- fixed(log(0.56))
    label("Muscle:blood partition coefficient P_muscle (unitless)")                          # Table 2 & Table 6 muscle P = 0.56 (from ref 13; CV 20% lognormal)
    lkp_bone <- log(400)
    label("Bone-forming tissue:blood partition coefficient P_bone (unitless)")               # Table 4 & Table 6 bone P = 400** (model-fitted; CV 20% lognormal)
    lkp_other <- log(3.3)
    label("Rest-of-body:blood partition coefficient P_rest (unitless)")                      # Table 4 & Table 6 (100-200 kg) rest of body P = 3.3** (model-fitted; CV 20% lognormal)

    # Renal clearance Kel1 = 220 * 0.0054 * BW^-0.47 L/h/kg (Table 2, Table 6,
    # Eq 12). The coefficient 220 * 0.0054 = 13.2 * 0.09 = 1.188 L/h/kg comes
    # from literature bovine GFR (13.2 L/h/m^2, Murayama 2013) and BSA =
    # 0.09 * BW^0.667 (Eq 11); the exponent -0.47 = 0.667 * A - 1 was fitted
    # via Factor A = 0.795 against Table 3 renal clearance data (Figure 2).
    lcl_renal <- fixed(log(1.188))
    label("Renal clearance coefficient at 1 kg BW, 220 * 0.0054 (L/h/kg)")                   # Table 2, Table 6 & Eq 12: 220 * 0.0054 = 13.2 * 0.09 = 1.188 L/h/kg (CV 20% lognormal)
    cov_wt_cl_renal <- -0.47
    label("Body-weight power exponent on per-kg renal clearance Kel1 (unitless)")            # Table 2, Table 6 & Eq 12: 0.667 * 0.795 - 1 = -0.47 (fitted to Table 3)

    # Intramuscular / subcutaneous absorption rate constant (Table 5 & Table 6).
    lka <- log(0.17)
    label("Intramuscular and subcutaneous absorption rate constant Rabs (1/h)")              # Table 5 & Table 6: Rabs overall = 0.17** 1/h (mean of 6 IM studies, CV 30% lognormal)

    # ---------------------------------------------------------------
    # Between-animal variability for Monte Carlo simulations (Table 6, top
    # panel). All CVs are literature / assumed simulation inputs (not NLME
    # estimates), so every variance is wrapped in fixed(). Log-normal terms
    # use omega^2 = log(1 + CV^2); normal volume fractions use (mean * CV)^2.
    # Every eta is clamped at +/-1.96 SD in model() to match Hekman 2021
    # Section 2.8 (2.5th-97.5th percentile sampling bounds).
    # ---------------------------------------------------------------
    etalqc ~ fixed(0.0861777)          # Table 6 (100-200 kg) COtot CV 30%, lognormal: log(1 + 0.30^2)
    etalfq_kidney ~ fixed(0.0861777)   # Table 6 (100-200 kg) kidney fCO CV 30%, lognormal: log(1 + 0.30^2)
    etalfq_liver ~ fixed(0.1283053)    # Table 6 (100-200 kg) liver fCO CV 37%, lognormal: log(1 + 0.37^2)
    etalfq_adipose ~ fixed(0.05600219) # Table 6 (100-200 kg) fat fCO CV 24%, lognormal: log(1 + 0.24^2)
    etalfq_muscle ~ fixed(0.09748962)  # Table 6 (100-200 kg) muscle fCO CV 32%, lognormal: log(1 + 0.32^2)
    etalfq_bone ~ fixed(0.03922071)    # Table 6 (100-200 kg) bone fCO CV 20%, lognormal: log(1 + 0.20^2)
    etalfq_other ~ fixed(0.03922071)   # Table 6 (100-200 kg) rest of body fCO CV 20%, lognormal: log(1 + 0.20^2)

    etafvol_blood ~ fixed(1.225e-05)     # Table 6 (100-200 kg) blood fVol 0.07, CV 5%, normal: (0.07 * 0.05)^2
    etafvol_kidney ~ fixed(5.184e-07)    # Table 6 (100-200 kg) kidney fVol 0.004, CV 18%, normal: (0.004 * 0.18)^2
    etafvol_liver ~ fixed(1.296e-07)     # Table 6 (100-200 kg) liver fVol 0.003, CV 12%, normal: (0.003 * 0.12)^2
    etafvol_adipose ~ fixed(0.00038416)  # Table 6 (100-200 kg) fat fVol 0.07, CV 28%, normal: (0.07 * 0.28)^2
    etafvol_muscle ~ fixed(0.000289)     # Table 6 (100-200 kg) muscle fVol 0.34, CV 5%, normal: (0.34 * 0.05)^2
    etafvol_bone ~ fixed(4e-06)          # Table 6 (100-200 kg) bone fVol 0.01, CV 20%, normal: (0.01 * 0.20)^2
    etafvol_other ~ fixed(0.01012036)    # Table 6 (100-200 kg) rest of body fVol 0.503, CV 20%, normal: (0.503 * 0.20)^2

    etalkp_kidney ~ fixed(0.03922071)  # Table 6 kidney P CV 20%*, lognormal: log(1 + 0.20^2)
    etalkp_liver ~ fixed(0.03922071)   # Table 6 liver P CV 20%*, lognormal: log(1 + 0.20^2)
    etalkp_adipose ~ fixed(0.03922071) # Table 6 fat P CV 20%*, lognormal: log(1 + 0.20^2)
    etalkp_muscle ~ fixed(0.03922071)  # Table 6 muscle P CV 20%*, lognormal: log(1 + 0.20^2)
    etalkp_bone ~ fixed(0.03922071)    # Table 6 bone P CV 20%*, lognormal: log(1 + 0.20^2)
    etalkp_other ~ fixed(0.03922071)   # Table 6 rest of body P CV 20%*, lognormal: log(1 + 0.20^2)
    etalcl_renal ~ fixed(0.03922071)   # Table 6 Kel1 CV 20%*, lognormal: log(1 + 0.20^2)
    etalka ~ fixed(0.0861777)          # Table 6 Rabs CV 30%*, lognormal: log(1 + 0.30^2)

    # Residual error: Hekman 2021 calibrated a deterministic PBPK model
    # against literature mean curves and reports no residual-error model.
    # propSd is a placeholder for syntactic completeness only.
    propSd <- fixed(0.1)
    label("Proportional residual error placeholder (fraction)")                              # not reported in Hekman 2021; placeholder only
  })

  model({
    # =================================================================
    # 1. Individual blood flows (L/h). Each eta is clamped to +/-1.96 SD
    # (2.5th-97.5th percentiles, Hekman 2021 Section 2.8) and organ flow
    # fractions are renormalized to sum to 1 (at typical values they
    # already sum to 1.000).
    # =================================================================
    lqc_e <- lqc + etalqc
    qc_i <- exp(min(max(lqc_e, lqc - 0.575378), lqc + 0.575378)) * WT

    lfq_kidney_e <- lfq_kidney + etalfq_kidney
    fq_kidney_i <- exp(min(max(lfq_kidney_e, lfq_kidney - 0.575378), lfq_kidney + 0.575378))
    lfq_liver_e <- lfq_liver + etalfq_liver
    fq_liver_i <- exp(min(max(lfq_liver_e, lfq_liver - 0.702067), lfq_liver + 0.702067))
    lfq_adipose_e <- lfq_adipose + etalfq_adipose
    fq_adipose_i <- exp(min(max(lfq_adipose_e, lfq_adipose - 0.46383), lfq_adipose + 0.46383))
    lfq_muscle_e <- lfq_muscle + etalfq_muscle
    fq_muscle_i <- exp(min(max(lfq_muscle_e, lfq_muscle - 0.611977), lfq_muscle + 0.611977))
    lfq_bone_e <- lfq_bone + etalfq_bone
    fq_bone_i <- exp(min(max(lfq_bone_e, lfq_bone - 0.388163), lfq_bone + 0.388163))
    lfq_other_e <- lfq_other + etalfq_other
    fq_other_i <- exp(min(max(lfq_other_e, lfq_other - 0.388163), lfq_other + 0.388163))
    fq_sum <- fq_kidney_i + fq_liver_i + fq_adipose_i + fq_muscle_i + fq_bone_i + fq_other_i

    q_kidney <- qc_i * fq_kidney_i / fq_sum
    q_liver <- qc_i * fq_liver_i / fq_sum
    q_adipose <- qc_i * fq_adipose_i / fq_sum
    q_muscle <- qc_i * fq_muscle_i / fq_sum
    q_bone <- qc_i * fq_bone_i / fq_sum
    q_other <- qc_i - q_kidney - q_liver - q_adipose - q_muscle - q_bone

    # =================================================================
    # 2. Individual tissue volumes (L, assuming density 1 kg/L; Hekman
    # 2021 Footnote 1). Normal volume fractions are clamped at +/-1.96 SD
    # and renormalized to sum to 1. Hekman 2021 Table 6 reports total
    # blood fVol without splitting arterial vs venous blood; a standard
    # physiological 1/3 arterial, 2/3 venous split is used (AUC24h and
    # Cmax are invariant to <0.01% across 1/4 to 1/2 splits).
    # =================================================================
    fvol_blood_e <- fvol_blood + etafvol_blood
    fvol_blood_i <- min(max(fvol_blood_e, fvol_blood - 0.00686), fvol_blood + 0.00686)
    fvol_kidney_e <- fvol_kidney + etafvol_kidney
    fvol_kidney_i <- min(max(fvol_kidney_e, fvol_kidney - 0.0014112), fvol_kidney + 0.0014112)
    fvol_liver_e <- fvol_liver + etafvol_liver
    fvol_liver_i <- min(max(fvol_liver_e, fvol_liver - 0.0007056), fvol_liver + 0.0007056)
    fvol_adipose_e <- fvol_adipose + etafvol_adipose
    fvol_adipose_i <- min(max(fvol_adipose_e, fvol_adipose - 0.038416), fvol_adipose + 0.038416)
    fvol_muscle_e <- fvol_muscle + etafvol_muscle
    fvol_muscle_i <- min(max(fvol_muscle_e, fvol_muscle - 0.03332), fvol_muscle + 0.03332)
    fvol_bone_e <- fvol_bone + etafvol_bone
    fvol_bone_i <- min(max(fvol_bone_e, fvol_bone - 0.00392), fvol_bone + 0.00392)
    fvol_other_e <- fvol_other + etafvol_other
    fvol_other_i <- min(max(fvol_other_e, fvol_other - 0.197176), fvol_other + 0.197176)
    fvol_sum <- fvol_blood_i + fvol_kidney_i + fvol_liver_i + fvol_adipose_i +
      fvol_muscle_i + fvol_bone_i + fvol_other_i

    v_blood <- WT * fvol_blood_i / fvol_sum
    v_arterial <- (1 / 3) * v_blood
    v_venous <- (2 / 3) * v_blood
    v_kidney <- WT * fvol_kidney_i / fvol_sum
    v_liver <- WT * fvol_liver_i / fvol_sum
    v_adipose <- WT * fvol_adipose_i / fvol_sum
    v_muscle <- WT * fvol_muscle_i / fvol_sum
    v_bone <- WT * fvol_bone_i / fvol_sum
    v_other <- WT - v_blood - v_kidney - v_liver - v_adipose - v_muscle - v_bone

    # =================================================================
    # 3. Individual partition coefficients, renal clearance, absorption
    # =================================================================
    lkp_kidney_e <- lkp_kidney + etalkp_kidney
    kp_kidney <- exp(min(max(lkp_kidney_e, lkp_kidney - 0.388163), lkp_kidney + 0.388163))
    lkp_liver_e <- lkp_liver + etalkp_liver
    kp_liver <- exp(min(max(lkp_liver_e, lkp_liver - 0.388163), lkp_liver + 0.388163))
    lkp_adipose_e <- lkp_adipose + etalkp_adipose
    kp_adipose <- exp(min(max(lkp_adipose_e, lkp_adipose - 0.388163), lkp_adipose + 0.388163))
    lkp_muscle_e <- lkp_muscle + etalkp_muscle
    kp_muscle <- exp(min(max(lkp_muscle_e, lkp_muscle - 0.388163), lkp_muscle + 0.388163))
    lkp_bone_e <- lkp_bone + etalkp_bone
    kp_bone <- exp(min(max(lkp_bone_e, lkp_bone - 0.388163), lkp_bone + 0.388163))
    lkp_other_e <- lkp_other + etalkp_other
    kp_other <- exp(min(max(lkp_other_e, lkp_other - 0.388163), lkp_other + 0.388163))

    # Total renal clearance (L/h): Kel1 (L/h/kg) * WT, capped at q_kidney
    # so extreme Monte Carlo draws cannot exceed renal arterial blood flow.
    lcl_renal_e <- lcl_renal + etalcl_renal
    cl_renal_raw <- exp(min(max(lcl_renal_e, lcl_renal - 0.388163), lcl_renal + 0.388163)) *
      (WT^cov_wt_cl_renal) * WT
    cl_renal <- min(cl_renal_raw, q_kidney)

    lka_e <- lka + etalka
    ka <- exp(min(max(lka_e, lka - 0.575378), lka + 0.575378))

    # =================================================================
    # 4. Compartment concentrations (mg/L = ug/mL; mg/kg at density 1)
    # =================================================================
    c_arterial <- arterial / v_arterial
    c_venous <- venous / v_venous
    c_kidney <- kidney / v_kidney
    c_liver <- liver / v_liver
    c_adipose <- adipose / v_adipose
    c_muscle <- muscle / v_muscle
    c_bone <- bone / v_bone
    c_other <- other / v_other

    # =================================================================
    # 5. ODE system (Hekman 2021 Equations 1-7; hepatic Kel2 = 0 and oral
    # M(po) omitted because no oral datasets or Rabs(po) were reported).
    # In Equation 5 the printed sum omits the / Pi divisor on tissue venous
    # outflow; corrected here to Ci / Pi for mass conservation.
    # =================================================================
    d/dt(depot) <- -ka * depot
    d/dt(kidney) <- q_kidney * (c_arterial - c_kidney / kp_kidney) - cl_renal * c_arterial
    d/dt(muscle) <- q_muscle * (c_arterial - c_muscle / kp_muscle) + ka * depot
    d/dt(liver) <- q_liver * (c_arterial - c_liver / kp_liver)
    d/dt(adipose) <- q_adipose * (c_arterial - c_adipose / kp_adipose)
    d/dt(bone) <- q_bone * (c_arterial - c_bone / kp_bone)
    d/dt(other) <- q_other * (c_arterial - c_other / kp_other)
    d/dt(venous) <-
      q_kidney * (c_kidney / kp_kidney) +
      q_muscle * (c_muscle / kp_muscle) +
      q_liver * (c_liver / kp_liver) +
      q_adipose * (c_adipose / kp_adipose) +
      q_bone * (c_bone / kp_bone) +
      q_other * (c_other / kp_other) -
      qc_i * c_venous
    d/dt(arterial) <- qc_i * c_venous - qc_i * c_arterial
    d/dt(urine) <- cl_renal * c_arterial

    # =================================================================
    # 6. Observations (mg/L). Hekman 2021 does not apply a blood-to-plasma
    # ratio; venous blood concentration is the simulated plasma profile.
    # =================================================================
    Cc <- c_venous
    Ckidney <- c_kidney
    Cliver <- c_liver
    Cmuscle <- c_muscle
    Cadipose <- c_adipose
    Cbone <- c_bone

    Cc ~ prop(propSd)
  })
}
