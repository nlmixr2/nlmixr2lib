Fang_2013_methylprednisolone_qsp <- function() {
  description <- paste(
    "Preclinical (rat). QSP meta-model of methylprednisolone (MPL) effects on",
    "glucose regulation in male Wistar rats, integrating receptor/gene/protein-",
    "mediated glucocorticoid action across three target tissues. A fixed",
    "two-compartment MPL PK drives a fifth-generation glucocorticoid-receptor",
    "(GR) model (GR mRNA, free receptor, cytosolic and nuclear drug-receptor",
    "complex) run in parallel in liver, skeletal muscle and white adipose",
    "tissue; the nuclear complex (DRn) in each tissue drives downstream genes:",
    "liver cAMP and PEPCK (gluconeogenesis), skeletal-muscle IL-6R1 and IRS-1",
    "mRNA (a five-transit insulin-resistance arm), and adipose leptin mRNA,",
    "plasma leptin, food intake and free fatty acids (FFA). A plasma glucose-",
    "insulin-FFA feedback system integrates hepatic glucose output, food-derived",
    "input, IRS-1-modulated insulin sensitivity and FFA-modulated insulin",
    "secretion. About 30 ODEs; time in hours; deterministic (pooled data, no",
    "IIV or residual error). Encoded for the intravenous / infusion dosing route",
    "(Fang 2013).",
    sep = " "
  )
  reference <- paste(
    "Fang J, DuBois DC, Jusko WJ, Almon RR. Meta-modeling of methylprednisolone",
    "effects on glucose regulation in rats. PLoS One. 2013;8(11):e81679.",
    "doi:10.1371/journal.pone.0081679. PMCID: PMC3847111. Equations (1)-(24);",
    "parameters from Tables 2-6. Receptor, cAMP/PEPCK and IL6R1/IRS1 parameters",
    "were fixed by the authors from their earlier reports (Jin et al. 2003,",
    "Yao et al. 2008, Sukumaran et al. 2011, Fang et al. 2011); the current",
    "paper reprints them in Tables 3 and 5.",
    sep = " "
  )
  vignette <- "Fang_2013_methylprednisolone_glucose"

  # Two-compartment MPL PK (central, peripheral1) are canonical. Every other
  # state is a species of the published receptor/gene/protein network and
  # carries no canonical PK role, so it is declared paper-specific. Receptor
  # states are suffixed by tissue: _liv (liver), _mus (skeletal muscle),
  # _adi (white adipose tissue). The muscle insulin-resistance arm has a
  # five-compartment transit chain tc_il1 .. tc_il5 (Eq 15-16, N = 5).
  paper_specific_compartments <- c(
    "grm_liv",
    "r_liv",
    "dr_liv",
    "drn_liv",
    "grm_mus",
    "r_mus",
    "dr_mus",
    "drn_mus",
    "grm_adi",
    "r_adi",
    "dr_adi",
    "drn_adi",
    "camp",
    "tc",
    "pepckm",
    "pepck",
    "il6r1m",
    "tc_il1",
    "tc_il2",
    "tc_il3",
    "tc_il4",
    "tc_il5",
    "irs1m",
    "lepm",
    "lep",
    "fb",
    "food",
    "glucose",
    "insulin",
    "ffa"
  )

  paper_specific_parameters <- c(
    "camp0",
    "food0",
    "foodmax",
    "grm0_adi",
    "grm0_liv",
    "grm0_mus",
    "ic50c",
    "ic50rm_adi",
    "ic50rm_liv",
    "ic50rm_mus",
    "kdr_adi",
    "kdr_liv",
    "kdr_mus",
    "kdrm_adi",
    "kdrm_mus",
    "ke_il6",
    "kre_adi",
    "kre_liv",
    "kre_mus",
    "ksrm_liv",
    "kt_adipose",
    "kt_liver",
    "kt_muscle",
    "pow_pepckm",
    "pepck0",
    "pepckm0",
    "r0_adi",
    "r0_liv",
    "r0_mus",
    "rf_adi",
    "rf_liv",
    "rf_mus",
    "s_lepm",
    "sd_pm",
    "sfood",
    "spepck",
    "ss_pm",
    "pow_irs1_glucose_disposition"
  )
  units <- list(
    time = "h",
    dosing = "mg/kg (MPL dose per body weight; IV bolus or infusion into central)",
    concentration = paste(
      "MPL nM (receptor binding). Biomarker outputs: glucose mg/dL,",
      "insulin ng/mL, FFA mM, leptin pg/mL, food kcal/day, cAMP pmol/g liver,",
      "PEPCK umol ATP/min/g liver; receptor species fmol/mg protein, GR mRNA",
      "in tissue-specific normalisation."
    )
  )

  # Deterministic systems model fitted to pooled data: no covariates enter the
  # structural model (species = rat, dose route and amount are the inputs).
  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "methylprednisolone", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "methylprednisolone", units = "mg/kg", specimen = "plasma", verified = TRUE),
    grm_liv = list(analyte = "liver GR mRNA", units = "fmol/g", specimen = "tissue", verified = TRUE),
    r_liv = list(analyte = "liver free cytosolic GR", units = "fmol/mg protein", specimen = "tissue", verified = TRUE),
    dr_liv = list(
      analyte = "liver cytosolic drug-receptor complex",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    drn_liv = list(
      analyte = "liver nuclear drug-receptor complex",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    grm_mus = list(
      analyte = "skeletal-muscle GR mRNA",
      units = "fmol/g",
      specimen = "tissue",
      verified = TRUE
    ),
    r_mus = list(
      analyte = "skeletal-muscle free cytosolic GR",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    dr_mus = list(
      analyte = "skeletal-muscle cytosolic drug-receptor complex",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    drn_mus = list(
      analyte = "skeletal-muscle nuclear drug-receptor complex",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    grm_adi = list(
      analyte = "white-adipose GR mRNA",
      units = "tissue-specific qPCR units",
      specimen = "tissue",
      verified = TRUE
    ),
    r_adi = list(
      analyte = "white-adipose free cytosolic GR",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    dr_adi = list(
      analyte = "white-adipose cytosolic drug-receptor complex",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    drn_adi = list(
      analyte = "white-adipose nuclear drug-receptor complex",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    camp = list(analyte = "hepatic cyclic AMP", units = "pmol/g liver", specimen = "tissue", verified = TRUE),
    tc = list(
      analyte = "hepatic biosignal (transduction of DRn)",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    pepckm = list(analyte = "hepatic PEPCK mRNA", units = "fmol/g liver", specimen = "tissue", verified = TRUE),
    pepck = list(
      analyte = "hepatic PEPCK enzyme activity",
      units = "umol ATP/min/g liver",
      specimen = "tissue",
      verified = TRUE
    ),
    il6r1m = list(
      analyte = "skeletal-muscle IL-6R1 mRNA (baseline-normalised)",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    tc_il1 = list(
      analyte = "IL-6R1 transit signal 1",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    tc_il2 = list(
      analyte = "IL-6R1 transit signal 2",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    tc_il3 = list(
      analyte = "IL-6R1 transit signal 3",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    tc_il4 = list(
      analyte = "IL-6R1 transit signal 4",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    tc_il5 = list(
      analyte = "IL-6R1 transit signal 5",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    irs1m = list(
      analyte = "skeletal-muscle IRS-1 mRNA (baseline-normalised)",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    lepm = list(analyte = "white-adipose leptin mRNA", units = "mol/ng", specimen = "tissue", verified = TRUE),
    lep = list(analyte = "plasma leptin", units = "pg/mL", specimen = "plasma", verified = TRUE),
    fb = list(
      analyte = "food-intake negative-feedback signal",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    food = list(analyte = "food intake", units = "kcal/day", specimen = "not applicable", verified = TRUE),
    glucose = list(analyte = "plasma glucose", units = "mg/dL", specimen = "plasma", verified = TRUE),
    insulin = list(analyte = "plasma insulin", units = "ng/mL", specimen = "plasma", verified = TRUE),
    ffa = list(analyte = "plasma free fatty acids", units = "mM", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "rat (male Wistar)",
    n_subjects = NA_integer_,
    n_studies = 5L,
    disease_state = paste(
      "Normal and adrenalectomized (ADX) male Wistar rats; glucocorticoid-",
      "induced glucose dysregulation. Receptor, cAMP/PEPCK and IRS-1",
      "parameters were obtained from ADX rats to isolate exogenous MPL action",
      "(Fang 2013, Discussion / Limitations).",
      sep = " "
    ),
    dose_range = paste(
      "Pooled across five studies: single IM 50 mg/kg; single IV 10 and",
      "50 mg/kg; IV/SC infusions 0.03, 0.1, 0.2, 0.3, 0.4 mg/kg/h via Alzet",
      "osmotic mini-pumps over 7-21 days (Fang 2013, Table 1).",
      sep = " "
    ),
    notes = paste(
      "Retrospective meta-model pooling data from Jin et al. 2003 (ref 26/27),",
      "Yao et al. 2008 (ref 19), Sukumaran et al. 2011 (ref 24, circadian-nadir)",
      "and Fang et al. 2011 (ref 25, chronic infusion). Fitted piecewise in",
      "ADAPT 5 by maximum likelihood. See the vignette Assumptions and",
      "deviations section for the single-scenario baselines, units handling and",
      "steady-state-derived synthesis constants used in this packaged",
      "(single-subject, IV/infusion) encoding.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # All values are fixed constants of the published meta-model. MPL PK was
    # fixed (Table 2); receptor, cAMP/PEPCK and IL6R1/IRS1 parameters were
    # fixed from the authors' earlier work (Tables 3, 5); leptin/food and the
    # glucose-insulin-FFA system were estimated here (Tables 4, 6). Time is in
    # HOURS. Zero-order synthesis rate constants (ks_*) and the few turnover
    # constants not printed for every tissue are derived from the steady-state
    # relations inside model() so the drug-free baseline holds exactly; see
    # the vignette Errata. Receptor species are in fmol/mg protein and GR mRNA
    # baselines in tissue-specific units (note i of Table 3); the unit is
    # abbreviated in the labels below (e.g. fmol/mg) with the medium in the
    # compartmentData / comments.
    # =====================================================================

    # --- MPL two-compartment PK, fixed (Table 2; IV values). ----------------
    lcl <- fixed(log(4.91)) ; label("MPL clearance (L/h/kg)")  # Table 2 CL = 4.91 L/h/kg (IV)
    lvc <- fixed(log(1.17)) ; label("MPL central volume (L/kg)")  # Table 2 Vp 'central volume' = 1.17 L/kg
    lk12 <- fixed(log(0.39)) ; label("MPL central-to-peripheral rate constant (1/h)")  # Table 2 k12 = 0.39 /h
    lk21 <- fixed(log(0.78)) ; label("MPL peripheral-to-central rate constant (1/h)")  # Table 2 k21 = 0.78 /h
    mw <- fixed(374.48) ; label("MPL molar mass (g/mol)")  # methylprednisolone C22H30O5 = 374.48 g/mol (for mg/L -> nM)

    # --- Liver GR dynamics (Eq 1-4), fixed from Jin et al. (Table 3, col g). -
    kon_liv <- fixed(0.0033) ; label("Liver drug-receptor association (1/(nM*h))")  # Table 3 kon = 0.0033 (liver)
    kre_liv <- fixed(0.57) ; label("Liver DRn loss / recycling rate constant (1/h)")  # Table 3 kre = 0.57 (liver)
    rf_liv <- fixed(0.49) ; label("Liver receptor recycling fraction (fraction)")  # Table 3 Rf = 0.49 (liver)
    kt_liver <- fixed(58.2) ; label("Liver DR nuclear translocation rate constant (1/h)")  # text: kT fixed to 58.2 /h (Table 3 prints 0.63 for liver; see Errata)
    ic50rm_liv <- fixed(26.2) ; label("Liver DRn for 50% inhibition of GR mRNA, fmol/mg protein (fmol/mg)")  # Table 3 IC50_Rm = 26.2 (liver)
    ksrm_liv <- fixed(2.90) ; label("Liver GR mRNA synthesis rate constant (fmol/g/h)")  # Table 3 ks_Rm = 2.90 (liver)
    kdr_liv <- fixed(0.05) ; label("Liver free-receptor degradation rate constant (1/h)")  # Table 3 kd_R = 0.05 (liver)
    grm0_liv <- fixed(18.6) ; label("Liver GR mRNA baseline (fmol/g)")  # Table 3 GRm(0) = 18.6 (liver, IV 10 mg/kg)
    r0_liv <- fixed(420) ; label("Liver free-receptor baseline, fmol/mg protein (fmol/mg)")  # Table 3 R(0) = 420 (liver, IV 10 mg/kg)

    # --- Skeletal-muscle GR dynamics (Eq 1-4), fixed (Table 3, col h). -------
    kon_mus <- fixed(0.0027) ; label("Muscle drug-receptor association (1/(nM*h))")  # Table 3 kon = 0.0027 (muscle)
    kre_mus <- fixed(0.618) ; label("Muscle DRn loss / recycling rate constant (1/h)")  # Table 3 kre = 0.618 (muscle)
    rf_mus <- fixed(0.72) ; label("Muscle receptor recycling fraction (fraction)")  # Table 3 Rf = 0.72 (muscle)
    kt_muscle <- fixed(58.2) ; label("Muscle DR nuclear translocation rate constant (1/h)")  # Table 3 kT = 58.2 (muscle)
    ic50rm_mus <- fixed(0.911) ; label("Muscle DRn for 50% inhibition of GR mRNA, fmol/mg protein (fmol/mg)")  # Table 3 IC50_Rm = 0.911 (muscle)
    kdrm_mus <- fixed(0.139) ; label("Muscle GR mRNA degradation rate constant (1/h)")  # Table 3 kd_Rm = 0.139 (muscle)
    kdr_mus <- fixed(0.035) ; label("Muscle free-receptor degradation rate constant (1/h)")  # Table 3 kd_R = 0.035 (muscle)
    grm0_mus <- fixed(2.99) ; label("Muscle GR mRNA baseline (fmol/g)")  # Table 3 GRm(0) = 2.99 (muscle)
    r0_mus <- fixed(65.3) ; label("Muscle free-receptor baseline, fmol/mg protein (fmol/mg)")  # Table 3 R(0) = 65.3 (muscle)

    # --- White-adipose GR dynamics (Eq 1-4), estimated here (Table 3, col f). -
    kon_adi <- fixed(0.016) ; label("Adipose drug-receptor association (1/(nM*h))")  # Table 3 kon = 0.016 (adipose)
    kre_adi <- fixed(1.31) ; label("Adipose DRn loss / recycling rate constant (1/h)")  # Table 3 kre = 1.31 (adipose)
    rf_adi <- fixed(0.93) ; label("Adipose receptor recycling fraction (fraction)")  # Table 3 Rf = 0.93 (adipose)
    kt_adipose <- fixed(58.2) ; label("Adipose DR nuclear translocation rate constant (1/h)")  # Table 3 kT = 58.2 (adipose)
    ic50rm_adi <- fixed(15.6) ; label("Adipose DRn for 50% inhibition of GR mRNA, fmol/mg protein (fmol/mg)")  # Table 3 IC50_Rm = 15.6 (adipose)
    kdrm_adi <- fixed(0.427) ; label("Adipose GR mRNA degradation rate constant (1/h)")  # Table 3 kd_Rm = 0.427 (adipose)
    kdr_adi <- fixed(0.05) ; label("Adipose free-receptor degradation rate constant (1/h)")  # Table 3 kd_R = 0.05 (adipose)
    grm0_adi <- fixed(2050) ; label("Adipose GR mRNA baseline, tissue-specific qPCR units (unitless)")  # Table 3 GRm(0) = 2050 (adipose, saline; note i: different normalisation)
    r0_adi <- fixed(77.7) ; label("Adipose free-receptor baseline, fmol/mg protein (fmol/mg)")  # Table 3 R(0) = 77.7 (adipose)

    # --- Leptin dynamics and food intake (Eq 5-9), Table 4. -----------------
    kd_lepm <- fixed(0.0427) ; label("Leptin mRNA loss rate constant (1/h)")  # Table 4 = 0.0427 /h
    s_lepm <- fixed(0.0989) ; label("DRn stimulation of leptin mRNA production, per fmol/mg protein (mg/fmol)")  # Table 4 = 0.0989 (adipose DRn drives leptin mRNA)
    kd_lep <- fixed(4.952) ; label("Plasma leptin loss rate constant (1/h)")  # Table 4 = 4.952 /h
    rbase_leptin_mrna <- fixed(170000) ; label("Baseline leptin mRNA (mol/ng)")  # Table 4 Lepm(0) = 170000 (infusion / IV)
    rbase_leptin <- fixed(5170) ; label("Baseline plasma leptin (pg/mL)")  # Table 4 Lep(0) = 5170 (infusion / IV)
    kin_food0 <- fixed(171) ; label("Initial food input rate, kcal/day per day (kcal/day/day)")  # Table 4 kin_Food0 = 171
    kin_foodss <- fixed(147) ; label("Steady-state food input rate, kcal/day per day (kcal/day/day)")  # Table 4 kin_FoodSS = 147
    foodmax <- fixed(57.9) ; label("Hypothetical maximal food intake (kcal/day)")  # Table 4 Foodmax = 57.9 (kout_Food = kin_Food0/Foodmax)
    ic50_food <- fixed(11550) ; label("Plasma leptin for 50% inhibition of food input (pg/mL)")  # Table 4 = 11550 pg/mL
    ktr_food_intake_feedback <- fixed(0.0426) ; label("Food-intake feedback transduction rate constant (1/day)")  # Table 4 kFB = 0.0426 /day
    kd_food <- fixed(1.21) ; label("Food input tolerance decay rate constant (1/day)")  # Table 4 kd = 1.21 /day
    food0 <- fixed(91.7) ; label("Food intake at study start (kcal/day)")  # Table 4 Food0 = 91.7 (saline infusion)

    # --- Hepatic cAMP / PEPCK (Eq 10-13), fixed from Jin et al. (Table 5). ---
    kd_camp <- fixed(0.27) ; label("cAMP loss rate constant (1/h)")  # Table 5 = 0.27 /h
    ic50c <- fixed(433) ; label("Liver DRn for 50% inhibition of cAMP degradation, fmol/mg protein (fmol/mg)")  # Table 5 = 433 (infusion groups)
    camp0 <- fixed(806) ; label("Baseline hepatic cAMP, pmol/g liver (pmol/g)")  # Table 5 cAMP0 = 806 (infusion groups)
    ktr_tc <- fixed(0.75) ; label("Biosignal (TC) transduction rate constant (1/h)")  # Table 5 k1 = 0.75 /h
    kd_pepckm <- fixed(0.017) ; label("PEPCK mRNA loss rate constant (1/h)")  # Table 5 = 0.017 /h
    ss_pm <- fixed(2.11) ; label("DRn stimulation of PEPCK mRNA production, per fmol/mg protein (mg/fmol)")  # Table 5 SsPm = 2.11
    sd_pm <- fixed(2.90) ; label("TC stimulation of PEPCK mRNA degradation (unitless)")  # Table 5 SdPm = 2.90
    pepckm0 <- fixed(430) ; label("Baseline PEPCK mRNA, fmol/g liver (fmol/g)")  # Table 5 PEPCKm(0) = 430 (infusion groups)
    pow_pepckm <- fixed(0.004) ; label("PEPCK mRNA-to-protein amplification exponent (unitless)")  # Table 5 lambda = 0.004
    smax_p <- fixed(2.11) ; label("Maximum cAMP stimulation of PEPCK synthesis (unitless)")  # Table 5 SmaxP = 2.11
    sc50_p <- fixed(0.0055) ; label("cAMP change for half-maximal PEPCK synthesis, pmol/g liver (pmol/g)")  # Table 5 SC50_P = 0.0055
    kout_pepck <- fixed(0.017) ; label("PEPCK protein loss rate constant (1/h)")  # Table 5 (PEPCK dynamics) = 0.017 /h
    pepck0 <- fixed(1.83) ; label("Baseline PEPCK activity, umol ATP/min/g liver (umol/min/g)")  # Table 5 PEPCK(0) = 1.83 (infusion groups)

    # --- Skeletal-muscle IL6R1 / IRS1 (Eq 14-17), fixed from Yao et al. (Table 5).
    kd_il6r1m <- fixed(0.306) ; label("IL-6R1 mRNA loss rate constant (1/h)")  # Table 5 = 0.306 /h
    smax_il6 <- fixed(3.05) ; label("Maximum DRn stimulation of IL-6R1 mRNA (unitless)")  # Table 5 Smax_IL6R1m = 3.05
    sc50_il6 <- fixed(1.09) ; label("Muscle DRn for half-maximal IL-6R1 stimulation, fmol/mg protein (fmol/mg)")  # Table 5 SC50_IL6R1m = 1.09
    ke_il6 <- fixed(0.144) ; label("IL-6R1 transit transduction rate constant (1/h)")  # Table 5 ke = 0.144 /h
    kd_irs1m <- fixed(0.313) ; label("IRS-1 mRNA loss rate constant (1/h)")  # Table 5 = 0.313 /h
    ic50_drn_irs <- fixed(5.95) ; label("Muscle DRn for 50% inhibition of IRS-1 mRNA, fmol/mg protein (fmol/mg)")  # Table 5 IC50_DRn = 5.95
    ic50_il6_irs <- fixed(0.196) ; label("Transit IL-6R1 signal for 50% inhibition of IRS-1 mRNA (unitless)")  # Table 5 IC50_IL6R1 = 0.196

    # --- Plasma glucose / insulin / FFA system (Eq 18-24), Table 6. ---------
    kout_glucose <- fixed(0.00521) ; label("Glucose utilisation rate constant (1/h)")  # Table 6 = 0.00521 /h
    spepck <- fixed(0.013) ; label("PEPCK stimulation of glucose production, per umol ATP/min/g liver (min*g/umol)")  # Table 6 SPEPCK = 0.013
    smax_camp_g <- fixed(3.45) ; label("Maximum cAMP stimulation of glucose production (unitless)")  # Table 6 Smax = 3.45
    sc50_camp_g <- fixed(1.82) ; label("cAMP change for half-maximal glucose-production stimulation, pmol/g liver (pmol/g)")  # Table 6 SC50 = 1.82
    sfood <- fixed(0.000346) ; label("Food-intake stimulation of glucose production (1/(kcal/h))")  # Table 6 SFood = 0.000346 (kcal/h)^-1
    slope_insulin_glucose_disposition <- fixed(2.87) ; label("Insulin stimulation of glucose disposition (mL/ng)")  # Table 6 SIG = 2.87 (ng/mL)^-1
    pow_irs1_glucose_disposition <- fixed(1.55) ; label("IRS-1 power coefficient on insulin-stimulated glucose disposition (unitless)")  # Table 6 lambda1 = 1.55
    rbase_glucose <- fixed(197) ; label("Baseline plasma glucose (mg/dL)")  # Table 6 G0 = 197 (saline infusion)
    kout_insulin <- fixed(0.224) ; label("Insulin degradation rate constant (1/h)")  # Table 6 = 0.224 /h
    slope_glucose_insulin_secretion <- fixed(0.0305) ; label("Glucose stimulation of insulin secretion (dL/mg)")  # Table 6 SGI = 0.0305 (mg/dL)^-1
    slope_ffa_insulin_secretion <- fixed(13.3) ; label("FFA stimulation of insulin secretion (1/mM)")  # Table 6 SFI = 13.3 (infusion groups)
    kdecay_ffa_stimulation <- fixed(0.183) ; label("Decay of FFA effect on insulin secretion (1/h)")  # Table 6 kFI = 0.183 /h
    rbase_insulin <- fixed(3.73) ; label("Baseline plasma insulin (ng/mL)")  # Table 6 I0 = 3.73 (saline infusion)
    kout_ffa <- fixed(0.096) ; label("FFA utilisation rate constant (1/h)")  # Table 6 = 0.096 /h
    smax_f <- fixed(15.0) ; label("Maximum adipose-DRn stimulation of FFA production (unitless)")  # Table 6 Smax = 15.0
    sc50_f <- fixed(2.23) ; label("Adipose DRn for half-maximal FFA-production stimulation, fmol/mg protein (fmol/mg)")  # Table 6 SC50 = 2.23
    slope_insulin_ffa_disposition <- fixed(0.315) ; label("Insulin stimulation of FFA disposition (mL/ng)")  # Table 6 SIF = 0.315 (ng/mL)^-1
    rbase_ffa <- fixed(0.053) ; label("Baseline plasma FFA (mM)")  # Table 6 F0 = 0.053 (saline infusion)
  })

  model({
    # ===================================================================
    # Back-transform fixed PK parameters.
    # ===================================================================
    cl <- exp(lcl)
    vc <- exp(lvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # ===================================================================
    # MPL plasma concentration (driving force). central is the IV / infusion
    # dosing amount per kg (mg/kg); cmpl is the molar concentration (nM) that
    # the receptor second-order binding kon*cmpl*R requires (kon in 1/(nM*h)).
    # mg/L -> nM uses 1e6 / MW.
    # ===================================================================
    cmpl <- (central / vc) / mw * 1e6

    # ===================================================================
    # Steady-state-derived synthesis constants (drug-free baseline holds).
    # Receptor (Eq 1-2, DRn = DR = 0 at baseline):
    #   ks_Rm = kd_Rm * GRm0 ;  ks_R = kd_R * R0 / GRm0
    # Adipose kd_Rm and liver ks_Rm are reported, so the missing partner is
    # derived; muscle uses reported kd_Rm. Adipose ks_R derived here equals the
    # reported 0.00196, muscle equals 0.777 (cross-check, see Errata).
    # ===================================================================
    kdrm_liv <- ksrm_liv / grm0_liv
    ksr_liv <- kdr_liv * r0_liv / grm0_liv

    ksrm_mus <- kdrm_mus * grm0_mus
    ksr_mus <- kdr_mus * r0_mus / grm0_mus

    ksrm_adi <- kdrm_adi * grm0_adi
    ksr_adi <- kdr_adi * r0_adi / grm0_adi

    # Downstream zero-order synthesis constants from baseline balance.
    ks_lepm <- kd_lepm * rbase_leptin_mrna
    ks_lep <- kd_lep * rbase_leptin / rbase_leptin_mrna
    ks_camp <- kd_camp * camp0
    ks_pepckm <- kd_pepckm * pepckm0
    ks_pepck <- kout_pepck * pepck0 / pepckm0^pow_pepckm
    ks_il6r1m <- kd_il6r1m  # IL6R1m(0) = 1
    ks_irs1m <- kd_irs1m / (1 - 1 / (ic50_il6_irs + 1))  # IRS1m(0) = 1, tc_il5(0) = 1, DRn = 0

    # Food submodel converted to hours (reported constants are per day) and a
    # declining input rate (Eq 7-9). kout_Food = kin_Food0 / Foodmax.
    kfb_h <- ktr_food_intake_feedback / 24
    kdfood_h <- kd_food / 24
    kinfood0_h <- kin_food0 / 24
    kinfoodss_h <- kin_foodss / 24
    koutfood_h <- (kin_food0 / foodmax) / 24
    kin_food <- kinfoodss_h + (kinfood0_h - kinfoodss_h) * exp(-kdfood_h * t)

    # Glucose zero-order production (Eq 22); food enters as kcal/h (food / 24).
    ks_g <- kout_glucose * rbase_glucose / (1 + sfood * food0 / 24)
    ks_i <- kout_insulin * rbase_insulin
    ks_f <- kout_ffa * rbase_ffa

    # ===================================================================
    # MPL two-compartment PK (IV / infusion into central).
    # ===================================================================
    d/dt(central) <- -(cl / vc) * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # ===================================================================
    # Fifth-generation GR dynamics (Eq 1-4), run in parallel per tissue.
    # grm: mRNA; r: free cytosolic receptor; dr: cytosolic drug-receptor
    # complex; drn: nuclear drug-receptor complex (the downstream driver).
    # ===================================================================
    d/dt(grm_liv) <- ksrm_liv * (1 - drn_liv / (ic50rm_liv + drn_liv)) - kdrm_liv * grm_liv
    d/dt(r_liv) <- ksr_liv * grm_liv - kdr_liv * r_liv - kon_liv * cmpl * r_liv + kre_liv * rf_liv * drn_liv
    d/dt(dr_liv) <- kon_liv * cmpl * r_liv - kt_liver * dr_liv
    d/dt(drn_liv) <- kt_liver * dr_liv - kre_liv * drn_liv

    d/dt(grm_mus) <- ksrm_mus * (1 - drn_mus / (ic50rm_mus + drn_mus)) - kdrm_mus * grm_mus
    d/dt(r_mus) <- ksr_mus * grm_mus - kdr_mus * r_mus - kon_mus * cmpl * r_mus + kre_mus * rf_mus * drn_mus
    d/dt(dr_mus) <- kon_mus * cmpl * r_mus - kt_muscle * dr_mus
    d/dt(drn_mus) <- kt_muscle * dr_mus - kre_mus * drn_mus

    d/dt(grm_adi) <- ksrm_adi * (1 - drn_adi / (ic50rm_adi + drn_adi)) - kdrm_adi * grm_adi
    d/dt(r_adi) <- ksr_adi * grm_adi - kdr_adi * r_adi - kon_adi * cmpl * r_adi + kre_adi * rf_adi * drn_adi
    d/dt(dr_adi) <- kon_adi * cmpl * r_adi - kt_adipose * dr_adi
    d/dt(drn_adi) <- kt_adipose * dr_adi - kre_adi * drn_adi

    # ===================================================================
    # Liver: cAMP, biosignal TC, PEPCK mRNA and PEPCK activity (Eq 10-13).
    # Liver DRn inhibits cAMP degradation and stimulates PEPCK mRNA; cAMP
    # stimulates PEPCK protein synthesis.
    # ===================================================================
    d/dt(camp) <- ks_camp - kd_camp * (1 - drn_liv / (ic50c + drn_liv)) * camp
    d/dt(tc) <- ktr_tc * (drn_liv - tc)
    d/dt(pepckm) <- ks_pepckm * (1 + ss_pm * drn_liv) - kd_pepckm * (1 + sd_pm * tc) * pepckm
    d/dt(pepck) <- ks_pepck * (1 + smax_p * (camp - camp0) / (sc50_p + (camp - camp0))) * pepckm^pow_pepckm - kout_pepck * pepck

    # ===================================================================
    # Skeletal muscle: IL-6R1 mRNA, a five-compartment transit chain and
    # IRS-1 mRNA (Eq 14-17). Muscle DRn up-regulates IL-6R1 (which, delayed
    # through the transit chain, inhibits IRS-1 synthesis) and directly
    # inhibits IRS-1 synthesis. All baselines = 1.
    # ===================================================================
    d/dt(il6r1m) <- ks_il6r1m * (1 + smax_il6 * drn_mus / (sc50_il6 + drn_mus)) - kd_il6r1m * il6r1m
    d/dt(tc_il1) <- ke_il6 * (il6r1m - tc_il1)
    d/dt(tc_il2) <- ke_il6 * (tc_il1 - tc_il2)
    d/dt(tc_il3) <- ke_il6 * (tc_il2 - tc_il3)
    d/dt(tc_il4) <- ke_il6 * (tc_il3 - tc_il4)
    d/dt(tc_il5) <- ke_il6 * (tc_il4 - tc_il5)
    d/dt(irs1m) <- ks_irs1m * (1 - drn_mus / (ic50_drn_irs + drn_mus)) * (1 - tc_il5 / (ic50_il6_irs + tc_il5)) - kd_irs1m * irs1m

    # ===================================================================
    # White adipose tissue: leptin mRNA, plasma leptin (Eq 5-6) and the
    # food-intake feedback system (Eq 7-9). Adipose DRn up-regulates leptin
    # mRNA; plasma leptin inhibits food input; fb is a slow negative-feedback
    # (tolerance) state.
    # ===================================================================
    d/dt(lepm) <- ks_lepm * (1 + s_lepm * drn_adi) - kd_lepm * lepm
    d/dt(lep) <- ks_lep * lepm - kd_lep * lep
    d/dt(fb) <- kfb_h * (food0 / food) - kfb_h * fb
    d/dt(food) <- kin_food * fb * (1 - lep / (ic50_food + lep)) - koutfood_h * food

    # ===================================================================
    # Plasma glucose-insulin-FFA system (Eq 18-24). Hepatic output is driven
    # by PEPCK and cAMP (combined stimulation spc, Eq 19) and food-derived
    # input; glucose disposition is enhanced by insulin and impaired as IRS-1
    # mRNA falls. Insulin secretion is driven by glucose and (transiently) by
    # FFA; FFA production is driven by adipose DRn and disposition by insulin.
    # ===================================================================
    spc <- 1 + spepck * (pepck - pepck0) + smax_camp_g * (camp - camp0) / (sc50_camp_g + (camp - camp0))
    d/dt(glucose) <- ks_g * (1 + sfood * food / 24) * spc -
      kout_glucose * (1 + slope_insulin_glucose_disposition * (irs1m / 1)^pow_irs1_glucose_disposition * (insulin - rbase_insulin)) * glucose
    d/dt(insulin) <- ks_i * (1 + slope_glucose_insulin_secretion * (glucose - rbase_glucose) + slope_ffa_insulin_secretion * (ffa - rbase_ffa) * exp(-kdecay_ffa_stimulation * t)) - kout_insulin * insulin
    d/dt(ffa) <- ks_f * (1 + smax_f * drn_adi / (sc50_f + drn_adi)) - kout_ffa * (1 + slope_insulin_ffa_disposition * (insulin - rbase_insulin)) * ffa

    # ===================================================================
    # Initial conditions (drug-free baselines; Tables 3-6). Nuclear and
    # cytosolic complexes start at 0; normalised states (il6r1m, transit,
    # irs1m, fb) at 1.
    # ===================================================================
    grm_liv(0) <- grm0_liv
    r_liv(0) <- r0_liv
    grm_mus(0) <- grm0_mus
    r_mus(0) <- r0_mus
    grm_adi(0) <- grm0_adi
    r_adi(0) <- r0_adi
    camp(0) <- camp0
    pepckm(0) <- pepckm0
    pepck(0) <- pepck0
    il6r1m(0) <- 1
    tc_il1(0) <- 1
    tc_il2(0) <- 1
    tc_il3(0) <- 1
    tc_il4(0) <- 1
    tc_il5(0) <- 1
    irs1m(0) <- 1
    lepm(0) <- rbase_leptin_mrna
    lep(0) <- rbase_leptin
    fb(0) <- 1
    food(0) <- food0
    glucose(0) <- rbase_glucose
    insulin(0) <- rbase_insulin
    ffa(0) <- rbase_ffa

    # ===================================================================
    # Reported outputs.
    # ===================================================================
    Cmpl <- cmpl  # MPL plasma concentration (nM)
    Glucose <- glucose  # plasma glucose (mg/dL)
    Insulin <- insulin  # plasma insulin (ng/mL)
    FFA <- ffa  # plasma free fatty acids (mM)
    Leptin <- lep  # plasma leptin (pg/mL)
    FoodIntake <- food  # food intake (kcal/day)
  })
}
