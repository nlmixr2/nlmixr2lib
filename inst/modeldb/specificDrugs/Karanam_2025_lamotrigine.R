Karanam_2025_lamotrigine <- function() {
  description <- paste0(
    "Steady-state infusion population PK model for oral lamotrigine ",
    "characterizing apparent clearance changes during and after pregnancy ",
    "in women with epilepsy (Karanam 2025, MONEAD prospective cohort; ",
    "n = 221: 170 pregnant [PWWE] and 51 nonpregnant [NPWWE]). ",
    "Because sparse data could not identify apparent volume of distribution, ",
    "concentrations are modeled algebraically as Cpred = (DOSE_LTG_MGD / 24) / ",
    "(CL/F). Baseline nonpregnant clearance (CL_BL = 2.79 L/h) is shared ",
    "across PWWE and NPWWE and increases multiplicatively with concomitant ",
    "estrogen-containing hormonal medications (+33.3%) and enzyme-inducing ",
    "antiseizure medications (+83.9%). During gestation, 90.96% of PWWE ",
    "(MIX_NO_PREGNANCY_CLEARANCE_CHANGE = 0) experience an additive Emax ",
    "clearance increase with gestational age (Emax = 4.9 L/h, EC50 = 12 weeks) ",
    "that decays mono-exponentially postpartum from delivery week ",
    "(EGA_DELIVERY) at a fixed literature rate Kdeg = 1.27 /week, whereas ",
    "9.04% (MIX_NO_PREGNANCY_CLEARANCE_CHANGE = 1) experience no estimable ",
    "gestational clearance change. Total CL/F is allometrically scaled to ",
    "last nonpregnant body weight via (WT / 70)^0.75. Inter-individual ",
    "variability is exponential on CL_BL (35.9% CV) and Emax (46.3% CV); ",
    "residual error is combined proportional (23.4%) and additive (0.56 ug/mL)."
  )
  reference <- paste(
    "Karanam A, Pennell PB, Meador KJ, Long Y, Birnbaum AK.",
    "Characterization of lamotrigine disposition changes during and after",
    "pregnancy in women with epilepsy. Pharmacotherapy. 2025;45(1):33-42.",
    "doi:10.1002/phar.4640. PMID: 39764656. PMCID: PMC11755693.",
    sep = " "
  )
  vignette <- "Karanam_2025_lamotrigine"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    DOSE_LTG_MGD = list(
      description = "Total daily oral lamotrigine dose (summed over 24 h)",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Enters the steady-state infusion equation Cpred = (DOSE_LTG_MGD / 24) ",
        "/ (CL/F), yielding concentration in mg/L (= ug/mL) when CL/F is in L/h ",
        "(Methods, Population pharmacokinetic analysis, Eq. 1). Table 1 median ",
        "(range): PWWE Trimester 1 = 400 (100-900), Trimester 2 = 500 (50-1900), ",
        "Trimester 3 = 600 (50-2100), Postpartum = 400 (50-1200) mg/day; ",
        "NPWWE = 350 (125-800) mg/day."
      ),
      source_name = "Dosing Rate"
    ),
    WT = list(
      description = "Last nonpregnant body weight (weight at last postpartum visit for PWWE, or nonpregnant visit for NPWWE)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Time-fixed per subject (last nonpregnant weight). Methods ('Population ",
        "pharmacokinetic analysis', paragraph 3) state CL/F in the steady-state ",
        "infusion model was allometrically scaled with the last nonpregnant ",
        "weight. Neither Table 2 nor Supplementary Table 1 prints the weight ",
        "term, reference weight, or exponent; standard defaults of 70 kg and ",
        "0.75 (fixed) are applied to total CL/F. Table 1 postpartum/nonpregnant ",
        "median (range): PWWE 70.5 (41.2-138.3) kg; NPWWE 68.6 (51.2-111.8) kg."
      ),
      source_name = "last nonpregnant weight"
    ),
    EGA = list(
      description = "Maternal estimated gestational age during pregnancy",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Time-varying during pregnancy; drives the additive Emax gestational ",
        "clearance increment when TPP == 0 and ",
        "MIX_NO_PREGNANCY_CLEARANCE_CHANGE == 0 (Supplementary Table 1). Set ",
        "EGA = 0 for nonpregnant women (NPWWE) and for postpartum visits ",
        "(TPP > 0). Table 1 range: 5-42 weeks."
      ),
      source_name = "GA"
    ),
    EGA_DELIVERY = list(
      description = "Maternal gestational age at delivery (week of delivery)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Time-fixed per pregnancy. Anchors the delivery-time clearance elevation ",
        "in the postpartum exponential decay branch (Supplementary Table 1: ",
        "Emax * DELW / (EC50 + DELW) * exp(-Kdeg * PPW)) when TPP > 0. Set to ",
        "0 for nonpregnant women; ignored while TPP == 0."
      ),
      source_name = "DELW"
    ),
    TPP = list(
      description = "Time elapsed since delivery (postpartum weeks)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Time-varying after delivery. Set to 0 during pregnancy and for ",
        "nonpregnant women; TPP > 0 activates the postpartum mono-exponential ",
        "decay branch toward baseline CL_BL (Supplementary Table 1). Table 1 ",
        "range: 0-48 weeks."
      ),
      source_name = "PPW"
    ),
    CONMED_ESTROGEN = list(
      description = "Concomitant estrogen-containing hormonal medication indicator (any indication)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (progestin-only hormonal medication or no hormonal medication)",
      notes = paste0(
        "1 = estrogen-containing hormonal medication (combined oral ",
        "contraceptives or non-contraceptive pregnancy regimens such as IVF, ",
        "miscarriage, or preterm labor protocols); 0 = progestin-only or none. ",
        "Table 1: combination hormonal medications in 9 PWWE and 13 NPWWE ",
        "(22 total); progestin-only in 20 PWWE and 4 NPWWE (coded 0); ",
        "estrogen-only in 0; none in 141 PWWE and 33 NPWWE. Multiplies baseline ",
        "CL_BL by (1 + 0.333 * CONMED_ESTROGEN) (Table 2, +33.3%)."
      ),
      source_name = "Estrogen-based medications"
    ),
    CONMED_EIAED = list(
      description = "Concomitant enzyme-inducing antiseizure medication indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant enzyme-inducing ASM)",
      notes = paste0(
        "1 = concomitant carbamazepine, phenytoin, phenobarbital, or primidone ",
        "(Methods, Covariate analysis); 0 = other or none. Table 1: 7 PWWE and ",
        "2 NPWWE (9 total). Multiplies baseline CL_BL by ",
        "(1 + 0.839 * CONMED_EIAED) (Table 2, +83.9%)."
      ),
      source_name = "Enzyme-inducing ASM"
    ),
    MIX_NO_PREGNANCY_CLEARANCE_CHANGE = list(
      description = "Latent mixture-model subpopulation indicator for no gestational clearance change",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (high gestational clearance change subpopulation, 90.96%)",
      notes = paste0(
        "Time-fixed per subject latent class from the NONMEM $MIXTURE block. ",
        "1 = low/no gestational clearance change subpopulation (Table 2: ",
        "P2 = 9.04%, RSE 30%, bootstrap 95% CI 3.3-14.3%), for which the ",
        "gestational Emax increment and its postpartum decay are zero; ",
        "0 = high gestational clearance change subpopulation (90.96%). ",
        "Baseline CL_BL is shared across both classes. For population ",
        "simulations of pregnant women, draw ",
        "MIX_NO_PREGNANCY_CLEARANCE_CHANGE ~ Bernoulli(0.0904)."
      ),
      source_name = "P2 / Low Clearance Change Group"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Maternal age at study enrollment",
      units = "years",
      type = "continuous",
      notes = "Tested during forward addition / backward elimination on CL/F; not retained (Methods, Covariate analysis). Table 1 median (range): PWWE 31.0 (20.0-43.0), NPWWE 29.0 (16.0-40.0) years."
    ),
    RACE_HISPANIC = list(
      description = "Hispanic / Latino ethnicity indicator",
      units = "(binary)",
      type = "binary",
      notes = "Ethnicity tested during forward addition / backward elimination on CL/F; not retained (Methods, Covariate analysis). Table 1: 26 PWWE and 9 NPWWE Hispanic."
    ),
    SMOKE = list(
      description = "Current smoking status indicator",
      units = "(binary)",
      type = "binary",
      notes = "Tested during forward addition / backward elimination on CL/F; not retained (Methods, Covariate analysis)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 221L,
    n_studies = 1L,
    n_observations = "1227 plasma lamotrigine concentrations (936 in 170 PWWE, 291 in 51 NPWWE)",
    age_range = "PWWE 20.0-43.0 years (median 31.0); NPWWE 16.0-40.0 years (median 29.0); inclusion 14-45 years",
    weight_range = "PWWE postpartum 41.2-138.3 kg (median 70.5; T1 65.5, T2 73.9, T3 76.5); NPWWE 51.2-111.8 kg (median 68.6)",
    sex_female_pct = 100,
    race_ethnicity = c(White = 87.3, Black = 6.3, Multiracial = 2.7, Asian = 2.3, Other_Unknown = 1.4),
    disease_state = "Women with epilepsy (170 pregnant [PWWE] followed through pregnancy and 18 months postpartum, and 51 nonpregnant controls [NPWWE])",
    dose_range = "Total daily lamotrigine dose 50-2100 mg/day (PWWE medians: T1 400, T2 500, T3 600, postpartum 400 mg/day; NPWWE median 350, range 125-800 mg/day)",
    ga_range = "5-42 weeks (PWWE pregnancy visits); postpartum 0-48 weeks",
    regions = "United States (20-site NIH-funded MONEAD prospective observational cohort study, December 2012 - February 2016)",
    assay = "Validated LC-MS plasma assay (University of Minnesota MONEAD Pharmacokinetics Core Laboratory)",
    notes = paste0(
      "Karanam 2025 Table 1. Ethnicity: 35 Hispanic (26 PWWE, 9 NPWWE), ",
      "176 Non-Hispanic (134 PWWE, 42 NPWWE), 10 unreported. Hormonal ",
      "medications: 22 combination estrogen-containing (9 PWWE, 13 NPWWE), ",
      "24 progestin-only (20 PWWE, 4 NPWWE), 174 none (141 PWWE, 33 NPWWE). ",
      "Enzyme-inducing ASMs: 9 (7 PWWE, 2 NPWWE). Mixture assignment in ",
      "Table S2: 161 High Clearance Group, 9 Low Clearance Group (model ",
      "estimate P2 = 9.04%; prose also notes n = 13 / ~8% on p. 36)."
    )
  )

  ini({
    # Structural PK parameters -- Karanam 2025 Table 2 and Supplementary Table 1
    lcl <- log(2.79); label("Baseline nonpregnant apparent oral clearance CL_BL at 70 kg reference (L/h)") # Table 2 'CLBL (L/hour)' = 2.79 (3% RSE; bootstrap 95% CI 2.64-2.93)
    cl_time_max <- 4.9; label("Maximum gestational clearance increment Emax in high-change subpopulation (L/h)") # Table 2 'Emax (L/hour)' = 4.9 (9% RSE; bootstrap 95% CI 4.07-5.73)
    lcl_t50 <- log(12); label("Gestational age at 50% of maximum clearance increase EC50 (week)") # Table 2 'EC50 (weeks)' = 12 (25% RSE; bootstrap 95% CI 6.5-17.58)
    lkdeg <- fixed(log(1.27)); label("First-order rate constant of postpartum clearance return to baseline Kdeg; literature value (1/week)") # Table 2 'Kdeg (1/weeks)' = 1.27 (FIXED)

    # Allometric scaling -- Methods p. 35 ('only CL/F was scaled allometrically');
    # exponent and 70 kg reference not printed in Table 2 or Table S1 (standing defaults).
    cov_wt_cl <- fixed(0.75); label("Allometric body-weight exponent on total CL/F; assumed standard default (unitless)") # Methods p. 35 allometric scaling on CL/F; exponent 0.75 assumed (not printed)

    # Covariate effects on baseline nonpregnant CL_BL -- Karanam 2025 Table 2
    cov_conmed_estrogen_cl <- 0.333; label("Fractional increase in baseline CL/F with estrogen-containing hormonal medications (fraction)") # Table 2 'Estrogen-based medications (%)' = 33.3 (28% RSE; bootstrap 95% CI 13.5-53.0)
    cov_conmed_eiaed_cl <- 0.839; label("Fractional increase in baseline CL/F with enzyme-inducing antiseizure medications (fraction)") # Table 2 'Enzyme-inducing ASM (%)' = 83.9 (28% RSE; bootstrap 95% CI 62.8-96.3)

    # Inter-individual variability -- Karanam 2025 Table 2 (exponential IIV; omega^2 = log(1 + CV^2))
    etalcl ~ log(1 + 0.359^2) # Table 2 'BSV CLBL (%)' = 35.9 (8% RSE; shrinkage 10%; bootstrap 95% CI 29.8-39.21); omega^2 = 0.1212
    etacl_time_max ~ log(1 + 0.463^2) # Table 2 'BSV Emax (%)' = 46.3 (12% RSE; shrinkage 21%; bootstrap 95% CI 32.3-53.2); omega^2 = 0.1942

    # Residual unexplained variability -- Karanam 2025 Table 2 (combined proportional + additive)
    propSd <- 0.234; label("Proportional residual unexplained variability (fraction)") # Table 2 'RUVproportional (%)' = 23.4 (9% RSE; shrinkage 11%; bootstrap 95% CI 18.1-27.2)
    addSd <- 0.56; label("Additive residual unexplained variability (ug/mL)") # Table 2 'RUVadditive (ug/mL)' = 0.56 (52% RSE; shrinkage 11%; bootstrap 95% CI 0.15-0.81)
  })

  model({
    # 1. Baseline nonpregnant apparent oral clearance (L/h) with comedication effects
    cl_bl <- exp(lcl + etalcl) *
      (1 + cov_conmed_estrogen_cl * CONMED_ESTROGEN) *
      (1 + cov_conmed_eiaed_cl * CONMED_EIAED)

    # 2. Gestational Emax increment and postpartum mono-exponential return (L/h)
    #    Zero in the 9.04% no-change subpopulation (MIX_NO_PREGNANCY_CLEARANCE_CHANGE == 1)
    #    and in nonpregnant women (EGA == 0, TPP == 0).
    cl_time_max_i <- cl_time_max * exp(etacl_time_max)
    cl_t50 <- exp(lcl_t50)
    kdeg <- exp(lkdeg)

    cl_preg_active <- ifelse(
      TPP > 0,
      cl_time_max_i * EGA_DELIVERY / (cl_t50 + EGA_DELIVERY) * exp(-kdeg * TPP),
      cl_time_max_i * EGA / (cl_t50 + EGA)
    )
    cl_preg <- (1 - MIX_NO_PREGNANCY_CLEARANCE_CHANGE) * cl_preg_active

    # 3. Total apparent oral clearance (L/h), allometrically scaled to 70 kg nonpregnant WT
    cl <- (cl_bl + cl_preg) * (WT / 70)^cov_wt_cl

    # 4. Steady-state infusion concentration: Cpred = (DOSE_LTG_MGD / 24) / (CL/F)
    #    (mg/h) / (L/h) = mg/L = ug/mL
    Cc <- (DOSE_LTG_MGD / 24) / cl
    Cc ~ add(addSd) + prop(propSd)
  })
}
