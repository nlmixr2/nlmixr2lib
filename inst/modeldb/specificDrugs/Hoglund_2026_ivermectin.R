# Joint parent-metabolite population PK of oral ivermectin and its three main
# metabolites (M1 = 3"-O-demethyl ivermectin, M3 = 4-hydroxyl ivermectin,
# M6 = 3"-O-demethyl 4-hydroxyl ivermectin), linked to a sigmoidal Emax model
# for the proportion of dead Anopheles dirus and An. minimus mosquitoes after
# feeding on treated whole blood. Fitted in Pumas AI to two healthy-volunteer
# trials in Thailand (26 adults; Hoglund 2026, Sci Rep, doi:10.1038/s41598-026-58918-9).
# The model is molar throughout (amounts in nmol, concentrations in nM): the
# mosquito-lethal effect is driven by the sum of the molar whole-blood
# concentrations of ivermectin and its three metabolites.

Hoglund_2026_ivermectin <- function() {
  description <- paste(
    "Joint parent-metabolite population PK/PD model for oral ivermectin (IVM)",
    "and its three main metabolites, linked to mosquito lethality, in 26",
    "healthy Thai adult volunteers from two trials (Hoglund 2026). Ivermectin",
    "has three-transit-compartment absorption and two-compartment disposition;",
    "it is metabolized to M1 (3\"-O-demethyl ivermectin) and M3 (4-hydroxyl",
    "ivermectin) in equal proportions and directly to M6 (3\"-O-demethyl,",
    "4-hydroxyl ivermectin), with the estimated fraction fm_m6 going directly to",
    "M6. M1 and M3 (two-compartment each) are in turn fully converted to M6",
    "(one-compartment), which is eliminated by an unknown route. The model is",
    "molar (amounts in nmol, concentrations in nM) so parent-to-metabolite",
    "conversion conserves moles. Body weight enters as allometric scaling",
    "(exponents fixed at 0.75 for clearances and 1 for volumes, referenced to 60",
    "kg). Concomitant dihydroartemisinin-piperaquine reduces ivermectin",
    "elimination clearance by 41% and increases the mean transit time by 32%;",
    "females have a 74.6% larger ivermectin peripheral volume than males. The",
    "sum of the molar whole-blood concentrations of ivermectin and all three",
    "metabolites drives two sigmoidal Emax mosquito-mortality endpoints (Emax",
    "fixed at 100%, baseline mortality fixed to the observed study median), one",
    "for An. dirus (EC50 7.89 nM, Hill 6.05) and one for the more sensitive An.",
    "minimus (EC50 1.29 nM, Hill 5.50)."
  )
  reference <- paste(
    "Hoglund RM, Kobylinski KC, Jittamala P, Hanboonkunupakarn B, Wamaket N,",
    "Sriwichai P, Phasomkusolsil S, White NJ, Day NPJ, Tarning J (2026).",
    "A dynamic pharmacometric framework defining the relationship between",
    "ivermectin exposure and mosquito lethality. Sci Rep.",
    "doi:10.1038/s41598-026-58918-9."
  )
  vignette <- "Hoglund_2026_ivermectin"
  units <- list(time = "h", dosing = "nmol", concentration = "nM")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of all clearances (exponent 0.75) and volumes (exponent 1), referenced to 60 kg. The mean transit time is NOT weight-scaled.",
      source_name = "BW"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (male)",
      notes = "Females have a 74.6% larger ivermectin peripheral volume of distribution Vp/F than males (Table 1, Sex_Vp/F). Source column 'SEX', 1 = female.",
      source_name = "SEX"
    ),
    CONMED_PIPERAQUINE = list(
      description = "Concomitant dihydroartemisinin-piperaquine, 1 = co-administered",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (ivermectin alone)",
      notes = "In these trials piperaquine was always given as the dihydroartemisinin-piperaquine fixed-dose combination; this per-subject flag marks that co-administration. The modeled drug-drug interaction is attributed to piperaquine (competition at CYP3A4): it reduces ivermectin elimination clearance by 41.0% and increases the mean transit time by 32.3% (Table 1, source column 'PPQ').",
      source_name = "PPQ"
    )
  )

  covariatesDataExcluded <- list(
    SAMPLE_PLASMA = list(
      description = "Venous plasma vs whole-blood sampling matrix indicator",
      units = "(binary)",
      type = "categorical",
      notes = "The published model additionally related venous plasma samples to its structural whole-blood predictions with a per-analyte proportional scaling factor (Scaleplasma: IVM +86.4%, M1 -31.1%, M3 +75.7%, M6 +157%; Table 1). This packaged model simulates the whole-blood concentrations that drive the mosquito-lethal effect, so the plasma conversion is documented rather than carried as a simulation covariate. Source column 'PLACON'."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ivermectin", units = "nmol", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "ivermectin", units = "nmol", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "ivermectin", units = "nmol", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "ivermectin", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ivermectin", units = "nmol", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "ivermectin", units = "nmol", specimen = "whole blood", verified = TRUE),
    central_m1 = list(
      analyte = "3\"-O-demethyl ivermectin (M1)",
      units = "nmol",
      specimen = "whole blood",
      verified = TRUE
    ),
    peripheral1_m1 = list(
      analyte = "3\"-O-demethyl ivermectin (M1)",
      units = "nmol",
      specimen = "whole blood",
      verified = TRUE
    ),
    central_m3 = list(
      analyte = "4-hydroxyl ivermectin (M3)",
      units = "nmol",
      specimen = "whole blood",
      verified = TRUE
    ),
    peripheral1_m3 = list(
      analyte = "4-hydroxyl ivermectin (M3)",
      units = "nmol",
      specimen = "whole blood",
      verified = TRUE
    ),
    central_m6 = list(
      analyte = "3\"-O-demethyl, 4-hydroxyl ivermectin (M6)",
      units = "nmol",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 26L,
    n_studies = 2L,
    age_range = "22-56 years",
    weight_range = "47.1-74.8 kg",
    weight_median = "about 61 kg (Study 1 median 62.9 kg, Study 2 median 59.3 kg)",
    sex_female_pct = 54,
    disease_state = "healthy adult volunteers",
    dose_range = "single oral ivermectin 400 ug/kg (Study 1 and Study 2); drug-drug-interaction arms co-administered dihydroartemisinin-piperaquine and/or primaquine",
    regions = "Thailand (Mahidol University, Bangkok)",
    notes = "Two healthy-volunteer trials, NCT02568098 (Study 1, 16 volunteers, 56% female, median age 26 years) and NCT03690453 (Study 2, 10 volunteers, 50% female, median age 33 years). 1,148 ivermectin plus 941 M1, 988 M3 and 766 M6 concentrations, and 618 An. dirus plus 523 An. minimus mosquito-mortality measurements. Demographics from Results; parameters from Table 1 and the supplementary Pumas AI code."
  )

  ini({
    # --- Ivermectin structural PK (whole blood; 60 kg male, ivermectin alone) ---
    # Table 1 'Pharmacokinetics Ivermectin'; point values from the supplementary
    # Pumas AI simulation parameter block (pkpdparams_sim).
    lcl <- log(12.265)
    label("Ivermectin apparent elimination clearance CL/F (L/h)") # Table 1 CL/F = 12.3; code tvcl_IVM = 12.265
    lvc <- log(211.19)
    label("Ivermectin apparent central volume Vc/F (L)") # Table 1 Vc/F = 211; code tvvc_IVM = 211.19
    lq <- log(17.655)
    label("Ivermectin apparent intercompartmental clearance Q/F (L/h)") # Table 1 Q/F = 17.6; code tvq_IVM = 17.655
    lvp <- log(616.33)
    label("Ivermectin apparent peripheral volume Vp/F (L)") # Table 1 Vp/F = 616; code tvvp_IVM = 616.33
    lmtt <- log(3.6639)
    label("Ivermectin mean transit absorption time MTT (h)") # Table 1 MTT = 3.66; code tvmtt = 3.6639
    ntr <- fixed(3)
    label("Number of transit absorption compartments N, integer (unitless)") # Table 1 row 'N' = '3 fix'
    lfdepot <- fixed(log(1))
    label("Ivermectin relative oral bioavailability F, with estimated IIV (fraction)") # Table 1 row 'F (%)' = '100 fix'
    fm_m6 <- 0.23941
    label("Fraction of ivermectin metabolized directly to M6, Fr (fraction)") # Table 1 Fr = 23.9%; code FPS = 0.23941

    # --- Covariate effects on ivermectin (fractional change) ---
    cov_conmed_piperaquine_cl <- -0.40995
    label("Fractional change in ivermectin CL/F with concomitant DHA-piperaquine (fraction)") # Table 1 DHA-PPQ_CL/F = -41.0%; code PPQ_CL_IVM_cov = -0.40995
    cov_conmed_piperaquine_mtt <- 0.32282
    label("Fractional change in ivermectin MTT with concomitant DHA-piperaquine (fraction)") # Table 1 DHA-PPQ_MTT = +32.3%; code PPQ_MTT_cov = 0.32282
    cov_sexf_vp <- 0.74614
    label("Fractional increase in ivermectin Vp/F in females vs males (fraction)") # Table 1 Sex_Vp/F = +74.6%; code SEX_VP_IVM_cov = 0.74614

    # --- Allometric exponents (fixed; shared across parent and metabolites) ---
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent on all apparent clearances (unitless)") # Methods: fixed 0.75 for clearance parameters, 60 kg reference
    cov_wt_vc <- fixed(1)
    label("Allometric exponent on all apparent volumes (unitless)") # Methods: fixed 1 for volume parameters, 60 kg reference

    # --- Metabolite M1 (3"-O-demethyl ivermectin) structural PK ---
    lcl_m1 <- log(7.9437)
    label("M1 apparent clearance CL/F (L/h)") # Table 1 M1 CL/F = 7.94; code tvcl_M1 = 7.9437
    lvc_m1 <- log(29.063)
    label("M1 apparent central volume Vc/F (L)") # Table 1 M1 Vc/F = 29.1; code tvvc_M1 = 29.063
    lq_m1 <- log(19.21)
    label("M1 apparent intercompartmental clearance Q/F (L/h)") # Table 1 M1 Q/F = 19.2; code tvq_M1 = 19.21
    lvp_m1 <- log(110.62)
    label("M1 apparent peripheral volume Vp/F (L)") # Table 1 M1 Vp/F = 111; code tvvp_M1 = 110.62

    # --- Metabolite M3 (4-hydroxyl ivermectin) structural PK ---
    lcl_m3 <- log(10.25)
    label("M3 apparent clearance CL/F (L/h)") # Table 1 M3 CL/F = 10.3; code tvcl_M3 = 10.25
    lvc_m3 <- log(21.628)
    label("M3 apparent central volume Vc/F (L)") # Table 1 M3 Vc/F = 21.6; code tvvc_M3 = 21.628
    lq_m3 <- log(12.347)
    label("M3 apparent intercompartmental clearance Q/F (L/h)") # Table 1 M3 Q/F = 12.3; code tvq_M3 = 12.347
    lvp_m3 <- log(94.007)
    label("M3 apparent peripheral volume Vp/F (L)") # Table 1 M3 Vp/F = 94.0; code tvvp_M3 = 94.007

    # --- Metabolite M6 (3"-O-demethyl, 4-hydroxyl ivermectin) structural PK ---
    lcl_m6 <- log(157.89)
    label("M6 apparent clearance CL/F (L/h)") # Table 1 M6 CL/F = 158; code tvcl_M6 = 157.89
    lvc_m6 <- log(93.77)
    label("M6 apparent central volume Vc/F (L)") # Table 1 M6 Vc/F = 93.8; code tvvc_M6 = 93.77

    # --- Pharmacodynamics: sigmoidal Emax on molar whole-blood sum ---
    emax <- fixed(1)
    label("Maximum mosquito mortality, 100% for both species (fraction)") # Table 1 Emax = '100 fix' (An. dirus and An. minimus)
    lec50_dirus <- log(7.889)
    label("An. dirus EC50 (whole-blood molar sum) (nM)") # Table 1 An. dirus EC50 = 7.89 nM; code tv_ec50_dirus = 7.889
    hill_dirus <- 6.0497
    label("An. dirus Hill / shape factor (unitless)") # Table 1 An. dirus gamma = 6.05; code tv_hill_dirus = 6.0497
    lrbase_dirus <- fixed(log(0.03735))
    label("An. dirus baseline mortality E0, observed study median (fraction)") # Supplementary code BL_dirus = 0.03735
    lec50_minimus <- log(1.2929)
    label("An. minimus EC50 (whole-blood molar sum) (nM)") # Table 1 An. minimus EC50 = 1.29 nM; code tv_ec50_minimus = 1.2929
    hill_minimus <- 5.5006
    label("An. minimus Hill / shape factor (unitless)") # Table 1 An. minimus gamma = 5.50; code tv_hill_minimus = 5.5006
    lrbase_minimus <- fixed(log(0.0818))
    label("An. minimus baseline mortality E0, observed study median (fraction)") # Supplementary code BL_minimus = 0.0818

    # --- Residual error ---
    # Ivermectin and metabolites: additive error on log concentration, i.e.
    # exponential (log-normal) residual, modeled here with lnorm().
    expSd <- 0.51099
    label("Ivermectin exponential (log-scale) residual SD (fraction)") # Table 1 IVM sigma = 0.511; code sigma_a_IVM = 0.51099
    expSd_m1 <- 0.54613
    label("M1 exponential (log-scale) residual SD (fraction)") # Table 1 M1 sigma = 0.546; code sigma_a_M1 = 0.54613
    expSd_m3 <- 0.41653
    label("M3 exponential (log-scale) residual SD (fraction)") # Table 1 M3 sigma = 0.416; code sigma_a_M3 = 0.41653
    expSd_m6 <- 0.44838
    label("M6 exponential (log-scale) residual SD (fraction)") # Table 1 M6 sigma = 0.448; code sigma_a_M6 = 0.44838
    # Mosquito mortality: the published model used a concentration-varying
    # additive SD (logistic transition from sigma_low at low concentration to a
    # near-zero sigma_high; see Errata). Encoded here as the constant low-
    # concentration additive SD, which is the dominant term across the mortality
    # range the model is used over.
    addSd_mortality_dirus <- 0.1843
    label("An. dirus mortality additive residual SD (fraction)") # Table 1 An. dirus sigma_low_conc = 0.184; code sigma_lowconc_dir = 0.1843
    addSd_mortality_minimus <- 0.14433
    label("An. minimus mortality additive residual SD (fraction)") # Table 1 An. minimus sigma_low_conc = 0.144; code sigma_lowconc_min = 0.14433

    # --- Between-subject variability (variances; diagonal Omega) ---
    etalcl ~ 0.035104 # Table 1 IVM CL/F BSV = 0.0351; code Omega[1]
    etalvp ~ 0.11933 # Table 1 IVM Vp/F BSV = 0.119; code Omega[2]
    etalmtt ~ 0.055861 # Table 1 IVM MTT BSV = 0.0559; code Omega[3]
    etalcl_m1 ~ 0.25786 # Table 1 M1 CL/F BSV = 0.258; code Omega[4]
    etalvc_m1 ~ 0.79699 # Table 1 M1 Vc/F BSV = 0.797; code Omega[5]
    etalcl_m3 ~ 0.078427 # Table 1 M3 CL/F BSV = 0.0784; code Omega[6]
    etalvc_m3 ~ 0.12605 # Table 1 M3 Vc/F BSV = 0.126; code Omega[7]
    etalcl_m6 ~ 0.1584 # Table 1 M6 CL/F BSV = 0.158; code Omega[8]
    etalfdepot ~ 0.07126 # Table 1 IVM F BSV = 0.0713; code Omega[9]
  })

  model({
    # --- Individual ivermectin PK parameters ---
    cl <- exp(lcl + etalcl) * (1 + cov_conmed_piperaquine_cl * CONMED_PIPERAQUINE) * (WT / 60)^cov_wt_cl
    vc <- exp(lvc) * (WT / 60)^cov_wt_vc
    q <- exp(lq) * (WT / 60)^cov_wt_cl
    vp <- exp(lvp + etalvp) * (1 + cov_sexf_vp * SEXF) * (WT / 60)^cov_wt_vc
    mtt <- exp(lmtt + etalmtt) * (1 + cov_conmed_piperaquine_mtt * CONMED_PIPERAQUINE)
    ktr <- (ntr + 1) / mtt

    # --- Individual metabolite PK parameters ---
    cl_m1 <- exp(lcl_m1 + etalcl_m1) * (WT / 60)^cov_wt_cl
    vc_m1 <- exp(lvc_m1 + etalvc_m1) * (WT / 60)^cov_wt_vc
    q_m1 <- exp(lq_m1) * (WT / 60)^cov_wt_cl
    vp_m1 <- exp(lvp_m1) * (WT / 60)^cov_wt_vc
    cl_m3 <- exp(lcl_m3 + etalcl_m3) * (WT / 60)^cov_wt_cl
    vc_m3 <- exp(lvc_m3 + etalvc_m3) * (WT / 60)^cov_wt_vc
    q_m3 <- exp(lq_m3) * (WT / 60)^cov_wt_cl
    vp_m3 <- exp(lvp_m3) * (WT / 60)^cov_wt_vc
    cl_m6 <- exp(lcl_m6 + etalcl_m6) * (WT / 60)^cov_wt_cl
    vc_m6 <- exp(lvc_m6) * (WT / 60)^cov_wt_vc

    # --- Micro-constants (molar flows) ---
    # Ivermectin elimination (cl/vc) splits into formation of M1, M3 and M6.
    k_ivm_m1 <- (1 - fm_m6) * 0.5 * cl / vc
    k_ivm_m3 <- (1 - fm_m6) * 0.5 * cl / vc
    k_ivm_m6 <- fm_m6 * cl / vc
    k23 <- q / vc
    k32 <- q / vp
    k_m1_m6 <- cl_m1 / vc_m1
    k23_m1 <- q_m1 / vc_m1
    k32_m1 <- q_m1 / vp_m1
    k_m3_m6 <- cl_m3 / vc_m3
    k23_m3 <- q_m3 / vc_m3
    k32_m3 <- q_m3 / vp_m3
    k_m6_elim <- cl_m6 / vc_m6

    # --- ODE system (amounts in nmol) ---
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(central) <- ktr * transit3 + k32 * peripheral1 -
      (k23 + k_ivm_m1 + k_ivm_m3 + k_ivm_m6) * central
    d/dt(peripheral1) <- k23 * central - k32 * peripheral1
    d/dt(central_m1) <- k_ivm_m1 * central + k32_m1 * peripheral1_m1 -
      (k23_m1 + k_m1_m6) * central_m1
    d/dt(peripheral1_m1) <- k23_m1 * central_m1 - k32_m1 * peripheral1_m1
    d/dt(central_m3) <- k_ivm_m3 * central + k32_m3 * peripheral1_m3 -
      (k23_m3 + k_m3_m6) * central_m3
    d/dt(peripheral1_m3) <- k23_m3 * central_m3 - k32_m3 * peripheral1_m3
    d/dt(central_m6) <- k_ivm_m6 * central + k_m1_m6 * central_m1 +
      k_m3_m6 * central_m3 - k_m6_elim * central_m6

    # --- Bioavailability (dose enters depot) ---
    f(depot) <- exp(lfdepot + etalfdepot)

    # --- Whole-blood concentrations (nM) and the molar effect driver ---
    Cc <- central / vc
    Cc_m1 <- central_m1 / vc_m1
    Cc_m3 <- central_m3 / vc_m3
    Cc_m6 <- central_m6 / vc_m6
    ceff <- Cc + Cc_m1 + Cc_m3 + Cc_m6

    # --- Sigmoidal Emax mosquito mortality (Emax fixed to 1 = 100%) ---
    # del is the author's numerical guard (supplementary code DEL = 1e-5).
    del <- 1e-5
    ec50_dirus <- exp(lec50_dirus)
    rbase_dirus <- exp(lrbase_dirus)
    mortality_dirus <- rbase_dirus +
      (emax - rbase_dirus) * (ceff + del)^hill_dirus /
        ((ec50_dirus + del)^hill_dirus + (ceff + del)^hill_dirus)
    ec50_minimus <- exp(lec50_minimus)
    rbase_minimus <- exp(lrbase_minimus)
    mortality_minimus <- rbase_minimus +
      (emax - rbase_minimus) * (ceff + del)^hill_minimus /
        ((ec50_minimus + del)^hill_minimus + (ceff + del)^hill_minimus)

    # --- Residual error ---
    Cc ~ lnorm(expSd)
    Cc_m1 ~ lnorm(expSd_m1)
    Cc_m3 ~ lnorm(expSd_m3)
    Cc_m6 ~ lnorm(expSd_m6)
    mortality_dirus ~ add(addSd_mortality_dirus)
    mortality_minimus ~ add(addSd_mortality_minimus)
  })
}
