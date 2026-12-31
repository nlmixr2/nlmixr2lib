Lorenzutti_2021_marbofloxacin_goat_pk <- function() {
  description <- paste(
    "Veterinary (goat, Anglo-Nubian lactating with unilateral subclinical mastitis).",
    "Five-compartment population pharmacokinetic model for free marbofloxacin",
    "in serum and milk from paired healthy and coagulase-negative staphylococci",
    "(CNS)-infected mammary glands after intramuscular dosing at 10 mg/kg/24 h",
    "for five days (n = 7 goats; Monolix Suite 2020R1). Structural model:",
    "intramuscular depot feeding a two-compartment disposition (central and",
    "peripheral1) with two parallel bidirectional mammary-gland milk",
    "compartments (milk_healthy and milk_infected). Context-sensitive",
    "time-varying disposition across the five 24 h dosing occasions is encoded",
    "via categorical occasion effects (days 2-5 vs day 1 reference) on ka, cl,",
    "q, q_milk_healthy and v_milk_healthy, plus an exponential effect of",
    "healthy-gland daily milk production rate (MILK_PRODUCTION_RATE_HEALTHY) on",
    "vc. Inter-individual variability and 5-occasion inter-occasion variability",
    "are carried on all nine PK parameters, with separate proportional residual",
    "errors for serum, healthy-gland milk and infected-gland milk. Every-24-h",
    "milking emptying of milk_healthy and milk_infected is represented via",
    "per-compartment replacement events (evid = 5, amt = 0) in the event table",
    "rather than inside model(). Sibling models in the same paper:",
    "Lorenzutti_2021_marbofloxacin_invitro_tkc (in vitro time-kill PD) and",
    "Lorenzutti_2021_marbofloxacin_pkpd_index (exposure-response sigmoid Imax)."
  )
  reference <- paste(
    "Lorenzutti AM, Vico JP, Serrano-Rodriguez JM, Himelfarb MA,",
    "San Andres-Larrea MI, de Lucas-Burneo JJ, Litterio NJ.",
    "PK/PD Analysis by Nonlinear Mixed-Effects Modeling of a Marbofloxacin Dose",
    "Regimen for Treatment of Goat Mastitis Produced by Coagulase-Negative",
    "Staphylococci. Animals (Basel). 2021;11(11):3098.",
    "doi:10.3390/ani11113098. PMID: 34827830. PMCID: PMC8614466.",
    "Structural diagram: Figure 1 and Section 2.3; final parameter estimates:",
    "Table 2 (note: clearance units printed as mL*kg^-1*h^-1 in Table 2 are",
    "L*kg^-1*h^-1 by dimensional analysis and Table 3 / Figure 5 validation).",
    sep = " "
  )
  vignette <- "Lorenzutti_2021_marbofloxacin"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte = "marbofloxacin",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "marbofloxacin",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "marbofloxacin",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    milk_healthy = list(
      analyte = "marbofloxacin",
      units = "mg/kg",
      specimen = "milk",
      verified = TRUE
    ),
    milk_infected = list(
      analyte = "marbofloxacin",
      units = "mg/kg",
      specimen = "milk",
      verified = TRUE
    )
  )

  covariateData <- list(
    OCC = list(
      description = "Integer dosing occasion / treatment day indicator (1 to 5, one 24 h administration interval per occasion)",
      units = "(count)",
      type = "categorical",
      reference_category = "1 (day 1, first 24 h administration interval)",
      notes = paste(
        "Lorenzutti 2021 Section 2.3 defines each 24 h administration interval",
        "of the 5-day regimen as a separate occasion (days 1-5). OCC drives both",
        "the 5-occasion inter-occasion variability on all nine PK parameters and",
        "the categorical day-of-treatment fixed effects on ka, cl, q,",
        "q_milk_healthy and v_milk_healthy (Table 2: DAY_2 to DAY_5 vs DAY_1)."
      ),
      source_name = "DAY (Table 2 DAY_2..DAY_5; each 24 h dosing interval = one occasion)"
    ),
    MILK_PRODUCTION_RATE_HEALTHY = list(
      description = "Daily milk production rate of the healthy (uninfected) mammary gland",
      units = "L/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Cohort baseline mean +/- SD: 0.26 +/- 0.15 L/day (Lorenzutti 2021",
        "Table 1, Healthy Gland). Enters vc via the uncentered exponential form",
        "exp(beta * MILK_PRODUCTION_RATE_HEALTHY) per Section 2.3 and Table 2",
        "(beta_V1_VOL_HEALTHY = 0.543)."
      ),
      source_name = "VOL_HEALTHY (Table 2: beta_V1_VOL_HEALTHY)"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Cohort mean +/- SD 39.46 +/- 5.43 kg (Section 2.1). Screened in Section 2.3; not retained (clearances and volumes are already normalised per kg body weight)."
    ),
    AGE = list(
      description = "Age",
      units = "year",
      type = "continuous",
      reference_category = NULL,
      notes = "Cohort mean +/- SD 3.79 +/- 0.76 years (Section 2.1). Screened in Section 2.3; not retained."
    ),
    MILK_PRODUCTION_RATE_INFECTED = list(
      description = "Daily milk production rate of the infected (mastitic) mammary gland",
      units = "L/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Cohort baseline mean +/- SD 0.12 +/- 0.15 L/day (Table 1, Infected Gland). Screened alongside total milk production (0.38 +/- 0.23 L/day) in Section 2.3; not retained."
    )
  )

  population <- list(
    species = "goat (Anglo-Nubian, lactating female with unilateral subclinical CNS mastitis)",
    n_subjects = 7L,
    n_studies = 1L,
    age_mean_sd = "3.79 +/- 0.76 years",
    weight_mean_sd = "39.46 +/- 5.43 kg",
    sex_female_pct = 100,
    disease_state = "Unilateral subclinical mastitis produced by coagulase-negative staphylococci (CNS; CMT >= 2, culture-positive; contralateral mammary gland healthy as control)",
    dose_range = "Marbofloxacin 10 mg/kg/24 h intramuscularly for 5 days",
    milk_production_baseline = "Total 0.38 +/- 0.23 L/day; healthy gland 0.26 +/- 0.15 L/day; infected gland 0.12 +/- 0.15 L/day (Table 1)",
    regions = "Argentina (Catholic University of Cordoba; CBBA.08.2014.UCC)",
    notes = paste(
      "Free marbofloxacin concentrations in serum (fu = 0.73) and milk (fu = 0.71)",
      "were assayed by HPLC-UV (LLOQ 0.025 ug/mL, Section 2.2) and modelled in",
      "Monolix Suite 2020R1. Blood was sampled at 10, 20, 30, 45 min and 1, 1.5,",
      "2, 4, 6, 8, 10, 12, 24 h on days 1, 3, 5 (and 30, 45 min, 1, 2, 10, 24 h",
      "on days 2, 4); milk from each gland at 1, 2, 4, 6, 8, 10, 12, 24 h on",
      "days 1, 3, 5 (and 1, 2, 10, 24 h on days 2, 4). Goats were milked every 24 h."
    )
  )

  ini({
    # =====================================================================
    # Structural PK parameters -- Lorenzutti 2021 Table 2 (day 1 reference)
    # Note: Table 2 prints Clpop, Qpop, QMHpop, QMIpop units as mL*kg^-1*h^-1,
    # a 1000-fold typographic unit error; dimensional analysis against V in
    # L/kg, dose = 10 mg/kg, Table 3 fAUC/MIC, and Figure 5 confirms L/h/kg.
    # =====================================================================
    lka              <- log(10.8);   label("Intramuscular absorption rate constant on day 1 (1/h)")                                          # Table 2: Kapop = 10.8 h-1 (RSE 14.9%)
    lcl              <- log(0.237);  label("Apparent clearance of free marbofloxacin on day 1 (L/h/kg)")                                     # Table 2: Clpop = 0.237 (RSE 10.1%; printed mL/kg/h, confirmed L/h/kg)
    lvc              <- log(0.953);  label("Apparent central volume of distribution of free marbofloxacin (L/kg)")                           # Table 2: V1pop = 0.953 L/kg (RSE 22.3%)
    lq               <- log(0.0412); label("Apparent intercompartmental clearance to peripheral1 on day 1 (L/h/kg)")                         # Table 2: Qpop = 0.0412 (RSE 28.3%; printed mL/kg/h, confirmed L/h/kg)
    lvp              <- log(1.53);   label("Apparent peripheral volume of distribution (L/kg)")                                              # Table 2: V2pop = 1.53 L/kg (RSE 20.1%)
    lq_milk_healthy  <- log(0.0239); label("Apparent intercompartmental clearance to healthy mammary gland milk on day 1 (L/h/kg)")          # Table 2: QMHpop = 0.0239 (RSE 31.8%; printed mL/kg/h, confirmed L/h/kg)
    lv_milk_healthy  <- log(0.0436); label("Apparent volume of distribution of healthy mammary gland milk on day 1 (L/kg)")                  # Table 2: VMHpop = 0.0436 L/kg (RSE 32%)
    lq_milk_infected <- log(0.0211); label("Apparent intercompartmental clearance to infected mammary gland milk (L/h/kg)")                  # Table 2: QMIpop = 0.0211 (RSE 19.8%; printed mL/kg/h, confirmed L/h/kg)
    lv_milk_infected <- log(0.05);   label("Apparent volume of distribution of infected mammary gland milk (L/kg)")                          # Table 2: VMIpop = 0.05 L/kg (RSE 17%)

    # =====================================================================
    # Covariate effects -- Lorenzutti 2021 Table 2
    # General form (Section 2.3): theta_i = theta_pop * exp(beta * COV) * exp(eta)
    # =====================================================================
    cov_occ2_ka <- 1.45;   label("Log-scale shift in ka on treatment day 2 vs day 1 (unitless)")  # Table 2: beta_ka_DAY_2 = 1.45 (RSE 12.1%)
    cov_occ3_ka <- -0.224; label("Log-scale shift in ka on treatment day 3 vs day 1 (unitless)")  # Table 2: beta_ka_DAY_3 = -0.224 (RSE 69.4%)
    cov_occ4_ka <- -1.21;  label("Log-scale shift in ka on treatment day 4 vs day 1 (unitless)")  # Table 2: beta_ka_DAY_4 = -1.21 (RSE 13.1%)
    cov_occ5_ka <- -0.44;  label("Log-scale shift in ka on treatment day 5 vs day 1 (unitless)")  # Table 2: beta_ka_DAY_5 = -0.44 (RSE 34.5%)

    cov_occ2_cl <- -0.117; label("Log-scale shift in cl on treatment day 2 vs day 1 (unitless)")  # Table 2: beta_Cl_DAY_2 = -0.117 (RSE 58.6%)
    cov_occ3_cl <- 0.0702; label("Log-scale shift in cl on treatment day 3 vs day 1 (unitless)")  # Table 2: beta_Cl_DAY_3 = 0.0702 (RSE 91.7%)
    cov_occ4_cl <- 0.166;  label("Log-scale shift in cl on treatment day 4 vs day 1 (unitless)")  # Table 2: beta_Cl_DAY_4 = 0.166 (RSE 37.6%)
    cov_occ5_cl <- 0.29;   label("Log-scale shift in cl on treatment day 5 vs day 1 (unitless)")  # Table 2: beta_Cl_DAY_5 = 0.29 (RSE 20.4%)

    cov_milk_production_rate_healthy_vc <- 0.543; label("Exponential effect of healthy mammary gland daily milk production rate on vc (day/L)")  # Table 2: beta_V1_VOL_HEALTHY = 0.543 (RSE 36.9%)

    cov_occ2_q <- -0.976; label("Log-scale shift in q on treatment day 2 vs day 1 (unitless)")  # Table 2: beta_Q_DAY_2 = -0.976 (RSE 32%)
    cov_occ3_q <- -1.01;  label("Log-scale shift in q on treatment day 3 vs day 1 (unitless)")  # Table 2: beta_Q_DAY_3 = -1.01 (RSE 31.3%)
    cov_occ4_q <- -0.561; label("Log-scale shift in q on treatment day 4 vs day 1 (unitless)")  # Table 2: beta_Q_DAY_4 = -0.561 (RSE 54.3%)
    cov_occ5_q <- -0.467; label("Log-scale shift in q on treatment day 5 vs day 1 (unitless)")  # Table 2: beta_Q_DAY_5 = -0.467 (RSE 63.8%)

    cov_occ2_q_milk_healthy <- 0.306;  label("Log-scale shift in q_milk_healthy on treatment day 2 vs day 1 (unitless)")  # Table 2: beta_QMH_DAY_2 = 0.306 (RSE 104%)
    cov_occ3_q_milk_healthy <- -0.409; label("Log-scale shift in q_milk_healthy on treatment day 3 vs day 1 (unitless)")  # Table 2: beta_QMH_DAY_3 = -0.409 (RSE 70.8%)
    cov_occ4_q_milk_healthy <- 0.781;  label("Log-scale shift in q_milk_healthy on treatment day 4 vs day 1 (unitless)")  # Table 2: beta_QMH_DAY_4 = 0.781 (RSE 39.1%)
    cov_occ5_q_milk_healthy <- 0.864;  label("Log-scale shift in q_milk_healthy on treatment day 5 vs day 1 (unitless)")  # Table 2: beta_QMH_DAY_5 = 0.864 (RSE 33.7%)

    cov_occ2_v_milk_healthy <- 0.102; label("Log-scale shift in v_milk_healthy on treatment day 2 vs day 1 (unitless)")  # Table 2: beta_VMH_DAY_2 = 0.102 (RSE 283%)
    cov_occ3_v_milk_healthy <- 0.311; label("Log-scale shift in v_milk_healthy on treatment day 3 vs day 1 (unitless)")  # Table 2: beta_VMH_DAY_3 = 0.311 (RSE 79.1%)
    cov_occ4_v_milk_healthy <- 0.84;  label("Log-scale shift in v_milk_healthy on treatment day 4 vs day 1 (unitless)")  # Table 2: beta_VMH_DAY_4 = 0.84 (RSE 29.8%)
    cov_occ5_v_milk_healthy <- 1.15;  label("Log-scale shift in v_milk_healthy on treatment day 5 vs day 1 (unitless)")  # Table 2: beta_VMH_DAY_5 = 1.15 (RSE 21.3%)

    # =====================================================================
    # Inter-individual variability -- Lorenzutti 2021 Table 2
    # Monolix reports omega as log-scale SD; variances here are omega^2.
    # =====================================================================
    etalka              ~ 0.064009  # Table 2: IIV Kapop SD = 0.253 (RSE 34.2%); variance = 0.253^2
    etalcl              ~ 0.055225  # Table 2: IIV Clpop SD = 0.235 (RSE 27.8%); variance = 0.235^2
    etalvc              ~ 0.299209  # Table 2: IIV V1pop SD = 0.547 (RSE 26.9%); variance = 0.547^2
    etalq               ~ 0.01      # Table 2: IIV Qpop SD = 0.1 (RSE 94.7%); variance = 0.1^2
    etalvp              ~ 0.276676  # Table 2: IIV V2pop SD = 0.526 (RSE 27.4%); variance = 0.526^2
    etalq_milk_healthy  ~ 0.248004  # Table 2: IIV QMHpop SD = 0.498 (RSE 30.1%); variance = 0.498^2
    etalv_milk_healthy  ~ 0.323761  # Table 2: IIV VMHpop SD = 0.569 (RSE 27.2%); variance = 0.569^2
    etalq_milk_infected ~ 0.244036  # Table 2: IIV QMIpop SD = 0.494 (RSE 30.1%); variance = 0.494^2
    etalv_milk_infected ~ 0.190969  # Table 2: IIV VMIpop SD = 0.437 (RSE 28.1%); variance = 0.437^2

    # =====================================================================
    # Inter-occasion variability across 5 daily dosing occasions -- Table 2
    # Monolix reports gamma as log-scale SD; shared variance across occasions
    # 1-5 encoded with occasion 1 estimated and occasions 2-5 fixed to same value.
    # =====================================================================
    etaiov_ka_1 ~ 0.0576         # Table 2: IOV Kapop SD = 0.24 (RSE 18.8%); variance = 0.24^2
    etaiov_ka_2 ~ fixed(0.0576)  # Table 2: IOV Kapop occasion 2 shared variance
    etaiov_ka_3 ~ fixed(0.0576)  # Table 2: IOV Kapop occasion 3 shared variance
    etaiov_ka_4 ~ fixed(0.0576)  # Table 2: IOV Kapop occasion 4 shared variance
    etaiov_ka_5 ~ fixed(0.0576)  # Table 2: IOV Kapop occasion 5 shared variance

    etaiov_cl_1 ~ 0.00574564         # Table 2: IOV Clpop SD = 0.0758 (RSE 25%); variance = 0.0758^2
    etaiov_cl_2 ~ fixed(0.00574564)  # Table 2: IOV Clpop occasion 2 shared variance
    etaiov_cl_3 ~ fixed(0.00574564)  # Table 2: IOV Clpop occasion 3 shared variance
    etaiov_cl_4 ~ fixed(0.00574564)  # Table 2: IOV Clpop occasion 4 shared variance
    etaiov_cl_5 ~ fixed(0.00574564)  # Table 2: IOV Clpop occasion 5 shared variance

    etaiov_vc_1 ~ 0.005041         # Table 2: IOV V1pop SD = 0.071 (RSE 18.4%); variance = 0.071^2
    etaiov_vc_2 ~ fixed(0.005041)  # Table 2: IOV V1pop occasion 2 shared variance
    etaiov_vc_3 ~ fixed(0.005041)  # Table 2: IOV V1pop occasion 3 shared variance
    etaiov_vc_4 ~ fixed(0.005041)  # Table 2: IOV V1pop occasion 4 shared variance
    etaiov_vc_5 ~ fixed(0.005041)  # Table 2: IOV V1pop occasion 5 shared variance

    etaiov_q_1 ~ 0.033124         # Table 2: IOV Qpop SD = 0.182 (RSE 37.4%); variance = 0.182^2
    etaiov_q_2 ~ fixed(0.033124)  # Table 2: IOV Qpop occasion 2 shared variance
    etaiov_q_3 ~ fixed(0.033124)  # Table 2: IOV Qpop occasion 3 shared variance
    etaiov_q_4 ~ fixed(0.033124)  # Table 2: IOV Qpop occasion 4 shared variance
    etaiov_q_5 ~ fixed(0.033124)  # Table 2: IOV Qpop occasion 5 shared variance

    etaiov_vp_1 ~ 0.022801         # Table 2: IOV V2pop SD = 0.151 (RSE 17.7%); variance = 0.151^2
    etaiov_vp_2 ~ fixed(0.022801)  # Table 2: IOV V2pop occasion 2 shared variance
    etaiov_vp_3 ~ fixed(0.022801)  # Table 2: IOV V2pop occasion 3 shared variance
    etaiov_vp_4 ~ fixed(0.022801)  # Table 2: IOV V2pop occasion 4 shared variance
    etaiov_vp_5 ~ fixed(0.022801)  # Table 2: IOV V2pop occasion 5 shared variance

    etaiov_q_milk_healthy_1 ~ 0.1089         # Table 2: IOV QMHpop SD = 0.33 (RSE 18%); variance = 0.33^2
    etaiov_q_milk_healthy_2 ~ fixed(0.1089)  # Table 2: IOV QMHpop occasion 2 shared variance
    etaiov_q_milk_healthy_3 ~ fixed(0.1089)  # Table 2: IOV QMHpop occasion 3 shared variance
    etaiov_q_milk_healthy_4 ~ fixed(0.1089)  # Table 2: IOV QMHpop occasion 4 shared variance
    etaiov_q_milk_healthy_5 ~ fixed(0.1089)  # Table 2: IOV QMHpop occasion 5 shared variance

    etaiov_v_milk_healthy_1 ~ 0.00065536         # Table 2: IOV VMHpop SD = 0.0256 (RSE 243%); variance = 0.0256^2
    etaiov_v_milk_healthy_2 ~ fixed(0.00065536)  # Table 2: IOV VMHpop occasion 2 shared variance
    etaiov_v_milk_healthy_3 ~ fixed(0.00065536)  # Table 2: IOV VMHpop occasion 3 shared variance
    etaiov_v_milk_healthy_4 ~ fixed(0.00065536)  # Table 2: IOV VMHpop occasion 4 shared variance
    etaiov_v_milk_healthy_5 ~ fixed(0.00065536)  # Table 2: IOV VMHpop occasion 5 shared variance

    etaiov_q_milk_infected_1 ~ 0.101124         # Table 2: IOV QMIpop SD = 0.318 (RSE 17.5%); variance = 0.318^2
    etaiov_q_milk_infected_2 ~ fixed(0.101124)  # Table 2: IOV QMIpop occasion 2 shared variance
    etaiov_q_milk_infected_3 ~ fixed(0.101124)  # Table 2: IOV QMIpop occasion 3 shared variance
    etaiov_q_milk_infected_4 ~ fixed(0.101124)  # Table 2: IOV QMIpop occasion 4 shared variance
    etaiov_q_milk_infected_5 ~ fixed(0.101124)  # Table 2: IOV QMIpop occasion 5 shared variance

    etaiov_v_milk_infected_1 ~ 0.00046225         # Table 2: IOV VMIpop SD = 0.0215 (RSE 833%); variance = 0.0215^2
    etaiov_v_milk_infected_2 ~ fixed(0.00046225)  # Table 2: IOV VMIpop occasion 2 shared variance
    etaiov_v_milk_infected_3 ~ fixed(0.00046225)  # Table 2: IOV VMIpop occasion 3 shared variance
    etaiov_v_milk_infected_4 ~ fixed(0.00046225)  # Table 2: IOV VMIpop occasion 4 shared variance
    etaiov_v_milk_infected_5 ~ fixed(0.00046225)  # Table 2: IOV VMIpop occasion 5 shared variance

    # =====================================================================
    # Proportional residual error -- Lorenzutti 2021 Section 2.3 & Table 2
    # Section 2.3 labels serum, healthy milk, infected milk as b1, b2, b3;
    # Table 2 prints Monolix observation slots b2, b3, b4 in the same order.
    # =====================================================================
    propSd                <- 0.253; label("Proportional residual error for serum free marbofloxacin (fraction)")                   # Table 2: b2 = 0.253 (0.00763)
    propSd_Cmilk_healthy  <- 0.233; label("Proportional residual error for healthy mammary gland milk free marbofloxacin (fraction)")  # Table 2: b3 = 0.233 (0.0745)
    propSd_Cmilk_infected <- 0.201; label("Proportional residual error for infected mammary gland milk free marbofloxacin (fraction)") # Table 2: b4 = 0.201 (0.043)
  })

  model({
    # 1. Occasion indicators (days 1-5) and inter-occasion variability
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)

    iov_ka              <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 + oc3 * etaiov_ka_3 + oc4 * etaiov_ka_4 + oc5 * etaiov_ka_5
    iov_cl              <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3 + oc4 * etaiov_cl_4 + oc5 * etaiov_cl_5
    iov_vc              <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2 + oc3 * etaiov_vc_3 + oc4 * etaiov_vc_4 + oc5 * etaiov_vc_5
    iov_q               <- oc1 * etaiov_q_1 + oc2 * etaiov_q_2 + oc3 * etaiov_q_3 + oc4 * etaiov_q_4 + oc5 * etaiov_q_5
    iov_vp              <- oc1 * etaiov_vp_1 + oc2 * etaiov_vp_2 + oc3 * etaiov_vp_3 + oc4 * etaiov_vp_4 + oc5 * etaiov_vp_5
    iov_q_milk_healthy  <- oc1 * etaiov_q_milk_healthy_1 + oc2 * etaiov_q_milk_healthy_2 + oc3 * etaiov_q_milk_healthy_3 + oc4 * etaiov_q_milk_healthy_4 + oc5 * etaiov_q_milk_healthy_5
    iov_v_milk_healthy  <- oc1 * etaiov_v_milk_healthy_1 + oc2 * etaiov_v_milk_healthy_2 + oc3 * etaiov_v_milk_healthy_3 + oc4 * etaiov_v_milk_healthy_4 + oc5 * etaiov_v_milk_healthy_5
    iov_q_milk_infected <- oc1 * etaiov_q_milk_infected_1 + oc2 * etaiov_q_milk_infected_2 + oc3 * etaiov_q_milk_infected_3 + oc4 * etaiov_q_milk_infected_4 + oc5 * etaiov_q_milk_infected_5
    iov_v_milk_infected <- oc1 * etaiov_v_milk_infected_1 + oc2 * etaiov_v_milk_infected_2 + oc3 * etaiov_v_milk_infected_3 + oc4 * etaiov_v_milk_infected_4 + oc5 * etaiov_v_milk_infected_5

    # 2. Individual PK parameters (Section 2.3 covariate equation)
    ka <- exp(
      lka +
        oc2 * cov_occ2_ka + oc3 * cov_occ3_ka + oc4 * cov_occ4_ka + oc5 * cov_occ5_ka +
        etalka + iov_ka
    )
    cl <- exp(
      lcl +
        oc2 * cov_occ2_cl + oc3 * cov_occ3_cl + oc4 * cov_occ4_cl + oc5 * cov_occ5_cl +
        etalcl + iov_cl
    )
    vc <- exp(
      lvc +
        cov_milk_production_rate_healthy_vc * MILK_PRODUCTION_RATE_HEALTHY +
        etalvc + iov_vc
    )
    q <- exp(
      lq +
        oc2 * cov_occ2_q + oc3 * cov_occ3_q + oc4 * cov_occ4_q + oc5 * cov_occ5_q +
        etalq + iov_q
    )
    vp <- exp(lvp + etalvp + iov_vp)
    q_milk_healthy <- exp(
      lq_milk_healthy +
        oc2 * cov_occ2_q_milk_healthy + oc3 * cov_occ3_q_milk_healthy +
        oc4 * cov_occ4_q_milk_healthy + oc5 * cov_occ5_q_milk_healthy +
        etalq_milk_healthy + iov_q_milk_healthy
    )
    v_milk_healthy <- exp(
      lv_milk_healthy +
        oc2 * cov_occ2_v_milk_healthy + oc3 * cov_occ3_v_milk_healthy +
        oc4 * cov_occ4_v_milk_healthy + oc5 * cov_occ5_v_milk_healthy +
        etalv_milk_healthy + iov_v_milk_healthy
    )
    q_milk_infected <- exp(lq_milk_infected + etalq_milk_infected + iov_q_milk_infected)
    v_milk_infected <- exp(lv_milk_infected + etalv_milk_infected + iov_v_milk_infected)

    # 3. Micro-rate constants (1/h)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k1_mh <- q_milk_healthy / vc
    kmh_1 <- q_milk_healthy / v_milk_healthy
    k1_mi <- q_milk_infected / vc
    kmi_1 <- q_milk_infected / v_milk_infected

    # 4. ODE system (Figure 1). Every-24-h milking emptying of milk_healthy
    #    and milk_infected is supplied in the event table via replacement
    #    events (evid = 5, amt = 0) on those two compartments.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central -
      k12 * central + k21 * peripheral1 -
      k1_mh * central + kmh_1 * milk_healthy -
      k1_mi * central + kmi_1 * milk_infected
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(milk_healthy) <- k1_mh * central - kmh_1 * milk_healthy
    d/dt(milk_infected) <- k1_mi * central - kmi_1 * milk_infected

    # 5. Free marbofloxacin concentrations (mg/kg / (L/kg) = mg/L = ug/mL)
    Cc <- central / vc
    Cmilk_healthy <- milk_healthy / v_milk_healthy
    Cmilk_infected <- milk_infected / v_milk_infected

    Cc ~ prop(propSd)
    Cmilk_healthy ~ prop(propSd_Cmilk_healthy)
    Cmilk_infected ~ prop(propSd_Cmilk_infected)
  })
}
