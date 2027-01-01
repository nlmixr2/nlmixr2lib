Poels_2021_dacomitinib_osimertinib <- function() {
  description <- paste(
    "Human PK with in vitro (PC9 NSCLC cell lines) PD.",
    "Tumour clonal-evolution model of dacomitinib + osimertinib combination",
    "therapy in EGFR-mutant non-small cell lung cancer (Poels 2021). Two oral",
    "population PK models (dacomitinib: first-order absorption into a central",
    "compartment, one-way transfer to a second compartment from which it is",
    "eliminated, as coded by the authors; osimertinib: one-compartment parent",
    "arm of the Brown 2017 model) drive the expected cell counts of four tumour",
    "clones (drug-sensitive exon 19 deletion, T790M, NRAS Q61K and C797S) of a",
    "multi-type birth-death branching process. Each clone's net growth rate is",
    "an inverse-logit dose-response landscape in log(1 + concentration) fitted",
    "to PC9-derived cell-line growth rates; birth rate = net growth + constant",
    "death rate; resistant clones arise from sensitive cells at a per-division",
    "mutation probability. Covariate equations and reference values (70 kg,",
    "albumin 4 g/dL) follow the authors' published code."
  )
  reference <- paste(
    "Poels KE, Schoenfeld AJ, Makhnin A, Tobi Y, Wang Y, Frisco-Cabanos H,",
    "Chakrabarti S, Shi M, Napoli C, McDonald TO, Tan W, Hata A, Weinrich SL,",
    "Yu HA, Michor F. Identification of optimal dosing schedules of",
    "dacomitinib and osimertinib for a phase I/II trial in advanced",
    "EGFR-mutant non-small cell lung cancer. Nat Commun. 2021;12(1):3697.",
    "doi:10.1038/s41467-021-23912-4.",
    "Model code and dacomitinib population PK estimates: authors' repository",
    "https://github.com/Michorlab/NSCLC_OsimDacoOptimization (commit f3efc77).",
    "Osimertinib PK: Brown K et al. Br J Clin Pharmacol. 2017;83(6):1216-1226.",
    "doi:10.1111/bcp.13223.",
    sep = " "
  )
  vignette <- "Poels_2021_dacomitinib_osimertinib"
  paper_specific_parameters <- c(
    "lin0_sens",
    "lin_dac_sens",
    "lin_osi_sens",
    "lin_dacosi_sens",
    "gmin_sens",
    "gmax_sens",
    "lin0_t790m",
    "lin_dac_t790m",
    "lin_osi_t790m",
    "gmin_t790m",
    "gmax_t790m",
    "lin0_nras",
    "lin_dac_nras",
    "gmin_nras",
    "gmax_nras",
    "lin0_c797s",
    "lin_dac_c797s",
    "lin_osi_c797s",
    "gmin_c797s",
    "gmax_c797s",
    "cells_per_cm3",
    "f_t790m0",
    "f_nras0",
    "f_c797s0"
  )

  units <- list(time = "h", dosing = "mg", concentration = "nmol/L", tumor = "cells")
  dosing <- c("depot", "depot_osimertinib")

  # The four tumour clones are per-paper states of the branching process;
  # no registered compartment names a resistance-mechanism clone.
  paper_specific_compartments <- c("cells_sens", "cells_t790m", "cells_nras", "cells_c797s")

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effects on dacomitinib CL (0.75) and osimertinib CL (0.56) and",
        "V (0.65), all with reference 70 kg as in the authors' fixedPKparams()",
        "(Code/fixedPKparameters.R). Brown 2017 centres the osimertinib",
        "effects on 62 kg; the authors re-centred them on 70 kg. The paper's",
        "main simulations use the median 70 kg (Results, 'median is 70 kg')",
        "and a 90 kg sensitivity analysis."
      ),
      source_name = "weight"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The authors' code takes albumin in g/dL with reference 4 g/dL for",
        "both drugs (dacomitinib CL exponent 0.543; osimertinib V exponent",
        "1.33); converted inside model() via alb_gdl <- ALB / 10. Brown 2017",
        "centres the osimertinib effect on 39 g/L; the authors used 4 g/dL."
      ),
      source_name = "albumin"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-volunteer indicator (1 = healthy volunteer, 0 = NSCLC patient)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NSCLC patient)",
      notes = "Factor (1 + 0.44) on osimertinib CL (Brown 2017; authors' fixedPKparams()). Always 0 in the paper's simulations.",
      source_name = "healthy"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Factor (1 - 0.115) on dacomitinib CL (Pfizer dacomitinib population PK model in the authors' repository). Default in the authors' code: 0.",
      source_name = "female"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator (1 = Asian, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian)",
      notes = paste(
        "Factor (1 + 0.085) on dacomitinib CL. The authors' code sums the",
        "Asian-other, Chinese and Japanese indicators into this exponent. The",
        "Brown 2017 race effects act only on AZ5104 clearance, which this",
        "model does not carry. Default in the authors' code: 0."
      ),
      source_name = "asianOther + asianChinese + asianJapanese"
    ),
    CONMED_CYP2D6_INH = list(
      description = "Concomitant CYP2D6 inhibitor indicator (1 = co-administered, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no CYP2D6 inhibitor)",
      notes = paste(
        "Factor (1 - 0.33) on dacomitinib CL. The Pfizer model document in",
        "the authors' repository defines it as 'equal to 1 if the subject",
        "received concomitant treatment' with a CYP2D6 inhibitor and does not",
        "list the agents or inhibitor strengths. Default in the authors' code: 0."
      ),
      source_name = "concomitant"
    ),
    TUM_EGFR_MUT = list(
      description = "Tumour EGFR mutation indicator (1 = EGFR-mutant, 0 = EGFR wild type)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (EGFR wild type)",
      notes = paste(
        "Dacomitinib CL factor (1 + 0.093) when 1 and (1 - 0.046) when 0, as",
        "coded by the authors ((1 + .093)^egfr * (1 - .046)^(1 - egfr)). The",
        "Pfizer model also has an 'EGFR status unknown' category (both",
        "indicators 0), which the authors' code does not represent. Default in",
        "the authors' code and in every simulation of the paper: 1."
      ),
      source_name = "egfr"
    ),
    AST = list(
      description = "Baseline aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect (1 + 0.002 * (AST - 22)) on dacomitinib CL. Default in the authors' code: 22 U/L.",
      source_name = "bat (BAST)"
    ),
    FED = list(
      description = "Fed-state indicator at dosing (1 = fed, 0 = fasted)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = "Factor (1 + 0.227) on dacomitinib ka. Default in the authors' code: 0.",
      source_name = "food"
    ),
    TUM_SLD = list(
      description = "Baseline sum of longest tumour diameters, used as the diameter of a spherical tumour",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Initial tumour cell number = (4/3) * pi * (diameter/2)^3 * cells per",
        "cm^3, with diameter = TUM_SLD / 10 cm (Methods, Eq. 6). The paper",
        "samples BSLD per patient from N(7.5 cm, 39 cm^2) truncated at 1 cm",
        "(Methods, Eq. 5; median 7.5 cm = 75 mm)."
      ),
      source_name = "BSLD"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "dacomitinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "dacomitinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dacomitinib", units = "mg", specimen = "not applicable", verified = TRUE),
    depot_osimertinib = list(analyte = "osimertinib", units = "mg", specimen = "administration site", verified = TRUE),
    central_osimertinib = list(analyte = "osimertinib", units = "mg", specimen = "plasma", verified = TRUE),
    cells_sens = list(
      analyte = "EGFR exon 19 deletion tumour cells sensitive to both drugs (PC9)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    cells_t790m = list(
      analyte = "EGFR exon 19 deletion + T790M tumour cells (PC9-DRH)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    cells_nras = list(
      analyte = "NRAS Q61K tumour cells (PC9R-NRAS)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    cells_c797s = list(
      analyte = "EGFR exon 19 deletion + C797S tumour cells (PC9 C797S)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "human (PK, simulated NSCLC patients) + in vitro (PC9-derived NSCLC cell lines, PD)",
    n_subjects = NA,
    disease_state = "Advanced EGFR-mutant non-small cell lung cancer, treatment-naive to EGFR TKIs (simulated patients).",
    dose_range = paste(
      "Simulated schedules: dacomitinib 15 mg QD/BID/TID, 30 mg QD or 45 mg QD",
      "with osimertinib 40 mg QD/BID or 80 mg QD/BID, oral."
    ),
    pk_sources = paste(
      "Dacomitinib: Pfizer population PK model (final estimates in the",
      "authors' repository; reviewed in the FDA Vizimpro NDA multi-disciplinary",
      "review). Osimertinib: Brown 2017 (780 subjects: 748 NSCLC patients from",
      "AURA/AURA2 and 32 healthy volunteers)."
    ),
    pd_data = paste(
      "CellTiter-Glo growth rates at 24/48/72 h of PC9 (exon 19 del),",
      "PC9-DRH (T790M), PC9R-NRAS (NRAS Q61K) and PC9 C797S cells under 12",
      "osimertinib (0-1000 nM) and 11 dacomitinib (0-250 nM) concentrations",
      "(Supplementary Table S1)."
    ),
    notes = paste(
      "The phase I trial in the paper (n = 22; 68% female; median age 65",
      "years) tested the model-derived schedule for tolerability and was not",
      "used to fit or evaluate the model."
    )
  )

  ini({
    # Dacomitinib PK (Pfizer final model, 'Population Modeling Estimates for
    # Dacomitinib' in the authors' repository, Data from Scott/Dacomitinib/).
    lka <- log(0.067); label("Dacomitinib absorption rate constant, fasted (1/h)") # Pfizer table theta_ka = 0.067 1/h; system.txt kad = 0.067
    lcl <- log(19.952); label("Dacomitinib clearance at 70 kg, albumin 4 g/dL, AST 22 U/L, male, non-Asian, EGFR covariate factor excluded (L/h)") # Pfizer table theta_CL = 19.952 L/h
    lvc <- log(899.371); label("Dacomitinib volume of the absorption compartment, V2 (L)") # Pfizer table theta_V2 = 899.371 L; system.txt V2d
    lq <- log(17.32); label("Dacomitinib transfer clearance from V2 to V3 (L/h)") # Pfizer table theta_Q = 17.320 L/h; system.txt Qd
    lvp <- log(908.308); label("Dacomitinib volume of the eliminating compartment, V3 (L)") # Pfizer table theta_V3 = 908.308 L; system.txt V3d

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of weight on dacomitinib CL (unitless)") # Pfizer equation (BWT/70)^0.75; fixedPKparams() (weight/70)^.75
    cov_sexf_cl <- -0.115; label("Female effect on dacomitinib CL, factor (1 + e) (unitless)") # Pfizer table theta_Female on CL = -0.115
    cov_asian_cl <- 0.085; label("Asian effect on dacomitinib CL, factor (1 + e) (unitless)") # Pfizer table theta_Asian on CL = 0.085
    cov_cyp2d6inh_cl <- -0.330; label("CYP2D6-inhibitor effect on dacomitinib CL, factor (1 + e) (unitless)") # Pfizer table theta_CYP2D6 inhibition on CL = -0.330
    cov_egfrmut_cl <- 0.093; label("EGFR-mutant effect on dacomitinib CL, factor (1 + e) (unitless)") # Pfizer table theta_EGFR mutant on CL = 0.093
    cov_egfrwt_cl <- -0.046; label("EGFR wild-type effect on dacomitinib CL, factor (1 + e) (unitless)") # Pfizer table theta_EGFR wild type on CL = -0.046
    cov_ast_cl <- 0.002; label("Linear effect of AST on dacomitinib CL per U/L above 22 U/L (L/U)") # Pfizer table theta_BAST on CL = 0.002
    cov_alb_cl <- 0.543; label("Power exponent of albumin on dacomitinib CL (unitless)") # Pfizer table theta_BALB on CL = 0.543
    cov_fed_ka <- 0.227; label("Food effect on dacomitinib ka, factor (1 + e) (unitless)") # Pfizer table theta_Food on ka = 0.227

    # Osimertinib PK (Brown 2017 parent arm, re-centred on 70 kg / 4 g/dL in
    # the authors' fixedPKparams(); system.txt kao).
    lka_osimertinib <- log(0.24); label("Osimertinib absorption rate constant (1/h)") # system.txt kao = 0.24 1/h (Brown 2017 Table 2 ka)
    lcl_osimertinib <- log(14.2); label("Osimertinib apparent clearance at 70 kg, NSCLC (L/h)") # fixedPKparams(): c1_osi = 14.2*(1+0.44)^healthy*(weight/70)^.56
    lvc_osimertinib <- log(986); label("Osimertinib apparent volume at 70 kg, albumin 4 g/dL (L)") # fixedPKparams(): v1_osi = 986*(albumin/4)^1.33*(weight/70)^.65
    cov_wt_cl_osimertinib <- 0.56; label("Power exponent of weight on osimertinib CL (unitless)") # fixedPKparams() (weight/70)^.56; Brown 2017 Table 2
    cov_wt_vc_osimertinib <- 0.65; label("Power exponent of weight on osimertinib V (unitless)") # fixedPKparams() (weight/70)^.65; Brown 2017 Table 2
    cov_alb_vc_osimertinib <- 1.33; label("Power exponent of albumin on osimertinib V (unitless)") # fixedPKparams() (albumin/4)^1.33; Brown 2017 Table 2
    cov_healthy_cl_osimertinib <- 0.44; label("Healthy-volunteer effect on osimertinib CL, factor (1 + e) (unitless)") # fixedPKparams() (1+0.44)^healthy; Brown 2017 Table 2

    # Tumour growth landscapes. Net growth rate g = (gmax*exp(L) + gmin) /
    # (1 + exp(L)) with L linear in transformed log(1 + concentration in nM)
    # (Methods Eq. 3; Supplementary Figs S5-S8). Coefficients are the OLS fits
    # in newFitsAndRates200229.RData of the authors' repository; gmin / gmax
    # are the minimum / maximum observed growth rate -/+ 1e-5 1/h
    # (Code/predictGrowthRates_*.R).
    lin0_sens <- 4.692787; label("Sensitive (PC9) landscape intercept (unitless)") # pc9fit (Intercept) = 4.692787
    lin_dac_sens <- -5.125853; label("Sensitive landscape coefficient of log(1 + Cdac)^(1/3) (unitless)") # pc9fit I(log(daco+1)^(1/3)) = -5.125853
    lin_osi_sens <- -2.369272; label("Sensitive landscape coefficient of log(1 + Cosi)^(1/1.5) (unitless)") # pc9fit I(log(osi+1)^(1/1.5)) = -2.369272
    lin_dacosi_sens <- 1.600963; label("Sensitive landscape interaction coefficient (unitless)") # pc9fit interaction = 1.600963
    gmin_sens <- fixed(-0.00693378496820205); label("Sensitive minimum net growth rate (1/h)") # ymin = min(Table S1 PC9) - 1e-5
    gmax_sens <- fixed(0.0250282019436544); label("Sensitive maximum net growth rate (1/h)") # ymax = max(Table S1 PC9) + 1e-5
    lkdeath_sens <- fixed(log(0.00692378496820205)); label("Sensitive constant death rate (1/h)") # dpc9 = |min PC9 growth|; Fig S4a

    lin0_t790m <- 3.8171821; label("T790M (PC9-DRH) landscape intercept (unitless)") # pc9DRHfit (Intercept) = 3.8171821
    lin_dac_t790m <- -0.8440448; label("T790M landscape coefficient of log(1 + Cdac)^(1/3) (unitless)") # pc9DRHfit I(log(daco+1)^(1/3)) = -0.8440448
    lin_osi_t790m <- -0.1486796; label("T790M landscape coefficient of log(1 + Cosi)^2 (unitless)") # pc9DRHfit I(log(osi+1)^2) = -0.1486796
    gmin_t790m <- fixed(-0.0146642984927488); label("T790M minimum net growth rate (1/h)") # yminT790M
    gmax_t790m <- fixed(0.0167628844693761); label("T790M maximum net growth rate (1/h)") # ymaxT790M
    lkdeath_t790m <- fixed(log(0.0146542984927488)); label("T790M constant death rate (1/h)") # d_t790m = |min PC9-DRH growth|

    lin0_nras <- 0.50081321; label("NRAS (PC9R-NRAS) landscape intercept (unitless)") # pc9Rfit (Intercept) = 0.50081321
    lin_dac_nras <- 0.07340286; label("NRAS landscape coefficient of log(1 + Cdac) (unitless)") # pc9Rfit I(log(daco+1)) = 0.07340286
    gmin_nras <- fixed(0.0176035822899039); label("NRAS minimum net growth rate (1/h)") # yminNRAS
    gmax_nras <- fixed(0.0243968411984379); label("NRAS maximum net growth rate (1/h)") # ymaxNRAS
    lkdeath_nras <- fixed(log(0.01)); label("NRAS constant death rate (1/h)") # d_nras = 0.01 (all NRAS growth rates positive); Fig S4a

    lin0_c797s <- 1.93095378; label("C797S landscape intercept (unitless)") # pc9c797s_std (Intercept) = 1.93095378
    lin_dac_c797s <- -0.89732195; label("C797S landscape coefficient of log(1 + Cdac) (unitless)") # pc9c797s_std I(log(daco+1)) = -0.89732195
    lin_osi_c797s <- -0.01312669; label("C797S landscape coefficient of log(1 + Cosi) (unitless)") # pc9c797s_std I(log(osi+1)) = -0.01312669
    gmin_c797s <- fixed(-0.00657292823498746); label("C797S minimum net growth rate (1/h)") # ymin_c797s_std
    gmax_c797s <- fixed(0.017935180816851); label("C797S maximum net growth rate (1/h)") # ymax_c797s_std
    lkdeath_c797s <- fixed(log(0.00656292823498746)); label("C797S constant death rate (1/h)") # dc797s_std

    # Mutation probabilities per sensitive-cell division (median of the
    # per-patient sampling distributions in Code/Cannon/Code/run_group*.R).
    lf_mutation_t790m <- fixed(log(1e-7)); label("Probability per division that a sensitive cell gives rise to a T790M cell (unitless)") # 10^rnorm(N, -7, 1/qnorm(.95)); Methods 'centered at 10^-7'
    lf_mutation_nras <- fixed(-22.512814); label("Log probability per division that a sensitive cell gives rise to an NRAS cell, -11*log(10/6^(1/7)) (unitless)") # (10/6^(1/7))^rnorm(N, -11, 1/qnorm(.995)); Methods 'centered at 10^-9.5'
    lf_mutation_c797s <- fixed(log(1e-9)); label("Probability per division of a C797S cell (unitless)") # 10^rnorm(N, -9, 1/qnorm(.95))

    # Initial tumour composition.
    cells_per_cm3 <- fixed(1e7); label("Tumour cells per cm^3 (cells/cm^3)") # run_group*.R: n0_init = 4/3*pi*(bsld/2)^3*10^7 (Methods text: 10^8)
    f_t790m0 <- fixed(4.95e-4); label("Pre-existing T790M fraction of the initial tumour (fraction)") # run_group*.R: p01 = rnorm(N, 0.0495, 0.011)/100 in 80% of patients
    f_nras0 <- fixed(0); label("Pre-existing NRAS fraction of the initial tumour (fraction)") # run_group*.R: p02 nonzero in 5% of patients only
    f_c797s0 <- fixed(0); label("Pre-existing C797S fraction of the initial tumour (fraction)") # run_group*.R: p03 = 0; Methods 'assumed no pre-existence'

    # Between-patient variability. Dacomitinib: Pfizer table omega^2 (the
    # CL-Q covariance 0.0355211 is from system.txt and equals an exact 0.70
    # correlation; it is not in the Pfizer table).
    etalcl + etalq ~ c(0.103, 0.0355211, 0.025) # Pfizer table omega2_CL = 0.103, omega2_Q = 0.025 (Fixed); system.txt IIVCOR ETACLd:ETAQd = 0.035521120
    etalvc ~ 0.096 # Pfizer table omega2_V2 = 0.096 (system.txt carries 0.092)
    etalka ~ 1.466 # Pfizer table omega2_ka = 1.466
    etalvp ~ 0.178 # Pfizer table omega2_V3 = 0.178
    # Osimertinib: Brown 2017 omega^2 as in system.txt.
    etalka_osimertinib ~ 0.7921 # system.txt ETAkao = 0.7921 (Brown 2017 omega_ka = 0.89)
    etalcl_osimertinib ~ 0.2116 # system.txt ETACL1o = 0.2116 (Brown 2017 omega_CL = 0.46)
    etalvc_osimertinib ~ 0.2704 # system.txt ETAV1o = 0.2704 (Brown 2017 omega_V = 0.52)
    # Mutation probabilities: log-normal across patients.
    etalf_mutation_t790m ~ fixed(1.959642564) # (log(10)/qnorm(0.95))^2 from 10^rnorm(N, -7, 1/qnorm(.95))
    etalf_mutation_nras ~ fixed(0.6313061745) # (log(10/6^(1/7))/qnorm(0.995))^2 from (10/6^(1/7))^rnorm(N, -11, 1/qnorm(.995))
    etalf_mutation_c797s ~ fixed(1.959642564) # (log(10)/qnorm(0.95))^2 from 10^rnorm(N, -9, 1/qnorm(.95))
  })

  model({
    # Molecular weights used by the authors to convert mg to nmol (system.txt
    # MWd = 469.945, MWo = 500).
    mw <- 469.945
    mw_osimertinib <- 500
    alb_gdl <- ALB / 10

    # Dacomitinib individual parameters (authors' fixedPKparams()).
    ka <- exp(lka + etalka) * (1 + cov_fed_ka * FED)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (1 + cov_sexf_cl * SEXF) *
      (1 + cov_asian_cl * RACE_ASIAN) * (1 + cov_cyp2d6inh_cl * CONMED_CYP2D6_INH) *
      (1 + cov_egfrmut_cl)^TUM_EGFR_MUT * (1 + cov_egfrwt_cl)^(1 - TUM_EGFR_MUT) *
      (1 + cov_ast_cl * (AST - 22)) * (alb_gdl / 4)^cov_alb_cl
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    # Osimertinib individual parameters.
    ka_osimertinib <- exp(lka_osimertinib + etalka_osimertinib)
    cl_osimertinib <- exp(lcl_osimertinib + etalcl_osimertinib) *
      (1 + cov_healthy_cl_osimertinib * DIS_HEALTHY) * (WT / 70)^cov_wt_cl_osimertinib
    vc_osimertinib <- exp(lvc_osimertinib + etalvc_osimertinib) *
      (alb_gdl / 4)^cov_alb_vc_osimertinib * (WT / 70)^cov_wt_vc_osimertinib

    # Tumour parameters.
    kdeath_sens <- exp(lkdeath_sens)
    kdeath_t790m <- exp(lkdeath_t790m)
    kdeath_nras <- exp(lkdeath_nras)
    kdeath_c797s <- exp(lkdeath_c797s)
    f_mutation_t790m <- exp(lf_mutation_t790m + etalf_mutation_t790m)
    f_mutation_nras <- exp(lf_mutation_nras + etalf_mutation_nras)
    f_mutation_c797s <- exp(lf_mutation_c797s + etalf_mutation_c797s)

    # Dacomitinib: absorption into V2, one-way transfer to V3 at Q, elimination
    # from V3 at CL, no bioavailability term (authors' Ubiquity system.txt).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - q / vc * central
    d/dt(peripheral1) <- q / vc * central - cl / vp * peripheral1

    # Osimertinib parent (one compartment).
    d/dt(depot_osimertinib) <- -ka_osimertinib * depot_osimertinib
    d/dt(central_osimertinib) <- ka_osimertinib * depot_osimertinib -
      cl_osimertinib / vc_osimertinib * central_osimertinib

    # Plasma concentrations in nM drive the tumour model.
    Cc <- central / vc * 1e6 / mw
    Cc_osimertinib <- central_osimertinib / vc_osimertinib * 1e6 / mw_osimertinib
    cdac <- Cc
    if (cdac < 0) cdac <- 0
    cosi <- Cc_osimertinib
    if (cosi < 0) cosi <- 0
    xdac <- log(cdac + 1)
    xosi <- log(cosi + 1)

    # Net growth landscapes (inverse logit between gmin and gmax).
    lin_sens <- lin0_sens + lin_dac_sens * xdac^(1 / 3) + lin_osi_sens * xosi^(1 / 1.5) +
      lin_dacosi_sens * xdac^(1 / 3) * xosi^(1 / 1.5)
    lin_t790m <- lin0_t790m + lin_dac_t790m * xdac^(1 / 3) + lin_osi_t790m * xosi^2
    lin_nras <- lin0_nras + lin_dac_nras * xdac
    lin_c797s <- lin0_c797s + lin_dac_c797s * xdac + lin_osi_c797s * xosi
    growth_sens <- (gmax_sens * exp(lin_sens) + gmin_sens) / (1 + exp(lin_sens))
    growth_t790m <- (gmax_t790m * exp(lin_t790m) + gmin_t790m) / (1 + exp(lin_t790m))
    growth_nras <- (gmax_nras * exp(lin_nras) + gmin_nras) / (1 + exp(lin_nras))
    growth_c797s <- (gmax_c797s * exp(lin_c797s) + gmin_c797s) / (1 + exp(lin_c797s))
    birth_sens <- growth_sens + kdeath_sens
    birth_t790m <- growth_t790m + kdeath_t790m
    birth_nras <- growth_nras + kdeath_nras
    birth_c797s <- growth_c797s + kdeath_c797s

    # Initial tumour (spherical, diameter TUM_SLD / 10 cm).
    n_tumor0 <- 4 / 3 * 3.141592653589793 * (TUM_SLD / 20)^3 * cells_per_cm3
    cells_sens(0) <- n_tumor0 * (1 - f_t790m0 - f_nras0 - f_c797s0)
    cells_t790m(0) <- n_tumor0 * f_t790m0
    cells_nras(0) <- n_tumor0 * f_nras0
    cells_c797s(0) <- n_tumor0 * f_c797s0

    # Expected cell numbers of the multi-type branching process.
    d/dt(cells_sens) <- (birth_sens * (1 - f_mutation_t790m - f_mutation_nras - f_mutation_c797s) - kdeath_sens) * cells_sens
    d/dt(cells_t790m) <- (birth_t790m - kdeath_t790m) * cells_t790m + f_mutation_t790m * birth_sens * cells_sens
    d/dt(cells_nras) <- (birth_nras - kdeath_nras) * cells_nras + f_mutation_nras * birth_sens * cells_sens
    d/dt(cells_c797s) <- (birth_c797s - kdeath_c797s) * cells_c797s + f_mutation_c797s * birth_sens * cells_sens

    tumor_cells <- cells_sens + cells_t790m + cells_nras + cells_c797s
  })
}
