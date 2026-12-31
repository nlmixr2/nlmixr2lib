Scotcher_2020b_creatinine_nakada <- function() {
  description <- paste(
    "PBPK (semi-mechanistic 1-compartment comparator, MATLAB/Simulink). Dynamic",
    "one-compartment implementation of the Nakada et al. (2018) creatinine renal",
    "disposition model adapted by Scotcher et al. (2020) for a 70 kg healthy",
    "adult and coupled to one- and two-compartment PK models of 11",
    "renal-transporter inhibitors (trimethoprim, cimetidine, DX-619, cobicistat,",
    "dolutegravir, indomethacin, pyrimethamine, famotidine at low and high dose,",
    "ranolazine, rilpivirine, ranitidine) to simulate creatinine-drug",
    "interactions. Creatinine is synthesised at a constant rate into a single",
    "central compartment and cleared by glomerular filtration plus well-stirred",
    "active tubular secretion mediated by basolateral OAT2 and OCT2 and apical",
    "MATE1 and MATE2-K, scaled by (1 - F_reab) for tubular reabsorption.",
    "Unbound perpetrator plasma concentrations inhibit each transporter",
    "competitively. Creatinine starts at its analytic steady state.",
    sep = " "
  )
  reference <- paste(
    "Scotcher D, Arya V, Yang X, Zhao P, Zhang L, Huang S-M, Rostami-Hodjegan A,",
    "Galetin A. Mechanistic Models as Framework for Understanding Biomarker",
    "Disposition: Prediction of Creatinine-Drug Interactions. CPT Pharmacometrics",
    "Syst Pharmacol. 2020;9(5):282-293. doi:10.1002/psp4.12508.",
    "Comparator creatinine model adapted from Nakada T, Kudo T, Kume T, Kusuhara H,",
    "Ito K. Drug Metab Pharmacokinet. 2018;33(1):103-110 (Supplementary Material",
    "Section 5, Eqs S1-S3 and Table S-5). Perpetrator PK models and IC50 values",
    "from Tables 1 and 2, matching the companion mechanistic kidney models in",
    "Scotcher et al. (2020) CPT Pharmacometrics Syst Pharmacol 9(6):310-321,",
    "doi:10.1002/psp4.12509; see modellib('Scotcher_2020_creatinine_uptakeOCT2')",
    "and modellib('Scotcher_2020_creatinine_bidirectionalOCT2').",
    sep = " "
  )
  vignette <- "Scotcher_2020b_creatinine"
  paper_specific_parameters <- c("ft_oat2", "ft_oct2", "ft_mate1", "ft_mate2k")
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  # `central_creatinine` uses the registered `creatinine` co-analyte suffix;
  # the perpetrator PK states match `Scotcher_2020_creatinine_uptakeOCT2`.
  paper_specific_compartments <- c(
    "depot_trimethoprim",
    "central_trimethoprim",
    "depot_cimetidine",
    "central_cimetidine",
    "central_dx619",
    "depot_cobicistat",
    "central_cobicistat",
    "depot_dolutegravir",
    "central_dolutegravir",
    "peripheral1_dolutegravir",
    "depot_indomethacin",
    "central_indomethacin",
    "peripheral1_indomethacin",
    "depot_pyrimethamine",
    "central_pyrimethamine",
    "depot_famotidine_lowdose",
    "central_famotidine_lowdose",
    "depot_famotidine_highdose",
    "central_famotidine_highdose",
    "depot_ranolazine",
    "central_ranolazine",
    "depot_rilpivirine",
    "central_rilpivirine",
    "peripheral1_rilpivirine",
    "depot_ranitidine",
    "central_ranitidine"
  )

  compartmentData <- list(
    central_creatinine = list(analyte = "creatinine", units = "mg", specimen = "serum", verified = TRUE),
    depot_trimethoprim = list(
      analyte = "trimethoprim",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_trimethoprim = list(analyte = "trimethoprim", units = "mg", specimen = "plasma", verified = TRUE),
    depot_cimetidine = list(analyte = "cimetidine", units = "mg", specimen = "administration site", verified = TRUE),
    central_cimetidine = list(analyte = "cimetidine", units = "mg", specimen = "plasma", verified = TRUE),
    central_dx619 = list(analyte = "DX-619", units = "mg", specimen = "plasma", verified = TRUE),
    depot_cobicistat = list(analyte = "cobicistat", units = "mg", specimen = "administration site", verified = TRUE),
    central_cobicistat = list(analyte = "cobicistat", units = "mg", specimen = "plasma", verified = TRUE),
    depot_dolutegravir = list(
      analyte = "dolutegravir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_dolutegravir = list(analyte = "dolutegravir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_dolutegravir = list(analyte = "dolutegravir", units = "mg", specimen = "tissue", verified = TRUE),
    depot_indomethacin = list(
      analyte = "indomethacin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_indomethacin = list(analyte = "indomethacin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_indomethacin = list(analyte = "indomethacin", units = "mg", specimen = "tissue", verified = TRUE),
    depot_pyrimethamine = list(
      analyte = "pyrimethamine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_pyrimethamine = list(analyte = "pyrimethamine", units = "mg", specimen = "plasma", verified = TRUE),
    depot_famotidine_lowdose = list(
      analyte = "famotidine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_famotidine_lowdose = list(analyte = "famotidine", units = "mg", specimen = "plasma", verified = TRUE),
    depot_famotidine_highdose = list(
      analyte = "famotidine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_famotidine_highdose = list(analyte = "famotidine", units = "mg", specimen = "plasma", verified = TRUE),
    depot_ranolazine = list(analyte = "ranolazine", units = "mg", specimen = "administration site", verified = TRUE),
    central_ranolazine = list(analyte = "ranolazine", units = "mg", specimen = "plasma", verified = TRUE),
    depot_rilpivirine = list(analyte = "rilpivirine", units = "mg", specimen = "administration site", verified = TRUE),
    central_rilpivirine = list(analyte = "rilpivirine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_rilpivirine = list(analyte = "rilpivirine", units = "mg", specimen = "tissue", verified = TRUE),
    depot_ranitidine = list(analyte = "ranitidine", units = "mg", specimen = "administration site", verified = TRUE),
    central_ranitidine = list(analyte = "ranitidine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  dosing <- c(
    "depot_trimethoprim",
    "depot_cimetidine",
    "central_dx619",
    "depot_cobicistat",
    "depot_dolutegravir",
    "depot_indomethacin",
    "depot_pyrimethamine",
    "depot_famotidine_lowdose",
    "depot_famotidine_highdose",
    "depot_ranolazine",
    "depot_rilpivirine",
    "depot_ranitidine"
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 28L,
    disease_state = "healthy adults with normal renal function",
    dose_range = paste(
      "Clinical creatinine-drug interaction regimens for 11 renal-transporter",
      "inhibitors (Table 1): cimetidine up to 1600 mg/day, DX-619 800 mg/day IV,",
      "cobicistat 150 mg/day, dolutegravir 100 mg/day, indomethacin 150 mg/day,",
      "pyrimethamine 50-75 mg, famotidine 40-800 mg/day, ranolazine 2000 mg/day,",
      "rilpivirine 25 mg/day, trimethoprim 20 mg/kg/day, ranitidine 300 mg/day"
    ),
    regions = "Published clinical literature (28 studies; 193 serum creatinine measurements)",
    notes = paste(
      "Typical 70 kg healthy adult reference for the Nakada et al. (2018)",
      "creatinine parameters (Supplementary Material Table S-5). Predictive",
      "performance was evaluated on 117 maximum or steady-state serum creatinine",
      "measurements (147 complete-profile measurements) across 22 studies of 10",
      "evaluation perpetrators (Table 3, Table S-8); 76 measurements from 6",
      "trimethoprim studies were used to optimize the companion mechanistic",
      "kidney models and excluded from evaluation. Total subject count across",
      "the 28 literature studies is not summed in the paper, so n_subjects is NA."
    )
  )

  ini({
    # ---------------------------------------------------------------
    # Creatinine system parameters (Supplementary Material Table S-5;
    # Nakada et al. 2018 values scaled to a 70 kg adult and averaged across
    # the three Nakada studies where multiple values were reported).
    lvc_creatinine <- fixed(log(30.87)); label("Creatinine volume of distribution, 70 kg reference (L)") # Table S-5 V1 30.87 (footnote a: 0.441 L/kg * 70 kg)
    ksyn_creatinine <- fixed(53.2); label("Endogenous creatinine synthesis rate, 70 kg reference (mg/h)") # Table S-5 Rsyn 53.2 (footnote b: mean of 0.665, 0.696, 0.919 mg/h/kg * 70 kg)
    freab <- fixed(0.339); label("Fraction of filtered and secreted creatinine reabsorbed (unitless)") # Table S-5 F_Reab 0.339 (footnote c: mean of 0.387, 0.386, 0.244)
    gfr <- fixed(5.803); label("Glomerular filtration rate, 70 kg reference (L/h)") # Table S-5 GFR 5.803 (footnote d: 0.0829 L/h/kg * 70 kg)
    q_renal_plasma <- fixed(30.1); label("Renal plasma flow rate, 70 kg reference (L/h)") # Table S-5 Q_R,p 30.1 (footnote e: 0.43 L/h/kg * 70 kg)
    fu_creatinine <- fixed(1); label("Unbound fraction of creatinine in plasma (fraction)") # Table S-5 fu,p 1
    clint_rs <- fixed(3.185); label("Intrinsic clearance for tubular secretion of creatinine (L/h)") # Table S-5 CL_int,rs 3.185 (footnote f: mean of 0.0413, 0.0478, 0.0474 L/h/kg * 70 kg)
    ft_oat2 <- fixed(0.887); label("Fraction of basolateral creatinine uptake mediated by OAT2 (fraction)") # Table S-5 f_T,1 (OAT2) 0.887
    ft_oct2 <- fixed(0.113); label("Fraction of basolateral creatinine uptake mediated by OCT2 plus OCT3 (fraction)") # Table S-5 f_T,2 (OCT2) 0.113 (footnote h: OCT2 0.093 + OCT3 0.02)
    ft_mate1 <- fixed(0.186); label("Fraction of apical creatinine efflux mediated by MATE1 (fraction)") # Table S-5 f_T,3 (MATE1) 0.186
    ft_mate2k <- fixed(0.814); label("Fraction of apical creatinine efflux mediated by MATE2-K (fraction)") # Table S-5 f_T,4 (MATE2-K) 0.814

    # ---------------------------------------------------------------
    # Perpetrator PK (Table 2; equations in companion ref. 18, PMC7306622)
    # and fu,p / IC50 (Table 1). All perpetrator parameters are inherited
    # without re-fitting in the Nakada comparator implementation. F = 1 for
    # all oral models so CL and V are apparent values. IC50 = 1000 uM denotes
    # no observed inhibition (Table 1 footnote e). Molecular weights convert
    # mg doses to umol (trimethoprim from companion deposited workspace;
    # others PubChem free-base values, matching Scotcher_2020_creatinine_*).

    # Trimethoprim: 1-compartment oral
    lcl_trimethoprim <- fixed(log(3.78)); label("Trimethoprim apparent clearance (L/h)") # Table 2 CL 3.78
    lvc_trimethoprim <- fixed(log(97.82)); label("Trimethoprim apparent volume (L)") # Table 2 V2 97.82
    lka_trimethoprim <- fixed(log(4.37)); label("Trimethoprim absorption rate constant (1/h)") # Table 2 ka 4.37
    fu_trimethoprim <- fixed(0.510); label("Trimethoprim fraction unbound in plasma (fraction)") # Table 1 fu,p 0.510
    mw_trimethoprim <- fixed(290.32); label("Trimethoprim molecular weight, literature value (g/mol)") # Companion PMC7306622 workspace Mr 290.32; PubChem CID 5578
    ic50_oat2_trimethoprim <- fixed(1000); label("Trimethoprim IC50 on OAT2 (uM)") # Table 1 OAT2 1000 (footnote e)
    ic50_oct2_trimethoprim <- fixed(25.8); label("Trimethoprim IC50 on OCT2 (uM)") # Table 1 OCT2 25.8
    ic50_mate1_trimethoprim <- fixed(1.62); label("Trimethoprim IC50 on MATE1 (uM)") # Table 1 MATE1 1.62
    ic50_mate2k_trimethoprim <- fixed(0.58); label("Trimethoprim IC50 on MATE2-K (uM)") # Table 1 MATE2-K 0.58

    # Cimetidine: 1-compartment oral
    lcl_cimetidine <- fixed(log(39.20)); label("Cimetidine apparent clearance (L/h)") # Table 2 CL 39.20
    lvc_cimetidine <- fixed(log(115.80)); label("Cimetidine apparent volume (L)") # Table 2 V2 115.80
    lka_cimetidine <- fixed(log(1.57)); label("Cimetidine absorption rate constant (1/h)") # Table 2 ka 1.57
    fu_cimetidine <- fixed(0.824); label("Cimetidine fraction unbound in plasma (fraction)") # Table 1 fu,p 0.824
    mw_cimetidine <- fixed(252.34); label("Cimetidine molecular weight, literature value (g/mol)") # PubChem CID 2756, C10H16N6S; not printed in source
    ic50_oat2_cimetidine <- fixed(102.3); label("Cimetidine IC50 on OAT2 (uM)") # Table 1 OAT2 102.3
    ic50_oct2_cimetidine <- fixed(36.3); label("Cimetidine IC50 on OCT2 (uM)") # Table 1 OCT2 36.3
    ic50_mate1_cimetidine <- fixed(3.78); label("Cimetidine IC50 on MATE1 (uM)") # Table 1 MATE1 3.78
    ic50_mate2k_cimetidine <- fixed(23.7); label("Cimetidine IC50 on MATE2-K (uM)") # Table 1 MATE2-K 23.7

    # DX-619: 1-compartment intravenous
    lcl_dx619 <- fixed(log(9.00)); label("DX-619 clearance (L/h)") # Table 2 CL 9.00
    lvc_dx619 <- fixed(log(114.80)); label("DX-619 volume (L)") # Table 2 V2 114.80
    fu_dx619 <- fixed(0.320); label("DX-619 fraction unbound in plasma (fraction)") # Table 1 fu,p 0.320
    mw_dx619 <- fixed(401.4); label("DX-619 molecular weight, literature value (g/mol)") # PubChem CID 9865774, C21H24FN3O4; not printed in source
    ic50_oat2_dx619 <- fixed(1000); label("DX-619 IC50 on OAT2 (uM)") # Table 1 OAT2 1000 (footnote e)
    ic50_oct2_dx619 <- fixed(0.94); label("DX-619 IC50 on OCT2 (uM)") # Table 1 OCT2 0.94
    ic50_mate1_dx619 <- fixed(0.82); label("DX-619 IC50 on MATE1 (uM)") # Table 1 MATE1 0.82
    ic50_mate2k_dx619 <- fixed(0.1); label("DX-619 IC50 on MATE2-K (uM)") # Table 1 MATE2-K 0.1

    # Cobicistat: 1-compartment oral
    lcl_cobicistat <- fixed(log(10.00)); label("Cobicistat apparent clearance (L/h)") # Table 2 CL 10.00
    lvc_cobicistat <- fixed(log(67.40)); label("Cobicistat apparent volume (L)") # Table 2 V2 67.40
    lka_cobicistat <- fixed(log(0.49)); label("Cobicistat absorption rate constant (1/h)") # Table 2 ka 0.49
    fu_cobicistat <- fixed(0.063); label("Cobicistat fraction unbound in plasma (fraction)") # Table 1 fu,p 0.063
    mw_cobicistat <- fixed(776.0); label("Cobicistat molecular weight, literature value (g/mol)") # PubChem CID 25151504, C40H53N7O5S2; not printed in source
    ic50_oat2_cobicistat <- fixed(24.1); label("Cobicistat IC50 on OAT2 (uM)") # Table 1 OAT2 24.1
    ic50_oct2_cobicistat <- fixed(10.7); label("Cobicistat IC50 on OCT2 (uM)") # Table 1 OCT2 10.7
    ic50_mate1_cobicistat <- fixed(4.1); label("Cobicistat IC50 on MATE1 (uM)") # Table 1 MATE1 4.1
    ic50_mate2k_cobicistat <- fixed(22.5); label("Cobicistat IC50 on MATE2-K (uM)") # Table 1 MATE2-K 22.5

    # Dolutegravir: 2-compartment oral
    lcl_dolutegravir <- fixed(log(0.65)); label("Dolutegravir apparent clearance (L/h)") # Table 2 CL 0.65
    lvc_dolutegravir <- fixed(log(9.09)); label("Dolutegravir apparent central volume (L)") # Table 2 V2 9.09
    lka_dolutegravir <- fixed(log(4.73)); label("Dolutegravir absorption rate constant (1/h)") # Table 2 ka 4.73
    lq_dolutegravir <- fixed(log(0.43)); label("Dolutegravir apparent intercompartmental clearance (L/h)") # Table 2 Q 0.43
    lvp_dolutegravir <- fixed(log(3.08)); label("Dolutegravir apparent peripheral volume (L)") # Table 2 V3 3.08
    fu_dolutegravir <- fixed(0.006); label("Dolutegravir fraction unbound in plasma (fraction)") # Table 1 fu,p 0.006
    mw_dolutegravir <- fixed(419.4); label("Dolutegravir molecular weight, literature value (g/mol)") # PubChem CID 54726191, C20H19F2N3O5; not printed in source
    ic50_oat2_dolutegravir <- fixed(1000); label("Dolutegravir IC50 on OAT2 (uM)") # Table 1 OAT2 1000 (footnote e)
    ic50_oct2_dolutegravir <- fixed(8.25); label("Dolutegravir IC50 on OCT2 (uM)") # Table 1 OCT2 8.25
    ic50_mate1_dolutegravir <- fixed(5.8); label("Dolutegravir IC50 on MATE1 (uM)") # Table 1 MATE1 5.8
    ic50_mate2k_dolutegravir <- fixed(49.3); label("Dolutegravir IC50 on MATE2-K (uM)") # Table 1 MATE2-K 49.3

    # Indomethacin: 2-compartment oral
    lcl_indomethacin <- fixed(log(3.77)); label("Indomethacin apparent clearance (L/h)") # Table 2 CL 3.77
    lvc_indomethacin <- fixed(log(7.71)); label("Indomethacin apparent central volume (L)") # Table 2 V2 7.71
    lka_indomethacin <- fixed(log(1.86)); label("Indomethacin absorption rate constant (1/h)") # Table 2 ka 1.86
    lq_indomethacin <- fixed(log(2.24)); label("Indomethacin apparent intercompartmental clearance (L/h)") # Table 2 Q 2.24
    lvp_indomethacin <- fixed(log(19.30)); label("Indomethacin apparent peripheral volume (L)") # Table 2 V3 19.30
    fu_indomethacin <- fixed(0.060); label("Indomethacin fraction unbound in plasma (fraction)") # Table 1 fu,p 0.060
    mw_indomethacin <- fixed(357.8); label("Indomethacin molecular weight, literature value (g/mol)") # PubChem CID 3715, C19H16ClNO4; not printed in source
    ic50_oat2_indomethacin <- fixed(2.1); label("Indomethacin IC50 on OAT2 (uM)") # Table 1 OAT2 2.1
    ic50_oct2_indomethacin <- fixed(1000); label("Indomethacin IC50 on OCT2 (uM)") # Table 1 OCT2 1000
    ic50_mate1_indomethacin <- fixed(1000); label("Indomethacin IC50 on MATE1 (uM)") # Table 1 MATE1 1000
    ic50_mate2k_indomethacin <- fixed(1000); label("Indomethacin IC50 on MATE2-K (uM)") # Table 1 MATE2-K 1000

    # Pyrimethamine: 1-compartment oral
    lcl_pyrimethamine <- fixed(log(1.14)); label("Pyrimethamine apparent clearance (L/h)") # Table 2 CL 1.14
    lvc_pyrimethamine <- fixed(log(137.18)); label("Pyrimethamine apparent volume (L)") # Table 2 V2 137.18
    lka_pyrimethamine <- fixed(log(2.04)); label("Pyrimethamine absorption rate constant (1/h)") # Table 2 ka 2.04
    fu_pyrimethamine <- fixed(0.112); label("Pyrimethamine fraction unbound in plasma (fraction)") # Table 1 fu,p 0.112
    mw_pyrimethamine <- fixed(248.71); label("Pyrimethamine molecular weight, literature value (g/mol)") # PubChem CID 4993, C12H13ClN4; not printed in source
    ic50_oat2_pyrimethamine <- fixed(1000); label("Pyrimethamine IC50 on OAT2 (uM)") # Table 1 OAT2 1000 (footnote e)
    ic50_oct2_pyrimethamine <- fixed(0.93); label("Pyrimethamine IC50 on OCT2 (uM)") # Table 1 OCT2 0.93
    ic50_mate1_pyrimethamine <- fixed(0.17); label("Pyrimethamine IC50 on MATE1 (uM)") # Table 1 MATE1 0.17
    ic50_mate2k_pyrimethamine <- fixed(0.35); label("Pyrimethamine IC50 on MATE2-K (uM)") # Table 1 MATE2-K 0.35

    # Famotidine: separate 1-compartment oral models for low and high doses
    lcl_famotidine_lowdose <- fixed(log(60.74)); label("Famotidine apparent clearance, low-dose model (L/h)") # Table 2 'Famotidine (low dose)' CL 60.74
    lvc_famotidine_lowdose <- fixed(log(89.46)); label("Famotidine apparent volume, low-dose model (L)") # Table 2 'Famotidine (low dose)' V2 89.46
    lka_famotidine_lowdose <- fixed(log(0.27)); label("Famotidine absorption rate constant, low-dose model (1/h)") # Table 2 'Famotidine (low dose)' ka 0.27
    lcl_famotidine_highdose <- fixed(log(116.00)); label("Famotidine apparent clearance, high-dose model (L/h)") # Table 2 'Famotidine (high dose)' CL 116.00
    lvc_famotidine_highdose <- fixed(log(715.00)); label("Famotidine apparent volume, high-dose model (L)") # Table 2 'Famotidine (high dose)' V2 715.00
    lka_famotidine_highdose <- fixed(log(1.14)); label("Famotidine absorption rate constant, high-dose model (1/h)") # Table 2 'Famotidine (high dose)' ka 1.14
    fu_famotidine <- fixed(0.724); label("Famotidine fraction unbound in plasma (fraction)") # Table 1 fu,p 0.724
    mw_famotidine <- fixed(337.5); label("Famotidine molecular weight, literature value (g/mol)") # PubChem CID 5702160, C8H15N7O2S3; not printed in source
    ic50_oat2_famotidine <- fixed(184); label("Famotidine IC50 on OAT2 (uM)") # Table 1 OAT2 184
    ic50_oct2_famotidine <- fixed(27.9); label("Famotidine IC50 on OCT2 (uM)") # Table 1 OCT2 27.9
    ic50_mate1_famotidine <- fixed(0.27); label("Famotidine IC50 on MATE1 (uM)") # Table 1 MATE1 0.27
    ic50_mate2k_famotidine <- fixed(7.3); label("Famotidine IC50 on MATE2-K (uM)") # Table 1 MATE2-K 7.3

    # Ranolazine: 1-compartment oral with linear plus Michaelis-Menten elimination
    lcl_ranolazine <- fixed(log(22.40)); label("Ranolazine apparent linear clearance (L/h)") # Table 2 CL 22.40
    lvc_ranolazine <- fixed(log(110.00)); label("Ranolazine apparent volume (L)") # Table 2 V2 110.00
    lka_ranolazine <- fixed(log(0.06)); label("Ranolazine absorption rate constant (1/h)") # Table 2 ka 0.06
    lvmax_ranolazine <- fixed(log(128.6)); label("Ranolazine maximum saturable elimination rate (umol/h)") # Table 2 Vmax 128.6
    lkm_ranolazine <- fixed(log(4.80)); label("Ranolazine Michaelis constant (uM)") # Table 2 Km 4.80
    fu_ranolazine <- fixed(0.372); label("Ranolazine fraction unbound in plasma (fraction)") # Table 1 fu,p 0.372
    mw_ranolazine <- fixed(427.5); label("Ranolazine molecular weight, literature value (g/mol)") # PubChem CID 56959, C24H33N3O4; not printed in source
    ic50_oat2_ranolazine <- fixed(109); label("Ranolazine IC50 on OAT2 (uM)") # Table 1 OAT2 109
    ic50_oct2_ranolazine <- fixed(7.42); label("Ranolazine IC50 on OCT2 (uM)") # Table 1 OCT2 7.42
    ic50_mate1_ranolazine <- fixed(5.56); label("Ranolazine IC50 on MATE1 (uM)") # Table 1 MATE1 5.56
    ic50_mate2k_ranolazine <- fixed(55.4); label("Ranolazine IC50 on MATE2-K (uM)") # Table 1 MATE2-K 55.4

    # Rilpivirine: 2-compartment oral
    lcl_rilpivirine <- fixed(log(8.84)); label("Rilpivirine apparent clearance (L/h)") # Table 2 CL 8.84
    lvc_rilpivirine <- fixed(log(142.83)); label("Rilpivirine apparent central volume (L)") # Table 2 V2 142.83
    lka_rilpivirine <- fixed(log(0.19)); label("Rilpivirine absorption rate constant (1/h)") # Table 2 ka 0.19
    lq_rilpivirine <- fixed(log(11.96)); label("Rilpivirine apparent intercompartmental clearance (L/h)") # Table 2 Q 11.96
    lvp_rilpivirine <- fixed(log(311.62)); label("Rilpivirine apparent peripheral volume (L)") # Table 2 V3 311.62
    fu_rilpivirine <- fixed(0.005); label("Rilpivirine fraction unbound in plasma (fraction)") # Table 1 fu,p 0.005
    mw_rilpivirine <- fixed(366.4); label("Rilpivirine molecular weight, literature value (g/mol)") # PubChem CID 6451164, C22H18N6; not printed in source
    ic50_oat2_rilpivirine <- fixed(1000); label("Rilpivirine IC50 on OAT2 (uM)") # Table 1 OAT2 1000 (footnote e)
    ic50_oct2_rilpivirine <- fixed(0.38); label("Rilpivirine IC50 on OCT2 (uM)") # Table 1 OCT2 0.38
    ic50_mate1_rilpivirine <- fixed(0.25); label("Rilpivirine IC50 on MATE1 (uM)") # Table 1 MATE1 0.25
    ic50_mate2k_rilpivirine <- fixed(0.28); label("Rilpivirine IC50 on MATE2-K (uM)") # Table 1 MATE2-K 0.28

    # Ranitidine: 1-compartment oral
    lcl_ranitidine <- fixed(log(33.40)); label("Ranitidine apparent clearance (L/h)") # Table 2 CL 33.40
    lvc_ranitidine <- fixed(log(135.00)); label("Ranitidine apparent volume (L)") # Table 2 V2 135.00
    lka_ranitidine <- fixed(log(0.72)); label("Ranitidine absorption rate constant (1/h)") # Table 2 ka 0.72
    fu_ranitidine <- fixed(0.728); label("Ranitidine fraction unbound in plasma (fraction)") # Table 1 fu,p 0.728
    mw_ranitidine <- fixed(314.41); label("Ranitidine molecular weight, literature value (g/mol)") # PubChem CID 3001055, C13H22N4O3S; not printed in source
    ic50_oat2_ranitidine <- fixed(1000); label("Ranitidine IC50 on OAT2 (uM)") # Table 1 OAT2 1000 (footnote e)
    ic50_oct2_ranitidine <- fixed(2.41); label("Ranitidine IC50 on OCT2 (uM)") # Table 1 OCT2 2.41
    ic50_mate1_ranitidine <- fixed(5.6); label("Ranitidine IC50 on MATE1 (uM)") # Table 1 MATE1 5.6
    ic50_mate2k_ranitidine <- fixed(3.4); label("Ranitidine IC50 on MATE2-K (uM)") # Table 1 MATE2-K 3.4
  })

  model({
    # --- Creatinine and perpetrator PK parameters ---
    vc_creatinine <- exp(lvc_creatinine)
    cl_trimethoprim <- exp(lcl_trimethoprim)
    vc_trimethoprim <- exp(lvc_trimethoprim)
    ka_trimethoprim <- exp(lka_trimethoprim)
    cl_cimetidine <- exp(lcl_cimetidine)
    vc_cimetidine <- exp(lvc_cimetidine)
    ka_cimetidine <- exp(lka_cimetidine)
    cl_dx619 <- exp(lcl_dx619)
    vc_dx619 <- exp(lvc_dx619)
    cl_cobicistat <- exp(lcl_cobicistat)
    vc_cobicistat <- exp(lvc_cobicistat)
    ka_cobicistat <- exp(lka_cobicistat)
    cl_dolutegravir <- exp(lcl_dolutegravir)
    vc_dolutegravir <- exp(lvc_dolutegravir)
    ka_dolutegravir <- exp(lka_dolutegravir)
    q_dolutegravir <- exp(lq_dolutegravir)
    vp_dolutegravir <- exp(lvp_dolutegravir)
    cl_indomethacin <- exp(lcl_indomethacin)
    vc_indomethacin <- exp(lvc_indomethacin)
    ka_indomethacin <- exp(lka_indomethacin)
    q_indomethacin <- exp(lq_indomethacin)
    vp_indomethacin <- exp(lvp_indomethacin)
    cl_pyrimethamine <- exp(lcl_pyrimethamine)
    vc_pyrimethamine <- exp(lvc_pyrimethamine)
    ka_pyrimethamine <- exp(lka_pyrimethamine)
    cl_famotidine_lowdose <- exp(lcl_famotidine_lowdose)
    vc_famotidine_lowdose <- exp(lvc_famotidine_lowdose)
    ka_famotidine_lowdose <- exp(lka_famotidine_lowdose)
    cl_famotidine_highdose <- exp(lcl_famotidine_highdose)
    vc_famotidine_highdose <- exp(lvc_famotidine_highdose)
    ka_famotidine_highdose <- exp(lka_famotidine_highdose)
    cl_ranolazine <- exp(lcl_ranolazine)
    vc_ranolazine <- exp(lvc_ranolazine)
    ka_ranolazine <- exp(lka_ranolazine)
    vmax_ranolazine <- exp(lvmax_ranolazine)
    km_ranolazine <- exp(lkm_ranolazine)
    cl_rilpivirine <- exp(lcl_rilpivirine)
    vc_rilpivirine <- exp(lvc_rilpivirine)
    ka_rilpivirine <- exp(lka_rilpivirine)
    q_rilpivirine <- exp(lq_rilpivirine)
    vp_rilpivirine <- exp(lvp_rilpivirine)
    cl_ranitidine <- exp(lcl_ranitidine)
    vc_ranitidine <- exp(lvc_ranitidine)
    ka_ranitidine <- exp(lka_ranitidine)

    # --- Analytic steady state of uninhibited creatinine (Eqs S1-S3) ---
    clint_sec_ss <- clint_rs * (ft_oat2 + ft_oct2) * (ft_mate1 + ft_mate2k)
    cl_sec_ss <- q_renal_plasma * fu_creatinine * clint_sec_ss /
      (q_renal_plasma + fu_creatinine * clint_sec_ss)
    cl_ss <- (1 - freab) * (fu_creatinine * gfr + cl_sec_ss)
    css_creatinine <- ksyn_creatinine / cl_ss

    # --- Total perpetrator plasma concentrations (mg/L) ---
    Cc_trimethoprim <- central_trimethoprim / vc_trimethoprim
    Cc_cimetidine <- central_cimetidine / vc_cimetidine
    Cc_dx619 <- central_dx619 / vc_dx619
    Cc_cobicistat <- central_cobicistat / vc_cobicistat
    Cc_dolutegravir <- central_dolutegravir / vc_dolutegravir
    Cc_indomethacin <- central_indomethacin / vc_indomethacin
    Cc_pyrimethamine <- central_pyrimethamine / vc_pyrimethamine
    Cc_famotidine <- central_famotidine_lowdose / vc_famotidine_lowdose +
      central_famotidine_highdose / vc_famotidine_highdose
    Cc_ranolazine <- central_ranolazine / vc_ranolazine
    Cc_rilpivirine <- central_rilpivirine / vc_rilpivirine
    Cc_ranitidine <- central_ranitidine / vc_ranitidine

    # --- Unbound perpetrator plasma concentrations (uM) ---
    Cc_trimethoprim_unbound <- fu_trimethoprim * Cc_trimethoprim / mw_trimethoprim * 1000
    Cc_cimetidine_unbound <- fu_cimetidine * Cc_cimetidine / mw_cimetidine * 1000
    Cc_dx619_unbound <- fu_dx619 * Cc_dx619 / mw_dx619 * 1000
    Cc_cobicistat_unbound <- fu_cobicistat * Cc_cobicistat / mw_cobicistat * 1000
    Cc_dolutegravir_unbound <- fu_dolutegravir * Cc_dolutegravir / mw_dolutegravir * 1000
    Cc_indomethacin_unbound <- fu_indomethacin * Cc_indomethacin / mw_indomethacin * 1000
    Cc_pyrimethamine_unbound <- fu_pyrimethamine * Cc_pyrimethamine / mw_pyrimethamine * 1000
    Cc_famotidine_unbound <- fu_famotidine * Cc_famotidine / mw_famotidine * 1000
    Cc_ranolazine_unbound <- fu_ranolazine * Cc_ranolazine / mw_ranolazine * 1000
    Cc_rilpivirine_unbound <- fu_rilpivirine * Cc_rilpivirine / mw_rilpivirine * 1000
    Cc_ranitidine_unbound <- fu_ranitidine * Cc_ranitidine / mw_ranitidine * 1000

    # --- Ranolazine saturable elimination (umol/h converted to mg/h) ---
    c_ranolazine_um <- Cc_ranolazine / mw_ranolazine * 1000
    mm_ranolazine <- vmax_ranolazine * c_ranolazine_um /
      (km_ranolazine + c_ranolazine_um) * mw_ranolazine / 1000

    # --- Competitive transporter inhibition (Eq S3) ---
    # Inhibitor terms sum when more than one perpetrator is dosed (the source
    # simulated one perpetrator at a time, reducing directly to Eq S3).
    finh_oat2 <- 1 / (1 + Cc_trimethoprim_unbound / ic50_oat2_trimethoprim +
      Cc_cimetidine_unbound / ic50_oat2_cimetidine + Cc_dx619_unbound / ic50_oat2_dx619 +
      Cc_cobicistat_unbound / ic50_oat2_cobicistat + Cc_dolutegravir_unbound / ic50_oat2_dolutegravir +
      Cc_indomethacin_unbound / ic50_oat2_indomethacin + Cc_pyrimethamine_unbound / ic50_oat2_pyrimethamine +
      Cc_famotidine_unbound / ic50_oat2_famotidine + Cc_ranolazine_unbound / ic50_oat2_ranolazine +
      Cc_rilpivirine_unbound / ic50_oat2_rilpivirine + Cc_ranitidine_unbound / ic50_oat2_ranitidine)
    finh_oct2 <- 1 / (1 + Cc_trimethoprim_unbound / ic50_oct2_trimethoprim +
      Cc_cimetidine_unbound / ic50_oct2_cimetidine + Cc_dx619_unbound / ic50_oct2_dx619 +
      Cc_cobicistat_unbound / ic50_oct2_cobicistat + Cc_dolutegravir_unbound / ic50_oct2_dolutegravir +
      Cc_indomethacin_unbound / ic50_oct2_indomethacin + Cc_pyrimethamine_unbound / ic50_oct2_pyrimethamine +
      Cc_famotidine_unbound / ic50_oct2_famotidine + Cc_ranolazine_unbound / ic50_oct2_ranolazine +
      Cc_rilpivirine_unbound / ic50_oct2_rilpivirine + Cc_ranitidine_unbound / ic50_oct2_ranitidine)
    finh_mate1 <- 1 / (1 + Cc_trimethoprim_unbound / ic50_mate1_trimethoprim +
      Cc_cimetidine_unbound / ic50_mate1_cimetidine + Cc_dx619_unbound / ic50_mate1_dx619 +
      Cc_cobicistat_unbound / ic50_mate1_cobicistat + Cc_dolutegravir_unbound / ic50_mate1_dolutegravir +
      Cc_indomethacin_unbound / ic50_mate1_indomethacin + Cc_pyrimethamine_unbound / ic50_mate1_pyrimethamine +
      Cc_famotidine_unbound / ic50_mate1_famotidine + Cc_ranolazine_unbound / ic50_mate1_ranolazine +
      Cc_rilpivirine_unbound / ic50_mate1_rilpivirine + Cc_ranitidine_unbound / ic50_mate1_ranitidine)
    finh_mate2k <- 1 / (1 + Cc_trimethoprim_unbound / ic50_mate2k_trimethoprim +
      Cc_cimetidine_unbound / ic50_mate2k_cimetidine + Cc_dx619_unbound / ic50_mate2k_dx619 +
      Cc_cobicistat_unbound / ic50_mate2k_cobicistat + Cc_dolutegravir_unbound / ic50_mate2k_dolutegravir +
      Cc_indomethacin_unbound / ic50_mate2k_indomethacin + Cc_pyrimethamine_unbound / ic50_mate2k_pyrimethamine +
      Cc_famotidine_unbound / ic50_mate2k_famotidine + Cc_ranolazine_unbound / ic50_mate2k_ranolazine +
      Cc_rilpivirine_unbound / ic50_mate2k_rilpivirine + Cc_ranitidine_unbound / ic50_mate2k_ranitidine)

    # --- Time-dependent creatinine clearance (Eqs S2-S3) ---
    r_oat2 <- ft_oat2 * finh_oat2
    r_oct2 <- ft_oct2 * finh_oct2
    r_mate1 <- ft_mate1 * finh_mate1
    r_mate2k <- ft_mate2k * finh_mate2k
    clint_sec_eff <- clint_rs * (r_oat2 + r_oct2) * (r_mate1 + r_mate2k)
    cl_sec <- q_renal_plasma * fu_creatinine * clint_sec_eff /
      (q_renal_plasma + fu_creatinine * clint_sec_eff)
    clr_creatinine <- (1 - freab) * (fu_creatinine * gfr + cl_sec)

    # --- Creatinine ODE (Eq S1, written in amount state mg) ---
    Cc_creatinine <- central_creatinine / vc_creatinine
    d/dt(central_creatinine) <- ksyn_creatinine - clr_creatinine * Cc_creatinine

    # --- Perpetrator PK ODEs (companion ref. 18 Eqs S-24 to S-30) ---
    d/dt(depot_trimethoprim) <- -ka_trimethoprim * depot_trimethoprim
    d/dt(central_trimethoprim) <- ka_trimethoprim * depot_trimethoprim -
      cl_trimethoprim * Cc_trimethoprim
    d/dt(depot_cimetidine) <- -ka_cimetidine * depot_cimetidine
    d/dt(central_cimetidine) <- ka_cimetidine * depot_cimetidine -
      cl_cimetidine * Cc_cimetidine
    d/dt(central_dx619) <- -cl_dx619 * Cc_dx619
    d/dt(depot_cobicistat) <- -ka_cobicistat * depot_cobicistat
    d/dt(central_cobicistat) <- ka_cobicistat * depot_cobicistat -
      cl_cobicistat * Cc_cobicistat
    d/dt(depot_dolutegravir) <- -ka_dolutegravir * depot_dolutegravir
    d/dt(central_dolutegravir) <- ka_dolutegravir * depot_dolutegravir -
      (cl_dolutegravir + q_dolutegravir) * Cc_dolutegravir +
      q_dolutegravir * peripheral1_dolutegravir / vp_dolutegravir
    d/dt(peripheral1_dolutegravir) <- q_dolutegravir * Cc_dolutegravir -
      q_dolutegravir * peripheral1_dolutegravir / vp_dolutegravir
    d/dt(depot_indomethacin) <- -ka_indomethacin * depot_indomethacin
    d/dt(central_indomethacin) <- ka_indomethacin * depot_indomethacin -
      (cl_indomethacin + q_indomethacin) * Cc_indomethacin +
      q_indomethacin * peripheral1_indomethacin / vp_indomethacin
    d/dt(peripheral1_indomethacin) <- q_indomethacin * Cc_indomethacin -
      q_indomethacin * peripheral1_indomethacin / vp_indomethacin
    d/dt(depot_pyrimethamine) <- -ka_pyrimethamine * depot_pyrimethamine
    d/dt(central_pyrimethamine) <- ka_pyrimethamine * depot_pyrimethamine -
      cl_pyrimethamine * Cc_pyrimethamine
    d/dt(depot_famotidine_lowdose) <- -ka_famotidine_lowdose * depot_famotidine_lowdose
    d/dt(central_famotidine_lowdose) <- ka_famotidine_lowdose * depot_famotidine_lowdose -
      cl_famotidine_lowdose / vc_famotidine_lowdose * central_famotidine_lowdose
    d/dt(depot_famotidine_highdose) <- -ka_famotidine_highdose * depot_famotidine_highdose
    d/dt(central_famotidine_highdose) <- ka_famotidine_highdose * depot_famotidine_highdose -
      cl_famotidine_highdose / vc_famotidine_highdose * central_famotidine_highdose
    d/dt(depot_ranolazine) <- -ka_ranolazine * depot_ranolazine
    d/dt(central_ranolazine) <- ka_ranolazine * depot_ranolazine -
      cl_ranolazine * Cc_ranolazine - mm_ranolazine
    d/dt(depot_rilpivirine) <- -ka_rilpivirine * depot_rilpivirine
    d/dt(central_rilpivirine) <- ka_rilpivirine * depot_rilpivirine -
      (cl_rilpivirine + q_rilpivirine) * Cc_rilpivirine +
      q_rilpivirine * peripheral1_rilpivirine / vp_rilpivirine
    d/dt(peripheral1_rilpivirine) <- q_rilpivirine * Cc_rilpivirine -
      q_rilpivirine * peripheral1_rilpivirine / vp_rilpivirine
    d/dt(depot_ranitidine) <- -ka_ranitidine * depot_ranitidine
    d/dt(central_ranitidine) <- ka_ranitidine * depot_ranitidine -
      cl_ranitidine * Cc_ranitidine

    # Start creatinine at its uninhibited steady state
    central_creatinine(0) <- css_creatinine * vc_creatinine

    # --- Outputs ---
    scr <- Cc_creatinine / 10
    scr_baseline <- css_creatinine / 10
    pct_change_scr <- 100 * (Cc_creatinine - css_creatinine) / css_creatinine
  })
}
