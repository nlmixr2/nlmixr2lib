Takita_2021_coproporphyrin_I_liverSynthesis_pbpk <- function() {
  description <- "PBPK (minimal, mechanistic liver). Population model for the endogenous OATP1B biomarker coproporphyrin I (CPI) in healthy White and Asian-Indian adults (Takita 2021), alternative final model with CPI synthesis in the liver tissue compartment (FLsyn = 1, Table 2 right column; VPC and GOF in Figures S7-S8). The sibling Takita_2021_coproporphyrin_I_bloodSynthesis_pbpk (FLsyn = 0) is the version the paper used for its main VPC, GOF and interaction simulations. Five states: blood (central), liver vascular, liver tissue, urine and bile. CPI is synthesised at a zero-order rate ksyn into liver tissue, returns to blood by passive diffusion and hepatic blood flow, reaches the liver vascular space with hepatic blood flow, enters hepatocytes by OATP1B-mediated active uptake (CLactive,u) and bidirectional passive diffusion (CLpassive,u) acting on unbound concentrations, and leaves by biliary clearance from liver tissue and renal clearance from blood. Covariates: SLCO1B1 c.521T>C genotype (additive allele effect, -67% CLactive,u in 521CC) and Asian-Indian ethnicity (-32% CLactive,u) on hepatic active uptake, and female sex (-26%) on ksyn. Rifampicin competitively inhibits CLactive,u through its total plasma concentration, supplied as the CP_RIF_UM covariate. Plasma CPI (blood concentration divided by the blood-to-plasma ratio) and the CPI amount excreted in urine are the two outputs."
  reference <- paste(
    "Takita H, Barnett S, Zhang Y, Menochet K, Shen H, Ogungbenro K, Galetin A.",
    "PBPK Model of Coproporphyrin I: Evaluation of the Impact of SLCO1B1 Genotype,",
    "Ethnicity, and Sex on its Inter-Individual Variability.",
    "CPT Pharmacometrics Syst Pharmacol. 2021;10(2):137-147.",
    "doi:10.1002/psp4.12582.",
    "The rifampicin concentration that drives OATP1B inhibition was predicted in",
    "the paper from individual rifampicin PK parameters of the Barnett 2018 model",
    "(modellib('Barnett_2018_rifampicin')); supply it here as CP_RIF_UM (umol/L).",
    sep = " "
  )
  vignette <- "Takita_2021_coproporphyrin_I"
  units <- list(time = "h", dosing = "none", concentration = "nmol/L")

  paper_specific_parameters <- c("lki_oatp1b_rifampicin", "frax_slco1b1", "fl_syn")

  compartmentData <- list(
    central = list(analyte = "coproporphyrin I", units = "nmol", specimen = "whole blood", verified = TRUE),
    is_liver = list(analyte = "coproporphyrin I", units = "nmol", specimen = "whole blood", verified = TRUE),
    int_liver = list(analyte = "coproporphyrin I", units = "nmol", specimen = "tissue", verified = TRUE),
    urine = list(analyte = "coproporphyrin I", units = "nmol", specimen = "urine", verified = TRUE),
    a_bile = list(analyte = "coproporphyrin I", units = "nmol", specimen = "bile", verified = TRUE)
  )

  covariateData <- list(
    SNP_SLCO1B1_RS4149056_HET = list(
      description = "SLCO1B1 c.521T>C heterozygous (521TC) indicator: 1 = 521TC, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (521TT wild type when SNP_SLCO1B1_RS4149056_HOM is also 0)",
      notes = "Takita 2021 Eq. 8 uses a dummy GEN = 0 (521TT), 0.5 (521TC), 1 (521CC), i.e. the 521TC effect is half the 521CC effect (additive allele effect). Reconstructed in model() as GEN = 0.5 * SNP_SLCO1B1_RS4149056_HET + SNP_SLCO1B1_RS4149056_HOM. Time-fixed.",
      source_name = "GEN (RS in the deposited control stream)"
    ),
    SNP_SLCO1B1_RS4149056_HOM = list(
      description = "SLCO1B1 c.521T>C homozygous-variant (521CC) indicator: 1 = 521CC, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (521TT wild type when SNP_SLCO1B1_RS4149056_HET is also 0)",
      notes = "See SNP_SLCO1B1_RS4149056_HET; GEN = 1 for 521CC in Takita 2021 Eq. 8. Time-fixed.",
      source_name = "GEN (RS in the deposited control stream)"
    ),
    RACE_INDIAN = list(
      description = "Asian-Indian ethnicity indicator: 1 = Asian-Indian, 0 = Caucasian (White).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Caucasian; the only other ethnicity in the Takita 2021 dataset)",
      notes = "Takita 2021 Eq. 10 dummy RACE (0 = Caucasian, 1 = Asian-Indian). In the deposited control stream RACE = 0 for study 2 (Yee 2019, Caucasian) and 1 otherwise (studies 1 and 3, Asian-Indian). Time-fixed.",
      source_name = "RACE"
    ),
    SEXF = list(
      description = "Female sex indicator: 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Takita 2021 Eq. 11 dummy SEX (0 = men, 1 = women); the deposited control stream derives the same indicator (GENDER) from a data column coded the other way round. Time-fixed.",
      source_name = "SEX"
    ),
    OCC = list(
      description = "Integer study-occasion index (1, 2 or 3) carrying the between-occasion variability on biliary clearance.",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Takita 2021 estimated one shared BOV variance on CLB across up to three occasions (control stream OMEGA BLOCK(1) SAME). Occasion values outside 1-3 receive no BOV eta.",
      source_name = "OCC"
    ),
    CP_RIF_UM = list(
      description = "Total rifampicin plasma concentration driving competitive inhibition of CPI hepatic active uptake (Takita 2021 Eqs. 6-7).",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying; set to 0 in the absence of rifampicin. The paper computed it from individual (posthoc) rifampicin PK parameters of the Barnett 2018 population model; modellib('Barnett_2018_rifampicin') returns rifampicin Cc in umol/L for this purpose. Ki is a total-concentration constant (0.93 umol/L, equivalent to 0.10 umol/L unbound with rifampicin fu,p 0.11).",
      source_name = "CRif (A(2)/V in the deposited control stream)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 42L,
    n_studies = 3L,
    age_range = "Healthy adults; ages not tabulated by Takita 2021.",
    weight_range = "Not reported.",
    sex_female_pct = 100 * 8 / 42,
    race_ethnicity = c(AsianIndian = 100 * 26 / 42, White = 100 * 16 / 42),
    disease_state = "Healthy volunteers.",
    dose_range = "Endogenous biomarker (no exogenous CPI dose). Study 3 occasions 1 and 3 included a single 600 mg oral rifampicin dose (OATP1B inhibition); study 1 occasion 2 included furosemide and study 2 pravastatin, both treated as baseline conditions.",
    regions = "India (studies 1 and 3, Asian-Indian men) and USA (study 2, Caucasian men and women).",
    genotype = "SLCO1B1 c.521T>C: 521TT n = 33, 521TC n = 7, 521CC n = 2 (Table 1).",
    notes = "Pooled individual plasma (studies 1-3) and urine (study 3) CPI data from three clinical studies (Takita 2021 Table 1): study 1 Shen 2019, 14 Asian-Indian men (13 TT, 1 TC), 2 occasions; study 2 Yee 2019, 16 Caucasians (8 men, 8 women; per sex 4 TT, 3 TC, 1 CC), 1 occasion; study 3 Lai 2016, 12 Asian-Indian men (all TT), 3 occasions (rifampicin, rosuvastatin, rifampicin + rosuvastatin). Fit in NONMEM 7.4.2, ADVAN13, FOCE-I."
  )

  ini({
    # Estimated system parameters -- Takita 2021 Table 2, column
    # 'kSYN in liver (FLsyn = 1)', population (fixed-effect) estimates (RSE %).
    lksyn <- log(33.1); label("CPI synthesis rate ksyn in men (nmol/h)") # Table 2 'ksyn, nMol/h' = 33.1 (12)
    lcl_bile <- log(5.28); label("CPI biliary clearance from unbound liver tissue CLB (L/h)") # Table 2 'CLB, L/h' = 5.28 (8)
    lcl_renal <- log(2.7); label("CPI renal clearance from blood CLR (L/h)") # Table 2 'CLR, L/h' = 2.7 (6) (same value in both columns)
    lvc <- log(13); label("Volume of the blood (central) compartment Vc (L)") # Table 2 'VC, L' = 13 (16)
    lps_act_inf <- log(930); label("Hepatic active uptake clearance CLactive,0 (unbound) in Caucasian 521TT subjects (L/h)") # Table 2 'CLactive,0, L/h' = 930 (15)
    lki_oatp1b_rifampicin <- log(1.44); label("Total rifampicin inhibition constant Ki for CLactive,u (umol/L)") # Table 2 'Ki, uM' = 1.44 (10)

    # Covariate effects -- Table 2 'Covariates' rows, Eqs. 8-11
    frax_slco1b1 <- 0.486; label("Surrogate FRAX of the SLCO1B1 521CC effect; COVGEN = 1/(1 + FRAX) (unitless)") # Table 2 'FRAX' = 0.486 (13); COVGEN = 0.673 (Table 2 footnote d)
    cov_race_indian_ps_act <- 0.323; label("Fractional decrease in CLactive,u in Asian-Indian relative to Caucasian subjects COVRACE (fraction)") # Table 2 'COVRACE' = 0.323 (16)
    cov_sexf_ksyn <- 0.26; label("Fractional decrease in ksyn in women relative to men COVSEX (fraction)") # Table 2 'COVSEX' = 0.26 (21)

    # Fixed system and CPI-specific parameters -- deposited control stream
    # $PK block (as-run values), cross-checked against Table S4.
    q_liver <- fixed(92.7); label("Hepatic blood flow QH (L/h)") # control stream QH = 92.7; Table S4 92.7 L/h
    v_liver <- fixed(1.6); label("Total liver volume (L)") # control stream VL = 1.6
    fvasc_liver <- fixed(0.115); label("Fraction of liver volume that is liver vascular space (fraction)") # control stream VLB = VL*0.115 = 0.184 L (Table S4 V_LB = 0.184 L); VLT = VL*(1-0.115) = 1.416 L
    hepatocellularity <- fixed(120); label("Hepatocellularity; per g liver (10^6 cells/g)") # Methods: 120 x 10^6 cells/g of liver; control stream NHEPS = VLT*1000*120
    ps_dif_invitro <- fixed(0.76); label("In-vitro passive hepatic clearance CLpassive,u (uL/min/10^6 cells)") # Table S2 / Table S4 = 0.76; control stream CLPASS = 0.76
    fu_liver_cell <- fixed(0.19); label("Fraction unbound in liver tissue fuLT (fraction)") # Table S2 fu,cell = 0.19; Table S4; control stream FULT = 0.19
    fu <- fixed(0.069); label("Fraction unbound in plasma fu,p (fraction)") # Results: fu,p = 0.069; Table S4; control stream FUP = 0.069
    bpr <- fixed(0.63); label("CPI blood-to-plasma ratio (unitless)") # control stream BP = 0.63; Table S4 B:P = 0.628
    fl_syn <- fixed(1); label("Fraction of ksyn released into liver tissue FLsyn (fraction)") # Table 2 column 'kSYN in liver (FLsyn = 1)'; Eqs. 12-13

    # BSV and BOV -- Table 2 '%' columns converted with omega^2 = log(1 + CV^2)
    etalksyn ~ 0.0053149 # Table 2 BSV ksyn 7.3% (RSE 87): log(1 + 0.073^2)
    etalcl_bile ~ 0.025278 # Table 2 BSV CLB 16% (RSE 28): log(1 + 0.160^2)
    etalcl_renal ~ 0.018061 # Table 2 BSV CLR 13.5% (RSE 28): log(1 + 0.135^2)
    etalvc ~ 0.060155 # Table 2 BSV VC 24.9% (RSE 29): log(1 + 0.249^2)
    etaiov_cl_bile_1 ~ 0.019963 # Table 2 BOV CLB 14.2% (RSE 16): log(1 + 0.142^2)
    etaiov_cl_bile_2 ~ fixed(0.019963) # same BOV variance (control stream OMEGA BLOCK(1) SAME)
    etaiov_cl_bile_3 ~ fixed(0.019963) # same BOV variance (control stream OMEGA BLOCK(1) SAME)

    # Residual error -- combined proportional + additive (control stream
    # W = sqrt(F^2*THETA(9)^2 + THETA(10)^2), i.e. variances add)
    propSd <- 0.133; label("Proportional residual error, plasma CPI (fraction)") # Table 2 'sigma prop (%) - plasma' = 13.3 (5)
    addSd <- fixed(0.001); label("Additive residual error, plasma CPI (nmol/L)") # Table 2 'sigma add, nM - plasma' = 0.001 FIXED
    propSd_Ucpi <- 0.349; label("Proportional residual error, urine CPI amount (fraction)") # Table 2 'sigma prop (%) - urine' = 34.9 (8)
    addSd_Ucpi <- 2.18; label("Additive residual error, urine CPI amount (nmol)") # Table 2 'sigma add, nMol - urine' = 2.18 (59)
  })

  model({
    # Between-occasion variability on biliary clearance
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_cl_bile <- oc1 * etaiov_cl_bile_1 + oc2 * etaiov_cl_bile_2 + oc3 * etaiov_cl_bile_3

    # Covariates (Eqs. 8-11): GEN = 0 (521TT), 0.5 (521TC), 1 (521CC)
    gen <- 0.5 * SNP_SLCO1B1_RS4149056_HET + SNP_SLCO1B1_RS4149056_HOM
    cov_gen <- 1 / (1 + frax_slco1b1)

    ksyn <- exp(lksyn + etalksyn) * (1 - SEXF * cov_sexf_ksyn)
    cl_bile <- exp(lcl_bile + etalcl_bile + iov_cl_bile)
    cl_renal <- exp(lcl_renal + etalcl_renal)
    vc <- exp(lvc + etalvc)
    ki_oatp1b_rifampicin <- exp(lki_oatp1b_rifampicin)
    ps_act_inf <- exp(lps_act_inf) * (1 - RACE_INDIAN * cov_race_indian_ps_act) * (1 - gen * cov_gen)

    # Liver volumes and in-vitro-to-in-vivo scaling of passive clearance:
    # uL/min/10^6 cells x 10^6 cells/g x g liver tissue (1 g/mL) x 60e-6 -> L/h
    v_is_liver <- v_liver * fvasc_liver
    v_int_liver <- v_liver * (1 - fvasc_liver)
    ps_dif <- ps_dif_invitro * hepatocellularity * v_int_liver * 1000 * 60 / 1e6
    fu_blood <- fu / bpr

    # Competitive rifampicin inhibition of active uptake (Eqs. 6-7)
    ps_act_eff <- ps_act_inf / (1 + CP_RIF_UM / ki_oatp1b_rifampicin)

    # Inhibitor-free steady state (all derivatives zero, baseline ps_act_inf),
    # used as the initial condition so a solve starts at the CPI baseline.
    clint_ss <- (ps_dif + ps_act_inf) * cl_bile / (ps_dif + cl_bile)
    a_ss <- fu_blood * clint_ss
    g_ss <- ps_dif * fl_syn * ksyn / (ps_dif + cl_bile)
    c_blood_ss <- ((1 - fl_syn) * ksyn + q_liver * g_ss / (q_liver + a_ss)) /
      (cl_renal + q_liver * a_ss / (q_liver + a_ss))
    c_is_ss <- (q_liver * c_blood_ss + g_ss) / (q_liver + a_ss)
    c_int_ss <- (fu_blood * (ps_dif + ps_act_inf) * c_is_ss + fl_syn * ksyn) /
      (fu_liver_cell * (ps_dif + cl_bile))
    central(0) <- c_blood_ss * vc
    is_liver(0) <- c_is_ss * v_is_liver
    int_liver(0) <- c_int_ss * v_int_liver

    c_blood <- central / vc
    c_is_liver <- is_liver / v_is_liver
    c_int_liver <- int_liver / v_int_liver

    # Eqs. 1-5 (6-7 with inhibition; 12-13 with FLsyn), written on amounts
    d/dt(central) <- (1 - fl_syn) * ksyn - cl_renal * c_blood + q_liver * (c_is_liver - c_blood)
    d/dt(is_liver) <- q_liver * (c_blood - c_is_liver) +
      ps_dif * (fu_liver_cell * c_int_liver - fu_blood * c_is_liver) -
      ps_act_eff * fu_blood * c_is_liver
    d/dt(int_liver) <- fl_syn * ksyn +
      ps_dif * (fu_blood * c_is_liver - fu_liver_cell * c_int_liver) +
      ps_act_eff * fu_blood * c_is_liver -
      cl_bile * fu_liver_cell * c_int_liver
    d/dt(urine) <- cl_renal * c_blood
    d/dt(a_bile) <- cl_bile * fu_liver_cell * c_int_liver

    # Outputs: plasma CPI (nmol/L) and urine CPI amount (nmol) since the
    # last reset of the urine compartment (one collection interval)
    Cc <- c_blood / bpr
    Ucpi <- urine

    Cc ~ add(addSd) + prop(propSd)
    Ucpi ~ add(addSd_Ucpi) + prop(propSd_Ucpi)
  })
}
