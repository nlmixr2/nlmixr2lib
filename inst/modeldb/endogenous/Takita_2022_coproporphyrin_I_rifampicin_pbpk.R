Takita_2022_coproporphyrin_I_rifampicin_pbpk <- function() {
  description <- "PBPK (semi-mechanistic liver, Monolix). Coproporphyrin I (CPI), the endogenous OATP1B biomarker, jointly modelled with a one-compartment rifampicin perpetrator model in healthy adults and patients with chronic kidney disease (CKD) (Takita 2022, extending the healthy-population CPI model of Takita 2021, modellib('Takita_2021_coproporphyrin_I_bloodSynthesis_pbpk')). Final (main) model, Table 1: CKD reduces hepatic OATP1B-mediated active uptake of CPI in both OATP1B and minor non-OATP1B routes. Five CPI states (blood/central, liver vascular is_liver, liver tissue int_liver, urine, cumulative bile a_bile) plus one rifampicin state (rif_central). CPI is synthesised at a zero-order rate ksyn into blood, exchanges with the liver vascular space at hepatic blood flow, enters hepatocytes by OATP1B active uptake (CLactive) and bidirectional passive diffusion (CLpassive) on unbound concentrations, and leaves by biliary clearance from liver tissue and renal clearance from blood. CKD-related changes: fu,p rises with lower plasma albumin, CLactive falls 29%/39% in mild/moderate-to-severe CKD, CLR falls with eGFR, and ksyn falls in moderate-to-severe CKD. Rifampicin (600 mg oral, zero-order absorption) competitively inhibits CPI CLactive through its total plasma concentration. Outputs: plasma CPI (nmol/L), urine CPI amount (nmol) and total plasma rifampicin (umol/L)."
  reference <- paste(
    "Takita H, Scotcher D, Chu X, Yee KL, Ogungbenro K, Galetin A.",
    "Coproporphyrin I as an Endogenous Biomarker to Detect Reduced OATP1B",
    "Activity and Shift in Elimination Route in Chronic Kidney Disease.",
    "Clin Pharmacol Ther. 2022;112(3):615-626.",
    "doi:10.1002/cpt.2672.",
    "Extends the healthy-population CPI PBPK model of Takita et al. (2021)",
    "CPT Pharmacometrics Syst Pharmacol 10(2):137-147 (doi:10.1002/psp4.12582);",
    "see modellib('Takita_2021_coproporphyrin_I_bloodSynthesis_pbpk').",
    sep = " "
  )
  vignette <- "Takita_2022_coproporphyrin_I"
  units <- list(time = "h", dosing = "umol", concentration = "nmol/L")

  paper_specific_compartments <- c("rif_central")
  dosing <- "rif_central"

  paper_specific_parameters <- c(
    "lps_act",
    "lki_oatp1b_rifampicin",
    "ps_dif_invitro",
    "fu_liver_cell",
    "fu_plasma_healthy",
    "alb_hv",
    "cov_clact_g2",
    "cov_clact_g34",
    "cov_clr",
    "cov_ksyn",
    "ltk0_rif",
    "ltlag_rif",
    "lv_rif",
    "lcl_rif",
    "cov_tk0_sexf",
    "cov_v_wt",
    "cov_cl_wt",
    "wt_ref_rif",
    "etaltk0_rif",
    "etaltlag_rif",
    "etalv_rif",
    "etalcl_rif",
    "propSd_Ucpi",
    "addSd_Ucpi",
    "propSd_rif",
    "addSd_rif"
  )

  compartmentData <- list(
    central = list(analyte = "coproporphyrin I", units = "nmol", specimen = "whole blood", verified = TRUE),
    is_liver = list(analyte = "coproporphyrin I", units = "nmol", specimen = "whole blood", verified = TRUE),
    int_liver = list(analyte = "coproporphyrin I", units = "nmol", specimen = "tissue", verified = TRUE),
    urine = list(analyte = "coproporphyrin I", units = "nmol", specimen = "urine", verified = TRUE),
    a_bile = list(analyte = "coproporphyrin I", units = "nmol", specimen = "bile", verified = TRUE),
    rif_central = list(analyte = "rifampicin", units = "umol", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight, driving rifampicin clearance and volume via power scaling (reference 83 kg, the cohort median).",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. Used only for the rifampicin sub-model; CPI liver volume is held at a fixed 1.6 L.",
      source_name = "WT"
    ),
    SEXF = list(
      description = "Female sex indicator: 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Takita 2022 Eq. S18: rifampicin zero-order absorption duration Tk0 is Tk0,male * (1 + COV_Tk0,SEX) in women. Deposited Monolix SEX column coded 1 = male, 2 = female; SEXF = as.integer(SEX == 2). Time-fixed.",
      source_name = "SEX"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate corrected for body surface area, used as the renal-function covariate on CPI renal clearance (reference 120 mL/min) and on CPI synthesis in moderate-to-severe CKD (reference 60 mL/min).",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Takita 2022 Eqs. 4-5 and the combined Monolix model use EGFRBSA (BSA-corrected eGFR, mL/min) as a continuous covariate; CLR,CPI = CLR,HV * (eGFR/120)^COV_CLR and, in moderate-to-severe CKD only, ksyn = ksyn,HV&mild * (eGFR/60)^COV_ksyn. The deposited data carried a nominally separate GFR regressor column that is the same individual eGFR; both are represented here by CRCL. Time-fixed.",
      source_name = "EGFRBSA / GFR"
    ),
    ALB = list(
      description = "Plasma albumin concentration, driving the CKD-related increase in CPI fraction unbound in plasma (Takita 2022 Eq. 2).",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Canonical ALB is SI g/L; the paper reports g/dL (healthy mean 4.39 g/dL, Table S1). model() converts ALB to g/dL inline (alb_gdL = ALB * 0.1) so fu,p,i = 1/(1 + (1 - fu_hv) * alb_gdL / (fu_hv * alb_hv)) with fu_hv = 0.069 and alb_hv = 4.39 g/dL reproduces Eq. 2. Time-fixed.",
      source_name = "Alb"
    ),
    CHRONIC_KIDNEY_DISEASE_STAGE = list(
      description = "KDIGO chronic kidney disease stage from eGFR: 1 = healthy (>90), 2 = mild (60-89), 3 = moderate (30-59), 4 = severe (15-29 mL/min/1.73 m2).",
      units = "(categorical)",
      type = "categorical",
      reference_category = "1 (healthy)",
      notes = "Takita 2022 gates the categorical CKD effects on CPI active uptake and synthesis by stage (deposited Monolix CKD_2 regressor, coded 1-4). CLactive is reduced by COV_CLactive,G2 in mild CKD (stage 2) and by COV_CLactive,G34 in moderate-to-severe CKD (stages 3-4); the ksyn eGFR power term applies only in stages 3-4. End-stage (stage 5) patients were excluded from the analysis. Time-fixed.",
      source_name = "CKD_2"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 32L,
    n_studies = 1L,
    age_range = "Adults; no clear difference in age across CKD groups (Tatosian 2020 source study).",
    weight_range = "Reference 83 kg (cohort median used for rifampicin weight scaling).",
    disease_state = "Normal renal function to severe (stage 4) chronic kidney disease; end-stage (eGFR < 15 mL/min/1.73 m2) excluded.",
    dose_range = "CPI is endogenous (no exogenous dose). A single 600 mg oral rifampicin dose was given on the interaction occasion; a microdose probe cocktail (including pitavastatin) was given on both occasions.",
    regions = "Single clinical study (Tatosian et al. 2020).",
    notes = "Reported clinical data from 32 individuals categorised by eGFR into healthy (>90), mild (60-89), moderate (30-59) and severe (15-29 mL/min/1.73 m2) CKD, 6-7 per group (Takita 2022 Methods, from Tatosian et al. 2020 Clin Pharmacol Ther 108(3):529-541). Fit in Monolix 2019R2 with log-normal between-participant variability and combined proportional + additive residual error."
  )

  ini({
    # CPI structural parameters -- Takita 2022 Table 1, CPI population
    # (fixed-effect) estimates (RSE %), final (main) model.
    lksyn <- log(10.6); label("CPI synthesis rate ksyn in healthy and mild CKD (nmol/h)") # Table 1 'ksyn,HV&mild (nMol/h)' = 10.6 (11)
    lcl_bile <- log(7.23); label("CPI biliary clearance from unbound liver tissue CLB (L/h)") # Table 1 'CLB,CPI (L/h)' = 7.23 (13)
    lcl_renal <- log(4.58); label("CPI renal clearance from blood CLR in healthy subjects (L/h)") # Table 1 'CLR,CPI,HV (L/h)' = 4.58 (12)
    lvc <- log(11); label("Volume of the CPI blood (central) compartment Vc (L)") # Table 1 'VC,CPI (L)' = 11 (17)
    lps_act <- log(1040); label("CPI hepatic OATP1B active uptake clearance CLactive in healthy subjects (L/h)") # Table 1 'CLactive,CPI (L/h)' = 1040 (22)
    lki_oatp1b_rifampicin <- log(0.345); label("Total rifampicin inhibition constant Ki for CPI CLactive (umol/L)") # Table 1 'Ki,total (uM)' = 0.345 (6)

    # CKD covariate effects on CPI -- Table 1 'Covariates' rows (Eqs. 3-5)
    cov_clact_g2 <- 0.29; label("Fractional decrease in CPI CLactive in mild CKD relative to healthy COV_CLactive,G2 (fraction)") # Table 1 PTV 'COV_CLactive,G2' = 0.29 (3); same CKD effect applied to CPI CLactive
    cov_clact_g34 <- 0.39; label("Fractional decrease in CPI CLactive in moderate-to-severe CKD relative to healthy COV_CLactive,G34 (fraction)") # Table 1 PTV 'COV_CLactive,G34' = 0.39 (7); same CKD effect applied to CPI CLactive
    cov_clr <- 1.05; label("Power coefficient of eGFR on CPI renal clearance COV_CLR (unitless)") # Table 1 'COV_CLR' = 1.05 (10)
    cov_ksyn <- 0.225; label("Power coefficient of eGFR on CPI synthesis in moderate-to-severe CKD COV_ksyn (unitless)") # Table 1 'COV_ksyn' = 0.225 (10)

    # Fixed CPI system / physiological parameters -- deposited Monolix method
    # file (as-run values), cross-checked against Table 1 and Takita 2021.
    q_liver <- fixed(92.7); label("Hepatic blood flow QH (L/h)") # method file qh = 92.7
    v_liver <- fixed(1.6); label("Total liver volume (L)") # method file vl = 1.6
    fvasc_liver <- fixed(0.115); label("Fraction of liver volume that is liver vascular space (fraction)") # method file vlb = vl*0.115, vlt = vl*(1-0.115)
    hepatocellularity <- fixed(120); label("Hepatocellularity; per g liver (10^6 cells/g)") # method file nheps = vlt*1000*120
    ps_dif_invitro <- fixed(0.76); label("In-vitro passive hepatic clearance CLpassive (uL/min/10^6 cells)") # method file clpass = 0.76 (scaled: 7.75 L/h, Table 1 CLpassive,CPI 7.7 FIXED)
    fu_liver_cell <- fixed(0.19); label("Fraction unbound in liver tissue fuLT (fraction)") # method file fult = 0.19
    bpr <- fixed(0.628); label("CPI blood-to-plasma ratio (unitless)") # method file bp = 0.628
    fu_plasma_healthy <- fixed(0.069); label("CPI fraction unbound in plasma in healthy subjects fu,p,HV (fraction)") # Methods: fu,p,HV = 0.069 (ref 25)
    alb_hv <- fixed(4.39); label("Mean plasma albumin in healthy subjects (g/dL)") # Methods / Table S1 healthy albumin = 4.39 g/dL

    # Rifampicin one-compartment perpetrator model -- Table 1 RIF rows (Eqs. S16-S20)
    lcl_rif <- log(6.35); label("Rifampicin clearance CLRIF at the 83 kg reference (L/h)") # Table 1 'CLRIF (L/h)' = 6.35 (6)
    lv_rif <- log(38.3); label("Rifampicin volume of distribution VRIF at the 83 kg reference (L)") # Table 1 'VRIF (L)' = 38.3 (6)
    ltk0_rif <- log(0.716); label("Rifampicin zero-order absorption duration Tk0 in men (h)") # Table 1 'Tk0,RIF,male (h)' = 0.716 (12)
    ltlag_rif <- log(0.401); label("Rifampicin absorption lag time Tlag (h)") # Table 1 'Tlag,RIF (h)' = 0.401 (17)
    cov_tk0_sexf <- 0.639; label("Fractional increase in rifampicin Tk0 in women relative to men COV_Tk0,SEX (fraction)") # Table 1 'COV_Tk0,SEX' = 0.639 (37)
    cov_cl_wt <- 0.933; label("Power coefficient of body weight on rifampicin clearance COV_CLrif,BW (unitless)") # Table 1 'COV_CLrif,BW' = 0.933 (29)
    cov_v_wt <- 1.01; label("Power coefficient of body weight on rifampicin volume COV_Vrif,BW (unitless)") # Table 1 'COV_Vrif,BW' = 1.01 (28)
    wt_ref_rif <- fixed(83); label("Reference body weight for rifampicin weight scaling (kg)") # Eq. S20: BW_REF = 83 kg (median of all individuals)

    # Between-participant variability -- Table 1 BPV (%) converted with
    # omega^2 = log(1 + CV^2); CPI etas.
    etalksyn ~ 0.017797 # Table 1 BPV ksyn 13.4% (RSE 26): log(1 + 0.134^2)
    etalcl_renal ~ 0.10575 # Table 1 BPV CLR,CPI 33.4% (RSE 17): log(1 + 0.334^2)
    etalps_act ~ 0.080222 # Table 1 BPV CLactive,CPI 28.9% (RSE 19): log(1 + 0.289^2)

    # Rifampicin etas; VRIF and CLRIF correlated (Corr = 0.668)
    etaltk0_rif ~ 0.114915 # Table 1 BPV Tk0,RIF 34.9% (RSE 22): log(1 + 0.349^2)
    etaltlag_rif ~ 0.459778 # Table 1 BPV Tlag,RIF 76.4% (RSE 18): log(1 + 0.764^2)
    etalcl_rif + etalv_rif ~ c(
      0.066398, # Table 1 BPV CLRIF 26.2% (RSE 15): log(1 + 0.262^2)
      0.044845, # Corr VRIF-CLRIF 0.668 (RSE 19): 0.668 * sqrt(0.066398 * 0.067876)
      0.067876 # Table 1 BPV VRIF 26.5% (RSE 16): log(1 + 0.265^2)
    )

    # Residual error -- combined proportional + additive, per output
    propSd <- 0.186; label("Proportional residual error, plasma CPI (fraction)") # Table 1 'sigma prop (%) - CPI plasma' = 18.6 (4)
    addSd <- fixed(0.0005); label("Additive residual error, plasma CPI (nmol/L)") # Table 1 'sigma add (nM) - CPI plasma' = 0.0005 FIXED
    propSd_Ucpi <- 0.474; label("Proportional residual error, urine CPI amount (fraction)") # Table 1 'sigma prop (%) - CPI urine' = 47.4 (6)
    addSd_Ucpi <- fixed(0.01); label("Additive residual error, urine CPI amount (nmol)") # Table 1 'sigma add (nMol) - CPI urine' = 0.01 FIXED
    propSd_rif <- 0.161; label("Proportional residual error, plasma rifampicin (fraction)") # Table 1 'sigma prop (%) - RIF' = 16.1 (8)
    addSd_rif <- fixed(0.2); label("Additive residual error, plasma rifampicin (umol/L)") # Table 1 'sigma add (uM) - RIF' = 0.2 FIXED
  })

  model({
    # CKD covariates (Eqs. 2-5), gated by KDIGO stage
    stage <- CHRONIC_KIDNEY_DISEASE_STAGE
    # fu,p from individual plasma albumin (Eq. 2); ALB is SI g/L -> g/dL
    alb_gdL <- ALB * 0.1
    fu <- 1 / (1 + (1 - fu_plasma_healthy) * alb_gdL / (fu_plasma_healthy * alb_hv))
    # CKD effect on active uptake: 0% (healthy), COV_G2 (mild), COV_G34 (mod/severe)
    ckd_active <- (stage <= 1) * 1 +
      (stage == 2) * (1 - cov_clact_g2) +
      (stage >= 3) * (1 - cov_clact_g34)
    # CKD effect on ksyn: eGFR power term only in moderate-to-severe CKD
    ksyn_ckd <- (stage >= 3) * (CRCL / 60)^cov_ksyn + (stage < 3) * 1

    # CPI individual parameters
    ksyn <- exp(lksyn + etalksyn) * ksyn_ckd
    cl_bile <- exp(lcl_bile)
    cl_renal <- exp(lcl_renal + etalcl_renal) * (CRCL / 120)^cov_clr
    vc <- exp(lvc)
    ps_act_inf <- exp(lps_act + etalps_act) * ckd_active
    ki_oatp1b_rifampicin <- exp(lki_oatp1b_rifampicin)

    # Liver volumes and in-vitro-to-in-vivo scaling of passive clearance:
    # uL/min/10^6 cells x 10^6 cells/g x g liver tissue (1 g/mL) x 60e-6 -> L/h
    v_is_liver <- v_liver * fvasc_liver
    v_int_liver <- v_liver * (1 - fvasc_liver)
    ps_dif <- ps_dif_invitro * hepatocellularity * v_int_liver * 1000 * 60 / 1e6
    fu_blood <- fu / bpr

    # Rifampicin individual parameters (Eqs. S18-S20)
    cl_rif <- exp(lcl_rif + etalcl_rif) * (WT / wt_ref_rif)^cov_cl_wt
    v_rif <- exp(lv_rif + etalv_rif) * (WT / wt_ref_rif)^cov_v_wt
    tk0_rif <- exp(ltk0_rif + etaltk0_rif) * (1 + SEXF * cov_tk0_sexf)
    tlag_rif <- exp(ltlag_rif + etaltlag_rif)

    # Rifampicin total plasma concentration drives competitive inhibition
    rif_conc <- rif_central / v_rif
    ps_act_eff <- ps_act_inf / (1 + rif_conc / ki_oatp1b_rifampicin)

    # Inhibitor-free steady state (rif_conc = 0 at baseline), CPI synthesised
    # into blood (FLsyn = 0), used as the CPI initial condition
    clint_ss <- (ps_dif + ps_act_inf) * cl_bile / (ps_dif + cl_bile)
    a_ss <- fu_blood * clint_ss
    c_blood_ss <- ksyn / (cl_renal + q_liver * a_ss / (q_liver + a_ss))
    c_is_ss <- q_liver * c_blood_ss / (q_liver + a_ss)
    c_int_ss <- fu_blood * (ps_dif + ps_act_inf) * c_is_ss /
      (fu_liver_cell * (ps_dif + cl_bile))
    central(0) <- c_blood_ss * vc
    is_liver(0) <- c_is_ss * v_is_liver
    int_liver(0) <- c_int_ss * v_int_liver

    c_blood <- central / vc
    c_is_liver <- is_liver / v_is_liver
    c_int_liver <- int_liver / v_int_liver

    # Rifampicin: zero-order absorption (dur) with lag, one-compartment
    dur(rif_central) <- tk0_rif
    alag(rif_central) <- tlag_rif

    # CPI ODEs (Eqs. 1-5 on amounts; synthesis into blood, FLsyn = 0)
    d/dt(central) <- ksyn - cl_renal * c_blood + q_liver * (c_is_liver - c_blood)
    d/dt(is_liver) <- q_liver * (c_blood - c_is_liver) +
      ps_dif * (fu_liver_cell * c_int_liver - fu_blood * c_is_liver) -
      ps_act_eff * fu_blood * c_is_liver
    d/dt(int_liver) <- ps_dif * (fu_blood * c_is_liver - fu_liver_cell * c_int_liver) +
      ps_act_eff * fu_blood * c_is_liver -
      cl_bile * fu_liver_cell * c_int_liver
    d/dt(urine) <- cl_renal * c_blood
    d/dt(a_bile) <- cl_bile * fu_liver_cell * c_int_liver
    d/dt(rif_central) <- -cl_rif * rif_conc

    # Outputs: plasma CPI (nmol/L), urine CPI amount (nmol), plasma rifampicin (umol/L)
    Cc <- c_blood / bpr
    Ucpi <- urine
    Cc_rif <- rif_conc

    Cc ~ add(addSd) + prop(propSd)
    Ucpi ~ add(addSd_Ucpi) + prop(propSd_Ucpi)
    Cc_rif ~ add(addSd_rif) + prop(propSd_rif)
  })
}
