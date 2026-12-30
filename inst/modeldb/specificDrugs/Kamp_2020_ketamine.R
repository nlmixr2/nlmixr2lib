Kamp_2020_ketamine <- function() {
  description <- "Joint population PK model of ketamine and its metabolites norketamine, dehydronorketamine (DHNK) and hydroxynorketamine (HNK) after intravenous racemic ketamine or S-ketamine (esketamine) in healthy adult volunteers (Kamp 2020). The S- and R-enantiomer chains are resolved explicitly (20 ODE states): each ketamine enantiomer is a two-compartment disposition model whose elimination feeds, in full, a two-compartment metabolic delay chain forming norketamine (two-compartment disposition); norketamine elimination splits by a fixed 30 percent : 70 percent ratio into dehydronorketamine (one metabolic delay compartment, one-compartment disposition) and hydroxynorketamine (no metabolic compartment, two-compartment disposition). HNK was assayed only as the sum of S- and R-concentrations, so the two HNK sub-chains carry identical disposition parameters and the observed output Cc_hnk = Cc_shnk + Cc_rhnk is their sum. The central volumes of norketamine, DHNK and HNK are set equal to the ketamine central volume (non-identifiable from metabolite-only data). R-enantiomer elimination clearances are 11.5-49.3 percent lower than S; sodium nitroprusside raises ketamine CL and Q; the racemic formulation raises DHNK mean transit time and HNK intercompartmental clearance. Clearances are allometrically scaled to 70 kg (exponent 0.75) and volumes to 70 kg (exponent 1). All states are carried in mg S-ketamine equivalents so that metabolite formation conserves moles; concentrations are reported in nmol/mL. Racemic ketamine is dosed as two infusion records, half the dose into central_s_enant and half into central_r_enant; esketamine is dosed into central_s_enant only. Time is in hours; mean transit times are entered in minutes and converted in model()."
  reference <- paste(
    "Kamp J, Jonkman K, van Velzen M, Aarts L, Niesters M, Dahan A, Olofsen E.",
    "Pharmacokinetics of ketamine and its major metabolites norketamine,",
    "hydroxynorketamine, and dehydronorketamine: a model-based analysis.",
    "Br J Anaesth. 2020;125(5):750-761. doi:10.1016/j.bja.2020.06.067",
    sep = " "
  )
  vignette <- "Kamp_2020_ketamine"
  units <- list(time = "h", dosing = "mg", concentration = "nmol/mL")
  dosing <- c("central_s_enant", "central_r_enant")

  covariateData <- list(
    WT = list(
      description = "Body weight (kg).",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Kamp 2020 scales all clearances by (WT/70)^0.75 and all volumes by (WT/70); the reference weight is 70 kg (Methods, 'Model development'). The exponents 0.75 and 1 are stated in the text and fixed here.",
      source_name = "WT"
    ),
    OCC = list(
      description = "Study occasion (visit) index for inter-occasion variability: 1, 2, 3 or 4.",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Kamp 2020 is a four-visit crossover (racemic/placebo, racemic/SNP, S-ketamine/placebo, S-ketamine/SNP, in random order). Inter-occasion variability is drawn afresh for each distinct OCC value on ketamine V1 and CL, norketamine V2 and Q, DHNK CL, and HNK CL and Q. Supply an integer per record; the nested etaiov terms are drawn per OCC level and are ignored by zeroRe().",
      source_name = "OCC"
    ),
    CONMED_NITROPRUSSIDE = list(
      description = "Concomitant intravenous sodium nitroprusside (SNP) infusion indicator: 1 = SNP 0.5 ug/kg/min co-infused, 0 = placebo.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo)",
      notes = "Kamp 2020 Table 1: SNP raises ketamine elimination clearance by 9.2 percent and ketamine intercompartmental clearance by 21.6 percent; no effect on the metabolites. Member of the auto-approved CONMED_<INN> family.",
      source_name = "SNP"
    ),
    FORM_KETAMINE_RACEMIC = list(
      description = "Ketamine formulation indicator: 1 = racemic RS-ketamine infused, 0 = S-ketamine (esketamine) infused.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (S-ketamine / esketamine)",
      notes = "Kamp 2020 Table 1: racemic formulation raises DHNK mean transit time by 20 percent and HNK intercompartmental clearance by 114 percent. Member of the auto-approved FORM_<drug>_<formulation> family. For a racemic infusion set this to 1 on both the S- and R-enantiomer dose records.",
      source_name = "RACEMIC"
    )
  )

  compartmentData <- list(
    central_s_enant = list(analyte = "S-ketamine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_s_enant = list(analyte = "S-ketamine", units = "mg", specimen = "tissue", verified = TRUE),
    transit1_snk = list(analyte = "S-ketamine", units = "mg", specimen = "not applicable", verified = TRUE),
    transit2_snk = list(analyte = "S-ketamine", units = "mg", specimen = "not applicable", verified = TRUE),
    central_snk = list(
      analyte = "S-norketamine",
      units = "mg S-ketamine equivalents",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_snk = list(
      analyte = "S-norketamine",
      units = "mg S-ketamine equivalents",
      specimen = "tissue",
      verified = TRUE
    ),
    transit1_sdhnk = list(
      analyte = "S-norketamine",
      units = "mg S-ketamine equivalents",
      specimen = "not applicable",
      verified = TRUE
    ),
    central_sdhnk = list(
      analyte = "S-dehydronorketamine",
      units = "mg S-ketamine equivalents",
      specimen = "plasma",
      verified = TRUE
    ),
    central_shnk = list(
      analyte = "S-hydroxynorketamine",
      units = "mg S-ketamine equivalents",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_shnk = list(
      analyte = "S-hydroxynorketamine",
      units = "mg S-ketamine equivalents",
      specimen = "tissue",
      verified = TRUE
    ),
    central_r_enant = list(analyte = "R-ketamine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_r_enant = list(analyte = "R-ketamine", units = "mg", specimen = "tissue", verified = TRUE),
    transit1_rnk = list(analyte = "R-ketamine", units = "mg", specimen = "not applicable", verified = TRUE),
    transit2_rnk = list(analyte = "R-ketamine", units = "mg", specimen = "not applicable", verified = TRUE),
    central_rnk = list(
      analyte = "R-norketamine",
      units = "mg S-ketamine equivalents",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_rnk = list(
      analyte = "R-norketamine",
      units = "mg S-ketamine equivalents",
      specimen = "tissue",
      verified = TRUE
    ),
    transit1_rdhnk = list(
      analyte = "R-norketamine",
      units = "mg S-ketamine equivalents",
      specimen = "not applicable",
      verified = TRUE
    ),
    central_rdhnk = list(
      analyte = "R-dehydronorketamine",
      units = "mg S-ketamine equivalents",
      specimen = "plasma",
      verified = TRUE
    ),
    central_rhnk = list(
      analyte = "R-hydroxynorketamine",
      units = "mg S-ketamine equivalents",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_rhnk = list(
      analyte = "R-hydroxynorketamine",
      units = "mg S-ketamine equivalents",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "19-28 years",
    age_mean = "23 years (SD 2)",
    weight_range = "60-98 kg",
    weight_mean = "83 kg (SD 9)",
    height_mean = "186 cm (SD 6; range 175-193)",
    bmi_mean = "24.0 kg/m^2 (SD 2.1; range 19.5-28.4)",
    sex_female_pct = NA,
    disease_state = "Healthy volunteers.",
    dose_range = "Escalating i.v. infusions over 0-180 min. RS-ketamine: 0.28, 0.57 and 1.14 mg/kg/h over successive hours; S-ketamine (esketamine): 0.14, 0.28 and 0.57 mg/kg/h. Each of the four visits also received i.v. sodium nitroprusside 0.5 ug/kg/min or placebo.",
    regions = "Netherlands (Leiden University Medical Center).",
    n_observations = "Arterial plasma ketamine, norketamine, DHNK and HNK at 0, 2, 6, 30, 59, 62, 66, 100, 119, 122, 126, 150, 179, 182, 186, 195, 210 and 300 min after the start of the ketamine infusion, on each of four visits.",
    notes = "Dutch Cochrane Center 5359. Double-blind, randomised, four-way crossover: each subject received racemic ketamine (visits A, B) and S-ketamine (visits C, D), with i.v. SNP on visits B and D and placebo on visits A and C. 20 healthy volunteers completed all four visits (one visit of one subject lacked an arterial line). Ketamine, norketamine and DHNK were assayed enantioselectively; HNK was measured only as total S+R. Concentrations were converted from ng/mL to nmol/mL before modelling. The study population was all male (sex not tabulated; sex_female_pct set to NA)."
  )

  ini({
    # --- Ketamine disposition (two-compartment), S-enantiomer = reference (Kamp 2020 Table 1) ---
    lvc <- log(25.8); label("Ketamine central volume V1 at 70 kg (L)") # Table 1: ketamine V1 = 25.8 L/70 kg, SEE 1.5
    lvp <- log(115); label("Ketamine peripheral volume V2 at 70 kg (L)") # Table 1: ketamine V2 = 115 L/70 kg, SEE 5.8
    lcl <- log(106.8); label("Ketamine elimination clearance CL at 70 kg (L/h)") # Table 1: ketamine CL = 106.8 L/h at 70 kg, SEE 3.2
    lq <- log(126); label("Ketamine intercompartmental clearance Q at 70 kg (L/h)") # Table 1: ketamine Q = 126 L/h at 70 kg, SEE 6.3

    # --- Norketamine (two metabolic delay compartments + two-compartment disposition); S = reference ---
    lcl_snk <- log(59.9); label("Norketamine elimination clearance CL, S-enantiomer reference, at 70 kg (L/h)") # Table 1: norketamine CL = 59.9 L/h at 70 kg, SEE 3.6
    lq_snk <- log(196.2); label("Norketamine intercompartmental clearance Q, S-enantiomer reference, at 70 kg (L/h)") # Table 1: norketamine Q = 196.2 L/h at 70 kg, SEE 9.8
    lvp_snk <- log(240); label("Norketamine peripheral volume V2 at 70 kg (L)") # Table 1: norketamine V2 = 240 L/70 kg, SEE 19.2
    lmtt_snk <- log(26.6); label("Norketamine metabolic mean transit time MTT (min)") # Table 1: norketamine MTT = 26.6 min, SEE 2.1

    # --- Dehydronorketamine (one metabolic delay compartment + one-compartment disposition); S = reference ---
    lcl_sdhnk <- log(185.4); label("DHNK elimination clearance CL, S-enantiomer reference, at 70 kg (L/h)") # Table 1: DHNK CL = 185.4 L/h at 70 kg, SEE 20.39
    lmtt_sdhnk <- log(36.9); label("DHNK metabolic mean transit time MTT, S-enantiomer / S-ketamine reference (min)") # Table 1: DHNK MTT = 36.9 min, SEE 2.95

    # --- Hydroxynorketamine (no metabolic compartment + two-compartment disposition); shared S/R ---
    lcl_shnk <- log(76.2); label("HNK elimination clearance CL at 70 kg (L/h)") # Table 1: HNK CL = 76.2 L/h at 70 kg, SEE 20.60
    lq_shnk <- log(218.4); label("HNK intercompartmental clearance Q at 70 kg (L/h)") # Table 1: HNK Q = 218.4 L/h at 70 kg, SEE 45.90
    lvp_shnk <- log(216); label("HNK peripheral volume V2 at 70 kg (L)") # Table 1: HNK V2 = 216 L/70 kg, SEE 41

    # --- Fixed fractional split of norketamine elimination into DHNK and HNK (Kamp 2020 Results, p. 753) ---
    fm_dhnk <- fixed(0.30); label("Fraction of metabolised norketamine forming DHNK (fraction)") # Results: fixed 30%:70% DHNK:HNK split, assumed most realistic
    fm_hnk <- fixed(0.70); label("Fraction of metabolised norketamine forming HNK (fraction)") # Results: fixed 30%:70% DHNK:HNK split

    # --- R-enantiomer covariate effects (linear, theta_i = theta_ref * (1 + theta_cov); Table 1) ---
    cov_r_cl <- 0.115; label("Fractional decrease in ketamine CL for the R-enantiomer (fraction)") # Table 1: ketamine CL 11.5% lower when R, SEE 0.58
    cov_r_cl_snk <- 0.269; label("Fractional decrease in norketamine CL for the R-enantiomer (fraction)") # Table 1: norketamine CL 26.9% lower when R, SEE 2.15
    cov_r_q_snk <- 0.221; label("Fractional decrease in norketamine Q for the R-enantiomer (fraction)") # Table 1: norketamine Q 22.1% lower when R, SEE 2.43
    cov_r_cl_sdhnk <- 0.493; label("Fractional decrease in DHNK CL for the R-enantiomer (fraction)") # Table 1: DHNK CL 49.3% lower when R, SEE 3.94
    cov_r_mtt_sdhnk <- 0.161; label("Fractional decrease in DHNK MTT for the R-enantiomer (fraction)") # Table 1: DHNK MTT 16.1% lower when R, SEE 13.36

    # --- Sodium nitroprusside (SNP) covariate effects on ketamine (Table 1) ---
    cov_snp_cl <- 0.092; label("Fractional increase in ketamine CL with SNP co-infusion (fraction)") # Table 1: ketamine CL 9.2% higher with SNP, SEE 2.22
    cov_snp_q <- 0.216; label("Fractional increase in ketamine Q with SNP co-infusion (fraction)") # Table 1: ketamine Q 21.6% higher with SNP, SEE 5.18

    # --- Racemic-formulation covariate effects (Table 1) ---
    cov_racemic_mtt_sdhnk <- 0.20; label("Fractional increase in DHNK MTT for racemic ketamine (fraction)") # Table 1: DHNK MTT 20% higher when racemic, SEE 12.2
    cov_racemic_q_hnk <- 1.14; label("Fractional increase in HNK Q for racemic ketamine (fraction)") # Table 1: HNK Q 114% higher when racemic, SEE 39.9

    # --- Allometric exponents (fixed; Methods 'Model development') ---
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent of (WT/70) on all clearances (unitless)") # Methods: CL = (WT/70)^0.75
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent of (WT/70) on all volumes (unitless)") # Methods: V = WT/70

    # --- Inter-individual variability, omega^2 = log(1 + CV^2) from the Table 1 IIV CV% (see vignette Assumptions) ---
    etalvc ~ 0.0400 # Table 1 ketamine V1 IIV 20.2% CV
    etalvp ~ 0.0305 # Table 1 ketamine V2 IIV 17.6% CV
    etalcl ~ 0.01138 # Table 1 ketamine CL IIV 10.7% CV
    etalq ~ 0.04116 # Table 1 ketamine Q IIV 20.5% CV
    etalvp_snk ~ 0.06157 # Table 1 norketamine V2 IIV 25.2% CV
    etalq_snk ~ 0.03807 # Table 1 norketamine Q IIV 19.7% CV
    etalcl_sdhnk ~ 0.17774 # Table 1 DHNK CL IIV 44.1% CV
    etalmtt_sdhnk ~ 0.12768 # Table 1 DHNK MTT IIV 36.9% CV
    etalcl_shnk ~ 0.55361 # Table 1 HNK CL IIV 86% CV
    etalq_shnk ~ 0.34694 # Table 1 HNK Q IIV 64.4% CV

    # --- Inter-occasion variability, nu^2 = log(1 + CV^2) (literal values; see vignette Assumptions).
    #     The four study visits are modelled as four occasion slots selected by the OCC column in model();
    #     occasions 2-4 share occasion 1's variance. A fresh draw per occasion is what IOV represents. ---
    etaiov_vc_1 ~ 0.03922 # Table 1 ketamine V1 IOV 20% CV
    etaiov_vc_2 ~ fixed(0.03922) # same variance, occasion 2
    etaiov_vc_3 ~ fixed(0.03922) # same variance, occasion 3
    etaiov_vc_4 ~ fixed(0.03922) # same variance, occasion 4
    etaiov_cl_1 ~ 0.01055 # Table 1 ketamine CL IOV 10.3% CV
    etaiov_cl_2 ~ fixed(0.01055)
    etaiov_cl_3 ~ fixed(0.01055)
    etaiov_cl_4 ~ fixed(0.01055)
    etaiov_vp_snk_1 ~ 0.12186 # Table 1 norketamine V2 IOV 36% CV
    etaiov_vp_snk_2 ~ fixed(0.12186)
    etaiov_vp_snk_3 ~ fixed(0.12186)
    etaiov_vp_snk_4 ~ fixed(0.12186)
    etaiov_q_snk_1 ~ 0.05691 # Table 1 norketamine Q IOV 24.2% CV
    etaiov_q_snk_2 ~ fixed(0.05691)
    etaiov_q_snk_3 ~ fixed(0.05691)
    etaiov_q_snk_4 ~ fixed(0.05691)
    etaiov_cl_sdhnk_1 ~ 0.04396 # Table 1 DHNK CL IOV 21.2% CV
    etaiov_cl_sdhnk_2 ~ fixed(0.04396)
    etaiov_cl_sdhnk_3 ~ fixed(0.04396)
    etaiov_cl_sdhnk_4 ~ fixed(0.04396)
    etaiov_cl_shnk_1 ~ 0.32897 # Table 1 HNK CL IOV 62.4% CV
    etaiov_cl_shnk_2 ~ fixed(0.32897)
    etaiov_cl_shnk_3 ~ fixed(0.32897)
    etaiov_cl_shnk_4 ~ fixed(0.32897)
    etaiov_q_shnk_1 ~ 0.11307 # Table 1 HNK Q IOV 34.6% CV
    etaiov_q_shnk_2 ~ fixed(0.11307)
    etaiov_q_shnk_3 ~ fixed(0.11307)
    etaiov_q_shnk_4 ~ fixed(0.11307)

    # --- Residual error (SD scale; concentrations in nmol/mL; additive errors converted from nmol/L; Table 1).
    #     Kamp 2020 reports ONE residual per analyte type, shared across both enantiomer outputs; the
    #     per-enantiomer names below carry the same Table 1 value so each output has its own matching SD. ---
    propSd_s_enant <- 0.108; label("S-ketamine proportional residual SD (fraction)") # Table 1: ketamine proportional error 0.108, SEE 0.006
    addSd_s_enant <- 0.0389; label("S-ketamine additive residual SD (nmol/mL)") # Table 1: ketamine additive error 38.9 nmol/L = 0.0389 nmol/mL, SEE 2.3 nmol/L
    propSd_r_enant <- 0.108; label("R-ketamine proportional residual SD (fraction)") # Table 1: ketamine proportional error 0.108 (shared with S), SEE 0.006
    addSd_r_enant <- 0.0389; label("R-ketamine additive residual SD (nmol/mL)") # Table 1: ketamine additive error 38.9 nmol/L = 0.0389 nmol/mL (shared with S)
    propSd_snk <- 0.12; label("S-norketamine proportional residual SD (fraction)") # Table 1: norketamine proportional error 0.12, SEE 0.005 (no additive term)
    propSd_rnk <- 0.12; label("R-norketamine proportional residual SD (fraction)") # Table 1: norketamine proportional error 0.12 (shared with S)
    propSd_sdhnk <- 0.141; label("S-DHNK proportional residual SD (fraction)") # Table 1: DHNK proportional error 0.141, SEE 0.01
    addSd_sdhnk <- 0.00182; label("S-DHNK additive residual SD (nmol/mL)") # Table 1: DHNK additive error 1.82 nmol/L = 0.00182 nmol/mL, SEE 0.25 nmol/L
    propSd_rdhnk <- 0.141; label("R-DHNK proportional residual SD (fraction)") # Table 1: DHNK proportional error 0.141 (shared with S)
    addSd_rdhnk <- 0.00182; label("R-DHNK additive residual SD (nmol/mL)") # Table 1: DHNK additive error 1.82 nmol/L = 0.00182 nmol/mL (shared with S)
    propSd_hnk <- 0.249; label("HNK (total S+R) proportional residual SD (fraction)") # Table 1: HNK proportional error 0.249, SEE 0.01
    addSd_hnk <- 0.00588; label("HNK (total S+R) additive residual SD (nmol/mL)") # Table 1: HNK additive error 5.88 nmol/L = 0.00588 nmol/mL, SEE 1.2 nmol/L
  })

  model({
    # Molecular weight of ketamine free base (g/mol). All states are carried in
    # mg S-ketamine equivalents so that metabolite formation conserves moles;
    # dividing mg/L by this weight and scaling by 1000 gives umol/L = nmol/mL
    # for every analyte regardless of its own molecular weight.
    mw_ketamine <- 237.73

    # Occasion indicators and per-occasion IOV terms (four study visits).
    # A value of OCC outside 1-4 switches every IOV term off.
    oc1 <- OCC == 1
    oc2 <- OCC == 2
    oc3 <- OCC == 3
    oc4 <- OCC == 4
    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2 + oc3 * etaiov_vc_3 + oc4 * etaiov_vc_4
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3 + oc4 * etaiov_cl_4
    iov_vp_snk <- oc1 * etaiov_vp_snk_1 + oc2 * etaiov_vp_snk_2 + oc3 * etaiov_vp_snk_3 + oc4 * etaiov_vp_snk_4
    iov_q_snk <- oc1 * etaiov_q_snk_1 + oc2 * etaiov_q_snk_2 + oc3 * etaiov_q_snk_3 + oc4 * etaiov_q_snk_4
    iov_cl_sdhnk <- oc1 * etaiov_cl_sdhnk_1 + oc2 * etaiov_cl_sdhnk_2 + oc3 * etaiov_cl_sdhnk_3 + oc4 * etaiov_cl_sdhnk_4
    iov_cl_shnk <- oc1 * etaiov_cl_shnk_1 + oc2 * etaiov_cl_shnk_2 + oc3 * etaiov_cl_shnk_3 + oc4 * etaiov_cl_shnk_4
    iov_q_shnk <- oc1 * etaiov_q_shnk_1 + oc2 * etaiov_q_shnk_2 + oc3 * etaiov_q_shnk_3 + oc4 * etaiov_q_shnk_4

    # Allometric multipliers (reference 70 kg)
    wt_cl <- (WT / 70)^cov_wt_cl_q
    wt_v <- (WT / 70)^cov_wt_vc_vp

    # Ketamine volumes (shared by both enantiomers; no enantiomer effect on volumes)
    vc <- exp(lvc + etalvc + iov_vc) * wt_v
    vp <- exp(lvp + etalvp) * wt_v

    # Ketamine clearances: S = reference; SNP raises CL and Q; R lowers CL only
    cl_s <- exp(lcl + etalcl + iov_cl) * wt_cl * (1 + cov_snp_cl * CONMED_NITROPRUSSIDE)
    cl_r <- cl_s * (1 - cov_r_cl)
    q_s <- exp(lq + etalq) * wt_cl * (1 + cov_snp_q * CONMED_NITROPRUSSIDE)
    q_r <- q_s

    kel_s <- cl_s / vc
    k12_s <- q_s / vc
    k21_s <- q_s / vp
    kel_r <- cl_r / vc
    k12_r <- q_r / vc
    k21_r <- q_r / vp

    # Norketamine: central volume = ketamine V1 (vc); S = reference, R lowers CL and Q
    cl_snk <- exp(lcl_snk) * wt_cl
    cl_rnk <- cl_snk * (1 - cov_r_cl_snk)
    q_snk <- exp(lq_snk + etalq_snk + iov_q_snk) * wt_cl
    q_rnk <- q_snk * (1 - cov_r_q_snk)
    vp_snk <- exp(lvp_snk + etalvp_snk + iov_vp_snk) * wt_v

    kel_snk <- cl_snk / vc
    k12_snk <- q_snk / vc
    k21_snk <- q_snk / vp_snk
    kel_rnk <- cl_rnk / vc
    k12_rnk <- q_rnk / vc
    k21_rnk <- q_rnk / vp_snk

    # Norketamine metabolic delay: two compartments, ktr = (N + 1) / MTT = 3 / MTT
    # (MTT entered in minutes, converted to hours). No enantiomer effect on MTT.
    mtt_nk <- exp(lmtt_snk) / 60
    ktr_nk <- 3 / mtt_nk

    # DHNK: central volume = ketamine V1 (vc); S = reference, R lowers CL and MTT.
    # Racemic formulation raises MTT (both enantiomers of a racemic infusion).
    cl_sdhnk <- exp(lcl_sdhnk + etalcl_sdhnk + iov_cl_sdhnk) * wt_cl
    cl_rdhnk <- cl_sdhnk * (1 - cov_r_cl_sdhnk)
    kel_sdhnk <- cl_sdhnk / vc
    kel_rdhnk <- cl_rdhnk / vc

    mtt_sdhnk <- exp(lmtt_sdhnk + etalmtt_sdhnk) * (1 + cov_racemic_mtt_sdhnk * FORM_KETAMINE_RACEMIC) / 60
    mtt_rdhnk <- mtt_sdhnk * (1 - cov_r_mtt_sdhnk)
    # DHNK metabolic delay: one compartment, ktr = (N + 1) / MTT = 2 / MTT
    ktr_sdhnk <- 2 / mtt_sdhnk
    ktr_rdhnk <- 2 / mtt_rdhnk

    # HNK: central volume = ketamine V1 (vc); identical disposition for S and R
    # (only total HNK was assayed). Racemic formulation raises HNK Q.
    cl_hnk <- exp(lcl_shnk + etalcl_shnk + iov_cl_shnk) * wt_cl
    q_hnk <- exp(lq_shnk + etalq_shnk + iov_q_shnk) * wt_cl * (1 + cov_racemic_q_hnk * FORM_KETAMINE_RACEMIC)
    vp_hnk <- exp(lvp_shnk) * wt_v
    kel_hnk <- cl_hnk / vc
    k12_hnk <- q_hnk / vc
    k21_hnk <- q_hnk / vp_hnk

    # ---- S-enantiomer chain ----
    d/dt(central_s_enant) <- -(kel_s + k12_s) * central_s_enant + k21_s * peripheral1_s_enant
    d/dt(peripheral1_s_enant) <- k12_s * central_s_enant - k21_s * peripheral1_s_enant
    # Ketamine fully transformed to norketamine (formation rate = elimination rate)
    d/dt(transit1_snk) <- kel_s * central_s_enant - ktr_nk * transit1_snk
    d/dt(transit2_snk) <- ktr_nk * transit1_snk - ktr_nk * transit2_snk
    d/dt(central_snk) <- ktr_nk * transit2_snk - (kel_snk + k12_snk) * central_snk + k21_snk * peripheral1_snk
    d/dt(peripheral1_snk) <- k12_snk * central_snk - k21_snk * peripheral1_snk
    # Norketamine elimination splits 30% to DHNK, 70% to HNK
    d/dt(transit1_sdhnk) <- fm_dhnk * kel_snk * central_snk - ktr_sdhnk * transit1_sdhnk
    d/dt(central_sdhnk) <- ktr_sdhnk * transit1_sdhnk - kel_sdhnk * central_sdhnk
    d/dt(central_shnk) <- fm_hnk * kel_snk * central_snk - (kel_hnk + k12_hnk) * central_shnk + k21_hnk * peripheral1_shnk
    d/dt(peripheral1_shnk) <- k12_hnk * central_shnk - k21_hnk * peripheral1_shnk

    # ---- R-enantiomer chain ----
    d/dt(central_r_enant) <- -(kel_r + k12_r) * central_r_enant + k21_r * peripheral1_r_enant
    d/dt(peripheral1_r_enant) <- k12_r * central_r_enant - k21_r * peripheral1_r_enant
    d/dt(transit1_rnk) <- kel_r * central_r_enant - ktr_nk * transit1_rnk
    d/dt(transit2_rnk) <- ktr_nk * transit1_rnk - ktr_nk * transit2_rnk
    d/dt(central_rnk) <- ktr_nk * transit2_rnk - (kel_rnk + k12_rnk) * central_rnk + k21_rnk * peripheral1_rnk
    d/dt(peripheral1_rnk) <- k12_rnk * central_rnk - k21_rnk * peripheral1_rnk
    d/dt(transit1_rdhnk) <- fm_dhnk * kel_rnk * central_rnk - ktr_rdhnk * transit1_rdhnk
    d/dt(central_rdhnk) <- ktr_rdhnk * transit1_rdhnk - kel_rdhnk * central_rdhnk
    d/dt(central_rhnk) <- fm_hnk * kel_rnk * central_rnk - (kel_hnk + k12_hnk) * central_rhnk + k21_hnk * peripheral1_rhnk
    d/dt(peripheral1_rhnk) <- k12_hnk * central_rhnk - k21_hnk * peripheral1_rhnk

    # Concentrations in nmol/mL (mg S-ketamine equivalents / L / (g/mol) * 1000)
    Cc_s_enant <- 1000 * central_s_enant / vc / mw_ketamine
    Cc_r_enant <- 1000 * central_r_enant / vc / mw_ketamine
    Cc_snk <- 1000 * central_snk / vc / mw_ketamine
    Cc_rnk <- 1000 * central_rnk / vc / mw_ketamine
    Cc_sdhnk <- 1000 * central_sdhnk / vc / mw_ketamine
    Cc_rdhnk <- 1000 * central_rdhnk / vc / mw_ketamine
    Cc_shnk <- 1000 * central_shnk / vc / mw_ketamine
    Cc_rhnk <- 1000 * central_rhnk / vc / mw_ketamine
    # HNK was assayed only as the sum of S- and R-concentrations
    Cc_hnk <- Cc_shnk + Cc_rhnk

    Cc_s_enant ~ add(addSd_s_enant) + prop(propSd_s_enant)
    Cc_r_enant ~ add(addSd_r_enant) + prop(propSd_r_enant)
    Cc_snk ~ prop(propSd_snk)
    Cc_rnk ~ prop(propSd_rnk)
    Cc_sdhnk ~ add(addSd_sdhnk) + prop(propSd_sdhnk)
    Cc_rdhnk ~ add(addSd_rdhnk) + prop(propSd_rdhnk)
    Cc_hnk ~ add(addSd_hnk) + prop(propSd_hnk)
  })
}
