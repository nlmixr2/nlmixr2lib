Bauman_2020_infliximab <- function() {
  description <- "Two-compartment population PK model of intravenous infliximab during maintenance therapy in children and adolescents with inflammatory bowel disease (Crohn's disease or ulcerative colitis), fitted to real-practice trough concentrations from a single paediatric centre (Bauman 2020). Clearance is estimated and scales with body weight, serum albumin and erythrocyte sedimentation rate (power functions) and with an ordinal antibody-to-infliximab (ATI) level from a drug-tolerant assay (factor 1.18 per level, four levels: <22, 22-<200, 200-<1000 and >=1000 ng/mL). The central and peripheral volumes and the intercompartmental clearance, and their body-weight exponents, are fixed at the paediatric REACH-derived values of Fasanmade 2011. Inter-individual variability on clearance only; residual error additive on log-transformed concentrations."
  reference <- paste(
    "Bauman LE, Xiong Y, Mizuno T, Minar P, Fukuda T, Dong M, Rosen MJ, Vinks AA.",
    "Improved population pharmacokinetic model for predicting optimized",
    "infliximab exposure in pediatric inflammatory bowel disease.",
    "Inflamm Bowel Dis. 2020;26(3):429-439. doi:10.1093/ibd/izz143.",
    "Fixed volume and intercompartmental-clearance parameters from: Fasanmade AA,",
    "Adedokun OJ, Blank M, Zhou H, Davis HM. Pharmacokinetic properties of",
    "infliximab in children and adults with Crohn's disease: a retrospective",
    "analysis of data from 2 phase III clinical trials. Clin Ther.",
    "2011;33(7):946-964. doi:10.1016/j.clinthera.2011.06.002.",
    sep = " "
  )
  vignette <- "Bauman_2020_infliximab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "infliximab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "infliximab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying: recorded at each infusion visit (Methods, 'Covariate Analysis'; Discussion describes the covariates as 'real-time' predictors of clearance at different occasions). Power effect on CL (WT/65)^0.698 (Supplementary Table 1 'WT for CL' 0.698; main-text equation prints the rounded 0.7). The fixed volumes and Q also scale with weight, at exponents 0.829 (Vc), 0.586 (Vp) and 1 (Q) (Supplementary Table 1). Reference weight 65 kg. Discovery cohort 56.26 (SD 22.0) kg at the first trough (Table 1); range in the data 15.1-127.6 kg (Results).",
      source_name = "WT"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Canonical SI g/L; the model converts to the g/dL in which the exponent was estimated (alb_gdl <- ALB * 0.1). Time-varying, measured at each infusion visit. Power effect on CL (ALB/3.5 g/dL)^-1.1 (Supplementary Table 1 'ALB for CL' -1.1; main-text equation). Discovery cohort 3.77 (SD 0.51) g/dL (Table 1); range in the data 1.7-5.4 g/dL (Results).",
      source_name = "ALB"
    ),
    ERYTHROCYTE_SEDIMENTATION_RATE = list(
      description = "Erythrocyte sedimentation rate",
      units = "mm/h",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying, measured at each infusion visit. Power effect on CL (ESR/9)^0.109 (Supplementary Table 1 'ESR for CL' 0.109; main-text equation prints the rounded 0.11). Reference 9 mm/h = the cohort median (Table 1, 9.0 (6.75-12.25) mm/h in the discovery cohort). Range in the data 1-101 mm/h (Results). The power form is undefined at 0 mm/h; floor a reported 0 at the assay's lowest reportable value.",
      source_name = "ESR"
    ),
    CONC_ADA_NGML = list(
      description = "Antibody-to-infliximab (ATI) concentration from the drug-tolerant assay",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "LabCorp drug-tolerant electrochemiluminescence immunoassay, limit of detection 22 ng/mL (Methods, 'Study Design'). The paper models ATI as an ORDINAL level, not a continuous concentration: the model derives the level from this column as 0 (< 22 ng/mL, undetectable), 1 (22 to < 200 ng/mL), 2 (200 to < 1000 ng/mL) and 3 (>= 1000 ng/mL), the Table 1 category boundaries; Figure 5 confirms that 22 ng/mL is level 1. CL is multiplied by 1.18^level (Supplementary Table 1 'ATI for CL' 1.18; main-text equation 1.18^(ATI level)), so 1.64-fold at level 3 (Results: 'up to 1.6-fold by ATI (>1000 ng/mL)'). Supply any value below 22 (e.g. 0) for an ATI-negative subject. Time-varying, measured at each infusion visit.",
      source_name = "ATI (ordinal ATI level)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 135L,
    n_studies = 1L,
    age_mean = "14.5 (SD 3.6) years at the first trough (discovery cohort)",
    weight_mean = "56.26 (SD 22.0) kg at the first trough (discovery cohort)",
    weight_range = "15.1-127.6 kg (all records)",
    sex_female_pct = 40.0,
    disease_state = "Paediatric inflammatory bowel disease on maintenance infliximab (originator): Crohn's disease 80.7%, ulcerative colitis 19.3% in the discovery cohort; median short PCDAI 20 and PUCAI 20 at infliximab initiation; 62.2% with detectable ATI at the first trough",
    dose_range = "Intravenous infliximab as prescribed in routine care (standard 5 mg/kg every 8 weeks maintenance with dose or interval escalation under a proactive therapeutic-drug-monitoring guideline targeting troughs >= 5 ug/mL)",
    regions = "United States (Cincinnati Children's Hospital Medical Center)",
    notes = "Retrospective single-centre electronic-health-record cohort, January 2011 to March 2017 (Methods). The model was fitted to 289 maintenance trough concentrations from the 135-patient discovery cohort (Results, 'Model Development') and validated in a separate 93-patient cohort (including 13 IBD-unclassified patients). Baseline albumin 3.77 (SD 0.51) g/dL, median ESR 9.0 mm/h (Table 1). Only trough concentrations were available, so the volumes and Q could not be estimated and were fixed from Fasanmade 2011."
  )

  ini({
    # Clearance and covariate effects, estimated (Supplementary Table 1 'Final
    # Estimate (RSE%)'). Reference subject: 65 kg, albumin 3.5 g/dL, ESR 9 mm/h,
    # ATI < 22 ng/mL (level 0).
    lcl <- log(0.0122); label("Clearance for the reference subject (L/h)")                                               # Supplementary Table 1 'CL (L/h/65kg)' 0.0122 (RSE 3.4%); Results 'mean IFX clearance estimate (0.0122 L/h/65 kg)'
    cov_wt_cl <- 0.698; label("Power exponent of body weight on CL (unitless)")                                            # Supplementary Table 1 'WT for CL' 0.698 (RSE 8.5%)
    cov_alb_cl <- -1.1; label("Power exponent of serum albumin on CL (unitless)")                                         # Supplementary Table 1 'ALB for CL' -1.1 (RSE 10.9%)
    cov_erythrocyte_sedimentation_rate_cl <- 0.109; label("Power exponent of erythrocyte sedimentation rate on CL (unitless)") # Supplementary Table 1 'ESR for CL' 0.109 (RSE 28.6%)
    cov_conc_ada_cl <- 1.18; label("Multiplicative factor on CL per ordinal antibody-to-infliximab level (unitless)")     # Supplementary Table 1 'ATI for CL' 1.18 (RSE 2%); main-text equation 1.18^(ATI level)

    # Volumes and intercompartmental clearance fixed at the Fasanmade 2011
    # paediatric (REACH) values (Methods, 'Model Development').
    lvc <- fixed(log(3.52)); label("Central volume of distribution for a 65 kg subject (L)")                              # Supplementary Table 1 'Vc (L/65kg)' 3.52 FIXED; Methods 'V1 of 3.52 L/65 kg'
    lvp <- fixed(log(1.9)); label("Peripheral volume of distribution for a 65 kg subject (L)")                            # Supplementary Table 1 'Vp (L/65kg)' 1.9 FIXED; Methods 'V2 of 1.9 L/65 kg'
    lq <- fixed(log(0.0095)); label("Intercompartmental clearance for a 65 kg subject (L/h)")                            # Supplementary Table 1 'Q (L/h/65kg)' 0.0095 FIXED; Methods 'Q of 0.0095 L/h/65 kg'
    cov_wt_vc <- fixed(0.829); label("Power exponent of body weight on Vc (unitless)")                                    # Supplementary Table 1 'WT for Vc' 0.829 FIXED
    cov_wt_vp <- fixed(0.586); label("Power exponent of body weight on Vp (unitless)")                                    # Supplementary Table 1 'WT for Vp' 0.586 FIXED
    cov_wt_q <- fixed(1); label("Power exponent of body weight on Q (unitless)")                                          # Supplementary Table 1 'WT for Q' 1 FIXED

    # Inter-individual variability on CL only. The table reports omega as %CV
    # = 100 * sqrt(omega^2), so omega^2 = 0.186^2.
    etalcl ~ 0.034596 # Supplementary Table 1 'omega (CL)' 18.6 %CV (RSE 10.8%), shrinkage 20.6%

    # Residual error additive on log-transformed concentrations; reported as
    # %CV = 100 * SD on the log scale.
    expSd <- 0.479; label("Residual error SD on the log scale (unitless)")                                              # Supplementary Table 1 'sigma add' 47.9 %CV (RSE 3.6%); footnote 'Residual error is log transformed'
  })

  model({
    # Ordinal ATI level from the drug-tolerant assay concentration (Table 1
    # category boundaries; level 0 below the 22 ng/mL limit of detection).
    ati_level <- 0
    if (CONC_ADA_NGML >= 22) {
      ati_level <- 1
    }
    if (CONC_ADA_NGML >= 200) {
      ati_level <- 2
    }
    if (CONC_ADA_NGML >= 1000) {
      ati_level <- 3
    }

    alb_gdl <- ALB * 0.1 # SI g/L -> g/dL, the scale of the 3.5 g/dL reference

    # Individual parameters (main-text CL equation; Supplementary Table 1).
    cl <- exp(lcl + etalcl) *
      (WT / 65)^cov_wt_cl *
      (alb_gdl / 3.5)^cov_alb_cl *
      (ERYTHROCYTE_SEDIMENTATION_RATE / 9)^cov_erythrocyte_sedimentation_rate_cl *
      cov_conc_ada_cl^ati_level
    vc <- exp(lvc) * (WT / 65)^cov_wt_vc
    vp <- exp(lvp) * (WT / 65)^cov_wt_vp
    q <- exp(lq) * (WT / 65)^cov_wt_q

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
