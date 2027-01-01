Xiong_2021_infliximab <- function() {
  description <- "Two-compartment population PK model of intravenous infliximab in children and young adults with Crohn's disease receiving real-world (mostly monotherapy) dosing in the REFINE cohort (Xiong 2021). Clearance scales with body weight, serum albumin, erythrocyte sedimentation rate (ESR), neutrophil CD64 activity ratio (nCD64) and antibody-to-infliximab (ATI) concentration by power functions on reference-normalised, time-varying covariates; V1 scales with weight; Q (fixed from Fasanmade 2011) and V2 scale with weight at fixed exponents 1 and 0.586. Inter-individual variability on clearance only; residual error additive on log-transformed concentrations."
  reference <- paste(
    "Xiong Y, Mizuno T, Colman R, Hyams J, Noe JD, Boyle B, Tsai YT, Dong M,",
    "Jackson K, Punt N, Rosen MJ, Denson LA, Vinks AA, Minar P. Real-world",
    "infliximab pharmacokinetic study informs an electronic health",
    "record-embedded dashboard to guide precision dosing in children with",
    "Crohn's disease. Clin Pharmacol Ther. 2021;109(6):1639-1647.",
    "doi:10.1002/cpt.2148.",
    sep = " "
  )
  vignette <- "Xiong_2021_infliximab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  # What each ODE state holds. Infliximab is an intravenous infusion into the
  # central compartment; serum infliximab was measured by the Esoterix
  # drug-tolerant ECLIA (Methods, 'Biologic assays').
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
      notes = "Time-varying in the source analysis (Discussion: 'we used time-varying covariates'). Power effects (WT/65)^0.594 on CL, (WT/65)^0.55 on V1, (WT/65)^1 on Q and (WT/65)^0.586 on V2 (Table 2 and its footnote equation). Reference 65 kg. Cohort median 41 (IQR 28-56.8) kg (Table 1).",
      source_name = "WT"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Canonical SI g/L; the model converts to the g/dL in which the coefficient was estimated (ALB * 0.1). Time-varying in the source analysis. Power effect (ALB/3.5 g/dL)^-1.07 on CL (Table 2 'ALB for CL'; reference 3.5 g/dL per Table 2 footnote and Figure S2). Cohort baseline mean 3.3 (SD 0.6) g/dL (Table 1).",
      source_name = "ALB"
    ),
    ERYTHROCYTE_SEDIMENTATION_RATE = list(
      description = "Erythrocyte sedimentation rate",
      units = "mm/h",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying in the source analysis. Power effect (ESR/9)^0.101 on CL (Table 2 'ESR for CL'; reference 9 mm/h per Table 2 footnote, Figure 2 caption and Figure S2). Cohort baseline median 15 (IQR 8-38) mm/h (Table 1). The power form is undefined at 0 mm/h; floor a reported 0 at the assay's lowest reportable value.",
      source_name = "ESR"
    ),
    NEUTROPHIL_CD64_RATIO = list(
      description = "Neutrophil CD64 activity ratio (nCD64)",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Ratio of granulocyte to lymphocyte CD64 mean fluorescence intensity by quantitative flow cytometry (Methods, 'Biologic assays'); values from the older Trillium CD64 index were converted as nCD64 = 5.37 * index + 0.9147 (Figure S1). Time-varying in the source analysis. Power effect (nCD64/4.6)^0.168 on CL (Table 2 'nCD64 for CL'; reference 4.6 per Table 2 footnote and Figure S2). Cohort baseline median 6.5 (IQR 6-7.1) (Table 1).",
      source_name = "nCD64"
    ),
    CONC_ADA_NGML = list(
      description = "Antibody-to-infliximab (ATI) concentration",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Drug-tolerant Esoterix ECLIA, lower limit of detection 22 ng/mL (Methods, 'Biologic assays'). Time-varying, entered as a continuous covariate. Power effect (ATI/22)^0.134 on CL (Table 2 'ATI for CL'), applied only above 22 ng/mL: at or below the detection limit the effect is 1. The paper's printed equation (ATI/22)^0.134 has no threshold, but the paper sets the model default to 22 ng/mL as the 'undetectable level' (Figure 2 caption), and the printed form would drive CL to zero for an undetectable (0) ATI; the same group's NONMEM code for this model (Samuels 2025 Data S1, IF(ATI.LE.22) CLATI=1) confirms the threshold. Any value <= 22 gives the ATI-negative prediction.",
      source_name = "ATI"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 78L,
    n_studies = 1L,
    n_observations = "671 serum infliximab concentrations (528 troughs, 143 peaks collected 30-60 min after an infusion)",
    age_range = "children and young adults under 22 years (REFINE inclusion criterion)",
    age_mean = "13 (SD 3.7) years at the first infusion; 19.2% under 10 years",
    weight_range = "median 41 kg (IQR 28-56.8); 30% under 30 kg",
    sex_female_pct = 35.9,
    race_ethnicity = "92.3% White",
    disease_state = "Anti-TNF-naive Crohn's disease starting infliximab; location ileal:colonic:ileocolonic 9:7:62; behaviour inflammatory 66, stricturing 7, penetrating 4, both 1; perianal fistula 15.4%; baseline wPCDAI median 38 (IQR 20-65)",
    dose_range = "intravenous infliximab at physician discretion, median 6.1 (IQR 5.2-7.1) mg/kg; 82.1% received as-labelled induction (5 mg/kg at weeks 0, 2 and 6); 96.2% on infliximab monotherapy",
    regions = "United States (Cincinnati Children's Hospital Medical Center, Connecticut Children's Medical Center, Medical College of Wisconsin, Nationwide Children's Hospital)",
    notes = "REFINE prospective multicentre observational study, August 2014 to October 2019 (Methods; Table 1). By one year 68% (53/78) developed ATI >= 22 ng/mL (mean time to ATI 166 days), mostly below 200 ng/mL. Baseline laboratory values (Table 1): albumin mean 3.3 g/dL, ESR median 15 mm/h, CRP median 1.0 mg/dL, nCD64 median 6.5, fecal calprotectin median 1611 ug/g."
  )

  ini({
    # Structural parameters (Table 2). Reference subject: 65 kg, albumin
    # 3.5 g/dL, ESR 9 mm/h, nCD64 4.6, ATI <= 22 ng/mL.
    lcl <- log(0.0138); label("Clearance for the reference subject (L/h)")                     # Table 2 'CL, L/h/65 kg' 0.0138 (RSE 5.7%)
    lvc <- log(2.97); label("Central volume of distribution for a 65 kg subject (L)")         # Table 2 'V1, L/65kg' 2.97 (RSE 4.5%)
    lq <- fixed(log(0.0095)); label("Inter-compartmental clearance for a 65 kg subject (L/h)") # Table 2 'Q, L/h/65 kg' 0.0095 FIXED; Methods: fixed from Fasanmade 2011
    lvp <- log(2.84); label("Peripheral volume of distribution for a 65 kg subject (L)")      # Table 2 'V2, L/65 kg' 2.84 (RSE 3.6%)

    # Covariate exponents (power form on reference-normalised covariates;
    # Table 2 footnote equation).
    cov_wt_cl <- 0.594; label("Power exponent of body weight on CL (unitless)")                                              # Table 2 'Weight for CL' 0.594 (RSE 10.2%)
    cov_alb_cl <- -1.07; label("Power exponent of serum albumin on CL (unitless)")                                           # Table 2 'ALB for CL' -1.07 (RSE 9.6%)
    cov_erythrocyte_sedimentation_rate_cl <- 0.101; label("Power exponent of erythrocyte sedimentation rate on CL (unitless)") # Table 2 'ESR for CL' 0.101 (RSE 27.7%)
    cov_neutrophil_cd64_ratio_cl <- 0.168; label("Power exponent of neutrophil CD64 activity ratio on CL (unitless)")        # Table 2 'nCD64 for CL' 0.168 (RSE 16%)
    cov_conc_ada_cl <- 0.134; label("Power exponent of antibody-to-infliximab concentration above 22 ng/mL on CL (unitless)") # Table 2 'ATI for CL' 0.134 (RSE 9.6%)
    cov_wt_vc <- 0.55; label("Power exponent of body weight on V1 (unitless)")                                               # Table 2 'Weight for V1' 0.55 (RSE 20.2%)
    cov_wt_q <- fixed(1); label("Power exponent of body weight on Q (unitless)")                                             # Table 2 'Weight for Q' 1 FIXED
    cov_wt_vp <- fixed(0.586); label("Power exponent of body weight on V2 (unitless)")                                       # Table 2 'Weight for V2' 0.586 FIXED

    # Inter-individual variability on CL only (Discussion: IIV on the other
    # PK parameters was near the boundary and fixed at zero). 25.1% CV is
    # sqrt(omega^2), the NONMEM convention this group used (the same model's
    # code in Samuels 2025 Data S1 carries OMEGA(1,1) = 0.0629).
    etalcl ~ 0.0630 # Table 2 'omega (CL)' 25.1% CV (RSE 9%), shrinkage 6.3%; 0.251^2 = 0.0630

    # Residual error: additive on log-transformed concentrations.
    expSd <- 0.435; label("Residual error SD on the log scale (unitless)") # Table 2 'sigma add' 0.435 (RSE 1.5%); footnote: 'additive error for log transformed concentrations'
  })

  model({
    # Antibody-to-infliximab effect: none at or below the 22 ng/mL detection
    # limit (model default 'undetectable level', Figure 2 caption).
    cl_ada <- 1
    if (CONC_ADA_NGML > 22) {
      cl_ada <- (CONC_ADA_NGML / 22)^cov_conc_ada_cl
    }

    alb_gdl <- ALB * 0.1 # SI g/L -> g/dL, the scale of the 3.5 g/dL reference

    cl <- exp(lcl + etalcl) *
      (WT / 65)^cov_wt_cl *
      (alb_gdl / 3.5)^cov_alb_cl *
      (ERYTHROCYTE_SEDIMENTATION_RATE / 9)^cov_erythrocyte_sedimentation_rate_cl *
      (NEUTROPHIL_CD64_RATIO / 4.6)^cov_neutrophil_cd64_ratio_cl *
      cl_ada
    vc <- exp(lvc) * (WT / 65)^cov_wt_vc
    q <- exp(lq) * (WT / 65)^cov_wt_q
    vp <- exp(lvp) * (WT / 65)^cov_wt_vp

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
