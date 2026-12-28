Passot_2016_infliximab <- function() {
  description <- "One-compartment population PK model of intravenous infliximab in adults and children with chronic inflammatory diseases (ankylosing spondylitis, psoriatic arthritis, rheumatoid arthritis, Crohn's disease, ulcerative colitis), with body weight, sex, paediatric age (< 15 years) on V, underlying disease on V and CL, and methotrexate cotreatment on CL in rheumatoid arthritis (Passot 2016)"
  reference <- "Passot C, Mulleman D, Bejan-Angoulvant T, Aubourg A, Willot S, Lecomte T, Picon L, Goupille P, Paintaud G, Ternant D. The underlying inflammatory chronic disease influences infliximab pharmacokinetics. MAbs. 2016;8(7):1407-1416. doi:10.1080/19420862.2016.1216741"
  vignette <- "Passot_2016_infliximab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "infliximab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on V and CL centred on the median body weight of the cohort, 67 kg (Table 2): theta = theta_ref * (WT/67)^beta (Methods 'Covariates').",
      source_name = "WT"
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female)",
      notes = "Female is the reference category (Methods: 'Adult (>= 15 y old) female patients with an AS were considered as reference'); the male effect is log-additive, multiplier exp(beta) applied when SEXF = 0.",
      source_name = "SEX"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Reference value: age >= 15 years (multiplier 1). Enters only through the paediatric dichotomy AGE < 15 years (Methods 'Covariates') on V. All ten patients in the fitted paediatric group had Crohn's disease; the single paediatric ankylosing-spondylitis patient was assigned to the adult group during the fit.",
      source_name = "AGE"
    ),
    DIS_CD = list(
      description = "Crohn's disease patient indicator, 1 = Crohn's disease, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-CD; reference disease is ankylosing spondylitis)",
      notes = "Log-additive shifts on V and CL relative to ankylosing spondylitis. The disease indicators DIS_CD, DIS_UC and DIS_RA are mutually exclusive; ankylosing spondylitis and psoriatic arthritis patients have all three set to 0 (psoriatic arthritis was not retained as a covariate).",
      source_name = "CD"
    ),
    DIS_UC = list(
      description = "Ulcerative colitis patient indicator, 1 = ulcerative colitis, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-UC; reference disease is ankylosing spondylitis)",
      notes = "Log-additive shifts on V and CL relative to ankylosing spondylitis.",
      source_name = "UC"
    ),
    DIS_RA = list(
      description = "Rheumatoid arthritis patient indicator, 1 = rheumatoid arthritis, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-RA; reference disease is ankylosing spondylitis)",
      notes = "Log-additive shift on CL relative to ankylosing spondylitis; no effect on V. Also gates the methotrexate effect (see CONMED_MTX).",
      source_name = "RA"
    ),
    CONMED_MTX = list(
      description = "Concomitant methotrexate, 1 = cotreated, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no methotrexate)",
      notes = "Methotrexate was tested and retained as a covariate in rheumatoid-arthritis patients only (Methods 'Covariates'; 9 of 18 RA patients were cotreated). The model applies the CL effect as cov_conmed_mtx_cl * CONMED_MTX * DIS_RA, so methotrexate has no effect in the other diseases.",
      source_name = "MTX"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 218L,
    n_studies = 1L,
    age_range = "207 of 218 patients (95%) older than 15 years; 11 paediatric patients (10 Crohn's disease, 1 ankylosing spondylitis)",
    weight_range = "median 67 kg (range 28.2-125 kg; Table 2)",
    sex_female_pct = 65,
    race_ethnicity = "Not reported (single French centre).",
    disease_state = "Chronic inflammatory diseases treated with infliximab: ankylosing spondylitis (n = 91), rheumatoid arthritis (n = 18, 9 with methotrexate), psoriatic arthritis (n = 30), Crohn's disease (n = 63) and ulcerative colitis (n = 16); anti-drug antibodies not detected during follow-up.",
    dose_range = "Intravenous infliximab; median starting dose 5.0 mg/kg (IQR 4.5-5.2, range 2.5-8.9 mg/kg); median dosing interval 5.1 weeks; follow-up from treatment initiation to week 22-25.",
    regions = "France (University Hospital of Tours, 2006-2012).",
    notes = "Retrospective therapeutic-drug-monitoring cohort; 870 trough concentrations measured by a single validated ELISA (LLOQ 0.04 mg/L). Fitted in Monolix 4.3.3 (SAEM)."
  )

  ini({
    # Typical values for the reference patient: adult (>= 15 y) female with
    # ankylosing spondylitis weighing 67 kg (Methods 'Covariates').
    lvc <- log(5.2); label("Volume of distribution, reference patient (L)") # Table 3 'V (L)' 5.2 (RSE 4%)
    lcl <- log(0.23); label("Elimination clearance, reference patient (L/day)") # Table 3 'CL (L/day)' 0.23 (RSE 4%)

    # Covariate effects on V. WT is a power exponent on WT/67; the others are
    # log-additive shifts (ln(theta_TV) = ln(theta_ref) + beta).
    cov_wt_vc <- 0.277; label("Power exponent of WT/67 on V (unitless)") # Table 3 'WT on V' 0.277 (RSE 45%)
    cov_sexmale_vc <- 0.209; label("Log-scale male effect on V (unitless)") # Table 3 'Male sex on V' 0.209 (RSE 30%)
    cov_ped_vc <- -0.396; label("Log-scale effect of age < 15 years on V (unitless)") # Table 3 '<= 15 y.o. on V' -0.396 (RSE 37%)
    cov_dis_cd_vc <- 0.399; label("Log-scale Crohn's disease effect on V vs ankylosing spondylitis (unitless)") # Table 3 'CD on V' 0.399 (RSE 17%)
    cov_dis_uc_vc <- 0.417; label("Log-scale ulcerative colitis effect on V vs ankylosing spondylitis (unitless)") # Table 3 'UC on V' 0.417 (RSE 27%)

    # Covariate effects on CL, same functional forms.
    cov_wt_cl <- 0.603; label("Power exponent of WT/67 on CL (unitless)") # Table 3 'WT on CL' 0.603 (RSE 18%)
    cov_sexmale_cl <- 0.181; label("Log-scale male effect on CL (unitless)") # Table 3 'SEX on CL' 0.181 (RSE 30%)
    cov_dis_cd_cl <- 0.384; label("Log-scale Crohn's disease effect on CL vs ankylosing spondylitis (unitless)") # Table 3 'CD on CL' 0.384 (RSE 15%)
    cov_dis_uc_cl <- 0.472; label("Log-scale ulcerative colitis effect on CL vs ankylosing spondylitis (unitless)") # Table 3 'UC on CL' 0.472 (RSE 21%)
    cov_dis_ra_cl <- 0.392; label("Log-scale rheumatoid arthritis effect on CL vs ankylosing spondylitis (unitless)") # Table 3 'RA on CL' 0.392 (RSE 32%)
    cov_conmed_mtx_cl <- -0.336; label("Log-scale methotrexate effect on CL in rheumatoid arthritis (unitless)") # Table 3 'MTX on CL' -0.336 (RSE 52%)

    # Inter-individual variability: Table 3 reports omega as a standard
    # deviation; the variances below are its squares.
    etalvc ~ 0.050176 # Table 3 'omega V' SD 0.224 (RSE 12%); 0.224^2
    etalcl ~ 0.092416 # Table 3 'omega CL' SD 0.304 (RSE 7%); 0.304^2

    # Combined additive + proportional residual error with independent
    # epsilons (Methods: Y_O = Y_P * (1 + eps_prop) + eps_add).
    addSd <- 0.72; label("Additive residual error (mg/L)") # Table 3 'sigma add (mg/L)' 0.72 (RSE 19%)
    propSd <- 0.223; label("Proportional residual error (fraction)") # Table 3 'sigma prop' 0.223 (RSE 7%)
  })
  model({
    # Paediatric group: age < 15 years (Methods 'Covariates').
    ped <- 1 * (AGE < 15)

    vc <- exp(
      lvc +
        cov_sexmale_vc * (1 - SEXF) +
        cov_ped_vc * ped +
        cov_dis_cd_vc * DIS_CD +
        cov_dis_uc_vc * DIS_UC +
        etalvc
    ) *
      (WT / 67)^cov_wt_vc
    cl <- exp(
      lcl +
        cov_sexmale_cl * (1 - SEXF) +
        cov_dis_cd_cl * DIS_CD +
        cov_dis_uc_cl * DIS_UC +
        cov_dis_ra_cl * DIS_RA +
        cov_conmed_mtx_cl * CONMED_MTX * DIS_RA +
        etalcl
    ) *
      (WT / 67)^cov_wt_cl

    kel <- cl / vc

    # Intravenous infusion into the single (central) compartment.
    d/dt(central) <- -kel * central

    # mg / L = mg/L
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
