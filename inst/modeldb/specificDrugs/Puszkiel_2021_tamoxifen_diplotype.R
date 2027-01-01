Puszkiel_2021_tamoxifen_diplotype <- function() {
  description <- "Joint parent-metabolite population PK model for oral tamoxifen and six metabolites (N-desmethyltamoxifen, 4-hydroxytamoxifen, endoxifen, Z'-endoxifen, 4'-hydroxytamoxifen, tamoxifen N-oxide) in adjuvant breast cancer: first-order absorption into a seven-compartment linear molar model in which every metabolite shares the tamoxifen volume, with CYP2D6 phenotype, CYP3A4*22, CYP2C19*2, CYP2B6*6/*6, CYP2D6-inhibitor co-medication, age and body weight on the metabolic rate constants (alternative final model with the N-desmethyltamoxifen -> endoxifen rate constant stratified by CYP2D6 diplotype; the TAM -> 4-OHTAM effect and the CYP2D6-inhibitor gate keep the phenotype coding)"
  reference <- "Puszkiel A, Arellano C, Vachoux C, Evrard A, Le Morvan V, Boyer JC, Robert J, Delmas C, Dalenc F, Debled M, Venat-Bouvet L, Jacot W, Dohollou N, Bernard-Marty C, Laharie-Mineur H, Filleron T, Roche H, Chatelut E, Thomas F, White-Koning M. Model-Based Quantification of Impact of Genetic Polymorphisms and Co-Medications on Pharmacokinetics of Tamoxifen and Six Metabolites in Breast Cancer. Clin Pharmacol Ther. 2021;109(5):1244-1255. doi:10.1002/cpt.2077"
  vignette <- "Puszkiel_2021_tamoxifen"
  paper_specific_parameters <- c(
    "cov_conmed_cyp2d6_inh_potent_kmet_ndmtam_endox",
    "cov_conmed_cyp2d6_inh_weakmod_kmet_ndmtam_endox"
  )
  units <- list(time = "h", dosing = "mg", concentration = "nmol/L")

  covariateData <- list(
    AGE = list(
      description = "Age at inclusion",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect normalised to the cohort median of 48 years, (AGE/48)^theta, on the TAM->NDT, TAM->4-OHTAM, TAM->NOX-TAM and NDT->ENDO rate constants (Puszkiel 2021 Table 2; the Results quote 9%, 15%, 9% and 13% decreases at 65 vs 48 years, which this form reproduces).",
      source_name = "Age"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect normalised to the cohort median of 64 kg, (WT/64)^0.245, on the NDT elimination rate constant (Puszkiel 2021 Table 2).",
      source_name = "BW"
    ),
    CYP2D6_IM = list(
      description = "CYP2D6 intermediate-metabolizer phenotype indicator (1 = IM)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Phenotype coding kept in this model for the shared 0.768 multiplier on TAM->4-OHTAM (pooled with PM); set it consistently with the diplotype columns in a real dataset. IM patients receive no CYP2D6-inhibitor effect.",
      source_name = "CYP2D6 phenotype (IM)"
    ),
    CYP2D6_PM = list(
      description = "CYP2D6 poor-metabolizer phenotype indicator (1 = PM)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Phenotype coding kept in this model for the shared 0.768 multiplier on TAM->4-OHTAM (pooled with IM); set it consistently with the diplotype columns in a real dataset. PM patients receive no CYP2D6-inhibitor effect.",
      source_name = "CYP2D6 phenotype (PM)"
    ),
    CYP2D6_MISSING = list(
      description = "CYP2D6 phenotype unavailable (1 = missing)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "52 of 928 patients. A missing genotype leaves both the phenotype and the diplotype unavailable, so this one column selects the missing-diplotype NDT->ENDO rate constant (6.40e-4 1/h) and the 1.24 multiplier on TAM->4-OHTAM. The paper applies the CYP2D6-inhibitor effects only to NM and UM patients, so missing-phenotype patients receive none.",
      source_name = "CYP2D6 phenotype (missing)"
    ),
    CYP2D6_DIP_UMLIKE = list(
      description = "CYP2D6 diplotype NM/NM/IM or UM/UM (pooled high-activity class) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Selects k_NDT/ENDO = 7.24e-4 1/h (Puszkiel 2021 Table 2, diplotype column). The CYP2D6_DIP_* indicators and CYP2D6_MISSING are mutually exclusive; all 0 is the NM/NM reference (6.39e-4 1/h).",
      source_name = "CYP2D6 diplotype"
    ),
    CYP2D6_DIP_NM_IM = list(
      description = "CYP2D6 diplotype NM/IM (activity score 1.25 or 1.5) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Selects k_NDT/ENDO = 4.36e-4 1/h (Puszkiel 2021 Table 2, diplotype column). The CYP2D6_DIP_* indicators and CYP2D6_MISSING are mutually exclusive; all 0 is the NM/NM reference (6.39e-4 1/h).",
      source_name = "CYP2D6 diplotype"
    ),
    CYP2D6_DIP_NM_PM = list(
      description = "CYP2D6 diplotype NM/PM (activity score 1) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Selects k_NDT/ENDO = 3.61e-4 1/h (Puszkiel 2021 Table 2, diplotype column). The CYP2D6_DIP_* indicators and CYP2D6_MISSING are mutually exclusive; all 0 is the NM/NM reference (6.39e-4 1/h).",
      source_name = "CYP2D6 diplotype"
    ),
    CYP2D6_DIP_IM_IM = list(
      description = "CYP2D6 diplotype IM/IM (activity score 0.5 or 1) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Selects k_NDT/ENDO = 1.93e-4 1/h (Puszkiel 2021 Table 2, diplotype column). The CYP2D6_DIP_* indicators and CYP2D6_MISSING are mutually exclusive; all 0 is the NM/NM reference (6.39e-4 1/h).",
      source_name = "CYP2D6 diplotype"
    ),
    CYP2D6_DIP_IM_PM = list(
      description = "CYP2D6 diplotype IM/PM (activity score 0.25 or 0.5) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Selects k_NDT/ENDO = 1.68e-4 1/h (Puszkiel 2021 Table 2, diplotype column). The CYP2D6_DIP_* indicators and CYP2D6_MISSING are mutually exclusive; all 0 is the NM/NM reference (6.39e-4 1/h).",
      source_name = "CYP2D6 diplotype"
    ),
    CYP2D6_DIP_PM_PM = list(
      description = "CYP2D6 diplotype PM/PM (activity score 0) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Selects k_NDT/ENDO = 0.94e-4 1/h (Puszkiel 2021 Table 2, diplotype column). The CYP2D6_DIP_* indicators and CYP2D6_MISSING are mutually exclusive; all 0 is the NM/NM reference (6.39e-4 1/h).",
      source_name = "CYP2D6 diplotype"
    ),
    SNP_CYP3A4_RS35599367 = list(
      description = "CYP3A4*22 carrier (1 = *1/*22 or *22/*22)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Multiplier 0.772 on TAM->NDT and 0.808 on NDT elimination (Table 2, reference CYP3A4*22 non-carriers). 11 patients had missing genotype; the paper does not state how they were coded.",
      source_name = "CYP3A4*22 genotype"
    ),
    CYP2C19_S2_CARRIER = list(
      description = "CYP2C19*2 carrier (1 = *1/*2 or *2/*2)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Multiplier 0.866 on TAM->4-OHTAM (Table 2, reference CYP2C19*2 non-carriers; Results: 'Presence of 1 or 2 CYP2C19*2 allele').",
      source_name = "CYP2C19*2 genotype"
    ),
    CYP2B6_STAR6_HOM = list(
      description = "CYP2B6*6/*6 homozygote (1 = *6/*6)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Multiplier 0.767 on TAM->NOX-TAM (Table 2, reference CYP2B6*1/*1 and *1/*6).",
      source_name = "CYP2B6*6 genotype"
    ),
    CONMED_CYP2D6_INH_WEAKMOD = list(
      description = "Concomitant weak or moderate CYP2D6 inhibitor at the visit (1 = yes)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Time-varying (recorded per follow-up visit). Weak: amiodarone, celecoxib, escitalopram, sertraline; moderate: citalopram, diphenhydramine, duloxetine (Table 1 footnotes). When several inhibitors were taken at one visit the paper summed potency scores (weak = 1, moderate = 2, potent = 3); a summed score of 1-2 is weak/moderate and 3 or more is potent, so this and CONMED_CYP2D6_INH_POTENT are mutually exclusive. Multiplier 0.675 on NDT->ENDO in NM and UM patients (phenotype) only.",
      source_name = "CYP2D6 inhibitor (weak/moderate)"
    ),
    CONMED_CYP2D6_INH_POTENT = list(
      description = "Concomitant potent CYP2D6 inhibitor at the visit (1 = yes)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Time-varying. Potent: clomipramine, flecainide, fluoxetine, fusidic acid, imatinib, paroxetine, propafenone, terbinafine (Table 1 footnote c), or a summed potency score of 3 or more. Multiplier 0.407 on NDT->ENDO in NM and UM patients (phenotype) only.",
      source_name = "CYP2D6 inhibitor (potent)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "tamoxifen", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tamoxifen", units = "nmol", specimen = "plasma", verified = TRUE),
    central_ndmtam = list(analyte = "N-desmethyltamoxifen", units = "nmol", specimen = "plasma", verified = TRUE),
    central_ohtam = list(analyte = "4-hydroxytamoxifen", units = "nmol", specimen = "plasma", verified = TRUE),
    central_endox = list(analyte = "endoxifen", units = "nmol", specimen = "plasma", verified = TRUE),
    central_zendox = list(analyte = "Z'-endoxifen", units = "nmol", specimen = "plasma", verified = TRUE),
    central_ohtamp = list(analyte = "4'-hydroxytamoxifen", units = "nmol", specimen = "plasma", verified = TRUE),
    central_noxtam = list(analyte = "tamoxifen N-oxide", units = "nmol", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 928L,
    n_studies = 1L,
    age_range = "25-84 years",
    age_median = "48 years",
    weight_range = "40-131 kg",
    weight_median = "64 kg",
    sex_female_pct = 100,
    disease_state = "Early (adjuvant) estrogen-receptor-positive breast cancer",
    dose_range = "Tamoxifen 20 mg once daily orally for up to 3 years",
    regions = "France (multicenter PHACS study, NCT01127295)",
    cyp2d6_phenotype = "UM 32 (3.7%), NM 730 (83.3%), IM 75 (8.6%), PM 39 (4.4%), missing 52; per-diplotype counts are not reported",
    co_medication = "CYP2D6 inhibitors at 253 visits in 126 patients (weak 135, moderate 44, potent 74 occasions)",
    notes = "Sparse steady-state sampling about 24 h post-dose every 6 months over 3 years; 3,919 time points, 27,433 concentrations of tamoxifen and six metabolites (Puszkiel 2021 Table 1 and Results)."
  )

  ini({
    # Absorption and volume
    lka <- fixed(log(0.90)); label("Tamoxifen absorption rate constant ka (1/h)") # Table 2: ka = 0.90 h-1 fixed
    lvc <- log(1410); label("Apparent volume of tamoxifen V_TAM, shared by all six metabolites (L)") # Table 2: V_TAM = 1,410 L (RSE 5.5%)

    # Tamoxifen -> N-desmethyltamoxifen (CYP3A4/5)
    lkmet_ndmtam <- log(5.12e-3); label("TAM -> NDT conversion rate constant k_TAM/NDT (1/h)") # Table 2: k_TAM/NDT = 5.12 x 10-3 h-1 (RSE 5.3%)
    cov_snp_cyp3a4_rs35599367_kmet_ndmtam <- 0.772; label("Multiplier on k_TAM/NDT in CYP3A4*22 carriers (unitless)") # Table 2: effect of CYP3A4*22 genotype = 0.772 (RSE 6.2%)
    cov_age_kmet_ndmtam <- -0.299; label("Power exponent of AGE/48 on k_TAM/NDT (unitless)") # Table 2: effect of age = -0.299 (RSE 20.1%)

    # Tamoxifen -> 4-hydroxytamoxifen (CYP2D6, CYP2C19)
    lkmet_ohtam <- log(3.03e-5); label("TAM -> 4-OHTAM conversion rate constant k_TAM/4-OHTAM (1/h)") # Table 2: k_TAM/4-OHTAM = 3.03 x 10-5 h-1 (RSE 31.9%)
    cov_cyp2d6_pm_im_kmet_ohtam <- 0.768; label("Multiplier on k_TAM/4-OHTAM in CYP2D6 IM or PM patients (unitless)") # Table 2: effect of CYP2D6 IM or PM phenotype = 0.768 (RSE 4.2%)
    cov_cyp2d6_missing_kmet_ohtam <- 1.24; label("Multiplier on k_TAM/4-OHTAM when CYP2D6 phenotype is missing (unitless)") # Table 2: effect of CYP2D6 missing phenotype = 1.24 (RSE 6.9%)
    cov_cyp2c19_s2_kmet_ohtam <- 0.866; label("Multiplier on k_TAM/4-OHTAM in CYP2C19*2 carriers (unitless)") # Table 2: effect of CYP2C19*2 genotype = 0.866 (RSE 4.1%)
    cov_age_kmet_ohtam <- -0.548; label("Power exponent of AGE/48 on k_TAM/4-OHTAM (unitless)") # Table 2: effect of age = -0.548 (RSE 20.6%)

    # Tamoxifen -> 4'-hydroxytamoxifen and tamoxifen N-oxide
    lkmet_ohtamp <- log(6.17e-8); label("TAM -> 4'-OHTAM conversion rate constant k_TAM/4'-OHTAM (1/h)") # Table 2: k_TAM/4'-OHTAM = 6.17 x 10-8 h-1 (RSE 1.6%)
    lkmet_noxtam <- log(2.48e-7); label("TAM -> NOX-TAM conversion rate constant k_TAM/NOX-TAM (1/h)") # Table 2: k_TAM/NOX-TAM = 2.48 x 10-7 h-1 (RSE 2.3%)
    cov_cyp2b6_star6_hom_kmet_noxtam <- 0.767; label("Multiplier on k_TAM/NOX-TAM in CYP2B6*6/*6 patients (unitless)") # Table 2: effect of CYP2B6*6/*6 genotype = 0.767 (RSE 7.2%)
    cov_age_kmet_noxtam <- -0.293; label("Power exponent of AGE/48 on k_TAM/NOX-TAM (unitless)") # Table 2: effect of age = -0.293 (RSE 35.5%)

    # N-desmethyltamoxifen -> endoxifen (CYP2D6), one typical value per CYP2D6 diplotype class
    lkmet_ndmtam_endox_umlike <- log(7.24e-4); label("NDT -> ENDO conversion rate constant k_NDT/ENDO in CYP2D6 NM/NM/IM and UM/UM (1/h)") # Table 2 diplotype: NM/NM/IM and UM/UM = 7.24 x 10-4 h-1 (RSE 10.2%)
    lkmet_ndmtam_endox_nm_nm <- log(6.39e-4); label("NDT -> ENDO conversion rate constant k_NDT/ENDO in CYP2D6 NM/NM (1/h)") # Table 2 diplotype: NM/NM = 6.39 x 10-4 h-1 (RSE 8.8%)
    lkmet_ndmtam_endox_nm_im <- log(4.36e-4); label("NDT -> ENDO conversion rate constant k_NDT/ENDO in CYP2D6 NM/IM (1/h)") # Table 2 diplotype: NM/IM = 4.36 x 10-4 h-1 (RSE 9.3%)
    lkmet_ndmtam_endox_nm_pm <- log(3.61e-4); label("NDT -> ENDO conversion rate constant k_NDT/ENDO in CYP2D6 NM/PM (1/h)") # Table 2 diplotype: NM/PM = 3.61 x 10-4 h-1 (RSE 8.8%)
    lkmet_ndmtam_endox_im_im <- log(1.93e-4); label("NDT -> ENDO conversion rate constant k_NDT/ENDO in CYP2D6 IM/IM (1/h)") # Table 2 diplotype: IM/IM = 1.93 x 10-4 h-1 (RSE 15.1%)
    lkmet_ndmtam_endox_im_pm <- log(1.68e-4); label("NDT -> ENDO conversion rate constant k_NDT/ENDO in CYP2D6 IM/PM (1/h)") # Table 2 diplotype: IM/PM = 1.68 x 10-4 h-1 (RSE 9.9%)
    lkmet_ndmtam_endox_pm_pm <- log(0.94e-4); label("NDT -> ENDO conversion rate constant k_NDT/ENDO in CYP2D6 PM/PM (1/h)") # Table 2 diplotype: PM/PM = 0.94 x 10-4 h-1 (RSE 12.3%)
    lkmet_ndmtam_endox_missing <- log(6.40e-4); label("NDT -> ENDO conversion rate constant k_NDT/ENDO with missing CYP2D6 diplotype (1/h)") # Table 2 diplotype: missing diplotype = 6.40 x 10-4 h-1 (RSE 10.7%)
    cov_conmed_cyp2d6_inh_weakmod_kmet_ndmtam_endox <- 0.675; label("Multiplier on k_NDT/ENDO with a weak/moderate CYP2D6 inhibitor in NM and UM patients (unitless)") # Table 2: effect of weak/moderate CYP2D6 inhibitor in NM and UM patients = 0.675 (RSE 6.3%)
    cov_conmed_cyp2d6_inh_potent_kmet_ndmtam_endox <- 0.407; label("Multiplier on k_NDT/ENDO with a potent CYP2D6 inhibitor in NM and UM patients (unitless)") # Table 2: effect of potent CYP2D6 inhibitor in NM and UM patients = 0.407 (RSE 5.9%)
    cov_age_kmet_ndmtam_endox <- -0.382; label("Power exponent of AGE/48 on k_NDT/ENDO (unitless)") # Table 2: effect of age = -0.382 (RSE 23.6%)

    # Remaining conversions
    lkmet_ndmtam_zendox <- log(4.08e-7); label("NDT -> Z'-ENDO conversion rate constant k_NDT/Z'-ENDO (1/h)") # Table 2: k_NDT/Z'-ENDO = 4.08 x 10-7 h-1 (RSE 1.0%)
    lkmet_ohtam_endox <- log(1.48e-3); label("4-OHTAM -> ENDO conversion rate constant k_4-OHTAM/ENDO (1/h)") # Table 2: k_4-OHTAM/ENDO = 1.48 x 10-3 h-1 (RSE 31.2%)

    # Elimination rate constants
    lkel_ndmtam <- log(2.39e-3); label("NDT elimination rate constant k_e,NDT (1/h)") # Table 2: k_e,NDT = 2.39 x 10-3 h-1 (RSE 7.5%)
    cov_snp_cyp3a4_rs35599367_kel_ndmtam <- 0.808; label("Multiplier on k_e,NDT in CYP3A4*22 carriers (unitless)") # Table 2: effect of CYP3A4*22 genotype = 0.808 (RSE 8.8%)
    cov_wt_kel_ndmtam <- 0.243; label("Power exponent of WT/64 on k_e,NDT (unitless)") # Table 2: effect of body weight = 0.243 (RSE 21.8%)
    lkel_endox <- log(8.15e-3); label("ENDO elimination rate constant k_e,ENDO (1/h)") # Table 2: k_e,ENDO = 8.15 x 10-3 h-1 (RSE 8.1%)
    lkel_ohtamp <- fixed(log(2.01e-6)); label("4'-OHTAM elimination rate constant k_e,4'-OHTAM (1/h)") # Table 2: k_e,4'-OHTAM = 2.01 x 10-6 h-1 fixed (intermediate model)
    lkel_noxtam <- fixed(log(1.77e-6)); label("NOX-TAM elimination rate constant k_e,NOX-TAM (1/h)") # Table 2: k_e,NOX-TAM = 1.77 x 10-6 h-1 fixed (intermediate model)
    lkel_zendox <- fixed(log(1.08e-5)); label("Z'-ENDO elimination rate constant k_e,Z'ENDO (1/h)") # Table 2: k_e,Z'ENDO = 1.08 x 10-5 h-1 fixed (intermediate model)

    # IIV (log-normal); variances = log(1 + CV^2) from the Table 2 %CV
    etalkmet_ndmtam ~ 0.0946 # Table 2 IIV k_TAM/NDT 31.5% CV: log(1 + 0.315^2) = 0.0946
    etalkmet_ohtam ~ 0.2280 # Table 2 IIV k_TAM/4-OHTAM 50.6% CV: log(1 + 0.506^2) = 0.2280
    etalkmet_ohtamp ~ 0.0377 # Table 2 IIV k_TAM/4'-OHTAM 19.6% CV: log(1 + 0.196^2) = 0.0377
    etalkmet_noxtam ~ 0.1837 # Table 2 IIV k_TAM/NOX-TAM 44.9% CV: log(1 + 0.449^2) = 0.1837
    etalkmet_ndmtam_endox ~ 0.1443 # Table 2 IIV k_NDT/ENDO 39.4% CV: log(1 + 0.394^2) = 0.1443
    etalkel_ndmtam ~ 0.2081 # Table 2 IIV k_e,NDT 48.1% CV: log(1 + 0.481^2) = 0.2081

    # Proportional residual error per compound
    propSd <- 0.309; label("Proportional residual error, tamoxifen (fraction)") # Table 2: residual variability TAM 30.9% CV
    propSd_ndmtam <- 0.344; label("Proportional residual error, NDT (fraction)") # Table 2: residual variability NDT 34.4% CV
    propSd_ohtam <- 0.380; label("Proportional residual error, 4-OHTAM (fraction)") # Table 2: residual variability 4-OHTAM 38.0% CV
    propSd_endox <- 0.412; label("Proportional residual error, ENDO (fraction)") # Table 2: residual variability ENDO 41.2% CV
    propSd_zendox <- 0.405; label("Proportional residual error, Z'-ENDO (fraction)") # Table 2: residual variability Z'-ENDO 40.5% CV
    propSd_ohtamp <- 0.349; label("Proportional residual error, 4'-OHTAM (fraction)") # Table 2: residual variability 4'-OHTAM 34.9% CV
    propSd_noxtam <- 0.590; label("Proportional residual error, NOX-TAM (fraction)") # Table 2: residual variability NOX-TAM 59.0% CV
  })

  model({
    # Tamoxifen base molecular weight (C26H29NO); converts the mg dose into the
    # nmol amounts in which the model and its nmol/L observations are written.
    mw_tam <- 371.52

    # CYP2D6 diplotype: NM/NM is the reference (all indicators 0)
    cyp2d6_dip_nm_nm <- 1 - CYP2D6_DIP_UMLIKE - CYP2D6_DIP_NM_IM - CYP2D6_DIP_NM_PM -
      CYP2D6_DIP_IM_IM - CYP2D6_DIP_IM_PM - CYP2D6_DIP_PM_PM - CYP2D6_MISSING
    # CYP2D6-inhibitor effects apply to NM and UM phenotype patients only
    inh_gate <- 1 - CYP2D6_IM - CYP2D6_PM - CYP2D6_MISSING

    # Individual rate constants (1/h)
    ka <- exp(lka)
    vc <- exp(lvc)
    kmet_ndmtam <- exp(lkmet_ndmtam + etalkmet_ndmtam) *
      cov_snp_cyp3a4_rs35599367_kmet_ndmtam^SNP_CYP3A4_RS35599367 *
      (AGE / 48)^cov_age_kmet_ndmtam
    kmet_ohtam <- exp(lkmet_ohtam + etalkmet_ohtam) *
      cov_cyp2d6_pm_im_kmet_ohtam^(CYP2D6_PM + CYP2D6_IM) *
      cov_cyp2d6_missing_kmet_ohtam^CYP2D6_MISSING *
      cov_cyp2c19_s2_kmet_ohtam^CYP2C19_S2_CARRIER *
      (AGE / 48)^cov_age_kmet_ohtam
    kmet_ohtamp <- exp(lkmet_ohtamp + etalkmet_ohtamp)
    kmet_noxtam <- exp(lkmet_noxtam + etalkmet_noxtam) *
      cov_cyp2b6_star6_hom_kmet_noxtam^CYP2B6_STAR6_HOM *
      (AGE / 48)^cov_age_kmet_noxtam
    lkmet_ndmtam_endox_typ <- lkmet_ndmtam_endox_umlike * CYP2D6_DIP_UMLIKE +
      lkmet_ndmtam_endox_nm_nm * cyp2d6_dip_nm_nm +
      lkmet_ndmtam_endox_nm_im * CYP2D6_DIP_NM_IM +
      lkmet_ndmtam_endox_nm_pm * CYP2D6_DIP_NM_PM +
      lkmet_ndmtam_endox_im_im * CYP2D6_DIP_IM_IM +
      lkmet_ndmtam_endox_im_pm * CYP2D6_DIP_IM_PM +
      lkmet_ndmtam_endox_pm_pm * CYP2D6_DIP_PM_PM +
      lkmet_ndmtam_endox_missing * CYP2D6_MISSING
    kmet_ndmtam_endox <- exp(lkmet_ndmtam_endox_typ + etalkmet_ndmtam_endox) *
      cov_conmed_cyp2d6_inh_weakmod_kmet_ndmtam_endox^(CONMED_CYP2D6_INH_WEAKMOD * inh_gate) *
      cov_conmed_cyp2d6_inh_potent_kmet_ndmtam_endox^(CONMED_CYP2D6_INH_POTENT * inh_gate) *
      (AGE / 48)^cov_age_kmet_ndmtam_endox
    kmet_ndmtam_zendox <- exp(lkmet_ndmtam_zendox)
    kmet_ohtam_endox <- exp(lkmet_ohtam_endox)
    kel_ndmtam <- exp(lkel_ndmtam + etalkel_ndmtam) *
      cov_snp_cyp3a4_rs35599367_kel_ndmtam^SNP_CYP3A4_RS35599367 *
      (WT / 64)^cov_wt_kel_ndmtam
    kel_endox <- exp(lkel_endox)
    kel_ohtamp <- exp(lkel_ohtamp)
    kel_noxtam <- exp(lkel_noxtam)
    kel_zendox <- exp(lkel_zendox)

    # Molar amounts (nmol); tamoxifen leaves central only by the four conversions
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot * 1e6 / mw_tam -
      (kmet_ndmtam + kmet_ohtam + kmet_ohtamp + kmet_noxtam) * central
    d/dt(central_ndmtam) <- kmet_ndmtam * central -
      (kmet_ndmtam_endox + kmet_ndmtam_zendox + kel_ndmtam) * central_ndmtam
    d/dt(central_ohtam) <- kmet_ohtam * central - kmet_ohtam_endox * central_ohtam
    d/dt(central_endox) <- kmet_ndmtam_endox * central_ndmtam +
      kmet_ohtam_endox * central_ohtam - kel_endox * central_endox
    d/dt(central_zendox) <- kmet_ndmtam_zendox * central_ndmtam - kel_zendox * central_zendox
    d/dt(central_ohtamp) <- kmet_ohtamp * central - kel_ohtamp * central_ohtamp
    d/dt(central_noxtam) <- kmet_noxtam * central - kel_noxtam * central_noxtam

    # Concentrations (nmol/L); every metabolite volume is fixed to V_TAM
    Cc <- central / vc
    Cc_ndmtam <- central_ndmtam / vc
    Cc_ohtam <- central_ohtam / vc
    Cc_endox <- central_endox / vc
    Cc_zendox <- central_zendox / vc
    Cc_ohtamp <- central_ohtamp / vc
    Cc_noxtam <- central_noxtam / vc

    Cc ~ prop(propSd)
    Cc_ndmtam ~ prop(propSd_ndmtam)
    Cc_ohtam ~ prop(propSd_ohtam)
    Cc_endox ~ prop(propSd_endox)
    Cc_zendox ~ prop(propSd_zendox)
    Cc_ohtamp ~ prop(propSd_ohtamp)
    Cc_noxtam ~ prop(propSd_noxtam)
  })
}
