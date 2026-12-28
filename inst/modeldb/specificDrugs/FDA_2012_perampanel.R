FDA_2012_perampanel <- function() {
  description <- paste0(
    "One-compartment population PK model of perampanel in adolescents and ",
    "adults (>=12 years) with refractory partial-onset seizures receiving ",
    "adjunctive perampanel in three pooled Phase 3 trials (Studies ",
    "E2007-G000-304, 305, and 306; n = 770 perampanel-treated patients), ",
    "fitted by the sponsor (Eisai Co., report CPMS-E2007-2011-003) and ",
    "reported in the FDA NDA 202834 Clinical Pharmacology / Pharmacometric ",
    "Review (2012-10-22). Because doses were taken at bedtime and sparse ",
    "blood samples were drawn during daytime clinic visits at maintenance ",
    "Visits 6, 7, and 8 (when absorption and distribution were complete), ",
    "the model uses bolus input into central with first-order elimination ",
    "and apparent volume of distribution fixed at 129 L. Apparent clearance ",
    "is CL/F = 0.770 * (1 + cov1 + cov2) * exp(etalcl + iov_cl), with linear ",
    "relative covariate effects of fat mass (FM/17.1), daily perampanel ",
    "dose (DOSE_PERAMPANEL_MGD - 2), female sex (SEXF), maintenance visit ",
    "index (OCC - 1), concomitant carbamazepine, oxcarbazepine, topiramate, ",
    "and phenytoin plasma concentration (CP_PHENYTOIN_NGML/16204). ",
    "Exponential IIV (46.4% CV) and three-occasion IOV (21.3% CV) act on ",
    "CL/F; residual error is combined proportional (8.0%) and additive ",
    "(4.02 ng/mL). Companion exposure-response seizure-frequency model: ",
    "modellib('FDA_2012_perampanel_lsr28')."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research. Fycompa (perampanel) NDA 202834 (ORIG-1), Clinical",
    "Pharmacology Review (Section 4.2 Consult Review: Pharmacometric Review;",
    "Sponsor Study CPMS-E2007-2011-003), decision date 2012-10-22.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/202834%20perampanel%20clinpharm_prea.pdf",
    sep = " "
  )
  vignette <- "FDA_2012_perampanel"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  compartmentData <- list(
    central = list(
      analyte = "perampanel",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    FM = list(
      description = "Fat body mass (fatty body mass) at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed at baseline. Cohort median 17.1 kg (range 1.6-98.1 kg;",
        "5th-95th percentiles 7.93-40.72 kg; Table 3 and Appendix 1).",
        "Enters the additive relative bracket on CL/F literally as",
        "cov_fm_cl * (FM / 17.1) (NOT (FM - 17.1)/17.1): at FM = 17.1 kg,",
        "Dose = 8 mg, Visit 8, male, no inducing AEDs, this yields",
        "0.770 * (1 - 0.138 + 0.0220*6 - 0.0231*2) = 0.7298 L/h, matching",
        "the reported 0.730 L/h and all 26 cells of Appendix 1 (pp. 84-85)."
      ),
      source_name = "FBM"
    ),
    DOSE_PERAMPANEL_MGD = list(
      description = "Total daily oral perampanel maintenance dose",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Once-daily bedtime dose (studied maintenance levels: 2, 4, 8, and",
        "12 mg/day). Enters the additive relative bracket on CL/F as",
        "cov_dose_perampanel_mgd_cl * (DOSE_PERAMPANEL_MGD - 2), centred at",
        "the minimum daily dose of 2 mg/day (Section 4.2 p. 67)."
      ),
      source_name = "DOS"
    ),
    SEXF = list(
      description = "Sex indicator; 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Section 4.2 p. 67 writes -0.162 * (SEX - 1) with SEX = 1 for male",
        "and 2 for female (while p. 65 prose states 0 = male, 1 = female);",
        "both reduce identically to cov_sexf_cl * SEXF with SEXF = 0 (male)",
        "or 1 (female) and no sign change."
      ),
      source_name = "SEX"
    ),
    OCC = list(
      description = "Maintenance sampling-visit occasion index: 1 = Visit 6 (week 10), 2 = Visit 7 (week 14), 3 = Visit 8 (week 19)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Perampanel plasma samples were collected as two samples 1-2 h apart",
        "at Visits 6, 7, and 8 during maintenance (Section 4.2 p. 64).",
        "OCC = 1, 2, 3 maps 1-to-1 to Visits 6, 7, 8 so (OCC - 1) equals",
        "(VIS - 6) for the fixed visit effect (-0.0231 per visit after",
        "Visit 6) and selects the corresponding IOV random effect",
        "etaiov_cl_1..3."
      ),
      source_name = "VIS"
    ),
    CONMED_CBZ = list(
      description = "Concomitant carbamazepine indicator; 1 = co-administered, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant carbamazepine)",
      notes = paste(
        "379 patients in the Phase 3 PK dataset received carbamazepine",
        "(Section 2.4 p. 39). Adds +1.67 inside the CL/F relative bracket,",
        "increasing CL/F ~2.76-fold in males and ~3.13-fold in females",
        "(Appendix 1 p. 85)."
      ),
      source_name = "CAR"
    ),
    CONMED_OXC = list(
      description = "Concomitant oxcarbazepine indicator; 1 = co-administered, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant oxcarbazepine)",
      notes = paste(
        "201 patients in the Phase 3 PK dataset received oxcarbazepine",
        "(Section 2.4 p. 39). Adds +0.841 inside the CL/F relative bracket,",
        "increasing CL/F ~1.89-fold in males and ~2.07-fold in females",
        "(Appendix 1 p. 85)."
      ),
      source_name = "OXC"
    ),
    CP_PHENYTOIN_NGML = list(
      description = "Concomitant phenytoin plasma concentration",
      units = "ng/mL",
      type = "continuous",
      notes = paste(
        "91 patients in the Phase 3 PK dataset received phenytoin (Section",
        "2.4 p. 39). Enters the CL/F relative bracket linearly as",
        "cov_cp_phenytoin_ngml_cl * (CP_PHENYTOIN_NGML / 16204), where",
        "16204 ng/mL is the reference concentration printed in Table 4 and",
        "Appendix 1 p. 85 (increasing CL/F ~1.99-fold in males and",
        "~2.20-fold in females at 16204 ng/mL). Set to 0 when phenytoin",
        "is not co-administered.",
        "Reference as the source reports it: 0 ng/mL (no concomitant phenytoin)."
      ),
      source_name = "FENC"
    ),
    CONMED_TPM = list(
      description = "Concomitant topiramate indicator; 1 = co-administered, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant topiramate)",
      notes = paste(
        "226 patients in the Phase 3 PK dataset received topiramate (Section",
        "2.4 p. 39). Adds +0.228 inside the CL/F relative bracket,",
        "increasing CL/F ~1.24-fold in males and ~1.29-fold in females",
        "(Appendix 1 p. 85)."
      ),
      source_name = "TOP"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      notes = "Tested in covariate analysis (Section 4.2 p. 65, Appendix 2 p. 85) and not retained in the final model."
    ),
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      notes = "Tested in covariate analysis (Section 4.2 p. 65); fat body mass (FM) was retained instead."
    ),
    BMI = list(
      description = "Body mass index at baseline",
      units = "kg/m^2",
      type = "continuous",
      notes = "Tested in covariate analysis (Section 4.2 p. 65) and not retained in the final model."
    ),
    CRCL = list(
      description = "Creatinine clearance at baseline",
      units = "mL/min",
      type = "continuous",
      notes = "Tested in covariate analysis (Section 4.2 p. 65, Appendix 2 p. 85) and not retained in the final model."
    ),
    ALT = list(
      description = "Alanine aminotransferase at baseline",
      units = "IU/L",
      type = "continuous",
      notes = "Tested in covariate analysis (Section 4.2 p. 65, Appendix 2 p. 85) and not retained in the final model."
    ),
    CONMED_CLB = list(
      description = "Concomitant clobazam",
      units = "(binary)",
      type = "binary",
      notes = "Tested in covariate analysis (N = 115; Section 2.4 p. 39) and not retained on perampanel CL/F."
    ),
    CONMED_PB = list(
      description = "Concomitant phenobarbital",
      units = "(binary)",
      type = "binary",
      notes = "Tested in covariate analysis (N = 54; Section 2.4 p. 39) and not retained; FDA reviewer noted limited sample size."
    ),
    CONMED_VPA = list(
      description = "Concomitant valproic acid",
      units = "(binary)",
      type = "binary",
      notes = "Tested in covariate analysis (N = 350; Section 2.4 p. 39) and not retained on perampanel CL/F."
    ),
    CONMED_ZNS = list(
      description = "Concomitant zonisamide",
      units = "(binary)",
      type = "binary",
      notes = "Tested in covariate analysis (N = 94; Section 2.4 p. 39) and not retained on perampanel CL/F."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 770L,
    n_studies = 3L,
    age_range = "12-76 years (active arms 12-74 years)",
    age_median = "33.0 years (mean 34.5, SD 13.4)",
    weight_range = "25.0-142.9 kg (active arms 25.0-142.2 kg)",
    weight_median = "69.0 kg (mean 71.1, SD 18.2)",
    sex_female_pct = 51.2,
    race_ethnicity = c(
      White = 75.5,
      Asian = 12.0,
      Chinese = 7.7,
      Black = 2.2,
      AmericanIndian_AlaskaNative = 0.4,
      Other = 2.3
    ),
    disease_state = paste(
      "Adolescent and adult patients (>=12 years) with partial-onset",
      "seizures with or without secondarily generalized seizures on 1-3",
      "concomitant antiepileptic drugs"
    ),
    dose_range = "2, 4, 8, or 12 mg oral tablet once daily at bedtime (titrated by 2 mg/day weekly from 2 mg/day)",
    regions = "Multinational (three pivotal Phase 3 trials: E2007-G000-304, 305, and 306)",
    notes = paste(
      "Sponsor Phase 3 population PK analysis (CPMS-E2007-2011-003; FDA NDA",
      "202834 Clinical Pharmacology Review, Section 4.2 Pharmacometric",
      "Review, pp. 64-68, Tables 3-4, Appendix 1 pp. 84-85). PK dataset",
      "comprises 770 perampanel-treated patients (2 mg: 134, 4 mg: 136,",
      "8 mg: 324, 12 mg: 176); Table 3 also includes 339 placebo patients",
      "(All N = 1109, 51.2% female; active arms 399/770 = 51.8% female).",
      "Baseline fat body mass median 17.1 kg (mean 20.0, SD 11.3, range",
      "1.6-98.1 kg; 5th-95th percentiles 7.93-40.72 kg). Plasma samples",
      "were collected at two time points 1-2 h apart at Visits 6 (week 10),",
      "7 (week 14), and 8 (week 19); LC-MS/MS linear range 1-500 ng/mL",
      "(Table 17)."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Structural PK parameters. FDA NDA 202834 Clinical Pharmacology
    # Review, Section 4.2 Pharmacometric Review, pp. 67-68 (PDF pp. 59-60),
    # Table 4 (embedded image on PDF p. 60, sourced from sponsor popPK
    # report p. 184). One-compartment bolus-input model with first-order
    # elimination.
    # ------------------------------------------------------------------
    lcl <- log(0.770); label("Basal perampanel apparent clearance CL/F parameter (L/h)") # Section 4.2 Table 4 (p. 68, PDF p. 60) theta3 'CL basal (L/h)' = 0.770 (SEE 0.0452, 6%, 95% CI [0.681; 0.859])
    lvc <- fixed(log(129)); label("Apparent volume of distribution V/F (L)")             # Section 4.2 p. 67 (PDF p. 59): 'The apparent volume of distribution (V) was fixed to 129 L.'

    # ------------------------------------------------------------------
    # Covariate effects on basal CL/F (additive inside 1 + COV1 + COV2).
    # Equation on Section 4.2 p. 67 (PDF p. 59) and Table 4 (PDF p. 60).
    # ------------------------------------------------------------------
    cov_fm_cl <- -0.138; label("Fractional change in basal CL/F per unit of FM/17.1 kg (unitless)")                                  # Table 4 theta4 'Effect of FBM (centred to 17.1 kg)' = -0.138 (SEE 0.0314, 23%, 95% CI [-0.2; -0.076])
    cov_dose_perampanel_mgd_cl <- 0.0220; label("Fractional change in basal CL/F per mg/day of perampanel dose above 2 mg/day (day/mg)") # Table 4 theta5 'Effect of perampanel dose' = 0.0220 (SEE 0.00696, 32%, 95% CI [0.008; 0.036])
    cov_sexf_cl <- -0.162; label("Fractional change in basal CL/F for females relative to males (unitless)")                         # Table 4 theta6 'Effect of sex' = -0.162 (SEE 0.0438, 27%, 95% CI [-0.248; -0.076])
    cov_occ_cl <- -0.0231; label("Fractional change in basal CL/F per maintenance visit after Visit 6 (unitless)")                   # Table 4 theta7 'Effect of visit relative to Visit 6' = -0.0231 (SEE 0.00771, 33%, 95% CI [-0.038; -0.008])
    cov_conmed_cbz_cl <- 1.67; label("Fractional change in basal CL/F with concomitant carbamazepine (unitless)")                    # Table 4 theta8 'Effect of carbamazepine co-administration' = 1.67 (SEE 0.137, 8%, 95% CI [1.401; 1.939])
    cov_conmed_oxc_cl <- 0.841; label("Fractional change in basal CL/F with concomitant oxcarbazepine (unitless)")                   # Table 4 theta9 'Effect of oxcarbazepine co-administration' = 0.841 (SEE 0.0942, 11%, 95% CI [0.656; 1.026])
    cov_cp_phenytoin_ngml_cl <- 0.942; label("Fractional change in basal CL/F per unit of phenytoin concentration divided by 16204 ng/mL (unitless)") # Table 4 theta10 'Effect of phenytoin co-administration by concentration (centralized to 16204)' = 0.942 (SEE 0.137, 15%, 95% CI [0.673; 1.211])
    cov_conmed_tpm_cl <- 0.228; label("Fractional change in basal CL/F with concomitant topiramate (unitless)")                      # Table 4 theta11 'Effect of topiramate co-administration' = 0.228 (SEE 0.0565, 25%, 95% CI [0.117; 0.339])

    # ------------------------------------------------------------------
    # Inter-individual and inter-occasion variability on CL/F.
    # Table 4 (PDF p. 60) prints variances directly with approximate
    # %CV = 100*sqrt(omega^2): 100*sqrt(0.215) = 46.4%, 100*sqrt(0.0455)
    # = 21.3%. Three maintenance sampling occasions: Visits 6, 7, and 8.
    # ------------------------------------------------------------------
    etalcl ~ 0.215            # Table 4 'Between subject variability on CL' omega1^2 = 0.215 (SEE 0.0143, 7%, 95% CI [0.187; 0.243]; printed 46.4% CV)
    etaiov_cl_1 ~ 0.0455      # Table 4 'IOV' = 0.0455 (SEE 0.00485, 11%, 95% CI [0.036; 0.055]; printed 21.3% CV); maintenance Visit 6 (OCC = 1)
    etaiov_cl_2 ~ fix(0.0455) # Shared IOV variance for maintenance Visit 7 (OCC = 2)
    etaiov_cl_3 ~ fix(0.0455) # Shared IOV variance for maintenance Visit 8 (OCC = 3)

    # ------------------------------------------------------------------
    # Residual error model. Table 4 (PDF p. 60) parameterises residual
    # error via theta1 (proportional SD) and theta2 (additive SD in
    # ng/mL), confirmed by the right-hand summary column (8.0% and 4.0).
    # ------------------------------------------------------------------
    propSd <- 0.0800; label("Proportional residual error on perampanel plasma concentration (fraction)") # Table 4 theta1 'proportional' = 0.0800 (SEE 0.00436, 5%, 95% CI [0.0715; 0.0885]; printed 8.0%)
    addSd  <- 4.02;   label("Additive residual error on perampanel plasma concentration (ng/mL)")        # Table 4 theta2 'additive' = 4.02 (SEE 0.841, 21%, 95% CI [2.37; 5.67]; printed 4.0)
  })

  model({
    # 1. Maintenance sampling-occasion indicators (Visits 6, 7, 8)
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3

    # 2. Additive relative covariate terms on basal CL/F (Section 4.2 p. 67)
    cov1 <- cov_fm_cl * (FM / 17.1) +
      cov_dose_perampanel_mgd_cl * (DOSE_PERAMPANEL_MGD - 2) +
      cov_sexf_cl * SEXF +
      cov_occ_cl * (OCC - 1)
    cov2 <- cov_conmed_cbz_cl * CONMED_CBZ +
      cov_conmed_oxc_cl * CONMED_OXC +
      cov_cp_phenytoin_ngml_cl * (CP_PHENYTOIN_NGML / 16204) +
      cov_conmed_tpm_cl * CONMED_TPM

    # 3. Individual PK parameters
    cl <- exp(lcl) * (1 + cov1 + cov2) * exp(etalcl + iov_cl)
    vc <- exp(lvc)

    # 4. Micro-constant and one-compartment bolus-input ODE
    kel <- cl / vc
    d/dt(central) <- -kel * central

    # 5. Plasma concentration in ng/mL (dose in mg, vc in L -> mg/L * 1000 = ng/mL)
    Cc <- central / vc * 1000
    Cc ~ add(addSd) + prop(propSd)
  })
}
