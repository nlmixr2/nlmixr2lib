KloppSchulze_2020_tamoxifen <- function() {
  description <- "Joint parent-metabolite population PK model for oral tamoxifen and its active metabolite endoxifen in adult women with breast cancer pooled from six clinical studies (Klopp-Schulze 2020): one-compartment tamoxifen with lagged first-order absorption, eliminated by a non-endoxifen clearance (CL20/F, age and rifampicin effects) and an endoxifen-formation clearance (CL23/F, CYP2D6 activity-score category, rifampicin and paroxetine/fluoxetine effects) into a one-compartment endoxifen model whose clearance and volume are fixed from an endoxifen-only study; interindividual and interoccasion variability on both clearances"
  reference <- paste(
    "Klopp-Schulze L, Mueller-Schoell A, Neven P, Koolen SLW, Mathijssen RHJ,",
    "Joerger M, Kloft C. Integrated Data Analysis of Six Clinical Studies",
    "Points Toward Model-Informed Precision Dosing of Tamoxifen.",
    "Front Pharmacol. 2020;11:283. doi:10.3389/fphar.2020.00283"
  )
  vignette <- "KloppSchulze_2020_tamoxifen"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on the tamoxifen non-endoxifen clearance CL20/F, normalised to the reference age 65 years (Supplementary Material Eq. 4: 'median value of the tamoxifen PK database'). Missing ages (n = 10) were imputed with the population median in the source analysis.",
      source_name = "Age"
    ),
    CYP2D6 = list(
      description = "CYP2D6 activity score (CPIC consensus, genotype-derived)",
      units = "(unitless)",
      type = "continuous",
      reference_category = NULL,
      notes = "Genotype-derived CPIC activity score in 0.5 steps from 0 to 3 (paper Methods, 'Pharmacogenetics'). The model uses it as an ordered categorical covariate with five fractional-change categories on CL23/F and AS = 2 as reference (Supplementary Material Eq. 8): AS 0, 0.5, 1, 1.5 each get their own coefficient and AS 2.5 and 3 share one. Values are binned to the nearest category inside model() (AS < 0.25 -> 0; < 0.75 -> 0.5; < 1.25 -> 1; < 1.75 -> 1.5; < 2.25 -> 2; otherwise 2.5-3). Patients without CYP2D6 information were set to AS = 2 in the source analysis (Results).",
      source_name = "CYP2D6 AS"
    ),
    CONMED_RIFAMPICIN = list(
      description = "Concomitant rifampicin (strong CYP3A inducer)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "1 = rifampicin co-administered, 0 = not. Time-varying (Study 4 gave rifampicin temporarily; the paper attributes 39.8% of the IOV on CL20/F to this time-varying covariate). Fractional-change effects (Supplementary Material Eq. 1) on CL20/F (+6.51), CL23/F (+1.18) and V_TAM/F (+0.581). Missing comedication data were set to 0 in the source analysis.",
      source_name = "RIF"
    ),
    CONMED_CYP2D6_INH = list(
      description = "Concomitant potent CYP2D6-inhibiting SSRI (paroxetine or fluoxetine)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "1 = paroxetine or fluoxetine co-administered, 0 = not (the source pools the two drugs into one 'SSRI' indicator; escitalopram / citalopram count as 0). Time-varying (Study 5 switched patients from paroxetine/fluoxetine to escitalopram). Fractional-change effect -0.654 on CL23/F only (Supplementary Material Section 1.2.1).",
      source_name = "SSRI"
    ),
    OCC = list(
      description = "Occasion index",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Consumed by the '| OCC' interoccasion etas in ini(), not by a model() expression. In the source an occasion is one study day (one dosing interval, 24 h); 73% of patients had 3-4 occasions (Methods, Eq. 2). rxode2 draws an occasion effect per subject and occasion only when at least one subject has two or more OCC levels; give every simulated subject at least two occasions.",
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "tamoxifen", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tamoxifen", units = "mg", specimen = "plasma", verified = TRUE),
    central_endox = list(analyte = "endoxifen", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 468,
    n_studies = 6,
    n_observations = 3554,
    age_range = "25-95 years",
    age_median = "64 years",
    sex_female_pct = 100,
    disease_state = "Breast cancer (adjuvant 43%, neo-adjuvant 13%, metastatic 42%) on chronic oral tamoxifen",
    dose_range = "20 mg (96% of patients) or 40 mg oral tamoxifen once daily at steady state",
    regions = "Belgium (Leuven) and the Netherlands (Rotterdam)",
    cyp2d6_activity_score_pct = c(
      AS0 = 5.8,
      AS0.5 = 7.7,
      AS1 = 26.3,
      AS1.5 = 11.3,
      AS2 = 40.8,
      AS2.5 = 0.4,
      AS3 = 0.9,
      not_reported = 6.8
    ),
    co_medication = "Paroxetine or fluoxetine 4.9% of patients (23 switched to escitalopram/citalopram during Study 5); rifampicin 5 patients (Study 4)",
    notes = "Pooled from six clinical tamoxifen studies (Neven 2018, Poppe 2016, de Graan 2011, Binkhorst 2012, 2016, 2015a); Table 1 of Klopp-Schulze 2020 gives per-study demographics, sampling and dosing. All patients were adult women. Endoxifen and tamoxifen were measured in serum (Studies 1-3) or plasma (Studies 4-6) by validated LC-MS/MS assays (Supplementary Material Section 1.1)."
  )

  ini({
    # Table 2 of Klopp-Schulze 2020: final joint tamoxifen-endoxifen model.
    # Typical values are for the reference patient (CYP2D6 AS = 2, 65 years,
    # no rifampicin, no paroxetine/fluoxetine; Results).
    lka <- log(1.78)
    label("Tamoxifen first-order absorption rate constant ka (1/h)") # Table 2, 'ka [1/h]' = 1.78
    ltlag <- log(0.389)
    label("Tamoxifen absorption lag time tlag (h)") # Table 2, 't lag [h]' = 0.389
    lvc <- log(1120)
    label("Apparent tamoxifen volume of distribution V_TAM/F (L)") # Table 2, 'V TAM /F [L]' = 1120
    lcl_nonmet <- log(5.77)
    label("Apparent tamoxifen clearance by routes other than endoxifen formation CL20/F (L/h)") # Table 2, 'CL20/F [L/h] (Ref.)' = 5.77
    lcl_met <- log(0.493)
    label("Apparent endoxifen formation clearance from tamoxifen CL23/F (L/h)") # Table 2, 'CL23/F [L/h] (Ref.)' = 0.493
    lcl_endox <- fixed(log(5.1))
    label("Apparent endoxifen clearance CL30/F (L/h)") # Table 2, 'CL30/F [L/h]' = 5.10 fixed (Ahmad 2010b)
    lvc_endox <- fixed(log(400))
    label("Apparent endoxifen volume of distribution V_ENDX/F (L)") # Table 2, 'V ENDX /F [L]' = 400 fixed (Ahmad 2010b)

    # Covariate effects. Table 2 prints magnitudes; the signs come from the
    # Results text and the reversed confidence-interval bounds of the
    # decreasing effects (e.g. age CI '1.05, 0.72'; AS 0 CI '0.769, 0.674').
    cov_age_cl_nonmet <- -0.886
    label("Power exponent of age (AGE/65) on CL20/F (unitless)") # Table 2, 'CL20/F_Age**' = 0.886; Results 'CL20/F decreased with age'
    cov_conmed_rifampicin_cl_nonmet <- 6.51
    label("Fractional change in CL20/F with rifampicin (fraction)") # Table 2, 'CL20/F_Rifampicin*' = 6.51
    cov_conmed_rifampicin_vc <- 0.581
    label("Fractional change in V_TAM/F with rifampicin (fraction)") # Table 2, 'V TAM /F_Rifampicin*' = 0.581
    cov_conmed_rifampicin_cl_met <- 1.18
    label("Fractional change in CL23/F with rifampicin (fraction)") # Table 2, 'CL23_Rifampicin*' = 1.18
    cov_conmed_cyp2d6_inh_cl_met <- -0.654
    label("Fractional change in CL23/F with paroxetine or fluoxetine (fraction)") # Table 2, 'CL23_SSRI*' = 0.654; Results '65.4% decrease in CL23/F'
    cov_cyp2d6_as0_cl_met <- -0.722
    label("Fractional change in CL23/F for CYP2D6 activity score 0 vs 2 (fraction)") # Table 2, 'CL23/F_AS: 0*' = 0.722; Results '72.2% reduced'
    cov_cyp2d6_as05_cl_met <- -0.510
    label("Fractional change in CL23/F for CYP2D6 activity score 0.5 vs 2 (fraction)") # Table 2, 'CL23/F_AS: 0.5*' = 0.510; Results '51.0% reduced'
    cov_cyp2d6_as1_cl_met <- -0.323
    label("Fractional change in CL23/F for CYP2D6 activity score 1 vs 2 (fraction)") # Table 2, 'CL23/F_AS: 1*' = 0.323; Results 'fractional decrease 32.3%'
    cov_cyp2d6_as15_cl_met <- -0.211
    label("Fractional change in CL23/F for CYP2D6 activity score 1.5 vs 2 (fraction)") # Table 2, 'CL23/F_AS: 1.5*' = 0.211; Results 'fractional decrease 21.1%'
    cov_cyp2d6_as25_cl_met <- 0.533
    label("Fractional change in CL23/F for CYP2D6 activity score 2.5-3 vs 2 (fraction)") # Table 2, 'CL23/F_AS: 2.5-3*' = 0.533; Results '53.3% increased'

    # Interindividual variability (exponential; variances on the log scale).
    etalcl_nonmet ~ 0.148 # Table 2, 'IIV CL20/F' = 0.148 (39.9% CV)
    etalcl_met ~ 0.201 # Table 2, 'IIV CL23/F' = 0.201 (47.2% CV)

    # Interoccasion variability; one occasion = one study day (Eq. 2).
    etaiov_lcl_nonmet ~ 0.0222 | OCC # Table 2, 'IOV CL20/F' = 0.0222 (15.0% CV)
    etaiov_lcl_met ~ 0.0289 | OCC # Table 2, 'IOV CL23/F' = 0.0289 (17.1% CV)

    # Residual error: log-transform-both-sides additive error (Eq. 3), i.e.
    # exponential on the linear scale. Table 2 gives variances; SD = sqrt.
    expSd <- sqrt(0.0260)
    label("Additive log-scale residual SD, tamoxifen (fraction)") # Table 2, 'RUV tamoxifen' = 0.0260 variance (16.2% CV)
    expSd_endox <- sqrt(0.0267)
    label("Additive log-scale residual SD, endoxifen (fraction)") # Table 2, 'RUV endoxifen' = 0.0267 variance (16.5% CV)
  })

  model({
    # CYP2D6 activity-score categories (Supplementary Material Eq. 8), AS = 2
    # reference; AS 2.5 and 3 share one coefficient.
    as0 <- 0
    as05 <- 0
    as1 <- 0
    as15 <- 0
    as25 <- 0
    if (CYP2D6 < 0.25) {
      as0 <- 1
    } else if (CYP2D6 < 0.75) {
      as05 <- 1
    } else if (CYP2D6 < 1.25) {
      as1 <- 1
    } else if (CYP2D6 < 1.75) {
      as15 <- 1
    } else if (CYP2D6 >= 2.25) {
      as25 <- 1
    }

    ka <- exp(lka)
    tlag <- exp(ltlag)
    vc <- exp(lvc) * (1 + cov_conmed_rifampicin_vc * CONMED_RIFAMPICIN)

    # Fractional-change covariate models (Supplementary Material Eqs. 1, 4, 8)
    # combined multiplicatively; the additive combination would make CL23/F
    # negative for a poor metaboliser on an SSRI (1 - 0.722 - 0.654 < 0).
    cl_nonmet <- exp(lcl_nonmet + etalcl_nonmet + etaiov_lcl_nonmet) *
      (AGE / 65)^cov_age_cl_nonmet *
      (1 + cov_conmed_rifampicin_cl_nonmet * CONMED_RIFAMPICIN)
    cl_met <- exp(lcl_met + etalcl_met + etaiov_lcl_met) *
      (1 + cov_cyp2d6_as0_cl_met * as0 + cov_cyp2d6_as05_cl_met * as05 +
        cov_cyp2d6_as1_cl_met * as1 + cov_cyp2d6_as15_cl_met * as15 +
        cov_cyp2d6_as25_cl_met * as25) *
      (1 + cov_conmed_rifampicin_cl_met * CONMED_RIFAMPICIN) *
      (1 + cov_conmed_cyp2d6_inh_cl_met * CONMED_CYP2D6_INH)
    cl_endox <- exp(lcl_endox)
    vc_endox <- exp(lvc_endox)

    # Fraction of tamoxifen converted to endoxifen (paper Eq. 7).
    fm <- cl_met / (cl_met + cl_nonmet)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (cl_nonmet + cl_met) / vc * central
    # Formation is mass-based (no molar-mass correction is described; the
    # molar masses of tamoxifen and endoxifen differ by about 0.5%).
    d/dt(central_endox) <- cl_met / vc * central - cl_endox / vc_endox * central_endox
    alag(depot) <- tlag

    # Dose in mg and volumes in L give mg/L; x 1000 -> ng/mL.
    Cc <- 1000 * central / vc
    Cc_endox <- 1000 * central_endox / vc_endox
    Cc ~ lnorm(expSd)
    Cc_endox ~ lnorm(expSd_endox)
  })
}
