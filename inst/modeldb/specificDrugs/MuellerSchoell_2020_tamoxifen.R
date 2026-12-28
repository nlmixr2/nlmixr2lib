MuellerSchoell_2020_tamoxifen <- function() {
  description <- paste(
    "Joint parent-metabolite population PK model for oral tamoxifen and its",
    "active metabolite endoxifen in adult women with breast cancer (1,388",
    "patients pooled from 10 studies): one-compartment tamoxifen with",
    "first-order absorption and lag time, linked by a first-order formation",
    "clearance to a one-compartment endoxifen model. CYP2D6 activity score",
    "(ordered categorical, fractional change) acts on endoxifen formation;",
    "age and body weight (power functions) act on tamoxifen clearance."
  )
  reference <- paste(
    "Mueller-Schoell A, Klopp-Schulze L, Schroth W, Murdter T, Michelet R,",
    "Brauch H, Huisinga W, Joerger M, Neven P, Koolen SLW, Mathijssen RHJ,",
    "Copson E, Eccles D, Chen S, Chowbay B, Tfayli A, Zgheib NK, Schwab M,",
    "Kloft C. Obesity Alters Endoxifen Plasma Levels in Young Breast Cancer",
    "Patients: A Pharmacometric Simulation Approach. Clin Pharmacol Ther.",
    "2020;108(3):661-670. doi:10.1002/cpt.1960"
  )
  vignette <- "MuellerSchoell_2020_tamoxifen"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    CYP2D6 = list(
      description = paste(
        "CYP2D6 activity score (AS) assigned from the CYP2D6 diplotype",
        "per the CPIC guideline for CYP2D6 and tamoxifen therapy."
      ),
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject (germline genotype). Used as an ORDERED",
        "CATEGORICAL covariate in increments of 0.5 (Figure 1 legend: 'from",
        "0 to >= 2 in increments of 0.5') with a fractional-change model on",
        "the endoxifen formation clearance CL23/F; AS = 2 is the reference",
        "(Table 4 footnote b). Categories with their own estimate: 0, 0.5,",
        "1, 1.5, and > 2 (2.5-3 pooled). Patients with missing genotype",
        "(2.81%) were imputed AS = 2 in the source. AS 0-1 includes poor",
        "(AS 0) and intermediate (AS 0.5-1) metabolizers; AS >= 1.5 are",
        "normal (including ultrarapid) metabolizers (Methods). A",
        "non-half-integer score (a CPIC 2020 *10 allele scored 0.25) is",
        "binned to the nearest 0.5 category inside model()."
      ),
      source_name = "AS"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on tamoxifen clearance CL20/F, normalised by the",
        "pooled-dataset median age of 55 years (Results: 'a typical (AS 2,",
        "median age 55 years) patient'; Table 1 pooled median 55, range",
        "22-95)."
      ),
      source_name = "Age"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on tamoxifen clearance CL20/F, normalised to 68 kg",
        "(the Table 2 reference-subpopulation median that the paper's",
        "simulations were run at; Table 1 lists the pooled median as 67 kg).",
        "The total body-weight exponent on CL20/F is 1.034, encoded as a fixed",
        "allometric 0.75 (cov_wt_cl_allo) plus the estimated 0.284",
        "(cov_wt_cl, Table 4). Table 4 and the Results prose print only the",
        "0.284 term, but every weight-stratified figure and risk table in the",
        "paper (Figures 2-3, SU1/SU2) requires the total 1.034 exponent and is",
        "missed 2-4x by 0.284 alone; digitising Figure 3 recovers 0.75 + 0.284",
        "= 1.034 to 4 significant figures. See the vignette Errata. The fixed",
        "0.75 is inferred from the published figures, not printed; the",
        "Supporting Information (Wiley, paywalled) could not be obtained to",
        "confirm it and an author query is recommended."
      ),
      source_name = "Body weight"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "tamoxifen", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tamoxifen", units = "mg", specimen = "plasma", verified = TRUE),
    central_endox = list(analyte = "endoxifen", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 1388,
    n_studies = 10,
    age_range = "22-95 years (median 55)",
    weight_range = "39-150 kg (median 67)",
    sex_female_pct = 100,
    race_ethnicity = c(
      White = 80.6,
      Asian = 11.0,
      `Middle-Eastern Arab` = 5.55,
      African = 0.87,
      Indian = 0.87,
      `not reported` = 1.01
    ),
    disease_state = paste(
      "Estrogen-receptor-positive breast cancer (81% adjuvant, 4.3%",
      "neoadjuvant, 7.2% primary metastatic, 7.0% metastatic) at tamoxifen",
      "steady state; premenopausal 41.0%, postmenopausal 26.3%, not reported",
      "32.7%."
    ),
    dose_range = "Tamoxifen 20 mg (n = 1,373) or 40 mg (n = 15) orally once daily at steady state.",
    regions = "Germany, Belgium, the Netherlands, Switzerland, United Kingdom, Singapore, Lebanon",
    notes = paste(
      "Pooled development dataset (studies 1-6, n = 452, sparse and dense",
      "sampling; the Klopp-Schulze 2020 analysis) and evaluation dataset",
      "(studies 7-10, n = 936, one steady-state trough per patient). CYP2D6",
      "genotype-predicted phenotype: 53.8% normal, 37.8% intermediate, 5.55%",
      "poor, 2.81% not reported (Table 1). Patients on strong CYP2D6",
      "inhibitors or CYP3A4 inducers were excluded."
    )
  )

  ini({
    # Absorption and tamoxifen volume were fixed to the development-dataset
    # estimates because the evaluation dataset held troughs only
    # (Methods; Figure 1 legend; Table 4 'Fixed').
    lka <- fixed(log(1.08))
    label("Tamoxifen absorption rate constant ka (1/h)") # Table 4: ka = 1.08 1/h Fixed
    ltlag <- fixed(log(0.442))
    label("Tamoxifen absorption lag time tlag (h)") # Table 4: tlag = 0.442 h Fixed
    lvc <- fixed(log(912))
    label("Tamoxifen apparent volume of distribution V_TAM/F (L)") # Table 4: V TAM/F = 912 L Fixed

    # Endoxifen disposition fixed to the single-compound endoxifen study of
    # Ahmad et al. 2010 (paper ref. 34; Methods; Table 4 'Fixed').
    lcl_endox <- fixed(log(5.10))
    label("Apparent endoxifen clearance CL30/F (L/h)") # Table 4: CL30/F = 5.10 L/h Fixed
    lvc_endox <- fixed(log(400))
    label("Endoxifen apparent volume of distribution V_ENDX/F (L)") # Table 4: VENDX/F = 400 L Fixed

    lcl <- log(5.07)
    label("Apparent tamoxifen clearance to products other than endoxifen CL20/F at age 55 y and 68 kg (L/h)") # Table 4: CL20/F = 5.07 L/h, RSE 1%
    cov_age_cl <- -0.17
    label("Power exponent of age (normalised to 55 years) on CL20/F (unitless)") # Table 4: CL20/F_Age = -0.17, RSE 21%
    # Total body-weight exponent on CL20/F = cov_wt_cl_allo + cov_wt_cl = 1.034.
    # The fixed 0.75 allometric base is not printed in the paper; it is inferred
    # from the published Figure 2/3 and SU1/SU2 results, which the Table 4 0.284
    # term alone misses 2-4x. See the vignette Errata.
    cov_wt_cl_allo <- fixed(0.75)
    label("Allometric base of the body-weight exponent on CL20/F (unitless)") # Inferred from Figures 2-3; not printed (see Errata)
    cov_wt_cl <- 0.284
    label("Estimated body-weight power exponent on CL20/F above the allometric base (unitless)") # Table 4: CL20/F_Body weight = 0.284, RSE 19%

    lcl_form_endox <- log(0.459)
    label("Apparent endoxifen formation clearance CL23/F for CYP2D6 activity score 2 (L/h)") # Table 4: CL23/F = 0.459 L/h, RSE 2%
    cov_cyp2d6_as0_cl_form_endox <- -0.759
    label("Fractional change in CL23/F for CYP2D6 activity score 0 (fraction)") # Table 4: CL23/F_AS: 0 = -0.759, RSE 2%
    cov_cyp2d6_as05_cl_form_endox <- -0.598
    label("Fractional change in CL23/F for CYP2D6 activity score 0.5 (fraction)") # Table 4: CL23/F_AS: 0.5 = -0.598, RSE 4%
    cov_cyp2d6_as1_cl_form_endox <- -0.347
    label("Fractional change in CL23/F for CYP2D6 activity score 1 (fraction)") # Table 4: CL23/F_AS: 1 = -0.347, RSE 6%
    cov_cyp2d6_as15_cl_form_endox <- -0.16
    label("Fractional change in CL23/F for CYP2D6 activity score 1.5 (fraction)") # Table 4: CL23/F_AS: 1.5 = -0.16, RSE 18%
    cov_cyp2d6_asgt2_cl_form_endox <- 0.302
    label("Fractional change in CL23/F for CYP2D6 activity score above 2 (2.5-3) (fraction)") # Table 4: CL23/F_AS: 2.5-3 = 0.302, RSE 28%

    # IIV variances on the log scale; the CV in Table 4 is sqrt(exp(omega^2) - 1).
    etalcl ~ 0.148 # Table 4: IIV CL20/F = 0.148 (39.9% CV), RSE 5%
    etalcl_form_endox ~ 0.192 # Table 4: IIV CL23/F = 0.192 (46.0% CV), RSE 5%

    # Log-transform-both-sides residual error (Klopp-Schulze 2020 Eq. 3, the
    # framework this model updates). Table 4 reports the variances, whose
    # square roots are the log-scale SDs: sqrt(0.0295) = 0.1718 and
    # sqrt(0.037) = 0.1924. The tamoxifen-endoxifen residual covariance
    # (0.0228, correlation 0.69) cannot be expressed in nlmixr2 and is
    # dropped.
    expSd <- 0.1718
    label("Log-scale residual SD for tamoxifen concentrations (unitless)") # Table 4: RUV tamoxifen = 0.0295 (17.3% CV), RSE 11%
    expSd_endox <- 0.1924
    label("Log-scale residual SD for endoxifen concentrations (unitless)") # Table 4: RUV endoxifen = 0.037 (19.4% CV), RSE 7%
  })

  model({
    # Reference covariate values: pooled-dataset median age (Results) and
    # median body weight (Table 1; not printed as the normalising value).
    age_ref <- 55
    wt_ref <- 68

    # CYP2D6 activity score as an ordered categorical covariate, AS = 2 the
    # reference. Bins are centred on the 0.5-step scores the source used.
    as_0 <- 0
    as_05 <- 0
    as_1 <- 0
    as_15 <- 0
    as_gt2 <- 0
    if (CYP2D6 < 0.25) {
      as_0 <- 1
    } else if (CYP2D6 < 0.75) {
      as_05 <- 1
    } else if (CYP2D6 < 1.25) {
      as_1 <- 1
    } else if (CYP2D6 < 1.75) {
      as_15 <- 1
    } else if (CYP2D6 >= 2.25) {
      as_gt2 <- 1
    }
    cyp2d6_cl_form <- 1 +
      cov_cyp2d6_as0_cl_form_endox * as_0 +
      cov_cyp2d6_as05_cl_form_endox * as_05 +
      cov_cyp2d6_as1_cl_form_endox * as_1 +
      cov_cyp2d6_as15_cl_form_endox * as_15 +
      cov_cyp2d6_asgt2_cl_form_endox * as_gt2

    ka <- exp(lka)
    tlag <- exp(ltlag)
    vc <- exp(lvc)
    cl <- exp(lcl + etalcl) * (AGE / age_ref)^cov_age_cl *
      (WT / wt_ref)^(cov_wt_cl_allo + cov_wt_cl)
    cl_form_endox <- exp(lcl_form_endox + etalcl_form_endox) * cyp2d6_cl_form
    cl_endox <- exp(lcl_endox)
    vc_endox <- exp(lvc_endox)

    # Tamoxifen leaves the central compartment by CL20/F (other products)
    # and CL23/F (endoxifen formation). Endoxifen is tracked in tamoxifen
    # mass equivalents; the molar masses differ by 0.5% (371.5 vs 373.5
    # g/mol), and the source reports both analytes in ng/mL.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (cl + cl_form_endox) / vc * central
    d/dt(central_endox) <- cl_form_endox / vc * central - cl_endox / vc_endox * central_endox
    lag(depot) <- tlag

    # mg/L to ng/mL.
    Cc <- 1000 * central / vc
    Cc_endox <- 1000 * central_endox / vc_endox

    Cc ~ lnorm(expSd)
    Cc_endox ~ lnorm(expSd_endox)
  })
}
