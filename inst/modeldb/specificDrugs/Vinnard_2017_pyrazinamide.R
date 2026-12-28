Vinnard_2017_pyrazinamide <- function() {
  description <- "One-compartment population PK model with first-order absorption and first-order elimination for oral pyrazinamide in HIV/tuberculosis co-infected adults in Botswana (Vinnard 2017). Allometric body weight scaling (fixed exponents 0.75 on CL/F and 1 on V/F), female sex (exponential shift on CL/F), and systemic immune activation (percent CD38 and HLA-DR co-expression on CD8+ T cells, entered as a mean-normalised power term on CL/F) explain clearance and volume variability; between-subject variability on Ka, CL/F and V/F, and inter-occasion variability on V/F across the pre-ART and post-ART pharmacokinetic visits."
  reference <- paste(
    "Vinnard C, Ravimohan S, Tamuhla N, Pasipanodya J, Srivastava S,",
    "Modongo C, Zetola NM, Weissman D, Gumbo T, Bisson GP. (2017).",
    "Pyrazinamide clearance is impaired among HIV/tuberculosis patients",
    "with high levels of systemic immune activation.",
    "PLoS ONE 12(11):e0187624. doi:10.1371/journal.pone.0187624.",
    sep = " "
  )
  vignette <- "Vinnard_2017_pyrazinamide"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Pyrazinamide concentrations were quantified in SERUM by stable-isotope
  # dilution LC-ESI-MS/MS (Methods 'Analytical methods'; Results 'Pyrazinamide
  # pharmacokinetic model development'). The Abstract casually refers to
  # 'plasma' once, whereas the bioanalytical method and Results specify serum.
  compartmentData <- list(
    depot = list(analyte = "pyrazinamide", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "pyrazinamide", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight measured at each pharmacokinetic study visit",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying across visits (Results: 'allometric scaling of body weight (measured at each visit) on clearance and volume'). Normalised to 55.5 kg, the exact mean body weight of the S1 Table supplementary dataset (median 55.0 kg, range 37.3-77.0 kg across 46 subject-occasions), which reproduces the published Figure 6 population predictions within 0.8% across all verified points.",
      source_name = "WT"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male); lcl is the apparent oral clearance in men at reference weight and immune activation.",
      notes = "S1 Table encodes GENDER as 1 = male and 2 = female; map SEXF = as.integer(GENDER == 2). Male is the reference category in both the source model and the canonical register, so the published Table 2 coefficient (-0.40) applies directly without sign inversion. Enters CL/F exponentially as exp(cov_sexf_cl * SEXF), giving 33.0% lower CL/F in women than men (exp(-0.40) = 0.6703), verified against Figure 6 population predictions and direct FOCE re-estimation of S1 Table.",
      source_name = "GENDER"
    ),
    CD8_CD38DR_PCT = list(
      description = "Percentage of circulating CD8+ T cells co-expressing CD38 and HLA-DR (%CD38+HLA-DR+CD8+), the systemic immune-activation marker retained on apparent oral clearance in the final model",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Measured by flow cytometry on PBMCs at each pharmacokinetic visit (Methods 'Analytical methods', referencing companion report Vinnard 2017 Br J Clin Pharmacol 83:801-811). Enters CL/F as a power term normalised to 36.13%, the exact mean of the S1 Table supplementary dataset (median 35.7%, range 15.7-63.6% across 46 subject-occasions; visit-1 median 36.9%). Verified against Figure 5 eta-covariate slope, Figure 6 population predictions, Table 1 BSV reduction, and direct FOCE re-estimation of S1 Table.",
      source_name = "CD38"
    ),
    OCC = list(
      description = "Integer-valued pharmacokinetic study-visit occasion used to multiplex the inter-occasion-variability etas on apparent volume of distribution",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Two occasions in the Vinnard 2017 cohort (Methods 'Data collection'): OCC = 1 is the first PK visit, 5 to 28 days after starting anti-TB therapy and prior to ART initiation; OCC = 2 is the second PK visit, approximately 4 weeks after ART initiation (9 of 24 returning participants were still receiving pyrazinamide, 8 in S1 Table). Decomposed inside model() into binary indicators oc1 and oc2 that select the two IOV etas on log V/F. Records with OCC outside {1, 2} receive zero IOV contribution.",
      source_name = "OCC"
    )
  )

  # Screened by the paper on pyrazinamide PK parameters and NOT retained in
  # the final model (Results paragraphs 2 and 3, Table 1). Documented here
  # rather than in covariateData because they are never referenced in model().
  # Plasma sCD14 (Table 1, dOFV = 1.22, BSV-CL 21.1%) was also screened and
  # not retained; it is recorded in population$notes.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      notes = "Screened and not retained (Results paragraph 2: 'We did not observe significant covariate effects with age or baseline creatinine clearance'). Median 32 years, histogram in Figure 1 spanning 20-50 years (enrolment minimum 21 years)."
    ),
    CRCL_BASE = list(
      description = "Baseline creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = "Screened and not retained (Results paragraph 2). Renal insufficiency (CrCl < 50 mL/min) was an exclusion criterion."
    ),
    CD4_ABS = list(
      description = "Absolute CD4+ T-lymphocyte count",
      units = "cells/uL",
      type = "continuous",
      notes = "Screened on CL/F and V/F and not retained (Table 1: dOFV = 0.01, BSV-CL 21.5%). Median 238 cells/uL (IQR 105-339) at visit 1."
    ),
    HIV_VLOAD = list(
      description = "HIV-1 plasma viral load",
      units = "copies/mL",
      type = "continuous",
      notes = "Screened on CL/F (as log HIV viral load) and V/F and not retained (Table 1: dOFV = 0.37, BSV-CL 20.9%)."
    ),
    IL6 = list(
      description = "Plasma interleukin-6 concentration",
      units = "pg/mL",
      type = "continuous",
      notes = "Screened on CL/F (as log-IL6) and V/F and not retained (Table 1: dOFV = 0.09, BSV-CL 21.2%)."
    ),
    CRP = list(
      description = "Plasma C-reactive protein concentration",
      units = "ug/mL",
      type = "continuous",
      notes = "Screened on CL/F and V/F and not retained (Results paragraph 3)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 40L,
    n_studies = 1L,
    age_range = "21-50 years (enrolment >= 21 years; Figure 1 histogram bins 20-50 years)",
    age_median = "32 years",
    weight_range = "37.3-77.0 kg (S1 Table, n = 38 with complete CD38 data)",
    weight_median = "55.0 kg (mean 55.5 kg in S1 Table)",
    sex_female_pct = 45,
    race_ethnicity = "Citizens of Botswana (sub-Saharan African); detailed ancestry not reported.",
    disease_state = "ART-naive HIV-infected adults newly diagnosed with pulmonary tuberculosis and established on a standard WHO first-line antitubercular regimen under directly observed therapy.",
    dose_range = "Oral pyrazinamide once daily by WHO weight-based dosing bands: 800, 1200, 1600, 2000, and 2800 mg in S1 Table (visit 1: 1 at 800 mg, 19 at 1200 mg, 15 at 1600 mg, 3 at 2000 mg; visit 2: 6 at 1200 mg, 1 at 1600 mg, 1 at 2800 mg).",
    regions = "Botswana (Gaborone; Princess Marina Hospital Infectious Disease Care Clinic).",
    renal_function = "Creatinine clearance < 50 mL/min was an exclusion criterion.",
    hepatic_function = "ALT or AST > 3 times the upper limit of normal was an exclusion criterion.",
    co_medication = "Standard first-line antitubercular regimen (isoniazid, rifampicin, ethambutol, pyrazinamide) at visit 1; tenofovir/emtricitabine/efavirenz ART initiated prior to visit 2.",
    notes = "Prospective observational two-visit study (same Botswana cohort as Vinnard_2017_isoniazid and Vinnard_2017_rifampicin). 61 patients screened, 40 enrolled and sampled at visit 1 (5-28 days after anti-TB initiation, steady state, ART-naive; 55% male, median CD4+ count 238 cells/uL, IQR 105-339); 24 returned at visit 2 (~4 weeks after ART initiation), of whom 9 were still receiving pyrazinamide, giving 294 concentration-time points across both visits (276 rows / 272 non-missing concentrations in S1 Table for the 38 participants / 46 subject-occasions with %CD38+HLA-DR+CD8+ measurements). Sampling at 0, 0.3, 0.9, 2.2, 4.5 and 8 h post-dose after overnight fast; LC-ESI-MS/MS serum assay, LLOQ 0.6 mg/L. Plasma sCD14 was also screened on CL/F and not retained (Table 1: dOFV = 1.22, BSV-CL 21.1%). Shrinkage in the final model: epsilon 15.2%, eta-CL 20.4%, eta-V 40.5%, eta-Ka 14.4%. Estimation used FOCE in Phoenix NLME 7.0."
  )

  ini({
    # Structural PK parameters from Table 2 ('Typical Value (% RSE)' column),
    # 'Final model parameter estimates for the population pharmacokinetics of
    # pyrazinamide in adult HIV/tuberculosis patients'. Oral dosing without an
    # estimated bioavailability term, so CL/F and V/F are apparent parameters.
    lka <- log(1.31);  label("First-order absorption rate constant Ka (1/h)")                                          # Table 2: Ka = 1.31 hr-1 (RSE 14.14%); bootstrap median 1.32 (95% CI 1.06, 1.70)
    lcl <- log(3.52);  label("Apparent oral clearance CL/F in men at 55.5 kg and 36.13% CD38+HLA-DR+CD8+ (L/h)")       # Table 2: CL/F = 3.52 L/hr (RSE 3.83%); bootstrap median 3.49 (95% CI 3.23, 3.73)
    lvc <- log(28.57); label("Apparent central volume of distribution V/F at 55.5 kg (L)")                              # Table 2: V/F = 28.57 L (RSE 9.07%); bootstrap median 28.35 (95% CI 25.56, 32.13)

    # Allometric weight scaling exponents, explicitly marked '*Fixed' in Table 2.
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)")  # Table 2: Theta_CL/F,WT = 0.75* (*Fixed)
    cov_wt_vc <- fixed(1);    label("Allometric exponent of body weight on V/F (unitless)")   # Table 2: Theta_V/F,WT = 1* (*Fixed)

    # Covariate effects on apparent oral clearance (Table 2).
    # The paper does not print the covariate equations; exponential sex effect
    # and mean-normalised power immune-activation effect were verified against
    # Figure 6 (OBS vs PRED), Figure 5 (eta_CL slope), Table 1 (BSV drop), and
    # direct FOCE re-estimation of the S1 Table supplementary dataset.
    cov_sexf_cl           <- -0.40; label("Exponential effect of female sex on CL/F (unitless)")                          # Table 2: Theta_CL/F,gender = -0.40 (RSE 20.44%); bootstrap median -0.40 (95% CI -0.51, -0.23)
    cov_cd8_cd38dr_pct_cl <- -0.22; label("Power exponent on mean-normalised %CD38+HLA-DR+CD8+ for CL/F (unitless)")      # Table 2: Theta_CL/F,%CD38+HLADR+CD8+ = -0.22 (RSE 30.38%); bootstrap median -0.24 (95% CI -0.40, -0.07)

    # Between-subject variability (Table 2). Reported as CV% and converted to
    # log-normal variances via omega^2 = log(1 + CV^2).
    etalka ~ 0.38474  # Table 2: BSV Ka = 68.5% (RSE 22.7%); omega^2 = log(1 + 0.685^2) = 0.38474
    etalcl ~ 0.03017  # Table 2: BSV CL/F = 17.5% (RSE 6.3%); omega^2 = log(1 + 0.175^2) = 0.03017
    etalvc ~ 0.03259  # Table 2: BSV V/F = 18.2% (RSE 10.1%); omega^2 = log(1 + 0.182^2) = 0.03259

    # Inter-occasion variability on V/F across the two PK visits (OCC 1 = pre-ART,
    # OCC 2 = post-ART). Table 2 reports a single IOV of 11.7% CV (RSE 10.2%);
    # omega^2 = log(1 + 0.117^2) = 0.01360. The second occasion variance is fixed
    # equal to the first, matching the companion Vinnard_2017_isoniazid.R and
    # Vinnard_2017_rifampicin.R encoding.
    etaiov_vc_1 ~ 0.01360       # Table 2: IOV V/F = 11.7% (RSE 10.2%); omega^2 = log(1 + 0.117^2) = 0.01360 (occasion 1)
    etaiov_vc_2 ~ fix(0.01360)  # Table 2: IOV V/F = 11.7% (occasion 2, variance equal to occasion 1)

    # Combined additive plus proportional residual error (Table 2).
    # Concentrations are in mg/L (= ug/mL).
    addSd  <- 2.41; label("Additive residual error SD (mg/L)")            # Table 2: Additive error (SD, ug/mL) = 2.41 (RSE 96.36%); 1 ug/mL = 1 mg/L
    propSd <- 0.22; label("Proportional residual error; CV (fraction)")   # Table 2: Proportional error (% CV) = 0.22 (RSE 33.94%); bootstrap median 0.21 (95% CI 0.12, 0.28)
  })

  model({
    # 1. Derived covariate and occasion terms.
    #    Body weight normalised to 55.5 kg (mean WT in S1 Table) and
    #    %CD38+HLA-DR+CD8+ normalised to 36.13% (mean CD38 in S1 Table).
    wt_cl     <- (WT / 55.5)^cov_wt_cl
    wt_vc     <- (WT / 55.5)^cov_wt_vc
    sex_cl    <- exp(cov_sexf_cl * SEXF)
    immune_cl <- (CD8_CD38DR_PCT / 36.13)^cov_cd8_cd38dr_pct_cl

    oc1    <- (OCC == 1)
    oc2    <- (OCC == 2)
    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2

    # 2. Individual PK parameters.
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * wt_cl * sex_cl * immune_cl
    vc <- exp(lvc + etalvc + iov_vc) * wt_vc

    # 3. Micro-constant.
    kel <- cl / vc

    # 4. One-compartment oral PK system with first-order absorption and elimination.
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 5. Serum pyrazinamide concentration. Dose mg / volume L = mg/L (= ug/mL).
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
