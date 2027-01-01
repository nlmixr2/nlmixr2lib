Shah_2019_factorviii <- function() {
  description <- "Integrated population PK model for factor VIII (FVIII) activity after single 60 IU/kg intravenous infusions of two extended-half-life recombinant FVIII products, BAY 94-9027 (damoctocog alfa pegol) and rFVIIIFc (efmoroctocog alfa), in 18 adult men with severe hemophilia A from a randomized two-way crossover study (Shah 2019). Two-compartment disposition for rFVIIIFc; one-compartment disposition for BAY 94-9027 (no peripheral distribution). Lean body weight enters CL and Vc as power functions; BAY 94-9027 lowers CL by a relative 21% whose magnitude varies log-normally between patients. Log-normal IIV on CL and Vc; combined additive and proportional residual error on one-stage-assay FVIII activity."
  reference <- paste(
    "Shah A, Solms A, Wiegmann S, Ahsman M, Berntorp E, Tiede A, Iorio A,",
    "Mancuso ME, Zhivkov T, Lissitchkov T. Direct comparison of two",
    "extended-half-life recombinant FVIII products: a randomized, crossover",
    "pharmacokinetic study in patients with severe hemophilia A.",
    "Ann Hematol. 2019;98(9):2035-2044. doi:10.1007/s00277-019-03747-2.",
    "PMID:31236667. PMCID:PMC6700041. Open Access under CC BY 4.0.",
    "Final parameter estimates are in Table 3.",
    sep = " "
  )
  vignette <- "Shah_2019_factorviii"
  units <- list(time = "h", dosing = "IU", concentration = "IU/dL")

  covariateData <- list(
    LBM = list(
      description = "Lean body weight (canonical column LBM; source paper uses LBW).",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects on CL (exponent 1.03) and Vc (exponent 1.10) (Shah 2019 Table 3 'Effect of LBW on CL' / 'Effect of LBW on Vc of distribution'; the Table 3 footnote expands LBW as 'low body weight', a misprint for lean body weight, the covariate named in the Methods). The paper prints neither the reference (centering) LBW nor the body-composition formula, and Table 1 reports no body weight, height or LBW. The model centres on a rounded adult-male LBW of 50 kg, which is close to the 49.1 kg centring of the predecessor integrated BAY 94-9027 model by the same group (Solms_2020_BAY94_9027); with LBM = 50 the model returns the Table 3 typical values exactly. Time-fixed per subject.",
      source_name = "LBW"
    ),
    FORM_FVIII_DAMOCTOCOG = list(
      description = "Product indicator: 1 = the dose is BAY 94-9027 (damoctocog alfa pegol, Jivi), 0 = the dose is rFVIIIFc (efmoroctocog alfa, Elocta/Eloctate).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (rFVIIIFc)",
      notes = "Time-varying within subject in the crossover design: set it on every dose and observation record of each treatment period. BAY 94-9027 multiplies CL by (1 + cov_form_fviii_damoctocog_cl * exp(etacov_form_fviii_damoctocog_cl)) (Shah 2019 Table 3 footnote b) and has no peripheral distribution (Q applies only to rFVIIIFc, Table 3 footnote a). In this model the reference product is rFVIIIFc, not a standard-half-life FVIII. Because the CL ratio is 1 - 0.21 * exp(eta), it is non-positive for eta > log(1/0.21), about 4 in 10,000 simulated BAY 94-9027 patients; screen large simulations for non-positive cl.",
      source_name = "product"
    )
  )

  covariatesDataExcluded <- list(
    VWF = list(
      description = "Plasma von Willebrand factor antigen.",
      units = "IU/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Named in the Methods as a candidate covariate on CL carried over from the previous BAY 94-9027 analyses, but not in the final model (Shah 2019 Table 3 has no VWF effect). 'Because of the small study size, no additional covariate search was conducted' (Methods, Population PK model)."
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "FVIII activity (BAY 94-9027 or rFVIIIFc)",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(analyte = "FVIII activity (rFVIIIFc only)", units = "IU", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 18L,
    n_studies = 1L,
    age_range = "22-65 years",
    age_median = "34 years (mean 36.0, SD 11.7)",
    bmi_range = "18.6-29.7 kg/m^2",
    bmi_median = "25.5 kg/m^2 (mean 24.8, SD 3.7)",
    weight_range = "not reported",
    sex_female_pct = 0,
    race_ethnicity = c(White = 100),
    disease_state = "Severe hemophilia A (FVIII < 1 IU/dL), previously treated with >= 150 exposure days of FVIII, no history of FVIII inhibitor; no prior extended-half-life FVIII exposure.",
    dose_range = "Single 60 IU/kg intravenous 10-min infusion of BAY 94-9027 and of rFVIIIFc in randomized crossover order, >= 7 days apart.",
    regions = "Single centre (Bulgaria)",
    notes = "Randomized, open-label, two-way crossover study NCT03364998 (Shah 2019 Methods; Table 1). FVIII activity by one-stage clotting assay (LLOQ 1 IU/dL), sampled pre-dose and 0.25-120 h after each infusion; data below the LLOQ were handled with the M3 method. One patient with pre-existing anti-PEG IgM was an outlier and his BAY 94-9027 profile was excluded from the model; his rFVIIIFc profile was retained. Ten BAY 94-9027 and 16 rFVIIIFc single observations with |CWRES| > 2.5 were removed as outliers during model development."
  )

  ini({
    # Typical values for an rFVIIIFc dose at the reference LBW (Shah 2019
    # Table 3). Volumes in dL and clearances in dL/h, so a dose in IU gives
    # FVIII activity in IU/dL.
    lcl <- log(1.57); label("Clearance of rFVIIIFc at the reference LBW (dL/h)") # Table 3 'CL (dL/h)' = 1.57 (RSE 10.5%)
    lvc <- log(28.3); label("Central volume of distribution at the reference LBW (dL)") # Table 3 'Vc of distribution (dL)' = 28.3 (RSE 3.59%)
    lq <- log(0.69); label("Intercompartmental clearance, rFVIIIFc only (dL/h)") # Table 3 'Q (dL/h)' = 0.69 (RSE 20.2%); footnote a 'Only applies for rFVIIIFc'
    lvp <- log(6.02); label("Peripheral volume of distribution, rFVIIIFc only (dL)") # Table 3 'Vp of distribution (dL)' = 6.02 (RSE 14.5%); footnote a

    # Power exponents of LBW, centred on an assumed 50 kg (see covariateData).
    cov_lbm_cl <- 1.03; label("Power exponent of LBW on CL (unitless)") # Table 3 'Effect of LBW on CL' = 1.03 (RSE 32.9%)
    cov_lbm_vc <- 1.10; label("Power exponent of LBW on Vc (unitless)") # Table 3 'Effect of LBW on Vc of distribution' = 1.10 (RSE 15.5%)

    # CL(BAY 94-9027) = CL(rFVIIIFc) * (1 + relative reduction) (Table 3 footnote b).
    cov_form_fviii_damoctocog_cl <- -0.21; label("Relative change in CL for BAY 94-9027 vs rFVIIIFc (fraction)") # Table 3 'Relative reduction of CL for BAY 94-9027 compared with rFVIIIFc' = -0.21 (RSE 14.0%)

    # IIV. Table 3 prints each variance to two decimals with a %CV beside it;
    # the %CV equals sqrt(variance), the convention its proportional residual
    # row (0.09, 29.7 %CV) confirms, so the variances here are the squared
    # %CVs, which carry three significant figures.
    etalcl ~ 0.1109 # Table 3 'Inter-individual variability in CL' = 0.11 (33.3 %CV); 0.333^2 = 0.1109
    etalvc ~ 0.01232 # Table 3 'Inter-individual variability in Vc of distribution' = 0.01 (11.1 %CV); 0.111^2 = 0.01232
    etacov_form_fviii_damoctocog_cl ~ 0.2153 # Table 3 'Inter-individual variability in change in CL for BAY 94-9027 compared with rFVIIIFc' = 0.20 (46.4 %CV); 0.464^2 = 0.2153

    # Combined residual error; Table 3 reports both components as variances.
    addSd <- sqrt(0.296); label("Additive residual error SD (IU/dL)") # Table 3 'Residual error, additive component (variance)' = 0.296 (RSE 18.2%); sqrt = 0.544
    propSd <- 0.297; label("Proportional residual error SD (fraction)") # Table 3 'Residual error, proportional component (variance [%CV])' = 0.09 (29.7 %CV); Results: 'residual error was nearly halved to 29.7 %CV'
  })
  model({
    # The between-patient variability of the product effect sits on the
    # magnitude of the reduction, so every patient clears BAY 94-9027 more
    # slowly than rFVIIIFc ('all patients ... had a lower CL for BAY 94-9027
    # compared with rFVIIIFc, the magnitude varied considerably between the
    # subjects (%CV, 46%)', Results).
    red_cl <- cov_form_fviii_damoctocog_cl * exp(etacov_form_fviii_damoctocog_cl)
    cl <- exp(lcl + etalcl) * (LBM / 50)^cov_lbm_cl * (1 + red_cl * FORM_FVIII_DAMOCTOCOG)
    vc <- exp(lvc + etalvc) * (LBM / 50)^cov_lbm_vc

    # No peripheral compartment could be identified for BAY 94-9027 (RSE of
    # Q > 180%); the authors fixed its Q to 0.001, which is numerically a
    # one-compartment model. Here Q is exactly zero for BAY 94-9027.
    q <- exp(lq) * (1 - FORM_FVIII_DAMOCTOCOG)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # FVIII activity: IU over dL gives IU/dL.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
