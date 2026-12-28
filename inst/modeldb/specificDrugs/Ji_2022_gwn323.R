Ji_2022_gwn323 <- function() {
  description <- paste(
    "Two-compartment population PK model with linear elimination for the",
    "agonistic human anti-GITR IgG1 monoclonal antibody GWN323 in patients",
    "with advanced solid tumors (Phase I first-in-human study NCT02740270;",
    "10-1500 mg Q3W IV monotherapy or 10-750 mg Q3W IV with spartalizumab",
    "100-300 mg). Body weight is a power covariate centered at 70 kg on CL",
    "and VC. Log-normal IIV on CL, VC (with CL-VC correlation), and VP;",
    "combined proportional and additive residual error (Monolix 2021R1;",
    "Ji 2022 Table S6 and Figure 5)."
  )
  reference <- paste(
    "Ji Y, Knee D, Chen X, Dang A, Mataraza J, Wolf B, Sy SKB.",
    "Model-informed drug development for immuno-oncology agonistic anti-GITR",
    "antibody GWN323: Dose selection based on MABEL and biologically active",
    "dose. Clin Transl Sci. 2022;15(9):2218-2229. doi:10.1111/cts.13355.",
    "Clinical population PK parameters from Supporting Information Table S6;",
    "covariate functional form from Results ('GWN323 population PK');",
    "simulated concentration-time profiles and target-attainment probability",
    "in Figure 5 and Figure S5.",
    sep = " "
  )
  vignette <- "Ji_2022_gwn323"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Centered at 70 kg in power models on CL (exponent 0.8) and VC (exponent 0.66 in Table S6, rounded to 0.7 in main text).",
      source_name        = "Weight"
    )
  )

  covariatesDataExcluded <- list(
    HT = list(
      description        = "Height",
      units              = "cm",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened in stepwise covariate modeling (p = 0.05 forward, p = 0.01 backward) and not retained in the final model (Methods).",
      source_name        = "height"
    ),
    BMI = list(
      description        = "Body mass index",
      units              = "kg/m^2",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened in stepwise covariate modeling (p = 0.05 forward, p = 0.01 backward) and not retained in the final model (Methods).",
      source_name        = "body mass index"
    ),
    AGE = list(
      description        = "Age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened in stepwise covariate modeling (p = 0.05 forward, p = 0.01 backward) and not retained in the final model (Methods).",
      source_name        = "age"
    ),
    SEXF = list(
      description        = "Female sex indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 = male",
      notes              = "Gender screened in stepwise covariate modeling (p = 0.05 forward, p = 0.01 backward) and not retained in the final model (Methods).",
      source_name        = "gender"
    )
  )

  compartmentData <- list(
    central     = list(analyte = "GWN323", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "GWN323", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species        = "human",
    n_subjects     = NA_integer_,
    n_studies      = 1L,
    disease_state  = "patients with advanced solid tumors (Phase I FIH study NCT02740270)",
    dose_range     = "GWN323 10-1500 mg Q3W IV alone, or GWN323 10-750 mg Q3W IV + spartalizumab 100-300 mg Q3W IV",
    notes          = paste(
      "Study NCT02740270 design and demographics were published previously",
      "(Piha-Paul et al. 2021, Ref. 22); Ji 2022 does not tabulate N subjects",
      "or baseline weight/age distributions. Race and spartalizumab",
      "co-administration were also screened in stepwise covariate modeling",
      "(p = 0.05 forward, p = 0.01 backward) and were not retained.",
      "Parameter estimation performed in Monolix 2021R1 (Supplemental Materials)."
    )
  )

  ini({
    # Structural PK parameters (Table S6, reference 70 kg adult).
    # Note: main text Results prints CL as '0.54 L/day' (0.0225 L/h), which is
    # inconsistent with Table S6 (0.013 L/h = 0.312 L/day) and Figure 5; Table
    # S6 CL = 0.013 L/h reproduces Figure 5 profiles and target-attainment rates.
    lcl <- log(0.013); label("Clearance CL (L/h)") # Table S6: CL = 0.013 +/- 0.0011 L/h
    lvc <- log(3.39);  label("Central volume of distribution VC (L)") # Table S6: VC = 3.39 +/- 0.16 L (RSE 4.87%)
    lq  <- log(0.032); label("Intercompartmental clearance Q (L/h)") # Table S6: Q = 0.032 +/- 0.0052 L/h
    lvp <- log(2.61);  label("Peripheral volume of distribution VP (L)") # Table S6: VP = 2.61 +/- 0.41 L (RSE 15.8%)

    # Power-model body weight covariates centered at 70 kg (Table S6 and Results).
    cov_wt_cl <- 0.8;  label("Power exponent of body weight on CL (unitless)") # Table S6: Weight on CL = 0.8 +/- 0.31 (RSE 38.9%)
    cov_wt_vc <- 0.66; label("Power exponent of body weight on VC (unitless)") # Table S6: Weight on VC = 0.66 +/- 0.22 (RSE 33.7%; main text rounds to 0.7)

    # Inter-individual variability (Table S6, Monolix 2021R1 log-scale SD omega;
    # variances = omega^2, covariance = corr * omega_CL * omega_VC).
    # Methods mentions BSV on all four parameters, but final Table S6 reports
    # IIV only on CL, VC (with CL-VC correlation), and VP (none on Q).
    etalcl + etalvc ~ c(0.46^2, 0.65 * 0.46 * 0.27, 0.27^2) # Table S6: CL = 0.46 (RSE 14.8%), VC = 0.27 (RSE 15.0%), Corr(CL, VC) = 0.65 (RSE 34.8%)
    etalvp ~ 0.41^2                                          # Table S6: VP = 0.41 (RSE 41.6%)

    # Combined proportional and additive residual error (Table S6).
    # Additive SD converted from 696.94 ng/mL to 0.69694 ug/mL to match Cc units.
    propSd <- 0.14;    label("Proportional residual error (fraction)") # Table S6: Proportional SD = 0.14 +/- 0.012 (RSE 8.56%)
    addSd  <- 0.69694; label("Additive residual error (ug/mL)") # Table S6: Additive SD = 696.94 +/- 50 ng/mL (RSE 7.17%) = 0.69694 ug/mL
  })

  model({
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q  <- exp(lq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central)     <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Dose in mg, volume in L -> concentration in mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
