Hill_2014_dactinomycin <- function() {
  description <- paste(
    "Three-compartment intravenous population PK model for dactinomycin",
    "(actinomycin D) in 117 pediatric and young-adult patients with cancer",
    "(<=21 years) receiving short IV infusions (1-5 min). All disposition",
    "parameters are allometrically scaled to 70 kg total body weight with",
    "fixed theory-based exponents (0.75 on clearances, 1.0 on volumes),",
    "with correlated log-normal IIV on CL, Q3, and V3, independent IIV on",
    "V1, and proportional residual error (final Model 2)."
  )
  reference <- paste(
    "Hill CR, Cole M, Errington J, Malik G, Boddy AV, Veal GJ.",
    "Characterisation of the Clinical Pharmacokinetics of Actinomycin D",
    "and the Influence of ABCB1 Pharmacogenetic Variation on Actinomycin D",
    "Disposition in Children with Cancer.",
    "Clin Pharmacokinet. 2014;53(8):741-751.",
    "doi:10.1007/s40262-014-0153-2"
  )
  vignette <- "Hill_2014_dactinomycin"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  compartmentData <- list(
    central = list(
      analyte = "dactinomycin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "dactinomycin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "dactinomycin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling on all six disposition parameters normalized to",
        "70 kg (Hill 2014 Methods, Eq. 1-2): clearances (CL, Q2, Q3) scale as",
        "(WT / 70)^0.75 and volumes (V1, V2, V3) scale as (WT / 70)^1.0.",
        "PK cohort weight distribution (Table 1, n = 117): <10 kg (14%),",
        "10-30 kg (61%), 30-60 kg (21%), >60 kg (5%)."
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened post-hoc against etaCL and etaV1 in Stata after body-weight",
        "allometry (Hill 2014 Statistical Analysis); not retained in the final",
        "model. Median 4.6 years (range 0.3-19.8 years; Table 1)."
      )
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Screened post-hoc against etaCL and etaV1 in Stata (Hill 2014",
        "Statistical Analysis); not retained in the final model. PK cohort",
        "was 55/117 (47.0%) female (Table 1)."
      )
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Available prior to treatment in 113/117 PK patients (median 37",
        "umol/L, range 12-90 umol/L); screened post-hoc against etaCL and",
        "etaV1 with no association found (Hill 2014 Results)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 117L,
    n_studies = 2L,
    age_range = "0.3-19.8 years",
    age_median = "4.6 years",
    weight_range = "<10 to >60 kg (approx. 5-87 kg in Fig. 3)",
    sex_female_pct = 47.0,
    race_ethnicity = c(WhiteBritish = 88.0, Other = 12.0),
    disease_state = paste(
      "Pediatric and young-adult cancer patients (<=21 years) receiving",
      "actinomycin D (dactinomycin) as part of standard chemotherapy. PK",
      "cohort diagnoses (Table 1, n = 117): Wilms tumour 44 (38%),",
      "rhabdomyosarcoma 44 (38%), Ewing sarcoma 24 (21%), other tumours 5 (4%)."
    ),
    dose_range = paste(
      "0.19-2.5 mg (0.4-1.6 mg/m^2) as a short IV infusion (1-5 min),",
      "capped at 2 mg for larger children (BSA >1.3 m^2 at 1.5 mg/m^2);",
      "infants <1 year or <10 kg received 0.02-0.05 mg/kg."
    ),
    regions = "United Kingdom (multicentre; UK Trent Multicentre Research Ethics Committee)",
    n_observations = paste(
      "650 valid plasma samples from 117 patients (pre-dose and 5, 15, 30",
      "min and 2, 4, 8, 24, 26 h post-dose; full early and late sampling in",
      "82 patients [70%]); LC-MS/MS assay LLOQ 0.25 ng/mL (0.25 ug/L)."
    ),
    notes = paste(
      "Demographics from Hill 2014 Table 1 (n = 117 valid PK patients out of",
      "158 recruited between August 2004 and September 2012 across trials",
      "PK 2003 08 and PK 2006 07 / NCT00900354). Distinct cohort from earlier",
      "Veal/Mondick studies. Post-hoc covariate screening on etaCL and etaV1",
      "found no significant effect of age, sex, serum creatinine (n = 113),",
      "central venous catheter line type (single, double, Portocath), or",
      "ABCB1 SNPs 1236C>T (rs1128503), 3435C>T (rs1045642), and 2677G>T/A",
      "(rs2032582) (n = 105 matched PK-PG). Fitted in NONMEM 7.2 (FOCE-I)."
    )
  )

  ini({
    # Structural PK parameters for a 70 kg reference patient (Model 2, Table 2
    # and Supplementary Table S2; Hill 2014)
    lcl <- log(13.9); label("Clearance CL at 70 kg (L/h)") # Table 2, CL = 13.9 L/h/70 kg (95% CI 12.6-14.9)
    lq <- log(15.3); label("Intercompartmental clearance Q2 at 70 kg (L/h)") # Table 2, Q2 = 15.3 L/h/70 kg (95% CI 10.7-21.1)
    lq2 <- log(36.2); label("Intercompartmental clearance Q3 at 70 kg (L/h)") # Table 2, Q3 = 36.2 L/h/70 kg (95% CI 27.8-44.8)
    lvc <- log(7.50); label("Central volume V1 at 70 kg (L)") # Table 2, V1 = 7.50 L/70 kg (95% CI 5.3-10.0)
    lvp <- log(17.1); label("First peripheral volume V2 at 70 kg (L)") # Table 2, V2 = 17.1 L/70 kg (95% CI 12.2-25.0)
    lvp2 <- log(388); label("Second peripheral volume V3 at 70 kg (L)") # Table 2, V3 = 388 L/70 kg (95% CI 344-441)

    # Allometric scaling exponents (Hill 2014 Methods, Pharmacokinetic Analysis)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on clearances (unitless)") # Methods: exponents fixed to 0.75 for clearances
    cov_wt_vc <- fixed(1.0); label("Allometric exponent on volumes (unitless)") # Methods: exponents fixed to 1.0 for volumes

    # Inter-individual variability (log-normal; omega^2 = log(CV^2 + 1))
    # Table 2 (Model 2):
    #   CL %CV = 28.3 -> var = log(0.283^2 + 1) = 0.077043 (sd = 0.277567)
    #   Q3 %CV = 34.9 -> var = log(0.349^2 + 1) = 0.114935 (sd = 0.339021)
    #   V3 %CV = 41.1 -> var = log(0.411^2 + 1) = 0.156081 (sd = 0.395071)
    #   V1 %CV = 28.5 -> var = log(0.285^2 + 1) = 0.078095 (sd = 0.279454)
    # Correlations (Table 2):
    #   r(CL, Q3) = 0.78 -> cov = 0.78 * 0.277567 * 0.339021 = 0.073399
    #   r(CL, V3) = 0.75 -> cov = 0.75 * 0.277567 * 0.395071 = 0.082244
    #   r(Q3, V3) = 0.61 -> cov = 0.61 * 0.339021 * 0.395071 = 0.081702
    etalcl + etalq2 + etalvp2 ~ c(
      0.077043,
      0.073399, 0.114935,
      0.082244, 0.081702, 0.156081
    ) # Table 2, full block IIV for CL (28.3% CV), Q3 (34.9% CV), V3 (41.1% CV) and correlations 0.78, 0.75, 0.61
    etalvc ~ 0.078095 # Table 2, independent IIV for V1 (28.5% CV)

    # Residual unexplained variability (proportional error, Table 2)
    propSd <- 0.185; label("Proportional residual error (fraction)") # Table 2, Residual %CV = 18.5% (95% CI 16.2-20.1%)
  })

  model({
    # 1. Allometric size scaling (Hill 2014 Methods, Eq. 1-2)
    wt_cl <- (WT / 70)^cov_wt_cl
    wt_v <- (WT / 70)^cov_wt_vc

    # 2. Individual disposition parameters
    cl <- exp(lcl + etalcl) * wt_cl
    q <- exp(lq) * wt_cl
    q2 <- exp(lq2 + etalq2) * wt_cl
    vc <- exp(lvc + etalvc) * wt_v
    vp <- exp(lvp) * wt_v
    vp2 <- exp(lvp2 + etalvp2) * wt_v

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 4. Three-compartment linear IV ODE system (amounts in mg)
    d/dt(central) <- -(kel + k12 + k13) * central +
      k21 * peripheral1 +
      k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # 5. Plasma concentration in ug/L (= ng/mL; dose in mg / volume in L = mg/L = 1000 ug/L)
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
