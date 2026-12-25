FDA_2008_anastrozole_sponsor <- function() {
  description <- paste(
    "Two-compartment oral population PK model for anastrozole (Arimidex) in",
    "pediatric patients (28 girls <= 10 years with precocious puberty due to",
    "McCune-Albright syndrome and 36 pubertal boys 11-18 years with",
    "gynecomastia; Studies 1033IL/0046 and D5394C00001), fitted by the sponsor",
    "(AstraZeneca, Model COVMOD207) and reviewed in FDA NDA 022214 (2008).",
    "Parameterized with first-order absorption, linear elimination, apparent",
    "central volume (V/F) and constant steady-state volume of distribution",
    "(Vss/F = 194 L, NONMEM ADVAN4 TRANS3; peripheral volume Vp/F = Vss/F - V/F).",
    "Includes a fractional sex effect on CL/F (SEXF = 1 for girls), a linear",
    "BSA effect centered at 1.58 m^2 on V/F, exponential IIV on CL/F and V/F,",
    "and proportional residual error. The FDA pharmacometrics reviewer noted",
    "that the sponsor's sex/BSA effects were confounded by distinct body-weight",
    "distributions between cohorts and fit an alternative weight-allometric",
    "model; see sibling model FDA_2008_anastrozole_fda.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research",
    "(CDER). Office of Clinical Pharmacology Review (including Pharmacometrics",
    "Review, signed 2008-02-27): Arimidex (anastrozole) 1 mg oral tablets,",
    "NDA 022214 ORIG-1 (SE5 Pediatric Exclusivity), decision date 2008-12-05.",
    "Sponsor (AstraZeneca) Final Population PK Model (Model COVMOD207), Section",
    "4.2 Table 6 (p. 62) and Study 0046 Summary Table 4 (p. 87).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/022214s000_Anastrozole%20(Arimidex)_Clinpharm_BPCA.pdf",
    sep = " "
  )
  vignette <- "FDA_2008_anastrozole"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot       = list(analyte = "anastrozole", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "anastrozole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "anastrozole", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    SEXF = list(
      description        = "Female sex indicator (1 = girl with McCune-Albright syndrome, 0 = boy with pubertal gynecomastia)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (male)",
      notes              = "Matches source SEX coding verbatim without inversion (Table 6 footnote, p. 62: 'The covariate SEX was assigned the value of 1 for girls and 0 for boys'). Enters CL/F multiplicatively as theta(1) * (1 + theta(7) * SEXF), giving typical CL/F = 1.83 L/h in boys and 0.977 L/h in girls (Table 7, p. 63).",
      source_name        = "SEX"
    ),
    BSA = list(
      description        = "Body surface area",
      units              = "m^2",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Baseline body surface area centered at the pooled population median 1.58 m^2 (range 0.680-2.50 m^2, IQR 0.980-1.98 m^2; Table 8, p. 64). Enters V/F linearly as theta(2) + theta(6) * (BSA - 1.58), yielding typical V/F from 11.8 L (BSA 0.680 m^2) to 107 L (BSA 2.50 m^2).",
      source_name        = "BSA"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description        = "Age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened in sponsor covariate analysis (Section 4.2 Methods, pp. 54-57); not retained after backward elimination (p < 0.005)."
    ),
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened in sponsor covariate analysis (Section 4.2 Methods, pp. 54-57); not retained in Sponsor Model COVMOD207, though subsequently adopted as the sole allometric covariate in FDA_2008_anastrozole_fda."
    ),
    BMI = list(
      description        = "Body mass index",
      units              = "kg/m^2",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened in sponsor covariate analysis (Section 4.2 Methods, p. 55); not retained in final model."
    ),
    LBM = list(
      description        = "Lean body mass",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened in sponsor covariate analysis (Section 4.2 Methods, pp. 55-57); not retained in final model."
    ),
    RACE = list(
      description        = "Race category",
      units              = "(categorical)",
      type               = "categorical",
      reference_category = NULL,
      notes              = "Screened in sponsor covariate analysis (Caucasian, Black, Oriental, Other; Section 4.2 Methods, pp. 55-57 and Figure 3, p. 60); not retained in final model."
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 64L,
    n_studies      = 2L,
    n_observations = 593L,
    age_range      = "3-18 years (28 girls <= 10 years: 19 aged 3-6 y, 9 aged 7-10 y; 36 boys 11-18 years)",
    bsa_range      = "0.680-2.50 m^2 (25th-75th percentile 0.980-1.98 m^2; median 1.58 m^2; Table 8, p. 64)",
    weight_range   = "approximately 15-125 kg pooled (girls ~15-55 kg, boys ~45-125 kg from Figure 6, p. 68; no numeric weight table printed)",
    sex_female_pct = 43.75,
    disease_state  = "Precocious puberty in girls with McCune-Albright syndrome (Study 1033IL/0046, n = 28) and pubertal gynecomastia in boys (Study D5394C00001, n = 36)",
    dose_range     = "Anastrozole 1 mg oral tablet once daily (up to 12 months in Study 0046; 6 months in Study 0001 with dense steady-state sampling at Day >= 14)",
    regions        = "Multinational (Study 1033IL/0046: 14 centers in 7 countries; Study D5394C00001: 2 centers in USA)",
    notes          = "Pooled pediatric dataset of 615 available plasma concentrations (111 sparse samples from 28 girls in Study 0046; 504 dense steady-state samples from 36 boys in Study 0001). Twenty-one records were removed prior to analysis (19 BLQ, 2 non-reported) and 1 PK outlier (|WRES| = 9.76) was excluded during modeling, leaving 593 quantifiable observations (Section 4.2, pp. 54 and 61). Fitted by AstraZeneca in NONMEM V1.1 using FOCE without eta-epsilon interaction."
  )

  ini({
    # Structural PK parameters -- Sponsor Final Model COVMOD207 (NONMEM ADVAN4 TRANS3)
    lcl       <- log(1.83)       ; label("Apparent oral clearance CL/F in boys (L/h)")                                 # Table 6 (p. 62) & Table 4 (p. 87): theta(1) = 1.83 L/h (SE 0.163, RSE 8.91%)
    lvc       <- log(58.9)       ; label("Apparent central volume V/F at median BSA 1.58 m^2 (L)")                     # Table 6 (p. 62) & Table 4 (p. 87): theta(2) = 58.9 L (SE 3.20, RSE 5.43%)
    lq        <- log(2.72)       ; label("Apparent inter-compartmental clearance Q/F (L/h)")                           # Table 6 (p. 62) & Table 4 (p. 87): theta(3) = 2.72 L/h (SE 0.321, RSE 11.8%)
    lvss      <- log(194)        ; label("Apparent steady-state volume of distribution Vss/F (L)")                     # Table 6 (p. 62) & Table 4 (p. 87): theta(4) = 194 L (SE 25.8, RSE 13.3%)
    lka       <- log(2.80)       ; label("First-order absorption rate constant ka (1/h)")                              # Table 6 (p. 62) & Table 4 (p. 87): theta(5) = 2.80 1/h (SE 0.334, RSE 11.9%)

    # Covariate effects
    e_sexf_cl <- -0.466          ; label("Fractional change in CL/F for girls relative to boys (unitless)")            # Table 6 (p. 62) & Table 4 (p. 87): theta(7) = -0.466 (SE 0.0654, RSE 14.0%)
    e_bsa_vc  <- 52.3            ; label("Linear slope of BSA centered at 1.58 m^2 on V/F (L/m^2)")                    # Table 6 (p. 62) & Table 4 (p. 87): theta(6) = 52.3 L/m^2 (SE 4.22, RSE 8.07%)

    # Inter-individual variability (exponential; diagonal OMEGA)
    etalcl    ~ 0.143            # Table 6 (p. 62) & Table 4 (p. 87): eta(1) variance = 0.143 (CV 37.8%, SE 0.0336, RSE 23.5%)
    etalvc    ~ 0.0838           # Table 6 (p. 62) & Table 4 (p. 87): eta(2) variance = 0.0838 (CV 28.9%, SE 0.0232, RSE 27.7%)

    # Residual variability (proportional / CCV)
    propSd    <- sqrt(0.0187)    ; label("Proportional residual error SD (fraction)")                                  # Table 6 (p. 62) & Table 4 (p. 87): eps(1) variance = 0.0187 (CV 13.7%, SE 0.00295, RSE 15.8%)
  })

  model({
    # 1. Individual PK parameters (Sponsor Final Model COVMOD207)
    # CL/F = theta(1) * (1 + theta(7) * SEXF) * exp(eta_CL)
    # V/F  = (theta(2) + theta(6) * (BSA - 1.58)) * exp(eta_V)
    cl  <- exp(lcl + etalcl) * (1 + e_sexf_cl * SEXF)
    vc  <- (exp(lvc) + e_bsa_vc * (BSA - 1.58)) * exp(etalvc)
    q   <- exp(lq)
    vss <- exp(lvss)
    ka  <- exp(lka)

    # Peripheral volume from ADVAN4 TRANS3 relation Vss = Vc + Vp.
    # A 1 L lower bound guards against extreme tail draws where vc >= vss
    # in stochastic simulations (the FDA reviewer noted this exact boundary
    # risk on p. 65); exact vp = vss - vc holds across the observed BSA range.
    vp  <- max(vss - vc, 1)

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment oral ODE system (amounts in mg, time in h)
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 4. Observation and residual error
    # Dose in mg and vc in L give mg/L = ug/mL; multiply by 1000 for ng/mL.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
