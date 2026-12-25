FDA_2008_anastrozole_fda <- function() {
  description <- paste(
    "Two-compartment oral population PK model for anastrozole (Arimidex) in",
    "pediatric patients (28 girls <= 10 years with precocious puberty due to",
    "McCune-Albright syndrome and 36 pubertal boys 11-18 years with",
    "gynecomastia; Studies 1033IL/0046 and D5394C00001), fitted by the FDA",
    "pharmacometrics reviewer (M. Khurana, NDA 022214, 2008) as an independent",
    "re-analysis of the sponsor's dataset. Parameterized with first-order",
    "absorption, linear elimination, central volume (V/F), and additive",
    "peripheral volume (Vp/F = 267 L via VSS = V + theta_4 so Vss > V), with",
    "estimated body-weight allometric exponents on CL/F (0.298), V/F (0.64),",
    "and Q/F (1.55), exponential IIV on CL/F, V/F, and ka, and proportional",
    "residual error. Because the reviewer's NONMEM control stream (pp. 73-74)",
    "is redacted under (b)(4), the allometric reference weight is set to the",
    "standard 70 kg. See sibling sponsor model FDA_2008_anastrozole_sponsor.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research",
    "(CDER). Office of Clinical Pharmacology Review (including Pharmacometrics",
    "Review by M. Khurana, signed 2008-02-27): Arimidex (anastrozole) 1 mg oral",
    "tablets, NDA 022214 ORIG-1 (SE5 Pediatric Exclusivity), decision date",
    "2008-12-05. FDA Reviewer Final Population PK Model, Section 4.2 Table 12",
    "(p. 74; methods and diagnostic plots pp. 65-75).",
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
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Baseline body weight used for allometric power scaling (WT / 70)^exp on CL/F, V/F, and Q/F (Section 4.2, p. 73 and Table 12, p. 74). The reviewer's NONMEM control stream (pp. 73-74) is redacted under FOIA exemption (b)(4), so the exact reference weight used in fitting is not printed; 70 kg is applied as the standard reference weight and matches Study 0001 observed steady-state NCA in boys.",
      source_name        = "WT"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description        = "Female sex indicator (1 = female, 0 = male)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (male)",
      notes              = "Evaluated graphically by the FDA reviewer (Figures 5-7, pp. 66-70); after accounting for body weight on CL/F, V/F, and Q/F, no gender effect remained."
    ),
    BSA = list(
      description        = "Body surface area",
      units              = "m^2",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Evaluated graphically by the FDA reviewer (Figures 5-7, pp. 66-70); strongly correlated with body weight and showed no residual trend after weight adjustment."
    ),
    AGE = list(
      description        = "Age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Evaluated graphically by the FDA reviewer (Figures 5-7, pp. 66-70); correlated with body weight and showed no residual trend after weight adjustment."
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
    notes          = "Same sponsor-supplied pooled pediatric dataset as FDA_2008_anastrozole_sponsor (64 patients, 593 quantifiable plasma concentrations). Re-analyzed by the FDA pharmacometrics reviewer in NONMEM V1.1 using FOCE with eta-epsilon interaction and VSS = V + theta_4 parameterization (Section 4.2, pp. 65 and 73-74)."
  )

  ini({
    # Structural PK parameters -- FDA Reviewer Final Model (Table 12, p. 74)
    lcl     <- log(1.4)      ; label("Apparent oral clearance CL/F at 70 kg reference weight (L/h)")                   # Table 12 (p. 74): theta1 = 1.4 L/h (RSE 4.4%)
    lvc     <- log(50.5)     ; label("Apparent central volume V/F at 70 kg reference weight (L)")                      # Table 12 (p. 74): theta2 = 50.5 L (RSE 7.6%)
    lq      <- log(6.55)     ; label("Apparent inter-compartmental clearance Q/F at 70 kg reference weight (L/h)")     # Table 12 (p. 74): theta3 = 6.55 L/h (RSE 20.2%)
    lvp     <- log(267)      ; label("Apparent peripheral volume Vp/F = Vss/F - V/F (L)")                              # Table 12 (p. 74): theta4 = 267 L (RSE 46.1%); VSS = V + theta4 per pp. 65 and 73
    lka     <- log(2.06)     ; label("First-order absorption rate constant ka (1/h)")                                  # Table 12 (p. 74): theta5 = 2.06 1/h (RSE 27.0%)

    # Body-weight allometric exponents (Table 12, p. 74; WT_ref = 70 kg assumed due to (b)(4)-redacted control stream)
    e_wt_cl <- 0.298         ; label("Allometric body-weight exponent on CL/F (unitless)")                             # Table 12 (p. 74): theta6 = 0.298 (RSE 29.4%)
    e_wt_vc <- 0.64          ; label("Allometric body-weight exponent on V/F (unitless)")                              # Table 12 (p. 74): theta7 = 0.64 (RSE 21.6%)
    e_wt_q  <- 1.55          ; label("Allometric body-weight exponent on Q/F (unitless)")                              # Table 12 (p. 74): theta8 = 1.55 (RSE 38.6%)

    # Inter-individual variability (exponential; diagonal OMEGA)
    etalcl  ~ 0.11           # Table 12 (p. 74): eta1 variance = 0.11 (CV 33%, RSE 17.7%)
    etalvc  ~ 0.06           # Table 12 (p. 74): eta2 variance = 0.06 (CV 25%, RSE 21.8%)
    etalka  ~ 0.57           # Table 12 (p. 74): eta3 variance = 0.57 (CV 75%, RSE 28.3%; p. 73 bullet lists IIV on Q while Table 12 reports Ka)

    # Residual variability (proportional)
    propSd  <- sqrt(0.01)    ; label("Proportional residual error SD (fraction)")                                      # Table 12 (p. 74): eps variance = 0.01 (CV 10%, RSE 16.0%)
  })

  model({
    # 1. Individual PK parameters (FDA Reviewer Final Model)
    # Reference body weight 70 kg is assumed because the NONMEM control stream
    # (pp. 73-74) is redacted under FOIA (b)(4).
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 70)^e_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^e_wt_vc
    q  <- exp(lq) * (WT / 70)^e_wt_q
    vp <- exp(lvp)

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
