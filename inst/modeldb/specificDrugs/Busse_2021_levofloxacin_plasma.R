Busse_2021_levofloxacin_plasma <- function() {
  description <- "Two-compartment population PK model for intravenous levofloxacin fitted to total plasma concentrations only (Busse 2021, Supplementary Table AI), the plasma-only reference against which the microdialysis models Busse_2021_levofloxacin_integral and Busse_2021_levofloxacin_midpoint were compared. Linear clearance from the central compartment, no covariates, exponential interindividual variability on V1, V2 and CL, and a proportional residual error whose magnitude differed between the four pooled studies (7.80-9.78% CV); the per-study values are not reported, so this file carries a single proportional error at the upper end of that range."
  reference <- paste(
    "Busse D, Schaeftlein A, Solms A, Ilia L, Michelet R, Zeitlinger M,",
    "Huisinga W, Kloft C. Which Analysis Approach Is Adequate to Leverage",
    "Clinical Microdialysis Data? A Quantitative Comparison to Investigate",
    "Exposure and Response Exemplified by Levofloxacin. Pharm Res.",
    "2021;38(3):381-395. doi:10.1007/s11095-021-02994-1."
  )
  vignette <- "Busse_2021_levofloxacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "levofloxacin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Total levofloxacin amount in the central compartment V1; central / V1 is the TOTAL plasma concentration."
    ),
    peripheral1 = list(
      analyte = "levofloxacin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Peripheral compartment V2 linked to central by Q1 (Supplementary Table AI footnote)."
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Creatinine clearance by the Cockcroft-Gault formula",
      units = "mL/min",
      type = "continuous",
      notes = "Retained on clearance in both microdialysis models (Table II) but not part of the plasma-only model reported in Supplementary Table AI, which lists no covariate effects. Cohort median 82.1 mL/min (5th-95th percentile 37.3-146; Table I)."
    ),
    DIS_SEPSIS = list(
      description = "Sepsis indicator",
      units = "(binary)",
      type = "binary",
      notes = "Retained on clearance in both microdialysis models (Table II) but not part of the plasma-only model in Supplementary Table AI. 7 of 39 subjects were septic (Table I)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 4L,
    age_range = "23-89 years (5th-95th percentile; median 61)",
    weight_range = "51-120 kg (5th-95th percentile; median 75)",
    sex_female_pct = 21.9,
    disease_state = "Pooled cohort of four single-centre clinical microdialysis studies: 8 patients with soft tissue infections, 12 patients undergoing coronary bypass surgery, 5 patients undergoing elective lung surgery, 7 healthy volunteers and 7 septic patients (Table I).",
    renal_function = "Cockcroft-Gault creatinine clearance median 82.1 mL/min (5th-95th percentile 37.3-146).",
    dose_range = "Single 500 mg levofloxacin intravenous infusion over 30 min (1 h in the lung-surgery patients).",
    regions = "Not stated in the source (four single-centre clinical microdialysis studies, references 10 and 24-26 of the paper).",
    notes = "Plasma sampled up to 24 h, on average 13 samples per subject (range 3-15). Sex percentage in Table I (78.1% male) is of the 32 subjects with sex recorded (25 / 32). Fitted in NONMEM 7.4.3; estimates and RSEs in Supplementary Table AI."
  )

  ini({
    # Structural parameters (Supplementary Table AI)
    lcl <- log(6.83); label("Clearance CL (L/h)") # Table AI CL = 6.83 L/h (RSE 8.3%)
    lvc <- log(21.7); label("Central volume V1 (L)") # Table AI V1 = 21.7 L (RSE 9.5%)
    lq <- log(60.3); label("Intercompartmental flow Q1 (L/h)") # Table AI Q1 = 60.3 L/h (RSE 9.7%)
    lvp <- log(64.3); label("Peripheral volume V2 (L)") # Table AI V2 = 64.3 L (RSE 7.3%)

    # Interindividual variability (Table AI, %CV), exponential model
    # (Supplementary Eq. S1); omega^2 = log(1 + CV^2).
    etalvc ~ log(1 + 0.518^2) # Table AI IIV on V1 = 51.8% CV
    etalvp ~ log(1 + 0.423^2) # Table AI IIV on V2 = 42.3% CV
    etalcl ~ log(1 + 0.493^2) # Table AI IIV on CL = 49.3% CV

    # Residual error: Table AI 'all measurements' 7.80-9.78% CV, with a
    # study-specific proportional change relative to the healthy-volunteer
    # study (Table AI footnote). The per-study values are not reported; the
    # upper end of the range is used for every subject.
    propSd <- 0.0978; label("Proportional residual error, total plasma Cc (fraction)") # Table AI residual 'all measurements' = 7.80-9.78% CV (upper end)
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
