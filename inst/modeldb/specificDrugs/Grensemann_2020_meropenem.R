Grensemann_2020_meropenem <- function() {
  description <- "Two-compartment IV population PK model for meropenem in 19 critically ill adults on continuous veno-venous hemodialysis (CVVHD), 8 with acute-on-chronic liver failure (ACLF) and 11 without liver failure (Grensemann 2020). Linear elimination from the central compartment; the peripheral volume is estimated separately for ACLF (35.5 L) and no-liver-failure (18.5 L) patients, encoded as a DIS_ACLF effect on V2. Central volume fixed at 8.31 L from the literature."
  reference <- "Grensemann J, Busse D, Konig C, Roedl K, Jager W, Jarczak D, Iwersen-Bergmann S, Manthey C, Kluge S, Kloft C, Fuhrmann V. Acute-on-chronic liver failure alters meropenem pharmacokinetics in critically ill patients with continuous hemodialysis: an observational study. Ann Intensive Care. 2020;10:48. doi:10.1186/s13613-020-00666-8"
  vignette <- "Grensemann_2020_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "meropenem", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "meropenem", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    DIS_ACLF = list(
      description = "Acute-on-chronic liver failure (CLIF Consortium definition)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (critically ill CVVHD patient without liver failure, 'NLF')",
      notes = paste(
        "Grensemann 2020 Methods, 'Study design' and 'Liver cirrhosis and ACLF': patients were grouped as ACLF",
        "(Chronic Liver Failure Consortium definition, on a background of liver cirrhosis) versus 'no liver",
        "failure' (NLF). ACLF cohort (n = 8): median MELD 34 (IQR 27-37), CLIF-SOFA 15 (14-15), CLIF-lactate 59",
        "(57-64), ascites in 75%, bilirubin 7.4 mg/dL (4.3-18.7), prothrombin time 50% (29-61). NLF cohort",
        "(n = 11): septic ICU patients on CVVHD without cirrhosis, bilirubin 2.1 mg/dL (0.4-8.3). Results:",
        "'Separate estimation of V2 yielded a V2 of 18.5 L for NLF patients and 35.5 L for ACLF patients",
        "(p = 0.05, likelihood-ratio testing)'. The same ACLF-vs-NLF contrast on clearance was not significant",
        "(ACLF 5.20 vs NLF 5.11 L/h, p = 0.90) and the final model carries a single CL."
      ),
      source_name = "ACLF / NLF group"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 19L,
    n_studies = 1L,
    age_range = "ACLF median 59 years (IQR 46-68); NLF median 61 years (IQR 55-75)",
    weight_range = "ACLF median 78 kg (IQR 60-81); NLF median 77 kg (IQR 55-86)",
    sex_female_pct = 26.3,
    race_ethnicity = "Not reported (single-center German ICU cohort)",
    disease_state = paste(
      "Critically ill adults with renal failure on continuous veno-venous hemodialysis (CVVHD) receiving",
      "meropenem for infection. 8 patients had acute-on-chronic liver failure (ACLF) with liver cirrhosis",
      "(admitted for variceal hemorrhage, pneumonia, spontaneous bacterial peritonitis, urosepsis or",
      "hepatorenal syndrome); 11 had sepsis without liver failure (NLF). Median APACHE II 30 (ACLF) and 32",
      "(NLF); median SOFA 16 and 14. ICU mortality 88% (ACLF) and 73% (NLF)."
    ),
    dose_range = "Meropenem 1 g every 8 h as a 30-minute IV infusion.",
    regions = "Germany (University Medical Center Hamburg-Eppendorf).",
    renal_function = paste(
      "All patients on CVVHD (Multifiltrate, Ultraflux AV1000S 1.8 m2 filter, regional citrate",
      "anticoagulation, target dialysate dose 30 mL/kg/h). Median blood flow 100 (Table 1 prints the unit as",
      "'mL*h-1', presumably mL/min), dialysate 2000 mL/h, ultrafiltrate 25 (ACLF) and 150 (NLF) mL/h. CVVHD",
      "meropenem clearance 4.99 L/h (IQR 4.32-5.75)."
    ),
    n_concentrations = 180L,
    notes = paste(
      "Demographics from Grensemann 2020 Table 1 (medians and quartiles). Prefilter serum samples at 0, 1,",
      "2, 4, 6 and 8 h after the start of the first monitored infusion, and before and 30 min after the end",
      "of infusion at 24 h and 48 h. HPLC-DAD, LLOQ 1 mg/L. NONMEM 7.4."
    )
  )

  ini({
    # Structural parameters: Grensemann 2020 Table 2 (final covariate
    # two-compartment model).
    lcl <- log(5.06)
    label("Clearance, common to ACLF and NLF (L/h)") # Table 2: CL 5.06 L/h (RSE 6.70%)
    lvc <- fixed(log(8.31))
    label("Central volume of distribution V1 (L)") # Table 2: V1 8.31 L, footnote a 'Value fixed'; Methods fixes it at 8.31 L from ref 18
    lvp <- log(18.5)
    label("Peripheral volume of distribution V2, no-liver-failure reference (L)") # Table 2: V2 NLF 18.5 L (RSE 33.2%)
    lq <- log(7.23)
    label("Intercompartmental clearance Q (L/h)") # Table 2: Q 7.23 L/h (RSE 9.80%)

    # The paper estimated V2 separately per group; the ACLF value is
    # expressed as a log-ratio shift on the NLF reference:
    # log(35.5 / 18.5) = 0.651762.
    cov_dis_aclf_vp <- log(35.5 / 18.5)
    label("Log-ratio of V2 in ACLF vs NLF patients (unitless)") # Table 2: V2 ACLF 35.5 L (RSE 33.3%) vs NLF 18.5 L, p = 0.05

    # IIV: Methods describe 'the coefficient of variation of the exponential
    # model'; converted with omega^2 = log(CV^2 + 1). IIV on V2 was
    # dropped from the final model (Results). No correlation reported.
    etalcl ~ 0.085080 # Table 2: CL CV 29.8% (RSE 16.8%) -> log(1 + 0.298^2)
    etalq ~ 0.073414 # Table 2: Q CV 27.6% (RSE 28.8%) -> log(1 + 0.276^2)

    # Residual error
    propSd <- 0.22
    label("Proportional residual error (fraction)") # Table 2: sigma proportional CV 22.0% (RSE 8.40%)
  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    vp <- exp(lvp + cov_dis_aclf_vp * DIS_ACLF)
    q <- exp(lq + etalq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, vc in L -> mg/L (serum, HPLC-DAD).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
