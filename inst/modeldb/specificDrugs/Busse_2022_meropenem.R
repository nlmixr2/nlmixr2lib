Busse_2022_meropenem <- function() {
  description <- "Serial (catenary) three-compartment population PK model for intravenous meropenem in obese (bariatric surgery, BMI >= 35 kg/m^2) and nonobese surgical adults, fitted jointly to plasma, subcutaneous adipose-tissue microdialysate and retrodialysate data (Busse 2022). Clearance is split into a renally filtered part proportional to Cockcroft-Gault creatinine clearance on adjusted body weight and a non-filtered part scaled allometrically by adjusted body weight and linearly by time-varying mean arterial pressure; all volumes and intercompartmental flows scale allometrically with adjusted body weight (exponents 1 and 0.75, fixed). The deep compartment is attached to the shallow peripheral compartment, not to the central one. The interstitial-fluid concentration is a tissue factor times the shallow-peripheral concentration, Cisf = TF * C2, with TF 19% larger after than during anaesthesia; microdialysate concentrations are Cisf times a logit-normally distributed catheter relative recovery RR (obese vs nonobese typical values, inter-individual, inter-catheter and intra-catheter variability), and retrodialysis observes 1 - RR. Plasma protein binding (~2%) is neglected, so Cc is both total and unbound."
  reference <- "Busse D, Simon P, Schmitt L, Petroff D, Dorn C, Dietrich A, Zeitlinger M, Huisinga W, Michelet R, Wrigge H, Kloft C. Comparative Plasma and Interstitial Tissue Fluid Pharmacokinetics of Meropenem Demonstrate the Need for Increasing Dose and Infusion Duration in Obese and Non-obese Patients. Clin Pharmacokinet. 2022;61(5):655-672. doi:10.1007/s40262-021-01070-6. PMCID PMC9095536. Parameter estimates from Table 2; model structure from Figure 2, the Results equation for V, Q and CL, and the Table 2 footnotes; model-development steps from Supplementary Table S2."
  vignette <- "Busse_2022_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "meropenem",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Meropenem amount in the central compartment V1. Plasma protein binding is about 2%, so the authors treated plasma meropenem as unbound (Methods, 'Target-Site Penetration'); central / V1 is both the total and the unbound plasma concentration Cc."
    ),
    peripheral1 = list(
      analyte = "meropenem",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Meropenem amount in the shallow peripheral compartment V2 (CMT2 of Figure 2). The microdialysis observations are attributed to this compartment through a tissue factor: Cisf = TF * peripheral1 / V2 (Results, 'Population Pharmacokinetic Model'; Figure 2)."
    ),
    peripheral2 = list(
      analyte = "meropenem",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Meropenem amount in the deep peripheral compartment V3 (CMT3 of Figure 2). Serial model: it exchanges only with peripheral1 through Q2, not with the central compartment (Table 2 footnote: 'Q1/Q2 intercompartmental flow of meropenem from CMT1/CMT2 to CMT2/CMT3')."
    )
  )

  covariateData <- list(
    ABW = list(
      description = "Adjusted body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Computed by the Erstad equation for men and women (Busse 2022 Methods cite Erstad 2004). Reference 70.5 kg, the median of all 30 patients (Table 1; Table 2 footnote d). Enters V1, V2 and V3 with exponent 1 and the non-filtered clearance CLnonfilt, Q1 and Q2 with exponent 0.75 (theory-based, fixed). Cohort range 51.4-128 kg (nonobese median 60.3, obese median 81.6).",
      source_name = "ABW"
    ),
    CRCL = list(
      description = "Creatinine clearance by Cockcroft-Gault using adjusted body weight (raw mL/min, NOT BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Busse 2022 CLCRCG_ABW: Cockcroft-Gault creatinine clearance with adjusted body weight as the weight term, in mL/min (not normalised to 1.73 m^2). Reference 87.9 mL/min, the median of all 30 patients (Table 1; Table 2 footnote c). Enters the renally filtered clearance CLRfilt linearly through the origin, CLRfilt = 5.48 * CRCL / 87.9. Cohort range 51.3-188 mL/min. Selected over Cockcroft-Gault on ideal, lean and total body weight and over BSA-de-indexed MDRD and CKD-EPI eGFR (Supplementary Table S2).",
      source_name = "CLCRCG_ABW"
    ),
    MEAN_ARTERIAL_PRESSURE = list(
      description = "Mean arterial blood pressure, time-varying",
      units = "mmHg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying (Table 1 footnote a): intra-anaesthetic per-patient median 72.7 mmHg (range 50.0-105) and post-anaesthetic median 85.0 mmHg (48.3-130). Enters the non-filtered clearance linearly, CLnonfilt * (1 + 0.00618 * (MEAN_ARTERIAL_PRESSURE - 75)), 75 mmHg being the reference printed in Table 2 footnote e. Set MEAN_ARTERIAL_PRESSURE = 75 to reproduce the paper's simulations, which do not state a MAP value.",
      source_name = "MAP"
    ),
    INTRA_ANESTHESIA = list(
      description = "Under-anaesthesia period indicator (1 = record falls between induction and the end of general anaesthesia, 0 = after anaesthesia)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Time-varying. Busse 2022 dosed meropenem after induction of anaesthesia, 30-60 min before incision, and sampled for 8 h; anaesthesia lasted a median 4.22 h (range 2.38-8.63, Table 1), so each patient contributes intra- and post-anaesthetic records. The tissue factor is 19.0% larger after anaesthesia than during it: TF * (1 + 0.19 * (1 - INTRA_ANESTHESIA)) (Table 2 row ANAE_TF and footnote f; Results). The paper's simulations, which exclude the anaesthesia effect, correspond to INTRA_ANESTHESIA = 1 (TF = 37.2%): the reported steady-state plasma:ISF ratio 2.68 equals 1 / 0.372.",
      source_name = "ANAE"
    ),
    DIS_OBESE = list(
      description = "Obese study-cohort indicator (1 = obese bariatric-surgery cohort, 0 = nonobese cohort)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "15 obese patients (BMI >= 35 kg/m^2, observed 38.1-81.5) scheduled for bariatric surgery and 15 age- and sex-matched nonobese patients (BMI 18.5-30, observed 20.5-27.1) undergoing elective abdominal surgery. The indicator acts only on the microdialysis relative recovery (RR 31.0% obese vs 55.3% nonobese, Table 2); no drug parameter differs by obesity once ABW and CLCRCG_ABW are in the model (Results), so plasma and ISF exposure do not depend on it.",
      source_name = "OBE"
    ),
    MD_CATHETER = list(
      description = "Microdialysis catheter identifier within a patient (1 or 2)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Two microdialysis catheters per patient, one in the subcutaneous adipose tissue of each upper arm (Methods). Consumed by the ini() nesting syntax 'etaiov_logitrr_md ~ ... | MD_CATHETER', which gives each catheter its own relative-recovery random effect (the paper's intercatheter variability, logit-scale variance 0.157). No effect on Cc or Cisf. rxode2 draws the catheter effect per subject and catheter only when at least one subject has two or more MD_CATHETER levels; if the whole event table has a single level, rxSolve() fails, so add an evid = 2 record giving one subject a second level.",
      source_name = "catheter"
    ),
    MD_SAMPLE = list(
      description = "Microdialysis sample identifier within a patient (unique integer per dialysate/retrodialysate sample across catheters)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Consumed by the ini() nesting syntax 'etaiov_logitrr_md_sample ~ ... | MD_SAMPLE', which gives each dialysate or retrodialysate sample its own within-catheter relative-recovery random effect (the paper's intracatheter variability, logit-scale variance 0.515). Use distinct integers across both catheters of a patient (e.g. 1..12 on catheter 1, 13..24 on catheter 2) so sample draws nest within catheter rather than crossing across catheters. Plasma-only records may carry 1. No effect on Cc or Cisf. As with MD_CATHETER, at least one subject must carry two or more MD_SAMPLE levels for rxSolve() to draw per subject and sample.",
      source_name = "sample"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30,
    n_studies = 1,
    age_range = "30-65 years (median 51.5)",
    weight_range = "52.0-230 kg total body weight (median 101; nonobese median 65.0, obese median 121); adjusted body weight 51.4-128 kg",
    sex_female_pct = 86.7,
    race_ethnicity = "Not reported (single-centre German cohort)",
    disease_state = "Adults undergoing abdominal surgery under general anaesthesia: 15 obese patients (2 class II, 13 class III; BMI 38.1-81.5 kg/m^2) scheduled for bariatric surgery and 15 age- and sex-matched nonobese patients (BMI 20.5-27.1 kg/m^2) undergoing elective abdominal surgery, mainly gynaecological tumour resection. Liver cirrhosis excluded.",
    renal_function = "Cockcroft-Gault creatinine clearance on adjusted body weight median 87.9 mL/min (range 51.3-188); nonobese median 76.0, obese median 99.4. Serum creatinine median 63.0 umol/L (40.6-127).",
    dose_range = "Single 1000 mg meropenem dose as a 30-minute intravenous infusion after induction of anaesthesia (60-30 min before incision).",
    regions = "Germany (Leipzig University; EudraCT 2012-004383-22)",
    notes = "Plasma sampled pre-dose and at 0.5, 1, 2, 3, 4, 5, 6 and 8 h; microdialysate collected over 0-0.5, 0.5-1, 1-1.5, 1.5-2, 2-3, 3-4, 4-5, 5-6, 6-7 and 7-8 h from two catheters (both upper arms) with retrodialysis calibration. 915 of 932 planned samples (239 plasma, 585 microdialysate, 91 retrodialysate). Anaesthesia duration median 4.22 h (2.38-8.63). Fitted in NONMEM 7.4.3 (FOCE-I); precision from a 1000-sample nonparametric bootstrap (Table 2)."
  )

  ini({
    # Clearance split (Table 2; Results equation). Typical values at
    # CLCRCG_ABW = 87.9 mL/min, ABW = 70.5 kg and MEAN_ARTERIAL_PRESSURE = 75 mmHg.
    lcl_renal <- log(5.48); label("Renally filtered clearance CLRfilt at CRCL 87.9 mL/min (L/h)") # Table 2 'CLRfilt scaled via CLCRCG_ABW' = 5.48 L/h (RSE 29.0%)
    lcl_nonrenal <- log(4.99); label("Non-filtered clearance CLnonfilt at ABW 70.5 kg and MAP 75 mmHg (L/h)") # Table 2 'CLnonfilt scaled via ABW' = 4.99 L/h (RSE 32.5%)
    cov_mean_arterial_pressure_cl_nonrenal <- 0.00618; label("Linear mean arterial pressure effect on CLnonfilt, fractional change per mmHg from 75 mmHg (1/mmHg)") # Table 2 'MAP_CLnonfilt' = 0.618% per mmHg (RSE 37.1%), footnote e

    # Distribution (Table 2; serial model of Figure 2). Values at ABW 70.5 kg.
    lvc <- log(7.24); label("Central volume V1 at ABW 70.5 kg (L)") # Table 2 'V1 scaled via ABW' = 7.24 L (RSE 10.7%)
    lq <- log(31.3); label("Intercompartmental flow Q1, central to shallow peripheral, at ABW 70.5 kg (L/h)") # Table 2 'Q1 scaled via ABW' = 31.3 L/h (RSE 10.2%)
    lvp <- log(9.39); label("Shallow peripheral volume V2 at ABW 70.5 kg (L)") # Table 2 'V2 scaled via ABW' = 9.39 L (RSE 8.00%)
    lq2 <- log(3.06); label("Intercompartmental flow Q2, shallow to deep peripheral, at ABW 70.5 kg (L/h)") # Table 2 'Q2 scaled via ABW' = 3.06 L/h (RSE 34.3%)
    lvp2 <- log(2.14); label("Deep peripheral volume V3 at ABW 70.5 kg (L)") # Table 2 'V3 scaled via ABW' = 2.14 L (RSE 19.2%)

    # Allometric exponents on ABW, theory-based and fixed (Table 2 footnote d)
    cov_abw_vc_vp_vp2 <- fixed(1); label("Allometric exponent of (ABW/70.5) on V1, V2 and V3 (unitless)") # Table 2 footnote d: exponent 1 for volumes, fixed
    cov_abw_cl_q_q2 <- fixed(0.75); label("Allometric exponent of (ABW/70.5) on CLnonfilt, Q1 and Q2 (unitless)") # Table 2 footnote d: exponent 0.75 for flows, fixed

    # Interstitial-fluid tissue factor and its anaesthesia dependence
    lratio_isf_peripheral1 <- log(0.372); label("Tissue factor TF during anaesthesia, ISF / shallow-peripheral concentration (fraction)") # Table 2 'TF' = 37.2% (RSE 11.4%)
    cov_intra_anesthesia_ratio_isf_peripheral1 <- 0.19; label("Fractional increase of TF after anaesthesia (fraction)") # Table 2 'ANAE_TF' = 19.0% (RSE 20.4%), footnote f 'Change of TF after anesthesia'

    # Microdialysis relative recovery, logit scale (Methods: logit-normal
    # variability; Supplementary Table S2 last row)
    logitrr_md <- logit(0.553); label("Logit of the catheter relative recovery RR, nonobese patients, logit of fraction (unitless)") # Table 2 'RRNOBE' = 55.3% (RSE 9.90%)
    logitrr_md_obese <- logit(0.310); label("Logit of the catheter relative recovery RR, obese patients, logit of fraction (unitless)") # Table 2 'RROBE' = 31.0% (RSE 10.1%)

    # Inter-individual variability. Table 2 reports %CV for the log-normal
    # PK parameters, converted with omega^2 = log(CV^2 + 1); the RR
    # inter-individual term is reported directly as a logit-scale variance.
    # Correlations V2-Q1 0.630, Q1-TF 0.281 and TF-RR -0.764 (Table 2);
    # the other pairs of the block carry no reported correlation and are 0.
    etalcl ~ 0.0423543 # Table 2 IIV CL = 20.8 percent CV
    etalvc ~ 0.110003 # Table 2 IIV V1 = 34.1 percent CV
    etalq + etalvp + etalratio_isf_peripheral1 + etalogitrr_md ~ c(
      0.170385,
      0.0816794, 0.0986537,
      0.0510176, 0, 0.193463,
      0, 0, -0.209319, 0.388
    ) # Table 2: IIV Q1 43.1, V2 32.2, TF 46.2 percent CV; sigma2 Interindividual RR 0.388; r(V2,Q1) 0.630, r(Q1,TF) 0.281, r(TF,RR) -0.764

    # Intercatheter variability on logit(RR), one random effect per catheter
    etaiov_logitrr_md ~ 0.157 | MD_CATHETER # Table 2 'sigma2 Intercatheter RR' = 0.157 (logit scale)

    # Intracatheter variability on logit(RR), one random effect per sample
    etaiov_logitrr_md_sample ~ 0.515 | MD_SAMPLE # Table 2 'sigma2 Intracatheter RR' = 0.515 (logit scale)

    # Residual error (Table 2)
    addSd <- 0.0600; label("Additive residual error, plasma Cc (mg/L)") # Table 2 'sigma additive, plasma' = 0.0600 mg/L (RSE 28.2%)
    propSd <- 0.0843; label("Proportional residual error, plasma Cc (fraction)") # Table 2 'sigma proportional, plasma' = 8.43% CV (RSE 12.3%)
    propSd_Cmd <- 0.183; label("Proportional residual error, microdialysate Cmd (fraction)") # Table 2 'sigma proportional, microdialysis' = 18.3% CV (RSE 9.70%)
    propSd_Crd_ratio <- fixed(0.023); label("Proportional residual error, retrodialysis ratio Crd_ratio (fraction)") # Table 2 'sigma proportional, retrodialysis' = 2.3% CV FIX (interassay variability, footnote g)
  })

  model({
    # Allometric size factors on adjusted body weight (Results equation)
    abw_v <- (ABW / 70.5)^cov_abw_vc_vp_vp2
    abw_q <- (ABW / 70.5)^cov_abw_cl_q_q2

    # Clearance: renally filtered part linear in CLCRCG_ABW plus a
    # non-filtered part scaled by ABW and mean arterial pressure
    cl_renal <- exp(lcl_renal) * (CRCL / 87.9)
    cl_nonrenal <- exp(lcl_nonrenal) * abw_q *
      (1 + cov_mean_arterial_pressure_cl_nonrenal * (MEAN_ARTERIAL_PRESSURE - 75))
    cl <- (cl_renal + cl_nonrenal) * exp(etalcl)

    vc <- exp(lvc + etalvc) * abw_v
    q <- exp(lq + etalq) * abw_q
    vp <- exp(lvp + etalvp) * abw_v
    q2 <- exp(lq2) * abw_q
    vp2 <- exp(lvp2) * abw_v

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k23 <- q2 / vp
    k32 <- q2 / vp2

    # Serial three-compartment disposition: central <-> peripheral1 <-> peripheral2
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1 - k23 * peripheral1 + k32 * peripheral2
    d/dt(peripheral2) <- k23 * peripheral1 - k32 * peripheral2

    # Plasma (protein binding ~2% neglected: total = unbound)
    Cc <- central / vc

    # Subcutaneous adipose interstitial fluid: Cisf = TF * C2, TF 19% larger
    # after anaesthesia than during it
    tf_isf <- exp(lratio_isf_peripheral1 + etalratio_isf_peripheral1) *
      (1 + cov_intra_anesthesia_ratio_isf_peripheral1 * (1 - INTRA_ANESTHESIA))
    Cisf <- tf_isf * peripheral1 / vp

    # Catheter relative recovery, logit-normal: obese / nonobese typical value,
    # inter-individual, intercatheter and intracatheter (per-sample) random effects
    rr_md <- expit((1 - DIS_OBESE) * logitrr_md + DIS_OBESE * logitrr_md_obese +
      etalogitrr_md + etaiov_logitrr_md + etaiov_logitrr_md_sample)

    # Microdialysate concentration. The paper used the integrated dialysate
    # approach (RR times the mean Cisf over the collection interval); here
    # Cisf is evaluated at the observation time, so place each microdialysate
    # record at its collection-interval midpoint.
    Cmd <- rr_md * Cisf

    # Retrodialysis: C_RD / C_RP = 1 - RR
    Crd_ratio <- 1 - rr_md

    Cc ~ add(addSd) + prop(propSd)
    Cmd ~ prop(propSd_Cmd)
    Crd_ratio ~ prop(propSd_Crd_ratio)
  })
}
