Ruijs_2022_levetiracetam <- function() {
  description <- paste(
    "Concentration-effect model for levetiracetam on single-pulse",
    "transcranial magnetic stimulation (TMS) motor-evoked potential (MEP)",
    "peak-to-peak amplitude recorded from the dominant abductor digiti",
    "minimi in healthy male volunteers after a single 2000 mg oral dose",
    "(Ruijs 2022). PD-only: the time-varying serum levetiracetam",
    "concentration is an input column (CP_LEVETIRACETAM_MGL, mg/L), as in",
    "the paper, where each measured concentration was linked to the",
    "nearest MEP measurement. MEP amplitude is a baseline with log-normal",
    "between-subject and between-occasion variability (two occasions:",
    "placebo and levetiracetam periods), reduced proportionally by an",
    "Emax function of concentration (Emax -43.35%, EC50 6.069 mg/L), with",
    "proportional residual error. The paper found no concentration-effect",
    "relationship for valproic acid or lorazepam.",
    sep = " "
  )
  reference <- paste(
    "Ruijs TQ, Heuberger JAAC, de Goede AA, Ziagkos D, Otto ME, Doll RJ,",
    "van Putten MJAM, Groeneveld GJ. Transcranial magnetic stimulation as",
    "biomarker of excitability in drug development: A randomized,",
    "double-blind, placebo-controlled, cross-over study. Br J Clin",
    "Pharmacol. 2022;88(6):2926-2937. doi:10.1111/bcp.15232.",
    "PMID: 35028950. PMCID: PMC9303426.",
    sep = " "
  )
  vignette <- "Ruijs_2022_levetiracetam"
  units <- list(
    time = "h",
    dosing = "(none; levetiracetam exposure enters as the CP_LEVETIRACETAM_MGL concentration column, not as dosing events)",
    concentration = "(MEP amplitude mep_abductor_digiti_minimi in uV; the drug input CP_LEVETIRACETAM_MGL is in mg/L)"
  )

  covariateData <- list(
    CP_LEVETIRACETAM_MGL = list(
      description = "Serum levetiracetam concentration",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying input supplied on every record; 0 on placebo. In the",
        "source analysis it was the measured serum concentration (validated",
        "HPLC-DAD assay, LLOQ 2.5 ug/mL) linked to the closest MEP",
        "measurement in time (Ruijs 2022 Methods 'PKPD analysis'). No",
        "levetiracetam PK model was fitted; Table S1 lists the mean serum",
        "concentrations after 2000 mg at 0.5, 1.37, 2.25, 3.5, 6.87 and",
        "23.87 h.",
        sep = " "
      ),
      source_name = "levetiracetam serum concentration"
    ),
    OCC = list(
      description = "Occasion (treatment period) index for the between-occasion variability on baseline MEP amplitude",
      units = "(count)",
      type = "count",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting syntax 'etaiov_le0 ~ ... | OCC',",
        "not by a model() expression. The PKPD data set carried two",
        "occasions per subject, the placebo and the levetiracetam period",
        "of the 4-way cross-over (Figure S6 legend 'Occasion'), so OCC = 1",
        "(placebo) and OCC = 2 (levetiracetam). rxode2 draws the occasion",
        "effect only when at least one subject has two or more OCC levels.",
        sep = " "
      ),
      source_name = "Occasion"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_studies = 1L,
    age_range = "20-44 years (mean 25, SD 6; n = 17 enrolled; inclusion 18-45 years)",
    weight_range = "54-109 kg (mean 75, SD 13; n = 17 enrolled)",
    sex_female_pct = 0,
    race_ethnicity = "Not reported",
    disease_state = "Healthy volunteers",
    dose_range = "Single oral dose of levetiracetam 2000 mg (100 mg/mL oral solution) or placebo, in a 4-way cross-over that also included valproic acid 1000 mg and lorazepam 2 mg",
    regions = "The Netherlands (Centre for Human Drug Research, Leiden; NTR NL6638)",
    notes = paste(
      "Ruijs 2022 Table 1 (n = 17 enrolled, 16 completed all four visits;",
      "height 167-194 cm, BMI 19-32 kg/m^2). TMS-EMG measurements predose",
      "and 1.5, 7 and 24 h postdose; 50 single pulses at 120% of resting",
      "motor threshold over the motor hotspot of the dominant abductor",
      "digiti minimi. The concentration-effect model was fitted in NONMEM",
      "7.4 to all time points up to 24 h of the placebo and levetiracetam",
      "periods.",
      sep = " "
    )
  )

  ini({
    # Ruijs 2022 Table S2 (supplementary Word table 'PKPD-model parameters to
    # describe the proportional effect of levetiracetam on MEP amplitude').
    le0 <- log(633.5)
    label("Typical baseline MEP amplitude at zero levetiracetam concentration (uV)") # Table S2: Baseline = 633.5 uV (RSE 18.35%)
    lec50 <- log(6.069)
    label("Levetiracetam concentration giving half the maximum MEP change (mg/L)") # Table S2: EC50 = 6.069 mg/L (RSE 90.38%)
    emax <- -43.35
    label("Maximum fractional change of MEP amplitude from baseline (%)") # Table S2: Emax = -43.35 % (RSE 26.35%)

    # Log-normal variability on baseline (Table S2, reported as variances)
    etale0 ~ 0.1287 # Table S2: IIV on baseline = 0.1287 (RSE 41.13%)
    etaiov_le0 ~ 0.4290 | OCC # Table S2: BOV on baseline = 0.4290 (RSE 35.25%)

    # Proportional residual error (Table S2 sigma^2 = 0.1246; SD = sqrt(0.1246))
    propSd <- sqrt(0.1246)
    label("Proportional residual error SD on MEP amplitude (fraction)") # Table S2: proportional error sigma^2 = 0.1246 (RSE 20.97%)
  })
  model({
    # Individual baseline with IIV and BOV, both log-normal (Results
    # 'Concentration-effect relationship of MEP amplitude').
    e0 <- exp(le0 + etale0 + etaiov_le0)
    ec50 <- exp(lec50)

    # Proportional Emax effect of levetiracetam on baseline; no Hill
    # exponent (Results; Figure S6 typical-individual curve).
    drug_effect <- (emax / 100) * CP_LEVETIRACETAM_MGL / (ec50 + CP_LEVETIRACETAM_MGL)
    mep_abductor_digiti_minimi <- e0 * (1 + drug_effect)

    mep_abductor_digiti_minimi ~ prop(propSd)
  })
}
