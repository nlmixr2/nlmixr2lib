Pascoal_2018_florquinitau <- function() {
  description <- paste(
    "Brain dynamic PET tracer-kinetic model of the tau neurofibrillary-tangle radioligand",
    "florquinitau (18F) ([18F]MK-6240) in cognitively healthy asymptomatic adults and",
    "symptomatic patients on the Alzheimer's disease continuum (mild cognitive impairment",
    "and Alzheimer's disease dementia). Reversible two-tissue compartment model with four",
    "rate constants (2T-CM4k; Gunn et al. 2001) driven by two measured arterial forcing",
    "functions: metabolite-corrected arterial plasma concentration CONC_FLORQUINITAU_KBQML",
    "drives blood-brain-barrier influx K1 into the nondisplaceable brain tissue state",
    "(brain), and arterial whole-blood radioactivity CONC_FLORQUINITAU_BLOOD_KBQML weights",
    "the fixed 5% intravascular blood-volume contribution (fvasc_brain = 0.05) to the",
    "observed brain PET region-of-interest signal Cc. Nondisplaceable tracer exchanges",
    "reversibly with blood (k2) and with the specifically tau-bound compartment (complex;",
    "k3 and k4). Derived steady-state quantities are nondisplaceable distribution volume",
    "vnd = K1/k2, binding potential bpnd = k3/k4, and total distribution volume",
    "vt = (K1/k2) * (1 + k3/k4). Deterministic mean-parameter model: the four Table 2",
    "mean rate-constant sets (asymptomatic vs symptomatic, cerebellar gray matter vs",
    "posterior cingulate cortex) are selected by DIS_AD_SYMPT and CNSREG_PCC; no",
    "between-subject random effects or statistical residual-error model were reported.",
    sep = " "
  )
  reference <- paste(
    "Pascoal TA, Shin M, Kang MS, Chamoun M, Chartrand D, Mathotaarachchi S,",
    "Bennacef I, Therriault J, Ng KP, Hopewell R, Bouhachi R, Hsiao HH,",
    "Benedet AL, Soucy JP, Massarweh G, Gauthier S, Rosa-Neto P.",
    "In vivo quantification of neurofibrillary tangles with [18F]MK-6240.",
    "Alzheimers Res Ther. 2018;10:74. doi:10.1186/s13195-018-0402-y.",
    sep = " "
  )
  vignette <- "Pascoal_2018_florquinitau"

  units <- list(
    time = "min",
    dosing = paste(
      "n/a (no dosing event; brain uptake is driven by the measured arterial plasma",
      "CONC_FLORQUINITAU_KBQML and whole-blood CONC_FLORQUINITAU_BLOOD_KBQML",
      "forcing functions)",
      sep = " "
    ),
    concentration = "kBq/mL"
  )

  compartmentData <- list(
    brain = list(
      analyte = "florquinitau (18F), nondisplaceable (free and nonspecifically bound)",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    complex = list(
      analyte = "florquinitau (18F)-tau neurofibrillary tangle complex (specifically bound)",
      units = "kBq/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONC_FLORQUINITAU_KBQML = list(
      description = paste(
        "Metabolite-corrected arterial plasma [18F]MK-6240 (florquinitau (18F))",
        "radioactivity concentration (arterial plasma input forcing function)",
        sep = " "
      ),
      units = "kBq/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying error-free regressor declared linear() so rxode2 interpolates",
        "linearly between arterial sampling times; 0 at tracer injection. Pascoal 2018",
        "Methods ([18F]MK-6240 metabolism): derived by multiplying cross-calibrated arterial",
        "blood activity by the plasma-to-whole-blood ratio and the radio-HPLC parent",
        "fraction (~30% parent remaining at 10 min). Individual arterial curves are not",
        "tabulated; supply an observed or assumed curve. Because the 2T-CM4k ODEs are",
        "linear and homogeneous in concentration, any self-consistent concentration unit",
        "(kBq/mL or SUV) gives identical rate constants and returns Cc in the same unit.",
        sep = " "
      ),
      source_name = "Cp(t)"
    ),
    CONC_FLORQUINITAU_BLOOD_KBQML = list(
      description = paste(
        "Arterial whole-blood total [18F]MK-6240 (florquinitau (18F)) radioactivity",
        "concentration (intravascular blood-volume forcing function)",
        sep = " "
      ),
      units = "kBq/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying error-free regressor declared linear() so rxode2 interpolates",
        "linearly between arterial sampling times; 0 at tracer injection. Weights the",
        "fixed 5% tissue blood volume (fvasc_brain = 0.05) in the observed PET ROI",
        "signal Cc = (1 - fvasc_brain) * (brain + complex) + fvasc_brain * Cb(t)",
        "(Gunn et al. 2001; PMOD 3.8). Kept distinct from CONC_FLORQUINITAU_KBQML",
        "because ~70% of [18F]MK-6240 is metabolized by 10 min post-injection. Must be",
        "supplied in the same concentration unit as CONC_FLORQUINITAU_KBQML.",
        sep = " "
      ),
      source_name = "Cb(t)"
    ),
    DIS_AD_SYMPT = list(
      description = paste(
        "Symptomatic Alzheimer's-disease-spectrum indicator: 1 = symptomatic",
        "(mild cognitive impairment or Alzheimer's disease dementia, CDR >= 0.5),",
        "0 = cognitively healthy asymptomatic control (young or elderly CN, CDR = 0)",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Selects between the 'Asymptomatic individuals' (0) and 'Symptomatic individuals'",
        "(1) sections of Pascoal 2018 Table 2. All MCI (n = 3) and AD (n = 4) patients in",
        "the study were amyloid-PET positive on [18F]AZD4694.",
        sep = " "
      ),
      source_name = "Asymptomatic vs Symptomatic individuals"
    ),
    CNSREG_PCC = list(
      description = paste(
        "Brain region-of-interest indicator: 1 = posterior cingulate cortex (PCC),",
        "0 = cerebellar gray matter (Cer GM, reference region)",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Selects between the cerebellar gray matter ('Cer GM', 0) and posterior cingulate",
        "cortex ('PCC', 1) rows of Pascoal 2018 Table 2 within each clinical group.",
        sep = " "
      ),
      source_name = "Cer GM vs PCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_studies = 1L,
    n_arterial_sampling = 6L,
    age_range = paste(
      "Young CN (n = 3): mean 22.3 (SD 1.5) years; Elderly CN (n = 6): mean 67.8 (SD 8.5) years;",
      "MCI (n = 3): mean 69 (SD 3.4) years; AD (n = 4): mean 60.7 (SD 6) years (Table 1)",
      sep = " "
    ),
    sex_female_pct = 25,
    disease_state = paste(
      "Cognitively healthy controls (3 young CN, 6 elderly CN; CDR 0, 1 elderly CN",
      "amyloid-PET positive), mild cognitive impairment (3 MCI; CDR 0.5, MMSE mean 25",
      "SD 2.6, 100% amyloid-PET positive), and probable Alzheimer's disease dementia",
      "(4 AD; CDR >= 1, MMSE mean 17.3 SD 5.8, 100% amyloid-PET positive)",
      sep = " "
    ),
    dose_range = paste(
      "Single IV bolus injection of [18F]MK-6240, mean 241 (SD 23) MBq, specific activity",
      "629 (SD 330) GBq/umol at injection; 180-min uninterrupted dynamic HRRT PET scan",
      "reconstructed into 52 frames (12x6s, 6x18s, 4x30s, 5x60s, 5x120s, 8x300s, 12x600s)",
      sep = " "
    ),
    regions = "Canada (McGill University Research Centre for Studies in Aging, Montreal)",
    notes = paste(
      "Pascoal 2018 Table 1 (in vivo demographics: 12 males and 4 females across 16 subjects;",
      "APOE e4 carriers: 0/3 young CN, 4/6 elderly CN, 1/3 MCI, 2/4 AD). Six of the 16",
      "participants underwent arterial blood sampling for metabolite-corrected 2T-CM4k",
      "kinetic modeling in KinFit 1.7 and PMOD 3.8 (Table 2). Each subject and ROI was",
      "fitted individually; packaged values are the Table 2 group means. A separate in vitro",
      "autoradiography study examined postmortem brain tissue from 7 AD patients and 7 CN",
      "controls.",
      sep = " "
    )
  )

  paper_specific_parameters <- c(
    "kinf_brain_cn_cergm",
    "kinf_brain_cn_pcc",
    "kinf_brain_sympt_cergm",
    "kinf_brain_sympt_pcc"
  )

  ini({
    # Pascoal 2018 Table 2 'Kinetic parameters obtained with the 2T-CM4k'. Each of the
    # 6 individuals who underwent arterial sampling was fitted individually per brain
    # region (KinFit 1.7 / PMOD 3.8); Table 2 reports mean (SD) across subjects in each
    # clinical group. The group means are held fixed here with no random effects; printed
    # between-subject SDs are quoted in each comment.

    # Asymptomatic individuals (DIS_AD_SYMPT = 0), cerebellar gray matter (CNSREG_PCC = 0)
    kinf_brain_cn_cergm <- fixed(0.327)
    label("Blood-brain-barrier influx K1, asymptomatic cerebellar gray matter (mL/cm^3/min)") # Table 2 Asymptomatic Cer GM K1 = 0.327 (SD 0.08) mL/cm^3/min
    keff_brain_cn_cergm <- fixed(0.235)
    label("Blood-brain-barrier efflux k2, asymptomatic cerebellar gray matter (1/min)") # Table 2 Asymptomatic Cer GM k2 = 0.235 (SD 0.00) 1/min
    kon_tau_cn_cergm <- fixed(0.025)
    label("Specific tau-binding association rate k3, asymptomatic cerebellar gray matter (1/min)") # Table 2 Asymptomatic Cer GM k3 = 0.025 (SD 0.03) 1/min
    koff_tau_cn_cergm <- fixed(0.046)
    label("Specific tau-binding dissociation rate k4, asymptomatic cerebellar gray matter (1/min)") # Table 2 Asymptomatic Cer GM k4 = 0.046 (SD 0.04) 1/min

    # Asymptomatic individuals (DIS_AD_SYMPT = 0), posterior cingulate cortex (CNSREG_PCC = 1)
    kinf_brain_cn_pcc <- fixed(0.343)
    label("Blood-brain-barrier influx K1, asymptomatic posterior cingulate cortex (mL/cm^3/min)") # Table 2 Asymptomatic PCC K1 = 0.343 (SD 0.03) mL/cm^3/min
    keff_brain_cn_pcc <- fixed(0.237)
    label("Blood-brain-barrier efflux k2, asymptomatic posterior cingulate cortex (1/min)") # Table 2 Asymptomatic PCC k2 = 0.237 (SD 0.04) 1/min
    kon_tau_cn_pcc <- fixed(0.021)
    label("Specific tau-binding association rate k3, asymptomatic posterior cingulate cortex (1/min)") # Table 2 Asymptomatic PCC k3 = 0.021 (SD 0.01) 1/min
    koff_tau_cn_pcc <- fixed(0.044)
    label("Specific tau-binding dissociation rate k4, asymptomatic posterior cingulate cortex (1/min)") # Table 2 Asymptomatic PCC k4 = 0.044 (SD 0.01) 1/min

    # Symptomatic individuals (DIS_AD_SYMPT = 1), cerebellar gray matter (CNSREG_PCC = 0)
    kinf_brain_sympt_cergm <- fixed(0.230)
    label("Blood-brain-barrier influx K1, symptomatic cerebellar gray matter (mL/cm^3/min)") # Table 2 Symptomatic Cer GM K1 = 0.230 (SD 0.02) mL/cm^3/min
    keff_brain_sympt_cergm <- fixed(0.125)
    label("Blood-brain-barrier efflux k2, symptomatic cerebellar gray matter (1/min)") # Table 2 Symptomatic Cer GM k2 = 0.125 (SD 0.02) 1/min
    kon_tau_sympt_cergm <- fixed(0.009)
    label("Specific tau-binding association rate k3, symptomatic cerebellar gray matter (1/min)") # Table 2 Symptomatic Cer GM k3 = 0.009 (SD 0.01) 1/min
    koff_tau_sympt_cergm <- fixed(0.01)
    label("Specific tau-binding dissociation rate k4, symptomatic cerebellar gray matter (1/min)") # Table 2 Symptomatic Cer GM k4 = 0.01 (SD 0.00) 1/min

    # Symptomatic individuals (DIS_AD_SYMPT = 1), posterior cingulate cortex (CNSREG_PCC = 1)
    kinf_brain_sympt_pcc <- fixed(0.246)
    label("Blood-brain-barrier influx K1, symptomatic posterior cingulate cortex (mL/cm^3/min)") # Table 2 Symptomatic PCC K1 = 0.246 (SD 0.08) mL/cm^3/min
    keff_brain_sympt_pcc <- fixed(0.099)
    label("Blood-brain-barrier efflux k2, symptomatic posterior cingulate cortex (1/min)") # Table 2 Symptomatic PCC k2 = 0.099 (SD 0.01) 1/min
    kon_tau_sympt_pcc <- fixed(0.052)
    label("Specific tau-binding association rate k3, symptomatic posterior cingulate cortex (1/min)") # Table 2 Symptomatic PCC k3 = 0.052 (SD 0.03) 1/min
    koff_tau_sympt_pcc <- fixed(0.01)
    label("Specific tau-binding dissociation rate k4, symptomatic posterior cingulate cortex (1/min)") # Table 2 Symptomatic PCC k4 = 0.01 (SD 0.00) 1/min

    # Fixed physiological constant (Methods, [18F]MK-6240 kinetic modeling)
    fvasc_brain <- fixed(0.05)
    label("Fractional brain tissue blood volume Vb; assumed 5% (fraction)") # Methods: 'We assumed a fractional tissue blood volume of 5% for the aforementioned models.'

    # No statistical residual-error model was reported (individual KinFit / PMOD fits;
    # Table 2 reports R^2 = 0.99 and AIC per group). Zero additive SD keeps the model a
    # deterministic typical-value predictor of the brain PET ROI signal.
    addSd <- fixed(0)
    label("Additive residual SD of brain PET ROI concentration; not reported (kBq/mL)") # not reported (individual KinFit 1.7 / PMOD 3.8 fits)
  })

  model({
    # Measured metabolite-corrected arterial plasma Cp(t) and arterial whole-blood Cb(t)
    # forcing functions, linearly interpolated between sampling times.
    linear(CONC_FLORQUINITAU_KBQML)
    linear(CONC_FLORQUINITAU_BLOOD_KBQML)

    # Stratum selection: exactly one weight is 1 for any valid binary covariate pair.
    sel_cn_cergm <- (1 - DIS_AD_SYMPT) * (1 - CNSREG_PCC)
    sel_cn_pcc <- (1 - DIS_AD_SYMPT) * CNSREG_PCC
    sel_sympt_cergm <- DIS_AD_SYMPT * (1 - CNSREG_PCC)
    sel_sympt_pcc <- DIS_AD_SYMPT * CNSREG_PCC

    kinf_brain <-
      sel_cn_cergm * kinf_brain_cn_cergm +
      sel_cn_pcc * kinf_brain_cn_pcc +
      sel_sympt_cergm * kinf_brain_sympt_cergm +
      sel_sympt_pcc * kinf_brain_sympt_pcc
    keff_brain <-
      sel_cn_cergm * keff_brain_cn_cergm +
      sel_cn_pcc * keff_brain_cn_pcc +
      sel_sympt_cergm * keff_brain_sympt_cergm +
      sel_sympt_pcc * keff_brain_sympt_pcc
    kon_tau <-
      sel_cn_cergm * kon_tau_cn_cergm +
      sel_cn_pcc * kon_tau_cn_pcc +
      sel_sympt_cergm * kon_tau_sympt_cergm +
      sel_sympt_pcc * kon_tau_sympt_pcc
    koff_tau <-
      sel_cn_cergm * koff_tau_cn_cergm +
      sel_cn_pcc * koff_tau_cn_pcc +
      sel_sympt_cergm * koff_tau_sympt_cergm +
      sel_sympt_pcc * koff_tau_sympt_pcc

    # Reversible two-tissue compartment model (2T-CM4k, Gunn et al. 2001):
    #   brain   = nondisplaceable (free + nonspecifically bound) concentration C_ND(t)
    #   complex = specifically tau-bound concentration C_S(t)
    d/dt(brain) <-
      kinf_brain * CONC_FLORQUINITAU_KBQML -
      (keff_brain + kon_tau) * brain +
      koff_tau * complex
    d/dt(complex) <- kon_tau * brain - koff_tau * complex
    brain(0) <- 0
    complex(0) <- 0

    # Derived steady-state kinetic parameters (Pascoal 2018 Methods & Table 2):
    #   vnd  = K1 / k2 (mL/cm^3)
    #   bpnd = k3 / k4 (unitless)
    #   vt   = (K1 / k2) * (1 + k3 / k4) (mL/cm^3)
    vnd <- kinf_brain / keff_brain
    bpnd <- kon_tau / koff_tau
    vt <- vnd * (1 + bpnd)

    # Observed brain PET ROI radioactivity concentration (Gunn et al. 2001 Eq. 5; PMOD 3.8):
    #   C_PET(t) = (1 - Vb) * (C_ND(t) + C_S(t)) + Vb * C_B(t)
    Cc <- (1 - fvasc_brain) * (brain + complex) + fvasc_brain * CONC_FLORQUINITAU_BLOOD_KBQML
    Cc ~ add(addSd)
  })
}
