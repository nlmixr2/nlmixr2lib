vanWijk_2020_isoniazid_zebrafish <- function() {
  description <- paste(
    "Preclinical (zebrafish). Sequential PK/PD model of waterborne isoniazid",
    "in zebrafish (Danio rerio) larvae infected with Mycobacterium marinum",
    "(van Wijk 2020). The treatment medium is a constant-concentration depot",
    "(external isoniazid concentration in umol/L) from which drug enters a",
    "one-compartment larva at a first-order rate ka (uL/h) that increases",
    "exponentially with larval age in hours post fertilization and steps up",
    "by 17.1% once the gastrointestinal tract opens (age > 90 hpf);",
    "elimination is first order (ke 0.580 1/h). The distribution volume",
    "(0.325 uL at 5 dpf) is scaled to larval size at 3 and 4 dpf for the",
    "internal concentration that drives the drug effect. The bacterial",
    "burden (fluorescent pixel count) grows exponentially (kg 0.0930 1/h)",
    "and isoniazid inhibits growth linearly with internal concentration",
    "(slope 0.00991 1/uM), with between-larva variability on the inoculum",
    "and the slope. Outputs are the isoniazid amount per larva (homogenate),",
    "the blood concentration, and the log10 bacterial burden."
  )
  reference <- paste(
    "van Wijk RC, Hu W, Dijkema SM, van den Berg DJ, Liu J, Bahi R,",
    "Verbeek FJ, Simonsson USH, Spaink HP, van der Graaf PH, Krekels EHJ.",
    "Anti-tuberculosis effect of isoniazid scales accurately from zebrafish",
    "to humans. Br J Pharmacol. 2020;177(24):5518-5533.",
    "doi:10.1111/bph.15247.",
    "Parameter estimates from Table 1; model equations from the NONMEM",
    "control stream in the supplementary material ('Model code: Final",
    "pharmacokinetic-pharmacodynamic model in zebrafish infected with",
    "M. marinum')."
  )
  vignette <- "vanWijk_2020_isoniazid"
  units <- list(time = "h", dosing = "umol/L", concentration = "umol/L")

  compartmentData <- list(
    depot = list(
      analyte = "isoniazid",
      units = "umol/L",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "isoniazid",
      units = "pmol",
      specimen = "tissue",
      verified = TRUE
    ),
    bacteria = list(
      analyte = "Mycobacterium marinum",
      units = "fluorescent pixels",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AGE_HPF = list(
      description = paste(
        "Larval age in hours post fertilization at each record. Time-varying:",
        "the larvae age through the 50 h treatment window."
      ),
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters ka as cov_age_hpf_ka^(AGE_HPF / 101) (101 hpf = median age in",
        "the data set, per the control stream comment) and as a step",
        "(1 + cov_age_hpf_gt90_ka) when AGE_HPF > 90 (control stream",
        "'IF(AGE_H.GT.90) KIN = KA * DOSE * (1 + KA_GI)'). The integer day",
        "post fertilization used to scale the distribution volume (control",
        "stream column AGE) is derived inside model() as 3 dpf below 96 hpf,",
        "4 dpf below 120 hpf and 5 dpf from 120 hpf. In the study the larvae",
        "were infected at 28 hpf and treatment started at 2 days post",
        "infection, i.e. about 76 hpf, so AGE_HPF = 76 + time after start",
        "of treatment."
      ),
      source_name = "AGE_H"
    )
  )

  population <- list(
    species = "zebrafish (Danio rerio) larvae, VUmc wild-type strain",
    n_subjects = 110L,
    n_studies = 2L,
    age_range = "about 76-126 hours post fertilization (3-5 days post fertilization) during treatment",
    weight_range = "not reported (larvae; distribution volume 0.325 uL at 5 dpf)",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "PD experiment: larvae infected at 28 hpf with 200 CFU Mycobacterium",
      "marinum E11 (mCherry) into the caudal vein; PK experiment: uninfected",
      "larvae."
    ),
    dose_range = paste(
      "Continuous waterborne isoniazid for 50 h: 0, 3.75, 7.5, 15, 30 and",
      "75 mg/L (0-5x MIC) in the bacterial-burden experiment; 7.5, 15, 30, 75",
      "and 150 mg/L (0.5-10x MIC) in the PK experiment. MIC of the strain",
      "15 mg/L."
    ),
    regions = "Laboratory study (Leiden, The Netherlands)",
    notes = paste(
      "n_subjects counts the individually imaged infected larvae of the",
      "bacterial-burden experiment (final group sizes 17, 20, 17, 19, 18 and",
      "19 for 0-75 mg/L after removing 16 of 126 larvae). The PK experiment",
      "used pooled homogenates of 5 larvae at 19 time points from 0.25 to",
      "50 h (n = 3 per time point and concentration, n = 6 at 15 mg/L) and",
      "four pooled blood samples (19-31 larvae each) after 48 h at 150 mg/L",
      "(Table S1). Isoniazid amounts below the LLOQ (3%) or above the",
      "highest calibrator (1%) were excluded."
    )
  )

  ini({
    # Pharmacokinetic component (Table 1 'Structural parameters
    # pharmacokinetic component'). ka is reported in uL/h because it
    # multiplies the external concentration (umol/L = pmol/uL) to give an
    # uptake rate in pmol/h.
    lka <- log(0.00349); label("Absorption rate constant ka,0; multiplier of the exponential age term (uL/h)") # Table 1 'k a,0 (ul.h-1)' = 0.00349 (RSE 25%); control stream TVKA = THETA(3)/1e2
    cov_age_hpf_ka <- 7.61; label("Base of the exponential age effect on ka, ka = ka,0 * e^(AGE_HPF/101) (unitless)") # Table 1 'k a,hpf (-)' = 7.61 (RSE 17%); control stream KA = TVKA * KA_HPF**(AGE_H / 101)
    cov_age_hpf_gt90_ka <- 0.171; label("Fractional increase in ka after opening of the GI tract, AGE_HPF > 90 (fraction)") # Table 1 'k a,GI (-)' = 0.171 (RSE 51%); control stream IF(AGE_H.GT.90) ... * (1 + KA_GI)
    lkel <- log(0.580); label("First-order elimination rate constant ke (1/h)") # Table 1 'k e (h-1)' = 0.580 (RSE 32%)
    lvc <- log(0.325); label("Distribution volume Vd at 5 dpf (uL)") # Table 1 'V d (ul)' = 0.325 (RSE 36%)

    # Pharmacodynamic component (Table 1 'Structural parameters
    # pharmacodynamic component').
    lkgrow <- log(0.0930); label("Net exponential bacterial growth rate constant kg (1/h)") # Table 1 'k g (h-1)' = 0.0930 (RSE 4%)
    lrbase <- log(16.3); label("Bacterial burden at the start of treatment INOC, as a fluorescent pixel count (unitless)") # Table 1 'INOC (Fluorescence)' = 16.3 (RSE 13%); control stream INOC = THETA(7) * 1e1
    lkinhib <- log(0.00991); label("Slope of the linear inhibition of bacterial growth by internal isoniazid SLP (1/uM)") # Table 1 'SLP (uM-1)' = 0.00991 (RSE 37%); control stream SLP = THETA(8)/1e2

    # Between-larva variability (Table 1 'Stochastic parameters
    # pharmacodynamic component'), variances of exponential etas.
    etalrbase ~ 1.64 # Table 1 'Variance (omega2) of biological variability INOC' = 1.64 (RSE 18%), CV 204% in Results
    etalkinhib ~ 0.227 # Table 1 'Variance (omega2) of biological variability SLP' = 0.227 (RSE 93%), CV 50.5% in Results

    # Residual error. Table 1 reports variances; the SDs below are their
    # square roots.
    propSd_central <- sqrt(0.0609); label("Proportional residual error, isoniazid amount in homogenate (fraction)") # Table 1 'Variance of proportional experimental error homogenate' = 0.0609 (RSE 24%)
    addSd_central <- sqrt(0.591); label("Additive residual error, isoniazid amount in homogenate (pmol)") # Table 1 'Variance of additive experimental error homogenate (pmol.larva-1)' = 0.591 (RSE 45%)
    propSd <- sqrt(0.482); label("Proportional residual error, isoniazid blood concentration (fraction)") # Table 1 'Variance of proportional experimental error blood' = 0.482 (RSE 49%); additive blood SIGMA 0 FIX in control stream
    addSd_log_cfu <- sqrt(0.124); label("Additive residual error on log10 bacterial burden, log10 fluorescent pixel count (unitless)") # Table 1 'Variance of proportional experimental error' (PD) = 0.124 (RSE 17%), additive on log10 scale per Methods
  })
  model({
    # Absorption from the treatment medium; age enters exponentially and as
    # a step for the opening of the GI tract (Equation 10, control stream
    # $PK).
    gi_open <- 0
    if (AGE_HPF > 90) gi_open <- 1
    ka <- exp(lka) * cov_age_hpf_ka^(AGE_HPF / 101) * (1 + cov_age_hpf_gt90_ka * gi_open)
    kel <- exp(lkel)
    vc <- exp(lvc)

    kgrow <- exp(lkgrow)
    rbase <- exp(lrbase + etalrbase)
    kinhib <- exp(lkinhib + etalkinhib)

    # The depot holds the external concentration (dose = concentration in
    # umol/L) and is not depleted (control stream DADT(1) = 0), so
    # ka * depot is a constant uptake rate in pmol/h at a given age.
    d/dt(depot) <- 0
    d/dt(central) <- ka * depot - kel * central

    # Distribution volume scaled from 5 dpf to 3 and 4 dpf by total larval
    # volume (253, 263 and 300 nL; control stream $DES citing
    # doi:10.1364/BOE.8.002611).
    vscale <- 1
    if (AGE_HPF < 120) vscale <- 263 / 300
    if (AGE_HPF < 96) vscale <- 253 / 300
    c_larva <- central / (vc * vscale)

    # Linear inhibition of exponential growth by the internal concentration
    # (Equations 5 and 8).
    eff <- 0
    if (c_larva > 0) eff <- kinhib * c_larva
    d/dt(bacteria) <- kgrow * bacteria * (1 - eff)
    bacteria(0) <- rbase

    # Observations: isoniazid amount per larva in homogenate (pmol), blood
    # concentration with the unscaled 5 dpf volume (umol/L), and log10
    # bacterial burden.
    Cc <- central / vc
    log_cfu <- log10(bacteria + 0.00001)

    central ~ prop(propSd_central) + add(addSd_central)
    Cc ~ prop(propSd)
    log_cfu ~ add(addSd_log_cfu)
  })
}
