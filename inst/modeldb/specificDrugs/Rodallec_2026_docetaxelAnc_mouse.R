Rodallec_2026_docetaxelAnc_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, MDA-MB-231 orthotopic breast xenograft).",
    "Integrated PK/PD model of a docetaxel-trastuzumab antibody",
    "nanoconjugate (ANC; immunoliposome, docetaxel the encapsulated",
    "cytotoxic) in tumor-bearing nude mice (Rodallec 2026).",
    "Two-compartment nanoparticle PK (central circulation and tumor",
    "interstitium) built from in-vivo fluorescence imaging: the dose",
    "enters the central compartment, moves one way into the tumor",
    "compartment at rate kct (no return once extravasated), is cleared",
    "from the circulation at kc and from the tumor at ke; the fluorescence",
    "amount conversion KF (Eqs. 1-2, Table S2) links the mg/kg amounts to",
    "the observed photon-flux signals. The tumor nanoparticle amount drives",
    "a reduced-Gompertz tumor-growth model with a Simeoni damaged-cell",
    "transit chain and an exponentially-decaying drug effect (acquired",
    "resistance): proliferating cells x1 grow Gompertz toward the carrying",
    "capacity and are moved by the drug into three transit compartments of",
    "rate k1, the tumor volume being their sum (Eqs. 3a-3e, Table S3 ANCs).",
    "Time in days, doses in mg/kg docetaxel equivalent into central,",
    "fluorescence in photons/s and tumor volume in mm^3.",
    sep = " "
  )
  reference <- paste(
    "Rodallec A, Vaghi C, Ciccolini J, Fanciullino R, Benzekry S.",
    "Preclinical Pharmacokinetic-Pharmacodynamic Modeling of Antibody",
    "Nanoconjugates for Breast Cancer Treatment. CPT Pharmacometrics Syst",
    "Pharmacol. 2026. doi:10.1002/psp4.70348. Parameters from Tables S2",
    "(PK) and S3 (ANCs column, PD); equations 1-3. Simeoni damaged-cell",
    "chain from Simeoni M, et al. Cancer Res. 2004;64(3):1094-1101.",
    "Reduced Gompertz growth from Vaghi C, et al. PLoS Comput Biol.",
    "2020;16(2):e1007178.",
    sep = " "
  )
  vignette <- "Rodallec_2026_docetaxel_anc"
  units <- list(
    time = "day",
    dosing = "mg/kg",
    concentration = "photons/s (fluorescence); tumor volume in mm^3"
  )
  dosing <- c("central")
  paper_specific_compartments <- c("tumor_anc")
  paper_specific_parameters <- c("gomp_ceiling", "t0adm", "lratio_amount_fluorescence")

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "docetaxel-trastuzumab nanoconjugate (docetaxel equivalent)",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    tumor_anc = list(
      analyte = "docetaxel-trastuzumab nanoconjugate (docetaxel equivalent)",
      units = "mg/kg",
      specimen = "tumor",
      verified = TRUE
    ),
    cycling_cells = list(
      analyte = "proliferating tumor cells x1",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells1 = list(
      analyte = "damaged tumor cells x2",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells2 = list(
      analyte = "damaged tumor cells x3",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells3 = list(
      analyte = "damaged tumor cells x4",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female BALB/c nude, MDA-MB-231 orthotopic xenograft)",
    n_subjects = 10L,
    n_studies = 1L,
    sex_female_pct = 100,
    age_range = "6 weeks at grafting",
    disease_state = "orthotopic (mammary fat pad) MDA-MB-231 triple-negative breast xenograft (80,000 cells in 60% Matrigel)",
    dose_range = "docetaxel-trastuzumab ANC intravenously (retro-orbital) once weekly for 6 weeks; docetaxel equivalent 3.3, 5, 5, 5, 5, 3 mg/kg on days 18, 25, 32, 39, 46, 53 (Table S1)",
    regions = "preclinical (Aix Marseille / Inria, France)",
    notes = paste(
      "n = 10 ANC-treated mice analysed for both PK and PD. Nanoparticle",
      "distribution tracked weekly by DiR fluorescence imaging (IVIS",
      "Spectrum); fluorescence assumed proportional to amount. Trastuzumab",
      "was sub-therapeutic (targeting only) in this HER2-low model and is",
      "omitted from the PK, so the dose is parameterised on docetaxel.",
      "Tumor inoculation is day 0; first treatment day 18. Experimental",
      "detail in Rodallec et al. (reference [6] of the paper)."
    )
  )

  ini({
    # Two-compartment nanoparticle PK (Rodallec 2026 Table S2, ANCs).
    # All structural parameters lognormal (Eq. 6). KF and ke have fixed
    # population values (no between-animal random effect) per the paper;
    # they are estimated, not held constant.
    lratio_amount_fluorescence <- log(7.67e-11); label("Amount-to-fluorescence conversion KF ((mg/kg)/(photon/s))") # Table S2: KF = 7.67e-11 (RSE 5.1%), no random effect
    lk_central_tumor_anc <- log(0.1); label("Central-to-tumor nanoparticle transfer rate kct (1/day)") # Table S2: k_c,t = 0.1 (RSE 9.25%)
    lkel <- log(0.0212); label("Central nanoparticle elimination rate kc (1/day)") # Table S2: k_c = 0.0212 (RSE 64.5%)
    lkel_tumor_anc <- log(1.17); label("Tumor nanoparticle elimination rate ke (1/day)") # Table S2: k_e = 1.17 (RSE 2.37%), no random effect

    # Reduced-Gompertz + Simeoni-resistance PD (Rodallec 2026 Table S3, ANCs).
    lkgrow <- log(0.0565); label("Reduced-Gompertz growth rate beta (1/day)") # Table S3 ANCs: beta = 0.0565 (RSE 6.49%)
    ldrug_slope <- log(0.256); label("Linear drug potency e0 on tumor nanoparticle amount (1/(day*mg/kg))") # Table S3 ANCs: e0 = 0.256 (RSE 2.88%), no random effect
    lkdecay_drug_effect <- log(1 / 3.34); label("Resistance decay rate 1/lambda of the drug effect (1/day)") # Table S3 ANCs: lambda = 3.34 day (RSE 98.6%); res = 1 / lambda
    # Reduced-Gompertz ceiling k = log(K / Vinj), fixed from prior
    # experiments (carrying capacity K = 2600 mm^3, injected-cell volume
    # Vinj = 0.08 mm^3; Rodallec 2026 Results / Vaghi 2020).
    gomp_ceiling <- fixed(10.4); label("Reduced-Gompertz ceiling k = log(K/Vinj) (unitless)") # Results: k = log(2600/0.08) ~ 10.4, fixed
    lrbase_cycling_cells <- fixed(log(0.08)); label("Injected-cell volume Vinj, the proliferating-pool initial volume (mm^3)") # Results: Vinj = 0.08 mm^3, fixed
    # Damaged-cell transit rate fixed from the literature (reference [26]),
    # together with its random-effect standard deviation.
    ldamage_transit <- fixed(log(0.523)); label("Damaged-cell transit rate constant k1 (1/day)") # Results: k1 = 0.523 1/day, fixed from ref [26]
    t0adm <- fixed(18); label("Day of the first nanoparticle administration t0,adm (day)") # Results: first injection on day 18, fixed

    # Between-animal variability: Monolix omega is the random-effect SD, so
    # the nlmixr2 variance is its square.
    etalk_central_tumor_anc ~ 0.0206^2 # Table S2 ANCs: omega k_c,t = 0.0206 (SD)
    etalkel ~ 0.373^2 # Table S2 ANCs: omega k_c = 0.373 (SD)
    etalkgrow ~ 0.0357^2 # Table S3 ANCs: omega beta = 0.0357 (SD)
    etalkdecay_drug_effect ~ 0.0049^2 # Table S3 ANCs: omega lambda = 0.0049 (SD); same variance on 1/lambda
    etaldamage_transit ~ fixed(0.141^2) # Results: omega k1 = 0.141 (SD), from ref [26]

    # Proportional residual errors (dimensionless Monolix b parameters).
    propSd_fluor_central <- 0.333; label("Proportional residual error on central fluorescence (fraction)") # Table S2 ANCs: sigma_c = 0.333 (RSE 8.17%)
    propSd_fluor_tumor <- 0.466; label("Proportional residual error on tumor fluorescence (fraction)") # Table S2 ANCs: sigma_t = 0.466 (RSE 9.22%)
    propSd_tumor_vol <- 0.231; label("Proportional residual error on tumor volume (fraction)") # Table S3 ANCs: sigma_v = 0.231 (RSE 9.84%)
  })
  model({
    ratio_amount_fluorescence <- exp(lratio_amount_fluorescence)
    k_central_tumor_anc <- exp(lk_central_tumor_anc + etalk_central_tumor_anc)
    kel <- exp(lkel + etalkel)
    kel_tumor_anc <- exp(lkel_tumor_anc)
    kgrow <- exp(lkgrow + etalkgrow)
    drugSlope <- exp(ldrug_slope)
    kdecay_drug_effect <- exp(lkdecay_drug_effect + etalkdecay_drug_effect)
    rbase_cycling_cells <- exp(lrbase_cycling_cells)
    damageTransit <- exp(ldamage_transit + etaldamage_transit)

    # Two-compartment nanoparticle PK in mg/kg docetaxel equivalent
    # (Eqs. 1-2). The dose enters central directly in mg/kg; the paper
    # writes the same system on the fluorescence scale, dividing the dose
    # by KF, which is equivalent because the PK is linear. The tumor
    # amount then drives the PD in mg/kg exactly as e0 requires.
    d/dt(central) <- -kel * central - k_central_tumor_anc * central
    d/dt(tumor_anc) <- k_central_tumor_anc * central - kel_tumor_anc * tumor_anc

    # Observed fluorescence (photons/s) is the mg/kg amount divided by KF.
    fluor_central <- central / ratio_amount_fluorescence
    fluor_tumor <- tumor_anc / ratio_amount_fluorescence

    # Reduced-Gompertz growth with a Simeoni damaged-cell transit chain and
    # an exponentially decaying drug effect (Eqs. 3a-3e). The resistance
    # multiplier exp(-res*(t - t0,adm)) is active from the first injection;
    # the indicator keeps it at 1 before then, where the tumor amount is 0.
    drugEffect <- drugSlope * exp(-kdecay_drug_effect * (t - t0adm) * (t > t0adm)) * tumor_anc * cycling_cells
    tumor_vol <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3
    cycling_cells(0) <- rbase_cycling_cells
    d/dt(cycling_cells) <- kgrow * (gomp_ceiling - log(cycling_cells / rbase_cycling_cells)) * cycling_cells - drugEffect
    d/dt(damaged_cells1) <- drugEffect - damageTransit * damaged_cells1
    d/dt(damaged_cells2) <- damageTransit * (damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3) <- damageTransit * (damaged_cells2 - damaged_cells3)

    fluor_central ~ prop(propSd_fluor_central)
    fluor_tumor ~ prop(propSd_fluor_tumor)
    tumor_vol ~ prop(propSd_tumor_vol)
  })
}
