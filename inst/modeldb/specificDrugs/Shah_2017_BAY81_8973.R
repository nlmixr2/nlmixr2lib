Shah_2017_BAY81_8973 <- function() {
  description <- "Two-compartment population PK model comparing BAY 81-8973 (Kovaltry, full-length unmodified recombinant human factor VIII) versus antihemophilic factor (recombinant) plasma/albumin-free method (rAHF-PFM, Advate) after single 50 IU/kg 10-min intravenous infusions in a randomized crossover study of 18 adult male patients with severe hemophilia A (Shah 2017). Modelled from chromogenic-assay FVIII activity (IU/dL); BAY 81-8973 is the reference product (FORM_FVIII_RAHFPFM = 0) and rAHF-PFM (FORM_FVIII_RAHFPFM = 1) has +47.8% higher clearance (with 35% CV inter-individual variability on the fractional clearance shift) and +86.6% larger peripheral volume of distribution, with shared central volume, inter-compartmental clearance, two-period inter-occasion variability on bioavailability F1 (10.3% CV), and proportional residual error (5.73% CV)."
  reference <- paste(
    "Shah A, Solms A, Garmann D, Katterle Y, Avramova V, Simeonov S, Lissitchkov T.",
    "Improved Pharmacokinetics with BAY 81-8973 Versus Antihemophilic Factor",
    "(Recombinant) Plasma/Albumin-Free Method: A Randomized Pharmacokinetic Study",
    "in Patients with Severe Hemophilia A.",
    "Clin Pharmacokinet. 2017;56(9):1045-1055.",
    "doi:10.1007/s40262-016-0492-2. PMID:28005225. PMCID:PMC5563350.",
    sep = " "
  )
  vignette <- "Shah_2017_BAY81_8973"
  units <- list(time = "h", dosing = "IU", concentration = "IU/dL")

  compartmentData <- list(
    central = list(
      analyte = "recombinant factor VIII (BAY 81-8973 / rAHF-PFM)",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "recombinant factor VIII (BAY 81-8973 / rAHF-PFM)",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    FORM_FVIII_RAHFPFM = list(
      description = "Binary FVIII product indicator: 1 = rAHF-PFM (Advate), 0 = BAY 81-8973 (Kovaltry)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Time-varying per-record product indicator across crossover periods or simulated product switches (Shah 2017 Methods 'Population PK (PopPK) Model' and Table 3). Shifts clearance by +47.8% (with 35% CV inter-individual variability on the fractional shift) and peripheral volume of distribution by +86.6% for rAHF-PFM relative to BAY 81-8973.",
      source_name = "ADV"
    ),
    OCC = list(
      description = "Crossover period (occasion) index for inter-occasion variability on intravenous relative bioavailability F1: 1 = period 1, 2 = period 2, 0 = no IOV",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Shah 2017 Table 3 reports IOV_{F1} = 10.3% CV across the two periods of the single-dose randomized crossover design (with >= 3-day washout before each dose). Encoded with two occasion indicators (OCC == 1, OCC == 2) sharing the same variance ($OMEGA BLOCK(1) SAME). Passing OCC = 0 zeroes both indicators and removes IOV (e.g., for steady-state multi-dose simulations without occasion switching).",
      source_name = "occasion (crossover period)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 18L,
    n_studies = 1L,
    age_range = "19-64 years (inclusion criterion 18-65 years)",
    age_median = "36 years (mean 37.3, SD 13.8)",
    weight_range = "55.0-99.0 kg",
    weight_median = "80.0 kg (mean 75.7, SD 13.7)",
    bmi_range = "18.5-28.9 kg/m^2",
    bmi_median = "26.1 kg/m^2 (mean 24.5, SD 3.7)",
    vwf_range = "68-236% (mean 123%, n = 17)",
    sex_female_pct = 0,
    race_ethnicity = c(White = 100),
    disease_state = "Severe hemophilia A (FVIII < 1 IU/dL) with >= 150 prior FVIII exposure days and no history of FVIII inhibitors (>= 0.6 Bethesda units/mL); 4/18 (22.2%) had hemophilic arthropathy and 14/18 (77.8%) had HCV infection (Table 1)",
    dose_range = "Single 50 IU/kg 10-min intravenous infusion of BAY 81-8973 and single 50 IU/kg 10-min intravenous infusion of rAHF-PFM in a randomized crossover with >= 3-day washout before each dose",
    regions = "Bulgaria (single center)",
    notes = "Phase I, open-label, randomized, single-dose crossover study (NCT02483208; N = 18 adult male patients, all completed and analyzed). Plasma FVIII sampled predose and at 0.25, 0.5, 1, 3, 6, 8, 24, 30, and 48 h postdose and measured by both one-stage and chromogenic assays (LLOQ 10.0 IU/L = 1 IU/dL); the population PK model was developed on chromogenic-assay data only. No covariate analysis was conducted because of the small study size. Baseline demographics in Table 1."
  )

  ini({
    # Structural two-compartment PK parameters (NONMEM ADVAN5, chromogenic assay;
    # Shah 2017 Table 3). Reference product is BAY 81-8973 (FORM_FVIII_RAHFPFM = 0).
    lcl <- log(1.51); label("Clearance of BAY 81-8973 (dL/h)") # Table 3: CL^KOV = 1.51 dL/h (RSE 7.33%)
    lvc <- log(23.6); label("Central volume of distribution of BAY 81-8973 and rAHF-PFM (dL)") # Table 3: V1^{KOV,ADV} = 23.6 dL (RSE 2.76%)
    lq <- log(1.59); label("Intercompartmental clearance of BAY 81-8973 and rAHF-PFM (dL/h)") # Table 3: Q^{KOV,ADV} = 1.59 dL/h (RSE 5.5%)
    lvp <- log(5.35); label("Peripheral volume of distribution of BAY 81-8973 (dL)") # Table 3: V2^KOV = 5.35 dL (RSE 12.8%)
    lfcentral <- fixed(log(1)); label("Relative bioavailability anchor for intravenous FVIII dosing (fraction)") # Table 3: IOV_F1 centered on F1 = 1 anchor for IV dosing

    # Product-difference fixed effects for rAHF-PFM (Advate) vs BAY 81-8973 (Kovaltry).
    # Table 3 reports percentage increases (+47.8% on CL, +86.6% on V2), stored as
    # fractional shifts for multiplicative (1 + e * FORM_FVIII_RAHFPFM) scaling.
    cov_form_fviii_rahfpfm_cl <- 0.478; label("Fractional increase in clearance for rAHF-PFM versus BAY 81-8973 (fraction)") # Table 3: Delta CL^ADV = 47.8% (RSE 8.05%)
    cov_form_fviii_rahfpfm_vp <- 0.866; label("Fractional increase in peripheral volume for rAHF-PFM versus BAY 81-8973 (fraction)") # Table 3: Delta V2^ADV = 86.6% (RSE 23.4%)

    # Inter-individual variability (Table 3 footnote b: CV% = sqrt(exp(omega^2) - 1) * 100,
    # so omega^2 = log(1 + (CV/100)^2)).
    #   IIV_Cl = 27.2% CV -> omega^2 = log(1 + 0.272^2) = 0.071375
    #   IIV_V1 = 7.93% CV -> omega^2 = log(1 + 0.0793^2) = 0.006269
    #   IIV_{Delta Cl} = 35% CV -> omega^2 = log(1 + 0.35^2) = 0.115558
    etalcl ~ log(1 + 0.272^2) # Table 3: IIV_Cl = 27.2% CV (RSE 13.9%); footnote b log(1 + CV^2)
    etalvc ~ log(1 + 0.0793^2) # Table 3: IIV_V1 = 7.93% CV (RSE 36.9%); footnote b log(1 + CV^2)
    etacov_form_fviii_rahfpfm_cl ~ log(1 + 0.35^2) # Table 3: IIV_{Delta Cl} = 35% CV (RSE 27.1%); footnote b log(1 + CV^2)

    # Inter-occasion variability on intravenous bioavailability F1 across the two
    # crossover periods ($OMEGA BLOCK(1) SAME).
    #   IOV_{F1} = 10.3% CV -> omega^2 = log(1 + 0.103^2) = 0.010553
    etaiov_fcentral_1 ~ log(1 + 0.103^2) # Table 3: IOV_{F1} = 10.3% CV (RSE 31.7%); footnote b log(1 + CV^2)
    etaiov_fcentral_2 ~ fixed(log(1 + 0.103^2)) # Table 3: shared IOV_{F1} variance on crossover period 2 ($OMEGA BLOCK(1) SAME)

    # Proportional residual error (Table 3 footnote c: CV% = sqrt(variance) * 100).
    propSd <- 0.0573; label("Proportional residual error SD (fraction)") # Table 3: eps_prop = 5.73% CV (RSE 6.84%); footnote c sqrt(variance)
  })

  model({
    # Occasion indicators for two-period crossover IOV on F1 (OCC = 0 removes IOV).
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_fcentral <- oc1 * etaiov_fcentral_1 + oc2 * etaiov_fcentral_2

    # Individual PK parameters. For rAHF-PFM (FORM_FVIII_RAHFPFM = 1), clearance
    # shifts by +47.8% with log-normal IIV on the fractional shift (35% CV), and
    # peripheral volume shifts by +86.6%.
    cl <- exp(lcl + etalcl) *
      (1 + cov_form_fviii_rahfpfm_cl * exp(etacov_form_fviii_rahfpfm_cl) * FORM_FVIII_RAHFPFM)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp) * (1 + cov_form_fviii_rahfpfm_vp * FORM_FVIII_RAHFPFM)
    fcentral <- exp(lfcentral + iov_fcentral)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment IV disposition; 10-min IV infusion duration is supplied via
    # the user's event table (dur / rate), not hardcoded in the structural model.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(central) <- fcentral

    # Chromogenic FVIII activity: dose in IU and central volume in dL yield IU/dL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
