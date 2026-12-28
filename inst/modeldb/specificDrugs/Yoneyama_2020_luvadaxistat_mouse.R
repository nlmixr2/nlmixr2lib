Yoneyama_2020_luvadaxistat_mouse <- function() {
  description <- "Preclinical (mouse, C57BL/6J). Mechanistic multilayer PK / target occupancy / PD model for oral luvadaxistat (TAK-831), a D-amino acid oxidase (DAAO) inhibitor (Yoneyama 2020). One-compartment plasma PK with first-order elimination and the oral dose entered directly into the plasma compartment (absorption not characterised; apparent CL/F and V/F per kg). Cerebellar DAAO occupancy follows mechanistic binding kinetics driven by the total plasma concentration (second-order association kon, first-order dissociation koff, maximum binding ratio BRmax), observed as the specifically bound PET-tracer surrogate PGM019260 in cerebellum, BLtr * (1 - TO). Cerebellar D-serine follows an indirect-response model with occupancy-dependent inhibition of its elimination, dPD/dt = Kin - Kout * (BRmax - Imax * TO) * PD with Kin = BL * Kout. Naive-pooled fit (no IIV) with a proportional residual error on each of the three readouts. Doses in mg/kg into central, plasma concentration in ng/mL."
  reference <- "Yoneyama T, Sato S, Sykes A, Fradley R, Stafford S, Bechar S, Howley E, Patel T, Tagawa Y, Moriwaki T, Asahi S. Mechanistic Multilayer Quantitative Model for Nonlinear Pharmacokinetics, Target Occupancy and Pharmacodynamics (PK/TO/PD) Relationship of D-Amino Acid Oxidase Inhibitor, TAK-831 in Mice. Pharm Res. 2020;37(8):164. doi:10.1007/s11095-020-02893-x"
  vignette <- "Yoneyama_2020_luvadaxistat"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ng/mL")

  # Cerebellar DAAO occupancy and cerebellar D-serine are specific to this
  # paper's PK/TO/PD layering and have no canonical compartment name.
  paper_specific_compartments <- c("occ_daao", "dserine")

  compartmentData <- list(
    central = list(
      analyte = "luvadaxistat",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Plasma PK compartment (Eq. 1). The oral dose is entered directly here because the absorption phase was not observed (first sample at 2 h); clearance and volume are apparent oral values per kg."
    ),
    occ_daao = list(
      analyte = "DAAO target occupancy by luvadaxistat",
      units = "fraction",
      specimen = "tissue",
      verified = TRUE,
      notes = "Fraction of cerebellar DAAO tracer-binding sites occupied by luvadaxistat (Eq. 2), bounded above by BRmax. No mass transfer to or from the plasma compartment, because the amount of target enzyme in cerebellum is small (Methods)."
    ),
    dserine = list(
      analyte = "D-serine",
      units = "nmol/g",
      specimen = "tissue",
      verified = TRUE,
      notes = "Endogenous D-serine concentration in cerebellum (Eq. 5). Starts at the baseline BL."
    )
  )

  population <- list(
    species = "mouse (C57BL/6J, male)",
    n_subjects = 260L,
    n_studies = 2L,
    age_range = "10-11 weeks (target-occupancy study)",
    weight_range = "30 +/- 10 g (target-occupancy study)",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = "Single oral luvadaxistat 0.3, 1, 3 or 10 mg/kg (or vehicle) in 1% Tween 80 / 0.5% methyl cellulose",
    regions = "Suven Life Sciences (India; target-occupancy study) and Takeda (Japan; D-serine study)",
    notes = "Destructive sampling, naive pooled analysis (Supplementary Table S1). PK/TO study: 5 groups (vehicle and 4 doses) x 6 times (2, 4, 6, 8, 10, 24 h) x n = 4 = 120 mice; plasma luvadaxistat and cerebellum / frontal-cortex PGM019260 sampled 20 min after an IV tracer dose of 60 ug/kg. PD study: 5 groups x 4 times (2, 6, 10, 24 h) x n = 7 = 140 mice; cerebellar D-serine. A separate [14C]-luvadaxistat brain-distribution study (28 mice, 23 +/- 5 g, 8 weeks) informed the mechanism but was not fitted. Plasma free fraction 0.077."
  )

  ini({
    # PK -- Table I (estimated first, then fixed for the TO and PD steps)
    lcl <- log(5.14); label("Apparent oral clearance CLp (L/h/kg)") # Table I 'CLp' = 5.14 L/h/kg (RSE 6.07%)
    lvc <- log(35.7); label("Apparent volume of distribution Vp (L/kg)") # Table I 'Vp' = 35.7 L/kg (RSE 9.75%)

    # Target occupancy -- Table I
    lkon_daao <- log(0.0372); label("Second-order association rate constant Kon of luvadaxistat to DAAO, total plasma concentration basis (mL/ng/h)") # Table I 'Kon' = 0.0372 mL/ng/h (RSE 8.68%)
    lkoff_daao <- log(0.113); label("First-order dissociation rate constant Koff from DAAO (1/h)") # Table I 'Koff' = 0.113 1/h (RSE 13.1%)
    lbmax_daao <- log(0.987); label("Maximum binding ratio BRmax, upper bound of DAAO occupancy (fraction)") # Table I 'BRmax' = 0.987 (RSE 0.579%)
    lrbase_tracer <- fixed(log(21.6)); label("Baseline specifically bound tracer PGM019260 in cerebellum BLtr (ng/g)") # Table I 'BLtr' = 21.6 ng/g, Fix (grand mean of the vehicle group)
    fu <- fixed(0.077); label("Free fraction of luvadaxistat in mouse plasma fp (fraction)") # Methods text after Eq. 6: fp = 0.077; used only in the in vivo Kd of Eq. 4

    # D-serine PD -- Table I
    lrbase_dserine <- log(3.48); label("Baseline cerebellar D-serine concentration BL (nmol/g)") # Table I 'BL' = 3.48 nmol/g (RSE 5.06%)
    lkout <- log(1.32); label("First-order elimination rate constant of cerebellar D-serine Kout (1/h)") # Table I 'Kout' = 1.32 1/h (RSE 11.3%)
    limax <- log(0.877); label("Maximum inhibitory effect of occupancy on Kout Imax (fraction)") # Table I 'Imax' = 0.877 (RSE 2.42%)

    # Residual error -- Table I, proportional for each readout
    propSd <- 0.540; label("Proportional residual error, plasma luvadaxistat (fraction)") # Table I PK 'residual error' = 54.0% (RSE 15.2%)
    propSd_tracer <- 0.416; label("Proportional residual error, cerebellar specifically bound tracer (fraction)") # Table I TO 'residual error' = 41.6% (RSE 22.4%)
    propSd_dserine <- 0.344; label("Proportional residual error, cerebellar D-serine (fraction)") # Table I PD 'residual error' = 34.4% (RSE 15.8%)
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    kel <- cl / vc

    kon_daao <- exp(lkon_daao)
    koff_daao <- exp(lkoff_daao)
    bmax_daao <- exp(lbmax_daao)
    rbase_tracer <- exp(lrbase_tracer)

    rbase_dserine <- exp(lrbase_dserine)
    kout <- exp(lkout)
    imax <- exp(limax)
    kin <- rbase_dserine * kout # Eq. 6

    # In vivo equilibrium dissociation constant on the unbound basis (Eq. 4);
    # 0.23 ng/mL in the Discussion.
    kd_daao <- koff_daao / kon_daao * fu

    # Plasma concentration: (mg/kg) / (L/kg) = mg/L; x 1000 = ng/mL
    Cc <- central / vc * 1000

    d/dt(central) <- -kel * central # Eq. 1
    d/dt(occ_daao) <- kon_daao * (bmax_daao - occ_daao) * Cc - koff_daao * occ_daao # Eq. 2
    d/dt(dserine) <- kin - kout * (bmax_daao - imax * occ_daao) * dserine # Eq. 5 (Supplementary Eq. 5 form, with the PD factor)
    dserine(0) <- rbase_dserine

    # Specifically bound tracer in cerebellum (Eq. 3)
    tracer <- rbase_tracer * (1 - occ_daao)

    Cc ~ prop(propSd)
    tracer ~ prop(propSd_tracer)
    dserine ~ prop(propSd_dserine)
  })
}
