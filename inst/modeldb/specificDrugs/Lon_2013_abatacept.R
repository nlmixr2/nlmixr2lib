Lon_2013_abatacept <- function() {
  description <- paste(
    "Population PK/PD/disease-progression model for abatacept (CTLA-4Ig",
    "Fc-fusion) in male Lewis rats with collagen-induced arthritis (Lon",
    "2013). PK: two compartments with linear elimination and short-term",
    "zero-order SC absorption. Disease: absolute hind-paw area (paw_area,",
    "mm^2) grows at a zero-order natural rate from collagen induction; from",
    "the onset time tonset an indirect-response edema production",
    "(kin(t) + kin0), with kin(t) declining first-order from kin0, is",
    "inhibited by plasma abatacept (Imax / IC50) and edema is lost",
    "first-order (kout). Time is days since collagen induction (day 0), so",
    "the event table must start at time 0; treatment in the paper began on",
    "day 21."
  )
  reference <- "Lon HK, Liu D, DuBois DC, Almon RR, Jusko WJ. Modeling pharmacokinetics/pharmacodynamics of abatacept and disease progression in collagen-induced arthritic rats: a population approach. J Pharmacokinet Pharmacodyn. 2013;40(6):701-712. doi:10.1007/s10928-013-9341-1"
  vignette <- "Lon_2013_abatacept"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "umol/L (Cc); paw_area in mm^2"
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. The PK entries were derived mechanically
  # (verified = FALSE); the disease-progression entries were checked
  # against Lon 2013 Eqs. 4-5 and Table 2.
  compartmentData <- list(
    depot = list(analyte = "abatacept", units = "mg", specimen = "administration site", verified = FALSE),
    central = list(analyte = "abatacept", units = "mg", specimen = "plasma", verified = FALSE),
    peripheral1 = list(analyte = "abatacept", units = "mg", specimen = "plasma", verified = FALSE),
    kprod = list(
      analyte = "time-declining paw-edema production rate kin(t)",
      units = "mm^2/day",
      specimen = "not applicable",
      verified = TRUE
    ),
    paw_area = list(
      analyte = "hind-paw size (sum of paw and ankle areas of one hind foot)",
      units = "mm^2 (arthritic hind paw, digital caliper)",
      specimen = "tissue",
      verified = TRUE
    )
  )
  # kprod is the empirical, first-order-declining production rate kin(t) of
  # Lon 2013 Eq. 5 carried as an ODE state; it is a latent bookkeeping
  # state, not a biological matrix.
  paper_specific_compartments <- c("kprod", "paw_area")
  paper_specific_parameters <- c(
    "lr_paw_area",
    "ltonset"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Lon 2013 reports PK parameters normalized to body weight (CL, CLD in mL/day/kg; V1, V2 in mL/kg). WT is used here to scale those to absolute units (mL/day and mL) for a dose given in mg. The study enrolled male Lewis rats weighing 150-175 g at arrival; no individual body-weight covariate effect was modeled in the source.",
      source_name = "WT"
    )
  )

  population <- list(
    n_subjects = 23L,
    n_studies = 1L,
    species = "Male Lewis rat (Rattus norvegicus), collagen-induced arthritis (CIA) model",
    age_range = "6-9 weeks old at arrival; dosing initiated on day 21 post-collagen induction",
    weight_range = "150-175 g at arrival",
    sex_female_pct = 0,
    disease_state = "Collagen-induced arthritis (CIA) with paw swelling >= 50% increase in one or two hind paws by day 20 post-induction",
    dose_range = "10 mg/kg IV single dose (n=5); 20 mg/kg SC single dose (n=6); 20 mg/kg SC on day 21 followed by 10 mg/kg SC on days 23, 25, 27, 29 (n=6)",
    regions = "United States (University at Buffalo)",
    notes = "Fifty male Lewis rats purchased; 23 arthritic rats with >=50% paw-swelling response were randomized to vehicle (single n=3, multiple n=3), IV 10 mg/kg (n=5), SC single 20 mg/kg (n=6), or SC multiple (n=6). Seventeen abatacept-treated rats contributed to the population PK fit; all 23 (vehicle and abatacept) contributed to the paw-edema disease-progression fit, which used arthritic-paw measurements only. Plasma abatacept was quantified by sCTLA-4 ELISA (LLOQ 0.16 ng/mL, inter-day CV ~15%); paw edema was the sum of paw and ankle areas of a hind foot measured with digital calipers from day 0. Per Lon 2013 Methods (Animals, Experimental Design, Pharmacodynamics and Disease Progression Model)."
  )

  ini({
    # Molecular weight used to convert mg/mL in the central compartment to the
    # umol/L reporting units of Lon 2013. The paper reports concentrations in
    # umol/L (Table 1 epsilon2 = 0.0365 umol/L; IC50 = 0.731 umol/L "circa
    # 67.3 ug/mL" in the Discussion), which corresponds to MW ~92000 g/mol for
    # abatacept and matches the Orencia label value of ~92,300 Da. The MW is
    # not stated explicitly in the paper; it is used here only for unit
    # conversion and is declared fixed.
    mw_abatacept <- fixed(92000); label("Molecular weight of abatacept (g/mol)") # Lon 2013 Discussion: "IC50 value (0.731 umol/L, circa 67.3 ug/mL)" implies MW ~92 kDa

    # Structural PK parameters - Lon 2013 Table 1 final estimates.
    # Body-weight-normalized: CL and CLD in mL/day/kg; V1 and V2 in mL/kg.
    # Scaled to absolute units inside model() by multiplying by WT (kg).
    lcl     <- log(21.8);  label("Clearance CL normalized to body weight (mL/day/kg)")               # Lon 2013 Table 1: CL = 21.8 mL/day/kg (%RSE 6.70)
    lvc     <- log(69.5);  label("Central compartment volume V1 normalized to body weight (mL/kg)")  # Lon 2013 Table 1: V1 = 69.5 mL/kg (%RSE 21.6)
    lq      <- log(27.5);  label("Distributional clearance CLD normalized to body weight (mL/day/kg)") # Lon 2013 Table 1: CLD = 27.5 mL/day/kg (%RSE 10.3)
    lvp     <- log(61.9);  label("Peripheral compartment volume V2 normalized to body weight (mL/kg)") # Lon 2013 Table 1: V2 = 61.9 mL/kg (%RSE 9.00)
    lfdepot <- log(0.592); label("SC bioavailability F (fraction)")                                    # Lon 2013 Table 1: F = 59.2% (%RSE 9.20)
    ld1    <- log(2.67);  label("SC zero-order input duration tau (day)")                            # Lon 2013 Table 1: tau = 2.67 day (%RSE 7.80)

    # Inter-individual variability. Lon 2013 Methods: "inter-animal variability
    # of the parameters was modeled with an exponential function" (theta_i =
    # theta * exp(eta_i)). Table 1 reports IIV as mean % with %RSE, taken as
    # the CV% of the log-normal distribution; omega^2 = log(CV^2 + 1).
    # CL IIV 9.67% -> omega^2 = log(0.0967^2 + 1) = 0.009307
    # V1 IIV 56.2% -> omega^2 = log(0.562^2 + 1)  = 0.274478
    etalcl ~ 0.009307     # Lon 2013 Table 1: IIV on CL = 9.67% (%RSE 47.2)
    etalvc ~ 0.274478     # Lon 2013 Table 1: IIV on V1 = 56.2% (%RSE 70.3)

    # Residual error - Lon 2013 Table 1 reports a combined proportional +
    # additive model. Proportional epsilon1 is reported as a percent (16.1%,
    # used as fraction 0.161). Additive epsilon2 is reported directly in
    # umol/L (0.0365 umol/L) - the paper's concentration unit.
    propSd  <- 0.161;  label("Proportional residual error (fraction)")                   # Lon 2013 Table 1: epsilon1 = 16.1% (%RSE 28.0)
    addSd   <- 0.0365; label("Additive residual error (umol/L)")                         # Lon 2013 Table 1: epsilon2 = 0.0365 umol/L (%RSE 45.0)

    # Disease progression - Lon 2013 Table 2 final estimates (fitted with the
    # Table 1 PK estimates fixed). Time is days since collagen induction.
    ltonset     <- log(14.3);     label("Time of arthritis onset tonset (day)")                                  # Lon 2013 Table 2: tonset = 14.3 day (%RSE 0.800)
    lkout       <- log(0.221);    label("First-order loss rate constant of paw edema kout (1/day)")              # Lon 2013 Table 2: kout = 0.221 1/day (%RSE 7.30)
    lkdeg       <- fixed(log(0.128)); label("First-order loss rate constant of edema production Rdeg (1/day)")   # Lon 2013 Table 2: Rdeg = 0.128 1/day FIX (from the etanercept study, ref. 13)
    lr_paw_area <- log(0.520);    label("Zero-order natural paw growth rate kgrow (mm^2/day)")                   # Lon 2013 Table 2: kgrow = 0.520 mm^2/day (%RSE 11.6)
    limax       <- log(0.161);    label("Maximum fractional inhibition of edema production by abatacept Imax (unitless)") # Lon 2013 Table 2: Imax = 0.161 (%RSE 64.0)
    lic50       <- log(0.731);    label("Abatacept concentration producing 50% of Imax, IC50 (umol/L)")          # Lon 2013 Table 2: IC50 = 0.731 umol/L (%RSE 131.7)
    lkin        <- log(18.6);     label("Paw-edema production rate kin0 at tonset (mm^2/day)")                   # Lon 2013 Table 2: kin0 = 18.6 mm^2/day (%RSE 7.80)
    lrbase      <- log(55.4);     label("Hind-paw area on day 0 Paw0 (mm^2)")                                    # Lon 2013 Table 2: Paw0 = 55.4 mm^2 (%RSE 1.50)

    # Disease IIV, exponential (Lon 2013 Methods), Table 2 IIV column read as
    # CV% of the log-normal distribution, omega^2 = log(CV^2 + 1) as for the
    # PK block above. No IIV on tonset, Rdeg, Imax or IC50 (Results).
    etalr_paw_area ~ 0.335158    # Lon 2013 Table 2: IIV on kgrow = 63.1% (%RSE 50.8)
    etalkout       ~ 0.00408763  # Lon 2013 Table 2: IIV on kout = 6.40% (%RSE 45.0)
    etalkin        ~ 0.0322358   # Lon 2013 Table 2: IIV on kin0 = 18.1% (%RSE 36.3)
    etalrbase      ~ 0.00242754  # Lon 2013 Table 2: IIV on Paw0 = 4.93% (%RSE 68.7)

    propSd_paw_area <- 0.0569; label("Proportional residual error on paw area (fraction)") # Lon 2013 Table 2: epsilon = 5.69% (%RSE 14.6)
  })

  model({
    # Individual PK parameters. CL, CLD, V1, V2 are scaled from body-weight-
    # normalized (per-kg) values to absolute (mL/day and mL) using WT (kg).
    cl     <- exp(lcl + etalcl) * WT
    vc     <- exp(lvc + etalvc) * WT
    q      <- exp(lq)           * WT
    vp     <- exp(lvp)          * WT
    fdepot <- exp(lfdepot)
    d1    <- exp(ld1)

    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # Short-term zero-order SC absorption. A dose to 'depot' releases drug
    # into 'central' at a constant bioavailable rate of F * Dose / tau for
    # a duration of tau (Lon 2013 Eq. 3). podo0(depot) returns the prescribed
    # dose of the most recent depot dose and tad0(depot) the time since that
    # dose; both are 0 (not NA) before any depot dose, so kzero is 0 for a
    # subject dosed only IV. After tau, kzero drops to zero and any residual
    # (1 - F) * Dose stays in depot as the un-absorbed fraction. IV doses are
    # given to 'central' and bypass this mechanism.
    kzero <- fdepot * podo0(depot) / d1
    if (tad0(depot) > d1) kzero <- 0.0

    d/dt(depot)       <- -kzero
    d/dt(central)     <-  kzero - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-          k12 * central - k21 * peripheral1

    # Concentration: dose in mg and vc in mL give central/vc in mg/mL = g/L.
    # Convert to umol/L by dividing by MW (g/mol) and multiplying by 1e6
    # (mol -> umol). Matches the units of propSd / addSd in ini() and the
    # values in Lon 2013 Table 1.
    Cc <- (central / vc) * 1e6 / mw_abatacept

    # Disease progression (Lon 2013 Eqs. 4-5). t is days since collagen
    # induction. Before tonset the paw only grows (kgrow); from tonset the
    # edema production (kin(t) + kin0) is switched on, kin(t) declines
    # first-order at Rdeg from kin(tonset) = kin0, abatacept inhibits the
    # whole production term, and kout acts on the whole paw area. The sum
    # (kin(t) + kin0) is as printed in Eq. 4: it leaves a residual
    # production kin0 after remission, and it reproduces the Discussion's
    # typical control peak of ~120 mm^2 near day 21.
    tonset     <- exp(ltonset)
    kout       <- exp(lkout + etalkout)
    kdeg       <- exp(lkdeg)
    r_paw_area <- exp(lr_paw_area + etalr_paw_area)
    imax       <- exp(limax)
    ic50       <- exp(lic50)
    kin        <- exp(lkin + etalkin)
    rbase      <- exp(lrbase + etalrbase)

    onset <- 0
    if (t >= tonset) onset <- 1
    inh <- imax * Cc / (ic50 + Cc)

    kprod(0)    <- kin
    paw_area(0) <- rbase
    d/dt(kprod)    <- -onset * kdeg * kprod
    d/dt(paw_area) <- r_paw_area + onset * ((kprod + kin) * (1 - inh) - kout * paw_area)

    Cc ~ add(addSd) + prop(propSd)
    paw_area ~ prop(propSd_paw_area)
  })
}
