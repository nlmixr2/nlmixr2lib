indirect_circ_1cpt_stim_kin_kin_t <- function() {
  description <- "One compartment indirect response model with stimulation of kin and circadian kin_t. Parameterized using rate constants."
  reference <- "nlmixr2lib template"
  units <- list(time = "time_unit", dosing = "dose_unit", concentration = "conc_unit/vol_unit")
  dosing <- c("depot", "central")
  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  paper_specific_parameters <- c("lrbase_mesor")

  compartmentData <- list(
    depot = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    central = list(analyte = "drug", units = NA_character_, specimen = "plasma", verified = FALSE),
    effect = list(
      analyte = "stimulated kin and circadian kin_t",
      units = NA_character_,
      specimen = "not applicable",
      verified = FALSE
    )
  )

  ini({
    lka  <- 0.45 ; label("Absorption rate; Ka (1/time_unit)")
    lvc  <- 3.45 ; label("Central volume of distribution; Vc (vol_unit)")
    lkel <- 0.534; label("elimination rate (1/day)")
    lrbase_mesor  <- 0.62; label ("Mean Baseline for drug response (mesor); Rm (not stated)")
    lra  <- log(0.46); label ("Amplitude of drug response; Ra (not stated)")
    ltacro  <- 0.62; label ("peak time (Acrophase); Tz (time_unit)")
    lec50 <- 0.67; label("Drug concentration producing 50% of maximum stimulation at effect site; ec50 (conc_unit/vol_unit)")
    lemax <- 0.85; label("Maximum effect attributed to drug; emax (unitless)")
    lkout <- 0.34; label("First-order rate constant for loss of drug response (1/time_unit)")
    lfdepot <- 0.4; label("Bioavailability; F (fraction)")
    propSd <- 0.5 ; label("Proportional residual error (fraction)")
  })
  model({
    vc  <- exp(lvc)
    ka  <- exp(lka)
    kel <- exp(lkel)
    rbase_mesor <- exp(lrbase_mesor)
    ra <- exp(lra)
    tacro <- exp(ltacro)
    ec50 <- exp(lec50)
    emax <- exp(lemax)
    kout <- exp(lkout)
    fdepot   <- exp(lfdepot)
    
    kin_t <- kout*rbase_mesor+kout*ra*cos(0.2616*(t-tacro))-0.2616*ra*sin(0.2616*(t-tacro))
    Cc <-  central/vc
    
    d/dt(depot)      <- -ka*depot
    f(depot)         <- fdepot
    d/dt(central)    <- ka*depot -kel*central
    # Baseline at t = 0, where rxode2 starts when record times are positive. A negative
    # first time, or rxSetIni0(FALSE), starts at the first record, off the baseline phase.
    effect(0) <- rbase_mesor + ra*cos(0.2616*(0 - tacro))
    d/dt(effect) <- kin_t*(1+emax*Cc/(Cc + ec50)) - kout*effect
    
    Cc ~ prop(propSd)
  })
}
