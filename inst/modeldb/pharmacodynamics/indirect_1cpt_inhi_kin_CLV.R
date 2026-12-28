indirect_1cpt_inhi_kin_CLV <- function() {
  description <- "One compartment indirect response model with inhibition of kin."
  reference <- "nlmixr2lib template"
  units <- list(time = "time_unit", dosing = "dose_unit", concentration = "conc_unit/vol_unit")
  dosing <- c("depot", "central")
  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    depot = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    central = list(analyte = "drug", units = NA_character_, specimen = "plasma", verified = FALSE),
    effect = list(analyte = "response", units = NA_character_, specimen = "not applicable", verified = FALSE)
  )

  ini({
    lka  <- 0.45 ; label("Absorption rate; Ka (1/time_unit)")
    lvc  <- log(90) ; label("Central volume of distribution; Vc (vol_unit)")
    lcl <- 1 ; label("Clearance; Cl (vol_unit/time_unit)")
    lic50 <- 0.67; label("Drug concentration producing 50% of maximum inhibition at effect site; ic50 (conc_unit/vol_unit)")
    limax <- log(0.8); label("Maximum inhibitory factor attributed to drug; imax (unitless)")
    lkin <- 0.48; label("Zero-order rate constant for production of drug response (1/day)")
    lkout <- 0.34; label("First-order rate constant for loss of drug response (1/time_unit)")
    lfdepot <- 0.4; label("Bioavailability; F (fraction)")
    propSd <- 0.5 ; label("Proportional residual error (fraction)")
  })
  model({
    ka  <- exp(lka)
    vc  <- exp(lvc)
    cl  <- exp(lcl)
    ic50 <- exp(lic50)
    imax <- exp(limax)
    kin <- exp(lkin)
    kout <- exp(lkout)
    fdepot   <- exp(lfdepot)
    
    kel <- cl/vc
    
    d/dt(depot)      <- -ka*depot
    f(depot)         <- fdepot
    d/dt(central)    <- ka*depot -(kel)*central
    Cc <-  central/vc
    
    effect(0) <- kin/kout
    d/dt(effect) <- kin*(1-imax*Cc/(Cc + ic50)) - kout*effect
   
    Cc ~ prop(propSd)
  })
}
