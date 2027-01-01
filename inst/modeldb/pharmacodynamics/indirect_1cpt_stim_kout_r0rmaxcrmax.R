indirect_1cpt_stim_kout_r0rmaxcrmax <- function() {
  description <- "One compartment indirect response model with stimulation of kout."
  reference <- "nlmixr2lib template"
  units <- list(time = "time_unit", dosing = "dose_unit", concentration = "conc_unit/vol_unit")
  dosing <- c("depot", "central")
  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  paper_specific_parameters <- c("lslope_effect_initial", "leffect_crmax")

  compartmentData <- list(
    depot = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    central = list(analyte = "drug", units = NA_character_, specimen = "plasma", verified = FALSE),
    effect = list(analyte = "response", units = NA_character_, specimen = "not applicable", verified = FALSE)
  )

  ini({
    lka     <- 0.45 ; label("Absorption rate; Ka (1/time_unit)")
    lvc     <- 3.45 ; label("Central volume of distribution; Vc (vol_unit)")
    lcl     <- 0.85 ; label("Clearance; Cl (vol_unit/time_unit)")
    lrbase     <- 0.2  ; label("Baseline response prior to drug administration; R0 (not stated)")
    leffect_crmax   <- log(0.6) ; label("Lowest response, reached when the concentration is CRmax; Rmax (not stated)")
    lslope_effect_initial     <- 1.0  ; label("Magnitude of the initial slope of the response versus time curve at high concentration; |S1| (not stated)")
    lemax   <- 0.56 ; label("Maximum stimulatory factor attributed to drug; Emax (unitless)")
    lcrmax  <- 0.67 ; label("Plasma concentration of drug at the time of maximal response; CRmax (conc_unit/vol_unit)")
    lfdepot <- 0.4  ; label("Bioavailability; F (fraction)")
    propSd  <- 0.5  ; label("Proportional residual error (fraction)")
  })
  model({
    ka     <- exp(lka)
    vc     <- exp(lvc)
    cl     <- exp(lcl)
    rbase     <- exp(lrbase)
    effect_crmax   <- exp(leffect_crmax)
    slope_effect_initial     <- exp(lslope_effect_initial)
    emax   <- exp(lemax)
    crmax  <- exp(lcrmax)
    fdepot <- exp(lfdepot)
    
    kel <- cl/vc
    # Drug-free, the response rests at R0 = kin/kout. At high concentration
    # it first falls at kin*Emax, so |S1| = kin*Emax. It is lowest, Rmax,
    # when dR/dt = 0 at concentration CRmax:
    #   kin = kout*(1 + Emax*CRmax/(CRmax + EC50))*Rmax,
    # which gives EC50 below and needs R0/(1 + Emax) < Rmax < R0.
    kin <- slope_effect_initial/emax
    kout <- kin/rbase
    EC50 <- crmax*(effect_crmax*(1+emax)-rbase)/(rbase-effect_crmax)
    
    d/dt(depot)      <- -ka*depot
    f(depot)         <- fdepot
    d/dt(central)    <- ka*depot -(kel)*central
    Cc <-  central/vc
    
  
    effect(0) <- kin/kout
    d/dt(effect) <- kin - kout*(1+emax*Cc/(Cc + EC50))*effect
    
    
    Cc ~ prop(propSd)
  })
}
