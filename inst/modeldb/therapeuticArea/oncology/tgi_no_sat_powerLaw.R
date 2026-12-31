tgi_no_sat_powerLaw <- function() {
  description <- "One compartment TGI model with with exponential tumor growth, without saturation."
  reference <- "nlmixr2lib template"
  units <- list(time = "time_unit", dosing = "dose_unit", concentration = "conc_unit/vol_unit")
  dosing <- c("depot", "central")
  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  paper_specific_parameters <- c("lkgl")

  compartmentData <- list(
    depot = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    central = list(analyte = "drug", units = NA_character_, specimen = "plasma", verified = FALSE),
    tumor_size = list(analyte = "tumour cells", units = NA_character_, specimen = "not applicable", verified = FALSE)
  )

  ini({
    lrbase <- 0.8; label("Initial tumor size; TS0 (not stated)")
    lka <- 0.45 ; label("Absorption rate (1/time_unit)")
    lcl <- 1 ; label("Clearance; CL (vol_unit/time_unit)")
    lvc  <- 3.45 ; label("Central volume of distribution (vol_unit)")
    lpow_tumor_growth <- log(0.95); label("proliferative cells as a fraction of the full tumor volume; gamma (fraction)")
    lkgl <- 0.7; label("Zero-order linear growth rate; tumor size/time_unit (not stated)")
    lkge <- 0.7; label("First-order exponential growth rate (1/time_unit)")
    propSd <- 0.5 ; label("PK proportional residual error (fraction)")
    propSd_tumor_size <- 0.5 ; label("Tumor size proportional residual error (fraction)")
    addSd_tumor_size <- 30 ; label("Tumor size additive residual error; tumor volume (vol_unit)")
  })
  model({
    rbase <- exp(lrbase)
    ka <- exp(lka)
    cl <- exp(lcl)
    vc  <- exp(lvc)
    pow_tumor_growth<- exp(lpow_tumor_growth)
    kge <- exp(lkge)
    kgl <- exp(lkgl)
    
    kel <- cl / vc
    tumor_size(0) <- rbase
    
    d/dt(depot) <- -ka*depot
    d/dt(central) <- ka*depot-kel*central
    d/dt(tumor_size) <- kge*tumor_size^pow_tumor_growth
    
    Cc <- central / vc
    Cc ~ prop(propSd)
    tumor_size ~ prop(propSd_tumor_size) + add(addSd_tumor_size)
  })
}
