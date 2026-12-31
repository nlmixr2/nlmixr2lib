PK_2cmt_transit_mm_des <- function() {
  description <- "Two-compartment PK model with a ten-compartment transit absorption chain and Michaelis-Menten elimination, using differential equations"
  reference <- "nlmixr2lib template"
  units <- list(time = "time_unit", dosing = "dose_unit", concentration = "conc_unit/vol_unit")
  dosing <- c("depot", "central")
  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  paper_specific_parameters <- c("lktr10")

  compartmentData <- list(
    depot = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    transit1 = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    transit2 = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    transit3 = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    transit4 = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    transit5 = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    transit6 = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    transit7 = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    transit8 = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    transit9 = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    transit10 = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    central = list(analyte = "drug", units = NA_character_, specimen = "plasma", verified = FALSE),
    peripheral1 = list(analyte = "drug", units = NA_character_, specimen = "plasma", verified = FALSE)
  )

  ini({
    lka <- 0.45 ; label("Absorption rate; Ka (1/time_unit)")
    lktr_transit1 <- c(0, 0.05);  label("Transit rate constant 1 (1/time_unit)")
    lktr_transit2 <- c(0, 0.05);  label("Transit rate constant 2 (1/time_unit)")
    lktr_transit3 <- c(0, 0.05);  label("Transit rate constant 3 (1/time_unit)")
    lktr_transit4 <- c(0, 0.05);  label("Transit rate constant 4 (1/time_unit)")
    lktr_transit5 <- c(0, 0.05);  label("Transit rate constant 5 (1/time_unit)")
    lktr_transit6 <- c(0, 0.05);  label("Transit rate constant 6 (1/time_unit)")
    lktr_transit7 <- c(0, 0.05);  label("Transit rate constant 7 (1/time_unit)")
    lktr_transit8 <- c(0, 0.05);  label("Transit rate constant 8 (1/time_unit)")
    lktr_transit9 <- c(0, 0.05);  label("Transit rate constant 9 (1/time_unit)")
    lktr10 <- c(0, 0.05); label("Transit rate constant 10 (1/time_unit)")
    lvmax <- 0.04
    label("Maximum target-mediated rate of elimination Vmax (mg/L/day)")
    lkm <- 0.01
    label("Michaelis-Menten constant (mg/L)")
    lvc <- 3
    label("central volume of distribution; Vc (vol_unit)")
    lvp <- 5
    label("Peripheral volume of distribution; Vp (vol_unit)")
    lq <- 0.1
    label("Intercompartmental clearance; Q (vol_unit/time_unit)")
    propSd <- c(0, 0.5)
    label("Proportional residual error (fraction)")

  })
  model({
    ka <- exp(lka)
    ktr_transit1 <- exp(lktr_transit1)
    ktr_transit2 <- exp(lktr_transit2)
    ktr_transit3 <- exp(lktr_transit3)
    ktr_transit4 <- exp(lktr_transit4)
    ktr_transit5 <- exp(lktr_transit5)
    ktr_transit6 <- exp(lktr_transit6)
    ktr_transit7 <- exp(lktr_transit7)
    ktr_transit8 <- exp(lktr_transit8)
    ktr_transit9 <- exp(lktr_transit9)
    ktr10 <- exp(lktr10)
    km   <- exp(lkm)
    vmax <- exp(lvmax)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    k12 <- q/vc
    k21 <- q/vp
    d/dt(depot) <- -ka*depot
    d/dt(transit1) <- ka * depot - ktr_transit1 * transit1
    d/dt(transit2) <- ktr_transit1 * transit1 - ktr_transit2 * transit2
    d/dt(transit3) <- ktr_transit2 * transit2 - ktr_transit3 * transit3
    d/dt(transit4) <- ktr_transit3 * transit3 - ktr_transit4 * transit4
    d/dt(transit5) <- ktr_transit4 * transit4 - ktr_transit5 * transit5
    d/dt(transit6) <- ktr_transit5 * transit5 - ktr_transit6 * transit6
    d/dt(transit7) <- ktr_transit6 * transit6 - ktr_transit7 * transit7
    d/dt(transit8) <- ktr_transit7 * transit7 - ktr_transit8 * transit8
    d/dt(transit9) <- ktr_transit8 * transit8 - ktr_transit9 * transit9
    d/dt(transit10) <- ktr_transit9 * transit9 - ktr10 * transit10
    d/dt(central) <- ktr10 * transit10 - (vmax/(km + central/vc)) *
      central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    Cc <- central/vc
    Cc ~ prop(propSd)
  })
}
