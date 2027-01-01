PK_1cmt_tmdd_qss <- function() {
  description <- "One-compartment TMDD archetype, quasi-steady-state (QSS) approximation (Gibiansky et al. 2008)"
  reference <- "Gibiansky L, Gibiansky E, Kakkar T, Ma P. Approximations of the target-mediated drug disposition model and identifiability of model parameters. J Pharmacokinet Pharmacodyn. 2008;35(5):573-591. doi:10.1007/s10928-008-9102-8"
  vignette <- "tmdd_archetypes"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  paper_specific_parameters <- c("lrbase_target")

  compartmentData <- list(
    depot = list(analyte = "drug", units = "mg", specimen = "administration site", verified = FALSE),
    central = list(analyte = "drug", units = "mg", specimen = "plasma", verified = FALSE),
    target_total = list(analyte = "drug", units = "mg", specimen = "tissue", verified = FALSE)
  )

  covariateData <- list()

  population <- list(
    n_subjects = NA_integer_,
    notes = paste(
      "Generic TMDD QSS archetype; initial values are plausible mAb-scale defaults, not fit to a specific dataset.",
      "Drug and target are carried as concentrations in mg/L so the QSS binding relation (Kss in mg/L) is",
      "unit-consistent without a molecular-weight conversion. The central-compartment state holds the total",
      "drug amount (Atot = free + bound); the observed Cc is total drug concentration."
    )
  )

  ini({
    # Drug disposition
    lka     <- log(0.3);  label("Absorption rate (1/day)")                                # Generic mAb-scale default (cf. Davda 2014 Table 3)
    lfdepot <- log(0.7);  label("Extravascular bioavailability (fraction)")                # Generic mAb-scale default
    lcl     <- log(0.2);  label("Linear (non-specific) clearance (L/day)")                # Gibiansky 2008 Eq 8 (k_el * V); generic mAb-scale default
    lvc     <- log(3);    label("Central volume of distribution (L)")                     # Gibiansky 2008 Eq 8 (V); generic mAb-scale default

    # Target turnover
    lrbase_target     <- log(0.1);  label("Baseline total target concentration (mg/L)")             # Gibiansky 2008 Eq 9 (R_tot(0) = ksyn/kdeg); generic TMDD default
    lkdeg   <- log(0.1);  label("Free target first-order degradation rate (1/day)")     # Gibiansky 2008 Eq 9 (k_deg)
    lkint   <- log(1);    label("Drug-target complex internalization rate (1/day)")     # Gibiansky 2008 Eq 9 (k_int)

    # Binding (QSS)
    lkss    <- log(1.1);  label("Steady-state binding constant; Kss = (koff + kint)/kon (mg/L)")  # Gibiansky 2008 Eq 7 (Kss)

    # IIV (generic archetype; single eta on each of CL, Vc, Ka)
    etalcl ~ 0.09
    etalvc ~ 0.09
    etalka ~ 0.25

    propSd <- 0.15; label("Proportional residual error (fraction)")
  })

  model({
    # Individual drug-disposition parameters
    ka   <- exp(lka + etalka)
    fdep <- exp(lfdepot)
    cl   <- exp(lcl + etalcl)
    vc   <- exp(lvc + etalvc)
    kel  <- cl / vc

    # Target-turnover and binding parameters
    rbase_target   <- exp(lrbase_target)
    kdeg <- exp(lkdeg)
    kint <- exp(lkint)
    kss  <- exp(lkss)
    ksyn <- kdeg * rbase_target  # steady-state relation: total_target(0) = T0

    # Initial conditions
    target_total(0) <- rbase_target

    # QSS relation (Gibiansky 2008 Eq 7): solve Ctot = Cfree + complex, where
    #   complex = total_target * Cfree / (Kss + Cfree).
    # central is the total-drug amount in the central compartment (Atot),
    # so ctot = Atot / Vc.
    Cc_total    <- central / vc
    disc    <- Cc_total - target_total - kss
    Cc_unbound   <- 0.5 * (disc + sqrt(disc * disc + 4 * kss * Cc_total))
    complex <- target_total * Cc_unbound / (kss + Cc_unbound)

    # Reported concentration is total drug (common mAb assay).
    Cc <- Cc_total

    # Gibiansky 2008 Eq 8-9 (QSS state equations)
    d/dt(depot)        <- -ka * depot
    d/dt(central)      <-  ka * depot - kel * Cc_unbound * vc - kint * complex * vc
    d/dt(target_total) <-  ksyn - kdeg * (target_total - complex) - kint * complex

    f(depot) <- fdep

    Cc ~ prop(propSd)
  })
}
