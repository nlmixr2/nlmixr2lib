Taylor_2021_methotrexate_mouse_ko <- function() {
  description <- "Preclinical (mouse). One-compartment first-order subcutaneous-absorption popPK model for low-dose methotrexate in the Slco1b2 knockout (KO) stratum of male DBA1/J mice with collagen-induced arthritis; estimated in MW/Pharm from a human MTX template scaled to the mouse. Companion files Taylor_2021_methotrexate_mouse_wt.R and Taylor_2021_methotrexate_mouse_het.R carry the wild-type and heterozygous strata of the same Slco1b2 (orthologue of human SLCO1B1 rs4149056) genotype-guided dosing study; the KO stratum has roughly 3-fold lower clearance and 2.3-fold higher exposure than WT, modelling the loss-of-transporter-function phenotype (Taylor 2021)"
  reference <- paste(
    "Taylor ZL, Thompson LE, Bear H, Mizuno T, Vinks AA, Ramsey LB. (2021).",
    "Toward pharmacogenetic SLCO1B1-guided dosing of methotrexate in arthritis",
    "using a murine Slco1b2 knockout model.",
    "Clin Transl Sci 14(6):2267-2277.",
    "doi:10.1111/cts.13086.",
    sep = " "
  )
  vignette <- "Taylor_2021_methotrexate_mouse"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Plasma MTX was quantified by HPLC and reported in
  # micromolar (uM) throughout Taylor 2021, so the amount unit that pairs with
  # the published V (L) and CL (L/h) is umol (Cc = central / vc gives uM).
  compartmentData <- list(
    depot = list(analyte = "methotrexate", units = "umol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "methotrexate", units = "umol", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "mouse (DBA1/J, male), Slco1b2 knockout",
    n_subjects = 17,
    age_range = "7-15 weeks",
    weight_range = "approx. 27-33 g (implied by reported dose, CL and AUC)",
    disease_state = "collagen-induced arthritis",
    dose_range = "2 mg/kg methotrexate subcutaneous, 3 times weekly",
    notes = "Uniform-dose (2 mg/kg) PK stratum, Taylor 2021 Table S1. Slco1b2 is the murine orthologue of human SLCO1B1; the KO stratum models the loss-of-transporter-function phenotype (decreased hepatic uptake), giving ~3-fold lower clearance and ~2.3-fold higher exposure than WT. A 60% dose reduction (0.8 mg/kg) achieved WT-equivalent exposure. Separate single-dose PK studies informed the base mouse model; treated-mouse day-35 samples were fit by a-priori Bayesian estimation."
  )

  ini({
    # Structural parameters. Methotrexate molar mass 454.44 g/mol.
    # ka is not reported anywhere on disk (the authors tabulate only CL and V,
    # Table S1); digitised by the maintainers from the absorption phase of
    # Figure 1a (tmax approx. 0.2-0.25 h). ka does not affect AUC, the paper's
    # primary exposure output (AUC = dose / CL). Held fixed and shared across
    # genotype strata (absorption was not genotype-specific in the reporting).
    lka <- fixed(log(8)); label("Absorption rate constant (1/h)") # Figure 1a absorption phase (maintainer-digitised); uM profile peaks ~0.2-0.25 h
    lcl <- log(0.021); label("Clearance (L/h)") # Table S1, KO column: 0.021 L/h
    lvc <- log(0.012); label("Central volume of distribution (L)") # Table S1, KO column: 0.012 L

    # IIV encoded from the between-mouse SDs of the individual Bayesian
    # estimates reported as mean (SD) in Table S1 (the SDs the authors used for
    # the +/-2SD population bands in Figure 1a). Log-normal: omega^2 =
    # log(CV^2 + 1). KO CL CV = 0.004/0.021 = 19.0%; KO V CV = 0.001/0.012 = 8.3%.
    etalcl ~ 0.0356 # Table S1 KO 'Clearance' mean (SD) = 0.021 (0.004) -> CV 19.0%
    etalvc ~ 0.0069 # Table S1 KO 'Volume of Distribution' mean (SD) = 0.012 (0.001) -> CV 8.3%

    # No residual-error model reported. Proportional residual fixed to the HPLC
    # intra-day precision (9.7%, Methods 'Methotrexate measurement') as a
    # measurement-error surrogate.
    propSd <- fixed(0.097); label("Proportional residual error (fraction)") # Methods: HPLC intra-day precision 9.7%
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
