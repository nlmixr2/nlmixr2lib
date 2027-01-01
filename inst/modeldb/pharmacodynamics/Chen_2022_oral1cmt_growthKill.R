Chen_2022_oral1cmt_growthKill <- function() {
  description <- "Methodology reference. Preclinical (mouse, simulated). Data-generating PK/PD model of Chen 2022, the simulation study that proposes the area under the effect curve (AUEC) as an efficacy predictor for anti-infectives. There is no molecule and there are no real animals: a hypothetical oral anti-infective given to 0.025 kg mice follows a one-compartment model with first-order absorption (ka 1 1/h, CL/F 1.28 L/h/kg, V/F 5.6 L/kg, ~20% CV IIV on each); the pathogen load grows logistically (net growth rate 0.3 1/h) towards a carrying capacity of 10^20 from an initial load of 10^6, and is depleted by a sigmoid-Emax first-order kill (Emax 1.5 1/h = 5 x the growth rate, EC50 24 ng/mL with 20% IIV, Hill 1). A cumulative state integrates the in vitro concentration-effect curve evaluated at the in vivo concentration (paper Eq. 3), from which the AUEC24 index is taken over a window. Typical values are the base scenario (scenario 1); the other Table 1 scenarios change EC50, Hill, Emax and the in vitro EC50/Hill. No residual error (the authors simulated without it)."
  reference <- paste(
    "Chen C, Lavezzi SM, Iavarone L. The area under the effect curve as an",
    "efficacy determinant for anti-infectives. CPT Pharmacometrics Syst",
    "Pharmacol. 2022;11(8):1029-1036. doi:10.1002/psp4.12811. PMID 35638366.",
    "PMCID PMC9381909. Model equations: Methods, Eqs. 1-3; parameter values:",
    "Methods (In vivo efficacy model, In vivo PK model) and Table 1 (scenario 1);",
    "the as-run NONMEM simulation code for scenario 1 ($DES, $THETA, $OMEGA,",
    "$SIGMA) and an example simulation dataset are in Supplementary Material S1.",
    "Printed Eq. 2 omits the factor P(t) on the kill term; the supplementary",
    "code multiplies the kill by the pathogen load and is followed here.",
    sep = " "
  )
  vignette <- "Chen_2022_oral1cmt_growthKill"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  paper_specific_compartments <- c("auec")

  compartmentData <- list(
    depot = list(
      analyte = "hypothetical oral anti-infective",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "hypothetical oral anti-infective", units = "ug", specimen = "plasma", verified = FALSE),
    cfu = list(
      analyte = "pathogen load (generic pathogen; the supplementary code calls it LCFU)",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    auec = list(
      analyte = "cumulative in vitro drug effect evaluated at the in vivo concentration (AUEC accumulator)",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (simulated; methodology paper with a hypothetical drug, no real animals)",
    n_subjects = 160L,
    n_studies = 1L,
    weight_range = "0.025 kg (all simulated mice)",
    disease_state = "Simulated generic infection (pathogen growth to a carrying capacity), treated from the steady state of pathogen replication (day 7) in the base scenario.",
    dose_range = "Total daily doses 0.12, 0.36, 1.08 and 3.24 mg/kg given orally every 3, 6, 12 or 24 h (16 dose-fractionation regimens, 10 mice each) for 10 days.",
    regions = "N/A",
    scope_note = paste(
      "Filed under inst/modeldb/pharmacodynamics/ (not specificDrugs/) by the",
      "maintainers' decision: the paper is a simulation study of PK/PD indices",
      "for a hypothetical anti-infective, not a fit of any molecule. All",
      "parameter values are the authors' simulation constants and are fixed()."
    ),
    notes = paste(
      "Methods, Animal experiment: 'A total of 160 animals were used (10 per dosing",
      "regimen).' Methods, In vivo PK model: 'The PK was simulated in mice weighing",
      "0.025 kg'. Supplementary Material S1 example dataset: AMT in ug assuming a",
      "mouse body weight of 0.025 kg; first dose at 152 h, last observation at",
      "392 h for a 10-day course."
    )
  )

  ini({
    lka <- fixed(log(1)); label("Absorption rate constant (1/h)") # Methods 'In vivo PK model': ka 1 1/h; Supplement S1 $THETA(1) = 1 FIX
    lcl <- fixed(log(0.032)); label("Apparent clearance CL/F of a 0.025 kg mouse (L/h)") # Methods: CL/F 1.28 L/h/kg x 0.025 kg; Supplement S1 $THETA(3) = 0.032 FIX
    lvc <- fixed(log(0.14)); label("Apparent volume V/F of a 0.025 kg mouse (L)") # Methods: V/F 5.6 L/kg x 0.025 kg; Supplement S1 $THETA(2) = 0.14 FIX

    lkgrow <- fixed(log(0.3)); label("Net pathogen growth rate knet (1/h)") # Methods 'In vivo efficacy model': knet 0.3 1/h; Supplement S1 $THETA(6) = 0.3 FIX
    log10_cfumax <- fixed(20); label("log10 maximum pathogen carrying capacity Pmax (log10 CFU)") # Methods: maximum pathogen load on the log scale 20; Supplement S1 $THETA(8) = 20 FIX
    log10_cfu0 <- fixed(6); label("log10 initial pathogen load (log10 CFU)") # Methods: initial pathogen load on the log scale 6
    lemax <- fixed(log(1.5)); label("Maximum pathogen depletion rate Emax,vivo (1/h)") # Table 1 scenario 1: Emaxvivo 1.5 1/h (5 x knet); Supplement S1 $THETA(7) = 1.5 FIX
    lec50 <- fixed(log(24)); label("In vivo concentration at half-maximal depletion rate EC50,vivo (ng/mL)") # Table 1 scenario 1: EC50vivo 24 ng/mL; Supplement S1 $THETA(4) = 24 FIX
    hill <- fixed(1); label("In vivo Hill coefficient gamma,vivo (unitless)") # Table 1 scenario 1: gamma vivo 1; Supplement S1 $THETA(5) = 1 FIX

    lec50_invitro <- fixed(log(24)); label("In vitro EC50,vitro used for the AUEC (ng/mL)") # Table 1 scenario 1: EC50vitro 24 ng/mL; Supplement S1 $PK IC50SS = 24
    hill_invitro <- fixed(1); label("In vitro Hill coefficient gamma,vitro used for the AUEC (unitless)") # Table 1 scenario 1: gamma vitro 1; Supplement S1 $DES PD exponent 1

    etalka ~ fixed(0.05) # Supplement S1 $OMEGA KA 0.05 FIX (Methods: CV ~20%)
    etalcl ~ fixed(0.05) # Supplement S1 $OMEGA CL 0.05 FIX (Methods: CV ~20%)
    etalvc ~ fixed(0.05) # Supplement S1 $OMEGA V2 0.05 FIX (Methods: CV ~20%)
    etalec50 ~ fixed(0.05) # Supplement S1 $OMEGA EC50 0.05 FIX (Methods: 20% on EC50vivo)

    addSd <- fixed(0); label("Additive residual SD on the concentration (ng/mL)") # Supplement S1 $SIGMA 0 FIX
    addSd_log_cfu <- fixed(0); label("Additive residual SD on log10 pathogen load (log10 CFU)") # Supplement S1 $SIGMA 0 FIX (shared ERR(1))
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    kgrow <- exp(lkgrow)
    cfumax <- 10^log10_cfumax
    emax <- exp(lemax)
    ec50 <- exp(lec50 + etalec50)
    ec50_invitro <- exp(lec50_invitro)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # ug / L = ng/mL; negative solver noise is floored at zero as in the
    # supplementary $DES (IF(C2.LT.0) C2=0).
    Cc <- central / vc
    cpos <- max(Cc, 0)

    # In vivo first-order sigmoid-Emax kill on a logistic pathogen (Eq. 2 as
    # coded in Supplement S1: the kill term is multiplied by the pathogen load).
    kill <- emax * cpos^hill / (ec50^hill + cpos^hill)
    d/dt(cfu) <- kgrow * (1 - cfu / cfumax) * cfu - kill * cfu
    cfu(0) <- 10^log10_cfu0

    # Eq. 3: in vitro concentration-effect curve evaluated at the in vivo
    # concentration, with Emax,vitro equal to Emax,vivo. AUEC over a window is
    # the difference of this state at the window ends.
    d/dt(auec) <- emax * cpos^hill_invitro / (ec50_invitro^hill_invitro + cpos^hill_invitro)

    # Supplement S1 $ERROR: Y = LOG10(YY2) with YY2 floored at 1.
    log_cfu <- log10(max(cfu, 1))

    Cc ~ add(addSd)
    log_cfu ~ add(addSd_log_cfu)
  })
}
