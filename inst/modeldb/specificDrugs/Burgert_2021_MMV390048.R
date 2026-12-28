Burgert_2021_MMV390048 <- function() {
  description <- paste(
    "Population PK / PD model of the Plasmodial PI4K inhibitor MMV390048",
    "(MMV048) in malaria-naive adults inoculated with Plasmodium falciparum",
    "(3D7) blood-stage parasites (induced blood-stage malaria / volunteer",
    "infection study), after single oral doses of 20, 40 or 80 mg (Burgert 2021,",
    "cohorts 15, 26, 27; PK kindly provided by MMV). PK is two-compartment with",
    "zero-order absorption. PD is the paper's exponential within-host growth",
    "model (model i): parasite density grows at a fixed net rate pgr and is",
    "reduced by a Hill-type drug-induced death rate driven by the plasma",
    "concentration. The paper's selected mechanistic model (model S, a discrete",
    "age-structured difference equation) cannot be expressed as an ODE and is",
    "not packaged; see the vignette."
  )
  reference <- paste(
    "Burgert L, Zaloumis S, Dini S, Marquart L, Cao P, Cherkaoui M, Gobeau N,",
    "McCarthy J, Simpson JA, Mohrle JJ, Penny MA. Parasite-Host Dynamics",
    "throughout Antimalarial Drug Development Stages Complicate the Translation",
    "of Parasite Clearance. Antimicrob Agents Chemother. 2021;65(5):e01539-20.",
    "doi:10.1128/AAC.01539-20."
  )
  vignette <- "Burgert_2021_antimalarial_clearance"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "MMV390048", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "MMV390048", units = "mg", specimen = "tissue", verified = TRUE),
    parasites = list(
      analyte = "Plasmodium falciparum (3D7) blood-stage parasites (qPCR)",
      units = "parasites/mL",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    disease_state = paste(
      "Malaria-naive healthy adults inoculated intravenously with about",
      "1,800-2,800 P. falciparum (3D7)-infected erythrocytes (induced",
      "blood-stage malaria / volunteer infection study)"
    ),
    dose_range = paste(
      "Single oral dose 7-8 days after inoculation: 20 mg (n = 6, cohort 15),",
      "40 mg (n = 7, cohort 26) or 80 mg (n = 7, cohort 27)"
    ),
    regions = "Australia (QIMR Berghofer, Brisbane; NCT02281344, NCT02783833)",
    notes = paste(
      "Drug-effect parameters were estimated in a Bayesian hierarchical",
      "framework (RStan) with the individual parasite-growth and PK parameters",
      "fixed. Parasite growth (model i) was calibrated on 177 volunteers in 27",
      "cohorts (McCarthy / QIMR VIS). Parasite measurements were discarded when",
      "the gametocyte count exceeded 10% of the total; measurements below the",
      "111 parasites/mL LLOQ were handled with the M3 method."
    )
  )

  ini({
    # ---- PK: MMV048 (Supplemental Data Set S1, MMV048 population estimates) -
    lcl <- log(1.15); label("Apparent clearance CL/F (L/h)") # MMV048_pop 'CL_pop' = 1.15 (RSE 7%)
    lvc <- log(163); label("Apparent central volume V1 (L)") # MMV048_pop 'V1_pop' = 163 (RSE 9%)
    lq <- log(29.2); label("Apparent intercompartmental clearance Q (L/h)") # MMV048_pop 'Q_pop' = 29.2 (RSE 14%)
    lvp <- log(117); label("Apparent peripheral volume V2 (L)") # MMV048_pop 'V2_pop' = 117 (RSE 8%)
    ld1 <- log(1.47); label("Zero-order absorption duration Tk0 (h)") # MMV048_pop 'Tk0_pop' = 1.47 (RSE 8%)

    # ---- PD: exponential growth model i (equations 10-12) ------------------
    lkgrow <- fixed(log(0.0649)); label("Net exponential parasite growth rate pgr (1/h)") # Figure 3b / Results 'growth rate rp of 0.0649 (1/h) (0.0620 to 0.0678)'; fixed in the drug-effect step
    lec50 <- fixed(log(0.065)); label("MMV390048 concentration at half-maximal parasite death EC50 (ug/mL)") # Figure S10b population median (digitised by the maintainers); approx 0.065 ug/mL
    lemax <- fixed(log(0.172)); label("Maximum drug-induced parasite death rate Emax (1/h)") # Figure S10b population median (digitised by the maintainers); approx 0.172 1/h
    hill <- fixed(7); label("Hill coefficient gamma of the concentration-death relationship (unitless)") # Table S3: MMV048 model i, direct effect, hill = 7 selected by WAIC (969)
    lrbase_parasites <- fixed(log(1800 / 5000)); label("Parasite density at inoculation, time 0 (parasites/mL)") # Table 1 inoculum 1,800 viable parasites in about 5 L blood (5e9 RBCs/mL)

    # ---- IIV: variance = omega^2 (Monolix lognormal SDs) -------------------
    etalcl ~ 0.213444 # MMV048_pop 'omega_CL' = 0.462; 0.462^2
    etalvc ~ 0.304704 # MMV048_pop 'omega_V1' = 0.552; 0.552^2
    etald1 ~ 0.465124 # MMV048_pop 'omega_Tk0' = 0.682; 0.682^2 (omega_Q1 and omega_V2 fixed to 0)

    # ---- Residual error ----------------------------------------------------
    addSd <- 0.000299; label("Additive residual error on MMV390048 concentration (ug/mL)") # MMV048_pop 'a' = 2.99e-4 (RSE 19%)
    propSd <- 0.213; label("Proportional residual error on MMV390048 concentration (fraction)") # MMV048_pop 'b' = 0.213 (RSE 2%)
    expSd_parasites <- 0.5; label("Log-scale additive residual error on parasite density, SD in natural-log units (unitless)") # NOT reported for model i (M3 Bayesian fit); nominal value, see vignette Errata
  })
  model({
    # ---- Individual PK parameters ------------------------------------------
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    d1 <- exp(ld1 + etald1)

    # ---- Individual PD parameters ------------------------------------------
    kgrow <- exp(lkgrow)
    ec50 <- exp(lec50)
    emax <- exp(lemax)
    rbase_parasites <- exp(lrbase_parasites)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ---- PK: zero-order absorption (duration Tk0) directly into central -----
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    dur(central) <- d1

    # Dose in mg and volume in L give mg/L = ug/mL, matching the EC50 units.
    Cc <- central / vc

    # ---- PD: exponential growth minus Hill-type kill (model i, eq. 10-12) ---
    #   dP/dt = (pgr - E) * P ;  E = Emax * C^gamma / (EC50^gamma + C^gamma)
    #   P(0) = inoculum / blood volume at the time of inoculation
    netkill <- emax * Cc^hill / (ec50^hill + Cc^hill)
    d/dt(parasites) <- (kgrow - netkill) * parasites
    parasites(0) <- rbase_parasites

    Cc ~ add(addSd) + prop(propSd)
    parasites ~ lnorm(expSd_parasites)
  })
}
