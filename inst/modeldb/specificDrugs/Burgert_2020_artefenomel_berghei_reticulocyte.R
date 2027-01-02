Burgert_2020_artefenomel_berghei_reticulocyte <- function() {
  description <- paste(
    "Preclinical (NMRI mouse). QSP (within-host parasite growth + ",
    "antimalarial action). artefenomel (OZ439) oral PK coupled to the reticulocyte (model e) Plasmodium berghei within-host growth model, which adds reticulocyte (immature RBC) dynamics with a parasite age preference for reticulocytes (Burgert 2020). ",
    "Uninfected mouse RBCs are produced and infected by free merozoites; ",
    "infected RBCs progress through n = 12 intra-erythrocytic age stages ",
    "and burst at the last stage to release r merozoites that die rapidly. ",
    "The drug acts through a turnover / indirect-response variable (Table S7 'Turnover'), whose effect adds a first-order drug-kill rate to every infected stage. Observed parasitaemia is the infected-RBC fraction of all ",
    "RBCs; no IIV was estimated (per-experiment pooled fits). Errata: the ",
    "merozoite death rate is corrected to 2.0/h (Table S4 prints 0.5/h, ",
    "contradicted by Figs 1c/3a), beta uses the Fig 2 median, and a 20 g ",
    "mouse converts mg/kg doses to ng amounts."
  )
  reference <- paste(
    "Burgert L, Rottmann M, Wittlin S, Gobeau N, Krause A, Dingemanse J,",
    "Moehrle JJ, Penny MA (2020). Ensemble modeling highlights importance of",
    "understanding parasite-host behavior in preclinical antimalarial drug",
    "development. Sci Rep 10:4410. doi:10.1038/s41598-020-61304-8.",
    "Growth ODEs: Supplementary Table S3; growth parameters: Tables S4, S5",
    "and S8; PK: Table S9; drug action: Tables S7 and S10."
  )
  vignette <- "Burgert_2020_antimalarial_ensemble"

  # artefenomel (OZ439) dosed into the depot; mg/kg doses converted to ng (20 g mouse) in the
  # event table, matching the [ng] amount units of Table S9.
  dosing <- c("depot")

  paper_specific_compartments <- c(
    "rbc_uninfected",
    "parasite_age1",
    "parasite_age2",
    "parasite_age3",
    "parasite_age4",
    "parasite_age5",
    "parasite_age6",
    "parasite_age7",
    "parasite_age8",
    "parasite_age9",
    "parasite_age10",
    "parasite_age11",
    "parasite_age12",
    "merozoite",
    "reticulocyte",
    "parasite_reticulocyte",
    "drug_turnover"
  )

  paper_specific_parameters <- c(
    "lprod_rbc",
    "lkdeath_rbc",
    "lkmat_parasite",
    "lkdeath_merozoite",
    "lrmero",
    "linfectivity",
    "lviability",
    "n_stages",
    "inoculum",
    "blood_volume",
    "rbc_baseline",
    "lkmat_reticulocyte",
    "lkmat_infreticulocyte",
    "lreticulocyte_pref",
    "reticulocyte_baseline",
    "lkturnover"
  )

  units <- list(
    time = "h",
    dosing = "ng",
    concentration = "ng/mL for artefenomel (OZ439) (Cc); percent infected RBCs for parasitaemia; cells/mL for the cell-population states"
  )

  compartmentData <- list(
    depot = list(analyte = "artefenomel (OZ439)", units = "ng", specimen = "administration site", verified = TRUE),
    central = list(analyte = "artefenomel (OZ439)", units = "ng", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "artefenomel (OZ439)", units = "ng", specimen = "plasma", verified = TRUE),
    drug_turnover = list(
      analyte = "drug-effect turnover variable",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    reticulocyte = list(
      analyte = "uninfected reticulocytes (immature RBCs)",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    parasite_reticulocyte = list(
      analyte = "infected reticulocytes",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    rbc_uninfected = list(
      analyte = "uninfected mouse red blood cells",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    parasite_age1 = list(
      analyte = "infected RBCs, age stage 1",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    parasite_age2 = list(
      analyte = "infected RBCs, age stage 2",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    parasite_age3 = list(
      analyte = "infected RBCs, age stage 3",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    parasite_age4 = list(
      analyte = "infected RBCs, age stage 4",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    parasite_age5 = list(
      analyte = "infected RBCs, age stage 5",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    parasite_age6 = list(
      analyte = "infected RBCs, age stage 6",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    parasite_age7 = list(
      analyte = "infected RBCs, age stage 7",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    parasite_age8 = list(
      analyte = "infected RBCs, age stage 8",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    parasite_age9 = list(
      analyte = "infected RBCs, age stage 9",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    parasite_age10 = list(
      analyte = "infected RBCs, age stage 10",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    parasite_age11 = list(
      analyte = "infected RBCs, age stage 11",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    parasite_age12 = list(
      analyte = "infected RBCs, age stage 12",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    merozoite = list(
      analyte = "free Plasmodium berghei merozoites",
      units = "cells/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (NMRI)",
    disease_state = paste(
      "NMRI mice infected i.v. with 2e7 Plasmodium berghei ANKA parasitised",
      "RBCs; untreated infection is fatal within ~6 days. Growth parameters",
      "pooled across 43 undisturbed-growth experiments (215 mice)."
    ),
    dose_range = "artefenomel 0.1-100 mg/kg orally, single or triple daily doses (Table S2)",
    notes = "Data pooled per experiment; no individual estimation, so no IIV. Mouse blood volume 1.23 mL (Table S5)."
  )

  ini({
    # -- Drug PK (Table S9); amounts in ng, Cc = central/vc in ng/mL --
    lka <- log(2.7)
    label("Absorption rate constant (1/h)") # Table S9 OZ439/NMRI ka = 2.7 (RSE 63%)
    lcl <- log(51)
    label("Clearance (mL/h)") # Table S9 OZ439/NMRI CL = 51 (RSE 14%)
    lvc <- log(466)
    label("Central volume (mL)") # Table S9 OZ439/NMRI Vc = 466 (RSE 19%)
    lq <- log(17)
    label("Intercompartmental clearance (mL/h)") # Table S9 OZ439/NMRI Q1 = 17 (RSE 211%); unit [1/h] is a typo for mL/h
    lvp <- log(183)
    label("Peripheral volume (mL)") # Table S9 OZ439/NMRI Vp1 = 183 (RSE 534%)

    # -- P. berghei growth model (Tables S4/S5 fixed; Table S8 estimated) --
    lprod_rbc <- fixed(log(1.04e7))
    label("Reticulocyte production rate nu (cells/mL/h)") # Table S4 nu = 1.04e7
    lkdeath_rbc <- fixed(log(1.04e-3))
    label("Uninfected-RBC death rate mu (1/h)") # Table S4 mu_Xm = 1.04e-3
    lkmat_parasite <- fixed(log(0.042 * 12))
    label("Per-stage infected-RBC maturation/death rate alpha (1/h)") # Table S4 alpha = 0.042*n, n=12 -> 0.504; cycle n/alpha ~ 24 h
    lkdeath_merozoite <- fixed(log(2.0))
    label("Merozoite death rate delta (1/h)") # CORRECTED to 2.0 (Hetzel & Anderson 1996, 48/day); Table S4 prints 0.5 (contradicts Figs 1c/3a)
    n_stages <- fixed(12)
    label("Number of intra-erythrocytic age stages n (unitless)") # Table S4 n = 12 (Fig S5 stability analysis)
    inoculum <- fixed(2e7)
    label("Parasitised-RBC inoculum (cells)") # Methods/Table S2: 2e7 infected RBCs i.v.
    blood_volume <- fixed(1.23)
    label("Mouse blood volume V (mL)") # Table S5 V = 1.23 mL
    rbc_baseline <- fixed(1e10)
    label("Initial uninfected-RBC concentration Xm0 (cells/mL)") # Table S5 Xm,0 = 1e10 (= nu/mu)
    lrmero <- log(10.6)
    label("Merozoites released per bursting infected RBC r (unitless)") # Table S8 model e r = 10.6
    linfectivity <- log(1.0e-10)
    label("Merozoite-RBC infectivity beta (mL/cell/h)") # Fig 2 median; Table S8 model e range 7.1e-11-1.2e-10; Table S4 unit [cells/mLh] is a mislabel
    lviability <- log(0.78)
    label("Viability of the parasite inoculum omega (unitless)") # Table S8 model e omega = 0.78
    lkmat_reticulocyte <- fixed(log(0.014))
    label("Reticulocyte maturation rate tau_R (1/h)") # Table S4 tau_R = 0.014
    lkmat_infreticulocyte <- fixed(log(0.042))
    label("Infected-reticulocyte maturation rate tau_YR (1/h)") # Table S4 tau_YR = 0.042
    lreticulocyte_pref <- log(5.1)
    label("Parasite reticulocyte-preference factor epsilon (unitless)") # Table S8 model e epsilon = 5.1 (3.5;7.4)
    reticulocyte_baseline <- fixed(5e8)
    label("Initial reticulocyte concentration R0 (cells/mL)") # Table S5 R0 = 5e8 (5% of Xm0)

    # -- Drug action (Tables S7, S10) --
    lec50 <- log(46)
    label("Concentration for half-maximal kill EC50 (ng/mL)") # Table S10 EC50 = 46
    lemax <- log(0.91)
    label("Maximal drug-kill rate Emax (1/h)") # Table S10 Emax = 0.91
    hill <- fixed(7)
    label("Hill coefficient gamma (unitless)") # Table S10 gamma = 7 (Methods: Hill fixed 1-7)
    lkturnover <- log(0.014)
    label("Turnover rate constant kR of the drug-effect variable (1/h)") # Table S10 kR = 0.014

    # -- Residual error on parasitaemia (Table S8; percent parasitaemia) --
    propSd <- fixed(0.39)
    label("Proportional residual SD (fraction)") # Table S8 model e prop = 0.39
    addSd <- fixed(0.14)
    label("Additive residual SD; percent parasitaemia (%)") # Table S8 model e add = 0.14
  })

  model({
    # PK parameters
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    # Growth parameters
    prod_rbc <- exp(lprod_rbc)
    kmat_retic <- exp(lkmat_reticulocyte)
    kmat_infretic <- exp(lkmat_infreticulocyte)
    retic_pref <- exp(lreticulocyte_pref)
    kdeath_rbc <- exp(lkdeath_rbc)
    kmat <- exp(lkmat_parasite)
    kdeath_mero <- exp(lkdeath_merozoite)
    rmero <- exp(lrmero)
    beta <- exp(linfectivity)
    viability <- exp(lviability)
    # Drug-action parameters
    ec50 <- exp(lec50)
    emax <- exp(lemax)
    kturnover <- exp(lkturnover)

    # Drug PK
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (cl / vc) * central -
      (q / vc) * central + (q / vp) * peripheral1
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1
    Cc <- central / vc

    # Drug-action driver
    stimulus <- emax * Cc^hill / (ec50^hill + Cc^hill)
    d/dt(drug_turnover) <- kturnover * (stimulus - drug_turnover)
    drugkill <- drug_turnover

    # Within-host growth
    yxm <- parasite_age1 + parasite_age2 + parasite_age3 + parasite_age4 +
      parasite_age5 + parasite_age6 + parasite_age7 + parasite_age8 +
      parasite_age9 + parasite_age10 + parasite_age11 + parasite_age12
    d/dt(reticulocyte) <- prod_rbc - kmat_retic * reticulocyte -
      beta * retic_pref * reticulocyte * merozoite
    d/dt(rbc_uninfected) <- kmat_retic * reticulocyte - kdeath_rbc * rbc_uninfected -
      beta * rbc_uninfected * merozoite
    d/dt(parasite_reticulocyte) <- beta * retic_pref * reticulocyte * merozoite -
      kmat_infretic * parasite_reticulocyte - kmat * parasite_reticulocyte -
      drugkill * parasite_reticulocyte
    d/dt(parasite_age1) <- beta * rbc_uninfected * merozoite + kmat_infretic * parasite_reticulocyte -
      kmat * parasite_age1 - drugkill * parasite_age1
    d/dt(parasite_age2) <- kmat * parasite_age1 - kmat * parasite_age2 - drugkill * parasite_age2
    d/dt(parasite_age3) <- kmat * parasite_age2 - kmat * parasite_age3 - drugkill * parasite_age3
    d/dt(parasite_age4) <- kmat * parasite_age3 - kmat * parasite_age4 - drugkill * parasite_age4
    d/dt(parasite_age5) <- kmat * parasite_age4 - kmat * parasite_age5 - drugkill * parasite_age5
    d/dt(parasite_age6) <- kmat * parasite_age5 - kmat * parasite_age6 - drugkill * parasite_age6
    d/dt(parasite_age7) <- kmat * parasite_age6 - kmat * parasite_age7 - drugkill * parasite_age7
    d/dt(parasite_age8) <- kmat * parasite_age7 - kmat * parasite_age8 - drugkill * parasite_age8
    d/dt(parasite_age9) <- kmat * parasite_age8 - kmat * parasite_age9 - drugkill * parasite_age9
    d/dt(parasite_age10) <- kmat * parasite_age9 - kmat * parasite_age10 - drugkill * parasite_age10
    d/dt(parasite_age11) <- kmat * parasite_age10 - kmat * parasite_age11 - drugkill * parasite_age11
    d/dt(parasite_age12) <- kmat * parasite_age11 - kmat * parasite_age12 - drugkill * parasite_age12
    d/dt(merozoite) <- -beta * (rbc_uninfected + yxm) * merozoite -
      beta * retic_pref * (reticulocyte + parasite_reticulocyte) * merozoite +
      kmat * rmero * parasite_age12 - kdeath_mero * merozoite

    # Initial conditions (inoculum uniform across n age stages: omega*inoculum/(n*V))
    y0 <- viability * inoculum / (n_stages * blood_volume)
    parasite_age1(0) <- y0
    parasite_age2(0) <- y0
    parasite_age3(0) <- y0
    parasite_age4(0) <- y0
    parasite_age5(0) <- y0
    parasite_age6(0) <- y0
    parasite_age7(0) <- y0
    parasite_age8(0) <- y0
    parasite_age9(0) <- y0
    parasite_age10(0) <- y0
    parasite_age11(0) <- y0
    parasite_age12(0) <- y0
    reticulocyte(0) <- reticulocyte_baseline
    rbc_uninfected(0) <- rbc_baseline

    # Observed parasitaemia (percent infected RBCs; Table S3 P)
    parasites <- ((yxm + parasite_reticulocyte)) / ((rbc_uninfected + reticulocyte) + (yxm + parasite_reticulocyte)) * 100
    parasites ~ prop(propSd) + add(addSd)
  })
}
