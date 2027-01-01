Wu_2022_ciltacabtageneAutoleucel <- function() {
  description <- "Population cellular kinetic model of ciltacabtagene autoleucel (cilta-cel, anti-BCMA CAR-T) CAR transgene levels in blood of adults with relapsed or refractory multiple myeloma (Wu 2022, CARTITUDE-1). The infused CAR+ viable T cells enter a depot after a lag time and pass through a chain of four transit compartments (rate 5/MTT) into a fast-eliminated CAR-T pool (rapid decline rate alpha), which converts at a net first-order rate ra into a sustained CAR-T pool (gradual decline rate delta_m). The observed transgene level is the sum of the two pools; there is no volume or mass-balance scaling (dose in cells, output in copies/ug genomic DNA). Log-normal IIV on all five parameters; no covariates retained."
  reference <- paste(
    "Wu LS, Su Y, Li C, Zhou W, Jackson CC, Sun YN, Zhou H.",
    "Population-based cellular kinetic characterization of ciltacabtagene",
    "autoleucel in subjects with relapsed or refractory multiple myeloma.",
    "Clin Transl Sci. 2022;15(12):3000-3011. doi:10.1111/cts.13421.",
    "Equations and NONMEM control stream in Supporting Information Appendix S1.",
    sep = " "
  )
  vignette <- "Wu_2022_ciltacabtageneAutoleucel"

  # The two CAR-T pools are the paper's own empirical states ("designated as
  # fast-eliminated and sustained CAR-T to convey that the model is indeed
  # empirical and not representing distinct phenotype of T-cells", Discussion);
  # they have no volume, so neither maps to `central` / `peripheral1`.
  paper_specific_compartments <- c("cart_fast", "cart_sustained")
  paper_specific_parameters <- c(
    "lkel_cart_fast",
    "lk_cart_fast_cart_sustained",
    "lkel_cart_sustained"
  )

  units <- list(
    time = "day",
    dosing = "cells (total CAR-positive viable T cells infused)",
    concentration = "transgene copies/ug genomic DNA"
  )
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "ciltacabtagene autoleucel (CAR-positive viable T cells)",
      units = "cells",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "ciltacabtagene autoleucel (CAR-positive viable T cells)",
      units = "cells",
      specimen = "administration site",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "ciltacabtagene autoleucel (CAR-positive viable T cells)",
      units = "cells",
      specimen = "administration site",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "ciltacabtagene autoleucel (CAR-positive viable T cells)",
      units = "cells",
      specimen = "administration site",
      verified = TRUE
    ),
    transit4 = list(
      analyte = "ciltacabtagene autoleucel (CAR-positive viable T cells)",
      units = "cells",
      specimen = "administration site",
      verified = TRUE
    ),
    cart_fast = list(
      analyte = "ciltacabtagene autoleucel CAR transgene, fast-eliminated pool",
      units = "transgene copies/ug genomic DNA",
      specimen = "whole blood",
      verified = TRUE
    ),
    cart_sustained = list(
      analyte = "ciltacabtagene autoleucel CAR transgene, sustained pool",
      units = "transgene copies/ug genomic DNA",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      notes = "Statistically significant on alpha in backward elimination (p < 0.001, dMOFV > 10.83) but not retained: no physiological explanation and the 95% CI of the female/male geometric mean ratio of Cmax and AUC0-28d included 1 (Results). No estimate is printed. 41.2% female (Table 1)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Significant in the univariate screen (p < 0.01) and carried into the full model, then removed by backward elimination (Methods, Covariate analyses). Median 78.3 kg, range 39-126 kg (Table 1)."
    ),
    SBCMA = list(
      description = "Baseline serum soluble BCMA",
      units = "ng/mL",
      type = "continuous",
      notes = "Significant in the univariate screen (p < 0.01) and carried into the full model, then removed by backward elimination (Methods, Covariate analyses). Median 58.5 ng/mL, range 3.70-1340 ng/mL (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 97L,
    n_studies = 1L,
    age_range = "43-78 years",
    age_median = "61 years",
    weight_range = "39-126 kg",
    weight_median = "78.3 kg",
    sex_female_pct = 41.2,
    race_ethnicity = c(White = 71.1, Black = 17.5, Other = 11.3),
    disease_state = "Relapsed or refractory multiple myeloma (CARTITUDE-1, NCT03548207, phase Ib/II), after lymphodepletion with cyclophosphamide 300 mg/m^2 and fludarabine 30 mg/m^2 daily for 3 days.",
    dose_range = "Single intravenous infusion, target 0.75 x 10^6 (range 0.5-1.0 x 10^6) CAR-positive viable T cells/kg; actual 0.509-0.954 x 10^6 cells/kg, total 23.5-93.1 x 10^6 cells (median 54.3 x 10^6).",
    regions = "United States (CARTITUDE-1).",
    notes = "Wu 2022 Table 1. 1306 CAR transgene levels (qPCR, copies/ug genomic DNA, ApoB-normalised); BLOQ data handled with the M3 method. Median last PK time 11.7 months (range 1.2-23.4)."
  )

  ini({
    # Final-model estimates (Table 2 / Table S1 'Estimate', natural-log domain).
    # The $THETA / $OMEGA values in the Appendix S1 control stream are the
    # initial estimates and are not used here.
    ltlag <- 1.56
    label("Lag time for margination and appearance, Tlag (day)") # Table 2: Tlag 1.56 (exp 4.76 day)
    lmtt <- 2.36
    label("Mean transit time through depot and four transit compartments, MTT (day)") # Table 2: MTT 2.36 (exp 10.6 day)
    lkel_cart_fast <- 5.20
    label("Rapid decline rate of the fast-eliminated CAR-T pool, alpha (1/day)") # Table 2: alpha 5.20 (exp 181 1/day)
    lk_cart_fast_cart_sustained <- -4.55
    label("Apparent transition rate from fast-eliminated to sustained CAR-T, ra (1/day)") # Table 2: ra -4.55 (exp 0.0106 1/day)
    lkel_cart_sustained <- -3.85
    label("Gradual decline rate of the sustained CAR-T pool, delta_m (1/day)") # Table 2: delta_m -3.85 (exp 0.0213 1/day)

    # IIV variances (Table 2 'IIV variance'; MU-referenced exponential etas).
    etaltlag ~ 0.0454 # Table 2: Tlag IIV variance 0.0454 (21.6 %CV)
    etalmtt ~ 0.0573 # Table 2: MTT IIV variance 0.0573 (24.3 %CV)
    etalkel_cart_fast ~ 0.52 # Table 2: alpha IIV variance 0.52 (82.6 %CV)
    etalk_cart_fast_cart_sustained ~ 4.27 # Table 2: ra IIV variance 4.27 (840 %CV)
    etalkel_cart_sustained ~ 2.09 # Table 2: delta_m IIV variance 2.09 (266 %CV)

    # ln(Cobs) = ln(Cpred) + theta * EPS(1), EPS variance fixed to 1, so theta
    # is the SD of the log-scale residual (Table 2 footnote f).
    expSd <- 0.826
    label("Residual error SD on the natural-log scale (unitless)") # Table 2: proportional residual error theta 0.826
  })

  model({
    tlag <- exp(ltlag + etaltlag)
    mtt <- exp(lmtt + etalmtt)
    kel_cart_fast <- exp(lkel_cart_fast + etalkel_cart_fast)
    k_cart_fast_cart_sustained <- exp(lk_cart_fast_cart_sustained + etalk_cart_fast_cart_sustained)
    kel_cart_sustained <- exp(lkel_cart_sustained + etalkel_cart_sustained)

    # ATR = 5/MTT (Appendix S1 $PK): the dose leaves the depot and passes four
    # transit compartments, five transfers at the same rate.
    ktr <- 5 / mtt

    # Appendix S1 $DES: DADT(1) depot, DADT(4)-DADT(7) transits, DADT(2)
    # fast-eliminated CAR-T, DADT(3) sustained CAR-T. The control stream's
    # eighth compartment only integrates A(2) + A(3) for AUC output and is not
    # carried here.
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * (depot - transit1)
    d/dt(transit2) <- ktr * (transit1 - transit2)
    d/dt(transit3) <- ktr * (transit2 - transit3)
    d/dt(transit4) <- ktr * (transit3 - transit4)
    d/dt(cart_fast) <- ktr * transit4 - kel_cart_fast * cart_fast
    d/dt(cart_sustained) <- k_cart_fast_cart_sustained * cart_fast - kel_cart_sustained * cart_sustained

    # ALAG1 on the dosing compartment (Appendix S1 $PK).
    alag(depot) <- tlag

    # CART = A(2) + A(3) (Appendix S1 $ERROR); no volume scaling, so the dose
    # in cells maps directly to copies/ug genomic DNA.
    Cc <- cart_fast + cart_sustained
    Cc ~ lnorm(expSd)
  })
}
