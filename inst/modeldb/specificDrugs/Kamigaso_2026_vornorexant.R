Kamigaso_2026_vornorexant <- function() {
  description <- paste(
    "One-compartment oral pharmacokinetic and translational orexin-1 (OX1) and",
    "orexin-2 (OX2) receptor occupancy (PK/RO) model for vornorexant (TS-142)",
    "in healthy Japanese adults (Kamigaso 2026). Human PK parameters (ka, CL/F,",
    "Vd/F) are point estimates from individual Phoenix WinNonlin one-compartment",
    "fits to fasting single-dose 10 mg plasma profiles across 67 subjects (Study",
    "209 NCT04873323, n = 55; Study 304 NCT05707897, n = 12), extended linearly",
    "to 5 mg. Unbound human plasma concentration (Cu = fu * Cc, fu = 0.055 from",
    "94.5% plasma protein binding) drives direct sigmoid Emax receptor occupancy",
    "functions for OX1 and OX2 (Emax fixed at 100%) whose EC50 and Hill",
    "coefficients were fitted to rat ex vivo brain receptor occupancy versus",
    "unbound plasma concentration (rat plasma protein binding 92.6%).",
    "Typical-value model: no inter-individual variance components or residual",
    "errors were reported, so there are no etas and residual SDs are fixed at",
    "zero.",
    sep = " "
  )
  reference <- paste(
    "Kamigaso S, Konno Y, Hikichi H, Kambe D, Mano Y, Tokumaru Y, Mori H,",
    "Yamasaki H, Chino Y, Hachiuma K, Mizuno-Yasuhira A. Estimation of the",
    "Orexin Receptor Occupancy From Human Plasma Pharmacokinetics of",
    "Vornorexant, a Novel Dual Orexin 1/2 Receptor Antagonist for the Treatment",
    "of Insomnia. Pharmacol Res Perspect. 2026;14(1):e70217.",
    "doi:10.1002/prp2.70217. PMID: 41622624. PMCID: PMC12862099.",
    sep = " "
  )
  vignette <- "Kamigaso_2026_vornorexant"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "vornorexant",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "vornorexant",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 67L,
    n_studies = 2L,
    age_range = "20-39 years (Study 209: mean 25.7, SD 4.9, range 20-39; Study 304: mean 24.9, SD 4.7, range 20-35)",
    weight_range = "41.5-73.9 kg (Study 209: mean 56.21, SD 7.77, range 41.5-73.9; Study 304: mean 62.79, SD 5.05, range 52.3-67.5)",
    bmi_range = "17.8-24.3 kg/m2 (Study 209: mean 21.16, SD 1.83, range 17.8-24.3; Study 304: mean 21.15, SD 1.45, range 18.7-23.3)",
    race_ethnicity = "Healthy Japanese adults",
    disease_state = "Healthy volunteers under fasting conditions",
    dose_range = "10 mg single oral tablet under fasting conditions (PK fitting); 5 mg and 10 mg single oral doses simulated using confirmed 1-10 mg dose proportionality",
    regions = "Japan (Taisho Pharmaceutical Co., Ltd.; Study 209 NCT04873323 n = 55, Study 304 NCT05707897 n = 12)",
    notes = paste(
      "Baseline demographics from Kamigaso 2026 Table 1; sex distribution is",
      "not reported. Human one-compartment PK parameters (Table 4) are point",
      "estimates with 95% CIs from individual Phoenix WinNonlin fits across",
      "the 67 subjects (no population IIV or residual-error variance reported).",
      "The OX1 and OX2 receptor occupancy sigmoid Emax parameters (Table 2)",
      "were fitted in male Wistar rats (10-12 weeks old; 3 mg/kg single oral",
      "dose, n = 4-5 per time point at 0.5, 1, 2, 4 and 6 h; rat plasma protein",
      "binding 92.6%, fu_rat = 0.074) and translated to humans using human",
      "plasma protein binding 94.5% (fu = 0.055), assuming no species",
      "difference in passive CNS penetration or unbound concentration-occupancy",
      "relationship. Vornorexant molecular weight is 447.46 g/mol (Methods 2.1).",
      sep = " "
    )
  )

  ini({
    # Human one-compartment oral PK parameters (Kamigaso 2026 Table 4;
    # point estimates with 95% CIs across 67 individual Phoenix WinNonlin fits).
    lka <- log(3.57); label("First-order oral absorption rate constant ka (1/h)") # Table 4: 'ka (h-1)' = 3.57 (95% CI 2.01, 5.13)
    lcl <- log(13.1); label("Apparent oral clearance CL/F (L/h)") # Table 4: 'CL/F (L/h)' = 13.1 (95% CI 11.4, 14.7)
    lvc <- log(34.3); label("Apparent oral volume of distribution Vd/F (L)") # Table 4: 'Vd/F (L)' = 34.3 (95% CI 30.2, 38.3)

    # Human unbound plasma fraction (Kamigaso 2026 Methods Section 2.5 and 2.9).
    fu <- fixed(0.055); label("Unbound fraction of vornorexant in human plasma (fraction)") # Methods 2.5: human plasma protein binding 94.5%, so fu = 1 - 0.945 = 0.055

    # Translational OX1 and OX2 receptor occupancy sigmoid Emax parameters
    # fitted in rats and applied to human unbound plasma concentrations
    # (Kamigaso 2026 Methods Section 2.5, Equation 1, and Table 2).
    lemax <- fixed(log(100)); label("Maximum orexin receptor occupancy Emax (%)") # Methods 2.5 and Table 2: Emax held at 100% for both OX1 and OX2
    lec50_ox1 <- log(0.563); label("Unbound plasma concentration for 50% OX1 receptor occupancy (ng/mL)") # Table 2 OX1 receptor: 'EC50 (ng/mL)' = 0.563 (CV 10.6%)
    hill_ox1 <- 1.59; label("Hill coefficient for OX1 receptor occupancy (unitless)") # Table 2 OX1 receptor: 'Hill coefficient' = 1.59 (CV 17.4%), natural scale
    lec50_ox2 <- log(1.25); label("Unbound plasma concentration for 50% OX2 receptor occupancy (ng/mL)") # Table 2 OX2 receptor: 'EC50 (ng/mL)' = 1.25 (CV 10.1%)
    hill_ox2 <- 0.779; label("Hill coefficient for OX2 receptor occupancy (unitless)") # Table 2 OX2 receptor: 'Hill coefficient' = 0.779 (CV 10.8%), natural scale

    # Residual error: not reported in Kamigaso 2026 (two-stage individual PK
    # fits and deterministic human RO extrapolation); set to zero rather than
    # invented.
    propSd <- fixed(0); label("Proportional residual SD on plasma concentration; not reported (fraction)") # Not reported in Kamigaso 2026
    addSd_ro_ox1 <- fixed(0); label("Additive residual SD on OX1 receptor occupancy; not reported (%)") # Not reported in Kamigaso 2026
    addSd_ro_ox2 <- fixed(0); label("Additive residual SD on OX2 receptor occupancy; not reported (%)") # Not reported in Kamigaso 2026
  })

  model({
    # 1. Individual parameters (typical-value model; no covariates or IIV)
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    emax <- exp(lemax)
    ec50_ox1 <- exp(lec50_ox1)
    ec50_ox2 <- exp(lec50_ox2)

    # 2. Micro-constant
    kel <- cl / vc

    # 3. ODE system (amounts in mg, time in h)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 4. Observations and error model
    # Doses in mg and vc in L give mg/L; multiply by 1000 for ng/mL.
    Cc <- 1000 * central / vc
    # Unbound human plasma concentration (ng/mL; human fu = 1 - 0.945 = 0.055)
    Cc_unbound <- fu * Cc
    # Guard against tiny negative integrator undershoot before fractional Hill
    # powers (1.59 and 0.779).
    Cc_pos_unbound <- max(Cc_unbound, 0)

    # Sigmoid Emax receptor occupancy (%), Kamigaso 2026 Methods Section 2.5
    ro_ox1 <- emax * Cc_pos_unbound^hill_ox1 / (ec50_ox1^hill_ox1 + Cc_pos_unbound^hill_ox1)
    ro_ox2 <- emax * Cc_pos_unbound^hill_ox2 / (ec50_ox2^hill_ox2 + Cc_pos_unbound^hill_ox2)

    Cc ~ prop(propSd)
    ro_ox1 ~ add(addSd_ro_ox1)
    ro_ox2 ~ add(addSd_ro_ox2)
  })
}
