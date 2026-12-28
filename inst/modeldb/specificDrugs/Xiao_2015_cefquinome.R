Xiao_2015_cefquinome <- function() {
  description <- paste(
    "Preclinical (pig PK; in vitro Haemophilus parasuis PD). Cefquinome",
    "PK/PD model of Xiao 2015 driven by %T>MIC. A one-compartment model",
    "with first-order absorption (Xiao 2015 equation 2, Table 1) describes",
    "serum cefquinome in pigs after intramuscular dosing in mg/kg; the time",
    "the serum concentration exceeds the MIC during the first 24 h after",
    "the first dose (t_above_mic), as a percentage of 24 h, gives the PK/PD",
    "index, and the sigmoid Emax model of Xiao 2015 equation 1 (Table 2),",
    "fitted to an in vitro dynamic one-compartment infection model that",
    "simulated the pig serum profile, gives the change in H. parasuis count",
    "over 24 h (dlog10cfu, log10 CFU/mL, positive = net growth). log_cfu",
    "adds that change to the 10^7 CFU/mL inoculum. Both PD outputs are the",
    "paper's 24 h endpoint and are meant to be read at t = 24 h after the",
    "first dose. Table 2 prints the maximal effect as 'Log Emax' = -4.7",
    "log10 CFU/mL; Figure 3 and the published bacteriostatic and",
    "bactericidal targets show it is the asymptotic effect, not an",
    "increment on E0, so the model uses E = e0 + (emax - e0) * Ce^N /",
    "(EC50^N + Ce^N). PK typical values are Table 1, the parameters the",
    "authors used in their Monte Carlo simulation: V/F is",
    "(CL/F) / kel because the paper prints CL/F and the elimination",
    "half-life but no volume. The between-animal variability is the",
    "Table 1 SDs (normal distributions in the paper) approximated as",
    "log-normal etas with the same CV. MIC defaults to 0.003 mg/L, the",
    "serovar 5 strain used in the time-kill experiments; the paper's",
    "dose-finding used the MIC distribution of 213 Chinese field isolates",
    "(MIC50 0.125, MIC90 8 mg/L). Concentrations are total drug."
  )
  reference <- paste(
    "Xiao X, Sun J, Chen Y, Huang RJ, Huang T, Qiao GG, Zhou YF, Liu YH.",
    "(2015). In vitro dynamic pharmacokinetic/pharmacodynamic (PK/PD)",
    "modeling and PK/PD cutoff of cefquinome against Haemophilus parasuis.",
    "BMC Veterinary Research 11:33. doi:10.1186/s12917-015-0343-7.",
    sep = " "
  )
  vignette <- "Xiao_2015_cefquinome"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "mg/L (serum cefquinome, Cc); log10 CFU/mL (log_cfu, dlog10cfu)"
  )

  paper_specific_compartments <- c("t_above_mic")

  compartmentData <- list(
    depot = list(analyte = "cefquinome", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cefquinome", units = "mg/kg", specimen = "serum", verified = TRUE),
    t_above_mic = list(analyte = "cefquinome", units = "h", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "pig (PK) + in vitro (Haemophilus parasuis serovar 5)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = paste(
      "Haemophilus parasuis serovar 5 (cefquinome MIC 0.003 mg/L) for the",
      "in vitro dynamic time-kill experiments; MICs of 213 H. parasuis",
      "isolates from diseased pigs in China (August 2010 to July 2011)",
      "ranged 0.0015-16 mg/L, MIC50 0.125 and MIC90 8 mg/L (Figure 1)"
    ),
    disease_state = paste(
      "In vitro one-compartment dynamic infection model (60 mL central",
      "compartment, flow 0.37 mL/min, 36-37 C) simulating the serum",
      "profile of cefquinome in pigs, inoculum about 10^7 CFU/mL; ten",
      "doses of 0.28-341.45 ug into the central compartment plus a",
      "drug-free control, each in duplicate. Pig PK: Table 1 parameters",
      "from a previous pharmacokinetic study of cefquinome in pigs that",
      "the paper does not identify (the cited reference 19 is an in vitro",
      "methods paper)."
    ),
    dose_range = paste(
      "Monte Carlo simulation: intramuscular 2, 4, 8, 16, 32 and 60 mg/kg",
      "once daily and 1, 2, 4, 6, 8 and 16 mg/kg every 12 h"
    ),
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = paste(
      "PK/PD analysis in WinNonlin 6.1 (sigmoid Emax of the 24 h change in",
      "log10 CFU/mL against %T>MIC over 24 h). Published %T>MIC targets:",
      "38.7 for bacteriostasis, 60.9 for a 3 log10 reduction and 70.9 for",
      "a 4 log10 reduction. Monte Carlo with 5000 animals in Crystal Ball",
      "7.2.2; PK/PD cutoff 0.06 mg/L at 2 mg/kg once daily; 4 mg/kg every",
      "12 h was the suggested regimen."
    )
  )

  ini({
    # -----------------------------------------------------------------
    # Pig serum PK: one compartment, first-order IM absorption (eq. 2)
    # -----------------------------------------------------------------
    lka <- log(11.55)
    label("Absorption rate constant ka (1/h)") # Table 1 'T1/2ka (h)' 0.06: ka = ln(2)/0.06 = 11.552
    lkel <- log(0.2962)
    label("Elimination rate constant kel (1/h)") # Table 1 'T1/2beta (h)' 2.34: kel = ln(2)/2.34 = 0.29622
    lcl <- log(0.09)
    label("Apparent clearance CL/F (L/h/kg)") # Table 1 'CL/F(L/kg)' 0.09 (the time unit is missing in the table header)

    # Between-animal variability: Table 1 SDs of the Monte Carlo normal
    # distributions as log-normal etas with omega^2 = log(1 + CV^2).
    etalka ~ 0.2231 # Table 1 'T1/2ka' SD 0.03 on 0.06: CV 50.0 pct
    etalkel ~ 0.001478 # Table 1 'T1/2beta' SD 0.09 on 2.34: CV 3.85 pct
    etalcl ~ 0.1054 # Table 1 'CL/F' SD 0.03 on 0.09: CV 33.3 pct

    # MIC of the strain used in the time-kill experiments.
    mic <- fixed(0.003)
    label("Cefquinome MIC of the H. parasuis serovar 5 strain (mg/L)") # Methods 'Strains and antibiotic': MIC of 0.003 mg/L

    # -----------------------------------------------------------------
    # Sigmoid Emax on %T>MIC over 24 h (equation 1, Table 2)
    # -----------------------------------------------------------------
    e0 <- 1.6
    label("Change in H. parasuis count over 24 h without drug (log10 CFU/mL)") # Table 2 'Log E0 (cfu/mL)' = 1.6
    emax <- -4.7
    label("Change in H. parasuis count over 24 h at maximal drug effect (log10 CFU/mL)") # Table 2 'Log Emax (cfu/mL)' = -4.7, the asymptote of the Figure 3 curve
    lec50 <- log(48.9)
    label("Percent of 24 h with cefquinome above the MIC producing half the maximal effect EC50 (unitless)") # Table 2 'EC50 (h)' = 48.9 (a percentage of 24 h despite the printed unit)
    lhill <- log(4.7)
    label("Hill coefficient N of the time-above-MIC effect curve (unitless)") # Table 2 'Slope (N)' = 4.7

    # Inoculum, a design input.
    log10_cfu0 <- fixed(7)
    label("H. parasuis inoculum at the start of treatment (log10 CFU/mL)") # Methods 'In vitro time kill curves of CEQ': 10^7 cfu/mL

    addSd <- fixed(0)
    label("Additive residual SD on log_cfu (log10 CFU/mL)") # not reported
  })

  model({
    ka <- exp(lka + etalka)
    kel <- exp(lkel + etalkel)
    cl <- exp(lcl + etalcl)
    # Table 1 prints CL/F and the elimination half-life but no volume.
    vc <- cl / kel
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    # Total serum cefquinome (mg/L): dose in mg/kg over V/F in L/kg.
    Cc <- central / vc

    # Time (h) with serum cefquinome above the MIC during the first 24 h
    # after the first dose, as a percentage of 24 h; constant after 24 h.
    d/dt(t_above_mic) <- (Cc > mic) * (t < 24)
    pct_tmic <- 100 * t_above_mic / 24

    # Signed change in log10 CFU/mL over 24 h: e0 at zero exposure,
    # approaching emax at high exposure.
    dlog10cfu <- e0 + (emax - e0) * pct_tmic^hill / (pct_tmic^hill + ec50^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
