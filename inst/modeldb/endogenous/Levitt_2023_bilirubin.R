Levitt_2023_bilirubin <- function() {
  description <- paste(
    "Mechanistic steady-state model of plasma unconjugated (UB) and conjugated (CB) bilirubin",
    "in humans (Levitt 2023): four pools (plasma and hepatocyte UB and CB) with zero-order",
    "bilirubin production into plasma, competitive OATP uptake of UB and CB sharing one Vmax,",
    "passive UB permeability, glucuronidation, MRP efflux of CB back to plasma, biliary CB",
    "secretion and renal CB clearance. The authors publish the steady state only and print no",
    "pool volumes, so each balance is written over a notional 1-dL pool: the equilibrium is",
    "the authors' model, the time axis is a numerical relaxation device and is not physiological.",
    "Disease states are fixed multipliers on production (hemolysis), glucuronidation",
    "(Gilbert's, Crigler-Najjar), biliary secretion (Dubin-Johnson, biliary atresia) and a",
    "cirrhosis functional-impairment fraction. Deterministic: no IIV, no residual error.",
    sep = " "
  )
  reference <- paste(
    "Levitt DG, Levitt MD. Development of a Pharmacokinetic Model That Accounts for the Plasma",
    "Concentrations of Conjugated and Unconjugated Bilirubin Observed in a Variety of Disease",
    "States. Clin Exp Gastroenterol. 2023;16:277-289. doi:10.2147/CEG.S438140.",
    sep = " "
  )
  vignette <- "Levitt_2023_bilirubin"
  units <- list(time = "day", dosing = "mg", concentration = "mg/dL")

  paper_specific_parameters <- c("fold_kin", "f_liver_function")

  compartmentData <- list(
    central_unconjugated = list(
      analyte = "unconjugated bilirubin",
      units = "mg/dL",
      specimen = "plasma",
      verified = TRUE
    ),
    central_conjugated = list(analyte = "conjugated bilirubin", units = "mg/dL", specimen = "plasma", verified = TRUE),
    liver_unconjugated = list(
      analyte = "unconjugated bilirubin",
      units = "mg/dL",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_conjugated = list(analyte = "conjugated bilirubin", units = "mg/dL", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "Normal adults and hyperbilirubinemic pathologies: Gilbert's syndrome, Crigler-Najjar",
      "syndrome, hemolytic anemia, Dubin-Johnson syndrome, Rotor syndrome, biliary atresia and",
      "alcoholic cirrhosis"
    ),
    dose_range = "No drug administered; endogenous bilirubin production M = 250 mg/day.",
    notes = paste(
      "Not fitted to individual data. Parameters are calculated from literature summary",
      "values (Table 2): normal plasma UB 0.35 and CB 0.012 mg/dL, Rotor-syndrome plasma UB 2",
      "and CB 4 mg/dL (Namihisa and Yamaguchi), bilirubin production 250 mg/day, CB renal",
      "clearance 12 dL/day and an assumed OATP Km for CB of 0.2 mg/dL. The cirrhosis",
      "functional-impairment relation (eqs. 15-16) was set by trial and error against the Hur",
      "and Park regression of CB on total bilirubin in alcoholic cirrhosis."
    )
  )

  ini({
    # Table 2 parameters. Every value is a measurement, an assumption or a calculation
    # from those (none was estimated), so all are fixed.
    lkin <- fixed(log(250)); label("Rate of bilirubin (UB) production M (mg/day)") # Table 2 'M' = 250 mg/day (measurement)
    lcl_renal <- fixed(log(12)); label("Renal clearance of plasma CB, ClR (dL/day)") # Table 2 'ClR' = 12 dL/day (measurement)
    lcl_ugt <- fixed(log(714)); label("Hepatocyte UB glucuronidation clearance RGlu (dL/day)") # Table 2 'RGlu' = 714 dL/day (calculation, eq. 9)
    lcl_bile <- fixed(log(2082)); label("Hepatocyte CB biliary secretion clearance RBile (dL/day)") # Table 2 'RBile' = 2082 dL/day (calculation, eq. 10)
    lps_liver <- fixed(log(151)); label("Passive UB permeability between plasma and hepatocyte P (dL/day)") # Table 2 'P' = 151 dL/day (calculation, eq. 13)
    lcl_liver_efflux <- fixed(log(495)); label("Hepatocyte-to-plasma MRP efflux clearance of CB, RMRP (dL/day)") # Table 2 'RMRP' = 495 dL/day (calculation, eq. 12)
    lkm_conjugated <- fixed(log(0.2)); label("OATP Michaelis constant for CB, KCB (mg/dL)") # Table 2 'KCB' = 0.2 mg/dl (estimate from mouse OATP1B1 Km and 1-2% free CB)
    lkm_unconjugated <- fixed(log(1.382)); label("OATP Michaelis constant for UB, KUB (mg/dL)") # Table 2 'KUB' = 1.382 mg/dl (calculation, eqs. 8 and 14)
    lvmax <- fixed(log(1296)); label("OATP maximum uptake rate VM, shared by UB and CB (mg/day)") # Table 2 'VM' = 1296 mg/day (calculation, eq. 14)

    # Disease-state multipliers. All 1 in the normal state; override to simulate a pathology.
    fold_kin <- fixed(1); label("Fold increase in bilirubin production M, hemolysis (unitless)") # Table 5 'Fraction Increase in M' (1.0 = normal)
    frac_cl_ugt <- fixed(1); label("Fraction of normal glucuronidation clearance RGlu (fraction)") # Table 4 'Fraction Decrease in RGlu' (1.0 = normal)
    frac_cl_bile <- fixed(1); label("Fraction of normal biliary secretion clearance RBile (fraction)") # Table 3 'Fractional Decrease in RBile' (1.0 = normal)
    f_liver_function <- fixed(1); label("Cirrhosis functional impairment parameter FR (fraction)") # Eqs. 15-16 and Table 6 'Functional Impairment (FR)' (1.0 = normal)
  })

  model({
    # Cirrhosis (eqs. 15-16): VM and RBile scale by FR; P, RGlu and RMRP scale by the
    # milder kappa * FR, with kappa = 8 / (1 + 7 * FR). FR = 1 leaves every rate normal.
    kappa <- 8 / (1 + 7 * f_liver_function)

    kin <- exp(lkin) * fold_kin
    cl_renal <- exp(lcl_renal)
    vmax <- exp(lvmax) * f_liver_function
    cl_bile <- exp(lcl_bile) * frac_cl_bile * f_liver_function
    cl_ugt <- exp(lcl_ugt) * frac_cl_ugt * kappa * f_liver_function
    cl_liver_efflux <- exp(lcl_liver_efflux) * kappa * f_liver_function
    ps_liver <- exp(lps_liver) * kappa * f_liver_function
    km_unconjugated <- exp(lkm_unconjugated)
    km_conjugated <- exp(lkm_conjugated)

    # Fluxes in mg/day (eqs. 1-6). OATP uptake of UB and CB is mutually competitive
    # (eq. 1). The passive term uses the plasma-minus-cell UB gradient as in eqs. 7, 11
    # and 13; eq. 2 prints (UBp - CBp), a misprint.
    j_unconjugated <- vmax * central_unconjugated / (central_unconjugated + km_unconjugated + central_conjugated * km_unconjugated / km_conjugated)
    j_conjugated <- vmax * central_conjugated / (central_conjugated + km_conjugated + central_unconjugated * km_conjugated / km_unconjugated)
    j_p <- ps_liver * (central_unconjugated - liver_unconjugated)
    j_glu <- cl_ugt * liver_unconjugated
    j_mrp <- cl_liver_efflux * liver_conjugated
    j_bile <- cl_bile * liver_conjugated
    j_renal <- cl_renal * central_conjugated

    # Each state is a concentration (mg/dL) held in a notional 1-dL pool, so a flux in
    # mg/day changes it by the same number of mg/dL per day. Setting each balance to zero
    # gives the authors' steady-state equations 7-10; the pool size only sets how fast
    # the solve relaxes to that steady state.
    d/dt(central_unconjugated) <- kin - j_unconjugated - j_p
    d/dt(liver_unconjugated) <- j_unconjugated + j_p - j_glu
    d/dt(liver_conjugated) <- j_glu + j_conjugated - j_mrp - j_bile
    d/dt(central_conjugated) <- j_mrp - j_conjugated - j_renal

    Cc_unconjugated <- central_unconjugated
    Cc_conjugated <- central_conjugated
    bili_total <- central_unconjugated + central_conjugated
  })
}
