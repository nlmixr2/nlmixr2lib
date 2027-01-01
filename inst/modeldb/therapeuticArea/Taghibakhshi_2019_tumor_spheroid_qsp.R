Taghibakhshi_2019_tumor_spheroid_qsp <- function() {
  description <- paste(
    "QSP. In vitro (EMT6/Ro mouse mammary carcinoma multicellular spheroid in static, unlimited culture medium).",
    "Nutrient-limited avascular tumour-spheroid growth model of Taghibakhshi 2019, a modification of Lakshminarayanan et al.",
    "Glucose and oxygen diffuse into a spherical spheroid (radius R) from a medium held at constant concentration and are",
    "consumed by Michaelis-Menten kinetics: at the full rate in the proliferative zone (both nutrients above their critical",
    "concentrations), at half the rate in the quiescent zone (one nutrient below its critical value) and not at all in the",
    "necrotic core (both below). Tumour volume follows dV/dt = A (V - Vq) - Ap (V - Vn) - An Vn, with Vq the volume inside",
    "the quiescent boundary (quiescent zone plus necrotic core) and Vn the necrotic-core volume. The radial",
    "reaction-diffusion equations are discretised by the method of lines on",
    "97",
    "concentric shells per nutrient in the",
    "radial coordinate scaled by the current radius (xi = r / R, so the shells stretch as the spheroid grows; the",
    "frame-motion term xi (dR/dt / R) dC/dxi is included). States glucose_slab<k> and oxygen_slab<k> hold the shell",
    "concentrations (mM), shell 1 touching the medium and shell",
    "97 at the centre; shells 1-40 have width 0.0025 R",
    "and inner shells widen to at most 0.02 R. Zone membership of each shell uses a smooth switch",
    "0.5 + 0.5 tanh((C / Ccrit - 1) / eps_crit) in place of the paper's step at the critical concentration (eps_crit = 0.01,",
    "a numerical regularisation; see the vignette). The microfluidic (U-shaped barrier and microwell) simulations of the",
    "paper need a 3-D Navier-Stokes solution of the channel flow and are not part of this model. No drug and no",
    "variability: the model is fully deterministic.",
    sep = " "
  )
  reference <- paste(
    "Taghibakhshi A, Barisam M, Saidi MS, Kashaninejad N, Nguyen NT. Three-Dimensional Modeling of Avascular",
    "Tumor Growth in Both Static and Dynamic Culture Platforms. Micromachines (Basel). 2019;10(9):580.",
    "doi:10.3390/mi10090580. Equations 2-7 and Table 1.",
    sep = " "
  )
  vignette <- "Taghibakhshi_2019_tumor_spheroid"
  paper_specific_parameters <- c(
    "d_glucose",
    "d_oxygen",
    "ccrit_glucose",
    "ccrit_oxygen",
    "cmed_glucose",
    "cmed_oxygen",
    "width_switch_ccrit"
  )

  units <- list(
    time = "h",
    dosing = "none (no drug input; the medium glucose and oxygen concentrations are the parameters cmed_glucose and cmed_oxygen)",
    concentration = "mM (glucose and oxygen, 1 mM = 1 mol/m^3); tumour volume in mm^3"
  )

  compartmentData <- list(
    tumor = list(
      analyte = "tumour spheroid volume V",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    ),
    glucose_slab1 = list(
      analyte = "glucose, outermost shell, touching the medium (xi    0.9975 to         1)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab2 = list(
      analyte = "glucose, shell 2 of 97 counted from the surface (xi     0.995 to    0.9975)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab3 = list(
      analyte = "glucose, shell 3 of 97 counted from the surface (xi    0.9925 to     0.995)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab4 = list(
      analyte = "glucose, shell 4 of 97 counted from the surface (xi      0.99 to    0.9925)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab5 = list(
      analyte = "glucose, shell 5 of 97 counted from the surface (xi    0.9875 to      0.99)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab6 = list(
      analyte = "glucose, shell 6 of 97 counted from the surface (xi     0.985 to    0.9875)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab7 = list(
      analyte = "glucose, shell 7 of 97 counted from the surface (xi    0.9825 to     0.985)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab8 = list(
      analyte = "glucose, shell 8 of 97 counted from the surface (xi      0.98 to    0.9825)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab9 = list(
      analyte = "glucose, shell 9 of 97 counted from the surface (xi    0.9775 to      0.98)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab10 = list(
      analyte = "glucose, shell 10 of 97 counted from the surface (xi     0.975 to    0.9775)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab11 = list(
      analyte = "glucose, shell 11 of 97 counted from the surface (xi    0.9725 to     0.975)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab12 = list(
      analyte = "glucose, shell 12 of 97 counted from the surface (xi      0.97 to    0.9725)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab13 = list(
      analyte = "glucose, shell 13 of 97 counted from the surface (xi    0.9675 to      0.97)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab14 = list(
      analyte = "glucose, shell 14 of 97 counted from the surface (xi     0.965 to    0.9675)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab15 = list(
      analyte = "glucose, shell 15 of 97 counted from the surface (xi    0.9625 to     0.965)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab16 = list(
      analyte = "glucose, shell 16 of 97 counted from the surface (xi      0.96 to    0.9625)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab17 = list(
      analyte = "glucose, shell 17 of 97 counted from the surface (xi    0.9575 to      0.96)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab18 = list(
      analyte = "glucose, shell 18 of 97 counted from the surface (xi     0.955 to    0.9575)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab19 = list(
      analyte = "glucose, shell 19 of 97 counted from the surface (xi    0.9525 to     0.955)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab20 = list(
      analyte = "glucose, shell 20 of 97 counted from the surface (xi      0.95 to    0.9525)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab21 = list(
      analyte = "glucose, shell 21 of 97 counted from the surface (xi    0.9475 to      0.95)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab22 = list(
      analyte = "glucose, shell 22 of 97 counted from the surface (xi     0.945 to    0.9475)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab23 = list(
      analyte = "glucose, shell 23 of 97 counted from the surface (xi    0.9425 to     0.945)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab24 = list(
      analyte = "glucose, shell 24 of 97 counted from the surface (xi      0.94 to    0.9425)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab25 = list(
      analyte = "glucose, shell 25 of 97 counted from the surface (xi    0.9375 to      0.94)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab26 = list(
      analyte = "glucose, shell 26 of 97 counted from the surface (xi     0.935 to    0.9375)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab27 = list(
      analyte = "glucose, shell 27 of 97 counted from the surface (xi    0.9325 to     0.935)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab28 = list(
      analyte = "glucose, shell 28 of 97 counted from the surface (xi      0.93 to    0.9325)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab29 = list(
      analyte = "glucose, shell 29 of 97 counted from the surface (xi    0.9275 to      0.93)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab30 = list(
      analyte = "glucose, shell 30 of 97 counted from the surface (xi     0.925 to    0.9275)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab31 = list(
      analyte = "glucose, shell 31 of 97 counted from the surface (xi    0.9225 to     0.925)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab32 = list(
      analyte = "glucose, shell 32 of 97 counted from the surface (xi      0.92 to    0.9225)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab33 = list(
      analyte = "glucose, shell 33 of 97 counted from the surface (xi    0.9175 to      0.92)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab34 = list(
      analyte = "glucose, shell 34 of 97 counted from the surface (xi     0.915 to    0.9175)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab35 = list(
      analyte = "glucose, shell 35 of 97 counted from the surface (xi    0.9125 to     0.915)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab36 = list(
      analyte = "glucose, shell 36 of 97 counted from the surface (xi      0.91 to    0.9125)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab37 = list(
      analyte = "glucose, shell 37 of 97 counted from the surface (xi    0.9075 to      0.91)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab38 = list(
      analyte = "glucose, shell 38 of 97 counted from the surface (xi     0.905 to    0.9075)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab39 = list(
      analyte = "glucose, shell 39 of 97 counted from the surface (xi    0.9025 to     0.905)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab40 = list(
      analyte = "glucose, shell 40 of 97 counted from the surface (xi       0.9 to    0.9025)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab41 = list(
      analyte = "glucose, shell 41 of 97 counted from the surface (xi   0.89725 to       0.9)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab42 = list(
      analyte = "glucose, shell 42 of 97 counted from the surface (xi  0.894225 to   0.89725)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab43 = list(
      analyte = "glucose, shell 43 of 97 counted from the surface (xi 0.8908975 to  0.894225)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab44 = list(
      analyte = "glucose, shell 44 of 97 counted from the surface (xi 0.88723725 to 0.8908975)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab45 = list(
      analyte = "glucose, shell 45 of 97 counted from the surface (xi 0.88321097 to 0.88723725)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab46 = list(
      analyte = "glucose, shell 46 of 97 counted from the surface (xi 0.87878207 to 0.88321097)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab47 = list(
      analyte = "glucose, shell 47 of 97 counted from the surface (xi 0.87391028 to 0.87878207)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab48 = list(
      analyte = "glucose, shell 48 of 97 counted from the surface (xi 0.86855131 to 0.87391028)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab49 = list(
      analyte = "glucose, shell 49 of 97 counted from the surface (xi 0.86265644 to 0.86855131)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab50 = list(
      analyte = "glucose, shell 50 of 97 counted from the surface (xi 0.85617208 to 0.86265644)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab51 = list(
      analyte = "glucose, shell 51 of 97 counted from the surface (xi 0.84903929 to 0.85617208)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab52 = list(
      analyte = "glucose, shell 52 of 97 counted from the surface (xi 0.84119322 to 0.84903929)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab53 = list(
      analyte = "glucose, shell 53 of 97 counted from the surface (xi 0.83256254 to 0.84119322)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab54 = list(
      analyte = "glucose, shell 54 of 97 counted from the surface (xi 0.8230688 to 0.83256254)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab55 = list(
      analyte = "glucose, shell 55 of 97 counted from the surface (xi 0.81262568 to 0.8230688)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab56 = list(
      analyte = "glucose, shell 56 of 97 counted from the surface (xi 0.80113824 to 0.81262568)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab57 = list(
      analyte = "glucose, shell 57 of 97 counted from the surface (xi 0.78850207 to 0.80113824)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab58 = list(
      analyte = "glucose, shell 58 of 97 counted from the surface (xi 0.77460227 to 0.78850207)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab59 = list(
      analyte = "glucose, shell 59 of 97 counted from the surface (xi 0.7593125 to 0.77460227)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab60 = list(
      analyte = "glucose, shell 60 of 97 counted from the surface (xi 0.74249375 to 0.7593125)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab61 = list(
      analyte = "glucose, shell 61 of 97 counted from the surface (xi 0.72399313 to 0.74249375)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab62 = list(
      analyte = "glucose, shell 62 of 97 counted from the surface (xi 0.70399313 to 0.72399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab63 = list(
      analyte = "glucose, shell 63 of 97 counted from the surface (xi 0.68399313 to 0.70399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab64 = list(
      analyte = "glucose, shell 64 of 97 counted from the surface (xi 0.66399313 to 0.68399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab65 = list(
      analyte = "glucose, shell 65 of 97 counted from the surface (xi 0.64399313 to 0.66399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab66 = list(
      analyte = "glucose, shell 66 of 97 counted from the surface (xi 0.62399313 to 0.64399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab67 = list(
      analyte = "glucose, shell 67 of 97 counted from the surface (xi 0.60399313 to 0.62399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab68 = list(
      analyte = "glucose, shell 68 of 97 counted from the surface (xi 0.58399313 to 0.60399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab69 = list(
      analyte = "glucose, shell 69 of 97 counted from the surface (xi 0.56399313 to 0.58399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab70 = list(
      analyte = "glucose, shell 70 of 97 counted from the surface (xi 0.54399313 to 0.56399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab71 = list(
      analyte = "glucose, shell 71 of 97 counted from the surface (xi 0.52399313 to 0.54399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab72 = list(
      analyte = "glucose, shell 72 of 97 counted from the surface (xi 0.50399313 to 0.52399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab73 = list(
      analyte = "glucose, shell 73 of 97 counted from the surface (xi 0.48399313 to 0.50399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab74 = list(
      analyte = "glucose, shell 74 of 97 counted from the surface (xi 0.46399313 to 0.48399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab75 = list(
      analyte = "glucose, shell 75 of 97 counted from the surface (xi 0.44399313 to 0.46399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab76 = list(
      analyte = "glucose, shell 76 of 97 counted from the surface (xi 0.42399313 to 0.44399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab77 = list(
      analyte = "glucose, shell 77 of 97 counted from the surface (xi 0.40399313 to 0.42399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab78 = list(
      analyte = "glucose, shell 78 of 97 counted from the surface (xi 0.38399313 to 0.40399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab79 = list(
      analyte = "glucose, shell 79 of 97 counted from the surface (xi 0.36399313 to 0.38399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab80 = list(
      analyte = "glucose, shell 80 of 97 counted from the surface (xi 0.34399313 to 0.36399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab81 = list(
      analyte = "glucose, shell 81 of 97 counted from the surface (xi 0.32399313 to 0.34399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab82 = list(
      analyte = "glucose, shell 82 of 97 counted from the surface (xi 0.30399313 to 0.32399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab83 = list(
      analyte = "glucose, shell 83 of 97 counted from the surface (xi 0.28399313 to 0.30399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab84 = list(
      analyte = "glucose, shell 84 of 97 counted from the surface (xi 0.26399313 to 0.28399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab85 = list(
      analyte = "glucose, shell 85 of 97 counted from the surface (xi 0.24399313 to 0.26399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab86 = list(
      analyte = "glucose, shell 86 of 97 counted from the surface (xi 0.22399313 to 0.24399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab87 = list(
      analyte = "glucose, shell 87 of 97 counted from the surface (xi 0.20399313 to 0.22399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab88 = list(
      analyte = "glucose, shell 88 of 97 counted from the surface (xi 0.18399313 to 0.20399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab89 = list(
      analyte = "glucose, shell 89 of 97 counted from the surface (xi 0.16399313 to 0.18399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab90 = list(
      analyte = "glucose, shell 90 of 97 counted from the surface (xi 0.14399313 to 0.16399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab91 = list(
      analyte = "glucose, shell 91 of 97 counted from the surface (xi 0.12399313 to 0.14399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab92 = list(
      analyte = "glucose, shell 92 of 97 counted from the surface (xi 0.10399313 to 0.12399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab93 = list(
      analyte = "glucose, shell 93 of 97 counted from the surface (xi 0.083993127 to 0.10399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab94 = list(
      analyte = "glucose, shell 94 of 97 counted from the surface (xi 0.063993127 to 0.083993127)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab95 = list(
      analyte = "glucose, shell 95 of 97 counted from the surface (xi 0.043993127 to 0.063993127)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab96 = list(
      analyte = "glucose, shell 96 of 97 counted from the surface (xi 0.023993127 to 0.043993127)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    glucose_slab97 = list(
      analyte = "glucose, central shell (xi         0 to 0.023993127)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab1 = list(
      analyte = "oxygen, outermost shell, touching the medium (xi    0.9975 to         1)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab2 = list(
      analyte = "oxygen, shell 2 of 97 counted from the surface (xi     0.995 to    0.9975)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab3 = list(
      analyte = "oxygen, shell 3 of 97 counted from the surface (xi    0.9925 to     0.995)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab4 = list(
      analyte = "oxygen, shell 4 of 97 counted from the surface (xi      0.99 to    0.9925)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab5 = list(
      analyte = "oxygen, shell 5 of 97 counted from the surface (xi    0.9875 to      0.99)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab6 = list(
      analyte = "oxygen, shell 6 of 97 counted from the surface (xi     0.985 to    0.9875)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab7 = list(
      analyte = "oxygen, shell 7 of 97 counted from the surface (xi    0.9825 to     0.985)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab8 = list(
      analyte = "oxygen, shell 8 of 97 counted from the surface (xi      0.98 to    0.9825)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab9 = list(
      analyte = "oxygen, shell 9 of 97 counted from the surface (xi    0.9775 to      0.98)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab10 = list(
      analyte = "oxygen, shell 10 of 97 counted from the surface (xi     0.975 to    0.9775)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab11 = list(
      analyte = "oxygen, shell 11 of 97 counted from the surface (xi    0.9725 to     0.975)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab12 = list(
      analyte = "oxygen, shell 12 of 97 counted from the surface (xi      0.97 to    0.9725)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab13 = list(
      analyte = "oxygen, shell 13 of 97 counted from the surface (xi    0.9675 to      0.97)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab14 = list(
      analyte = "oxygen, shell 14 of 97 counted from the surface (xi     0.965 to    0.9675)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab15 = list(
      analyte = "oxygen, shell 15 of 97 counted from the surface (xi    0.9625 to     0.965)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab16 = list(
      analyte = "oxygen, shell 16 of 97 counted from the surface (xi      0.96 to    0.9625)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab17 = list(
      analyte = "oxygen, shell 17 of 97 counted from the surface (xi    0.9575 to      0.96)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab18 = list(
      analyte = "oxygen, shell 18 of 97 counted from the surface (xi     0.955 to    0.9575)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab19 = list(
      analyte = "oxygen, shell 19 of 97 counted from the surface (xi    0.9525 to     0.955)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab20 = list(
      analyte = "oxygen, shell 20 of 97 counted from the surface (xi      0.95 to    0.9525)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab21 = list(
      analyte = "oxygen, shell 21 of 97 counted from the surface (xi    0.9475 to      0.95)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab22 = list(
      analyte = "oxygen, shell 22 of 97 counted from the surface (xi     0.945 to    0.9475)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab23 = list(
      analyte = "oxygen, shell 23 of 97 counted from the surface (xi    0.9425 to     0.945)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab24 = list(
      analyte = "oxygen, shell 24 of 97 counted from the surface (xi      0.94 to    0.9425)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab25 = list(
      analyte = "oxygen, shell 25 of 97 counted from the surface (xi    0.9375 to      0.94)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab26 = list(
      analyte = "oxygen, shell 26 of 97 counted from the surface (xi     0.935 to    0.9375)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab27 = list(
      analyte = "oxygen, shell 27 of 97 counted from the surface (xi    0.9325 to     0.935)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab28 = list(
      analyte = "oxygen, shell 28 of 97 counted from the surface (xi      0.93 to    0.9325)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab29 = list(
      analyte = "oxygen, shell 29 of 97 counted from the surface (xi    0.9275 to      0.93)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab30 = list(
      analyte = "oxygen, shell 30 of 97 counted from the surface (xi     0.925 to    0.9275)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab31 = list(
      analyte = "oxygen, shell 31 of 97 counted from the surface (xi    0.9225 to     0.925)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab32 = list(
      analyte = "oxygen, shell 32 of 97 counted from the surface (xi      0.92 to    0.9225)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab33 = list(
      analyte = "oxygen, shell 33 of 97 counted from the surface (xi    0.9175 to      0.92)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab34 = list(
      analyte = "oxygen, shell 34 of 97 counted from the surface (xi     0.915 to    0.9175)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab35 = list(
      analyte = "oxygen, shell 35 of 97 counted from the surface (xi    0.9125 to     0.915)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab36 = list(
      analyte = "oxygen, shell 36 of 97 counted from the surface (xi      0.91 to    0.9125)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab37 = list(
      analyte = "oxygen, shell 37 of 97 counted from the surface (xi    0.9075 to      0.91)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab38 = list(
      analyte = "oxygen, shell 38 of 97 counted from the surface (xi     0.905 to    0.9075)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab39 = list(
      analyte = "oxygen, shell 39 of 97 counted from the surface (xi    0.9025 to     0.905)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab40 = list(
      analyte = "oxygen, shell 40 of 97 counted from the surface (xi       0.9 to    0.9025)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab41 = list(
      analyte = "oxygen, shell 41 of 97 counted from the surface (xi   0.89725 to       0.9)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab42 = list(
      analyte = "oxygen, shell 42 of 97 counted from the surface (xi  0.894225 to   0.89725)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab43 = list(
      analyte = "oxygen, shell 43 of 97 counted from the surface (xi 0.8908975 to  0.894225)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab44 = list(
      analyte = "oxygen, shell 44 of 97 counted from the surface (xi 0.88723725 to 0.8908975)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab45 = list(
      analyte = "oxygen, shell 45 of 97 counted from the surface (xi 0.88321097 to 0.88723725)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab46 = list(
      analyte = "oxygen, shell 46 of 97 counted from the surface (xi 0.87878207 to 0.88321097)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab47 = list(
      analyte = "oxygen, shell 47 of 97 counted from the surface (xi 0.87391028 to 0.87878207)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab48 = list(
      analyte = "oxygen, shell 48 of 97 counted from the surface (xi 0.86855131 to 0.87391028)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab49 = list(
      analyte = "oxygen, shell 49 of 97 counted from the surface (xi 0.86265644 to 0.86855131)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab50 = list(
      analyte = "oxygen, shell 50 of 97 counted from the surface (xi 0.85617208 to 0.86265644)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab51 = list(
      analyte = "oxygen, shell 51 of 97 counted from the surface (xi 0.84903929 to 0.85617208)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab52 = list(
      analyte = "oxygen, shell 52 of 97 counted from the surface (xi 0.84119322 to 0.84903929)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab53 = list(
      analyte = "oxygen, shell 53 of 97 counted from the surface (xi 0.83256254 to 0.84119322)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab54 = list(
      analyte = "oxygen, shell 54 of 97 counted from the surface (xi 0.8230688 to 0.83256254)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab55 = list(
      analyte = "oxygen, shell 55 of 97 counted from the surface (xi 0.81262568 to 0.8230688)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab56 = list(
      analyte = "oxygen, shell 56 of 97 counted from the surface (xi 0.80113824 to 0.81262568)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab57 = list(
      analyte = "oxygen, shell 57 of 97 counted from the surface (xi 0.78850207 to 0.80113824)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab58 = list(
      analyte = "oxygen, shell 58 of 97 counted from the surface (xi 0.77460227 to 0.78850207)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab59 = list(
      analyte = "oxygen, shell 59 of 97 counted from the surface (xi 0.7593125 to 0.77460227)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab60 = list(
      analyte = "oxygen, shell 60 of 97 counted from the surface (xi 0.74249375 to 0.7593125)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab61 = list(
      analyte = "oxygen, shell 61 of 97 counted from the surface (xi 0.72399313 to 0.74249375)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab62 = list(
      analyte = "oxygen, shell 62 of 97 counted from the surface (xi 0.70399313 to 0.72399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab63 = list(
      analyte = "oxygen, shell 63 of 97 counted from the surface (xi 0.68399313 to 0.70399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab64 = list(
      analyte = "oxygen, shell 64 of 97 counted from the surface (xi 0.66399313 to 0.68399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab65 = list(
      analyte = "oxygen, shell 65 of 97 counted from the surface (xi 0.64399313 to 0.66399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab66 = list(
      analyte = "oxygen, shell 66 of 97 counted from the surface (xi 0.62399313 to 0.64399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab67 = list(
      analyte = "oxygen, shell 67 of 97 counted from the surface (xi 0.60399313 to 0.62399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab68 = list(
      analyte = "oxygen, shell 68 of 97 counted from the surface (xi 0.58399313 to 0.60399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab69 = list(
      analyte = "oxygen, shell 69 of 97 counted from the surface (xi 0.56399313 to 0.58399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab70 = list(
      analyte = "oxygen, shell 70 of 97 counted from the surface (xi 0.54399313 to 0.56399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab71 = list(
      analyte = "oxygen, shell 71 of 97 counted from the surface (xi 0.52399313 to 0.54399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab72 = list(
      analyte = "oxygen, shell 72 of 97 counted from the surface (xi 0.50399313 to 0.52399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab73 = list(
      analyte = "oxygen, shell 73 of 97 counted from the surface (xi 0.48399313 to 0.50399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab74 = list(
      analyte = "oxygen, shell 74 of 97 counted from the surface (xi 0.46399313 to 0.48399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab75 = list(
      analyte = "oxygen, shell 75 of 97 counted from the surface (xi 0.44399313 to 0.46399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab76 = list(
      analyte = "oxygen, shell 76 of 97 counted from the surface (xi 0.42399313 to 0.44399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab77 = list(
      analyte = "oxygen, shell 77 of 97 counted from the surface (xi 0.40399313 to 0.42399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab78 = list(
      analyte = "oxygen, shell 78 of 97 counted from the surface (xi 0.38399313 to 0.40399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab79 = list(
      analyte = "oxygen, shell 79 of 97 counted from the surface (xi 0.36399313 to 0.38399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab80 = list(
      analyte = "oxygen, shell 80 of 97 counted from the surface (xi 0.34399313 to 0.36399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab81 = list(
      analyte = "oxygen, shell 81 of 97 counted from the surface (xi 0.32399313 to 0.34399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab82 = list(
      analyte = "oxygen, shell 82 of 97 counted from the surface (xi 0.30399313 to 0.32399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab83 = list(
      analyte = "oxygen, shell 83 of 97 counted from the surface (xi 0.28399313 to 0.30399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab84 = list(
      analyte = "oxygen, shell 84 of 97 counted from the surface (xi 0.26399313 to 0.28399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab85 = list(
      analyte = "oxygen, shell 85 of 97 counted from the surface (xi 0.24399313 to 0.26399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab86 = list(
      analyte = "oxygen, shell 86 of 97 counted from the surface (xi 0.22399313 to 0.24399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab87 = list(
      analyte = "oxygen, shell 87 of 97 counted from the surface (xi 0.20399313 to 0.22399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab88 = list(
      analyte = "oxygen, shell 88 of 97 counted from the surface (xi 0.18399313 to 0.20399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab89 = list(
      analyte = "oxygen, shell 89 of 97 counted from the surface (xi 0.16399313 to 0.18399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab90 = list(
      analyte = "oxygen, shell 90 of 97 counted from the surface (xi 0.14399313 to 0.16399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab91 = list(
      analyte = "oxygen, shell 91 of 97 counted from the surface (xi 0.12399313 to 0.14399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab92 = list(
      analyte = "oxygen, shell 92 of 97 counted from the surface (xi 0.10399313 to 0.12399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab93 = list(
      analyte = "oxygen, shell 93 of 97 counted from the surface (xi 0.083993127 to 0.10399313)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab94 = list(
      analyte = "oxygen, shell 94 of 97 counted from the surface (xi 0.063993127 to 0.083993127)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab95 = list(
      analyte = "oxygen, shell 95 of 97 counted from the surface (xi 0.043993127 to 0.063993127)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab96 = list(
      analyte = "oxygen, shell 96 of 97 counted from the surface (xi 0.023993127 to 0.043993127)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    ),
    oxygen_slab97 = list(
      analyte = "oxygen, central shell (xi         0 to 0.023993127)",
      units = "mM",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (EMT6/Ro mouse mammary carcinoma spheroids)",
    n_subjects = NA_integer_,
    disease_state = "avascular multicellular tumour spheroid (no drug)",
    notes = paste(
      "No subjects: a deterministic simulation model with literature parameters for EMT6/Ro spheroids (Table 1).",
      "It was compared with the Freyer and Sutherland spinner-flask growth data of EMT6/Ro spheroids in 0.8 mM",
      "glucose and 0.28 mM oxygen (Figure 3a); the growth rate A comes from the 21-h cell doubling time of those data.",
      sep = " "
    )
  )

  ini({
    # Growth equation (Equation 5; Table 1)
    kgrow <- fixed(0.033); label("Proliferation rate constant A (1/h)") # Table 1 A = 3.3 x 10^-2 1/h (from the 21-h exponential cell doubling time, footnote)
    kdeath <- fixed(1.2153e-9); label("Apoptosis rate constant Ap (1/s)") # Table 1 Ap = 1.2153 x 10^-9 1/s (Mahmood et al.)
    kdeg_necrotic <- fixed(2e-6); label("Necrosis rate constant An (1/s)") # Table 1 An = 2 x 10^-6 1/s (Mahmood et al.)

    # Nutrient transport and consumption in EMT6/Ro tissue (Equations 2-4; Table 1)
    d_glucose <- fixed(4.22e-11); label("Diffusion coefficient of glucose in EMT6/Ro tissue D1 (m^2/s)") # Table 1 D1 = 4.22 x 10^-11 m^2/s
    d_oxygen <- fixed(1.65e-9); label("Diffusion coefficient of oxygen in EMT6/Ro tissue D2 (m^2/s)") # Table 1 D2 = 1.65 x 10^-9 m^2/s
    vmax_glucose <- fixed(4.36e-2); label("Maximum glucose consumption rate V1 (mol/m^3/s)") # Table 1 V1 = 4.36 x 10^-2 mol/m3/s
    vmax_oxygen <- fixed(2.74e-2); label("Maximum oxygen consumption rate V2 (mol/m^3/s)") # Table 1 V2 = 2.74 x 10^-2 mol/m3/s
    km_glucose <- fixed(4e-2); label("Michaelis constant of glucose consumption K1 (mM)") # Table 1 K1 = 4 x 10^-2 mol/m3
    km_oxygen <- fixed(4.64e-3); label("Michaelis constant of oxygen consumption K2 (mM)") # Table 1 K2 = 4.64 x 10^-3 mol/m3 (Casciari et al.)
    ccrit_glucose <- fixed(0.06); label("Critical glucose concentration (mM)") # Table 1 C glucose-critical = 0.06 mM
    ccrit_oxygen <- fixed(0.02); label("Critical oxygen concentration (mM)") # Table 1 C O2-critical = 0.02 mM

    # Culture conditions and initial size (Sections 2.1.3, 2.4 and 3.1.1)
    cmed_glucose <- fixed(0.8); label("Glucose concentration of the culture medium (mM)") # Section 2.4 and Figure 3a: 0.8 mM glucose (0.6-1 mM in Figure 4a)
    cmed_oxygen <- fixed(0.28); label("Oxygen concentration of the culture medium (mM)") # Section 2.4 and Figure 3a: 0.28 mM oxygen (0.22-0.34 mM in Figure 4a)
    rbase_radius_spheroid <- fixed(0.024286); label("Initial spheroid radius (mm)") # Section 3.1.1: initial radius 24.286 um (Figures 4a and 5)

    # Numerical regularisation of the zone switch (not from the paper)
    width_switch_ccrit <- fixed(0.01); label("Relative width of the smooth switch at the critical concentrations (fraction)") # Maintainers' choice (not in the paper); 0.003 changes the 550-h tumour volume by 0.006% and the necrotic volume by 0.04%
  })
  model({
    # Unit conversions to the model's h, mm and mM (1 mol/m^3 = 1 mM)
    dc_glucose <- d_glucose * 1e6 * 3600
    dc_oxygen <- d_oxygen * 1e6 * 3600
    vm_glucose <- vmax_glucose * 3600
    vm_oxygen <- vmax_oxygen * 3600
    kapop <- kdeath * 3600
    knecr <- kdeg_necrotic * 3600

    # Spheroid radius (mm) from the volume state (mm^3)
    rad <- (3 * tumor / (4 * pi))^(1 / 3)

    # Zone switches per shell: fg / fo are ~1 when the shell's glucose / oxygen is
    # above its critical value and ~0 below (Figure 1 zone definitions).
    fg1 <- 0.5 + 0.5 * tanh((glucose_slab1 / ccrit_glucose - 1) / width_switch_ccrit)
    fo1 <- 0.5 + 0.5 * tanh((oxygen_slab1 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg2 <- 0.5 + 0.5 * tanh((glucose_slab2 / ccrit_glucose - 1) / width_switch_ccrit)
    fo2 <- 0.5 + 0.5 * tanh((oxygen_slab2 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg3 <- 0.5 + 0.5 * tanh((glucose_slab3 / ccrit_glucose - 1) / width_switch_ccrit)
    fo3 <- 0.5 + 0.5 * tanh((oxygen_slab3 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg4 <- 0.5 + 0.5 * tanh((glucose_slab4 / ccrit_glucose - 1) / width_switch_ccrit)
    fo4 <- 0.5 + 0.5 * tanh((oxygen_slab4 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg5 <- 0.5 + 0.5 * tanh((glucose_slab5 / ccrit_glucose - 1) / width_switch_ccrit)
    fo5 <- 0.5 + 0.5 * tanh((oxygen_slab5 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg6 <- 0.5 + 0.5 * tanh((glucose_slab6 / ccrit_glucose - 1) / width_switch_ccrit)
    fo6 <- 0.5 + 0.5 * tanh((oxygen_slab6 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg7 <- 0.5 + 0.5 * tanh((glucose_slab7 / ccrit_glucose - 1) / width_switch_ccrit)
    fo7 <- 0.5 + 0.5 * tanh((oxygen_slab7 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg8 <- 0.5 + 0.5 * tanh((glucose_slab8 / ccrit_glucose - 1) / width_switch_ccrit)
    fo8 <- 0.5 + 0.5 * tanh((oxygen_slab8 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg9 <- 0.5 + 0.5 * tanh((glucose_slab9 / ccrit_glucose - 1) / width_switch_ccrit)
    fo9 <- 0.5 + 0.5 * tanh((oxygen_slab9 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg10 <- 0.5 + 0.5 * tanh((glucose_slab10 / ccrit_glucose - 1) / width_switch_ccrit)
    fo10 <- 0.5 + 0.5 * tanh((oxygen_slab10 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg11 <- 0.5 + 0.5 * tanh((glucose_slab11 / ccrit_glucose - 1) / width_switch_ccrit)
    fo11 <- 0.5 + 0.5 * tanh((oxygen_slab11 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg12 <- 0.5 + 0.5 * tanh((glucose_slab12 / ccrit_glucose - 1) / width_switch_ccrit)
    fo12 <- 0.5 + 0.5 * tanh((oxygen_slab12 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg13 <- 0.5 + 0.5 * tanh((glucose_slab13 / ccrit_glucose - 1) / width_switch_ccrit)
    fo13 <- 0.5 + 0.5 * tanh((oxygen_slab13 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg14 <- 0.5 + 0.5 * tanh((glucose_slab14 / ccrit_glucose - 1) / width_switch_ccrit)
    fo14 <- 0.5 + 0.5 * tanh((oxygen_slab14 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg15 <- 0.5 + 0.5 * tanh((glucose_slab15 / ccrit_glucose - 1) / width_switch_ccrit)
    fo15 <- 0.5 + 0.5 * tanh((oxygen_slab15 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg16 <- 0.5 + 0.5 * tanh((glucose_slab16 / ccrit_glucose - 1) / width_switch_ccrit)
    fo16 <- 0.5 + 0.5 * tanh((oxygen_slab16 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg17 <- 0.5 + 0.5 * tanh((glucose_slab17 / ccrit_glucose - 1) / width_switch_ccrit)
    fo17 <- 0.5 + 0.5 * tanh((oxygen_slab17 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg18 <- 0.5 + 0.5 * tanh((glucose_slab18 / ccrit_glucose - 1) / width_switch_ccrit)
    fo18 <- 0.5 + 0.5 * tanh((oxygen_slab18 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg19 <- 0.5 + 0.5 * tanh((glucose_slab19 / ccrit_glucose - 1) / width_switch_ccrit)
    fo19 <- 0.5 + 0.5 * tanh((oxygen_slab19 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg20 <- 0.5 + 0.5 * tanh((glucose_slab20 / ccrit_glucose - 1) / width_switch_ccrit)
    fo20 <- 0.5 + 0.5 * tanh((oxygen_slab20 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg21 <- 0.5 + 0.5 * tanh((glucose_slab21 / ccrit_glucose - 1) / width_switch_ccrit)
    fo21 <- 0.5 + 0.5 * tanh((oxygen_slab21 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg22 <- 0.5 + 0.5 * tanh((glucose_slab22 / ccrit_glucose - 1) / width_switch_ccrit)
    fo22 <- 0.5 + 0.5 * tanh((oxygen_slab22 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg23 <- 0.5 + 0.5 * tanh((glucose_slab23 / ccrit_glucose - 1) / width_switch_ccrit)
    fo23 <- 0.5 + 0.5 * tanh((oxygen_slab23 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg24 <- 0.5 + 0.5 * tanh((glucose_slab24 / ccrit_glucose - 1) / width_switch_ccrit)
    fo24 <- 0.5 + 0.5 * tanh((oxygen_slab24 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg25 <- 0.5 + 0.5 * tanh((glucose_slab25 / ccrit_glucose - 1) / width_switch_ccrit)
    fo25 <- 0.5 + 0.5 * tanh((oxygen_slab25 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg26 <- 0.5 + 0.5 * tanh((glucose_slab26 / ccrit_glucose - 1) / width_switch_ccrit)
    fo26 <- 0.5 + 0.5 * tanh((oxygen_slab26 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg27 <- 0.5 + 0.5 * tanh((glucose_slab27 / ccrit_glucose - 1) / width_switch_ccrit)
    fo27 <- 0.5 + 0.5 * tanh((oxygen_slab27 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg28 <- 0.5 + 0.5 * tanh((glucose_slab28 / ccrit_glucose - 1) / width_switch_ccrit)
    fo28 <- 0.5 + 0.5 * tanh((oxygen_slab28 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg29 <- 0.5 + 0.5 * tanh((glucose_slab29 / ccrit_glucose - 1) / width_switch_ccrit)
    fo29 <- 0.5 + 0.5 * tanh((oxygen_slab29 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg30 <- 0.5 + 0.5 * tanh((glucose_slab30 / ccrit_glucose - 1) / width_switch_ccrit)
    fo30 <- 0.5 + 0.5 * tanh((oxygen_slab30 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg31 <- 0.5 + 0.5 * tanh((glucose_slab31 / ccrit_glucose - 1) / width_switch_ccrit)
    fo31 <- 0.5 + 0.5 * tanh((oxygen_slab31 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg32 <- 0.5 + 0.5 * tanh((glucose_slab32 / ccrit_glucose - 1) / width_switch_ccrit)
    fo32 <- 0.5 + 0.5 * tanh((oxygen_slab32 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg33 <- 0.5 + 0.5 * tanh((glucose_slab33 / ccrit_glucose - 1) / width_switch_ccrit)
    fo33 <- 0.5 + 0.5 * tanh((oxygen_slab33 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg34 <- 0.5 + 0.5 * tanh((glucose_slab34 / ccrit_glucose - 1) / width_switch_ccrit)
    fo34 <- 0.5 + 0.5 * tanh((oxygen_slab34 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg35 <- 0.5 + 0.5 * tanh((glucose_slab35 / ccrit_glucose - 1) / width_switch_ccrit)
    fo35 <- 0.5 + 0.5 * tanh((oxygen_slab35 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg36 <- 0.5 + 0.5 * tanh((glucose_slab36 / ccrit_glucose - 1) / width_switch_ccrit)
    fo36 <- 0.5 + 0.5 * tanh((oxygen_slab36 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg37 <- 0.5 + 0.5 * tanh((glucose_slab37 / ccrit_glucose - 1) / width_switch_ccrit)
    fo37 <- 0.5 + 0.5 * tanh((oxygen_slab37 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg38 <- 0.5 + 0.5 * tanh((glucose_slab38 / ccrit_glucose - 1) / width_switch_ccrit)
    fo38 <- 0.5 + 0.5 * tanh((oxygen_slab38 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg39 <- 0.5 + 0.5 * tanh((glucose_slab39 / ccrit_glucose - 1) / width_switch_ccrit)
    fo39 <- 0.5 + 0.5 * tanh((oxygen_slab39 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg40 <- 0.5 + 0.5 * tanh((glucose_slab40 / ccrit_glucose - 1) / width_switch_ccrit)
    fo40 <- 0.5 + 0.5 * tanh((oxygen_slab40 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg41 <- 0.5 + 0.5 * tanh((glucose_slab41 / ccrit_glucose - 1) / width_switch_ccrit)
    fo41 <- 0.5 + 0.5 * tanh((oxygen_slab41 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg42 <- 0.5 + 0.5 * tanh((glucose_slab42 / ccrit_glucose - 1) / width_switch_ccrit)
    fo42 <- 0.5 + 0.5 * tanh((oxygen_slab42 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg43 <- 0.5 + 0.5 * tanh((glucose_slab43 / ccrit_glucose - 1) / width_switch_ccrit)
    fo43 <- 0.5 + 0.5 * tanh((oxygen_slab43 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg44 <- 0.5 + 0.5 * tanh((glucose_slab44 / ccrit_glucose - 1) / width_switch_ccrit)
    fo44 <- 0.5 + 0.5 * tanh((oxygen_slab44 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg45 <- 0.5 + 0.5 * tanh((glucose_slab45 / ccrit_glucose - 1) / width_switch_ccrit)
    fo45 <- 0.5 + 0.5 * tanh((oxygen_slab45 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg46 <- 0.5 + 0.5 * tanh((glucose_slab46 / ccrit_glucose - 1) / width_switch_ccrit)
    fo46 <- 0.5 + 0.5 * tanh((oxygen_slab46 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg47 <- 0.5 + 0.5 * tanh((glucose_slab47 / ccrit_glucose - 1) / width_switch_ccrit)
    fo47 <- 0.5 + 0.5 * tanh((oxygen_slab47 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg48 <- 0.5 + 0.5 * tanh((glucose_slab48 / ccrit_glucose - 1) / width_switch_ccrit)
    fo48 <- 0.5 + 0.5 * tanh((oxygen_slab48 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg49 <- 0.5 + 0.5 * tanh((glucose_slab49 / ccrit_glucose - 1) / width_switch_ccrit)
    fo49 <- 0.5 + 0.5 * tanh((oxygen_slab49 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg50 <- 0.5 + 0.5 * tanh((glucose_slab50 / ccrit_glucose - 1) / width_switch_ccrit)
    fo50 <- 0.5 + 0.5 * tanh((oxygen_slab50 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg51 <- 0.5 + 0.5 * tanh((glucose_slab51 / ccrit_glucose - 1) / width_switch_ccrit)
    fo51 <- 0.5 + 0.5 * tanh((oxygen_slab51 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg52 <- 0.5 + 0.5 * tanh((glucose_slab52 / ccrit_glucose - 1) / width_switch_ccrit)
    fo52 <- 0.5 + 0.5 * tanh((oxygen_slab52 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg53 <- 0.5 + 0.5 * tanh((glucose_slab53 / ccrit_glucose - 1) / width_switch_ccrit)
    fo53 <- 0.5 + 0.5 * tanh((oxygen_slab53 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg54 <- 0.5 + 0.5 * tanh((glucose_slab54 / ccrit_glucose - 1) / width_switch_ccrit)
    fo54 <- 0.5 + 0.5 * tanh((oxygen_slab54 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg55 <- 0.5 + 0.5 * tanh((glucose_slab55 / ccrit_glucose - 1) / width_switch_ccrit)
    fo55 <- 0.5 + 0.5 * tanh((oxygen_slab55 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg56 <- 0.5 + 0.5 * tanh((glucose_slab56 / ccrit_glucose - 1) / width_switch_ccrit)
    fo56 <- 0.5 + 0.5 * tanh((oxygen_slab56 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg57 <- 0.5 + 0.5 * tanh((glucose_slab57 / ccrit_glucose - 1) / width_switch_ccrit)
    fo57 <- 0.5 + 0.5 * tanh((oxygen_slab57 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg58 <- 0.5 + 0.5 * tanh((glucose_slab58 / ccrit_glucose - 1) / width_switch_ccrit)
    fo58 <- 0.5 + 0.5 * tanh((oxygen_slab58 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg59 <- 0.5 + 0.5 * tanh((glucose_slab59 / ccrit_glucose - 1) / width_switch_ccrit)
    fo59 <- 0.5 + 0.5 * tanh((oxygen_slab59 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg60 <- 0.5 + 0.5 * tanh((glucose_slab60 / ccrit_glucose - 1) / width_switch_ccrit)
    fo60 <- 0.5 + 0.5 * tanh((oxygen_slab60 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg61 <- 0.5 + 0.5 * tanh((glucose_slab61 / ccrit_glucose - 1) / width_switch_ccrit)
    fo61 <- 0.5 + 0.5 * tanh((oxygen_slab61 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg62 <- 0.5 + 0.5 * tanh((glucose_slab62 / ccrit_glucose - 1) / width_switch_ccrit)
    fo62 <- 0.5 + 0.5 * tanh((oxygen_slab62 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg63 <- 0.5 + 0.5 * tanh((glucose_slab63 / ccrit_glucose - 1) / width_switch_ccrit)
    fo63 <- 0.5 + 0.5 * tanh((oxygen_slab63 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg64 <- 0.5 + 0.5 * tanh((glucose_slab64 / ccrit_glucose - 1) / width_switch_ccrit)
    fo64 <- 0.5 + 0.5 * tanh((oxygen_slab64 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg65 <- 0.5 + 0.5 * tanh((glucose_slab65 / ccrit_glucose - 1) / width_switch_ccrit)
    fo65 <- 0.5 + 0.5 * tanh((oxygen_slab65 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg66 <- 0.5 + 0.5 * tanh((glucose_slab66 / ccrit_glucose - 1) / width_switch_ccrit)
    fo66 <- 0.5 + 0.5 * tanh((oxygen_slab66 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg67 <- 0.5 + 0.5 * tanh((glucose_slab67 / ccrit_glucose - 1) / width_switch_ccrit)
    fo67 <- 0.5 + 0.5 * tanh((oxygen_slab67 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg68 <- 0.5 + 0.5 * tanh((glucose_slab68 / ccrit_glucose - 1) / width_switch_ccrit)
    fo68 <- 0.5 + 0.5 * tanh((oxygen_slab68 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg69 <- 0.5 + 0.5 * tanh((glucose_slab69 / ccrit_glucose - 1) / width_switch_ccrit)
    fo69 <- 0.5 + 0.5 * tanh((oxygen_slab69 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg70 <- 0.5 + 0.5 * tanh((glucose_slab70 / ccrit_glucose - 1) / width_switch_ccrit)
    fo70 <- 0.5 + 0.5 * tanh((oxygen_slab70 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg71 <- 0.5 + 0.5 * tanh((glucose_slab71 / ccrit_glucose - 1) / width_switch_ccrit)
    fo71 <- 0.5 + 0.5 * tanh((oxygen_slab71 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg72 <- 0.5 + 0.5 * tanh((glucose_slab72 / ccrit_glucose - 1) / width_switch_ccrit)
    fo72 <- 0.5 + 0.5 * tanh((oxygen_slab72 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg73 <- 0.5 + 0.5 * tanh((glucose_slab73 / ccrit_glucose - 1) / width_switch_ccrit)
    fo73 <- 0.5 + 0.5 * tanh((oxygen_slab73 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg74 <- 0.5 + 0.5 * tanh((glucose_slab74 / ccrit_glucose - 1) / width_switch_ccrit)
    fo74 <- 0.5 + 0.5 * tanh((oxygen_slab74 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg75 <- 0.5 + 0.5 * tanh((glucose_slab75 / ccrit_glucose - 1) / width_switch_ccrit)
    fo75 <- 0.5 + 0.5 * tanh((oxygen_slab75 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg76 <- 0.5 + 0.5 * tanh((glucose_slab76 / ccrit_glucose - 1) / width_switch_ccrit)
    fo76 <- 0.5 + 0.5 * tanh((oxygen_slab76 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg77 <- 0.5 + 0.5 * tanh((glucose_slab77 / ccrit_glucose - 1) / width_switch_ccrit)
    fo77 <- 0.5 + 0.5 * tanh((oxygen_slab77 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg78 <- 0.5 + 0.5 * tanh((glucose_slab78 / ccrit_glucose - 1) / width_switch_ccrit)
    fo78 <- 0.5 + 0.5 * tanh((oxygen_slab78 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg79 <- 0.5 + 0.5 * tanh((glucose_slab79 / ccrit_glucose - 1) / width_switch_ccrit)
    fo79 <- 0.5 + 0.5 * tanh((oxygen_slab79 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg80 <- 0.5 + 0.5 * tanh((glucose_slab80 / ccrit_glucose - 1) / width_switch_ccrit)
    fo80 <- 0.5 + 0.5 * tanh((oxygen_slab80 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg81 <- 0.5 + 0.5 * tanh((glucose_slab81 / ccrit_glucose - 1) / width_switch_ccrit)
    fo81 <- 0.5 + 0.5 * tanh((oxygen_slab81 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg82 <- 0.5 + 0.5 * tanh((glucose_slab82 / ccrit_glucose - 1) / width_switch_ccrit)
    fo82 <- 0.5 + 0.5 * tanh((oxygen_slab82 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg83 <- 0.5 + 0.5 * tanh((glucose_slab83 / ccrit_glucose - 1) / width_switch_ccrit)
    fo83 <- 0.5 + 0.5 * tanh((oxygen_slab83 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg84 <- 0.5 + 0.5 * tanh((glucose_slab84 / ccrit_glucose - 1) / width_switch_ccrit)
    fo84 <- 0.5 + 0.5 * tanh((oxygen_slab84 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg85 <- 0.5 + 0.5 * tanh((glucose_slab85 / ccrit_glucose - 1) / width_switch_ccrit)
    fo85 <- 0.5 + 0.5 * tanh((oxygen_slab85 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg86 <- 0.5 + 0.5 * tanh((glucose_slab86 / ccrit_glucose - 1) / width_switch_ccrit)
    fo86 <- 0.5 + 0.5 * tanh((oxygen_slab86 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg87 <- 0.5 + 0.5 * tanh((glucose_slab87 / ccrit_glucose - 1) / width_switch_ccrit)
    fo87 <- 0.5 + 0.5 * tanh((oxygen_slab87 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg88 <- 0.5 + 0.5 * tanh((glucose_slab88 / ccrit_glucose - 1) / width_switch_ccrit)
    fo88 <- 0.5 + 0.5 * tanh((oxygen_slab88 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg89 <- 0.5 + 0.5 * tanh((glucose_slab89 / ccrit_glucose - 1) / width_switch_ccrit)
    fo89 <- 0.5 + 0.5 * tanh((oxygen_slab89 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg90 <- 0.5 + 0.5 * tanh((glucose_slab90 / ccrit_glucose - 1) / width_switch_ccrit)
    fo90 <- 0.5 + 0.5 * tanh((oxygen_slab90 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg91 <- 0.5 + 0.5 * tanh((glucose_slab91 / ccrit_glucose - 1) / width_switch_ccrit)
    fo91 <- 0.5 + 0.5 * tanh((oxygen_slab91 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg92 <- 0.5 + 0.5 * tanh((glucose_slab92 / ccrit_glucose - 1) / width_switch_ccrit)
    fo92 <- 0.5 + 0.5 * tanh((oxygen_slab92 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg93 <- 0.5 + 0.5 * tanh((glucose_slab93 / ccrit_glucose - 1) / width_switch_ccrit)
    fo93 <- 0.5 + 0.5 * tanh((oxygen_slab93 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg94 <- 0.5 + 0.5 * tanh((glucose_slab94 / ccrit_glucose - 1) / width_switch_ccrit)
    fo94 <- 0.5 + 0.5 * tanh((oxygen_slab94 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg95 <- 0.5 + 0.5 * tanh((glucose_slab95 / ccrit_glucose - 1) / width_switch_ccrit)
    fo95 <- 0.5 + 0.5 * tanh((oxygen_slab95 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg96 <- 0.5 + 0.5 * tanh((glucose_slab96 / ccrit_glucose - 1) / width_switch_ccrit)
    fo96 <- 0.5 + 0.5 * tanh((oxygen_slab96 / ccrit_oxygen - 1) / width_switch_ccrit)
    fg97 <- 0.5 + 0.5 * tanh((glucose_slab97 / ccrit_glucose - 1) / width_switch_ccrit)
    fo97 <- 0.5 + 0.5 * tanh((oxygen_slab97 / ccrit_oxygen - 1) / width_switch_ccrit)

    # Fractions of the spheroid volume inside the quiescent boundary (not both
    # nutrients above critical) and in the necrotic core (both below critical);
    # coefficients are the shell volumes as fractions of 4/3 pi R^3.
    fvq <- 0.0074812656 * (1 - fg1 * fo1) +
      0.0074438594 * (1 - fg2 * fo2) +
      0.0074065469 * (1 - fg3 * fo3) +
      0.0073693281 * (1 - fg4 * fo4) +
      0.0073322031 * (1 - fg5 * fo5) +
      0.0072951719 * (1 - fg6 * fo6) +
      0.0072582344 * (1 - fg7 * fo7) +
      0.0072213906 * (1 - fg8 * fo8) +
      0.0071846406 * (1 - fg9 * fo9) +
      0.0071479844 * (1 - fg10 * fo10) +
      0.0071114219 * (1 - fg11 * fo11) +
      0.0070749531 * (1 - fg12 * fo12) +
      0.0070385781 * (1 - fg13 * fo13) +
      0.0070022969 * (1 - fg14 * fo14) +
      0.0069661094 * (1 - fg15 * fo15) +
      0.0069300156 * (1 - fg16 * fo16) +
      0.0068940156 * (1 - fg17 * fo17) +
      0.0068581094 * (1 - fg18 * fo18) +
      0.0068222969 * (1 - fg19 * fo19) +
      0.0067865781 * (1 - fg20 * fo20) +
      0.0067509531 * (1 - fg21 * fo21) +
      0.0067154219 * (1 - fg22 * fo22) +
      0.0066799844 * (1 - fg23 * fo23) +
      0.0066446406 * (1 - fg24 * fo24) +
      0.0066093906 * (1 - fg25 * fo25) +
      0.0065742344 * (1 - fg26 * fo26) +
      0.0065391719 * (1 - fg27 * fo27) +
      0.0065042031 * (1 - fg28 * fo28) +
      0.0064693281 * (1 - fg29 * fo29) +
      0.0064345469 * (1 - fg30 * fo30) +
      0.0063998594 * (1 - fg31 * fo31) +
      0.0063652656 * (1 - fg32 * fo32) +
      0.0063307656 * (1 - fg33 * fo33) +
      0.0062963594 * (1 - fg34 * fo34) +
      0.0062620469 * (1 - fg35 * fo35) +
      0.0062278281 * (1 - fg36 * fo36) +
      0.0061937031 * (1 - fg37 * fo37) +
      0.0061596719 * (1 - fg38 * fo38) +
      0.0061257344 * (1 - fg39 * fo39) +
      0.0060918906 * (1 - fg40 * fo40) +
      0.006662102 * (1 - fg41 * fo41) +
      0.0072812939 * (1 - fg42 * fo42) +
      0.0079527234 * (1 - fg43 * fo43) +
      0.008679645 * (1 - fg44 * fo44) +
      0.0094652461 * (1 - fg45 * fo45) +
      0.010312565 * (1 - fg46 * fo46) +
      0.011224385 * (1 - fg47 * fo47) +
      0.012203111 * (1 - fg48 * fo48) +
      0.013250598 * (1 - fg49 * fo49) +
      0.014367966 * (1 - fg50 * fo50) +
      0.01555535 * (1 - fg51 * fo51) +
      0.016811618 * (1 - fg52 * fo52) +
      0.018134024 * (1 - fg53 * fo53) +
      0.019517802 * (1 - fg54 * fo54) +
      0.020955683 * (1 - fg55 * fo55) +
      0.02243735 * (1 - fg56 * fo56) +
      0.023948802 * (1 - fg57 * fo57) +
      0.025471645 * (1 - fg58 * fo58) +
      0.02698231 * (1 - fg59 * fo59) +
      0.028451223 * (1 - fg60 * fo60) +
      0.029841941 * (1 - fg61 * fo61) +
      0.030589171 * (1 - fg62 * fo62) +
      0.028899588 * (1 - fg63 * fo63) +
      0.027258004 * (1 - fg64 * fo64) +
      0.025664421 * (1 - fg65 * fo65) +
      0.024118837 * (1 - fg66 * fo66) +
      0.022621254 * (1 - fg67 * fo67) +
      0.02117167 * (1 - fg68 * fo68) +
      0.019770087 * (1 - fg69 * fo69) +
      0.018416503 * (1 - fg70 * fo70) +
      0.01711092 * (1 - fg71 * fo71) +
      0.015853336 * (1 - fg72 * fo72) +
      0.014643753 * (1 - fg73 * fo73) +
      0.013482169 * (1 - fg74 * fo74) +
      0.012368586 * (1 - fg75 * fo75) +
      0.011303002 * (1 - fg76 * fo76) +
      0.010285419 * (1 - fg77 * fo77) +
      0.009315835 * (1 - fg78 * fo78) +
      0.0083942515 * (1 - fg79 * fo79) +
      0.007520668 * (1 - fg80 * fo80) +
      0.0066950845 * (1 - fg81 * fo81) +
      0.005917501 * (1 - fg82 * fo82) +
      0.0051879175 * (1 - fg83 * fo83) +
      0.004506334 * (1 - fg84 * fo84) +
      0.0038727505 * (1 - fg85 * fo85) +
      0.003287167 * (1 - fg86 * fo86) +
      0.0027495835 * (1 - fg87 * fo87) +
        0.00226 * (1 - fg88 * fo88) +
      0.0018184165 * (1 - fg89 * fo89) +
      0.001424833 * (1 - fg90 * fo90) +
      0.0010792495 * (1 - fg91 * fo91) +
      0.00078166597 * (1 - fg92 * fo92) +
      0.00053208247 * (1 - fg93 * fo93) +
      0.00033049897 * (1 - fg94 * fo94) +
      0.00017691546 * (1 - fg95 * fo95) +
      7.1331959e-05 * (1 - fg96 * fo96) +
      1.3812126e-05 * (1 - fg97 * fo97)
    fvn <- 0.0074812656 * (1 - fg1) * (1 - fo1) +
      0.0074438594 * (1 - fg2) * (1 - fo2) +
      0.0074065469 * (1 - fg3) * (1 - fo3) +
      0.0073693281 * (1 - fg4) * (1 - fo4) +
      0.0073322031 * (1 - fg5) * (1 - fo5) +
      0.0072951719 * (1 - fg6) * (1 - fo6) +
      0.0072582344 * (1 - fg7) * (1 - fo7) +
      0.0072213906 * (1 - fg8) * (1 - fo8) +
      0.0071846406 * (1 - fg9) * (1 - fo9) +
      0.0071479844 * (1 - fg10) * (1 - fo10) +
      0.0071114219 * (1 - fg11) * (1 - fo11) +
      0.0070749531 * (1 - fg12) * (1 - fo12) +
      0.0070385781 * (1 - fg13) * (1 - fo13) +
      0.0070022969 * (1 - fg14) * (1 - fo14) +
      0.0069661094 * (1 - fg15) * (1 - fo15) +
      0.0069300156 * (1 - fg16) * (1 - fo16) +
      0.0068940156 * (1 - fg17) * (1 - fo17) +
      0.0068581094 * (1 - fg18) * (1 - fo18) +
      0.0068222969 * (1 - fg19) * (1 - fo19) +
      0.0067865781 * (1 - fg20) * (1 - fo20) +
      0.0067509531 * (1 - fg21) * (1 - fo21) +
      0.0067154219 * (1 - fg22) * (1 - fo22) +
      0.0066799844 * (1 - fg23) * (1 - fo23) +
      0.0066446406 * (1 - fg24) * (1 - fo24) +
      0.0066093906 * (1 - fg25) * (1 - fo25) +
      0.0065742344 * (1 - fg26) * (1 - fo26) +
      0.0065391719 * (1 - fg27) * (1 - fo27) +
      0.0065042031 * (1 - fg28) * (1 - fo28) +
      0.0064693281 * (1 - fg29) * (1 - fo29) +
      0.0064345469 * (1 - fg30) * (1 - fo30) +
      0.0063998594 * (1 - fg31) * (1 - fo31) +
      0.0063652656 * (1 - fg32) * (1 - fo32) +
      0.0063307656 * (1 - fg33) * (1 - fo33) +
      0.0062963594 * (1 - fg34) * (1 - fo34) +
      0.0062620469 * (1 - fg35) * (1 - fo35) +
      0.0062278281 * (1 - fg36) * (1 - fo36) +
      0.0061937031 * (1 - fg37) * (1 - fo37) +
      0.0061596719 * (1 - fg38) * (1 - fo38) +
      0.0061257344 * (1 - fg39) * (1 - fo39) +
      0.0060918906 * (1 - fg40) * (1 - fo40) +
      0.006662102 * (1 - fg41) * (1 - fo41) +
      0.0072812939 * (1 - fg42) * (1 - fo42) +
      0.0079527234 * (1 - fg43) * (1 - fo43) +
      0.008679645 * (1 - fg44) * (1 - fo44) +
      0.0094652461 * (1 - fg45) * (1 - fo45) +
      0.010312565 * (1 - fg46) * (1 - fo46) +
      0.011224385 * (1 - fg47) * (1 - fo47) +
      0.012203111 * (1 - fg48) * (1 - fo48) +
      0.013250598 * (1 - fg49) * (1 - fo49) +
      0.014367966 * (1 - fg50) * (1 - fo50) +
      0.01555535 * (1 - fg51) * (1 - fo51) +
      0.016811618 * (1 - fg52) * (1 - fo52) +
      0.018134024 * (1 - fg53) * (1 - fo53) +
      0.019517802 * (1 - fg54) * (1 - fo54) +
      0.020955683 * (1 - fg55) * (1 - fo55) +
      0.02243735 * (1 - fg56) * (1 - fo56) +
      0.023948802 * (1 - fg57) * (1 - fo57) +
      0.025471645 * (1 - fg58) * (1 - fo58) +
      0.02698231 * (1 - fg59) * (1 - fo59) +
      0.028451223 * (1 - fg60) * (1 - fo60) +
      0.029841941 * (1 - fg61) * (1 - fo61) +
      0.030589171 * (1 - fg62) * (1 - fo62) +
      0.028899588 * (1 - fg63) * (1 - fo63) +
      0.027258004 * (1 - fg64) * (1 - fo64) +
      0.025664421 * (1 - fg65) * (1 - fo65) +
      0.024118837 * (1 - fg66) * (1 - fo66) +
      0.022621254 * (1 - fg67) * (1 - fo67) +
      0.02117167 * (1 - fg68) * (1 - fo68) +
      0.019770087 * (1 - fg69) * (1 - fo69) +
      0.018416503 * (1 - fg70) * (1 - fo70) +
      0.01711092 * (1 - fg71) * (1 - fo71) +
      0.015853336 * (1 - fg72) * (1 - fo72) +
      0.014643753 * (1 - fg73) * (1 - fo73) +
      0.013482169 * (1 - fg74) * (1 - fo74) +
      0.012368586 * (1 - fg75) * (1 - fo75) +
      0.011303002 * (1 - fg76) * (1 - fo76) +
      0.010285419 * (1 - fg77) * (1 - fo77) +
      0.009315835 * (1 - fg78) * (1 - fo78) +
      0.0083942515 * (1 - fg79) * (1 - fo79) +
      0.007520668 * (1 - fg80) * (1 - fo80) +
      0.0066950845 * (1 - fg81) * (1 - fo81) +
      0.005917501 * (1 - fg82) * (1 - fo82) +
      0.0051879175 * (1 - fg83) * (1 - fo83) +
      0.004506334 * (1 - fg84) * (1 - fo84) +
      0.0038727505 * (1 - fg85) * (1 - fo85) +
      0.003287167 * (1 - fg86) * (1 - fo86) +
      0.0027495835 * (1 - fg87) * (1 - fo87) +
        0.00226 * (1 - fg88) * (1 - fo88) +
      0.0018184165 * (1 - fg89) * (1 - fo89) +
      0.001424833 * (1 - fg90) * (1 - fo90) +
      0.0010792495 * (1 - fg91) * (1 - fo91) +
      0.00078166597 * (1 - fg92) * (1 - fo92) +
      0.00053208247 * (1 - fg93) * (1 - fo93) +
      0.00033049897 * (1 - fg94) * (1 - fo94) +
      0.00017691546 * (1 - fg95) * (1 - fo95) +
      7.1331959e-05 * (1 - fg96) * (1 - fo96) +
      1.3812126e-05 * (1 - fg97) * (1 - fo97)
    vol_nonprolif <- fvq * tumor
    vol_necrotic <- fvn * tumor
    vol_quiescent <- vol_nonprolif - vol_necrotic

    # Equation 5: tumour growth
    dvol <- kgrow * (tumor - vol_nonprolif) - kapop * (tumor - vol_necrotic) - knecr * vol_necrotic
    drad <- dvol / (4 * pi * rad^2)
    d/dt(tumor) <- dvol
    tumor(0) <- 4 / 3 * pi * rbase_radius_spheroid^3

    # Equations 2-4 by the method of lines in xi = r / R. Each line is
    # diffusion (finite-volume, spherical) + frame motion - zone-weighted
    # Michaelis-Menten consumption (factor 1, 1/2 or 0 by zone). Equation 7:
    # the medium concentration is the boundary value at xi = 1; symmetry at
    # the centre.
    d/dt(glucose_slab1) <- dc_glucose / rad^2 * (     2400 * (cmed_glucose - glucose_slab1) - 1194.0075 * (glucose_slab1 - glucose_slab2)) / 0.0074812656 +       799 * drad / rad * (cmed_glucose - glucose_slab1) - 0.5 * (fg1 + fo1) * vm_glucose * glucose_slab1 / (km_glucose + glucose_slab1)
    d/dt(glucose_slab2) <- dc_glucose / rad^2 * (1194.0075 * (glucose_slab1 - glucose_slab2) -   1188.03 * (glucose_slab2 - glucose_slab3)) / 0.0074438594 +     398.5 * drad / rad * (glucose_slab1 - glucose_slab2) - 0.5 * (fg2 + fo2) * vm_glucose * glucose_slab2 / (km_glucose + glucose_slab2)
    d/dt(glucose_slab3) <- dc_glucose / rad^2 * (  1188.03 * (glucose_slab2 - glucose_slab3) - 1182.0675 * (glucose_slab3 - glucose_slab4)) / 0.0074065469 +     397.5 * drad / rad * (glucose_slab2 - glucose_slab3) - 0.5 * (fg3 + fo3) * vm_glucose * glucose_slab3 / (km_glucose + glucose_slab3)
    d/dt(glucose_slab4) <- dc_glucose / rad^2 * (1182.0675 * (glucose_slab3 - glucose_slab4) -   1176.12 * (glucose_slab4 - glucose_slab5)) / 0.0073693281 +     396.5 * drad / rad * (glucose_slab3 - glucose_slab4) - 0.5 * (fg4 + fo4) * vm_glucose * glucose_slab4 / (km_glucose + glucose_slab4)
    d/dt(glucose_slab5) <- dc_glucose / rad^2 * (  1176.12 * (glucose_slab4 - glucose_slab5) - 1170.1875 * (glucose_slab5 - glucose_slab6)) / 0.0073322031 +     395.5 * drad / rad * (glucose_slab4 - glucose_slab5) - 0.5 * (fg5 + fo5) * vm_glucose * glucose_slab5 / (km_glucose + glucose_slab5)
    d/dt(glucose_slab6) <- dc_glucose / rad^2 * (1170.1875 * (glucose_slab5 - glucose_slab6) -   1164.27 * (glucose_slab6 - glucose_slab7)) / 0.0072951719 +     394.5 * drad / rad * (glucose_slab5 - glucose_slab6) - 0.5 * (fg6 + fo6) * vm_glucose * glucose_slab6 / (km_glucose + glucose_slab6)
    d/dt(glucose_slab7) <- dc_glucose / rad^2 * (  1164.27 * (glucose_slab6 - glucose_slab7) - 1158.3675 * (glucose_slab7 - glucose_slab8)) / 0.0072582344 +     393.5 * drad / rad * (glucose_slab6 - glucose_slab7) - 0.5 * (fg7 + fo7) * vm_glucose * glucose_slab7 / (km_glucose + glucose_slab7)
    d/dt(glucose_slab8) <- dc_glucose / rad^2 * (1158.3675 * (glucose_slab7 - glucose_slab8) -   1152.48 * (glucose_slab8 - glucose_slab9)) / 0.0072213906 +     392.5 * drad / rad * (glucose_slab7 - glucose_slab8) - 0.5 * (fg8 + fo8) * vm_glucose * glucose_slab8 / (km_glucose + glucose_slab8)
    d/dt(glucose_slab9) <- dc_glucose / rad^2 * (  1152.48 * (glucose_slab8 - glucose_slab9) - 1146.6075 * (glucose_slab9 - glucose_slab10)) / 0.0071846406 +     391.5 * drad / rad * (glucose_slab8 - glucose_slab9) - 0.5 * (fg9 + fo9) * vm_glucose * glucose_slab9 / (km_glucose + glucose_slab9)
    d/dt(glucose_slab10) <- dc_glucose / rad^2 * (1146.6075 * (glucose_slab9 - glucose_slab10) -   1140.75 * (glucose_slab10 - glucose_slab11)) / 0.0071479844 +     390.5 * drad / rad * (glucose_slab9 - glucose_slab10) - 0.5 * (fg10 + fo10) * vm_glucose * glucose_slab10 / (km_glucose + glucose_slab10)
    d/dt(glucose_slab11) <- dc_glucose / rad^2 * (  1140.75 * (glucose_slab10 - glucose_slab11) - 1134.9075 * (glucose_slab11 - glucose_slab12)) / 0.0071114219 +     389.5 * drad / rad * (glucose_slab10 - glucose_slab11) - 0.5 * (fg11 + fo11) * vm_glucose * glucose_slab11 / (km_glucose + glucose_slab11)
    d/dt(glucose_slab12) <- dc_glucose / rad^2 * (1134.9075 * (glucose_slab11 - glucose_slab12) -   1129.08 * (glucose_slab12 - glucose_slab13)) / 0.0070749531 +     388.5 * drad / rad * (glucose_slab11 - glucose_slab12) - 0.5 * (fg12 + fo12) * vm_glucose * glucose_slab12 / (km_glucose + glucose_slab12)
    d/dt(glucose_slab13) <- dc_glucose / rad^2 * (  1129.08 * (glucose_slab12 - glucose_slab13) - 1123.2675 * (glucose_slab13 - glucose_slab14)) / 0.0070385781 +     387.5 * drad / rad * (glucose_slab12 - glucose_slab13) - 0.5 * (fg13 + fo13) * vm_glucose * glucose_slab13 / (km_glucose + glucose_slab13)
    d/dt(glucose_slab14) <- dc_glucose / rad^2 * (1123.2675 * (glucose_slab13 - glucose_slab14) -   1117.47 * (glucose_slab14 - glucose_slab15)) / 0.0070022969 +     386.5 * drad / rad * (glucose_slab13 - glucose_slab14) - 0.5 * (fg14 + fo14) * vm_glucose * glucose_slab14 / (km_glucose + glucose_slab14)
    d/dt(glucose_slab15) <- dc_glucose / rad^2 * (  1117.47 * (glucose_slab14 - glucose_slab15) - 1111.6875 * (glucose_slab15 - glucose_slab16)) / 0.0069661094 +     385.5 * drad / rad * (glucose_slab14 - glucose_slab15) - 0.5 * (fg15 + fo15) * vm_glucose * glucose_slab15 / (km_glucose + glucose_slab15)
    d/dt(glucose_slab16) <- dc_glucose / rad^2 * (1111.6875 * (glucose_slab15 - glucose_slab16) -   1105.92 * (glucose_slab16 - glucose_slab17)) / 0.0069300156 +     384.5 * drad / rad * (glucose_slab15 - glucose_slab16) - 0.5 * (fg16 + fo16) * vm_glucose * glucose_slab16 / (km_glucose + glucose_slab16)
    d/dt(glucose_slab17) <- dc_glucose / rad^2 * (  1105.92 * (glucose_slab16 - glucose_slab17) - 1100.1675 * (glucose_slab17 - glucose_slab18)) / 0.0068940156 +     383.5 * drad / rad * (glucose_slab16 - glucose_slab17) - 0.5 * (fg17 + fo17) * vm_glucose * glucose_slab17 / (km_glucose + glucose_slab17)
    d/dt(glucose_slab18) <- dc_glucose / rad^2 * (1100.1675 * (glucose_slab17 - glucose_slab18) -   1094.43 * (glucose_slab18 - glucose_slab19)) / 0.0068581094 +     382.5 * drad / rad * (glucose_slab17 - glucose_slab18) - 0.5 * (fg18 + fo18) * vm_glucose * glucose_slab18 / (km_glucose + glucose_slab18)
    d/dt(glucose_slab19) <- dc_glucose / rad^2 * (  1094.43 * (glucose_slab18 - glucose_slab19) - 1088.7075 * (glucose_slab19 - glucose_slab20)) / 0.0068222969 +     381.5 * drad / rad * (glucose_slab18 - glucose_slab19) - 0.5 * (fg19 + fo19) * vm_glucose * glucose_slab19 / (km_glucose + glucose_slab19)
    d/dt(glucose_slab20) <- dc_glucose / rad^2 * (1088.7075 * (glucose_slab19 - glucose_slab20) -      1083 * (glucose_slab20 - glucose_slab21)) / 0.0067865781 +     380.5 * drad / rad * (glucose_slab19 - glucose_slab20) - 0.5 * (fg20 + fo20) * vm_glucose * glucose_slab20 / (km_glucose + glucose_slab20)
    d/dt(glucose_slab21) <- dc_glucose / rad^2 * (     1083 * (glucose_slab20 - glucose_slab21) - 1077.3075 * (glucose_slab21 - glucose_slab22)) / 0.0067509531 +     379.5 * drad / rad * (glucose_slab20 - glucose_slab21) - 0.5 * (fg21 + fo21) * vm_glucose * glucose_slab21 / (km_glucose + glucose_slab21)
    d/dt(glucose_slab22) <- dc_glucose / rad^2 * (1077.3075 * (glucose_slab21 - glucose_slab22) -   1071.63 * (glucose_slab22 - glucose_slab23)) / 0.0067154219 +     378.5 * drad / rad * (glucose_slab21 - glucose_slab22) - 0.5 * (fg22 + fo22) * vm_glucose * glucose_slab22 / (km_glucose + glucose_slab22)
    d/dt(glucose_slab23) <- dc_glucose / rad^2 * (  1071.63 * (glucose_slab22 - glucose_slab23) - 1065.9675 * (glucose_slab23 - glucose_slab24)) / 0.0066799844 +     377.5 * drad / rad * (glucose_slab22 - glucose_slab23) - 0.5 * (fg23 + fo23) * vm_glucose * glucose_slab23 / (km_glucose + glucose_slab23)
    d/dt(glucose_slab24) <- dc_glucose / rad^2 * (1065.9675 * (glucose_slab23 - glucose_slab24) -   1060.32 * (glucose_slab24 - glucose_slab25)) / 0.0066446406 +     376.5 * drad / rad * (glucose_slab23 - glucose_slab24) - 0.5 * (fg24 + fo24) * vm_glucose * glucose_slab24 / (km_glucose + glucose_slab24)
    d/dt(glucose_slab25) <- dc_glucose / rad^2 * (  1060.32 * (glucose_slab24 - glucose_slab25) - 1054.6875 * (glucose_slab25 - glucose_slab26)) / 0.0066093906 +     375.5 * drad / rad * (glucose_slab24 - glucose_slab25) - 0.5 * (fg25 + fo25) * vm_glucose * glucose_slab25 / (km_glucose + glucose_slab25)
    d/dt(glucose_slab26) <- dc_glucose / rad^2 * (1054.6875 * (glucose_slab25 - glucose_slab26) -   1049.07 * (glucose_slab26 - glucose_slab27)) / 0.0065742344 +     374.5 * drad / rad * (glucose_slab25 - glucose_slab26) - 0.5 * (fg26 + fo26) * vm_glucose * glucose_slab26 / (km_glucose + glucose_slab26)
    d/dt(glucose_slab27) <- dc_glucose / rad^2 * (  1049.07 * (glucose_slab26 - glucose_slab27) - 1043.4675 * (glucose_slab27 - glucose_slab28)) / 0.0065391719 +     373.5 * drad / rad * (glucose_slab26 - glucose_slab27) - 0.5 * (fg27 + fo27) * vm_glucose * glucose_slab27 / (km_glucose + glucose_slab27)
    d/dt(glucose_slab28) <- dc_glucose / rad^2 * (1043.4675 * (glucose_slab27 - glucose_slab28) -   1037.88 * (glucose_slab28 - glucose_slab29)) / 0.0065042031 +     372.5 * drad / rad * (glucose_slab27 - glucose_slab28) - 0.5 * (fg28 + fo28) * vm_glucose * glucose_slab28 / (km_glucose + glucose_slab28)
    d/dt(glucose_slab29) <- dc_glucose / rad^2 * (  1037.88 * (glucose_slab28 - glucose_slab29) - 1032.3075 * (glucose_slab29 - glucose_slab30)) / 0.0064693281 +     371.5 * drad / rad * (glucose_slab28 - glucose_slab29) - 0.5 * (fg29 + fo29) * vm_glucose * glucose_slab29 / (km_glucose + glucose_slab29)
    d/dt(glucose_slab30) <- dc_glucose / rad^2 * (1032.3075 * (glucose_slab29 - glucose_slab30) -   1026.75 * (glucose_slab30 - glucose_slab31)) / 0.0064345469 +     370.5 * drad / rad * (glucose_slab29 - glucose_slab30) - 0.5 * (fg30 + fo30) * vm_glucose * glucose_slab30 / (km_glucose + glucose_slab30)
    d/dt(glucose_slab31) <- dc_glucose / rad^2 * (  1026.75 * (glucose_slab30 - glucose_slab31) - 1021.2075 * (glucose_slab31 - glucose_slab32)) / 0.0063998594 +     369.5 * drad / rad * (glucose_slab30 - glucose_slab31) - 0.5 * (fg31 + fo31) * vm_glucose * glucose_slab31 / (km_glucose + glucose_slab31)
    d/dt(glucose_slab32) <- dc_glucose / rad^2 * (1021.2075 * (glucose_slab31 - glucose_slab32) -   1015.68 * (glucose_slab32 - glucose_slab33)) / 0.0063652656 +     368.5 * drad / rad * (glucose_slab31 - glucose_slab32) - 0.5 * (fg32 + fo32) * vm_glucose * glucose_slab32 / (km_glucose + glucose_slab32)
    d/dt(glucose_slab33) <- dc_glucose / rad^2 * (  1015.68 * (glucose_slab32 - glucose_slab33) - 1010.1675 * (glucose_slab33 - glucose_slab34)) / 0.0063307656 +     367.5 * drad / rad * (glucose_slab32 - glucose_slab33) - 0.5 * (fg33 + fo33) * vm_glucose * glucose_slab33 / (km_glucose + glucose_slab33)
    d/dt(glucose_slab34) <- dc_glucose / rad^2 * (1010.1675 * (glucose_slab33 - glucose_slab34) -   1004.67 * (glucose_slab34 - glucose_slab35)) / 0.0062963594 +     366.5 * drad / rad * (glucose_slab33 - glucose_slab34) - 0.5 * (fg34 + fo34) * vm_glucose * glucose_slab34 / (km_glucose + glucose_slab34)
    d/dt(glucose_slab35) <- dc_glucose / rad^2 * (  1004.67 * (glucose_slab34 - glucose_slab35) -  999.1875 * (glucose_slab35 - glucose_slab36)) / 0.0062620469 +     365.5 * drad / rad * (glucose_slab34 - glucose_slab35) - 0.5 * (fg35 + fo35) * vm_glucose * glucose_slab35 / (km_glucose + glucose_slab35)
    d/dt(glucose_slab36) <- dc_glucose / rad^2 * ( 999.1875 * (glucose_slab35 - glucose_slab36) -    993.72 * (glucose_slab36 - glucose_slab37)) / 0.0062278281 +     364.5 * drad / rad * (glucose_slab35 - glucose_slab36) - 0.5 * (fg36 + fo36) * vm_glucose * glucose_slab36 / (km_glucose + glucose_slab36)
    d/dt(glucose_slab37) <- dc_glucose / rad^2 * (   993.72 * (glucose_slab36 - glucose_slab37) -  988.2675 * (glucose_slab37 - glucose_slab38)) / 0.0061937031 +     363.5 * drad / rad * (glucose_slab36 - glucose_slab37) - 0.5 * (fg37 + fo37) * vm_glucose * glucose_slab37 / (km_glucose + glucose_slab37)
    d/dt(glucose_slab38) <- dc_glucose / rad^2 * ( 988.2675 * (glucose_slab37 - glucose_slab38) -    982.83 * (glucose_slab38 - glucose_slab39)) / 0.0061596719 +     362.5 * drad / rad * (glucose_slab37 - glucose_slab38) - 0.5 * (fg38 + fo38) * vm_glucose * glucose_slab38 / (km_glucose + glucose_slab38)
    d/dt(glucose_slab39) <- dc_glucose / rad^2 * (   982.83 * (glucose_slab38 - glucose_slab39) -  977.4075 * (glucose_slab39 - glucose_slab40)) / 0.0061257344 +     361.5 * drad / rad * (glucose_slab38 - glucose_slab39) - 0.5 * (fg39 + fo39) * vm_glucose * glucose_slab39 / (km_glucose + glucose_slab39)
    d/dt(glucose_slab40) <- dc_glucose / rad^2 * ( 977.4075 * (glucose_slab39 - glucose_slab40) - 925.71429 * (glucose_slab40 - glucose_slab41)) / 0.0060918906 +     360.5 * drad / rad * (glucose_slab39 - glucose_slab40) - 0.5 * (fg40 + fo40) * vm_glucose * glucose_slab40 / (km_glucose + glucose_slab40)
    d/dt(glucose_slab41) <- dc_glucose / rad^2 * (925.71429 * (glucose_slab40 - glucose_slab41) - 836.42344 * (glucose_slab41 - glucose_slab42)) / 0.006662102 + 342.33333 * drad / rad * (glucose_slab40 - glucose_slab41) - 0.5 * (fg41 + fo41) * vm_glucose * glucose_slab41 / (km_glucose + glucose_slab41)
    d/dt(glucose_slab42) <- dc_glucose / rad^2 * (836.42344 * (glucose_slab41 - glucose_slab42) - 755.26645 * (glucose_slab42 - glucose_slab43)) / 0.0072812939 + 310.21212 * drad / rad * (glucose_slab41 - glucose_slab42) - 0.5 * (fg42 + fo42) * vm_glucose * glucose_slab42 / (km_glucose + glucose_slab42)
    d/dt(glucose_slab43) <- dc_glucose / rad^2 * (755.26645 * (glucose_slab42 - glucose_slab43) - 681.50551 * (glucose_slab43 - glucose_slab44)) / 0.0079527234 + 281.01102 * drad / rad * (glucose_slab42 - glucose_slab43) - 0.5 * (fg43 + fo43) * vm_glucose * glucose_slab43 / (km_glucose + glucose_slab43)
    d/dt(glucose_slab44) <- dc_glucose / rad^2 * (681.50551 * (glucose_slab43 - glucose_slab44) - 614.47008 * (glucose_slab44 - glucose_slab45)) / 0.008679645 + 254.46456 * drad / rad * (glucose_slab43 - glucose_slab44) - 0.5 * (fg44 + fo44) * vm_glucose * glucose_slab44 / (km_glucose + glucose_slab44)
    d/dt(glucose_slab45) <- dc_glucose / rad^2 * (614.47008 * (glucose_slab44 - glucose_slab45) - 553.55074 * (glucose_slab45 - glucose_slab46)) / 0.0094652461 + 230.33142 * drad / rad * (glucose_slab44 - glucose_slab45) - 0.5 * (fg45 + fo45) * vm_glucose * glucose_slab45 / (km_glucose + glucose_slab45)
    d/dt(glucose_slab46) <- dc_glucose / rad^2 * (553.55074 * (glucose_slab45 - glucose_slab46) - 498.19368 * (glucose_slab46 - glucose_slab47)) / 0.010312565 +  208.3922 * drad / rad * (glucose_slab45 - glucose_slab46) - 0.5 * (fg46 + fo46) * vm_glucose * glucose_slab46 / (km_glucose + glucose_slab46)
    d/dt(glucose_slab47) <- dc_glucose / rad^2 * (498.19368 * (glucose_slab46 - glucose_slab47) - 447.89565 * (glucose_slab47 - glucose_slab48)) / 0.011224385 + 188.44746 * drad / rad * (glucose_slab46 - glucose_slab47) - 0.5 * (fg47 + fo47) * vm_glucose * glucose_slab47 / (km_glucose + glucose_slab47)
    d/dt(glucose_slab48) <- dc_glucose / rad^2 * (447.89565 * (glucose_slab47 - glucose_slab48) -  402.1994 * (glucose_slab48 - glucose_slab49)) / 0.012203111 + 170.31587 * drad / rad * (glucose_slab47 - glucose_slab48) - 0.5 * (fg48 + fo48) * vm_glucose * glucose_slab48 / (km_glucose + glucose_slab48)
    d/dt(glucose_slab49) <- dc_glucose / rad^2 * ( 402.1994 * (glucose_slab48 - glucose_slab49) - 360.68951 * (glucose_slab49 - glucose_slab50)) / 0.013250598 + 153.83261 * drad / rad * (glucose_slab48 - glucose_slab49) - 0.5 * (fg49 + fo49) * vm_glucose * glucose_slab49 / (km_glucose + glucose_slab49)
    d/dt(glucose_slab50) <- dc_glucose / rad^2 * (360.68951 * (glucose_slab49 - glucose_slab50) - 322.98862 * (glucose_slab50 - glucose_slab51)) / 0.014367966 + 138.84783 * drad / rad * (glucose_slab49 - glucose_slab50) - 0.5 * (fg50 + fo50) * vm_glucose * glucose_slab50 / (km_glucose + glucose_slab50)
    d/dt(glucose_slab51) <- dc_glucose / rad^2 * (322.98862 * (glucose_slab50 - glucose_slab51) - 288.75399 * (glucose_slab51 - glucose_slab52)) / 0.01555535 +  125.2253 * drad / rad * (glucose_slab50 - glucose_slab51) - 0.5 * (fg51 + fo51) * vm_glucose * glucose_slab51 / (km_glucose + glucose_slab51)
    d/dt(glucose_slab52) <- dc_glucose / rad^2 * (288.75399 * (glucose_slab51 - glucose_slab52) - 257.67439 * (glucose_slab52 - glucose_slab53)) / 0.016811618 + 112.84118 * drad / rad * (glucose_slab51 - glucose_slab52) - 0.5 * (fg52 + fo52) * vm_glucose * glucose_slab52 / (km_glucose + glucose_slab52)
    d/dt(glucose_slab53) <- dc_glucose / rad^2 * (257.67439 * (glucose_slab52 - glucose_slab53) - 229.46728 * (glucose_slab53 - glucose_slab54)) / 0.018134024 + 101.58289 * drad / rad * (glucose_slab52 - glucose_slab53) - 0.5 * (fg53 + fo53) * vm_glucose * glucose_slab53 / (km_glucose + glucose_slab53)
    d/dt(glucose_slab54) <- dc_glucose / rad^2 * (229.46728 * (glucose_slab53 - glucose_slab54) - 203.87625 * (glucose_slab54 - glucose_slab55)) / 0.019517802 + 91.348081 * drad / rad * (glucose_slab53 - glucose_slab54) - 0.5 * (fg54 + fo54) * vm_glucose * glucose_slab54 / (km_glucose + glucose_slab54)
    d/dt(glucose_slab55) <- dc_glucose / rad^2 * (203.87625 * (glucose_slab54 - glucose_slab55) - 180.66863 * (glucose_slab55 - glucose_slab56)) / 0.020955683 +  82.04371 * drad / rad * (glucose_slab54 - glucose_slab55) - 0.5 * (fg55 + fo55) * vm_glucose * glucose_slab55 / (km_glucose + glucose_slab55)
    d/dt(glucose_slab56) <- dc_glucose / rad^2 * (180.66863 * (glucose_slab55 - glucose_slab56) - 159.63345 * (glucose_slab56 - glucose_slab57)) / 0.02243735 + 73.585191 * drad / rad * (glucose_slab55 - glucose_slab56) - 0.5 * (fg56 + fo56) * vm_glucose * glucose_slab56 / (km_glucose + glucose_slab56)
    d/dt(glucose_slab57) <- dc_glucose / rad^2 * (159.63345 * (glucose_slab56 - glucose_slab57) - 140.57949 * (glucose_slab57 - glucose_slab58)) / 0.023948802 + 65.895628 * drad / rad * (glucose_slab56 - glucose_slab57) - 0.5 * (fg57 + fo57) * vm_glucose * glucose_slab57 / (km_glucose + glucose_slab57)
    d/dt(glucose_slab58) <- dc_glucose / rad^2 * (140.57949 * (glucose_slab57 - glucose_slab58) - 123.33353 * (glucose_slab58 - glucose_slab59)) / 0.025471645 + 58.905116 * drad / rad * (glucose_slab57 - glucose_slab58) - 0.5 * (fg58 + fo58) * vm_glucose * glucose_slab58 / (km_glucose + glucose_slab58)
    d/dt(glucose_slab59) <- dc_glucose / rad^2 * (123.33353 * (glucose_slab58 - glucose_slab59) - 107.73877 * (glucose_slab59 - glucose_slab60)) / 0.02698231 + 52.550106 * drad / rad * (glucose_slab58 - glucose_slab59) - 0.5 * (fg59 + fo59) * vm_glucose * glucose_slab59 / (km_glucose + glucose_slab59)
    d/dt(glucose_slab60) <- dc_glucose / rad^2 * (107.73877 * (glucose_slab59 - glucose_slab60) - 93.653465 * (glucose_slab60 - glucose_slab61)) / 0.028451223 + 46.772823 * drad / rad * (glucose_slab59 - glucose_slab60) - 0.5 * (fg60 + fo60) * vm_glucose * glucose_slab60 / (km_glucose + glucose_slab60)
    d/dt(glucose_slab61) <- dc_glucose / rad^2 * (93.653465 * (glucose_slab60 - glucose_slab61) - 81.686889 * (glucose_slab61 - glucose_slab62)) / 0.029841941 + 41.520749 * drad / rad * (glucose_slab60 - glucose_slab61) - 0.5 * (fg61 + fo61) * vm_glucose * glucose_slab61 / (km_glucose + glucose_slab61)
    d/dt(glucose_slab62) <- dc_glucose / rad^2 * (81.686889 * (glucose_slab61 - glucose_slab62) - 74.340948 * (glucose_slab62 - glucose_slab63)) / 0.030589171 +  37.08995 * drad / rad * (glucose_slab61 - glucose_slab62) - 0.5 * (fg62 + fo62) * vm_glucose * glucose_slab62 / (km_glucose + glucose_slab62)
    d/dt(glucose_slab63) <- dc_glucose / rad^2 * (74.340948 * (glucose_slab62 - glucose_slab63) -  70.17699 * (glucose_slab63 - glucose_slab64)) / 0.028899588 + 34.699656 * drad / rad * (glucose_slab62 - glucose_slab63) - 0.5 * (fg63 + fo63) * vm_glucose * glucose_slab63 / (km_glucose + glucose_slab63)
    d/dt(glucose_slab64) <- dc_glucose / rad^2 * ( 70.17699 * (glucose_slab63 - glucose_slab64) - 66.133031 * (glucose_slab64 - glucose_slab65)) / 0.027258004 + 33.699656 * drad / rad * (glucose_slab63 - glucose_slab64) - 0.5 * (fg64 + fo64) * vm_glucose * glucose_slab64 / (km_glucose + glucose_slab64)
    d/dt(glucose_slab65) <- dc_glucose / rad^2 * (66.133031 * (glucose_slab64 - glucose_slab65) - 62.209072 * (glucose_slab65 - glucose_slab66)) / 0.025664421 + 32.699656 * drad / rad * (glucose_slab64 - glucose_slab65) - 0.5 * (fg65 + fo65) * vm_glucose * glucose_slab65 / (km_glucose + glucose_slab65)
    d/dt(glucose_slab66) <- dc_glucose / rad^2 * (62.209072 * (glucose_slab65 - glucose_slab66) - 58.405113 * (glucose_slab66 - glucose_slab67)) / 0.024118837 + 31.699656 * drad / rad * (glucose_slab65 - glucose_slab66) - 0.5 * (fg66 + fo66) * vm_glucose * glucose_slab66 / (km_glucose + glucose_slab66)
    d/dt(glucose_slab67) <- dc_glucose / rad^2 * (58.405113 * (glucose_slab66 - glucose_slab67) - 54.721155 * (glucose_slab67 - glucose_slab68)) / 0.022621254 + 30.699656 * drad / rad * (glucose_slab66 - glucose_slab67) - 0.5 * (fg67 + fo67) * vm_glucose * glucose_slab67 / (km_glucose + glucose_slab67)
    d/dt(glucose_slab68) <- dc_glucose / rad^2 * (54.721155 * (glucose_slab67 - glucose_slab68) - 51.157196 * (glucose_slab68 - glucose_slab69)) / 0.02117167 + 29.699656 * drad / rad * (glucose_slab67 - glucose_slab68) - 0.5 * (fg68 + fo68) * vm_glucose * glucose_slab68 / (km_glucose + glucose_slab68)
    d/dt(glucose_slab69) <- dc_glucose / rad^2 * (51.157196 * (glucose_slab68 - glucose_slab69) - 47.713237 * (glucose_slab69 - glucose_slab70)) / 0.019770087 + 28.699656 * drad / rad * (glucose_slab68 - glucose_slab69) - 0.5 * (fg69 + fo69) * vm_glucose * glucose_slab69 / (km_glucose + glucose_slab69)
    d/dt(glucose_slab70) <- dc_glucose / rad^2 * (47.713237 * (glucose_slab69 - glucose_slab70) - 44.389278 * (glucose_slab70 - glucose_slab71)) / 0.018416503 + 27.699656 * drad / rad * (glucose_slab69 - glucose_slab70) - 0.5 * (fg70 + fo70) * vm_glucose * glucose_slab70 / (km_glucose + glucose_slab70)
    d/dt(glucose_slab71) <- dc_glucose / rad^2 * (44.389278 * (glucose_slab70 - glucose_slab71) - 41.185319 * (glucose_slab71 - glucose_slab72)) / 0.01711092 + 26.699656 * drad / rad * (glucose_slab70 - glucose_slab71) - 0.5 * (fg71 + fo71) * vm_glucose * glucose_slab71 / (km_glucose + glucose_slab71)
    d/dt(glucose_slab72) <- dc_glucose / rad^2 * (41.185319 * (glucose_slab71 - glucose_slab72) - 38.101361 * (glucose_slab72 - glucose_slab73)) / 0.015853336 + 25.699656 * drad / rad * (glucose_slab71 - glucose_slab72) - 0.5 * (fg72 + fo72) * vm_glucose * glucose_slab72 / (km_glucose + glucose_slab72)
    d/dt(glucose_slab73) <- dc_glucose / rad^2 * (38.101361 * (glucose_slab72 - glucose_slab73) - 35.137402 * (glucose_slab73 - glucose_slab74)) / 0.014643753 + 24.699656 * drad / rad * (glucose_slab72 - glucose_slab73) - 0.5 * (fg73 + fo73) * vm_glucose * glucose_slab73 / (km_glucose + glucose_slab73)
    d/dt(glucose_slab74) <- dc_glucose / rad^2 * (35.137402 * (glucose_slab73 - glucose_slab74) - 32.293443 * (glucose_slab74 - glucose_slab75)) / 0.013482169 + 23.699656 * drad / rad * (glucose_slab73 - glucose_slab74) - 0.5 * (fg74 + fo74) * vm_glucose * glucose_slab74 / (km_glucose + glucose_slab74)
    d/dt(glucose_slab75) <- dc_glucose / rad^2 * (32.293443 * (glucose_slab74 - glucose_slab75) - 29.569484 * (glucose_slab75 - glucose_slab76)) / 0.012368586 + 22.699656 * drad / rad * (glucose_slab74 - glucose_slab75) - 0.5 * (fg75 + fo75) * vm_glucose * glucose_slab75 / (km_glucose + glucose_slab75)
    d/dt(glucose_slab76) <- dc_glucose / rad^2 * (29.569484 * (glucose_slab75 - glucose_slab76) - 26.965526 * (glucose_slab76 - glucose_slab77)) / 0.011303002 + 21.699656 * drad / rad * (glucose_slab75 - glucose_slab76) - 0.5 * (fg76 + fo76) * vm_glucose * glucose_slab76 / (km_glucose + glucose_slab76)
    d/dt(glucose_slab77) <- dc_glucose / rad^2 * (26.965526 * (glucose_slab76 - glucose_slab77) - 24.481567 * (glucose_slab77 - glucose_slab78)) / 0.010285419 + 20.699656 * drad / rad * (glucose_slab76 - glucose_slab77) - 0.5 * (fg77 + fo77) * vm_glucose * glucose_slab77 / (km_glucose + glucose_slab77)
    d/dt(glucose_slab78) <- dc_glucose / rad^2 * (24.481567 * (glucose_slab77 - glucose_slab78) - 22.117608 * (glucose_slab78 - glucose_slab79)) / 0.009315835 + 19.699656 * drad / rad * (glucose_slab77 - glucose_slab78) - 0.5 * (fg78 + fo78) * vm_glucose * glucose_slab78 / (km_glucose + glucose_slab78)
    d/dt(glucose_slab79) <- dc_glucose / rad^2 * (22.117608 * (glucose_slab78 - glucose_slab79) - 19.873649 * (glucose_slab79 - glucose_slab80)) / 0.0083942515 + 18.699656 * drad / rad * (glucose_slab78 - glucose_slab79) - 0.5 * (fg79 + fo79) * vm_glucose * glucose_slab79 / (km_glucose + glucose_slab79)
    d/dt(glucose_slab80) <- dc_glucose / rad^2 * (19.873649 * (glucose_slab79 - glucose_slab80) - 17.749691 * (glucose_slab80 - glucose_slab81)) / 0.007520668 + 17.699656 * drad / rad * (glucose_slab79 - glucose_slab80) - 0.5 * (fg80 + fo80) * vm_glucose * glucose_slab80 / (km_glucose + glucose_slab80)
    d/dt(glucose_slab81) <- dc_glucose / rad^2 * (17.749691 * (glucose_slab80 - glucose_slab81) - 15.745732 * (glucose_slab81 - glucose_slab82)) / 0.0066950845 + 16.699656 * drad / rad * (glucose_slab80 - glucose_slab81) - 0.5 * (fg81 + fo81) * vm_glucose * glucose_slab81 / (km_glucose + glucose_slab81)
    d/dt(glucose_slab82) <- dc_glucose / rad^2 * (15.745732 * (glucose_slab81 - glucose_slab82) - 13.861773 * (glucose_slab82 - glucose_slab83)) / 0.005917501 + 15.699656 * drad / rad * (glucose_slab81 - glucose_slab82) - 0.5 * (fg82 + fo82) * vm_glucose * glucose_slab82 / (km_glucose + glucose_slab82)
    d/dt(glucose_slab83) <- dc_glucose / rad^2 * (13.861773 * (glucose_slab82 - glucose_slab83) - 12.097814 * (glucose_slab83 - glucose_slab84)) / 0.0051879175 + 14.699656 * drad / rad * (glucose_slab82 - glucose_slab83) - 0.5 * (fg83 + fo83) * vm_glucose * glucose_slab83 / (km_glucose + glucose_slab83)
    d/dt(glucose_slab84) <- dc_glucose / rad^2 * (12.097814 * (glucose_slab83 - glucose_slab84) - 10.453856 * (glucose_slab84 - glucose_slab85)) / 0.004506334 + 13.699656 * drad / rad * (glucose_slab83 - glucose_slab84) - 0.5 * (fg84 + fo84) * vm_glucose * glucose_slab84 / (km_glucose + glucose_slab84)
    d/dt(glucose_slab85) <- dc_glucose / rad^2 * (10.453856 * (glucose_slab84 - glucose_slab85) - 8.9298969 * (glucose_slab85 - glucose_slab86)) / 0.0038727505 + 12.699656 * drad / rad * (glucose_slab84 - glucose_slab85) - 0.5 * (fg85 + fo85) * vm_glucose * glucose_slab85 / (km_glucose + glucose_slab85)
    d/dt(glucose_slab86) <- dc_glucose / rad^2 * (8.9298969 * (glucose_slab85 - glucose_slab86) - 7.5259381 * (glucose_slab86 - glucose_slab87)) / 0.003287167 + 11.699656 * drad / rad * (glucose_slab85 - glucose_slab86) - 0.5 * (fg86 + fo86) * vm_glucose * glucose_slab86 / (km_glucose + glucose_slab86)
    d/dt(glucose_slab87) <- dc_glucose / rad^2 * (7.5259381 * (glucose_slab86 - glucose_slab87) - 6.2419794 * (glucose_slab87 - glucose_slab88)) / 0.0027495835 + 10.699656 * drad / rad * (glucose_slab86 - glucose_slab87) - 0.5 * (fg87 + fo87) * vm_glucose * glucose_slab87 / (km_glucose + glucose_slab87)
    d/dt(glucose_slab88) <- dc_glucose / rad^2 * (6.2419794 * (glucose_slab87 - glucose_slab88) - 5.0780206 * (glucose_slab88 - glucose_slab89)) /   0.00226 + 9.6996563 * drad / rad * (glucose_slab87 - glucose_slab88) - 0.5 * (fg88 + fo88) * vm_glucose * glucose_slab88 / (km_glucose + glucose_slab88)
    d/dt(glucose_slab89) <- dc_glucose / rad^2 * (5.0780206 * (glucose_slab88 - glucose_slab89) - 4.0340618 * (glucose_slab89 - glucose_slab90)) / 0.0018184165 + 8.6996563 * drad / rad * (glucose_slab88 - glucose_slab89) - 0.5 * (fg89 + fo89) * vm_glucose * glucose_slab89 / (km_glucose + glucose_slab89)
    d/dt(glucose_slab90) <- dc_glucose / rad^2 * (4.0340618 * (glucose_slab89 - glucose_slab90) - 3.1101031 * (glucose_slab90 - glucose_slab91)) / 0.001424833 + 7.6996563 * drad / rad * (glucose_slab89 - glucose_slab90) - 0.5 * (fg90 + fo90) * vm_glucose * glucose_slab90 / (km_glucose + glucose_slab90)
    d/dt(glucose_slab91) <- dc_glucose / rad^2 * (3.1101031 * (glucose_slab90 - glucose_slab91) - 2.3061443 * (glucose_slab91 - glucose_slab92)) / 0.0010792495 + 6.6996563 * drad / rad * (glucose_slab90 - glucose_slab91) - 0.5 * (fg91 + fo91) * vm_glucose * glucose_slab91 / (km_glucose + glucose_slab91)
    d/dt(glucose_slab92) <- dc_glucose / rad^2 * (2.3061443 * (glucose_slab91 - glucose_slab92) - 1.6221856 * (glucose_slab92 - glucose_slab93)) / 0.00078166597 + 5.6996563 * drad / rad * (glucose_slab91 - glucose_slab92) - 0.5 * (fg92 + fo92) * vm_glucose * glucose_slab92 / (km_glucose + glucose_slab92)
    d/dt(glucose_slab93) <- dc_glucose / rad^2 * (1.6221856 * (glucose_slab92 - glucose_slab93) - 1.0582268 * (glucose_slab93 - glucose_slab94)) / 0.00053208247 + 4.6996563 * drad / rad * (glucose_slab92 - glucose_slab93) - 0.5 * (fg93 + fo93) * vm_glucose * glucose_slab93 / (km_glucose + glucose_slab93)
    d/dt(glucose_slab94) <- dc_glucose / rad^2 * (1.0582268 * (glucose_slab93 - glucose_slab94) - 0.61426804 * (glucose_slab94 - glucose_slab95)) / 0.00033049897 + 3.6996563 * drad / rad * (glucose_slab93 - glucose_slab94) - 0.5 * (fg94 + fo94) * vm_glucose * glucose_slab94 / (km_glucose + glucose_slab94)
    d/dt(glucose_slab95) <- dc_glucose / rad^2 * (0.61426804 * (glucose_slab94 - glucose_slab95) - 0.29030928 * (glucose_slab95 - glucose_slab96)) / 0.00017691546 + 2.6996563 * drad / rad * (glucose_slab94 - glucose_slab95) - 0.5 * (fg95 + fo95) * vm_glucose * glucose_slab95 / (km_glucose + glucose_slab95)
    d/dt(glucose_slab96) <- dc_glucose / rad^2 * (0.29030928 * (glucose_slab95 - glucose_slab96) - 0.050804693 * (glucose_slab96 - glucose_slab97)) / 7.1331959e-05 + 1.6996563 * drad / rad * (glucose_slab95 - glucose_slab96) - 0.5 * (fg96 + fo96) * vm_glucose * glucose_slab96 / (km_glucose + glucose_slab96)
    d/dt(glucose_slab97) <- dc_glucose / rad^2 * (0.050804693 * (glucose_slab96 - glucose_slab97)) / 1.3812126e-05 - 0.5 * (fg97 + fo97) * vm_glucose * glucose_slab97 / (km_glucose + glucose_slab97)
    d/dt(oxygen_slab1) <- dc_oxygen / rad^2 * (     2400 * (cmed_oxygen - oxygen_slab1) - 1194.0075 * (oxygen_slab1 - oxygen_slab2)) / 0.0074812656 +       799 * drad / rad * (cmed_oxygen - oxygen_slab1) - 0.5 * (fg1 + fo1) * vm_oxygen * oxygen_slab1 / (km_oxygen + oxygen_slab1)
    d/dt(oxygen_slab2) <- dc_oxygen / rad^2 * (1194.0075 * (oxygen_slab1 - oxygen_slab2) -   1188.03 * (oxygen_slab2 - oxygen_slab3)) / 0.0074438594 +     398.5 * drad / rad * (oxygen_slab1 - oxygen_slab2) - 0.5 * (fg2 + fo2) * vm_oxygen * oxygen_slab2 / (km_oxygen + oxygen_slab2)
    d/dt(oxygen_slab3) <- dc_oxygen / rad^2 * (  1188.03 * (oxygen_slab2 - oxygen_slab3) - 1182.0675 * (oxygen_slab3 - oxygen_slab4)) / 0.0074065469 +     397.5 * drad / rad * (oxygen_slab2 - oxygen_slab3) - 0.5 * (fg3 + fo3) * vm_oxygen * oxygen_slab3 / (km_oxygen + oxygen_slab3)
    d/dt(oxygen_slab4) <- dc_oxygen / rad^2 * (1182.0675 * (oxygen_slab3 - oxygen_slab4) -   1176.12 * (oxygen_slab4 - oxygen_slab5)) / 0.0073693281 +     396.5 * drad / rad * (oxygen_slab3 - oxygen_slab4) - 0.5 * (fg4 + fo4) * vm_oxygen * oxygen_slab4 / (km_oxygen + oxygen_slab4)
    d/dt(oxygen_slab5) <- dc_oxygen / rad^2 * (  1176.12 * (oxygen_slab4 - oxygen_slab5) - 1170.1875 * (oxygen_slab5 - oxygen_slab6)) / 0.0073322031 +     395.5 * drad / rad * (oxygen_slab4 - oxygen_slab5) - 0.5 * (fg5 + fo5) * vm_oxygen * oxygen_slab5 / (km_oxygen + oxygen_slab5)
    d/dt(oxygen_slab6) <- dc_oxygen / rad^2 * (1170.1875 * (oxygen_slab5 - oxygen_slab6) -   1164.27 * (oxygen_slab6 - oxygen_slab7)) / 0.0072951719 +     394.5 * drad / rad * (oxygen_slab5 - oxygen_slab6) - 0.5 * (fg6 + fo6) * vm_oxygen * oxygen_slab6 / (km_oxygen + oxygen_slab6)
    d/dt(oxygen_slab7) <- dc_oxygen / rad^2 * (  1164.27 * (oxygen_slab6 - oxygen_slab7) - 1158.3675 * (oxygen_slab7 - oxygen_slab8)) / 0.0072582344 +     393.5 * drad / rad * (oxygen_slab6 - oxygen_slab7) - 0.5 * (fg7 + fo7) * vm_oxygen * oxygen_slab7 / (km_oxygen + oxygen_slab7)
    d/dt(oxygen_slab8) <- dc_oxygen / rad^2 * (1158.3675 * (oxygen_slab7 - oxygen_slab8) -   1152.48 * (oxygen_slab8 - oxygen_slab9)) / 0.0072213906 +     392.5 * drad / rad * (oxygen_slab7 - oxygen_slab8) - 0.5 * (fg8 + fo8) * vm_oxygen * oxygen_slab8 / (km_oxygen + oxygen_slab8)
    d/dt(oxygen_slab9) <- dc_oxygen / rad^2 * (  1152.48 * (oxygen_slab8 - oxygen_slab9) - 1146.6075 * (oxygen_slab9 - oxygen_slab10)) / 0.0071846406 +     391.5 * drad / rad * (oxygen_slab8 - oxygen_slab9) - 0.5 * (fg9 + fo9) * vm_oxygen * oxygen_slab9 / (km_oxygen + oxygen_slab9)
    d/dt(oxygen_slab10) <- dc_oxygen / rad^2 * (1146.6075 * (oxygen_slab9 - oxygen_slab10) -   1140.75 * (oxygen_slab10 - oxygen_slab11)) / 0.0071479844 +     390.5 * drad / rad * (oxygen_slab9 - oxygen_slab10) - 0.5 * (fg10 + fo10) * vm_oxygen * oxygen_slab10 / (km_oxygen + oxygen_slab10)
    d/dt(oxygen_slab11) <- dc_oxygen / rad^2 * (  1140.75 * (oxygen_slab10 - oxygen_slab11) - 1134.9075 * (oxygen_slab11 - oxygen_slab12)) / 0.0071114219 +     389.5 * drad / rad * (oxygen_slab10 - oxygen_slab11) - 0.5 * (fg11 + fo11) * vm_oxygen * oxygen_slab11 / (km_oxygen + oxygen_slab11)
    d/dt(oxygen_slab12) <- dc_oxygen / rad^2 * (1134.9075 * (oxygen_slab11 - oxygen_slab12) -   1129.08 * (oxygen_slab12 - oxygen_slab13)) / 0.0070749531 +     388.5 * drad / rad * (oxygen_slab11 - oxygen_slab12) - 0.5 * (fg12 + fo12) * vm_oxygen * oxygen_slab12 / (km_oxygen + oxygen_slab12)
    d/dt(oxygen_slab13) <- dc_oxygen / rad^2 * (  1129.08 * (oxygen_slab12 - oxygen_slab13) - 1123.2675 * (oxygen_slab13 - oxygen_slab14)) / 0.0070385781 +     387.5 * drad / rad * (oxygen_slab12 - oxygen_slab13) - 0.5 * (fg13 + fo13) * vm_oxygen * oxygen_slab13 / (km_oxygen + oxygen_slab13)
    d/dt(oxygen_slab14) <- dc_oxygen / rad^2 * (1123.2675 * (oxygen_slab13 - oxygen_slab14) -   1117.47 * (oxygen_slab14 - oxygen_slab15)) / 0.0070022969 +     386.5 * drad / rad * (oxygen_slab13 - oxygen_slab14) - 0.5 * (fg14 + fo14) * vm_oxygen * oxygen_slab14 / (km_oxygen + oxygen_slab14)
    d/dt(oxygen_slab15) <- dc_oxygen / rad^2 * (  1117.47 * (oxygen_slab14 - oxygen_slab15) - 1111.6875 * (oxygen_slab15 - oxygen_slab16)) / 0.0069661094 +     385.5 * drad / rad * (oxygen_slab14 - oxygen_slab15) - 0.5 * (fg15 + fo15) * vm_oxygen * oxygen_slab15 / (km_oxygen + oxygen_slab15)
    d/dt(oxygen_slab16) <- dc_oxygen / rad^2 * (1111.6875 * (oxygen_slab15 - oxygen_slab16) -   1105.92 * (oxygen_slab16 - oxygen_slab17)) / 0.0069300156 +     384.5 * drad / rad * (oxygen_slab15 - oxygen_slab16) - 0.5 * (fg16 + fo16) * vm_oxygen * oxygen_slab16 / (km_oxygen + oxygen_slab16)
    d/dt(oxygen_slab17) <- dc_oxygen / rad^2 * (  1105.92 * (oxygen_slab16 - oxygen_slab17) - 1100.1675 * (oxygen_slab17 - oxygen_slab18)) / 0.0068940156 +     383.5 * drad / rad * (oxygen_slab16 - oxygen_slab17) - 0.5 * (fg17 + fo17) * vm_oxygen * oxygen_slab17 / (km_oxygen + oxygen_slab17)
    d/dt(oxygen_slab18) <- dc_oxygen / rad^2 * (1100.1675 * (oxygen_slab17 - oxygen_slab18) -   1094.43 * (oxygen_slab18 - oxygen_slab19)) / 0.0068581094 +     382.5 * drad / rad * (oxygen_slab17 - oxygen_slab18) - 0.5 * (fg18 + fo18) * vm_oxygen * oxygen_slab18 / (km_oxygen + oxygen_slab18)
    d/dt(oxygen_slab19) <- dc_oxygen / rad^2 * (  1094.43 * (oxygen_slab18 - oxygen_slab19) - 1088.7075 * (oxygen_slab19 - oxygen_slab20)) / 0.0068222969 +     381.5 * drad / rad * (oxygen_slab18 - oxygen_slab19) - 0.5 * (fg19 + fo19) * vm_oxygen * oxygen_slab19 / (km_oxygen + oxygen_slab19)
    d/dt(oxygen_slab20) <- dc_oxygen / rad^2 * (1088.7075 * (oxygen_slab19 - oxygen_slab20) -      1083 * (oxygen_slab20 - oxygen_slab21)) / 0.0067865781 +     380.5 * drad / rad * (oxygen_slab19 - oxygen_slab20) - 0.5 * (fg20 + fo20) * vm_oxygen * oxygen_slab20 / (km_oxygen + oxygen_slab20)
    d/dt(oxygen_slab21) <- dc_oxygen / rad^2 * (     1083 * (oxygen_slab20 - oxygen_slab21) - 1077.3075 * (oxygen_slab21 - oxygen_slab22)) / 0.0067509531 +     379.5 * drad / rad * (oxygen_slab20 - oxygen_slab21) - 0.5 * (fg21 + fo21) * vm_oxygen * oxygen_slab21 / (km_oxygen + oxygen_slab21)
    d/dt(oxygen_slab22) <- dc_oxygen / rad^2 * (1077.3075 * (oxygen_slab21 - oxygen_slab22) -   1071.63 * (oxygen_slab22 - oxygen_slab23)) / 0.0067154219 +     378.5 * drad / rad * (oxygen_slab21 - oxygen_slab22) - 0.5 * (fg22 + fo22) * vm_oxygen * oxygen_slab22 / (km_oxygen + oxygen_slab22)
    d/dt(oxygen_slab23) <- dc_oxygen / rad^2 * (  1071.63 * (oxygen_slab22 - oxygen_slab23) - 1065.9675 * (oxygen_slab23 - oxygen_slab24)) / 0.0066799844 +     377.5 * drad / rad * (oxygen_slab22 - oxygen_slab23) - 0.5 * (fg23 + fo23) * vm_oxygen * oxygen_slab23 / (km_oxygen + oxygen_slab23)
    d/dt(oxygen_slab24) <- dc_oxygen / rad^2 * (1065.9675 * (oxygen_slab23 - oxygen_slab24) -   1060.32 * (oxygen_slab24 - oxygen_slab25)) / 0.0066446406 +     376.5 * drad / rad * (oxygen_slab23 - oxygen_slab24) - 0.5 * (fg24 + fo24) * vm_oxygen * oxygen_slab24 / (km_oxygen + oxygen_slab24)
    d/dt(oxygen_slab25) <- dc_oxygen / rad^2 * (  1060.32 * (oxygen_slab24 - oxygen_slab25) - 1054.6875 * (oxygen_slab25 - oxygen_slab26)) / 0.0066093906 +     375.5 * drad / rad * (oxygen_slab24 - oxygen_slab25) - 0.5 * (fg25 + fo25) * vm_oxygen * oxygen_slab25 / (km_oxygen + oxygen_slab25)
    d/dt(oxygen_slab26) <- dc_oxygen / rad^2 * (1054.6875 * (oxygen_slab25 - oxygen_slab26) -   1049.07 * (oxygen_slab26 - oxygen_slab27)) / 0.0065742344 +     374.5 * drad / rad * (oxygen_slab25 - oxygen_slab26) - 0.5 * (fg26 + fo26) * vm_oxygen * oxygen_slab26 / (km_oxygen + oxygen_slab26)
    d/dt(oxygen_slab27) <- dc_oxygen / rad^2 * (  1049.07 * (oxygen_slab26 - oxygen_slab27) - 1043.4675 * (oxygen_slab27 - oxygen_slab28)) / 0.0065391719 +     373.5 * drad / rad * (oxygen_slab26 - oxygen_slab27) - 0.5 * (fg27 + fo27) * vm_oxygen * oxygen_slab27 / (km_oxygen + oxygen_slab27)
    d/dt(oxygen_slab28) <- dc_oxygen / rad^2 * (1043.4675 * (oxygen_slab27 - oxygen_slab28) -   1037.88 * (oxygen_slab28 - oxygen_slab29)) / 0.0065042031 +     372.5 * drad / rad * (oxygen_slab27 - oxygen_slab28) - 0.5 * (fg28 + fo28) * vm_oxygen * oxygen_slab28 / (km_oxygen + oxygen_slab28)
    d/dt(oxygen_slab29) <- dc_oxygen / rad^2 * (  1037.88 * (oxygen_slab28 - oxygen_slab29) - 1032.3075 * (oxygen_slab29 - oxygen_slab30)) / 0.0064693281 +     371.5 * drad / rad * (oxygen_slab28 - oxygen_slab29) - 0.5 * (fg29 + fo29) * vm_oxygen * oxygen_slab29 / (km_oxygen + oxygen_slab29)
    d/dt(oxygen_slab30) <- dc_oxygen / rad^2 * (1032.3075 * (oxygen_slab29 - oxygen_slab30) -   1026.75 * (oxygen_slab30 - oxygen_slab31)) / 0.0064345469 +     370.5 * drad / rad * (oxygen_slab29 - oxygen_slab30) - 0.5 * (fg30 + fo30) * vm_oxygen * oxygen_slab30 / (km_oxygen + oxygen_slab30)
    d/dt(oxygen_slab31) <- dc_oxygen / rad^2 * (  1026.75 * (oxygen_slab30 - oxygen_slab31) - 1021.2075 * (oxygen_slab31 - oxygen_slab32)) / 0.0063998594 +     369.5 * drad / rad * (oxygen_slab30 - oxygen_slab31) - 0.5 * (fg31 + fo31) * vm_oxygen * oxygen_slab31 / (km_oxygen + oxygen_slab31)
    d/dt(oxygen_slab32) <- dc_oxygen / rad^2 * (1021.2075 * (oxygen_slab31 - oxygen_slab32) -   1015.68 * (oxygen_slab32 - oxygen_slab33)) / 0.0063652656 +     368.5 * drad / rad * (oxygen_slab31 - oxygen_slab32) - 0.5 * (fg32 + fo32) * vm_oxygen * oxygen_slab32 / (km_oxygen + oxygen_slab32)
    d/dt(oxygen_slab33) <- dc_oxygen / rad^2 * (  1015.68 * (oxygen_slab32 - oxygen_slab33) - 1010.1675 * (oxygen_slab33 - oxygen_slab34)) / 0.0063307656 +     367.5 * drad / rad * (oxygen_slab32 - oxygen_slab33) - 0.5 * (fg33 + fo33) * vm_oxygen * oxygen_slab33 / (km_oxygen + oxygen_slab33)
    d/dt(oxygen_slab34) <- dc_oxygen / rad^2 * (1010.1675 * (oxygen_slab33 - oxygen_slab34) -   1004.67 * (oxygen_slab34 - oxygen_slab35)) / 0.0062963594 +     366.5 * drad / rad * (oxygen_slab33 - oxygen_slab34) - 0.5 * (fg34 + fo34) * vm_oxygen * oxygen_slab34 / (km_oxygen + oxygen_slab34)
    d/dt(oxygen_slab35) <- dc_oxygen / rad^2 * (  1004.67 * (oxygen_slab34 - oxygen_slab35) -  999.1875 * (oxygen_slab35 - oxygen_slab36)) / 0.0062620469 +     365.5 * drad / rad * (oxygen_slab34 - oxygen_slab35) - 0.5 * (fg35 + fo35) * vm_oxygen * oxygen_slab35 / (km_oxygen + oxygen_slab35)
    d/dt(oxygen_slab36) <- dc_oxygen / rad^2 * ( 999.1875 * (oxygen_slab35 - oxygen_slab36) -    993.72 * (oxygen_slab36 - oxygen_slab37)) / 0.0062278281 +     364.5 * drad / rad * (oxygen_slab35 - oxygen_slab36) - 0.5 * (fg36 + fo36) * vm_oxygen * oxygen_slab36 / (km_oxygen + oxygen_slab36)
    d/dt(oxygen_slab37) <- dc_oxygen / rad^2 * (   993.72 * (oxygen_slab36 - oxygen_slab37) -  988.2675 * (oxygen_slab37 - oxygen_slab38)) / 0.0061937031 +     363.5 * drad / rad * (oxygen_slab36 - oxygen_slab37) - 0.5 * (fg37 + fo37) * vm_oxygen * oxygen_slab37 / (km_oxygen + oxygen_slab37)
    d/dt(oxygen_slab38) <- dc_oxygen / rad^2 * ( 988.2675 * (oxygen_slab37 - oxygen_slab38) -    982.83 * (oxygen_slab38 - oxygen_slab39)) / 0.0061596719 +     362.5 * drad / rad * (oxygen_slab37 - oxygen_slab38) - 0.5 * (fg38 + fo38) * vm_oxygen * oxygen_slab38 / (km_oxygen + oxygen_slab38)
    d/dt(oxygen_slab39) <- dc_oxygen / rad^2 * (   982.83 * (oxygen_slab38 - oxygen_slab39) -  977.4075 * (oxygen_slab39 - oxygen_slab40)) / 0.0061257344 +     361.5 * drad / rad * (oxygen_slab38 - oxygen_slab39) - 0.5 * (fg39 + fo39) * vm_oxygen * oxygen_slab39 / (km_oxygen + oxygen_slab39)
    d/dt(oxygen_slab40) <- dc_oxygen / rad^2 * ( 977.4075 * (oxygen_slab39 - oxygen_slab40) - 925.71429 * (oxygen_slab40 - oxygen_slab41)) / 0.0060918906 +     360.5 * drad / rad * (oxygen_slab39 - oxygen_slab40) - 0.5 * (fg40 + fo40) * vm_oxygen * oxygen_slab40 / (km_oxygen + oxygen_slab40)
    d/dt(oxygen_slab41) <- dc_oxygen / rad^2 * (925.71429 * (oxygen_slab40 - oxygen_slab41) - 836.42344 * (oxygen_slab41 - oxygen_slab42)) / 0.006662102 + 342.33333 * drad / rad * (oxygen_slab40 - oxygen_slab41) - 0.5 * (fg41 + fo41) * vm_oxygen * oxygen_slab41 / (km_oxygen + oxygen_slab41)
    d/dt(oxygen_slab42) <- dc_oxygen / rad^2 * (836.42344 * (oxygen_slab41 - oxygen_slab42) - 755.26645 * (oxygen_slab42 - oxygen_slab43)) / 0.0072812939 + 310.21212 * drad / rad * (oxygen_slab41 - oxygen_slab42) - 0.5 * (fg42 + fo42) * vm_oxygen * oxygen_slab42 / (km_oxygen + oxygen_slab42)
    d/dt(oxygen_slab43) <- dc_oxygen / rad^2 * (755.26645 * (oxygen_slab42 - oxygen_slab43) - 681.50551 * (oxygen_slab43 - oxygen_slab44)) / 0.0079527234 + 281.01102 * drad / rad * (oxygen_slab42 - oxygen_slab43) - 0.5 * (fg43 + fo43) * vm_oxygen * oxygen_slab43 / (km_oxygen + oxygen_slab43)
    d/dt(oxygen_slab44) <- dc_oxygen / rad^2 * (681.50551 * (oxygen_slab43 - oxygen_slab44) - 614.47008 * (oxygen_slab44 - oxygen_slab45)) / 0.008679645 + 254.46456 * drad / rad * (oxygen_slab43 - oxygen_slab44) - 0.5 * (fg44 + fo44) * vm_oxygen * oxygen_slab44 / (km_oxygen + oxygen_slab44)
    d/dt(oxygen_slab45) <- dc_oxygen / rad^2 * (614.47008 * (oxygen_slab44 - oxygen_slab45) - 553.55074 * (oxygen_slab45 - oxygen_slab46)) / 0.0094652461 + 230.33142 * drad / rad * (oxygen_slab44 - oxygen_slab45) - 0.5 * (fg45 + fo45) * vm_oxygen * oxygen_slab45 / (km_oxygen + oxygen_slab45)
    d/dt(oxygen_slab46) <- dc_oxygen / rad^2 * (553.55074 * (oxygen_slab45 - oxygen_slab46) - 498.19368 * (oxygen_slab46 - oxygen_slab47)) / 0.010312565 +  208.3922 * drad / rad * (oxygen_slab45 - oxygen_slab46) - 0.5 * (fg46 + fo46) * vm_oxygen * oxygen_slab46 / (km_oxygen + oxygen_slab46)
    d/dt(oxygen_slab47) <- dc_oxygen / rad^2 * (498.19368 * (oxygen_slab46 - oxygen_slab47) - 447.89565 * (oxygen_slab47 - oxygen_slab48)) / 0.011224385 + 188.44746 * drad / rad * (oxygen_slab46 - oxygen_slab47) - 0.5 * (fg47 + fo47) * vm_oxygen * oxygen_slab47 / (km_oxygen + oxygen_slab47)
    d/dt(oxygen_slab48) <- dc_oxygen / rad^2 * (447.89565 * (oxygen_slab47 - oxygen_slab48) -  402.1994 * (oxygen_slab48 - oxygen_slab49)) / 0.012203111 + 170.31587 * drad / rad * (oxygen_slab47 - oxygen_slab48) - 0.5 * (fg48 + fo48) * vm_oxygen * oxygen_slab48 / (km_oxygen + oxygen_slab48)
    d/dt(oxygen_slab49) <- dc_oxygen / rad^2 * ( 402.1994 * (oxygen_slab48 - oxygen_slab49) - 360.68951 * (oxygen_slab49 - oxygen_slab50)) / 0.013250598 + 153.83261 * drad / rad * (oxygen_slab48 - oxygen_slab49) - 0.5 * (fg49 + fo49) * vm_oxygen * oxygen_slab49 / (km_oxygen + oxygen_slab49)
    d/dt(oxygen_slab50) <- dc_oxygen / rad^2 * (360.68951 * (oxygen_slab49 - oxygen_slab50) - 322.98862 * (oxygen_slab50 - oxygen_slab51)) / 0.014367966 + 138.84783 * drad / rad * (oxygen_slab49 - oxygen_slab50) - 0.5 * (fg50 + fo50) * vm_oxygen * oxygen_slab50 / (km_oxygen + oxygen_slab50)
    d/dt(oxygen_slab51) <- dc_oxygen / rad^2 * (322.98862 * (oxygen_slab50 - oxygen_slab51) - 288.75399 * (oxygen_slab51 - oxygen_slab52)) / 0.01555535 +  125.2253 * drad / rad * (oxygen_slab50 - oxygen_slab51) - 0.5 * (fg51 + fo51) * vm_oxygen * oxygen_slab51 / (km_oxygen + oxygen_slab51)
    d/dt(oxygen_slab52) <- dc_oxygen / rad^2 * (288.75399 * (oxygen_slab51 - oxygen_slab52) - 257.67439 * (oxygen_slab52 - oxygen_slab53)) / 0.016811618 + 112.84118 * drad / rad * (oxygen_slab51 - oxygen_slab52) - 0.5 * (fg52 + fo52) * vm_oxygen * oxygen_slab52 / (km_oxygen + oxygen_slab52)
    d/dt(oxygen_slab53) <- dc_oxygen / rad^2 * (257.67439 * (oxygen_slab52 - oxygen_slab53) - 229.46728 * (oxygen_slab53 - oxygen_slab54)) / 0.018134024 + 101.58289 * drad / rad * (oxygen_slab52 - oxygen_slab53) - 0.5 * (fg53 + fo53) * vm_oxygen * oxygen_slab53 / (km_oxygen + oxygen_slab53)
    d/dt(oxygen_slab54) <- dc_oxygen / rad^2 * (229.46728 * (oxygen_slab53 - oxygen_slab54) - 203.87625 * (oxygen_slab54 - oxygen_slab55)) / 0.019517802 + 91.348081 * drad / rad * (oxygen_slab53 - oxygen_slab54) - 0.5 * (fg54 + fo54) * vm_oxygen * oxygen_slab54 / (km_oxygen + oxygen_slab54)
    d/dt(oxygen_slab55) <- dc_oxygen / rad^2 * (203.87625 * (oxygen_slab54 - oxygen_slab55) - 180.66863 * (oxygen_slab55 - oxygen_slab56)) / 0.020955683 +  82.04371 * drad / rad * (oxygen_slab54 - oxygen_slab55) - 0.5 * (fg55 + fo55) * vm_oxygen * oxygen_slab55 / (km_oxygen + oxygen_slab55)
    d/dt(oxygen_slab56) <- dc_oxygen / rad^2 * (180.66863 * (oxygen_slab55 - oxygen_slab56) - 159.63345 * (oxygen_slab56 - oxygen_slab57)) / 0.02243735 + 73.585191 * drad / rad * (oxygen_slab55 - oxygen_slab56) - 0.5 * (fg56 + fo56) * vm_oxygen * oxygen_slab56 / (km_oxygen + oxygen_slab56)
    d/dt(oxygen_slab57) <- dc_oxygen / rad^2 * (159.63345 * (oxygen_slab56 - oxygen_slab57) - 140.57949 * (oxygen_slab57 - oxygen_slab58)) / 0.023948802 + 65.895628 * drad / rad * (oxygen_slab56 - oxygen_slab57) - 0.5 * (fg57 + fo57) * vm_oxygen * oxygen_slab57 / (km_oxygen + oxygen_slab57)
    d/dt(oxygen_slab58) <- dc_oxygen / rad^2 * (140.57949 * (oxygen_slab57 - oxygen_slab58) - 123.33353 * (oxygen_slab58 - oxygen_slab59)) / 0.025471645 + 58.905116 * drad / rad * (oxygen_slab57 - oxygen_slab58) - 0.5 * (fg58 + fo58) * vm_oxygen * oxygen_slab58 / (km_oxygen + oxygen_slab58)
    d/dt(oxygen_slab59) <- dc_oxygen / rad^2 * (123.33353 * (oxygen_slab58 - oxygen_slab59) - 107.73877 * (oxygen_slab59 - oxygen_slab60)) / 0.02698231 + 52.550106 * drad / rad * (oxygen_slab58 - oxygen_slab59) - 0.5 * (fg59 + fo59) * vm_oxygen * oxygen_slab59 / (km_oxygen + oxygen_slab59)
    d/dt(oxygen_slab60) <- dc_oxygen / rad^2 * (107.73877 * (oxygen_slab59 - oxygen_slab60) - 93.653465 * (oxygen_slab60 - oxygen_slab61)) / 0.028451223 + 46.772823 * drad / rad * (oxygen_slab59 - oxygen_slab60) - 0.5 * (fg60 + fo60) * vm_oxygen * oxygen_slab60 / (km_oxygen + oxygen_slab60)
    d/dt(oxygen_slab61) <- dc_oxygen / rad^2 * (93.653465 * (oxygen_slab60 - oxygen_slab61) - 81.686889 * (oxygen_slab61 - oxygen_slab62)) / 0.029841941 + 41.520749 * drad / rad * (oxygen_slab60 - oxygen_slab61) - 0.5 * (fg61 + fo61) * vm_oxygen * oxygen_slab61 / (km_oxygen + oxygen_slab61)
    d/dt(oxygen_slab62) <- dc_oxygen / rad^2 * (81.686889 * (oxygen_slab61 - oxygen_slab62) - 74.340948 * (oxygen_slab62 - oxygen_slab63)) / 0.030589171 +  37.08995 * drad / rad * (oxygen_slab61 - oxygen_slab62) - 0.5 * (fg62 + fo62) * vm_oxygen * oxygen_slab62 / (km_oxygen + oxygen_slab62)
    d/dt(oxygen_slab63) <- dc_oxygen / rad^2 * (74.340948 * (oxygen_slab62 - oxygen_slab63) -  70.17699 * (oxygen_slab63 - oxygen_slab64)) / 0.028899588 + 34.699656 * drad / rad * (oxygen_slab62 - oxygen_slab63) - 0.5 * (fg63 + fo63) * vm_oxygen * oxygen_slab63 / (km_oxygen + oxygen_slab63)
    d/dt(oxygen_slab64) <- dc_oxygen / rad^2 * ( 70.17699 * (oxygen_slab63 - oxygen_slab64) - 66.133031 * (oxygen_slab64 - oxygen_slab65)) / 0.027258004 + 33.699656 * drad / rad * (oxygen_slab63 - oxygen_slab64) - 0.5 * (fg64 + fo64) * vm_oxygen * oxygen_slab64 / (km_oxygen + oxygen_slab64)
    d/dt(oxygen_slab65) <- dc_oxygen / rad^2 * (66.133031 * (oxygen_slab64 - oxygen_slab65) - 62.209072 * (oxygen_slab65 - oxygen_slab66)) / 0.025664421 + 32.699656 * drad / rad * (oxygen_slab64 - oxygen_slab65) - 0.5 * (fg65 + fo65) * vm_oxygen * oxygen_slab65 / (km_oxygen + oxygen_slab65)
    d/dt(oxygen_slab66) <- dc_oxygen / rad^2 * (62.209072 * (oxygen_slab65 - oxygen_slab66) - 58.405113 * (oxygen_slab66 - oxygen_slab67)) / 0.024118837 + 31.699656 * drad / rad * (oxygen_slab65 - oxygen_slab66) - 0.5 * (fg66 + fo66) * vm_oxygen * oxygen_slab66 / (km_oxygen + oxygen_slab66)
    d/dt(oxygen_slab67) <- dc_oxygen / rad^2 * (58.405113 * (oxygen_slab66 - oxygen_slab67) - 54.721155 * (oxygen_slab67 - oxygen_slab68)) / 0.022621254 + 30.699656 * drad / rad * (oxygen_slab66 - oxygen_slab67) - 0.5 * (fg67 + fo67) * vm_oxygen * oxygen_slab67 / (km_oxygen + oxygen_slab67)
    d/dt(oxygen_slab68) <- dc_oxygen / rad^2 * (54.721155 * (oxygen_slab67 - oxygen_slab68) - 51.157196 * (oxygen_slab68 - oxygen_slab69)) / 0.02117167 + 29.699656 * drad / rad * (oxygen_slab67 - oxygen_slab68) - 0.5 * (fg68 + fo68) * vm_oxygen * oxygen_slab68 / (km_oxygen + oxygen_slab68)
    d/dt(oxygen_slab69) <- dc_oxygen / rad^2 * (51.157196 * (oxygen_slab68 - oxygen_slab69) - 47.713237 * (oxygen_slab69 - oxygen_slab70)) / 0.019770087 + 28.699656 * drad / rad * (oxygen_slab68 - oxygen_slab69) - 0.5 * (fg69 + fo69) * vm_oxygen * oxygen_slab69 / (km_oxygen + oxygen_slab69)
    d/dt(oxygen_slab70) <- dc_oxygen / rad^2 * (47.713237 * (oxygen_slab69 - oxygen_slab70) - 44.389278 * (oxygen_slab70 - oxygen_slab71)) / 0.018416503 + 27.699656 * drad / rad * (oxygen_slab69 - oxygen_slab70) - 0.5 * (fg70 + fo70) * vm_oxygen * oxygen_slab70 / (km_oxygen + oxygen_slab70)
    d/dt(oxygen_slab71) <- dc_oxygen / rad^2 * (44.389278 * (oxygen_slab70 - oxygen_slab71) - 41.185319 * (oxygen_slab71 - oxygen_slab72)) / 0.01711092 + 26.699656 * drad / rad * (oxygen_slab70 - oxygen_slab71) - 0.5 * (fg71 + fo71) * vm_oxygen * oxygen_slab71 / (km_oxygen + oxygen_slab71)
    d/dt(oxygen_slab72) <- dc_oxygen / rad^2 * (41.185319 * (oxygen_slab71 - oxygen_slab72) - 38.101361 * (oxygen_slab72 - oxygen_slab73)) / 0.015853336 + 25.699656 * drad / rad * (oxygen_slab71 - oxygen_slab72) - 0.5 * (fg72 + fo72) * vm_oxygen * oxygen_slab72 / (km_oxygen + oxygen_slab72)
    d/dt(oxygen_slab73) <- dc_oxygen / rad^2 * (38.101361 * (oxygen_slab72 - oxygen_slab73) - 35.137402 * (oxygen_slab73 - oxygen_slab74)) / 0.014643753 + 24.699656 * drad / rad * (oxygen_slab72 - oxygen_slab73) - 0.5 * (fg73 + fo73) * vm_oxygen * oxygen_slab73 / (km_oxygen + oxygen_slab73)
    d/dt(oxygen_slab74) <- dc_oxygen / rad^2 * (35.137402 * (oxygen_slab73 - oxygen_slab74) - 32.293443 * (oxygen_slab74 - oxygen_slab75)) / 0.013482169 + 23.699656 * drad / rad * (oxygen_slab73 - oxygen_slab74) - 0.5 * (fg74 + fo74) * vm_oxygen * oxygen_slab74 / (km_oxygen + oxygen_slab74)
    d/dt(oxygen_slab75) <- dc_oxygen / rad^2 * (32.293443 * (oxygen_slab74 - oxygen_slab75) - 29.569484 * (oxygen_slab75 - oxygen_slab76)) / 0.012368586 + 22.699656 * drad / rad * (oxygen_slab74 - oxygen_slab75) - 0.5 * (fg75 + fo75) * vm_oxygen * oxygen_slab75 / (km_oxygen + oxygen_slab75)
    d/dt(oxygen_slab76) <- dc_oxygen / rad^2 * (29.569484 * (oxygen_slab75 - oxygen_slab76) - 26.965526 * (oxygen_slab76 - oxygen_slab77)) / 0.011303002 + 21.699656 * drad / rad * (oxygen_slab75 - oxygen_slab76) - 0.5 * (fg76 + fo76) * vm_oxygen * oxygen_slab76 / (km_oxygen + oxygen_slab76)
    d/dt(oxygen_slab77) <- dc_oxygen / rad^2 * (26.965526 * (oxygen_slab76 - oxygen_slab77) - 24.481567 * (oxygen_slab77 - oxygen_slab78)) / 0.010285419 + 20.699656 * drad / rad * (oxygen_slab76 - oxygen_slab77) - 0.5 * (fg77 + fo77) * vm_oxygen * oxygen_slab77 / (km_oxygen + oxygen_slab77)
    d/dt(oxygen_slab78) <- dc_oxygen / rad^2 * (24.481567 * (oxygen_slab77 - oxygen_slab78) - 22.117608 * (oxygen_slab78 - oxygen_slab79)) / 0.009315835 + 19.699656 * drad / rad * (oxygen_slab77 - oxygen_slab78) - 0.5 * (fg78 + fo78) * vm_oxygen * oxygen_slab78 / (km_oxygen + oxygen_slab78)
    d/dt(oxygen_slab79) <- dc_oxygen / rad^2 * (22.117608 * (oxygen_slab78 - oxygen_slab79) - 19.873649 * (oxygen_slab79 - oxygen_slab80)) / 0.0083942515 + 18.699656 * drad / rad * (oxygen_slab78 - oxygen_slab79) - 0.5 * (fg79 + fo79) * vm_oxygen * oxygen_slab79 / (km_oxygen + oxygen_slab79)
    d/dt(oxygen_slab80) <- dc_oxygen / rad^2 * (19.873649 * (oxygen_slab79 - oxygen_slab80) - 17.749691 * (oxygen_slab80 - oxygen_slab81)) / 0.007520668 + 17.699656 * drad / rad * (oxygen_slab79 - oxygen_slab80) - 0.5 * (fg80 + fo80) * vm_oxygen * oxygen_slab80 / (km_oxygen + oxygen_slab80)
    d/dt(oxygen_slab81) <- dc_oxygen / rad^2 * (17.749691 * (oxygen_slab80 - oxygen_slab81) - 15.745732 * (oxygen_slab81 - oxygen_slab82)) / 0.0066950845 + 16.699656 * drad / rad * (oxygen_slab80 - oxygen_slab81) - 0.5 * (fg81 + fo81) * vm_oxygen * oxygen_slab81 / (km_oxygen + oxygen_slab81)
    d/dt(oxygen_slab82) <- dc_oxygen / rad^2 * (15.745732 * (oxygen_slab81 - oxygen_slab82) - 13.861773 * (oxygen_slab82 - oxygen_slab83)) / 0.005917501 + 15.699656 * drad / rad * (oxygen_slab81 - oxygen_slab82) - 0.5 * (fg82 + fo82) * vm_oxygen * oxygen_slab82 / (km_oxygen + oxygen_slab82)
    d/dt(oxygen_slab83) <- dc_oxygen / rad^2 * (13.861773 * (oxygen_slab82 - oxygen_slab83) - 12.097814 * (oxygen_slab83 - oxygen_slab84)) / 0.0051879175 + 14.699656 * drad / rad * (oxygen_slab82 - oxygen_slab83) - 0.5 * (fg83 + fo83) * vm_oxygen * oxygen_slab83 / (km_oxygen + oxygen_slab83)
    d/dt(oxygen_slab84) <- dc_oxygen / rad^2 * (12.097814 * (oxygen_slab83 - oxygen_slab84) - 10.453856 * (oxygen_slab84 - oxygen_slab85)) / 0.004506334 + 13.699656 * drad / rad * (oxygen_slab83 - oxygen_slab84) - 0.5 * (fg84 + fo84) * vm_oxygen * oxygen_slab84 / (km_oxygen + oxygen_slab84)
    d/dt(oxygen_slab85) <- dc_oxygen / rad^2 * (10.453856 * (oxygen_slab84 - oxygen_slab85) - 8.9298969 * (oxygen_slab85 - oxygen_slab86)) / 0.0038727505 + 12.699656 * drad / rad * (oxygen_slab84 - oxygen_slab85) - 0.5 * (fg85 + fo85) * vm_oxygen * oxygen_slab85 / (km_oxygen + oxygen_slab85)
    d/dt(oxygen_slab86) <- dc_oxygen / rad^2 * (8.9298969 * (oxygen_slab85 - oxygen_slab86) - 7.5259381 * (oxygen_slab86 - oxygen_slab87)) / 0.003287167 + 11.699656 * drad / rad * (oxygen_slab85 - oxygen_slab86) - 0.5 * (fg86 + fo86) * vm_oxygen * oxygen_slab86 / (km_oxygen + oxygen_slab86)
    d/dt(oxygen_slab87) <- dc_oxygen / rad^2 * (7.5259381 * (oxygen_slab86 - oxygen_slab87) - 6.2419794 * (oxygen_slab87 - oxygen_slab88)) / 0.0027495835 + 10.699656 * drad / rad * (oxygen_slab86 - oxygen_slab87) - 0.5 * (fg87 + fo87) * vm_oxygen * oxygen_slab87 / (km_oxygen + oxygen_slab87)
    d/dt(oxygen_slab88) <- dc_oxygen / rad^2 * (6.2419794 * (oxygen_slab87 - oxygen_slab88) - 5.0780206 * (oxygen_slab88 - oxygen_slab89)) /   0.00226 + 9.6996563 * drad / rad * (oxygen_slab87 - oxygen_slab88) - 0.5 * (fg88 + fo88) * vm_oxygen * oxygen_slab88 / (km_oxygen + oxygen_slab88)
    d/dt(oxygen_slab89) <- dc_oxygen / rad^2 * (5.0780206 * (oxygen_slab88 - oxygen_slab89) - 4.0340618 * (oxygen_slab89 - oxygen_slab90)) / 0.0018184165 + 8.6996563 * drad / rad * (oxygen_slab88 - oxygen_slab89) - 0.5 * (fg89 + fo89) * vm_oxygen * oxygen_slab89 / (km_oxygen + oxygen_slab89)
    d/dt(oxygen_slab90) <- dc_oxygen / rad^2 * (4.0340618 * (oxygen_slab89 - oxygen_slab90) - 3.1101031 * (oxygen_slab90 - oxygen_slab91)) / 0.001424833 + 7.6996563 * drad / rad * (oxygen_slab89 - oxygen_slab90) - 0.5 * (fg90 + fo90) * vm_oxygen * oxygen_slab90 / (km_oxygen + oxygen_slab90)
    d/dt(oxygen_slab91) <- dc_oxygen / rad^2 * (3.1101031 * (oxygen_slab90 - oxygen_slab91) - 2.3061443 * (oxygen_slab91 - oxygen_slab92)) / 0.0010792495 + 6.6996563 * drad / rad * (oxygen_slab90 - oxygen_slab91) - 0.5 * (fg91 + fo91) * vm_oxygen * oxygen_slab91 / (km_oxygen + oxygen_slab91)
    d/dt(oxygen_slab92) <- dc_oxygen / rad^2 * (2.3061443 * (oxygen_slab91 - oxygen_slab92) - 1.6221856 * (oxygen_slab92 - oxygen_slab93)) / 0.00078166597 + 5.6996563 * drad / rad * (oxygen_slab91 - oxygen_slab92) - 0.5 * (fg92 + fo92) * vm_oxygen * oxygen_slab92 / (km_oxygen + oxygen_slab92)
    d/dt(oxygen_slab93) <- dc_oxygen / rad^2 * (1.6221856 * (oxygen_slab92 - oxygen_slab93) - 1.0582268 * (oxygen_slab93 - oxygen_slab94)) / 0.00053208247 + 4.6996563 * drad / rad * (oxygen_slab92 - oxygen_slab93) - 0.5 * (fg93 + fo93) * vm_oxygen * oxygen_slab93 / (km_oxygen + oxygen_slab93)
    d/dt(oxygen_slab94) <- dc_oxygen / rad^2 * (1.0582268 * (oxygen_slab93 - oxygen_slab94) - 0.61426804 * (oxygen_slab94 - oxygen_slab95)) / 0.00033049897 + 3.6996563 * drad / rad * (oxygen_slab93 - oxygen_slab94) - 0.5 * (fg94 + fo94) * vm_oxygen * oxygen_slab94 / (km_oxygen + oxygen_slab94)
    d/dt(oxygen_slab95) <- dc_oxygen / rad^2 * (0.61426804 * (oxygen_slab94 - oxygen_slab95) - 0.29030928 * (oxygen_slab95 - oxygen_slab96)) / 0.00017691546 + 2.6996563 * drad / rad * (oxygen_slab94 - oxygen_slab95) - 0.5 * (fg95 + fo95) * vm_oxygen * oxygen_slab95 / (km_oxygen + oxygen_slab95)
    d/dt(oxygen_slab96) <- dc_oxygen / rad^2 * (0.29030928 * (oxygen_slab95 - oxygen_slab96) - 0.050804693 * (oxygen_slab96 - oxygen_slab97)) / 7.1331959e-05 + 1.6996563 * drad / rad * (oxygen_slab95 - oxygen_slab96) - 0.5 * (fg96 + fo96) * vm_oxygen * oxygen_slab96 / (km_oxygen + oxygen_slab96)
    d/dt(oxygen_slab97) <- dc_oxygen / rad^2 * (0.050804693 * (oxygen_slab96 - oxygen_slab97)) / 1.3812126e-05 - 0.5 * (fg97 + fo97) * vm_oxygen * oxygen_slab97 / (km_oxygen + oxygen_slab97)

    # Equation 6: the spheroid starts at the medium concentrations
    glucose_slab1(0) <- cmed_glucose
    glucose_slab2(0) <- cmed_glucose
    glucose_slab3(0) <- cmed_glucose
    glucose_slab4(0) <- cmed_glucose
    glucose_slab5(0) <- cmed_glucose
    glucose_slab6(0) <- cmed_glucose
    glucose_slab7(0) <- cmed_glucose
    glucose_slab8(0) <- cmed_glucose
    glucose_slab9(0) <- cmed_glucose
    glucose_slab10(0) <- cmed_glucose
    glucose_slab11(0) <- cmed_glucose
    glucose_slab12(0) <- cmed_glucose
    glucose_slab13(0) <- cmed_glucose
    glucose_slab14(0) <- cmed_glucose
    glucose_slab15(0) <- cmed_glucose
    glucose_slab16(0) <- cmed_glucose
    glucose_slab17(0) <- cmed_glucose
    glucose_slab18(0) <- cmed_glucose
    glucose_slab19(0) <- cmed_glucose
    glucose_slab20(0) <- cmed_glucose
    glucose_slab21(0) <- cmed_glucose
    glucose_slab22(0) <- cmed_glucose
    glucose_slab23(0) <- cmed_glucose
    glucose_slab24(0) <- cmed_glucose
    glucose_slab25(0) <- cmed_glucose
    glucose_slab26(0) <- cmed_glucose
    glucose_slab27(0) <- cmed_glucose
    glucose_slab28(0) <- cmed_glucose
    glucose_slab29(0) <- cmed_glucose
    glucose_slab30(0) <- cmed_glucose
    glucose_slab31(0) <- cmed_glucose
    glucose_slab32(0) <- cmed_glucose
    glucose_slab33(0) <- cmed_glucose
    glucose_slab34(0) <- cmed_glucose
    glucose_slab35(0) <- cmed_glucose
    glucose_slab36(0) <- cmed_glucose
    glucose_slab37(0) <- cmed_glucose
    glucose_slab38(0) <- cmed_glucose
    glucose_slab39(0) <- cmed_glucose
    glucose_slab40(0) <- cmed_glucose
    glucose_slab41(0) <- cmed_glucose
    glucose_slab42(0) <- cmed_glucose
    glucose_slab43(0) <- cmed_glucose
    glucose_slab44(0) <- cmed_glucose
    glucose_slab45(0) <- cmed_glucose
    glucose_slab46(0) <- cmed_glucose
    glucose_slab47(0) <- cmed_glucose
    glucose_slab48(0) <- cmed_glucose
    glucose_slab49(0) <- cmed_glucose
    glucose_slab50(0) <- cmed_glucose
    glucose_slab51(0) <- cmed_glucose
    glucose_slab52(0) <- cmed_glucose
    glucose_slab53(0) <- cmed_glucose
    glucose_slab54(0) <- cmed_glucose
    glucose_slab55(0) <- cmed_glucose
    glucose_slab56(0) <- cmed_glucose
    glucose_slab57(0) <- cmed_glucose
    glucose_slab58(0) <- cmed_glucose
    glucose_slab59(0) <- cmed_glucose
    glucose_slab60(0) <- cmed_glucose
    glucose_slab61(0) <- cmed_glucose
    glucose_slab62(0) <- cmed_glucose
    glucose_slab63(0) <- cmed_glucose
    glucose_slab64(0) <- cmed_glucose
    glucose_slab65(0) <- cmed_glucose
    glucose_slab66(0) <- cmed_glucose
    glucose_slab67(0) <- cmed_glucose
    glucose_slab68(0) <- cmed_glucose
    glucose_slab69(0) <- cmed_glucose
    glucose_slab70(0) <- cmed_glucose
    glucose_slab71(0) <- cmed_glucose
    glucose_slab72(0) <- cmed_glucose
    glucose_slab73(0) <- cmed_glucose
    glucose_slab74(0) <- cmed_glucose
    glucose_slab75(0) <- cmed_glucose
    glucose_slab76(0) <- cmed_glucose
    glucose_slab77(0) <- cmed_glucose
    glucose_slab78(0) <- cmed_glucose
    glucose_slab79(0) <- cmed_glucose
    glucose_slab80(0) <- cmed_glucose
    glucose_slab81(0) <- cmed_glucose
    glucose_slab82(0) <- cmed_glucose
    glucose_slab83(0) <- cmed_glucose
    glucose_slab84(0) <- cmed_glucose
    glucose_slab85(0) <- cmed_glucose
    glucose_slab86(0) <- cmed_glucose
    glucose_slab87(0) <- cmed_glucose
    glucose_slab88(0) <- cmed_glucose
    glucose_slab89(0) <- cmed_glucose
    glucose_slab90(0) <- cmed_glucose
    glucose_slab91(0) <- cmed_glucose
    glucose_slab92(0) <- cmed_glucose
    glucose_slab93(0) <- cmed_glucose
    glucose_slab94(0) <- cmed_glucose
    glucose_slab95(0) <- cmed_glucose
    glucose_slab96(0) <- cmed_glucose
    glucose_slab97(0) <- cmed_glucose
    oxygen_slab1(0) <- cmed_oxygen
    oxygen_slab2(0) <- cmed_oxygen
    oxygen_slab3(0) <- cmed_oxygen
    oxygen_slab4(0) <- cmed_oxygen
    oxygen_slab5(0) <- cmed_oxygen
    oxygen_slab6(0) <- cmed_oxygen
    oxygen_slab7(0) <- cmed_oxygen
    oxygen_slab8(0) <- cmed_oxygen
    oxygen_slab9(0) <- cmed_oxygen
    oxygen_slab10(0) <- cmed_oxygen
    oxygen_slab11(0) <- cmed_oxygen
    oxygen_slab12(0) <- cmed_oxygen
    oxygen_slab13(0) <- cmed_oxygen
    oxygen_slab14(0) <- cmed_oxygen
    oxygen_slab15(0) <- cmed_oxygen
    oxygen_slab16(0) <- cmed_oxygen
    oxygen_slab17(0) <- cmed_oxygen
    oxygen_slab18(0) <- cmed_oxygen
    oxygen_slab19(0) <- cmed_oxygen
    oxygen_slab20(0) <- cmed_oxygen
    oxygen_slab21(0) <- cmed_oxygen
    oxygen_slab22(0) <- cmed_oxygen
    oxygen_slab23(0) <- cmed_oxygen
    oxygen_slab24(0) <- cmed_oxygen
    oxygen_slab25(0) <- cmed_oxygen
    oxygen_slab26(0) <- cmed_oxygen
    oxygen_slab27(0) <- cmed_oxygen
    oxygen_slab28(0) <- cmed_oxygen
    oxygen_slab29(0) <- cmed_oxygen
    oxygen_slab30(0) <- cmed_oxygen
    oxygen_slab31(0) <- cmed_oxygen
    oxygen_slab32(0) <- cmed_oxygen
    oxygen_slab33(0) <- cmed_oxygen
    oxygen_slab34(0) <- cmed_oxygen
    oxygen_slab35(0) <- cmed_oxygen
    oxygen_slab36(0) <- cmed_oxygen
    oxygen_slab37(0) <- cmed_oxygen
    oxygen_slab38(0) <- cmed_oxygen
    oxygen_slab39(0) <- cmed_oxygen
    oxygen_slab40(0) <- cmed_oxygen
    oxygen_slab41(0) <- cmed_oxygen
    oxygen_slab42(0) <- cmed_oxygen
    oxygen_slab43(0) <- cmed_oxygen
    oxygen_slab44(0) <- cmed_oxygen
    oxygen_slab45(0) <- cmed_oxygen
    oxygen_slab46(0) <- cmed_oxygen
    oxygen_slab47(0) <- cmed_oxygen
    oxygen_slab48(0) <- cmed_oxygen
    oxygen_slab49(0) <- cmed_oxygen
    oxygen_slab50(0) <- cmed_oxygen
    oxygen_slab51(0) <- cmed_oxygen
    oxygen_slab52(0) <- cmed_oxygen
    oxygen_slab53(0) <- cmed_oxygen
    oxygen_slab54(0) <- cmed_oxygen
    oxygen_slab55(0) <- cmed_oxygen
    oxygen_slab56(0) <- cmed_oxygen
    oxygen_slab57(0) <- cmed_oxygen
    oxygen_slab58(0) <- cmed_oxygen
    oxygen_slab59(0) <- cmed_oxygen
    oxygen_slab60(0) <- cmed_oxygen
    oxygen_slab61(0) <- cmed_oxygen
    oxygen_slab62(0) <- cmed_oxygen
    oxygen_slab63(0) <- cmed_oxygen
    oxygen_slab64(0) <- cmed_oxygen
    oxygen_slab65(0) <- cmed_oxygen
    oxygen_slab66(0) <- cmed_oxygen
    oxygen_slab67(0) <- cmed_oxygen
    oxygen_slab68(0) <- cmed_oxygen
    oxygen_slab69(0) <- cmed_oxygen
    oxygen_slab70(0) <- cmed_oxygen
    oxygen_slab71(0) <- cmed_oxygen
    oxygen_slab72(0) <- cmed_oxygen
    oxygen_slab73(0) <- cmed_oxygen
    oxygen_slab74(0) <- cmed_oxygen
    oxygen_slab75(0) <- cmed_oxygen
    oxygen_slab76(0) <- cmed_oxygen
    oxygen_slab77(0) <- cmed_oxygen
    oxygen_slab78(0) <- cmed_oxygen
    oxygen_slab79(0) <- cmed_oxygen
    oxygen_slab80(0) <- cmed_oxygen
    oxygen_slab81(0) <- cmed_oxygen
    oxygen_slab82(0) <- cmed_oxygen
    oxygen_slab83(0) <- cmed_oxygen
    oxygen_slab84(0) <- cmed_oxygen
    oxygen_slab85(0) <- cmed_oxygen
    oxygen_slab86(0) <- cmed_oxygen
    oxygen_slab87(0) <- cmed_oxygen
    oxygen_slab88(0) <- cmed_oxygen
    oxygen_slab89(0) <- cmed_oxygen
    oxygen_slab90(0) <- cmed_oxygen
    oxygen_slab91(0) <- cmed_oxygen
    oxygen_slab92(0) <- cmed_oxygen
    oxygen_slab93(0) <- cmed_oxygen
    oxygen_slab94(0) <- cmed_oxygen
    oxygen_slab95(0) <- cmed_oxygen
    oxygen_slab96(0) <- cmed_oxygen
    oxygen_slab97(0) <- cmed_oxygen

    # Outputs: radii of the zone boundaries (mm) and the central concentrations (mM)
    rad_nonprolif <- (3 * vol_nonprolif / (4 * pi))^(1 / 3)
    rad_necrotic <- (3 * vol_necrotic / (4 * pi))^(1 / 3)
    glucose_centre <- glucose_slab97
    oxygen_centre <- oxygen_slab97
  })
}
