library(lavaan)
library(car)
library(semPlot)

ess <- read.csv("k6/Duomenys/ESS10.csv", stringsAsFactors = FALSE)
v <- c("ppltrst", "pplfair", "pplhlp", "trstlgl", "trstplc", "stfdem")
lt <- ess[ess$cntry == "LT", v]
for (x in v) lt[[x]][lt[[x]] %in% c(77, 88, 99)] <- NA

idx <- which(!is.na(lt$trstplc))
vals <- lt$trstplc[idx]
sv <- vals + if (min(vals) <= 0) abs(min(vals)) + 1 else 0
bl <- as.numeric(powerTransform(sv ~ 1, family = "bcPower")$lambda)
lt$trstplc_boxcox <- NA_real_
lt$trstplc_boxcox[idx] <- bcPower(sv, lambda = bl)

model <- '
  # matavimo dalis
  social =~ ppltrst + pplfair + pplhlp     # socialinis pasitikėjimas
  legal  =~ trstlgl + trstplc_boxcox       # pasitikėjimas teisine sistema (teismai, policija)

  # indikatorių likutinių paklaidų kovariacija
  trstplc_boxcox ~~ trstlgl

  # struktūrinė dalis
  stfdem ~ a*legal
  social ~~ legal
'
fit <- sem(model, data = lt, estimator = "MLR", missing = "fiml")

# ---- Plot settings ----------------------------------------------------------

labels <- c(
  social         = "Socialinis\npasitikėjimas",
  legal          = "Pasitikėjimas\nteisine sistema",
  ppltrst        = "Pasitikėjimas\nžmonėmis",
  pplfair        = "Žmonių\nsąžiningumas",
  pplhlp         = "Pagalba\nkitiems",
  trstlgl        = "Teisinė\nsistema",
  trstplc_boxcox = "Policija\n(Box-Cox)",
  stfdem         = "Pasitenkinimas\ndemokratija"
)

# Node positions (x, y): indicators on top, latent variables in the middle,
# outcome at the bottom, under the factor that predicts it
pos <- rbind(
  ppltrst        = c(-4.0,  1),
  pplfair        = c(-2.5,  1),
  pplhlp         = c(-1.0,  1),
  trstlgl        = c( 1.0,  1),
  trstplc_boxcox = c( 3.0,  1),
  social         = c(-2.5,  0),
  legal          = c( 2.0,  0),
  stfdem         = c( 2.0, -1)
)

# Bend of the covariance arcs: 0 = straight, larger = stronger bend.
# Positive = arc bulges upward. If an arc bends to the wrong side, flip the sign.
bend_indicators <-  2.5   # trstlgl <-> trstplc_boxcox (above the boxes)
bend_latents    <- -1.5   # social  <-> legal          (below the ellipses)

# ---- Build the plot ---------------------------------------------------------

# Node order used internally by semPaths
node_names <- semPaths(fit, nCharNodes = 0, residuals = FALSE,
                       intercepts = FALSE, DoNotPlot = TRUE)$graphAttributes$Nodes$labels

p <- semPaths(
  fit,
  what = "paths", whatLabels = "std",
  layout = pos[node_names, ],
  nodeLabels = unname(labels[node_names]),
  nCharNodes = 0,
  residuals = FALSE, intercepts = FALSE,
  shapeMan = "rectangle", shapeLat = "ellipse",
  sizeMan = 13, sizeMan2 = 6,
  sizeLat = 14, sizeLat2 = 7,
  label.cex = 1.1, label.scale = FALSE,
  edge.label.cex = 1.0, edge.color = "black", edge.width = 1.2,
  asize = 3, curvePivot = FALSE,
  # fixedStyle = 1,   # uncomment to draw the loadings fixed to 1 solid instead of dashed
  mar = c(6, 6, 6, 6),
  DoNotPlot = TRUE
)

# Set the bend of each covariance edge, regardless of edge direction
set_bend <- function(p, a, b, bend) {
  el  <- p$Edgelist
  ia  <- match(a, node_names)
  ib  <- match(b, node_names)
  hit <- which((el$from == ia & el$to == ib) | (el$from == ib & el$to == ia))
  for (h in hit) {
    left_to_right <- pos[node_names[el$from[h]], 1] < pos[node_names[el$to[h]], 1]
    p$graphAttributes$Edges$curve[h] <- if (left_to_right) bend else -bend
  }
  p
}
p <- set_bend(p, "trstlgl", "trstplc_boxcox", bend_indicators)
p <- set_bend(p, "social",  "legal",          bend_latents)

# Check: should print two non-zero values (one per covariance arc)
print(p$graphAttributes$Edges$curve[p$Edgelist$bidirectional & p$Edgelist$from != p$Edgelist$to])

# ---- Save -------------------------------------------------------------------

cairo_pdf("k10/sem_sempaths_legal.pdf", width = 11, height = 7)
plot(p)
dev.off()

png("k10/sem_sempaths_legal.png", width = 3300, height = 2100, res = 300, type = "cairo")
plot(p)
dev.off()