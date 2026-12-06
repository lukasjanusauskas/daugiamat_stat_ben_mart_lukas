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

# ---- Plotting model with explicit error terms ------------------------------
# The same model, but every residual is written as its own latent variable
# (e1-e5, d) with a loading fixed to 1, so that semPaths can draw it as a
# bubble. Statistically identical to `fit` (checked below); used only for the plot.

plot_model <- '
  social =~ ppltrst + pplfair + pplhlp
  legal  =~ trstlgl + trstplc_boxcox
  stfdem ~ a*legal
  social ~~ legal

  # error terms
  e1 =~ 1*ppltrst
  e2 =~ 1*pplfair
  e3 =~ 1*pplhlp
  e4 =~ 1*trstlgl
  e5 =~ 1*trstplc_boxcox
  d  =~ 1*stfdem

  # their variances replace the residual variances of the observed variables
  ppltrst        ~~ 0*ppltrst
  pplfair        ~~ 0*pplfair
  pplhlp         ~~ 0*pplhlp
  trstlgl        ~~ 0*trstlgl
  trstplc_boxcox ~~ 0*trstplc_boxcox
  stfdem         ~~ 0*stfdem

  # residual covariance, now between the error terms
  e4 ~~ e5
'
# orthogonal = TRUE: errors are uncorrelated with each other and with the
# factors, except for the covariances written explicitly above
fit_plot <- sem(plot_model, data = lt, estimator = "MLR", missing = "fiml",
                orthogonal = TRUE)

# Check: both rows should be identical
print(rbind(
  original = fitMeasures(fit,      c("chisq.scaled", "df.scaled", "pvalue.scaled", "rmsea.robust")),
  plot     = fitMeasures(fit_plot, c("chisq.scaled", "df.scaled", "pvalue.scaled", "rmsea.robust"))
))

# ---- Plot settings ----------------------------------------------------------

labels <- c(
  social         = "Socialinis\npasitikėjimas",
  legal          = "Pasitikėjimas\nteisine sistema",
  ppltrst        = "Pasitikėjimas\nžmonėmis",
  pplfair        = "Žmonių\nsąžiningumas",
  pplhlp         = "Pagalba\nkitiems",
  trstlgl        = "Teisinė\nsistema",
  trstplc_boxcox = "Policija\n(Box-Cox)",
  stfdem         = "Pasitenkinimas\ndemokratija",
  e1 = "e₁", e2 = "e₂", e3 = "e₃", e4 = "e₄", e5 = "e₅",
  d  = "d"
)
error_nodes <- c("e1", "e2", "e3", "e4", "e5", "d")

# Node positions (x, y): errors on top, indicators below them, latent
# variables in the middle, outcome at the bottom with its error to the right
pos <- rbind(
  e1             = c(-4.0,  1.8),
  e2             = c(-2.5,  1.8),
  e3             = c(-1.0,  1.8),
  e4             = c( 1.0,  1.8),
  e5             = c( 3.0,  1.8),
  ppltrst        = c(-4.0,  1),
  pplfair        = c(-2.5,  1),
  pplhlp         = c(-1.0,  1),
  trstlgl        = c( 1.0,  1),
  trstplc_boxcox = c( 3.0,  1),
  social         = c(-2.5,  0),
  legal          = c( 2.0,  0),
  stfdem         = c( 2.0, -1),
  d              = c( 3.6, -1)
)

# Bend of the covariance arcs: 0 = straight, larger = stronger bend.
# Positive = arc bulges upward. If an arc bends to the wrong side, flip the sign.
bend_errors  <-  2.0   # e4     <-> e5     (above the error bubbles)
bend_latents <- -1.5   # social <-> legal  (below the ellipses)

error_size <- 4.5      # diameter of the error bubbles

# ---- Build the plot ---------------------------------------------------------

# Plot model without the covariances fixed to 0 (added by orthogonal = TRUE)
# and without the zero residual variances of the observed variables
sm <- semPlotModel(fit_plot)
zero_cov <- sm@Pars$edge == "<->" & sm@Pars$fixed & abs(sm@Pars$est) < 1e-10
sm@Pars <- sm@Pars[!zero_cov, ]

# Node order used internally by semPaths
node_names <- semPaths(sm, nCharNodes = 0, residuals = FALSE,
                       intercepts = FALSE, DoNotPlot = TRUE)$graphAttributes$Nodes$labels

# Node labels: text for variables, math subscripts for errors (e[1] -> e with subscript 1)
node_labels <- lapply(node_names, function(n) {
  if (grepl("^e[0-9]$", n)) as.expression(bquote(e[.(substring(n, 2))]))
  else if (n == "d") as.expression(quote(d))
  else labels[[n]]
})

p <- semPaths(
  sm,
  what = "paths", whatLabels = "std",
  layout = pos[node_names, ],
  nodeLabels = node_labels,
  nCharNodes = 0,
  residuals = FALSE,    # residuals are drawn as the e / d bubbles instead
  exoVar = FALSE,       # no variance loops on factors and errors
  intercepts = FALSE,
  shapeMan = "rectangle", shapeLat = "ellipse",
  sizeMan = 13, sizeMan2 = 6,
  sizeLat = 14, sizeLat2 = 7,
  label.cex = 1.1, label.scale = FALSE,
  edge.label.cex = 1.0, edge.color = "black", edge.width = 1.2,
  asize = 3, curvePivot = FALSE,
  # fixedStyle = 1,   # uncomment to draw the loadings fixed to 1 solid instead of dashed
  mar = c(1, 2, 3, 1),
  DoNotPlot = TRUE
)

# Error bubbles: small circles
ie <- match(error_nodes, node_names)
p$graphAttributes$Nodes$shape[ie]  <- "circle"
p$graphAttributes$Nodes$width[ie]  <- error_size
p$graphAttributes$Nodes$height[ie] <- error_size

# Error arrows: solid and without a number (their loading is fixed to 1)
el <- p$Edgelist
err_edges <- which(el$from %in% ie & !el$bidirectional)
p$graphAttributes$Edges$lty[err_edges]    <- 1
p$graphAttributes$Edges$labels[err_edges] <- ""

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
p <- set_bend(p, "e4",     "e5",    bend_errors)
p <- set_bend(p, "social", "legal", bend_latents)

# Check: should print two non-zero values (one per covariance arc)
print(p$graphAttributes$Edges$curve[p$Edgelist$bidirectional & p$Edgelist$from != p$Edgelist$to])

# ---- Save -------------------------------------------------------------------

cairo_pdf("k10/sem_sempaths_legal.pdf", width = 11, height = 8)
plot(p)
dev.off()

png("k10/sem_sempaths_legal.png", width = 3300, height = 2400, res = 300, type = "cairo")
plot(p)
dev.off()

