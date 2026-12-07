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

# ---- Estimated model --------------------------------------------------------
# All coefficients shown in the plot come from this model.

plot_model <- '
  # matavimo dalis
  social =~ ppltrst + pplfair + pplhlp     # socialinis pasitikėjimas
  legal  =~ trstlgl + trstplc_boxcox       # pasitikėjimas teisine sistema (teismai, policija)

  # indikatorių likutinių paklaidų kovariacija
  trstplc_boxcox ~~ trstlgl

  # struktūrinė dalis
  stfdem ~ a*legal + b*social
  social ~~ legal
'
fit_plot <- sem(plot_model, data = lt, estimator = "MLR", missing = "fiml",
                orthogonal = TRUE)

# ---- Drawing-only structure with explicit error terms -----------------------
# Same paths, but every residual is written as its own latent variable
# (e1-e5, d) so that semPaths can draw it as a bubble. This model is NOT
# estimated (do.fit = FALSE): it only supplies the nodes and arrows. All
# numbers on the arrows are taken from fit_plot below.

draw_model <- '
  social =~ ppltrst + pplfair + pplhlp
  legal  =~ trstlgl + trstplc_boxcox
  stfdem ~ legal + social
  social ~~ legal

  # error terms
  e1 =~ 1*ppltrst
  e2 =~ 1*pplfair
  e3 =~ 1*pplhlp
  e4 =~ 1*trstlgl
  e5 =~ 1*trstplc_boxcox
  d  =~ 1*stfdem

  ppltrst        ~~ 0*ppltrst
  pplfair        ~~ 0*pplfair
  pplhlp         ~~ 0*pplhlp
  trstlgl        ~~ 0*trstlgl
  trstplc_boxcox ~~ 0*trstplc_boxcox
  stfdem         ~~ 0*stfdem

  # residual covariance of trstlgl and trstplc_boxcox, drawn between e4 and e5
  e4 ~~ e5
'
draw_obj <- sem(draw_model, data = lt, missing = "fiml",
                orthogonal = TRUE, do.fit = FALSE)

# Standardized estimates of the estimated model (same as summary(fit_plot, standardized = TRUE), Std.all)
ss <- standardizedSolution(fit_plot)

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
# variables in the middle, outcome at the bottom with its error to the right.
# Vertical distances between rows (smaller = shorter arrows):
gap_err <- 0.565   # error bubbles   -> indicators
gap_lat <- 1.0    # indicators      -> latent variables
gap_out <- 1.0    # latent variables -> outcome
x_out   <- (-2.5 + 2.0) / 2   # stfdem centred between the two latent variables
x_d     <- x_out + 0.97       # d to the right of stfdem

y_ind <- 0
y_err <- y_ind + gap_err
y_lat <- y_ind - gap_lat
y_out <- y_lat - gap_out

pos <- rbind(
  e1             = c(-4.0, y_err),
  e2             = c(-2.5, y_err),
  e3             = c(-1.0, y_err),
  e4             = c( 1.0, y_err),
  e5             = c( 3.0, y_err),
  ppltrst        = c(-4.0, y_ind),
  pplfair        = c(-2.5, y_ind),
  pplhlp         = c(-1.0, y_ind),
  trstlgl        = c( 1.0, y_ind),
  trstplc_boxcox = c( 3.0, y_ind),
  social         = c(-2.5, y_lat),
  legal          = c( 2.0, y_lat),
  stfdem         = c(x_out, y_out),
  d              = c( x_d, y_out)
)

# Bend of the covariance arcs: 0 = straight, larger = stronger bend.
# Positive = arc bulges upward. If an arc bends to the wrong side, flip the sign.
bend_errors  <-  2.0   # e4     <-> e5     (above the error bubbles)
bend_latents <-  0.9   # social <-> legal  (above the ellipses, so it does not cross the paths to stfdem)

error_size <- 4.5      # diameter of the error bubbles

arrow_size <- 3        # arrowhead size

# Plot margins c(bottom, left, top, right); top is larger to fit the e4 <-> e5 arc and its label
plot_mar <- c(1.5, 1.4, 4.3, 1.5)

# ---- Build the plot ---------------------------------------------------------

# Drawing structure without the covariances fixed to 0 (added by orthogonal = TRUE)
sm <- semPlotModel(draw_obj)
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
  what = "paths", whatLabels = "no",   # numbers are added below from fit_plot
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
  asize = arrow_size, curvePivot = FALSE,
  # fixedStyle = 1,   # uncomment to draw the loadings fixed to 1 solid instead of dashed
  mar = plot_mar,
  DoNotPlot = TRUE
)

# Error bubbles: small circles
ie <- match(error_nodes, node_names)
p$graphAttributes$Nodes$shape[ie]  <- "circle"
p$graphAttributes$Nodes$width[ie]  <- error_size
p$graphAttributes$Nodes$height[ie] <- error_size

# Error arrows: solid and without a number
el <- p$Edgelist
err_edges <- which(el$from %in% ie & !el$bidirectional)
p$graphAttributes$Edges$lty[err_edges]    <- 1
p$graphAttributes$Edges$labels[err_edges] <- ""

# Arrow numbers: standardized estimates (Std.all) from fit_plot
std_value <- function(from, to, bidir) {
  if (bidir) {
    if (all(c(from, to) %in% c("e4", "e5"))) { from <- "trstlgl"; to <- "trstplc_boxcox" }
    r <- ss[ss$op == "~~" & ((ss$lhs == from & ss$rhs == to) | (ss$lhs == to & ss$rhs == from)), ]
  } else if (to == "stfdem") {
    r <- ss[ss$op == "~"  & ss$lhs == to & ss$rhs == from, ]
  } else {
    r <- ss[ss$op == "=~" & ss$lhs == from & ss$rhs == to, ]
  }
  r$est.std[1]
}
edge_from <- node_names[el$from]
edge_to   <- node_names[el$to]
for (h in seq_along(el$from)) {
  if (h %in% err_edges || el$from[h] == el$to[h]) next
  val <- std_value(edge_from[h], edge_to[h], el$bidirectional[h])
  p$graphAttributes$Edges$labels[h] <- formatC(val, format = "f", digits = 2)
}

# Check: numbers on the arrows (compare with Std.all in summary(fit_plot, standardized = TRUE))
print(data.frame(from = edge_from, to = edge_to,
                 label = p$graphAttributes$Edges$labels)[-err_edges, ])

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

# ---- Save -------------------------------------------------------------------

cairo_pdf("k10/sem_sempaths_legal.pdf", width = 11, height = 4.8)
plot(p)
dev.off()

png("k10/sem_sempaths_legal.png", width = 3300, height = 1440, res = 300, type = "cairo")
plot(p)
dev.off()