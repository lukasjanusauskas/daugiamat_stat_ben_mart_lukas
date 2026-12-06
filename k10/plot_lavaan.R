library(lavaan)
library(car)
library(lavaanPlot)
library(DiagrammeRsvg)
library(rsvg)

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

model <- "
  social =~ ppltrst + pplfair + pplhlp
  legal  =~ trstlgl + trstplc_boxcox
  stfdem ~ social + legal
  social ~~ legal
"
fit <- sem(model, data = lt, estimator = "MLR", missing = "fiml")

labels <- list(
  social         = "Socialinis\npasitikėjimas",
  legal          = "Pasitikėjimas\nteisine sistema",
  ppltrst        = "Pasitikėjimas\nžmonėmis",
  pplfair        = "Žmonių\nsąžiningumas",
  pplhlp         = "Pagalba\nkitiems",
  trstlgl        = "Teisinė\nsistema",
  trstplc_boxcox = "Policija\n(Box-Cox)",
  stfdem         = "Pasitenkinimas\ndemokratija"
)

p <- lavaanPlot(
  model = fit,
  labels = labels,
  node_options = list(shape = "box", fontname = "Helvetica", fontsize = 16, penwidth = 1.5),
  edge_options = list(color = "black", fontname = "Helvetica", fontsize = 15, penwidth = 1.5),
  graph_options = list(rankdir = "TB", nodesep = "0.5", ranksep = "1.0"),
  coefs = TRUE,
  stand = TRUE,
  covs = TRUE
)

dot <- p$x$diagram
dot <- gsub("social->(ppltrst|pplfair|pplhlp) \\[", "\\1->social [dir = back, ", dot)
dot <- gsub("legal->(trstlgl|trstplc_boxcox) \\[", "\\1->legal [dir = back, ", dot)
dot <- sub("\\}$", "  { rank=same; ppltrst; pplfair; pplhlp; trstlgl; trstplc_boxcox }\n  { rank=same; social; legal }\n}", dot)
p$x$diagram <- dot

svg_txt <- export_svg(p)
rsvg_pdf(charToRaw(svg_txt), file = "k10/sem_lavaanplot.pdf")
rsvg_png(charToRaw(svg_txt), file = "k10/sem_lavaanplot.png", width = 2400)
