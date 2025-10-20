# The code here comes from Chapter 2 of Phylogenetic Comparative Methods in R
# by Liam J. Revell and Luke J. Harmon

# Setup -----

# load packages
library(phytools)

# Warmup: Brownian motion -----

# discrete time BM simulation

# set parameters
n <- 100
t <- 100
sig2 <- 1 / t
time <- 0:t
X <- rbind(rep(0, n), matrix(rnorm(n * t, sd = sqrt(sig2)), t, n))
Y <- apply(X, 2, cumsum)
plot(
  time,
  Y[, 1],
  ylim = range(Y),
  xlab = "time",
  ylab = "phenotype",
  type = "l"
)
apply(Y, 2, lines, x = time)

# 2.2.1 Worst-case scenario ----

# readintree
tree <- read.tree(
  text = "((A, B, C, D, E, F, G, H, I, J, K, L, M),(N, 0, P, Q, R, S, T, U, V, W, X, Y, Z));"
)

# set branch lengths on the tree
tree <- compute.brlen(tree, power = 1.8)

# simulate data, independently for x & y
set.seed(12345)
x <- fastBM(tree)
y <- fastBM(tree)

# plot the results with clades A &B labeled # split plotting area
par(mfrow = c(1, 2))
# graph tree
plotTree(
  tree,
  type = "cladogram",
  ftype = "off",
  mar = c(5.1, 4.1, 3.1, 2.1),
  color = "darkgray",
  xlim = c(0, 1.3),
  Ylim = c(1, Ntip(tree))
)
# add points at the tips of the tree to match those on our scatterplot
points(rep(1, 13), 1:13, pch = 21, bg = "lightgray", cex = 1.2)
points(rep(1, 13), 14:26, pch = 22, bg = "black", cex = 1.2)
# add clade labels to the tree
cladelabels(tree, "A", node = 28, offset = 2)
cladelabels(tree, "B", node = 29, offset = 2)
mtext("(a)", line = 1, adj = 0, cex = 1.5)
# create scatterplot of x & y
par(mar = c(5.1, 4.1, 3.1, 2.1))
plot(x, y, bty = "n", las = 1)
points(x[1:13], y[1:13], pch = 21, bg = "lightgray", cex = 1.2)
points(x[14:26], y[14:26], pch = 22, bg = "black", cex = 1.2)
mtext("(b)", line = 1, adj = 0, cex = 1.5)

# 2.3.1 Fitting linear models ---

# Load data
mammalHR <- read.csv("mammalHR.csv", row.names = 1)

# Check data
head(mammalHR)

# Plot data
# set margins of the plot
par(mar = c(5.1, 5.1, 1.1, 1.1)) ## create scatterplot
plot(
  homeRange ~ bodyMass,
  data = mammalHR,
  xlab = "body mass (kg) ",
  ylab = expression(paste("home range (km"^"2", ")")),
  pch = 21,
  bg = "gray",
  cex = 1.2,
  log = "xy",
  las = 1,
  cex.axis = 0.7,
  cex.lab = 0.9,
  bty = "n"
)

# 2.3.2 Orindary least squares regression ----

# (NON-phylogenetic method)

fit.ols <- lm(log(homeRange) ~ log(bodyMass), data = mammalHR)

# Check output
fit.ols
summary(fit.ols)

# Plot results
# set margins and graph scatterplot
par(mar = c(5.1, 5.1, 1.1, 1.1))
plot(
  homeRange ~ bodyMass,
  data = mammalHR,
  xlab = "body mass (kg) ",
  ylab = expression(paste("home range (km"^"2", ")")),
  pch = 21,
  bg = "gray",
  cex = 1.2,
  log = "xy",
  las = 1,
  cex.axis = 0.7,
  cex.lab = 0.9,
  bty = "n"
)
# add the line of best fit from lm
lines(mammalHR$bodyMass, exp(predict(fit.ols)), lwd = 2, col = "darkgray")

# 2.3.3 Computing phylogenetically independent contrasts ----

# Load phylogeny of mammals
mammal.tree <- read.tree("mammalHR.phy")

# Plot phylogeny
plotTree(
  mammal.tree,
  ftype = "i",
  size = 0.7,
  lwd = 1
)
# add node labels to the plotted tree
nodelabels(bg = "white", cex = 0.5, frame = "circle")

# pull our home range and body mass as numeric vectors
homeRange <- setNames(mammalHR[, "homeRange"], rownames(mammalHR))
bodyMass <- setNames(mammalHR[, "bodyMass"], rownames(mammalHR))
# compute PICs for home range and body size
pic.homerange <- pic(log(homeRange), mammal.tree)
pic.bodymass <- pic(log(bodyMass), mammal.tree)

# inspect one of the independent contrasts
head(pic.homerange, n = 20)

# 2.3.4 Fitting a linear regression to contrasts ----

# fit linear model to PICs without intercept
fit.pic <- lm(pic.homerange ~ pic.bodymass + 0)
fit.pic

# Plot contrasts and fitted regression model
# set margins
par(mar = c(5.1, 5.1, 1.1, 1.1))
# graph scatterplot of contrasts
plot(
  pic.homerange ~ pic.bodymass,
  xlab = "PICs for log (body mass)",
  ylab = "PICs for 10g (range size)",
  pch = 21,
  bg = "gray",
  cex = 1.2,
  las = 1,
  cex.axis = 0.7,
  cex.lab = 0.9,
  bty = "n"
)
# add gridlines to the plot
abline(h = 0, lty = "dotted")
abline(v = 0, lty = "dotted")
# reset graphing limits of the plot to the ## x/y range of our PICs
clip(
  min(pic.bodymass),
  max(pic.bodymass),
  min(pic.homerange),
  max(pic.homerange)
)

# graph our fitted line
abline(fit.pic, lwd = 2, col = "darkgray")

# 2.4 What happens if we ignore the tree? ----

# Set seed
set.seed(1001)

# Simulate tree

# set starting tree to NULL
tree <- NULL
# repeat simulation until non-NULL (i.e., non-extinct tree is obtained)
while (is.null(tree)) {
  tree <- pbtree(
    n = 100,
    b = 1,
    d = 0.8,
    extant.only = TRUE
  )
}
# plot the simulated tree
plotTree(tree, ftype = "off", color = "darkgray", lwd = 1)

# simulate evolution of two *independent* characters, x and y

x <- fastBM(tree)
y <- fastBM(tree)

# Make a scatterplot of the values
## set figure margins
par(mar = c(5.1, 4.1, 1.1, 1.1))
# create scatterplot of x & y
plot(
  x,
  y,
  cex = 1.2,
  pch = 21,
  bg = "gray",
  las = 1,
  cex.axis = 0.7,
  cex.lab = 0.9,
  bty = "n"
)
## add gridlines to the plot
grid()
## abbreviate the plotting area to match ## the range of our variables
clip(min(x), max(x), min(y), max(y))
## fit our linear model using OLS
fit.ols <- lm(y ~ x)
## add our fitted regression line to the plot
abline(fit.ols, lwd = 2, col = "darkgray")

# Check output
fit.ols
summary(fit.ols)

# Plot phylomorphospace
## set plotting margins
par(
  mar = c(5.1, 5.1, 1.1, 1.1),
  cex.axis = 0.7,
  cex.lab = 0.9
)
# graph phylomorphospace projection
phylomorphospace(
  tree,
  cbind(x, y),
  label = "off",
  node.size = c(0, 0),
  bty = "n",
  las = 1
)
## overlay points onto the phylomorphospace plot
points(x, y, pch = 21, bg = "gray", cex = 1.2)
## add gridlines
grid()
## clip plot
clip(min(x), max(x), min(y), max(y)) ##addfittedregressionline
abline(fit.ols, lwd = 2)

# Compute PICs

# compute PICs for x and y
ix <- pic(x, tree)
iy <- pic(y, tree)
## fit PIC regression through the origin
fit.pic <- lm(iy ~ ix + 0)
fit.pic

# Plot
## set plotting margins
par(mar = c(5.1, 4.2, 1.1, 1.1))
# graph scatterplot of PICs
plot(
  ix,
  iy,
  cex = 1.2,
  pch = 21,
  bg = "gray",
  las = 1,
  xlab = "PICs for x",
  ylab = "PICs for y",
  cex.axis = 0.7,
  cex.lab = 0.9,
  bty = "n"
)
# add gridlinest o plot
grid()
# clip plotting area
clip(min(ix), max(ix), min(iy), max(iy))
# add fitted regression line
abline(fit.pic, lwd = 2, col = "darkgray")

# Check for significance
summary(fit.pic)

# 2.4.1 An experiment to measure the effect of ignoring phylogeny ----

# custom function to simulate a birth-death tree, under particular fixed
# conditions, and discard any tree that goes extinct before the end of the
# simulation

foo <- function() {
  tree <- NULL
  while (is.null(tree)) {
    tree <- pbtree(n = 100, b = 1, d = 0.8, extant.only = TRUE, quiet = TRUE)
  }
  tree
}

# simulate 500 trees in a list using replicate
trees <- replicate(500, foo(), simplify = FALSE)
#assign "multiPhylo" class attribute
class(trees) <- "multiPhylo"


# simulate a list of x & y vectors, one for each tree in our "multiPhylo" object
x <- lapply(trees, fastBM)
y <- lapply(trees, fastBM)


## custom function to fit y~x
foo <- function(x, y) {
  lm(y ~ x)
}
# mapply function call to fit y~x to each pair of vectors in our two lists
fits.ols <- mapply(foo, x, y, SIMPLIFY = FALSE)

# custom function t o get P-value of fitted model
foo <- function(fit) {
  anova(fit)[["Pr(>F)"]][1]
}
## sapply call to iterate foo over list of fits
pval.ols <- sapply(fits.ols, foo)

## compute contrasts on all x and y
pic.x <- mapply(pic, x, trees, SIMPLIFY = FALSE)
pic.y <- mapply(pic, y, trees, SIMPLIFY = FALSE)
## custom function to fi t linear model without ## intercept
foo <- function(x, y) {
  lm(y ~ x + 0)
}
## iterate over contrasts vectors
fits.pic <- mapply(foo, pic.x, pic.y, SIMPLIFY = FALSE)

# custom function to pull out P-value of fitted  model

foo <- function(fit) {
  anova(fit)[["Pr(>F)"]][1]
} ## iterate over fitted models
pval.pic <- sapply(fits.pic, foo)

# compute histograms for OLS without plotting
h1 <- hist(pval.ols, breaks = 20, plot = FALSE) ## convert counts to relative frequency

h1$counts <- h1$counts / sum(h1$counts)
## repeat for contrasts regression P-values
h2 <- hist(pval.pic, breaks = 20, plot = FALSE)
h2$counts <- h2$counts / sum(h2$counts)
## subdivide plotting area and adjust margins
par(mfrow = c(1, 2), mar = c(5.1, 4.1, 2.1, 1.1))
# plot first histogram of OLS P-values
plot(
  h1,
  ylim = c(0, 0.6),
  col = "gray",
  main = "",
  xlab = "P-values",
  ylab = "Relative frequency",
  cex.axis = 0.5,
  cex.lab = 0.7,
  las = 1
)
mtext(" (a)", line = 1, adj = 0, cex = 0.8)
## show nominal alpha level of 0.05
lines(c(0, 1), rep(0.05, 2), lwd = 1, lty = "dotted")
## plot second histogram of contrasts regression ## P-values
plot(
  h2,
  ylim = c(0, 0.6),
  col = "gray",
  main = "",
  xlab = "P-values",
  ylab = "Relative frequency",
  cex.axis = 0.5,
  cex.lab = 0.7,
  las = 1
)
mtext(" (b) ", line = 1, adj = 0, cex = 0.8)
## show nominal alpha level of 0.05
lines(c(0, 1), rep(0.05, 2), lwd = 1, lty = "dotted")

