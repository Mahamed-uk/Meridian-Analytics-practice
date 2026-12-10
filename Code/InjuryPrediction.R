df = read.csv("league_players.csv")
df$position = relevel(factor(df$position), ref = "GK")

ageMean = mean(df$age)
df$agec = (df$age - ageMean) / 5
df$tl = df$training_load - 3
df$min1k = (df$minutes_played - mean(df$minutes_played)) / 1000
df$bmic = df$bmi - mean(df$bmi)

#------------------------
# Explanatory analysis
#------------------------

str(df); summary(df)
mean(df$injured); sum(df$injured)
aggregate(injured ~ prev_injuries, df, function(x) c(rate = mean(x), n = length(x)))
aggregate(injured ~ training_load, df, function(x) c(rate = mean(x), n = length(x)))
aggregate(injured ~ position,      df, function(x) c(rate = mean(x), n = length(x)))
df$ageg = cut(df$age, c(16, 21, 25, 29, 40), labels = c("17-21", "22-25", "26-29", "30-36"))
aggregate(injured ~ ageg,          df, function(x) c(rate = mean(x), n = length(x)))
round(cor(df[, c("age", "minutes_played", "training_load", "prev_injuries", "bmi")]), 2)
table(df$age >= 30, df$training_load)

# Figure 1
ratePlot = function(var, xlab, ylab = "") {
  t = aggregate(injured ~ get(var), df, function(x) c(m = mean(x), n = length(x)))
  m = t$injured[, "m"]; n = t$injured[, "n"]
  se = sqrt(m * (1 - m) / n)
  plot(seq_along(m), m, type = "b", pch = 16, xaxt = "n", xlab = xlab, ylab = ylab,
       ylim = c(0, max(m + 1.96 * se, 0.6)), bty = "l")
  axis(1, at = seq_along(m), labels = t[[1]])
  arrows(seq_along(m), m - 1.96 * se, seq_along(m), m + 1.96 * se,
         angle = 90, code = 3, length = 0.03)
}

pdf("fig_eda.pdf", width = 7.2, height = 2.4)
par(mfrow = c(1, 3), mar = c(4, 4, 1, 1), cex = 0.8)
ratePlot("prev_injuries", "Previous Injuries", "Proportion Injured")
ratePlot("training_load", "Training load")
ratePlot("ageg", "Age group")
dev.off()

# --------------------------------
# Model selection
# --------------------------------

m1 = glm(injured ~ agec + tl + prev_injuries + bmic + min1k + position, 
         family = binomial, data = df)
m2 = update(m1, . ~ . + agec:tl)
m3 = glm(injured ~ agec + tl + prev_injuries + agec:tl, 
         family = binomial, data = df)
m4 = glm(injured ~ agec + tl + prev_injuries,
         family = binomial, data = df)

AIC(m1, m2, m3, m4)
anova(m1, m2, test = "Chisq")
anova(m3, m2, test = "Chisq")
anova(m4, m3, test = "Chisq")

summary(m2)
drop1(m2, test = "Chisq")

# --------------------------------
# Final Model results
# --------------------------------

summary(m3)
orTab = cbind(OR = exp(coef(m3)), exp(confint.default(m3)))
round(orTab, 2)

b = coef(m3); V = vcov(m3)
for (age in c(20, 25, 30, 35)) {
  a = (age - ageMean) / 5
  est = b["tl"] + a * b["agec:tl"]
  se = sqrt(V["tl", "tl"] + a^2 * V["agec:tl", "agec:tl"] + 
              2 * a * V["tl", "agec:tl"])
  cat(sprintf("Age %d: OR %.2f (%.2f-%.2f)\n", age,
              exp(est), exp(est - 1.96 * se), exp(est + 1.96 * se)))
}

nd = expand.grid(age = c(22, 32), training_load = c(2,5))
nd$agec = (nd$age - ageMean) / 5; nd$tl = nd$training_load - 3; nd$prev_injuries = 1
nd$p = predict(m3, nd, type = "response"); nd

pdf("fig_inter.pdf", width = 4.2, height = 3)
par(mar = c(4, 4, 1, 1), cex = 0.8)
loads = 1:5; cols = c("blue", "darkgreen", "orange", "red")
plot(NA, xlim = c(1, 5), ylim = c(0, 1), xlab = "Training load",
     ylab = "Predicted P(injured)", bty = "l")
for (i in seq_along(c(20, 25, 30, 35))) {
  age = c(20, 25, 30, 35)[i]
  nd2 = data.frame(agec = (age - ageMean) / 5, tl = loads - 3,
                   prev_injuries = mean(df$prev_injuries))
  pr = predict(m3, nd2, type = "link", se.fit = TRUE)
  f = plogis
  polygon(c(loads, rev(loads)),
          c(f(pr$fit - 1.96 * pr$se.fit), rev(f(pr$fit + 1.96 * pr$se.fit))),
          col = adjustcolor(cols[i], 0.12), border = NA)
  lines(loads, f(pr$fit), col = cols[i], type = "b", pch = 16, cex = 0.6)
}
legend("topleft", paste("Age", c(20, 25, 30, 35)), col = cols, lty = 1, pch = 16, bty = "n")
dev.off()

# --------------------------------
# Goodness of fit
# --------------------------------

p = fitted(m3); y = df$injured

# Deviance, AUC
c(nullDev = m3$null.deviance, resDev = deviance(m3))
anova(m3, test = "Chisq")
r = rank(p); n1 = sum(y); n0 = length(y) - n1
auc = (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0); auc

# Influence
h = hatvalues(m3); cd = cooks.distance(m3)
c(maxCook = max(cd), maxLeverage = max(h))

# Deciles of predicted risk

df$bin = cut(rank(p, ties.method = "first"), 10, labels = FALSE)
g = aggregate(cbind(pm = p, om = y) ~ bin, df, mean)
g$n = as.vector(table(df$bin))
g$pearson_z = sapply(split(residuals(m3, "pearson"), df$bin), mean) * sqrt(g$n)

# Diagnostics

pdf("fig_diag.pdf", width = 7.2, height = 2.5)
par(mfrow = c(1, 3), mar = c(4, 4, 1, 1), cex = 0.8)
se_b = sqrt(g$pm * (1 - g$pm) / g$n)
plot(g$pm, g$om, pch = 16, xlim = c(0, 0.65), ylim = c(0, 0.65), bty = "l",
     xlab = "Mean predicted", ylab = "Observed proportion", main = "Calibration")
arrows(g$pm, g$om - 1.96 * se_b, g$pm, g$om + 1.96 * se_b, angle = 90, code = 3, length = 0.03)
abline(0, 1, lty = 2)
plot(g$pm, g$pearson_z, pch = 16, bty = "l", ylim = c(-3, 3),
     xlab = "Mean predicted", ylab = "Binned Pearson resid.  (z)", main = "Binned residuals")
abline(h = c(-1.96, 0, 1.96), lty = c(3, 1, 3))
plot(cd, type = "h", bty = "l", xlab = "Observation", ylab = "Cook's distance", main = "influence")
dev.off()
