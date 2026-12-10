players = read.csv("league_players.csv")

players$position = relevel(factor(players$position), ref = "DEF")
str(players)
summary(players)
stopifnot(!anyNA(players))

table(players$minutes_played == 3960)

# ---------------------------
# Exploring data
# ---------------------------

pdf("fig_hist.pdf", width = 4.5, height = 5)
hist(players$minutes_played, breaks = 25, col = "grey80", border = "white",
     main = "", xlab = "Minutes Played")
abline(v = 3960, lty = 2)
dev.off()

pdf("fig_box_position.pdf", width = 4.5, height = 5)
boxplot(minutes_played ~ position, data = players, col = "grey85",
        xlab = "Position", ylab = "Minutes Played")

aggregate(minutes_played ~ position, players, 
          function(x) c(n = length(x), mean = mean(x), sd = sd(x),
                        median = median(x)))
dev.off()

pdf("fig_load.pdf", width = 4.5, height = 5)
plot(jitter(players$training_load, 0.4), players$minutes_played,
     pch = 16, col = rgb(0, 0, 0, 0.25), cex = 0.6,
     xlab = "Training load (1-5)", ylab = "Minutes Played")
means = tapply(players$minutes_played, players$training_load, mean)
lines(as.numeric(names(means)), means, type = "b", pch = 19, col = "red", lwd = 2)
dev.off()

round(cor(players[, c("minutes_played", "age", "training_load",
                      "prev_injuries", "bmi", "injured")]), 3)
table(players$position, players$training_load)

# ---------------------------
# Model selection
# ---------------------------

m = lm(minutes_played ~ position + age + training_load +
         prev_injuries + bmi + injured, data = players)
summary(m)
vif(m)

mAIC = step(m, direction = "backward", trace = 0)
mBIC = step(m, direction = "backward", trace = 0, k = log(nrow(players)))
formula(mAIC); formula(mBIC)

mRed = lm(minutes_played ~ position + training_load, data = players)
anova(mRed, m)
AIC(m, mRed); BIC(m, mRed)

anova(mRed, update(mRed, . ~ . + I(age^2) + age))
anova(mRed, update(mRed, . ~ . + factor(training_load)))
anova(mRed, update(mRed, . ~ . + position:training_load))
anova(mRed, update(mRed, . ~ . + team, data = players))

anova(lm(resid(mRed) ~ team, data = players))

# ---------------------------
# Goodness of fit
# ---------------------------

n = nrow(players); p = length(coef(mRed))
rExt = rstudent(mRed)
rInt = rstandard(mRed)
h = hatvalues(mRed)
cd = cooks.distance(mRed)
pr = resid(mRed) + coef(mRed)["training_load"] * players$training_load

# 3.1 Overall fit

summary(mRed)$r.squared; summary(mRed)$adj.r.squared; sigma(mRed)
press = sum((resid(mRed) / (1 - h))^2)
c(sigmaHat = sigma(mRed), RMSE_LOO = sqrt(press / n))
fv = fitted(mRed)

# 3.2 Normality of errors

shapiro.test(rExt)
c(skewness        = mean(rExt^3) / mean(rExt^2)^1.5,
  excess_kurtosis = mean(rExt^4) / mean(rExt^2)^2 - 3)

# 3.3 leverage and influence

levCut = 2 * p / n
sum(h > levCut)
table(players$position[h > levCut])
sum(abs(rExt) > 3); sum(abs(rExt) > 2)
n * 2 * pt(-2, n - p - 1)
c(max_cook = max(cd), n_cook_4n = sum(cd > 4 / n), n_cook_05 = sum(cd > 0.5))
dffits_cut = 2 * sqrt(p / n)
c(max_dffits = max(abs(dffits(mRed))), cut = dffits_cut,
  n_flagged = sum(abs(dffits(mRed)) > dffits_cut))
apply(abs(dfbetas(mRed)), 2, max)

# Refit without the most influential points
top = order(cd, decreasing = TRUE)[1:5]
round(rbind(all = coef(mRed),
            drop_top5 = coef(lm(formula(mRed), data = players[-top, ]))), 1)

# 3.4 Collinearity

vif(mRed)
round(cor(model.matrix(mRed)[, -1]), 2)

# 3.5 Predictive check
y = players$minutes_played

folds = sample(rep(1:10, length.out = n))
cvRMSE = function(f) {
  sqrt(mean(sapply(1:10, function(k) {
    fit = lm(f, data = players[folds == k, ])
    mean((y[folds == k] - predict(fit, players[folds == k, ]))^2)
  })))
}

round(c(null     = cvRMSE(minutes_played ~ 1),
        position = cvRMSE(minutes_played ~ position),
        final    = cvRMSE(minutes_played ~ position + training_load),
        full     = cvRMSE(formula(m))), 1)

# 3.6 Transformation needed (Box-Cox profile log-likelihood)

bc_ll = function(lam) {
  zz = if (abs(lam) < 1e-8) log(y) else (y^lam - 1) / lam
  fit = lm(zz ~ position + training_load, data = players)
  -n / 2 * log(sum(resid(fit)^2) / n) + (lam - 1) * sum(log(y))
}
lams = seq(-0.5, 2, by = 0.05)
ll = sapply(lams, bc_ll)
lams[which.max(ll)]
range(lams[ll > max(ll) - qchisq(0.95, 1) / 2])
plot(lams, ll, type = "l", xlab = expression(lambda), ylab = "Profile log-likelihood")
abline(h = max(ll) - qchisq(0.95, 1) / 2, lty = 2)

# 3.7 Sesnsitivity to the cap at 3960 minutes

capped = y >= 3960
sum(capped)

mNocap = lm(formula(mRed), data = players[!capped, ]) # Drop capped players

Xm = model.matrix(mRed) # Tobit model
nll = function(th) {
  mu = drop(Xm %*% th[1:p]); s = exp(th[p + 1])
  -(sum(dnorm(y[!capped], mu[!capped], s, log = TRUE)) + 
      sum(pnorm(3960, mu[capped], s, lower.tail = FALSE, log.p = TRUE)))
}
nm = optim(c(coef(mRed), log(sigma(mRed))), nll, method = "Nelder-Mead",
           control = list(maxit = 20000, reltol = 1e-14), hessian = TRUE)
tob = optim(nm$par, nll, method = "BFGS",
            control = list(maxit = 1000, reltol = 1e-14), hessian = TRUE)
c(nm = nm$value, bfgs = tob$value)
tobSE = sqrt(diag(solve(tob$hessian)))[1:p]
round(cbind(OLS = coef(mRed), dropCapped = coef(mNocap),
            Tobit = tob$par[1:p], TobitSE = tobSE), 1)

# 3.8  Figure

pdf("fig_diag.pdf", width = 7.2, height = 5)
par(mfrow = c(2, 3), mar = c(4, 4, 2, 1), cex = 0.7)
plot(fv, rInt, pch = 16, cex = 0.5, col = rgb(0, 0, 0, 0.3),
     xlab = "Fitted values", ylab = "Standardised values",
     main = "(a) Residuals vs Fitted")
abline(h = 0, lty = 2); lines(lowess(fv, rInt), col = "red")
qqnorm(rInt, pch = 16, cex = 0.5, col = rgb(0, 0, 0, 0.3), main = "(b) Normal Q-Q")
qqline(rInt)
plot(fv, sqrt(abs(rInt)), pch = 16, cex = 0.5, col = rgb(0, 0, 0, 0.3),
     xlab = "Fitted values", ylab = "sqrt|std. Residual|", main = "(c) Scale location")
lines(lowess(fv, sqrt(abs(rInt))), col = "red")
plot(h, rExt, pch = 16, cex = 0.5, col = rgb(0, 0, 0, 0.3),
     xlab = "Leverage", ylab = "Studentised Residuals", main = "(d) Leverage vs Residual")
abline(v = levCut, lty = 2, col = "blue"); abline(h = c(-3, 3), lty = 3, col = "red")
plot(cd, type = "h", xlab = "Observation", ylab = "Cook's Distance", 
     main = "(e) Cook's Distance")
abline(h = 4 / n, lty = 2, col = "blue")
plot(jitter(players$training_load, 0.4), pr, pch = 16, cex = 0.5,
     col = rgb(0, 0, 0, 0.3), xlab = "Training Load", ylab = "Partial Residual",
     main = "(f) Partial Residual: load")
abline(0, coef(mRed)["training_load"], col = "blue")
lines(as.numeric(names(tapply(pr, players$training_load, mean))),
      tapply(pr, players$training_load, mean), type = "b", col = "red", pch = 19)
dev.off()


# --------------------------
# Results
# --------------------------

cbind(Estimate = coef(mRed), confint(mRed))

newd = expand.grid(position = levels(players$position), training_load = c(2, 4))
cbind(newd, predict(mRed, newd, interval = "confidence"))








