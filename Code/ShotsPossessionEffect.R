d = read.csv("ashford_matches_individual.csv")
d$home_away = factor(d$home_away, levels = c("Away", "Home"))

d$poss10 = (d$possession - mean(d$possession)) / 10

# ---------------------
# Exploratory check
# ---------------------

summary(d)
round(cor(d[, c("goals_scored", "shots_on_target", "possession",
                "opponent_rank")]), 2)
table(d$goals_scored)
tapply(d$goals_scored, d$home_away, mean)

# Collinearity
vif_shots = 1 / (1 - summary(lm(shots_on_target ~ poss10 + home_away +
                                  opponent_rank, data = d))$r.squared)
vif_poss = 1 / (1- summary(lm(poss10 ~ shots_on_target + home_away + 
                                opponent_rank, data = d))$r.squared)
c(VIF_shots = vif_shots, VIF_possession = vif_poss)

# ---------------------
# Model selection
# ---------------------

m0 = glm(goals_scored ~ home_away + opponent_rank,
         family = poisson, data = d)
m1 = update(m0, . ~ . + shots_on_target)
m2 = update(m0, . ~ . + poss10)
m3 = update(m1, . ~ . + poss10)

table = data.frame(
  model = c("Baseline", "+shots", "+possessions", "+shots and possession"),
  df = sapply(list(m0, m1, m2, m3), function(m) length(coef(m))),
  deviance = sapply(list(m0, m1, m2, m3), deviance),
  AIC = sapply(list(m0, m1, m2, m3), AIC),
  BIC = sapply(list(m0, m1, m2, m3), BIC)
)
table

anova(m0, m1, test = "Chisq")
anova(m0, m2, test = "Chisq")
anova(m0, m3, test = "Chisq")
anova(m1, m3, test = "Chisq")
anova(m2, m3, test = "Chisq")

int = glm(goals_scored ~ home_away * opponent_rank * 
            shots_on_target * poss10,
          data = d,
          family = "poisson")
intstep = step(int, direction = "backward")
summary(intstep)

finalTable = data.frame(
  model = c("+shots and possession", "+interactions (backwards elimination)"),
  df = sapply(list(m3, intstep), function(m) length(coef(m))),
  deviance = sapply(list(m3, intstep), deviance),
  AIC = sapply(list(m3, intstep), AIC),
  BIC = sapply(list(m3, intstep), BIC)
)
finalTable

# Overdispersion
disp = function(m) sum(residuals(m, "pearson")^2) / df.residual(m)
sapply(list(baseline = m0, shots = m1, possession = m2, both = m3), disp)

# Negative binomial for full model
nb = glm.nb(goals_scored ~ home_away + opponent_rank +
              shots_on_target + poss10, data = d)

lr = 2 * (as.numeric(logLik(nb)) - as.numeric(logLik(m3))) 
c(LR = lr, p = 0.5 * pchisq(lr, 1, lower.tail = FALSE))
c(AIC_poisson = AIC(m3), AIC_nb = AIC(nb))

# quasi-poisson for dispersion
quasifinal = glm(goals_scored ~ home_away + opponent_rank +
                  shots_on_target + poss10,
                data = d,
                family = "quasipoisson")
summary(quasifinal)

final = glm(goals_scored ~ home_away + opponent_rank +
              shots_on_target + poss10,
            data = d,
            family = "poisson") # Final model
summary(final)

# ---------------------
# Diagnostics
# ---------------------

pdf("diagnostics.pdf", width = 9, height = 5)
par(mfrow = c(1,3))
plot(fitted(final), residuals(final, "deviance"),
     xlab = "Fitted mean", ylab = "Residual deviance",
     main = "Residuals vs Fitted"); abline(h= 0, lty = 2)
qqnorm(residuals(final, "deviance"), main = "Normal Q-Q (deviance)")
qqline(residuals(final, "deviance"))
plot(cooks.distance(final), type = "h", ylab = "Cook's Distance",
      main = "Influence"); abline(h = 4 / nrow(d), lty = 2)
dev.off()

# Influence
cd = cooks.distance(final)
d[cd > 4 / nrow(d), ]

# Sensitivity
big = which.max(d$goals_scored)
final_drop = update(final, data = d[-big, ])
cbind(full = coef(final), without_max = coef(final_drop))

# ---------------------
# Results
# ---------------------

ci = suppressMessages(confint(final))
rr = exp(cbind(RR = coef(final), ci))
round(rr, 3)

quasiCI = suppressMessages(confint(quasifinal))
quasiRR = exp(cbind(RR = coef(quasifinal), quasiCI))
round(quasiRR, 3)

dropCI = suppressMessages(confint(final_drop))
RR = exp(cbind(RR = coef(final_drop), ci))
round(RR, 3)



