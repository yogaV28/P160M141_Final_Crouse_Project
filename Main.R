pkgs <- c("forecast","tseries","ggplot2","lmtest","moments","zoo",
          "gridExtra","dplyr","reshape2","readxl","grid")
for (p in pkgs) if (!require(p, character.only=TRUE)) { install.packages(p); library(p, character.only=TRUE) }
dir.create("output", showWarnings=FALSE); set.seed(1)
theme_set(theme_minimal(base_size=12))

show_plot <- function(p, file, w=10, h=5) {
  if (inherits(p, "ggplot")) print(p) else { grid.newpage(); grid.draw(p) }
  ggsave(file.path("output", file), p, width=w, height=h, dpi=300)
}
rmse <- function(a, f) sqrt(mean((as.numeric(a) - as.numeric(f))^2))
mae  <- function(a, f) mean(abs(as.numeric(a) - as.numeric(f)))
mape <- function(a, f) mean(abs((as.numeric(a) - as.numeric(f)) / as.numeric(a))) * 100

## ---------------- CONFIG ----------------
file      <- "time_series_60min_singleindex.csv"
y_col     <- "DE_load_actual_entsoe_transparency"
x_col     <- "DE_wind_generation_actual"
use_x     <- TRUE
s         <- 24
n_use     <- 24*7*10            # NULL = all data
break_t   <- NULL
test_h    <- 7*s                # 168 h
H_final   <- 3*s                # 72 h
n_orig    <- 6                  # rolling origins (Step 10)
lam_fixed <- NULL               # NULL = estimate in [0,1]; 1 = no transform
## ----------------------------------------

## ---------------- DATA PREPROCESSING ----------------
df <- if (grepl("\\.xlsx?$", file)) as.data.frame(read_excel(file)) else read.csv(file, check.names=FALSE)
df <- df[order(df$utc_timestamp), ]
ok <- which(!is.na(df[[y_col]])); df <- df[min(ok):max(ok), ]
if (!is.null(n_use) && nrow(df) > n_use) df <- tail(df, n_use)
cat("Rows:", nrow(df), " Missing y:", sum(is.na(df[[y_col]])),
    " Duplicated stamps:", sum(duplicated(df$utc_timestamp)), "\n")
y  <- na.interp(ts(df[[y_col]], start=c(1,1), frequency=s)); yn <- as.numeric(y); n <- length(y)
if (use_x) { x <- na.interp(ts(df[[x_col]], start=c(1,1), frequency=s)); xn <- as.numeric(x) }
print(tsoutliers(y))

d1 <- data.frame(t=1:n, y=yn, rm=rollmean(yn, s, fill=NA), sd=rollapply(yn, s, sd, fill=NA))
p1 <- ggplot(d1, aes(t, y)) + geom_line(colour="grey40") + geom_line(aes(y=rm), colour="red", na.rm=TRUE) +
  labs(title="Figure 1: Time series (red = 24h rolling mean)", x="Hour index", y=y_col)
show_plot(p1, "fig1_series.png", 10, 4)
if (use_x) {
  p1b_y <- ggplot(d1, aes(t, y)) + geom_line(colour="steelblue") + labs(title=y_col, x=NULL, y="y")
  p1b_x <- ggplot(data.frame(t=1:n, x=xn), aes(t, x)) + geom_line(colour="darkorange") +
    labs(title=paste("External variable:", x_col), x="Hour index", y="x")
  show_plot(arrangeGrob(p1b_y, p1b_x, ncol=1), "fig1b_x.png", 10, 6)
}
show_plot(ggplot(d1, aes(t, sd)) + geom_line(colour="firebrick", na.rm=TRUE) +
            labs(title="Figure 1c: Rolling SD (24h)", x="Hour index", y="SD"), "fig1c_rollsd.png", 9, 4)
## ----------------------------------------

## ---------------- BASIC STATISTICS ----------------
stats <- data.frame(n=n, mean=mean(yn), median=median(yn), sd=sd(yn), min=min(yn), max=max(yn),
                    skewness=skewness(yn), kurtosis=kurtosis(yn), CV=sd(yn)/mean(yn))
print(stats); write.csv(stats, "output/table1_descriptive.csv", row.names=FALSE)

dy_ <- data.frame(y=yn)
p2a <- ggplot(dy_, aes(y)) + geom_histogram(aes(y=after_stat(density)), bins=30, fill="steelblue", colour="white") +
  geom_density(colour="red") + labs(title="Histogram and density", x="y")
p2b <- ggplot(dy_, aes(x=y, y="")) + geom_boxplot(fill="lightblue") + labs(title="Boxplot", y=NULL, x="y")
p2c <- ggAcf(yn,  lag.max=4*s) + ggtitle("ACF (lags in hours)")
p2d <- ggPacf(yn, lag.max=4*s) + ggtitle("PACF (lags in hours)")
show_plot(arrangeGrob(p2a, p2b, p2c, p2d, ncol=2), "fig2_distribution_acf.png", 12, 8)
print(jarque.bera.test(yn))

tst <- function(z, lab) {
  a <- suppressWarnings(adf.test(z)); k <- suppressWarnings(kpss.test(z))
  data.frame(Series=lab, Test=c("ADF","KPSS"), Statistic=round(c(a$statistic, k$statistic), 3),
             p_value=c(ifelse(a$p.value <= .01, "< 0.01", sprintf("%.3f", a$p.value)),
                       ifelse(k$p.value >= .10, "> 0.10", sprintf("%.3f", k$p.value))))
}
stat_tab <- rbind(tst(y, "level"), tst(diff(y), "1st diff"), tst(diff(y, lag=s), "seasonal diff"))
print(stat_tab); write.csv(stat_tab, "output/table2_stationarity.csv", row.names=FALSE)
cat("ndiffs:", ndiffs(y), " nsdiffs:", nsdiffs(y), "\n")

blk <- data.frame(b=ceiling(1:n/s), y=yn) %>% group_by(b) %>%
  summarise(m=mean(y), sdv=sd(y), .groups="drop") %>% filter(!is.na(sdv))
cat("Cor(daily mean, daily sd):", cor(blk$m, blk$sdv), "\n")
show_plot(ggplot(blk, aes(m, sdv)) + geom_point(alpha=.7) + geom_smooth(method="lm", se=FALSE, colour="red") +
            labs(title="Daily SD vs daily mean", x="Daily mean", y="Daily SD"), "fig2b_mean_vs_sd.png", 7, 5)
cat("Box-Cox lambda (unrestricted):", BoxCox.lambda(y), "\n")
## ----------------------------------------

## ---------------- SEASONALITY ----------------
show_plot(ggseasonplot(y) + labs(title="Seasonal plot (by day)"), "fig3a_seasonplot.png", 9, 5)
show_plot(ggsubseriesplot(y) + labs(title="Seasonal subseries (by hour)"), "fig3b_subseries.png", 9, 5)
show_plot(ggplot(data.frame(hour=factor(cycle(y)), y=yn), aes(hour, y)) +
            geom_boxplot(fill="lightblue", outlier.size=.5) + labs(title="Distribution by hour of day", x="Hour of day", y="y"),
          "fig3c_boxseason.png", 10, 5)
sp <- spec.pgram(diff(yn), taper=0.1, plot=FALSE)
show_plot(ggplot(data.frame(freq=sp$freq, spec=sp$spec), aes(freq, spec)) + geom_line() +
            geom_vline(xintercept=c(1/s, 1/(7*s)), linetype="dashed", colour="red") +
            labs(title="Periodogram (red = daily and weekly frequency)", x="Frequency (cycles/hour)", y="Spectrum"),
          "fig3d_periodogram.png", 9, 5)
cat("Dominant period (obs):", 1/sp$freq[which.max(sp$spec)], "\n")
print(anova(lm(residuals(lm(yn ~ I(1:n))) ~ factor(cycle(y)))))
comp <- stl(y, s.window="periodic")$time.series
Fs <- max(0, 1 - var(comp[,"remainder"]) / var(comp[,"seasonal"] + comp[,"remainder"]))
Ft <- max(0, 1 - var(comp[,"remainder"]) / var(comp[,"trend"] + comp[,"remainder"]))
seasonal <- Fs > 0.64
cat("Seasonal strength:", Fs, " Trend strength:", Ft, " Seasonal:", seasonal, "\n")
## ----------------------------------------

## ---------------- DECOMPOSITION ----------------
dec_add <- decompose(y, "additive"); dec_mul <- decompose(y, "multiplicative")
show_plot(autoplot(dec_add) + ggtitle("Additive decomposition"), "fig4a_add.png", 10, 7)
show_plot(autoplot(dec_mul) + ggtitle("Multiplicative decomposition"), "fig4b_mul.png", 10, 7)
show_plot(autoplot(stl(y, s.window="periodic")) + ggtitle("STL decomposition"), "fig4c_stl.png", 10, 7)
e_add <- na.omit(y - dec_add$trend - dec_add$seasonal); e_mul <- na.omit(y - dec_mul$trend * dec_mul$seasonal)
cmp <- data.frame(Type=c("Additive","Multiplicative"), Resid_RMSE=c(rmse(e_add, 0), rmse(e_mul, 0)),
                  LjungBox_p=c(Box.test(na.omit(dec_add$random), 2*s, "Ljung")$p.value,
                               Box.test(na.omit(dec_mul$random), 2*s, "Ljung")$p.value))
print(cmp); write.csv(cmp, "output/table3_decomp_compare.csv", row.names=FALSE)
write.csv(data.frame(season=1:s, additive=dec_add$figure, multiplicative=dec_mul$figure),
          "output/table3b_seasonal_indices.csv", row.names=FALSE)
## ----------------------------------------

## ---------------- EXTERNAL VARIABLE ----------------
if (use_x) {
  dd <- data.frame(y=yn, x=xn); fit_lm <- lm(y ~ x, data=dd); print(summary(fit_lm))
  print(dwtest(fit_lm)); print(bgtest(fit_lm, order=s))
  for (k in c(1, 6, 12, 24)) print(grangertest(y ~ x, order=k, data=dd))
  show_plot(ggCcf(xn, yn, lag.max=2*s) + ggtitle("CCF between x and y (lags in hours)"), "fig5a_ccf.png", 9, 5)
  show_plot(ggplot(dd, aes(x, y)) + geom_point(alpha=.4, size=.8) + geom_smooth(method="lm", colour="red") +
              labs(title="y vs external variable x", x=x_col, y=y_col), "fig5b_scatter.png", 7, 5)
  write.csv(as.data.frame(summary(fit_lm)$coefficients), "output/table4_regression.csv")
}
## ----------------------------------------

## ---------------- TRAIN / TEST ----------------
n_tr <- n - test_h; h <- test_h
train <- subset(y, end=n_tr); test <- as.numeric(subset(y, start=n_tr+1)); t_test <- (n_tr+1):n
if (use_x) { x_tr <- xn[1:n_tr]; x_te <- xn[t_test] }
ets_fc <- function(z, hh, lambda=NULL, biasadj=FALSE)
  forecast(ets(z, lambda=lambda, biasadj=biasadj), h=hh)
## ----------------------------------------

## ---------------- STANDARD METHODS ----------------
std <- list(
  Naive        = snaive(train, h=h),
  Drift        = rwf(train, h=h, drift=TRUE),
  Decomp_naive = stlf(train, h=h, method="naive"),
  Decomp_drift = stlf(train, h=h, method="rwdrift"),
  ETS          = ets_fc(train, h),
  ARIMA        = forecast(auto.arima(train), h=h))
if (use_x) std$ARIMAX <- forecast(auto.arima(train, xreg=x_tr), xreg=x_te, h=h)
res_tab <- do.call(rbind, lapply(names(std), function(nm) { f <- std[[nm]]$mean
data.frame(Method=nm, RMSE=rmse(test, f), MAE=mae(test, f), MAPE=mape(test, f)) }))
res_tab <- res_tab[order(res_tab$RMSE), ]; print(res_tab)
write.csv(res_tab, "output/table6_standard_rmse.csv", row.names=FALSE)

d6 <- melt(data.frame(t=t_test, Actual=test,
                      sapply(c("Naive","Drift","Decomp_drift","ETS","ARIMA"), function(nm) as.numeric(std[[nm]]$mean))), id.vars="t")
hh_ <- (n_tr-3*s):n_tr
show_plot(ggplot() + geom_line(data=data.frame(t=hh_, v=yn[hh_]), aes(t, v), colour="grey50") +
            geom_line(data=d6, aes(t, value, colour=variable)) +
            labs(title="Figure 6: Standard-method forecasts vs test data", x="Hour index", y=y_col, colour=""),
          "fig6_forecasts.png", 11, 5)
## ----------------------------------------

## ---------------- PROPOSED METHOD ----------------
safe_lambda <- function(z) if (!is.null(lam_fixed)) lam_fixed else BoxCox.lambda(z, lower=0, upper=1)

mk_dummy <- function(len, hh, bt) {
  if (is.null(bt) || bt >= len || bt < 2) return(NULL)
  list(tr=matrix(as.numeric(seq_len(len) >= bt), ncol=1), fc=matrix(1, nrow=hh, ncol=1))
}

dhr_fc <- function(yy, hh, lam, d=NULL, periods=s, K=6) {
  mm <- msts(as.numeric(yy), seasonal.periods=periods)
  xr <- cbind(fourier(mm, K=K), d$tr); xf <- cbind(fourier(mm, K=K, h=hh), d$fc)
  fit <- do.call(auto.arima, list(ts(as.numeric(yy), frequency=s), lambda=lam, biasadj=TRUE,
                                  xreg=xr, seasonal=FALSE, allowdrift=FALSE))
  as.numeric(forecast(fit, h=hh, xreg=xf)$mean)
}

base_models <- function(yy, hh, lam, bt) {
  d  <- mk_dummy(length(yy), hh, bt)
  fe <- ets(BoxCox(yy, lam), model="ANA")                       # no trend
  list(
    ETS      = as.numeric(forecast(ets(yy, model="ZNZ", lambda=lam, biasadj=TRUE), h=hh)$mean),
    STL      = as.numeric(stlf(yy, h=hh, etsmodel="ANN", lambda=lam, biasadj=TRUE)$mean),
    DHR_day  = dhr_fc(yy, hh, lam, d, periods=s, K=6),
    DHR_week = dhr_fc(yy, hh, lam, d, periods=c(s, 7*s), K=c(6, 4)),
    HYBRID   = as.numeric(InvBoxCox(as.numeric(forecast(fe, h=hh)$mean) +
                                      as.numeric(forecast(auto.arima(residuals(fe), allowdrift=FALSE), h=hh)$mean), lam)))
}
my_forecast <- function(yy, hh, bt=NULL) {
  N  <- length(yy); hv <- min(7*s, floor(N/4))                  # 1-week validation block
  y1 <- subset(yy, end=N-hv); y2 <- as.numeric(subset(yy, start=N-hv+1))
  rg <- diff(range(yy)); clip <- function(f) pmin(pmax(f, min(yy) - .5*rg), max(yy) + .5*rg)
  bt1 <- if (!is.null(bt) && bt < N-hv) bt else NULL
  r  <- sapply(lapply(base_models(y1, hv, safe_lambda(y1), bt1), clip), function(f) rmse(y2, f))
  w  <- ifelse(r <= 1.5*min(r), 1/r^2, 0); w <- w/sum(w)        # drop clearly worse parts
  lam <- safe_lambda(yy)
  fc <- lapply(base_models(yy, hh, lam, bt), clip)
  list(mean=Reduce(`+`, Map(`*`, fc[names(w)], w)), weights=w, parts=fc, lambda=lam, val_rmse=r)
}

mine <- my_forecast(train, h, break_t)
cat("Lambda:", mine$lambda, "\n"); print(round(mine$val_rmse)); print(round(mine$weights, 3))
print(round(sapply(mine$parts, function(f) rmse(test, f))))     # test RMSE per component
rmse_mine <- rmse(test, mine$mean)

ablation <- data.frame(
  Variant=c("ETS only (no trend)", "DHR daily only", "DHR daily+weekly only", "Full weighted combination"),
  RMSE=c(sapply(mine$parts[c("ETS","DHR_day","DHR_week")], function(f) rmse(test, f)), rmse_mine))
print(ablation); write.csv(ablation, "output/table7b_ablation.csv", row.names=FALSE)
p8a <- ggplot(ablation, aes(reorder(Variant, RMSE), RMSE)) + geom_col(fill="steelblue") +
  coord_flip() + labs(title="Ablation: test RMSE", x=NULL)
p8b <- ggplot(data.frame(Model=names(mine$weights), w=as.numeric(mine$weights)), aes(Model, w)) +
  geom_col(fill="darkorange") + labs(title="Combination weights", y="Weight", x=NULL)
show_plot(arrangeGrob(p8a, p8b, ncol=2), "fig7a_ablation_weights.png", 12, 4)
## ----------------------------------------

## ---------------- ACCURACY COMPARISON ----------------
acc <- function(f) data.frame(RMSE=rmse(test, f), MAE=mae(test, f), MAPE=mape(test, f))
best_nm <- res_tab$Method[1]; best_std <- res_tab$RMSE[1]
res_all <- rbind(res_tab, cbind(Method="PROPOSED", acc(mine$mean)))
res_all$Improvement_pct <- 100 * (best_std - res_all$RMSE) / best_std
res_all <- res_all[order(res_all$RMSE), ]
print(res_all); write.csv(res_all, "output/table7_all_methods.csv", row.names=FALSE)
best_fc <- as.numeric(std[[best_nm]]$mean)
print(dm.test(test - mine$mean, test - best_fc, h=1, power=2))

p9a <- ggplot(res_all, aes(reorder(Method, -RMSE), RMSE, fill=Method == "PROPOSED")) +
  geom_col(show.legend=FALSE) + coord_flip() +
  scale_fill_manual(values=c("TRUE"="firebrick", "FALSE"="grey60")) + labs(title="Figure 7a: Test RMSE by method", x=NULL)
p9 <- ggplot(melt(data.frame(t=t_test, Actual=test, Proposed=mine$mean, Best_standard=best_fc), id.vars="t"),
             aes(t, value, colour=variable)) + geom_line() +
  labs(title=paste0("Figure 7: Proposed vs best standard (", best_nm, ")"), x="Hour index", y=y_col, colour="")
show_plot(arrangeGrob(p9a, p9, ncol=2), "fig7_comparison.png", 14, 5)
## ----------------------------------------

## ---------------- RMSE vs HORIZON ----------------
Hmax <- test_h
std_fc <- function(nm, z, hh) as.numeric(switch(nm,
                                                Naive = snaive(z, h=hh)$mean,  Drift = rwf(z, h=hh, drift=TRUE)$mean,
                                                Decomp_naive = stlf(z, h=hh, method="naive")$mean,
                                                Decomp_drift = stlf(z, h=hh, method="rwdrift")$mean,
                                                ETS = ets_fc(z, hh)$mean,
                                                ARIMA = , ARIMAX = forecast(auto.arima(z), h=hh)$mean))
stp <- max(1, floor(test_h / n_orig))
origins <- seq(n_tr - (n_orig-1)*stp, n_tr, by=stp)
origins <- origins[origins > 6*7*s & origins + Hmax <= n]       # >= 6 weeks for weekly terms
fns <- list(Proposed       = function(z) my_forecast(z, Hmax, break_t)$mean,
            Best_standard  = function(z) std_fc(best_nm, z, Hmax),
            Seasonal_naive = function(z) std_fc("Naive", z, Hmax))
E <- lapply(fns, function(f) t(sapply(origins, function(o) yn[(o+1):(o+Hmax)] - f(subset(y, end=o)))))
E_mine <- E$Proposed
hr <- data.frame(h=1:Hmax, sapply(E, function(m) sqrt(colMeans(m^2, na.rm=TRUE))))
print(head(hr, 30)); write.csv(hr, "output/table_rmse_by_horizon.csv", row.names=FALSE)
show_plot(ggplot(melt(hr, id.vars="h"), aes(h, value, colour=variable)) + geom_line(linewidth=.9) +
            geom_vline(xintercept=seq(s, Hmax, by=s), linetype="dotted", colour="grey60") +
            labs(title="Figure 8: RMSE by forecast horizon", x="Horizon h (hours)", y="RMSE", colour=""),
          "fig8_rmse_horizon.png", 9, 5)
## ----------------------------------------

## ---------------- FINAL FORECAST ----------------
final <- my_forecast(y, H_final, break_t)
q <- function(p) apply(E_mine[, 1:H_final, drop=FALSE], 2, quantile, p, na.rm=TRUE)
fc_tab <- data.frame(step=1:H_final, forecast=final$mean,
                     lo80=final$mean + q(.10),  hi80=final$mean + q(.90),
                     lo95=final$mean + q(.025), hi95=final$mean + q(.975))
write.csv(fc_tab, "output/table8_final_forecast.csv", row.names=FALSE)
hi <- (n - 7*s + 1):n; d_fc <- data.frame(t=n + fc_tab$step, fc_tab[, -1])
show_plot(ggplot(d_fc, aes(t)) +
            geom_line(data=data.frame(t=hi, y=yn[hi]), aes(t, y), colour="grey30") +
            geom_ribbon(aes(ymin=lo95, ymax=hi95), fill="blue", alpha=.15) +
            geom_ribbon(aes(ymin=lo80, ymax=hi80), fill="blue", alpha=.30) +
            geom_line(aes(y=forecast), colour="blue", linewidth=1) +
            labs(title="Figure 9: Final forecast (80% / 95% empirical intervals)", x="Hour index", y=y_col),
          "fig9_final_forecast.png", 11, 5)
## ----------------------------------------

## ---------------- SUMMARY ----------------
cat(sprintf("\nn = %d | seasonal = %s | period = %d | lambda = %.2f\nBest standard: %s (RMSE %.2f)\nProposed RMSE %.2f | improvement %.1f%%\nProposed RMSE by horizon: h=1 %.2f, h=24 %.2f, h=%d %.2f\n",
            n, seasonal, s, final$lambda, best_nm, best_std, rmse_mine, 100*(best_std - rmse_mine)/best_std,
            hr$Proposed[1], hr$Proposed[24], Hmax, hr$Proposed[Hmax]))
print(round(final$weights, 3))
## ----------------------------------------