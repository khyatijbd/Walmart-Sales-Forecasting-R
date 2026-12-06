options(stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args)) args[1] else "walmart.csv"
out <- if (length(args) > 1) args[2] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
emit <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)
d <- read.csv(input)
fields <- c("Store", "Date", "Weekly_Sales", "Holiday_Flag", "Temperature",
            "Fuel_Price", "CPI", "Unemployment")
stopifnot(identical(names(d), fields))
d$Date <- as.Date(d$Date, "%d-%m-%Y")
missing <- colSums(is.na(d))
stopifnot(!anyNA(d[c("Store", "Date", "Weekly_Sales")]),
          all(d$Weekly_Sales > 0), !anyDuplicated(d[c("Store", "Date")]))
d <- d[order(d$Store, d$Date), ]
stores <- split(d, d$Store)
dates <- sort(unique(d$Date))
stopifnot(length(stores) == 45, length(dates) == 143,
          all(as.numeric(diff(dates)) == 7),
          all(vapply(stores, function(x) identical(x$Date, dates), logical(1))))
stopifnot(!anyNA(d$Holiday_Flag), all(d$Holiday_Flag %in% 0:1))
# The supplied panel is complete. Median imputation is reserved for missing EDA predictors.
for (field in c("Temperature", "Fuel_Price", "CPI", "Unemployment")) {
  for (idx in split(seq_len(nrow(d)), d$Store)) {
    absent <- idx[is.na(d[[field]][idx])]
    if (length(absent)) {
      replacement <- median(d[[field]][idx], na.rm = TRUE)
      stopifnot(is.finite(replacement))
      d[[field]][absent] <- replacement
    }
  }
}
stores <- split(d, d$Store)
origin <- min(dates)
calendar <- function(date) {
  year <- as.integer(format(date, "%Y"))
  nov1 <- as.Date(sprintf("%04d-11-01", year))
  thanksgiving <- nov1 + (4L - as.POSIXlt(nov1)$wday) %% 7L + 21L
  christmas <- as.Date(sprintf("%04d-12-25", year))
  prior_friday <- christmas - ((as.POSIXlt(christmas)$wday - 5L - 1L) %% 7L + 1L)
  t <- as.numeric(date - origin) / 7
  data.frame(trend = t / 52, s1 = sin(2 * pi * t / 52.1775),
             c1 = cos(2 * pi * t / 52.1775), s2 = sin(4 * pi * t / 52.1775),
             c2 = cos(4 * pi * t / 52.1775),
             thanksgiving = 1L * (date == thanksgiving + 1L),
             pre_christmas = 1L * (date == prior_friday))
}
core <- "trend + s1 + c1 + s2 + c2 + thanksgiving + pre_christmas"
# Bartlett Newey-West covariance with a four-week lag.
hac <- function(fit, lag = 4L) {
  x <- model.matrix(fit)
  z <- x * residuals(fit)
  n <- nrow(z)
  meat <- crossprod(z)
  for (k in seq_len(lag)) {
    gamma <- crossprod(z[(k + 1L):n, , drop = FALSE], z[1:(n - k), , drop = FALSE])
    meat <- meat + (1 - k / (lag + 1)) * (gamma + t(gamma))
  }
  bread <- solve(crossprod(x))
  (n / (n - ncol(x))) * bread %*% meat %*% bread
}
ranking <- do.call(rbind, lapply(stores, function(x) {
  y <- x$Weekly_Sales
  data.frame(Store = x$Store[1], Weeks = length(y), Total = sum(y), Mean = mean(y),
             Median = median(y), SD = sd(y), CV = sd(y) / mean(y))
}))
ranking <- ranking[order(-ranking$Total), ]
ranking$Rank <- seq_len(nrow(ranking))
emit(ranking, "store_rankings")
top <- stores[[as.character(head(ranking$Store, 1))]]
bottom <- stores[[as.character(tail(ranking$Store, 1))]]
stopifnot(identical(top$Date, bottom$Date))
gap <- lm(I(top$Weekly_Sales - bottom$Weekly_Sales) ~ 1)
gap_se <- sqrt(hac(gap)[1, 1])
gap_t <- qt(.975, df.residual(gap))
emit(data.frame(Top = top$Store[1], Bottom = bottom$Store[1], Mean_gap = coef(gap),
                Lower_95 = coef(gap) - gap_t * gap_se, Upper_95 = coef(gap) + gap_t * gap_se,
                P_value = 2 * pt(-abs(coef(gap) / gap_se), df.residual(gap)),
                Ratio = mean(top$Weekly_Sales) / mean(bottom$Weekly_Sales)), "store_gap")

outliers <- do.call(rbind, lapply(stores, function(x) {
  q <- quantile(x$Weekly_Sales, c(.25, .75), names = FALSE)
  inner <- diff(q) * 1.5
  idx <- x$Weekly_Sales < q[1] - inner | x$Weekly_Sales > q[2] + inner
  x <- x[idx, c("Store", "Date", "Weekly_Sales", "Holiday_Flag")]
  x$Direction <- ifelse(x$Weekly_Sales > q[2] + inner, "High", "Low")
  x
}))
emit(outliers, "flagged_sales")
monthly <- aggregate(Weekly_Sales ~ Month, transform(d, Month = format(Date, "%m")), mean)
weekly <- aggregate(Weekly_Sales ~ Date, d, sum)
weekly$Holiday_Flag <- d$Holiday_Flag[match(weekly$Date, d$Date)]
emit(monthly, "monthly_seasonality")
event <- calendar(d$Date)
d$Event <- ifelse(event$thanksgiving == 1, "Thanksgiving", ifelse(event$pre_christmas == 1,
                 "Pre-Christmas", ifelse(d$Holiday_Flag == 1, "Other flagged holiday", "Other weeks")))
events <- aggregate(Weekly_Sales ~ Event, d, function(x) c(mean = mean(x), count = length(x)))
emit(data.frame(Event = events$Event, Mean = events$Weekly_Sales[, "mean"],
                N = events$Weekly_Sales[, "count"]), "calendar_events")

effects <- function(panel, inference = TRUE) do.call(rbind, lapply(panel, function(x) {
  x <- cbind(x, calendar(x$Date))
  x$Temp10 <- x$Temperature / 10
  x$CPI10 <- x$CPI / 10
  terms <- c("Unemployment", "Temp10", "CPI10")
  fit <- lm(as.formula(paste("log(Weekly_Sales) ~", core,
               "+ Holiday_Flag + Fuel_Price + Unemployment + Temp10 + CPI10")), x)
  b <- coef(fit)[terms]
  if (!inference) {
    return(data.frame(Store = x$Store[1], Feature = terms, Pct = 100 * expm1(b)))
  }
  se <- sqrt(diag(hac(fit)))[terms]
  crit <- qt(.975, df.residual(fit))
  data.frame(Store = x$Store[1], Feature = terms, Pct = 100 * expm1(b),
             Lower = 100 * expm1(b - crit * se), Upper = 100 * expm1(b + crit * se),
             P_value = 2 * pt(-abs(b / se), df.residual(fit)), row.names = NULL)
}))
assoc <- effects(stores)
assoc$Q_value <- ave(assoc$P_value, assoc$Feature, FUN = function(x) p.adjust(x, method = "BH"))
assoc <- assoc[order(assoc$Feature, assoc$Pct), ]
emit(assoc, "store_associations")
flagged <- paste(d$Store, d$Date) %in% paste(outliers$Store, outliers$Date)
trimmed <- split(d[!flagged, ], d$Store[!flagged])
# Refit the same specification after excluding flagged rows. Its coefficient signs
# serve as sensitivity evidence. Inference uses the full weekly panel above.
sensitivity <- effects(trimmed, inference = FALSE)[c("Store", "Feature", "Pct")]
names(sensitivity)[3] <- "Pct_excluding_flags"
sensitivity <- merge(assoc[c("Store", "Feature", "Pct", "Q_value")], sensitivity,
                     by = c("Store", "Feature"))
emit(sensitivity, "association_sensitivity")

forecast_models <- function(x, target) {
  y <- x$Weekly_Sales
  fit <- lm(as.formula(paste("log(Weekly_Sales) ~", core)), cbind(x, calendar(x$Date)))
  correction <- mean(exp(residuals(fit)))
  previous_year <- match(target - 364L, x$Date)
  stopifnot(!anyNA(previous_year))
  cbind(Recent_mean = rep(mean(tail(y, 4)), length(target)),
        Seasonal_naive = y[previous_year],
        Calendar_regression = exp(predict(fit, calendar(target))) * correction)
}
cutoffs <- c(91L, 107L, 119L, 131L)
models <- c("Recent_mean", "Seasonal_naive", "Calendar_regression")
backtest <- do.call(rbind, lapply(stores, function(x) {
  do.call(rbind, lapply(cutoffs, function(cut) {
    hold <- x[cut + seq_len(12), ]
    p <- forecast_models(x[seq_len(cut), ], hold$Date)
    do.call(rbind, lapply(models, function(model) {
      data.frame(Store = x$Store[1], Origin = x$Date[cut], Date = hold$Date,
                 Horizon = seq_len(12), Model = model, Actual = hold$Weekly_Sales,
                 Prediction = p[, model])
    }))
  }))
}))
backtest$Abs_error <- abs(backtest$Actual - backtest$Prediction)
backtest$Abs_pct_error <- backtest$Abs_error / backtest$Actual
emit(backtest, "rolling_backtest")
scores <- aggregate(cbind(Abs_error, Abs_pct_error) ~ Store + Model, backtest, mean)
names(scores)[3:4] <- c("MAE", "MAPE")
scores <- scores[order(scores$Store, scores$MAE, scores$Model), ]
best <- scores[!duplicated(scores$Store), ]
emit(scores, "validation_by_store")
overall <- do.call(rbind, lapply(split(backtest, backtest$Model), function(x) {
  data.frame(Model = x$Model[1], MAE = mean(x$Abs_error),
             WAPE = sum(x$Abs_error) / sum(x$Actual), MAPE = mean(x$Abs_pct_error))
}))
emit(overall, "validation_summary")
future <- max(dates) + 7L * seq_len(12)
projected <- do.call(rbind, lapply(stores, function(x) {
  id <- x$Store[1]
  selected <- best$Model[match(id, best$Store)]
  p <- forecast_models(x, future)[, selected]
  errors <- backtest$Abs_error[backtest$Store == id & backtest$Model == selected]
  width <- as.numeric(quantile(errors, .90, type = 1))
  data.frame(Store = id, Week = seq_along(future), Date = future, Model = selected,
             Forecast = round(p, 2), Lower = round(pmax(0, p - width), 2),
             Upper = round(p + width, 2))
}))
stopifnot(nrow(projected) == 540, all(is.finite(projected$Forecast)),
          all(projected$Lower <= projected$Forecast & projected$Upper >= projected$Forecast))
emit(projected, "forecasts_12_weeks")
emit(data.frame(Field = fields, Missing = unname(missing)), "missing_values")

plot_new <- function(name) png(file.path(out, paste0(name, ".png")),
                               width = 960, height = 450, res = 120, type = "cairo")
plot_new("historical_sales")
plot(weekly$Date, weekly$Weekly_Sales / 1e6, type = "l", col = "#126D83", lwd = 2,
     xlab = "Week ending", ylab = "Sales (USD millions)", main = "Network sales spike near year-end")
points(weekly$Date[weekly$Holiday_Flag == 1],
       weekly$Weekly_Sales[weekly$Holiday_Flag == 1] / 1e6, col = "#C45B31", pch = 19)
legend("topleft", "Flagged holiday", pch = 19, col = "#C45B31", bty = "n")
invisible(dev.off())
plot_new("store_performance")
series <- ranking[c(1:5, 41:45), ]
barplot(series$Mean / 1e6, names.arg = series$Store, col = rep(c("#126D83", "#C45B31"), each = 5),
        xlab = "Store", ylab = "Mean weekly sales (USD millions)", main = "Five highest and five lowest stores")
invisible(dev.off())
plot_new("forecast_network")
future_total <- aggregate(Forecast ~ Date, projected, sum)
last <- tail(weekly, 16)
plot(c(last$Date, future_total$Date), c(last$Weekly_Sales, future_total$Forecast) / 1e6,
     type = "n", xlab = "Week ending", ylab = "Sales (USD millions)",
     main = "Projected weekly network sales after October 2012")
lines(last$Date, last$Weekly_Sales / 1e6, lwd = 2, col = "#126D83")
lines(c(tail(last$Date, 1), future_total$Date),
      c(tail(last$Weekly_Sales, 1), future_total$Forecast) / 1e6,
      lwd = 2, lty = 2, col = "#C45B31")
legend("topleft", c("Actual", "Forecast"), lty = c(1, 2),
       col = c("#126D83", "#C45B31"), bty = "n")
invisible(dev.off())
cat("Completed R analysis:", nrow(d), "historical rows and", nrow(projected), "forecast rows\n")
