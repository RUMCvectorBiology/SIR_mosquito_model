library(deSolve)
library(R0)
library(ggplot2)
library(rstudioapi)

sir_model <- function(time, state, parameters) {
  with(as.list(c(state, parameters)), {
    N <- S + I + R
    Nm <- Sm + Im
    dSm <- mu*Nm - as*bm*Sm*(I/N) - mu*Sm
    dIm <- as*bm*Sm*(I/N) - mu*Im
    # dSm <- mu*(Sm + Im) - as*bm*Sm*(I/N) - mu*Sm
    # dIm <- as*bm*Sm*(I/N) - mu*Im
    dS  <- -ai*bh*Im*(S/N) + Xi*R
    dI  <-  ai*bh*Im*(S/N) - sigma*I
    dR  <-  sigma*I - Xi*R
    list(c(dSm, dIm, dS, dI, dR))
  })
}

# ---- automatic "early exponential" window chooser (before peak) ----
# Strategy:
# 1) Work within first max_days (default 100)
# 2) Find the peak day in that range
# 3) Restrict candidate windows to end on/before (peak_day - buffer)
# 4) Among candidate windows of length >= min_len, pick the one whose log(inc+eps)
#    has best linear fit (highest R^2). This approximates "most exponential" growth.
choose_early_exp_window <- function(incidence,
                                    max_days = 100,
                                    min_len = 10,
                                    max_len = 30,
                                    peak_buffer = 1,
                                    min_pos = 5,
                                    eps = 1e-8) {
  inc <- pmax(0, incidence)
  Tn <- min(length(inc), max_days)
  inc <- inc[1:Tn]
  
  if (sum(inc > 0) < min_pos) return(NULL)
  
  peak_idx <- which.max(inc)
  last_end <- peak_idx - peak_buffer
  if (last_end < min_len) return(NULL)
  
  # start searching from first positive to avoid long stretches of exact zeros
  first_pos <- which(inc > 0)[1]
  
  best <- list(r2 = -Inf, start = NA_integer_, end = NA_integer_)
  
  # evaluate candidate windows [s, e], with e <= last_end
  for (e in seq.int(from = min(last_end, Tn), to = max(first_pos + min_len - 1, min(last_end, Tn)), by = -1)) {
    # limit max window length
    s_min <- max(first_pos, e - max_len + 1)
    s_max <- e - min_len + 1
    if (s_max < s_min) next
    
    for (s in s_min:s_max) {
      y <- inc[s:e]
      if (sum(y > 0) < min_pos) next
      
      # log-linear fit for exponential growth check
      t <- seq_len(length(y))
      fit <- lm(log(y + eps) ~ t)
      r2 <- summary(fit)$r.squared
      
      if (is.finite(r2) && r2 > best$r2) {
        best <- list(r2 = r2, start = s, end = e)
      }
    }
  }
  
  if (!is.finite(best$r2) || best$r2 < 0) return(NULL)
  best
}
# -------------------------------------------------------------------

initial <- c(Sm = 1000000, Im = 10, S = 100000, I = 1, R = 0)
times <- seq(0, 530, by = 1)

ai_values <- seq(0.2, 0.5, by = 0.01)

mean_si <- 80
std_si  <- 20
GT <- generation.time("gamma", c(mean_si, std_si))

# controls for the auto window selection
max_days     <- 80   # search only in the first 100 days
min_len      <- 20    # minimum window length (days)
max_len      <- 30    # maximum window length (days)
peak_buffer  <- 1     # enforce end day <= peak_day - peak_buffer
min_pos      <- 5     # require at least this many positive points in the window

R0_values   <- rep(NA_real_, length(ai_values))
win_start   <- rep(NA_integer_, length(ai_values))
win_end     <- rep(NA_integer_, length(ai_values))
win_r2      <- rep(NA_real_, length(ai_values))

for (i in seq_along(ai_values)) {
  
  parameters <- c(mu = 0.095, as = 0.25, bm = 0.022,
                  ai = ai_values[i], bh = 0.25, sigma = 0.006, Xi = 0.001)
  
  out <- ode(y = initial, times = times, func = sir_model, parms = parameters)
  out <- as.data.frame(out)
  
  N <- out$S + out$I + out$R
  
  # Human incidence: flow S -> I
  incidence <- parameters["ai"] * parameters["bh"] * out$Im * (out$S / N)
  incidence <- pmax(0, incidence)
  
  w <- choose_early_exp_window(
    incidence,
    max_days    = max_days,
    min_len     = min_len,
    max_len     = max_len,
    peak_buffer = peak_buffer,
    min_pos     = min_pos
  )
  
  if (is.null(w)) {
    R0_values[i] <- NA_real_
    next
  }
  
  inc_win <- incidence[w$start:w$end]
  
  res_EG <- est.R0.EG(
    epid  = inc_win,
    GT    = GT,
    begin = 1L,
    end   = as.integer(length(inc_win))
  )
  
  R0_values[i] <- as.numeric(res_EG$R)
  win_start[i] <- w$start
  win_end[i]   <- w$end
  win_r2[i]    <- w$r2
}

df <- data.frame(
  ai = ai_values,
  R0_EG_autoWindow = R0_values,
  win_start_idx = win_start,
  win_end_idx   = win_end,
  win_length    = win_end - win_start + 1,
  win_r2        = win_r2
)

df$ai_round <- round(df$ai, 2)

print(df)

ai_target <- c(0.32, 0.48)
ai_base   <- 0.25

R0_target <- df[df$ai_round %in% ai_target, c("ai_round", "R0_EG_autoWindow", "win_start_idx", "win_end_idx", "win_r2")]
R0_base   <- df[df$ai_round == ai_base,     c("ai_round", "R0_EG_autoWindow", "win_start_idx", "win_end_idx", "win_r2")]

R0_target$R0_ratio_to_0.25 <- R0_target$R0_EG_autoWindow / R0_base$R0_EG_autoWindow

print(R0_target)
print(R0_base)

p <- ggplot(df, aes(x = ai_round, y = R0_EG_autoWindow, group = 1)) +
  geom_line(color = "black") +
  geom_point(
    data = df[df$ai_round %in% ai_target, ],
    aes(x = ai_round, y = R0_EG_autoWindow),
    color = "red",
    size = 3
  ) +
  theme_minimal() +
  labs(
    x = "Infectious mosquito biting rate (ai)",
    y = sprintf("R0 (EG method, auto early-exp window ≤ peak- %d, first %d days)", peak_buffer, max_days),
    title = "Malaria (EG method R0)"
  )

print(p)


ggsave(
  filename = file.path(
    dirname(rstudioapi::getActiveDocumentContext()$path),
    "malaria_R0_plot.pdf"
  ),
  plot = p,
  device = "pdf",
  width = 8,
  height = 6
)




# ---- Second plot: human incidence + highlight the window used for R0 ----
# Pick which ai you want to visualize (baseline or one of the targets)
ai_to_plot <- 0.25   # e.g., 0.25, 0.32, 0.48
max_days_plot <- 100 # show first 100 days (match the window search horizon)

# Find the row (use rounded matching to avoid floating point issues)
idx <- which(df$ai_round == round(ai_to_plot, 2))[1]
if (is.na(idx)) stop("ai_to_plot not found in df. Check ai_to_plot value.")

# Re-run the model for that ai so we have the incidence time series to plot
parameters_plot <- c(mu = 0.095, as = 0.25, bm = 0.022,
                     ai = ai_to_plot, bh = 0.25, sigma = 0.006, Xi = 0.001)

out_plot <- ode(y = initial, times = times, func = sir_model, parms = parameters_plot)
out_plot <- as.data.frame(out_plot)

N_plot <- out_plot$S + out_plot$I + out_plot$R
incidence_plot <- parameters_plot["ai"] * parameters_plot["bh"] * out_plot$Im * (out_plot$S / N_plot)
incidence_plot <- pmax(0, incidence_plot)

plot_df <- data.frame(
  time = out_plot$time,
  incidence = incidence_plot
)
plot_df <- plot_df[plot_df$time <= (max_days_plot - 1), ]

# Window used for R0 in this ai (stored as indices into the incidence vector)
w_start <- df$win_start_idx[idx]
w_end   <- df$win_end_idx[idx]

# Convert indices to time values (since times starts at 0 and increments by 1,
# index 1 corresponds to time 0)
t0 <- plot_df$time[1]
window_tmin <- t0 + (w_start - 1)
window_tmax <- t0 + (w_end   - 1)

p_inc <- ggplot(plot_df, aes(x = time, y = incidence)) +
  # highlight the selected window
  annotate("rect",
           xmin = window_tmin, xmax = window_tmax,
           ymin = -Inf, ymax = Inf,
           alpha = 0.2) +
  geom_line(color = "black") +
  theme_minimal() +
  labs(
    x = "Time (days)",
    y = "Human incidence (flow S -> I)",
    title = sprintf(
      "Human incidence with R0 window highlighted (ai = %.2f; window days %d–%d; R0 = %.3f)",
      df$ai_round[idx],
      as.integer(window_tmin),
      as.integer(window_tmax),
      df$R0_EG_autoWindow[idx]
    )
  )

print(p_inc)

