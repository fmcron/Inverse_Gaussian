# ============================================================
# FRAMEWORK APIG - VaR e TVaR
# Etapa 1: Coleta de Dados e Analise Exploratoria
# JSE Top 40 - 20 Maiores Empresas | 2020-2025
# ============================================================


library("quantmod")
library("tidyverse")
library("moments")
library("kableExtra")
library("gridExtra")
library("PerformanceAnalytics")
library("zoo")
library("ggrepel")
library("evir")
library("POT")
 
# load("jse_apig_data.rData")  # REMOVIDO: os dados sao descarregados de novo (Seccao 2)

# ------------------------------------------------------------
# 1. Definicao dos tickers — Top 20 JSE por market cap
# ------------------------------------------------------------
tickers <- c(
  "NPN.JO",  # Naspers
  "PRX.JO",  # Prosus
  "AGL.JO",  # Anglo American
  "BHG.JO",  # BHP
  "FSR.JO",  # FirstRand
  "SBK.JO",  # Standard Bank
  "CPI.JO",  # Capitec
  "GLN.JO",  # Glencore
  "ANH.JO",  # AB InBev
  "SLM.JO",  # Sanlam
  "MTN.JO",  # MTN Group
  "SHP.JO",  # Shoprite
  "ANG.JO",  # AngloGold Ashanti
  "GFI.JO",  # Gold Fields
  "SOL.JO",  # Sasol
  "NED.JO",  # Nedbank
  "ABG.JO",  # Absa Group
  "DSY.JO",  # Discovery
  "VOD.JO",  # Vodacom
  "IMP.JO"   # Implats
)

company_names <- c(
  "Naspers", "Prosus", "Anglo American", "BHP",
  "FirstRand", "Standard Bank", "Capitec", "Glencore",
  "AB InBev", "Sanlam", "MTN Group", "Shoprite",
  "AngloGold Ashanti", "Gold Fields", "Sasol", "Nedbank",
  "Absa Group", "Discovery", "Vodacom", "Implats"
)

names(tickers) <- company_names

# ------------------------------------------------------------
# 2. Download dos dados via quantmod
# ------------------------------------------------------------
start_date <- "2020-01-01"
end_date   <- "2025-12-31"


prices_list <- list()
failed      <- c()

for (ticker in tickers) {
  name <- names(tickers)[tickers == ticker]
  tryCatch({
    raw <- getSymbols(
      ticker,
      src         = "yahoo",
      from        = start_date,
      to          = end_date,
      auto.assign = FALSE,
      warnings    = FALSE
    )
    adj_close <- Ad(raw)
    colnames(adj_close) <- name
    prices_list[[name]] <- adj_close
    cat(sprintf("  [OK] %s (%s)\n", name, ticker))
  }, error = function(e) {
    cat(sprintf("  [FALHOU] %s (%s): %s\n", name, ticker, e$message))
    failed <<- c(failed, name)
  })
}



prices_xts <- do.call(merge, prices_list)
prices_xts <- prices_xts[rowSums(is.na(prices_xts)) < ncol(prices_xts), ]
write.csv(data.frame(Date = index(prices_xts), coredata(prices_xts)),
          "prices_jse.csv", row.names = FALSE)  # copia dos precos (reprodutibilidade)

cat(sprintf("\nDados consolidados: %d dias | %d empresas\n",
            nrow(prices_xts), ncol(prices_xts)))
cat(sprintf("Periodo efetivo: %s a %s\n",
            as.character(index(prices_xts)[1]),
            as.character(index(prices_xts)[nrow(prices_xts)])))

# ------------------------------------------------------------
# 3. Retornos simples diarios em basis points (por ativo)
#    [REVISAO] Antes: diff(prices_xts) (diferenca de preco) + na.omit global,
#    que removia todas as datas em que qualquer ativo (BHP) tinha NA.
#    Agora: r_t = (P_t / P_{t-1} - 1) x 10^4, como definido no manuscrito,
#    calculado por ativo sobre os seus proprios dias de negociacao
#    (sem preencher dias sem pregao).
# ------------------------------------------------------------
bp <- 1e4

ret_from_prices <- function(px) {
  px <- na.omit(px)
  px <- px[as.numeric(px) > 0]
  v <- as.numeric(px)
  xts(((v[-1] / v[-length(v)]) - 1) * bp, order.by = index(px)[-1])
}

# BHP: o ticker BHG.JO so tem dados a partir de 2022-01-31 (listagem
# anterior: BIL.JO). Os RETORNOS dos dois segmentos sao agrupados (os
# precos nao sao ligados entre si).
returns_list <- lapply(colnames(prices_xts), function(nm) ret_from_prices(prices_xts[, nm]))
names(returns_list) <- colnames(prices_xts)

bhp_name <- "BHP"
if (bhp_name %in% names(returns_list)) {
  r_bhg <- returns_list[[bhp_name]]
  bil <- tryCatch(
    getSymbols("BIL.JO", src = "yahoo", from = start_date, to = end_date,
               auto.assign = FALSE, warnings = FALSE),
    error = function(e) NULL)
  if (!is.null(bil) && nrow(na.omit(Ad(bil))) > 100) {
    r_bil <- ret_from_prices(Ad(bil))
    r_bil <- r_bil[index(r_bil) < index(r_bhg)[1]]
    colnames(r_bil) <- colnames(r_bhg) <- bhp_name
    returns_list[[bhp_name]] <- rbind(r_bil, r_bhg)
    cat(sprintf("BHP: %d retornos de BIL.JO + %d de BHG.JO\n",
                nrow(r_bil), nrow(r_bhg)))
  } else {
    cat("BHP: BIL.JO indisponivel; usa-se apenas BHG.JO\n")
  }
}

# Limpeza de picos espurios (erros de dados): retorno com |r| > 30% que
# se reverte no dia seguinte (retorno composto de dois dias < 10% em modulo).
# Remove os dois retornos.
clean_spikes <- function(r, nm, thr = 3000, tol = 1000) {
  v    <- as.numeric(r)
  n    <- length(v)
  flag <- rep(FALSE, n)
  for (t in seq_len(n - 1)) {
    if (abs(v[t]) > thr &&
        abs(((1 + v[t] / bp) * (1 + v[t + 1] / bp) - 1) * bp) < tol) flag[c(t, t + 1)] <- TRUE
  }
  lg <- if (any(flag)) data.frame(Empresa = nm,
                                  Data = as.character(index(r)[flag]),
                                  Retorno_bp = round(v[flag], 1)) else NULL
  list(r = r[!flag], log = lg)
}

cleaned <- mapply(clean_spikes, returns_list, names(returns_list),
                  SIMPLIFY = FALSE)
limpeza_log <- do.call(rbind, lapply(cleaned, function(z) z$log))
returns_list <- lapply(cleaned, function(z) z$r)
if (!is.null(limpeza_log)) {
  cat("\nRetornos removidos (picos espurios):\n"); print(limpeza_log, row.names = FALSE)
  write.csv(limpeza_log, "limpeza_dados.csv", row.names = FALSE)
}

log_returns <- returns_list   # lista de series xts de retornos simples (bp), uma por ativo
print(sapply(log_returns, nrow))
cat(sprintf("Periodo por ativo: %s\n",
            paste(sapply(log_returns, function(z)
              sprintf("%s..%s", index(z)[1], index(z)[nrow(z)])), collapse = " | ")))

# ------------------------------------------------------------
# 4. Extracao das perdas (retornos negativos como magnitude, em bp)
# ------------------------------------------------------------
extract_losses <- function(returns_vec) {
  neg <- returns_vec[returns_vec < 0]
  as.numeric(-neg)
}

losses_list <- lapply(log_returns, function(z) extract_losses(as.numeric(z)))

loss_sizes <- sapply(losses_list, length)

loss_sizes

# ------------------------------------------------------------
# 4b. Dependencia serial e agrupamento de volatilidade [REVISAO]
#     (avalia a suposicao iid, pedido do Revisor 1, ponto 8)
#     - Ljung-Box (lag 10) nas perdas: dependencia serial da serie ajustada
#     - ARCH-LM (lag 10) nos retornos diarios: agrupamento de volatilidade
# ------------------------------------------------------------
arch_lm <- function(x, lags = 10) {
  e2   <- (x - mean(x))^2
  X    <- embed(e2, lags + 1)
  fit  <- lm(X[, 1] ~ X[, -1])
  stat <- (length(e2) - lags) * summary(fit)$r.squared
  c(stat = stat, p = 1 - pchisq(stat, lags))
}

dep_lags <- 10
dependencia <- do.call(rbind, lapply(names(log_returns), function(nm) {
  r    <- as.numeric(log_returns[[nm]])
  L    <- losses_list[[nm]]
  lb_L <- Box.test(L, lag = dep_lags, type = "Ljung-Box")
  arch <- arch_lm(r, dep_lags)
  data.frame(
    Empresa     = nm,
    N_ret       = length(r),
    N_perdas    = length(L),
    LB_perdas_p = round(lb_L$p.value, 4),
    ARCH_LM_p   = round(arch["p"],    4)
  )
}))
rownames(dependencia) <- NULL
cat("\n========================================\n")
cat("DEPENDENCIA SERIAL E AGRUPAMENTO DE VOLATILIDADE (lag = 10)\n")
cat("========================================\n")
print(dependencia, row.names = FALSE)
cat(sprintf("Rejeitam H0 (p < 0.05): Ljung-Box perdas %d/20 | ARCH-LM %d/20\n",
            sum(dependencia$LB_perdas_p < 0.05),
            sum(dependencia$ARCH_LM_p   < 0.05)))
write.csv(dependencia, "dependencia.csv", row.names = FALSE)

# ------------------------------------------------------------
# 5. Estatisticas descritivas das perdas
# ------------------------------------------------------------
compute_stats <- function(x, name) {
  data.frame(
    Empresa  = name,
    N        = length(x),
    Media    = round(mean(x), 5),
    Mediana  = round(median(x), 5),
    DP       = round(sd(x), 5),
    CV       = round(sd(x) / mean(x), 4),
    Skewness = round(moments::skewness(x), 4),
    Kurtosis = round(moments::kurtosis(x), 4),
    Min      = round(min(x), 5),
    P95      = round(quantile(x, 0.95), 5),
    P99      = round(quantile(x, 0.99), 5),
    P995     = round(quantile(x, 0.995), 5),
    Max      = round(max(x), 5)
  )
}

stats_df <- do.call(rbind, mapply(
  compute_stats,
  losses_list,
  names(losses_list),
  SIMPLIFY = FALSE
))

rownames(stats_df) <- NULL

cat("\n========================================\n")
cat("ESTATISTICAS DESCRITIVAS DAS PERDAS\n")
cat("========================================\n")
print(stats_df, row.names = FALSE)

# ------------------------------------------------------------
# 6. Triagem de compatibilidade com APIG
# ------------------------------------------------------------
triagem <- stats_df %>%
  mutate(
    Skew_OK = Skewness > 0.3,
    Kurt_OK = Kurtosis > 3,
    N_OK    = N > 100,
    APIG_OK = Skew_OK & Kurt_OK & N_OK,
    Status  = ifelse(APIG_OK, "APTA", "REVISAR")
  ) %>%
  select(Empresa, N, Skewness, Kurtosis, Status)

print(triagem, row.names = FALSE)

aptas <- triagem$Empresa[triagem$Status == "APTA"]
cat(sprintf("\nEmpresas aptas para APIG: %d de %d\n",
            length(aptas), nrow(triagem)))

# ------------------------------------------------------------
# 7. Histogramas das perdas
# ------------------------------------------------------------
losses_df <- do.call(rbind, lapply(names(losses_list), function(nm) {
  data.frame(Empresa = nm, Perda = losses_list[[nm]])
}))

p_hist <- ggplot(losses_df, aes(x = Perda)) +
  geom_histogram(aes(y = after_stat(density)),
                 bins = 40, fill = "#2c7bb6", color = "white", alpha = 0.8) +
  geom_density(color = "#d7191c", linewidth = 0.8) +
  facet_wrap(~Empresa, scales = "free", ncol = 4) +
  labs(
    x        = "Loss",
    y        = "Density"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    plot.title       = element_text(face = "bold", size = 12),
    strip.text       = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

print(p_hist)

# ------------------------------------------------------------
# 8. Skewness vs Kurtosis (triagem visual)
# ------------------------------------------------------------
p_sk <- stats_df %>%
  mutate(Status = ifelse(Empresa %in% aptas, "Apta", "Revisar")) %>%
  ggplot(aes(x = Skewness, y = Kurtosis, color = Status, label = Empresa)) +
  geom_point(size = 3, alpha = 0.8) +
  ggrepel::geom_text_repel(size = 2.8, max.overlaps = 20) +
  geom_vline(xintercept = 0.3, linetype = "dashed", color = "gray50") +
  geom_hline(yintercept = 3,   linetype = "dashed", color = "gray50") +
  scale_color_manual(values = c("Apta" = "#1a9641", "Revisar" = "#d7191c")) +
  labs(
    x        = "Skewness",
    y        = "Kurtosis",
    color    = "Status"
  ) +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))

print(p_sk)

# ------------------------------------------------------------
# 9. Exportar objetos para proximas etapas
# ------------------------------------------------------------
jse_data <- list(
  prices      = prices_xts,
  log_returns = log_returns,
  losses      = losses_list,
  stats       = stats_df,
  triagem     = triagem,
  aptas       = aptas,
  periodo     = list(inicio = start_date, fim = end_date),
  tickers     = tickers
)


jse_data <- list(
  prices      = prices_xts,
  log_returns = log_returns,
  losses      = losses_list,
  stats       = stats_df,
  triagem     = triagem,
  aptas       = aptas,
  periodo     = list(inicio = start_date, fim = end_date),
  tickers     = tickers
)
 

str(jse_data)

losses_list <- jse_data$losses
stats_df    <- jse_data$stats
aptas_e1    <- jse_data$aptas
 
 

# ------------------------------------------------------------
# 2. Funcoes auxiliares de diagnostico de cauda
# ------------------------------------------------------------
 
# --- 2a. Mean Excess Plot (MEP) ---
# E[X - u | X > u] como funcao de u
# Cauda de Pareto : tendencia crescente linear
# Cauda exponencial (APIG): tendencia constante ou decrescente
 
compute_mep <- function(x, n_thresholds = 50) {
  x_sorted <- sort(x)
  u_grid   <- quantile(x_sorted, probs = seq(0.05, 0.90,
                                              length.out = n_thresholds))
  me <- sapply(u_grid, function(u) {
    exc <- x_sorted[x_sorted > u]
    if (length(exc) < 5) return(NA)
    mean(exc - u)
  })
  data.frame(threshold = u_grid, mean_excess = me) %>%
    filter(!is.na(mean_excess))
}
 
# --- 2b. Hill Estimator ---
# Estima o indice de cauda xi via estatistica de Hill
# xi > 0.5 : cauda muito pesada (Pareto forte)
# xi ~ 0.1-0.5: Pareto moderada
# xi < 0.1 : compativel com APIG
 
compute_hill <- function(x, k_max = NULL) {
  x_sorted <- sort(x, decreasing = TRUE)
  n        <- length(x_sorted)
  if (is.null(k_max)) k_max <- floor(n * 0.4)
  k_seq    <- 5:k_max
  hill_est <- sapply(k_seq, function(k) {
    mean(log(x_sorted[1:k])) - log(x_sorted[k + 1])
  })
  data.frame(k = k_seq, xi = hill_est)
}
 
# --- 2c. MLE da GPD sem dependencia externa ---
# Generalized Pareto Distribution:
#   F(x) = 1 - (1 + xi * x / sigma)^(-1/xi),  xi != 0
#   F(x) = 1 - exp(-x / sigma),                xi  = 0
#
# Estimacao via optim() com inicializacao pelo metodo dos momentos.
# Elimina a dependencia do pacote evir e o problema de NAs.
 
gpd_mle <- function(exceedances) {
  n  <- length(exceedances)
  m1 <- mean(exceedances)
  m2 <- var(exceedances)
 
  # Inicializacao pelo metodo dos momentos
  xi0    <- 0.5 * (1 - m1^2 / m2)
  sigma0 <- 0.5 * m1 * (1 + m1^2 / m2)
  if (!is.finite(sigma0) || sigma0 <= 0) sigma0 <- m1
 
  neg_loglik <- function(par) {
    xi <- par[1]; sigma <- par[2]
    if (sigma <= 0) return(1e10)
    if (abs(xi) > 1e-6) {
      z <- 1 + xi * exceedances / sigma
      if (any(z <= 0)) return(1e10)
      ll <- -n * log(sigma) - (1 + 1/xi) * sum(log(z))
    } else {
      # Limite xi -> 0: exponencial
      ll <- -n * log(sigma) - sum(exceedances) / sigma
    }
    -ll
  }
 
  opt <- optim(
    par     = c(xi0, sigma0),
    fn      = neg_loglik,
    method  = "L-BFGS-B",
    lower   = c(-Inf, 1e-6),
    upper   = c(Inf,  Inf),
    control = list(maxit = 5000, factr = 1e-12)
  )
 
  list(
    xi          = opt$par[1],
    sigma       = opt$par[2],
    convergence = opt$convergence,
    loglik      = -opt$value
  )
}
 
# --- 2d. Ajuste GPD acima do limiar u* ---
fit_gpd_tail <- function(x, prob_threshold = 0.90) {
  u_star      <- as.numeric(quantile(x, prob_threshold))
  exceedances <- x[x > u_star] - u_star
  n_exc       <- length(exceedances)
 
  if (n_exc < 10) {
    return(list(xi = NA, sigma = NA, u_star = u_star,
                n_exc = n_exc, prob_threshold = prob_threshold,
                convergence = NA))
  }
 
  tryCatch({
    fit <- gpd_mle(exceedances)
    list(
      xi             = fit$xi,
      sigma          = fit$sigma,
      u_star         = u_star,
      n_exc          = n_exc,
      prob_threshold = prob_threshold,
      convergence    = fit$convergence,
      loglik         = fit$loglik
    )
  }, error = function(e) {
    warning(sprintf("GPD MLE falhou: %s", e$message))
    list(xi = NA, sigma = NA, u_star = u_star,
         n_exc = n_exc, prob_threshold = prob_threshold,
         convergence = NA)
  })
}
 
# --- 2e. Classificacao da cauda e decisao de modelo ---
classify_tail <- function(xi) {
  if (is.na(xi))  return("Indeterminado")
  if (xi > 0.5)   return("Pareto Pesada")
  if (xi > 0.1)   return("Pareto Moderada")
  if (xi > -0.1)  return("Exponencial (APIG)")
  return("Cauda Finita")
}
 
decisao_modelo <- function(xi) {
  if (is.na(xi)) return("REVISAR")
  if (xi > 0.1)  return("Spliced APIG+GPD")
  return("APIG Pure")
}
 
# ------------------------------------------------------------
# 3. Diagnostico para todas as empresas
# ------------------------------------------------------------

 
resultados_cauda <- list()
 
for (nm in names(losses_list)) {
  x       <- losses_list[[nm]]
  gpd_fit <- fit_gpd_tail(x, prob_threshold = 0.90)
 
  conv_ok <- !is.na(gpd_fit$convergence) && gpd_fit$convergence == 0
  if (!conv_ok && !is.na(gpd_fit$xi)) {
    warning(sprintf("%s: GPD convergiu com codigo %d — estimativas podem ser instáveis.",
                    nm, gpd_fit$convergence))
  }
 
  resultados_cauda[[nm]] <- list(
    nome    = nm,
    n       = length(x),
    mep     = compute_mep(x),
    hill    = compute_hill(x),
    xi      = gpd_fit$xi,
    sigma   = gpd_fit$sigma,
    u_star  = gpd_fit$u_star,
    n_exc   = gpd_fit$n_exc,
    conv    = gpd_fit$convergence,
    tipo    = classify_tail(gpd_fit$xi),
    decisao = decisao_modelo(gpd_fit$xi)
  )
 
  cat(sprintf("  [OK] %-20s | xi = %6.4f | sigma = %6.4f | %s\n",
              nm,
              ifelse(is.na(gpd_fit$xi),    NA, round(gpd_fit$xi,    4)),
              ifelse(is.na(gpd_fit$sigma), NA, round(gpd_fit$sigma, 4)),
              decisao_modelo(gpd_fit$xi)))
}
 
# ------------------------------------------------------------
# 4. Tabela resumo do diagnostico
# ------------------------------------------------------------
resumo_cauda <- do.call(rbind, lapply(resultados_cauda, function(r) {
  data.frame(
    Empresa          = r$nome,
    N                = r$n,
    N_excesso        = r$n_exc,
    Limiar_u         = round(r$u_star, 5),
    xi_GPD           = round(r$xi,    4),
    sigma_GPD        = round(r$sigma, 4),
    Tipo_Cauda       = r$tipo,
    Decisao          = r$decisao,
    stringsAsFactors = FALSE
  )
}))
 
rownames(resumo_cauda) <- NULL
 
print(resumo_cauda, row.names = FALSE)
write.csv(resumo_cauda, "xi_out.csv", row.names = FALSE)  # [REVISAO] xi, sigma, limiar por ativo
 

print(table(resumo_cauda$Decisao))
 
# ------------------------------------------------------------
# 5. Visualizacoes — Mean Excess Plots
# ------------------------------------------------------------
mep_df <- do.call(rbind, lapply(names(resultados_cauda), function(nm) {
  df         <- resultados_cauda[[nm]]$mep
  df$Empresa <- nm
  df$Decisao <- resultados_cauda[[nm]]$decisao
  df
}))

head(mep_df)
mep_df$Decision <- mep_df$Decisao

p_mep <- ggplot(mep_df, aes(x = threshold, y = mean_excess, color = Decision)) +
  geom_line(linewidth = 0.7) +
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed",
              linewidth = 0.4, alpha = 0.6) +
  facet_wrap(~Empresa, scales = "free", ncol = 4) +
  scale_color_manual(values = c(
    "APIG Pure"        = "#185FA5",
    "Spliced APIG+GPD" = "#D85A30",
    "Review"          = "#888780"
  )) +
  labs(
    title    = "Mean Excess Plot — 20 constituents of the FTSE/JSE Top 40",
#    subtitle = "Tendencia crescente = Pareto | Constante/decrescente = Exponencial (APIG)",
#    x        = "Limiar u",
    y        = "E[X - u | X > u]",
#    color    = "Decisao"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    plot.title       = element_text(face = "bold", size = 11),
    strip.text       = element_text(face = "bold", size = 8),
    panel.grid.minor = element_blank(),
    legend.position  = "bottom"
  )
 
print(p_mep)

ggsave("fig_mep_hill.pdf")

# ------------------------------------------------------------
# 6. Visualizacoes — Hill Estimator Plots
# ------------------------------------------------------------
hill_df <- do.call(rbind, lapply(names(resultados_cauda), function(nm) {
  df         <- resultados_cauda[[nm]]$hill
  df$Empresa <- nm
  df$Decisao <- resultados_cauda[[nm]]$decisao
  df
}))
 
p_hill <- ggplot(hill_df, aes(x = k, y = xi, color = Decisao)) +
  geom_line(linewidth = 0.6, alpha = 0.8) +
  geom_hline(yintercept = 0.5, linetype = "dashed",
             color = "#D85A30", linewidth = 0.5) +
  geom_hline(yintercept = 0.1, linetype = "dotted",
             color = "#888780", linewidth = 0.5) +
  facet_wrap(~Empresa, scales = "free_y", ncol = 4) +
  scale_color_manual(values = c(
    "APIG Pure"        = "#185FA5",
    "Spliced APIG+GPD" = "#D85A30",
    "REVISAR"          = "#888780"
  )) +
  labs(
    subtitle = "Red: xi = 0.5 (heavy tail) | Grey: xi = 0.1 (routing cutoff)",
    x        = "Number of order statistics (k)",
    y        = "Estimated xi",
    color    = "Decisao"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    plot.title       = element_text(face = "bold", size = 11),
    strip.text       = element_text(face = "bold", size = 8),
    panel.grid.minor = element_blank(),
    legend.position  = "bottom"
  )
 
print(p_hill)
 
# ------------------------------------------------------------
# 7. Visualizacao — xi GPD por empresa (bar chart)
# ------------------------------------------------------------
p_xi <- resumo_cauda %>%
  filter(!is.na(xi_GPD)) %>%
  mutate(Empresa = reorder(Empresa, xi_GPD)) %>%
  ggplot(aes(x = Empresa, y = xi_GPD, fill = Decisao)) +
  geom_col(alpha = 0.85, width = 0.65) +
  geom_hline(yintercept = 0.1, linetype = "dashed",
             color = "#888780", linewidth = 0.6) +
  geom_hline(yintercept = 0.5, linetype = "dashed",
             color = "#D85A30", linewidth = 0.6) +
  geom_text(aes(label = round(xi_GPD, 3)),
            hjust = -0.1, size = 3, color = "gray30") +
  coord_flip(clip = "off") +
  scale_fill_manual(values = c(
    "APIG Pure"        = "#185FA5",
    "Spliced APIG+GPD" = "#D85A30",
    "REVISAR"          = "#888780"
  )) +
  labs(
    title    = "GPD tail index (xi) by firm",
    subtitle = "xi > 0.1: routed to Spliced APIG+GPD",
    x        = NULL,
    y        = "xi (GPD tail index)",
    fill     = "Decisao"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title       = element_text(face = "bold"),
    legend.position  = "bottom",
    panel.grid.minor = element_blank()
  )
 
print(p_xi)

ggsave("fig_xi_barplot.pdf")
# ------------------------------------------------------------
# 8. Classificacao final — integrando Etapas 1 e 2
# ------------------------------------------------------------
classificacao_final <- resumo_cauda %>%
  left_join(
    jse_data$triagem %>%
      select(Empresa, Status) %>%
      rename(Status_E1 = Status),
    by = "Empresa"
  ) %>%
  mutate(
    Modelo_Final = case_when(
      Status_E1 == "REVISAR"        ~ "Excluir / Revisar",
      Decisao == "Spliced APIG+GPD" ~ "Spliced APIG+GPD",
      Decisao == "APIG Pure"        ~ "APIG Pure",
      TRUE                          ~ "Revisar"
    )
  ) %>%
  select(Empresa, xi_GPD, sigma_GPD, Tipo_Cauda,
         Status_E1, Decisao, Modelo_Final)
 
print(classificacao_final, row.names = FALSE)
 
print(table(classificacao_final$Modelo_Final))
 
apig_pura    <- classificacao_final$Empresa[
  classificacao_final$Modelo_Final == "APIG Pure"]
apig_spliced <- classificacao_final$Empresa[
  classificacao_final$Modelo_Final == "Spliced APIG+GPD"]
 
cat(sprintf("\nAPIG Pure (%d):        %s\n",
            length(apig_pura),
            paste(apig_pura, collapse = ", ")))
cat(sprintf("Spliced APIG+GPD (%d): %s\n",
            length(apig_spliced),
            paste(apig_spliced, collapse = ", ")))
 
# ------------------------------------------------------------
# 9. Exportar para Etapa 3
# ------------------------------------------------------------
jse_data$cauda         <- resultados_cauda
jse_data$resumo_cauda  <- resumo_cauda
jse_data$classificacao <- classificacao_final
jse_data$apig_pura     <- apig_pura
jse_data$apig_spliced  <- apig_spliced
 

losses_list      <- jse_data$losses
classificacao    <- jse_data$classificacao
apig_pura        <- jse_data$apig_pura
apig_spliced     <- jse_data$apig_spliced
 



 
# ------------------------------------------------------------
# 2. Funcoes da distribuicao APIG — parametrizacao unificada
#    eta = log(alpha), alpha = exp(eta)
#    Estimacao em dois passos via perfil de verossimilhanca
# ------------------------------------------------------------

# CDF da Inverse Gaussian
pig <- function(x, mu, lambda) {
  t1 <- pnorm(sqrt(lambda / x) * (x / mu - 1))
  t2 <- exp(2 * lambda / mu) * pnorm(-sqrt(lambda / x) * (x / mu + 1))
  pmin(pmax(t1 + t2, 1e-12), 1 - 1e-12)
}

# PDF da Inverse Gaussian
dig <- function(x, mu, lambda) {
  pmax(sqrt(lambda / (2 * pi * x^3)) *
       exp(-lambda * (x - mu)^2 / (2 * mu^2 * x)), 1e-300)
}

# CDF da APIG em eta = log(alpha)  [CORRIGIDA]
# F(x; mu, lambda, eta) = (exp(eta*F_IG(x)) - 1) / (exp(eta) - 1)
#                       = (exp(-eta*Fbar_IG(x)) - exp(-eta)) / (1 - exp(-eta))
# (forma estavel para eta grande). Integral da densidade dapig_l.
papig_l <- function(x, mu, lambda, eta) {
  Fbar <- 1 - pig(x, mu, lambda)
  (exp(-eta * Fbar) - exp(-eta)) / (-expm1(-eta))
}

# Funcao de sobrevivencia da APIG
sapig_l <- function(x, mu, lambda, eta) {
  Fbar <- 1 - pig(x, mu, lambda)
  -expm1(-eta * Fbar) / (-expm1(-eta))
}

# Nivel IG correspondente ao quantil p da APIG:
# F_APIG(x) = p  <=>  F_IG(x) = 1 + log(p + (1-p) exp(-eta)) / eta
u_apig_l <- function(p, eta) 1 + log(p + (1 - p) * exp(-eta)) / eta

# PDF da APIG em eta
# f(x; mu, lambda, eta) = eta/(1-exp(-eta)) * exp(-eta*Fbar_IG) * f_IG
dapig_l <- function(x, mu, lambda, eta) {
  if (any(x <= 0) || mu <= 0 || lambda <= 0 || eta <= 0)
    return(rep(NA_real_, length(x)))
  Fbar       <- 1 - pig(x, mu, lambda)
  fx         <- dig(x, mu, lambda)
  norm_const <- if (eta > 500) 1 else (1 - exp(-eta))
  pmax((eta / norm_const) * exp(-eta * Fbar) * fx, 1e-300)
}

# Wrappers em alpha para compatibilidade com GoF e VaR/TVaR existentes
papig <- function(x, mu, lambda, alpha) {
  papig_l(x, mu, lambda, log(alpha))
}

dapig <- function(x, mu, lambda, alpha) {
  eta <- log(alpha)
  dapig_l(x, mu, lambda, eta)
}

# Log-verossimilhanca em eta (perfil)
loglik_apig_l <- function(mu, lambda, eta, x) {
  # [REVISAO v2] eta pode ter qualquer sinal (eta = 0: IG)
  if (mu <= 0 || lambda <= 0) return(-1e10)
  n    <- length(x)
  Fbar <- 1 - pig(x, mu, lambda)
  lcn  <- if (abs(eta) < 1e-8) 0 else log(abs(eta)) - log(abs(expm1(-eta)))
  ll <- n * lcn - eta * sum(Fbar) + sum(log(dig(x, mu, lambda)))
  if (!is.finite(ll)) return(-1e10)
  ll
}

# [REVISAO v2] Solver para eta via equacao de score, raiz unica em R
#   g(eta) = 1/eta - 1/(exp(eta) - 1) = mean(Fbar_IG(x_i; mu, lambda))
# g e estritamente decrescente, g(0) = 1/2 e g(-t) = 1 - g(t):
# raiz > 0 se a media < 1/2, raiz < 0 se a media > 1/2.
g_eta <- function(eta) {
  if (abs(eta) < 1e-4) return(0.5 - eta / 12 + eta^3 / 720)
  1 / eta - 1 / expm1(eta)
}

solve_eta <- function(mu, lambda, x) {
  cbar <- mean(1 - pig(x, mu, lambda))
  if (!is.finite(cbar) || cbar <= 0 || cbar >= 1) return(NA_real_)
  if (abs(cbar - 0.5) < 1e-12) return(0)
  flip <- cbar > 0.5
  c0   <- if (flip) 1 - cbar else cbar
  hi   <- max(2 / c0, 100)
  root <- tryCatch(
    uniroot(function(e) g_eta(e) - c0, c(1e-10, hi),
            tol = 1e-12, maxiter = 1000)$root,
    error = function(e) NA_real_)
  if (flip) -root else root
}

# Informacao de Fisher por observacao para eta: -E[d2 l / d eta2]
info_eta1 <- function(eta) {
  if (abs(eta) < 0.05) return(1 / 12 - eta^2 / 240 + eta^4 / 6048)
  1 / eta^2 - 1 / (4 * sinh(eta / 2)^2)
}

# Hessiana numerica por diferencas centrais com passos relativos
num_hess <- function(fn, par, rel = 1e-4) {
  p <- length(par)
  h <- rel * pmax(abs(par), 1e-3)
  H <- matrix(0, p, p)
  for (i in 1:p) for (j in i:p) {
    ei <- numeric(p); ej <- numeric(p)
    ei[i] <- h[i];    ej[j] <- h[j]
    vals <- c(fn(par + ei + ej), fn(par + ei - ej),
              fn(par - ei + ej), fn(par - ei - ej))
    if (any(!is.finite(vals)) || any(vals >= 1e9)) return(matrix(NA_real_, p, p))
    H[i, j] <- H[j, i] <- (vals[1] - vals[2] - vals[3] + vals[4]) /
                          (4 * h[i] * h[j])
  }
  H
}

# ------------------------------------------------------------
# 3. MLE da APIG — estimador unificado de dois passos  [REVISAO v2]
#    Passo 1: optim() em (mu, lambda) com eta em profile (raiz de g)
#    Passo 2: eta_hat via solve_eta() para (mu_hat, lambda_hat)
#    SE(mu), SE(lambda): inversa da Hessiana do perfil (dif. centrais)
#    SE(eta): Var = d' Sigma d + 1/(n i_eta(eta_hat))   [Eq. var_eta]
#    SE(alpha) = exp(eta) * SE(eta)
# ------------------------------------------------------------

apig_mle <- function(x) {
  n   <- length(x)
  mu0 <- mean(x)
  la0 <- mu0^3 / var(x)
  if (!is.finite(la0) || la0 <= 0) la0 <- mu0

  obj_profile <- function(par) {
    mu <- par[1]; lambda <- par[2]
    if (mu <= 0 || lambda <= 0) return(1e10)
    eta <- tryCatch(solve_eta(mu, lambda, x), error = function(e) NA_real_)
    if (is.na(eta)) return(1e10)
    ll <- loglik_apig_l(mu, lambda, eta, x)
    if (!is.finite(ll)) return(1e10)
    -ll
  }

  opt <- tryCatch(
    optim(par = c(mu0, la0), fn = obj_profile, method = "L-BFGS-B",
          lower = c(1e-6, 1e-6),
          control = list(maxit = 10000, factr = 1e7, pgtol = 1e-10)),
    error = function(e) NULL
  )

  if (is.null(opt) || opt$convergence > 1)
    stop("MLE APIG nao convergiu.")

  mu_hat     <- opt$par[1]
  lambda_hat <- opt$par[2]

  eta_hat <- tryCatch(solve_eta(mu_hat, lambda_hat, x),
                      error = function(e) NA_real_)
  if (is.na(eta_hat))
    stop("solve_eta falhou.")

  alpha_hat <- exp(eta_hat)
  ll_hat    <- loglik_apig_l(mu_hat, lambda_hat, eta_hat, x)

  # Hessiana do perfil -> covariancia de (mu_hat, lambda_hat)
  H     <- num_hess(obj_profile, c(mu_hat, lambda_hat))
  Sigma <- tryCatch(solve(H), error = function(e) matrix(NA_real_, 2, 2))
  pos   <- function(v) if (is.finite(v) && v > 0) sqrt(v) else NA_real_
  se_mu <- pos(Sigma[1, 1])
  se_la <- pos(Sigma[2, 2])

  # Gradiente de eta_hat(mu, lambda) a dados fixos (dif. centrais)
  step  <- 1e-5 * c(mu_hat, lambda_hat)
  d_eta <- numeric(2)
  for (i in 1:2) {
    pp <- c(mu_hat, lambda_hat); pm <- pp
    pp[i] <- pp[i] + step[i];    pm[i] <- pm[i] - step[i]
    ep <- tryCatch(solve_eta(pp[1], pp[2], x), error = function(e) NA_real_)
    em <- tryCatch(solve_eta(pm[1], pm[2], x), error = function(e) NA_real_)
    d_eta[i] <- (ep - em) / (2 * step[i])
  }
  var_eta  <- as.numeric(t(d_eta) %*% Sigma %*% d_eta) +
              1 / (n * info_eta1(eta_hat))
  se_eta   <- pos(var_eta)
  se_alpha <- alpha_hat * se_eta   # metodo delta
  if (any(is.na(c(se_mu, se_la, se_eta))))
    warning("apig_mle: SE nao positiva (NA) para n = ", n)

  list(
    mu        = mu_hat,
    lambda    = lambda_hat,
    eta       = eta_hat,
    alpha     = alpha_hat,
    se_mu     = se_mu,
    se_lambda = se_la,
    se_eta    = se_eta,
    se_alpha  = se_alpha,
    loglik    = ll_hat,
    aic       = -2 * ll_hat + 2 * 3,
    bic       = -2 * ll_hat + 3 * log(n),
    conv      = opt$convergence,
    n         = n
  )
}
 
# ------------------------------------------------------------
# 4. Modelos concorrentes
# ------------------------------------------------------------
 
# --- 4a. IG classica (baseline) ---
ig_mle <- function(x) {
  # [REVISAO] MLE exato da IG: mu = media, lambda = n / sum(1/x - 1/mu)
  # (antes: lambda = mu^3/var(x), estimador de momentos, que nao maximiza a verossimilhanca)
  mu     <- mean(x)
  n      <- length(x)
  lambda <- n / sum(1 / x - 1 / mu)
  ll     <- sum(log(dig(x, mu, lambda)))
  list(
    mu     = mu,
    lambda = lambda,
    loglik = ll,
    aic    = -2 * ll + 2 * 2,
    bic    = -2 * ll + 2 * log(n),
    n      = n
  )
}
 
# --- 4b. Lognormal ---
lnorm_mle <- function(x) {
  meanlog <- mean(log(x))
  sdlog   <- sd(log(x))
  n       <- length(x)
  ll      <- sum(dlnorm(x, meanlog, sdlog, log = TRUE))
  list(
    meanlog = meanlog,
    sdlog   = sdlog,
    loglik  = ll,
    aic     = -2 * ll + 2 * 2,
    bic     = -2 * ll + 2 * log(n),
    n       = n
  )
}
 
# ------------------------------------------------------------
# 5. Goodness-of-Fit: Anderson-Darling e Cramer-von Mises
#    Implementados manualmente — sem dependencia de pacotes
#    AD e CvM sao preferíveis ao KS para distribuicoes com
#    parametros estimados e avaliacao de ajuste na cauda
# ------------------------------------------------------------

gof_apig <- function(x, mu, lambda, alpha) {
  n    <- length(x)
  xs   <- sort(x)
  Fhat <- pmin(pmax(papig(xs, mu, lambda, alpha), 1e-12), 1 - 1e-12)
  i    <- seq_len(n)
  cvm  <- sum((Fhat - (2*i-1)/(2*n))^2) + 1/(12*n)
  lF   <- log(Fhat)
  lF1  <- log(1 - Fhat[n + 1 - i])   # log(1 - F(x_(n+1-i)))
  ad   <- -n - (1/n) * sum((2*i-1) * (lF + lF1))
  list(CVM = cvm, AD = ad)
}

gof_ig <- function(x, mu, lambda) {
  n    <- length(x)
  xs   <- sort(x)
  Fhat <- pmin(pmax(pig(xs, mu, lambda), 1e-12), 1 - 1e-12)
  i    <- seq_len(n)
  cvm  <- sum((Fhat - (2*i-1)/(2*n))^2) + 1/(12*n)
  lF   <- log(Fhat)
  lF1  <- log(1 - Fhat[n + 1 - i])
  ad   <- -n - (1/n) * sum((2*i-1) * (lF + lF1))
  list(CVM = cvm, AD = ad)
}

gof_lnorm <- function(x, meanlog, sdlog) {
  n    <- length(x)
  xs   <- sort(x)
  Fhat <- pmin(pmax(plnorm(xs, meanlog, sdlog), 1e-12), 1 - 1e-12)
  i    <- seq_len(n)
  cvm  <- sum((Fhat - (2*i-1)/(2*n))^2) + 1/(12*n)
  lF   <- log(Fhat)
  lF1  <- log(1 - Fhat[n + 1 - i])
  ad   <- -n - (1/n) * sum((2*i-1) * (lF + lF1))
  list(CVM = cvm, AD = ad)
}
 
# ------------------------------------------------------------
# 6. Loop de ajuste para todas as empresas
# ------------------------------------------------------------



 
resultados_mle <- list()
 
for (nm in names(losses_list)) {
  x <- losses_list[[nm]]
 
  cat(sprintf("Ajustando: %s (n = %d)...\n", nm, length(x)))
 
  # APIG
  fit_apig <- tryCatch(apig_mle(x), error = function(e) {
    warning(sprintf("APIG falhou para %s: %s", nm, e$message))
    NULL
  })
 
  # IG baseline
  fit_ig <- tryCatch(ig_mle(x), error = function(e) NULL)
 
  # Lognormal
  fit_ln <- tryCatch(lnorm_mle(x), error = function(e) NULL)
 
  # GoF
  gof_a <- if (!is.null(fit_apig))
    gof_apig(x, fit_apig$mu, fit_apig$lambda, fit_apig$alpha) else NULL
  gof_i <- if (!is.null(fit_ig))
    gof_ig(x, fit_ig$mu, fit_ig$lambda) else NULL
  gof_l <- if (!is.null(fit_ln))
    gof_lnorm(x, fit_ln$meanlog, fit_ln$sdlog) else NULL
 
  resultados_mle[[nm]] <- list(
    nome      = nm,
    n         = length(x),
    apig      = fit_apig,
    ig        = fit_ig,
    lnorm     = fit_ln,
    gof_apig  = gof_a,
    gof_ig    = gof_i,
    gof_lnorm = gof_l,
    rota      = ifelse(nm %in% apig_pura, "APIG Pure",
                ifelse(nm %in% apig_spliced, "Spliced APIG+GPD",
                "Revisar"))
  )
 
  if (!is.null(fit_apig)) {
    cat(sprintf(
      "  APIG  | mu=%.4f lambda=%.4f eta=%.4f | LL=%.2f AIC=%.2f | CVM=%.4f\n",
      fit_apig$mu, fit_apig$lambda, fit_apig$eta,
      fit_apig$loglik, fit_apig$aic,
      ifelse(is.null(gof_a), NA, gof_a$CVM)
    ))
  }
}
 
# ------------------------------------------------------------
# 7. Tabela comparativa de resultados — metricas expandidas
#    Inclui BIC, Anderson-Darling, Cramer-von Mises (revisores)
#    e teste de Vuong APIG vs Lognormal
# ------------------------------------------------------------

# ------------------------------------------------------------
# Teste de Vuong formal (Vuong, 1989)
# Para modelos nao-aninhados: H0: modelos equivalentes
#
# m_i = log f_1(x_i) - log f_2(x_i)
# z   = sqrt(n) * mean(m) / sd(m)
# z ~ N(0,1) sob H0
# p-value bilateral: 2*(1 - pnorm(|z|))
# z > 0 => modelo 1 preferido; z < 0 => modelo 2 preferido
# ------------------------------------------------------------

vuong_test <- function(logdens1, logdens2) {
  # logdens1, logdens2: vectores de log-densidades por observacao
  m  <- logdens1 - logdens2
  n  <- length(m)
  z  <- sqrt(n) * mean(m) / sd(m)
  pv <- 2 * (1 - pnorm(abs(z)))
  list(
    z         = round(z,  4),
    pvalue    = round(pv, 4),
    preferred = ifelse(z > 0, "APIG", "Concorrente"),
    sig       = ifelse(pv < 0.05, "*", "")
  )
}

# Log-densidades por observacao para cada modelo
logdens_apig  <- function(x, mu, lambda, alpha)
  log(pmax(dapig(x, mu, lambda, alpha), 1e-300))

logdens_ig    <- function(x, mu, lambda)
  log(pmax(dig(x, mu, lambda), 1e-300))

logdens_lnorm <- function(x, meanlog, sdlog)
  dlnorm(x, meanlog, sdlog, log = TRUE)

comp_df <- do.call(rbind, lapply(resultados_mle, function(r) {
  a <- r$apig; i <- r$ig; l <- r$lnorm
  ga <- r$gof_apig; gi <- r$gof_ig; gl <- r$gof_lnorm
  x  <- losses_list[[r$nome]]

  # Vuong formal APIG vs Lognormal
  vuong_ln <- if (!is.null(a) && !is.null(l)) tryCatch({
    ld1 <- logdens_apig(x,  a$mu, a$lambda, a$alpha)
    ld2 <- logdens_lnorm(x, l$meanlog, l$sdlog)
    vuong_test(ld1, ld2)
  }, error = function(e) NULL) else NULL

  # Vuong formal APIG vs IG
  vuong_ig <- if (!is.null(a) && !is.null(i)) tryCatch({
    ld1 <- logdens_apig(x, a$mu, a$lambda, a$alpha)
    ld2 <- logdens_ig(x,   i$mu, i$lambda)
    vuong_test(ld1, ld2)
  }, error = function(e) NULL) else NULL

  data.frame(
    Empresa      = r$nome,
    Rota         = r$rota,
    N            = r$n,
    # APIG — parametros
    APIG_mu      = ifelse(is.null(a), NA, round(a$mu,     4)),
    APIG_lambda  = ifelse(is.null(a), NA, round(a$lambda, 4)),
    APIG_eta     = ifelse(is.null(a), NA, round(a$eta,    4)),
    APIG_alpha   = ifelse(is.null(a), NA, round(a$alpha,  2)),
    # APIG — ajuste
    APIG_LL      = ifelse(is.null(a),  NA, round(a$loglik, 2)),
    APIG_AIC     = ifelse(is.null(a),  NA, round(a$aic,    2)),
    APIG_BIC     = ifelse(is.null(a),  NA, round(a$bic,    2)),
    APIG_CVM     = ifelse(is.null(ga), NA, round(ga$CVM,   4)),
    # IG
    IG_LL        = ifelse(is.null(i),  NA, round(i$loglik, 2)),
    IG_AIC       = ifelse(is.null(i),  NA, round(i$aic,    2)),
    IG_BIC       = ifelse(is.null(i),  NA, round(i$bic,    2)),
    IG_CVM       = ifelse(is.null(gi), NA, round(gi$CVM,   4)),
    # Lognormal
    LN_LL        = ifelse(is.null(l),  NA, round(l$loglik, 2)),
    LN_AIC       = ifelse(is.null(l),  NA, round(l$aic,    2)),
    LN_BIC       = ifelse(is.null(l),  NA, round(l$bic,    2)),
    LN_CVM       = ifelse(is.null(gl), NA, round(gl$CVM,   4)),
    # Vuong formal
    Vuong_z_LN   = ifelse(is.null(vuong_ln), NA, vuong_ln$z),
    Vuong_p_LN   = ifelse(is.null(vuong_ln), NA, vuong_ln$pvalue),
    Vuong_sig_LN = ifelse(is.null(vuong_ln), NA, vuong_ln$sig),
    Vuong_z_IG   = ifelse(is.null(vuong_ig), NA, vuong_ig$z),
    Vuong_p_IG   = ifelse(is.null(vuong_ig), NA, vuong_ig$pvalue),
    Vuong_sig_IG = ifelse(is.null(vuong_ig), NA, vuong_ig$sig),
    # APIG ganhou?
    APIG_melhor  = ifelse(
      is.null(a) | is.null(i) | is.null(l), NA,
      a$aic < i$aic & a$aic < l$aic
    ),
    stringsAsFactors = FALSE
  )
}))

rownames(comp_df) <- NULL

cat("\n========================================\n")
cat("TABELA COMPARATIVA — AIC, BIC, CvM\n")
cat("========================================\n")
print(comp_df[, c("Empresa","Rota","N",
                   "APIG_AIC","APIG_BIC","APIG_CVM",
                   "IG_AIC","IG_BIC","IG_CVM",
                   "LN_AIC","LN_BIC","LN_CVM",
                   "APIG_melhor")],
      row.names = FALSE)

cat("\n========================================\n")
cat("TESTE DE VUONG — APIG vs Concorrentes\n")
cat("z > 0 e p < 0.05 (*): APIG significativamente melhor\n")
cat("========================================\n")
print(comp_df[, c("Empresa",
                   "Vuong_z_LN","Vuong_p_LN","Vuong_sig_LN",
                   "Vuong_z_IG","Vuong_p_IG","Vuong_sig_IG")],
      row.names = FALSE)

cat(sprintf("\nAPIG melhor modelo (AIC): %d de %d empresas\n",
            sum(comp_df$APIG_melhor, na.rm=TRUE), nrow(comp_df)))
cat(sprintf("Vuong vs LN significativo: %d de %d empresas\n",
            sum(comp_df$Vuong_p_LN < 0.05, na.rm=TRUE), nrow(comp_df)))
cat(sprintf("Vuong vs IG significativo: %d de %d empresas\n",
            sum(comp_df$Vuong_p_IG < 0.05, na.rm=TRUE), nrow(comp_df)))
 
# ------------------------------------------------------------
# 8. Tabela de parametros com erros padrao — inclui eta
# ------------------------------------------------------------
se_df <- do.call(rbind, lapply(resultados_mle, function(r) {
  a <- r$apig
  if (is.null(a)) return(NULL)
  data.frame(
    Empresa   = r$nome,
    mu        = round(a$mu,        4),
    SE_mu     = round(a$se_mu,     4),
    lambda    = round(a$lambda,    4),
    SE_lambda = round(a$se_lambda, 4),
    eta       = round(a$eta,       4),
    SE_eta    = round(a$se_eta,    4),
    alpha     = round(a$alpha,     2),
    SE_alpha  = round(a$se_alpha,  4),
    Conv      = a$conv,
    stringsAsFactors = FALSE
  )
}))
 

print(se_df, row.names = FALSE)
 
# Verificar convergencia
n_conv <- sum(se_df$Conv == 0, na.rm=TRUE)
cat(sprintf("\nConvergencia OK: %d de %d empresas\n",
            n_conv, nrow(se_df)))
 
# ------------------------------------------------------------
# 9. Visualizacoes
# ------------------------------------------------------------
 
# --- 9a. Comparacao AIC: APIG vs concorrentes ---
aic_long <- comp_df %>%
  select(Empresa, Rota, APIG_AIC, IG_AIC, LN_AIC) %>%
  pivot_longer(cols = c(APIG_AIC, IG_AIC, LN_AIC),
               names_to  = "Modelo",
               values_to = "AIC") %>%
  mutate(
    Modelo  = recode(Modelo,
                     APIG_AIC = "APIG",
                     IG_AIC   = "IG",
                     LN_AIC   = "Lognormal"),
    Empresa = factor(Empresa,
                     levels = comp_df$Empresa[order(comp_df$APIG_AIC)])
  )
 
p_aic <- ggplot(aic_long, aes(x = Empresa, y = AIC,
                               color = Modelo, group = Modelo)) +
  geom_line(linewidth = 0.5, alpha = 0.5) +
  geom_point(size = 2.5, alpha = 0.9) +
  coord_flip() +
  scale_color_manual(values = c(
    "APIG"      = "#185FA5",
    "IG"        = "#D85A30",
    "Lognormal" = "#3B6D11"
  )) +
  labs(
    title    = "Comparacao AIC — APIG vs Concorrentes",
    subtitle = "Menor AIC = melhor ajuste | Ordenado por AIC da APIG",
    x        = NULL,
    y        = "AIC",
    color    = "Modelo"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title       = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position  = "bottom"
  )
 
print(p_aic)
 
# --- 9b. Parametros APIG estimados — eta e alpha ---
param_df <- se_df %>%
  mutate(
    CI_mu_lo   = mu    - 1.96 * SE_mu,
    CI_mu_hi   = mu    + 1.96 * SE_mu,
    CI_eta_lo  = eta   - 1.96 * SE_eta,
    CI_eta_hi  = eta   + 1.96 * SE_eta,
    Empresa    = reorder(Empresa, eta)
  )

p_eta <- ggplot(param_df, aes(x=Empresa, y=eta)) +
  geom_point(size=2.5, color="#185FA5") +
  geom_errorbar(aes(ymin=CI_eta_lo, ymax=CI_eta_hi),
                width=0.3, color="#185FA5", alpha=0.6) +
  geom_hline(yintercept=0, linetype="dashed",
             color="#D85A30", linewidth=0.5) +
  geom_text(aes(label=sprintf("alpha=%.0f", alpha)),
            hjust=-0.15, size=2.5, color="gray40") +
  coord_flip() +
  labs(
    title    = "Parametro eta = log(alpha) — Estimativa e IC 95%",
    subtitle = "Linha vermelha: eta = 0 (alpha = 1, IG classica) | anotacoes: alpha = exp(eta)",
    x        = NULL,
    y        = "eta = log(alpha)"
  ) +
  theme_minimal(base_size=10) +
  theme(plot.title=element_text(face="bold"),
        panel.grid.minor=element_blank())

print(p_eta)
 
# --- 9c. Cramer-von Mises por empresa e modelo ---
cvm_long <- comp_df %>%
  select(Empresa, Rota, APIG_CVM, IG_CVM, LN_CVM) %>%
  pivot_longer(cols      = c(APIG_CVM, IG_CVM, LN_CVM),
               names_to  = "Modelo",
               values_to = "CVM") %>%
  mutate(
    Modelo  = recode(Modelo,
                     APIG_CVM = "APIG",
                     IG_CVM   = "IG",
                     LN_CVM   = "Lognormal"),
    Empresa = factor(Empresa,
                     levels = comp_df$Empresa[order(comp_df$APIG_CVM)])
  )

p_cvm <- ggplot(cvm_long, aes(x=Empresa, y=CVM, fill=Modelo)) +
  geom_col(position="dodge", alpha=0.85, width=0.7) +
  coord_flip() +
  scale_fill_manual(values=c(
    "APIG"      = "#185FA5",
    "IG"        = "#D85A30",
    "Lognormal" = "#3B6D11"
  )) +
  labs(
    title    = "Cramer-von Mises por Empresa e Modelo",
    subtitle = "Menor CvM = melhor aderencia empirica",
    x        = NULL,
    y        = "Cramer-von Mises",
    fill     = "Modelo"
  ) +
  theme_minimal(base_size=10) +
  theme(plot.title=element_text(face="bold"),
        panel.grid.minor=element_blank(),
        legend.position="bottom")

print(p_cvm)
ggsave("fig_cvm.pdf")

# --- 9d. Vuong z-statistic por empresa ---
vuong_long <- comp_df %>%
  select(Empresa, Vuong_z_LN, Vuong_z_IG) %>%
  pivot_longer(c(Vuong_z_LN, Vuong_z_IG),
               names_to  = "Comparacao",
               values_to = "z") %>%
  mutate(
    Comparacao = recode(Comparacao,
                        Vuong_z_LN = "APIG vs Lognormal",
                        Vuong_z_IG = "APIG vs IG"),
    Empresa    = reorder(Empresa, z),
    Sig        = ifelse(abs(z) > 1.96, "p < 0.05", "p >= 0.05")
  )

p_vuong <- ggplot(vuong_long, aes(x=Empresa, y=z, fill=Sig)) +
  geom_col(alpha=0.85, width=0.65) +
  geom_hline(yintercept= 1.96, linetype="dashed", color="#3B6D11", linewidth=0.5) +
  geom_hline(yintercept=-1.96, linetype="dashed", color="#D85A30", linewidth=0.5) +
  geom_hline(yintercept=0,     linetype="solid",  color="gray40",  linewidth=0.4) +
  facet_wrap(~ Comparacao) +
  coord_flip() +
  scale_fill_manual(values=c("p < 0.05"="#185FA5", "p >= 0.05"="#AABCCC")) +
  labs(
    title    = "Teste de Vuong — APIG vs Concorrentes",
    subtitle = "z > 1.96 (*): APIG significativamente melhor | linhas: +/- 1.96",
    x        = NULL,
    y        = "Estatistica z de Vuong",
    fill     = "Significancia"
  ) +
  theme_minimal(base_size=10) +
  theme(plot.title=element_text(face="bold"),
        panel.grid.minor=element_blank(),
        legend.position="bottom")

print(p_vuong)
ggsave("fig_vuong.pdf")
 
# --- 9d. PDF ajustada vs histograma (primeiras 6 empresas) ---
empresas_plot <- names(resultados_mle)[1:min(20, length(resultados_mle))]
 
pdf_df <- do.call(rbind, lapply(empresas_plot, function(nm) {
  r    <- resultados_mle[[nm]]
  x    <- losses_list[[nm]]
  xgrd <- seq(min(x) * 0.8, quantile(x, 0.995), length.out = 300)
 
  rows <- list()
 
  if (!is.null(r$apig)) {
    d_apig <- dapig(xgrd, r$apig$mu, r$apig$lambda, r$apig$alpha)
    rows[["APIG"]] <- data.frame(
      Empresa = nm, x = xgrd,
      densidade = d_apig, Modelo = "APIG")
  }
  if (!is.null(r$ig)) {
    d_ig <- dig(xgrd, r$ig$mu, r$ig$lambda)
    rows[["IG"]] <- data.frame(
      Empresa = nm, x = xgrd,
      densidade = d_ig, Modelo = "IG")
  }
  if (!is.null(r$lnorm)) {
    d_ln <- dlnorm(xgrd, r$lnorm$meanlog, r$lnorm$sdlog)
    rows[["LN"]] <- data.frame(
      Empresa = nm, x = xgrd,
      densidade = d_ln, Modelo = "Lognormal")
  }
  do.call(rbind, rows)
}))
 
hist_df <- do.call(rbind, lapply(empresas_plot, function(nm) {
  data.frame(Empresa = nm, x = losses_list[[nm]])
}))


head(hist_df)
head(pdf_df)
tail(pdf_df)

pdf_df2 <- subset(pdf_df, Modelo=="APIG")
tail(pdf_df2)

colnames(pdf_df2) <- c("Empresa","x","densidade","Model")

p_pdf <- ggplot() +
  geom_histogram(data = hist_df,
                 aes(x = x, y = after_stat(density)),
                 bins = 35, fill = "gray80",
                 color = "white", alpha = 0.7) +
  geom_line(data = pdf_df2,
            aes(x = x, y = densidade, color = Model),
            linewidth = 0.8) +
  facet_wrap(~Empresa, scales = "free", ncol = 4) +
#  scale_color_manual(values = c(
#    "APIG"      = "#FF0000",
#    "IG"        = "#48FF00"
#		"Lognormal" = "#00FFD8"
#  )) +
  labs(
    y        = "Density",
    color    = "Model"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    plot.title       = element_text(face = "bold", size = 11),
    strip.text       = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position  = "bottom"
  )
 
print(p_pdf)

ggsave("fig_pdf.pdf")

# ------------------------------------------------------------
# 10. Exportar para Etapa 4
# ------------------------------------------------------------
jse_data$mle         <- resultados_mle
jse_data$comparacao  <- comp_df
jse_data$params_se   <- se_df
 
# Funcoes necessarias na Etapa 4
jse_data$fn <- list(
  pig    = pig,
  dig    = dig,
  papig  = papig,
  dapig  = dapig,
  gof_apig = gof_apig
)
 

 
# ============================================================
# FRAMEWORK APIG - VaR e TVaR
# Etapa 4: Calculo de VaR e TVaR
# JSE Top 40 - 20 Maiores Empresas | 2020-2025
# ============================================================
# Prerequisito: jse_apig_data.rds atualizado pela Etapa 3
#
# Esta etapa calcula:
#   - VaR via inversao numerica da CDF APIG (uniroot)
#   - TVaR via integracao numerica (quadratura trapezoidal)
#   - IC 95% para VaR e TVaR via Delta Method
#   - Medidas derivadas: margem de seguranca, ratio TVaR/VaR
#   - Curvas VaR(p) e TVaR(p) para p em [0.90, 0.999]
#   - Comparacao VaR APIG vs IG vs Lognormal
# ============================================================


losses_list    <- jse_data$losses
resultados_mle <- jse_data$mle
se_df          <- jse_data$params_se
apig_pura      <- jse_data$apig_pura
apig_spliced   <- jse_data$apig_spliced
 

 
# ------------------------------------------------------------
# 2. Redefinir funcoes da APIG — parametrizacao unificada
# ------------------------------------------------------------

pig <- function(x, mu, lambda) {
  t1 <- pnorm(sqrt(lambda / x) * (x / mu - 1))
  t2 <- exp(2 * lambda / mu) * pnorm(-sqrt(lambda / x) * (x / mu + 1))
  pmin(pmax(t1 + t2, 1e-12), 1 - 1e-12)
}

dig <- function(x, mu, lambda) {
  pmax(sqrt(lambda / (2 * pi * x^3)) *
       exp(-lambda * (x - mu)^2 / (2 * mu^2 * x)), 1e-300)
}

# CDF em eta  [CORRIGIDA: (exp(eta F_IG)-1)/(exp(eta)-1)]
papig_l <- function(x, mu, lambda, eta) {
  Fbar <- 1 - pig(x, mu, lambda)
  (exp(-eta * Fbar) - exp(-eta)) / (-expm1(-eta))
}

sapig_l <- function(x, mu, lambda, eta) {
  Fbar <- 1 - pig(x, mu, lambda)
  -expm1(-eta * Fbar) / (-expm1(-eta))
}

u_apig_l <- function(p, eta) 1 + log(p + (1 - p) * exp(-eta)) / eta

# PDF em eta
dapig_l <- function(x, mu, lambda, eta) {
  Fbar       <- 1 - pig(x, mu, lambda)
  fx         <- dig(x, mu, lambda)
  norm_const <- if (eta > 500) 1 else (1 - exp(-eta))
  pmax((eta / norm_const) * exp(-eta * Fbar) * fx, 1e-300)
}

# Wrappers em alpha para compatibilidade
papig <- function(x, mu, lambda, alpha) papig_l(x, mu, lambda, log(alpha))
dapig <- function(x, mu, lambda, alpha) dapig_l(x, mu, lambda, log(alpha))

pig_lnorm <- function(x, meanlog, sdlog) plnorm(x, meanlog, sdlog)
 
# ------------------------------------------------------------
# 3. VaR via inversao numerica da CDF APIG
# ------------------------------------------------------------
# VaR_p = Q(p) = inf{x : F_APIG(x) >= p}
# Implementado via uniroot() com bracket automatico
 
var_apig <- function(p, mu, lambda, alpha,
                     tol = 1e-10, max_iter = 2000) {
  # Quantil APIG = quantil IG no nivel u = 1 + log(p+(1-p)e^-eta)/eta
  eta <- log(alpha)
  u   <- u_apig_l(p, eta)
  f   <- function(x) pig(x, mu, lambda) - u
  lo  <- 1e-8
  hi  <- mu * 20
  for (k in 1:100) {
    if (!is.na(f(hi)) && f(hi) > 0) break
    hi <- hi * 2
  }
  tryCatch(
    uniroot(f, c(lo, hi), tol = tol, maxiter = max_iter)$root,
    error = function(e) NA_real_
  )
}
 
# VaR para IG classica
var_ig <- function(p, mu, lambda, tol = 1e-10) {
  f  <- function(x) pig(x, mu, lambda) - p
  lo <- 1e-8; hi <- mu * 20
  for (k in 1:100) { if (!is.na(f(hi)) && f(hi) > 0) break; hi <- hi * 2 }
  tryCatch(uniroot(f, c(lo, hi), tol=tol, maxiter=2000)$root,
           error=function(e) NA_real_)
}
 
# VaR para Lognormal
var_lnorm <- function(p, meanlog, sdlog) {
  qlnorm(p, meanlog, sdlog)
}
 
# ------------------------------------------------------------
# 4. TVaR via integracao numerica
# ------------------------------------------------------------
# TVaR_p = (1/(1-p)) * integral_{VaR_p}^{inf} x * f_APIG(x) dx
#
# [REVISAO] Calculado pela integral da sobrevivencia (ver abaixo).
 
# TVaR_p = VaR_p + (1/(1-p)) * integral_{VaR_p}^{Inf} S(x) dx
# (integral da sobrevivencia ate o quantil 1-1e-9; erro de truncagem < 1e-9 x escala).
# Validacao cruzada: tvar_apig_quantis() (media dos quantis em (p,1)).
tvar_apig <- function(p, mu, lambda, alpha) {
  eta   <- log(alpha)
  var_p <- var_apig(p, mu, lambda, alpha)
  if (is.na(var_p)) return(NA_real_)
  S   <- function(x) sapig_l(x, mu, lambda, eta)
  val <- tryCatch(
    integrate(S, var_p, var_apig(1 - 1e-9, mu, lambda, alpha),
              subdivisions = 2000L, rel.tol = 1e-10)$value,
    error = function(e) NA_real_)
  var_p + val / (1 - p)
}

# Validacao independente: ES = (1/(1-p)) int_p^1 Q(v) dv
tvar_apig_quantis <- function(p, mu, lambda, alpha) {
  Q <- function(v) vapply(v, var_apig, numeric(1), mu = mu,
                          lambda = lambda, alpha = alpha)
  tryCatch(integrate(Q, p, 1, subdivisions = 2000L,
                     rel.tol = 1e-8)$value / (1 - p),
           error = function(e) NA_real_)
}
 
# TVaR para IG
tvar_ig <- function(p, mu, lambda) {
  var_p <- var_ig(p, mu, lambda)
  if (is.na(var_p)) return(NA_real_)
  up  <- var_ig(1 - 1e-9, mu, lambda)
  val <- tryCatch(integrate(function(x) 1 - pig(x, mu, lambda), var_p, up,
                            subdivisions = 2000L, rel.tol = 1e-10)$value,
                  error = function(e) NA_real_)
  var_p + val / (1 - p)
}
 
# TVaR para Lognormal (formula semi-analitica)
tvar_lnorm <- function(p, meanlog, sdlog) {
  var_p <- qlnorm(p, meanlog, sdlog)
  mu_ln <- exp(meanlog + sdlog^2 / 2)
  mu_ln * (1 - pnorm((log(var_p) - meanlog - sdlog^2) / sdlog)) / (1 - p)
}
 
# ------------------------------------------------------------
# 5. IC para VaR via Delta Method — propagacao em eta
# ------------------------------------------------------------
# Parametros internos: (mu, lambda, eta) onde alpha = exp(eta)
# Gradiente de VaR em relacao a eta: perturbacao em eta => alpha = exp(eta+h)

var_ic_delta <- function(p, mu, lambda, alpha,
                         se_mu, se_lambda, se_eta,
                         level = 0.95, h = 1e-5) {
  eta  <- log(alpha)
  var0 <- var_apig(p, mu, lambda, alpha)
  if (is.na(var0)) return(list(var=NA, lo=NA, hi=NA, se=NA))

  # Gradiente numerico central em (mu, lambda, eta)
  g_mu     <- (var_apig(p, mu+h, lambda, alpha) -
               var_apig(p, mu-h, lambda, alpha)) / (2*h)
  g_lambda <- (var_apig(p, mu, lambda+h, alpha) -
               var_apig(p, mu, lambda-h, alpha)) / (2*h)
  g_eta    <- (var_apig(p, mu, lambda, exp(eta+h)) -
               var_apig(p, mu, lambda, exp(eta-h))) / (2*h)

  grad    <- c(g_mu, g_lambda, g_eta)
  var_var <- sum((grad * c(se_mu, se_lambda, se_eta))^2)
  se_var  <- sqrt(max(var_var, 0))

  z <- qnorm((1 + level) / 2)
  list(var=var0, lo=var0-z*se_var, hi=var0+z*se_var, se=se_var)
}

# IC para TVaR
tvar_ic_delta <- function(p, mu, lambda, alpha,
                           se_mu, se_lambda, se_eta,
                           level = 0.95, h = 1e-5) {
  eta   <- log(alpha)
  tvar0 <- tvar_apig(p, mu, lambda, alpha)
  if (is.na(tvar0)) return(list(tvar=NA, lo=NA, hi=NA, se=NA))

  g_mu     <- (tvar_apig(p, mu+h, lambda, alpha) -
               tvar_apig(p, mu-h, lambda, alpha)) / (2*h)
  g_lambda <- (tvar_apig(p, mu, lambda+h, alpha) -
               tvar_apig(p, mu, lambda-h, alpha)) / (2*h)
  g_eta    <- (tvar_apig(p, mu, lambda, exp(eta+h)) -
               tvar_apig(p, mu, lambda, exp(eta-h))) / (2*h)

  grad     <- c(g_mu, g_lambda, g_eta)
  var_tvar <- sum((grad * c(se_mu, se_lambda, se_eta))^2)
  se_tvar  <- sqrt(max(var_tvar, 0))

  z <- qnorm((1 + level) / 2)
  list(tvar=tvar0, lo=tvar0-z*se_tvar, hi=tvar0+z*se_tvar, se=se_tvar)
}
 
# ------------------------------------------------------------
# 6. Niveis regulatorios e calculos por empresa
# ------------------------------------------------------------
# Niveis de confianca padrao na gestao de risco:
#   95%  - referencia interna geral
#   99%  - Basileia III (risco de mercado)
#   99.5%- Solvencia II (capital de solvencia)
 
prob_levels <- c(0.90, 0.95, 0.99, 0.995)
 

# CALCULANDO VaR e TVaR POR EMPRESA


 
resultados_risco <- list()
 
for (nm in names(resultados_mle)) {
  r <- resultados_mle[[nm]]
  a <- r$apig
  i <- r$ig
  l <- r$lnorm
 
  if (is.null(a)) {
    cat(sprintf("  [SKIP] %s — MLE APIG indisponivel\n", nm))
    next
  }
 
  # Buscar SE do objeto params_se
  se_row <- se_df[se_df$Empresa == nm, ]
  se_mu  <- ifelse(nrow(se_row)>0, se_row$SE_mu[1],    0.001)
  se_la  <- ifelse(nrow(se_row)>0, se_row$SE_lambda[1],0.001)
  se_eta <- ifelse(nrow(se_row)>0, se_row$SE_eta[1],   0.1  )

  cat(sprintf("Calculando: %s | mu=%.4f lambda=%.4f eta=%.4f alpha=%.2f\n",
              nm, a$mu, a$lambda, a$eta, a$alpha))

  medidas <- lapply(prob_levels, function(p) {
    # VaR
    var_a  <- var_apig(p, a$mu, a$lambda, a$alpha)
    var_i  <- if (!is.null(i)) var_ig(p, i$mu, i$lambda)        else NA
    var_l  <- if (!is.null(l)) var_lnorm(p, l$meanlog, l$sdlog) else NA

    # TVaR
    tvar_a <- tvar_apig(p, a$mu, a$lambda, a$alpha)
    tvar_i <- if (!is.null(i)) tvar_ig(p, i$mu, i$lambda)       else NA
    tvar_l <- if (!is.null(l)) tvar_lnorm(p, l$meanlog, l$sdlog)else NA

    # IC via Delta Method em eta
    ic_var  <- var_ic_delta(p,  a$mu, a$lambda, a$alpha, se_mu, se_la, se_eta)
    ic_tvar <- tvar_ic_delta(p, a$mu, a$lambda, a$alpha, se_mu, se_la, se_eta)

    # Medidas derivadas
    margem <- tvar_a - var_a
    ratio  <- tvar_a / var_a

    list(
      p=p,
      VaR_APIG=var_a,  TVaR_APIG=tvar_a,
      VaR_IG=var_i,    TVaR_IG=tvar_i,
      VaR_LN=var_l,    TVaR_LN=tvar_l,
      VaR_lo=ic_var$lo,   VaR_hi=ic_var$hi,
      TVaR_lo=ic_tvar$lo, TVaR_hi=ic_tvar$hi,
      SE_VaR=ic_var$se,   SE_TVaR=ic_tvar$se,
      Margem=margem, Ratio_TVaR_VaR=ratio
    )
  })
 
  resultados_risco[[nm]] <- list(
    nome    = nm,
    params  = a,
    rota    = r$rota,
    medidas = medidas
  )
}
 
 
# ------------------------------------------------------------
# 7. Tabela resumo principal
# ------------------------------------------------------------
tabela_risco <- do.call(rbind, lapply(resultados_risco, function(r) {
  do.call(rbind, lapply(r$medidas, function(m) {
    data.frame(
      Empresa        = r$nome,
      Rota           = r$rota,
      p              = m$p,
      VaR_APIG       = round(m$VaR_APIG,  5),
      VaR_IC_lo      = round(m$VaR_lo,    5),
      VaR_IC_hi      = round(m$VaR_hi,    5),
      TVaR_APIG      = round(m$TVaR_APIG, 5),
      TVaR_IC_lo     = round(m$TVaR_lo,   5),
      TVaR_IC_hi     = round(m$TVaR_hi,   5),
      Margem         = round(m$Margem,    5),
      Ratio_TVaR_VaR = round(m$Ratio_TVaR_VaR, 4),
      VaR_IG         = round(m$VaR_IG,    5),
      TVaR_IG        = round(m$TVaR_IG,   5),
      VaR_LN         = round(m$VaR_LN,    5),
      TVaR_LN        = round(m$TVaR_LN,   5),
      stringsAsFactors = FALSE
    )
  }))
}))
 
rownames(tabela_risco) <- NULL

cat("\n========================================\n")
cat("TABELA DE RISCO — VaR e TVaR APIG\n")
cat("========================================\n")
print(tabela_risco[, c("Empresa","p","VaR_APIG","VaR_IC_lo","VaR_IC_hi",
                        "TVaR_APIG","TVaR_IC_lo","TVaR_IC_hi",
                        "Margem","Ratio_TVaR_VaR")],
      row.names = FALSE, digits = 5)
 
# Tabela comparativa: APIG vs IG vs LN em p=0.99
cat("\n--- Comparacao VaR p=0.99: APIG vs IG vs Lognormal ---\n")
comp99 <- tabela_risco[tabela_risco$p == 0.99,
                       c("Empresa","VaR_APIG","VaR_IG","VaR_LN",
                         "TVaR_APIG","TVaR_IG","TVaR_LN")]
print(comp99, row.names = FALSE, digits = 5)
 
# ------------------------------------------------------------
# 8. Curvas VaR(p) e TVaR(p)
# ------------------------------------------------------------
# Gerar curvas para p em [0.90, 0.999] — todas as empresas
 
p_curve <- seq(0.90, 0.999, by = 0.005)
 
cat("\nGerando curvas VaR(p) e TVaR(p)...\n")
 
curvas_df <- do.call(rbind, lapply(names(resultados_risco), function(nm) {
  r <- resultados_risco[[nm]]
  a <- r$params
  do.call(rbind, lapply(p_curve, function(p) {
    data.frame(
      Empresa = nm,
      Rota    = r$rota,
      p       = p,
      VaR     = var_apig(p, a$mu, a$lambda, a$alpha),
      TVaR    = tvar_apig(p, a$mu, a$lambda, a$alpha)
    )
  }))
}))
 
# ------------------------------------------------------------
# 9. Visualizacoes
# ------------------------------------------------------------
 
# --- 9a. VaR e TVaR por empresa (p = 0.95 e 0.99) ---
risco_long <- tabela_risco %>%
  filter(p %in% c(0.95, 0.99)) %>%
  mutate(p_label = paste0("p = ", p)) %>%
  select(Empresa, p_label, VaR_APIG, TVaR_APIG) %>%
  pivot_longer(c(VaR_APIG, TVaR_APIG),
               names_to  = "Medida",
               values_to = "Valor") %>%
  mutate(
    Medida  = recode(Medida, VaR_APIG="VaR", TVaR_APIG="TVaR"),
    Empresa = reorder(Empresa, Valor)
  )
 
p_bar <- ggplot(risco_long,
                aes(x = Empresa, y = Valor, fill = Medida)) +
  geom_col(position = "dodge", alpha = 0.85, width = 0.65) +
  facet_wrap(~p_label, scales = "free_x") +
  coord_flip() +
  scale_fill_manual(values = c("VaR"="#185FA5", "TVaR"="#D85A30")) +
  labs(
    title    = "VaR e TVaR APIG por Empresa",
    subtitle = "Niveis de confianca 95% e 99%",
    x        = NULL, y = "Perda", fill = "Medida"
  ) +
  theme_minimal(base_size = 10) +
  theme(plot.title=element_text(face="bold"),
        panel.grid.minor=element_blank(),
        legend.position="bottom")
 
print(p_bar)
 
# --- 9b. IC 95% para VaR (p=0.99) ---
ic_df <- tabela_risco %>%
  filter(p == 0.99) %>%
  mutate(Empresa = reorder(Empresa, VaR_APIG))


head(ic_df)


p_ic <- ggplot(ic_df, aes(x = Empresa, y = VaR_APIG, color = Rota)) +
  geom_point(size = 2.5) +
  geom_errorbar(aes(ymin = VaR_IC_lo, ymax = VaR_IC_hi),
                width = 0.4, alpha = 0.7) +
  coord_flip() +
  scale_color_manual(values = c(
    "APIG Pure"        = "#185FA5",
    "Spliced APIG+GPD" = "#D85A30",
    "Revisar"          = "#888780"
  )) +
  labs(
    title    = "VaR 99% APIG and CI 95%",
    x        = NULL, y = "VaR 99%", color = "Rota"
  ) +
  theme_minimal(base_size = 10) +
  theme(plot.title=element_text(face="bold"),
        panel.grid.minor=element_blank(),
        legend.position="bottom")
 
print(p_ic)

ggsave("p_ic.pdf")
 
# --- 9c. Curvas VaR(p) por empresa ---
p_curva_var <- ggplot(curvas_df,
                      aes(x = p, y = VaR, color = Empresa, group = Empresa)) +
  geom_line(linewidth = 0.7, alpha = 0.8) +
  geom_vline(xintercept = c(0.95, 0.99, 0.995),
             linetype = "dashed", color = "gray60", linewidth = 0.4) +
  scale_x_continuous(breaks = c(0.90, 0.95, 0.99, 0.995),
                     labels = c("90%","95%","99%","99.5%")) +
  labs(
    title    = "Curva VaR(p) — APIG por Empresa",
    subtitle = "Linhas verticais: niveis regulatorios 95%, 99%, 99.5%",
    x        = "Nivel de confianca (p)",
    y        = "VaR",
    color    = "Empresa"
  ) +
  theme_minimal(base_size = 10) +
  theme(plot.title=element_text(face="bold"),
        panel.grid.minor=element_blank(),
        legend.position="right",
        legend.text=element_text(size=8))
 
print(p_curva_var)
 
# --- 9d. Curvas TVaR(p) por empresa ---
p_curva_tvar <- ggplot(curvas_df,
                       aes(x = p, y = TVaR, color = Empresa, group = Empresa)) +
  geom_line(linewidth = 0.7, alpha = 0.8) +
  geom_vline(xintercept = c(0.95, 0.99, 0.995),
             linetype = "dashed", color = "gray60", linewidth = 0.4) +
  scale_x_continuous(breaks = c(0.90, 0.95, 0.99, 0.995),
                     labels = c("90%","95%","99%","99.5%")) +
  labs(
    title    = "Curva TVaR(p) — APIG por Empresa",
    subtitle = "Linhas verticais: niveis regulatorios 95%, 99%, 99.5%",
    x        = "Nivel de confianca (p)",
    y        = "TVaR (Expected Shortfall)",
    color    = "Empresa"
  ) +
  theme_minimal(base_size = 10) +
  theme(plot.title=element_text(face="bold"),
        panel.grid.minor=element_blank(),
        legend.position="right",
        legend.text=element_text(size=8))
 
print(p_curva_tvar)
 
# --- 9e. Ratio TVaR/VaR por empresa (p=0.99) ---
ratio_df <- tabela_risco %>%
  filter(p == 0.99) %>%
  mutate(Empresa = reorder(Empresa, Ratio_TVaR_VaR))
 
p_ratio <- ggplot(ratio_df, aes(x = Empresa, y = Ratio_TVaR_VaR, fill = Rota)) +
  geom_col(alpha = 0.85, width = 0.65) +
  geom_hline(yintercept = 1, linetype = "dashed",
             color = "gray40", linewidth = 0.5) +
  geom_text(aes(label = round(Ratio_TVaR_VaR, 3)),
            hjust = -0.1, size = 3, color = "gray30") +
  coord_flip(clip = "off") +
  scale_fill_manual(values = c(
    "APIG Pure"        = "#185FA5",
    "Spliced APIG+GPD" = "#D85A30",
    "Revisar"          = "#888780"
  )) +
  labs(
    title    = "Ratio TVaR/VaR por Empresa (p = 99%)",
    subtitle = "Indica o peso da cauda alem do VaR",
    x        = NULL, y = "TVaR / VaR", fill = "Rota"
  ) +
  theme_minimal(base_size = 10) +
  theme(plot.title=element_text(face="bold"),
        panel.grid.minor=element_blank(),
        legend.position="bottom")
 
print(p_ratio)
 
# --- 9f. Comparacao VaR 99%: APIG vs IG vs Lognormal ---
comp_long <- comp99 %>%
  pivot_longer(c(VaR_APIG, VaR_IG, VaR_LN),
               names_to="Modelo", values_to="VaR") %>%
  mutate(
    Modelo  = recode(Modelo,
                     VaR_APIG="APIG", VaR_IG="IG", VaR_LN="Lognormal"),
    Empresa = reorder(Empresa, VaR)
  )
 
p_comp <- ggplot(comp_long,
                 aes(x = Empresa, y = VaR, color = Modelo, group = Modelo)) +
  geom_line(linewidth = 0.5, alpha = 0.5) +
  geom_point(size = 2.5, alpha = 0.9) +
  coord_flip() +
  scale_color_manual(values = c(
    "APIG"      = "#185FA5",
    "IG"        = "#D85A30",
    "Lognormal" = "#3B6D11"
  )) +
  labs(
    title    = "Comparacao VaR 99% — APIG vs IG vs Lognormal",
    subtitle = "Diferenca reflete impacto da parametrizacao da cauda",
    x        = NULL, y = "VaR 99%", color = "Modelo"
  ) +
  theme_minimal(base_size = 10) +
  theme(plot.title=element_text(face="bold"),
        panel.grid.minor=element_blank(),
        legend.position="bottom")
 
print(p_comp)
 
# ------------------------------------------------------------
# 10. Tabela de risco regulatorio resumida
# ------------------------------------------------------------
cat("\n========================================\n")
cat("RESUMO REGULATORIO — VaR E TVaR\n")
cat("========================================\n")
 
reg_summary <- tabela_risco %>%
  filter(p %in% c(0.95, 0.99, 0.995)) %>%
  mutate(
    p_label = case_when(
      p == 0.95  ~ "VaR/TVaR 95%",
      p == 0.99  ~ "VaR/TVaR 99%",
      p == 0.995 ~ "VaR/TVaR 99.5%"
    ),
    VaR_str  = sprintf("%.5f [%.5f, %.5f]", VaR_APIG, VaR_IC_lo, VaR_IC_hi),
    TVaR_str = sprintf("%.5f [%.5f, %.5f]", TVaR_APIG, TVaR_IC_lo, TVaR_IC_hi)
  ) %>%
  select(Empresa, p_label, VaR_str, TVaR_str, Ratio_TVaR_VaR)
 

print(reg_summary, row.names = FALSE)
 
# ------------------------------------------------------------
# 11. Exportar para Etapa 5 (Validacao)
# ------------------------------------------------------------
jse_data$risco      <- resultados_risco
jse_data$tabela_var <- tabela_risco
jse_data$curvas     <- curvas_df
 
# Salvar funcoes de risco para Etapa 5
jse_data$fn_risco <- list(
  var_apig       = var_apig,
  tvar_apig      = tvar_apig,
  var_ig         = var_ig,
  tvar_ig        = tvar_ig,
  var_lnorm      = var_lnorm,
  tvar_lnorm     = tvar_lnorm,
  var_ic_delta   = var_ic_delta,
  tvar_ic_delta  = tvar_ic_delta,
  pig = pig, dig = dig, papig = papig, dapig = dapig
)
 

 losses_list    <- jse_data$losses
resultados_mle <- jse_data$mle
tabela_var     <- jse_data$tabela_var
se_df          <- jse_data$params_se
 

 
# ------------------------------------------------------------
# 2. Redefinir funcoes base — parametrizacao unificada
# ------------------------------------------------------------
pig <- function(x, mu, lambda) {
  t1 <- pnorm(sqrt(lambda / x) * (x / mu - 1))
  t2 <- exp(2 * lambda / mu) * pnorm(-sqrt(lambda / x) * (x / mu + 1))
  pmin(pmax(t1 + t2, 1e-12), 1 - 1e-12)
}

dig <- function(x, mu, lambda) {
  pmax(sqrt(lambda / (2 * pi * x^3)) *
       exp(-lambda * (x - mu)^2 / (2 * mu^2 * x)), 1e-300)
}

# CDF CORRIGIDA: (exp(eta F_IG)-1)/(exp(eta)-1)
papig_l <- function(x, mu, lambda, eta) {
  Fbar <- 1 - pig(x, mu, lambda)
  (exp(-eta * Fbar) - exp(-eta)) / (-expm1(-eta))
}

sapig_l <- function(x, mu, lambda, eta) {
  Fbar <- 1 - pig(x, mu, lambda)
  -expm1(-eta * Fbar) / (-expm1(-eta))
}

u_apig_l <- function(p, eta) 1 + log(p + (1 - p) * exp(-eta)) / eta

dapig_l <- function(x, mu, lambda, eta) {
  Fbar       <- 1 - pig(x, mu, lambda)
  fx         <- dig(x, mu, lambda)
  norm_const <- if (eta > 500) 1 else (1 - exp(-eta))
  pmax((eta / norm_const) * exp(-eta * Fbar) * fx, 1e-300)
}

papig <- function(x, mu, lambda, alpha) papig_l(x, mu, lambda, log(alpha))
dapig <- function(x, mu, lambda, alpha) dapig_l(x, mu, lambda, log(alpha))
 
var_apig <- function(p, mu, lambda, alpha, tol = 1e-10) {
  eta <- log(alpha)
  u   <- u_apig_l(p, eta)
  f   <- function(x) pig(x, mu, lambda) - u
  lo <- 1e-8; hi <- mu * 20
  for (k in 1:100) {
    if (!is.na(f(hi)) && f(hi) > 0) break
    hi <- hi * 2
  }
  tryCatch(uniroot(f, c(lo, hi), tol = tol, maxiter = 2000)$root,
           error = function(e) NA_real_)
}
 
tvar_apig <- function(p, mu, lambda, alpha) {
  eta   <- log(alpha)
  var_p <- var_apig(p, mu, lambda, alpha)
  if (is.na(var_p)) return(NA_real_)
  val <- tryCatch(
    integrate(function(x) sapig_l(x, mu, lambda, eta), var_p,
              var_apig(1 - 1e-9, mu, lambda, alpha),
              subdivisions = 2000L, rel.tol = 1e-10)$value,
    error = function(e) NA_real_)
  var_p + val / (1 - p)
}
 
# ------------------------------------------------------------
# 3. Teste de Kupiec (cobertura incondicional)
# ------------------------------------------------------------
kupiec_test <- function(violations, n, p) {
  x   <- sum(as.integer(violations))
  T   <- as.integer(n)
  p_h <- 1 - p
  p_e <- x / T
 
  if (x == 0 || x == T) {
    return(list(stat=NA, pvalue=NA, violations=x, n=T,
                viol_rate=p_e, expected_rate=p_h,
                result="Inconclusivo"))
  }
 
  LR_uc <- -2 * (
    x * log(p_h) + (T - x) * log(1 - p_h) -
    x * log(p_e) - (T - x) * log(1 - p_e)
  )
 
  pval <- pchisq(LR_uc, df = 1, lower.tail = FALSE)
 
  list(stat=LR_uc, pvalue=pval, violations=x, n=T,
       viol_rate=p_e, expected_rate=p_h,
       result=ifelse(pval > 0.05, "OK", "FALHA"))
}
 
# ------------------------------------------------------------
# 4. Teste de Christoffersen (cobertura condicional)
# ------------------------------------------------------------
christoffersen_test <- function(violations, n, p) {
  x <- as.integer(violations)
  T <- as.integer(n)
 
  T00 <- sum((1-x[-T]) * (1-x[-1]))
  T01 <- sum((1-x[-T]) *    x[-1] )
  T10 <- sum(   x[-T]  * (1-x[-1]))
  T11 <- sum(   x[-T]  *    x[-1] )
 
  pi01 <- ifelse(T00+T01>0, T01/(T00+T01), 0)
  pi11 <- ifelse(T10+T11>0, T11/(T10+T11), 0)
  pi   <- (T01+T11) / T
 
  if (pi==0||pi==1||pi01==0||pi01==1||pi11==0||pi11==1) {
    LR_ind <- NA
  } else {
    LR_ind <- -2*(
      (T00+T10)*log(1-pi) + (T01+T11)*log(pi) -
       T00*log(1-pi01)    -  T01*log(pi01) -
       T10*log(1-pi11)    -  T11*log(pi11)
    )
  }
 
  kup   <- kupiec_test(violations, n, p)
  LR_uc <- kup$stat
  LR_cc <- if (!is.na(LR_ind) && !is.na(LR_uc)) LR_uc + LR_ind else NA
  pval  <- if (!is.na(LR_cc)) pchisq(LR_cc, df=2, lower.tail=FALSE) else NA
 
  list(LR_uc=LR_uc, LR_ind=LR_ind, LR_cc=LR_cc, pvalue=pval,
       pi01=pi01, pi11=pi11, viol=sum(x),
       result=ifelse(is.na(pval),"Inconclusivo",
                     ifelse(pval>0.05,"OK","FALHA")))
}
 
# ------------------------------------------------------------
# 5. Bootstrap Hold-out (validacao cruzada 80/20)
# ------------------------------------------------------------
# Versao rapida do estimador unificado para bootstrap
# [REVISAO v2] mesmo solver e mesma verossimilhanca do estimador principal
# (eta com qualquer sinal; sem SE, pois o bootstrap so usa as estimativas)
solve_eta_fast <- function(mu, lambda, x) solve_eta(mu, lambda, x)

loglik_unified_fast <- function(par, x) {
  mu <- par[1]; lambda <- par[2]
  if (mu <= 0 || lambda <= 0) return(1e10)
  eta <- tryCatch(solve_eta(mu, lambda, x), error = function(e) NA_real_)
  if (is.na(eta)) return(1e10)
  ll <- loglik_apig_l(mu, lambda, eta, x)
  if (!is.finite(ll)) return(1e10)
  -ll
}

apig_mle_fast <- function(x) {
  mu0 <- mean(x)
  la0 <- mu0^3 / var(x)
  if (!is.finite(la0) || la0 <= 0) la0 <- mu0

  opt <- tryCatch(
    optim(c(mu0, la0), loglik_unified_fast, x=x,
          method="L-BFGS-B", lower=c(1e-6, 1e-6),
          control=list(maxit=5000, factr=1e-12)),
    error=function(e) NULL
  )
  if (is.null(opt)) return(NULL)

  mu_hat  <- opt$par[1]
  la_hat  <- opt$par[2]
  eta_hat <- tryCatch(solve_eta_fast(mu_hat, la_hat, x), error=function(e) NA)
  if (is.na(eta_hat)) return(NULL)

  list(mu=mu_hat, lambda=la_hat, eta=eta_hat, alpha=exp(eta_hat))
}
 
bootstrap_holdout <- function(x, p=0.99, B=200, frac_test=0.20) {
  n      <- length(x)
  n_test <- floor(n * frac_test)
  rates  <- numeric(B)
 
  for (b in 1:B) {
    idx_test  <- sample(n, n_test)
    idx_train <- setdiff(seq_len(n), idx_test)
    fit <- tryCatch(apig_mle_fast(x[idx_train]), error=function(e) NULL)
    if (is.null(fit)) { rates[b] <- NA; next }
    var_p    <- var_apig(p, fit$mu, fit$lambda, fit$alpha)
    rates[b] <- if (is.na(var_p)) NA else mean(x[idx_test] > var_p)
  }
 
  rates <- rates[!is.na(rates)]
  list(
    mean_viol = mean(rates),
    sd_viol   = sd(rates),
    expected  = 1 - p,
    bias      = mean(rates) - (1 - p),
    rmse      = sqrt(mean((rates - (1-p))^2)),
    B_used    = length(rates),
    ci_lo     = quantile(rates, 0.025),
    ci_hi     = quantile(rates, 0.975)
  )
}
 
# ------------------------------------------------------------
# 6. Teste McNeil-Frey (adequacao do TVaR)
# ------------------------------------------------------------
mcneil_frey_test <- function(x, var_p, tvar_p) {
  exc   <- x[x > var_p] - var_p
  n_exc <- length(exc)
 
  if (n_exc < 3) {
    return(list(stat=NA, pvalue=NA, n_exc=n_exc,
                obs_excess=NA, exp_excess=NA, result="Insuficiente"))
  }
 
  mu_obs  <- mean(exc)
  se_obs  <- sd(exc) / sqrt(n_exc)
  exp_exc <- tvar_p - var_p
  t_stat  <- (mu_obs - exp_exc) / se_obs
  pval    <- 2 * pt(abs(t_stat), df=n_exc-1, lower.tail=FALSE)
 
  list(stat=t_stat, pvalue=pval, n_exc=n_exc,
       obs_excess=mu_obs, exp_excess=exp_exc,
       result=ifelse(pval > 0.05, "OK", "FALHA"))
}
 
# ------------------------------------------------------------
# 7. Sensibilidade e elasticidade — em eta = log(alpha)
# ------------------------------------------------------------
sensitivity_var <- function(mu, lambda, eta, p = 0.99,
                             delta = seq(-0.30, 0.30, by = 0.10)) {
  alpha <- exp(eta)
  var0  <- var_apig(p, mu, lambda, alpha)

  data.frame(
    delta     = delta,
    pct_delta = delta * 100,
    pct_mu    = round(sapply(delta, function(d) {
      v <- var_apig(p, mu*(1+d), lambda, alpha)
      (v - var0)/var0 * 100 }), 3),
    pct_la    = round(sapply(delta, function(d) {
      v <- var_apig(p, mu, lambda*(1+d), alpha)
      (v - var0)/var0 * 100 }), 3),
    pct_eta   = round(sapply(delta, function(d) {
      eta_new   <- eta * (1 + d)
      alpha_new <- exp(eta_new)
      v <- var_apig(p, mu, lambda, alpha_new)
      (v - var0)/var0 * 100 }), 3)
  )
}

elasticity_var <- function(mu, lambda, eta, p = 0.99, h = 0.01) {
  alpha <- exp(eta)
  var0  <- var_apig(p, mu, lambda, alpha)

  e_mu <- (var_apig(p, mu*(1+h), lambda, alpha) -
           var_apig(p, mu*(1-h), lambda, alpha)) / (2*h*var0) * (mu/var0)

  e_la <- (var_apig(p, mu, lambda*(1+h), alpha) -
           var_apig(p, mu, lambda*(1-h), alpha)) / (2*h*var0) * (lambda/var0)

  # Elasticidade em eta: perturbacao em eta => exp(eta) muda
  v_hi <- tryCatch(var_apig(p, mu, lambda, exp(eta*(1+h))), error=function(e) NA)
  v_lo <- tryCatch(var_apig(p, mu, lambda, exp(eta*(1-h))), error=function(e) NA)
  e_eta <- if (is.na(v_hi) || is.na(v_lo)) NA
           else (v_hi - v_lo) / (2*h*var0) * (eta/var0)

  list(e_mu=e_mu, e_lambda=e_la, e_eta=e_eta)
}
 
# ------------------------------------------------------------
# 8. Loop principal de validacao
# ------------------------------------------------------------
prob_levels <- c(0.90, 0.95, 0.99, 0.995)
B_bootstrap <- 200
 

cat("VALIDACAO E BACKTESTING POR EMPRESA\n")

 
resultados_val <- list()
 
for (nm in names(resultados_mle)) {
  r <- resultados_mle[[nm]]
  a <- r$apig
  if (is.null(a)) next
 
  x <- losses_list[[nm]]
  cat(sprintf("Validando: %s (n=%d)...\n", nm, length(x)))
 
  # Kupiec e Christoffersen
  testes_kup <- list()
  testes_cc  <- list()
  for (p in prob_levels) {
    var_p <- var_apig(p, a$mu, a$lambda, a$alpha)
    viols <- as.integer(x > var_p)
    kup   <- kupiec_test(viols, length(x), p)
    cc    <- christoffersen_test(viols, length(x), p)
    testes_kup[[as.character(p)]] <- kup
    testes_cc[[as.character(p)]]  <- cc
    cat(sprintf("  p=%.3f | Viol=%d/%d | Kupiec: %s | CC: %s\n",
                p, kup$violations, length(x), kup$result, cc$result))
  }
 
  # Bootstrap hold-out (p=0.99)
  cat(sprintf("  Bootstrap hold-out (B=%d)...\n", B_bootstrap))
  bho <- tryCatch(
    bootstrap_holdout(x, p=0.99, B=B_bootstrap, frac_test=0.20),
    error=function(e) NULL
  )
 
  # McNeil-Frey
  mf_tests <- list()
  for (p in c(0.90, 0.95)) {
    var_p  <- var_apig(p, a$mu, a$lambda, a$alpha)
    tvar_p <- tvar_apig(p, a$mu, a$lambda, a$alpha)
    mf_tests[[as.character(p)]] <- mcneil_frey_test(x, var_p, tvar_p)
  }
 
  # Sensibilidade e elasticidade em eta
  sens <- sensitivity_var(a$mu, a$lambda, a$eta, p=0.99)
  elas <- elasticity_var(a$mu, a$lambda, a$eta, p=0.99)
 
  resultados_val[[nm]] <- list(
    nome=nm, n=length(x), params=a, rota=r$rota,
    kupiec=testes_kup, cc=testes_cc,
    bootstrap=bho, mcneil=mf_tests,
    sensit=sens, elasticity=elas
  )
}
 
# ------------------------------------------------------------
# 9. Tabelas de resultados
# ------------------------------------------------------------
 
# Kupiec
tabela_kupiec <- do.call(rbind, lapply(resultados_val, function(r) {
  do.call(rbind, lapply(names(r$kupiec), function(pn) {
    k <- r$kupiec[[pn]]
    data.frame(Empresa=r$nome, p=as.numeric(pn), N=k$n,
               Violacoes=k$violations, Taxa_obs=round(k$viol_rate,4),
               Taxa_esp=round(k$expected_rate,4),
               LR_uc=round(k$stat,4), pvalue=round(k$pvalue,4),
               Resultado=k$result, stringsAsFactors=FALSE)
  }))
}))
rownames(tabela_kupiec) <- NULL
 
cat("\n========================================\n")
cat("TESTE DE KUPIEC — COBERTURA INCONDICIONAL\n")
cat("========================================\n")
print(tabela_kupiec, row.names=FALSE)
 
# Bootstrap
tabela_bho <- do.call(rbind, lapply(resultados_val, function(r) {
  b <- r$bootstrap; if (is.null(b)) return(NULL)
  data.frame(Empresa=r$nome, Esperado=round(b$expected,4),
             Media_obs=round(b$mean_viol,4), SD=round(b$sd_viol,4),
             Bias=round(b$bias,4), RMSE=round(b$rmse,4),
             IC_lo=round(b$ci_lo,4), IC_hi=round(b$ci_hi,4),
             B_usado=b$B_used,
             Resultado=ifelse(abs(b$bias)<0.005,"OK","REVISAR"),
             stringsAsFactors=FALSE)
}))
rownames(tabela_bho) <- NULL
 
cat("\n========================================\n")
cat("BOOTSTRAP HOLD-OUT (80/20) — p = 0.99\n")
cat("========================================\n")
print(tabela_bho, row.names=FALSE)
 
# McNeil-Frey
tabela_mf <- do.call(rbind, lapply(resultados_val, function(r) {
  do.call(rbind, lapply(names(r$mcneil), function(pn) {
    m <- r$mcneil[[pn]]
    data.frame(Empresa=r$nome, p=as.numeric(pn), N_exc=m$n_exc,
               Exc_obs=round(m$obs_excess,5),
               Exc_esp=round(m$exp_excess,5),
               t_stat=round(m$stat,4),
               pvalue=round(m$pvalue,4),
               Resultado=m$result, stringsAsFactors=FALSE)
  }))
}))
rownames(tabela_mf) <- NULL
 
cat("\n========================================\n")
cat("TESTE McNEIL-FREY — ADEQUACAO DO TVaR\n")
cat("========================================\n")
print(tabela_mf, row.names=FALSE)
 
# Elasticidades
tabela_elas <- do.call(rbind, lapply(resultados_val, function(r) {
  e <- r$elasticity
  data.frame(Empresa  = r$nome,
             e_mu     = round(e$e_mu,     4),
             e_lambda = round(e$e_lambda, 4),
             e_eta    = round(ifelse(is.na(e$e_eta), NA, e$e_eta), 4),
             Param_dominante = c("mu","lambda","eta")[
               which.max(abs(c(e$e_mu, e$e_lambda,
                               ifelse(is.na(e$e_eta), 0, e$e_eta))))],
             stringsAsFactors = FALSE)
}))
rownames(tabela_elas) <- NULL

cat("\n========================================\n")
cat("ELASTICIDADE DO VaR 99% AOS PARAMETROS\n")
cat("========================================\n")
print(tabela_elas, row.names = FALSE)
 
# ------------------------------------------------------------
# 10. Visualizacoes
# ------------------------------------------------------------
 
# 10a. Heatmap Kupiec
heatmap_df <- tabela_kupiec %>%
  mutate(p_label=paste0(p*100,"%"),
         Resultado=ifelse(is.na(LR_uc),"Inconclusivo",Resultado),
         fill_val=case_when(Resultado=="OK"~1,
                            Resultado=="Inconclusivo"~0,
                            TRUE~-1))
 
p_heatmap <- ggplot(heatmap_df, aes(x=p_label,y=Empresa,fill=factor(fill_val))) +
  geom_tile(color="white",linewidth=0.5) +
  geom_text(aes(label=Resultado),size=2.8,color="gray20",fontface="bold") +
  scale_fill_manual(values=c("-1"="#F09595","0"="#FAC775","1"="#C0DD97"),
                    labels=c("-1"="FALHA","0"="Inconclusivo","1"="OK"),
                    name="Kupiec") +
  labs(title="Resultado Kupiec por Empresa e Nivel de Confianca",
       subtitle="Verde=OK | Amarelo=Inconclusivo | Vermelho=Falha",
       x="Nivel (p)", y=NULL) +
  theme_minimal(base_size=10) +
  theme(plot.title=element_text(face="bold"),
        panel.grid=element_blank(),legend.position="bottom")
print(p_heatmap)
 
# 10b. Bootstrap bias
p_bho <- ggplot(tabela_bho, aes(x=reorder(Empresa,Bias),y=Bias,fill=Resultado)) +
  geom_col(alpha=0.85,width=0.65) +
  geom_hline(yintercept=0,linewidth=0.5,color="gray40") +
  geom_hline(yintercept=c(-0.005,0.005),linetype="dashed",
             color="#BA7517",linewidth=0.4) +
  geom_errorbar(aes(ymin=IC_lo-0.01,ymax=IC_hi-0.01),
                width=0.3,alpha=0.5) +
  coord_flip() +
  scale_fill_manual(values=c("OK"="#C0DD97","REVISAR"="#F09595")) +
  labs(title="Bootstrap Hold-out — Bias da Taxa de Violacao (p=99%)",
       subtitle="Linhas tracejadas: tolerancia +/-0.005 | Barras: IC 95%",
       x=NULL, y="Bias (obs - esperado)", fill="Status") +
  theme_minimal(base_size=10) +
  theme(plot.title=element_text(face="bold"),
        panel.grid.minor=element_blank(),legend.position="bottom")
print(p_bho)
 
# 10c. Elasticidade
elas_long <- tabela_elas %>%
  select(Empresa, e_mu, e_lambda, e_eta) %>%
  pivot_longer(c(e_mu, e_lambda, e_eta),
               names_to  = "Param",
               values_to = "Elasticidade") %>%
  mutate(Param   = recode(Param, e_mu="mu", e_lambda="lambda", e_eta="eta"),
         Empresa = reorder(Empresa, abs(Elasticidade)))

p_elas <- ggplot(elas_long, aes(x=Empresa, y=Elasticidade, fill=Param)) +
  geom_col(position="dodge", alpha=0.85, width=0.7) +
  geom_hline(yintercept=0, linewidth=0.4, color="gray40") +
  coord_flip() +
  scale_fill_manual(values=c("mu"="#185FA5","lambda"="#3B6D11","eta"="#D85A30")) +
  labs(title   = "Elasticidade do VaR 99% aos Parametros APIG",
       subtitle = "1% de variacao no parametro => elasticidade% de variacao no VaR",
       x=NULL, y="Elasticidade", fill="Parametro") +
  theme_minimal(base_size=10) +
  theme(plot.title=element_text(face="bold"),
        panel.grid.minor=element_blank(),
        legend.position="bottom")
print(p_elas)

# 10d. Sensibilidade (primeira empresa como exemplo)
nm_ex   <- names(resultados_val)[1]
sens_ex <- resultados_val[[nm_ex]]$sensit

sens_long <- sens_ex %>%
  select(pct_delta, pct_mu, pct_la, pct_eta) %>%
  rename(mu=pct_mu, lambda=pct_la, eta=pct_eta) %>%
  pivot_longer(c(mu, lambda, eta),
               names_to="Param", values_to="pct_VaR")

p_sens <- ggplot(sens_long, aes(x=pct_delta, y=pct_VaR,
                                 color=Param, group=Param)) +
  geom_line(linewidth=0.9) + geom_point(size=2) +
  geom_hline(yintercept=0, linetype="dashed", color="gray40", linewidth=0.4) +
  scale_color_manual(values=c("mu"="#185FA5","lambda"="#3B6D11","eta"="#D85A30")) +
  labs(title    = sprintf("Sensibilidade VaR 99%% — %s", nm_ex),
       subtitle = "Variacao percentual no VaR para perturbacoes em cada parametro",
       x        = "Perturbacao no parametro (%)",
       y        = "Variacao no VaR (%)", color="Parametro") +
  theme_minimal(base_size=10) +
  theme(plot.title=element_text(face="bold"),
        panel.grid.minor=element_blank(),
        legend.position="bottom")
print(p_sens)
 
# 10e. McNeil-Frey scatter

head(tabela_mf)

result <- tabela_mf$Resultado
result[result=="FALHA"] <- "Fail"


tabela_mf$Results <- result


p_mf <- ggplot(tabela_mf %>% filter(!is.na(Exc_obs)),
               aes(x=Exc_esp,y=Exc_obs,color=Results,label=Empresa)) +
  geom_abline(slope=1,intercept=0,linetype="dashed",color="gray50") +
  geom_point(size=3,alpha=0.85) +
  ggrepel::geom_text_repel(size=2.8,max.overlaps=15) +
  facet_wrap(~paste0("p = ",p),scales="free") +
  scale_color_manual(values=c("OK"="#3B6D11","Fail"="#D85A30","Insuficiente"="#888780")) +
  labs(title="McNeil-Frey",
       x="TVaR - VaR",
       y="Observed", color="Results") +
  theme_minimal(base_size=10) +
  theme(plot.title=element_text(face="bold"),
        panel.grid.minor=element_blank(),legend.position="bottom")
print(p_mf)
ggsave("p_mf.pdf")

# ------------------------------------------------------------
# 11. Relatorio final consolidado
# ------------------------------------------------------------
cat("\n========================================\n")
cat("RELATORIO FINAL CONSOLIDADO\n")
cat("========================================\n")
 
relatorio <- do.call(rbind, lapply(resultados_val, function(r) {
  kup99 <- r$kupiec[["0.99"]]
  bho   <- r$bootstrap
  mf90  <- r$mcneil[["0.9"]]
  elas  <- r$elasticity

  data.frame(
    Empresa         = r$nome,
    Rota            = r$rota,
    N               = r$n,
    Kupiec_99       = ifelse(is.null(kup99), NA, kup99$result),
    Violacoes_99    = ifelse(is.null(kup99), NA, kup99$violations),
    BHO_bias        = ifelse(is.null(bho),   NA, round(bho$bias, 4)),
    BHO_status      = ifelse(is.null(bho),   NA,
                             ifelse(abs(bho$bias)<0.005, "OK", "REVISAR")),
    MF_90_result    = ifelse(is.null(mf90),  NA, mf90$result),
    Param_dominante = ifelse(is.null(elas),  NA,
                       c("mu","lambda","eta")[
                         which.max(abs(c(elas$e_mu, elas$e_lambda,
                                         ifelse(is.na(elas$e_eta), 0,
                                                elas$e_eta))))]),
    stringsAsFactors = FALSE
  )
}))
 
relatorio$Veredicto <- with(relatorio, {
  ok_kup <- Kupiec_99 %in% c("OK","Inconclusivo")
  ok_bho <- BHO_status == "OK"
  ifelse(ok_kup & ok_bho, "APROVADO",
         ifelse(!ok_kup,  "REVISAR VaR", "REVISAR TVaR"))
})
 
rownames(relatorio) <- NULL

relatorio
#write.csv(relatorio, "relatorio.csv")
 
cat(sprintf("\nAprovados: %d/%d | Revisao necessaria: %d/%d\n",
            sum(relatorio$Veredicto=="APROVADO",na.rm=TRUE), nrow(relatorio),
            sum(relatorio$Veredicto!="APROVADO",na.rm=TRUE), nrow(relatorio)))
 
# ============================================================
# ETAPA 6 [REVISAO]
#   6.1 Modelo spliced APIG+GPD (especificacao completa)
#   6.2 Ajuste, AIC/BIC e roteamento por AIC
#   6.3 VaR e TVaR finais (APIG, spliced, IG, lognormal)
#   6.4 Estabilidade do limiar e sensibilidade do roteamento
#   6.5 Backtesting fora da amostra (janela movel)
# ============================================================
library(parallel)
n_cores <- if (.Platform$OS.type == "windows") 1L else max(1L, detectCores() - 2L)

xlogy <- function(x, y) ifelse(x == 0, 0, x * log(y))

# ------------------------------------------------------------
# 6.1 Modelo spliced APIG+GPD
#   Limiar u (percentil prob_u das perdas). Para y = x - u > 0:
#     x <= u : f(x) = (1 - pi) f_A(x) / F_A(u)         (corpo APIG truncado)
#     x >  u : f(x) = pi g(x - u; sigma, xi)            (cauda GPD)
#   F(x) = (1 - pi) F_A(x) / F_A(u)           , x <= u
#   F(x) = (1 - pi) + pi G(x - u; sigma, xi)  , x >  u
#   Continuidade da densidade em u:
#     (1 - pi) f_A(u) / F_A(u) = pi / sigma
#     => pi = rho / (rho + 1/sigma),  rho = f_A(u) / F_A(u)
#   Parametros livres: (mu, lambda, eta, sigma, xi)  -> k = 5
# ------------------------------------------------------------
gpd_logd <- function(y, sigma, xi) {
  if (abs(xi) < 1e-8) return(-log(sigma) - y / sigma)
  z   <- 1 + xi * y / sigma
  out <- rep(-Inf, length(y))
  ok  <- z > 0
  out[ok] <- -log(sigma) - (1 + 1 / xi) * log(z[ok])
  out
}

gpd_cdf <- function(y, sigma, xi) {
  if (abs(xi) < 1e-8) return(1 - exp(-y / sigma))
  z <- pmax(1 + xi * y / sigma, 0)
  1 - z^(-1 / xi)
}

spl_pi <- function(u, mu, lambda, eta, sigma) {
  rho <- dapig_l(u, mu, lambda, eta) / papig_l(u, mu, lambda, eta)
  rho / (rho + 1 / sigma)
}

spl_loglik <- function(par, x, u) {
  mu <- par[1]; lambda <- par[2]; eta <- par[3]; sigma <- par[4]; xi <- par[5]
  if (mu <= 0 || lambda <= 0 || eta <= 0 || sigma <= 0 ||
      xi < -0.5 || xi > 1.5) return(-1e10)
  FAu <- papig_l(u, mu, lambda, eta)
  if (!is.finite(FAu) || FAu < 1e-6) return(-1e10)
  pi_u <- spl_pi(u, mu, lambda, eta, sigma)
  if (!is.finite(pi_u) || pi_u <= 0 || pi_u >= 1) return(-1e10)
  body <- x <= u
  ll <- sum(log(1 - pi_u) + log(dapig_l(x[body], mu, lambda, eta)) - log(FAu)) +
        sum(log(pi_u) + gpd_logd(x[!body] - u, sigma, xi))
  if (!is.finite(ll)) -1e10 else ll
}

spl_fit <- function(x, prob_u = 0.90, start_apig = NULL) {
  u  <- as.numeric(quantile(x, prob_u))
  a0 <- if (is.null(start_apig)) apig_mle(x) else start_apig
  g0 <- gpd_mle(x[x > u] - u)
  th0 <- c(log(a0$mu), log(a0$lambda), log(a0$eta), log(g0$sigma), g0$xi)
  obj <- function(th) -spl_loglik(c(exp(th[1:4]), th[5]), x, u)
  opt <- optim(th0, obj, method = "Nelder-Mead",
               control = list(maxit = 8000, reltol = 1e-12))
  opt2 <- tryCatch(optim(opt$par, obj, method = "BFGS",
                         control = list(maxit = 1000, reltol = 1e-12)),
                   error = function(e) NULL)
  if (!is.null(opt2) && is.finite(opt2$value) && opt2$value < opt$value) opt <- opt2
  p  <- c(exp(opt$par[1:4]), opt$par[5])
  ll <- spl_loglik(p, x, u)
  list(mu = p[1], lambda = p[2], eta = p[3], alpha = exp(p[3]),
       sigma = p[4], xi = p[5], u = u, prob_u = prob_u,
       pi = spl_pi(u, p[1], p[2], p[3], p[4]),
       loglik = ll, aic = -2 * ll + 2 * 5, bic = -2 * ll + 5 * log(length(x)),
       n = length(x), n_exc = sum(x > u), conv = opt$convergence)
}

spl_cdf <- function(x, f) {
  FAu <- papig_l(f$u, f$mu, f$lambda, f$eta)
  ifelse(x <= f$u,
         (1 - f$pi) * papig_l(x, f$mu, f$lambda, f$eta) / FAu,
         (1 - f$pi) + f$pi * gpd_cdf(x - f$u, f$sigma, f$xi))
}

# Quantil (VaR) do spliced
spl_quantile <- function(p, f) {
  if (p <= 1 - f$pi) {
    FAu <- papig_l(f$u, f$mu, f$lambda, f$eta)
    pa  <- p * FAu / (1 - f$pi)
    var_apig(pa, f$mu, f$lambda, exp(f$eta))
  } else {
    r <- (1 - p) / f$pi
    f$u + (if (abs(f$xi) < 1e-8) -f$sigma * log(r)
           else f$sigma / f$xi * (r^(-f$xi) - 1))
  }
}

# TVaR (ES) do spliced; requer xi < 1
#   p > 1 - pi : TVaR = VaR + (sigma + xi (VaR - u)) / (1 - xi)
#   p <= 1 - pi: TVaR = [ int_VaR^u x f dx + pi (u + sigma/(1 - xi)) ] / (1 - p)
spl_es <- function(p, f) {
  if (f$xi >= 1) return(NA_real_)
  q <- spl_quantile(p, f)
  if (p > 1 - f$pi) return(q + (f$sigma + f$xi * (q - f$u)) / (1 - f$xi))
  FAu  <- papig_l(f$u, f$mu, f$lambda, f$eta)
  body <- integrate(function(x) x * (1 - f$pi) *
                      dapig_l(x, f$mu, f$lambda, f$eta) / FAu,
                    q, f$u, rel.tol = 1e-10)$value
  (body + f$pi * (f$u + f$sigma / (1 - f$xi))) / (1 - p)
}

# ------------------------------------------------------------
# 6.2 Ajuste do spliced (20 series), AIC/BIC e roteamento por AIC
# ------------------------------------------------------------
cat("\nETAPA 6.2: ajuste do modelo spliced...\n")
spl_fits <- mclapply(names(losses_list), function(nm) {
  x <- losses_list[[nm]]
  a <- resultados_mle[[nm]]$apig
  if (is.null(a)) return(NULL)
  tryCatch(spl_fit(x, 0.90, start_apig = a), error = function(e) NULL)
}, mc.cores = n_cores)
names(spl_fits) <- names(losses_list)

spliced_resultados <- do.call(rbind, lapply(names(losses_list), function(nm) {
  f <- spl_fits[[nm]]; r <- resultados_mle[[nm]]
  if (is.null(f)) return(NULL)
  data.frame(
    Empresa    = nm,
    Rota_xi    = r$rota,
    N          = f$n,
    N_exc      = f$n_exc,
    Limiar_u   = round(f$u, 2),
    xi_S       = round(f$xi, 4),
    sigma_S    = round(f$sigma, 3),
    pi_hat     = round(f$pi, 4),
    mu_S       = round(f$mu, 3),
    lambda_S   = round(f$lambda, 3),
    eta_S      = round(f$eta, 3),
    LL_S       = round(f$loglik, 2),
    AIC_S      = round(f$aic, 2),
    BIC_S      = round(f$bic, 2),
    AIC_APIG   = round(r$apig$aic, 2),
    BIC_APIG   = round(r$apig$bic, 2),
    AIC_IG     = round(r$ig$aic, 2),
    AIC_LN     = round(r$lnorm$aic, 2),
    Delta_AIC  = round(r$apig$aic - f$aic, 2),     # > 0: spliced melhor
    Rota_AIC   = ifelse(f$aic < r$apig$aic, "Spliced APIG+GPD", "APIG Pure"),
    Concorda   = (r$rota == ifelse(f$aic < r$apig$aic, "Spliced APIG+GPD", "APIG Pure")),
    Conv       = f$conv,
    stringsAsFactors = FALSE
  )
}))
rownames(spliced_resultados) <- NULL
print(spliced_resultados[, c("Empresa", "Rota_xi", "xi_S", "pi_hat",
                             "AIC_S", "AIC_APIG", "AIC_IG", "AIC_LN",
                             "Delta_AIC", "Rota_AIC")], row.names = FALSE)
cat(sprintf("Spliced com menor AIC que a APIG pura: %d/20 | concordancia com a regra xi: %d/20\n",
            sum(spliced_resultados$Delta_AIC > 0),
            sum(spliced_resultados$Concorda)))
write.csv(spliced_resultados, "spliced_resultados.csv", row.names = FALSE)

# ------------------------------------------------------------
# 6.3 VaR e TVaR finais — p e o nivel da distribuicao das PERDAS
#     (series condicionais a r < 0)
# ------------------------------------------------------------
p_tab <- c(0.95, 0.99, 0.995)
var_final <- do.call(rbind, lapply(names(losses_list), function(nm) {
  r <- resultados_mle[[nm]]; f <- spl_fits[[nm]]
  if (is.null(r$apig) || is.null(f)) return(NULL)
  a <- r$apig
  do.call(rbind, lapply(p_tab, function(p) {
    v_a <- var_apig(p, a$mu, a$lambda, a$alpha)
    t_a <- tvar_apig(p, a$mu, a$lambda, a$alpha)
    v_s <- spl_quantile(p, f); t_s <- spl_es(p, f)
    data.frame(
      Empresa = nm, Rota = r$rota, p = p,
      VaR_APIG = v_a, TVaR_APIG = t_a,
      VaR_Spliced = v_s, TVaR_Spliced = t_s,
      VaR_Final  = ifelse(r$rota == "Spliced APIG+GPD", v_s, v_a),
      TVaR_Final = ifelse(r$rota == "Spliced APIG+GPD", t_s, t_a),
      VaR_IG  = var_ig(p, r$ig$mu, r$ig$lambda),
      TVaR_IG = tvar_ig(p, r$ig$mu, r$ig$lambda),
      VaR_LN  = var_lnorm(p, r$lnorm$meanlog, r$lnorm$sdlog),
      TVaR_LN = tvar_lnorm(p, r$lnorm$meanlog, r$lnorm$sdlog),
      stringsAsFactors = FALSE)
  }))
}))
rownames(var_final) <- NULL
print(var_final[var_final$p == 0.99, c("Empresa", "Rota", "VaR_APIG", "TVaR_APIG",
                                       "VaR_Spliced", "TVaR_Spliced")], row.names = FALSE)
write.csv(var_final, "var_final.csv", row.names = FALSE)

# ------------------------------------------------------------
# 6.4 Estabilidade do limiar e sensibilidade do roteamento
# ------------------------------------------------------------
pct_grid <- seq(0.80, 0.95, by = 0.01)
estab <- do.call(rbind, lapply(names(losses_list), function(nm) {
  x <- losses_list[[nm]]
  do.call(rbind, lapply(pct_grid, function(pc) {
    g <- fit_gpd_tail(x, pc)
    if (is.na(g$xi)) return(NULL)
    data.frame(Empresa = nm, pct = pc, u = g$u_star, n_exc = g$n_exc,
               xi = g$xi, sigma = g$sigma,
               sigma_star = g$sigma - g$xi * g$u_star,
               se_xi = (1 + g$xi) / sqrt(g$n_exc))   # SE assintotico do xi (GPD)
  }))
}))
write.csv(estab, "estabilidade_limiar.csv", row.names = FALSE)

p_stab <- ggplot(estab, aes(x = pct, y = xi)) +
  geom_ribbon(aes(ymin = xi - 1.96 * se_xi, ymax = xi + 1.96 * se_xi),
              fill = "#2c7bb6", alpha = 0.2) +
  geom_line(color = "#2c7bb6") +
  geom_hline(yintercept = 0.10, linetype = "dashed", color = "#d7191c") +
  facet_wrap(~Empresa, ncol = 4) +
  scale_x_continuous(labels = function(z) paste0(100 * z, "%")) +
  labs(x = "Threshold percentile", y = expression(hat(xi)),
       title = "Threshold stability of the GPD shape estimate",
       subtitle = "Band: approximate 95% interval | dashed: routing cutoff 0.10") +
  theme_minimal(base_size = 9) +
  theme(plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold"),
        panel.grid.minor = element_blank())
ggsave("fig_xi_stability.pdf", p_stab, width = 12, height = 10)

cortes <- c(0.05, 0.10, 0.15)
pcts   <- c(0.85, 0.90, 0.95)
sens_rota <- do.call(rbind, lapply(names(losses_list), function(nm) {
  x <- losses_list[[nm]]
  do.call(rbind, lapply(pcts, function(pc) {
    xi <- fit_gpd_tail(x, pc)$xi
    data.frame(Empresa = nm, pct = pc, xi = round(xi, 4),
               S_005 = xi > 0.05, S_010 = xi > 0.10, S_015 = xi > 0.15)
  }))
}))
write.csv(sens_rota, "sensibilidade_rota.csv", row.names = FALSE)

sens_resumo <- do.call(rbind, lapply(pcts, function(pc) {
  z <- sens_rota[sens_rota$pct == pc, ]
  data.frame(pct = pc, Spliced_cut005 = sum(z$S_005), Spliced_cut010 = sum(z$S_010),
             Spliced_cut015 = sum(z$S_015))
}))
base <- sens_rota[sens_rota$pct == 0.90, c("Empresa", "S_010")]
names(base)[2] <- "S_base"
chg <- merge(sens_rota, base, by = "Empresa")
chg$muda <- (chg$S_010 != chg$S_base) | (chg$S_005 != chg$S_base) | (chg$S_015 != chg$S_base)
empresas_muda <- unique(chg$Empresa[chg$muda])
cat("\nSENSIBILIDADE DO ROTEAMENTO (numero de series spliced, de 20):\n")
print(sens_resumo, row.names = FALSE)
cat(sprintf("Series que mudam de rota em alguma combinacao: %d (%s)\n",
            length(empresas_muda), paste(empresas_muda, collapse = ", ")))
write.csv(sens_resumo, "sensibilidade_resumo.csv", row.names = FALSE)

# ------------------------------------------------------------
# 6.5 Backtesting fora da amostra — janela movel
#   Janela de bt_window retornos; reestima a cada bt_step dias; preve VaR e
#   ES do dia seguinte. Nivel p_u e sobre TODOS os dias; como o ajuste usa so
#   as perdas (r < 0), converte-se: p_c = 1 - (1 - p_u)/q_hat, q_hat = fracao
#   de dias de queda na janela. Excedencia: -r_t > VaR_t.
# ------------------------------------------------------------
bt_window <- 500L
bt_step   <- 20L
bt_levels <- c(0.95, 0.975, 0.99)

tvar_ig_safe <- function(p, mu, lambda) tryCatch(tvar_ig(p, mu, lambda), error = function(e) NA_real_)

bt_forecast <- function(x, q_hat) {
  out <- list()
  a   <- tryCatch(apig_mle(x), error = function(e) NULL)
  ig  <- tryCatch(ig_mle(x),   error = function(e) NULL)
  ln  <- tryCatch(lnorm_mle(x), error = function(e) NULL)
  xi0 <- tryCatch(fit_gpd_tail(x, 0.90)$xi, error = function(e) NA_real_)
  sp  <- NULL
  if (!is.null(a) && is.finite(xi0) && xi0 > 0.10)
    sp <- tryCatch(spl_fit(x, 0.90, start_apig = a), error = function(e) NULL)
  for (pu in bt_levels) {
    pc <- 1 - (1 - pu) / q_hat
    v_a <- t_a <- NA_real_
    if (!is.null(a)) {
      v_a <- tryCatch(var_apig(pc, a$mu, a$lambda, a$alpha), error = function(e) NA_real_)
      t_a <- tryCatch(tvar_apig(pc, a$mu, a$lambda, a$alpha), error = function(e) NA_real_)
    }
    v_g <- v_a; t_g <- t_a
    if (!is.null(sp)) {
      v_g <- tryCatch(spl_quantile(pc, sp), error = function(e) NA_real_)
      t_g <- tryCatch(spl_es(pc, sp),       error = function(e) NA_real_)
    }
    v_i <- t_i <- v_l <- t_l <- NA_real_
    if (!is.null(ig)) {
      v_i <- tryCatch(var_ig(pc, ig$mu, ig$lambda), error = function(e) NA_real_)
      t_i <- tvar_ig_safe(pc, ig$mu, ig$lambda)
    }
    if (!is.null(ln)) {
      v_l <- qlnorm(pc, ln$meanlog, ln$sdlog)
      t_l <- tvar_lnorm(pc, ln$meanlog, ln$sdlog)
    }
    out[[length(out) + 1]] <- data.frame(
      Modelo = c("APIG+GPD", "APIG", "IG", "LN"), p_u = pu,
      VaR = c(v_g, v_a, v_i, v_l), ES = c(t_g, t_a, t_i, t_l),
      stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

bt_firm <- function(nm) {
  r <- as.numeric(log_returns[[nm]]); N <- length(r)
  if (N < bt_window + 100) return(NULL)
  starts <- seq(bt_window + 1L, N, by = bt_step)
  res <- list()
  for (t0 in starts) {
    win  <- r[(t0 - bt_window):(t0 - 1)]
    x    <- -win[win < 0]
    q_hat <- mean(win < 0)
    days <- t0:min(t0 + bt_step - 1L, N)
    fc   <- bt_forecast(x, q_hat)
    for (k in seq_len(nrow(fc)))
      res[[length(res) + 1]] <- data.frame(
        Empresa = nm, t = days, Loss = -r[days],
        Modelo = fc$Modelo[k], p_u = fc$p_u[k], VaR = fc$VaR[k], ES = fc$ES[k],
        stringsAsFactors = FALSE)
  }
  do.call(rbind, res)
}

bt_tests <- function(I, p_exc) {
  I <- as.integer(I); T <- length(I); x <- sum(I); pe <- x / T
  LR_uc <- -2 * (xlogy(x, p_exc) + xlogy(T - x, 1 - p_exc) -
                 xlogy(x, pe)    - xlogy(T - x, 1 - pe))
  T00 <- sum((1 - I[-T]) * (1 - I[-1])); T01 <- sum((1 - I[-T]) * I[-1])
  T10 <- sum(I[-T] * (1 - I[-1]));       T11 <- sum(I[-T] * I[-1])
  p01 <- if (T00 + T01 > 0) T01 / (T00 + T01) else 0
  p11 <- if (T10 + T11 > 0) T11 / (T10 + T11) else 0
  pi_ <- (T01 + T11) / (T - 1)
  LR_ind <- -2 * (xlogy(T00 + T10, 1 - pi_) + xlogy(T01 + T11, pi_) -
                  xlogy(T00, 1 - p01) - xlogy(T01, p01) -
                  xlogy(T10, 1 - p11) - xlogy(T11, p11))
  LR_ind <- max(LR_ind, 0)
  c(kupiec_p = pchisq(LR_uc, 1, lower.tail = FALSE),
    ind_p    = pchisq(LR_ind, 1, lower.tail = FALSE),
    cc_p     = pchisq(LR_uc + LR_ind, 2, lower.tail = FALSE))
}

# Teste de ES (McNeil-Frey): residuos (perda - ES) nas excedencias; H0: media 0
# contra H1: media > 0 (ES subestimado). p-valor por bootstrap (estatistica t).
bt_es_test <- function(res, B = 2000) {
  res <- res[is.finite(res)]; n <- length(res)
  if (n < 5 || sd(res) == 0) return(c(n = n, mean = if (n) mean(res) else NA, p = NA))
  tstat <- mean(res) / (sd(res) / sqrt(n))
  rc <- res - mean(res)
  tb <- replicate(B, { s <- sample(rc, n, TRUE); mean(s) / (sd(s) / sqrt(n)) })
  c(n = n, mean = mean(res), p = mean(tb >= tstat))
}

cat("\nETAPA 6.5: backtesting em janela movel (pode demorar)...\n")
set.seed(2025)
bt_all <- do.call(rbind, mclapply(names(log_returns),
                                    function(nm) tryCatch(bt_firm(nm), error = function(e) NULL),
                                    mc.cores = n_cores))

bt_res <- do.call(rbind, lapply(split(bt_all, list(bt_all$Empresa, bt_all$Modelo, bt_all$p_u), drop = TRUE),
  function(d) {
    d  <- d[is.finite(d$VaR), ]
    if (nrow(d) < 50) return(NULL)
    I  <- as.integer(d$Loss > d$VaR)
    tt <- bt_tests(I, 1 - d$p_u[1])
    es <- bt_es_test((d$Loss - d$ES)[I == 1])
    data.frame(Empresa = d$Empresa[1], Modelo = d$Modelo[1], p_u = d$p_u[1],
               n_oos = nrow(d), n_exc = sum(I), taxa_exc = mean(I),
               taxa_nominal = 1 - d$p_u[1],
               Kupiec_p = tt["kupiec_p"], Ind_p = tt["ind_p"], CC_p = tt["cc_p"],
               ES_n = es["n"], ES_resid_medio = es["mean"], ES_p = es["p"],
               row.names = NULL, stringsAsFactors = FALSE)
  }))
rownames(bt_res) <- NULL
write.csv(bt_res, "backtest_resultados.csv", row.names = FALSE)

bt_resumo <- do.call(rbind, lapply(split(bt_res, list(bt_res$Modelo, bt_res$p_u), drop = TRUE),
  function(d) data.frame(
    Modelo = d$Modelo[1], p_u = d$p_u[1], N_series = nrow(d),
    taxa_exc_media = mean(d$taxa_exc), taxa_nominal = d$taxa_nominal[1],
    rej_Kupiec = sum(d$Kupiec_p < 0.05, na.rm = TRUE),
    rej_Ind    = sum(d$Ind_p    < 0.05, na.rm = TRUE),
    rej_CC     = sum(d$CC_p     < 0.05, na.rm = TRUE),
    rej_ES     = sum(d$ES_p     < 0.05, na.rm = TRUE),
    ES_testadas = sum(!is.na(d$ES_p)), row.names = NULL)))
rownames(bt_resumo) <- NULL
cat("\nBACKTEST — resumo (numero de series rejeitadas a 5%):\n")
print(bt_resumo, row.names = FALSE)
write.csv(bt_resumo, "backtest_resumo.csv", row.names = FALSE)

# ------------------------------------------------------------
# 12. Exportar resultados finais
# ------------------------------------------------------------
jse_data$validacao   <- resultados_val
jse_data$tabela_kup  <- tabela_kupiec
jse_data$tabela_bho  <- tabela_bho
jse_data$tabela_mf   <- tabela_mf
jse_data$tabela_elas <- tabela_elas
jse_data$relatorio   <- relatorio

write.csv(jse_data$params_se, "params.csv")

write.csv(jse_data$comparacao, "comparacao.csv")

write.csv(jse_data$tabela_var, "var.csv")

jse_data$spliced <- spliced_resultados
jse_data$var_final <- var_final
jse_data$backtest <- bt_res
save.image("jse_apig_data.RData")

