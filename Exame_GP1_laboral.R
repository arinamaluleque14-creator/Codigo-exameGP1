# ============================================================
# Exame Normal 2026 - Análise de Dados
# Regressão logística: estado vacinal de crianças menores de 1 ano (IDS 2022-23)
# ============================================================

# ---- 0. Pacotes ----
for (p in c("survey", "ggplot2", "dplyr")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(survey)
library(ggplot2)
library(dplyr)

options(survey.lonely.psu = "adjust", width = 120, scipen = 999)

# ---- 1. Leitura dos dados (ficheiro na pasta de trabalho) ----
dados <- read.csv("dados_criancas_menores_1ano.csv", encoding = "UTF-8")

# ---- 2. Variável dependente ----
dose_ok <- function(x) x %in% c(1, 2, 3)

dados$vacinada <- as.integer(
  dose_ok(dados$H2) &                                           # BCG
  dose_ok(dados$H3) & dose_ok(dados$H5) & dose_ok(dados$H7) &   # DPT 1-3
  dose_ok(dados$H4) & dose_ok(dados$H6) & dose_ok(dados$H8) &   # Polio 1-3
  dose_ok(dados$H9)                                             # Sarampo
)
dados$estado_vacinal <- factor(dados$vacinada, levels = c(0, 1),
                               labels = c("Parcialmente vacinada", "Completamente vacinada"))

# ---- 3. Variáveis independentes (criadas já com os nomes finais) ----
dados$consultas_prenatais <- ifelse(dados$M14 == 98, NA, dados$M14)   # 98 = não sabe

dados$consulta_posnatal <- factor(ifelse(dados$M70 == 8, NA, dados$M70),
                                  levels = c(0, 1), labels = c("Não", "Sim"))

dados$local_parto <- factor(ifelse(dados$M15 %in% c(11, 12, 96), "Casa",
                            ifelse(dados$M15 %in% c(21, 22, 23, 24, 25, 31, 32), "Unidade sanitária", NA)),
                            levels = c("Casa", "Unidade sanitária"))

dados$religiao <- factor(case_when(dados$V130 == 1 ~ "Católica",
                                   dados$V130 %in% c(3, 4, 5) ~ "Protestante",
                                   dados$V130 == 2 ~ "Islâmica",
                                   dados$V130 %in% c(6, 96) ~ "Outra",
                                   TRUE ~ NA_character_),
                         levels = c("Católica", "Protestante", "Islâmica", "Outra"))

dados$area_residencia <- factor(dados$V025, levels = c(1, 2), labels = c("Urbana", "Rural"))
dados$sexo_crianca    <- factor(dados$B4,   levels = c(1, 2), labels = c("Masculino", "Feminino"))
dados$criancas_ate_5anos <- as.numeric(dados$V137)

dados$idade_crianca_meses <- factor(ifelse(dados$B19 <= 8, "0-8 meses", "9-11 meses"),
                                    levels = c("0-8 meses", "9-11 meses"))

dados$regiao <- factor(ifelse(dados$V024 %in% 1:3, "Norte",
                       ifelse(dados$V024 %in% 4:7, "Centro",
                       ifelse(dados$V024 %in% 8:11, "Sul", NA))),
                       levels = c("Norte", "Centro", "Sul"))

# Categorias com poucas crianças foram agrupadas (evita separação e não convergência)
dados$escolaridade_mae <- factor(pmin(dados$V106, 2), levels = 0:2,
                                 labels = c("Nenhuma", "Primário", "Secundário ou superior"))

grupos_idade <- c("15-19", "20-24", "25-29", "30-34", "35-39", "40-44", "45-49")
dados$idade_mae <- factor(pmin(dados$V013, 6), levels = 1:6,
                          labels = c(grupos_idade[1:5], "40-49"))

dados$idade_parceiro <- cut(dados$V730, breaks = c(14, 24, 29, 34, 39, 44, Inf),
                            labels = c("15-24", "25-29", "30-34", "35-39", "40-44", "45+"))

dados$escolaridade_parceiro <- factor(ifelse(dados$V701 == 8, NA, pmin(dados$V701, 2)),
                                      levels = 0:2,
                                      labels = c("Nenhuma", "Primário", "Secundário ou superior"))

dados$estado_civil <- factor(pmin(dados$V501, 3), levels = 0:3,
                             labels = c("Nunca casada", "Casada", "Vive com parceiro",
                                        "Viúva, divorciada ou separada"))

dados$indice_riqueza <- factor(dados$V190, levels = 1:5,
                               labels = c("Mais pobre", "Pobre", "Médio", "Rico", "Mais rico"))

ocupacao <- function(x) factor(ifelse(is.na(x) | x == 98, NA,
                               ifelse(x == 0, "Sem ocupação", "Com ocupação")),
                               levels = c("Sem ocupação", "Com ocupação"))
dados$ocupacao_parceiro <- ocupacao(dados$V705)
dados$ocupacao_mae      <- ocupacao(dados$V717)

dados$exposicao_media <- factor(as.integer(dados$V157 > 0 | dados$V158 > 0 | dados$V159 > 0),
                                levels = c(0, 1), labels = c("Não", "Sim"))

# Plano amostral
dados$peso <- dados$V005 / 1000000

vars_cat <- c("consulta_posnatal", "local_parto", "religiao", "area_residencia", "regiao",
              "sexo_crianca", "escolaridade_mae", "idade_mae", "idade_parceiro",
              "escolaridade_parceiro", "estado_civil", "indice_riqueza",
              "ocupacao_parceiro", "ocupacao_mae", "idade_crianca_meses", "exposicao_media")
vars_num <- c("consultas_prenatais", "criancas_ate_5anos")
vars_x   <- c(vars_num, vars_cat)

des_all <- svydesign(ids = ~V021, strata = ~V022, weights = ~peso,
                     data = dados, nest = TRUE)

# ============================================================
# 4. ANÁLISE EXPLORATÓRIA (com plano amostral)
# ============================================================

cat("\n=========== Estado vacinal (ponderado) ===========\n")
tab_y <- svytable(~estado_vacinal, des_all)
print(round(100 * prop.table(tab_y), 2))
print(table(dados$estado_vacinal))

df_y <- as.data.frame(100 * prop.table(tab_y))
print(
  ggplot(df_y, aes(x = estado_vacinal, y = Freq, fill = estado_vacinal)) +
    geom_col(width = 0.6, show.legend = FALSE) +
    geom_text(aes(label = paste0(round(Freq, 1), "%")), vjust = -0.4) +
    labs(title = "Estado vacinal das crianças < 1 ano (ponderado)",
         x = NULL, y = "Percentagem (%)") +
    theme_minimal()
)


# ---- 4.1 Variáveis categóricas ----
cat("\n=========== Variáveis categóricas: % por categoria e teste Rao-Scott ===========\n")
res_assoc <- data.frame(Variavel = character(), Teste = character(),
                        Estatistica = numeric(), p_valor = numeric())

for (v in vars_cat) {
  cat("\n---------- ", v, " ----------\n")
  f_tab <- as.formula(paste0("~", v, "+ estado_vacinal"))
  tab <- svytable(f_tab, des_all)
  cat("% por linha (ponderada):\n")
  print(round(100 * prop.table(tab, 1), 1))
  cat("Frequências não ponderadas:\n")
  print(table(dados[[v]], dados$estado_vacinal, useNA = "no"))

  tst <- tryCatch(svychisq(f_tab, des_all, statistic = "F"), error = function(e) NULL)
  if (!is.null(tst)) {
    print(tst)
    res_assoc <- rbind(res_assoc,
      data.frame(Variavel = v, Teste = "Rao-Scott (F)",
                 Estatistica = unname(tst$statistic), p_valor = tst$p.value))
  }

  # Gráfico: proporção ponderada de completamente vacinadas por categoria
  pr <- svyby(~vacinada, as.formula(paste0("~", v)), des_all, svymean, na.rm = TRUE)
  names(pr)[1] <- "categoria"
  pr$categoria <- factor(pr$categoria, levels = levels(dados[[v]]))
  print(
    ggplot(pr, aes(x = categoria, y = 100 * vacinada)) +
      geom_col(fill = "steelblue", width = 0.7) +
      geom_errorbar(aes(ymin = 100 * (vacinada - 1.96 * se),
                        ymax = 100 * (vacinada + 1.96 * se)), width = 0.2) +
      labs(title = paste("% completamente vacinadas segundo", v),
           x = v, y = "% completamente vacinadas") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 30, hjust = 1))
  )
}

# ---- 4.2 Variáveis numéricas ----
cat("\n=========== Variáveis numéricas: médias por estado vacinal e teste t ===========\n")
for (v in vars_num) {
  cat("\n---------- ", v, " ----------\n")
  print(svyby(as.formula(paste0("~", v)), ~estado_vacinal, des_all, svymean, na.rm = TRUE))
  tst <- svyttest(as.formula(paste0(v, " ~ vacinada")), des_all)
  print(tst)
  res_assoc <- rbind(res_assoc,
    data.frame(Variavel = v, Teste = "t com plano amostral",
               Estatistica = unname(tst$statistic), p_valor = unname(tst$p.value)))

  svyboxplot(as.formula(paste0(v, " ~ estado_vacinal")), des_all, all.outliers = TRUE,
             main = paste(v, "segundo o estado vacinal"), ylab = v)
}


cat("\n=========== Resumo dos testes de associação ===========\n")
res_assoc$p_valor <- round(res_assoc$p_valor, 4)
print(res_assoc, row.names = FALSE)

# ============================================================
# 5. REGRESSÃO LOGÍSTICA
# ============================================================

# Casos completos nas variáveis do modelo
dados$cc <- complete.cases(dados[, c("vacinada", vars_x)])
cat("\nObservações usadas no modelo:", sum(dados$cc), "de", nrow(dados), "\n")
dcc <- dados[dados$cc, ]



# ---- 5.1 Modelo inicial e âmbito da selecção (sem plano amostral) ----
incluir_interacoes <- FALSE

formula_main <- as.formula(paste("vacinada ~", paste(vars_x, collapse = " + ")))
formula_cheia <- if (incluir_interacoes) {
  as.formula(paste("vacinada ~ (", paste(vars_x, collapse = " + "), ")^2"))
} else formula_main

mod_main <- suppressWarnings(
  glm(formula_main, data = dcc, family = binomial,
      control = glm.control(maxit = 100, epsilon = 1e-6))
)
cat("\nCoeficientes do modelo inicial:", length(coef(mod_main)),
    "| coeficientes possíveis com todas as interacções:",
    ncol(model.matrix(formula_cheia, data = dcc)), "\n")

# ---- 5.2 Selecção stepwise (sem plano amostral) ----

k_penal <- 2  
cat("\nA executar stepwise (both)...\n")
mod_step <- suppressWarnings(
  step(mod_main, scope = list(lower = ~ 1, upper = formula_cheia),
       direction = "both", k = k_penal, trace = 1)
)
cat("\n=========== Modelo seleccionado (stepwise both, AIC) ===========\n")
print(formula(mod_step))
print(summary(mod_step))


# ---- 5.3 Modelo final com plano amostral ----
des <- subset(des_all, dados$cc)  
mod_final <- svyglm(formula(mod_step), design = des, family = quasibinomial(),
                    control = glm.control(maxit = 100))

cat("\n=========== Modelo final com plano amostral ===========\n")
print(summary(mod_final))

# ---- 5.4 Razões de chances ----
coefs <- summary(mod_final)$coefficients
ic    <- confint(mod_final)[rownames(coefs), , drop = FALSE]

or_tab <- data.frame(
  Termo  = rownames(coefs),
  OR     = exp(coefs[, 1]),
  IC_inf = exp(ic[, 1]),
  IC_sup = exp(ic[, 2]),
  p      = coefs[, 4],
  row.names = NULL
)
cat("\n=========== Razões de chances (OR) e IC 95% ===========\n")
print(format(or_tab, digits = 3), row.names = FALSE)

# Gráfico das razões de chances
or_plot <- or_tab[or_tab$Termo != "(Intercept)", ]
or_plot$Termo <- factor(or_plot$Termo, levels = rev(or_plot$Termo))
print(
  ggplot(or_plot, aes(x = Termo, y = OR, ymin = IC_inf, ymax = IC_sup)) +
    geom_pointrange() +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "red") +
    scale_y_log10() +
    coord_flip() +
    labs(title = "Razões de chances (IC 95%) - modelo final com plano amostral",
         x = NULL, y = "OR (escala logarítmica)") +
    theme_minimal()
)
# ============================================================
# 6. DIAGNÓSTICOS DO MODELO
# ============================================================

# ---- 6.1 Efeito do desenho (deff) ----
cat("\n=========== Efeito do desenho (deff) ===========\n")
print(svymean(~vacinada, des, deff = "replace"))

glm_sem_plano <- glm(formula(mod_final), data = dcc, family = binomial)
deff_coef <- (summary(mod_final)$coefficients[, 2] /
                summary(glm_sem_plano)$coefficients[, 2])^2
cat("\nDeff aproximado dos coeficientes (variância com plano / sem plano):\n")
print(round(deff_coef, 2))

# ---- 6.2 Teste de Wald global ----
cat("\n=========== Teste de Wald por variável ===========\n")
termos <- attr(terms(formula(mod_final)), "term.labels")
for (t in termos) {
  cat("\n---", t, "---\n")
  print(regTermTest(mod_final, as.formula(paste("~", t)), method = "Wald"))
}

cat("\n=========== Teste de Wald do modelo (todas as variáveis) ===========\n")
print(regTermTest(mod_final,
                  as.formula(paste("~", paste(termos, collapse = " + "))),
                  method = "Wald"))

# ---- 6.3 Multicolinearidade (VIF), no modelo sem plano amostral ----
if (!requireNamespace("car", quietly = TRUE)) install.packages("car")
cat("\n=========== VIF / GVIF ===========\n")
print(car::vif(mod_step))   

# ---- 6.4 Diagnóstico de influência, no modelo sem plano amostral ----
cd <- cooks.distance(mod_step)
cat("\n=========== 10 maiores distâncias de Cook ===========\n")
print(head(sort(cd, decreasing = TRUE), 10))

plot(cd, type = "h", main = "Distância de Cook", ylab = "Distância de Cook",
     xlab = "Observação")
abline(h = 4 / nrow(dcc), col = "red", lty = 2)

plot(hatvalues(mod_step), type = "h", main = "Leverage (valores de alavanca)",
     ylab = "Leverage", xlab = "Observação")
abline(h = 2 * length(coef(mod_step)) / nrow(dcc), col = "red", lty = 2)
