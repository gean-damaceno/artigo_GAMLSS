# Validacao cruzada em 10 partes: modelo sem espaco e modelo com espaco
# Para testar outra suavizacao, troque o valor de sp. Demora cerca de 30 minutos por valor.
# Abra a pasta codigos_reproducao como diretorio de trabalho

library(sf)
library(spdep)
library(gamlss)
library(gamlss.add)

# Dados
mapa <- st_read("dados/dengue_mg_2024.gpkg")
mapa$lpib <- log(mapa$pib)
mapa$ldens <- log(mapa$densidade)
mapa$codigo <- factor(mapa$codigo)
dados <- st_drop_geometry(mapa)

# Vizinhanca
vizinhos <- poly2nb(mapa, row.names = as.character(mapa$codigo), queen = TRUE)
lista <- lapply(vizinhos, function(i) as.character(mapa$codigo)[i])
names(lista) <- as.character(mapa$codigo)
xt <- list(nb = lista)

# Partes da validacao
set.seed(2024)
parte <- sample(rep(1:10, length.out = 853))
deviance0 <- numeric(10)
deviance1 <- numeric(10)
erro0 <- numeric(853)
erro1 <- numeric(853)

# Modelo sem espaco com todos os municipios (valores iniciais para as 10 partes)
completo <- gamlss(incidencia ~ lpib + arborizacao + idhm + esgotamento,
                   sigma.formula = ~ ldens + pop_urbana + idhm,
                   nu.formula = ~ arborizacao, tau.formula = ~ 1,
                   family = BCPEo, data = dados, method = RS(100))

for (j in 1:10) {
  # Peso zero: o municipio nao participa do ajuste, mas e previsto
  dados$peso <- as.numeric(parte != j)

  m0 <- gamlss(incidencia ~ lpib + arborizacao + idhm + esgotamento,
               sigma.formula = ~ ldens + pop_urbana + idhm,
               nu.formula = ~ arborizacao, tau.formula = ~ 1,
               family = BCPEo, data = dados, weights = peso, method = RS(300),
               start.from = completo)

  m1 <- gamlss(incidencia ~ lpib + arborizacao + idhm + esgotamento +
                 ga(~ s(codigo, bs = "mrf", k = 150, xt = xt, sp = 0.35)),
               sigma.formula = ~ ldens + pop_urbana + idhm,
               nu.formula = ~ arborizacao, tau.formula = ~ 1,
               family = BCPEo, data = dados, weights = peso, method = RS(100))

  fora <- which(parte == j)
  y <- dados$incidencia[fora]
  deviance0[j] <- -2 * sum(dBCPEo(y, fitted(m0, "mu")[fora], fitted(m0, "sigma")[fora],
                                  fitted(m0, "nu")[fora], fitted(m0, "tau")[fora], log = TRUE))
  deviance1[j] <- -2 * sum(dBCPEo(y, fitted(m1, "mu")[fora], fitted(m1, "sigma")[fora],
                                  fitted(m1, "nu")[fora], fitted(m1, "tau")[fora], log = TRUE))
  erro0[fora] <- abs(y - fitted(m0, "mu")[fora])
  erro1[fora] <- abs(y - fitted(m1, "mu")[fora])
}

# Deviance preditiva e erro absoluto medio
resultado <- data.frame(modelo = c("sem espaco", "com espaco"),
                        deviance = c(sum(deviance0), sum(deviance1)),
                        erro_medio = c(mean(erro0), mean(erro1)))
resultado
write.csv(resultado, "resultados/validacao_cruzada.csv", row.names = FALSE)
