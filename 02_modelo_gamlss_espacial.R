# GAMLSS (BCPEo) sem e com efeito espacial na mediana (mu)
# Abra a pasta codigos_reproducao como diretorio de trabalho

library(sf)
library(spdep)
library(gamlss)
library(gamlss.add)
library(ggplot2)

# Dados
#mapa <- st_read("C:/Meus_documentos/Disciplina_de_GAMMOS/artigo_disciplina/codigos_reproducao/dados/dengue_mg_2024.gpkg")
mapa <- st_read("dados/dengue_mg_2024.gpkg")
mapa$lpib <- log(mapa$pib)
mapa$ldens <- log(mapa$densidade)
mapa$codigo <- factor(mapa$codigo)
dados <- st_drop_geometry(mapa)

# Vizinhanca rainha
vizinhos <- poly2nb(mapa, row.names = as.character(mapa$codigo), queen = TRUE)
pesos <- nb2listw(vizinhos, style = "W")

# Lista de vizinhos no formato do mgcv (nomes = codigos dos municipios)
lista <- lapply(vizinhos, function(i) as.character(mapa$codigo)[i])
names(lista) <- as.character(mapa$codigo)
xt <- list(nb = lista)
fit <- fitDist(incidencia, type = "realplus", 
               data = dados)
fit$fits
min(dados$incidencia)
max(dados$incidencia)
# Modelo sem efeito espacial
m0 <- gamlss(incidencia ~ lpib + arborizacao + idhm + esgotamento,
             sigma.formula = ~ ldens + pop_urbana + idhm,
             nu.formula = ~ arborizacao,
             tau.formula = ~ 1,
             family = BCPEo, data = dados, method = RS(100))

# Modelo com efeito espacial (campo aleatorio de Markov)
# sp = 0.35 foi escolhido por validacao cruzada (03_validacao_cruzada.R)
m1 <- gamlss(incidencia ~ lpib + arborizacao + idhm + esgotamento +
               ga(~ s(codigo, bs = "mrf", k = 150, xt = xt, sp = 0.35)),
             sigma.formula = ~ ldens + pop_urbana + idhm,
             nu.formula = ~ arborizacao,
             tau.formula = ~ 1,
             family = BCPEo, data = dados, method = RS(100))

# Comparacao
summary(m0)
summary(m1)
AIC(m0, m1)
BIC(m0)
BIC(m1)

# Moran dos residuos
set.seed(123)
moran.mc(resid(m0), pesos, nsim = 999)
moran.mc(resid(m1), pesos, nsim = 999)

# Diagnostico
png("figuras/worm_plot.png", width = 2000, height = 1600, res = 300)
wp(m1, ylim.all = 1)
dev.off()

# Efeitos das covariaveis em mu, sigma e nu
png("figuras/efeitos_parametros.png", width = 3000, height = 1600, res = 300)
par(mfrow = c(2, 4))
term.plot(m1, what = "mu", terms = 1:4, ask = FALSE)
term.plot(m1, what = "sigma", ask = FALSE)
term.plot(m1, what = "nu", ask = FALSE)
dev.off()

# Erro-padrao de mu considerando a incerteza do efeito espacial
campo <- getSmo(m1, what = "mu")
X <- model.matrix(~ lpib + arborizacao + idhm + esgotamento, dados)
Z <- predict(campo, type = "lpmatrix")[, -1]
S <- matrix(0, ncol(X) + ncol(Z), ncol(X) + ncol(Z))
S[-(1:5), -(1:5)] <- 0.35 * campo$smooth[[1]]$S[[1]]
B <- cbind(X, Z)
V <- solve(t(B) %*% (B * m1$mu.wt) + S)
estimativa <- coef(m1)[1:5]
erro <- sqrt(diag(V))[1:5]
p_valor <- 2 * pnorm(-abs(estimativa / erro))
coeficientes <- data.frame(estimativa, erro, p_valor)
round(coeficientes, 4)
write.csv(coeficientes, "resultados/coeficientes_mu.csv")

# Mapa do efeito espacial (razao sobre a mediana)
efeito <- Z %*% coef(campo)[-1]
mapa$razao <- as.numeric(exp(efeito - mean(efeito)))
range(mapa$razao)
ggplot(mapa) +
  geom_sf(aes(fill = razao), colour = "grey60", linewidth = 0.05) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                       midpoint = 0, trans = "log", breaks = c(0.5, 1, 1.6), name = "Razao") +
  theme_void()
ggsave("figuras/mapa_efeito_espacial.png", width = 6, height = 5, dpi = 300, bg = "white")

# Mapas dos parametros ajustados e dos residuos
mapa$mu <- fitted(m1, "mu")
mapa$sigma <- fitted(m1, "sigma")
mapa$nu <- fitted(m1, "nu")
mapa$residuo <- resid(m1)
png("figuras/mapas_parametros.png", width = 2800, height = 2400, res = 300)
plot(mapa[c("mu", "sigma", "nu", "residuo")], border = "grey60", lwd = 0.2)
dev.off()
