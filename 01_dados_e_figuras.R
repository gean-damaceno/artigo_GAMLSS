# Dados, figuras descritivas e indice de Moran
# Abra a pasta codigos_reproducao como diretorio de trabalho

library(sf)
library(spdep)

# Dados
dados <- st_read("dados/dengue_mg_2024.gpkg")

# Log nas covariaveis assimetricas
dados$lpib <- log(dados$pib)
dados$ldens <- log(dados$densidade)

# Correlacoes
variaveis <- data.frame(
  Incidencia  = log(dados$incidencia),
  IDHM        = dados$idhm,
  PIB         = dados$lpib,
  Arborizacao = dados$arborizacao,
  Esgotamento = dados$esgotamento,
  Densidade   = dados$ldens,
  Pop_urbana  = dados$pop_urbana
)
round(cor(variaveis), 2)

# Vizinhanca rainha
vizinhos <- poly2nb(dados, queen = TRUE)
pesos <- nb2listw(vizinhos, style = "W")

# Moran global
set.seed(123)
moran.mc(dados$incidencia, pesos, nsim = 999)

# Moran local
set.seed(123)
local <- localmoran_perm(dados$incidencia, pesos, nsim = 9999)
dados$p_local <- local[, "Pr(z != E(Ii)) Sim"]
dados$p_fdr <- p.adjust(dados$p_local, method = "fdr")
dados$quadrante <- as.character(attr(local, "quadr")$mean)
dados$quadrante[dados$p_local >= 0.05] <- "Nao significativo"
table(dados$quadrante)
sum(dados$p_fdr < 0.05)

# moran.plot e Moran local lado a lado
cores <- c("High-High" = "#b2182b", "Low-Low" = "#2166ac", "High-Low" = "#f4a582",
           "Low-High" = "#92c5de", "Nao significativo" = "#f0f0f0")
png("figuras/moran_global_local.png", width = 3600, height = 1800, res = 300)
par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
moran.plot(dados$incidencia, pesos, labels = FALSE, pch = 16, cex = 0.5,
           xlab = "Incidencia de dengue", ylab = "Media dos vizinhos", main = "(a) Moran global")
plot(st_geometry(dados), col = cores[dados$quadrante], border = "grey60", lwd = 0.3,
     main = "(b) Moran local")
plot(st_geometry(dados[dados$p_fdr < 0.05, ]), border = "black", lwd = 2, add = TRUE)
legend("bottomleft", legend = names(cores), fill = cores, bty = "n", cex = 0.7)
dev.off()
