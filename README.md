# Modelagem Espacial dos Fatores Associados à Incidência de Dengue em Minas Gerais utilizando Modelos GAMLSS

Scripts em R e dados do artigo.

Defina esta pasta como diretório de trabalho no R e rode os scripts em ordem.

1. `01_dados_e_figuras.R`: correlações, Moran global e Moran local.
2. `02_modelo_gamlss_espacial.R`: modelos BCPEo sem e com efeito espacial, comparação, *worm plot*, efeitos das covariáveis, coeficientes e mapas.
3. `03_validacao_cruzada.R`: validação cruzada em 10 partes (demorado).

Pacotes: `sf`, `spdep`, `gamlss`, `gamlss.add`, `ggplot2`. Testado no R 4.5.3.

## Dados (`dados/dengue_mg_2024.gpkg`, 853 municípios, escala original)

| Variável | Descrição |
|---|---|
| codigo, municipio | Código IBGE e nome |
| incidencia | Casos de dengue em 2024 por 100 mil habitantes |
| idhm | Índice de Desenvolvimento Humano Municipal |
| pib | PIB per capita (R$) |
| arborizacao | Arborização de vias públicas (%) |
| esgotamento | Esgotamento sanitário adequado (%) |
| densidade | Densidade demográfica (hab./km²) |
| pop_urbana | População urbana (%) |
| area, area_urbanizada | Área territorial e área urbanizada (km²); não entram no modelo final |

Fontes: casos de dengue do SINAN/DATASUS e covariáveis do IBGE.
