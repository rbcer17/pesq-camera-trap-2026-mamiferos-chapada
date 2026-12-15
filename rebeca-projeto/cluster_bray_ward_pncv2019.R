# =============================================================================
# Análise de agrupamento (cluster) dos locais - PNCV 2019
# Normalização -> distância de Bray-Curtis -> agrupamento de Ward
#
# Entrada: pncv-2019-analista-por-local-com-aves-somado.xlsx
#          aba "combinado-sem-duplicar" (sem dupla contagem das aves)
#          espécies (analista) nas linhas, locais nas colunas
#
# Saídas (no diretório de trabalho):
#   cluster_resultados.txt        - resumo, correlação cofenética, grupos
#   cluster_dendrograma.png       - dendrograma de Ward com os grupos destacados
#   cluster_silhueta.png          - largura média de silhueta por nº de grupos
#   cluster_grupos.csv            - grupo de cada local
#   cluster_dados_normalizados.csv- matriz locais x espécies normalizada
#   cluster_braycurtis_dist.csv   - matriz de distância de Bray-Curtis
# =============================================================================

# ---- Parâmetros (ajuste aqui) ------------------------------------------------
ARQUIVO       <- "pncv-2019-analista-por-local-com-aves-somado.xlsx"
ABA           <- "combinado-sem-duplicar"
NORMALIZACAO  <- "total"   # "total" = proporção de cada espécie no local (soma 1)
                           # alternativas do vegan::decostand: "hellinger", "max", "pa"
MIN_REGISTROS <- 1         # locais com menos registros que isto são excluídos
K_GRUPOS      <- NA        # nº de grupos; NA = escolhido pela maior silhueta média
# -----------------------------------------------------------------------------

for (p in c("vegan", "readxl", "cluster"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(vegan); library(readxl); library(cluster)

if (!file.exists(ARQUIVO)) stop("Arquivo não encontrado: ", ARQUIVO,
                                "\nColoque o arquivo na pasta de trabalho: ", getwd())

# ---- 1. Ler e organizar: locais nas linhas, espécies nas colunas -------------
dados <- as.data.frame(read_excel(ARQUIVO, sheet = ABA))
col_locais <- setdiff(names(dados), c("analista", "analista2", "fonte", "all cameras"))
m <- as.matrix(dados[, col_locais])
rownames(m) <- dados$analista
comm <- t(m)                                   # locais x espécies
comm <- comm[, colSums(comm) > 0, drop = FALSE]

n_reg    <- rowSums(comm)
excluidos <- names(n_reg)[n_reg < MIN_REGISTROS]
comm     <- comm[n_reg >= MIN_REGISTROS, , drop = FALSE]

# ---- 2. Normalização ----------------------------------------------------------
comm_norm <- decostand(comm, method = NORMALIZACAO)

# ---- 3. Distância de Bray-Curtis e agrupamento de Ward -----------------------
d_bc <- vegdist(comm_norm, method = "bray")
hc   <- hclust(d_bc, method = "ward.D2")
coph <- cor(cophenetic(hc), d_bc)

# ---- 4. Número de grupos (silhueta) ------------------------------------------
ks  <- 2:min(10, nrow(comm) - 1)
sil <- sapply(ks, function(k) mean(silhouette(cutree(hc, k), d_bc)[, "sil_width"]))
k   <- if (is.na(K_GRUPOS)) ks[which.max(sil)] else K_GRUPOS
grupos <- cutree(hc, k)

# ---- 5. Salvar tabelas --------------------------------------------------------
write.csv(round(comm_norm, 4), "cluster_dados_normalizados.csv")
write.csv(round(as.matrix(d_bc), 4), "cluster_braycurtis_dist.csv")
write.csv(data.frame(local = names(grupos), grupo = grupos, registros = n_reg[names(grupos)]),
          "cluster_grupos.csv", row.names = FALSE)

sink("cluster_resultados.txt")
cat("Cluster dos locais - PNCV 2019\n")
cat("Arquivo:", ARQUIVO, "| aba:", ABA, "\n")
cat("Normalização:", NORMALIZACAO, "| Distância: Bray-Curtis | Ligação: Ward (ward.D2)\n\n")
cat("Locais analisados:", nrow(comm), "| Espécies/categorias:", ncol(comm), "\n")
if (length(excluidos)) cat("Locais excluídos (<", MIN_REGISTROS, "registros):",
                           paste(excluidos, collapse = ", "), "\n")
cat("Correlação cofenética:", round(coph, 3), "\n\n")
cat("Silhueta média por nº de grupos:\n")
print(data.frame(k = ks, silhueta = round(sil, 3)), row.names = FALSE)
cat("\nNº de grupos usado:", k, if (is.na(K_GRUPOS)) "(maior silhueta)" else "(definido)", "\n\n")
for (g in sort(unique(grupos)))
  cat("Grupo", g, ":", paste(names(grupos)[grupos == g], collapse = ", "), "\n")
cat("\nLocais com poucos registros (<= 5) - posição no cluster pouco confiável:\n")
print(sort(n_reg[n_reg <= 5]))
sink()

# ---- 6. Gráficos --------------------------------------------------------------
cores <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e",
           "#e6ab02", "#a6761d", "#666666", "#1f78b4", "#b2df8a")

png("cluster_dendrograma.png", width = 2600, height = 1600, res = 250)
par(mar = c(7, 4.5, 3.5, 1))
plot(hc, hang = -1, main = "Cluster dos locais - Bray-Curtis + Ward, PNCV 2019",
     xlab = "", sub = "", ylab = "Altura (Ward)", cex = 0.75)
rect.hclust(hc, k = k, border = cores[seq_len(k)])
mtext(sprintf("Normalizacao: %s | correlacao cofenetica = %.2f | %d grupos",
              NORMALIZACAO, coph, k), side = 3, line = 0.3, cex = 0.8)
dev.off()

png("cluster_silhueta.png", width = 1600, height = 1200, res = 250)
plot(ks, sil, type = "b", pch = 19, xlab = "Numero de grupos (k)",
     ylab = "Silhueta media", main = "Escolha do numero de grupos")
abline(v = k, lty = 2, col = "grey40")
dev.off()

cat(readLines("cluster_resultados.txt"), sep = "\n")
