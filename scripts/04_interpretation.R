# =============================================================================
# 04_interpretation.R - Interprétation des résultats
# =============================================================================
# Entrée  : results/<trait>/pvalues.csv    (script 03)
# Sorties : results/<trait>/lambda.csv            inflation par modèle
#           results/<trait>/significant_snps.csv  SNP significatifs (FDR et Bonferroni)
#
# À lancer depuis la racine du dépôt.

modeles <- c("GLM", "MLM", "FarmCPU")
traits  <- list.dirs("results", full.names = FALSE, recursive = FALSE)
traits  <- setdiff(traits, "qc")

for (trait in traits) {
  cat("\n===== Trait :", trait, "=====\n")
  dossier <- file.path("results", trait)
  pvalues <- read.csv(file.path(dossier, "pvalues.csv"))

  # --- 1. Seuils de significativité -------------------------------------------
  # Bonferroni : 0.05 / nombre de SNP. Très strict : contrôle le risque d'avoir
  #              ne serait-ce qu'un seul faux positif.
  # FDR        : seuil utilisé dans l'article (q-value < 0.05). Plus permissif :
  #              accepte qu'environ 5 % des SNP retenus soient des faux positifs.
  seuil <- 0.05 / nrow(pvalues)
  cat("Seuil de Bonferroni : 0.05 /", nrow(pvalues), "=", signif(seuil, 3),
      "( -log10 =", round(-log10(seuil), 2), ")\n")

  # --- 2. Facteur d'inflation génomique (lambda) ------------------------------
  # lambda = médiane des chi2 observés / médiane attendue sous H0 (0.456).
  #   lambda ~ 1 : pas d'inflation
  #   lambda > 1 : inflation (structure de population mal corrigée)
  #   lambda < 1 : test conservateur
  lambda <- sapply(modeles, function(m) {
    chi2 <- qchisq(pvalues[[m]], df = 1, lower.tail = FALSE)
    median(chi2, na.rm = TRUE) / qchisq(0.5, df = 1)
  })
  lambda <- data.frame(modele = modeles, lambda = round(lambda, 3))
  print(lambda, row.names = FALSE)
  write.csv(lambda, file.path(dossier, "lambda.csv"), row.names = FALSE)

  # --- 3. SNP significatifs ---------------------------------------------------
  # On garde les SNP avec q-value < 0.05 (FDR, comme l'article) ; la colonne
  # "bonferroni" indique ceux qui passent aussi le seuil plus strict.
  # Un tableau par modèle, puis on les empile.
  significatifs <- do.call(rbind, lapply(modeles, function(m) {
    q <- p.adjust(pvalues[[m]], method = "BH")   # q-values (FDR)
    s <- which(q < 0.05)
    data.frame(modele     = rep(m, length(s)),
               pvalues[s, c("SNP", "CHROM", "POS", "MAF")],
               p_value    = pvalues[s, m],
               q_value    = q[s],
               bonferroni = pvalues[s, m] < seuil)
  }))

  # Résumé à l'écran : nombre de SNP par modèle et par seuil
  resume <- data.frame(
    modele     = modeles,
    fdr        = sapply(modeles, function(m) sum(significatifs$modele == m)),
    bonferroni = sapply(modeles, function(m)
      sum(significatifs$modele == m & significatifs$bonferroni))
  )
  print(resume, row.names = FALSE)

  write.csv(significatifs, file.path(dossier, "significant_snps.csv"),
            row.names = FALSE)
}
