# =============================================================================
# 03_gwas_rMVP.R - Analyse GWAS avec rMVP
# =============================================================================
# Entrées : output/test_genotype_qc.hmp.txt   (génotypes filtrés, script 02)
#           data/test/test_phenotype.txt      (phénotypes, script 01)
# Sorties : output/mvp.*    fichiers intermédiaires de rMVP (non versionnés)
#           results/<trait>/
#             pvalues.csv                  p-value de chaque SNP, par modèle
#             manhattan.jpg                graphique de Manhattan (3 modèles)
#             qqplot.jpg                   graphique QQ (3 modèles)
#             phenotype_distribution.jpg   distribution du phénotype
#
# À lancer depuis la racine du dépôt.

library(rMVP)

# --- 1. Chargement des données dans rMVP --------------------------------------
# MVP.Data() convertit le HapMap en format rMVP (génotypes codés 0/1/2) et
# calcule en même temps les deux covariables :
#   - fileKin = TRUE : matrice de parenté (VanRaden)
#   - filePC  = TRUE : ACP de la matrice de génotypes (structure de population)
# Les données manquantes sont imputées par l'allèle majoritaire.
MVP.Data(
  fileHMP    = "output/test_genotype_qc.hmp.txt",
  filePhe    = "data/test/test_phenotype.txt",
  sep.phe    = "\t",
  fileKin    = TRUE,
  filePC     = TRUE,
  pcs.keep   = 3,          # nombre de composantes principales gardées
  SNP.impute = "Major",
  out        = "output/mvp"
)

# Lecture des fichiers créés par MVP.Data()
phe     <- read.table("output/mvp.phe", header = TRUE)
geno    <- attach.big.matrix("output/mvp.geno.desc")
map     <- read.table("output/mvp.geno.map", header = TRUE)
kinship <- attach.big.matrix("output/mvp.kin.desc")
pcs     <- bigmemory::as.matrix(attach.big.matrix("output/mvp.pc.desc"))

cat("Phénotypes :", nrow(phe), "individus x", ncol(phe) - 1, "trait(s)\n")
cat("Génotypes  :", nrow(map), "SNP\n")

# Seuil de significativité : Bonferroni, 0.05 / nombre de SNP
seuil <- 0.05 / nrow(map)

# --- 2. GWAS, un trait à la fois ----------------------------------------------
# Trois modèles, du plus simple au plus complet :
#   GLM     : phénotype ~ SNP + ACP            (rapide, mais faux positifs)
#   MLM     : phénotype ~ SNP + ACP + parenté  (corrige mieux la structure)
#   FarmCPU : alterne effets fixes et aléatoires
#             (bon compromis puissance / faux positifs)
traits <- names(phe)[-1]

for (trait in traits) {
  cat("\n===== Trait :", trait, "=====\n")
  dossier <- file.path("results", trait)
  dir.create(dossier, showWarnings = FALSE, recursive = TRUE)

  resultats <- MVP(
    phe         = phe[, c("Taxa", trait)],
    geno        = geno,
    map         = map,
    K           = kinship,
    CV.GLM      = pcs,
    CV.MLM      = pcs,
    CV.FarmCPU  = pcs,
    method      = c("GLM", "MLM", "FarmCPU"),
    file.output = FALSE    # on écrit nous-mêmes les fichiers, plus bas
  )

  # --- 3. Tableau des p-values ------------------------------------------------
  # La 3e colonne de chaque résultat contient la p-value.
  pvalues <- data.frame(
    map[, c("SNP", "CHROM", "POS", "A1", "A2")],
    MAF     = resultats$map$MAF,
    GLM     = resultats$glm.results[, 3],
    MLM     = resultats$mlm.results[, 3],
    FarmCPU = resultats$farmcpu.results[, 3]
  )
  write.csv(pvalues, file.path(dossier, "pvalues.csv"), row.names = FALSE)

  # --- 4. Graphiques ----------------------------------------------------------
  # Manhattan : un panneau par modèle. QQ : les trois modèles superposés.
  MVP.Report(
    pvalues[, c("SNP", "CHROM", "POS", "GLM", "MLM", "FarmCPU")],
    plot.type = c("m", "q"),
    multracks = TRUE,
    threshold = seuil,     # ligne pointillée : seuil de Bonferroni
    file.type = "jpg",
    outpath   = dossier
  )
  MVP.Hist(phe[, c("Taxa", trait)], file.type = "jpg", outpath = dossier)

  # rMVP produit des noms de fichiers peu lisibles : on garde les graphiques
  # utiles sous un nom simple et on supprime les autres.
  fichiers <- list.files(dossier, pattern = "\\.jpg$", full.names = TRUE)
  file.rename(grep("Multracks-Manhattan", fichiers, value = TRUE),
              file.path(dossier, "manhattan.jpg"))
  file.rename(grep("Multraits-QQplot", fichiers, value = TRUE),
              file.path(dossier, "qqplot.jpg"))
  file.rename(grep("Phe_Dist", fichiers, value = TRUE),
              file.path(dossier, "phenotype_distribution.jpg"))
  file.remove(list.files(dossier, pattern = "Multra", full.names = TRUE))
}

cat("\nRésultats écrits dans results/<trait>/\n")
