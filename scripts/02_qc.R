# =============================================================================
# 02_qc.R - Contrôle de qualité des génotypes
# =============================================================================
# Entrée  : data/test/test_genotype.hmp.txt
# Sorties : output/test_genotype_qc.hmp.txt   (génotypes filtrés)
#           results/qc/qc_summary.txt         (nombre de SNP à chaque étape)
#
# Filtres appliqués :
#   1. génotypes hétérozygotes (codes IUPAC) mis à NA : le SNP est conservé
#      (lignées de soya fixées : ce sont probablement des erreurs de génotypage)
#   2. SNP avec plus de 20 % de données manquantes retirés
#   3. SNP avec MAF < 0.05 retirés
# Les données manquantes restantes seront imputées par rMVP (script 03).
#
# À lancer depuis la racine du dépôt.

library(data.table)

max_manquant <- 0.20
maf_min      <- 0.05

# --- 1. Lecture ---------------------------------------------------------------
geno <- fread("data/test/test_genotype.hmp.txt")

infos  <- geno[, 1:11]                    # description des SNP
appels <- as.matrix(geno[, -(1:11)])      # génotypes : 1 ligne = 1 SNP

n_depart <- nrow(appels)
cat("Départ :", n_depart, "SNP x", ncol(appels), "individus\n")

# --- 2. Hétérozygotes et "N" -> NA --------------------------------------------
# Tout ce qui n'est pas A, C, G ou T devient une donnée manquante.
appels[!appels %in% c("A", "C", "G", "T")] <- NA
cat("Génotypes mis à NA :", sum(is.na(appels)), "\n")

# --- 3. Taux de données manquantes ------------------------------------------
manquant_snp <- rowMeans(is.na(appels))   # par SNP
manquant_ind <- colMeans(is.na(appels))   # par individu

cat("Individus avec plus de", max_manquant * 100, "% de manquants :",
    sum(manquant_ind > max_manquant), "\n")

garder_manquant <- manquant_snp <= max_manquant
cat("SNP retirés (manquants >", max_manquant * 100, "%) :", sum(!garder_manquant), "\n")

# --- 4. Fréquence de l'allèle mineur (MAF) -----------------------------------
# Premier allèle de la colonne "alleles" (ex. "A/G" -> "A")
allele1 <- substr(infos$alleles, 1, 1)

# Fréquence de cet allèle chez chaque SNP (les NA sont ignorés)
freq1 <- rowMeans(appels == allele1, na.rm = TRUE)

# MAF = fréquence du moins fréquent des deux allèles
maf <- pmin(freq1, 1 - freq1)

garder_maf <- maf >= maf_min
n_retires_maf <- sum(garder_manquant & !garder_maf)   # parmi ceux qui restaient
cat("SNP retirés (MAF <", maf_min, ") :", n_retires_maf, "\n")

# --- 5. Application des filtres ----------------------------------------------
garder <- garder_manquant & garder_maf
cat("SNP conservés :", sum(garder), "sur", n_depart, "\n")

appels[is.na(appels)] <- "N"   # code HapMap d'une donnée manquante
geno_qc <- cbind(infos[garder], appels[garder, ])

# --- 6. Écriture -------------------------------------------------------------
dir.create("output",  showWarnings = FALSE)
dir.create("results/qc", showWarnings = FALSE, recursive = TRUE)
fwrite(geno_qc, "output/test_genotype_qc.hmp.txt", sep = "\t", na = "NA", quote = FALSE)

resume <- data.frame(
  etape = c("Départ",
            paste0("Manquants > ", max_manquant * 100, " %"),
            paste0("MAF < ", maf_min),
            "Conservés"),
  n_snp = c(n_depart, -sum(!garder_manquant), -n_retires_maf, sum(garder))
)
write.table(resume, "results/qc/qc_summary.txt", sep = "\t", row.names = FALSE, quote = FALSE)
print(resume)
