# =============================================================================
# 00_install.R - Installation des paquets nécessaires
# =============================================================================
# À exécuter une seule fois. Prérequis : R installé (voir README.md).
#
#   rMVP       : analyse GWAS (installe aussi bigmemory, utilisé par rMVP)
#   data.table : lecture et écriture rapide des gros fichiers texte

pkgs <- c("rMVP", "data.table")

manquants <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(manquants) > 0) {
  install.packages(manquants, repos = "https://cloud.r-project.org")
}

# Vérification
invisible(lapply(pkgs, library, character.only = TRUE))
cat("Tous les paquets sont installés :\n")
print(sapply(pkgs, function(p) as.character(packageVersion(p))))
