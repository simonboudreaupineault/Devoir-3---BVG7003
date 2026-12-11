# =============================================================================
# 00_install.R - Installation des paquets nécessaires
# =============================================================================
# À exécuter une seule fois. Prérequis : R (>= 4.0) et RStudio installés
# (voir README.md, section « Installation »).

pkgs <- c("rMVP", "data.table", "dplyr", "ggplot2")

manquants <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(manquants) > 0) {
  install.packages(manquants, repos = "https://cloud.r-project.org")
}

# Vérification
invisible(lapply(pkgs, library, character.only = TRUE))
cat("Tous les paquets sont installés :\n")
print(sapply(pkgs, function(p) as.character(packageVersion(p))))
