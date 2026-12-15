# Devoir 3 – GWAS de la fixation symbiotique de l'azote chez le soya africain

Guide étape par étape pour réaliser une analyse d'association pangénomique (GWAS) avec le paquet R **rMVP**, à partir des données de l'article [*« Genome-Wide Association Analyses Reveal the Genetic Basis of Symbiotic Nitrogen Fixation in African Soybean »*](https://link.springer.com/article/10.1007/s00122-019-03499-7) (*Theoretical and Applied Genetics*, 2020).

## Prérequis

- [R](https://cran.r-project.org/) (version 4.0 ou plus récente recommandée) : obligatoire.
- [RStudio](https://posit.co/download/rstudio-desktop/) : facultatif, pour travailler dans une interface graphique.

> Tous les scripts utilisent des chemins relatifs et doivent donc toujours être lancés depuis la **racine du dépôt**.

## 1. Données

Le dépôt contient un **jeu de données de test** dans `data/test/` : le trait
**SDW** (poids sec des parties aériennes) et les SNP du **chromosome 19**.
Il suffit pour exécuter toute l'analyse, sans rien télécharger.

Les données complètes sont disponibles sur
[Figshare](https://figshare.com/projects/Genome-Wide_Association_Analyses_Reveal_the_Genetic_Basis_of_Symbiotic_Nitrogen_Fixation_in_African_Soybean/65885).
Elles ne sont nécessaires que pour recréer le jeu de test ou en créer un autre
(autre trait ou autre chromosome, voir section 3.1). Il faut alors placer ces
deux fichiers dans `data/` :

| Fichier | Contenu |
|---|---|
| `African_SNPs.hmp.txt` | génotypes des lignées de soya
| `Phenotype_African.txt` | phénotypes des lignées de soya |

## 2. Installation

### 2.1 Télécharger le dépôt

```bash
git clone https://github.com/simonboudreaupineault/Devoir-3---BVG7003.git
cd Devoir-3---BVG7003
```

### 2.2 Installer les paquets

Le script `scripts/00_install.R` installe les deux paquets utilisés par
l'analyse, s'ils ne sont pas déjà installés :

- [rMVP](https://github.com/xiaolei-lab/rMVP) : analyse GWAS ;
- [data.table](https://cran.r-project.org/package=data.table) : lecture rapide
  des gros fichiers de génotypes.

**Dans un terminal**, depuis la racine du dépôt :

```bash
Rscript scripts/00_install.R
```

**Dans RStudio** :

1. Définir la racine du dépôt comme répertoire de travail :
   **Session → Set Working Directory → Choose Directory…**
2. Exécuter le script dans la console :
   ```r
   source("scripts/00_install.R")
   ```

## 3. Prétraitement

Le prétraitement prépare les données pour rMVP, en deux scripts :

1. `01_prepare_data.R` met en forme les fichiers bruts et crée le jeu de données
   de test (section 3.1).
2. `02_qc.R` retire les SNP de mauvaise qualité ou trop rares (section 3.2).

### 3.1 Formatage des fichiers et création du jeu de test

> Cette étape est **facultative** : le jeu de test qu'elle produit est déjà
> inclus dans `data/test/`. Elle nécessite les données complètes de Figshare
> (section 1).

```bash
Rscript scripts/01_prepare_data.R
```

Le script :

1. **Harmonise les noms des lignées.** Le fichier de phénotypes écrit
   `TGx 1951-9F` et celui de génotypes `1951-9F` : le préfixe `TGx ` est retiré.
2. **Renomme les colonnes de phénotypes** sans espaces ni `/`
   (ex. `NDW/SDW ratio` → `NDW_SDW_ratio`).
3. **Garde les lignées présentes dans les deux fichiers** (281 sur 298) : une
   lignée sans phénotype ne peut pas être utilisée.
4. **Extrait le jeu de test** : un trait et un chromosome.

Fichiers produits dans `data/test/` :

| Fichier | Contenu |
|---|---|
| `test_genotype.hmp.txt` | génotypes du chromosome 19 (3 760 SNP × 281 lignées) |
| `test_phenotype.txt` | nom de la lignée (`Taxa`) et valeur de SDW |

Les paramètres `trait` et `chromosome`, en haut du script, définissent le jeu
de test. Par exemple :

```r
trait      <- "RDW"  # poids sec des racines
chromosome <- 17
```

### 3.2 Contrôle de qualité

```bash
Rscript scripts/02_qc.R
```

Le script retire les SNP qui donneraient des résultats peu fiables :

1. **Génotypes hétérozygotes transformés en données manquantes.** 
2. **SNP avec plus de 20 % de données manquantes retirés.**
3. **SNP avec une fréquence de l'allèle mineur (MAF) < 0,05 retirés.**

Résultat sur le jeu de test (`results/qc/qc_summary.txt`) :

| Étape | SNP |
|---|---|
| Départ | 3 760 |
| Manquants > 20 % | −0 |
| MAF < 0,05 | −2 438 |
| **Conservés** | **1 322** |

Le filtre MAF retire beaucoup de SNP : la collection contient de nombreux
variants rares. Le fichier filtré est écrit dans `output/` (non versionné).

## 4. Analyse GWAS

```bash
Rscript scripts/03_gwas_rMVP.R
```

Le script `03_gwas_rMVP.R` charge les données dans rMVP, calcule les
covariables, puis teste l'association entre chaque SNP et le phénotype avec
trois modèles.

**Documentation de rMVP :** [guide d'utilisation (GitHub)](https://github.com/xiaolei-lab/rMVP) et
[wiki](https://github.com/xiaolei-lab/rMVP/wiki). Article de référence :
[Yin *et al.*, 2021](https://doi.org/10.1016/j.gpb.2020.10.007).

### 4.1 Chargement des données et calcul des covariables

La fonction `MVP.Data()` convertit les fichiers texte au format de rMVP :

```r
MVP.Data(
  fileHMP    = "output/test_genotype_qc.hmp.txt",  # génotypes filtrés (section 3.2)
  filePhe    = "data/test/test_phenotype.txt",     # phénotype
  sep.phe    = "\t",
  fileKin    = TRUE,       # calcule la matrice de parenté
  filePC     = TRUE,       # calcule l'ACP
  pcs.keep   = 3,          # nombre de composantes principales gardées
  SNP.impute = "Major",    # données manquantes -> allèle majoritaire
  out        = "output/mvp"
)
```

Elle fait quatre choses :

1. **Recode les génotypes en 0, 1 ou 2**, le nombre de copies d'un des deux
   allèles.
2. **Impute les données manquantes** par l'allèle majoritaire.
3. **Calcule la matrice de parenté** (méthode de VanRaden).
4. **Calcule les composantes principales** de la matrice de génotypes (ACP).

Les fichiers produits sont écrits dans `output/` (non versionné) :

| Fichier | Contenu |
|---|---|
| `mvp.geno.bin`, `mvp.geno.desc` | matrice de génotypes (0/1/2), stockée sur disque |
| `mvp.geno.map` | position de chaque SNP (`SNP`, `CHROM`, `POS`, allèles) |
| `mvp.geno.ind` | liste des lignées |
| `mvp.phe` | phénotype, dans le même ordre que les génotypes |
| `mvp.kin.bin`, `mvp.kin.desc` | matrice de parenté |
| `mvp.pc.bin`, `mvp.pc.desc` | composantes principales |

Le script les relit ensuite pour les donner aux modèles :

```r
phe     <- read.table("output/mvp.phe", header = TRUE)
geno    <- attach.big.matrix("output/mvp.geno.desc")
map     <- read.table("output/mvp.geno.map", header = TRUE)
kinship <- attach.big.matrix("output/mvp.kin.desc")
pcs     <- bigmemory::as.matrix(attach.big.matrix("output/mvp.pc.desc"))
```

### 4.2 Exécution des modèles

La fonction `MVP()` teste chaque SNP avec trois modèles :

```r
resultats <- MVP(
  phe         = phe[, c("Taxa", trait)],
  geno        = geno,
  map         = map,
  K           = kinship,                    # matrice de parenté
  CV.GLM      = pcs,                        # ACP comme covariables
  CV.MLM      = pcs,
  CV.FarmCPU  = pcs,
  method      = c("GLM", "MLM", "FarmCPU"),
  file.output = FALSE                       # fichiers écrits par le script
)
```

| Modèle | Covariables | Référence |
|---|---|---|
| **GLM** (modèle linéaire général) | ACP | [Price *et al.*, 2006](https://doi.org/10.1038/ng1847) |
| **MLM** (modèle linéaire mixte) | ACP + parenté | [Yu *et al.*, 2006](https://doi.org/10.1038/ng1702) |
| **FarmCPU** | ACP + SNP principaux | [Liu *et al.*, 2016](https://doi.org/10.1371/journal.pgen.1005767) |

Le script analyse chaque trait du fichier de phénotypes à tour de rôle.

### 4.3 Fichiers de sortie

Pour chaque trait, le script crée un dossier `results/<trait>/` :

| Fichier | Contenu |
|---|---|
| `pvalues.csv` | p-value de chaque SNP pour chaque modèle |
| `manhattan.jpg` | graphique de Manhattan, un panneau par modèle |
| `qqplot.jpg` | graphique QQ, les trois modèles superposés |
| `phenotype_distribution.jpg` | distribution du phénotype |

Les graphiques sont produits avec `MVP.Report()` et `MVP.Hist()`. La ligne
pointillée rouge des graphiques de Manhattan correspond au seuil de Bonferroni
(0,05 / nombre de SNP).

## 5. Résultats

```bash
Rscript scripts/04_interpretation.R
```

Le script `04_interpretation.R` lit les p-values produites à la section 4 et,
pour chaque trait, calcule le facteur d'inflation (λ) de chaque modèle et
extrait les SNP significatifs selon deux seuils :

- **Bonferroni** : p < 0,05 / 1 322 SNP = 3,78 × 10⁻⁵ (−log10 = 4,42) ;
- **FDR** (*false discovery rate*, seuil utilisé dans l'article) : q-value < 0,05.

Les résultats ci-dessous sont ceux du jeu de test (trait SDW, chromosome 19,
278 lignées avec une valeur de SDW). Ils sont fournis dans `results/` à titre
de référence.

### 5.1 Distribution du phénotype

![Distribution de SDW](results/SDW/phenotype_distribution.jpg)

La distribution de SDW est à peu près normale (moyenne 9,13, écart-type 2,66),
ce qui convient aux modèles linéaires utilisés : aucune transformation n'est
nécessaire.

### 5.2 Graphique de Manhattan

Un panneau par modèle. La ligne pointillée rouge correspond au seuil de
Bonferroni.

![Graphique de Manhattan](results/SDW/manhattan.jpg)

### 5.3 Graphique QQ

![Graphique QQ](results/SDW/qqplot.jpg)

Facteur d'inflation génomique (`results/SDW/lambda.csv`) :

| Modèle | λ |
|---|---|
| GLM | 2,78 |
| MLM | 1,23 |
| FarmCPU | 0,80 |

### 5.4 SNP significatifs

Nombre de SNP significatifs par modèle (`results/SDW/significant_snps.csv`) :

| Modèle | FDR < 0,05 | Bonferroni |
|---|---|---|
| GLM | 140 | 8 |
| MLM | 0 | 0 |
| FarmCPU | 4 | 1 |

SNP significatifs au seuil de Bonferroni, tous sur le chromosome 19 :

| Modèle | Position (pb) | MAF | p-value |
|---|---|---|---|
| GLM | 39 775 473 | 0,31 | 5,1 × 10⁻⁶ |
| GLM | 39 775 479 | 0,31 | 5,1 × 10⁻⁶ |
| GLM | 39 775 491 | 0,31 | 5,1 × 10⁻⁶ |
| GLM | 39 776 065 | 0,31 | 5,1 × 10⁻⁶ |
| GLM | 39 937 632 | 0,31 | 5,1 × 10⁻⁶ |
| GLM | 39 937 682 | 0,31 | 5,1 × 10⁻⁶ |
| GLM | 39 939 106 | 0,36 | 2,7 × 10⁻⁶ |
| GLM | 39 939 291 | 0,31 | 5,1 × 10⁻⁶ |
| **FarmCPU** | **39 939 106** | **0,36** | **1,3 × 10⁻⁶** |

Avec le seuil FDR, FarmCPU retient aussi trois SNP proches du seuil
(q = 0,042) : 35 821 149, 41 089 392 et 41 738 823 pb.

## 6. Interprétation
<!-- TODO -->
