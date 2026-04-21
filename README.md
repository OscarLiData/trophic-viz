# 🕸️ OPSNet Editor & LIM Explorer

**OPSNet Editor** est une application **R Shiny** interactive dédiée à l'analyse des réseaux trophiques (food webs). Elle comble le fossé entre la modélisation mathématique rigoureuse (Linear Inverse Modeling - LIM) et l'expertise écologique en offrant une interface visuelle pour créer, éditer et explorer les modèles métaboliques.

Ce projet intègre le package `{samplelim}` pour effectuer un échantillonnage MCMC performant (C++) des espaces de solutions (polytopes).

------------------------------------------------------------------------

## 🚀 Fonctionnalités Clés

1.  Visualisation Structurée

-   **Graphe Trophique Dynamique :** Représentation automatique des compartiments organisés par **niveaux trophiques** (axe Y).
-   **Indicateurs Visuels :** La taille des nœuds est proportionnelle à la biomasse ; l'épaisseur des liens reflète l'intensité des flux.
-   **Interactivité :** Survol (tooltip) pour les détails précis des espèces et des flux.

2.  Édition "No-Code"

-   **Modification en temps réel :** Ajustez les biomasses, changez les niveaux trophiques ou recalibrez les flux directement via l'interface.
-   **Restructuration :** Ajoutez ou supprimez des compartiments et des liens pour tester de nouvelles hypothèses écologiques (ex: introduction d'espèce, scénario climatique) sans toucher au fichier source.

3.  Analyse Mathématique (MCMC)

-   **Intégration `{samplelim}` :** Lancement simplifié des algorithmes MCMC (Mirror Walk / Billiard Walk) pour explorer le polytope des solutions admissibles.

-   **Diagnostics de Convergence :** Visualisation immédiate des "traces" pour valider la qualité de l'échantillonnage.

-   **Distributions de Flux :** Histogrammes interactifs pour chaque interaction trophique.

### 4. Exploration du Polytope 3D

-   **Visualisation inédite :** Projection 3D interactive (rotative et zoomable) du nuage de points des solutions admissibles sur 3 axes au choix, révélant les corrélations complexes entre les flux.

------------------------------------------------------------------------

## 🛠️ Installation

### Prérequis

Vous devez avoir **R** et **RStudio** installés.

### 1. Installation des dépendances

Copiez et exécutez ces lignes dans votre console R pour installer les paquets nécessaires :

``` r
install.packages(c("shiny", "igraph", "plotly", "ggplot2", "stringr", "coda"))
```

### 2. Installation de `{samplelim}`

Ce projet dépend du package `{samplelim}` (basé sur la librairie C++ `volesti`). Assurez-vous de l'avoir installé (via le dépôt GitHub du projet ou le fichier source fourni).

``` r
# Si disponible via devtools/github
# devtools::install_github("GeomScale/volesti") # Dépendance C++
# devtools::install_local("path/to/samplelim.tar.gz") 
```

*(Note : L'application possède un mode simulation si le package n'est pas détecté, pour des besoins de démonstration).*

------------------------------------------------------------------------

## 📖 Utilisation

1.  **Lancer l'application :** Ouvrez le fichier `app.R` (ou le fichier principal du projet) dans RStudio et cliquez sur le bouton **"Run App"**.
2.  **Importer / Charger :**

-   Par défaut, le modèle "Baie de Seine" est chargé.
-   Vous pouvez importer vos propres fichiers de déclaration LIM (`.txt` ou `.input`) via le panneau latéral.

3.  **Éditer la structure :**

-   Utilisez l'onglet **"Édition"** pour modifier les valeurs existantes.
-   Utilisez l'onglet **"Structure"** pour ajouter/supprimer des nœuds.

4.  **Lancer l'analyse :**

-   Allez dans l'onglet **"Analyse MCMC"**.
-   Définissez le nombre de points (ex: 1000 ou 10000).
-   Cliquez sur **"Lancer le calcul"**.

5.  **Explorer :**

-   Visualisez les résultats dans l'onglet principal "Résultats MCMC".
-   Manipulez le cube de solutions dans l'onglet "Polytope 3D".

------------------------------------------------------------------------

## 📂 Structure du Projet

``` bash
.
├── app.R                # Code source principal de l'application Shiny
├── R/
│   ├── parser.R         # Fonctions de lecture/écriture des fichiers LIM
│   └── HpolytopeClass.R # Définition de la classe S4 Hpolytope
├── data/
│   └── BaieSeine.txt    # Fichier modèle par défaut
├── www/                 # Ressources statiques (images, CSS)
└── README.md            # Ce fichier
```

------------------------------------------------------------------------

## 📚 Contexte & Références

Ce projet a été développé dans le cadre de la mission de modernisation des outils d'analyse des réseaux trophiques.

-   **Linear Inverse Modeling (LIM) :** Méthode de reconstruction des flux dans des réseaux sous-déterminés.

-   **Package `{samplelim}` :** Implémentation R/C++ pour l'échantillonnage de polytopes en haute dimension.

-   **Bibliographie :**

-   Girardin et al. (2025) - "Comparing and Updating R Packages Using MCMC Algorithms..."

-   Nogues et al. (2021) - Cumulative Effects... Ecological Indicators.

------------------------------------------------------------------------

**Auteurs :** SEYE Pape Ndiogou, SIDOLI Samuel, LI Oscar
