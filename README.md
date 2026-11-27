# scRNAseq – Expresión diferencial y análisis de rutas en single-cell RNA-seq

Pipeline en **R** para analizar datos de *single-cell RNA-seq* (10x Genomics) con **Seurat**. Cubre todo el recorrido: desde el preprocesado de las muestras hasta la **expresión génica diferencial (DGE) por pseudobulk** y el **análisis de enriquecimiento de rutas (GSEA)** con Reactome y MSigDB. Cada análisis se hace sobre la muestra completa y también por clúster celular.

Las comparaciones se hacen entre los niveles de la variable `Batch` del objeto Seurat (por ejemplo `Golden` frente a `OOS`), con un ajuste por el chip de preparación de librería (`LibraryPreparationChip`).

---

## Estructura del repositorio

```
.
├── functions_preprocessing.R      # Creación de objetos Seurat, QC, normalización, PCA/UMAP, clustering
├── functions_dge_pathways.R       # Volcano plots, GSEA (Reactome / MSigDB), utilidades de resultados
├── functions_visualizations.R     # UMAPs, proporciones por fase/clúster, sina plots de NES
│
├── 1_cluster_analysis.R                                   # Rutas que caracterizan cada clúster
├── 2_perf_dge_pseudobulk_and_cluster.R                    # DGE por pares (A vs B)
├── 3_perf_pathway_pseudobulk_and_cluster.R                # GSEA sobre los resultados del script 2
├── 4_perf_update_pathway_pseudobulk_and_cluster_levels.R  # Asigna categorías (niveles) a las rutas Reactome
├── 5_perf_dge_weighted_pseudobulk_and_cluster_VELSERA.R   # DGE uno contra el resto (resto agrupado)
├── 6_perf_pathway_weighted_pseudobulk_and_cluster_VELSERA.R  # GSEA sobre los resultados del script 5
├── 7_perf_dge_weighted_pseudobulk_and_cluster_CONTRAST.R  # DGE uno contra el resto mediante contraste
└── 8_perf_pathway_weighted_pseudobulk_and_cluster_CONTRAST.R # GSEA sobre los resultados del script 7
```

---

## Flujo de trabajo

```
Datos 10x ──► functions_preprocessing.R ──► Objeto Seurat integrado y con clústeres
                                                 │
        ┌────────────────────────────────────────┼─────────────────────────────────────┐
        ▼                                        ▼                                     ▼
 1_cluster_analysis.R              2_perf_dge (pares)                    5_perf_dge (1 vs resto)
 (rutas por clúster)                     │                                7_perf_dge (contraste)
                                         ▼                                     │
                                  3_perf_pathway                         6 / 8_perf_pathway
                                         │                                     │
                                         └──────────► 4_perf_update_levels ◄───┘
```

### 0. Preprocesado (`functions_preprocessing.R`)

Funciones para preparar el objeto Seurat antes de los scripts numerados:

| Función | Qué hace |
|---|---|
| `generateSeuratObject()` / `generateSeuratObjectH5()` | Lee las matrices 10x (carpeta o `.h5`), crea el objeto Seurat, añade los metadatos de la muestra (donante, paso de fabricación, estimulación, chip…) y calcula `% MT` |
| `qcSeuratObject()` | Filtra células por nº de UMIs, nº de genes y % mitocondrial |
| `qcViolinPlots()` / `qcFinalViolinPlot()` | Gráficos de violín de las métricas de QC |
| `preprocessSeuratObject*()` | `LogNormalize` → 2000 genes variables (`vst`) → puntuación de ciclo celular → escalado (con regresión opcional de S/G2M) → PCA → UMAP |
| `preprocessSeuratObject_cluster()` | `FindNeighbors` + `FindClusters` a la resolución indicada |
| `getGeneExpression()` / `getExpressionDataDT()` | Extraen la expresión de genes con sus metadatos para hacer gráficos |

Los objetos intermedios se guardan en `~/SeuratObjects/Merged_SeuratObjects/`.

### 1. Caracterización de clústeres (`1_cluster_analysis.R`)

- Calcula marcadores de cada clúster frente al resto con `presto::wilcoxauc`.
- Lanza un GSEA por clúster con **Reactome**, **MSigDB C2:CP** (rutas canónicas) y **MSigDB Hallmarks (H)**, ordenando los genes por **AUC**.
- Usa la resolución `RNA_snn_res.0.1`.

### 2–3. DGE y rutas por pares

- **Script 2:** agrega los conteos por muestra (`FiralisID`) con `aggregateAcrossCells` y hace la DGE con `scran::pseudoBulkDGE` (edgeR) usando el diseño `~ LibraryPreparationChip + Batch`. Compara todas las parejas de niveles de `Batch` (la tercera pareja se reordena a `OOS` vs `Golden` para coincidir con los análisis de Velsera). Lo hace a dos niveles:
  - **Pseudobulk total** (todas las células de la muestra)
  - **Por clúster** (muestra × clúster)

  Genera un volcano plot (`EnhancedVolcano`) por comparación con los 10 genes más sobreexpresados y los 10 más infraexpresados entre los significativos (FDR ≤ 0,05).
- **Script 3:** lee los resultados de DGE y lanza un GSEA (`fgsea`) con el ranking `-log10(p) × signo(logFC)`.

### 4. Niveles de ruta (`4_perf_update_pathway_pseudobulk_and_cluster_levels.R`)

Completa la columna `pathway_level` (categoría Reactome de nivel superior) de los resultados de rutas a partir de un Excel curado a mano. Al terminar indica si alguna ruta todavía no tiene categoría, lo que significa que hay que actualizar el Excel.

### 5–6. Uno contra el resto: resto agrupado ("VELSERA")

Para cada nivel de `Batch` (A), el resto de niveles se juntan en un solo grupo (p. ej. `BC`) y se hace A vs BC con el mismo diseño. El script 6 lanza el GSEA sobre esos resultados. Los ficheros de salida llevan el prefijo `Weighted_`.

### 7–8. Uno contra el resto mediante contraste ("CONTRAST")

Con el diseño `~ 0 + LibraryPreparationChip + Batch` se construye con `limma::makeContrasts` el contraste:

```
A - (B + C + ...) / n
```

Así cada grupo se compara con la **media** del resto, de modo que todos los grupos pesan lo mismo aunque tengan distinto número de muestras. El script 8 lanza el GSEA correspondiente. Los ficheros de salida llevan el sufijo `_CONTRAST`.

---

## Análisis de rutas (detalle)

`getReactome()` y `getMSigDbPathways()` (en `functions_dge_pathways.R`):

1. Convierten los símbolos génicos a ENTREZ (`org.Hs.eg.db`) en el caso de Reactome.
2. Construyen los conjuntos de genes: replican `fgsea::reactomePathways()` y añaden el **nivel superior** de cada ruta, o usan `msigdbr` para C2:CP y H.
3. Ordenan los genes por la métrica de ranking (por defecto `-log10(PValue) × signo(logFC)`, o la columna indicada en `rank_metric`, p. ej. `auc`).
4. Ejecutan `fgsea` y `collapsePathways` (sobre rutas con p < 0,01) para separar **rutas principales** (*main*) y **rutas padre** (*parent*) de las redundantes.

Cada análisis produce tres tablas: **All**, **Main** y **Parent** pathways.

---

## Resultados

Todas las rutas son relativas a `~/Results/<analysis_directory>/` (por defecto `velsera_object/`):

| Carpeta | Contenido |
|---|---|
| `Cluster_analysis/` | `{All,Main,Parent}_path_results_total_pseudobulk.tsv` (script 1) |
| `DGE_results/` | `All_DGE_results_*`, `Weighted_DGE_results_*`, `Weighted_DGE_results_*_CONTRAST` (`total_pseudobulk` y `per_cluster`) |
| `pathway_results/` | `{All,Main,Parent}_path_results_*`, con las variantes `Weighted_` y `_CONTRAST` |
| `~/Results_plots/<analysis_directory>/volcano_plots/` | Volcano plots en PNG por comparación y por clúster |

Columnas principales:
- **DGE:** `logFC`, `PValue`, `FDR`, `gene_name`, `group1`, `group2`, `group` (`group2_vs_group1`), y además `cluster` y `clust_res` en los análisis por clúster.
- **Rutas:** `pathway`, `pval`, `padj`, `NES`, `size`, `leadingEdge`, `pathway_level`, `database`, más las columnas de grupo y clúster.

---

## Requisitos

**R ≥ 4.3** con los siguientes paquetes:

- *CRAN:* `Seurat` (v5), `tidyverse` (`dplyr`, `tibble`, `stringr`, `ggplot2`), `data.table`, `openxlsx`, `cowplot`, `ggforce`, `knitr`, `rlang`, `msigdbr` (≥ 10, por el uso de los argumentos `collection` / `subcollection`)
- *Bioconductor:* `SingleCellExperiment`, `scuttle`, `scran`, `edgeR`, `limma`, `fgsea`, `reactome.db`, `AnnotationDbi`, `org.Hs.eg.db`, `EnsDb.Hsapiens.v86`, `EnhancedVolcano`
- *GitHub:* `presto` (`immunogenomics/presto`)

```r
install.packages(c("Seurat", "tidyverse", "data.table", "openxlsx", "cowplot", "ggforce", "msigdbr"))
BiocManager::install(c("SingleCellExperiment", "scuttle", "scran", "edgeR", "limma", "fgsea",
                       "reactome.db", "AnnotationDbi", "org.Hs.eg.db", "EnsDb.Hsapiens.v86",
                       "EnhancedVolcano"))
remotes::install_github("immunogenomics/presto")
```

> Los scripts **no cargan las librerías** con `library()`. Hay que cargarlas en la sesión antes de ejecutarlos.

### Ficheros externos necesarios

| Ruta | Uso |
|---|---|
| `~/functions/functions_dge_pathways.R` | Los scripts cargan las funciones desde aquí (copia o enlaza los ficheros `functions_*.R`) |
| `~/SeuratObjects/Merged_SeuratObjects/merged_samples_all_clustered.rds` | Objeto Seurat de entrada |
| `~/Data/Reactome_Files/reactome_variables.R` | Define `levelname_assignments` (ID de nivel → nombre) |
| `~/Data/Reactome_Files/Complex_2_Pathway_human.txt` | Relación ruta → ruta de nivel superior ([descarga de Reactome](https://reactome.org/download-data)) |
| `~/Data/Reactome_Files/manual_categories_excel.xlsx` | Categorías de ruta curadas a mano (hoja `all`) |
| `~/Data/color_vectors.Rdata` | Paletas de color para `functions_visualizations.R` |

El objeto Seurat debe incluir en sus metadatos al menos: `Batch`, `FiralisID`, `Donor`, `LibraryPreparationChip` y una columna de clústeres (`RNA_snn_res.*`).

---

## Uso

Los scripts están pensados para ejecutarse **en orden y en la misma sesión de R**: cada uno empieza con `rm(list = ls()[!grepl("seurat", ls())])`, que mantiene el objeto `seurat.merged` en memoria. Los scripts 2 y 3 no cargan el objeto, así que antes hay que ejecutar el 1 o cargar el `.rds` a mano.

```r
# 1. Cargar librerías y el objeto
library(Seurat); library(scran); library(fgsea)  # etc.
seurat.merged <- readRDS("~/SeuratObjects/Merged_SeuratObjects/merged_samples_all_clustered.rds")
seurat.merged$seurat_clusters <- seurat.merged$RNA_snn_res.0.1

# 2. Ejecutar el pipeline deseado
source("2_perf_dge_pseudobulk_and_cluster.R")
source("3_perf_pathway_pseudobulk_and_cluster.R")
source("4_perf_update_pathway_pseudobulk_and_cluster_levels.R")
```

Parámetros que se cambian al principio de cada script:
- `cluster_res`: resolución de clustering (`RNA_snn_res.0.1` por defecto; `0.3` en el script 6)
- `analysis_directory`: subcarpeta de resultados
- `title_prefix`: prefijo para los títulos de los gráficos
- `msig_databases`: colecciones de MSigDB (`C2`, `H`)

---

## Visualización (`functions_visualizations.R`)

- `myDimPlot()`: UMAP personalizado (agrupación, división en paneles, colores, etiquetas)
- `plot_percentage_cc()` / `plot_percentage_cluster()`: proporción de fases del ciclo celular o de clústeres por variable de metadatos
- `create_sina_plot()`: distribución de NES por categoría de ruta

`functions_dge_pathways.R` incluye además funciones auxiliares para seleccionar y preparar rutas para heatmaps: `getImportantPathways()`, `addPathwayCategory()`, `preparePathwayData()` y `segregateIntoSeveralColumns()`.
