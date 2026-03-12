setwd("C:/Users/Public/Documents/Raw_data/GSE279768_RAW")
library(Seurat)
library(Matrix)
library(dplyr)
library(ggplot2)
library(patchwork)
# ================= STEP 3: DEFINE SAMPLE INFO =================
samples <- data.frame(
  gsm = c("GSM8579921","GSM8579922","GSM8579923",
          "GSM8579924","GSM8579925","GSM8579926"),
  sample = c("spleen1","spleen2","spleen3",
             "spleen4","spleen5","spleen6"),
  condition = c("infected","infected","infected",
                "mock","mock","mock"),
  stringsAsFactors = FALSE
)

# ================= STEP 4: LOAD EACH SAMPLE ===================
load_geo_scRNA <- function(gsm, sample_name, condition) {
  
  barcode_file <- list.files(pattern = paste0(gsm, ".*barcodes"))
  feature_file <- list.files(pattern = paste0(gsm, ".*features"))
  matrix_file  <- list.files(pattern = paste0(gsm, ".*matrix"))
  
  mtx <- ReadMtx(
    mtx = matrix_file,
    features = feature_file,
    cells = barcode_file
  )
  
  seu <- CreateSeuratObject(
    counts = mtx,
    project = sample_name,
    min.cells = 3,
    min.features = 200
  )
  
  seu$sample <- sample_name
  seu$condition <- condition
  
  return(seu)
}

# ================= STEP 5: LOAD ALL SAMPLES ===================
seu_list <- list()

for (i in 1:nrow(samples)) {
  
  message("Loading ", samples$sample[i])
  
  seu_list[[ samples$sample[i] ]] <- load_geo_scRNA(
    gsm = samples$gsm[i],
    sample_name = samples$sample[i],
    condition = samples$condition[i]
  )
}

# ================= STEP 6: MERGE SAMPLES ======================
seu <- merge(
  x = seu_list[[1]],
  y = seu_list[-1],
  add.cell.ids = names(seu_list),
  project = "FMDV_scRNA"
)

# ================= STEP 7: QUALITY CONTROL ====================
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^mt-")

VlnPlot(seu,
        features = c("nFeature_RNA","nCount_RNA","percent.mt"),
        ncol = 3)

seu <- subset(seu,
              subset = nFeature_RNA > 300 &
                nFeature_RNA < 6000 &
                percent.mt < 15)

# ================= STEP 8: NORMALIZATION ======================
seu <- NormalizeData(seu)

# ================= STEP 9: VARIABLE FEATURES ==================
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)

# ================= STEP 10: SCALING ===========================
seu <- ScaleData(seu, vars.to.regress = c("nCount_RNA","percent.mt"))

# ================= STEP 11: PCA ===============================
seu <- RunPCA(seu, features = VariableFeatures(seu), npcs = 50)
ElbowPlot(seu)

# ================= STEP 12: CLUSTERING ========================
seu <- FindNeighbors(seu, dims = 1:20)
seu <- FindClusters(seu, resolution = 0.5)

# ================= STEP 13: UMAP ==============================
seu <- RunUMAP(seu, dims = 1:20)
DimPlot(seu, reduction = "umap", label = TRUE)

# ================= STEP 14: FIND MARKERS ======================
Idents(seu) <- "seurat_clusters"

markers <- FindAllMarkers(
  seu,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

top10 <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10)

DoHeatmap(seu,
          features = unique(top10$gene))

# ================= STEP 15: SAVE OBJECT =======================
saveRDS(seu, file = "GSE279768_seurat_object.rds")

# ================= END OF SCRIPT ==============================

