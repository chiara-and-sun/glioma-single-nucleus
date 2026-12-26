# Single-nucleus analysis of two longitudinal glioma samples (GSE326221).
library(Seurat)
library(Azimuth)
library(tidyverse)
set.seed(123)

save_plot <- function(p, name, width=9, height=7) {
  ggsave(file.path("results", paste0(name, ".png")), p, width=width, height=height, dpi=300)
}
load_sample <- function(sample_id, timepoint) {
  path <- file.path("data", "GSE326221_RAW", sample_id)
  if (!dir.exists(path)) stop("Missing input directory: ", path)
  x <- CreateSeuratObject(Read10X(path, gene.column=2, cell.column=1,
    unique.features=TRUE, strip.suffix=FALSE), min.cells=3, project=sample_id)
  x$sample <- sample_id
  x$patient <- "NL01"
  x$timepoint <- timepoint
  x <- NormalizeData(x, verbose=FALSE)
  x <- FindVariableFeatures(x, verbose=FALSE)
  x[["percent.mt"]] <- PercentageFeatureSet(x, pattern="^MT-")
  before <- ncol(x)
  save_plot(VlnPlot(x, c("nCount_RNA", "nFeature_RNA", "percent.mt"), pt.size=0.1), paste0(sample_id,"_qc"), 12, 5)
  x <- subset(x, subset=nFeature_RNA < 10000 & nFeature_RNA > 1000 & percent.mt < 5)
  write_csv(tibble(sample=sample_id, before=before, after=ncol(x)), file.path("results",paste0(sample_id,"_qc.csv")))
  save_plot(FeatureScatter(x, feature1="nCount_RNA", feature2="nFeature_RNA"), paste0(sample_id,"_qc_scatter"))
  x
}
annotate <- function(x, prefix) {
  x <- RunAzimuth(x, reference="humancortexref", query.modality="RNA", umap.name="azimuth.umap")
  for (level in c("predicted.class", "predicted.subclass")) {
    save_plot(DimPlot(x, reduction="umap", group.by=level, label=TRUE)+NoLegend(), paste0(prefix,"_",level))
  }
  save_plot(VlnPlot(x, features=c("predicted.class.score", "predicted.subclass.score"), ncol=2), paste0(prefix,"_annotation_scores"))
  x
}

# Analyze NL01-1 independently.
obj1 <- load_sample("NL01-1", "1")
obj2 <- load_sample("NL01-2", "2")
obj <- ScaleData(obj1, features=rownames(obj1))
obj <- RunPCA(obj, npcs=40, verbose=FALSE)
save_plot(ElbowPlot(obj), "single_elbow")
obj <- RunUMAP(obj, reduction="pca", dims=1:10)
obj <- FindNeighbors(obj, reduction="pca", dims=1:10)
obj <- FindClusters(obj, resolution=0.6)
save_plot(DimPlot(obj, label=TRUE), "single_clusters")
if ("1" %in% levels(Idents(obj))) {
  cluster1.markers <- FindMarkers(obj, ident.1=1, min.pct=0.25)
  cluster1.markers$pct.diff <- cluster1.markers$pct.1 - cluster1.markers$pct.2
  write_csv(as_tibble(cluster1.markers, rownames="geneID"), "results/cluster1_markers.csv")
}
markers <- FindAllMarkers(obj, only.pos=TRUE, min.pct=0.25, logfc.threshold=0.25)
write_csv(markers, "results/all_cluster_markers.csv")
if (nrow(markers)>0) {
  top10 <- markers %>% group_by(cluster) %>% slice_max(avg_log2FC, n=10, with_ties=TRUE)
  save_plot(DoHeatmap(obj, features=unique(top10$gene)), "single_marker_heatmap", 12, 10)
}
obj <- annotate(obj, "single")
marker_panels <- list(c("GFAP","AQP4","OLIG2","PDGFRA","RBFOX3","SNAP25","P2RY12","PECAM1"), c("SOX10","OLIG1","PLP1","MOG","MBP","CSPG4"))
for (i in seq_along(marker_panels)) {
  genes <- intersect(marker_panels[[i]], rownames(obj))
  if (length(genes)) save_plot(FeaturePlot(obj, features=genes, ncol=if(i==1) 4 else 3), paste0("single_marker_panel_",i), 16, 8)
}
saveRDS(obj, "results/single_annotated.rds")

# Merge samples, then compare unintegrated and CCA-integrated embeddings.
obj_merged <- merge(obj1, y=obj2, add.cell.ids=c("obj1","obj2"), project="Combined", merge.data=TRUE)
obj_merged <- NormalizeData(obj_merged)
obj_merged <- FindVariableFeatures(obj_merged)
obj_merged <- ScaleData(obj_merged)
obj_merged <- RunPCA(obj_merged)
save_plot(ElbowPlot(obj_merged), "merged_elbow")
obj_merged <- FindNeighbors(obj_merged, dims=1:10, reduction="pca")
obj_merged <- FindClusters(obj_merged, resolution=0.6, cluster.name="unintegrated_clusters")
obj_merged <- RunUMAP(obj_merged, dims=1:10, reduction="pca", reduction.name="umap.unintegrated")
save_plot(DimPlot(obj_merged, reduction="umap.unintegrated", group.by="timepoint"), "unintegrated_timepoint")
obj_integrated <- IntegrateLayers(object=obj_merged, method=CCAIntegration, orig.reduction="pca", new.reduction="integrated.cca", verbose=FALSE)
obj_integrated[["RNA"]] <- JoinLayers(obj_integrated[["RNA"]])
obj_integrated <- FindNeighbors(obj_integrated, reduction="integrated.cca", dims=1:10)
obj_integrated <- FindClusters(obj_integrated, resolution=0.6)
obj_integrated <- RunUMAP(obj_integrated, dims=1:10, reduction="integrated.cca")
save_plot(DimPlot(obj_integrated, group.by=c("timepoint","seurat_clusters")), "integrated_clusters", 14, 7)
save_plot(DimPlot(obj_integrated, split.by="timepoint", group.by="seurat_clusters", label=TRUE), "integrated_split", 14, 7)
obj_integrated <- annotate(obj_integrated, "integrated")
counts <- table(obj_integrated$sample, obj_integrated$seurat_clusters)
classes <- table(obj_integrated$seurat_clusters, obj_integrated$predicted.subclass)
write.csv(counts, "results/sample_cluster_counts.csv")
write.csv(prop.table(counts, margin=1), "results/sample_cluster_proportions.csv")
write.csv(classes, "results/cluster_subclass_counts.csv")
write.csv(prop.table(classes, margin=1), "results/cluster_subclass_proportions.csv")
saveRDS(obj_integrated, "results/integrated_annotated.rds")
