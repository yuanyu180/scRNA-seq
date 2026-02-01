## 环境设置
Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
rm(list = ls())

setwd("C:\\Users")

library(Seurat)
library(dplyr)
library(scDblFinder)
library(future)
library(furrr)
library(harmony)
library(ggplot2)
library(patchwork)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)


# 样本定义
samples <- c(
  "Control.GSM4041156", 
  "Control.GSM4041159",
  "Control.GSM4041160",
   "Control.GSM4041154",
  "Treat.GSM4041162",
  "Treat.GSM4041165",
  "Treat.GSM4041167",
  "Treat.GSM4041168"
)
sample_names <- c("Sample1", "Sample2", "Sample3", "Sample4", "Sample5", "Sample6","Sample7", "Sample8")

# 1. 样本处理函数
process_sample <- function(sample_dir, sample_name) {
  message("Processing sample: ", sample_name)
  
  # 读取数据
  data <- Read10X(sample_dir)
  seu <- CreateSeuratObject(counts = data, project = sample_name, min.cells = 3, min.features = 200)
  seu$sample_id <- sample_name
  
  # 计算质控指标
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
  seu[["percent.ribo"]] <- PercentageFeatureSet(seu, pattern = "^RP[SL]")
  seu[["log10GenesPerUMI"]] <- log10(seu$nFeature_RNA) / log10(seu$nCount_RNA)
  
  # 质控过滤
  seu <- subset(seu, subset = nFeature_RNA > 500 & nFeature_RNA < 7500 & 
                  percent.mt < 20 & nCount_RNA > 1000 & log10GenesPerUMI > 0.8)
  
  # 双细胞检测
  seu <- NormalizeData(seu)
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)
  
  sce <- as.SingleCellExperiment(seu)
  sce <- scDblFinder(sce)
  seu$doublet.class <- ifelse(sce$scDblFinder.class == "singlet", "Singlet", "Doublet")
  seu$doublet.score <- sce$scDblFinder.score
  
  # 过滤双细胞
  seu_filtered <- subset(seu, subset = doublet.class == "Singlet" & doublet.score < 0.8)
  
  # 给细胞名加前缀，防止合并重名
  seu_filtered <- RenameCells(seu_filtered, add.cell.id = sample_name)
  
  seu_filtered <- DietSeurat(seu_filtered, counts = TRUE, data = TRUE, assays = "RNA")
  return(seu_filtered)
}

# 2. 处理所有样本
message("Processing all samples...")
filtered_samples <- future_map2(samples, sample_names, process_sample, .options = furrr_options(seed = TRUE))

# 3. 合并所有样本
message("Merging samples...")
conbined <- Reduce(function(x, y) merge(x, y), filtered_samples)

# 4. 添加分组信息
message("Adding group information...")
conbined$group <- ifelse(conbined$sample_id %in% c("Sample1", "Sample2", "Sample3","Sample4", "Sample5", "Sample6", "Sample7"), "Healthy", "NAFLD")

# 添加更详细的条件信息
conbined$condition <- conbined$group

# 验证分组
cat("Group distribution:\n")
print(table(conbined$sample_id, conbined$group))

# 5. 细胞周期处理
message("Processing cell cycle effects...")
cc.genes <- cc.genes.updated.2019
s.genes <- intersect(cc.genes$s.genes, rownames(conbined))
g2m.genes <- intersect(cc.genes$g2m.genes, rownames(conbined))

# 细胞周期评分
conbined <- CellCycleScoring(conbined, 
                             s.features = s.genes, 
                             g2m.features = g2m.genes, 
                             set.ident = FALSE)

# 6. 数据标准化和整合
message("Data normalization and integration...")

# 7. 可视化质控指标
message("Visualizing quality control metrics...")

# 创建质控图形
p1 <- ggplot(conbined@meta.data, aes(x = nCount_RNA, y = nFeature_RNA, color = group)) +
  geom_density_2d() +
  scale_color_manual(values = c("Healthy" = "blue", "NAFLD" = "red")) +
  labs(title = "Cell Count vs Feature Count", x = "Number of RNA counts", y = "Number of features (genes)") +
  theme_minimal()

p2 <- ggplot(conbined@meta.data, aes(x = percent.mt, fill = group)) +
  geom_histogram(position = "identity", bins = 30, alpha = 0.7) +
  scale_fill_manual(values = c("Healthy" = "blue", "NAFLD" = "red")) +
  labs(title = "Mitochondrial Gene Percentage Distribution", x = "Percentage of mitochondrial genes", y = "Cell Count") +
  theme_minimal()

p3 <- ggplot(conbined@meta.data, aes(x = log10GenesPerUMI, fill = group)) +
  geom_histogram(position = "identity", bins = 30, alpha = 0.7) +
  scale_fill_manual(values = c("Healthy" = "blue", "NAFLD" = "red")) +
  labs(title = "Log10 Genes per UMI Distribution", x = "Log10 Genes per UMI", y = "Cell Count") +
  theme_minimal()

# 保存可视化图像
ggsave("cell_count_vs_feature_count.png", plot = p1, width = 8, height = 6)
ggsave("mitochondrial_percentage_distribution.png", plot = p2, width = 8, height = 6)
ggsave("log10_genes_per_umi_distribution.png", plot = p3, width = 8, height = 6)

# 使用patchwork包合并图形以便保存
conbined_plot <- p1 + p2 + p3 + plot_layout(ncol = 1)
ggsave("quality_control_plots.png", plot = conbined_plot, width = 8, height = 12)





# 统一归一化
conbined <- NormalizeData(conbined)

# 挑选高变基因
conbined <- FindVariableFeatures(conbined, selection.method = "vst", nfeatures = 2000)

# 缩放 (回归线粒体百分比和细胞周期影响)
conbined <- ScaleData(conbined, 
                      vars.to.regress = c("percent.mt", "S.Score", "G2M.Score"),
                      features = rownames(conbined))

# 运行PCA
conbined <- RunPCA(conbined, npcs = 30)

# 运行Harmony整合
message("Running Harmony integration...")
conbined <- RunHarmony(conbined, group.by.vars = "sample_id", dims.use = 1:30)

# 用Harmony降维结果做UMAP
conbined <- RunUMAP(conbined, reduction = "harmony", dims = 1:20)

# 聚类
conbined <- FindNeighbors(conbined, reduction = "harmony", dims = 1:20)
conbined <- FindClusters(conbined, resolution = 0.8)

# 7. 细胞类型注释
message("Annotating cell types...")


##############################################################################
# 1. 使用UMAP可视化聚类结果
umap_plot <- DimPlot(conbined, 
                     reduction = "umap",  # 使用UMAP降维结果
                     group.by = "seurat_clusters",  # 按聚类分组
                     label = TRUE,  # 显示聚类标签
                     label.size = 6,  # 标签大小
                     repel = TRUE,  # 避免标签重叠
                     pt.size = 1) +  # 点大小
  ggtitle("UMAP visualization of cell clusters") +  # 标题
  theme(plot.title = element_text(hjust = 0.5))  # 标题居中

print(umap_plot)

# 2. 如果有样本来源信息，也可以按样本展示聚类分布
sample_umap <- DimPlot(conbined, 
                       reduction = "umap", 
                       group.by = "sample_id",  # 按样本分组
                       label = FALSE,
                       pt.size = 1) +
  ggtitle("UMAP visualization by sample") +
  theme(plot.title = element_text(hjust = 0.5))

# 3. 组合两个图进行比较
umap_plot + sample_umap

# 4. 查看聚类数量统计
table(Idents(conbined))


# 定义marker基因
marker_genes <- list(
  "Monocytes" = c("CD14", "LYZ", "FCN1", "S100A9"), 
  "B Cells" = c("CD79A", "MS4A1", "CD19", "CD79B","LRRC26"),
  "Endothelial Cells" = c("PECAM1", "VWF", "CD34", "CLDN5"),
  "NK Cells" = c("NKG7", "GNLY", "KLRD1", "NCAM1"),
  "T Cells" = c("CD3D", "CD3E", "CD2", "TRAC"), 
  "Hepatocytes" = c("ALB", "APOA1", "HAMP", "TF"),
  "Stellate Cells" = c("ACTA2", "COL1A1", "PDGFRB", "DES"),
  "Neutrophils" = c("CSF3R", "FCGR3B", "S100A8", "S100A9"),
  "Macrophages" = c("CD68", "CD163", "MRC1", "C1QA","LILRA4"),
  "Kupffer Cells" = c("CD68", "MARCO", "VSIG4", "TIMD4"),
  "Dendritic Cells" = c("CD1C", "CLEC10A", "FCER1A", "CD83"),
  "Fibroblasts" = c("COL1A1", "DCN", "LUM", "PDGFRA"),
  "Cholangiocytes" = c("KRT19", "KRT7", "EPCAM", "SOX9")
)




# 绘制marker基因点图
p_dot <- DotPlot(conbined, features = unique(unlist(marker_genes)), 
                 cluster.idents = TRUE) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle("Marker Gene Expression for Cell Type Annotation")
print(p_dot)

##############################################
#展示每个聚类中的前十基因
conbined=JoinLayers(conbined)

options(BioC_mirror="https://mirrors.westlake.edu.cn/bioconductor")
BiocManager::install("MAST")
library(MAST)
table(conbined@meta.data$seurat_clusters)

sc.s=sample(colnames(conbined),)

sc.s=subset(conbined,downsample=100)
table(sc.s@meta.data$seurat_clusters)
markers <- FindAllMarkers(sc.s, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5,test.use = "MAST")
top10 <- markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)


