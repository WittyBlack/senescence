library(Seurat)
library(SeuratObject)
library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(hdf5r)

HH4_data<-Read10X(data.dir = "human_HH_HT/HH4")
HH4 <- CreateSeuratObject(counts = HH4_data,project = "HH4")
HT1_data<-Read10X(data.dir = "human_HH_HT/HT1")
HT1 <- CreateSeuratObject(counts = HT1_data,project = "HT1")
HT3_data<-Read10X(data.dir = "human_HH_HT/HT3")
HT3 <- CreateSeuratObject(counts = HT3_data,project = "HT3")
HT4_data<-Read10X(data.dir = "human_HH_HT/HT4")
HT4 <- CreateSeuratObject(counts = HT4_data,project = "HT4")
NM73_data<-Read10X(data.dir = "human_HH_HT/NM73")
NM73 <- CreateSeuratObject(counts = NM73_data,project = "NM73")
NM75_data<-Read10X(data.dir = "human_HH_HT/NM75")
NM75 <- CreateSeuratObject(counts = NM75_data,project = "NM75")
TD237_data<-Read10X(data.dir = "human_HH_HT/HT3")
TD237 <- CreateSeuratObject(counts = TD237_data,project = "TD237")
TD239_data<-Read10X(data.dir = "human_HH_HT/TD239")
TD239 <- CreateSeuratObject(counts = TD239_data,project = "TD239")


HH4[["percent.mt"]] <- PercentageFeatureSet(HH4, pattern = "^MT-")
HT1[["percent.mt"]] <- PercentageFeatureSet(HT1, pattern = "^MT-")
HT3[["percent.mt"]] <- PercentageFeatureSet(HT3, pattern = "^MT-")
HT4[["percent.mt"]] <- PercentageFeatureSet(HT4, pattern = "^MT-")
NM73[["percent.mt"]] <- PercentageFeatureSet(NM73, pattern = "^MT-")
NM75[["percent.mt"]] <- PercentageFeatureSet(NM75, pattern = "^MT-")
TD237[["percent.mt"]] <- PercentageFeatureSet(TD237, pattern = "^MT-")
TD239[["percent.mt"]] <- PercentageFeatureSet(TD239, pattern = "^MT-")


HH4<- subset(HH4, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt <15)
HT1<- subset(HT1, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt <15)
HT3<- subset(HT3, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt <15)
HT4<- subset(HT4, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt <15)
NM73<- subset(NM73, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt <15)
NM75<- subset(NM75, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt <15)
TD237<- subset(TD237, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt <15)
TD239<- subset(TD239, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt <15)


ifnb.list<-c(HH4,HT1,HT3,HT4,NM73,NM75,TD237,TD239)

ifnb.list <- lapply(X = ifnb.list, FUN = function(x) {
  x <- NormalizeData(x,normalization.method = "LogNormalize", scale.factor = 10000)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})
tendon.anchors <- FindIntegrationAnchors(object.list = ifnb.list, dims = 1:30)
tendon.combined <- IntegrateData(anchorset = tendon.anchors, dims = 1:30)
DefaultAssay(tendon.combined) <- "integrated"
tendon.combined <- ScaleData(tendon.combined, verbose = FALSE)
tendon.combined <- RunPCA(tendon.combined, npcs = 30, verbose = FALSE)
tendon.combined <- RunUMAP(tendon.combined, reduction = "pca",dims = 1:20)
tendon.combined <- FindNeighbors(tendon.combined, reduction = "pca",dims = 1:20)
tendon.combined <- FindClusters(tendon.combined, resolution = 0.4)

all.markers<-FindAllMarkers(tendon.combined, only.pos = TRUE, min.pct = 0.25,assay = 'RNA')
top10<-all.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

cluster2celltype <-  c("0"="Tenocyte_1","1"="Tenocyte_2", "2"="Tenocyte_3","3"="TSPC", "4"="Endothelial_1",
                       "5"= "Tenocyte_4", "6"="Tenocyte_5","7"= "Tenocyte_6",
                       "8"= "SMC_1", "9"= "Endothelial_2", "10"= "Macrophage", "11"= "SMC_2",
                       "12"= "T_cell","13"= "Cycling_TSPC","14"="Endothelial_1")
tendon.combined[['cell_type']] = unname(cluster2celltype[tendon.combined@meta.data$seurat_clusters])

cluster2celltype <-  c("0"="Tenocyte","1"="Tenocyte", "2"="Tenocyte","3"="TSPC", "4"="Endothelial",
                       "5"= "Tenocyte", "6"="Tenocyte","7"= "Tenocyte",
                       "8"= "SMC", "9"= "Endothelial", "10"= "Immune_cell", "11"= "SMC",
                       "12"= "Immune_cell","13"= "TSPC","14"="Endothelial")
tendon.combined[['cell_type_2']] = unname(cluster2celltype[tendon.combined@meta.data$seurat_clusters])
meta<-tendon.combined@meta.data
mycolors<-c(brewer.pal(12,"Paired"),brewer.pal(9,"PuRd"))
DimPlot(tendon.combined, reduction = "umap",group.by = 'cell_type_2',cols = mycolors,raster = F,split.by = 'group')
FeaturePlot(tendon.combined, features = c('DCN','SCX','TPPP3','COL1A1','PECAM1','EMCN','ACTA2','TAGLN','CD68','MARCO','CD3D','CD3E'),cols = c("#EEEEEE","#990000"),pt.size = 0.5,ncol = 6)

meta[which(meta$orig.ident=='HH4'),'group']<-'HH'
meta[which(meta$orig.ident=='NM73'),'group']<-'HH'
meta[which(meta$orig.ident=='NM75'),'group']<-'HH'
meta[which(meta$orig.ident=='HT1'),'group']<-'HT'
meta[which(meta$orig.ident=='HT3'),'group']<-'HT'
meta[which(meta$orig.ident=='HT4'),'group']<-'HT'
meta[which(meta$orig.ident=='TD237'),'group']<-'HT'
meta[which(meta$orig.ident=='TD239'),'group']<-'HT'
tendon.combined@meta.data<-meta

DotPlot(tendon.combined, features = c('CDKN1A','CDKN2A','GSDME'),cols = c('#000099','#990000'),dot.scale = 15,group.by = 'group',assay = 'RNA')
DotPlot(tendon.combined, features = c('GSDMD'),cols = c('#000099','#990000'),dot.scale = 15,group.by = 'group',assay = 'RNA')

cluster2celltype <-  c("0"="Fibroblast","1"="Fibroblast", "2"="Fibroblast","3"="Fibroblast", "4"="Endothelial",
                       "5"= "Fibroblast", "6"="Fibroblast","7"= "Fibroblast",
                       "8"= "SMC", "9"= "Endothelial", "10"= "Immune", "11"= "SMC",
                       "12"= "Immune","13"= "Fibroblast","14"="Endothelial")
tendon.combined[['cell_type_3']] = unname(cluster2celltype[tendon.combined@meta.data$seurat_clusters])

VlnPlot(tendon.combined, features = c("GSDME"),assay = 'RNA',split.by = 'cell_type_3',group.by = 'group',raster = F)
VlnPlot(tendon.combined, features = c("CDKN1A"),assay = 'RNA',split.by = 'cell_type_3',group.by = 'group',raster = F,pt.size = 0)
VlnPlot(tendon.combined, features = c("CDKN2A"),assay = 'RNA',split.by = 'cell_type_3',group.by = 'group',raster = F)
DotPlot(tendon.combined, features = c('CDKN1A','CDKN2A','GSDME'),dot.scale = 20,cols =c('#000099','#990000'),group.by = 'cell_type_3',assay = 'RNA')


#HT_fibro
Idents(tendon.combined)<-'group'
tendon.combined_HT<-subset(tendon.combined,idents = c('HT'))
Idents(tendon.combined_HT)<-'cell_type_3'
Fibro_HT<-subset(tendon.combined_HT,idents = c('Fibroblast'))

Count_fibro= as.data.frame(Fibro_HT@assays$RNA@counts)
Count_fibro<-as.data.frame(t(Count_fibro))

Aging<-rownames(Count_fibro[Count_fibro$CDKN1A>=1 & Count_fibro$SERPINE1>=1 &Count_fibro$MMP3>=1,])
highORlow=ifelse(colnames(Fibro_HT) %in% Aging,'Senescent_cells','Others')
Fibro_HT@meta.data$Aging = highORlow

Idents(Fibro_HT)<-'Aging'
Fibro_HT_seno<-Fibro_HT[,Idents(Fibro_HT)=="Senescent_cells"]

Aging_1<-rownames(Count_fibro[Count_fibro$CDKN1A==0 & Count_fibro$SERPINE1==0 &Count_fibro$MMP3==0,])
highORlow=ifelse(colnames(Fibro_HT) %in% Aging_1,'Senescent_cells','Others')
Fibro_HT@meta.data$Aging_1 = highORlow

Idents(Fibro_HT)<-'Aging_1'
Fibro_HT_all_neg<-Fibro_HT[,Idents(Fibro_HT)=="Others"]

Fibro_HT_toge <-merge(Fibro_HT_seno, y=Fibro_HT_all_neg,add.cell.ids=c("Fibro_HT_seno","Fibro_HT_all_neg"))

VlnPlot(Fibro_HT_toge, features = c( "GSDME"),assay = 'RNA',group.by = 'Aging')
DotPlot(Fibro_HT_toge, features = c('GSDME'),dot.scale = 20,cols = c('#000099','#990000'),group.by = 'Aging',scale.min = 0,scale.max = 10,assay = "RNA")
DotPlot(Fibro_HT_toge, features = c('GSDMD'),dot.scale = 20,cols = c('#000099','#990000'),group.by = 'Aging',assay = "RNA")

gsdme_diff <- FindMarkers(object = Fibro_HT_toge,ident.1 = "Others",ident.2 = "Senescent_cells",
  features = "GSDME", test.use = "wilcox", logfc.threshold = 0,  min.pct = 0)

#gsea
Idents(Fibro_HT_toge)<-'Aging'
markers_Seno<-FindMarkers(Fibro_HT_toge,ident.1 ='Senescent_cells',ident.2 = 'Others',
                          min.pct = 0,logfc.threshold = 0,assay = 'RNA',slot = 'counts',group.by="Aging")

library(clusterProfiler)
library(enrichplot)


geneList = markers_Seno$avg_log2FC
names(geneList)=rownames(markers_Seno)
geneList <- sort(geneList, decreasing = T)
geneset<-read.gmt('ZQQ/senolytic/SenoMayo.gmt')
egmt <- GSEA(geneList,TERM2GENE = geneset, verbose = F)

for(i in seq_along(egmt@result$ID)){
  p<-gseaplot2(egmt,geneSetID = i, title = egmt@result$ID[i])
  filename<-paste0('GSEA',egmt@result$ID[i],'.png')
  ggsave(filename = filename,p,width = 8,height = 5)
} 
  
  