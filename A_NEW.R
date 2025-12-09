setwd("G:/A20_2/A20")

df <- read.csv("A20_df.csv")
df <- df[,-1]

#C1  res vs sen
C1_UP <- df[df$Res>1.5&df$Res/df$Sen>1.4,]$Gene_Name
C1_DOWN <- df[df$Sen>1.5&df$Sen/df$Res>1.4,]$Gene_Name
C1 <- df[df$Gene_Name%in%c(C1_UP,C1_DOWN),]
C1$Log2FC <- log2(C1$Res/C1$Sen)
C1_All <- C1$Gene_Name
C1 <- C1[order(C1$Log2FC,decreasing = T),]
C1$oreder <- c(1:nrow(C1))
C1$All <- rep(nrow(C1),nrow(C1))

# ==============================================================================================
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(stringr)

BP <- enrichGO(gene =C1_All,OrgDb=org.Hs.eg.db,keyType='SYMBOL',ont="BP",
               pAdjustMethod="BH",pvalueCutoff=0.05,qvalueCutoff=0.05)
Sele <- c("GO:0043122","GO:0043123","GO:0007249","GO:0030177", "GO:0032008","GO:0051403","GO:0032873","GO:0042180","GO:0060759","GO:0010810")
A <- BP@result
BP_2 <- A[A$ID %in% Sele,]

BP_2$logP <- -log10(BP_2$pvalue)
BP_2$GeneRatio <- BP_2$Count/9040

ggplot(BP_2, aes(x = GeneRatio, 
                    y = reorder(Description, GeneRatio), 
                    size = logP, 
                    color = logP)) +
  geom_point(alpha = 0.8) + 
  scale_size_continuous(range = c(3, 8)) + 
  scale_color_gradient(low = "blue", high = "red") +
  labs(x = "Gene Ratio", 
       y = "GO Terms",
       size = "-log10(p-value)",
       color = "-log10(p-value)") +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 10),panel.border = element_rect(colour = "black", fill = NA, size = 0.8), 
        panel.grid.major.y = element_line(linetype = "dotted"))

## END