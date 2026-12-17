library(RColorBrewer)

ht1 <- netAnalysis_signalingRole_heatmap(cellchat_PARP4, pattern = "outgoing",width =4 ,height = 15,color.heatmap = "OrRd")
ht2 <- netAnalysis_signalingRole_heatmap(cellchat_PARP4, pattern = "incoming",width =4,height = 15,color.heatmap = "OrRd")
print(ht1 + ht2)

ht1 <- netAnalysis_signalingRole_heatmap(cellchat_HSPA4L, pattern = "outgoing",width =4 ,height = 15,color.heatmap = "OrRd")
ht2 <- netAnalysis_signalingRole_heatmap(cellchat_HSPA4L, pattern = "incoming",width =4,height = 15,color.heatmap = "OrRd")
print(ht1 + ht2)

ht <- netAnalysis_signalingRole_heatmap(cellchat_PARP4, signaling = c("COLLAGEN", "CD99"),color.heatmap = "OrRd",width = 5,height = 3)
print(ht)

ht <- netAnalysis_signalingRole_heatmap(cellchat_HSPA4L, signaling = c("COLLAGEN", "CD99"),color.heatmap = "OrRd",width = 5,height = 3)
print(ht)

library(NMF)
library(patchwork)

p_out <- selectK(cellchat_PARP4, pattern = "outgoing")
p_in <- selectK(cellchat_PARP4, pattern = "incoming")
print(p_out / p_in)

nPatterns_out <- 3
nPatterns_in <- 4
cellchat_PARP4 <- identifyCommunicationPatterns(cellchat_PARP4, pattern = "outgoing", k = nPatterns_out, width = 4, height = 13)

cellchat_PARP4 <- identifyCommunicationPatterns(cellchat_PARP4, pattern = "incoming", k = nPatterns_in, width = 5, height = 13)

library(ggalluvial)
netAnalysis_river(cellchat_PARP4, pattern = "outgoing")

netAnalysis_river(cellchat_PARP4, pattern = "incoming")

netAnalysis_dot(cellchat_PARP4, pattern = "outgoing")

netAnalysis_dot(cellchat_PARP4, pattern = "incoming")

h_out <- selectK(cellchat_HSPA4L, pattern = "outgoing")
h_in <- selectK(cellchat_HSPA4L, pattern = "incoming")
print(h_out / h_in)

nPatterns_out <- 4
nPatterns_in <- 3
cellchat_HSPA4L <- identifyCommunicationPatterns(cellchat_HSPA4L, pattern = "outgoing", k = nPatterns_out, width = 4, height = 13)

cellchat_HSPA4L <- identifyCommunicationPatterns(cellchat_HSPA4L, pattern = "incoming", k = nPatterns_in, width = 5, height = 13)

library(ggalluvial)
netAnalysis_river(cellchat_HSPA4L, pattern = "outgoing")

netAnalysis_river(cellchat_HSPA4L, pattern = "incoming")

netAnalysis_dot(cellchat_HSPA4L, pattern = "outgoing")

netAnalysis_dot(cellchat_HSPA4L, pattern = "incoming")
