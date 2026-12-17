Idents(data) <- "group_PARP4"
p1<-VlnPlot(data, features = c("COL6A2","CD44","SDC1"), pt.size = 0, raster = FALSE,ncol = 3)
print(p1)

p2<-VlnPlot(data, features = "CD99", pt.size = 0, raster = FALSE)
print(p2)

Idents(data) <- "group_HSPA4L"
p3<-VlnPlot(data, features = c("COL6A2","CD44","SDC1"), pt.size = 0, raster = FALSE,ncol = 3)
print(p3)

p4<-VlnPlot(data, features = "CD99", pt.size = 0, raster = FALSE)
print(p4)

cellchat_PARP4 <- netAnalysis_computeCentrality(cellchat_PARP4, slot.name = "netP")
gg1 <- netAnalysis_signalingRole_scatter(cellchat_PARP4)
gg2 <- netAnalysis_signalingRole_scatter(cellchat_PARP4, signaling = "COLLAGEN")
print(gg1 + gg2)

netAnalysis_signalingRole_network(cellchat_PARP4, signaling = "COLLAGEN", width = 5, height = 4,font.size = 10)

netAnalysis_signalingRole_network(cellchat_PARP4, signaling = "CD99", width = 5, height = 4,font.size = 10)

cellchat_HSPA4L <- netAnalysis_computeCentrality(cellchat_HSPA4L, slot.name = "netP")
gg1 <- netAnalysis_signalingRole_scatter(cellchat_HSPA4L)
gg2 <- netAnalysis_signalingRole_scatter(cellchat_HSPA4L, signaling = "COLLAGEN")
print(gg1 + gg2)

netAnalysis_signalingRole_network(cellchat_HSPA4L, signaling = "COLLAGEN", width = 5, height = 4,font.size = 10)

netAnalysis_signalingRole_network(cellchat_HSPA4L, signaling = "CD99", width = 5, height = 4,font.size = 10)
