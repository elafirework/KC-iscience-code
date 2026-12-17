dat <- model_data

library('xgboost')
library("Matrix")
library('PRROC')
library('ggplot2')

set.seed(1765727)
colnames(dat) <- gsub("-", "_", colnames(dat))

train_matrix <- sparse.model.matrix(type ~.-1,
                                    data = dat )
traindata1<- data.matrix(dat[,-ncol(dat)])
traindata2 <- Matrix(traindata1,sparse = T)
train_y <- as.numeric(dat[,ncol(dat)])

traindata <- list(data=traindata2,label=train_y)
dtrain <- xgb.DMatrix(data = traindata$data, label = traindata$label)
set.seed(989655)
res.xgb <- xgboost(data = dtrain,max_depth=2, eta=0.3,
                   objective='binary:logistic', nround=25)

xgb_importance <- xgb.importance(train_matrix@Dimnames[[2]], model = res.xgb)
xgb_importance $Feature<-gsub('.','-',xgb_importance $Feature,fixed = T )
xgb_importance_top2 <- head(xgb_importance[order(-xgb_importance$Gain), ], 4)

xgb_importance_top2$Feature <- factor(xgb_importance_top2$Feature,
                                       levels = xgb_importance_top2$Feature[order(xgb_importance_top2$Gain)])

xgb <- ggplot(xgb_importance_top2, aes(x= reorder( Feature,Gain), y=Gain,fill=Gain)) +
  geom_bar(stat="identity", width = 0.4) +
  theme_classic() +
  scale_fill_gradient(low = "#FDCF9E", high = "#F66F69",name = "Gain") +

  coord_flip()+
  theme_bw()+
  ggtitle('XGBoost')+
  theme(plot.title = element_text(size=13,color='black',family='Times',hjust = 0.5),
        axis.title.x =element_text(size=11,color='black',family='Times'),
        axis.text.x =element_text(size=11, color='black',family='Times'),
        axis.title.y =element_blank(),
        axis.text.y=element_text(size=11,   color='black',family='Times'),
        legend.title=element_text(size=10, color='black', family='Times'),
        legend.text=element_text(size=10, color='black',family='Times'),
        title=element_text(size=20, color='black',family='Times'),
        strip.text = element_text(size = 14,family = "Times"),
        panel.border = element_rect(color = "grey", linewidth = 0.5))+
  theme(
    aspect.ratio = 1 ,
    panel.grid.major = element_line(color = "#e0e0e0", linetype = "dashed"),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "#f9f9f9"),
  )+
  labs(x="gene",y="Gain",fill="")
print(xgb)

boost_genes <- data.frame(symbol = xgb_importance$Feature)
