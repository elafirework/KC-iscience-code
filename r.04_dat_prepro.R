library(dplyr)
library(readr)
library(tibble)
expr_data <- train_expression
annot_data <- annotation %>%
  dplyr::select(GeneID, Symbol)

annot_data <- annot_data %>% distinct(GeneID, .keep_all = TRUE)
merge_data <- merge(annot_data, expr_data, by = "GeneID")

clean_data <- merge_data %>%
  filter(!is.na(Symbol) & Symbol != "")
unique_data <- clean_data %>%
  dplyr::select(-GeneID) %>%
  group_by(Symbol) %>%
  summarise(across(everything(), mean))

use_data <- unique_data %>%
  column_to_rownames(var = "Symbol")
colnames(use_data) <- colnames(train_counts)
train_tpm <- use_data

expr<-use_data[c("PARP4","NR2C2","HSPA4L","TTBK2"),]
info <- train_metadata
group<-info[,c(2,4)]
colnames(group)<-c("sample","type")
table(group$type)

dat<-expr[rownames(expr),group$sample]%>%t%>%as.data.frame()
dat<-merge(dat,group,by.x='row.names',by.y='sample')%>%tibble::column_to_rownames(var = 'Row.names')
dat$type<-factor(dat$type,levels = c('Control','KC'))
dat$type <- ifelse(dat$type=='Control',0,1)
model_data <- dat

expr_data <- test_expression
annot_data <- annotation %>%
  dplyr::select(GeneID, Symbol)

annot_data <- annot_data %>% distinct(GeneID, .keep_all = TRUE)
merge_data <- merge(annot_data, expr_data, by = "GeneID")

clean_data <- merge_data %>%
  filter(!is.na(Symbol) & Symbol != "")
unique_data <- clean_data %>%
  dplyr::select(-GeneID) %>%
  group_by(Symbol) %>%
  summarise(across(everything(), mean))

use_data <- unique_data %>%
  column_to_rownames(var = "Symbol")
test_tpm <- use_data
