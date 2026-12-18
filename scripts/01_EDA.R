summary(data)

colSums(is.na(data))

sapply(data[, 1:11], mean)

sapply(data[, 1:11], sd)

library(moments)

sapply(data[, 1:11], skewness)

library(corrplot)

cor_matrix <- cor(data[, 1:11])

corrplot(
  cor_matrix,
  method = "color",
  type = "upper",
  addCoef.col = "black",
  tl.col = "black"
)