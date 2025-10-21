library( metaboliteIDmapping)
library( AnnotationHub)
library(tidyverse)
ah <- AnnotationHub()
data <- ah[["AH91792"]]

# case1_pos----
data1_pos <- read.csv('MTBLS11733/case1_pos_metaboanalyst.csv')

data1_pos_matching <- merge(data1_pos |> dplyr::select(Query), data, by.x = 'Query', by.y = 'Name', all.x = TRUE) |> group_by(Query) |> slice(1) |> ungroup()

length(which(!is.na(data1_pos_matching$SID)))
# 108/414
write.csv(data1_pos_matching, 'MTBLS11733/case1_pos_metaboliteIDmapping.csv', row.names = FALSE)

# case1_neg----
data1_neg <- read.csv('MTBLS11733/case1_neg_metaboanalyst.csv')
data1_neg_matching <- merge(data1_neg |> dplyr::select(Query), data, by.x = 'Query', by.y = 'Name', all.x = TRUE) |> group_by(Query) |> slice(1) |> ungroup()
length(which(!is.na(data1_neg_matching$SID)))
# 48/233

write.csv(data1_neg_matching, 'MTBLS11733/case1_neg_metaboliteIDmapping.csv', row.names = FALSE)

# case2_pos----
data2_pos <- read.csv('MTBLS12636/pos_metaboanalyst.csv')
data2_pos_matching <- merge(data2_pos |> dplyr::select(Query), data, by.x = 'Query', by.y = 'Name', all.x = TRUE) |> group_by(Query) |> slice(1) |> ungroup()
length(which(!is.na(data2_pos_matching$SID)))
# 147/373

write.csv(data2_pos_matching, 'MTBLS12636/case2_pos_metaboliteIDmapping.csv', row.names = FALSE)
# case2_neg----
data2_neg <- read.csv('MTBLS12636/neg_metaboanalyst.csv')
data2_neg_matching <- merge(data2_neg |> dplyr::select(Query), data, by.x = 'Query', by.y = 'Name', all.x = TRUE) |> group_by(Query) |> slice(1) |> ungroup()
length(which(!is.na(data2_neg_matching$SID)))
#122/208
write.csv(data2_neg_matching, 'MTBLS12636/case2_neg_metaboliteIDmapping.csv', row.names = FALSE)

# case3_pos----
data3_pos <- read.csv('MTBLS12764/pos_metaboanalyst.csv')
data3_pos_matching <- merge(data3_pos |> dplyr::select(Query), data, by.x = 'Query', by.y = 'Name', all.x = TRUE) |> group_by(Query) |> slice(1) |> ungroup()
length(which(!is.na(data3_pos_matching$SID)))
# 351/988
write.csv(data3_pos_matching, 'MTBLS12764/case3_pos_metaboliteIDmapping.csv', row.names = FALSE)

# case3_neg----
data3_neg <- read.csv('MTBLS12764/neg_metaboanalyst.csv')
data3_neg_matching <- merge(data3_neg |> dplyr::select(Query), data, by.x = 'Query', by.y = 'Name', all.x = TRUE) |> group_by(Query) |> slice(1) |> ungroup()
length(which(!is.na(data3_neg_matching$SID)))
# 212/694
write.csv(data3_neg_matching, 'MTBLS12764/case3_neg_metaboliteIDmapping.csv', row.names = FALSE)

# case4_pos----
data4_pos <- read.csv('MTBLS12997/pos_metaboanalyst.csv')
data4_pos_matching <- merge(data4_pos |> dplyr::select(Query), data, by.x = 'Query', by.y = 'Name', all.x = TRUE) |> group_by(Query) |> slice(1) |> ungroup()
length(which(!is.na(data4_pos_matching$SID)))
# 221/870
write.csv(data4_pos_matching, 'MTBLS12997/case4_pos_metaboliteIDmapping.csv', row.names = FALSE)

# case4_neg----
data4_neg <- read.csv('MTBLS12997/neg_metaboanalyst.csv')
data4_neg_matching <- merge(data4_neg |> dplyr::select(Query), data, by.x = 'Query', by.y = 'Name', all.x = TRUE) |> group_by(Query) |> slice(1) |> ungroup()
length(which(!is.na(data4_neg_matching$SID)))
# 143/582
write.csv(data4_neg_matching, 'MTBLS12997/case4_neg_metaboliteIDmapping.csv', row.names = FALSE)

# case5_pos----
data5_pos <- read.csv('MTBLS13039/pos_metaboanalyst.csv')
data5_pos_matching <- merge(data5_pos |> dplyr::select(Query), data, by.x = 'Query', by.y = 'Name', all.x = TRUE) |> group_by(Query) |> slice(1) |> ungroup()
length(which(!is.na(data5_pos_matching$SID)))
# 7/223

write.csv(data5_pos_matching, 'MTBLS13039/case5_pos_metaboliteIDmapping.csv', row.names = FALSE)

# case5_neg----
data5_neg <- read.csv('MTBLS13039/neg_metaboanalyst.csv')
data5_neg_matching <- merge(data5_neg |> dplyr::select(Query), data, by.x = 'Query', by.y = 'Name', all.x = TRUE) |> group_by(Query) |> slice(1) |> ungroup()
length(which(!is.na(data5_neg_matching$SID)))
# 14/384
write.csv(data5_neg_matching, 'MTBLS13039/case5_neg_metaboliteIDmapping.csv', row.names = FALSE)

# case6_pos----
data6_pos <- read.csv('MTBLS13105/pos_metaboanalyst.csv')
data6_pos_matching <- merge(data6_pos |> dplyr::select(Query), data, by.x = 'Query', by.y = 'Name', all.x = TRUE) |> group_by(Query) |> slice(1) |> ungroup()
length(which(!is.na(data6_pos_matching$SID)))
# 394/1446

write.csv(data6_pos_matching, 'MTBLS13105/case6_pos_metaboliteIDmapping.csv', row.names = FALSE)

# case6_neg----
data6_neg <- read.csv('MTBLS13105/neg_metaboanalyst.csv')
data6_neg_matching <- merge(data6_neg |> dplyr::select(Query), data, by.x = 'Query', by.y = 'Name', all.x = TRUE) |> group_by(Query) |> slice(1) |> ungroup()
length(which(!is.na(data6_neg_matching$SID)))
# 90/409

write.csv(data6_neg_matching, 'MTBLS13105/case6_neg_metaboliteIDmapping.csv', row.names = FALSE)
