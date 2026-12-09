library(caret)
set.seed(42)
all_train_idx <- which(sce_be1$is_train==TRUE)
all_test_idx  <- which(!sce_be1$is_train==TRUE)
train_cell_types <- sce_be1$Sample[all_train_idx]

# createDataPartition seleziona l'80% delle cellule di train bilanciando i tipi cellulari
train_sub_relative_idx <- caret::createDataPartition(train_cell_types, p = 0.80, list = FALSE)

# Convertiamo gli indici relativi al subset negli indici assoluti dell'oggetto SCE
final_train_idx <- all_train_idx[train_sub_relative_idx]
final_val_idx   <- all_train_idx[-train_sub_relative_idx]
final_test_idx  <- all_test_idx

# ==============================================================================
# 3. CREAZIONE DELLA NUOVA COLONNA 'split' IN colData
# ==============================================================================
sce_be1$split <- NA_character_
sce_be1$split[final_train_idx] <- "train"
sce_be1$split[final_val_idx]   <- "val"
sce_be1$split[final_test_idx]  <- "test"

df_splits <- data.frame(
  Barcode = sce_be1$Barcode,     # Oppure colData(sce)$Barcode se hai una colonna specifica
  split   = sce_be1$split
)

write.csv(df_splits, "/projects/shared/intronic_bam/datasets/geneformer/cell_splits.csv", row.names = FALSE)
