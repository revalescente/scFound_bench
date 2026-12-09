import os
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.neighbors import KNeighborsClassifier
from geneformer import TranscriptomeTokenizer, EmbExtractor

# ==============================================================================
# 1. CONFIGURAZIONE E PERCORSI
# ==============================================================================
# Percorso del modello pre-addestrato Geneformer scaricato da Hugging Face
# (es. "ctheodoris/Geneformer" o il path locale alla cartella del modello)
MODEL_DIR = "ctheodoris/Geneformer"

# File AnnData (.h5ad) di input
# Nota: devono contenere gli Ensembl ID dei geni in var_names o in una colonna di .var
REF_H5AD_PATH = "data/reference_dataset.h5ad"   # Contiene la colonna 'cell_type'
QUERY_H5AD_PATH = "data/query_dataset.h5ad"     # Dataset non etichettato

WORK_DIR = "geneformer_workspace"
TOKENIZED_DIR = os.path.join(WORK_DIR, "tokenized")
EMB_DIR = os.path.join(WORK_DIR, "embeddings")

os.makedirs(TOKENIZED_DIR, exist_ok=True)
os.makedirs(EMB_DIR, exist_ok=True)


# ==============================================================================
# 2. PREPARAZIONE E TOKENIZZAZIONE DEI DATI
# ==============================================================================
print("--- Step 1: Preparazione e Tokenizzazione dei Dati ---")

# Carichiamo i due file AnnData e li contrassegniamo
adata_ref = sc.read_h5ad(REF_H5AD_PATH)
adata_query = sc.read_h5ad(QUERY_H5AD_PATH)

adata_ref.obs["is_reference"] = True
adata_query.obs["is_reference"] = False

# Se le etichette non esistono nel query, impostiamo un valore segnaposto
if "cell_type" not in adata_query.obs.columns:
    adata_query.obs["cell_type"] = "Unknown"

# Uniamo i due dataset temporaneamente per la tokenizzazione in un unico batch
adata_combined = sc.concat([adata_ref, adata_query], label="dataset_split")
combined_h5ad_path = os.path.join(WORK_DIR, "combined_input.h5ad")
adata_combined.write_h5ad(combined_h5ad_path)

# Inizializziamo il tokenizzatore di Geneformer
tokenizer = TranscriptomeTokenizer(
    custom_attr_name_dict={"cell_type": "cell_type", "is_reference": "is_reference"},
    nproc=4
)

# Tokenizzazione (ordina i geni per espressione e mappa su vocabolario pre-addestrato)
tokenizer.tokenize_data(
    data_directory=WORK_DIR,
    output_directory=TOKENIZED_DIR,
    output_prefix="tokenized_combined",
    file_format="h5ad"
)

tokenized_dataset_path = os.path.join(TOKENIZED_DIR, "tokenized_combined.dataset")


# ==============================================================================
# 3. ESTRAZIONE DEGLI EMBEDDING ZERO-SHOT
# ==============================================================================
print("--- Step 2: Estrazione degli Embedding Zero-Shot ---")

# Inizializziamo l'estrattore con il modello pre-addestrato congelato (frozen)
emb_extractor = EmbExtractor(
    model_type="Pretrained",     # Nessun fine-tuning, pesi originali
    num_classes=0,
    emb_mode="cell",             # Estrarre embedding a livello di cellula
    cell_emb_style="mean_pool",  # Mean pooling dei token genici contestualizzati
    emb_layer=-1,                # Penultimo layer (consigliato per la generalizzazione)
    emb_label=["cell_type", "is_reference"],
    max_ncells=None,             # Estrai embedding per tutte le cellule
    forward_batch_size=50,
    nproc=4
)

# Estrazione degli embedding in formato DataFrame/Tensor
embs_df = emb_extractor.extract_embs(
    model_directory=MODEL_DIR,
    input_data_file=tokenized_dataset_path,
    output_directory=EMB_DIR,
    output_prefix="cell_embeddings"
)


# ==============================================================================
# 4. ZERO-SHOT LABEL TRANSFER VIA k-NN / SIMILARITÀ
# ==============================================================================
print("--- Step 3: Label Transfer basato su k-NN ---")

# Separazione delle matrici di embedding tra Reference e Query
is_ref_mask = embs_df["is_reference"].astype(bool).values

# Estrazione dei vettori di embedding (matrice N_cellule x D_dimensione_embedding)
# La colonna contenente i vettori si chiama solitamente 'dim_0', 'dim_1'... oppure 'emb'
feature_cols = [col for col in embs_df.columns if isinstance(col, int) or col.startswith("emb")]
X_all = embs_df[feature_cols].values if feature_cols else np.array(embs_df["emb"].tolist())

X_train = X_all[is_ref_mask]
y_train = embs_df.loc[is_ref_mask, "cell_type"].values

X_test = X_all[~is_ref_mask]

# Addestramento di un classificatore k-NN sullo spazio embedding Zero-Shot
# Si utilizza la metrica Cosine Distance, ottimale per embedding ad alta dimensione
knn = KNeighborsClassifier(n_neighbors=15, metric="cosine", weights="distance")
knn.fit(X_train, y_train)

# Predizione dei tipi cellulari e delle probabilità relative
predicted_labels = knn.predict(X_test)
prediction_probs = knn.predict_proba(X_test).max(axis=1)


# ==============================================================================
# 5. ASSEGNAZIONE E SALVATAGGIO SUL DATASET QUERY
# ==============================================================================
print("--- Step 4: Salva i Risultati nell'AnnData Query ---")

# Assegnazione delle etichette predette e dello score di confidenza
adata_query.obs["zero_shot_cell_type"] = predicted_labels
adata_query.obs["zero_shot_confidence"] = prediction_probs

# Opzionale: Salva gli embedding direttamente dentro obsm dell'AnnData Query
adata_query.obsm["X_geneformer"] = X_test

# Salvataggio del file AnnData annotato
output_h5ad_path = "data/query_dataset_annotated.h5ad"
adata_query.write_h5ad(output_h5ad_path)

print(f"Annotazione completata con successo! File salvato in: {output_h5ad_path}")
