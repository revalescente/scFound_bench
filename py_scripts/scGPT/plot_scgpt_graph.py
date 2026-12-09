"""Disegna il grafo del TransformerModel di scGPT con torchview.

Uso:
    python plot_scgpt_graph.py            # depth = 2
    python plot_scgpt_graph.py 3          # più dettaglio

Output (nella directory OUT_DIR):
    scgpt_graph.gv    sorgente DOT (salvato sempre)
    scgpt_graph.pdf   grafico (solo se l'eseguibile `dot` è nel PATH)
"""
import json
import sys
from pathlib import Path

import torch
from graphviz.backend import ExecutableNotFound
from torchview import draw_graph

from scgpt.model import TransformerModel
from scgpt.tokenizer import GeneVocab

MODEL_DIR = Path("/projects/shared/intronic_bam/scGPT_supplements/save/scGPT_human")
OUT_DIR = Path(".")
DEPTH = 3
BATCH, SEQ_LEN = 2, 16  # input finto: basta per tracciare il forward

device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
use_flash = device.type == "cuda"  # FlashAttention gira solo su GPU
if not use_flash:
    print("ATTENZIONE: CUDA non disponibile, uso il transformer standard su CPU.")

# ---- vocabolario e configurazione ------------------------------------------
vocab = GeneVocab.from_file(MODEL_DIR / "vocab.json")
for tok in ["<pad>", "<cls>", "<eoc>"]:
    if tok not in vocab:
        vocab.append_token(tok)
vocab.set_default_index(vocab["<pad>"])

with open(MODEL_DIR / "args.json") as f:
    cfg = json.load(f)

# ---- modello (stessi argomenti di embed_data) ------------------------------
# I pesi non vengono caricati: per il grafo conta solo l'architettura.
model = TransformerModel(
    ntoken=len(vocab),
    d_model=cfg["embsize"],
    nhead=cfg["nheads"],
    d_hid=cfg["d_hid"],
    nlayers=cfg["nlayers"],
    nlayers_cls=cfg["n_layers_cls"],
    n_cls=1,
    vocab=vocab,
    dropout=cfg["dropout"],
    pad_token=cfg["pad_token"],
    pad_value=cfg["pad_value"],
    do_mvc=True,
    do_dab=False,
    use_batch_labels=False,
    domain_spec_batchnorm=False,
    explicit_zero_prob=False,
    use_fast_transformer=use_flash,
    fast_transformer_backend="flash",
    pre_norm=False,
)
model.to(device)
model.eval()

# ---- input finto -----------------------------------------------------------
src = torch.randint(0, len(vocab), (BATCH, SEQ_LEN), device=device)
src[:, 0] = vocab["<cls>"]
values = torch.rand(BATCH, SEQ_LEN, device=device)
mask = torch.zeros(BATCH, SEQ_LEN, dtype=torch.bool, device=device)

# ---- grafo -----------------------------------------------------------------
# FlashAttention richiede fp16/bf16, quindi il forward va fatto sotto autocast.
with torch.autocast(device.type, dtype=torch.float16, enabled=use_flash):
    g = draw_graph(
        model,
        input_data=dict(
            src=src,
            values=values,
            src_key_padding_mask=mask,
            CLS=True,
            MVC=True,
        ),
        depth=DEPTH,
        expand_nested=True,
        device=device,
    )

# ---- salvataggio -----------------------------------------------------------
OUT_DIR.mkdir(parents=True, exist_ok=True)
gv_path = OUT_DIR / "scgpt_graph.gv"
pdf_path = OUT_DIR / "scgpt_graph.svg"

g.visual_graph.save(str(gv_path))
print(f"Sorgente DOT salvato in: {gv_path.resolve()}")

try:
    g.visual_graph.render(outfile=str(pdf_path), cleanup=False)
    print(f"Grafico salvato in:      {pdf_path.resolve()}")
except ExecutableNotFound:
    print(
        "Eseguibile `dot` non trovato: PDF  non creato.\n"
        f"Per crearlo dove Graphviz è installato:\n"
        f"    dot -Tpdf {gv_path.name} -o {pdf_path.name}"
    )
