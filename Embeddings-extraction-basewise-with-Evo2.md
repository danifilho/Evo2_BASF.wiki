# Evo2 · Extração de Embeddings **Base-wise** (guia da equipe)

Este documento descreve **como extraímos embeddings do Evo2 com 1 vetor por base** (base-wise) nas janelas de 149 952 bp, os problemas que encontramos, as decisões de projeto e os scripts prontos para uso.


Precisei rodar em salloc com 
>salloc --gpus=h200:1 --cpus-per-gpu=16 --mem=64G --time=2:00:00
---

## Visão geral

* **Objetivo**: gerar **X (features)** para downstream (prever regiões cis-regulatórias) perfeitamente **alinhadas** ao rótulo **Y base-wise** (0/1 por base).
* **Entrada**: janelas FASTA nomeadas como `CHR_START_END.fa` (ex.: `2_15894912_16044864.fa`), 50% de overlap.
* **Saída**: para cada janela, um `.npy` com shape **(T=149 952, d)** + `.json` de metadados. Opcionalmente, um único **memmap** `(N, T, d)` para treino rápido.

---

# Pré-requisitos

* **Modelo**: `evo2_7b` (ou outro checkpoint Evo2).
* **Arquivos**:

  * FASTA padronizado (cromossomos `1..5`, `M`, `C`), com janelas geradas (ex.: `create_windows/windows_149952_full/`).
  * Rótulos **Y** já construídos (ex.: `.../labels_basewise/Y_149952.*`), que definem a **ordem canônica** das janelas via `Y_149952.index.tsv`.
* **Ambiente**: Python 3.10+ com `torch`, `numpy`, `tqdm` e o pacote `evo2`.

Diretórios usados no projeto:

```
/mnt/gs21/scratch/dasilvaf/evo2/nick/create_windows/windows_149952_full/     # FASTAs por janela
/mnt/gs21/scratch/dasilvaf/evo2/nick/create_embeddings/embeddings_149952_basewise/  # saída
/mnt/gs21/scratch/dasilvaf/evo2/nick/create_dataset/standard_tested/labels_basewise/ # Y base-wise
```

---

# Decisões de projeto (o “porquê”)

1. **Base-wise de verdade**
   Para treinar segmentação por base, o ideal é um vetor **por base**. Se o tokenizador do Evo2 **não** for 1-base/1-token:

   * extraímos embeddings **por token** (rodada única no tile inteiro), e
   * **convertimos token→base**:

     * `native` se `#tokens == T`;
     * `repeat_k` quando `T % #tokens == 0`;
     * **`linear`** (interpolação) nos demais casos.
       Isso garante `(T, d)` consistente, sem reprocessar o Y.

2. **Sem chunking por padrão**
   O script roda o **tile inteiro**. Se o modelo/VRAM não suportar, a equipe tem uma variante com chunking e overlap interno — mas mantemos **fora** deste fluxo para simplicidade.

3. **Tipos numéricos**
   O Evo2 pode devolver **bfloat16**. O NumPy não salva BF16 nativamente: convertemos para **float32** (ou `float16` para economizar espaço) **antes** de gravar.

4. **Leitura correta do FASTA**
   Encontramos um bug inicial lendo **apenas** a 1ª linha (header `>`), o que gerou embeddings “patch-wise” (ex.: `(41, 4096)`). Corrigimos para **concatenar todas as linhas de sequência** (ignorando `>`).

---

# Script oficial (sem chunking)

Salve como `embed_evo2_basewise.py`.

```python
#!/usr/bin/env python3
import argparse, json, os, pathlib
from typing import List
import numpy as np
import torch
from tqdm import tqdm
from evo2 import Evo2

DEFAULT_LAYER = "blocks.28.mlp.l3"
DEFAULT_MODEL = "evo2_7b"

def parse_args():
    ap = argparse.ArgumentParser("Extrai embeddings base-wise (um vetor por base) sem chunking.")
    ap.add_argument("--indir",  required=True, type=pathlib.Path, help="Pasta com janelas FASTA (*.fa, *.fasta).")
    ap.add_argument("--outdir", required=True, type=pathlib.Path, help="Pasta de saída dos .npy/.json.")
    ap.add_argument("--model",  default=DEFAULT_MODEL, help="Checkpoint Evo2 (evo2_7b, evo2_40b, ...).")
    ap.add_argument("--layer",  default=DEFAULT_LAYER, help="Camada a extrair (ex.: blocks.28.mlp.l3).")
    ap.add_argument("--recursive", action="store_true", help="Vasculhar subpastas.")
    ap.add_argument("--hf_cache", type=pathlib.Path, help="Cache do HuggingFace (opcional).")
    return ap.parse_args()

def list_fastas(indir: pathlib.Path, recursive: bool) -> List[pathlib.Path]:
    pat = "**/*.fa*" if recursive else "*.fa*"
    return sorted(indir.glob(pat))

def read_fasta_seq(path: pathlib.Path) -> str:
    seq = []
    for line in path.read_text().splitlines():
        if line and not line.startswith(">"):
            seq.append(line.strip())
    seq = "".join(seq).upper()
    if not seq or not set(seq) <= set("ACGTN"):
        raise ValueError(f"FASTA inválido em {path.name}: caracteres {set(seq) - set('ACGTN')}")
    return seq

@torch.inference_mode()
def embed_full_tile(evo: Evo2, input_ids: torch.Tensor, layer: str) -> torch.Tensor:
    device = next(evo.model.parameters()).device
    _, out = evo(input_ids.to(device), return_embeddings=True, layer_names=[layer])
    return out[layer].squeeze(0)  # [P, d]

def tokens_to_bases(token_embs: torch.Tensor, T: int):
    P, d = token_embs.shape
    if P == T:
        return token_embs, "native"
    if T % P == 0:
        K = T // P
        return token_embs.repeat_interleave(K, dim=0), "repeat_k"
    # Interpolação linear ao longo dos tokens
    device = token_embs.device
    pos = torch.linspace(0, P - 1, T, device=device)
    left  = pos.floor().long().clamp(0, P - 1)
    right = pos.ceil().long().clamp(0, P - 1)
    w = (pos - left.float()).unsqueeze(1)           # [T,1]
    emb_left, emb_right = token_embs[left], token_embs[right]
    embs = (1 - w) * emb_left + w * emb_right
    return embs, "linear"

def main():
    args = parse_args()
    if args.hf_cache: os.environ["HF_HOME"] = str(args.hf_cache)

    device = "cuda" if torch.cuda.is_available() else "cpu"
    evo = Evo2(args.model)
    evo.model.to(device).eval()
    tok = evo.tokenizer

    fas = list_fastas(args.indir, args.recursive)
    if not fas: raise SystemExit(f"Nenhum FASTA encontrado em {args.indir}")
    args.outdir.mkdir(parents=True, exist_ok=True)

    for fa in tqdm(fas, desc="Base-wise"):
        stem = fa.stem  # ex: 1_12345_67890
        out_npy  = args.outdir / f"{stem}.npy"
        out_meta = args.outdir / f"{stem}.json"
        if out_npy.exists() and out_meta.exists():
            tqdm.write(f"→ {stem} já existe; pulando.")
            continue

        seq = read_fasta_seq(fa)
        T = len(seq)
        input_ids = torch.tensor(tok.tokenize(seq), dtype=torch.long).unsqueeze(0)  # [1, P]
        token_embs = embed_full_tile(evo, input_ids, args.layer)                    # [P, d]

        base_embs, mode = tokens_to_bases(token_embs, T)                            # [T, d]
        # ⚠️ NumPy não salva bfloat16: converta para float32/float16 antes de salvar
        np.save(out_npy, base_embs.detach().to(torch.float32).cpu().numpy())
        meta = {
            "model": args.model,
            "layer": args.layer,
            "seq_len_bp": int(T),
            "num_tokens": int(token_embs.shape[0]),
            "hidden_dim": int(base_embs.shape[1]),
            "conversion_mode": mode,   # 'native' | 'repeat_k' | 'linear'
            "device_used": device,
        }
        json.dump(meta, open(out_meta, "w"), indent=2)

    print("Concluído.")

if __name__ == "__main__":
    main()
```

### Como executar (exemplo do projeto)

```bash
python3 embed_evo2_basewise.py \
  --indir   /mnt/gs21/scratch/dasilvaf/evo2/nick/create_windows/windows_149952_full \
  --outdir  /mnt/gs21/scratch/dasilvaf/evo2/nick/create_embeddings/embeddings_149952_basewise \
  --model   evo2_7b \
  --layer   blocks.28.mlp.l3 \
  --recursive
```

> **Importante**: este script **não** faz chunking. Se o tile inteiro não couber no contexto/VRAM e o modelo acusar erro, reduza o tamanho das janelas **ou** use a variante com chunk/overlap (documentada em um anexo opcional futuro).

---

# Verificações rápidas (sanidade)

```bash
# 1) número de embeddings = número de FASTAs/janelas
ls -1 /mnt/.../embeddings_149952_basewise/*.npy | wc -l

# 2) forma e dtype de um .npy qualquer
python3 - <<'PY'
import numpy as np, glob, os
OUT="/mnt/.../embeddings_149952_basewise"
p=sorted(glob.glob(os.path.join(OUT,"*.npy")))[0]
a=np.load(p, mmap_mode='r')
print(os.path.basename(p), a.shape, a.dtype)  # esperado: (149952, d) float32
PY

# 3) conversão usada (native / repeat_k / linear)
head -20 /mnt/.../embeddings_149952_basewise/1_*.json
```

---

# Boas práticas

* **Nomes de arquivos**: mantenha `CHR_START_END` coerente com `Y_149952.index.tsv`.
* **Reprodutibilidade**: salve os `.json` com `model`, `layer`, `num_tokens`, `conversion_mode`.
* **Precisão vs espaço**: `float32` é seguro; `float16` reduz para ~50% do espaço.
* **Alinhamento X↔Y**: sempre empacote/ordene **seguindo o `Y_149952.index.tsv`**.

---

## Próximos passos (downstream)

* Empacotar as embeddings para **memmap (N, T, d)**.
* DataLoader com sub-janelas (para caber em VRAM), `BCEWithLogitsLoss(pos_weight=4.03)`.
* Split **por cromossomo** (evita vazamento por overlap entre tiles).
* Métricas: **AUPRC** base-wise e **IoU** por segmento (com pós-processamento de runs).

---

**Contato interno**: se o modelo não aceitar o tile inteiro e você quiser ativar o chunking, peça a variante “curta” com `chunk_tokens/overlap` — mantemos em anexo para não poluir o fluxo principal.
