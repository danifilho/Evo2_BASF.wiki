
## Visão geral

ReMap 2022 oferece o catálogo mais amplo e controlado de *cis‑regulatory modules* (CRMs) já reunido para **Arabidopsis thaliana** (228 k – 233 k regiões). Ele combina curadoria de qualidade ENCODE‑like com *clustering* de picos ChIP/DAP para entregar *hot‑spots* de co‑ligação de múltiplos fatores – excelentes rótulos **fracos**, porém em larga escala, para redes profundas. Trabalhos recentes treinam CNNs, Transformers, GCNs e regressões nesses **candidatos** e usam os poucos milhares de CREs *in vivo* validados (VISTA, REDfly, STARR‑seq, EPD‑new) apenas para **teste externo**.  
Essa separação maximiza poder estatístico, evita *overfitting* e segue o padrão de publicações de 2021‑2025.

---

## Por que escolher **ReMap 2022** como rótulo de treino

### Cobertura e foco em plantas
* **795 experimentos TAIR10** (464 ChIP‑seq, 331 DAP‑seq) → **4,8 M** picos de TF; o *clustering* gera **228 624** CRMs (TF‑only) ou **233 380** CRMs (TF + histona).  
* Arabidopsis dispõe de menos epigenomas públicos que humano; ReMap é um dos poucos bancos que padroniza **todas** as amostras vegetais em um pipeline único.

### Qualidade de curadoria
* Cada pico passa filtros **NSC > 1.05, RSC > 0.8** e **FRiP** definidos pelo ENCODE.  
* CRMs usam somente picos **não‑redundantes** e exigem ≥ 2 picos por módulo, reduzindo falsos positivos.

### Formato pronto para ML
* Arquivo **BED9** traz `(chr, start, end, TF‑list, score = nº picos)`; basta cortar para BED6 ou converter em TSV/GFF. O **score** pode entrar como *feature* numérica.  
* Licença **CC‑BY 4.0** permite redistribuir o arquivo (citando os autores).

---

## Precedente em ML usando ReMap (ou candidatos equivalentes)

| Ano | Estudo | Uso de ReMap / candidatos |
| --- | ------ | ------------------------- |
| 2021 | **ANANSE** – enhancer GRN | Regressão logística em > 1 M picos ReMap‑2018 para inferir redes TF‑gene |
| 2022 | **C.Origami** | Integra DNA + CTCF + ATAC; usa 423 TFs ReMap‑2022 para enriquecimento pós *in‑silico* mutagênese |
| 2023 | **ExplaiNN** | CNN interpretável avaliada em binding & acessibilidade com picos ReMap/ENCODE como rótulo |
| 2023 | **CREaTor** | Transformer hierárquico treinado em enhancers cCRE para prever pares enhancer‑gene |
| 2024 | **Cross‑species TF binding** | Rede adversarial que calibra proporção de picos ReMap‑2022 antes de transferência entre espécies |
| 2024 | **G4‑cCRE study** | Classifica G‑quadruplex CREs usando densidade de motivos ReMap‑2022 como *feature* |
| 2024 | **5hmC‑GCN** | Grafo prioriza enhancers; anota nós com ReMap‑2022 + UniBind |
| 2024 | **Less‑is‑More peak selection** | Compara CNNs treinadas em subconjuntos mínimos vs. catálogo completo ReMap‑2022 |
| 2025 | **deepTFBS** | Foundation model cross‑species treinado com ReMap + ENCODE como rótulos fracos |

---

## Por que **candidatos** para treino e **validados** para teste

### Vantagens dos candidatos (ReMap 2022, cCRE, ACRs)
* **10² – 10⁶ exemplos** → evita *underfitting* nos embeddings Evo 2.  
* Cobrem múltiplos tecidos, condições e TFs, capturando a diversidade de gramática regulatória.  
* Pipeline idêntico facilita expansão para outras espécies.

### Limitações dos conjuntos validados

| Recurso | Escopo | N elementos |
| ------- | ------ | ----------- |
| **VISTA Browser** (mouse/humano, repórter *in vivo*) | < 3 k | |
| **REDfly** (Drosophila) | 22 k enhancers/silencers | |
| **EPD‑new** (*Arabidopsis*, promotores via CAGE/RACE) | 31 k | |

Muito confiáveis, mas pequenos ou enviesados – treinar só neles leva a superespecialização.

### Estratégia híbrida adotada
1. **Treinar** Evo 2 + logistic/MLP sobre **ReMap 2022 CRM TF‑only** (y = 1) vs. fundo GC‑casado (y = 0).  
2. **Validar** AUROC/AUPRC em VISTA, REDfly, EPD‑new (mantidos fora de treino).  
3. Ajustar *hyper‑params* se o desempenho cair; opcional PU‑learning para refinamento.

---

## Decisões práticas registadas

| Passo | Escolha | Justificativa |
| ----- | ------- | ------------- |
| **Download** | `remap2022_crm_macs2_TAIR10_v1_0.bed.gz` | TF‑only → maior precisão, 228 k linhas manejáveis |
| **Conversão** | Cortar para BED6; `score` opcional | Colunas 7‑9 são apenas RGB |
| **Negativos** | Janelas fora dos CRMs (mesmo tamanho/GC) | Evita viés de composição |
| **Validação** | VISTA & EPD‑new; STARR‑seq *Arabidopsis* se disponível | Teste independente |
| **Métrica** | ROC‑AUC, PR‑AUC; *split* por cromossomo | Padrão nos papers citados |

---

## Referências selecionadas

* ReMap 2022 – Nucleic Acids Res. 2022  
* ANANSE – Nucleic Acids Res. 2021  
* C.Origami – Nat. Biotechnol. 2022  
* ExplaiNN – Genome Biol. 2023  
* CREaTor – Genome Biol. 2023  
* (…demais estudos listados na tabela…)

---

## Script de preparação do dataset

```python
#!/usr/bin/env python
# prepare_dataset_list.py – requer RAM ≥ 120 GB

from pathlib import Path
import tempfile, subprocess, torch, numpy as np, pandas as pd
from tqdm import tqdm

WIN        = 128
EMB_DIR    = Path("/mnt/gs21/scratch/dasilvaf/evo2/embeddings_149952_full")
CRM_BED    = Path("/mnt/gs21/scratch/dasilvaf/evo2/ReMap/remap2022_crm_macs2_TAIR10_v1_0.bed.gz")
OUT_X      = Path("X.npy")
OUT_Y      = Path("y.npy")
OUT_META   = Path("meta.tsv")

def get_labels(bed_rows):
    """Retorna 0/1 para cada linha BED via bedtools intersect."""
    with tempfile.NamedTemporaryFile("w+", delete=False) as tmp:
        tmp.writelines("\t".join(map(str, r)) + "\n" for r in bed_rows)
        tmp.flush()
        found = subprocess.check_output(
            ["bedtools", "intersect", "-u", "-a", tmp.name, "-b", str(CRM_BED)]
        ).decode().splitlines()
    hits = {l.split("\t")[3] for l in found}
    return [1 if r[3] in hits else 0 for r in bed_rows]

rows, labels, meta = [], [], []

for shard in tqdm(sorted(EMB_DIR.glob("*.pt")), desc="shards"):
    chrom, s, e = shard.stem.rsplit("_", 2)
    if int(e) - int(s) != 149_952:
        continue  # descarta shards curtos

    tensor = torch.load(shard, map_location="cpu").float()
    bed_batch = []
    for idx in range(tensor.shape[0]):
        w_start = int(s) + idx * WIN
        w_end   = w_start + WIN
        uid     = f"{shard.stem}::{idx}"
        bed_batch.append([chrom, w_start, w_end, uid])

    batch_labels = get_labels(bed_batch)

    rows.extend(tensor.numpy())
    labels.extend(batch_labels)
    meta.extend({"id": b[3], "label": lab}
                for b, lab in zip(bed_batch, batch_labels))

np.save(OUT_X, np.asarray(rows, dtype="float32"))
np.save(OUT_Y, np.asarray(labels, dtype="uint8"))
pd.DataFrame(meta).to_csv(OUT_META, sep="\t", index=False)
print("Feito!  X:", OUT_X.stat().st_size/1e9, "GB   N =", len(labels))
```

# Alocar nó com RAM ilimitada (partition intel18)
salloc -p intel18 -N1 -w skl-141 -c 32 --mem=0 -t 02:00:00 -J prep_evo2

# Carregar módulos essenciais e instalar dependências locais
module purge
module load foss/2023a
module load BEDTools/2.31.0-GCC-12.3.0

python -m pip install --quiet --no-cache-dir \
    "numpy<2" pandas tqdm "torch==2.2.2+cpu" \
    -f https://download.pytorch.org/whl/torch_stable.html


