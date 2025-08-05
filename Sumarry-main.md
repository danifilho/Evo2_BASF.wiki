# Summary
- [1. Fasta file generation](#Fasta_file_generation)
- [2. Embeddings extraction with Evo2](#Embeddings_extraction_with_evo2)
- [3. Creating the Y.npy from ReMap 2022](#Creating_the_y.npy)

<a name="Fasta_file_generation"></a> 
# 1. Fasta file generation

<p> The objective is to cut the TAIR10 reference genome to generate the windows for teh embeddings. For this, we used generate_windows.sh that<p>
<p> Everything was runned inside dev-amd4-h200. First you need to activate Betools module <p>

```bash
module load BEDTools/2.31.0-GCC-12.3.0

# Then when you load the script specifying the window size 
./generate_windows_chr4.sh 149952
# You will see something like
Creating BED for 149952-bp windows …
Extracting FASTA …
Splitting multi-FASTA into individual files …
DONE – FASTA windows in windows_test_149952_full/
# it took me 5 minutes
```

- Calls bedtools makewindows -g TAIR10.fna.fai -w $WIN -s $STEP (WIN=149 952 bp, STEP=WIN/2 to 50% overlap)
- Adjust the names with awk to generate <chr>_<start>_<end> for each BED line.

```bash
#!/usr/bin/env bash
# generate_windows_chr4.sh  <window_size_bp>
# Creates: windows_<SIZE>/NC_003075.7_<start>_<end>.fa  (one file per window)

set -euo pipefail


# 1) Configuring two paths

CHR4_FASTA="/mnt/gs21/scratch/dasilvaf/evo2_arabidopsis/GCF_000001735.4_TAIR10.1_genomic.fna"   # NC_003075.7
BEDTOOLS=$(command -v bedtools)

# 2) parsinh args

[[ $# -ne 1 ]] && { echo "Usage: $0 <window_size_bp>"; exit 1; }
WIN=$1
OUTDIR="windows_${WIN}_full"
BEDFILE="${OUTDIR}/tair10_${WIN}.bed"
STEP=$(( WIN / 2 ))

mkdir -p "$OUTDIR"

# 3) Building BED of contiguous windows across chr4

$BEDTOOLS makewindows -g "$CHR4_FASTA.fai" -w "$WIN" -s "$STEP" \
  | awk -v OFS="\t" '{print $1,$2,$3, $1"_"$2"_"$3}' > "$BEDFILE"

echo "Creating BED for ${WIN}-bp windows …"
#$BEDTOOLS makewindows -g /mnt/gs21/scratch/dasilvaf/evo2_arabidopsis/GCF_000001735.4_TAIR10.1_genomic.fna.fai -w "$WIN" -s "$WIN" \
#    | awk -v OFS="\t" '{print $1,$2,$3, "NC_003075.7_"$2"_"$3}' > "$BEDFILE"

# 4) Extracting multi-FASTA, then splitting into individual files

echo "Extracting FASTA …"
MULTIFASTA="${OUTDIR}/chr4_${WIN}.fa"
$BEDTOOLS getfasta -fi "$CHR4_FASTA" -bed "$BEDFILE" -name -fo "$MULTIFASTA"

echo "Splitting multi-FASTA into individual files …"
awk -v outdir="$OUTDIR" '
    /^>/ {
	split($0, a, "::")                # a[1] = ">NC_003075.7_0_8192"
        fname = substr(a[1], 2) ".fa"     # drop leading ">"
        f = outdir "/" fname
        next
    }
    { print > f }
' "$MULTIFASTA"

rm "$MULTIFASTA"
echo "DONE – FASTA windows in $OUTDIR/"
```

- The output is the directory windows_149952_full/ with one FASTA per chromosome, splitted in individual files .fa one per window.
- We also have a single .bed file for all the windows called tair10_149952.bed (hold on cause we're going to use it later at [3. Y.npy datast](#Y.npy_dataset))

<a name="Embeddings_extraction_with_evo2"></a>
# 2 Embeddings extractions with evo2

## 2.1 Hugging face and singularity image for evo2
<p>For this step, a hugging face cache was necessary. This was the only way I was able to run Evo2, maybe we can find an optimal way but i just needed to configure at once<p>

### 2.1.1 Evo2 conda environment
```bash
# Creating conda environmet
conda create -n Evo2 python=3.12

conda activate Evo2
conda install -c nvidia cuda-nvcc cuda-cudart-dev
conda install -c conda-forge transformer-engine-torch=2.3.0
pip install flash-attn==2.8.0.post2 --no-build-isolation

# Clonning evo2 repo
git clone https://github.com/arcinstitute/evo2
cd evo2
pip install -e .

# test set 
python -m evo2.test.test_evo2_generation --model_name evo2_7b
```

### 2.1.2 Hugging face CLI login
```bash
# (this will be at the main directory /evo2 dir)
pip install --user --upgrade huggingface-hub
~/.local/bin/huggingface-cli login

# You will see something like
 ~/.local/bin/huggingface-cli login

# Preparing local hugging face cache
mkdir -p $PWD/huggingface
cp ~/.cache/huggingface/token $PWD/huggingface/
chmod 600 $PWD/huggingface/token
```

## 2.2 Embeddings extraction script
### 2.2.1 Some errors and configuration on HPCC
<p>I logged into salloc and used the conda environment to extract the embeddings <p>

>salloc --gpus=h200:1 --cpus-per-gpu=16 --mem=64G --time=2:00:00

- <p>For some reason, i was facing some memory issues called 'OSError: [Errno 122] Disk quota exceeded: '/mnt/home/dasilvaf/.triton/cache/QLAEYTJR4KV5WSBGJKRUAKVP475DE47NW7P4XMI2RFXBOIE5TZ4Q''. So I had to move the triton cache to my $SCRATCH with<p> 

```bash
export TRITON_CACHE_DIR=/mnt/gs21/scratch/dasilvaf/.triton_cache
```
- Also, i was dealing with the following error bc the python and the conda libs were separated while using salloc. The solution was just to source the miniconda path before activating the environment

```bash
# The error
OSError: libcudnn_graph.so.9: cannot open shared object file: No such file or directory

# How to fix
module purge
source ~/miniconda3/etc/profile.d/conda.sh
conda activate Evo2
hash -r  
```
## Using embed_evo2.py with salloc

<p>The command was quite big, but i needed to pinpoint each directory with perfection (this might be automatized with nextflow or snakemake easily though)

```bash
# If the hf_cache flag isn't working properly, please try to export befor running
export HF_HOME="$HFCACHE"

# Command
python /mnt/gs21/scratch/dasilvaf/evo2/nick/create_embeddings/embed_evo2.py \
       --indir  /mnt/gs21/scratch/dasilvaf/evo2/nick/create_windows/windows_test_149952_full \
       --outdir /mnt/gs21/scratch/dasilvaf/evo2/nick/create_embeddings/embeddings_149952_full \
       --model  evo2_7b \
       --layer  blocks.28.mlp.l3 \
       --recursive \
       --hf_cache /mnt/gs21/scratch/dasilvaf/evo2/nick/huggingface

```
>This process for the 149952 windows took me 4 hours aprox. with the following script

```python
#!/usr/bin/env python3
"""
embed_evo2.py – gera embeddings Evo 2 para todas as janelas FASTA em um diretório.

Uso básico (GPU):
    python embed_evo2.py \
        --indir fasta_windows/ \
        --outdir embeddings_full \
        --model evo2_7b \
        --layer blocks.28.mlp.l3 \
        --recursive \
        --hf_cache ./huggingface        # opcional: onde salvar os pesos
"""

from __future__ import annotations

import argparse
import os
import pathlib
import sys
import time
from typing import List

import torch
from evo2 import Evo2
from tqdm import tqdm


# --------------------------------------------------------------------------- #
#  Argumentos de linha de comando                                             #
# --------------------------------------------------------------------------- #
def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Embed every FASTA window in a directory with Evo 2."
    )
    p.add_argument(
        "--indir",
        required=True,
        type=pathlib.Path,
        help="Diretório com *.fa / *.fasta (janelas).",
    )
    p.add_argument(
        "--outdir",
        default=pathlib.Path("embeddings_full"),
        type=pathlib.Path,
        help="Para onde escrever os tensores .pt (criado se não existir).",
    )
    p.add_argument(
        "--layer",
        default="blocks.28.mlp.l3",
        help="Nome da camada a extrair (paper cita blocks.27.mlp.l3).",
    )
    p.add_argument(
        "--model",
        default="evo2_7b",
        help="Checkpoint Evo 2 a carregar (evo2_7b, evo2_40b, etc.).",
    )
    p.add_argument(
        "--recursive",
        action="store_true",
        help="Explorar subdiretórios dentro de --indir.",
    )
    p.add_argument(
        "--hf_cache",
        type=pathlib.Path,
        help="Caminho para cache do HuggingFace (opcional).",
    )
    return p.parse_args()


# --------------------------------------------------------------------------- #
#  Utilidades                                                                 #
# --------------------------------------------------------------------------- #
def get_fasta_paths(indir: pathlib.Path, recursive: bool) -> List[pathlib.Path]:
    pattern = "**/*.fa*" if recursive else "*.fa*"
    return sorted(indir.glob(pattern))


def load_sequence(path):
    return path.read_text().splitlines()[0].strip().upper()
# --------------------------------------------------------------------------- #
#  Função principal                                                           #
# --------------------------------------------------------------------------- #
def main() -> None:
    args = parse_args()

    # Configura cache HuggingFace, se solicitado
    if args.hf_cache:
        os.environ["HF_HOME"] = str(args.hf_cache)

    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"-> usando dispositivo: {device}")

    # Instancia o modelo diretamente no device desejado
    t0 = time.time() 
    evo2_model = Evo2(args.model)        # sem device=
    evo2_model.model.to(device)          # move pesos p/ GPU
    evo2_model.model.eval()              # modo inferência

    tok = evo2_model.tokenizer

    print(f"-> modelo {args.model} carregado em {time.time() - t0:.1f}s")

    # Descobre arquivos FASTA
    fasta_paths = get_fasta_paths(args.indir, args.recursive)
    if not fasta_paths:
        sys.exit(f"Nenhum FASTA encontrado em {args.indir}")
    args.outdir.mkdir(exist_ok=True, parents=True)

    # Loop principal
    for fa_path in tqdm(fasta_paths, desc="Embeddings", unit="file"):
        out_file = args.outdir / f"{fa_path.stem}.pt"
        if out_file.exists():
            tqdm.write(f"→ {out_file.name} já existe; pulando.")
            continue

        sequence = load_sequence(fa_path)
        input_ids = torch.tensor(tok.tokenize(sequence), dtype=torch.int, device=device).unsqueeze(0)

        with torch.inference_mode():
            _, embeddings = evo2_model(
                input_ids, return_embeddings=True, layer_names=[args.layer]
            )

        torch.save(embeddings[args.layer].squeeze(0).cpu(), out_file)
        tqdm.write(f"✓ salvo {out_file.name}")

    print(
        f"\nConcluído – {len(fasta_paths)} arquivos em {time.time() - t0:.1f}s. "
        f"Tensores em {args.outdir.resolve()}"
    )


if __name__ == "__main__":
    main()


``` 

- Transform each window in a embeddings tensor (L, d) ready to downstream
- embed_evo2.py 
    - Tokenization: each sequence with L lengh is converted in IDs by Evo2 tokenizer;
    - Inference: evo2_model(input_ids, return_embeddings=True) returns embeddings per position;
    - Layer: we followed recommendations on the paper and by pattern extracted blocks.28.mlp.l3;
    - Output: write Lxd (149942x4096) in .py, at embeddings_149952_full/. 

```bash
# I did confirmed the dimensions, first i ran the modules 
module purge
module load foss/2023a                                
module load PyTorch/2.1.2-foss-2023a-CUDA-12.1.1 with 

# then the quick script
python - <<'PY'
import torch, pathlib

pt_file = pathlib.Path("/mnt/gs21/scratch/dasilvaf/evo2/create_embeddings/embeddings_149952_full/NC_003070.9_0_149952.pt")
t = torch.load(pt_file, map_location="cpu")
print(f"{pt_file.name} → shape = {tuple(t.shape)}  (L = {t.shape[0]}, d = {t.shape[1]})")
PY

# and the result was 
NC_003070.9_0_149952.pt → shape = (149952, 4096)  (L = 149952, d = 4096)
```

# 3 Creating the datasets
<a name="Y.npy_dataset"></a>

## 3.1 Y.npy dataset (based on ReMap2022 peaks)
- For each window (each .pt shard), we wabt a vector of lenght 149952 (one position per bp that contains 
    - 1 for nucleotides that overlap CRM peaks from ReMap2022 
    - 0 for the rest

### 3.1.1 Chromosomes standardizing
<p>I was having some conflicts trying to use the data from TAIR10 and ReMap2022 database, because they were using different chromosome notations. Using the script to_std.awk, I converted both with a standardized format:

```bash 
BEGIN{FS=OFS="\t";
  map["NC_003070.9"]="1"; map["NC_003071.7"]="2"; map["NC_003074.8"]="3";
  map["NC_003075.7"]="4"; map["NC_003076.8"]="5"; map["NC_000932.1"]="C";
  map["NC_037304.1"]="M";
  map["Chr1"]="1"; map["Chr2"]="2"; map["Chr3"]="3"; map["Chr4"]="4";
  map["Chr5"]="5"; map["ChrC"]="C"; map["ChrM"]="M";
}
{ if($1 in map) $1=map[$1]; print } 
```
<p>Usage:<p>

```bash 
# standardizing ReMap CRM
awk -f to_std.awk /mnt/gs21/scratch/dasilvaf/evo2/nick/create_dataset/ReMap/remap2022_crm_macs2_TAIR10_v1_0.bed.gz > crm_std.bed

# standardizing windows (the same outputed by the generate_windows.sh script)
awk -f to_std.awk /mnt/gs21/scratch/dasilvaf/evo2/nick/create_windows/windows_test_149952_full/tair10_149952.bed > windows149k_std.bed
```


EU PAREI EM: COMO FAZER O Y.NPY E O X.NPY, APENAS. NÃO AGUENTO MAIS MAS O RESTO ESTA FUNCIONANDO. 
---

<a name="Creating_the_y.npy"></a>
# 3. Creating the Y.npy with the labels from ReMap2022




Then, using the script make_masks_150kb.py that 
- Uploads in memory all the CRM standardized peaks (crm_std.bed) in a dictionary { cromossome → [(start₁,end₁), (start₂,end₂), …] }

- For each .pt file, in embeddings_149952_full/:
    - Extracts the name of the file (uid =  "NC_003070.9_0_149952")
    - Alocates a vector masks of zero with LEN = 149952 (one element per base)
    - Iterates over the CRM peak that overlaps this window
    - For each peak (ps, pe) that overlaps, label it as 1.
    - Save this vector at labels_149952_full/<uid>.mask.npy.
    
```python
# make_masks_150kb.py -------------------------------------------------------
import numpy as np, torch
from pathlib import Path
from bisect import bisect_left
from tqdm import tqdm
from load_crm import load_crm_by_chrom

WIN_LEN = 149_952
EMB_DIR = Path("embeddings_149952_full")         # seus .pt
CRM_BED = Path("crm_std.bed")
OUT_DIR = Path("labels_149952_full"); OUT_DIR.mkdir(exist_ok=True)

crm = load_crm_by_chrom(CRM_BED)                 # dict 1→[(s,e),...]

def overlaps(lst, s, e):
    """Yield (ps,pe) dentro do intervalo [s,e)."""
    i = bisect_left(lst, (s, -1))
    while i < len(lst) and lst[i][0] < e:
        ps, pe = lst[i]; i += 1
        if pe > s:
            yield max(ps, s), min(pe, e)

for pt in tqdm(sorted(EMB_DIR.glob("*.pt")), desc="masks"):
    uid = pt.stem                         # 1_0_149952  **já padronizado**
    chrom, s, e = uid.rsplit("_", 2); s = int(s); e = int(e)

    out = OUT_DIR / f"{uid}.mask.npy"
    if out.exists(): continue

    mask = np.zeros(WIN_LEN, dtype="uint8")
    for ps, pe in overlaps(crm.get(chrom, []), s, e):
        mask[ps - s : pe - s] = 1
    np.save(out, mask)
print("✔️  geradas", len(list(OUT_DIR.glob('*.mask.npy'))), "máscaras")
``` 
