First i splited the chr4 into chunks of desired length with 

module load SAMtools/1.19.2-GCC-13.2.0
samtools faidx GCF_000001735.4_TAIR10.1_genomic.fna NC_003075.7   > chr4_TAIR10.fna

module load  BEDTools/2.31.0-GCC-12.3.0
generate_windows_chr4.sh  8192 (in this case)

```python
#!/usr/bin/env bash
# generate_windows_chr4.sh  <window_size_bp>
# Creates: windows_<SIZE>/NC_003075.7_<start>_<end>.fa  (one file per window)

set -euo pipefail

################################################################################
# CONFIGURE THESE TWO PATHS ONCE
################################################################################
CHR4_FASTA="/mnt/gs21/scratch/dasilvaf/evo2_arabidopsis/chr4_TAIR10.fna"   # NC_003075.7
BEDTOOLS=$(command -v bedtools)

################################################################################
# ARG PARSING
################################################################################
[[ $# -ne 1 ]] && { echo "Usage: $0 <window_size_bp>"; exit 1; }
WIN=$1
OUTDIR="windows_${WIN}"
BEDFILE="${OUTDIR}/chr4_${WIN}.bed"

mkdir -p "$OUTDIR"

################################################################################
# 1) Build BED of contiguous windows across chr4
################################################################################
echo "Creating BED for ${WIN}-bp windows …"
$BEDTOOLS makewindows -g /mnt/gs21/scratch/dasilvaf/evo2_arabidopsis/GCF_000001735.4_TAIR10.1_genomic.fna.fai -w "$WIN" -s "$WIN" \
    | awk -v OFS="\t" '{print $1,$2,$3, "NC_003075.7_"$2"_"$3}' > "$BEDFILE"

################################################################################
# 2) Extract multi-FASTA, then split into individual files
################################################################################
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

This is the script to create the embeddings

also i am logging on h200 with salloc 
>salloc --gpus=h200:1 --cpus-per-gpu=16 --mem=64G --time=2:00:00

```python
#!/usr/bin/env python3
"""
embed_evo2.py  – Evo2 embedding for one FASTA window
"""
import argparse, pathlib, sys, time
import torch
from evo2 import Evo2


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--fasta",  required=True, help="single-window FASTA")
    p.add_argument("--outdir", required=True, help="directory for .pt tensor")
    return p.parse_args()

def main() -> None:
    args = parse_args()
    t0 = time.time()

    # 1. Model (no dtype argument – older Evo2 builds)
    evo2_model = Evo2('evo2_7b')

    # 2. Read sequence
    sequence = "".join(pathlib.Path(args.fasta).read_text().splitlines()[1:]).upper()

    # 3. Tokenise
    input_ids = torch.tensor(
        evo2_model.tokenizer.tokenize(sequence),
        dtype=torch.int,
    ).unsqueeze(0).to('cuda:0')

    layer_name = 'blocks.28.mlp.l3'
    #ids = torch.tensor(tok.tokenize(seq), dtype=torch.int)[None]
        #if torch.cuda.is_available():
            #ids = ids.cuda(); model = model.cuda()

    # 4. Forward
    #with torch.inference_mode():
    outputs, embeddings = evo2_model(input_ids, return_embeddings=True, layer_names=[layer_name])

    # ── 5. save tensor ───────────────────────────────────────────────────────
    outdir = pathlib.Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    outfile = outdir / (pathlib.Path(args.fasta).stem + ".pt")
    torch.save(embeds[args.layer].squeeze(0).cpu(), outfile)

    # ── 6. log ───────────────────────────────────────────────────────────────
    elapsed = time.time() - t0
    sys.stderr.write(f"[embed_evo2] {outfile.name}  ({len(sequence):,} bp)  {elapsed:,.2f}s\n")


if __name__ == "__main__":
    main()
```

and this is the slurm script
```bash
#!/bin/bash --login
#SBATCH --job-name=iwgc_one
#SBATCH -N 1
#SBATCH --gpus-per-node=h200:1
#SBATCH --cpus-per-gpu=16
#SBATCH --mem=64G
#SBATCH --time=1:00:00
#SBATCH -o "/mnt/gs21/scratch/dasilvaf/evo2/logs/stdout.%x.%j"
#SBATCH -e "/mnt/gs21/scratch/dasilvaf/evo2/logs/stderr.%x.%j"

#module load singularity   # if not already in environment

FASTA=NC_003075.7_0_8192.fa              # pick any one file
WINDIR=$PWD/windows_8192
OUTDIR=$PWD/embeddings_8192
SCRIPT=$PWD/embed_evo2.py
SIF=$PWD/evo2_latest.sif
HFCACHE=$PWD/huggingface

echo "START $(date --iso-8601=seconds)  $(hostname)"

singularity exec --nv \
  -B "$HFCACHE:/root/.cache/huggingface" \
  -B "$WINDIR:/workspace/windows" \
  -B "$OUTDIR:/workspace/embeddings" \
  -B "$SCRIPT:/workspace/embed_evo2.py" \
  "$SIF" \
  python3 /workspace/embed_evo2.py \
        --fasta "/workspace/windows/$FASTA" \
        --outdir /workspace/embeddings \

echo "END   $(date --iso-8601=seconds)"
echo "DEBUG host WINDIR = $WINDIR"
ls -1 "$WINDIR" | head
``` 