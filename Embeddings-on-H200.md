First i splited the chr4 into chunks of desired length with 

module load SAMtools/1.19.2-GCC-13.2.0
samtools faidx GCF_000001735.4_TAIR10.1_genomic.fna NC_003075.7   > chr4_TAIR10.fna

module load  BEDTools/2.31.0-GCC-12.3.0
generate_windows_chr4.sh  8192 (in this case)

```bash
#!/usr/bin/env bash
# generate_windows_chr4.sh  <window_size_bp>
# Creates: windows_<SIZE>/NC_003075.7_<start>_<end>.fa  (one file per window)

set -euo pipefail

# 1) Configuring the paths
CHR4_FASTA="/mnt/gs21/scratch/dasilvaf/evo2_arabidopsis/GCF_000001735.4_TAIR10.1_genomic.fna"   # I did created this testing with just the Chr4
BEDTOOLS=$(command -v bedtools)


# 2) Arg parsing
[[ $# -ne 1 ]] && { echo "Usage: $0 <window_size_bp>"; exit 1; }
WIN=$1
OUTDIR="windows_${WIN}_full"
BEDFILE="${OUTDIR}/chr4_${WIN}.bed"

mkdir -p "$OUTDIR"

# 3) Building BED of contiguous windows

$BEDTOOLS makewindows -g "$CHR4_FASTA.fai" -w "$WIN" -s "$WIN" \
  | awk -v OFS="\t" '{print $1,$2,$3, $1"_"$2"_"$3}' > "$BEDFILE"

echo "Creating BED for ${WIN}-bp windows …"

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

This is the script to create the embeddings

also i am logging on h200 with salloc 
>salloc --gpus=h200:1 --cpus-per-gpu=16 --mem=64G --time=2:00:00

```python
#!/usr/bin/env python3
"""
embed_evo2_dir.py – create Evo2 embeddings for *all* FASTA windows in a folder
"""

import argparse
import pathlib
import sys
import time
import torch
from evo2 import Evo2
from tqdm import tqdm   # tiny progress bar; pip install tqdm if needed


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Embed every FASTA window in a directory with Evo2."
    )
    p.add_argument(
        "--indir",
        required=True,
        type=pathlib.Path,
        help="Directory containing *.fa / *.fasta windows.",
    )
    p.add_argument(
        "--outdir",
        default=pathlib.Path("embeddings_full"),
        type=pathlib.Path,
        help="Where .pt tensors will be written (created if missing).",
    )
    p.add_argument(
        "--layer",
        default="blocks.28.mlp.l3",
        help="Evo2 layer name for embeddings (paper notes blocks.27.mlp.l3).",
    )
    p.add_argument(
        "--model",
        default="evo2_7b",
        help="Which Evo2 checkpoint to load (evo2_7b, evo2_15b-fp16, …).",
    )
    p.add_argument(
        "--recursive",
        action="store_true",
        help="Recurse into sub-directories of --indir.",
    )
    return p.parse_args()


def get_fasta_paths(indir: pathlib.Path, recursive: bool) -> list[pathlib.Path]:
    pattern = "**/*.fa*" if recursive else "*.fa*"
    return sorted(indir.glob(pattern))


def load_sequence(path: pathlib.Path) -> str:
    # FASTA windows are one-liner after the header, so grab the 2nd line only
    return path.read_text().splitlines()[0].strip().upper()


def main() -> None:
    args = parse_args()

    # 1. Model
    t0 = time.time()
    evo2_model = Evo2(args.model)
    tok = evo2_model.tokenizer

    # 2. File list
    fasta_paths = get_fasta_paths(args.indir, args.recursive)
    if not fasta_paths:
        sys.exit(f"No FASTA files found in {args.indir}")

    args.outdir.mkdir(exist_ok=True, parents=True)

    # 3. Iterate
    for fa_path in tqdm(fasta_paths, desc="Embeddings", unit="file"):
        out_file = args.outdir / (fa_path.stem + ".pt")
        if out_file.exists():
            # Optional: skip to avoid recomputing
            tqdm.write(f"→ {out_file.name} already exists; skipping.")
            continue

        sequence = load_sequence(fa_path)
        input_ids = torch.tensor(tok.tokenize(sequence), dtype=torch.int)[None]
        if torch.cuda.is_available():
            input_ids = input_ids.cuda()

        with torch.inference_mode():
            _, embeddings = evo2_model(
                input_ids, return_embeddings=True, layer_names=[args.layer]
            )

        torch.save(embeddings[args.layer].squeeze(0).cpu(), out_file)
        tqdm.write(f"✓ saved {out_file.name}")

    print(
        f"\nDone – processed {len(fasta_paths)} files in {time.time() - t0:.1f}s, "
        f"wrote tensors to {args.outdir.resolve()}"
    )


if __name__ == "__main__":
    main()
```

and this is the slurm script (Actually this is not working. I am just logging into the node with salloc and running the command directly)
>singularity exec --nv --writable-tmpfs   --pwd /workspace   -B "$PWD/huggingface:/root/.cache/huggingface"   -B "$PWD/windows_8192_full:/workspace/windows_8192_full"   -B "$PWD/embeddings_8192_full:/workspace/embeddings_8192_full"   -B "$PWD/embed_evo2.py:/workspace/embed_evo2.py"   "$PWD/evo2_latest.sif"   python3 /workspace/embed_evo2.py         --indir  /workspace/windows_8192_full         --outdir /workspace/embeddings_8192_full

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