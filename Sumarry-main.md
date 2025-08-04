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

<a name="Embeddings_extraction_with_evo2"></a>
# 2 Embeddings extractions with evo2

## 2.1 Hugging face and singularity image for evo2
<p>For this step, a hugging face cache was necessary. This was the only way I was able to run Evo2, maybe we can find an optimal way but i just needed to configure at once<p>

### 2.1.1 Evo2 singularity image
```bash
# Clonning evo2 repo
git clone --recurse-submodules https://github.com/ArcInstitute/evo2.git && cd evo2/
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

#I needed to install transformer engine with pip



# Running the test script inside the container
singularity exec --nv \
  -B "$PWD":/app \
  -B huggingface_cache:/root/.cache/huggingface \
  ./evo2.sif \
  python3 evo2/test/test_evo2.py --model_name evo2_7b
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

#and the result was 

NC_003070.9_0_149952.pt → shape = (149952, 4096)  (L = 149952, d = 4096)

``` 

The following script is the responsible for the embeddings extraction
```python
#!/usr/bin/env python3
"""
embed_evo2.py – create Evo2 embeddings for *all* FASTA windows in a folder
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

<a name="Creating_the_y.npy"></a>
# 3. Creating the Y.npy with the labels from ReMap2022

- For each window (each .pt shard), we wabt a vector of lenght 149952 (one position per bp that contains 
    - 1 for nucleotides that overlap CRM peaks from ReMap2022 
    - 0 for the rest

> I noticed that i didn't standardized the name of the chromosomes for all the files that i was dealing and it was generating some erros, so i added this normalization step, with the script to_std.awk: 

```bash 
BEGIN{FS=OFS="\t";
  map["NC_003070.9"]="1"; map["NC_003071.7"]="2"; map["NC_003074.8"]="3";
  map["NC_003075.7"]="4"; map["NC_003076.8"]="5"; map["NC_000932.1"]="C";
  map["NC_037304.1"]="M";
  map["Chr1"]="1"; map["Chr2"]="2"; map["Chr3"]="3"; map["Chr4"]="4";
  map["Chr5"]="5"; map["ChrC"]="C"; map["ChrM"]="M";
}
{ if($1 in map) $1=map[$1]; print } 

Usage: 
awk -f to_std.awk tair10_149952.bed > windows149k_std.bed

# in the same way, standardized CRM remap database
gzip -dc remap2022_crm_macs2_TAIR10_v1_0.bed.gz |
    awk -f to_std.awk > crm_std.bed

``` 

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
