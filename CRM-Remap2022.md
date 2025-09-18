### Chromosomes standardizing
I was having some conflicts trying to use the data from TAIR10 and ReMap2022 database, because they were using different chromosome notations. Using the script to_std.awk, I converted both with a standardized format:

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
> It was necessary to standardize the .fai too with
```bash awk 'BEGIN{FS=OFS="\t";
  map["NC_003070.9"]="1"; map["NC_003071.7"]="2"; map["NC_003074.8"]="3";
  map["NC_003075.7"]="4"; map["NC_003076.8"]="5"; map["NC_000932.1"]="C";
  map["NC_037304.1"]="M";
  map["Chr1"]="1"; map["Chr2"]="2"; map["Chr3"]="3"; map["Chr4"]="4";
  map["Chr5"]="5"; map["ChrC"]="C"; map["ChrM"]="M";
}
{ if($1 in map) $1=map[$1]; print }' GCF_000001735.4_TAIR10.1_genomic.fna.fai > genome_std.fai
```

Usage:

```bash
# standardizing ReMap CRM
awk -f to_std.awk /mnt/gs21/scratch/dasilvaf/evo2/nick/create_dataset/ReMap/remap2022_crm_macs2_TAIR10_v1_0.bed.gz > crm_std.bed

# standardizing windows (the same outputed by the generate_windows.sh script)
awk -f to_std.awk /mnt/gs21/scratch/dasilvaf/evo2/nick/create_windows/windows_test_149952_full/tair10_149952.bed > windows149k_std.bed

```
___ 
### The ReMap coverage

Now, there is a problem that the ReMap2022 database covers a significant part of the genome. We need to filter for the most consensual Cis-Regulatory Modules, and this is how it was done:

```bash
#In case, HPCC does have the BEDTools/2.31.0-GCC-12.3.0 module, so it was load already
sort -k1,1 -k2,2n ../crm_std.bed > crm_std_sorted.bed

bedtools genomecov -i crm_std_sorted.bed -g ../genome_std.fai -bga > crm_cov.bedgraph
```

<p> I am researching the whole morning and I understood the organization of the database in this way <p>
<p> •⁠  ⁠All peaks (from the experiments, after quality control), 4.8 million TF and 4.5 million histone <p>
<p> •⁠  ⁠⁠Non redundant peaks (in the paper they say "All peak lengths for a TR were trimmed to the median size […] Then, we used BedTools to intersect overlapping truncated peaks […] non-redundant peaks are computed by averaging start, end and summits coordinates of all peaks in a cluster[…]”, 3.2 million TF and 1.3 million histone) <p>
<p> •⁠  ⁠⁠CRMs (takes the non redundant peaks and apply a function of density, so the CRM is the densest part, 233 thousand without differentiate between TF or histone). <p>

<p> Eu encontrei uma definição do autor sobre as colunas do BEDfile de um trabalho similar (em https://www.sciencedirect.com/science/article/pii/S2666979X23002252?utm_source=chatgpt.com) , e este BED segue a exata mesma estrutura. A definição é a seguinte: <p>

> Data S1. RNAPII consensus in BED format, related to STAR Methods. This is a BED 9 format, a commonly used tab-delimited file format in genomics and bioinformatics. It is primarily used to represent genomic interval data, such as gene annotations, DNA binding sites, and other genomic features. The format comprises nine mandatory columns, each providing specific information about the genomic region being described. Col 1 Chromosome: The name of the chromosome where the RNAPII consensus is located. Col 2 Start: The starting position of the RNAPII consensus, using a 0-based coordinate system (i.e., the first position is labeled as 0). Col 3 End: The ending position of the RNAPII consensus. Col 4 Name: The nomenclature corresponds to the regulatory genome annotation linked to the respective RNAPII consensus (e.g., Enhancer-like), followed by the corresponding biotype (e.g., Breast). Several genomic annotations may be linked to a single RNAPII consensus (combined using "/"). A biotype can be succeeded by "?" or "??", signifying situations where the biotype association from the Figure 3B clusters and GO enrichment remains uncertain (due to manual curation). Col 5 Score: A numerical value representing the number of aggregated RNAPII peaks. Col 6 Strand: Not stranded ".". Col 7 Thick Start: The starting position of the feature’s "thick" region, used to display the highest point that aggregate the RNAPII consensus. Col 8 Thick End: The ending position of the feature’s "thick" region. Col 9 Item RGB: A comma-separated triplet of red, green, and blue color values (0–255)


```bash
dasilvaf@dev-amd24-h200:/mnt/gs21/scratch/dasilvaf/evo2/nick/create_dataset/standard_tested$ # total de bp do genoma (seu genome_std.fai padronizado 1..5,C,M)
TOT=$(awk '{s+=$2} END{print s}' ../genome_std.fai)

printf "k\tcov_frac\tN_CRM\tbp_cobertos\twidth_median\n"
for k in 5 10 15 20 25 30 40 50; do
  awk -v k=$k '$5>=k' remap2022_crm_sorted.bed \
  | awk -v TOT=$TOT -v k=$k '
      {n++; bp+=($3-$2); w[NR]=($3-$2)}
      END{
        # mediana de larguras (para referência)
        asort(w); m=(NR%2? w[(NR+1)/2] : (w[int(NR/2)]+w[int(NR/2)+1])/2)
        printf("%d\t%.4f\t%d\t%d\t%.0f\n", k, bp/TOT, n, bp, m)
      }'
done | column -t
k	cov_frac	N_CRM	bp_cobertos	width_median
5   0.5760  160461  68926506  406
10  0.4175  104529  49959400  459
15  0.3320  78150   39731566  491
20  0.2776  62494   33216161  515
25  0.2389  51875   28593584  534
30  0.2091  44016   25021890  551
40  0.1657  33231   19834857  579
50  0.1361  26374   16285058  599
```





