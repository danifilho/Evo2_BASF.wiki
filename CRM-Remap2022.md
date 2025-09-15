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

Usage:

```bash
# standardizing ReMap CRM
awk -f to_std.awk /mnt/gs21/scratch/dasilvaf/evo2/nick/create_dataset/ReMap/remap2022_crm_macs2_TAIR10_v1_0.bed.gz > crm_std.bed

# standardizing windows (the same outputed by the generate_windows.sh script)
awk -f to_std.awk /mnt/gs21/scratch/dasilvaf/evo2/nick/create_windows/windows_test_149952_full/tair10_149952.bed > windows149k_std.bed

```

Now, there is a problem that the ReMap2022 database covers a significant part of the genome. We need to filter for the most consensual Cis-Regulatory Modules, and this is how it was done:

```bash
#In case, HPCC does have the BEDTools/2.31.0-GCC-12.3.0 module, so it was load already
sort -k1,1 -k2,2n ../crm_std.bed > crm_std_sorted.bed

bedtools genomecov -i crm_std_sorted.bed -g ../genome_std.fai -bga > crm_cov.bedgraph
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

<p> I am researching the whole morning and I understood the organization of the database in this way <p>
<p> •⁠  ⁠All peaks (from the experiments, after quality control), 4.8 million TF and 4.5 million histone <p>
<p> •⁠  ⁠⁠Non redundant peaks (in the paper they say "All peak lengths for a TR were trimmed to the median size […] Then, we used BedTools to intersect overlapping truncated peaks […] non-redundant peaks are computed by averaging start, end and summits coordinates of all peaks in a cluster[…]”, 3.2 million TF and 1.3 million histone) <p>
<p> •⁠  ⁠⁠CRMs (takes the non redundant peaks and apply a function of density, so the CRM is the densest part, 233 thousand without differentiate between TF or histone). <p>



