# carregar o modulo 
module load BEDTools/2.31.0-GCC-12.3.0


# 1. gerar janelas de 149 952 bp
```bash
bedtools makewindows \
    -g ../evo2_arabidopsis/GCF_000001735.4_TAIR10.1_genomic.fna.fai \
    -w 149952 \
    > windows149k.bed
```
Aqui estamos alternado o nome dos cromossomos para bater com o padrao do GFF do TAIR10
```bash
awk 'BEGIN{
        FS = OFS = "\t";                     # TAB como separador
        # ── mapa NCBI → TAIR10 ──────────────────────────
        map["NC_003070.9"] = "Chr1";         # cromossomos 1–5
        map["NC_003071.7"] = "Chr2";
        map["NC_003074.8"] = "Chr3";
        map["NC_003075.7"] = "Chr4";
        map["NC_003076.8"] = "Chr5";
        map["NC_000932.1"] = "ChrC";         # cloroplasto
        map["NC_037304.1"] = "ChrM";         # mitocôndria
     }
     {
        if ($1 in map) $1 = map[$1];         # converte se estiver no mapa
        print                                # devolve a linha TAB-delimitada
     }'  windows149k.bed  >  windows149k_chr.bed
```