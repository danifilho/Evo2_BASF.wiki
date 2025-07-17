### to_std.awk
<p> o arquivo to_std.awk é simplesmente pensado em padronização, por conta da diversidade de anotações para o nome dos cromossomos (alguns Chr1, outros 1 outros NC...). <p>

```bash
BEGIN{FS=OFS="\t";
  map["NC_003070.9"]="1"; map["NC_003071.7"]="2"; map["NC_003074.8"]="3";
  map["NC_003075.7"]="4"; map["NC_003076.8"]="5"; map["NC_000932.1"]="C";
  map["NC_037304.1"]="M";  # organelos
  map["Chr1"]="1"; map["Chr2"]="2"; map["Chr3"]="3"; map["Chr4"]="4";
  map["Chr5"]="5"; map["ChrC"]="C"; map["ChrM"]="M";
}
{if($1 in map) $1=map[$1]; print}
``` 

<p> uso genérico:<p>

```bash
awk -f to_std.awk INFILE > OUT_STD.bed
```

### Carregando o modulo 
```bash
module load BEDTools/2.31.0-GCC-12.3.0
```

<p> criamos o arquivo com a janela de quase 150kbp<p>
```bash

# 3.1  149 952 bp (≈150 kb)
bedtools makewindows -g TAIR10.fna.fai -w 149952 \
  | awk -f to_std.awk > windows149k_std.bed      # 1…5 C M

# 3.2  128 bp
bedtools makewindows -g TAIR10.fna.fai -w 128 \
  | awk -f to_std.awk > tmp128.bed
awk 'BEGIN{FS=OFS="\t"}{print $0,"win128_"NR}' tmp128.bed > windows128_std.bed
rm tmp128.bed
```
<p> agora criaremos o arquivo com apenas genes
```bash
grep -P '\tgene\t' TAIR10.gff3 \
  | awk -f to_std.awk > genes_only_std.gff3
```

<p> Criaremos um arquivo bed dizendo quais dessas janelas de quase 150kbp possuem genes<p>
```bash
bedtools intersect -u \
  -a windows149k_std.bed \
  -b genes_only_std.gff3 \
  > gene_win.bed
``` 
<p> Agora, entre essas janelas curtas de 128bp, queremos verificar quantas delas contém genes <p>
```bash
bedtools intersect -u \
  -a windows128_std.bed \
  -b gene_win.bed \
  > hits_gene_embed.bed
```
<p>Esse arquivo final hits_gene_embed.bed 
1.	Motivação
Se uma janela de 150 kb contém pelo menos um gene, há grande chance de haver algum elemento regulatório ativo (CRE) dentro dela.
Resultado: rótulo positivo = “janela 128 bp está dentro de uma janela 150 kb que contém gene”.

2.	Construção das janelas grandes (150 kb)
```bash
bedtools makewindows -g ../evo2_arabidopsis/GCF_000001735.4_TAIR10.1_genomic.fna.fai -w 149952 > windows149k.bed
```
> 149 952 bp equivale a 1 171 tokens de 128 bp no Evo2.

3.	Padronização de cromossomos
	-	Da mesma forma, criei um awk que converteu IDs NCBI → TAIR10 (Chr1…Chr5 ChrC ChrM).
	-	Arquivo resultante: windows149k_chr.bed.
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

4.	Seleção de janelas que contêm genes
```bash
grep -P '\tgene\t' TAIR10_GFF3_genes.gff > genes_only.gff3
bedtools intersect -u -a windows149k_chr.bed -b genes_only.gff3 > gene_win.bed
```
	-	gene_win.bed = subconjunto de janelas 150 kb com ≥1 gene

5.	Janelas pequenas de 128 bp
	-	Geramos de novo o BED de 128 bp:
```bash
bedtools makewindows -g TAIR10.fna.fai -w 128 > windows128.bed
```
-	Mesma conversão de cromossomos + coluna-ID → windows128_chr.bed.

6.	Propagação do rótulo
```bash
bedtools intersect -u \
    -a windows128_chr.bed \
    -b gene_win.bed \
    > hits128_gene.bed
```

-	hits128_gene.bed contém só as linhas 128 bp que caem em janelas 150 kb com gene.
-	IDs positivos ≈ 90 % das janelas (genoma de Arabidopsis é gene-denso).

7.	Checagens
	-	Conferimos contigs no .fai: 5 nucleares + cloroplasto (NC_000932.1) + mitocôndria (NC_037304.1).
	-	Verificamos que todos os BEDs usam Chr1…Chr5 ChrC ChrM.
	-	cut -f4 hits128_gene.bed | sort | uniq -d → nenhum ID duplicado.

> Eu tive problemas para gerar o y_genes.npy por conta do arquivo windows.bed, que está com os cromossomos identificados por 1, 2, 3, 4, 5, C e M, ao invés da anotação que estou usando. Agora, cirei outro arquivo hits_gene_embed.bed com a anotação correta com

```bash
# usa o BED de embeddings (windows.bed) vs. janelas-gene
bedtools intersect -u \
    -a windows.bed \
    -b gene_win.bed \
    > hits_gene_embed.bed
```

