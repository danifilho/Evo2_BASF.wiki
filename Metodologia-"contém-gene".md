### Carregando o modulo 
```bash
module load BEDTools/2.31.0-GCC-12.3.0
```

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

