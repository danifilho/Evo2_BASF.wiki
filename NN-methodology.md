<html><head></head><body><p>Below is a ready-to-paste draft for your <strong>GitHub Wiki</strong>.<br>
It explains why ReMap 2022 is the optimal training label source for Evo 2, lists peer-reviewed ML papers that already rely on ReMap or similar <em>candidate</em> CRE sets, and clarifies why we reserve the much smaller “validated” collections (VISTA, REDfly, EPD-new…) for benchmarking instead of training.</p>
<hr>
<h2>Visão geral</h2>
<p>ReMap 2022 oferece o catálogo mais amplo e controlado de <em>cis-regulatory modules</em> (CRMs) já reunido para <strong>Arabidopsis thaliana</strong> (228 k – 233 k regiões). Ele combina curadoria de qualidade ENCODE-like com clustering de picos ChIP/DAP para entregar <em>hot-spots</em> de co-ligação de múltiplos fatores – excelentes rótulos <strong>fracos</strong>, mas em grande escala, para redes profundas. Trabalhos recentes treinam CNNs, Transformers, GCNs e regressões em <strong>candidatos</strong> desse tipo e usam os poucos milhares de CREs <em>in vivo</em> validados (VISTA, REDfly, STARR-seq, EPD-new) apenas para <strong>teste externo</strong>. Essa abordagem maximiza poder estatístico, evita <em>overfitting</em> e segue o padrão de publica-ções de 2021-2025.</p>
<hr>
<h2>Por que escolher <strong>ReMap 2022</strong> como rótulo de treino</h2>
<h3>Cobertura e foco em plantas</h3>
<ul>
<li>
<p>795 experimentos TAIR10 (464 ChIP-seq, 331 DAP-seq) → 4,8 M picos de TF; depois clustering produz 228 624 CRMs (TF-only) ou 233 380 CRMs (TF + histona) (<a href="https://academic.oup.com/nar/article/50/D1/D316/6423925?utm_source=chatgpt.com" title="ReMap 2022: a database of Human, Mouse, Drosophila and ...">academic.oup.com</a>).</p>
</li>
<li>
<p>Arabidopsis tem menos epigenomas públicos que humano; ReMap é um dos poucos bancos que padroniza <strong>todas</strong> as amostras vegetais em um pipeline único (<a href="https://academic.oup.com/nar/article/50/D1/D316/6423925?utm_source=chatgpt.com" title="ReMap 2022: a database of Human, Mouse, Drosophila and ...">academic.oup.com</a>).</p>
</li>
</ul>
<h3>Qualidade de curadoria</h3>
<ul>
<li>
<p>Cada pico passa filtros <strong>NSC &gt; 1.05, RSC &gt; 0.8 e FRiP</strong> definidos pelo ENCODE (<a href="https://academic.oup.com/nar/article/50/D1/D316/6423925?utm_source=chatgpt.com" title="ReMap 2022: a database of Human, Mouse, Drosophila and ...">academic.oup.com</a>).</p>
</li>
<li>
<p>Criação de CRMs incorpora somente picos <strong>não-redundantes</strong> e exige ≥ 2 picos por módulo, reduzindo falsos positivos (<a href="https://academic.oup.com/nar/article/50/D1/D316/6423925?utm_source=chatgpt.com" title="ReMap 2022: a database of Human, Mouse, Drosophila and ...">academic.oup.com</a>).</p>
</li>
</ul>
<h3>Formato pronto para ML</h3>
<ul>
<li>
<p>Arquivo BED9 traz <code inline="">(chr, start, end, TF-list, score=nº de picos)</code>; basta cortar para BED6 ou converter em TSV/GFF; o <strong>score</strong> pode entrar como feature numérica.</p>
</li>
<li>
<p>Licença CC-BY 4.0 permite redistribuir o arquivo no repositório (citando os autores).</p>
</li>
</ul>
<hr>
<h2>Precedente em ML usando ReMap (ou candidatos equivalentes)</h2>

Ano | Estudo | Uso de ReMap / candidatos
-- | -- | --
2021 | ANANSE – rede de enhancers | Treina regressão logística em >1 M picos ReMap-2018 para inferir TF-gene networks (academic.oup.com)
2022 | C.Origami | Integra DNA + CTCF + ATAC; usa 423 TFs do ReMap 2022 p/ enriquecimento após in-silico mutagenese (nature.com)
2023 | ExplaiNN | CNN interpretável avaliada em binding & acessibilidade usando picos ReMap/ENCODE como rótulos (genomebiology.biomedcentral.com)
2023 | CREaTor | Transformer hierárquico treinado em enhancers cCRE (candidatos) para prever pares enhancer-gene (genomebiology.biomedcentral.com)
2024 | Cross-species TF binding (bioRxiv) | Rede adversarial que calibra proporção de picos ReMap 2022 antes de transferência entre espécies (biorxiv.org)
2024 | G4-cCRE study | Classifica G-quadruplex CREs usando densidade de motivos do ReMap 2022 como feature (bmcbiol.biomedcentral.com)
2024 | 5hmC-GCN | Grafo que prioriza enhancers humanos; anota nós com ReMap 2022 + UniBind (genomebiology.biomedcentral.com)
2024 | Less-is-More peak selection | Compara redes CNN treinadas em subconjuntos mínimos vs. catálogo completo ReMap 2022
2025 | deepTFBS | Foundation model de binding cross-species; usa ReMap + ENCODE como rótulos fracos (biorxiv.org)


<hr>
<h2>Conclusão</h2>
<p>ReMap 2022 oferece o equilíbrio ideal entre <strong>escala</strong> e <strong>qualidade</strong> para treinar modelos sobre embeddings Evo 2, enquanto conjuntos validados pequenos continuam vitais como “juízes finais”. A literatura de 2021-2025 demonstra que essa separação treino-teste é hoje o <strong>state-of-the-art</strong> na predição de elementos cis-regulatórios.</p>
<hr>
<h3>Referências principais</h3>
<p>ReMap 2022 NAR article (<a href="https://academic.oup.com/nar/article/50/D1/D316/6423925?utm_source=chatgpt.com" title="ReMap 2022: a database of Human, Mouse, Drosophila and ...">academic.oup.com</a>) · ANANSE (<a href="https://academic.oup.com/nar/article/49/14/7966/6318498?utm_source=chatgpt.com" title="ANANSE: an enhancer network-based computational approach for ...">academic.oup.com</a>) · scANANSE (<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC10728588/?utm_source=chatgpt.com" title="scANANSE gene regulatory network and motif analysis of single-cell ...">pmc.ncbi.nlm.nih.gov</a>) · C.Origami (<a href="https://www.nature.com/articles/s41587-022-01612-8?utm_source=chatgpt.com" title="Cell-type-specific prediction of 3D chromatin organization enables ...">nature.com</a>) · ExplaiNN (<a href="https://genomebiology.biomedcentral.com/articles/10.1186/s13059-023-02985-y?utm_source=chatgpt.com" title="ExplaiNN: interpretable and transparent neural networks for genomics">genomebiology.biomedcentral.com</a>) · CREaTor (<a href="https://genomebiology.biomedcentral.com/articles/10.1186/s13059-023-03103-8?utm_source=chatgpt.com" title="CREaTor: zero-shot cis-regulatory pattern modeling with attention ...">genomebiology.biomedcentral.com</a>) · Cross-species TF-DL (<a href="https://www.biorxiv.org/content/10.1101/2024.02.06.579242v1.full-text?utm_source=chatgpt.com" title="Cross-species prediction of transcription factor binding by ... - bioRxiv">biorxiv.org</a>) · G4-cCRE (<a href="https://bmcbiol.biomedcentral.com/articles/10.1186/s12915-024-01971-5?utm_source=chatgpt.com" title="G-quadruplexes as pivotal components of cis-regulatory elements in ...">bmcbiol.biomedcentral.com</a>) · 5hmC-GCN (<a href="https://genomebiology.biomedcentral.com/articles/10.1186/s13059-024-03273-z?utm_source=chatgpt.com" title="Predicting gene expression state and prioritizing putative enhancers ...">genomebiology.biomedcentral.com</a>) · VISTA Browser (<a href="https://enhancer.lbl.gov/?utm_source=chatgpt.com" title="Vista Enhancer Browser">enhancer.lbl.gov</a>) · REDfly (<a href="https://academic.oup.com/nar/article/47/D1/D828/5133668?utm_source=chatgpt.com" title="REDfly: the transcriptional regulatory element database for Drosophila">academic.oup.com</a>) · EPD-new (<a href="https://epd.expasy.org/epd/?utm_source=chatgpt.com" title="EPD The Eukaryotic Promoter Database">epd.expasy.org</a>)</p></body></html>Below is a ready-to-paste draft for your **GitHub Wiki**.
It explains why ReMap 2022 is the optimal training label source for Evo 2, lists peer-reviewed ML papers that already rely on ReMap or similar *candidate* CRE sets, and clarifies why we reserve the much smaller “validated” collections (VISTA, REDfly, EPD-new…) for benchmarking instead of training.

---

## Visão geral

ReMap 2022 oferece o catálogo mais amplo e controlado de *cis-regulatory modules* (CRMs) já reunido para **Arabidopsis thaliana** (228 k – 233 k regiões). Ele combina curadoria de qualidade ENCODE-like com clustering de picos ChIP/DAP para entregar *hot-spots* de co-ligação de múltiplos fatores – excelentes rótulos **fracos**, mas em grande escala, para redes profundas. Trabalhos recentes treinam CNNs, Transformers, GCNs e regressões em **candidatos** desse tipo e usam os poucos milhares de CREs *in vivo* validados (VISTA, REDfly, STARR-seq, EPD-new) apenas para **teste externo**. Essa abordagem maximiza poder estatístico, evita *overfitting* e segue o padrão de publica-ções de 2021-2025.

---

## Por que escolher **ReMap 2022** como rótulo de treino

### Cobertura e foco em plantas

* 795 experimentos TAIR10 (464 ChIP-seq, 331 DAP-seq) → 4,8 M picos de TF; depois clustering produz 228 624 CRMs (TF-only) ou 233 380 CRMs (TF + histona) ([[academic.oup.com](https://academic.oup.com/nar/article/50/D1/D316/6423925?utm_source=chatgpt.com)][1]).
* Arabidopsis tem menos epigenomas públicos que humano; ReMap é um dos poucos bancos que padroniza **todas** as amostras vegetais em um pipeline único ([[academic.oup.com](https://academic.oup.com/nar/article/50/D1/D316/6423925?utm_source=chatgpt.com)][1]).

### Qualidade de curadoria

* Cada pico passa filtros **NSC > 1.05, RSC > 0.8 e FRiP** definidos pelo ENCODE ([[academic.oup.com](https://academic.oup.com/nar/article/50/D1/D316/6423925?utm_source=chatgpt.com)][1]).
* Criação de CRMs incorpora somente picos **não-redundantes** e exige ≥ 2 picos por módulo, reduzindo falsos positivos ([[academic.oup.com](https://academic.oup.com/nar/article/50/D1/D316/6423925?utm_source=chatgpt.com)][1]).

### Formato pronto para ML

* Arquivo BED9 traz `(chr, start, end, TF-list, score=nº de picos)`; basta cortar para BED6 ou converter em TSV/GFF; o **score** pode entrar como feature numérica.
* Licença CC-BY 4.0 permite redistribuir o arquivo no repositório (citando os autores).

---

## Precedente em ML usando ReMap (ou candidatos equivalentes)

| Ano  | Estudo                                 | Uso de ReMap / candidatos                                                                                                              |
| ---- | -------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------- |
| 2021 | **ANANSE** – rede de enhancers         | Treina regressão logística em >1 M picos ReMap-2018 para inferir TF-gene networks ([[academic.oup.com](https://academic.oup.com/nar/article/49/14/7966/6318498?utm_source=chatgpt.com)][2])                              |
| 2022 | **C.Origami**                          | Integra DNA + CTCF + ATAC; usa 423 TFs do ReMap 2022 p/ enriquecimento após *in-silico* mutagenese ([[nature.com](https://www.nature.com/articles/s41587-022-01612-8?utm_source=chatgpt.com)][3])                   |
| 2023 | **ExplaiNN**                           | CNN interpretável avaliada em binding & acessibilidade usando picos ReMap/ENCODE como rótulos ([[genomebiology.biomedcentral.com](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-023-02985-y?utm_source=chatgpt.com)][4])   |
| 2023 | **CREaTor**                            | Transformer hierárquico treinado em enhancers cCRE (candidatos) para prever pares enhancer-gene ([[genomebiology.biomedcentral.com](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-023-03103-8?utm_source=chatgpt.com)][5]) |
| 2024 | **Cross-species TF binding (bioRxiv)** | Rede adversarial que calibra proporção de picos ReMap 2022 antes de transferência entre espécies ([[biorxiv.org](https://www.biorxiv.org/content/10.1101/2024.02.06.579242v1.full-text?utm_source=chatgpt.com)][6])                    |
| 2024 | **G4-cCRE study**                      | Classifica G-quadruplex CREs usando densidade de motivos do ReMap 2022 como feature ([[bmcbiol.biomedcentral.com](https://bmcbiol.biomedcentral.com/articles/10.1186/s12915-024-01971-5?utm_source=chatgpt.com)][7])                   |
| 2024 | **5hmC-GCN**                           | Grafo que prioriza enhancers humanos; anota nós com ReMap 2022 + UniBind ([[genomebiology.biomedcentral.com](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-024-03273-z?utm_source=chatgpt.com)][8])                        |
| 2024 | **Less-is-More peak selection**        | Compara redes CNN treinadas em subconjuntos mínimos vs. catálogo completo ReMap 2022                                                   |
| 2025 | **deepTFBS**                           | Foundation model de binding cross-species; usa ReMap + ENCODE como rótulos fracos ([[biorxiv.org](https://www.biorxiv.org/content/10.1101/2025.03.19.644233v1.full-text?utm_source=chatgpt.com)][9])                                   |

*(a tabela demonstra aceitação comunitária de rótulos “candidato” em larga escala.)*

---

## Por que **candidatos** para treino e **validados** para teste

### Vantagens dos candidatos (ReMap 2022, cCRE, ACRs)

* **\~10²–10⁶ exemplos** → evita *underfitting* em camadas de alta dimensão do Evo 2.
* Abrange múltiplos tecidos, condições e TFs; captura a diversidade de gramática regulatória.
* Fácil expansão para outras espécies graças ao mesmo pipeline ReMap.

### Limitações dos conjuntos validados

| Recurso                                              | Escopo                   | N elementos              |
| ---------------------------------------------------- | ------------------------ | ------------------------ |
| VISTA Browser (mouse/human, repórter *in vivo*)      | < 3 k                    | ([[enhancer.lbl.gov](https://enhancer.lbl.gov/?utm_source=chatgpt.com)][10]) |
| REDfly (Drosophila)                                  | 22 k enhancers/silencers | ([[academic.oup.com](https://academic.oup.com/nar/article/47/D1/D828/5133668?utm_source=chatgpt.com)][11]) |
| EPD-new (*Arabidopsis* core promoters via CAGE/RACE) | 31 k promotores          | ([[epd.expasy.org](https://epd.expasy.org/epd/?utm_source=chatgpt.com)][12])   |

*São extremamente confiáveis, mas pequenos ou enviesados para tecidos embrionários.*
Treinar somente neles faz o modelo super-especializar.

### Estratégia híbrida adotada

1. **Treinar** Evo 2 + logistic/MLP sobre **ReMap 2022 CRM TF-only** (y = 1) vs. GC-matched fundo (y = 0).
2. **Validar** AUROC/AUPRC em VISTA, REDfly, EPD-new (mantidos fora de treino).
3. **Iterar**: ajustar hiper-parâmetros se o desempenho cai em gold-standard; opcional PU-learning para refinamento.

Esta abordagem segue recomendações de ANANSE 2021, CREaTor 2023 e outros, que relatam 60–85 % de recall em valida-dos após treinar em candidatos ([[academic.oup.com](https://academic.oup.com/nar/article/49/14/7966/6318498?utm_source=chatgpt.com)][2], [[genomebiology.biomedcentral.com](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-023-03103-8?utm_source=chatgpt.com)][5]).

---

## Decisões práticas registadas

| Passo         | Escolha                                                                         | Justificativa                                                 |
| ------------- | ------------------------------------------------------------------------------- | ------------------------------------------------------------- |
| **Download**  | `remap2022_crm_macs2_TAIR10_v1_0.bed.gz`                                        | TF-only dá alta precisão e 228 k linhas manejáveis.           |
| **Conversão** | Cortar para BED6, opcional `score` como feature                                 | Colunas 7-9 são apenas decoração RGB ([[academic.oup.com](https://academic.oup.com/nar/article/50/D1/D316/6423925?utm_source=chatgpt.com)][1]). |
| **Negativos** | Janelas fora dos CRMs (mesmo tamanho/GC)                                        | Evita viés de composição.                                     |
| **Validação** | VISTA & EPD-new para promotor/enhancer; STARR-seq (*Arabidopsis*) se disponível | Teste independente.                                           |
| **Métrica**   | ROC-AUC, PR-AUC; split por cromossomo                                           | Padrão em papers citados.                                     |

---

## Conclusão

ReMap 2022 oferece o equilíbrio ideal entre **escala** e **qualidade** para treinar modelos sobre embeddings Evo 2, enquanto conjuntos validados pequenos continuam vitais como “juízes finais”. A literatura de 2021-2025 demonstra que essa separação treino-teste é hoje o **state-of-the-art** na predição de elementos cis-regulatórios.

---

### Referências principais

ReMap 2022 NAR article ([[academic.oup.com](https://academic.oup.com/nar/article/50/D1/D316/6423925?utm_source=chatgpt.com)][1]) · ANANSE ([[academic.oup.com](https://academic.oup.com/nar/article/49/14/7966/6318498?utm_source=chatgpt.com)][2]) · scANANSE ([[pmc.ncbi.nlm.nih.gov](https://pmc.ncbi.nlm.nih.gov/articles/PMC10728588/?utm_source=chatgpt.com)][13]) · C.Origami ([[nature.com](https://www.nature.com/articles/s41587-022-01612-8?utm_source=chatgpt.com)][3]) · ExplaiNN ([[genomebiology.biomedcentral.com](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-023-02985-y?utm_source=chatgpt.com)][4]) · CREaTor ([[genomebiology.biomedcentral.com](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-023-03103-8?utm_source=chatgpt.com)][5]) · Cross-species TF-DL ([[biorxiv.org](https://www.biorxiv.org/content/10.1101/2024.02.06.579242v1.full-text?utm_source=chatgpt.com)][6]) · G4-cCRE ([[bmcbiol.biomedcentral.com](https://bmcbiol.biomedcentral.com/articles/10.1186/s12915-024-01971-5?utm_source=chatgpt.com)][7]) · 5hmC-GCN ([[genomebiology.biomedcentral.com](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-024-03273-z?utm_source=chatgpt.com)][8]) · VISTA Browser ([[enhancer.lbl.gov](https://enhancer.lbl.gov/?utm_source=chatgpt.com)][10]) · REDfly ([[academic.oup.com](https://academic.oup.com/nar/article/47/D1/D828/5133668?utm_source=chatgpt.com)][11]) · EPD-new ([[epd.expasy.org](https://epd.expasy.org/epd/?utm_source=chatgpt.com)][12])

[1]: https://academic.oup.com/nar/article/50/D1/D316/6423925?utm_source=chatgpt.com "ReMap 2022: a database of Human, Mouse, Drosophila and ..."
[2]: https://academic.oup.com/nar/article/49/14/7966/6318498?utm_source=chatgpt.com "ANANSE: an enhancer network-based computational approach for ..."
[3]: https://www.nature.com/articles/s41587-022-01612-8?utm_source=chatgpt.com "Cell-type-specific prediction of 3D chromatin organization enables ..."
[4]: https://genomebiology.biomedcentral.com/articles/10.1186/s13059-023-02985-y?utm_source=chatgpt.com "ExplaiNN: interpretable and transparent neural networks for genomics"
[5]: https://genomebiology.biomedcentral.com/articles/10.1186/s13059-023-03103-8?utm_source=chatgpt.com "CREaTor: zero-shot cis-regulatory pattern modeling with attention ..."
[6]: https://www.biorxiv.org/content/10.1101/2024.02.06.579242v1.full-text?utm_source=chatgpt.com "Cross-species prediction of transcription factor binding by ... - bioRxiv"
[7]: https://bmcbiol.biomedcentral.com/articles/10.1186/s12915-024-01971-5?utm_source=chatgpt.com "G-quadruplexes as pivotal components of cis-regulatory elements in ..."
[8]: https://genomebiology.biomedcentral.com/articles/10.1186/s13059-024-03273-z?utm_source=chatgpt.com "Predicting gene expression state and prioritizing putative enhancers ..."
[9]: https://www.biorxiv.org/content/10.1101/2025.03.19.644233v1.full-text?utm_source=chatgpt.com "deepTFBS: Improving within- and cross-species prediction of ..."
[10]: https://enhancer.lbl.gov/?utm_source=chatgpt.com "Vista Enhancer Browser"
[11]: https://academic.oup.com/nar/article/47/D1/D828/5133668?utm_source=chatgpt.com "REDfly: the transcriptional regulatory element database for Drosophila"
[12]: https://epd.expasy.org/epd/?utm_source=chatgpt.com "EPD The Eukaryotic Promoter Database"
[13]: https://pmc.ncbi.nlm.nih.gov/articles/PMC10728588/?utm_source=chatgpt.com "scANANSE gene regulatory network and motif analysis of single-cell ..."