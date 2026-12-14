# Análise estrutura por estrutura — glicosilação no groove MHC

Notas de trabalho, uma seção por estrutura glicosilada (cadeia A confirmada), conforme formos revisando. Referência cruzada com `glyco_frequency_by_gene_representative.csv`, `glyco_trees.csv`, `glyco_mapped_to_representatives.csv` e `glyco_groove_pre_cleaning.csv` (todos nesta pasta).

---

## 7QPD — HLA-A

**Estrutura:** *Structure of the human MHC I peptide-loading complex editing module* (RCSB, depositado 2022-01-03). Cadeia A = HLA-A (`P04439`, *Homo sapiens*, HLA Class Ia clássico, chain original do depósito = `M`).

**Binder:** `TAPBP` (tapasina) — confirmado em `step9_annotations.csv`/`binders_annotations_filtered.csv`. Faz sentido total com o título do depósito: tapasina é a peça central do "módulo de edição" do complexo de carga peptídica (peptide-loading complex, PLC), a chaperona que confere qualidade/otimiza o peptídeo carregado no HLA antes da apresentação. `ligand=no` — não tem peptídeo/lipídeo modelado além do binder.

**Sistema de expressão:** `NATIVE (Homo sapiens)` — ou seja, **não é proteína recombinante**, foi purificada/isolada diretamente de fonte humana nativa (mesmo padrão do `1ZAG`, ver conversa anterior). Isso é notável: significa que a glicosilação aqui é a glicosilação biológica real, não um artefato de sistema de expressão heteróloga.

**Glicosilação:**
- **1 site confirmado**, `ASN86` (numeração própria do 7QPD, TM-score de auto-alinhamento = 1.0 já que virou a própria referência do gene).
- Árvore completa do glicano (`glyco_trees.csv`): `BMA|GLC|MAN|NAG` (7 açúcares) → categoria **High-mannose/branched** (tem `MAN`+`BMA`, sem `FUC`). É uma das poucas estruturas do dataset com árvore de glicano **totalmente resolvida** (a maioria fica em "NAG only, truncated" — só a raiz modelada). Isso é coerente com ser proteína nativa: glicano biológico completo, não truncado por processamento heterólogo/desordem cristalográfica.
- Frequência no gene: essa posição (86, numeração da própria 7QPD, que agora é a referência de HLA-A) aparece em **2 de 594 estruturas de HLA-A** (`7QPD` e `8ISN`, ambas high-mannose/branched) — a menor frequência de todo o dataset entre os genes com glicosilação.

**Cruzamento com outros achados do projeto:** `7QPD` também está na lista de **outliers de distância entre hélices** identificada no método `alignment_based` (`helix_com_dist`/`helix_mean_nn_ca_dist`, z-score por classe dentro de HLA Class Ia) — junto com `9RCV`, que por acaso é a **outra** estrutura glicosilada de HLA (`HLA-B`, binder também `TAPBP`). Isto é: **as duas únicas glicosilações confirmadas de HLA clássico no dataset caem exatamente nas duas estruturas que também são outliers geométricos de hélice.** Ainda não investigado se há relação causal (ex.: cristal de baixa resolução afetando tanto o traçado de hélice quanto a resolução do glicano) ou coincidência — **pendente**.

### O papel biológico do glicano (Domnick, Winter et al., *Nat Commun* 2022, DOI `10.1038/s41467-022-32384-z`)

`7QPD` é justamente a estrutura crio-EM desse artigo (bate com o título do RCSB, "peptide-loading complex editing module"). O artigo mostra que a glicosilação em `ASN86` não é decorativa — é o mecanismo central de controle de qualidade do PLC:

1. **Marca de reconhecimento para chaperonas**: a cadeia pesada do MHC I é glicosilada co-traducionalmente com `Glc3Man9GlcNAc2`. Depois do processamento pelas glicosidases I e II (removendo 2 glicoses), o glicano mono-glicosilado `Glc1Man9GlcNAc2` é reconhecido pela calnexina e depois pela calreticulina, que recruta o MHC I pro PLC pra edição de peptídeo.
2. **Ancoragem estrutural do MHC I "vazio"**: no PLC reconstituído em nanodiscos, >95% do MHC I mantém esse glicano `Glc1Man9GlcNAc2` enquanto está no complexo. O glicano se liga ao domínio lectina da calreticulina (contatos com Lys94, Asn137, Tyr111, Asp118, Trp302), estabilizando a conformação "aberta" (peptide-receptive) do sulco — junto com contatos proteína-proteína da tapasina.
3. **Sensor alostérico acoplado à qualidade do peptídeo**: o achado central do artigo — o status do glicano (última glicose removida ou não pela GluII) está acoplado alostericamente à afinidade do peptídeo carregado. Sem peptídeo, ou com peptídeo de baixa afinidade, a GluII não consegue remover a glicose terminal (glicano fica protegido). Com peptídeo de alta afinidade, a ligação causa rearranjo que afrouxa o contato glicano-calreticulina, permitindo a remoção da glicose terminal (perda de 162 Da).
4. **Checkpoint de saída do PLC**: a remoção dessa glicose terminal é pré-requisito obrigatório pro MHC I passar pelo controle de qualidade do RE (ERQC) e seguir pro Golgi/superfície celular — só complexos pMHC I estáveis (peptídeo de alta afinidade) são liberados.

**Confere com o dado que extraímos:** a árvore de glicano que reconstruí pra `7QPD` (`BMA|GLC|MAN|NAG`) **ainda tem `GLC` presente** — ou seja, é exatamente o estado `Glc1Man9GlcNAc2` (glicose terminal ainda não removida) descrito no artigo. Faz sentido biológico perfeito: a estrutura foi capturada *durante* a edição no PLC (com tapasina ligada), antes da checagem de qualidade liberar o complexo — por isso o glicano ainda está no estado "protegido"/mono-glicosilado, não no estado final deglicosilado de superfície celular.

---

## 8ISN — HLA-A (a outra estrutura no mesmo site que 7QPD)

**Artigo:** Bekker, Numoto et al., *"Elucidation of binding mechanism, affinity, and complex structure between mWT1 tumor-associated antigen peptide and HLA-A\*24:02"*, Protein Science 2023, DOI `10.1002/pro.4775`.

**Estrutura:** HLA-A\*24:02 (alelo pouco estudado, predominante em população asiática) em complexo com o peptídeo **mWT1** (Wilms' Tumor 1 modificado, antígeno tumoral — alvo de vacina peptídica/imunoterapia). Estudo combina docking dinâmico por McMD (dynamic MD) com a estrutura cristalográfica real pra elucidar o mecanismo de ligação do peptídeo. `ligand=yes` (mWT1), `binder=no` — não tem TCR nem tapasina em complexo, é pMHC "pronto" (peptídeo já carregado), fora do contexto de edição do PLC.

**Sistema de expressão:** confirmado no artigo — baculovírus/células Sf9 e superSf9-1 (`Spodoptera frugiperda`), com FLAG-tag. O artigo nota explicitamente: **"crystallization was not successful using an Escherichia coli expression system"** — ou seja, tentaram *E. coli* primeiro e não deu certo, reforçando a hipótese deles de que o glicano contribui pra estabilização da proteína (consistente com o que discutimos sobre *E. coli* ser biologicamente incapaz de glicosilar).

**Glicosilação — detalhe direto do artigo:**
- A unidade assimétrica tem **2 protômeros** (cópias) do complexo pMHC.
- **Só o protômero A tem densidade eletrônica forte pro glicano** (`Asn86-GlcNAc-GlcNAc-Man-Man`, 4 açúcares) — bate exatamente com a árvore que reconstruímos (`BMA|MAN|NAG`, `n_sugars=4`: 2×NAG + 2×Man, uma delas anotada como `BMA` = β-manose, o ponto de ramificação). **O protômero B tem só densidade fraca/desordenada** — por isso só 1 site aparece no nosso scan (que já dá conta certa dessa assimetria entre cópias).
- **Achado importante do artigo**: esse glicano **participa do empacotamento cristalino** ("involved in crystal packing and extends to neighboring molecules") — ou seja, parte do que estabiliza esse glicano no protômero A pode ser um artefato do cristal, não só biologia.
- O artigo é explícito que **`ASN86` está ~15 Å longe do F-site** (onde o peptídeo se ancora), então a glicosilação **não afeta diretamente a ligação do peptídeo** — mas cita `Müller et al. 2022` (o mesmo grupo/tema do PLC que aparece na entrada do `7QPD`!) dizendo que o glicano teria efeito **indireto** via interação com o loop de uma subunidade vizinha na estrutura do PLC.
- **Conexão direta com a biologia do `7QPD`**: o artigo cita que, na estrutura do PLC (`Müller et al. 2022`), **a tapasina interage diretamente com o `ASN86` glicosilado** e isso ajuda a posicionar `Tyr84`, alargando o F-pocket do MHC — exatamente o mecanismo que documentamos na entrada do `7QPD` acima (glicano como ponto de ancoragem estrutural pro MHC vazio dentro do PLC).
- Nota extra do artigo: o alelo HLA-A24 tem a variante `G83R` bem perto do `ASN86`, posicionada justamente no sítio de ligação da tapasina — podendo interferir no efeito estabilizador da tapasina nesse alelo especificamente.

**Resumindo o contraste 7QPD vs 8ISN:** mesmo gene, mesmo site exato de glicosilação (`ASN86`), duas situações biológicas diferentes — `7QPD` é o próprio complexo PLC capturado (MHC vazio + tapasina, glicano biologicamente funcional no mecanismo de edição), `8ISN` é pMHC final já carregado com peptídeo (fora do PLC), onde o glicano parcialmente resolvido tem um componente de artefato de empacotamento cristalino, mas cuja função biológica normal (segundo a literatura que os próprios autores citam) é a mesma descrita no `7QPD`.

---

## 9RCV — HLA-B

**Estrutura:** *Structure of the Human Peptide-Loading Complex Arrested by HCMV US6*. Artigo: Stolz, Sušac, Fahim, Keller, Saggau, Mancia, Trowitzsch & Tampé, *"US6 hijacks the peptide-loading complex by trapping transporter-chaperone dynamics"* — **preprint bioRxiv, não peer-reviewed ainda**, DOI `10.1101/2025.06.25.661491` (checar se já saiu versão publicada em journal). Mesma família de estudo do `7QPD` (PLC/tapasina), mas capturando um mecanismo de **evasão imune viral**: `US6` é uma proteína do citomegalovírus humano (HCMV) que bloqueia o TAP (transportador associado ao processamento de antígeno) *a partir do lúmen do RE*, travando o carregamento de peptídeo no MHC I — uma das estratégias mais estudadas de evasão imune de herpesvírus. `binder=yes` → `TAPBP` (mesmo binder do `7QPD`), `ligand=no`.

**Sistema de expressão:** `NATIVE (Homo sapiens)` — igual ao `7QPD`, não recombinante.

**Glicosilação:** só **1 site confirmado** (`ASN86`, mesma posição canônica), árvore = só `NAG` → **NAG only (truncated)**, ao contrário do `7QPD` que tinha a árvore inteira resolvida. Consistente com `9RCV` também estar na lista de outliers geométricos de distância entre hélices (junto com `7QPD` — ver seção anterior), sugerindo resolução/qualidade de mapa mais baixa nessa região.

**No artigo, a glicosilação NÃO é discutida biologicamente** — aparece só como etapa técnica de modelagem estrutural (ex.: presença do `NAG` no modelo/refinamento), sem nenhuma análise sobre função, papel no mecanismo de evasão viral ou interação com tapasina. Diferente do `7QPD` (onde o glicano é peça central do argumento do artigo) e do `8ISN` (onde pelo menos é discutido tecnicamente, mesmo sem função direta na ligação do peptídeo), aqui o glicano é só um detalhe incidental do modelo — não dá pra tirar conclusão biológica adicional além do que já inferimos dos dados estruturais brutos.

---

## CD1a — 8 estruturas, quase toda glicosilação em α1

**Padrão estrutural:** 7 de 8 estruturas glicosiladas têm site em hélice **α1** (posições `46-51`), só `4X6C` foge do padrão (2 sites fora de hélice). Nenhum caso em α2. Representante (mais sites): `1ONQ` — *Crystal Structure of CD1a in Complex with a Sulfatide* (2003), 3 sites (`ASN14`, `ASN51` em α1, `ASN122`), expresso em `Drosophila melanogaster` (S2).

**Checagem de literatura** (via `glicosilacao-mhc-cd1-claude.md`, análise complementar feita em outra sessão):
- **Zajonc, Elsliger, Teyton, Wilson 2003** (*Nat Immunol*, DOI `10.1038/ni948`, `1ONQ`, 2.15 Å) e **Zajonc et al. 2005** (*Immunity*, DOI `10.1016/j.immuni.2004.12.009`, relacionado a `1XZ0`, 2.8 Å): a glicosilação nativa de CD1a é heterogênea (número variável de manoses) e **prejudica a qualidade da difração** — os autores fazem desmanosilação parcial com α-manosidase de Jack bean só pra melhorar a resolução cristalográfica. **Sem função biológica discutida.** Só 5/8 (2003) ou 2/8 (2005) motivos N-X-S/T ficaram modelados na estrutura final (ou seja, nem todos os sites nativos aparecem nos PDBs — mesma ressalva de subestimativa que achamos em CD1c/CD1d).
- **Birkinshaw et al. 2015** (*Nat Immunol*, DOI `10.1038/ni.3098`, TCR BK6-CD1a-lipídeo endógeno, `4X6D`): o mecanismo do **"A' roof"** que controla o acesso do TCR ao sulco é formado por uma tríade puramente proteica (`Arg73`, `Arg76` em α1; `Glu154` em α2) — **sem nenhuma participação de glicano**, mesmo essa sendo justamente a estrutura com o glicano fucosilado em α1 (`ASN47`) que documentamos antes.
- **Barral et al. 2008** (*Traffic*, DOI `10.1111/j.1600-0854.2008.00781.x`): sobre tráfico celular de CD1a — trata de **S-acilação (palmitoilação)** na cauda citoplasmática como mecanismo de direcionamento endocítico, **não de glicosilação N-ligada**. Relevante só como contraste: CD1a tem outro tipo de modificação pós-traducional (lipídica, não glicano) envolvida em tráfico, mecanismo diferente do que estamos investigando aqui.

**Conclusão CD1a:** nenhum dos 3 artigos atribui função biológica à N-glicosilação — é tratada como obstáculo técnico pra cristalografia (igual à maioria dos casos de CD1b/CD1c que já vimos), mesmo com o site em α1 sendo quase universal no gene.

---

## CD1b — 17 estruturas glicosiladas, checagem de literatura por artigo

CD1b é o gene com a maior taxa de glicosilação confirmada do dataset (17/21 = 81%). Os 17 casos se agrupam em 6 artigos (DOIs), cobrindo estudos de reconhecimento de TCR e de apresentação de lipídeo/glicolipídeo. Checamos cada artigo atrás de discussão sobre a **N-glicosilação da própria cadeia pesada do CD1b** (não confundir com os glicolipídeos antígeno, que são o foco central da maioria desses papers):

| Artigo (DOI) | PDBs cobertos | Glicosilação discutida? |
|---|---|---|
| *Endogenous phosphatidylcholine...* (EMBO J 2006), `10.1038/sj.emboj.7601244` | `2H26` | ✅ **Sim, em detalhe** — ver abaixo |
| *CD1 lipidomes reveal lipid-binding motifs...* (Cell 2023), `10.1016/j.cell.2023.08.022` | `8GLE, 8GLF, 8GLG, 8GLH, 8GLI` | ⚠️ Só menção técnica: legenda da Fig. S3B nota "the glycosylated CD1b heavy chain" numa eletroforese em gel — sem site específico, sem discussão biológica |
| *T-cell receptor escape channel...* (Nat Commun 2019), `10.1038/s41467-018-07898-0` | `6D64, 6CUG` | ❌ Não mencionada |
| *αβ TCR recognition of self-phosphatidylinositol...* (JBC 2023), `10.1016/j.jbc.2022.102849` | `8DV3` | ❌ Não mencionada |
| *Molecular basis of TCR autoreactivity...* (Sci Immunol 2017), `10.1126/sciimmunol.aao1384` | `5WL1, 5WKI, 5WKG, 5WKE` | ❌ Não mencionada (só "glico-" referente ao glicolipídeo antígeno, não à proteína) |
| *TCR recognition of CD1b presenting mycobacterial glycolipid* (Nat Commun 2016), `10.1038/ncomms13257` | `5L2K, 5L2J` | ❌ Não mencionada |

### `2H26` — o único caso com discussão real

O artigo (Nag et al., EMBO J 2006) descreve explicitamente: *"The N-glycosylated extracellular domain of hCD1b was expressed together with human β2-microglobulin"*, e no refinamento: **"Along refinement, the Fo−Fc electron density maps indicated that Asn20 and Asn57 on chain A were glycosylated, and Fuc-α(1-6)-GlcNAc disaccharides were added to the model."** Também mostram por gel e por espectrometria de massa (perda de ~5,2 kDa com endoF3) que a cadeia pesada é glicosilada.

**Confere exatamente com o que extraímos:** nossa árvore pro `2H26` é `FUC|NAG` (2 açúcares) **nos dois sites** (`ASN17` e `ASN54` na nossa numeração — o artigo usa `Asn20`/`Asn57`, um offset sistemático de +3, provavelmente por incluir/excluir o peptídeo sinal na contagem) → categoria **Fucosylated**, batendo 1:1 com o "Fuc-α(1-6)-GlcNAc disaccharide" do artigo. É a validação mais direta que já tivemos entre o dado extraído automaticamente e o texto publicado.

**Expressão:** nossa tabela mostra `Mus musculus` pro `2H26` — hospedeiro mamífero (provavelmente linhagem celular de camundongo tipo mieloma/NS0, comum pra produção de glicoproteína recombinante), consistente com conseguir fazer fucosilação α1,6 (tipo mamífero) descrita no artigo.

**Conclusão da checagem:** de 6 artigos/17 estruturas, só **1** (`2H26`) discute a glicosilação da própria proteína com detalhe funcional/estrutural — e mesmo assim não atribui um papel biológico ativo a ela (ao contrário do `7QPD`/PLC, onde o glicano é peça central do mecanismo). Pra CD1b, a N-glicosilação parece ser tratada pelos autores como característica estrutural esperada da glicoproteína, não como algo com função regulatória documentada.

### Achado maior do mesmo artigo do `2H26` — NÃO é sobre glicosilação, mas é o achado central de biogênese do CD1b

O artigo do `2H26` (Mourey et al.) usa shCD1b **nativo** (não refeito/refolded — purificado de fonte real), IEF, MS nativo e cristalografia a 1.8 Å, e descobre que **o groove vazio do CD1b vem pré-carregado, desde a biossíntese, com 2 lipídeos endógenos simultâneos**: fosfatidilcolina (PC, cadeias C16/C18, nos canais A'/C', cabeça polar exposta) + um "espaçador" hidrofóbico C41-C44 sem identidade exata determinada (~619 Da, possível éster de cera ou 1,3-diacilglicerol), completamente enterrado no canal T'/bolso F'. O volume combinado (~80 carbonos) excede a capacidade do groove, empurrando a PC pra fase aquosa (por isso ela fica trocável).

**Por que isso importa aqui:** é um **mecanismo de estabilização do groove vazio totalmente separado e independente da glicosilação** — via lipídeo endógeno "placeholder", não via glicano. Papel análogo ao das cadeias invariantes no MHC II ou aos peptídeos-âncora no MHC I, mas mediado por lipídeo. A N-glicosilação em si (3 sites preditos: `Asn20`, `Asn57` modelados + 1 a mais) **não recebe função atribuída nesse artigo** — só é removida tecnicamente (endoF3) pra reduzir heterogeneidade de cristalização, reforçando que pra CD1b a glicosilação parece mesmo ser só estrutural/incidental, enquanto o mecanismo biológico "de verdade" pro groove vazio é outro (lipídico).

---

## CD1d — glicosilação principalmente FORA da hélice, com site em α2 (não α1)

**Padrão estrutural (18 estruturas):** 33 sites fora da hélice (região ~13-18 e ~35-40, numeração própria de cada estrutura) contra só 7 sites dentro de hélice — e quando cai em hélice, é sempre **α2** (~157-160), nunca α1. Oposto de CD1a/CD1b, que só tinham em α1.

### Checagem de literatura (11 artigos cobrindo os 18 PDBs)

| Achado | PDBs | Detalhe |
|---|---|---|
| ✅ **Discutido com função real** | `4WO4` (JEM 2014, DOI `10.1084/jem.20141764`, TCR γδ) | Contato direto TCR-glicano |
| ⚠️ Mencionado só tecnicamente (engenharia de construto) | `3U0P`/`3TZV` (EMBO J 2012, DOI `10.1038/emboj.2012.54`), `3HUJ` (Immunity 2009, DOI `10.1016/j.immuni.2009.04.018`) | Mutagênese dos sites pra reduzir heterogeneidade |
| ❌ Não mencionado | `8SOS`, `4WWK`/`4WW2`, `4MQ7`/`4MNG`, `3VWJ`/`3VWK` | — |
| Não acessível (paywall/não publicado) | `8SGM`/`8SGB`, `6V80`/`6V7Z`/`6V7Y`, `4LHU` | — |

**`4WO4` (o mesmo TCR-γδ que já tínhamos investigado antes por outro motivo — anomalia de metadado de expressão):** o artigo descreve explicitamente que **`Asp66δ` e `Lys71δ` do TCR-γδ fazem contato direto com o glicano ligado ao `Asn163`** de CD1d (nossa numeração pra essa estrutura: `ASN157`, hélice α2) — Figura 7c do artigo. **Correção/refinamento importante** (via análise complementar da outra sessão, `glicosilacao-mhc-cd1-claude.md`): esse `Asn163`/"Glicano 4" é, segundo Bandyopadhyay & Pradhan (ver tabela abaixo), o glicano **menos** relevante funcionalmente pro reconhecimento canônico por TCR-αβ (só "booster de expressão") — mas é **especificamente crítico pro modo de docking ortogonal de TCRs de linhagem γδ** (γδTCR puro e δ/αβTCR híbrido), que se encaixam a 73° sobre o bolso A' em vez de paralelo sobre o F' como o TCR-αβ canônico. Ou seja: a função desse glicano **depende de qual tipo de TCR está reconhecendo** — irrelevante pra uma via, crítico pra outra.

**Achado mais importante, dos artigos de 2012/2009 (`3U0P`/`3TZV`/`3HUJ`, DOIs acima):** CD1d tem **4 sites potenciais de N-glicosilação no total** (`N20`, `N42`, `N108`, `N163` na numeração desses artigos) — mas os construtos usados pra cristalografia **mutam propositalmente 3 desses 4 sites pra Gln**, mantendo só 1 (`N20`), especificamente **pra reduzir heterogeneidade** e facilitar a cristalização. `N163` bate com nosso site de α2; `N42`/`N108` provavelmente correspondem aos sites fora da hélice que vimos (`~13-18`/`~35-40`, com algum offset de numeração entre construtos).

**Implicação importante pro nosso dataset inteiro:** isso significa que **as estruturas cristalográficas provavelmente SUBESTIMAM a glicosilação biológica real** de CD1d (e possivelmente de outros CD1/MHC-like também) — não porque a proteína nativa tenha menos sites, mas porque os pesquisadores **removem sites de propósito** nos construtos de expressão pra facilitar a cristalização. Isso é uma ressalva importante pra qualquer conclusão baseada em "quantos sites tem glicosilação confirmada" nesse dataset: o número real na proteína nativa (em membrana, não cristalizada) pode ser maior.

### Hierarquia funcional dos 4 glicanos de CD1d humano (Bandyopadhyay & Pradhan, *"Analysis of the Role of N-Linked Glycans on Human CD1d Molecules"*, DOI `10.1002/cbf.70306` — achado central da outra sessão)

Ensaios cell-free/cell-based + docking in silico (usando justamente o `8SGB` do nosso dataset) testando cada um dos 4 glicanos individualmente (mutação N-X-S/T → X-X-A, disruptiva só daquele site):

| Ranking | Glicano | Posição | Papel-chave | Impacto da deleção individual | Score docking (kcal/mol) |
|---|---|---|---|---|---|
| 1 | Glicano 2 | `N42` | "Ponte" estrutural | Alta instabilidade — complexo se desfaz | −62,92 |
| 2 | Glicano 1 | `N20` | Âncora conservada | Instabilidade moderada | −72,55 |
| 3 | Glicano 4 | `N163` | Booster de expressão | Baixo rendimento de proteína | −85,93 |
| 4 | Glicano 3 | `N108` | Acessório | Mudança mínima | −88,82 |
| — | WT (sem deleção) | — | — | — | −90,25 |

Frase-chave do artigo: *"glycans 1 and 2 are at each end of the α1 α-helix and lie on the same side of the lipid-binding groove"* — os dois glicanos **funcionalmente mais críticos** (1 e 2) não ficam dentro da cavidade hidrofóbica do lipídeo, mas **flanqueando as duas pontas da hélice α1**, do lado do groove voltado pra superfície de reconhecimento do TCR. Nenhum mutante de glicano único afeta o enovelamento/conformação (ligação normal ao anticorpo conformacional `CD1d51.1`) — o efeito é específico de estabilidade de interação e nível de expressão, não de dobramento.

**Detalhe extra — carga importa, não só volume:** tratamento com neuraminidase (remove só o ácido siálico terminal, sem tirar o glicano inteiro) não afeta a conformação, mas **prejudica a estimulação de iNKT** — ou seja, não é só o volume físico do glicano que importa pro reconhecimento, é especificamente a carga negativa terminal.

**Outros dois artigos que reforçam essa história (CD1d):**
- **Sriram, Willard, Liu, Brutkiewicz 2008** (*Immunology*, DOI `10.1111/j.1365-2567.2007.02696.x`, CD1d1 **murino** — não o mesmo gene das nossas 18 estruturas humanas, mas ortólogo direto): 5 sites de N-glicosilação (`N25, N38, N60, N128, N183`); mutar cada um individualmente afeta **diferencialmente** o nível de expressão de superfície e a ativação de NKT; mutar os 5 simultaneamente **elimina completamente** a expressão de CD1d1 e a ativação de NKT.
- **Paduraru et al. 2006** (*JBC*, DOI `10.1074/jbc.M608518200`, CD1d humano): os 4 glicanos ficam nos domínios α1/α2, ao redor do sítio de ligação do antígeno. Nenhum é individualmente indispensável pra montagem ou pra ligar/apresentar α-galactosilceramida — mas o **Glicano 2 (`Asn-42`)** faz contato significativo com **as duas cadeias simultaneamente** (heavy chain E β2-microglobulina), o que explica um comportamento incomum: esse glicano específico **fica permanentemente numa forma imatura** (sensível a Endo H, rico em manose), mesmo em moléculas de CD1d já maduras — diferente da maioria dos glicanos N-ligados, que amadurecem pra forma complexa (resistente a Endo H). Explicação proposta: a própria interação com β2m bloqueia estericamente o acesso das enzimas de processamento do Golgi.

**Síntese CD1d final:** a glicosilação aqui não é um sensor dinâmico do ligante lipídico (ao contrário do MHC I/PLC) — é uma **superfície de reconhecimento fixa e multifuncional**: andaime estrutural na biogênese (todos os artigos), ponte estabilizadora heavy chain–β2m travada em forma imatura (Glicano 2/`N42`, Paduraru), ponto de contato direto e condicional ao tipo de TCR (Glicano 4/`N163`, crítico só pra γδ/híbrido — Pellicci), e superfície geral de reconhecimento pelo TCR-αβ canônico modulada pela carga do ácido siálico (Glicanos 1/2, Bandyopadhyay).

---

## CD1c — mesmo padrão de CD1a/CD1b (fora da hélice + α1), confirma a subestimativa

**Padrão estrutural (15 estruturas):** 16 sites fora da hélice (`~14-17`, `~118-120`) contra 3 em hélice **α1** (`6C15`, `9QWJ`, `9QWK` — nunca α2, igual CD1a/CD1b, diferente de CD1d).

### Checagem de literatura (6 artigos cobrindo os 15 PDBs)

Nenhum dos 6 artigos discute função biológica da glicosilação — todos tratam como problema técnico de cristalografia:

| Artigo | PDBs | O que dizem |
|---|---|---|
| Front Immunol 2025, DOI `10.3389/fimmu.2025.1614610` | `9QWJ`, `9QWK` | Kifunensina pra obter glicano homogêneo alto-manose; PNGaseF pra remover glicano antes da cristalização — só técnica |
| Nat Commun 2025, DOI `10.1038/s41467-025-67732-2` | `9OHT-9OHY` (6 estruturas) | **Não mencionada em lugar nenhum** |
| **JBC 2021, DOI `10.1016/j.jbc.2021.101197`** | `7MX4`, `7MXF`, `7MXH` | **"três sites putativos glicosilados, Asn52, Asn57 e Asn128, foram mutados pra glutamina, deixando os outros dois sites putativos, Asn20 e Asn241, intactos"** — nomeia `Asn52` (bate com nosso site recorrente de α1, `~ASN51`), mas só como decisão de design de construto |
| Nat Immunol 2018, DOI `10.1038/s41590-018-0065-7` | `6C09`, `6C15` | Expresso em células `HEK293S GnTI–` (sistema que limita glicosilação a alto-manose simples) — sem detalhe de site específico |
| PNAS 2014, DOI `10.1073/pnas.1408549111` | `4ONO` | "N-linked glycosylation na posição N20 (NAG-NAG)" — só observação estrutural na densidade eletrônica, sem discussão de função |
| **Immunity 2010, DOI `10.1016/j.immuni.2010.11.026`** (primeira estrutura de CD1c) | `3OV6` | **"pra reduzir a heterogeneidade de glicosilação, quatro dos cinco sites putativos de N-glicosilação foram eliminados"** |

**Confirma a mesma implicação do CD1d, com números exatos agora:** CD1c tem **5 sites potenciais de N-glicosilação nativos** (`Asn20, Asn52, Asn57, Asn128, Asn241`, per JBC 2021/DOI `10.1016/j.jbc.2021.101197` + Immunity 2010/DOI `10.1016/j.immuni.2010.11.026`), mas a maioria dos construtos de cristalografia elimina 3-4 deles de propósito. **CD1c e CD1d são os dois genes, até agora, com evidência direta na literatura de que a contagem de sites "confirmados" no nosso dataset é uma subestimativa da glicosilação real da proteína nativa** — não checamos ainda se o mesmo vale pra CD1a/CD1b (nenhum dos 6 artigos de CD1b mencionou número total de sites putativos nativos).

---

## Síntese comparativa: MHC I (PLC) vs. CD1 (a1/b/c/d)

*(consolidado a partir da análise complementar em `glicosilacao-mhc-cd1-claude.md`, feita em outra sessão, cruzada com os achados estrutura-por-estrutura deste arquivo)*

| Aspecto | MHC I clássico (na PLC — `7QPD`/`9RCV`) | CD1 (principalmente CD1d, mais estudado na literatura) |
|---|---|---|
| Glicano principal | 1 site (`Asn86`), `Glc1Man9GlcNAc2` | Múltiplos sites (4 em CD1d humano, 5 em CD1c e em CD1d1 murino) |
| Localização relativa ao sulco | ~15 Å do sítio F, fora do sulco | Cercam o sítio de ligação (α1/α2); os funcionalmente críticos (CD1d) ficam na borda de α1, do lado do TCR — não dentro da cavidade hidrofóbica |
| Reconhecido por calnexina/calreticulina no RE | Sim | Sim (mesmo princípio geral) |
| Remoção/processamento regulado dinamicamente pelo ligante | **Sim** — GluII remove a glicose terminal só com peptídeo de alta afinidade já carregado (sensor alostérico ativo e reversível) | **Não demonstrado** — nenhum artigo mostra remoção acoplada à presença do lipídeo |
| Papel como sensor alostérico do ligante | **Sim** — é o mecanismo central do `7QPD` | **Não encontrado** em nenhum artigo revisado |
| Papel direto no reconhecimento pelo TCR | Não estudado nesse conjunto de artigos | **Sim** (CD1d) — glicanos 1/2 na borda de α1 (via αβ canônica); glicano 4 (`N163`) contato direto com framework Vδ1 em docking ortogonal de TCR γδ/híbrido (`4WO4`) |
| Reversibilidade | Sim — dinâmica, responde em tempo real ao ligante | Não — consequência estrutural fixa |
| Uso técnico em cristalografia | — | Desmanosilação parcial melhora difração (CD1a); mutação de 3-4 dos sites nativos pra reduzir heterogeneidade (CD1c, CD1d) |
| Mecanismo alternativo de estabilização do groove vazio | Não aplicável (sempre ocupado por peptídeo) | **Sim (CD1b)** — 2 lipídeos endógenos (PC + espaçador C41-44) pré-carregam o groove desde a biogênese, mecanismo paralelo e independente da glicosilação |

**Diferença conceitual central:**
- **MHC I**: a glicosilação é um **interruptor dinâmico** — o estado do glicano reflete o estado do peptídeo carregado e sinaliza isso ativamente (controle de qualidade responsivo, "sensor alostérico").
- **CD1**: a glicosilação é **heterogênea e multifuncional, mas estruturalmente fixa** — andaime de biogênese, ponte heavy chain–β2m (às vezes travada em forma imatura), e/ou parte da superfície de reconhecimento pelo TCR — mas não há evidência, em nenhum artigo revisado até agora, de que o estado do glicano "responda" à presença do lipídeo carregado como acontece no MHC I com o peptídeo.

**Perguntas em aberto (não resolvidas em nenhuma das duas sessões ainda):**
- Se o mesmo padrão "glicanos críticos na borda de α1, não dentro do groove" de CD1d se replica em CD1a/CD1b/CD1c (as evidências que já temos de localização batem, mas não temos ensaios funcionais equivalentes ao Bandyopadhyay pra esses 3 genes).
- **Todos os genes com glicosilação detectada no dataset já foram revisados** (HLA-A/B, CD1a/b/c/d/e, EPCR, ZAG, FcRn, MICA, ULBP, 2L). Mecanismos catalogados até agora: (1) sensor alostérico do peptídeo carregado (MHC I/PLC), (2) superfície de reconhecimento fixa pelo TCR αβ canônico (CD1d glicanos 1/2), (3) ponto de contato estrutural específico pra docking ortogonal de TCR γδ/híbrido (CD1d glicano 4/N163), (4) bloqueio estérico à associação com β2m (EPCR; e 2L, viral, com consequência funcional a jusante documentada — reposicionamento de α3 que amplia a interface de ligação a TNFα), (5) modulação alostérica de interação proteica fora do groove, direção inversa/regulada por oxigênio (ZAG-AOC3, mas numa estrutura murina fora do dataset), (6) sinal de tráfego/polaridade de membrana, independente de ligação ao ligante (FcRn, via Kuo et al. 2009), (7) controle de qualidade de tráfego condicional a um segundo resíduo polimórfico, alelo-específico (MICA/`Thr24`). ULBP e CD1e não mostraram nenhum mecanismo novo — só menção técnica de expressão em mamífero (ULBP) ou deglicosilação enzimática deliberada pra cristalizar (CD1e), sem função testada em nenhum dos dois.
- MICA: `ASN89` (segundo site, só em `8TM2`) continua sem literatura encontrada — buscar se algum artigo trata desse site especificamente (distinto de `Asn8`).
- ULBP: `ASN40`/`ASN54` (`8RWB`) sem literatura funcional encontrada — só a observação técnica de que são produto de expressão em mamífero; buscar se algum outro artigo de ULBP (não ligado a essa PDB específica) trata da função de N-glicosilação do gene.
- 2L: `ASN52`/`ASN83` (dentro de `helix1`, mesma PDB `3IT8`) não são discutidos no artigo de Yang et al. 2009 — só `ASN6` tem função proposta (bloqueio à β2m). Vale considerar se esses 2 sites intra-hélice têm algum papel na interface 2L-TNFα, já que caem dentro do domínio que forma a "plataforma" de ligação — não investigado ainda.
- Considerar revisar HLA-C, HLA-E, HLA-F, HLA-G, UL18, HFE, MICB, OMCP — genes do `gene_totals.json` que têm PDBs no dataset mas cuja presença/ausência de glicosilação detectada ainda não foi conferida nem discutida nesta análise estrutura-por-estrutura (fora do escopo original desta sessão, que focou nos genes com achados já mapeados em `glyco_frequency_by_gene_representative.csv`). Nota: `gene_totals.json` mostra que esses genes têm PDBs no dataset (`HFE`:2, `MICB`:2, `OMCP`:2, `UL18`:1, `HLA-E`:35, `HLA-G`:8, `HLA-C`:39, `HLA-F`:2), mas não sabemos ainda se algum tem glicosilação detectada — não checado.
- ZAG: lacuna no script `map_glyco_to_representatives.py` (não corrigida) — não mapeia o site `235`/`239` pras 5 estruturas recombinantes de Delker et al., mesmo ele existindo no dado bruto (`glyco_groove_results_full.csv`). Só sinalizada no texto.

---

## EPCR — 11/11 estruturas glicosiladas, a maior taxa do dataset

**Padrão estrutural:** **100% das estruturas de EPCR têm glicosilação confirmada** — a maior taxa de qualquer gene revisado até agora. Sempre nos mesmos 3 sites fora da hélice (`ASN22/23`, `ASN39/40`, `ASN108-112`, numeração própria variando ±1-2 por estrutura), com 2 estruturas (`4V3D`, `4V3E`) tendo um 4º site extra dentro da **hélice α2** (`ASN144/147`). EPCR é o receptor de proteína C endotelial — fold tipo MHC-I, mas apresenta **fosfolipídeo** no groove em vez de peptídeo, e **não usa β2-microglobulina** (diferença chave vs. MHC-I/CD1 clássicos).

### Checagem de literatura (7 artigos cobrindo as 11 PDBs)

| Achado | PDB(s) | Detalhe |
|---|---|---|
| ✅ **Função proposta** (artigo original) | `1L8J` (JBC 2002, DOI `10.1074/jbc.C200163200`) | Ver abaixo |
| ✅ **Função testada e descartada** | `7Q5D` (Sci Rep 2024, DOI `10.1038/s41598-024-53160-7`) | Ver abaixo |
| ⚠️ Só técnico (desglicosilação pra cristalizar) | `7OKS/T/U/V` (Sci Rep 2022, DOI `10.1038/s41598-022-18844-y`), `6SNY` (mSphere 2021, DOI `10.1128/mSphere.01081-20`), `9TJX` (Blood Adv 2026, DOI `10.1182/bloodadvances.2026019642`) | EndoHf/EndoF3/PNGase, sem discussão funcional |
| ❌ Não mencionado | `4V3D`/`4V3E` (Cell Host Microbe 2014/2015, DOI `10.1016/j.chom.2014.11.007`), `8C44` (Structure 2023, DOI `10.1016/j.str.2023.07.011`) | Nem o artigo que cobre as 2 estruturas com site em α2 discute esse glicano especificamente |

**`1L8J` (artigo original da estrutura de EPCR, Oganesyan et al. 2002, DOI `10.1074/jbc.C200163200`):** propõe uma explicação funcional pra uma das diferenças mais marcantes do EPCR vs. MHC-I/CD1 — **por que EPCR não se associa com β2-microglobulina**. Cita textualmente: *"Although EPCR has hydrophobic residues at that region, carbohydrates in that region of EPCR would prevent interaction with β2-microglobulin"* — ou seja, a própria glicosilação, numa região específica da molécula, é proposta como um dos motivos **estéricos** que impede fisicamente o encaixe com β2m que todo MHC-I/CD1 clássico tem. Isso seria um **quinto mecanismo funcional** de glicosilação nessa família (além dos 4 já catalogados na síntese CD1/MHC-I acima) — não um sensor dinâmico nem uma superfície de reconhecimento de TCR, mas um **bloqueio estérico evolutivo** que ajuda a explicar por que EPCR broke away do esquema clássico heavy-chain+β2m.

**`7Q5D` (Sci Rep 2024, DOI `10.1038/s41598-024-53160-7`) — mesma pergunta, resposta oposta pra outro site:** o artigo testa especificamente se a glicosilação em `Asn155` (nossa numeração pra essa família de estruturas: próximo do `ASN147` de α2) explica a plasticidade conformacional observada numa conformação não-canônica do EPCR. Conclusão explícita: **"the conformational change observed in the novel structure is not modulated by N-glycosylations at Asn155"** — aqui, ao contrário do `1L8J`, a glicosilação foi testada e **descartada** como explicação funcional.

**Conclusão EPCR:** é o gene com mais glicosilação (100% das estruturas) mas com literatura relativamente pobre em função — só 1 hipótese funcional real na literatura (bloqueio estérico da interação com β2m, nunca testada diretamente/experimentalmente, só proposta por observação estrutural), e outra hipótese testada e refutada. O site em α2 (`4V3D`/`4V3E`, ligado a PfEMP1 de malária) nunca foi discutido especificamente em nenhum artigo, apesar de ser a única estrutura do gene com glicosilação dentro do corpo da hélice.

---

## ZAG — 6/9 estruturas glicosiladas, sempre fora do groove/hélice, ligado a técnica de cristalização (mesmo padrão de CD1a)

**Padrão estrutural:** 6 das 9 estruturas de ZAG no dataset têm glicosilação confirmada (`1T7W, 1T7X, 1T7Y, 1T7Z, 1T80, 1ZAG`; as outras 3 — `1T7V, 6R2U, 13BR` — sem NAG covalente modelado). Nas 5 estruturas recombinantes (`1T7W/X/Y/Z/80`), só um site aparece modelado, numeração própria `ASN104`, sempre com glicano truncado (`NAG` isolado ou dissacarídeo `NAG-NAG`, categoria "NAG only (truncated)"). Já `1ZAG` (soro humano nativo, não recombinante) tem **3 sites**: `ASN85`, `ASN104` (mesmos 2 já vistos nas outras 5) e um terceiro em `ASN235`, este com a árvore de glicano mais complexa do gene inteiro (`NAG-NAG-BMA-MAN-NAG-MAN`, 7 açúcares, categoria "High-mannose/branched" — único caso desse tamanho em todo o ZAG). Os 3 sites caem todos em `outside_groove_helices` — nenhuma glicosilação de ZAG está dentro do groove α1-α2 ou no corpo das hélices, ao contrário de CD1a/EPCR.

**Nota sobre a tabela de frequência por representante:** `glyco_frequency_by_gene_representative.csv` reporta o site `235` com contagem `1/9` (só `1ZAG`), mas os dados brutos (`glyco_groove_results_full.csv`) mostram que `1T7W/X/Y/Z/80` **também** têm um NAG covalente em `ASN235` (cadeia B) — o script de mapeamento pro representante (`map_glyco_to_representatives.py`) não conseguiu casar esse site nessas 5 estruturas por alinhamento, mesmo ele existindo fisicamente. Ou seja, todas as 6 estruturas glicosiladas têm os mesmos 2 sites (`104` e `235`); só `1ZAG` acrescenta o terceiro (`85`). Isso é uma lacuna do script de mapeamento, não do dado bruto — não corrigido aqui, só sinalizado (script não alterado nesta sessão).

### Checagem de literatura (2 artigos cobrindo as 6 PDBs + 1 review de referência pra numeração)

| Achado | PDB(s) | Detalhe |
|---|---|---|
| ✅ **Estrutura original, soro humano nativo** | `1ZAG` (*Science* 1999) | Sánchez, Chirino & Bjorkman — primeira estrutura de ZAG, sem manipulação de glicosilação (proteína nativa purificada de plasma) |
| ⚠️ **Só técnico (glicosilação removida por mutagênese pra cristalizar)** | `1T7W, 1T7X, 1T7Y, 1T7Z, 1T80` (*J Struct Biol* 2004) | Delker, West, McDermott, Kennedy & Bjorkman — ver abaixo |
| 📖 Review de referência (numeração dos 4 sites nativos) | — (não é uma das 9 PDBs do dataset) | Hassan et al., *Mol Cancer Res* 2008 — ver abaixo |

**`1ZAG` (Sánchez, Chirino & Bjorkman, *Science* 1999, DOI `10.1126/science.283.5409.1914`):** artigo original da estrutura de ZAG, a 2.8 Å, descrevendo o fold tipo MHC classe I sem associação com β2-microglobulina. Não achamos, no texto acessível, discussão específica sobre função da N-glicosilação da própria cadeia de ZAG (o achado central do artigo é o grupo não-peptídico ocupando o groove α1-α2, mais tarde identificado como PEG do meio de cristalização — não relacionado aos glicanos). Confirmado via RCSB que a estrutura depositada tem os **3 sites N-ligados modelados** (`Asn85`/`Asn104`/`Asn235` na nossa numeração), incluindo uma árvore biantenária terminada em ácido siálico num dos sites — a proteína nativa de soro preserva a glicosilação completa, ao contrário das versões recombinantes abaixo.

**`1T7W/X/Y/Z/80` (Delker et al., *J Struct Biol* 2004, DOI `10.1016/j.jsb.2004.04.009`) — mesmo padrão de CD1a, glicosilação como obstáculo técnico:** este artigo comparou várias formas recombinantes de ZAG (expressas em células CHO e em células de inseto/baculovírus) pra investigar a identidade do ligante não-peptídico do groove (mais tarde confirmado como PEG). Para viabilizar a cristalização, os autores fizeram mutagênese sítio-dirigida **especificamente pra remover 2 dos 4 sites nativos de N-glicosilação** — `Asn89→Lys` (N89K) e `Asn92→Thr` (N92T) — descrito como redução de heterogeneidade de carboidrato pra melhorar o empacotamento cristalino. Isso é o mesmo mecanismo já visto em CD1a (Zajonc et al. 2003/2005, desmanosilação enzimática pra melhorar difração): a glicosilação nativa é tratada como problema técnico a ser reduzido, não como alvo de estudo funcional.

**Hassan et al. (review, *Mol Cancer Res* 2008, DOI `10.1158/1541-7786.MCR-07-2195`) — numeração de referência dos 4 sites nativos:** o review cataloga os 4 sites putativos de N-glicosilação da ZAG madura (`Asn89`, `Asn92`, `Asn106`, `Asn239`), notando que **3 dos 4 carregam glicano nativamente — todos exceto `Asn92`**. `Asn239` (domínio α3) é descrito como "the bulkiest, sialylated (90%) on the mannose at 2,6-arm" — o mais volumoso e sialilado dos 4. Essa numeração bate, com um deslocamento de ~2-4 resíduos, com os 3 sites que encontramos na nossa varredura (`85→89`, `104→106`, `235→239`), e a descrição de `Asn239` como o mais complexo/sialilado confere exatamente com o achado de que só `1ZAG` (soro nativo) preserva a árvore de 7 açúcares em `ASN235` — nas 5 estruturas recombinantes de Delker et al., esse mesmo site aparece só como NAG truncado, consistente com processamento de glicano diferente (e possivelmente incompleto) em sistemas de expressão CHO/baculovírus vs. a proteína nativa de soro humano. Já a mutagênese de Delker et al. mirou justamente `Asn89`/`Asn92` (não `Asn106`/`Asn239`) — removendo um site nativamente usado (`Asn89`, que na review carrega glicano) e um que, segundo a review, **já não é usado nativamente** (`Asn92`), o que talvez explique por que ainda sobra glicosilação modelada (`104`/`106` e, fisicamente, `235`/`239` — ver nota sobre o script de mapeamento acima) mesmo depois da mutagênese.

**Correção (via `glicosilacao-mhc-cd1-claude.md`, análise complementar feita em outra sessão): existe sim uma hipótese funcional testada pra glicosilação de ZAG — só não estava nos 3 artigos ligados diretamente às 9 PDBs do nosso dataset.**

**Romauch 2020, *Open Biology*, "Zinc-α2-glycoprotein as an inhibitor of amine oxidase copper-containing 3" — Mecanismo #5, direção inversa, regulado por oxigênio:** este artigo não está entre as 9 PDBs do nosso levantamento (usa ZAG murino recombinante, não uma das estruturas cristalográficas do dataset), mas é o único achado funcional real pra glicosilação de ZAG identificado até agora. Descreve um novo parceiro de ligação de ZAG — **AOC3** (amino oxidase, ectoenzima), que ZAG inibe alostericamente (não-competitivo: Km constante, Vmax reduzida). ZAG murino tem 3 sítios de N-glicosilação (numeração própria com sequência líder: `123`, `190`, `254`). O experimento decisivo: ZAG produzido em HEK293 (glicosilação "normal", banda única) **inibe** AOC3; ZAG produzido em Expi293F (hiperglicosilado, banda difusa) **não inibe**. Crucial: removendo os 3 sítios (`Δ3-ZAG`), o potencial inibitório fica igual nos dois hosts — confirma que é a glicosilação **aberrante/hiper-**, não a ausência de glicano, que prejudica a função. Regulador novo: o mimético de hipóxia CoCl2 (estabiliza HIF1-α) normaliza o padrão hiperglicosilado do Expi293F de volta a banda única — via proposta: HIF1-α → PDK → inativa piruvato desidrogenase → menos acetil-CoA → menos UDP-GlcNAc (via da hexosamina) → glicanos mais simples.

**Conclusão ZAG (corrigida):** ao contrário do que eu disse antes, existe sim uma hipótese funcional testada — só que é sobre uma estrutura fora do nosso dataset de 9 PDBs (ZAG murino recombinante, não uma das cristalográficas). Nas 6 PDBs do nosso levantamento (soro humano nativo `1ZAG` + recombinantes `1T7W/X/Y/Z/80` de Delker et al.), a literatura direta ainda trata a glicosilação como obstáculo técnico de cristalografia (mutagênese `N89K`/`N92T` pra reduzir heterogeneidade) — isso continua valendo. Mas o mecanismo mais amplo (Romauch 2020) é: **modulação alostérica de uma interação proteína-proteína não relacionada a apresentação de antígeno (ZAG-AOC3), em direção inversa aos mecanismos vistos em MHC I/CD1 (mais glicano bem-processado = pior função, não melhor), regulada por disponibilidade de oxigênio via HIF1-α** — um input regulatório não visto em nenhum outro gene revisado até agora. Consistente com a localização estrutural que já tínhamos (todos os 3 sítios humanos fora do groove/hélice): a função não depende da cavidade de ligação do ligante, mas de uma superfície de interação proteica distinta (não localizada estruturalmente pelo artigo).

---

## FcRn — 2/27 estruturas glicosiladas (7.4%, a menor taxa do dataset), 1 único site nativo em humano

**Padrão estrutural:** só **2 das 27 estruturas de FcRn** têm glicosilação modelada — `6C99` e `9MI6` — a menor taxa de detecção entre todos os genes revisados até agora (EPCR 100%, CD1b 81%, ZAG 67%). Ambas no mesmo site (numeração própria `ASN99`), sempre `outside_groove_helices`, sempre glicano truncado (`NAG` isolado, categoria "NAG only (truncated)"). Representante: `6C99`.

**Por que só 1 site, e por que tão pouco detectado:** ao contrário dos genes anteriores (ZAG com 3-4 sites nativos, CD1 com 4-5), **a cadeia pesada humana de FcRn (FCGRT) tem nativamente só 1 site putativo de N-glicosilação** — bem documentado na literatura de revisão. Isso já limita o teto de detecção a 1 site por estrutura; a baixa taxa (2/27) provavelmente reflete falta de densidade eletrônica suficiente pra modelar esse único glicano na maioria das estruturas (comum em superfície/loop, não é incomum ficar sem sinal em resolução mais baixa ou em constructos deglicosilados pra cristalizar), não ausência real do glicano nessas outras 25.

### Checagem de literatura (2 artigos cobrindo as 2 PDBs + 1 review com a hipótese funcional)

| Achado | PDB(s) | Detalhe |
|---|---|---|
| ⚠️ Só menção técnica, sem detalhe estrutural | `6C99` (*PLoS Biol* 2018) | Ver abaixo |
| ❌ Não é sobre a glicosilação nativa de FcRn (é sobre o Fc do próprio anticorpo-droga) | `9MI6` (*mAbs* 2025) | Ver abaixo |
| ✅ **Hipótese funcional (tráfego/sorting), comparativa entre espécies** | — (review, não é uma das 27 PDBs) | Sand et al., *Front Immunol* 2015 — ver abaixo |

**`6C99` (Stoppler, Macpherson, Smith-Penzel et al., *PLoS Biol* 2018, DOI `10.1371/journal.pbio.2006192`) — FcRn expresso em células de inseto (*Trichoplusia ni*), 2.00 Å, artigo sobre ligação de molécula pequena via raio-X + RMN de 100 kHz MAS:** menciona a glicosilação só de passagem, no contexto do próprio método (a técnica de RMN funciona "even in their glycosylated form", destacando a robustez do método "especially in cases when glycosylation is crucial") — sem discutir localização do site, estrutura do glicano ou função biológica da N-glicosilação de FcRn em si.

**`9MI6` (Seth et al., *mAbs* 2025, DOI `10.1080/19420862.2025.2461191`) — estrutura de FcRn humano em complexo com o Fab do nipocalimab (anticorpo bloqueador de FcRn):** a discussão de "glicosilação" nesse artigo é sobre o **próprio anticorpo-droga** (nipocalimab é deliberadamente **aglicosilado** no seu domínio Fc — ausência de glicano em `N297` da IgG1 — pra evitar engajamento de receptores Fcγ/complemento e preservar seletividade), **não sobre a N-glicosilação nativa de FcRn**. Importante não confundir os dois: o `ASN99` que aparece no nosso dado é do FcRn (a molécula alvo), não do anticorpo.

**Sand et al. (review, *Front Immunol* 2015, DOI `10.3389/fimmu.2014.00682`, PMC `PMC4306297`) — aponta a referência primária:** o review documenta a diferença de número de sites entre espécies — *"the human HC contains only one putative N-glycosylation site (N102)"* vs. *"four sites in the mouse and rat ectodomains (N87, N104, N128, and N225)"* (nossa numeração `99` bate com `N102` humano, deslocamento de ~3 resíduos, mesmo padrão de offset já visto em ZAG/Hassan). Cita a referência **71** pra função de tráfego — busquei essa referência primária na lista do artigo (p. 16 do PDF): **Kuo TT, de Muinck E, Claypool SJ, Yoshida M, Nagaishi T, Aveson VG, et al. "N-glycan moieties in neonatal Fc receptor determine steady-state membrane distribution and directional transport of IgG." *J Biol Chem* (2009) 284(13):8292–300**, DOI `10.1074/jbc.M805877200`.

**Kuo et al. 2009 (via `glicosilacao-mhc-cd1-claude.md`, análise complementar feita em outra sessão, que já tinha o texto completo) — Mecanismo #6, sinal de tráfego/polaridade, não de ligação:** o experimento é de **"rodentização"** — adicionar os glicanos extras de rato ao FcRn humano (que nativamente só tem 1, em α2), testando cada posição isolada e a combinação completa (α1+α2+α3, 4 sítios totais como no rato):
1. **Não** conferiu ligação a IgG de camundongo — a especificidade de espécie não depende só do glicano.
2. **Sim** redistribuiu o FcRn humano pra superfície **apical** — mesmo **um único** glicano extra, em qualquer posição isolada (α1, α2 ou α3), já teve esse efeito, de forma acumulativa/dose-dependente, não sítio-específica.
3. Com a "rodentização completa" (4 glicanos), a direção predominante do transporte de IgG foi **revertida**: de basolateral→apical (WT humano) pra apical→basolateral — idêntica à do FcRn de rato nativo.

Mecanismo proposto: os N-glicanos atuam como **sinal de endereçamento apical** que antagoniza/sobrepõe o sinal basolateral já conhecido, codificado na cauda citoplasmática do FcRn. Hipótese especulativa dos autores (não testada no artigo): a ligação de IgG poderia "mascarar" o sinal apical do glicano, permitindo que o motivo basolateral domine temporariamente; a liberação do IgG em pH neutro na superfície basolateral reexporia o glicano, reativando o sinal apical — possível ciclo dependente do estado de ligação.

**Nuance adicional, de um mecanismo diferente e mais antigo — "carbohydrate handshake" (Vaughn & Bjorkman 1998, *Structure*; Martin et al. 2001):** ao contrário do mecanismo acumulativo/posição-independente de Kuo et al., esses artigos descrevem que o glicano em `Asn-128` (α2) do FcRn de **rato** faz contato **direto** com o Fc do IgG de rato — um "handshake" estrutural que estabiliza o complexo. Porém, no estudo de rodentização, adicionar esse mesmo glicano homólogo ao FcRn humano **não** conferiu ligação a IgG de camundongo — sugerindo que resíduos vizinhos não-glicosilados também são necessários pra esse efeito específico de ligação (pergunta em aberto no documento complementar, não resolvida).

**Conclusão FcRn (revisada):** é o gene com a menor taxa de detecção de glicosilação do dataset (2/27, consistente com só 1 site nativo em humano vs. 4 em roedor). As 2 estruturas do próprio dataset (`6C99`/`9MI6`) não têm discussão funcional própria sobre esse glicano, mas a literatura mais ampla (Kuo et al. 2009, achada via a referência 71 do review de Sand et al.) documenta um mecanismo funcional testado diretamente — **sinal de tráfego intracelular/polaridade de membrana** (redistribuição apical, acumulativo/dose-dependente, capaz de reverter a direção do transporte de IgG através do epitélio), **completamente independente da ligação ao ligante em si** (a afinidade/especificidade por IgG não muda com a adição/remoção desses glicanos). Isso é diferente de todos os outros mecanismos catalogados até agora: não é sensor alostérico (MHC I), não é superfície de reconhecimento fixa (CD1), não é bloqueio estérico (EPCR), não é modulação de interação proteica fora do groove (ZAG/AOC3) — é sobre **para onde a proteína vai na célula**, não sobre quão bem ela se liga ao seu ligante.

---

## MICA — 2/9 estruturas glicosiladas, mas com o único achado funcional direto e testado nas próprias PDBs do dataset (`Asn8`, alelo-específico)

**Padrão estrutural:** só **2 das 9 estruturas de MICA** têm glicosilação modelada — `8TLZ` (`ASN8`) e `8TM2` (`ASN8` + `ASN89`) — ambas `outside_groove_helices`. As outras 7 (`1HYR, 7FI5, 7FI6, 7FI7, 7FI8, 7FI9, 8TM0`) sem NAG covalente modelado. `8TLZ` tem glicano "High-mannose/branched"; os outros 2 sites, "NAG only (truncated)". Representante do gene: `8TM2`.

### Checagem de literatura (1 artigo cobrindo diretamente o site `Asn8` do nosso dado)

| Achado | Site | Detalhe |
|---|---|---|
| ✅ **Função testada diretamente, alelo-específica** | `ASN8` | Mellergaard et al., *J Biol Chem* 2014 — ver abaixo |
| ❓ Não investigado nesse artigo nem em outro achado | `ASN89` | Sem literatura encontrada até agora |

**Mellergaard, Skovbakke, Schneider, Lauridsen, Andresen, Jensen & Skov, *J Biol Chem* 2014, 289(29):20078-91, DOI `10.1074/jbc.M114.573238` — *"N-Glycosylation of Asparagine 8 Regulates Surface Expression of MICA Alleles Dependent on Threonine 24"*:** bate exatamente com o `ASN8` que aparece em `8TLZ`/`8TM2` no nosso dado — o único achado funcional testado diretamente pra glicosilação de MICA (não é uma hipótese de review, nem menção técnica de cristalografia).

- **Achado central, dependência alélica:** o efeito de glicosilar `Asn8` na expressão de superfície de MICA depende de um **segundo resíduo polimórfico**, `Thr24`. Em `MICA018` (tem `Thr24`), mutar `Asn8` (`N8Q`) causa **abrogação quase total** da expressão de superfície. Em `MICA008` (tem `Ala24` em vez de `Thr24`), mutar `Asn8` — ou até os 4 sites de N-glicosilação juntos — **não afeta** a expressão de superfície.
- **Não é defeito de dobramento:** o duplo mutante `N8Q/T24A` restaura completamente a expressão de superfície de `MICA018` — a glicosilação em `Asn8` não é estruturalmente necessária pra montar a proteína, o problema é outro.
- **Mecanismo proposto — checkpoint de controle de qualidade dependente de tráfego:** *"the channels containing Thr24 in the bottom can bind an unknown protein that retains MICA until proper N-glycosylation has occurred at position Asn8. The T24A substitution abrogates this regulatory mechanism"* — ou seja, um canal estrutural com `Thr24` no fundo provavelmente liga uma proteína (chaperona?) ainda não identificada, que retém MICA intracelularmente até `Asn8` estar glicosilado; sem `Thr24` (`T24A`), esse checkpoint é eliminado e a proteína sai mesmo sem a glicosilação.
- **Consequência funcional a jusante:** *"The N8Q mutation decreased the cytolytic killing of Granta cells transfected with the MICA018 construct"* — o defeito de tráfego se traduz em menos ativação de NK via NKG2D. Também notam que *"N-glycosylation is not a necessity for the interaction with NKG2D but does influence the binding"* — não é obrigatória pra ligar NKG2D, mas influencia a afinidade.
- Os autores mencionam que vários alelos de MICA (`*001, *012, *018, *060, *061`) têm `Thr24`, sugerindo que esse mecanismo de checkpoint não é exclusivo de `MICA018`, mas comum a um subgrupo de alelos.

**Conclusão MICA:** é o gene com a **taxa de detecção mais baixa entre os que já têm literatura funcional** (2/9, empatado perto de FcRn 2/27), mas paradoxalmente é o único, até agora, com um mecanismo funcional testado **diretamente no site que aparece nas nossas próprias PDBs** (`Asn8`), não numa estrutura/organismo fora do dataset (como ZAG/AOC3, murino) nem só citado por review (como FcRn/Kuo). É também um **sétimo mecanismo**, distinto de todos os anteriores: **controle de qualidade de tráfego condicional a um segundo resíduo polimórfico** (`Thr24`) — não universal ao gene inteiro, mas dependente de qual alelo de MICA está sendo expresso. `ASN89` continua sem literatura encontrada.

---

## ULBP — 1/3 estruturas glicosiladas, só menção técnica

**Padrão estrutural:** só `8RWB` das 3 PDBs de ULBP no dataset (`1KCG, 4S0U, 8RWB`) tem glicosilação modelada — **2 sites**: `ASN54` (**dentro de `helix1(alpha1)`** — diferente de todos os genes vistos até agora, ZAG/FcRn/MICA tinham tudo `outside_groove_helices`) e `ASN40` (`outside_groove_helices`). Ambos NAG truncado. Representante do gene: `8RWB`.

### Checagem de literatura (1 artigo cobrindo a PDB do dado)

**`8RWB` (Benjamin, Jarret, Bharill et al., *Cancer Res Commun* 2025, DOI `10.1158/2767-9764.CRC-24-0478`) — cristal de ULBP6 em complexo com o Fab do anticorpo bloqueador `23ME-01473`, 2.3 Å:** o artigo é sobre o mecanismo do anticorpo terapêutico (restaura morte por NK via NKG2D + FcγRIIIa), não sobre a N-glicosilação nativa de ULBP6. A glicosilação é mencionada só de passagem — os autores identificam glicano em `N68`/`N82` (numeração própria de `ULBP6-02`, provavelmente com peptídeo sinal/tag incluído — nossa numeração `40`/`54` bate com um deslocamento de ~28, consistente internamente já que a diferença entre os 2 sites é a mesma, `14`, nos dois esquemas de numeração) — atribuída a "likely due to the mammalian expression system used in the study", sem discussão funcional/biológica.

**Conclusão ULBP:** sem hipótese funcional testada na literatura encontrada — mesmo padrão de "obstáculo/efeito colateral técnico" de CD1a/ZAG, mas aqui nem chega a ser mutagênese deliberada, só uma observação de que a expressão em célula de mamífero produz glicosilação. O achado estrutural mais notável é que `ASN54` cai **dentro de `helix1`** — primeiro caso, entre os genes com glicosilação já mapeada, de um site dentro do corpo de uma hélice do groove (CD1a também tinha, mas em α1; aqui é o mesmo padrão geométrico, sem função testada).

---

## 2L — proteína viral (poxvírus), não um gene MHC-like celular — achado central: glicosilação como bloqueio estérico à β2m, análogo a EPCR

**Nota de escopo:** `2L` no nosso dataset não é uma proteína humana/celular — é uma proteína do **vírus Yaba-like disease** (poxvírus), estruturalmente homóloga a MHC classe I mas funcionando como um **inibidor de TNFα** secretado pelo vírus (mimetismo estrutural pra sequestrar a citocina do hospedeiro). Só 1 PDB no dataset inteiro: `3IT8`.

**Padrão estrutural:** `3IT8` tem **3 sites** de N-glicosilação: `ASN6` (`outside_groove_helices`), `ASN52` e `ASN83` (ambos **dentro de `helix1(alpha1)`** — mesmo padrão geométrico incomum que vimos em ULBP). Representante do gene (único membro): `3IT8`.

### Checagem de literatura (1 artigo, cobre a única PDB do dado — com achado funcional real pro site `Asn6`)

**`3IT8` (Yang, West Jr. & Bjorkman, *Nat Struct Mol Biol* 2009, DOI `10.1038/nsmb.1683`, PMC `PMC2819277`) — *"Crystal structure of TNFα complexed with a poxvirus MHC-related TNF binding protein"*:** 2L tem fold tipo MHC classe I mas **sem sulco de ligação de peptídeo e sem β2-microglobulina** (mesma característica de ZAG). A estrutura 2L-TNFα (2.8 Å) revela 3 moléculas de 2L por trímero de TNFα, com o sítio de ligação de 2L sobrepondo o sítio de ligação do receptor de TNF do hospedeiro — explicando como 2L inibe a interação TNFα-TNFR.

- **Achado funcional direto pra `ASN6`:** *"N-linked glycosylation at Asn6 under the 2L α1-α2 platform would prevent the canonical β2m interaction"* — o glicano em `Asn6`, posicionado embaixo da plataforma α1-α2, é proposto como o que **impede fisicamente a associação com β2m** (mesmo mecanismo de bloqueio estérico já visto em EPCR, com a diferença de que aqui é uma proteína viral, não um receptor celular). Essa ausência de β2m permite que o domínio α3 se reposicione mais perto da hélice α2, criando uma interface maior de ligação com TNFα — ou seja, a glicosilação em `Asn6` é indiretamente responsável por **habilitar a própria função inibitória de TNFα** de 2L, ao liberar o α3 da restrição conformacional imposta pela associação com β2m.
- O artigo nota que o resíduo correspondente em **MICA** (proteína não-ligante de β2m, sugerida como possível origem evolutiva de 2L) também é glicosilado — um paralelo direto com o gene MICA que já revisamos nesse dataset (embora o site que documentamos pra MICA, `Asn8`, e sua função — checkpoint de tráfego dependente de `Thr24` — sejam de um mecanismo diferente do bloqueio estérico à β2m).
- `ASN52`/`ASN83` (dentro de `helix1`) **não são discutidos** no artigo — sem função atribuída.

**Conclusão 2L:** é o **segundo caso** (depois de EPCR) de bloqueio estérico à associação com β2m mediado por glicosilação — e o único onde esse mecanismo tem uma consequência funcional a jusante explicitamente conectada (habilitar o reposicionamento de α3 que amplia a interface de ligação a TNFα, o mecanismo central de inibição viral). Reforça que esse "mecanismo #4" (bloqueio estérico) não é exclusivo de EPCR — aparece em pelo menos 2 membros distantes da superfamília MHC-like, um celular (EPCR) e um viral (2L), ambos caracterizados por NÃO usarem β2m.

---

## CD1e — 1/1 estrutura no dataset, mas o glicano encontrado é resíduo técnico de deglicosilação, não glicosilação nativa completa

**Padrão estrutural:** `3S6C` é a **única PDB de CD1e no dataset inteiro** (`gene_totals.json: "CD1e": 1`) — logo 100% de detecção, mas sem base de comparação dentro do gene. 1 site: `ASN114` (`outside_groove_helices`), glicano fucosilado (`NAG-FUC`, categoria "Fucosylated" — único caso fucosilado isolado do dataset, fora do padrão high-mannose/branched ou NAG truncado dos outros genes). Representante do gene (único membro): `3S6C`.

### Checagem de literatura (1 artigo, cobre a única PDB do dado)

**`3S6C` (Garcia-Alles, Giacometti, Versluis, Maveyraud, de Paepe, Guiard, Tranier, Gilleron, Prandi, Hanau, Heck, Mori, De Libero, Puzo, Mourey & de la Salle, *PNAS* 2011, 108(32):13230-5, DOI `10.1073/pnas.1105627108`) — *"Crystal structure of human CD1e reveals a groove suited for lipid-exchange processes"*, 2.90 Å:** CD1e é a única proteína CD1 humana que existe em forma **solúvel** (não ligada à membrana) em endossomos tardios de células dendríticas, onde facilita o processamento de antígenos glicolipídicos que depois são reconhecidos por células T restritas a CD1b — não apresenta antígeno diretamente a TCR como os outros CD1.

- **A proteína cristalizada foi deliberadamente deglicosilada por completo:** *"Fully deglycosylated scCD1e, prepared by sequential treatment with exo- and endoglycosidases, was also found to interact with di- and triacylated lipids"* — e foi essa forma deglicosilada que efetivamente cristalizou: *"Fully deglycosylated scCD1e could be crystallized and its structure solved to a resolution of 2.90 Å"*. Mesmo padrão de obstáculo técnico já visto em CD1a/CD1b/CD1c/ZAG/ULBP, mas mais extremo aqui — não é mutagênese nem desmanosilação parcial, é deglicosilação enzimática completa antes de tentar cristalizar.
- **Sem efeito na função de ligação:** os autores compararam a forma recombinante padrão (`rsCD1e-2`) com a totalmente deglicosilada (`scCD1e`) e encontraram propriedades de ligação a lipídeos di- e triacilados equivalentes — a glicosilação não afeta a capacidade de troca lipídica, a função central de CD1e.
- **Nenhuma função biológica proposta** pro(s) glicano(s) nativo(s) — o artigo não discute Asn específicos, estrutura do glicano nem papel funcional; trata glicosilação puramente como variável técnica a ser removida.
- **Por que `3S6C` ainda tem um glicano modelado, então:** o próprio mecanismo bioquímico do tratamento explica isso — endoglicosidases tipo Endo H cortam entre os 2 `GlcNAc` do núcleo quitobiose do N-glicano, deixando **1 `GlcNAc` preso ao Asn**; se esse `GlcNAc` estava fucosilado (fucosilação central, comum em glicanos maduros), a fucose permanece junto. O `NAG-FUC` isolado que vemos em `ASN114` é exatamente esse "coto" residual esperado após deglicosilação por endoglicosidase — não um glicano nativo completo que escapou do tratamento, e não uma observação nova além do que o método do próprio artigo já implica.

**Conclusão CD1e:** nenhuma função biológica testada ou proposta pra glicosilação de CD1e — é o caso mais extremo de "obstáculo técnico" entre todos os genes revisados (a única estrutura do gene inteiro no dataset é justamente a versão deglicosilada de propósito pra cristalizar, e o glicano residual que aparece em `3S6C` é resíduo bioquímico esperado do método de deglicosilação, não glicosilação nativa preservada).

---
