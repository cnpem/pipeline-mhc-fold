# CD1 vs HLA — similaridade dos hotspots de contato com TCR

**Status: PENDENTE DE ANÁLISE MAIS APROFUNDADA.** Resultado exploratório gerado
em 2026-09-22, respondendo à pergunta "tem algum CD1 que tenha contatos
semelhantes aos HLAs?" — não foi revisado/validado pelo usuário ainda, nem
teve significância estatística avaliada. Não citar como conclusão fechada.

## Pergunta

Dado o mapa de frequência de contato TCR↔MHC já calculado para os 4 genes CD1
(`tcr_cd1_contact_frequency_combined.png`) e para os 4 genes HLA com TCR
ligado (`hla_tcr_contact_frequency_combined.png`), existe algum gene CD1 cujo
padrão de resíduos de contato com o TCR se pareça com o de algum gene HLA?

## Método

1. Resíduos de contato = qualquer átomo do TCR a ≤4 Å de qualquer átomo do
   MHC (mesmo critério do step7 do pipeline), por estrutura, já calculados
   nas duas rodadas anteriores (ver `data/tcr_cd1_interface_summary.csv` e
   `data/hla_tcr_interface_summary.csv`).
2. **Problema:** número de resíduo bruto não é comparável entre CD1 e HLA —
   a identidade de sequência entre as duas famílias é baixa o bastante pra
   que "resíduo 65" no CD1a e "resíduo 65" no HLA-A não sejam
   necessariamente a mesma posição estrutural.
3. **Solução:** cada estrutura representante (uma por gene, mesma escolhida
   nos plots anteriores) foi alinhada via **TMalign** contra a mesma
   referência fixa do projeto (`3H7B`, `helices/current/get_mhc_helices_alignment_based.py`),
   e o bloco de alinhamento resíduo-a-resíduo do TMalign foi usado pra
   mapear cada posição de contato pro referencial comum de numeração do
   `3H7B` (mesma lógica da "Opção A" já usada no método `alignment_based`
   de detecção de hélice — sem cutoff de distância arbitrário).
4. **Hotspot** = posição (já no referencial `3H7B`) com frequência de
   contato ≥30% das estruturas TCR-ligadas daquele gene.
5. Comparação: índice de Jaccard (interseção/união dos conjuntos de
   hotspots) entre cada par CD1×HLA.
6. Genes CD1 usados: CD1a, CD1b, CD1c, CD1d (só as estruturas αβ — o caso γδ
   `4LHU`/CD1d foi excluído, mesma decisão da rodada anterior). Genes HLA:
   HLA-A, HLA-B, HLA-C, HLA-E (só αβ — os 2 casos δβ, `5XOV`/`5XOT`, também
   excluídos). Representantes por gene: `4X6C` (CD1a), `8ZOX` (CD1b),
   `6C09` (CD1c), `8SGM` (CD1d), `9GV7` (HLA-A), `4MJI` (HLA-B), `9HLJ`
   (HLA-C), `5W1W` (HLA-E) — mesmos da rodada de plots anterior.

Script usado (não salvo permanentemente, reconstrução rápida se necessário):
TMalign de cada representante contra `1_mhc_only/3h7b_mhc_groove.pdb`,
parse do bloco de 3 linhas (seq_alvo/marcador/seq_ref) pra montar o dict
`resnum_alvo -> resnum_3h7b`.

## Resultado

Hotspots por gene (frequência ≥30%, já no referencial `3H7B`):

| Gene | n estruturas | nº hotspots | posições (3H7B) |
|---|---|---|---|
| CD1a | 4 | 16 | 17, 59, 62, 65, 66, 69, 73, 150, 152, 154, 155, 157, 158, 162, 163, 166 |
| CD1b | 4 | 15 | 66, 68, 72, 73, 76, 77, 80, 81, 150, 152, 153, 154, 155, 156, 158 |
| CD1c | 1 | 19 | 59, 62, 63, 65, 66, 69, 72, 73, 76, 77, 150, 151, 152, 154, 155, 157, 158, 163, 166 |
| CD1d | 13 | 15 | 63, 75, 76, 77, 78, 79, 80, 82, 83, 85, 86, 148, 149, 151, 163 |
| HLA-A | 147 | 17 | 62, 65, 66, 68, 69, 72, 73, 75, 76, 150, 151, 154, 155, 158, 159, 163, 166 |
| HLA-B | 49 | 20 | 62, 65, 66, 68, 69, 72, 73, 76, 146, 149, 150, 151, 152, 154, 155, 157, 158, 159, 162, 163 |
| HLA-C | 6 | 20 | 60, 61, 64, 65, 67, 68, 75, 78, 79, 145, 149, 150, 151, 153, 154, 155, 156, 162, 165, 168 |
| HLA-E | 14 | 24 | 63, 65, 66, 69, 70, 72, 73, 74, 75, 76, 79, 80, 146, 149, 150, 151, 152, 154, 155, 156, 158, 159, 162, 163 |

Jaccard (overlap de hotspots) CD1 × HLA:

| CD1 \ HLA | HLA-A | HLA-B | HLA-C | HLA-E |
|---|---|---|---|---|
| **CD1a** | 0.50 | **0.57** | 0.16 | 0.38 |
| **CD1b** | 0.39 | 0.40 | 0.21 | 0.39 |
| **CD1c** | **0.64** | 0.62 | 0.15 | 0.48 |
| **CD1d** | 0.14 | 0.13 | 0.17 | 0.26 |

## Leitura preliminar (não validada)

- **CD1c e CD1a são os que mais se aproximam do footprint HLA-A/HLA-B**
  (Jaccard 0.50–0.64), compartilhando boa parte dos pontos de contato em
  torno de ~62–76 (hélice α1) e ~150–166 (hélice α2) — a diagonal clássica
  de TCR αβ convencional sobre pMHC.
- **CD1d é o mais divergente de todos os HLAs** (Jaccard 0.13–0.26),
  compatível com a geometria de encaixe diferente já descrita na literatura
  para TCR de NKT (iNKT/semi-invariante) sobre CD1d, versus TCR convencional
  sobre HLA.
- **HLA-C é o gene HLA mais isolado** (Jaccard baixo com qualquer CD1,
  0.15–0.21) — mas com só 6 estruturas, pode ser ruído amostral em vez de
  sinal biológico real.

## Pendências / próximos passos

- Validar com o usuário se a leitura acima faz sentido biologicamente antes
  de citar em qualquer lugar definitivo (artigo, apresentação).
- Threshold de hotspot (30%) foi escolha arbitrária — testar sensibilidade
  do ranking a outros cortes (ex: 20%, 40%, top-N residues em vez de
  frequência).
- HLA-C (n=6) e CD1c (n=1) têm amostra pequena — qualquer conclusão
  envolvendo esses dois genes deve ser tratada com cautela.
- Não foi feito teste de significância estatística do overlap (ex:
  permutação/shuffle dos hotspots pra ver se o Jaccard observado é maior do
  que o esperado ao acaso).
- **Visualização gerada em 2026-09-24: `cd1c_vs_hla_hotspot_overlap.png`**
  (nesta pasta) — CD1c (`6C09`), HLA-A (`9GV7`) e HLA-B (`4MJI`) lado a lado,
  mesma orientação (`3H7B`), hotspots coloridos por categoria de overlap
  (compartilhado com os 2 HLA / só 1 HLA / próprio do gene / não-hotspot).
  Confirma visualmente o Jaccard alto: 13 das 19 posições hotspot do CD1c
  (68%) caem exatamente na mesma faixa das duas hélices em HLA-A e HLA-B.
  Dados da categorização em `data/hotspots_3h7b.json` (hotspots por gene,
  já no referencial 3H7B) e `data/cd1c_hla_overlap_categories.json`
  (resíduos por categoria, numeração própria de cada estrutura
  representante).
- Também explorada, à parte, a métrica de similaridade estrutural de grafo
  do **pmhcxgraph** pro mesmo par: `9OHT_CD1c` (representante gene-level de
  CD1c) vs `6V2Q_HLA-B` (representante gene-level de HLA-B) deu distância
  0.9184 (bem dissimilar) — **oposto** do Jaccard de hotspot TCR. Mas
  `9OHT_CD1c` vs `9D74_HLA-B` (o HLA-B que o próprio screening do pmhcxgraph
  já tinha elegido como "melhor cobertura" pra CD1c) deu distância 0.78,
  bem mais parecido — 6º mais próximo de CD1c entre 39 comparações na rede
  class-based. Ou seja: a arquitetura geral do groove (pmhcxgraph) e o
  footprint específico de contato TCR (nossa análise) não concordam
  necessariamente pra o representante "padrão" de cada gene, mas concordam
  bem quando se troca o representante HLA-B pelo `9D74`. Render exploratório
  desse par salvo em
  `../pmhcxgraph_mhc_only/chimerax_pair_visualization/renders/9d74_hla-b_vs_9oht_cd1c.png`
  (sem match de conteúdo biológico relevante além da similaridade de grafo
  em si — nenhum dos dois lados tem TCR nesse par específico).
- Não inclui MR1 nem outras famílias MHC-like (EPCR, ZAG, FcRn, etc.) — só
  CD1 vs HLA, porque foi o que foi perguntado. Poderia estender a mesma
  lógica se fizer sentido.

## Extensão: MR1 (2026-09-24)

Mesma lógica aplicada ao MR1 (representante `4PJA`, único gene da classe,
70 estruturas MR1+TCR no dataset total — ver seção de contatos abaixo).
**Diferença de critério a notar**: essa rodada de MR1 usa cutoff **4 Å**
(igual ao CD1/HLA acima, corrigido — a primeira tentativa desta sessão tinha
usado 5 Å e numeração própria sem mapear pro 3H7B, descartada por
inconsistência com o método já estabelecido aqui).

- Hotspots MR1 (≥30%, referencial 3H7B): **43, 72, 73, 159, 162, 163, 167**
  (só 7 posições — bem menos que CD1/HLA, 15-24 cada).
- Jaccard MR1 × HLA/CD1 (baixo em geral, footprint do MR1 mais restrito):
  HLA-B 0.23, HLA-A 0.20, HLA-E 0.19, CD1a 0.15, CD1c 0.13, CD1b 0.10,
  CD1d 0.05, HLA-C 0.04. Posições compartilhadas com quase todos:
  **72, 73, 163** (parte do "core" 3H7B ~62-76/150-166 já visto em CD1/HLA).
- Dados: `data/mr1_gene_contact_freq.json` (freq bruta, numeração própria do
  4PJA), `data/mr1_tcr_interface_summary.csv` (1355 linhas, 70 estruturas),
  mapeamento `4PJA`→3H7B adicionado em `data/gene_to_3h7b_mapping.json`,
  hotspot adicionado em `data/hotspots_3h7b.json`.
- **Plot final (2026-09-24, mesmo estilo de `hla_tcr_contact_frequency_combined.png`/
  `tcr_cd1_contact_frequency_combined.png`):** `mr1_tcr_contact_frequency_combined.png`
  — representante `4PJA` (`1_mhc_only`, sem TCR/ligante no frame), alinhado
  via matchmaker contra `3H7B` e renderizado com a MESMA câmera fixa
  (`view_2026-09-10`, de `render_mhc_classes_chimerax.py`) e o mesmo estilo
  de cartoon (`modeHelix`, largura 2.5/espessura 1) usados nos outros PNGs
  desta pasta — só as hélices coloridas por fração de contato (0-1, paleta
  `YlOrRd`), resto da estrutura em branco. Render bruto do ChimeraX em
  `mr1_4pja_groove_render.png` (script `render_mr1_groove_freq.py`);
  composição final (título/legenda/colorbar) via `compose_mr1_combined.py`
  (matplotlib). `.defattr` em `data/mr1_4pja_tcrfreq_helixonly.defattr`
  (frequência restrita a `helix1_start-helix2_end` do 4PJA, `50-85`/`133-176`,
  de `helices/current/pdb_helix_info_alignment_based.csv`).
- **Não validado pelo usuário ainda** — mesmo status de pendência do restante
  deste arquivo (leitura preliminar, threshold 30% arbitrário, sem teste de
  significância).

## Dados de apoio (nesta pasta)

- `data/tcr_cd1_interface_summary.csv` — contato resíduo-a-resíduo, 23
  estruturas CD1+TCR (numeração própria de cada PDB, não normalizada).
- `data/hla_tcr_interface_summary.csv` — idem, 218 estruturas HLA+TCR.
- `data/cd1_gene_contact_freq.json` / `data/hla_gene_contact_freq.json` —
  frequência de contato agregada por gene (numeração própria de cada
  estrutura representante), a mesma usada nos PNGs de frequência.
- `data/gene_to_3h7b_mapping.json` — mapeamento resíduo-a-resíduo (TMalign)
  de cada representante pro referencial `3H7B`, usado pra gerar a tabela
  de hotspots acima.
