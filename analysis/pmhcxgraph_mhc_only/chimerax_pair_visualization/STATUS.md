# Status da análise pmhcxgraph pairwise (ChimeraX) — última atualização 2026-09-04

Ponto de entrada pra retomar essa análise numa sessão nova (Claude ou ChimeraX).
Ler isso primeiro, depois `renders_log.md` (histórico completo de pares/PNGs/gotchas)
e os `findings_*.md` dentro de `analysis/` (conclusões por par já fechado).

## O que é essa análise

Visualização + análise dos contatos conservados do grafo pairwise MHCXGraph
(class-based, `output-pairwise-representatives/PAIRWISE/*/graph_representatives-pairwise_*.json`)
sobre as estruturas completas (`step9/pdb/5_mhc_complex`), com foco especial em
saber se os resíduos "conservados entre duas MHCs" (segundo o grafo) de fato
tocam o binder (TCR/anticorpo/receptor) de cada uma.

## Scripts (o que cada um faz e quando usar)

- **`view_pair_contacts.py`** (pasta atual) — script base. Um par de estruturas,
  resíduos destacados numa cor só (`byhetero`), via `SELECTED_COMP_FRAMES`
  explícito ou filtro genérico `MIN_COMP`/`MIN_FRAME`. Tem `SAVED_VIEWS`/
  `ACTIVE_VIEW` (orientação de câmera compartilhada entre pares), aliases
  `savehi`/`getview`/`labelson`/`labelsoff`/`binderon`/`binderoff`.
- **`analysis/view_pair_frame_colors.py`** — igual ao base, mas cada
  combinação (componente, frame) que passa no filtro ganha cor própria (não
  uma cor só) — pra distinguir de qual grupo vem cada resíduo destacado.
- **`analysis/check_tcr_contacts.py`** — python puro (SEM ChimeraX). Reporta
  em texto, pra cada resíduo destacado, se tem contato all-atom (cutoff 5 Å)
  com o binder/TCR daquela estrutura. Usar pra validar números antes de
  desenhar no ChimeraX.
- **`analysis/view_tcr_contacts.py`** — o mais completo: cor por comp/frame +
  linha tracejada (`distance`) só entre pares de átomos com contato real
  (≤5 Å), residuo do TCR envolvido também vira stick/label. Aliases extras:
  `contactson`/`contactsoff`.

## Gotcha crítico (já corrigido, mas relevante pra qualquer par novo)

A cadeia da MHC no `5_mhc_complex` **não é sempre "A"** (só no `mhc_only`/json
do grafo ela é sempre "A"). Ex: em `24ST` a MHC de fato é a cadeia A, mas a
coluna `chain` do `step9_annotations.csv` diz "C" (que na verdade é a TCR
beta) — **não confiar nessa coluna do csv**. Todos os scripts acima já
resolvem isso certo via `find_mhc_chain()` (compara sequência via CA contra
o `mhc_only`, que é confiável). Ver detalhe completo em `renders_log.md`.

## Pares já fechados (visualização + achados documentados)

- `1T7V_ZAG vs 1W0V_HLA-B` — primeiro par, sem binder em nenhum lado (1T7V só
  tem ligante PEG, não peptídeo real).
- `1DE4_HFE vs 5VGD_HLA-C` e `1DE4_HFE vs 1T7V_ZAG` — 1DE4 tem binder TfR
  (receptor de transferrina, não é TCR).
- `1XR8_HLA-B vs 4PJA_MR1` — 4PJA tem TCR MAIT. Pendente: outros frames e
  aprofundar a interação com o TCR (nunca foi feito o cálculo de contato
  nesse par especificamente, só no 24ST/4PJA abaixo).
- **`24ST_HLA-B vs 4PJA_MR1` — o mais completo, com contato TCR calculado e
  documentado em `analysis/findings_24st_4pja_tcr_contacts.md`.** Achado
  principal: só 1 "nó" do grafo (par de resíduos alinhados) tem contato dos
  DOIS lados com o TCR ao mesmo tempo (`GLU162` 24ST ↔ `GLU161` 4PJA); todo o
  resto do contato é assimétrico (só um lado toca o TCR).
- `24ST_HLA-B vs 3D2U_UL18` — comp2 frame1 (4 nós) plotado: `GLU75-GLU83`,
  `GLN71-GLN79`, `GLN69-GLN76`, `ILE65-ILE73` (24ST-3D2U). `GLU75` do 24ST
  NÃO toca o TCR 14D7 (7,16 Å, sem contato — mesmo resíduo já checado no par
  exploratório 24ST/3HUJ); o componente principal (comp0, 10 nós) também não
  inclui `THR72`, o único resíduo do 24ST que de fato toca o TCR.

**São esses 3 pares (`24ST vs 4PJA`, `1XR8 vs 4PJA`, `24ST vs 3D2U`) que vão
pra análise do artigo (confirmado pelo usuário, 2026-09-04) — não os 4 pares
CD1-EPCR (`epcr_cd1{a,b,c,d}.png`, gerados em lote via
`view_cd1_epcr_batch.py`), que ficam como exploração à parte, fora do
conjunto oficial por enquanto.**

## Próximos candidatos sugeridos (2026-09-03, ainda não escolhidos/confirmados com o usuário)

Ranking por `ratio_total_prot_comp` (similaridade estrutural do grafo),
excluindo comparações HLA-vs-HLA e dentro-da-mesma-família (MIC-vs-MIC,
CD1-vs-CD1) por serem "parecidos demais" pra ser interessante:

| Par | Ratio | Por que | Tem binder? |
|---|---|---|---|
| `4V3D_EPCR vs 7YG3_HLA-B` | 0.375 | família nova (EPCR) | não |
| `4V3D_EPCR vs 9D74_HLA-B` | 0.367 | EPCR + **9D74 tem Fab anti-MHC-I** | sim (Fab, 9D74) |
| `4V3D_EPCR vs 9RWI_HLA-G` | 0.365 | EPCR vs HLA Class Ib | não |
| `1T7V_ZAG vs 24ST_HLA-B` | 0.363 | mesmo TCR 14D7 já caracterizado, parceiro novo (ZAG) | sim (TCR, 24ST) |
| `5T70_HLA-B vs 7KP0_CD1a` | 0.327 | **5T70 tem KIR3DL1** (receptor de NK, tipo de binder novo) | sim (KIR3DL1, 5T70) |
| `4PJA_MR1 vs 9EK4_HLA-B` / `7S8A_HLA-B` / `6IEX_HLA-B` | 0.26–0.34 | mais parceiros MR1 (variar o lado HLA-B) | sim (TCR MAIT, 4PJA) |
| `4V3D_EPCR vs 9OHT_CD1c` | 0.286 | EPCR vs CD1c | não |
| `9OHT_CD1c vs 9RWI_HLA-G` | 0.276 | CD1c vs HLA-G | não |

Ainda não cruzamos essa lista com os pares que o usuário já tinha em mente —
próximo passo ao retomar a sessão.

## Onde olhar mais

- `renders_log.md` (pasta atual) — histórico completo de pares configurados,
  PNGs salvos (`savehi`), gotchas.
- `analysis/findings_*.md` — conclusões por par já fechado.
- `analysis/renders/` e `renders/` — PNGs salvos.
