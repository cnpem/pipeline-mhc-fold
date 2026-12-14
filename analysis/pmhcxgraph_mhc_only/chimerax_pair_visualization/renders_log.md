# Log de renders — pmhcxgraph pairwise class-based

Mapa `nome do png salvo com savehi` -> par de estruturas analisado (`view_pair_contacts.py`).

| PNG (`renders/`) | Par (STRUCT1_vs_STRUCT2) | Notas |
|---|---|---|
| zag-hlaB.png | 1T7V_ZAG vs 1W0V_HLA-B | selecao generica comp>0/frame>0 |
| (pendente) | 1T7V_ZAG vs 1W0V_HLA-B | selecao explicita `SELECTED_COMP_FRAMES = {2: [1], 3: [1, 2, 3], 4: [1]}` (script `view_pair_contacts.py`) -- so componente2 frame1, componente3 frames1/2/3, componente4 frame1 |
| (pendente) | 1XR8_HLA-B vs 4PJA_MR1 | selecao explicita `SELECTED_COMP_FRAMES = {1: [1], 5: [1]}` -- comp1 frame1 + comp5 frame1. 4PJA tem binder TCR MAIT (cadeias C/D) alem do ligante (cadeia E, metabolito 2LJ). **OBS: pesquisar mais sobre outros frames desse par e sobre a interacao com o TCR** |
| (pendente) | 24ST_HLA-B vs 4PJA_MR1 | selecao explicita `SELECTED_COMP_FRAMES = {1: [1, 2], 3: [1]}` -- comp1 frames1/2 + comp3 frame1. 24ST tem binder TCR 14D7 (cadeias B/A = beta/alfa, MHC de fato na cadeia **A** do 5_mhc_complex -- ver gotcha abaixo); 4PJA tem binder TCR MAIT (cadeias C/D) |
| epcr_cd1b.png | 4V3D_EPCR vs 6D64_CD1b | selecao generica comp>0/frame>0 (via `view_cd1_epcr_batch.py`, mesma pasta) -- menor cobertura dos 4 pares CD1-EPCR (7,8%) |
| epcr_cd1d.png | 4V3D_EPCR vs 6V7Y_CD1d | selecao generica comp>0/frame>0 (via `view_cd1_epcr_batch.py`) -- 22,8% cobertura, 4 componentes |
| epcr_cd1a.png | 4V3D_EPCR vs 7KP0_CD1a | selecao generica comp>0/frame>0 (via `view_cd1_epcr_batch.py`) -- 16,5% cobertura, 2 componentes |
| epcr_cd1c.png | 4V3D_EPCR vs 9OHT_CD1c | selecao generica comp>0/frame>0 (via `view_cd1_epcr_batch.py`) -- maior cobertura dos 4 (31,6%), 5 componentes. Nenhum dos 4 pares CD1-EPCR tem TCR (4V3D tem binder, mas e o dominio CIDRa do PfEMP1, ligante de malaria -- ver `_struct.title` de `step2/pdb/1_assemblies/4v3d-assembly1.cif`) |
| (pendente) | 24ST_HLA-B vs 3D2U_UL18 | selecao explicita `SELECTED_COMP_FRAMES = {2: [1]}` -- so comp2 frame1 (4 nos): `GLU75-GLU83`, `GLN71-GLN79`, `GLN69-GLN76`, `ILE65-ILE73` (24ST-3D2U). 24ST tem TCR 14D7 (ja caracterizado no par 24ST/4PJA); `GLU75` NAO toca o TCR nesse caso (7,16 A, sem contato -- ver achado 2026-09-04 no par exploratorio 24ST/3HUJ, mesmo residuo). Componente principal (comp0, 10 nos, 15,8% cobertura) tambem nao inclui `THR72`, o unico residuo do 24ST que toca o TCR |
| (pendente) | 3D2U_UL18 vs 6D64_CD1b | selecao generica comp>0/frame>0 -- comp0 = 16 nos, 23,4% cobertura, + 3 componentes extras de 4 nos cada. Nenhum dos dois tem binder |
| (pendente) | 1HYR_MICA vs 9EK4_HLA-B | selecao generica comp>0/frame>0 -- comp0 = 12 nos, 21,6% cobertura, + 3 componentes extras. 1HYR tem binder **NKG2D** (receptor de celulas NK, tipo de binder novo -- `_struct.title` de `step2/pdb/1_assemblies/1hyr-assembly1.cif`); 9EK4 sem binder. **Pendente: checar contato NKG2D com os residuos destacados** |
| (pendente) | 3VXO_HLA-A vs 6D64_CD1b | selecao generica comp>0/frame>0 -- comp0 = 24 nos, 30,1% cobertura (maior cobertura CD1-HLA-A do dataset), + 4 componentes extras. Nenhum dos dois tem binder |
| (rodado, sem savehi) | 1T7V_ZAG vs 3VXO_HLA-A | selecao generica comp>0/frame>0 -- comp0 = 11 nos, + comp1 (6/6) e comp2 (5/4). Nenhum dos dois tem binder (1T7V so tem ligante PEG) |
| (pendente) | 24ST_HLA-B vs 4FFE_OMCP | selecao generica comp>0/frame>0 -- comp0 = so 4 nos (`LYS145`,`SER142`,`ARG144`,`GLU147` do 24ST), cobertura baixa ~10,5%; nenhum e o `THR72` que toca o TCR 14D7. OMCP sem binder |
| (pendente) | 3OX8_HLA-A vs 6V7Y_CD1d | selecao explicita `SELECTED_COMP_FRAMES = {1: [1], 2: [1]}` -- comp1 frame1: `GLN155-GLN156`, `GLU152-GLU153`, `TRP156-TRP157`, `TRP147-TRP150`; comp2 frame1: `THR73-THR75`, `SER71-SER72`, `VAL76-VAL78`, `ASP77-ASP77` (3OX8-6V7Y). 6V7Y tem binder nanobody (nao TCR); 3OX8 sem binder |

## Pares configurados até agora

- 1T7V_ZAG vs 1W0V_HLA-B
- 1DE4_HFE vs 5VGD_HLA-C
- 1DE4_HFE vs 1T7V_ZAG
- 1XR8_HLA-B vs 4PJA_MR1
- 24ST_HLA-B vs 4PJA_MR1
- 4V3D_EPCR vs 6D64_CD1b
- 4V3D_EPCR vs 6V7Y_CD1d
- 4V3D_EPCR vs 7KP0_CD1a
- 4V3D_EPCR vs 9OHT_CD1c
- 24ST_HLA-B vs 3D2U_UL18
- 3D2U_UL18 vs 6D64_CD1b
- 1HYR_MICA vs 9EK4_HLA-B
- 3VXO_HLA-A vs 6D64_CD1b
- 1T7V_ZAG vs 3VXO_HLA-A
- 24ST_HLA-B vs 4FFE_OMCP
- 3OX8_HLA-A vs 6V7Y_CD1d

## Scripts de analise (pasta `analysis/`, separada dos scripts de visualizacao acima)

- `analysis/view_pair_frame_colors.py` -- como `view_pair_contacts.py`, mas cada combinacao (componente, frame) que passa no filtro `MIN_COMP`/`MIN_FRAME` recebe uma cor propria (paleta Okabe-Ito + Category10), em vez de todos os residuos destacados na mesma cor. Sticks: carbono = cor do grupo, heteroatomo (`byhetero`) por cima mantem cor do elemento.
- `analysis/check_tcr_contacts.py` -- python puro (sem ChimeraX), reusa os grupos comp/frame do grafo pairwise e checa, pra cada residuo destacado de cada estrutura, se tem contato all-atom (cutoff 5 A) com o binder/TCR daquela mesma estrutura. Reporta distancia minima e o residuo do TCR mais proximo.

### Resultado: contato dos residuos destacados com o TCR, par 24ST_HLA-B vs 4PJA_MR1 (cutoff 5 A all-atom, `MIN_COMP=0`/`MIN_FRAME=0`, 2026-09-03)

- **24ST (TCR 14D7, cadeias B/A):** so 2 de 14 residuos destacados tem contato real: `GLU162` (comp1 frame1/2, 3.41 A de ASN95-B) e `GLU75` (comp3 frame1, 2.68 A de ASN52-C). O resto (comp2 inteiro, maioria do comp1) fica a 5-19 A, sem contato.
- **4PJA (TCR MAIT, cadeias C/D):** contato mais forte, 4 de 12 residuos: `GLU161` (3.02 A), `TRP165` (3.31 A), `ARG168` (4.65 A, aparece em comp1 e comp2) e `ARG80` (comp3, 4.78 A).
- **Achado:** nos dois casos, so um subconjunto pequeno do grupo comp/frame (residuos "conservados" entre as duas MHCs no grafo pairwise) fica de fato na interface com o TCR -- a maioria dos residuos conservados nao esta na interface de contato, so uns poucos pontos compartilhados.

## Gotchas do script

- **A coluna `chain` do `step9_annotations.csv` NAO e confiavel pra achar a cadeia da MHC no `5_mhc_complex`** (descoberto com `24ST`: o csv diz cadeia `C`, mas isso e na verdade a **TCR beta** -- a MHC de fato e a cadeia **A**, confirmado por sequencia: `HSMRYFYTSVSRPGRGEPRFISVGYVDDTQ...`, N-terminal classica de HLA classe I; cadeia B = TCR alfa, cadeia C = TCR beta). Uma primeira correcao (2026-09-03) usou essa coluna do csv e **piorou** esse caso especifico -- por isso a legenda apareceu nas cadeias do TCR em vez da MHC, percebido pelo usuario visualmente. Corrigido de verdade logo em seguida: `find_mhc_chain()` agora identifica a cadeia certa comparando identidade de sequencia (resnum+resname via CA) contra o arquivo `mhc_only` (`step9/pdb/1_mhc_only/*_mhc_groove.pdb`, sempre cadeia A, fonte confiavel) -- nao depende mais do csv. Testado sem regressao nos pares ja configurados (todos continuam dando cadeia A, como antes).
- **HLA-B com TCR real, entre os 9 do dataset `representatives-pairwise`:** so `24ST` (14D7 TCR + HLA-B*81:01 + peptideo HIV-1 Gag TL9). `5T70` e `9D74` tem binder mas NAO sao TCR (KIR3DL1 e Fab anti-MHC-I, respectivamente, confirmado pelo `_struct.title` do cif original em `step2/pdb/1_assemblies/`). Os outros 6 (1W0V, 1XR8, 6IEX, 7S8A, 7YG3, 9EK4) nao tem binder.
