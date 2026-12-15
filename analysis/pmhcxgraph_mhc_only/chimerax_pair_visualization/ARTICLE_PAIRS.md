# Pares confirmados para o artigo (pmhcxgraph pairwise, ChimeraX)

Confirmado pelo usuário em 2026-09-08 (4 pares) e 2026-09-09 (par 5,
HLA_E_HLA_A). Estes são os pares que vão pro artigo — **substitui** a lista
mais ampla e ainda em aberto de `STATUS.md`/`renders_log.md` só para efeito
de "o que é final". Cada par lista: cor de cada estrutura (mesma paleta
`COLOR_CLASS` do projeto, ver `view_pair_contacts.py`), os frames destacados
(ver "Pendente" — ainda fundidos numa seleção única, não como objetos
separados de fato), o binder de cada lado (se houver) e os resíduos de cada
frame.

Convenção de nomenclatura de resíduo: `RESIDUO_STRUCT1 - RESIDUO_STRUCT2`
(ordem = ordem do par no título da seção).

---

## 1. HLA-A_CD1d — `3OX8_HLA-A vs 6V7Y_CD1d`

![HLA-A vs CD1d, com labels](renders/hla_a_cd1d_label.png)

- **Cor:** `3OX8` (HLA Class Ia) = `#2878C8` (azul) · `6V7Y` (CD1) = `#C84820` (laranja-avermelhado/terracota)
- **Binder:** `3OX8` sem binder · `6V7Y` tem nanobody 1D5 (não é TCR)
- **Frames destacados (2 objetos separados):**

| Objeto | 3OX8 | 6V7Y |
|---|---|---|
| comp1 frame1 | GLN155 | GLN156 |
| comp1 frame1 | GLU152 | GLU153 |
| comp1 frame1 | TRP156 | TRP157 |
| comp1 frame1 | TRP147 | TRP150 |
| comp2 frame1 | THR73 | THR75 |
| comp2 frame1 | SER71 | SER72 |
| comp2 frame1 | VAL76 | VAL78 |
| comp2 frame1 | ASP77 | ASP77 |

json: `output-pairwise-representatives/PAIRWISE/3OX8_HLA-A_vs_6V7Y_CD1d/graph_representatives-pairwise_3OX8_HLA-A_6V7Y_CD1d.json`

---

## 2. HLA-B_UL18 — `24ST_HLA-B vs 3D2U_UL18`

![HLA-B vs UL18, com labels](renders/hla_b_ul18_label.png)

- **Cor:** `24ST` (HLA Class Ia) = `#2878C8` (azul) · `3D2U` (UL18) = `#508010` (verde-oliva)
- **Binder:** `24ST` tem TCR 14D7 (cadeias B/A alfa/beta) · `3D2U` sem binder
- **Frames destacados (1 objeto):**

| Objeto | 24ST | 3D2U |
|---|---|---|
| comp2 frame1 | GLU75 | GLU83 |
| comp2 frame1 | GLN71 | GLN79 |
| comp2 frame1 | GLN69 | GLN76 |
| comp2 frame1 | ILE65 | ILE73 |

- **Nota de contato com TCR:** `GLU75` (24ST) NÃO toca o TCR 14D7 (7,16 Å,
  sem contato — mesmo resíduo já checado no par exploratório 24ST/3HUJ). O
  componente principal desse par (comp0, 10 nós, não destacado aqui) também
  não inclui `THR72`, o único resíduo do 24ST que de fato toca o TCR.

json: `output-pairwise-representatives/PAIRWISE/24ST_HLA-B_vs_3D2U_UL18/graph_representatives-pairwise_24ST_HLA-B_3D2U_UL18.json`

---

## 3. MR1_HLA-B — `24ST_HLA-B vs 4PJA_MR1`

![MR1 vs HLA-B, com labels](renders/mr1_hla_b_label.png)

- **Cor:** `24ST` (HLA Class Ia) = `#2878C8` (azul) · `4PJA` (MR1) = `#60C0A0` (verde-água)
- **Binder:** `24ST` tem TCR 14D7 (cadeias B/A) · `4PJA` tem TCR MAIT (cadeias C/D)
- **Frames destacados (3 objetos separados — comp1 frame1, comp1 frame2 e comp3 frame1, cada um pra ligar/desligar independente):**

| Objeto | 24ST | 4PJA |
|---|---|---|
| comp1 frame1 | ARG169 | ARG168 |
| comp1 frame1 | TRP166 | TRP165 |
| comp1 frame1 | LEU171 | LEU170 |
| comp1 frame1 | GLU162 | GLU161 |
| comp1 frame1 | GLU160 | GLU159 |
| comp1 frame1 | GLU172 | GLU171 |
| comp1 frame2 | LEU171 | LEU170 |
| comp1 frame2 | TRP166 | TRP165 |
| comp1 frame2 | GLU172 | GLU171 |
| comp1 frame2 | ARG168 | ARG168 |
| comp1 frame2 | GLU162 | GLU161 |
| comp3 frame1 | ARG78 | ARG80 |
| comp3 frame1 | TYR83 | TYR85 |
| comp3 frame1 | ARG81 | ARG83 |
| comp3 frame1 | GLU75 | GLU77 |

- **Achado de contato com TCR já documentado** (`analysis/findings_24st_4pja_tcr_contacts.md`,
  cutoff 5 Å all-atom): só **1 nó tem contato dos dois lados ao mesmo tempo**
  — `GLU162` (24ST, comp1 frame1/2) ↔ `GLU161` (4PJA, comp1 frame1/2), 3,41 Å
  no 24ST / 3,02 Å no 4PJA contra o respectivo TCR. No 24ST, `GLU75` (comp3
  frame1) também toca o TCR (2,68 Å). No 4PJA, `TRP165` (comp1, 3,31 Å),
  `ARG168` (comp1, aparece nos 2 frames, 4,65 Å) e `ARG80` (comp3, 4,78 Å)
  também tocam o TCR MAIT. O resto (maioria do comp1, comp3 do lado 24ST)
  fica sem contato (5–19 Å).

json: `output-pairwise-representatives/PAIRWISE/24ST_HLA-B_vs_4PJA_MR1/graph_representatives-pairwise_24ST_HLA-B_4PJA_MR1.json`

---

## 4. ZAG_HLA-B — `1T7V_ZAG vs 1W0V_HLA-B`

![ZAG vs HLA-B, com labels](renders/zag_hla_b_label.png)

- **Cor:** `1T7V` (ZAG) = `#A06010` (marrom/ocre) · `1W0V` (HLA Class Ia) = `#2878C8` (azul)
- **Binder:** nenhum dos dois tem binder (1T7V só tem ligante PEG, P6G; 1W0V
  tem peptídeo real mas sem TCR/anticorpo/receptor)
- **Seleção:** explícita — comp1 frames1/2 **removidos da visualização**
  (pedido do usuário, 2026-09-08); ficam comp2 frame1, comp3 frames1/2/3 e
  comp4 frame1 — **5 objetos separados:**

| Objeto | 1T7V | 1W0V |
|---|---|---|
| comp2 frame1 | LYS143 | LYS146 |
| comp2 frame1 | TRP144 | TRP147 |
| comp2 frame1 | ILE139 | ILE142 |
| comp2 frame1 | TYR83 | TYR84 |
| comp2 frame1 | GLN138 | GLN141 |
| comp3 frame1 | GLU161 | GLU163 |
| comp3 frame1 | ARG167 | ARG169 |
| comp3 frame1 | TYR157 | TYR159 |
| comp3 frame1 | ALA156 | ALA158 |
| comp3 frame1 | GLU159 | GLU161 |
| comp3 frame2 | GLU161 | GLU163 |
| comp3 frame2 | ARG167 | ARG169 |
| comp3 frame2 | GLU159 | GLU161 |
| comp3 frame2 | ALA156 | ALA158 |
| comp3 frame2 | VAL149 | VAL152 |
| comp3 frame2 | GLN152 | GLN155 |
| comp3 frame3 | TYR157 | TYR159 |
| comp3 frame3 | GLU161 | GLU163 |
| comp3 frame3 | ALA156 | ALA158 |
| comp3 frame3 | ARG153 | ARG157 |
| comp4 frame1 | GLN64 | GLN65 |
| comp4 frame1 | LYS67 | LYS68 |
| comp4 frame1 | ALA68 | ALA69 |
| comp4 frame1 | TRP59 | TRP60 |

- Sem binder em nenhum lado, então não há checagem de contato TCR aplicável
  a esse par (contraste útil pro artigo — par sem componente imune).

json: `output-pairwise-representatives/PAIRWISE/1T7V_ZAG_vs_1W0V_HLA-B/graph_representatives-pairwise_1T7V_ZAG_1W0V_HLA-B.json`

---

## 5. HLA_E_HLA_A — `2ESV_HLA-E vs 3OX8_HLA-A`

![HLA-E vs HLA-A, com labels](renders/hla_e_hla_a_label.png)

- **Cor:** `2ESV` (HLA Class Ib) = `#6BAEE0` (celeste) · `3OX8` (HLA Class Ia) = `#2878C8` (azul)
- **Binder:** `2ESV` tem binder heterodimérico (cadeia C, 196/199 resíduos +
  cadeia D, 240 resíduos) — provavelmente CD94/NKG2 (receptor de célula NK,
  não TCR), **não confirmado localmente** (sem descrição de entidade no
  dataset filtrado, checar RCSB antes de publicar); peptídeo real na cadeia
  E (9 resíduos). `3OX8` sem binder, peptídeo real na cadeia C (10 resíduos).
- **Seleção:** filtro genérico `MIN_COMP=0`/`MIN_FRAME=0` (`SELECTED_COMP_FRAMES`
  vazio) — todo comp>0 e frame>0 do grafo, 5 componentes (10 combinações
  comp/frame no total), fundidos numa seleção única (mesma limitação do
  "Pendente" abaixo, ainda não implementado por (comp,frame)):

| Objeto | 2ESV | 3OX8 |
|---|---|---|
| comp1 frame1 | GLU153 | GLU154 |
| comp1 frame1 | ARG156 | ARG157 |
| comp1 frame1 | GLU172 | GLU173 |
| comp1 frame1 | GLU176 | GLU177 |
| comp1 frame1 | ALA157 | ALA158 |
| comp1 frame1 | THR177 | THR178 |
| comp1 frame1 | THR162 | THR163 |
| comp1 frame1 | TYR158 | TYR159 |
| comp1 frame1 | LYS175 | LYS176 |
| comp1 frame1 | GLU151 | GLU152 |
| comp1 frame1 | TRP166 | TRP167 |
| comp1 frame1 | GLU165 | GLU166 |
| comp1 frame1 | LYS145 | LYS146 |
| comp1 frame1 | GLN140 | GLN141 |
| comp1 frame2 | GLU153 | GLU154 |
| comp1 frame2 | ARG156 | ARG157 |
| comp1 frame2 | GLU172 | GLU173 |
| comp1 frame2 | GLU176 | GLU177 |
| comp1 frame2 | ALA157 | ALA158 |
| comp1 frame2 | THR162 | THR163 |
| comp1 frame2 | TYR158 | TYR159 |
| comp1 frame2 | LYS175 | LYS176 |
| comp1 frame2 | GLU151 | GLU152 |
| comp1 frame2 | TRP166 | TRP167 |
| comp1 frame2 | GLU165 | GLU166 |
| comp1 frame2 | LYS145 | LYS144 |
| comp1 frame3 | GLU153 | GLU154 |
| comp1 frame3 | ARG156 | ARG157 |
| comp1 frame3 | ALA157 | ALA158 |
| comp1 frame3 | THR162 | THR163 |
| comp1 frame3 | TYR158 | TYR159 |
| comp1 frame3 | GLU151 | GLU152 |
| comp1 frame3 | TRP166 | TRP167 |
| comp1 frame3 | GLU165 | GLU166 |
| comp1 frame3 | LYS145 | LYS146 |
| comp1 frame3 | GLN140 | GLN141 |
| comp1 frame3 | GLN155 | GLN155 |
| comp1 frame3 | GLU172 | GLU173 |
| comp1 frame4 | GLU151 | GLU152 |
| comp1 frame4 | GLU153 | GLU154 |
| comp1 frame4 | TYR158 | TYR159 |
| comp1 frame4 | ARG156 | ARG157 |
| comp1 frame4 | GLU165 | GLU166 |
| comp1 frame4 | ALA157 | ALA158 |
| comp1 frame4 | THR162 | THR163 |
| comp1 frame4 | GLN155 | GLN155 |
| comp1 frame4 | TRP166 | TRP167 |
| comp1 frame4 | GLU172 | GLU173 |
| comp1 frame4 | LYS145 | LYS144 |
| comp2 frame1 | HIS168 | HIS145 |
| comp2 frame1 | TRP166 | TRP147 |
| comp2 frame1 | GLU165 | GLU148 |
| comp2 frame1 | LYS169 | LYS144 |
| comp2 frame2 | TRP166 | TRP147 |
| comp2 frame2 | LYS169 | LYS146 |
| comp2 frame2 | HIS168 | HIS145 |
| comp2 frame2 | GLU165 | GLU148 |
| comp3 frame1 | THR79 | THR80 |
| comp3 frame1 | VAL75 | VAL76 |
| comp3 frame1 | ARG74 | ARG75 |
| comp3 frame1 | TYR83 | TYR84 |
| comp3 frame1 | ARG81 | ARG82 |
| comp3 frame1 | GLY82 | GLY83 |
| comp3 frame1 | GLN71 | GLN72 |
| comp3 frame1 | ALA138 | ALA139 |
| comp4 frame1 | ARG64 | ARG65 |
| comp4 frame1 | GLU62 | GLU63 |
| comp4 frame1 | ASP60 | ASP61 |
| comp4 frame1 | GLU57 | GLU58 |
| comp5 frame1 | GLU160 | GLU173 |
| comp5 frame1 | GLU165 | GLU177 |
| comp5 frame1 | ARG156 | ARG169 |
| comp5 frame1 | GLU153 | GLU166 |
| comp5 frame2 | GLU160 | GLU173 |
| comp5 frame2 | GLU165 | GLU177 |
| comp5 frame2 | GLU153 | GLU166 |
| comp5 frame2 | ARG156 | ARG170 |

json: `output-pairwise-representatives/PAIRWISE/2ESV_HLA-E_vs_3OX8_HLA-A/graph_representatives-pairwise_2ESV_HLA-E_3OX8_HLA-A.json`

---

## Pendente

- Nenhum desses 4 pares tem `SELECTED_COMP_FRAMES` no `view_pair_contacts.py`
  ainda escrito como "objetos separados" de fato — o script atual sempre
  funde tudo numa seleção única (uma cor, um alias `labelson`/`labelsoff`
  pra tudo). Pra ligar/desligar cada frame individualmente no ChimeraX
  (pedido do usuário), `view_pair_contacts.py` precisa de um alias por
  (comp, frame) em vez de um `select`/`label` único — ainda não implementado.
