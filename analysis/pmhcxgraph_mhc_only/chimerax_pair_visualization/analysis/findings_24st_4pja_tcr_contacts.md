# 24ST_HLA-B vs 4PJA_MR1 — resíduos destacados que interagem com o TCR

Análise: cada "nó" do grafo pairwise (`graph_representatives-pairwise_*.json`,
dentro de cada `comp`/`frame`) é, na verdade, um **par de resíduos** — um de
24ST_HLA-B e o seu correspondente alinhado em 4PJA_MR1 (via TMalign). A tabela
abaixo é por nó (par), não por resíduo isolado, pra deixar essa correspondência
explícita.

Critério de contato: all-atom, cutoff 5 Å (`CUTOFF_A` em `check_tcr_contacts.py`
/ `view_tcr_contacts.py`) contra o TCR daquela mesma estrutura (14D7 em 24ST;
MAIT em 4PJA).

**Pra reproduzir no ChimeraX:** abrir `view_tcr_contacts.py` (mesma pasta).

## Nós (comp>0, frame>0), com contato de cada lado

| Grupo | Nó (24ST ↔ 4PJA) | Contato 24ST (dist.) | Contato 4PJA (dist.) |
|---|---|---|---|
| comp1 frame1 | GLU162 ↔ GLU161 | **sim** (3.41 Å) | **sim** (3.02 Å) |
| comp1 frame1 | ARG169 ↔ ARG168 | não (14.05 Å) | **sim** (4.65 Å) |
| comp1 frame1 | TRP166 ↔ TRP165 | não (9.01 Å) | **sim** (3.31 Å) |
| comp1 frame1 | LEU171 ↔ LEU170 | não (19.08 Å) | não (14.23 Å) |
| comp1 frame1 | GLU160 ↔ GLU159 | não (7.72 Å) | não (5.56 Å) |
| comp1 frame1 | GLU172 ↔ GLU171 | não (18.90 Å) | não (14.27 Å) |
| comp1 frame2 | GLU162 ↔ GLU161 | **sim** (3.41 Å) | **sim** (3.02 Å) |
| comp1 frame2 | ARG168 ↔ ARG168 | não (12.11 Å) | **sim** (4.65 Å) |
| comp1 frame2 | TRP166 ↔ TRP165 | não (9.01 Å) | **sim** (3.31 Å) |
| comp1 frame2 | LEU171 ↔ LEU170 | não (19.08 Å) | não (14.23 Å) |
| comp1 frame2 | GLU172 ↔ GLU171 | não (18.90 Å) | não (14.27 Å) |
| comp2 frame1 | ARG144 ↔ ARG168 | não (6.84 Å) | **sim** (4.65 Å) |
| comp2 frame1 | LYS145 ↔ LYS167 | não (5.40 Å) | não (11.80 Å) |
| comp2 frame1 | LEU146 ↔ LEU170 | não (7.10 Å) | não (14.23 Å) |
| comp2 frame1 | GLU147 ↔ GLU171 | não (6.17 Å) | não (14.27 Å) |
| comp3 frame1 | GLU75 ↔ GLU77 | **sim** (2.68 Å) | não (8.36 Å) |
| comp3 frame1 | ARG78 ↔ ARG80 | não (9.32 Å) | **sim** (4.78 Å) |
| comp3 frame1 | ARG81 ↔ ARG83 | não (13.57 Å) | não (9.61 Å) |
| comp3 frame1 | TYR83 ↔ TYR85 | não (8.83 Å) | não (18.54 Å) |

## Observações

- **Só 1 nó em todo o par tem contato dos DOIS lados ao mesmo tempo**: `GLU162
  (24ST) ↔ GLU161 (4PJA)`, presente em comp1 frame1 E frame2 — o único ponto de
  contato genuinamente conservado entre os dois sistemas MHC+TCR.
- **Todos os outros nós com algum contato são assimétricos**: o lado 4PJA
  (TCR MAIT) contata em `ARG169↔ARG168`, `TRP166↔TRP165`, `ARG168↔ARG168`
  (comp1) e `ARG144↔ARG168` (comp2), mas o resíduo correspondente em 24ST
  (mesma posição estrutural, TCR 14D7) NÃO contata nessas mesmas posições. O
  inverso acontece só uma vez: `GLU75(24ST, contato) ↔ GLU77(4PJA, sem
  contato)`, em comp3.
- **4PJA (MR1 + TCR MAIT) contata em muito mais nós que 24ST** (7 nós com pelo
  menos um contato, quase todos do lado 4PJA) **do que 24ST** (2 nós com
  contato do lado 24ST) — reforça que a conservação estrutural captada pelo
  grafo pairwise não implica papel equivalente na interface com o TCR em cada
  sistema.
- comp2 não introduz nenhum nó com contato NOVO em 24ST, e o unico contato de
  4PJA em comp2 (`ARG168`) já aparecia em comp1.
- Pendente de investigar (ver `renders_log.md`): outros frames do grafo além
  dos aqui destacados, e se esse padrão de contato quase todo unilateral
  (4PJA) se repete comparando outros pares HLA-B/MR1 do dataset.
