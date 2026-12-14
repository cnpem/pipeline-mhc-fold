# Exclusão dos outliers de hélice nos plots de cavidade (pyKVFinder)

Data: 2026-08-26

## Atualização 2026-09-02 (2): CORREÇÃO — exclusão passa a ser só `9C96,9LLU`; `--helices` trocado para `alignment_based`

A seção "Atualização 2026-09-02" abaixo (mantida para histórico) rodou com
`--exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH,9LLU"` (9 IDs, mesclando
a lista antiga do método DSSP com `9LLU`). **Esclarecimento do usuário: errado.**

Com o `alignment_based` adotado como método de referência único de hélice
(decisão do usuário, 2026-09-02, ver `CLAUDE.md`), os 7 outliers do método
DSSP antigo (`6ILM,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH`) deixam de ser outliers —
eram artefato do DSSP-por-estrutura antigo, não sinal biológico real — e
voltam a ser **incluídos** em todas as análises, hélice e cavidade, igual já
tinha acontecido no violin plot de `helices/alignment_based/` (que já usava
só `--exclude_ids "9C96,9LLU"` desde o início). A exclusão de cavidade
precisa bater com essa mesma lista de 2.

Re-regenerado tudo com `--exclude_ids "9C96,9LLU"` e, além disso, `--helices`
de `mhc_groove_cavity_characterization.py` trocado de
`../helices/pdb_helix_info_v12.csv` (DSSP) para
`../helices/alignment_based/pdb_helix_info_alignment_based.csv` (consistente
com a decisão de basear todas as análises de hélice em `alignment_based` a
partir de agora). `--exclude_class` inalterado.

Comandos usados:

```bash
# mhc_groove_cavity_characterization.py (de dentro de pykvfinder/)
python3 mhc_groove_cavity_characterization.py \
  --cavities kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --annotations /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --helices ../helices/alignment_based/pdb_helix_info_alignment_based.csv \
  --output-prefix output/mhc_groove_cavity \
  --exclude_ids "9C96,9LLU" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"

python3 generate_cavity_outliers_chimerax.py \
  --measurements output/mhc_groove_cavity_cavity_measurements.csv \
  --output output/cavity_outliers_chimerax.txt

python3 plot_cavity_violins.py \
  --input output/mhc_groove_cavity_cavity_measurements.csv \
  --output_dir output/violins \
  --exclude_ids "9C96,9LLU" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"

# mhc_groove_fill_ratio.py (de dentro de pykvfinder-ligands/), completo + excl1
python3 mhc_groove_fill_ratio.py \
  --cavities-only ../kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --cavities-all  kvfinder_results_all/mhc_all_groove_cavities_summary.csv \
  --annotations   /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --output-prefix output/mhc_fill_ratio \
  --exclude_ids "9C96,9LLU" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"

python3 mhc_groove_fill_ratio.py \
  --cavities-only ../kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --cavities-all  kvfinder_results_all/mhc_all_groove_cavities_summary.csv \
  --annotations   /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --output-prefix output/mhc_fill_ratio_excl1 \
  --exclude-fill-ratio-one \
  --exclude_ids "9C96,9LLU" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"
```

Verificado: `6ILM,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH` voltam a aparecer nos CSVs
finais (exceto `9C3E`, que continua ausente por ser `HLA Class Ia SC`,
excluído por `--exclude_class`, sem relação com a exclusão de outlier). Só
`9C96` e `9LLU` seguem ausentes. `--helices` com `alignment_based`: 1234/1234
`helix_mean_nn_ca_dist` casados (era 1228/1228 com o v12 antigo).

Outputs regenerados (mesmos paths de sempre, sobrescritos de novo):
- `pykvfinder/output/mhc_groove_cavity_*.{png,html,csv,txt}`
- `pykvfinder/output/cavity_outliers_chimerax.txt` (GRUPO 1: 17, GRUPO 2: 38)
- `pykvfinder/output/violins/violin_*_by_Family.png` / `_by_Gene.png`
- `pykvfinder-ligands/output/mhc_fill_ratio_*` (versão completa)
- `pykvfinder-ligands/output/mhc_fill_ratio_excl1_*`

## Atualização 2026-09-02: adicionado `9LLU` à exclusão (junto com `9C96`, já presente) — SUPERSEDIDA, ver correção acima

Decisão do usuário: `9C96` e `9LLU`, excluídos dos plots de `helices/alignment_based/`
(ver `CLAUDE.md`, gotcha do método de detecção de hélice por alinhamento estrutural),
devem excluir também das análises de cavidade (pykvfinder). `9C96` já estava coberto
(fazia parte da lista antiga de 8 outliers DSSP); `9LLU` é novo — não tem sinal
automático que justifique a exclusão (TM-score alto, `helix_pct_total` normal, sem
remodelagem de loop no step8), motivo não documentado pelo usuário nesta sessão.

`--exclude_ids` passou de `"6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH"` (8 IDs) para
`"6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH,9LLU"` (9 IDs) em
`mhc_groove_cavity_characterization.py`, `plot_cavity_violins.py` e
`mhc_groove_fill_ratio.py`. `--exclude_class` inalterado
(`"HLA Class Ia SC,MR1 SC,CD SC,CD chimera"`). `--helices` inalterado
(`../helices/pdb_helix_info_v12.csv`, DSSP-based) — não foi trocado pelo CSV de
`alignment_based/` nesta rodada, escopo desta atualização foi só a exclusão de IDs.

Comandos usados:

```bash
# mhc_groove_cavity_characterization.py (de dentro de pykvfinder/)
python3 mhc_groove_cavity_characterization.py \
  --cavities kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --annotations /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --helices ../helices/pdb_helix_info_v12.csv \
  --output-prefix output/mhc_groove_cavity \
  --exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH,9LLU" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"

python3 generate_cavity_outliers_chimerax.py \
  --measurements output/mhc_groove_cavity_cavity_measurements.csv \
  --output output/cavity_outliers_chimerax.txt

python3 plot_cavity_violins.py \
  --input output/mhc_groove_cavity_cavity_measurements.csv \
  --output_dir output/violins \
  --exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH,9LLU" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"

# mhc_groove_fill_ratio.py (de dentro de pykvfinder-ligands/), completo + excl1
python3 mhc_groove_fill_ratio.py \
  --cavities-only ../kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --cavities-all  kvfinder_results_all/mhc_all_groove_cavities_summary.csv \
  --annotations   /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --output-prefix output/mhc_fill_ratio \
  --exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH,9LLU" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"

python3 mhc_groove_fill_ratio.py \
  --cavities-only ../kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --cavities-all  kvfinder_results_all/mhc_all_groove_cavities_summary.csv \
  --annotations   /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --output-prefix output/mhc_fill_ratio_excl1 \
  --exclude-fill-ratio-one \
  --exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH,9LLU" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"
```

Outputs regenerados (mesmos paths de sempre, sobrescritos):
- `pykvfinder/output/mhc_groove_cavity_*.{png,html,csv,txt}`
- `pykvfinder/output/cavity_outliers_chimerax.txt` (GRUPO 1: 17, GRUPO 2: 37 —
  mesma contagem da rodada anterior; `9LLU` não é HLA Class Ia SC/CD/MR1 SC
  excluído por classe, mas também não caiu em nenhum dos dois grupos de
  outlier de cavidade)
- `pykvfinder/output/violins/violin_*_by_Family.png` / `_by_Gene.png` (volume,
  área, profundidade média)
- `pykvfinder-ligands/output/mhc_fill_ratio_*` (versão completa)
- `pykvfinder-ligands/output/mhc_fill_ratio_excl1_*` (com `--exclude-fill-ratio-one`)

## Atualização 2026-08-28: exclusão expandida para HLA Class Ia SC / MR1 SC, e estilo do violin de fill ratio alinhado ao de hélice

Contexto: correção de curadoria manual no `step2-1` (v6) fez `HLA Class Ia SC`
(17 estruturas) e `MR1 SC` (1 estrutura) passarem a existir de fato no
`step9_annotations.csv` — antes ficavam misclassificadas como `HLA Class Ia`/
`MR1` normais (ver `CLAUDE.md`, seção "`mapped_class` SC/chimera divergente
entre v3 e v6"). Decisão do supervisor: essas duas classes entram na mesma
exclusão que já valia para `CD SC`/`CD chimera` nos plots de cavidade, por
consistência com os violin plots de hélice (`helices/plots/violin.py`, mesma
decisão aplicada lá).

`--exclude_class` passou de `"CD SC,CD chimera"` para
`"HLA Class Ia SC,MR1 SC,CD SC,CD chimera"` em `mhc_groove_cavity_characterization.py`
e `mhc_groove_fill_ratio.py`. Comandos usados (mesmos da seção "Comandos
usados" abaixo, só a string de `--exclude_class` mudou — aquela seção nunca
tinha esse argumento escrito no bloco de exemplo, apesar do texto acima dele
já mencionar a exclusão de classe; segue aqui completo por precisão):

```bash
# mhc_groove_cavity_characterization.py (de dentro de pykvfinder/)
python3 mhc_groove_cavity_characterization.py \
  --cavities kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --annotations /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --helices ../helices/pdb_helix_info_v12.csv \
  --output-prefix output/mhc_groove_cavity \
  --exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"

python3 generate_cavity_outliers_chimerax.py \
  --measurements output/mhc_groove_cavity_cavity_measurements.csv \
  --output output/cavity_outliers_chimerax.txt

# mhc_groove_fill_ratio.py (de dentro de pykvfinder-ligands/), completo + excl1
python3 mhc_groove_fill_ratio.py \
  --cavities-only ../kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --cavities-all  kvfinder_results_all/mhc_all_groove_cavities_summary.csv \
  --annotations   /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --output-prefix output/mhc_fill_ratio \
  --exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"
# + --output-prefix output/mhc_fill_ratio_excl1 --exclude-fill-ratio-one para a segunda versão
```

Outputs regenerados:
- `version6/analysis/pykvfinder/output/mhc_groove_cavity_*.{png,html,csv,txt}`
- `version6/analysis/pykvfinder/output/cavity_outliers_chimerax.txt`
  (herdado do `cavity_measurements.csv` regenerado — GRUPO 1 e GRUPO 2
  inalterados em relação à rodada de 2026-08-27, nenhuma das duas classes
  novas aparecia entre os outliers)
- `version6/analysis/pykvfinder/pykvfinder-ligands/output/mhc_fill_ratio_*`
  (versão completa e `excl1`)

**Estilo do violin plot estático (`mhc_fill_ratio_*_fill_ratio_violin.png`):**
alinhado ao padrão de `helices/plots/violin.py` (decisão do usuário). Mudanças
em `plot_fill_ratio_violin()` (`mhc_groove_fill_ratio.py`):
- Orientação: vertical → horizontal (classe no eixo Y).
- Ordem das classes: por frequência (`value_counts`) → ordem fixa biológica
  (`ORDERED_CLASSES`, mesma lista de `violin.py`).
- Cor: hex cru + borda cinza fixa → preenchimento pastel + borda de accent
  derivados por HSL da cor da classe (`derive_fill_edge`/`CLASS_FILL_EDGE`,
  portado de `violin.py`).
- Removidos os pontos individuais com jitter; adicionados os traços
  pontilhados de Q1/Q3 (padrão de `draw_violin` em `violin.py`).
- Título: `ax.set_title` → `fig.suptitle` em negrito.
A versão interativa (Plotly/HTML) não foi alterada — continua vertical, com
pontos individuais, por ser um recurso à parte (interatividade) sem
equivalente nos plots de hélice.

## Atualização 2026-08-27: exclusão também das classes CD SC / CD chimera

Adicionado `--exclude_class` (mesmo padrão de `helices/plots/violin.py`) a
`mhc_groove_cavity_characterization.py` e `pykvfinder-ligands/mhc_groove_fill_ratio.py`,
filtrando por `mapped_class` antes dos plots/estatísticas. Aplicado
`--exclude_class "CD SC,CD chimera"` junto com a lista de `--exclude_ids`
já existente, por consistência com os violin plots de hélice (ver
CLAUDE.md, seção "Classes excluídas dos violin plots de hélice").

Outputs regenerados com os dois filtros combinados:
- `version6/analysis/pykvfinder/output/mhc_groove_cavity_*.{png,html,csv,txt}`
  (1265 → 1251 estruturas: 8 pdb_id de hélice + 6 linhas de CD SC/CD chimera)
- `version6/analysis/pykvfinder/pykvfinder-ligands/mhc_fill_ratio_*`
  (versão completa)
- `version6/analysis/pykvfinder/pykvfinder-ligands/mhc_fill_ratio_excl1_*`
  (com `--exclude-fill-ratio-one`)

`cavity_outliers_chimerax.txt` NÃO foi regenerado nesta atualização (script
gerador ainda não recuperado/confirmado, ver seção abaixo) — segue
refletindo apenas a exclusão de hélice de 2026-08-26.

## Atualização 2026-08-27 (2): script gerador de cavity_outliers_chimerax.txt

Criado `generate_cavity_outliers_chimerax.py`, reproduzindo a lógica descrita
nos comentários do arquivo original (IQR 1.5x por classe em `volume_A3` para
o GRUPO 1, `n_cavities == 2` para o GRUPO 2), a partir de
`output/mhc_groove_cavity_cavity_measurements.csv` (já com as duas exclusões
aplicadas: 8 pdb_id de hélice + classes CD SC/CD chimera).

Resultado, com `output/cavity_outliers_chimerax.txt` regenerado:
- GRUPO 1 (outliers de volume): 17 estruturas — EPCR (7OKU, baixo), FcRn
  (5WHK, 9OC6, 6NHA, altos), HLA Class Ia (9 estruturas, todas altas: 3SKO,
  6PAG, 8E2Z, 1M05, 9L4G, 6PA1, 9L4H, 9MEF, 9MEG), HLA Class Ib (5KNM, alto),
  MIC (7FI5, baixo), ZAG (6R2U baixo, 1T7X alto).
- GRUPO 2 (n_cavities == 2): 37 estruturas — mesma composição de
  2026-08-26 (33 MR1 + 6C09/6CUG/6LA6/4PDC), inalterada pela exclusão de
  classe (CD1/FcRn/OMCP/MR1 não incluem CD SC/CD chimera).

Sem mudança em relação à lista de 2026-08-26 pós-exclusão de hélice: a
exclusão adicional de CD SC/CD chimera não afeta nenhum dos dois grupos
(nenhuma estrutura dessas classes aparecia entre os outliers).

**Incerteza mantida**: como no changelog anterior, não há garantia de que a
lógica reproduzida seja idêntica byte-a-byte à do script original perdido
(ex: tratamento de classes com poucas amostras, ordenação, exato critério
de "baixo"/"alto"). O script novo tagueia baixo/alto para todas as linhas do
GRUPO 1 (o original só tagueava explicitamente para ZAG); resto do
comportamento é equivalente.

## Atualização 2026-08-27 (3): outputs de `pykvfinder-ligands/` organizados em `output/`

Por consistência com `pykvfinder/output/`, os outputs de
`mhc_groove_fill_ratio.py` (`mhc_fill_ratio_*` e `mhc_fill_ratio_excl1_*`)
foram movidos para `pykvfinder-ligands/output/`. Alterado o default de
`--output-prefix` em `mhc_groove_fill_ratio.py` de `mhc_fill_ratio` para
`output/mhc_fill_ratio`, e adicionado `mkdir(parents=True, exist_ok=True)`
da pasta de saída (mesmo padrão de `mhc_groove_cavity_characterization.py`).
Scripts rodados de novo para confirmar que escrevem direto em `output/` com
o novo default.

## O que foi feito

Aplicada aos plots/CSVs de cavidade (pyKVFinder, v6) a mesma lista de exclusão
já usada nos violin plots de hélice (`version6/analysis/helices/helix_outlier_excluded_pdbs.csv`):

```
6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH
```

Motivo: dois desses PDBs (6ILM e 9C3E) já apareciam também como outliers na
análise de cavidade antes da exclusão, sugerindo mesma causa raiz (gap/loop
remodelado no step8 afetando o traçado local, tanto da hélice quanto da
cavidade). Decisão: excluir a lista inteira (não só os 2 em comum) de todos
os plots de cavidade, por consistência com a análise de hélice.

## Scripts alterados (marcados com `# NOVO:`)

- `mhc_groove_cavity_characterization.py` — adicionado `--exclude_ids`
  (mesmo padrão de `helices/plots/violin.py`), aplicado logo antes do filtro
  de `avg_depth`/`volume > 0`.
- `pykvfinder-ligands/mhc_groove_fill_ratio.py` — adicionado `--exclude_ids`,
  aplicado logo após `compute_fill_metrics()`, antes de `--exclude-fill-ratio-one`.

Nenhuma lógica de negócio foi alterada além da exclusão em si.

## Outputs regenerados

**`version6/analysis/pykvfinder/`** (mhc_only, groove vazio — 1265 → 1257 estruturas):
- `mhc_groove_cavity_depth_vs_volume_by_class.{png,html}`
- `mhc_groove_cavity_depth_vs_volume_by_status.{png,html}`
- `mhc_groove_cavity_depth_vs_volume_by_gene.{png,html}`
- `mhc_groove_cavity_volume_vs_helix.{png,html}`
- `mhc_groove_cavity_cavity_measurements.{csv,txt}`

**`version6/analysis/pykvfinder/pykvfinder-ligands/`** (fill ratio mhc_only vs mhc_all — 1269 → 1261 estruturas):
- `mhc_fill_ratio_*` (versão completa)
- `mhc_fill_ratio_excl1_*` (com `--exclude-fill-ratio-one`, remove fill_ratio==1)

Comandos usados (rodar de dentro de `pykvfinder-ligands/` para a versão fill ratio):

```bash
# mhc_groove_cavity_characterization.py (de dentro de pykvfinder/)
python3 mhc_groove_cavity_characterization.py \
  --cavities kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --annotations /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --helices ../helices/pdb_helix_info_v12.csv \
  --output-prefix mhc_groove_cavity \
  --exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH"

# mhc_groove_fill_ratio.py (de dentro de pykvfinder-ligands/)
python3 mhc_groove_fill_ratio.py \
  --cavities-only ../kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --cavities-all  kvfinder_results_all/mhc_all_groove_cavities_summary.csv \
  --annotations   /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --output-prefix mhc_fill_ratio \
  --exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH"
# + --output-prefix mhc_fill_ratio_excl1 --exclude-fill-ratio-one para a segunda versão
```

## `cavity_outliers_chimerax.txt` — regenerado

Esse arquivo (lista para checagem manual no ChimeraX) não tinha script
gerador salvo em lugar nenhum do repo (não achado no bash_history nem no
python_history) — foi refeito reproduzindo a lógica descrita nos próprios
comentários do arquivo (IQR 1.5x por classe para volume + `n_cavities==2`),
a partir do `mhc_groove_cavity_cavity_measurements.csv` já regenerado
(v12-matched, 8 PDBs excluídos).

Mudanças em relação à versão anterior:
- 6ILM e 9C3E saem do GRUPO 2 (estavam na lista de exclusão de hélice).
  GRUPO 2 total: 39 → 37; MR1: 32 → 33 (a contagem antiga de MR1 estava
  inconsistente com o total listado).
- Novo outlier de volume: **3SKO** (HLA-B, 1314.14 Å³, `ligand_only`) —
  não aparecia na lista anterior.
- **Correção de classificação**: 7OKU (EPCR) estava listado por engano sob
  o cabeçalho "HLA Class Ia" no arquivo antigo — a classe real sempre foi
  EPCR. Calculando a mediana pela classe correta (EPCR, mediana ~1555 Å³),
  7OKU passa de "outlier alto" para **outlier baixo**.

**Incerteza**: como não há script gerador original confirmado, não há
garantia de que a lógica reproduzida (IQR 1.5x, sem tratamento especial
para classes com poucas amostras) seja idêntica byte-a-byte à usada
originalmente. Vale conferir manualmente se aparecer alguma discrepância
inesperada, especialmente o caso do 7OKU.

## Pendências

- Estilo de `mhc_groove_cavity_characterization.py` diverge do padrão mais
  recente do projeto (`plot_scatter_universal.py`): sem shebang, sem saída
  em PDF editável (`pdf.fonttype=42`), sem supressão de warnings. Decisão
  do usuário: manter como está por ora, não alinhar agora.
