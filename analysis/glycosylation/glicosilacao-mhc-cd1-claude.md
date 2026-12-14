# Glicosilação em moléculas do pliegue MHC — MHC I, CD1, ZAG e FcRn — Revisão Comparativa

*Documento de trabalho — pMHCfold*

## Artigos revisados até agora

**MHC I / PLC (peptide-loading complex):**
- Domnick, Winter et al. 2022, *Nat Commun* — "Molecular basis of MHC I quality control in the peptide loading complex" (cryo-EM da PLC em nanodiscos)
- Bekker et al. — HLA-A*24:02 + peptídeo mWT1 (PDB 8ISN), McMD docking + cristalografia
- Stolz et al., *Science* — PLC arrestada pelo US6 (HCMV), não discute função de glicosilação (só menção metodológica com Glyco-Builder/Coot)

**CD1a (estrutural):**
- Zajonc, Elsliger, Teyton, Wilson 2003, *Nat Immunol* — CD1a-sulfatídeo (PDB 1ONQ), 2.15 Å
- Zajonc et al. 2005, *Immunity* — CD1a-lipopeptídeo JH-02215 (PDB relacionado a 1XZ0), 2.8 Å
- Birkinshaw et al. 2015, *Nat Immunol* — TCR BK6-CD1a-lipídeo endógeno (PDB 4X6D) — mecanismo do "A' roof" via tríade Arg73-Arg76-Glu154, SEM participação de glicano

**CD1a (tráfico celular):**
- Barral et al. 2008, *Traffic* — CD1a segue via endocítica similar ao MHC I; trata de S-acilação (palmitoilação) na cauda citoplasmática, NÃO de glicosilação N-ligada

**CD1d (função/biogênese):**
- Sriram, Willard, Liu, Brutkiewicz 2008, *Immunology* — CD1d1 murino, 5 sítios N-glicosilação (N25, N38, N60, N128, N183), mutagênese individual N→Q
- Paduraru et al. 2006, *JBC* — "An N-linked glycan modulates the interaction between the CD1d heavy chain and β2-microglobulin" — 4 glicanos em CD1d humano, localizados nos domínios α1/α2, rodeando o sítio de ligação de antígeno
- Bandyopadhyay & Pradhan — "Analysis of the Role of N-Linked Glycans on Human CD1d Molecules" — ensaios cell-free/cell-based + docking in silico (PDB 8SGB), função DIRETA de glicanos individuais no reconhecimento pelo TCR de células iNKT (achado central — ver abaixo)
- Pellicci, Uldrich, Le Nours, Rossjohn, Godfrey et al. 2014, *J Exp Med* — "The molecular bases of δ/αβ T cell–mediated antigen recognition" (PDB 4WO4, 4WNQ, 4QRR) — não trata função de glicosilação como tema central, mas revela um QUARTO mecanismo funcional: contato físico direto entre o framework germline do Vδ1 e o glicano de Asn163 do CD1d (Glicano 4), específico do modo de docking ortogonal usado por TCRs de linhagem γδ (γδTCR 9C2 e δ/αβTCR híbrido 9B4) sobre o bolso A' — ver detalhe abaixo

**CD1b (biogênese/lipídeos endógenos — NÃO trata função de glicosilação):**
- Mourey et al. — "Endogenous phosphatidylcholine and a long spacer ligand stabilize the lipid-binding groove of CD1b" — shCD1b nativo, 3 sítios de N-glicosilação preditos (Asn20, Asn57 modelados no cristal + 1 mais), desglicosilado com endoF3 só por motivo técnico (reduzir heterogeneidade para cristalização). ACHADO PRINCIPAL não relacionado a glicosilação: o groove vazio do CD1b está ocupado simultaneamente por 2 lipídeos endógenos — fosfatidilcolina (PC, nos canais A'/C') e um "espaçador" hidrofóbico desconhecido C41-C44 (UL, enterrado em T'/F'). Esses NÃO são PI/GPI. Esse par de lipídeos estabiliza estruturalmente o groove desde a biossíntese, papel análogo (mas mediado por LIPÍDEOS, não por glicano) às cadeias invariantes no MHC II ou peptídeos endógenos no MHC I.

**ZAG — nova classe (não antígeno-apresentadora, sem β2m):**
- Sánchez, Chirino & Bjorkman 1999, *Science* — estrutura original de ZAG (soro humano nativo, PDB 1ZAG), pliegue MHC-I sem β2m nem TM; sem discussão de função do glicano (foco no ligante não-peptídico do groove, depois identificado como PEG de cristalização)
- Delker, West, McDermott, Kennedy & Bjorkman 2004, *J Struct Biol* — formas recombinantes de ZAG (PDB 1T7W/X/Y/Z/80), mutagênese N89K/N92T para reduzir heterogeneidade de glicano e viabilizar cristalização — MESMO padrão técnico que Zajonc/CD1a
- Hassan et al. 2008, *Mol Cancer Res* (review) — numeração de referência dos 4 sítios nativos de N-glicosilação do ZAG humano (Asn89, Asn92 [não usado], Asn106, Asn239); Asn239 descrito como o mais volumoso e sialilado (90% no ramo 2,6 de manose)
- Romauch 2020, *Open Biology* — "Zinc-α2-glycoprotein as an inhibitor of amine oxidase copper-containing 3" — ACHADO CENTRAL: função de ZAG depende do seu grau de glicosilação, com direção INVERSA ao visto em CD1/MHC I (ver detalhe abaixo)

**FcRn — nova classe (não antígeno-apresentadora, SIM associada a β2m, liga IgG não peptídeo/lipídeo):**
- (autores não visíveis no extrato) *J Biol Chem* — "N-Glycan Moieties in Neonatal Fc Receptor Determine Steady-state Membrane Distribution and Directional Transport of IgG" — "rodentização" do hFcRn (adição de N-glicanos de rato ao hFcRn humano) — ACHADO CENTRAL: mecanismo #6, glicosilação como sinal de tráfico/polaridade de membrana, NÃO de ligação ao ligante (ver detalhe abaixo)
- Vaughn & Bjorkman 1998, *Structure* — estrutura cristalográfica rFcRn-IgG rato, descreve "carbohydrate handshake": glicano em Asn-128 (domínio α2) do rFcRn contata diretamente o Fc — mecanismo posição-específico distinto do mecanismo #6

## Achados-chave por artigo

**Domnick/Winter (MHC I, PLC):** o glicano de MHC I (Asn86, Glc1Man9GlcNAc2) é reconhecido pelo domínio lectina da calreticulina, estabilizando a conformação aberta do sulco. A GluII remove a glicose terminal SÓ quando um peptídeo de alta afinidade já está carregado (acoplamento alostérico ativo, dinâmico e reversível) — isso é pré-requisito para a saída do pMHC I da PLC em direção à superfície celular.

**Bekker et al. (HLA-A24):** glicosilação em Asn86 observada só parcialmente (um protômero); função proposta é estabilização/empacotamento cristalino. Os autores afirmam explicitamente que NÃO há efeito direto na ligação do peptídeo, porque Asn86 está a ~15 Å do sítio F, sem subunidade adicional interagindo com o glicano na ausência da PLC.

**Zajonc 2003/2005 (CD1a estrutural):** glicosilação nativa heterogênea (número variável de manoses) reduz a qualidade de difração cristalográfica → desmanosilação parcial com α-manosidase de Jack bean melhora a resolução. Sem função biológica discutida nesses artigos. Só 5/8 (2003) ou 2/8 (2005) motivos N-X-S/T modelados na estrutura final.

**Birkinshaw et al. (CD1a-TCR, PDB 4X6D):** o "A' roof" que controla o acesso do TCR ao sulco é formado por uma tríade de resíduos (Arg73, Arg76 em α1; Glu154 em α2) — mecanismo puramente proteico, sem participação de glicano.

**Sriram et al. (CD1d1 murino):** mutar individualmente cada um dos 5 sítios de N-glicosilação afeta diferencialmente o nível de expressão de superfície e a capacidade de ativar células NKT. Mutar os 5 simultaneamente elimina completamente a expressão de CD1d1 e a ativação de NKT.

**Paduraru et al. (CD1d humano):** os 4 glicanos N-ligados estão nos domínios α1/α2, rodeando o sítio de ligação de antígeno. Nenhum é individualmente indispensável para a montagem ou para ligar/apresentar α-galactosilceramida. Mas o "glicano 2" (Asn-42) interage significativamente com AMBAS as cadeias (heavy chain E β2m) — explicando propriedades pouco usuais. Esse mesmo glicano permanece predominantemente sensível a Endo H (forma imatura, rica em manose) mesmo em moléculas MADURAS de CD1d — diferente da maioria dos glicanos N-ligados, que maturam para forma complexa (resistente a Endo H). Explicação proposta: restrições estéricas pelo próprio contato com β2m impedem o acesso das enzimas de Golgi para completar o processamento.

**Mourey et al. (CD1b, lipídeos endógenos):** usando IEF, MS nativo e cristalografia (1.8 Å) de shCD1b nativo (não refolded), identificou-se que o groove vazio contém simultaneamente PC (fosfatidilcolina, cadeias C16/C18 nos canais A'/C', cabeça polar parcialmente exposta e propensa a troca) e um espaçador hidrofóbico C41-C44 sem carga, não ramificado (~619 Da, identidade exata não determinada — possível éster de cera ou 1,3-diacilglicerol), completamente enterrado no canal T'/bolso F'. O volume combinado (~80 carbonos) excede a capacidade máxima do groove (C65-70), deslocando a PC para a fase aquosa e tornando-a propensa a reações de troca. Propõe-se que esse pré-carregamento com lipídeos endógenos durante a biossíntese no RE (possivelmente via MTP) é um mecanismo geral de estabilização estrutural — necessário para proteger o groove hidrofóbico antes do encontro com antígenos reais em compartimentos endocíticos. A N-glicosilação em si (3 sítios preditos) não recebe função atribuída — só é removida tecnicamente para cristalização.

**Bandyopadhyay & Pradhan (CD1d humano — ACHADO CENTRAL):** os 4 glicanos N-ligados do hCD1d se numeram: Glicano 1 = N20, Glicano 2 = N42, Glicano 3 = N108, Glicano 4 = N163. Eliminar os 4 simultaneamente anula a expressão de superfície. Eliminando 3 (deixando só glicano 2), mesmo igualando níveis de expressão via manipulação da sequência Kozak, a estimulação de iNKT foi significativamente inferior ao WT. Mutantes de glicano ÚNICO (motivo N-X-S/T disrupted via S/T→A): NENHUM afetou dobramento/conformação (ligação normal ao Ab conformacional CD1d51.1). Mas Δ1 e Δ2 mostraram redução significativa na estimulação de iNKT; Δ3 e Δ4 sem efeito significativo. Ácido siálico (tratamento com neuraminidase) não afeta conformação mas SIM prejudica estimulação de iNKT — não é só o volume do glicano, mas sua carga terminal.

Docking in silico (CD1d-TCR, PDB 8SGB) confirma hierarquia:

| Ranking | Glicano | Posição | Papel-chave | Impacto da deleção | Score de docking (kcal/mol) |
|---|---|---|---|---|---|
| 1 | Glicano 2 | N42 | "Ponte" estrutural | Alta instabilidade (complexo se desfaz) | −62.92 |
| 2 | Glicano 1 | N20 | Ancora conservada | Instabilidade moderada | −72.55 |
| 3 | Glicano 4 | N163 | Booster de expressão | Baixo rendimento de proteína | −85.93 |
| 4 | Glicano 3 | N108 | Acessório | Mudança mínima | −88.82 |
| — | WT (sem deleção) | — | — | — | −90.25 |

Frase-chave do artigo: *"glycans 1 and 2 are at each end of the α1 α-helix and lie on the same side of the lipid-binding groove"* — ou seja, os glicanos funcionalmente CRÍTICOS (1 e 2) NÃO estão dentro da cavidade hidrofóbica do lipídeo, mas flanqueando as extremidades da hélice α1, do lado do groove que dá para a superfície de reconhecimento do TCR.

**Cruzamento com o levantamento próprio de PDBs do usuário** (múltiplas estruturas de CD1d: 2PO6, 3HUJ, 3TZV, 3U0P, 3VWJ, 3VWK, 4LHU, 4MNG, 4MQ7, 4WO4, 4WW2, 4WWK, 6V7Y, 6V7Z, 6V80, 8SGB, 8SGM, 8SOS): o ÚNICO sítio que geometricamente cai DENTRO de uma hélice (sempre α2, nunca α1) é o equivalente ao Glicano 4 (N163 na numeração de Bandyopadhyay ≈ N157-160 na numeração própria do usuário, com offset de convenção) — e este é precisamente o glicano funcionalmente MENOS importante (só "booster de expressão", quase sem efeito na afinidade de docking). Os glicanos 1 e 2 (funcionalmente críticos) NUNCA caem dentro de uma hélice no levantamento — consistente com estarem nas extremidades/flancos de α1, não dentro do bolso hidrofóbico.

**CONCLUSÃO — resposta à pergunta "a glicosilação de nosso interesse deveria estar no groove":** confirmado (para CD1d) que os glicanos funcionalmente relevantes para o reconhecimento do TCR NÃO estão dentro da cavidade de ligação do lipídeo, mas na periferia/borda da hélice que forma o groove, na face exposta ao TCR — não é um mecanismo de "sensor alostérico do ligante" (como no MHC I) mas de "superfície de reconhecimento direto pelo receptor", modulado ainda pela carga do ácido siálico terminal.

**Pellicci et al. (δ/αβTCR e γδTCR — QUARTO mecanismo, ligado ao Glicano 4/N163 antes descartado):** este artigo descreve um novo tipo de célula T híbrida (δ/αβ), que usa o gene Vδ1 recombinado com Jα/Cα, emparelhado com cadeia TCR-β. Na estrutura do δ/αβTCR híbrido 9B4 ligado a CD1d-α-GalCer, o TCR se encaixa ORTOGONALMENTE (73°) sobre o bolso A' de CD1d — um modo de docking radicalmente distinto do TCR NKT canônico (Vα24-Jα18), que se senta PARALELO sobre o bolso F'. Nesse modo ortogonal, a região de framework do Vδ1 (Asp66δ, Lys71δ) faz contato físico DIRETO com o glicano ligado ao Asn163 do CD1d — o mesmo "Glicano 4" que Bandyopadhyay havia encontrado como o MENOS relevante funcionalmente (só "booster de expressão") quando medido com a hibridoma iNKT canônica. Essas interações mediadas por framework foram análogas às observadas no complexo γδTCR 9C2–CD1d-Ag (Uldrich et al. 2013), sugerindo que esse contato com o glicano N163 é uma característica compartilhada por TCRs de LINHAGEM γδ (puros ou híbridos), não pela linhagem αβ canônica.

**SÍNTESE — a relevância funcional do glicano depende de QUAL TCR reconhece o CD1d:** o Glicano 4 (N163) é dispensável para o reconhecimento pela via αβ canônica (iNKT, docking paralelo sobre F'), mas é um ponto de contato físico direto e específico para TCRs de linhagem γδ (docking ortogonal sobre A'). Isso adiciona um QUARTO mecanismo funcional da glicosilação em CD1 — distinto de: (1) reconhecimento por chaperonas do RE, (2) estabilização da interface heavy chain-β2m, e (3) superfície de reconhecimento para TCR αβ canônico (glicanos 1/2) — que é: (4) ponto de contato estrutural específico para o modo de docking ortogonal de TCRs γδ/híbridos.

## ZAG — Mecanismo #5 (novo: direção inversa, regulado por oxigênio)

**Contexto de ZAG:** proteína do pliegue MHC-I mas SOLÚVEL (sem domínio TM), SEM associação com β2m, NÃO apresenta antígeno a TCR. Função ainda discutida na literatura (fator de depleção de gordura, biomarcador de caquexia). Romauch 2020 identifica um novo parceiro de ligação: AOC3 (amino oxidase, ectoenzima), à qual ZAG inibe alostericamente (não competitivo — Km constante, Vmax reduzida).

**O experimento decisivo:** ZAG murino tem 3 sítios de N-glicosilação (posições 123, 190, 254 com sequência líder). ZAG produzido em HEK293 (glicosilação "normal", banda única) INIBE a AOC3. ZAG produzido em Expi293F (hiperglicosilado, banda difusa/múltipla) NÃO inibe a AOC3. Crucial: eliminar TODOS os sítios de glicosilação (Δ3-ZAG) dá o MESMO potencial inibitório em ambos os hosts de expressão — confirma que é a glicosilação ABERRANTE (hiper-) que prejudica a função, não a ausência de glicano.

**Regulador novo — disponibilidade de oxigênio:** o mimético de hipóxia CoCl2 (estabiliza HIF1-α) normaliza o padrão hiperglicosilado do Expi293F de volta a banda única (como HEK293). Mecanismo proposto: HIF1-α induz PDK → inativa piruvato desidrogenase → reduz acetil-CoA → reduz síntese de UDP-GlcNAc (via hexosamina) → glicanos mais simples/menos ramificados.

**Localização estrutural (levantamento próprio de PDBs, 9 estruturas de ZAG):** 6/9 estruturas com glicosilação confirmada (1T7W/X/Y/Z/80, 1ZAG). TODOS os sítios (Asn85/104/235 em numeração própria ≈ Asn89/106/239 de Hassan et al.) caem em outside_groove_helices — nenhum dentro do groove α1-α2 nem no corpo de hélice (diferente de CD1a/EPCR, segundo nota do próprio levantamento). O sítio 235/239 (domínio α3) é o único com árvore de glicano completa (7 açúcares, ramificada, sialilada) — mas SÓ na estrutura nativa de soro (1ZAG); nas 5 recombinantes de Delker et al., esse mesmo sítio aparece truncado (só NAG), refletindo diferença de processamento entre sistemas de expressão (mesmo padrão que CD1a/CD1b).

**SÍNTESE — Mecanismo #5:** modulação alostérica de uma interação proteína-proteína com um parceiro NÃO relacionado à apresentação de antígeno (AOC3), em direção INVERSA aos mecanismos 1-4 (hiperglicosilação prejudica, não ajuda), regulada por disponibilidade de OXIGÊNIO (via HIF1-α/via da hexosamina) — um input regulatório não visto em MHC I nem CD1 — com os glicanos posicionados fora do groove, consistente com a função não depender da cavidade de ligação do ligante, mas de uma superfície de interação proteica distinta.

## FcRn — Mecanismo #6 (novo: sinal de tráfico/polaridade de membrana, não de ligação)

**Contexto de FcRn:** proteína do pliegue MHC-I, SIM associada a β2m (diferente de ZAG), mas NÃO apresenta antígeno — liga a porção Fc de IgG de forma dependente de pH (ácidos em α2/α3 do FcRn contatam histidinas básicas do IgG). Diferença entre espécies: FcRn humano tem 1 sítio de N-glicano (α2); FcRn de roedor tem 4 (α1, α2, α3 + o compartilhado).

**O experimento de "rodentização":** adicionar os glicanos extras de rato ao FcRn humano, em qualquer combinação:
1. NÃO conferiu ligação a IgG de camundongo (especificidade de espécie não depende só do glicano)
2. SIM redistribuiu o FcRn humano para a superfície APICAL — mesmo UM único glicano extra (em qualquer posição: α1, α2 ou α3) já teve esse efeito, de forma acumulativa/dose-dependente, não sítio-específica
3. Com a "rodentização completa" (4 glicanos), a direção predominante do transporte de IgG foi REVERTIDA, de basolateral→apical (WT humano) para apical→basolateral — idêntica à do rFcRn nativo

**Mecanismo proposto:** os N-glicanos atuam como sinal de endereçamento APICAL que antagoniza/sobrepõe o sinal basolateral codificado na cauda citoplasmática (o determinante clássico já conhecido do tráfico de FcRn). Modelo especulativo: a ligação de IgG poderia "mascarar" o sinal apical do glicano, permitindo que domine temporariamente o motivo basolateral; a liberação do IgG na superfície basolateral (pH neutro) reexporia o glicano, reativando o sinal apical — possível ciclo dependente do estado de ligação.

**Nuance adicional — glicano posição-específico que sim contata o ligante:** diferente do mecanismo acumulativo acima, a literatura prévia (Vaughn & Bjorkman 1998; Martin et al. 2001) descreve que o glicano em Asn-128 (α2) do rFcRn faz contato DIRETO com o Fc do IgG de rato — um "carbohydrate handshake" que estabiliza o complexo. Porém, no presente estudo, adicionar esse mesmo glicano homólogo ao FcRn humano NÃO conferiu ligação a IgG de camundongo — sugerindo que resíduos vizinhos não glicosilados também são necessários para esse efeito específico de ligação.

**SÍNTESE — Mecanismo #6:** os N-glicanos do FcRn atuam como sinal de tráfico intracelular (polaridade apical vs. basolateral) e determinam a direcionalidade do transporte vetorial do ligante (IgG) através do epitélio — de forma ACUMULATIVA/dose-dependente (não sítio-específica), capaz de sobrepor-se ao sinal basolateral da cauda citoplasmática. Isso é completamente independente da função de ligação ao ligante em si (que não muda com a adição/remoção desses glicanos) — o papel é sobre "para onde vai a proteína na célula", não sobre "quão bem se liga ao ligante". Nenhum mecanismo anterior (1-5) tinha mostrado essa função de sinalização de tráfico polarizado.

## Tabela comparativa: MHC I vs. CD1 vs. ZAG vs. FcRn

| Aspecto | MHC I (clássico, na PLC) | CD1 (CD1a / CD1d) | ZAG | FcRn |
|---|---|---|---|---|
| Apresenta antígeno a TCR? | Sim | Sim | NÃO | NÃO |
| Associação com β2m? | Sim | Sim | NÃO | SIM |
| O que liga no "groove"? | Peptídeo | Lipídeo/glicolipídeo | Ligante hidrofóbico pequeno (função debatida) | Não liga via groove — liga Fc de IgG via superfície α2/α3 dependente de pH |
| Glicano principal | Asn86, Glc1Man9GlcNAc2 | Múltiplos sítios (4 em CD1d humano) | 3-4 sítios (murino: 123/190/254) | 1 sítio (humano, α2) vs. 4 sítios (roedor: α1/α2/α3+compartilhado) |
| Localização relativa ao sulco | ~15 Å do sítio F — fora do sulco | Circundam o sítio de ligação, sem função direta dentro do sulco | Todos fora do groove/hélices | Não aplica (sem groove funcional) — glicano Asn128 contata diretamente o ligante (Fc) |
| Papel como sensor alostérico | SIM (do peptídeo carregado) | NÃO (glicanos: reconhecimento TCR/γδTCR) | SIM (do parceiro AOC3, não antígeno) | NÃO — não é sensor, é sinal de tráfico |
| Direção do efeito da glicosilação | Mais glicano processado = liberação permitida | Menos glicano = pior função | Mais glicano (hiper-) = PIOR função (inversa) | Mais glicano = redistribuição apical + reversão de direção de transporte (dose-dependente, não em sentido bom/mau) |
| Regulador upstream da glicosilação | Carga de peptídeo | Não identificado | Disponibilidade de OXIGÊNIO (HIF1-α) | Não identificado (possível ciclo ligação-IgG/exposição do glicano) |
| Papel em tráfico/polaridade de membrana | Não descrito | Não descrito | Não descrito | SIM — mecanismo central: sinal apical acumulativo que antagoniza cauda citoplasmática basolateral |
| Afeta ligação ao ligante? | Sim (via qualidade do peptídeo) | Variável segundo sítio/TCR | Sim (via AOC3) | NÃO — especificidade de espécie por IgG não muda com glicano adicionado/removido |
| Reversibilidade do processo | Sim — dinâmico | Não (CD1d) / direto no TCR | Sim — dinâmico, conforme oxigenação | Sim — dinâmico, possivelmente cíclico com estado de ligação a IgG |
| Uso experimental/técnico | — | Desmanosilação parcial melhora cristalização | Mutagênese N89K/N92T reduz heterogeneidade | "Rodentização" (adição de sítios) para estudar função, não para cristalização |

## Diferença conceitual central

**MHC I:** a glicosilação funciona como um interruptor dinâmico — o estado do glicano reflete o estado do peptídeo carregado e sinaliza isso ativamente (remoção de glicose terminal pela GluII), permitindo a liberação da PLC. Controle de qualidade ativo e responsivo.

**CD1:** a glicosilação funciona de forma mais heterogênea e multifuncional:
1. Andaime estrutural fixo na biogênese (chaperonas do RE)
2. Em pelo menos um caso (CD1d, glicano 2), fica permanentemente "travada" em forma imatura por estar envolvida em manter estável a interface heavy chain-β2m
3. **Em pelo menos dois glicanos (CD1d, glicanos 1 e 2), atua diretamente na superfície de reconhecimento pelo TCR** — não como sensor do ligante lipídico, mas como parte da interface protéica reconhecida pelo receptor, modulada pela carga do ácido siálico terminal

Não há evidência de que o estado do glicano "responda" à presença do lipídeo carregado, como ocorre no MHC I com o peptídeo — em CD1, a função parece ser estrutural/de reconhecimento fixa, não um sensor dinâmico do antígeno.

## Pendente / perguntas abertas

- ~~Confirmar geometricamente (via coordenadas PDB) se algum glicano de CD1a cai dentro da cavidade do sulco~~ → **RESOLVIDO para CD1d**: nenhum glicano cai dentro da cavidade hidrofóbica; o único que cai dentro de uma hélice (sempre α2) é o menos relevante funcionalmente; os funcionalmente críticos (1,2) flanqueiam as extremidades de α1, na face do TCR. Falta confirmar se o mesmo padrão se aplica a CD1a/CD1b/CD1c.
- Buscar se existe algum estudo de CD1a específico (não só CD1d) sobre maturação/sensibilidade a Endo H de seus glicanos.
- Explorar se outras moléculas MHC-like (HLA-E, HLA-G, MR1, CD1b/c) mostram mecanismos alostéricos de glicano similares ao do MHC I clássico, ou o mecanismo de "superfície de reconhecimento TCR" recém-visto em CD1d.
- Verificar se o mecanismo do ácido siálico terminal (carga negativa, não só volume do glicano) se replica em outros CD1 ou no MHC I/PLC.
- Investigar se outros TCRs de linhagem γδ (além de 9C2 e 9B4) fazem contato semelhante com o glicano N163/Glicano 4 em outras estruturas de CD1d, e se um padrão análogo existe em CD1a/b/c com seus respectivos TCRs γδ conhecidos.
- ZAG: confirmar se o sítio de ligação a AOC3 em ZAG está perto de algum dos 3 glicanos (todos fora do groove) ou numa região completamente distinta da molécula; o artigo não localiza estruturalmente o epítopo de ligação a AOC3.
- ZAG: verificar se o mecanismo de regulação por oxigênio/HIF1-α se replica em algum outro membro do pliegue MHC (MHC I, CD1, EPCR), ou é exclusivo do ZAG.
- Explorar EPCR (mencionado no próprio levantamento de PDBs como comparação com CD1a/ZAG) como possível próxima classe a revisar.
- FcRn: identificar quais resíduos vizinhos (não glicosilados) são necessários, junto ao glicano homólogo ao Asn-128, para conferir ligação cruzada de espécie — o estudo de rodentização não conseguiu replicar isso só com o glicano.
- FcRn: testar diretamente se a ligação de IgG efetivamente "mascara" o glicano apical (hipótese especulativa dos autores, não testada no artigo) — possível experimento com IgG ligada de forma constitutiva vs. mutantes que não dissociam em pH neutro.
- Verificar se o mecanismo de "sinal de tráfico por glicano" (FcRn) aparece em algum outro membro do pliegue MHC com tráfico polarizado conhecido (ex.: CD1 em células dendríticas/Langerhans).
