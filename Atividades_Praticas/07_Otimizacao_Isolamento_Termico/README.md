# Atividade Prática 07 - Otimização da Espessura de Isolamento Térmico (Razão Áurea e Interpolação Quadrática)

> Atividade prática proposta em aula para treinar a otimização unidimensional sem derivadas. Não é um PPC. Está ligada ao [PPC4](../../PPC_04_Aclive_Maximo_Barra/): lá o passo do gradiente descendente sai de uma fórmula fechada (a função é quadrática); para funções gerais, esse passo é uma minimização em uma variável, que pode ser feita pelos métodos desta atividade.

## 1. Resumo operacional

Uma tubulação industrial transporta fluido quente a $`T_i`$ constante. Revesti-la com isolante reduz a perda de calor, mas o isolante custa dinheiro. A pergunta é: **qual espessura $`e`$ de isolante minimiza o custo total** (energia perdida durante a operação + isolante instalado)?

O programa monta a função de custo $`C(e)`$ e a minimiza de **duas formas, sem usar nenhuma derivada para localizar o mínimo**:

1. **Razão áurea:** reduz um intervalo $`[a, b]`$ que contém o mínimo, em fator constante $`\tau = 0{,}618034`$ por avaliação de $`C`$.
2. **Interpolação quadrática:** ajusta uma parábola a três pontos e usa o vértice como nova estimativa, com proteções para quando a parábola não é confiável.

Depois compara os dois métodos (principalmente pelo número de avaliações de $`C`$), estuda o efeito do preço da energia e do tempo de operação, e confere o resultado com verificações independentes.

Dados do problema:

| Grandeza | Símbolo | Valor | Unidade |
|---|---|---|---|
| Raio externo da tubulação | $`r_1`$ | 0,040 | m |
| Comprimento | $`L`$ | 20 | m |
| Temperatura na interface tubo-isolante | $`T_i`$ | 180 | °C |
| Temperatura ambiente | $`T_\infty`$ | 40 | °C |
| Condutividade térmica do isolante | $`k`$ | 0,045 | W/(m·K) |
| Coeficiente de convecção externa | $`h`$ | 12 | W/(m²·K) |
| Tempo acumulado de operação | $`t`$ | 30 000 | h |
| Preço da energia térmica reposta | $`p_E`$ | 0,70 | R\$/kWh |
| Custo instalado do isolante | $`c_I`$ | 9 000 | R\$/m³ |
| Intervalo admissível | $`e`$ | [0; 0,12] | m |

## 2. Fundamentação matemática

Condução radial unidimensional em regime permanente, propriedades constantes, convecção externa; sem resistência da parede metálica nem da película interna, sem radiação. Com raio externo $`r_2 = r_1 + e`$, as resistências térmicas por metro de tubo são

```math
R'_{cond}(e) = \frac{\ln\left[(r_1 + e)/r_1\right]}{2\pi k}, \qquad R'_{conv}(e) = \frac{1}{2\pi h\,(r_1 + e)}
```

e a perda de calor por metro é

```math
q'(e) = \frac{T_i - T_\infty}{R'_{cond}(e) + R'_{conv}(e)} \quad [\text{W/m}]
```

A potência perdida é $`\dot Q = L\,q'`$. Os custos em reais são

```math
C_E(e) = p_E\,\frac{L\,q'(e)\,t}{1000}, \qquad C_I(e) = c_I\,\pi L\left[(r_1 + e)^2 - r_1^2\right], \qquad C(e) = C_E(e) + C_I(e)
```

O fator 1000 converte W·h em kWh. $`C_E`$ **decresce** com $`e`$ (menos perda) e $`C_I`$ **cresce** com $`e`$ (mais volume de isolante); a soma tem um mínimo interno, onde a economia marginal de energia iguala o custo marginal de isolante.

**Raio crítico.** $`r_c = k/h`$. Para $`r_1 < r_c`$, um pouco de isolante *aumenta* a perda (a área de convecção cresce mais que a resistência de condução). Para $`r_1 > r_c`$, qualquer isolante reduz a perda.

![Custo de energia, de isolante e total](outputs/custo_vs_espessura.png)

## 3. Algoritmos implementados

### 3.1 Razão áurea (`razao_aurea`)

Dois pontos internos dividem $`[a, b]`$ na razão áurea: $`x_1 = b - \tau(b - a)`$ e $`x_2 = a + \tau(b - a)`$. Em cada iteração:

1. Se $`f(x_1) > f(x_2)`$, o mínimo está em $`[x_1, b]`$: faz-se $`a \leftarrow x_1`$, $`x_1 \leftarrow x_2`$ (reaproveita o valor $`f_2`$) e calcula-se **um** novo $`x_2 = a + \tau(b - a)`$.
2. Senão, o mínimo está em $`[a, x_2]`$: faz-se $`b \leftarrow x_2`$, $`x_2 \leftarrow x_1`$ (reaproveita $`f_1`$) e calcula-se **um** novo $`x_1 = b - \tau(b - a)`$.
3. O intervalo encolhe pelo fator $`\tau`$ e a iteração custa **uma** avaliação de $`C`$. Para quando $`b - a \le 10^{-6}`$ m (limite de 200 iterações).

O resultado é $`e_{min} = (a + b)/2`$. A contagem de avaliações é $`2 + (\text{iterações}) + 1`$: dois pontos iniciais, um por iteração e um em $`e_{min}`$.

### 3.2 Interpolação quadrática (`interpolacao_quadratica`)

Mantém três pontos $`x_1 < x_2 < x_3`$ com $`f(x_2) < f(x_1)`$ e $`f(x_2) < f(x_3)`$ (o mínimo está "preso"). Em cada iteração:

1. Diferenças divididas: $`d_1 = \dfrac{f_2 - f_1}{x_2 - x_1}`$, $`A = \dfrac{\frac{f_3 - f_2}{x_3 - x_2} - d_1}{x_3 - x_1}`$, $`B = d_1 - A(x_1 + x_2)`$.
2. Vértice: $`x_{novo} = -B/(2A)`$, e $`f_{novo} = C(x_{novo})`$.
3. Atualização da tripla (quatro regras): se $`x_{novo} < x_2`$ e $`f_{novo} < f_2`$, a tripla vira $`(x_1, x_{novo}, x_2)`$; se $`x_{novo} < x_2`$ e $`f_{novo} \ge f_2`$, $`(x_{novo}, x_2, x_3)`$; se $`x_{novo} > x_2`$ e $`f_{novo} < f_2`$, $`(x_2, x_{novo}, x_3)`$; se $`x_{novo} > x_2`$ e $`f_{novo} \ge f_2`$, $`(x_1, x_2, x_{novo})`$.

**Proteções.** A parábola só serve se tiver mínimo e se o vértice cair em um lugar útil. Nestes casos o código faz, naquela iteração, um passo de razão áurea no intervalo corrente (e registra o motivo): $`A \le 0`$ ou numericamente muito pequeno ($`A`$ abaixo de $`10^{-12}`$ vezes a escala de $`f`$ por largura ao quadrado); vértice fora de $`(x_1, x_3)`$; vértice praticamente igual a $`x_1`$ ou $`x_3`$. A tripla inicial inválida (sem mínimo preso) é recusada com `ValueError`.

**Critérios de parada.** O critério principal é a largura $`x_3 - x_1 < 10^{-6}`$ m. Mas, na interpolação, um extremo da tripla costuma ficar parado enquanto $`x_2`$ já convergiu, e **a largura estagna** (aqui, em $`2 \times 10^{-3}`$ m). Por isso o programa tem dois modos:

- **Para pelo vértice (padrão):** para quando o vértice coincide com $`x_2`$ (a parábola diz que $`x_2`$ já é o mínimo), informando esse motivo. Também se monitora $`\lvert \Delta x_2 \rvert`$ a cada iteração.
- **Modo estrito:** só a largura encerra; quando o vértice coincide com $`x_2`$, faz um passo de razão áurea para forçar o encolhimento do intervalo.

![Primeira parábola e redução do intervalo](outputs/parabola_e_convergencia.png)

## 4. Organização da pasta

```
07_Otimizacao_Isolamento_Termico/
├── README.md                    Este arquivo
├── main.py                      Script principal: exploração, métodos, comparação, estudos, verificações
├── problema_isolamento.py       Dados e função objetivo C(e); sem método numérico
├── metodos_otimizacao.py        Razão áurea e interpolação quadrática (genéricos, servem para qualquer f(x))
├── graficos.py                  Gera as figuras de outputs/ (usa matplotlib)
└── outputs/
    ├── resultados.txt           Relatório gerado pelo main.py
    ├── curva_de_custo.txt       Tabela de e, C_E, C_I e C (121 pontos)
    ├── custo_vs_espessura.png   Figura: C, C_E e C_I e o mínimo
    ├── parabola_e_convergencia.png  Figura: primeira parábola e largura do intervalo por avaliação
    └── espessura_otima_vs_preco.png Figura: espessura ótima em função de p_E e de t
```

## 5. Dicionário de variáveis

### `problema_isolamento.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `raio_externo_tubo` | $`r_1`$ | m | float |
| `comprimento_tubo` | $`L`$ | m | float |
| `temperatura_interface` | $`T_i`$ | °C | float |
| `temperatura_ambiente` | $`T_\infty`$ | °C | float |
| `condutividade_isolante` | $`k`$ | W/(m·K) | float |
| `coeficiente_conveccao` | $`h`$ | W/(m²·K) | float |
| `tempo_operacao_base` | $`t`$ do caso base | h | float |
| `preco_energia_base` | $`p_E`$ do caso base | R\$/kWh | float |
| `custo_isolante_por_volume` | $`c_I`$ | R\$/m³ | float |
| `espessura_minima`, `espessura_maxima` | limites de $`e`$ | m | float |
| `espessura` (argumento) | $`e`$ | m | float |
| `raio_externo` | $`r_2 = r_1 + e`$ | m | float |
| `resistencia_conducao`, `resistencia_conveccao` | $`R'_{cond}`$ e $`R'_{conv}`$ | m·K/W | float |
| `perda_total` | $`L\,q'`$ | W | float |
| `volume_do_isolante` | $`\pi L\,[(r_1 + e)^2 - r_1^2]`$ | m³ | float |
| `preco_energia`, `tempo_operacao` (argumentos) | $`p_E`$ e $`t`$ recebidos pelas funções | R\$/kWh e h | float |

### `metodos_otimizacao.py`

Os nomes são genéricos: servem para qualquer $`f(x)`$.

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `razao_aurea_tau` | $`\tau = (\sqrt 5 - 1)/2`$ | - | float |
| `curvatura_minima_relativa` | limite de $`A`$ "numericamente pequeno" ($`10^{-12}`$) | - | float |
| `funcao` | função $`f`$ a minimizar | - | função |
| `limite_inferior`, `limite_superior` | $`a`$ e $`b`$ da razão áurea | m | float |
| `tolerancia` | tolerância de largura ($`10^{-6}`$) | m | float |
| `max_iteracoes` | limite de iterações | - | int |
| `a`, `b` | extremos correntes do intervalo | m | float |
| `x1`, `x2`, `x3` | pontos internos (razão áurea) ou tripla da parábola | m | float |
| `f1`, `f2`, `f3` | $`f`$ nesses pontos | R\$ | float |
| `avaliacoes` | contador de avaliações de $`f`$ | - | int |
| `iteracao` | contador de iterações | - | int |
| `d1`, `a_parabola`, `b_parabola` | $`d_1`$, $`A`$ e $`B`$ da parábola | - | float |
| `curvatura_minima` | menor $`A`$ aceito nesta iteração | - | float |
| `x_novo`, `f_novo` | vértice e $`f`$ nele (ou ponto do passo de proteção) | m e R\$ | float |
| `motivo` | texto da proteção acionada (ou `None`) | - | str |
| `tipo_de_passo` | `"parábola"` ou `"razão áurea"` | - | str |
| `protecoes` | lista de (iteração, motivo) | - | list de tuplas |
| `historico` | uma linha por iteração (tupla na razão áurea; dicionário na interpolação) | - | list |
| `parar_pelo_vertice` | escolhe o modo de parada da interpolação | - | bool |
| `convergiu`, `situacao` | indicador e texto de situação final | - | bool e str |

### `main.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `espessuras_de_exploracao` | pontos do item 4 (0 a 0,12) | m | list de float |
| `tolerancia_espessura` | tolerância dos dois métodos | m | float |
| `max_iteracoes` | limite de iterações (200) | - | int |
| `tripla_inicial` | $`(x_1, x_2, x_3)`$ = (0,04; 0,07; 0,11) | m | tupla de float |
| `triplas_alternativas` | outras triplas, para a questão 12d | m | list de tuplas |
| `precos_investigados` | 0,35; 0,70; 1,05; 1,40 | R\$/kWh | list de float |
| `tempos_investigados` | tempos de operação da questão 12f | h | list de float |
| `pontos_da_varredura_fina` | pontos da varredura de força bruta | - | int |
| `tolerancia_de_referencia` | tolerância da razão áurea de referência ($`10^{-10}`$) | m | float |
| `passo_da_derivada_numerica`, `passo_da_segunda_diferenca` | passos das diferenças centrais de verificação | m | float |
| `funcao_custo` | $`C(e)`$ com $`p_E`$ e $`t`$ do caso base | R\$ | função |
| `res_aurea`, `res_quadratica`, `res_estrito` | dicionários de resultado dos métodos | - | dict |
| `estudo` | lista de dicionários, um por preço ou tempo | - | list de dict |
| `relatorio` | linhas de texto do relatório | - | list de str |

## 6. Dependências e bibliotecas

- `main.py`, `problema_isolamento.py` e `metodos_otimizacao.py`: apenas a biblioteca padrão do Python 3 (`math` e `os`). Nenhum pacote precisa ser instalado, e nenhum otimizador pronto é usado.
- `graficos.py`: **matplotlib** (`pip install matplotlib`), usado somente para os gráficos.

## 7. Entradas e saídas (I/O)

**Entradas:** não há arquivos de entrada. Os dados do problema ficam no início de `problema_isolamento.py`; a configuração dos métodos e dos estudos (tolerância, tripla inicial, preços, tempos) fica no início de `main.py`.

**Saídas:**
- Console: dados; exploração do item 4; iterações da razão áurea e da interpolação (nos dois modos); tabela comparativa; outras triplas iniciais; estudos de $`p_E`$ e de $`t`$; raio crítico; verificações independentes.
- `outputs/resultados.txt`: o mesmo relatório do console.
- `outputs/curva_de_custo.txt`: $`e`$, $`C_E`$, $`C_I`$ e $`C`$ em 121 pontos de $`[0; 0{,}12]`$ m.
- `outputs/*.png`: figuras geradas por `graficos.py`.

## 8. Procedimentos de execução

Dentro da pasta `07_Otimizacao_Isolamento_Termico`:

```bash
python main.py       # roda tudo e gera outputs/resultados.txt e outputs/curva_de_custo.txt
python graficos.py   # gera as figuras em outputs/
```

Também funciona a partir da raiz do repositório (por exemplo, `python Atividades_Praticas/07_Otimizacao_Isolamento_Termico/main.py`); as saídas são sempre salvas na pasta `outputs/` desta atividade.

## 9. Resultados

**Exploração (item 4).** Com $`p_E = 0{,}70`$ e $`t = 30\,000`$ h:

| $`e`$ (m) | $`q'`$ (W/m) | $`C_E`$ (R\$) | $`C_I`$ (R\$) | $`C`$ (R\$) |
|---|---|---|---|---|
| 0,00 | 422,23 | 177 336,62 | 0,00 | 177 336,62 |
| 0,02 | 84,59 | 35 526,81 | 1 130,97 | 36 657,79 |
| 0,04 | 53,49 | 22 465,96 | 2 714,34 | 25 180,30 |
| 0,06 | 41,50 | 17 430,77 | 4 750,09 | 22 180,86 |
| 0,08 | 35,03 | 14 714,46 | 7 238,23 | 21 952,68 |
| 0,10 | 30,94 | 12 993,10 | 10 178,76 | 23 171,86 |
| 0,12 | 28,08 | 11 793,24 | 13 571,68 | 25 364,92 |

O menor valor da tabela é $`e = 0{,}08`$ m, e o mínimo está entre 0,06 e 0,10 m.

**Comparação dos métodos (item 9)**, tolerância de $`10^{-6}`$ m em todos:

| Resultado | Razão áurea | Interpolação quadrática (para pelo vértice) | Interpolação quadrática (modo estrito) |
|---|---|---|---|
| Espessura ótima (m) | 0,07206441 | 0,07206472 | 0,07206415 |
| Custo mínimo (R\$) | 21 827,17 | 21 827,17 | 21 827,17 |
| Número de iterações | 25 | 5 | 17 |
| Avaliações de $`C(e)`$ | 28 | 8 | 20 |
| Passos de proteção | - | 0 | 12 (razão áurea) |
| Situação | convergiu: $`b - a = 7{,}15 \times 10^{-7}`$ | convergiu: vértice coincide com $`x_2`$ ($`4{,}4 \times 10^{-7}`$ m); largura final $`2{,}07 \times 10^{-3}`$ m | convergiu: $`x_3 - x_1 = 9{,}36 \times 10^{-7}`$ m |

A **espessura ótima é $`e^* \approx 72{,}06`$ mm**, com custo total de **R\$ 21 827,17**: R\$ 15 630,33 de energia ($`q' = 37{,}22`$ W/m) e R\$ 6 196,85 de isolante. Sem isolante, o custo é R\$ 177 336,62.

**Outras triplas iniciais (questão 12d):**

| $`x_1`$ | $`x_2`$ | $`x_3`$ | Situação | $`e_{min}`$ (m) | Iterações | Avaliações (vértice) | Avaliações (estrito) |
|---|---|---|---|---|---|---|---|
| 0,04 | 0,07 | 0,11 | válida | 0,07206472 | 5 | 8 | 20 |
| 0,01 | 0,06 | 0,12 | válida | 0,07206498 | 8 | 11 | 24 |
| 0,05 | 0,08 | 0,12 | válida | 0,07206507 | 10 | 13 | 26 |
| 0,06 | 0,07 | 0,08 | válida | 0,07206490 | 4 | 7 | 18 |
| 0,02 | 0,05 | 0,10 | inválida | - | - | - | - |
| 0,03 | 0,04 | 0,05 | inválida | - | - | - | - |
| 0,00 | 0,03 | 0,12 | inválida | - | - | - | - |

As triplas inválidas não prendem o mínimo ($`C(x_2)`$ não é menor que ambos os vizinhos) e são recusadas pela verificação do item 7.

**Preço da energia (item 10)**, razão áurea, demais parâmetros fixos:

| $`p_E`$ (R\$/kWh) | $`e^*`$ (m) | $`C_E`$ (R\$) | $`C_I`$ (R\$) | $`C`$ (R\$) | $`C_E / C`$ |
|---|---|---|---|---|---|
| 0,35 | 0,053967 | 9 298,54 | 4 088,37 | 13 386,92 | 69,5% |
| 0,70 | 0,072064 | 15 630,33 | 6 196,85 | 21 827,17 | 71,6% |
| 1,05 | 0,085032 | 21 320,22 | 7 935,54 | 29 255,76 | 72,9% |
| 1,40 | 0,095501 | 26 647,95 | 9 477,84 | 36 125,79 | 73,8% |

**Tempo de operação (questão 12f)**, $`p_E = 0{,}70`$ R\$/kWh:

| $`t`$ (h) | 30 000 | 15 000 | 7 500 | 3 000 | 1 000 |
|---|---|---|---|---|---|
| $`e^*`$ (m) | 0,072064 | 0,053967 | 0,039989 | 0,026292 | 0,015079 |
| $`C`$ (R\$) | 21 827,17 | 13 386,92 | 8 330,83 | 4 539,84 | 2 239,13 |

![Espessura ótima em função de p_E e de t](outputs/espessura_otima_vs_preco.png)

Relatório completo em [`outputs/resultados.txt`](outputs/resultados.txt).

## 10. Questões para discussão

Respostas às questões do enunciado, com base nos resultados acima.

**Item 4. Qual é o compromisso entre gasto energético e investimento?**
$`C_E`$ cai muito rápido nos primeiros centímetros (de R\$ 177 mil sem isolante para R\$ 35 mil com 2 cm) e depois cai cada vez mais devagar, enquanto $`C_I`$ cresce com o volume de isolante, que aumenta com $`r_2^2`$. No começo, cada centímetro de isolante economiza muito mais energia do que custa; mais adiante, passa a custar mais do que economiza. O mínimo de $`C`$ fica onde os dois efeitos se equilibram: $`e^* \approx 72`$ mm.

**Item 9. Por que o número de avaliações de $`C(e)`$ é uma medida relevante de custo computacional?**
Em um problema real, avaliar a função objetivo costuma ser a parte cara: pode ser uma simulação de escoamento, um modelo de elementos finitos ou até um experimento. As contas internas do método (somas, comparações, uma parábola) são desprezíveis perto disso. Então o tempo total é, aproximadamente, (avaliações) × (custo de uma avaliação). Aqui $`C(e)`$ é uma fórmula fechada e custa microssegundos, mas a contagem continua sendo o indicador que se generaliza para problemas maiores.

**Item 11. O raio crítico: a adição inicial de isolante aumenta ou diminui a perda?**
$`r_c = k/h = 0{,}045/12 = 0{,}00375`$ m, bem menor que $`r_1 = 0{,}040`$ m. Como $`r_1 > r_c`$, qualquer espessura de isolante **diminui** a perda desde o início: o programa confirma que $`q'(e)`$ é estritamente decrescente em 12 001 pontos de $`[0; 0{,}12]`$ m, de 422,23 W/m (sem isolante) a 37,22 W/m em $`e^*`$ (91,2% a menos). O raio crítico trata só da taxa de calor; a espessura de mínimo custo ($`72`$ mm) é outra coisa, pois a perda continua caindo além dela, mas o isolante extra custa mais do que economiza.

**a) Qual mecanismo físico faz a perda diminuir com a espessura?**
O aumento da resistência térmica de condução, $`R'_{cond} = \ln(r_2/r_1)/(2\pi k)`$, que cresce com $`e`$. A resistência de convecção $`R'_{conv} = 1/(2\pi h r_2)`$ diminui com $`e`$ (a superfície externa fica maior), mas, como $`k`$ é pequeno e $`r_1 > r_c`$, o ganho em condução supera essa perda. Em $`e = 0{,}02`$ m, por exemplo, $`R'_{cond}`$ vale 1,434 m·K/W e $`R'_{conv}`$, 0,221 m·K/W, contra 0 e 0,332 m·K/W sem isolante.

**b) Por que minimizar só $`C_E`$ não é o problema econômico completo?**
$`C_E`$ é decrescente em todo o intervalo, então seu mínimo estaria no limite superior, $`e = 0{,}12`$ m (R\$ 11 793). Mas nesse ponto o custo total é R\$ 25 364,92, mais alto que o mínimo de R\$ 21 827,17. O problema completo precisa do investimento $`C_I`$: o projeto ótimo não é o que perde menos calor, e sim o que custa menos no total.

**c) Qual é a principal diferença entre a atualização do intervalo na razão áurea e a construção de novas aproximações na interpolação quadrática?**
Na razão áurea, o intervalo diminui por um fator **fixo** $`\tau`$ a cada avaliação, e os valores de $`C`$ só servem para **comparar** (qual lado descartar). Isso é lento (convergência linear), porém seguro: o mínimo nunca sai do intervalo. Na interpolação quadrática, os valores de $`C`$ são usados para **construir um modelo** (a parábola), e o novo ponto vai para onde o modelo prevê o mínimo, em qualquer posição. Perto do mínimo de uma função suave isso é bem mais rápido, mas não há garantia de encolhimento do intervalo, e a parábola pode ser ruim (daí as proteções).

**d) Qual método exigiu menos avaliações? A resposta se manteve com outros pontos iniciais?**
A interpolação quadrática: 8 avaliações contra 28 da razão áurea. Com os outros pontos iniciais válidos, ela usou entre 7 e 13 avaliações, sempre menos que 28. Para a comparação ser justa, deve-se lembrar que os critérios de parada são diferentes: a razão áurea mede a largura do intervalo, enquanto a interpolação (no padrão) para quando a parábola já concorda com $`x_2`$ e deixa o intervalo largo (cerca de $`2 \times 10^{-3}`$ m). No modo estrito, que também exige largura menor que $`10^{-6}`$ m, a interpolação precisa de 18 a 26 avaliações, ainda menos que 28, mas com folga menor; nesse modo, os últimos 12 passos são de razão áurea. Triplas iniciais que não prendem o mínimo são recusadas pelo programa; entre as válidas, a escolha dos pontos muda o custo (de 7 a 13 avaliações no padrão).

**e) Por que é importante impor limites físicos para a espessura?**
Porque o modelo só vale em uma faixa: espessura negativa não existe e faria o logaritmo de $`R'_{cond}`$ ficar inválido ($`r_1 + e`$ deve ser positivo); espessuras muito grandes tornariam o modelo simplificado (propriedades constantes, sem radiação) menos realista e podem ser inviáveis por espaço, peso e suporte da tubulação. Os limites também são o que fecha o intervalo de busca. Sem eles, uma parábola mal condicionada pode propor um vértice absurdo (negativo ou enorme). O código recusa $`e < 0`$ com um erro explícito.

**f) Se a tubulação operasse por muito menos tempo, como a espessura ótima mudaria?**
Diminuiria. $`C_E`$ é proporcional a $`t`$: menos tempo significa menos energia perdida para economizar, então menos isolante se paga. Os resultados confirmam: $`e^*`$ = 72,06 mm (30 000 h), 53,97 mm (15 000 h), 39,99 mm (7 500 h), 26,29 mm (3 000 h) e 15,08 mm (1 000 h). Como $`C_E`$ depende só do produto $`p_E \cdot t`$, reduzir $`t`$ pela metade equivale a reduzir $`p_E`$ pela metade (ambos dão $`e^* = 0{,}05396719`$ m).

**Item 10. Como interpretar fisicamente a tendência de $`e^*`$ com $`p_E`$?**
$`e^*`$ cresce com o preço da energia: 54,0; 72,1; 85,0 e 95,5 mm para 0,35; 0,70; 1,05 e 1,40 R\$/kWh. Energia mais cara aumenta o valor de cada watt que o isolante evita perder, então vale a pena investir mais em isolante. O crescimento tem retornos decrescentes (+18,1; +13,0; +10,5 mm a cada aumento de R\$ 0,35/kWh), pois as camadas externas economizam cada vez menos. A parcela de energia no custo total sobe pouco (69,5% a 73,8%).

## 11. Validação metodológica

**a) Valor sem isolante.** Em $`e = 0`$ só há convecção, e $`q'(0) = (T_i - T_\infty)\,2\pi h r_1 = 422{,}2301`$ W/m, igual ao valor calculado pela função (os dois valores impressos coincidem nas quatro casas decimais).

**b) Varredura de força bruta.** Uma varredura de $`C(e)`$ em 12 001 pontos ($`\Delta e = 10^{-5}`$ m) dá $`e = 0{,}07206`$ m e custo de R\$ 21 827,17, diferindo da razão áurea em $`4{,}4 \times 10^{-6}`$ m (dentro do passo da varredura). A varredura também confere cada preço do estudo do item 10.

**c) Razão áurea de referência.** Com tolerância $`10^{-10}`$ m, $`e = 0{,}0720642079`$ m. A razão áurea de $`10^{-6}`$ m difere $`2{,}0 \times 10^{-7}`$ m, e a interpolação quadrática, $`5{,}2 \times 10^{-7}`$ m: os dois métodos concordam entre si e com a referência dentro da tolerância.

**d) Derivada numérica, só para conferir.** A derivada por diferença central no ponto encontrado é $`dC/de = 0{,}84`$ R\$/m (contra $`-2{,}71 \times 10^5`$ R\$/m em $`e = 0{,}04`$ m), isto é, praticamente zero em comparação com a escala da função. A segunda diferença é $`4{,}28 \times 10^6`$ R\$/m², positiva: é um mínimo. Essas derivadas **não** são usadas na busca.

**e) Número de iterações da razão áurea.** O número previsto, $`\lceil \ln(\text{tol}/(b - a))/\ln \tau \rceil`$, é 25, igual ao obtido.

**f) Equivalência $`p_E \cdot t`$.** Reduzir $`t`$ pela metade e reduzir $`p_E`$ pela metade dão a mesma espessura ótima (idênticas até o último dígito impresso).

**g) Por que uma tolerância de $`10^{-6}`$ m é suficiente (e muito mais que o necessário).** Perto do mínimo, $`C`$ é plana: com $`C'' = 4{,}28 \times 10^6`$ R\$/m², um erro de 1 mm em $`e`$ muda o custo em apenas $`\tfrac12 C''\,(10^{-3})^2 \approx`$ R\$ 2 (cerca de 0,01%). Pelo mesmo motivo, a primeira parábola, com vértice em 78,0 mm, já dá um custo apenas R\$ 71,36 (0,33%) acima do mínimo. Uma tolerância menor que cerca de $`10^{-9}`$ m não faria sentido: nessa escala o arredondamento da própria função ($`\sqrt{2\varepsilon\,C/C''}`$, com $`\varepsilon`$ o épsilon de máquina) domina, e a referência de $`10^{-10}`$ m não deve ser lida além disso.

## 12. Bibliografia específica

- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Capítulo sobre otimização unidimensional: busca da razão áurea e interpolação quadrática.)
- INCROPERA, Frank P. et al. *Fundamentos de transferência de calor e de massa*. 6. ed. Rio de Janeiro: LTC, 2008. (Resistências térmicas em geometria cilíndrica e raio crítico de isolamento.)
- UNIVERSIDADE DE BRASÍLIA. Departamento de Engenharia Mecânica. *Atividade Prática de Programação: Otimização Unidimensional da Espessura de Isolamento Térmico*. Brasília: UnB, 2026. Material da disciplina Cálculo Numérico Aplicado (ENM0227).
