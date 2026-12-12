# Extra em Python - Seleção e Operação de uma Bomba Centrífuga

> Programa extracurricular (não é PPC nem atividade da disciplina). Um único problema de engenharia resolvido em seis questões encadeadas, cada uma com um método numérico diferente: sistema linear, otimização unidimensional e raízes de funções e de polinômios.

## 1. Resumo operacional

Uma bomba centrífuga vai operar em uma instalação com desnível estático $`H_0`$ e perdas proporcionais a $`Q^2`$. O fabricante fornece quatro ensaios de rendimento. O programa:

1. **Q1:** ajusta a curva de rendimento $`\eta(Q)`$ (cúbica) pelos quatro ensaios, resolvendo um sistema linear 4 x 4 por eliminação gaussiana com pivoteamento parcial;
2. **Q2:** grava a tabela $`\eta(Q)`$, $`H_b(Q)`$ e $`H_s(Q)`$ em `outputs/curva.dat` e compara a curva com os ensaios;
3. **Q3:** acha o ponto de melhor rendimento (BEP, *best efficiency point*) pela razão áurea;
4. **Q4:** acha a faixa de vazões com $`\eta \ge 60\%`$ pela falsa posição e confere as raízes pelo método de Bairstow;
5. **Q5:** acha o ponto de operação ($`H_b = H_s`$) por Newton-Raphson e pela secante;
6. **Q6:** acha a vazão de menor consumo específico de energia pela interpolação quadrática e repete as Questões 5 e 6 para $`H_0`$ = 15, 25, 35 e 45 m.

| Grandeza | Símbolo | Valor | Unidade |
|---|---|---|---|
| Desnível estático | $`H_0`$ | 25 (Q6: 15 a 45) | m |
| Coeficiente de perdas | $`K`$ | 0,0065 | m/(m³/h)² |
| Massa específica da água | $`\rho`$ | 1000 | kg/m³ |
| Gravidade | $`g`$ | 9,81 | m/s² |
| Rendimento mínimo aceitável | $`\eta_{min}`$ | 60 | % |
| Ensaios $`(Q, \eta)`$ | - | (0; 0), (20; 42,6), (40; 76,7), (60; 51,1) | (m³/h; %) |

## 2. Fundamentação matemática

**Curvas do problema.** A bomba fornece a altura $`H_b`$, a instalação exige $`H_s`$, e o consumo específico de energia é a energia elétrica gasta por metro cúbico bombeado:

```math
H_b(Q) = 52 - 0{,}0040\,Q^2, \qquad H_s(Q) = H_0 + K\,Q^2, \qquad e(Q) = \frac{\rho\, g\, H_s(Q)}{\eta(Q)\cdot 3{,}6\times10^{6}}\ \ [\text{kWh/m}^3]
```

(o fator $`3{,}6\times10^{6}`$ converte J/m³ em kWh/m³).

**Q1, curva de rendimento.** A cúbica $`\eta(Q) = a_3Q^3 + a_2Q^2 + a_1Q + a_0`$ passa pelos quatro ensaios. Cada ensaio dá uma equação, e o sistema é

```math
\begin{bmatrix} Q_1^3 & Q_1^2 & Q_1 & 1 \\ \vdots & \vdots & \vdots & \vdots \\ Q_4^3 & Q_4^2 & Q_4 & 1 \end{bmatrix}
\begin{Bmatrix} a_3 \\ a_2 \\ a_1 \\ a_0 \end{Bmatrix} = \begin{Bmatrix} \eta_1 \\ \vdots \\ \eta_4 \end{Bmatrix}
```

Com os ensaios na ordem da tabela, a primeira linha ($`Q = 0`$) é $`[0\ 0\ 0\ 1]`$: o pivô $`A_{11}`$ é zero e a eliminação ingênua dividiria por zero. O pivoteamento parcial troca essa linha pela de maior $`|A_{i1}|`$ ($`Q = 60`$).

**Q3, ponto de melhor rendimento.** A razão áurea mantém dois pontos internos $`x_1 = b - \varphi(b - a)`$ e $`x_2 = a + \varphi(b - a)`$, com $`\varphi = (\sqrt5 - 1)/2`$, e descarta a parte do intervalo em que o máximo não pode estar. Cada iteração reaproveita um dos pontos e faz só uma avaliação nova.

**Q4, faixa aceitável.** Os limites da faixa são as raízes de $`f(Q) = \eta(Q) - 0{,}60`$. A falsa posição usa a raiz da reta que liga $`(a, f(a))`$ a $`(b, f(b))`$:

```math
Q_r = \frac{a\, f(b) - b\, f(a)}{f(b) - f(a)}
```

O Bairstow acha **todas** as raízes da cúbica $`f`$ extraindo um fator quadrático $`x^2 - rx - s`$ por Newton nas variáveis $`(r, s)`$; o resto, de grau 1, dá a terceira raiz.

**Q5, ponto de operação.** É a raiz de $`F(Q) = H_b(Q) - H_s(Q)`$, com $`F'(Q) = -2(0{,}0040)Q - 2KQ`$:

```math
\text{Newton: } Q_{k+1} = Q_k - \frac{F(Q_k)}{F'(Q_k)}, \qquad \text{secante: } Q_{k+1} = Q_k - F(Q_k)\,\frac{Q_k - Q_{k-1}}{F(Q_k) - F(Q_{k-1})}
```

**Q6, consumo mínimo.** A interpolação quadrática passa uma parábola pelos três pontos $`x_1 < x_2 < x_3`$ (com $`f(x_2)`$ menor que os outros dois) e usa o vértice como novo ponto. Quando o vértice não serve (parábola sem mínimo, vértice fora do intervalo ou colado em um ponto), o programa dá um passo de razão áurea no maior subintervalo.

## 3. Algoritmo implementado

1. `problema_bomba.py` guarda os dados e as funções do modelo ($`\eta`$, $`H_b`$, $`H_s`$, $`e`$, $`F`$ e $`F'`$).
2. `metodos_numericos.py` traz os sete métodos como funções genéricas: cada uma recebe a função (ou o sistema), devolve o resultado e o histórico e não imprime nada.
3. `main.py` resolve as seis questões em ordem (`questao_1` a `questao_6`), imprime as tabelas e grava `outputs/curva.dat` e `outputs/resultados.txt`.
4. Erros (pivô nulo, falha do Bairstow, tripla inválida) são levantados pelo método como exceção, e o `main.py` encerra o programa com a mensagem correspondente.

## 4. Organização da pasta

```
bomba_centrifuga/
├── README.md               Este arquivo
├── main.py                 Script principal: as seis questões, em ordem
├── problema_bomba.py       Dados, ensaios e funções do modelo físico (sem método numérico)
├── metodos_numericos.py    Os sete métodos numéricos, genéricos
└── outputs/
    ├── curva.dat           Q, eta(Q) [%], Hb(Q) e Hs(Q) para Q = 0 a 65 m³/h
    └── resultados.txt      Relatório completo (o mesmo do console)
```

## 5. Dicionário de variáveis

### `problema_bomba.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `desnivel_padrao` | $`H_0`$ das Questões 1 a 5 | m | float |
| `coeficiente_perdas` | $`K`$ | m/(m³/h)² | float |
| `massa_especifica`, `gravidade` | $`\rho`$ e $`g`$ | kg/m³, m/s² | float |
| `rendimento_minimo` | $`\eta_{min}`$ | fração | float |
| `ensaios` | pares (Q, $`\eta`$) do fabricante, na ordem da Tabela 1 | m³/h, fração | list de tuple |
| `vazao` | $`Q`$ (argumento das funções do modelo) | m³/h | float |
| `coeficientes` | $`[a_3, a_2, a_1, a_0]`$ da curva de rendimento | - | list de float |
| `desnivel` | $`H_0`$ recebido pelas funções (permite variar na Q6) | m | float |

### `metodos_numericos.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `A`, `b` | cópias da matriz e do vetor durante a eliminação | - | list de list, list |
| `limite_pivo` | abaixo deste valor absoluto o pivô é tratado como nulo | - | float |
| `max_index`, `maior_valor` | linha escolhida como pivô e o seu valor absoluto | -, - | int, float |
| `m` | multiplicador da eliminação | - | float |
| `etapas` | (coluna, linha pivô, pivô) de cada etapa | - | list de tuple |
| `phi`, `tau` | razão áurea $`(\sqrt5 - 1)/2`$ | - | float |
| `x1`, `x2`, `f1`, `f2` | pontos internos da razão áurea e seus valores | m³/h, - | float |
| `historico` | linhas de iteração devolvidas aos métodos de raízes | - | list de tuple |
| `ri`, `si`, `dr`, `ds` | fator $`x^2 - rx - s`$ do Bairstow e suas correções | - | float |
| `b`, `c` (no Bairstow) | coeficientes das duas divisões sintéticas | - | list de float |
| `raizes` | raízes do polinômio | m³/h | list de complex |
| `a_parabola`, `b_parabola` | coeficientes $`A`$ e $`B`$ da parábola da interpolação | - | float |
| `protecoes` | passos de razão áurea usados no lugar do vértice | - | int |
| `avaliacoes`, `iteracoes` | contadores de avaliações da função e de iterações | - | int |

### `main.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `pasta_saidas` | caminho da pasta `outputs/` | - | str |
| `desniveis_estudados` | valores de $`H_0`$ da tabela da Q6 | m | list de float |
| `linhas_relatorio` | linhas mostradas no console, gravadas em `resultados.txt` | - | list de str |
| `vazao_bep` | $`Q_{BEP}`$ | m³/h | float |
| `vazao_inferior`, `vazao_superior` | limites da faixa aceitável | m³/h | float |
| `vazao_operacao` | $`Q_{op}`$ (resultado do Newton) | m³/h | float |
| `vazao_minima`, `consumo_minimo` | $`Q^*`$ e $`e(Q^*)`$ | m³/h, kWh/m³ | float |
| `resultados_tabela` | linhas da tabela paramétrica ($`H_0`$, $`Q_{op}`$, $`\eta`$, $`Q^*`$, $`e^*`$) | - | list de tuple |

## 6. Dependências e bibliotecas

Somente a biblioteca padrão do Python: `math` (raiz quadrada), `cmath` (raízes complexas no Bairstow), `os` (pasta de saídas) e `sys` (encerrar o programa com mensagem). Nenhum método vem pronto de biblioteca.

## 7. Entradas e saídas (I/O)

**Entradas:** não há arquivos de entrada. Os dados ficam em `problema_bomba.py`.

**Saídas:**
- Console: as seis questões, com as tabelas de iterações de cada método.
- `outputs/resultados.txt`: o mesmo relatório do console.
- `outputs/curva.dat`: colunas `Q(m3/h)`, `eta(%)`, `Hb(m)` e `Hs(m)`, separadas por tabulação, para $`Q`$ = 0 a 65 m³/h.

## 8. Procedimentos de execução

```bash
cd Extras/Python/bomba_centrifuga
python main.py
```

## 9. Resultados

| Questão | Resultado |
|---|---|
| Q1 | $`a_3 = -1{,}066667\times10^{-5}`$, $`a_2 = 5{,}337500\times10^{-4}`$, $`a_1 = 1{,}489167\times10^{-2}`$, $`a_0 = 0`$; pivôs nas linhas 4, 3 e 3 |
| Q2 | maior desvio entre a curva e os ensaios: $`2{,}2\times10^{-14}`$ ponto percentual |
| Q3 | $`Q_{BEP} = 43{,}948288`$ m³/h e $`\eta_{max} = 77{,}994633\%`$ (38 iterações, 41 avaliações) |
| Q4 | faixa aceitável de 27,9355 a 57,2655 m³/h (falsa posição: 6 e 11 iterações); a terceira raiz da cúbica, −35,16 m³/h, não tem sentido físico |
| Q5 | $`Q_{op} = 50{,}70925528`$ m³/h pelos dois métodos (6 iterações cada); $`H = 41{,}71`$ m, $`\eta = 73{,}68\%`$, $`e = 0{,}154285`$ kWh/m³; 6,76 m³/h à direita do BEP |
| Q6 | $`Q^* = 37{,}038562`$ m³/h e $`e^* = 0{,}124594`$ kWh/m³ (6 iterações, nenhuma proteção acionada) |

Tabela paramétrica da Q6:

| $`H_0`$ (m) | $`Q_{op}`$ (m³/h) | $`\eta(Q_{op})`$ (%) | $`Q^*`$ (m³/h) | $`e(Q^*)`$ (kWh/m³) |
|---|---|---|---|---|
| 15 | 59,3617 | 53,36 | 34,2436 | 0,087129 |
| 25 | 50,7093 | 73,68 | 37,0386 | 0,124594 |
| 35 | 40,2374 | 76,85 | 38,5518 | 0,160934 |
| 45 | 25,8199 | 55,67 | 39,5115 | 0,196775 |

Em todos os casos $`Q^* < Q_{BEP}`$: como $`H_s`$ cresce com $`Q`$, minimizar $`H_s/\eta`$ pede um ponto em que $`\eta`$ ainda está subindo, à esquerda do máximo. Com $`H_0`$ = 15 m e 45 m o ponto de operação cai fora da faixa aceitável.

Relatório completo em [`outputs/resultados.txt`](outputs/resultados.txt).

## 10. Validação metodológica

Todas as referências abaixo foram calculadas de forma independente, fora do programa:

| Grandeza | Programa | Referência | Diferença |
|---|---|---|---|
| Coeficientes da cúbica | $`a_3 = -1{,}066667\times10^{-5}`$, ... | solução exata em frações: $`a_3 = -1/93750`$, $`a_2 = 427/800000`$, $`a_1 = 1787/120000`$, $`a_0 = 0`$ | resíduo do sistema $`2{,}2\times10^{-16}`$ |
| $`Q_{BEP}`$ | 43,948288 m³/h | raiz de $`\eta'(Q) = 3a_3Q^2 + 2a_2Q + a_1 = 0`$: 43,9482877 m³/h | $`3\times10^{-7}`$ (tolerância $`10^{-6}`$) |
| Raízes de $`\eta - 0{,}60`$ | 27,93549768 e 57,26551704 (falsa posição) | Bairstow, método independente: 27,9355 e 57,2655 | concordam em 4 casas; a falsa posição para em $`\lvert f \rvert < 10^{-6}`$ |
| $`Q_{op}`$ ($`H_0`$ = 25 m) | 50,70925528 m³/h | $`H_b = H_s \Rightarrow Q = \sqrt{(52 - H_0)/(0{,}0040 + K)}`$ = 50,70925528 m³/h | $`< 10^{-8}`$ |
| $`Q_{op}`$ ($`H_0`$ = 15, 35, 45 m) | 59,3617; 40,2374; 25,8199 | mesma fórmula: 59,3617; 40,2374; 25,8199 | $`< 10^{-4}`$ |
| $`Q^*`$ ($`H_0`$ = 25 m) | 37,038562 m³/h | zero de $`e'(Q)`$ por bisseção: 37,0385618 m³/h | $`4\times10^{-7}`$ |

O ponto de operação e o BEP têm solução analítica, e os métodos iterativos chegam a elas dentro da tolerância pedida. Newton e secante concordam até $`7\times10^{-15}`$ m³/h.

## 11. Bibliografia específica

- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Eliminação gaussiana com pivoteamento, métodos intervalares e abertos, Bairstow e otimização unidimensional.)
- GONTIJO, Rafael Gabler. *Notas de aula do curso de Cálculo Numérico Aplicado*. Brasília: Universidade de Brasília, 2026.
